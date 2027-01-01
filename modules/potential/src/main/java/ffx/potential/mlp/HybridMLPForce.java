// ******************************************************************************
//
// Title:       Force Field X.
// Description: Force Field X - Software for Molecular Biophysics.
// Copyright:   Copyright (c) Michael J. Schnieders 2001-2026.
//
// This file is part of Force Field X.
//
// Force Field X is free software; you can redistribute it and/or modify it
// under the terms of the GNU General Public License version 3 as published by
// the Free Software Foundation.
//
// Force Field X is distributed in the hope that it will be useful, but WITHOUT
// ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
// FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
// details.
//
// You should have received a copy of the GNU General Public License along with
// Force Field X; if not, write to the Free Software Foundation, Inc., 59 Temple
// Place, Suite 330, Boston, MA 02111-1307 USA
//
// Linking this library statically or dynamically with other modules is making a
// combined work based on this library. Thus, the terms and conditions of the
// GNU General Public License cover the whole combination.
//
// As a special exception, the copyright holders of this library give you
// permission to link this library with independent modules to produce an
// executable, regardless of the license terms of these independent modules, and
// to copy and distribute the resulting executable under terms of your choice,
// provided that you also meet, for each linked independent module, the terms
// and conditions of the license of that module. An independent module is a
// module which is not derived from or based on this library. If you modify this
// library, you may extend this exception to your version of the library, but
// you are not obligated to do so. If you do not wish to do so, delete this
// exception statement from your version.
//
// ******************************************************************************
package ffx.potential.mlp;

import ai.djl.Device;
import ai.djl.ndarray.types.DataType;
import com.fasterxml.jackson.databind.JsonNode;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.Bond;
import ffx.potential.parameters.ForceField;

import javax.annotation.Nullable;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.logging.Level;
import java.util.logging.Logger;

import static java.lang.String.format;

/**
 * Combine two UMA models: one for a molecular crystal and one for the energy of each molecule.
 * <pre>
 * E = E_crystal model(P1 cell) + lambda * sum over molecules [E_molecule model(i) - E_crystal model(i)]
 * </pre>
 * where i is one isolated molecule of the cell (no periodic images and no other molecules). The
 * interactions between molecules come from the crystal model (the {@code omc} task), and the energy of
 * each molecule comes from the molecule model (the {@code omol} task).
 * <p>
 * Lambda scales only the sum over molecules, so lambda = 0 is the crystal model and lambda = 1 is the
 * complete hybrid; dE/dlambda is the sum. This differs from the other {@link MLPForce} classes, where
 * lambda scales the whole energy.
 * <p>
 * Molecules are evaluated one at a time. A single evaluation of several separated molecules is not
 * equivalent, because UMA averages some of its features over all atoms of the system.
 * <p>
 * The total energies of the two models have very different zeros. An optional reference energy per
 * molecule is subtracted from each model to keep the energy and dE/dlambda small. It is a constant, so
 * the forces do not depend on it, but it must be the same for structures that are compared.
 * <p>
 * The system must be a periodic P1 cell of whole, neutral, closed-shell molecules.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class HybridMLPForce extends MLPForce {

  private static final Logger logger = Logger.getLogger(HybridMLPForce.class.getName());

  /** Largest difference (A^2) between a squared bond length and its minimum image. */
  private static final double WHOLE_MOLECULE_TOLERANCE = 1.0e-3;

  private final Path crystalPath;
  private final Path moleculePath;
  private final double crystalReference;
  private final double moleculeReference;
  /** The crystal model applied to the P1 cell. */
  private final UMAForce crystalForce;
  private final Molecule[] molecules;
  /** Every evaluator, in the order they must be closed: those that share a model come first. */
  private final List<UMAForce> evaluators = new ArrayList<>();

  private final double[] crystalGradient;
  private final double[] crystalVirial = new double[9];
  private final double[] moleculeVirial = new double[9];
  private double crystalEnergy;

  /**
   * One molecule of the cell. Molecules with the same sequence of elements use the same evaluators.
   *
   * @param atomIndices   Index of each atom of the molecule in the full system.
   * @param moleculeModel The molecule model for one isolated molecule.
   * @param crystalModel  The crystal model for one isolated molecule.
   */
  private record Molecule(int[] atomIndices, UMAForce moleculeModel, UMAForce crystalModel) {
  }

  /**
   * Construct a hybrid of two UMA models.
   *
   * @param atoms             All atoms of the P1 cell; {@link Atom#getMoleculeNumber()} defines the molecules.
   * @param crystal           Periodic P1 boundary conditions.
   * @param crystalPath       TorchScript model for the crystal.
   * @param moleculePath      TorchScript model for the energy of each molecule.
   * @param cutoff            Neighbor cutoff of the crystal model in Angstroms, or {@code null} for its own.
   * @param device            Execution device (CPU or CUDA) of both models.
   * @param crystalReference  Reference energy of the crystal model, in kcal/mol per molecule.
   * @param moleculeReference Reference energy of the molecule model, in kcal/mol per molecule.
   */
  public HybridMLPForce(Atom[] atoms, @Nullable Crystal crystal, Path crystalPath, Path moleculePath,
      @Nullable Double cutoff, @Nullable Device device, double crystalReference, double moleculeReference) {
    // Choose the GPU of this process here, so that getDevice and the log give the one that both models use.
    super(atoms, null, MLPDevice.validate(device, MLPDevice.CPU_AND_CUDA, "UMA"), DataType.FLOAT64, (JsonNode) null);
    if (!Double.isFinite(crystalReference) || !Double.isFinite(moleculeReference)) {
      throw new IllegalArgumentException("UMA hybrid reference energies must be finite.");
    }
    validateCrystal(crystal);
    List<int[]> atomIndices = findMolecules(this.atoms, crystal);
    this.crystalPath = crystalPath;
    this.moleculePath = moleculePath;
    this.crystalReference = crystalReference;
    this.moleculeReference = moleculeReference;
    this.crystalGradient = new double[coordinateCount];
    this.molecules = new Molecule[atomIndices.size()];
    this.crystalForce = new UMAForce(this.atoms, crystal, crystalPath, cutoff, this.device);
    UMAForce firstMoleculeModel = null;
    try {
      Map<String, Molecule> kinds = new HashMap<>();
      for (int m = 0; m < molecules.length; m++) {
        int[] indices = atomIndices.get(m);
        Atom[] moleculeAtoms = new Atom[indices.length];
        int[] elements = new int[indices.length];
        for (int i = 0; i < indices.length; i++) {
          moleculeAtoms[i] = this.atoms[indices[i]];
          elements[i] = moleculeAtoms[i].getAtomicNumber();
        }
        String kind = Arrays.toString(elements);
        Molecule known = kinds.get(kind);
        if (known == null) {
          UMAForce moleculeModel;
          if (firstMoleculeModel == null) {
            firstMoleculeModel = new UMAForce(moleculeAtoms, null, moleculePath, null, this.device);
            moleculeModel = firstMoleculeModel;
          } else {
            moleculeModel = firstMoleculeModel.shareModel(moleculeAtoms);
            evaluators.add(moleculeModel);
          }
          UMAForce crystalModel = crystalForce.shareModel(moleculeAtoms);
          evaluators.add(crystalModel);
          known = new Molecule(indices, moleculeModel, crystalModel);
          kinds.put(kind, known);
        }
        molecules[m] = new Molecule(indices, known.moleculeModel(), known.crystalModel());
      }
      evaluators.add(firstMoleculeModel);
      evaluators.add(crystalForce);
      if (firstMoleculeModel.getFixedCharge() != 0 || crystalForce.getFixedCharge() != 0) {
        throw new IllegalArgumentException("The UMA hybrid requires models exported for neutral systems.");
      }
    } catch (RuntimeException e) {
      evaluators.forEach(UMAForce::close);
      if (firstMoleculeModel != null) {
        firstMoleculeModel.close();
      }
      crystalForce.close();
      throw e;
    }
    if (crystalPath.toAbsolutePath().normalize().equals(moleculePath.toAbsolutePath().normalize())) {
      logger.warning(" The UMA hybrid uses the same model for the crystal and the molecules, so the hybrid"
          + " energy is the energy of that model alone.");
    }
  }

  /**
   * Locate the TorchScript model for the energy of each molecule. The hybrid is used if it is set.
   *
   * @param forceField Force Field configuration, or {@code null}.
   * @return The path given by {@code uma-molecule-torchscript}, or {@code null} if it is not set.
   */
  @Nullable
  public static Path getMoleculeTorchScriptPath(@Nullable ForceField forceField) {
    return TorchScriptModelPath.resolveIfConfigured(forceField, "uma.molecule.torchscript");
  }

  private static void validateCrystal(@Nullable Crystal crystal) {
    if (crystal == null || crystal.aperiodic()) {
      throw new IllegalArgumentException(
          "The UMA hybrid requires a periodic P1 crystal and mlp-interactions ALL.");
    }
    MLPNeighborList.validateSpaceGroup(crystal.getUnitCell());
  }

  /**
   * Group the atoms by molecule number, and check that each molecule can be evaluated in isolation:
   * no bond may leave the molecule or cross the cell boundary, and the neutral molecule must have an
   * even number of electrons. The last check also finds molecules with a charge of +1 or -1.
   */
  private static List<int[]> findMolecules(Atom[] atoms, Crystal crystal) {
    Crystal unitCell = crystal.getUnitCell();
    Map<Integer, List<Integer>> byNumber = new TreeMap<>();
    for (int i = 0; i < atoms.length; i++) {
      Atom atom = atoms[i];
      byNumber.computeIfAbsent(atom.getMoleculeNumber(), number -> new ArrayList<>()).add(i);
      for (Bond bond : atom.getBonds()) {
        Atom other = bond.get1_2(atom);
        if (other.getMoleculeNumber() != atom.getMoleculeNumber()) {
          throw new IllegalArgumentException(
              format("The UMA hybrid found a bond between two molecules: %s and %s.", atom, other));
        }
        double dx = atom.getX() - other.getX();
        double dy = atom.getY() - other.getY();
        double dz = atom.getZ() - other.getZ();
        double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 - unitCell.image(dx, dy, dz) > WHOLE_MOLECULE_TOLERANCE) {
          throw new IllegalArgumentException(format(
              "The UMA hybrid requires whole molecules, but the bond between %s and %s crosses the cell boundary.",
              atom, other));
        }
      }
    }
    List<int[]> molecules = new ArrayList<>();
    for (List<Integer> members : byNumber.values()) {
      int[] indices = members.stream().mapToInt(Integer::intValue).toArray();
      int electrons = Arrays.stream(indices).map(i -> atoms[i].getAtomicNumber()).sum();
      if (electrons % 2 != 0) {
        throw new IllegalArgumentException(format(
            "The UMA hybrid requires neutral, closed-shell molecules, but the molecule that starts with %s"
                + " would have %d electrons.", atoms[indices[0]], electrons));
      }
      molecules.add(indices);
    }
    return molecules;
  }

  /** {@inheritDoc} */
  @Override
  public String getModelName() {
    return "UMA hybrid";
  }

  /** The number of molecules in the cell. */
  public int getMoleculeCount() {
    return molecules.length;
  }

  /**
   * The crystal model's energy of the last evaluation, less its reference energy.
   *
   * @return Energy in kcal/mol, which lambda does not scale.
   */
  public synchronized double getCrystalEnergy() {
    ensureCachedEvaluation();
    return crystalEnergy;
  }

  /**
   * The sum over molecules of the last evaluation, before scaling by lambda (this is dE/dlambda).
   *
   * @return Energy in kcal/mol.
   */
  public synchronized double getMoleculeEnergy() {
    ensureCachedEvaluation();
    return cachedEnergy;
  }

  /** {@inheritDoc} */
  @Override
  public synchronized void setCrystal(@Nullable Crystal crystal) {
    ensureOpen();
    validateCrystal(crystal);
    crystalForce.setCrystal(crystal);
    hasEvaluation = false;
  }

  /**
   * The virial of the last evaluation at the current lambda, dE/d(strain) for a symmetric strain
   * applied to all coordinates and the cell, in kcal/mol as a 3x3 matrix.
   *
   * @return The virial.
   */
  public synchronized double[][] getVirial() {
    ensureCachedEvaluation();
    double[][] virial = new double[3][3];
    for (int i = 0; i < 9; i++) {
      virial[i / 3][i % 3] = crystalVirial[i] + lambda * moleculeVirial[i];
    }
    return virial;
  }

  /** {@inheritDoc} */
  @Override
  protected double getLambdaIndependentEnergy() {
    return crystalEnergy;
  }

  /** {@inheritDoc} */
  @Override
  protected void addLambdaIndependentGradient(double[] gradient) {
    for (int i = 0; i < coordinateCount; i++) {
      gradient[i] += crystalGradient[i];
    }
  }

  /** {@inheritDoc} Also fails if the unit cell has changed since the last evaluation. */
  @Override
  protected synchronized void ensureCachedEvaluation() {
    super.ensureCachedEvaluation();
    crystalForce.ensureCachedEvaluation();
  }

  /**
   * {@inheritDoc}
   * <p>
   * This returns the part that lambda scales, the sum over molecules, and stores the crystal part.
   */
  @Override
  protected double evaluateModel(double[] coordinates, @Nullable double[] gradient) {
    // If an evaluation fails, do not keep parts from two different structures.
    hasEvaluation = false;
    // The crystal evaluator keeps lambda = 1, so this is the unscaled energy and gradient.
    crystalEnergy = crystalForce.energyAndGradient(coordinates, crystalGradient)
        - molecules.length * crystalReference;
    System.arraycopy(crystalForce.getVirial1D(), 0, crystalVirial, 0, 9);

    Arrays.fill(moleculeVirial, 0.0);
    double sum = 0.0;
    for (Molecule molecule : molecules) {
      int[] indices = molecule.atomIndices();
      double[] x = new double[3 * indices.length];
      for (int i = 0; i < indices.length; i++) {
        System.arraycopy(coordinates, 3 * indices[i], x, 3 * i, 3);
      }
      double[] moleculeGradient = new double[x.length];
      double[] crystalModelGradient = new double[x.length];
      double moleculeEnergy = molecule.moleculeModel().energyAndGradient(x, moleculeGradient);
      double crystalModelEnergy = molecule.crystalModel().energyAndGradient(x, crystalModelGradient);
      sum += (moleculeEnergy - moleculeReference) - (crystalModelEnergy - crystalReference);

      double[] virial = molecule.moleculeModel().getVirial1D();
      double[] crystalModelVirial = molecule.crystalModel().getVirial1D();
      for (int i = 0; i < 9; i++) {
        moleculeVirial[i] += virial[i] - crystalModelVirial[i];
      }
      if (gradient != null) {
        for (int i = 0; i < indices.length; i++) {
          for (int k = 0; k < 3; k++) {
            gradient[3 * indices[i] + k] = moleculeGradient[3 * i + k] - crystalModelGradient[3 * i + k];
          }
        }
      }
    }
    if (logger.isLoggable(Level.FINE)) {
      logger.fine(format(" UMA hybrid crystal energy:  %16.8f (kcal/mol)", crystalEnergy));
      logger.fine(format(" UMA hybrid molecule energy: %16.8f (kcal/mol, before scaling by lambda)", sum));
    }
    return sum;
  }

  /** {@inheritDoc} */
  @Override
  public void logSummary(MLPInteractionMode mode) {
    UMAForce moleculeModel = molecules[0].moleculeModel();
    String crystalTask = crystalForce.getTask();
    String moleculeTask = moleculeModel.getTask();
    logger.info(String.join("\n",
        "",
        " MLP Force: " + getModelName(),
        format("  Energy: %s crystal + lambda * sum over molecules [%s - %s]", crystalTask, moleculeTask, crystalTask),
        "  Molecules: " + molecules.length,
        "  Device: " + deviceDescription(),
        "  Crystal TorchScript: " + crystalPath.toAbsolutePath().normalize(),
        "  Molecule TorchScript: " + moleculePath.toAbsolutePath().normalize(),
        format("  Cutoff: %.1f Angstroms (crystal) and %.1f Angstroms (molecules)",
            crystalForce.getCutoff(), moleculeModel.getCutoff()),
        "  Crystal Precision: " + precisionDescription(crystalForce.getMetadataNode()),
        "  Molecule Precision: " + precisionDescription(moleculeModel.getMetadataNode()),
        format("  Reference Energies: %.4f (crystal) and %.4f (molecules) kcal/mol per molecule",
            crystalReference, moleculeReference),
        "  Interaction Mode: " + (mode.isAsu() ? "ASU" : "All")));
  }

  /** Release both models. */
  @Override
  public synchronized void close() {
    if (!closed) {
      evaluators.forEach(UMAForce::close);
      super.close();
    }
  }
}

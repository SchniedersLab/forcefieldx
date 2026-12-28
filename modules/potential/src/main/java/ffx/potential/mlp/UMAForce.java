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
import ai.djl.engine.Engine;
import ai.djl.ndarray.NDList;
import ai.djl.ndarray.NDManager;
import ai.djl.ndarray.types.DataType;
import ai.djl.ndarray.types.Shape;
import ai.djl.pytorch.engine.PtNDArray;
import ai.djl.repository.zoo.ZooModel;
import ai.djl.training.GradientCollector;
import com.fasterxml.jackson.databind.JsonNode;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;

import javax.annotation.Nullable;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.TreeSet;
import java.util.logging.Level;
import java.util.logging.Logger;

import static ffx.utilities.Constants.NS2SEC;
import static java.lang.String.format;

/**
 * Deep Java Library (DJL) evaluator for Universal Molecular/Materials (UMA) TorchScript models.
 * <p>
 * The qualified export (interface version 1) is <em>energy only</em>: its positional float64
 * {@code forward} takes positions, atomic numbers, the cell, the edge graph, integer cell offsets and
 * a zero strain, and returns a scalar energy in eV. This class takes the derivatives itself with DJL's
 * {@link GradientCollector}: one forward and one backward pass give the Cartesian gradient and the
 * virial (the gradient with respect to a symmetric strain applied to the positions and cell inside the
 * graph). The Java interface is float64 only, for both the {@code mixed} (float32 network, float64
 * energy) and {@code f64} export profiles.
 * <p>
 * The UMA task (for example {@code omc} or {@code omol}), the total charge and the spin multiplicity
 * are fixed when the model is exported and recorded in its metadata; the neighbor cutoff and the
 * supported elements are also taken from the metadata. Isolated systems and fully periodic P1 crystals
 * are supported, on CPU or CUDA.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class UMAForce extends MLPForce {

  private static final Logger logger = Logger.getLogger(UMAForce.class.getName());

  /** Conversion factor from electron-volts to kcal/mol (23.06054783061903). */
  public static final double EV_TO_KCAL_PER_MOL = 23.06054783061903;

  /** Default exported model: UMA-S 1.2.1 with the OMC (molecular crystal) task, mixed precision. */
  public static final String DEFAULT_MODEL_NAME = "UMA-S-OMC-1p2p1_mixed.pt";

  /** Positional tensor arguments of the exported {@code forward}, in order. */
  static final List<String> FORWARD_ARGUMENTS =
      List.of("positions", "atomic_numbers", "cell", "edge_index", "cell_offsets", "strain");

  /** Exported interface version this class implements. */
  static final int INTERFACE_VERSION = 1;

  private final double cutoff;
  private final long[] atomicNumbers;
  private final MLPNeighborList neighborList;
  private final String task;
  private final int fixedCharge;
  private final int fixedSpin;
  private final Path modelPath;
  /** False if the model belongs to another evaluator, which must close it. */
  private final boolean ownsModel;
  private final double[] cachedVirial = new double[9];
  private Crystal crystal;
  private double[] evaluatedCell;
  /** Reference energy that is subtracted from the model's energy, in kcal/mol per molecule. */
  private double referenceEnergy = 0.0;
  private final int moleculeCount;

  /**
   * Initialize a DJL UMA evaluator using the default model path and the model's own cutoff.
   *
   * @param atoms All model atoms, in evaluation coordinate order.
   */
  public UMAForce(Atom[] atoms) {
    this(atoms, null, getTorchScriptPath(), null, MLPDevice.resolveDevice());
  }

  /**
   * Initialize a DJL UMA evaluator using the default model path and the model's own cutoff.
   *
   * @param atoms  All model atoms, in evaluation coordinate order.
   * @param device Execution device (CPU or CUDA).
   */
  public UMAForce(Atom[] atoms, @Nullable Device device) {
    this(atoms, null, getTorchScriptPath(), null, device);
  }

  /**
   * Initialize a DJL UMA evaluator with a specified model path, using the model's own cutoff.
   *
   * @param atoms           All model atoms.
   * @param crystal         Crystal definition for periodic systems (null for aperiodic).
   * @param torchScriptPath Path to the TorchScript model file.
   */
  public UMAForce(Atom[] atoms, @Nullable Crystal crystal, Path torchScriptPath) {
    this(atoms, crystal, torchScriptPath, null, MLPDevice.resolveDevice());
  }

  /**
   * Initialize a DJL UMA evaluator with a specified model path and cutoff.
   *
   * @param atoms           All model atoms.
   * @param crystal         Crystal definition for periodic systems (null for aperiodic).
   * @param torchScriptPath Path to the TorchScript model file.
   * @param cutoff          Neighbor cutoff in Angstroms; must not be smaller than the model's cutoff.
   */
  public UMAForce(Atom[] atoms, @Nullable Crystal crystal, Path torchScriptPath, double cutoff) {
    this(atoms, crystal, torchScriptPath, cutoff, MLPDevice.resolveDevice());
  }

  /**
   * Initialize a DJL UMA evaluator with a specified model path, cutoff and device.
   *
   * @param atoms           All model atoms.
   * @param crystal         Crystal definition for periodic systems (null for aperiodic).
   * @param torchScriptPath Path to the TorchScript model file.
   * @param cutoff          Neighbor cutoff in Angstroms, or {@code null} for the model's own cutoff; it
   *                        must not be smaller than the model's cutoff.
   * @param device          Execution device (CPU or CUDA).
   */
  public UMAForce(Atom[] atoms, @Nullable Crystal crystal, Path torchScriptPath,
      @Nullable Double cutoff, @Nullable Device device) {
    this(validateConfiguration(atoms, crystal, torchScriptPath, cutoff, device), crystal, torchScriptPath, null);
  }

  private UMAForce(ValidatedConfiguration configuration, @Nullable Crystal crystal,
                   Path torchScriptPath, @Nullable ZooModel<NDList, NDList> sharedModel) {
    super(configuration.atoms(),
        sharedModel != null ? sharedModel : loadModel(torchScriptPath, configuration.device()),
        configuration.device(), DataType.FLOAT64, configuration.metadata());
    this.modelPath = torchScriptPath;
    this.ownsModel = sharedModel == null;
    this.crystal = crystal;
    this.cutoff = configuration.cutoff();
    this.neighborList = new MLPNeighborList(cutoff);
    this.task = configuration.metadata().path("task_name").asText();
    this.fixedCharge = configuration.metadata().path("fixed_charge").asInt();
    this.fixedSpin = configuration.metadata().path("fixed_spin").asInt();
    this.moleculeCount = (int) Arrays.stream(this.atoms).mapToInt(Atom::getMoleculeNumber).distinct().count();
    this.atomicNumbers = new long[nAtoms];
    for (int i = 0; i < nAtoms; i++) {
      atomicNumbers[i] = atoms[i].getAtomicNumber();
    }
    if (this.metadata != null && logger.isLoggable(Level.FINE)) {
      logger.fine(" UMA TorchScript Metadata:\n" + this.metadata);
    }
    setSummary(torchScriptPath, String.format("%.1f Angstroms", cutoff));
    logger.fine(String.format(" UMA task: %s; charge: %d; spin multiplicity: %d (fixed in the exported artifact)",
        task, fixedCharge, fixedSpin));
  }

  /**
   * Create an evaluator for other atoms, without periodic images, that uses the model this evaluator
   * has loaded. Closing the new evaluator does not release the model, and it must not be used after
   * this evaluator is closed.
   *
   * @param isolatedAtoms Atoms of the isolated system, in evaluation order.
   * @return An evaluator that shares this evaluator's model.
   */
  UMAForce shareModel(Atom[] isolatedAtoms) {
    ensureOpen();
    return new UMAForce(validateConfiguration(isolatedAtoms, null, modelPath, cutoff, device),
        null, modelPath, model);
  }

  /**
   * Subtract a constant from the model's energy. UMA energies are total energies, about -4200 kcal/mol
   * for one molecule of ROY with the {@code omc} task. A reference brings them near those of a force
   * field, which matters if both are topologies of one alchemical path. Forces do not change.
   *
   * @param referenceEnergy Reference energy, in kcal/mol per molecule.
   */
  public synchronized void setReferenceEnergy(double referenceEnergy) {
    if (!Double.isFinite(referenceEnergy)) {
      throw new IllegalArgumentException("The UMA reference energy must be finite.");
    }
    this.referenceEnergy = referenceEnergy;
    hasEvaluation = false;
  }

  /** {@inheritDoc} Also log the reference energy if there is one. */
  @Override
  public void logSummary(MLPInteractionMode mode) {
    super.logSummary(mode);
    if (referenceEnergy != 0.0) {
      logger.info(format("  Reference Energy: %.4f kcal/mol per molecule (%d molecules)",
          referenceEnergy, moleculeCount));
    }
  }

  private record ValidatedConfiguration(Atom[] atoms, Device device, JsonNode metadata,
                                        double cutoff) {}

  private static ValidatedConfiguration validateConfiguration(Atom[] atoms, @Nullable Crystal crystal,
      Path path, @Nullable Double requestedCutoff, @Nullable Device device) {
    Device resolvedDevice = MLPDevice.validate(device, MLPDevice.CPU_AND_CUDA, "UMA");
    if (atoms == null || atoms.length == 0) {
      throw new IllegalArgumentException("Atom array must not be null or empty.");
    }
    MLPNeighborList.validateSpaceGroup(crystal == null ? null : crystal.getUnitCell());
    if (path == null) {
      throw new IllegalArgumentException("UMA requires a TorchScript model path.");
    }
    for (Atom atom : atoms) {
      if (atom == null) {
        throw new IllegalArgumentException("Atom array must not contain null entries.");
      }
    }

    if (!java.nio.file.Files.isReadable(path)) {
      throw new IllegalArgumentException("UMA TorchScript model was not found or is unreadable: " + path);
    }
    JsonNode metadata = MLPForce.readMetadataNode(path);
    validateMetadata(path, metadata);
    double modelCutoff = metadata.get("cutoff_angstrom").asDouble();
    double cutoff = requestedCutoff == null ? modelCutoff : requestedCutoff;
    if (!Double.isFinite(cutoff) || cutoff < modelCutoff - 1.0e-9) {
      throw new IllegalArgumentException(format(
          "UMA cutoff %.3f A is smaller than the model cutoff %.3f A of %s; "
              + "edges would be silently truncated.", cutoff, modelCutoff, path.getFileName()));
    }
    TreeSet<Integer> supported = new TreeSet<>();
    metadata.get("atomic_numbers").forEach(node -> supported.add(node.asInt()));
    for (int i = 0; i < atoms.length; i++) {
      int z = atoms[i].getAtomicNumber();
      if (!supported.contains(z)) {
        throw new IllegalArgumentException("Atomic number " + z + " at index " + i
            + " is not supported by UMA task " + metadata.path("task_name").asText()
            + " (" + path.getFileName() + ").");
      }
    }
    return new ValidatedConfiguration(atoms, resolvedDevice, metadata, cutoff);
  }

  /**
   * Require the energy-only interface (version 1) with the expected positional arguments, and the
   * metadata fields this class relies on, so an older export fails with a clear message instead of
   * a native error.
   */
  static void validateMetadata(Path path, @Nullable JsonNode metadata) {
    String name = String.valueOf(path.getFileName());
    if (metadata == null) {
      throw new IllegalArgumentException("UMA TorchScript " + name
          + " has no embedded metadata. Export it with uma_convert.py.");
    }
    int version = metadata.path("interface_version").asInt(-1);
    if (version != INTERFACE_VERSION) {
      throw new IllegalArgumentException("UMA TorchScript " + name + " has interface_version "
          + version + " but FFX requires " + INTERFACE_VERSION
          + " (energy-only export with a strain argument). Re-export it with uma_convert.py.");
    }
    if (metadata.hasNonNull("export_dtype")) {
      validateFloat64Setting(metadata.get("export_dtype").asText(),
          "UMA TorchScript export_dtype metadata");
    }
    JsonNode arguments = metadata.path("input_contract").path("forward_arguments");
    if (!arguments.isArray() || arguments.size() != FORWARD_ARGUMENTS.size()) {
      throw new IllegalArgumentException("UMA TorchScript " + name
          + " does not declare the expected forward_arguments " + FORWARD_ARGUMENTS + '.');
    }
    for (int i = 0; i < FORWARD_ARGUMENTS.size(); i++) {
      if (!FORWARD_ARGUMENTS.get(i).equals(arguments.get(i).asText())) {
        throw new IllegalArgumentException("UMA TorchScript " + name + " forward argument " + i
            + " is '" + arguments.get(i).asText() + "', expected '" + FORWARD_ARGUMENTS.get(i) + "'.");
      }
    }
    if (!metadata.path("cutoff_angstrom").isNumber() || metadata.get("cutoff_angstrom").asDouble() <= 0.0) {
      throw new IllegalArgumentException("UMA TorchScript " + name
          + " does not record a positive cutoff_angstrom.");
    }
    if (!metadata.path("atomic_numbers").isArray() || metadata.get("atomic_numbers").isEmpty()) {
      throw new IllegalArgumentException("UMA TorchScript " + name
          + " does not record its supported atomic_numbers.");
    }
    if (!metadata.path("task_name").isTextual() || !metadata.path("fixed_charge").isInt()
        || !metadata.path("fixed_spin").isInt()) {
      throw new IllegalArgumentException("UMA TorchScript " + name
          + " does not record its task_name, fixed_charge and fixed_spin.");
    }
  }

  private static void validateFloat64Setting(@Nullable String dtype, String source) {
    if (dtype == null || dtype.isBlank()) {
      return;
    }
    DataType configured;
    try {
      configured = MLPForce.parseDataType(dtype);
    } catch (IllegalArgumentException exception) {
      throw new IllegalArgumentException("UMA requires a float64 interface; unsupported "
          + source + ": " + dtype, exception);
    }
    if (configured != DataType.FLOAT64) {
      throw new IllegalArgumentException("UMA requires a float64 interface, but " + source
          + " specifies " + dtype + '.');
    }
  }

  private static ZooModel<NDList, NDList> loadModel(Path torchScriptPath, @Nullable Device requestedDevice) {
    return loadTorchScript("UMA", torchScriptPath, requestedDevice, MLPDevice.CPU_AND_CUDA);
  }

  /**
   * Reads and parses embedded metadata from an UMA TorchScript model archive as a {@link JsonNode}.
   *
   * @param torchScriptPath Path to the TorchScript model file (.pt archive).
   * @return Extracted metadata {@link JsonNode}, or {@code null} if no metadata is found or on error.
   */
  public static JsonNode readMetadataNode(Path torchScriptPath) {
    return MLPForce.readMetadataNode(torchScriptPath);
  }

  /**
   * Reads embedded metadata from an UMA TorchScript model archive if present.
   *
   * @param torchScriptPath Path to the TorchScript model file (.pt archive).
   * @return Extracted metadata string, or {@code null} if no metadata is found or on error.
   */
  public static String readMetadata(Path torchScriptPath) {
    return MLPForce.readMetadata(torchScriptPath);
  }

  /**
   * Locate the UMA TorchScript model path from system properties or the FFX {@code mlp} directory.
   *
   * @return UMA TorchScript model path.
   */
  public static Path getTorchScriptPath() {
    return getTorchScriptPath((ForceField) null);
  }

  /**
   * Locate the UMA TorchScript model path from Force Field properties, system properties, or the
   * FFX {@code mlp} directory.
   *
   * @param forceField Force Field configuration, or {@code null}.
   * @return UMA TorchScript model path.
   */
  public static Path getTorchScriptPath(@Nullable ForceField forceField) {
    return TorchScriptModelPath.resolve(DEFAULT_MODEL_NAME, forceField,
        "uma.torchscript", "torchscript");
  }

  /**
   * Locate an UMA TorchScript model path by filename from system properties or the FFX {@code mlp} directory.
   *
   * @param modelFileName The model file name.
   * @return UMA TorchScript model path.
   */
  public static Path getTorchScriptPath(String modelFileName) {
    return getTorchScriptPath(modelFileName, null);
  }

  /**
   * Locate an UMA TorchScript model path by filename, consulting the Force Field configuration.
   *
   * @param modelFileName The model file name.
   * @param forceField    Force Field configuration, or {@code null}.
   * @return UMA TorchScript model path.
   */
  public static Path getTorchScriptPath(String modelFileName, @Nullable ForceField forceField) {
    return TorchScriptModelPath.resolve(modelFileName, forceField,
        "uma.torchscript", "torchscript");
  }

  /** Release the neighbor-list threads, then the model unless another evaluator owns it. */
  @Override
  public synchronized void close() {
    if (!closed) {
      neighborList.close();
      if (ownsModel) {
        super.close();
      } else {
        closed = true;
      }
    }
  }

  /** {@inheritDoc} */
  @Override
  public String getModelName() {
    return "UMA";
  }

  /** The UMA task baked into the export (for example {@code omc} or {@code omol}). */
  public String getTask() {
    return task;
  }

  /** The total charge baked into the export. */
  public int getFixedCharge() {
    return fixedCharge;
  }

  /** The spin multiplicity (2S + 1) baked into the export. */
  public int getFixedSpin() {
    return fixedSpin;
  }

  /** The neighbor cutoff in Angstroms used to build the edge graph. */
  public double getCutoff() {
    return cutoff;
  }

  /** Return the crystal boundary conditions used by this evaluator, or null for aperiodic input. */
  public synchronized Crystal getCrystal() {
    return crystal;
  }

  /** {@inheritDoc} */
  @Override
  public synchronized void setCrystal(@Nullable Crystal crystal) {
    ensureOpen();
    MLPNeighborList.validateSpaceGroup(crystal == null ? null : crystal.getUnitCell());
    this.crystal = crystal;
    hasEvaluation = false;
  }

  /**
   * Swap the two edge-index rows for UMA while retaining each edge's cell offset. The neighbor list
   * stores [source; target]; UMA's edge vector is {@code pos[row0] - pos[row1] + offsets @ cell}.
   *
   * @param edgeIndex The neighbor-list edge indices in [i..., j...] layout.
   * @param numEdges  Number of edges in the neighbor list.
   * @return The same array with its rows swapped to [j..., i...] layout.
   */
  static long[] swapEdgeIndexRows(long[] edgeIndex, int numEdges) {
    if (edgeIndex == null || numEdges < 0 || edgeIndex.length != 2 * numEdges) {
      throw new IllegalArgumentException("Edge index data must contain exactly two rows.");
    }
    for (int edge = 0; edge < numEdges; edge++) {
      long first = edgeIndex[edge];
      edgeIndex[edge] = edgeIndex[numEdges + edge];
      edgeIndex[numEdges + edge] = first;
    }
    return edgeIndex;
  }

  /**
   * The virial of the last evaluation, dE/d(strain) for a symmetric strain applied to coordinates and
   * the cell, in kcal/mol as a 3x3 matrix. It is not scaled by lambda.
   *
   * @return A copy of the virial.
   */
  public synchronized double[][] getVirial() {
    ensureCachedEvaluation();
    double[][] virial = new double[3][3];
    for (int i = 0; i < 3; i++) {
      System.arraycopy(cachedVirial, 3 * i, virial[i], 0, 3);
    }
    return virial;
  }

  /**
   * The virial of the last evaluation, flattened row-major (length 9), in kcal/mol.
   *
   * @return A copy of the virial.
   */
  public synchronized double[] getVirial1D() {
    ensureCachedEvaluation();
    return cachedVirial.clone();
  }

  /** {@inheritDoc} Also re-evaluates when the unit cell has changed since the last evaluation. */
  @Override
  protected synchronized void ensureCachedEvaluation() {
    if (hasEvaluation && !Arrays.equals(evaluatedCell, cellState())) {
      hasEvaluation = false;
    }
    super.ensureCachedEvaluation();
  }

  private double[] cellState() {
    Crystal unitCell = crystal == null ? null : crystal.getUnitCell();
    double[] state = new double[10];
    if (unitCell != null) {
      state[9] = unitCell.aperiodic() ? 0.0 : 1.0;
      for (int i = 0; i < 3; i++) {
        System.arraycopy(unitCell.Ai[i], 0, state, 3 * i, 3);
      }
    }
    return state;
  }

  /** {@inheritDoc} */
  @Override
  protected double evaluateModel(double[] coordinates, @Nullable double[] gradient) {
    long embeddingTime = -System.nanoTime();
    double[] currentCellState = cellState();
    neighborList.buildList(atoms, coordinates, crystal);
    int numEdges = neighborList.getNumEdges();
    boolean periodic = crystal != null && !crystal.aperiodic();

    try (NDManager scope = manager.newSubManager()) {
      PtNDArray positions = (PtNDArray) scope.create(coordinates, new Shape(nAtoms, 3));
      PtNDArray strain = (PtNDArray) scope.create(new double[9], new Shape(3, 3));
      // An all-zero cell tells the graph that the system is non-periodic.
      double[] cell = new double[9];
      if (periodic) {
        double[][] lattice = neighborList.getCell();
        for (int i = 0; i < 3; i++) {
          System.arraycopy(lattice[i], 0, cell, 3 * i, 3);
        }
      }
      // Positional order: see FORWARD_ARGUMENTS.
      NDList list = new NDList(
          positions,
          scope.create(atomicNumbers),
          scope.create(cell, new Shape(3, 3)),
          scope.create(swapEdgeIndexRows(neighborList.getEdgeIndex(), numEdges))
              .reshape(new Shape(2, numEdges)),
          scope.create(neighborList.getUnitShifts()).reshape(new Shape(numEdges, 3)),
          strain);
      if (list.size() != FORWARD_ARGUMENTS.size()) {
        throw new IllegalStateException("UMA positional input list does not match the export contract.");
      }
      positions.setRequiresGradient(true);
      strain.setRequiresGradient(true);
      embeddingTime += System.nanoTime();

      long torchScriptTime = -System.nanoTime();
      double energyEV;
      double[] positionGradient;
      double[] strainGradient;
      // One forward pass and one backward pass; no reflection, no in-graph autograd.
      try (GradientCollector collector = Engine.getEngine("PyTorch").newGradientCollector()) {
        NDList output = forward(block, list);
        if (output.size() != 1) {
          throw new IllegalStateException("UMA requires a single energy tensor output.");
        }
        PtNDArray energy = (PtNDArray) output.get(0);
        if (!energy.getShape().equals(new Shape()) || energy.getDataType() != DataType.FLOAT64) {
          throw new IllegalStateException("Unexpected UMA energy shape or precision.");
        }
        collector.backward(energy);
        energyEV = energy.toDoubleArray()[0];
        positionGradient = positions.getGradient().toDoubleArray();
        strainGradient = strain.getGradient().toDoubleArray();
      }
      torchScriptTime += System.nanoTime();
      if (!Double.isFinite(energyEV)) {
        throw new ArithmeticException("UMA produced nonfinite energy.");
      }
      if (positionGradient.length != coordinateCount || strainGradient.length != 9) {
        throw new IllegalStateException("Unexpected UMA gradient shapes.");
      }
      for (double component : positionGradient) {
        if (!Double.isFinite(component)) {
          throw new ArithmeticException("UMA produced a nonfinite force.");
        }
      }
      for (int i = 0; i < 9; i++) {
        if (!Double.isFinite(strainGradient[i])) {
          throw new ArithmeticException("UMA produced a nonfinite virial.");
        }
        cachedVirial[i] = strainGradient[i] * EV_TO_KCAL_PER_MOL;
      }
      if (gradient != null) {
        for (int i = 0; i < coordinateCount; i++) {
          gradient[i] = positionGradient[i] * EV_TO_KCAL_PER_MOL;
        }
      }
      if (logger.isLoggable(Level.FINE)) {
        logger.fine(format(" UMA Embedding:   %7.4f (sec)", embeddingTime * NS2SEC));
        logger.fine(format(" UMA TorchScript: %7.4f (sec)", torchScriptTime * NS2SEC));
      }
      evaluatedCell = currentCellState;
      return energyEV * EV_TO_KCAL_PER_MOL - moleculeCount * referenceEnergy;
    } catch (RuntimeException e) {
      logger.log(Level.SEVERE, "DJL UMA evaluation failed.", e);
      throw new IllegalStateException("DJL UMA evaluation failed: " + e.getMessage(), e);
    }
  }
}

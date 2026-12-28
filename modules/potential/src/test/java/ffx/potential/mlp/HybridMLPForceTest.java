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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ai.djl.Device;
import ffx.crystal.Crystal;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.Bond;
import ffx.potential.commands.Energy;
import ffx.potential.parameters.AtomType;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.PotentialTest;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Properties;
import java.util.Random;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Assume;
import org.junit.Test;

/**
 * Test the hybrid of a crystal model and a molecule model. The f64 exports are used, so that finite
 * differences are not limited by the precision of the network. Tests that need them skip if they are
 * not installed.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class HybridMLPForceTest extends PotentialTest {

  private static final Path OMC = UMAForce.getTorchScriptPath("UMA-S-OMC-1p2p1_f64.pt");
  private static final Path OMOL = UMAForce.getTorchScriptPath("UMA-S-OMOL-1p2p1-ft-d4rev_f64.pt");
  private static final Crystal CELL = new Crystal(6.5, 7.0, 7.5, 90.0, 100.0, 90.0, "P1");
  /** Hydrogen peroxide, then two water molecules that differ in geometry. */
  private static final int[] ELEMENTS = {8, 8, 1, 1, 8, 1, 1, 8, 1, 1};
  private static final int[] MOLECULE = {1, 1, 1, 1, 2, 2, 2, 3, 3, 3};
  private static final int[][] BONDS = {{0, 1}, {0, 2}, {1, 3}, {4, 5}, {4, 6}, {7, 8}, {7, 9}};
  private static final double[] COORDINATES = {
      0.00, 0.73, 0.00, 0.00, -0.73, 0.05, 0.84, 0.90, 0.45, -0.80, -0.90, 0.50,
      3.10, 0.20, 1.10, 3.70, 0.90, 0.75, 3.65, -0.60, 1.05,
      0.50, 3.20, 3.60, 1.30, 3.10, 3.05, 0.60, 2.55, 4.30};
  private static final double LAMBDA = 0.4;
  /** Reference energies near the energy of one molecule, in kcal/mol. */
  private static final double OMC_REFERENCE = -350.0;
  private static final double OMOL_REFERENCE = -50000.0;

  private static Atom[] atoms(int[] elements, int[] molecule, int[][] bonds, double[] coordinates) {
    Atom[] atoms = new Atom[elements.length];
    for (int i = 0; i < atoms.length; i++) {
      AtomType type = new AtomType(i + 1, i + 1, "X", "UMA test atom", elements[i], 1.0, 0);
      atoms[i] = new Atom(i + 1, "X", type, Arrays.copyOfRange(coordinates, 3 * i, 3 * i + 3));
      atoms[i].setMoleculeNumber(molecule[i]);
    }
    for (int[] bond : bonds) {
      new Bond(atoms[bond[0]], atoms[bond[1]]);
    }
    return atoms;
  }

  private static Atom[] atoms() {
    return atoms(ELEMENTS, MOLECULE, BONDS, COORDINATES);
  }

  private static HybridMLPForce hybrid(double omcReference, double omolReference) {
    return new HybridMLPForce(atoms(), CELL, OMC, OMOL, null, Device.cpu(), omcReference, omolReference);
  }

  private static void assumeModels() {
    Assume.assumeTrue("Optional UMA f64 artifacts are missing",
        Files.isRegularFile(OMC) && Files.isRegularFile(OMOL));
  }

  @Test
  public void testUnsupportedSystemsAreRejected() {
    // These are found before a model is loaded, so the paths are not used.
    Path none = Path.of("missing.pt");
    assertRejected("periodic P1 crystal",
        () -> new HybridMLPForce(atoms(), null, none, none, null, Device.cpu(), 0.0, 0.0));
    Crystal p21 = new Crystal(6.5, 7.0, 7.5, 90.0, 100.0, 90.0, "P21");
    assertRejected("only P1",
        () -> new HybridMLPForce(atoms(), p21, none, none, null, Device.cpu(), 0.0, 0.0));
    assertRejected("must be finite",
        () -> new HybridMLPForce(atoms(), CELL, none, none, null, Device.cpu(), Double.NaN, 0.0));

    double[] split = COORDINATES.clone();
    split[3 * 5] -= CELL.a;
    assertRejected("crosses the cell boundary", () -> new HybridMLPForce(
        atoms(ELEMENTS, MOLECULE, BONDS, split), CELL, none, none, null, Device.cpu(), 0.0, 0.0));

    int[] wrongMolecule = MOLECULE.clone();
    wrongMolecule[6] = 3;
    assertRejected("bond between two molecules", () -> new HybridMLPForce(
        atoms(ELEMENTS, wrongMolecule, BONDS, COORDINATES), CELL, none, none, null, Device.cpu(), 0.0, 0.0));

    // Hydroxide: a neutral OH would have an odd number of electrons.
    assertRejected("closed-shell", () -> new HybridMLPForce(
        atoms(new int[]{8, 1}, new int[]{1, 1}, new int[][]{{0, 1}}, new double[]{0, 0, 0, 0, 0, 0.97}),
        CELL, none, none, null, Device.cpu(), 0.0, 0.0));
  }

  private static void assertRejected(String message, org.junit.function.ThrowingRunnable runnable) {
    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class, runnable);
    assertTrue(exception.getMessage(), exception.getMessage().contains(message));
  }

  @Test
  public void testMoleculeModelProperty() {
    assertNull(HybridMLPForce.getMoleculeTorchScriptPath(null));
    CompositeConfiguration properties = new CompositeConfiguration();
    assertNull(HybridMLPForce.getMoleculeTorchScriptPath(new ForceField(properties)));
    // The shared property selects the crystal model only.
    properties.addProperty("torchscript", "crystal.pt");
    assertNull(HybridMLPForce.getMoleculeTorchScriptPath(new ForceField(properties)));
    properties.addProperty("uma-molecule-torchscript", "molecule.pt");
    ForceField forceField = new ForceField(properties);
    assertEquals("molecule.pt", HybridMLPForce.getMoleculeTorchScriptPath(forceField).getFileName().toString());
    assertEquals("crystal.pt", UMAForce.getTorchScriptPath(forceField).getFileName().toString());
  }

  /** The hybrid equals its parts, each evaluated by a separate UMAForce. */
  @Test
  public void testEnergyGradientAndLambdaMatchSeparateEvaluations() {
    assumeModels();
    int n = COORDINATES.length;
    double[] crystalGradient = new double[n];
    double crystalEnergy;
    try (UMAForce crystal = new UMAForce(atoms(), CELL, OMC, null, Device.cpu())) {
      crystalEnergy = crystal.energyAndGradient(COORDINATES, crystalGradient);
    }
    double[] sumGradient = new double[n];
    double sum = 0.0;
    int[][] members = {{0, 1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    for (Path path : new Path[]{OMOL, OMC}) {
      double sign = path.equals(OMOL) ? 1.0 : -1.0;
      for (int[] member : members) {
        int start = 3 * member[0];
        double[] x = Arrays.copyOfRange(COORDINATES, start, start + 3 * member.length);
        double[] g = new double[x.length];
        Atom[] moleculeAtoms = Arrays.copyOfRange(atoms(), member[0], member[0] + member.length);
        try (UMAForce molecule = new UMAForce(moleculeAtoms, null, path, null, Device.cpu())) {
          sum += sign * molecule.energyAndGradient(x, g);
        }
        for (int i = 0; i < g.length; i++) {
          sumGradient[start + i] += sign * g[i];
        }
      }
    }

    try (HybridMLPForce hybrid = hybrid(0.0, 0.0)) {
      assertEquals(3, hybrid.getMoleculeCount());
      double[] gradient = new double[n];
      for (double lambda : new double[]{1.0, LAMBDA, 0.0}) {
        hybrid.setLambda(lambda);
        double energy = hybrid.energyAndGradient(COORDINATES, gradient);
        assertEquals("Energy at lambda " + lambda, crystalEnergy + lambda * sum, energy, 1.0e-6);
        assertEquals("Energy only", energy, hybrid.energy(COORDINATES), 1.0e-6);
        assertEquals("Crystal energy", crystalEnergy, hybrid.getCrystalEnergy(), 1.0e-8);
        assertEquals("Molecule energy", sum, hybrid.getMoleculeEnergy(), 1.0e-6);
        assertEquals("dE/dlambda", sum, hybrid.getdEdL(), 1.0e-6);
        assertEquals("d2E/dlambda2", 0.0, hybrid.getd2EdL2(), 0.0);
        for (int i = 0; i < n; i++) {
          assertEquals("Gradient " + i, crystalGradient[i] + lambda * sumGradient[i], gradient[i], 1.0e-8);
        }
      }
      double[] mixed = new double[n];
      hybrid.getdEdXdL(mixed);
      assertArrayEquals("d2E/dXdlambda", sumGradient, mixed, 1.0e-8);
    }
  }

  @Test
  public void testDerivativesMatchFiniteDifferences() {
    assumeModels();
    int n = COORDINATES.length;
    double step = 1.0e-3;
    try (HybridMLPForce hybrid = hybrid(OMC_REFERENCE, OMOL_REFERENCE)) {
      hybrid.setLambda(LAMBDA);
      double[] gradient = new double[n];
      hybrid.energyAndGradient(COORDINATES, gradient);
      double[][] virial = hybrid.getVirial();

      // The gradient along random directions, which include motion of each atom.
      Random random = new Random(1);
      for (int trial = 0; trial < 4; trial++) {
        double[] direction = random.doubles(n, -1.0, 1.0).toArray();
        double[] plus = new double[n];
        double[] minus = new double[n];
        double expected = 0.0;
        for (int i = 0; i < n; i++) {
          plus[i] = COORDINATES[i] + step * direction[i];
          minus[i] = COORDINATES[i] - step * direction[i];
          expected += gradient[i] * direction[i];
        }
        double difference = (hybrid.energy(plus) - hybrid.energy(minus)) / (2.0 * step);
        assertEquals("Directional derivative " + trial, difference, expected,
            1.0e-3 * Math.max(1.0, Math.abs(difference)));
      }

      // The virial for a random symmetric strain of the coordinates and the cell.
      double[][] strain = new double[3][3];
      double expected = 0.0;
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j <= i; j++) {
          strain[i][j] = strain[j][i] = random.nextDouble(-1.0, 1.0);
        }
      }
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          expected += virial[i][j] * strain[i][j];
        }
      }
      double difference = (strainedEnergy(hybrid, strain, step) - strainedEnergy(hybrid, strain, -step)) / (2.0 * step);
      assertEquals("Virial", difference, expected, 1.0e-3 * Math.max(1.0, Math.abs(difference)));

      // Lambda.
      hybrid.setCrystal(CELL);
      hybrid.setLambda(LAMBDA + 0.1);
      double up = hybrid.energy(COORDINATES);
      hybrid.setLambda(LAMBDA - 0.1);
      double down = hybrid.energy(COORDINATES);
      assertEquals("dE/dlambda", (up - down) / 0.2, hybrid.getdEdL(), 1.0e-5);
    }
  }

  private static double strainedEnergy(HybridMLPForce hybrid, double[][] strain, double scale) {
    double[] x = new double[COORDINATES.length];
    for (int i = 0; i < x.length; i += 3) {
      System.arraycopy(deform(Arrays.copyOfRange(COORDINATES, i, i + 3), strain, scale), 0, x, i, 3);
    }
    double[][] vectors = new double[3][];
    for (int i = 0; i < 3; i++) {
      vectors[i] = deform(CELL.Ai[i], strain, scale);
    }
    Crystal strained = new Crystal(CELL.a, CELL.b, CELL.c, CELL.alpha, CELL.beta, CELL.gamma, "P1");
    assertTrue(strained.setCellVectors(vectors));
    // The cell parameters fix an orientation, so rotate the coordinates with the cell.
    double[] rotated = new double[x.length];
    for (int i = 0; i < x.length; i += 3) {
      double[] fractional = solve(vectors, Arrays.copyOfRange(x, i, i + 3));
      for (int k = 0; k < 3; k++) {
        rotated[i + k] = fractional[0] * strained.Ai[0][k] + fractional[1] * strained.Ai[1][k]
            + fractional[2] * strained.Ai[2][k];
      }
    }
    hybrid.setCrystal(strained);
    return hybrid.energy(rotated);
  }

  private static double[] deform(double[] vector, double[][] strain, double scale) {
    double[] result = vector.clone();
    for (int j = 0; j < 3; j++) {
      for (int i = 0; i < 3; i++) {
        result[j] += scale * vector[i] * strain[i][j];
      }
    }
    return result;
  }

  /** Fractional coordinates f, where x = f * vectors (rows), by Cramer's rule. */
  private static double[] solve(double[][] vectors, double[] x) {
    double volume = determinant(vectors);
    double[] fractional = new double[3];
    for (int i = 0; i < 3; i++) {
      double[][] replaced = vectors.clone();
      replaced[i] = x;
      fractional[i] = determinant(replaced) / volume;
    }
    return fractional;
  }

  private static double determinant(double[][] m) {
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  }

  /** A UMA model that is used alone also subtracts the crystal reference energy of each molecule. */
  @Test
  public void testReferenceEnergyOfOneModel() {
    assumeModels();
    CompositeConfiguration properties = new CompositeConfiguration();
    properties.setProperty("torchscript", OMC.toString());
    properties.setProperty("mlp.device", "cpu");
    properties.setProperty("uma-crystal-reference-energy", OMC_REFERENCE);
    double[] gradient = new double[COORDINATES.length];
    double[] referenceGradient = new double[COORDINATES.length];
    try (UMAForce uma = new UMAForce(atoms(), CELL, OMC, null, Device.cpu());
         MLPForce force = MLPForce.create(MLPForce.Model.UMA, atoms(), CELL, new ForceField(properties))) {
      assertTrue(force instanceof UMAForce);
      double energy = uma.energyAndGradient(COORDINATES, gradient);
      assertEquals(energy - 3 * OMC_REFERENCE, force.energyAndGradient(COORDINATES, referenceGradient), 1.0e-8);
      assertArrayEquals(gradient, referenceGradient, 1.0e-8);
      // Lambda scales the energy after the reference is subtracted.
      force.setLambda(LAMBDA);
      assertEquals(LAMBDA * (energy - 3 * OMC_REFERENCE), force.energy(COORDINATES), 1.0e-8);
      assertEquals(energy - 3 * OMC_REFERENCE, force.getdEdL(), 1.0e-8);
      assertThrows(IllegalArgumentException.class, () -> uma.setReferenceEnergy(Double.NaN));
    }
  }

  /** The complete path from the properties to the energy, against native FAIR-Chem in float64. */
  @Test
  public void testRoyAgainstFairChemReference() throws Exception {
    assumeModels();
    Properties reference = new Properties();
    try (InputStream input = getClass().getResourceAsStream("/uma_hybrid_reference.properties")) {
      assertNotNull("The FAIR-Chem hybrid reference is required", input);
      reference.load(input);
    }
    assertEquals(reference.getProperty("crystal.checkpoint.sha256"),
        UMAForce.readMetadataNode(OMC).get("source_model_sha256").asText());
    assertEquals(reference.getProperty("molecule.checkpoint.sha256"),
        UMAForce.readMetadataNode(OMOL).get("source_model_sha256").asText());

    binding.setVariable("args", new String[]{getResourcePath("Y.P1.uma-hybrid.xyz")});
    Energy energyScript = new Energy(binding).run();
    potentialScript = energyScript;
    ForceFieldEnergy forceFieldEnergy = energyScript.getForceFieldEnergy();
    assertTrue("The properties must select the hybrid", forceFieldEnergy.getMlpForce() instanceof HybridMLPForce);
    HybridMLPForce hybrid = (HybridMLPForce) forceFieldEnergy.getMlpForce();
    assertEquals(4, hybrid.getMoleculeCount());

    double ev = UMAForce.EV_TO_KCAL_PER_MOL;
    double[] coordinates = forceFieldEnergy.getCoordinates(null);
    double[] gradient = new double[coordinates.length];
    double energy = forceFieldEnergy.energyAndGradient(coordinates, gradient);
    ForceField forceField = forceFieldEnergy.getMolecularAssembly().getForceField();
    double offset = 4.0 * forceField.getDouble("UMA_MOLECULE_REFERENCE_ENERGY", 0.0);
    assertTrue("The reference energies must be used", offset < -1.0e6);
    assertEquals("Energy", Double.parseDouble(reference.getProperty("hybrid.energy.ev")) * ev - offset,
        energy, 1.0e-3);
    double[] forces = Arrays.stream(reference.getProperty("hybrid.forces.ev_per_angstrom").split(","))
        .mapToDouble(Double::parseDouble).toArray();
    for (int i = 0; i < gradient.length; i++) {
      assertEquals("Gradient " + i, -forces[i] * ev, gradient[i], 1.0e-4);
    }
  }
}

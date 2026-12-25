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

import ffx.crystal.Crystal;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.Assume;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Tests isolated-ASU MLP replacement and classical periodic-minus-isolated energy components.
 * <p>
 * In the hybrid ({@code asu}) mode the MLP replaces the intra-ASU interactions and the classical
 * force field keeps the remainder, evaluated as periodic minus isolated-ASU energy. These tests check
 * that decomposition, the neighbor graphs it uses, how the cell lifecycle ({@code all} mode) follows
 * replaced or mutated crystals, and the gradients by finite differences. Mixed-profile artifacts
 * (float32 network) use a larger finite-difference step and looser tolerance than f64 artifacts.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPHybridIntegrationTest extends PotentialTest {

  private static final double TOLERANCE = 1.0e-4;

  @Rule public TemporaryFolder temporaryFolder = new TemporaryFolder();

  /**
   * Model-free check of the classical bookkeeping: the AMOEBA energy of the periodic system minus that
   * of the isolated ASU is the remainder the hybrid adds to the MLP energy.
   */
  @Test
  public void testAmoebaPeriodicMinusIsolatedAsuRemainder() {
    MolecularAssembly periodicAssembly = new PotentialsUtils()
        .open(getResourceFile("mlp-hybrid-acetamide-periodic.xyz"));
    MolecularAssembly vacuumAssembly = new PotentialsUtils()
        .open(getResourceFile("mlp-hybrid-acetamide-vacuum.xyz"));
    ForceFieldEnergy periodic = periodicAssembly.getPotentialEnergy();
    ForceFieldEnergy vacuum = vacuumAssembly.getPotentialEnergy();

    try {
      assertFalse("The periodic fixture should retain H3c symmetry",
          periodicAssembly.getCrystal().aperiodic());
      assertTrue("The vacuum fixture should be aperiodic", vacuumAssembly.getCrystal().aperiodic());

      double[] coordinates = periodic.getCoordinates(null);
      double[] periodicGradient = new double[coordinates.length];
      double[] vacuumGradient = new double[coordinates.length];
      double periodicEnergy = periodic.energyAndGradient(coordinates, periodicGradient);
      double vacuumEnergy = vacuum.energyAndGradient(coordinates, vacuumGradient);

      double vanDerWaalsRemainder = periodic.getVanDerWaalsEnergy() - vacuum.getVanDerWaalsEnergy();
      double permanentRemainder =
          periodic.getPermanentMultipoleEnergy() - vacuum.getPermanentMultipoleEnergy();
      double polarizationRemainder = periodic.getPolarizationEnergy() - vacuum.getPolarizationEnergy();

      assertEquals("Periodic-minus-vacuum van der Waals energy", -1.20858755,
          vanDerWaalsRemainder, TOLERANCE);
      assertEquals("Periodic-minus-vacuum permanent multipole energy", -15.20207601,
          permanentRemainder, TOLERANCE);
      assertEquals("Periodic-minus-vacuum polarization energy", -4.05682277,
          polarizationRemainder, TOLERANCE);
      assertEquals("Total classical nonbonded remainder",
          vanDerWaalsRemainder + permanentRemainder + polarizationRemainder,
          periodicEnergy - vacuumEnergy, TOLERANCE);

      for (int i = 0; i < coordinates.length; i++) {
        assertTrue("Finite periodic-minus-vacuum gradient at component " + i,
            Double.isFinite(periodicGradient[i] - vacuumGradient[i]));
      }
      assertGradientFiniteDifference(periodic, vacuum, coordinates, periodicGradient,
          vacuumGradient, 0);
      assertGradientFiniteDifference(periodic, vacuum, coordinates, periodicGradient,
          vacuumGradient, 13);
      assertGradientFiniteDifference(periodic, vacuum, coordinates, periodicGradient,
          vacuumGradient, 26);
    } finally {
      periodic.destroy();
      vacuum.destroy();
    }
  }

  /**
   * The isolated-ASU graph must contain intermolecular contacts within the ASU but no periodic images
   * and no self-image edges.
   */
  @Test
  public void testIsolatedNeighborGraphIncludesCrossMoleculeContactsWithoutImages() {
    MolecularAssembly assembly = new PotentialsUtils()
        .open(getResourceFile("mlp-hybrid-acetamide-vacuum.xyz"));
    ForceFieldEnergy energy = assembly.getPotentialEnergy();
    try {
      Atom[] sourceAtoms = assembly.getAtomArray();
      double[] sourceCoordinates = energy.getCoordinates(null);
      Atom[] atoms = new Atom[2 * sourceAtoms.length];
      double[] coordinates = new double[6 * sourceAtoms.length];
      for (int i = 0; i < sourceAtoms.length; i++) {
        atoms[i] = sourceAtoms[i];
        atoms[sourceAtoms.length + i] = sourceAtoms[i];
        int coordinateIndex = 3 * i;
        coordinates[coordinateIndex] = sourceCoordinates[coordinateIndex];
        coordinates[coordinateIndex + 1] = sourceCoordinates[coordinateIndex + 1];
        coordinates[coordinateIndex + 2] = sourceCoordinates[coordinateIndex + 2];
        coordinates[3 * (sourceAtoms.length + i)] = sourceCoordinates[coordinateIndex] + 1.5;
        coordinates[3 * (sourceAtoms.length + i) + 1] = sourceCoordinates[coordinateIndex + 1];
        coordinates[3 * (sourceAtoms.length + i) + 2] = sourceCoordinates[coordinateIndex + 2];
      }

      MLPNeighborList neighborList = new MLPNeighborList(5.0);
      neighborList.buildList(atoms, coordinates, null);
      int edgeCount = neighborList.getNumEdges();
      long[] edgeIndex = neighborList.getEdgeIndex();
      double[] unitShifts = neighborList.getUnitShifts();
      assertTrue("The isolated graph should contain atom pairs", edgeCount > 0);
      assertEquals(3 * edgeCount, unitShifts.length);
      boolean hasCrossMoleculeEdge = false;
      for (int edge = 0; edge < edgeCount; edge++) {
        long first = edgeIndex[edge];
        long second = edgeIndex[edgeCount + edge];
        assertTrue("The isolated graph must not contain self-image edges", first != second);
        if (first < sourceAtoms.length && second >= sourceAtoms.length
            || second < sourceAtoms.length && first >= sourceAtoms.length) {
          hasCrossMoleculeEdge = true;
        }
        for (int axis = 0; axis < 3; axis++) {
          assertEquals("Aperiodic image shift", 0.0, unitShifts[3 * edge + axis], 0.0);
        }
      }
      assertTrue("The isolated ASU graph must include intermolecular contacts", hasCrossMoleculeEdge);
    } finally {
      energy.destroy();
    }
  }

  /**
   * Hybrid decomposition, dimer and fixed-charge checks for MACE (same three checks for UMA and AIMNet2).
   */
  @Test
  public void testMaceIntraAsuHybridDecomposition() throws Exception {
    verifyIntraAsuHybrid("MACE", "maceterm", "mace-torchscript", MACEForce.getTorchScriptPath());
    verifyDimerHybrid("maceterm", "mace-torchscript", MACEForce.getTorchScriptPath());
    verifyFixedChargeHybrid("MACE", "maceterm", "mace-torchscript", MACEForce.getTorchScriptPath());
  }

  @Test
  public void testUmaIntraAsuHybridDecomposition() throws Exception {
    verifyIntraAsuHybrid("UMA", "umaterm", "uma-torchscript", UMAForce.getTorchScriptPath());
    verifyDimerHybrid("umaterm", "uma-torchscript", UMAForce.getTorchScriptPath());
    verifyFixedChargeHybrid("UMA", "umaterm", "uma-torchscript", UMAForce.getTorchScriptPath());
  }

  @Test
  public void testAimnet2IntraAsuHybridDecomposition() throws Exception {
    verifyIntraAsuHybrid("AIMNet2", "aimnet2term", "aimnet2-torchscript",
        AIMNet2Force.getTorchScriptPath());
    verifyDimerHybrid("aimnet2term", "aimnet2-torchscript", AIMNet2Force.getTorchScriptPath());
    verifyFixedChargeHybrid("AIMNet2", "aimnet2term", "aimnet2-torchscript",
        AIMNet2Force.getTorchScriptPath());
  }

  /**
   * In {@code all} mode the MLP follows crystal replacement and in-place cell mutation; the cached
   * lambda derivative is invalidated when the cell changes (MACE; UMA below).
   */
  @Test
  public void testMaceAllModeTracksReplacedAndMutatedCells() {
    verifyAllModeCellLifecycle("MACE", "maceterm", "mace-torchscript", MACEForce.getTorchScriptPath());
  }

  @Test
  public void testUmaAllModeTracksReplacedAndMutatedCells() {
    verifyAllModeCellLifecycle("UMA", "umaterm", "uma-torchscript", UMAForce.getTorchScriptPath());
  }

  private void verifyIntraAsuHybrid(String modelName, String modelTerm, String modelPathProperty,
                                    Path modelPath) {
    Assume.assumeTrue("Optional " + modelName + " TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
    ForceFieldEnergy periodicClassical = null;
    ForceFieldEnergy vacuumClassical = null;
    ForceFieldEnergy periodicHybrid = null;
    ForceFieldEnergy vacuumMlp = null;
    try {
      periodicClassical = open("mlp-hybrid-acetamide-periodic.xyz");
      vacuumClassical = open("mlp-hybrid-acetamide-vacuum.xyz");
      periodicHybrid = openWithMlp("mlp-hybrid-acetamide-periodic.xyz", modelTerm,
          modelPathProperty, modelPath);
      vacuumMlp = openWithMlp("mlp-hybrid-acetamide-vacuum.xyz", modelTerm,
          modelPathProperty, modelPath);

      assertEquals(MLPInteractionMode.ASU, periodicHybrid.getMlpInteractionMode());
      assertNull(modelName + " must use an aperiodic MLP boundary", getMlpCrystal(periodicHybrid));
      assertEquals(modelName + " isolated limit defaults to ALL", MLPInteractionMode.ALL,
          vacuumMlp.getMlpInteractionMode());
      assertTrue(modelName + " isolated boundary remains aperiodic",
          getMlpCrystal(vacuumMlp).aperiodic());

      double[] coordinates = periodicClassical.getCoordinates(null);
      double[] periodicGradient = new double[coordinates.length];
      double[] vacuumGradient = new double[coordinates.length];
      double[] hybridGradient = new double[coordinates.length];
      double[] isolatedMlpGradient = new double[coordinates.length];
      double[] directMlpGradient = new double[coordinates.length];
      double periodicEnergy = periodicClassical.energyAndGradient(coordinates, periodicGradient);
      double vacuumEnergy = vacuumClassical.energyAndGradient(coordinates, vacuumGradient);
      double hybridEnergy = periodicHybrid.energyAndGradient(coordinates, hybridGradient);
      double isolatedMlpEnergy = vacuumMlp.energyAndGradient(coordinates, isolatedMlpGradient);
      double directMlpEnergy = vacuumMlp.getMlpForce()
          .energyAndGradient(coordinates, directMlpGradient);

      assertEquals(modelName + " aperiodic limit should be MLP-only", directMlpEnergy,
          isolatedMlpEnergy, TOLERANCE);
      assertEquals(modelName + " aperiodic van der Waals term should be replaced", 0.0,
          vacuumMlp.getVanDerWaalsEnergy(), TOLERANCE);
      assertEquals(modelName + " aperiodic permanent electrostatics should be replaced", 0.0,
          vacuumMlp.getPermanentMultipoleEnergy(), TOLERANCE);
      assertEquals(modelName + " aperiodic polarization should be replaced", 0.0,
          vacuumMlp.getPolarizationEnergy(), TOLERANCE);
      for (int i = 0; i < coordinates.length; i++) {
        assertEquals(modelName + " direct aperiodic gradient component " + i,
            directMlpGradient[i], isolatedMlpGradient[i], 1.0e-3);
      }

      assertEquals(modelName + " hybrid decomposition",
          periodicEnergy - vacuumEnergy + isolatedMlpEnergy, hybridEnergy, TOLERANCE);
      for (int i = 0; i < coordinates.length; i++) {
        double expectedGradient = periodicGradient[i] - vacuumGradient[i] + isolatedMlpGradient[i];
        assertEquals(modelName + " Cartesian gradient component " + i,
            expectedGradient, hybridGradient[i], 1.0e-3);
      }
      for (int component : new int[]{0, 13, 26}) {
        assertHybridFiniteDifference(periodicHybrid, coordinates, hybridGradient, component);
      }
      double initialIsolatedEnergy = periodicHybrid.getMlpForce()
          .energyAndGradient(coordinates, new double[coordinates.length]);
      assertEquals(modelName + " isolated MLP energy must not depend on parent cell",
          isolatedMlpEnergy, initialIsolatedEnergy, TOLERANCE);
      Crystal replacement = new Crystal(40.0, 40.0, 42.0, 90.0, 90.0, 120.0, "H3c");
      periodicHybrid.setCrystal(replacement, false);
      assertNull(modelName + " must remain isolated after parent-cell replacement",
          getMlpCrystal(periodicHybrid));
      assertThrows(IllegalStateException.class, periodicHybrid.getMlpForce()::getdEdL);
      double replacedCellMlpEnergy = periodicHybrid.getMlpForce()
          .energyAndGradient(coordinates, new double[coordinates.length]);
      assertEquals(modelName + " isolated MLP energy after parent-cell replacement",
          initialIsolatedEnergy, replacedCellMlpEnergy, TOLERANCE);

      assertTrue("The replacement cell should accept an in-place mutation",
          replacement.changeUnitCellParameters(41.0, 41.0, 43.0, 90.0, 90.0, 120.0));
      double mutatedCellMlpEnergy = periodicHybrid.getMlpForce()
          .energyAndGradient(coordinates, new double[coordinates.length]);
      assertEquals(modelName + " isolated MLP energy after parent-cell mutation",
          initialIsolatedEnergy, mutatedCellMlpEnergy, TOLERANCE);
    } finally {
      destroy(periodicClassical);
      destroy(vacuumClassical);
      destroy(periodicHybrid);
      destroy(vacuumMlp);
    }
  }

  private void verifyFixedChargeHybrid(String modelName, String modelTerm,
                                       String modelPathProperty, Path modelPath) throws IOException {
    Assume.assumeTrue("Optional " + modelName + " TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
    ForceFieldEnergy periodicClassical = null;
    ForceFieldEnergy isolatedClassical = null;
    ForceFieldEnergy periodicHybrid = null;
    try {
      periodicClassical = open("acetanilide-oplsaa.xyz");
      Path isolatedFile = createOplsVacuumFixture();
      MolecularAssembly isolatedAssembly = new PotentialsUtils().open(isolatedFile.toFile());
      isolatedClassical = isolatedAssembly.getPotentialEnergy();
      periodicHybrid = openWithMlp("acetanilide-oplsaa.xyz", modelTerm,
          modelPathProperty, modelPath, "ASU", false);
      assertTrue("The isolated fixed-charge comparison must be aperiodic",
          isolatedAssembly.getCrystal().aperiodic());

      assertEquals(modelName + " fixed-charge crystal defaults to ASU",
          MLPInteractionMode.ASU, periodicHybrid.getMlpInteractionMode());
      assertNull(modelName + " fixed-charge hybrid has an isolated MLP boundary",
          getMlpCrystal(periodicHybrid));

      double[] coordinates = periodicClassical.getCoordinates(null);
      double[] periodicGradient = new double[coordinates.length];
      double[] isolatedGradient = new double[coordinates.length];
      double[] hybridGradient = new double[coordinates.length];
      double[] mlpGradient = new double[coordinates.length];
      double periodicEnergy = periodicClassical.energyAndGradient(coordinates, periodicGradient);
      double isolatedEnergy = isolatedClassical.energyAndGradient(coordinates, isolatedGradient);
      double hybridEnergy = periodicHybrid.energyAndGradient(coordinates, hybridGradient);
      double mlpEnergy = periodicHybrid.getMlpForce().energyAndGradient(coordinates, mlpGradient);

      assertEquals(modelName + " fixed-charge periodic-minus-isolated decomposition",
          periodicEnergy - isolatedEnergy + mlpEnergy, hybridEnergy, TOLERANCE);
      for (int i = 0; i < coordinates.length; i++) {
        double expectedGradient = periodicGradient[i] - isolatedGradient[i] + mlpGradient[i];
        assertEquals(modelName + " fixed-charge Cartesian gradient component " + i,
            expectedGradient, hybridGradient[i], 1.0e-3);
      }
      for (int component : new int[]{0, 13, 26}) {
        assertHybridFiniteDifference(periodicHybrid, coordinates, hybridGradient, component);
      }
    } finally {
      destroy(periodicClassical);
      destroy(isolatedClassical);
      destroy(periodicHybrid);
    }
  }

  private Path createOplsVacuumFixture() throws IOException {
    Path directory = temporaryFolder.newFolder("opls-vacuum").toPath();
    Path xyz = directory.resolve("acetanilide-oplsaa-vacuum.xyz");
    Files.copy(getResourceFile("acetanilide-oplsaa.xyz").toPath(), xyz);
    Files.copy(getResourceFile("acetanilide-oplsaa.patch").toPath(),
        directory.resolve("acetanilide-oplsaa.patch"));
    Files.writeString(directory.resolve("acetanilide-oplsaa-vacuum.properties"),
        "forcefield OPLS-AAL\npatch acetanilide-oplsaa.patch\n");
    return xyz;
  }

  private void verifyAllModeCellLifecycle(String modelName, String modelTerm,
                                          String modelPathProperty, Path modelPath) {
    Assume.assumeTrue("Optional " + modelName + " TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
    ForceFieldEnergy periodic = null;
    try {
      periodic = openWithMlp("mlp-hybrid-acetamide-periodic.xyz", modelTerm,
          modelPathProperty, modelPath, "ALL", true);
      MLPForce mlpForce = periodic.getMlpForce();
      assertTrue(modelName + " should start with periodic MLP boundaries", getMlpCrystal(periodic) != null);
      double[] coordinates = periodic.getCoordinates(null);
      double[] gradient = new double[coordinates.length];
      mlpForce.energyAndGradient(coordinates, gradient);

      Crystal replacement = new Crystal(40.0, 40.0, 42.0, 90.0, 90.0, 120.0, "P1");
      periodic.setCrystal(replacement, false);
      assertSame(modelName + " should receive the replacement cell", replacement,
          getMlpCrystal(periodic));
      assertThrows(IllegalStateException.class, mlpForce::getdEdL);
      mlpForce.energyAndGradient(coordinates, gradient);

      assertTrue("The replacement cell should accept an in-place mutation",
          replacement.changeUnitCellParameters(41.0, 41.0, 43.0, 90.0, 90.0, 120.0));
      assertThrows(IllegalStateException.class, mlpForce::getdEdL);
      mlpForce.energyAndGradient(coordinates, gradient);
    } finally {
      destroy(periodic);
    }
  }

  private Crystal getMlpCrystal(ForceFieldEnergy energy) {
    if (energy.getMlpForce() instanceof MACEForce maceForce) {
      return maceForce.getCrystal();
    } else if (energy.getMlpForce() instanceof UMAForce umaForce) {
      return umaForce.getCrystal();
    } else if (energy.getMlpForce() instanceof AIMNet2Force aimnet2Force) {
      return aimnet2Force.getCrystal();
    }
    return null;
  }

  private void verifyDimerHybrid(String modelTerm, String modelPathProperty, Path modelPath) {
    ForceFieldEnergy periodic = null;
    ForceFieldEnergy vacuum = null;
    ForceFieldEnergy hybrid = null;
    try {
      periodic = openPeriodicDimer(null, null, null);
      vacuum = open("water-dimer.xyz");
      hybrid = openPeriodicDimer(modelTerm, modelPathProperty, modelPath);
      assertEquals(modelTerm + " defaults to ASU for H3c", MLPInteractionMode.ASU,
          hybrid.getMlpInteractionMode());
      double[] coordinates = periodic.getCoordinates(null);
      double[] periodicGradient = new double[coordinates.length];
      double[] vacuumGradient = new double[coordinates.length];
      double[] hybridGradient = new double[coordinates.length];
      double[] mlpGradient = new double[coordinates.length];
      double periodicEnergy = periodic.energyAndGradient(coordinates, periodicGradient);
      double vacuumEnergy = vacuum.energyAndGradient(coordinates, vacuumGradient);
      double hybridEnergy = hybrid.energyAndGradient(coordinates, hybridGradient);
      // One evaluation of the entire dimer retains its intra-ASU intermolecular MLP interactions.
      double mlpEnergy = hybrid.getMlpForce().energyAndGradient(coordinates, mlpGradient);
      assertEquals(modelTerm + " two-molecule ASU energy decomposition",
          periodicEnergy - vacuumEnergy + mlpEnergy, hybridEnergy, TOLERANCE);
      for (int i = 0; i < coordinates.length; i++) {
        assertEquals(modelTerm + " two-molecule ASU gradient component " + i,
            periodicGradient[i] - vacuumGradient[i] + mlpGradient[i], hybridGradient[i], 1.0e-3);
      }
    } finally {
      destroy(periodic);
      destroy(vacuum);
      destroy(hybrid);
    }
  }

  private ForceFieldEnergy openPeriodicDimer(String modelTerm,
                                             String modelPathProperty, Path modelPath) {
    MolecularAssembly assembly = new PotentialsUtils().open(getResourceFile("water-dimer.xyz"));
    assembly.getPotentialEnergy().destroy();
    assembly.setPotential(null);
    ForceField forceField = assembly.getForceField();
    forceField.getProperties().setProperty("a-axis", 40.0);
    forceField.getProperties().setProperty("b-axis", 40.0);
    forceField.getProperties().setProperty("c-axis", 42.0);
    forceField.getProperties().setProperty("alpha", 90.0);
    forceField.getProperties().setProperty("beta", 90.0);
    forceField.getProperties().setProperty("gamma", 120.0);
    forceField.getProperties().setProperty("spacegroup", "H3c");
    if (modelTerm != null) {
      forceField.getProperties().setProperty(modelTerm, true);
      forceField.getProperties().setProperty(modelPathProperty, modelPath.toString());
    }
    return ForceFieldEnergy.energyFactory(assembly, 1);
  }

  private void destroy(ForceFieldEnergy energy) {
    if (energy != null) {
      energy.destroy();
    }
  }


  private ForceFieldEnergy open(String xyzName) {
    MolecularAssembly assembly = new PotentialsUtils().open(getResourceFile(xyzName));
    return assembly.getPotentialEnergy();
  }


  private ForceFieldEnergy openWithMlp(String xyzName, String modelTerm,
                                       String modelPathProperty, Path modelPath) {
    return openWithMlp(xyzName, modelTerm, modelPathProperty, modelPath, null, false);
  }

  private ForceFieldEnergy openWithMlp(String xyzName, String modelTerm,
                                       String modelPathProperty, Path modelPath,
                                       String interactionMode, boolean forceP1) {
    MolecularAssembly assembly = new PotentialsUtils().open(getResourceFile(xyzName));
    ForceFieldEnergy oldPotential = assembly.getPotentialEnergy();
    if (oldPotential != null) {
      oldPotential.destroy();
    }
    assembly.setPotential(null);
    ForceField forceField = assembly.getForceField();
    forceField.getProperties().setProperty(modelTerm, "true");
    if (interactionMode != null) {
      forceField.getProperties().setProperty("mlp-interactions", interactionMode);
    }
    if (forceP1) {
      forceField.getProperties().setProperty("spacegroup", "P1");
    }
    forceField.getProperties().setProperty(modelPathProperty, modelPath.toString());
    return ForceFieldEnergy.energyFactory(assembly, 1);
  }

  private void assertGradientFiniteDifference(ForceFieldEnergy periodic, ForceFieldEnergy vacuum,
                                               double[] coordinates, double[] periodicGradient,
                                               double[] vacuumGradient, int component) {
    double step = 1.0e-4;
    double[] plus = coordinates.clone();
    double[] minus = coordinates.clone();
    plus[component] += step;
    minus[component] -= step;

    double plusEnergy = periodic.energy(plus, false) - vacuum.energy(plus, false);
    double minusEnergy = periodic.energy(minus, false) - vacuum.energy(minus, false);
    double finiteDifference = (plusEnergy - minusEnergy) / (2.0 * step);
    double analyticGradient = periodicGradient[component] - vacuumGradient[component];
    assertEquals("Periodic-minus-vacuum gradient component " + component,
        finiteDifference, analyticGradient, 2.0e-2);
  }

  private void assertHybridFiniteDifference(ForceFieldEnergy potential, double[] coordinates,
                                            double[] gradient, int component) {
    // AIMNet2 and the mixed profiles run a float32 network behind the float64 interface.
    boolean float32 = potential.getMlpForce() instanceof AIMNet2Force
        || potential.getMlpForce().dtype == ai.djl.ndarray.types.DataType.FLOAT32
        || ((potential.getMlpForce() instanceof MACEForce || potential.getMlpForce() instanceof UMAForce)
            && "mixed".equals(potential.getMlpForce().getMetadataNode().path("precision_profile").asText()));
    // A five-point stencil reduces truncation while retaining a noise-safe float32 displacement.
    double step = float32 ? 1.0e-2 : 1.0e-4;
    double[] energies = new double[4];
    int[] offsets = {-2, -1, 1, 2};
    for (int i = 0; i < offsets.length; i++) {
      double[] displaced = coordinates.clone();
      displaced[component] += offsets[i] * step;
      energies[i] = potential.energy(displaced, false);
    }
    double finiteDifference = (energies[0] - 8 * energies[1] + 8 * energies[2] - energies[3])
        / (12 * step);
    assertEquals("Hybrid gradient finite difference component " + component,
        finiteDifference, gradient[component], float32 ? 5.0e-2 : 1.0e-3);
  }

}
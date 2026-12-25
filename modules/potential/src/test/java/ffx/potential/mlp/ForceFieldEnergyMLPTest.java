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
import ffx.numerics.Potential;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Assume;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Tests verifying polymorphic {@link MLPForce} integration, mutual exclusion, and boundary condition
 * handling in {@link ForceFieldEnergy}.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ForceFieldEnergyMLPTest extends PotentialTest {

  private static class TestForceFieldEnergy extends ForceFieldEnergy {

    private TestForceFieldEnergy(MolecularAssembly molecularAssembly, int numThreads) {
      super(molecularAssembly, numThreads);
    }
  }

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  @Test
  public void testMaceActiveGradientsCoordinateRefreshAndRespa() {
    Path modelPath = TorchScriptModelPath.resolve(
        "MACE-OFF23_medium_f64.pt", "mace.torchscript", "torchscript");
    Assume.assumeTrue("Optional float64 MACE TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
    MolecularAssembly assembly = new PotentialsUtils().open(getResourceFile("mace_water.xyz"));
    assertTrue(assembly.getPotentialEnergy().destroy());
    assembly.setPotential(null);
    assembly.getForceField().getProperties().setProperty("maceterm", true);
    assembly.getForceField().getProperties().setProperty("mace-torchscript", modelPath.toString());
    assembly.getForceField().getProperties().setProperty("lambdaterm", false);
    ForceFieldEnergy energy = new TestForceFieldEnergy(assembly, 1);
    MLPForce force = energy.getMlpForce();
    try {
      assertEquals(MLPInteractionMode.ALL, energy.getMlpInteractionMode());
      double[] coordinates = energy.getCoordinates(null);
      double[] gradient = new double[coordinates.length];
      double fullEnergy = energy.energyAndGradient(coordinates, gradient);
      assertEquals(force.energy(coordinates), fullEnergy, 1.0e-6);
      energy.setLambda(0.25);
      assertEquals("Disabled lambda leaves the model unscaled", 1.0, force.getLambda(), 1.0e-12);
      assertEquals(0.0, energy.getdEdL(), 1.0e-12);

      energy.setEnergyTermState(Potential.STATE.FAST);
      double[] fastGradient = new double[coordinates.length];
      assertEquals(fullEnergy, energy.energyAndGradient(coordinates, fastGradient), 1.0e-6);
      energy.setEnergyTermState(Potential.STATE.SLOW);
      double[] slowGradient = new double[coordinates.length];
      assertEquals(0.0, energy.energyAndGradient(coordinates, slowGradient), 1.0e-12);
      for (int i = 0; i < gradient.length; i++) {
        assertEquals(gradient[i], fastGradient[i], 1.0e-6);
        assertEquals(0.0, slowGradient[i], 1.0e-12);
      }
      energy.setEnergyTermState(Potential.STATE.BOTH);
      coordinates[3] += 0.03;
      double displacedEnergy = energy.energyAndGradient(coordinates, gradient);
      assertTrue("Changed atom coordinates invalidate the retained evaluation",
          Math.abs(displacedEnergy - fullEnergy) > 1.0e-4);
      assertEquals(force.energy(coordinates), displacedEnergy, 1.0e-6);

      Atom[] atoms = assembly.getAtomArray();
      atoms[0].setActive(false);
      double[] activeCoordinates = energy.getCoordinates(null);
      double[] activeGradient = new double[activeCoordinates.length];
      assertEquals(6, energy.getNumberOfVariables());
      assertEquals(displacedEnergy,
          energy.energyAndGradient(activeCoordinates, activeGradient), 1.0e-6);
      for (int i = 0; i < activeGradient.length; i++) {
        assertEquals("Packed active gradient component " + i,
            gradient[i + 3], activeGradient[i], 1.0e-5);
      }

      energy.setLambdaTerm(true);
      energy.setLambda(0.4);
      assertEquals(0.4 * displacedEnergy,
          energy.energyAndGradient(activeCoordinates, activeGradient), 1.0e-6);
      assertEquals(displacedEnergy, energy.getdEdL(), 1.0e-6);
      assertEquals(0.0, energy.getd2EdL2(), 1.0e-12);
      double[] mixedGradient = new double[activeGradient.length];
      energy.getdEdXdL(mixedGradient);
      for (int i = 0; i < activeGradient.length; i++) {
        assertEquals(0.4 * gradient[i + 3], activeGradient[i], 1.0e-5);
        assertEquals(gradient[i + 3], mixedGradient[i], 1.0e-5);
      }
    } finally {
      assertTrue(energy.destroy());
    }
    assertThrows(IllegalStateException.class, () -> force.energy(new double[9]));
  }

  @Test
  public void testMutualExclusionThrowsException() {
    PotentialsUtils potentialsUtils = new PotentialsUtils();
    File file = getResourceFile("mace_water.xyz");

    // Test that enabling both MACETERM and UMATERM throws IllegalArgumentException.
    assertThrows(IllegalArgumentException.class, () -> {
      MolecularAssembly assembly = potentialsUtils.open(file);
      assembly.setPotential(null);
      assembly.getForceField().getProperties().setProperty("maceterm", "true");
      assembly.getForceField().getProperties().setProperty("umaterm", "true");
      new TestForceFieldEnergy(assembly, 1);
    });

    // Test that enabling both MACETERM and AIMNET2TERM throws IllegalArgumentException.
    assertThrows(IllegalArgumentException.class, () -> {
      MolecularAssembly assembly = potentialsUtils.open(file);
      assembly.setPotential(null);
      assembly.getForceField().getProperties().setProperty("maceterm", "true");
      assembly.getForceField().getProperties().setProperty("aimnet2term", "true");
      new TestForceFieldEnergy(assembly, 1);
    });

    // Test that enabling all retained models throws IllegalArgumentException.
    assertThrows(IllegalArgumentException.class, () -> {
      MolecularAssembly assembly = potentialsUtils.open(file);
      assembly.setPotential(null);
      assembly.getForceField().getProperties().setProperty("maceterm", "true");
      assembly.getForceField().getProperties().setProperty("umaterm", "true");
      assembly.getForceField().getProperties().setProperty("aimnet2term", "true");
      new TestForceFieldEnergy(assembly, 1);
    });
  }

  @Test
  public void testAperiodicMACEConfiguration() {
    assumeMaceArtifact();
    PotentialsUtils potentialsUtils = new PotentialsUtils();
    MolecularAssembly assembly = potentialsUtils.open(getResourceFile("mace_water.xyz"));
    assembly.setPotential(null);
    assembly.getForceField().getProperties().setProperty("maceterm", "true");
    ForceFieldEnergy ffe = new TestForceFieldEnergy(assembly, 1);
    assertNotNull(ffe);

    assertTrue("Assembly is aperiodic", assembly.getCrystal().aperiodic());
    MLPForce mlpForce = ffe.getMlpForce();
    assertNotNull("MLPForce must be instantiated", mlpForce);
    assertTrue("MLPForce is a MACEForce instance", mlpForce instanceof MACEForce);
    assertEquals("MACE-OFF23", mlpForce.getModelName());

    // In aperiodic MACE, classical non-bonded terms are disabled
    assertNull("Van der Waals is disabled in aperiodic MACE", ffe.getVdwNode());
    assertNull("PME is disabled in aperiodic MACE", ffe.getPmeNode());

    assertTrue(ffe.destroy());
  }

  @Test
  public void testPeriodicMACEConfiguration() {
    assumeMaceArtifact();
    PotentialsUtils potentialsUtils = new PotentialsUtils();
    MolecularAssembly assembly = potentialsUtils.open(getResourceFile("mace_periodic_water.xyz"));
    assembly.setPotential(null);
    assembly.getForceField().getProperties().setProperty("maceterm", "true");
    ForceFieldEnergy ffe = new TestForceFieldEnergy(assembly, 1);
    assertNotNull(ffe);

    assertFalse("Assembly is periodic", assembly.getCrystal().aperiodic());
    MLPForce mlpForce = ffe.getMlpForce();
    assertNotNull("MLPForce must be instantiated", mlpForce);
    assertTrue("MLPForce is a MACEForce instance", mlpForce instanceof MACEForce);
    assertEquals("MACE-OFF23", mlpForce.getModelName());

    // In periodic MACE, classical non-bonded terms are completely disabled because MACE handles PBC natively
    assertNull("Van der Waals is disabled in periodic MACE", ffe.getVdwNode());
    assertNull("PME is disabled in periodic MACE", ffe.getPmeNode());

    assertTrue(ffe.destroy());
  }

  @Test
  public void testAperiodicUMAConfiguration() {
    assumeUmaArtifact();
    PotentialsUtils potentialsUtils = new PotentialsUtils();
    MolecularAssembly assembly = potentialsUtils.open(getResourceFile("mace_water.xyz"));
    assembly.setPotential(null);
    assembly.getForceField().getProperties().setProperty("umaterm", "true");
    assembly.getForceField().getProperties().setProperty("maceterm", "false");
    ForceFieldEnergy ffe = new TestForceFieldEnergy(assembly, 1);
    assertNotNull(ffe);

    assertTrue("Assembly is aperiodic", assembly.getCrystal().aperiodic());
    MLPForce mlpForce = ffe.getMlpForce();
    assertNotNull("MLPForce must be instantiated", mlpForce);
    assertTrue("MLPForce is an UMAForce instance", mlpForce instanceof UMAForce);
    assertEquals("UMA", mlpForce.getModelName());

    // In aperiodic UMA, classical non-bonded terms are disabled
    assertNull("Van der Waals is disabled in aperiodic UMA", ffe.getVdwNode());
    assertNull("PME is disabled in aperiodic UMA", ffe.getPmeNode());

    assertTrue(ffe.destroy());
  }

  @Test
  public void testPeriodicUMAConfiguration() {
    assumeUmaArtifact();
    PotentialsUtils potentialsUtils = new PotentialsUtils();
    MolecularAssembly assembly = potentialsUtils.open(getResourceFile("mace_periodic_water.xyz"));
    assembly.setPotential(null);
    assembly.getForceField().getProperties().setProperty("umaterm", "true");
    assembly.getForceField().getProperties().setProperty("maceterm", "false");
    ForceFieldEnergy ffe = new TestForceFieldEnergy(assembly, 1);
    assertNotNull(ffe);

    assertFalse("Assembly is periodic", assembly.getCrystal().aperiodic());
    MLPForce mlpForce = ffe.getMlpForce();
    assertNotNull("MLPForce must be instantiated", mlpForce);
    assertTrue("MLPForce is an UMAForce instance", mlpForce instanceof UMAForce);
    assertEquals("UMA", mlpForce.getModelName());

    // In periodic UMA, classical non-bonded terms are completely disabled because UMA handles PBC natively
    assertNull("Van der Waals is disabled in periodic UMA", ffe.getVdwNode());
    assertNull("PME is disabled in periodic UMA", ffe.getPmeNode());

    assertTrue(ffe.destroy());
  }

  @Test
  public void testDeviceConfigurationViaProperties() {
    assumeMaceArtifact();
    PotentialsUtils potentialsUtils = new PotentialsUtils();
    MolecularAssembly assembly = potentialsUtils.open(getResourceFile("mace_water.xyz"));
    assembly.setPotential(null);
    assembly.getForceField().getProperties().setProperty("maceterm", "true");
    assembly.getForceField().getProperties().setProperty("MLP_DEVICE", "cpu");
    ForceFieldEnergy ffe = new TestForceFieldEnergy(assembly, 1);
    assertNotNull(ffe);

    MLPForce mlpForce = ffe.getMlpForce();
    assertNotNull(mlpForce);
    assertTrue(mlpForce instanceof MACEForce);
    assertEquals(Device.cpu(), mlpForce.getDevice());

    assertTrue(ffe.destroy());
  }

  @Test
  public void testTorchScriptPathFromPropertyFileReachesForceFieldEnergy() throws Exception {
    String originalUmaPath = System.getProperty("uma.torchscript");
    String originalGenericPath = System.getProperty("torchscript");
    System.clearProperty("uma.torchscript");
    System.clearProperty("torchscript");
    try {
      Path input = temporaryFolder.getRoot().toPath();
      Path xyz = input.resolve("mace_water.xyz");
      Files.copy(Path.of(getResourcePath("mace_water.xyz")), xyz);
      Path modelPath = input.resolve("configured-model_f32.pt").toAbsolutePath();
      Path genericModelPath = input.resolve("generic-model_f64.pt").toAbsolutePath();
      Files.writeString(input.resolve("mace_water.properties"),
          "forcefield amoeba-water-2003\n"
              + "umaterm false\n"
              + "uma-torchscript " + modelPath + "\n"
              + "torchscript " + genericModelPath + "\n");

      PotentialsUtils potentialsUtils = new PotentialsUtils();
      MolecularAssembly assembly = potentialsUtils.open(xyz.toFile());
      assertNotNull("Property-file fixture must load", assembly);
      ForceField forceField = assembly.getForceField();
      assertEquals(modelPath, UMAForce.getTorchScriptPath(forceField));

      assembly.setPotential(null);
      forceField.getProperties().setProperty("umaterm", "true");
      IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
          () -> new TestForceFieldEnergy(assembly, 1));
      assertTrue("ForceFieldEnergy must use the property-file model path",
          exception.getMessage().contains(modelPath.toString()));
    } finally {
      restoreSystemProperty("uma.torchscript", originalUmaPath);
      restoreSystemProperty("torchscript", originalGenericPath);
    }
  }

  @Test
  public void testRelativeTorchScriptPathFromPropertyFileReachesForceFieldEnergy() throws Exception {
    String originalUmaPath = System.getProperty("uma.torchscript");
    String originalGenericPath = System.getProperty("torchscript");
    String originalBasedir = System.getProperty("basedir");
    System.clearProperty("uma.torchscript");
    System.clearProperty("torchscript");
    try {
      Path input = temporaryFolder.getRoot().toPath();
      Path mlp = Files.createDirectory(input.resolve("mlp"));
      Path modelPath = mlp.resolve("missing-relative-model_f64.pt");
      System.setProperty("basedir", input.toString());
      Path xyz = input.resolve("mace_water.xyz");
      Files.copy(Path.of(getResourcePath("mace_water.xyz")), xyz);
      Files.writeString(input.resolve("mace_water.properties"),
          "forcefield amoeba-water-2003\n"
              + "umaterm false\n"
              + "torchscript " + modelPath.getFileName() + "\n");

      MolecularAssembly assembly = new PotentialsUtils().open(xyz.toFile());
      assertNotNull("Property-file fixture must load", assembly);
      assertEquals(modelPath, UMAForce.getTorchScriptPath(assembly.getForceField()));
      assembly.setPotential(null);
      assembly.getForceField().getProperties().setProperty("umaterm", "true");
      IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
          () -> new TestForceFieldEnergy(assembly, 1));
      assertTrue("ForceFieldEnergy must use the mlp fallback path",
          exception.getMessage().contains(modelPath.toString()));
    } finally {
      restoreSystemProperty("uma.torchscript", originalUmaPath);
      restoreSystemProperty("torchscript", originalGenericPath);
      restoreSystemProperty("basedir", originalBasedir);
    }
  }

  @Test
  public void testRelativeTorchScriptSystemPropertyReachesForceFieldEnergy() throws Exception {
    String originalUmaPath = System.getProperty("uma.torchscript");
    String originalGenericPath = System.getProperty("torchscript");
    String originalBasedir = System.getProperty("basedir");
    System.clearProperty("uma.torchscript");
    try {
      Path input = temporaryFolder.getRoot().toPath();
      Path mlp = Files.createDirectory(input.resolve("mlp"));
      Path modelPath = mlp.resolve("command-line-model_f64.pt");
      System.setProperty("basedir", input.toString());
      System.setProperty("torchscript", modelPath.getFileName().toString());
      Path xyz = input.resolve("mace_water.xyz");
      Files.copy(Path.of(getResourcePath("mace_water.xyz")), xyz);
      Files.writeString(input.resolve("mace_water.properties"),
          "forcefield amoeba-water-2003\n"
              + "umaterm false\n");

      MolecularAssembly assembly = new PotentialsUtils().open(xyz.toFile());
      assertNotNull("Property-file fixture must load", assembly);
      assertEquals(modelPath, UMAForce.getTorchScriptPath(assembly.getForceField()));
      assembly.setPotential(null);
      assembly.getForceField().getProperties().setProperty("umaterm", "true");
      IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
          () -> new TestForceFieldEnergy(assembly, 1));
      assertTrue("ForceFieldEnergy must use the system-property mlp fallback path",
          exception.getMessage().contains(modelPath.toString()));
    } finally {
      restoreSystemProperty("uma.torchscript", originalUmaPath);
      restoreSystemProperty("torchscript", originalGenericPath);
      restoreSystemProperty("basedir", originalBasedir);
    }
  }

  private static void restoreSystemProperty(String property, String value) {
    if (value == null) {
      System.clearProperty(property);
    } else {
      System.setProperty(property, value);
    }
  }


  private void assumeMaceArtifact() {
    Path modelPath = MACEForce.getTorchScriptPath();
    Assume.assumeTrue("Optional MACE TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
  }

  private void assumeUmaArtifact() {
    Path modelPath = UMAForce.getTorchScriptPath();
    Assume.assumeTrue("Optional UMA TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
  }
}

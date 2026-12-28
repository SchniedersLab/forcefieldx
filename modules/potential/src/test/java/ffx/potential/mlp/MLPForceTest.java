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
import ai.djl.ndarray.types.DataType;
import com.fasterxml.jackson.databind.JsonNode;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.AtomType;
import ffx.potential.utils.PotentialTest;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Assume;
import org.junit.Test;

import javax.annotation.Nullable;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Unit tests for the abstract {@link MLPForce} base class.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPForceTest extends PotentialTest {

  private static class DummyMLPForce extends MLPForce {

    private final double baseEnergy;
    private final double[] baseForces;

    DummyMLPForce(Atom[] atoms, double baseEnergy, double[] baseForces) {
      super(atoms);
      this.baseEnergy = baseEnergy;
      this.baseForces = baseForces.clone();
    }

    DummyMLPForce(Atom[] atoms, double baseEnergy, double[] baseForces, @Nullable DataType dtype) {
      super(atoms, dtype);
      this.baseEnergy = baseEnergy;
      this.baseForces = baseForces.clone();
    }

    DummyMLPForce(Atom[] atoms, double baseEnergy, double[] baseForces, @Nullable DataType dtype,
        @Nullable String metadata) {
      super(atoms, dtype, metadata);
      this.baseEnergy = baseEnergy;
      this.baseForces = baseForces.clone();
    }

    DummyMLPForce(Atom[] atoms, double baseEnergy, double[] baseForces, @Nullable DataType dtype,
        @Nullable JsonNode metadataNode) {
      super(atoms, dtype, metadataNode);
      this.baseEnergy = baseEnergy;
      this.baseForces = baseForces.clone();
    }

    @Override
    public String getModelName() {
      return "DummyMLP";
    }

    @Override
    protected double evaluateModel(double[] coordinates, @Nullable double[] gradient) {
      if (gradient != null) {
        System.arraycopy(baseForces, 0, gradient, 0, coordinateCount);
      }
      return baseEnergy;
    }

    @Override
    public void setCrystal(@Nullable Crystal crystal) {
      // This model does not depend on the boundary conditions.
    }
  }

  /** Lambda does not scale the first part of this energy. */
  private static class DummyFixedPartForce extends DummyMLPForce {

    DummyFixedPartForce(Atom[] atoms, double baseEnergy, double[] baseForces) {
      super(atoms, baseEnergy, baseForces);
    }

    @Override
    protected double getLambdaIndependentEnergy() {
      return -7.0;
    }

    @Override
    protected void addLambdaIndependentGradient(double[] gradient) {
      for (int i = 0; i < coordinateCount; i++) {
        gradient[i] += 0.5;
      }
    }
  }

  @Test
  public void testLambdaIndependentEnergy() {
    try (DummyMLPForce force = new DummyFixedPartForce(createAtoms(1), 10.0, new double[]{1.0, 2.0, 3.0})) {
      force.setLambda(0.25);
      double[] gradient = new double[3];
      assertEquals(-4.5, force.energyAndGradient(new double[3], gradient), 1.0e-12);
      assertEquals(-4.5, force.energy(new double[3]), 1.0e-12);
      org.junit.Assert.assertArrayEquals(new double[]{0.75, 1.0, 1.25}, gradient, 1.0e-12);
      assertEquals(10.0, force.getdEdL(), 1.0e-12);
      double[] mixed = new double[3];
      force.getdEdXdL(mixed);
      org.junit.Assert.assertArrayEquals(new double[]{1.0, 2.0, 3.0}, mixed, 1.0e-12);
    }
  }

  private static Atom[] createAtoms(int nAtoms) {
    Atom[] atoms = new Atom[nAtoms];
    for (int i = 0; i < nAtoms; i++) {
      atoms[i] = new Atom("A" + (i + 1));
      atoms[i].setXYZ(new double[3]);
    }
    return atoms;
  }

  @Test
  public void testMLPDeviceParsing() {
    assertEquals(Device.cpu(), MLPDevice.parseDevice(null));
    assertEquals(Device.cpu(), MLPDevice.parseDevice(""));
    assertEquals(Device.cpu(), MLPDevice.parseDevice("   "));
    assertEquals(Device.cpu(), MLPDevice.parseDevice("cpu"));
    assertEquals(Device.cpu(), MLPDevice.parseDevice("CPU"));

    assertEquals(Device.of("mps", -1), MLPDevice.parseDevice("mps"));
    assertEquals(Device.of("mps", -1), MLPDevice.parseDevice("MPS"));
    assertEquals(Device.of("mps", -1), MLPDevice.parseDevice("metal"));
    assertEquals(Device.of("mps", 0), MLPDevice.parseDevice("mps:0"));
    assertEquals(Device.of("mps", 1), MLPDevice.parseDevice("mps:1"));

    assertEquals(Device.of("gpu", -1), MLPDevice.parseDevice("cuda"));
    assertEquals(Device.of("gpu", -1), MLPDevice.parseDevice("CUDA"));
    assertEquals(Device.of("gpu", -1), MLPDevice.parseDevice("gpu"));
    assertEquals(Device.of("gpu", 0), MLPDevice.parseDevice("cuda:0"));
    assertEquals(Device.of("gpu", 1), MLPDevice.parseDevice("cuda:1"));
    assertEquals(Device.of("gpu", 0), MLPDevice.parseDevice("gpu:0"));
    assertEquals(Device.of("gpu", 1), MLPDevice.parseDevice("gpu:1"));

    assertThrows(IllegalArgumentException.class, () -> MLPDevice.parseDevice("cuda:invalid"));
  }

  @Test
  public void testMLPDeviceResolution() {
    String original = System.getProperty("mlp.device");
    try {
      System.clearProperty("mlp.device");
      CompositeConfiguration config = new CompositeConfiguration();
      config.addProperty("MLP_DEVICE", "mps");
      MLPDevice.Resolution fromForceField = MLPDevice.resolve(config);
      assertEquals(Device.of("mps", -1), fromForceField.device());
      assertTrue(fromForceField.source().contains("MLP_DEVICE"));

      // The system property outranks the force field property.
      System.setProperty("mlp.device", "cuda:1");
      MLPDevice.Resolution fromSystem = MLPDevice.resolve(config);
      assertEquals(Device.of("gpu", 1), fromSystem.device());
      assertTrue(fromSystem.source().contains("mlp.device"));

      // Model-specific and generic keys are not consulted.
      System.clearProperty("mlp.device");
      CompositeConfiguration ignored = new CompositeConfiguration();
      ignored.addProperty("MACE_DEVICE", "cuda:1");
      ignored.addProperty("TORCH_DEVICE", "cuda:1");
      ignored.addProperty("DEVICE", "cuda:1");
      ignored.addProperty("device", "cuda:1");
      System.setProperty("mace.device", "cuda:1");
      System.setProperty("device", "cuda:1");
      MLPDevice.Resolution defaulted = MLPDevice.resolve(ignored);
      assertEquals(Device.cpu(), defaulted.device());
      assertEquals("default", defaulted.source());
    } finally {
      System.clearProperty("mace.device");
      System.clearProperty("device");
      if (original == null) {
        System.clearProperty("mlp.device");
      } else {
        System.setProperty("mlp.device", original);
      }
    }
  }

  @Test
  public void testMLPDeviceAutoAndValidation() {
    boolean cuda = Engine.getEngine("PyTorch").getGpuCount() > 0;
    Device auto = MLPDevice.parseDevice("auto");
    assertEquals(cuda ? Device.of("gpu", -1) : Device.cpu(), auto);
    assertEquals(auto, MLPDevice.parseDevice(" AUTO "));

    assertEquals(Device.cpu(), MLPDevice.validate(Device.cpu(), MLPDevice.CPU_AND_CUDA, "Test"));
    assertThrows(IllegalArgumentException.class,
        () -> MLPDevice.validate(Device.of("mps", -1), MLPDevice.CPU_AND_CUDA, "Test"));
    assertEquals(Device.of("mps", -1),
        MLPDevice.validate(Device.of("mps", -1), MLPDevice.CPU_CUDA_AND_MPS, "Test"));
    assertThrows(IllegalArgumentException.class,
        () -> MLPDevice.validate(Device.of("gpu", -2), MLPDevice.CPU_AND_CUDA, "Test"));
    // An out-of-range CUDA index (or any CUDA request without CUDA) is rejected with a clear message.
    IllegalArgumentException missing = assertThrows(IllegalArgumentException.class,
        () -> MLPDevice.validate(Device.of("cuda", 99), MLPDevice.CPU_AND_CUDA, "Test"));
    assertTrue(missing.getMessage(), missing.getMessage().contains("CUDA device"));
    if (cuda) {
      assertEquals(Device.of("gpu", 0), MLPDevice.validate(Device.of("cuda", 0), MLPDevice.CPU_AND_CUDA, "Test"));
      // Without an index, a process that is not part of a parallel job uses the first device.
      assertEquals(Device.of("gpu", 0), MLPDevice.validate(Device.of("gpu", -1), MLPDevice.CPU_AND_CUDA, "Test"));
    }

    assertTrue(MLPDevice.matches(Device.of("gpu", -1), Device.of("gpu", 2)));
    assertTrue(MLPDevice.matches(Device.of("cuda", 0), Device.of("gpu", 0)));
    assertFalse(MLPDevice.matches(Device.of("gpu", 0), Device.of("gpu", 1)));
    assertFalse(MLPDevice.matches(Device.cpu(), Device.of("gpu", 0)));
  }

  @Test
  public void testMLPDataTypeParsing() {
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType(null));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType(""));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("   "));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("float32"));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("f32"));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("float"));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("FLOAT32"));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("torch.float32"));
    assertEquals(DataType.FLOAT32, MLPForce.parseDataType("torch.float"));

    assertEquals(DataType.FLOAT64, MLPForce.parseDataType("float64"));
    assertEquals(DataType.FLOAT64, MLPForce.parseDataType("f64"));
    assertEquals(DataType.FLOAT64, MLPForce.parseDataType("double"));
    assertEquals(DataType.FLOAT64, MLPForce.parseDataType("FLOAT64"));
    assertEquals(DataType.FLOAT64, MLPForce.parseDataType("torch.float64"));
    assertEquals(DataType.FLOAT64, MLPForce.parseDataType("torch.double"));

    assertThrows(IllegalArgumentException.class, () -> MLPForce.parseDataType("int32"));
    assertThrows(IllegalArgumentException.class, () -> MLPForce.parseDataType("invalid"));
  }

  @Test
  public void testConstructorWithDataType() {
    int nAtoms = 2;
    double baseEnergy = 10.0;
    double[] baseForces = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

    try (DummyMLPForce mlpDefault = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces)) {
      assertEquals(DataType.FLOAT32, mlpDefault.getDataType());
    }

    try (DummyMLPForce mlpF32 = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces, DataType.FLOAT32)) {
      assertEquals(DataType.FLOAT32, mlpF32.getDataType());
    }

    try (DummyMLPForce mlpF64 = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces, DataType.FLOAT64)) {
      assertEquals(DataType.FLOAT64, mlpF64.getDataType());
    }

    assertThrows(IllegalArgumentException.class,
        () -> new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces, DataType.INT32));
  }

  @Test
  public void testMetadata() {
    assertNull(MLPForce.readMetadata(null));
    assertNull(MLPForce.readMetadata(Path.of("non_existent_file.pt")));
    assertNull(MLPForce.readMetadataNode(null));
    assertNull(MLPForce.readMetadataNode(Path.of("non_existent_file.pt")));

    int nAtoms = 2;
    double baseEnergy = 10.0;
    double[] baseForces = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

    try (DummyMLPForce mlpNoMeta = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces)) {
      assertNull(mlpNoMeta.getMetadata());
      assertNull(mlpNoMeta.getMetadataNode());
    }

    try (DummyMLPForce mlpWithMeta = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces,
        DataType.FLOAT32, "{\"test\": \"meta\"}")) {
      assertNotNull(mlpWithMeta.getMetadataNode());
      assertEquals("meta", mlpWithMeta.getMetadataNode().get("test").asText());
      assertNotNull(mlpWithMeta.getMetadata());
      assertTrue(mlpWithMeta.getMetadata().contains("\"test\" : \"meta\""));
    }
  }

  private static Atom[] createWaterAtoms() {
    AtomType oType = new AtomType(1, 1, "O", "Oxygen", 8, 15.999, 0);
    AtomType hType = new AtomType(2, 2, "H", "Hydrogen", 1, 1.008, 0);
    Atom[] water = new Atom[]{
        new Atom(1, "O", oType, new double[]{0.0, 0.0, 0.0}),
        new Atom(2, "H1", hType, new double[]{0.0, 0.757, 0.586}),
        new Atom(3, "H2", hType, new double[]{0.0, -0.757, 0.586})
    };
    return water;
  }


  @Test
  public void testMACEForceDeviceExecution() {
    Path modelPath = MACEForce.getTorchScriptPath();
    Assume.assumeTrue("Optional MACE TorchScript artifact is missing: " + modelPath,
        Files.isRegularFile(modelPath));
    Atom[] water = createWaterAtoms();

    // Test CPU execution
    try (MACEForce maceCpu = new MACEForce(water, Device.cpu())) {
      assertEquals(Device.cpu(), maceCpu.getDevice());
      double eCpu = maceCpu.energy(false, false);
      assertTrue(Double.isFinite(eCpu));
    }

    // MPS is not supported by MACE (float64 interface).
    assertThrows(IllegalArgumentException.class, () -> new MACEForce(water, Device.of("mps", -1)));
  }

  @Test
  public void testConstructorAndGetters() {
    int nAtoms = 3;
    double baseEnergy = 42.5;
    double[] baseForces = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};

    try (DummyMLPForce mlp = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces)) {
      assertEquals(3, mlp.getAtomCount());
      assertEquals(9, mlp.getCoordinateCount());
      assertEquals("DummyMLP", mlp.getModelName());
      assertEquals(1.0, mlp.getLambda(), 1e-12);
      assertFalse(mlp.dEdLZeroAtEnds());
      assertNotNull(mlp.getAtoms());
      assertEquals(3, mlp.getAtoms().length);
    }

    assertThrows(IllegalArgumentException.class, () -> new DummyMLPForce(null, baseEnergy, baseForces));
    assertThrows(IllegalArgumentException.class, () -> new DummyMLPForce(new Atom[0], baseEnergy, baseForces));
    assertThrows(IllegalArgumentException.class, () -> new DummyMLPForce(new Atom[]{null}, baseEnergy, baseForces));
  }

  @Test
  public void testCoordinateValidation() {
    int nAtoms = 2;
    double[] forces = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6};
    try (DummyMLPForce mlp = new DummyMLPForce(createAtoms(nAtoms), 10.0, forces)) {
      assertThrows(IllegalArgumentException.class, () -> mlp.energy(null));
      assertThrows(IllegalArgumentException.class, () -> mlp.energy(new double[5]));
      assertThrows(IllegalArgumentException.class, () -> mlp.energy(new double[7]));
      assertThrows(IllegalArgumentException.class, () -> mlp.energy(new double[]{0.0, Double.NaN, 0.0, 0.0, 0.0, 0.0}));
      assertThrows(IllegalArgumentException.class, () -> mlp.energy(new double[]{0.0, Double.POSITIVE_INFINITY, 0.0, 0.0, 0.0, 0.0}));

      double[] validCoords = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
      assertThrows(IllegalArgumentException.class, () -> mlp.energyAndGradient(validCoords, null));
      assertThrows(IllegalArgumentException.class, () -> mlp.energyAndGradient(validCoords, new double[4]));
    }
  }

  @Test
  public void testEnergyAndGradientEvaluation() {
    int nAtoms = 2;
    double baseEnergy = -15.25;
    double[] baseForces = {1.5, -2.5, 3.5, -4.5, 5.5, -6.5};
    double[] coords = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};

    try (DummyMLPForce mlp = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces)) {
      double e = mlp.energy(coords);
      assertEquals(baseEnergy, e, 1e-12);

      double[] grad = new double[6];
      double e2 = mlp.energyAndGradient(coords, grad);
      assertEquals(baseEnergy, e2, 1e-12);
      for (int i = 0; i < 6; i++) {
        assertEquals(baseForces[i], grad[i], 1e-12);
      }
    }
  }

  @Test
  public void testLambdaScalingAndDerivatives() {
    int nAtoms = 2;
    double baseEnergy = 20.0;
    double[] baseForces = {2.0, 4.0, 6.0, 8.0, 10.0, 12.0};
    double[] coords = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};

    try (DummyMLPForce mlp = new DummyMLPForce(createAtoms(nAtoms), baseEnergy, baseForces)) {
      // Before evaluation, getdEdL must throw
      assertThrows(IllegalStateException.class, mlp::getdEdL);
      assertThrows(IllegalStateException.class, () -> mlp.getdEdXdL(new double[6]));

      double[] grad = new double[6];
      mlp.energyAndGradient(coords, grad);

      // Verify derivatives at lambda = 1.0
      assertEquals(baseEnergy, mlp.getdEdL(), 1e-12);
      assertEquals(0.0, mlp.getd2EdL2(), 1e-12);

      double[] mixedGrad = new double[6];
      mlp.getdEdXdL(mixedGrad);
      for (int i = 0; i < 6; i++) {
        assertEquals(baseForces[i], mixedGrad[i], 1e-12);
      }

      // Test scaling at lambda = 0.5
      mlp.setLambda(0.5);
      assertEquals(0.5, mlp.getLambda(), 1e-12);
      double eScaled = mlp.energyAndGradient(coords, grad);
      assertEquals(0.5 * baseEnergy, eScaled, 1e-12);
      for (int i = 0; i < 6; i++) {
        assertEquals(0.5 * baseForces[i], grad[i], 1e-12);
      }
      assertEquals(baseEnergy, mlp.getdEdL(), 1e-12);
      assertEquals(0.0, mlp.getd2EdL2(), 1e-12);

      // Invalid lambdas
      assertThrows(IllegalArgumentException.class, () -> mlp.setLambda(-0.1));
      assertThrows(IllegalArgumentException.class, () -> mlp.setLambda(1.1));
      assertThrows(IllegalArgumentException.class, () -> mlp.setLambda(Double.NaN));
    }
  }

  @Test
  public void testAtomBackedEvaluation() {
    Atom atom1 = new Atom("C1");
    atom1.setXYZ(new double[]{1.0, 2.0, 3.0});
    Atom atom2 = new Atom("O1");
    atom2.setXYZ(new double[]{4.0, 5.0, 6.0});

    Atom[] atoms = {atom1, atom2};
    double baseEnergy = 50.0;
    double[] baseForces = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6};

    try (DummyMLPForce mlp = new DummyMLPForce(atoms, baseEnergy, baseForces)) {
      assertNotNull(mlp.getAtoms());
      assertEquals(2, mlp.getAtoms().length);

      double e = mlp.energy(true, false);
      assertEquals(baseEnergy, e, 1e-12);

      double[] grad = new double[3];
      atom1.getXYZGradient(grad);
      assertEquals(0.1, grad[0], 1e-12);
      assertEquals(0.2, grad[1], 1e-12);
      assertEquals(0.3, grad[2], 1e-12);

      atom2.getXYZGradient(grad);
      assertEquals(0.4, grad[0], 1e-12);
      assertEquals(0.5, grad[1], 1e-12);
      assertEquals(0.6, grad[2], 1e-12);

      // Verify atom-backed getdEdXdL with all active atoms
      double[] mixedGrad = new double[6];
      mlp.getdEdXdL(mixedGrad);
      for (int i = 0; i < 6; i++) {
        assertEquals(baseForces[i], mixedGrad[i], 1e-12);
      }

      // Verify atom-backed getdEdXdL when an atom is inactive
      atom1.setActive(false);
      double[] mixedGradInactive = new double[3];
      mlp.getdEdXdL(mixedGradInactive);
      assertEquals(baseForces[3], mixedGradInactive[0], 1e-12);
      assertEquals(baseForces[4], mixedGradInactive[1], 1e-12);
      assertEquals(baseForces[5], mixedGradInactive[2], 1e-12);
    }
  }

  @Test
  public void testLifecycleAndClose() {
    DummyMLPForce mlp = new DummyMLPForce(createAtoms(1), 1.0, new double[]{0.0, 0.0, 0.0});
    mlp.close();

    double[] coords = {0.0, 0.0, 0.0};
    assertThrows(IllegalStateException.class, () -> mlp.energy(coords));
    assertThrows(IllegalStateException.class, () -> mlp.energyAndGradient(coords, new double[3]));
    assertThrows(IllegalStateException.class, mlp::getdEdL);
    assertThrows(IllegalStateException.class, () -> mlp.getdEdXdL(new double[3]));
  }
}

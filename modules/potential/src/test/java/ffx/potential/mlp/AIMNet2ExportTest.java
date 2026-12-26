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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;

import ai.djl.Device;
import ai.djl.engine.Engine;
import ai.djl.ndarray.NDArray;
import ai.djl.ndarray.NDList;
import ai.djl.ndarray.NDManager;
import ai.djl.ndarray.types.DataType;
import ai.djl.ndarray.types.Shape;
import ai.djl.pytorch.engine.PtNDArray;
import ai.djl.pytorch.engine.PtSymbolBlock;
import ai.djl.pytorch.jni.IValueUtils;
import ai.djl.pytorch.jni.JniUtils;
import ai.djl.repository.zoo.Criteria;
import ai.djl.repository.zoo.ZooModel;
import ai.djl.training.GradientCollector;
import ai.djl.translate.NoopTranslator;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import ffx.potential.utils.PotentialTest;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import java.util.logging.Logger;
import org.junit.Assume;
import org.junit.Test;

/**
 * CPU runtime qualification of optional AIMNet2 double-interface dictionary exports.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AIMNet2ExportTest extends PotentialTest {

  private static final Logger logger = Logger.getLogger(AIMNet2ExportTest.class.getName());

  // Native AIMNet2-2025 mixed calculator, torch 2.7.1 (aimnet2-reference.json, case "water").
  private static final double WATER_ENERGY_EV = -2078.9042771806676;
  // Mixed profile versus the native mixed-precision calculator. The float32 network rounds
  // differently on different CPUs. Java/DJL agrees with the native result to 4e-9 eV and 6e-8 eV/A
  // on the machine that made the reference (arm64), while on an older x86 Linux machine the water
  // energy differs by 2.95e-6 eV/atom. The float64 export differs from the float32 one by 1.5e-6
  // eV/atom and 2.5e-6 eV/A. These tolerances follow AIMNet2PeriodicTest (energy per atom, forces
  // for isolated systems); a wiring error changes the energy by 1e-3 eV or more.
  private static final double ENERGY_TOLERANCE_PER_ATOM = 1.0e-5;
  private static final double FORCE_TOLERANCE = 2.0e-5;
  private static final int WATER_ATOMS = 3;

  @Test
  public void testWaterEnergyAndForcesTwice() throws Exception {
    Path modelPath = AIMNet2Force.getTorchScriptPath();
    Assume.assumeTrue("Optional AIMNet2 export is missing: " + modelPath,
        !Files.notExists(modelPath, LinkOption.NOFOLLOW_LINKS));
    assertTrue("Present AIMNet2 export must be a readable regular file: " + modelPath,
        Files.isRegularFile(modelPath) && Files.isReadable(modelPath));
    JsonNode metadata = MLPForce.readMetadataNode(modelPath);
    assertNotNull("Embedded model provenance", metadata);
    assertEquals("float64", metadata.path("export_dtype").asText());
    assertEquals(AIMNet2Force.INTERFACE_VERSION, metadata.path("interface_version").asInt());
    String precision = metadata.path("precision_profile").asText();
    if (precision.isEmpty()
        && metadata.path("precision").asText().contains("float32 geometry/network")) {
      precision = "mixed";
    }
    assertTrue("Expected mixed or f64 profile", precision.equals("mixed") || precision.equals("f64"));
    if ("mixed".equals(precision)) {
      assertTrue(metadata.path("precision").asText().contains("float32 geometry/network"));
    } else {
      assertTrue(metadata.path("precision").asText().contains("float64 throughout"));
    }
    assertEquals("float64 coordinates/cell/strain and energy; forces and virial by caller autograd",
        metadata.path("precision_policy").path("ffx_interface").asText());
    JsonNode referenceForces = "mixed".equals(precision) ? waterReferenceForces() : null;

    Engine engine = Engine.getEngine("PyTorch");
    logger.info(String.format("AIMNet2 runtime: Java %s, DJL %s, PyTorch %s, CPU",
        System.getProperty("java.runtime.version"), Engine.getDjlVersion(), engine.getVersion()));
    Criteria<NDList, NDList> criteria = Criteria.builder()
        .setTypes(NDList.class, NDList.class)
        .optModelPath(modelPath)
        .optEngine("PyTorch")
        .optDevice(Device.cpu())
        .optOption("trainParam", "true")
        .optTranslator(new NoopTranslator())
        .build();
    try (ZooModel<NDList, NDList> model = criteria.loadModel()) {
      PtSymbolBlock block = (PtSymbolBlock) model.getBlock();
      boolean originalGradMode = JniUtils.isGradMode();
      try {
        for (boolean gradMode : new boolean[]{false, true}) {
          JniUtils.setGradMode(gradMode);
          try (NDManager manager = model.getNDManager().newSubManager()) {
            Map<String, PtNDArray> data = waterInput(manager);
            PtNDArray strain = (PtNDArray) manager.zeros(new Shape(3, 3), DataType.FLOAT64);
            data.put("strain", strain);
            NDList input = new NDList();
            for (String name : AIMNet2Force.FORWARD_ARGUMENTS) {
              input.add(data.get(name));
            }
            PtNDArray coord = data.get("coord");
            coord.setRequiresGradient(true);
            strain.setRequiresGradient(true);
            double energyEV;
            double[] forceComponents = new double[9];
            double[] virial;
            try (GradientCollector collector = engine.newGradientCollector()) {
              NDList output = IValueUtils.forward(block, input, true);
              assertEquals("Expected a single energy tensor", 1, output.size());
              NDArray energy = output.get(0);
              assertEquals("Scalar energy", new Shape(), energy.getShape());
              assertEquals(DataType.FLOAT64, energy.getDataType());
              collector.backward(energy);
              energyEV = energy.toDoubleArray()[0];
              double[] gradient = coord.getGradient().toDoubleArray();
              assertEquals(new Shape(4, 3), coord.getGradient().getShape());
              for (int i = 0; i < 9; i++) {
                forceComponents[i] = -gradient[i];
              }
              virial = strain.getGradient().toDoubleArray();
            }
            assertEquals("Caller grad mode must be restored", gradMode, JniUtils.isGradMode());
            assertTrue("Finite water energy", Double.isFinite(energyEV));
            if ("mixed".equals(precision)) {
              assertEquals("Water energy (eV)", WATER_ENERGY_EV, energyEV,
                  WATER_ATOMS * ENERGY_TOLERANCE_PER_ATOM);
            }
            double maxForceError = 0.0;
            for (int atom = 0; atom < 3; atom++) {
              for (int axis = 0; axis < 3; axis++) {
                double actual = forceComponents[3 * atom + axis];
                assertTrue("Finite water force", Double.isFinite(actual));
                if (referenceForces != null) {
                  double expected = referenceForces.get(atom).get(axis).doubleValue();
                  assertEquals("Water force (eV/angstrom), atom " + atom + ", axis " + axis,
                      expected, actual, FORCE_TOLERANCE);
                  maxForceError = Math.max(maxForceError, Math.abs(expected - actual));
                }
              }
            }
            // Isolated virial: sym(sum_i r_i (x) dE/dr_i).
            double[] x = {0, 0, 0.119, 0, 0.763, -0.477, 0, -0.763, -0.477};
            for (int a = 0; a < 3; a++) {
              for (int b = 0; b < 3; b++) {
                double w = 0;
                for (int atom = 0; atom < 3; atom++) {
                  w += 0.5 * (x[3 * atom + a] * -forceComponents[3 * atom + b]
                      + x[3 * atom + b] * -forceComponents[3 * atom + a]);
                }
                assertEquals("Isolated virial (" + a + "," + b + ")", w, virial[3 * a + b], 1.0e-9);
              }
            }
            logger.info(String.format(
                "AIMNet2 %s water (caller grad=%s): E=%.12f eV, max |dF|=%.9g eV/angstrom",
                precision, gradMode, energyEV, maxForceError));
          }
        }
      } finally {
        JniUtils.setGradMode(originalGradMode);
      }
    }
  }

  private static JsonNode waterReferenceForces() throws Exception {
    try (InputStream stream = AIMNet2ExportTest.class.getResourceAsStream("/aimnet2-reference.json")) {
      assertNotNull("Missing AIMNet2 reference resource", stream);
      JsonNode cases = new ObjectMapper().readTree(stream).path("cases");
      assertTrue("Reference cases must be an array", cases.isArray());
      for (JsonNode reference : cases) {
        if ("water".equals(reference.path("name").asText())) {
          assertTrue(reference.path("energy_ev").isNumber());
          assertEquals(WATER_ENERGY_EV, reference.get("energy_ev").doubleValue(), 1.0e-12);
          JsonNode forces = reference.path("forces_ev_per_angstrom");
          assertTrue(forces.isArray());
          assertEquals(3, forces.size());
          for (JsonNode row : forces) {
            assertTrue(row.isArray());
            assertEquals(3, row.size());
            for (JsonNode component : row) {
              assertTrue(component.isNumber() && Double.isFinite(component.doubleValue()));
            }
          }
          return forces;
        }
      }
      throw new AssertionError("Missing water entry in aimnet2-reference.json");
    }
  }

  private static Map<String, PtNDArray> waterInput(NDManager manager) {
    Map<String, PtNDArray> data = new HashMap<>();
    data.put("numbers", (PtNDArray) manager.create(new int[]{8, 1, 1, 0}));
    data.put("coord", (PtNDArray) manager.create(new double[]{
        0, 0, 0.119, 0, 0.763, -0.477, 0, -0.763, -0.477, 0, 0, 0
    }, new Shape(4, 3)));
    data.put("charge", (PtNDArray) manager.create(new float[]{0}));
    data.put("mol_idx", (PtNDArray) manager.create(new long[4]));
    data.put("cell", (PtNDArray) manager.create(new double[]{1, 0, 0, 0, 1, 0, 0, 0, 1},
        new Shape(3, 3)));
    data.put("pbc", (PtNDArray) manager.create(new boolean[3]));
    for (String suffix : new String[]{"", "_lr", "_coulomb", "_dftd3"}) {
      data.put("nbmat" + suffix, (PtNDArray) manager.create(new int[]{1, 2, 0, 2, 0, 1, 3, 3},
          new Shape(4, 2)));
      data.put("shifts" + suffix, (PtNDArray) manager.zeros(new Shape(4, 2, 3), DataType.INT32));
    }
    return data;
  }
}
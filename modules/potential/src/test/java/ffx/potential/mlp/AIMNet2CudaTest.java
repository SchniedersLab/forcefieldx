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

import static ffx.utilities.Constants.EV_TO_KCAL_PER_MOL;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;

import ai.djl.Device;
import ai.djl.engine.Engine;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.AtomType;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import org.junit.Assume;
import org.junit.Test;

/**
 * CPU versus CUDA agreement for AIMNet2 on identical Java-built graphs: water, isolated ROY and
 * periodic P1 ROY, for both the mixed and full float64 exports.
 * <p>
 * Skipped when DJL's PyTorch engine reports no GPU, or when an artifact is missing. The mixed
 * artifact is resolved as usual ({@code -Daimnet2.torchscript} or {@code mlp/}); the f64 artifact
 * is the sibling file with {@code _mixed.pt} replaced by {@code _f64.pt}, or may be given with
 * {@code -Daimnet2.f64.torchscript}.
 * <p>
 * Run on a CUDA host with, for example, {@code -Daimnet2.cuda.device=gpu:0}.
 * <p>
 * Add {@code -Dmlp.graph.optimizer=true} to compare the graphs optimized by TorchScript, which takes
 * about a minute.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AIMNet2CudaTest {

  private static final List<String> CASES = List.of("water", "roy_isolated", "roy_p1");
  private static final JsonNode REFERENCE = loadReference();

  // Same libtorch on both devices: only reduction order and kernel choice differ.
  // Mixed: float32 network. Forces are compared at the existing native-parity tolerance.
  private static final double MIXED_ENERGY_EV_PER_ATOM = 1.0e-5;
  private static final double MIXED_FORCE_EV_PER_ANGSTROM = 1.0e-4;
  // Full float64: differences should be at double-precision reduction noise.
  private static final double F64_ENERGY_EV_PER_ATOM = 1.0e-7;
  private static final double F64_FORCE_EV_PER_ANGSTROM = 1.0e-6;

  @Test
  public void testMixedCpuVersusCuda() {
    compare(AIMNet2Artifacts.mixed(), MIXED_ENERGY_EV_PER_ATOM, MIXED_FORCE_EV_PER_ANGSTROM);
  }

  @Test
  public void testFloat64CpuVersusCuda() {
    compare(AIMNet2Artifacts.float64(), F64_ENERGY_EV_PER_ATOM, F64_FORCE_EV_PER_ANGSTROM);
  }

  private static void compare(Path model, double energyPerAtomEv, double forceEv) {
    long deviceStart = System.nanoTime();
    Device cuda = cudaDevice();
    System.out.printf(Locale.US, " AIMNet2 CUDA timing %-22s engine and GPU query %6.2f s%n",
        model.getFileName(), (System.nanoTime() - deviceStart) * 1.0e-9);
    for (String name : CASES) {
      JsonNode reference = find(name);
      Atom[] atoms = atoms(reference);
      Crystal crystal = cell(reference);
      double[] coordinates = coordinates(reference);
      int n = atoms.length;

      double cpuEnergy;
      double[] cpuGradient = new double[3 * n];
      long cpuStart = System.nanoTime();
      try (AIMNet2Force cpu = new AIMNet2Force(atoms, crystal, model, Device.cpu(), 0.0)) {
        assertEquals("gpu".equals(cpu.getDevice().getDeviceType()), false);
        cpuEnergy = cpu.energyAndGradient(coordinates, cpuGradient);
      }
      long cpuTime = System.nanoTime() - cpuStart;

      double cudaEnergy;
      double[] cudaGradient = new double[3 * n];
      double cudaRepeat;
      long loadStart = System.nanoTime();
      long firstStart;
      long repeatStart;
      long repeatEnd;
      try (AIMNet2Force gpu = new AIMNet2Force(atoms, crystal, model, cuda, 0.0)) {
        firstStart = System.nanoTime();
        assertEquals(name + " must actually run on CUDA", "gpu", gpu.getDevice().getDeviceType());
        cudaEnergy = gpu.energyAndGradient(coordinates, cudaGradient);
        // A second evaluation exercises reuse of the loaded model and fresh per-call tensors.
        repeatStart = System.nanoTime();
        cudaRepeat = gpu.energy(coordinates);
        repeatEnd = System.nanoTime();
      }
      // Time loading, the first evaluation (which includes any CUDA start-up and TorchScript
      // optimization) and a repeat separately.
      System.out.printf(Locale.US,
          " AIMNet2 CUDA timing %-22s %-13s n=%3d  CPU load+E+G %6.2f s | CUDA load %6.2f s, "
              + "first E+G %6.2f s, repeat E %6.2f s%n",
          model.getFileName(), name, n, cpuTime * 1.0e-9, (firstStart - loadStart) * 1.0e-9,
          (repeatStart - firstStart) * 1.0e-9, (repeatEnd - repeatStart) * 1.0e-9);

      String label = name + " (" + model.getFileName() + ")";
      assertTrue(label + " CUDA energy finite", Double.isFinite(cudaEnergy));
      assertEquals(label + " CPU vs CUDA energy (kcal/mol)", cpuEnergy, cudaEnergy,
          n * energyPerAtomEv * EV_TO_KCAL_PER_MOL);
      assertEquals(label + " CUDA repeat energy", cudaEnergy, cudaRepeat,
          n * energyPerAtomEv * EV_TO_KCAL_PER_MOL);
      double maxDifference = 0.0;
      for (int i = 0; i < cpuGradient.length; i++) {
        assertTrue(label + " CUDA gradient finite", Double.isFinite(cudaGradient[i]));
        maxDifference = Math.max(maxDifference, Math.abs(cpuGradient[i] - cudaGradient[i]));
      }
      assertTrue(label + " max CPU vs CUDA gradient difference " + maxDifference
              + " kcal/mol/A exceeds " + forceEv * EV_TO_KCAL_PER_MOL,
          maxDifference <= forceEv * EV_TO_KCAL_PER_MOL);
    }
  }

  private static Device cudaDevice() {
    int gpus = Engine.getEngine("PyTorch").getGpuCount();
    Assume.assumeTrue("No CUDA device visible to DJL's PyTorch engine.", gpus > 0);
    String requested = System.getProperty("aimnet2.cuda.device", "gpu:0");
    return MLPDevice.parseDevice(requested);
  }

  private static JsonNode find(String name) {
    for (JsonNode reference : REFERENCE.path("cases")) {
      if (name.equals(reference.path("name").asText())) {
        return reference;
      }
    }
    throw new AssertionError("Missing AIMNet2 reference case " + name);
  }

  private static JsonNode loadReference() {
    try (InputStream stream = AIMNet2CudaTest.class.getResourceAsStream("/aimnet2-reference.json")) {
      assertNotNull(stream);
      return new ObjectMapper().readTree(stream);
    } catch (Exception exception) {
      throw new ExceptionInInitializerError(exception);
    }
  }

  private static Atom[] atoms(JsonNode reference) {
    Atom[] atoms = new Atom[reference.path("atom_count").intValue()];
    for (int i = 0; i < atoms.length; i++) {
      AtomType type = new AtomType(i + 1, i + 1, "X", "AIMNet2 CUDA test atom",
          reference.path("atomic_numbers").get(i).intValue(), 1, 0);
      atoms[i] = new Atom(i + 1, "X", type, new double[3]);
    }
    return atoms;
  }

  private static double[] coordinates(JsonNode reference) {
    double[] coordinates = new double[3 * reference.path("atom_count").intValue()];
    for (int i = 0; i < coordinates.length; i++) {
      coordinates[i] = reference.path("coordinates_angstrom").get(i / 3).get(i % 3).doubleValue();
    }
    return coordinates;
  }

  /** Row-vector lattice from the reference to a P1 Crystal; null for isolated cases. */
  private static Crystal cell(JsonNode reference) {
    JsonNode matrix = reference.path("cell_angstrom_row_vectors");
    if (matrix.isNull() || matrix.isMissingNode()) {
      return null;
    }
    double[][] rows = new double[3][3];
    double[] lengths = new double[3];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        rows[i][j] = matrix.get(i).get(j).doubleValue();
        lengths[i] += rows[i][j] * rows[i][j];
      }
      lengths[i] = Math.sqrt(lengths[i]);
    }
    double[] angles = new double[3];
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3;
      int k = (i + 2) % 3;
      double dot = 0;
      for (int axis = 0; axis < 3; axis++) {
        dot += rows[j][axis] * rows[k][axis];
      }
      angles[i] = Math.toDegrees(Math.acos(dot / (lengths[j] * lengths[k])));
    }
    return new Crystal(lengths[0], lengths[1], lengths[2], angles[0], angles[1], angles[2], "P1");
  }
}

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
import static org.junit.Assert.assertTrue;

import ai.djl.Device;
import ai.djl.engine.Engine;
import ai.djl.pytorch.jni.JniUtils;
import com.fasterxml.jackson.databind.ObjectMapper;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.AtomType;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.time.Instant;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.Test;

/**
 * Opt-in complete CPU energy/gradient benchmark; excluded by the default *Test naming convention.
 * Invoke explicitly with -Dtest=ffx.potential.mlp.AIMNet2Benchmark.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AIMNet2Benchmark {

  @Test
  public void benchmarkRoy() throws Exception {
    int warmup = Integer.getInteger("aimnet2.benchmark.warmup", 2);
    int measured = Integer.getInteger("aimnet2.benchmark.measured", 5);
    assertTrue("Require two warmups and at least one measurement", warmup >= 2 && measured >= 1);
    Path fixture = Path.of(getClass().getResource("/Y.P1.xyz").toURI());
    Path model = AIMNet2Force.getTorchScriptPath();
    List<String> lines = Files.readAllLines(fixture);
    int count = Integer.parseInt(lines.getFirst().trim().split("\\s+")[0]);
    assertEquals("Entire ROY P1 fixture", 108, count);
    double[] parameters = Arrays.stream(lines.get(1).trim().split("\\s+"))
        .mapToDouble(Double::parseDouble).toArray();
    assertEquals(6, parameters.length);
    Engine engine = Engine.getEngine("PyTorch");
    JniUtils.setNumThreads(1);
    JniUtils.setNumInteropThreads(1);
    assertEquals(1, JniUtils.getNumThreads());
    assertEquals(1, JniUtils.getNumInteropThreads());
    Map<String, Object> report = new LinkedHashMap<>();
    report.put("generated_utc", Instant.now().toString());
    report.put("implementation", "AIMNet2Force, FFX neighbors, energyAndGradient");
    report.put("timing_scope", "full energyAndGradient wall time, excludes loading and displacement; component timers are nonoverlapping and exclude some cleanup/validation");
    report.put("environment", Map.of("java", System.getProperty("java.runtime.version"),
        "os", System.getProperty("os.name") + " " + System.getProperty("os.version"),
        "arch", System.getProperty("os.arch"), "djl", Engine.getDjlVersion(),
        "libtorch", engine.getVersion(), "device", "cpu", "dtype", "float64 interface",
        "intraop_threads", JniUtils.getNumThreads(),
        "interop_threads", JniUtils.getNumInteropThreads()));
    report.put("model", model.toAbsolutePath().toString());
    report.put("model_sha256", sha256(model));
    report.put("fixture_sha256", sha256(fixture));
    report.put("methods", Map.of("coulomb", "DSF", "dsf_cutoff_angstrom", 15.0,
        "dsf_alpha_per_angstrom", 0.2, "dispersion", "complete exported DFT-D3",
        "short_cutoff_angstrom", AIMNet2Force.DEFAULT_CUTOFF,
        "long_cutoff_angstrom", AIMNet2Force.LONG_RANGE_CUTOFF));
    report.put("warmup", warmup);
    report.put("measured", measured);
    report.put("displacement", "atom 1 x = original x + (iteration + 1) * 1e-4 angstrom; zero-based iteration includes warmup");
    List<Map<String, Object>> cases = new ArrayList<>();
    for (int copies : new int[]{1, 2}) {
      double[] cellParameters = parameters.clone();
      cellParameters[0] *= copies;
      Crystal cell = new Crystal(cellParameters[0], cellParameters[1], cellParameters[2],
          cellParameters[3], cellParameters[4], cellParameters[5], "P1");
      Atom[] atoms = new Atom[count * copies];
      double[] base = new double[3 * atoms.length];
      for (int replica = 0; replica < copies; replica++) {
        for (int i = 0; i < count; i++) {
          String[] fields = lines.get(i + 2).trim().split("\\s+");
          assertEquals(i + 1, Integer.parseInt(fields[0]));
          int number = switch (fields[1]) {
            case "H" -> 1;
            case "C" -> 6;
            case "N" -> 7;
            case "O" -> 8;
            case "S" -> 16;
            default -> throw new IllegalArgumentException("Unsupported element " + fields[1]);
          };
          int index = replica * count + i;
          double[] xyz = new double[3];
          for (int axis = 0; axis < 3; axis++) {
            // The original a vector lies on x in the standard crystallographic orientation.
            xyz[axis] = Double.parseDouble(fields[axis + 2])
                + (axis == 0 ? replica * parameters[0] : 0.0);
            base[3 * index + axis] = xyz[axis];
          }
          AtomType type = new AtomType(index + 1, index + 1, fields[1],
              "AIMNet2 benchmark atom", number, 1.0, 0);
          atoms[index] = new Atom(index + 1, fields[1], type, xyz);
        }
      }
      List<Map<String, Object>> samples = new ArrayList<>();
      try (AIMNet2Force force = new AIMNet2Force(atoms, cell, model,
          Device.cpu(), 0.0)) {
        double[] coordinates = base.clone();
        double[] gradient = new double[base.length];
        for (int iteration = 0; iteration < warmup + measured; iteration++) {
          coordinates[0] = base[0] + (iteration + 1) * 1.0e-4;
          long start = System.nanoTime();
          double energy = force.energyAndGradient(coordinates, gradient);
          long elapsed = System.nanoTime() - start;
          assertTrue(Double.isFinite(energy));
          double maxForce = 0.0;
          for (double component : gradient) {
            assertTrue(Double.isFinite(component));
            maxForce = Math.max(maxForce, Math.abs(component) / EV_TO_KCAL_PER_MOL);
          }
          assertTrue(force.getGraphBuildNanos() > 0);
          assertTrue(force.getPackingNanos() > 0);
          assertTrue(force.getModelNanos() > 0);
          if (iteration >= warmup) {
            samples.add(Map.of("iteration", iteration,
                "atom1_dx_angstrom", (iteration + 1) * 1.0e-4, "total_ns", elapsed,
                "graph_ns", force.getGraphBuildNanos(), "packing_ns", force.getPackingNanos(),
                "model_ns", force.getModelNanos(),
                "energy_ev", energy / EV_TO_KCAL_PER_MOL,
                "max_abs_force_ev_per_angstrom", maxForce));
          }
        }
      }
      Map<String, Object> result = new LinkedHashMap<>();
      result.put("name", "roy_p1_" + atoms.length);
      result.put("atom_count", atoms.length);
      result.put("replication", new int[]{copies, 1, 1});
      result.put("cell_parameters_angstrom_degrees", cellParameters);
      result.put("cell_angstrom_row_vectors", cell.Ai);
      result.put("samples", samples);
      for (String component : new String[]{"total", "graph", "packing", "model"}) {
        double[] times = samples.stream().mapToDouble(
            sample -> ((Number) sample.get(component + "_ns")).doubleValue()).sorted().toArray();
        double median = (times[(times.length - 1) / 2] + times[times.length / 2]) / 2.0e6;
        result.put("median_" + component + "_ms", median);
      }
      System.out.println("AIMNet2 benchmark: " + result);
      cases.add(result);
    }
    report.put("cases", cases);
    Path output = Path.of(System.getProperty("aimnet2.benchmark.output",
        "target/aimnet2-benchmark-java.json"));
    Files.createDirectories(output.toAbsolutePath().getParent());
    new ObjectMapper().writerWithDefaultPrettyPrinter().writeValue(output.toFile(), report);
    System.out.println("Raw results: " + output.toAbsolutePath());
  }

  private static String sha256(Path path) throws Exception {
    return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(path)));
  }
}
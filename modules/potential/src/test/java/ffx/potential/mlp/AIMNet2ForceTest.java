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
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ai.djl.Device;
import ai.djl.engine.Engine;
import ai.djl.ndarray.types.DataType;
import ai.djl.pytorch.engine.PtDeviceType;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import ffx.crystal.Crystal;
import ffx.crystal.ReplicatesCrystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.AtomType;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;

import ffx.potential.utils.PotentialTest;
import org.junit.Assume;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

/**
 * Graph contract, pre-load validation, and optional full-export runtime tests.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AIMNet2ForceTest extends PotentialTest {

  private static final Path MISSING = Path.of("missing-aimnet2-force-test-model.pt");
  private static final double[] WATER = {0, 0, 0.119, 0, 0.763, -0.477, 0, -0.763, -0.477};

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  @Test
  public void testDirectedPackingAndPadding() {
    AIMNet2Force.PackedGraph graph = AIMNet2Force.packGraph(3,
        new long[]{0, 0, 1, 1, 2, 0}, new double[]{1, -2, 0, -1, 2, 0, 0, 0, 0});
    assertEquals(2, graph.width());
    assertArrayEquals(new int[]{1, 2, 0, 3, 3, 3, 3, 3}, graph.neighbors());
    assertArrayEquals(new int[]{1, -2, 0, -1, 2, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, graph.shifts());
    AIMNet2Force.PackedGraph empty = AIMNet2Force.packGraph(1, new long[0], new double[0]);
    assertEquals(1, empty.width());
    assertArrayEquals(new int[]{1, 1}, empty.neighbors());
    assertArrayEquals(new int[6], empty.shifts());
  }

  @Test
  public void testPeriodicSelfImageSignsAndOriginalCell() {
    Atom[] atoms = atoms(6);
    Crystal unitCell = new Crystal(4, 4, 4, 90, 90, 90, "P1");
    Crystal replicated = new ReplicatesCrystal(unitCell, 3, 3, 3, 10.0);
    MLPNeighborList list = new MLPNeighborList(5.0);
    list.buildList(atoms, new double[3], replicated);
    assertArrayEquals(unitCell.Ai[0], list.getCell()[0], 1.0e-12);
    AIMNet2Force.PackedGraph graph = AIMNet2Force.packGraph(1,
        list.getEdgeIndex(), list.getUnitShifts());
    assertEquals(6, graph.width());
    boolean positive = false;
    boolean negative = false;
    for (int col = 0; col < graph.width(); col++) {
      assertEquals(0, graph.neighbors()[col]);
      int[] shift = Arrays.copyOfRange(graph.shifts(), 3 * col, 3 * col + 3);
      positive |= Arrays.equals(new int[]{1, 0, 0}, shift);
      negative |= Arrays.equals(new int[]{-1, 0, 0}, shift);
      assertFalse(Arrays.equals(new int[3], shift));
      assertEquals(1, graph.neighbors()[graph.width() + col]);
    }
    assertTrue(positive);
    assertTrue(negative);
    assertArrayEquals(new int[3 * graph.width()],
        Arrays.copyOfRange(graph.shifts(), 3 * graph.width(), graph.shifts().length));
  }

  @Test
  public void testEvaluationCoordinatesAndUntruncatedCoulomb() {
    Atom[] atoms = atoms(1, 1);
    MLPNeighborList shortRange = new MLPNeighborList(5.0);
    MLPNeighborList longRange = new MLPNeighborList(15.0);
    double[] farApart = {0, 0, 0, 20, 0, 0};
    shortRange.buildList(atoms, farApart, null);
    longRange.buildList(atoms, farApart, null);
    assertEquals(0, shortRange.getNumEdges());
    assertEquals(0, longRange.getNumEdges());
    assertArrayEquals(new int[]{1, 0, 2}, AIMNet2Force.allPairs(2).neighbors());
    assertArrayEquals(new int[9], AIMNet2Force.allPairs(2).shifts());
    assertArrayEquals(new int[]{1, 1}, AIMNet2Force.allPairs(1).neighbors());
    shortRange.buildList(atoms, new double[]{0, 0, 0, 1, 0, 0}, null);
    assertEquals(2, shortRange.getNumEdges());
    assertEquals(0.0, atoms[1].getX(), 1.0e-12);
  }

  @Test
  public void testInvalidGraphInputs() {
    assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.packGraph(0, new long[0], new double[0]));
    assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.packGraph(1, new long[]{0}, new double[0]));
    assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.packGraph(1, new long[]{0, 1}, new double[3]));
    assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.packGraph(1, new long[]{-1, 0}, new double[3]));
    for (double invalid : new double[]{0.5, Double.NaN, Double.POSITIVE_INFINITY, 2147483648.0}) {
      assertThrows(IllegalArgumentException.class, () -> AIMNet2Force.packGraph(1,
          new long[]{0, 0}, new double[]{invalid, 0, 0}));
    }
  }

  @Test
  public void testForceSignAndUnits() {
    double[] gradient = new double[3];
    AIMNet2Force.forcesToGradient(new double[]{1, -2, 0}, gradient);
    assertArrayEquals(new double[]{-23.06054783061903, 46.12109566123806, 0}, gradient, 1.0e-12);
    assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.forcesToGradient(new double[2], gradient));
    assertThrows(ArithmeticException.class,
        () -> AIMNet2Force.forcesToGradient(new double[]{0, Double.NaN, 0}, gradient));
  }

  @Test
  public void testUnsupportedConfigurationBeforeModelLoading() {
    for (double charge : new double[]{1, -1, 0.1, Double.NaN, Double.POSITIVE_INFINITY}) {
      IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
          () -> new AIMNet2Force(atoms(8, 1, 1), null, MISSING, Device.cpu(), charge));
      assertTrue(exception.getMessage().contains("neutral"));
    }
    IllegalArgumentException mps = assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(atoms(8, 1, 1), null, MISSING,
            Device.of("mps", -1), 0));
    assertTrue(mps.getMessage(), mps.getMessage().contains("unsupported device"));
    IllegalArgumentException species = assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(atoms(2), null, MISSING, null, 0.0));
    assertTrue(species.getMessage().contains("atomic number"));
    Crystal nonP1 = new Crystal(10, 10, 10, 90, 90, 90, "P-1");
    IllegalArgumentException symmetry = assertQuietSymmetryRejection(
        () -> new AIMNet2Force(atoms(8), nonP1, MISSING, null, 0.0));
    assertTrue(symmetry.getMessage().contains("P1"));
    Atom[] mixed = atoms(8, 1, 1);
    mixed[0].setMLP(true);
    IllegalArgumentException selection = assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(mixed, null, MISSING, null, 0.0));
    assertTrue(selection.getMessage().contains("all-or-none"));
  }

  @Test
  public void testCpuCudaResolutionAndPrecedenceWithoutArtifact() {
    String originalMlp = System.getProperty("mlp.device");
    try {
      System.clearProperty("mlp.device");
      assertEquals(Device.cpu(), AIMNet2Force.resolveDevice());

      Device cudaAlias = MLPDevice.parseDevice("cuda:0");
      Device gpuAlias = MLPDevice.parseDevice("gpu:0");
      assertEquals(Device.of("gpu", 0), cudaAlias);
      assertEquals(Device.of("gpu", 0), gpuAlias);
      assertEquals(1, PtDeviceType.toDeviceType(cudaAlias));
      assertEquals(PtDeviceType.toDeviceType(cudaAlias), PtDeviceType.toDeviceType(gpuAlias));

      System.setProperty("mlp.device", "cuda:1");
      assertEquals(Device.of("gpu", 1), AIMNet2Force.resolveDevice());

      // MPS cannot run AIMNet2 (float64 interface), regardless of CUDA availability.
      assertThrows(IllegalArgumentException.class, () -> AIMNet2Force.normalizeDevice(Device.of("mps", -1)));

      boolean cuda = Engine.getEngine("PyTorch").getGpuCount() > 0;
      for (Device device : new Device[]{Device.of("cuda", 0), Device.of("cuda", -1),
          Device.of("gpu", 1)}) {
        IllegalArgumentException failure = assertThrows(IllegalArgumentException.class,
            () -> new AIMNet2Force(atoms(8, 1, 1), null, MISSING, device, 0));
        // Device validation precedes the model lookup: no CUDA (or a bad index) is reported first.
        boolean deviceError = failure.getMessage().contains("CUDA device");
        boolean pathError = failure.getMessage().contains("not found");
        assertTrue(failure.getMessage(), cuda ? (deviceError || pathError) : deviceError);
      }
    } finally {
      restore("mlp.device", originalMlp);
    }
  }

  @Test
  public void testMetadataPrecisionMustBeFloat64() throws Exception {
    Path mixed = modelWithMetadata("artifact_f32_name.pt", currentContractMetadata());
    AIMNet2Force.validateInterface(mixed);

    Path incompatible = modelWithMetadata("artifact_f64_name.pt", """
        {"export_dtype":"float32","precision_profile":"legacy"}
        """);
    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.validateInterface(incompatible));
    assertTrue(exception.getMessage().contains("metadata"));
    assertTrue(exception.getMessage().contains("float64 interface"));
  }

  private static String currentContractMetadata() {
    String arguments = AIMNet2Force.FORWARD_ARGUMENTS.stream().map(name -> '"' + name + '"')
        .collect(java.util.stream.Collectors.joining(","));
    return "{\"export_dtype\":\"float64\",\"precision_profile\":\"mixed\",\"interface_version\":"
        + AIMNet2Force.INTERFACE_VERSION + ",\"input_contract\":{\"forward_arguments\":[" + arguments + "]}}";
  }

  @Test
  public void testForwardContractIsChecked() throws Exception {
    // An artifact with a different interface version is rejected with a re-export hint.
    Path old = modelWithMetadata("artifact_v2.pt", """
        {"export_dtype":"float64","interface_version":0}
        """);
    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.validateInterface(old));
    assertTrue(exception.getMessage(), exception.getMessage().contains("Re-export"));
    // A wrong positional argument order is rejected.
    String swapped = currentContractMetadata().replace("\"numbers\",\"coord\"", "\"coord\",\"numbers\"");
    Path reordered = modelWithMetadata("artifact_reordered.pt", swapped);
    exception = assertThrows(IllegalArgumentException.class,
        () -> AIMNet2Force.validateInterface(reordered));
    assertTrue(exception.getMessage(), exception.getMessage().contains("forward argument 0"));
    // The matching contract is accepted.
    AIMNet2Force.validateInterface(modelWithMetadata("artifact_v1.pt", currentContractMetadata()));
  }

  @Test
  public void testMissingModelAndInvalidAtoms() {
    assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(null, null, MISSING, null, 0.0));
    assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(new Atom[0], null, MISSING, null, 0.0));
    assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(new Atom[]{null}, null, MISSING, null, 0.0));
    assertTrue(assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(atoms(8), null, MISSING, null, 0.0))
        .getMessage().contains("not found"));
    Atom[] allSelected = atoms(8, 1, 1);
    for (Atom atom : allSelected) {
      atom.setMLP(true);
    }
    assertTrue(assertThrows(IllegalArgumentException.class,
        () -> new AIMNet2Force(allSelected, null, MISSING, null, 0.0))
        .getMessage().contains("not found"));
  }

  @Test
  public void testWaterRuntimeAndCacheIfArtifactPresent() throws Exception {
    Path path = AIMNet2Force.getTorchScriptPath();
    Assume.assumeTrue("Optional AIMNet2 artifact missing: " + path,
        !Files.notExists(path, LinkOption.NOFOLLOW_LINKS));
    JsonNode reference = null;
    try (InputStream stream = getClass().getResourceAsStream("/aimnet2-reference.json")) {
      assertNotNull(stream);
      for (JsonNode entry : new ObjectMapper().readTree(stream).path("cases")) {
        if ("water".equals(entry.path("name").asText())) {
          reference = entry;
        }
      }
    }
    assertNotNull(reference);
    double[] expectedGradient = new double[9];
    for (int i = 0; i < 9; i++) {
      expectedGradient[i] = -reference.path("forces_ev_per_angstrom").get(i / 3).get(i % 3)
          .doubleValue() * EV_TO_KCAL_PER_MOL;
    }
    double expectedEnergy = reference.path("energy_ev").doubleValue() * EV_TO_KCAL_PER_MOL;
    // Native mixed reference, same torch 2.7.1. The float32 network rounds differently on different
    // CPUs: Java/DJL agrees to 4e-9 eV and 6e-8 eV/A on the machine that made the reference
    // (arm64), but an older x86 Linux machine differs by 2.95e-6 eV/atom, and the float64 export
    // differs by 1.5e-6 eV/atom and 2.5e-6 eV/A. The tolerances follow AIMNet2PeriodicTest.
    double energyTolerance = 3 * 1.0e-5 * EV_TO_KCAL_PER_MOL; // 3 atoms
    double gradientTolerance = 2.0e-5 * EV_TO_KCAL_PER_MOL;
    // Self-consistency (repeat evaluations, lambda scaling, cache): deterministic for water on one
    // machine, so this stays tight.
    double tolerance = 1.0e-8;
    AIMNet2Force force = new AIMNet2Force(atoms(8, 1, 1), null, path,
        Device.cpu(), 0.0);
    try (force) {
      assertEquals("AIMNet2", force.getModelName());
      assertEquals(DataType.FLOAT64, force.getDataType());
      assertEquals(0.0, force.getCharge(), 1.0e-12);
      double[] gradient = new double[9];
      double energy = force.energyAndGradient(WATER, gradient);
      assertEquals(expectedEnergy, energy, energyTolerance);
      assertArrayEquals(expectedGradient, gradient, gradientTolerance);
      assertTrue(force.getGraphBuildNanos() > 0);
      assertTrue(force.getPackingNanos() > 0);
      assertTrue(force.getModelNanos() > 0);
      assertEquals(energy, force.energy(WATER), tolerance);
      double[] mixed = new double[9];
      force.getdEdXdL(mixed);
      assertArrayEquals(expectedGradient, mixed, gradientTolerance);
      force.setLambda(0.5);
      assertEquals(0.5 * energy, force.energyAndGradient(WATER, gradient), tolerance);
      for (int i = 0; i < 9; i++) {
        assertEquals(0.5 * expectedGradient[i], gradient[i], gradientTolerance);
      }
      assertEquals(energy, force.getdEdL(), tolerance);
      force.setLambda(1);
      double[] moved = WATER.clone();
      moved[2] += 0.05;
      assertNotEquals(energy, force.energy(moved), 1.0e-3);
      assertEquals(energy, force.energy(WATER), tolerance);
      // Isolated virial (kcal/mol): sym(sum_i r_i (x) dE/dr_i); not scaled by lambda.
      double[][] virial = force.getVirial();
      double[] virial1D = force.getVirial1D();
      double[] unscaled = new double[9];
      force.setLambda(1);
      force.energyAndGradient(WATER, unscaled);
      for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
          double w = 0;
          for (int atom = 0; atom < 3; atom++) {
            w += 0.5 * (WATER[3 * atom + a] * unscaled[3 * atom + b]
                + WATER[3 * atom + b] * unscaled[3 * atom + a]);
          }
          assertEquals("virial(" + a + "," + b + ")", w, virial[a][b], 1.0e-6);
          assertEquals(virial[a][b], virial1D[3 * a + b], 0.0);
        }
      }

      Crystal cell = new Crystal(40, 40, 40, 90, 90, 90, "P1");
      force.setCrystal(cell);
      assertSame(cell, force.getCrystal());
      assertThrows(IllegalStateException.class, force::getdEdL);
      force.energy(WATER);
      assertTrue(cell.changeUnitCellParameters(41, 40, 40, 90, 90, 90));
      assertThrows(IllegalStateException.class, force::getdEdL);
      force.energy(WATER);
      cell.setAperiodic(true);
      assertThrows(IllegalStateException.class, () -> force.getdEdXdL(new double[9]));
      assertEquals(energy, force.energy(WATER), tolerance);
      assertQuietSymmetryRejection(
          () -> force.setCrystal(new Crystal(10, 10, 10, 90, 90, 90, "P-1")));
      force.setCrystal(null);
      assertThrows(IllegalStateException.class, force::getdEdL);
      force.energy(WATER);
      double[] invalid = WATER.clone();
      invalid[0] = Double.NaN;
      assertThrows(IllegalArgumentException.class, () -> force.energy(invalid));
      assertThrows(IllegalStateException.class, force::getdEdL);
    }
    assertThrows(IllegalStateException.class, () -> force.energy(WATER));
  }

  @Test
  public void testPeriodicCoulombGraphIsLazyAndReusedIfArtifactPresent() throws Exception {
    Path path = AIMNet2Force.getTorchScriptPath();
    Assume.assumeTrue("Optional AIMNet2 artifact missing: " + path,
        !Files.notExists(path, LinkOption.NOFOLLOW_LINKS));
    Crystal periodicCell = new Crystal(40, 40, 40, 90, 90, 90, "P1");
    Crystal isolatedCell = new Crystal(40, 40, 40, 90, 90, 90, "P1");
    isolatedCell.setAperiodic(true);
    AIMNet2Force transitioning = new AIMNet2Force(atoms(8, 1, 1), periodicCell, path,
        Device.cpu(), 0.0);
    AIMNet2Force periodicReference = new AIMNet2Force(atoms(8, 1, 1),
        new Crystal(40, 40, 40, 90, 90, 90, "P1"), path, Device.cpu(), 0.0);
    AIMNet2Force isolatedReference = new AIMNet2Force(atoms(8, 1, 1), isolatedCell, path,
        Device.cpu(), 0.0);
    try (transitioning; periodicReference; isolatedReference) {
      assertNull(transitioning.cachedIsolatedCoulombGraph());
      assertMatches(transitioning, periodicReference);
      assertNull(transitioning.cachedIsolatedCoulombGraph());

      periodicCell.setAperiodic(true);
      assertMatches(transitioning, isolatedReference);
      AIMNet2Force.PackedGraph isolatedCoulomb = transitioning.cachedIsolatedCoulombGraph();
      assertNotNull(isolatedCoulomb);

      periodicCell.setAperiodic(false);
      assertMatches(transitioning, periodicReference);
      assertSame(isolatedCoulomb, transitioning.cachedIsolatedCoulombGraph());

      periodicCell.setAperiodic(true);
      assertMatches(transitioning, isolatedReference);
      assertSame(isolatedCoulomb, transitioning.cachedIsolatedCoulombGraph());
    }
  }

  private static void assertMatches(AIMNet2Force actual, AIMNet2Force expected) {
    double[] actualGradient = new double[WATER.length];
    double[] expectedGradient = new double[WATER.length];
    double actualEnergy = actual.energyAndGradient(WATER, actualGradient);
    double expectedEnergy = expected.energyAndGradient(WATER, expectedGradient);
    assertEquals(expectedEnergy, actualEnergy, 1.0e-8);
    assertArrayEquals(expectedGradient, actualGradient, 1.0e-5);
  }

  private static IllegalArgumentException assertQuietSymmetryRejection(
      org.junit.function.ThrowingRunnable action) {
    java.util.logging.Logger logger = java.util.logging.Logger.getLogger(MLPNeighborList.class.getName());
    boolean useParentHandlers = logger.getUseParentHandlers();
    try {
      logger.setUseParentHandlers(false);
      return assertThrows(IllegalArgumentException.class, action);
    } finally {
      logger.setUseParentHandlers(useParentHandlers);
    }
  }

  private static Atom[] atoms(int... numbers) {
    Atom[] atoms = new Atom[numbers.length];
    for (int i = 0; i < numbers.length; i++) {
      AtomType type = new AtomType(i + 1, i + 1, "X", "AIMNet2 test atom", numbers[i], 1.0, 0);
      atoms[i] = new Atom(i + 1, "X", type, new double[3]);
    }
    return atoms;
  }

  private static void restore(String key, String value) {
    if (value == null) {
      System.clearProperty(key);
    } else {
      System.setProperty(key, value);
    }
  }

  private Path modelWithMetadata(String fileName, String metadata) throws Exception {
    Path path = temporaryFolder.newFile(fileName).toPath();
    try (ZipOutputStream archive = new ZipOutputStream(Files.newOutputStream(path))) {
      archive.putNextEntry(new ZipEntry("model/extra/metadata.json"));
      archive.write(metadata.getBytes(StandardCharsets.UTF_8));
      archive.closeEntry();
    }
    return path;
  }
}
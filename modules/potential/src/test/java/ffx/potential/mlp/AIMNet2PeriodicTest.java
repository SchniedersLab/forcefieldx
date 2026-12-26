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
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import ffx.crystal.Crystal;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.bonded.Atom;
import ffx.potential.commands.Energy;
import ffx.potential.parameters.AtomType;
import ffx.potential.utils.PotentialTest;
import org.junit.Assume;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HexFormat;
import java.util.List;

import static ffx.utilities.Constants.EV_TO_KCAL_PER_MOL;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

/**
 * Native-calculator parity through the complete FFX graph and both command entry points.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AIMNet2PeriodicTest extends PotentialTest {

  // Mixed profile versus the native mixed-precision Python calculator, same torch 2.7.1 (energies
  // in eV, forces in eV/A; the worst observed Java/DJL deviation is given in parentheses).
  // Energy per atom: (7.8e-7 for the 3-atom triclinic water, 1.9e-7 for periodic ROY on the arm64
  // machine that made the reference). The float32 network rounds differently on other CPUs: an older
  // x86 Linux machine differs by 2.95e-6 eV/atom for an isolated water, so this matches the 1e-5
  // eV/atom used for the mixed MACE export.
  private static final double ENERGY_TOLERANCE_PER_ATOM = 1e-5 * EV_TO_KCAL_PER_MOL;
  // Energy change between two geometries: (about 2e-5 for periodic ROY).
  private static final double ENERGY_CHANGE_TOLERANCE = 5e-5 * EV_TO_KCAL_PER_MOL;
  // Forces for isolated systems: (4.3e-6).
  private static final double GRADIENT_TOLERANCE = 2e-5 * EV_TO_KCAL_PER_MOL;
  // Forces for periodic cells: (5.1e-5). The native calculator wraps each atom into the cell in
  // float32, the FFX graph keeps the original coordinates, so this is a structural difference.
  private static final double PERIODIC_GRADIENT_TOLERANCE = 1e-4 * EV_TO_KCAL_PER_MOL;
  // Full float64 export: internal consistency (translation invariance: 2e-13 observed).
  private static final double F64_TRANSLATION_ENERGY_TOLERANCE = 1e-8 * EV_TO_KCAL_PER_MOL;
  private static final double F64_TRANSLATION_GRADIENT_TOLERANCE = 1e-9 * EV_TO_KCAL_PER_MOL;
  // Full float64 export: central-difference force check, step 1e-4 A (3e-7 observed).
  private static final double F64_FINITE_DIFFERENCE_STEP = 1e-4;
  private static final double F64_FINITE_DIFFERENCE_TOLERANCE = 2e-6 * EV_TO_KCAL_PER_MOL;
  private static final JsonNode REFERENCE = loadReference();

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  @Test
  public void testNativeNeighborGraphsWithoutArtifact() throws Exception {
    for (JsonNode reference : REFERENCE.path("cases")) {
      double[] coordinates = coordinates(reference);
      Atom[] atoms = atoms(reference);
      Crystal cell = cell(reference);
      for (double cutoff : new double[]{5, 15}) {
        MLPNeighborList graph = new MLPNeighborList(cutoff);
        graph.buildList(atoms, coordinates, cell);
        String key = cutoff == 5 ? "nbmat" : "nbmat_lr";
        JsonNode expected = reference.path("native_graphs").path(key);
        assertEquals(reference.path("name").asText() + " cutoff " + cutoff,
            expected.path("edge_count").intValue(), graph.getNumEdges());
        long[] indices = graph.getEdgeIndex();
        double[] shifts = graph.getUnitShifts();
        int edgeCount = graph.getNumEdges();
        List<long[]> edges = new ArrayList<>();
        for (int e = 0; e < edgeCount; e++) {
          long[] tuple = {indices[e], indices[edgeCount + e], Math.round(shifts[3 * e]),
              Math.round(shifts[3 * e + 1]), Math.round(shifts[3 * e + 2])};
          edges.add(tuple);
        }
        edges.sort(Comparator.<long[]>comparingLong(edge -> edge[0])
            .thenComparingLong(edge -> edge[1]).thenComparingLong(edge -> edge[2])
            .thenComparingLong(edge -> edge[3]).thenComparingLong(edge -> edge[4]));
        StringBuilder serialized = new StringBuilder();
        for (long[] tuple : edges) {
          serialized.append(tuple[0]).append(',').append(tuple[1]).append(',')
              .append(tuple[2]).append(',').append(tuple[3]).append(',').append(tuple[4]).append('\n');
        }
        String hash = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
            .digest(serialized.toString().getBytes(StandardCharsets.US_ASCII)));
        assertEquals(reference.path("name").asText() + " native graph hash", expected.path("sha256").asText(), hash);
      }
    }
  }

  @Test
  public void testFixtureProvenanceWithoutArtifact() throws Exception {
    String hash = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
        .digest(Files.readAllBytes(getResourceFile("Y.P1.xyz").toPath())));
    assertEquals(find("roy_p1").path("fixture").path("sha256").asText(), hash);
    List<String> lines = Files.readAllLines(getResourceFile("Y.P1.xyz").toPath());
    double[] reference = coordinates(find("roy_p1"));
    assertEquals(Integer.parseInt(lines.getFirst().trim().split("\\s+")[0]), reference.length / 3);
    for (int i = 0; i < reference.length / 3; i++) {
      String[] fields = lines.get(i + 2).trim().split("\\s+");
      for (int axis = 0; axis < 3; axis++) {
        assertEquals(Double.parseDouble(fields[axis + 2]), reference[3 * i + axis], 1e-12);
      }
    }
  }

  @Test
  public void testCompleteNeighborInferenceAgainstNative() {
    Path model = optionalArtifact();
    for (JsonNode reference : REFERENCE.path("cases")) {
      Atom[] atoms = atoms(reference);
      try (AIMNet2Force force = new AIMNet2Force(atoms, cell(reference), model,
          Device.cpu(), 0)) {
        double[] coordinates = coordinates(reference);
        double[] gradient = new double[coordinates.length];
        assertReference(reference, force.energyAndGradient(coordinates, gradient), gradient);
        // The adapter must use the evaluation array, not the deliberately stale Atom coordinates.
        for (Atom atom : atoms) {
          assertArrayEquals(new double[3], atom.getXYZ(null), 0);
        }
        assertTrue(force.getGraphBuildNanos() > 0);
        assertTrue(force.getPackingNanos() > 0);
        assertTrue(force.getModelNanos() > 0);
      }
    }
  }

  @Test
  public void testEnergyCommand() throws Exception {
    Path model = optionalArtifact();
    for (String name : new String[]{"roy_isolated", "roy_p1"}) {
      JsonNode reference = find(name);
      Path file = stage(reference, model);
      Files.writeString(file.resolveSibling(name + ".properties"),
          properties(model, true));
      Energy command = new Energy(new String[]{"-g", file.toString()});
      potentialScript = command;
      try {
        command.run();
        ForceFieldEnergy energy = command.forceFieldEnergy;
        assertNotNull(energy);
        assertTrue(energy.getMlpForce() instanceof AIMNet2Force);
        assertNull(energy.getVdwNode());
        assertNull(energy.getPmeNode());
        assertEquals("Classical bonded and nonbonded energies must not contribute",
            energy.getMlpEnergy(), energy.getTotalEnergy(), 1e-10);
        assertEquals(reference.path("energy_ev").doubleValue() * EV_TO_KCAL_PER_MOL,
            command.energy, energyTolerance(reference));
        double[] xyz = energy.getCoordinates(null);
        double[] gradient = new double[xyz.length];
        assertReference(reference, energy.energyAndGradient(xyz, gradient), gradient);
        assertTrue(energy.toString().contains("  MLP     "));
        // Replacing a complete cell object must reach the MLP adapter as well.
        if (name.equals("roy_p1")) {
          Crystal replacement = cell(reference);
          energy.setCrystal(replacement, false);
          assertSame(replacement, ((AIMNet2Force) energy.getMlpForce()).getCrystal());
          assertReference(reference, energy.energyAndGradient(xyz, gradient), gradient);
        }
      } finally {
        command.destroyPotentials();
        potentialScript = null;
      }
    }
  }

  /** Displaced geometries and energy changes against native references (mixed profile). */
  @Test
  public void testDisplacedGeometriesAgainstNative() {
    Path model = optionalArtifact();
    for (String name : new String[]{"roy_isolated", "roy_p1"}) {
      JsonNode reference = find(name);
      double[] xyz = coordinates(reference);
      try (AIMNet2Force force = new AIMNet2Force(atoms(reference), cell(reference), model,
          Device.cpu(), 0)) {
        double[] gradient = new double[xyz.length];
        double energy = force.energyAndGradient(xyz, gradient);
        JsonNode displaced = find(name + "_displaced");
        double displacedEnergy = force.energyAndGradient(coordinates(displaced), gradient);
        assertReference(displaced, displacedEnergy, gradient);
        double nativeEnergyChange = (displaced.path("energy_ev").doubleValue()
            - reference.path("energy_ev").doubleValue()) * EV_TO_KCAL_PER_MOL;
        assertEquals(name + " displaced energy change", nativeEnergyChange,
            displacedEnergy - energy, ENERGY_CHANGE_TOLERANCE);
        assertReference(reference, force.energyAndGradient(xyz, gradient), gradient);
      }
    }
  }

  /**
   * Translation invariance and analytic-versus-numerical forces with the full float64 export. The
   * mixed export cannot support this at tight tolerance: float32 network rounding makes a
   * central difference noisy (3e-3 eV/A at a 0.002 A step for periodic ROY).
   */
  @Test
  public void testFloat64TranslationInvarianceAndFiniteDifferences() {
    Path model = AIMNet2Artifacts.float64();
    for (String name : new String[]{"roy_isolated", "roy_p1", "water_small_triclinic"}) {
      JsonNode reference = find(name);
      double[] xyz = coordinates(reference);
      Crystal crystal = cell(reference);
      try (AIMNet2Force force = new AIMNet2Force(atoms(reference), crystal, model,
          Device.cpu(), 0)) {
        double[] gradient = new double[xyz.length];
        double energy = force.energyAndGradient(xyz, gradient);
        double[] moved = xyz.clone();
        double[] translation = {1.25, -2.0, 0.5};
        if (crystal != null) {
          crystal.toCartesianCoordinates(new double[]{1, -1, 1}, translation);
        }
        for (int i = 0; i < moved.length; i++) {
          moved[i] += translation[i % 3];
        }
        double[] movedGradient = new double[xyz.length];
        assertEquals(name + " translated energy", energy,
            force.energyAndGradient(moved, movedGradient), F64_TRANSLATION_ENERGY_TOLERANCE);
        assertArrayEquals(name + " translated gradient", gradient, movedGradient,
            F64_TRANSLATION_GRADIENT_TOLERANCE);
        // All components of the first three atoms, to cover each axis of several atoms.
        for (int index = 0; index < Math.min(9, xyz.length); index++) {
          double[] plus = xyz.clone();
          double[] minus = xyz.clone();
          plus[index] += F64_FINITE_DIFFERENCE_STEP;
          minus[index] -= F64_FINITE_DIFFERENCE_STEP;
          double numerical = (force.energy(plus) - force.energy(minus))
              / (2 * F64_FINITE_DIFFERENCE_STEP);
          assertEquals(name + " gradient component " + index, numerical, gradient[index],
              F64_FINITE_DIFFERENCE_TOLERANCE);
        }
      }
    }
  }

  private Path stage(JsonNode reference, Path model) throws Exception {
    String name = reference.path("name").asText();
    Path root = temporaryFolder.newFolder(name).toPath();
    List<String> original = Files.readAllLines(getResourceFile("Y.P1.xyz").toPath());
    int count = reference.path("atom_count").intValue();
    StringBuilder xyz = new StringBuilder().append(count).append(' ').append(name).append('\n');
    if (!reference.path("cell_angstrom_row_vectors").isNull()) {
      xyz.append(original.get(1)).append('\n');
    }
    for (int i = 0; i < count; i++) {
      xyz.append(original.get(i + 2)).append('\n');
    }
    Path result = root.resolve(name + ".xyz");
    Files.writeString(result, xyz);
    Files.copy(getResourceFile("roy.patch").toPath(), root.resolve("roy.patch"));
    Files.writeString(root.resolve(name + ".properties"), properties(model, false));
    return result;
  }

  private static String properties(Path model, boolean enabled) {
    return "forcefield AMOEBA_BIO_2018\npatch roy.patch\nspacegroup P1\n"
        + "aimnet2term " + enabled + "\n"
        + "aimnet2-charge 0\naimnet2-torchscript " + model + "\n";
  }

  private static void assertReference(JsonNode reference, double energy, double[] gradient) {
    assertEquals(reference.path("name").asText() + " total energy",
        reference.path("energy_ev").doubleValue() * EV_TO_KCAL_PER_MOL,
        energy, energyTolerance(reference));
    assertNotNull(gradient);
    assertEquals(reference.path("atom_count").intValue() * 3, gradient.length);
    for (int i = 0; i < gradient.length; i++) {
      double expected = -reference.path("forces_ev_per_angstrom").get(i / 3).get(i % 3)
          .doubleValue() * EV_TO_KCAL_PER_MOL;
      assertEquals(reference.path("name").asText() + " gradient component " + i,
          expected, gradient[i], gradientTolerance(reference));
    }
  }

  private static double gradientTolerance(JsonNode reference) {
    return reference.path("cell_angstrom_row_vectors").isNull()
        ? GRADIENT_TOLERANCE : PERIODIC_GRADIENT_TOLERANCE;
  }

  private static double energyTolerance(JsonNode reference) {
    return reference.path("atom_count").intValue() * ENERGY_TOLERANCE_PER_ATOM;
  }

  private static Atom[] atoms(JsonNode reference) {
    Atom[] atoms = new Atom[reference.path("atom_count").intValue()];
    for (int i = 0; i < atoms.length; i++) {
      AtomType type = new AtomType(i + 1, i + 1, "X", "AIMNet2 reference atom",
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

  private static Crystal cell(JsonNode reference) {
    JsonNode matrix = reference.path("cell_angstrom_row_vectors");
    if (matrix.isNull()) {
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

  private static Path optionalArtifact() {
    return AIMNet2Artifacts.mixed();
  }

  private static JsonNode find(String name) {
    for (JsonNode reference : REFERENCE.path("cases")) {
      if (name.equals(reference.path("name").asText())) {
        return reference;
      }
    }
    throw new AssertionError("Missing native reference case " + name);
  }

  private static JsonNode loadReference() {
    try (InputStream stream = AIMNet2PeriodicTest.class.getResourceAsStream("/aimnet2-reference.json")) {
      assertNotNull(stream);
      return new ObjectMapper().readTree(stream);
    } catch (Exception exception) {
      throw new ExceptionInInitializerError(exception);
    }
  }
}
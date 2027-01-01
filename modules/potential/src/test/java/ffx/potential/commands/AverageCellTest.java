//******************************************************************************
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
//******************************************************************************
package ffx.potential.commands;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.crystal.Crystal;
import ffx.potential.utils.PotentialTest;
import org.junit.Test;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.stream.IntStream;

/**
 * Test the AverageCell command.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AverageCellTest extends PotentialTest {

  /**
   * A P1 cell with four molecules of 27 atoms. Its properties request a machine learning potential, which
   * must not be loaded.
   */
  private static final String P1 = "Y.P1";
  /**
   * Cells of P1 snapshots. The angles alpha and gamma are 90 degrees in the starting structure.
   */
  private static final double[][] CELLS = {
      {8.0, 16.0, 8.0, 80.0, 100.0, 95.0},
      {8.5, 17.0, 8.6, 91.0, 92.0, 89.0},
      {8.7, 17.4, 8.4, 89.5, 93.0, 90.5},
      {8.6, 17.2, 8.5, 90.5, 92.4, 90.2},
      {8.4, 17.5, 8.7, 88.0, 91.0, 91.0}};

  /**
   * Copy a structure with its properties to a temporary directory.
   */
  private Path stage(String name, String propertyExtension) throws IOException {
    Path directory = registerTemporaryDirectory();
    for (String extension : new String[]{".xyz", propertyExtension}) {
      Files.copy(Path.of(getResourcePath(name + extension)), directory.resolve(name + extension));
    }
    return directory.resolve(name + ".xyz");
  }

  /**
   * Write the coordinates of a structure with the given cells.
   */
  private static Path archive(Path structure, String name, double[]... cells) throws IOException {
    List<String> lines = Files.readAllLines(structure);
    boolean hasCell = lines.get(1).trim().split("\\s+")[0].contains(".");
    List<String> atoms = lines.subList(hasCell ? 2 : 1, lines.size());
    List<String> archive = new ArrayList<>();
    for (double[] c : cells) {
      archive.add(lines.getFirst());
      archive.add(String.format(Locale.ROOT, "%14.8f%14.8f%14.8f%14.8f%14.8f%14.8f", c[0], c[1], c[2], c[3], c[4], c[5]));
      archive.addAll(atoms);
    }
    return Files.write(structure.resolveSibling(name), archive);
  }

  private static Crystal crystal(double[] c, String spaceGroup) {
    return new Crystal(c[0], c[1], c[2], c[3], c[4], c[5], spaceGroup);
  }

  private static double[] read(String line, int from) {
    String[] tokens = line.trim().split("\\s+");
    return IntStream.range(from, from + (from == 0 ? 6 : 3)).mapToDouble(i -> Double.parseDouble(tokens[i])).toArray();
  }

  private static double distance(List<String> lines, int i, int j) {
    double[] x = read(lines.get(2 + i), 2);
    double[] y = read(lines.get(2 + j), 2);
    return Math.sqrt(Math.pow(x[0] - y[0], 2) + Math.pow(x[1] - y[1], 2) + Math.pow(x[2] - y[2], 2));
  }

  private AverageCell run(Object... args) {
    String[] strings = new String[args.length];
    for (int i = 0; i < args.length; i++) {
      strings[i] = args[i].toString();
    }
    binding.setVariable("args", strings);
    AverageCell command = new AverageCell(binding);
    potentialScript = command;
    return command.run();
  }

  /**
   * The average of two trajectories, without the first snapshot, and the structure that is saved.
   */
  @Test
  public void testAverageAndSavedStructure() throws IOException {
    Path structure = stage(P1, ".properties");
    Path properties = structure.resolveSibling(P1 + ".properties");
    List<String> source = new ArrayList<>(Files.readAllLines(properties));
    source.add("a-axis 1.0");
    Files.write(properties, source);
    Files.copy(Path.of(getResourcePath("roy.patch")), structure.resolveSibling("roy.patch"));
    Path first = archive(structure, "one.arc", CELLS[0], CELLS[1], CELLS[2]);
    Path second = archive(structure, "two.arc", CELLS[3], CELLS[4]);
    // The job was killed while it was writing this snapshot.
    Files.writeString(second, Files.readString(second) + "    108  Y\n   1.0  1.0  1.0  90.0  90.0  90.0\n");
    Path stem = structure.resolveSibling("average");
    Path csv = structure.resolveSibling("average.csv");

    AverageCell command = run("-s", 2, "-o", "average", "--csv", csv, structure, first, second);

    double volume = 0.0;
    double[] mean = new double[6];
    for (int i = 1; i < 5; i++) {
      volume += crystal(CELLS[i], "P1").volume / 4.0;
      for (int j = 0; j < 6; j++) {
        mean[j] += CELLS[i][j] / 4.0;
      }
    }
    mean[3] = 90.0;
    mean[5] = 90.0;
    double[] cell = command.getAverageCell();
    assertEquals(volume, command.getAverageVolume(), 1.0e-5);
    assertEquals(volume, crystal(cell, "P1").volume, 1.0e-5);
    double scale = Math.cbrt(volume / crystal(mean, "P1").volume);
    assertArrayEquals(new double[]{scale * mean[0], scale * mean[1], scale * mean[2], 90.0, mean[4], 90.0}, cell, 1.0e-6);
    assertTrue(command.getNotes().toString().contains("few independent"));

    // The structure has the average cell, and its molecules keep their shape, but have moved.
    List<String> original = Files.readAllLines(structure);
    List<String> saved = Files.readAllLines(Path.of(stem + ".xyz"));
    assertArrayEquals(cell, read(saved.get(1), 0), 1.0e-7);
    for (int molecule = 0; molecule < 4; molecule++) {
      for (int i = 1; i < 27; i++) {
        assertEquals(distance(original, 27 * molecule, 27 * molecule + i),
            distance(saved, 27 * molecule, 27 * molecule + i), 1.0e-6);
      }
    }
    assertTrue(Math.abs(distance(original, 0, 27) - distance(saved, 0, 27)) > 1.0e-3);

    // The properties are kept, except for the unit cell.
    List<String> copied = Files.readAllLines(Path.of(stem + ".properties"));
    assertTrue(copied.getFirst().startsWith("# Generated by AverageCell"));
    assertTrue(copied.contains("umaterm true"));
    assertFalse(copied.contains("a-axis 1.0"));
    assertNull(System.getProperty("umaterm"));

    List<String> table = Files.readAllLines(csv);
    assertEquals(2, table.size());
    assertEquals(table.get(0).split(",").length, table.get(1).split(",").length);

    // Files are not overwritten.
    assertThrows(IllegalArgumentException.class, () -> run("-o", stem, structure, first));
  }

  /**
   * The cell satisfies the restrictions of the space group. A single file begins with the starting structure.
   */
  @Test
  public void testSpaceGroup() throws IOException {
    Path structure = stage("1n7s.P212121", ".key");
    double[] start = {39.0, 51.0, 181.0, 90.0, 90.0, 90.0};
    double[] end = {41.0, 52.0, 182.0, 90.0, 90.0, 90.0};
    Path trajectory = archive(structure, "1n7s.P212121.arc", start, end);
    AverageCell command = run(trajectory);
    double volume = 0.5 * (39.0 * 51.0 * 181.0 + 41.0 * 52.0 * 182.0);
    assertEquals(volume, command.getAverageVolume(), 1.0e-4);
    double scale = Math.cbrt(volume / (40.0 * 51.5 * 181.5));
    assertArrayEquals(new double[]{scale * 40.0, scale * 51.5, scale * 181.5, 90.0, 90.0, 90.0},
        command.getAverageCell(), 1.0e-6);
  }

  /**
   * Input that cannot give an average.
   */
  @Test
  public void testErrors() throws IOException {
    Path structure = stage("1n7s.P212121", ".key");
    double[] cell = {39.0, 51.0, 181.0, 90.0, 90.0, 90.0};
    Path trajectory = archive(structure, "constant.arc", cell, cell, cell);
    assertTrue(run(structure, trajectory).getNotes().toString().contains("does not change"));
    assertThrows(IllegalArgumentException.class, () -> run("-s", 3, structure, trajectory));
    assertThrows(IllegalArgumentException.class, () -> run("-f", 4, structure, trajectory));
    assertThrows(IllegalArgumentException.class, () -> run(structure, structure.resolveSibling("missing.arc")));
    Path empty = Files.createFile(structure.resolveSibling("empty.arc"));
    assertThrows(IllegalArgumentException.class, () -> run(structure, empty));
  }
}

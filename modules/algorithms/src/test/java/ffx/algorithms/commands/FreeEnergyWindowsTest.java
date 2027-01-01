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
package ffx.algorithms.commands;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.numerics.estimator.MBARFilter;
import ffx.potential.parsers.BARFilter;
import org.junit.Test;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Test the evaluation of the energies of all windows by the BAR and MBAR commands.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class FreeEnergyWindowsTest extends AlgorithmsTest {

  private static final double[] LAMBDAS = {0.0, 0.85, 1.0};
  private static final String LIST = "0,0.85,1";

  /**
   * Both commands find the windows in subdirectories, and use the listed lambda values.
   */
  @Test
  public void testWindows() throws IOException {
    Path directory = createWindows(3);
    String structure = directory.resolve("water.xyz").toString();
    run(new BAR(binding), "--lambdas", LIST, "--ac", "1-3", structure);
    run(new MBAR(binding), "--lambdas", LIST, "--ac", "1-3", structure);

    Path mbarFiles = directory.resolve("mbarFiles");
    assertArrayEquals(LAMBDAS, new MBARFilter(mbarFiles.toFile(), false).getLambdas(), 0.0);
    double[][][] energies = new double[3][][];
    for (int i = 0; i < 3; i++) {
      energies[i] = readMBAR(mbarFiles.resolve("energy_" + i + ".mbar"));
      // The last snapshot of each window is incomplete.
      assertEquals(2 + i, energies[i].length);
    }
    for (int i = 0; i < 2; i++) {
      BARFilter bar = new BARFilter(directory.resolve("windows/window_" + i + ".bar").toFile());
      assertTrue(bar.readFile());
      assertArrayEquals(column(energies[i], i), bar.getE1l1(), 1.0e-8);
      assertArrayEquals(column(energies[i], i + 1), bar.getE1l2(), 1.0e-8);
      assertArrayEquals(column(energies[i + 1], i), bar.getE2l1(), 1.0e-8);
      assertArrayEquals(column(energies[i + 1], i + 1), bar.getE2l2(), 1.0e-8);
    }
    assertTrue("The energy should depend on lambda.", Math.abs(energies[0][0][0] - energies[0][0][1]) > 0.01);

    // A second evaluation replaces the files. Lambda 0.5 is evenly spaced.
    run(new BAR(binding), "--ns", "3", "--ac", "1-3", structure);
    try (var files = Files.list(directory.resolve("windows"))) {
      assertEquals(2, files.count());
    }
    BARFilter bar = new BARFilter(directory.resolve("windows/window_0.bar").toFile());
    assertTrue(bar.readFile());
    assertTrue("The energies should be replaced.", Math.abs(bar.getE1l2()[0] - energies[0][0][1]) > 0.01);

    // The energies of one window.
    Path one = Files.createDirectory(directory.resolve("one"));
    Files.copy(directory.resolve("water.xyz"), directory.resolve("1/water.xyz"));
    Files.copy(directory.resolve("water.properties"), directory.resolve("1/water.properties"));
    run(new MBAR(binding), "--lambdas", LIST, "--ac", "1-3", "--oD", one.toString(),
        directory.resolve("1/water.xyz").toString());
    double[][] same = readMBAR(one.resolve("energy_0.mbar"));
    assertEquals(energies[1].length, same.length);
    for (int i = 0; i < same.length; i++) {
      assertArrayEquals(energies[1][i], same[i], 1.0e-8);
    }
  }

  /**
   * Missing archives and wrong lambda values are errors.
   */
  @Test
  public void testErrors() throws IOException {
    Path directory = createWindows(2);
    String structure = directory.resolve("water.xyz").toString();
    for (String[] args : new String[][] {
        {"--lambdas", LIST, "--ac", "1-3", structure},
        {"--lambdas", "0,1,0.5", "--ac", "1-3", structure},
        {"--lambdas", "0,1.5", "--ac", "1-3", structure},
        {"--lambdas", "0.5", "--ac", "1-3", structure},
        {"--nL", "4", "--lambdas", "0,1", "--ac", "1-3", structure}}) {
      assertThrows(IllegalArgumentException.class, () -> run(new MBAR(binding), args));
      if (args[0].equals("--nL")) {
        args[0] = "--ns";
      }
      assertThrows(IllegalArgumentException.class, () -> run(new BAR(binding), args));
    }
    assertTrue("No energies should be written.", Files.notExists(directory.resolve("windows")));
    assertThrows(IllegalArgumentException.class, () -> run(new BAR(binding), "--eb", "--ns", "3", structure));
  }

  private void run(ffx.algorithms.cli.AlgorithmsCommand command, String... args) {
    binding.setVariable("args", args);
    algorithmsScript = command;
    command.run();
  }

  /**
   * Create a structure and the archives of several windows with 2, 3, ... complete snapshots.
   */
  private Path createWindows(int windows) throws IOException {
    List<String> snapshot = new ArrayList<>(Files.readAllLines(Path.of(getResourcePath("watertiny.xyz"))));
    Path directory = registerTemporaryDirectory();
    Files.write(directory.resolve("water.xyz"), snapshot);
    Files.writeString(directory.resolve("water.properties"), "forcefield amoeba-water-2003\n");
    for (int i = 0; i < windows; i++) {
      List<String> archive = new ArrayList<>();
      for (int j = 0; j < i + 3; j++) {
        double axis = 9.3215 + 0.02 * (i + 2 * j);
        snapshot.set(1, String.format(Locale.US, "%12.6f %12.6f %12.6f   90.000000   90.000000   90.000000",
            axis, axis, axis));
        archive.addAll(snapshot);
      }
      Files.write(Files.createDirectory(directory.resolve(Integer.toString(i))).resolve("water.arc"),
          archive.subList(0, archive.size() - 5));
    }
    return directory;
  }

  private static double[] column(double[][] energies, int lambda) {
    double[] column = new double[energies.length];
    for (int i = 0; i < column.length; i++) {
      column[i] = energies[i][lambda];
    }
    return column;
  }

  /**
   * Read the energies of a file [snapshot][lambda].
   */
  private static double[][] readMBAR(Path path) throws IOException {
    return Files.readAllLines(path).stream().skip(1).map(line -> {
      String[] tokens = line.trim().split("\\s+");
      double[] energies = new double[tokens.length - 1];
      for (int i = 0; i < energies.length; i++) {
        energies[i] = Double.parseDouble(tokens[i + 1]);
      }
      return energies;
    }).toArray(double[][]::new);
  }
}

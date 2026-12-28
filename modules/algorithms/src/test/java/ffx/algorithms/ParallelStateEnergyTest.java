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
package ffx.algorithms;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.parsers.SystemFilter;
import ffx.potential.utils.PotentialsUtils;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.Test;

/**
 * Test the evaluation of archives for free energy differences.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ParallelStateEnergyTest extends AlgorithmsTest {

  /**
   * Snapshots from constant pressure sampling have different unit cells. The energy of each snapshot
   * must match that of the same snapshot opened from its own file.
   */
  @Test
  public void testSnapshotsWithDifferentCells() throws IOException {
    Path source = Path.of(getResourcePath("watertiny.xyz"));
    Path directory = registerTemporaryDirectory();
    double[] axes = {9.3215, 9.4215, 9.2215};
    PotentialsUtils utils = new PotentialsUtils();

    // Write each snapshot to its own file and to an archive.
    List<String> snapshot = new ArrayList<>(Files.readAllLines(source));
    List<String> archive = new ArrayList<>();
    double[] expected = new double[axes.length];
    for (int i = 0; i < axes.length; i++) {
      snapshot.set(1, String.format("%12.6f %12.6f %12.6f   90.000000   90.000000   90.000000",
          axes[i], axes[i], axes[i]));
      archive.addAll(snapshot);
      Path file = directory.resolve("snapshot" + i + ".xyz");
      Files.write(file, snapshot);
      writeProperties(directory.resolve("snapshot" + i + ".properties"));
      ForceFieldEnergy energy = utils.openQuietly(file.toString()).getPotentialEnergy();
      expected[i] = energy.energy(energy.getCoordinates(null), false);
      energy.destroy();
    }
    assertTrue("The unit cell should change the energy.", Math.abs(expected[0] - expected[1]) > 0.1);
    assertTrue("The unit cell should change the energy.", Math.abs(expected[0] - expected[2]) > 0.1);

    // Open the first snapshot, and evaluate the archive for two states.
    Path first = directory.resolve("water.xyz");
    Files.write(first, archive.subList(0, snapshot.size()));
    writeProperties(directory.resolve("water.properties"));
    File archiveFile = directory.resolve("water.arc").toFile();
    Files.write(archiveFile.toPath(), archive);
    MolecularAssembly assembly = utils.openQuietly(first.toString());
    SystemFilter filter = utils.getFilter();
    ForceFieldEnergy potential = assembly.getPotentialEnergy();
    String[][] paths = {{archiveFile.getPath()}, {archiveFile.getPath()}};
    ParallelStateEnergy parallelStateEnergy = new ParallelStateEnergy(2, new double[] {0.0, 1.0},
        new MolecularAssembly[] {assembly}, potential, paths, new SystemFilter[] {filter});
    double[][] low = new double[2][];
    double[][] at = new double[2][];
    double[][] high = new double[2][];
    double[][] volume = new double[2][];
    parallelStateEnergy.evaluateStates(low, at, high, volume);

    for (int state = 0; state < 2; state++) {
      assertEquals(axes.length, at[state].length);
      for (int i = 0; i < axes.length; i++) {
        assertEquals("Energy of snapshot " + i, expected[i], at[state][i], 1.0e-6);
        assertEquals("Volume of snapshot " + i, Math.pow(axes[i], 3), volume[state][i], 1.0e-6);
      }
    }
    potential.destroy();
  }

  /**
   * Write the properties for a snapshot.
   *
   * @param path The properties file.
   * @throws IOException If the file cannot be written.
   */
  private static void writeProperties(Path path) throws IOException {
    Files.writeString(path, "forcefield amoeba-water-2003\n");
  }
}

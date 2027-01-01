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
package ffx.potential.parsers;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.crystal.Crystal;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

/**
 * Test the files that are needed to continue a simulation.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ArchiveFramesTest {

  private static final String ATOMS = "      1  C      1.00000000   -2.00000000    3.00000000    10       2\n"
      + "      2  C      2.00000000   -2.00000000    3.00000000    10       1\n";
  private static final String APERIODIC = "      2  ethane Time: 1.000e-01\n" + ATOMS;
  private static final String PERIODIC = "      2  ethane Time: 1.000e-01\n"
      + "   10.00000000   11.00000000   12.00000000   90.00000000  100.00000000   90.00000000\n" + ATOMS;

  @Rule
  public TemporaryFolder folder = new TemporaryFolder();

  @Test
  public void testFrames() throws IOException {
    for (String frame : new String[]{APERIODIC, PERIODIC}) {
      Path path = folder.newFile().toPath();
      // More frames than the initial size of the array, and an incomplete one.
      String frames = frame.repeat(100);
      Files.writeString(path, frames + frame.substring(0, frame.length() - 1));
      ArchiveFrames archive = new ArchiveFrames(path.toFile(), 2);
      assertEquals(100, archive.getCount());
      assertThrows(IOException.class, () -> archive.truncate(101));
      assertTrue(archive.truncate(100));
      assertEquals(frames, Files.readString(path));
      assertFalse(archive.truncate(100));
      assertTrue(archive.truncate(3));
      assertEquals(frame.repeat(3), Files.readString(path));
      assertEquals(3, new ArchiveFrames(path.toFile(), 2).getCount());
      assertTrue(archive.truncate(0));
      assertEquals(0, Files.size(path));
    }
  }

  @Test
  public void testOtherFiles() throws IOException {
    File missing = new File(folder.getRoot(), "missing.arc");
    ArchiveFrames archive = new ArchiveFrames(missing, 2);
    assertEquals(0, archive.getCount());
    assertFalse(archive.truncate(0));
    assertFalse(missing.exists());
    Path path = folder.newFile().toPath();
    Files.writeString(path, PERIODIC);
    assertThrows(IOException.class, () -> new ArchiveFrames(path.toFile(), 3));
  }

  /**
   * The total time is optional and does not change how the file is read. The title can contain the time of the
   * frame that the simulation started from.
   */
  @Test
  public void testTotalTime() throws IOException {
    DYNFilter filter = new DYNFilter("ethane Time: 2.500e+01");
    Crystal crystal = new Crystal(10.0, 11.0, 12.0, 90.0, 100.0, 90.0, "P1");
    double[] x = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    File file = new File(folder.getRoot(), "ethane.dyn");
    assertTrue(filter.writeDYN(file, crystal, x, x, x, x));
    assertTrue(Double.isNaN(DYNFilter.readTotalTime(file)));
    assertTrue(filter.writeDYN(file, crystal, x, x, x, x, 123456.789));
    assertEquals(123456.789, DYNFilter.readTotalTime(file), 1.0e-6);
    double[] y = new double[6];
    assertTrue(filter.readDYN(file, crystal, y, new double[6], new double[6], new double[6]));
    assertEquals(6.0, y[5], 0.0);
    assertFalse(new File(folder.getRoot(), "ethane.dyn.tmp").exists());
  }
}

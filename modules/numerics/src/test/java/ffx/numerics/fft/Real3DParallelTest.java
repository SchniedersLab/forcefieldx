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
package ffx.numerics.fft;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.fail;

import edu.rit.pj.IntegerSchedule;
import edu.rit.pj.ParallelTeam;
import java.util.Arrays;
import java.util.Collection;
import java.util.Random;

import ffx.utilities.FFXTest;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** @author Michael J. Schnieders */
@RunWith(Parameterized.class)
public class Real3DParallelTest extends FFXTest {

  private final String info;
  private final int nx;
  private final int ny;
  private final int nz;
  private final int tot;
  private final double[] data;
  private final double[] expected;
  private final double[] recip;
  private final ParallelTeam parallelTeam;
  private final double tolerance = 1.0e-14;

  public Real3DParallelTest(String info, int nx, int ny, int nz, int nCPUs) {
    this.info = info;
    this.nx = nx;
    this.ny = ny;
    this.nz = nz;
    tot = nx * ny * nz;
    int paddedTot = (nx + 2) * ny * nz;
    data = new double[paddedTot * 2];
    expected = new double[tot];
    recip = new double[tot];
    parallelTeam = new ParallelTeam(nCPUs);
  }

  @Parameters
  public static Collection<Object[]> data() {
    return Arrays.asList(
        new Object[][] {
          {"Test nx=32, ny=32, nz=32, nCPUs=1}", 32, 32, 32, 1},
          {"Test nx=32, ny=32, nz=32, nCPUs=2}", 32, 32, 32, 2},
          {"Test nx=32, ny=45, nz=21, nCPUs=1}", 32, 45, 21, 1},
          {"Test nx=32, ny=45, nz=21, nCPUs=2}", 32, 45, 21, 2},
          {"Test nx=8, ny=5, nz=6, nCPUs=3}", 8, 5, 6, 3}
        });
  }

  @Before
  public void setUp() {
    Random random = new Random(1);
    int paddedIndex = 0;
    int index = 0;
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          double r = random.nextDouble();
          data[paddedIndex++] = r;
          expected[index] = r;
          recip[index++] = 1.0e0;
        }
        paddedIndex += 2;
      }
    }
  }

  @After
  public void after() throws Exception {
    parallelTeam.shutdown();
  }

  /** Test of convolution method, of class Real3DParallel. */
  @Test
  public void testConvolution() {
    Real3DParallel real3D = new Real3DParallel(nx, ny, nz, parallelTeam);
    real3D.setRecip(recip);
    real3D.convolution(data);
    int paddedIndex = 0;
    int index = 0;
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          double actual = data[paddedIndex++] / tot;
          double orig = expected[index++];
          assertEquals(info, orig, actual, tolerance);
        }
        paddedIndex += 2;
      }
    }
  }

  /** Test of the fft and ifft methods, of class Real3DParallel. */
  @Test
  public void testFft() {
    Real3DParallel real3D = new Real3DParallel(nx, ny, nz, parallelTeam);
    real3D.fft(data);
    real3D.ifft(data);
    int paddedIndex = 0;
    int index = 0;
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          double actual = data[paddedIndex++] / tot;
          double orig = expected[index++];
          assertEquals(info, orig, actual, tolerance);
        }
        paddedIndex += 2;
      }
    }
  }

  /** Compare the FFT, inverse FFT and convolution to a DFT for several schedules. */
  @Test
  public void testMatchesDFT() {
    // A null schedule selects the default.
    IntegerSchedule[] schedules = {
        null, IntegerSchedule.fixed(), IntegerSchedule.dynamic(), IntegerSchedule.guided()};
    String[] names = {"default", "fixed", "dynamic", "guided"};
    for (int i = 0; i < schedules.length; i++) {
      Real3DParallel real3D = new Real3DParallel(nx, ny, nz, parallelTeam, schedules[i]);
      Real3DTest.compareToDFT(info + " " + names[i] + " schedule", nx, ny, nz,
          real3D::setRecip, real3D::fft, real3D::ifft, real3D::convolution);
    }
  }

  /** Unsupported dimensions should be rejected. */
  @Test
  public void testInvalidDimensions() {
    int[][] dimensions = {{2, ny, nz}, {5, ny, nz}, {nx, 1, nz}, {nx, ny, 1}, {0, ny, nz}};
    for (int[] d : dimensions) {
      try {
        new Real3DParallel(d[0], d[1], d[2], parallelTeam);
      } catch (IllegalArgumentException e) {
        continue;
      }
      fail(" An IllegalArgumentException was expected for " + Arrays.toString(d));
    }
  }
}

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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.fail;

import java.util.Arrays;
import java.util.Collection;
import java.util.Random;
import java.util.function.Consumer;

import ffx.utilities.FFXTest;
import org.junit.Before;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** @author Michael J. Schnieders */
@RunWith(Parameterized.class)
public class Real3DTest extends FFXTest {

  private final String info;
  private final int nx;
  private final int ny;
  private final int nz;
  private final int tot;
  private final double[] data;
  private final double[] expected;
  private final double[] recip;
  private final double tolerance = 1.0e-14;

  public Real3DTest(String info, int nx, int ny, int nz) {
    this.info = info;
    this.nx = nx;
    this.ny = ny;
    this.nz = nz;
    int paddedTot = (nx + 2) * ny * nz;
    tot = nx * ny * nz;
    data = new double[paddedTot];
    expected = new double[tot];
    recip = new double[tot];
  }

  @Parameters
  public static Collection<Object[]> data() {
    return Arrays.asList(
        new Object[][] {
          {"Test nx=32, ny=32, nz=32}", 32, 32, 32},
          {"Test nx=32, ny=45, nz=21}", 32, 45, 21},
          {"Test nx=8, ny=5, nz=6}", 8, 5, 6}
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

  /** Test of convolution method, of class Real3D. */
  @Test
  public void testConvolution() {
    Real3D real3D = new Real3D(nx, ny, nz);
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

  /** Test of the fft and ifft methods, of class Real3D. */
  @Test
  public void testFft() {
    Real3D real3D = new Real3D(nx, ny, nz);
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

  /** Compare the FFT, inverse FFT and convolution to a DFT. */
  @Test
  public void testMatchesDFT() {
    Real3D real3D = new Real3D(nx, ny, nz);
    compareToDFT(info, nx, ny, nz, real3D::setRecip, real3D::fft, real3D::ifft, real3D::convolution);
  }

  /** Unsupported dimensions should be rejected. */
  @Test
  public void testInvalidDimensions() {
    int[][] dimensions = {{2, ny, nz}, {5, ny, nz}, {nx, 1, nz}, {nx, ny, 1}, {0, ny, nz}};
    for (int[] d : dimensions) {
      try {
        new Real3D(d[0], d[1], d[2]);
      } catch (IllegalArgumentException e) {
        continue;
      }
      fail(" An IllegalArgumentException was expected for " + Arrays.toString(d));
    }
  }

  /**
   * Compare a real 3D FFT, inverse FFT and convolution to a DFT.
   *
   * @param info     A description of the test.
   * @param nx       The X-dimension.
   * @param ny       The Y-dimension.
   * @param nz       The Z-dimension.
   * @param setRecip Set the reciprocal space data.
   * @param fft      Compute the FFT in-place.
   * @param ifft     Compute the un-normalized inverse FFT in-place.
   * @param convolve Compute the un-normalized convolution in-place.
   */
  static void compareToDFT(String info, int nx, int ny, int nz, Consumer<double[]> setRecip,
                           Consumer<double[]> fft, Consumer<double[]> ifft, Consumer<double[]> convolve) {
    int tot = nx * ny * nz;
    Random random = new Random(2);
    double[] input = new double[2 * tot];
    for (int i = 0; i < tot; i++) {
      input[2 * i] = random.nextDouble() - 0.5;
    }
    double[] dft = new double[2 * tot];
    Complex3D.dft(input, dft, nx, ny, nz);

    // Reciprocal space values that vary with position, subject to r[-k] = r[k].
    double[] multiplier = new double[tot];
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          double r = random.nextDouble();
          multiplier[index(x, y, z, nx, ny)] = r;
          multiplier[index((nx - x) % nx, (ny - y) % ny, (nz - z) % nz, nx, ny)] = r;
        }
      }
    }

    // Use the conjugate to compute the un-normalized inverse from a forward DFT.
    double[] product = new double[2 * tot];
    for (int i = 0; i < tot; i++) {
      product[2 * i] = dft[2 * i] * multiplier[i];
      product[2 * i + 1] = -dft[2 * i + 1] * multiplier[i];
    }
    double[] convolution = new double[2 * tot];
    Complex3D.dft(product, convolution, nx, ny, nz);

    // Collect the unique half of frequency space, and the real space values.
    int nx1 = nx / 2 + 1;
    double[] real = new double[(nx + 2) * ny * nz];
    double[] frequency = new double[(nx + 2) * ny * nz];
    double[] halfRecip = new double[nx1 * ny * nz];
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          real[Real3D.iReal3D(x, y, z, nx, ny)] = input[2 * index(x, y, z, nx, ny)];
        }
        for (int x = 0; x < nx1; x++) {
          int i = Real3D.iReal3D(2 * x, y, z, nx, ny);
          frequency[i] = dft[2 * index(x, y, z, nx, ny)];
          frequency[i + 1] = dft[2 * index(x, y, z, nx, ny) + 1];
          halfRecip[x + nx1 * (y + ny * z)] = multiplier[index(x, y, z, nx, ny)];
        }
      }
    }

    setRecip.accept(halfRecip);

    double[] actual = real.clone();
    fft.accept(actual);
    assertArrayEquals(info + " fft", frequency, actual, 1.0e-10);

    // The inverse begins from the DFT, so it does not depend on the forward FFT.
    actual = frequency.clone();
    ifft.accept(actual);
    checkRealSpace(info + " ifft", nx, ny, nz, input, tot, actual);

    actual = real.clone();
    convolve.accept(actual);
    checkRealSpace(info + " convolution", nx, ny, nz, convolution, 1.0, actual);
  }

  /** Index of a value within an array without padding. */
  private static int index(int x, int y, int z, int nx, int ny) {
    return x + nx * (y + ny * z);
  }

  /** Compare the real part of interleaved values to padded real space values, ignoring the padding. */
  private static void checkRealSpace(String message, int nx, int ny, int nz,
                                     double[] expect, double scale, double[] actual) {
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          assertEquals(message + " [" + x + ", " + y + ", " + z + "]",
              scale * expect[2 * index(x, y, z, nx, ny)], actual[Real3D.iReal3D(x, y, z, nx, ny)], 1.0e-8);
        }
      }
    }
  }
}

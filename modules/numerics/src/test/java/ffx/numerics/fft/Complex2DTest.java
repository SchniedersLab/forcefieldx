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

import ffx.utilities.FFXTest;
import org.junit.Before;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

import java.util.Arrays;
import java.util.Collection;
import java.util.Random;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.fail;

/**
 * @author Michael J. Schnieders
 */
@RunWith(Parameterized.class)
public class Complex2DTest extends FFXTest {

  private final String info;
  private final int nx;
  private final int ny;
  private final int tot;
  private final double[] data;
  private final double[] dataBlocked;
  private final double[] expected;
  private final double tolerance = 1.0e-14;

  public Complex2DTest(String info, int nx, int ny) {
    this.info = info;
    this.nx = nx;
    this.ny = ny;
    tot = nx * ny;
    data = new double[tot * 2];
    dataBlocked = new double[tot * 2];
    expected = new double[tot];
  }

  @Parameters
  public static Collection<Object[]> data() {
    return Arrays.asList(
        new Object[][]{
            {"Test {nx=32, ny=32}", 32, 32},
            {"Test {nx=45, ny=21}", 45, 21},
            {"Test {nx=21, ny=45}", 21, 45},
            {"Test {nx=2, ny=6}", 2, 6},
            {"Test {nx=6, ny=2}", 6, 2},
            {"Test {nx=48, ny=64}", 48, 64}
        });
  }

  @Before
  public void setUp() {
    Random random = new Random(1);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double r = random.nextDouble();
      data[index] = r;
      dataBlocked[i] = r;
      expected[i] = r;
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testInterleavedScalar() {
    Complex2D complex2D = new Complex2D(nx, ny);
    complex2D.setUseSIMD(false);
    complex2D.setPackFFTs(false);
    int offset = 0;
    complex2D.fft(data, offset);
    complex2D.ifft(data, offset);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double actual = data[index] / tot;
      double orig = expected[i];
      assertEquals(info, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testBlockedScalar() {
    Complex2D complex2D = new Complex2D(nx, ny, DataLayout2D.BLOCKED_XY, nx * ny);
    complex2D.setUseSIMD(false);
    complex2D.setPackFFTs(false);
    int offset = 0;
    complex2D.fft(dataBlocked, offset);
    complex2D.ifft(dataBlocked, offset);
    for (int i = 0; i < tot; i++) {
      double actual = dataBlocked[i] / tot;
      double orig = expected[i];
      String message = info + " i = " + i;
      assertEquals(message, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testInterleavedSIMD() {
    Complex2D complex2D = new Complex2D(nx, ny);
    complex2D.setUseSIMD(true);
    complex2D.setPackFFTs(false);
    int offset = 0;
    complex2D.fft(data, offset);
    complex2D.ifft(data, offset);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double actual = data[index] / tot;
      double orig = expected[i];
      assertEquals(info, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testBlockedSIMD() {
    Complex2D complex2D = new Complex2D(nx, ny, DataLayout2D.BLOCKED_XY, nx * ny);
    complex2D.setUseSIMD(true);
    complex2D.setPackFFTs(false);
    int offset = 0;
    complex2D.fft(dataBlocked, offset);
    complex2D.ifft(dataBlocked, offset);
    for (int i = 0; i < tot; i++) {
      double actual = dataBlocked[i] / tot;
      double orig = expected[i];
      String message = info + " i = " + i;
      assertEquals(message, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testInterleavedScalarPacked() {
    Complex2D complex2D = new Complex2D(nx, ny);
    complex2D.setUseSIMD(false);
    complex2D.setPackFFTs(true);
    int offset = 0;
    complex2D.fft(data, offset);
    complex2D.ifft(data, offset);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double actual = data[index] / tot;
      double orig = expected[i];
      String message = info + " i = " + i;
      assertEquals(message, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testBlockedScalarPacked() {
    Complex2D complex2D = new Complex2D(nx, ny, DataLayout2D.BLOCKED_XY, nx * ny);
    complex2D.setUseSIMD(false);
    complex2D.setPackFFTs(true);
    int offset = 0;
    complex2D.fft(dataBlocked, offset);
    complex2D.ifft(dataBlocked, offset);
    for (int i = 0; i < tot; i++) {
      double actual = dataBlocked[i] / tot;
      double orig = expected[i];
      String message = info + " i = " + i;
      assertEquals(message, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testInterleavedSIMDPacked() {
    Complex2D complex2D = new Complex2D(nx, ny);
    complex2D.setUseSIMD(true);
    complex2D.setPackFFTs(true);
    int offset = 0;
    complex2D.fft(data, offset);
    complex2D.ifft(data, offset);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double actual = data[index] / tot;
      double orig = expected[i];
      String message = info + " i = " + i;
      assertEquals(message, orig, actual, tolerance);
    }
  }

  /**
   * Test of the fft and ifft methods, of class Complex3D.
   */
  @Test
  public void testBlockedSIMDPacked() {
    Complex2D complex2D = new Complex2D(nx, ny, DataLayout2D.BLOCKED_XY, nx * ny);
    complex2D.setUseSIMD(true);
    complex2D.setPackFFTs(true);
    int offset = 0;
    complex2D.fft(dataBlocked, offset);
    complex2D.ifft(dataBlocked, offset);
    for (int i = 0; i < tot; i++) {
      double actual = dataBlocked[i] / tot;
      double orig = expected[i];
      String message = info + " i = " + i;
      assertEquals(message, orig, actual, tolerance);
    }
  }

  /**
   * Compare interleaved transforms to a DFT.
   */
  @Test
  public void testInterleavedMatchesDFT() {
    compareToDFT(nx, ny, DataLayout2D.INTERLEAVED, 1);
  }

  /**
   * Compare interleaved transforms to a DFT for dimensions with prime factors greater than 7.
   */
  @Test
  public void testLargePrimeFactorsMatchDFT() {
    compareToDFT(22, 13, DataLayout2D.INTERLEAVED, 1);
  }

  /**
   * Compare transforms blocked along X to a DFT.
   */
  @Test
  public void testBlockedXMatchesDFT() {
    compareToDFT(nx, ny, DataLayout2D.BLOCKED_X, nx);
  }

  /**
   * Compare transforms blocked by XY-plane to a DFT.
   */
  @Test
  public void testBlockedXYMatchesDFT() {
    compareToDFT(nx, ny, DataLayout2D.BLOCKED_XY, tot);
    // Imaginary offsets larger than nX * nY.
    compareToDFT(nx, ny, DataLayout2D.BLOCKED_XY, tot + 3);
    compareToDFT(nx, ny, DataLayout2D.BLOCKED_XY, 3 * tot);
  }

  /**
   * Compare the 2D DFT to its definition, and check its arguments.
   */
  @Test
  public void testDFT() {
    int nX = 3;
    int nY = 4;
    Random random = new Random(1);
    double[] input = random.doubles(2 * nX * nY).toArray();
    double[] original = input.clone();
    double[] expect = new double[2 * nX * nY];
    for (int k = 0; k < nX * nY; k++) {
      for (int i = 0; i < nX * nY; i++) {
        double angle = -2.0 * Math.PI
            * ((double) (k % nX) * (i % nX) / nX + (double) (k / nX) * (i / nX) / nY);
        double cos = Math.cos(angle);
        double sin = Math.sin(angle);
        expect[2 * k] += input[2 * i] * cos - input[2 * i + 1] * sin;
        expect[2 * k + 1] += input[2 * i] * sin + input[2 * i + 1] * cos;
      }
    }
    double[] actual = new double[2 * nX * nY];
    Complex2D.dft(input, actual, nX, nY);
    assertArrayEquals(" 2D DFT", expect, actual, 1.0e-12);
    assertArrayEquals(" 2D DFT input", original, input, 0.0);

    try {
      Complex2D.dft(input, new double[2 * nX * nY - 2], nX, nY);
    } catch (IllegalArgumentException e) {
      return;
    }
    fail(" An IllegalArgumentException was expected for an invalid array length.");
  }

  /**
   * Unsupported dimensions and imaginary offsets should be rejected.
   */
  @Test
  public void testInvalidArguments() {
    checkInvalid(1, ny, DataLayout2D.INTERLEAVED, 1);
    checkInvalid(nx, 1, DataLayout2D.INTERLEAVED, 1);
    checkInvalid(nx, ny, DataLayout2D.INTERLEAVED, 2);
    checkInvalid(nx, ny, DataLayout2D.BLOCKED_X, nx + 1);
    checkInvalid(nx, ny, DataLayout2D.BLOCKED_XY, tot - 1);
  }

  private static void checkInvalid(int nX, int nY, DataLayout2D layout, int im) {
    try {
      new Complex2D(nX, nY, layout, im);
    } catch (IllegalArgumentException e) {
      return;
    }
    fail(" An IllegalArgumentException was expected for " + nX + " x " + nY + " " + layout + " im=" + im);
  }

  /**
   * Compare the forward and inverse FFT to a DFT using each combination of SIMD, packing and tile size.
   * Values outside the transform are checked to be unchanged.
   */
  private static void compareToDFT(int nX, int nY, DataLayout2D layout, int im) {
    Random random = new Random(1);
    double[] input = new double[2 * nX * nY];
    double[] scaled = new double[2 * nX * nY];
    for (int i = 0; i < input.length; i++) {
      input[i] = random.nextDouble() - 0.5;
      // The un-normalized inverse is nX * nY times the input.
      scaled[i] = input[i] * nX * nY;
    }
    double[] dft = new double[2 * nX * nY];
    Complex2D.dft(input, dft, nX, nY);

    // Tile sizes along X and Y, where 0 computes all FFTs at once.
    int[][] tiles = {{0, 0}, {1, 1}, {3, 3}, {8, 8}, {4, 0}, {0, 5}};
    for (int[] tile : tiles) {
      Complex2D complex2D = createTiled(nX, nY, layout, im, tile[0], tile[1]);
      for (boolean pack : new boolean[]{false, true}) {
        complex2D.setPackFFTs(pack);
        for (boolean useSIMD : new boolean[]{false, true}) {
          complex2D.setUseSIMD(useSIMD);
          for (int offset : new int[]{0, 7}) {
            String message = " " + nX + " x " + nY + " " + layout + " im=" + im + " tiles="
                + Arrays.toString(tile) + " pack=" + pack + " SIMD=" + useSIMD + " offset=" + offset;
            double[] actual = embed(input, nX, nY, layout, im, offset);
            complex2D.fft(actual, offset);
            assertArrayEquals(message + " forward", embed(dft, nX, nY, layout, im, offset), actual, 1.0e-11);

            // The inverse begins from the DFT, so it does not depend on the forward FFT.
            actual = embed(dft, nX, nY, layout, im, offset);
            complex2D.ifft(actual, offset);
            assertArrayEquals(message + " inverse", embed(scaled, nX, nY, layout, im, offset), actual, 1.0e-10);
          }
        }
      }
    }
  }

  /**
   * Create a Complex2D instance using the requested tile sizes. The original properties are restored.
   */
  private static Complex2D createTiled(int nX, int nY, DataLayout2D layout, int im, int tileX, int tileY) {
    String originalX = System.getProperty("fft.tileX");
    String originalY = System.getProperty("fft.tileY");
    try {
      System.setProperty("fft.tileX", Integer.toString(tileX));
      System.setProperty("fft.tileY", Integer.toString(tileY));
      return new Complex2D(nX, nY, layout, im);
    } finally {
      restoreProperty("fft.tileX", originalX);
      restoreProperty("fft.tileY", originalY);
    }
  }

  private static void restoreProperty(String key, String value) {
    if (value == null) {
      System.clearProperty(key);
    } else {
      System.setProperty(key, value);
    }
  }

  /**
   * Embed interleaved values into a larger array that uses the requested layout and offset. All other
   * locations are set to a sentinel value.
   */
  private static double[] embed(double[] values, int nX, int nY, DataLayout2D layout, int im, int offset) {
    int nextX = layout == DataLayout2D.INTERLEAVED ? 2 : 1;
    int nextY = layout == DataLayout2D.BLOCKED_XY ? nX : 2 * nX;
    double[] embedded = new double[offset + nY * nextY + im + 4];
    Arrays.fill(embedded, -99.0);
    for (int y = 0; y < nY; y++) {
      for (int x = 0; x < nX; x++) {
        int index = offset + x * nextX + y * nextY;
        embedded[index] = values[2 * (x + nX * y)];
        embedded[index + im] = values[2 * (x + nX * y) + 1];
      }
    }
    return embedded;
  }
}

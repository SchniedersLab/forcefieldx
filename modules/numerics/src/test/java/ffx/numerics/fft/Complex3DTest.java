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

import ffx.utilities.FFXTest;
import org.junit.Before;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** @author Michael J. Schnieders */
@RunWith(Parameterized.class)
public class Complex3DTest extends FFXTest {

  private final String info;
  private final int nx;
  private final int ny;
  private final int nz;
  private final int tot;
  private final double[] data;
  private final double[] expected;
  private final double[] recip;
  private final double tolerance = 1.0e-14;

  public Complex3DTest(String info, int nx, int ny, int nz) {
    this.info = info;
    this.nx = nx;
    this.ny = ny;
    this.nz = nz;
    tot = nx * ny * nz;
    data = new double[tot * 2];
    expected = new double[tot];
    recip = new double[tot];
  }

  @Parameters
  public static Collection<Object[]> data() {
    return Arrays.asList(
        new Object[][] {
          {"Test nx=32, ny=32, nz=32}", 32, 32, 32},
          {"Test nx=32, ny=45, nz=21}", 32, 45, 21},
          {"Test nx=7, ny=10, nz=12}", 7, 10, 12}
        });
  }

  @Before
  public void setUp() {
    Random random = new Random(1);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double r = random.nextDouble();
      data[index] = r;
      expected[i] = r;
      recip[i] = 1.0e0;
    }
  }

  /** Test of convolution method, of class Complex3D. */
  @Test
  public void testConvolution() {
    Complex3D complex3D = new Complex3D(nx, ny, nz);
    complex3D.setRecip(recip);
    complex3D.convolution(data);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double actual = data[index] / tot;
      double orig = expected[i];
      assertEquals(info, orig, actual, tolerance);
    }
  }

  /** Test of the fft and ifft methods, of class Complex3D. */
  @Test
  public void testFft() {
    Complex3D complex3D = new Complex3D(nx, ny, nz);
    complex3D.fft(data);
    complex3D.ifft(data);
    for (int i = 0; i < tot; i++) {
      int index = i * 2;
      double actual = data[index] / tot;
      double orig = expected[i];
      assertEquals(info, orig, actual, tolerance);
    }
  }

  /** Compare the FFT, inverse FFT and convolution to a DFT for each data layout. */
  @Test
  public void testMatchesDFT() {
    Random random = new Random(2);
    double[] input = new double[2 * tot];
    for (int i = 0; i < 2 * tot; i++) {
      input[i] = random.nextDouble() - 0.5;
    }
    double[] dft = new double[2 * tot];
    Complex3D.dft(input, dft, nx, ny, nz);

    // Use a reciprocal space array that varies with position to check its ordering.
    double[] multiplier = new double[tot];
    double[] scaled = new double[2 * tot];
    double[] product = new double[2 * tot];
    for (int i = 0; i < tot; i++) {
      multiplier[i] = random.nextDouble();
      // The un-normalized inverse is nx * ny * nz times the input.
      scaled[2 * i] = input[2 * i] * tot;
      scaled[2 * i + 1] = input[2 * i + 1] * tot;
      // Use the conjugate to compute the un-normalized inverse from a forward DFT.
      product[2 * i] = dft[2 * i] * multiplier[i];
      product[2 * i + 1] = -dft[2 * i + 1] * multiplier[i];
    }
    double[] convolution = new double[2 * tot];
    Complex3D.dft(product, convolution, nx, ny, nz);
    for (int i = 0; i < tot; i++) {
      convolution[2 * i + 1] *= -1.0;
    }

    for (DataLayout3D layout : DataLayout3D.values()) {
      Complex3D complex3D = new Complex3D(nx, ny, nz, layout);
      complex3D.setRecip(multiplier);
      for (boolean pack : new boolean[] {false, true}) {
        complex3D.setPackFFTs(pack);
        for (boolean useSIMD : new boolean[] {false, true}) {
          complex3D.setUseSIMD(useSIMD);
          String message = info + " " + layout + " pack=" + pack + " SIMD=" + useSIMD;

          double[] actual = toLayout(input, layout);
          complex3D.fft(actual);
          assertArrayEquals(message + " fft", toLayout(dft, layout), actual, 1.0e-10);

          // The inverse begins from the DFT, so it does not depend on the forward FFT.
          actual = toLayout(dft, layout);
          complex3D.ifft(actual);
          assertArrayEquals(message + " ifft", toLayout(scaled, layout), actual, 1.0e-8);

          actual = toLayout(input, layout);
          complex3D.convolution(actual);
          assertArrayEquals(message + " convolution", toLayout(convolution, layout), actual, 1.0e-8);
        }
      }
    }
  }

  /** Compare the 3D DFT to its definition, and check its arguments. */
  @Test
  public void testDFT() {
    int nX = 2;
    int nY = 3;
    int nZ = 4;
    int n = nX * nY * nZ;
    Random random = new Random(1);
    double[] input = random.doubles(2 * n).toArray();
    double[] original = input.clone();
    double[] expect = new double[2 * n];
    for (int k = 0; k < n; k++) {
      for (int i = 0; i < n; i++) {
        double angle = -2.0 * Math.PI
            * ((double) (k % nX) * (i % nX) / nX
            + (double) ((k / nX) % nY) * ((i / nX) % nY) / nY
            + (double) (k / (nX * nY)) * (i / (nX * nY)) / nZ);
        double cos = Math.cos(angle);
        double sin = Math.sin(angle);
        expect[2 * k] += input[2 * i] * cos - input[2 * i + 1] * sin;
        expect[2 * k + 1] += input[2 * i] * sin + input[2 * i + 1] * cos;
      }
    }
    double[] actual = new double[2 * n];
    Complex3D.dft(input, actual, nX, nY, nZ);
    assertArrayEquals(" 3D DFT", expect, actual, 1.0e-12);
    assertArrayEquals(" 3D DFT input", original, input, 0.0);

    try {
      Complex3D.dft(input, new double[2 * n - 2], nX, nY, nZ);
    } catch (IllegalArgumentException e) {
      return;
    }
    fail(" An IllegalArgumentException was expected for an invalid array length.");
  }

  private double[] toLayout(double[] values, DataLayout3D layout) {
    return toLayout(values, nx, ny, nz, layout);
  }

  /** Copy interleaved values into the requested layout. */
  static double[] toLayout(double[] values, int nx, int ny, int nz, DataLayout3D layout) {
    int tot = nx * ny * nz;
    int im = switch (layout) {
      case INTERLEAVED -> 1;
      case BLOCKED_X -> nx;
      case BLOCKED_XY -> nx * ny;
      case BLOCKED_XYZ -> tot;
    };
    double[] ret = new double[2 * tot];
    int index = 0;
    for (int z = 0; z < nz; z++) {
      for (int y = 0; y < ny; y++) {
        for (int x = 0; x < nx; x++) {
          int i = Complex3D.index3D(x, y, z, nx, ny, layout);
          ret[i] = values[index++];
          ret[i + im] = values[index++];
        }
      }
    }
    return ret;
  }
}

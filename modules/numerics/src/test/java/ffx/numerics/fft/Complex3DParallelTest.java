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
public class Complex3DParallelTest extends FFXTest {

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

  public Complex3DParallelTest(String info, int nx, int ny, int nz, int nCPUs) {
    this.info = info;
    this.nx = nx;
    this.ny = ny;
    this.nz = nz;
    tot = nx * ny * nz;
    data = new double[tot * 2];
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
          {"Test nx=7, ny=10, nz=12, nCPUs=3}", 7, 10, 12, 3}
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

  @After
  public void after() throws Exception {
    parallelTeam.shutdown();
  }

  /** Test of convolution method, of class Complex3D. */
  @Test
  public void testConvolution() {
    Complex3DParallel complex3D = new Complex3DParallel(nx, ny, nz, parallelTeam);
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
    Complex3DParallel complex3D = new Complex3DParallel(nx, ny, nz, parallelTeam);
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
      for (boolean local : new boolean[] {false, true}) {
        Complex3DParallel complex3D = create(layout, local);
        complex3D.setRecip(multiplier);
        for (boolean pack : new boolean[] {false, true}) {
          complex3D.setPackFFTs(pack);
          for (boolean useSIMD : new boolean[] {false, true}) {
            complex3D.setUseSIMD(useSIMD);
            String message = info + " " + layout + " localZTranspose=" + local
                + " pack=" + pack + " SIMD=" + useSIMD;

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
  }

  /** Create a transform with the requested Z-transpose method. The original property is restored. */
  private Complex3DParallel create(DataLayout3D layout, boolean localZTranspose) {
    String key = "fft.localZTranspose";
    String original = System.getProperty(key);
    try {
      System.setProperty(key, Boolean.toString(localZTranspose));
      return new Complex3DParallel(nx, ny, nz, parallelTeam, layout);
    } finally {
      if (original == null) {
        System.clearProperty(key);
      } else {
        System.setProperty(key, original);
      }
    }
  }

  private double[] toLayout(double[] values, DataLayout3D layout) {
    return Complex3DTest.toLayout(values, nx, ny, nz, layout);
  }
}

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
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

import java.util.Arrays;
import java.util.Collection;
import java.util.Random;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

/**
 * Compare the forward Complex1D FFT against the Complex FFT.
 *
 * @author Michael J. Schnieders
 */
@RunWith(Parameterized.class)
public class Complex1DTest extends FFXTest {

  private final String info;
  private final int n;

  public Complex1DTest(String info, int n) {
    this.info = info;
    this.n = n;
  }

  @Parameters
  public static Collection<Object[]> data() {
    return Arrays.asList(
        new Object[][]{
            {"Test n = 6", 6},
            {"Test n = 8", 8},
            {"Test n = 10", 10},
            {"Test n = 12", 12},
            {"Test n = 15", 15},
            {"Test n = 18", 18},
            {"Test n = 20", 20},
            {"Test n = 21", 21},
            {"Test n = 27", 27},
            {"Test n = 30", 30},
            {"Test n = 32", 32},
            {"Test n = 38", 38},
            {"Test n = 45", 45},
            {"Test n = 128", 128},
            {"Test n = 1331", 1331},
            {"Test n = 2431", 2431}
        });
  }

  @Test
  public void testForwardFFTMatchesComplex() {
    double tolerance = 1.0e-11;
    double[] expected = createRandomComplexData();
    double[] actual = expected.clone();

    Complex complex = new Complex(n);
    Complex1D complex1D = new Complex1D(n);
    complex.fft(expected, 0, 2);
    complex1D.fft(actual, 0, 2);

    for (int i = 0; i < 2 * n; i++) {
      assertEquals(info + " at position: " + i, expected[i], actual[i], tolerance);
    }
  }

  @Test
  public void testInverseFFTMatchesComplex() {
    double tolerance = 1.0e-11;
    double[] expected = createRandomComplexData();
    double[] actual = expected.clone();

    Complex complex = new Complex(n);
    Complex1D complex1D = new Complex1D(n);
    complex.ifft(expected, 0, 2);
    complex1D.ifft(actual, 0, 2);

    for (int i = 0; i < 2 * n; i++) {
      assertEquals(info + " inverse at position: " + i, expected[i], actual[i], tolerance);
    }
  }

  @Test
  public void testForwardInverseRoundTrip() {
    double tolerance = 1.0e-11;
    double[] original = createRandomComplexData();
    double[] actual = original.clone();

    Complex1D complex1D = new Complex1D(n);
    complex1D.fft(actual, 0, 2);
    complex1D.ifft(actual, 0, 2);

    for (int i = 0; i < 2 * n; i++) {
      assertEquals(info + " round-trip at position: " + i, original[i], actual[i] / n, tolerance);
    }
  }

  @Test
  public void testBlockedForwardFFTMatchesComplex() {
    if (!Complex.preferredDimension(n)) {
      return;
    }
    double tolerance = 1.0e-11;
    double[] expected = createRandomBlockedComplexData();
    double[] actual = expected.clone();

    Complex complex = new Complex(n, DataLayout1D.BLOCKED, n);
    Complex1D complex1D = new Complex1D(n, DataLayout1D.BLOCKED, n);
    complex.fft(expected, 0, 1);
    complex1D.fft(actual, 0, 1);

    for (int i = 0; i < 2 * n; i++) {
      assertEquals(info + " blocked at position: " + i, expected[i], actual[i], tolerance);
    }
  }

  @Test
  public void testBlockedInverseFFTMatchesComplex() {
    if (!Complex.preferredDimension(n)) {
      return;
    }
    double tolerance = 1.0e-11;
    double[] expected = createRandomBlockedComplexData();
    double[] actual = expected.clone();

    Complex complex = new Complex(n, DataLayout1D.BLOCKED, n);
    Complex1D complex1D = new Complex1D(n, DataLayout1D.BLOCKED, n);
    complex.ifft(expected, 0, 1);
    complex1D.ifft(actual, 0, 1);

    for (int i = 0; i < 2 * n; i++) {
      assertEquals(info + " blocked inverse at position: " + i, expected[i], actual[i], tolerance);
    }
  }

  @Test
  public void testBlockedForwardInverseRoundTrip() {
    if (!Complex.preferredDimension(n)) {
      return;
    }
    double tolerance = 1.0e-11;
    double[] original = createRandomBlockedComplexData();
    double[] actual = original.clone();

    Complex1D complex1D = new Complex1D(n, DataLayout1D.BLOCKED, n);
    complex1D.fft(actual, 0, 1);
    complex1D.ifft(actual, 0, 1);

    for (int i = 0; i < 2 * n; i++) {
      assertEquals(info + " blocked round-trip at position: " + i, original[i], actual[i] / n, tolerance);
    }
  }

  @Test
  public void testInterleavedMatchesDFT() {
    compareToDFT(DataLayout1D.INTERLEAVED, 1, 0, 2);
    // Non-zero offset.
    compareToDFT(DataLayout1D.INTERLEAVED, 1, 6, 2);
  }

  @Test
  public void testBlockedMatchesDFT() {
    if (!Complex.preferredDimension(n)) {
      return;
    }
    compareToDFT(DataLayout1D.BLOCKED, n, 0, 1);
    // Non-zero offset.
    compareToDFT(DataLayout1D.BLOCKED, n, 5, 1);
    // Imaginary offset larger than n.
    compareToDFT(DataLayout1D.BLOCKED, n + 3, 0, 1);
    compareToDFT(DataLayout1D.BLOCKED, 2 * n, 5, 1);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testInvalidLength() {
    new Complex1D(1);
  }

  /**
   * Compare the forward and inverse FFT to a DFT (with and without SIMD), and check that
   * values outside the transform are not modified.
   */
  private void compareToDFT(DataLayout1D layout, int im, int offset, int stride) {
    double tolerance = 1.0e-10;
    double[] input = createRandomComplexData();
    double[] dft = new double[2 * n];
    Complex.dft(input, dft);

    for (boolean useSIMD : new boolean[]{false, true}) {
      String message = info + " " + layout + " im=" + im + " offset=" + offset + " SIMD=" + useSIMD;
      Complex1D complex1D = new Complex1D(n, layout, im);
      complex1D.setUseSIMD(useSIMD);
      int length = offset + stride * n + im + 4;

      double[] actual = embed(input, length, im, offset, stride);
      complex1D.fft(actual, offset, stride);
      assertArrayEquals(message + " forward", embed(dft, length, im, offset, stride), actual, tolerance);

      // The inverse of the DFT is n times the input.
      actual = embed(dft, length, im, offset, stride);
      complex1D.ifft(actual, offset, stride);
      double[] scaled = input.clone();
      for (int i = 0; i < 2 * n; i++) {
        scaled[i] *= n;
      }
      assertArrayEquals(message + " inverse", embed(scaled, length, im, offset, stride), actual, n * tolerance);
    }
  }

  /**
   * Embed interleaved complex data into a larger array that is otherwise filled with a sentinel value.
   */
  private double[] embed(double[] complexData, int length, int im, int offset, int stride) {
    double[] data = new double[length];
    Arrays.fill(data, -99.0);
    for (int i = 0; i < n; i++) {
      data[offset + stride * i] = complexData[2 * i];
      data[offset + stride * i + im] = complexData[2 * i + 1];
    }
    return data;
  }

  private double[] createRandomComplexData() {
    double[] data = new double[2 * n];
    Random random = new Random(1);
    for (int i = 0; i < n; i++) {
      int index = 2 * i;
      data[index] = random.nextDouble();
      data[index + 1] = random.nextDouble();
    }
    return data;
  }

  private double[] createRandomBlockedComplexData() {
    double[] data = new double[2 * n];
    Random random = new Random(1);
    for (int i = 0; i < n; i++) {
      data[i] = random.nextDouble();
      data[i + n] = random.nextDouble();
    }
    return data;
  }
}

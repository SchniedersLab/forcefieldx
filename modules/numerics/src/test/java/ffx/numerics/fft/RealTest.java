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
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** @author Michael J. Schnieders */
@RunWith(Parameterized.class)
public class RealTest extends FFXTest {

  private final int n;
  private final String info;
  private final double[] data;
  private final double[] complexData;
  private final double[] expected;

  public RealTest(String info, int n) {
    this.info = info;
    this.n = n;
    assert (n % 2 == 0);
    int paddedN = n + 2;
    data = new double[paddedN];
    complexData = new double[n * 2];
    expected = new double[n];
    Random r = new Random(1);
    for (int i = 0; i < n; i++) {
      double d = r.nextDouble();
      data[i] = d;
      complexData[i * 2] = d;
      expected[i] = d;
    }
  }

  @Parameters
  public static Collection<Object[]> data() {
    return Arrays.asList(
        new Object[][] {
            {"Test n = 4", 4},
            {"Test n = 6", 6},
            {"Test n = 20", 20},
            {"Test n = 22", 22},
            {"Test n = 120", 120},
            {"Test n = 128", 128},
            {"Test n = 1024", 1024}
        });
  }

  /** Test of fft method, of class Complex. */
  @Test
  public void testFft() {
    double tolerance = 1.0e-13;

    int offset = 0;
    int stride = 2;
    Real real = new Real(n);
    Complex complex = new Complex(n);
    real.fft(data, offset);
    complex.fft(complexData, offset, stride);
    for (int i = 0; i < n; i++) {
      double expect = complexData[i];
      double actual = data[i];
      assertEquals(info + " @ " + i, expect, actual, tolerance);
    }
    real.inverse(data, offset);
    for (int i = 0; i < n; i++) {
      double orig = expected[i];
      double actual = data[i];
      assertEquals(info, orig, actual, tolerance);
    }
  }

  /** Compare the forward and inverse transforms to a DFT. */
  @Test
  public void testMatchesDFT() {
    compareToDFT(0);
    // Non-zero offset.
    compareToDFT(7);
  }

  /** The recurrence-free twiddle factors should maintain accuracy for large n. */
  @Test
  public void testLargeRoundTrip() {
    int size = 65536;
    double[] actual = new double[size + 2];
    Random random = new Random(1);
    for (int i = 0; i < size; i++) {
      actual[i] = random.nextDouble();
    }
    double[] orig = Arrays.copyOf(actual, size);
    Real real = new Real(size);
    real.fft(actual, 0);
    real.inverse(actual, 0);
    assertArrayEquals(" Round trip n = " + size, orig, Arrays.copyOf(actual, size), 1.0e-14);
  }

  /** Odd lengths and lengths less than 4 are not supported. */
  @Test
  public void testInvalidLengths() {
    for (int length : new int[] {-2, 0, 1, 2, 3, 5, 21}) {
      try {
        new Real(length);
      } catch (IllegalArgumentException e) {
        continue;
      }
      fail(" An IllegalArgumentException was expected for n = " + length);
    }
  }

  /**
   * Compare the forward and inverse transforms to a DFT, including the Nyquist term, and check that
   * values outside the transform are not modified.
   *
   * @param offset Offset to the beginning of the data.
   */
  private void compareToDFT(int offset) {
    double tolerance = 1.0e-11;
    String message = info + " offset=" + offset;
    double[] dft = new double[2 * n];
    Complex.dft(complexData, dft);
    // Only the first n/2 + 1 complex values are stored.
    double[] frequency = Arrays.copyOf(dft, n + 2);

    Real real = new Real(n);
    double[] actual = embed(data, offset);
    real.fft(actual, offset);
    assertArrayEquals(message + " fft", embed(frequency, offset), actual, tolerance);

    // The inverse transforms begin from the DFT, so they do not depend on the forward FFT.
    actual = embed(frequency, offset);
    real.ifft(actual, offset);
    checkInverse(message + " ifft", actual, offset, n, n * tolerance);

    actual = embed(frequency, offset);
    real.inverse(actual, offset);
    checkInverse(message + " inverse", actual, offset, 1.0, tolerance);
  }

  /** Check n real values, ignoring the 2 padding values, and that surrounding values are unchanged. */
  private void checkInverse(String message, double[] actual, int offset, double scale, double tolerance) {
    double[] expect = embed(new double[n + 2], offset);
    for (int i = 0; i < n; i++) {
      expect[offset + i] = scale * expected[i];
    }
    expect[offset + n] = actual[offset + n];
    expect[offset + n + 1] = actual[offset + n + 1];
    assertArrayEquals(message, expect, actual, tolerance);
  }

  /** Embed n + 2 values into a larger array that is otherwise filled with a sentinel value. */
  private double[] embed(double[] values, int offset) {
    double[] embedded = new double[offset + n + 2 + 4];
    Arrays.fill(embedded, -99.0);
    System.arraycopy(values, 0, embedded, offset, n + 2);
    return embedded;
  }
}

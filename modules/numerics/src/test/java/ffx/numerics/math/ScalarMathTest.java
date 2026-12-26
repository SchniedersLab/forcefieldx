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
package ffx.numerics.math;

import static ffx.numerics.math.ScalarMath.b2u;
import static ffx.numerics.math.ScalarMath.binomial;
import static ffx.numerics.math.ScalarMath.doubleFactorial;
import static ffx.numerics.math.ScalarMath.factorial;
import static ffx.numerics.math.ScalarMath.fermiFunction;
import static ffx.numerics.math.ScalarMath.mirrorDegrees;
import static ffx.numerics.math.ScalarMath.mirrorRadians;
import static ffx.numerics.math.ScalarMath.mod;
import static ffx.numerics.math.ScalarMath.modToRange;
import static ffx.numerics.math.ScalarMath.quadForm;
import static ffx.numerics.math.ScalarMath.u2b;
import static java.lang.Math.PI;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.math.BigInteger;
import java.util.Random;
import org.junit.Test;

/**
 * Tests for {@link ScalarMath}. The integer functions are checked against exact BigInteger results,
 * and the periodic functions against the ranges that they promise, including values that are just
 * inside the period boundary, where rounding is easy to get wrong.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ScalarMathTest extends FFXTest {

  private static final double EIGHT_PI_SQUARED = 8.0 * PI * PI;
  private static final BigInteger LONG_MAX = BigInteger.valueOf(Long.MAX_VALUE);

  @Test
  public void testBFactorAndMeanSquaredDisplacement() {
    assertEquals(78.95683520871486, u2b(1.0), 1.0e-13);
    assertEquals(EIGHT_PI_SQUARED, u2b(1.0), 1.0e-13);
    assertEquals(0.0, u2b(0.0), 0.0);
    // A B-factor of 20 is a mean squared displacement of 0.2533 A^2.
    assertEquals(0.25330295910584444, b2u(20.0), 1.0e-15);
    assertEquals(1.0, b2u(EIGHT_PI_SQUARED), 1.0e-15);
    assertEquals(-0.5, b2u(u2b(-0.5)), 1.0e-15);
    Random random = new Random(1);
    for (int i = 0; i < 100; i++) {
      double u = 0.5 * random.nextDouble();
      assertEquals(u, b2u(u2b(u)), 1.0e-15);
    }
  }

  @Test
  public void testFactorial() {
    BigInteger exact = BigInteger.ONE;
    for (int n = 0; n <= 20; n++) {
      if (n > 1) {
        exact = exact.multiply(BigInteger.valueOf(n));
      }
      assertEquals("factorial(" + n + ")", exact.longValueExact(), factorial(n));
    }
    assertEquals(2432902008176640000L, factorial(20));
    // 21! does not fit in a long.
    assertThrows(RuntimeException.class, () -> factorial(21));
    assertThrows(RuntimeException.class, () -> factorial(-1));
  }

  @Test
  public void testDoubleFactorial() {
    long[][] known = {{-1, 1}, {0, 1}, {1, 1}, {2, 2}, {3, 3}, {4, 8}, {5, 15}, {6, 48}, {7, 105}, {8, 384}, {9, 945},
        {11, 10395}, {19, 654729075}, {20, 3715891200L}};
    for (long[] entry : known) {
      assertEquals("doubleFactorial(" + entry[0] + ")", entry[1], doubleFactorial(entry[0]));
    }
    // Against the exact product, for all n that fit in a long: 33!! is the last.
    for (int n = -1; n <= 70; n++) {
      BigInteger exact = BigInteger.ONE;
      for (int i = n; i > 1; i -= 2) {
        exact = exact.multiply(BigInteger.valueOf(i));
      }
      final int value = n;
      if (exact.compareTo(LONG_MAX) <= 0) {
        assertEquals("doubleFactorial(" + n + ")", exact.longValueExact(), doubleFactorial(n));
      } else {
        assertThrows("doubleFactorial(" + n + ") overflows", ArithmeticException.class, () -> doubleFactorial(value));
      }
    }
    assertEquals(6332659870762850625L, doubleFactorial(33));
    assertThrows(ArithmeticException.class, () -> doubleFactorial(34));
    assertThrows(ArithmeticException.class, () -> doubleFactorial(35));
    // A huge argument overflows at once rather than recursing deeply.
    assertThrows(ArithmeticException.class, () -> doubleFactorial(1_000_000_000L));
    assertThrows(RuntimeException.class, () -> doubleFactorial(-2));
    // (2n - 1)!! = (2n)! / (2^n n!), as used for the multipole tensors.
    for (int n = 0; n <= 10; n++) {
      assertEquals(factorial(2L * n) / ((1L << n) * factorial(n)), doubleFactorial(2L * n - 1));
    }
  }

  /** Every binomial coefficient up to n = 70 against Pascal's triangle, and an exception when too large. */
  @Test
  public void testBinomial() {
    int nMax = 70;
    BigInteger[][] pascal = new BigInteger[nMax + 1][nMax + 1];
    for (int n = 0; n <= nMax; n++) {
      for (int k = 0; k <= n; k++) {
        pascal[n][k] = (k == 0 || k == n) ? BigInteger.ONE : pascal[n - 1][k - 1].add(pascal[n - 1][k]);
      }
    }
    int fits = 0;
    for (int n = 0; n <= nMax; n++) {
      for (int k = 0; k <= n; k++) {
        final int nn = n;
        final int kk = k;
        if (pascal[n][k].compareTo(LONG_MAX) <= 0) {
          assertEquals("binomial(" + n + ", " + k + ")", pascal[n][k].longValueExact(), binomial(n, k));
          fits++;
        } else {
          assertThrows("binomial(" + n + ", " + k + ") overflows", ArithmeticException.class, () -> binomial(nn, kk));
        }
      }
    }
    assertTrue(fits > 2000);
    // The factorials of these arguments do not fit in a long.
    assertEquals(1771L, binomial(23, 3));
    assertEquals(5200300L, binomial(25, 12));
    assertEquals(137846528820L, binomial(40, 20));
    assertEquals(465428353255261088L, binomial(62, 31));
    // The largest central coefficient that fits is binomial(66, 33).
    assertEquals(7219428434016265740L, binomial(66, 33));
    assertThrows(ArithmeticException.class, () -> binomial(67, 33));
    // The terms used for the multipole tensors and the SCF predictor.
    assertEquals(56L, binomial(8, 3));
    assertEquals(10L, binomial(5, 2));
    assertEquals(20L, binomial(6, 3));
    assertEquals(1L, binomial(0, 0));
    assertEquals(1L, binomial(7, 0));
    assertEquals(1L, binomial(7, 7));
    assertEquals(7L, binomial(7, 1));
    assertEquals(7L, binomial(7, 6));
  }

  /** Binomial uses the symmetry C(n, k) = C(n, n - k), so a huge n with k near n takes one step, not n steps. */
  @Test(timeout = 10000)
  public void testBinomialUsesSymmetryForLargeArguments() {
    assertEquals(Long.MAX_VALUE, binomial(Long.MAX_VALUE, 1));
    assertEquals(Long.MAX_VALUE, binomial(Long.MAX_VALUE, Long.MAX_VALUE - 1));
    assertEquals(1L, binomial(Long.MAX_VALUE, Long.MAX_VALUE));
    assertEquals(1L, binomial(Long.MAX_VALUE, 0));
    assertEquals(1_000_000_000_000L, binomial(1_000_000_000_000L, 1_000_000_000_000L - 1));
    // C(n, 2) = (n / 2) (n - 1) = 2e9 * 3999999999 = 7999999998000000000 for n = 4e9, which fits.
    assertEquals(7_999_999_998_000_000_000L, binomial(4_000_000_000L, 2));
    assertEquals(7_999_999_998_000_000_000L, binomial(4_000_000_000L, 4_000_000_000L - 2));
    assertThrows(ArithmeticException.class, () -> binomial(Long.MAX_VALUE, 2));
  }

  @Test
  public void testBinomialInvalidArguments() {
    assertThrows(IllegalArgumentException.class, () -> binomial(-1, 0));
    assertThrows(IllegalArgumentException.class, () -> binomial(5, -1));
    assertThrows(IllegalArgumentException.class, () -> binomial(5, 6));
    assertThrows(IllegalArgumentException.class, () -> binomial(0, 1));
  }

  @Test
  public void testFermiFunction() {
    assertEquals(0.5, fermiFunction(0.0), 0.0);
    // 1 / (1 + 3) and 1 / (1 + 1/3).
    assertEquals(0.25, fermiFunction(Math.log(3.0)), 1.0e-16);
    assertEquals(0.75, fermiFunction(-Math.log(3.0)), 3.0e-16);
    // fermi(x) + fermi(-x) = 1.
    for (double x = -30.0; x <= 30.0; x += 0.37) {
      assertEquals("x = " + x, 1.0, fermiFunction(x) + fermiFunction(-x), 3.0e-16);
    }
    // It decreases from 1 to 0.
    double previous = 1.0;
    for (double x = -40.0; x <= 40.0; x += 0.5) {
      double value = fermiFunction(x);
      assertTrue(value >= 0.0 && value <= 1.0);
      assertTrue(value <= previous);
      previous = value;
    }
    // exp(x) overflows beyond 709.78, giving 0, and underflows for large negative x, giving 1.
    assertEquals(0.0, fermiFunction(800.0), 0.0);
    assertEquals(0.0, fermiFunction(Double.POSITIVE_INFINITY), 0.0);
    assertEquals(1.0, fermiFunction(-800.0), 0.0);
    assertEquals(1.0, fermiFunction(Double.NEGATIVE_INFINITY), 0.0);
    assertEquals(Math.exp(-700.0), fermiFunction(700.0), 1.0e-15 * Math.exp(-700.0));
    assertTrue(Double.isNaN(fermiFunction(Double.NaN)));
  }

  @Test
  public void testModOfDoubles() {
    assertEquals(2.0, mod(5.0, 3.0), 0.0);
    assertEquals(2.0, mod(-1.0, 3.0), 0.0);
    assertEquals(0.0, mod(0.0, 3.0), 0.0);
    assertEquals(0.0, mod(3.0, 3.0), 0.0);
    assertEquals(0.0, mod(-3.0, 3.0), 0.0);
    assertEquals(1.0, mod(-5.0, 3.0), 0.0);
    assertEquals(0.25, mod(1.25, 1.0), 0.0);
    assertEquals(0.75, mod(-0.25, 1.0), 0.0);
    assertEquals(0.75, mod(-3.25, 1.0), 0.0);
    assertEquals(0.25, mod(1.0e6 + 0.25, 1.0), 0.0);
    assertEquals(PI - 0.5, mod(-0.5, PI), 1.0e-15);
    assertEquals(0.5, mod(PI + 0.5, PI), 1.0e-15);
    assertTrue(Double.isNaN(mod(Double.NaN, 1.0)));
    assertTrue(Double.isNaN(mod(1.0, 0.0)));
  }

  /** A tiny negative value plus the period rounds up to the period, which is not in the range. */
  @Test
  public void testModOfTinyNegativeValuesIsBelowThePeriod() {
    for (double a : new double[] {-1.0e-20, -1.0e-17, -5.0e-17, -1.0e-16, -1.1e-16, -2.2e-16, -1.0e-15}) {
      double result = mod(a, 1.0);
      assertTrue("mod(" + a + ", 1) = " + result, result >= 0.0 && result < 1.0);
    }
    // Below the half ulp of the period the nearest point is the start of the period.
    assertEquals(0.0, mod(-1.0e-17, 1.0), 0.0);
    assertEquals(0.0, mod(-1.0e-20, 1.0), 0.0);
    // Larger values are just below the period.
    assertEquals(1.0 - 1.0e-15, mod(-1.0e-15, 1.0), 1.0e-16);
    double result = mod(-2.0e-16, PI);
    assertTrue("mod(-2e-16, PI) = " + result, result >= 0.0 && result < PI);
    // Fractional coordinates are wrapped like this.
    assertEquals(0.0, mod(-1.0e-17, 1.0), 0.0);
    assertEquals(0.0, mod(-1.0 - 1.0e-17, 1.0), 0.0);
    assertEquals(0.0, mod(-2.0 - 1.0e-17, 1.0), 0.0);
  }

  @Test
  public void testModOfDoublesIsAlwaysInTheRange() {
    Random random = new Random(1);
    for (int i = 0; i < 200000; i++) {
      double b = 0.5 + 100.0 * random.nextDouble();
      // Values near a multiple of the period, from each side.
      double a = (random.nextInt(7) - 3) * b + (random.nextBoolean() ? 1 : -1) * Math.pow(10.0, -10.0 - 8.0 * random.nextDouble()) * b;
      double result = mod(a, b);
      assertTrue("mod(" + a + ", " + b + ") = " + result, result >= 0.0 && result < b);
    }
    for (int i = 0; i < 100000; i++) {
      double b = 0.1 + 50.0 * random.nextDouble();
      double a = 1000.0 * random.nextGaussian();
      double result = mod(a, b);
      assertTrue(result >= 0.0 && result < b);
      // It differs from a by a whole number of periods.
      double periods = (a - result) / b;
      assertEquals(Math.rint(periods), periods, 1.0e-9);
    }
  }

  @Test
  public void testModOfIntegers() {
    assertEquals(2, mod(5, 3));
    assertEquals(0, mod(6, 3));
    assertEquals(2, mod(-1, 3));
    assertEquals(0, mod(-3, 3));
    assertEquals(2, mod(-7, 3));
    assertEquals(1, mod(-8, 3));
    assertEquals(0, mod(0, 7));
    assertEquals(4, mod(4, 7));
    assertEquals(6, mod(-1, 7));
    assertEquals(1, mod(Integer.MIN_VALUE, 3));
    assertEquals(Integer.MAX_VALUE % 10, mod(Integer.MAX_VALUE, 10));
    assertThrows(ArithmeticException.class, () -> mod(1, 0));
    Random random = new Random(2);
    for (int i = 0; i < 10000; i++) {
      int b = 1 + random.nextInt(100);
      int a = random.nextInt();
      int result = mod(a, b);
      assertTrue(result >= 0 && result < b);
      assertEquals(0L, ((long) a - result) % b);
    }
  }

  @Test
  public void testModToRange() {
    assertEquals(-170.0, modToRange(190.0, -180.0, 180.0), 1.0e-12);
    assertEquals(170.0, modToRange(-190.0, -180.0, 180.0), 1.0e-12);
    assertEquals(10.0, modToRange(370.0, -180.0, 180.0), 1.0e-12);
    assertEquals(0.0, modToRange(0.0, -180.0, 180.0), 0.0);
    // The lower bound is in the range, and the upper bound is the same point.
    assertEquals(-180.0, modToRange(-180.0, -180.0, 180.0), 0.0);
    assertEquals(-180.0, modToRange(180.0, -180.0, 180.0), 0.0);
    assertEquals(-PI, modToRange(PI, -PI, PI), 0.0);
    assertEquals(0.5, modToRange(0.5, -PI, PI), 0.0);
    assertEquals(0.5 - 2.0 * PI + 2.0 * PI, modToRange(0.5 + 2.0 * PI, -PI, PI), 1.0e-14);
    // A range that starts at zero.
    assertEquals(1.0, modToRange(1.0 + 2.0 * PI, 0.0, 2.0 * PI), 1.0e-14);
    assertEquals(2.0 * PI - 1.0, modToRange(-1.0, 0.0, 2.0 * PI), 1.0e-14);
    // A range that is not centered or a whole number.
    assertEquals(4.0, modToRange(13.0, 2.0, 5.0), 1.0e-13);
    assertEquals(2.5, modToRange(-0.5, 2.0, 5.0), 1.0e-13);
  }

  /** Values just below the upper bound, or just below the lower bound, must not come back as the upper bound. */
  @Test
  public void testModToRangeIsAlwaysInTheRange() {
    Random random = new Random(1);
    for (int i = 0; i < 200000; i++) {
      double lb;
      double ub;
      switch (random.nextInt(3)) {
        case 0 -> {
          lb = -PI;
          ub = PI;
        }
        case 1 -> {
          lb = 0.0;
          ub = 2.0 * PI;
        }
        default -> {
          lb = -180.0 + 50.0 * random.nextDouble();
          ub = lb + 360.0;
        }
      }
      double range = ub - lb;
      double value = lb + (random.nextInt(5) - 2) * range
          + (random.nextBoolean() ? 1 : -1) * Math.pow(10.0, -9.0 - 8.0 * random.nextDouble()) * range;
      double result = modToRange(value, lb, ub);
      assertTrue("modToRange(" + value + ", " + lb + ", " + ub + ") = " + result, result >= lb && result < ub);
      // Applying it again changes nothing.
      assertEquals(result, modToRange(result, lb, ub), 0.0);
    }
    // The exact cases that rounded up to the upper bound.
    for (double value : new double[] {-PI - 1.0e-17, -PI - 1.0e-16, PI - 1.0e-16, 3.0 * PI - 1.0e-15, -3.0 * PI - 1.0e-15}) {
      double result = modToRange(value, -PI, PI);
      assertTrue("modToRange(" + value + ") = " + result, result >= -PI && result < PI);
    }
  }

  /**
   * With a positive lower bound, value - lb is a tiny negative number just below lb, mod returns a number just below the
   * range, and adding lb back can round up to ub exactly: nextDown(1) in [1, 3) gives 2 - 2^-52 + 1, which is halfway
   * between 3 - 2^-51 and 3, and rounds to the even neighbor, 3.
   */
  @Test
  public void testModToRangeWithPositiveLowerBound() {
    assertEquals(1.0, modToRange(Math.nextDown(1.0), 1.0, 3.0), 0.0);
    assertEquals(1.0, modToRange(Math.nextDown(1.0), 1.0, 2.0), 0.0);
    assertEquals(2.0, modToRange(Math.nextDown(2.0), 2.0, 4.0), 0.0);
    assertEquals(1.0, modToRange(Math.nextDown(1.0), 1.0, 5.0), 0.0);
    assertEquals(1.0, modToRange(Math.nextDown(1.0), 1.0, 1.5), 0.0);
    double[] lowerBounds = {1.0, 2.0, 0.5, 1.5, 3.0, 10.0, 0.1, 100.0};
    double[] ranges = {2.0, 1.0, 4.0, 0.5, 360.0, 2.0 * PI, 3.0};
    int nearTheBoundary = 0;
    for (double lb : lowerBounds) {
      for (double range : ranges) {
        double ub = lb + range;
        for (int k = -2; k <= 2; k++) {
          double value = lb + k * range;
          for (int j = 0; j < 4; j++) {
            value = Math.nextDown(value);
            double result = modToRange(value, lb, ub);
            assertTrue("modToRange(" + value + ", " + lb + ", " + ub + ") = " + result, result >= lb && result < ub);
            nearTheBoundary++;
          }
          // And just above the boundary.
          value = lb + k * range;
          for (int j = 0; j < 4; j++) {
            value = Math.nextUp(value);
            double result = modToRange(value, lb, ub);
            assertTrue("modToRange(" + value + ", " + lb + ", " + ub + ") = " + result, result >= lb && result < ub);
          }
        }
      }
    }
    assertEquals(8 * 7 * 5 * 4, nearTheBoundary);
  }

  @Test
  public void testMirrorDegreesInTheRangeIsUnchanged() {
    for (double angle : new double[] {0.0, 1.0, 45.5, 90.0, 179.999, 180.0}) {
      assertEquals(angle, mirrorDegrees(angle), 0.0);
    }
    // Reflected once, from -180 to 0 and from 180 to 360.
    assertEquals(10.0, mirrorDegrees(-10.0), 0.0);
    assertEquals(180.0, mirrorDegrees(-180.0), 0.0);
    assertEquals(179.5, mirrorDegrees(180.5), 0.0);
    assertEquals(170.0, mirrorDegrees(190.0), 0.0);
    assertEquals(0.0, mirrorDegrees(360.0), 0.0);
    assertEquals(0.5, mirrorDegrees(-0.5), 0.0);
    // Unchanged from the two reflections in the range -180 to 360 (the bits of the original code).
    Random random = new Random(3);
    for (int i = 0; i < 100000; i++) {
      double angle = -180.0 + 540.0 * random.nextDouble();
      double expected = angle;
      if (angle > 180.0) {
        expected = 180.0 - (angle - 180.0);
      } else if (angle < 0.0) {
        expected = 0.0 - angle;
      }
      assertEquals(expected, mirrorDegrees(angle), 0.0);
    }
  }

  @Test
  public void testMirrorDegreesOutsideTheRange() {
    assertEquals(40.0, mirrorDegrees(400.0), 1.0e-12);
    assertEquals(5.0, mirrorDegrees(725.0), 1.0e-12);
    assertEquals(90.0, mirrorDegrees(-270.0), 1.0e-12);
    assertEquals(40.0, mirrorDegrees(-400.0), 1.0e-12);
    assertEquals(0.0, mirrorDegrees(720.0), 1.0e-12);
    assertEquals(170.0, mirrorDegrees(550.0), 1.0e-12);
    assertEquals(180.0, mirrorDegrees(-540.0), 1.0e-12);
    // It is a triangle wave of period 360 that is symmetric about 0.
    Random random = new Random(4);
    for (int i = 0; i < 20000; i++) {
      double angle = 2000.0 * random.nextGaussian();
      double mirrored = mirrorDegrees(angle);
      assertTrue("mirrorDegrees(" + angle + ") = " + mirrored, mirrored >= 0.0 && mirrored <= 180.0);
      assertEquals(mirrored, mirrorDegrees(angle + 360.0), 1.0e-9);
      assertEquals(mirrored, mirrorDegrees(-angle), 1.0e-9);
      // The angle is the mirrored angle or its reflection, plus whole periods.
      double periods = (angle - mirrored) / 360.0;
      double otherPeriods = (angle + mirrored) / 360.0;
      assertTrue(Math.abs(periods - Math.rint(periods)) < 1.0e-9 || Math.abs(otherPeriods - Math.rint(otherPeriods)) < 1.0e-9);
    }
  }

  @Test
  public void testMirrorRadians() {
    // An angle in the range is returned exactly (it was not converted through degrees).
    for (double angle : new double[] {0.0, 0.5, 1.0, 1.234567890123, PI / 2.0, 3.0, PI}) {
      assertEquals(angle, mirrorRadians(angle), 0.0);
    }
    Random random = new Random(5);
    for (int i = 0; i < 10000; i++) {
      double angle = PI * random.nextDouble();
      assertEquals(angle, mirrorRadians(angle), 0.0);
    }
    assertEquals(0.25, mirrorRadians(-0.25), 0.0);
    assertEquals(PI - 0.1, mirrorRadians(PI + 0.1), 1.0e-15);
    assertEquals(0.3, mirrorRadians(2.0 * PI + 0.3), 1.0e-14);
    assertEquals(PI - 0.2, mirrorRadians(-PI - 0.2), 1.0e-14);
    assertEquals(0.3, mirrorRadians(-2.0 * PI - 0.3), 1.0e-14);
    assertEquals(PI - 0.4, mirrorRadians(PI + 4.0 * PI + 0.4), 1.0e-13);
    // It agrees with the version in degrees.
    for (int i = 0; i < 20000; i++) {
      double angle = 100.0 * random.nextGaussian();
      double radians = mirrorRadians(angle);
      assertTrue(radians >= 0.0 && radians <= PI);
      assertEquals(Math.toRadians(mirrorDegrees(Math.toDegrees(angle))), radians, 1.0e-12);
    }
  }

  /** Hand-worked: v = (1, 2, 3) and M = [[1, 2, 3], [2, 4, 5], [3, 5, 6]] give 71 + 86 = 157. */
  @Test
  public void testQuadForm() {
    double[] v = {1.0, 2.0, 3.0};
    double[][] m = {{1.0, 2.0, 3.0}, {2.0, 4.0, 5.0}, {3.0, 5.0, 6.0}};
    assertEquals(157.0, quadForm(v, m), 0.0);
    // The identity gives the squared length, and a diagonal matrix a weighted sum of squares.
    double[][] identity = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    assertEquals(14.0, quadForm(v, identity), 0.0);
    double[][] diagonal = {{2.0, 0.0, 0.0}, {0.0, 3.0, 0.0}, {0.0, 0.0, 5.0}};
    assertEquals(2.0 + 12.0 + 45.0, quadForm(v, diagonal), 0.0);
    // Each off-diagonal pair counts twice: v0 v1 for the (0, 1) and (1, 0) terms.
    double[][] offDiagonal = {{0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    assertEquals(2.0 * 1.0 * 2.0, quadForm(v, offDiagonal), 0.0);
    double[][] zero = new double[3][3];
    assertEquals(0.0, quadForm(v, zero), 0.0);
    assertEquals(0.0, quadForm(new double[3], m), 0.0);
    assertEquals(4.0 * 157.0, quadForm(new double[] {2.0, 4.0, 6.0}, m), 0.0);
    // Only the upper triangle is used, which is why the matrix must be symmetric.
    double[][] junkBelow = {{1.0, 2.0, 3.0}, {-9.0, 4.0, 5.0}, {7.0, -8.0, 6.0}};
    assertEquals(157.0, quadForm(v, junkBelow), 0.0);
  }

  @Test
  public void testQuadFormOfRandomSymmetricMatrices() {
    Random random = new Random(6);
    for (int i = 0; i < 1000; i++) {
      double[] v = {random.nextGaussian(), random.nextGaussian(), random.nextGaussian()};
      double[][] m = new double[3][3];
      for (int r = 0; r < 3; r++) {
        for (int c = r; c < 3; c++) {
          m[r][c] = random.nextGaussian();
          m[c][r] = m[r][c];
        }
      }
      double expected = 0.0;
      for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) {
          expected += v[r] * m[r][c] * v[c];
        }
      }
      assertEquals(expected, quadForm(v, m), 1.0e-13 * (1.0 + Math.abs(expected)));
    }
  }
}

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

import static java.lang.String.format;
import static org.apache.commons.math3.util.FastMath.PI;
import static org.apache.commons.math3.util.FastMath.exp;

/**
 * The ScalarMath class is a simple math library that operates on single variables
 *
 * @author Jacob M. Litman
 * @author Michael J. Schnieders
 * @since 1.0
 */
public class ScalarMath {

  private static final double eightPi2 = 8.0 * PI * PI;

  private ScalarMath() {
    // Prevent instantiation.
  }

  /**
   * Convert an isotropic B-factor to the mean squared displacement U = B / (8 pi^2).
   *
   * @param b The B-factor.
   * @return The mean squared displacement U.
   */
  public static double b2u(double b) {
    return b / eightPi2;
  }

  /**
   * The binomial coefficient "n choose k" = n! / (k! (n - k)!).
   *
   * <p>The result is exact whenever it fits in a long, which is more than n .LE. 20 (unlike the
   * factorials).
   *
   * @param n The number of items, which must not be negative.
   * @param k The number chosen, from 0 to n.
   * @return Returns the binomial of (n,k).
   * @throws IllegalArgumentException if n is negative or k is not between 0 and n.
   * @throws ArithmeticException      if the result does not fit in a long.
   */
  public static long binomial(long n, long k) {
    if (n < 0 || k < 0 || k > n) {
      throw new IllegalArgumentException(
          format(" The binomial coefficient of (%d, %d) needs 0 <= k <= n.", n, k));
    }
    // The coefficient is symmetric, and the product has fewer terms for the smaller of k and n - k.
    k = Math.min(k, n - k);
    long m = n - k;
    // After step i the result is the binomial of (m + i, i), so each step is exact.
    long result = 1;
    for (long i = 1; i <= k; i++) {
      // result * (m + i) / i, with the common factor divided out first to delay any overflow.
      long divisor = gcd(result, i);
      result = Math.multiplyExact(result / divisor, (m + i) / (i / divisor));
    }
    return result;
  }

  private static long gcd(long a, long b) {
    while (b != 0) {
      long t = a % b;
      a = b;
      b = t;
    }
    return a;
  }

  /**
   * Returns n!! = n * (n - 2) * (n - 4) ... Precondition: n .GE. -1 Returning 1 for -1 input is
   * analogous to Maple behavior. The result fits in a long for n .LE. 33.
   *
   * @param n long.
   * @return Returns the n!!.
   * @throws RuntimeException    if n is less than -1.
   * @throws ArithmeticException if the result does not fit in a long.
   */
  public static long doubleFactorial(long n) {
    if (n < -1) {
      throw new RuntimeException("Underflow error in doubleFactorial");
    }
    long result = 1;
    for (long i = n; i > 1; i -= 2) {
      result = Math.multiplyExact(result, i);
    }
    return result;
  }

  /**
   * Returns n! <br> Precondition: n .GE. 0 and n .LE. 20 <br> Max long = 9223372036854775807 <br>
   * 20! = 2432902008176640000 is ok. <br> 21! does not fit in a long, so a RuntimeException is
   * thrown for n .GT. 20 (and for n .LT. 0).
   *
   * @param n long.
   * @return Returns n!.
   * @throws RuntimeException if n is negative or greater than 20.
   */
  public static long factorial(long n) {
    if (n < 0) {
      throw new RuntimeException("Underflow error in factorial");
    } else if (n > 20) {
      throw new RuntimeException("Overflow error in factorial");
    } else if (n == 0) {
      return 1;
    } else {
      return n * factorial(n - 1);
    }
  }

  /**
   * Compute 1.0 / (1.0 + exp(x)).
   *
   * <p>This is 0.0 when exp(x) overflows (x .GT. 709.78) and 1.0 for large negative x.
   *
   * @param x Input.
   * @return Returns 1.0 / (1.0 + exp(x)).
   */
  public static double fermiFunction(double x) {
    return 1.0 / (1.0 + exp(x));
  }

  /**
   * This is an atypical mod function used by crystallography methods.
   *
   * <p>The result is a % b, moved to be non-negative, so that 0 .LE. result .LT. b. A negative
   * value of a that is smaller in magnitude than the rounding of b (for example -1.0e-17 mod 1.0)
   * gives 0.0, the nearest point of the period, rather than b.
   *
   * @param a Value to mod.
   * @param b Value to mod by, which must be positive.
   * @return Positive a % b, in the range 0 .LE. result .LT. b.
   */
  public static double mod(double a, double b) {
    var res = a % b;
    if (res < 0.0) {
      res += b;
      if (res >= b) {
        // Adding b to a tiny negative number rounded up to b.
        res = 0.0;
      }
    }
    return res;
  }

  /**
   * This is an atypical mod function used by crystallography methods.
   *
   * @param a an int.
   * @param b an int, which must be positive.
   * @return a % b, in the range 0 .LE. result .LT. b.
   */
  public static int mod(int a, int b) {
    int res = a % b;
    if (res < 0) {
      res += b;
    }
    return res;
  }

  /**
   * Atypical mod function used to move a value into the range lb &lt;= value &lt; ub, assuming the
   * domain is periodic with a period of (ub - lb).
   *
   * @param value Value to move between bounds.
   * @param lb    Lower bound.
   * @param ub    Upper bound.
   * @return Returns periodic copy of value, in the range lb &lt;= value &lt; ub.
   */
  public static double modToRange(double value, double lb, double ub) {
    value -= lb;
    var range = ub - lb;
    value = mod(value, range);
    value += lb;
    if (value >= ub) {
      // Adding lb to a value just below the range rounded up to the upper bound, which is lb.
      value = lb;
    }
    return value;
  }

  /**
   * Convert a mean squared displacement U to an isotropic B-factor B = 8 pi^2 U.
   *
   * @param u The mean squared displacement U.
   * @return The B-factor.
   */
  public static double u2b(double u) {
    return u * eightPi2;
  }

  /**
   * quadForm returns the scalar result of v * M * v^t
   * where v is 3 member vector and M is a symmetric 3x3 matrix.
   *
   * <p>Only the upper triangle of the matrix is used (its off-diagonal terms count twice), so the
   * result is only v * M * v^t if the matrix is symmetric.
   *
   * @param v   a 1x3 vector.
   * @param mat a symmetric 3x3 matrix.
   * @return the result of v * M * v^t.
   */
  public static double quadForm(double[] v, double[][] mat) {
    return (v[0] * (v[0] * mat[0][0] + 2 * (v[1] * mat[0][1] + v[2] * mat[0][2]))
        + v[1] * (v[1] * mat[1][1] + 2 * (v[2] * mat[1][2]))
        + v[2] * v[2] * mat[2][2]);
  }

  /**
   * Reflect proposed angles to be within 0 and 180 degrees (0 and pi radians).
   *
   * <p>An angle that is already in this range is returned unchanged, and otherwise it is reflected
   * at 0 and at pi, so that the result is a triangle wave of the angle with a period of 2 pi.
   *
   * @param angle Proposed angle in radians.
   * @return value of mirrored angle in radians.
   */
  public static double mirrorRadians(double angle) {
    if (angle > 2.0 * PI || angle < -PI) {
      // Reflect more than once: move the angle into the range 0 to 2 pi first.
      angle = mod(angle, 2.0 * PI);
    }
    if (angle > PI) {
      angle = PI - (angle - PI);
    } else if (angle < 0.0) {
      angle = 0.0 - angle;
    }
    return angle;
  }

  /**
   * Reflect proposed angles to be within 0 and 180 degrees.
   *
   * <p>An angle that is already in this range is returned unchanged, and otherwise it is reflected
   * at 0 and at 180, so that the result is a triangle wave of the angle with a period of 360.
   *
   * @param angle Proposed angle in degrees.
   * @return value of mirrored angle in degrees.
   */
  public static double mirrorDegrees(double angle) {
    if (angle > 360.0 || angle < -180.0) {
      // Reflect more than once: move the angle into the range 0 to 360 first.
      angle = mod(angle, 360.0);
    }
    if (angle > 180.0) {
      angle = 180.0 - (angle - 180.0);
    } else if (angle < 0.0) {
      angle = 0.0 - angle;
    }
    return angle;
  }
}

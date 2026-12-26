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

import static ffx.numerics.math.DoubleMath.X;
import static ffx.numerics.math.DoubleMath.add;
import static ffx.numerics.math.DoubleMath.angle;
import static ffx.numerics.math.DoubleMath.bondAngle;
import static ffx.numerics.math.DoubleMath.dihedralAngle;
import static ffx.numerics.math.DoubleMath.dist;
import static ffx.numerics.math.DoubleMath.dist2;
import static ffx.numerics.math.DoubleMath.dot;
import static ffx.numerics.math.DoubleMath.fma;
import static ffx.numerics.math.DoubleMath.length;
import static ffx.numerics.math.DoubleMath.length2;
import static ffx.numerics.math.DoubleMath.normalize;
import static ffx.numerics.math.DoubleMath.scale;
import static ffx.numerics.math.DoubleMath.square;
import static ffx.numerics.math.DoubleMath.squareRoot;
import static ffx.numerics.math.DoubleMath.sub;
import static java.lang.Math.PI;
import static java.lang.Math.cos;
import static java.lang.Math.sin;
import static java.lang.Math.toRadians;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotSame;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.Locale;
import java.util.Random;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link DoubleMath}. The vectors are not symmetric in their elements, so a method that mixes
 * up two components cannot pass, and the expected values were computed independently.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class DoubleMathTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-14;

  private Locale locale;

  @Before
  public void setUsLocale() {
    // The String descriptions use the default locale to format numbers.
    locale = Locale.getDefault();
    Locale.setDefault(Locale.US);
  }

  @After
  public void restoreLocale() {
    Locale.setDefault(locale);
  }

  private static double[] a() {
    return new double[] {1.0, 2.0, 3.0};
  }

  private static double[] b() {
    return new double[] {4.0, 5.0, 6.0};
  }

  @Test
  public void testAddSubtractScale() {
    double[] a = a();
    double[] b = b();
    assertArrayEquals(new double[] {5.0, 7.0, 9.0}, add(a, b), 0.0);
    assertArrayEquals(new double[] {-3.0, -3.0, -3.0}, sub(a, b), 0.0);
    assertArrayEquals(new double[] {-2.0, -4.0, -6.0}, scale(a, -2.0), 0.0);
    assertArrayEquals("The inputs should not change.", a(), a, 0.0);
    assertArrayEquals("The inputs should not change.", b(), b, 0.0);

    double[] ret = new double[3];
    assertSame("The result array should be returned.", ret, add(a, b, ret));
    assertSame(ret, sub(a, b, ret));
    assertArrayEquals(new double[] {-3.0, -3.0, -3.0}, ret, 0.0);
    assertSame(ret, scale(a, 3.0, ret));
    assertArrayEquals(new double[] {3.0, 6.0, 9.0}, ret, 0.0);

    // The result can be either input.
    double[] x = a();
    add(x, b, x);
    assertArrayEquals(new double[] {5.0, 7.0, 9.0}, x, 0.0);
    x = b();
    sub(a, x, x);
    assertArrayEquals("a - b with the result in b", new double[] {-3.0, -3.0, -3.0}, x, 0.0);
    x = a();
    scale(x, 2.0, x);
    assertArrayEquals(new double[] {2.0, 4.0, 6.0}, x, 0.0);
  }

  @Test
  public void testFma() {
    // a * 2 + c
    double[] c = {10.0, 20.0, 30.0};
    assertArrayEquals(new double[] {12.0, 24.0, 36.0}, fma(a(), 2.0, c), 0.0);
    double[] x = a();
    fma(x, 2.0, c, x);
    assertArrayEquals("The result can be a.", new double[] {12.0, 24.0, 36.0}, x, 0.0);
    x = c.clone();
    fma(a(), 2.0, x, x);
    assertArrayEquals("The result can be c.", new double[] {12.0, 24.0, 36.0}, x, 0.0);
  }

  @Test
  public void testCrossProduct() {
    double[] a = a();
    double[] b = b();
    double[] c = X(a, b);
    assertArrayEquals(new double[] {-3.0, 6.0, -3.0}, c, 0.0);
    assertArrayEquals("The inputs should not change.", a(), a, 0.0);
    assertArrayEquals("The inputs should not change.", b(), b, 0.0);
    assertArrayEquals("b x a = - a x b", new double[] {3.0, -6.0, 3.0}, X(b, a), 0.0);
    assertEquals("a x b is perpendicular to a", 0.0, dot(c, a), 0.0);
    assertEquals("a x b is perpendicular to b", 0.0, dot(c, b), 0.0);
    // Right-handed: x cross y is z, y cross z is x, z cross x is y.
    assertArrayEquals(new double[] {0.0, 0.0, 1.0}, X(new double[] {1, 0, 0}, new double[] {0, 1, 0}), 0.0);
    assertArrayEquals(new double[] {1.0, 0.0, 0.0}, X(new double[] {0, 1, 0}, new double[] {0, 0, 1}), 0.0);
    assertArrayEquals(new double[] {0.0, 1.0, 0.0}, X(new double[] {0, 0, 1}, new double[] {1, 0, 0}), 0.0);
    // The cross product of a vector with itself is zero.
    assertArrayEquals(new double[] {0.0, 0.0, 0.0}, X(a, a), 0.0);
    // a x (b x c) = b (a.c) - c (a.b)
    double[] d = {-2.0, 7.0, 1.0};
    assertArrayEquals(sub(scale(b, dot(a, d)), scale(d, dot(a, b))), X(a, X(b, d)), 0.0);
  }

  /** The cross product can be stored in either of the vectors that are multiplied. */
  @Test
  public void testCrossProductInPlace() {
    double[] expected = {-3.0, 6.0, -3.0};
    double[] ret = new double[3];
    assertSame("The result array should be returned.", ret, X(a(), b(), ret));
    assertArrayEquals(expected, ret, 0.0);

    double[] x = a();
    assertSame(x, X(x, b(), x));
    assertArrayEquals("The result in a", expected, x, 0.0);

    x = b();
    assertSame(x, X(a(), x, x));
    assertArrayEquals("The result in b", expected, x, 0.0);

    x = a();
    X(x, x, x);
    assertArrayEquals("a x a", new double[] {0.0, 0.0, 0.0}, x, 0.0);
  }

  @Test
  public void testDotLengthDistance() {
    assertEquals(32.0, dot(a(), b()), 0.0);
    double[] v = {3.0, 4.0, 12.0};
    assertEquals(169.0, length2(v), 0.0);
    assertEquals(13.0, length(v), TOLERANCE);
    // The squared distance between (1, 2, 3) and (4, 6, 15) is 9 + 16 + 144.
    double[] w = {4.0, 6.0, 15.0};
    assertEquals(169.0, dist2(a(), w), 0.0);
    assertEquals(13.0, dist(a(), w), TOLERANCE);
    assertEquals("The distance is symmetric.", dist(w, a()), dist(a(), w), 0.0);
    assertEquals(0.0, dist(a(), a()), 0.0);
  }

  @Test
  public void testSquareAndSquareRoot() {
    double[] v = {-2.0, 3.0, 4.0};
    assertArrayEquals(new double[] {4.0, 9.0, 16.0}, square(v), 0.0);
    assertArrayEquals("The input should not change.", new double[] {-2.0, 3.0, 4.0}, v, 0.0);
    assertArrayEquals(new double[] {2.0, 3.0, 4.0}, squareRoot(new double[] {4.0, 9.0, 16.0}), 0.0);

    double[] x = v.clone();
    assertSame(x, square(x, x));
    assertArrayEquals(new double[] {4.0, 9.0, 16.0}, x, 0.0);
    assertSame(x, squareRoot(x, x));
    assertArrayEquals(new double[] {2.0, 3.0, 4.0}, x, 0.0);
    assertTrue("The square root of a negative value is NaN.", Double.isNaN(squareRoot(v)[0]));
  }

  @Test
  public void testNormalize() {
    double[] v = {3.0, 4.0, 12.0};
    double[] n = normalize(v);
    assertArrayEquals(new double[] {3.0 / 13.0, 4.0 / 13.0, 12.0 / 13.0}, n, TOLERANCE);
    assertEquals(1.0, length(n), TOLERANCE);
    assertArrayEquals("The input should not change.", new double[] {3.0, 4.0, 12.0}, v, 0.0);

    double[] ret = new double[3];
    assertSame(ret, normalize(v, ret));
    assertArrayEquals(n, ret, 0.0);
    assertSame(v, normalize(v, v));
    assertArrayEquals("In-place normalization", n, v, 0.0);

    // There is no direction for a vector of zero length.
    for (double d : normalize(new double[] {0.0, 0.0, 0.0})) {
      assertTrue(Double.isNaN(d));
    }
  }

  @Test
  public void testAngle() {
    double[] x = {1.0, 0.0, 0.0};
    assertEquals(PI / 2, angle(x, new double[] {0.0, 2.0, 0.0}), TOLERANCE);
    assertEquals(PI / 3, angle(x, new double[] {1.0, Math.sqrt(3.0), 0.0}), TOLERANCE);
    assertEquals(0.0, angle(x, new double[] {5.0, 0.0, 0.0}), 0.0);
    assertEquals(PI, angle(x, new double[] {-3.0, 0.0, 0.0}), 0.0);
    assertEquals("The angle is symmetric.", angle(a(), b()), angle(b(), a()), TOLERANCE);
    // cos(angle) = a.b / (|a||b|) = 32 / sqrt(14 * 77)
    assertEquals(Math.acos(32.0 / Math.sqrt(14.0 * 77.0)), angle(a(), b()), 1.0e-12);

    // Parallel and anti-parallel vectors are 0 and pi to rounding error.
    Random random = new Random(1);
    for (int i = 0; i < 1000; i++) {
      double[] v = {random.nextDouble() - 0.5, random.nextDouble() - 0.5, random.nextDouble() - 0.5};
      double parallel = angle(v, scale(v, 3.7));
      double antiParallel = angle(v, scale(v, -2.9));
      assertFalse("Parallel vectors should not give NaN.", Double.isNaN(parallel));
      assertFalse("Anti-parallel vectors should not give NaN.", Double.isNaN(antiParallel));
      assertEquals(0.0, parallel, 1.0e-14);
      assertEquals(PI, antiParallel, 1.0e-14);
    }
  }

  /** Angles of 1e-8 radians (and its supplement) are resolved, which the arccosine of the cosine cannot do. */
  @Test
  public void testAngleOfTinyAnglesAndNearPi() {
    // The cross product of (1, 0, 0) and (1, d, 0) is (0, 0, d), so the angle is atan(d).
    for (double d : new double[] {1.0e-4, 1.0e-6, 1.0e-8, 1.0e-10, 1.0e-12}) {
      assertEquals("Angle of " + d, Math.atan(d), angle(new double[] {1.0, 0.0, 0.0}, new double[] {1.0, d, 0.0}), 1.0e-15 * d);
      assertEquals("Angle of pi - " + d, PI - Math.atan(d), angle(new double[] {1.0, 0.0, 0.0}, new double[] {-1.0, d, 0.0}), 2.0e-15);
    }
  }

  /** The angle is accurate to rounding for all angles and orientations, and lengths. */
  @Test
  public void testAngleIsAccurateForAllAngles() {
    Random random = new Random(11);
    double[] angles = {1.0, 0.1, 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-10, 1.0e-12};
    for (double theta : angles) {
      for (int i = 0; i < 50; i++) {
        double[][] v = vectorsAtAngle(theta, random);
        assertEquals("Angle of " + theta, exactAngle(v[0], v[1]), angle(v[0], v[1]), 1.0e-15);
        // The same angle measured from the supplement.
        double[][] w = vectorsAtAngle(PI - theta, random);
        assertEquals("Angle of pi - " + theta, exactAngle(w[0], w[1]), angle(w[0], w[1]), 1.0e-15);
      }
    }
  }

  /** There is no direction for a vector of zero length, and a NaN is not hidden. */
  @Test
  public void testAngleWithZeroLengthVectorIsNaN() {
    double[] zero = {0.0, 0.0, 0.0};
    assertTrue(Double.isNaN(angle(zero, a())));
    assertTrue(Double.isNaN(angle(a(), zero)));
    assertTrue(Double.isNaN(angle(zero, zero)));
    assertTrue(Double.isNaN(angle(new double[] {-0.0, 0.0, -0.0}, a())));
    assertTrue(Double.isNaN(angle(new double[] {Double.NaN, 0.0, 0.0}, a())));
    assertTrue(Double.isNaN(bondAngle(a(), a(), b())));
  }

  /** The angle between the exact cross product and dot product of two vectors of doubles. */
  private static double exactAngle(double[] a, double[] b) {
    MathContext mc = new MathContext(60);
    BigDecimal[] x = {new BigDecimal(a[0]), new BigDecimal(a[1]), new BigDecimal(a[2])};
    BigDecimal[] y = {new BigDecimal(b[0]), new BigDecimal(b[1]), new BigDecimal(b[2])};
    BigDecimal cx = x[1].multiply(y[2]).subtract(x[2].multiply(y[1]));
    BigDecimal cy = x[2].multiply(y[0]).subtract(x[0].multiply(y[2]));
    BigDecimal cz = x[0].multiply(y[1]).subtract(x[1].multiply(y[0]));
    BigDecimal cross = cx.multiply(cx).add(cy.multiply(cy)).add(cz.multiply(cz)).sqrt(mc);
    BigDecimal dot = x[0].multiply(y[0]).add(x[1].multiply(y[1])).add(x[2].multiply(y[2]));
    return Math.atan2(cross.doubleValue(), dot.doubleValue());
  }

  /** Two vectors of different lengths at the angle theta, in a random orientation. */
  private static double[][] vectorsAtAngle(double theta, Random random) {
    double[] u = normalize(randomVector(random));
    double[] w = normalize(X(u, randomVector(random)));
    double[] a = scale(u, 0.5 + 2.0 * random.nextDouble());
    double[] b = scale(add(scale(u, cos(theta)), scale(w, sin(theta))), 0.5 + 2.0 * random.nextDouble());
    return new double[][] {a, b};
  }

  @Test
  public void testBondAngle() {
    double[] center = {1.0, 1.0, 1.0};
    double[] i = {2.0, 1.0, 1.0};
    assertEquals(PI / 2, bondAngle(i, center, new double[] {1.0, 3.0, 1.0}), TOLERANCE);
    assertEquals(PI, bondAngle(i, center, new double[] {-1.0, 1.0, 1.0}), TOLERANCE);
    // A water-like angle, with the second bond twice as long as the first.
    double theta = toRadians(104.52);
    double[] k = {1.0 + 2.0 * cos(theta), 1.0 + 2.0 * sin(theta), 1.0};
    assertEquals(theta, bondAngle(i, center, k), 1.0e-12);
    assertEquals("The angle is the same from either end.", theta, bondAngle(k, center, i), 1.0e-12);
    assertTrue("The angle is not negative.", bondAngle(new double[] {2.0, 0.0, 1.0}, center, new double[] {0.0, 2.0, 1.0}) >= 0.0);
  }

  /**
   * The atoms a (on the x axis) and b and c (on the z axis) define the axis; the dihedral angle to d is
   * positive when, looking from b toward c, the bond c-d is turned clockwise from the bond b-a (IUPAC).
   * That is a right-handed rotation about the direction from b to c.
   */
  @Test
  public void testDihedralAngleSigns() {
    double[] a = {1.0, 0.0, 0.0};
    double[] b = {0.0, 0.0, 0.0};
    double[] c = {0.0, 0.0, 1.0};
    for (double degrees : new double[] {0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 179.0, -30.0, -60.0, -90.0, -120.0, -150.0, -179.0}) {
      double theta = toRadians(degrees);
      double[] d = {cos(theta), sin(theta), 1.0};
      assertEquals("Dihedral of " + degrees + " degrees", theta, dihedralAngle(a, b, c, d), 1.0e-12);
      // The vector form is the same angle.
      assertEquals(dihedralAngle(a, b, c, d), dihedralAngle(sub(b, a), sub(c, b), sub(d, c)), 0.0);
      // Reversing the order of the atoms gives the same angle.
      assertEquals(theta, dihedralAngle(d, c, b, a), 1.0e-12);
      // The mirror image (z -> -z) has the opposite sign.
      assertEquals(-theta, dihedralAngle(mirror(a), mirror(b), mirror(c), mirror(d)), 1.0e-12);
    }
    // cis is 0 and trans is +/- pi.
    assertEquals(0.0, dihedralAngle(a, b, c, new double[] {1.0, 0.0, 1.0}), 0.0);
    assertEquals(PI, Math.abs(dihedralAngle(a, b, c, new double[] {-1.0, 0.0, 1.0})), 1.0e-12);
    // The angle is not defined for three collinear atoms, and is zero.
    assertEquals(0.0, dihedralAngle(new double[] {0.0, 0.0, -1.0}, b, c, new double[] {1.0, 0.0, 1.0}), 0.0);
  }

  /**
   * Four atoms in a plane (a peptide bond or an aromatic ring) are cis (0) or trans (pi). Rounding can
   * put the cosine just outside [-1, 1], which must not give NaN.
   */
  @Test
  public void testDihedralAngleOfPlanarAtoms() {
    Random random = new Random(7);
    for (int i = 0; i < 2000; i++) {
      // Random orthonormal in-plane axes u and v, and four points in that plane.
      double[] u = normalize(randomVector(random));
      double[] v = normalize(X(u, randomVector(random)));
      double[][] p = new double[4][];
      for (int j = 0; j < 4; j++) {
        p[j] = add(scale(u, 4.0 * random.nextDouble() - 2.0), scale(v, 4.0 * random.nextDouble() - 2.0));
      }
      double angle = dihedralAngle(p[0], p[1], p[2], p[3]);
      assertFalse("A planar dihedral should not be NaN.", Double.isNaN(angle));
      assertEquals("A planar dihedral is 0 or pi.", 0.0, Math.min(Math.abs(angle), PI - Math.abs(angle)), 1.0e-7);
    }
  }

  /** Dihedrals of 1e-12 radians (and its supplement) are resolved, which the arccosine of the cosine cannot do. */
  @Test
  public void testDihedralAngleOfTinyAnglesAndNearPi() {
    double[] a = {1.0, 0.0, 0.0};
    double[] b = {0.0, 0.0, 0.0};
    double[] c = {0.0, 0.0, 1.0};
    // The dihedral angle is the angle of d - c in the xy plane, from the x axis of a, so atan2(y, x).
    for (double y : new double[] {1.0e-4, 1.0e-6, 1.0e-8, 1.0e-10, 1.0e-12}) {
      double atan = Math.atan(y);
      assertEquals("Dihedral of " + y, atan, dihedralAngle(a, b, c, new double[] {1.0, y, 1.0}), 1.0e-15 * y);
      assertEquals("Dihedral of -" + y, -atan, dihedralAngle(a, b, c, new double[] {1.0, -y, 1.0}), 1.0e-15 * y);
      assertEquals("Dihedral of pi - " + y, PI - atan, dihedralAngle(a, b, c, new double[] {-1.0, y, 1.0}), 2.0e-15);
      assertEquals("Dihedral of -pi + " + y, -PI + atan, dihedralAngle(a, b, c, new double[] {-1.0, -y, 1.0}), 2.0e-15);
    }
  }

  /** The dihedral angle is accurate to rounding for all angles and orientations. */
  @Test
  public void testDihedralAngleIsAccurateForAllAngles() {
    Random random = new Random(13);
    double[] angles = {1.0, 0.1, 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-10};
    for (double magnitude : angles) {
      for (double theta : new double[] {magnitude, -magnitude, PI - magnitude, -PI + magnitude}) {
        for (int i = 0; i < 25; i++) {
          double[][] p = pointsWithDihedral(theta, random);
          double exact = exactDihedral(p[0], p[1], p[2], p[3]);
          // The points do have the dihedral angle that was asked for (this also checks the sign).
          assertEquals("The angle of the points", theta, exact, 1.0e-12);
          assertEquals("Dihedral of " + theta, exact, dihedralAngle(p[0], p[1], p[2], p[3]), 1.0e-15);
        }
      }
    }
  }

  /** An exactly trans dihedral is +pi, however the sign of the zero sine comes out. */
  @Test
  public void testDihedralAngleOfExactlyTransIsPositivePi() {
    double[][][] trans = {
        {{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {-1.0, 0.0, 1.0}},
        {{-1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}},
        {{0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, -1.0, 1.0}},
        {{0.0, -1.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 1.0, 1.0}},
        // Exactly planar and trans, for which the sine is a negative zero.
        {{2.0, -2.0, 2.0}, {2.0, -2.0, 1.0}, {1.0, 0.0, -1.0}, {2.0, -2.0, 0.0}},
        {{1.0, 1.0, 2.0}, {1.0, -2.0, 2.0}, {1.0, 1.0, 1.0}, {1.0, -2.0, 0.0}},
        {{2.0, 2.0, 2.0}, {-1.0, 2.0, 2.0}, {-1.0, 1.0, 2.0}, {-2.0, -2.0, 2.0}},
        {{1.0, 1.0, -2.0}, {-2.0, 1.0, -2.0}, {1.0, 0.0, -2.0}, {0.0, -1.0, -2.0}},
        {{0.0, 2.0, 0.0}, {-1.0, 2.0, 0.0}, {0.0, -2.0, 2.0}, {-2.0, 0.0, 1.0}},
        {{2.0, 0.0, -1.0}, {0.0, 0.0, -2.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 2.0}}
    };
    for (double[][] p : trans) {
      double angle = dihedralAngle(p[0], p[1], p[2], p[3]);
      assertEquals(PI, angle, 1.0e-15);
      assertTrue("An exactly trans dihedral is +pi, not -pi.", angle > 0.0);
      // The same from the other end, and for the mirror image.
      assertEquals(PI, dihedralAngle(p[3], p[2], p[1], p[0]), 1.0e-15);
      assertEquals(PI, dihedralAngle(mirror(p[0]), mirror(p[1]), mirror(p[2]), mirror(p[3])), 1.0e-15);
    }
  }

  /** The dihedral angle of collinear atoms is not defined, and is zero. */
  @Test
  public void testDihedralAngleOfDegenerateAtomsIsZero() {
    double[][][] degenerate = {
        // a, b and c are collinear.
        {{0.0, 0.0, -1.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}},
        // b, c and d are collinear.
        {{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 2.0}},
        // b and c are the same point.
        {{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
        // a and b are the same point.
        {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}},
        // c and d are the same point.
        {{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}},
        // a, b and c are collinear, with a negative zero cosine, which atan2 would turn into pi.
        {{-1.0, 0.0, 1.0}, {-1.0, 1.0, 0.0}, {-1.0, -1.0, 2.0}, {0.0, 2.0, 1.0}},
        // a, b and c are collinear (a is c), with a negative zero cosine.
        {{1.0, 1.0, -1.0}, {-1.0, -1.0, 2.0}, {1.0, 1.0, -1.0}, {1.0, 0.0, 0.0}},
        // b, c and d are collinear, with a negative zero cosine.
        {{0.0, -1.0, 2.0}, {1.0, 2.0, 1.0}, {1.0, 0.0, 1.0}, {1.0, -1.0, 1.0}},
        // b, c and d are collinear (d is b), with a negative zero cosine.
        {{1.0, -1.0, 0.0}, {0.0, 0.0, 2.0}, {-1.0, 2.0, 1.0}, {0.0, 0.0, 2.0}},
        // Both sets of three atoms are collinear (a, c and d are the same point), with a negative zero cosine.
        {{1.0, -1.0, 1.0}, {1.0, 0.0, -1.0}, {1.0, -1.0, 1.0}, {1.0, -1.0, 1.0}}
    };
    for (double[][] p : degenerate) {
      assertEquals(0.0, dihedralAngle(p[0], p[1], p[2], p[3]), 0.0);
    }
  }

  /** Four points with the dihedral angle theta, in a random orientation. */
  private static double[][] pointsWithDihedral(double theta, Random random) {
    double[] b = scale(randomVector(random), 1.5);
    double[] c = add(b, scale(normalize(randomVector(random)), 1.2 + random.nextDouble()));
    double[] axis = normalize(sub(c, b));
    // A unit vector perpendicular to the axis: the direction of both a and d, before d is rotated.
    double[] v = randomVector(random);
    double[] perpendicular = normalize(sub(v, scale(axis, dot(axis, v))));
    double[] a = add(b, add(scale(perpendicular, 1.5), scale(axis, -0.3)));
    double[] d = add(c, add(rotate(scale(perpendicular, 1.4), axis, theta), scale(axis, 0.4)));
    return new double[][] {a, b, c, d};
  }

  /** The dihedral angle from the exact vector products of four points of doubles. */
  private static double exactDihedral(double[] a, double[] b, double[] c, double[] d) {
    MathContext mc = new MathContext(80);
    BigDecimal[] ab = difference(b, a);
    BigDecimal[] bc = difference(c, b);
    BigDecimal[] cd = difference(d, c);
    BigDecimal[] t = exactCross(ab, bc);
    BigDecimal[] u = exactCross(bc, cd);
    // |bc| ab . (bc x cd) is proportional to the sine, and (ab x bc) . (bc x cd) to the cosine.
    BigDecimal sine = exactDot(bc, bc).sqrt(mc).multiply(exactDot(ab, u));
    BigDecimal cosine = exactDot(t, u);
    return Math.atan2(sine.doubleValue(), cosine.doubleValue());
  }

  private static BigDecimal[] difference(double[] p, double[] q) {
    return new BigDecimal[] {
        new BigDecimal(p[0]).subtract(new BigDecimal(q[0])),
        new BigDecimal(p[1]).subtract(new BigDecimal(q[1])),
        new BigDecimal(p[2]).subtract(new BigDecimal(q[2]))};
  }

  private static BigDecimal[] exactCross(BigDecimal[] x, BigDecimal[] y) {
    return new BigDecimal[] {
        x[1].multiply(y[2]).subtract(x[2].multiply(y[1])),
        x[2].multiply(y[0]).subtract(x[0].multiply(y[2])),
        x[0].multiply(y[1]).subtract(x[1].multiply(y[0]))};
  }

  private static BigDecimal exactDot(BigDecimal[] x, BigDecimal[] y) {
    return x[0].multiply(y[0]).add(x[1].multiply(y[1])).add(x[2].multiply(y[2]));
  }

  private static double[] mirror(double[] v) {
    return new double[] {v[0], v[1], -v[2]};
  }

  /** Rotating d about the axis from b to c by theta (right-hand rule) changes the dihedral by theta. */
  @Test
  public void testDihedralAngleFollowsRotation() {
    Random random = new Random(26);
    for (int i = 0; i < 200; i++) {
      double[] a = randomVector(random);
      double[] b = randomVector(random);
      double[] c = randomVector(random);
      double[] d = randomVector(random);
      double theta = (2.0 * random.nextDouble() - 1.0) * PI * 0.99;
      double[] axis = normalize(sub(c, b));
      double[] rotated = add(c, rotate(sub(d, c), axis, theta));
      double expected = dihedralAngle(a, b, c, d) + theta;
      // Compare modulo 2 pi.
      double difference = dihedralAngle(a, b, c, rotated) - expected;
      difference -= 2.0 * PI * Math.rint(difference / (2.0 * PI));
      assertEquals(0.0, difference, 1.0e-9);
    }
  }

  private static double[] randomVector(Random random) {
    return new double[] {4.0 * random.nextDouble() - 2.0, 4.0 * random.nextDouble() - 2.0, 4.0 * random.nextDouble() - 2.0};
  }

  /** Rodrigues' rotation of v about the unit vector k by theta. */
  private static double[] rotate(double[] v, double[] k, double theta) {
    return add(add(scale(v, cos(theta)), scale(X(k, v), sin(theta))), scale(k, dot(k, v) * (1.0 - cos(theta))));
  }

  @Test
  public void testToString() {
    assertEquals(" [       1.00000000       2.00000000       3.00000000 ]", DoubleMath.toString(a()));
    assertEquals("                x = [       1.00000000       2.00000000       3.00000000 ]", DoubleMath.toString(a(), "x"));
    assertEquals("A null label is replaced by v.", "                v = [       1.00000000       2.00000000       3.00000000 ]", DoubleMath.toString(a(), null));
    assertNull("A null vector has no description.", DoubleMath.toString(null, "x"));
  }

  @Test
  public void testResultsAreNewArrays() {
    double[] a = a();
    double[] b = b();
    assertNotSame(a, add(a, b));
    assertNotSame(b, sub(a, b));
    assertNotSame(a, scale(a, 1.0));
    assertNotSame(a, normalize(a));
    assertNotSame(a, square(a));
    assertNotSame(a, X(a, b));
    assertNotSame(a, fma(a, 1.0, b));
  }
}

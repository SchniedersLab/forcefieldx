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

import static ffx.numerics.math.FloatMath.X;
import static ffx.numerics.math.FloatMath.add;
import static ffx.numerics.math.FloatMath.angle;
import static ffx.numerics.math.FloatMath.bondAngle;
import static ffx.numerics.math.FloatMath.dihedralAngle;
import static ffx.numerics.math.FloatMath.dist;
import static ffx.numerics.math.FloatMath.dist2;
import static ffx.numerics.math.FloatMath.dot;
import static ffx.numerics.math.FloatMath.fma;
import static ffx.numerics.math.FloatMath.length;
import static ffx.numerics.math.FloatMath.length2;
import static ffx.numerics.math.FloatMath.normalize;
import static ffx.numerics.math.FloatMath.scale;
import static ffx.numerics.math.FloatMath.square;
import static ffx.numerics.math.FloatMath.squareRoot;
import static ffx.numerics.math.FloatMath.sub;
import static java.lang.Math.PI;
import static java.lang.Math.abs;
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
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link FloatMath}. The vectors are not symmetric in their elements, so a method that mixes
 * up two components cannot pass, and the expected values were computed independently. Results of
 * single-precision arithmetic on small integers are exact, so those are compared exactly.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class FloatMathTest extends FFXTest {

  private static final float TOLERANCE = 1.0e-6f;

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

  private static float[] a() {
    return new float[] {1.0f, 2.0f, 3.0f};
  }

  private static float[] b() {
    return new float[] {4.0f, 5.0f, 6.0f};
  }

  @Test
  public void testAddSubtractScale() {
    float[] a = a();
    float[] b = b();
    assertArrayEquals(new float[] {5.0f, 7.0f, 9.0f}, add(a, b), 0.0f);
    assertArrayEquals(new float[] {-3.0f, -3.0f, -3.0f}, sub(a, b), 0.0f);
    assertArrayEquals(new float[] {-2.0f, -4.0f, -6.0f}, scale(a, -2.0f), 0.0f);
    assertArrayEquals("The inputs should not change.", a(), a, 0.0f);
    assertArrayEquals("The inputs should not change.", b(), b, 0.0f);

    float[] ret = new float[3];
    assertSame("The result array should be returned.", ret, add(a, b, ret));
    assertSame(ret, sub(a, b, ret));
    assertArrayEquals(new float[] {-3.0f, -3.0f, -3.0f}, ret, 0.0f);
    assertSame(ret, scale(a, 3.0f, ret));
    assertArrayEquals(new float[] {3.0f, 6.0f, 9.0f}, ret, 0.0f);

    // The result can be either input.
    float[] x = a();
    add(x, b, x);
    assertArrayEquals(new float[] {5.0f, 7.0f, 9.0f}, x, 0.0f);
    x = b();
    sub(a, x, x);
    assertArrayEquals("a - b with the result in b", new float[] {-3.0f, -3.0f, -3.0f}, x, 0.0f);
    x = a();
    scale(x, 2.0f, x);
    assertArrayEquals(new float[] {2.0f, 4.0f, 6.0f}, x, 0.0f);
  }

  @Test
  public void testFma() {
    // a * 2 + c
    float[] c = {10.0f, 20.0f, 30.0f};
    assertArrayEquals(new float[] {12.0f, 24.0f, 36.0f}, fma(a(), 2.0f, c), 0.0f);
    float[] x = a();
    fma(x, 2.0f, c, x);
    assertArrayEquals("The result can be a.", new float[] {12.0f, 24.0f, 36.0f}, x, 0.0f);
    x = c.clone();
    fma(a(), 2.0f, x, x);
    assertArrayEquals("The result can be c.", new float[] {12.0f, 24.0f, 36.0f}, x, 0.0f);
  }

  @Test
  public void testCrossProduct() {
    float[] a = a();
    float[] b = b();
    float[] c = X(a, b);
    assertArrayEquals(new float[] {-3.0f, 6.0f, -3.0f}, c, 0.0f);
    assertArrayEquals("The inputs should not change.", a(), a, 0.0f);
    assertArrayEquals("The inputs should not change.", b(), b, 0.0f);
    assertArrayEquals("b x a = - a x b", new float[] {3.0f, -6.0f, 3.0f}, X(b, a), 0.0f);
    assertEquals("a x b is perpendicular to a", 0.0f, dot(c, a), 0.0f);
    assertEquals("a x b is perpendicular to b", 0.0f, dot(c, b), 0.0f);
    // Right-handed: x cross y is z, y cross z is x, z cross x is y.
    assertArrayEquals(new float[] {0.0f, 0.0f, 1.0f}, X(new float[] {1, 0, 0}, new float[] {0, 1, 0}), 0.0f);
    assertArrayEquals(new float[] {1.0f, 0.0f, 0.0f}, X(new float[] {0, 1, 0}, new float[] {0, 0, 1}), 0.0f);
    assertArrayEquals(new float[] {0.0f, 1.0f, 0.0f}, X(new float[] {0, 0, 1}, new float[] {1, 0, 0}), 0.0f);
    // The cross product of a vector with itself is zero.
    assertArrayEquals(new float[] {0.0f, 0.0f, 0.0f}, X(a, a), 0.0f);
    // a x (b x c) = b (a.c) - c (a.b)
    float[] d = {-2.0f, 7.0f, 1.0f};
    assertArrayEquals(sub(scale(b, dot(a, d)), scale(d, dot(a, b))), X(a, X(b, d)), 0.0f);
  }

  /** The cross product can be stored in either of the vectors that are multiplied. */
  @Test
  public void testCrossProductInPlace() {
    float[] expected = {-3.0f, 6.0f, -3.0f};
    float[] ret = new float[3];
    assertSame("The result array should be returned.", ret, X(a(), b(), ret));
    assertArrayEquals(expected, ret, 0.0f);

    float[] x = a();
    assertSame(x, X(x, b(), x));
    assertArrayEquals("The result in a", expected, x, 0.0f);

    x = b();
    assertSame(x, X(a(), x, x));
    assertArrayEquals("The result in b", expected, x, 0.0f);

    x = a();
    X(x, x, x);
    assertArrayEquals("a x a", new float[] {0.0f, 0.0f, 0.0f}, x, 0.0f);
  }

  @Test
  public void testDotLengthDistance() {
    assertEquals(32.0f, dot(a(), b()), 0.0f);
    float[] v = {3.0f, 4.0f, 12.0f};
    assertEquals(169.0f, length2(v), 0.0f);
    assertEquals(13.0f, length(v), TOLERANCE);
    // The squared distance between (1, 2, 3) and (4, 6, 15) is 9 + 16 + 144.
    float[] w = {4.0f, 6.0f, 15.0f};
    assertEquals(169.0f, dist2(a(), w), 0.0f);
    assertEquals(13.0f, dist(a(), w), TOLERANCE);
    assertEquals("The distance is symmetric.", dist(w, a()), dist(a(), w), 0.0f);
    assertEquals(0.0f, dist(a(), a()), 0.0f);
  }

  @Test
  public void testSquareAndSquareRoot() {
    float[] v = {-2.0f, 3.0f, 4.0f};
    assertArrayEquals(new float[] {4.0f, 9.0f, 16.0f}, square(v), 0.0f);
    assertArrayEquals("The input should not change.", new float[] {-2.0f, 3.0f, 4.0f}, v, 0.0f);
    assertArrayEquals(new float[] {2.0f, 3.0f, 4.0f}, squareRoot(new float[] {4.0f, 9.0f, 16.0f}), 0.0f);

    float[] x = v.clone();
    assertSame(x, square(x, x));
    assertArrayEquals(new float[] {4.0f, 9.0f, 16.0f}, x, 0.0f);
    assertSame(x, squareRoot(x, x));
    assertArrayEquals(new float[] {2.0f, 3.0f, 4.0f}, x, 0.0f);
    assertTrue("The square root of a negative value is NaN.", Float.isNaN(squareRoot(v)[0]));
  }

  @Test
  public void testNormalize() {
    float[] v = {3.0f, 4.0f, 12.0f};
    float[] n = normalize(v);
    assertArrayEquals(new float[] {3.0f / 13.0f, 4.0f / 13.0f, 12.0f / 13.0f}, n, TOLERANCE);
    assertEquals(1.0f, length(n), TOLERANCE);
    assertArrayEquals("The input should not change.", new float[] {3.0f, 4.0f, 12.0f}, v, 0.0f);

    float[] ret = new float[3];
    assertSame(ret, normalize(v, ret));
    assertArrayEquals(n, ret, 0.0f);
    assertSame(v, normalize(v, v));
    assertArrayEquals("In-place normalization", n, v, 0.0f);

    // There is no direction for a vector of zero length.
    for (float d : normalize(new float[] {0.0f, 0.0f, 0.0f})) {
      assertTrue(Float.isNaN(d));
    }
  }

  @Test
  public void testAngle() {
    float[] x = {1.0f, 0.0f, 0.0f};
    assertEquals(PI / 2, angle(x, new float[] {0.0f, 2.0f, 0.0f}), TOLERANCE);
    assertEquals(PI / 3, angle(x, new float[] {1.0f, (float) Math.sqrt(3.0), 0.0f}), 1.0e-6);
    assertEquals(0.0f, angle(x, new float[] {5.0f, 0.0f, 0.0f}), 0.0f);
    assertEquals(PI, angle(x, new float[] {-3.0f, 0.0f, 0.0f}), TOLERANCE);
    assertEquals("The angle is symmetric.", angle(a(), b()), angle(b(), a()), TOLERANCE);
    // cos(angle) = a.b / (|a||b|) = 32 / sqrt(14 * 77)
    assertEquals(Math.acos(32.0 / Math.sqrt(14.0 * 77.0)), angle(a(), b()), 1.0e-5);

    // Parallel and anti-parallel vectors are 0 and pi to rounding error.
    Random random = new Random(1);
    for (int i = 0; i < 1000; i++) {
      float[] v = {random.nextFloat() - 0.5f, random.nextFloat() - 0.5f, random.nextFloat() - 0.5f};
      float parallel = angle(v, scale(v, 3.7f));
      float antiParallel = angle(v, scale(v, -2.9f));
      assertFalse("Parallel vectors should not give NaN.", Float.isNaN(parallel));
      assertFalse("Anti-parallel vectors should not give NaN.", Float.isNaN(antiParallel));
      assertEquals(0.0, parallel, 5.0e-6);
      assertEquals(PI, antiParallel, 5.0e-6);
    }
  }

  /** Angles of 1e-4 radians (and its supplement) are resolved, which the arccosine of the cosine cannot do. */
  @Test
  public void testAngleOfTinyAnglesAndNearPi() {
    // The cross product of (1, 0, 0) and (1, d, 0) is (0, 0, d), so the angle is atan(d).
    for (float d : new float[] {1.0e-2f, 1.0e-3f, 1.0e-4f, 1.0e-5f, 1.0e-6f}) {
      assertEquals("Angle of " + d, Math.atan(d), angle(new float[] {1.0f, 0.0f, 0.0f}, new float[] {1.0f, d, 0.0f}), 2.5e-7 * d);
      assertEquals("Angle of pi - " + d, PI - Math.atan(d), angle(new float[] {1.0f, 0.0f, 0.0f}, new float[] {-1.0f, d, 0.0f}), 3.0e-7);
    }
  }

  /** The angle is accurate to rounding for all angles and orientations, and lengths. */
  @Test
  public void testAngleIsAccurateForAllAngles() {
    Random random = new Random(11);
    double[] angles = {1.0, 0.1, 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6};
    for (double theta : angles) {
      for (int i = 0; i < 50; i++) {
        float[][] v = vectorsAtAngle(theta, random);
        assertEquals("Angle of " + theta, exactAngle(v[0], v[1]), angle(v[0], v[1]), 3.0e-7);
        // The same angle measured from the supplement.
        float[][] w = vectorsAtAngle(PI - theta, random);
        assertEquals("Angle of pi - " + theta, exactAngle(w[0], w[1]), angle(w[0], w[1]), 3.0e-7);
      }
    }
  }

  /** There is no direction for a vector of zero length, and a NaN is not hidden. */
  @Test
  public void testAngleWithZeroLengthVectorIsNaN() {
    float[] zero = {0.0f, 0.0f, 0.0f};
    assertTrue(Float.isNaN(angle(zero, a())));
    assertTrue(Float.isNaN(angle(a(), zero)));
    assertTrue(Float.isNaN(angle(zero, zero)));
    assertTrue(Float.isNaN(angle(new float[] {-0.0f, 0.0f, -0.0f}, a())));
    assertTrue(Float.isNaN(angle(new float[] {Float.NaN, 0.0f, 0.0f}, a())));
    assertTrue(Float.isNaN(bondAngle(a(), a(), b())));
  }

  /** The angle between the exact cross product and dot product of two vectors of floats. */
  private static double exactAngle(float[] a, float[] b) {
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
  private static float[][] vectorsAtAngle(double theta, Random random) {
    float[] u = normalize(randomVector(random));
    float[] w = normalize(X(u, randomVector(random)));
    float[] a = scale(u, 0.5f + 2.0f * random.nextFloat());
    float[] b = scale(add(scale(u, (float) cos(theta)), scale(w, (float) sin(theta))), 0.5f + 2.0f * random.nextFloat());
    return new float[][] {a, b};
  }

  /** Nearly parallel vectors are a rounding event, not something to warn about. */
  @Test
  public void testAngleOfParallelVectorsIsSilent() {
    Logger logger = Logger.getLogger(FloatMath.class.getName());
    int[] records = {0};
    Handler handler = new Handler() {
      @Override
      public void publish(LogRecord record) {
        records[0]++;
      }

      @Override
      public void flush() {}

      @Override
      public void close() {}
    };
    handler.setLevel(Level.ALL);
    boolean useParentHandlers = logger.getUseParentHandlers();
    logger.addHandler(handler);
    logger.setUseParentHandlers(false);
    try {
      Random random = new Random(3);
      for (int i = 0; i < 2000; i++) {
        float[] v = {random.nextFloat() - 0.5f, random.nextFloat() - 0.5f, random.nextFloat() - 0.5f};
        angle(v, scale(v, 3.7f));
      }
    } finally {
      logger.removeHandler(handler);
      logger.setUseParentHandlers(useParentHandlers);
    }
    assertEquals("No message should be logged.", 0, records[0]);
  }

  @Test
  public void testBondAngle() {
    float[] center = {1.0f, 1.0f, 1.0f};
    float[] i = {2.0f, 1.0f, 1.0f};
    assertEquals(PI / 2, bondAngle(i, center, new float[] {1.0f, 3.0f, 1.0f}), TOLERANCE);
    assertEquals(PI, bondAngle(i, center, new float[] {-1.0f, 1.0f, 1.0f}), TOLERANCE);
    // A water-like angle, with the second bond twice as long as the first.
    double theta = toRadians(104.52);
    float[] k = {1.0f + 2.0f * (float) cos(theta), 1.0f + 2.0f * (float) sin(theta), 1.0f};
    assertEquals(theta, bondAngle(i, center, k), 1.0e-5);
    assertEquals("The angle is the same from either end.", theta, bondAngle(k, center, i), 1.0e-5);
    assertTrue("The angle is not negative.", bondAngle(new float[] {2.0f, 0.0f, 1.0f}, center, new float[] {0.0f, 2.0f, 1.0f}) >= 0.0f);
  }

  /**
   * The atoms a (on the x axis) and b and c (on the z axis) define the axis; the dihedral angle to d is
   * positive when, looking from b toward c, the bond c-d is turned clockwise from the bond b-a (IUPAC).
   * That is a right-handed rotation about the direction from b to c.
   */
  @Test
  public void testDihedralAngleSigns() {
    float[] a = {1.0f, 0.0f, 0.0f};
    float[] b = {0.0f, 0.0f, 0.0f};
    float[] c = {0.0f, 0.0f, 1.0f};
    for (double degrees : new double[] {0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 179.0, -30.0, -60.0, -90.0, -120.0, -150.0, -179.0}) {
      double theta = toRadians(degrees);
      float[] d = {(float) cos(theta), (float) sin(theta), 1.0f};
      assertEquals("Dihedral of " + degrees + " degrees", theta, dihedralAngle(a, b, c, d), 1.0e-5);
      // Reversing the order of the atoms gives the same angle.
      assertEquals(theta, dihedralAngle(d, c, b, a), 1.0e-5);
      // The mirror image (z -> -z) has the opposite sign.
      assertEquals(-theta, dihedralAngle(mirror(a), mirror(b), mirror(c), mirror(d)), 1.0e-5);
    }
    // cis is 0 and trans is +/- pi.
    assertEquals(0.0f, dihedralAngle(a, b, c, new float[] {1.0f, 0.0f, 1.0f}), 0.0f);
    assertEquals(PI, abs(dihedralAngle(a, b, c, new float[] {-1.0f, 0.0f, 1.0f})), 1.0e-5);
    // The angle is not defined for three collinear atoms, and is zero.
    assertEquals(0.0f, dihedralAngle(new float[] {0.0f, 0.0f, -1.0f}, b, c, new float[] {1.0f, 0.0f, 1.0f}), 0.0f);
  }

  /** Dihedrals of 1e-6 radians (and its supplement) are resolved, which the arccosine of the cosine cannot do. */
  @Test
  public void testDihedralAngleOfTinyAnglesAndNearPi() {
    float[] a = {1.0f, 0.0f, 0.0f};
    float[] b = {0.0f, 0.0f, 0.0f};
    float[] c = {0.0f, 0.0f, 1.0f};
    // The dihedral angle is the angle of d - c in the xy plane, from the x axis of a, so atan2(y, x).
    for (float y : new float[] {1.0e-2f, 1.0e-3f, 1.0e-4f, 1.0e-5f, 1.0e-6f}) {
      double atan = Math.atan(y);
      assertEquals("Dihedral of " + y, atan, dihedralAngle(a, b, c, new float[] {1.0f, y, 1.0f}), 2.5e-7 * y);
      assertEquals("Dihedral of -" + y, -atan, dihedralAngle(a, b, c, new float[] {1.0f, -y, 1.0f}), 2.5e-7 * y);
      assertEquals("Dihedral of pi - " + y, PI - atan, dihedralAngle(a, b, c, new float[] {-1.0f, y, 1.0f}), 3.0e-7);
      assertEquals("Dihedral of -pi + " + y, -PI + atan, dihedralAngle(a, b, c, new float[] {-1.0f, -y, 1.0f}), 3.0e-7);
    }
  }

  /** The dihedral angle is accurate to rounding for all angles and orientations. */
  @Test
  public void testDihedralAngleIsAccurateForAllAngles() {
    Random random = new Random(13);
    double[] angles = {1.0, 0.1, 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5};
    for (double magnitude : angles) {
      for (double theta : new double[] {magnitude, -magnitude, PI - magnitude, -PI + magnitude}) {
        for (int i = 0; i < 25; i++) {
          float[][] p = pointsWithDihedral(theta, random);
          double exact = exactDihedral(p[0], p[1], p[2], p[3]);
          // The points do have the dihedral angle that was asked for (this also checks the sign).
          assertEquals("The angle of the points", theta, exact, 1.0e-3 * (magnitude + 1.0e-3));
          assertEquals("Dihedral of " + theta, exact, dihedralAngle(p[0], p[1], p[2], p[3]), 4.0e-7);
        }
      }
    }
  }

  /** An exactly trans dihedral is +pi, however the sign of the zero sine comes out. */
  @Test
  public void testDihedralAngleOfExactlyTransIsPositivePi() {
    float[][][] trans = {
        {{1.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {-1.0f, 0.0f, 1.0f}},
        {{-1.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {1.0f, 0.0f, 1.0f}},
        {{0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, -1.0f, 1.0f}},
        {{0.0f, -1.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, 1.0f, 1.0f}},
        // Exactly planar and trans, for which the sine is a negative zero.
        {{2.0f, -2.0f, 2.0f}, {2.0f, -2.0f, 1.0f}, {1.0f, 0.0f, -1.0f}, {2.0f, -2.0f, 0.0f}},
        {{1.0f, 1.0f, 2.0f}, {1.0f, -2.0f, 2.0f}, {1.0f, 1.0f, 1.0f}, {1.0f, -2.0f, 0.0f}},
        {{2.0f, 2.0f, 2.0f}, {-1.0f, 2.0f, 2.0f}, {-1.0f, 1.0f, 2.0f}, {-2.0f, -2.0f, 2.0f}},
        {{1.0f, 1.0f, -2.0f}, {-2.0f, 1.0f, -2.0f}, {1.0f, 0.0f, -2.0f}, {0.0f, -1.0f, -2.0f}},
        {{0.0f, 2.0f, 0.0f}, {-1.0f, 2.0f, 0.0f}, {0.0f, -2.0f, 2.0f}, {-2.0f, 0.0f, 1.0f}},
        {{2.0f, 0.0f, -1.0f}, {0.0f, 0.0f, -2.0f}, {1.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 2.0f}}
    };
    for (float[][] p : trans) {
      float angle = dihedralAngle(p[0], p[1], p[2], p[3]);
      assertEquals(PI, angle, 1.0e-6);
      assertTrue("An exactly trans dihedral is +pi, not -pi.", angle > 0.0f);
      // The same from the other end, and for the mirror image.
      assertEquals(PI, dihedralAngle(p[3], p[2], p[1], p[0]), 1.0e-6);
      assertEquals(PI, dihedralAngle(mirror(p[0]), mirror(p[1]), mirror(p[2]), mirror(p[3])), 1.0e-6);
    }
  }

  /** The dihedral angle of collinear atoms is not defined, and is zero. */
  @Test
  public void testDihedralAngleOfDegenerateAtomsIsZero() {
    float[][][] degenerate = {
        // a, b and c are collinear.
        {{0.0f, 0.0f, -1.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {1.0f, 0.0f, 1.0f}},
        // b, c and d are collinear.
        {{1.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, 2.0f}},
        // b and c are the same point.
        {{1.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}},
        // a and b are the same point.
        {{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {1.0f, 0.0f, 1.0f}},
        // c and d are the same point.
        {{1.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, 1.0f}},
        // a, b and c are collinear, with a negative zero cosine, which atan2 would turn into pi.
        {{-1.0f, 0.0f, 1.0f}, {-1.0f, 1.0f, 0.0f}, {-1.0f, -1.0f, 2.0f}, {0.0f, 2.0f, 1.0f}},
        // a, b and c are collinear (a is c), with a negative zero cosine.
        {{1.0f, 1.0f, -1.0f}, {-1.0f, -1.0f, 2.0f}, {1.0f, 1.0f, -1.0f}, {1.0f, 0.0f, 0.0f}},
        // b, c and d are collinear, with a negative zero cosine.
        {{0.0f, -1.0f, 2.0f}, {1.0f, 2.0f, 1.0f}, {1.0f, 0.0f, 1.0f}, {1.0f, -1.0f, 1.0f}},
        // b, c and d are collinear (d is b), with a negative zero cosine.
        {{1.0f, -1.0f, 0.0f}, {0.0f, 0.0f, 2.0f}, {-1.0f, 2.0f, 1.0f}, {0.0f, 0.0f, 2.0f}},
        // Both sets of three atoms are collinear (a, c and d are the same point), with a negative zero cosine.
        {{1.0f, -1.0f, 1.0f}, {1.0f, 0.0f, -1.0f}, {1.0f, -1.0f, 1.0f}, {1.0f, -1.0f, 1.0f}}
    };
    for (float[][] p : degenerate) {
      assertEquals(0.0f, dihedralAngle(p[0], p[1], p[2], p[3]), 0.0f);
    }
  }

  /** Four points with the dihedral angle theta, in a random orientation. */
  private static float[][] pointsWithDihedral(double theta, Random random) {
    float[] b = scale(randomVector(random), 1.5f);
    float[] c = add(b, scale(normalize(randomVector(random)), 1.2f + random.nextFloat()));
    float[] axis = normalize(sub(c, b));
    // A unit vector perpendicular to the axis: the direction of both a and d, before d is rotated.
    float[] v = randomVector(random);
    float[] perpendicular = normalize(sub(v, scale(axis, dot(axis, v))));
    float[] a = add(b, add(scale(perpendicular, 1.5f), scale(axis, -0.3f)));
    float[] d = add(c, add(rotate(scale(perpendicular, 1.4f), axis, (float) theta), scale(axis, 0.4f)));
    return new float[][] {a, b, c, d};
  }

  /** The dihedral angle from the exact vector products of four points of floats. */
  private static double exactDihedral(float[] a, float[] b, float[] c, float[] d) {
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

  private static BigDecimal[] difference(float[] p, float[] q) {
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

  private static float[] mirror(float[] v) {
    return new float[] {v[0], v[1], -v[2]};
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
      float[] u = normalize(randomVector(random));
      float[] v = normalize(X(u, randomVector(random)));
      float[][] p = new float[4][];
      for (int j = 0; j < 4; j++) {
        p[j] = add(scale(u, 4.0f * random.nextFloat() - 2.0f), scale(v, 4.0f * random.nextFloat() - 2.0f));
      }
      float angle = dihedralAngle(p[0], p[1], p[2], p[3]);
      assertFalse("A planar dihedral should not be NaN.", Float.isNaN(angle));
      // A planar dihedral is 0 or pi; single precision knows it to about 1e-3.
      assertEquals("A planar dihedral is 0 or pi.", 0.0, Math.min(abs(angle), PI - abs(angle)), 1.0e-3);
    }
  }

  /** Rotating d about the axis from b to c by theta (right-hand rule) changes the dihedral by theta. */
  @Test
  public void testDihedralAngleFollowsRotation() {
    Random random = new Random(26);
    for (int i = 0; i < 200; i++) {
      float[] a = randomVector(random);
      float[] b = randomVector(random);
      float[] c = randomVector(random);
      float[] d = randomVector(random);
      float theta = (2.0f * random.nextFloat() - 1.0f) * (float) PI * 0.99f;
      float[] axis = normalize(sub(c, b));
      float[] rotated = add(c, rotate(sub(d, c), axis, theta));
      double expected = dihedralAngle(a, b, c, d) + theta;
      double angle = dihedralAngle(a, b, c, rotated);
      // The cosine is known to about 1e-5; where the sine is not small the sign must also agree.
      assertEquals(cos(expected), cos(angle), 1.0e-4);
      if (abs(sin(expected)) > 0.05) {
        assertEquals("The sign of the dihedral", Math.signum(sin(expected)), Math.signum(sin(angle)), 0.0);
      }
    }
  }

  private static float[] randomVector(Random random) {
    return new float[] {4.0f * random.nextFloat() - 2.0f, 4.0f * random.nextFloat() - 2.0f, 4.0f * random.nextFloat() - 2.0f};
  }

  /** Rodrigues' rotation of v about the unit vector k by theta. */
  private static float[] rotate(float[] v, float[] k, float theta) {
    float c = (float) cos(theta);
    float s = (float) sin(theta);
    return add(add(scale(v, c), scale(X(k, v), s)), scale(k, dot(k, v) * (1.0f - c)));
  }

  @Test
  public void testToString() {
    assertEquals("Vector ( 1.00000 2.00000 3.00000 )", FloatMath.toString(a()));
    assertEquals("                x = [       1.00000000       2.00000000       3.00000000 ]", FloatMath.toString(a(), "x"));
    assertEquals("A null label is replaced by v.", "                v = [       1.00000000       2.00000000       3.00000000 ]", FloatMath.toString(a(), null));
    assertNull("A null vector has no description.", FloatMath.toString(null, "x"));
  }

  @Test
  public void testResultsAreNewArrays() {
    float[] a = a();
    float[] b = b();
    assertNotSame(a, add(a, b));
    assertNotSame(b, sub(a, b));
    assertNotSame(a, scale(a, 1.0f));
    assertNotSame(a, normalize(a));
    assertNotSame(a, square(a));
    assertNotSame(a, X(a, b));
    assertNotSame(a, fma(a, 1.0f, b));
  }
}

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

import static java.lang.Math.PI;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotSame;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.Locale;
import java.util.Random;
import org.apache.commons.math3.complex.Complex;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link ComplexNumber}. The transcendental functions are checked against 50 digit
 * reference values, the algebra against hand-worked results and the independent commons-math3
 * implementation, and the extreme magnitudes against results known by scaling.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ComplexNumberTest extends FFXTest {

  private static final double TOL = 2.0e-15;

  @Before
  public void setUp() {
    Locale.setDefault(Locale.US);
  }

  @After
  public void tearDown() {
    Locale.setDefault(Locale.US);
  }

  private static void assertComplex(String message, double re, double im, ComplexNumber actual, double relTol) {
    double scale = Math.max(Math.hypot(re, im), Double.MIN_NORMAL);
    assertEquals(message + " real part", re, actual.re(), relTol * scale);
    assertEquals(message + " imaginary part", im, actual.im(), relTol * scale);
  }

  private static void assertExact(String message, double re, double im, ComplexNumber actual) {
    assertEquals(message + " real part", re, actual.re(), 0.0);
    assertEquals(message + " imaginary part", im, actual.im(), 0.0);
  }

  @Test
  public void testConstructorsAndAccessors() {
    ComplexNumber zero = new ComplexNumber();
    assertExact("default", 0.0, 0.0, zero);
    ComplexNumber z = new ComplexNumber(1.5, -2.5);
    assertEquals(1.5, z.re(), 0.0);
    assertEquals(-2.5, z.im(), 0.0);
    z.re(4.0);
    z.im(5.0);
    assertExact("set", 4.0, 5.0, z);
    ComplexNumber copy = new ComplexNumber();
    copy.copy(z);
    assertExact("copy", 4.0, 5.0, copy);
    // A copy is independent of the original.
    z.re(-1.0);
    assertExact("copy is independent", 4.0, 5.0, copy);
    // copy(this) is harmless.
    copy.copy(copy);
    assertExact("self copy", 4.0, 5.0, copy);
  }

  @Test
  public void testAddSubtractMultiplyByHand() {
    ComplexNumber a = new ComplexNumber(1.0, 2.0);
    ComplexNumber b = new ComplexNumber(3.0, -4.0);
    assertExact("a + b", 4.0, -2.0, a.plus(b));
    assertExact("a - b", -2.0, 6.0, a.minus(b));
    // (1 + 2i)(3 - 4i) = 3 - 4i + 6i - 8i^2 = 11 + 2i.
    assertExact("a * b", 11.0, 2.0, a.times(b));
    assertExact("b * a", 11.0, 2.0, b.times(a));
    assertExact("a * 2.5", 2.5, 5.0, a.times(2.5));
    assertExact("a * -1", -1.0, -2.0, a.times(-1.0));
    assertExact("conjugate", 1.0, -2.0, a.conjugate());
    // i * i = -1.
    ComplexNumber i = new ComplexNumber(0.0, 1.0);
    assertExact("i^2", -1.0, 0.0, i.times(i));
    // z * conjugate(z) = |z|^2.
    assertExact("a conj(a)", 5.0, 0.0, a.times(a.conjugate()));
    // The operands are not modified.
    assertExact("a", 1.0, 2.0, a);
    assertExact("b", 3.0, -4.0, b);
    assertNotSame(a, a.conjugate());
    assertNotSame(a, a.times(1.0));
  }

  @Test
  public void testInPlaceOperationsMatchTheOthers() {
    Random random = new Random(1);
    for (int n = 0; n < 1000; n++) {
      ComplexNumber a = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      ComplexNumber b = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      double alpha = random.nextGaussian();
      double shift = 10.0 * random.nextGaussian();

      ComplexNumber x = new ComplexNumber();
      x.copy(a);
      x.plusIP(b);
      ComplexNumber expected = a.plus(b);
      assertExact("plusIP", expected.re(), expected.im(), x);

      x.copy(a);
      x.minusIP(b);
      expected = a.minus(b);
      assertExact("minusIP", expected.re(), expected.im(), x);

      x.copy(a);
      x.timesIP(b);
      expected = a.times(b);
      assertExact("timesIP", expected.re(), expected.im(), x);

      x.copy(a);
      x.timesIP(alpha);
      expected = a.times(alpha);
      assertExact("timesIP(double)", expected.re(), expected.im(), x);

      x.copy(a);
      x.conjugateIP();
      expected = a.conjugate();
      assertExact("conjugateIP", expected.re(), expected.im(), x);

      x.copy(a);
      x.reciprocalIP();
      expected = a.reciprocal();
      assertExact("reciprocalIP", expected.re(), expected.im(), x);

      x.copy(a);
      x.phaseShiftIP(shift);
      expected = a.phaseShift(shift);
      assertComplex("phaseShiftIP", expected.re(), expected.im(), x, 1.0e-15);
    }
  }

  /** The in-place operations must read both parts of this before writing either. */
  @Test
  public void testInPlaceOperationsWithTheSameObject() {
    ComplexNumber x = new ComplexNumber(1.0, 2.0);
    // (1 + 2i)^2 = 1 + 4i - 4 = -3 + 4i.
    x.timesIP(x);
    assertExact("x * x", -3.0, 4.0, x);
    x = new ComplexNumber(1.0, 2.0);
    x.plusIP(x);
    assertExact("x + x", 2.0, 4.0, x);
    x = new ComplexNumber(1.0, 2.0);
    x.minusIP(x);
    assertExact("x - x", 0.0, 0.0, x);
    // The other in-place methods that take a complex number, with a different object, leave it alone.
    ComplexNumber b = new ComplexNumber(5.0, 6.0);
    x = new ComplexNumber(1.0, 2.0);
    x.timesIP(b);
    x.plusIP(b);
    x.minusIP(b);
    assertExact("b", 5.0, 6.0, b);
  }

  @Test
  public void testDivision() {
    // (1 + 2i)/(3 - 4i) = (1 + 2i)(3 + 4i)/25 = (-5 + 10i)/25.
    assertComplex("a / b", -0.2, 0.4, new ComplexNumber(1.0, 2.0).divides(new ComplexNumber(3.0, -4.0)), TOL);
    // Cases with a larger imaginary part in the denominator, where the other branch applies.
    assertComplex("0.3-1.7i / -2.2+0.4i", -0.26799999999999996, 0.724,
        new ComplexNumber(0.3, -1.7).divides(new ComplexNumber(-2.2, 0.4)), TOL);
    assertComplex("5+i / 0.1-9i", -0.10492531786199234, 0.5567213924206889,
        new ComplexNumber(5.0, 1.0).divides(new ComplexNumber(0.1, -9.0)), TOL);
    // Division by a real, and by an imaginary number.
    assertComplex("by 2", 0.5, 1.5, new ComplexNumber(1.0, 3.0).divides(new ComplexNumber(2.0, 0.0)), TOL);
    assertComplex("by 2i", 1.5, -0.5, new ComplexNumber(1.0, 3.0).divides(new ComplexNumber(0.0, 2.0)), TOL);
    // x / x = 1, and (a * b) / b = a.
    Random random = new Random(2);
    for (int n = 0; n < 2000; n++) {
      double scale = Math.pow(10.0, 6.0 * random.nextDouble() - 3.0);
      ComplexNumber a = new ComplexNumber(scale * random.nextGaussian(), scale * random.nextGaussian());
      ComplexNumber b = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      assertComplex("x / x", 1.0, 0.0, a.divides(a), TOL);
      ComplexNumber back = a.times(b).divides(b);
      assertComplex("(a b) / b", a.re(), a.im(), back, 1.0e-14);
    }
  }

  @Test
  public void testReciprocal() {
    // 1/(3 - 4i) = (3 + 4i)/25.
    ComplexNumber r = new ComplexNumber(3.0, -4.0).reciprocal();
    assertComplex("1/(3-4i)", 0.12, 0.16, r, TOL);
    assertComplex("1/i", 0.0, -1.0, new ComplexNumber(0.0, 1.0).reciprocal(), TOL);
    assertComplex("1/2", 0.5, 0.0, new ComplexNumber(2.0, 0.0).reciprocal(), TOL);
    // The other branch, where the imaginary part is larger.
    assertComplex("1/(1+4i)", 1.0 / 17.0, -4.0 / 17.0, new ComplexNumber(1.0, 4.0).reciprocal(), TOL);
    Random random = new Random(3);
    for (int n = 0; n < 2000; n++) {
      ComplexNumber a = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      assertComplex("a * (1/a)", 1.0, 0.0, a.times(a.reciprocal()), 1.0e-15);
      ComplexNumber q = new ComplexNumber(1.0, 0.0).divides(a);
      assertComplex("1/a", q.re(), q.im(), a.reciprocal(), 1.0e-15);
    }
  }

  /** The naive formulas square the parts, which overflows beyond 1e154 and underflows below 1e-154. */
  @Test
  public void testDivisionAndReciprocalOfExtremeMagnitudes() {
    ComplexNumber big = new ComplexNumber(1.0e200, 1.0e200);
    assertComplex("big / big", 1.0, 0.0, big.divides(big), TOL);
    ComplexNumber small = new ComplexNumber(1.0e-200, 2.0e-200);
    assertComplex("small / small", 1.0, 0.0, small.divides(small), TOL);
    // (1 + 2i)/(3 + 4i) = (11 + 2i)/25 = 0.44 + 0.08i at any scale.
    assertComplex("1e300", 0.44, 0.08, new ComplexNumber(1.0e300, 2.0e300).divides(new ComplexNumber(3.0e300, 4.0e300)), TOL);
    assertComplex("1e-300", 0.44, 0.08, new ComplexNumber(1.0e-300, 2.0e-300).divides(new ComplexNumber(3.0e-300, 4.0e-300)), TOL);
    // Mixed scales.
    assertComplex("mixed", 1.0e-300, 2.0e-300, new ComplexNumber(1.0e-100, 2.0e-100).divides(new ComplexNumber(1.0e200, 0.0)), TOL);

    // 1/(1e-200 + 2e-200i) = (1 - 2i)/(5e-200) = 2e199 - 4e199i.
    ComplexNumber r = small.reciprocal();
    assertEquals(2.0e199, r.re(), TOL * 2.0e199);
    assertEquals(-4.0e199, r.im(), TOL * 4.0e199);
    // 1/(1e200 + 1e200i) = (1 - i)/(2e200) = 5e-201 - 5e-201i.
    r = big.reciprocal();
    assertEquals(5.0e-201, r.re(), TOL * 5.0e-201);
    assertEquals(-5.0e-201, r.im(), TOL * 5.0e-201);
    // And the in-place version.
    ComplexNumber x = new ComplexNumber(1.0e-200, 2.0e-200);
    x.reciprocalIP();
    assertEquals(2.0e199, x.re(), TOL * 2.0e199);
    assertEquals(-4.0e199, x.im(), TOL * 4.0e199);
    x = new ComplexNumber(1.0e200, 1.0e200);
    x.reciprocalIP();
    assertEquals(5.0e-201, x.re(), TOL * 5.0e-201);
    assertEquals(-5.0e-201, x.im(), TOL * 5.0e-201);
    // One part huge and the other tiny: scaling by the ratio of the smaller to the larger part never overflows,
    // but scaling by the ratio of the larger to the smaller part (the wrong branch) is 1e400, which is infinite.
    // (1 + 2i)/(1e-200 + 1e200i) = (1 + 2i)/(1e200 i) = (2 - i)/1e200.
    ComplexNumber q = new ComplexNumber(1.0, 2.0).divides(new ComplexNumber(1.0e-200, 1.0e200));
    assertEquals(2.0e-200, q.re(), TOL * 2.0e-200);
    assertEquals(-1.0e-200, q.im(), TOL * 1.0e-200);
    // (1 + 2i)/(1e200 + 1e-200i) = (1 + 2i)/1e200.
    q = new ComplexNumber(1.0, 2.0).divides(new ComplexNumber(1.0e200, 1.0e-200));
    assertEquals(1.0e-200, q.re(), TOL * 1.0e-200);
    assertEquals(2.0e-200, q.im(), TOL * 2.0e-200);
    // 1/(1e-200 + 1e200i) = -i/1e200, and 1/(1e200 + 1e-200i) = 1e-200.
    r = new ComplexNumber(1.0e-200, 1.0e200).reciprocal();
    assertEquals(0.0, r.re(), 1.0e-300);
    assertEquals(-1.0e-200, r.im(), TOL * 1.0e-200);
    r = new ComplexNumber(1.0e200, 1.0e-200).reciprocal();
    assertEquals(1.0e-200, r.re(), TOL * 1.0e-200);
    assertEquals(0.0, r.im(), 1.0e-300);
    x = new ComplexNumber(1.0e-200, 1.0e200);
    x.reciprocalIP();
    assertEquals(0.0, x.re(), 1.0e-300);
    assertEquals(-1.0e-200, x.im(), TOL * 1.0e-200);
    x = new ComplexNumber(1.0e200, 1.0e-200);
    x.reciprocalIP();
    assertEquals(1.0e-200, x.re(), TOL * 1.0e-200);
    assertEquals(0.0, x.im(), 1.0e-300);
    // The magnitude of a number too big to square.
    assertEquals(5.0e200, new ComplexNumber(3.0e200, 4.0e200).abs(), TOL * 5.0e200);
    assertEquals(5.0e-200, new ComplexNumber(3.0e-200, 4.0e-200).abs(), TOL * 5.0e-200);
  }

  @Test
  public void testDivisionByZero() {
    ComplexNumber q = new ComplexNumber(1.0, 2.0).divides(new ComplexNumber());
    assertTrue(Double.isNaN(q.re()) || Double.isInfinite(q.re()));
    assertTrue(Double.isNaN(q.im()) || Double.isInfinite(q.im()));
    ComplexNumber r = new ComplexNumber().reciprocal();
    assertTrue(Double.isNaN(r.re()) || Double.isInfinite(r.re()));
    assertTrue(Double.isNaN(r.im()) || Double.isInfinite(r.im()));
  }

  @Test
  public void testAbsAndPhase() {
    assertEquals(5.0, new ComplexNumber(3.0, 4.0).abs(), 0.0);
    assertEquals(5.0, new ComplexNumber(-3.0, -4.0).abs(), 0.0);
    assertEquals(0.0, new ComplexNumber().abs(), 0.0);
    assertEquals(0.0, new ComplexNumber(1.0, 0.0).phase(), 0.0);
    assertEquals(PI / 2.0, new ComplexNumber(0.0, 1.0).phase(), 1.0e-16);
    assertEquals(-PI / 2.0, new ComplexNumber(0.0, -1.0).phase(), 1.0e-16);
    assertEquals(PI / 4.0, new ComplexNumber(2.0, 2.0).phase(), 1.0e-16);
    assertEquals(-3.0 * PI / 4.0, new ComplexNumber(-2.0, -2.0).phase(), 1.0e-16);
    // The negative real axis is +PI from above and -PI from below.
    assertEquals(PI, new ComplexNumber(-1.0, 0.0).phase(), 0.0);
    assertEquals(-PI, new ComplexNumber(-1.0, -0.0).phase(), 0.0);
    assertEquals(0.0, new ComplexNumber().phase(), 0.0);
    // z = |z| exp(i phase).
    Random random = new Random(4);
    for (int n = 0; n < 1000; n++) {
      ComplexNumber z = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      double r = z.abs();
      double phi = z.phase();
      assertTrue(phi > -PI - 1.0e-15 && phi <= PI);
      assertEquals(z.re(), r * Math.cos(phi), 1.0e-14);
      assertEquals(z.im(), r * Math.sin(phi), 1.0e-14);
    }
  }

  @Test
  public void testPhaseShift() {
    ComplexNumber one = new ComplexNumber(1.0, 0.0);
    assertComplex("shift by pi/2", 0.0, 1.0, one.phaseShift(PI / 2.0), 1.0e-15);
    assertComplex("shift by pi", -1.0, 0.0, one.phaseShift(PI), 1.0e-15);
    assertComplex("shift by 2 pi", 1.0, 0.0, one.phaseShift(2.0 * PI), 1.0e-15);
    assertComplex("static", 0.0, 1.0, ComplexNumber.phaseShift(one, PI / 2.0), 1.0e-15);
    // (1 + i) exp(i pi/2) = i - 1.
    assertComplex("(1+i) shifted", -1.0, 1.0, new ComplexNumber(1.0, 1.0).phaseShift(PI / 2.0), 1.0e-15);
    ComplexNumber x = new ComplexNumber(1.0, 1.0);
    x.phaseShiftIP(PI / 2.0);
    assertComplex("in place", -1.0, 1.0, x, 1.0e-15);
    // The magnitude is unchanged, and the phase increases by the shift.
    Random random = new Random(5);
    for (int n = 0; n < 1000; n++) {
      ComplexNumber z = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      double s = 4.0 * random.nextDouble() - 2.0;
      ComplexNumber shifted = z.phaseShift(s);
      assertEquals(z.abs(), shifted.abs(), 1.0e-14);
      double dphi = shifted.phase() - z.phase() - s;
      assertEquals(0.0, dphi - 2.0 * PI * Math.rint(dphi / (2.0 * PI)), 1.0e-13);
      // Shifting back restores the number.
      ComplexNumber back = shifted.phaseShift(-s);
      assertComplex("back", z.re(), z.im(), back, 1.0e-14);
      // The input is not modified by the shift that returns a new number.
      assertTrue(shifted != z);
    }
    // The instance, static and in place forms agree.
    ComplexNumber z = new ComplexNumber(0.3, -1.2);
    ComplexNumber a = z.phaseShift(0.7);
    ComplexNumber b = ComplexNumber.phaseShift(z, 0.7);
    ComplexNumber c = new ComplexNumber();
    c.copy(z);
    c.phaseShiftIP(0.7);
    assertExact("static", a.re(), a.im(), b);
    assertComplex("in place", a.re(), a.im(), c, 1.0e-15);
    assertExact("z", 0.3, -1.2, z);
  }

  @Test
  public void testExp() {
    // Euler's formula: exp(i pi) = -1, exp(i pi/2) = i.
    assertComplex("exp(i pi)", -1.0, 0.0, new ComplexNumber(0.0, PI).exp(), 1.0e-15);
    assertComplex("exp(i pi/2)", 0.0, 1.0, new ComplexNumber(0.0, PI / 2.0).exp(), 1.0e-15);
    assertComplex("exp(0)", 1.0, 0.0, new ComplexNumber().exp(), 0.0);
    assertComplex("exp(1)", Math.E, 0.0, new ComplexNumber(1.0, 0.0).exp(), 1.0e-15);
    assertComplex("exp(ln2 + i pi/2)", 0.0, 2.0, new ComplexNumber(Math.log(2.0), PI / 2.0).exp(), 1.0e-15);
    double[][] reference = {
        {0.3, 0.2, 1.3229515021098723, 0.26817554596894383},
        {-1.7, 2.5, -0.14635573896046308, 0.10933100033230682},
        {2.0, -3.0, -7.315110094901103, -1.0427436562359045},
        {10.0, 1.0, 11900.950259059775, 18534.631864193456}};
    for (double[] r : reference) {
      assertComplex("exp(" + r[0] + ", " + r[1] + ")", r[2], r[3], new ComplexNumber(r[0], r[1]).exp(), TOL);
    }
    // exp(a + b) = exp(a) exp(b).
    Random random = new Random(6);
    for (int n = 0; n < 500; n++) {
      ComplexNumber a = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      ComplexNumber b = new ComplexNumber(random.nextGaussian(), random.nextGaussian());
      ComplexNumber lhs = a.plus(b).exp();
      ComplexNumber rhs = a.exp().times(b.exp());
      assertComplex("exp(a+b)", lhs.re(), lhs.im(), rhs, 1.0e-14);
      // The magnitude is exp(re).
      assertEquals(Math.exp(a.re()), a.exp().abs(), 1.0e-14 * Math.exp(a.re()));
    }
  }

  @Test
  public void testSinAndCos() {
    double[][] sin = {
        {0.3, 0.2, 0.30145033842891145, 0.19234362980219283},
        {-1.7, 2.5, -6.081175684490357, -0.7795355367440885},
        {2.0, -3.0, 9.15449914691143, 4.168906959966565},
        {1.0e-5, 1.0e-5, 1.0000000000333334e-05, 9.999999999666668e-06}};
    for (double[] r : sin) {
      assertComplex("sin(" + r[0] + ", " + r[1] + ")", r[2], r[3], new ComplexNumber(r[0], r[1]).sin(), TOL);
    }
    double[][] cos = {
        {0.3, 0.2, 0.9745069929868755, -0.05949885707931209},
        {-1.7, 2.5, -0.7901117368810335, 5.999774879888997},
        {2.0, -3.0, -4.189625690968807, 9.109227893755337},
        {1.0e-5, 1.0e-5, 1.0, -1.0000000000000002e-10}};
    for (double[] r : cos) {
      assertComplex("cos(" + r[0] + ", " + r[1] + ")", r[2], r[3], new ComplexNumber(r[0], r[1]).cos(), TOL);
    }
    // On the real axis they are the real functions; on the imaginary axis sin(iy) = i sinh(y) and cos(iy) = cosh(y).
    assertComplex("sin(1)", Math.sin(1.0), 0.0, new ComplexNumber(1.0, 0.0).sin(), TOL);
    assertComplex("cos(1)", Math.cos(1.0), 0.0, new ComplexNumber(1.0, 0.0).cos(), TOL);
    assertComplex("sin(2i)", 0.0, Math.sinh(2.0), new ComplexNumber(0.0, 2.0).sin(), TOL);
    assertComplex("cos(2i)", Math.cosh(2.0), 0.0, new ComplexNumber(0.0, 2.0).cos(), TOL);
    // sin^2 + cos^2 = 1.
    Random random = new Random(7);
    for (int n = 0; n < 500; n++) {
      ComplexNumber z = new ComplexNumber(3.0 * random.nextGaussian(), 2.0 * random.nextGaussian());
      ComplexNumber s = z.sin();
      ComplexNumber c = z.cos();
      ComplexNumber sum = s.times(s).plus(c.times(c));
      double scale = 1.0 + s.abs() * s.abs() + c.abs() * c.abs();
      assertEquals(1.0, sum.re(), 1.0e-15 * scale);
      assertEquals(0.0, sum.im(), 1.0e-15 * scale);
    }
  }

  @Test
  public void testTan() {
    double[][] reference = {
        {0.3, 0.2, 0.29618134067838103, 0.21545877307378405},
        {1.0, -0.5, 0.806877412163085, -1.0428307283443612},
        {1.5717963267948964, 0.001, -499.9996666667111, 500.00033333346346},
        {-2.1, 3.0, 0.004331341269009217, 1.0024240584391213},
        {0.7, 25.0, 3.8013720337826527e-22, 1.0},
        {0.7, -25.0, 3.8013720337826527e-22, -1.0},
        {0.7, 30.0, 1.7258202333480664e-26, 1.0},
        {1.2345, 10.0, 2.568263690932791e-09, 1.000000003224506},
        {0.5, -20.5, 2.6302400299968687e-18, -1.0},
        {1.5707963267948966, 0.0, 1.633123935319537e+16, 0.0}};
    for (double[] r : reference) {
      ComplexNumber t = new ComplexNumber(r[0], r[1]).tan();
      if (Math.abs(r[1]) > 20.0) {
        // The closed form for a large imaginary part has full relative accuracy in each part, even the tiny real one.
        assertEquals("tan(" + r[0] + ", " + r[1] + ") real", r[2], t.re(), 1.0e-14 * Math.abs(r[2]));
        assertEquals("tan(" + r[0] + ", " + r[1] + ") imaginary", r[3], t.im(), 1.0e-14 * Math.abs(r[3]));
      } else {
        // A sin/cos quotient is accurate to about an ulp of the magnitude of the number.
        assertComplex("tan(" + r[0] + ", " + r[1] + ")", r[2], r[3], t, 1.0e-14);
      }
    }
    // On the imaginary axis tan(iy) = i tanh(y).
    for (double y : new double[] {-3.0, -0.5, 0.0, 0.25, 1.0, 5.0, 19.0}) {
      assertComplex("tan(i " + y + ")", 0.0, Math.tanh(y), new ComplexNumber(0.0, y).tan(), 1.0e-14);
    }
    // On the real axis it is the real tangent.
    assertComplex("tan(0.5)", Math.tan(0.5), 0.0, new ComplexNumber(0.5, 0.0).tan(), 1.0e-14);
  }

  /** Beyond |im| = 355 cosh and sinh overflow, so sin/cos is infinity/infinity; the limit is +/- i. */
  @Test
  public void testTanOfLargeImaginaryParts() {
    for (double y : new double[] {40.0, 100.0, 400.0, 710.0, 800.0, 1.0e5, 1.0e300}) {
      ComplexNumber up = new ComplexNumber(0.7, y).tan();
      assertEquals("tan(0.7 + " + y + "i) real", 0.0, up.re(), 1.0e-15);
      assertEquals("tan(0.7 + " + y + "i) imaginary", 1.0, up.im(), 0.0);
      ComplexNumber down = new ComplexNumber(0.7, -y).tan();
      assertEquals("tan(0.7 - " + y + "i) real", 0.0, down.re(), 1.0e-15);
      assertEquals("tan(0.7 - " + y + "i) imaginary", -1.0, down.im(), 0.0);
      // A real part with either sign gives the same limit.
      assertEquals(1.0, new ComplexNumber(-2.0, y).tan().im(), 0.0);
      assertEquals(-1.0, new ComplexNumber(-2.0, -y).tan().im(), 0.0);
    }
    ComplexNumber huge = new ComplexNumber(0.7, Double.POSITIVE_INFINITY).tan();
    assertEquals(1.0, huge.im(), 0.0);
    assertEquals(0.0, huge.re(), 0.0);
    // At 25 the real part is 3.8e-22, not 0.
    assertEquals(3.8013720337826527e-22, new ComplexNumber(0.7, 25.0).tan().re(), 1.0e-14 * 3.8013720337826527e-22);
    assertTrue(new ComplexNumber(0.7, 25.0).tan().re() > 0.0);
  }

  @Test
  public void testTanIsSinOverCos() {
    Random random = new Random(8);
    for (int n = 0; n < 500; n++) {
      ComplexNumber z = new ComplexNumber(2.0 * random.nextGaussian(), 3.0 * random.nextGaussian());
      ComplexNumber expected = z.sin().divides(z.cos());
      assertComplex("tan", expected.re(), expected.im(), z.tan(), 1.0e-13);
    }
  }

  @Test
  public void testToString() {
    assertEquals("1.5", new ComplexNumber(1.5, 0.0).toString());
    assertEquals("2.0i", new ComplexNumber(0.0, 2.0).toString());
    assertEquals("1.0 - 2.0i", new ComplexNumber(1.0, -2.0).toString());
    assertEquals("1.0 + 2.0i", new ComplexNumber(1.0, 2.0).toString());
    assertEquals("-2.0i", new ComplexNumber(0.0, -2.0).toString());
    assertEquals("0.0", new ComplexNumber().toString());
    assertEquals("-3.0 + 0.5i", new ComplexNumber(-3.0, 0.5).toString());
  }

  /** The operations against the independent commons-math3 implementation. */
  @Test
  public void testAgainstCommonsMath() {
    Random random = new Random(9);
    for (int n = 0; n < 20000; n++) {
      double scale = Math.pow(10.0, 4.0 * random.nextDouble() - 2.0);
      double ar = scale * random.nextGaussian();
      double ai = scale * random.nextGaussian();
      double br = random.nextGaussian();
      double bi = random.nextGaussian();
      ComplexNumber a = new ComplexNumber(ar, ai);
      ComplexNumber b = new ComplexNumber(br, bi);
      Complex ca = new Complex(ar, ai);
      Complex cb = new Complex(br, bi);
      check("plus", ca.add(cb), a.plus(b), 1.0e-15);
      check("minus", ca.subtract(cb), a.minus(b), 1.0e-15);
      check("times", ca.multiply(cb), a.times(b), 1.0e-15);
      check("divides", ca.divide(cb), a.divides(b), 2.0e-15);
      check("reciprocal", cb.reciprocal(), b.reciprocal(), 2.0e-15);
      check("conjugate", ca.conjugate(), a.conjugate(), 0.0);
      assertEquals("abs", ca.abs(), a.abs(), 2.0e-15 * ca.abs());
      if (Math.abs(ar) < 30.0) {
        check("exp", ca.exp(), a.exp(), 2.0e-15);
      }
      if (Math.abs(ai) < 30.0) {
        check("sin", ca.sin(), a.sin(), 4.0e-15);
        check("cos", ca.cos(), a.cos(), 4.0e-15);
      }
    }
  }

  private static void check(String name, Complex expected, ComplexNumber actual, double relTol) {
    double scale = Math.max(expected.abs(), Double.MIN_NORMAL);
    assertEquals(name + " real part", expected.getReal(), actual.re(), relTol * scale);
    assertEquals(name + " imaginary part", expected.getImaginary(), actual.im(), relTol * scale);
  }
}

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

import static org.apache.commons.math3.util.FastMath.atan2;
import static org.apache.commons.math3.util.FastMath.cosh;
import static org.apache.commons.math3.util.FastMath.hypot;
import static org.apache.commons.math3.util.FastMath.sinh;

import org.apache.commons.math3.util.FastMath;

/**
 * A mutable complex number. Methods that end in "IP" change this number in place, and the others
 * return a new ComplexNumber and leave this one (and any argument) unchanged.
 *
 * @author Timothy D. Fenn
 * @since 1.0
 */
public class ComplexNumber {

  private double re;
  private double im;

  /**
   * Constructs the complex number 0 + 0i.
   */
  public ComplexNumber() {
  }

  /**
   * Constructs the complex number real + imag i.
   *
   * @param real The real part.
   * @param imag The imaginary part.
   */
  public ComplexNumber(double real, double imag) {
    re = real;
    im = imag;
  }

  /**
   * Static version of phaseShift.
   *
   * @param a The complex number to shift.
   * @param s The phase shift in radians.
   * @return A new complex number a * exp(i s).
   */
  public static ComplexNumber phaseShift(ComplexNumber a, double s) {
    ComplexNumber sc = new ComplexNumber(FastMath.cos(s), FastMath.sin(s));
    return a.times(sc);
  }

  /**
   * The magnitude (modulus), which does not overflow or underflow for large or small parts.
   *
   * @return The magnitude of this number.
   */
  public double abs() {
    return hypot(re, im);
  }

  /**
   * Return a new Complex object whose value is the conjugate of this.
   *
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber conjugate() {
    return new ComplexNumber(re, -im);
  }

  /**
   * Replace this number with its conjugate.
   */
  public void conjugateIP() {
    this.im = -this.im;
  }

  /**
   * Set this number to the value of b.
   *
   * @param b The complex number to copy.
   */
  public void copy(ComplexNumber b) {
    ComplexNumber a = this;
    a.re = b.re;
    a.im = b.im;
  }

  /**
   * Return a new Complex object whose value is the complex cosine of this.
   *
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber cos() {
    return new ComplexNumber(FastMath.cos(re) * cosh(im), -FastMath.sin(re) * sinh(im));
  }

  /**
   * Return a / b, which is NaN + NaNi if b is zero.
   *
   * <p>This uses Smith's algorithm, which divides by the larger of the real and imaginary parts of
   * b rather than forming the squared magnitude of b, so it does not overflow or underflow for
   * numbers with a magnitude beyond about 1e154 or below 1e-154.
   *
   * @param b The divisor.
   * @return A new complex number this / b.
   */
  public ComplexNumber divides(ComplexNumber b) {
    ComplexNumber a = this;
    if (FastMath.abs(b.re) >= FastMath.abs(b.im)) {
      var r = b.im / b.re;
      var den = b.re + b.im * r;
      return new ComplexNumber((a.re + a.im * r) / den, (a.im - a.re * r) / den);
    }
    var r = b.re / b.im;
    var den = b.re * r + b.im;
    return new ComplexNumber((a.re * r + a.im) / den, (a.im * r - a.re) / den);
  }

  /**
   * Return a new Complex object whose value is the complex exponential of this.
   *
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber exp() {
    var scale = FastMath.exp(re);
    return new ComplexNumber(scale * FastMath.cos(im), scale * FastMath.sin(im));
  }

  /**
   * The imaginary part.
   *
   * @return The imaginary part.
   */
  public double im() {
    return im;
  }

  /**
   * Set the imaginary part.
   *
   * @param im The new imaginary part.
   */
  public void im(double im) {
    this.im = im;
  }

  /**
   * Return a new Complex object whose value is (this - b).
   *
   * @param b a {@link ComplexNumber} object.
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber minus(ComplexNumber b) {
    ComplexNumber a = this;
    var real = a.re - b.re;
    var imag = a.im - b.im;
    return new ComplexNumber(real, imag);
  }

  /**
   * Replace this number with (this - b).
   *
   * @param b The number to subtract.
   */
  public void minusIP(ComplexNumber b) {
    ComplexNumber a = this;
    a.re -= b.re;
    a.im -= b.im;
  }

  /**
   * The phase (argument) of this number.
   *
   * @return The phase in radians, in the range -pi to pi (0 for zero).
   */
  public double phase() {
    return atan2(im, re);
  }

  /**
   * Shift the phase of this number.
   *
   * @param s The phase shift in radians.
   * @return A new complex number this * exp(i s).
   */
  public ComplexNumber phaseShift(double s) {
    ComplexNumber sc = new ComplexNumber(FastMath.cos(s), FastMath.sin(s));
    return this.times(sc);
  }

  /**
   * Replace this number with this * exp(i s).
   *
   * @param s The phase shift in radians.
   */
  public void phaseShiftIP(double s) {
    ComplexNumber a = this;
    var sr = FastMath.cos(s);
    var si = FastMath.sin(s);
    var real = a.re * sr - a.im * si;
    var imag = a.re * si + a.im * sr;
    a.re = real;
    a.im = imag;
  }

  /**
   * Return a new Complex object whose value is (this + b).
   *
   * @param b a {@link ComplexNumber} object.
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber plus(ComplexNumber b) {
    ComplexNumber a = this;
    var real = a.re + b.re;
    var imag = a.im + b.im;
    return new ComplexNumber(real, imag);
  }

  /**
   * Replace this number with (this + b).
   *
   * @param b The number to add.
   */
  public void plusIP(ComplexNumber b) {
    ComplexNumber a = this;
    a.re += b.re;
    a.im += b.im;
  }

  /**
   * The real part.
   *
   * @return The real part.
   */
  public double re() {
    return re;
  }

  /**
   * Set the real part.
   *
   * @param re The new real part.
   */
  public void re(double re) {
    this.re = re;
  }

  /**
   * Return a new Complex object whose value is the reciprocal of this, which is NaN + NaNi if this
   * is zero.
   *
   * <p>The reciprocal is computed by scaling with the larger of the real and imaginary parts, as in
   * {@link #divides}, so it does not overflow or underflow for numbers with a magnitude beyond
   * about 1e154 or below 1e-154.
   *
   * @return A new complex number 1 / this.
   */
  public ComplexNumber reciprocal() {
    if (FastMath.abs(re) >= FastMath.abs(im)) {
      var r = im / re;
      var den = re + im * r;
      return new ComplexNumber(1.0 / den, -r / den);
    }
    var r = re / im;
    var den = re * r + im;
    return new ComplexNumber(r / den, -1.0 / den);
  }

  /**
   * Replace this number with its reciprocal (NaN + NaNi if this is zero).
   */
  public void reciprocalIP() {
    if (FastMath.abs(re) >= FastMath.abs(im)) {
      var r = im / re;
      var den = re + im * r;
      re = 1.0 / den;
      im = -r / den;
    } else {
      var r = re / im;
      var den = re * r + im;
      re = r / den;
      im = -1.0 / den;
    }
  }

  /**
   * Return a new Complex object whose value is the complex sine of this.
   *
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber sin() {
    return new ComplexNumber(FastMath.sin(re) * cosh(im), FastMath.cos(re) * sinh(im));
  }

  /**
   * Return a new Complex object whose value is the complex tangent of this.
   *
   * <p>For |im| greater than 20, tan(x + iy) is i sign(y) to within rounding (its real part is
   * 2 exp(-2|y|) sin(2x), less than 1e-17), which the quotient of sin and cos would not give for
   * |y| beyond about 355 because both overflow.
   *
   * @return A new complex number tan(this).
   */
  public ComplexNumber tan() {
    if (FastMath.abs(im) > 20.0) {
      var t = FastMath.exp(-2.0 * FastMath.abs(im));
      return new ComplexNumber(2.0 * t * FastMath.sin(2.0 * re), FastMath.copySign(1.0, im));
    }
    return sin().divides(cos());
  }

  /**
   * Return a new Complex object whose value is (this * b).
   *
   * @param b a {@link ComplexNumber} object.
   * @return a {@link ComplexNumber} object.
   */
  public ComplexNumber times(ComplexNumber b) {
    ComplexNumber a = this;
    var real = a.re * b.re - a.im * b.im;
    var imag = a.re * b.im + a.im * b.re;
    return new ComplexNumber(real, imag);
  }

  /**
   * Return a new object whose value is (this * alpha).
   *
   * @param alpha The real factor.
   * @return A new complex number this * alpha.
   */
  public ComplexNumber times(double alpha) {
    return new ComplexNumber(alpha * re, alpha * im);
  }

  /**
   * Replace this number with (this * b).
   *
   * @param b The number to multiply by.
   */
  public void timesIP(ComplexNumber b) {
    ComplexNumber a = this;
    var real = a.re * b.re - a.im * b.im;
    var imag = a.re * b.im + a.im * b.re;
    a.re = real;
    a.im = imag;
  }

  /**
   * Replace this number with (this * alpha).
   *
   * @param alpha The real factor.
   */
  public void timesIP(double alpha) {
    ComplexNumber a = this;
    a.re *= alpha;
    a.im *= alpha;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public String toString() {
    if (im == 0) {
      return re + "";
    }
    if (re == 0) {
      return im + "i";
    }
    if (im < 0) {
      return re + " - " + (-im) + "i";
    }
    return re + " + " + im + "i";
  }
}

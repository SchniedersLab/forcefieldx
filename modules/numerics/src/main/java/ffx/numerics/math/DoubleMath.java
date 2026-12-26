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

import javax.annotation.Nullable;

import static java.lang.String.format;
import static org.apache.commons.math3.util.FastMath.atan2;
import static org.apache.commons.math3.util.FastMath.sqrt;

import java.util.logging.Logger;

/**
 * The DoubleMath class is a simple math library that operates on 3-coordinate double arrays.
 *
 * <p>All methods are static and thread-safe.
 *
 * <p>Use instances of Double3 for convenience.
 *
 * @author Michael J. Schnieders
 * @since 1.0
 */
public final class DoubleMath {

  private static final Logger logger = Logger.getLogger(DoubleMath.class.getName());

  private DoubleMath() {
    // Prevent instantiation.
  }

  /**
   * Compute a * b + c and return the result in a new array.
   *
   * @param a First vector.
   * @param b Scalar.
   * @param c Second vector.
   * @return Returns a * b + c.
   */
  public static double[] fma(double[] a, double b, double[] c) {
    return fma(a, b, c, new double[3]);
  }

  /**
   * Compute a * b + c.
   *
   * @param a First vector.
   * @param b Scalar.
   * @param c Second vector.
   * @param ret Result vector.
   * @return Returns a * b + c.
   */
  public static double[] fma(double[] a, double b, double[] c, double[] ret) {
    ret[0] = Math.fma(a[0], b, c[0]);
    ret[1] = Math.fma(a[1], b, c[1]);
    ret[2] = Math.fma(a[2], b, c[2]);
    return ret;
  }

  /**
   * Finds the cross-product between two vectors
   *
   * @param a First vector
   * @param b Second vector
   * @return Returns the cross-product.
   */
  public static double[] X(double[] a, double[] b) {
    return X(a, b, new double[3]);
  }

  /**
   * Finds the cross-product between two vectors. The vector a or b can be used for ret, which
   * overwrites it with the cross-product.
   *
   * @param a First vector
   * @param b Second vector
   * @param ret The cross-product of a x b.
   * @return Returns the cross-product ret.
   */
  public static double[] X(double[] a, double[] b, double[] ret) {
    var r0 = a[1] * b[2] - a[2] * b[1];
    var r1 = a[2] * b[0] - a[0] * b[2];
    var r2 = a[0] * b[1] - a[1] * b[0];
    ret[0] = r0;
    ret[1] = r1;
    ret[2] = r2;
    return ret;
  }

  /**
   * sum
   *
   * @param a an array of double.
   * @param b an array of double.
   * @return Returns the sum array.
   */
  public static double[] add(double[] a, double[] b) {
    return add(a, b, new double[3]);
  }

  /**
   * sum
   *
   * @param a an array of double.
   * @param b an array of double.
   * @param ret an array of double.
   * @return Returns the array ret.
   */
  public static double[] add(double[] a, double[] b, double[] ret) {
    ret[0] = a[0] + b[0];
    ret[1] = a[1] + b[1];
    ret[2] = a[2] + b[2];
    return ret;
  }

  /**
   * Finds the angle between two vectors.
   *
   * <p>The angle is the arctangent of the length of the cross product (proportional to the sine)
   * and the dot product (proportional to the cosine). Unlike the arccosine of the dot product of
   * the normalized vectors, this is accurate for all angles, including those close to 0 and pi.
   * The result is NaN if either vector has zero length, or is so short that its products cannot be
   * represented.
   *
   * @param i an array of double.
   * @param j an array of double.
   * @return Returns the angle in the range [ 0, pi ].
   */
  public static double angle(double[] i, double[] j) {
    var sine = length(X(i, j));
    var cosine = dot(i, j);
    if (sine == 0.0 && cosine == 0.0) {
      // There is no direction for a vector of zero length.
      return Double.NaN;
    }
    return atan2(sine, cosine);
  }

  /**
   * Finds the angle formed by three atoms.
   *
   * @param i Atom position vector.
   * @param j Atom position vector (central atom).
   * @param k Atom position vector.
   * @return Return the angle in the range [ 0, pi ].
   */
  public static double bondAngle(double[] i, double[] j, double[] k) {
    return angle(sub(i, j), sub(k, j));
  }

  /**
   * Finds the dihedral angle formed between 4 atoms, a, b, c, d, via position
   * vectors AB, BC, and CD.
   *
   * <p>The angle is positive when, looking from b toward c, the bond from c to d is turned
   * clockwise from the bond from b to a (the IUPAC convention). It is the arctangent of
   * <code>|BC| AB . (BC x CD)</code> (proportional to the sine) and
   * <code>(AB x BC) . (BC x CD)</code> (proportional to the cosine). Unlike the arccosine of the
   * cosine, this is accurate for all angles, including those close to 0 and +/- pi. An exactly
   * trans dihedral is +pi.
   *
   * <p>The angle is not defined if the atoms a, b and c, or b, c and d, are collinear, and is
   * then 0.
   *
   * @param ab Position vector AB.
   * @param bc Position vector BC.
   * @param cd Position vector CD.
   * @return The dihedral angle in the range [ -pi, pi ].
   */
  public static double dihedralAngle(double[] ab, double[] bc, double[] cd) {
    var t = X(ab, bc);
    var u = X(bc, cd);
    if (dot(t, t) == 0.0 || dot(u, u) == 0.0) {
      // Three of the atoms are collinear.
      return 0.0;
    }
    var sine = length(bc) * dot(ab, u);
    var cosine = dot(t, u);
    if (sine == 0.0) {
      // Make a sine of -0.0 positive, so that an exactly trans dihedral is +pi and not -pi.
      sine = 0.0;
    }
    return atan2(sine, cosine);
  }

  /**
   * Finds the dihedral angle formed between 4 atoms.
   *
   * @param a Atom position vector.
   * @param b Atom position vector.
   * @param c Atom position vector.
   * @param d Atom position vector.
   * @return The dihedral angle in the range [ -pi, pi ].
   */
  public static double dihedralAngle(double[] a, double[] b, double[] c, double[] d) {
    return dihedralAngle(sub(b, a), sub(c, b), sub(d, c));
  }

  /**
   * Finds the distance between two vectors.
   *
   * @param a First vector.
   * @param b Second vector.
   * @return Returns the distance between vectors a and b.
   */
  public static double dist(double[] a, double[] b) {
    return sqrt(dist2(a, b));
  }

  /**
   * Finds the squared distance between two vectors
   *
   * @param a First vector.
   * @param b Second vector.
   * @return Returns the squared distance between vectors a and b.
   */
  public static double dist2(double[] a, double[] b) {
    var dx = a[0] - b[0];
    var dy = a[1] - b[1];
    var dz = a[2] - b[2];
    return Math.fma(dx, dx, Math.fma(dy, dy, dz * dz));
  }

  /**
   * Finds the dot product between two vectors.
   *
   * @param a First vector.
   * @param b Second vector.
   * @return Returns the dot product of a and b.
   */
  public static double dot(double[] a, double[] b) {
    return Math.fma(a[0], b[0], Math.fma(a[1], b[1], a[2] * b[2]));
  }

  /**
   * Finds the length of a vector.
   *
   * @param d A vector to find the length of.
   * @return Length of vector d.
   */
  public static double length(double[] d) {
    return sqrt(length2(d));
  }

  /**
   * Finds the length^2 of a vector.
   *
   * @param d A vector to find the length of.
   * @return Returns the length^2 of vector d.
   */
  public static double length2(double[] d) {
    return Math.fma(d[0], d[0], Math.fma(d[1], d[1], d[2] * d[2]));
  }

  /**
   * logVector
   *
   * @param v an array of double.
   */
  public static void log(double[] v) {
    logger.info(toString(v));
  }

  /**
   * logVector.
   *
   * @param v an array of double values.
   * @param label a {@link String} object.
   */
  public static void log(double[] v, String label) {
    logger.info(toString(v, label));
  }

  /**
   * Normalizes a vector. The elements of the result are NaN if the vector has zero length.
   *
   * @param n A vector to be normalized.
   * @return Returns the normalized vector.
   */
  public static double[] normalize(double[] n) {
    return scale(n, 1.0 / length(n), new double[3]);
  }

  /**
   * Normalizes a vector. The elements of the result are NaN if the vector has zero length. The
   * vector n can be used for ret, which overwrites it with the normalized vector.
   *
   * @param n A vector to be normalized.
   * @param ret The normalized vector.
   * @return Returns the normalized vector.
   */
  public static double[] normalize(double[] n, double[] ret) {
    return scale(n, 1.0 / length(n), ret);
  }

  /**
   * Scales a vector.
   *
   * @param n A vector to be scaled.
   * @param a A scalar value.
   * @return Returns the scaled vector.
   */
  public static double[] scale(double[] n, double a) {
    return scale(n, a, new double[3]);
  }

  /**
   * Scales a vector.
   *
   * @param n A vector to be scaled.
   * @param a A scalar value.
   * @param ret The scaled vector.
   * @return Returns the array ret.
   */
  public static double[] scale(double[] n, double a, double[] ret) {
    ret[0] = n[0] * a;
    ret[1] = n[1] * a;
    ret[2] = n[2] * a;
    return ret;
  }

  /**
   * Squares values of a vector.
   *
   * @param n A vector to be squared.
   * @return Returns the squared vector.
   */
  public static double[] square(double[] n) {return square(n, new double[3]);}

  /**
   * Squares values of a vector.
   *
   * @param n A vector to be squared.
   * @param ret The squared vector.
   * @return Returns the array ret.
   */
  public static double[] square(double[] n, double[] ret) {
    ret[0] = n[0] * n[0];
    ret[1] = n[1] * n[1];
    ret[2] = n[2] * n[2];
    return ret;
  }

  /**
   * Square root values of a vector.
   *
   * @param n A vector to determine square root.
   * @return Returns the rooted vector.
   */
  public static double[] squareRoot(double[] n) {return squareRoot(n, new double[3]);}

  /**
   * Square root values of a vector.
   *
   * @param n A vector to determine square root.
   * @param ret The rooted vector.
   * @return Returns the array ret.
   */
  public static double[] squareRoot(double[] n, double[] ret) {
    ret[0] = sqrt(n[0]);
    ret[1] = sqrt(n[1]);
    ret[2] = sqrt(n[2]);
    return ret;
  }

  /**
   * Finds the difference between two vectors.
   *
   * @param a First vector
   * @param b Second vector
   * @return Returns the difference.
   */
  public static double[] sub(double[] a, double[] b) {
    return sub(a, b, new double[3]);
  }

  /**
   * Finds the difference a - b.
   *
   * @param a First vector
   * @param b Second vector
   * @param ret Return a reference to ret.
   * @return Returns the difference a - b in ret.
   */
  public static double[] sub(double[] a, double[] b, double[] ret) {
    ret[0] = a[0] - b[0];
    ret[1] = a[1] - b[1];
    ret[2] = a[2] - b[2];
    return ret;
  }

  /**
   * logVector.
   *
   * @param v an array of double.
   * @return Returns a String description of the vector.
   */
  public static String toString(double[] v) {
    StringBuilder sb = new StringBuilder(" [ ");
    for (double d : v) {
      sb.append(format("%16.8f ", d));
    }
    sb.append("]");
    return sb.toString();
  }

  /**
   * vectorToString.
   *
   * @param v an array of double values.
   * @param label a {@link String} object (v is used if the label is null).
   * @return Returns a String description of the vector, or null if v is null.
   */
  public static String toString(@Nullable double[] v, @Nullable String label) {
    if (v == null) {
      return null;
    }
    if (label == null) {
      label = "v";
    }
    StringBuilder sb = new StringBuilder(format(" %16s = [", label));
    for (double value : v) {
      sb.append(format(" %16.8f", value));
    }
    sb.append(" ]");
    return sb.toString();
  }
}

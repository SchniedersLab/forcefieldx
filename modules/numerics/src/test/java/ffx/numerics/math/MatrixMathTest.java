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

import static ffx.numerics.math.MatrixMath.mat3Mat3Multiply;
import static ffx.numerics.math.MatrixMath.mat3Transpose;
import static ffx.numerics.math.MatrixMath.vec3Mat3;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotSame;
import static org.junit.Assert.assertSame;

import ffx.utilities.FFXTest;
import org.junit.Test;

/**
 * Tests for the 3x3 matrix methods of {@link MatrixMath}. The matrices are not symmetric, so a method
 * that confuses a matrix with its transpose cannot pass.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MatrixMathTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-14;

  /** A matrix that is neither symmetric nor antisymmetric, with distinct elements. */
  private static double[][] matrix() {
    return new double[][]{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, {7.0, 8.0, 10.0}};
  }

  /** The transpose of {@link #matrix()}. */
  private static double[][] transposedMatrix() {
    return new double[][]{{1.0, 4.0, 7.0}, {2.0, 5.0, 8.0}, {3.0, 6.0, 10.0}};
  }

  private static void assertMatrixEquals(String message, double[][] expected, double[][] actual) {
    for (int i = 0; i < 3; i++) {
      assertArrayEquals(message + " row " + i, expected[i], actual[i], TOLERANCE);
    }
  }

  /** The transpose is returned in newly allocated memory and the input is unchanged. */
  @Test
  public void testMat3Transpose() {
    double[][] m = matrix();
    double[][] t = mat3Transpose(m);
    assertNotSame("The transpose should be newly allocated.", m, t);
    assertMatrixEquals("Transpose", transposedMatrix(), t);
    assertMatrixEquals("The input should not change.", matrix(), m);
  }

  /** The transpose is stored in the supplied output matrix. */
  @Test
  public void testMat3TransposeOutput() {
    double[][] m = matrix();
    double[][] output = new double[3][3];
    double[][] t = mat3Transpose(m, output);
    assertSame("The output matrix should be returned.", output, t);
    assertMatrixEquals("Transpose", transposedMatrix(), output);
    assertMatrixEquals("The input should not change.", matrix(), m);
  }

  /** The input and output may be the same matrix. */
  @Test
  public void testMat3TransposeInPlace() {
    double[][] m = matrix();
    double[][] t = mat3Transpose(m, m);
    assertSame("The input matrix should be returned.", m, t);
    assertMatrixEquals("In-place transpose", transposedMatrix(), m);
  }

  /** The transpose of the transpose is the original matrix. */
  @Test
  public void testMat3TransposeTwice() {
    assertMatrixEquals("Double transpose", matrix(), mat3Transpose(mat3Transpose(matrix())));
  }

  /** The transpose of a product is the product of the transposes in reverse order. */
  @Test
  public void testMat3TransposeOfProduct() {
    double[][] a = matrix();
    double[][] b = {{0.5, -1.0, 2.0}, {3.0, 0.25, -4.0}, {-2.0, 1.5, 1.0}};
    double[][] expected = mat3Mat3Multiply(mat3Transpose(b), mat3Transpose(a));
    double[][] actual = mat3Transpose(mat3Mat3Multiply(a, b));
    assertMatrixEquals("(AB)^T = B^T A^T", expected, actual);
  }

  /** The product of a vector and a matrix is the product of the transposed matrix and the vector. */
  @Test
  public void testVec3Mat3IsTransposeTimesVector() {
    double[][] m = matrix();
    double[][] mt = mat3Transpose(m);
    double[] v = {0.3, -1.2, 2.5};
    double[] actual = vec3Mat3(v, m);
    for (int i = 0; i < 3; i++) {
      double expected = mt[i][0] * v[0] + mt[i][1] * v[1] + mt[i][2] * v[2];
      assertEquals("Element " + i, expected, actual[i], TOLERANCE);
    }
    // The first element is v . (first column of m).
    assertEquals(0.3 * 1.0 + -1.2 * 4.0 + 2.5 * 7.0, actual[0], TOLERANCE);
  }
}

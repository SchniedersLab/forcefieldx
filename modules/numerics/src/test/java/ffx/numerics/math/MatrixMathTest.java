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

import static ffx.numerics.math.MatrixMath.mat3Determinant;
import static ffx.numerics.math.MatrixMath.mat3Inverse;
import static ffx.numerics.math.MatrixMath.mat3Mat3Multiply;
import static ffx.numerics.math.MatrixMath.mat3SymVec6;
import static ffx.numerics.math.MatrixMath.mat3Transpose;
import static ffx.numerics.math.MatrixMath.mat4Mat4;
import static ffx.numerics.math.MatrixMath.vec3Mat3;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotSame;
import static org.junit.Assert.assertSame;

import ffx.utilities.FFXTest;
import org.junit.Test;

/**
 * Tests for the matrix methods of {@link MatrixMath}. The matrices are not symmetric and their elements
 * are distinct, so a method that confuses a matrix with its transpose, or mixes up two elements, cannot
 * pass. Expected values were computed independently with exact rational arithmetic.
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

  /** A second matrix that is not symmetric, so that products do not commute. */
  private static double[][] otherMatrix() {
    return new double[][]{{2.0, 0.0, 1.0}, {1.0, 3.0, 2.0}, {4.0, 1.0, 5.0}};
  }

  /** A symmetric matrix with distinct elements in the vector form 11, 22, 33, 12, 13, 23. */
  private static double[] symmetricVector() {
    return new double[]{2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
  }

  /** The 4x4 matrices below are not symmetric and their products do not commute. */
  private static double[][] matrix4() {
    return new double[][]{{1.0, 2.0, 0.0, 3.0}, {4.0, 1.0, 2.0, 0.0}, {0.0, 5.0, 1.0, 2.0}, {2.0, 0.0, 3.0, 1.0}};
  }

  private static double[][] otherMatrix4() {
    return new double[][]{{0.0, 1.0, 2.0, 1.0}, {3.0, 0.0, 1.0, 2.0}, {1.0, 4.0, 0.0, 1.0}, {2.0, 1.0, 3.0, 0.0}};
  }

  private static void assertMatrixEquals(String message, double[][] expected, double[][] actual) {
    for (int i = 0; i < expected.length; i++) {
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

  /** The vector may be the output, and the matrix and vector are otherwise unchanged. */
  @Test
  public void testVec3Mat3Output() {
    double[][] m = matrix();
    double[] v = {1.0, 2.0, 3.0};
    // Each element is v dotted with a column of m: (1,4,7).v = 30, (2,5,8).v = 36 and (3,6,10).v = 45.
    double[] expected = {30.0, 36.0, 45.0};
    double[] output = new double[3];
    assertSame("The output vector should be returned.", output, vec3Mat3(v, m, output));
    assertArrayEquals(expected, output, TOLERANCE);
    assertArrayEquals("The input vector should not change.", new double[]{1.0, 2.0, 3.0}, v, 0.0);
    assertMatrixEquals("The matrix should not change.", matrix(), m);

    double[] inPlace = {1.0, 2.0, 3.0};
    assertSame(inPlace, vec3Mat3(inPlace, m, inPlace));
    assertArrayEquals("In-place product", expected, inPlace, TOLERANCE);
  }

  @Test
  public void testMat3Determinant() {
    assertEquals(-3.0, mat3Determinant(matrix()), TOLERANCE);
    assertEquals("The determinant of the transpose is unchanged.", -3.0, mat3Determinant(transposedMatrix()), TOLERANCE);
    assertEquals(15.0, mat3Determinant(otherMatrix()), TOLERANCE);
    assertEquals("det(AB) = det(A) det(B)", -45.0, mat3Determinant(mat3Mat3Multiply(matrix(), otherMatrix())), TOLERANCE);
    assertEquals(1.0, mat3Determinant(new double[][]{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}), 0.0);
    // Exchanging two rows changes the sign.
    assertEquals(3.0, mat3Determinant(new double[][]{{4.0, 5.0, 6.0}, {1.0, 2.0, 3.0}, {7.0, 8.0, 10.0}}), TOLERANCE);
  }

  /** The vector form of a symmetric matrix is ordered 11, 22, 33, 12, 13, 23. */
  @Test
  public void testMat3DeterminantSymmetricVector() {
    double[][] full = {{2.0, 5.0, 6.0}, {5.0, 3.0, 7.0}, {6.0, 7.0, 4.0}};
    assertEquals(138.0, mat3Determinant(full), TOLERANCE);
    assertEquals(138.0, mat3Determinant(symmetricVector()), TOLERANCE);
    assertEquals(1.0, mat3Determinant(new double[]{1.0, 1.0, 1.0, 0.0, 0.0, 0.0}), 0.0);
    // Each element enters on its own: a diagonal matrix has the product of the diagonal.
    assertEquals(24.0, mat3Determinant(new double[]{2.0, 3.0, 4.0, 0.0, 0.0, 0.0}), TOLERANCE);
  }

  @Test
  public void testMat3Inverse() {
    double[][] expected = {{-2.0 / 3.0, -4.0 / 3.0, 1.0}, {-2.0 / 3.0, 11.0 / 3.0, -2.0}, {1.0, -2.0, 1.0}};
    double[][] m = matrix();
    double[][] inverse = mat3Inverse(m);
    assertNotSame("The inverse should be newly allocated.", m, inverse);
    assertMatrixEquals("Inverse", expected, inverse);
    assertMatrixEquals("The input should not change.", matrix(), m);

    double[][] identity = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    assertMatrixEquals("A A^-1", identity, mat3Mat3Multiply(m, inverse));
    assertMatrixEquals("A^-1 A", identity, mat3Mat3Multiply(inverse, m));
    assertEquals("det(A^-1) = 1 / det(A)", -1.0 / 3.0, mat3Determinant(inverse), TOLERANCE);

    double[][] output = new double[3][3];
    assertSame("The output matrix should be returned.", output, mat3Inverse(m, output));
    assertMatrixEquals("Inverse into output", expected, output);
    assertMatrixEquals("The input should not change.", matrix(), m);

    double[][] inPlace = matrix();
    assertSame(inPlace, mat3Inverse(inPlace, inPlace));
    assertMatrixEquals("In-place inverse", expected, inPlace);
  }

  @Test
  public void testMat3Mat3Multiply() {
    double[][] ab = {{16.0, 9.0, 20.0}, {37.0, 21.0, 44.0}, {62.0, 34.0, 73.0}};
    double[][] ba = {{9.0, 12.0, 16.0}, {27.0, 33.0, 41.0}, {43.0, 53.0, 68.0}};
    double[][] aa = {{30.0, 36.0, 45.0}, {66.0, 81.0, 102.0}, {109.0, 134.0, 169.0}};
    double[][] a = matrix();
    double[][] b = otherMatrix();
    double[][] product = mat3Mat3Multiply(a, b);
    assertNotSame(a, product);
    assertNotSame(b, product);
    assertMatrixEquals("A B", ab, product);
    assertMatrixEquals("B A", ba, mat3Mat3Multiply(b, a));
    assertMatrixEquals("The first input should not change.", matrix(), a);
    assertMatrixEquals("The second input should not change.", otherMatrix(), b);

    double[][] output = new double[3][3];
    assertSame("The output matrix should be returned.", output, mat3Mat3Multiply(a, b, output));
    assertMatrixEquals("A B into output", ab, output);

    // The output can be either input, or both.
    double[][] first = matrix();
    mat3Mat3Multiply(first, b, first);
    assertMatrixEquals("A B into A", ab, first);
    double[][] second = otherMatrix();
    mat3Mat3Multiply(a, second, second);
    assertMatrixEquals("A B into B", ab, second);
    double[][] square = matrix();
    mat3Mat3Multiply(square, square, square);
    assertMatrixEquals("A A into A", aa, square);
  }

  /** The matrix is multiplied by the symmetric matrix on its right: M S, not S M. */
  @Test
  public void testMat3SymVec6() {
    double[][] mS = {{30.0, 32.0, 32.0}, {69.0, 77.0, 83.0}, {114.0, 129.0, 138.0}};
    double[][] m = matrix();
    double[] v = symmetricVector();
    double[][] product = mat3SymVec6(m, v);
    assertNotSame(m, product);
    assertMatrixEquals("M S", mS, product);
    assertMatrixEquals("The matrix should not change.", matrix(), m);
    assertArrayEquals("The vector should not change.", symmetricVector(), v, 0.0);

    double[][] output = new double[3][3];
    assertSame("The output matrix should be returned.", output, mat3SymVec6(m, v, output));
    assertMatrixEquals("M S into output", mS, output);

    double[][] inPlace = matrix();
    assertSame(inPlace, mat3SymVec6(inPlace, v, inPlace));
    assertMatrixEquals("M S into M", mS, inPlace);

    // The same product from the full symmetric matrix.
    double[][] full = {{2.0, 5.0, 6.0}, {5.0, 3.0, 7.0}, {6.0, 7.0, 4.0}};
    assertMatrixEquals("M S from the full matrix", mat3Mat3Multiply(matrix(), full), product);
  }

  @Test
  public void testMat4Mat4() {
    double[][] pq = {{12.0, 4.0, 13.0, 5.0}, {5.0, 12.0, 9.0, 8.0}, {20.0, 6.0, 11.0, 11.0}, {5.0, 15.0, 7.0, 5.0}};
    double[][] qp = {{6.0, 11.0, 7.0, 5.0}, {7.0, 11.0, 7.0, 13.0}, {19.0, 6.0, 11.0, 4.0}, {6.0, 20.0, 5.0, 12.0}};
    double[][] pp = {{15.0, 4.0, 13.0, 6.0}, {8.0, 19.0, 4.0, 16.0}, {24.0, 10.0, 17.0, 4.0}, {4.0, 19.0, 6.0, 13.0}};
    double[][] p = matrix4();
    double[][] q = otherMatrix4();
    double[][] product = mat4Mat4(p, q);
    assertNotSame(p, product);
    assertNotSame(q, product);
    assertMatrixEquals("P Q", pq, product);
    assertMatrixEquals("Q P", qp, mat4Mat4(q, p));
    assertMatrixEquals("The first input should not change.", matrix4(), p);
    assertMatrixEquals("The second input should not change.", otherMatrix4(), q);

    double[][] output = new double[4][4];
    assertSame("The output matrix should be returned.", output, mat4Mat4(p, q, output));
    assertMatrixEquals("P Q into output", pq, output);

    // The output can be either input, or both.
    double[][] first = matrix4();
    mat4Mat4(first, q, first);
    assertMatrixEquals("P Q into P", pq, first);
    double[][] second = otherMatrix4();
    mat4Mat4(p, second, second);
    assertMatrixEquals("P Q into Q", pq, second);
    double[][] square = matrix4();
    mat4Mat4(square, square, square);
    assertMatrixEquals("P P into P", pp, square);
  }

  /** Composing homogeneous transforms (bottom row 0 0 0 1) keeps the bottom row. */
  @Test
  public void testMat4Mat4HomogeneousTransforms() {
    // A rotation by 90 degrees about z with a translation, and a pure translation.
    double[][] rotateThenShift = {{0.0, -1.0, 0.0, 1.0}, {1.0, 0.0, 0.0, 2.0}, {0.0, 0.0, 1.0, 3.0}, {0.0, 0.0, 0.0, 1.0}};
    double[][] shift = {{1.0, 0.0, 0.0, 10.0}, {0.0, 1.0, 0.0, 20.0}, {0.0, 0.0, 1.0, 30.0}, {0.0, 0.0, 0.0, 1.0}};
    // Applying shift first and then rotateThenShift is rotateThenShift * shift.
    double[][] expected = {{0.0, -1.0, 0.0, -19.0}, {1.0, 0.0, 0.0, 12.0}, {0.0, 0.0, 1.0, 33.0}, {0.0, 0.0, 0.0, 1.0}};
    assertMatrixEquals("Composed transform", expected, mat4Mat4(rotateThenShift, shift));
  }
}

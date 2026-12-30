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
package ffx.numerics.spline;

import static java.util.Arrays.fill;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

import ffx.utilities.FFXTest;
import java.util.Random;
import org.junit.Test;

/**
 * Tests the properties of tricubic interpolation using random data.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class TriCubicSplineTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-12;

  private final Random random = new Random(1);
  private final TriCubicSpline spline = new TriCubicSpline();
  /**
   * Random data on a grid that has room for two adjacent 4 x 4 x 4 cells in each dimension.
   */
  private final double[][][] grid = new double[5][5][5];

  public TriCubicSplineTest() {
    for (double[][] plane : grid) {
      for (double[] row : plane) {
        for (int k = 0; k < 5; k++) {
          row[k] = random.nextDouble(-1.0, 1.0);
        }
      }
    }
  }

  /**
   * The spline passes through the data at the eight corners of the central cell.
   */
  @Test
  public void testGridPoints() {
    double[][][] scalar = cell(0, 0, 0);
    for (int i = 0; i < 2; i++) {
      for (int j = 0; j < 2; j++) {
        for (int k = 0; k < 2; k++) {
          double value = spline.spline(i, j, k, scalar, null);
          assertEquals(scalar[i + 1][j + 1][k + 1], value, TOLERANCE);
        }
      }
    }
  }

  /**
   * The interpolation of constant data is constant.
   */
  @Test
  public void testConstantData() {
    double[][][] scalar = new double[4][4][4];
    for (double[][] plane : scalar) {
      for (double[] row : plane) {
        fill(row, 2.5);
      }
    }
    double[] g = new double[3];
    for (int i = 0; i < 20; i++) {
      double value = spline.spline(random.nextDouble(), random.nextDouble(), random.nextDouble(), scalar, g);
      assertEquals(2.5, value, TOLERANCE);
      assertArrayEquals(new double[3], g, TOLERANCE);
    }
  }

  /**
   * The analytic gradient agrees with finite differences.
   */
  @Test
  public void testGradient() {
    double[][][] scalar = cell(0, 0, 0);
    double delta = 1.0e-5;
    double[] g = new double[3];
    for (int i = 0; i < 20; i++) {
      double[] d = random.doubles(3).toArray();
      double value = spline.spline(d[0], d[1], d[2], scalar, g);
      assertEquals(value, spline.spline(d[0], d[1], d[2], scalar, null), 0.0);
      for (int j = 0; j < 3; j++) {
        double[] plus = d.clone();
        double[] minus = d.clone();
        plus[j] += delta;
        minus[j] -= delta;
        double numeric = (spline.spline(plus[0], plus[1], plus[2], scalar, null)
            - spline.spline(minus[0], minus[1], minus[2], scalar, null)) / (2.0 * delta);
        assertEquals(numeric, g[j], 1.0e-8);
      }
    }
  }

  /**
   * The value and gradient are continuous between two adjacent cells.
   */
  @Test
  public void testContinuity() {
    double[] left = new double[3];
    double[] right = new double[3];
    for (int axis = 0; axis < 3; axis++) {
      double[][][] first = cell(0, 0, 0);
      double[][][] second = cell(axis == 0 ? 1 : 0, axis == 1 ? 1 : 0, axis == 2 ? 1 : 0);
      for (int i = 0; i < 10; i++) {
        double[] d = random.doubles(3).toArray();
        d[axis] = 1.0;
        double expected = spline.spline(d[0], d[1], d[2], first, left);
        d[axis] = 0.0;
        double actual = spline.spline(d[0], d[1], d[2], second, right);
        assertEquals(expected, actual, TOLERANCE);
        assertArrayEquals(left, right, TOLERANCE);
      }
    }
  }

  /**
   * Copy a 4 x 4 x 4 cell from the grid.
   */
  private double[][][] cell(int x, int y, int z) {
    double[][][] scalar = new double[4][4][4];
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++) {
        System.arraycopy(grid[x + i][y + j], z, scalar[i][j], 0, 4);
      }
    }
    return scalar;
  }
}

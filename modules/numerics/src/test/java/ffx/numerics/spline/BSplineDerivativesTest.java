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

import static java.lang.Math.pow;
import static java.util.Arrays.fill;
import static org.apache.commons.math3.util.CombinatoricsUtils.binomialCoefficientDouble;
import static org.apache.commons.math3.util.CombinatoricsUtils.factorialDouble;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import ffx.utilities.FFXTest;
import org.junit.Test;

/**
 * Compares uniform b-Splines and all of their derivatives with a sum of truncated powers.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class BSplineDerivativesTest extends FFXTest {

  /**
   * Any derivative order up to the b-Spline degree, including the highest one that is piecewise constant.
   */
  @Test
  public void testAllDerivatives() {
    double tolerance = 1.0e-10;
    for (int order = 2; order <= 8; order++) {
      double[] coefficients = new double[order];
      double[][] work = new double[order][order];
      for (int deriveOrder = 0; deriveOrder < order; deriveOrder++) {
        double[][] theta = new double[order][deriveOrder + 1];
        for (double x : new double[] {0.01, 0.25, 0.5, 0.7, 0.99}) {
          // The values in the work array from a previous call are not used.
          for (double[] row : work) {
            fill(row, Double.NaN);
          }
          UniformBSpline.bSpline(x, order, coefficients);
          UniformBSpline.bSplineDerivatives(x, order, deriveOrder, theta, work);
          for (int i = 0; i < order; i++) {
            double u = order - 1 - i + x;
            assertEquals(truncatedPowers(order, 0, u), coefficients[i], tolerance);
            for (int j = 0; j <= deriveOrder; j++) {
              String message = "Order " + order + " derivative " + j + " x " + x;
              assertEquals(message, truncatedPowers(order, j, u), theta[i][j], tolerance);
            }
          }
        }
      }
    }
  }

  /**
   * Derivatives larger than the b-Spline degree are not supported.
   */
  @Test
  public void testUnsupportedDerivatives() {
    for (int[] orders : new int[][] {{1, 0}, {3, 3}, {5, 5}, {5, -1}}) {
      int order = orders[0];
      int deriveOrder = orders[1];
      double[][] theta = new double[order][order + 1];
      double[][] work = new double[order][order];
      assertThrows(IllegalArgumentException.class,
          () -> UniformBSpline.bSplineDerivatives(0.5, order, deriveOrder, theta, work));
    }
  }

  /**
   * The derivative of a uniform b-Spline with support [0, order].
   *
   * @param order       b-Spline order.
   * @param deriveOrder Derivative order.
   * @param u           The position.
   * @return The derivative.
   */
  private static double truncatedPowers(int order, int deriveOrder, double u) {
    int power = order - 1 - deriveOrder;
    double sum = 0.0;
    for (int k = 0; k < u; k++) {
      double sign = (k % 2 == 0) ? 1.0 : -1.0;
      sum += sign * binomialCoefficientDouble(order, k) * pow(u - k, power);
    }
    return sum / factorialDouble(power);
  }
}

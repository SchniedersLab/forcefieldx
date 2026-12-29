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
package ffx.numerics.integrate;

import static ffx.numerics.integrate.Integrate1DNumeric.IntegrationSide.LEFT;
import static ffx.numerics.integrate.Integrate1DNumeric.IntegrationSide.RIGHT;
import static ffx.numerics.integrate.Integrate1DNumeric.generateXPoints;
import static ffx.numerics.integrate.Integrate1DNumeric.integrateByBins;
import static ffx.numerics.integrate.Integrate1DNumeric.integrateData;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.numerics.integrate.Integrate1DNumeric.IntegrationSide;
import ffx.numerics.integrate.Integrate1DNumeric.IntegrationType;
import ffx.utilities.FFXTest;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import org.junit.Test;

/**
 * Compares the integration of evenly spaced data with sums of closed Newton-Cotes formulas for any
 * number of points, and tests data that cannot be integrated.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class NewtonCotesTest extends FFXTest {

  /**
   * Weights of the closed Newton-Cotes formulas for 1 to 4 intervals: the trapezoidal rule, Simpson's
   * rule, Simpson's 3/8 rule and Boole's rule.
   */
  private static final double[][] WEIGHTS = {
      {},
      {1.0 / 2.0, 1.0 / 2.0},
      {1.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0},
      {3.0 / 8.0, 9.0 / 8.0, 9.0 / 8.0, 3.0 / 8.0},
      {14.0 / 45.0, 64.0 / 45.0, 24.0 / 45.0, 64.0 / 45.0, 14.0 / 45.0}};

  private static final double TOLERANCE = 1.0e-12;

  /**
   * Random data for 2 to 30 points with full or half-width ends. The integral, the parallel integral and
   * the sum of the contributions of the bins must all be the same.
   */
  @Test
  public void testAllRules() {
    Random random = new Random(1);
    for (int n = 2; n <= 30; n++) {
      for (boolean half : new boolean[] {false, true}) {
        if (half && n == 2) {
          continue;
        }
        double[] fX = random.doubles(n, -1.0, 1.0).toArray();
        double lb = -2.0 * random.nextDouble();
        double ub = 1.0 + random.nextDouble();
        DataSet data = new DoublesDataSet(generateXPoints(lb, ub, n, half), fX, half);
        double width = (ub - lb) / (half ? n - 2 : n - 1);
        for (IntegrationType type : IntegrationType.values()) {
          for (IntegrationSide side : IntegrationSide.values()) {
            double expected = width * integrate(fX, half, type, side);
            String message = n + " points, half-width ends " + half + ", " + type + ", " + side;
            assertEquals(message, expected, integrateData(data, side, type), TOLERANCE);
            assertEquals(message, expected, integrateParallel(data, side, type), TOLERANCE);
            assertEquals(message, expected, Arrays.stream(integrateByBins(data, side, type)).sum(), TOLERANCE);
          }
        }
      }
    }
  }

  /**
   * If three intervals remain after using Boole's rule, then the result must be exact for a cubic.
   */
  @Test
  public void testCubicWithBoole() {
    for (int n : new int[] {4, 5, 8, 9, 12}) {
      FunctionDataCurve curve = new PolynomialCurve(generateXPoints(-1.0, 2.0, n, false),
          new double[] {0.5, -1.0, 2.0, 3.0});
      assertEquals(17.25, curve.analyticalIntegral(), TOLERANCE);
      assertEquals(17.25, integrateData(curve, LEFT, IntegrationType.BOOLE), TOLERANCE);
      assertEquals(17.25, integrateData(curve, RIGHT, IntegrationType.BOOLE), TOLERANCE);
    }
  }

  /**
   * Three points with half-width ends do not have any full bins.
   */
  @Test
  public void testThreePointsWithHalfWidthEnds() {
    DataSet data = new DoublesDataSet(new double[] {0.0, 0.5, 1.0}, new double[] {1.0, 2.0, 5.0}, true);
    for (IntegrationType type : new IntegrationType[] {IntegrationType.TRAPEZOIDAL,
        IntegrationType.SIMPSONS, IntegrationType.BOOLE}) {
      assertEquals(2.5, integrateData(data, LEFT, type), TOLERANCE);
      assertEquals(2.5, Arrays.stream(integrateByBins(data, RIGHT, type)).sum(), TOLERANCE);
    }
    assertEquals(1.5, integrateData(data, LEFT, IntegrationType.RECTANGULAR), TOLERANCE);
    assertEquals(3.5, integrateData(data, RIGHT, IntegrationType.RECTANGULAR), TOLERANCE);
  }

  /**
   * All rules depend on even spacing, so other points must be rejected.
   */
  @Test
  public void testInvalidData() {
    double[] ones = {1.0, 1.0, 1.0, 1.0, 1.0};
    assertInvalid(new double[] {0.0, 0.1, 0.2, 0.5, 1.0}, ones, false);
    assertInvalid(new double[] {0.0, 0.25, 0.5, 0.75, 1.0}, ones, true);
    assertInvalid(new double[] {1.0, 0.75, 0.5, 0.25, 0.0}, ones, false);
    assertInvalid(new double[] {0.0, 0.25, Double.NaN, 0.75, 1.0}, ones, false);
    assertInvalid(new double[] {0.0, 0.5, 1.0}, ones, false);
    assertInvalid(new double[] {0.0}, new double[] {1.0}, false);
    assertInvalid(new double[] {0.0, 1.0}, new double[] {1.0, 1.0}, true);
    assertThrows(IllegalArgumentException.class, () -> generateXPoints(0.0, 1.0, 1, false));
    assertThrows(IllegalArgumentException.class, () -> generateXPoints(0.0, 1.0, 2, true));
    assertThrows(IllegalArgumentException.class, () -> generateXPoints(1.0, 0.0, 5, false));
  }

  /**
   * The first and last points must be the bounds, and round-off for points near zero is not an error.
   */
  @Test
  public void testGeneratedPoints() {
    Random random = new Random(2);
    for (int n = 3; n < 500; n++) {
      for (boolean half : new boolean[] {false, true}) {
        double lb = -3.0 * random.nextDouble();
        double ub = 0.1 + 100.0 * random.nextDouble();
        double[] x = generateXPoints(lb, ub, n, half);
        assertEquals(lb, x[0], 0.0);
        assertEquals(ub, x[n - 1], 0.0);
        DataSet data = new DoublesDataSet(x, x, half);
        assertEquals(0.5 * (ub * ub - lb * lb), integrateData(data, LEFT, IntegrationType.TRAPEZOIDAL), 1.0e-9);
      }
    }
  }

  /**
   * Waves with a frequency of zero are constant.
   */
  @Test
  public void testZeroFrequency() {
    double[] x = generateXPoints(0.0, 2.0, 5, false);
    assertEquals(6.0, new CosineWave(x, 3.0, 0.0).analyticalIntegral(), TOLERANCE);
    assertEquals(0.0, new SinWave(x, 3.0, 0.0).analyticalIntegral(), TOLERANCE);
  }

  /**
   * The descriptions of curves.
   */
  @Test
  public void testDescriptions() {
    double[] x = generateXPoints(0.0, 2.0, 5, false);
    FunctionDataCurve line = new PolynomialCurve(x, new double[] {1.0, 2.0});
    assertTrue(line.toString().startsWith("Polynomial curve of degree 1 "));
    FunctionDataCurve wave = new SinWave(x, 3.0, 1.0);
    String[] lines = new CompositeCurve(List.of(wave, line), null).toString().split("\n");
    assertEquals("Component curves:", lines[1]);
    assertEquals(wave.toString(), lines[2]);
    assertTrue(lines[3].startsWith("Polynomial curve"));
  }

  private static void assertInvalid(double[] x, double[] fX, boolean halfWidthEnds) {
    assertThrows(IllegalArgumentException.class, () -> new DoublesDataSet(x, fX, halfWidthEnds));
  }

  private static double integrateParallel(DataSet data, IntegrationSide side, IntegrationType type) {
    return switch (type) {
      case RECTANGULAR -> Integrate1DNumeric.rectangularParallel(data, side);
      case TRAPEZOIDAL -> Integrate1DNumeric.trapezoidalParallel(data, side);
      case SIMPSONS -> Integrate1DNumeric.simpsonsParallel(data, side);
      case BOOLE -> Integrate1DNumeric.boolesParallel(data, side);
    };
  }

  /**
   * Integrates data with a bin width of 1.
   */
  private static double integrate(double[] fX, boolean half, IntegrationType type, IntegrationSide side) {
    int first = half ? 1 : 0;
    int last = half ? fX.length - 2 : fX.length - 1;
    double area = 0.0;
    if (type == IntegrationType.RECTANGULAR) {
      int shift = side == LEFT ? 0 : 1;
      for (int i = first; i < last; i++) {
        area += fX[i + shift];
      }
      if (half) {
        area += 0.5 * (fX[shift] + fX[last + shift]);
      }
      return area;
    }

    // Use the rule as often as possible, and then one rule for all remaining intervals.
    int maxIntervals = type.pointsNeeded() - 1;
    int remaining = last - first;
    while (remaining > 0) {
      int intervals = Math.min(maxIntervals, remaining);
      int start = side == LEFT ? last - remaining : first + remaining - intervals;
      for (int i = 0; i <= intervals; i++) {
        area += WEIGHTS[intervals][i] * fX[start + i];
      }
      remaining -= intervals;
    }
    if (half) {
      area += 0.25 * (fX[first - 1] + fX[first] + fX[last] + fX[last + 1]);
    }
    return area;
  }
}

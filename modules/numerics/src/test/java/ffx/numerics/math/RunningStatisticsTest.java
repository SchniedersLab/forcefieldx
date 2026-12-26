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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import ffx.utilities.FFXTest;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.Locale;
import java.util.Random;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link RunningStatistics}. Exact values are computed with BigDecimal, and the weighted
 * results are checked against hand-worked examples and against the equivalent repeated values.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class RunningStatisticsTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-14;
  private static final double[] KNOWN = {2, 4, 4, 4, 5, 5, 7, 9};

  private Locale locale;

  @Before
  public void setUsLocale() {
    // The description uses the default locale to format numbers.
    locale = Locale.getDefault();
    Locale.setDefault(Locale.US);
  }

  @After
  public void restoreLocale() {
    Locale.setDefault(locale);
  }

  @Test
  public void testEmpty() {
    RunningStatistics rs = new RunningStatistics();
    assertEquals(0L, rs.getCount());
    assertEquals(-1L, rs.getDOF());
    assertEquals(0.0, rs.getMean(), 0.0);
    assertEquals(0.0, rs.getSum(), 0.0);
    assertEquals(0.0, rs.getWeight(), 0.0);
    assertEquals(Double.MAX_VALUE, rs.getMin(), 0.0);
    assertEquals(-Double.MAX_VALUE, rs.getMax(), 0.0);
    assertTrue(Double.isNaN(rs.getVariance()));
    assertTrue(Double.isNaN(rs.getStandardDeviation()));
    assertTrue(Double.isNaN(rs.getPopulationVariance()));
  }

  @Test
  public void testSingleValue() {
    RunningStatistics rs = new RunningStatistics();
    rs.addValue(-3.5);
    assertEquals(1L, rs.getCount());
    assertEquals(0L, rs.getDOF());
    assertEquals(-3.5, rs.getMean(), 0.0);
    assertEquals(-3.5, rs.getSum(), 0.0);
    assertEquals(-3.5, rs.getMin(), 0.0);
    assertEquals(-3.5, rs.getMax(), 0.0);
    assertEquals(1.0, rs.getWeight(), 0.0);
    // One value has no sample variance, but its population variance is zero.
    assertTrue(Double.isNaN(rs.getVariance()));
    assertTrue(Double.isNaN(rs.getStandardDeviation()));
    assertEquals(0.0, rs.getPopulationVariance(), 0.0);
    assertEquals(0.0, rs.getPopulationStandardDeviation(), 0.0);
  }

  /** The classic example with mean 5, population variance 4 and population standard deviation 2. */
  @Test
  public void testKnownValues() {
    RunningStatistics rs = new RunningStatistics();
    for (double value : KNOWN) {
      rs.addValue(value);
    }
    assertEquals(8L, rs.getCount());
    assertEquals(7L, rs.getDOF());
    assertEquals(5.0, rs.getMean(), TOLERANCE);
    assertEquals(40.0, rs.getSum(), TOLERANCE);
    assertEquals(8.0, rs.getWeight(), 0.0);
    assertEquals(2.0, rs.getMin(), 0.0);
    assertEquals(9.0, rs.getMax(), 0.0);
    assertEquals(4.0, rs.getPopulationVariance(), TOLERANCE);
    assertEquals(2.0, rs.getPopulationStandardDeviation(), TOLERANCE);
    assertEquals(32.0 / 7.0, rs.getVariance(), TOLERANCE);
    assertEquals(Math.sqrt(32.0 / 7.0), rs.getStandardDeviation(), TOLERANCE);
  }

  /** The maximum of negative values is the largest of them, not zero. */
  @Test
  public void testMinAndMaxOfNegativeValues() {
    RunningStatistics rs = new RunningStatistics();
    for (double value : new double[] {-5, -3, -4}) {
      rs.addValue(value);
    }
    assertEquals(-5.0, rs.getMin(), 0.0);
    assertEquals(-3.0, rs.getMax(), 0.0);

    // Potential energies are large and negative.
    RunningStatistics energies = new RunningStatistics();
    for (double value : new double[] {-2949571.96883405, -2949571.5, -2949572.25}) {
      energies.addValue(value);
    }
    assertEquals(-2949572.25, energies.getMin(), 0.0);
    assertEquals(-2949571.5, energies.getMax(), 0.0);
  }

  @Test
  public void testMinAndMaxOfExtremeValues() {
    RunningStatistics tiny = new RunningStatistics();
    tiny.addValue(3.0e-300);
    tiny.addValue(1.0e-310);
    assertEquals(1.0e-310, tiny.getMin(), 0.0);
    assertEquals(3.0e-300, tiny.getMax(), 0.0);

    RunningStatistics large = new RunningStatistics();
    large.addValue(Double.MAX_VALUE);
    large.addValue(-Double.MAX_VALUE);
    assertEquals(-Double.MAX_VALUE, large.getMin(), 0.0);
    assertEquals(Double.MAX_VALUE, large.getMax(), 0.0);
  }

  @Test
  public void testDescribeShowsNegativeMaximum() {
    RunningStatistics rs = new RunningStatistics();
    for (double value : new double[] {-5, -3, -4}) {
      rs.addValue(value);
    }
    assertEquals(" Mean:    -4.000000 +/-    1.000000, Min/Max:    -5.000000/   -3.000000", rs.describe());
  }

  /** Kahan summation keeps the sum of a million 0.1 within an ulp; a plain sum is off by 1e-6. */
  @Test
  public void testSumIsCompensated() {
    RunningStatistics rs = new RunningStatistics();
    int n = 1000000;
    for (int i = 0; i < n; i++) {
      rs.addValue(0.1);
    }
    double exactSum = new BigDecimal(0.1).multiply(BigDecimal.valueOf(n)).doubleValue();
    assertEquals(exactSum, rs.getSum(), 1.0e-10);
    assertEquals(0.1, rs.getMean(), 1.0e-15);
    assertEquals(0.0, rs.getPopulationVariance(), 1.0e-20);
  }

  /** Values far from zero would lose the variance to cancellation with sums of squares. */
  @Test
  public void testStableForValuesWithALargeOffset() {
    Random random = new Random(3);
    double[] values = new double[1000];
    double[] weights = new double[1000];
    RunningStatistics rs = new RunningStatistics();
    for (int i = 0; i < values.length; i++) {
      values[i] = 1.0e9 + random.nextDouble();
      weights[i] = 1.0;
      rs.addValue(values[i]);
    }
    double[] exact = exactStatistics(values, weights);
    assertEquals(exact[0], rs.getMean(), 1.0e-5);
    assertEquals(1.0, rs.getPopulationVariance() / exact[1], 1.0e-6);
    assertEquals(1.0, rs.getVariance() / exact[2], 1.0e-6);
  }

  /** Two weighted values worked by hand: the weighted mean is (1 + 9) / 4 = 2.5. */
  @Test
  public void testWeightedValues() {
    RunningStatistics rs = new RunningStatistics();
    rs.addValue(1.0, 1.0);
    rs.addValue(3.0, 3.0);
    assertEquals(2.5, rs.getMean(), TOLERANCE);
    assertEquals(4.0, rs.getWeight(), TOLERANCE);
    // The weighted sum of squared deviations is 1 * 1.5^2 + 3 * 0.5^2 = 3.
    assertEquals(0.75, rs.getPopulationVariance(), TOLERANCE);
    // With reliability weights the divisor is W - sum(w^2) / W = 4 - 10 / 4 = 1.5.
    assertEquals(2.0, rs.getVariance(), TOLERANCE);
    assertEquals(Math.sqrt(2.0), rs.getStandardDeviation(), TOLERANCE);
    // The count, sum, min and max do not depend on the weights.
    assertEquals(2L, rs.getCount());
    assertEquals(1L, rs.getDOF());
    assertEquals(4.0, rs.getSum(), TOLERANCE);
    assertEquals(1.0, rs.getMin(), 0.0);
    assertEquals(3.0, rs.getMax(), 0.0);
  }

  /** A single value has no sample variance, even when rounding makes W - sum(w^2) / W not exactly zero. */
  @Test
  public void testSingleWeightedValueHasNoSampleVariance() {
    for (double weight : new double[] {0.1, 0.3, 1.0, 3.7, 1.0e-3}) {
      RunningStatistics rs = new RunningStatistics();
      rs.addValue(2.5, weight);
      assertTrue("Variance for weight " + weight, Double.isNaN(rs.getVariance()));
      assertTrue(Double.isNaN(rs.getStandardDeviation()));
      assertEquals(2.5, rs.getMean(), 0.0);
      assertEquals(0.0, rs.getPopulationVariance(), 0.0);
      assertEquals(weight, rs.getWeight(), 0.0);
    }
  }

  /** Integer weights act as repeated values for the mean and the population variance. */
  @Test
  public void testIntegerWeightsAreRepeatedValues() {
    RunningStatistics weighted = new RunningStatistics();
    weighted.addValue(1.0, 3.0);
    weighted.addValue(2.0, 1.0);
    weighted.addValue(5.0, 2.0);
    RunningStatistics repeated = new RunningStatistics();
    for (double value : new double[] {1, 1, 1, 2, 5, 5}) {
      repeated.addValue(value);
    }
    assertEquals(2.5, weighted.getMean(), TOLERANCE);
    assertEquals(repeated.getMean(), weighted.getMean(), TOLERANCE);
    assertEquals(3.25, weighted.getPopulationVariance(), TOLERANCE);
    assertEquals(repeated.getPopulationVariance(), weighted.getPopulationVariance(), TOLERANCE);
    // The sample variance divisor for reliability weights is 6 - 14 / 6.
    assertEquals(19.5 / (6.0 - 14.0 / 6.0), weighted.getVariance(), TOLERANCE);
  }

  /** The mean and variances do not depend on the units of the weights. */
  @Test
  public void testWeightScaleDoesNotChangeTheResult() {
    double[] values = {1.0, 2.0, 4.0, 8.0, 16.0};
    double[] weights = {1.0, 3.0, 2.0, 0.5, 4.0};
    RunningStatistics base = new RunningStatistics();
    RunningStatistics scaled = new RunningStatistics();
    for (int i = 0; i < values.length; i++) {
      base.addValue(values[i], weights[i]);
      scaled.addValue(values[i], 7.5 * weights[i]);
    }
    assertEquals(base.getMean(), scaled.getMean(), 1.0e-13);
    assertEquals(base.getPopulationVariance(), scaled.getPopulationVariance(), 1.0e-12);
    assertEquals(base.getVariance(), scaled.getVariance(), 1.0e-12);
    assertEquals(7.5 * base.getWeight(), scaled.getWeight(), 1.0e-12);
  }

  @Test
  public void testEqualWeightsMatchUnweightedValues() {
    RunningStatistics unit = new RunningStatistics();
    RunningStatistics equal = new RunningStatistics();
    for (double value : KNOWN) {
      unit.addValue(value);
      equal.addValue(value, 4.0);
    }
    assertEquals(unit.getMean(), equal.getMean(), TOLERANCE);
    assertEquals(unit.getPopulationVariance(), equal.getPopulationVariance(), TOLERANCE);
    assertEquals(unit.getVariance(), equal.getVariance(), TOLERANCE);
    assertEquals(unit.getStandardDeviation(), equal.getStandardDeviation(), TOLERANCE);
  }

  /** Random values and weights against the exact weighted mean and variances. */
  @Test
  public void testRandomValuesAndWeightsAgainstExactResults() {
    Random random = new Random(11);
    for (int trial = 0; trial < 100; trial++) {
      int n = 2 + random.nextInt(200);
      double scale = Math.pow(10.0, random.nextInt(7) - 3);
      double offset = random.nextBoolean() ? 0.0 : 100.0 * scale * random.nextGaussian();
      boolean weighted = random.nextBoolean();
      double[] values = new double[n];
      double[] weights = new double[n];
      RunningStatistics rs = new RunningStatistics();
      for (int i = 0; i < n; i++) {
        values[i] = offset + scale * random.nextGaussian();
        weights[i] = weighted ? 0.1 + 5.0 * random.nextDouble() : 1.0;
        rs.addValue(values[i], weights[i]);
      }
      double[] exact = exactStatistics(values, weights);
      double spread = scale * 1.0e-9;
      assertEquals("Mean in trial " + trial, exact[0], rs.getMean(), Math.abs(offset) * 1.0e-14 + spread);
      assertEquals("Population variance in trial " + trial, 1.0, rs.getPopulationVariance() / exact[1], 1.0e-9);
      assertEquals("Variance in trial " + trial, 1.0, rs.getVariance() / exact[2], 1.0e-9);
      assertEquals(n, rs.getCount());
      assertEquals(n - 1, rs.getDOF());
    }
  }

  @Test
  public void testReset() {
    RunningStatistics used = new RunningStatistics();
    for (double value : new double[] {-7.0, 3.0, 11.0}) {
      used.addValue(value, 2.0);
    }
    // The sum of 0.1 leaves a nonzero compensation, which a reset must also discard.
    for (int i = 0; i < 1000; i++) {
      used.addValue(0.1, 1.0 + 0.001 * i);
    }
    used.reset();
    assertEquals(0L, used.getCount());
    assertEquals(-1L, used.getDOF());
    assertEquals(0.0, used.getMean(), 0.0);
    assertEquals(0.0, used.getSum(), 0.0);
    assertEquals(0.0, used.getWeight(), 0.0);
    assertEquals(Double.MAX_VALUE, used.getMin(), 0.0);
    assertEquals(-Double.MAX_VALUE, used.getMax(), 0.0);
    assertTrue(Double.isNaN(used.getVariance()));
    assertTrue(Double.isNaN(used.getPopulationVariance()));

    // A reset accumulator behaves exactly like a new one.
    RunningStatistics fresh = new RunningStatistics();
    for (double value : KNOWN) {
      used.addValue(value);
      fresh.addValue(value);
    }
    for (int i = 0; i < 10; i++) {
      used.addValue(0.1);
      fresh.addValue(0.1);
    }
    assertEquals(fresh.getMean(), used.getMean(), 0.0);
    assertEquals(fresh.getVariance(), used.getVariance(), 0.0);
    assertEquals(fresh.getPopulationVariance(), used.getPopulationVariance(), 0.0);
    assertEquals(fresh.getSum(), used.getSum(), 0.0);
    assertEquals(fresh.getWeight(), used.getWeight(), 0.0);
    assertEquals(fresh.getMin(), used.getMin(), 0.0);
    assertEquals(fresh.getMax(), used.getMax(), 0.0);
  }

  /** A value that is not finite is rejected and leaves the statistics unchanged. */
  @Test
  public void testRejectedValuesLeaveTheStatisticsUnchanged() {
    RunningStatistics rs = new RunningStatistics();
    rs.addValue(1.0);
    rs.addValue(2.0);
    rs.addValue(6.0);
    double[][] rejected = {
        {Double.NaN, 1.0}, {Double.POSITIVE_INFINITY, 1.0}, {Double.NEGATIVE_INFINITY, 1.0}, {1.0, Double.NaN}
    };
    for (double[] entry : rejected) {
      assertRejected(rs, entry[0], entry[1]);
      assertEquals(3L, rs.getCount());
      assertEquals(2L, rs.getDOF());
      assertEquals(3.0, rs.getMean(), TOLERANCE);
      assertEquals(9.0, rs.getSum(), TOLERANCE);
      assertEquals(3.0, rs.getWeight(), 0.0);
      assertEquals(1.0, rs.getMin(), 0.0);
      assertEquals(6.0, rs.getMax(), 0.0);
      assertEquals(7.0, rs.getVariance(), TOLERANCE);
    }
    // The accumulator is still usable.
    rs.addValue(4.0);
    assertEquals(4L, rs.getCount());
    assertEquals(3.25, rs.getMean(), TOLERANCE);
    assertRejected(new RunningStatistics(), Double.NaN, 1.0);
  }

  /** Assertions reject the value when they are enabled, and an exception otherwise. */
  private static void assertRejected(RunningStatistics rs, double value, double weight) {
    try {
      rs.addValue(value, weight);
    } catch (AssertionError e) {
      assertTrue("An assertion error is only expected when assertions are enabled", assertionsEnabled());
      return;
    } catch (IllegalArgumentException e) {
      assertFalse("The assertions would have rejected the value first", assertionsEnabled());
      return;
    }
    fail("Expected " + value + " with weight " + weight + " to be rejected");
  }

  private static boolean assertionsEnabled() {
    boolean enabled = false;
    assert enabled = true;
    return enabled;
  }

  /** The exact mean, population variance and sample variance (reliability weights). */
  static double[] exactStatistics(double[] x, double[] w) {
    MathContext mc = new MathContext(60);
    BigDecimal sumW = BigDecimal.ZERO;
    BigDecimal sumWX = BigDecimal.ZERO;
    BigDecimal sumW2 = BigDecimal.ZERO;
    for (int i = 0; i < x.length; i++) {
      BigDecimal wi = new BigDecimal(w[i]);
      sumW = sumW.add(wi);
      sumWX = sumWX.add(wi.multiply(new BigDecimal(x[i])));
      sumW2 = sumW2.add(wi.multiply(wi));
    }
    BigDecimal mean = sumWX.divide(sumW, mc);
    BigDecimal squares = BigDecimal.ZERO;
    for (int i = 0; i < x.length; i++) {
      BigDecimal d = new BigDecimal(x[i]).subtract(mean);
      squares = squares.add(new BigDecimal(w[i]).multiply(d).multiply(d));
    }
    BigDecimal populationVariance = squares.divide(sumW, mc);
    BigDecimal sampleVariance = squares.divide(sumW.subtract(sumW2.divide(sumW, mc)), mc);
    return new double[] {mean.doubleValue(), populationVariance.doubleValue(), sampleVariance.doubleValue()};
  }
}

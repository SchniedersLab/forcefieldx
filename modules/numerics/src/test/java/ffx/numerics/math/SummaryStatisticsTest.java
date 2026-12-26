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

import static ffx.numerics.math.RunningStatisticsTest.exactStatistics;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.Arrays;
import java.util.Locale;
import java.util.Random;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link SummaryStatistics}, including that it agrees with {@link RunningStatistics}.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class SummaryStatisticsTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-14;
  private static final double[] KNOWN = {2, 4, 4, 4, 5, 5, 7, 9};
  private static final double[] ONE_TO_TEN = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};

  private Locale locale;

  @Before
  public void setUsLocale() {
    // The descriptions use the default locale to format numbers.
    locale = Locale.getDefault();
    Locale.setDefault(Locale.US);
  }

  @After
  public void restoreLocale() {
    Locale.setDefault(locale);
  }

  /** The classic example with mean 5, population variance 4 and population standard deviation 2. */
  @Test
  public void testKnownValues() {
    SummaryStatistics ss = new SummaryStatistics(KNOWN);
    assertEquals(8L, ss.count);
    assertEquals(7L, ss.dof);
    assertEquals(5.0, ss.mean, TOLERANCE);
    assertEquals(40.0, ss.sum, TOLERANCE);
    assertEquals(8.0, ss.sumWeights, 0.0);
    assertEquals(2.0, ss.min, 0.0);
    assertEquals(9.0, ss.max, 0.0);
    assertEquals(4.0, ss.varPopulation, TOLERANCE);
    assertEquals(2.0, ss.sdPopulation, TOLERANCE);
    assertEquals(32.0 / 7.0, ss.var, TOLERANCE);
    assertEquals(Math.sqrt(32.0 / 7.0), ss.sd, TOLERANCE);
    assertEquals(ss.mean, ss.getMean(), 0.0);
    assertEquals(ss.var, ss.getVar(), 0.0);
    assertEquals(ss.sd, ss.getSd(), 0.0);
  }

  /** The last index is exclusive, and the stride selects every stride-th value from the first. */
  @Test
  public void testRangeAndStride() {
    double[] values = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    // From the first to the end.
    SummaryStatistics from = new SummaryStatistics(values, 4);
    assertEquals(6L, from.count);
    assertEquals(6.5, from.mean, TOLERANCE);
    // A range ends one before the last index.
    SummaryStatistics range = new SummaryStatistics(values, 2, 6);
    assertEquals(4L, range.count);
    assertEquals(3.5, range.mean, TOLERANCE);
    assertEquals(2.0, range.min, 0.0);
    assertEquals(5.0, range.max, 0.0);
    // The stride divides the range: values 2 and 5.
    SummaryStatistics even = new SummaryStatistics(values, 2, 8, 3);
    assertEquals(2L, even.count);
    assertEquals(3.5, even.mean, TOLERANCE);
    // The stride does not divide the range: values 1, 5 and 9.
    SummaryStatistics uneven = new SummaryStatistics(values, 1, 10, 4);
    assertEquals(3L, uneven.count);
    assertEquals(5.0, uneven.mean, TOLERANCE);
    assertEquals(1.0, uneven.min, 0.0);
    assertEquals(9.0, uneven.max, 0.0);
    assertEquals(15.0, uneven.sum, TOLERANCE);
    // A stride of one is the same as no stride.
    SummaryStatistics all = new SummaryStatistics(values, 0, 10, 1);
    assertEquals(10L, all.count);
    assertEquals(4.5, all.mean, TOLERANCE);
  }

  @Test
  public void testInvalidArguments() {
    double[] values = {1, 2, 3, 4};
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(null, null, 0, 1, 1));
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, -1, 4));
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, 4));
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, 2, 2));
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, 2, 1));
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, 0, 5));
    // The stride must be at least one.
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, 0, 4, 0));
    assertThrows(IllegalArgumentException.class, () -> new SummaryStatistics(values, 0, 4, -1));
    // The weights must cover the values that are used.
    assertThrows(IllegalArgumentException.class,
        () -> new SummaryStatistics(values, new double[] {1, 1, 1}, 0, 4, 1));
    // Weights that cover the range used are enough.
    assertEquals(2.0, new SummaryStatistics(values, new double[] {1, 1, 1}, 0, 3, 1).mean, TOLERANCE);
  }

  @Test
  public void testSingleObservation() {
    SummaryStatistics ss = new SummaryStatistics(new double[] {7.5});
    assertEquals(1L, ss.count);
    assertEquals(0L, ss.dof);
    assertEquals(7.5, ss.mean, 0.0);
    assertEquals(7.5, ss.sum, 0.0);
    assertEquals(7.5, ss.min, 0.0);
    assertEquals(7.5, ss.max, 0.0);
    assertEquals(1.0, ss.sumWeights, 0.0);
    assertTrue(Double.isNaN(ss.var));
    assertTrue(Double.isNaN(ss.sd));
    assertEquals(0.0, ss.varPopulation, 0.0);
    assertEquals(0.0, ss.sdPopulation, 0.0);
    assertEquals(" Summary of single observation: value is   7.5000000000000", ss.toString());
    assertThrows(IllegalArgumentException.class, ss::confidenceInterval);

    // The same value from a larger array and its weight.
    SummaryStatistics selected = new SummaryStatistics(new double[] {1, 2, 3}, new double[] {1, 4, 1}, 1, 2, 1);
    assertEquals(2.0, selected.mean, 0.0);
    assertEquals(4.0, selected.sumWeights, 0.0);
  }

  /** The maximum of negative values is the largest of them, not zero. */
  @Test
  public void testMinAndMaxOfNegativeValues() {
    SummaryStatistics ss = new SummaryStatistics(new double[] {-5, -3, -4});
    assertEquals(-5.0, ss.min, 0.0);
    assertEquals(-3.0, ss.max, 0.0);
    assertEquals(" Mean:    -4.000000 +/-    1.000000, Min/Max:    -5.000000/   -3.000000", ss.describe());

    // Only the values that are used count.
    SummaryStatistics subset = new SummaryStatistics(new double[] {10, -5, -3, 20, -4}, 1, 3);
    assertEquals(-5.0, subset.min, 0.0);
    assertEquals(-3.0, subset.max, 0.0);
  }

  /**
   * Energies of a few million kcal/mol must not trip an internal consistency check (an assertion
   * with an absolute tolerance of 1e-11 failed for most such data sets when assertions were enabled).
   */
  @Test
  public void testLargeValues() {
    for (double center : new double[] {-2949571.96883405, -94386303.0, 1.0e4}) {
      for (int seed = 0; seed < 20; seed++) {
        Random random = new Random(seed);
        double[] values = new double[1000];
        double[] weights = new double[values.length];
        for (int i = 0; i < values.length; i++) {
          values[i] = center + 5.0 * random.nextGaussian();
          weights[i] = 1.0;
        }
        SummaryStatistics ss = new SummaryStatistics(values);
        double[] exact = exactStatistics(values, weights);
        assertEquals(exact[0], ss.mean, Math.abs(center) * 1.0e-14);
        assertEquals(1.0, ss.var / exact[2], 1.0e-6);
        assertEquals(1.0, ss.varPopulation / exact[1], 1.0e-6);
        assertEquals(exact[0], ss.sum / ss.count, Math.abs(center) * 1.0e-14);
      }
    }
  }

  /** Two weighted values worked by hand: the weighted mean is (1 + 9) / 4 = 2.5. */
  @Test
  public void testWeightedValues() {
    SummaryStatistics ss = new SummaryStatistics(new double[] {1, 3}, new double[] {1, 3}, 0, 2, 1);
    assertEquals(2.5, ss.mean, TOLERANCE);
    assertEquals(4.0, ss.sumWeights, TOLERANCE);
    // The weighted sum of squared deviations is 3.
    assertEquals(0.75, ss.varPopulation, TOLERANCE);
    assertEquals(Math.sqrt(0.75), ss.sdPopulation, TOLERANCE);
    // The divisor is W - sum(w^2) / W = 4 - 10 / 4 = 1.5.
    assertEquals(2.0, ss.var, TOLERANCE);
    assertEquals(Math.sqrt(2.0), ss.sd, TOLERANCE);
    // The count, sum, min, max and degrees of freedom do not depend on the weights.
    assertEquals(2L, ss.count);
    assertEquals(1L, ss.dof);
    assertEquals(4.0, ss.sum, TOLERANCE);
    assertEquals(1.0, ss.min, 0.0);
    assertEquals(3.0, ss.max, 0.0);
  }

  /** The mean and variances do not depend on the units of the weights. */
  @Test
  public void testWeightScaleDoesNotChangeTheResult() {
    double[] values = {1, 2, 4, 8};
    SummaryStatistics unit = new SummaryStatistics(values, new double[] {1, 1, 1, 1}, 0, 4, 1);
    SummaryStatistics tens = new SummaryStatistics(values, new double[] {10, 10, 10, 10}, 0, 4, 1);
    SummaryStatistics unweighted = new SummaryStatistics(values);
    assertEquals(unweighted.var, unit.var, 0.0);
    assertEquals(unweighted.var, tens.var, 1.0e-13);
    assertEquals(unweighted.varPopulation, tens.varPopulation, 1.0e-13);
    assertEquals(unweighted.mean, tens.mean, 1.0e-13);
    assertEquals(40.0, tens.sumWeights, 0.0);

    double[] weights = {1.0, 3.0, 2.0, 0.5};
    double[] scaled = new double[weights.length];
    for (int i = 0; i < weights.length; i++) {
      scaled[i] = 7.5 * weights[i];
    }
    SummaryStatistics base = new SummaryStatistics(values, weights, 0, 4, 1);
    SummaryStatistics rescaled = new SummaryStatistics(values, scaled, 0, 4, 1);
    assertEquals(base.mean, rescaled.mean, 1.0e-13);
    assertEquals(base.var, rescaled.var, 1.0e-12);
    assertEquals(base.varPopulation, rescaled.varPopulation, 1.0e-12);
  }

  /** The weights are indexed like the values, whatever the first value and stride. */
  @Test
  public void testWeightsAreIndexedLikeTheValues() {
    double[] values = {100, 1, 100, 3, 100, 5};
    double[] weights = {9, 1, 9, 2, 9, 3};
    // Values 1, 3 and 5 with weights 1, 2 and 3: (1 + 6 + 15) / 6.
    SummaryStatistics ss = new SummaryStatistics(values, weights, 1, 6, 2);
    assertEquals(3L, ss.count);
    assertEquals(22.0 / 6.0, ss.mean, TOLERANCE);
    assertEquals(6.0, ss.sumWeights, 0.0);
    assertEquals(9.0, ss.sum, TOLERANCE);
  }

  /** Random values and weights against the exact weighted mean and variances. */
  @Test
  public void testRandomValuesAndWeightsAgainstExactResults() {
    Random random = new Random(17);
    for (int trial = 0; trial < 100; trial++) {
      int n = 2 + random.nextInt(200);
      double scale = Math.pow(10.0, random.nextInt(7) - 3);
      double offset = random.nextBoolean() ? 0.0 : 100.0 * scale * random.nextGaussian();
      boolean weighted = random.nextBoolean();
      double[] values = new double[n];
      double[] weights = new double[n];
      for (int i = 0; i < n; i++) {
        values[i] = offset + scale * random.nextGaussian();
        weights[i] = weighted ? 0.1 + 5.0 * random.nextDouble() : 1.0;
      }
      SummaryStatistics ss = new SummaryStatistics(values, weights, 0, n, 1);
      double[] exact = exactStatistics(values, weights);
      assertEquals("Mean in trial " + trial, exact[0], ss.mean, Math.abs(offset) * 1.0e-14 + scale * 1.0e-9);
      assertEquals("Population variance in trial " + trial, 1.0, ss.varPopulation / exact[1], 1.0e-9);
      assertEquals("Variance in trial " + trial, 1.0, ss.var / exact[2], 1.0e-9);
      assertEquals(n, ss.count);
      assertEquals(n - 1, ss.dof);
    }
  }

  /** A summary of the values and a summary of the same values added to a RunningStatistics agree. */
  @Test
  public void testMatchesRunningStatistics() {
    Random random = new Random(23);
    for (int trial = 0; trial < 50; trial++) {
      int n = 2 + random.nextInt(100);
      boolean weighted = random.nextBoolean();
      double[] values = new double[n];
      double[] weights = new double[n];
      RunningStatistics rs = new RunningStatistics();
      for (int i = 0; i < n; i++) {
        values[i] = -50.0 + 10.0 * random.nextGaussian();
        weights[i] = weighted ? 0.1 + 5.0 * random.nextDouble() : 1.0;
        rs.addValue(values[i], weights[i]);
      }
      SummaryStatistics fromArray = new SummaryStatistics(values, weights, 0, n, 1);
      SummaryStatistics fromRunning = new SummaryStatistics(rs);
      assertEquals(fromArray.count, fromRunning.count);
      assertEquals(fromArray.dof, fromRunning.dof);
      assertEquals(fromArray.mean, fromRunning.mean, 1.0e-13);
      assertEquals(fromArray.sum, fromRunning.sum, 1.0e-12);
      assertEquals(fromArray.sumWeights, fromRunning.sumWeights, 1.0e-12);
      assertEquals(fromArray.min, fromRunning.min, 0.0);
      assertEquals(fromArray.max, fromRunning.max, 0.0);
      assertEquals(fromArray.var, fromRunning.var, 1.0e-12 * fromArray.var);
      assertEquals(fromArray.sd, fromRunning.sd, 1.0e-12 * fromArray.sd);
      assertEquals(fromArray.varPopulation, fromRunning.varPopulation, 1.0e-12 * fromArray.varPopulation);
      assertEquals(fromArray.sdPopulation, fromRunning.sdPopulation, 1.0e-12 * fromArray.sdPopulation);
      // And with the confidence interval.
      assertEquals(fromArray.confidenceInterval(), fromRunning.confidenceInterval(),
          1.0e-12 * fromArray.confidenceInterval());
    }
  }

  @Test
  public void testSummaryOfRunningStatisticsWithoutValues() {
    RunningStatistics rs = new RunningStatistics();
    SummaryStatistics empty = new SummaryStatistics(rs);
    assertEquals(0L, empty.count);
    assertEquals(-1L, empty.dof);
    assertTrue(Double.isNaN(empty.var));
    assertThrows(IllegalArgumentException.class, empty::confidenceInterval);

    rs.addValue(4.0);
    SummaryStatistics single = new SummaryStatistics(rs);
    assertEquals(1L, single.count);
    assertEquals(4.0, single.mean, 0.0);
    assertTrue(Double.isNaN(single.sd));
    assertThrows(IllegalArgumentException.class, single::confidenceInterval);
  }

  /**
   * The half width of the confidence interval is the critical value of Student's t distribution
   * times the standard error of the mean. For the values 1 to 10 the standard deviation is 3.02765
   * and there are 9 degrees of freedom, with critical values from a table of the t distribution.
   */
  @Test
  public void testConfidenceInterval() {
    SummaryStatistics ss = new SummaryStatistics(ONE_TO_TEN);
    double standardError = ss.sd / Math.sqrt(10.0);
    assertEquals(3.0276503540974917 / Math.sqrt(10.0), standardError, 1.0e-12);
    // 95%: t(0.975, 9) = 2.262157162798205.
    assertEquals(2.262157162798205 * standardError, ss.confidenceInterval(), 1.0e-9);
    assertEquals(2.165850589668169, ss.confidenceInterval(), 1.0e-9);
    assertEquals(ss.confidenceInterval(0.05), ss.confidenceInterval(), 0.0);
    // 99%: t(0.995, 9) = 3.2498355415921.
    assertEquals(3.2498355415921 * standardError, ss.confidenceInterval(0.01), 1.0e-9);
    // 90%: t(0.95, 9) = 1.833112932653.
    assertEquals(1.833112932653 * standardError, ss.confidenceInterval(0.10), 1.0e-9);
    // A wider confidence level gives a wider interval, and it is a positive half width.
    assertTrue(ss.confidenceInterval(0.01) > ss.confidenceInterval(0.05));
    assertTrue(ss.confidenceInterval(0.05) > ss.confidenceInterval(0.10));
    assertTrue(ss.confidenceInterval(0.10) > 0.0);
  }

  /** With one degree of freedom, t(0.975, 1) = 12.7062047361747 and the half width is t * |a - b| / 2. */
  @Test
  public void testConfidenceIntervalOfTwoValues() {
    SummaryStatistics ss = new SummaryStatistics(new double[] {1.0, 3.0});
    assertEquals(12.7062047361747, ss.confidenceInterval(), 1.0e-9);
  }

  /** For many values the critical value approaches the normal 1.96. */
  @Test
  public void testConfidenceIntervalOfManyValuesApproachesTheNormalValue() {
    Random random = new Random(5);
    double[] values = new double[20001];
    for (int i = 0; i < values.length; i++) {
      values[i] = random.nextGaussian();
    }
    SummaryStatistics ss = new SummaryStatistics(values);
    double ratio = ss.confidenceInterval() / (ss.sd / Math.sqrt(values.length));
    assertEquals(1.96, ratio, 1.0e-3);
  }

  @Test
  public void testDescribeAndToString() {
    SummaryStatistics ss = new SummaryStatistics(new double[] {1, 2, 3});
    assertEquals(" Mean:     2.000000 +/-    1.000000, Min/Max:     1.000000/    3.000000", ss.describe());
    String description = ss.toString();
    assertTrue(description, description.startsWith(" Summary of 3 observations: sum is"));
    assertTrue(description, description.contains("Sample standard deviation:"));
    assertTrue(description, description.contains("(dof = 2)"));
    assertTrue(description, description.contains("Population standard deviation:"));
    // A description is built from the same values by an accumulator.
    RunningStatistics rs = new RunningStatistics();
    Arrays.stream(new double[] {1, 2, 3}).forEach(rs::addValue);
    assertEquals(description, new SummaryStatistics(rs).toString());
  }
}

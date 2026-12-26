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
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.Arrays;
import java.util.Locale;
import java.util.Random;
import org.apache.commons.math3.distribution.TDistribution;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link BootStrapStatistics}. The resampling is random, so the tests either use data
 * whose resampled means are known exactly (constant values), or a seeded {@link Random} and
 * tolerances several standard deviations wide.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class BootStrapStatisticsTest extends FFXTest {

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

  /** Twenty values: ten zeros followed by ten hundreds. */
  private static double[] zerosThenHundreds() {
    double[] values = new double[20];
    Arrays.fill(values, 10, 20, 100.0);
    return values;
  }

  private static double[] gaussian(int n, long seed) {
    Random random = new Random(seed);
    double[] values = new double[n];
    for (int i = 0; i < n; i++) {
      values[i] = random.nextGaussian();
    }
    return values;
  }

  @Test
  public void testSameSeedGivesTheSameResult() {
    double[] values = gaussian(200, 1);
    BootStrapStatistics a = new BootStrapStatistics(values, null, 0, 200, 1, new Random(42));
    BootStrapStatistics b = new BootStrapStatistics(values, null, 0, 200, 1, new Random(42));
    BootStrapStatistics c = new BootStrapStatistics(values, null, 0, 200, 1, new Random(43));
    assertEquals(a.mean, b.mean, 0.0);
    assertEquals(a.sd, b.sd, 0.0);
    assertEquals(a.var, b.var, 0.0);
    assertEquals(a.min, b.min, 0.0);
    assertEquals(a.max, b.max, 0.0);
    assertEquals(a.sum, b.sum, 0.0);
    assertNotEquals(a.mean, c.mean, 0.0);
    assertNotEquals(a.sd, c.sd, 0.0);
  }

  /** Only the values from first to last (exclusive) by stride are resampled. */
  @Test
  public void testOnlyTheSelectedValuesAreResampled() {
    double[] values = zerosThenHundreds();
    Random random = new Random(1);
    // The upper half is all 100, so every resampled mean is 100.
    BootStrapStatistics upper = new BootStrapStatistics(values, null, 10, 20, 1, random);
    assertEquals(10L, upper.count);
    assertEquals(100.0, upper.mean, 0.0);
    assertEquals(100.0, upper.min, 0.0);
    assertEquals(100.0, upper.max, 0.0);
    assertEquals(0.0, upper.sd, 0.0);
    // The last value is exclusive, so a range that stops at 10 has no hundreds.
    BootStrapStatistics lower = new BootStrapStatistics(values, null, 0, 10, 1, random);
    assertEquals(10L, lower.count);
    assertEquals(0.0, lower.mean, 0.0);
    assertEquals(0.0, lower.max, 0.0);

    // Every second value starting at 0 or at 1.
    double[] alternating = new double[20];
    for (int i = 0; i < 20; i += 2) {
      alternating[i] = 100.0;
    }
    BootStrapStatistics even = new BootStrapStatistics(alternating, null, 0, 20, 2, random);
    assertEquals(10L, even.count);
    assertEquals(100.0, even.mean, 0.0);
    assertEquals(100.0, even.min, 0.0);
    BootStrapStatistics odd = new BootStrapStatistics(alternating, null, 1, 20, 2, random);
    assertEquals(10L, odd.count);
    assertEquals(0.0, odd.mean, 0.0);
    assertEquals(0.0, odd.max, 0.0);

    // The stride does not divide the range: the values at 1, 5 and 9.
    double[] values10 = {-1000, 7, -1000, -1000, -1000, 7, -1000, -1000, -1000, 7};
    BootStrapStatistics uneven = new BootStrapStatistics(values10, null, 1, 10, 4, random);
    assertEquals(3L, uneven.count);
    assertEquals(7.0, uneven.mean, 0.0);
    assertEquals(7.0, uneven.min, 0.0);
    assertEquals(7.0, uneven.max, 0.0);
  }

  /** Each constructor selects its values in the same way as in SummaryStatistics. */
  @Test
  public void testConstructorsSelectValues() {
    double[] values = zerosThenHundreds();
    assertEquals(100.0, new BootStrapStatistics(values, 10).mean, 0.0);
    assertEquals(100.0, new BootStrapStatistics(values, 10, 20).mean, 0.0);
    assertEquals(0.0, new BootStrapStatistics(values, 0, 10).mean, 0.0);
    assertEquals(100.0, new BootStrapStatistics(values, 10, 20, 3).mean, 0.0);
    assertEquals(100.0, new BootStrapStatistics(values, null, 10, 20, 3).mean, 0.0);
    assertEquals(10L, new BootStrapStatistics(values, 10).count);
    assertEquals(4L, new BootStrapStatistics(values, 10, 20, 3).count);
    assertEquals(20L, new BootStrapStatistics(values).count);
  }

  @Test
  public void testInvalidArguments() {
    double[] values = {1, 2, 3, 4};
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(null, null, 0, 1, 1));
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(values, -1, 4));
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(values, 4));
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(values, 2, 2));
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(values, 0, 5));
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(values, 0, 4, 0));
    assertThrows(IllegalArgumentException.class, () -> new BootStrapStatistics(values, 0, 4, -2));
    assertThrows(IllegalArgumentException.class,
        () -> new BootStrapStatistics(values, new double[] {1, 1, 1}, 0, 4, 1));
  }

  @Test
  public void testSingleObservation() {
    BootStrapStatistics single = new BootStrapStatistics(new double[] {7.5});
    assertEquals(1L, single.count);
    assertEquals(0L, single.dof);
    assertEquals(7.5, single.mean, 0.0);
    assertEquals(7.5, single.min, 0.0);
    assertEquals(7.5, single.max, 0.0);
    assertEquals(1.0, single.sumWeights, 0.0);
    assertTrue(Double.isNaN(single.var));
    assertTrue(Double.isNaN(single.sd));
    assertThrows(IllegalArgumentException.class, single::confidenceInterval);

    // The single observation is the one at first, with its own weight.
    BootStrapStatistics selected = new BootStrapStatistics(new double[] {1, 2, 3}, new double[] {5, 6, 7}, 2, 3, 1);
    assertEquals(1L, selected.count);
    assertEquals(3.0, selected.mean, 0.0);
    assertEquals(3.0, selected.min, 0.0);
    assertEquals(3.0, selected.sum, 0.0);
    assertEquals(7.0, selected.sumWeights, 0.0);
  }

  /** A source of randomness that returns a prepared sequence of indices and records the bounds. */
  private static class ScriptedRandom extends Random {

    private final int[] script;
    private int position = 0;
    private int calls = 0;
    private boolean boundsAreAsExpected = true;
    private final int expectedBound;

    ScriptedRandom(int expectedBound, int... script) {
      this.expectedBound = expectedBound;
      this.script = script;
    }

    @Override
    public int nextInt(int bound) {
      calls++;
      if (bound != expectedBound) {
        boundsAreAsExpected = false;
      }
      return script[position++ % script.length];
    }
  }

  /**
   * With a scripted source of randomness the resampled means are known exactly: every observation
   * is drawn once per resample, from the values at first, first + stride, and so on.
   */
  @Test
  public void testResamplingWithAScriptedRandom() {
    // The observations 10, 20, 30 and 40 are the values at 1, 3, 5 and 7.
    double[] values = {-1, 10, -1, 20, -1, 30, -1, 40};
    // Resample b draws observation b four times, so the resampled means are 10, 20, 30 and 40.
    ScriptedRandom random = new ScriptedRandom(4, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3);
    BootStrapStatistics bs = new BootStrapStatistics(values, null, 1, 8, 2, random);
    // There is one resample for each observation, and each one draws one value for each observation.
    assertEquals(16, random.calls);
    assertTrue("The draws are from the number of observations", random.boundsAreAsExpected);
    assertEquals(4L, bs.count);
    assertEquals(3L, bs.dof);
    assertEquals(25.0, bs.mean, 1.0e-13);
    assertEquals(100.0, bs.sum, 1.0e-13);
    assertEquals(10.0, bs.min, 0.0);
    assertEquals(40.0, bs.max, 0.0);
    // The sample variance of 10, 20, 30 and 40.
    assertEquals(500.0 / 3.0, bs.var, 1.0e-12);
    assertEquals(Math.sqrt(500.0 / 3.0), bs.sd, 1.0e-12);
    assertEquals(125.0, bs.varPopulation, 1.0e-12);

    // The weights belong to the observations: 1, 2, 3 and 4 at the same indices as the values.
    double[] weights = {9, 1, 9, 2, 9, 3, 9, 4};
    // Resample b draws observation b twice and observation b + 1 (cyclically) twice.
    ScriptedRandom weightedRandom = new ScriptedRandom(4, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 0, 0);
    BootStrapStatistics weighted = new BootStrapStatistics(values, weights, 1, 8, 2, weightedRandom);
    double[] means = {(1 * 10.0 + 2 * 20.0) / 3.0, (2 * 20.0 + 3 * 30.0) / 5.0, (3 * 30.0 + 4 * 40.0) / 7.0,
        (4 * 40.0 + 1 * 10.0) / 5.0};
    double mean = (means[0] + means[1] + means[2] + means[3]) / 4.0;
    double squares = 0.0;
    for (double value : means) {
      squares += (value - mean) * (value - mean);
    }
    assertEquals(mean, weighted.mean, 1.0e-12);
    assertEquals(squares / 3.0, weighted.var, 1.0e-12);
    assertEquals(Math.min(Math.min(means[0], means[1]), Math.min(means[2], means[3])), weighted.min, 1.0e-12);
    assertEquals(Math.max(Math.max(means[0], means[1]), Math.max(means[2], means[3])), weighted.max, 1.0e-12);
  }

  @Test
  public void testConstantValues() {
    double[] values = new double[50];
    Arrays.fill(values, 3.5);
    BootStrapStatistics bs = new BootStrapStatistics(values);
    assertEquals(50L, bs.count);
    assertEquals(49L, bs.dof);
    assertEquals(3.5, bs.mean, 0.0);
    assertEquals(3.5, bs.min, 0.0);
    assertEquals(3.5, bs.max, 0.0);
    assertEquals(0.0, bs.sd, 0.0);
    assertEquals(0.0, bs.var, 0.0);
    assertEquals(0.0, bs.confidenceInterval(), 0.0);
  }

  /** The standard deviation of the resampled means is the standard error of the mean. */
  @Test
  public void testStandardDeviationIsTheStandardErrorOfTheMean() {
    int n = 400;
    double[] values = gaussian(n, 7);
    SummaryStatistics summary = new SummaryStatistics(values);
    double standardError = summary.sd / Math.sqrt(n);

    BootStrapStatistics bs = new BootStrapStatistics(values, null, 0, n, 1, new Random(3));
    assertEquals(n, bs.count);
    assertEquals(n - 1, bs.dof);
    // With n resamples the standard deviation is known to about 1 / sqrt(2 n) = 3.5%.
    assertEquals(standardError, bs.sd, 0.15 * standardError);
    assertEquals(bs.var, bs.sd * bs.sd, 1.0e-15);
    assertEquals(bs.sd, bs.getSd(), 0.0);
    assertEquals(bs.var, bs.getVar(), 0.0);
    // The mean of the resampled means is the mean of the values to a small fraction of the standard error.
    assertEquals(summary.mean, bs.mean, 0.25 * standardError);
    assertEquals(bs.mean, bs.getMean(), 0.0);

    // Averaged over many resamplings the standard error is reproduced to 3%.
    double total = 0.0;
    int repeats = 20;
    for (int seed = 0; seed < repeats; seed++) {
      total += new BootStrapStatistics(values, null, 0, n, 1, new Random(100 + seed)).sd;
    }
    assertEquals(standardError, total / repeats, 0.03 * standardError);
  }

  /** The half width is the t critical value times the standard error, which is already the standard deviation. */
  @Test
  public void testConfidenceInterval() {
    int n = 400;
    double[] values = gaussian(n, 7);
    BootStrapStatistics bs = new BootStrapStatistics(values, null, 0, n, 1, new Random(3));
    double critical = new TDistribution(bs.dof).inverseCumulativeProbability(0.975);
    assertEquals(1.966, critical, 1.0e-3);
    assertEquals(critical * bs.sd, bs.confidenceInterval(), 1.0e-12);
    assertEquals(bs.confidenceInterval(0.05), bs.confidenceInterval(), 0.0);
    // It agrees with the interval from the mean's analytical standard error.
    SummaryStatistics summary = new SummaryStatistics(values);
    assertEquals(summary.confidenceInterval(), bs.confidenceInterval(), 0.15 * summary.confidenceInterval());
    // A wider level gives a wider interval, and it is a positive half width.
    assertTrue(bs.confidenceInterval(0.01) > bs.confidenceInterval(0.05));
    assertTrue(bs.confidenceInterval(0.05) > bs.confidenceInterval(0.10));
    assertTrue(bs.confidenceInterval(0.10) > 0.0);
  }

  /** The resampled means use the weights, which are indexed like the values. */
  @Test
  public void testWeightedValues() {
    // One hundred 0s with weight 1 and one hundred 10s with weight 3: the weighted mean is 7.5.
    double[] values = new double[200];
    double[] weights = new double[200];
    for (int i = 0; i < 200; i++) {
      values[i] = i < 100 ? 0.0 : 10.0;
      weights[i] = i < 100 ? 1.0 : 3.0;
    }
    BootStrapStatistics bs = new BootStrapStatistics(values, weights, 0, 200, 1, new Random(9));
    assertEquals(7.5, bs.mean, 0.15);
    // The resampled means are all between the smallest and largest values.
    assertTrue(bs.min > 0.0);
    assertTrue(bs.max < 10.0);

    // Weights and values from the same indices when the first value and the stride are used.
    int n = 600;
    double[] pattern = new double[n];
    double[] patternWeights = new double[n];
    double[] valuesByIndex = {50, 1, 50, 3, 50, 5};
    double[] weightsByIndex = {9, 1, 9, 2, 9, 3};
    for (int i = 0; i < n; i++) {
      pattern[i] = valuesByIndex[i % 6];
      patternWeights[i] = weightsByIndex[i % 6];
    }
    // The odd indices hold the values 1, 3 and 5 with the weights 1, 2 and 3: (1 + 6 + 15) / 6.
    BootStrapStatistics odd = new BootStrapStatistics(pattern, patternWeights, 1, n, 2, new Random(9));
    assertEquals(300L, odd.count);
    assertEquals(22.0 / 6.0, odd.mean, 0.05);
    assertTrue(odd.min >= 1.0);
    assertTrue(odd.max <= 5.0);
  }

  @Test
  public void testDescription() {
    BootStrapStatistics bs = new BootStrapStatistics(gaussian(50, 2), null, 0, 50, 1, new Random(4));
    String description = bs.toString();
    assertTrue(description, description.startsWith(" Bootstrap summary of the mean of 50 observations:"));
    assertTrue(description, description.contains("(dof = 49)"));
    assertTrue(bs.describe(), bs.describe().startsWith(" Mean:"));
    assertEquals(" Summary of single observation: value is   2.5000000000000",
        new BootStrapStatistics(new double[] {2.5}).toString());
  }

  /** The constructors without a Random use a new source of randomness each time. */
  @Test
  public void testUnseededResultsAreRandomButConsistent() {
    int n = 400;
    double[] values = gaussian(n, 7);
    SummaryStatistics summary = new SummaryStatistics(values);
    double standardError = summary.sd / Math.sqrt(n);
    BootStrapStatistics first = new BootStrapStatistics(values);
    BootStrapStatistics second = new BootStrapStatistics(values);
    assertNotEquals(first.mean, second.mean, 0.0);
    // The mean of the resampled means is within 0.5 standard errors (10 of its own) of the mean.
    assertEquals(summary.mean, first.mean, 0.5 * standardError);
    assertEquals(summary.mean, second.mean, 0.5 * standardError);
    assertEquals(standardError, first.sd, 0.25 * standardError);
  }
}

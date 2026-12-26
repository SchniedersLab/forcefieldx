//******************************************************************************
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
//******************************************************************************
package ffx.numerics.math;

import org.apache.commons.math3.distribution.TDistribution;

import javax.annotation.Nullable;
import java.util.Random;

import static java.lang.String.format;
import static java.util.Arrays.fill;
import static org.apache.commons.math3.util.FastMath.sqrt;

/**
 * The BootStrapStatistics class uses bootstrapping to estimate statistics from a
 * given population.
 *
 * <p>The observations (the values from first to last by stride) are resampled with replacement,
 * once for each observation, and the (weighted) mean of every resample is recorded. The statistics
 * are those of this distribution of resampled means: {@link #mean} is its mean, an estimate of the
 * mean of the observations, and {@link #sd} and {@link #var} are its standard deviation and
 * variance, which are the bootstrap standard error of the mean and its square. The remaining
 * values (min, max, sum, sumWeights, varPopulation, sdPopulation and dof) also describe the
 * resampled means, with {@link #count} the number of observations.
 *
 * <p>The result is random unless a seeded {@link Random} is supplied.
 *
 * @author Michael J. Schnieders
 * @author Rose Gogal
 * @since 1.0
 */
public class BootStrapStatistics {

  // Weight-sensitive values.
  /**
   * The mean value.
   */
  public final double mean;
  /**
   * The variance.
   */
  public final double var;
  /**
   * The population variance.
   */
  public final double varPopulation;
  /**
   * The standard deviation.
   */
  public final double sd;
  /**
   * The population standard deviation.
   */
  public final double sdPopulation;
  /**
   * The sum of all weights.
   */
  public final double sumWeights;

  // Weight-insensitive values.
  /**
   * The minimum value.
   */
  public final double min;
  /**
   * The maximum value.
   */
  public final double max;
  /**
   * The number of entries.
   */
  public final long count;
  /**
   * The sum of all values.
   */
  public final double sum;
  /**
   * The number of degrees of freedom.
   */
  public final long dof;
  private final TDistribution tDist;
  private final String descString;

  /**
   * Constructs a static summary of a statistic from provided values. Assumes weights are all
   * constant (1.0). Assumes all values will be used.
   *
   * @param values Values to summarize.
   */
  public BootStrapStatistics(double[] values) {
    this(values, null, 0, values.length, 1);
  }

  /**
   * Constructs a static summary of a statistic from provided values. Assumes weights are all
   * constant (1.0). Assumes all values from first to end will be used.
   *
   * @param values Values to summarize.
   * @param first  First value to use.
   */
  public BootStrapStatistics(double[] values, int first) {
    this(values, null, first, values.length, 1);
  }

  /**
   * Constructs a static summary of a statistic from provided values. Assumes weights are all
   * constant (1.0). Assumes a stride of 1.
   *
   * @param values Values to summarize.
   * @param first  First value to use.
   * @param last   Last value to use.
   */
  public BootStrapStatistics(double[] values, int first, int last) {
    this(values, null, first, last, 1);
  }

  /**
   * Constructs a static summary of a statistic from provided values. Assumes weights are all
   * constant (1.0).
   *
   * @param values Values to summarize.
   * @param first  First value to use.
   * @param last   Last value to use.
   * @param stride Stride between values used.
   */
  public BootStrapStatistics(double[] values, int first, int last, int stride) {
    this(values, null, first, last, stride);
  }

  /**
   * Constructs a static summary of a statistic from provided values.
   *
   * @param values  Values to summarize.
   * @param weights Weights for each value.
   * @param first   First value to use.
   * @param last    Last value to use.
   * @param stride  Stride between values used.
   */
  public BootStrapStatistics(double[] values, @Nullable double[] weights, int first, int last, int stride) {
    this(values, weights, first, last, stride, new Random());
  }

  /**
   * Constructs a static summary of a statistic from provided values, using the given source of
   * randomness (for example a seeded one, for reproducible results).
   *
   * @param values  Values to summarize.
   * @param weights Weights for each value, indexed like the values (null for weights of 1.0).
   * @param first   First value to use.
   * @param last    One past the last value to use (exclusive).
   * @param stride  Stride between values used (at least 1).
   * @param random  Source of randomness for the resampling.
   */
  public BootStrapStatistics(double[] values, @Nullable double[] weights, int first, int last, int stride,
                             Random random) {
    if (values == null) {
      throw new IllegalArgumentException(" Cannot have null values!");
    }
    int nValues = getNumberOfValues(values, first, last);
    if (stride < 1) {
      throw new IllegalArgumentException(format(" The stride %d must be at least 1.", stride));
    }

    if (weights == null) {
      weights = new double[nValues];
      fill(weights, 1.0);
    } else if (weights.length < last) {
      throw new IllegalArgumentException(
          format(" The %d weights do not cover the values up to %d.", weights.length, last));
    }

    int tempCount = (last - first);
    if (tempCount % stride == 0) {
      count = tempCount / stride;
    } else {
      count = (tempCount / stride) + 1;
    }
    assert count > 0;

    if (count == 1) {
      mean = values[first];
      var = Double.NaN;
      varPopulation = 0;
      sd = Double.NaN;
      sdPopulation = 0;
      min = mean;
      max = mean;
      sum = mean;
      sumWeights = weights[first];
      dof = 0;
      tDist = null;
      descString = format(" Summary of single observation: value is %17.14g", mean);
    } else {
      // Collect Bootstrap Results
      RunningStatistics runningStatistics = getRunningStatistics(values, weights, first, stride, random);
      min = runningStatistics.getMin();
      max = runningStatistics.getMax();
      mean = runningStatistics.getMean();
      sum = runningStatistics.getSum();
      sumWeights = runningStatistics.getWeight();
      varPopulation = runningStatistics.getPopulationVariance();
      sdPopulation = runningStatistics.getPopulationStandardDeviation();
      dof = runningStatistics.getDOF();
      var = runningStatistics.getVariance();
      sd = runningStatistics.getStandardDeviation();
      tDist = new TDistribution(dof);
      descString = format(
          " Bootstrap summary of the mean of %d observations: sum is %17.14g, mean is %17.14g, min is %17.14g, "
              + "max is %17.14g, and the sum of weights is %17.14g"
              + "\nSample standard deviation: %17.14g (dof = %d)"
              + "\nPopulation standard deviation: %17.14g (dof = %d)",
          count, sum, mean, min, max, sumWeights, sd, dof, sdPopulation, count);
    }
  }

  private RunningStatistics getRunningStatistics(double[] values, double[] weights, int first, int stride,
                                                 Random random) {
    RunningStatistics bootstrapRunningStatistics = new RunningStatistics();

    for (int bs = 0; bs < count; bs++) {
      // Collect the mean for one Bootstrap round.
      RunningStatistics bootstrapRound = new RunningStatistics();
      for (int i = 0; i < count; i++) {
        // Draw one of the observations, which are the values at first, first + stride, ...
        int j = first + stride * random.nextInt((int) count);
        bootstrapRound.addValue(values[j], weights[j]);
      }
      // Add the mean from this round.
      bootstrapRunningStatistics.addValue(bootstrapRound.getMean());
    }
    return bootstrapRunningStatistics;
  }

  private static int getNumberOfValues(double[] values, int first, int last) {
    int nValues = values.length;

    if (first < 0 || first > (nValues - 1)) {
      throw new IllegalArgumentException(
          format(" First entry %d was not in valid range 0-%d (0 to length of values - 1)",
              first, nValues - 1));
    }
    if (last <= first || last > nValues) {
      throw new IllegalArgumentException(
          format(" Last entry %d was not in valid range %d-%d (first+1 to length of values",
              last, (first + 1), nValues));
    }
    return nValues;
  }

  /**
   * Computes a 95% confidence interval based on a Student's T-distribution.
   *
   * @return The half width of the 95% confidence interval of the mean.
   */
  public double confidenceInterval() {
    return confidenceInterval(0.05);
  }

  /**
   * Computes a confidence interval based on a Student's T-distribution.
   *
   * @param alpha Alpha (e.g. 0.05 for a 95% CI).
   * @return The half width of the confidence interval of the mean, so the mean +/- this value.
   */
  public double confidenceInterval(double alpha) {
    if (tDist == null) {
      throw new IllegalArgumentException(
          " Cannot calculate confidence intervals when there are no degrees of freedom!");
    }
    // The two-sided critical value is the 1 - alpha/2 quantile. The standard deviation is already
    // the standard error of the mean, so it is not divided by the square root of the count again.
    double critVal = tDist.inverseCumulativeProbability(1.0 - 0.5 * alpha);
    return critVal * sd;
  }

  /**
   * The mean.
   *
   * @return Return the mean.
   */
  public double getMean() {
    return mean;
  }

  /**
   * The standard deviation of the resampled means, the bootstrap standard error of the mean.
   *
   * @return Return the standard deviation.
   */
  public double getSd() {
    return sd;
  }

  /**
   * The variance of the resampled means, the square of the bootstrap standard error of the mean.
   *
   * @return Return the variance.
   */
  public double getVar() {
    return var;
  }

  /**
   * ${@inheritDoc}
   */
  @Override
  public String toString() {
    return descString;
  }

  /**
   * Describe the Summary Statistics.
   *
   * @return Return the description.
   */
  public String describe() {
    return format(" Mean: %12.6f +/-%12.6f, Min/Max: %12.6f/%12.6f", mean, sd, min, max);
  }

}

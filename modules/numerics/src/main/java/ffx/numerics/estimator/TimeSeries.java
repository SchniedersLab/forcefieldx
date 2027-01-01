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
package ffx.numerics.estimator;

import java.util.Arrays;

import static java.lang.Math.rint;

/**
 * Find independent samples in a time series, such as the energy differences of successive snapshots of a
 * simulation. Uncertainties are too small if correlated samples are treated as independent.
 * <p>
 * The statistical inefficiency g is the number of successive samples that are worth one independent sample. It
 * is calculated as in pymbar (the timeseries module, without its fast and conservative options), following
 * J. D. Chodera, W. C. Swope, J. W. Pitera, C. Seok and K. A. Dill, J. Chem. Theory Comput. 2007, 3, 26-41.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class TimeSeries {

  /**
   * The correlation function is included up to this time even if it is negative.
   */
  private static final int MINIMUM_TIME = 3;

  private TimeSeries() {
  }

  /**
   * Compute the statistical inefficiency, 1 + 2 * (the sum of the correlation function until it crosses zero).
   *
   * @param values The values in the order of time.
   * @return The statistical inefficiency, which is at least 1. It is 1 if all values are equal.
   */
  public static double statisticalInefficiency(double[] values) {
    int n = values.length;
    double mean = Arrays.stream(values).average().orElse(0.0);
    double[] d = Arrays.stream(values).map(v -> v - mean).toArray();
    double variance = Arrays.stream(d).map(v -> v * v).sum() / n;
    if (!(variance > 0.0)) {
      return 1.0;
    }
    double g = 1.0;
    for (int t = 1; t < n - 1; t++) {
      double sum = 0.0;
      for (int i = 0; i < n - t; i++) {
        sum += d[i] * d[i + t];
      }
      double correlation = sum / ((n - t) * variance);
      if (correlation <= 0.0 && t > MINIMUM_TIME) {
        break;
      }
      g += 2.0 * correlation * (1.0 - (double) t / n);
    }
    return Math.max(1.0, g);
  }

  /**
   * Choose samples that are spaced by the statistical inefficiency.
   *
   * @param n The number of samples.
   * @param g The statistical inefficiency (at least 1).
   * @return The indices of the independent samples.
   */
  public static int[] independentSamples(int n, double g) {
    int[] indices = new int[n];
    int count = 0;
    for (int i = 0; i < n; i++) {
      // Ties are rounded to the even neighbor, like pymbar.
      int index = (int) rint(i * g);
      if (index >= n) {
        break;
      }
      if (count == 0 || index != indices[count - 1]) {
        indices[count++] = index;
      }
    }
    return Arrays.copyOf(indices, count);
  }
}

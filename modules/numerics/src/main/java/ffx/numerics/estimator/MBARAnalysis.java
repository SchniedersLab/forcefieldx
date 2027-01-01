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

import ffx.numerics.estimator.MultistateBennettAcceptanceRatio.SeedType;
import ffx.utilities.Constants;

import javax.annotation.Nullable;
import java.util.Arrays;

/**
 * Analyze the energies of several simulated states with MBAR, and check if the result can be trusted: the
 * correlation between snapshots, the overlap between neighboring states, and the change of the result if only
 * the first or second half of each simulation, or every other state, is used.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MBARAnalysis {

  /**
   * Neighboring states should have at least this overlap. See P. V. Klimovich, M. R. Shirts and D. L. Mobley,
   * J. Comput. Aided Mol. Des. 2015, 29, 397-411.
   */
  public static final double MINIMUM_OVERLAP = 0.03;
  /**
   * All snapshots are used for states with no more than this number.
   */
  private static final int MINIMUM_SNAPSHOTS = 10;

  private final double[] lambdas;
  private final double[] temperatures;
  private final double tolerance;
  private final SeedType seedType;
  /**
   * The energies [sampled state][evaluated state][snapshot], without missing snapshots.
   */
  private final double[][][] energies;
  /**
   * The statistical inefficiency of each state.
   */
  private final double[] inefficiency;
  /**
   * The energies of the independent snapshots.
   */
  private final double[][][] independent;

  /**
   * Analyze the energies of several states.
   *
   * @param lambdas      The lambda value of each state.
   * @param energies     The energies in kcal/mol [sampled state][evaluated state][snapshot]. Missing snapshots at the
   *                     end of a state are NaN.
   * @param temperatures The temperature of each state (K).
   * @param tolerance    The MBAR convergence tolerance.
   * @param seedType     The initial guess for MBAR.
   */
  public MBARAnalysis(double[] lambdas, double[][][] energies, double[] temperatures, double tolerance,
                      SeedType seedType) {
    this.lambdas = lambdas.clone();
    this.temperatures = temperatures.clone();
    this.tolerance = tolerance;
    this.seedType = seedType;
    int nStates = lambdas.length;
    this.energies = new double[nStates][][];
    for (int i = 0; i < nStates; i++) {
      int n = 0;
      while (n < energies[i][i].length && !Double.isNaN(energies[i][i][n])) {
        n++;
      }
      this.energies[i] = range(energies[i], 0, n);
    }
    inefficiency = new double[nStates];
    independent = new double[nStates][][];
    for (int i = 0; i < nStates; i++) {
      inefficiency[i] = inefficiency(this.energies[i], i, this.temperatures);
      independent[i] = independent(this.energies[i], inefficiency[i]);
    }
  }

  /**
   * Get the number of snapshots of each state.
   *
   * @return The number of snapshots.
   */
  public int[] getSnapshots() {
    return count(energies);
  }

  /**
   * Get the number of independent snapshots of each state.
   *
   * @return The number of independent snapshots.
   */
  public int[] getIndependentSnapshots() {
    return count(independent);
  }

  /**
   * Get the statistical inefficiency of each state.
   *
   * @return The number of successive snapshots that are worth one independent snapshot.
   */
  public double[] getStatisticalInefficiency() {
    return inefficiency.clone();
  }

  /**
   * Use all snapshots, although those of a simulation are usually correlated. The uncertainties are then too
   * small.
   *
   * @return The MBAR estimate.
   */
  public MultistateBennettAcceptanceRatio estimateFromAll() {
    return estimate(energies, lambdas, temperatures);
  }

  /**
   * Use the independent snapshots.
   *
   * @return The MBAR estimate.
   */
  public MultistateBennettAcceptanceRatio estimateFromIndependent() {
    return estimate(independent, lambdas, temperatures);
  }

  /**
   * Use the independent snapshots of one half of the simulation of each state.
   *
   * @param second False for the first half, and true for the second half.
   * @return The MBAR estimate, or null if a sampled state has too few snapshots.
   */
  @Nullable
  public MultistateBennettAcceptanceRatio estimateFromHalf(boolean second) {
    double[][][] half = new double[energies.length][][];
    for (int i = 0; i < energies.length; i++) {
      int n = energies[i][i].length;
      if (n > 0 && n / 2 <= MINIMUM_SNAPSHOTS) {
        return null;
      }
      half[i] = second ? range(energies[i], n / 2, n) : range(energies[i], 0, n / 2);
      half[i] = independent(half[i], inefficiency(half[i], i, temperatures));
    }
    return estimate(half, lambdas, temperatures);
  }

  /**
   * Use the independent snapshots of every other state, including the first and the last.
   *
   * @return The MBAR estimate, or null if the number of states is even or less than 5, or if a state that is needed
   * was not sampled.
   */
  @Nullable
  public MultistateBennettAcceptanceRatio estimateFromEveryOtherState() {
    if (lambdas.length < 5 || lambdas.length % 2 == 0) {
      return null;
    }
    int n = (lambdas.length + 1) / 2;
    double[] l = new double[n];
    double[] t = new double[n];
    double[][][] e = new double[n][n][];
    for (int i = 0; i < n; i++) {
      l[i] = lambdas[2 * i];
      t[i] = temperatures[2 * i];
      for (int j = 0; j < n; j++) {
        e[i][j] = energies[2 * i][2 * j];
      }
      if (e[i][i].length == 0) {
        return null;
      }
    }
    for (int i = 0; i < n; i++) {
      e[i] = independent(e[i], inefficiency(e[i], i, t));
    }
    return estimate(e, l, t);
  }

  /**
   * Find the smallest overlap between neighboring states that were sampled.
   *
   * @param mbar The MBAR estimate.
   * @return The smallest overlap.
   */
  public static double smallestOverlap(MultistateBennettAcceptanceRatio mbar) {
    double[][] overlap = mbar.getOverlap();
    int[] snaps = mbar.getSnaps();
    double smallest = 1.0;
    int previous = -1;
    for (int i = 0; i < snaps.length; i++) {
      if (snaps[i] > 0) {
        if (previous >= 0) {
          smallest = Math.min(smallest, overlap[previous][i]);
        }
        previous = i;
      }
    }
    return smallest;
  }

  /**
   * Check if two independent estimates differ by more than 3 standard errors.
   *
   * @param a The first estimate.
   * @param b The second estimate.
   * @return True if the estimates disagree.
   */
  public static boolean disagree(MultistateBennettAcceptanceRatio a, MultistateBennettAcceptanceRatio b) {
    return Math.abs(a.getTotalFreeEnergyDifference() - b.getTotalFreeEnergyDifference())
        > 3.0 * Math.hypot(a.getTotalFEDifferenceUncertainty(), b.getTotalFEDifferenceUncertainty());
  }

  private MultistateBennettAcceptanceRatio estimate(double[][][] e, double[] l, double[] t) {
    return new MultistateBennettAcceptanceRatio(l, e, t, tolerance, seedType);
  }

  /**
   * Compute the statistical inefficiency of the reduced energy difference to each neighboring state, and return
   * the larger one.
   */
  private static double inefficiency(double[][] e, int state, double[] t) {
    int n = e[state].length;
    double g = 1.0;
    if (n > MINIMUM_SNAPSHOTS) {
      for (int neighbor = state - 1; neighbor <= state + 1; neighbor += 2) {
        if (neighbor >= 0 && neighbor < e.length) {
          double[] difference = new double[n];
          for (int i = 0; i < n; i++) {
            difference[i] = (e[neighbor][i] / t[neighbor] - e[state][i] / t[state]) / Constants.R;
          }
          g = Math.max(g, TimeSeries.statisticalInefficiency(difference));
        }
      }
    }
    return g;
  }

  private static double[][] independent(double[][] e, double g) {
    int[] indices = TimeSeries.independentSamples(e[0].length, g);
    return Arrays.stream(e).map(v -> Arrays.stream(indices).mapToDouble(i -> v[i]).toArray()).toArray(double[][]::new);
  }

  private static double[][] range(double[][] e, int from, int to) {
    return Arrays.stream(e).map(v -> Arrays.copyOfRange(v, from, to)).toArray(double[][]::new);
  }

  private static int[] count(double[][][] e) {
    return Arrays.stream(e).mapToInt(v -> v[0].length).toArray();
  }
}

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
package ffx.numerics.optimization;

import static ffx.numerics.optimization.LBFGS.aV1PlusV2;
import static ffx.numerics.optimization.LBFGS.v1DotV2;
import static java.lang.Double.NaN;
import static java.lang.Double.POSITIVE_INFINITY;
import static java.lang.Double.isFinite;
import static java.lang.Math.abs;
import static java.lang.Math.exp;
import static java.lang.Math.log;
import static java.lang.Math.pow;
import static java.lang.Math.signum;
import static java.lang.Math.sqrt;
import static java.util.Arrays.fill;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import ffx.numerics.OptimizationInterface;
import ffx.numerics.optimization.LineSearch.LineSearchResult;
import ffx.utilities.FFXTest;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import org.junit.Test;

/**
 * Compares the L-BFGS optimizer and its line search with Tinker, and tests functions that are not
 * defined everywhere, do not have a minimum, or fail.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class LBFGSTest extends FFXTest {

  /**
   * The Rosenbrock function.
   */
  private static final Function ROSENBROCK = (x, g) -> {
    double a = x[1] - x[0] * x[0];
    double b = 1.0 - x[0];
    g[0] = -400.0 * x[0] * a - 2.0 * b;
    g[1] = 200.0 * a;
    return 100.0 * a * a + b * b;
  };

  /**
   * Two harmonic wells between steep walls at -3 and 3, plus a repulsion between the two variables.
   */
  private static final Function STEEP_WALLS = (x, g) -> {
    double f = 0.0;
    for (int i = 0; i < 2; i++) {
      double wall = 1.0e-4 * exp(-40.0 * (1.0 - x[i] * x[i] / 9.0));
      f += 0.5 * (x[i] - 2.0) * (x[i] - 2.0) + wall;
      g[i] = x[i] - 2.0 + wall * 80.0 * x[i] / 9.0;
    }
    double d = x[1] - x[0];
    double q = 1.0 / (d * d + 0.01);
    double dq = 0.012 * pow(q, 7) * d;
    g[0] += dq;
    g[1] -= dq;
    return f + 0.001 * pow(q, 6);
  };

  /**
   * An elongated harmonic well.
   */
  private static final Function QUADRATIC = (x, g) -> {
    double f = 0.0;
    for (int i = 0; i < x.length; i++) {
      g[i] = 2.0 * (i + 1) * x[i];
      f += (i + 1) * x[i] * x[i];
    }
    return f;
  };

  /**
   * The first steps, the number of function evaluations and the final function value are those of the
   * Fortran subroutines lbfgs and search of Tinker (using LBFGS-VECTORS 7 and an RMS gradient of
   * 1.0e-6). The steep walls require smaller steps.
   */
  @Test
  public void testTinker() {
    compareToTinker(ROSENBROCK, new double[] {-1.2, 1.0}, false, 34, 5.1085428854126575E-17,
        24.199999999999996, 26.691039530028988, 6.9553758092751110, 1.2587075469466396,
        0.20760169200997425, 0.18752632398610367);
    compareToTinker(STEEP_WALLS, new double[] {-3.0, 0.0}, true, 20, 0.16869394673725507,
        14.500100001869180, 4.1620915114006749, 1.0549331044536443, 0.31194014268685016,
        0.19796422408431688, 0.18128171059764475);
    compareToTinker(STEEP_WALLS, new double[] {-2.5, 0.0}, true, 23, 0.16869394673725571,
        12.125000017109043, 9.8212500721938856, 5.7541372126301615, 1.5999301788520071,
        1.3079777594974449, 0.80144589887147621);
    compareToTinker(STEEP_WALLS, new double[] {0.0, -2.0}, true, 15, 0.16869394673726718,
        10.000000240510369, 8.1000011076954301, 4.7456994678671851, 1.4419899950590964,
        0.37402624056837208, 0.17946738641785265);
    compareToTinker(STEEP_WALLS, new double[] {-2.0, -1.0}, true, 19, 0.16869394673725507,
        12.500942045235277, 10.129202538121858, 5.9491921135504819, 0.61599956538532252,
        0.51681223423847711, 0.33769046513257633);
    compareToTinker(STEEP_WALLS, new double[] {-2.8, 2.0}, true, 16, 0.16869394673725507,
        11.520000576734205, 9.3311937990680178, 5.4670059874648382, 0.47127647185358579,
        0.38712719464566314, 0.26108172475556785);
  }

  private static void compareToTinker(Function function, double[] x, boolean scaled, int evaluations,
      double minimum, double... steps) {
    Run run = new Run(function, x, 1.0e-6, 3000);
    assertEquals(0, run.status);
    for (int i = 0; i < steps.length; i++) {
      assertEquals("Iteration " + i, steps[i], run.values.get(i), 1.0e-8 * steps[i]);
    }
    assertEquals(scaled, run.results.contains(LineSearchResult.ScaleStep));
    assertEquals(evaluations, run.evaluations);
    assertEquals(minimum, run.values.getLast(), 1.0e-10);
  }

  /**
   * The values given to the listener are those of the current coordinates, including steps where the
   * line search returns to a previous point.
   */
  @Test
  public void testRuggedFunction() {
    Function rugged = (x, g) -> {
      double f = 0.0;
      for (int i = 0; i < x.length; i++) {
        f += 0.05 * x[i] * x[i] + Math.sin(7.0 * x[i]) + 0.5 * Math.cos(17.0 * x[i] + i);
        g[i] = 0.1 * x[i] + 7.0 * Math.cos(7.0 * x[i]) - 8.5 * Math.sin(17.0 * x[i] + i);
      }
      return f;
    };
    boolean restarted = false;
    Random random = new Random(1);
    for (int i = 0; i < 200; i++) {
      double[] x = random.doubles(4, -10.0, 10.0).toArray();
      Run run = new Run(rugged, x, 1.0e-6, 3000);
      assertEquals(0, run.status);
      restarted |= run.results.contains(LineSearchResult.ReSearch);
    }
    assertTrue(restarted);
  }

  /**
   * The minimum is found for functions that are not defined, or infinite, next to it.
   */
  @Test
  public void testUndefinedRegions() {
    Function barrier = (x, g) -> {
      double f = 0.0;
      for (int i = 0; i < x.length; i++) {
        f += x[i] - 0.01 * log(x[i]);
        g[i] = 1.0 - 0.01 / x[i];
      }
      return f;
    };
    Function infinite = (x, g) -> {
      double f = 0.0;
      for (int i = 0; i < x.length; i++) {
        f += x[i] > 0.0 ? x[i] + 0.0001 / x[i] : POSITIVE_INFINITY;
        g[i] = 1.0 - 0.0001 / (x[i] * x[i]);
      }
      return f;
    };
    for (Function function : List.of(barrier, infinite)) {
      Run run = new Run(function, new double[] {3.0, 1.0, 0.5}, 1.0e-6, 3000);
      assertEquals(0, run.status);
      assertArrayEquals(new double[] {0.01, 0.01, 0.01}, run.x, 1.0e-6);
      assertTrue(run.results.contains(LineSearchResult.ScaleStep));
    }
  }

  /**
   * If a function fails during an optimization, the last coordinates and gradient are kept.
   */
  @Test
  public void testFailingFunction() {
    double[] x = {3.0, 4.0};
    for (double value : new double[] {NaN, POSITIVE_INFINITY, 1.0}) {
      int[] calls = {0};
      Function failing = (y, g) -> {
        if (++calls[0] > 6) {
          fill(g, NaN);
          return value;
        }
        return ROSENBROCK.evaluate(y, g);
      };
      Run run = new Run(failing, x, 1.0e-6, 3000);
      assertEquals(-1, run.status);
      assertTrue(run.values.size() > 1);
      double[] g = new double[2];
      assertEquals(run.values.getLast(), ROSENBROCK.evaluate(run.x, g), 0.0);
      assertArrayEquals(g, run.g, 0.0);
    }

    // The function is not defined anywhere except for the initial coordinates.
    Function point = (y, g) -> {
      fill(g, 1.0);
      return y[0] == 3.0 && y[1] == 4.0 ? 5.0 : NaN;
    };
    Run run = new Run(point, x, 1.0e-6, 3000);
    assertEquals(-1, run.status);
    assertArrayEquals(x, run.x, 0.0);
    assertArrayEquals(new double[] {1.0, 1.0}, run.g, 0.0);
  }

  /**
   * The optimization does not begin if the initial function value or gradient is not finite.
   */
  @Test
  public void testInvalidStart() {
    double[] x = {3.0, 4.0};
    Function noValue = (y, g) -> NaN;
    Function noGradient = (y, g) -> {
      g[1] = NaN;
      return 1.0;
    };
    for (Function function : List.of(noValue, noGradient)) {
      Run run = new Run(function, x, 1.0e-6, 3000);
      assertEquals(-1, run.status);
      assertEquals(1, run.evaluations);
      assertArrayEquals(x, run.x, 0.0);
    }
  }

  /**
   * Functions without a minimum, with a discontinuous gradient or with a wrong gradient do not
   * prevent the optimizer from returning.
   */
  @Test
  public void testNoMinimum() {
    double[] x = {3.0, 4.0};
    Function linear = (y, g) -> {
      g[0] = 1.0;
      g[1] = 0.0;
      return y[0];
    };
    Run run = new Run(linear, x, 1.0e-6, 20);
    assertEquals(1, run.status);
    assertTrue(run.x[0] < x[0]);

    Function absoluteValue = (y, g) -> {
      g[0] = signum(y[0]);
      g[1] = signum(y[1]);
      return abs(y[0]) + abs(y[1]);
    };
    run = new Run(absoluteValue, x, 1.0e-6, 3000);
    assertEquals(-1, run.status);
    assertTrue(run.values.getLast() < 1.0);

    Function wrongGradient = (y, g) -> {
      double f = QUADRATIC.evaluate(y, g);
      g[0] = -g[0];
      g[1] = -g[1];
      return f;
    };
    run = new Run(wrongGradient, x, 1.0e-6, 3000);
    assertEquals(-1, run.status);
    assertArrayEquals(x, run.x, 1.0e-10);
  }

  /**
   * The status is 0 upon convergence, or 1 if the optimization was terminated.
   */
  @Test
  public void testStatus() {
    // Already converged.
    Run run = new Run(QUADRATIC, new double[] {0.0, 0.0}, 1.0e-6, 3000);
    assertEquals(0, run.status);
    assertEquals(1, run.evaluations);
    assertNull(run.results.getFirst());

    // Maximum number of iterations.
    double[] x = {-1.2, 1.0};
    run = new Run(ROSENBROCK, x, 1.0e-6, 5);
    assertEquals(1, run.status);
    assertEquals(6, run.values.size());

    // Terminated by the listener at the initial coordinates, and after three iterations.
    for (int last : new int[] {0, 3}) {
      double[] y = x.clone();
      double[] g = new double[2];
      Potential potential = new Potential(ROSENBROCK, 2, null);
      double f = potential.energyAndGradient(y, g);
      int[] iterations = {0};
      int status = LBFGS.minimize(2, 7, y, f, g, 1.0e-6, potential,
          (iter, nBFGS, evaluations, grms, xrms, value, df, angle, info) -> {
            iterations[0] = iter;
            return iter < last;
          });
      assertEquals(1, status);
      assertEquals(last, iterations[0]);
    }
  }

  /**
   * Steepest descent, any number of correction vectors, and scaled coordinates.
   */
  @Test
  public void testCorrectionVectorsAndScaling() {
    double[] start = {1.0, -2.0, 3.0, -4.0, 5.0};
    double[] zero = new double[5];
    for (int mSave : new int[] {0, 1, 2, 3, 7}) {
      Run run = new Run(QUADRATIC, start, 1.0e-8, 3000, mSave, null);
      assertEquals(0, run.status);
      assertArrayEquals(zero, run.x, 1.0e-7);
    }
    Run run = new Run(QUADRATIC, start, 1.0e-8, 3000, 7, new double[] {1.0, 2.0, 0.5, 12.0, 3.0});
    assertEquals(0, run.status);
    assertArrayEquals(zero, run.x, 1.0e-7);
  }

  /**
   * Vector operations with offsets and strides.
   */
  @Test
  public void testVectorOperations() {
    double[] v1 = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double[] v2 = {10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
    assertEquals(140.0, v1DotV2(3, v1, 0, 1, v2, 0, 1), 0.0);
    assertEquals(2.0 * 10.0 + 4.0 * 40.0, v1DotV2(2, v1, 1, 2, v2, 0, 3), 0.0);
    assertEquals(0.0, v1DotV2(0, v1, 0, 1, v2, 0, 1), 0.0);
    aV1PlusV2(2, 2.0, v1, 0, 1, v2, 0, 1);
    assertArrayEquals(new double[] {12.0, 24.0, 30.0, 40.0, 50.0, 60.0}, v2, 0.0);
    aV1PlusV2(2, -1.0, v1, 1, 2, v2, 2, 3);
    assertArrayEquals(new double[] {12.0, 24.0, 28.0, 40.0, 50.0, 56.0}, v2, 0.0);
  }

  /**
   * A function that also computes its gradient.
   */
  private interface Function {

    double evaluate(double[] x, double[] g);
  }

  /**
   * Runs an optimization, and checks the values given to the listener after each step.
   */
  private static class Run {

    private final double[] x;
    private final double[] g;
    private final int status;
    private final int evaluations;
    private final List<Double> values = new ArrayList<>();
    private final List<LineSearchResult> results = new ArrayList<>();

    private Run(Function function, double[] start, double eps, int maxIterations) {
      this(function, start, eps, maxIterations, 7, null);
    }

    private Run(Function function, double[] start, double eps, int maxIterations, int mSave,
        double[] scaling) {
      int n = start.length;
      x = start.clone();
      g = new double[n];
      if (scaling != null) {
        for (int i = 0; i < n; i++) {
          x[i] *= scaling[i];
        }
      }
      Potential potential = new Potential(function, n, scaling);
      double f = potential.energyAndGradient(x, g);
      status = LBFGS.minimize(n, mSave, x, f, g, eps, maxIterations, potential,
          (iter, nBFGS, nEvaluations, grms, xrms, value, df, angle, info) -> {
            assertEquals(values.size(), iter);
            assertEquals(potential.evaluations, nEvaluations);
            // The current coordinates are those of the last function evaluation.
            assertArrayEquals(potential.lastX, x, 0.0);
            assertArrayEquals(potential.lastG, g, 0.0);
            assertEquals(potential.lastF, value, 0.0);
            double sum = 0.0;
            for (int i = 0; i < n; i++) {
              double gi = scaling == null ? g[i] : g[i] * scaling[i];
              assertTrue(isFinite(x[i]) && isFinite(gi) && isFinite(value));
              sum += gi * gi;
            }
            assertEquals(sqrt(sum / n), grms, 1.0e-10 * grms);
            values.add(value);
            results.add(info);
            return true;
          });
      evaluations = potential.evaluations;
    }
  }

  /**
   * Evaluates a function for the optimizer, and keeps the last evaluation.
   */
  private static class Potential implements OptimizationInterface {

    private final Function function;
    private final int n;
    private double[] scaling;
    private int evaluations = 0;
    private double[] lastX;
    private double[] lastG;
    private double lastF;

    private Potential(Function function, int n, double[] scaling) {
      this.function = function;
      this.n = n;
      this.scaling = scaling;
    }

    @Override
    public double energyAndGradient(double[] x, double[] g) {
      evaluations++;
      double[] unscaled = x.clone();
      if (scaling != null) {
        for (int i = 0; i < n; i++) {
          unscaled[i] /= scaling[i];
        }
      }
      lastF = function.evaluate(unscaled, g);
      if (scaling != null) {
        for (int i = 0; i < n; i++) {
          g[i] /= scaling[i];
        }
      }
      lastX = x.clone();
      lastG = g.clone();
      return lastF;
    }

    @Override
    public double energy(double[] x) {
      return energyAndGradient(x, new double[n]);
    }

    @Override
    public double[] getScaling() {
      return scaling;
    }

    @Override
    public void setScaling(double[] scaling) {
      this.scaling = scaling;
    }

    @Override
    public double getTotalEnergy() {
      return lastF;
    }

    @Override
    public int getNumberOfVariables() {
      return n;
    }

    @Override
    public double[] getCoordinates(double[] parameters) {
      return lastX;
    }

    @Override
    public void setCoordinates(double[] parameters) {
      lastX = parameters.clone();
    }

    @Override
    public boolean destroy() {
      return true;
    }
  }
}

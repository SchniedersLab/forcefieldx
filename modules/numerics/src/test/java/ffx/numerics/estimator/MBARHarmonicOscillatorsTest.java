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

import ffx.utilities.Constants;
import ffx.utilities.FFXTest;
import java.util.Arrays;
import java.util.Random;
import org.junit.Test;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

public class MBARHarmonicOscillatorsTest extends FFXTest {

  /**
   * Test the MBAR estimator numerics with harmonic oscillators. This test uses SCI and NR, so its
   * deterministic.
   */
  @Test
  public void testMBAROscillators() {
    double[] O_k = {1, 2, 3, 4};
    double[] K_k = {.5, 1.0, 1.5, 2};
    int[] N_k = {10000, 10000, 10000, 10000}; // No support for different number of snapshots
    double beta = 1.0;

    // Create an instance of HarmonicOscillatorsTestCase
    MultistateBennettAcceptanceRatio.HarmonicOscillatorsTestCase testCase = new MultistateBennettAcceptanceRatio.HarmonicOscillatorsTestCase(O_k, K_k, beta);

    // Generate sample data
    String setting = "u_kln";
    Object[] sampleResult = testCase.sample(N_k, setting, (long) 0);
    double[][][] u_kln = (double[][][]) sampleResult[1];
    double[] temps = {1 / Constants.R};

    MultistateBennettAcceptanceRatio mbar = new MultistateBennettAcceptanceRatio(O_k, u_kln, temps, 1.0E-7, MultistateBennettAcceptanceRatio.SeedType.ZEROS);
    double[] mbarFEEstimates = mbar.getMBARFreeEnergies();
    double[] mbarErrorEstimates = mbar.getFEDifferenceUncertainties();
    double[][] mbarDiffMatrix = mbar.getUncertaintyMatrix();
    // PyMBAR 4.0.3
    double[] mbarFEExpected = new double[]{0.0, 0.3508144652, 0.5573918206, 0.7043195047};
    double[] mbarErrorExpected = new double[]{0.0063630262, 0.0065386451, 0.0083079628};
    double[][] mbarDiffMatrixExpected = new double[][]{
        {0.0, 0.0063630262, 0.0108895545, 0.0155780155},
        {0.0063630262, 0.0, 0.0065386451, 0.0129008854},
        {0.0108895545, 0.0065386451, 0.0, 0.0083079628},
        {0.0155780155, 0.0129008854, 0.0083079628, 0.0}
    };
    assertArrayEquals(mbarFEExpected, mbarFEEstimates, 1.0E-8);
    assertArrayEquals(mbarErrorExpected, mbarErrorEstimates, 1.0E-8);
    for (int i = 0; i < mbarDiffMatrixExpected.length; i++) {
      assertArrayEquals(mbarDiffMatrixExpected[i], mbarDiffMatrix[i], 1.0E-8);
    }

    String[] testResults = MultistateBennettAcceptanceRatio.testMBARMethods();
    for (String testResult : testResults) {
      assertEquals("PASS", testResult);
    }
  }

  /**
   * Compare all MBAR results with PyMBAR 4.0.3 at a temperature where kT is not 1 kcal/mol. The number of samples
   * differs between the states, and the second state does not have any.
   */
  @Test
  public void testCompareToPyMBAR() {
    double[][][][] data = sample(new double[]{0.0, 0.4, 0.8, 1.2, 1.6}, new double[]{2, 3, 4, 5, 6},
        new int[]{200, 0, 150, 300, 250}, 1);
    MultistateBennettAcceptanceRatio mbar = createMBAR(data);
    double[] freeEnergies = {0.0, 2.1489752195, 4.2030229486, 6.2173105814, 8.2684612648};
    assertArrayEquals(freeEnergies, mbar.getMBARFreeEnergies(), 1.0E-8);
    assertEquals(freeEnergies[4], mbar.getTotalFreeEnergyDifference(), 1.0E-8);
    assertArrayEquals(new double[]{0.0325097614, 0.0332881962, 0.0285796104, 0.0284061471},
        mbar.getFEDifferenceUncertainties(), 1.0E-8);
    assertEquals(0.0887355871, mbar.getTotalFEDifferenceUncertainty(), 1.0E-8);
    assertArrayEquals(new double[]{0.0, 0.0325097614, 0.0595096195, 0.0771313519, 0.0887355871},
        mbar.getUncertaintyMatrix()[0], 1.0E-8);
    assertArrayEquals(new double[]{1.9954205460, 1.9741993349, 1.9703290408, 2.0110129026},
        mbar.getEnthalpyDifferences(), 1.0E-8);

    // The derivative of the energy with respect to the oscillator position has both signs.
    mbar.setObservableData(data[1], true, true);
    double[] observable = {2.0757718204, 1.9554433822, 1.8590470115, 1.9105077831, 2.0824648425};
    assertArrayEquals(observable, mbar.getObservationEnsembleAverages(), 1.0E-8);
    assertArrayEquals(new double[]{0.0781500074, 0.0853443625, 0.0806775836, 0.0697844179, 0.0959550185},
        mbar.getObservationEnsembleUncertainties(), 1.0E-8);
    assertEquals(0.25 * (0.5 * observable[0] + observable[1] + observable[2] + observable[3] + 0.5 * observable[4]),
        mbar.getTIIntegral(), 1.0E-8);
  }

  /**
   * Compare with PyMBAR 4.0.3 if overlap between the states is poor, which requires many iterations.
   */
  @Test
  public void testPoorOverlap() {
    double[][][][] data = sample(new double[]{0.0, 0.6, 1.2, 1.8}, new double[]{20, 30, 40, 50},
        new int[]{400, 400, 400, 400}, 2);
    MultistateBennettAcceptanceRatio mbar = createMBAR(data);
    assertArrayEquals(new double[]{0.0, 2.2611474821, 4.4925782880, 6.3942574322},
        mbar.getMBARFreeEnergies(), 1.0E-7);
    assertArrayEquals(new double[]{0.1401005934, 0.1992636500, 0.3388165060},
        mbar.getFEDifferenceUncertainties(), 1.0E-7);
    assertEquals(0.4218117380, mbar.getTotalFEDifferenceUncertainty(), 1.0E-7);
  }

  /**
   * Bootstrapping reproduces the free energies and their uncertainties.
   */
  @Test
  public void testBootstrap() {
    MultistateBennettAcceptanceRatio mbar = createMBAR(sample(new double[]{0.0, 0.4, 0.8, 1.2, 1.6},
        new double[]{2, 3, 4, 5, 6}, new int[]{200, 0, 150, 300, 250}, 1));
    double[] expected = mbar.getFreeEnergyDifferences().clone();
    double[] uncertainties = mbar.getFEDifferenceUncertainties().clone();
    double[] enthalpies = mbar.getEnthalpyDifferences().clone();
    EstimateBootstrapper bootstrapper = new EstimateBootstrapper(mbar);
    bootstrapper.bootstrap(300);
    for (int i = 0; i < expected.length; i++) {
      assertEquals(expected[i], bootstrapper.getFreeEnergyDifferences()[i], uncertainties[i]);
      assertEquals(uncertainties[i], bootstrapper.getFEDifferenceStdDevs()[i], 0.35 * uncertainties[i]);
      assertEquals(enthalpies[i], bootstrapper.getEnthalpyChanges()[i], 0.05);
    }
  }

  /** The temperature used for sampling. */
  private static final double TEMPERATURE = 310.0;

  private static MultistateBennettAcceptanceRatio createMBAR(double[][][][] data) {
    double[] lambda = new double[data[0].length];
    Arrays.setAll(lambda, i -> i / (lambda.length - 1.0));
    return new MultistateBennettAcceptanceRatio(lambda, data[0], new double[]{TEMPERATURE}, 1.0E-7,
        MultistateBennettAcceptanceRatio.SeedType.ZEROS);
  }

  /**
   * Sample harmonic oscillators.
   *
   * @param x0   The minimum of each state.
   * @param k    The force constant of each state (kcal/mol/A^2).
   * @param n    The number of samples of each state.
   * @param seed The seed for the random number generator.
   * @return The energy and an observable for the samples of each state (first index) in all states (second index).
   */
  private static double[][][][] sample(double[] x0, double[] k, int[] n, long seed) {
    int states = x0.length;
    double[][][] energies = new double[states][states][];
    double[][][] observables = new double[states][states][];
    Random random = new Random(seed);
    for (int i = 0; i < states; i++) {
      double[] x = new double[n[i]];
      for (int s = 0; s < n[i]; s++) {
        x[s] = x0[i] + random.nextGaussian() * Math.sqrt(Constants.R * TEMPERATURE / k[i]);
      }
      for (int j = 0; j < states; j++) {
        final int state = j;
        energies[i][j] = Arrays.stream(x)
            .map(v -> 0.5 * k[state] * (v - x0[state]) * (v - x0[state]) + 2.0 * state).toArray();
        observables[i][j] = Arrays.stream(x).map(v -> 2.0 - k[state] * (v - x0[state])).toArray();
      }
    }
    return new double[][][][]{energies, observables};
  }
}

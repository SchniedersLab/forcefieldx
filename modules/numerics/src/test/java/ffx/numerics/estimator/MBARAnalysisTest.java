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
import ffx.utilities.FFXTest;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Random;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Test the analysis of MBAR energies and the lambda values in MBAR files.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MBARAnalysisTest extends FFXTest {

  private static final double TEMPERATURE = 298.15;
  private static final double RT = Constants.R * TEMPERATURE;
  private static final double[] LAMBDAS = {0.0, 0.1, 0.4, 0.8, 1.0};
  /**
   * The force constant changes from 1 to 4, and the minimum from 0 to 1.
   */
  private static final double EXACT = 0.5 * RT * Math.log(4.0);

  /**
   * Each snapshot is written four times, so only a quarter of the snapshots are independent.
   */
  @Test
  public void testCorrelatedSnapshots() {
    int repeat = 4;
    MBARAnalysis analysis = analyze(sample(LAMBDAS, new int[] {500, 500, 500, 500, 500}, repeat, 1));
    // The estimate for one state is noisy.
    assertEquals(repeat, Arrays.stream(analysis.getStatisticalInefficiency()).average().orElseThrow(), 1.0);
    for (int n : analysis.getSnapshots()) {
      assertEquals(2000, n);
    }
    assertEquals(500, Arrays.stream(analysis.getIndependentSnapshots()).average().orElseThrow(), 100);

    MultistateBennettAcceptanceRatio independent = analysis.estimateFromIndependent();
    MultistateBennettAcceptanceRatio all = analysis.estimateFromAll();
    double error = independent.getTotalFEDifferenceUncertainty();
    assertEquals(EXACT, independent.getTotalFreeEnergyDifference(), 3.0 * error);
    assertEquals(independent.getTotalFreeEnergyDifference(), all.getTotalFreeEnergyDifference(), 2.0 * error);
    // The uncertainty is too small by the square root of the number of copies.
    assertEquals(Math.sqrt(repeat), error / all.getTotalFEDifferenceUncertainty(), 0.3);

    MultistateBennettAcceptanceRatio first = analysis.estimateFromHalf(false);
    MultistateBennettAcceptanceRatio second = analysis.estimateFromHalf(true);
    assertNotNull(first);
    assertNotNull(second);
    assertFalse(MBARAnalysis.disagree(first, second));
    assertEquals(Math.sqrt(2.0), first.getTotalFEDifferenceUncertainty() / error, 0.25);
    MultistateBennettAcceptanceRatio everyOther = analysis.estimateFromEveryOtherState();
    assertNotNull(everyOther);
    assertEquals(3, everyOther.getSnaps().length);
    assertEquals(EXACT, everyOther.getTotalFreeEnergyDifference(), 3.0 * everyOther.getTotalFEDifferenceUncertainty());
  }

  /**
   * The states have different numbers of snapshots, and one state does not have any.
   */
  @Test
  public void testOverlap() {
    int[] n = {300, 0, 200, 250, 400};
    MultistateBennettAcceptanceRatio mbar = analyze(sample(LAMBDAS, n, 1, 2)).estimateFromAll();
    assertArrayEquals(n, mbar.getSnaps());
    double[][] overlap = mbar.getOverlap();
    for (int i = 0; i < n.length; i++) {
      assertEquals(1.0, Arrays.stream(overlap[i]).sum(), 1.0e-6);
      for (int j = 0; j < n.length; j++) {
        // An element depends on the number of snapshots from the second state.
        assertEquals(overlap[i][j] * n[i], overlap[j][i] * n[j], 1.0e-9);
      }
    }
    // The state without snapshots is skipped.
    double expected = Math.min(overlap[0][2], Math.min(overlap[2][3], overlap[3][4]));
    assertEquals(expected, MBARAnalysis.smallestOverlap(mbar), 0.0);
    assertTrue(expected > MBARAnalysis.MINIMUM_OVERLAP);
  }

  /**
   * Estimates that are not possible are left out.
   */
  @Test
  public void testFewSnapshots() {
    MBARAnalysis analysis = analyze(sample(LAMBDAS, new int[] {12, 12, 12, 12, 12}, 1, 3));
    assertNull(analysis.estimateFromHalf(false));
    assertNull(analysis.estimateFromHalf(true));
    assertNotNull(analysis.estimateFromEveryOtherState());
    double[] four = {0.0, 0.3, 0.7, 1.0};
    assertNull(new MBARAnalysis(four, sample(four, new int[] {50, 50, 50, 50}, 1, 4), temperatures(4), 1.0e-7,
        SeedType.ZEROS).estimateFromEveryOtherState());
  }

  /**
   * The lambda values are written to the files, and the chosen range of snapshots is read.
   */
  @Test
  public void testFiles() throws IOException {
    Path directory = Files.createTempDirectory("mbar");
    try {
      double[][][] energies = sample(LAMBDAS, new int[] {30, 30, 25, 30, 30}, 1, 5);
      for (int i = 0; i < LAMBDAS.length; i++) {
        MultistateBennettAcceptanceRatio.writeFile(energies[i], directory.resolve("energy_" + i + ".mbar").toFile(),
            TEMPERATURE, LAMBDAS);
      }
      assertEquals("30 298.15 lambdas 0.0 0.1 0.4 0.8 1.0",
          Files.readAllLines(directory.resolve("energy_0.mbar")).getFirst());
      MBARFilter filter = new MBARFilter(directory.toFile(), false);
      assertArrayEquals(LAMBDAS, filter.getLambdas(), 0.0);
      assertArrayEquals(new int[] {30, 30, 25, 30, 30}, analysis(filter).getSnapshots());

      // The end counts from the first snapshot of the file, and can be beyond the last one.
      filter.setStartSnapshot(5);
      filter.setEndSnapshot(28);
      assertArrayEquals(new int[] {23, 23, 20, 23, 23}, analysis(filter).getSnapshots());
      filter = new MBARFilter(directory.toFile(), false);
      filter.setEndSnapshot(1000);
      assertArrayEquals(new int[] {30, 30, 25, 30, 30}, analysis(filter).getSnapshots());

      // Files with other lambda values cannot be combined.
      File file = directory.resolve("energy_4.mbar").toFile();
      MultistateBennettAcceptanceRatio.writeFile(energies[4], file, TEMPERATURE, new double[] {0.0, 0.2, 0.4, 0.8, 1.0});
      assertThrows(IllegalArgumentException.class, () -> new MBARFilter(directory.toFile(), false));
      MultistateBennettAcceptanceRatio.writeFile(energies[4], file, TEMPERATURE, new double[] {0.0, 1.0});
      assertThrows(IllegalArgumentException.class, () -> new MBARFilter(directory.toFile(), false));

      // Evenly spaced values are assumed for files without lambda values.
      for (int i = 0; i < LAMBDAS.length; i++) {
        MultistateBennettAcceptanceRatio.writeFile(energies[i], directory.resolve("energy_" + i + ".mbar").toFile(),
            TEMPERATURE);
      }
      assertArrayEquals(new double[] {0.0, 0.25, 0.5, 0.75, 1.0}, new MBARFilter(directory.toFile(), false).getLambdas(),
          0.0);
    } finally {
      for (int i = 0; i < LAMBDAS.length; i++) {
        Files.deleteIfExists(directory.resolve("energy_" + i + ".mbar"));
      }
      Files.deleteIfExists(directory);
    }
  }

  /**
   * Another zero of energy for one end state, as for a machine learning potential, only changes the free energy
   * difference by this constant.
   */
  @Test
  public void testEnergyOffset() {
    double offset = -3.0e6;
    int[] n = {100, 100, 100, 100, 100};
    for (SeedType seed : new SeedType[] {SeedType.BAR, SeedType.ZWANZIG}) {
      double[][][] energies = sample(LAMBDAS, n, 1, 6);
      MultistateBennettAcceptanceRatio expected = new MBARAnalysis(LAMBDAS, energies, temperatures(LAMBDAS.length),
          1.0e-7, seed).estimateFromAll();
      double[][][] shifted = sample(LAMBDAS, n, 1, 6);
      for (double[][] state : shifted) {
        for (int i = 0; i < LAMBDAS.length; i++) {
          for (int j = 0; j < state[i].length; j++) {
            state[i][j] += LAMBDAS[i] * offset;
          }
        }
      }
      MultistateBennettAcceptanceRatio mbar = new MBARAnalysis(LAMBDAS, shifted, temperatures(LAMBDAS.length),
          1.0e-7, seed).estimateFromAll();
      assertEquals(expected.getTotalFreeEnergyDifference() + offset, mbar.getTotalFreeEnergyDifference(), 1.0e-5);
      assertEquals(expected.getTotalFEDifferenceUncertainty(), mbar.getTotalFEDifferenceUncertainty(), 1.0e-5);
      assertEquals(MBARAnalysis.smallestOverlap(expected), MBARAnalysis.smallestOverlap(mbar), 1.0e-5);
    }
  }

  private static MBARAnalysis analysis(MBARFilter filter) {
    return filter.getAnalysis(SeedType.ZEROS, 1.0e-7);
  }

  private static MBARAnalysis analyze(double[][][] energies) {
    return new MBARAnalysis(LAMBDAS, energies, temperatures(LAMBDAS.length), 1.0e-7, SeedType.ZEROS);
  }

  private static double[] temperatures(int n) {
    double[] temperatures = new double[n];
    Arrays.fill(temperatures, TEMPERATURE);
    return temperatures;
  }

  /**
   * Sample the energy (1 - L) k0 x^2 / 2 + L k1 (x - 1)^2 / 2, which is harmonic for each lambda value.
   *
   * @param lambdas The lambda values.
   * @param n       The number of independent snapshots of each state.
   * @param repeat  The number of copies of each snapshot.
   * @param seed    The random number seed.
   * @return The energies [sampled state][evaluated state][snapshot].
   */
  private static double[][][] sample(double[] lambdas, int[] n, int repeat, long seed) {
    Random random = new Random(seed);
    double k0 = 1.0;
    double k1 = 4.0;
    int nStates = lambdas.length;
    double[][][] energies = new double[nStates][nStates][];
    for (int i = 0; i < nStates; i++) {
      double k = (1.0 - lambdas[i]) * k0 + lambdas[i] * k1;
      double[] x = new double[n[i] * repeat];
      for (int s = 0; s < x.length; s++) {
        x[s] = s % repeat == 0 ? lambdas[i] * k1 / k + random.nextGaussian() * Math.sqrt(RT / k) : x[s - 1];
      }
      for (int j = 0; j < nStates; j++) {
        double l = lambdas[j];
        energies[i][j] = Arrays.stream(x)
            .map(v -> 0.5 * ((1.0 - l) * k0 * v * v + l * k1 * (v - 1.0) * (v - 1.0))).toArray();
      }
    }
    return energies;
  }
}

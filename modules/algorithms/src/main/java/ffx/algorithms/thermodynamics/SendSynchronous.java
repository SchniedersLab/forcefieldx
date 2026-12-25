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
package ffx.algorithms.thermodynamics;

import edu.rit.mp.DoubleBuf;
import edu.rit.pj.Comm;
import ffx.algorithms.thermodynamics.OrthogonalSpaceTempering.Histogram;

import java.io.IOException;
import java.util.logging.Level;
import java.util.logging.Logger;

import static edu.rit.mp.DoubleBuf.buffer;
import static java.lang.String.format;

/**
 * Synchronous (blocking) communication of OST counts.
 *
 * @author Michael J. Schnieders
 * @since 1.0
 */
public class SendSynchronous {

  private static final Logger logger = Logger.getLogger(SendSynchronous.class.getName());

  /** Parallel Java world communicator. */
  protected final Comm world = Comm.world();
  /** Rank of this process. */
  protected final int rank = world.rank();
  /** Number of processes. */
  private final int numProc = world.size();
  /**
   * The counts array stores [Lambda, dU/dL, temper] for each process. Therefore, the array is of
   * size [numProc][3].
   *
   * <p>Each 3 entry array must be wrapped inside a Parallel Java DoubleBuf for the All-Gather
   * communication calls.
   */
  private final double[][] counts;
  /**
   * myCounts is a convenience pointer for this process to counts[rank].
   */
  private final double[] myCounts;
  /**
   * countsBuf wraps the counts arrays for each process.
   */
  private final DoubleBuf[] countsBuf;
  /**
   * myCountsBuf is a convenience pointer for this process to countsBuf[rank].
   */
  private final DoubleBuf myCountsBuf;
  /**
   * The histograms to update.
   */
  private Histogram[] histograms;
  /**
   * Map from ranks to histograms.
   */
  private int[] rankToHistogramMap;

  /**
   * Synchronous Communication Constructor.
   *
   * @param histograms An array of Bias Histograms.
   * @param rankToHistogramMap A map from process rank to Histogram.
   */
  public SendSynchronous(Histogram[] histograms, int[] rankToHistogramMap) {
    counts = new double[numProc][3];
    countsBuf = new DoubleBuf[numProc];
    for (int i = 0; i < numProc; i++) {
      countsBuf[i] = buffer(counts[i]);
    }
    myCounts = counts[rank];
    myCountsBuf = countsBuf[rank];

    this.histograms = histograms;
    this.rankToHistogramMap = rankToHistogramMap;
  }

  public int getHistogramIndex() {
    return rankToHistogramMap[rank];
  }

  /**
   * Send an OST count to all other processes while also receiving an OST count from all other
   * processes.
   *
   * @param lambda Current value of lambda.
   * @param dUdL Current value of dU/dL.
   * @param temperingWeight Current value of the temperingWeight.
   */
  public void send(double lambda, double dUdL, double temperingWeight) {
    // All-Gather counts from each walker.
    myCounts[0] = lambda;
    myCounts[1] = dUdL;
    myCounts[2] = temperingWeight;
    try {
      world.allGather(myCountsBuf, countsBuf);
    } catch (IOException ex) {
      String message = " Multi-walker OST allGather failed.";
      logger.log(Level.SEVERE, message, ex);
    }

    // Increment the Recursion Kernel(s) based on the input of each walker.
    for (int i = 0; i < numProc; i++) {

      int his = rankToHistogramMap[i];
      Histogram currentHistogram = histograms[his];

      // Only include this walkers bias.
      if (currentHistogram.getIndependentWalkers() && i != rank) {
        continue;
      }

      double walkerLambda = counts[i][0];
      double walkerdUdL = counts[i][1];
      double weight = counts[i][2];

      currentHistogram.setLastReceivedLambda(walkerLambda);
      currentHistogram.setLastReceiveddUdL(walkerdUdL);

      boolean resetStatistics = currentHistogram.getResetStatistics();
      double lambdaResetValue = currentHistogram.getLambdaResetValue();
      if (resetStatistics && walkerLambda > lambdaResetValue) {
        currentHistogram.allocateRecursionKernel();
        logger.info(format(" Cleared OST histogram (Lambda = %6.4f).", walkerLambda));
      }

      currentHistogram.addToRecursionKernelValue(walkerLambda, walkerdUdL, weight);
    }
  }

  /**
   * Update the synchronous communication histograms.
   *
   * @param histograms Histograms in use.
   * @param rankToHistogramMap Map from rank to histogram.
   */
  public void setHistograms(Histogram[] histograms, int[] rankToHistogramMap) {
    this.histograms = histograms;
    this.rankToHistogramMap = rankToHistogramMap;
  }

  /**
   * Update the map of rank-to-histogram.
   *
   * @param updatedRankToHisto Updated rank-to-histogram mappings.
   */
  public void updateRanks(int[] updatedRankToHisto) {
    assert updatedRankToHisto.length == rankToHistogramMap.length;
    System.arraycopy(updatedRankToHisto, 0, rankToHistogramMap, 0, rankToHistogramMap.length);
  }
}

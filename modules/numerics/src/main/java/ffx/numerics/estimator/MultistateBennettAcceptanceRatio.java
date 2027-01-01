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

import ffx.numerics.OptimizationInterface;
import ffx.numerics.integrate.DataSet;
import ffx.numerics.integrate.DoublesDataSet;
import ffx.numerics.integrate.Integrate1DNumeric;
import ffx.numerics.optimization.LBFGS;
import ffx.numerics.optimization.LineSearch;
import ffx.numerics.optimization.OptimizationListener;
import ffx.utilities.Constants;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularMatrixException;

import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Random;
import java.util.logging.Logger;
import javax.annotation.Nullable;

import static ffx.numerics.estimator.EstimateBootstrapper.getBootstrapIndices;
import static ffx.numerics.estimator.Zwanzig.Directionality.BACKWARDS;
import static ffx.numerics.estimator.Zwanzig.Directionality.FORWARDS;
import static java.lang.String.format;
import static java.lang.System.arraycopy;
import static java.util.Arrays.copyOf;
import static java.util.Arrays.stream;
import static org.apache.commons.lang3.ArrayFill.fill;
import static org.apache.commons.math3.util.FastMath.abs;
import static org.apache.commons.math3.util.FastMath.exp;
import static org.apache.commons.math3.util.FastMath.log;
import static org.apache.commons.math3.util.FastMath.sqrt;

/**
 * The MultistateBennettAcceptanceRatio class defines a statistical estimator based on a generalization
 * to the Bennett Acceptance Ratio (BAR) method for multiple lambda windows. It requires an input of
 * K X N array of energies (every window at every snap at every lambda value). No support for different
 * number of snapshots at each window. This will be caught by the filter, but not by the Harmonic Oscillators
 * testcase.
 * <p>
 * This class implements the method discussed in:
 * Shirts, M. R. and Chodera, J. D. (2008) Statistically optimal analysis of snaps from multiple equilibrium
 * states. J. Chem. Phys. 129, 124105. doi:10.1063/1.2978177
 * <p>
 * This class is based heavily on the pymbar code, which is available from
 * <a href="https://github.com/choderalab/pymbar/tree/master">Github</a>.
 *
 * @author Matthew J. Speranza
 * @since 1.0
 */
public class MultistateBennettAcceptanceRatio extends SequentialEstimator implements BootstrappableEstimator, OptimizationInterface {
  private static final Logger logger = Logger.getLogger(MultistateBennettAcceptanceRatio.class.getName());
  /**
   * This word is followed by the lambda values on the first line of an MBAR file.
   */
  static final String LAMBDAS = "lambdas";
  /**
   * Default MBAR convergence tolerance.
   */
  private static final double DEFAULT_TOLERANCE = 1.0E-7;
  /**
   * Number of free of differences between simulation windows. Calculated at the very end.
   */
  private final int nFreeEnergyDiffs;
  /**
   * MBAR free-energy difference estimates (nFreeEnergyDiffs values).
   */
  private final double[] mbarFEDifferenceEstimates;
  /**
   * Number of lamda states (basically nFreeEnergyDiffs + 1).
   */
  private final int nLambdaStates;
  /**
   * MBAR free-energy estimates at each lambda value (nStates values). The first value is defined as 0 throughout to
   * promote stability. This estimate is novel to the MBAR method and is not seen in BAR or Zwanzig. Only the differences
   * between these values have physical significance.
   */
  private double[] mbarFEEstimates;
  /**
   * MBAR free-energy estimates in units of kT, which define the weight of each sample.
   */
  private double[] reducedFreeEnergies;
  /**
   * The number of samples from each state. The values sum to the number of samples, so if every sample is
   * attributed to all states (i.e., a trajectory with continuous lambda), then they are fractions.
   */
  private double[] samplesPerState;
  /**
   * MBAR observable ensemble estimates.
   */
  private double[] mbarObservableEnsembleAverages;
  private double[] mbarObservableEnsembleAverageUncertainties;
  /**
   * MBAR free-energy difference uncertainties.
   */
  private double[] mbarUncertainties;
  /**
   * Matrix of free-energy difference uncertainties between all i & j
   */
  private double[][] uncertaintyMatrix;
  /**
   * MBAR convergence tolerance.
   */
  private final double tolerance;
  /**
   * Random number generator used for bootstrapping.
   */
  private final Random random;
  /**
   * Total MBAR free-energy difference estimate.
   */
  private double totalMBAREstimate;
  /**
   * Total MBAR free-energy difference uncertainty.
   */
  private double totalMBARUncertainty;
  /**
   * MBAR Enthalpy estimates
   */
  private double[] mbarEnthalpy;

  /**
   * MBAR Entropy estimates
   */
  private double[] mbarEntropy;

  public double[] rtValues;

  /**
   * "Reduced" potential energies. -ln(exp(beta * -U)) or more practically U * (1 / RT).
   * Has shape (nLambdaStates, numSnaps * nLambdaStates)
   */
  private double[][] reducedPotentials;
  /**
   * The minimum reduced potential, which has been subtracted from the reduced potentials.
   */
  private double minPotential;
  /**
   * The reduced potentials and number of samples for states with samples, which are used by L-BFGS.
   */
  private double[][] sampledPotentials;
  private double[] sampledSamplesPerState;

  private double[][] oAllFlat;
  private double[][] biasFlat;
  /**
   * Seed MBAR calculation with another free energy estimation (BAR,ZWANZIG) or zeros
   */
  private SeedType seedType;


  /**
   * Enum of MBAR seed types.
   */
  public enum SeedType {BAR, ZWANZIG, ZEROS;}

  public static boolean FORCE_ZEROS_SEED = false;
  public static boolean VERBOSE = false;

  /**
   * Constructor for MBAR estimator.
   *
   * @param lambdaValues array of lambda values
   * @param energiesAll  array of energies at each lambda value
   * @param temperature  array of temperatures
   */
  public MultistateBennettAcceptanceRatio(double[] lambdaValues, double[][][] energiesAll, double[] temperature) {
    this(lambdaValues, energiesAll, temperature, DEFAULT_TOLERANCE, SeedType.ZWANZIG);
  }

  /**
   * Constructor for MBAR estimator.
   *
   * @param lambdaValues array of lambda values
   * @param energiesAll  array of energies at each lambda value
   * @param temperature  array of temperatures
   * @param tolerance    convergence tolerance
   * @param seedType     seed type for MBAR
   */
  public MultistateBennettAcceptanceRatio(double[] lambdaValues, double[][][] energiesAll, double[] temperature,
                                          double tolerance, SeedType seedType) {
    super(lambdaValues, energiesAll, temperature);
    this.tolerance = tolerance;
    this.seedType = seedType;

    // MBAR calculates free energy at each lambda value (only the differences between them have physical significance)
    nLambdaStates = lambdaValues.length;
    mbarFEEstimates = new double[nLambdaStates];

    nFreeEnergyDiffs = lambdaValues.length - 1;
    mbarFEDifferenceEstimates = new double[nFreeEnergyDiffs];
    mbarUncertainties = new double[nFreeEnergyDiffs];
    mbarEnthalpy = new double[nFreeEnergyDiffs];
    mbarEntropy = new double[nFreeEnergyDiffs];
    random = new Random();
    estimateDG();
  }

  public MultistateBennettAcceptanceRatio(double[] lambdaValues, int[] snaps, double[][] eAllFlat, double[] temperature,
                                          double tolerance, SeedType seedType) {
    super(lambdaValues, snaps, eAllFlat, temperature);
    this.tolerance = tolerance;
    this.seedType = seedType;

    // MBAR calculates free energy at each lambda value (only the differences between them have physical significance)
    nLambdaStates = lambdaValues.length;
    mbarFEEstimates = new double[nLambdaStates];

    nFreeEnergyDiffs = lambdaValues.length - 1;
    mbarFEDifferenceEstimates = new double[nFreeEnergyDiffs];
    mbarUncertainties = new double[nFreeEnergyDiffs];
    mbarEnthalpy = new double[nFreeEnergyDiffs];
    mbarEntropy = new double[nFreeEnergyDiffs];
    random = new Random();
    estimateDG();
  }

  /**
   * Set the MBAR seed energies using BAR, Zwanzig, or zeros.
   */
  private void seedEnergies() {
    switch (seedType) {
      case BAR:
        try {
          if (eLambdaMinusdL == null || eLambda == null || eLambdaPlusdL == null) {
            seedType = SeedType.ZEROS;
            seedEnergies();
            return;
          }
          SequentialEstimator barEstimator = new BennettAcceptanceRatio(lamValues, eLambdaMinusdL, eLambda, eLambdaPlusdL, temperatures);
          mbarFEEstimates[0] = 0.0;
          double[] barEstimates = barEstimator.getFreeEnergyDifferences();
          for (int i = 0; i < nFreeEnergyDiffs; i++) {
            mbarFEEstimates[i + 1] = mbarFEEstimates[i] + barEstimates[i];
          }
          break;
        } catch (IllegalArgumentException e) {
          logger.warning(" BAR failed to converge. Zwanzig will be used for seed energies.");
          seedType = SeedType.ZWANZIG;
          seedEnergies();
          return;
        }
      case ZWANZIG:
        try {
          if (eLambdaMinusdL == null || eLambda == null || eLambdaPlusdL == null) {
            seedType = SeedType.ZEROS;
            seedEnergies();
            return;
          }
          Zwanzig forwardsFEP = new Zwanzig(lamValues, eLambdaMinusdL, eLambda, eLambdaPlusdL, temperatures, FORWARDS);
          Zwanzig backwardsFEP = new Zwanzig(lamValues, eLambdaMinusdL, eLambda, eLambdaPlusdL, temperatures, BACKWARDS);
          double[] forwardZwanzig = forwardsFEP.getFreeEnergyDifferences();
          double[] backwardZwanzig = backwardsFEP.getFreeEnergyDifferences();
          mbarFEEstimates[0] = 0.0;
          for (int i = 0; i < nFreeEnergyDiffs; i++) {
            mbarFEEstimates[i + 1] = mbarFEEstimates[i] + .5 * (forwardZwanzig[i] + backwardZwanzig[i]);
          }
          if (stream(mbarFEEstimates).anyMatch(Double::isInfinite) || stream(mbarFEEstimates).anyMatch(Double::isNaN)) {
            throw new IllegalArgumentException("MBAR contains NaNs or Infs after seeding.");
          }
          break;
        } catch (IllegalArgumentException e) {
          logger.warning(" Zwanzig failed to converge. Zeros will be used for seed energies.");
          seedType = SeedType.ZEROS;
          seedEnergies();
          return;
        }
      case ZEROS:
        fill(mbarFEEstimates, 0.0);
        break;
      default:
        throw new IllegalArgumentException("Seed type not supported");
    }
  }

  /**
   * Get the MBAR free-energy estimates at each lambda value.
   */
  @Override
  public void estimateDG() {
    estimateDG(false);
  }

  /**
   * MBAR solved with self-consistent iteration and Newton/L-BFGS optimization.
   */
  @Override
  public void estimateDG(boolean randomSamples) {
    if (MultistateBennettAcceptanceRatio.VERBOSE) {
      logger.setLevel(java.util.logging.Level.FINE);
    }

    // Bootstrap needs resetting to zeros
    fill(mbarFEEstimates, 0.0);
    if (FORCE_ZEROS_SEED) {
      seedType = SeedType.ZEROS;
    }
    seedEnergies();
    if (stream(mbarFEEstimates).anyMatch(Double::isInfinite) || stream(mbarFEEstimates).anyMatch(Double::isNaN)) {
      seedType = SeedType.ZEROS;
      seedEnergies();
    }
    if (MultistateBennettAcceptanceRatio.VERBOSE) {
      logger.info(" Seed Type: " + seedType);
      logger.info(" MBAR FE Estimates after seeding: " + Arrays.toString(mbarFEEstimates));
    }

    // Precompute beta for each state.
    rtValues = new double[nLambdaStates];
    double[] invRTValues = new double[nLambdaStates];
    for (int i = 0; i < nLambdaStates; i++) {
      rtValues[i] = Constants.R * temperatures[i];
      invRTValues[i] = 1.0 / rtValues[i];
    }

    // Find repeated snapshots if from continuous lambda
    int numEvaluations = eAllFlat[0].length;

    // The number of samples per state must sum to the number of evaluations.
    int totalSamples = stream(nSamples).sum();
    samplesPerState = stream(nSamples).mapToDouble(n -> (double) n * numEvaluations / totalSamples).toArray();

    // Sample random snapshots from each window.
    int[][] indices = new int[nLambdaStates][numEvaluations];
    if (randomSamples) {
      // Build random indices vector maintaining snapshot nums!
      int[] randomIndices = new int[numEvaluations];
      int[] blocks = totalSamples == numEvaluations ? nSamples : new int[] {numEvaluations};
      int start = 0;
      for (int snap : blocks) {
        int[] blockIndices = getBootstrapIndices(snap, random);
        for (int i = 0; i < snap; i++) {
          // Replace each sample with one from the same window.
          randomIndices[start + i] = start + blockIndices[i];
        }
        start += snap;
      }
      for (int i = 0; i < nLambdaStates; i++) {
        // Use the same random indices across lambda values
        indices[i] = randomIndices;
      }
    } else {
      for (int i = 0; i < numEvaluations; i++) {
        for (int j = 0; j < nLambdaStates; j++) {
          indices[j][i] = i;
        }
      }
    }

    // Precompute reducedPotentials since it doesn't change
    reducedPotentials = new double[nLambdaStates][numEvaluations];
    minPotential = Double.POSITIVE_INFINITY;
    for (int state = 0; state < eAllFlat.length; state++) { // For each lambda value
      for (int n = 0; n < eAllFlat[0].length; n++) {
        reducedPotentials[state][n] = eAllFlat[state][indices[state][n]] * invRTValues[state];
        if (reducedPotentials[state][n] < minPotential) {
          minPotential = reducedPotentials[state][n];
        }
      }
    }

    // Subtract the minimum potential from all potentials (we are calculating relative free energies anyway)
    for (int state = 0; state < nLambdaStates; state++) {
      for (int n = 0; n < numEvaluations; n++) {
        reducedPotentials[state][n] -= minPotential;
      }
    }

    // Remove reduced potential arrays where snaps are zero since they cause issues for N.R. and SCI
    // i.e. no trajectories for that lambda were generated/sampled, but other trajectories had potentials evaluated at that lambda
    ArrayList<Integer> zeroSnapLambdas = new ArrayList<>();
    ArrayList<Integer> sampledLambdas = new ArrayList<>();
    for (int i = 0; i < nLambdaStates; i++) {
      if (nSamples[i] == 0) {
        zeroSnapLambdas.add(i);
      } else {
        sampledLambdas.add(i);
      }
    }
    int nLambdaStatesTemp = nLambdaStates - zeroSnapLambdas.size();
    double[][] reducedPotentialsTemp = new double[nLambdaStates - zeroSnapLambdas.size()][numEvaluations];
    double[] mbarFEEstimatesTemp = new double[nLambdaStates - zeroSnapLambdas.size()];
    double[] snapsTemp = new double[nLambdaStates - zeroSnapLambdas.size()];
    if (!zeroSnapLambdas.isEmpty()) {
      int index = 0;
      for (int i = 0; i < nLambdaStates; i++) {
        if (!zeroSnapLambdas.contains(i)) {
          reducedPotentialsTemp[index] = reducedPotentials[i];
          mbarFEEstimatesTemp[index] = mbarFEEstimates[i];
          snapsTemp[index] = samplesPerState[i];
          index++;
        }
      }
      logger.info(" Sampled Lambdas: " + sampledLambdas);
      logger.info(" Zero Snap Lambdas: " + zeroSnapLambdas);
    } else { // If there aren't any zero snap lambdas, just use the original arrays
      reducedPotentialsTemp = reducedPotentials;
      mbarFEEstimatesTemp = mbarFEEstimates;
      snapsTemp = samplesPerState;
    }

    // SCI iterations used to start optimization of MBAR objective function.
    // Optimizers can struggle when starting too far from the minimum, but SCI doesn't.
    double omega = 1.5; // Parameter chosen empirically to work with most systems (> 2 works but not always).
    for (int i = 0; i < 10; i++) {
      double[] prevMBAR = copyOf(mbarFEEstimatesTemp, nLambdaStatesTemp);
      mbarFEEstimatesTemp = mbarSelfConsistentUpdate(reducedPotentialsTemp, snapsTemp, mbarFEEstimatesTemp);
      for (int j = 0; j < nLambdaStatesTemp; j++) { // SOR
        mbarFEEstimatesTemp[j] = omega * mbarFEEstimatesTemp[j] + (1 - omega) * prevMBAR[j];
      }
      if (!isFinite(mbarFEEstimatesTemp)) {
        throw new IllegalArgumentException("MBAR contains NaNs or Infs during startup SCI ");
      }
    }
    if (MultistateBennettAcceptanceRatio.VERBOSE) {
      logger.info(" Omega for SCI w/ relaxation: " + omega);
      logger.info(" MBAR FE Estimates after 10 SCI iterations: " + Arrays.toString(mbarFEEstimatesTemp));
    }

    if (nLambdaStatesTemp > 100) { // L-BFGS optimization for high granularity windows where the hessian is expensive
      try {
        if (MultistateBennettAcceptanceRatio.VERBOSE) {
          logger.info(" L-BFGS optimization started.");
        }
        sampledPotentials = reducedPotentialsTemp;
        sampledSamplesPerState = snapsTemp;
        int mCorrections = 5;
        double[] x = copyOf(mbarFEEstimatesTemp, nLambdaStatesTemp);
        double[] grad = mbarGradient(reducedPotentialsTemp, snapsTemp, mbarFEEstimatesTemp);
        double eps = 1.0E-4; // Gradient tolarance -> chosen since L-BFGS seems unstable with tight tolerances
        OptimizationListener listener = getOptimizationListener();
        LBFGS.minimize(nLambdaStatesTemp, mCorrections, x, mbarObjectiveFunction(reducedPotentialsTemp, snapsTemp, mbarFEEstimatesTemp),
            grad, eps, 1000, this, listener);
        if (isFinite(x)) {
          mbarFEEstimatesTemp = x;
        }
      } catch (Exception e) {
        logger.warning(" L-BFGS failed to converge. Message: " + e.getMessage());
      }
    }
    // Newton optimization, which only needs a few iterations after L-BFGS.
    mbarFEEstimatesTemp = newton(mbarFEEstimatesTemp, reducedPotentialsTemp, snapsTemp, tolerance);
    if (MultistateBennettAcceptanceRatio.VERBOSE) {
      logger.info(" MBAR FE Estimates after gradient optimization: " + Arrays.toString(mbarFEEstimatesTemp));
    }

    // Update the FE estimates with the optimized values from derivative-based optimization
    int count = 0;
    for (Integer i : sampledLambdas) {
      mbarFEEstimates[i] = mbarFEEstimatesTemp[count++];
    }

    // The free energies of states without samples are defined by those with samples.
    reducedFreeEnergies = mbarSelfConsistentUpdate(reducedPotentials, samplesPerState, mbarFEEstimates);

    // The weights for each state sum to 1 at convergence.
    double maxError = 0.0;
    for (double[] w : mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies)) {
      maxError = Math.max(maxError, abs(stream(w).sum() - 1.0));
    }
    if (!(maxError < 1.0E-4)) {
      logger.warning(format(" The MBAR free energies did not converge (the weights of a state differ from 1 by %8.2e).",
          maxError));
    }

    // Calculate uncertainties in kcal/mol.
    double[][] theta = mbarTheta(reducedPotentials, samplesPerState, reducedFreeEnergies); // Quite expensive
    for (int i = 0; i < nLambdaStates; i++) {
      for (int j = 0; j < nLambdaStates; j++) {
        theta[i][j] *= rtValues[i] * rtValues[j];
      }
    }
    mbarUncertainties = mbarUncertaintyCalc(theta);
    totalMBARUncertainty = mbarTotalUncertaintyCalc(theta);
    uncertaintyMatrix = diffMatrixCalculation(theta);
    if (!randomSamples && MultistateBennettAcceptanceRatio.VERBOSE) { // Never log for bootstrapping
      logWeights();
    }

    // Convert to kcal/mol & calculate differences/sums
    for (int i = 0; i < nLambdaStates; i++) {
      mbarFEEstimates[i] = reducedFreeEnergies[i] * rtValues[i];
    }
    for (int i = 0; i < nFreeEnergyDiffs; i++) {
      mbarFEDifferenceEstimates[i] = mbarFEEstimates[i + 1] - mbarFEEstimates[i];
    }

    mbarEnthalpy = mbarEnthalpyCalc();
    mbarEntropy = mbarEntropyCalc(mbarEnthalpy);

    totalMBAREstimate = stream(mbarFEDifferenceEstimates).sum();
  }

  /* /////// Misc. Methods //////////// */

  /**
   * Check that all values are finite.
   *
   * @param values The values to check.
   * @return False if any value is infinite or NaN.
   */
  private static boolean isFinite(double[] values) {
    return stream(values).allMatch(Double::isFinite);
  }

  /**
   * Print out, for each FE expectation, the sum of the weights for each trajectory. This
   * gives an array of length nLambdaStates, where each element is the sum of the weights
   * coming from the trajectory sampled at the lambda value corresponding to that index.
   *
   * <p>i.e. collapsedW[0][0] is the sum of the weights in W[0] from the trajectory sampled at
   * lambda 0. The diagonal of this matrix should be larger than all other values if that
   * window had proper sampling.
   */
  private void logWeights() {
    logger.info(" MBAR Weight Matrix Information Collapsed:");
    double[][] W = mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies);
    double[][] collapsedW = new double[W.length][W.length]; // Collapse W trajectory-wise (into K x K)
    for (int i = 0; i < nSamples.length; i++) {
      for (int j = 0; j < W.length; j++) {
        int start = 0;
        for (int k = 0; k < i; k++) {
          start += nSamples[k];
        }
        for (int k = 0; k < nSamples[i]; k++) {
          collapsedW[j][i] += W[j][start + k];
        }
      }
    }
    for (int i = 0; i < W.length; i++) {
      logger.info("\n Estimation " + i + ": " + Arrays.toString(collapsedW[i]));
    }
    double[] rowSum = new double[W.length];
    for (int i = 0; i < collapsedW[0].length; i++) {
      for (double[] trajectory : collapsedW) {
        rowSum[i] += trajectory[i];
      }
    }
    softMax(rowSum);
    logger.info("\n Softmax of trajectory weight: " + Arrays.toString(rowSum));
  }


  /* /////// Methods for calculating MBAR variables, vectors, and matrices. /////// */

  /**
   * MBAR objective function. This is used for L-BFGS optimization.
   *
   * @param reducedPotentials   -ln(boltzmann weights)
   * @param snapsPerLambda      number of snaps per state
   * @param freeEnergyEstimates free energies
   * @return The objective function value.
   */
  private static double mbarObjectiveFunction(double[][] reducedPotentials, double[] snapsPerLambda, double[] freeEnergyEstimates) {
    if (stream(freeEnergyEstimates).anyMatch(Double::isInfinite) || stream(freeEnergyEstimates).anyMatch(Double::isNaN)) {
      throw new IllegalArgumentException("MBAR contains NaNs or Infs.");
    }
    int nStates = freeEnergyEstimates.length;
    double[] log_denom_n = new double[reducedPotentials[0].length];
    for (int i = 0; i < reducedPotentials[0].length; i++) {
      double[] temp = new double[nStates];
      double maxTemp = Double.NEGATIVE_INFINITY;
      for (int j = 0; j < nStates; j++) {
        temp[j] = freeEnergyEstimates[j] - reducedPotentials[j][i];
        if (temp[j] > maxTemp) {
          maxTemp = temp[j];
        }
      }
      log_denom_n[i] = logSumExp(temp, snapsPerLambda, maxTemp);
    }
    double[] dotNkFk = new double[snapsPerLambda.length];
    for (int i = 0; i < snapsPerLambda.length; i++) {
      dotNkFk[i] = snapsPerLambda[i] * freeEnergyEstimates[i];
    }
    return stream(log_denom_n).sum() - stream(dotNkFk).sum();
  }

  /**
   * Gradient of the MBAR objective function. C6 in Shirts and Chodera 2008.
   *
   * @param reducedPotentials   energies
   * @param snapsPerLambda      number of snaps per state
   * @param freeEnergyEstimates free energies
   * @return Gradient for the mbar objective function.
   */
  private static double[] mbarGradient(double[][] reducedPotentials, double[] snapsPerLambda, double[] freeEnergyEstimates) {
    int nStates = freeEnergyEstimates.length;
    double[] log_num_k = new double[nStates];
    double[] log_denom_n = new double[reducedPotentials[0].length];
    double[][] logDiff = new double[reducedPotentials.length][reducedPotentials[0].length];
    double[] maxLogDiff = new double[nStates];
    Arrays.fill(maxLogDiff, Double.NEGATIVE_INFINITY);
    for (int i = 0; i < reducedPotentials[0].length; i++) {
      double[] temp = new double[nStates];
      double maxTemp = Double.NEGATIVE_INFINITY;
      for (int j = 0; j < nStates; j++) {
        temp[j] = freeEnergyEstimates[j] - reducedPotentials[j][i];
        if (temp[j] > maxTemp) {
          maxTemp = temp[j];
        }
      }
      log_denom_n[i] = logSumExp(temp, snapsPerLambda, maxTemp);
      for (int j = 0; j < nStates; j++) {
        logDiff[j][i] = -log_denom_n[i] - reducedPotentials[j][i];
        if (logDiff[j][i] > maxLogDiff[j]) {
          maxLogDiff[j] = logDiff[j][i];
        }
      }
    }
    for (int i = 0; i < nStates; i++) {
      log_num_k[i] = logSumExp(logDiff[i], maxLogDiff[i]);
    }
    double[] grad = new double[nStates];
    for (int i = 0; i < nStates; i++) {
      grad[i] = -1.0 * snapsPerLambda[i] * (1.0 - exp(freeEnergyEstimates[i] + log_num_k[i]));
    }
    return grad;
  }

  /**
   * Hessian of the MBAR objective function. C9 in Shirts and Chodera 2008.
   *
   * @param reducedPotentials   energies
   * @param snapsPerLambda      number of snaps per state
   * @param freeEnergyEstimates free energies
   * @return Hessian for the mbar objective function.
   */
  private static double[][] mbarHessian(double[][] reducedPotentials, double[] snapsPerLambda, double[] freeEnergyEstimates) {
    int nStates = freeEnergyEstimates.length;
    double[][] W = mbarW(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
    // h = dot(W.T, W) * snapsPerLambda * snapsPerLambda[:, newaxis] - diag(W.sum(0) * snapsPerLambda)
    double[][] hessian = new double[nStates][nStates];
    for (int i = 0; i < nStates; i++) {
      for (int j = 0; j < nStates; j++) {
        if (j < i) { // The upper triangle of row j is complete.
          hessian[i][j] = hessian[j][i];
          continue;
        }
        double sum = 0.0;
        for (int k = 0; k < reducedPotentials[0].length; k++) {
          sum += W[i][k] * W[j][k];
        }
        hessian[i][j] = sum * snapsPerLambda[i] * snapsPerLambda[j];
      }
      double wSum = 0.0;
      for (int k = 0; k < W[i].length; k++) {
        wSum += W[i][k];
      }
      hessian[i][i] -= wSum * snapsPerLambda[i];
    }
    // h = -h
    for (int i = 0; i < nStates; i++) {
      for (int j = 0; j < nStates; j++) {
        hessian[i][j] = -hessian[i][j];
      }
    }
    return hessian;
  }

  /**
   * W = exp(freeEnergyEstimates - reducedPotentials.T - log_denominator_n[:, newaxis])
   * Eq. 9 in Shirts and Chodera 2008.
   *
   * @param reducedPotentials   energies
   * @param snapsPerLambda      number of snaps per state
   * @param freeEnergyEstimates free energies
   * @return W matrix.
   */
  private static double[][] mbarW(double[][] reducedPotentials, double[] snapsPerLambda, double[] freeEnergyEstimates) {
    int nStates = freeEnergyEstimates.length;
    double[] log_denom_n = new double[reducedPotentials[0].length];
    for (int i = 0; i < reducedPotentials[0].length; i++) {
      double[] temp = new double[nStates];
      double maxTemp = Double.NEGATIVE_INFINITY;
      for (int j = 0; j < nStates; j++) {
        temp[j] = freeEnergyEstimates[j] - reducedPotentials[j][i];
        if (temp[j] > maxTemp) {
          maxTemp = temp[j];
        }
      }
      // log_denom_n = calculates log(sumOverStates(N_k * exp(FE[j] - reducedPotentials[j][i])))
      log_denom_n[i] = logSumExp(temp, snapsPerLambda, maxTemp);
    }
    // logW = freeEnergyEstimates - reducedPotentials.T - log_denominator_n[:, newaxis]
    // freeEnergyEstimates[i] = log(ck / ci) --> ratio of normalization constants
    double[][] W = new double[nStates][reducedPotentials[0].length];
    for (int i = 0; i < nStates; i++) {
      for (int j = 0; j < reducedPotentials[0].length; j++) {
        W[i][j] = exp(freeEnergyEstimates[i] - reducedPotentials[i][j] - log_denom_n[j]);
      }
    }
    return W;
  }

  /**
   * Calculate the difference in average potential energy between neighboring states.
   *
   * @return The enthalpy differences in kcal/mol.
   */
  private double[] mbarEnthalpyCalc() {
    double[][] W = mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies);
    double[] averagePotential = new double[nLambdaStates];
    for (int i = 0; i < nLambdaStates; i++) {
      averagePotential[i] = rtValues[i] * (computeExpectation(W[i], reducedPotentials[i]) + minPotential);
    }
    double[] enthalpy = new double[nFreeEnergyDiffs];
    for (int i = 0; i < enthalpy.length; i++) {
      enthalpy[i] = averagePotential[i + 1] - averagePotential[i];
    }
    return enthalpy;
  }

  private double[] mbarEntropyCalc(double[] mbarEnthalpy) {
    double[] entropy = new double[nFreeEnergyDiffs];
    for (int i = 0; i < entropy.length; i++) {
      entropy[i] = mbarEnthalpy[i] - mbarFEDifferenceEstimates[i]; // dG = dH - TdS || TdS = dH - dG
    }
    return entropy;
  }

  /**
   * Weight observable by exp(bias/RT) prior to computing expectation when set.
   *
   * @param biasAll
   * @param multiDataObservable
   */
  public void setBiasData(double[][][] biasAll, boolean multiDataObservable) {
    biasFlat = new double[biasAll.length][biasAll.length * biasAll[0][0].length];
    if (multiDataObservable) { // Flatten data
      int[] snapsT = new int[biasAll.length];
      int[] nanCount = new int[biasAll.length];
      for (int i = 0; i < biasAll.length; i++) {
        ArrayList<Double> temp = new ArrayList<>();
        double maxBias = Double.NEGATIVE_INFINITY;
        for (int j = 0; j < biasAll.length; j++) {
          int count = 0;
          int countNaN = 0;
          for (int k = 0; k < biasAll[j][i].length; k++) {
            // Don't include NaN values
            if (!Double.isNaN(biasAll[j][i][k])) {
              temp.add(biasAll[j][i][k]);
              if (biasAll[j][i][k] > maxBias) {
                maxBias = biasAll[j][i][k];
              }
              count++;
            } else {
              countNaN++;
            }
          }
          snapsT[j] = count;
          nanCount[j] = countNaN;
        }
        biasFlat[i] = temp.stream().mapToDouble(Double::doubleValue).toArray();
        // Regularize bias for this lambda
        for (int j = 0; j < biasFlat[i].length; j++) {
          biasFlat[i][j] -= maxBias;
        }
      }
    } else { // Put relevant data into the 0th index
      int count = 0;
      double maxBias = Double.NEGATIVE_INFINITY;
      for (int i = 0; i < biasAll.length; i++) {
        for (int j = 0; j < biasAll[0][0].length; j++) {
          if (!Double.isNaN(biasAll[i][i][j])) {
            biasFlat[0][count] = biasAll[i][i][j];
            if (biasAll[i][i][j] > maxBias) {
              maxBias = biasAll[i][i][j];
            }
            count++;
          }
        }
      }
      // Regularize bias for this lambda
      for (int i = 0; i < biasFlat[0].length; i++) {
        biasFlat[0][i] -= maxBias;
      }
    }
  }

  public void setBiasData(double[][] biasData) {
    this.biasFlat = biasData;
    // Regularize bias for this lambda
    for (int i = 0; i < biasFlat.length; i++) {
      double maxBias = Double.NEGATIVE_INFINITY;
      for (int j = 0; j < biasFlat[i].length; j++) {
        if (biasFlat[i][j] > maxBias) {
          maxBias = biasFlat[i][j];
        }
      }
      for (int j = 0; j < biasFlat[i].length; j++) {
        biasFlat[i][j] -= maxBias;
      }
    }
  }

  public void setObservableData(double[][][] oAll, boolean multiDataObservable, boolean uncertainties) {
    oAllFlat = new double[oAll.length][oAll.length * oAll[0][0].length];
    if (multiDataObservable) { // Flatten data
      int[] snapsT = new int[oAll.length];
      int[] nanCount = new int[oAll.length];
      for (int i = 0; i < oAll.length; i++) {
        ArrayList<Double> temp = new ArrayList<>();
        for (int j = 0; j < oAll.length; j++) {
          int count = 0;
          int countNaN = 0;
          for (int k = 0; k < oAll[j][i].length; k++) {
            // Don't include NaN values
            if (!Double.isNaN(oAll[j][i][k])) {
              temp.add(oAll[j][i][k]);
              count++;
            } else {
              countNaN++;
            }
          }
          snapsT[j] = count;
          nanCount[j] = countNaN;
        }
        oAllFlat[i] = temp.stream().mapToDouble(Double::doubleValue).toArray();
      }
    } else { // Put relevant data into the 0th index
      int count = 0;
      for (int i = 0; i < oAll.length; i++) {
        for (int j = 0; j < oAll[0][0].length; j++) {
          if (!Double.isNaN(oAll[i][i][j])) {
            oAllFlat[0][count] = oAll[i][i][j]; // Note [i][i] indexing
            count++;
          }
        }
      }
    }
    // OST Data
    if (biasFlat != null) {
      for (int i = 0; i < oAllFlat.length; i++) {
        for (int j = 0; j < oAllFlat[i].length; j++) {
          oAllFlat[i][j] *= exp(biasFlat[i][j] / rtValues[i]);
        }
      }
    }
    this.fillObservationExpectations(multiDataObservable, uncertainties);
  }

  public void setObservableData(double[][] oAll, boolean uncertainties) {
    oAllFlat = oAll;
    // OST Data
    if (biasFlat != null) {
      if (oAllFlat.length != biasFlat.length || oAllFlat[0].length != biasFlat[0].length) {
        logger.severe("Observable and bias data are not the same size. Exiting.");
      }
      for (int i = 0; i < oAllFlat.length; i++) {
        for (int j = 0; j < oAllFlat[i].length; j++) {
          oAllFlat[i][j] *= exp(biasFlat[i][j] / rtValues[i]);
        }
      }
    }
    this.fillObservationExpectations(oAllFlat.length != 1, uncertainties);
  }

  public double getTIIntegral() {
    // Use the lambda value of each average, because they may not be evenly spaced.
    int n = mbarObservableEnsembleAverages.length;
    double[] x = n == lamValues.length ? lamValues : Integrate1DNumeric.generateXPoints(0, 1, n, false);
    DataSet dSet = new DoublesDataSet(x, mbarObservableEnsembleAverages, false);
    return Integrate1DNumeric.integrateData(dSet, Integrate1DNumeric.IntegrationSide.LEFT, Integrate1DNumeric.IntegrationType.TRAPEZOIDAL);
  }

  /**
   * Get the overlap matrix. Element [i][j] is the average probability that a snapshot from state i would be
   * attributed to state j, so each row sums to 1. Neighboring states need overlap for a reliable result.
   *
   * @return The overlap matrix.
   */
  public double[][] getOverlap() {
    double[][] w = mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies);
    double[][] overlap = new double[nLambdaStates][nLambdaStates];
    for (int i = 0; i < nLambdaStates; i++) {
      for (int j = 0; j < nLambdaStates; j++) {
        double sum = 0.0;
        for (int n = 0; n < w[i].length; n++) {
          sum += w[i][n] * w[j][n];
        }
        overlap[i][j] = samplesPerState[j] * sum;
      }
    }
    return overlap;
  }

  /**
   * Calculate expectation of samples from W matrix. Optionally calculate the uncertainty with
   * augmented W matrix (incurs a significant computational cost ~10-20x MBAR calculation).
   *
   * @return Uncertainty of the observable.
   */
  private void fillObservationExpectations(boolean multiData, boolean uncertainties) {
    if (multiData) {
      mbarObservableEnsembleAverages = new double[oAllFlat.length];
      mbarObservableEnsembleAverageUncertainties = new double[oAllFlat.length];
      double[][] W = mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies);
      for (int i = 0; i < oAllFlat.length; i++) {
        mbarObservableEnsembleAverages[i] = computeExpectation(W[i], oAllFlat[i]);
        if (uncertainties) {
          mbarObservableEnsembleAverageUncertainties[i] = computeExpectationStd(oAllFlat[i])[i];
        }
      }
    } else {
      mbarObservableEnsembleAverages = computeExpectations(oAllFlat[0]);
      if (uncertainties) {
        mbarObservableEnsembleAverageUncertainties = computeExpectationStd(oAllFlat[0]);
      }
    }
  }

  /**
   * Compute the MBAR expectation of a given observable (1xN) for each K. This observable
   * could be something like x, x^2 (where x is equilibrium for a harmonic oscillator),
   * or some other function of the configuration X like RMSD from a target conformation.
   * Additionally, it could be evaluations of some potential at a specific lambda value.
   * Each trajectory snap should have a corresponding observable value (or evaluation).
   *
   * @param samples
   * @return
   */
  private double[] computeExpectations(double[] samples) {
    double[][] W = mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies);
    double[] expectation = new double[W.length];
    for (int i = 0; i < W.length; i++) {
      expectation[i] = computeExpectation(W[i], samples);
    }
    return expectation;
  }

  /**
   * Compute the expectation of an observable for one state.
   *
   * @param weights The weight of each sample for the state.
   * @param samples The value of the observable for each sample.
   * @return The expectation.
   */
  private static double computeExpectation(double[] weights, double[] samples) {
    if (weights.length != samples.length) {
      logger.severe("Samples and W matrix are not the same length. Exiting.");
    }
    double expectation = 0.0;
    for (int i = 0; i < weights.length; i++) {
      expectation += weights[i] * samples[i];
    }
    return expectation;
  }

  /**
   * Eq. 13-15 in Shirts and Chodera (2008) for the MBAR observable uncertainty calculation.
   *
   * @param samples      The value of the observable for each sample, which must be positive.
   * @param expectations The expectation of the observable for each state.
   * @return The weight matrix followed by the weights for the observable.
   */
  private double[][] mbarAugmentedW(double[] samples, double[] expectations) {
    int nStates = reducedFreeEnergies.length;
    double[][] W = mbarW(reducedPotentials, samplesPerState, reducedFreeEnergies);
    double[][] augmentedW = new double[nStates * 2][samples.length];
    for (int i = 0; i < nStates; i++) {
      augmentedW[i] = W[i];
      for (int j = 0; j < samples.length; j++) {
        // The normalization constant is the expectation (Eq. 14).
        augmentedW[i + nStates][j] = W[i][j] * samples[j] / expectations[i];
      }
    }
    return augmentedW;
  }

  /**
   * Compute the MBAR uncertainty of an observable. The equations for this are not clear,
   * but we append an augmented weight matrix (calculated by multiplying the observed values
   * into the W matrix calculation) to the original W matrix. This is then used to calculate
   * theta.
   *
   * @param samples The value of the observable for each sample.
   * @return The uncertainty of the observable for each state.
   */
  private double[] computeExpectationStd(double[] samples) {
    // The weights of the observable must be positive. Adding a constant does not change its uncertainty.
    double min = stream(samples).min().orElse(0.0);
    double max = stream(samples).max().orElse(0.0);
    if (max == min) {
      return new double[reducedFreeEnergies.length];
    }
    double shift = 1.0E-6 * (max - min) - min;
    double[] shiftedSamples = stream(samples).map(value -> value + shift).toArray();
    double[] expectations = computeExpectations(shiftedSamples);

    int nStates = expectations.length;
    double[] extendedSnaps = copyOf(samplesPerState, 2 * nStates);
    double[][] theta = mbarTheta(extendedSnaps, mbarAugmentedW(shiftedSamples, expectations));
    double[] sigma = new double[nStates];
    for (int i = 0; i < nStates; i++) {
      double variance = theta[i][i] + theta[i + nStates][i + nStates] - 2.0 * theta[i][i + nStates];
      sigma[i] = expectations[i] * sqrt(Math.max(variance, 0.0));
    }
    return sigma;
  }

  /**
   * MBAR uncertainty calculation.
   *
   * @return Uncertainties for the MBAR free energy estimates.
   */
  private static double[] mbarUncertaintyCalc(double[][] theta) {
    double[] uncertainties = new double[theta.length - 1];
    // del(dFij) = Theta[i,i] - 2 * Theta[i,j] + Theta[j,j]
    for (int i = 0; i < theta.length - 1; i++) {
      double variance = theta[i][i] - 2 * theta[i][i + 1] + theta[i + 1][i + 1];
      // Round-off can give a negative value if the states are identical.
      uncertainties[i] = sqrt(Math.max(variance, 0.0));
    }
    return uncertainties;
  }

  /**
   * MBAR total uncertainty calculation. Eq 12 in Shirts and Chodera (2008).
   *
   * @param theta matrix of covariances
   * @return Total uncertainty for the MBAR free energy estimates.
   */
  private static double mbarTotalUncertaintyCalc(double[][] theta) {
    int nStates = theta.length;
    return sqrt(Math.max(theta[0][0] - 2 * theta[0][nStates - 1] + theta[nStates - 1][nStates - 1], 0.0));
  }

  /**
   * Theta = W.T @ (I - W @ diag(snapsPerState) @ W.T)^-1 @ W.
   * <p>
   * Requires calculation and inversion of W matrix.
   * D4 from supp info of MBAR paper used instead to reduce storage and comp. complexity.
   *
   * @param reducedPotentials energies
   * @param snapsPerState     number of snaps per state
   * @param freeEnergies      free energies
   * @return Theta matrix.
   */
  private static double[][] mbarTheta(double[][] reducedPotentials, double[] snapsPerState, double[] freeEnergies) {
    return mbarTheta(snapsPerState, mbarW(reducedPotentials, snapsPerState, freeEnergies));
  }

  /**
   * Compute theta with a given W matrix.
   *
   * @param snapsPerState
   * @param W
   * @return
   */
  private static double[][] mbarTheta(double[] snapsPerState, double[][] W) {
    int nStates = W.length;
    // The right singular vectors (V) and singular values (S) of W are available from its K x K product.
    double[][] product = new double[nStates][nStates];
    for (int i = 0; i < nStates; i++) {
      for (int j = i; j < nStates; j++) {
        double sum = 0.0;
        for (int k = 0; k < W[i].length; k++) {
          sum += W[i][k] * W[j][k];
        }
        product[i][j] = sum;
        product[j][i] = sum;
      }
    }
    EigenDecomposition eigen = new EigenDecomposition(MatrixUtils.createRealMatrix(product));
    RealMatrix V = eigen.getV();
    RealMatrix S = MatrixUtils.createRealDiagonalMatrix(
        stream(eigen.getRealEigenvalues()).map(value -> sqrt(Math.max(value, 0.0))).toArray());
    RealMatrix I = MatrixUtils.createRealIdentityMatrix(nStates);
    RealMatrix NkMatrix = MatrixUtils.createRealDiagonalMatrix(snapsPerState);

    // W.T @ (I - W @ diag(snapsPerState) @ W.T)^-1 @ W
    // = V @ S @ (I - S @ V.T @ diag(snapsPerState) @ V @ S)^-1 @ S @ V.T
    RealMatrix VS = V.multiply(S);
    RealMatrix theta = I.subtract(VS.transpose().multiply(NkMatrix).multiply(VS));
    return VS.multiply(pseudoInverse(theta)).multiply(VS.transpose()).getData();
  }

  /**
   * Compute the pseudo-inverse of a symmetric matrix. The matrix used to compute theta is always singular,
   * because the free energies are only defined up to a constant.
   *
   * @param matrix A symmetric matrix.
   * @return The pseudo-inverse.
   */
  private static RealMatrix pseudoInverse(RealMatrix matrix) {
    // Remove any asymmetry due to round-off.
    EigenDecomposition eigen = new EigenDecomposition(matrix.add(matrix.transpose()).scalarMultiply(0.5));
    double[] values = eigen.getRealEigenvalues();
    // The same tolerance is used by PyMBAR.
    double tolerance = 1.0E-10 * stream(values).map(Math::abs).max().orElse(0.0);
    RealMatrix inverse = MatrixUtils.createRealDiagonalMatrix(
        stream(values).map(value -> abs(value) > tolerance ? 1.0 / value : 0.0).toArray());
    return eigen.getV().multiply(inverse).multiply(eigen.getVT());
  }

  /**
   * MBAR uncertainty matrix calculation. diff[i][j] gives FE uncertainty of moving between
   * lambda i-> j.
   *
   * @param theta matrix of covariances
   * @return Diff matrix for the MBAR free energy estimates.
   */
  private static double[][] diffMatrixCalculation(double[][] theta) {
    double[][] diffMatrix = new double[theta.length][theta.length];
    for (int i = 0; i < diffMatrix.length; i++) {
      for (int j = 0; j < diffMatrix.length; j++) {
        diffMatrix[i][j] = sqrt(Math.max(theta[i][i] - 2 * theta[i][j] + theta[j][j], 0.0));
      }
    }
    return diffMatrix;
  }

  /* /////// Methods for solving MBAR with self-consistent iteration, L-BFGS optimization, and Newton-Raphson. ////// */

  /**
   * Self-consistent iteration to update free energies. Eq. 11 from Shirts and Chodera (2008).
   *
   * @param reducedPotential    energies
   * @param snapsPerLambda      number of snaps per state
   * @param freeEnergyEstimates free energies
   * @return updated free energies
   */
  private static double[] mbarSelfConsistentUpdate(double[][] reducedPotential, double[] snapsPerLambda,
                                                   double[] freeEnergyEstimates) {
    int nStates = freeEnergyEstimates.length;
    double[] updatedF_k = new double[nStates];
    double[] log_denom_n = new double[reducedPotential[0].length];
    double[][] logDiff = new double[reducedPotential.length][reducedPotential[0].length];
    double[] maxLogDiff = new double[nStates];
    fill(maxLogDiff, Double.NEGATIVE_INFINITY);
    for (int i = 0; i < reducedPotential[0].length; i++) {
      double[] temp = new double[nStates];
      double maxTemp = Double.NEGATIVE_INFINITY;
      for (int j = 0; j < nStates; j++) {
        temp[j] = freeEnergyEstimates[j] - reducedPotential[j][i];
        if (temp[j] > maxTemp) {
          maxTemp = temp[j];
        }
      }
      log_denom_n[i] = logSumExp(temp, snapsPerLambda, maxTemp);
      for (int j = 0; j < nStates; j++) {
        logDiff[j][i] = -log_denom_n[i] - reducedPotential[j][i];
        if (logDiff[j][i] > maxLogDiff[j]) {
          maxLogDiff[j] = logDiff[j][i];
        }
      }
    }

    for (int i = 0; i < nStates; i++) {
      updatedF_k[i] = -1.0 * logSumExp(logDiff[i], maxLogDiff[i]);
    }

    // Constrain f1=0 over the course of iterations to prevent uncontrolled growth in magnitude
    double norm = updatedF_k[0];
    updatedF_k[0] = 0.0;
    for (int i = 1; i < nStates; i++) {
      updatedF_k[i] = updatedF_k[i] - norm;
    }

    return updatedF_k;
  }

  /**
   * Newton-Raphson step for MBAR optimization. The first free energy is constant, because the free energies are
   * only defined up to a constant.
   *
   * @param n       current free energies.
   * @param grad    gradient of the objective function.
   * @param hessian hessian of the objective function.
   * @return updated free energies, or null if the hessian is singular.
   */
  private static double[] newtonStep(double[] n, double[] grad, double[][] hessian) {
    int size = n.length - 1;
    double[] nPlusOne = copyOf(n, n.length);
    if (size > 0) {
      try {
        RealMatrix matrix = MatrixUtils.createRealMatrix(hessian).getSubMatrix(1, size, 1, size);
        double[] step = new LUDecomposition(matrix).getSolver()
            .solve(new ArrayRealVector(grad, 1, size)).toArray();
        for (int i = 0; i < size; i++) {
          nPlusOne[i + 1] -= step[i];
        }
      } catch (SingularMatrixException e) {
        return null;
      }
    }
    return nPlusOne;
  }

  /**
   * Newton-Raphson optimization for MBAR. If overlap between states is poor, then Newton steps can diverge, so
   * a self-consistent iteration is used instead whenever it has a smaller gradient (as in PyMBAR).
   *
   * @param freeEnergyEstimates free energies.
   * @param reducedPotentials   energies.
   * @param snapsPerLambda      number of snaps per state.
   * @param tolerance           convergence tolerance.
   * @return updated free energies.
   */
  private static double[] newton(double[] freeEnergyEstimates, double[][] reducedPotentials,
                                 double[] snapsPerLambda, double tolerance) {
    double[] grad = mbarGradient(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
    int maxIterations = 1000;
    int iter = 0;
    while (iter < maxIterations) {
      iter++;
      double[] update = mbarSelfConsistentUpdate(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
      double[] updateGrad = mbarGradient(reducedPotentials, snapsPerLambda, update);
      double[] newton = newtonStep(freeEnergyEstimates, grad,
          mbarHessian(reducedPotentials, snapsPerLambda, freeEnergyEstimates));
      if (newton != null && isFinite(newton)) {
        double[] newtonGrad = mbarGradient(reducedPotentials, snapsPerLambda, newton);
        if (isFinite(newtonGrad) && sumAbs(newtonGrad) <= sumAbs(updateGrad)) {
          update = newton;
          updateGrad = newtonGrad;
        }
      }
      // The Newton step is the distance to the minimum, while self-consistent iterations can be slow.
      double[] step = newton != null && isFinite(newton) ? newton : update;
      double change = 0.0;
      for (int i = 0; i < step.length; i++) {
        double difference = (step[i] - step[0]) - (freeEnergyEstimates[i] - freeEnergyEstimates[0]);
        change = Math.max(change, abs(difference));
      }
      freeEnergyEstimates = update;
      grad = updateGrad;
      if (change < tolerance) {
        break;
      }
    }
    if (MultistateBennettAcceptanceRatio.VERBOSE) {
      logger.info(format(" Newton iterations (max %d): %d", maxIterations, iter));
    }
    return freeEnergyEstimates;
  }

  /**
   * Sum the absolute values.
   */
  private static double sumAbs(double[] values) {
    return stream(values).map(Math::abs).sum();
  }

  /**
   * Calculates the log of the sum of the exponential of the given values.
   * <p>
   * The max value is subtracted from each value in the array before exponentiation to prevent overflow.
   *
   * @param values The values to exponential and sum.
   * @param max    The max value is subtracted from each value in the array prior to exponentiation.
   * @return the sum
   */
  private static double logSumExp(double[] values, double max) {
    double[] b = new double[values.length];
    Arrays.fill(b, 1.0);
    return logSumExp(values, b, max);
  }

  /**
   * Calculates the log of the sum of the exponential of the given values.
   * <p>
   * The max value is subtracted from each value in the array before exponentiation to prevent overflow.
   * MBAR calculation is easiest to do in log terms, only exponentiating when required. Prevents zeros
   * in the denominator.
   *
   * @param values The values to exponential and sum.
   * @param max    The max value is subtracted from each value in the array prior to exponentiation.
   * @param b      Weights for each value in the array.
   * @return the sum
   */
  private static double logSumExp(double[] values, double[] b, double max) {
    // ChatGPT mostly wrote this and I tweaked it to match more closely with scipy's log-sum-exp implementation
    // Find the maximum value in the array.
    assert values.length == b.length : "values and b must be the same length";

    // Subtract the maximum value from each value in the array, exponential the result, and add up these values.
    double sum = 0.0;
    for (int i = 0; i < values.length; i++) {
      sum += b[i] * exp(values[i] - max);
    }

    // Take the natural logarithm of the sum and add the maximum value back in.
    return max + log(sum);
  }

  /**
   * Turns vector into probability distribution.
   *
   * @param values
   */
  private static void softMax(double[] values) {
    double max = stream(values).max().getAsDouble();
    double sum = 0.0;
    for (int i = 0; i < values.length; i++) {
      values[i] = exp(values[i] - max);
      sum += values[i];
    }
    for (int i = 0; i < values.length; i++) {
      values[i] /= sum;
    }
  }

  /**
   * TODO: Log out the MBAR optimization progress.
   *
   * @return
   */
  private OptimizationListener getOptimizationListener() {
    return new OptimizationListener() {
      @Override
      public boolean optimizationUpdate(int iter, int nBFGS, int nFunctionEvals, double gradientRMS,
                                        double coordinateRMS, double f, double df, double angle,
                                        LineSearch.LineSearchResult info) {
        return true;
      }
    };
  }

  /**
   * MBAR objective function evaluation at a given free energy estimate for L-BFGS optimization.
   *
   * @param x Input parameters.
   * @return The objective function value at the given parameters.
   */
  @Override
  public double energy(double[] x) {
    // Zero out the first term
    double tempO = x[0];
    x[0] = 0.0;
    for (int i = 1; i < x.length; i++) {
      x[i] -= tempO;
    }
    return mbarObjectiveFunction(sampledPotentials, sampledSamplesPerState, x);
  }

  /**
   * MBAR objective function evaluation and gradient at a given free energy estimate for L-BFGS optimization.
   *
   * @param x Input parameters.
   * @param g The gradient with respect to each parameter.
   * @return The objective function value at the given parameters.
   */
  @Override
  public double energyAndGradient(double[] x, double[] g) {
    double tempO = x[0];
    x[0] = 0.0;
    for (int i = 1; i < x.length; i++) {
      x[i] -= tempO;
    }
    double[] tempG = mbarGradient(sampledPotentials, sampledSamplesPerState, x);
    arraycopy(tempG, 0, g, 0, g.length);
    return mbarObjectiveFunction(sampledPotentials, sampledSamplesPerState, x);
  }

  @Override
  public double[] getCoordinates(double[] parameters) {
    return new double[0];
  }

  @Override
  public void setCoordinates(double[] parameters) {
    // Do nothing.
  }

  @Override
  public int getNumberOfVariables() {
    return 0;
  }

  @Override
  public double[] getScaling() {
    return null;
  }

  @Override
  public void setScaling(double[] scaling) {
  }

  @Override
  public double getTotalEnergy() {
    return 0;
  }

  /// ///// Getters and setters ////////

  public BennettAcceptanceRatio getBAR() {
    return new BennettAcceptanceRatio(lamValues, eLambdaMinusdL, eLambda, eLambdaPlusdL, temperatures);
  }

  @Override
  public MultistateBennettAcceptanceRatio copyEstimator() {
    return new MultistateBennettAcceptanceRatio(lamValues, eAll, temperatures, tolerance, seedType);
  }

  @Override
  public double[] getFreeEnergyDifferences() {
    return mbarFEDifferenceEstimates;
  }

  public double[] getMBARFreeEnergies() {
    return mbarFEEstimates;
  }

  public double[][] getReducedPotentials() {
    return reducedPotentials;
  }

  public int[] getSnaps() {
    return nSamples;
  }

  @Override
  public double[] getFEDifferenceUncertainties() {
    return mbarUncertainties;
  }

  public double[] getObservationEnsembleAverages() {
    return mbarObservableEnsembleAverages;
  }

  public double[] getObservationEnsembleUncertainties() {
    return mbarObservableEnsembleAverageUncertainties;
  }

  public double[][] getUncertaintyMatrix() {
    return uncertaintyMatrix;
  }

  @Override
  public double getTotalFreeEnergyDifference() {
    return totalMBAREstimate;
  }

  @Override
  public double getTotalFEDifferenceUncertainty() {
    return totalMBARUncertainty;
  }

  @Override
  public int getNumberOfBins() {
    return nFreeEnergyDiffs;
  }

  @Override
  public double[] getEnthalpyDifferences() {
    return mbarEnthalpy;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double getTotalEnthalpyDifference() {
    return getTotalEnthalpyDifference(mbarEnthalpy);
  }

  public double[] getBinEntropies() {
    return mbarEntropy;
  }

  public static void writeFile(double[][] energies, File file, double temperature) {
    writeFile(energies, file, temperature, null);
  }

  /**
   * Writes energies to a file, with the lambda values where they were evaluated on the first line.
   *
   * @param energies    The energies [lambda][snapshot].
   * @param file        The file to write.
   * @param temperature The temperature of the simulation (K).
   * @param lambdas     The lambda values, or null if they are evenly spaced.
   */
  public static void writeFile(double[][] energies, File file, double temperature, @Nullable double[] lambdas) {
    try (FileWriter fw = new FileWriter(file);
         BufferedWriter bw = new BufferedWriter(fw)) {
      // Write the number of snapshots and the temperature on the first line
      bw.write(energies[0].length + " " + temperature);
      if (lambdas != null) {
        bw.write(" " + LAMBDAS);
        for (double lambda : lambdas) {
          bw.write(" " + lambda);
        }
      }
      bw.newLine();

      // Write the energies
      StringBuilder sb = new StringBuilder();
      for (int i = 0; i < energies[0].length; i++) {
        sb.append("     ").append(i).append(" "); // Write the index of the snapshot
        for (int j = 0; j < energies.length; j++) {
          sb.append("    ").append(energies[j][i]).append(" ");
        }
        sb.append("\n");
        bw.write(sb.toString());
        sb = new StringBuilder(); // Very important
      }
    } catch (IOException e) {
      e.printStackTrace();
    }
  }

  /**
   * Test all MBAR methods individually with a simple Harmonic Oscillator test case with an
   * excess of samples. "PASS" indicates that the test passed, while "FAIL" followed by the
   * method name indicates that the test failed.
   * <p>
   * Last updated - 12/29/2026
   *
   * @return array of test results
   */
  public static String[] testMBARMethods() {
    // Set up highly converged test case
    double[] O_k = {1, 2, 3, 4};
    double[] K_k = {.5, 1.0, 1.5, 2};
    int[] N_k = {100000, 100000, 100000, 100000};
    double beta = 1.0;
    HarmonicOscillatorsTestCase testCase = new HarmonicOscillatorsTestCase(O_k, K_k, beta);
    String setting = "u_kln";
    Object[] sampleResult = testCase.sample(N_k, setting, (long) 0);
    double[][][] u_kln = (double[][][]) sampleResult[1];
    double[] temps = {1 / Constants.R};
    MultistateBennettAcceptanceRatio mbar = new MultistateBennettAcceptanceRatio(O_k, u_kln, temps, 1.0E-7, MultistateBennettAcceptanceRatio.SeedType.ZEROS);
    String[] results = new String[7];
    // Get required information for all methods
    double[][] reducedPotentials = mbar.getReducedPotentials();
    double[] freeEnergyEstimates = mbar.getMBARFreeEnergies();
    // Free energies that are not converged.
    double[] highTolFEEstimates = new double[]{0.0, 0.35798124225733474, 0.44721370511807645, 0.477203739646745};
    double[] zeros = new double[freeEnergyEstimates.length];
    double[] snapsPerLambda = mbar.samplesPerState;

    // getMBARFreeEnergies()
    double[] expectedFEEstimates = new double[]{0.0, 0.3474485765, 0.5460865697, 0.6866650969}; // PyMBAR 4.0.3
    boolean pass = normDiff(freeEnergyEstimates, expectedFEEstimates) < 1e-8;
    results[0] = pass ? "PASS" : "FAIL getMBARFreeEnergies()";

    // mbarObjectiveFunction()
    double objectiveFunction = mbarObjectiveFunction(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
    pass = !(abs(objectiveFunction - 4786294.2692739945) > 1e-5);
    objectiveFunction = mbarObjectiveFunction(reducedPotentials, snapsPerLambda, highTolFEEstimates);
    pass = !(abs(objectiveFunction - 4787001.700838844) > 1e-5) && pass;
    objectiveFunction = mbarObjectiveFunction(reducedPotentials, snapsPerLambda, zeros);
    pass = !(abs(objectiveFunction - 4792767.352152844) > 1e-5) && pass;
    results[1] = pass ? "PASS" : "FAIL mbarObjectiveFunction()";

    // mbarGradient()
    double[] gradient = mbarGradient(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
    double[] expected = new double[4]; // The gradient is zero at convergence.
    pass = !(normDiff(gradient, expected) > 4e-5);
    gradient = mbarGradient(reducedPotentials, snapsPerLambda, highTolFEEstimates);
    expected = new double[]{1969.705314577408, 5108.841258429764, -1072.9526887468976, -6005.593884267446};
    pass = !(normDiff(gradient, expected) > 4e-5) && pass;
    gradient = mbarGradient(reducedPotentials, snapsPerLambda, zeros);
    expected = new double[]{22797.82037585665, -3273.72282675803, -8859.999065013779, -10664.098484078011};
    pass = !(normDiff(gradient, expected) > 4e-5) && pass;
    results[2] = pass ? "PASS" : "FAIL mbarGradient()";

    pass = true;
    // mbarHessian()
    double[][] hessian = mbarHessian(reducedPotentials, snapsPerLambda,
        new double[]{0.0, 0.3474485596619945, 0.5460865684340613, 0.6866650788765148});
    double[][] expected2d = new double[][]{{47600.586808418964, -29977.008359691405, -12870.425573135915, -4753.1528755909385},
        {-29977.008359691405, 63767.745823769576, -24597.198354108747, -9193.539109971487},
        {-12870.425573135915, -24597.198354108747, 64584.87112481013, -27117.247197561417},
        {-4753.1528755909385, -9193.539109971487, -27117.247197561417, 41063.93918312612}};
    pass = !(normDiff(hessian, expected2d) > 16e-5);
    hessian = mbarHessian(reducedPotentials, snapsPerLambda, highTolFEEstimates);
    expected2d = new double[][]{{49168.30161780381, -31256.519016487477, -12983.708230229113, -4928.074371082683},
        {-31256.519016487477, 66075.94621325849, -25339.462656640117, -9479.964540130917},
        {-12983.708230229113, -25339.462656640117, 64308.30940252403, -25985.13851565483},
        {-4928.074371082683, -9479.964540130917, -25985.13851565483, 40393.1774268678}};
    pass = !(normDiff(hessian, expected2d) > 16e-5) && pass;
    hessian = mbarHessian(reducedPotentials, snapsPerLambda, zeros);
    expected2d = new double[][]{{56125.271437145464, -33495.87894376072, -15738.011263498352, -6891.381229885624},
        {-33495.87894376072, 64613.515110188295, -21970.091845920833, -9147.544320511564},
        {-15738.011263498352, -21970.091845920833, 61407.66256511316, -23699.55945569241},
        {-6891.381229885624, -9147.544320511564, -23699.55945569241, 39738.48500608951}};
    pass = !(normDiff(hessian, expected2d) > 16e-5) && pass;
    results[3] = pass ? "PASS" : "FAIL mbarHessian()";

    pass = true;
    // mbarTheta() --> Checked by diffMatrix
    double[][] theta = mbarTheta(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
    double[][] diff = diffMatrixCalculation(theta);
    expected2d = new double[][]{{0.0, 0.0020153934, 0.0034366570, 0.0049096903}, // PyMBAR 4.0.3
        {0.0020153934, 0.0, 0.0020625264, 0.0040636251},
        {0.0034366570, 0.0020625264, 0.0, 0.0026121848},
        {0.0049096903, 0.0040636251, 0.0026121848, 0.0}};
    pass = !(normDiff(diff, expected2d) > 1e-8);
    results[4] = pass ? "PASS" : "FAIL mbarTheta() or diffMatrixCalculation()";

    pass = true;
    // selfConsistentUpdate()
    double[] updatedF_k = mbarSelfConsistentUpdate(reducedPotentials, snapsPerLambda, freeEnergyEstimates);
    expected = new double[]{0.0, 0.3474485745068261, 0.5460865662904055, 0.6866650904438742};
    pass = !(normDiff(updatedF_k, expected) > 1e-5);
    updatedF_k = mbarSelfConsistentUpdate(reducedPotentials, snapsPerLambda, highTolFEEstimates);
    expected = new double[]{0.0, 0.327660608017009, 0.4775067849198251, 0.5586442310038073};
    pass = !(normDiff(updatedF_k, expected) > 1e-5) && pass;
    updatedF_k = mbarSelfConsistentUpdate(reducedPotentials, snapsPerLambda, zeros);
    expected = new double[]{0.0, 0.23865416150488983, 0.29814247007871764, 0.31813582643116334};
    pass = !(normDiff(updatedF_k, expected) > 1e-5) && pass;
    results[5] = pass ? "PASS" : "FAIL mbarSelfConsistentUpdate()";

    pass = true;
    // newton()
    updatedF_k = newton(highTolFEEstimates, reducedPotentials, snapsPerLambda, 1e-7);
    pass = !(normDiff(updatedF_k, freeEnergyEstimates) > 1e-5);
    updatedF_k = newton(zeros, reducedPotentials, snapsPerLambda, 1e-7);
    pass = !(normDiff(updatedF_k, freeEnergyEstimates) > 1e-5) && pass;
    results[6] = pass ? "PASS" : "FAIL newton()";

    return results;
  }

  private static double normDiff(double[] a, double[] b) {
    double sum = 0.0;
    for (int i = 0; i < a.length; i++) {
      sum += abs(a[i] - b[i]);
    }
    return sum;
  }

  private static double normDiff(double[][] a, double[][] b) {
    double sum = 0.0;
    for (int i = 0; i < a.length; i++) {
      for (int j = 0; j < a[i].length; j++) {
        sum += abs(a[i][j] - b[i][j]);
      }
    }
    return sum;
  }

  /**
   * Example MBAR code usage and comparison with analytic answers for Harmonic Oscillators.
   *
   * @param args
   */
  public static void main(String[] args) {
    // Generate sample data
    double[] equilPositions = {1, 2, 3, 4}; // Equilibrium positions
    double[] springConstants = {.5, 1.0, 1.5, 2}; // Spring constants
    int[] samples = {100000, 100000, 100000, 100000}; // Samples per state
    double beta = 1.0; // 1 / (kB * T) equivalent
    HarmonicOscillatorsTestCase testCase = new HarmonicOscillatorsTestCase(equilPositions, springConstants, beta);
    String setting = "u_kln";
    System.out.print("Generating sample data... ");
    Object[] sampleResult = testCase.sample(samples, setting, (long) 0); // Set seed to fixed value for reproducibility
    System.out.println("done. \n");
    double[] x_n = (double[]) sampleResult[0];
    double[][][] u_kln = (double[][][]) sampleResult[1];
    double[] temps = {1 / Constants.R}; // To be passed into MBAR to cancel out beta within calculation

    // Write file for comparison with pymbar
    // Output to forcefieldx/testing/mbar/data/harmonic_oscillators/mbarFiles/energies_{i}.mbar
    // Get absolute path to root of project
    String rootPath = new File("").getAbsolutePath();
    File outputPath = new File(rootPath + "/testing/mbar/data/harmonic_oscillators/mbarFiles");
    if (!outputPath.exists() && !outputPath.mkdirs()) {
      throw new RuntimeException("Failed to create directory: " + outputPath);
    }

    double[] temperatures = new double[equilPositions.length];
    Arrays.fill(temperatures, temps[0]);
    for (int i = 0; i < u_kln.length; i++) {
      File file = new File(outputPath, "energies_" + i + ".mbar");
      writeFile(u_kln[i], file, temperatures[i]);
    }

    // Create an instance of MultistateBennettAcceptanceRatio
    System.out.print("Creating MBAR instance and .estimateDG(false) with standard tolerance & zeros seeding...");
    //MultistateBennettAcceptanceRatio.VERBOSE = true; // Log Newton/SCI iters and other relevant information
    MultistateBennettAcceptanceRatio mbar = new MultistateBennettAcceptanceRatio(equilPositions, u_kln, temps, 1e-7, SeedType.ZEROS);
    System.out.println("done! \n\n");
    double[] mbarFEEstimates = Arrays.copyOf(mbar.mbarFEEstimates, mbar.mbarFEEstimates.length);
    double[] mbarEnthalpyDiff = Arrays.copyOf(mbar.mbarEnthalpy, mbar.mbarEnthalpy.length);
    double[] mbarEntropyDiff = Arrays.copyOf(mbar.mbarEntropy, mbar.mbarEntropy.length);
    double[] mbarUncertainties = Arrays.copyOf(mbar.mbarUncertainties, mbar.mbarUncertainties.length);
    double[][] mbarDiffMatrix = Arrays.copyOf(mbar.uncertaintyMatrix, mbar.uncertaintyMatrix.length);

    // Analytical free energies and entropies
    double[] analyticalFreeEnergies = testCase.analyticalFreeEnergies();
    double[] error = new double[analyticalFreeEnergies.length];
    for (int i = 0; i < error.length; i++) {
      error[i] = analyticalFreeEnergies[i] - mbarFEEstimates[i];
    }
    double[] temp = testCase.analyticalEntropies(0);
    double[] analyticEntropyDiff = new double[temp.length - 1];
    double[] errorEntropy = new double[temp.length - 1];
    for (int i = 0; i < analyticEntropyDiff.length; i++) {
      analyticEntropyDiff[i] = temp[i + 1] - temp[i];
      errorEntropy[i] = analyticEntropyDiff[i] - mbarEntropyDiff[i];
    }

    // Compare the calculated free energy differences with the analytical ones
    System.out.println("STANDARD THERMODYNAMIC CALCULATIONS: \n");
    System.out.println("Analytical Free Energies: " + Arrays.toString(analyticalFreeEnergies));
    System.out.println("MBAR Free Energies:       " + Arrays.toString(mbarFEEstimates));
    System.out.println("Free Energy Error:        " + Arrays.toString(error));
    System.out.println();
    System.out.println("MBAR dG:                  " + Arrays.toString(mbar.mbarFEDifferenceEstimates));
    System.out.println("MBAR Uncertainties:       " + Arrays.toString(mbarUncertainties));
    System.out.println("MBAR Enthalpy Changes:    " + Arrays.toString(mbarEnthalpyDiff));
    System.out.println();
    System.out.println("MBAR Entropy Changes:     " + Arrays.toString(mbarEntropyDiff));
    System.out.println("Analytic Entropy Changes: " + Arrays.toString(analyticEntropyDiff));
    System.out.println("Entropy Error:            " + Arrays.toString(errorEntropy));
    System.out.println();
    System.out.println("Uncertainty Diff Matrix: ");
    for (double[] matrix : mbarDiffMatrix) {
      System.out.println(Arrays.toString(matrix));
    }
    System.out.println("\n\n");

    // Observables
    System.out.println("MBAR DERIVED OBSERVABLES: \n");
    mbar.setObservableData(u_kln, true, true);
    double[] mbarObservableEnsembleAverages = Arrays.copyOf(mbar.mbarObservableEnsembleAverages,
        mbar.mbarObservableEnsembleAverages.length);
    double[] mbarObservableEnsembleAverageUncertainties = Arrays.copyOf(mbar.mbarObservableEnsembleAverageUncertainties,
        mbar.mbarObservableEnsembleAverageUncertainties.length);
    System.out.println("Multi-Data Observable Example u_kln:");
    System.out.println("MBAR Observable Ensemble Averages (Potential):              " + Arrays.toString(mbarObservableEnsembleAverages));
    System.out.println("Analytical Observable Ensemble Averages (Potential):        " + Arrays.toString(testCase.analyticalObservable("potential energy")));
    System.out.println("MBAR Observable Ensemble Average Uncertainties (Potential): " + Arrays.toString(mbarObservableEnsembleAverageUncertainties));
    System.out.println();

    // Reads data from xAll[0]
    double[][][] xAll = new double[equilPositions.length][equilPositions.length][x_n.length];
    for (int i = 0; i < xAll[0].length; i++) {
      for (int j = 0; j < xAll[0][0].length; j++) {
        // Copy data multiple times into same window
        xAll[0][i][j] = x_n[j];
      }
    }
    mbar.setObservableData(xAll, false, true);
    mbarObservableEnsembleAverages = Arrays.copyOf(mbar.mbarObservableEnsembleAverages,
        mbar.mbarObservableEnsembleAverages.length);
    mbarObservableEnsembleAverageUncertainties = Arrays.copyOf(mbar.mbarObservableEnsembleAverageUncertainties,
        mbar.mbarObservableEnsembleAverageUncertainties.length);
    System.out.println("Single-Data Observable Example x_n:");
    System.out.println("MBAR Observable Ensemble Averages (Position):              " + Arrays.toString(mbarObservableEnsembleAverages));
    System.out.println("Analytical Observable Ensemble Averages (Position):        " + Arrays.toString(testCase.analyticalMeans()));
    System.out.println("MBAR Observable Ensemble Average Uncertainties (Position): " + Arrays.toString(mbarObservableEnsembleAverageUncertainties));
    System.out.println();
  }

  /**
   * Harmonic oscillators test case generates data for testing the MBAR implementation
   */
  public static class HarmonicOscillatorsTestCase {
    private final double beta;
    private final double[] equilPositions;
    private final int n_states;
    private final double[] springConstants;

    public HarmonicOscillatorsTestCase(double[] O_k, double[] K_k, double beta) {
      this.beta = beta;
      this.equilPositions = O_k;
      this.n_states = O_k.length;
      this.springConstants = K_k;

      if (this.springConstants.length != this.n_states) {
        throw new IllegalArgumentException("Lengths of K_k and O_k should be equal");
      }
    }

    public double[] analyticalMeans() {
      return equilPositions;
    }

    public double[] analyticalStandardDeviations() {
      double[] deviations = new double[n_states];
      for (int i = 0; i < n_states; i++) {
        deviations[i] = Math.sqrt(1.0 / (beta * springConstants[i]));
      }
      return deviations;
    }

    public double[] analyticalObservable(String observable) {
      double[] result = new double[n_states];

      switch (observable) {
        case "position" -> {
          return analyticalMeans();
        }
        case "potential energy" -> {
          for (int i = 0; i < n_states; i++) {
            result[i] = 0.5 / beta;
          }
        }
        case "position^2" -> {
          for (int i = 0; i < n_states; i++) {
            result[i] = 1.0 / (beta * springConstants[i]) + Math.pow(equilPositions[i], 2);
          }
        }
        case "RMS displacement" -> {
          return analyticalStandardDeviations();
        }
      }

      return result;
    }

    public double[] analyticalFreeEnergies() {
      int subtractComponentIndex = 0;
      double[] fe = new double[n_states];
      double subtract = 0.0;
      for (int i = 0; i < n_states; i++) {
        fe[i] = -0.5 * Math.log(2 * Math.PI / (beta * springConstants[i]));
        if (i == 0) {
          subtract = fe[subtractComponentIndex];
        }
        fe[i] -= subtract;
      }
      return fe;
    }

    public double[] analyticalEntropies(int subtractComponent) {
      double[] entropies = new double[n_states];
      double[] potentialEnergy = analyticalObservable("analytical entropy");
      double[] freeEnergies = analyticalFreeEnergies();

      for (int i = 0; i < n_states; i++) {
        entropies[i] = potentialEnergy[i] - freeEnergies[i];
      }

      return entropies;
    }

    /**
     * Sample from harmonic oscillator with gaussian and standard deviation.
     *
     * @param N_k  number of snaps per state
     * @param mode only u_kn -> return K x N_tot matrix where u_kn[k,n] is reduced potential of sample n evaluated at state k
     * @return u_kn[k, n] is reduced potential of sample n evaluated at state k
     */
    public Object[] sample(int[] N_k, String mode, Long seed) {
      Random random = new Random(seed);

      int N_max = 0;
      for (int N : N_k) {
        if (N > N_max) {
          N_max = N;
        }
      }

      int N_tot = 0;
      for (int N : N_k) {
        N_tot += N;
      }

      double[][] x_kn = new double[n_states][N_max];
      double[][] u_kn = new double[n_states][N_tot];
      double[][][] u_kln = new double[n_states][n_states][N_max];
      double[] x_n = new double[N_tot];
      int[] s_n = new int[N_tot];

      // Sample harmonic oscillators
      int index = 0;
      for (int k = 0; k < n_states; k++) {
        double x0 = equilPositions[k];
        double sigma = Math.sqrt(1.0 / (beta * springConstants[k]));

        // Number of snaps
        for (int n = 0; n < N_k[k]; n++) {
          double x = x0 + random.nextGaussian() * sigma;
          x_kn[k][n] = x;
          x_n[index] = x;
          s_n[index] = k;
          // Potential energy evaluations
          for (int l = 0; l < n_states; l++) {
            double u = beta * 0.5 * springConstants[l] * Math.pow(x - equilPositions[l], 2.0);
            u_kln[k][l][n] = u;
            u_kn[l][index] = u;
          }
          index++;
        }
        // Set the rest of the array to NaN
        for (int n = N_k[k]; n < N_max; n++) {
          for (int l = 0; l < n_states; l++) {
            u_kln[k][l][n] = Double.NaN;
          }
        }
      }

      // Setting corrections
      if ("u_kn".equals(mode)) {
        return new Object[]{x_n, u_kn, N_k, s_n};
      } else if ("u_kln".equals(mode)) {
        return new Object[]{x_n, u_kln, N_k, s_n, u_kn};
      } else {
        throw new IllegalArgumentException("Unknown mode: " + mode);
      }
    }
  }
}

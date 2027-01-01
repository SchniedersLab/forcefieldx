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
package ffx.algorithms.commands;

import edu.rit.pj.Comm;
import ffx.algorithms.ParallelStateEnergy;
import ffx.algorithms.cli.AlgorithmsCommand;
import ffx.algorithms.cli.LambdaListOptions;
import ffx.crystal.CrystalPotential;
import ffx.numerics.Potential;
import ffx.numerics.estimator.BennettAcceptanceRatio;
import ffx.numerics.estimator.EstimateBootstrapper;
import ffx.numerics.estimator.MBARAnalysis;
import ffx.numerics.estimator.MBARFilter;
import ffx.numerics.estimator.MultistateBennettAcceptanceRatio;
import ffx.numerics.estimator.MultistateBennettAcceptanceRatio.SeedType;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.LambdaInterface;
import ffx.potential.cli.AlchemicalOptions;
import ffx.potential.cli.TopologyOptions;
import ffx.potential.parsers.SystemFilter;
import ffx.utilities.Constants;
import ffx.utilities.FFXBinding;
import org.apache.commons.io.FilenameUtils;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

import javax.annotation.Nullable;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.StringJoiner;
import java.util.stream.IntStream;

import static java.lang.String.format;

/**
 * Perform MBAR calculation or necessary energy evaluations. See PhEnergy for CpHMD energy evaluations.
 * <br>
 * Usage:
 * <br>
 * ffxc test.MBAR [options] &lt;path&gt;
 */
@Command(description = " Evaluates a free energy change with the Multistate Bennett Acceptance Ratio algorithm.",
    name = "MBAR")
public class MBAR extends AlgorithmsCommand {

  @Mixin
  private AlchemicalOptions alchemicalOptions;

  @Mixin
  private TopologyOptions topologyOptions;

  @Mixin
  private LambdaListOptions lambdaListOptions;

  @Option(names = {"--bar"}, paramLabel = "true",
      description = "Run BAR calculation as well using a subset of the MBAR data.")
  private boolean bar = true;

  @Option(names = {"--convergence"}, paramLabel = "false",
      description = "Run MBAR multiple times across different time periods of the data to examine the change in FE over time.")
  private boolean convergence = false;

  @Option(names = {"--numBootstrap", "--nb"}, paramLabel = "0",
      description = "Number of bootstrap samples to use.")
  private int numBootstrap = 0;

  @Option(names = {"--numLambda", "--nL", "--nw"}, paramLabel = "-1",
      description = "Number of evenly spaced lambda values for energy evaluations (or use --lambdas). Ensure numLambda is consistent with the trajectory lambdas, i.e. gaps between traj can be filled easily. nL >> nTraj is recommended.")
  private int numLambda = -1;

  @Option(names = {"--lambdaDerivative", "--lD"}, paramLabel = "false",
      description = "Calculate lambda derivatives for each snapshot.")
  private boolean lambdaDerivative = false;

  @Option(names = {"--continuousLambda", "--cL"}, paramLabel = "false",
      description = "Data comes from continuous lambda source and only contains mbar file.")
  private boolean continuousLambda = false;

  @Option(names = {"-t", "--temperature"}, paramLabel = "298.15",
      description = "Temperature (K) of the trajectory, which is written to the MBAR file with its energies. The analysis of MBAR files uses the temperatures from the files.")
  private double temperature = 298.15;

  @Option(names = {"--outputDir", "--oD"}, paramLabel = "",
      description = "Where to place MBAR files. Default is ../mbarFiles/energy_(window#).mbar. Will write out a file called energy_0.mbar.")
  private String outputDirectory = "";

  @Option(names = {"--seed"}, paramLabel = "BAR",
      description = "Seed MBAR calculation with this: ZEROS, ZWANZIG, BAR. Fallback to ZEROS if input is does not or is unlikely to converge.")
  private String seedWith = "BAR";

  @Option(names = {"--tol", "--tolerance"}, paramLabel = "1e-7",
      description = "Iteration change tolerance.")
  private double tol = 1e-7;

  @Option(names = {"--ss", "--startSnapshot"}, paramLabel = "-1",
      description = "Start at this snapshot when reading in MBAR files (indexed from 0), to leave out the equilibration.")
  private int startingSnapshot = -1;

  @Option(names = {"--es", "--endSnapshot"}, paramLabel = "-1",
      description = "End before this snapshot when reading in MBAR files (indexed from 0).")
  private int endingSnapshot = -1;

  @Option(names = {"--allFrames", "--aF"}, paramLabel = "false", defaultValue = "false",
      description = "Use all snapshots for the result, instead of only the independent ones. The uncertainties are then too small if successive snapshots are correlated.")
  private boolean allFrames = false;

  @Option(names = {"--molecules"}, paramLabel = "0", defaultValue = "0",
      description = "Also report the free energy difference in kJ/mol per molecule for this number of molecules.")
  private int molecules = 0;

  @Option(names = {"--csv"}, paramLabel = "<file>", defaultValue = "",
      description = "Write the free energy difference and the checks of its reliability to this CSV file.")
  private String csv = "";

  @Option(names = {"--verbose"}, paramLabel = "false",
      description = "Log weight matrices, iterations, and other details.")
  private boolean verbose = false;

  /**
   * The path to MBAR/BAR files.
   */
  @Parameters(arity = "1..*", paramLabel = "files",
      description = "Directory of MBAR/BAR files to analyze. To write these files, a PDB/XYZ (or two for dual topology) in the directory of one window with its archive(s), or in the parent directory of all windows (0, 1, 2, ...).")
  private List<String> fileList = null;

  public MultistateBennettAcceptanceRatio mbar = null;
  private int numTopologies;
  private MolecularAssembly[] molecularAssemblies;
  private SystemFilter[] openers;
  private CrystalPotential potential;

  /**
   * MBAR Constructor.
   */
  public MBAR() {
    super();
  }

  /**
   * MBAR Constructor.
   *
   * @param binding The Groovy Binding to use.
   */
  public MBAR(FFXBinding binding) {
    super(binding);
  }

  /**
   * MBAR constructor that sets the command line arguments.
   *
   * @param args Command line arguments.
   */
  public MBAR(String[] args) {
    super(args);
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public MBAR run() {
    if (!init()) {
      return this;
    }

    // Load user supplied fileNames into an array.
    if (fileList == null) {
      logger.severe("No path to MBAR/BAR or trajectory(s) file names specified.");
      return this;
    }
    int nFiles = fileList.size();
    String[] fileNames = new String[nFiles];
    File[] files = new File[nFiles];
    for (int i = 0; i < nFiles; i++) {
      fileNames[i] = fileList.get(i);
      files[i] = (new File(fileNames[i])).getAbsoluteFile();
      if (!files[i].exists()) {
        logger.severe("File does not exist: " + fileNames[i]);
        return this;
      }
    }
    boolean isArc = !files[0].isDirectory();

    // Write MBAR files if a structure file is given.
    if (isArc) {
      writeMBARFiles(files);
      return this;
    }

    // Run MBAR calculation if file write-out is not requested & files are correct
    File path = new File(fileList.get(0));
    if (!path.exists()) {
      logger.severe("Path to MBAR/BAR fileNames does not exist: " + path);
      return this;
    }
    if (!path.isDirectory() && !(path.isFile() && path.canRead())) {
      logger.severe("Path to MBAR/BAR fileNames is not accessible: " + path);
      return this;
    }
    MBARFilter filter = new MBARFilter(path, continuousLambda);
    if (startingSnapshot >= 0) {
      filter.setStartSnapshot(startingSnapshot);
      logger.info("Starting with snapshot index: " + startingSnapshot);
    }
    if (endingSnapshot >= 0) {
      filter.setEndSnapshot(endingSnapshot);
      logger.info("Ending with snapshot index: " + endingSnapshot);
    }
    seedWith = seedWith.toUpperCase();
    SeedType seed = SeedType.valueOf(seedWith);
    if (seed == null) {
      logger.severe("Invalid seed type: " + seedWith);
      return this;
    }
    MultistateBennettAcceptanceRatio.VERBOSE = verbose;

    // Report the temperatures from the MBAR files.
    double[] temperatures = filter.getTemperatures();
    double minTemperature = Arrays.stream(temperatures).min().orElse(temperature);
    double maxTemperature = Arrays.stream(temperatures).max().orElse(temperature);
    if (minTemperature == maxTemperature) {
      logger.info(format(" Temperature from the MBAR files: %8.3f K", minTemperature));
    } else {
      // Absolute energies are divided by RT, so mixing 298 K and 298.15 K can add an error of several kcal/mol.
      logger.warning(format(" The MBAR files have different temperatures: %s K", Arrays.toString(temperatures)));
      logger.warning(" This is only correct if the windows were sampled at these temperatures.");
    }

    logger.info(format(" Lambda values: %s", Arrays.toString(filter.getLambdas())));

    // Use the independent snapshots, unless the windows are not separate (continuous lambda).
    MBARAnalysis analysis = filter.getAnalysis(seed, tol);
    // All snapshots are needed for observables and bias data.
    MultistateBennettAcceptanceRatio all = filter.getMBAR(seed, tol);
    mbar = analysis == null || allFrames ? all : analysis.estimateFromIndependent();

    // Print out results
    logger.info(format("\n MBAR Results (%s):", mbar == all ? "all snapshots" : "independent snapshots"));
    double[] dGs = mbar.getFreeEnergyDifferences();
    double[] uncertainties = mbar.getFEDifferenceUncertainties();
    logger.info(format(" Total dG = %10.4f +/- %10.4f kcal/mol\n",
        mbar.getTotalFreeEnergyDifference(), mbar.getTotalFEDifferenceUncertainty()));
    for (int i = 0; i < dGs.length; i++) {
      logger.info(format("   dG %3d = %10.4f +/- %10.4f kcal/mol", i, dGs[i], uncertainties[i]));
    }
    if (analysis != null) {
      reportAnalysis(analysis, filter.getLambdas(), all);
    } else if (!csv.isEmpty()) {
      logger.warning(" A CSV file is not written for data from continuous lambda.");
    }

    logger.info("\n MBAR Enthalpy & Entropy Results:");
    double[] enthalpies = mbar.getEnthalpyDifferences();
    double[] entropies = mbar.getBinEntropies();
    double totalEnthalpy = sum(enthalpies);
    double totalEntropy = sum(entropies);
    logger.info(format(" Total dG = %10.4f (dH) - %10.4f (TdS) kcal/mol\n", totalEnthalpy, totalEntropy));
    for (int i = 0; i < enthalpies.length; i++) {
      logger.info(format("   dG %3d = %10.4f (dH) - %10.4f (TdS) kcal/mol", i, enthalpies[i], entropies[i]));
    }

    logger.info("\n MBAR uncertainty between all i & j: ");
    double[][] uncertaintyMatrix = mbar.getUncertaintyMatrix();
    for (int i = 0; i < uncertaintyMatrix.length; i++) {
      StringBuilder sb = new StringBuilder();
      sb.append("    [");
      for (int j = 0; j < uncertaintyMatrix[i].length; j++) {
        sb.append(format(" %6.5f ", uncertaintyMatrix[i][j]));
      }
      sb.append("]");
      logger.info(sb.toString());
    }

    // Read in and compute expectations for observable data
    boolean observableData = filter.readObservableData(true, false, true);
    if (observableData) {
      logger.info("\n Observable data read in.");
    }
    boolean biasData = filter.readObservableData(true, true, false);
    if (biasData) {
      logger.info(" Bias data read in.");
    }
    if (observableData) {
      logger.info("\n MBAR Observable Data: ");
      double[] observableValues = all.getObservationEnsembleAverages();
      for (int i = 0; i < observableValues.length; i++) {
        logger.info(format("     %3d = %10.4f ", i, observableValues[i]));
      }
      logger.info(" Integral:    " + all.getTIIntegral());
    }
    logger.info("\n");
    // BAR to compare (negligible difference if properly converged and doesn't take long at all)
    if (bar) {
      try {
        logger.info("\n BAR Results:");
        BennettAcceptanceRatio bar = mbar.getBAR();
        logger.info(format(" Total dG = %10.4f +/- %10.4f kcal/mol\n", bar.getTotalFreeEnergyDifference(),
            bar.getTotalFEDifferenceUncertainty()));
        dGs = bar.getFreeEnergyDifferences();
        uncertainties = bar.getFEDifferenceUncertainties();
        for (int i = 0; i < dGs.length; i++) {
          logger.info(format("   dG %3d = %10.4f +/- %10.4f kcal/mol", i, dGs[i], uncertainties[i]));
        }
        enthalpies = bar.getEnthalpyDifferences();
        totalEnthalpy = sum(enthalpies);
        logger.info(format("\n Total dH = %10.4f kcal/mol\n", totalEnthalpy));
        for (int i = 0; i < enthalpies.length; i++) {
          logger.info(format("   dH %3d = %10.4f kcal/mol", i, enthalpies[i]));
        }
      } catch (Exception ignored) {
        logger.warning(" BAR calculation failed to converge.");
      }
    }
    logger.info("\n");
    // Bootstrapping MBAR & BAR
    if (numBootstrap != 0) {
      EstimateBootstrapper bootstrapper = new EstimateBootstrapper(mbar);
      bootstrapper.bootstrap(numBootstrap);
      logger.info("\n MBAR Bootstrap Results from " + numBootstrap + " Samples:");
      logger.info(format(" Total dG = %10.4f +/- %10.4f kcal/mol", bootstrapper.getTotalFreeEnergyDifference(),
          bootstrapper.getTotalFEDifferenceUncertainty()));
      dGs = bootstrapper.getFreeEnergyDifferences();
      uncertainties = bootstrapper.getFEDifferenceStdDevs();
      for (int i = 0; i < dGs.length; i++) {
        logger.info(format("    dG %3d = %10.4f +/- %10.4f kcal/mol", i, dGs[i], uncertainties[i]));
      }
      logger.info("\n");
      if (bar) {
        try {
          logger.info("\n BAR Bootstrap Results:");
          bootstrapper = new EstimateBootstrapper(mbar.getBAR());
          bootstrapper.bootstrap(numBootstrap);
          logger.info(format(" Total dG = %10.4f +/- %10.4f kcal/mol", bootstrapper.getTotalFreeEnergyDifference(),
              bootstrapper.getTotalFEDifferenceUncertainty()));
          dGs = bootstrapper.getFreeEnergyDifferences();
          uncertainties = bootstrapper.getFEDifferenceStdDevs();
          for (int i = 0; i < dGs.length; i++) {
            logger.info(format("    dG %3d = %10.4f +/- %10.4f kcal/mol", i, dGs[i], uncertainties[i]));
          }
        } catch (Exception ignored) {
          logger.warning(" BAR calculation failed to converge.");
        }
      }
    }
    // Compare MBAR calculation across different tenths of the data
    if (convergence) {
      MultistateBennettAcceptanceRatio.FORCE_ZEROS_SEED = true;
      MultistateBennettAcceptanceRatio[] mbarPeriodComparison =
          filter.getPeriodComparisonMBAR(seed, 1e-7);
      double[][] dGPeriod = new double[mbarPeriodComparison.length][];
      for (int i = 0; i < mbarPeriodComparison.length; i++) {
        dGPeriod[i] = mbarPeriodComparison[i].getFreeEnergyDifferences();
      }
      logger.info("\n MBAR Period Comparison Results:");
      logger.info(format("     %10d%%%10d%%%10d%%%10d%%%10d%%%10d%%%10d%%%10d%%%10d%%%10d%% ",
          10, 20, 30, 40, 50, 60, 70, 80, 90, 100));
      double[] totals = new double[dGPeriod[0].length];
      for (int i = 0; i < dGPeriod[0].length; i++) {
        StringBuilder sb = new StringBuilder();
        sb.append(" dG_").append(i).append(": ");
        for (int j = 0; j < dGPeriod.length; j++) {
          sb.append(format("%10.4f ", dGPeriod[j][i]));
          totals[j] += dGPeriod[j][i];
        }
        logger.info(sb.toString());
      }
      StringBuilder totalsSB = new StringBuilder();
      for (int i = 0; i < totals.length; i++) {
        totalsSB.append(format("%10.4f ", totals[i]));
      }
      logger.info("");
      logger.info("  Tot: " + totalsSB.toString());
    }
    return this;
  }

  private static double sum(double[] values) {
    double sum = 0;
    for (double value : values) {
      sum += value;
    }
    return sum;
  }

  /**
   * Report if the free energy difference can be trusted.
   *
   * @param analysis The analysis of the windows.
   * @param lambdas  The lambda value of each window.
   * @param all      The estimate from all snapshots.
   */
  private void reportAnalysis(MBARAnalysis analysis, double[] lambdas, MultistateBennettAcceptanceRatio all) {
    int[] snapshots = analysis.getSnapshots();
    int[] independent = analysis.getIndependentSnapshots();
    double[] inefficiency = analysis.getStatisticalInefficiency();
    double[][] overlap = mbar.getOverlap();
    logger.info("\n Window   Lambda  Snapshots  Independent  Inefficiency  Overlap with Next");
    for (int i = 0; i < lambdas.length; i++) {
      String next = i < lambdas.length - 1 ? format("%17.3f", overlap[i][i + 1]) : "";
      logger.info(format(" %6d %8.4f %10d %12d %13.1f  %s", i, lambdas[i], snapshots[i], independent[i],
          inefficiency[i], next));
    }

    MultistateBennettAcceptanceRatio first = analysis.estimateFromHalf(false);
    MultistateBennettAcceptanceRatio second = analysis.estimateFromHalf(true);
    MultistateBennettAcceptanceRatio everyOther = analysis.estimateFromEveryOtherState();
    String unit = molecules > 0 ? "kJ/mol per molecule" : "";
    logger.info(format("\n Total Free Energy Difference (kcal/mol)           %s", unit));
    logger.info(" Independent Snapshots  " + summary(allFrames ? analysis.estimateFromIndependent() : mbar));
    logger.info(" All Snapshots          " + summary(all));
    logger.info(" First Half             " + summary(first));
    logger.info(" Second Half            " + summary(second));
    logger.info(" Every Other Window     " + summary(everyOther));

    List<String> notes = new ArrayList<>();
    double smallest = MBARAnalysis.smallestOverlap(mbar);
    logger.info(format("\n Smallest overlap between neighboring windows: %5.3f", smallest));
    if (smallest < MBARAnalysis.MINIMUM_OVERLAP) {
      notes.add("low overlap");
      logger.warning(format(" The overlap is less than %4.2f, so more windows are needed.", MBARAnalysis.MINIMUM_OVERLAP));
    }
    if (first != null && second != null && MBARAnalysis.disagree(first, second)) {
      notes.add("halves disagree");
      logger.warning(" The halves of the simulations differ by more than 3 standard errors, so they are not converged.");
    }
    if (!csv.isEmpty()) {
      writeCSV(snapshots, all, first, second, everyOther, smallest, String.join("; ", notes));
    }
  }

  /**
   * Describe the total free energy difference of an estimate.
   */
  private String summary(@Nullable MultistateBennettAcceptanceRatio estimate) {
    if (estimate == null) {
      return "         -";
    }
    double dG = estimate.getTotalFreeEnergyDifference();
    double error = estimate.getTotalFEDifferenceUncertainty();
    String text = format("%10.4f +/- %7.4f", dG, error);
    if (molecules > 0) {
      double scale = Constants.KCAL_TO_KJ / molecules;
      text += format("          %10.3f +/- %6.3f", dG * scale, error * scale);
    }
    return text;
  }

  /**
   * Write one row with the free energy differences and the checks of their reliability.
   */
  private void writeCSV(int[] snapshots, MultistateBennettAcceptanceRatio all,
                        @Nullable MultistateBennettAcceptanceRatio first,
                        @Nullable MultistateBennettAcceptanceRatio second,
                        @Nullable MultistateBennettAcceptanceRatio everyOther, double overlap, String notes) {
    String unit = molecules > 0 ? "kJ/mol per molecule" : "kcal/mol";
    double scale = molecules > 0 ? Constants.KCAL_TO_KJ / molecules : 1.0;
    StringJoiner names = new StringJoiner(",");
    StringJoiner values = new StringJoiner(",");
    names.add("Windows").add("Fewest snapshots").add("dG (" + unit + ")").add("Error (" + unit + ")");
    values.add(Integer.toString(snapshots.length)).add(Integer.toString(Arrays.stream(snapshots).min().orElse(0)))
        .add(Double.toString(scale * mbar.getTotalFreeEnergyDifference()))
        .add(Double.toString(scale * mbar.getTotalFEDifferenceUncertainty()));
    String[] labels = {"All snapshots", "First half", "Second half", "Every other window"};
    MultistateBennettAcceptanceRatio[] estimates = {all, first, second, everyOther};
    for (int i = 0; i < labels.length; i++) {
      names.add(labels[i] + " (" + unit + ")");
      values.add(estimates[i] == null ? "" : Double.toString(scale * estimates[i].getTotalFreeEnergyDifference()));
    }
    names.add("Smallest overlap").add("Notes");
    values.add(Double.toString(overlap)).add(notes);
    try {
      Files.write(Path.of(csv), List.of(names.toString(), values.toString()));
    } catch (IOException e) {
      throw new IllegalArgumentException(format(" The CSV file could not be written: %s", csv), e);
    }
    logger.info(format(" Wrote %s", csv));
  }

  /**
   * Evaluate the energies of one window, or those of all windows if the structure is in their parent directory.
   *
   * @param files The structure file of each topology.
   */
  private void writeMBARFiles(File[] files) {
    double[] lambdas;
    if (lambdaListOptions.isSpecified()) {
      lambdas = lambdaListOptions.getLambdas();
      if (numLambda != -1 && numLambda != lambdas.length) {
        throw new IllegalArgumentException(
            format(" There are %d states, but %d lambda values.", numLambda, lambdas.length));
      }
    } else if (numLambda > 1) {
      lambdas = new double[numLambda];
      for (int i = 0; i < numLambda; i++) {
        lambdas[i] = (double) i / (numLambda - 1);
      }
    } else {
      throw new IllegalArgumentException(
          " The lambda values (--lambdas) or their number (--nL) must be specified for energy evaluations.");
    }

    // The archives are next to the structure for one window, and in subdirectories for all windows.
    File parent = files[0].getParentFile();
    String archive = FilenameUtils.getBaseName(files[0].getName()) + ".arc";
    boolean allWindows = !new File(parent, archive).exists() && new File(new File(parent, "0"), archive).exists();
    File outputDir;
    int[] windows;
    if (allWindows) {
      // Each process evaluates some of the windows.
      Comm world = Comm.world();
      windows = IntStream.range(0, lambdas.length).filter(i -> i % world.size() == world.rank()).toArray();
      outputDir = new File(parent, "mbarFiles");
    } else if (outputDirectory.isEmpty()) {
      try {
        windows = new int[] {Integer.parseInt(parent.getName())}; // The name of the directory is the window.
      } catch (NumberFormatException e) {
        throw new IllegalArgumentException(format(" No archives were found in %s or its subdirectories 0, 1, 2, ...",
            parent));
      }
      outputDir = new File(parent.getParentFile(), "mbarFiles");
    } else {
      windows = new int[] {0};
      outputDir = null;
    }
    if (!outputDirectory.isEmpty()) {
      outputDir = new File(outputDirectory);
    }

    // Check for all archives before evaluating energies.
    String[][] archives = new String[lambdas.length][files.length];
    int nWindows = allWindows ? lambdas.length : 1;
    for (int i = 0; i < nWindows; i++) {
      for (int j = 0; j < files.length; j++) {
        File directory = files[j].getParentFile();
        File file = new File(allWindows ? new File(directory, Integer.toString(i)) : directory,
            FilenameUtils.getBaseName(files[j].getName()) + ".arc");
        if (!file.isFile()) {
          throw new IllegalArgumentException(format(" The archive could not be found: %s", file));
        }
        archives[i][j] = file.getPath();
      }
    }
    // Another process may create the directory at the same time.
    if (!outputDir.mkdirs() && !outputDir.isDirectory()) {
      throw new IllegalArgumentException(format(" The directory could not be created: %s", outputDir));
    }

    logger.info(format(" Temperature written to the MBAR file: %8.3f K", temperature));
    openTopologies(files);
    for (int window : windows) {
      double[][][] energiesAndDerivatives = getEnergyForLambdas(archives[allWindows ? window : 0], lambdas);
      // The file with the energies is written last, because it shows that the window is complete.
      if (lambdaDerivative) {
        MultistateBennettAcceptanceRatio.writeFile(energiesAndDerivatives[1],
            new File(outputDir, "derivatives_" + window + ".mbar"), temperature, lambdas);
      }
      MultistateBennettAcceptanceRatio.writeFile(energiesAndDerivatives[0],
          new File(outputDir, "energy_" + window + ".mbar"), temperature, lambdas);
    }
    if (allWindows) {
      try {
        // Wait for all processes to finish.
        Comm.world().barrier();
      } catch (IOException e) {
        throw new IllegalStateException(" Exception waiting for the other processes.", e);
      }
    }
  }

  /**
   * Open the structure of each topology.
   *
   * @param files The structure file of each topology.
   */
  private void openTopologies(File[] files) {
    // Determine the number of topologies to be read and allocate the array.
    numTopologies = files.length;
    int threadsPerTopology = topologyOptions.getThreadsPerTopology(numTopologies);
    molecularAssemblies = new MolecularAssembly[numTopologies];
    openers = new SystemFilter[numTopologies];

    // Turn on computation of lambda dependent properties.
    alchemicalOptions.setAlchemicalProperties();
    topologyOptions.setAlchemicalProperties(numTopologies);

    if (numTopologies == 2) {
      logger.info(" Initializing two topologies for each window.");
    } else {
      logger.info(" Initializing a single topology for each window.");
    }

    // Read in files and meta-details
    for (int i = 0; i < numTopologies; i++) {
      molecularAssemblies[i] = alchemicalOptions.openFile(algorithmFunctions, topologyOptions,
          threadsPerTopology, files[i].getPath(), i);
      openers[i] = algorithmFunctions.getFilter();
    }

    StringBuilder sb = new StringBuilder(format(
        "\n Performing FEP evaluations for: %s\n ", Arrays.toString(files)));
    potential = (CrystalPotential) topologyOptions.assemblePotential(molecularAssemblies, sb);
  }

  /**
   * Evaluate each snapshot of a window at every lambda value.
   *
   * @param archives     The archive of each topology.
   * @param lambdaValues The lambda values.
   * @return The energies and their lambda derivatives [lambda][snapshot].
   */
  private double[][][] getEnergyForLambdas(String[] archives, double[] lambdaValues) {
    for (int j = 0; j < numTopologies; j++) {
      // Only use the first arc file (even if restarts happened)
      File archiveFile = new File(archives[j]);
      openers[j].setFile(archiveFile);
      molecularAssemblies[j].setFile(archiveFile);
    }

    int nSnapshots = ParallelStateEnergy.countSnapshots(openers, archives);
    int nLambda = lambdaValues.length;
    double[] x = new double[potential.getNumberOfVariables()];
    double[] g = new double[x.length];
    double[][] energy = new double[nLambda][nSnapshots];
    double[][] lambdaDerivatives = new double[nLambda][nSnapshots];
    LambdaInterface linter1 = (LambdaInterface) potential;
    logger.info(format("\n\n Performing energy evaluations for %d snapshots of %s.", nSnapshots, archives[0]));
    logger.info(format(" Using %d lambda values.", nLambda));
    logger.info(format(" Using %d topologies.", numTopologies));
    logger.info(" Lambda values: " + Arrays.toString(lambdaValues));
    logger.info("");
    for (int i = 0; i < nSnapshots; i++) {
      // Read coords
      boolean resetPosition = (i == 0);
      for (int n = 0; n < openers.length; n++) {
        if (!openers[n].readNext(resetPosition, false)) {
          throw new IllegalArgumentException(format(" Snapshot %d could not be read from: %s", i + 1, archives[n]));
        }
        // The unit cell can differ between snapshots, so update each energy term that depends on it.
        molecularAssemblies[n].setCrystal(molecularAssemblies[n].getCrystal());
      }
      x = potential.getCoordinates(x);

      // Compute energies for each lambda
      StringBuilder sb2 = new StringBuilder().append("Snapshot ").append(i).append(" Energy Evaluations: ");
      StringBuilder sb3 = new StringBuilder().append("Snapshot ").append(i).append(" Lambda Derivatives: ");
      for (int k = 0; k < nLambda; k++) {
        linter1.setLambda(lambdaValues[k]);
        if (lambdaDerivative) {
          energy[k][i] = potential.energyAndGradient(x, g);
          lambdaDerivatives[k][i] = linter1.getdEdL();
          sb3.append(" ").append(lambdaDerivatives[k][i]);
        } else {
          energy[k][i] = potential.energy(x, false);
        }
        sb2.append(" ").append(energy[k][i]);
      }
      logger.info(sb2.append("\n").toString());
      if (lambdaDerivative) {
        logger.info(sb3.append("\n").toString());
      }
    }

    return new double[][][]{energy, lambdaDerivatives};
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public List<Potential> getPotentials() {
    return potential == null ? Collections.emptyList() : List.of(potential);
  }
}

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

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.logging.Logger;
import javax.annotation.Nullable;

import static ffx.numerics.estimator.MultistateBennettAcceptanceRatio.LAMBDAS;
import static org.apache.commons.lang3.math.NumberUtils.max;
import static org.apache.commons.lang3.math.NumberUtils.min;

/**
 * The MBARFilter class parses mbar (*.mbar or *.bar) files. Expected file format is a header
 * line including the number of snapshots contained, a name, and a temperature. Following the header
 * is a list of energies for each snapshot at each lambda value being considered with an index to start
 * the line. Then the energies go from least (0) to greatest (1) lambda value.
 * <p>
 * Files less than numLambda states are handled. Users should simply generate MBAR files with desired number of lambda
 * windows, this filter should handle the rest and warn about potential issues.
 *
 * @author Matthew J. Speranza
 * @since 1.0
 */
public class MBARFilter {
  private static final Logger logger = Logger.getLogger(MBARFilter.class.getName());
  private File[] barFiles;
  private final File fileLocation;
  private double[][][] eAll;
  private double[][] eAllFlat;
  private double[] temperatures;
  private int[] snaps;
  private final int[] numLambdas;
  /**
   * The lambda values from the files, or null if they do not have them.
   */
  private double[] lambdas;
  private int windowsRead;
  private int windows;
  private MultistateBennettAcceptanceRatio mbar;
  private int startIndex = -1;
  private int endIndex = -1;
  private int numLambda;
  private boolean oneFile = false;

  /**
   * Constructor for MBARFilter.
   *
   * @param fileLocation     the directory containing the mbar files
   * @param continuousLambda whether a single file is being used.
   */
  public MBARFilter(File fileLocation, boolean continuousLambda) {
    this.fileLocation = fileLocation;
    barFiles = fileLocation.listFiles((dir, name) -> name.matches("energy_\\d+.mbar") || name.matches("energy_\\d+.bar"));
    assert barFiles != null;
    if (barFiles.length == 0) {
      logger.severe(" No files matching 'energy_\\d+.mbar' or 'energy_\\d+.bar' found in " +
          fileLocation.getAbsolutePath());
    }
    // Sort files by state number
    Arrays.sort(barFiles, (f1, f2) -> {
      int state1 = Integer.parseInt(f1.getName().split("\\.")[0].split("_")[1]);
      int state2 = Integer.parseInt(f2.getName().split("\\.")[0].split("_")[1]);
      return Integer.compare(state1, state2);
    });
    windows = barFiles.length;
    temperatures = new double[windows];
    snaps = new int[windows];
    numLambdas = new int[windows];
    if (continuousLambda) {
      this.parseFile();
      oneFile = true;
    } else {
      this.parseFiles();
    }
  }

  /**
   * Create an MBAR instance with the given seed type.
   *
   * @param seedType the seed type to use.
   * @return an MBAR instance.
   */
  public MultistateBennettAcceptanceRatio getMBAR(SeedType seedType) {
    return getMBAR(seedType, 1e-7);
  }

  /**
   * Create an MBAR instance with the given seed type and tolerance.
   *
   * @param seedType  the seed type to use.
   * @param tolerance the tolerance to use.
   * @return an MBAR instance.
   */
  public MultistateBennettAcceptanceRatio getMBAR(SeedType seedType, double tolerance) {
    double[] lambda = getLambdas();
    if (eAll != null) {
      this.mbar = new MultistateBennettAcceptanceRatio(lambda, eAll, temperatures, tolerance, seedType);
    } else {
      this.mbar = new MultistateBennettAcceptanceRatio(lambda, snaps, eAllFlat, temperatures, tolerance, seedType);
    }
    return this.mbar;
  }

  /**
   * Get the temperature of each window.
   *
   * @return a copy of the temperatures read from the files (in Kelvin).
   */
  public double[] getTemperatures() {
    return temperatures.clone();
  }

  /**
   * Get the lambda value of each window.
   *
   * @return The lambda values from the files, or evenly spaced values if the files do not have them.
   */
  public double[] getLambdas() {
    if (lambdas != null && lambdas.length == windows) {
      return lambdas.clone();
    }
    double[] lambda = new double[windows];
    for (int i = 0; i < windows; i++) {
      lambda[i] = i / (windows - 1.0);
    }
    return lambda;
  }

  /**
   * Analyze the energies of the windows, including their correlation and overlap.
   *
   * @param seedType  the seed type to use.
   * @param tolerance the tolerance to use.
   * @return The analysis, or null if the windows are not separate (continuous lambda).
   */
  @Nullable
  public MBARAnalysis getAnalysis(SeedType seedType, double tolerance) {
    return eAll == null ? null : new MBARAnalysis(getLambdas(), eAll, temperatures, tolerance, seedType);
  }

  /**
   * 10% of the total samples at different time points.
   *
   * @param seedType  the seed type to use.
   * @param tolerance the tolerance to use.
   * @return an array of MBAR objects
   */
  public MultistateBennettAcceptanceRatio[] getPeriodComparisonMBAR(SeedType seedType, double tolerance) {
    double[] lambda = getLambdas();
    MultistateBennettAcceptanceRatio[] mbar = new MultistateBennettAcceptanceRatio[10];
    for (int i = 0; i < 10; i++) {
      double[][][] e = new double[windows][][];
      int maxSamples = eAll[0][0].length;
      int timePeriod = maxSamples / 10;
      for (int j = 0; j < windows; j++) {
        e[j] = new double[windows][];
        for (int k = 0; k < windows; k++) {
          e[j][k] = new double[timePeriod];
          if (timePeriod * (i + 1) > maxSamples) {
            System.arraycopy(eAll[j][k], timePeriod * i, e[j][k], 0, maxSamples - timePeriod * i);
          } else {
            System.arraycopy(eAll[j][k], timePeriod * i, e[j][k], 0, timePeriod);
          }
        }
      }
      logger.info(" Period: " + (timePeriod * i) + " - " + (timePeriod * (i + 1)) + " samples calculation.");
      mbar[i] = new MultistateBennettAcceptanceRatio(lambda, e, temperatures, tolerance, seedType);
    }
    return mbar;
  }

  /**
   * Parse all files in the directory.
   */
  private void parseFiles() {
    eAll = new double[windows][][];
    for (int i = 0; i < windows; i++) {
      eAll[i] = readFile(barFiles[i].getName(), i);
    }
    if (windowsRead != windows) {
      logger.severe("Failed to read all files in " + fileLocation.getAbsolutePath());
    }
    // Windows without samples do not have a temperature, so use that of the first window with samples.
    double temperature = Arrays.stream(temperatures).filter(t -> !Double.isNaN(t)).findFirst().orElse(298.15);
    Arrays.setAll(temperatures, i -> Double.isNaN(temperatures[i]) ? temperature : temperatures[i]);
    int minSnaps = min(snaps);
    int maxSnaps = max(snaps);

    // Basically just make sure eAll isn't jagged
    boolean warn = minSnaps != maxSnaps;
    if (warn) {
      logger.warning("NOT ALL FILES CONTAINED THE SAME NUMBER OF SNAPSHOTS. ");
      logger.warning("SAMPLES PER WINDOW: " + Arrays.toString(snaps));
      double[][][] temp = new double[eAll.length][eAll[0].length][maxSnaps];
      for (int j = 0; j < windows; j++) {
        for (int k = 0; k < windows; k++) {
          System.arraycopy(eAll[j][k], 0, temp[j][k], 0, snaps[j]);
          for (int l = snaps[j]; l < maxSnaps; l++) { // Fill in the rest with NaNs
            temp[j][k][l] = Double.NaN;
          }
        }
      }
      eAll = temp;
    }
    // Fail if not all files have the same number of energy evaluations across lambda
    int maxLambdas = max(numLambdas);
    for (int i = 0; i < windows; i++) {
      if (numLambdas[i] != maxLambdas) {
        logger.severe(" Number of lambda evaluations in file " + barFiles[i].getName() +
            " does not match the number of lambda evaluations in the other files. This is unrecoverable.");
      }
    }
    // Handle files with more lambda windows than actual trajectories
    warn = maxLambdas != windows;
    if (warn) {
      String symbol = maxLambdas > windows ? "MORE" : "LESS";
      logger.warning("FILES CONTAIN " + symbol + " LAMBDA EVALUATIONS THAN ACTUAL TRAJECTORIES.");
      if (windows == 1) {
        logger.warning(" USE --continuousLambda FLAG IF USING A SINGLE FILE.");
      }
      symbol = maxLambdas > windows ? "Add" : "Remove";
      logger.severe(symbol + " completely empty files (zero lines) to fill in the gaps.");
    }
  }

  /**
   * Parse a single file.
   */
  private void parseFile() {
    eAllFlat = readFile(barFiles[0].getName(), 0);
    // Reset variables
    snaps = new int[numLambda];
    for (int i = 0; i < numLambda; i++) {
      snaps[i] = eAllFlat[i].length;
    }
    windows = numLambda;
    double temp = temperatures[0];
    temperatures = new double[windows];
    for (int i = 0; i < windows; i++) {
      temperatures[i] = temp;
    }
  }

  /**
   * Write the energies to files.
   *
   * @param mbarFileLoc  the directory to write the files to.
   * @param energies     the energies to write.
   * @param temperatures the temperatures to write.
   */
  public void writeFiles(File mbarFileLoc, double[][][] energies, double[] temperatures) {
    if (temperatures.length != windows) {
      double temp = temperatures[0];
      temperatures = new double[windows];
      for (int i = 0; i < windows; i++) {
        temperatures[i] = temp;
      }
    }
    for (int i = 0; i < windows; i++) {
      File file = new File(mbarFileLoc, "energy_" + i + ".mbar");
      writeFile(energies[i], file, temperatures[i]);
    }
  }

  /**
   * Parses the file matching the name given in the directory of 'fileLocation'.
   *
   * @param fileName the name of the file to be parsed matching 'energy_\d+.mbar' or 'energy_\d+.bar'.
   * @return a double[][] of the energies for each snapshot at each lambda value
   */
  private double[][] readFile(String fileName, int state) {
    File tempBarFile = new File(fileLocation, fileName);
    ArrayList<ArrayList<Double>> tempFileEnergies = new ArrayList<>();
    for (int i = 0; i < windows; i++) {
      tempFileEnergies.add(new ArrayList<>());
    }
    double[][] fileEnergies;
    try (FileReader fr1 = new FileReader(tempBarFile);
         BufferedReader br1 = new BufferedReader(fr1);) {
      // Read header
      String line = br1.readLine();
      if (line == null) { // Empty file
        for (int i = 0; i < windows; i++) {
          tempFileEnergies.get(i).add(Double.NaN);
        }
        snaps[state] = 0;
        temperatures[state] = Double.NaN; // Set to the temperature of the other windows by parseFiles.
        MultistateBennettAcceptanceRatio.FORCE_ZEROS_SEED = true;
        if (state != 0) {
          numLambdas[state] = numLambdas[state - 1];
        }
        windowsRead++;
        fileEnergies = new double[windows][];
        for (int i = 0; i < windows; i++) {
          fileEnergies[i] = new double[tempFileEnergies.get(i).size()];
          for (int j = 0; j < tempFileEnergies.get(i).size(); j++) {
            fileEnergies[i][j] = tempFileEnergies.get(i).get(j);
          }
        }
        return fileEnergies;
      }
      String[] tokens = line.trim().split("\\t *| +");
      temperatures[state] = Double.parseDouble(tokens[1]);
      if (tokens.length > 2 && tokens[2].equals(LAMBDAS)) {
        double[] values = Arrays.stream(tokens, 3, tokens.length).mapToDouble(Double::parseDouble).toArray();
        if (lambdas != null && !Arrays.equals(lambdas, values)) {
          throw new IllegalArgumentException(
              " The lambda values differ from those of the other files: " + tempBarFile.getAbsolutePath());
        }
        lambdas = values;
      }
      // Read energies (however many there are)
      int count = 0;
      numLambda = 0;
      line = br1.readLine();
      while (line != null) {
        tokens = line.trim().split("\\t *| +");
        numLambda = tokens.length - 1;
        for (int i = 1; i < tokens.length; i++) {
          if (tempFileEnergies.size() < i) {
            tempFileEnergies.add(new ArrayList<>());
          }
          tempFileEnergies.get(i - 1).add(Double.parseDouble(tokens[i]));
        }
        count++;
        line = br1.readLine();
      }
      numLambdas[state] = numLambda;
      if (lambdas != null && count > 0 && lambdas.length != numLambda) {
        throw new IllegalArgumentException(" The number of lambda values does not match the number of energies: "
            + tempBarFile.getAbsolutePath());
      }
      if (state != 0 && numLambdas[0] == 0) { // If the zeroth window is missing this wasn't set yet
        numLambdas[0] = numLambda;
      }
      snaps[state] = count;
    } catch (IOException e) {
      logger.info("Failed to read MBAR file: " + tempBarFile.getAbsolutePath());
      throw new RuntimeException(e);
    }
    // Convert to double[][]
    fileEnergies = new double[tempFileEnergies.size()][];
    for (int i = 0; i < tempFileEnergies.size(); i++) {
      fileEnergies[i] = new double[tempFileEnergies.get(i).size()];
      for (int j = 0; j < tempFileEnergies.get(i).size(); j++) {
        fileEnergies[i][j] = tempFileEnergies.get(i).get(j);
      }
    }
    windowsRead++;
    return fileEnergies;
  }

  /**
   * Write the energies to a file.
   *
   * @param energies    the energies to write
   * @param file        the file to write to
   * @param temperature the temperature to write
   */
  public void writeFile(double[][] energies, File file, double temperature) {
    MultistateBennettAcceptanceRatio.writeFile(energies, file, temperature);
  }

  /**
   * Set the start snapshot.
   *
   * @param startIndex the start index.
   */
  public void setStartSnapshot(int startIndex) {
    this.startIndex = startIndex;
    if (oneFile) {
      for (int i = 0; i < eAllFlat.length; i++) {
        try {
          eAllFlat[i] = Arrays.copyOfRange(eAllFlat[i], startIndex, eAllFlat[i].length);
        } catch (ArrayIndexOutOfBoundsException e) {
          logger.severe("Start index " + startIndex + " is out of bounds for file " + barFiles[i].getName());
        }
      }
    } else {
      for (int i = 0; i < eAll.length; i++) {
        for (int j = 0; j < eAll[0].length; j++) {
          try {
            eAll[i][j] = Arrays.copyOfRange(eAll[i][j], startIndex, eAll[i][j].length);
          } catch (ArrayIndexOutOfBoundsException e) {
            logger.severe("Start index " + startIndex + " is out of bounds for file " + barFiles[i].getName());
          }
        }
      }
    }
  }

  /**
   * Set the end snapshot. If a start snapshot is used, it must be set first.
   *
   * @param endIndex the end index (exclusive), which counts from the first snapshot of the files.
   */
  public void setEndSnapshot(int endIndex) {
    this.endIndex = endIndex;
    if (oneFile) {
      for (int i = 0; i < eAllFlat.length; i++) {
        try {
          eAllFlat[i] = Arrays.copyOf(eAllFlat[i], min(endIndex - max(startIndex, 0), eAllFlat[i].length));
        } catch (NegativeArraySizeException e) {
          logger.severe("End index " + endIndex + " is out of bounds for file " + barFiles[i].getName());
        }
      }
    } else {
      for (int i = 0; i < eAll.length; i++) {
        for (int j = 0; j < eAll[0].length; j++) {
          try {
            eAll[i][j] = Arrays.copyOf(eAll[i][j], min(endIndex - max(startIndex, 0), eAll[i][j].length));
          } catch (NegativeArraySizeException e) {
            logger.severe("End index " + endIndex + " is out of bounds for file " + barFiles[i].getName());
          }
        }
      }
    }
  }

  /**
   * Read in observable data, try to leave as many fields in-tact as possible.
   *
   * @param multiDataObservable whether the observable data is multi-data.
   * @param isBiasData          whether the data is bias data.
   * @param isDerivativeData    whether the data is derivative data.
   * @return whether the data was read successfully.
   */
  public boolean readObservableData(boolean multiDataObservable, boolean isBiasData, boolean isDerivativeData) {
    if (isDerivativeData && !isBiasData) {
      barFiles = fileLocation.listFiles((dir, name) -> name.matches("derivative_\\d+.mbar") ||
          name.matches("derivative_\\d+.bar") ||
          name.matches("derivatives_\\d+.mbar") ||
          name.matches("derivatives_\\d+.bar") ||
          name.matches("observable_\\d+.mbar") ||
          name.matches("observable_\\d+.bar"));
    } else if (isBiasData) {
      barFiles = fileLocation.listFiles((dir, name) -> name.matches("bias_\\d+.mbar") ||
          name.matches("bias_\\d+.bar"));
    }
    if (barFiles == null || barFiles.length == 0) {
      return false;
    }
    // Sort files by state number
    Arrays.sort(barFiles, (f1, f2) -> {
      int state1 = Integer.parseInt(f1.getName().split("\\.")[0].split("_")[1]);
      int state2 = Integer.parseInt(f2.getName().split("\\.")[0].split("_")[1]);
      return Integer.compare(state1, state2);
    });
    // The energies and temperatures are restored below, because they may be needed again.
    double[][][] energies = eAll;
    double[][] energiesFlat = eAllFlat;
    double[] windowTemperatures = temperatures.clone();
    if (oneFile) {
      eAllFlat = readFile(barFiles[0].getName(), 0);
      multiDataObservable = eAllFlat.length != numLambda;
    } else {
      eAll = new double[windows][][];
      for (int i = 0; i < windows; i++) {
        eAll[i] = readFile(barFiles[i].getName(), i);
      }
      int minSnaps = min(snaps);
      int maxSnaps = max(snaps);

      // Basically just make sure eAll isn't jagged
      boolean warn = minSnaps != maxSnaps;
      if (warn) {
        double[][][] temp = new double[eAll.length][eAll[0].length][maxSnaps];
        for (int j = 0; j < windows; j++) {
          for (int k = 0; k < windows; k++) {
            System.arraycopy(eAll[j][k], 0, temp[j][k], 0, snaps[j]);
            for (int l = snaps[j]; l < maxSnaps; l++) { // Fill in the rest with NaNs
              temp[j][k][l] = Double.NaN;
            }
          }
        }
        eAll = temp;
      }
    }
    // Apply cutoffs set by user
    if (this.startIndex != -1) {
      this.setStartSnapshot(this.startIndex);
    }
    if (this.endIndex != -1) {
      this.setEndSnapshot(this.endIndex);
    }

    // Set observable data and compute observable averages
    if (isBiasData) {
      if (!oneFile) {
        mbar.setBiasData(eAll, multiDataObservable);
      } else {
        mbar.setBiasData(eAllFlat);
      }
    } else {
      if (!oneFile) {
        mbar.setObservableData(eAll, multiDataObservable, false);
      } else {
        mbar.setObservableData(eAllFlat, false);
      }
    }
    eAll = energies;
    eAllFlat = energiesFlat;
    temperatures = windowTemperatures;

    return true;
  }
}

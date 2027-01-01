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
package ffx.potential.parsers;

import ffx.crystal.Crystal;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static java.lang.Double.parseDouble;
import static java.lang.String.format;

/**
 * The DYNFilter class parses TINKER Restart (*.DYN) files.
 *
 * @author Michael J. Schnieders
 * @since 1.0
 */
public class DYNFilter {

  private static final Logger logger = Logger.getLogger(DYNFilter.class.getName());
  private final String label;
  /**
   * The total time of a simulation follows its title.
   */
  private static final Pattern TOTAL_TIME = Pattern.compile("Total Time \\(psec\\): +(\\d+\\.\\d+) *$");

  /**
   * Constructor for DYNFilter.
   *
   * @param label a Label for the restart file.
   */
  public DYNFilter(String label) {
    this.label = label;
  }

  /**
   * readDYN
   *
   * @param dynFile a {@link java.io.File} object.
   * @param crystal a {@link ffx.crystal.Crystal} object.
   * @param x an array of double.
   * @param v an array of double.
   * @param a an array of double.
   * @param ap an array of double.
   * @return true if the complete file was read. Otherwise, the arrays may be partly filled.
   */
  public boolean readDYN(File dynFile, Crystal crystal, double[] x, double[] v, double[] a,
      double[] ap) {
    if (!dynFile.exists() || !dynFile.canRead()) {
      return false;
    }
    try (BufferedReader br = new BufferedReader(new FileReader(dynFile))) {

      br.readLine();
      String data = br.readLine().trim();
      String[] tokens = data.split(" +");
      if (tokens.length == 0) {
        return false;
      }
      int numAtoms = Integer.parseInt(tokens[0]);

      // Box size and angles
      br.readLine();
      data = br.readLine().trim();
      tokens = data.split(" +");
      if (tokens.length != 3) {
        return false;
      }
      double aAxis = parseDouble(tokens[0]);
      double bAxis = parseDouble(tokens[1]);
      double cAxis = parseDouble(tokens[2]);

      data = br.readLine().trim();
      tokens = data.split(" +");
      if (tokens.length != 3) {
        return false;
      }
      double alpha = parseDouble(tokens[0]);
      double beta = parseDouble(tokens[1]);
      double gamma = parseDouble(tokens[2]);

      crystal.changeUnitCellParameters(aAxis, bAxis, cAxis, alpha, beta, gamma);

      // Atomic coordinates
      br.readLine();
      for (int i = 0; i < numAtoms; i++) {
        data = br.readLine().trim();
        tokens = data.split(" +");
        if (tokens.length != 3) {
          return false;
        }
        int j = i * 3;
        x[j] = parseDouble(tokens[0]);
        x[j + 1] = parseDouble(tokens[1]);
        x[j + 2] = parseDouble(tokens[2]);
      }

      // Velocities
      br.readLine();
      for (int i = 0; i < numAtoms; i++) {
        data = br.readLine().trim();
        tokens = data.split(" +");
        if (tokens.length != 3) {
          return false;
        }
        int j = i * 3;
        v[j] = parseDouble(tokens[0]);
        v[j + 1] = parseDouble(tokens[1]);
        v[j + 2] = parseDouble(tokens[2]);
      }

      // Accelerations
      br.readLine();
      for (int i = 0; i < numAtoms; i++) {
        data = br.readLine().trim();
        tokens = data.split(" +");
        if (tokens.length != 3) {
          return false;
        }
        int j = i * 3;
        a[j] = parseDouble(tokens[0]);
        a[j + 1] = parseDouble(tokens[1]);
        a[j + 2] = parseDouble(tokens[2]);
      }

      // Previous Accelerations
      br.readLine();
      for (int i = 0; i < numAtoms; i++) {
        data = br.readLine().trim();
        tokens = data.split(" +");
        if (tokens.length != 3) {
          return false;
        }
        int j = i * 3;
        ap[j] = parseDouble(tokens[0]);
        ap[j + 1] = parseDouble(tokens[1]);
        ap[j + 2] = parseDouble(tokens[2]);
      }
    } catch (Exception e) {
      String message = "Exception reading dynamic restart file: " + dynFile;
      logger.log(Level.WARNING, message, e);
      // The file is incomplete (e.g., the job that wrote it was killed).
      return false;
    }
    return true;
  }

  /**
   * Read the total time of the simulation from a restart file.
   *
   * @param dynFile The file to read.
   * @return The total time in picoseconds, or NaN if the file does not contain it.
   */
  public static double readTotalTime(File dynFile) {
    try (BufferedReader br = new BufferedReader(new FileReader(dynFile))) {
      br.readLine();
      String title = br.readLine();
      if (title != null) {
        Matcher matcher = TOTAL_TIME.matcher(title);
        if (matcher.find()) {
          return parseDouble(matcher.group(1));
        }
      }
    } catch (IOException e) {
      logger.log(Level.WARNING, " Exception reading dynamic restart file: " + dynFile, e);
    }
    return Double.NaN;
  }

  /**
   * writeDYN
   *
   * @param dynFile The file to write.
   * @param x The atomic coordinates.
   * @param v The atomic velocities.
   * @param a The atomic accelerations.
   * @param ap The atomic previous accelerations.
   * @param crystal The crystal unit cell.
   * @return Returns true if the file was written successfully.
   */
  public boolean writeDYN(File dynFile, Crystal crystal, double[] x, double[] v, double[] a,
      double[] ap) {
    return writeDYN(dynFile, crystal, x, v, a, ap, Double.NaN);
  }

  /**
   * Write a restart file. An existing file is replaced after the new one is complete, so that a job can be
   * continued if it is killed here.
   *
   * @param dynFile The file to write.
   * @param crystal The crystal unit cell.
   * @param x The atomic coordinates.
   * @param v The atomic velocities.
   * @param a The atomic accelerations.
   * @param ap The atomic previous accelerations.
   * @param totalTime The total time of the simulation in picoseconds (not written if NaN).
   * @return Returns true if the file was written successfully.
   */
  public boolean writeDYN(File dynFile, Crystal crystal, double[] x, double[] v, double[] a,
      double[] ap, double totalTime) {
    File newFile = new File(dynFile.getPath() + ".tmp");
    try (FileWriter fw = new FileWriter(newFile); BufferedWriter bw = new BufferedWriter(fw)) {
      bw.write(" Number of Atoms and Title :\n");
      assert (x.length % 3 == 0);
      int numberOfAtoms = x.length / 3;
      String output = format("%7d  %s", numberOfAtoms, label);
      if (!Double.isNaN(totalTime)) {
        output += format("  Total Time (psec): %.6f", totalTime);
      }
      bw.write(output + "\n");
      bw.write(" Periodic Box Dimensions :\n");
      Crystal unitCell = crystal.getUnitCell();
      bw.write(format("%26.16E%26.16E%26.16E\n", unitCell.a, unitCell.b, unitCell.c));
      bw.write(format("%26.16E%26.16E%26.16E\n", unitCell.alpha, unitCell.beta, unitCell.gamma));
      bw.write(" Current Atomic Positions :\n");
      for (int i = 0; i < numberOfAtoms; i++) {
        int k = i * 3;
        bw.write(format("%26.16E%26.16E%26.16E\n", x[k], x[k + 1], x[k + 2]));
      }
      bw.write(" Current Atomic Velocities :\n");
      for (int i = 0; i < numberOfAtoms; i++) {
        int k = i * 3;
        bw.write(format("%26.16E%26.16E%26.16E\n", v[k], v[k + 1], v[k + 2]));
      }
      bw.write(" Current Atomic Accelerations :\n");
      for (int i = 0; i < numberOfAtoms; i++) {
        int k = i * 3;
        bw.write(format("%26.16E%26.16E%26.16E\n", a[k], a[k + 1], a[k + 2]));
      }
      bw.write(" Previous Atomic Accelerations :\n");
      for (int i = 0; i < numberOfAtoms; i++) {
        int k = i * 3;
        bw.write(format("%26.16E%26.16E%26.16E\n", ap[k], ap[k + 1], ap[k + 2]));
      }
    } catch (IOException e) {
      String message = " Exception writing dynamic restart file " + dynFile;
      logger.log(Level.SEVERE, message, e);
      return false;
    }
    try {
      Files.move(newFile.toPath(), dynFile.toPath(), StandardCopyOption.REPLACE_EXISTING);
    } catch (IOException e) {
      logger.log(Level.SEVERE, " Exception writing dynamic restart file " + dynFile, e);
      return false;
    }
    return true;
  }
}

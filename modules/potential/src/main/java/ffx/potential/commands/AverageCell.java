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
package ffx.potential.commands;

import ffx.crystal.Crystal;
import ffx.crystal.CrystalPotential.FractionalMode;
import ffx.numerics.estimator.TimeSeries;
import ffx.potential.MolecularAssembly;
import ffx.potential.cli.PotentialCommand;
import ffx.potential.parsers.ArchiveFrames;
import ffx.potential.parsers.XYZFilter;
import ffx.potential.utils.PropertyFileWriter;
import ffx.utilities.FFXBinding;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.StringJoiner;

import static java.lang.Math.abs;
import static java.lang.Math.hypot;
import static java.lang.Math.sqrt;
import static java.lang.String.format;

/**
 * Compute the average unit cell of a constant pressure simulation, and optionally save a structure with
 * this cell to begin constant volume simulations.
 * <p>
 * The average cell has the average lengths and angles. Its lengths are then scaled together, so that its
 * volume is the average volume (the volume of the average lengths and angles is slightly different). Angles
 * that are 90 or 120 degrees for the starting structure keep their value, because they are usually determined
 * by the symmetry of the crystal, which is not imposed if the simulation uses P1.
 * <p>
 * The saved structure is the snapshot whose cell is the most similar to the average cell. Its molecules are
 * moved with the cell, but are not deformed.
 * <p>
 * Usage:
 * <br>
 * ffxc AverageCell [options] &lt;structure.xyz&gt; &lt;trajectory.arc&gt; [more trajectories]
 */
@Command(name = "AverageCell",
    description = " Compute the average unit cell of a constant pressure simulation.")
public class AverageCell extends PotentialCommand {

  /**
   * Force field terms that are not needed to read a trajectory.
   */
  private static final String[] UNUSED_TERMS = {"umaterm", "maceterm", "aimnet2term", "vdwterm", "mpoleterm"};
  /**
   * Names of the unit cell parameters.
   */
  private static final String[] PARAMETERS = {"a", "b", "c", "alpha", "beta", "gamma"};
  /**
   * An angle of the starting structure is taken to be exactly 90 or 120 if it differs by less than this (degrees).
   */
  private static final double ANGLE_TOLERANCE = 0.01;
  /**
   * Fewer independent volumes than this are not enough for a reliable average.
   */
  private static final double MINIMUM_INDEPENDENT = 10.0;

  /**
   * -s or --start First snapshot to use.
   */
  @Option(names = {"-s", "--start"}, paramLabel = "1", defaultValue = "1",
      description = "First snapshot to use (counted from 1 through all trajectories), to leave out the equilibration.")
  private int start = 1;

  /**
   * -f or --final Last snapshot to use.
   */
  @Option(names = {"-f", "--final"}, paramLabel = "0", defaultValue = "0",
      description = "Last snapshot to use (0 for the end of the last trajectory).")
  private int last = 0;

  /**
   * -o or --output Name of the new structure and property files.
   */
  @Option(names = {"-o", "--output"}, paramLabel = "<stem>", defaultValue = "",
      description = "Save a structure with the average cell to <stem>.xyz and its properties to <stem>.properties. "
          + "A relative name is next to the structure. Existing files are never overwritten.")
  private String output = "";

  /**
   * --csv Write the results to a file.
   */
  @Option(names = {"--csv"}, paramLabel = "<file>", defaultValue = "",
      description = "Write the average cell and the checks of its reliability to this CSV file.")
  private String csv = "";

  /**
   * The starting structure and the trajectories.
   */
  @Parameters(arity = "1..*", paramLabel = "files",
      description = "The starting structure (XYZ), and then its trajectories (ARC) in the order of time. "
          + "If there is only one file, then it is the trajectory and it begins with the starting structure.")
  private List<String> filenames = null;

  /**
   * The unit cell parameters of the starting structure.
   */
  private double[] startCell;
  /**
   * The average unit cell parameters.
   */
  private double[] averageCell;
  /**
   * The unit cell volumes of the snapshots.
   */
  private double[] volumes;
  /**
   * Standard error of the average volume.
   */
  private double volumeError;
  /**
   * Reasons why the average is not reliable.
   */
  private final List<String> notes = new ArrayList<>();

  /**
   * AverageCell constructor.
   */
  public AverageCell() {
    super();
  }

  /**
   * AverageCell constructor.
   *
   * @param binding The binding to use.
   */
  public AverageCell(FFXBinding binding) {
    super(binding);
  }

  /**
   * AverageCell constructor that sets the command line arguments.
   *
   * @param args Command line arguments.
   */
  public AverageCell(String[] args) {
    super(args);
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public AverageCell run() {
    if (!init()) {
      return this;
    }
    if (filenames == null || filenames.isEmpty()) {
      logger.info(helpString());
      return this;
    }

    activeAssembly = openStructure(filenames.getFirst());
    File structureFile = activeAssembly.getFile().getAbsoluteFile();
    Crystal crystal = activeAssembly.getCrystal();
    if (crystal == null || crystal.aperiodic()) {
      throw new IllegalArgumentException(format(" %s does not have a unit cell.", structureFile));
    }
    crystal = crystal.getUnitCell();
    startCell = parameters(crystal);

    // Check the output before reading long trajectories.
    File stem = null;
    if (!output.isBlank()) {
      String name = output.trim();
      if (name.toLowerCase().endsWith(".xyz")) {
        name = name.substring(0, name.length() - 4);
      }
      // As for SaveAsP1, a relative name is next to the structure.
      stem = new File(name);
      if (!stem.isAbsolute()) {
        stem = new File(structureFile.getParentFile(), name);
      }
      PropertyFileWriter.requireUnusedStem(stem);
    }

    // Read the unit cells.
    List<File> trajectories = new ArrayList<>();
    for (String filename : filenames.size() == 1 ? filenames : filenames.subList(1, filenames.size())) {
      trajectories.add(new File(filename));
    }
    int[] counts = new int[trajectories.size()];
    List<double[]> cells = new ArrayList<>();
    for (int i = 0; i < counts.length; i++) {
      File trajectory = trajectories.get(i);
      counts[i] = countSnapshots(trajectory);
      XYZFilter filter = openTrajectory(trajectory);
      for (int j = 0; j < counts[i]; j++) {
        // Only the unit cell is needed.
        readSnapshot(filter, trajectory, j, false);
        cells.add(parameters(crystal));
      }
      filter.closeReader();
    }
    int end = last < 1 ? cells.size() : last;
    if (start < 1 || end > cells.size() || end - start < 1) {
      throw new IllegalArgumentException(
          format(" Snapshots %d to %d were requested, but there are %d (and at least 2 are needed).",
              start, end, cells.size()));
    }
    List<double[]> used = cells.subList(start - 1, end);

    average(crystal, used);
    int molecules = activeAssembly.getNumberOfMolecules() * crystal.getNumSymOps();
    report(crystal, used, trajectories.size(), molecules);
    if (!csv.isBlank()) {
      writeCSV(used, molecules);
    }

    if (stem != null) {
      int snapshot = start - 1 + mostSimilar(used);
      int i = 0;
      int index = snapshot;
      while (index >= counts[i]) {
        index -= counts[i++];
      }
      XYZFilter filter = openTrajectory(trajectories.get(i));
      for (int j = 0; j <= index; j++) {
        readSnapshot(filter, trajectories.get(i), j, j == index);
      }
      filter.closeReader();
      // Move the molecules with the unit cell.
      activeAssembly.setFractionalMode(FractionalMode.MOLECULE);
      activeAssembly.computeFractionalCoordinates();
      setCell(crystal, averageCell);
      activeAssembly.moveToFractionalCoordinates();
      save(stem, structureFile, snapshot + 1);
    }
    return this;
  }

  /**
   * Get the average unit cell parameters.
   *
   * @return The lengths (A) and angles (degrees).
   */
  public double[] getAverageCell() {
    return averageCell.clone();
  }

  /**
   * Get the average volume of the unit cell.
   *
   * @return The volume (A^3).
   */
  public double getAverageVolume() {
    return mean(volumes);
  }

  /**
   * Get the standard error of the average volume, which accounts for the correlation of the snapshots.
   *
   * @return The standard error (A^3).
   */
  public double getVolumeError() {
    return volumeError;
  }

  /**
   * Get the reasons why the average is not reliable.
   *
   * @return An empty list if no problem was found.
   */
  public List<String> getNotes() {
    return List.copyOf(notes);
  }

  /**
   * Open the structure without the energy terms that take a long time to set up, such as a machine learning
   * potential, because no energy is needed.
   */
  private MolecularAssembly openStructure(String filename) {
    String[] previous = new String[UNUSED_TERMS.length];
    try {
      for (int i = 0; i < previous.length; i++) {
        previous[i] = System.getProperty(UNUSED_TERMS[i]);
        System.setProperty(UNUSED_TERMS[i], "false");
      }
      MolecularAssembly assembly = getActiveAssembly(filename);
      if (assembly == null) {
        throw new IllegalArgumentException(format(" The structure could not be read: %s", filename));
      }
      return assembly;
    } finally {
      for (int i = 0; i < previous.length; i++) {
        if (previous[i] == null) {
          System.clearProperty(UNUSED_TERMS[i]);
        } else {
          System.setProperty(UNUSED_TERMS[i], previous[i]);
        }
      }
    }
  }

  /**
   * Count the complete snapshots of a trajectory.
   */
  private int countSnapshots(File trajectory) {
    if (!trajectory.isFile()) {
      throw new IllegalArgumentException(format(" The trajectory does not exist: %s", trajectory));
    }
    try {
      int count = new ArchiveFrames(trajectory, activeAssembly.getAtomArray().length).getCount();
      if (count == 0) {
        throw new IllegalArgumentException(format(" The trajectory has no complete snapshot: %s", trajectory));
      }
      return count;
    } catch (IOException e) {
      throw new IllegalArgumentException(format(" The trajectory could not be read: %s", trajectory), e);
    }
  }

  private XYZFilter openTrajectory(File trajectory) {
    return new XYZFilter(trajectory, activeAssembly, activeAssembly.getForceField(), activeAssembly.getProperties());
  }

  /**
   * Read the next snapshot into the assembly.
   *
   * @param index The index of the snapshot in this trajectory.
   * @param parse If false, only the unit cell is updated.
   */
  private void readSnapshot(XYZFilter filter, File trajectory, int index, boolean parse) {
    if (!filter.readNext(index == 0, false, parse)) {
      throw new IllegalArgumentException(format(" Snapshot %d of %s could not be read.", index + 1, trajectory));
    }
  }

  private static double[] parameters(Crystal crystal) {
    return new double[]{crystal.a, crystal.b, crystal.c, crystal.alpha, crystal.beta, crystal.gamma};
  }

  private static void setCell(Crystal crystal, double[] cell) {
    if (!crystal.changeUnitCellParameters(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5])) {
      throw new IllegalArgumentException(
          format(" The unit cell %s is not allowed for the space group %s.", Arrays.toString(cell),
              crystal.spaceGroup.shortName));
    }
  }

  private static double[] column(List<double[]> cells, int parameter) {
    return cells.stream().mapToDouble(cell -> cell[parameter]).toArray();
  }

  private static double mean(double[] x) {
    return Arrays.stream(x).average().orElse(Double.NaN);
  }

  private static double standardDeviation(double[] x) {
    double mean = mean(x);
    return sqrt(Arrays.stream(x).map(v -> (v - mean) * (v - mean)).sum() / (x.length - 1));
  }

  /**
   * Standard error of the mean for correlated values.
   */
  private static double standardError(double[] x) {
    return standardDeviation(x) * sqrt(TimeSeries.statisticalInefficiency(x) / x.length);
  }

  /**
   * Compute the average cell.
   */
  private void average(Crystal crystal, List<double[]> cells) {
    volumes = new double[cells.size()];
    for (int i = 0; i < volumes.length; i++) {
      setCell(crystal, cells.get(i));
      volumes[i] = crystal.volume;
    }
    volumeError = standardError(volumes);
    averageCell = new double[6];
    for (int i = 0; i < 6; i++) {
      averageCell[i] = mean(column(cells, i));
      for (double angle : new double[]{90.0, 120.0}) {
        if (i > 2 && abs(startCell[i] - angle) < ANGLE_TOLERANCE) {
          averageCell[i] = angle;
        }
      }
    }
    setCell(crystal, averageCell);
    double scale = Math.cbrt(mean(volumes) / crystal.volume);
    for (int i = 0; i < 3; i++) {
      averageCell[i] *= scale;
    }
  }

  /**
   * Log the average cell and the checks of its reliability.
   */
  private void report(Crystal crystal, List<double[]> cells, int files, int molecules) {
    int n = cells.size();
    logger.info(format("\n Average unit cell of snapshots %d to %d (%d %s)\n", start, start + n - 1, files,
        files == 1 ? "trajectory" : "trajectories"));
    logger.info("                            Start    Average  Std. Error   Std. Dev.");
    for (int i = 0; i < 6; i++) {
      double[] x = column(cells, i);
      logger.info(format("  %-20s %10.4f %10.4f  %10.4f  %10.4f",
          PARAMETERS[i] + (i < 3 ? " (A)" : " (degrees)"), startCell[i], averageCell[i], standardError(x),
          standardDeviation(x)));
    }
    setCell(crystal, startCell);
    double startVolume = crystal.volume;
    double volume = mean(volumes);
    String line = "  %-20s %10.2f %10.2f  %10.2f  %10.2f";
    logger.info(format(line, "Volume (A^3)", startVolume, volume, volumeError, standardDeviation(volumes)));
    logger.info(format(line, "Volume per molecule", startVolume / molecules, volume / molecules,
        volumeError / molecules, standardDeviation(volumes) / molecules));
    double inefficiency = TimeSeries.statisticalInefficiency(volumes);
    double independent = n / inefficiency;
    double[] first = Arrays.copyOfRange(volumes, 0, n / 2);
    double[] second = Arrays.copyOfRange(volumes, n / 2, n);
    logger.info(format("\n  Molecules in the unit cell    %10d", molecules));
    logger.info(format("  Change of the volume          %+10.2f %%", 100.0 * (volume / startVolume - 1.0)));
    logger.info(format("  Independent volumes           %10.0f (statistical inefficiency %.1f)", independent,
        inefficiency));
    logger.info(format("  Volume of the first half      %10.2f A^3", mean(first)));
    logger.info(format("  Volume of the second half     %10.2f A^3", mean(second)));

    if (standardDeviation(volumes) < 1.0e-6 * volume) {
      notes.add("the unit cell does not change");
    } else {
      if (first.length > 1 && abs(mean(second) - mean(first)) > 3.0 * hypot(standardError(first), standardError(second))) {
        notes.add("the volume still drifts");
      }
      if (independent < MINIMUM_INDEPENDENT) {
        notes.add("there are few independent volumes");
      }
    }
    for (String note : notes) {
      logger.warning(format(" The average unit cell may not be reliable: %s.", note));
    }
  }

  /**
   * Find the snapshot whose cell must be deformed the least to obtain the average cell.
   *
   * @return The index in the list.
   */
  private int mostSimilar(List<double[]> cells) {
    Crystal target = crystal(averageCell);
    int best = 0;
    double smallest = Double.POSITIVE_INFINITY;
    for (int i = 0; i < cells.size(); i++) {
      Crystal snapshot = crystal(cells.get(i));
      double largest = 0.0;
      for (int j = 0; j < 3; j++) {
        // Move a unit vector with the cell.
        double[] v = new double[3];
        v[j] = 1.0;
        snapshot.toFractionalCoordinates(v, v);
        target.toCartesianCoordinates(v, v);
        v[j] -= 1.0;
        for (double d : v) {
          largest = Math.max(largest, abs(d));
        }
      }
      if (largest < smallest) {
        smallest = largest;
        best = i;
      }
    }
    return best;
  }

  private static Crystal crystal(double[] cell) {
    return new Crystal(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5], "P1");
  }

  /**
   * Save the structure and its properties.
   */
  private void save(File stem, File structureFile, int snapshot) {
    File xyz = new File(stem.getPath() + ".xyz");
    Path source = PropertyFileWriter.sourcePropertyFile(activeAssembly);
    activeAssembly.setName(stem.getName());
    XYZFilter filter = openTrajectory(xyz);
    if (!filter.writeFile(xyz, false, new String[]{"Average unit cell"})) {
      throw new IllegalArgumentException(format(" The structure could not be written: %s", xyz));
    }
    logger.info(format("\n Saved snapshot %d with the average unit cell to %s", snapshot, xyz));
    if (source == null) {
      return;
    }
    try {
      List<PropertyFileWriter.Entry> entries = PropertyFileWriter.read(source);
      // The unit cell is in the structure file.
      entries.removeIf(entry -> entry.isProperty() && PropertyFileWriter.CELL_KEYS.contains(entry.key()));
      List<String> lines = new ArrayList<>();
      lines.add(PropertyFileWriter.generatedHeader("AverageCell", structureFile.toPath(), source,
          "the unit cell is in the XYZ file."));
      lines.addAll(PropertyFileWriter.toLines(entries));
      Path properties = Path.of(stem.getPath() + ".properties");
      PropertyFileWriter.write(properties, lines);
      logger.info(format(" Saved its properties to %s", properties));
    } catch (IOException e) {
      throw new IllegalArgumentException(format(" The properties could not be copied from %s", source), e);
    }
  }

  /**
   * Write one row with the average cell and the checks of its reliability.
   */
  private void writeCSV(List<double[]> cells, int molecules) {
    StringJoiner names = new StringJoiner(",");
    StringJoiner values = new StringJoiner(",");
    Crystal crystal = crystal(startCell);
    names.add("Structure").add("Molecules").add("Snapshots").add("Independent volumes")
        .add("Starting volume (A^3)").add("Volume (A^3)").add("Error (A^3)").add("Std. dev. (A^3)");
    values.add(filenames.getFirst()).add(Integer.toString(molecules)).add(Integer.toString(volumes.length))
        .add(Double.toString(volumes.length / TimeSeries.statisticalInefficiency(volumes)))
        .add(Double.toString(crystal.volume)).add(Double.toString(mean(volumes)))
        .add(Double.toString(volumeError)).add(Double.toString(standardDeviation(volumes)));
    for (int i = 0; i < 6; i++) {
      String unit = i < 3 ? " (A)" : " (degrees)";
      names.add(PARAMETERS[i] + unit).add(PARAMETERS[i] + " error" + unit);
      values.add(Double.toString(averageCell[i])).add(Double.toString(standardError(column(cells, i))));
    }
    names.add("Notes");
    values.add(String.join("; ", notes));
    try {
      Files.write(Path.of(csv), List.of(names.toString(), values.toString()));
    } catch (IOException e) {
      throw new IllegalArgumentException(format(" The CSV file could not be written: %s", csv), e);
    }
    logger.info(format("\n Wrote %s", csv));
  }
}

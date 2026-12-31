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
import ffx.potential.cli.PotentialCommand;
import ffx.potential.MolecularAssembly;
import ffx.potential.cli.SaveOptions;
import ffx.potential.parsers.SystemFilter;
import ffx.potential.utils.PotentialsUtils;
import ffx.potential.utils.PropertyFileWriter;
import ffx.potential.utils.PropertyFileWriter.Entry;
import ffx.utilities.FFXBinding;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import static java.lang.String.format;
import static org.apache.commons.io.FilenameUtils.getExtension;
import static org.apache.commons.io.FilenameUtils.getName;
import static org.apache.commons.io.FilenameUtils.removeExtension;

/**
 * Expand the system to P1 and then save it.
 * <p>
 * By default the output follows the Tinker versioning convention ({@code molecule.xyz} becomes
 * {@code molecule.xyz_2}, then {@code molecule.xyz_3}, ...). Because every version of a structure shares
 * the same property file (by stem), no property file is written in that case, so the command is
 * strictly backwards compatible.
 * <p>
 * With {@code -o <stem>} the P1 structure is written to {@code <stem>.xyz} together with a new
 * {@code <stem>.properties} file that carries over the source property file, with the space group set to
 * P1. The command refuses to run if {@code <stem>.xyz} or a {@code <stem>.properties}, {@code .prop} or
 * {@code .key} file already exists, so nothing is overwritten. For PDB input, {@code -o} only names the
 * output PDB file and no property file is written.
 * <p>
 * With {@code --mm <n>} the unit cell is replicated, if necessary, until the P1 cell has at least n
 * molecules. The replicates are chosen to keep the axis lengths as uniform as possible.
 * <p>
 * Usage:
 * <br>
 *   ffxc SaveAsP1 [options] &lt;filename&gt;
 * <br>
 *   ffxc SaveAsP1 -o molecule.P1 molecule.xyz
 * <br>
 *   ffxc SaveAsP1 --mm 4 -o molecule.P1 molecule.xyz
 */
@Command(name = "SaveAsP1", description = " Expand the system to P1 and then save it.")
public class SaveAsP1 extends PotentialCommand {

  @Mixin
  private SaveOptions saveOptions = new SaveOptions();

  /** --lmn or --replicatesVector Number of unit cells in replicates crystal. */
  @Option(names = {"--lmn", "--replicatesVector"}, paramLabel = "", defaultValue = "",
      description = "Dimension of replicates crystal (e.g., \"2,2,2\" for a 2 x 2 x 2).")
  private String lmn = "";

  /** --mm or --minMolecules Minimum number of molecules in the P1 cell. */
  @Option(names = {"--mm", "--minMolecules"}, paramLabel = "0", defaultValue = "0",
      description = "Replicate the unit cell to reach at least this number of molecules, keeping the axis "
          + "lengths as uniform as possible (not compatible with --lmn; 0 disables the option).")
  private int minMolecules = 0;

  /** -o or --output Stem of the new P1 file(s). */
  @Option(names = {"-o", "--output"}, paramLabel = "<stem>", defaultValue = "",
      description = "Write <stem>.xyz and a new <stem>.properties (source properties with space group P1) "
          + "instead of versioning the input name; existing files are never overwritten.")
  private String output = "";

  /** The final argument is a PDB or XYZ coordinate file. */
  @Parameters(arity = "1", paramLabel = "file",
      description = "The atomic coordinate file in PDB or XYZ format.")
  private String filename = null;

  public SaveAsP1() { super(); }
  public SaveAsP1(FFXBinding binding) { super(binding); }
  public SaveAsP1(String[] args) { super(args); }

  @Override
  public SaveAsP1 run() {
    if (!init()) {
      return this;
    }

    activeAssembly = getActiveAssembly(filename);
    if (activeAssembly == null) {
      logger.info(helpString());
      return this;
    }

    // Set the filename.
    filename = activeAssembly.getFile().getAbsolutePath();

    logger.info("\n Expanding to P1 for " + filename);

    // Use the current base directory, or update if necessary based on the given filename.
    String dirString = getBaseDirString(filename);

    String name = getName(filename);
    String ext = getExtension(name);
    name = removeExtension(name);

    String[] tokens = lmn.trim().replaceAll(" +", "").split(",");
    int numTokens = tokens.length;
    int[] replicatesVector = new int[3];
    boolean noReplicate;
    if (numTokens == 0 || (numTokens == 1 && tokens[0].isEmpty())) {
      noReplicate = true;
    } else if (numTokens == 1) {
      noReplicate = false;
      replicatesVector[0] = Integer.parseInt(tokens[0]);
      replicatesVector[1] = Integer.parseInt(tokens[0]);
      replicatesVector[2] = Integer.parseInt(tokens[0]);
    } else if (numTokens == 3) {
      noReplicate = false;
      replicatesVector[0] = Integer.parseInt(tokens[0]);
      replicatesVector[1] = Integer.parseInt(tokens[1]);
      replicatesVector[2] = Integer.parseInt(tokens[2]);
    } else {
      logger.warning(" Replicates indices could not be parsed (should be a comma separated list of integers). Saving as P1.");
      noReplicate = true;
    }

    if (minMolecules > 0) {
      if (!noReplicate) {
        throw new IllegalArgumentException(" The --mm and --lmn options of SaveAsP1 cannot be combined.");
      }
      Crystal crystal = activeAssembly.getCrystal();
      if (crystal == null || crystal.aperiodic()) {
        throw new IllegalArgumentException(" The --mm option of SaveAsP1 requires a periodic system.");
      }
      Crystal unitCell = crystal.getUnitCell();
      int molecules = activeAssembly.getNumberOfMolecules() * unitCell.getNumSymOps();
      replicatesVector = uniformReplicates(unitCell.a, unitCell.b, unitCell.c, molecules, minMolecules);
      int cells = replicatesVector[0] * replicatesVector[1] * replicatesVector[2];
      noReplicate = cells == 1;
      logger.info(format(" Molecules in the unit cell: %d", molecules));
      logger.info(format(" Molecules in the P1 cell:   %d (%d x %d x %d unit cells, minimum of %d)",
          molecules * cells, replicatesVector[0], replicatesVector[1], replicatesVector[2], minMolecules));
    }

    String stem = output.trim();
    boolean named = !stem.isEmpty();
    if (ext.toUpperCase().contains("XYZ")) {
      File saveLocation;
      File propertyLocation = null;
      if (named) {
        stem = stripExtension(stem, ".xyz");
        File stemFile = resolveStem(dirString, stem);
        saveLocation = new File(stemFile.getPath() + ".xyz");
        propertyLocation = new File(stemFile.getPath() + ".properties");
        PropertyFileWriter.requireUnusedStem(stemFile);
      } else {
        saveLocation = SystemFilter.version(new File(dirString + name + ".xyz"));
      }
      logger.info(" Saving P1 file to: " + saveLocation);
      if (noReplicate) {
        potentialFunctions.saveAsXYZinP1(activeAssembly, saveLocation);
      } else {
        potentialFunctions.saveAsXYZasReplicates(activeAssembly, saveLocation, replicatesVector);
      }
      if (named && saveLocation.exists()) {
        writeP1PropertyFile(propertyLocation, new File(filename), activeAssembly, !noReplicate);
      }
    } else {
      File saveLocation;
      if (named) {
        stem = stripExtension(stem, ".pdb");
        File stemFile = resolveStem(dirString, stem);
        saveLocation = new File(stemFile.getPath() + ".pdb");
        if (saveLocation.exists()) {
          throw new IllegalArgumentException(" SaveAsP1 will not overwrite the existing file " + saveLocation);
        }
        logger.info(" No property file is written for PDB output.");
      } else {
        saveLocation = SystemFilter.version(new File(dirString + name + ".pdb"));
      }
      logger.info(" Saving symmetry mates file to: " + saveLocation);
      if (noReplicate) {
        potentialFunctions.saveAsPDBinP1(activeAssembly, saveLocation);
      } else {
        if (potentialFunctions instanceof PotentialsUtils) {
          // LMN support via PotentialsUtils overload.
          ((PotentialsUtils) potentialFunctions).saveAsPDBinP1(activeAssembly, saveLocation, replicatesVector);
        }
      }
    }
    return this;
  }

  /**
   * Choose the replicates of a unit cell that give at least a minimum number of molecules, with axis
   * lengths that are as uniform as possible (i.e., the smallest ratio of the longest to the shortest axis).
   * <p>
   * Only vectors without unnecessary replicates are considered: using one less along any axis would give
   * too few molecules. If two vectors are equally uniform, then the one with fewer molecules is chosen.
   *
   * @param a            Length of the a-axis.
   * @param b            Length of the b-axis.
   * @param c            Length of the c-axis.
   * @param molecules    Number of molecules in the unit cell.
   * @param minMolecules Minimum number of molecules in the replicated cell.
   * @return The number of unit cells along each axis.
   */
  static int[] uniformReplicates(double a, double b, double c, int molecules, int minMolecules) {
    if (molecules < 1) {
      throw new IllegalArgumentException(" The unit cell does not contain any molecules.");
    }
    // The number of unit cells needed.
    int cells = Math.max(1, Math.ceilDiv(minMolecules, molecules));
    int[] best = {1, 1, cells};
    double bestRatio = Double.POSITIVE_INFINITY;
    for (int l = 1; l <= cells; l++) {
      for (int m = 1; m <= Math.ceilDiv(cells, l); m++) {
        int n = Math.ceilDiv(cells, l * m);
        // The choice of n is already minimal. Skip vectors with an unnecessary replicate along a or b.
        if ((l - 1) * m * n >= cells || l * (m - 1) * n >= cells) {
          continue;
        }
        double longest = Math.max(l * a, Math.max(m * b, n * c));
        double shortest = Math.min(l * a, Math.min(m * b, n * c));
        double ratio = longest / shortest;
        boolean equal = Math.abs(ratio - bestRatio) < 1.0e-6;
        if ((!equal && ratio < bestRatio) || (equal && l * m * n < best[0] * best[1] * best[2])) {
          bestRatio = ratio;
          best = new int[] {l, m, n};
        }
      }
    }
    return best;
  }

  /** Remove a trailing (case-insensitive) extension from a user supplied stem. */
  private static String stripExtension(String stem, String extension) {
    if (stem.toLowerCase(Locale.ROOT).endsWith(extension)) {
      return stem.substring(0, stem.length() - extension.length());
    }
    return stem;
  }

  /** Resolve a stem against the output directory unless it is already an absolute path. */
  private static File resolveStem(String dirString, String stem) {
    File file = new File(stem);
    return file.isAbsolute() ? file : new File(dirString + stem);
  }

  /**
   * Write the property file for a new P1 structure: the source property file (if any) with the space
   * group set to P1.
   *
   * @param propertyFile  The property file to create.
   * @param structureFile The input structure, for the header comment.
   * @param assembly      The assembly, which knows its source property file.
   * @param replicated    Whether the P1 cell is a replicate (cell keys are then dropped; the cell is
   *                      taken from the XYZ file).
   */
  private void writeP1PropertyFile(File propertyFile, File structureFile, MolecularAssembly assembly,
      boolean replicated) {
    Path source = null;
    List<String> lines;
    try {
      source = PropertyFileWriter.sourcePropertyFile(assembly);
      List<Entry> entries = source == null ? List.of() : PropertyFileWriter.read(source);
      String header = PropertyFileWriter.generatedHeader("SaveAsP1", structureFile.toPath(), source,
          "the space group is P1.");
      lines = p1PropertyLines(entries, header, replicated);
    } catch (IOException | RuntimeException e) {
      logger.warning(" The source property file could not be used: " + e.getMessage());
      lines = p1PropertyLines(List.of(), PropertyFileWriter.generatedHeader("SaveAsP1",
          structureFile.toPath(), null, "the space group is P1."), replicated);
    }
    try {
      PropertyFileWriter.write(propertyFile.toPath(), lines);
      logger.info(" Saved P1 property file to: " + propertyFile);
    } catch (IOException e) {
      logger.warning(" The property file " + propertyFile + " could not be written: " + e.getMessage());
    }
  }

  /**
   * Convert the entries of a property file to the lines of its P1 equivalent. Any {@code spacegroup}
   * entry is removed (and the cell parameter entries, when requested), every other entry is kept as is
   * (including all continuation lines), and {@code spacegroup P1} is appended.
   *
   * @param source   Entries of the source property file (may be empty).
   * @param header   A comment placed first.
   * @param dropCell Whether to also drop unit cell entries (a-axis, b-axis, ...).
   * @return The lines of the new property file.
   */
  static List<String> p1PropertyLines(List<Entry> source, String header, boolean dropCell) {
    List<String> lines = new ArrayList<>();
    lines.add(header);
    for (Entry entry : source) {
      if (entry.hasKey(PropertyFileWriter.SPACEGROUP_KEY)
          || (dropCell && entry.isProperty() && PropertyFileWriter.CELL_KEYS.contains(entry.key()))) {
        continue;
      }
      lines.addAll(entry.lines());
    }
    lines.add("spacegroup P1");
    return lines;
  }
}

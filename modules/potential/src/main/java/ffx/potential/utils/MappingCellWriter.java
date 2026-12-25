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
package ffx.potential.utils;

import static ffx.crystal.SymOp.asMatrixString;
import static ffx.utilities.StringUtils.writeAtomRanges;

import ffx.crystal.Crystal;
import ffx.potential.MolecularAssembly;
import ffx.potential.parsers.XYZFilter;
import ffx.potential.utils.ProgressiveAlignmentOfCrystals.MappingRecord;
import ffx.potential.utils.ProgressiveAlignmentOfCrystals.MappingResult;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.logging.Logger;
import org.apache.commons.io.FilenameUtils;

/**
 * Writes paired P1 simulation cells using the same coordinate writer as SaveAsP1.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class MappingCellWriter {

  private static final Logger logger = Logger.getLogger(MappingCellWriter.class.getName());
  /** Entries replaced by this class: the space group, unit cell, and symmetry operators. */
  private static final Set<String> REPLACED_KEYS = Set.of("SPACEGROUP", "A_AXIS", "B_AXIS", "C_AXIS",
      "ALPHA", "BETA", "GAMMA", "SYMOP");
  private static final String PROPERTY_FILE_KEY = "PROPERTYFILE";
  private static final String ALCHEMICAL_ATOMS_KEY = "ALCHEMICAL_ATOMS";
  private static final String SHARED_COORDINATES_KEY = "ALCHEMICAL_SHARED_COORDINATES";

  private MappingCellWriter() {}

  /** Write both cells; each properties file maps partner coordinates onto its own cell. */
  public static void write(MolecularAssembly first, MolecularAssembly second,
                           int[] firstVector, int[] secondVector, MappingResult mappings) {
    write(first, second, firstVector, secondVector, mappings, null, null);
  }

  /** Write cells with optional authoritative alchemical selections in each input's index frame. */
  public static void write(MolecularAssembly first, MolecularAssembly second,
                           int[] firstVector, int[] secondVector, MappingResult mappings,
                           String firstSelection, String secondSelection) {
    if ((firstSelection == null) != (secondSelection == null)) {
      throw new IllegalArgumentException(" Generated selections must be supplied for both cells.");
    }
    if (mappings.mappingsA().isEmpty() || mappings.mappingsB().isEmpty()) {
      throw new IllegalArgumentException(" No molecular mappings were generated for simulation output.");
    }
    Path output1 = chooseOutput(first);
    Path output2 = chooseOutput(second);
    if (output1.equals(output2)) {
      throw new IllegalArgumentException(" Simulation output basenames must be distinct.");
    }
    // Prepare settings before writing either coordinate file.
    String properties1 = properties(first, firstVector, output2, mappings.mappingsA(), firstSelection);
    String properties2 = properties(second, secondVector, output1, mappings.mappingsB(), secondSelection);
    writeOne(first, firstVector, output1, properties1, "first");
    writeOne(second, secondVector, output2, properties2, "second");
  }

  private static Path chooseOutput(MolecularAssembly assembly) {
    Path input = assembly.getFile().toPath().toAbsolutePath();
    String stem = FilenameUtils.getBaseName(input.getFileName().toString()) + ".simulation";
    for (int version = 1; version < Integer.MAX_VALUE; version++) {
      String basename = stem + (version == 1 ? "" : "_" + version);
      Path xyz = input.resolveSibling(basename + ".xyz");
      if (!Files.exists(xyz, java.nio.file.LinkOption.NOFOLLOW_LINKS)
          && !Files.exists(companion(xyz), java.nio.file.LinkOption.NOFOLLOW_LINKS)) {
        return xyz;
      }
    }
    throw new IllegalArgumentException(" No unused simulation output basename is available.");
  }

  private static Path companion(Path xyz) {
    return xyz.resolveSibling(FilenameUtils.getBaseName(xyz.toString()) + ".properties");
  }

  private static String properties(MolecularAssembly assembly, int[] vector, Path partner,
                                    List<MappingRecord> mappings, String generatedSelection) {
    StringBuilder text = new StringBuilder();
    Path source = PropertyFileWriter.sourcePropertyFile(assembly);
    List<PropertyFileWriter.Entry> entries = readEntries(source);
    text.append(PropertyFileWriter.generatedHeader("SuperposeCrystals",
        assembly.getFile().toPath(), source, "the space group is P1.")).append('\n');
    boolean hasAlchemicalSelection = isNonEmptySelection(generatedSelection);
    boolean hasSharedCoordinatesSetting = false;
    for (PropertyFileWriter.Entry entry : entries) {
      if (!entry.isProperty()) {
        // Comments and blank lines are preserved.
        entry.lines().forEach(line -> text.append(line).append('\n'));
        continue;
      }
      String key = entry.key();
      if (key.equals(SHARED_COORDINATES_KEY)) {
        hasSharedCoordinatesSetting = true;
      } else if (key.equals(ALCHEMICAL_ATOMS_KEY) && generatedSelection == null) {
        hasAlchemicalSelection |= isNonEmptySelection(entry.value());
      }
      if (REPLACED_KEYS.contains(key) || key.equals(PROPERTY_FILE_KEY)
          || (generatedSelection != null && key.equals(ALCHEMICAL_ATOMS_KEY))) {
        continue;
      }
      entry.lines().forEach(line -> text.append(line).append('\n'));
    }
    if (generatedSelection != null) {
      text.append("alchemical-atoms ").append(generatedSelection).append('\n');
    }
    if (hasAlchemicalSelection && !hasSharedCoordinatesSetting) {
      text.append("alchemical-shared-coordinates true\n");
    }
    Crystal cell = assembly.getCrystal().getUnitCell();
    text.append(String.format(Locale.ROOT,
        "spacegroup P1%na-axis %.12f%nb-axis %.12f%nc-axis %.12f%nalpha %.12f%nbeta %.12f%ngamma %.12f%n",
        cell.a * vector[0], cell.b * vector[1], cell.c * vector[2],
        cell.alpha, cell.beta, cell.gamma));
    text.append("# Cartesian mappings from ").append(partner.getFileName())
        .append(" onto coordinates in this file")
        .append("\nsymop");
    for (int i = 0; i < mappings.size(); i++) {
      MappingRecord record = mappings.get(i);
      text.append("    ").append(writeAtomRanges(record.firstSelection())).append("     ")
          .append(writeAtomRanges(record.secondSelection())).append(asMatrixString(record.operator()));
      text.append(i + 1 == mappings.size() ? "\n" : "\\\n");
    }
    return text.toString();
  }

  private static boolean isNonEmptySelection(String selection) {
    return selection != null && !selection.isBlank() && !selection.trim().equalsIgnoreCase("NONE");
  }

  private static List<PropertyFileWriter.Entry> readEntries(Path source) {
    if (source == null) {
      return List.of();
    }
    try {
      return PropertyFileWriter.read(source);
    } catch (IOException e) {
      throw new IllegalStateException(" Failed to load configured input property file: " + source, e);
    }
  }

  private static void writeOne(MolecularAssembly assembly, int[] vector, Path output,
                                String properties, String crystalLabel) {
    File originalFile = assembly.getFile();
    String originalName = assembly.getName();
    try {
      XYZFilter writer = new XYZFilter(output.toFile(), assembly, assembly.getForceField(),
          assembly.getProperties());
      if (!writer.writeFileAsP1(output.toFile(), false, assembly.getCrystal().getUnitCell(),
          vector, null) || !assembly.getFile().toPath().toAbsolutePath().equals(output)) {
        throw new IOException(" Failed to write the requested simulation cell: " + output);
      }
      Files.writeString(companion(output), properties, StandardOpenOption.CREATE_NEW);
      logger.info("\n Simulation files for the " + crystalLabel + " crystal:\n "
          + output.getFileName() + "\n " + companion(output).getFileName());
    } catch (IOException e) {
      throw new IllegalStateException(" Failed to write simulation cell " + output, e);
    } finally {
      assembly.setFile(originalFile);
      assembly.setName(originalName);
    }
  }
}
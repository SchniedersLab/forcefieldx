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
package ffx.algorithms.commands;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.crystal.Crystal;
import ffx.crystal.SymOp;
import ffx.potential.utils.ProgressiveAlignmentOfCrystals;
import ffx.utilities.FFXCommand;
import java.io.IOException;
import java.lang.reflect.Field;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.function.Supplier;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;
import org.junit.Test;
import picocli.CommandLine;

/**
 * Tests SuperposeCrystals command to verify crystals are being aligned and compared.
 *
 * @author Aaron J. Nessler
 */
public class SuperposeCrystalsTest extends AlgorithmsTest {

  private final double TOLERANCE = 0.005;

  /**
   * Tests the SuperposeCrystals script with default settings.
   */
  @Test
  public void testBaseSingleSuperposeCrystals() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "0", getResourcePath("C23.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.
    assertEquals(0.087248318, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.226387, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script with RMSD size of one.
   */
  @Test
  public void testBaseSingleAUSuperposeCrystals() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"--na", "1", "-l", "0", getResourcePath("C23.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.
    assertEquals(0.055486, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.161867, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script with small symmetric molecules (can be tricky to determine conformations).
   */
  @Test
  public void testBaseSingleMTSuperposeCrystals() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "0",
        getResourcePath("ace.arc_s"),
        getResourcePath("ace.arc_sx")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(100, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 100 comparisons (10 by 10).
    assertEquals(0.199630, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.199630, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script with small symmetric molecules (can be tricky to determine conformations).
   */
  @Test
  public void testBaseSingleMTSuperposeCrystals2() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {getResourcePath("ace.arc"), getResourcePath("ace.arc_x")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(4, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 100 comparisons (10 by 10).
    assertEquals(0.224877, superposeCrystals.runningStatistics.getMin(), TOLERANCE);
    assertEquals(0.224877, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.224877, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script with default settings and average linkage.
   */
  @Test
  public void testBaseAverageSuperposeCrystals() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "1", getResourcePath("C23.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.
    assertEquals(0.0830895, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.217224949, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script with hydrogens.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsHydrogen() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"--ih", "-l", "1", getResourcePath("C23.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.
    assertEquals(0.111014, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.297522, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script with hydrogens.
   */
  @Test
  public void testBaseSingleSuperposeCrystalsHydrogen() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"--ih", "-l", "0", getResourcePath("C23.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Only off-diagonal values.
    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.
    assertEquals(0.1125556, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.30190515, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script in Sohncke group.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsSohnckeGroup() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "1", getResourcePath("dap.xyz"), getResourcePath("dap.xyz_close")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(0.066569, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script in Sohncke group.
   */
  @Test
  public void testBaseSingleSuperposeCrystalsSohnckeGroup() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "0", getResourcePath("dap.xyz"), getResourcePath("dap.xyz_close")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(0.073036, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on tricky handedness case.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsHandedness() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "1", getResourcePath("dap2.xyz"), getResourcePath("dap2.xyz_2")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(0.112274, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on tricky handedness case.
   */
  @Test
  public void testBaseSingleSuperposeCrystalsHandedness() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "0", getResourcePath("dap2.xyz"), getResourcePath("dap2.xyz_2")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(0.098483, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on asymmetric unit greater than one.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsZPrime2() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "1", getResourcePath("XAFPAY02.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.

    assertEquals(0.151675, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.375328, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on asymmetric unit greater than one.
   */
  @Test
  public void testBaseSingleSuperposeCrystalsZPrime2() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "0", getResourcePath("XAFPAY02.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.

    assertEquals(0.142474326, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.355770508, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on protein crystal.
   */
  @Test
  public void testBaseSingleSuperposeCrystalsSmallProtein() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "0", getResourcePath("2olx.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.

    assertEquals(0.478175, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(1.383652, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on protein crystal.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsSmallProtein() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-l", "1", getResourcePath("2olx.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(6, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.

    assertEquals(0.441851, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(1.269418376, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script print symmetry operator functionality.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsPrintSym() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"--na", "1", "--ps", "1.0", getResourcePath("CBZ01_P1.xyz"), getResourcePath("cbz11.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(1, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.

    assertEquals(0.10510735, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.10510735, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests a vanilla PAC comparison between experimental YN and its minimized P1 representation.
   */
  @Test
  public void testVanillaPACExperimentalYNToMinimizedP1() throws IOException {
    Path directory = registerTemporaryDirectory();
    for (String name : new String[]{"YN_experimental", "YN_minimized_P1"}) {
      for (String extension : new String[]{".xyz", ".properties"}) {
        Files.copy(Path.of(getResourcePath(name + extension)),
            directory.resolve(name + extension));
      }
    }
    Files.copy(Path.of(getResourcePath("roy.patch")), directory.resolve("roy.patch"));

    String[] args = {"--na", "15", "--ih", directory.resolve("YN_experimental.xyz").toString(),
        directory.resolve("YN_minimized_P1.xyz").toString()};
    SuperposeCrystals superposeCrystals = runCommand(args, directory);
    algorithmsScript = superposeCrystals;

    assertEquals(1, superposeCrystals.runningStatistics.getCount());
    assertEquals(0.414248, superposeCrystals.runningStatistics.getMean(), 1.0e-6);
  }

  /**
   * Tests expanded mate mappings preserve the original fitted residuals.
   */
  @Test
  public void testExpandMateMapping() throws IOException {
    String basePath = getResourcePath("QAXMEH01_Y_2.xyz");
    String targetPath = getResourcePath("QAXMEH12_YT04_2.xyz");
    String[] args = {"--na", "1", "--ps", "0.1", "--ih", "--em", "--em1", "1,1,1",
        "--em2", "1,1,1", basePath, targetPath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    List<SymOpRecord> mappings = parseSymOpRecords(superposeCrystals.symOpsA.toString());
    assertEquals("One mapping should be emitted for each P21/n mate:\n"
        + superposeCrystals.symOpsA, 4, mappings.size());
    String output = superposeCrystals.symOpsA.toString().replace("\\", "").replaceAll("\\s+", " ");
    assertTrue("The original mapping must remain unchanged",
        output.contains("1-27 1-27 -0.11707573 -0.65156698 0.74950233 "
            + "0.97879063 0.05205016 0.19814054 0.16811355 -0.75680331 -0.63165385 "
            + "6.90027319 5.78759907 9.18054161"));

    double[] baseCoordinates = readXYZCoordinates(basePath);
    double[] targetCoordinates = readXYZCoordinates(targetPath);
    Crystal baseCrystal = new Crystal(8.5001, 16.4130, 8.5371, 90.0, 91.7670, 90.0,
        "P21/n");
    Crystal targetCrystal = new Crystal(8.2324, 11.8173, 12.3121, 90.0, 102.5050, 90.0,
        "P21/n");
    assertEquals(4, baseCrystal.getNumSymOps());
    assertEquals(4, targetCrystal.getNumSymOps());

    double originalRmsd = Double.NaN;
    for (int mate = 0; mate < mappings.size(); mate++) {
      String expectedRange = (mate * 27 + 1) + "-" + ((mate + 1) * 27);
      assertEquals(expectedRange, mappings.get(mate).baseRange);
      assertEquals(expectedRange, mappings.get(mate).targetRange);

      double[] baseMate = new double[baseCoordinates.length];
      double[] targetMate = new double[targetCoordinates.length];
      baseCrystal.applySymOp(baseCoordinates, baseMate, baseCrystal.spaceGroup.getSymOp(mate));
      targetCrystal.applySymOp(targetCoordinates, targetMate,
          targetCrystal.spaceGroup.getSymOp(mate));
      double[] mappedTarget = new double[targetMate.length];
      SymOp.applyCartesianSymOp(targetMate, mappedTarget, mappings.get(mate).symOp);
      double rmsd = calculateRmsd(baseMate, mappedTarget);
      if (mate == 0) {
        originalRmsd = rmsd;
      } else {
        assertEquals("Mate " + mate + " must preserve the fitted RMSD", originalRmsd, rmsd,
            1.0e-5);
      }
    }
  }

  /**
   * Tests automatic mapping-cell preparation and writing for a Z-prime 2 pair.
   */
  @Test
  public void testZPrimeTwoAutomaticMappingPreviewAndWrite() throws Exception {
    Path directory = registerTemporaryDirectory();
    copyZPrimeTwoInputs(directory);
    String first = directory.resolve("R18.xyz_2").toString();
    String second = directory.resolve("RPL.xyz_2").toString();
    String[] previewArgs = {"--na", "1", "--ih", "--em", first, second};

    SuperposeCrystals preview = runCommand(previewArgs, directory);
    algorithmsScript = preview;
    int[] replicates1 = mappingReplicates(preview, "mappingReplicates1");
    int[] replicates2 = mappingReplicates(preview, "mappingReplicates2");
    int moleculeCount = 4 * replicates1[0] * replicates1[1] * replicates1[2];
    assertEquals(moleculeCount, 4 * replicates2[0] * replicates2[1] * replicates2[2]);
    assertZPrimeTwoMappingCoverage(preview.getMappingResult().mappingsA(), moleculeCount);
    assertZPrimeTwoMappingCoverage(preview.getMappingResult().mappingsB(), moleculeCount);
    assertEquals(0.289, preview.runningStatistics.getMean(), 0.01);
    assertFalse(Files.exists(directory.resolve("R18.simulation.xyz")));
    assertFalse(Files.exists(directory.resolve("RPL.simulation.xyz")));

    String[] writeArgs = {"--na", "1", "--ih", "--emw", first, second};
    SuperposeCrystals written = runCommand(writeArgs, directory);
    algorithmsScript = written;
    assertArrayEquals(replicates1, mappingReplicates(written, "mappingReplicates1"));
    assertArrayEquals(replicates2, mappingReplicates(written, "mappingReplicates2"));
    assertZPrimeTwoMappingCoverage(written.getMappingResult().mappingsA(), moleculeCount);
    assertZPrimeTwoMappingCoverage(written.getMappingResult().mappingsB(), moleculeCount);

    double[] coordinates1 = readXYZCoordinates(directory.resolve("R18.simulation.xyz").toString());
    double[] coordinates2 = readXYZCoordinates(directory.resolve("RPL.simulation.xyz").toString());
    assertEquals(moleculeCount * 27 * 3, coordinates1.length);
    assertEquals(coordinates1.length, coordinates2.length);
    assertZPrimeTwoMappingResiduals(written.getMappingResult().mappingsA(), coordinates1,
        coordinates2, 54);
    assertZPrimeTwoMappingResiduals(written.getMappingResult().mappingsB(), coordinates2,
        coordinates1, 54);
    for (String name : new String[]{"R18", "RPL"}) {
      String properties = Files.readString(directory.resolve(name + ".simulation.properties"));
      assertTrue(properties.contains("spacegroup P1"));
      var serialized = parseSymOpRecords(properties);
      var expected = name.equals("R18") ? written.getMappingResult().mappingsA()
          : written.getMappingResult().mappingsB();
      double[] partner = name.equals("R18") ? coordinates2 : coordinates1;
      assertEquals(moleculeCount, serialized.size());
      for (int index = 0; index < serialized.size(); index++) {
        var mapping = expected.get(index);
        int[] destinationSelection = mapping.firstSelection();
        int[] sourceSelection = mapping.secondSelection();
        assertEquals((destinationSelection[0] + 1) + "-"
            + (destinationSelection[26] + 1), serialized.get(index).baseRange());
        assertEquals((sourceSelection[0] + 1) + "-" + (sourceSelection[26] + 1),
            serialized.get(index).targetRange());
        double[] source = coordinatesForAtoms(partner, sourceSelection);
        double[] actualCoordinates = new double[source.length];
        double[] expectedCoordinates = new double[source.length];
        SymOp.applyCartesianSymOp(source, actualCoordinates, serialized.get(index).symOp());
        SymOp.applyCartesianSymOp(source, expectedCoordinates, mapping.operator());
        assertArrayEquals(expectedCoordinates, actualCoordinates, 1.0e-5);
      }
    }
  }

  /**
   * Tests strict diagnostics do not add non-indexed molecular pairs to mapping output.
   */
  @Test
  public void testZPrimeTwoStrictMappingsUseIndexedPairsOnly() {
    SuperposeCrystals command = null;
    for (int priority : new int[]{0, 1, 2}) {
      String[] args = {"--na", "1", "--ih", "--th", "--pc", Integer.toString(priority), "--em",
          "--em1", "1,1,1", "--em2", "1,1,1", getResourcePath("R18.xyz_2"),
          getResourcePath("RPL.xyz_2")};
      command = runCommand(args);
      algorithmsScript = command;
      assertZPrimeTwoMappingCoverage(command.getMappingResult().mappingsA(), 4);
      assertZPrimeTwoMappingCoverage(command.getMappingResult().mappingsB(), 4);
      assertEquals(4, parseSymOpRecords(command.symOpsA.toString()).size());
      assertEquals(4, parseSymOpRecords(command.symOpsB.toString()).size());
      if (priority < 2) {
        command.destroyPotentials();
      }
    }
  }

  /**
   * Tests explicit replicate vectors write a Z-prime 2 mapping cell unchanged.
   */
  @Test
  public void testZPrimeTwoExplicitMappingCellWrite() throws Exception {
    Path directory = registerTemporaryDirectory();
    copyZPrimeTwoInputs(directory);
    String[] args = {"--na", "1", "--ih", "--pc", "1", "--emw", "--em1", "1,1,1",
        "--em2", "1,1,1",
        directory.resolve("R18.xyz_2").toString(), directory.resolve("RPL.xyz_2").toString()};
    SuperposeCrystals command = runCommand(args, directory);
    algorithmsScript = command;

    assertArrayEquals(new int[]{1, 1, 1}, mappingReplicates(command, "mappingReplicates1"));
    assertArrayEquals(new int[]{1, 1, 1}, mappingReplicates(command, "mappingReplicates2"));
    assertZPrimeTwoMappingCoverage(command.getMappingResult().mappingsA(), 4);
    assertZPrimeTwoMappingCoverage(command.getMappingResult().mappingsB(), 4);
    double[] coordinates1 = readXYZCoordinates(directory.resolve("R18.simulation.xyz").toString());
    double[] coordinates2 = readXYZCoordinates(directory.resolve("RPL.simulation.xyz").toString());
    assertEquals(4 * 27 * 3, coordinates1.length);
    assertEquals(coordinates1.length, coordinates2.length);
    assertZPrimeTwoMappingResiduals(command.getMappingResult().mappingsA(), coordinates1,
        coordinates2, 54);
    assertZPrimeTwoMappingResiduals(command.getMappingResult().mappingsB(), coordinates2,
        coordinates1, 54);
    assertEquals(4, parseSymOpRecords(Files.readString(
        directory.resolve("R18.simulation.properties"))).size());
    assertEquals(4, parseSymOpRecords(Files.readString(
        directory.resolve("RPL.simulation.properties"))).size());
  }

  private void copyZPrimeTwoInputs(Path directory) throws IOException {
    for (String name : new String[]{"R18", "RPL"}) {
      Files.copy(Path.of(getResourcePath(name + ".xyz_2")), directory.resolve(name + ".xyz_2"));
      Files.copy(Path.of(getResourcePath(name + ".properties")),
          directory.resolve(name + ".properties"));
    }
    Files.copy(Path.of(getResourcePath("roy.patch")), directory.resolve("roy.patch"));
  }

  private static void assertZPrimeTwoMappingCoverage(
      List<ProgressiveAlignmentOfCrystals.MappingRecord> mappings, int moleculeCount) {
    int expandedAtomCount = moleculeCount * 27;
    int[] firstCoverage = new int[expandedAtomCount];
    int[] secondCoverage = new int[expandedAtomCount];
    for (var mapping : mappings) {
      int[] firstSelection = mapping.firstSelection();
      int[] secondSelection = mapping.secondSelection();
      assertEquals(27, firstSelection.length);
      assertEquals(firstSelection.length, secondSelection.length);
      assertEquals("Only indexed molecule pairs are emitted", (firstSelection[0] % 54) / 27,
          (secondSelection[0] % 54) / 27);
      for (int atom : firstSelection) {
        assertTrue("First selection atom outside expanded coordinates: " + atom,
            atom >= 0 && atom < expandedAtomCount);
        firstCoverage[atom]++;
      }
      for (int atom : secondSelection) {
        assertTrue("Second selection atom outside expanded coordinates: " + atom,
            atom >= 0 && atom < expandedAtomCount);
        secondCoverage[atom]++;
      }
    }
    assertEquals(moleculeCount, mappings.size());
    for (int atom = 0; atom < expandedAtomCount; atom++) {
      assertEquals("First-side atom " + (atom + 1) + " must be mapped exactly once", 1,
          firstCoverage[atom]);
      assertEquals("Second-side atom " + (atom + 1) + " must be mapped exactly once", 1,
          secondCoverage[atom]);
    }
  }

  private static void assertZPrimeTwoMappingResiduals(
      List<ProgressiveAlignmentOfCrystals.MappingRecord> mappings, double[] destination,
      double[] source, int atomsPerAsu) {
    Map<Long, Double> asuResiduals = new HashMap<>();
    for (var mapping : mappings) {
      int[] destinationSelection = mapping.firstSelection();
      int[] sourceSelection = mapping.secondSelection();
      double[] sourceCoordinates = coordinatesForAtoms(source, sourceSelection);
      double[] transformed = new double[sourceCoordinates.length];
      SymOp.applyCartesianSymOp(sourceCoordinates, transformed, mapping.operator());
      double[] destinationCoordinates = coordinatesForAtoms(destination, destinationSelection);
      double rmsd = calculateRmsd(destinationCoordinates, transformed);
      long key = ((long) (destinationSelection[0] % atomsPerAsu) << Integer.SIZE)
          | (sourceSelection[0] % atomsPerAsu & 0xffffffffL);
      if (destinationSelection[0] < atomsPerAsu && sourceSelection[0] < atomsPerAsu) {
        asuResiduals.put(key, rmsd);
      } else {
        assertTrue("Each replicated molecular pair must have an asymmetric-unit mapping",
            asuResiduals.containsKey(key));
        assertEquals("Replicated mapping must preserve its own molecular fit", asuResiduals.get(key),
            rmsd, 1.0e-5);
      }
    }
    assertEquals(2, asuResiduals.size());
  }

  private static double[] coordinatesForAtoms(double[] coordinates, int[] atomIndices) {
    double[] selected = new double[atomIndices.length * 3];
    for (int atom = 0; atom < atomIndices.length; atom++) {
      System.arraycopy(coordinates, atomIndices[atom] * 3, selected, atom * 3, 3);
    }
    return selected;
  }

  /**
   * Tests distinct replicate shapes produce aligned mapping pairs in both directions.
   */
  @Test
  public void testExpandMappingReplicatesDifferentShapes() throws IOException {
    String basePath = getResourcePath("QAXMEH01_Y_2.xyz");
    String targetPath = getResourcePath("QAXMEH12_YT04_2.xyz");
    double[] coordinates1 = readXYZCoordinates(basePath);
    double[] coordinates2 = readXYZCoordinates(targetPath);
    Crystal crystal1 = new Crystal(8.5001, 16.4130, 8.5371, 90.0, 91.7670, 90.0,
        "P21/n");
    Crystal crystal2 = new Crystal(8.2324, 11.8173, 12.3121, 90.0, 102.5050, 90.0,
        "P21/n");
    int[] replicates1 = {2, 1, 1};
    int[] replicates2 = {1, 1, 2};
    for (int priority : new int[]{0, 1}) {
      String[] args = {"--na", "1", "--ps", "0.1", "--ih", "--pc",
          Integer.toString(priority), "--em", "--em1", "2,1,1", "--em2", "1,1,2",
          basePath, targetPath};
      SuperposeCrystals superposeCrystals = runCommand(args);
      algorithmsScript = superposeCrystals;
      assertReplicatedMappingRmsds(superposeCrystals, coordinates1, coordinates2, crystal1,
          crystal2, replicates1, replicates2, 8);
    }
  }

  private static void assertReplicatedMappingRmsds(SuperposeCrystals superposeCrystals,
                                                    double[] coordinates1,
                                                    double[] coordinates2, Crystal crystal1,
                                                    Crystal crystal2, int[] replicates1,
                                                    int[] replicates2, int expectedMateCount) {
    List<SymOpRecord> mappingsA = parseSymOpRecords(superposeCrystals.symOpsA.toString());
    List<SymOpRecord> mappingsB = parseSymOpRecords(superposeCrystals.symOpsB.toString());
    assertEquals(expectedMateCount, mappingsA.size());
    assertEquals(expectedMateCount, mappingsB.size());
    double originalRmsdA = Double.NaN;
    double originalRmsdB = Double.NaN;
    for (int mate = 0; mate < expectedMateCount; mate++) {
      String expectedRange = (mate * 27 + 1) + "-" + ((mate + 1) * 27);
      assertEquals(expectedRange, mappingsA.get(mate).baseRange);
      assertEquals(expectedRange, mappingsA.get(mate).targetRange);
      assertEquals(expectedRange, mappingsB.get(mate).baseRange);
      assertEquals(expectedRange, mappingsB.get(mate).targetRange);

      assertMateTranslation(crystal1, coordinates1, replicates1, mate);
      assertMateTranslation(crystal2, coordinates2, replicates2, mate);
      SymOp mateOp1 = fractionalMate(crystal1, replicates1, mate);
      SymOp mateOp2 = fractionalMate(crystal2, replicates2, mate);
      double[] mateCoordinates1 = new double[coordinates1.length];
      double[] mateCoordinates2 = new double[coordinates2.length];
      crystal1.applySymOp(coordinates1, mateCoordinates1, mateOp1);
      crystal2.applySymOp(coordinates2, mateCoordinates2, mateOp2);

      double[] mappedCoordinates2 = new double[mateCoordinates2.length];
      SymOp.applyCartesianSymOp(mateCoordinates2, mappedCoordinates2, mappingsA.get(mate).symOp);
      double rmsdA = calculateRmsd(mateCoordinates1, mappedCoordinates2);
      if (mate == 0) {
        originalRmsdA = rmsdA;
      } else {
        assertEquals("Forward mate " + mate + " must preserve the fitted RMSD", originalRmsdA,
            rmsdA, 1.0e-5);
      }

      double[] mappedCoordinates1 = new double[mateCoordinates1.length];
      SymOp.applyCartesianSymOp(mateCoordinates1, mappedCoordinates1, mappingsB.get(mate).symOp);
      double rmsdB = calculateRmsd(mateCoordinates2, mappedCoordinates1);
      if (mate == 0) {
        originalRmsdB = rmsdB;
      } else {
        assertEquals("Reverse mate " + mate + " must preserve the fitted RMSD", originalRmsdB,
            rmsdB, 1.0e-5);
      }
    }
  }

  private static SymOp fractionalMate(Crystal crystal, int[] replicates, int mateIndex) {
    int numberOfSymOps = crystal.getNumSymOps();
    int unitCellSymOpIndex = mateIndex % numberOfSymOps;
    int replicateIndex = mateIndex / numberOfSymOps;
    int i = replicateIndex / (replicates[1] * replicates[2]);
    int j = replicateIndex / replicates[2] % replicates[1];
    int k = replicateIndex % replicates[2];
    SymOp unitCellSymOp = crystal.spaceGroup.getSymOp(unitCellSymOpIndex);
    return new SymOp(unitCellSymOp.rot, new double[]{unitCellSymOp.tr[0] + i,
        unitCellSymOp.tr[1] + j, unitCellSymOp.tr[2] + k});
  }

  private static void assertMateTranslation(Crystal crystal, double[] coordinates,
                                            int[] replicates, int mateIndex) {
    int numberOfSymOps = crystal.getNumSymOps();
    int unitCellSymOpIndex = mateIndex % numberOfSymOps;
    int replicateIndex = mateIndex / numberOfSymOps;
    int i = replicateIndex / (replicates[1] * replicates[2]);
    int j = replicateIndex / replicates[2] % replicates[1];
    int k = replicateIndex % replicates[2];
    SymOp unitCellSymOp = crystal.spaceGroup.getSymOp(unitCellSymOpIndex);
    double[] symmetryCoordinates = new double[coordinates.length];
    double[] mateCoordinates = new double[coordinates.length];
    crystal.applySymOp(coordinates, symmetryCoordinates, unitCellSymOp);
    crystal.applySymOp(coordinates, mateCoordinates, fractionalMate(crystal, replicates, mateIndex));

    double radians = Math.PI / 180.0;
    double cosAlpha = Math.cos(crystal.alpha * radians);
    double cosBeta = Math.cos(crystal.beta * radians);
    double cosGamma = Math.cos(crystal.gamma * radians);
    double sinGamma = Math.sin(crystal.gamma * radians);
    double[] latticeTranslation = {
        crystal.a * i + crystal.b * j * cosGamma + crystal.c * k * cosBeta,
        crystal.b * j * sinGamma + crystal.c * k * (cosAlpha - cosBeta * cosGamma) / sinGamma,
        crystal.c * k * Math.sqrt(1.0 - cosBeta * cosBeta
            - Math.pow((cosAlpha - cosBeta * cosGamma) / sinGamma, 2.0))
    };
    for (int coordinate = 0; coordinate < coordinates.length; coordinate += 3) {
      for (int dimension = 0; dimension < 3; dimension++) {
        assertEquals(latticeTranslation[dimension],
            mateCoordinates[coordinate + dimension] - symmetryCoordinates[coordinate + dimension],
            1.0e-8);
      }
    }
  }

  /**
   * Tests mapping replicate vector defaults and both command-line aliases.
   */
  @Test
  public void testMappingReplicateOptionDefaultsAndAliases() throws Exception {
    String firstPath = getResourcePath("QAXMEH01_Y_2.xyz");
    String secondPath = getResourcePath("QAXMEH12_YT04_2.xyz");

    SuperposeCrystals defaults = new SuperposeCrystals();
    new CommandLine(defaults).parseArgs(firstPath, secondPath);
    assertNull(mappingReplicates(defaults, "mappingReplicates1"));
    assertNull(mappingReplicates(defaults, "mappingReplicates2"));

    SuperposeCrystals shortOptions = new SuperposeCrystals();
    new CommandLine(shortOptions).parseArgs("--em1", "2,3,4", "--em2", "4,3,2",
        firstPath, secondPath);
    assertArrayEquals(new int[]{2, 3, 4}, mappingReplicates(shortOptions, "mappingReplicates1"));
    assertArrayEquals(new int[]{4, 3, 2}, mappingReplicates(shortOptions, "mappingReplicates2"));

    SuperposeCrystals longOptions = new SuperposeCrystals();
    new CommandLine(longOptions).parseArgs("--expandMappingReplicates1", "3,2,1",
        "--expandMappingReplicates2", "1,2,3", firstPath, secondPath);
    assertArrayEquals(new int[]{3, 2, 1}, mappingReplicates(longOptions, "mappingReplicates1"));
    assertArrayEquals(new int[]{1, 2, 3}, mappingReplicates(longOptions, "mappingReplicates2"));
  }

  /**
   * Tests the --ema option, its expansion-only activation, and explicit --ps precedence.
   */
  @Test
  public void testAlchemicalDistanceCutoffOptionAndPrecedence() throws Exception {
    String firstPath = getResourcePath("QAXMEH01_Y_2.xyz");
    String secondPath = getResourcePath("QAXMEH12_YT04_2.xyz");

    SuperposeCrystals defaults = parseCommand(new String[]{firstPath, secondPath});
    assertNull(alchemicalDistanceCutoff(defaults));
    assertFalse(defaults.parseResult.hasMatchedOption("--ps"));

    SuperposeCrystals emaOnly = parseCommand(new String[]{"--ema", "0.2", firstPath, secondPath});
    assertEquals(0.2, alchemicalDistanceCutoff(emaOnly), 0.0);
    assertFalse(emaOnly.parseResult.hasMatchedOption("--ps"));
    assertNull(SuperposeCrystals.resolveAlchemicalCutoff(0.2, -1.0, false, false));
    assertEquals(0.2, SuperposeCrystals.resolveAlchemicalCutoff(0.2, 10.0, false, true),
        0.0);

    SuperposeCrystals explicitPs = parseCommand(
        new String[]{"--ema", "0.2", "--ps", "0.1", firstPath, secondPath});
    assertTrue(explicitPs.parseResult.hasMatchedOption("--ps"));
    CapturedLogs<Double> override = captureLogMessages(FFXCommand.logger, Level.INFO,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(0.2, 0.1, true, true));
    assertEquals(0.1, override.result(), 0.0);
    assertTrue(override.messages().stream().anyMatch(message -> message.contains(
        "Explicit --ps cutoff 0.100000 Å overrides --ema cutoff 0.200000 Å; using 0.100000 Å")));

    CapturedLogs<Double> equalCutoffs = captureLogMessages(FFXCommand.logger, Level.INFO,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(0.1, 0.1, true, true));
    assertEquals(0.1, equalCutoffs.result(), 0.0);
    assertTrue(equalCutoffs.messages().isEmpty());

    SuperposeCrystals explicitAlias = parseCommand(
        new String[]{"--ema", "0.2", "--printSymOp", "0.1", firstPath, secondPath});
    assertTrue(explicitAlias.parseResult.hasMatchedOption("--printSymOp"));
  }

  /** Active distance selections reject invalid effective cutoffs; inactive --ema is ignored. */
  @Test
  public void testAlchemicalDistanceCutoffValidation() {
    assertNull(SuperposeCrystals.resolveAlchemicalCutoff(Double.NaN, Double.NaN, true, false));
    assertThrows(IllegalArgumentException.class,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(Double.NaN, 0.1, false, true));
    assertThrows(IllegalArgumentException.class,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(Double.POSITIVE_INFINITY, -1.0, false,
            true));
    assertThrows(IllegalArgumentException.class,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(-0.1, 0.1, true, true));
    assertThrows(IllegalArgumentException.class,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(0.2, -1.0, true, true));
    assertThrows(IllegalArgumentException.class,
        () -> SuperposeCrystals.resolveAlchemicalCutoff(0.2, Double.POSITIVE_INFINITY, true,
            true));
  }

  /**
   * Tests strict cutoff comparison, independent topology indices, sorted ranges, and deduplication.
   */
  @Test
  public void testAlchemicalSelectionThresholdAndRanges() {
    List<ProgressiveAlignmentOfCrystals.MappedAtomPair> pairs = List.of(
        new ProgressiveAlignmentOfCrystals.MappedAtomPair(5, 6, 0.099),
        new ProgressiveAlignmentOfCrystals.MappedAtomPair(4, 7, 0.1),
        new ProgressiveAlignmentOfCrystals.MappedAtomPair(2, 0, 0.101),
        new ProgressiveAlignmentOfCrystals.MappedAtomPair(0, 1, 0.2),
        new ProgressiveAlignmentOfCrystals.MappedAtomPair(1, 2, 0.3),
        new ProgressiveAlignmentOfCrystals.MappedAtomPair(0, 1, 0.2));

    SuperposeCrystals.AlchemicalSelections selected =
        SuperposeCrystals.selectAlchemicalAtoms(pairs, 0.1);
    assertEquals("1-3", selected.firstSelection());
    assertEquals("1-3", selected.secondSelection());
    assertEquals(3, selected.selectedPairs().size());
    assertEquals(0, selected.selectedPairs().get(0).firstAtomIndex());
    assertEquals(1, selected.selectedPairs().get(0).secondAtomIndex());

    SuperposeCrystals.AlchemicalSelections empty =
        SuperposeCrystals.selectAlchemicalAtoms(pairs, 1.0);
    assertEquals("NONE", empty.firstSelection());
    assertEquals("NONE", empty.secondSelection());
    assertTrue(empty.selectedPairs().isEmpty());
  }

  @Test
  public void testAlchemicalSelectionEligibilityAndInactiveOption() {
    String first = getResourcePath("QAXMEH01_Y_2.xyz");
    String second = getResourcePath("QAXMEH12_YT04_2.xyz");
    SuperposeCrystals ignored = runCommand(new String[]{"--na", "1", "--ema", "0.1",
        first, second});
    algorithmsScript = ignored;
    assertNull(ignored.getAlchemicalSelectionFirst());
    assertTrue(ignored.getMappingResult().atomPairDistances().isEmpty());
    ignored.destroyPotentials();
    SuperposeCrystals selected = runCommand(new String[]{"--na", "1", "--em", "--ema", "0",
        "--ac", "6", "--em1", "1,1,1", "--em2", "1,1,1", first, second});
    algorithmsScript = selected;
    assertEquals(4 * 17, selected.getMappingResult().atomPairDistances().size());
    for (var pair : selected.getMappingResult().atomPairDistances()) {
      assertTrue(pair.firstAtomIndex() % 27 < 18);
      assertTrue(pair.secondAtomIndex() % 27 < 18);
      assertTrue(pair.firstAtomIndex() % 27 != 5);
      assertTrue(pair.secondAtomIndex() % 27 != 5);
    }
  }

  /** Generated selections and fitted distances agree with actual unwrapped P1 output. */
  @Test
  public void testAlchemicalSelectionSavedRoundTrips() throws Exception {
    for (String[] names : new String[][]{{"QAXMEH01_Y_2", "QAXMEH12_YT04_2"},
        {"R18", "RPL"}, {"R", "RPL"}}) {
      Path directory = registerTemporaryDirectory();
      boolean mixed = names[0].equals("R");
      boolean royOne = names[0].startsWith("QAX");
      for (String name : names) {
        String extension = royOne ? ".xyz" : ".xyz_2";
        Files.copy(Path.of(getResourcePath(name + extension)), directory.resolve(name + extension));
        Files.copy(Path.of(getResourcePath(name + ".properties")),
            directory.resolve(name + ".properties"));
        Files.writeString(directory.resolve(name + ".properties"),
            "\nalchemical-atoms 1\n", java.nio.file.StandardOpenOption.APPEND);
      }
      Files.copy(Path.of(getResourcePath("roy.patch")), directory.resolve("roy.patch"));
      String extension = royOne ? ".xyz" : ".xyz_2";
      String[] args = {"--na", "1", "--ih", "--emw", "--ema", "0.2", "--em1",
          mixed ? "4,1,1" : "2,1,1", "--em2", "2,1,1",
          directory.resolve(names[0] + extension).toString(),
          directory.resolve(names[1] + extension).toString()};
      SuperposeCrystals command = runCommand(args, directory);
      algorithmsScript = command;
      double[] first = readXYZCoordinates(directory.resolve(names[0] + ".simulation.xyz").toString());
      double[] second = readXYZCoordinates(directory.resolve(names[1] + ".simulation.xyz").toString());
      Map<Long, Double> distances = new HashMap<>();
      for (var mapping : command.getMappingResult().mappingsA()) {
        double[] target = coordinatesForAtoms(first, mapping.firstSelection());
        double[] source = coordinatesForAtoms(second, mapping.secondSelection());
        double[] mapped = new double[source.length];
        SymOp.applyCartesianSymOp(source, mapped, mapping.operator());
        for (int atom = 0; atom < mapping.firstSelection().length; atom++) {
          double squared = 0.0;
          for (int axis = 0; axis < 3; axis++) {
            double delta = target[3 * atom + axis] - mapped[3 * atom + axis];
            squared += delta * delta;
          }
          long key = ((long) mapping.firstSelection()[atom] << 32)
              | (mapping.secondSelection()[atom] & 0xFFFF_FFFFL);
          distances.put(key, Math.sqrt(squared));
        }
      }
      for (var pair : command.getMappingResult().atomPairDistances()) {
        long key = ((long) pair.firstAtomIndex() << 32)
            | (pair.secondAtomIndex() & 0xFFFF_FFFFL);
        assertEquals(distances.get(key), pair.separation(), 3.0e-6);
      }
      String[] selections = {command.getAlchemicalSelectionFirst(),
          command.getAlchemicalSelectionSecond()};
      for (int side = 0; side < 2; side++) {
        List<String> directives = Files.readAllLines(
            directory.resolve(names[side] + ".simulation.properties")).stream()
            .filter(line -> line.startsWith("alchemical-atoms ")).toList();
        assertEquals(List.of("alchemical-atoms " + selections[side]), directives);
        List<String> sharedCoordinates = Files.readAllLines(
            directory.resolve(names[side] + ".simulation.properties")).stream()
            .filter(line -> line.startsWith("alchemical-shared-coordinates ")).toList();
        if ("NONE".equalsIgnoreCase(selections[side])) {
          assertTrue(sharedCoordinates.isEmpty());
        } else {
          assertEquals(List.of("alchemical-shared-coordinates true"), sharedCoordinates);
        }
      }
      command.destroyPotentials();
      // Without opt-in, preserve the original disk selection in the next versioned pair.
      List<String> withoutSelection = new ArrayList<>(List.of(args));
      int cutoffOption = withoutSelection.indexOf("--ema");
      withoutSelection.remove(cutoffOption);
      withoutSelection.remove(cutoffOption);
      SuperposeCrystals preserved = runCommand(withoutSelection.toArray(String[]::new), directory);
      algorithmsScript = preserved;
      for (String name : names) {
        String properties = Files.readString(directory.resolve(name + ".simulation_2.properties"));
        assertTrue(properties.contains("alchemical-atoms 1\n"));
        assertTrue(properties.contains("alchemical-shared-coordinates true\n"));
      }
      preserved.destroyPotentials();
      // An empty generated selection must erase, rather than preserve, inherited flags.
      args[5] = "1000";
      SuperposeCrystals empty = runCommand(args, directory);
      algorithmsScript = empty;
      assertEquals("NONE", empty.getAlchemicalSelectionFirst());
      for (String name : names) {
        assertTrue(Files.readString(directory.resolve(name + ".simulation_3.properties"))
            .contains("alchemical-atoms NONE\n"));
        assertFalse(Files.readString(directory.resolve(name + ".simulation_3.properties"))
            .contains("alchemical-shared-coordinates "));
      }
      empty.destroyPotentials();

      if (names[0].equals("QAXMEH01_Y_2")) {
        Files.writeString(directory.resolve(names[0] + ".properties"),
            "\nalchemical-shared-coordinates false\n", java.nio.file.StandardOpenOption.APPEND);
        Files.writeString(directory.resolve(names[1] + ".properties"),
            "\nalchemical-shared-coordinates true\n", java.nio.file.StandardOpenOption.APPEND);
        args[5] = "0.2";
        SuperposeCrystals explicit = runCommand(args, directory);
        algorithmsScript = explicit;
        for (int side = 0; side < names.length; side++) {
          String expected = side == 0 ? "alchemical-shared-coordinates false"
              : "alchemical-shared-coordinates true";
          List<String> sharedCoordinates = Files.readAllLines(
              directory.resolve(names[side] + ".simulation_4.properties")).stream()
              .filter(line -> line.startsWith("alchemical-shared-coordinates ")).toList();
          assertEquals(List.of(expected), sharedCoordinates);
        }
        explicit.destroyPotentials();
      }
    }
  }

  /**
   * Tests invalid mapping replicate vector dimensions and values are rejected before input loading.
   */
  @Test
  public void testInvalidMappingReplicateOptions() {
    String firstPath = getResourcePath("QAXMEH01_Y_2.xyz");
    String secondPath = getResourcePath("QAXMEH12_YT04_2.xyz");
    String[][] invalidOptions = {
        {"--em1", "1,2"},
        {"--em1", "1,2,3,4"},
        {"--em1", "0,1,1"},
        {"--em1", "-1,1,1"},
        {"--em1", "46341,46341,1"}
    };
    for (String[] invalidOption : invalidOptions) {
      String[] args = {invalidOption[0], invalidOption[1], firstPath, secondPath};
      assertThrows(IllegalArgumentException.class, () -> runCommand(args));
    }

    String[] malformedArgs = {"--em2", "1,not-an-integer,1", firstPath, secondPath};
    assertThrows(CommandLine.ParameterException.class, () -> runCommand(malformedArgs));
  }

  /**
   * Tests omitted replicate vectors are derived from initialized cutoff bounds and balanced.
   */
  @Test
  public void testAutomaticMappingReplicatesUseCutoffBounds()
      throws IOException, ReflectiveOperationException {
    Path inputDirectory = registerTemporaryDirectory();
    String first = "QAXMEH01_Y_2";
    String second = "QAXMEH12_YT04_2";
    copyRoyInput(first, inputDirectory);
    copyRoyInput(second, inputDirectory);

    String[] args = {"--na", "1", "--ps", "0.1", "--ih", "--em",
        inputDirectory.resolve(first + ".xyz").toString(),
        inputDirectory.resolve(second + ".xyz").toString()};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", inputDirectory.toFile());
    SuperposeCrystals command = new SuperposeCrystals(binding).run();
    algorithmsScript = command;

    int[] replicates1 = mappingReplicates(command, "mappingReplicates1");
    int[] replicates2 = mappingReplicates(command, "mappingReplicates2");
    long product1 = (long) replicates1[0] * replicates1[1] * replicates1[2];
    long product2 = (long) replicates2[0] * replicates2[1] * replicates2[2];
    int[] lower1 = {4, 2, 4};
    int[] lower2 = {4, 3, 3};
    for (int axis = 0; axis < 3; axis++) {
      assertTrue(replicates1[axis] >= lower1[axis]);
      assertTrue(replicates2[axis] >= lower2[axis]);
    }
    assertEquals(192L, 4L * product1);
    assertEquals(product1, product2);
    assertEquals(4L * product1, parseSymOpRecords(command.symOpsA.toString()).size());
    assertEquals(4L * product2, parseSymOpRecords(command.symOpsB.toString()).size());
  }

  /**
   * Tests mixed Z-prime pairs pass preparation validation in either input order.
   */
  @Test
  public void testMixedZPrimePreparationAcceptsEitherInputOrder() throws IOException {
    for (boolean reverse : new boolean[]{false, true}) {
      Path directory = registerTemporaryDirectory();
      copyMixedZPrimeInputs(directory);
      String firstName = reverse ? "RPL" : "R";
      String secondName = reverse ? "R" : "RPL";
      String firstReplicates = reverse ? "1,1,1" : "2,1,1";
      String secondReplicates = reverse ? "2,1,1" : "1,1,1";
      String[] args = {"--na", "1", "--ih", "--em", "--em1", firstReplicates,
          "--em2", secondReplicates, directory.resolve(firstName + ".xyz_2").toString(),
          directory.resolve(secondName + ".xyz_2").toString()};
      SuperposeCrystals command = runCommand(args, directory);
      algorithmsScript = command;
      assertEquals(4, command.getMappingResult().mappingsA().size());
      for (var mappings : List.of(command.getMappingResult().mappingsA(),
          command.getMappingResult().mappingsB())) {
        int[] firstCoverage = new int[108];
        int[] secondCoverage = new int[108];
        for (var mapping : mappings) {
          assertEquals(27, mapping.firstSelection().length);
          assertEquals(27, mapping.secondSelection().length);
          assertEquals(mapping.firstSelection()[0] / 27, mapping.secondSelection()[0] / 27);
          for (int atom : mapping.firstSelection()) {
            firstCoverage[atom]++;
          }
          for (int atom : mapping.secondSelection()) {
            secondCoverage[atom]++;
          }
        }
        for (int atom = 0; atom < 108; atom++) {
          assertEquals(1, firstCoverage[atom]);
          assertEquals(1, secondCoverage[atom]);
        }
      }
    }
  }

  /**
   * Tests mapped distance selections retain expanded indices across mixed-Z-prime input orders.
   */
  @Test
  public void testMixedZPrimeAlchemicalSelectionPreview() throws IOException {
    for (boolean reverse : new boolean[]{false, true}) {
      Path directory = registerTemporaryDirectory();
      copyMixedZPrimeInputs(directory);
      String firstName = reverse ? "RPL" : "R";
      String secondName = reverse ? "R" : "RPL";
      String firstReplicates = reverse ? "1,1,1" : "2,1,1";
      String secondReplicates = reverse ? "2,1,1" : "1,1,1";
      int priority = reverse ? 0 : 2;
      String[] args = {"--na", "1", "--ih", "--th", "--pc", Integer.toString(priority),
          "--em", "--ema", "0.1", "--em1", firstReplicates, "--em2", secondReplicates,
          directory.resolve(firstName + ".xyz_2").toString(),
          directory.resolve(secondName + ".xyz_2").toString()};
      SuperposeCrystals command = runCommand(args, directory);
      algorithmsScript = command;

      ProgressiveAlignmentOfCrystals.MappingResult mappingResult = command.getMappingResult();
      int mappedAtomCount = mappingResult.mappingsA().stream()
          .mapToInt(mapping -> mapping.firstSelection().length).sum();
      assertEquals(108, mappedAtomCount);
      assertEquals(mappedAtomCount, mappingResult.atomPairDistances().size());

      Map<Long, Double> expectedPairs = new HashMap<>();
      for (var mapping : mappingResult.mappingsA()) {
        int[] firstSelection = mapping.firstSelection();
        int[] secondSelection = mapping.secondSelection();
        assertEquals(firstSelection.length, secondSelection.length);
        for (int atom = 0; atom < firstSelection.length; atom++) {
          long key = ((long) firstSelection[atom] << Integer.SIZE)
              | (secondSelection[atom] & 0xFFFF_FFFFL);
          assertNull(expectedPairs.put(key, 0.0));
        }
      }
      Map<Long, Double> measuredPairs = new HashMap<>();
      for (var pair : mappingResult.atomPairDistances()) {
        long key = ((long) pair.firstAtomIndex() << Integer.SIZE)
            | (pair.secondAtomIndex() & 0xFFFF_FFFFL);
        assertNull(measuredPairs.put(key, pair.separation()));
      }
      assertEquals(expectedPairs.keySet(), measuredPairs.keySet());

      SuperposeCrystals.AlchemicalSelections expectedSelections =
          SuperposeCrystals.selectAlchemicalAtoms(mappingResult.atomPairDistances(), 0.1);
      assertEquals(expectedSelections.firstSelection(), command.getAlchemicalSelectionFirst());
      assertEquals(expectedSelections.secondSelection(), command.getAlchemicalSelectionSecond());
      assertFalse(expectedSelections.selectedPairs().isEmpty());
      assertFalse(Files.exists(directory.resolve("R.simulation.xyz")));
      assertFalse(Files.exists(directory.resolve("RPL.simulation.xyz")));
    }
  }

  /**
   * Tests explicit mixed-Z-prime vectors must produce equal total molecule counts.
   */
  @Test
  public void testMixedZPrimeRejectsIncompatibleExplicitVectors() throws IOException {
    Path directory = registerTemporaryDirectory();
    copyMixedZPrimeInputs(directory);
    String[] args = {"--na", "1", "--ih", "--em", "--em1", "1,1,1", "--em2",
        "1,1,1", directory.resolve("R.xyz_2").toString(),
        directory.resolve("RPL.xyz_2").toString()};
    IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
        () -> runCommand(args, directory));
    assertTrue(error.getMessage().contains("incompatible total molecule counts"));
  }

  /**
   * Tests mapping-cell preparation continues to reject unsupported Z-prime values.
   */
  @Test
  public void testMappingReplicatesRejectUnsupportedZPrime() {
    String[] unsupportedZPrime = {"--na", "1", "--em", "--zp1", "3", "--zp2", "3",
        getResourcePath("QAXMEH01_Y_2.xyz"), getResourcePath("QAXMEH12_YT04_2.xyz")};
    binding.setVariable("args", unsupportedZPrime);
    binding.setVariable("baseDir", Path.of(getResourcePath("QAXMEH01_Y_2.xyz")).getParent().toFile());
    var unsupportedError = assertThrows(IllegalArgumentException.class,
        () -> new SuperposeCrystals(binding).run());
    assertTrue(unsupportedError.getMessage().contains("Z-prime values of 1 or 2"));
  }

  private void copyMixedZPrimeInputs(Path directory) throws IOException {
    for (String name : new String[]{"R", "RPL"}) {
      Files.copy(Path.of(getResourcePath(name + ".xyz_2")), directory.resolve(name + ".xyz_2"));
      Files.copy(Path.of(getResourcePath(name + ".properties")),
          directory.resolve(name + ".properties"));
    }
    Files.copy(Path.of(getResourcePath("roy.patch")), directory.resolve("roy.patch"));
  }

  @Test
  public void testMixedZPrimeSavedMappingsPreserveMolecularResiduals() throws Exception {
    for (boolean reverse : new boolean[]{false, true}) {
      Map<Integer, Double> referenceResiduals = new HashMap<>();
      for (int mode = 0; mode < 3; mode++) {
        Path directory = registerTemporaryDirectory();
        copyMixedZPrimeInputs(directory);
        if (mode == 2) {
          Path input = directory.resolve("RPL.xyz_2");
          List<String> lines = Files.readAllLines(input);
          double cellA = Double.parseDouble(lines.get(1).trim().split("\\s+")[0]);
          for (int atom = 0; atom < 54; atom++) {
            String[] fields = lines.get(atom + 2).trim().split("\\s+");
            fields[2] = Double.toString(Double.parseDouble(fields[2])
                + (atom < 27 ? cellA : -cellA));
            lines.set(atom + 2, String.join(" ", fields));
          }
          Files.write(input, lines);
        }
        String first = reverse ? "RPL" : "R";
        String second = reverse ? "R" : "RPL";
        List<String> arguments = new ArrayList<>(List.of("--na", "1", "--ih", "--emw",
            "--pc", Integer.toString(mode)));
        if (mode < 2) {
          String single = mode == 0 ? "2,1,1" : "2,2,2";
          String twice = mode == 0 ? "1,1,1" : "1,2,2";
          arguments.addAll(List.of("--em1", reverse ? twice : single,
              "--em2", reverse ? single : twice));
        }
        if (mode == 1) {
          arguments.add("--th");
        }
        arguments.add(directory.resolve(first + ".xyz_2").toString());
        arguments.add(directory.resolve(second + ".xyz_2").toString());
        List<String> previewArguments = new ArrayList<>(arguments);
        previewArguments.set(previewArguments.indexOf("--emw"), "--em");
        SuperposeCrystals preview = runCommand(previewArguments.toArray(String[]::new), directory);
        assertFalse(Files.exists(directory.resolve(first + ".simulation.xyz")));
        assertFalse(Files.exists(directory.resolve(second + ".simulation.xyz")));
        SuperposeCrystals command = runCommand(arguments.toArray(String[]::new), directory);
        algorithmsScript = command;
        double[] firstCoordinates = readXYZCoordinates(
            directory.resolve(first + ".simulation.xyz").toString());
        double[] secondCoordinates = readXYZCoordinates(
            directory.resolve(second + ".simulation.xyz").toString());
        assertEquals(firstCoordinates.length, secondCoordinates.length);
        var mappings = command.getMappingResult().mappingsA();
        assertEquals(mappings.size(), preview.getMappingResult().mappingsA().size());
        for (int index = 0; index < mappings.size(); index++) {
          for (int row = 0; row < 4; row++) {
            assertArrayEquals(mappings.get(index).operator().asMatrix()[row],
                preview.getMappingResult().mappingsA().get(index).operator().asMatrix()[row],
                1.0e-8);
          }
        }
        preview.destroyPotentials();
        assertEquals(firstCoordinates.length / 81, mappings.size());
        var serialized = parseSymOpRecords(Files.readString(
            directory.resolve(first + ".simulation.properties")));
        assertEquals(mappings.size(), serialized.size());
        for (int index = 0; index < mappings.size(); index++) {
          var mapping = mappings.get(index);
          double[] source = coordinatesForAtoms(secondCoordinates, mapping.secondSelection());
          double[] destination = coordinatesForAtoms(firstCoordinates, mapping.firstSelection());
          double[] transformed = new double[source.length];
          SymOp.applyCartesianSymOp(source, transformed, serialized.get(index).symOp());
          double residual = calculateRmsd(destination, transformed);
          int molecule = (reverse ? mapping.firstSelection()[0]
              : mapping.secondSelection()[0]) % 54 / 27;
          if (mode == 0 && !referenceResiduals.containsKey(molecule)) {
            referenceResiduals.put(molecule, residual);
          }
          assertEquals("reverse=" + reverse + " mode=" + mode + " record=" + index,
              referenceResiduals.get(molecule), residual, 1.0e-5);
        }
        assertEquals(2, referenceResiduals.size());
        var inverseMappings = command.getMappingResult().mappingsB();
        for (var mapping : inverseMappings) {
          double[] source = coordinatesForAtoms(firstCoordinates, mapping.secondSelection());
          double[] transformed = new double[source.length];
          SymOp.applyCartesianSymOp(source, transformed, mapping.operator());
          double residual = calculateRmsd(
              coordinatesForAtoms(secondCoordinates, mapping.firstSelection()), transformed);
          int molecule = (reverse ? mapping.secondSelection()[0]
              : mapping.firstSelection()[0]) % 54 / 27;
          assertEquals(referenceResiduals.get(molecule), residual, 1.0e-5);
        }
        command.destroyPotentials();
      }
    }
  }

  private void copyRoyInput(String basename, Path destination) throws IOException {
    Files.copy(Path.of(getResourcePath(basename + ".xyz")), destination.resolve(basename + ".xyz"));
    Files.copy(Path.of(getResourcePath(basename + ".properties")),
        destination.resolve(basename + ".properties"));
    Path patch = destination.resolve("roy.patch");
    if (!Files.exists(patch)) {
      Files.copy(Path.of(getResourcePath("roy.patch")), patch);
    }
  }

  @Test
  public void testWriteMappingCellsRoundTrip() throws Exception {
    verifyWrittenMappingCells("QAXMEH12_YT04_2", "1,1,2", 8);
  }

  @Test
  public void testWriteYNMappingCellsRoundTrip() throws Exception {
    verifyWrittenMappingCells("ROY_YN", "2,2,1", 8);
  }

  @Test
  public void testAutomaticWriteMatchesPreview() throws Exception {
    Path directory = registerTemporaryDirectory();
    String first = "QAXMEH01_Y_2";
    String second = "ROY_YN";
    copyRoyInput(first, directory);
    copyRoyInput(second, directory);
    for (String name : new String[]{first, second}) {
      Files.writeString(directory.resolve(name + ".properties"),
          "\nvdw-cutoff 4.0\newald-cutoff 4.0\njava.version ffx-test-disk-version\n",
          java.nio.file.StandardOpenOption.APPEND);
    }
    String systemProperty = "superpose.test.jvm.property";
    String previousSystemProperty = System.getProperty(systemProperty);
    System.setProperty(systemProperty, "ffx-test-system-value");
    try {
      String[] args = {"--na", "1", "--ih", "--em",
          directory.resolve(first + ".xyz").toString(), directory.resolve(second + ".xyz").toString()};
      binding.setVariable("args", args);
      binding.setVariable("baseDir", directory.toFile());
      SuperposeCrystals preview = new SuperposeCrystals(binding).run();
      args[3] = "--emw";
      SuperposeCrystals written = new SuperposeCrystals(binding).run();
      algorithmsScript = written;
      assertArrayEquals(mappingReplicates(preview, "mappingReplicates1"),
          mappingReplicates(written, "mappingReplicates1"));
      assertArrayEquals(mappingReplicates(preview, "mappingReplicates2"),
          mappingReplicates(written, "mappingReplicates2"));
      assertEquals(preview.symOpsA.toString(), written.symOpsA.toString());
      Path xyz1 = directory.resolve(first + ".simulation.xyz");
      Path xyz2 = directory.resolve(second + ".simulation.xyz");
      double[] coordinates1 = readXYZCoordinates(xyz1.toString());
      double[] coordinates2 = readXYZCoordinates(xyz2.toString());
      assertEquals(coordinates1.length, coordinates2.length);
      var records = written.getMappingResult().mappingsB();
      assertEquals(records.size() * 81, coordinates1.length);
      for (int mate = 0; mate < records.size(); mate++) {
        double[] source = java.util.Arrays.copyOfRange(coordinates1, mate * 81, (mate + 1) * 81);
        double[] target = java.util.Arrays.copyOfRange(coordinates2, mate * 81, (mate + 1) * 81);
        double[] transformed = new double[81];
        SymOp.applyCartesianSymOp(source, transformed, records.get(mate).operator());
        assertEquals(written.runningStatistics.getMean(), calculateRmsd(target, transformed), 1e-6);
      }
      for (String name : new String[]{first, second}) {
        String text = Files.readString(directory.resolve(name + ".simulation.properties"));
        assertTrue(text.contains("vdw-cutoff 4.0"));
        assertTrue(text.contains("java.version ffx-test-disk-version"));
        assertFalse(text.contains(systemProperty));
        assertFalse(text.contains("ffx-test-system-value"));
        assertFalse(text.contains("java.vendor "));
        assertFalse(text.contains("java.home "));
        assertFalse(text.contains("user.home"));
        assertFalse(text.contains("user.dir"));
        assertFalse(text.contains("user.name "));
      }
    } finally {
      if (previousSystemProperty == null) {
        System.clearProperty(systemProperty);
      } else {
        System.setProperty(systemProperty, previousSystemProperty);
      }
    }
  }

  private void verifyWrittenMappingCells(String second, String secondVector, int moleculeCount)
      throws Exception {
    Path directory = registerTemporaryDirectory();
    String first = "QAXMEH01_Y_2";
    copyRoyInput(first, directory);
    copyRoyInput(second, directory);
    Path absolutePatch = directory.resolve("roy.patch").toAbsolutePath().normalize();
    Path secondProperties = directory.resolve(second + ".properties");
    String secondPropertiesText = Files.readString(secondProperties)
        .replace("patch roy.patch", "patch " + absolutePatch);
    Files.writeString(secondProperties, secondPropertiesText);
    List<String> translatedLines = Files.readAllLines(directory.resolve(first + ".xyz"));
    double latticeA = Double.parseDouble(translatedLines.get(1).trim().split("\\s+")[0]);
    for (int atom = 2; atom < translatedLines.size(); atom++) {
      String[] fields = translatedLines.get(atom).trim().split("\\s+");
      fields[2] = Double.toString(Double.parseDouble(fields[2]) + latticeA);
      translatedLines.set(atom, String.join(" ", fields));
    }
    Files.write(directory.resolve(first + ".xyz"), translatedLines);
    String[] args = {"--na", "1", "--ih", "--emw", "--em1", "2,1,1", "--em2", secondVector,
        directory.resolve(first + ".xyz").toString(), directory.resolve(second + ".xyz").toString()};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", directory.toFile());
    SuperposeCrystals command = new SuperposeCrystals(binding).run();
    algorithmsScript = command;
    Path xyz1 = directory.resolve(first + ".simulation.xyz");
    Path xyz2 = directory.resolve(second + ".simulation.xyz");
    double[] coordinates1 = readXYZCoordinates(xyz1.toString());
    double[] coordinates2 = readXYZCoordinates(xyz2.toString());
    assertEquals(moleculeCount * 81, coordinates1.length);
    assertEquals(moleculeCount * 81, coordinates2.length);
    for (boolean firstProperties : new boolean[]{true, false}) {
      Path properties = directory.resolve(
          (firstProperties ? first : second) + ".simulation.properties");
      String text = Files.readString(properties);
      assertTrue(text.contains("spacegroup P1"));
      List<String> patchLines = Files.readAllLines(properties).stream()
          .filter(line -> line.startsWith("patch ")).toList();
      assertEquals(List.of(firstProperties ? "patch roy.patch" : "patch " + absolutePatch),
          patchLines);
      var records = parseSymOpRecords(text);
      assertEquals(moleculeCount, records.size());
      for (int mate = 0; mate < records.size(); mate++) {
        double[] source = java.util.Arrays.copyOfRange(firstProperties ? coordinates2 : coordinates1,
            mate * 81, (mate + 1) * 81);
        double[] target = java.util.Arrays.copyOfRange(firstProperties ? coordinates1 : coordinates2,
            mate * 81, (mate + 1) * 81);
        double[] transformed = new double[81];
        SymOp.applyCartesianSymOp(source, transformed, records.get(mate).symOp());
        assertEquals(command.runningStatistics.getMean(), calculateRmsd(target, transformed), 1e-6);
      }
    }
    var loader = new ffx.potential.utils.PotentialsUtils();
    for (Path xyz : new Path[]{xyz1, xyz2}) {
      var assembly = loader.open(xyz.toString());
      try {
        assertEquals(moleculeCount * 27, assembly.getAtomArray().length);
        assertEquals(1, assembly.getCrystal().getUnitCell().getNumSymOps());
        assertTrue(assembly.getForceField().getBondTypes().size() > 0);
        String[] sourceCell = Files.readAllLines(directory.resolve(
            (xyz.equals(xyz1) ? first : second) + ".xyz")).get(1).trim().split("\\s+");
        String[] vector = (xyz.equals(xyz1) ? "2,1,1" : secondVector).split(",");
        Crystal cell = assembly.getCrystal().getUnitCell();
        double[] lengths = {cell.a, cell.b, cell.c};
        for (int axis = 0; axis < 3; axis++) {
          assertEquals(Double.parseDouble(sourceCell[axis]) * Integer.parseInt(vector[axis]),
              lengths[axis], 1e-8);
        }
      } finally {
        assembly.destroy();
      }
    }
    byte[] original = Files.readAllBytes(xyz1);
    new SuperposeCrystals(binding).run();
    assertArrayEquals(original, Files.readAllBytes(xyz1));
    assertTrue(Files.exists(directory.resolve(first + ".simulation_2.xyz")));
    assertTrue(Files.exists(directory.resolve(first + ".simulation_2.properties")));
  }

  @Test
  public void testNormalizedPreviewAndStructuredMappings() throws Exception {
    Path directory = registerTemporaryDirectory();
    String first = "QAXMEH01_Y_2";
    String second = "QAXMEH12_YT04_2";
    copyRoyInput(first, directory);
    copyRoyInput(second, directory);
    String[] args = {"--na", "1", "--ih", "--em", "--em1", "1,1,1", "--em2", "1,1,1",
        directory.resolve(first + ".xyz").toString(), directory.resolve(second + ".xyz").toString()};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", directory.toFile());
    SuperposeCrystals original = new SuperposeCrystals(binding).run();
    List<String> lines = Files.readAllLines(directory.resolve(first + ".xyz"));
    for (int atom = 2; atom < lines.size(); atom++) {
      String[] fields = lines.get(atom).trim().split("\\s+");
      fields[2] = Double.toString(Double.parseDouble(fields[2]) + 8.5001);
      lines.set(atom, String.join(" ", fields));
    }
    Files.write(directory.resolve(first + ".xyz"), lines);
    byte[] translatedInput = Files.readAllBytes(directory.resolve(first + ".xyz"));
    SuperposeCrystals translated = new SuperposeCrystals(binding).run();
    var before = original.getMappingResult();
    var after = translated.getMappingResult();
    assertEquals(4, after.mappingsA().size());
    assertEquals(4, after.mappingsB().size());
    for (int mate = 0; mate < 4; mate++) {
      for (int row = 0; row < 4; row++) {
        assertArrayEquals(before.mappingsA().get(mate).operator().asMatrix()[row],
            after.mappingsA().get(mate).operator().asMatrix()[row], 1e-7);
      }
    }
    assertArrayEquals(translatedInput, Files.readAllBytes(directory.resolve(first + ".xyz")));
    try (var files = Files.list(directory)) {
      assertEquals(5L, files.count());
    }
    assertThrows(UnsupportedOperationException.class, () -> after.mappingsA().clear());
    int[] selection = after.mappingsA().getFirst().firstSelection();
    selection[0] = -1;
    assertEquals(0, after.mappingsA().getFirst().firstSelection()[0]);
    var logged = parseSymOpRecords(translated.symOpsA.toString());
    for (int mate = 0; mate < 4; mate++) {
      for (int row = 0; row < 4; row++) {
        assertArrayEquals(logged.get(mate).symOp().asMatrix()[row],
            after.mappingsA().get(mate).operator().asMatrix()[row], 1e-8);
      }
    }
  }

  /**
   * Tests unequal space-group symmetry counts can be balanced by replication.
   */
  @Test
  public void testExpandMappingBalancesUnequalSymmetryCounts() throws IOException {
    String sourcePath = getResourcePath("QAXMEH01_Y_2.xyz");
    String destinationPath = getResourcePath("QAXMEH12_YT04_2.xyz");
    Path p1Directory = registerTemporaryDirectory();
    Path p1CoordinatePath = p1Directory.resolve("QAXMEH01_Y_P1.xyz");
    Files.copy(Path.of(sourcePath), p1CoordinatePath);
    String p1Properties = Files.readString(
        Path.of(getResourcePath("QAXMEH01_Y_2.properties")))
        .replace("spacegroup P21/n", "spacegroup P1");
    Files.writeString(p1Directory.resolve("QAXMEH01_Y_P1.properties"), p1Properties);
    Files.copy(Path.of(getResourcePath("roy.patch")), p1Directory.resolve("roy.patch"));

    String[] args = {"--na", "1", "--ps", "0.1", "--ih", "--pc", "2", "--em",
        "--em1", "4,1,1", "--em2", "1,1,1", p1CoordinatePath.toString(),
        destinationPath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", p1Directory.toFile());
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    double[] coordinates1 = readXYZCoordinates(p1CoordinatePath.toString());
    double[] coordinates2 = readXYZCoordinates(destinationPath);
    Crystal crystal1 = new Crystal(8.5001, 16.4130, 8.5371, 90.0, 91.7670, 90.0, "P1");
    Crystal crystal2 = new Crystal(8.2324, 11.8173, 12.3121, 90.0, 102.5050, 90.0, "P21/n");
    assertEquals(1, crystal1.getNumSymOps());
    assertEquals(4, crystal2.getNumSymOps());
    assertReplicatedMappingRmsds(superposeCrystals, coordinates1, coordinates2, crystal1,
        crystal2, new int[]{4, 1, 1}, new int[]{1, 1, 1}, 4);
  }

  /**
   * Tests expanded symmetry counts and replicated atom-index ranges are checked for overflow.
   */
  @Test
  public void testRejectOverflowingExpandedMappingCounts() {
    String firstPath = getResourcePath("QAXMEH01_Y_2.xyz");
    String secondPath = getResourcePath("QAXMEH12_YT04_2.xyz");
    String[] overflowingSymmetryCount = {"--em", "--em1", "536870912,1,1", "--em2",
        "536870912,1,1", firstPath, secondPath};
    assertThrows(IllegalArgumentException.class,
        () -> runCommand(overflowingSymmetryCount));

    String[] overflowingAtomIndices = {"--em", "--em1", "100000000,1,1", "--em2",
        "100000000,1,1", firstPath, secondPath};
    assertThrows(IllegalArgumentException.class,
        () -> runCommand(overflowingAtomIndices));
  }

  private static int[] mappingReplicates(SuperposeCrystals command, String fieldName)
      throws ReflectiveOperationException {
    Field field = SuperposeCrystals.class.getDeclaredField(fieldName);
    field.setAccessible(true);
    return (int[]) field.get(command);
  }

  private static Double alchemicalDistanceCutoff(SuperposeCrystals command)
      throws ReflectiveOperationException {
    Field field = SuperposeCrystals.class.getDeclaredField("alchemicalDistanceCutoff");
    field.setAccessible(true);
    return (Double) field.get(command);
  }

  private static SuperposeCrystals parseCommand(String[] args) {
    SuperposeCrystals command = new SuperposeCrystals();
    command.binding.setVariable("args", args);
    assertTrue(command.init());
    return command;
  }

  private SuperposeCrystals runCommand(String[] args) {
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());
    return new SuperposeCrystals(binding).run();
  }

  private SuperposeCrystals runCommand(String[] args, Path directory) {
    binding.setVariable("args", args);
    binding.setVariable("baseDir", directory.toFile());
    return new SuperposeCrystals(binding).run();
  }

  /**
   * Tests mate mapping rejects crystals with different numbers of space-group operators.
   */
  @Test(expected = IllegalArgumentException.class)
  public void testExpandMateMappingRejectsDifferentSymmetryCounts() {
    String[] args = {"--na", "1", "--em", "--em1", "1,1,1", "--em2", "1,1,1",
        getResourcePath("CBZ01_P1.xyz"),
        getResourcePath("QAXMEH01_Y.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    new SuperposeCrystals(binding).run();
  }

  private static List<SymOpRecord> parseSymOpRecords(String output) {
    List<SymOpRecord> records = new ArrayList<>();
    String[] lines = output.split("\\R");
    for (int lineIndex = 0; lineIndex < lines.length; lineIndex++) {
      String[] fields = lines[lineIndex].trim().replaceFirst("^symop\\s+", "").split("\\s+");
      if (fields.length < 3 || !isAtomRange(fields[0]) || !isAtomRange(fields[1])) {
        continue;
      }
      List<String> matrixValues = new ArrayList<>();
      for (int fieldIndex = 2; fieldIndex < fields.length; fieldIndex++) {
        if (isDouble(fields[fieldIndex])) {
          matrixValues.add(fields[fieldIndex]);
        }
      }
      while (matrixValues.size() < 12 && lineIndex + 1 < lines.length) {
        String[] matrixLine = lines[++lineIndex].trim().split("\\s+");
        for (String value : matrixLine) {
          if (isDouble(value)) {
            matrixValues.add(value);
          }
        }
      }
      assertEquals("Expected 12 matrix values for emitted symop", 12, matrixValues.size());
      records.add(new SymOpRecord(fields[0], fields[1],
          SymOp.parse(String.join(" ", matrixValues))));
    }
    return records;
  }

  private static boolean isAtomRange(String field) {
    return field.matches("\\d+(?:-\\d+)?(?:,\\d+(?:-\\d+)?)*");
  }

  private static boolean isDouble(String field) {
    try {
      Double.parseDouble(field);
      return true;
    } catch (NumberFormatException ignored) {
      return false;
    }
  }

  private static double[] readXYZCoordinates(String xyzPath) throws IOException {
    List<String> lines = Files.readAllLines(Path.of(xyzPath));
    int atomCount = Integer.parseInt(lines.get(0).trim().split("\\s+")[0]);
    double[] coordinates = new double[atomCount * 3];
    for (int atom = 0; atom < atomCount; atom++) {
      String[] fields = lines.get(atom + 2).trim().split("\\s+");
      for (int dimension = 0; dimension < 3; dimension++) {
        coordinates[atom * 3 + dimension] = Double.parseDouble(fields[dimension + 2]);
      }
    }
    return coordinates;
  }

  private static double calculateRmsd(double[] coordinates1, double[] coordinates2) {
    double sumSquaredDistance = 0.0;
    for (int i = 0; i < coordinates1.length; i++) {
      double difference = coordinates1[i] - coordinates2[i];
      sumSquaredDistance += difference * difference;
    }
    return Math.sqrt(sumSquaredDistance / (coordinates1.length / 3));
  }

  private record SymOpRecord(String baseRange, String targetRange, SymOp symOp) {}

  /**
   * Tests that the single-AU separation report uses coordinates from the minimum-RMSD fit.
   */
  @Test
  public void testSingleAUSymmetryReportMatchesRmsd() {
    String[] args = {"--na", "1", "--ps", "0.0", getResourcePath("QAXMEH01_Y.xyz"),
        getResourcePath("QAXMEH12_YT04.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    Logger logger = Logger.getLogger(ProgressiveAlignmentOfCrystals.class.getName());
    CapturedLogs<SuperposeCrystals> capturedLogs = captureLogMessages(logger, Level.INFO,
        () -> new SuperposeCrystals(binding).run());
    SuperposeCrystals superposeCrystals = capturedLogs.result();
    List<String> messages = capturedLogs.messages();
    algorithmsScript = superposeCrystals;

    List<List<Double>> separationGroups = new ArrayList<>();
    for (String message : messages) {
      List<Double> separations = null;
      for (String line : message.split("\\R")) {
        if (line.contains("Atom Separation")) {
          separations = new ArrayList<>();
          separationGroups.add(separations);
        } else if (separations != null) {
          String[] fields = line.trim().split("\\s+");
          if (fields.length == 3 && fields[0].matches("\\d+")
              && fields[1].matches("\\d+") && fields[2].matches("\\d+\\.\\d+")) {
            separations.add(Double.parseDouble(fields[2]));
          }
        }
      }
    }

    assertEquals(1, superposeCrystals.runningStatistics.getCount());
    assertTrue("Expected atom separations in the symmetry report", !separationGroups.isEmpty());
    double reportMinimumRmsd = Double.MAX_VALUE;
    for (List<Double> separations : separationGroups) {
      assertTrue("Expected distances for each symmetry pair", !separations.isEmpty());
      double sumSquaredSeparation = 0.0;
      for (double separation : separations) {
        sumSquaredSeparation += separation * separation;
      }
      reportMinimumRmsd = Math.min(reportMinimumRmsd,
          Math.sqrt(sumSquaredSeparation / separations.size()));
    }
    assertEquals("Minimum separation-report RMSD across symmetry pairs",
        superposeCrystals.runningStatistics.getMean(), reportMinimumRmsd, 1.0e-5);
  }

  /**
   * Tests that automatic symmetry groups retain every atom exactly once for the ROY structures.
   */
  @Test
  public void testRoyAutoSymGenerationRetainsAllAtoms() {
    String[] args = {"--na", "1", "--as", getResourcePath("QAXMEH01_Y.xyz"),
        getResourcePath("QAXMEH12_YT04.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    Logger logger = Logger.getLogger(FFXCommand.class.getName());
    CapturedLogs<SuperposeCrystals> capturedLogs = captureLogMessages(logger, Level.FINE,
        () -> new SuperposeCrystals(binding).run());
    algorithmsScript = capturedLogs.result();

    int[] atomOccurrences = new int[28];
    for (String message : capturedLogs.messages()) {
      for (String line : message.split("\\R")) {
        int groupStart = line.indexOf("New Group:");
        if (groupStart < 0) {
          continue;
        }
        String[] indices = line.substring(groupStart + "New Group:".length()).split(",");
        for (String index : indices) {
          if (!index.isBlank()) {
            int atomIndex = Integer.parseInt(index.trim());
            assertTrue("Unexpected atom index " + atomIndex,
                atomIndex > 0 && atomIndex < atomOccurrences.length);
            atomOccurrences[atomIndex]++;
          }
        }
      }
    }

    assertTrue("The ROY automatic-symmetry group report should include atom 6",
        atomOccurrences[6] > 0);
    for (int atomIndex = 1; atomIndex < atomOccurrences.length; atomIndex++) {
      assertEquals("Atom " + atomIndex + " must belong to exactly one group",
          1, atomOccurrences[atomIndex]);
    }
  }

  private record CapturedLogs<T>(T result, List<String> messages) {}

  private static <T> CapturedLogs<T> captureLogMessages(Logger logger, Level requestedLevel,
      Supplier<T> command) {
    synchronized (logger) {
      Level originalLevel = logger.getLevel();
      Level originalEffectiveLevel = configuredLevel(logger);
      boolean originalUseParentHandlers = logger.getUseParentHandlers();
      Handler[] originalHandlers = logger.getHandlers();
      List<Handler> outputHandlers = outputHandlers(logger);
      Map<Handler, Level> originalHandlerLevels = new HashMap<>();
      List<String> messages = new ArrayList<>();
      Level captureLevel = originalEffectiveLevel.intValue() < requestedLevel.intValue()
          ? originalEffectiveLevel : requestedLevel;

      Handler captureHandler = new Handler() {
        {
          setLevel(captureLevel);
        }

        @Override
        public void publish(LogRecord record) {
          if (isLoggable(record)) {
            messages.add(record.getMessage());
            if (originalEffectiveLevel.intValue() != Level.OFF.intValue()
                && record.getLevel().intValue() >= originalEffectiveLevel.intValue()) {
              for (Handler outputHandler : outputHandlers) {
                outputHandler.publish(record);
              }
            }
          }
        }

        @Override
        public void flush() {}

        @Override
        public void close() {}
      };

      try {
        if (System.getProperty("ffx.log.level") != null) {
          for (Handler handler : outputHandlers) {
            if (!originalHandlerLevels.containsKey(handler)) {
              Level handlerLevel = handler.getLevel();
              originalHandlerLevels.put(handler, handlerLevel);
              if (handlerLevel.intValue() > originalEffectiveLevel.intValue()) {
                handler.setLevel(originalEffectiveLevel);
              }
            }
          }
        }
        for (Handler handler : originalHandlers) {
          logger.removeHandler(handler);
        }
        logger.setUseParentHandlers(false);
        logger.setLevel(captureLevel);
        logger.addHandler(captureHandler);
        T result = command.get();
        return new CapturedLogs<>(result, messages);
      } finally {
        for (Handler handler : logger.getHandlers()) {
          logger.removeHandler(handler);
        }
        for (Handler handler : originalHandlers) {
          logger.addHandler(handler);
        }
        logger.setLevel(originalLevel);
        logger.setUseParentHandlers(originalUseParentHandlers);
        for (Map.Entry<Handler, Level> entry : originalHandlerLevels.entrySet()) {
          entry.getKey().setLevel(entry.getValue());
        }
      }
    }
  }

  private static Level effectiveLevel(Logger logger) {
    for (Logger current = logger; current != null; current = current.getParent()) {
      Level level = current.getLevel();
      if (level != null) {
        return level;
      }
    }
    return Level.INFO;
  }

  private static Level configuredLevel(Logger logger) {
    String configuredLevel = System.getProperty("ffx.log.level");
    if (configuredLevel != null) {
      try {
        return Level.parse(configuredLevel.trim().toUpperCase(Locale.ROOT));
      } catch (IllegalArgumentException ignored) {
        // Fall back to the configured JUL logger level.
      }
    }
    return effectiveLevel(logger);
  }

  private static List<Handler> outputHandlers(Logger logger) {
    List<Handler> handlers = new ArrayList<>();
    for (Logger current = logger; current != null; current = current.getParent()) {
      for (Handler handler : current.getHandlers()) {
        handlers.add(handler);
      }
      if (!current.getUseParentHandlers()) {
        break;
      }
    }
    return handlers;
  }

  /**
   * Tests the SuperposeCrystals script alchemical atoms functionality.
   */
  @Test
  public void testBaseAverageSuperposeCrystalsAlchemicalAtoms() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"--na", "1", "--ps", "1.0", "--ac", "4,7,9,11,13,15,17,19,21,23,25,27",
        getResourcePath("ZEYBIO01.xyz_amoebax"),
        getResourcePath("ZEYBIO04_zero.xyz_amoebax")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(1, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.
    assertEquals(0.14180274, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.14180274, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Tests the SuperposeCrystals script on long molecule (potential issue with inflation factor).
   */
  @Test
  public void testSuperposeCrystalsLongMolecule() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {getResourcePath("dameda.arc")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    assertEquals(3, superposeCrystals.runningStatistics.getCount());
    // Mean RMSD for 6 comparisons.

    assertEquals(0.200420, superposeCrystals.runningStatistics.getMean(), TOLERANCE);
    assertEquals(0.601259, superposeCrystals.runningStatistics.getMax(), TOLERANCE);
  }

  /**
   * Test the automatic symmetry operator generation.
   */
  @Test
  public void testAutoSymGeneration() {

    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"--na", "1", "--as","--ih", "--mw", getResourcePath("2olx.xyz_xtal"), getResourcePath("2onx.xyz_xtal")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals superposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = superposeCrystals;

    // Mean RMSD for 1 comparison.
    assertEquals(1, superposeCrystals.runningStatistics.getCount());

    // Only checks last of final groups RMSD_1 and could change if final group order is different... ultimately not helpful.
    assertEquals(0.028228, superposeCrystals.runningStatistics.getMean(), TOLERANCE);

    // Check generated symmetry operators are the correct length. This ONLY checks lengths... better than nothing?
    assertEquals(1736, superposeCrystals.symOpsA.length());
    assertEquals(1737, superposeCrystals.symOpsB.length());
  }

  @Test
  public void testSuperposeCrystalsHelp() {
    // Set up the input arguments for the SuperposeCrystals script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Construct and evaluate the SuperposeCrystals script.
    SuperposeCrystals SuperposeCrystals = new SuperposeCrystals(binding).run();
    algorithmsScript = SuperposeCrystals;
  }
}

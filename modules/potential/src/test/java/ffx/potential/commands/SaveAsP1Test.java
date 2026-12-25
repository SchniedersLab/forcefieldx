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
package ffx.potential.commands;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.crystal.Crystal;
import ffx.potential.MolecularAssembly;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import ffx.potential.utils.PropertyFileWriter;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.TreeSet;
import org.junit.Test;

/**
 * Test the SaveAsP1 script.
 * <p>
 * Without {@code -o} the output is versioned the Tinker way ({@code molecule.xyz_2}) and no property
 * file is written, because every version shares the original property file. With {@code -o <stem>} a
 * new {@code <stem>.xyz} and {@code <stem>.properties} (source properties with space group P1) are
 * written, and nothing existing is overwritten.
 */
public class SaveAsP1Test extends PotentialTest {

  private static final String NAME = "1n7s.P212121";

  /** Copy the P212121 fixture (xyz and key) to a temporary directory and return the xyz. */
  private Path stage() throws IOException {
    Path directory = registerTemporaryDirectory();
    for (String extension : new String[] {".xyz", ".key"}) {
      Files.copy(Path.of(getResourcePath(NAME + extension)), directory.resolve(NAME + extension));
    }
    binding.setVariable("baseDir", directory.toFile());
    return directory;
  }

  private static TreeSet<String> names(Path directory) throws IOException {
    try (var stream = Files.list(directory)) {
      TreeSet<String> names = new TreeSet<>();
      stream.forEach(path -> names.add(path.getFileName().toString()));
      return names;
    }
  }

  @Test
  public void testDefaultNameIsVersionedAndWritesNoPropertyFile() throws IOException {
    Path directory = stage();
    binding.setVariable("args", new String[] {directory.resolve(NAME + ".xyz").toString()});
    potentialScript = new SaveAsP1(binding).run();
    // Example 1: molecule.xyz -> molecule.xyz_2; the existing .key is the only property file.
    assertEquals(new TreeSet<>(List.of(NAME + ".xyz", NAME + ".xyz_2", NAME + ".key")), names(directory));
  }

  @Test
  public void testNamedOutputWritesP1StructureAndProperties() throws IOException {
    Path directory = stage();
    String source = directory.resolve(NAME + ".xyz").toString();
    binding.setVariable("args", new String[] {"-o", "molecule.P1", source});
    potentialScript = new SaveAsP1(binding).run();
    // Example 2: molecule.xyz -o molecule.P1 -> molecule.P1.xyz and molecule.P1.properties.
    assertEquals(new TreeSet<>(List.of(NAME + ".xyz", NAME + ".key", "molecule.P1.xyz",
        "molecule.P1.properties")), names(directory));

    List<String> original = Files.readAllLines(directory.resolve(NAME + ".key"));
    List<String> properties = Files.readAllLines(directory.resolve("molecule.P1.properties"));
    assertTrue(properties.get(0).startsWith("# Generated by SaveAsP1"));
    assertEquals("spacegroup P1", properties.get(properties.size() - 1));
    assertFalse("The source space group is replaced",
        properties.stream().anyMatch(line -> !line.startsWith("#") && line.contains("P212121")));
    for (String line : original) {
      if (!line.startsWith("spacegroup")) {
        assertTrue("Carried over: " + line, properties.contains(line));
      }
    }
    // The original files are untouched.
    assertTrue(Files.readAllLines(directory.resolve(NAME + ".key")).contains("spacegroup P212121"));

    // The new structure opens on its own as a P1 crystal with the same cell and four copies.
    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly original1 = utils.open(directory.resolve(NAME + ".xyz").toFile());
    MolecularAssembly p1 = utils.open(directory.resolve("molecule.P1.xyz").toFile());
    assertNotNull(p1);
    Crystal crystal = p1.getCrystal().getUnitCell();
    assertEquals("P1", crystal.spaceGroup.shortName);
    assertEquals(4 * original1.getAtomArray().length, p1.getAtomArray().length);
    assertEquals(original1.getCrystal().getUnitCell().a, crystal.a, 1.0e-6);
  }

  @Test
  public void testNamedOutputNeverOverwritesOrShadowsExistingFiles() throws IOException {
    Path directory = stage();
    String source = directory.resolve(NAME + ".xyz").toString();
    for (String existing : new String[] {"clash.xyz", "clash.properties", "clash.prop", "clash.key"}) {
      Path path = directory.resolve(existing);
      Files.writeString(path, "keep\n");
      binding.setVariable("args", new String[] {"-o", "clash", source});
      assertThrows(existing, IllegalArgumentException.class, () -> new SaveAsP1(binding).run());
      assertEquals("keep\n", Files.readString(path));
      assertFalse("No partial output", directory.resolve("clash.P1.xyz").toFile().exists());
      Files.delete(path);
      assertEquals(new TreeSet<>(List.of(NAME + ".xyz", NAME + ".key")), names(directory));
    }
  }

  @Test
  public void testNamedOutputAcceptsExtensionAndReplicates() throws IOException {
    Path directory = stage();
    String source = directory.resolve(NAME + ".xyz").toString();
    binding.setVariable("args", new String[] {"-o", "rep.xyz", "--lmn", "2,1,1", source});
    potentialScript = new SaveAsP1(binding).run();
    assertTrue(names(directory).containsAll(List.of("rep.xyz", "rep.properties")));
    List<String> properties = Files.readAllLines(directory.resolve("rep.properties"));
    assertFalse("Replicated cells must not keep the original cell keys",
        properties.stream().anyMatch(line -> line.trim().startsWith("a-axis")));
    PotentialsUtils utils = new PotentialsUtils();
    double a = utils.open(directory.resolve(NAME + ".xyz").toFile()).getCrystal().getUnitCell().a;
    MolecularAssembly replicated = utils.open(directory.resolve("rep.xyz").toFile());
    assertEquals(2.0 * a, replicated.getCrystal().getUnitCell().a, 1.0e-6);
    assertEquals("P1", replicated.getCrystal().getUnitCell().spaceGroup.shortName);
  }

  @Test
  public void testPropertyLinesReplaceTheSpaceGroupOnly() {
    List<String> source = Arrays.asList("# comment", "forcefield amoeba", "SpaceGroup = P21/c",
        "a-axis 10.0", "ALPHA: 90", "patch roy.patch", "", "mlp-interactions asu");
    assertArrayEquals(new String[] {"# h", "# comment", "forcefield amoeba", "a-axis 10.0", "ALPHA: 90",
        "patch roy.patch", "", "mlp-interactions asu", "spacegroup P1"},
        SaveAsP1.p1PropertyLines(PropertyFileWriter.parse(source), "# h", false).toArray());
    assertArrayEquals(new String[] {"# h", "# comment", "forcefield amoeba", "patch roy.patch", "",
        "mlp-interactions asu", "spacegroup P1"},
        SaveAsP1.p1PropertyLines(PropertyFileWriter.parse(source), "# h", true).toArray());
    assertArrayEquals(new String[] {"# h", "spacegroup P1"},
        SaveAsP1.p1PropertyLines(List.of(), "# h", false).toArray());
  }

  @Test
  public void testPropertyLinesKeepSymOpAndDropContinuedSpaceGroup() {
    List<String> source = Arrays.asList("symop 1-4 1-4 1 0 0 0 1 0 0 0 1 0 0 0\\",
        "     5-8 5-8 1 0 0 0 1 0 0 0 1 0 0 0", "spacegroup \\", "  P21/c", "parameters amoeba.prm");
    assertArrayEquals(new String[] {"# h", source.get(0), source.get(1), "parameters amoeba.prm",
        "spacegroup P1"},
        SaveAsP1.p1PropertyLines(PropertyFileWriter.parse(source), "# h", true).toArray());
  }

  @Test
  public void testSaveAsP1() {
    // Set-up the input arguments for the SaveAsP1 script.
    String filepath = getResourcePath("1n7s.P212121.xyz");
    String[] args = {filepath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the SaveAsP1 script.
    SaveAsP1 saveAsP1 = new SaveAsP1(binding).run();
    potentialScript = saveAsP1;
  }

  @Test
  public void testSaveAsP1Help() {
    // Set-up the input arguments for the SaveAsP1 script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Construct and evaluate the SaveAsP1 script.
    SaveAsP1 saveAsP1 = new SaveAsP1(binding).run();
    potentialScript = saveAsP1;
  }
}

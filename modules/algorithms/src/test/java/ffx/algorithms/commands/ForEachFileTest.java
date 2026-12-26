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

import ffx.algorithms.cli.AlgorithmsCommand;
import ffx.numerics.Potential;
import java.io.File;
import java.io.IOException;
import java.lang.reflect.Proxy;
import java.util.List;
import java.util.TreeSet;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

/**
 * Tests for the file selection of {@link ForEachFile}: regular expressions are matched against the
 * whole file name, recursion is limited by level, and an exclusion expression removes matches.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ForEachFileTest {

  @Rule public TemporaryFolder folder = new TemporaryFolder();

  private TreeSet<String> names(List<File> files) {
    TreeSet<String> names = new TreeSet<>();
    for (File file : files) {
      names.add(folder.getRoot().toPath().relativize(file.toPath().toAbsolutePath().normalize()).toString());
    }
    return names;
  }

  private void create(String... paths) throws IOException {
    for (String path : paths) {
      File file = new File(folder.getRoot(), path);
      file.getParentFile().mkdirs();
      assertEquals(true, file.createNewFile());
    }
  }

  @Test
  public void testExcludeP1AndTemplates() throws IOException {
    create("roy.vacuum.xyz", "O22/O22.xyz", "O22/O22.P1.xyz", "O22/O22.xyz_2", "Y/Y.xyz", "Y/Y.P1.xyz",
        "Y/deep/dir/Z.xyz");
    File root = folder.getRoot();

    // Everything ending in .xyz, to two directory levels (Z.xyz is three levels down and is not reached).
    assertEquals(new TreeSet<>(List.of("roy.vacuum.xyz", "O22/O22.xyz", "O22/O22.P1.xyz", "Y/Y.xyz",
            "Y/Y.P1.xyz")), names(ForEachFile.select(root, 2, ".*\\.xyz", "")));

    // Only the P1 files.
    assertEquals(new TreeSet<>(List.of("O22/O22.P1.xyz", "Y/Y.P1.xyz")),
        names(ForEachFile.select(root, 2, ".*\\.P1\\.xyz", "")));

    // Exclude the P1 files with --exclude and with a negative look-ahead: same result.
    TreeSet<String> native1 = new TreeSet<>(List.of("roy.vacuum.xyz", "O22/O22.xyz", "Y/Y.xyz"));
    assertEquals(native1, names(ForEachFile.select(root, 2, ".*\\.xyz", ".*\\.P1\\..*")));
    assertEquals(native1, names(ForEachFile.select(root, 2, "(?!.*\\.P1\\.).*\\.xyz", "")));

    // Exclude the template as well, and include minimized versions.
    assertEquals(new TreeSet<>(List.of("O22/O22.xyz", "O22/O22.xyz_2", "Y/Y.xyz")),
        names(ForEachFile.select(root, 2, ".*\\.xyz(_\\d+)?", "roy\\..*|.*\\.P1\\..*")));
  }

  /** Level 0 is only the files in the directory itself; each further level adds one directory depth. */
  @Test
  public void testRecursionLevels() throws IOException {
    create("roy.vacuum.xyz", "O22/O22.xyz", "Y/Y.xyz", "Y/deep/Y.deep.xyz", "Y/deep/dir/Z.xyz");
    File root = folder.getRoot();

    assertEquals(new TreeSet<>(List.of("roy.vacuum.xyz")), names(ForEachFile.select(root, 0, ".*\\.xyz", "")));
    assertEquals(new TreeSet<>(List.of("roy.vacuum.xyz", "O22/O22.xyz", "Y/Y.xyz")),
        names(ForEachFile.select(root, 1, ".*\\.xyz", "")));
    assertEquals(new TreeSet<>(List.of("roy.vacuum.xyz", "O22/O22.xyz", "Y/Y.xyz", "Y/deep/Y.deep.xyz")),
        names(ForEachFile.select(root, 2, ".*\\.xyz", "")));
    assertEquals(5, ForEachFile.select(root, 3, ".*\\.xyz", "").size());

    // A negative level behaves like 0.
    assertEquals(new TreeSet<>(List.of("roy.vacuum.xyz")), names(ForEachFile.select(root, -1, ".*\\.xyz", "")));
  }

  @Test
  public void testCsvOutput() throws IOException {
    java.util.Map<String, Object> first = new java.util.LinkedHashMap<>();
    first.put("Energy (kcal/mol)", -12.5);
    java.util.Map<String, Object> second = new java.util.LinkedHashMap<>();
    second.put("Energy (kcal/mol)", 3.0);
    second.put("Note", "a,b \"c\"");
    File csv = new File(folder.getRoot(), "out.csv");
    ForEachFile.writeCsv(csv.toPath(), List.of(
        new ForEachFile.ResultRow("/z/B.xyz", "ok", second),
        new ForEachFile.ResultRow("/z/C.xyz", "failed", java.util.Map.of()),
        new ForEachFile.ResultRow("/z/A.xyz", "ok", first)));
    assertEquals(List.of("File,Status,Energy (kcal/mol),Note", "/z/A.xyz,ok,-12.5,",
        "/z/B.xyz,ok,3.0,\"a,b \"\"c\"\"\"", "/z/C.xyz,failed,,"),
        java.nio.file.Files.readAllLines(csv.toPath()));
    // Never overwrites.
    org.junit.Assert.assertThrows(IOException.class,
        () -> ForEachFile.writeCsv(csv.toPath(), List.of()));
  }

  @Test
  public void testCsvPathPerRank() {
    assertEquals("a/out.csv", ForEachFile.csvPathForRank("a/out.csv", 1, 0).toString());
    assertEquals("a/out.2.csv", ForEachFile.csvPathForRank("a/out.csv", 4, 2).toString());
    assertEquals("out.2", ForEachFile.csvPathForRank("out", 4, 2).toString());
    assertEquals("a.b/out.1", ForEachFile.csvPathForRank("a.b/out", 4, 1).toString());
  }

  /** A Potential that only counts calls to destroy (all other methods are unsupported). */
  private static Potential countingPotential(int[] destroyed, boolean fail) {
    return (Potential) Proxy.newProxyInstance(Potential.class.getClassLoader(), new Class<?>[] {Potential.class},
        (proxy, method, args) -> {
          switch (method.getName()) {
            case "destroy":
              destroyed[0]++;
              if (fail) {
                throw new IllegalStateException("destroy failed");
              }
              return true;
            case "toString":
              return "countingPotential";
            case "hashCode":
              return System.identityHashCode(proxy);
            case "equals":
              return proxy == args[0];
            default:
              throw new UnsupportedOperationException(method.getName());
          }
        });
  }

  private static AlgorithmsCommand commandWith(Potential potential) {
    return new AlgorithmsCommand(new String[0]) {
      @Override
      public List<Potential> getPotentials() {
        return List.of(potential);
      }
    };
  }

  /**
   * The potentials of each command run by ForEachFile (and so any machine learning model on the GPU)
   * are destroyed once the command is finished, and a failure to do so never stops the loop.
   */
  @Test
  public void testReleasePotentials() {
    int[] destroyed = {0};
    ForEachFile.releasePotentials(commandWith(countingPotential(destroyed, false)));
    assertEquals(1, destroyed[0]);

    // A command that could not be created, and a potential that fails to be destroyed, are tolerated.
    ForEachFile.releasePotentials(null);
    ForEachFile.releasePotentials(commandWith(countingPotential(destroyed, true)));
    assertEquals(2, destroyed[0]);
  }
}

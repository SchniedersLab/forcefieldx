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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.cli.AlgorithmsCommand;
import ffx.numerics.Potential;
import java.io.File;
import java.io.IOException;
import java.lang.reflect.Proxy;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

/**
 * Tests for {@link ForEachFile}. File selection: regular expressions are matched against the whole file
 * name, recursion is limited by level, and an exclusion expression removes matches. Results: the CSV
 * file, the partial files of each process, and the release of potentials after each command.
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
    Map<String, Object> first = new LinkedHashMap<>();
    first.put("Energy (kcal/mol)", -12.5);
    Map<String, Object> second = new LinkedHashMap<>();
    second.put("Energy (kcal/mol)", 3.0);
    second.put("Note", "a,b \"c\"");
    File csv = new File(folder.getRoot(), "out.csv");
    ForEachFile.writeCsv(csv.toPath(), List.of(
        new ForEachFile.ResultRow("/z/B.xyz", "ok", second),
        new ForEachFile.ResultRow("/z/C.xyz", "failed", Map.of()),
        new ForEachFile.ResultRow("/z/A.xyz", "ok", first)));
    assertEquals(List.of("File,Status,Energy (kcal/mol),Note", "/z/A.xyz,ok,-12.5,",
        "/z/B.xyz,ok,3.0,\"a,b \"\"c\"\"\"", "/z/C.xyz,failed,,"),
        Files.readAllLines(csv.toPath()));
    // Never overwrites.
    org.junit.Assert.assertThrows(IOException.class,
        () -> ForEachFile.writeCsv(csv.toPath(), List.of()));
  }

  @Test
  public void testPartialCsvPath() {
    assertEquals("a/out.0.partial.csv", ForEachFile.partialCsvPath("a/out.csv", 0).toString());
    assertEquals("a/out.P1.12.partial.csv", ForEachFile.partialCsvPath("a/out.P1.csv", 12).toString());
    assertEquals("out.2.partial", ForEachFile.partialCsvPath("out", 2).toString());
    assertEquals("a.b/out.1.partial", ForEachFile.partialCsvPath("a.b/out", 1).toString());
  }

  /** The partial file is replaced after every file, and leaves no temporary file behind. */
  @Test
  public void testPartialCsvIsReplaced() throws IOException {
    Path partial = folder.getRoot().toPath().resolve("out.0.partial.csv");
    ForEachFile.ResultRow failed = new ForEachFile.ResultRow("/z/B.xyz", "failed", Map.of());
    ForEachFile.replaceCsv(partial, List.of(failed));
    assertEquals(List.of("File,Status", "/z/B.xyz,failed"), Files.readAllLines(partial));
    // The columns are only known once a command has succeeded.
    ForEachFile.replaceCsv(partial, List.of(failed, new ForEachFile.ResultRow("/z/A.xyz", "ok", Map.of("E", 1.5))));
    assertEquals(List.of("File,Status,E", "/z/A.xyz,ok,1.5", "/z/B.xyz,failed,"), Files.readAllLines(partial));
    assertArrayEquals(new String[] {"out.0.partial.csv"}, folder.getRoot().list());
  }

  /** Rows that are sent to another process give the same CSV file as rows that are not. */
  @Test
  public void testRowsFromSeveralProcesses() throws IOException {
    Map<String, Object> first = new LinkedHashMap<>();
    first.put("Energy (kcal/mol)", -2952136.8745261254);
    first.put("Converged", true);
    first.put("Note", null);
    Map<String, Object> second = new LinkedHashMap<>();
    second.put("Energy (kcal/mol)", 1.0e-7);
    second.put("Note", "a,b \"c\"");
    List<ForEachFile.ResultRow> rank0 = List.of(new ForEachFile.ResultRow("/z/C.xyz", "ok", second));
    List<ForEachFile.ResultRow> rank1 = List.of();
    List<ForEachFile.ResultRow> rank2 = List.of(new ForEachFile.ResultRow("/z/B.xyz", "failed", Map.of()),
        new ForEachFile.ResultRow("/z/A.xyz", "ok", first));

    List<ForEachFile.ResultRow> direct = new ArrayList<>();
    List<ForEachFile.ResultRow> sent = new ArrayList<>();
    for (List<ForEachFile.ResultRow> rows : List.of(rank0, rank1, rank2)) {
      direct.addAll(rows);
      sent.addAll(ForEachFile.decode(ForEachFile.encode(rows)));
    }
    Path expected = folder.getRoot().toPath().resolve("direct.csv");
    Path actual = folder.getRoot().toPath().resolve("sent.csv");
    ForEachFile.writeCsv(expected, direct);
    ForEachFile.writeCsv(actual, sent);
    assertEquals(List.of("File,Status,Energy (kcal/mol),Converged,Note",
        "/z/A.xyz,ok,-2952136.8745261254,true,", "/z/B.xyz,failed,,,",
        "/z/C.xyz,ok,1.0E-7,,\"a,b \"\"c\"\"\""), Files.readAllLines(expected));
    assertEquals(Files.readAllLines(expected), Files.readAllLines(actual));
  }

  /** Results of an earlier run, complete or partial, are never overwritten. */
  @Test
  public void testCsvProblem() throws IOException {
    String csv = new File(folder.getRoot(), "out.csv").getPath();
    // Files of other runs do not matter.
    create("out.0.csv", "other.0.partial.csv", "out.P1.0.partial.csv", "out.0.partial.csv.tmp");
    assertEquals("", ForEachFile.csvProblem(csv));

    // Rank 7 is found even if this run has fewer processes.
    create("out.7.partial.csv");
    String partial = ForEachFile.csvProblem(csv);
    assertTrue(partial, partial.contains("out.7.partial.csv"));
    assertFalse(partial, partial.contains("out.P1"));

    create("out.csv");
    assertTrue(ForEachFile.csvProblem(csv).contains("will not overwrite"));

    String missing = new File(folder.getRoot(), "missing/out.csv").getPath();
    assertTrue(ForEachFile.csvProblem(missing).contains("cannot be created"));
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

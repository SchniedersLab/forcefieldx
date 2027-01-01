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

import edu.rit.mp.buf.ObjectItemBuf;
import edu.rit.pj.Comm;
import edu.rit.pj.IntegerSchedule;
import edu.rit.pj.WorkerIntegerForLoop;
import edu.rit.pj.WorkerRegion;
import edu.rit.pj.WorkerTeam;
import edu.rit.pj.cluster.JobBackend;
import ffx.algorithms.cli.AlgorithmsCommand;
import ffx.numerics.Potential;
import ffx.potential.Utilities;
import ffx.potential.cli.PotentialCommand;
import ffx.utilities.FFXCommand;
import ffx.utilities.FFXBinding;
import ffx.utilities.FileUtils;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;
import picocli.CommandLine.Unmatched;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.Queue;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import static java.lang.String.format;
import static org.apache.commons.io.FilenameUtils.normalize;

/**
 * Run an FFX command on a series of files. Parallel Java across nodes is supported.
 * <p>
 * Recursion through the directory structure is supported to a supplied level using the
 * --recurse flag (0 only includes files in the current directory, 1 adds the files in its
 * subdirectories, and so on).
 * <p>
 * Files can be selected using a regular expression -- the default matches all
 * files (".*").
 * <p>
 * To control placement of the variable file on the command line, the "FILE" string can be used. If
 * present, it is replaced with the current file. If absent, the current file is last argument
 * to the FFX command.
 * <p>
 * With --csv, the results of all processes are collected in one file when the last command finishes. Until
 * then, each process keeps its own results so far in {@code <name>.<rank>.partial.csv}, which survives if
 * the job is stopped.
 *
 * <br>
 * Usage:
 * <br>
 * ffxc ForEachFile [ForEachFile options] Command [Command options] &lt;FILE&gt; [&lt;FILE2&gt;]
 */
@Command(description = " Run an FFX command on a series of files.", name = "ForEachFile")
public class ForEachFile extends AlgorithmsCommand {

  /**
   * --recurse Maximum recursion level (0 only includes the current directory).
   */
  @Option(names = {"--recurse"}, defaultValue = "0", paramLabel = "0",
      description = "Maximum recursion level (0 only includes the current directory).")
  private int recurse;

  /**
   * --regex --fileSelectionRegex Evaluate files that match a Regular expression (.* includes all files).
   */
  @Option(names = {"--regex", "--fileSelectionRegex"}, paramLabel = ".*", defaultValue = ".*",
      description = "Locate files that match a regular expression ('.*' matches all files).")
  private String regex;

  /**
   * --regex2 --fileSelectionRegex2 Evaluate files that match a Regular expression (.* includes all files).
   * The second regular expression can be used to place a second file on each command line (e.g., for dual-topology simulations).
   */
  @Option(names = {"--regex2", "--fileSelectionRegex2"}, paramLabel = "", defaultValue = "",
      description = "Locate files that match a 2nd regular expression ('.*' matches all files).")
  private String regex2;

  /**
   * --exclude Skip files whose name matches a regular expression.
   */
  @Option(names = {"--exclude"}, paramLabel = "", defaultValue = "",
      description = "Skip files whose name matches this regular expression (applied after --regex and --regex2).")
  private String exclude;

  /**
   * --dry-run List the files and command lines that would be used, without running anything.
   */
  @Option(names = {"--dry-run"}, defaultValue = "false",
      description = "List the files that would be processed and exit without running the command.")
  private boolean dryRun;

  /**
   * --cd Use the directory of each file as the base (output) directory of the command.
   */
  @Option(names = {"--cd", "--perFileBaseDir"}, defaultValue = "false",
      description = "Set the base directory of the command (where it writes output) to the directory of each file. "
          + "The JVM working directory cannot change; relative force field and patch paths are already "
          + "resolved against the property file's directory.")
  private boolean cdToFileDirectory;

  /**
   * --csv Write the results of each command to a CSV file.
   */
  @Option(names = {"--csv"}, paramLabel = "<file>", defaultValue = "",
      description = "Write one row per file (file, status, and the command's results) to this CSV file. "
          + "An existing file is never overwritten. Until all files are done, each process keeps its results "
          + "in <name>.<rank>.partial.csv.")
  private String csv;

  /**
   * --schedule Load balancing will use a [Dynamic, Fixed, or Guided] schedule.
   */
  @Option(names = {"--schedule"}, defaultValue = "dynamic", paramLabel = "dynamic",
      description = "Load balancing will use a [Dynamic, Fixed, or Guided] schedule.")
  private String schedule;

  /**
   * -v --verbose Decide whether to print additional logging.
   */
  @Option(names = {"-v", "--verbose"}, defaultValue = "false", paramLabel = "false",
      description = "Print additional logging for errors.")
  private boolean verbose;

  /**
   * The final argument(s) should be one or more filenames.
   */
  @Unmatched
  private List<String> unmatched = null;

  /**
   * FFX Script to run in each process.
   */
  private Class<? extends FFXCommand> script;

  /**
   * List of files.
   */
  private List<File> files;

  /**
   * Place two files on each command line.
   */
  private boolean twoFilesPerCommand = false;

  /**
   * List of second files to place on the command line.
   */
  private List<File> files2;

  /**
   * Parallel Java Schedule.
   */
  private IntegerSchedule integerSchedule;

  /** One row of the CSV file. */
  record ResultRow(String file, String status, Map<String, Object> results) {}

  /** A row for every file handled by this process, for the CSV file. */
  private final Queue<ResultRow> rows = new ConcurrentLinkedQueue<>();

  /** The results of this process so far are kept in this file, or null if no CSV file was requested. */
  private Path partialCsv = null;

  /** Files for which the command completed without throwing (this process only). */
  private final Queue<String> succeeded = new ConcurrentLinkedQueue<>();

  /** Files for which the command threw, could not be created, or that no longer existed (this process only). */
  private final Queue<String> failed = new ConcurrentLinkedQueue<>();

  /**
   * ForEachFile Constructor.
   */
  public ForEachFile() {
    super();
  }

  /**
   * ForEachFile Constructor.
   *
   * @param binding The Binding to use.
   */
  public ForEachFile(FFXBinding binding) {
    super(binding);
  }

  /**
   * ForEachFile constructor that sets the command line arguments.
   *
   * @param args Command line arguments.
   */
  public ForEachFile(String[] args) {
    super(args);
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public ForEachFile run() {

    if (!init()) {
      return this;
    }

    // Set a flag to avoid double use of MPI in downstream commands.
    System.setProperty("pj.use.mpi", "false");

    script = getCommand(unmatched.get(0));
    if (script != null) {
      logger.info(format(" The %s will be run on each file.", script));
    } else {
      logger.severe(format(" %s was not recognized.", unmatched.get(0)));
      return this;
    }

    Comm world = Comm.world();
    int numProc = world.size();
    int rank = world.rank();

    if (numProc > 1) {
      logger.info(format(" Number of processes:  %d", numProc));
      logger.info(format(" Rank of this process: %d", rank));
    }

    // Remove the ForEachFile command.
    unmatched.remove(0);

    // Collect the files.
    File cwd = new File(".");
    files = select(cwd, recurse, regex, exclude);

    if (!regex2.isEmpty()) {
      twoFilesPerCommand = true;
      files2 = select(cwd, recurse, regex2, exclude);
    }

    // Sort the files.
    Collections.sort(files);
    if (twoFilesPerCommand) {
      if (files.size() != files2.size()) {
        logger.info(" The number of files matched by the two regular expressions do not agree.");
        logger.info(" The number of files matched by the first regular expression: " + files.size());
        for (File file : files) {
          logger.info("  File: " + file.getAbsolutePath());
        }
        logger.info(" The number of files matched by the second regular expression: " + files2.size());
        for (File file : files2) {
          logger.info("  File: " + file.getAbsolutePath());
        }
        return this;
      }
      Collections.sort(files2);
    }

    if (dryRun) {
      logger.info(format(" Dry run: %d file(s) would be processed by %s.", files.size(), script.getSimpleName()));
      for (int i = 0; i < files.size(); i++) {
        logger.info(format("  %s%s", normalize(files.get(i).getAbsolutePath()),
            twoFilesPerCommand ? "  " + normalize(files2.get(i).getAbsolutePath()) : ""));
      }
      System.clearProperty("pj.use.mpi");
      return this;
    }

    // Fail early, before any computation, if the CSV file cannot be created. The first process decides for
    // all of them, because a fast process could otherwise write its partial file before a slow one looks.
    if (!csv.isEmpty()) {
      ObjectItemBuf<String> problem = new ObjectItemBuf<>(rank == 0 ? csvProblem(csv) : "");
      try {
        world.broadcast(0, problem);
      } catch (IOException e) {
        problem.item = format("The processes could not agree on writing %s: %s", csv, e);
      }
      if (!problem.item.isEmpty()) {
        logger.severe(" " + problem.item);
        return this;
      }
      partialCsv = partialCsvPath(csv, rank);
    }

    // Create the Parallel Java execution Schedule.
    try {
      integerSchedule = IntegerSchedule.parse(schedule.toLowerCase());
      logger.info(" Parallel Schedule: " + schedule);
    } catch (Exception e) {
      integerSchedule = IntegerSchedule.dynamic();
      logger.info(" Parallel Schedule: Dynamic");
    }

    // Create a WorkerTeam and then execute the ForEachFileRegion
    WorkerTeam workerTeam = new WorkerTeam(world);
    try {
      workerTeam.execute(new ForEachFileRegion());
    } catch (Exception e) {
      logger.severe("Error executing ForEachFileRegion: " + e.getMessage());
    }

    // Clear the pj.use.mpi flag.
    System.clearProperty("pj.use.mpi");

    // Summarize the outcome for the files handled by this process.
    logger.info(format("\n ForEachFile summary: %d succeeded, %d failed.", succeeded.size(), failed.size()));
    for (String path : failed) {
      logger.info(format("  Failed: %s", path));
    }
    if (partialCsv != null) {
      collectResults(world);
    }

    // This is done last, because it ends the process with an exit status that indicates failure.
    if (!failed.isEmpty()) {
      // The other processes may still be working on their files.
      JobBackend.setIndependent(true);
      logger.severe(format(" ForEachFile: %s failed for %d of %d file(s).", script.getSimpleName(),
          failed.size(), succeeded.size() + failed.size()));
    }

    return this;
  }

  /**
   * Collect the rows of all processes in the first one, which writes the CSV file and then removes the
   * partial files. If anything fails, the partial files are kept.
   * <p>
   * Every process calls this exactly once, after all files are done.
   *
   * @param world The communicator.
   */
  private void collectResults(Comm world) {
    int numProc = world.size();
    boolean first = world.rank() == 0;
    try {
      List<ObjectItemBuf<String[][]>> received = new ArrayList<>();
      for (int i = 0; first && i < numProc; i++) {
        received.add(new ObjectItemBuf<>());
      }
      world.gather(0, new ObjectItemBuf<>(encode(rows)), received.toArray(new ObjectItemBuf[0]));
      if (!first) {
        return;
      }
      List<ResultRow> all = new ArrayList<>();
      for (ObjectItemBuf<String[][]> buffer : received) {
        all.addAll(decode(buffer.item));
      }
      writeCsv(Path.of(csv), all);
      long ok = all.stream().filter(row -> row.status().equals("ok")).count();
      logger.info(format(" Results for %d file(s) (%d ok, %d failed) written to: %s",
          all.size(), ok, all.size() - ok, csv));
    } catch (IOException e) {
      logger.warning(format(" The CSV file %s could not be written: %s%n The results are in %s",
          csv, e, partialCsvPath(csv, "<rank>")));
      return;
    }
    for (int i = 0; i < numProc; i++) {
      Path partial = partialCsvPath(csv, i);
      try {
        Files.deleteIfExists(partial);
      } catch (IOException e) {
        logger.warning(format(" The partial CSV file %s could not be removed: %s", partial, e));
      }
    }
  }

  /**
   * Record the outcome for one file, and update the partial CSV file of this process.
   *
   * @param row The row to add.
   */
  private synchronized void addRow(ResultRow row) {
    rows.add(row);
    if (partialCsv != null) {
      try {
        replaceCsv(partialCsv, rows);
      } catch (IOException e) {
        logger.warning(format(" The partial CSV file %s could not be written: %s", partialCsv, e));
      }
    }
  }

  /**
   * Locate files whose name fully matches a regular expression, minus those whose name fully matches an
   * exclusion expression.
   *
   * @param directory The directory to search.
   * @param recurse   The maximum recursion level: 0 only includes files directly in the directory, 1 adds the
   *                  files in its subdirectories, and so on.
   * @param regex     Regular expression for names to include.
   * @param exclude   Regular expression for names to skip; empty to skip nothing.
   * @return The selected files, in no particular order.
   */
  static List<File> select(File directory, int recurse, String regex, String exclude) {
    // FileUtils.traverseFiles counts the directory itself as depth 0 and the files in it as depth 1.
    List<File> selected = FileUtils.traverseFiles(directory, Math.max(recurse, 0) + 1, regex);
    if (exclude != null && !exclude.isEmpty()) {
      Pattern excluded = Pattern.compile(exclude);
      selected.removeIf(file -> excluded.matcher(file.getName()).matches());
    }
    return selected;
  }

  /**
   * The file that holds the results of one process until all files are done: the requested name, with
   * {@code .<rank>.partial} before the extension.
   *
   * @param csv  The requested file name.
   * @param rank The rank of the process.
   * @return The path of the partial file.
   */
  static Path partialCsvPath(String csv, int rank) {
    return Path.of(partialCsvPath(csv, Integer.toString(rank)));
  }

  private static String partialCsvPath(String csv, String rank) {
    int dot = csv.lastIndexOf('.');
    int separator = Math.max(csv.lastIndexOf('/'), csv.lastIndexOf('\\'));
    int end = dot > separator + 1 ? dot : csv.length();
    return csv.substring(0, end) + "." + rank + ".partial" + csv.substring(end);
  }

  /**
   * Check that the CSV file can be created, without losing the results of an earlier run.
   *
   * @param csv The requested file name.
   * @return A description of the problem, or an empty string if there is none.
   */
  static String csvProblem(String csv) {
    Path path = Path.of(csv);
    if (Files.exists(path)) {
      return format("ForEachFile will not overwrite the existing CSV file %s", csv);
    }
    Path directory = path.toAbsolutePath().getParent();
    if (!Files.isDirectory(directory) || !Files.isWritable(directory)) {
      return format("The CSV file %s cannot be created in %s", csv, directory);
    }
    // An earlier run may have used a different number of processes.
    String[] name = partialCsvPath(path.getFileName().toString(), "\n").split("\n");
    Pattern partial = Pattern.compile(Pattern.quote(name[0]) + "\\d+" + Pattern.quote(name[1]));
    try (Stream<Path> files = Files.list(directory)) {
      List<String> earlier = files.map(file -> file.getFileName().toString())
          .filter(file -> partial.matcher(file).matches()).sorted().toList();
      if (!earlier.isEmpty()) {
        return format("Partial results from an earlier run would be overwritten: %s in %s%n"
            + " Move or delete them, or choose another name for --csv.", String.join(", ", earlier), directory);
      }
    } catch (IOException e) {
      return format("The directory %s cannot be read: %s", directory, e);
    }
    return "";
  }

  /**
   * Convert rows to strings that can be sent to another process: the file, the status, and then the name
   * and value of each result.
   *
   * @param rows The rows.
   * @return One array per row.
   */
  static String[][] encode(Collection<ResultRow> rows) {
    List<String[]> encoded = new ArrayList<>();
    for (ResultRow row : rows) {
      List<String> fields = new ArrayList<>(List.of(row.file(), row.status()));
      row.results().forEach((name, value) -> {
        fields.add(name);
        fields.add(value == null ? "" : String.valueOf(value));
      });
      encoded.add(fields.toArray(new String[0]));
    }
    return encoded.toArray(new String[0][]);
  }

  /**
   * Convert strings from {@link #encode} back to rows.
   *
   * @param encoded One array per row.
   * @return The rows, whose results are strings.
   */
  static List<ResultRow> decode(String[][] encoded) {
    List<ResultRow> rows = new ArrayList<>();
    for (String[] fields : encoded) {
      Map<String, Object> results = new LinkedHashMap<>();
      for (int i = 2; i < fields.length; i += 2) {
        results.put(fields[i], fields[i + 1]);
      }
      rows.add(new ResultRow(fields[0], fields[1], results));
    }
    return rows;
  }

  /**
   * Write rows as CSV: a header of {@code File, Status} followed by every result name (in order of first
   * appearance), then one row per file sorted by file name. Missing results are left empty. An existing
   * file is not overwritten.
   *
   * @param path The file to create.
   * @param rows The rows.
   * @throws IOException if the file exists or cannot be written.
   */
  static void writeCsv(Path path, Collection<ResultRow> rows) throws IOException {
    Files.write(path, csvLines(rows), StandardOpenOption.CREATE_NEW);
  }

  /**
   * Write rows as CSV, as for {@link #writeCsv}, but replace an existing file. The new content is moved
   * into place, so a job that is stopped here leaves the old file or the new one, never part of one.
   *
   * @param path The file to create or replace.
   * @param rows The rows.
   * @throws IOException if the file cannot be written.
   */
  static void replaceCsv(Path path, Collection<ResultRow> rows) throws IOException {
    Path temporary = Path.of(path + ".tmp");
    Files.write(temporary, csvLines(rows));
    Files.move(temporary, path, StandardCopyOption.REPLACE_EXISTING);
  }

  private static List<String> csvLines(Collection<ResultRow> rows) {
    List<ResultRow> sorted = new ArrayList<>(rows);
    sorted.sort(java.util.Comparator.comparing(ResultRow::file));
    Set<String> columns = new LinkedHashSet<>();
    for (ResultRow row : sorted) {
      columns.addAll(row.results().keySet());
    }
    List<String> lines = new ArrayList<>();
    List<String> header = new ArrayList<>(List.of("File", "Status"));
    header.addAll(columns);
    lines.add(csvLine(header));
    for (ResultRow row : sorted) {
      List<String> fields = new ArrayList<>(List.of(row.file(), row.status()));
      for (String column : columns) {
        Object value = row.results().get(column);
        fields.add(value == null ? "" : String.valueOf(value));
      }
      lines.add(csvLine(fields));
    }
    return lines;
  }

  /** Join fields with commas, quoting those that contain a comma, quote or line break. */
  private static String csvLine(List<String> fields) {
    StringBuilder line = new StringBuilder();
    for (int i = 0; i < fields.size(); i++) {
      String field = fields.get(i);
      if (i > 0) {
        line.append(',');
      }
      boolean quote = field.contains(",") || field.contains("\"") || field.contains("\n") || field.contains("\r");
      line.append(quote ? "\"" + field.replace("\"", "\"\"") + "\"" : field);
    }
    return line.toString();
  }

  /**
   * ForEachFileRegion delegates work to ForEachFileLoop instances in Parallel Java processes.
   */
  private class ForEachFileRegion extends WorkerRegion {

    @Override
    public void run() throws Exception {
      int numFiles = files.size();
      execute(0, numFiles - 1, new ForEachFileLoop());
    }

  }

  /**
   * ForEachFileLoop is executed in a Parallel Java process.
   */
  private class ForEachFileLoop extends WorkerIntegerForLoop {

    @Override
    public IntegerSchedule schedule() {
      return integerSchedule;
    }

    @Override
    public void run(int lb, int ub) throws Exception {
      for (int i = lb; i <= ub; i++) {
        File file = files.get(i);
        if (!file.exists()) {
          logger.info(format(" Ignoring file that does not exist: %s", file.getAbsolutePath()));
          failed.add(file.getAbsolutePath());
          addRow(new ResultRow(normalize(file.getAbsolutePath()), "failed", Map.of()));
          continue;
        }
        File dualTopologyFile = null;
        if (twoFilesPerCommand) {
          dualTopologyFile = files2.get(i);
          if (!dualTopologyFile.exists()) {
            logger.info(format(" Ignoring dual topology file that does not exist: %s", dualTopologyFile.getAbsolutePath()));
            failed.add(file.getAbsolutePath());
            addRow(new ResultRow(normalize(file.getAbsolutePath()), "failed", Map.of()));
            continue;
          }
        }

        String path = normalize(file.getAbsolutePath());
        logger.info(format(" Current File: %s", path));

        String dualTopologyPath = null;
        if (twoFilesPerCommand) {
          dualTopologyPath = normalize(dualTopologyFile.getAbsolutePath());
          logger.info(format(" Current Dual Topology File: %s", dualTopologyPath));
        }

        List<String> commandArgs = new ArrayList<>();
        // Pass along the unmatched parameters
        boolean foundFile = false;
        boolean found2File = false;
        for (String arg : unmatched) {
          if (arg.equalsIgnoreCase("FILE")) {
            // Replace FILE with the current file path.
            commandArgs.add(path);
            foundFile = true;
          } else if (twoFilesPerCommand && arg.equalsIgnoreCase("FILE2")) {
            commandArgs.add(dualTopologyPath);
            found2File = true;
          } else {
            commandArgs.add(arg);
          }
        }

        if (!foundFile) {
          // Add the current file as the final argument.
          commandArgs.add(path);
        }
        if (twoFilesPerCommand && !found2File) {
          // Add the dual topology file as the final argument to a dual topology simulation.
          commandArgs.add(dualTopologyPath);
        }

        // Create a Binding for command line arguments.
        FFXBinding binding = new FFXBinding();
        binding.setVariable("args", commandArgs);
        if (cdToFileDirectory) {
          binding.setVariable("baseDir", file.getAbsoluteFile().getParentFile());
        }

        FFXCommand command = null;
        try {
          // Create a new instance of the script and run it.
          command = script.getDeclaredConstructor().newInstance();
          command.setBinding(binding);
          command.run();
          succeeded.add(path);
          addRow(new ResultRow(path, "ok", new LinkedHashMap<>(command.getResults())));
        } catch (Exception e) {
          failed.add(path);
          addRow(new ResultRow(path, "failed", Map.of()));
          logger.info(format(" Exception for file: %s", path));
          if (twoFilesPerCommand) {
            logger.info(format(" Dual topology file: %s", dualTopologyPath));
          }
          if (verbose) {
            logger.info(e.toString());
            logger.info(Utilities.stackTraceToString(e));
          }
        } finally {
          // Free the worker threads, native memory and any GPU-resident machine learning model held by
          // this file's potentials before the next file starts.
          releasePotentials(command);
        }
      }
    }
  }

  /**
   * Release the resources held by the potentials of a command that has finished (or failed).
   * <p>
   * A command run directly from the shell is cleaned up by the shell, but a command run by
   * ForEachFile is not, so without this each file would leave its force field energy, its thread
   * pools and, for a machine learning potential, its model on the GPU.
   *
   * @param command The command that was run, or {@code null} if it could not be created.
   */
  static void releasePotentials(FFXCommand command) {
    try {
      if (command instanceof AlgorithmsCommand algorithmsCommand) {
        algorithmsCommand.destroyPotentials();
      } else if (command instanceof PotentialCommand potentialCommand) {
        potentialCommand.destroyPotentials();
      }
    } catch (Exception e) {
      logger.warning(format(" Unable to release the resources of %s: %s", command, e));
    }
  }

  @Override
  public List<Potential> getPotentials() {
    return Collections.emptyList();
  }

}

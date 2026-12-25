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

import ffx.potential.MolecularAssembly;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Set;

/**
 * Helpers for commands that derive a new property file from an existing one, for example when a
 * structure is expanded to P1 or replicated.
 * <p>
 * The source file is handled as a list of logical {@link Entry entries}. Following the
 * {@code java.util.Properties} convention that FFX uses to read property files, an entry is either a
 * comment or blank line, or a key with its value, where a line ending in an odd number of backslashes
 * continues on the next physical line (as for {@code symop} and {@code alchemical-atoms}). Entries keep
 * their original text, so comments, ordering and continuations survive when they are copied, and
 * dropping an entry removes all of its physical lines.
 * <p>
 * Each command keeps its own policy (which entries to drop, rewrite or append); this class only
 * provides the mechanics: locating the source file, parsing, key normalization, a header comment, and
 * writing without ever overwriting or shadowing an existing file.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class PropertyFileWriter {

  /** Normalized key of the space group entry. */
  public static final String SPACEGROUP_KEY = "SPACEGROUP";

  /** Normalized keys of the unit cell parameter entries. */
  public static final Set<String> CELL_KEYS =
      Set.of("A_AXIS", "B_AXIS", "C_AXIS", "ALPHA", "BETA", "GAMMA");

  /** File extensions FFX reads as a property file for a structure stem. */
  private static final String[] PROPERTY_EXTENSIONS = {".properties", ".prop", ".key"};

  private PropertyFileWriter() {}

  /**
   * One logical entry of a property file.
   *
   * @param lines  The original physical lines of the entry (more than one if continued).
   * @param rawKey The key as written, or null for a comment or blank line.
   * @param key    The normalized key (upper case, {@code -} as {@code _}), or null for a comment or blank
   *               line.
   * @param value  The value with continuations joined and surrounding white space removed, or null for a
   *               comment or blank line.
   */
  public record Entry(List<String> lines, String rawKey, String key, String value) {

    /** Returns true if this entry is a key with a value rather than a comment or blank line. */
    public boolean isProperty() {
      return key != null;
    }

    /** Returns true if this entry has the given normalized key. */
    public boolean hasKey(String normalizedKey) {
      return normalizedKey.equals(key);
    }
  }

  /**
   * Normalize a property key the way FFX compares them: upper case, with {@code -} equivalent to
   * {@code _}.
   *
   * @param key The key as written.
   * @return The normalized key.
   */
  public static String normalizeKey(String key) {
    return key.toUpperCase(Locale.ROOT).replace('-', '_');
  }

  /**
   * Parse the physical lines of a property file into logical entries.
   *
   * @param physicalLines The lines of the file.
   * @return The entries, in file order.
   */
  public static List<Entry> parse(List<String> physicalLines) {
    List<Entry> entries = new ArrayList<>();
    int i = 0;
    while (i < physicalLines.size()) {
      String first = physicalLines.get(i++);
      String trimmed = first.stripLeading();
      if (trimmed.isEmpty() || trimmed.startsWith("#") || trimmed.startsWith("!")) {
        entries.add(new Entry(List.of(first), null, null, null));
        continue;
      }
      List<String> lines = new ArrayList<>();
      lines.add(first);
      StringBuilder logical = new StringBuilder(trimmed);
      while (endsWithContinuation(logical) && i < physicalLines.size()) {
        logical.setLength(logical.length() - 1);
        String next = physicalLines.get(i++);
        lines.add(next);
        logical.append(next.stripLeading());
      }
      if (endsWithContinuation(logical)) {
        logical.setLength(logical.length() - 1);
      }
      String text = logical.toString();
      int end = 0;
      while (end < text.length() && !Character.isWhitespace(text.charAt(end))
          && text.charAt(end) != '=' && text.charAt(end) != ':') {
        end++;
      }
      String rawKey = text.substring(0, end);
      int start = end;
      while (start < text.length() && Character.isWhitespace(text.charAt(start))) {
        start++;
      }
      if (start < text.length() && (text.charAt(start) == '=' || text.charAt(start) == ':')) {
        start++;
        while (start < text.length() && Character.isWhitespace(text.charAt(start))) {
          start++;
        }
      }
      entries.add(new Entry(List.copyOf(lines), rawKey, normalizeKey(rawKey), text.substring(start).strip()));
    }
    return entries;
  }

  /** A line continues if it ends with an odd number of backslashes. */
  private static boolean endsWithContinuation(CharSequence line) {
    int count = 0;
    for (int i = line.length() - 1; i >= 0 && line.charAt(i) == '\\'; i--) {
      count++;
    }
    return count % 2 == 1;
  }

  /**
   * Flatten entries back to physical lines.
   *
   * @param entries The entries.
   * @return Their physical lines, in order.
   */
  public static List<String> toLines(List<Entry> entries) {
    List<String> lines = new ArrayList<>();
    for (Entry entry : entries) {
      lines.addAll(entry.lines());
    }
    return lines;
  }

  /**
   * Locate the property file that was used to define an assembly.
   *
   * @param assembly The assembly.
   * @return The absolute property file path, or null if the assembly has none.
   * @throws IllegalStateException if a property file is configured but cannot be read.
   */
  public static Path sourcePropertyFile(MolecularAssembly assembly) {
    String name = assembly.getProperties().getString("propertyFile", null);
    if (name == null || name.isBlank()) {
      return null;
    }
    Path path = Path.of(name);
    if (!path.isAbsolute()) {
      path = assembly.getFile().toPath().toAbsolutePath().getParent().resolve(path);
    }
    path = path.normalize();
    if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
      throw new IllegalStateException(" Configured input property file cannot be read: " + path);
    }
    return path;
  }

  /**
   * Read and parse a property file.
   *
   * @param file The property file.
   * @return The entries, in file order.
   * @throws IOException if the file cannot be read.
   */
  public static List<Entry> read(Path file) throws IOException {
    return parse(Files.readAllLines(file));
  }

  /**
   * Compose the provenance comment placed first in a generated property file.
   *
   * @param command        The generating command (e.g. "SaveAsP1").
   * @param structure      The input structure file (only its name is used).
   * @param sourceProperty The source property file, or null if there was none (only its name is used).
   * @param note           A short statement of what changed, or null.
   * @return The comment line.
   */
  public static String generatedHeader(String command, Path structure, Path sourceProperty, String note) {
    StringBuilder header = new StringBuilder("# Generated by ").append(command).append(" from ")
        .append(structure.getFileName());
    if (sourceProperty != null) {
      header.append(" and ").append(sourceProperty.getFileName());
    }
    if (note != null && !note.isBlank()) {
      header.append("; ").append(note);
    }
    return header.toString();
  }

  /**
   * Refuse to continue if a structure stem already has a structure file or a property file that FFX
   * would read for it, so that a new property file can neither overwrite nor shadow an existing one.
   *
   * @param stem The output path without an extension.
   * @throws IllegalArgumentException if {@code <stem>.xyz} or a {@code .properties}, {@code .prop} or
   *                                  {@code .key} file exists.
   */
  public static void requireUnusedStem(File stem) {
    List<String> extensions = new ArrayList<>();
    extensions.add(".xyz");
    extensions.addAll(List.of(PROPERTY_EXTENSIONS));
    for (String extension : extensions) {
      File existing = new File(stem.getPath() + extension);
      if (existing.exists()) {
        throw new IllegalArgumentException(" Will not overwrite or shadow the existing file " + existing);
      }
    }
  }

  /**
   * Write a property file, failing if it already exists.
   *
   * @param file  The file to create.
   * @param lines The physical lines to write.
   * @throws IOException if the file exists or cannot be written.
   */
  public static void write(Path file, List<String> lines) throws IOException {
    Files.write(file, lines, StandardOpenOption.CREATE_NEW);
  }
}

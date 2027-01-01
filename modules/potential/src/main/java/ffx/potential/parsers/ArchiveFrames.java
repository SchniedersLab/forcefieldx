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
package ffx.potential.parsers;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.RandomAccessFile;
import java.util.Arrays;
import java.util.regex.Pattern;

import static java.lang.String.format;

/**
 * Find the complete frames of a Tinker archive without interpreting their coordinates, for example to
 * continue an archive after a job was stopped.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ArchiveFrames {

  /**
   * The second line of a periodic frame has six unit cell parameters, while an atom line begins with an
   * integer.
   */
  private static final Pattern UNIT_CELL = Pattern.compile("\\s*\\d+\\.\\d*(\\s+-?\\d+\\.\\d*){5}\\s*");

  /**
   * The archive.
   */
  private final File archive;
  /**
   * The position in the file after each complete frame (in bytes).
   */
  private long[] ends = new long[64];
  /**
   * The number of complete frames.
   */
  private int count = 0;

  /**
   * Read an archive.
   *
   * @param archive The archive. A file that does not exist has no frames.
   * @param nAtoms  The number of atoms in each frame.
   * @throws IOException If the file cannot be read, or if a frame does not begin with the number of atoms.
   */
  public ArchiveFrames(File archive, int nAtoms) throws IOException {
    this.archive = archive;
    if (!archive.exists()) {
      return;
    }
    int linesPerFrame = nAtoms + 1;
    int line = 0;
    long position = 0;
    StringBuilder text = new StringBuilder();
    byte[] buffer = new byte[1 << 20];
    try (InputStream in = new FileInputStream(archive)) {
      int n;
      while ((n = in.read(buffer)) > 0) {
        for (int i = 0; i < n; i++) {
          if (buffer[i] != '\n') {
            // Only the first two lines of a frame are needed.
            if (line < 2) {
              text.append((char) buffer[i]);
            }
            continue;
          }
          if (line == 0) {
            checkHeader(text.toString(), nAtoms);
            linesPerFrame = nAtoms + 1;
          } else if (line == 1 && UNIT_CELL.matcher(text).matches()) {
            linesPerFrame = nAtoms + 2;
          }
          text.setLength(0);
          if (++line == linesPerFrame) {
            addFrame(position + i + 1);
            line = 0;
          }
        }
        position += n;
      }
    }
  }

  /**
   * Get the number of complete frames. The last frame of the file is incomplete if the job that wrote it was
   * killed.
   *
   * @return The number of complete frames.
   */
  public int getCount() {
    return count;
  }

  /**
   * Remove all but the first frames from the archive, including an incomplete frame at its end.
   *
   * @param frames The number of frames to keep.
   * @return True if the file changed.
   * @throws IOException If the file has fewer complete frames or cannot be changed.
   */
  public boolean truncate(int frames) throws IOException {
    if (frames > count) {
      throw new IOException(format(" %s has only %d complete frames.", archive, count));
    }
    long length = frames == 0 ? 0 : ends[frames - 1];
    if (archive.length() <= length) {
      return false;
    }
    try (RandomAccessFile file = new RandomAccessFile(archive, "rw")) {
      file.setLength(length);
    }
    count = frames;
    return true;
  }

  /**
   * Check that a frame begins with the number of atoms.
   */
  private void checkHeader(String header, int nAtoms) throws IOException {
    String first = header.trim().split("\\s+")[0];
    if (!first.equals(Integer.toString(nAtoms))) {
      throw new IOException(
          format(" Frame %d of %s does not begin with the number of atoms (%d).", count + 1, archive, nAtoms));
    }
  }

  /**
   * Store the end of a complete frame.
   */
  private void addFrame(long end) {
    if (count == ends.length) {
      ends = Arrays.copyOf(ends, 2 * count);
    }
    ends[count++] = end;
  }
}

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
package ffx;

import org.junit.Test;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

/**
 * Unit tests for {@link LocalScheduler}.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class LocalSchedulerTest {

  @Test
  public void testThreads() {
    // The requested number, or an equal part of the cores.
    assertEquals(16, LocalScheduler.getThreads(8, 16, 128));
    assertEquals(2, LocalScheduler.getThreads(3, 2, 128));
    assertEquals(16, LocalScheduler.getThreads(8, 0, 128));
    assertEquals(9, LocalScheduler.getThreads(13, 0, 128));
    assertEquals(1, LocalScheduler.getThreads(128, 0, 128));

    assertThrows(IllegalArgumentException.class, () -> LocalScheduler.getThreads(9, 16, 128));
    assertThrows(IllegalArgumentException.class, () -> LocalScheduler.getThreads(129, 0, 128));
    assertThrows(IllegalArgumentException.class, () -> LocalScheduler.getThreads(65536, 65536, 128));
  }

  @Test
  public void testHosts() throws IOException {
    LocalScheduler.checkHosts(null);
    LocalScheduler.checkHosts("/does/not/exist");
    Path file = Files.createTempFile("hosts", ".txt");
    try {
      Files.writeString(file, "node-1 40 all.q@node-1 UNDEFINED\nnode-1 16 all.q@node-1 UNDEFINED\n\n");
      LocalScheduler.checkHosts(file.toString());
      Files.writeString(file, "node-1 40 all.q@node-1 UNDEFINED\nnode-2 40 all.q@node-2 UNDEFINED\n");
      assertThrows(IllegalArgumentException.class, () -> LocalScheduler.checkHosts(file.toString()));
    } finally {
      Files.delete(file);
    }
  }
}

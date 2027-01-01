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
package ffx.ui;

import ffx.potential.MolecularAssembly;
import ffx.potential.utils.PotentialsUtils;
import ffx.utilities.FFXTest;
import org.junit.Test;
import org.junit.function.ThrowingRunnable;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Test that a missing or damaged file is an error. Otherwise, the system that was opened before would be used for it.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class OpenFilesTest extends FFXTest {

  private static final String WATER = """
           3  Water
           1  O      0.000000    0.000000    0.000000     1     2     3
           2  H      0.960000    0.000000    0.000000     2     1
           3  H     -0.240000    0.930000    0.000000     2     1
      """;

  /**
   * The command line version of FFX.
   */
  @Test
  public void testCommandLine() throws IOException {
    Path path = files();
    MainPanel mainPanel = new MainPanel();
    mainPanel.initialize();
    UIUtils functions = new UIUtils(mainPanel.getModelingShell(), mainPanel);
    String first = path.resolve("first.xyz").toString();
    functions.open(first);
    for (String name : new String[]{"missing.xyz", "short.xyz", "types.xyz"}) {
      String file = path.resolve(name).toString();
      check(name, () -> functions.open(file));
      check(name, () -> functions.openAll(file));
      check(name, () -> functions.openAll(file, 1));
      check(name, () -> functions.openAll(new String[]{file}));
      check(name, () -> functions.open(new String[]{file}, 1));
    }
    String missing = path.resolve("missing.xyz").toString();
    check("missing.xyz", () -> functions.openAll(new String[]{first, missing}));

    assertEquals(1, functions.openAll(first).length);
    MolecularAssembly[] second = functions.openAll(path.resolve("second.xyz").toString(), 1);
    assertEquals(1, second.length);
    assertEquals("second.xyz", second[0].getFile().getName());
    assertSame(second[0], functions.getActiveAssembly());
  }

  /**
   * FFX used as a library.
   */
  @Test
  public void testLibrary() throws IOException {
    Path path = files();
    PotentialsUtils functions = new PotentialsUtils();
    String first = path.resolve("first.xyz").toString();
    for (String name : new String[]{"missing.xyz", "short.xyz"}) {
      String file = path.resolve(name).toString();
      check(name, () -> functions.open(file));
      check(name, () -> functions.openAll(new String[]{first, file}));
    }
    assertEquals(2, functions.openAll(new String[]{first, path.resolve("second.xyz").toString()}).length);
  }

  private static void check(String name, ThrowingRunnable runnable) {
    String message = assertThrows(name, IllegalArgumentException.class, runnable).getMessage();
    assertTrue(message, message.contains(name));
  }

  /**
   * Create water molecules. One file ends early, and one has an atom type that does not exist.
   */
  private Path files() throws IOException {
    Path path = registerTemporaryDirectory();
    for (String name : new String[]{"first", "second", "short", "types"}) {
      String text = WATER;
      if (name.equals("short")) {
        text = text.substring(0, text.lastIndexOf("3  H"));
      } else if (name.equals("types")) {
        text = text.replace("     2     1\n", "  9999     1\n");
      }
      Files.writeString(path.resolve(name + ".xyz"), text);
      Files.writeString(path.resolve(name + ".properties"), "forcefield AMOEBA_WATER_2003\n");
    }
    return path;
  }
}

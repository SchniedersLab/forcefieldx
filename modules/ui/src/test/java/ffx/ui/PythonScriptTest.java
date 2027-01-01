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
package ffx.ui;

import ffx.utilities.FFXTest;
import org.graalvm.polyglot.Context;
import org.graalvm.polyglot.PolyglotException;
import org.graalvm.polyglot.Source;
import org.junit.Test;

import java.awt.GraphicsEnvironment;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;
import static org.junit.Assume.assumeTrue;

/**
 * Test the embedded Python.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class PythonScriptTest extends FFXTest {

  /**
   * Arguments, modules next to the script, and exit status.
   */
  @Test
  public void testScript() throws IOException {
    Path path = registerTemporaryDirectory();
    Files.writeString(path.resolve("helper.py"), "VALUE = 42\n");
    Path script = Files.writeString(path.resolve("script.py"), """
        import sys
        import helper
        if len(sys.argv) > 1:
            sys.exit(int(sys.argv[1]) + len(sys.argv))
        result = [len(sys.argv), sys.argv[0], helper.VALUE]
        """);
    Source source = Source.newBuilder("python", script.toFile()).build();

    try (Context context = ModelingShell.getContext("python", script.toFile(), List.of())) {
      context.eval(source);
      var result = context.getBindings("python").getMember("result");
      assertEquals(1, result.getArrayElement(0).asInt());
      assertEquals(script.toString(), result.getArrayElement(1).asString());
      assertEquals(42, result.getArrayElement(2).asInt());
    }

    try (Context context = ModelingShell.getContext("python", script.toFile(), List.of("4", "-x"))) {
      PolyglotException exception = assertThrows(PolyglotException.class, () -> context.eval(source));
      assertTrue(exception.isExit());
      assertEquals(7, exception.getExitStatus());
    }

    Path broken = Files.writeString(path.resolve("broken.py"), "raise ValueError('broken')\n");
    try (Context context = ModelingShell.getContext("python", broken.toFile(), List.of())) {
      PolyglotException exception = assertThrows(PolyglotException.class,
          () -> context.eval(Source.newBuilder("python", broken.toFile()).build()));
      assertFalse(exception.isExit());
    }
  }

  /**
   * The output of a child process can be written to a file.
   */
  @Test
  public void testSubprocess() throws IOException {
    assumeTrue(GraphicsEnvironment.isHeadless());
    Path path = registerTemporaryDirectory();
    Path script = Files.writeString(path.resolve("script.py"), """
        import subprocess, sys
        with open(sys.argv[1], 'w') as f:
            process = subprocess.Popen(['/bin/sh', '-c', 'echo output; echo error >&2; exit 3'], stdout=f,
                                       stderr=subprocess.STDOUT)
        status = process.wait()
        """);
    Path log = path.resolve("child.log");
    try (Context context = ModelingShell.getContext("python", script.toFile(), List.of(log.toString()))) {
      context.eval(Source.newBuilder("python", script.toFile()).build());
      assertEquals(3, context.getBindings("python").getMember("status").asInt());
    }
    assertEquals(List.of("output", "error"), Files.readAllLines(log));
  }

  /**
   * The environment built by Maven is used, unless there is a path from the user.
   */
  @Test
  public void testFindGraalPy() throws IOException {
    Path home = registerTemporaryDirectory();
    System.clearProperty("graalpy");
    System.setProperty("basedir", home.toString());
    assertNull(ModelingShell.findGraalPy());
    for (String environment : new String[]{"ffx_venv", "python-resources/venv", "other"}) {
      Path graalpy = home.resolve(environment).resolve("bin").resolve("graalpy");
      Files.createDirectories(graalpy.getParent());
      Files.createFile(graalpy);
      if (environment.equals("other")) {
        System.setProperty("graalpy", graalpy.toString());
      }
      assertEquals(graalpy, ModelingShell.findGraalPy());

      // Maven creates a link into the target directory, which "mvn clean" deletes.
      Files.delete(graalpy);
      Files.createSymbolicLink(graalpy, home.resolve("target").resolve("graalpy"));
      assertEquals(graalpy, ModelingShell.findGraalPy());
    }
    System.setProperty("graalpy", home.resolve("missing").toString());
    assertNull(ModelingShell.findGraalPy());
  }
}

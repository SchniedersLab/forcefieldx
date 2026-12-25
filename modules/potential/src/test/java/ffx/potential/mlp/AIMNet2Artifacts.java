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
package ffx.potential.mlp;

import static org.junit.Assert.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.Assume;

/**
 * Locates the optional AIMNet2 TorchScript artifacts for runtime tests.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
final class AIMNet2Artifacts {

  private AIMNet2Artifacts() {
  }

  /** The default (mixed precision profile) artifact; the test is skipped when it is absent. */
  static Path mixed() {
    Path path = AIMNet2Force.getTorchScriptPath();
    Assume.assumeTrue("Optional AIMNet2 mixed artifact missing: " + path, Files.exists(path));
    assertTrue("Present artifact must be readable", Files.isRegularFile(path) && Files.isReadable(path));
    return path;
  }

  /**
   * The full float64 artifact: {@code -Daimnet2.f64.torchscript}, else the sibling of the mixed
   * artifact with {@code _mixed} replaced by {@code _f64}. Skips the test when absent.
   */
  static Path float64() {
    String explicit = System.getProperty("aimnet2.f64.torchscript");
    Path path;
    if (explicit != null && !explicit.isBlank()) {
      path = Path.of(explicit);
    } else {
      Path mixed = AIMNet2Force.getTorchScriptPath();
      String fileName = mixed.getFileName().toString();
      Assume.assumeTrue("Cannot derive f64 artifact name from " + fileName,
          fileName.contains("_mixed"));
      path = mixed.resolveSibling(fileName.replace("_mixed", "_f64"));
    }
    Assume.assumeTrue("Optional AIMNet2 f64 artifact missing: " + path, Files.isRegularFile(path));
    return path;
  }
}

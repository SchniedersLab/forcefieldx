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

import ffx.potential.parameters.ForceField;
import javax.annotation.Nullable;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

/**
 * Resolves TorchScript model paths using the repository's {@code mlp} directory by default.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class TorchScriptModelPath {

  private TorchScriptModelPath() {}

  /**
   * Resolve a model path, honoring the first nonblank configured system property.
   * Relative paths are checked in the working directory first, then under {@code mlp}.
   *
   * @param modelFileName Model filename relative to the default {@code mlp} directory.
   * @param propertyNames System properties that may specify an explicit model path, in priority
   *                      order.
   * @return The configured path, or the default path under the FFX root's {@code mlp} directory.
   */
  public static Path resolve(String modelFileName, String... propertyNames) {
    return resolve(modelFileName, null, propertyNames);
  }

  /**
   * Resolve a model path, checking system properties before Force Field properties.
   * Relative Force Field paths are checked in the working directory first, then under {@code mlp}.
   *
   * @param modelFileName Model filename relative to the default {@code mlp} directory.
   * @param forceField Force Field configuration, or {@code null}.
   * @param propertyNames System property names in priority order; corresponding Force Field
   *                      properties use the standard lowercase, hyphenated property form.
   * @return The configured path, or the default path under the FFX root's {@code mlp} directory.
   */
  public static Path resolve(String modelFileName, @Nullable ForceField forceField,
      String... propertyNames) {
    for (String propertyName : propertyNames) {
      String propertyValue = System.getProperty(propertyName);
      if (propertyValue != null && !propertyValue.isBlank()) {
        return resolveConfigured(propertyValue);
      }
    }
    if (forceField != null) {
      for (String propertyName : propertyNames) {
        String forceFieldProperty = propertyName.toUpperCase().replace('.', '_');
        String propertyValue = forceField.getString(forceFieldProperty, null);
        if (propertyValue != null && !propertyValue.isBlank()) {
          return resolveConfigured(propertyValue);
        }
      }
    }
    return resolveDefault(modelFileName);
  }

  private static Path resolveConfigured(String modelPath) {
    Path configured = Paths.get(modelPath);
    if (configured.isAbsolute() || Files.exists(configured)) {
      return configured.toAbsolutePath();
    }
    return resolveDefault(modelPath);
  }

  private static Path resolveDefault(String modelFileName) {
    String basedirProperty = System.getProperty("basedir");
    Path basedir = basedirProperty == null || basedirProperty.isBlank()
        ? null : Paths.get(basedirProperty);
    String workingDirectoryProperty = System.getProperty("user.dir");
    Path workingDirectory = workingDirectoryProperty == null || workingDirectoryProperty.isBlank()
        ? Paths.get("") : Paths.get(workingDirectoryProperty);
    return resolveDefault(modelFileName, basedir, workingDirectory);
  }

  static Path resolveDefault(String modelFileName, Path basedir, Path workingDirectory) {
    Path ffxHome = findFfxHome(basedir);
    if (ffxHome == null) {
      ffxHome = findFfxHome(workingDirectory);
    }
    if (ffxHome == null) {
      Path fallback = basedir == null ? workingDirectory : basedir;
      ffxHome = fallback.toAbsolutePath().normalize();
    }
    return ffxHome.resolve("mlp").resolve(modelFileName).toAbsolutePath().normalize();
  }

  private static Path findFfxHome(Path start) {
    if (start == null) {
      return null;
    }
    Path candidate = start.toAbsolutePath().normalize();
    while (candidate != null) {
      if (Files.isDirectory(candidate.resolve("mlp"))) {
        return candidate;
      }
      candidate = candidate.getParent();
    }
    return null;
  }
}
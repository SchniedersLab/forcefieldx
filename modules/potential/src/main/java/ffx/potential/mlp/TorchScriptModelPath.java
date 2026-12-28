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
import java.util.logging.Logger;

/**
 * Resolves TorchScript model paths using the repository's {@code mlp} directory by default.
 * <p>
 * A model that is not in the {@code mlp} directory is looked for in the directory given by the
 * {@value #DIRECTORY_ENVIRONMENT} environment variable, so that several FFX builds can share one set
 * of models. This applies to the default model and to a model selected by a relative path (usually
 * just a file name). An absolute path, or a relative path that exists in the working directory, is
 * always used as given.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class TorchScriptModelPath {

  /** Environment variable for a directory of models that are not in the {@code mlp} directory. */
  public static final String DIRECTORY_ENVIRONMENT = "FFX_TORCHSCRIPT_DIR";

  private static final Logger logger = Logger.getLogger(TorchScriptModelPath.class.getName());

  private TorchScriptModelPath() {}

  /**
   * Resolve a model path, honoring the first nonblank configured system property.
   * Relative paths are checked in the working directory first, then under {@code mlp}, then under
   * {@value #DIRECTORY_ENVIRONMENT}.
   *
   * @param modelFileName Model filename relative to the default {@code mlp} directory.
   * @param propertyNames System properties that may specify an explicit model path, in priority
   *                      order.
   * @return The path of the model; under the FFX root's {@code mlp} directory if it was not found.
   */
  public static Path resolve(String modelFileName, String... propertyNames) {
    return resolve(modelFileName, null, propertyNames);
  }

  /**
   * Resolve a model path, checking system properties before Force Field properties.
   * Relative paths are checked in the working directory first, then under {@code mlp}, then under
   * {@value #DIRECTORY_ENVIRONMENT}.
   *
   * @param modelFileName Model filename relative to the default {@code mlp} directory.
   * @param forceField Force Field configuration, or {@code null}.
   * @param propertyNames System property names in priority order; corresponding Force Field
   *                      properties use the standard lowercase, hyphenated property form.
   * @return The path of the model; under the FFX root's {@code mlp} directory if it was not found.
   */
  public static Path resolve(String modelFileName, @Nullable ForceField forceField,
      String... propertyNames) {
    Path configured = resolveIfConfigured(forceField, propertyNames);
    return configured != null ? configured : resolveDefault(modelFileName);
  }

  /**
   * Resolve the path of an optional model, checking system properties before Force Field properties.
   *
   * @param forceField Force Field configuration, or {@code null}.
   * @param propertyNames System property names in priority order, as for
   *                      {@link #resolve(String, ForceField, String...)}.
   * @return The path of the model, or {@code null} if none of the properties is set.
   */
  @Nullable
  static Path resolveIfConfigured(@Nullable ForceField forceField, String... propertyNames) {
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
    return null;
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
    Path model = resolveDefault(modelFileName, basedir, workingDirectory);
    return resolveShared(model, modelFileName, System.getenv(DIRECTORY_ENVIRONMENT));
  }

  /**
   * Use the model in the shared directory if there is none in the {@code mlp} directory.
   *
   * @param model           The path under the {@code mlp} directory.
   * @param modelFileName   Model filename relative to either directory.
   * @param sharedDirectory The shared directory, or {@code null} or blank if there is none.
   * @return The first path that is a file, or {@code model} if neither is.
   */
  static Path resolveShared(Path model, String modelFileName, @Nullable String sharedDirectory) {
    if (sharedDirectory == null || sharedDirectory.isBlank() || Files.isRegularFile(model)) {
      return model;
    }
    Path shared = Paths.get(sharedDirectory).resolve(modelFileName).toAbsolutePath().normalize();
    if (Files.isRegularFile(shared)) {
      return shared;
    }
    logger.warning(String.format(" TorchScript model %s was not found in %s or in %s=%s.",
        modelFileName, model.getParent(), DIRECTORY_ENVIRONMENT, sharedDirectory));
    return model;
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
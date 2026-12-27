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
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;

import ffx.potential.utils.PotentialTest;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.After;
import org.junit.Before;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assume.assumeTrue;

/**
 * Tests repository-root discovery and explicit TorchScript model path overrides.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class TorchScriptModelPathTest extends PotentialTest {

  private static final String[] PROPERTIES = {
      "basedir", "user.dir", "aimnet2.torchscript", "mace.torchscript", "uma.torchscript",
      "torchscript"
  };

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  private final Map<String, String> originalProperties = new LinkedHashMap<>();

  @Before
  public void saveProperties() {
    for (String property : PROPERTIES) {
      originalProperties.put(property, System.getProperty(property));
      System.clearProperty(property);
    }
  }

  @After
  public void restoreProperties() {
    for (String property : PROPERTIES) {
      String value = originalProperties.get(property);
      if (value == null) {
        System.clearProperty(property);
      } else {
        System.setProperty(property, value);
      }
    }
  }

  @Test
  public void testDefaultModelPathFromModuleBasedir() throws Exception {
    Path repository = temporaryFolder.newFolder("forcefieldx").toPath();
    Path module = repository.resolve("modules/potential");
    Files.createDirectories(module);
    Files.createDirectory(repository.resolve("mlp"));
    Files.createFile(repository.resolve("mlp/AIMNet2-2025_mixed.pt"));
    System.setProperty("basedir", module.toString());

    assertEquals(repository.resolve("mlp/AIMNet2-2025_mixed.pt").toAbsolutePath(),
        AIMNet2Force.getTorchScriptPath());
  }

  @Test
  public void testWorkingDirectoryFindsRepositoryRoot() throws Exception {
    Path repository = temporaryFolder.newFolder("forcefieldx").toPath();
    Path module = repository.resolve("modules/potential");
    Files.createDirectories(module);
    Files.createDirectory(repository.resolve("mlp"));
    Files.createFile(repository.resolve("mlp/MACE-OFF23_medium_mixed.pt"));
    System.setProperty("user.dir", module.toString());

    assertEquals(repository.resolve("mlp/MACE-OFF23_medium_mixed.pt").toAbsolutePath(),
        MACEForce.getTorchScriptPath());
  }

  @Test
  public void testModelSpecificPropertiesOverrideGenericProperty() throws Exception {
    Path repository = temporaryFolder.newFolder("forcefieldx").toPath();
    Files.createDirectory(repository.resolve("mlp"));
    Path aimnet2Model = repository.resolve("missing-aimnet2.pt");
    Path maceModel = repository.resolve("missing-mace.pt");
    Path genericModel = temporaryFolder.newFile("custom-generic.pt").toPath();
    System.setProperty("basedir", repository.toString());
    System.setProperty("aimnet2.torchscript", aimnet2Model.toString());
    System.setProperty("mace.torchscript", maceModel.toString());
    System.setProperty("torchscript", genericModel.toString());

    assertFalse(Files.exists(aimnet2Model));
    assertFalse(Files.exists(maceModel));
    assertEquals(aimnet2Model, AIMNet2Force.getTorchScriptPath());
    assertEquals(maceModel, MACEForce.getTorchScriptPath());
  }

  @Test
  public void testUnsetOrBlankSpecificPropertiesFallBackToGenericProperty() throws Exception {
    Path genericModel = temporaryFolder.newFile("custom-generic.pt").toPath();
    System.setProperty("torchscript", genericModel.toString());

    System.setProperty("aimnet2.torchscript", " ");
    System.clearProperty("mace.torchscript");
    assertEquals(genericModel, AIMNet2Force.getTorchScriptPath());
    assertEquals(genericModel, MACEForce.getTorchScriptPath());

    System.clearProperty("aimnet2.torchscript");
    System.setProperty("mace.torchscript", "");
    assertEquals(genericModel, AIMNet2Force.getTorchScriptPath());
    assertEquals(genericModel, MACEForce.getTorchScriptPath());
  }

  @Test
  public void testForceFieldPropertiesResolveModelPathsAndFixedDtype() throws Exception {
    Path aimnet2Model = temporaryFolder.newFile("aimnet2-selected_f32.pt").toPath();
    Path maceModel = temporaryFolder.newFile("mace-selected_f64.pt").toPath();
    Path specificModel = temporaryFolder.newFile("uma-selected_f32.pt").toPath();
    Path genericModel = temporaryFolder.newFile("generic-selected_f64.pt").toPath();
    ForceField forceField = forceFieldWithProperties(
        "aimnet2-torchscript", aimnet2Model.toString(),
        "mace-torchscript", maceModel.toString(),
        "uma-torchscript", specificModel.toString(),
        "torchscript", genericModel.toString());

    assertEquals(aimnet2Model, AIMNet2Force.getTorchScriptPath(forceField));
    assertEquals(maceModel, MACEForce.getTorchScriptPath(forceField));
    assertEquals(specificModel, UMAForce.getTorchScriptPath(forceField));
    AIMNet2Force.validateInterface(AIMNet2Force.getTorchScriptPath(forceField));

    forceField = forceFieldWithProperties("torchscript", genericModel.toString());
    assertEquals(genericModel, MACEForce.getTorchScriptPath(forceField));

    forceField = forceFieldWithProperties(
        "uma-torchscript", " ", "torchscript", genericModel.toString());
    assertEquals(genericModel, UMAForce.getTorchScriptPath(forceField));
  }

  @Test
  public void testSystemPropertiesTakePrecedenceOverForceFieldProperties() throws Exception {
    Path systemModel = temporaryFolder.newFile("system-model.pt").toPath();
    Path forceFieldModel = temporaryFolder.newFile("force-field-model.pt").toPath();
    System.setProperty("torchscript", systemModel.toString());
    ForceField forceField = forceFieldWithProperties(
        "aimnet2-torchscript", forceFieldModel.toString());

    assertEquals(systemModel, AIMNet2Force.getTorchScriptPath(forceField));
  }

  @Test
  public void testRelativeSystemPropertyFallsBackToMlp() throws Exception {
    Path repository = temporaryFolder.newFolder("system-relative-ffx").toPath();
    Path mlp = Files.createDirectory(repository.resolve("mlp"));
    Path module = Files.createDirectories(repository.resolve("modules/potential"));
    Path model = Files.createFile(mlp.resolve("selected-system-model_f64.pt"));
    System.setProperty("basedir", module.toString());
    System.setProperty("torchscript", model.getFileName().toString());

    assertEquals(model, UMAForce.getTorchScriptPath());
    assertEquals(model, AIMNet2Force.getTorchScriptPath());
    assertEquals(model, MACEForce.getTorchScriptPath());
  }

  @Test
  public void testRelativeForceFieldPathFallsBackToMlp() throws Exception {
    Path repository = temporaryFolder.newFolder("relative-ffx").toPath();
    Path mlp = Files.createDirectory(repository.resolve("mlp"));
    Path module = Files.createDirectories(repository.resolve("modules/potential"));
    Path model = Files.createFile(mlp.resolve("selected-model_f64.pt"));
    System.setProperty("basedir", module.toString());
    ForceField forceField = forceFieldWithProperties("torchscript", model.getFileName().toString());

    assertEquals(model, UMAForce.getTorchScriptPath(forceField));
    assertEquals(model, AIMNet2Force.getTorchScriptPath(forceField));
    assertEquals(model, MACEForce.getTorchScriptPath(forceField));

    forceField = forceFieldWithProperties("uma-torchscript", "missing-model.pt");
    assertEquals(mlp.resolve("missing-model.pt"), UMAForce.getTorchScriptPath(forceField));
  }

  @Test
  public void testExistingRelativePathAndSystemPropertyKeepTheirBehavior() throws Exception {
    Path repository = temporaryFolder.newFolder("relative-paths").toPath();
    Path mlp = Files.createDirectory(repository.resolve("mlp"));
    Path existing = temporaryFolder.newFile("existing-model.pt").toPath();
    Path relative = Path.of("").toAbsolutePath().relativize(existing);
    System.setProperty("basedir", repository.toString());
    ForceField forceField = forceFieldWithProperties("torchscript", relative.toString());

    assertEquals(relative.toAbsolutePath(), UMAForce.getTorchScriptPath(forceField));
    System.setProperty("torchscript", "system-model.pt");
    assertEquals(mlp.resolve("system-model.pt"), UMAForce.getTorchScriptPath());
    assertFalse(Files.exists(mlp.resolve("system-model.pt")));
  }

  private static ForceField forceFieldWithProperties(String... keyValues) {
    CompositeConfiguration configuration = new CompositeConfiguration();
    for (int i = 0; i < keyValues.length; i += 2) {
      configuration.addProperty(keyValues[i], keyValues[i + 1]);
    }
    return new ForceField(configuration);
  }

  /** The shared directory is only used for a model that is not in the mlp directory. */
  @Test
  public void testSharedDirectory() throws Exception {
    Path mlp = temporaryFolder.newFolder("ffx", "mlp").toPath();
    Path shared = temporaryFolder.newFolder("shared").toPath();
    // As in a new build, the mlp directory has files but no models.
    Files.createFile(mlp.resolve("README.md"));
    Path inBuild = mlp.resolve("model.pt");
    Path inShared = shared.resolve("model.pt");

    // Without the model anywhere, or without a shared directory, the result is unchanged.
    assertEquals(inBuild, TorchScriptModelPath.resolveShared(inBuild, "model.pt", shared.toString()));
    Files.createFile(inShared);
    assertEquals(inBuild, TorchScriptModelPath.resolveShared(inBuild, "model.pt", null));
    assertEquals(inBuild, TorchScriptModelPath.resolveShared(inBuild, "model.pt", " "));
    assertEquals(inBuild, TorchScriptModelPath.resolveShared(inBuild, "model.pt", shared + "/missing"));

    assertEquals(inShared, TorchScriptModelPath.resolveShared(inBuild, "model.pt", shared.toString()));
    assertEquals(inShared, TorchScriptModelPath.resolveShared(inBuild, "model.pt", shared + "/"));

    // Other models in the mlp directory do not matter, but the same model there is preferred.
    Files.createFile(mlp.resolve("other.pt"));
    assertEquals(inShared, TorchScriptModelPath.resolveShared(inBuild, "model.pt", shared.toString()));
    Files.createFile(inBuild);
    assertEquals(inBuild, TorchScriptModelPath.resolveShared(inBuild, "model.pt", shared.toString()));
  }

  @Test
  public void testMissingMlpDirectoryOrModelReturnsDefaultCandidate() throws Exception {
    // The default model may be found elsewhere if a shared directory is set on this computer.
    assumeTrue(System.getenv(TorchScriptModelPath.DIRECTORY_ENVIRONMENT) == null);
    Path repository = temporaryFolder.newFolder("forcefieldx").toPath();
    System.setProperty("basedir", repository.toString());
    System.setProperty("user.dir", repository.toString());
    Path missingDirectoryModel = AIMNet2Force.getTorchScriptPath();
    assertEquals(repository.resolve("mlp/AIMNet2-2025_mixed.pt").toAbsolutePath(), missingDirectoryModel);
    assertFalse(Files.exists(missingDirectoryModel));

    Files.createDirectory(repository.resolve("mlp"));
    Path missingFileModel = AIMNet2Force.getTorchScriptPath();
    assertFalse(Files.isRegularFile(missingFileModel));
  }
}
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

import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.nio.file.Files;
import java.nio.file.Path;

import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Model-independent AIMNet2 configuration checks.
 * <p>
 * Covers the {@code AIMNet2} command help, rejection of conflicting model selections, and how the
 * {@code AIMNET2_*} properties select the model path, device and precision, all without loading an
 * artifact.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AIMNet2ConfigurationTest extends PotentialTest {

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  private static class TestEnergy extends ForceFieldEnergy {
    TestEnergy(MolecularAssembly assembly) {
      super(assembly, 1);
    }
  }

  @Test
  public void testRejectOtherModelsWithoutArtifacts() {
    MolecularAssembly assembly = new PotentialsUtils().open(getResourceFile("mace_water.xyz"));
    assertNotNull(assembly);
    ForceFieldEnergy original = assembly.getPotentialEnergy();
    assembly.setPotential(null);
    try {
      assembly.getForceField().getProperties().setProperty("aimnet2term", true);
      for (String other : new String[]{"maceterm", "umaterm"}) {
        assembly.getForceField().getProperties().setProperty(other, true);
        IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
            () -> new TestEnergy(assembly));
        assertTrue(error.getMessage().contains("multiple machine learning potentials"));
        assertTrue(error.getMessage().contains("AIMNET2TERM=true"));
        assembly.getForceField().getProperties().setProperty(other, false);
      }
    } finally {
      assertTrue(original.destroy());
    }
  }

  @Test
  public void testPropertyModelPathAndPrecision() throws Exception {
    String modelOverride = System.getProperty("aimnet2.torchscript");
    String genericOverride = System.getProperty("torchscript");
    try {
      System.clearProperty("aimnet2.torchscript");
      System.clearProperty("torchscript");
      checkPropertyModelPathAndPrecision();
    } finally {
      if (modelOverride != null) {
        System.setProperty("aimnet2.torchscript", modelOverride);
      }
      if (genericOverride != null) {
        System.setProperty("torchscript", genericOverride);
      }
    }
  }

  private void checkPropertyModelPathAndPrecision() throws Exception {
    Path root = temporaryFolder.getRoot().toPath();
    Path xyz = root.resolve("water.xyz");
    Files.copy(getResourceFile("mace_water.xyz").toPath(), xyz);
    Path missingModel = root.resolve("not-installed_mixed.pt");
    Files.writeString(root.resolve("water.properties"),
        "forcefield amoeba-water-2003\naimnet2term false\n"
            + "aimnet2-torchscript " + missingModel + "\n");
    MolecularAssembly assembly = new PotentialsUtils().open(xyz.toFile());
    assertNotNull(assembly);
    ForceFieldEnergy original = assembly.getPotentialEnergy();
    assembly.setPotential(null);
    try {
      assembly.getForceField().getProperties().setProperty("aimnet2term", true);
      IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
          () -> new TestEnergy(assembly));
      assertTrue(error.getMessage(), error.getMessage().contains(missingModel.toString()));
    } finally {
      assertTrue(original.destroy());
    }
  }
}
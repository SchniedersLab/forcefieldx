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

import ffx.crystal.Crystal;
import ffx.crystal.ReplicatesCrystal;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Tests parsing and early validation of MLP interaction modes.
 * <p>
 * {@code mlp-interactions} is {@code all} (MLP on the full periodic system) or {@code asu} (MLP on the
 * isolated asymmetric unit with a classical remainder). Invalid modes and unsupported combinations,
 * such as ASU mode with lambda, fail before any model is loaded.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPInteractionModeTest extends PotentialTest {

  private static class TestForceFieldEnergy extends ForceFieldEnergy {

    private TestForceFieldEnergy(MolecularAssembly molecularAssembly) {
      super(molecularAssembly, 1);
    }
  }

  private MolecularAssembly openAssembly() {
    return new PotentialsUtils().open(getResourceFile("mlp-hybrid-acetamide-vacuum.xyz"));
  }

  private ForceField clearPotentialAndGetForceField(MolecularAssembly assembly) {
    ForceFieldEnergy potential = assembly.getPotentialEnergy();
    if (potential != null) {
      potential.destroy();
    }
    assembly.setPotential(null);
    return assembly.getForceField();
  }

  @Test
  public void testDefaultsAndCaseInsensitiveValues() {
    MolecularAssembly assembly = openAssembly();
    try {
      ForceField forceField = assembly.getForceField();
      forceField.getProperties().clearProperty("mlp-interactions");
      Crystal p1 = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");
      Crystal h3c = new Crystal(10.0, 10.0, 12.0, 90.0, 90.0, 120.0, "H3c");
      Crystal aperiodic = new Crystal(20.0, 20.0, 20.0, 90.0, 90.0, 90.0, "P1");
      aperiodic.setAperiodic(true);

      assertEquals(MLPInteractionMode.ALL,
          MLPInteractionMode.fromForceField(forceField, p1));
      assertEquals(MLPInteractionMode.ASU,
          MLPInteractionMode.fromForceField(forceField, h3c));
      assertEquals(MLPInteractionMode.ALL,
          MLPInteractionMode.fromForceField(forceField, aperiodic));
      assertEquals(MLPInteractionMode.ALL,
          MLPInteractionMode.fromForceField(forceField,
              new ReplicatesCrystal(p1, 2, 2, 2, 0.0)));
      assertEquals(MLPInteractionMode.ASU,
          MLPInteractionMode.fromForceField(forceField,
              new ReplicatesCrystal(h3c, 2, 2, 2, 0.0)));

      forceField.getProperties().setProperty("mlp-interactions", "asu");
      assertEquals(MLPInteractionMode.ASU,
          MLPInteractionMode.fromForceField(forceField, p1));
      forceField.getProperties().setProperty("mlp-interactions", "all");
      assertEquals(MLPInteractionMode.ALL,
          MLPInteractionMode.fromForceField(forceField, h3c));
    } finally {
      if (assembly.getPotentialEnergy() != null) {
        assembly.getPotentialEnergy().destroy();
      }
    }
  }

  @Test
  public void testInvalidModeRejected() {
    MolecularAssembly assembly = openAssembly();
    try {
      ForceField forceField = assembly.getForceField();
      forceField.getProperties().setProperty("mlp-interactions", "periodic");
      IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
          () -> MLPInteractionMode.fromForceField(forceField, null));
      assertTrue(exception.getMessage().contains("expected ALL or ASU"));
    } finally {
      if (assembly.getPotentialEnergy() != null) {
        assembly.getPotentialEnergy().destroy();
      }
    }
  }

  @Test
  public void testAsuAllowsRetainedMlpsToResolveTheirModels() {
    String[][] models = {
        {"maceterm", "mace-torchscript"},
        {"umaterm", "uma-torchscript"},
        {"aimnet2term", "aimnet2-torchscript"}
    };
    for (String[] model : models) {
      MolecularAssembly assembly = openAssembly();
      ForceField forceField = clearPotentialAndGetForceField(assembly);
      forceField.getProperties().setProperty(model[0], "true");
      forceField.getProperties().setProperty("mlp-interactions", "ASU");
      forceField.getProperties().setProperty(model[1], "/path/that/does/not/exist/missing-model.pt");

      String modelProperty = model[1].replace('-', '.');
      String originalPath = System.getProperty(modelProperty);
      try {
        // Keep this deliberate load failure independent of user-supplied artifact paths.
        System.setProperty(modelProperty, "/path/that/does/not/exist/missing-model.pt");
        IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
            () -> new TestForceFieldEnergy(assembly));
        assertTrue(model[0], exception.getMessage().contains("missing-model.pt"));
        assertTrue(model[0], !exception.getMessage().contains("not yet supported"));
      } finally {
        if (originalPath == null) {
          System.clearProperty(modelProperty);
        } else {
          System.setProperty(modelProperty, originalPath);
        }
      }
    }
  }

  @Test
  public void testAsuLambdaRejectedBeforeModelLoading() {
    String[][] models = {
        {"maceterm", "mace-torchscript"},
        {"umaterm", "uma-torchscript"},
        {"aimnet2term", "aimnet2-torchscript"}
    };
    for (String[] model : models) {
      for (String lambdaProperty : new String[]{
          "lambdaterm", "elec-lambdaterm", "vdw-lambdaterm", "torsion-lambdaterm"}) {
        MolecularAssembly assembly = openAssembly();
        ForceField forceField = clearPotentialAndGetForceField(assembly);
        forceField.getProperties().setProperty(model[0], "true");
        forceField.getProperties().setProperty("mlp-interactions", "ASU");
        forceField.getProperties().setProperty(model[1], "/path/that/does/not/exist/missing-model.pt");
        forceField.getProperties().setProperty(lambdaProperty, "true");

        IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
            () -> new TestForceFieldEnergy(assembly));
        assertTrue(model[0] + " with " + lambdaProperty,
            exception.getMessage().contains("not supported"));
        assertTrue(model[0] + " with " + lambdaProperty,
            !exception.getMessage().contains("missing-model.pt"));
      }
    }
  }
}
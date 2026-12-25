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

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;
import java.nio.file.Path;

import ffx.potential.utils.PotentialTest;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

/**
 * Tests MLPForce construction policy without requiring model artifacts.
 * <p>
 * Invalid configuration (dtype other than float64, unsupported AIMNet2 charge) must be rejected
 * <em>before</em> the artifact is looked up, so users see the configuration error, not "model not found".
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPForceConstructionTest extends PotentialTest {

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  @Test
  public void testNoModelDoesNotResolveConfiguration() {
    ForceField forceField = forceField(
        "aimnet2-torchscript", "/missing/aimnet2.pt");

    assertNull(MLPForce.create(MLPForce.Model.NONE, null, null, forceField));
  }

  @Test
  public void testUnsupportedAimnetChargeIsRejectedBeforeLoadingArtifact() {
    Path missingModel = temporaryFolder.getRoot().toPath().resolve("missing-aimnet2_mixed.pt");
    ForceField forceField = forceField(
        "aimnet2-torchscript", missingModel.toString(),
        "aimnet2-charge", "1.0");

    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
        () -> MLPForce.create(MLPForce.Model.AIMNET2, new Atom[0], null, forceField));
    assertTrue(exception.getMessage(), exception.getMessage().contains("only neutral systems"));
    assertFalse(exception.getMessage(), exception.getMessage().contains("not found"));
  }

  private static ForceField forceField(String... properties) {
    CompositeConfiguration configuration = new CompositeConfiguration();
    for (int i = 0; i < properties.length; i += 2) {
      configuration.addProperty(properties[i], properties[i + 1]);
    }
    return new ForceField(configuration);
  }
}
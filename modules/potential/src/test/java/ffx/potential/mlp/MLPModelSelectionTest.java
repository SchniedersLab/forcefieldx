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
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Tests for selecting the configured machine-learning potential.
 * <p>
 * {@code MACETERM}, {@code UMATERM} and {@code AIMNET2TERM} each select one model; enabling more than
 * one is a configuration error that names all three flags.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPModelSelectionTest {

  @Test
  public void testNoModelAndExplicitlyDisabledModels() {
    assertEquals(MLPForce.Model.NONE,
        MLPForce.selectModel(new ForceField(new CompositeConfiguration())));

    CompositeConfiguration properties = new CompositeConfiguration();
    properties.addProperty("maceterm", false);
    properties.addProperty("umaterm", false);
    properties.addProperty("aimnet2term", false);
    assertEquals(MLPForce.Model.NONE, MLPForce.selectModel(new ForceField(properties)));
  }

  @Test
  public void testEachModelCanBeSelectedIndependently() {
    assertModelSelection("maceterm", MLPForce.Model.MACE);
    assertModelSelection("umaterm", MLPForce.Model.UMA);
    assertModelSelection("aimnet2term", MLPForce.Model.AIMNET2);
  }

  @Test
  public void testConflictingModelSelectionsAreRejected() {
    assertConflict("maceterm", "umaterm", "MACETERM=true, UMATERM=true, AIMNET2TERM=false");
    assertConflict("maceterm", "aimnet2term", "MACETERM=true, UMATERM=false, AIMNET2TERM=true");
    assertConflict("umaterm", "aimnet2term", "MACETERM=false, UMATERM=true, AIMNET2TERM=true");
    assertConflict("maceterm", "umaterm", "MACETERM=true, UMATERM=true, AIMNET2TERM=true",
        "aimnet2term");
  }

  private void assertModelSelection(String property, MLPForce.Model expected) {
    CompositeConfiguration properties = new CompositeConfiguration();
    properties.addProperty(property, true);
    assertEquals(expected, MLPForce.selectModel(new ForceField(properties)));
  }

  private void assertConflict(String first, String second, String messagePart) {
    assertConflict(first, second, messagePart, null);
  }

  private void assertConflict(String first, String second, String messagePart, String third) {
    CompositeConfiguration properties = new CompositeConfiguration();
    properties.addProperty(first, true);
    properties.addProperty(second, true);
    if (third != null) {
      properties.addProperty(third, true);
    }
    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
        () -> MLPForce.selectModel(new ForceField(properties)));
    assertTrue(exception.getMessage(), exception.getMessage().contains(messagePart));
    assertTrue(exception.getMessage(), exception.getMessage().startsWith(
        "Cannot enable multiple machine learning potentials simultaneously"));
  }

  @Test
  public void testDeviceDescription() {
    org.junit.Assert.assertEquals("CPU", ffx.potential.mlp.MLPDevice.describe(ai.djl.Device.cpu()));
    org.junit.Assert.assertEquals("CUDA:0", ffx.potential.mlp.MLPDevice.describe(ai.djl.Device.gpu(0)));
    org.junit.Assert.assertEquals("CUDA:1", ffx.potential.mlp.MLPDevice.describe(ai.djl.Device.gpu(1)));
  }
}

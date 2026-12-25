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
import ffx.potential.parameters.ForceField;
import java.util.ArrayList;
import java.util.List;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;

import ffx.potential.utils.PotentialTest;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Tests resolving MLP interaction policies independently of model artifacts.
 * <p>
 * The default policy depends on the crystal boundary (P1 versus non-P1 versus aperiodic); explicit
 * {@code mlp-interactions} settings override it, and lambda support depends on both model and mode.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPInteractionPolicyTest extends PotentialTest {

  @Test
  public void testDefaultPolicyForCrystalBoundaries() {
    ForceField forceField = forceField(null);
    Crystal p1 = crystal("P1", false);
    Crystal nonP1 = crystal("H3c", false);
    Crystal aperiodic = crystal("P1", true);

    MLPForce.InteractionPolicy p1Policy = policy(forceField, MLPForce.Model.MACE, p1, false);
    assertEquals(MLPInteractionMode.ALL, p1Policy.mode());
    assertTrue(p1Policy.replacesAllClassicalInteractions());
    assertSame(p1, p1Policy.getMlpCrystal(p1));

    MLPForce.InteractionPolicy nonP1Policy =
        policy(forceField, MLPForce.Model.MACE, nonP1, false);
    assertEquals(MLPInteractionMode.ASU, nonP1Policy.mode());
    assertFalse(nonP1Policy.replacesAllClassicalInteractions());
    assertNull(nonP1Policy.getMlpCrystal(nonP1));

    MLPForce.InteractionPolicy aperiodicPolicy =
        policy(forceField, MLPForce.Model.MACE, aperiodic, false);
    assertEquals(MLPInteractionMode.ALL, aperiodicPolicy.mode());
    assertTrue(aperiodicPolicy.replacesAllClassicalInteractions());
    assertSame(aperiodic, aperiodicPolicy.getMlpCrystal(aperiodic));

    MLPForce.InteractionPolicy noBoundaryPolicy =
        policy(forceField, MLPForce.Model.MACE, null, false);
    assertEquals(MLPInteractionMode.ALL, noBoundaryPolicy.mode());
    assertTrue(noBoundaryPolicy.replacesAllClassicalInteractions());
    assertNull(noBoundaryPolicy.getMlpCrystal(null));
  }

  @Test
  public void testExplicitModesOverrideCrystalDefaults() {
    Crystal p1 = crystal("P1", false);
    Crystal nonP1 = crystal("H3c", false);

    MLPForce.InteractionPolicy explicitAsu =
        policy(forceField("ASU"), MLPForce.Model.UMA, p1, false);
    assertEquals(MLPInteractionMode.ASU, explicitAsu.mode());
    assertFalse(explicitAsu.replacesAllClassicalInteractions());
    assertNull(explicitAsu.getMlpCrystal(p1));

    MLPForce.InteractionPolicy explicitAll =
        policy(forceField("all"), MLPForce.Model.AIMNET2, nonP1, false);
    assertEquals(MLPInteractionMode.ALL, explicitAll.mode());
    assertTrue(explicitAll.replacesAllClassicalInteractions());
    assertSame(nonP1, explicitAll.getMlpCrystal(nonP1));

    Crystal aperiodic = crystal("P1", true);
    MLPForce.InteractionPolicy aperiodicAsu =
        policy(forceField("ASU"), MLPForce.Model.MACE, aperiodic, false);
    assertEquals(MLPInteractionMode.ASU, aperiodicAsu.mode());
    assertTrue(aperiodicAsu.replacesAllClassicalInteractions());
    assertNull(aperiodicAsu.getMlpCrystal(aperiodic));
  }

  @Test
  public void testLambdaCompatibilityDependsOnModelAndMode() {
    ForceField asu = forceField("ASU");
    Crystal p1 = crystal("P1", false);
    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
        () -> policy(asu, MLPForce.Model.MACE, p1, true));
    assertTrue(exception.getMessage().contains("not supported with mlp-interactions ASU"));

    MLPForce.InteractionPolicy disabled = policy(asu, MLPForce.Model.NONE, p1, true);
    assertEquals(MLPInteractionMode.ASU, disabled.mode());
    assertFalse(disabled.replacesAllClassicalInteractions());

    MLPForce.InteractionPolicy defaultNonP1Disabled =
        policy(forceField(null), MLPForce.Model.NONE, crystal("H3c", false), true);
    assertEquals(MLPInteractionMode.ASU, defaultNonP1Disabled.mode());
    assertFalse(defaultNonP1Disabled.replacesAllClassicalInteractions());

    MLPForce.InteractionPolicy allMode =
        policy(forceField("ALL"), MLPForce.Model.MACE, p1, true);
    assertTrue(allMode.replacesAllClassicalInteractions());
  }

  @Test
  public void testDefaultChoiceLoggingIsLimitedToEnabledNonP1Models() {
    Crystal nonP1 = crystal("H3c", false);
    Crystal p1 = crystal("P1", false);
    Crystal aperiodic = crystal("P1", true);

    List<String> nonP1Messages = resolveAndCaptureMessages(
        forceField(null), MLPForce.Model.MACE, nonP1);
    assertEquals(1, nonP1Messages.size());
    assertTrue(nonP1Messages.get(0).contains("Defaulting mlp-interactions to ASU"));

    assertTrue(resolveAndCaptureMessages(forceField(null), MLPForce.Model.MACE, p1).isEmpty());
    assertTrue(resolveAndCaptureMessages(forceField(null), MLPForce.Model.MACE, aperiodic).isEmpty());
    assertTrue(resolveAndCaptureMessages(forceField(null), MLPForce.Model.NONE, nonP1).isEmpty());
    assertTrue(resolveAndCaptureMessages(forceField("ASU"), MLPForce.Model.MACE, nonP1).isEmpty());
  }

  private static MLPForce.InteractionPolicy policy(ForceField forceField, MLPForce.Model model,
                                                   Crystal crystal, boolean anyLambdaTerm) {
    return MLPForce.resolveInteractionPolicy(forceField, model, crystal, anyLambdaTerm);
  }

  private static ForceField forceField(String mode) {
    CompositeConfiguration properties = new CompositeConfiguration();
    if (mode != null) {
      properties.addProperty("mlp-interactions", mode);
    }
    return new ForceField(properties);
  }

  private static Crystal crystal(String spaceGroup, boolean aperiodic) {
    Crystal crystal = new Crystal(20.0, 20.0, 20.0, 90.0, 90.0, 90.0, spaceGroup);
    crystal.setAperiodic(aperiodic);
    return crystal;
  }

  private static List<String> resolveAndCaptureMessages(ForceField forceField,
                                                        MLPForce.Model model,
                                                        Crystal crystal) {
    Logger logger = Logger.getLogger(MLPForce.class.getName());
    Level originalLevel = logger.getLevel();
    boolean originalUseParentHandlers = logger.getUseParentHandlers();
    List<String> messages = new ArrayList<>();
    Handler handler = new Handler() {
      @Override
      public void publish(LogRecord record) {
        if (record != null && isLoggable(record)) {
          messages.add(record.getMessage());
        }
      }

      @Override
      public void flush() {}

      @Override
      public void close() {}
    };
    handler.setLevel(Level.ALL);
    logger.addHandler(handler);
    logger.setLevel(Level.ALL);
    logger.setUseParentHandlers(false);
    try {
      policy(forceField, model, crystal, false);
      return messages;
    } finally {
      logger.removeHandler(handler);
      logger.setLevel(originalLevel);
      logger.setUseParentHandlers(originalUseParentHandlers);
    }
  }
}
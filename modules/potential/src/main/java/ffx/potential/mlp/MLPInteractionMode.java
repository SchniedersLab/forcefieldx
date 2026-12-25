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

import java.util.Locale;

/**
 * Defines which interactions are evaluated by a machine-learning potential.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public enum MLPInteractionMode {
  /**
   * The MLP evaluates all interactions in the modeled system.
   */
  ALL,
  /**
   * The MLP evaluates the isolated asymmetric unit; classical terms provide the periodic remainder.
   */
  ASU;

  /**
   * Resolve the configured interaction mode.
   *
   * @param forceField Force-field properties.
   * @param crystal    The original unit-cell boundary conditions.
   * @return The resolved interaction mode.
   */
  public static MLPInteractionMode fromForceField(ForceField forceField, Crystal crystal) {
    String value = forceField.getString("MLP_INTERACTIONS", null);
    if (value == null) {
      Crystal unitCell = crystal == null ? null : crystal.getUnitCell();
      return unitCell == null || unitCell.aperiodic() || unitCell.spaceGroup.number == 1
          ? ALL : ASU;
    }
    try {
      return valueOf(value.trim().toUpperCase(Locale.ROOT));
    } catch (IllegalArgumentException | NullPointerException e) {
      throw new IllegalArgumentException(
          "Invalid mlp-interactions value '" + value + "'; expected ALL or ASU.", e);
    }
  }

  /**
   * Returns whether this mode evaluates the isolated asymmetric unit.
   *
   * @return True for {@link #ASU}.
   */
  public boolean isAsu() {
    return this == ASU;
  }
}
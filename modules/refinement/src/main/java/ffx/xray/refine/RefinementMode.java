//******************************************************************************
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
//******************************************************************************
package ffx.xray.refine;

import java.util.logging.Logger;

import static ffx.potential.parameters.ForceField.toEnumForm;
import static java.lang.String.format;

/**
 * Different refinement mode selection types.
 */
public enum RefinementMode {

  /**
   * refine B factors only (if anisotropic, refined as such)
   */
  BFACTORS,
  /**
   * refine B factors and occupancies
   */
  BFACTORS_AND_OCCUPANCIES,
  /**
   * refine coordinates only
   */
  COORDINATES,
  /**
   * refine coordinates and B factors (if anisotropic, refined as such)
   */
  COORDINATES_AND_BFACTORS,
  /**
   * refine all
   */
  COORDINATES_AND_BFACTORS_AND_OCCUPANCIES,
  /**
   * refine coordinates and occupancies
   */
  COORDINATES_AND_OCCUPANCIES,
  /**
   * refine occupancies only (alternate conformers are constrained)
   */
  OCCUPANCIES;

  /**
   * Determines whether the refinement mode includes coordinates.
   *
   * @return true if the refinement mode involves coordinates, false otherwise.
   */
  public boolean includesCoordinates() {
    return this == COORDINATES ||
        this == COORDINATES_AND_BFACTORS ||
        this == COORDINATES_AND_OCCUPANCIES ||
        this == COORDINATES_AND_BFACTORS_AND_OCCUPANCIES;
  }

  /**
   * Determines whether the refinement mode includes B-factors.
   *
   * @return true if the refinement mode involves B-factors, false otherwise.
   */
  public boolean includesBFactors() {
    return this == BFACTORS ||
        this == BFACTORS_AND_OCCUPANCIES ||
        this == COORDINATES_AND_BFACTORS ||
        this == COORDINATES_AND_BFACTORS_AND_OCCUPANCIES;
  }

  /**
   * Determines whether the refinement mode includes occupancies.
   *
   * @return true if the refinement mode involves occupancies, false otherwise.
   */
  public boolean includesOccupancies() {
    return this == OCCUPANCIES ||
        this == BFACTORS_AND_OCCUPANCIES ||
        this == COORDINATES_AND_OCCUPANCIES ||
        this == COORDINATES_AND_BFACTORS_AND_OCCUPANCIES;
  }

  public String toString() {
    return switch (this) {
      case BFACTORS -> " Mode: B-Factors";
      case BFACTORS_AND_OCCUPANCIES -> " Mode: B-Factors and Occupancies";
      case COORDINATES -> " Mode: Coordinates";
      case COORDINATES_AND_BFACTORS -> " Mode: Coordinates and B-Factors";
      case COORDINATES_AND_BFACTORS_AND_OCCUPANCIES -> " Mode: Coordinates, B-Factors and Occupancies";
      case COORDINATES_AND_OCCUPANCIES -> " Mode: Coordinates and Occupancies";
      case OCCUPANCIES -> " Mode: Occupancies";
    };
  }

  /**
   * Returns the default epsilon value for the current refinement mode.
   *
   * @return The default epsilon value for the current refinement mode.
   */
  public double getDefaultEps() {
    return getDefaultEps(false);
  }

  /**
   * Returns the default epsilon value for the current refinement mode.
   * The returned value depends on whether the refinement mode includes anisotropic
   * displacement parameters (ANISOU) and the specific refinement mode.
   *
   * @param hasAnisou Indicates whether the refinement mode includes anisotropic displacement parameters.
   * @return The default epsilon value for the current refinement mode.
   */
  public double getDefaultEps(boolean hasAnisou) {
    return switch (this) {
      case BFACTORS, BFACTORS_AND_OCCUPANCIES -> {
        if (hasAnisou) {
          yield 20.0;
        } else {
          yield 0.01;
        }
      }
      case COORDINATES -> 0.4;
      case COORDINATES_AND_BFACTORS, COORDINATES_AND_BFACTORS_AND_OCCUPANCIES -> {
        if (hasAnisou) {
          yield 20.0;
        } else {
          yield 0.2;
        }
      }
      case COORDINATES_AND_OCCUPANCIES -> 0.2;
      case OCCUPANCIES -> 0.1;
    };
  }

  /**
   * Parse a string into a refinement mode.
   *
   * @param mode Refinement mode string.
   * @return An instance of RefinementMode.
   */
  public static RefinementMode parseMode(String mode) {
    try {
      return RefinementMode.valueOf(toEnumForm(mode));
    } catch (Exception e) {
      Logger logger = Logger.getLogger(RefinementMode.class.getName());
      logger.info(format(" Could not parse %s as a refinement mode; defaulting to coordinates.", mode));
      return RefinementMode.COORDINATES;
    }
  }

}

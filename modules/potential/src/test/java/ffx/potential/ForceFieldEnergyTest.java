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
package ffx.potential;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import ffx.potential.utils.EnergyException;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Test;

/**
 * Test the ForceFieldEnergy class.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ForceFieldEnergyTest extends PotentialTest {

  /**
   * Coordinates of an unstable simulation must cause an exception. Without it, the neighbor list never finishes
   * moving an atom that is extremely far away into the unit cell.
   */
  @Test
  public void testExtremeCoordinates() {
    MolecularAssembly assembly = new PotentialsUtils().openQuietly(getResourcePath("watertiny.xyz"));
    ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
    double[] x = forceFieldEnergy.getCoordinates(new double[forceFieldEnergy.getNumberOfVariables()]);
    double[] g = new double[x.length];
    double energy = forceFieldEnergy.energyAndGradient(x, g);
    for (double extreme : new double[]{1.0e20, -1.0e20, Double.NaN, Double.POSITIVE_INFINITY}) {
      double[] extremeX = x.clone();
      extremeX[4] = extreme;
      assertThrows(EnergyException.class, () -> forceFieldEnergy.energyAndGradient(extremeX, g));
      assertThrows(EnergyException.class, () -> forceFieldEnergy.energy(extremeX));
    }
    // The energy can be computed again.
    assertEquals(energy, forceFieldEnergy.energyAndGradient(x, g), 1.0e-6);
    forceFieldEnergy.destroy();
  }
}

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
package ffx.algorithms.dynamics;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.crystal.Crystal;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.MSNode;
import ffx.potential.utils.PotentialsUtils;
import java.util.List;
import org.junit.Test;

/**
 * Test the Monte Carlo Barostat.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class BarostatTest extends AlgorithmsTest {

  /**
   * Once a move is accepted, the coordinates passed in by the caller (e.g., the integrator) must hold
   * the molecules at their new positions: the fractional coordinates of each center of mass are
   * constant, and molecules move as rigid bodies. The energy and gradient must be consistent with
   * both the new unit cell and the new coordinates.
   */
  @Test
  public void testAcceptedMoves() {
    MolecularAssembly assembly =
        new PotentialsUtils().openQuietly(getResourcePath("watertiny.xyz"));
    ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
    Barostat barostat = new Barostat(assembly, forceFieldEnergy);
    barostat.setMeanBarostatInterval(1);
    barostat.setMaxVolumeMove(10.0);
    barostat.setMinDensity(0.5);
    barostat.setMaxDensity(2.0);

    int n = forceFieldEnergy.getNumberOfVariables();
    double[] x = forceFieldEnergy.getCoordinates(new double[n]);
    double[] g = new double[n];
    double[] expectedGradient = new double[n];
    // Includes water molecules.
    List<MSNode> molecules = assembly.getNodeList();
    assertEquals("Number of water molecules", 27, molecules.size());

    int accepted = 0;
    for (int attempt = 0; attempt < 100 && accepted < 5; attempt++) {
      double[] previousX = x.clone();
      double previousVolume = forceFieldEnergy.getCrystal().getUnitCell().volume;
      double[][] previousCenters = fractionalCenters(molecules, x, forceFieldEnergy.getCrystal());

      double energy = barostat.energyAndGradient(x, g);

      Crystal crystal = forceFieldEnergy.getCrystal();
      if (crystal.getUnitCell().volume == previousVolume) {
        assertArrayEquals("A rejected move changed the coordinates", previousX, x, 0.0);
        continue;
      }
      accepted++;

      double[][] centers = fractionalCenters(molecules, x, crystal);
      for (int m = 0; m < molecules.size(); m++) {
        assertArrayEquals("Fractional center of mass", previousCenters[m], centers[m], 1.0e-9);
        // Every atom of a molecule is translated by the same vector.
        List<Atom> atoms = molecules.get(m).getAtomList();
        int first = 3 * (atoms.getFirst().getIndex() - 1);
        for (Atom atom : atoms) {
          int i = 3 * (atom.getIndex() - 1);
          for (int j = 0; j < 3; j++) {
            assertEquals("Rigid translation", x[first + j] - previousX[first + j],
                x[i + j] - previousX[i + j], 1.0e-9);
          }
        }
      }

      double expectedEnergy = forceFieldEnergy.energyAndGradient(x, expectedGradient);
      assertEquals("Energy", expectedEnergy, energy, 1.0e-6);
      assertArrayEquals("Gradient", expectedGradient, g, 1.0e-6);
    }
    assertTrue("No barostat move was accepted.", accepted > 0);
    forceFieldEnergy.destroy();
  }

  /**
   * Compute the fractional coordinates for the center of mass of each molecule.
   *
   * @param molecules The molecules.
   * @param x         The Cartesian coordinates of all atoms.
   * @param crystal   The crystal.
   * @return The fractional coordinates.
   */
  private static double[][] fractionalCenters(List<MSNode> molecules, double[] x, Crystal crystal) {
    double[][] centers = new double[molecules.size()][3];
    for (int m = 0; m < centers.length; m++) {
      double[] center = new double[3];
      double mass = 0.0;
      for (Atom atom : molecules.get(m).getAtomList()) {
        int i = 3 * (atom.getIndex() - 1);
        for (int j = 0; j < 3; j++) {
          center[j] += atom.getMass() * x[i + j];
        }
        mass += atom.getMass();
      }
      for (int j = 0; j < 3; j++) {
        center[j] /= mass;
      }
      crystal.getUnitCell().toFractionalCoordinates(center, centers[m]);
    }
    return centers;
  }
}

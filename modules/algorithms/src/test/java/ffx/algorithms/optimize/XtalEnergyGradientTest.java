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
package ffx.algorithms.optimize;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.MolecularAssembly.FractionalMode;
import ffx.potential.XtalEnergy;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Test;

import java.util.Random;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Test that the gradient of {@link XtalEnergy} with respect to the atomic coordinates and the
 * lattice parameters is consistent with finite differences of the energy, for each fractional
 * coordinate mode. A consistent gradient allows the atomic coordinates and lattice parameters
 * to be optimized simultaneously.
 * <p>
 * Acetamide in its hexagonal cell (H3c) has a symmetric map between unit cells, so it cannot detect a
 * transposed chain rule. The same molecule in a strongly distorted triclinic cell (P1) is also tested.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class XtalEnergyGradientTest extends AlgorithmsTest {

  /**
   * Finite-difference step along a unit direction (Angstroms and degrees).
   */
  private static final double STEP = 1.0e-3;

  @Test
  public void testGradientOff() {
    checkGradient(FractionalMode.OFF);
  }

  @Test
  public void testGradientMolecule() {
    checkGradient(FractionalMode.MOLECULE);
  }

  @Test
  public void testGradientAtom() {
    checkGradient(FractionalMode.ATOM);
  }

  /**
   * Compare directional derivatives from the gradient to central finite differences of the energy
   * along random directions that move the atoms only, the lattice parameters only, or both.
   *
   * @param mode The fractional coordinate mode.
   */
  private void checkGradient(FractionalMode mode) {
    checkGradient(mode, "acetamide.xtal.xyz", false);
    checkGradient(mode, "acetamide.triclinic.xyz", true);
  }

  /**
   * Compare directional derivatives from the gradient to central finite differences of the energy.
   *
   * @param mode      The fractional coordinate mode.
   * @param resource  The test resource to open.
   * @param triclinic If true, all six lattice parameters are independent. Otherwise, the cell is
   *                  hexagonal (a = b, alpha = beta = 90, gamma = 120).
   */
  private void checkGradient(FractionalMode mode, String resource, boolean triclinic) {
    MolecularAssembly assembly = new PotentialsUtils().open(getResourcePath(resource));
    ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
    XtalEnergy xtalEnergy = new XtalEnergy(forceFieldEnergy, assembly, false);
    xtalEnergy.setFractionalCoordinateMode(mode);

    int n = xtalEnergy.getNumberOfVariables();
    int nAtomic = n - 6;

    // Displace the atoms and the unit cell from the reference unit cell, so that the atoms are
    // carried to different Cartesian coordinates than the optimizer's atomic variables.
    Random random = new Random(7);
    double[] x0 = xtalEnergy.getCoordinates(null);
    double[] shift = {0.3, -0.2, 0.25};
    for (int i = 0; i < nAtomic; i++) {
      x0[i] += shift[i % 3] + 0.05 * random.nextGaussian();
    }
    if (triclinic) {
      // The cell is strongly distorted, so that the map between cells is far from symmetric.
      double[] distortion = {1.2, -0.9, 0.8, 5.0, -4.0, 3.0};
      for (int i = 0; i < 6; i++) {
        x0[nAtomic + i] += distortion[i];
      }
    } else {
      // Acetamide is in space group H3c (a = b, alpha = beta = 90, gamma = 120).
      x0[nAtomic] += 1.0;
      x0[nAtomic + 1] += 1.0;
      x0[nAtomic + 2] -= 0.8;
    }
    double[] g = new double[n];
    xtalEnergy.energyAndGradient(x0.clone(), g);

    // Atoms only, lattice only, atoms and lattice, and a rigid translation of the molecule.
    for (int type = 0; type < 4; type++) {
      for (int trial = 0; trial < 2; trial++) {
        double[] d = new double[n];
        for (int i = 0; i < n; i++) {
          boolean lattice = i >= nAtomic;
          if (type == 0 && lattice || type == 1 && !lattice || type == 3 && lattice) {
            continue;
          }
          d[i] = random.nextGaussian();
        }
        if (type == 3) {
          // Every atom moves by the same displacement.
          for (int i = 3; i < nAtomic; i++) {
            d[i] = d[i % 3];
          }
        }
        if (!triclinic) {
          // The a and b lengths are equal, and the angles are fixed.
          d[nAtomic + 1] = d[nAtomic];
          d[nAtomic + 3] = 0.0;
          d[nAtomic + 4] = 0.0;
          d[nAtomic + 5] = 0.0;
        }
        double norm = 0.0;
        for (double v : d) {
          norm += v * v;
        }
        norm = Math.sqrt(norm);
        double analytic = 0.0;
        double[] xp = x0.clone();
        double[] xm = x0.clone();
        for (int i = 0; i < n; i++) {
          d[i] /= norm;
          analytic += g[i] * d[i];
          xp[i] += STEP * d[i];
          xm[i] -= STEP * d[i];
        }
        double numeric = (xtalEnergy.energy(xp) - xtalEnergy.energy(xm)) / (2.0 * STEP);
        String message = String.format("%s %s type=%d trial=%d analytic=%12.8f numeric=%12.8f",
            resource, mode, type, trial, analytic, numeric);
        // The lattice derivatives are finite differences of the same energy (accurate to ~1.0e-6
        // relative). The atomic gradient in the P1 cell agrees with finite differences of the energy
        // to the accuracy of the finite difference step (~1.0e-5 relative). In the H3c crystal with
        // the default PME settings, the finite difference moves all 18 symmetry mates together, and
        // the derivative of the PME energy for this motion differs from the force on the atom of the
        // asymmetric unit by the PME discretization error (~1.0e-2 kcal/mol/A, a few percent here).
        // The difference vanishes with pme-order 8 and pme-mesh-density 2.0.
        double tolerance;
        if (type == 1) {
          tolerance = 1.0e-5 * Math.abs(analytic) + 1.0e-6;
        } else if (triclinic) {
          tolerance = 1.0e-4 * Math.abs(analytic) + 1.0e-4;
        } else {
          tolerance = 0.03 * Math.abs(analytic) + 2.0e-3;
        }
        assertEquals(message, numeric, analytic, tolerance);
        // The directional derivative should not be a trivial zero.
        assertTrue(message, Math.abs(analytic) > 1.0e-3);
      }
    }
  }
}

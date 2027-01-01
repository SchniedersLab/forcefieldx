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
package ffx.potential.nonbonded;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.numerics.Potential.STATE;
import ffx.numerics.switching.PowerSwitch;
import ffx.potential.DualTopologyEnergy;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.Platform;
import ffx.potential.bonded.Atom;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.After;
import org.junit.Test;

/**
 * Test the restraint on the center of mass of the whole system.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class RestrainCenterOfMassTest extends PotentialTest {

  private static final double K = 30.0;

  private final PotentialsUtils utils = new PotentialsUtils();

  /**
   * Remove the property.
   */
  @After
  public void clearRestraint() {
    System.clearProperty(RestrainCenterOfMass.PROPERTY);
  }

  /**
   * Open a structure with or without the restraint.
   */
  private MolecularAssembly open(String file, String restraint) {
    if (restraint == null) {
      System.clearProperty(RestrainCenterOfMass.PROPERTY);
    } else {
      System.setProperty(RestrainCenterOfMass.PROPERTY, restraint);
    }
    return utils.openQuietly(getResourcePath(file));
  }

  /**
   * The restraint adds k d^2 to the energy, and a force on each atom that is proportional to its mass.
   */
  @Test
  public void testEnergyAndGradient() {
    ForceFieldEnergy free = open("watertiny.xyz", null).getPotentialEnergy();
    assertNull(free.getRestrainCenterOfMass());
    MolecularAssembly assembly = open("watertiny.xyz", Double.toString(K));
    ForceFieldEnergy restrained = assembly.getPotentialEnergy();
    int n = free.getNumberOfVariables();
    double[] x = free.getCoordinates(new double[n]);
    double[] gFree = new double[n];
    double[] g = new double[n];

    // There is no restraint energy for the initial structure.
    assertEquals(free.energyAndGradient(x, gFree), restrained.energyAndGradient(x, g), 1.0e-6);
    assertArrayEquals(gFree, g, 1.0e-6);

    // Move the whole system.
    double[] d = {0.1, -0.2, 0.3};
    for (int i = 0; i < n; i++) {
      x[i] += d[i % 3];
    }
    double expected = K * (0.01 + 0.04 + 0.09);
    double eFree = free.energyAndGradient(x, gFree);
    assertEquals(eFree + expected, restrained.energyAndGradient(x, g), 1.0e-6);
    assertEquals(expected, restrained.getRestrainCenterOfMassEnergy(), 1.0e-10);
    assertTrue(restrained.toString().contains("Center of Mass"));
    double totalMass = 0.0;
    for (Atom atom : assembly.getAtomArray()) {
      totalMass += atom.getMass();
    }
    for (int i = 0; i < n; i++) {
      double mass = assembly.getAtomArray()[i / 3].getMass();
      assertEquals(2.0 * K * d[i % 3] * mass / totalMass, g[i] - gFree[i], 1.0e-6);
    }

    // The restraint is evaluated once for the RESPA integrator.
    double[] split = new double[n];
    double sum = 0.0;
    for (STATE state : new STATE[]{STATE.FAST, STATE.SLOW}) {
      restrained.setEnergyTermState(state);
      double[] part = new double[n];
      sum += restrained.energyAndGradient(x, part);
      assertEquals(state == STATE.FAST ? expected : 0.0, restrained.getRestrainCenterOfMassEnergy(), 1.0e-10);
      for (int i = 0; i < n; i++) {
        split[i] += part[i];
      }
    }
    restrained.setEnergyTermState(STATE.BOTH);
    assertEquals(eFree + expected, sum, 1.0e-6);
    assertArrayEquals(g, split, 1.0e-6);
  }

  /**
   * In a dual topology, each crystal is restrained in its own coordinates, and only one of them at each end.
   */
  @Test
  public void testDualTopology() {
    DualTopologyEnergy free = new DualTopologyEnergy(open("OP_shared.xyz", null),
        open("ON_shared.xyz", null), new PowerSwitch());
    MolecularAssembly assembly1 = open("OP_shared.xyz", Double.toString(K));
    MolecularAssembly assembly2 = open("ON_shared.xyz", Double.toString(K));
    RestrainCenterOfMass restraint1 = assembly1.getPotentialEnergy().getRestrainCenterOfMass();
    RestrainCenterOfMass restraint2 = assembly2.getPotentialEnergy().getRestrainCenterOfMass();
    DualTopologyEnergy restrained = new DualTopologyEnergy(assembly1, assembly2, new PowerSwitch());
    int n = free.getNumberOfVariables();
    double[] x = free.getCoordinates(new double[n]);
    // Move the first molecule and the whole crystal.
    for (int i = 0; i < n; i++) {
      x[i] += (i < 81 ? 0.05 : 0.0) + 0.1 * (i % 3);
    }

    double[] gFree = new double[n];
    double[] g = new double[n];
    for (double lambda : new double[]{0.0, 0.3, 1.0}) {
      free.setLambda(lambda);
      restrained.setLambda(lambda);
      double eFree = free.energyAndGradient(x, gFree);
      double e = restrained.energyAndGradient(x, g);
      double e1 = restraint1.energy(false);
      double e2 = restraint2.energy(false);
      // The coordinates of each crystal define its restraint.
      for (RestrainCenterOfMass restraint : new RestrainCenterOfMass[]{restraint1, restraint2}) {
        double[] center = restraint.getCenterOfMass();
        double d2 = 0.0;
        for (int i = 0; i < 3; i++) {
          d2 += Math.pow(center[i] - restraint.getReference()[i], 2);
        }
        assertTrue(d2 > 1.0e-4);
        assertEquals(K * d2, restraint == restraint1 ? e1 : e2, 1.0e-8);
      }
      assertEquals(lambda * e1 + (1.0 - lambda) * e2, e - eFree, 1.0e-5);
      assertEquals(e1 - e2, restrained.getdEdL() - free.getdEdL(), 1.0e-5);

      // Compare the gradient of the restraint to finite differences for one atom of each molecule.
      double h = 1.0e-3;
      for (int i = 4; i < n; i += 82) {
        double[] y = x.clone();
        y[i] = x[i] + h;
        restrained.energy(y);
        double plus = lambda * restraint1.energy(false)
            + (1.0 - lambda) * restraint2.energy(false);
        y[i] = x[i] - h;
        restrained.energy(y);
        double minus = lambda * restraint1.energy(false)
            + (1.0 - lambda) * restraint2.energy(false);
        assertEquals((plus - minus) / (2.0 * h), g[i] - gFree[i], 1.0e-5);
      }
    }
  }

  /**
   * The reference position can be part of the property, which is required to open an archive.
   */
  @Test
  public void testReference() {
    MolecularAssembly assembly = open("watertiny.xyz", K + " 1.0 2.0 -3.0");
    RestrainCenterOfMass restraint = assembly.getPotentialEnergy().getRestrainCenterOfMass();
    assertEquals(K, restraint.getForceConstant(), 0.0);
    assertArrayEquals(new double[]{1.0, 2.0, -3.0}, restraint.getReference(), 0.0);

    // Without the position, the first snapshot of the archive would be used.
    MolecularAssembly archive = open("watertiny.arc", null);
    archive.getProperties().setProperty(RestrainCenterOfMass.PROPERTY, "30.0");
    assertThrows(IllegalArgumentException.class, () -> new RestrainCenterOfMass(archive, archive.getCrystal()));
    archive.getProperties().setProperty(RestrainCenterOfMass.PROPERTY, "30.0 1.0 2.0 3.0");
    assertArrayEquals(new double[]{1.0, 2.0, 3.0}, new RestrainCenterOfMass(archive, archive.getCrystal()).getReference(), 0.0);
  }

  /**
   * The restraint must never be ignored or applied to a system where it is not valid.
   */
  @Test
  public void testUnsupported() {
    MolecularAssembly water = open("watertiny.xyz", null);
    RestrainCenterOfMass.checkPlatform(water, Platform.OMM);
    for (String value : new String[]{"", "abc", "0.0", "-1.0", "NaN", "30.0 1.0", "30.0 1.0 2.0 3.0 4.0"}) {
      water.getProperties().setProperty(RestrainCenterOfMass.PROPERTY, value);
      assertThrows(value, IllegalArgumentException.class, () -> new RestrainCenterOfMass(water, water.getCrystal()));
    }
    RestrainCenterOfMass.checkPlatform(water, Platform.FFX);
    assertThrows(IllegalArgumentException.class, () -> RestrainCenterOfMass.checkPlatform(water, Platform.OMM));

    // The position of a crystal with other symmetry operators than the identity is not arbitrary.
    MolecularAssembly crystal = open("paracetamol.xyz", null);
    crystal.getProperties().setProperty(RestrainCenterOfMass.PROPERTY, "30.0");
    assertThrows(IllegalArgumentException.class, () -> new RestrainCenterOfMass(crystal, crystal.getCrystal()));
    // This includes the first time that its energy is created, when the MolecularAssembly has no crystal yet.
    crystal.setPotential(null);
    assertNull(crystal.getCrystal());
    assertThrows(IllegalArgumentException.class, () -> ForceFieldEnergy.energyFactory(crystal));
  }
}

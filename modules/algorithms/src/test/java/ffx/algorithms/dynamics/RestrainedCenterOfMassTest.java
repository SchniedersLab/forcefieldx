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

import static org.junit.Assert.assertEquals;

import ffx.algorithms.dynamics.integrators.IntegratorEnum;
import ffx.algorithms.dynamics.thermostats.ThermostatEnum;
import ffx.algorithms.misc.AlgorithmsTest;
import ffx.potential.MolecularAssembly;
import ffx.potential.nonbonded.RestrainCenterOfMass;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Test;

/**
 * Test molecular dynamics of a system with a restraint on its center of mass.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class RestrainedCenterOfMassTest extends AlgorithmsTest {

  /**
   * The motion of the center of mass is only removed if its position is arbitrary.
   */
  @Test
  public void testCenterOfMassMotion() {
    for (boolean restrain : new boolean[]{false, true}) {
      if (restrain) {
        System.setProperty(RestrainCenterOfMass.PROPERTY, "30.0");
      }
      try {
        MolecularAssembly assembly = new PotentialsUtils().openQuietly(getResourcePath("watertiny.xyz"));
        for (IntegratorEnum integrator : new IntegratorEnum[]{IntegratorEnum.VERLET, IntegratorEnum.STOCHASTIC}) {
          MolecularDynamics molecularDynamics = new MolecularDynamics(assembly, assembly.getPotentialEnergy(),
              null, ThermostatEnum.BUSSI, integrator);
          boolean remove = !restrain && integrator == IntegratorEnum.VERLET;
          assertEquals(remove, molecularDynamics.getThermostat().getRemoveCenterOfMassMotion());
        }
        assembly.getPotentialEnergy().destroy();
      } finally {
        System.clearProperty(RestrainCenterOfMass.PROPERTY);
      }
    }
  }
}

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
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.crystal.Crystal;
import ffx.crystal.CrystalPotential.FractionalMode;
import ffx.numerics.switching.LinearDerivativeSwitch;
import ffx.numerics.switching.MultiplicativeSwitch;
import ffx.numerics.switching.PowerSwitch;
import ffx.numerics.switching.SquaredTrigSwitch;
import ffx.numerics.switching.UnivariateSwitchingFunction;
import ffx.potential.bonded.Atom;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;

/**
 * Test the unit cell and fractional coordinate support of DualTopologyEnergy.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class DualTopologyEnergyTest extends PotentialTest {

  /**
   * If symmetry operators map between two crystals, then the energy is available, but the unit cell cannot be
   * changed.
   */
  @Test
  public void testDifferentCrystals() {
    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly assembly1 = utils.openQuietly(getResourcePath("OP_shared.xyz"));
    MolecularAssembly assembly2 = utils.openQuietly(getResourcePath("ON_shared.xyz"));
    DualTopologyEnergy dualTopologyEnergy = new DualTopologyEnergy(assembly1, assembly2, new PowerSwitch());

    // The crystal of the first topology is returned.
    Crystal crystal = dualTopologyEnergy.getCrystal();
    assertSame(assembly1.getCrystal(), crystal);

    // Fractional coordinates are not supported.
    assertEquals(FractionalMode.OFF, dualTopologyEnergy.getFractionalMode());
    dualTopologyEnergy.setFractionalMode(FractionalMode.MOLECULE);
    assertEquals(FractionalMode.OFF, dualTopologyEnergy.getFractionalMode());

    Crystal crystal2 = assembly2.getCrystal();
    assertThrows(IllegalStateException.class, () -> dualTopologyEnergy.setCrystal(crystal));
    assertSame(crystal2, assembly2.getCrystal());

    // The end states are the energies of each crystal.
    double[] x = dualTopologyEnergy.getCoordinates(new double[dualTopologyEnergy.getNumberOfVariables()]);
    dualTopologyEnergy.setLambda(1.0);
    double energy1 = dualTopologyEnergy.energy(x);
    assertEquals(assembly1.getPotentialEnergy().energy(false, false), energy1, 1.0e-6);
    dualTopologyEnergy.setLambda(0.0);
    double energy2 = dualTopologyEnergy.energy(x);
    assertEquals(assembly2.getPotentialEnergy().energy(false, false), energy2, 1.0e-6);
    dualTopologyEnergy.destroy();
  }

  /**
   * The logged RMSD between the topologies must be weighted by the mass of each atom.
   */
  @Test
  public void testSymOpRMSD() {
    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly assembly1 = utils.openQuietly(getResourcePath("OP_shared.xyz"));
    MolecularAssembly assembly2 = utils.openQuietly(getResourcePath("ON_shared.xyz"));

    // Compute the RMSD between the coordinates of the input files (all atoms are shared).
    Atom[] atoms1 = assembly1.getAtomArray();
    Atom[] atoms2 = assembly2.getAtomArray();
    double sum = 0.0;
    double totalMass = 0.0;
    for (int i = 0; i < atoms1.length; i++) {
      double dx = atoms1[i].getX() - atoms2[i].getX();
      double dy = atoms1[i].getY() - atoms2[i].getY();
      double dz = atoms1[i].getZ() - atoms2[i].getZ();
      double mass = atoms1[i].getMass();
      sum += mass * (dx * dx + dy * dy + dz * dz);
      totalMass += mass;
    }
    double expected = Math.sqrt(sum / totalMass);

    // Collect the logged RMSD values.
    List<Double> values = new ArrayList<>();
    Handler handler = new Handler() {
      @Override
      public void publish(LogRecord record) {
        String message = record.getMessage().trim();
        if (message.startsWith("RMSD:")) {
          values.add(Double.parseDouble(message.split(" +")[1]));
        }
      }

      @Override
      public void flush() {
        // Nothing to flush.
      }

      @Override
      public void close() {
        // Nothing to close.
      }
    };
    Logger logger = Logger.getLogger(DualTopologyEnergy.class.getName());
    Level level = logger.getLevel();
    logger.setLevel(Level.INFO);
    logger.addHandler(handler);
    try {
      DualTopologyEnergy dualTopologyEnergy = new DualTopologyEnergy(assembly1, assembly2, new PowerSwitch());
      assertEquals(3 * atoms1.length, dualTopologyEnergy.getNumberOfVariables());
      dualTopologyEnergy.destroy();
    } finally {
      logger.removeHandler(handler);
      logger.setLevel(level);
    }

    // The first value is before the symmetry operators are applied, and the second one is after.
    assertEquals(2, values.size());
    assertEquals(expected, values.get(0), 1.0e-3);
    assertTrue(values.get(1) < values.get(0));
  }

  /**
   * If both topologies use the same crystal, then the unit cell and molecules of both can be changed.
   */
  @Test
  public void testSameCrystal() {
    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly assembly1 = utils.openQuietly(getResourcePath("watertiny.xyz"));
    MolecularAssembly assembly2 = utils.openQuietly(getResourcePath("watertiny.xyz"));
    DualTopologyEnergy dualTopologyEnergy = new DualTopologyEnergy(assembly1, assembly2, new PowerSwitch());
    assertEquals(FractionalMode.MOLECULE, dualTopologyEnergy.getFractionalMode());
    int n = dualTopologyEnergy.getNumberOfVariables();
    double[] before = dualTopologyEnergy.getCoordinates(new double[n]);

    // Expand the unit cell.
    dualTopologyEnergy.computeFractionalCoordinates();
    Crystal crystal = dualTopologyEnergy.getCrystal();
    Crystal unitCell = crystal.getUnitCell();
    double a = 1.02 * unitCell.a;
    assertTrue(crystal.changeUnitCellParameters(a, a, a, 90.0, 90.0, 90.0));
    dualTopologyEnergy.setCrystal(crystal);
    dualTopologyEnergy.moveToFractionalCoordinates();

    assertEquals(a, assembly1.getCrystal().getUnitCell().a, 0.0);
    assertEquals(a, assembly2.getCrystal().getUnitCell().a, 0.0);
    double[] x = dualTopologyEnergy.getCoordinates(new double[n]);
    double moved = 0.0;
    for (int i = 0; i < n; i++) {
      moved = Math.max(moved, Math.abs(x[i] - before[i]));
      // The coordinates of both topologies must be the same.
      double x2 = assembly2.getAtomArray()[i / 3].getXYZ(null)[i % 3];
      assertEquals(x[i], x2, 1.0e-12);
    }
    assertTrue(moved > 0.01);
    dualTopologyEnergy.destroy();
  }

  /**
   * The slope is only reported to be zero at the ends if it is zero at both of them.
   */
  @Test
  public void testSlopeAtEnds() {
    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly assembly1 = utils.openQuietly(getResourcePath("watertiny.xyz"));
    MolecularAssembly assembly2 = utils.openQuietly(getResourcePath("watertiny.xyz"));
    UnivariateSwitchingFunction[] functions = {new PowerSwitch(), new PowerSwitch(1.0, 2.0),
        new PowerSwitch(1.0, 4.0), new LinearDerivativeSwitch(), new SquaredTrigSwitch(false),
        new MultiplicativeSwitch(1.0, 0.0)};
    boolean[] zeroAtEnds = {false, false, false, false, true, true};
    for (int i = 0; i < functions.length; i++) {
      DualTopologyEnergy energy = new DualTopologyEnergy(assembly1, assembly2, functions[i]);
      assertEquals(functions[i].toString(), zeroAtEnds[i], energy.dEdLZeroAtEnds());
      if (zeroAtEnds[i]) {
        int n = energy.getNumberOfVariables();
        double[] x = energy.getCoordinates(new double[n]);
        for (double lambda : new double[] {0.0, 1.0}) {
          energy.setLambda(lambda);
          energy.energyAndGradient(x, new double[n]);
          assertEquals(functions[i].toString(), 0.0, energy.getdEdL(), 1.0e-10);
        }
      }
    }
    assembly1.destroy();
    assembly2.destroy();
  }
}

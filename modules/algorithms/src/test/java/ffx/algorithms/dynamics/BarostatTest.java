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

import ffx.algorithms.dynamics.integrators.IntegratorEnum;
import ffx.algorithms.dynamics.thermostats.ThermostatEnum;
import ffx.algorithms.misc.AlgorithmsTest;
import ffx.crystal.Crystal;
import ffx.crystal.CrystalPotential;
import ffx.crystal.CrystalPotential.FractionalMode;
import ffx.numerics.switching.PowerSwitch;
import ffx.potential.DualTopologyEnergy;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.MSNode;
import ffx.potential.utils.PotentialsUtils;
import ffx.utilities.Constants;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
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
   * Without interactions, the volume distribution at constant pressure is V^N exp(-PV/kT) with a mean of
   * (N + 1) kT/P, where N is the number of points whose fractional coordinates are constant during a
   * move: 27 molecules, 81 atoms or none.
   */
  @Test
  public void testIdealGasVolume() throws IOException {
    MolecularAssembly assembly = new PotentialsUtils().openQuietly(writeIdealGas("water", ""));
    ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
    for (FractionalMode mode : FractionalMode.values()) {
      forceFieldEnergy.setFractionalMode(mode);
      int n = switch (mode) {
        case MOLECULE -> 27;
        case ATOM -> 81;
        case OFF -> 0;
      };
      checkIdealGasVolume(assembly, forceFieldEnergy, n);
    }
    forceFieldEnergy.destroy();
  }

  /**
   * The barostat must use the temperature of each molecular dynamics run. This includes a later run at
   * another temperature with the same instance (e.g., temperature replica exchange).
   */
  @Test
  public void testSimulationTemperature() throws IOException {
    for (IntegratorEnum integrator : new IntegratorEnum[] {IntegratorEnum.VERLET, IntegratorEnum.STOCHASTIC}) {
      MolecularAssembly assembly = new PotentialsUtils().openQuietly(writeIdealGas("water", ""));
      ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
      Barostat barostat = new Barostat(assembly, forceFieldEnergy);
      assertEquals("Default temperature", 298.15, barostat.getTemperature(), 1.0e-9);

      MolecularDynamics molecularDynamics =
          new MolecularDynamics(assembly, barostat, null, ThermostatEnum.BUSSI, integrator);
      for (double temperature : new double[] {100.0, 350.0}) {
        molecularDynamics.dynamic(2, 1.0, 1.0, 1.0, temperature, true, null);
        assertEquals("Temperature of the barostat", temperature, barostat.getTemperature(), 1.0e-9);
      }
      forceFieldEnergy.destroy();
    }
  }

  /**
   * If only one of the topologies has atoms with independent coordinates, then a dual topology samples more
   * atoms than either topology, and the coordinates of all of them are scaled with the unit cell.
   */
  @Test
  public void testDualTopologyIdealGasVolume() throws IOException {
    PotentialsUtils utils = new PotentialsUtils();
    // The first water molecule of each topology has independent coordinates.
    MolecularAssembly assembly1 = utils.openQuietly(writeIdealGas("water1", "lambdaterm true\n"));
    MolecularAssembly assembly2 = utils.openQuietly(writeIdealGas("water2", "lambdaterm true\n"));
    for (MolecularAssembly assembly : new MolecularAssembly[] {assembly1, assembly2}) {
      for (int i = 0; i < 3; i++) {
        assembly.getAtomArray()[i].setApplyLambda(true);
      }
    }
    DualTopologyEnergy dualTopologyEnergy = new DualTopologyEnergy(assembly1, assembly2, new PowerSwitch());
    assertEquals(3 * 84, dualTopologyEnergy.getNumberOfVariables());
    assertEquals(FractionalMode.ATOM, dualTopologyEnergy.getFractionalMode());
    // A dual topology with independent atoms does not support scaling by molecule.
    dualTopologyEnergy.setFractionalMode(FractionalMode.MOLECULE);
    assertEquals(FractionalMode.ATOM, assembly1.getFractionalMode());
    assertEquals(FractionalMode.ATOM, assembly2.getFractionalMode());
    checkIdealGasVolume(assembly1, dualTopologyEnergy, 84);
    dualTopologyEnergy.destroy();
  }

  /**
   * Two topologies that share all coordinates and the unit cell are scaled by molecule. After an accepted
   * move, the energy, gradient and coordinates must be consistent, and both topologies must agree.
   */
  @Test
  public void testDualTopologyAcceptedMoves() {
    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly assembly1 = utils.openQuietly(getResourcePath("watertiny.xyz"));
    MolecularAssembly assembly2 = utils.openQuietly(getResourcePath("watertiny.xyz"));
    DualTopologyEnergy dualTopologyEnergy = new DualTopologyEnergy(assembly1, assembly2, new PowerSwitch());
    dualTopologyEnergy.setLambda(0.5);
    assertEquals(FractionalMode.MOLECULE, dualTopologyEnergy.getFractionalMode());

    Barostat barostat = new Barostat(assembly1, dualTopologyEnergy);
    barostat.setMaxVolumeMove(10.0);
    barostat.setMinDensity(0.5);
    barostat.setMaxDensity(2.0);
    int n = dualTopologyEnergy.getNumberOfVariables();
    double[] x = dualTopologyEnergy.getCoordinates(new double[n]);
    double[] g = new double[n];
    double[] expectedGradient = new double[n];
    int accepted = 0;
    for (int attempt = 0; attempt < 100 && accepted < 3; attempt++) {
      double volume = dualTopologyEnergy.getCrystal().getUnitCell().volume;
      double energy = barostat.energyAndGradient(x, g);
      if (dualTopologyEnergy.getCrystal().getUnitCell().volume != volume) {
        accepted++;
        assertEquals("Unit cell of topology 2", assembly1.getCrystal(), assembly2.getCrystal());
        ForceFieldEnergy energy2 = assembly2.getPotentialEnergy();
        assertArrayEquals("Coordinates of topology 2", x, energy2.getCoordinates(new double[n]), 1.0e-9);
        assertEquals("Energy", dualTopologyEnergy.energyAndGradient(x, expectedGradient), energy, 1.0e-6);
        assertArrayEquals("Gradient", expectedGradient, g, 1.0e-6);
      }
    }
    assertTrue("No barostat move was accepted.", accepted > 0);
    dualTopologyEnergy.destroy();
  }

  /**
   * Write a water box without any interactions. The volume of an ideal gas can become very small, and the
   * number of replicated cells is proportional to the cube of the cutoff. A short cutoff keeps this number,
   * and the memory it needs, small.
   *
   * @param name       The base file name.
   * @param properties Additional properties.
   * @return The path of the coordinate file.
   * @throws IOException If the files cannot be written.
   */
  private String writeIdealGas(String name, String properties) throws IOException {
    Path directory = registerTemporaryDirectory();
    Path file = directory.resolve(name + ".xyz");
    Files.copy(Path.of(getResourcePath("watertiny.xyz")), file);
    Files.writeString(directory.resolve(name + ".properties"), "forcefield amoeba-water-2003\na-axis 9.3215\n"
        + "bondterm false\nangleterm false\nureyterm false\nvdwterm false\nmpoleterm false\n"
        + "vdw-cutoff 1.0\nlist-buffer 0.0\n" + properties);
    return file.toString();
  }

  /**
   * Compare the mean volume of an ideal gas with its exact value.
   *
   * @param assembly  The first topology.
   * @param potential The potential, which must be zero for all coordinates.
   * @param n         The number of points that are scaled with the unit cell.
   */
  private static void checkIdealGasVolume(MolecularAssembly assembly, CrystalPotential potential, int n) {
    // Choose the pressure for a mean volume of 1000 A^3.
    double expected = 1000.0;
    double pressure = (n + 1) * Constants.R * 298.15 / expected * Constants.PRESCON;
    Barostat barostat = new Barostat(assembly, potential);
    barostat.setPressure(pressure);
    barostat.setIsotropic(true);
    barostat.setMinDensity(1.0e-3);
    barostat.setMaxDensity(1.0e6);
    // Moves of about two standard deviations are close to optimal.
    barostat.setMaxVolumeMove(2.0 * expected / Math.sqrt(n + 1.0));

    double[] x = potential.getCoordinates(new double[potential.getNumberOfVariables()]);
    double[] g = new double[x.length];
    int steps = 4000;
    double sum = 0.0;
    for (int i = 0; i < steps; i++) {
      assertEquals("Energy of an ideal gas", 0.0, barostat.energyAndGradient(x, g), 0.0);
      sum += potential.getCrystal().getUnitCell().volume;
    }
    // Allow for about 7 standard errors with a correlation time of 10 steps.
    double tolerance = 7.0 * expected / Math.sqrt(n + 1.0) * Math.sqrt(10.0 / steps);
    assertEquals("Mean volume for " + n + " particles", expected, sum / steps, tolerance);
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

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
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.dynamics.integrators.IntegratorEnum;
import ffx.algorithms.dynamics.thermostats.ThermostatEnum;
import ffx.algorithms.misc.AlgorithmsTest;
import ffx.algorithms.optimize.anneal.LinearAnnealSchedule;
import ffx.algorithms.optimize.anneal.SimulatedAnnealing;
import ffx.numerics.Potential;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.utils.EnergyException;
import ffx.potential.utils.PotentialsUtils;
import java.io.File;
import java.io.IOException;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Proxy;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.Test;

/**
 * Test that a failure during molecular dynamics reaches the caller.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MolecularDynamicsFailureTest extends AlgorithmsTest {

  /**
   * The energy evaluation that fails (counted from 1).
   */
  private int failAt;
  /**
   * The number of energy evaluations.
   */
  private int evaluations;
  /**
   * The exception of the failed evaluation.
   */
  private final EnergyException exception = new EnergyException(" Undefined energy.");

  /**
   * An exception during the simulation is thrown to the caller, and afterwards the same instance can be used
   * for another simulation.
   */
  @Test
  public void testFailedDynamics() throws IOException {
    for (IntegratorEnum integrator : new IntegratorEnum[]{IntegratorEnum.VERLET, IntegratorEnum.RESPA}) {
      MolecularAssembly assembly = open();
      ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
      MolecularDynamics molecularDynamics = new MolecularDynamics(assembly, failing(forceFieldEnergy), null,
          ThermostatEnum.ADIABATIC, integrator);
      File dyn = new File(assembly.getFile().getParentFile(), "failure.dyn");

      evaluations = 0;
      failAt = 5;
      EnergyException thrown = assertThrows(EnergyException.class,
          () -> molecularDynamics.dynamic(10, 1.0, 0.001, 1.0, 100.0, true, dyn));
      assertSame(exception, thrown);
      assertEquals("Energy evaluations", 5, evaluations);
      assertEquals(Potential.STATE.BOTH, forceFieldEnergy.getEnergyTermState());

      failAt = -1;
      molecularDynamics.dynamic(10, 1.0, 0.001, 1.0, 100.0, true, dyn);
      assertTrue("The second simulation did not run.", evaluations >= 15);
      forceFieldEnergy.destroy();
    }
  }

  /**
   * A restart file that is incomplete is a failure too, because the simulation would start from wrong coordinates.
   */
  @Test
  public void testIncompleteRestart() throws IOException {
    MolecularAssembly assembly = open();
    ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
    MolecularDynamics molecularDynamics = new MolecularDynamics(assembly, forceFieldEnergy, null,
        ThermostatEnum.ADIABATIC, IntegratorEnum.VERLET);
    File dyn = new File(assembly.getFile().getParentFile(), "incomplete.dyn");
    List<String> lines = Files.readAllLines(Path.of(getResourcePath("acetamide_NVE.dyn")));
    Files.write(dyn.toPath(), lines.subList(0, lines.size() / 2));
    assertThrows(IllegalStateException.class,
        () -> molecularDynamics.dynamic(10, 1.0, 0.001, 1.0, 100.0, true, dyn));
    forceFieldEnergy.destroy();
  }

  /**
   * Simulated annealing runs the dynamics in its own thread.
   */
  @Test
  public void testFailedAnnealing() throws IOException {
    MolecularAssembly assembly = open();
    ForceFieldEnergy forceFieldEnergy = assembly.getPotentialEnergy();
    SimulatedAnnealing annealing = new SimulatedAnnealing(assembly, failing(forceFieldEnergy), null,
        ThermostatEnum.ADIABATIC, IntegratorEnum.VERLET, new LinearAnnealSchedule(2, 50.0, 100.0), 10, 1.0,
        true, new File(assembly.getFile().getParentFile(), "annealing.dyn"));
    failAt = 5;
    assertSame(exception, assertThrows(EnergyException.class, annealing::anneal));
    forceFieldEnergy.destroy();
  }

  /**
   * Open a small molecule, copied to a temporary directory because the simulations write files.
   */
  private MolecularAssembly open() throws IOException {
    File directory = Files.createTempDirectory("MolecularDynamicsFailure").toFile();
    directory.deleteOnExit();
    for (String name : new String[]{"acetamide_NVE.xyz", "acetamide_NVE.properties"}) {
      File file = new File(getResourcePath(name));
      if (file.exists()) {
        File copy = new File(directory, name);
        Files.copy(file.toPath(), copy.toPath());
        copy.deleteOnExit();
      }
    }
    return new PotentialsUtils().openQuietly(new File(directory, "acetamide_NVE.xyz").getAbsolutePath());
  }

  /**
   * Wrap a potential, so that one of its energy evaluations fails.
   */
  private Potential failing(Potential potential) {
    return (Potential) Proxy.newProxyInstance(getClass().getClassLoader(), new Class<?>[]{Potential.class},
        (proxy, method, args) -> {
          if (method.getName().equals("energyAndGradient") && ++evaluations == failAt) {
            throw exception;
          }
          try {
            return method.invoke(potential, args);
          } catch (InvocationTargetException e) {
            throw e.getCause();
          }
        });
  }
}

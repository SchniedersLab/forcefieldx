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
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.dynamics.integrators.IntegratorEnum;
import ffx.algorithms.dynamics.thermostats.ThermostatEnum;
import ffx.algorithms.misc.AlgorithmsTest;
import ffx.numerics.Potential;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.parsers.DYNFilter;
import ffx.potential.utils.PotentialsUtils;
import java.io.File;
import java.io.IOException;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Proxy;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.List;
import org.junit.Test;

/**
 * Test simulations that are continued until a total time is reached.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class DynamicsTotalTimeTest extends AlgorithmsTest {

  private static final int ATOMS = 9;
  /**
   * Save a frame every 2 steps and a restart file every 5 steps, so that they do not coincide.
   */
  private static final double SAVE = 0.002;
  private static final double RESTART = 0.005;

  /**
   * The energy evaluation that fails (counted from 1), or 0.
   */
  private int failAt = 0;
  /**
   * The directories of all simulations of a test are in this directory.
   */
  private Path temporary = null;

  /**
   * A simulation in several parts gives the same frames as one without interruption. The parts end between two
   * frames and between two restart files.
   */
  @Test
  public void testContinue() throws IOException {
    for (IntegratorEnum integrator : new IntegratorEnum[]{IntegratorEnum.VERLET, IntegratorEnum.BEEMAN}) {
      Path reference = directory();
      simulate(reference, integrator, 0.020);
      Path parts = directory();
      for (double time : new double[]{0.003, 0.005, 0.012, 0.020}) {
        simulate(parts, integrator, time);
        assertEquals(time, DYNFilter.readTotalTime(dyn(parts)), 1.0e-9);
      }
      compare(reference, parts, 10);
    }
  }

  /**
   * After a failure between two restart files, the frames since the last one are replaced, and an incomplete
   * frame is removed.
   */
  @Test
  public void testContinueAfterFailure() throws IOException {
    Path reference = directory();
    simulate(reference, IntegratorEnum.VERLET, 0.020);

    Path failed = directory();
    // The first evaluation precedes step 1, so this is step 9.
    failAt = 10;
    assertThrows(IllegalArithmetic.class, () -> simulate(failed, IntegratorEnum.VERLET, 0.020));
    failAt = 0;
    assertEquals(0.005, DYNFilter.readTotalTime(dyn(failed)), 1.0e-9);
    assertEquals(4, frames(failed).size());
    Files.writeString(arc(failed), "      9  acetamide\n  1  C   1.0", StandardOpenOption.APPEND);

    simulate(failed, IntegratorEnum.VERLET, 0.020);
    compare(reference, failed, 10);
  }

  /**
   * If the job stops before the first restart file, the simulation starts again.
   */
  @Test
  public void testFailureBeforeRestart() throws IOException {
    Path failed = directory();
    Files.delete(dyn(failed).toPath());
    failAt = 5;
    assertThrows(IllegalArithmetic.class, () -> simulate(failed, IntegratorEnum.VERLET, 0.020));
    failAt = 0;
    assertFalse(dyn(failed).exists());
    assertEquals(1, frames(failed).size());
    simulate(failed, IntegratorEnum.VERLET, 0.020);
    assertEquals(10, frames(failed).size());
  }

  /**
   * A simulation with a given number of steps can be continued, although its restart file does not contain the
   * time.
   */
  @Test
  public void testContinueNumberOfSteps() throws IOException {
    Path reference = directory();
    simulate(reference, IntegratorEnum.VERLET, 0.020);

    Path path = directory();
    MolecularAssembly assembly = open(path);
    dynamics(assembly, IntegratorEnum.VERLET).dynamic(10, 1.0, 0.001, SAVE, 100.0, true, "XYZ", RESTART, dyn(path));
    assembly.getPotentialEnergy().destroy();
    assertTrue(Double.isNaN(DYNFilter.readTotalTime(dyn(path))));
    simulate(path, IntegratorEnum.VERLET, 0.020);
    compare(reference, path, 10);
  }

  /**
   * Nothing changes if the total time has been reached.
   */
  @Test
  public void testComplete() throws IOException {
    Path path = directory();
    simulate(path, IntegratorEnum.VERLET, 0.010);
    byte[] arc = Files.readAllBytes(arc(path));
    byte[] dyn = Files.readAllBytes(dyn(path).toPath());
    simulate(path, IntegratorEnum.VERLET, 0.010);
    simulate(path, IntegratorEnum.VERLET, 0.004);
    assertArrayEquals(arc, Files.readAllBytes(arc(path)));
    assertArrayEquals(dyn, Files.readAllBytes(dyn(path).toPath()));
  }

  /**
   * The equilibration is not saved, and it is not repeated.
   */
  @Test
  public void testEquilibration() throws IOException {
    Path path = directory();
    Files.delete(dyn(path).toPath());
    for (double time : new double[]{0.010, 0.020}) {
      MolecularAssembly assembly = open(path);
      int[] evaluations = new int[1];
      MolecularDynamics dynamics = new MolecularDynamics(assembly, wrap(assembly.getPotentialEnergy(), evaluations),
          null, ThermostatEnum.ADIABATIC, IntegratorEnum.VERLET);
      dynamics.dynamicToTotalTime(time, 7, 1.0, 0.001, SAVE, 100.0, "XYZ", RESTART, dyn(path));
      assembly.getPotentialEnergy().destroy();
      // One evaluation precedes each simulation.
      assertEquals(time < 0.015 ? 1 + 7 + 1 + 10 : 1 + 10, evaluations[0]);
    }
    assertEquals(10, frames(path).size());
    assertEquals(0.020, DYNFilter.readTotalTime(dyn(path)), 1.0e-9);
  }

  /**
   * Stop, without changing a file, if the archive and the restart file do not belong together.
   */
  @Test
  public void testRefuse() throws IOException {
    Path path = directory();
    simulate(path, IntegratorEnum.VERLET, 0.020);
    byte[] arc = Files.readAllBytes(arc(path));

    // The restart file is missing.
    Path dyn = dyn(path).toPath();
    Path moved = path.resolve("moved");
    Files.move(dyn, moved);
    assertThrows(IllegalStateException.class, () -> simulate(path, IntegratorEnum.VERLET, 0.030));
    Files.move(moved, dyn);

    // An archive from a simulation with a given number of steps.
    Path second = path.resolve("acetamide_NVE.arc_2");
    Files.copy(arc(path), second);
    assertThrows(IllegalStateException.class, () -> simulate(path, IntegratorEnum.VERLET, 0.030));
    Files.delete(second);
    assertArrayEquals(arc, Files.readAllBytes(arc(path)));

    // The archive is missing.
    Files.move(arc(path), moved);
    assertThrows(IllegalStateException.class, () -> simulate(path, IntegratorEnum.VERLET, 0.030));
    Files.move(moved, arc(path));

    MolecularAssembly assembly = open(path);
    MolecularDynamics dynamics = dynamics(assembly, IntegratorEnum.VERLET);
    assertThrows(IllegalArgumentException.class, () -> dynamics.dynamicToTotalTime(0.030, 0, 1.0, 0.001, SAVE, 100.0,
        "PDB", RESTART, dyn(path)));
    assertThrows(IllegalArgumentException.class, () -> dynamics.dynamicToTotalTime(0.0, 0, 1.0, 0.001, SAVE, 100.0,
        "XYZ", RESTART, dyn(path)));
    assembly.setFile(arc(path).toFile());
    assertThrows(IllegalArgumentException.class, () -> dynamics.dynamicToTotalTime(0.030, 0, 1.0, 0.001, SAVE, 100.0,
        "XYZ", RESTART, dyn(path)));
    assembly.getPotentialEnergy().destroy();
    assertArrayEquals(arc, Files.readAllBytes(arc(path)));
  }

  /**
   * Compare the coordinates and the times of all frames.
   */
  private static void compare(Path reference, Path path, int n) throws IOException {
    List<String> expected = frames(reference);
    List<String> actual = frames(path);
    assertEquals(n, expected.size());
    assertEquals(n, actual.size());
    for (int i = 0; i < n; i++) {
      String[] e = expected.get(i).split("\n");
      String[] a = actual.get(i).split("\n");
      String time = String.format("Time: %7.3e", (i + 1) * SAVE);
      // The frames before a simulation was continued may begin at another time if it had a given number of steps.
      assertTrue(a[0], a[0].contains(time));
      assertEquals(ATOMS + 2, a.length);
      for (int j = 1; j < e.length; j++) {
        String[] x = e[j].trim().split("\\s+");
        String[] y = a[j].trim().split("\\s+");
        for (int k = j == 1 ? 0 : 2; k < (j == 1 ? 6 : 5); k++) {
          assertEquals(Double.parseDouble(x[k]), Double.parseDouble(y[k]), 1.0e-7);
        }
      }
    }
  }

  /**
   * Split the archive into frames.
   */
  private static List<String> frames(Path path) throws IOException {
    List<String> lines = Files.readAllLines(arc(path));
    List<String> frames = new ArrayList<>();
    for (int i = 0; i + ATOMS + 2 <= lines.size(); i += ATOMS + 2) {
      frames.add(String.join("\n", lines.subList(i, i + ATOMS + 2)));
    }
    return frames;
  }

  private void simulate(Path path, IntegratorEnum integrator, double time) {
    MolecularAssembly assembly = open(path);
    try {
      dynamics(assembly, integrator).dynamicToTotalTime(time, 0, 1.0, 0.001, SAVE, 100.0, "XYZ", RESTART, dyn(path));
    } finally {
      assembly.getPotentialEnergy().destroy();
    }
  }

  private MolecularDynamics dynamics(MolecularAssembly assembly, IntegratorEnum integrator) {
    return new MolecularDynamics(assembly, wrap(assembly.getPotentialEnergy(), new int[1]), null,
        ThermostatEnum.ADIABATIC, integrator);
  }

  private static File dyn(Path path) {
    return path.resolve("acetamide_NVE.dyn").toFile();
  }

  private static Path arc(Path path) {
    return path.resolve("acetamide_NVE.arc");
  }

  private static MolecularAssembly open(Path path) {
    return new PotentialsUtils().openQuietly(path.resolve("acetamide_NVE.xyz").toString());
  }

  /**
   * Create a directory with a crystal of acetamide and a restart file, which defines the velocities.
   */
  private Path directory() throws IOException {
    if (temporary == null) {
      temporary = registerTemporaryDirectory();
    }
    Path path = Files.createTempDirectory(temporary, "simulation");
    for (String name : new String[]{"acetamide_NVE.xyz", "acetamide_NVE.properties", "acetamide_NVE.dyn"}) {
      Files.copy(Path.of(getResourcePath(name)), path.resolve(name));
    }
    return path;
  }

  /**
   * Count the energy evaluations, and let one of them fail.
   */
  private Potential wrap(ForceFieldEnergy potential, int[] evaluations) {
    return (Potential) Proxy.newProxyInstance(getClass().getClassLoader(), new Class<?>[]{Potential.class},
        (proxy, method, args) -> {
          if (method.getName().equals("energyAndGradient") && ++evaluations[0] == failAt) {
            throw new IllegalArithmetic();
          }
          try {
            return method.invoke(potential, args);
          } catch (InvocationTargetException e) {
            throw e.getCause();
          }
        });
  }

  /**
   * The failure of an energy evaluation.
   */
  private static class IllegalArithmetic extends RuntimeException {
  }
}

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
package ffx.algorithms.commands;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.crystal.Crystal;
import org.junit.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import static java.lang.Math.cos;
import static java.lang.Math.sqrt;
import static java.lang.Math.toRadians;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Tests CrystalMin and CrystalMin.groovy scripts for -e -I -f and -c flags.
 *
 * @author Aaron J. Nessler
 * @author Mallory R. Tollefson
 */
public class MinimizeCrystalsTest extends AlgorithmsTest {

  /**
   * Tests convergence criteria flag of the CrystalMin class.
   */
  @Test
  public void testCrystalMinConvergenceCriteria() {
    // Set-up the input arguments for the script.
    String[] args = {"-e", "0.25", "-f", "molecule", getResourcePath("acetamide.xtal.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the script.
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;

    double expectedPotentialEnergy = -32.72658281436831;
    double actualPotentialEnergy =
        xtalMin.getPotentials().get(xtalMin.getPotentials().size() - 1).getTotalEnergy();
    assertEquals(expectedPotentialEnergy, actualPotentialEnergy, 1E-6);
  }

  /**
   * Tests the fractional flag of the CrystalMin class.
   */
  @Test
  public void testCrystalMinCoords() {
    // Set-up the input arguments for the script.
    String[] args = {"-c", "-f", "molecule", getResourcePath("acetamide.xtal.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the script.
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;

    double expectedPotentialEnergy = -32.53569940765405;

    double actualPotentialEnergy =
        xtalMin.getPotentials().get(xtalMin.getPotentials().size() - 1).getTotalEnergy();
    assertEquals(expectedPotentialEnergy, actualPotentialEnergy, 1E-6);
  }

  /**
   * Tests the fractional flag of the CrystalMin class.
   */
  @Test
  public void testCrystalMinFractional() {
    // Set-up the input arguments for the script.
    String[] args = {"-f", "ATOM", "-e", "0.24", getResourcePath("acetamide.xtal.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the script.
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;

    double expectedPotentialEnergy = -32.54443798845555;

    double actualPotentialEnergy =
        xtalMin.getPotentials().get(xtalMin.getPotentials().size() - 1).getTotalEnergy();
    assertEquals(expectedPotentialEnergy, actualPotentialEnergy, 1E-6);
  }

  @Test
  public void testCrystalMinHelp() {
    // Set-up the input arguments for the CrystalMin script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Construct and evaluate the script.
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;
  }

  /**
   * Tests the iterations flag of the CrystalMin class.
   */
  @Test
  public void testCrystalMinIterations() {
    // Set-up the input arguments for the script.
    String[] args = {"-I", "1", "-e", "0.25", "-f", "molecule", getResourcePath("acetamide.xtal.xyz")};

    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the script.
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;

    double expectedPotentialEnergy = -32.63131694976352;

    double actualPotentialEnergy =
        xtalMin.getPotentials().get(xtalMin.getPotentials().size() - 1).getTotalEnergy();
    assertEquals(expectedPotentialEnergy, actualPotentialEnergy, 1E-6);
  }

  private static final List<String> RESULT_NAMES = List.of("Energy (kcal/mol)", "RMS Gradient (scaled)",
      "Iterations", "Converged", "Molecules", "a (A)", "b (A)", "c (A)", "alpha (deg)", "beta (deg)",
      "gamma (deg)", "Volume (A^3)", "Volume Change (%)", "Volume/Molecule (A^3)", "Density (g/cm^3)");

  /**
   * Tests the results reported for collection by ForEachFile.
   */
  @Test
  public void testCrystalMinResults() {
    assertTrue(new MinimizeCrystals(binding).getResults().isEmpty());

    String[] args = {"-e", "0.25", "-f", "molecule", getResourcePath("acetamide.xtal.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;

    Map<String, Object> results = xtalMin.getResults();
    assertEquals(RESULT_NAMES, new ArrayList<>(results.keySet()));

    // The energy is that of the minimized structure.
    double potentialEnergy =
        xtalMin.getPotentials().get(xtalMin.getPotentials().size() - 1).getTotalEnergy();
    assertEquals(potentialEnergy, (Double) results.get("Energy (kcal/mol)"), 1E-6);
    assertTrue((Integer) results.get("Iterations") > 0);
    assertEquals(Boolean.TRUE, results.get("Converged"));
    // One acetamide molecule in the asymmetric unit.
    assertEquals(1, results.get("Molecules"));

    // The unit cell is the minimized cell of the assembly.
    Crystal unitCell = xtalMin.activeAssembly.getCrystal().getUnitCell();
    assertEquals(unitCell.a, (Double) results.get("a (A)"), 0.0);
    assertEquals(unitCell.b, (Double) results.get("b (A)"), 0.0);
    assertEquals(unitCell.c, (Double) results.get("c (A)"), 0.0);
    double ca = cos(toRadians((Double) results.get("alpha (deg)")));
    double cb = cos(toRadians((Double) results.get("beta (deg)")));
    double cg = cos(toRadians((Double) results.get("gamma (deg)")));
    double volume = (Double) results.get("a (A)") * (Double) results.get("b (A)") * (Double) results.get("c (A)")
        * sqrt(1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg);
    assertEquals(volume, (Double) results.get("Volume (A^3)"), 1.0e-6);

    // The cell holds one molecule per symmetry operator (Z = 18 for H3c).
    assertEquals(18, unitCell.getNumSymOps());
    assertEquals(volume / 18.0, (Double) results.get("Volume/Molecule (A^3)"), 1.0e-6);
    double initialVolume = 11.526 * 11.526 * 13.589 * sqrt(3.0) / 2.0;
    assertEquals(100.0 * (volume - initialVolume) / initialVolume, (Double) results.get("Volume Change (%)"), 1.0e-6);
    double density = (Double) results.get("Density (g/cm^3)");
    assertTrue("Unexpected acetamide density: " + density, density > 0.9 && density < 1.6);
  }

  /**
   * Tests the results when coordinate and lattice minimization are cycled.
   */
  @Test
  public void testCrystalMinResultsCoords() {
    String[] args = {"-c", "-e", "0.25", "-f", "molecule", getResourcePath("acetamide.xtal.xyz")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());
    MinimizeCrystals xtalMin = new MinimizeCrystals(binding).run();
    algorithmsScript = xtalMin;

    Map<String, Object> results = xtalMin.getResults();
    assertEquals(RESULT_NAMES, new ArrayList<>(results.keySet()));
    double potentialEnergy =
        xtalMin.getPotentials().get(xtalMin.getPotentials().size() - 1).getTotalEnergy();
    assertEquals(potentialEnergy, (Double) results.get("Energy (kcal/mol)"), 1E-6);
    assertTrue((Integer) results.get("Iterations") > 0);
  }
}

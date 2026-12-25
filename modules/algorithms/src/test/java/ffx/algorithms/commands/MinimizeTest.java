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
import org.junit.Assert;
import org.junit.Test;

/**
 * Tests Minimize command to determine if the resulting potential energies with the -e and -I flags
 * works properly.
 *
 * @author Aaron J. Nessler
 * @author Mallory R. Tollefson
 */
public class MinimizeTest extends AlgorithmsTest {

  /** Tests convergence criteria flag of the minimize class. */
  @Test
  public void testMinimizeConvergenceCriteria() {
    // Set-up the input arguments for the script.
    String[] args = {"-e", "2", getResourcePath("5awl.pdb")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Evaluate the script.
    Minimize minimize = new Minimize(binding).run();
    algorithmsScript = minimize;

    double expectedTotalPotential = -279.0905532876412;
    double actualTotalPotential =
        minimize.getPotentials().get(minimize.getPotentials().size() - 1).getTotalEnergy();
    Assert.assertEquals(expectedTotalPotential, actualTotalPotential, 1E-8);
  }

  /** Tests the results reported for collection by ForEachFile. */
  @Test
  public void testMinimizeResults() {
    Assert.assertTrue(new Minimize(binding).getResults().isEmpty());

    String[] args = {"-I", "5", getResourcePath("5awl.pdb")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());
    Minimize minimize = new Minimize(binding).run();
    algorithmsScript = minimize;

    java.util.Map<String, Object> results = minimize.getResults();
    Assert.assertEquals(java.util.List.of("Energy (kcal/mol)", "RMS Gradient (kcal/mol/A)", "Iterations", "Molecules"),
        new java.util.ArrayList<>(results.keySet()));
    Assert.assertEquals(minimize.getEnergy(), (Double) results.get("Energy (kcal/mol)"), 0.0);
    Assert.assertEquals(minimize.getRMSGradient(), (Double) results.get("RMS Gradient (kcal/mol/A)"), 0.0);
    Assert.assertTrue((Integer) results.get("Iterations") > 0);
    Assert.assertTrue((Integer) results.get("Molecules") >= 1);
  }

  @Test
  public void testMinimizeHelp() {
    // Set-up the input arguments for the Biotype script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Evaluate the script.
    Minimize minimize = new Minimize(binding).run();
    algorithmsScript = minimize;
  }

  /** Tests the iterations flag of the minimize class. */
  @Test
  public void testMinimizeIterations() {
    // Set-up the input arguments for the script.
    String[] args = {"-I", "5", getResourcePath("5awl.pdb")};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Evaluate the script.
    Minimize minimize = new Minimize(binding).run();
    algorithmsScript = minimize;

    double expectedTotalPotential = -263.972890377609;
    double actualTotalPotential =
        minimize.getPotentials().get(minimize.getPotentials().size() - 1).getTotalEnergy();
    Assert.assertEquals(expectedTotalPotential, actualTotalPotential, 1E-8);
  }
}

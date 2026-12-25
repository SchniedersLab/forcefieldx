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
package ffx.potential.commands;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ffx.potential.utils.PotentialTest;
import java.util.Map;
import org.junit.Test;

/**
 * Tests the results an {@link Energy} command reports through {@code getResults()}, which
 * {@code ForEachFile --csv} writes to a CSV file.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class EnergyResultsTest extends PotentialTest {

  @Test
  public void testResultsBeforeRunAreEmpty() {
    assertTrue(new Energy(binding).getResults().isEmpty());
  }

  @Test
  public void testResultsReportTheEnergyInKcalPerMol() {
    binding.setVariable("args", new String[] {getResourcePath("acetanilide-oplsaa.xyz")});
    Energy energy = new Energy(binding).run();
    potentialScript = energy;
    Map<String, Object> results = energy.getResults();
    assertEquals(2, results.size());
    assertEquals(1, results.get("Molecules"));
    Object value = results.get("Energy (kcal/mol)");
    assertTrue(value instanceof Double);
    assertEquals(energy.getEnergy(), (Double) value, 0.0);
    assertTrue(Math.abs((Double) value) > 0.0);
  }

  /** A P1 ROY cell with four 27-atom molecules (AMOEBA only, so no MLP model is needed). */
  @Test
  public void testMoleculeCountOfACrystal() throws java.io.IOException {
    java.nio.file.Path directory = java.nio.file.Files.createTempDirectory("molecules");
    for (String name : new String[] {"Y.P1.xyz", "roy.patch"}) {
      java.nio.file.Files.copy(java.nio.file.Path.of(getResourcePath(name)), directory.resolve(name));
    }
    java.nio.file.Files.writeString(directory.resolve("Y.P1.properties"),
        "forcefield AMOEBA_BIO_2018\npatch roy.patch\nspacegroup P1\n");
    binding.setVariable("args", new String[] {directory.resolve("Y.P1.xyz").toString()});
    Energy energy = new Energy(binding).run();
    potentialScript = energy;
    assertEquals(4, energy.getResults().get("Molecules"));
  }
}

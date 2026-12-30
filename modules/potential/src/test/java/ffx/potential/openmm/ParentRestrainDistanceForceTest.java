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
package ffx.potential.openmm;

import static ffx.numerics.math.DoubleMath.length2;
import static ffx.numerics.math.DoubleMath.sub;
import static java.lang.Math.abs;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.RestrainDistance;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.Test;

/**
 * Compares distance restraints between FFX and OpenMM. The subclasses select an OpenMM backend, and must
 * be run in separate processes because each backend loads its own OpenMM libraries.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public abstract class ParentRestrainDistanceForceTest extends PotentialTest {

  private static final String BONDED_ONLY = """
      forcefield amoeba-water-2003
      vdwterm false
      mpoleterm false
      """;
  /** The cutoffs are small enough to avoid a replicated cell, so that atoms interact across its boundary. */
  private static final String BOX = """
      a-axis 9.3215
      vdw-cutoff 2.5
      ewald-cutoff 2.5
      """;
  private static final String HARMONIC = "restrain-distance 1 4 5.0 2.0 2.0";
  private static final String FLAT_BOTTOM = "restrain-distance 1 7 5.0 0.5 1.0";
  private static final String FLAT_BOTTOM_2 = "restrain-distance 4 10 3.0 8.0 9.0";

  private final String backend;
  private final Class<?> energyClass;

  /**
   * Constructor.
   *
   * @param backend     The OpenMM backend.
   * @param energyClass The energy class of this backend.
   */
  protected ParentRestrainDistanceForceTest(String backend, Class<?> energyClass) {
    this.backend = backend;
    this.energyClass = energyClass;
  }

  /**
   * One or more restraints with one or both functional forms, without a dependence on lambda.
   */
  @Test
  public void testPeriodic() throws IOException {
    compare(BONDED_ONLY + BOX + HARMONIC, false);
    compare(BONDED_ONLY + BOX + FLAT_BOTTOM + "\n" + FLAT_BOTTOM_2, false);
    compare(BONDED_ONLY + BOX + HARMONIC + "\n" + FLAT_BOTTOM + "\n" + FLAT_BOTTOM_2, false);
  }

  /**
   * There are no periodic images without a unit cell.
   */
  @Test
  public void testAperiodic() throws IOException {
    compare(BONDED_ONLY + HARMONIC + "\n" + FLAT_BOTTOM + "\n" + FLAT_BOTTOM_2, false);
  }

  /**
   * Restraints with different lambda windows, and one that does not depend on lambda.
   */
  @Test
  public void testLambda() throws IOException {
    compare(BONDED_ONLY + BOX + "lambdaterm true\n" + HARMONIC + " 0.0 1.0 LINEAR\n"
        + FLAT_BOTTOM + " 0.25 0.75 BELL\n" + FLAT_BOTTOM_2, true);
  }

  /**
   * Restraints must also be updated if the van der Waals interactions are the only other alchemical term.
   */
  @Test
  public void testLambdaVanDerWaals() throws IOException {
    compare("""
        forcefield amoeba-water-2003
        mpoleterm false
        a-axis 24.0
        vdw-cutoff 9.0
        lambdaterm true
        """ + HARMONIC + " 0.0 1.0 LINEAR\n" + FLAT_BOTTOM + " 0.25 0.75 BELL\n" + FLAT_BOTTOM_2, true);
  }

  /**
   * Compare the energy and gradient of FFX and OpenMM.
   *
   * @param properties The properties of the system.
   * @param lambdaTerm If true, compare several lambda values.
   */
  private void compare(String properties, boolean lambdaTerm) throws IOException {
    Path directory = registerTemporaryDirectory();
    File file = directory.resolve("water.xyz").toFile();
    Files.copy(Path.of(getResourcePath("watertiny.xyz")), file.toPath());
    Files.writeString(directory.resolve("water.properties"), properties + "\n");

    PotentialsUtils utils = new PotentialsUtils();
    MolecularAssembly ffxAssembly = utils.openQuietly(file.getPath());
    ForceFieldEnergy ffx = ffxAssembly.getPotentialEnergy();
    System.setProperty("platform", "OMM_REF");
    System.setProperty("ffx.openmm.backend", backend);
    MolecularAssembly openMMAssembly = utils.openQuietly(file.getPath());
    ForceFieldEnergy openMM = openMMAssembly.getPotentialEnergy();
    System.clearProperty("platform");
    assertEquals(ForceFieldEnergy.class, ffx.getClass());
    assertEquals(energyClass, openMM.getClass());

    if (properties.contains(BOX)) {
      assertTrue("No restraint crosses the periodic boundary.", crossesBoundary(ffx));
    }

    int n = ffx.getNumberOfVariables();
    double[] x = ffx.getCoordinates(new double[n]);
    double[] ffxGradient = new double[n];
    double[] openMMGradient = new double[n];
    double[] lambdas = lambdaTerm ? new double[] {0.0, 0.3, 0.5, 0.9, 1.0, 0.0} : new double[] {1.0};
    double previous = Double.NaN;
    for (double lambda : lambdas) {
      if (lambdaTerm) {
        ffx.setLambda(lambda);
        openMM.setLambda(lambda);
      }
      double expected = ffx.energyAndGradient(x, ffxGradient);
      double actual = openMM.energyAndGradient(x, openMMGradient);
      String message = backend + " lambda " + lambda + "\n" + properties;
      assertEquals(message, expected, actual, 1.0e-3);
      for (int i = 0; i < n; i++) {
        assertEquals(message, ffxGradient[i], openMMGradient[i], 1.0e-3);
      }
      // The restraints contribute, and change with lambda.
      double restraint = ffx.getRestrainDistancePotentialEnergy().getEnergy();
      assertTrue(message, restraint > 1.0);
      assertTrue(message, Double.isNaN(previous) || abs(restraint - previous) > 1.0);
      previous = restraint;
    }
    ffx.destroy();
    openMM.destroy();
  }

  /**
   * Check if a periodic image is closer than the direct distance for any restraint.
   */
  private static boolean crossesBoundary(ForceFieldEnergy energy) {
    for (RestrainDistance restraint : energy.getRestrainDistancePotentialEnergy().getRestrainDistances()) {
      double[] d = new double[3];
      sub(restraint.getAtom(0).getXYZ(null), restraint.getAtom(1).getXYZ(null), d);
      double direct = length2(d);
      if (energy.getCrystal().image(d) < direct - 1.0) {
        return true;
      }
    }
    return false;
  }
}

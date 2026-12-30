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
package ffx.potential.bonded;

import static ffx.potential.terms.RestrainDistancePotentialEnergy.configureRestrainDistances;
import static java.lang.Math.abs;
import static java.lang.Math.max;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;

import ffx.crystal.Crystal;
import ffx.potential.MolecularAssembly;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.apache.commons.configuration2.BaseConfiguration;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Checks how distance restraints depend on lambda.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class RestrainDistanceTest extends PotentialTest {

  /** The restraint without a lambda dependence. */
  private static final String RESTRAINT = "1 4 5.0 0.0 1.0";
  private static final double[] LAMBDAS = {0.0, 0.1, 0.25, 0.3, 0.5, 0.75, 1.0};
  private MolecularAssembly assembly;
  private double fullEnergy;

  @Before
  public void openAssembly() {
    assembly = new PotentialsUtils().openQuietly(getResourcePath("watertiny.xyz"));
    RestrainDistance[] restraints = configure(true, RESTRAINT);
    fullEnergy = restraints[0].energy(false);
  }

  @After
  public void destroyAssembly() {
    assembly.destroy();
  }

  /**
   * Restraints depend on lambda only if there is a window or function, and the system supports it.
   */
  @Test
  public void testNoLambdaDependence() {
    double[] full = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    checkWeights(true, "", full);
    checkWeights(true, "CONSTANT", full);
    checkWeights(true, "0.25 0.75 CONSTANT", full);
    checkWeights(false, "0.25 0.75", full);
    checkWeights(false, "0.25 0.75 BELL", full);
  }

  /**
   * A lambda window without a function is linear.
   */
  @Test
  public void testLambdaWindow() {
    checkWeights(true, "0.0 1.0", LAMBDAS);
    // The default end of the window is 1.0.
    checkWeights(true, "0.0", LAMBDAS);
    checkWeights(true, "0.5", 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 1.0);
    checkWeights(true, "0.25 0.75", 0.0, 0.0, 0.0, 0.1, 0.5, 1.0, 1.0);
    checkWeights(true, "0.25 0.75 LINEAR", 0.0, 0.0, 0.0, 0.1, 0.5, 1.0, 1.0);
    // The default window is 0.75 to 1.0.
    checkWeights(true, "LINEAR", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0);
  }

  /**
   * The value of the function at the ends of the window is used outside of it.
   */
  @Test
  public void testOutsideWindow() {
    checkWeights(true, "0.25 0.75 QUADRATIC", 0.0, 0.0, 0.0, 0.01, 0.25, 1.0, 1.0);
    checkWeights(true, "0.25 0.75 MULTIPLICATIVE", 0.0, 0.0, 0.0, 0.00856, 0.5, 1.0, 1.0);
    // These functions are not one at the end of the window.
    checkWeights(true, "0.25 0.75 BELL", 0.0, 0.0, 0.0, 0.05792, 1.0, 0.0, 0.0);
    checkWeights(true, "0.25 0.75 TRIG true", 1.0, 1.0, 1.0, 0.975528258147577, 0.5, 0.0, 0.0);
    checkWeights(true, "0.25 0.75 MULTIPLICATIVE 1.0 0.0", 1.0, 1.0, 1.0, 0.99144, 0.5, 0.0, 0.0);
  }

  /**
   * Lines that cannot be used are ignored, without an effect on the others.
   */
  @Test
  public void testInvalidRestraints() {
    assertNull(configure(true, RESTRAINT + " SQUARE"));
    // An empty window.
    assertNull(configure(true, RESTRAINT + " 1.0"));
    assertNull(configure(true, RESTRAINT + " 0.5 0.5"));
    assertNull(configure(true, RESTRAINT + " 0.8 0.2 LINEAR"));
    RestrainDistance[] restraints = configure(true, RESTRAINT + " 1.0", RESTRAINT);
    assertNotNull(restraints);
    assertEquals(1, restraints.length);
  }

  private RestrainDistance[] configure(boolean lambdaTerm, String... restraints) {
    CompositeConfiguration properties = new CompositeConfiguration();
    properties.addConfiguration(new BaseConfiguration());
    for (String restraint : restraints) {
      properties.addProperty("restrain-distance", restraint);
    }
    Crystal crystal = assembly.getCrystal();
    return configureRestrainDistances(properties, assembly.getAtomArray(), crystal, lambdaTerm);
  }

  /**
   * Check the energy at each lambda value, and the lambda derivatives.
   */
  private void checkWeights(boolean lambdaTerm, String function, double... weights) {
    RestrainDistance[] restraints = configure(lambdaTerm, RESTRAINT + " " + function);
    assertNotNull(function, restraints);
    assertEquals(function, 1, restraints.length);
    RestrainDistance restraint = restraints[0];
    for (int i = 0; i < LAMBDAS.length; i++) {
      restraint.setLambda(LAMBDAS[i]);
      assertEquals(function + " at " + LAMBDAS[i], weights[i] * fullEnergy, restraint.energy(false),
          1.0e-10 * fullEnergy);
    }
    // The points are not close to the ends of the windows, where the slope can change.
    double d = 1.0e-4;
    for (double lambda = 0.03; lambda < 1.0; lambda += 0.05) {
      restraint.setLambda(lambda + d);
      double plus = restraint.energy(false);
      double plusSlope = restraint.getdEdL();
      restraint.setLambda(lambda - d);
      double minus = restraint.energy(false);
      double minusSlope = restraint.getdEdL();
      restraint.setLambda(lambda);
      restraint.energy(false);
      double slope = (plus - minus) / (2.0 * d);
      double curvature = (plusSlope - minusSlope) / (2.0 * d);
      String message = function + " at " + lambda;
      assertEquals(message, slope, restraint.getdEdL(), 1.0e-5 * max(fullEnergy, abs(slope)));
      assertEquals(message, curvature, restraint.getd2EdL2(), 1.0e-5 * max(fullEnergy, abs(curvature)));
    }
  }
}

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
package ffx.potential.nonbonded;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.nonbonded.pme.Polarization;
import ffx.potential.utils.EnergyException;
import ffx.potential.utils.PotentialTest;
import ffx.potential.utils.PotentialsUtils;
import org.junit.After;
import org.junit.Test;

import java.util.HashMap;
import java.util.Map;

/**
 * Test what happens if the induced dipoles do not converge.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class SCFFallbackTest extends PotentialTest {

  /**
   * Water with periodic boundary conditions (Ewald summation).
   */
  private static final String WATER = "watertiny.xyz";
  /**
   * A crystal with four molecules of 27 atoms, evaluated with AMOEBA.
   */
  private static final String CRYSTAL = "Y.P1.xyz";
  /**
   * A peptide in generalized Kirkwood implicit solvent.
   */
  private static final String PEPTIDE = "ALA-HIE.pdb";
  /**
   * An SOR parameter that never converges, used to make the SCF fail for a normal structure.
   */
  private static final String DIVERGE = "2.5";

  private final PotentialsUtils utils = new PotentialsUtils();
  private final Map<String, String> previous = new HashMap<>();

  /**
   * Restore the properties.
   */
  @After
  public void restoreProperties() {
    previous.forEach((key, value) -> {
      if (value == null) {
        System.clearProperty(key);
      } else {
        System.setProperty(key, value);
      }
    });
  }

  /**
   * Open a structure using the given properties (pairs of a name and a value).
   */
  private MolecularAssembly open(String file, String... properties) {
    for (String key : new String[]{"polarization", "scf-algorithm", "polar-sor", "sor-scf-fallback",
        "direct-scf-fallback"}) {
      set(key, null);
    }
    set("polarizeterm", "true");
    set("umaterm", "false");
    set("polar-eps", "1.0e-9");
    for (int i = 0; i < properties.length; i += 2) {
      set(properties[i], properties[i + 1]);
    }
    return utils.openQuietly(getResourcePath(file));
  }

  private void set(String key, String value) {
    if (!previous.containsKey(key)) {
      previous.put(key, System.getProperty(key));
    }
    if (value == null) {
      System.clearProperty(key);
    } else {
      System.setProperty(key, value);
    }
  }

  /**
   * Move the second molecule of the crystal on top of the first.
   */
  private static double[] clash(ForceFieldEnergy energy) {
    double[] x = energy.getCoordinates(new double[energy.getNumberOfVariables()]);
    for (int i = 0; i < 81; i++) {
      x[81 + i] = x[i] + 0.25;
    }
    return x;
  }

  /**
   * The fallback for a structure whose dipoles can be converged must give the converged energy and
   * gradient, and the direct fallback must give those of direct polarization.
   */
  private void checkFallback(String file, double tolerance) {
    ForceFieldEnergy mutual = open(file).getPotentialEnergy();
    ForceFieldEnergy direct = open(file, "polarization", "DIRECT").getPotentialEnergy();
    ForceFieldEnergy sor = open(file, "scf-algorithm", "SOR", "polar-sor", DIVERGE).getPotentialEnergy();
    ForceFieldEnergy toDirect = open(file, "scf-algorithm", "SOR", "polar-sor", DIVERGE,
        "sor-scf-fallback", "false", "direct-scf-fallback", "true").getPotentialEnergy();

    int n = mutual.getNumberOfVariables();
    double[] x = mutual.getCoordinates(new double[n]);
    double[] g = new double[n];
    double[] expected = new double[n];

    double eMutual = mutual.energyAndGradient(x, expected);
    // Repeat the evaluation to check that no setting was changed by the previous one.
    for (int i = 0; i < 2; i++) {
      assertEquals(eMutual, sor.energyAndGradient(x, g), tolerance);
      assertEquals(mutual.getPolarizationEnergy(), sor.getPolarizationEnergy(), tolerance);
      assertArrayEquals(expected, g, 10.0 * tolerance);
    }

    double eDirect = direct.energyAndGradient(x, expected);
    assertNotEquals(eMutual, eDirect, 0.1);
    for (int i = 0; i < 2; i++) {
      assertEquals(eDirect, toDirect.energyAndGradient(x, g), 1.0e-8);
      assertEquals(direct.getPolarizationEnergy(), toDirect.getPolarizationEnergy(), 1.0e-8);
      assertArrayEquals(expected, g, 1.0e-8);
      // Mutual polarization is tried again for the next structure.
      assertEquals(Polarization.MUTUAL, toDirect.getPmeNode().getPolarizationType());
    }
  }

  /**
   * The fallback methods for a periodic system.
   */
  @Test
  public void testFallbackEwald() {
    checkFallback(WATER, 1.0e-4);
  }

  /**
   * The fallback methods for implicit solvent, where both the vacuum and the solvated dipoles are needed.
   */
  @Test
  public void testFallbackGeneralizedKirkwood() {
    set("forcefield", "AMOEBA_BIO_2018");
    set("gkterm", "true");
    checkFallback(PEPTIDE, 1.0e-4);
  }

  /**
   * Without a fallback method the evaluation stops. Direct polarization is never used unless requested.
   */
  @Test
  public void testNoFallback() {
    ForceFieldEnergy energy = open(WATER, "scf-algorithm", "SOR", "polar-sor", DIVERGE,
        "sor-scf-fallback", "false").getPotentialEnergy();
    energy.setPrintOnFailure(false, false);
    double[] x = energy.getCoordinates(new double[energy.getNumberOfVariables()]);
    assertThrows(EnergyException.class, () -> energy.energy(x));
  }

  /**
   * For molecules on top of each other, the dipoles converge using the most conservative SOR parameter.
   * The same object then gives the right energy for a normal structure.
   */
  @Test
  public void testClash() {
    ForceFieldEnergy energy = open(CRYSTAL).getPotentialEnergy();
    double[] x = energy.getCoordinates(new double[energy.getNumberOfVariables()]);
    double eNormal = energy.energy(x);
    double[] clash = clash(energy);

    // The SCF fails for this structure.
    ForceFieldEnergy stop = open(CRYSTAL, "sor-scf-fallback", "false").getPotentialEnergy();
    stop.setPrintOnFailure(false, false);
    assertThrows(EnergyException.class, () -> stop.energy(clash));
    assertEquals(eNormal, stop.energy(x), 1.0e-6);

    ForceFieldEnergy reference = open(CRYSTAL, "scf-algorithm", "SOR", "polar-sor", "0.10",
        "sor-scf-fallback", "false").getPotentialEnergy();
    reference.energy(clash);
    energy.energy(clash);
    assertEquals(reference.getPolarizationEnergy(), energy.getPolarizationEnergy(), 1.0e-3);
    assertEquals(eNormal, energy.energy(x), 1.0e-6);
  }

  /**
   * If the SCF fails for the isolated molecule of an alchemical system, the settings for the
   * periodic system are restored.
   */
  @Test
  public void testFailureOfIsolatedMolecule() {
    // The isolated molecule always uses SOR, while the periodic system uses conjugate gradients.
    MolecularAssembly assembly = open(CRYSTAL, "lambdaterm", "true", "polar-sor", DIVERGE,
        "sor-scf-fallback", "false", "ligand-vapor-elec", "true");
    Atom[] atoms = assembly.getAtomArray();
    for (int i = 0; i < 27; i++) {
      atoms[i].setApplyLambda(true);
    }
    ForceFieldEnergy energy = assembly.getPotentialEnergy();
    energy.setPrintOnFailure(false, false);
    energy.setLambda(0.9);
    ParticleMeshEwald pme = energy.getPmeNode();
    double ewald = pme.getEwaldCoefficient();
    double cutoff = pme.getEwaldCutoff();
    assertTrue(ewald > 0.0);
    double[] x = energy.getCoordinates(new double[energy.getNumberOfVariables()]);
    assertThrows(EnergyException.class, () -> energy.energy(x));
    assertEquals(ewald, pme.getEwaldCoefficient(), 0.0);
    assertEquals(cutoff, pme.getEwaldCutoff(), 0.0);
    for (Atom atom : atoms) {
      assertTrue(atom.getUse());
    }
  }
}

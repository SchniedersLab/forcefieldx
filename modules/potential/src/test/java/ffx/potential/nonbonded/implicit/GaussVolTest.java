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
package ffx.potential.nonbonded.implicit;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import edu.rit.pj.ParallelTeam;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;
import ffx.potential.parameters.VDWType;
import ffx.potential.utils.PotentialsUtils;
import ffx.utilities.FFXTest;
import java.io.File;
import java.util.Arrays;
import org.junit.Test;

/**
 * Test the GaussVol volume, surface area and their gradients.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class GaussVolTest extends FFXTest {

  /** The Parallel Java property that sets the default loop schedule. */
  private static final String PJ_SCHEDULE = "pj.schedule";

  private static final double TOLERANCE = 1.0e-8;
  /** The surface area is a finite-difference, which amplifies round-off. */
  private static final double SURFACE_AREA_TOLERANCE = 1.0e-5;

  /**
   * The threads keep their own overlap trees between loops, so the parallel code must agree with the
   * serial code no matter which default schedule is requested.
   */
  @Test
  public void testParallelSchedules() throws Exception {
    MolecularAssembly assembly = open("crambin.xyz");
    ForceField forceField = assembly.getForceField();
    Atom[] atoms = assembly.getAtomArray();
    double[][] positions = getPositions(atoms);

    // Without a ParallelTeam, the serial code is used.
    GaussVol serial = new GaussVol(atoms, forceField, null);
    serial.computeVolumeAndSA(positions);

    String originalSchedule = System.getProperty(PJ_SCHEDULE);
    ParallelTeam parallelTeam = new ParallelTeam(4);
    try {
      for (String schedule : new String[] {"fixed", "dynamic(1)", "guided"}) {
        System.setProperty(PJ_SCHEDULE, schedule);
        GaussVol parallel = new GaussVol(atoms, forceField, parallelTeam);
        // The trees are reused by later evaluations.
        for (int i = 0; i < 3; i++) {
          parallel.computeVolumeAndSA(positions);
          String message = schedule + " schedule, evaluation " + i;
          assertEquals(message, serial.getVolume(), parallel.getVolume(), TOLERANCE);
          assertEquals(message, serial.getSurfaceArea(), parallel.getSurfaceArea(),
              SURFACE_AREA_TOLERANCE);
          assertArrayEquals(message, serial.getSelfVolumeFractions(),
              parallel.getSelfVolumeFractions(), TOLERANCE);
          assertArrayEquals(message, serial.getVolumeGradient(), parallel.getVolumeGradient(),
              TOLERANCE);
          assertArrayEquals(message, serial.getSurfaceAreaGradient(),
              parallel.getSurfaceAreaGradient(), SURFACE_AREA_TOLERANCE);
        }
      }
    } finally {
      if (originalSchedule == null) {
        System.clearProperty(PJ_SCHEDULE);
      } else {
        System.setProperty(PJ_SCHEDULE, originalSchedule);
      }
      parallelTeam.shutdown();
    }
  }

  /** A radius that changes after construction must be used for every atom, including the last one. */
  @Test
  public void testRadiusUpdate() throws Exception {
    MolecularAssembly assembly = open("ethylbenzene.xyz");
    ForceField forceField = assembly.getForceField();
    // Hydrogen atoms are excluded by default, so only use the heavy atoms.
    Atom[] atoms = Arrays.stream(assembly.getAtomArray())
        .filter(atom -> !atom.isHydrogen()).toArray(Atom[]::new);
    double[][] positions = getPositions(atoms);

    ParallelTeam parallelTeam = new ParallelTeam(4);
    try {
      for (int i = 0; i < atoms.length; i++) {
        GaussVol serial = new GaussVol(atoms, forceField, null);
        GaussVol parallel = new GaussVol(atoms, forceField, parallelTeam);
        double originalVolume = serial.computeVolumeAndSA(positions);

        // Increase the radius of one atom.
        VDWType vdwType = atoms[i].getVDWType();
        atoms[i].setVDWType(new VDWType(vdwType.atomClass, 1.3 * vdwType.radius,
            vdwType.wellDepth, vdwType.reductionFactor));
        GaussVol expected = new GaussVol(atoms, forceField, null);
        expected.computeVolumeAndSA(positions);
        serial.computeVolumeAndSA(positions);
        parallel.computeVolumeAndSA(positions);
        atoms[i].setVDWType(vdwType);

        String message = "Atom " + i;
        assertTrue(message, expected.getVolume() > originalVolume + 1.0);
        for (GaussVol gaussVol : new GaussVol[] {serial, parallel}) {
          assertEquals(message, expected.getVolume(), gaussVol.getVolume(), TOLERANCE);
          assertEquals(message, expected.getSurfaceArea(), gaussVol.getSurfaceArea(),
              SURFACE_AREA_TOLERANCE);
          assertArrayEquals(message, expected.getVolumeGradient(), gaussVol.getVolumeGradient(),
              TOLERANCE);
        }
      }
    } finally {
      parallelTeam.shutdown();
    }
  }

  private MolecularAssembly open(String filename) {
    File structure = new File(getClass().getClassLoader().getResource(filename).getPath());
    return new PotentialsUtils().open(structure);
  }

  private static double[][] getPositions(Atom[] atoms) {
    double[][] positions = new double[atoms.length][3];
    for (int i = 0; i < atoms.length; i++) {
      atoms[i].getXYZ(positions[i]);
    }
    return positions;
  }
}

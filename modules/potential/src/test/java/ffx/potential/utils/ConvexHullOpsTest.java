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
package ffx.potential.utils;

import static org.junit.Assert.assertEquals;

import ffx.potential.bonded.Atom;
import ffx.utilities.FFXTest;
import java.util.Random;
import org.junit.Test;

/**
 * Tests the maximum distance between atoms, including atoms that do not have a convex hull.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ConvexHullOpsTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-12;

  /**
   * Benzene in the plane z = 0 has 12 atoms, but no convex hull. The largest distance is between
   * hydrogen atoms on opposite sides of the ring.
   */
  @Test
  public void testFlatBenzene() {
    double carbon = 1.394;
    double hydrogen = 2.480;
    double[][] xyz = new double[12][3];
    for (int i = 0; i < 6; i++) {
      double angle = i * Math.PI / 3.0;
      xyz[i] = new double[] {carbon * Math.cos(angle), carbon * Math.sin(angle), 0.0};
      xyz[i + 6] = new double[] {hydrogen * Math.cos(angle), hydrogen * Math.sin(angle), 0.0};
    }
    assertEquals(2.0 * hydrogen, ConvexHullOps.maxDist(createAtoms(xyz)), TOLERANCE);
  }

  /**
   * Atoms on a line, and atoms that are all at the same position.
   */
  @Test
  public void testLineAndPoint() {
    double[][] line = new double[12][3];
    double[][] point = new double[12][3];
    for (int i = 0; i < 12; i++) {
      line[i][1] = 1.2 * i;
      point[i][1] = 1.2;
    }
    assertEquals(11 * 1.2, ConvexHullOps.maxDist(createAtoms(line)), TOLERANCE);
    assertEquals(0.0, ConvexHullOps.maxDist(createAtoms(point)), TOLERANCE);
  }

  /**
   * The convex hull is used for more than 10 atoms, and must agree with a loop over all pairs.
   */
  @Test
  public void testRandomAtoms() {
    Random random = new Random(1);
    for (int n : new int[] {0, 1, 2, 10, 11, 100, 1000}) {
      double[][] xyz = new double[n][3];
      double expected = 0.0;
      for (int i = 0; i < n; i++) {
        for (int k = 0; k < 3; k++) {
          xyz[i][k] = 20.0 * random.nextDouble();
        }
        for (int j = 0; j < i; j++) {
          double dx = xyz[i][0] - xyz[j][0];
          double dy = xyz[i][1] - xyz[j][1];
          double dz = xyz[i][2] - xyz[j][2];
          expected = Math.max(expected, Math.sqrt(dx * dx + dy * dy + dz * dz));
        }
      }
      assertEquals(n + " atoms", expected, ConvexHullOps.maxDist(createAtoms(xyz)), TOLERANCE);
    }
  }

  private static Atom[] createAtoms(double[][] xyz) {
    Atom[] atoms = new Atom[xyz.length];
    for (int i = 0; i < xyz.length; i++) {
      atoms[i] = new Atom(i + 1, "X", null, xyz[i]);
    }
    return atoms;
  }
}

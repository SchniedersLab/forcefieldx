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
package ffx.potential.mlp;

import ffx.crystal.Crystal;
import ffx.crystal.ReplicatesCrystal;
import ffx.potential.bonded.Atom;
import ffx.potential.utils.PotentialTest;
import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

/**
 * Unit tests for {@link MLPNeighborList}.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPNeighborListTest extends PotentialTest {

  private static final double TOLERANCE = 1.0e-9;

  @Test
  public void testAperiodicWaterGraph() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);

    // Water molecule coordinates (O, H1, H2)
    double[] coords = new double[]{
        0.0, 0.0, 0.119262,
        0.0, 0.763239, -0.477047,
        0.0, -0.763239, -0.477047
    };

    neighborList.buildList(atoms(3), coords, null);

    // 3 atoms within 5.0 A -> 3 pairs -> 6 directed edges
    assertEquals(6, neighborList.getNumEdges());

    long[] edgeIndex = neighborList.getEdgeIndex();
    assertNotNull(edgeIndex);
    assertEquals(12, edgeIndex.length);

    double[] shifts = neighborList.getShifts();
    double[] unitShifts = neighborList.getUnitShifts();
    assertEquals(18, shifts.length);
    assertEquals(18, unitShifts.length);

    // For aperiodic systems, all shifts and unit shifts should be zero
    for (int i = 0; i < 18; i++) {
      assertEquals(0.0, shifts[i], TOLERANCE);
      assertEquals(0.0, unitShifts[i], TOLERANCE);
    }

    // Cell matrix should be all zeros
    double[][] cell = neighborList.getCell();
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        assertEquals(0.0, cell[i][j], TOLERANCE);
      }
    }
  }

  @Test
  public void testCutoffFiltering() {
    // Cutoff of 1.2 A includes O-H bonds (~0.957 A) but excludes H-H (~1.526 A)
    MLPNeighborList neighborList = new MLPNeighborList(1.2);

    double[] coords = new double[]{
        0.0, 0.0, 0.119262,
        0.0, 0.763239, -0.477047,
        0.0, -0.763239, -0.477047
    };

    neighborList.buildList(atoms(3), coords, null);

    // 2 bonds -> 4 directed edges
    assertEquals(4, neighborList.getNumEdges());
  }

  @Test
  public void testPeriodicBoxShifts() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    Crystal crystal = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");

    // Two atoms separated across the periodic boundary along X:
    // atom 0 at x=0.5, atom 1 at x=9.5 -> direct distance = 9.0 A, wrapped distance = 1.0 A
    double[] coords = new double[]{
        0.5, 5.0, 5.0,
        9.5, 5.0, 5.0
    };

    neighborList.buildList(atoms(2), coords, crystal);

    assertEquals(2, neighborList.getNumEdges());

    long[] edgeIndex = neighborList.getEdgeIndex();
    assertEquals(4, edgeIndex.length);

    // Check cell matrix
    double[][] cell = neighborList.getCell();
    assertEquals(10.0, cell[0][0], TOLERANCE);
    assertEquals(10.0, cell[1][1], TOLERANCE);
    assertEquals(10.0, cell[2][2], TOLERANCE);

    // Shifts should reflect the minimum image convention
    double[] unitShifts = neighborList.getUnitShifts();
    // One edge will have shift [-1, 0, 0] or [1, 0, 0] and the other will have the opposite
    boolean foundPositiveShift = false;
    boolean foundNegativeShift = false;
    for (int e = 0; e < 2; e++) {
      double sx = unitShifts[3 * e];
      if (Math.abs(sx - 1.0) < TOLERANCE) {
        foundPositiveShift = true;
      } else if (Math.abs(sx + 1.0) < TOLERANCE) {
        foundNegativeShift = true;
      }
    }
    assertTrue("Should find positive unit shift along X", foundPositiveShift);
    assertTrue("Should find negative unit shift along X", foundNegativeShift);
  }

  @Test
  public void testTriclinicLatticeMatrix() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    Crystal crystal = new Crystal(10.0, 12.0, 14.0, 80.0, 85.0, 75.0, "P1");

    double[] coords = new double[]{
        0.0, 0.0, 0.0,
        1.0, 1.0, 1.0
    };

    neighborList.buildList(atoms(2), coords, crystal);

    double[][] cell = neighborList.getCell();
    // Verify Ai matrix matches crystal lattice vectors
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        assertEquals(crystal.Ai[i][j], cell[i][j], TOLERANCE);
      }
    }
  }

  @Test
  public void testSmallUnitCellReplication() {
    // 3.0 A box with 5.0 A cutoff requires cell replication
    Crystal unitCell = new Crystal(3.0, 3.0, 3.0, 90.0, 90.0, 90.0, "P1");
    Crystal searchCell = ReplicatesCrystal.replicatesCrystalFactory(unitCell, 10.0);

    // Verify search cell is properly expanded
    assertTrue(searchCell.interfacialRadiusA > 5.0);
    assertTrue(searchCell.interfacialRadiusB > 5.0);
    assertTrue(searchCell.interfacialRadiusC > 5.0);
  }

  @Test
  public void testFloatArrayAccessors() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    Crystal crystal = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");

    double[] coords = new double[]{
        0.5, 5.0, 5.0,
        9.5, 5.0, 5.0
    };

    neighborList.buildList(atoms(2), coords, crystal);

    float[] shiftsFloat = neighborList.getShiftsFloat();
    float[] unitShiftsFloat = neighborList.getUnitShiftsFloat();
    float[][] cellFloat = neighborList.getCellFloat();

    assertNotNull(shiftsFloat);
    assertNotNull(unitShiftsFloat);
    assertNotNull(cellFloat);
    assertEquals(6, shiftsFloat.length);
    assertEquals(6, unitShiftsFloat.length);
    assertEquals(10.0f, cellFloat[0][0], 1.0e-5f);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testInvalidCutoff() {
    new MLPNeighborList(-1.0);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testZeroCutoff() {
    new MLPNeighborList(0.0);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testNullAtoms() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    neighborList.buildList(null, null);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testEmptyAtoms() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    neighborList.buildList(new Atom[0], null);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testInvalidCoordinatesLength() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    neighborList.buildList(atoms(2), new double[]{0.0, 0.0}, null);
  }

  @Test(expected = IllegalArgumentException.class)
  public void testNaNCoordinate() {
    MLPNeighborList neighborList = new MLPNeighborList(5.0);
    neighborList.buildList(atoms(1), new double[]{Double.NaN, 0.0, 0.0}, null);
  }

  // ---- Verlet-list reuse -------------------------------------------------------------------

  private static double[] scatter(int n, double[] lengths, long seed) {
    java.util.Random random = new java.util.Random(seed);
    double[] coordinates = new double[3 * n];
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < 3; k++) {
        coordinates[3 * i + k] = lengths[k] * random.nextDouble();
      }
    }
    return coordinates;
  }

  /** Sorted "i,j,a,b,c" directed-edge keys of a built list. */
  private static java.util.List<String> edgeKeys(MLPNeighborList list) {
    long[] index = list.getEdgeIndex();
    double[] unit = list.getUnitShifts();
    int count = list.getNumEdges();
    java.util.List<String> keys = new java.util.ArrayList<>();
    for (int e = 0; e < count; e++) {
      keys.add(index[e] + "," + index[count + e] + "," + Math.round(unit[3 * e]) + ","
          + Math.round(unit[3 * e + 1]) + "," + Math.round(unit[3 * e + 2]));
    }
    java.util.Collections.sort(keys);
    return keys;
  }

  /** Independent brute-force image enumeration. */
  private static java.util.List<String> bruteForce(double[] x, Crystal crystal, double cutoff) {
    int n = x.length / 3;
    int range = (int) Math.ceil(cutoff / Math.min(crystal.interfacialRadiusA,
        Math.min(crystal.interfacialRadiusB, crystal.interfacialRadiusC))) + 1;
    java.util.List<String> keys = new java.util.ArrayList<>();
    double[] frac = new double[3];
    double[] cart = new double[3];
    for (int a = -range; a <= range; a++) {
      for (int b = -range; b <= range; b++) {
        for (int c = -range; c <= range; c++) {
          frac[0] = a;
          frac[1] = b;
          frac[2] = c;
          crystal.toCartesianCoordinates(frac, cart);
          for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
              if (i == j && a == 0 && b == 0 && c == 0) {
                continue;
              }
              double d2 = 0;
              for (int k = 0; k < 3; k++) {
                double d = x[3 * j + k] - x[3 * i + k] + cart[k];
                d2 += d * d;
              }
              if (d2 < cutoff * cutoff) {
                keys.add(i + "," + j + "," + a + "," + b + "," + c);
              }
            }
          }
        }
      }
    }
    java.util.Collections.sort(keys);
    return keys;
  }

  private static java.util.List<String> fresh(Atom[] atoms, double[] x, Crystal crystal, double cutoff) {
    try (MLPNeighborList list = new MLPNeighborList(cutoff, 0.0, 1)) {
      list.buildList(atoms, x, crystal);
      return edgeKeys(list);
    }
  }

  @Test
  public void testFreshPeriodicMatchesBruteForce() {
    Crystal crystal = new Crystal(11.0, 12.5, 13.0, 80.0, 95.0, 72.0, "P1");
    Atom[] atoms = atoms(16);
    double[] x = scatter(16, new double[]{11, 12.5, 13}, 1);
    assertEquals(bruteForce(x, crystal, 5.0), fresh(atoms, x, crystal, 5.0));
    // A cell smaller than the cutoff: many images and self images.
    Crystal small = new Crystal(3.5, 4.0, 4.5, 90.0, 90.0, 90.0, "P1");
    double[] y = scatter(3, new double[]{3.5, 4, 4.5}, 2);
    assertEquals(bruteForce(y, small, 5.0), fresh(atoms(3), y, small, 5.0));
  }

  @Test
  public void testReuseMatchesFreshSearchAfterSmallMotion() {
    Crystal crystal = new Crystal(11.0, 12.5, 13.0, 80.0, 95.0, 72.0, "P1");
    Atom[] atoms = atoms(16);
    double[] x = scatter(16, new double[]{11, 12.5, 13}, 3);
    java.util.Random random = new java.util.Random(4);
    try (MLPNeighborList list = new MLPNeighborList(5.0, 1.0, 2)) {
      list.buildList(atoms, x, crystal);
      assertEquals(1, list.getRebuildCount());
      assertEquals(fresh(atoms, x, crystal, 5.0), edgeKeys(list));
      for (int step = 0; step < 20; step++) {
        // Random walk with per-step moves of at most 0.02 A, so the skin check never triggers
        // for the first several steps and the stored candidates must stay exact.
        for (int i = 0; i < x.length; i++) {
          x[i] += 0.02 * (random.nextDouble() - 0.5);
        }
        list.buildList(atoms, x, crystal);
        assertEquals("step " + step, fresh(atoms, x, crystal, 5.0), edgeKeys(list));
      }
      assertTrue("candidates must be reused", list.getRebuildCount() < 21);
      assertEquals(1, list.getRebuildCount());
    }
  }

  @Test
  public void testLargeMotionAndWrappingTriggerRebuild() {
    Crystal crystal = new Crystal(11.0, 12.5, 13.0, 80.0, 95.0, 72.0, "P1");
    Atom[] atoms = atoms(16);
    double[] x = scatter(16, new double[]{11, 12.5, 13}, 5);
    try (MLPNeighborList list = new MLPNeighborList(5.0, 1.0, 1)) {
      list.buildList(atoms, x, crystal);
      // Move one atom more than skin / 2.
      x[0] += 0.6;
      list.buildList(atoms, x, crystal);
      assertEquals(2, list.getRebuildCount());
      assertEquals(fresh(atoms, x, crystal, 5.0), edgeKeys(list));
      // Wrap an atom by one lattice vector: no physical change, but stored shifts would be stale.
      double[] frac = {1, 0, 0};
      double[] cart = new double[3];
      crystal.toCartesianCoordinates(frac, cart);
      for (int k = 0; k < 3; k++) {
        x[3 + k] += cart[k];
      }
      list.buildList(atoms, x, crystal);
      assertEquals(3, list.getRebuildCount());
      assertEquals(fresh(atoms, x, crystal, 5.0), edgeKeys(list));
      assertEquals(bruteForce(x, crystal, 5.0), edgeKeys(list));
    }
  }

  @Test
  public void testUnitCellChangeUpdatesSearchInPlace() {
    Crystal crystal = new Crystal(12.0, 12.5, 13.0, 90.0, 90.0, 90.0, "P1");
    Atom[] atoms = atoms(12);
    double[] x = scatter(12, new double[]{12, 12.5, 13}, 6);
    try (MLPNeighborList list = new MLPNeighborList(5.0, 1.0, 1)) {
      list.buildList(atoms, x, crystal);
      assertEquals(fresh(atoms, x, crystal, 5.0), edgeKeys(list));
      // Slightly different cell: same replicate counts, in-place update.
      assertTrue(crystal.changeUnitCellParameters(12.2, 12.4, 13.1, 90.0, 91.0, 90.0));
      list.buildList(atoms, x, crystal);
      assertEquals(2, list.getRebuildCount());
      assertEquals(fresh(atoms, x, crystal, 5.0), edgeKeys(list));
      assertEquals(bruteForce(x, crystal, 5.0), edgeKeys(list));
      // A much smaller cell changes the number of replicates.
      assertTrue(crystal.changeUnitCellParameters(7.0, 7.5, 8.0, 90.0, 91.0, 90.0));
      double[] y = scatter(12, new double[]{7, 7.5, 8}, 7);
      list.buildList(atoms, y, crystal);
      assertEquals(3, list.getRebuildCount());
      assertEquals(bruteForce(y, crystal, 5.0), edgeKeys(list));
      // And back again, then to an aperiodic system and back.
      assertTrue(crystal.changeUnitCellParameters(12.0, 12.5, 13.0, 90.0, 90.0, 90.0));
      list.buildList(atoms, x, crystal);
      assertEquals(bruteForce(x, crystal, 5.0), edgeKeys(list));
      list.buildList(atoms, x, null);
      assertEquals(fresh(atoms, x, null, 5.0), edgeKeys(list));
      list.buildList(atoms, x, crystal);
      assertEquals(bruteForce(x, crystal, 5.0), edgeKeys(list));
    }
  }

  @Test
  public void testAperiodicReuse() {
    Atom[] atoms = atoms(30);
    double[] x = scatter(30, new double[]{9, 9, 9}, 8);
    java.util.Random random = new java.util.Random(9);
    try (MLPNeighborList list = new MLPNeighborList(4.0, 1.0, 1)) {
      for (int step = 0; step < 10; step++) {
        for (int i = 0; i < x.length; i++) {
          x[i] += 0.03 * (random.nextDouble() - 0.5);
        }
        list.buildList(atoms, x, null);
        assertEquals(fresh(atoms, x, null, 4.0), edgeKeys(list));
      }
      assertEquals(1, list.getRebuildCount());
    }
  }

  @Test
  public void testFilterFromParentMatchesIndependentList() {
    Crystal crystal = new Crystal(11.0, 12.5, 13.0, 80.0, 95.0, 72.0, "P1");
    Atom[] atoms = atoms(16);
    double[] x = scatter(16, new double[]{11, 12.5, 13}, 10);
    try (MLPNeighborList longRange = new MLPNeighborList(9.0, 2.0, 1);
         MLPNeighborList shortRange = new MLPNeighborList(5.0, 2.0, 1)) {
      longRange.buildList(atoms, x, crystal);
      shortRange.filterFrom(longRange);
      assertEquals(fresh(atoms, x, crystal, 5.0), edgeKeys(shortRange));
      assertEquals(fresh(atoms, x, crystal, 9.0), edgeKeys(longRange));
      assertEquals(0, shortRange.getRebuildCount());
    }
  }

  @Test
  public void testSkinChangesNothingButSpeed() {
    Crystal crystal = new Crystal(11.0, 12.5, 13.0, 80.0, 95.0, 72.0, "P1");
    Atom[] atoms = atoms(16);
    double[] x = scatter(16, new double[]{11, 12.5, 13}, 11);
    for (double skin : new double[]{0.0, 0.5, 2.0, 4.0}) {
      try (MLPNeighborList list = new MLPNeighborList(5.0, skin, 1)) {
        list.buildList(atoms, x, crystal);
        assertEquals("skin " + skin, bruteForce(x, crystal, 5.0), edgeKeys(list));
      }
    }
  }

  @Test(expected = IllegalArgumentException.class)
  public void testNegativeSkin() {
    new MLPNeighborList(5.0, -1.0);
  }

  private static Atom[] atoms(int n) {
    Atom[] atoms = new Atom[n];
    for (int i = 0; i < n; i++) {
      atoms[i] = new Atom(i + 1, "C", null, new double[]{0.0, 0.0, 0.0});
    }
    return atoms;
  }
}

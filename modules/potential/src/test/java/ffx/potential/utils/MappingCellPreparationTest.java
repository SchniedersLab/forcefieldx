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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.crystal.Crystal;
import ffx.crystal.ReplicatesCrystal;
import org.junit.Test;

/**
 * Tests deterministic mapping-cell replicate balancing.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MappingCellPreparationTest {

  @Test
  public void testCutoffLowerBoundAndUnitCellFallback() {
    Crystal unitCell = new Crystal(8.0, 10.0, 12.0, 90.0, 90.0, 90.0, "P1");
    Crystal replicated = new ReplicatesCrystal(unitCell, 2, 3, 1, 0.0);
    assertArrayEquals(new int[]{2, 3, 1}, MappingCellPreparation.lowerBound(replicated));
    assertArrayEquals(new int[]{1, 1, 1}, MappingCellPreparation.lowerBound(unitCell));
  }

  @Test
  public void testSmallestCommonCountCanUseNonMultipleReplicateDimensions() {
    Crystal first = new Crystal(8.0, 10.0, 12.0, 90.0, 90.0, 90.0, "P21/n");
    Crystal second = new Crystal(9.0, 9.0, 13.0, 90.0, 90.0, 120.0, "P3");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(first,
        new int[]{2, 2, 1}, null, 1, second, new int[]{1, 1, 1}, null, 1);

    assertEquals(24L, result.moleculeCount());
    assertEquals(24L, count(first, result.replicates1(), 1));
    assertEquals(24L, count(second, result.replicates2(), 1));
    assertArrayEquals(new int[]{3, 2, 1}, result.replicates1());
    assertEquals(8L, product(result.replicates2()));
    assertAboveBounds(new int[]{2, 2, 1}, result.replicates1());
    assertAboveBounds(new int[]{1, 1, 1}, result.replicates2());
    // The count step is 12; 12 is below the first lower-bound count of 16, so 24 is minimal.
  }

  @Test
  public void testRoySizedExampleBalancesAt256Molecules() {
    Crystal y = new Crystal(10.0, 12.0, 14.0, 90.0, 90.0, 90.0, "P21/n");
    Crystal yn = new Crystal(10.0, 12.0, 14.0, 90.0, 90.0, 90.0, "P21");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(y,
        new int[]{4, 4, 4}, null, 1, yn, new int[]{8, 4, 4}, null, 1);

    assertEquals(256L, result.moleculeCount());
    assertArrayEquals(new int[]{4, 4, 4}, result.replicates1());
    assertArrayEquals(new int[]{8, 4, 4}, result.replicates2());
  }

  @Test
  public void testZPrimeTwoIsIncludedInBalancedMoleculeCounts() {
    Crystal p1 = new Crystal(8.0, 10.0, 12.0, 90.0, 90.0, 90.0, "P1");
    Crystal pMinus1 = new Crystal(9.0, 11.0, 13.0, 90.0, 90.0, 90.0, "P-1");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(p1,
        new int[]{1, 1, 1}, null, 2, pMinus1, new int[]{1, 1, 1}, null, 2);

    assertEquals(4L, result.moleculeCount());
    assertEquals(4L, count(p1, result.replicates1(), 2));
    assertEquals(4L, count(pMinus1, result.replicates2(), 2));
    assertEquals(2L, product(result.replicates1()));
    assertEquals(1L, product(result.replicates2()));
  }

  @Test
  public void testMixedZPrimeAutomaticallyBalancesTotalMoleculeCounts() {
    Crystal pMinus1 = new Crystal(8.0, 10.0, 12.0, 90.0, 90.0, 90.0, "P-1");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(pMinus1,
        new int[]{1, 1, 1}, null, 1, pMinus1, new int[]{1, 1, 1}, null, 2);

    assertEquals(4L, result.moleculeCount());
    assertEquals(4L, count(pMinus1, result.replicates1(), 1));
    assertEquals(4L, count(pMinus1, result.replicates2(), 2));
    assertEquals(2L, product(result.replicates1()));
    assertEquals(1L, product(result.replicates2()));
  }

  @Test
  public void testMixedZPrimeExplicitVectorsMustHaveEqualTotalMoleculeCounts() {
    Crystal pMinus1 = new Crystal(8.0, 10.0, 12.0, 90.0, 90.0, 90.0, "P-1");
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(pMinus1,
        new int[]{1, 1, 1}, new int[]{1, 1, 1}, 1,
        pMinus1, new int[]{1, 1, 1}, new int[]{1, 1, 1}, 2));
  }

  @Test
  public void testZPrimeTwoExplicitVectorsCanBalanceDifferentSymmetryCounts() {
    Crystal p1 = new Crystal(8.0, 10.0, 12.0, 90.0, 90.0, 90.0, "P1");
    Crystal pMinus1 = new Crystal(9.0, 11.0, 13.0, 90.0, 90.0, 90.0, "P-1");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(p1,
        new int[]{1, 1, 1}, new int[]{2, 1, 1}, 2, pMinus1, new int[]{1, 1, 1},
        new int[]{1, 1, 1}, 2);

    assertEquals(4L, result.moleculeCount());
    assertArrayEquals(new int[]{2, 1, 1}, result.replicates1());
    assertArrayEquals(new int[]{1, 1, 1}, result.replicates2());
  }

  @Test
  public void testDeterministicAxisChoiceAndNonOrthogonalWidths() {
    Crystal cubic = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(cubic,
        new int[]{1, 1, 1}, null, 1, cubic, new int[]{1, 1, 1}, new int[]{2, 1, 1}, 1);
    assertArrayEquals(new int[]{1, 1, 2}, result.replicates1());
    assertArrayEquals(new int[]{2, 1, 1}, result.replicates2());

    Crystal triclinic = new Crystal(8.0, 12.0, 14.0, 78.0, 83.0, 71.0, "P1");
    MappingCellPreparation.Result triclinicResult = MappingCellPreparation.balance(triclinic,
        new int[]{1, 1, 1}, null, 1, triclinic, new int[]{1, 1, 1}, new int[]{4, 1, 1}, 1);
    assertEquals(4L, triclinicResult.moleculeCount());
    assertEquals(4L, count(triclinic, triclinicResult.replicates1(), 1));
  }

  @Test
  public void testOneExplicitVectorIsFixedAndMustBeCompatible() {
    Crystal unitCell = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(unitCell,
        new int[]{2, 2, 1}, null, 1, unitCell, new int[]{1, 1, 1}, new int[]{9, 1, 1}, 1);
    assertArrayEquals(new int[]{3, 3, 1}, result.replicates1());
    assertArrayEquals(new int[]{9, 1, 1}, result.replicates2());
    assertEquals(9L, result.moleculeCount());
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(unitCell,
        new int[]{5, 1, 1}, null, 1, unitCell, new int[]{1, 1, 1}, new int[]{4, 1, 1}, 1));
  }

  @Test
  public void testBothExplicitVectorsMustHaveEqualCounts() {
    Crystal unitCell = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");
    MappingCellPreparation.Result result = MappingCellPreparation.balance(unitCell,
        new int[]{1, 1, 1}, new int[]{2, 2, 1}, 1,
        unitCell, new int[]{1, 1, 1}, new int[]{1, 2, 2}, 1);
    assertEquals(4L, result.moleculeCount());
    assertArrayEquals(new int[]{2, 2, 1}, result.replicates1());
    assertArrayEquals(new int[]{1, 2, 2}, result.replicates2());
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(unitCell,
        new int[]{1, 1, 1}, new int[]{2, 1, 1}, 1,
        unitCell, new int[]{1, 1, 1}, new int[]{1, 1, 1}, 1));
  }

  @Test
  public void testExplicitVectorsMayBeBelowCutoffBoundsAndAreDefensivelyCopied() {
    Crystal unitCell = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");
    int[] explicit = {1, 1, 1};
    var result = MappingCellPreparation.balance(unitCell, new int[]{3, 3, 3}, explicit, 1,
        unitCell, new int[]{2, 2, 2}, explicit, 1);
    explicit[0] = 9;
    result.replicates1()[1] = 9;
    assertArrayEquals(new int[]{1, 1, 1}, result.replicates1());
    assertArrayEquals(new int[]{1, 1, 1}, result.replicates2());
    assertEquals(1L, result.moleculeCount());
  }

  @Test
  public void testRejectsMalformedVectorsAndOverflow() {
    Crystal unitCell = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P1");
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(unitCell,
        new int[]{1, 1}, null, 1, unitCell, new int[]{1, 1, 1}, null, 1));
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(unitCell,
        new int[]{1, 1, 1}, new int[]{0, 1, 1}, 1,
        unitCell, new int[]{1, 1, 1}, null, 1));
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(unitCell,
        new int[]{Integer.MAX_VALUE, Integer.MAX_VALUE, Integer.MAX_VALUE}, null, 1,
        unitCell, new int[]{1, 1, 1}, null, 1));
    assertThrows(IllegalArgumentException.class, () -> MappingCellPreparation.balance(unitCell,
        new int[]{1, 1, 1}, null, 0, unitCell, new int[]{1, 1, 1}, null, 1));
  }

  private static long count(Crystal crystal, int[] replicates, int zPrime) {
    long count = crystal.getNumSymOps() * (long) zPrime;
    for (int replicate : replicates) {
      count *= replicate;
    }
    return count;
  }

  private static long product(int[] replicates) {
    return (long) replicates[0] * replicates[1] * replicates[2];
  }

  private static void assertAboveBounds(int[] lowerBounds, int[] replicates) {
    for (int axis = 0; axis < 3; axis++) {
      assertTrue(replicates[axis] >= lowerBounds[axis]);
    }
  }
}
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
package ffx.numerics.math;

import static ffx.numerics.math.HilbertCurveTransforms.MAX_BITS;
import static ffx.numerics.math.HilbertCurveTransforms.coordinatesToHilbertIndex;
import static ffx.numerics.math.HilbertCurveTransforms.hilbertIndexToCoordinates;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Random;
import java.util.Set;
import org.junit.Test;

/**
 * Tests for {@link HilbertCurveTransforms}. The expected coordinates were produced by the original C++ code from
 * Rice University (hilbert.cpp, hilbert_i2c and hilbert_c2i), and the defining properties of a Hilbert curve are
 * checked exhaustively for every setting that has at most 16 bits: every cell is visited exactly once, the curve
 * starts at the origin, and every step moves to a neighboring cell.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class HilbertCurveTransformsTest extends FFXTest {

  /** Parse "x,y x,y ..." into an array of coordinate arrays. */
  private static long[][] parse(String sequence) {
    String[] cells = sequence.split(" ");
    long[][] result = new long[cells.length][];
    for (int i = 0; i < cells.length; i++) {
      result[i] = Arrays.stream(cells[i].split(",")).mapToLong(Long::parseLong).toArray();
    }
    return result;
  }

  private static void assertSequence(int nBonds, int nBits, String sequence) {
    long[][] expected = parse(sequence);
    assertEquals(1L << (nBonds * nBits), expected.length);
    for (int index = 0; index < expected.length; index++) {
      assertArrayEquals("nBonds " + nBonds + " nBits " + nBits + " index " + index,
          expected[index], hilbertIndexToCoordinates(nBonds, nBits, index));
      assertEquals("nBonds " + nBonds + " nBits " + nBits + " coordinates " + Arrays.toString(expected[index]),
          index, coordinatesToHilbertIndex(nBonds, nBits, expected[index]));
    }
  }

  private static long manhattan(long[] a, long[] b) {
    long distance = 0;
    for (int d = 0; d < a.length; d++) {
      distance += Math.abs(a[d] - b[d]);
    }
    return distance;
  }

  /** The original rotation update was missing the increment, which moved the start of the curve to [1, 1]. */
  @Test
  public void testTwoDimensionalCurves() {
    assertSequence(2, 1, "0,0 1,0 1,1 0,1");
    assertSequence(2, 2, "0,0 0,1 1,1 1,0 2,0 3,0 3,1 2,1 2,2 3,2 3,3 2,3 1,3 1,2 0,2 0,3");
  }

  @Test
  public void testThreeAndFourDimensionalCurves() {
    assertSequence(3, 1, "0,0,0 1,0,0 1,1,0 0,1,0 0,1,1 1,1,1 1,0,1 0,0,1");
    assertSequence(3, 2, "0,0,0 0,1,0 0,1,1 0,0,1 1,0,1 1,1,1 1,1,0 1,0,0 2,0,0 2,0,1 3,0,1 3,0,0 3,1,0 3,1,1 2,1,1 2,1,0 "
        + "2,2,0 2,2,1 3,2,1 3,2,0 3,3,0 3,3,1 2,3,1 2,3,0 1,3,0 0,3,0 0,2,0 1,2,0 1,2,1 0,2,1 0,3,1 1,3,1 "
        + "1,3,2 0,3,2 0,2,2 1,2,2 1,2,3 0,2,3 0,3,3 1,3,3 2,3,3 2,3,2 3,3,2 3,3,3 3,2,3 3,2,2 2,2,2 2,2,3 "
        + "2,1,3 2,1,2 3,1,2 3,1,3 3,0,3 3,0,2 2,0,2 2,0,3 1,0,3 1,1,3 1,1,2 1,0,2 0,0,2 0,1,2 0,1,3 0,0,3");
    assertSequence(4, 1, "0,0,0,0 1,0,0,0 1,1,0,0 0,1,0,0 0,1,1,0 1,1,1,0 1,0,1,0 0,0,1,0 "
        + "0,0,1,1 1,0,1,1 1,1,1,1 0,1,1,1 0,1,0,1 1,1,0,1 1,0,0,1 0,0,0,1");
  }

  /** Values from the original C++ for settings that use up to 63 bits (the largest supported). */
  @Test
  public void testLargeValuesFromTheOriginalImplementation() {
    Object[][] cases = {
        {20, 3, 996336907464411650L, "1,7,0,6,1,7,7,2,1,5,2,7,7,4,3,0,4,6,1,5"},
        {30, 2, 401905240161315749L, "0,1,0,0,0,3,3,2,2,2,3,2,2,1,3,3,1,1,1,2,0,3,2,1,3,0,2,2,2,0"},
        {2, 31, 3219990853841432377L, "1397490747,1881878798"},
        {31, 2, 4215229378009379046L, "3,2,1,3,2,0,2,0,3,1,0,0,0,1,0,2,0,0,1,1,1,1,0,3,0,2,3,2,1,0,3"},
        {3, 21, 2359197874551029721L, "1425091,1479068,22208"},
        {7, 9, 8214076328837610078L, "360,251,75,463,29,35,429"},
        {9, 7, 633300806845433014L, "17,111,6,29,127,117,33,15,61"},
        {21, 3, 3404894179229998095L, "2,3,5,0,4,6,3,3,3,1,3,4,4,4,3,1,0,4,5,7,2"},
    };
    for (Object[] c : cases) {
      int nBonds = (Integer) c[0];
      int nBits = (Integer) c[1];
      long index = (Long) c[2];
      long[] expected = Arrays.stream(((String) c[3]).split(",")).mapToLong(Long::parseLong).toArray();
      assertEquals(nBonds, expected.length);
      assertArrayEquals("nBonds " + nBonds + " nBits " + nBits, expected, hilbertIndexToCoordinates(nBonds, nBits, index));
      assertEquals("nBonds " + nBonds + " nBits " + nBits, index, coordinatesToHilbertIndex(nBonds, nBits, expected));
    }
    // The largest supported index in one dimension and in two (a 63 bit index and a 31 bit coordinate).
    assertArrayEquals(new long[] {Long.MAX_VALUE}, hilbertIndexToCoordinates(1, 63, Long.MAX_VALUE));
    assertEquals(Long.MAX_VALUE, coordinatesToHilbertIndex(1, 63, new long[] {Long.MAX_VALUE}));
  }

  /**
   * Every cell is visited once, the curve starts at the origin and ends at (0, ..., 0, 2^nBits - 1), each step moves
   * to a neighbor (distance exactly 1), and the two conversions are inverses, for every setting with up to 16 bits.
   */
  @Test
  public void testExhaustiveHilbertCurveProperties() {
    int settings = 0;
    for (int nBonds = 1; nBonds <= 16; nBonds++) {
      for (int nBits = 1; nBonds * nBits <= 16; nBits++) {
        long cells = 1L << (nBonds * nBits);
        long side = 1L << nBits;
        Set<String> visited = new HashSet<>();
        long[] previous = null;
        for (long index = 0; index < cells; index++) {
          long[] coordinates = hilbertIndexToCoordinates(nBonds, nBits, index);
          String message = "nBonds " + nBonds + " nBits " + nBits + " index " + index;
          assertEquals(message, nBonds, coordinates.length);
          for (long c : coordinates) {
            assertTrue(message, c >= 0 && c < side);
          }
          assertTrue(message + " is visited twice", visited.add(Arrays.toString(coordinates)));
          assertEquals(message, index, coordinatesToHilbertIndex(nBonds, nBits, coordinates));
          if (previous == null) {
            assertArrayEquals(message + " is not the origin", new long[nBonds], coordinates);
          } else {
            assertEquals(message + " is not a neighbor of " + Arrays.toString(previous), 1L, manhattan(previous, coordinates));
          }
          previous = coordinates;
        }
        assertEquals((int) cells, visited.size());
        long[] end = new long[nBonds];
        end[nBonds - 1] = side - 1;
        assertArrayEquals("nBonds " + nBonds + " nBits " + nBits + " end", end, previous);
        settings++;
      }
    }
    assertEquals(16 + 8 + 5 + 4 + 3 + 2 + 2 + 2 + 1 + 1 + 1 + 1 + 1 + 1 + 1 + 1, settings);
  }

  /** Large settings cannot be enumerated: check the round trip, the range and the neighbor property at random indices. */
  @Test
  public void testRandomIndicesForLargeSettings() {
    Random random = new Random(1);
    int checked = 0;
    for (int nBonds = 2; nBonds <= MAX_BITS; nBonds++) {
      for (int nBits = 1; nBonds * nBits <= MAX_BITS; nBits++) {
        int bits = nBonds * nBits;
        long cells = 1L << bits;
        for (int trial = 0; trial < 25; trial++) {
          long index = trial == 0 ? 0 : trial == 1 ? cells - 2 : (random.nextLong() & (cells - 1));
          long[] a = hilbertIndexToCoordinates(nBonds, nBits, index);
          String message = "nBonds " + nBonds + " nBits " + nBits + " index " + index;
          for (long c : a) {
            assertTrue(message, c >= 0 && c < (1L << nBits));
          }
          assertEquals(message, index, coordinatesToHilbertIndex(nBonds, nBits, a));
          if (index + 1 < cells) {
            long[] b = hilbertIndexToCoordinates(nBonds, nBits, index + 1);
            assertEquals(message + " and the next index are not neighbors", 1L, manhattan(a, b));
          }
          checked++;
        }
      }
    }
    // 25 trials for each of the 210 settings with 2 or more bonds (the sum of 63 / nBonds, rounded down).
    assertEquals(210 * 25, checked);
  }

  @Test
  public void testOneDimensionAndOneBit() {
    // One dimension is the identity.
    for (long index : new long[] {0, 1, 2, 7, 255, 1L << 40, Long.MAX_VALUE}) {
      assertArrayEquals(new long[] {index}, hilbertIndexToCoordinates(1, 63, index));
      assertEquals(index, coordinatesToHilbertIndex(1, 63, new long[] {index}));
    }
    // One bit per dimension is a Gray code, so neighboring indices differ in one coordinate.
    for (int nBonds = 2; nBonds <= MAX_BITS; nBonds += 7) {
      Random random = new Random(nBonds);
      for (int trial = 0; trial < 50; trial++) {
        long index = random.nextLong() & ((1L << nBonds) - 2);
        long[] a = hilbertIndexToCoordinates(nBonds, 1, index);
        long[] b = hilbertIndexToCoordinates(nBonds, 1, index + 1);
        assertEquals(1L, manhattan(a, b));
        assertEquals(index, coordinatesToHilbertIndex(nBonds, 1, a));
      }
    }
  }

  /**
   * A scan over a number of torsions per bond that is not a power of two (as in TorsionSearch): the grid has 2^nBits cells
   * per side, the cells with a coordinate of at least nTorsions are skipped, and every combination is still visited once.
   */
  @Test
  public void testNonPowerOfTwoScan() {
    int nTorsions = 3;
    int nBits = 2;
    int nBonds = 3;
    Set<String> states = new HashSet<>();
    long skipped = 0;
    for (long index = 0; index < (1L << (nBonds * nBits)); index++) {
      long[] state = hilbertIndexToCoordinates(nBonds, nBits, index);
      if (Arrays.stream(state).anyMatch(s -> s >= nTorsions)) {
        skipped++;
        continue;
      }
      assertTrue(states.add(Arrays.toString(state)));
    }
    assertEquals(27, states.size());
    assertEquals(64 - 27, skipped);
    // The scan starts at the all zero state, which is the initial structure.
    assertArrayEquals(new long[nBonds], hilbertIndexToCoordinates(nBonds, nBits, 0));
  }

  /** Up to 63 bits fit in a non-negative long. Beyond that the answer cannot be represented, so it must not be silent. */
  @Test
  public void testSizeLimits() {
    assertEquals(63, MAX_BITS);
    // The largest supported sizes work.
    assertEquals(63, hilbertIndexToCoordinates(63, 1, 5).length);
    assertEquals(3, hilbertIndexToCoordinates(3, 21, 5).length);
    assertEquals(1, hilbertIndexToCoordinates(1, 63, 5).length);
    // 64 bits used to return meaningless coordinates without an error.
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(2, 32, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(4, 16, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(8, 8, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(64, 1, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(1, 64, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(Integer.MAX_VALUE, 2, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(0, 2, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(-1, 2, 0));
    assertThrows(IllegalArgumentException.class, () -> hilbertIndexToCoordinates(2, 0, 0));
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(2, 32, new long[2]));
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(0, 2, new long[0]));
  }

  @Test
  public void testInvalidCoordinates() {
    // The wrong number of coordinates.
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(3, 2, new long[] {0, 1}));
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(2, 2, new long[] {0, 1, 2}));
    // A coordinate that does not fit in nBits would overlap its neighbor when the coordinates are packed.
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(2, 2, new long[] {4, 0}));
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(2, 2, new long[] {0, -1}));
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(1, 3, new long[] {8}));
    assertThrows(IllegalArgumentException.class, () -> coordinatesToHilbertIndex(1, 63, new long[] {-1}));
    // The largest coordinate is fine.
    assertEquals(coordinatesToHilbertIndex(2, 2, new long[] {3, 3}), 10L);
  }
}

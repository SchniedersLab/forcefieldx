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
package ffx.numerics.atomic;

import static org.junit.Assert.assertEquals;

import edu.rit.pj.IntegerForLoop;
import edu.rit.pj.IntegerSchedule;
import edu.rit.pj.ParallelRegion;
import edu.rit.pj.ParallelTeam;
import ffx.numerics.atomic.AtomicDoubleArray.AtomicDoubleArrayImpl;
import ffx.numerics.math.Double3;
import ffx.utilities.FFXTest;
import org.junit.Test;

/**
 * Tests that each implementation of the AtomicDoubleArray interface gives the same results. All values are
 * small integers, so that sums are exact and do not depend on the order of the additions.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class AtomicDoubleArrayTest extends FFXTest {

  private static final int THREADS = 4;

  /**
   * An operation on a range of a loop.
   */
  private interface RangeOperation {

    void run(int threadID, int first, int last);
  }

  /**
   * Execute a parallel loop.
   */
  private static void loop(ParallelTeam team, int iterations, IntegerSchedule schedule, RangeOperation operation)
      throws Exception {
    team.execute(new ParallelRegion() {
      @Override
      public void run() throws Exception {
        execute(0, iterations - 1, new IntegerForLoop() {
          @Override
          public IntegerSchedule schedule() {
            return schedule;
          }

          @Override
          public void run(int first, int last) {
            operation.run(getThreadIndex(), first, last);
          }
        });
      }
    });
  }

  /**
   * Add and subtract values from many threads: index i of the array receives a net value of i + 1 for each round.
   */
  private static void accumulate(ParallelTeam team, AtomicDoubleArray array, int size, int rounds) throws Exception {
    loop(team, size * rounds, IntegerSchedule.dynamic(), (threadID, first, last) -> {
      for (int i = first; i <= last; i++) {
        int index = i % size;
        array.add(threadID, index, 2.0 * index + 5.0);
        array.sub(threadID, index, index + 4.0);
      }
    });
  }

  private static void assertValues(AtomicDoubleArrayImpl impl, AtomicDoubleArray array, int size, double scale) {
    for (int i = 0; i < size; i++) {
      assertEquals(impl + " index " + i, scale * (i + 1.0), array.get(i), 0.0);
    }
  }

  /**
   * Each use of an array starts from zero. This includes arrays with fewer elements than threads, where some
   * threads do not take part in the loop that resets the array, but do add values later.
   */
  @Test
  public void testAccumulation() throws Exception {
    ParallelTeam team = new ParallelTeam(THREADS);
    try {
      for (AtomicDoubleArrayImpl impl : AtomicDoubleArrayImpl.values()) {
        for (int size : new int[] {1, THREADS - 1, THREADS, 101}) {
          int rounds = 2000 / size;
          AtomicDoubleArray array = impl.createInstance(THREADS, size);
          assertEquals(size, array.size());
          for (int use = 0; use < 6; use++) {
            // Reset by the ParallelTeam, by a fixed schedule and by a dynamic schedule.
            RangeOperation reset = array::reset;
            switch (use % 3) {
              case 0 -> array.reset(team, 0, size - 1);
              case 1 -> loop(team, size, IntegerSchedule.fixed(), reset);
              default -> loop(team, size, IntegerSchedule.dynamic(), reset);
            }
            accumulate(team, array, size, rounds);
            if (use % 2 == 0) {
              array.reduce(team, 0, size - 1);
            } else {
              array.reduce(0, size - 1);
            }
            assertValues(impl, array, size, rounds);
          }
        }
      }
    } finally {
      team.shutdown();
    }
  }

  /**
   * A second reduction does not change the values, and only includes what was added since the first.
   */
  @Test
  public void testRepeatedReduction() throws Exception {
    int size = 50;
    ParallelTeam team = new ParallelTeam(THREADS);
    try {
      for (AtomicDoubleArrayImpl impl : AtomicDoubleArrayImpl.values()) {
        AtomicDoubleArray array = impl.createInstance(THREADS, size);
        accumulate(team, array, size, 20);
        array.reduce(0, size - 1);
        array.reduce(team, 0, size - 1);
        assertValues(impl, array, size, 20.0);
        accumulate(team, array, size, 10);
        array.reduce(0, size - 1);
        assertValues(impl, array, size, 30.0);
      }
    } finally {
      team.shutdown();
    }
  }

  /**
   * Only the requested range is reset and reduced, and changes after a reduction use thread 0.
   */
  @Test
  public void testRangeScaleAndSet() {
    for (AtomicDoubleArrayImpl impl : AtomicDoubleArrayImpl.values()) {
      AtomicDoubleArray array = impl.createInstance(THREADS, 6);
      for (int threadID = 0; threadID < THREADS; threadID++) {
        for (int i = 0; i < 6; i++) {
          array.add(threadID, i, 1.0);
        }
      }
      array.reset(1, 1, 2);
      array.reduce(0, 5);
      array.scale(0, 3, 0.5);
      array.set(0, 4, 7.0);
      double[] expected = {4.0, 0.0, 0.0, 2.0, 7.0, 4.0};
      for (int i = 0; i < 6; i++) {
        assertEquals(impl + " index " + i, expected[i], array.get(i), 0.0);
      }
      // A larger array starts from zero after a reset.
      array.alloc(9);
      assertEquals(9, array.size());
      array.reset(0, 0, 8);
      array.add(THREADS - 1, 8, 3.0);
      array.reduce(0, 8);
      for (int i = 0; i < 9; i++) {
        assertEquals(impl + " index " + i, i == 8 ? 3.0 : 0.0, array.get(i), 0.0);
      }
    }
  }

  /**
   * The 3D array can be used by ParallelTeams of a different size, and has fewer elements than threads here.
   */
  @Test
  public void testThreeDimensionalArray() throws Exception {
    int size = THREADS - 1;
    int rounds = 500;
    ParallelTeam small = new ParallelTeam(2);
    ParallelTeam large = new ParallelTeam(THREADS);
    try {
      for (AtomicDoubleArrayImpl impl : AtomicDoubleArrayImpl.values()) {
        AtomicDoubleArray3D array = new AtomicDoubleArray3D(impl, size, THREADS);
        for (int use = 0; use < 4; use++) {
          array.reset(use % 2 == 0 ? small : large);
          loop(large, size * rounds, IntegerSchedule.dynamic(), (threadID, first, last) -> {
            for (int i = first; i <= last; i++) {
              int index = i % size;
              array.add(threadID, index, index, 2.0, 5.0);
              array.sub(threadID, index, new Double3(0.0, 1.0, 2.0));
            }
          });
          array.reduce(use % 2 == 0 ? large : small);
          for (int i = 0; i < size; i++) {
            assertEquals(impl + " x " + i, rounds * (double) i, array.getX(i), 0.0);
            assertEquals(impl + " y " + i, rounds, array.getY(i), 0.0);
            assertEquals(impl + " z " + i, 3.0 * rounds, array.getZ(i), 0.0);
          }
        }
      }
    } finally {
      small.shutdown();
      large.shutdown();
    }
  }

  /**
   * One line is written for each element.
   */
  @Test
  public void testToString() {
    for (int size : new int[] {1, 5}) {
      AtomicDoubleArray3D array = new AtomicDoubleArray3D(AtomicDoubleArrayImpl.MULTI, size, THREADS);
      assertEquals(size, array.toString().lines().count());
      assertEquals(size, array.toString(" Atom %d ").lines().count());
    }
  }
}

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
package ffx.crystal;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.List;
import org.junit.Test;

/**
 * Test creating symmetry operators from coordinate triplets.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class SymOpTest extends FFXTest {

  /**
   * The operators of all 230 space groups are unchanged by writing and reading coordinate triplets.
   */
  @Test
  public void testParseAllSpaceGroups() {
    for (int number = 1; number <= 230; number++) {
      SpaceGroup spaceGroup = SpaceGroupDefinitions.spaceGroupFactory(number);
      for (SymOp symOp : spaceGroup.symOps) {
        String triplet = symOp.toXYZString();
        SymOp parsed = SymOp.parseXYZ(triplet);
        assertNotNull(triplet, parsed);
        for (int i = 0; i < 3; i++) {
          assertArrayEquals(spaceGroup.pdbName + ": " + triplet, symOp.rot[i], parsed.rot[i], 0.0);
        }
        assertArrayEquals(spaceGroup.pdbName + ": " + triplet, symOp.tr, parsed.tr, 1.0e-12);
        assertTrue(symOp.isLatticeEquivalent(parsed));
      }
    }
  }

  /**
   * CIF files use many styles for the same operator.
   */
  @Test
  public void testParseStyles() {
    SymOp expected = new SymOp(new double[][] {{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}}, new double[] {0.5, 0.5, -0.25});
    for (String s : new String[] {"1/2-x,1/2+y,-1/4-z", "-x+1/2, y+1/2, -z-1/4", "'-X+0.5, +Y+.5, -Z-0.25'",
        " -x + 1/2 , 1/2 + y , -z - 1/4 "}) {
      SymOp symOp = SymOp.parseXYZ(s);
      assertNotNull(s, symOp);
      for (int i = 0; i < 3; i++) {
        assertArrayEquals(s, expected.rot[i], symOp.rot[i], 0.0);
      }
      assertArrayEquals(s, expected.tr, symOp.tr, 1.0e-12);
    }
    // More than one coordinate, and a rounded translation.
    SymOp symOp = SymOp.parseXYZ("x-y, x, z+0.1667");
    assertNotNull(symOp);
    assertArrayEquals(new double[] {1, -1, 0}, symOp.rot[0], 0.0);
    assertEquals(1.0 / 6.0, symOp.tr[2], 1.0e-12);
  }

  /**
   * Strings that do not define a symmetry operator are rejected.
   */
  @Test
  public void testParseInvalid() {
    for (String s : new String[] {"", "?", "x,y", "x,y,z,x", "x,y,", "x,y,q", "x,y,z+", "x,y,z+1/", "xy,x,z",
        "2x,y,z", "x,x,z", "1/2,y,z", "0"}) {
      assertNull(s, SymOp.parseXYZ(s));
    }
  }

  /**
   * Operators are equivalent if they differ by a lattice vector, but not for another setting.
   */
  @Test
  public void testContainsSymOps() {
    SpaceGroup spaceGroup = SpaceGroupDefinitions.spaceGroupFactory("P 1 21/c 1");
    assertTrue(spaceGroup.containsSymOps(
        List.of(SymOp.parseXYZ("-x,1/2+y,-1/2-z"), SymOp.parseXYZ("x,y,z"), SymOp.parseXYZ("1-x,-y,-z"))));
    // This operator belongs to P 1 21/n 1.
    assertFalse(spaceGroup.containsSymOps(List.of(SymOp.parseXYZ("x,y,z"), SymOp.parseXYZ("1/2-x,1/2+y,1/2-z"))));
  }
}

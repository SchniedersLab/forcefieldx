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
package ffx.realspace;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;

import edu.rit.pj.ParallelTeam;
import ffx.algorithms.misc.AlgorithmsTest;
import ffx.numerics.spline.TriCubicSpline;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.utils.PotentialsUtils;
import ffx.realspace.parsers.RealSpaceFile;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Random;
import org.junit.Test;

/**
 * Tests the real space target for a density map that covers only a part of the unit cell.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class RealSpaceDataTest extends AlgorithmsTest {

  /**
   * The length of the cubic unit cell in Angstroms.
   */
  private static final double CELL = 10.0;
  /**
   * The number of grid points along each unit cell axis.
   */
  private static final int GRID = 20;
  /**
   * The first grid point of the map along each axis.
   */
  private static final int[] ORIGIN = {-2, 3, 1};
  /**
   * The number of grid points in the map along each axis.
   */
  private static final int[] EXTENT = {7, 8, 9};

  /**
   * Move an atom through the map along each axis, including both edges. The atom contributes only if all
   * grid points that are used for the interpolation are in the map.
   */
  @Test
  public void testEdgesOfMap() throws IOException {
    float[] density = new float[EXTENT[0] * EXTENT[1] * EXTENT[2]];
    Random random = new Random(1);
    for (int i = 0; i < density.length; i++) {
      density[i] = random.nextFloat();
    }
    Path map = registerTemporaryDirectory().resolve("partial.map");
    writeMap(map, density);

    MolecularAssembly assembly = new PotentialsUtils().open(getResourcePath("alamet.pdb"));
    RealSpaceData data = new RealSpaceData(assembly, assembly.getProperties(), new ParallelTeam(2),
        new RealSpaceFile(map.toString()));
    try {
      assertFalse(data.getRefinementData()[0].isPeriodic());

      // Only use the first atom.
      Atom[] atoms = data.getRefinementModel().getScatteringAtoms();
      for (Atom atom : atoms) {
        atom.setUse(false);
      }
      Atom atom = atoms[0];
      atom.setUse(true);
      double weight = atom.getAtomType().atomicWeight;

      double[] offset = {0.3, 0.6, 0.1};
      TriCubicSpline spline = new TriCubicSpline();
      for (int axis = 0; axis < 3; axis++) {
        for (int i = -3; i < EXTENT[axis] + 3; i++) {
          // The grid point of the map before the atom.
          int[] index = {3, 3, 3};
          index[axis] = i;
          double[] xyz = new double[3];
          boolean inside = true;
          for (int j = 0; j < 3; j++) {
            xyz[j] = (ORIGIN[j] + index[j] + offset[j]) * CELL / GRID;
            inside &= index[j] - 1 >= 0 && index[j] + 2 <= EXTENT[j] - 1;
          }
          atom.setXYZ(xyz);

          double expected = 0.0;
          double[] expectedGradient = new double[3];
          if (inside) {
            double value = spline.spline(offset[0], offset[1], offset[2], cell(density, index),
                expectedGradient);
            expected = -weight * value;
            for (int j = 0; j < 3; j++) {
              expectedGradient[j] *= -weight * GRID / CELL;
            }
          }

          String message = "Axis " + axis + " grid point " + i;
          assertEquals(message, expected, data.computeRealSpaceTarget(), 1.0e-8);
          double[] gradient = new double[3];
          System.arraycopy(data.getRealSpaceGradient(null), 0, gradient, 0, 3);
          assertArrayEquals(message, expectedGradient, gradient, 1.0e-8);
        }
      }
    } finally {
      data.destroy();
    }
  }

  /**
   * Collect the 64 grid points around a position.
   */
  private static double[][][] cell(float[] density, int[] index) {
    double[][][] scalar = new double[4][4][4];
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++) {
        for (int k = 0; k < 4; k++) {
          int x = index[0] - 1 + i;
          int y = index[1] - 1 + j;
          int z = index[2] - 1 + k;
          scalar[i][j][k] = density[x + EXTENT[0] * (y + EXTENT[1] * z)];
        }
      }
    }
    return scalar;
  }

  /**
   * Write a CCP4 map for space group P1.
   */
  private static void writeMap(Path map, float[] density) throws IOException {
    ByteBuffer buffer = ByteBuffer.allocate(1024 + 4 * density.length).order(ByteOrder.LITTLE_ENDIAN);
    for (int extent : EXTENT) {
      buffer.putInt(extent);
    }
    // Mode 2 is for floating point data.
    buffer.putInt(2);
    for (int origin : ORIGIN) {
      buffer.putInt(origin);
    }
    for (int i = 0; i < 3; i++) {
      buffer.putInt(GRID);
    }
    for (int i = 0; i < 3; i++) {
      buffer.putFloat((float) CELL);
    }
    for (int i = 0; i < 3; i++) {
      buffer.putFloat(90.0f);
    }
    // The order of the axes.
    for (int i = 1; i <= 3; i++) {
      buffer.putInt(i);
    }
    // The space group follows the minimum, maximum and mean density.
    buffer.putInt(88, 1);
    // The machine stamp for little-endian byte order.
    buffer.put(212, (byte) 0x44).put(213, (byte) 0x41);
    buffer.position(1024);
    for (float value : density) {
      buffer.putFloat(value);
    }
    Files.write(map, buffer.array());
  }
}

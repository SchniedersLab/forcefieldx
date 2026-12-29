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
package ffx.numerics.quickhull;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.stream.IntStream;
import org.junit.Test;

/**
 * Tests convex hulls of points that are close to degenerate, such as atoms on the faces and edges of
 * the hull or along a line. StrictMath is used so that the points are the same on all platforms.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class DegenerateHullTest extends FFXTest {

  /**
   * The hull must include all points within this fraction of its size.
   */
  private static final double RELATIVE_TOLERANCE = 1.0e-7;

  /**
   * Lattice points on the faces and edges of a box, which are displaced by a small random amount.
   */
  @Test(timeout = 30000)
  public void testNoisyLattice() {
    for (int trial = 0; trial < 2000; trial++) {
      Random random = new Random(trial);
      List<double[]> points = lattice(random);
      double noise = StrictMath.pow(10.0, -16.0 + 8.0 * random.nextDouble());
      for (double[] point : points) {
        displace(point, noise, random);
      }
      checkHull("lattice " + trial, points, random);
    }
  }

  /**
   * Points on the triangles and lines defined by up to 12 points on a sphere.
   */
  @Test(timeout = 30000)
  public void testPointsOnFaces() {
    // The last two led to an endless loop while an error message was created.
    int[] trials = IntStream.concat(IntStream.range(0, 1000), IntStream.of(5418, 31489)).toArray();
    for (int trial : trials) {
      Random random = new Random(trial);
      List<double[]> points = sphere(5 + random.nextInt(8), random);
      int n = points.size();
      double noise = StrictMath.pow(10.0, -16.0 + 6.0 * random.nextDouble());
      for (int i = 0; i < 200; i++) {
        double[] a = points.get(random.nextInt(n));
        double[] b = points.get(random.nextInt(n));
        double[] c = points.get(random.nextInt(n));
        double u = random.nextDouble();
        double v = random.nextInt(3) == 0 ? 0.0 : (1.0 - u) * random.nextDouble();
        double[] point = new double[3];
        for (int k = 0; k < 3; k++) {
          point[k] = u * a[k] + v * b[k] + (1.0 - u - v) * c[k];
        }
        displace(point, noise, random);
        points.add(point);
      }
      Collections.shuffle(points, random);
      checkHull("faces " + trial, points, random);
    }
  }

  /**
   * Each point is present up to three times, either as exact copies or with a small displacement.
   */
  @Test(timeout = 30000)
  public void testCopies() {
    for (int trial = 0; trial < 1000; trial++) {
      Random random = new Random(trial);
      List<double[]> points = new ArrayList<>();
      for (double[] point : random.nextBoolean() ? sphere(5 + random.nextInt(300), random) : lattice(random)) {
        int copies = 1 + random.nextInt(3);
        double noise = random.nextBoolean() ? 0.0 : StrictMath.pow(10.0, -16.0 + 4.0 * random.nextDouble());
        for (int i = 0; i < copies; i++) {
          double[] copy = point.clone();
          displace(copy, noise, random);
          points.add(copy);
        }
      }
      Collections.shuffle(points, random);
      checkHull("copies " + trial, points, random);
    }
  }

  /**
   * Points that are almost on a line. This could lead to an endless loop.
   */
  @Test(timeout = 30000)
  public void testAlmostColinear() {
    int numHulls = 0;
    for (int trial = 0; trial < 2000; trial++) {
      Random random = new Random(trial);
      double width = StrictMath.pow(10.0, -14.0 + 13.0 * random.nextDouble());
      double thickness = width * StrictMath.pow(10.0, -8.0 * random.nextDouble());
      int n = 11 + random.nextInt(40);
      List<double[]> points = new ArrayList<>();
      for (int i = 0; i < n; i++) {
        points.add(new double[] {10.0 * random.nextDouble(), width * random.nextDouble(),
            thickness * random.nextDouble()});
      }
      rotate(points, random);
      try {
        checkHull("line " + trial, points, random);
        numHulls++;
      } catch (IllegalArgumentException e) {
        // Points that are colinear or coplanar within round-off do not have a hull.
        assertTrue(e.getMessage(), e.getMessage().startsWith("Input points appear to be co"));
        assertTrue("line " + trial + " with a thickness of " + thickness, thickness < 1.0e-6);
      }
    }
    assertTrue(numHulls > 500);
  }

  /**
   * The merged faces of a box with points on its faces and edges.
   */
  @Test
  public void testBox() {
    double[] coords = new double[3 * 27];
    for (int i = 0; i < 27; i++) {
      coords[3 * i] = i % 3;
      coords[3 * i + 1] = 2.0 * ((i / 3) % 3);
      coords[3 * i + 2] = 3.0 * (i / 9);
    }
    QuickHull3D hull = new QuickHull3D(coords);
    assertEquals(8, hull.getNumVertices());
    assertEquals(6, hull.getNumFaces());
    for (int[] face : hull.getFaces()) {
      assertEquals(4, face.length);
    }
    assertTrue(hull.check(null));
    hull.triangulate();
    assertEquals(8, hull.getNumVertices());
    assertEquals(12, hull.getNumFaces());
    assertEquals(2.0 * 4.0 * 6.0, getVolume(hull), 1.0e-12);
  }

  /**
   * The check method must use the tolerance that it is given.
   */
  @Test
  public void testCheckTolerance() {
    // The top of this box is folded by 0.01, which is merged into one face due to the explicit tolerance.
    double[] coords = {0, 0, 0, 9, 0, 0, 0, 9, 0, 9, 9, 0, 0, 0, 9, 9, 0, 9, 0, 9, 9, 9, 9, 9.01};
    QuickHull3D hull = new QuickHull3D();
    hull.setExplicitDistanceTolerance(0.05);
    hull.build(coords);
    assertEquals(6, hull.getNumFaces());
    assertTrue(hull.check(null));
    assertTrue(hull.check(null, 0.05));
    assertFalse(hull.check(null, 1.0e-6));
  }

  /**
   * An object can be used again after it was given points that do not have a hull.
   */
  @Test
  public void testInvalidPoints() {
    double[] coords = new double[3 * 50];
    Random random = new Random(1);
    for (int i = 0; i < coords.length; i++) {
      coords[i] = random.nextDouble();
    }
    QuickHull3D hull = new QuickHull3D();
    hull.build(coords);
    int numVertices = hull.getNumVertices();
    int numFaces = hull.getNumFaces();

    double[] flat = coords.clone();
    for (int i = 0; i < flat.length; i += 3) {
      flat[i] = 0.5;
    }
    assertNoHull(hull, flat);

    for (double value : new double[] {Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
      for (int index : new int[] {0, 1, 2, 60}) {
        double[] invalid = coords.clone();
        invalid[index] = value;
        assertNoHull(hull, invalid);
      }
    }

    hull.build(coords);
    assertEquals(numVertices, hull.getNumVertices());
    assertEquals(numFaces, hull.getNumFaces());
    assertTrue(hull.check(null));
  }

  private static void assertNoHull(QuickHull3D hull, double[] coords) {
    assertThrows(IllegalArgumentException.class, () -> hull.build(coords));
    assertEquals(0, hull.getNumVertices());
    assertEquals(0, hull.getNumFaces());
    assertEquals(0, hull.getVertices().length);
    assertEquals(0, hull.getFaces().length);
  }

  /**
   * Checks the Euler formula, that no point is outside the hull and that the maximum distance between
   * the vertices is the maximum distance between the points.
   */
  private static void checkHull(String message, List<double[]> points, Random random) {
    int n = points.size();
    double[] coords = new double[3 * n];
    for (int i = 0; i < n; i++) {
      System.arraycopy(points.get(i), 0, coords, 3 * i, 3);
    }
    QuickHull3D hull = new QuickHull3D();
    hull.build(coords);
    Point3d[] vertices = hull.getVertices();
    int[][] faces = hull.getFaces();

    int numHalfEdges = 0;
    for (int[] face : faces) {
      numHalfEdges += face.length;
    }
    assertEquals(message, 2 * (vertices.length + faces.length - 2), numHalfEdges);

    double maxPoints = 0.0;
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < i; j++) {
        double dx = coords[3 * i] - coords[3 * j];
        double dy = coords[3 * i + 1] - coords[3 * j + 1];
        double dz = coords[3 * i + 2] - coords[3 * j + 2];
        maxPoints = Math.max(maxPoints, Math.sqrt(dx * dx + dy * dy + dz * dz));
      }
    }
    double maxVertices = 0.0;
    for (int i = 0; i < vertices.length; i++) {
      for (int j = 0; j < i; j++) {
        maxVertices = Math.max(maxVertices, vertices[i].distance(vertices[j]));
      }
    }
    double tolerance = RELATIVE_TOLERANCE * maxPoints;
    assertEquals(message, maxPoints, maxVertices, tolerance);

    // The vertices must extend as far as the points in any direction.
    for (int i = 0; i < 50; i++) {
      double x = random.nextGaussian();
      double y = random.nextGaussian();
      double z = random.nextGaussian();
      double r = Math.sqrt(x * x + y * y + z * z);
      double pointExtent = Double.NEGATIVE_INFINITY;
      for (int j = 0; j < n; j++) {
        pointExtent = Math.max(pointExtent, (x * coords[3 * j] + y * coords[3 * j + 1] + z * coords[3 * j + 2]) / r);
      }
      double vertexExtent = Double.NEGATIVE_INFINITY;
      for (Point3d vertex : vertices) {
        vertexExtent = Math.max(vertexExtent, (x * vertex.x + y * vertex.y + z * vertex.z) / r);
      }
      assertEquals(message, pointExtent, vertexExtent, tolerance);
    }
  }

  private static double getVolume(QuickHull3D hull) {
    Point3d[] vertices = hull.getVertices();
    double volume = 0.0;
    for (int[] face : hull.getFaces()) {
      Vector3d cross = new Vector3d();
      cross.cross(vertices[face[1]], vertices[face[2]]);
      volume += vertices[face[0]].dot(cross) / 6.0;
    }
    return volume;
  }

  private static List<double[]> sphere(int n, Random random) {
    List<double[]> points = new ArrayList<>();
    for (int i = 0; i < n; i++) {
      double z = 2.0 * random.nextDouble() - 1.0;
      double phi = 2.0 * StrictMath.PI * random.nextDouble();
      double r = Math.sqrt(1.0 - z * z);
      points.add(new double[] {10.0 * r * StrictMath.cos(phi), 10.0 * r * StrictMath.sin(phi), 10.0 * z});
    }
    return points;
  }

  private static List<double[]> lattice(Random random) {
    int na = 2 + random.nextInt(5);
    int nb = 2 + random.nextInt(5);
    int nc = 2 + random.nextInt(5);
    List<double[]> points = new ArrayList<>();
    for (int i = 0; i < na; i++) {
      for (int j = 0; j < nb; j++) {
        for (int k = 0; k < nc; k++) {
          points.add(new double[] {1.1 * i, 1.3 * j, 0.9 * k});
        }
      }
    }
    Collections.shuffle(points, random);
    rotate(points, random);
    return points;
  }

  private static void displace(double[] point, double distance, Random random) {
    for (int k = 0; k < 3; k++) {
      point[k] += distance * (random.nextDouble() - 0.5);
    }
  }

  /**
   * Rotates the points about the z, x and y axes.
   */
  private static void rotate(List<double[]> points, Random random) {
    for (int axis = 0; axis < 3; axis++) {
      double angle = 2.0 * StrictMath.PI * random.nextDouble();
      double cos = StrictMath.cos(angle);
      double sin = StrictMath.sin(angle);
      int i = axis;
      int j = (axis + 1) % 3;
      for (double[] point : points) {
        double xi = point[i];
        double xj = point[j];
        point[i] = xi * cos - xj * sin;
        point[j] = xi * sin + xj * cos;
      }
    }
  }
}

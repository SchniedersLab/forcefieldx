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

import static ffx.potential.utils.Clustering.iterativeClustering;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ffx.potential.utils.Clustering.Conformation;
import ffx.utilities.FFXTest;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;
import org.apache.commons.math3.ml.clustering.CentroidCluster;
import org.junit.Test;

/**
 * Test the iterative clustering method.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ClusteringTest extends FFXTest {

  private static final int TRIALS = 200;
  private static final long SEED = 1;

  /** The best clustering must be found no matter which conformation is the best seed. */
  @Test
  public void testAnySeed() {
    int n = 4;
    for (int hub = 0; hub < n; hub++) {
      // All conformations are close to the hub, but not to each other.
      List<double[]> distances = new ArrayList<>();
      for (int i = 0; i < n; i++) {
        double[] row = new double[n];
        for (int j = 0; j < n; j++) {
          row[j] = (i == j) ? 0.0 : (i == hub || j == hub) ? 1.0 : 9.0;
        }
        distances.add(row);
      }
      List<CentroidCluster<Conformation>> clusters = iterativeClustering(distances, TRIALS, 2.0, SEED);
      assertEquals("Hub " + hub, 1, clusters.size());
      assertEquals("Hub " + hub, n, clusters.getFirst().getPoints().size());
    }
  }

  /** With a tolerance of zero, each conformation is its own cluster. */
  @Test(timeout = 10000)
  public void testZeroTolerance() {
    List<double[]> distances = randomDistances(10);
    List<CentroidCluster<Conformation>> clusters = iterativeClustering(distances, 1, 0.0, SEED);
    assertEquals(10, clusters.size());
    checkClusters(clusters, distances, 0.0);
  }

  /** Each conformation is in one cluster and is within the tolerance of the seed of that cluster. */
  @Test
  public void testTolerance() {
    List<double[]> distances = randomDistances(30);
    for (double tolerance : new double[] {0.5, 1.0, 2.0, 4.0}) {
      checkClusters(iterativeClustering(distances, 10, tolerance, SEED), distances, tolerance);
    }
    assertEquals(1, iterativeClustering(distances, 1, 100.0, SEED).size());
  }

  /** Equal random seeds must give equal clusters, and the clusters must depend on the seed. */
  @Test
  public void testRandomSeed() {
    List<double[]> distances = randomDistances(30);
    Set<String> results = new HashSet<>();
    for (long seed = 0; seed < 20; seed++) {
      String result = toString(iterativeClustering(distances, 1, 2.0, seed));
      assertEquals(result, toString(iterativeClustering(distances, 1, 2.0, seed)));
      results.add(result);
    }
    assertTrue(results.size() > 1);
  }

  private static String toString(List<CentroidCluster<Conformation>> clusters) {
    StringBuilder sb = new StringBuilder();
    for (CentroidCluster<Conformation> cluster : clusters) {
      for (Conformation conformation : cluster.getPoints()) {
        sb.append(conformation.getIndex()).append(' ');
      }
      sb.append('|');
    }
    return sb.toString();
  }

  private static void checkClusters(List<CentroidCluster<Conformation>> clusters,
      List<double[]> distances, double tolerance) {
    int[] count = new int[distances.size()];
    for (CentroidCluster<Conformation> cluster : clusters) {
      // The center of a cluster is the row of the distance matrix for its seed.
      double[] seed = cluster.getCenter().getPoint();
      for (Conformation conformation : cluster.getPoints()) {
        int index = conformation.getIndex();
        count[index]++;
        assertTrue(distances.get(index) == seed || seed[index] < tolerance);
      }
    }
    for (int c : count) {
      assertEquals(1, c);
    }
  }

  private static List<double[]> randomDistances(int n) {
    Random random = new Random(1);
    double[][] points = new double[n][2];
    for (double[] point : points) {
      point[0] = 10.0 * random.nextDouble();
      point[1] = 10.0 * random.nextDouble();
    }
    List<double[]> distances = new ArrayList<>();
    for (double[] p1 : points) {
      double[] row = new double[n];
      for (int j = 0; j < n; j++) {
        row[j] = Math.hypot(p1[0] - points[j][0], p1[1] - points[j][1]);
      }
      distances.add(row);
    }
    return distances;
  }
}

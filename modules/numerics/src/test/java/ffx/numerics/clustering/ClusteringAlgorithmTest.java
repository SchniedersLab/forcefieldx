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
package ffx.numerics.clustering;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;
import org.junit.Test;

/**
 * Test the hierarchical clustering algorithms and linkage strategies.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class ClusteringAlgorithmTest extends FFXTest {

  private static final double TOLERANCE = 1.0e-10;

  private static final ClusteringAlgorithm FULL = new DefaultClusteringAlgorithm();
  private static final ClusteringAlgorithm CONDENSED = new PDistClusteringAlgorithm();

  private static final LinkageStrategy[] STRATEGIES = {
      new SingleLinkageStrategy(), new CompleteLinkageStrategy(),
      new AverageLinkageStrategy(), new WeightedLinkageStrategy()};

  /** Points in two dimensions without equal distances. */
  private static final double[][] POINTS = {
      {0.9, 2.4}, {8.0, 5.8}, {0.9, 4.3}, {4.8, 1.6}, {7.3, 1.1}, {3.9, 5.2}, {4.3, 5.9}};

  /**
   * Linkage distances for POINTS from scipy.cluster.hierarchy.linkage (SciPy 1.17.1) using the methods
   * "single", "complete", "weighted" and "average", in the order of STRATEGIES.
   */
  private static final double[][] SCIPY = {
      {0.806225774829855, 1.9, 2.5495097567963922, 3.132091952673165, 3.7013511046643495,
          3.710795063055895},
      {0.806225774829855, 1.9, 2.5495097567963922, 4.1436698710201325, 5.660388679233963,
          7.87210264160726},
      {0.806225774829855, 1.9, 2.5495097567963922, 3.922510487842241, 4.886311502909436,
          5.684504838576584},
      {0.806225774829855, 1.9, 2.5495097567963922, 3.922510487842241, 4.843083127015193,
          5.341251714037433}};

  /** The trees must agree with SciPy. */
  @Test
  public void testTreesAgreeWithSciPy() {
    double[][] distances = distances(POINTS);
    String[] names = names(POINTS.length);
    for (int i = 0; i < STRATEGIES.length; i++) {
      String message = STRATEGIES[i].getClass().getSimpleName();
      Cluster full = FULL.performClustering(distances, names, STRATEGIES[i]);
      Cluster condensed = CONDENSED.performClustering(condense(distances), names, STRATEGIES[i]);
      assertArrayEquals(message, SCIPY[i], linkageDistances(full), TOLERANCE);
      assertArrayEquals(message, SCIPY[i], linkageDistances(condensed), TOLERANCE);
      assertEquals(Set.of(names), new HashSet<>(full.getLeafNames()));
      assertEquals(names.length, full.countLeafs());
    }
  }

  /** Clusters farther apart than the threshold must not be merged. */
  @Test
  public void testFlatClusteringThreshold() {
    // A, B and C are within 2.0 of each other, and D is at a distance of 10.
    double[][] distances = {
        {0.0, 1.0, 2.0, 12.0}, {1.0, 0.0, 1.5, 11.0}, {2.0, 1.5, 0.0, 10.0}, {12.0, 11.0, 10.0, 0.0}};
    String[] names = {"A", "B", "C", "D"};
    for (LinkageStrategy strategy : STRATEGIES) {
      List<Cluster> clusters = FULL.performFlatClustering(distances, names, strategy, 3.0);
      assertEquals(Set.of(Set.of("A", "B", "C"), Set.of("D")), partition(clusters));
    }
  }

  /** Flat clusters must equal the clusters from cutting the full tree at the threshold. */
  @Test
  public void testFlatClusteringAgreesWithTree() {
    Random random = new Random(1);
    for (int trial = 0; trial < 50; trial++) {
      int n = 2 + random.nextInt(25);
      double[][] points = new double[n][2];
      for (double[] point : points) {
        point[0] = 10.0 * random.nextDouble();
        point[1] = 10.0 * random.nextDouble();
      }
      double[][] distances = distances(points);
      String[] names = names(n);
      for (LinkageStrategy strategy : STRATEGIES) {
        Cluster root = FULL.performClustering(distances, names, strategy);
        for (double threshold = 0.5; threshold < 8.0; threshold += 0.5) {
          Set<Set<String>> expected = new HashSet<>();
          cut(root, threshold, expected);
          assertEquals(expected,
              partition(FULL.performFlatClustering(distances, names, strategy, threshold)));
          assertEquals(expected,
              partition(CONDENSED.performFlatClustering(condense(distances), names, strategy, threshold)));
        }
      }
    }
  }

  /** An element with an integer weight must be equivalent to that number of copies. */
  @Test
  public void testWeights() {
    double[][] distances = distances(POINTS);
    String[] names = names(POINTS.length);
    double[] weights = {3.0, 1.0, 2.0, 1.0, 4.0, 1.0, 2.0};
    List<double[]> copies = new ArrayList<>();
    for (int i = 0; i < POINTS.length; i++) {
      copies.addAll(Collections.nCopies((int) weights[i], POINTS[i]));
    }
    LinkageStrategy strategy = new WeightedLinkageStrategy();
    double[][] copyDistances = distances(copies.toArray(new double[0][]));
    double[] all = linkageDistances(FULL.performClustering(copyDistances, names(copies.size()), strategy));
    // The copies are merged first with a distance of zero.
    double[] expected = new double[POINTS.length - 1];
    System.arraycopy(all, all.length - expected.length, expected, 0, expected.length);

    Cluster[] roots = {FULL.performWeightedClustering(distances, names, weights, strategy),
        CONDENSED.performWeightedClustering(condense(distances), names, weights, strategy)};
    for (Cluster root : roots) {
      assertArrayEquals(expected, linkageDistances(root), TOLERANCE);
      assertEquals(copies.size(), root.getWeightValue(), TOLERANCE);
      assertEquals(Set.of(names), new HashSet<>(root.getLeafNames()));
    }

    // Weights of zero are allowed.
    Cluster zero = FULL.performWeightedClustering(distances, names, new double[POINTS.length], strategy);
    assertTrue(Double.isFinite(zero.getDistanceValue()));
    weights[2] = -1.0;
    for (double[] invalid : new double[][] {weights, new double[2]}) {
      assertThrows(IllegalArgumentException.class,
          () -> FULL.performWeightedClustering(distances, names, invalid, strategy));
      assertThrows(IllegalArgumentException.class,
          () -> CONDENSED.performWeightedClustering(condense(distances), names, invalid, strategy));
    }
  }

  /** Any set of unique names is allowed, including those that are used for merged clusters. */
  @Test(timeout = 10000)
  public void testNames() {
    double[][] distances = distances(POINTS);
    String[] names = {"clstr#1", "clstr#2", "a", "a~~~b", "b", "b~~~c", "c"};
    for (LinkageStrategy strategy : STRATEGIES) {
      Cluster expected = FULL.performClustering(distances, names(names.length), strategy);
      Cluster root = FULL.performClustering(distances, names, strategy);
      assertArrayEquals(linkageDistances(expected), linkageDistances(root), TOLERANCE);
      assertEquals(names.length, root.countLeafs());
    }
    names[0] = "a";
    assertThrows(IllegalArgumentException.class,
        () -> FULL.performClustering(distances, names, STRATEGIES[0]));
    assertThrows(IllegalArgumentException.class,
        () -> CONDENSED.performClustering(condense(distances), names, STRATEGIES[0]));
  }

  /** Invalid input must be rejected instead of never finishing. */
  @Test(timeout = 10000)
  public void testInvalidInput() {
    assertThrows(IllegalArgumentException.class,
        () -> CONDENSED.performClustering(new double[1][0], new String[0], STRATEGIES[0]));
    assertThrows(IllegalArgumentException.class,
        () -> FULL.performClustering(new double[][] {{0.0, 1.0}, {1.0}}, names(2), STRATEGIES[0]));
    List<Cluster> clusters = new ArrayList<>(List.of(new Cluster("A"), new Cluster("B")));
    HierarchyBuilder builder = new HierarchyBuilder(clusters, new DistanceMap());
    assertThrows(IllegalStateException.class, () -> builder.agglomerate(STRATEGIES[0]));
    // Clusters without a known distance must not be merged first.
    for (LinkageStrategy strategy : STRATEGIES) {
      assertTrue(strategy.calculateDistance(List.of()).isNaN());
    }
  }

  /** Removed pairs must not be visible. */
  @Test
  public void testDistanceMapRemove() {
    DistanceMap map = new DistanceMap();
    ClusterPair ab = new ClusterPair(new Cluster("a"), new Cluster("b"), 1.0);
    ClusterPair bc = new ClusterPair(new Cluster("b"), new Cluster("c"), 2.0);
    map.add(ab);
    map.add(bc);
    assertEquals(1.0, map.minDist(), 0.0);
    assertTrue(map.remove(ab));
    assertFalse(map.remove(ab));
    assertEquals(List.of(bc), map.list());
    assertEquals(2.0, map.minDist(), 0.0);
    assertTrue(map.remove(bc));
    assertNull(map.minDist());
    assertTrue(map.list().isEmpty());
  }

  /** Branch lengths are differences between linkage distances. */
  @Test
  public void testNewick() {
    double[][] distances = {{0.0, 1.0, 4.0}, {1.0, 0.0, 3.0}, {4.0, 3.0, 0.0}};
    Cluster root = FULL.performClustering(distances, new String[] {"A", "B", "C"},
        new SingleLinkageStrategy());
    assertEquals("(C:3.0,(A:1.0,B:1.0):2.0)", root.toNewickString(0));
  }

  /** Collect the clusters obtained by cutting the tree at the threshold. */
  private static void cut(Cluster cluster, double threshold, Set<Set<String>> clusters) {
    if (cluster.isLeaf() || cluster.getDistanceValue() <= threshold) {
      clusters.add(new HashSet<>(cluster.getLeafNames()));
    } else {
      for (Cluster child : cluster.getChildren()) {
        cut(child, threshold, clusters);
      }
    }
  }

  private static Set<Set<String>> partition(List<Cluster> clusters) {
    Set<Set<String>> partition = new HashSet<>();
    for (Cluster cluster : clusters) {
      partition.add(new HashSet<>(cluster.getLeafNames()));
    }
    return partition;
  }

  /** Return the sorted linkage distances of a tree. */
  private static double[] linkageDistances(Cluster root) {
    List<Double> list = new ArrayList<>();
    collectLinkageDistances(root, list);
    return list.stream().mapToDouble(Double::doubleValue).sorted().toArray();
  }

  private static void collectLinkageDistances(Cluster cluster, List<Double> list) {
    if (!cluster.isLeaf()) {
      list.add(cluster.getDistanceValue());
      for (Cluster child : cluster.getChildren()) {
        collectLinkageDistances(child, list);
      }
    }
  }

  private static double[][] distances(double[][] points) {
    int n = points.length;
    double[][] distances = new double[n][n];
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        distances[i][j] = Math.hypot(points[i][0] - points[j][0], points[i][1] - points[j][1]);
      }
    }
    return distances;
  }

  /** Convert a full matrix into the condensed format. */
  private static double[][] condense(double[][] distances) {
    int n = distances.length;
    double[][] condensed = new double[1][n * (n - 1) / 2];
    int index = 0;
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        condensed[0][index++] = distances[i][j];
      }
    }
    return condensed;
  }

  private static String[] names(int n) {
    String[] names = new String[n];
    for (int i = 0; i < n; i++) {
      names[i] = Integer.toString(i);
    }
    return names;
  }
}

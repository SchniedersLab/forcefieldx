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
package ffx.algorithms.commands;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import ffx.algorithms.misc.AlgorithmsTest;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;
import org.junit.Test;

/**
 * Tests the Cluster command to assess clustering based on distances.
 *
 * @author Aaron J. Nessler
 */
public class ClusterTest extends AlgorithmsTest {

  /** Tests the Cluster script. */
  @Test
  public void testBaseCluster() {
    // Set-up the input arguments for the Cluster script.
    String filepath = getResourcePath("dist.txt");
    String[] args = {"-a", "0", "-k", "10", filepath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the Cluster script.
    Cluster cluster = new Cluster(binding).run();
    algorithmsScript = cluster;
    // TODO validate output.
  }

  /** Test hierarchical clustering; the expected values are from SciPy (single linkage). */
  @Test
  public void testHierarchicalCluster() {
    String filepath = getResourcePath("dist.txt");
    double[] thresholds = {0.5, 1.0, 1.1, 1.2, 1.3, 1.4};
    int[] expected = {16, 13, 9, 6, 4, 1};
    for (int i = 0; i < thresholds.length; i++) {
      String[] args = {"-a", "1", "--td", Double.toString(thresholds[i]), filepath};
      binding.setVariable("args", args);

      // Construct and evaluate the Cluster script.
      Cluster cluster = new Cluster(binding).run();
      algorithmsScript = cluster;
      assertEquals("Threshold " + thresholds[i], expected[i], cluster.getClusterList().size());
    }
  }

  /** With one trial, equal random seeds must give equal clusters for K-Means (0) and iterative (2). */
  @Test
  public void testRandomSeed() {
    for (String algorithm : new String[] {"0", "2"}) {
      Set<String> results = new HashSet<>();
      for (int seed = 0; seed < 10; seed++) {
        String result = clusterWithSeed(algorithm, seed);
        assertEquals("Algorithm " + algorithm, result, clusterWithSeed(algorithm, seed));
        results.add(result);
      }
      assertTrue("Algorithm " + algorithm, results.size() > 1);
    }
  }

  private String clusterWithSeed(String algorithm, int seed) {
    String[] args = {"-a", algorithm, "-k", "4", "--tol", "1.5", "-t", "1",
        "--rs", Integer.toString(seed), getResourcePath("dist.txt")};
    binding.setVariable("args", args);
    Cluster cluster = new Cluster(binding).run();
    algorithmsScript = cluster;
    // Each conformation is described by its row of the distance matrix.
    return cluster.getClusterList().stream()
        .map(c -> c.getPoints().stream().map(p -> Arrays.toString(p.getPoint())).toList().toString())
        .toList().toString();
  }

  @Test
  public void testClusterHelp() {
    // Set-up the input arguments for the Cluster script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Construct and evaluate the Cluster script.
    Cluster cluster = new Cluster(binding).run();
    algorithmsScript = cluster;
  }
}

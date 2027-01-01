//******************************************************************************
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
//******************************************************************************
package ffx.numerics.estimator;

import ffx.utilities.FFXTest;
import org.junit.Test;

import java.util.stream.IntStream;

import static java.lang.Math.cos;
import static java.lang.Math.sin;
import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

/**
 * Test the choice of independent samples.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class TimeSeriesTest extends FFXTest {

  /**
   * Compare with the timeseries module of pymbar 4.
   */
  @Test
  public void testCompareToPyMBAR() {
    double[] slow = IntStream.range(0, 200)
        .mapToDouble(i -> sin(0.3 * i) + 0.5 * sin(1.7 * i + 1) * cos(0.05 * i * i)).toArray();
    double g = TimeSeries.statisticalInefficiency(slow);
    assertEquals(6.125861237536804, g, 1.0e-10);
    int[] indices = TimeSeries.independentSamples(slow.length, g);
    assertEquals(33, indices.length);
    assertArrayEquals(new int[] {0, 6, 12, 18, 25, 31, 37, 43}, IntStream.of(indices).limit(8).toArray());
    assertEquals(196, indices[32]);

    // All samples are independent if they do not have a positive correlation.
    double[] fast = IntStream.range(0, 200).mapToDouble(i -> sin(2.9 * i * i)).toArray();
    assertEquals(1.0, TimeSeries.statisticalInefficiency(fast), 0.0);
    assertArrayEquals(IntStream.range(0, 200).toArray(), TimeSeries.independentSamples(200, 1.0));
  }

  /**
   * Series without information about the correlation.
   */
  @Test
  public void testSpecialCases() {
    assertEquals(1.0, TimeSeries.statisticalInefficiency(new double[] {2.0, 2.0, 2.0, 2.0}), 0.0);
    assertEquals(1.0, TimeSeries.statisticalInefficiency(new double[0]), 0.0);
    assertEquals(0, TimeSeries.independentSamples(0, 1.0).length);
    assertArrayEquals(new int[] {0}, TimeSeries.independentSamples(5, 20.0));
  }
}

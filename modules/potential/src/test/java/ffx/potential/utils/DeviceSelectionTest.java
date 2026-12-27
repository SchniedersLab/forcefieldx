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

import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Test;

import java.net.InetAddress;
import java.net.InetSocketAddress;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

/**
 * Tests for {@link DeviceSelection}: the processes of a Parallel Java job are spread over the GPUs of
 * their own host, and the OpenMM device properties are honored.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class DeviceSelectionTest {

  @Test
  public void testProcessOutsideAParallelJobUsesTheFirstDevice() {
    assertEquals(0, DeviceSelection.hostRank());
    assertEquals("", DeviceSelection.describeProcess());
    assertEquals(0, DeviceSelection.deviceForProcess(new int[]{0, 1, 2, 3}));
    assertEquals(3, DeviceSelection.deviceForProcess(new int[]{3, 1}));
  }

  @Test
  public void testProcessesOnOneHost() throws Exception {
    InetSocketAddress[] addresses = new InetSocketAddress[4];
    for (int rank = 0; rank < 4; rank++) {
      addresses[rank] = address(1, rank);
    }
    assertArrayEquals(new int[]{0, 1, 2, 3}, select(addresses, 0, 1, 2, 3));
    assertArrayEquals(new int[]{0, 1, 0, 1}, select(addresses, 0, 1));
    assertArrayEquals(new int[]{0, 0, 0, 0}, select(addresses, 0));
    assertArrayEquals(new int[]{0, 1, 2, 3}, select(addresses, 0, 1, 2, 3, 4, 5, 6, 7));
    // A list of devices need not start at 0.
    assertArrayEquals(new int[]{2, 3, 2, 3}, select(addresses, 2, 3));
  }

  @Test
  public void testProcessesOnTwoHosts() throws Exception {
    // The Scheduler alternates over hosts, so the rank alone would leave devices 1 and 3 idle.
    InetSocketAddress[] addresses = new InetSocketAddress[8];
    for (int rank = 0; rank < 8; rank++) {
      addresses[rank] = address(1 + rank % 2, rank);
    }
    assertArrayEquals(new int[]{0, 0, 1, 1, 2, 2, 3, 3}, select(addresses, 0, 1, 2, 3));
  }

  @Test
  public void testAvailableDevices() {
    // Without a property, the visible devices are used, and at least device 0.
    assertArrayEquals(new int[]{0, 1, 2, 3}, available(4));
    assertArrayEquals(new int[]{0}, available(0));

    // The properties take precedence over the visible devices.
    assertArrayEquals(new int[]{0, 1}, available(4, "numCudaDevices", "2"));
    assertArrayEquals(new int[]{1, 3}, available(4, "CUDA_DEVICES", " 1  3 "));
    assertArrayEquals(new int[]{2}, available(4, "availableDevices", "2"));
    assertArrayEquals(new int[]{2}, available(4, "availableDevices", "2", "CUDA_DEVICES", "1 3",
        "numCudaDevices", "4"));
  }

  @Test
  public void testMissingCudaDriver() {
    assertEquals(0, DeviceSelection.cudaDeviceCount("ffx-no-such-cuda-driver"));
  }

  private static int[] available(int visible, String... properties) {
    CompositeConfiguration configuration = new CompositeConfiguration();
    for (int i = 0; i < properties.length; i += 2) {
      configuration.addProperty(properties[i], properties[i + 1]);
    }
    return DeviceSelection.availableDevices(configuration, () -> visible);
  }

  private static InetSocketAddress address(int host, int port) throws Exception {
    return new InetSocketAddress(InetAddress.getByAddress("node" + host, new byte[]{10, 0, 0, (byte) host}),
        5000 + port);
  }

  private static int[] select(InetSocketAddress[] addresses, int... devices) {
    int[] selected = new int[addresses.length];
    for (int rank = 0; rank < addresses.length; rank++) {
      selected[rank] = DeviceSelection.deviceForProcess(DeviceSelection.hostRank(rank, addresses), devices);
    }
    return selected;
  }
}

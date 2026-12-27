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

import com.sun.jna.Function;
import com.sun.jna.NativeLibrary;
import com.sun.jna.Platform;
import com.sun.jna.ptr.IntByReference;
import edu.rit.pj.cluster.JobBackend;
import org.apache.commons.configuration2.CompositeConfiguration;

import java.net.InetSocketAddress;
import java.util.Arrays;
import java.util.function.IntSupplier;
import java.util.logging.Logger;
import java.util.stream.IntStream;

import static java.lang.String.format;

/**
 * Selects the GPU used by each process of a Parallel Java job, for OpenMM and for the machine learning
 * potentials.
 * <p>
 * A process uses the device given by its index among the processes of the job on the same host, modulo
 * the number of devices. Four processes on a node with four GPUs each get their own GPU; eight
 * processes share them in pairs. A process that is not part of a parallel job uses the first device.
 * <p>
 * The rank alone is not enough, because the Scheduler alternates over hosts: with two nodes of four
 * GPUs, ranks 0, 2, 4 and 6 are on the first node.
 * <p>
 * No messages are exchanged. Processes may create energies at different times, and a different number
 * of times (for example under ForEachFile), where a collective operation would block.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class DeviceSelection {

  private static final Logger logger = Logger.getLogger(DeviceSelection.class.getName());

  private DeviceSelection() {
  }

  /**
   * Select a device for this process.
   *
   * @param devices The device indices to choose from (at least one).
   * @return The device index for this process.
   */
  public static int deviceForProcess(int[] devices) {
    return deviceForProcess(hostRank(), devices);
  }

  /**
   * Select a device for the process with the given index on its host.
   *
   * @param hostRank Index of the process among those of the same job on its host.
   * @param devices  The device indices to choose from (at least one).
   * @return The device index for the process.
   */
  static int deviceForProcess(int hostRank, int[] devices) {
    return devices[hostRank % devices.length];
  }

  /**
   * Select the default OpenMM CUDA device for this process. The {@code DeviceIndex} property, which
   * overrides it, is not considered here.
   * <p>
   * The devices to choose from are, in priority order, those listed by the {@code availableDevices}
   * or {@code CUDA_DEVICES} property (separated by spaces), the first {@code numCudaDevices} devices,
   * or all devices that are visible to the CUDA driver.
   *
   * @param properties Properties in use.
   * @return The device index for this process.
   */
  public static int cudaDevice(CompositeConfiguration properties) {
    return openMMDevice(properties, DeviceSelection::cudaDeviceCount);
  }

  /**
   * Select the default OpenMM OpenCL device for this process, as for {@link #cudaDevice}, except that
   * OpenCL devices are not counted: without a property the first device is used.
   *
   * @param properties Properties in use.
   * @return The device index for this process.
   */
  public static int openCLDevice(CompositeConfiguration properties) {
    return openMMDevice(properties, () -> 1);
  }

  private static int openMMDevice(CompositeConfiguration properties, IntSupplier visible) {
    int[] devices = availableDevices(properties, visible);
    logger.info(format(" Available devices: %d.", devices.length));
    return deviceForProcess(devices);
  }

  /**
   * The devices that OpenMM may use.
   *
   * @param properties Properties in use.
   * @param visible    Supplies the number of visible devices, if no property is set.
   * @return At least one device index.
   */
  static int[] availableDevices(CompositeConfiguration properties, IntSupplier visible) {
    String list = properties.getString("availableDevices", properties.getString("CUDA_DEVICES"));
    if (list != null) {
      return Arrays.stream(list.trim().split("\\s+")).mapToInt(Integer::parseInt).toArray();
    }
    int count = properties.containsKey("numCudaDevices")
        ? properties.getInt("numCudaDevices") : visible.getAsInt();
    return IntStream.range(0, Math.max(count, 1)).toArray();
  }

  /**
   * The number of devices visible to the CUDA driver, which honors {@code CUDA_VISIBLE_DEVICES}.
   *
   * @return The number of devices, or 0 without a CUDA driver.
   */
  static int cudaDeviceCount() {
    return cudaDeviceCount(Platform.isWindows() ? "nvcuda" : "libcuda.so.1");
  }

  /**
   * Ask the CUDA driver library for the number of devices. This does not create a CUDA context.
   *
   * @param library Name or path of the CUDA driver library.
   * @return The number of devices, or 0 if the library is missing or reports an error.
   */
  static int cudaDeviceCount(String library) {
    try {
      NativeLibrary cuda = NativeLibrary.getInstance(library);
      Function initialize = cuda.getFunction("cuInit");
      Function getCount = cuda.getFunction("cuDeviceGetCount");
      IntByReference count = new IntByReference();
      int status = initialize.invokeInt(new Object[]{0});
      if (status == 0) {
        status = getCount.invokeInt(new Object[]{count});
      }
      if (status == 0) {
        return count.getValue();
      }
      logger.fine(format(" The CUDA driver returned status %d when asked for the device count.", status));
    } catch (LinkageError e) {
      logger.fine(format(" The CUDA driver library is not available: %s", e.getMessage()));
    }
    return 0;
  }

  /**
   * The index of this process among the processes of the same Parallel Java job on this host. Parallel
   * Java gives every process the address of every other process at start-up.
   *
   * @return The index, or 0 if this process is not part of a parallel job.
   */
  public static int hostRank() {
    JobBackend backend = JobBackend.getJobBackend();
    return backend == null ? 0 : hostRank(backend.getRank(), backend.getWorldAddress());
  }

  /**
   * Count the lower ranked processes that share a host with the given process.
   *
   * @param rank      Rank of the process.
   * @param addresses Address of each process, indexed by rank.
   * @return The index of the process among those on its host.
   */
  static int hostRank(int rank, InetSocketAddress[] addresses) {
    int index = 0;
    for (int i = 0; i < rank; i++) {
      if (addresses[i].getAddress().equals(addresses[rank].getAddress())) {
        index++;
      }
    }
    return index;
  }

  /**
   * Describe the place of this process in a Parallel Java job, for log messages.
   *
   * @return For example {@code , rank 2 of 4 on localhost}, or an empty string if this process is not
   * part of a job with several processes.
   */
  public static String describeProcess() {
    JobBackend backend = JobBackend.getJobBackend();
    if (backend == null || backend.getK() < 2) {
      return "";
    }
    return ", rank " + backend.getRank() + " of " + backend.getK() + " on " + backend.getBackendHost();
  }
}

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
package ffx.potential.mlp;

import ai.djl.Device;
import ai.djl.engine.Engine;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.DeviceSelection;
import org.apache.commons.configuration2.CompositeConfiguration;

import javax.annotation.Nullable;
import java.util.Set;
import java.util.logging.Logger;
import java.util.stream.IntStream;

/**
 * Resolution, validation and verification of the execution device (CPU, CUDA, MPS) shared by all
 * Deep Java Library (DJL) machine learning potentials. CUDA is accepted as a user-facing alias for
 * DJL's {@code gpu} device type.
 * <p>
 * The device is selected, in priority order, from:
 * <ol>
 *   <li>the {@code mlp.device} system property (e.g. {@code -Dmlp.device=cuda:0});</li>
 *   <li>the {@code MLP_DEVICE} force field property;</li>
 *   <li>the default, {@code cpu}.</li>
 * </ol>
 * The same chain applies to every model (MACE, UMA, AIMNet2); a device passed explicitly to a
 * constructor or command-line option overrides it. The value {@code auto} selects CUDA when at
 * least one CUDA device is visible to DJL, and CPU otherwise.
 * <p>
 * When CUDA is requested without an index ({@code cuda}, {@code gpu} or {@code auto}), each process
 * of a Parallel Java job uses the visible device chosen by {@link DeviceSelection}. An explicit index
 * such as {@code cuda:1} is always used as given, by every process.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class MLPDevice {

  private static final Logger logger = Logger.getLogger(MLPDevice.class.getName());

  /** System property that selects the MLP device. */
  public static final String SYSTEM_PROPERTY = "mlp.device";
  /** Force field property that selects the MLP device. */
  public static final String FORCE_FIELD_PROPERTY = "MLP_DEVICE";
  /** Device types supported by models without MPS support. */
  public static final Set<String> CPU_AND_CUDA = Set.of("cpu", "gpu");
  /** Device types supported by models that also run on Apple Silicon GPUs. */
  public static final Set<String> CPU_CUDA_AND_MPS = Set.of("cpu", "gpu", "mps");

  private MLPDevice() {
  }

  /**
   * A resolved device together with a description of where the choice came from.
   *
   * @param device The resolved device.
   * @param source Human-readable origin, e.g. {@code -Dmlp.device} or {@code default}.
   */
  public record Resolution(Device device, String source) {}

  /**
   * Parse a device specification string into a DJL {@link Device}.
   * <p>
   * Supported formats include:
   * <ul>
   *   <li>{@code "cpu"} &rarr; {@link Device#cpu()}</li>
   *   <li>{@code "auto"} &rarr; CUDA if a CUDA device is visible, otherwise CPU</li>
   *   <li>{@code "mps"}, {@code "metal"} &rarr; {@code Device.of("mps", -1)} (Apple Silicon GPU)</li>
   *   <li>{@code "mps:0"}, {@code "mps:1"} &rarr; {@code Device.of("mps", id)}</li>
   *   <li>{@code "cuda"}, {@code "gpu"} &rarr; {@code Device.of("gpu", -1)}; {@link #validate}
   *   replaces the -1 with the CUDA device assigned to this process</li>
   *   <li>{@code "cuda:0"}, {@code "gpu:0"} &rarr; {@code Device.of("gpu", id)}</li>
   * </ul>
   *
   * @param deviceStr Device specification string.
   * @return The parsed {@link Device}, or {@link Device#cpu()} if {@code deviceStr} is null or blank.
   */
  public static Device parseDevice(@Nullable String deviceStr) {
    if (deviceStr == null || deviceStr.isBlank()) {
      return Device.cpu();
    }
    String trimmed = deviceStr.trim().toLowerCase();
    if ("cpu".equals(trimmed)) {
      return Device.cpu();
    }
    if ("auto".equals(trimmed)) {
      return cudaDeviceCount() > 0 ? Device.of("gpu", -1) : Device.cpu();
    }

    // Handle device:id syntax (e.g., cuda:0, gpu:1, mps:0)
    int colonIdx = trimmed.indexOf(':');
    if (colonIdx >= 0) {
      String type = trimmed.substring(0, colonIdx).trim();
      String idStr = trimmed.substring(colonIdx + 1).trim();
      int deviceId;
      try {
        deviceId = Integer.parseInt(idStr);
      } catch (NumberFormatException e) {
        throw new IllegalArgumentException("Invalid device ID in device specification: " + deviceStr, e);
      }
      if ("gpu".equals(type) || "cuda".equals(type)) {
        return Device.of("gpu", deviceId);
      } else if ("mps".equals(type) || "metal".equals(type)) {
        return Device.of("mps", deviceId);
      } else {
        return Device.of(type, deviceId);
      }
    }

    if ("mps".equals(trimmed) || "metal".equals(trimmed)) {
      return Device.of("mps", -1);
    } else if ("cuda".equals(trimmed) || "gpu".equals(trimmed)) {
      return Device.of("gpu", -1);
    }

    try {
      return Device.fromName(trimmed);
    } catch (Exception e) {
      throw new IllegalArgumentException("Unsupported or invalid MLP device specification: " + deviceStr, e);
    }
  }

  /**
   * Resolve the device from the {@code mlp.device} system property, else the default (CPU).
   *
   * @return Resolved {@link Device}.
   */
  public static Device resolveDevice() {
    return resolve((CompositeConfiguration) null).device();
  }

  /**
   * Resolve the device from the {@code mlp.device} system property, then the {@code MLP_DEVICE}
   * force field property, else the default (CPU).
   *
   * @param forceField ForceField containing property configurations, or {@code null}.
   * @return Resolved {@link Device}.
   */
  public static Device resolveDevice(@Nullable ForceField forceField) {
    return resolve(forceField == null ? null : forceField.getProperties()).device();
  }

  /**
   * Resolve the device and report where the choice came from.
   *
   * @param properties Properties configuration, or {@code null}.
   * @return The resolved device and its source.
   */
  public static Resolution resolve(@Nullable CompositeConfiguration properties) {
    String value = System.getProperty(SYSTEM_PROPERTY);
    String source = "-D" + SYSTEM_PROPERTY;
    if (isBlank(value) && properties != null) {
      value = properties.getString(FORCE_FIELD_PROPERTY, null);
      source = "force field " + FORCE_FIELD_PROPERTY;
    }
    if (isBlank(value)) {
      value = "cpu";
      source = "default";
    }
    Device device = parseDevice(value);
    if ("auto".equals(value.trim().toLowerCase())) {
      source += " (auto)";
    }
    return new Resolution(device, source);
  }

  /**
   * Canonical lower-case device type, mapping {@code cuda} to DJL's {@code gpu}.
   *
   * @param device A device.
   * @return {@code cpu}, {@code gpu}, {@code mps}, ...
   */
  public static String canonicalType(Device device) {
    String type = device.getDeviceType().toLowerCase();
    return "cuda".equals(type) ? "gpu" : type;
  }

  /**
   * Human-readable device name for log messages: {@code CPU}, {@code CUDA:N} or {@code MPS}.
   *
   * @param device A device.
   * @return For example {@code CPU} or {@code CUDA:0}.
   */
  public static String describe(Device device) {
    String type = canonicalType(device);
    return switch (type) {
      case "cpu" -> "CPU";
      case "gpu" -> "CUDA:" + Math.max(device.getDeviceId(), 0);
      default -> type.toUpperCase() + (device.getDeviceId() > 0 ? ":" + device.getDeviceId() : "");
    };
  }

  /**
   * Check a requested device against what a model supports and what is visible, and normalize it.
   * A CUDA device without an index is given the index assigned to this process (see the class
   * description).
   *
   * @param requested Requested device, or {@code null} to use {@link #resolveDevice()}.
   * @param supported Device types the model supports (see {@link #CPU_AND_CUDA}).
   * @param model     Model name, for error messages.
   * @return The normalized device ({@code cuda} mapped to {@code gpu}, always with an index).
   * @throws IllegalArgumentException if the type is unsupported, the index is invalid, or CUDA is
   *                                  requested but unavailable.
   */
  public static Device validate(@Nullable Device requested, Set<String> supported, String model) {
    Device device = requested == null ? resolveDevice() : requested;
    String type = canonicalType(device);
    if (!supported.contains(type)) {
      throw new IllegalArgumentException(
          model + " supports " + String.join(", ", supported.stream().sorted().toList())
              + " execution; unsupported device: " + device);
    }
    int id = device.getDeviceId();
    if (id < -1) {
      throw new IllegalArgumentException("Invalid " + model + " device index: " + device);
    }
    if ("cpu".equals(type)) {
      return Device.cpu();
    }
    if ("gpu".equals(type)) {
      int count = cudaDeviceCount();
      if (count == 0) {
        throw new IllegalArgumentException(model + " was asked to use " + device
            + " but DJL sees no CUDA devices. Check the NVIDIA driver and that the libtorch build"
            + " is CUDA-enabled, or use -D" + SYSTEM_PROPERTY + "=cpu.");
      }
      if (id >= count) {
        throw new IllegalArgumentException(model + " was asked to use " + device + " but only "
            + count + " CUDA device(s) are visible to DJL.");
      }
      if (id < 0) {
        id = DeviceSelection.deviceForProcess(IntStream.range(0, count).toArray());
      }
      return Device.of("gpu", id);
    }
    return Device.of(type, id);
  }

  /**
   * Whether the device DJL actually used satisfies the requested one.
   *
   * @param requested Requested device (an index of -1 matches any index).
   * @param actual    Device the model was placed on.
   * @return True if they agree.
   */
  public static boolean matches(Device requested, Device actual) {
    if (!canonicalType(requested).equals(canonicalType(actual))) {
      return false;
    }
    return requested.getDeviceId() < 0 || requested.getDeviceId() == actual.getDeviceId();
  }

  /**
   * Throw if DJL placed the model on a different device than requested.
   *
   * @param model     Model name, for the message.
   * @param requested Requested device.
   * @param actual    Actual device.
   */
  public static void verifyPlacement(String model, Device requested, Device actual) {
    if (!matches(requested, actual)) {
      throw new IllegalStateException("DJL placed " + model + " on " + actual
          + " instead of requested device " + requested + '.');
    }
  }

  private static int cudaDeviceCount() {
    try {
      return Engine.getEngine("PyTorch").getGpuCount();
    } catch (Exception | LinkageError e) {
      logger.fine(" Unable to query the CUDA device count: " + e);
      return 0;
    }
  }

  private static boolean isBlank(@Nullable String value) {
    return value == null || value.isBlank();
  }
}

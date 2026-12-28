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
import ai.djl.ndarray.NDList;
import ai.djl.ndarray.NDManager;
import ai.djl.ndarray.types.DataType;
import ai.djl.pytorch.engine.PtNDManager;
import ai.djl.pytorch.engine.PtSymbolBlock;
import ai.djl.pytorch.jni.IValueUtils;
import ai.djl.pytorch.jni.JniUtils;
import ai.djl.repository.zoo.Criteria;
import ai.djl.repository.zoo.ZooModel;
import ai.djl.translate.NoopTranslator;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.LambdaInterface;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.DeviceSelection;

import javax.annotation.Nullable;
import java.io.Closeable;
import java.io.File;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Enumeration;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.Objects;
import java.util.Set;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

/**
 * Abstract base class for Deep Java Library (DJL) machine learning potential (MLP) evaluators.
 * <p>
 * Encapsulates coordinate and gradient buffering, lifecycle management, atom-backed Cartesian force
 * accumulation, and linear alchemical lambda scaling.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public abstract class MLPForce implements Closeable, AutoCloseable, LambdaInterface {

  private static final Logger logger = Logger.getLogger(MLPForce.class.getName());

  /** System property that turns on the TorchScript graph optimizer; it is off by default. */
  public static final String GRAPH_OPTIMIZER_PROPERTY = "mlp.graph.optimizer";

  /**
   * The machine-learning potential selected for a Force Field X energy.
   */
  public enum Model {
    NONE,
    MACE,
    UMA,
    AIMNET2
  }

  /**
   * Resolved policy for replacing classical interactions with an MLP.
   *
   * @param mode Interaction mode.
   * @param replacesAllClassicalInteractions True if the selected MLP replaces all classical
   *                                         non-bonded interactions.
   */
  public record InteractionPolicy(MLPInteractionMode mode,
                                  boolean replacesAllClassicalInteractions) {

    public InteractionPolicy {
      Objects.requireNonNull(mode);
    }

    /**
     * Returns whether the MLP evaluates an isolated asymmetric unit.
     *
     * @return True for {@link MLPInteractionMode#ASU}.
     */
    public boolean isAsu() {
      return mode.isAsu();
    }

    /**
     * Returns the boundary conditions for the MLP, independent of the classical crystal.
     *
     * @param crystal Parent crystal used by periodic MLP evaluation.
     * @return Null for isolated-ASU evaluation, otherwise the parent crystal.
     */
    public Crystal getMlpCrystal(@Nullable Crystal crystal) {
      return isAsu() ? null : crystal;
    }
  }

  /**
   * Load a TorchScript model through DJL; shared by all MLP force implementations.
   * <p>
   * The device is validated against {@code supportedDevices} and CUDA availability, and DJL's actual
   * placement is verified after loading.
   * <p>
   * {@code trainParam=true} is required, although nothing is trained: with {@code false} DJL 0.41.0
   * loads the weights as LibTorch inference tensors, which cannot take part in the backward pass that
   * gives the forces. The weights are then frozen, because the backward pass would otherwise also
   * compute a gradient for every weight. Those gradients are never used, but for UMA (291 million
   * weights) they took most of the time of a small system on a CPU, and as much memory as the model.
   * <p>
   * {@code trainParam} does not control training mode: DJL leaves the loaded module with
   * {@code training=False} for both settings (unlike {@code torch.jit.load} in Python), so
   * dropout/batch-norm style layers behave as in evaluation. {@link JniUtils#enableInferenceMode} is
   * called anyway to make that explicit and robust to a future DJL default. See
   * {@code MLPTrainParamTest}.
   *
   * @param modelName        Model name for messages (e.g. {@code AIMNet2}).
   * @param path             TorchScript file.
   * @param requestedDevice  Requested device, or {@code null} to resolve from properties.
   * @param supportedDevices Device types the model supports.
   * @return The loaded model; the caller owns and must close it.
   * @throws IllegalArgumentException if the file or device is unusable.
   * @throws IllegalStateException    if DJL fails to load the model or places it elsewhere.
   */
  static ZooModel<NDList, NDList> loadTorchScript(String modelName, @Nullable Path path,
      @Nullable Device requestedDevice, Set<String> supportedDevices) {
    if (path == null || !Files.isRegularFile(path) || !Files.isReadable(path)) {
      throw new IllegalArgumentException(modelName + " TorchScript model was not found or is unreadable: " + path);
    }
    Device device = MLPDevice.validate(requestedDevice, supportedDevices, modelName);
    ZooModel<NDList, NDList> loadedModel = null;
    try {
      loadedModel = Criteria.builder().setTypes(NDList.class, NDList.class)
          .optModelPath(path).optEngine("PyTorch").optDevice(device)
          .optOption("trainParam", "true").optTranslator(new NoopTranslator())
          .build().loadModel();
      MLPDevice.verifyPlacement(modelName, device, loadedModel.getNDManager().getDevice());
      PtSymbolBlock block = (PtSymbolBlock) loadedModel.getBlock();
      JniUtils.enableInferenceMode(block);
      try (PtNDManager scope = (PtNDManager) loadedModel.getNDManager().newSubManager()) {
        JniUtils.moduleGetParams(block, scope).forEach(weight -> weight.setRequiresGradient(false));
      }
      return loadedModel;
    } catch (Exception exception) {
      if (loadedModel != null) {
        try {
          loadedModel.close();
        } catch (Exception closeException) {
          exception.addSuppressed(closeException);
        }
      }
      String message = "Unable to load the " + modelName + " TorchScript model on requested device "
          + device + ": " + path;
      logger.log(Level.SEVERE, message, exception);
      throw new IllegalStateException(message, exception);
    }
  }

  /**
   * Evaluate a TorchScript model and record the operations for a backward pass; shared by all MLP
   * force implementations.
   * <p>
   * The TorchScript graph optimizer is off unless {@code -Dmlp.graph.optimizer=true} is given. It
   * specializes the graph during the first few evaluations of each loaded model, and its fuser
   * compiles kernels at run time. This costs seconds and did not make later evaluations faster (UMA
   * on CUDA, and all three models on a CPU without the fuser).
   *
   * @param block  The TorchScript model.
   * @param inputs Positional input tensors.
   * @return The output tensors.
   */
  static NDList forward(PtSymbolBlock block, NDList inputs) {
    // LibTorch keeps this setting per thread, so set it on the thread that evaluates the model.
    JniUtils.setGraphExecutorOptimize(Boolean.getBoolean(GRAPH_OPTIMIZER_PROPERTY));
    return IValueUtils.forward(block, inputs, true);
  }

  protected final int nAtoms;
  protected final int coordinateCount;
  protected final Atom[] atoms;
  protected final double[] atomCoordinates;
  protected final double[] atomGradient;
  protected final ZooModel<NDList, NDList> model;
  protected final PtSymbolBlock block;
  protected final NDManager manager;
  protected final Device device;
  protected final DataType dtype;
  protected final JsonNode metadataNode;
  protected final String metadata;
  protected final double[] cachedGradient;
  protected final double[] evaluationGradient;

  protected double cachedEnergy;
  protected double lambda = 1.0;
  protected boolean hasEvaluation;
  protected boolean closed;

  private Path torchScriptPath;
  private String cutoffDescription;
  private String deviceSource = "explicit";

  /**
   * Select the configured machine-learning potential, validating mutual exclusivity.
   *
   * @param forceField Force field configuration.
   * @return The selected model, or {@link Model#NONE} if no model is enabled.
   */
  public static Model selectModel(ForceField forceField) {
    boolean mace = forceField.getBoolean("MACETERM", false);
    boolean uma = forceField.getBoolean("UMATERM", false);
    boolean aimnet2 = forceField.getBoolean("AIMNET2TERM", false);
    int modelCount = (mace ? 1 : 0) + (uma ? 1 : 0) + (aimnet2 ? 1 : 0);
    if (modelCount > 1) {
      throw new IllegalArgumentException(
          "Cannot enable multiple machine learning potentials simultaneously (MACETERM=" + mace
              + ", UMATERM=" + uma + ", AIMNET2TERM=" + aimnet2 + ").");
    }
    if (mace) {
      return Model.MACE;
    }
    if (uma) {
      return Model.UMA;
    }
    if (aimnet2) {
      return Model.AIMNET2;
    }
    return Model.NONE;
  }

  /**
   * Constructs the selected machine-learning potential using its Force Field configuration.
   *
   * @param model Selected model, or {@link Model#NONE} if no MLP is enabled.
   * @param atoms Atoms in evaluation order.
   * @param crystal Effective boundary conditions for the MLP.
   * @param forceField Force-field configuration.
   * @return The configured MLP force, or {@code null} when no model is selected.
   */
  @Nullable
  public static MLPForce create(Model model, Atom[] atoms, @Nullable Crystal crystal,
                                ForceField forceField) {
    Objects.requireNonNull(model);
    if (model == Model.NONE) {
      return null;
    }
    Objects.requireNonNull(atoms);
    Objects.requireNonNull(forceField);

    return switch (model) {
      case NONE -> null;
      case MACE -> {
        Path torchScriptPath = MACEForce.getTorchScriptPath(forceField);
        // Without MACE_CUTOFF the exported model's own cutoff is used.
        Double cutoff = forceField.hasProperty("MACE_CUTOFF") ? forceField.getDouble("MACE_CUTOFF", 0.0) : null;
        MLPDevice.Resolution resolution = MLPDevice.resolve(forceField.getProperties());
        MACEForce force = new MACEForce(atoms, crystal, torchScriptPath, cutoff, resolution.device());
        force.setDeviceSource(resolution.source());
        yield force;
      }
      case UMA -> {
        Path torchScriptPath = UMAForce.getTorchScriptPath(forceField);
        // Without UMA_CUTOFF the exported model's own cutoff is used.
        Double cutoff = forceField.hasProperty("UMA_CUTOFF") ? forceField.getDouble("UMA_CUTOFF", 0.0) : null;
        MLPDevice.Resolution resolution = MLPDevice.resolve(forceField.getProperties());
        // Task, charge and spin are fixed in the exported artifact (see its metadata).
        Path moleculePath = HybridMLPForce.getMoleculeTorchScriptPath(forceField);
        double crystalReference = forceField.getDouble("UMA_CRYSTAL_REFERENCE_ENERGY", 0.0);
        MLPForce force;
        if (moleculePath == null) {
          UMAForce umaForce = new UMAForce(atoms, crystal, torchScriptPath, cutoff, resolution.device());
          umaForce.setReferenceEnergy(crystalReference);
          force = umaForce;
        } else {
          double moleculeReference = forceField.getDouble("UMA_MOLECULE_REFERENCE_ENERGY", 0.0);
          force = new HybridMLPForce(atoms, crystal, torchScriptPath, moleculePath, cutoff,
              resolution.device(), crystalReference, moleculeReference);
        }
        force.setDeviceSource(resolution.source());
        yield force;
      }
      case AIMNET2 -> {
        Path torchScriptPath = AIMNet2Force.getTorchScriptPath(forceField);
        MLPDevice.Resolution resolution = MLPDevice.resolve(forceField.getProperties());
        double charge = forceField.getDouble("AIMNET2_CHARGE", 0.0);
        AIMNet2Force force = new AIMNet2Force(atoms, crystal, torchScriptPath, resolution.device(), charge);
        force.setDeviceSource(resolution.source());
        yield force;
      }
    };
  }

  /**
   * Resolve the interaction policy for an enabled or disabled MLP.
   *
   * @param forceField Force-field configuration.
   * @param model Selected MLP model, or {@link Model#NONE}.
   * @param crystal Original unit-cell boundary conditions.
   * @param anyLambdaTerm True if any alchemical lambda term is enabled.
   * @return The resolved interaction policy.
   */
  public static InteractionPolicy resolveInteractionPolicy(ForceField forceField, Model model,
                                                            @Nullable Crystal crystal,
                                                            boolean anyLambdaTerm) {
    Objects.requireNonNull(forceField);
    Objects.requireNonNull(model);
    boolean mlpEnabled = model != Model.NONE;
    boolean explicitInteractionMode = forceField.getString("MLP_INTERACTIONS", null) != null;
    MLPInteractionMode mode = MLPInteractionMode.fromForceField(forceField, crystal);
    Crystal unitCell = crystal == null ? null : crystal.getUnitCell();

    boolean defaultAsu = mlpEnabled && !explicitInteractionMode && unitCell != null
        && !unitCell.aperiodic() && unitCell.spaceGroup.number != 1 && mode.isAsu();
    if (defaultAsu) {
      logger.info(" Defaulting mlp-interactions to ASU for a non-P1 crystal.");
    }
    if (mlpEnabled && mode.isAsu() && anyLambdaTerm) {
      throw new IllegalArgumentException(
          "Alchemical lambda terms are not supported with mlp-interactions ASU.");
    }

    boolean replaceAllClassicalInteractions = mlpEnabled
        && (mode == MLPInteractionMode.ALL || (unitCell != null && unitCell.aperiodic()));
    return new InteractionPolicy(mode, replaceAllClassicalInteractions);
  }

  /**
   * Base constructor for atom-backed machine learning potential evaluators.
   *
   * @param atoms Atoms in evaluation order.
   * @param model Loaded DJL ZooModel, or {@code null} if initialized differently.
   */
  protected MLPForce(Atom[] atoms, @Nullable ZooModel<NDList, NDList> model) {
    this(atoms, model, model != null ? model.getNDManager().getDevice() : Device.cpu(), null);
  }

  /**
   * Base constructor for atom-backed machine learning potential evaluators.
   *
   * @param atoms  Atoms in evaluation order.
   * @param model  Loaded DJL ZooModel, or {@code null} if initialized differently.
   * @param device Execution device.
   */
  protected MLPForce(Atom[] atoms, @Nullable ZooModel<NDList, NDList> model, @Nullable Device device) {
    this(atoms, model, device, null);
  }

  /**
   * Base constructor for atom-backed machine learning potential evaluators with specified precision.
   *
   * @param atoms  Atoms in evaluation order.
   * @param model  Loaded DJL ZooModel, or {@code null} if initialized differently.
   * @param device Execution device.
   * @param dtype  Model floating-point precision ({@link DataType#FLOAT32} or {@link DataType#FLOAT64});
   *               if null, defaults to {@link DataType#FLOAT32}.
   */
  protected MLPForce(Atom[] atoms, @Nullable ZooModel<NDList, NDList> model, @Nullable Device device,
                     @Nullable DataType dtype) {
    this(atoms, model, device, dtype, (JsonNode) null);
  }

  /**
   * Base constructor for atom-backed machine learning potential evaluators with specified precision and metadata node.
   *
   * @param atoms        Atoms in evaluation order.
   * @param model        Loaded DJL ZooModel, or {@code null} if initialized differently.
   * @param device       Execution device.
   * @param dtype        Model floating-point precision ({@link DataType#FLOAT32} or {@link DataType#FLOAT64});
   *                     if null, defaults to {@link DataType#FLOAT32}.
   * @param metadataNode Model metadata {@link JsonNode}, or {@code null} if not available.
   */
  protected MLPForce(Atom[] atoms, @Nullable ZooModel<NDList, NDList> model, @Nullable Device device,
                     @Nullable DataType dtype, @Nullable JsonNode metadataNode) {
    if (atoms == null || atoms.length == 0) {
      throw new IllegalArgumentException("Atom array must not be null or empty.");
    }
    for (int i = 0; i < atoms.length; i++) {
      if (atoms[i] == null) {
        throw new IllegalArgumentException("Atom array must not contain null entries.");
      }
    }
    this.nAtoms = atoms.length;
    this.coordinateCount = 3 * nAtoms;
    this.atoms = atoms.clone();
    this.atomCoordinates = new double[coordinateCount];
    this.atomGradient = new double[coordinateCount];
    this.cachedGradient = new double[coordinateCount];
    this.evaluationGradient = new double[coordinateCount];
    this.model = model;
    if (model != null) {
      this.block = (PtSymbolBlock) model.getBlock();
      this.manager = model.getNDManager();
      this.device = this.manager.getDevice();
    } else {
      this.block = null;
      this.manager = null;
      this.device = device != null ? device : Device.cpu();
    }
    this.dtype = dtype != null ? dtype : DataType.FLOAT32;
    if (this.dtype != DataType.FLOAT32 && this.dtype != DataType.FLOAT64) {
      throw new IllegalArgumentException("MLP only supports FLOAT32 and FLOAT64 data types, found: " + this.dtype);
    }
    this.metadataNode = metadataNode;
    this.metadata = metadataNode != null ? metadataNode.toPrettyString() : null;
    if (model != null) {
      logTorchVersions();
    }
    if (this.metadataNode != null && this.metadataNode.hasNonNull("export_dtype")) {
      try {
        DataType exportDtype = parseDataType(this.metadataNode.get("export_dtype").asText());
        if (this.dtype != exportDtype) {
          logger.info(String.format(
              "MLPForce configured with dtype %s, but model metadata specifies export_dtype %s.",
              this.dtype, exportDtype));
        }
      } catch (Exception e) {
        logger.log(Level.FINE, "Unable to parse export_dtype from metadata: " + e.getMessage());
      }
    }
  }

  /**
   * Record the settings of this model that are fixed at construction, for {@link #logSummary}.
   * Subclasses call this once at the end of their constructors.
   *
   * @param torchScriptPath The TorchScript artifact that was loaded.
   * @param cutoff          Description of the cutoff in effect, including units.
   */
  protected final void setSummary(Path torchScriptPath, String cutoff) {
    this.torchScriptPath = torchScriptPath;
    this.cutoffDescription = cutoff;
  }

  /**
   * Record where the execution device choice came from (for example {@code default} or
   * {@code -Dmlp.device}), for {@link #logSummary}.
   *
   * @param source Human-readable origin of the device selection.
   */
  void setDeviceSource(String source) {
    this.deviceSource = source;
  }

  /**
   * Log one block that tells the user how this MLP is configured: the model, execution device,
   * TorchScript artifact, cutoff, precision profile and interaction mode.
   *
   * @param mode The MLP interaction mode in use.
   */
  public void logSummary(MLPInteractionMode mode) {
    logger.info(String.join("\n",
        "",
        " MLP Force: " + getModelName(),
        "  Device: " + deviceDescription(),
        "  TorchScript: " + (torchScriptPath == null ? "(unknown)" : torchScriptPath.toAbsolutePath().normalize()),
        "  Cutoff: " + (cutoffDescription == null ? "(unknown)" : cutoffDescription),
        "  Precision: " + precisionDescription(metadataNode),
        "  Interaction Mode: " + (mode.isAsu() ? "ASU" : "All")));
  }

  /**
   * Describe the execution device and where that choice came from, for {@link #logSummary}.
   */
  final String deviceDescription() {
    return MLPDevice.describe(device)
        + ("default".equals(deviceSource) || "explicit".equals(deviceSource) ? "" : " (" + deviceSource + ")")
        + DeviceSelection.describeProcess();
  }

  /**
   * Describe the precision profile recorded in the artifact metadata. The FFX interface is always
   * float64; the profile says whether the network itself also runs in float64.
   */
  static String precisionDescription(@Nullable JsonNode metadataNode) {
    if (metadataNode == null || !metadataNode.hasNonNull("precision_profile")) {
      return "(not recorded in the artifact)";
    }
    String profile = metadataNode.get("precision_profile").asText();
    return switch (profile) {
      case "mixed" -> "Mixed (float64 interface, float32 network)";
      case "f64" -> "f64 (float64 interface, float64 network)";
      default -> profile;
    };
  }

  /**
   * Compare the PyTorch version that exported the TorchScript artifact (embedded
   * {@code package_versions.torch} metadata) with the libtorch version DJL loaded. Nothing is logged
   * at INFO level when they agree; a different patch release or a missing version is reported at
   * INFO, and a different major.minor release is a warning, since TorchScript is not guaranteed to
   * load in an older runtime.
   */
  private void logTorchVersions() {
    String exportTorch = exportTorchVersion(metadataNode);
    String libtorch = null;
    try {
      libtorch = Engine.getEngine("PyTorch").getVersion();
    } catch (RuntimeException e) {
      logger.log(Level.FINE, "Unable to determine libtorch version: " + e.getMessage());
    }
    String warning = torchVersionWarning(exportTorch, libtorch);
    if (warning != null) {
      logger.warning(" " + getModelName() + ": " + warning);
    } else if (!torchVersionsAgree(exportTorch, libtorch)) {
      logger.info(String.format(" %s TorchScript exported with torch %s; loaded by DJL libtorch %s.",
          getModelName(), exportTorch != null ? exportTorch : "(not recorded)",
          libtorch != null ? libtorch : "(unknown)"));
    } else {
      logger.fine(String.format(" %s TorchScript exported with torch %s; loaded by DJL libtorch %s.",
          getModelName(), exportTorch, libtorch));
    }
  }

  /**
   * Check whether the export and runtime torch versions are the same, ignoring local version
   * suffixes such as {@code +cpu} or {@code +cu128}.
   *
   * @param exportTorch Version used for export, or null if not recorded.
   * @param libtorch Runtime libtorch version, or null if unknown.
   * @return True only if both are known and equal.
   */
  static boolean torchVersionsAgree(@Nullable String exportTorch, @Nullable String libtorch) {
    if (exportTorch == null || libtorch == null) {
      return false;
    }
    return stripLocalVersion(exportTorch).equals(stripLocalVersion(libtorch));
  }

  private static String stripLocalVersion(String version) {
    int plus = version.indexOf('+');
    return (plus >= 0 ? version.substring(0, plus) : version).trim();
  }

  /**
   * Return the torch version recorded at export time ({@code package_versions.torch}), or null.
   *
   * @param metadataNode Embedded metadata, possibly null.
   * @return Export torch version string or null.
   */
  @Nullable
  static String exportTorchVersion(@Nullable JsonNode metadataNode) {
    if (metadataNode == null) {
      return null;
    }
    JsonNode version = metadataNode.path("package_versions").path("torch");
    return version.isTextual() && !version.asText().isBlank() ? version.asText().trim() : null;
  }

  /**
   * Return a warning if the export and runtime torch major.minor versions differ, else null.
   * Local version suffixes such as {@code +cpu} or {@code +cu128} are ignored.
   *
   * @param exportTorch Version used for export, or null if not recorded.
   * @param libtorch Runtime libtorch version, or null if unknown.
   * @return Warning text or null.
   */
  @Nullable
  static String torchVersionWarning(@Nullable String exportTorch, @Nullable String libtorch) {
    if (exportTorch == null || libtorch == null) {
      return null;
    }
    String exportMajorMinor = majorMinor(exportTorch);
    String runtimeMajorMinor = majorMinor(libtorch);
    if (exportMajorMinor == null || runtimeMajorMinor == null
        || exportMajorMinor.equals(runtimeMajorMinor)) {
      return null;
    }
    return "artifact was exported with torch " + exportTorch + " but DJL loaded libtorch " + libtorch
        + "; TorchScript from a different PyTorch release may fail to load or behave differently."
        + " Re-export with torch " + runtimeMajorMinor + ".x.";
  }

  @Nullable
  private static String majorMinor(String version) {
    java.util.regex.Matcher matcher =
        java.util.regex.Pattern.compile("^\\s*(\\d+)\\.(\\d+)").matcher(version);
    return matcher.find() ? matcher.group(1) + "." + matcher.group(2) : null;
  }

  /**
   * Base constructor for atom-backed machine learning potential evaluators with specified precision and metadata string.
   *
   * @param atoms    Atoms in evaluation order.
   * @param model    Loaded DJL ZooModel, or {@code null} if initialized differently.
   * @param device   Execution device.
   * @param dtype    Model floating-point precision ({@link DataType#FLOAT32} or {@link DataType#FLOAT64});
   *                 if null, defaults to {@link DataType#FLOAT32}.
   * @param metadata Model metadata string (e.g. JSON), or {@code null} if not available.
   */
  protected MLPForce(Atom[] atoms, @Nullable ZooModel<NDList, NDList> model, @Nullable Device device,
                     @Nullable DataType dtype, @Nullable String metadata) {
    this(atoms, model, device, dtype, parseMetadata(metadata));
  }

  /**
   * Base constructor for atom-backed evaluators without a loaded model.
   *
   * @param atoms Atoms in evaluation order.
   */
  protected MLPForce(Atom[] atoms) {
    this(atoms, null, Device.cpu(), null, (JsonNode) null);
  }

  /**
   * Base constructor for atom-backed evaluators without a loaded model and with specified precision.
   *
   * @param atoms Atoms in evaluation order.
   * @param dtype Model floating-point precision ({@link DataType#FLOAT32} or {@link DataType#FLOAT64}).
   */
  protected MLPForce(Atom[] atoms, @Nullable DataType dtype) {
    this(atoms, null, Device.cpu(), dtype, (JsonNode) null);
  }

  /**
   * Base constructor for atom-backed evaluators without a loaded model and with specified precision and metadata node.
   *
   * @param atoms        Atoms in evaluation order.
   * @param dtype        Model floating-point precision ({@link DataType#FLOAT32} or {@link DataType#FLOAT64}).
   * @param metadataNode Model metadata {@link JsonNode}, or {@code null} if not available.
   */
  protected MLPForce(Atom[] atoms, @Nullable DataType dtype, @Nullable JsonNode metadataNode) {
    this(atoms, null, Device.cpu(), dtype, metadataNode);
  }

  /**
   * Base constructor for atom-backed evaluators without a loaded model and with specified precision and metadata string.
   *
   * @param atoms    Atoms in evaluation order.
   * @param dtype    Model floating-point precision ({@link DataType#FLOAT32} or {@link DataType#FLOAT64}).
   * @param metadata Model metadata string (e.g. JSON), or {@code null} if not available.
   */
  protected MLPForce(Atom[] atoms, @Nullable DataType dtype, @Nullable String metadata) {
    this(atoms, null, Device.cpu(), dtype, parseMetadata(metadata));
  }

  /**
   * Return the human-readable model name for logging and error reporting, such as "AIMNet2" or
   * "MACE-MP".
   *
   * @return Model name.
   */
  public abstract String getModelName();

  /**
   * Subclass-specific forward evaluation of the MLP model.
   *
   * @param coordinates Cartesian coordinates in Angstroms [3 * nAtoms].
   * @param gradient    Gradient destination buffer [3 * nAtoms] in kcal/mol/Angstrom, or {@code null} if only energy is required.
   * @return Unscaled potential energy in kcal/mol.
   */
  protected abstract double evaluateModel(double[] coordinates, @Nullable double[] gradient);

  /**
   * Replace the boundary conditions and discard retained lambda derivatives.
   *
   * @param crystal Crystal to use, or {@code null} for an isolated system.
   */
  public abstract void setCrystal(@Nullable Crystal crystal);

  /**
   * Return the hardware device used for model evaluation.
   *
   * @return Execution device.
   */
  public Device getDevice() {
    return device;
  }

  /**
   * Return the floating-point precision data type used for model tensor operations.
   *
   * @return {@link DataType#FLOAT32} or {@link DataType#FLOAT64}.
   */
  public DataType getDataType() {
    return dtype;
  }

  /**
   * Return the model metadata {@link JsonNode} embedded within the TorchScript model archive,
   * or {@code null} if no metadata is available.
   *
   * @return Model metadata JsonNode or {@code null}.
   */
  public JsonNode getMetadataNode() {
    return metadataNode;
  }

  /**
   * Return the model metadata string (e.g. JSON) embedded within the TorchScript model archive,
   * or {@code null} if no metadata is available.
   *
   * @return Model metadata string or {@code null}.
   */
  public String getMetadata() {
    return metadata;
  }

  /**
   * Reads and parses embedded metadata (e.g. metadata.json) from a TorchScript model archive as a {@link JsonNode}.
   *
   * @param torchScriptPath Path to the TorchScript model file (.pt archive).
   * @return Extracted metadata {@link JsonNode}, or {@code null} if no metadata is found or on error.
   */
  public static JsonNode readMetadataNode(Path torchScriptPath) {
    if (torchScriptPath == null || !Files.isRegularFile(torchScriptPath)) {
      return null;
    }
    // Construction reads the metadata several times (interface/dtype validation,
    // the force itself); the archive is opened once per file version. The returned tree is shared
    // and must be treated as read-only.
    File file = torchScriptPath.toFile();
    String key = file.getAbsolutePath();
    long modified = file.lastModified();
    long length = file.length();
    CachedMetadata cached = METADATA_CACHE.get(key);
    if (cached != null && cached.modified() == modified && cached.length() == length) {
      return cached.node();
    }
    JsonNode node = readMetadataFromArchive(torchScriptPath);
    METADATA_CACHE.put(key, new CachedMetadata(modified, length, node));
    return node;
  }

  private record CachedMetadata(long modified, long length, @Nullable JsonNode node) {}

  private static final Map<String, CachedMetadata> METADATA_CACHE = new ConcurrentHashMap<>();

  private static JsonNode readMetadataFromArchive(Path torchScriptPath) {
    try (ZipFile zipFile = new ZipFile(torchScriptPath.toFile())) {
      Enumeration<? extends ZipEntry> entries = zipFile.entries();
      while (entries.hasMoreElements()) {
        ZipEntry entry = entries.nextElement();
        if (!entry.isDirectory() && entry.getName().endsWith("metadata.json")) {
          try (InputStream is = zipFile.getInputStream(entry)) {
            ObjectMapper mapper = new ObjectMapper();
            return mapper.readTree(is);
          }
        }
      }
    } catch (Exception e) {
      logger.log(Level.FINE, "Unable to read metadata from " + torchScriptPath + ": " + e.getMessage());
    }
    return null;
  }

  /**
   * Reads embedded metadata (e.g. metadata.json) from a TorchScript model archive if present.
   *
   * @param torchScriptPath Path to the TorchScript model file (.pt archive).
   * @return Extracted formatted metadata string, or {@code null} if no metadata is found or on error.
   */
  public static String readMetadata(Path torchScriptPath) {
    JsonNode node = readMetadataNode(torchScriptPath);
    return node != null ? node.toPrettyString() : null;
  }

  private static JsonNode parseMetadata(@Nullable String metadataJson) {
    if (metadataJson == null || metadataJson.isBlank()) {
      return null;
    }
    try {
      return new ObjectMapper().readTree(metadataJson);
    } catch (Exception e) {
      logger.log(Level.FINE, "Unable to parse metadata JSON: " + e.getMessage());
      return null;
    }
  }

  /**
   * Parses a data type string into {@link DataType#FLOAT32} or {@link DataType#FLOAT64}.
   *
   * @param dtypeString String specification (e.g. "float64", "f64", "double", "float32", "f32", "float").
   * @return Parsed {@link DataType}.
   */
  public static DataType parseDataType(String dtypeString) {
    if (dtypeString == null || dtypeString.isBlank()) {
      return DataType.FLOAT32;
    }
    String trimmed = dtypeString.trim().toLowerCase();
    if (trimmed.startsWith("torch.")) {
      trimmed = trimmed.substring(6);
    }
    if (trimmed.equals("float64") || trimmed.equals("f64") || trimmed.equals("double")) {
      return DataType.FLOAT64;
    }
    if (trimmed.equals("float32") || trimmed.equals("f32") || trimmed.equals("float")) {
      return DataType.FLOAT32;
    }
    throw new IllegalArgumentException("Unsupported MLP data type: " + dtypeString);
  }

  /**
   * Return the number of atoms evaluated by this potential.
   *
   * @return Number of atoms.
   */
  public int getAtomCount() {
    return nAtoms;
  }

  /**
   * Return the coordinate count (3 * nAtoms).
   *
   * @return Coordinate count.
   */
  public int getCoordinateCount() {
    return coordinateCount;
  }

  /**
   * Return a copy of the atom array backing this evaluator.
   *
   * @return Copy of atom array.
   */
  public Atom[] getAtoms() {
    return atoms.clone();
  }

  /**
   * Evaluate the potential energy in kcal/mol.
   *
   * @param coordinates Cartesian coordinates in Angstroms.
   * @return Energy in kcal/mol.
   */
  public synchronized double energy(double[] coordinates) {
    return evaluate(coordinates, null);
  }

  /**
   * Evaluate the potential energy and gradient in FFX units.
   *
   * @param coordinates Cartesian coordinates in Angstroms.
   * @param gradient    Gradient destination buffer (length &gt;= 3 * nAtoms), in kcal/mol/Angstrom.
   * @return Energy in kcal/mol.
   */
  public synchronized double energyAndGradient(double[] coordinates, double[] gradient) {
    ensureOpen();
    if (gradient == null || gradient.length < coordinateCount) {
      throw new IllegalArgumentException(
          getModelName() + " requires a gradient array of at least " + coordinateCount + " elements.");
    }
    return evaluate(coordinates, gradient);
  }

  /**
   * Evaluate the MLP potential for stored atoms and accumulate Cartesian gradients into active atoms.
   *
   * @param gradient If true, compute and accumulate Cartesian coordinate gradients.
   * @param print    Unused; the signature matches the other energy terms. The energy is reported in the
   *                 ForceFieldEnergy summary.
   * @return Energy in kcal/mol.
   */
  public synchronized double energy(boolean gradient, boolean print) {
    ensureOpen();
    for (int i = 0; i < nAtoms; i++) {
      Atom atom = atoms[i];
      int index = 3 * i;
      atomCoordinates[index] = atom.getX();
      atomCoordinates[index + 1] = atom.getY();
      atomCoordinates[index + 2] = atom.getZ();
    }

    double energy;
    if (gradient) {
      energy = energyAndGradient(atomCoordinates, atomGradient);
      for (int i = 0; i < nAtoms; i++) {
        int index = 3 * i;
        atoms[i].addToXYZGradient(
            atomGradient[index], atomGradient[index + 1], atomGradient[index + 2]);
      }
    } else {
      energy = energy(atomCoordinates);
    }
    return energy;
  }

  private double evaluate(double[] coordinates, @Nullable double[] gradient) {
    validateCoordinates(coordinates);
    double rawEnergy = evaluateModel(coordinates, gradient != null ? evaluationGradient : null);
    if (gradient != null) {
      System.arraycopy(evaluationGradient, 0, cachedGradient, 0, coordinateCount);
      for (int i = 0; i < coordinateCount; i++) {
        gradient[i] = lambda * cachedGradient[i];
      }
      addLambdaIndependentGradient(gradient);
    }
    cachedEnergy = rawEnergy;
    hasEvaluation = true;
    return lambda * cachedEnergy + getLambdaIndependentEnergy();
  }

  /**
   * The part of the last evaluation's energy that lambda does not scale. It is zero unless a subclass
   * overrides it, so lambda scales the whole energy by default.
   *
   * @return Energy in kcal/mol.
   */
  protected double getLambdaIndependentEnergy() {
    return 0.0;
  }

  /**
   * Add the gradient of {@link #getLambdaIndependentEnergy()}. The default adds nothing.
   *
   * @param gradient Gradient to add to, in kcal/mol/Angstrom.
   */
  protected void addLambdaIndependentGradient(double[] gradient) {
  }

  /**
   * Validate that coordinates are non-null, match the expected size, and contain finite values.
   *
   * @param coordinates Coordinate array to validate.
   */
  protected void validateCoordinates(double[] coordinates) {
    ensureOpen();
    if (coordinates == null || coordinates.length != coordinateCount) {
      throw new IllegalArgumentException(
          getModelName() + " requires " + coordinateCount + " coordinates, but received "
              + (coordinates == null ? "null" : coordinates.length) + '.');
    }
    for (int i = 0; i < coordinateCount; i++) {
      if (!Double.isFinite(coordinates[i]) || !Float.isFinite((float) coordinates[i])) {
        throw new IllegalArgumentException("Coordinate at index " + i + " must be finite.");
      }
    }
  }

  /**
   * Verify that the evaluator has not been closed.
   */
  protected void ensureOpen() {
    if (closed) {
      throw new IllegalStateException(getModelName() + " evaluator is closed.");
    }
  }

  /**
   * Verify that at least one successful evaluation has been completed.
   */
  protected void ensureCachedEvaluation() {
    ensureOpen();
    if (!hasEvaluation) {
      throw new IllegalStateException(getModelName() + " has not completed a successful evaluation.");
    }
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public synchronized double getLambda() {
    return lambda;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public synchronized void setLambda(double lambda) {
    if (!Double.isFinite(lambda) || lambda < 0.0 || lambda > 1.0) {
      throw new IllegalArgumentException(getModelName() + " lambda must be finite and between 0 and 1.");
    }
    this.lambda = lambda;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public synchronized double getdEdL() {
    ensureCachedEvaluation();
    return cachedEnergy;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public synchronized double getd2EdL2() {
    return 0.0;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public synchronized void getdEdXdL(@Nullable double[] gradient) {
    if (gradient == null) {
      throw new IllegalArgumentException(
          getModelName() + " mixed derivative requires a non-null gradient array.");
    }
    ensureCachedEvaluation();
    int index = 0;
    for (int i = 0; i < nAtoms; i++) {
      if (atoms[i].isActive()) {
        int coordinateIndex = 3 * i;
        gradient[index++] += cachedGradient[coordinateIndex];
        gradient[index++] += cachedGradient[coordinateIndex + 1];
        gradient[index++] += cachedGradient[coordinateIndex + 2];
      }
    }
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public synchronized void close() {
    if (!closed) {
      closed = true;
      if (model != null) {
        model.close();
      }
    }
  }
}

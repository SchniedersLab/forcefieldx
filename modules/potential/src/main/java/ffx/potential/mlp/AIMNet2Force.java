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
import ai.djl.ndarray.types.Shape;
import ai.djl.pytorch.engine.PtNDArray;
import ai.djl.pytorch.jni.IValueUtils;
import ai.djl.repository.zoo.ZooModel;
import ai.djl.training.GradientCollector;
import com.fasterxml.jackson.databind.JsonNode;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;

import javax.annotation.Nullable;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import static ffx.utilities.Constants.EV_TO_KCAL_PER_MOL;

/**
 * Complete AIMNet2-2025 energy, Cartesian gradient and virial evaluator. The qualified export
 * (interface version 1) is <em>energy only</em> and includes Coulomb and DFT-D3 contributions; this
 * class takes the derivatives itself with DJL's {@link GradientCollector}: one forward pass and one
 * backward pass give the gradient with respect to the coordinates and the virial (the gradient
 * with respect to a symmetric strain applied to coordinates and cell inside the graph). It exposes a
 * fixed float64 interface for both mixed (float32 network with float64 energy operations) and fully
 * float64 exports. Only neutral CPU/CUDA, isolated or fully periodic P1 systems are supported.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class AIMNet2Force extends MLPForce {

  public static final String DEFAULT_MODEL_NAME = "AIMNet2-2025_mixed.pt";
  public static final double DEFAULT_CUTOFF = 5.0;
  public static final double LONG_RANGE_CUTOFF = 15.0;

  private Crystal crystal;
  private final MLPNeighborList shortRange = new MLPNeighborList(DEFAULT_CUTOFF);
  private final MLPNeighborList longRange = new MLPNeighborList(LONG_RANGE_CUTOFF);
  private final int[] numbers;
  private final double[] positions;
  private final long[] moleculeIndices;
  @Nullable
  private PackedGraph isolatedCoulomb;
  private double[] evaluatedCell;
  private long graphBuildNanos;
  private long packingNanos;
  private long modelNanos;
  private final double[] cachedVirial = new double[9];

  /**
   * Positional tensor arguments of the exported {@code forward}, in order, followed by {@code strain}.
   */
  static final List<String> FORWARD_ARGUMENTS = List.of("numbers", "coord", "charge", "mol_idx",
      "cell", "pbc", "nbmat", "shifts", "nbmat_lr", "shifts_lr", "nbmat_coulomb", "shifts_coulomb",
      "nbmat_dftd3", "shifts_dftd3", "strain");
  /**
   * Exported interface version this class implements.
   */
  static final int INTERFACE_VERSION = 1;

  /**
   * Initialize an AIMNet2 evaluator for an isolated system using the default model path and CPU/CUDA
   * device resolution.
   *
   * @param atoms All model atoms, in evaluation coordinate order.
   */
  public AIMNet2Force(Atom[] atoms) {
    this(atoms, null, getTorchScriptPath(), null, 0.0);
  }

  /**
   * Constructs an evaluator with explicit configuration, rejecting unsupported settings before
   * any native model is loaded.
   * All atoms form one system; MLP flags must be either all set or all unset.
   */
  public AIMNet2Force(Atom[] atoms, @Nullable Crystal crystal, Path torchScriptPath,
                      @Nullable Device device, double charge) {
    this(validateConfiguration(atoms, crystal, torchScriptPath, device, charge), crystal, torchScriptPath);
  }

  private AIMNet2Force(ValidatedConfiguration configuration, @Nullable Crystal crystal,
                       Path torchScriptPath) {
    super(configuration.atoms(), loadModel(torchScriptPath, configuration.device()),
        configuration.device(), DataType.FLOAT64,
        readMetadataNode(torchScriptPath));
    this.crystal = crystal;
    numbers = new int[nAtoms + 1];
    positions = new double[3 * (nAtoms + 1)];
    moleculeIndices = new long[nAtoms + 1];
    for (int i = 0; i < nAtoms; i++) {
      numbers[i] = atoms[i].getAtomicNumber();
    }
    setSummary(torchScriptPath, String.format("%.1f Angstroms (short range), %.1f Angstroms (long range)",
        DEFAULT_CUTOFF, LONG_RANGE_CUTOFF));
  }

  private static ValidatedConfiguration validateConfiguration(Atom[] atoms, Crystal crystal,
                                                              Path path, Device device, double charge) {
    if (!Double.isFinite(charge) || charge != 0.0) {
      throw new IllegalArgumentException("AIMNet2 currently supports only neutral systems (charge=0).");
    }
    Device resolvedDevice = normalizeDevice(device);
    validateInterface(path);
    if (atoms == null || atoms.length == 0) {
      throw new IllegalArgumentException("AIMNet2 requires a nonempty atom array.");
    }
    MLPNeighborList.validateSpaceGroup(crystal == null ? null : crystal.getUnitCell());
    for (Atom atom : atoms) {
      if (atom == null) {
        throw new IllegalArgumentException("AIMNet2 atom array must not contain null entries.");
      }
      boolean supported = switch (atom.getAtomicNumber()) {
        case 1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53 -> true;
        default -> false;
      };
      if (!supported) {
        throw new IllegalArgumentException("Unsupported AIMNet2 atomic number: " + atom.getAtomicNumber());
      }
    }
    validateSelection(atoms);
    return new ValidatedConfiguration(atoms, resolvedDevice);
  }

  static Device normalizeDevice(@Nullable Device device) {
    return MLPDevice.validate(device, MLPDevice.CPU_AND_CUDA, "AIMNet2");
  }

  private static void validateSelection(Atom[] atoms) {
    boolean selected = atoms[0].isMLP();
    for (Atom atom : atoms) {
      if (atom.isMLP() != selected) {
        throw new IllegalArgumentException("AIMNet2 requires all-or-none MLP atom selection.");
      }
    }
  }

  private static ZooModel<NDList, NDList> loadModel(Path path, Device requestedDevice) {
    return loadTorchScript("AIMNet2", path, requestedDevice, MLPDevice.CPU_AND_CUDA);
  }

  private record ValidatedConfiguration(Atom[] atoms, Device device) {
  }

  /**
   * Resolve the execution device from {@code -Dmlp.device} or {@code MLP_DEVICE}, defaulting to CPU.
   *
   * @return The resolved device.
   */
  public static Device resolveDevice() {
    return MLPDevice.resolveDevice();
  }

  /**
   * Resolve the execution device from {@code -Dmlp.device}, then the force field {@code MLP_DEVICE}
   * property, then CPU.
   *
   * @param forceField Force field configuration, or {@code null}.
   * @return The resolved device.
   */
  public static Device resolveDevice(@Nullable ForceField forceField) {
    return MLPDevice.resolveDevice(forceField);
  }

  /**
   * Validates AIMNet2's fixed float64 tensor interface against the artifact metadata.
   * Filename suffixes are deliberately not used to infer an artifact's tensor contract.
   *
   * @param path TorchScript artifact path.
   */
  public static void validateInterface(Path path) {
    JsonNode metadata = MLPForce.readMetadataNode(path);
    if (metadata != null && metadata.hasNonNull("export_dtype")) {
      validateFloat64Setting(metadata.get("export_dtype").asText(),
          "AIMNet2 TorchScript export_dtype metadata");
    }
    validateForwardContract(path, metadata);
  }

  /**
   * Require the energy-only interface (version 1) with the expected positional arguments, so an
   * artifact exported before the switch fails with a clear message instead of a native error.
   */
  static void validateForwardContract(Path path, @Nullable JsonNode metadata) {
    if (metadata == null) {
      return;
    }
    int version = metadata.path("interface_version").asInt(-1);
    if (version != INTERFACE_VERSION) {
      throw new IllegalArgumentException("AIMNet2 TorchScript " + path.getFileName()
          + " has interface_version " + version + " but FFX requires " + INTERFACE_VERSION
          + " (energy-only export with a strain argument). Re-export it with aimnet2_convert.py.");
    }
    JsonNode arguments = metadata.path("input_contract").path("forward_arguments");
    if (!arguments.isArray() || arguments.size() != FORWARD_ARGUMENTS.size()) {
      throw new IllegalArgumentException("AIMNet2 TorchScript " + path.getFileName()
          + " does not declare the expected forward_arguments " + FORWARD_ARGUMENTS + '.');
    }
    for (int i = 0; i < FORWARD_ARGUMENTS.size(); i++) {
      if (!FORWARD_ARGUMENTS.get(i).equals(arguments.get(i).asText())) {
        throw new IllegalArgumentException("AIMNet2 TorchScript " + path.getFileName()
            + " forward argument " + i + " is '" + arguments.get(i).asText() + "', expected '"
            + FORWARD_ARGUMENTS.get(i) + "'.");
      }
    }
  }

  private static void validateFloat64Setting(@Nullable String dtype, String source) {
    if (dtype == null || dtype.isBlank()) {
      return;
    }
    DataType configured;
    try {
      configured = MLPForce.parseDataType(dtype);
    } catch (IllegalArgumentException exception) {
      throw new IllegalArgumentException("AIMNet2 requires a float64 interface; unsupported "
          + source + ": " + dtype, exception);
    }
    if (configured != DataType.FLOAT64) {
      throw new IllegalArgumentException("AIMNet2 requires a float64 interface, but " + source
          + " specifies " + dtype + '.');
    }
  }

  /**
   * Locate the AIMNet2 TorchScript model from system properties or the FFX {@code mlp} directory.
   *
   * @return The AIMNet2 TorchScript model path.
   */
  public static Path getTorchScriptPath() {
    return getTorchScriptPath((ForceField) null);
  }

  /**
   * Locate the AIMNet2 TorchScript model from force field properties, system properties, or the FFX
   * {@code mlp} directory.
   *
   * @param forceField Force field configuration, or {@code null}.
   * @return The AIMNet2 TorchScript model path.
   */
  public static Path getTorchScriptPath(@Nullable ForceField forceField) {
    return TorchScriptModelPath.resolve(DEFAULT_MODEL_NAME, forceField,
        "aimnet2.torchscript", "torchscript");
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public String getModelName() {
    return "AIMNet2";
  }

  /**
   * Release the neighbor-list threads, then the model.
   */
  @Override
  public synchronized void close() {
    shortRange.close();
    longRange.close();
    super.close();
  }

  /**
   * The total system charge; only neutral systems are supported.
   *
   * @return Always 0.0.
   */
  public double getCharge() {
    return 0.0;
  }

  /**
   * Return the crystal boundary conditions used by this evaluator, or null for aperiodic input.
   *
   * @return The crystal, or null.
   */
  public synchronized Crystal getCrystal() {
    return crystal;
  }

  /**
   * Replace the boundary conditions and discard retained lambda derivatives.
   */
  public synchronized void setCrystal(@Nullable Crystal crystal) {
    ensureOpen();
    MLPNeighborList.validateSpaceGroup(crystal == null ? null : crystal.getUnitCell());
    this.crystal = crystal;
    hasEvaluation = false;
  }

  /**
   * The virial of the last evaluation, dE/d(strain) for a symmetric strain applied to coordinates and
   * cell, in kcal/mol as a 3x3 matrix. Like {@link UMAForce#getVirial()}, it is not scaled by lambda.
   *
   * @return A copy of the virial.
   */
  public synchronized double[][] getVirial() {
    ensureCachedEvaluation();
    double[][] virial = new double[3][3];
    for (int i = 0; i < 3; i++) {
      System.arraycopy(cachedVirial, 3 * i, virial[i], 0, 3);
    }
    return virial;
  }

  /**
   * The virial of the last evaluation, flattened row-major (length 9), in kcal/mol.
   *
   * @return A copy of the virial.
   */
  public synchronized double[] getVirial1D() {
    ensureCachedEvaluation();
    return cachedVirial.clone();
  }

  /**
   * Elapsed neighbor search time for the last evaluation, in nanoseconds.
   */
  public synchronized long getGraphBuildNanos() {
    return graphBuildNanos;
  }

  /**
   * Elapsed graph and tensor packing time for the last evaluation, in nanoseconds.
   */
  public synchronized long getPackingNanos() {
    return packingNanos;
  }

  /**
   * Elapsed native forward and output extraction time for the last evaluation, in nanoseconds.
   */
  public synchronized long getModelNanos() {
    return modelNanos;
  }

  /**
   * {@inheritDoc} Also invalidates the cached evaluation.
   */
  @Override
  protected void validateCoordinates(double[] coordinates) {
    hasEvaluation = false;
    super.validateCoordinates(coordinates);
  }

  @Override
  protected void ensureCachedEvaluation() {
    if (hasEvaluation && !Arrays.equals(evaluatedCell, cellState())) {
      hasEvaluation = false;
    }
    super.ensureCachedEvaluation();
  }

  private double[] cellState() {
    Crystal unitCell = crystal == null ? null : crystal.getUnitCell();
    double[] state = new double[10];
    if (unitCell != null) {
      state[9] = unitCell.aperiodic() ? 0.0 : 1.0;
      for (int i = 0; i < 3; i++) {
        System.arraycopy(unitCell.Ai[i], 0, state, 3 * i, 3);
      }
    }
    return state;
  }

  private PackedGraph isolatedCoulombGraph() {
    if (isolatedCoulomb == null) {
      isolatedCoulomb = allPairs(nAtoms);
    }
    return isolatedCoulomb;
  }

  @Nullable
  PackedGraph cachedIsolatedCoulombGraph() {
    return isolatedCoulomb;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  protected double evaluateModel(double[] coordinates, @Nullable double[] gradient) {
    hasEvaluation = false;
    graphBuildNanos = packingNanos = modelNanos = 0L;
    validateSelection(atoms);
    double[] state = cellState();
    boolean periodic = state[9] == 1.0;
    long start = System.nanoTime();
    Crystal unitCell = crystal == null ? null : crystal.getUnitCell();
    // One candidate search at the long range; the short-range graph is a subset of it.
    longRange.buildList(atoms, coordinates, unitCell);
    shortRange.filterFrom(longRange);
    if (!periodic) {
      isolatedCoulombGraph();
    }
    graphBuildNanos = System.nanoTime() - start;
    start = System.nanoTime();
    PackedGraph shortGraph = packGraph(nAtoms, shortRange.getEdgeIndex(), shortRange.getUnitShifts());
    PackedGraph longGraph = packGraph(nAtoms, longRange.getEdgeIndex(), longRange.getUnitShifts());
    PackedGraph coulombGraph = periodic ? longGraph : isolatedCoulomb;
    System.arraycopy(coordinates, 0, positions, 0, coordinateCount);
    double[] cell = new double[9];
    if (periodic) {
      for (int i = 0; i < 9; i++) {
        cell[i] = state[i];
        if (!Double.isFinite(cell[i])) {
          throw new IllegalArgumentException("AIMNet2 cell must be finite.");
        }
      }
    } else {
      cell[0] = cell[4] = cell[8] = 1.0f;
    }
    try (NDManager scope = manager.newSubManager()) {
      Inputs inputs = packInputs(scope, shortGraph, longGraph, coulombGraph, cell, periodic);
      packingNanos = System.nanoTime() - start;
      start = System.nanoTime();
      try {
        return forwardAndBackward(inputs, state, gradient);
      } finally {
        modelNanos = System.nanoTime() - start;
      }
    }
  }

  /**
   * The positional input list and the two tensors that are differentiated.
   */
  private record Inputs(NDList list, PtNDArray coord, PtNDArray strain) {
  }

  private Inputs packInputs(NDManager scope, PackedGraph shortGraph,
                            PackedGraph longGraph, PackedGraph coulombGraph, double[] cell, boolean periodic) {
    PtNDArray coord = (PtNDArray) scope.create(positions, new Shape(nAtoms + 1, 3));
    PtNDArray strain = (PtNDArray) scope.create(new double[9], new Shape(3, 3));
    PtNDArray shortNeighbors = neighbors(scope, shortGraph);
    PtNDArray shortShifts = shifts(scope, shortGraph);
    PtNDArray longNeighbors = neighbors(scope, longGraph);
    PtNDArray longShifts = shifts(scope, longGraph);
    boolean sharedCoulomb = coulombGraph == longGraph;
    // Positional order: see FORWARD_ARGUMENTS.
    NDList list = new NDList(
        scope.create(numbers),
        coord,
        scope.create(new float[]{0}),
        scope.create(moleculeIndices),
        scope.create(cell, new Shape(3, 3)),
        scope.create(new boolean[]{periodic, periodic, periodic}),
        shortNeighbors, shortShifts,
        longNeighbors, longShifts,
        sharedCoulomb ? longNeighbors : neighbors(scope, coulombGraph),
        sharedCoulomb ? longShifts : shifts(scope, coulombGraph),
        longNeighbors, longShifts,
        strain);
    if (list.size() != FORWARD_ARGUMENTS.size()) {
      throw new IllegalStateException("AIMNet2 positional input list does not match the export contract.");
    }
    coord.setRequiresGradient(true);
    strain.setRequiresGradient(true);
    return new Inputs(list, coord, strain);
  }

  /**
   * One forward pass and one backward pass; no reflection, no in-graph autograd.
   */
  private double forwardAndBackward(Inputs inputs, double[] state, @Nullable double[] gradient) {
    try (GradientCollector collector = Engine.getEngine("PyTorch").newGradientCollector()) {
      NDList output = IValueUtils.forward(block, inputs.list(), true);
      if (output.size() != 1) {
        throw new IllegalStateException("AIMNet2 requires a single energy tensor output.");
      }
      PtNDArray energy = (PtNDArray) output.get(0);
      if (!energy.getShape().equals(new Shape()) || energy.getDataType() != DataType.FLOAT64) {
        throw new IllegalStateException("Unexpected AIMNet2 energy shape or precision.");
      }
      collector.backward(energy);
      double energyEV = energy.toDoubleArray()[0];
      if (!Double.isFinite(energyEV)) {
        throw new ArithmeticException("AIMNet2 produced nonfinite energy.");
      }
      double[] coordinateGradient = inputs.coord().getGradient().toDoubleArray();
      double[] strainGradient = inputs.strain().getGradient().toDoubleArray();
      if (coordinateGradient.length != 3 * (nAtoms + 1) || strainGradient.length != 9) {
        throw new IllegalStateException("Unexpected AIMNet2 gradient shapes.");
      }
      // forces = -dE/dcoord; the dummy padding row is dropped.
      double[] forces = new double[coordinateCount];
      for (int i = 0; i < coordinateCount; i++) {
        forces[i] = -coordinateGradient[i];
      }
      forcesToGradient(forces, cachedGradient);
      for (int i = 0; i < 9; i++) {
        if (!Double.isFinite(strainGradient[i])) {
          throw new ArithmeticException("AIMNet2 produced a nonfinite virial.");
        }
        cachedVirial[i] = strainGradient[i] * EV_TO_KCAL_PER_MOL;
      }
      if (gradient != null) {
        System.arraycopy(cachedGradient, 0, gradient, 0, coordinateCount);
      }
      evaluatedCell = state;
      return energyEV * EV_TO_KCAL_PER_MOL;
    }
  }

  private PtNDArray neighbors(NDManager scope, PackedGraph graph) {
    return (PtNDArray) scope.create(graph.neighbors(), new Shape(nAtoms + 1, graph.width()));
  }

  private PtNDArray shifts(NDManager scope, PackedGraph graph) {
    return (PtNDArray) scope.create(graph.shifts(), new Shape(nAtoms + 1, graph.width(), 3));
  }

  /**
   * Negate the exported forces and convert eV/angstrom to kcal/mol/angstrom exactly once.
   */
  static void forcesToGradient(double[] forces, double[] gradient) {
    if (forces == null || gradient == null || forces.length != gradient.length) {
      throw new IllegalArgumentException("AIMNet2 force and gradient dimensions must match.");
    }
    for (int i = 0; i < forces.length; i++) {
      if (!Double.isFinite(forces[i])) {
        throw new ArithmeticException("AIMNet2 produced a nonfinite force.");
      }
      gradient[i] = -forces[i] * EV_TO_KCAL_PER_MOL;
    }
  }

  record PackedGraph(int width, int[] neighbors, int[] shifts) {
  }

  /**
   * Pack center/target edges without reversing their integer image shifts.
   */
  static PackedGraph packGraph(int nAtoms, long[] edges, double[] unitShifts) {
    if (nAtoms < 1 || edges == null || edges.length % 2 != 0 || unitShifts == null
        || unitShifts.length != 3 * (edges.length / 2)) {
      throw new IllegalArgumentException("Invalid AIMNet2 graph dimensions.");
    }
    int count = edges.length / 2;
    int[] rowCounts = new int[nAtoms];
    int width = 1;
    for (int e = 0; e < count; e++) {
      if (edges[e] < 0 || edges[e] >= nAtoms || edges[count + e] < 0
          || edges[count + e] >= nAtoms) {
        throw new IllegalArgumentException("AIMNet2 edge index is outside the atom array.");
      }
      width = Math.max(width, ++rowCounts[(int) edges[e]]);
    }
    int size = Math.multiplyExact(nAtoms + 1, width);
    int[] neighbors = new int[size];
    Arrays.fill(neighbors, nAtoms);
    int[] shifts = new int[Math.multiplyExact(size, 3)];
    Arrays.fill(rowCounts, 0);
    for (int e = 0; e < count; e++) {
      int center = (int) edges[e];
      int slot = center * width + rowCounts[center]++;
      neighbors[slot] = (int) edges[count + e];
      for (int axis = 0; axis < 3; axis++) {
        double shift = unitShifts[3 * e + axis];
        if (!Double.isFinite(shift) || shift != Math.rint(shift)
            || shift < Integer.MIN_VALUE || shift > Integer.MAX_VALUE) {
          throw new IllegalArgumentException("AIMNet2 image shifts must be finite int32 integers.");
        }
        shifts[3 * slot + axis] = (int) shift;
      }
    }
    return new PackedGraph(width, neighbors, shifts);
  }

  /**
   * Untruncated, directed nonself pairs for isolated Coulomb, also supplied for periodic inputs.
   */
  static PackedGraph allPairs(int nAtoms) {
    if (nAtoms < 1) {
      throw new IllegalArgumentException("AIMNet2 requires at least one atom.");
    }
    int width = Math.max(1, nAtoms - 1);
    int size = Math.multiplyExact(nAtoms + 1, width);
    int[] neighbors = new int[size];
    Arrays.fill(neighbors, nAtoms);
    for (int i = 0; i < nAtoms; i++) {
      int column = 0;
      for (int j = 0; j < nAtoms; j++) {
        if (i != j) {
          neighbors[i * width + column++] = j;
        }
      }
    }
    return new PackedGraph(width, neighbors, new int[Math.multiplyExact(size, 3)]);
  }
}
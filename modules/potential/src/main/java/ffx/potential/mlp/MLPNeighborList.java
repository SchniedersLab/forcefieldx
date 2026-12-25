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

import static java.lang.String.format;

import edu.rit.pj.ParallelTeam;
import ffx.crystal.Crystal;
import ffx.crystal.ReplicatesCrystal;
import ffx.potential.bonded.Atom;
import ffx.potential.nonbonded.NeighborList;
import java.util.Arrays;
import java.util.logging.Logger;

/**
 * Constructs pairwise neighbor graphs, periodic displacement shifts, unit cell offsets, and lattice
 * matrices required for Machine Learning Potential (e.g. AIMNet2, MACE, UMA) TorchScript models.
 * <p>
 * Supports aperiodic molecular systems and periodic P1 crystals, including small unit cells.
 * <p>
 * <b>Verlet-list reuse.</b> An instance is intended to live as long as its potential and be
 * rebuilt at every energy evaluation. Candidate pairs within {@code cutoff + skin} are discovered
 * once, sorted by (source, target, lattice shift), and then reused: at each call only the pair
 * distances (with the integer lattice image recorded at discovery time) are re-evaluated against the exact cutoff, which is O(pairs). The
 * candidate search is repeated only when
 * <ul>
 *   <li>any atom has moved more than {@code skin / 2} (raw Cartesian displacement, so wrapping an
 *   atom by a lattice vector also forces a rebuild),</li>
 *   <li>the unit cell parameters, atom count, periodicity or cutoff change.</li>
 * </ul>
 * The accepted edge set is therefore identical to that of a fresh search at the current
 * coordinates.
 * <p>
 * For periodic cells the candidate search reuses FFX's validated {@link NeighborList} (O(n)
 * spatial decomposition, parallel over CPU threads) in a private P1 {@link ReplicatesCrystal}. The
 * crystal, replicates crystal and neighbor list are created once and updated in place when the unit
 * cell changes. Call {@link #close()} to release the neighbor list's threads.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPNeighborList implements AutoCloseable {

  private static final Logger logger = Logger.getLogger(MLPNeighborList.class.getName());

  /**
   * Default neighbor cutoff radius in Angstroms (5.0 A).
   */
  public static final double DEFAULT_CUTOFF = 5.0;

  /**
   * Default Verlet skin in Angstroms. Candidate pairs are collected out to {@code cutoff + skin}.
   */
  public static final double DEFAULT_SKIN = 2.0;

  private double cutoff;
  private double cutoff2;
  private final double skin;
  private final int threads;

  // Directed edges within the cutoff at the most recent buildList call.
  private int numEdges;
  private int[] sourceIndices;
  private int[] targetIndices;
  private double[] shifts;
  private double[] unitShifts;
  private double[] distances2;

  // Directed candidate pairs within cutoff + skin, sorted by (source, target, lattice shift) so the
  // selected edges are emitted in that same deterministic order at every step.
  private int candidateCount;
  private int[] candidateSource;
  private int[] candidateTarget;
  private int[] candidateUnit;
  private double[] candidateShift;
  // Scratch half list collected during a search, expanded into the sorted directed list above.
  private int halfCount;
  private int[] halfSource;
  private int[] halfTarget;
  private int[] halfUnit;
  private boolean candidatesValid;
  private boolean candidatesPeriodic;
  private int candidateAtomCount;
  private double[] referenceCoordinates;
  private final double[] candidateCell = new double[6];
  private int rebuildCount;

  // Reused FFX periodic search machinery; created lazily and updated in place.
  private Crystal privateCell;
  private ReplicatesCrystal searchCell;
  private NeighborList search;
  private Atom[] searchAtoms;
  private int searchCount = -1;
  private double searchCandidateRadius;
  private int[][][] searchLists;
  private double[][] symmetryCoordinates;

  private final double[][] cell = new double[3][3];
  private final double[] minImage = new double[3];
  private final double[] tempShift = new double[3];
  private final double[] tempUnitShift = new double[3];

  /**
   * Constructs an MLPNeighborList with the default cutoff radius (5.0 A) and skin.
   */
  public MLPNeighborList() {
    this(DEFAULT_CUTOFF);
  }

  /**
   * Constructs an MLPNeighborList with the specified cutoff radius and the default skin.
   *
   * @param cutoff Neighbor cutoff radius in Angstroms.
   */
  public MLPNeighborList(double cutoff) {
    this(cutoff, DEFAULT_SKIN);
  }

  /**
   * Constructs an MLPNeighborList.
   *
   * @param cutoff Neighbor cutoff radius in Angstroms.
   * @param skin   Verlet skin in Angstroms; zero rebuilds the candidate search whenever any atom
   *               moves.
   */
  public MLPNeighborList(double cutoff, double skin) {
    this(cutoff, skin, ParallelTeam.getDefaultThreadCount());
  }

  /**
   * Constructs an MLPNeighborList.
   *
   * @param cutoff  Neighbor cutoff radius in Angstroms.
   * @param skin    Verlet skin in Angstroms; zero rebuilds the candidate search whenever any atom
   *                moves.
   * @param threads Number of CPU threads for the periodic candidate search.
   */
  public MLPNeighborList(double cutoff, double skin, int threads) {
    if (Double.isNaN(skin) || Double.isInfinite(skin) || skin < 0.0) {
      throw new IllegalArgumentException("Skin must be a nonnegative finite number: " + skin);
    }
    if (threads < 1) {
      throw new IllegalArgumentException("Thread count must be positive: " + threads);
    }
    setCutoff(cutoff);
    this.skin = skin;
    this.threads = threads;
    int initialCapacity = 256;
    this.sourceIndices = new int[initialCapacity];
    this.targetIndices = new int[initialCapacity];
    this.shifts = new double[initialCapacity * 3];
    this.unitShifts = new double[initialCapacity * 3];
    this.distances2 = new double[initialCapacity];
    this.candidateSource = new int[initialCapacity];
    this.candidateTarget = new int[initialCapacity];
    this.candidateUnit = new int[initialCapacity * 3];
    this.candidateShift = new double[initialCapacity * 3];
    this.halfSource = new int[initialCapacity];
    this.halfTarget = new int[initialCapacity];
    this.halfUnit = new int[initialCapacity * 3];
    this.numEdges = 0;
  }

  /**
   * Sets the cutoff radius for neighbor searching. Candidate pairs are rediscovered at the next
   * build.
   *
   * @param cutoff Neighbor cutoff radius in Angstroms.
   */
  public void setCutoff(double cutoff) {
    if (Double.isNaN(cutoff) || Double.isInfinite(cutoff) || cutoff <= 0.0) {
      throw new IllegalArgumentException("Cutoff radius must be a positive finite number: " + cutoff);
    }
    if (cutoff != this.cutoff) {
      candidatesValid = false;
    }
    this.cutoff = cutoff;
    this.cutoff2 = cutoff * cutoff;
  }

  /**
   * Returns the cutoff radius in Angstroms.
   *
   * @return Cutoff radius.
   */
  public double getCutoff() {
    return cutoff;
  }

  /**
   * Returns the Verlet skin in Angstroms.
   *
   * @return Skin.
   */
  public double getSkin() {
    return skin;
  }

  /**
   * Returns the number of directed edges in the current neighbor graph.
   *
   * @return Number of directed edges.
   */
  public int getNumEdges() {
    return numEdges;
  }

  /**
   * Returns how many times the candidate pair search has been performed (as opposed to reusing the
   * previous candidates).
   *
   * @return Candidate search count.
   */
  public int getRebuildCount() {
    return rebuildCount;
  }

  /**
   * Builds the MLP neighbor graph for an array of atoms.
   *
   * @param atoms   The atom array.
   * @param crystal The crystal definition, or {@code null} for aperiodic systems.
   */
  public void buildList(Atom[] atoms, Crystal crystal) {
    if (atoms == null || atoms.length == 0) {
      throw new IllegalArgumentException("Atom array must not be null or empty.");
    }
    int nAtoms = atoms.length;
    double[] coordinates = new double[nAtoms * 3];
    for (int i = 0; i < nAtoms; i++) {
      Atom atom = atoms[i];
      if (atom == null) {
        throw new IllegalArgumentException("Atom array must not contain null entries.");
      }
      int i3 = 3 * i;
      coordinates[i3] = atom.getX();
      coordinates[i3 + 1] = atom.getY();
      coordinates[i3 + 2] = atom.getZ();
    }
    buildList(atoms, coordinates, crystal);
  }

  /**
   * Builds the MLP neighbor graph for atomic Cartesian coordinates.
   *
   * @param atoms       All model atoms, in tensor order; their stored coordinates are not used.
   * @param coordinates Cartesian coordinates array (length {@code 3 * atoms.length}) in Angstroms.
   * @param crystal     The crystal definition, or {@code null} for aperiodic systems.
   */
  public void buildList(Atom[] atoms, double[] coordinates, Crystal crystal) {
    numEdges = 0;
    if (atoms == null || atoms.length == 0) {
      throw new IllegalArgumentException("Atom array must not be null or empty.");
    }
    int nAtoms = atoms.length;
    for (Atom atom : atoms) {
      if (atom == null) {
        throw new IllegalArgumentException("Atom array must not contain null entries.");
      }
    }
    if (coordinates == null || coordinates.length != 3 * nAtoms) {
      throw new IllegalArgumentException("Coordinates array length must equal 3 * nAtoms.");
    }
    for (int i = 0; i < 3 * nAtoms; i++) {
      double c = coordinates[i];
      if (Double.isNaN(c) || Double.isInfinite(c)) {
        throw new IllegalArgumentException("Coordinate at index " + i + " is invalid (NaN or Infinite): " + c);
      }
    }

    // Validate the original unit cell, not a caller's replicated search cell.
    if (crystal != null) {
      crystal = crystal.getUnitCell();
    }
    validateSpaceGroup(crystal);
    boolean periodic = (crystal != null && !crystal.aperiodic());

    if (periodic) {
      for (int i = 0; i < 3; i++) {
        System.arraycopy(crystal.Ai[i], 0, cell[i], 0, 3);
      }
    } else {
      for (int i = 0; i < 3; i++) {
        Arrays.fill(cell[i], 0.0);
      }
    }

    if (needsCandidateSearch(nAtoms, coordinates, periodic, crystal)) {
      candidatesValid = false;
      candidateCount = 0;
      halfCount = 0;
      if (periodic) {
        buildPeriodicCandidates(atoms, coordinates, crystal);
      } else {
        buildAperiodicCandidates(nAtoms, coordinates);
      }
      expandAndSortCandidates(nAtoms, periodic ? privateCell : null);
      candidateAtomCount = nAtoms;
      candidatesPeriodic = periodic;
      if (periodic) {
        candidateCell[0] = crystal.a;
        candidateCell[1] = crystal.b;
        candidateCell[2] = crystal.c;
        candidateCell[3] = crystal.alpha;
        candidateCell[4] = crystal.beta;
        candidateCell[5] = crystal.gamma;
      }
      if (referenceCoordinates == null || referenceCoordinates.length != coordinates.length) {
        referenceCoordinates = new double[coordinates.length];
      }
      System.arraycopy(coordinates, 0, referenceCoordinates, 0, coordinates.length);
      candidatesValid = true;
      rebuildCount++;
    }
    selectEdges(coordinates);
  }

  /**
   * Fill this list with the edges of {@code parent} that lie within this list's (smaller or equal)
   * cutoff. This avoids a second candidate search when several graphs of different range are
   * needed for the same coordinates (for example AIMNet2's 5 A and 15 A graphs).
   *
   * @param parent A list already built at the current coordinates with cutoff at least this cutoff.
   */
  public void filterFrom(MLPNeighborList parent) {
    if (parent.cutoff < cutoff) {
      throw new IllegalArgumentException(
          "Parent cutoff " + parent.cutoff + " is smaller than this cutoff " + cutoff + '.');
    }
    numEdges = 0;
    for (int i = 0; i < 3; i++) {
      System.arraycopy(parent.cell[i], 0, cell[i], 0, 3);
    }
    for (int e = 0; e < parent.numEdges; e++) {
      if (parent.distances2[e] < cutoff2) {
        int e3 = 3 * e;
        addEdge(parent.sourceIndices[e], parent.targetIndices[e], parent.distances2[e],
            parent.shifts[e3], parent.shifts[e3 + 1], parent.shifts[e3 + 2],
            parent.unitShifts[e3], parent.unitShifts[e3 + 1], parent.unitShifts[e3 + 2]);
      }
    }
  }

  private boolean needsCandidateSearch(int nAtoms, double[] coordinates, boolean periodic,
                                       Crystal unitCell) {
    if (!candidatesValid || nAtoms != candidateAtomCount || periodic != candidatesPeriodic) {
      return true;
    }
    if (periodic && (candidateCell[0] != unitCell.a || candidateCell[1] != unitCell.b
        || candidateCell[2] != unitCell.c || candidateCell[3] != unitCell.alpha
        || candidateCell[4] != unitCell.beta || candidateCell[5] != unitCell.gamma)) {
      return true;
    }
    // Raw (not minimum-image) displacement: stored lattice shifts are only valid for continuous
    // coordinates, so wrapping an atom into the cell must trigger a new search.
    double limit2 = 0.25 * skin * skin;
    for (int i = 0; i < nAtoms; i++) {
      int i3 = 3 * i;
      double dx = coordinates[i3] - referenceCoordinates[i3];
      double dy = coordinates[i3 + 1] - referenceCoordinates[i3 + 1];
      double dz = coordinates[i3 + 2] - referenceCoordinates[i3 + 2];
      if (dx * dx + dy * dy + dz * dz > limit2) {
        return true;
      }
    }
    return false;
  }

  /**
   * Re-evaluate candidate pair distances at the current coordinates and keep those inside the
   * cutoff. Candidates are directed and sorted, so the edges come out sorted.
   */
  private void selectEdges(double[] coordinates) {
    for (int c = 0; c < candidateCount; c++) {
      int i = candidateSource[c];
      int j = candidateTarget[c];
      int c3 = 3 * c;
      double sx = candidateShift[c3];
      double sy = candidateShift[c3 + 1];
      double sz = candidateShift[c3 + 2];
      double dx = coordinates[3 * j] - coordinates[3 * i] + sx;
      double dy = coordinates[3 * j + 1] - coordinates[3 * i + 1] + sy;
      double dz = coordinates[3 * j + 2] - coordinates[3 * i + 2] + sz;
      double d2 = dx * dx + dy * dy + dz * dz;
      if (d2 < cutoff2) {
        addEdge(i, j, d2, sx, sy, sz, candidateUnit[c3], candidateUnit[c3 + 1], candidateUnit[c3 + 2]);
      }
    }
  }

  /**
   * Expand the collected half list (each entry stands for i->j and j->i; a self image i->i is
   * already its own mirror's partner, so it is expanded to itself only) into directed candidates
   * sorted by (source, target, a, b, c).
   *
   * @param unitCell Cell used to convert lattice shifts to Cartesian, or null if aperiodic.
   */
  private void expandAndSortCandidates(int nAtoms, Crystal unitCell) {
    int directed = 0;
    boolean packable = nAtoms < (1 << 20);
    for (int h = 0; h < halfCount; h++) {
      directed += halfSource[h] == halfTarget[h] ? 1 : 2;
      for (int k = 0; k < 3; k++) {
        int shift = halfUnit[3 * h + k];
        packable &= shift > -127 && shift < 127;
      }
    }
    if (candidateSource.length < directed) {
      int capacity = Math.max(directed, 2 * candidateSource.length);
      candidateSource = new int[capacity];
      candidateTarget = new int[capacity];
      candidateUnit = new int[3 * capacity];
      candidateShift = new double[3 * capacity];
    }
    candidateCount = directed;

    if (packable) {
      // Pack (source:20, target:20, a:8, b:8, c:8) so a primitive sort gives the edge order.
      long[] keys = new long[directed];
      int d = 0;
      for (int h = 0; h < halfCount; h++) {
        int i = halfSource[h];
        int j = halfTarget[h];
        int a = halfUnit[3 * h];
        int b = halfUnit[3 * h + 1];
        int c = halfUnit[3 * h + 2];
        keys[d++] = packKey(i, j, a, b, c);
        if (i != j) {
          keys[d++] = packKey(j, i, -a, -b, -c);
        }
      }
      Arrays.sort(keys);
      for (int e = 0; e < directed; e++) {
        long key = keys[e];
        candidateSource[e] = (int) (key >>> 44);
        candidateTarget[e] = (int) ((key >>> 24) & 0xFFFFF);
        candidateUnit[3 * e] = (int) ((key >>> 16) & 0xFF) - 128;
        candidateUnit[3 * e + 1] = (int) ((key >>> 8) & 0xFF) - 128;
        candidateUnit[3 * e + 2] = (int) (key & 0xFF) - 128;
      }
    } else {
      // Very large systems or shifts: general (slower) comparator sort.
      int d = 0;
      for (int h = 0; h < halfCount; h++) {
        int i = halfSource[h];
        int j = halfTarget[h];
        setDirected(d++, i, j, halfUnit[3 * h], halfUnit[3 * h + 1], halfUnit[3 * h + 2]);
        if (i != j) {
          setDirected(d++, j, i, -halfUnit[3 * h], -halfUnit[3 * h + 1], -halfUnit[3 * h + 2]);
        }
      }
      Integer[] order = new Integer[directed];
      for (int e = 0; e < directed; e++) {
        order[e] = e;
      }
      Arrays.sort(order, (x, y) -> {
        int r = Integer.compare(candidateSource[x], candidateSource[y]);
        for (int k = 0; r == 0 && k < 4; k++) {
          r = k == 0 ? Integer.compare(candidateTarget[x], candidateTarget[y])
              : Integer.compare(candidateUnit[3 * x + k - 1], candidateUnit[3 * y + k - 1]);
        }
        return r;
      });
      int[] source = new int[directed];
      int[] target = new int[directed];
      int[] unit = new int[3 * directed];
      for (int e = 0; e < directed; e++) {
        int from = order[e];
        source[e] = candidateSource[from];
        target[e] = candidateTarget[from];
        System.arraycopy(candidateUnit, 3 * from, unit, 3 * e, 3);
      }
      System.arraycopy(source, 0, candidateSource, 0, directed);
      System.arraycopy(target, 0, candidateTarget, 0, directed);
      System.arraycopy(unit, 0, candidateUnit, 0, 3 * directed);
    }

    // Cartesian lattice shifts follow from the integer shifts (exactly negated for mirror edges).
    for (int e = 0; e < directed; e++) {
      int e3 = 3 * e;
      if (unitCell == null) {
        candidateShift[e3] = candidateShift[e3 + 1] = candidateShift[e3 + 2] = 0.0;
      } else {
        tempUnitShift[0] = candidateUnit[e3];
        tempUnitShift[1] = candidateUnit[e3 + 1];
        tempUnitShift[2] = candidateUnit[e3 + 2];
        unitCell.toCartesianCoordinates(tempUnitShift, tempShift);
        candidateShift[e3] = tempShift[0];
        candidateShift[e3 + 1] = tempShift[1];
        candidateShift[e3 + 2] = tempShift[2];
      }
    }
  }

  private static long packKey(int source, int target, int a, int b, int c) {
    return ((long) source << 44) | ((long) target << 24) | ((long) (a + 128) << 16)
        | ((long) (b + 128) << 8) | (long) (c + 128);
  }

  private void setDirected(int e, int source, int target, int a, int b, int c) {
    candidateSource[e] = source;
    candidateTarget[e] = target;
    candidateUnit[3 * e] = a;
    candidateUnit[3 * e + 1] = b;
    candidateUnit[3 * e + 2] = c;
  }

  private void buildAperiodicCandidates(int nAtoms, double[] coordinates) {
    double candidateRadius = cutoff + skin;
    double candidateRadius2 = candidateRadius * candidateRadius;
    for (int i = 0; i < nAtoms; i++) {
      int i3 = 3 * i;
      for (int j = i + 1; j < nAtoms; j++) {
        int j3 = 3 * j;
        double dx = coordinates[j3] - coordinates[i3];
        double dy = coordinates[j3 + 1] - coordinates[i3 + 1];
        double dz = coordinates[j3 + 2] - coordinates[i3 + 2];
        if (dx * dx + dy * dy + dz * dz < candidateRadius2) {
          addCandidate(i, j, 0, 0, 0);
        }
      }
    }
  }

  /**
   * Validates that a crystal uses P1 symmetry, logging a severe diagnostic for unsupported groups.
   *
   * @param crystal Crystal definition, or {@code null} for an aperiodic system.
   */
  public static void validateSpaceGroup(Crystal crystal) {
    if (crystal != null) {
      Crystal unitCell = crystal.getUnitCell();
      if (unitCell.spaceGroup.number != 1) {
        String message = format("MLP models support only P1 space group. Found: %s (#%d).",
            unitCell.spaceGroup.pdbName, unitCell.spaceGroup.number);
        logger.severe(" " + message);
        throw new IllegalArgumentException(message);
      }
    }
  }

  /**
   * Create or update the private P1 search cell and FFX {@link NeighborList} for the current unit
   * cell. Existing objects are updated in place when only the cell parameters changed.
   */
  private void prepareSearch(Atom[] atoms, Crystal unitCell) {
    // A roundoff allowance is only for candidate discovery, never for final edge acceptance.
    double candidateRadius = cutoff + 1.0e-8 * Math.max(1.0, cutoff) + skin;
    int nAtoms = atoms.length;
    boolean recreate = search == null || searchCount != nAtoms
        || searchCandidateRadius != candidateRadius;
    if (recreate) {
      releaseSearch();
      privateCell = new Crystal(unitCell.a, unitCell.b, unitCell.c,
          unitCell.alpha, unitCell.beta, unitCell.gamma, "P1");
      searchCell = (ReplicatesCrystal) ReplicatesCrystal.replicatesCrystalFactory(
          privateCell, 2.0 * Math.nextUp(candidateRadius));
      // Pure P1 translations have no special positions, even for very short lattice vectors.
      searchCell.setSpecialPositionCutoff(0.0);
      ParallelTeam team = new ParallelTeam(threads);
      try {
        // The neighbor list creates and owns its own team of the same size.
        search = new NeighborList(searchCell, atoms, cutoff + 1.0e-8 * Math.max(1.0, cutoff), skin, team);
      } finally {
        shutdownTeam(team);
      }
      search.setIntermolecular(true);
      searchAtoms = atoms;
      searchCount = nAtoms;
      searchCandidateRadius = candidateRadius;
      searchLists = null;
      symmetryCoordinates = null;
    } else {
      boolean cellChanged = privateCell.a != unitCell.a || privateCell.b != unitCell.b
          || privateCell.c != unitCell.c || privateCell.alpha != unitCell.alpha
          || privateCell.beta != unitCell.beta || privateCell.gamma != unitCell.gamma;
      if (cellChanged) {
        if (!searchCell.changeUnitCellParameters(unitCell.a, unitCell.b, unitCell.c,
            unitCell.alpha, unitCell.beta, unitCell.gamma)) {
          throw new IllegalStateException("Unable to update the MLP search cell for the new unit cell.");
        }
        search.setCrystal(searchCell);
        symmetryCoordinates = null;
        searchLists = null;
      }
      if (searchAtoms != atoms) {
        search.setAtoms(atoms);
        searchAtoms = atoms;
      }
    }
    if (!(searchCell.interfacialRadiusA > candidateRadius)
        || !(searchCell.interfacialRadiusB > candidateRadius)
        || !(searchCell.interfacialRadiusC > candidateRadius)) {
      throw new IllegalStateException("Replicated MLP search cell does not safely contain the candidate radius.");
    }
  }

  private void buildPeriodicCandidates(Atom[] atoms, double[] coordinates, Crystal crystal) {
    prepareSearch(atoms, crystal);
    int nSymm = searchCell.spaceGroup.symOps.size();
    int nAtoms = atoms.length;
    if (symmetryCoordinates == null || symmetryCoordinates.length != nSymm
        || symmetryCoordinates[0].length != coordinates.length) {
      symmetryCoordinates = new double[nSymm][coordinates.length];
    }
    if (searchLists == null || searchLists.length != nSymm || searchLists[0].length != nAtoms) {
      searchLists = new int[nSymm][nAtoms][];
    }
    System.arraycopy(coordinates, 0, symmetryCoordinates[0], 0, coordinates.length);
    for (int s = 1; s < nSymm; s++) {
      searchCell.applySymOp(coordinates, symmetryCoordinates[s], searchCell.spaceGroup.symOps.get(s));
    }
    // Fresh null rows make incomplete builds detectable; NeighborList itself logs build exceptions.
    for (int[][] rows : searchLists) {
      Arrays.fill(rows, null);
    }
    search.buildList(symmetryCoordinates, searchLists, null, true, false);

    // Only pairs strictly inside cutoff + skin are candidates, in the original unit-cell basis.
    double candidateRadius = cutoff + skin;
    double candidateRadius2 = candidateRadius * candidateRadius;
    // Candidate list ordering is deterministic: symmetry operator, then atom, then FFX list order.
    for (int s = 0; s < nSymm; s++) {
      for (int i = 0; i < nAtoms; i++) {
        if (searchLists[s][i] == null) {
          throw new IllegalStateException("Incomplete MLP candidate neighbor list.");
        }
        for (int j : searchLists[s][i]) {
          if (j < 0 || j >= nAtoms) {
            throw new IllegalStateException("Invalid MLP candidate neighbor index: " + j);
          }
          for (int k = 0; k < 3; k++) {
            minImage[k] = symmetryCoordinates[s][3 * j + k] - coordinates[3 * i + k];
          }
          searchCell.image(minImage);
          for (int k = 0; k < 3; k++) {
            tempShift[k] = minImage[k] - (coordinates[3 * j + k] - coordinates[3 * i + k]);
          }
          privateCell.toFractionalCoordinates(tempShift, tempUnitShift);
          int a = integerShift(tempUnitShift[0]);
          int b = integerShift(tempUnitShift[1]);
          int c = integerShift(tempUnitShift[2]);
          if (i == j && a == 0 && b == 0 && c == 0) {
            continue;
          }
          tempUnitShift[0] = a;
          tempUnitShift[1] = b;
          tempUnitShift[2] = c;
          privateCell.toCartesianCoordinates(tempUnitShift, tempShift);
          double distance2 = 0.0;
          for (int k = 0; k < 3; k++) {
            double d = coordinates[3 * j + k] - coordinates[3 * i + k] + tempShift[k];
            distance2 += d * d;
          }
          if (distance2 < candidateRadius2) {
            addCandidate(i, j, a, b, c);
          }
        }
      }
    }
  }

  private static int integerShift(double value) {
    long integer = Math.round(value);
    if (!Double.isFinite(value) || Math.abs(value - integer) > 1.0e-6
        || integer < Integer.MIN_VALUE || integer > Integer.MAX_VALUE) {
      throw new IllegalArgumentException("Cannot recover an integer MLP lattice shift: " + value);
    }
    return (int) integer;
  }

  private static void shutdownTeam(ParallelTeam team) {
    try {
      team.shutdown();
    } catch (Exception e) {
      throw new IllegalStateException("Unable to shut down MLP search setup team.", e);
    }
  }

  private void releaseSearch() {
    NeighborList previous = search;
    search = null;
    searchCount = -1;
    searchAtoms = null;
    searchLists = null;
    symmetryCoordinates = null;
    privateCell = null;
    searchCell = null;
    if (previous != null) {
      try {
        previous.destroy();
      } catch (Exception e) {
        throw new IllegalStateException("Unable to shut down MLP neighbor search.", e);
      }
    }
  }

  /**
   * Release the threads of the underlying FFX neighbor list. The instance can be reused; the
   * search machinery is recreated on demand.
   */
  @Override
  public void close() {
    candidatesValid = false;
    releaseSearch();
  }

  private void addCandidate(int src, int dst, int a, int b, int c) {
    if (halfCount >= halfSource.length) {
      int newCapacity = halfSource.length * 2;
      halfSource = Arrays.copyOf(halfSource, newCapacity);
      halfTarget = Arrays.copyOf(halfTarget, newCapacity);
      halfUnit = Arrays.copyOf(halfUnit, newCapacity * 3);
    }
    halfSource[halfCount] = src;
    halfTarget[halfCount] = dst;
    int h3 = 3 * halfCount;
    halfUnit[h3] = a;
    halfUnit[h3 + 1] = b;
    halfUnit[h3 + 2] = c;
    halfCount++;
  }

  private void addEdge(int src, int dst, double d2, double sx, double sy, double sz,
                       double nx, double ny, double nz) {
    if (numEdges >= sourceIndices.length) {
      int newCapacity = sourceIndices.length * 2;
      sourceIndices = Arrays.copyOf(sourceIndices, newCapacity);
      targetIndices = Arrays.copyOf(targetIndices, newCapacity);
      distances2 = Arrays.copyOf(distances2, newCapacity);
      shifts = Arrays.copyOf(shifts, newCapacity * 3);
      unitShifts = Arrays.copyOf(unitShifts, newCapacity * 3);
    }

    sourceIndices[numEdges] = src;
    targetIndices[numEdges] = dst;
    distances2[numEdges] = d2;

    int edge3 = 3 * numEdges;
    shifts[edge3] = sx;
    shifts[edge3 + 1] = sy;
    shifts[edge3 + 2] = sz;

    unitShifts[edge3] = nx;
    unitShifts[edge3 + 1] = ny;
    unitShifts[edge3 + 2] = nz;

    numEdges++;
  }

  /**
   * Returns the flattened edge indices array of shape {@code [2 * numEdges]}, formatted as row-major
   * for tensor shape {@code [2, numEdges]}. The first {@code numEdges} elements correspond to source
   * indices (row 0), and the remaining {@code numEdges} elements correspond to target indices (row 1).
   *
   * @return Flattened edge index array.
   */
  public long[] getEdgeIndex() {
    long[] edgeIndex = new long[2 * numEdges];
    for (int e = 0; e < numEdges; e++) {
      edgeIndex[e] = sourceIndices[e];
      edgeIndex[numEdges + e] = targetIndices[e];
    }
    return edgeIndex;
  }

  /**
   * Returns Cartesian displacement shifts array of shape {@code [numEdges, 3]} in Angstroms.
   *
   * @return Flattened Cartesian shifts array of length {@code 3 * numEdges}.
   */
  public double[] getShifts() {
    return Arrays.copyOf(shifts, 3 * numEdges);
  }

  /**
   * Returns Cartesian displacement shifts as a float array of shape {@code [numEdges, 3]} in Angstroms.
   *
   * @return Flattened Cartesian shifts float array of length {@code 3 * numEdges}.
   */
  public float[] getShiftsFloat() {
    int len = 3 * numEdges;
    float[] shiftsFloat = new float[len];
    for (int i = 0; i < len; i++) {
      shiftsFloat[i] = (float) shifts[i];
    }
    return shiftsFloat;
  }

  /**
   * Returns unit cell integer coordinate shifts array of shape {@code [numEdges, 3]}.
   *
   * @return Flattened unit shifts array of length {@code 3 * numEdges}.
   */
  public double[] getUnitShifts() {
    return Arrays.copyOf(unitShifts, 3 * numEdges);
  }

  /**
   * Returns unit cell integer coordinate shifts as a float array of shape {@code [numEdges, 3]}.
   *
   * @return Flattened unit shifts float array of length {@code 3 * numEdges}.
   */
  public float[] getUnitShiftsFloat() {
    int len = 3 * numEdges;
    float[] unitShiftsFloat = new float[len];
    for (int i = 0; i < len; i++) {
      unitShiftsFloat[i] = (float) unitShifts[i];
    }
    return unitShiftsFloat;
  }

  /**
   * Returns the 3x3 unit cell lattice matrix in Angstroms.
   *
   * @return 3x3 array containing lattice basis vectors as rows.
   */
  public double[][] getCell() {
    double[][] copy = new double[3][3];
    for (int i = 0; i < 3; i++) {
      System.arraycopy(cell[i], 0, copy[i], 0, 3);
    }
    return copy;
  }

  /**
   * Returns the 3x3 unit cell lattice matrix in Angstroms as floats.
   *
   * @return 3x3 float array containing lattice basis vectors as rows.
   */
  public float[][] getCellFloat() {
    float[][] copy = new float[3][3];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        copy[i][j] = (float) cell[i][j];
      }
    }
    return copy;
  }
}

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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ai.djl.ndarray.types.DataType;
import com.fasterxml.jackson.databind.JsonNode;
import ffx.crystal.Crystal;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.AtomType;
import ffx.potential.utils.PotentialTest;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.Assume;
import org.junit.Test;

/**
 * Unit tests for {@link UMAForce} (energy-only export, float64 Java interface).
 * <p>
 * Model-dependent tests use whichever of the four exported artifacts exist in {@code mlp/}
 * (OMC and OMOL-ft-d4rev, each {@code _mixed} and {@code _f64}) and silently skip the rest, so the
 * class passes on machines without the multi-GB weights. Accuracy against the native FAIR-Chem
 * calculator is checked in {@link UMAPeriodicTest}; this class covers construction, metadata,
 * repeatability and the virial. Mixed artifacts sum float32 terms in a thread-dependent order, so
 * repeated evaluations agree only to about 1e-7 eV and the tolerances here are deliberately loose.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class UMAForceTest extends PotentialTest {

  private static final double[] COORDINATES = {
      0.0, 0.0, 0.0,
      0.757, 0.586, 0.0,
      -0.757, 0.586, 0.0
  };
  private static final String OMC_MIXED = "UMA-S-OMC-1p2p1_mixed.pt";
  private static final String OMC_F64 = "UMA-S-OMC-1p2p1_f64.pt";
  private static final String OMOL_MIXED = "UMA-S-OMOL-1p2p1-ft-d4rev_mixed.pt";
  private static final String OMOL_F64 = "UMA-S-OMOL-1p2p1-ft-d4rev_f64.pt";

  @Test
  public void testNullSpeciesAndMissingPath() {
    assertThrows(IllegalArgumentException.class, () -> new UMAForce(null));
    assertThrows(IllegalArgumentException.class, () -> new UMAForce(new Atom[0]));
    assertThrows(IllegalArgumentException.class, () -> new UMAForce(new Atom[]{null}));
    assertThrows(IllegalArgumentException.class, () -> new UMAForce(referenceAtoms(), null, null, 6.0));
    assertThrows(IllegalArgumentException.class, () -> new UMAForce(
        referenceAtoms(), null, Path.of("missing-uma-model.pt"), 6.0));
    assertThrows(IllegalArgumentException.class, () -> new UMAForce(
        referenceAtoms(), null, Path.of("missing-uma-model.pt"), -1.0));
  }

  @Test
  public void testConstantsAndModelDefaults() {
    assertEquals(OMC_MIXED, UMAForce.DEFAULT_MODEL_NAME);
    assertEquals(23.06054783061903, UMAForce.EV_TO_KCAL_PER_MOL, 1.0e-9);
    long[] swapped = UMAForce.swapEdgeIndexRows(new long[]{0L, 1L, 2L, 1L, 0L, 2L}, 3);
    assertArrayEquals(new long[]{1L, 0L, 2L, 0L, 1L, 2L}, swapped);
  }

  /**
   * The task, charge and spin are baked into each artifact at export time (OMC: spin 0, OMOL: spin 1,
   * charge 0 for both) and must be exposed from the embedded metadata, not from run-time settings.
   */
  @Test
  public void testMetadataDefinesTaskChargeSpinAndCutoff() {
    for (String name : new String[]{OMC_MIXED, OMC_F64, OMOL_MIXED, OMOL_F64}) {
      Path path = UMAForce.getTorchScriptPath(name);
      if (!Files.isRegularFile(path)) {
        continue;
      }
      boolean omol = name.contains("OMOL");
      try (UMAForce uma = new UMAForce(referenceAtoms(), null, path)) {
        assertEquals("UMA", uma.getModelName());
        assertEquals(omol ? "omol" : "omc", uma.getTask());
        assertEquals(0, uma.getFixedCharge());
        assertEquals(omol ? 1 : 0, uma.getFixedSpin());
        assertEquals(6.0, uma.getCutoff(), 0.0);
        assertEquals(DataType.FLOAT64, uma.getDataType());
      }
    }
  }

  /**
   * Energies, gradients and the virial are finite and consistent for every available artifact. For an
   * isolated system the strain derivative must equal sym(sum_i x_i (x) dE/dx_i); this identity does not
   * hold for periodic cells, so it is only asserted there for {@code crystal == null}.
   */
  @Test
  public void testModelExecutionAndVirialIdentity() {
    for (String name : new String[]{OMC_MIXED, OMC_F64, OMOL_MIXED, OMOL_F64}) {
      Path path = UMAForce.getTorchScriptPath(name);
      if (!Files.isRegularFile(path)) {
        continue;
      }
      JsonNode metadata = UMAForce.readMetadataNode(path);
      double tolerance = UMAReferenceMetadata.virialToleranceEv(metadata) * UMAForce.EV_TO_KCAL_PER_MOL;
      for (Crystal crystal : new Crystal[]{null, new Crystal(20.0, 20.0, 20.0, 90.0, 90.0, 90.0, "P1")}) {
        try (UMAForce uma = new UMAForce(referenceAtoms(), crystal, path)) {
          double[] gradient = new double[9];
          double energy = uma.energyAndGradient(COORDINATES, gradient);
          assertTrue(name + " energy must be finite", Double.isFinite(energy));
          // The mixed profile sums float32 contributions in a thread-dependent order (about 1e-7 eV).
          assertEquals(name + " energy-only consistency", energy, uma.energy(COORDINATES), 1.0e-4);
          double[][] virial = uma.getVirial();
          double[] flat = uma.getVirial1D();
          assertEquals(9, flat.length);
          for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
              assertEquals(virial[a][b], flat[3 * a + b], 0.0);
              if (crystal == null) {
                // Isolated: the strain derivative is sym(sum_i x_i (x) dE/dx_i).
                double expected = 0.0;
                for (int i = 0; i < 3; i++) {
                  expected += 0.5 * (COORDINATES[3 * i + a] * gradient[3 * i + b]
                      + COORDINATES[3 * i + b] * gradient[3 * i + a]);
                }
                assertEquals(name + " virial identity [" + a + "][" + b + "]", expected, virial[a][b],
                    tolerance);
              }
            }
          }
        }
      }
    }
  }

  /**
   * Repeated evaluation, input validation and close/reopen cycles give the same answer (within the
   * mixed-profile summation noise) and a closed evaluator rejects further use.
   */
  @Test
  public void testRepeatedEvaluationCloseAndReopen() {
    Path path = UMAForce.getTorchScriptPath(OMC_MIXED);
    Assume.assumeTrue("Optional UMA artifact is missing: " + path, Files.isRegularFile(path));
    double[] reference = null;
    for (int cycle = 0; cycle < 2; cycle++) {
      UMAForce uma = new UMAForce(referenceAtoms(), null, path);
      try (uma) {
        double[] gradient = new double[9];
        double energy = uma.energyAndGradient(COORDINATES, gradient);
        if (reference == null) {
          reference = new double[10];
          reference[0] = energy;
          System.arraycopy(gradient, 0, reference, 1, 9);
        } else {
          assertEquals(reference[0], energy, 1.0e-4);
          for (int i = 0; i < 9; i++) {
            assertEquals(reference[1 + i], gradient[i], 1.0e-3);
          }
        }
        assertThrows(IllegalArgumentException.class, () -> uma.energy(new double[2]));
        assertThrows(IllegalArgumentException.class, () -> uma.energy(null));
        double[] bad = COORDINATES.clone();
        bad[0] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> uma.energy(bad));
      }
      uma.close();
      assertThrows(IllegalStateException.class, () -> uma.energy(COORDINATES));
    }
  }

  /**
   * Atoms farther apart than the cutoff produce an empty edge list. The exported graph pads that case
   * itself (a fake edge beyond the cutoff), so Java passes the empty list as is; isolated atoms feel no force.
   */
  @Test
  public void testAtomsWithoutNeighborsEvaluateWithoutDummyEdges() {
    Path path = UMAForce.getTorchScriptPath(OMC_MIXED);
    Assume.assumeTrue("Optional UMA artifact is missing: " + path, Files.isRegularFile(path));
    Atom[] atoms = referenceAtoms();
    double[] far = {0.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 100.0, 0.0};
    try (UMAForce uma = new UMAForce(atoms, null, path)) {
      double[] gradient = new double[9];
      double energy = uma.energyAndGradient(far, gradient);
      assertTrue(Double.isFinite(energy));
      for (double component : gradient) {
        assertEquals("Isolated atoms feel no force", 0.0, component, 1.0e-6);
      }
    }
  }

  /**
   * The float32-network (mixed) and float64 exports of the same task agree to the mixed-profile budget.
   */
  @Test
  public void testMixedAndF64AgreeForTheSameTask() {
    Path mixed = UMAForce.getTorchScriptPath(OMC_MIXED);
    Path f64 = UMAForce.getTorchScriptPath(OMC_F64);
    Assume.assumeTrue("Both OMC artifacts are required", Files.isRegularFile(mixed) && Files.isRegularFile(f64));
    double[] gradientMixed = new double[9];
    double[] gradientF64 = new double[9];
    double energyMixed;
    double energyF64;
    try (UMAForce uma = new UMAForce(referenceAtoms(), null, mixed)) {
      energyMixed = uma.energyAndGradient(COORDINATES, gradientMixed);
    }
    try (UMAForce uma = new UMAForce(referenceAtoms(), null, f64)) {
      energyF64 = uma.energyAndGradient(COORDINATES, gradientF64);
    }
    assertEquals(energyF64, energyMixed, 3 * 1.0e-6 * UMAForce.EV_TO_KCAL_PER_MOL);
    for (int i = 0; i < 9; i++) {
      assertEquals(gradientF64[i], gradientMixed[i], 3.0e-4 * UMAForce.EV_TO_KCAL_PER_MOL);
    }
  }

  private static Atom[] referenceAtoms() {
    int[] species = {8, 1, 1};
    Atom[] atoms = new Atom[species.length];
    for (int i = 0; i < atoms.length; i++) {
      AtomType type = new AtomType(i + 1, i + 1, "X", "UMA test atom", species[i], 1.0, 0);
      atoms[i] = new Atom(i + 1, "X", type, new double[3]);
    }
    return atoms;
  }
}

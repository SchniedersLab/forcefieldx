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

import ai.djl.engine.Engine;
import ai.djl.ndarray.types.DataType;
import ai.djl.pytorch.jni.JniUtils;
import com.fasterxml.jackson.databind.JsonNode;
import ffx.crystal.Crystal;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.ForceField;
import ffx.potential.parsers.ForceFieldFilter;
import ffx.potential.parsers.XYZFilter;
import ffx.utilities.Keyword;

import java.io.File;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Properties;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;

import ffx.potential.utils.PotentialTest;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Assume;
import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * CPU analytical-force proof against the independently generated Python fixture.
 * <p>
 * The reference ({@code mace_water_reference.properties}, from {@code validate_mace_water.py}) comes
 * from the native float64 MACE checkpoint, not from an export. Tolerances follow the artifact's
 * precision profile through {@link MACEReferenceMetadata}. Tests skip when the artifact is missing.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MACEForceTest extends PotentialTest {

  private static final Properties REFERENCE = loadReference();
  private static final Atom[] WATER_ATOMS = loadWaterAtoms();
  private static final double[] COORDINATES = waterCoordinates();
  private static final double[] FORCES = referenceArray("forces.ev_per_angstrom");
  private static final double CUTOFF = Double.parseDouble(REFERENCE.getProperty("model.cutoff"));

  @Test
  public void testWaterFixtureMatchesReference() {
    int[] species = Arrays.stream(REFERENCE.getProperty("species").split(","))
        .mapToInt(Integer::parseInt).toArray();
    double[] coordinates = referenceArray("coordinates");
    assertEquals("Water atom count", species.length, WATER_ATOMS.length);
    assertEquals("Water coordinate count", coordinates.length, COORDINATES.length);
    for (int i = 0; i < species.length; i++) {
      assertEquals("Water species " + i, species[i], WATER_ATOMS[i].getAtomicNumber());
    }
    for (int i = 0; i < coordinates.length; i++) {
      assertEquals("Water coordinate " + i, coordinates[i], COORDINATES[i], 0.0);
    }
  }

  @Test
  public void testWaterEnergyAndGradients() throws Exception {
    Path model = referenceModel();
    MACEReferenceMetadata.assertReferenceCompatible(model, REFERENCE);
    try (MACEForce mace = new MACEForce(referenceAtoms(), null, model, CUTOFF)) {
      double[] gradient = new double[COORDINATES.length];
      boolean originalGradMode = JniUtils.isGradMode();
      try {
        for (boolean mode : new boolean[]{false, true}) {
          JniUtils.setGradMode(mode);
          double energy = mace.energyAndGradient(COORDINATES, gradient);
          assertEquals(mode, JniUtils.isGradMode());
          assertReference(mace, energy, gradient);
          assertEquals("Energy-only evaluation (kcal/mol)", energy,
              mace.energy(COORDINATES), 1.0e-9 * MACEForce.EV_TO_KCAL_PER_MOL);
          assertEquals(mode, JniUtils.isGradMode());
        }
      } finally {
        JniUtils.setGradMode(originalGradMode);
      }
      logger.info(String.format("DJL PyTorch %s; energy (eV): %.12f%n",
          Engine.getEngine("PyTorch").getVersion(),
          mace.energy(COORDINATES) / MACEForce.EV_TO_KCAL_PER_MOL));
      logger.info(String.format(("Analytical forces (eV/Angstrom): " + Arrays.toString(
          Arrays.stream(gradient).map(g -> -g / MACEForce.EV_TO_KCAL_PER_MOL).toArray()))));
    }
  }

  /**
   * Central finite differences of the energy against the analytical gradient; the step size depends on
   * the precision profile because the mixed network carries float32 noise.
   */
  @Test
  public void testIndependentNumericalDerivatives() throws Exception {
    try (MACEForce mace = new MACEForce(referenceAtoms(), null, referenceModel(), CUTOFF)) {
      double[] analytical = new double[COORDINATES.length];
      double[] numerical = new double[COORDINATES.length];
      mace.energyAndGradient(COORDINATES, analytical);
      mace.energy(COORDINATES);
      mace.energy(COORDINATES);
      // Millangstrom steps balance float32 cancellation against central-difference O(h^2) error.
      for (double step : new double[]{0.001, 0.002, 0.004}) {
        centralDifferenceGradient(mace, numerical, step);
        double maxError = 0.0;
        for (int i = 0; i < numerical.length; i++) {
          double error = Math.abs(numerical[i] - analytical[i]);
          maxError = Math.max(maxError, error);
          assertEquals("Numerical derivative " + i + " at step " + step
                  + " (kcal/mol/Angstrom)",
              analytical[i], numerical[i], 0.002 * MACEForce.EV_TO_KCAL_PER_MOL);
        }
        logger.info(String.format("Central difference step %.3f Angstrom; max error %.9g kcal/mol/Angstrom%n",
            step, maxError));
      }
    }
  }

  @Test
  public void testRepeatedEvaluationCloseAndReopen() throws Exception {
    Path modelPath = referenceModel();
    for (int cycle = 0; cycle < 2; cycle++) {
      MACEForce mace = new MACEForce(referenceAtoms(), null, modelPath, CUTOFF);
      try (mace) {
        double[] gradient = new double[COORDINATES.length];
        for (int i = 0; i < 22; i++) {
          assertReference(mace, mace.energyAndGradient(COORDINATES, gradient), gradient);
        }
        assertThrows(IllegalArgumentException.class, () -> mace.energy(new double[2]));
        assertReference(mace, mace.energyAndGradient(COORDINATES, gradient), gradient);
      }
      mace.close();
      assertThrows(IllegalStateException.class, () -> mace.energy(COORDINATES));
    }
  }

  @Test
  public void testFineLoggingTimings() throws Exception {
    Logger maceLogger = Logger.getLogger(MACEForce.class.getName());
    Level originalLevel = maceLogger.getLevel();
    maceLogger.setLevel(Level.FINE);
    List<LogRecord> records = new ArrayList<>();
    Handler handler = new Handler() {
      @Override
      public void publish(LogRecord record) {
        records.add(record);
      }
      @Override
      public void flush() {}
      @Override
      public void close() throws SecurityException {}
    };
    handler.setLevel(Level.FINE);
    maceLogger.addHandler(handler);
    try (MACEForce mace = new MACEForce(referenceAtoms(), null, referenceModel(), CUTOFF)) {
      double[] gradient = new double[COORDINATES.length];
      double energy = mace.energyAndGradient(COORDINATES, gradient);
      assertReference(mace, energy, gradient);
      double energyOnly = mace.energy(COORDINATES);
      assertEquals("Energy-only evaluation (kcal/mol)", energy, energyOnly,
          1.0e-9 * MACEForce.EV_TO_KCAL_PER_MOL);
      boolean foundEmbedding = records.stream().anyMatch(
          r -> r.getLevel() == Level.FINE && r.getMessage().contains("MACE Embedding"));
      boolean foundTorchScript = records.stream().anyMatch(
          r -> r.getLevel() == Level.FINE && r.getMessage().contains("MACE TorchScript"));
      assertTrue("Expected MACE Embedding FINE log message", foundEmbedding);
      assertTrue("Expected MACE TorchScript FINE log message", foundTorchScript);
    } finally {
      maceLogger.removeHandler(handler);
      maceLogger.setLevel(originalLevel);
    }
  }

  @Test
  public void testInvalidInputs() throws Exception {
    try (MACEForce mace = new MACEForce(referenceAtoms(), null, referenceModel(), CUTOFF)) {
      assertThrows(IllegalArgumentException.class, () -> mace.energy(null));
      assertThrows(IllegalArgumentException.class, () -> mace.energy(new double[2]));
      assertThrows(IllegalArgumentException.class, () -> mace.energyAndGradient(COORDINATES, null));
      assertThrows(IllegalArgumentException.class, () -> mace.energyAndGradient(COORDINATES, new double[2]));
      for (double invalid : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.MAX_VALUE}) {
        double[] coordinates = COORDINATES.clone();
        coordinates[0] = invalid;
        assertThrows(IllegalArgumentException.class, () -> mace.energy(coordinates));
      }
    }
  }

  @Test
  public void testNullSpeciesAndMissingPath() {
    assertThrows(IllegalArgumentException.class, () -> new MACEForce(null));
    assertThrows(IllegalArgumentException.class, () -> new MACEForce(referenceAtoms(), null, null, CUTOFF));
    assertThrows(IllegalArgumentException.class, () -> new MACEForce(
        referenceAtoms(), null, Path.of("missing-mace-model.pt"), CUTOFF));
    Logger neighborListLogger = Logger.getLogger(MLPNeighborList.class.getName());
    boolean useParentHandlers = neighborListLogger.getUseParentHandlers();
    IllegalArgumentException nonP1;
    try {
      neighborListLogger.setUseParentHandlers(false);
      nonP1 = assertThrows(IllegalArgumentException.class,
          () -> new MACEForce(referenceAtoms(),
              new Crystal(10, 10, 10, 90, 90, 90, "P21"), null, CUTOFF));
    } finally {
      neighborListLogger.setUseParentHandlers(useParentHandlers);
    }
    assertTrue(nonP1.getMessage().contains("only P1 space group"));
  }

  /**
   * For an isolated system the strain derivative equals sym(sum_i x_i (x) dE/dx_i); this ties the
   * strain-based virial to the Cartesian gradient without a finite-difference step.
   */
  @Test
  public void testVirialIdentityForIsolatedSystem() throws Exception {
    // For an isolated system the strain derivative is sym(sum_i x_i (x) dE/dx_i).
    try (MACEForce mace = new MACEForce(referenceAtoms(), null, referenceModel(), CUTOFF)) {
      double[] gradient = new double[COORDINATES.length];
      mace.energyAndGradient(COORDINATES, gradient);
      double[][] virial = mace.getVirial();
      double[] flat = mace.getVirial1D();
      double tolerance = "mixed".equals(mace.getMetadataNode().path("precision_profile").asText())
          ? 1.0e-4 : 1.0e-8;
      for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
          double expected = 0.0;
          for (int i = 0; i < WATER_ATOMS.length; i++) {
            expected += 0.5 * (COORDINATES[3 * i + a] * gradient[3 * i + b]
                + COORDINATES[3 * i + b] * gradient[3 * i + a]);
          }
          assertEquals("Virial component " + a + "," + b, expected, virial[a][b], tolerance);
          assertEquals(virial[a][b], flat[3 * a + b], 0.0);
        }
      }
    }
  }

  /**
   * Both the {@code _mixed} (float32 network) and {@code _f64} exports present a float64 interface and
   * agree with the reference to their own profile's tolerance.
   */
  @Test
  public void testAllExportedProfilesAreFloat64Interfaces() throws Exception {
    String[] modelNames = {
        "MACE-OFF23_medium_mixed.pt", "MACE-OFF23_medium_f64.pt",
        "MACE-OFF23_large_mixed.pt", "MACE-OFF23_large_f64.pt",
        "MACE-OFF24_medium_mixed.pt", "MACE-OFF24_medium_f64.pt",
        "MACE-MP_medium_mixed.pt", "MACE-MP_medium_f64.pt"
    };
    boolean any = false;
    for (String modelName : modelNames) {
      Path modelPath = TorchScriptModelPath.resolve(modelName);
      if (!Files.isRegularFile(modelPath)) {
        continue;
      }
      any = true;
      try (MACEForce mace = new MACEForce(referenceAtoms(), null, modelPath)) {
        assertEquals("Float64 interface for " + modelName, DataType.FLOAT64, mace.getDataType());
        // The cutoff is the model's own, read from metadata.
        assertEquals(mace.getMetadataNode().get("cutoff_angstrom").asDouble(), mace.getCutoff(), 0.0);
        double[] gradient = new double[COORDINATES.length];
        double energy = mace.energyAndGradient(COORDINATES, gradient);
        assertTrue("Energy must be finite for " + modelName, Double.isFinite(energy));
        for (int i = 0; i < gradient.length; i++) {
          assertTrue("Gradient component " + i + " must be finite for " + modelName,
              Double.isFinite(gradient[i]));
        }
        assertEquals("Energy consistency for " + modelName, energy, mace.energy(COORDINATES), 1.0e-9);

        boolean mixed = "mixed".equals(mace.getMetadataNode().path("precision_profile").asText());
        double[] numGrad = new double[COORDINATES.length];
        centralDifferenceGradient(mace, numGrad, mixed ? 0.005 : 1.0e-4);
        for (int i = 0; i < gradient.length; i++) {
          assertEquals("Analytic vs numeric gradient for " + modelName + " coordinate " + i,
              gradient[i], numGrad[i], (mixed ? 0.003 : 1.0e-4) * MACEForce.EV_TO_KCAL_PER_MOL);
        }
      }
    }
    Assume.assumeTrue("No exported MACE models found", any);
  }

  private static Atom[] referenceAtoms() {
    return WATER_ATOMS.clone();
  }

  private static Atom[] loadWaterAtoms() {
    try {
      File xyz = Path.of(MACEForceTest.class.getResource("/mace_water.xyz").toURI()).toFile();
      CompositeConfiguration properties = Keyword.loadProperties(xyz);
      ForceField forceField = new ForceFieldFilter(properties).parse();
      MolecularAssembly assembly = new MolecularAssembly(xyz.getName());
      assembly.setFile(xyz);
      assembly.setForceField(forceField);
      XYZFilter filter = new XYZFilter(xyz, assembly, forceField, properties);
      if (!filter.readFile()) {
        throw new IllegalStateException("Unable to parse water fixture: " + xyz);
      }
      return filter.getAtomList().toArray(new Atom[0]);
    } catch (Exception e) {
      throw new IllegalStateException("Unable to load water fixture", e);
    }
  }

  private static double[] waterCoordinates() {
    double[] coordinates = new double[3 * WATER_ATOMS.length];
    for (int i = 0; i < WATER_ATOMS.length; i++) {
      coordinates[3 * i] = WATER_ATOMS[i].getX();
      coordinates[3 * i + 1] = WATER_ATOMS[i].getY();
      coordinates[3 * i + 2] = WATER_ATOMS[i].getZ();
    }
    return coordinates;
  }

  private static void assertReference(MACEForce mace, double energyKcal, double[] gradient) {
    JsonNode metadata = mace.getMetadataNode();
    double energyTolerance = MACEReferenceMetadata.energyToleranceEvPerAtom(metadata) * WATER_ATOMS.length;
    double forceTolerance = MACEReferenceMetadata.forceToleranceEvPerAngstrom(metadata);
    assertEquals("Energy (kcal/mol)",
        Double.parseDouble(REFERENCE.getProperty("energy.ev")) * MACEForce.EV_TO_KCAL_PER_MOL,
        energyKcal, energyTolerance * MACEForce.EV_TO_KCAL_PER_MOL);
    for (int i = 0; i < FORCES.length; i++) {
      assertEquals("Analytical gradient component " + i + " (kcal/mol/Angstrom)",
          -FORCES[i] * MACEForce.EV_TO_KCAL_PER_MOL, gradient[i],
          forceTolerance * MACEForce.EV_TO_KCAL_PER_MOL);
    }
  }

  private static void centralDifferenceGradient(MACEForce mace, double[] gradient, double step) {
    double[] displacedCoordinates = COORDINATES.clone();
    double inverseTwoStep = 1.0 / (2.0 * step);
    for (int i = 0; i < displacedCoordinates.length; i++) {
      double originalCoordinate = displacedCoordinates[i];
      try {
        displacedCoordinates[i] = originalCoordinate + step;
        double energyPlus = mace.energy(displacedCoordinates);
        displacedCoordinates[i] = originalCoordinate - step;
        double energyMinus = mace.energy(displacedCoordinates);
        gradient[i] = (energyPlus - energyMinus) * inverseTwoStep;
      } finally {
        displacedCoordinates[i] = originalCoordinate;
      }
    }
  }

  private static Path referenceModel() throws Exception {
    Path modelPath = MACEForce.getTorchScriptPath();
    Assume.assumeTrue("Optional MACE artifact is missing: " + modelPath, Files.isRegularFile(modelPath));
    return modelPath;
  }

  private static double[] referenceArray(String key) {
    return Arrays.stream(REFERENCE.getProperty(key).split(",")).mapToDouble(Double::parseDouble).toArray();
  }

  private static Properties loadReference() {
    Properties properties = new Properties();
    try (InputStream input =
        MACEForceTest.class.getResourceAsStream("/mace_water_reference.properties")) {
      assertNotNull("Python water fixture is required", input);
      properties.load(input);
      return properties;
    } catch (Exception e) {
      throw new IllegalStateException("Unable to load Python water reference", e);
    }
  }
}

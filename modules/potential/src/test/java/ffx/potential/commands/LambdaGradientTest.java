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
package ffx.potential.commands;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import ffx.numerics.Potential;
import ffx.potential.DualTopologyEnergy;
import ffx.potential.MolecularAssembly;
import ffx.potential.cli.AlchemicalOptions;
import ffx.potential.cli.TopologyOptions;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.LambdaInterface;
import ffx.potential.bonded.Molecule;
import ffx.potential.commands.test.LambdaGradient;
import ffx.potential.parameters.ForceField;
import ffx.potential.utils.PotentialTest;
import ffx.utilities.FFXCommand;
import org.apache.commons.configuration2.CompositeConfiguration;
import org.junit.Test;
import picocli.CommandLine;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.atomic.AtomicReference;
import java.util.logging.Logger;

/**
 * Tests test.LambdaGradient command to determine that the end state potentials and derivatives are
 * correct.
 *
 * @author Aaron J. Nessler
 * @author Mallory R. Tollefson
 */
public class LambdaGradientTest extends PotentialTest {

  /** The lambda derivative is continuous up to the end states, where it matches one-sided finite differences. */
  @Test
  public void testLambdaDerivativeAtEndStates() {
    String[] args = {"--ac", "1-26", "--ga", "1", getResourcePath("phenacetin.xyz")};
    binding.setVariable("args", args);
    LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
    potentialScript = lambdaGradient;

    Potential potential = lambdaGradient.getPotentials().getFirst();
    LambdaInterface lambdaInterface = (LambdaInterface) potential;
    double[] x = potential.getCoordinates(new double[potential.getNumberOfVariables()]);
    double[] g = new double[x.length];
    for (double lambda : new double[] {0.0, 1.0}) {
      lambdaInterface.setLambda(lambda);
      potential.energyAndGradient(x, g);
      double dEdL = lambdaInterface.getdEdL();

      // Third order one-sided finite difference.
      double step = lambda == 0.0 ? 1.0E-4 : -1.0E-4;
      double[] coefficients = {-11.0 / 6.0, 3.0, -1.5, 1.0 / 3.0};
      double expected = 0.0;
      for (int i = 0; i < coefficients.length; i++) {
        lambdaInterface.setLambda(lambda + i * step);
        expected += coefficients[i] * potential.energyAndGradient(x, g) / step;
      }
      assertEquals("dE/dL at lambda " + lambda, expected, dEdL, 1.0E-6);
    }
  }

  /** Tests the End States of the LambdaGradient class. */
  @Test
  public void testLambdaGradient() {
    // Prepare the Binding with input arguments.
    String xyzpath = getResourcePath("phenacetin.xyz");
    String[] args = {"--ac", "1-26", "--ga", "1", xyzpath};
    binding.setVariable("args", args);

    // Construct and evaluate the script.
    LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
    potentialScript = lambdaGradient;

    double expectedPotentialEnergyVac = -7.70864934;
    double expectedPotentialEnergyXtal = -36.227069280713586;
    double actualPotentialEnergyVac = lambdaGradient.e0;
    double actualPotentialEnergyXtal = lambdaGradient.e1;

    assertEquals(expectedPotentialEnergyVac, actualPotentialEnergyVac, 1E-6);
    assertEquals(expectedPotentialEnergyXtal, actualPotentialEnergyXtal, 1E-6);
    assertEquals(0, lambdaGradient.ndEdLFailures);
    assertEquals(0, lambdaGradient.nd2EdL2Failures);
    assertEquals(0, lambdaGradient.ndEdXdLFailures);
    assertEquals(0, lambdaGradient.ndEdXFailures);
  }

  @Test
  public void testLambdaGradientHelp() {
    // Set up the input arguments for the LambdaGradient script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Construct and evaluate the script.
    LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
    potentialScript = lambdaGradient;
  }

  /** Tests the End States of the LambdaGradient class when softcore is active. */
  @Test
  public void testLambdaGradientIntermolecularSoftcore() {
    // Set up the input arguments for the LambdaGradient script.
    String xyzpath = getResourcePath("ethylparaben.xyz");
    String[] args = {"--ac", "1-44", "--ga", "1", xyzpath};
    binding.setVariable("args", args);

    // Construct and evaluate the script.
    LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
    potentialScript = lambdaGradient;

    double expectedPotentialEnergyVac = -6.67890842;
    double expectedPotentialEnergyXtal = -57.410945848200896;
    double actualPotentialEnergyVac = lambdaGradient.e0;
    double actualPotentialEnergyXtal = lambdaGradient.e1;

    assertEquals(expectedPotentialEnergyVac, actualPotentialEnergyVac, 1E-6);
    assertEquals(expectedPotentialEnergyXtal, actualPotentialEnergyXtal, 1E-6);
    assertEquals(0, lambdaGradient.ndEdLFailures);
    assertEquals(0, lambdaGradient.nd2EdL2Failures);
    assertEquals(0, lambdaGradient.ndEdXdLFailures);
    assertEquals(0, lambdaGradient.ndEdXFailures);
  }

  /** Each topology reads its own alchemical atom selection from its properties file. */
  @Test
  public void testAlchemicalAtomsFromProperties() throws IOException {
    Path directory = copySharedCoordinateFixtures();
    appendAlchemicalSelection(directory, "OP_shared", "1-3");
    appendAlchemicalSelection(directory, "ON_shared", "1-3");
    String[] args = {"--ga", "1,4,28,31,55,58,82,85",
        directory.resolve("OP_shared.xyz").toString(),
        directory.resolve("ON_shared.xyz").toString()};
    binding.setVariable("args", args);

    LambdaGradient[] result = new LambdaGradient[1];
    AtomicReference<List<String>> selectionMessages = new AtomicReference<>();
    List<String> messages = CommandLogCapture.capture(FFXCommand.logger,
        () -> selectionMessages.set(CommandLogCapture.capture(AlchemicalOptions.logger,
            () -> result[0] = new LambdaGradient(binding).run())));
    potentialScript = result[0];

    assertTrue(selectionMessages.get().contains(" Using alchemical-atoms property for --ac: 1-3"));
    assertTrue(selectionMessages.get().contains(" Using alchemical-atoms property for --ac2: 1-3"));
    assertEquals(messages.stream().filter(message -> message.contains("dE/dL failed")).toList()
        .toString(), 0, result[0].ndEdLFailures);
    assertEquals(0, result[0].nd2EdL2Failures);
    assertEquals(0, result[0].ndEdXdLFailures);
    assertEquals(0, result[0].ndEdXFailures);
  }

  /** A non-empty alchemical-atoms property enables lambda terms in its force-field configuration. */
  @Test
  public void testAlchemicalAtomsPropertyEnablesLambdaTermLocally() {
    String property = "lambdaterm";
    String previousValue = System.getProperty(property);
    try {
      System.clearProperty(property);

      CompositeConfiguration alchemicalProperties = new CompositeConfiguration();
      alchemicalProperties.addProperty("alchemical-atoms", "1-3,28-30");
      ForceField alchemicalForceField = new ForceField(alchemicalProperties);
      assertTrue(alchemicalForceField.getBoolean("LAMBDATERM", false));
      assertNull(System.getProperty(property));

      CompositeConfiguration nonAlchemicalProperties = new CompositeConfiguration();
      nonAlchemicalProperties.addProperty("alchemical-atoms", "NONE");
      ForceField nonAlchemicalForceField = new ForceField(nonAlchemicalProperties);
      assertFalse(nonAlchemicalForceField.getBoolean("LAMBDATERM", false));
      assertNull(System.getProperty(property));
    } finally {
      restoreSystemProperty(property, previousValue);
    }
  }

  /** Explicit selections, including NONE, override property selections on each topology. */
  @Test
  public void testAlchemicalAtomsCommandLinePrecedence() {
    AlchemicalSelectionCommand command = new AlchemicalSelectionCommand();
    new CommandLine(command).parseArgs("--ac", "NONE", "--ac2", "NONE");
    MolecularAssembly first = createAlchemicalAssembly("first", "1-3");
    MolecularAssembly second = createAlchemicalAssembly("second", "4-6");

    List<String> messages = CommandLogCapture.capture(AlchemicalOptions.logger, () -> {
      command.alchemicalOptions.setFirstSystemAlchemistry(first);
      command.topologyOptions.setSecondSystemAlchemistry(second);
    });

    assertTrue(messages.contains(
        " Ignoring alchemical-atoms property because command-line option --ac was specified."));
    assertTrue(messages.contains(
        " Ignoring alchemical-atoms property because command-line option --ac2 was specified."));
    assertTrue(messages.contains(" Using command-line alchemical selection for --ac: NONE"));
    assertTrue(messages.contains(" Using command-line alchemical selection for --ac2: NONE"));
    for (Atom atom : first.getAtomArray()) {
      assertFalse(atom.applyLambda());
    }
    for (Atom atom : second.getAtomArray()) {
      assertFalse(atom.applyLambda());
    }
  }

  /** Tests the End States of the LambdaGradient class when mapped via sym op. */
  @Test
  public void testLambdaGradientSymOp() {
    // Set up the input arguments for the LambdaGradient script.
    String roy02path = getResourcePath("roy02_P1.xyz");
    String roy31path = getResourcePath("roy31.xyz");
    String[] args = {"-l", "0.5", "--ga", "1,28", roy02path, roy31path};
    binding.setVariable("args", args);

    // Construct and evaluate the script.
    LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
    potentialScript = lambdaGradient;

    double expectedPotentialEnergyXtal1 = -30.47224322;
    double expectedPotentialEnergyXtal2 = -43.95639068837232;
    double actualPotentialEnergyXtal1 = lambdaGradient.e0;
    double actualPotentialEnergyXtal2 = lambdaGradient.e1;

    assertEquals(expectedPotentialEnergyXtal1, actualPotentialEnergyXtal1, 1E-6);
    assertEquals(expectedPotentialEnergyXtal2, actualPotentialEnergyXtal2, 1E-6);
    assertEquals(0, lambdaGradient.ndEdLFailures);
    assertEquals(0, lambdaGradient.nd2EdL2Failures);
    assertEquals(0, lambdaGradient.ndEdXdLFailures);
    assertEquals(0, lambdaGradient.ndEdXFailures);
  }

  /** Tests all-alchemical OP/ON cells with a single shared coordinate set. */
  @Test
  public void testLambdaGradientSharedCoordinatesOPON() throws IOException {
    Path directory = registerTemporaryDirectory();
    for (String name : new String[]{"OP_shared", "ON_shared"}) {
      for (String extension : new String[]{".xyz", ".properties"}) {
        Files.copy(Path.of(getResourcePath(name + extension)), directory.resolve(name + extension));
      }
    }
    Files.copy(Path.of(getResourcePath("roy.patch")), directory.resolve("roy.patch"));

    String property = "alchemical-shared-coordinates";
    String previousValue = System.getProperty(property);
    System.setProperty(property, "true");
    try {
      String[] args = {"--ac", "ALL", "--ac2", "ALL", "--ga", "1,28,55,82",
          directory.resolve("OP_shared.xyz").toString(),
          directory.resolve("ON_shared.xyz").toString()};
      binding.setVariable("args", args);

      LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
      potentialScript = lambdaGradient;

      assertEquals(324, lambdaGradient.numberOfVariables);
      assertEquals(0, lambdaGradient.ndEdLFailures);
      assertEquals(0, lambdaGradient.nd2EdL2Failures);
      assertEquals(0, lambdaGradient.ndEdXdLFailures);
      assertEquals(0, lambdaGradient.ndEdXFailures);
    } finally {
      if (previousValue == null) {
        System.clearProperty(property);
      } else {
        System.setProperty(property, previousValue);
      }
    }
  }

  /** Tests a matching alchemical subset distributed across the OP/ON molecular blocks. */
  @Test
  public void testLambdaGradientSharedCoordinatesPartialOPON() throws IOException {
    Path directory = copySharedCoordinateFixtures();
    String property = "alchemical-shared-coordinates";
    String previousValue = System.getProperty(property);
    System.setProperty(property, "true");
    try {
      String selection = "1-3,28-30,55-57,82-84";
      String[] args = {"--ac", selection, "--ac2", selection,
          "--ga", "1,4,28,31,55,58,82,85",
          directory.resolve("OP_shared.xyz").toString(),
          directory.resolve("ON_shared.xyz").toString()};
      binding.setVariable("args", args);

      LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
      potentialScript = lambdaGradient;

      assertEquals(324, lambdaGradient.numberOfVariables);
      assertEquals(0, lambdaGradient.ndEdLFailures);
      assertEquals(0, lambdaGradient.nd2EdL2Failures);
      assertEquals(0, lambdaGradient.ndEdXdLFailures);
      assertEquals(0, lambdaGradient.ndEdXFailures);
    } finally {
      restoreSystemProperty(property, previousValue);
    }
  }

  /** Tests that no alchemical atoms still share all coordinates in shared-coordinate mode. */
  @Test
  public void testLambdaGradientSharedCoordinatesNoAlchemicalAtoms() throws IOException {
    Path directory = copySharedCoordinateFixtures();
    String property = "alchemical-shared-coordinates";
    String previousValue = System.getProperty(property);
    System.setProperty(property, "true");
    try {
      String[] args = {"--ac", "NONE", "--ac2", "NONE", "--ga", "1,28,55,82",
          directory.resolve("OP_shared.xyz").toString(),
          directory.resolve("ON_shared.xyz").toString()};
      binding.setVariable("args", args);

      LambdaGradient lambdaGradient = new LambdaGradient(binding).run();
      potentialScript = lambdaGradient;

      assertEquals(324, lambdaGradient.numberOfVariables);
      assertTrue(Double.isFinite(lambdaGradient.e0));
      assertTrue(Double.isFinite(lambdaGradient.e1));
      assertEquals(0, lambdaGradient.ndEdLFailures);
      assertEquals(0, lambdaGradient.nd2EdL2Failures);
      assertEquals(0, lambdaGradient.ndEdXdLFailures);
      assertEquals(0, lambdaGradient.ndEdXFailures);
    } finally {
      restoreSystemProperty(property, previousValue);
    }
  }

  /** Shared coordinates reject alchemical selections that differ between the topologies. */
  @Test
  public void testSharedCoordinatesRejectMismatchedAlchemicalSelection() throws IOException {
    Path directory = copySharedCoordinateFixtures();
    String property = "alchemical-shared-coordinates";
    String previousValue = System.getProperty(property);
    System.setProperty(property, "true");
    try {
      String[] args = {"--ac", "ALL", directory.resolve("OP_shared.xyz").toString(),
          directory.resolve("ON_shared.xyz").toString()};
      binding.setVariable("args", args);

      AtomicReference<IllegalArgumentException> failure = new AtomicReference<>();
      List<String> messages = CommandLogCapture.capture(
          Logger.getLogger(DualTopologyEnergy.class.getName()), () -> {
            try {
              new LambdaGradient(binding).run();
            } catch (IllegalArgumentException expected) {
              failure.set(expected);
            }
          });

      assertNotNull(failure.get());
      assertTrue(failure.get().getMessage().contains("atom 1"));
      assertTrue(failure.get().getMessage().contains("applyLambda=true in topology 1"));
      assertTrue(failure.get().getMessage().contains("applyLambda=false in topology 2"));
      assertFalse(messages.stream().anyMatch(message ->
          message.contains("did not match a known energy implementation")));
    } finally {
      restoreSystemProperty(property, previousValue);
    }
  }

  /** Equal-size selections must still match at each indexed atom. */
  @Test
  public void testSharedCoordinatesRejectDifferingSelectionsWithEqualCounts() throws IOException {
    Path directory = copySharedCoordinateFixtures();
    String property = "alchemical-shared-coordinates";
    String previousValue = System.getProperty(property);
    System.setProperty(property, "true");
    try {
      String[] args = {"--ac", "1-3", "--ac2", "1-2,4",
          directory.resolve("OP_shared.xyz").toString(), directory.resolve("ON_shared.xyz").toString()};
      binding.setVariable("args", args);

      new LambdaGradient(binding).run();
      throw new AssertionError("Expected shared-coordinate validation to reject differing alchemical flags.");
    } catch (IllegalArgumentException expected) {
      assertTrue(expected.getMessage().contains("atom 3"));
      assertTrue(expected.getMessage().contains("applyLambda=true in topology 1"));
      assertTrue(expected.getMessage().contains("applyLambda=false in topology 2"));
    } finally {
      restoreSystemProperty(property, previousValue);
    }
  }

  /** Shared coordinates must reject unequal atom counts. */
  @Test
  public void testSharedCoordinatesRejectUnequalAtomCounts() throws IOException {
    Path directory = copySharedCoordinateFixtures();
    String property = "alchemical-shared-coordinates";
    String previousValue = System.getProperty(property);
    System.setProperty(property, "true");
    try {
      String[] args = {"--ac", "ALL", "--ac2", "ALL",
          directory.resolve("OP_shared.xyz").toString(), getResourcePath("phenacetin.xyz")};
      binding.setVariable("args", args);

      new LambdaGradient(binding).run();
      throw new AssertionError("Expected shared-coordinate validation to reject unequal atom counts.");
    } catch (IllegalArgumentException expected) {
      assertTrue(expected.getMessage().contains("equal atom counts"));
    } finally {
      restoreSystemProperty(property, previousValue);
    }
  }

  private Path copySharedCoordinateFixtures() throws IOException {
    Path directory = registerTemporaryDirectory();
    for (String name : new String[]{"OP_shared", "ON_shared"}) {
      for (String extension : new String[]{".xyz", ".properties"}) {
        Files.copy(Path.of(getResourcePath(name + extension)), directory.resolve(name + extension));
      }
    }
    Files.copy(Path.of(getResourcePath("roy.patch")), directory.resolve("roy.patch"));
    return directory;
  }

  private static void appendAlchemicalSelection(Path directory, String name, String selection)
      throws IOException {
    Path properties = directory.resolve(name + ".properties");
    Files.writeString(properties, Files.readString(properties)
        + System.lineSeparator() + "alchemical-atoms " + selection + System.lineSeparator());
  }

  private static MolecularAssembly createAlchemicalAssembly(String name, String propertySelection) {
    CompositeConfiguration properties = new CompositeConfiguration();
    properties.addProperty("alchemical-atoms", propertySelection);
    MolecularAssembly assembly = new MolecularAssembly(name);
    assembly.setForceField(new ForceField(properties));
    Molecule molecule = new Molecule(name, 1, 'A', "");
    for (int i = 1; i <= 6; i++) {
      Atom atom = new Atom(i, "C", ' ', new double[]{i, 0.0, 0.0}, name, 1, 'A', 1.0, 0.0,
          "");
      molecule.addMSNode(atom);
    }
    assembly.addMSNode(molecule);
    return assembly;
  }

  @Command(name = "alchemical-selection-test")
  private static class AlchemicalSelectionCommand {

    @Mixin
    private final AlchemicalOptions alchemicalOptions = new AlchemicalOptions();

    @Mixin
    private final TopologyOptions topologyOptions = new TopologyOptions();
  }

  private static void restoreSystemProperty(String property, String previousValue) {
    if (previousValue == null) {
      System.clearProperty(property);
    } else {
      System.setProperty(property, previousValue);
    }
  }
}

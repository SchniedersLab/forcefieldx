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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ai.djl.Device;
import ffx.potential.bonded.Atom;
import ffx.potential.parameters.AtomType;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

/**
 * Metadata-driven validation of the energy-only MACE interface (version 1). Every rejection happens
 * before a native model is loaded, so no real export is needed.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MACEForceContractTest {

  private static final String VALID = """
      {"model_family":"MACE","model_version":"OFF23","interface_version":1,"export_dtype":"float64",
       "precision_profile":"mixed","cutoff_angstrom":5.0,"atomic_numbers":[1,6,8],
       "input_contract":{"forward_arguments":
         ["positions","atomic_numbers","edge_index","shifts","strain"]}}
      """;

  @Rule
  public TemporaryFolder temporaryFolder = new TemporaryFolder();

  private Path archive(String metadata) throws Exception {
    Path path = java.nio.file.Files.createTempFile(temporaryFolder.getRoot().toPath(), "potential", ".pt");
    if (metadata != null) {
      try (ZipOutputStream zip = new ZipOutputStream(Files.newOutputStream(path))) {
        zip.putNextEntry(new ZipEntry("potential/extra/metadata.json"));
        zip.write(metadata.getBytes(StandardCharsets.UTF_8));
        zip.closeEntry();
      }
    }
    return path;
  }

  private static Atom[] atoms(int... atomicNumbers) {
    Atom[] atoms = new Atom[atomicNumbers.length];
    for (int i = 0; i < atoms.length; i++) {
      AtomType type = new AtomType(i + 1, i + 1, "X" + i, "Element", atomicNumbers[i], 1.0, 0);
      atoms[i] = new Atom(i + 1, "X" + i, type, new double[3]);
    }
    return atoms;
  }

  private void assertRejected(String metadata, String message) throws Exception {
    Path path = archive(metadata);
    IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
        () -> new MACEForce(atoms(8, 1, 1), null, path, null, Device.cpu()));
    assertTrue("Message '" + exception.getMessage() + "' should contain '" + message + "'",
        exception.getMessage().contains(message));
  }

  @Test
  public void rejectsArtifactsWithoutMetadataOrOlderInterfaces() throws Exception {
    assertRejected(null, "no embedded metadata");
    assertRejected(VALID.replace("\"interface_version\":1", "\"interface_version\":0"),
        "Re-export it with mace_convert.py");
    assertRejected(VALID.replace("\"interface_version\":1,", ""), "Re-export it with mace_convert.py");
  }

  @Test
  public void rejectsMismatchedForwardArguments() throws Exception {
    assertRejected(VALID.replace("\"strain\"", "\"cell\""), "forward argument 4");
    assertRejected(VALID.replace("\"positions\",", ""), "forward_arguments");
  }

  @Test
  public void rejectsNonFloat64ExportMetadata() throws Exception {
    assertRejected(VALID.replace("\"export_dtype\":\"float64\"", "\"export_dtype\":\"float32\""),
        "float64 interface");
  }

  @Test
  public void rejectsCutoffSmallerThanTheModelAndUnsupportedElements() throws Exception {
    Path path = archive(VALID);
    IllegalArgumentException cutoff = assertThrows(IllegalArgumentException.class,
        () -> new MACEForce(atoms(8, 1, 1), null, path, 4.0, Device.cpu()));
    assertTrue(cutoff.getMessage().contains("smaller than the model cutoff"));
    IllegalArgumentException element = assertThrows(IllegalArgumentException.class,
        () -> new MACEForce(atoms(8, 26), null, path, null, Device.cpu()));
    assertTrue(element.getMessage().contains("Atomic number 26 at index 1"));
    assertTrue(element.getMessage().contains("MACE-OFF23"));
  }

  @Test
  public void rejectsMissingCutoffOrSpeciesMetadata() throws Exception {
    assertRejected(VALID.replace("\"cutoff_angstrom\":5.0,", ""), "cutoff_angstrom");
    assertRejected(VALID.replace("\"atomic_numbers\":[1,6,8],", ""), "atomic_numbers");
  }

  @Test
  public void mpsIsNotSupported() throws Exception {
    Path path = archive(VALID);
    assertThrows(IllegalArgumentException.class,
        () -> new MACEForce(atoms(8, 1, 1), null, path, null, Device.of("mps", -1)));
  }

  @Test
  public void forwardArgumentsAndVersionMatchTheExporter() {
    assertEquals(java.util.List.of("positions", "atomic_numbers", "edge_index", "shifts", "strain"),
        MACEForce.FORWARD_ARGUMENTS);
    assertEquals(1, MACEForce.INTERFACE_VERSION);
  }
}

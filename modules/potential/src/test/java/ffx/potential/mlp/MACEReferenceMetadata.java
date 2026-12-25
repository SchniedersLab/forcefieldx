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
import static org.junit.Assert.assertNotNull;

import com.fasterxml.jackson.databind.JsonNode;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Properties;

/**
 * Semantic compatibility checks between MACE reference fixtures and exported models.
 * <p>
 * References come from the native float64 checkpoint, so compatibility means the same checkpoint
 * hash, cutoff, elements and interface version; the precision profile and the archive bytes are
 * deliberately not part of the identity. The profile only selects the tolerances.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class MACEReferenceMetadata {

  private MACEReferenceMetadata() {}

  /**
   * Assert that an exported model has the semantic identity recorded by a reference fixture.
   * The reference is the native float64 model of the same checkpoint; the precision profile is not part
   * of the identity (it selects the tolerance). Archive byte hashes are deliberately not compared.
   *
   * @param modelPath Exported TorchScript archive.
   * @param reference Reference fixture properties.
   */
  public static void assertReferenceCompatible(Path modelPath, Properties reference) {
    JsonNode metadata = MACEForce.readMetadataNode(modelPath);
    assertNotNull("MACE model must contain readable embedded metadata: " + modelPath, metadata);
    assertReferenceCompatible(metadata, reference);
  }

  static void assertReferenceCompatible(JsonNode metadata, Properties reference) {
    assertNotNull("MACE model metadata is required", metadata);
    assertEquals("MACE family", expected(reference, "model.family"), text(metadata, "model_family"));
    assertEquals("MACE architecture", expected(reference, "model.architecture"),
        text(metadata, "architecture"));
    assertEquals("MACE checkpoint SHA-256", expected(reference, "model.checkpoint.sha256"),
        text(metadata, "source_model_sha256"));
    assertEquals("MACE cutoff (Angstrom)",
        Double.parseDouble(expected(reference, "model.cutoff_angstrom")),
        number(metadata, "cutoff_angstrom"), 1.0e-12);
    assertArrayEquals("MACE supported atomic numbers",
        integers(expected(reference, "model.atomic_numbers")),
        integers(metadata.get("atomic_numbers")));
    assertEquals("MACE interface version",
        Integer.parseInt(expected(reference, "model.interface_version")),
        integer(metadata, "interface_version"));
    assertEquals("MACE export dtype", "float64", text(metadata, "export_dtype"));
  }

  /**
   * Energy tolerance in eV per atom against the native float64 reference: float32-network exports
   * ({@code mixed}) round to about 1e-6 eV/atom; float64 exports agree to about 1e-8 eV/atom (the
   * native MACE-MP model itself keeps float32 distance-transform buffers).
   *
   * @param metadata Embedded export metadata.
   * @return Tolerance in eV per atom.
   */
  public static double energyToleranceEvPerAtom(JsonNode metadata) {
    return "mixed".equals(text(metadata, "precision_profile")) ? 1.0e-5 : 3.0e-8;
  }

  /**
   * Force tolerance in eV/Angstrom against the native float64 reference.
   *
   * @param metadata Embedded export metadata.
   * @return Tolerance in eV/Angstrom.
   */
  public static double forceToleranceEvPerAngstrom(JsonNode metadata) {
    return "mixed".equals(text(metadata, "precision_profile")) ? 1.0e-4 : 1.0e-5;
  }

  private static String expected(Properties reference, String key) {
    String value = reference.getProperty(key);
    assertNotNull("MACE reference fixture must define " + key, value);
    return value;
  }

  private static String text(JsonNode node, String... path) {
    JsonNode value = node;
    for (String key : path) {
      value = value == null ? null : value.get(key);
    }
    assertNotNull("MACE metadata must define " + String.join(".", path), value);
    return value.asText();
  }

  private static double number(JsonNode node, String... path) {
    JsonNode value = node;
    for (String key : path) {
      value = value == null ? null : value.get(key);
    }
    assertNotNull("MACE metadata must define " + String.join(".", path), value);
    return value.asDouble();
  }

  private static int integer(JsonNode node, String... path) {
    JsonNode value = node;
    for (String key : path) {
      value = value == null ? null : value.get(key);
    }
    assertNotNull("MACE metadata must define " + String.join(".", path), value);
    return value.asInt();
  }

  private static int[] integers(String values) {
    return Arrays.stream(values.split(",")).mapToInt(Integer::parseInt).toArray();
  }

  private static int[] integers(JsonNode values) {
    assertNotNull("MACE atomic_numbers metadata is required", values);
    if (!values.isArray()) {
      throw new AssertionError("MACE atomic_numbers metadata must be an array.");
    }
    int[] numbers = new int[values.size()];
    for (int i = 0; i < numbers.length; i++) {
      numbers[i] = values.get(i).asInt();
    }
    return numbers;
  }
}
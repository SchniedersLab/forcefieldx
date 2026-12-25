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
 * Semantic compatibility checks between UMA reference fixtures and exported models.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class UMAReferenceMetadata {

  private UMAReferenceMetadata() {}

  /**
   * Assert that an exported model has the semantic identity recorded by a reference fixture: the same
   * checkpoint, task, charge and spin, cutoff and element set. The reference is the native float64
   * calculator; the precision profile is not part of the identity (it selects the tolerance).
   *
   * @param modelPath Exported TorchScript archive.
   * @param reference Reference fixture properties.
   */
  public static void assertReferenceCompatible(Path modelPath, Properties reference) {
    JsonNode metadata = UMAForce.readMetadataNode(modelPath);
    assertNotNull("UMA model must contain readable embedded metadata: " + modelPath, metadata);
    assertReferenceCompatible(metadata, reference);
  }

  static void assertReferenceCompatible(JsonNode metadata, Properties reference) {
    assertEquals("UMA family", expected(reference, "model.family"), text(metadata, "model_family"));
    assertEquals("UMA architecture", expected(reference, "model.architecture"),
        text(metadata, "architecture"));
    assertEquals("UMA checkpoint SHA-256", expected(reference, "model.checkpoint.sha256"),
        text(metadata, "source_model_sha256"));
    assertEquals("UMA task", expected(reference, "model.task"), text(metadata, "task_name"));
    assertEquals("UMA fixed charge", Integer.parseInt(expected(reference, "model.fixed_charge")),
        Integer.parseInt(text(metadata, "fixed_charge")));
    assertEquals("UMA fixed spin", Integer.parseInt(expected(reference, "model.fixed_spin")),
        Integer.parseInt(text(metadata, "fixed_spin")));
    assertEquals("UMA cutoff (Angstrom)",
        Double.parseDouble(expected(reference, "model.cutoff_angstrom")),
        Double.parseDouble(text(metadata, "cutoff_angstrom")), 1.0e-12);
    assertArrayEquals("UMA supported atomic numbers",
        Arrays.stream(expected(reference, "model.atomic_numbers").split(",")).mapToInt(Integer::parseInt).toArray(),
        integers(metadata.get("atomic_numbers")));
    assertEquals("UMA interface version",
        Integer.parseInt(expected(reference, "model.interface_version")),
        Integer.parseInt(text(metadata, "interface_version")));
    assertEquals("UMA export dtype", "float64", text(metadata, "export_dtype"));
  }

  /** Energy tolerance in eV per atom against the native float64 reference (see the exporter budgets). */
  public static double energyToleranceEvPerAtom(JsonNode metadata) {
    return "mixed".equals(text(metadata, "precision_profile")) ? 1.0e-6 : 1.0e-9;
  }

  /** Force tolerance in eV/Angstrom against the native float64 reference. */
  public static double forceToleranceEvPerAngstrom(JsonNode metadata) {
    return "mixed".equals(text(metadata, "precision_profile")) ? 3.0e-4 : 1.0e-8;
  }

  /** Virial tolerance in eV against the native float64 reference. */
  public static double virialToleranceEv(JsonNode metadata) {
    return "mixed".equals(text(metadata, "precision_profile")) ? 2.0e-2 : 1.0e-4;
  }

  private static String expected(Properties reference, String key) {
    String value = reference.getProperty(key);
    assertNotNull("UMA reference fixture must define " + key, value);
    return value;
  }

  private static String text(JsonNode node, String key) {
    JsonNode value = node == null ? null : node.get(key);
    assertNotNull("UMA metadata must define " + key, value);
    return value.asText();
  }

  private static int[] integers(JsonNode values) {
    assertNotNull("UMA atomic_numbers metadata is required", values);
    int[] numbers = new int[values.size()];
    for (int i = 0; i < numbers.length; i++) {
      numbers[i] = values.get(i).asInt();
    }
    return numbers;
  }
}

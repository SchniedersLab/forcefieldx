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

import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.node.ObjectNode;
import java.util.Properties;
import org.junit.Test;

/**
 * Artifact-independent checks for semantic MACE reference compatibility.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MACEReferenceMetadataTest {

  private static final ObjectMapper MAPPER = new ObjectMapper();

  private static final String BASE = """
      {
        "model_family": "MACE",
        "architecture": "ScaleShiftMACE",
        "checkpoint_basename": "renamed-checkpoint.model",
        "source_model_sha256": "checkpoint-digest",
        "precision_profile": "mixed",
        "export_dtype": "float64",
        "interface_version": 1,
        "cutoff_angstrom": 5.0,
        "atomic_numbers": [1, 6, 8],
        "output_model": "re-exported.pt",
        "archive_sha256": "different-archive-bytes"
      }
      """;

  @Test
  public void acceptsAnyPrecisionProfileAndReSerializedArchiveOfTheSameCheckpoint() throws Exception {
    MACEReferenceMetadata.assertReferenceCompatible(MAPPER.readTree(BASE), reference());
    ObjectNode f64 = (ObjectNode) MAPPER.readTree(BASE);
    f64.put("precision_profile", "f64");
    MACEReferenceMetadata.assertReferenceCompatible(f64, reference());
  }

  @Test
  public void profileSelectsTolerances() throws Exception {
    ObjectNode mixed = (ObjectNode) MAPPER.readTree(BASE);
    ObjectNode f64 = mixed.deepCopy();
    f64.put("precision_profile", "f64");
    assertTrue(MACEReferenceMetadata.energyToleranceEvPerAtom(mixed)
        > MACEReferenceMetadata.energyToleranceEvPerAtom(f64));
    assertTrue(MACEReferenceMetadata.forceToleranceEvPerAngstrom(mixed)
        > MACEReferenceMetadata.forceToleranceEvPerAngstrom(f64));
  }

  @Test
  public void rejectsDifferentCheckpointCutoffSpeciesInterfaceOrDtype() throws Exception {
    JsonNode original = MAPPER.readTree(BASE);

    ObjectNode checkpoint = original.deepCopy();
    checkpoint.put("source_model_sha256", "different-checkpoint");
    assertThrows(AssertionError.class,
        () -> MACEReferenceMetadata.assertReferenceCompatible(checkpoint, reference()));

    ObjectNode cutoff = original.deepCopy();
    cutoff.put("cutoff_angstrom", 6.0);
    assertThrows(AssertionError.class,
        () -> MACEReferenceMetadata.assertReferenceCompatible(cutoff, reference()));

    ObjectNode species = original.deepCopy();
    species.putArray("atomic_numbers").add(1).add(6);
    assertThrows(AssertionError.class,
        () -> MACEReferenceMetadata.assertReferenceCompatible(species, reference()));

    ObjectNode version = original.deepCopy();
    version.put("interface_version", 2);
    assertThrows(AssertionError.class,
        () -> MACEReferenceMetadata.assertReferenceCompatible(version, reference()));

    ObjectNode dtype = original.deepCopy();
    dtype.put("export_dtype", "float32");
    assertThrows(AssertionError.class,
        () -> MACEReferenceMetadata.assertReferenceCompatible(dtype, reference()));
  }

  @Test
  public void rejectsMissingEmbeddedMetadata() {
    assertThrows(AssertionError.class,
        () -> MACEReferenceMetadata.assertReferenceCompatible((JsonNode) null, reference()));
  }

  private static Properties reference() {
    Properties properties = new Properties();
    properties.setProperty("model.family", "MACE");
    properties.setProperty("model.architecture", "ScaleShiftMACE");
    properties.setProperty("model.checkpoint.basename", "mace_agnesi_medium.model");
    properties.setProperty("model.checkpoint.sha256", "checkpoint-digest");
    properties.setProperty("model.cutoff_angstrom", "5.0");
    properties.setProperty("model.atomic_numbers", "1,6,8");
    properties.setProperty("model.interface_version", "1");
    return properties;
  }
}

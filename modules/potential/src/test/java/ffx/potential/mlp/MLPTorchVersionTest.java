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
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import com.fasterxml.jackson.databind.ObjectMapper;
import org.junit.Test;

/**
 * Export-versus-runtime torch version reporting.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class MLPTorchVersionTest {

  @Test
  public void testExportVersionFromMetadata() throws Exception {
    ObjectMapper mapper = new ObjectMapper();
    assertEquals("2.7.1", MLPForce.exportTorchVersion(
        mapper.readTree("{\"package_versions\":{\"torch\":\"2.7.1\"}}")));
    assertNull(MLPForce.exportTorchVersion(mapper.readTree("{\"package_versions\":{}}")));
    assertNull(MLPForce.exportTorchVersion(mapper.readTree("{\"package_versions\":{\"torch\":3}}")));
    assertNull(MLPForce.exportTorchVersion(null));
  }

  @Test
  public void testVersionsAgree() {
    assertTrue(MLPForce.torchVersionsAgree("2.7.1", "2.7.1"));
    assertTrue(MLPForce.torchVersionsAgree("2.7.1+cpu", "2.7.1"));
    assertTrue(MLPForce.torchVersionsAgree("2.7.1", "2.7.1+cu128"));
    org.junit.Assert.assertFalse(MLPForce.torchVersionsAgree("2.7.0", "2.7.1"));
    org.junit.Assert.assertFalse(MLPForce.torchVersionsAgree("2.16.0", "2.7.1"));
    org.junit.Assert.assertFalse(MLPForce.torchVersionsAgree(null, "2.7.1"));
    org.junit.Assert.assertFalse(MLPForce.torchVersionsAgree("2.7.1", null));
  }

  @Test
  public void testVersionWarning() {
    assertNull(MLPForce.torchVersionWarning("2.7.1", "2.7.1"));
    assertNull(MLPForce.torchVersionWarning("2.7.0+cpu", "2.7.1"));
    assertNull(MLPForce.torchVersionWarning(null, "2.7.1"));
    assertNull(MLPForce.torchVersionWarning("2.7.1", null));
    assertNull(MLPForce.torchVersionWarning("unparseable", "2.7.1"));
    String warning = MLPForce.torchVersionWarning("2.16.0", "2.7.1");
    assertNotNull(warning);
    assertTrue(warning.contains("2.16.0") && warning.contains("2.7.1"));
  }

  @Test
  public void testPrecisionDescription() throws Exception {
    ObjectMapper mapper = new ObjectMapper();
    assertEquals("Mixed (float64 interface, float32 network)",
        MLPForce.precisionDescription(mapper.readTree("{\"precision_profile\":\"mixed\"}")));
    assertEquals("f64 (float64 interface, float64 network)",
        MLPForce.precisionDescription(mapper.readTree("{\"precision_profile\":\"f64\"}")));
    assertEquals("(not recorded in the artifact)", MLPForce.precisionDescription(mapper.readTree("{}")));
    assertEquals("(not recorded in the artifact)", MLPForce.precisionDescription(null));
  }
}

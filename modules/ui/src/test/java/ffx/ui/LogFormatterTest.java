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
package ffx.ui;

import org.junit.Test;

import java.util.logging.Level;
import java.util.logging.LogRecord;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;

/**
 * Unit tests for {@link LogFormatter}.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class LogFormatterTest {

  @Test
  public void testFormatWithoutParametersContainingBraces() {
    LogFormatter formatter = new LogFormatter(false);
    String jsonMessage = "{\"model_family\": \"AIMNet2\", \"model_name\": \"AIMNet2-2025\"}";
    LogRecord record = new LogRecord(Level.FINE, jsonMessage);

    // Previously, MessageFormat.format threw IllegalArgumentException: can't parse argument number
    String formatted = formatter.format(record);
    assertNotNull(formatted);
    assertEquals(jsonMessage, formatted);
  }

  @Test
  public void testFormatWithParameters() {
    LogFormatter formatter = new LogFormatter(false);
    LogRecord record = new LogRecord(Level.INFO, "Processing step {0} of {1}");
    record.setParameters(new Object[]{1, 10});

    String formatted = formatter.format(record);
    assertNotNull(formatted);
    assertEquals("Processing step 1 of 10", formatted);
  }

  @Test
  public void testFormatWithInvalidPatternFallsBackSafely() {
    LogFormatter formatter = new LogFormatter(false);
    String invalidPattern = "Invalid pattern with mismatched {brackets and {0}";
    LogRecord record = new LogRecord(Level.INFO, invalidPattern);
    record.setParameters(new Object[]{"param"});

    String formatted = formatter.format(record);
    assertNotNull(formatted);
  }
}

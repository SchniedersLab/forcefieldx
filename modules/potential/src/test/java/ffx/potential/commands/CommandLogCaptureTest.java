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

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Filter;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;

import org.junit.Test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

/**
 * Tests for temporary command log capture and restoration.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class CommandLogCaptureTest {

  @Test
  public void testInheritedWarningLevelCapturesQuietlyAndForwardsWarnings() {
    TestLogger parent = new TestLogger("capture.parent");
    parent.setLevel(Level.WARNING);
    parent.setUseParentHandlers(false);
    List<String> parentOutput = new ArrayList<>();
    RecordingHandler parentHandler = new RecordingHandler(parentOutput);
    parentHandler.setLevel(Level.ALL);
    parentHandler.setFilter(messageFilter("warning"));
    parent.addHandler(parentHandler);

    TestLogger logger = new TestLogger("capture.parent.child");
    logger.setParent(parent);
    List<String> localOutput = new ArrayList<>();
    RecordingHandler localHandler = new RecordingHandler(localOutput);
    localHandler.setLevel(Level.ALL);
    localHandler.setFilter(messageFilter("warning"));
    logger.addHandler(localHandler);

    List<String> captured = CommandLogCapture.capture(logger, () -> {
      logger.info("info");
      logger.warning("warning");
    });

    assertEquals(List.of("info", "warning"), captured);
    assertEquals(List.of("warning"), localOutput);
    assertEquals(List.of("warning"), parentOutput);
    assertNull("Inherited logger level must be restored", logger.getLevel());
    assertTrue("Parent propagation must be restored", logger.getUseParentHandlers());
    assertEquals(List.of(localHandler), List.of(logger.getHandlers()));
  }

  @Test
  public void testExplicitFineLevelIsPreservedForCaptureAndForwarding() {
    TestLogger parent = new TestLogger("capture.fine.parent");
    parent.setLevel(Level.WARNING);
    parent.setUseParentHandlers(false);
    List<String> parentOutput = new ArrayList<>();
    RecordingHandler parentHandler = new RecordingHandler(parentOutput);
    parentHandler.setLevel(Level.ALL);
    parent.addHandler(parentHandler);

    TestLogger logger = new TestLogger("capture.fine.parent.child");
    logger.setParent(parent);
    logger.setLevel(Level.FINE);
    List<String> localOutput = new ArrayList<>();
    RecordingHandler localHandler = new RecordingHandler(localOutput);
    localHandler.setLevel(Level.ALL);
    logger.addHandler(localHandler);

    List<String> captured = CommandLogCapture.capture(logger, () -> {
      logger.fine("fine");
      logger.info("info");
      logger.warning("warning");
    });

    List<String> expected = List.of("fine", "info", "warning");
    assertEquals(expected, captured);
    assertEquals(expected, localOutput);
    assertEquals(expected, parentOutput);
    assertEquals(Level.FINE, logger.getLevel());
  }

  @Test
  public void testLoggerStateIsRestoredWhenCommandFails() {
    TestLogger logger = new TestLogger("capture.failure");
    logger.setLevel(Level.WARNING);
    logger.setUseParentHandlers(false);
    List<String> output = new ArrayList<>();
    RecordingHandler originalHandler = new RecordingHandler(output);
    originalHandler.setLevel(Level.ALL);
    logger.addHandler(originalHandler);

    assertThrows(IllegalStateException.class, () ->
        CommandLogCapture.capture(logger, () -> {
          logger.info("captured only");
          throw new IllegalStateException("expected test failure");
        }));

    assertEquals(Level.WARNING, logger.getLevel());
    assertTrue("Parent propagation state must be restored", !logger.getUseParentHandlers());
    assertEquals(List.of(originalHandler), List.of(logger.getHandlers()));
    assertTrue("Below-threshold output must remain quiet", output.isEmpty());
  }

  private static Filter messageFilter(String message) {
    return record -> record.getMessage().equals(message);
  }

  private static final class RecordingHandler extends Handler {

    private final List<String> messages;

    private RecordingHandler(List<String> messages) {
      this.messages = messages;
    }

    @Override
    public void publish(LogRecord record) {
      if (isLoggable(record)) {
        messages.add(record.getMessage());
      }
    }

    @Override
    public void flush() {}

    @Override
    public void close() {}
  }

  private static final class TestLogger extends Logger {

    private TestLogger(String name) {
      super(name, null);
    }
  }
}
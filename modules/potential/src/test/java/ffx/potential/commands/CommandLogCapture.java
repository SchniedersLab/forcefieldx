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
import java.util.Objects;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;

/**
 * Captures command log messages without changing the configured output level.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
final class CommandLogCapture {

  private CommandLogCapture() {}

  static List<String> capture(Logger logger, Runnable command) {
    Objects.requireNonNull(logger, "Logger must not be null");
    Objects.requireNonNull(command, "Command must not be null");

    synchronized (logger) {
      Level originalLevel = logger.getLevel();
      Level originalEffectiveLevel = effectiveLevel(logger);
      boolean originalUseParentHandlers = logger.getUseParentHandlers();
      Handler[] originalHandlers = logger.getHandlers();
      List<Handler> outputHandlers = outputHandlers(logger);
      List<String> messages = new ArrayList<>();
      Level captureLevel = originalEffectiveLevel.intValue() < Level.INFO.intValue()
          ? originalEffectiveLevel : Level.INFO;

      Handler captureHandler = new Handler() {
        {
          setLevel(captureLevel);
        }

        @Override
        public void publish(LogRecord record) {
          if (isLoggable(record)) {
            messages.add(record.getMessage());
            if (originalEffectiveLevel.intValue() != Level.OFF.intValue()
                && record.getLevel().intValue() >= originalEffectiveLevel.intValue()) {
              for (Handler outputHandler : outputHandlers) {
                outputHandler.publish(record);
              }
            }
          }
        }

        @Override
        public void flush() {}

        @Override
        public void close() {}
      };

      try {
        for (Handler handler : originalHandlers) {
          logger.removeHandler(handler);
        }
        logger.setUseParentHandlers(false);
        logger.setLevel(captureLevel);
        logger.addHandler(captureHandler);
        command.run();
      } finally {
        for (Handler handler : logger.getHandlers()) {
          logger.removeHandler(handler);
        }
        for (Handler handler : originalHandlers) {
          logger.addHandler(handler);
        }
        logger.setLevel(originalLevel);
        logger.setUseParentHandlers(originalUseParentHandlers);
      }
      return messages;
    }
  }

  private static Level effectiveLevel(Logger logger) {
    for (Logger current = logger; current != null; current = current.getParent()) {
      Level level = current.getLevel();
      if (level != null) {
        return level;
      }
    }
    return Level.INFO;
  }

  private static List<Handler> outputHandlers(Logger logger) {
    List<Handler> handlers = new ArrayList<>();
    for (Logger current = logger; current != null; current = current.getParent()) {
      for (Handler handler : current.getHandlers()) {
        handlers.add(handler);
      }
      if (!current.getUseParentHandlers()) {
        break;
      }
    }
    return handlers;
  }
}
//******************************************************************************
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
//******************************************************************************
package ffx.algorithms.cli;

import picocli.CommandLine.Option;

import static java.lang.String.format;

/**
 * Represents the command line option that lists the lambda value of each simulated window.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class LambdaListOptions {

  /**
   * --lambdas The lambda value of each window.
   */
  @Option(names = {"--lambdas"}, paramLabel = " 0,0.1,...", split = "[,\\s]+", hideParamSyntax = true,
      description = "Lambda value of each window in increasing order, separated by commas, if they are not evenly "
          + "spaced. Window N is in the subdirectory N (0, 1, 2, ...).")
  private double[] lambdas = null;

  /**
   * Check if lambda values were specified.
   *
   * @return True if lambda values were specified.
   */
  public boolean isSpecified() {
    return lambdas != null;
  }

  /**
   * Get the lambda value of each window.
   *
   * @return A copy of the lambda values.
   * @throws IllegalArgumentException If there are fewer than two values, or if they are not between 0 and 1 in
   *                                  increasing order.
   */
  public double[] getLambdas() {
    if (lambdas == null || lambdas.length < 2) {
      throw new IllegalArgumentException(" At least two lambda values are needed.");
    }
    for (int i = 0; i < lambdas.length; i++) {
      if (!(lambdas[i] >= 0.0 && lambdas[i] <= 1.0)) {
        throw new IllegalArgumentException(format(" Lambda value %s is not between 0 and 1.", lambdas[i]));
      }
      if (i > 0 && lambdas[i] <= lambdas[i - 1]) {
        throw new IllegalArgumentException(format(" The lambda values must increase, but %s is followed by %s.",
            lambdas[i - 1], lambdas[i]));
      }
    }
    return lambdas.clone();
  }
}

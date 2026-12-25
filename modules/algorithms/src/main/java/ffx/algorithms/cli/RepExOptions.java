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

import picocli.CommandLine.ArgGroup;
import picocli.CommandLine.Option;

public class RepExOptions {

  /**
   * The ArgGroup keeps the RepExOptions together when printing help.
   */
  @ArgGroup(heading = "%n Replica Exchange Options%n", validate = false)
  private final RepExOptions.RepExOptionGroup group = new RepExOptions.RepExOptionGroup();

  public boolean getRepEx() {
    return group.repEx;
  }

  public void setRepEx(boolean repEx) {
    group.repEx = repEx;
  }

  public int getReplicaSteps() {
    return group.replicaSteps;
  }

  public void setReplicaSteps(int numSteps) {
    group.replicaSteps = numSteps;
  }

  public double getExponent() {
    return group.exponent;
  }

  public void setExponent(double exponent) {
    group.exponent = exponent;
  }

  public void setMonteCarlo(boolean monteCarlo) {
    group.monteCarlo = monteCarlo;
  }

  public boolean getMonteCarlo() {
    return group.monteCarlo;
  }


  private static class RepExOptionGroup {

    /**
     * -x or --repEx to execute temperature replica exchange.
     */
    @Option(names = {"-x", "--repEx"}, paramLabel = "false",
        description = "Execute temperature replica exchange")
    boolean repEx = false;

    /**
     * --rs or --replicaSteps number of steps for temperature replica exchange
     */
    @Option(names = {"--rs", "--replicaSteps"}, paramLabel = "100", defaultValue = "100",
        description = "Number of steps for replica exchange.")
    private int replicaSteps = 100;

    /**
     * -e or --exponent The exponent used to set the exponential temperature ladder for temperature
     * replicas exchange.
     */
    @Option(names = {"-e", "--exponent"}, paramLabel = "0.05", defaultValue = "0.05",
        description = "Exponent to set the exponential temperature ladder.")
    private double exponent = 0.05;

    /**
     * --oMC or --oneMonteCarlo executes 1 Monte Carlo move for each temperature in each cycle
     */
    @Option(names = {"--oMC", "--oneMonteCarlo"}, paramLabel = "false",
        description = "Execute 1 Monte Carlo move for each temperature in each cycle")
    boolean monteCarlo = false;

  }
}


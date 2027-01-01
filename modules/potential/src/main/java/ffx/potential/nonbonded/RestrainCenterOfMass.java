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
package ffx.potential.nonbonded;

import ffx.crystal.Crystal;
import ffx.potential.MolecularAssembly;
import ffx.potential.Platform;
import ffx.potential.bonded.Atom;
import ffx.utilities.FFXProperty;
import org.apache.commons.configuration2.CompositeConfiguration;

import java.util.logging.Logger;

import static ffx.utilities.PropertyGroup.PotentialFunctionParameter;
import static java.lang.Double.parseDouble;
import static java.lang.String.format;

/**
 * Restrain the center of mass of the whole system (e.g., the unit cell of a crystal) to a reference position with
 * the energy
 * <pre>
 *   E = k |R - R0|^2
 * </pre>
 * where R is the center of mass of all atoms. As for other FFX restraints, there is no factor of 1/2, so at
 * temperature T the center of mass fluctuates with a variance of kT / (2k) along each axis.
 *
 * <p>In an aperiodic system or a crystal with space group P1, the potential energy does not depend on the position
 * of the whole system. The restraint therefore changes the free energy by the constant
 * <pre>
 *   -kT ln[(pi kT / k)^(3/2) / V]
 * </pre>
 * which does not depend on any other property of the system, and it does not change the internal motions.
 *
 * <p>This is useful for a dual topology simulation that changes one crystal into another. At each end only one
 * crystal is felt, and without a restraint it drifts away from the position where it matches the other crystal. The
 * restraint is part of the energy of its topology: it uses the coordinates of that topology (i.e., after the symmetry
 * operators have been applied) and is scaled by the same function of lambda. If both topologies use the same force
 * constant, the contributions at the two ends cancel exactly (apart from the ratio of their volumes V, if the free
 * energy of a crystal is defined to include its translation in the unit cell).
 *
 * <p>The reference position is constant. Therefore, the restraint is intended for a fixed unit cell (no barostat).
 * Molecular dynamics does not remove the motion of the center of mass if it is restrained. The Stochastic integrator
 * is recommended, because the motion in the restraint exchanges little energy with the other motions, so a thermostat
 * that scales all velocities may not control its temperature.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class RestrainCenterOfMass {

  private static final Logger logger = Logger.getLogger(RestrainCenterOfMass.class.getName());

  /**
   * The name of the property that turns on this restraint.
   */
  public static final String PROPERTY = "restrain-center-of-mass";

  /**
   * The atoms of the system.
   */
  private final Atom[] atoms;
  /**
   * The mass of each atom divided by the total mass.
   */
  private final double[] massFraction;
  /**
   * The force constant in kcal/mol/Angstrom^2.
   */
  @FFXProperty(name = "restrain-center-of-mass", propertyGroup = PotentialFunctionParameter, defaultValue = "none", description = """
      [number and optionally 3 numbers]
      Restrains the center of mass of the whole system with the energy k * d^2, where k is the given force constant
      in kcal/mol/Angstrom^2 and d is the distance from the reference position. The reference position is either given
      by 3 additional numbers (in Angstroms), or it is the center of mass of the structure that is opened. The system
      must be aperiodic or have the space group P1. In dual topology simulations, each topology is restrained in its
      own coordinates and the restraint is scaled together with the energy of its topology. It is intended for a
      fixed unit cell and the Stochastic integrator, and it is not supported by OpenMM.
      """)
  private final double forceConstant;
  /**
   * The reference position of the center of mass.
   */
  private final double[] reference;

  /**
   * Restrain the center of mass as defined by the restrain-center-of-mass property.
   *
   * @param molecularAssembly The MolecularAssembly to restrain.
   * @param crystal           The unit cell and space group. They are not available from the MolecularAssembly while
   *                          its ForceFieldEnergy is being created.
   * @throws IllegalArgumentException If the property is invalid or cannot be used for this system.
   */
  public RestrainCenterOfMass(MolecularAssembly molecularAssembly, Crystal crystal) {
    CompositeConfiguration properties = molecularAssembly.getProperties();
    String value = String.join(" ", properties.getStringArray(PROPERTY)).trim();
    String[] tokens = value.split("[\\s,]+");
    double[] numbers = new double[tokens.length];
    try {
      for (int i = 0; i < tokens.length; i++) {
        numbers[i] = parseDouble(tokens[i]);
      }
    } catch (NumberFormatException e) {
      throw invalid(format(" The property %s could not be parsed: %s", PROPERTY, value));
    }
    if ((numbers.length != 1 && numbers.length != 4) || !(numbers[0] > 0.0)) {
      throw invalid(
          format(" The property %s requires a positive force constant and optionally a position (3 numbers): %s",
              PROPERTY, value));
    }

    if (!crystal.aperiodic() && crystal.getUnitCell().spaceGroup.getNumberOfSymOps() > 1) {
      throw invalid(
          format(" The property %s requires an aperiodic system or the space group P1, but the space group is %s.",
              PROPERTY, crystal.getUnitCell().spaceGroup.shortName));
    }

    atoms = molecularAssembly.getAtomArray();
    massFraction = new double[atoms.length];
    double totalMass = 0.0;
    for (Atom atom : atoms) {
      totalMass += atom.getMass();
    }
    for (int i = 0; i < atoms.length; i++) {
      massFraction[i] = atoms[i].getMass() / totalMass;
    }

    forceConstant = numbers[0];
    if (numbers.length == 4) {
      reference = new double[]{numbers[1], numbers[2], numbers[3]};
    } else {
      // The first snapshot of an archive is not a well-defined reference: it differs between simulations.
      String fileName = molecularAssembly.getFile() == null ? "" : molecularAssembly.getFile().getName();
      if (fileName.toLowerCase().matches(".*\\.arc(_\\d+)?")) {
        throw invalid(
            format(" The property %s requires a reference position (3 numbers) to open the archive %s.",
                PROPERTY, fileName));
      }
      reference = getCenterOfMass();
    }
    logger.info(format("\n Center of Mass Restraint\n  Force Constant:     %12.6f (kcal/mol/A^2)"
            + "\n  Reference Position: %12.6f %12.6f %12.6f (A)",
        forceConstant, reference[0], reference[1], reference[2]));
  }

  /**
   * The restraint is not implemented for OpenMM. Stop instead of ignoring it.
   *
   * @param molecularAssembly The MolecularAssembly.
   * @param platform          The platform that was requested to compute the energy.
   * @throws IllegalArgumentException If the property is set for an OpenMM platform.
   */
  public static void checkPlatform(MolecularAssembly molecularAssembly, Platform platform) {
    if (platform != Platform.FFX && molecularAssembly.getProperties().containsKey(PROPERTY)) {
      throw invalid(
          format(" The property %s is not supported by the platform %s; use platform FFX.", PROPERTY, platform));
    }
  }

  /**
   * Compute the energy of the restraint.
   *
   * @param gradient If true, add the gradient to that of each atom.
   * @return The energy in kcal/mol.
   */
  public double energy(boolean gradient) {
    double[] d = getCenterOfMass();
    double d2 = 0.0;
    for (int i = 0; i < 3; i++) {
      d[i] -= reference[i];
      d2 += d[i] * d[i];
    }
    if (gradient) {
      for (int i = 0; i < atoms.length; i++) {
        double scale = 2.0 * forceConstant * massFraction[i];
        atoms[i].addToXYZGradient(scale * d[0], scale * d[1], scale * d[2]);
      }
    }
    return forceConstant * d2;
  }

  /**
   * Log an error, which stops FFX if it is running a command.
   *
   * @param message The error message.
   * @return An exception with the same message.
   */
  private static IllegalArgumentException invalid(String message) {
    logger.severe(message);
    return new IllegalArgumentException(message);
  }

  /**
   * Get the force constant.
   *
   * @return The force constant in kcal/mol/Angstrom^2.
   */
  public double getForceConstant() {
    return forceConstant;
  }

  /**
   * Get the reference position.
   *
   * @return A copy of the reference position in Angstroms.
   */
  public double[] getReference() {
    return reference.clone();
  }

  /**
   * Compute the current center of mass of all atoms.
   *
   * @return The center of mass in Angstroms.
   */
  public double[] getCenterOfMass() {
    double[] center = new double[3];
    for (int i = 0; i < atoms.length; i++) {
      center[0] += massFraction[i] * atoms[i].getX();
      center[1] += massFraction[i] * atoms[i].getY();
      center[2] += massFraction[i] * atoms[i].getZ();
    }
    return center;
  }
}

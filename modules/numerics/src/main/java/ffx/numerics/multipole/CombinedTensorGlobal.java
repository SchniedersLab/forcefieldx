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
package ffx.numerics.multipole;

/**
 * This class allows for the source terms of tensors to be combined, and therefore
 * multiple interaction tensors can be computed simultaneously (as a sum).
 * <p>
 * Non-Ex. Amoeba = M-pole*(Ewald)*M-pole + self
 * Ex. Amoeba PolarizationE = Dipole*(Coulomb - Thole)*M-pol
 * Ex. Amoeba SCF Eval = Dipole*(permPolField + (Coulomb - Thole)*Dipole) (at convergence goes to A PolE)
 * <p>
 * Ex. Amoeba+ = M-pol*(Ewald - CPenOverlap)*M-pol + Core*(Ewald-CPenDamp)*(Mpole) + Core*(Ewald)*Core + self
 * Ex. Amoeba+ PolE = Dipole*(Ewald - TholeDirect)*M-pol
 * Ex. Amoeba+ SCF Eval = Dipole(permPolField + (Coulomb - Thole)*Dipole) (at convergence this goes to A+ PolE)
 */
public class CombinedTensorGlobal extends CoulombTensorGlobal {

  private double[] termsToAdd;
  private double multiplier = 1.0;
  private double[] termsToAddSep;

  /**
   * Constructor for CoulombTensorGlobal.
   *
   * @param order The order of the tensor.
   */
  public CombinedTensorGlobal(int order) {
    super(order);
    this.termsToAdd = new double[order + 1];
    this.termsToAddSep = new double[order + 1];
  }

  /**
   * Accumulates onto existing terms. Assumes we add all the elements
   * onto the respective index on existing array. Implicitly adds coulomb
   * interaction.
   *
   * @param terms The terms to add.
   */
  public void addTerms(double[] terms) {
    assert (terms.length <= this.termsToAdd.length);
    for (int i = 0; i < terms.length; i++) {
      this.termsToAdd[i] += terms[i];
    }
  }

  /**
   * Reset the source terms.
   */
  public void resetSource() {
    this.termsToAdd = new double[this.termsToAdd.length];
    this.termsToAddSep = new double[this.termsToAdd.length];
  }

  /**
   * Generate source terms for the Challacombe et al. recursion.
   *
   * @param T000 Location to store the source terms.
   */
  @Override
  protected void source(double[] T000) {
    // Compute the normal Coulomb auxiliary term.
    super.source(T000); // Important that what is passed into here does not already have coulomb terms in it

    for (int i = 0; i < termsToAdd.length; i++) {
      T000[i] *= 1 * multiplier + termsToAdd[i]; // multiplier may make coulomb term negative
      T000[i] += termsToAddSep[i];
    }
  }

  /**
   * Add a multiplier to the Coulomb term.
   *
   * @param multiplier The multiplier to add.
   */
  public void addCoulombMultiplier(double multiplier) {
    this.multiplier = multiplier;
  }

  /**
   * Accumulates onto existing terms.
   *
   * @param terms The terms to add.
   */
  public void addTermsSeparate(double[] terms) {
    assert (terms.length <= this.termsToAddSep.length);
    for (int i = 0; i < terms.length; i++) {
      this.termsToAddSep[i] += terms[i];
    }
  }
}

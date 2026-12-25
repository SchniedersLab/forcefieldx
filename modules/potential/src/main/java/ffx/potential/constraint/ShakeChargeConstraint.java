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
package ffx.potential.constraint;

import ffx.numerics.Constraint;

import static ffx.utilities.Constants.KCAL_TO_GRAM_ANG2_PER_PS2;

public class ShakeChargeConstraint implements Constraint {
    final int nConstraints;
    final double tol;
    final int c;
    final double maxIters = 150;

    public ShakeChargeConstraint(int nConstraints, int c, double tol){
        this.nConstraints = nConstraints;
        this.c = c;
        this.tol = tol;
    }
    @Override
    public void applyConstraintToStep(final double[] xPrior, double[] xNew, final double[] masses, double tol){
    }

    /**
     * This method follows the SHAKE Charge Constraint laid out in Appendix B of
     * Donnini, Serena, et al. "Charge-neutral constant pH molecular dynamics simulations using a parsimonious proton buffer."
     * Journal of chemical theory and computation 12.3 (2016): 1040-1051.
     * https://pubs.acs.org/doi/epdf/10.1021/acs.jctc.5b01160
     * @param x
     * @param masses
     */
    public void applyChargeConstraintToStep(final double[] x, final double[] masses){
        boolean done = false;
        int iter = 0;
        while(!done){
            done = true;
            iter++;
            double totalLambda = 0.0;
            double totalInverseMass = 0.0;
            for (int i = 0; i < nConstraints; i++) {
                double lambda = Math.sin(x[i]) * Math.sin(x[i]);
                totalLambda += lambda;
                totalInverseMass += (1.0 / masses[i]);
            }
            double delta = totalLambda - c;
            if (Math.abs(delta) > tol) {
                done = false;
                double term = delta / totalInverseMass;
                for (int i = 0; i < nConstraints; i++) {
                    double g = -term * Math.sin(2 * x[i]);
                    // Scale constraint force by 0.01 was determined to improve convergence of constraint through testing
                    x[i] = x[i] - (g * -KCAL_TO_GRAM_ANG2_PER_PS2 / masses[i]) * 0.01;
                }
            }
            if(iter >= maxIters){
                throw new RuntimeException("SHAKE Charge Constraint -- Warning, Charge Constraint not Satisfied");
            }
        }
    }

    @Override
    public void applyConstraintToVelocities(final double[] x, double[] v, final double[] masses, double tol){

    }

    @Override
    public int[] constrainedAtomIndices() {
        return new int[0];
    }

    @Override
    public boolean constraintSatisfied(double[] x, double tol) {
        return false;
    }

    @Override
    public boolean constraintSatisfied(double[] x, double[] v, double xTol, double vTol) {
        return false;
    }

    @Override
    public int getNumDegreesFrozen() {
        return 0;
    }
}



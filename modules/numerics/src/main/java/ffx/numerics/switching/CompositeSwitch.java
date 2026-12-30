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
package ffx.numerics.switching;

import static java.lang.String.format;
import static org.apache.commons.math3.util.FastMath.abs;
import static org.apache.commons.math3.util.FastMath.min;

/**
 * The CompositeSwitch uses a primary switch in the middle, and then two secondary switches at the
 * ends of the path to smoothly switch to the primary switch. For example, one can smoothly
 * interpolate from 0/0/0 value/derivative/second derivative to a linear switch by multiplying the
 * linear switch by a MultiplicativeSwitch in the range 0-0.1.
 *
 * <p>At present, there is an assumption that x gets linearly scaled when passed to the secondary
 * switches. With the primary switch h(x) and the secondary switch f, the lower end is s(x) =
 * f(g(x))*h(x), where g(x) = (x - lb) / (lbPrimary - lb), and the upper end is s(x) = 1 -
 * f(g(x))*(1 - h(x)), where g(x) = (ub - x) / (ub - ubPrimary). If the first and second derivatives
 * of the secondary switches are zero at both of their bounds, then s(x) has continuous first and
 * second derivatives, which are zero at lb and ub.
 *
 * @author Jacob M. Litman
 * @author Michael J. Schnieders
 */
public class CompositeSwitch implements UnivariateSwitchingFunction {

  /**
   * The default secondary switch goes from 0 to 1 with zero first and second derivatives.
   */
  private static final UnivariateSwitchingFunction SECONDARY = new MultiplicativeSwitch(1.0, 0.0);

  /**
   * Primary switching function to be obeyed exactly in the middle.
   */
  private final UnivariateSwitchingFunction primaryFunction;
  /**
   * Secondary switching function used to interpolate smoothly (usually from 0/0/0) into
   * primaryFunction over lb to lbPrimary.
   */
  private final UnivariateSwitchingFunction startSwitch;
  /**
   * Secondary switching function used to interpolate smoothly from primaryFunction (usually to
   * 1/0/0) over ubPrimary to ub.
   */
  private final UnivariateSwitchingFunction endSwitch;
  /**
   * Lower bound of the primary switch/upper bound of the start switch.
   */
  private final double lbPrimary;
  /**
   * Upper bound of the primary switch/lower bound of the end switch.
   */
  private final double ubPrimary;
  /**
   * Overall lower bound of the CompositeSwitch.
   */
  private final double lb;
  /**
   * Overall upper bound of the CompositeSwitch.
   */
  private final double ub;

  // Derivatives of the scaled variables with respect to x are multLB from lb to lbPrimary and -multUB
  // from ubPrimary to ub.
  private final double multLB;
  private final double multUB;

  /**
   * Builds a switch that uses MultiplicativeSwitches at the ends (0-0.1, 0.9-1.0) to smoothly
   * interpolate a linear switch between 0 and 1 with smooth 1'st and 2'nd derivatives. Will not be
   * quite linear from 0-0.1 and 0.9-1.0.
   */
  public CompositeSwitch() {
    this(new PowerSwitch());
  }

  /**
   * Builds a switch that uses MultiplicativeSwitches at the ends (0-0.1, 0.9-1.0) to smoothly
   * interpolate a provided switch between 0 and 1 with smooth 1'st and 2'nd derivatives.
   *
   * @param primary Primary switch to obey exactly from 0.1-0.9.
   */
  public CompositeSwitch(UnivariateSwitchingFunction primary) {
    this(primary, SECONDARY, SECONDARY, 0.1, 0.9);
  }

  /**
   * Builds a composite switch between 0 and 1.
   *
   * @param primary   Primary switch to obey exactly from lbPrimary to ubPrimary.
   * @param start     Switch to interpolate from 0 to primary between 0 and lbPrimary; assumed to
   *                  internally function from 0-1.
   * @param end       Switch to interpolate from primary to 1.0 between ubPrimary and 1; assumed to
   *                  internally function from 0-1.
   * @param lbPrimary Value at which primary should begin to be obeyed exactly.
   * @param ubPrimary Value at which primary should stop being obeyed exactly.
   */
  public CompositeSwitch(UnivariateSwitchingFunction primary, UnivariateSwitchingFunction start,
                         UnivariateSwitchingFunction end, double lbPrimary, double ubPrimary) {
    this(primary, start, end, lbPrimary, ubPrimary, 0, 1);
  }

  /**
   * Builds a composite switch between lb and ub.
   *
   * @param primary   Primary switch to obey exactly from lbPrimary to ubPrimary.
   * @param start     Switch to interpolate from 0 to primary between lb and lbPrimary; assumed to
   *                  internally function from 0-1.
   * @param end       Switch to interpolate from primary to 1.0 between ubPrimary and ub; assumed to
   *                  internally function from 0-1.
   * @param lbPrimary Value at which primary should begin to be obeyed exactly.
   * @param ubPrimary Value at which primary should stop being obeyed exactly.
   * @param lb        Overall lower bound of the CompositeSwitch.
   * @param ub        Overall upper bound of the CompositeSwitch.
   */
  public CompositeSwitch(UnivariateSwitchingFunction primary, UnivariateSwitchingFunction start,
                         UnivariateSwitchingFunction end, double lbPrimary, double ubPrimary, double lb, double ub) {
    if (lbPrimary > ubPrimary) {
      throw new IllegalArgumentException(
          format(
              " Lower primary bound %10.4g was greater than upper primary bound %10.4g",
              lbPrimary, ubPrimary));
    }
    if (lb > ub) {
      throw new IllegalArgumentException(
          format(" Lower bound %10.4g was greater than upper bound %10.4g", lb, ub));
    }
    if (!(lb < lbPrimary && ub > ubPrimary)) {
      throw new IllegalArgumentException(
          format(" The primary bounds %10.4g-%10.4g were not inside the overall bounds %10.4g-%10.4g",
              lbPrimary, ubPrimary, lb, ub));
    }

    primaryFunction = primary;
    startSwitch = start;
    endSwitch = end;
    this.lbPrimary = lbPrimary;
    this.ubPrimary = ubPrimary;
    this.lb = lb;
    this.ub = ub;

    multLB = 1.0 / (lbPrimary - lb);
    multUB = 1.0 / (ub - ubPrimary);
  }

  @Override
  public boolean constantOutsideBounds() {
    return startSwitch.constantOutsideBounds() && endSwitch.constantOutsideBounds();
  }

  @Override
  public double firstDerivative(double x) throws IllegalArgumentException {
    if (x < lbPrimary) {
      return fdLower(x);
    } else if (x > ubPrimary) {
      return fdUpper(x);
    } else {
      return primaryFunction.firstDerivative(x);
    }
  }

  /**
   * All derivatives that are zero for both secondary switches are zero, independent of the primary
   * switch.
   *
   * @return Maximum order that is guaranteed to be zero at both bounds.
   */
  @Override
  public int getHighestOrderZeroDerivative() {
    return min(startSwitch.getHighestOrderZeroDerivative(),
        endSwitch.getHighestOrderZeroDerivative());
  }

  @Override
  public double getOneBound() {
    return ub;
  }

  @Override
  public double getZeroBound() {
    return lb;
  }

  @Override
  public double nthDerivative(double x, int order) throws IllegalArgumentException {
    return switch (order) {
      case 0 -> valueAt(x);
      case 1 -> firstDerivative(x);
      case 2 -> secondDerivative(x);
      default -> throw new IllegalArgumentException(
          " Composite switches do not yet have support for arbitrary derivatives");
    };
  }

  @Override
  public double secondDerivative(double x) throws IllegalArgumentException {
    if (x < lbPrimary) {
      return sdLower(x);
    } else if (x > ubPrimary) {
      return sdUpper(x);
    } else {
      return primaryFunction.secondDerivative(x);
    }
  }

  /**
   * The primary switch must be symmetric about the center of the overall range, and both ends must use
   * the same secondary switch over ranges of the same size.
   *
   * @return true if the sum of the two values is guaranteed to be one.
   */
  @Override
  public boolean symmetricToUnity() {
    double tolerance = 1.0e-12 * (ub - lb);
    return primaryFunction.symmetricToUnity()
        && abs(primaryFunction.getZeroBound() - lb + primaryFunction.getOneBound() - ub) < tolerance
        && startSwitch.equals(endSwitch)
        && abs((lbPrimary - lb) - (ub - ubPrimary)) < tolerance;
  }

  @Override
  public String toString() {
    StringBuilder sb = new StringBuilder(
        format(" Composite switch with overall range %12.5g-%12.5g, "
            + "with an inner range %12.5g-%12.5g", lb, ub, lbPrimary, ubPrimary));
    sb.append("\n Primary switch: ").append(primaryFunction.toString());
    sb.append("\n Start switch:   ").append(startSwitch.toString());
    sb.append("\n End switch:     ").append(endSwitch.toString());
    return sb.toString();
  }

  @Override
  public boolean validOutsideBounds() {
    return constantOutsideBounds() || (primaryFunction.validOutsideBounds()
        && startSwitch.validOutsideBounds() && endSwitch.validOutsideBounds());
  }

  @Override
  public double valueAt(double x) throws IllegalArgumentException {
    if (x < lbPrimary) {
      return valLower(x);
    } else if (x > ubPrimary) {
      return valUpper(x);
    } else {
      return primaryFunction.valueAt(x);
    }
  }

  /**
   * Scale x from lb to lbPrimary into the range 0 to 1.
   *
   * @param x x value between lb and lbPrimary.
   * @return Argument of the start switch.
   */
  private double lbX(double x) {
    return (x - lb) * multLB;
  }

  /**
   * Scale x from ub to ubPrimary into the range 0 to 1.
   *
   * @param x x value between ubPrimary and ub.
   * @return Argument of the end switch.
   */
  private double ubX(double x) {
    return (ub - x) * multUB;
  }

  /**
   * Value from lb to lbPrimary.
   *
   * @param x x value to evaluate.
   * @return f(x) using both startSwitch and primary function.
   */
  private double valLower(double x) {
    return startSwitch.valueAt(lbX(x)) * primaryFunction.valueAt(x);
  }

  /**
   * Value from ubPrimary to ub.
   *
   * @param x x value to evaluate.
   * @return f(x) using both endSwitch and primary function.
   */
  private double valUpper(double x) {
    return 1.0 - endSwitch.valueAt(ubX(x)) * (1.0 - primaryFunction.valueAt(x));
  }

  private double fdLower(double x) {
    double swX = lbX(x);
    double val = primaryFunction.firstDerivative(x) * startSwitch.valueAt(swX);
    val += primaryFunction.valueAt(x) * startSwitch.firstDerivative(swX) * multLB;
    return val;
  }

  private double fdUpper(double x) {
    double swX = ubX(x);
    double val = primaryFunction.firstDerivative(x) * endSwitch.valueAt(swX);
    val += (1.0 - primaryFunction.valueAt(x)) * endSwitch.firstDerivative(swX) * multUB;
    return val;
  }

  private double sdLower(double x) {
    double swX = lbX(x);
    double val = primaryFunction.secondDerivative(x) * startSwitch.valueAt(swX);
    val += 2.0 * primaryFunction.firstDerivative(x) * startSwitch.firstDerivative(swX) * multLB;
    val += primaryFunction.valueAt(x) * startSwitch.secondDerivative(swX) * multLB * multLB;
    return val;
  }

  private double sdUpper(double x) {
    double swX = ubX(x);
    double val = primaryFunction.secondDerivative(x) * endSwitch.valueAt(swX);
    val -= 2.0 * primaryFunction.firstDerivative(x) * endSwitch.firstDerivative(swX) * multUB;
    val -= (1.0 - primaryFunction.valueAt(x)) * endSwitch.secondDerivative(swX) * multUB * multUB;
    return val;
  }
}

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

import static java.lang.Math.PI;
import static java.lang.Math.abs;
import static java.lang.Math.max;
import static java.lang.Math.sin;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.function.DoubleUnaryOperator;
import org.junit.Test;

/**
 * Checks the derivatives, bounds and reported properties of the switching functions, and that the
 * factory uses all parameters.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class SwitchingFunctionsTest extends FFXTest {

  /**
   * Functions that go from zero to one (or back), including ones where the variable is scaled.
   */
  private static final UnivariateSwitchingFunction[] SWITCHES = {
      new PowerSwitch(), new PowerSwitch(1.0, 2.0), new PowerSwitch(1.0, 2.5), new PowerSwitch(0.5, 3.0),
      new PowerSwitch(2.0, 1.0), new PowerSwitch(2.0, 4.0), new PowerSwitch(0.4, 1.5),
      new LinearDerivativeSwitch(),
      new SquaredTrigSwitch(false), new SquaredTrigSwitch(true),
      new SquaredTrigSwitch(0.7, false), new SquaredTrigSwitch(3.0, true),
      new MultiplicativeSwitch(), new MultiplicativeSwitch(0.0, 1.0),
      new MultiplicativeSwitch(1.5, 0.5), new MultiplicativeSwitch(5.0, 7.0),
      new BellCurveSwitch(), new BellCurveSwitch(0.4, 0.5), new BellCurveSwitch(-1.0, 3.0),
      new CompositeSwitch(), new CompositeSwitch(new PowerSwitch(1.0, 2.0)),
      new CompositeSwitch(new PowerSwitch(0.5, 1.0), new MultiplicativeSwitch(1.0, 0.0),
          new SquaredTrigSwitch(false), 0.5, 1.7, 0.0, 2.0)};

  /**
   * The value is zero and one at the respective bounds.
   */
  @Test
  public void testBounds() {
    for (UnivariateSwitchingFunction f : SWITCHES) {
      assertEquals(f + " zero bound", 0.0, f.valueAt(f.getZeroBound()), 1.0e-10);
      assertEquals(f + " one bound", 1.0, f.valueAt(f.getOneBound()), 1.0e-10);
    }
  }

  /**
   * Without parameters, all functions of lambda go from zero at 0 to one at 1.
   */
  @Test
  public void testDefaultDirection() {
    for (UnivariateSwitchingFunction f : new UnivariateSwitchingFunction[] {new PowerSwitch(),
        new LinearDerivativeSwitch(), new SquaredTrigSwitch(false), new MultiplicativeSwitch(),
        new CompositeSwitch()}) {
      assertEquals(f.toString(), 0.0, f.getZeroBound(), 0.0);
      assertEquals(f.toString(), 1.0, f.getOneBound(), 1.0e-15);
      assertEquals(f.toString(), 0.0, f.valueAt(0.0), 1.0e-15);
      assertEquals(f.toString(), 1.0, f.valueAt(1.0), 1.0e-15);
      for (double x = 0.05; x < 1.0; x += 0.1) {
        assertTrue(f.toString(), f.firstDerivative(x) > 0.0);
      }
    }
  }

  /**
   * Each derivative is the slope of the one before, for the direct methods and nthDerivative.
   */
  @Test
  public void testDerivatives() {
    for (UnivariateSwitchingFunction f : SWITCHES) {
      int maxOrder = f instanceof CompositeSwitch ? 2 : 6;
      double lower = Math.min(f.getZeroBound(), f.getOneBound());
      double range = abs(f.getOneBound() - f.getZeroBound());
      // Include the second half of the bell curve.
      double end = f instanceof BellCurveSwitch ? 1.93 : 0.97;
      // The finite differences at these points do not extend beyond a bound or joint.
      for (double t = 0.03; t < end; t += 0.0673) {
        double x = lower + t * range;
        compareSlope(f + " first derivative", f::valueAt, x, range, f.firstDerivative(x));
        compareSlope(f + " second derivative", f::firstDerivative, x, range, f.secondDerivative(x));
        assertEquals(f.toString(), f.firstDerivative(x), f.nthDerivative(x, 1), 1.0e-12);
        assertEquals(f.toString(), f.secondDerivative(x), f.nthDerivative(x, 2),
            1.0e-12 * max(1.0, abs(f.secondDerivative(x))));
        for (int order = 3; order <= maxOrder; order++) {
          int previous = order - 1;
          compareSlope(f + " derivative " + order, y -> f.nthDerivative(y, previous), x, range,
              f.nthDerivative(x, order));
        }
      }
    }
  }

  /**
   * Compare a derivative to a fourth order central difference.
   */
  private static void compareSlope(String message, DoubleUnaryOperator f, double x, double range,
      double expected) {
    double h = 1.0e-3 * range;
    double slope = (8.0 * (f.applyAsDouble(x + h) - f.applyAsDouble(x - h))
        - (f.applyAsDouble(x + 2.0 * h) - f.applyAsDouble(x - 2.0 * h))) / (12.0 * h);
    assertEquals(message + " at " + x, slope, expected, 1.0e-4 * max(1.0, abs(slope)));
  }

  /**
   * The derivatives reported to be zero at the bounds are zero.
   */
  @Test
  public void testZeroDerivatives() {
    for (UnivariateSwitchingFunction f : SWITCHES) {
      int maxOrder = f instanceof CompositeSwitch ? 2 : 6;
      for (int order = 1; order <= maxOrder; order++) {
        if (order <= f.getHighestOrderZeroDerivative()) {
          assertEquals(f + " order " + order, 0.0, f.nthDerivative(f.getOneBound(), order), 1.0e-9);
          assertEquals(f + " order " + order, 0.0, f.nthDerivative(f.getZeroBound(), order), 1.0e-9);
        }
        if (order <= f.highestOrderZeroDerivativeAtZeroBound()) {
          assertEquals(f + " order " + order, 0.0, f.nthDerivative(f.getZeroBound(), order), 1.0e-9);
        }
      }
    }
    // The derivatives of x^beta are zero at x = 0 for all orders below beta.
    assertEquals(0, new PowerSwitch(1.0, 0.5).highestOrderZeroDerivativeAtZeroBound());
    assertEquals(0, new PowerSwitch(1.0, 1.0).highestOrderZeroDerivativeAtZeroBound());
    assertEquals(1, new PowerSwitch(1.0, 1.5).highestOrderZeroDerivativeAtZeroBound());
    assertEquals(1, new PowerSwitch(1.0, 2.0).highestOrderZeroDerivativeAtZeroBound());
    assertEquals(2, new PowerSwitch(1.0, 2.5).highestOrderZeroDerivativeAtZeroBound());
    assertEquals(3, new PowerSwitch(1.0, 4.0).highestOrderZeroDerivativeAtZeroBound());
  }

  /**
   * A function that is symmetric to unity satisfies f(lb + d) + f(ub - d) = 1.
   */
  @Test
  public void testSymmetricToUnity() {
    for (UnivariateSwitchingFunction f : SWITCHES) {
      double zero = f.getZeroBound();
      double one = f.getOneBound();
      double maxError = 0.0;
      for (double t = 0.0; t <= 1.0; t += 0.01) {
        double d = t * (one - zero);
        maxError = max(maxError, abs(f.valueAt(zero + d) + f.valueAt(one - d) - 1.0));
      }
      assertEquals(f + " largest error " + maxError, maxError < 1.0e-8, f.symmetricToUnity());
    }
    assertFalse(new ConstantSwitch().symmetricToUnity());
    assertTrue(new ConstantSwitch(0.5).symmetricToUnity());
  }

  /**
   * The quintic, and functions based on it, are constant outside their range.
   */
  @Test
  public void testOutsideBounds() {
    // The arguments are the lower end of the range and the value below it, and the same for the upper end.
    checkOutsideBounds(new MultiplicativeSwitch(), 0.0, 0.0, 1.0, 1.0);
    checkOutsideBounds(new MultiplicativeSwitch(0.8, 0.2), 0.2, 0.0, 0.8, 1.0);
    checkOutsideBounds(new MultiplicativeSwitch(0.2, 0.8), 0.2, 1.0, 0.8, 0.0);
    checkOutsideBounds(new BellCurveSwitch(0.5, 0.2), 0.4, 0.0, 0.6, 0.0);
    checkOutsideBounds(new CompositeSwitch(), 0.0, 0.0, 1.0, 1.0);
  }

  private static void checkOutsideBounds(UnivariateSwitchingFunction f, double lower,
      double lowerValue, double upper, double upperValue) {
    assertTrue(f.toString(), f.constantOutsideBounds());
    assertTrue(f.toString(), f.validOutsideBounds());
    for (double d : new double[] {1.0e-12, 0.1, 1.0, 10.0}) {
      assertEquals(f.toString(), lowerValue, f.valueAt(lower - d), 0.0);
      assertEquals(f.toString(), upperValue, f.valueAt(upper + d), 0.0);
      for (double x : new double[] {lower - d, upper + d}) {
        assertEquals(f.toString(), 0.0, f.firstDerivative(x), 0.0);
        assertEquals(f.toString(), 0.0, f.secondDerivative(x), 0.0);
        assertEquals(f.toString(), 0.0, f.nthDerivative(x, 2), 0.0);
      }
    }
  }

  /**
   * The quintic is 1 at a and 0 at b in either direction.
   */
  @Test
  public void testMultiplicativeSwitch() {
    // A van der Waals taper from 10.8 to 12 Angstroms.
    MultiplicativeSwitch f = new MultiplicativeSwitch(10.8, 12.0);
    assertEquals(10.8, f.getSwitchStart(), 0.0);
    assertEquals(12.0, f.getSwitchEnd(), 0.0);
    assertEquals(10.8, f.getOneBound(), 0.0);
    assertEquals(12.0, f.getZeroBound(), 0.0);
    for (double t = 0.0; t <= 1.0; t += 0.05) {
      double r = 12.0 - 1.2 * t;
      double r2 = r * r;
      double expected = t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
      double slope = -30.0 * t * t * (1.0 - t) * (1.0 - t) / 1.2;
      assertEquals(expected, f.valueAt(r), 1.0e-8);
      assertEquals(expected, f.taper(r, r2, r2 * r, r2 * r2, r2 * r2 * r), 1.0e-8);
      assertEquals(slope, f.firstDerivative(r), 1.0e-8);
      assertEquals(slope, f.dtaper(r, r2, r2 * r, r2 * r2), 1.0e-8);
    }
  }

  /**
   * The bell curve is zero at both ends and one in the middle.
   */
  @Test
  public void testBellCurveSwitch() {
    BellCurveSwitch f = new BellCurveSwitch(0.4, 0.5);
    assertEquals(0.15, f.getZeroBound(), 1.0e-15);
    assertEquals(0.4, f.getOneBound(), 1.0e-15);
    assertEquals(0.0, f.valueAt(0.15), 1.0e-10);
    assertEquals(0.5, f.valueAt(0.275), 1.0e-10);
    assertEquals(1.0, f.valueAt(0.4), 1.0e-10);
    assertEquals(0.5, f.valueAt(0.525), 1.0e-10);
    assertEquals(0.0, f.valueAt(0.65), 1.0e-10);
    // The slope of the quintic is 15/8 divided by its range, which is 0.25.
    assertEquals(7.5, f.firstDerivative(0.275), 1.0e-10);
    assertEquals(-7.5, f.firstDerivative(0.525), 1.0e-10);
    assertThrows(IllegalArgumentException.class, () -> new BellCurveSwitch(0.5, 0.0));
    assertThrows(IllegalArgumentException.class, () -> new BellCurveSwitch(0.5, -1.0));
  }

  /**
   * The composite follows the primary switch in the middle, is smooth where the pieces meet, and
   * ends at zero and one with zero first and second derivatives.
   */
  @Test
  public void testCompositeSwitch() {
    CompositeSwitch linear = new CompositeSwitch();
    CompositeSwitch quadratic = new CompositeSwitch(new PowerSwitch(1.0, 2.0));
    for (double x = 0.1; x <= 0.9; x += 0.05) {
      assertEquals(x, linear.valueAt(x), 1.0e-14);
      assertEquals(1.0, linear.firstDerivative(x), 1.0e-12);
      assertEquals(x * x, quadratic.valueAt(x), 1.0e-14);
    }
    for (CompositeSwitch f : new CompositeSwitch[] {linear, quadratic}) {
      double d = 1.0e-9;
      for (double joint : new double[] {0.1, 0.9}) {
        assertEquals(f.valueAt(joint - d), f.valueAt(joint + d), 1.0e-7);
        assertEquals(f.firstDerivative(joint - d), f.firstDerivative(joint + d), 1.0e-6);
        assertEquals(f.secondDerivative(joint - d), f.secondDerivative(joint + d), 1.0e-4);
      }
      for (double bound : new double[] {0.0, 1.0}) {
        assertEquals(bound, f.valueAt(bound), 1.0e-14);
        assertEquals(0.0, f.firstDerivative(bound), 1.0e-12);
        assertEquals(0.0, f.secondDerivative(bound), 1.0e-10);
      }
      // The slope stays positive.
      double previous = 0.0;
      for (double x = 0.01; x <= 1.0; x += 0.01) {
        double value = f.valueAt(x);
        assertTrue(f + " at " + x, value > previous);
        previous = value;
      }
    }
    UnivariateSwitchingFunction p = new PowerSwitch();
    UnivariateSwitchingFunction m = new MultiplicativeSwitch();
    // The primary range must be inside the overall range.
    assertThrows(IllegalArgumentException.class, () -> new CompositeSwitch(p, m, m, 0.6, 0.4));
    assertThrows(IllegalArgumentException.class, () -> new CompositeSwitch(p, m, m, 0.0, 0.9));
    assertThrows(IllegalArgumentException.class, () -> new CompositeSwitch(p, m, m, 0.1, 1.0));
    assertThrows(IllegalArgumentException.class, () -> new CompositeSwitch(p, m, m, 0.1, 0.9, 1.0, 0.0));
  }

  /**
   * A constant has no switching behavior.
   */
  @Test
  public void testConstantSwitch() {
    ConstantSwitch f = new ConstantSwitch(0.7);
    for (double x : new double[] {-1.0, 0.0, 0.5, 2.0}) {
      assertEquals(0.7, f.valueAt(x), 0.0);
      assertEquals(0.0, f.firstDerivative(x), 0.0);
      assertEquals(0.0, f.secondDerivative(x), 0.0);
      assertEquals(0.0, f.nthDerivative(x, 3), 0.0);
    }
    // Being constant outside the bounds implies being valid there.
    assertTrue(new ConstantSwitch().constantOutsideBounds());
    assertTrue(new ConstantSwitch().validOutsideBounds());
    assertFalse(new ConstantSwitch(2.0).validOutsideBounds());
  }

  /**
   * Power switches need a positive multiplier and exponent.
   */
  @Test
  public void testPowerSwitchArguments() {
    assertThrows(IllegalArgumentException.class, () -> new PowerSwitch(0.0, 1.0));
    assertThrows(IllegalArgumentException.class, () -> new PowerSwitch(-1.0, 1.0));
    assertThrows(IllegalArgumentException.class, () -> new PowerSwitch(1.0, 0.0));
    assertThrows(IllegalArgumentException.class, () -> new PowerSwitch(1.0, -2.0));
    assertThrows(IllegalArgumentException.class, () -> new PowerSwitch(1.0, Double.NaN));
  }

  /**
   * The factory supports each function with and without parameters.
   */
  @Test
  public void testFactory() {
    double x = 0.3;
    double quintic = x * x * x * (10.0 + x * (-15.0 + 6.0 * x));
    double sinSquared = sin(0.5 * PI * x) * sin(0.5 * PI * x);
    checkFactory("CONSTANT", x, 1.0);
    checkFactory("none", x, 1.0);
    checkFactory("LINEAR", x, x);
    checkFactory("LINEAR 0.5", x, 0.5 * x);
    checkFactory("QUADRATIC", x, x * x);
    checkFactory("CUBIC 2.0", x, 8.0 * x * x * x);
    checkFactory("POWER", x, x);
    checkFactory("POWER 2.0", x, x * x);
    checkFactory("POWER 2.0 0.5", x, 0.25 * x * x);
    checkFactory("LINEAR-DERIVATIVE", x, 2.0 * x - x * x);
    checkFactory("TRIG", x, sinSquared);
    checkFactory("TRIG true", x, 1.0 - sinSquared);
    checkFactory("TRIG false 0.7", x, sin(0.7 * x) * sin(0.7 * x));
    checkFactory("MULTIPLICATIVE", x, quintic);
    checkFactory("PENTIC_HERMITE", x, quintic);
    // The parameters are where the function is zero and one.
    checkFactory("MULTIPLICATIVE 0.0 1.0", x, quintic);
    checkFactory("MULTIPLICATIVE 1.0 0.0", x, 1.0 - quintic);
    checkFactory("MULTIPLICATIVE 0.0 0.6", x, 0.5);
    // The parameters are the midpoint and the full width.
    checkFactory("BELL", 0.25, 0.5);
    checkFactory("BELL 0.3", x, 1.0);
    checkFactory("BELL 0.4 0.4", x, 0.5);

    for (String text : new String[] {"SQUARE", "", "MULTIPLICATIVE 0.5"}) {
      assertThrows(text, IllegalArgumentException.class,
          () -> UnivariateFunctionFactory.parseUSF(text.split(" ")));
    }
    // There is no function after the offset.
    assertThrows(IllegalArgumentException.class,
        () -> UnivariateFunctionFactory.parseUSF(new String[] {"0.0", "1.0"}, 2));
  }

  private static void checkFactory(String text, double x, double expected) {
    UnivariateSwitchingFunction f = UnivariateFunctionFactory.parseUSF(text.split(" "));
    assertEquals(text, expected, f.valueAt(x), 1.0e-12);
    // The description can follow other tokens.
    f = UnivariateFunctionFactory.parseUSF(("0.0 1.0 " + text).split(" "), 2);
    assertEquals(text, expected, f.valueAt(x), 1.0e-12);
  }
}

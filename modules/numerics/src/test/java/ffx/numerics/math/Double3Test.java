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
package ffx.numerics.math;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertNotSame;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import ffx.utilities.FFXTest;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

/**
 * Tests for {@link Double3}. A method without the "I" suffix returns a new Double3 and leaves its operands
 * alone; a method with the "I" suffix stores its result in the Double3 it is called on and returns that
 * same object.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class Double3Test extends FFXTest {

  private static final double TOLERANCE = 1.0e-14;

  private Locale locale;

  @Before
  public void setUsLocale() {
    // The String description uses the default locale to format numbers.
    locale = Locale.getDefault();
    Locale.setDefault(Locale.US);
  }

  @After
  public void restoreLocale() {
    Locale.setDefault(locale);
  }

  private static Double3 a() {
    return new Double3(1.0, 2.0, 3.0);
  }

  private static Double3 b() {
    return new Double3(4.0, 5.0, 6.0);
  }

  private static void assertDouble3(String message, double[] expected, Double3 actual) {
    assertArrayEquals(message, expected, actual.get(), 0.0);
  }

  @Test
  public void testConstructors() {
    assertDouble3("Default", new double[] {0.0, 0.0, 0.0}, new Double3());
    assertDouble3("Elements", new double[] {1.0, 2.0, 3.0}, new Double3(1.0, 2.0, 3.0));

    // The array is copied, and only its first three elements are used.
    double[] array = {1.0, 2.0, 3.0, 4.0};
    Double3 d = new Double3(array);
    array[0] = 99.0;
    assertDouble3("From an array", new double[] {1.0, 2.0, 3.0}, d);
    assertEquals(3, d.get().length);
  }

  @Test
  public void testAccessors() {
    Double3 d = new Double3(1.0, 2.0, 3.0);
    assertEquals(1.0, d.x(), 0.0);
    assertEquals(2.0, d.y(), 0.0);
    assertEquals(3.0, d.z(), 0.0);
    assertEquals(1.0, d.get(0), 0.0);
    assertEquals(2.0, d.get(1), 0.0);
    assertEquals(3.0, d.get(2), 0.0);
    // get() is the internal array, not a copy.
    assertSame(d.get(), d.get());
    d.get()[1] = 20.0;
    assertEquals(20.0, d.y(), 0.0);
    assertEquals(" [       1.00000000      20.00000000       3.00000000 ]", d.toString());
  }

  @Test
  public void testCopyAndSet() {
    Double3 a = a();
    Double3 copy = a.copy();
    assertNotSame(a, copy);
    assertNotSame(a.get(), copy.get());
    assertDouble3("Copy", new double[] {1.0, 2.0, 3.0}, copy);
    copy.set(7.0, 8.0, 9.0);
    assertDouble3("The original should not change.", new double[] {1.0, 2.0, 3.0}, a);

    Double3 d = new Double3();
    assertSame(d, d.set(4.0, 5.0, 6.0));
    assertDouble3("Set elements", new double[] {4.0, 5.0, 6.0}, d);

    double[] array = {7.0, 8.0, 9.0};
    assertSame(d, d.set(array));
    array[0] = -1.0;
    assertDouble3("Set from an array copies it.", new double[] {7.0, 8.0, 9.0}, d);

    Double3 other = b();
    assertSame(d, d.set(other));
    assertNotSame(other.get(), d.get());
    other.set(0.0, 0.0, 0.0);
    assertDouble3("Set from a Double3 copies it.", new double[] {4.0, 5.0, 6.0}, d);
    d.set(d);
    assertDouble3("Setting a Double3 to itself.", new double[] {4.0, 5.0, 6.0}, d);
  }

  /** The operations that return a new Double3 leave the operands unchanged. */
  @Test
  public void testNewResults() {
    Double3 a = a();
    Double3 b = b();
    Double3[] results = {a.add(b), a.sub(b), a.X(b), a.scale(-2.0), a.square(), a.sqrt(), a.fma(2.0, b), a.normalize()};
    double[][] expected = {
        {5.0, 7.0, 9.0},
        {-3.0, -3.0, -3.0},
        {-3.0, 6.0, -3.0},
        {-2.0, -4.0, -6.0},
        {1.0, 4.0, 9.0},
        {1.0, Math.sqrt(2.0), Math.sqrt(3.0)},
        {6.0, 9.0, 12.0},
        {1.0 / Math.sqrt(14.0), 2.0 / Math.sqrt(14.0), 3.0 / Math.sqrt(14.0)}
    };
    for (int i = 0; i < results.length; i++) {
      assertArrayEquals("Result " + i, expected[i], results[i].get(), TOLERANCE);
      assertNotSame("Result " + i + " should be a new Double3.", a, results[i]);
      assertNotSame("Result " + i + " should be a new Double3.", b, results[i]);
      assertNotSame("Result " + i + " should have its own array.", a.get(), results[i].get());
    }
    assertDouble3("a should not change.", new double[] {1.0, 2.0, 3.0}, a);
    assertDouble3("b should not change.", new double[] {4.0, 5.0, 6.0}, b);
  }

  /** The operations with the "I" suffix store the result in the Double3 and return it. */
  @Test
  public void testInPlaceResults() {
    Double3 d = a();
    assertSame(d, d.addI(b()));
    assertDouble3("addI", new double[] {5.0, 7.0, 9.0}, d);

    d = a();
    assertSame(d, d.subI(b()));
    assertDouble3("subI", new double[] {-3.0, -3.0, -3.0}, d);

    d = a();
    assertSame(d, d.XI(b()));
    assertDouble3("XI", new double[] {-3.0, 6.0, -3.0}, d);

    d = a();
    assertSame(d, d.scaleI(-2.0));
    assertDouble3("scaleI", new double[] {-2.0, -4.0, -6.0}, d);

    d = a();
    assertSame(d, d.squareI());
    assertDouble3("squareI", new double[] {1.0, 4.0, 9.0}, d);

    d = new Double3(1.0, 4.0, 9.0);
    assertSame(d, d.sqrtI());
    assertDouble3("sqrtI", new double[] {1.0, 2.0, 3.0}, d);

    d = a();
    assertSame(d, d.fmaI(2.0, b()));
    assertDouble3("fmaI", new double[] {6.0, 9.0, 12.0}, d);

    d = new Double3(3.0, 4.0, 12.0);
    assertSame(d, d.normalizeI());
    assertArrayEquals("normalizeI", new double[] {3.0 / 13.0, 4.0 / 13.0, 12.0 / 13.0}, d.get(), TOLERANCE);
  }

  /** The Double3 can be its own argument. */
  @Test
  public void testInPlaceWithItself() {
    Double3 d = a();
    d.addI(d);
    assertDouble3("a + a", new double[] {2.0, 4.0, 6.0}, d);
    d = a();
    d.subI(d);
    assertDouble3("a - a", new double[] {0.0, 0.0, 0.0}, d);
    d = a();
    d.XI(d);
    assertDouble3("a x a", new double[] {0.0, 0.0, 0.0}, d);
    d = a();
    d.fmaI(2.0, d);
    assertDouble3("a * 2 + a", new double[] {3.0, 6.0, 9.0}, d);
  }

  @Test
  public void testScalars() {
    Double3 a = a();
    Double3 b = b();
    assertEquals(32.0, a.dot(b), 0.0);
    assertEquals(14.0, a.length2(), 0.0);
    assertEquals(Math.sqrt(14.0), a.length(), TOLERANCE);
    assertEquals(27.0, a.dist2(b), 0.0);
    assertEquals(Math.sqrt(27.0), a.dist(b), TOLERANCE);
    assertEquals(Math.acos(32.0 / Math.sqrt(14.0 * 77.0)), a.angle(b), 1.0e-12);
    assertEquals(Math.PI / 2, new Double3(1.0, 0.0, 0.0).angle(new Double3(0.0, 3.0, 0.0)), TOLERANCE);
    assertEquals(1.0, a.normalize().length(), TOLERANCE);
    assertDouble3("The operands should not change.", new double[] {1.0, 2.0, 3.0}, a);
  }

  @Test
  public void testSquareRootOfNegativeIsNaN() {
    Double3 d = new Double3(-1.0, 4.0, 9.0).sqrt();
    assertTrue(Double.isNaN(d.x()));
    assertEquals(2.0, d.y(), 0.0);
    assertEquals(3.0, d.z(), 0.0);
  }

  /** Equal elements make equal objects: reflexive, symmetric, transitive, and never equal to null. */
  @Test
  public void testEquals() {
    Double3 a = a();
    Double3 same = new Double3(1.0, 2.0, 3.0);
    Double3 copy = a.copy();
    assertTrue("Reflexive", a.equals(a));
    assertTrue("Equal elements", a.equals(same));
    assertTrue("Symmetric", same.equals(a));
    assertTrue("Transitive", same.equals(copy) && a.equals(copy));
    assertFalse("Not equal to null", a.equals(null));
    assertFalse("Not equal to another type", a.equals("1 2 3"));
    assertFalse("Not equal to a Float3", a.equals(new Float3(1.0f, 2.0f, 3.0f)));
    assertFalse("A Float3 is not equal to a Double3", new Float3(1.0f, 2.0f, 3.0f).equals(a));

    // Each element is compared.
    assertNotEquals(a, new Double3(9.0, 2.0, 3.0));
    assertNotEquals(a, new Double3(1.0, 9.0, 3.0));
    assertNotEquals(a, new Double3(1.0, 2.0, 9.0));
    assertNotEquals(a, new Double3(1.0, 2.0, Math.nextUp(3.0)));
    assertNotEquals("The order of the elements matters.", a, new Double3(3.0, 2.0, 1.0));

    // The elements are compared as Arrays.equals does: NaN equals itself and 0.0 is not -0.0.
    assertEquals(new Double3(Double.NaN, 1.0, 2.0), new Double3(Double.NaN, 1.0, 2.0));
    assertNotEquals(new Double3(0.0, 1.0, 2.0), new Double3(-0.0, 1.0, 2.0));

    // A change to one object changes the result.
    same.set(1.0, 2.0, 4.0);
    assertNotEquals(a, same);
    same.set(1.0, 2.0, 3.0);
    assertEquals(a, same);
  }

  @Test
  public void testHashCode() {
    Double3 a = a();
    assertEquals("Equal objects have equal hash codes.", a.hashCode(), new Double3(1.0, 2.0, 3.0).hashCode());
    assertEquals(a.hashCode(), a.copy().hashCode());
    assertEquals(a.hashCode(), a.hashCode());
    assertEquals(new Double3(Double.NaN, 1.0, 2.0).hashCode(), new Double3(Double.NaN, 1.0, 2.0).hashCode());
    assertNotEquals("Elements should affect the hash code.", a.hashCode(), new Double3(3.0, 2.0, 1.0).hashCode());

    // Hash-based collections find a Double3 by value.
    Set<Double3> set = new HashSet<>();
    assertTrue(set.add(a));
    assertTrue(set.contains(new Double3(1.0, 2.0, 3.0)));
    assertFalse(set.contains(new Double3(1.0, 2.0, 4.0)));
    assertFalse("An equal Double3 is not added twice.", set.add(new Double3(1.0, 2.0, 3.0)));
    Map<Double3, String> map = new HashMap<>();
    map.put(a, "a");
    assertEquals("a", map.get(new Double3(1.0, 2.0, 3.0)));
  }
}

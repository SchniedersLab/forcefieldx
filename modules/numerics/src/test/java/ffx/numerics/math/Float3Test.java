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
 * Tests for {@link Float3}. A method without the "I" suffix returns a new Float3 and leaves its operands
 * alone; a method with the "I" suffix stores its result in the Float3 it is called on and returns that
 * same object.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public class Float3Test extends FFXTest {

  private static final float TOLERANCE = 1.0e-6f;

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

  private static Float3 a() {
    return new Float3(1.0f, 2.0f, 3.0f);
  }

  private static Float3 b() {
    return new Float3(4.0f, 5.0f, 6.0f);
  }

  private static void assertFloat3(String message, float[] expected, Float3 actual) {
    assertArrayEquals(message, expected, actual.get(), 0.0f);
  }

  @Test
  public void testConstructors() {
    assertFloat3("Default", new float[] {0.0f, 0.0f, 0.0f}, new Float3());
    assertFloat3("Elements", new float[] {1.0f, 2.0f, 3.0f}, new Float3(1.0f, 2.0f, 3.0f));

    // The array is copied, and only its first three elements are used.
    float[] array = {1.0f, 2.0f, 3.0f, 4.0f};
    Float3 d = new Float3(array);
    array[0] = 99.0f;
    assertFloat3("From an array", new float[] {1.0f, 2.0f, 3.0f}, d);
    assertEquals(3, d.get().length);
  }

  @Test
  public void testAccessors() {
    Float3 d = new Float3(1.0f, 2.0f, 3.0f);
    assertEquals(1.0f, d.x(), 0.0f);
    assertEquals(2.0f, d.y(), 0.0f);
    assertEquals(3.0f, d.z(), 0.0f);
    assertEquals(1.0f, d.get(0), 0.0f);
    assertEquals(2.0f, d.get(1), 0.0f);
    assertEquals(3.0f, d.get(2), 0.0f);
    // get() is the internal array, not a copy.
    assertSame(d.get(), d.get());
    d.get()[1] = 20.0f;
    assertEquals(20.0f, d.y(), 0.0f);
    assertEquals(FloatMath.toString(new float[] {1.0f, 20.0f, 3.0f}), d.toString());
  }

  @Test
  public void testCopyAndSet() {
    Float3 a = a();
    Float3 copy = a.copy();
    assertNotSame(a, copy);
    assertNotSame(a.get(), copy.get());
    assertFloat3("Copy", new float[] {1.0f, 2.0f, 3.0f}, copy);
    copy.set(7.0f, 8.0f, 9.0f);
    assertFloat3("The original should not change.", new float[] {1.0f, 2.0f, 3.0f}, a);

    Float3 d = new Float3();
    assertSame(d, d.set(4.0f, 5.0f, 6.0f));
    assertFloat3("Set elements", new float[] {4.0f, 5.0f, 6.0f}, d);

    float[] array = {7.0f, 8.0f, 9.0f};
    assertSame(d, d.set(array));
    array[0] = -1.0f;
    assertFloat3("Set from an array copies it.", new float[] {7.0f, 8.0f, 9.0f}, d);

    Float3 other = b();
    assertSame(d, d.set(other));
    assertNotSame(other.get(), d.get());
    other.set(0.0f, 0.0f, 0.0f);
    assertFloat3("Set from a Float3 copies it.", new float[] {4.0f, 5.0f, 6.0f}, d);
    d.set(d);
    assertFloat3("Setting a Float3 to itself.", new float[] {4.0f, 5.0f, 6.0f}, d);
  }

  /** The operations that return a new Float3 leave the operands unchanged. */
  @Test
  public void testNewResults() {
    Float3 a = a();
    Float3 b = b();
    Float3[] results = {a.add(b), a.sub(b), a.X(b), a.scale(-2.0f), a.square(), a.sqrt(), a.fma(2.0f, b), a.normalize()};
    float[][] expected = {
        {5.0f, 7.0f, 9.0f},
        {-3.0f, -3.0f, -3.0f},
        {-3.0f, 6.0f, -3.0f},
        {-2.0f, -4.0f, -6.0f},
        {1.0f, 4.0f, 9.0f},
        {1.0f, (float) Math.sqrt(2.0), (float) Math.sqrt(3.0)},
        {6.0f, 9.0f, 12.0f},
        {(float) (1.0 / Math.sqrt(14.0)), (float) (2.0 / Math.sqrt(14.0)), (float) (3.0 / Math.sqrt(14.0))}
    };
    for (int i = 0; i < results.length; i++) {
      assertArrayEquals("Result " + i, expected[i], results[i].get(), TOLERANCE);
      assertNotSame("Result " + i + " should be a new Float3.", a, results[i]);
      assertNotSame("Result " + i + " should be a new Float3.", b, results[i]);
      assertNotSame("Result " + i + " should have its own array.", a.get(), results[i].get());
    }
    assertFloat3("a should not change.", new float[] {1.0f, 2.0f, 3.0f}, a);
    assertFloat3("b should not change.", new float[] {4.0f, 5.0f, 6.0f}, b);
  }

  /** The operations with the "I" suffix store the result in the Float3 and return it. */
  @Test
  public void testInPlaceResults() {
    Float3 d = a();
    assertSame(d, d.addI(b()));
    assertFloat3("addI", new float[] {5.0f, 7.0f, 9.0f}, d);

    d = a();
    assertSame(d, d.subI(b()));
    assertFloat3("subI", new float[] {-3.0f, -3.0f, -3.0f}, d);

    d = a();
    assertSame(d, d.XI(b()));
    assertFloat3("XI", new float[] {-3.0f, 6.0f, -3.0f}, d);

    d = a();
    assertSame(d, d.scaleI(-2.0f));
    assertFloat3("scaleI", new float[] {-2.0f, -4.0f, -6.0f}, d);

    d = a();
    assertSame(d, d.squareI());
    assertFloat3("squareI", new float[] {1.0f, 4.0f, 9.0f}, d);

    d = new Float3(1.0f, 4.0f, 9.0f);
    assertSame(d, d.sqrtI());
    assertFloat3("sqrtI", new float[] {1.0f, 2.0f, 3.0f}, d);

    d = a();
    assertSame(d, d.fmaI(2.0f, b()));
    assertFloat3("fmaI", new float[] {6.0f, 9.0f, 12.0f}, d);

    d = new Float3(3.0f, 4.0f, 12.0f);
    assertSame(d, d.normalizeI());
    assertArrayEquals("normalizeI", new float[] {3.0f / 13.0f, 4.0f / 13.0f, 12.0f / 13.0f}, d.get(), TOLERANCE);
  }

  /** The Float3 can be its own argument. */
  @Test
  public void testInPlaceWithItself() {
    Float3 d = a();
    d.addI(d);
    assertFloat3("a + a", new float[] {2.0f, 4.0f, 6.0f}, d);
    d = a();
    d.subI(d);
    assertFloat3("a - a", new float[] {0.0f, 0.0f, 0.0f}, d);
    d = a();
    d.XI(d);
    assertFloat3("a x a", new float[] {0.0f, 0.0f, 0.0f}, d);
    d = a();
    d.fmaI(2.0f, d);
    assertFloat3("a * 2 + a", new float[] {3.0f, 6.0f, 9.0f}, d);
  }

  @Test
  public void testScalars() {
    Float3 a = a();
    Float3 b = b();
    assertEquals(32.0f, a.dot(b), 0.0f);
    assertEquals(14.0f, a.length2(), 0.0f);
    assertEquals((float) Math.sqrt(14.0), a.length(), TOLERANCE);
    assertEquals(27.0f, a.dist2(b), 0.0f);
    assertEquals((float) Math.sqrt(27.0), a.dist(b), TOLERANCE);
    assertEquals(Math.acos(32.0 / Math.sqrt(14.0 * 77.0)), a.angle(b), 1.0e-5);
    assertEquals(Math.PI / 2, new Float3(1.0f, 0.0f, 0.0f).angle(new Float3(0.0f, 3.0f, 0.0f)), TOLERANCE);
    assertEquals(1.0f, a.normalize().length(), TOLERANCE);
    assertFloat3("The operands should not change.", new float[] {1.0f, 2.0f, 3.0f}, a);
  }

  @Test
  public void testSquareRootOfNegativeIsNaN() {
    Float3 d = new Float3(-1.0f, 4.0f, 9.0f).sqrt();
    assertTrue(Float.isNaN(d.x()));
    assertEquals(2.0f, d.y(), 0.0f);
    assertEquals(3.0f, d.z(), 0.0f);
  }

  /** Equal elements make equal objects: reflexive, symmetric, transitive, and never equal to null. */
  @Test
  public void testEquals() {
    Float3 a = a();
    Float3 same = new Float3(1.0f, 2.0f, 3.0f);
    Float3 copy = a.copy();
    assertTrue("Reflexive", a.equals(a));
    assertTrue("Equal elements", a.equals(same));
    assertTrue("Symmetric", same.equals(a));
    assertTrue("Transitive", same.equals(copy) && a.equals(copy));
    assertFalse("Not equal to null", a.equals(null));
    assertFalse("Not equal to another type", a.equals("1 2 3"));
    assertFalse("Not equal to a Double3", a.equals(new Double3(1.0, 2.0, 3.0)));
    assertFalse("A Double3 is not equal to a Float3", new Double3(1.0, 2.0, 3.0).equals(a));

    // Each element is compared.
    assertNotEquals(a, new Float3(9.0f, 2.0f, 3.0f));
    assertNotEquals(a, new Float3(1.0f, 9.0f, 3.0f));
    assertNotEquals(a, new Float3(1.0f, 2.0f, 9.0f));
    assertNotEquals(a, new Float3(1.0f, 2.0f, Math.nextUp(3.0f)));
    assertNotEquals("The order of the elements matters.", a, new Float3(3.0f, 2.0f, 1.0f));

    // The elements are compared as Arrays.equals does: NaN equals itself and 0.0 is not -0.0.
    assertEquals(new Float3(Float.NaN, 1.0f, 2.0f), new Float3(Float.NaN, 1.0f, 2.0f));
    assertNotEquals(new Float3(0.0f, 1.0f, 2.0f), new Float3(-0.0f, 1.0f, 2.0f));

    // A change to one object changes the result.
    same.set(1.0f, 2.0f, 4.0f);
    assertNotEquals(a, same);
    same.set(1.0f, 2.0f, 3.0f);
    assertEquals(a, same);
  }

  @Test
  public void testHashCode() {
    Float3 a = a();
    assertEquals("Equal objects have equal hash codes.", a.hashCode(), new Float3(1.0f, 2.0f, 3.0f).hashCode());
    assertEquals(a.hashCode(), a.copy().hashCode());
    assertEquals(a.hashCode(), a.hashCode());
    assertEquals(new Float3(Float.NaN, 1.0f, 2.0f).hashCode(), new Float3(Float.NaN, 1.0f, 2.0f).hashCode());
    assertNotEquals("Elements should affect the hash code.", a.hashCode(), new Float3(3.0f, 2.0f, 1.0f).hashCode());

    // Hash-based collections find a Float3 by value.
    Set<Float3> set = new HashSet<>();
    assertTrue(set.add(a));
    assertTrue(set.contains(new Float3(1.0f, 2.0f, 3.0f)));
    assertFalse(set.contains(new Float3(1.0f, 2.0f, 4.0f)));
    assertFalse("An equal Float3 is not added twice.", set.add(new Float3(1.0f, 2.0f, 3.0f)));
    Map<Float3, String> map = new HashMap<>();
    map.put(a, "a");
    assertEquals("a", map.get(new Float3(1.0f, 2.0f, 3.0f)));
  }
}

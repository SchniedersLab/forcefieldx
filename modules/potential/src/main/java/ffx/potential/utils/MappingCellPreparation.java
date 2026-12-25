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
package ffx.potential.utils;

import ffx.crystal.Crystal;
import ffx.crystal.ReplicatesCrystal;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * Determines compatible replicate vectors for a pair of mapping simulation cells.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
public final class MappingCellPreparation {

  private MappingCellPreparation() {}

  /**
   * Return the cutoff-derived replicate dimensions of an initialized assembly crystal.
   *
   * @param assemblyCrystal The crystal stored on an initialized molecular assembly.
   * @return The lower-bound replicate vector, or (1,1,1) if the crystal is not replicated.
   */
  public static int[] lowerBound(Crystal assemblyCrystal) {
    if (assemblyCrystal == null) {
      throw new IllegalArgumentException(" An initialized assembly crystal is required.");
    }
    if (assemblyCrystal instanceof ReplicatesCrystal replicatesCrystal) {
      return new int[]{replicatesCrystal.getL(), replicatesCrystal.getM(), replicatesCrystal.getN()};
    }
    return new int[]{1, 1, 1};
  }

  /**
   * Balance the total molecule counts of two crystals while keeping explicit vectors fixed.
   *
   * @param crystal1 First initialized assembly crystal.
   * @param lowerBound1 Cutoff-derived lower-bound vector for the first crystal.
   * @param explicit1 Explicit first vector, or null to determine it automatically.
   * @param zPrime1 Number of independent molecules per asymmetric unit for the first crystal.
   * @param crystal2 Second initialized assembly crystal.
   * @param lowerBound2 Cutoff-derived lower-bound vector for the second crystal.
   * @param explicit2 Explicit second vector, or null to determine it automatically.
   * @param zPrime2 Number of independent molecules per asymmetric unit for the second crystal.
   * @return Balanced vectors and their common total molecule count.
   */
  public static Result balance(Crystal crystal1, int[] lowerBound1, int[] explicit1, int zPrime1,
                               Crystal crystal2, int[] lowerBound2, int[] explicit2, int zPrime2) {
    Crystal unitCell1 = validateCrystal(crystal1, "first");
    Crystal unitCell2 = validateCrystal(crystal2, "second");
    int[] lower1 = validateVector(lowerBound1, "first lower-bound");
    int[] lower2 = validateVector(lowerBound2, "second lower-bound");
    int[] fixed1 = explicit1 == null ? null : validateVector(explicit1, "first explicit");
    int[] fixed2 = explicit2 == null ? null : validateVector(explicit2, "second explicit");

    long unitCellCount1 = moleculeCount(unitCell1, new int[]{1, 1, 1}, zPrime1, "first");
    long unitCellCount2 = moleculeCount(unitCell2, new int[]{1, 1, 1}, zPrime2, "second");
    long lowerCount1 = moleculeCount(unitCell1, lower1, zPrime1, "first");
    long lowerCount2 = moleculeCount(unitCell2, lower2, zPrime2, "second");
    long targetCount;
    int[] result1;
    int[] result2;
    if (fixed1 == null && fixed2 == null) {
      AutomaticBalance automaticBalance = findAutomaticBalance(unitCell1, lower1, unitCellCount1,
          lowerCount1, unitCell2, lower2, unitCellCount2, lowerCount2);
      targetCount = automaticBalance.moleculeCount();
      result1 = automaticBalance.replicates1();
      result2 = automaticBalance.replicates2();
    } else if (fixed1 == null) {
      targetCount = moleculeCount(unitCell2, fixed2, zPrime2, "second");
      result1 = automaticReplicatesForCount(unitCell1, lower1, unitCellCount1, targetCount,
          "first");
      result2 = fixed2;
    } else if (fixed2 == null) {
      targetCount = moleculeCount(unitCell1, fixed1, zPrime1, "first");
      result1 = fixed1;
      result2 = automaticReplicatesForCount(unitCell2, lower2, unitCellCount2, targetCount,
          "second");
    } else {
      long fixedCount1 = moleculeCount(unitCell1, fixed1, zPrime1, "first");
      long fixedCount2 = moleculeCount(unitCell2, fixed2, zPrime2, "second");
      if (fixedCount1 != fixedCount2) {
        throw new IllegalArgumentException(" Explicit replicate vectors produce incompatible "
            + "total molecule counts: " + fixedCount1 + " and " + fixedCount2 + ".");
      }
      targetCount = fixedCount1;
      result1 = fixed1;
      result2 = fixed2;
    }

    long finalCount1 = moleculeCount(unitCell1, result1, zPrime1, "first");
    long finalCount2 = moleculeCount(unitCell2, result2, zPrime2, "second");
    validateExpandedDimensions(unitCell1, result1);
    validateExpandedDimensions(unitCell2, result2);
    if (finalCount1 != targetCount || finalCount2 != targetCount) {
      throw new IllegalArgumentException(" Replicate vectors do not produce a common molecule count.");
    }
    return new Result(result1, result2, targetCount);
  }

  private static void validateExpandedDimensions(Crystal cell, int[] vector) {
    double[] lengths = {cell.a, cell.b, cell.c};
    for (int axis = 0; axis < 3; axis++) {
      if (!Double.isFinite(lengths[axis] * vector[axis])) {
        throw new IllegalArgumentException(" Expanded cell dimensions must be finite.");
      }
    }
  }

  private static Crystal validateCrystal(Crystal crystal, String polymorph) {
    if (crystal == null || crystal.aperiodic()) {
      throw new IllegalArgumentException(" The " + polymorph + " polymorph must have a periodic cell.");
    }
    Crystal unitCell = crystal.getUnitCell();
    if (unitCell == null || unitCell.aperiodic() || unitCell.getNumSymOps() < 1) {
      throw new IllegalArgumentException(" The " + polymorph + " polymorph has no valid periodic unit cell.");
    }
    double[] dimensions = {unitCell.a, unitCell.b, unitCell.c,
        unitCell.alpha, unitCell.beta, unitCell.gamma,
        unitCell.interfacialRadiusA, unitCell.interfacialRadiusB,
        unitCell.interfacialRadiusC};
    for (double dimension : dimensions) {
      if (!Double.isFinite(dimension) || dimension <= 0.0) {
        throw new IllegalArgumentException(" The " + polymorph + " polymorph has non-finite or "
            + "non-positive unit-cell dimensions.");
      }
    }
    return unitCell;
  }

  private static int[] validateVector(int[] vector, String description) {
    if (vector == null || vector.length != 3) {
      throw new IllegalArgumentException(" The " + description
          + " replicate vector must contain exactly three integers.");
    }
    int[] copy = vector.clone();
    for (int replicate : copy) {
      if (replicate < 1) {
        throw new IllegalArgumentException(" The " + description
            + " replicate dimensions must each be at least 1.");
      }
    }
    return copy;
  }

  private static long moleculeCount(Crystal unitCell, int[] replicates, int zPrime,
                                    String polymorph) {
    if (zPrime < 1) {
      throw new IllegalArgumentException(" The " + polymorph + " polymorph Z-prime must be positive.");
    }
    try {
      long count = Math.multiplyExact((long) unitCell.getNumSymOps(), zPrime);
      for (int replicate : replicates) {
        count = Math.multiplyExact(count, replicate);
      }
      if (count > Integer.MAX_VALUE) {
        throw new IllegalArgumentException(" The " + polymorph
            + " total molecule count exceeds the supported range.");
      }
      return count;
    } catch (ArithmeticException e) {
      throw new IllegalArgumentException(" The " + polymorph
          + " total molecule count exceeds the supported range.", e);
    }
  }

  private static long leastCommonMultiple(long count1, long count2) {
    long lcm;
    try {
      lcm = Math.multiplyExact(count1 / greatestCommonDivisor(count1, count2), count2);
    } catch (ArithmeticException e) {
      throw new IllegalArgumentException(" The balanced total molecule count exceeds the "
          + "supported range.", e);
    }
    if (lcm > Integer.MAX_VALUE) {
      throw new IllegalArgumentException(" The balanced total molecule count exceeds the "
          + "supported range.");
    }
    return lcm;
  }

  private static long greatestCommonDivisor(long value1, long value2) {
    long remainder;
    while (value2 != 0L) {
      remainder = value1 % value2;
      value1 = value2;
      value2 = remainder;
    }
    return value1;
  }

  private static AutomaticBalance findAutomaticBalance(Crystal crystal1, int[] lowerBound1,
                                                        long unitCellCount1, long lowerCount1,
                                                        Crystal crystal2, int[] lowerBound2,
                                                        long unitCellCount2, long lowerCount2) {
    long countStep = leastCommonMultiple(unitCellCount1, unitCellCount2);
    long minimumCount = Math.max(lowerCount1, lowerCount2);
    long countMultiplier = (minimumCount + countStep - 1L) / countStep;
    long targetCount;
    try {
      targetCount = Math.multiplyExact(countMultiplier, countStep);
    } catch (ArithmeticException e) {
      throw new IllegalArgumentException(" The balanced total molecule count exceeds the "
          + "supported range.", e);
    }

    while (targetCount <= Integer.MAX_VALUE) {
      int[] replicates1 = bestReplicates(crystal1, lowerBound1,
          (int) (targetCount / unitCellCount1));
      int[] replicates2 = bestReplicates(crystal2, lowerBound2,
          (int) (targetCount / unitCellCount2));
      if (replicates1 != null && replicates2 != null) {
        return new AutomaticBalance(replicates1, replicates2, targetCount);
      }
      if (targetCount > Integer.MAX_VALUE - countStep) {
        break;
      }
      targetCount += countStep;
    }
    throw new IllegalArgumentException(" No compatible automatic replicate vectors satisfy the "
        + "lower bounds within the supported molecule-count range.");
  }

  private static int[] automaticReplicatesForCount(Crystal unitCell, int[] lowerBound,
                                                   long unitCellCount, long targetCount,
                                                   String polymorph) {
    if (targetCount % unitCellCount != 0L) {
      throw new IllegalArgumentException(" The explicit target count " + targetCount
          + " is incompatible with the " + polymorph + " unit-cell molecule count "
          + unitCellCount + ".");
    }
    int[] replicates = bestReplicates(unitCell, lowerBound, (int) (targetCount / unitCellCount));
    if (replicates == null) {
      throw new IllegalArgumentException(" No automatic replicate vector for the " + polymorph
          + " polymorph reaches " + targetCount + " molecules while meeting the lower bounds.");
    }
    return replicates;
  }

  private static int[] bestReplicates(Crystal unitCell, int[] lowerBound, int replicateProduct) {
    if (replicateProduct < 1) {
      return null;
    }
    List<Integer> divisors = divisors(replicateProduct);
    double[] unitWidths = {
        2.0 * unitCell.interfacialRadiusA,
        2.0 * unitCell.interfacialRadiusB,
        2.0 * unitCell.interfacialRadiusC
    };
    for (double width : unitWidths) {
      if (!Double.isFinite(width) || width <= 0.0) {
        throw new IllegalArgumentException(" Unit-cell perpendicular widths must be finite and positive.");
      }
    }

    int[] best = null;
    double bestRatio = Double.POSITIVE_INFINITY;
    for (int replicateL : divisors) {
      if (replicateL < lowerBound[0]) {
        continue;
      }
      for (int replicateM : divisors) {
        if (replicateM < lowerBound[1]) {
          continue;
        }
        long productLM = (long) replicateL * replicateM;
        if (productLM > replicateProduct || replicateProduct % productLM != 0L) {
          continue;
        }
        int replicateN = (int) (replicateProduct / productLM);
        if (replicateN < lowerBound[2]) {
          continue;
        }
        int[] candidate = {replicateL, replicateM, replicateN};
        if (!finiteExpandedDimensions(unitCell, candidate)) {
          continue;
        }
        double ratio = widthRatio(unitWidths, candidate);
        if (ratio < bestRatio || (Double.compare(ratio, bestRatio) == 0
            && lexicographicallyBefore(candidate, best))) {
          best = candidate;
          bestRatio = ratio;
        }
      }
    }
    return best;
  }

  private static boolean finiteExpandedDimensions(Crystal unitCell, int[] replicates) {
    return Double.isFinite(unitCell.a * replicates[0])
        && Double.isFinite(unitCell.b * replicates[1])
        && Double.isFinite(unitCell.c * replicates[2]);
  }

  private static List<Integer> divisors(int value) {
    List<Integer> divisors = new ArrayList<>();
    for (int factor = 1; factor <= value / factor; factor++) {
      if (value % factor == 0) {
        divisors.add(factor);
        int pairedFactor = value / factor;
        if (pairedFactor != factor) {
          divisors.add(pairedFactor);
        }
      }
    }
    Collections.sort(divisors);
    return divisors;
  }

  private static double widthRatio(double[] unitWidths, int[] replicates) {
    double minimum = Double.POSITIVE_INFINITY;
    double maximum = 0.0;
    for (int axis = 0; axis < 3; axis++) {
      double width = unitWidths[axis] * replicates[axis];
      if (!Double.isFinite(width) || width <= 0.0) {
        return Double.POSITIVE_INFINITY;
      }
      minimum = Math.min(minimum, width);
      maximum = Math.max(maximum, width);
    }
    return maximum / minimum;
  }

  private record AutomaticBalance(int[] replicates1, int[] replicates2, long moleculeCount) {}

  private static boolean lexicographicallyBefore(int[] candidate, int[] current) {
    if (current == null) {
      return true;
    }
    for (int axis = 0; axis < candidate.length; axis++) {
      if (candidate[axis] != current[axis]) {
        return candidate[axis] < current[axis];
      }
    }
    return false;
  }

  /** Immutable balanced result. */
  public record Result(int[] replicates1, int[] replicates2, long moleculeCount) {
    public Result {
      replicates1 = replicates1.clone();
      replicates2 = replicates2.clone();
    }

    @Override
    public int[] replicates1() {
      return replicates1.clone();
    }

    @Override
    public int[] replicates2() {
      return replicates2.clone();
    }
  }
}
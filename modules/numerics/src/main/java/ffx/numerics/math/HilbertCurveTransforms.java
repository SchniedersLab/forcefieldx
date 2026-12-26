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

import org.apache.commons.math3.util.FastMath;

import java.math.BigInteger;
import java.util.Arrays;

/**
 * HilbertCurveTransforms is a class that provides static methods for converting
 * between Hilbert indices and coordinates. This is used in the torsion scan of
 * crystals. This implementation is based on the one in OpenMM, which in turn
 * is based on Rice Universities implementation. The copyright is in the Force Field X code
 * base here:
 * licenses/openmm-license/hilbert-curve-license.txt.
 *
 * <p>A Hilbert curve visits every cell of a grid with 2^nBitsPerDim cells along each of nBonds
 * dimensions exactly once, starting at the origin, with each step moving to a neighboring cell
 * (one coordinate changes by one). Neighboring indices therefore differ by a single torsion step.
 * The index is a non-negative signed long, so nBonds * nBitsPerDim is at most {@link #MAX_BITS}.
 */
public class HilbertCurveTransforms {

  /**
   * The largest number of bits (the number of dimensions times the bits per dimension) in an index.
   * The original C code uses 64 unsigned bits; here the index is a non-negative signed long.
   */
  public static final int MAX_BITS = 63;

  private HilbertCurveTransforms() {
    // Prevent instantiation
  }

  /**
   * Advance the rotation of the Hilbert curve template to the next sub-cube.
   *
   * <p>This is {@code rotation = (rotation + 1 + ffs(bits)) % nDims}, where {@code ffs} is the (1-based)
   * position of the lowest set bit of the low {@code nDims - 1} bits of {@code bits}, or 0 if there is none.
   * The original C macro writes the increment as {@code if (++rotation >= nDims)}; omitting it
   * (an earlier version of this port did) still gives a bijection, but the curve is no longer
   * continuous and does not start at the origin.
   *
   * @param rotation The current rotation.
   * @param nDims    The number of dimensions.
   * @param bits     The bits of the current sub-cube.
   * @return The new rotation, in the range 0 to nDims - 1.
   */
  private static int adjust_rotation(int rotation, int nDims, int bits) {
    long nd1Ones = (ones(nDims) >> 1);
    bits &= (int) (-bits & nd1Ones);
    while (bits != 0) {
      bits >>= 1;
      ++rotation;
    }
    if (++rotation >= nDims) {
      rotation -= nDims;
    }
    return rotation;
  }

  /**
   * The index and the coordinates are signed longs, so at most 63 bits can be used.
   *
   * @param nBonds      Number of bonds (dimensions).
   * @param nBitsPerDim Number of bits per dimension.
   */
  private static void checkSize(int nBonds, int nBitsPerDim) {
    if (nBonds < 1 || nBitsPerDim < 1 || (long) nBonds * nBitsPerDim > MAX_BITS) {
      throw new IllegalArgumentException(
          "The number of bonds and bits per bond must be positive with a product of at most " + MAX_BITS
              + ", but nBonds = " + nBonds + " and nBitsPerDim = " + nBitsPerDim + ".");
    }
  }

  private static long ones(int k) {
    return ((2L << (k - 1)) - 1);
  }

  private static long rotateLeft(long arg, int nRots, int nDims) {
    return (((arg << nRots) | (arg >> (nDims - nRots))) & ones(nDims));
  }

  private static long rotateRight(long arg, int nRots, int nDims) {
    return ((arg >> nRots) | (arg << (nDims - nRots))) & ones(nDims);
  }

  private static long bitTranspose(int nDims, int nBits, long inCoords) {
    int nDims1 = nDims - 1;
    int inB = nBits;
    int utB;
    long inFieldEnds = 1;
    long inMask = ones(inB);
    long coords = 0;

    while ((utB = inB / 2) != 0) {
      int shiftAmt = nDims1 * utB;
      long utFieldEnds = inFieldEnds | (inFieldEnds << (shiftAmt + utB));
      long utMask = (utFieldEnds << utB) - utFieldEnds;
      long utCoords = 0;
      int d;
      if (inB % 2 == 1) {
        long inFieldStarts = inFieldEnds << (inB - 1);
        int oddShift = 2 * shiftAmt;
        for (d = 0; d < nDims; ++d) {
          long in = inCoords & inMask;
          inCoords >>= inB;
          coords |= (in & inFieldStarts) << oddShift++;
          in &= ~inFieldStarts;
          in = (in | (in << shiftAmt)) & utMask;
          utCoords |= in << (d * utB);
        }
      } else {
        for (d = 0; d < nDims; ++d) {
          long in = inCoords & inMask;
          inCoords >>= inB;
          in = (in | (in << shiftAmt)) & utMask;
          utCoords |= in << (d * utB);
        }
      }
      inCoords = utCoords;
      inB = utB;
      inFieldEnds = utFieldEnds;
      inMask = utMask;
    }
    coords |= inCoords;
    return coords;
  }

  /**
   * Convert a Hilbert index to coordinates.
   *
   * <p>Index 0 is the origin, and consecutive indices differ by exactly one in exactly one coordinate.
   * An index in the range 0 to 2^(nBonds * nBitsPerDim) - 1 gives each coordinate in the range 0 to
   * 2^nBitsPerDim - 1; the result for an index outside of this range is not meaningful.
   *
   * @param nBonds      Number of bonds (dimensions), at least 1.
   * @param nBitsPerDim Number of bits per dimension, at least 1. The product with nBonds can be at most {@link #MAX_BITS}.
   * @param index       Hilbert index.
   * @return Coordinates.
   * @throws IllegalArgumentException If the number of bonds or bits is not positive, or their product is too large.
   */
  public static long[] hilbertIndexToCoordinates(int nBonds, int nBitsPerDim, long index) {
    checkSize(nBonds, nBitsPerDim);
    long[] coord = new long[nBonds];

    if (nBonds > 1) {
      long coords;
      int nbOnes = (int) ones(nBitsPerDim);
      int d;

      if (nBitsPerDim > 1) {
        int nDimsBits = nBonds * nBitsPerDim;
        int ndOnes = (int) ones(nBonds);
        int b = nDimsBits;
        int rotation = 0;
        int flipBit = 0;
        long nthbits = ones(nDimsBits) / ndOnes;
        index ^= (index ^ nthbits) >> 1;
        coords = 0;

        do {
          int bits = (int) ((index >> (b -= nBonds)) & ndOnes);
          coords <<= nBonds;
          coords |= rotateLeft(bits, rotation, nBonds) ^ flipBit;
          flipBit = 1 << rotation;
          rotation = adjust_rotation(rotation, nBonds, bits);
        } while (b > 0);

        for (b = nBonds; b < nDimsBits; b *= 2) {
          coords ^= coords >> b;
        }
        coords = bitTranspose(nBitsPerDim, nBonds, coords);
      } else {
        coords = index ^ (index >> 1);
      }

      for (d = 0; d < nBonds; ++d) {
        coord[d] = coords & nbOnes;
        coords >>= nBitsPerDim;
      }
    } else {
      coord[0] = index;
    }

    return coord;
  }

  /**
   * Convert coordinates to a Hilbert index; the inverse of {@link #hilbertIndexToCoordinates}.
   *
   * @param nDims Number of dimensions (bonds), at least 1.
   * @param nBits Number of bits per dimension, at least 1. The product with nDims can be at most {@link #MAX_BITS}.
   * @param coord The nDims coordinates, each in the range 0 to 2^nBits - 1.
   * @return The Hilbert index.
   * @throws IllegalArgumentException If the sizes are invalid, there are not nDims coordinates, or a coordinate is out of range.
   */
  public static long coordinatesToHilbertIndex(int nDims, int nBits, long[] coord) {
    checkSize(nDims, nBits);
    if (coord.length != nDims) {
      throw new IllegalArgumentException("Expected " + nDims + " coordinates, but received " + coord.length + ".");
    }
    for (int d = 0; d < nDims; d++) {
      // The unsigned shift is zero only if 0 <= coord[d] < 2^nBits, which is not a problem for nBits up to 63.
      if (coord[d] >>> nBits != 0) {
        throw new IllegalArgumentException("Coordinate " + d + " = " + coord[d] + " is not in the range 0 to 2^" + nBits + " - 1.");
      }
    }
    long index;
    if (nDims > 1) {
      int nDimsBits = nDims * nBits;
      long coords = 0;
      for (int d = nDims; d-- > 0; ) {
        coords <<= nBits;
        coords |= coord[d];
      }

      if (nBits > 1) {
        long ndOnes = ones(nDims);
        int b = nDimsBits;
        int rotation = 0;
        long flipBit = 0;
        long nthbits = ones(nDimsBits) / ndOnes;
        coords = bitTranspose(nDims, nBits, coords);
        coords ^= coords >> nDims;
        index = 0;

        do {
          long bits = (coords >> (b -= nDims)) & ndOnes;
          bits = rotateRight(flipBit ^ bits, rotation, nDims);
          index <<= nDims;
          index |= bits;
          flipBit = 1L << rotation;
          rotation = adjust_rotation(rotation, nDims, (int) bits);
        } while (b > 0);

        index ^= nthbits >> 1;
      } else {
        index = coords;
      }

      for (int d = 1; d < nDimsBits; d *= 2) {
        index ^= index >> d;
      }

    } else {
      index = coord[0];
    }

    return index;
  }

  /**
   * Main method for testing the Hilbert curve transforms.
   *
   * @param args Command line arguments.
   */
  public static void main(String[] args) {
    int nBonds = 2; // Dimensions of the space
    int nTorsions = 4; // Bits per dimension
    int nBits = (int) Math.ceil(FastMath.log(2, nTorsions));
    // Calculate the maximum index of number of configurations using BigInteger
    //BigInteger maxIndex = BigInteger.valueOf(nTorsions).pow(nBonds).subtract(BigInteger.ONE);


    // Max index allowing nTorsions >= nBonds
    BigInteger maxIndex = BigInteger.valueOf(2).pow(nBonds * nBits).subtract(BigInteger.ONE);
    BigInteger numConfigs = BigInteger.valueOf(nTorsions).pow(nBonds);

    System.out.println("Maximum index: " + maxIndex);
    System.out.println("Number of configurations: " + numConfigs);
    // Iterate over all indices
    BigInteger index = BigInteger.ZERO;
    int counter = 0;
    while (index.longValue() <= maxIndex.longValue()) {
      long[] coordinates = hilbertIndexToCoordinates(nBonds, nBits, index.longValue());
      long convertedIndex = coordinatesToHilbertIndex(nBonds, nBits, coordinates);
      boolean valid = true;

      for (long coord : coordinates) {
        if (coord > nTorsions - 1) {
          valid = false;
          break;
        }
      }

      // Print out the coordinates
      System.out.println("Hilbert index: " + counter + "; Coordinates: " + Arrays.toString(coordinates));
      System.out.println("Converted index: " + convertedIndex);
      counter++;
      index = index.add(BigInteger.ONE);
    }
    System.out.println("Number of valid configurations: " + counter);
  }
}

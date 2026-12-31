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
package ffx.numerics.fft;

/**
 * Compute the 3D FFT of real, double precision input. The X-dimension must be even and at least 4,
 * while the Y- and Z-dimensions must be at least 2.
 * <p>
 * All transforms are in-place and require an array of size (nX + 2) * nY * nZ.
 * <PRE>
 * Real space for x = 0 .. nX-1 (the final 2 values along X are padding):
 * d[x, y, z] = data[x + (nX + 2)*(y + nY*z)]
 * Frequency space for kx = 0 .. nX/2:
 * Re(D[kx, ky, kz]) = data[2*kx + (nX + 2)*(ky + nY*kz)]
 * Im(D[kx, ky, kz]) = data[2*kx + (nX + 2)*(ky + nY*kz) + 1]
 * </PRE>
 * The remaining frequency space values are defined by symmetry: D[-k] = conjugate(D[k]), where each
 * index is periodic.
 *
 * @author Michal J. Schnieders
 * @see Real
 * @since 1.0
 */
public class Real3D {

  private final int nextX, nextY, nextZ;
  private final int nY, nZ;
  /**
   * The number of complex values stored along the X-dimension (nX / 2 + 1).
   */
  private final int nX1;
  /**
   * The length of the work array for transforms along Z (2 * nZ).
   */
  private final int nZ2;
  private final double[] work;
  private final double[] recip;
  private final Real fftX;
  private final Complex fftY, fftZ;

  /**
   * Initialize the 3D FFT for a real 3D matrix.
   *
   * @param nX X-dimension (even and at least 4).
   * @param nY Y-dimension (at least 2).
   * @param nZ Z-dimension (at least 2).
   * @throws IllegalArgumentException if a dimension is not supported.
   */
  public Real3D(int nX, int nY, int nZ) {
    checkDimensions(nX, nY, nZ);
    this.nY = nY;
    this.nZ = nZ;
    nX1 = nX / 2 + 1;
    nZ2 = 2 * nZ;
    nextX = 2;
    nextY = nX + 2;
    nextZ = nextY * nY;
    work = new double[nZ2];
    recip = new double[nX1 * nY * nZ];
    fftX = new Real(nX);
    fftY = new Complex(nY);
    fftZ = new Complex(nZ);
  }

  /**
   * Check that the dimensions are supported by the real 3D FFT.
   *
   * @param nX X-dimension.
   * @param nY Y-dimension.
   * @param nZ Z-dimension.
   * @throws IllegalArgumentException if a dimension is not supported.
   */
  static void checkDimensions(int nX, int nY, int nZ) {
    if (nX < 4 || nX % 2 != 0 || nY < 2 || nZ < 2) {
      throw new IllegalArgumentException(
          " A real 3D FFT requires an even nX of at least 4, and nY and nZ of at least 2: "
              + nX + " x " + nY + " x " + nZ);
    }
  }

  /**
   * Determine the index of the real number in the 1D array from the X, Y and Z indices.
   *
   * @param i the index along the X-axis.
   * @param j the index along the Y-axis.
   * @param k the index along the Z-axis.
   * @param nX the number of points along the X-axis.
   * @param nY the number of points along the Y-axis.
   * @return the index of the real number in the 1D array.
   */
  public static int iReal3D(int i, int j, int k, int nX, int nY) {
    int xSide = nX + 2;
    int xySlice = xSide * nY;
    return i + j * xSide + k * xySlice;
  }

  /**
   * Compute the 3D FFT, multiply by the reciprocal space data, and compute the inverse 3D FFT. The
   * result is not normalized (it is nX * nY * nZ times the normalized convolution), and the padding
   * values are not meaningful upon return.
   *
   * @param input The input array must be of size (nX + 2) * nY * nZ.
   */
  public void convolution(final double[] input) {
    for (int z = 0; z < nZ; z++) {
      for (int offset = z * nextZ, y = 0; y < nY; y++, offset += nextY) {
        fftX.fft(input, offset);
      }
      for (int offset = z * nextZ, x = 0; x < nX1; x++, offset += nextX) {
        fftY.fft(input, offset, nextY);
      }
    }
    for (int index = 0, offset = 0, y = 0; y < nY; y++) {
      for (int x = 0; x < nX1; x++, offset += nextX) {
        for (int i = 0, z = offset; i < nZ2; i += 2, z += nextZ) {
          work[i] = input[z];
          work[i + 1] = input[z + 1];
        }
        fftZ.fft(work, 0, 2);
        for (int i = 0; i < nZ2; i += 2) {
          double r = recip[index++];
          work[i] *= r;
          work[i + 1] *= r;
        }
        fftZ.ifft(work, 0, 2);
        for (int i = 0, z = offset; i < nZ2; i += 2, z += nextZ) {
          input[z] = work[i];
          input[z + 1] = work[i + 1];
        }
      }
    }
    for (int z = 0; z < nZ; z++) {
      for (int offset = z * nextZ, x = 0; x < nX1; x++, offset += nextX) {
        fftY.ifft(input, offset, nextY);
      }
      for (int offset = z * nextZ, y = 0; y < nY; y++, offset += nextY) {
        fftX.ifft(input, offset);
      }
    }
  }

  /**
   * Compute the 3D FFT, leaving the unique half of the frequency space values in the input array.
   *
   * @param input The input array must be of size (nX + 2) * nY * nZ.
   */
  public void fft(final double[] input) {
    for (int z = 0; z < nZ; z++) {
      for (int offset = z * nextZ, y = 0; y < nY; y++, offset += nextY) {
        fftX.fft(input, offset);
      }
      for (int offset = z * nextZ, x = 0; x < nX1; x++, offset += nextX) {
        fftY.fft(input, offset, nextY);
      }
    }
    for (int x = 0; x < nX1; x++) {
      for (int offset = x * 2, y = 0; y < nY; y++, offset += nextY) {
        for (int i = 0, z = offset; i < nZ2; i += 2, z += nextZ) {
          work[i] = input[z];
          work[i + 1] = input[z + 1];
        }
        fftZ.fft(work, 0, 2);
        for (int i = 0, z = offset; i < nZ2; i += 2, z += nextZ) {
          input[z] = work[i];
          input[z + 1] = work[i + 1];
        }
      }
    }
  }

  /**
   * Compute the (un-normalized) inverse 3D FFT. The result is nX * nY * nZ times the normalized
   * inverse, and the padding values are not meaningful upon return.
   *
   * @param input The input array must be of size (nX + 2) * nY * nZ.
   */
  public void ifft(final double[] input) {
    for (int x = 0; x < nX1; x++) {
      for (int offset = x * 2, y = 0; y < nY; y++, offset += nextY) {
        for (int i = 0, z = offset; i < nZ2; i += 2, z += nextZ) {
          work[i] = input[z];
          work[i + 1] = input[z + 1];
        }
        fftZ.ifft(work, 0, 2);
        for (int i = 0, z = offset; i < nZ2; i += 2, z += nextZ) {
          input[z] = work[i];
          input[z + 1] = work[i + 1];
        }
      }
    }
    for (int z = 0; z < nZ; z++) {
      for (int offset = z * nextZ, x = 0; x < nX1; x++, offset += nextX) {
        fftY.ifft(input, offset, nextY);
      }
      for (int offset = z * nextZ, y = 0; y < nY; y++, offset += nextY) {
        fftX.ifft(input, offset);
      }
    }
  }

  /**
   * Set the reciprocal space data used by the convolution method.
   * <p>
   * The value for [kx, ky, kz] is recip[kx + (nX/2 + 1)*(ky + nY*kz)] for kx = 0 .. nX/2. The values
   * should have the symmetry of a real convolution: r[-k] = r[k], where each index is periodic. This
   * relates pairs of stored values for kx = 0 and kx = nX/2.
   *
   * @param recip The reciprocal space data of size (nX/2 + 1) * nY * nZ.
   */
  public void setRecip(double[] recip) {
    // Reorder the reciprocal space data into the order it is needed by the convolution routine.
    for (int index = 0, offset = 0, y = 0; y < nY; y++) {
      for (int x = 0; x < nX1; x++, offset += 1) {
        for (int i = 0, z = offset; i < nZ; i++, z += nX1 * nY) {
          this.recip[index++] = recip[z];
        }
      }
    }
  }
}

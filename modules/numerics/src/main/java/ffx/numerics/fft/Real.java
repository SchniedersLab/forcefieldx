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

import static java.lang.System.arraycopy;
import static org.apache.commons.math3.util.FastMath.PI;
import static org.apache.commons.math3.util.FastMath.cos;
import static org.apache.commons.math3.util.FastMath.sin;

/**
 * Compute the FFT of real, double precision data of even length n (n .GE. 4) using a Complex
 * transform of length n/2.
 * <p>
 * All transforms are in-place and require n + 2 values beginning at the supplied offset.
 * <PRE>
 * Real space: x[i] = data[offset + i] for i = 0 .. n-1 (the final 2 values are padding).
 * Frequency space: Re(X[k]) = data[offset + 2*k] and Im(X[k]) = data[offset + 2*k + 1] for k = 0 .. n/2.
 * </PRE>
 * The remaining frequency space values are defined by symmetry: X[n-k] = conjugate(X[k]).
 *
 * @author Michal J. Schnieders<br> Derived from: <br> Bruce R. Miller bruce.miller@nist.gov <br>
 * Contribution of the National Institute of Standards and Technology, not subject to copyright.
 * <br>
 * Derived from:<br> GSL (Gnu Scientific Library) FFT Code by Brian Gough bjg@vvv.lanl.gov
 * @see <ul>
 * <li><a href="http://dx.doi.org/10.1109/TASSP.1987.1165220" target="_blank"> Henrik V.
 * Sorenson, Douglas L. Jones, Michael T. Heideman, and C. Sidney Burrus. Real-valued fast
 * fourier fft algorithms. IEEE Transactions on Acoustics, Speech, and Signal Processing,
 * ASSP-35(6):849–863, 1987. </a>
 * <li><a href="http://www.jstor.org/stable/2003354" target="_blank">J. W. Cooley and J. W.
 * Tukey, Mathematics of Computation 19 (90), 297 (1965) </a>
 * <li><a href="http://en.wikipedia.org/wiki/Fast_Fourier_transform" target="_blank">FFT at
 * Wikipedia </a>
 * </ul>
 * @since 1.0
 */
public class Real {

  private final Complex complexFFT;
  private final int n;
  private final int halfN;
  /**
   * Cached values of cos(2*PI*i/n) for i = 0 .. n/2-1.
   */
  private final double[] cosines;
  /**
   * Cached values of sin(2*PI*i/n) for i = 0 .. n/2-1.
   */
  private final double[] sines;
  private final double[] work;

  /**
   * Constructs a Complex FFT of length (n / 2) for real data of length n.
   *
   * @param n the length of the real data, which must be even and at least 4.
   * @throws IllegalArgumentException if n is odd or less than 4.
   */
  public Real(int n) {
    if (n < 4 || n % 2 != 0) {
      throw new IllegalArgumentException(
          " The length of a real FFT must be even and at least 4: " + n);
    }
    this.n = n;
    halfN = n / 2;
    // Compute each twiddle factor directly, rather than by recurrence, to avoid accumulating round-off.
    cosines = new double[halfN];
    sines = new double[halfN];
    for (int i = 0; i < halfN; i++) {
      double theta = PI * i / halfN;
      cosines[i] = cos(theta);
      sines[i] = sin(theta);
    }
    complexFFT = new Complex(halfN);
    work = new double[n + 2];
  }

  /**
   * Compute the forward FFT of real data, leaving the n/2 + 1 unique complex values in data.
   *
   * @param data   Input data, which must contain n + 2 values beginning at the offset.
   * @param offset Offset to the beginning of the data.
   */
  public void fft(double[] data, int offset) {
    complexFFT.fft(data, offset, 2);
    unpack(data, offset);
  }

  /**
   * Compute the (un-normalized) inverse FFT, leaving n real values in data. The result is n times the
   * normalized inverse. The final 2 values (the padding) are not meaningful upon return.
   *
   * @param data   Input data, which must contain n + 2 values beginning at the offset.
   * @param offset Offset to the beginning of the data.
   */
  public void ifft(double[] data, int offset) {
    pack(data, offset);
    complexFFT.ifft(data, offset, 2);
    // Renormalize the 1/2 length fft.
    int ii = offset;
    for (int i = 0; i < n; i++) {
      data[ii++] *= 2.0;
    }
  }

  /**
   * Compute the normalized inverse FFT, leaving n real values in data. The final 2 values (the
   * padding) are not meaningful upon return.
   *
   * @param data   Input data, which must contain n + 2 values beginning at the offset.
   * @param offset Offset to the beginning of the data.
   */
  public void inverse(double[] data, int offset) {
    ifft(data, offset);

    // normalize inverse FFT with 1/n.
    double norm = normalization();
    for (int i = 0; i < n; i++) {
      final int index = offset + i;
      data[index] *= norm;
    }
  }

  /**
   * Return the normalization factor. Multiply the elements of the back-transformed data to get the
   * normalized inverse.
   *
   * @return a double.
   */
  private double normalization() {
    return 1.0 / n;
  }

  /**
   * Unpack following the forward Complex FFT.
   *
   * @param data   Input data.
   * @param offset Offset to the beginning of the data.
   */
  private void unpack(double[] data, int offset) {
    arraycopy(data, offset, work, 0, n);
    final double d0 = work[0];
    final double d1 = work[1];
    final int on = offset + n;
    final int o1 = offset + 1;
    data[offset] = d0 + d1;
    data[o1] = 0.0;
    data[on] = d0 - d1;
    data[on + 1] = 0.0;
    for (int i = 1; i < halfN; i++) {
      double wr = cosines[i];
      double wi = -sines[i];
      int i1 = 2 * i;
      double rk = work[i1];
      double ik = work[i1 + 1];
      int i2 = n - 2 * i;
      double rn = work[i2];
      double in = work[i2 + 1];
      double s1r = 0.5 * (rk + rn);
      double s1i = 0.5 * (ik - in);
      double s2r = 0.5 * (ik + in);
      double s2i = 0.5 * (rn - rk);
      double fr = s1r + wr * s2r - wi * s2i;
      double fi = s1i + wi * s2r + wr * s2i;
      data[i1 + offset] = fr;
      data[i1 + 1 + offset] = fi;
    }
  }

  /**
   * Pack prior to inverse Complex FFT.
   *
   * @param data   Input data.
   * @param offset Offset to the beginning of the data.
   */
  private void pack(double[] data, int offset) {
    arraycopy(data, offset, work, 0, n + 2);
    for (int i = 0; i < halfN; i++) {
      double wr = cosines[i];
      double wi = sines[i];
      int i1 = 2 * i;
      double fkr = work[i1];
      double fki = work[i1 + 1];
      int i2 = n - 2 * i;
      double fnr = work[i2];
      double fni = -work[i2 + 1];
      double s1r = fkr + fnr;
      double s1i = fki + fni;
      double s2r = fkr - fnr;
      double s2i = fki - fni;
      double fr = s2r * wr - s2i * wi;
      double fi = s2r * wi + s2i * wr;
      data[i1 + offset] = 0.5 * (s1r - fi);
      data[i1 + 1 + offset] = 0.5 * (s1i + fr);
    }
  }
}

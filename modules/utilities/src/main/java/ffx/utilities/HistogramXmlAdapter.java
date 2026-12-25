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
package ffx.utilities;

import jakarta.xml.bind.annotation.adapters.XmlAdapter;

import java.util.logging.Logger;

import static java.lang.Double.parseDouble;
import static java.lang.String.format;

/**
 * Write/read Histogram data to/from a String.
 * The String is an array of lines separated by System dependent line separators.
 * Each line (row) corresponds to a fixed lambda.
 * The columns are a space-separated list of weights for the dUdL bins.
 *
 * @author Michael J. Schnieders
 * @see jakarta.xml.bind.annotation.adapters.XmlAdapter
 * @since 1.0
 */
public class HistogramXmlAdapter extends XmlAdapter<String, double[][]> {

  /**
   * The logger for this class.
   */
  public static final Logger logger = Logger.getLogger(HistogramXmlAdapter.class.getName());

  /**
   * Default constructor.
   */
  public HistogramXmlAdapter() {
    // Default constructor.
  }

  /**
   * Convert the histogram data string to a 2D double array.
   *
   * @param value String containing the Histogram data.
   * @return The data.
   */
  @Override
  public double[][] unmarshal(String value) {
    double[][] data;
    try {
      String[] lines = value.split(System.lineSeparator());
      int lambdaBins = lines.length;
      data = new double[lambdaBins][];
      for (int i = 0; i < lambdaBins; i++) {
        String[] countToks = lines[i].split(" +");
        int dUdLBins = countToks.length;
        data[i] = new double[dUdLBins];
        double[] row = data[i];
        for (int j = 0; j < dUdLBins; j++) {
          row[j] = parseDouble(countToks[j]);
        }
      }
    } catch (Exception e) {
      logger.warning(" Returning a null histogram due to an XML parsing exception:\n " + e);
      data = null;
    }
    return data;
  }

  /**
   * Convert the 2D histogram double array into a String.
   *
   * @param data The histogram data.
   * @return A String representation of the data.
   */
  @Override
  public String marshal(double[][] data) {
    StringBuilder sb = new StringBuilder();
    for (double[] row : data) {
      sb.append(format("%.16e", row[0]));
      int dUdLBins = row.length;
      for (int j = 1; j < dUdLBins; j++) {
        sb.append(" ").append(format("%.16e", row[j]));
      }
      sb.append(System.lineSeparator());
    }
    return sb.toString();
  }
}


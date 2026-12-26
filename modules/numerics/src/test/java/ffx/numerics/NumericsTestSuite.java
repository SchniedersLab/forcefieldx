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
package ffx.numerics;

import ffx.numerics.estimator.MBARHarmonicOscillatorsTest;
import ffx.numerics.fft.FFTTestSuite;
import ffx.numerics.func1d.QuasiLinearSwitchTest;
import ffx.numerics.integrate.Integrate1DTest;
import ffx.numerics.integrate.IntegrationTest;
import ffx.numerics.math.BootStrapStatisticsTest;
import ffx.numerics.math.ComplexNumberTest;
import ffx.numerics.math.Double3Test;
import ffx.numerics.math.DoubleMathTest;
import ffx.numerics.math.Float3Test;
import ffx.numerics.math.FloatMathTest;
import ffx.numerics.math.HilbertCurveTransformsTest;
import ffx.numerics.math.MatrixMathTest;
import ffx.numerics.math.RunningStatisticsTest;
import ffx.numerics.math.ScalarMathTest;
import ffx.numerics.math.SquareRootTest;
import ffx.numerics.math.SummaryStatisticsTest;
import ffx.numerics.multipole.MultipoleTestSuite;
import ffx.numerics.special.ErfTest;
import ffx.numerics.special.ModifiedBesselTest;
import ffx.numerics.spline.UniformBSplineTest;
import org.junit.runner.RunWith;
import org.junit.runners.Suite;
import org.junit.runners.Suite.SuiteClasses;

/** NumericsTestSuite collects all Unit tests from the ffx.numerics package. */
@RunWith(Suite.class)
@SuiteClasses({
    BootStrapStatisticsTest.class,
    ComplexNumberTest.class,
    Double3Test.class,
    DoubleMathTest.class,
    ErfTest.class,
    Float3Test.class,
    FloatMathTest.class,
    FFTTestSuite.class,
    HilbertCurveTransformsTest.class,
    Integrate1DTest.class,
    IntegrationTest.class,
    MBARHarmonicOscillatorsTest.class,
    MatrixMathTest.class,
    ModifiedBesselTest.class,
    MultipoleTestSuite.class,
    RunningStatisticsTest.class,
    ScalarMathTest.class,
    SquareRootTest.class,
    SummaryStatisticsTest.class,
    UniformBSplineTest.class,
    QuasiLinearSwitchTest.class
})
public class NumericsTestSuite {

}

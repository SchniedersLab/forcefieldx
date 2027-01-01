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
package ffx.algorithms.commands;

import ffx.algorithms.misc.AlgorithmsTest;
import ffx.numerics.estimator.MultistateBennettAcceptanceRatio;
import ffx.utilities.Constants;
import org.junit.Assert;
import org.junit.Test;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

public class MBARFilesTest extends AlgorithmsTest {

    /**
     * Tests MBAR groovy script that reads in MBAR files.
     */
    @Test
    public void testMBARFiles() {
        String filepath = getResourcePath("testBar/mbarFiles");
        String[] args = {"--seed", "zeros", "--nb", "0", "--allFrames", filepath};
        binding.setVariable("args", args);

        MBAR mbar = new MBAR(binding).run();
        Assert.assertNotNull(mbar);

        // Check the results
        MultistateBennettAcceptanceRatio mbarEstimator = mbar.mbar;
        Assert.assertNotNull(mbarEstimator);

        double sum = mbarEstimator.getTotalFreeEnergyDifference();
        // PyMBAR 4.0.3
        Assert.assertEquals(72.7092228154, sum, 1e-6);
        Assert.assertEquals(0.0380709134, mbarEstimator.getTotalFEDifferenceUncertainty(), 1e-6);
        Assert.assertEquals(16.3748151865, mbarEstimator.getEnthalpyDifferences()[0], 1e-5);
        Assert.assertEquals(-1.0137196889, mbarEstimator.getEnthalpyDifferences()[9], 1e-5);
    }

    /**
     * Evaluate the energies of two windows at 310 K, and analyze them. The temperature has to be written to
     * the MBAR files, and used by the analysis.
     */
    @Test
    public void testTemperature() throws IOException {
        // An archive with two snapshots.
        List<String> snapshot = Files.readAllLines(Path.of(getResourcePath("watertiny.xyz")));
        List<String> archive = new ArrayList<>(snapshot);
        snapshot.set(1, "    9.421500     9.421500     9.421500    90.000000    90.000000    90.000000");
        archive.addAll(snapshot);

        Path directory = registerTemporaryDirectory();
        for (int window = 0; window < 2; window++) {
            Path windowDirectory = Files.createDirectory(directory.resolve(Integer.toString(window)));
            Path xyz = windowDirectory.resolve("water.xyz");
            Files.write(xyz, snapshot);
            Files.write(windowDirectory.resolve("water.arc"), archive);
            Files.writeString(windowDirectory.resolve("water.properties"), "forcefield amoeba-water-2003\n");
            String[] args = {"-t", "310", "--nL", "2", "--lD", "--ac", "1-3", xyz.toString()};
            binding.setVariable("args", args);
            new MBAR(binding).run();
        }

        // Each header has the number of snapshots and the temperature.
        Path mbarFiles = directory.resolve("mbarFiles");
        for (String name : List.of("energy_0", "energy_1", "derivatives_0", "derivatives_1")) {
            List<String> lines = Files.readAllLines(mbarFiles.resolve(name + ".mbar"));
            Assert.assertEquals("Header of " + name, "2 310.0 lambdas 0.0 1.0", lines.getFirst());
            Assert.assertEquals(3, lines.size());
        }

        String[] args = {"--seed", "zeros", mbarFiles.toString()};
        binding.setVariable("args", args);
        MBAR mbar = new MBAR(binding).run();
        for (double rt : mbar.mbar.rtValues) {
            Assert.assertEquals(310.0 * Constants.R, rt, 1.0e-10);
        }
    }
}

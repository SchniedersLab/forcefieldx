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
import org.junit.Assert;
import org.junit.Test;

public class GenZTest extends AlgorithmsTest{

    @Test
    public void testGenZ(){
        if (!ffxOpenMM) {
            return;
        }

        String filepath = getResourcePath("DEHK.genz.pdb");
        String[] args = {"--tR", "--pH", "7.0", "--rEE", "2.0", "--kPH 2.0", "-O", filepath};
        binding.setVariable("args", args);

        GenZpKa genZ = new GenZpKa(binding).run();
        algorithmsScript = genZ;

        double expectedAspPop = 1.00;
        double actualAspPop = genZ.getPopulationArray()[0][0];
        Assert.assertEquals(expectedAspPop, actualAspPop, 0.0001);

        double expectedAshPop = 0.00;
        double actualAshPop = genZ.getPopulationArray()[0][1];
        Assert.assertEquals(expectedAshPop, actualAshPop, 0.0001);

        double expectedGluPop = 1.00;
        double actualGluPop = genZ.getPopulationArray()[1][0];
        Assert.assertEquals(expectedGluPop, actualGluPop, 0.0001);

        double expectedGlhPop = 0.00;
        double actualGlhPop = genZ.getPopulationArray()[1][1];
        Assert.assertEquals(expectedGlhPop, actualGlhPop, 0.0001);

        double expectedHisPop = 0.00;
        double actualHisPop = genZ.getPopulationArray()[2][0];
        Assert.assertEquals(expectedHisPop, actualHisPop, 0.001);

        double expectedHiePop = 0.285801;
        double actualHiePop = genZ.getPopulationArray()[2][1];
        Assert.assertEquals(expectedHiePop, actualHiePop, 0.001);

        double expectedHidPop = 0.714199;
        double actualHidPop = genZ.getPopulationArray()[2][1];
        Assert.assertEquals(expectedHidPop, actualHidPop, 0.001);

        double expectedLysPop = 1.00;
        double actualLysPop = genZ.getPopulationArray()[3][0];
        Assert.assertEquals(expectedLysPop, actualLysPop, 0.0001);

        double expectedLydPop = 0.00;
        double actualLydPop = genZ.getPopulationArray()[3][1];
        Assert.assertEquals(expectedLydPop, actualLydPop, 0.0001);

    }

    @Test
    public void testGenZHelp() {
        String[] args = {"-h"};
        binding.setVariable("args", args);

        // Evaluate the script.
        GenZpKa genZ = new GenZpKa(binding).run();
        algorithmsScript = genZ;
    }
}

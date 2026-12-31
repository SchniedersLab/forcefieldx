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
package ffx.potential.commands;

import ffx.crystal.Crystal;
import ffx.crystal.SymOp;
import ffx.potential.parsers.SystemFilter;
import ffx.potential.utils.PotentialTest;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import static java.lang.String.format;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Tests ImportCIF command to determine that files are being translated correctly.
 *
 * @author Aaron J. Nessler
 */

public class ImportCIFTest extends PotentialTest {

  /**
   * Test a basic CIF to XYZ conversion.
   */
  @Test
  public void testImportCIF() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("CBZ16.cif");
    String xyzpath = getResourcePath("cbz.xyz");
    String[] args = {cifpath, xyzpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.

    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".XYZ"));
  }

  /**
   * Test writing out a CIF file (XYZ to CIF).
   */
  @Test
  public void testImportCIFWriteAsCIF() {
    // Set up the input arguments for the ImportCIF script.
    String filepath = getResourcePath("paracetamol.xyz");
    String[] args = {"--sc", filepath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".CIF"));

    // Writing a CIF file must not change how later files are named.
    assertEquals("paracetamol.xyz_2", SystemFilter.version(new File(filepath)).getName());
  }

  /**
   * Test ImportCIF when the CIF file is missing hydrogen atoms.
   */
  @Test
  public void testImportCIFNoHydrogen() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("CBZ03.cif");
    String xyzpath = getResourcePath("cbz.xyz");
    String[] args = {"--fl", cifpath, xyzpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".XYZ"));
  }

  /**
   * Test ImportCIF when several molecules are included in asymmetric unit.
   */
  @Test
  public void testImportCIFMultipleMolecules() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("1183240.cif");
    String xyzpath = getResourcePath("asplyswat.xyz");
    String[] args = {cifpath, xyzpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".XYZ"));
  }

  /**
   * Test ImportCIF when similar (but different) molecules are in asymmetric unit.
   */
  @Test
  public void testImportCIFzPrimeChallenge() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("1183241.cif");
    String xyzpath = getResourcePath("glulys.xyz");
    String[] args = {"--fl", cifpath, xyzpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".XYZ"));
  }

  /**
   * Test ImportCIF on concatenated CIF files (produces multiple ARC files).
   */
  @Test
  public void testImportCIFarc() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("cbzs.cif");
    String xyzpath = getResourcePath("cbz.xyz");
    String[] args = {"--fl", cifpath, xyzpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(3, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".ARC"));
  }

  /**
   * Test ImportCIF across a molecular disulfide bond.
   */
  @Test
  public void testImportCIFdisulfide() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("UFAGIS01.cif");
    String xyzpath = getResourcePath("uf.xyz");
    String[] args = {cifpath, xyzpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".XYZ"));
  }

  /**
   * Test ImportCIF conversion to PDB.
   */
  @Test
  public void testImportCIFpdb() {
    // Set up the input arguments for the ImportCIF script.
    String cifpath = getResourcePath("288726.cif");
    String pdbpath = getResourcePath("ALA-HIE.pdb");
    String[] args = {cifpath, pdbpath};
    binding.setVariable("args", args);
    binding.setVariable("baseDir", registerTemporaryDirectory().toFile());

    // Construct and evaluate the ImportCIF script.
    ImportCIF ImportCIF = new ImportCIF(binding).run();
    potentialScript = ImportCIF;

    assertEquals(1, ImportCIF.createdFiles.length);
    assertTrue(ImportCIF.createdFiles[0].toUpperCase().contains(".PDB"));
  }

  /**
   * If the symmetry operators do not match a supported space group, then the asymmetric unit is expanded to P1.
   * The first name is not supported, while the second is supported for a different choice of origin.
   */
  @Test
  public void testImportCIFExpandToP1() throws IOException {
    // The Pbca operators for coordinates that are shifted by +1/4 along the a-axis.
    String[] symOps = {"x,y,z", "-x,-y,z+1/2", "x+1/2,-y+1/2,-z", "-x+1/2,y+1/2,-z+1/2",
        "-x+1/2,-y,-z", "x-1/2,y,-z-1/2", "-x,y-1/2,z", "x,-y-1/2,z-1/2"};
    Crystal crystal = new Crystal(9.1245, 10.4518, 24.8224, 90.0, 90.0, 90.0, "P b c a");
    List<double[]> asymmetricUnit = readXYZ(importCIF("CBZ16.cif", Files.readString(resource("CBZ16.cif")), "cbz"));
    assertEquals(30, asymmetricUnit.size());

    for (String name : new String[] {"P b c a (a+1/4,b,c)", "P b c a"}) {
      List<String> atoms = new ArrayList<>();
      for (String line : Files.readAllLines(resource("CBZ16.cif"))) {
        String[] tokens = line.split(" +");
        // Atoms have a label, element, 3 coordinates, an isotropic temperature factor and its type.
        if (tokens.length > 7 && tokens[6].matches("U(ani|iso)")) {
          double x = Double.parseDouble(tokens[2].replaceAll("\\(.*", "")) + 0.25;
          atoms.add(format("%s %s %.6f %s %s", tokens[0], tokens[1], x, tokens[3], tokens[4]));
        }
      }
      Path file = importCIF("shifted.cif", createCIF(name, crystal, symOps, atoms), "cbz");
      assertTrue(Files.readString(file.resolveSibling("shifted.properties")).contains("spacegroup P1\n"));

      // Each symmetry mate of the original crystal is generated once.
      List<double[]> unitCell = readXYZ(file);
      assertEquals(8 * asymmetricUnit.size(), unitCell.size());
      double[] mate = new double[3];
      for (int i = 0; i < unitCell.size(); i++) {
        double[] expected = asymmetricUnit.get(i % asymmetricUnit.size());
        double[] xyz = unitCell.get(i);
        int matches = 0;
        for (SymOp symOp : crystal.spaceGroup.symOps) {
          crystal.applySymOp(expected, mate, symOp);
          double r2 = crystal.image(xyz[0] - 0.25 * crystal.a - mate[0], xyz[1] - mate[1], xyz[2] - mate[2]);
          if (r2 < 1.0e-6) {
            matches++;
          }
        }
        assertEquals("Atom " + (i + 1), 1, matches);
      }
    }
  }

  /**
   * A molecule on a special position is only written once.
   */
  @Test
  public void testImportCIFExpandToP1SpecialPosition() throws IOException {
    Crystal crystal = new Crystal(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P 1");
    // The first water is on the 2-fold axis.
    List<String> atoms = List.of("O1 O 0.0 0.1 0.0", "H1 H 0.0757 0.1587 0.0", "H2 H -0.0757 0.1587 0.0",
        "O2 O 0.3 0.5 0.2", "H3 H 0.3757 0.5587 0.2", "H4 H 0.2243 0.5587 0.2");
    String cif = createCIF("unknown", crystal, new String[] {"x,y,z", "-x,y,-z"}, atoms);
    List<double[]> unitCell = readXYZ(importCIF("water.cif", cif, "isolated-water"));
    assertEquals(9, unitCell.size());
  }

  /**
   * The command line overrides the space group of the CIF.
   */
  @Test
  public void testImportCIFOverrideSpaceGroup() throws IOException {
    String cif = Files.readString(resource("CBZ16.cif"));
    for (String[] option : new String[][] {{"--sg", "19"}, {"--name", "P 21 21 21"}}) {
      Path file = importCIF("CBZ16.cif", cif, "cbz", option);
      assertEquals(30, readXYZ(file).size());
      assertTrue(Files.readString(file.resolveSibling("CBZ16.properties")).contains("spacegroup P212121\n"));
    }
  }

  /**
   * Import a CIF file in a new directory.
   *
   * @param name    The file name of the CIF.
   * @param cif     The contents of the CIF.
   * @param input   The base name of the parameterized XYZ file.
   * @param options Options for ImportCIF.
   * @return The path of the XYZ file that is written.
   */
  private Path importCIF(String name, String cif, String input, String... options) throws IOException {
    Path directory = registerTemporaryDirectory();
    Files.writeString(directory.resolve(name), cif);
    for (String file : new String[] {input + ".xyz", "CBZ.patch"}) {
      Files.copy(resource(file), directory.resolve(file));
    }
    Files.writeString(directory.resolve(input + ".properties"),
        input.equals("cbz") ? "parameters CBZ.patch\n" : "forcefield amoeba-water-2003\n");
    List<String> args = new ArrayList<>(List.of(options));
    args.add(directory.resolve(name).toString());
    args.add(directory.resolve(input + ".xyz").toString());
    binding.setVariable("args", args.toArray(new String[0]));
    binding.setVariable("baseDir", directory.toFile());
    ImportCIF importCIF = new ImportCIF(binding).run();
    potentialScript = importCIF;
    assertEquals(1, importCIF.createdFiles.length);
    return Path.of(importCIF.createdFiles[0]);
  }

  /**
   * Create a CIF.
   *
   * @param name    The space group name.
   * @param crystal The unit cell.
   * @param symOps  The symmetry operators.
   * @param atoms   The label, element and fractional coordinates for each atom.
   * @return The contents of the CIF.
   */
  private static String createCIF(String name, Crystal crystal, String[] symOps, List<String> atoms) {
    StringBuilder sb = new StringBuilder("data_test\n");
    sb.append(format("_space_group_name_H-M_alt '%s'\n", name));
    sb.append(format("_cell_length_a %f\n_cell_length_b %f\n_cell_length_c %f\n", crystal.a, crystal.b, crystal.c));
    sb.append(format("_cell_angle_alpha %f\n_cell_angle_beta %f\n_cell_angle_gamma %f\n",
        crystal.alpha, crystal.beta, crystal.gamma));
    sb.append("loop_\n_space_group_symop_operation_xyz\n");
    for (String symOp : symOps) {
      sb.append(format("'%s'\n", symOp));
    }
    sb.append("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n"
        + "_atom_site_fract_z\n");
    for (String atom : atoms) {
      sb.append(atom).append("\n");
    }
    return sb.toString();
  }

  /**
   * Read the coordinates of an XYZ file.
   *
   * @param file The XYZ file.
   * @return The Cartesian coordinates of each atom.
   */
  private static List<double[]> readXYZ(Path file) throws IOException {
    List<String> lines = Files.readAllLines(file);
    int n = Integer.parseInt(lines.getFirst().trim().split(" +")[0]);
    List<double[]> atoms = new ArrayList<>();
    for (String line : lines.subList(lines.size() - n, lines.size())) {
      String[] tokens = line.trim().split(" +");
      atoms.add(new double[] {Double.parseDouble(tokens[2]), Double.parseDouble(tokens[3]),
          Double.parseDouble(tokens[4])});
    }
    return atoms;
  }

  /**
   * Get the path of a test resource.
   */
  private Path resource(String name) {
    return Path.of(getResourcePath(name));
  }

  /**
   * Print out help message.
   */
  @Test
  public void testImportCIFHelp() {
    // Set up the input arguments for the ImportCIF script.
    String[] args = {"-h"};
    binding.setVariable("args", args);

    // Construct and evaluate the ImportCIF script.
    potentialScript = new ImportCIF(binding).run();
  }
}
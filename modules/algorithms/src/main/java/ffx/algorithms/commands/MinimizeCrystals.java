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

import ffx.algorithms.cli.AlgorithmsCommand;
import ffx.algorithms.cli.MinimizeOptions;
import ffx.algorithms.optimize.CrystalMinimize;
import ffx.algorithms.optimize.Minimize;
import ffx.crystal.Crystal;
import ffx.numerics.Potential;
import ffx.potential.ForceFieldEnergy;
import ffx.potential.MolecularAssembly.FractionalMode;
import ffx.potential.XtalEnergy;
import ffx.potential.cli.AtomSelectionOptions;
import ffx.potential.parsers.PDBFilter;
import ffx.potential.parsers.SystemFilter;
import ffx.potential.parsers.XYZFilter;
import ffx.utilities.FFXBinding;
import ffx.utilities.FileUtils;
import org.apache.commons.io.FilenameUtils;
import picocli.CommandLine.Command;
import picocli.CommandLine.Mixin;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

import java.io.File;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static java.lang.String.format;
import static org.apache.commons.math3.util.FastMath.abs;

/**
 * The MinimizeCrystals script uses a limited-memory BFGS algorithm to minimize the
 * energy of a crystal, including both coordinates and unit cell parameters.
 * <br>
 * Usage:
 * <br>
 * ffxc MinimizeCrystals [options] &lt;filename&gt;
 */
@Command(description = " Minimize crystal unit cell parameters.", name = "MinimizeCrystals")
public class MinimizeCrystals extends AlgorithmsCommand {

  @Mixin
  private MinimizeOptions minimizeOptions;

  @Mixin
  private AtomSelectionOptions atomSelectionOptions;

  /**
   * -c or --coords to cycle between lattice and coordinate optimization until both satisfy the convergence criteria.
   */
  @Option(names = {"-c", "--coords"}, paramLabel = "false", defaultValue = "false",
      description = "Cycle between lattice and coordinate optimization instead of optimizing both together.")
  private boolean coords;

  /**
   * -f or --fractional to set how atoms follow the unit cell as lattice parameters change [ATOM/MOLECULE/OFF].
   */
  @Option(names = {"-f", "--fractional"}, paramLabel = "MOLECULE", defaultValue = "MOLECULE",
      description = "How atoms follow the unit cell when lattice parameters change: MOLECULE (molecular centers "
          + "of mass keep their fractional coordinates), ATOM (every atom keeps its fractional coordinates) "
          + "or OFF (atoms keep their Cartesian coordinates). MOLECULE usually converges fastest when "
          + "coordinates and lattice are optimized together (the default is MOLECULE).")
  private String fractional;

  /**
   * -t or --tensor to print out partial derivatives of the energy with respect to unit cell parameters.
   */
  @Option(names = {"-t", "--tensor"}, paramLabel = "false", defaultValue = "false",
      description = "Compute partial derivatives of the energy with respect to unit cell parameters.")
  private boolean tensor;

  /**
   * --et or --energyTolerance End minimization if new energy deviates less than this tolerance.
   */
  @Option(names = {"--et", "--energyTolerance"}, paramLabel = "1.0e-10", defaultValue = "1.0e-10",
      description = "End minimization if new energy deviates less than this tolerance.")
  private double tolerance;

  /**
   * --mi or --minimumIterations End minimization if fewer iterations were taken for both coordinate and lattice minimization.
   */
  @Option(names = {"--mi", "--minimumIterations"}, paramLabel = "-1", defaultValue = "-1",
      description = "End minimization if it starts to cycle between small coordinate and lattice parameter fluctuations.")
  private int minIterations;

  /**
   * --cy or --cycles End minimization if it has cycled between lattice parameters and coordinates more than this value.
   */
  @Option(names = {"--cy", "--cycles"}, paramLabel = "-1", defaultValue = "-1",
      description = "End minimization if it has cycled between lattice parameters and coordinates more than this value.")
  private int cycles;

  /**
   * The final argument(s) should be an XYZ or PDB filename.
   */
  @Parameters(arity = "1", paramLabel = "file", description = "Atomic coordinate files in PDB or XYZ format.")
  private String filename = null;

  private XtalEnergy xtalEnergy;
  private CrystalMinimize crystalMinimize;

  // The outcome of the last minimization, reported by getResults().
  private double resultEnergy;
  private double resultRMSGradient;
  private int resultIterations;
  private int resultStatus;
  private double initialVolume;

  /**
   * CrystalMin Constructor.
   */
  public MinimizeCrystals() {
    super();
  }

  /**
   * CrystalMin Constructor.
   *
   * @param binding The Binding to use.
   */
  public MinimizeCrystals(FFXBinding binding) {
    super(binding);
  }

  /**
   * MinimizeCrystals constructor that sets the command line arguments.
   *
   * @param args Command line arguments.
   */
  public MinimizeCrystals(String[] args) {
    super(args);
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public MinimizeCrystals run() {

    // Init the context and bind variables.
    if (!init()) {
      return this;
    }

    // Load the MolecularAssembly.
    activeAssembly = getActiveAssembly(filename);
    if (activeAssembly == null) {
      logger.info(helpString());
      return this;
    }

    // Set the filename
    filename = activeAssembly.getFile().getAbsolutePath();

    logger.info("\n Running CrystalMinimize on " + filename);
    logger.info("\n RMS gradient convergence criteria: " + minimizeOptions.getEps());

    atomSelectionOptions.setActiveAtoms(activeAssembly);

    ForceFieldEnergy forceFieldEnergy = activeAssembly.getPotentialEnergy();
    xtalEnergy = new XtalEnergy(forceFieldEnergy, activeAssembly, coords);
    xtalEnergy.setFractionalCoordinateMode(FractionalMode.MOLECULE);
    SystemFilter systemFilter = algorithmFunctions.getFilter();

    // Apply fractional coordinate mode.
    if (fractional != null && !fractional.isEmpty()) {
      try {
        FractionalMode mode = FractionalMode.valueOf(fractional.toUpperCase());
        xtalEnergy.setFractionalCoordinateMode(mode);
      } catch (Exception ignored) {
        logger.info(" Unrecognized fractional coordinate mode: " + fractional);
        logger.info(" Fractional coordinate mode is set to MOLECULE.");
      }
    }

    runMinimize();

    if (tensor) {
      crystalMinimize.printTensor();
    }

    // Handle Single Topology Cases.
    if (baseDir == null || !baseDir.exists() || !baseDir.isDirectory() || !baseDir.canWrite()) {
      baseDir = new File(FilenameUtils.getFullPath(filename));
    }

    String dirName = baseDir.toString() + File.separator;
    String name = FilenameUtils.getName(filename);
    String ext = FilenameUtils.getExtension(name);
    name = FilenameUtils.removeExtension(name);
    File saveFile;
    PDBFilter pdbFilter = null;
    XYZFilter xyzFilter = null;

    if (ext.toUpperCase().contains("XYZ")) {
      saveFile = new File(dirName + name + ".xyz");
      xyzFilter = new XYZFilter(saveFile, activeAssembly, activeAssembly.getForceField(),
          activeAssembly.getProperties());
      algorithmFunctions.saveAsXYZ(activeAssembly, saveFile);
    } else if (ext.toUpperCase().contains("ARC")) {
      saveFile = new File(dirName + name + ".arc");
      saveFile = algorithmFunctions.versionFile(saveFile);
      xyzFilter = new XYZFilter(saveFile, activeAssembly, activeAssembly.getForceField(),
          activeAssembly.getProperties());
      algorithmFunctions.saveAsXYZ(activeAssembly, saveFile);
    } else {
      saveFile = new File(dirName + name + ".pdb");
      saveFile = algorithmFunctions.versionFile(saveFile);
      pdbFilter = new PDBFilter(saveFile, activeAssembly, activeAssembly.getForceField(),
          activeAssembly.getProperties());
      int numModels = systemFilter.countNumModels();
      if (numModels > 1) {
        pdbFilter.setModelNumbering(0);
      }
      pdbFilter.writeFile(saveFile, true, false, false);
    }

    if (systemFilter instanceof XYZFilter || systemFilter instanceof PDBFilter) {
      while (systemFilter.readNext()) {
        if (systemFilter instanceof PDBFilter) {
          FileUtils.append(saveFile, "ENDMDL\n");
          runMinimize();
          pdbFilter.writeFile(saveFile, true, false, false);
        } else if (systemFilter instanceof XYZFilter) {
          runMinimize();
          xyzFilter.writeFile(saveFile, true);
        }
      }

      if (systemFilter instanceof PDBFilter) {
        FileUtils.append(saveFile, "END\n");
      }
    }

    return this;
  }

  private void runMinimize() {
    logger.info("\n Crystal Minimizing " + activeAssembly.getName());
    initialVolume = activeAssembly.getCrystal().getUnitCell().volume;
    resultIterations = 0;
    crystalMinimize = new CrystalMinimize(activeAssembly, xtalEnergy, algorithmListener);
    crystalMinimize.minimize(minimizeOptions.getNBFGS(), minimizeOptions.getEps(), minimizeOptions.getIterations());
    recordLatticeResult(crystalMinimize);
    logger.info("\n Crystal Minimization Complete.");
    double energy = crystalMinimize.getEnergy();

    // Complete rounds of coordinate and lattice optimization.
    if (coords) {
      ForceFieldEnergy forceFieldEnergy = activeAssembly.getPotentialEnergy();
      Minimize minimize = new Minimize(activeAssembly, forceFieldEnergy, algorithmListener);
      int numCycles = 0;
      while (true) {
        // Complete a round of coordinate optimization.
        minimize.minimize(minimizeOptions.getNBFGS(), minimizeOptions.getEps(), minimizeOptions.getIterations());
        recordCoordinateResult(minimize);
        double newEnergy = minimize.getEnergy();
        int status = minimize.getStatus();
        if (status != 0) {
          break;
        }
        if (abs(newEnergy - energy) <= tolerance) {
          break;
        }
        energy = newEnergy;

        // Complete a round of lattice optimization.
        crystalMinimize.minimize(minimizeOptions.getNBFGS(), minimizeOptions.getEps(), minimizeOptions.getIterations());
        recordLatticeResult(crystalMinimize);
        newEnergy = crystalMinimize.getEnergy();
        status = crystalMinimize.getStatus();
        if (status != 0) {
          break;
        }
        if (abs(newEnergy - energy) <= tolerance) {
          break;
        }
        energy = newEnergy;
        if (minimize.getIterations() == 0 && crystalMinimize.getIterations() == 0) {
          // Both the coordinates and the lattice already satisfy the convergence criterion. The
          // energy comparison can not end the cycling, because energies with and without the
          // gradient differ by more than a tight energy tolerance (e.g., due to polarization SCF noise).
          break;
        }
        if (minIterations > 0) {
          int coordIters = minimize.getIterations();
          int latticeIters = crystalMinimize.getIterations();
          if (coordIters < minIterations && latticeIters < minIterations) {
            // Prevent looping between similar structures (i.e., A-min to->B, B-min to->A)
            logger.info(format(" Current iteration (coords: %3d, lattice: %3d) has exceeded maximum allowable iterations (%3d).", coordIters, latticeIters, minIterations));
            break;
          }
        }
        // Minimization has cycled between lattice and coords. Therefore, increase the number of cycles and check if done.
        if (cycles > 0 && ++numCycles >= cycles) {
          logger.info(format(" Current cycle (%3d) has exceeded maximum allowable cycles (%3d).", numCycles, cycles));
          break;
        }
      }
    }
    updateTitle(energy);
  }

  /**
   * Record the outcome of a coordinate minimization (the optional cycling mode).
   *
   * @param minimize The coordinate minimizer that just ran.
   */
  private void recordCoordinateResult(Minimize minimize) {
    resultEnergy = minimize.getEnergy();
    resultStatus = minimize.getStatus();
    resultIterations += minimize.getIterations();
  }

  /**
   * Record the outcome of a lattice (and coordinate) minimization.
   *
   * @param minimize The crystal minimizer that just ran.
   */
  private void recordLatticeResult(CrystalMinimize minimize) {
    resultEnergy = minimize.getEnergy();
    resultRMSGradient = minimize.getRMSGradient();
    resultStatus = minimize.getStatus();
    resultIterations += minimize.getIterations();
  }

  /**
   * The results of the last run, for collection by commands such as ForEachFile.
   * <ul>
   *   <li>{@code "Energy (kcal/mol)"}: the final energy, the same name {@code Energy} and {@code Minimize} use.</li>
   *   <li>{@code "RMS Gradient (scaled)"}: the RMS gradient of the last crystal minimization over the scaled
   *       coordinate and lattice variables that the convergence criterion applies to.</li>
   *   <li>{@code "Iterations"}: iterations over all coordinate and lattice minimizations of the last
   *       structure, and {@code "Converged"}: whether the last minimization reached the convergence
   *       criterion rather than the iteration limit.</li>
   *   <li>{@code "Molecules"}: the number of molecules in the system (the asymmetric unit, or the whole
   *       cell for P1).</li>
   *   <li>The final unit cell: {@code "a (A)"}, {@code "b (A)"}, {@code "c (A)"}, {@code "alpha (deg)"},
   *       {@code "beta (deg)"}, {@code "gamma (deg)"} and {@code "Volume (A^3)"}.</li>
   *   <li>{@code "Volume Change (%)"} relative to the input unit cell, {@code "Volume/Molecule (A^3)"}
   *       and {@code "Density (g/cm^3)"}, which compare structures with different Z or space groups.</li>
   * </ul>
   * For multi-snapshot input these are for the last snapshot minimized.
   *
   * @return The results, or an empty map if minimization was not run.
   */
  @Override
  public Map<String, Object> getResults() {
    if (crystalMinimize == null || activeAssembly == null) {
      return Collections.emptyMap();
    }
    Crystal unitCell = activeAssembly.getCrystal().getUnitCell();
    int molecules = activeAssembly.getNumberOfMolecules();
    Map<String, Object> results = new LinkedHashMap<>();
    results.put("Energy (kcal/mol)", resultEnergy);
    results.put("RMS Gradient (scaled)", resultRMSGradient);
    results.put("Iterations", resultIterations);
    results.put("Converged", resultStatus == 0);
    results.put("Molecules", molecules);
    results.put("a (A)", unitCell.a);
    results.put("b (A)", unitCell.b);
    results.put("c (A)", unitCell.c);
    results.put("alpha (deg)", unitCell.alpha);
    results.put("beta (deg)", unitCell.beta);
    results.put("gamma (deg)", unitCell.gamma);
    results.put("Volume (A^3)", unitCell.volume);
    results.put("Volume Change (%)", 100.0 * (unitCell.volume - initialVolume) / initialVolume);
    if (molecules > 0) {
      results.put("Volume/Molecule (A^3)", unitCell.volume / (molecules * unitCell.getNumSymOps()));
    }
    results.put("Density (g/cm^3)", unitCell.getDensity(activeAssembly.getMass()));
    return results;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public List<Potential> getPotentials() {
    List<Potential> potentials;
    if (xtalEnergy == null) {
      potentials = Collections.emptyList();
    } else {
      potentials = Collections.singletonList((Potential) xtalEnergy);
    }
    return potentials;
  }

}

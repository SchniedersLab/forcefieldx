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
import ffx.crystal.Crystal;
import ffx.numerics.Potential;
import ffx.numerics.math.RunningStatistics;
import ffx.potential.MolecularAssembly;
import ffx.potential.bonded.Atom;
import ffx.potential.bonded.Bond;
import ffx.potential.parameters.AtomType;
import ffx.potential.parsers.SystemFilter;
import ffx.potential.utils.MappingCellPreparation;
import ffx.potential.utils.ProgressiveAlignmentOfCrystals;
import ffx.utilities.FFXBinding;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.logging.Level;

import static ffx.utilities.StringUtils.parseAtomRanges;
import static ffx.utilities.StringUtils.writeAtomRanges;
import static java.lang.String.format;
import static org.apache.commons.io.FilenameUtils.concat;
import static org.apache.commons.io.FilenameUtils.getBaseName;
import static org.apache.commons.io.FilenameUtils.getFullPath;

@Command(description = " Determine the RMSD for crystal polymorphs using the Progressive Alignment of Crystals (PAC) algorithm.",
    name = "SuperposeCrystals")
public class SuperposeCrystals extends AlgorithmsCommand {

  @Option(names = {"--ac", "--alchemicalAtoms"}, paramLabel = "", defaultValue = "",
      description = "Atom indices to be excluded from both crystals (e.g. 1-24,32-65). Use if molecular identity and atom ordering are the same for both crystals (otherwise use \"--ac1\" and \"--ac2\".")
  private String excludeAtoms = "";

  @Option(names = {"--ac1", "--alchemicalAtoms1"}, paramLabel = "", defaultValue = "",
      description = "Atom indices to be excluded in the first crystal (e.g. 1-24,32-65).")
  private String excludeAtomsA = "";

  @Option(names = {"--ac2", "--alchemicalAtoms2"}, paramLabel = "", defaultValue = "",
      description = "Atom indices to be excluded in the second crystal (e.g. 1-24,32-65).")
  private String excludeAtomsB = "";

  @Option(names = {"--ca", "--carbonAlphas"}, paramLabel = "false", defaultValue = "false",
      description = "Consider only alpha carbons for proteins.")
  private static boolean alphaCarbons;

  @Option(names = {"--cd", "--createDirectories"}, paramLabel = "false", defaultValue = "false",
      description = "Create subdirectories for free energy simulations.")
  private static boolean createFE;

  @Option(names = {"--as", "--autoSymmetry"}, paramLabel = "false", defaultValue = "false",
      description = "Automatically generate symmetry operators.")
  private static boolean autoSym;

  @Option(names = {"--st", "--symTolerance"}, paramLabel = "0.5", defaultValue = "0.5",
      description = "Add atoms to torsion based symmetries that are beneath this cutoff.")
  private static double symTolerance;

  @Option(names = {"--ws", "--writeSym"}, paramLabel = "false", defaultValue = "false",
      description = "Write the created symmetry operators in the corresponding Properties/Key file.")
  private static boolean writeSym;

  @Option(names = {"--em", "--expandMapping"}, paramLabel = "false", defaultValue = "false",
      description = "Emit symmetry mappings for all corresponding mates; automatically balance "
          + "omitted replicate vectors.")
  private boolean expandMapping;

  @Option(names = {"--emw"}, description = "Prepare mapping cells and write simulation XYZ/properties pairs.")
  private boolean writeMappingCells;

  @Option(names = {"--ema"}, paramLabel = "distance",
      description = "Suggest alchemical atoms above this distance cutoff (active only with --em or --emw); use --ih to include hydrogens.")
  private Double alchemicalDistanceCutoff;

  @Option(names = {"--em1", "--expandMappingReplicates1"}, paramLabel = "l,m,n",
      split = ",",
      description = "Unit-cell mapping replicates for the first input polymorph.")
  private int[] mappingReplicates1;

  @Option(names = {"--em2", "--expandMappingReplicates2"}, paramLabel = "l,m,n",
      split = ",",
      description = "Unit-cell mapping replicates for the second input polymorph.")
  private int[] mappingReplicates2;

  private final List<ProgressiveAlignmentOfCrystals.MappingRecord> mappingsA = new ArrayList<>();
  private final List<ProgressiveAlignmentOfCrystals.MappingRecord> mappingsB = new ArrayList<>();
  private final List<ProgressiveAlignmentOfCrystals.MappedAtomPair> atomPairDistances =
      new ArrayList<>();
  private String alchemicalSelectionFirst;
  private String alchemicalSelectionSecond;

  /** Return mappings in input order; A maps input two onto input one. */
  public ProgressiveAlignmentOfCrystals.MappingResult getMappingResult() {
    return new ProgressiveAlignmentOfCrystals.MappingResult(mappingsA, mappingsB,
        atomPairDistances);
  }

  /**
   * Return the generated alchemical selection for the first input, or null if --ema was inactive.
   *
   * @return First input selection in the format expected by an alchemical-atoms property.
   */
  public String getAlchemicalSelectionFirst() {
    return alchemicalSelectionFirst;
  }

  /**
   * Return the generated alchemical selection for the second input, or null if --ema was inactive.
   *
   * @return Second input selection in the format expected by an alchemical-atoms property.
   */
  public String getAlchemicalSelectionSecond() {
    return alchemicalSelectionSecond;
  }

  @Option(names = {"--gc", "--gyrationComponents"}, paramLabel = "false", defaultValue = "false",
      description = "Display components for radius of gyration for final clusters.")
  private static boolean gyrationComponents;

  @Option(names = {"--ht", "--hitTolerance"}, paramLabel = "-1.0", defaultValue = "-1.0",
      description = "Sum comparisons that attain a value lower than this tolerance.")
  private double hitTol;

  @Option(names = {"--if", "--inflationFactor"}, paramLabel = "5.0", defaultValue = "5.0",
      description = "Inflation factor used to determine replicates expansion (IF * nAU in replicates).")
  private double inflationFactor;

  @Option(names = {"--ih", "--includeHydrogen"}, paramLabel = "false", defaultValue = "false",
      description = "Include hydrogen atoms.")
  private boolean includeHydrogen;

  @Option(names = {"--in", "--inertia"}, paramLabel = "false", defaultValue = "false",
      description = "Display moments of inertia for final clusters.")
  private static boolean inertia;

  @Option(names = {"-l", "--linkage"}, paramLabel = "1", defaultValue = "1",
      description = "Single (0), Average (1), or Complete (2) coordinate linkage for molecule prioritization.")
  private int linkage;

  @Option(names = {"--lm", "--lowMemory"}, paramLabel = "false", defaultValue = "false",
      description = "Reduce memory usage at the cost of efficiency.")
  private static boolean lowMemory;

  @Option(names = {"--mt", "--moleculeTolerance"}, paramLabel = "0.0015", defaultValue = "0.0015",
      description = "Tolerance to determine if two AUs are different.")
  private double matchTol;

  @Option(names = {"--mw", "--massWeighted"}, paramLabel = "false", defaultValue = "false",
      description = "Use mass-weighted atomic coordinates for alignment.")
  private static boolean massWeighted;

  @Option(names = {"--na", "--numAU"}, paramLabel = "20", defaultValue = "20",
      description = "Number of asymmetric units included to calculate the RMSD.")
  private int numAU;

  @Option(names = {"--pc", "--prioritizeCrystals"}, paramLabel = "0", defaultValue = "0",
      description = "Prioritize crystals based on high density (0), low density (1), or file order (2).")
  private int crystalPriority;

  @Option(names = {"--ps", "--printSymOp"}, paramLabel = "-1.0", defaultValue = "-1.0",
      description = "Print optimal SymOp to align input crystals (print out atom deviations above value).")
  private static double printSym;

  @Option(names = {"-r", "--restart"}, paramLabel = "false", defaultValue = "false",
      description = "Restart from a previously written RMSD matrix (if one exists).")
  private static boolean restart;

  @Option(names = {"-s", "--save"}, paramLabel = "-1.0", defaultValue = "-1.0",
      description = "Save structures less than or equal to this cutoff.")
  private static double save;

  @Option(names = {"--sc", "--saveClusters"}, paramLabel = "0", defaultValue = "0",
      description = "Save files for the superposed crystal clusters (1=PDB, 2=XYZ).")
  private static int saveClusters;

  @Option(names = {"--sm", "--saveMachineLearning"}, paramLabel = "false", defaultValue = "false",
      description = "Final structures for each comparison will be written out with RMSD in a CSV.")
  private static boolean machineLearning;

  @Option(names = {"--th", "--thorough"}, paramLabel = "false", defaultValue = "false",
      description = "More intensive, less efficient version of PAC.")
  private static boolean thorough;

  @Option(names = {"-w", "--write"}, paramLabel = "false", defaultValue = "false",
      description = "Write out the PAC RMSD matrix.")
  private static boolean write;

  @Option(names = {"--zp", "--zPrime"}, paramLabel = "-1", defaultValue = "-1",
      description = "Z'' for both crystals (assumes same value).")
  private int zPrime;

  @Option(names = {"--zp1", "--zPrime1"}, paramLabel = "-1", defaultValue = "-1",
      description = "Z'' for crystal 1 (default will try to autodetect).")
  private int zPrime1;

  @Option(names = {"--zp2", "--zPrime2"}, paramLabel = "-1", defaultValue = "-1",
      description = "Z'' for crystal 2 (default will try to autodetect).")
  private int zPrime2;

  @Parameters(arity = "1..2", paramLabel = "files",
      description = "Atomic coordinate file(s) to compare in XYZ format.")
  List<String> filenames = null;

  private final List<Atom> previouslyIncludedBase = new ArrayList<>();
  private final List<Integer> queueIndices = new ArrayList<>();
  public RunningStatistics runningStatistics;
  public final StringBuilder symOpsA = new StringBuilder();
  public final StringBuilder symOpsB = new StringBuilder();

  public SuperposeCrystals() {
    super();
  }

  public SuperposeCrystals(FFXBinding binding) {
    super(binding);
  }

  public SuperposeCrystals(String[] args) {
    super(args);
  }

  @Override
  public SuperposeCrystals run() {
    System.setProperty("vdwterm", "false");
    mappingsA.clear();
    mappingsB.clear();
    atomPairDistances.clear();
    alchemicalSelectionFirst = null;
    alchemicalSelectionSecond = null;

    if (!init()) {
      return this;
    }

    if (mappingReplicates1 != null) {
      validateMappingReplicates(mappingReplicates1, "first");
    }
    if (mappingReplicates2 != null) {
      validateMappingReplicates(mappingReplicates2, "second");
    }

    if (filenames == null) {
      logger.info(helpString());
      return this;
    }

    expandMapping |= writeMappingCells;
    Double effectiveAlchemicalCutoff = resolveAlchemicalCutoff(alchemicalDistanceCutoff,
        printSym, printSymOptionSpecified(), expandMapping);
    if (effectiveAlchemicalCutoff != null) {
      printSym = effectiveAlchemicalCutoff;
    }

    algorithmFunctions.openAll(filenames.get(0));
    SystemFilter baseFilter = algorithmFunctions.getFilter();
    SystemFilter targetFilter;

    boolean isSymmetric = false;
    int numFiles = filenames.size();
    if (numFiles == 1) {
      logger.info(
          "\n PAC will be applied between all pairs of conformations within the supplied file.\n");
      isSymmetric = true;
      algorithmFunctions.openAll(filenames.get(0));
      targetFilter = algorithmFunctions.getFilter();
    } else {
      logger.info(
          "\n PAC will compare all conformations in the first file to all those in the second file.\n");
      algorithmFunctions.openAll(filenames.get(1));
      targetFilter = algorithmFunctions.getFilter();
      String filenameA = getBaseName(filenames.get(0));
      String filenameB = getBaseName(filenames.get(1));
      symOpsA.append(format("\n Add the following symop to properties/key file of %s (Apply on %s to generate %s):\nsymop", filenameA, filenameB, filenameA));
      symOpsB.append(format("\n\n Add the following symop to properties/key file of %s (Apply on %s to generate %s):\nsymop", filenameB, filenameA, filenameB));
    }

    String filename = filenames.get(0);
    String pacFilename = concat(getFullPath(filename), getBaseName(filename) + ".dst");

    if (zPrime > 0 && zPrime % 1 == 0) {
      zPrime1 = zPrime;
      zPrime2 = zPrime;
    }

    if (expandMapping) {
      prepareMappingReplicates(baseFilter, targetFilter, numFiles, isSymmetric);
    }
    if (mappingReplicates1 == null) {
      mappingReplicates1 = new int[]{1, 1, 1};
    }
    if (mappingReplicates2 == null) {
      mappingReplicates2 = new int[]{1, 1, 1};
    }

    if ((printSym < 0 && writeSym || autoSym) && effectiveAlchemicalCutoff == null) {
      logger.info("\n Printing distance for atoms greater than large distance of 10.0 Å");
      printSym = 10.0;
    }

    if (createFE) {
      lowMemory = true;
    }

    if (autoSym) {
      boolean loggerLevelChanged = false;
      if (logger.isLoggable(Level.INFO) && !logger.isLoggable(Level.FINE)) {
        loggerLevelChanged = true;
        logger.setLevel(Level.WARNING);
      }

      final Atom[] atomsBase = baseFilter.getActiveMolecularSystem().getAtomArray();
      final Atom[] atomsTarget = targetFilter.getActiveMolecularSystem().getAtomArray();
      final int nAtomsBase = atomsBase.length;
      final int nAtomsTarget = atomsTarget.length;

      List<List<Atom>> smallAtomGroups = new ArrayList<>();
      List<Double> smallGroupsRMSD = new ArrayList<>();

      List<Atom> mapBaseAtoms = new ArrayList<>();
      List<Integer> mapBaseIndices = new ArrayList<>();
      List<Atom> mapTargetAtoms = new ArrayList<>();
      List<Integer> mapTargetIndices = new ArrayList<>();

      if (!excludeAtoms.isEmpty()) {
        List<Integer> alchAtoms = parseAtomRanges("AutoSym", excludeAtoms, nAtomsBase);
        for (int i = 0; i < nAtomsBase; i++) {
          if (!alchAtoms.contains(i + 1)) {
            logger.warning(format(" Include Atoms for both:\n %s\n %s.", atomsBase[i].toString(), atomsTarget[i].toString()));
            mapBaseIndices.add(i + 1);
            mapBaseAtoms.add(atomsBase[i]);
            mapTargetIndices.add(i + 1);
            mapTargetAtoms.add(atomsTarget[i]);
          } else {
            previouslyIncludedBase.add(atomsBase[i]);
          }
        }
      } else if (!excludeAtomsA.isEmpty() || !excludeAtomsB.isEmpty()) {
        logger.warning(format(" Independent alchemical atoms has not been implemented."));
      }

      assert (mapBaseIndices.size() == mapBaseAtoms.size());
      assert (mapTargetIndices.size() == mapTargetAtoms.size());
      if (mapBaseAtoms.size() != mapTargetAtoms.size()) {
        logger.warning(format(" Error in atom selection. Base size of %3d does not match Target size of %3d.", mapBaseAtoms.size(), mapTargetAtoms.size()));
        if (logger.isLoggable(Level.FINE)) {
          StringBuilder sb = new StringBuilder();
          for (Integer ind : mapBaseIndices) {
            sb.append(ind).append(",");
          }
          sb.append("\n");
          logger.fine(" Base indices:" + sb.toString());
          sb.setLength(0);
          for (Integer ind : mapTargetIndices) {
            sb.append(ind).append(",");
          }
          sb.append("\n");
          logger.fine(" Target indices:" + sb.toString());
        }
        return this;
      }

      // Automatic symmetry uses base atom indices to select target atoms. It assumes the
      // structures have matching atom order; it does not currently enforce order invariance
      // or perform graph-isomorphic atom mapping. CDK mapping may be practical for small
      // molecules, but is a more significant challenge for proteins.
      List<Atom> eligibleAtoms = new ArrayList<>();
      for (Atom atom : atomsBase) {
        if (!previouslyIncludedBase.contains(atom)) {
          eligibleAtoms.add(atom);
        }
      }

      for (Atom a : eligibleAtoms) {
        if (previouslyIncludedBase.contains(a)) {
          continue;
        }
        queueIndices.clear();
        addAtomIndex(a);

        ArrayList<Atom> queueAtoms = new ArrayList<>();
        for (Integer index : queueIndices) {
          queueAtoms.add(atomsBase[index - 1]);
        }
        if (!queueAtoms.isEmpty()) {
          smallAtomGroups.add(queueAtoms);
        }
      }

      validateAtomGroupCoverage(eligibleAtoms, smallAtomGroups, "Discovered");

      boolean mergedUndersizedGroup;
      do {
        IdentityHashMap<Atom, List<Atom>> groupForAtom = new IdentityHashMap<>();
        for (List<Atom> group : smallAtomGroups) {
          for (Atom atom : group) {
            groupForAtom.put(atom, group);
          }
        }

        mergedUndersizedGroup = false;
        for (int i = 0; i < smallAtomGroups.size(); i++) {
          List<Atom> undersizedGroup = smallAtomGroups.get(i);
          if (undersizedGroup.size() >= 3) {
            continue;
          }

          List<Atom> neighboringGroup = null;
          for (Atom atom : undersizedGroup) {
            for (Bond bond : atom.getBonds()) {
              List<Atom> bondedGroup = groupForAtom.get(bond.get1_2(atom));
              if (bondedGroup != null && bondedGroup != undersizedGroup) {
                neighboringGroup = bondedGroup;
                break;
              }
            }
            if (neighboringGroup != null) {
              break;
            }
          }

          if (neighboringGroup != null) {
            neighboringGroup.addAll(undersizedGroup);
            smallAtomGroups.remove(i);
            mergedUndersizedGroup = true;
            break;
          }
        }
      } while (mergedUndersizedGroup);

      validateAtomGroupCoverage(eligibleAtoms, smallAtomGroups, "Consolidated");

      StringBuilder sb = new StringBuilder(" Small Groups:\n");
      for (List<Atom> group : smallAtomGroups) {
        ArrayList<Integer> includeIndices = new ArrayList<>();
        sb.append(" New Group: ");
        for (Atom atom : group) {
          sb.append(atom.getIndex() + ", ");
          includeIndices.add(atom.getIndex());
        }
        sb.append("\n");

        excludeAtoms = "";

        for (int i = 0; i < nAtomsBase; i++) {
          int ind = i + 1;
          if (!includeIndices.contains(ind) && excludeAtoms.length() == 0) {
            excludeAtoms = String.valueOf(ind);
          } else if (!includeIndices.contains(ind)) {
            excludeAtoms += "," + ind;
          }
        }

        if (excludeAtoms == null || excludeAtoms.isEmpty()) {
          smallGroupsRMSD.add(0.0);
          continue;
        } else {
          excludeAtomsA = excludeAtoms;
          excludeAtomsB = excludeAtoms;
        }
        if (logger.isLoggable(Level.FINE)) {
          logger.fine("A: " + excludeAtomsA);
          logger.fine("B: " + excludeAtomsB);
        }

        ProgressiveAlignmentOfCrystals pac = new ProgressiveAlignmentOfCrystals(baseFilter, targetFilter,
            isSymmetric);
        pac.setExpandMateMapping(expandMapping);
        pac.setMappingReplicates(mappingReplicates1, mappingReplicates2);
        pac.setCollectMappedAtomDistances(effectiveAlchemicalCutoff != null);
        runningStatistics =
            pac.comparisons(numAU, inflationFactor, matchTol, hitTol, zPrime1, zPrime2, excludeAtomsA, excludeAtomsB,
                alphaCarbons, includeHydrogen, massWeighted, crystalPriority, thorough, saveClusters, save,
                restart, write, machineLearning, inertia, gyrationComponents, linkage, printSym,
                lowMemory, createFE, false, pacFilename, new StringBuilder(""), new StringBuilder(""));
        double min = runningStatistics.getMin();
        smallGroupsRMSD.add(min);
      }

      logger.info(sb.toString());
      int numGroups = smallAtomGroups.size();
      if (logger.isLoggable(Level.FINE)) {
        logger.fine(format(" Number of minimal groups: %3d", numGroups));
      }

      int[][] smallIndexGroups = new int[numGroups][];
      for (int i = 0; i < numGroups; i++) {
        List<Atom> currentAtoms = smallAtomGroups.get(i);
        int currentSize = currentAtoms.size();
        smallIndexGroups[i] = new int[currentSize];
        for (int j = 0; j < currentSize; j++) {
          smallIndexGroups[i][j] = currentAtoms.get(j).getIndex();
        }
      }

      ArrayList<ArrayList<Integer>> finalGroups = new ArrayList<>();
      ArrayList<Integer> acceptedAtoms = new ArrayList<>();
      ArrayList<Integer> queuedIndices = new ArrayList<>();
      ArrayList<Integer> usedGroups = new ArrayList<>();

      for (int i = 0; i < numGroups; i++) {
        List<Atom> currentAtomGroup = smallAtomGroups.get(i);
        int[] currentIndexGroup = smallIndexGroups[i];
        int numAtomsInGroup = currentAtomGroup.size();
        acceptedAtoms.clear();
        queuedIndices.clear();
        if (logger.isLoggable(Level.FINE)) {
          logger.fine(format(" Group %3d with %3d atoms", i, numAtomsInGroup));
          logger.fine(format(" Minimal group number: %3d Size: %3d RMSD: %9.3f", i, numAtomsInGroup, smallGroupsRMSD.get(i)));
        }
        if (!usedGroups.contains(i)) {
          for (int index : currentIndexGroup) {
            acceptedAtoms.add(index);
          }
          usedGroups.add(i);

          if (smallGroupsRMSD.get(i) > symTolerance) {
            if (logger.isLoggable(Level.FINE)) {
              logger.fine(format(" Run (group) %3d added outright to final.", i));
            }
          } else {
            for (int j = 0; j < acceptedAtoms.size(); j++) {
              Atom a1 = atomsBase[acceptedAtoms.get(j) - 1];
              if (logger.isLoggable(Level.FINE)) {
                logger.fine(format(" Current group: %3d Atom in Group: %3d of %3d (was %3d==%3d) Atom Index: %3d", i, j, acceptedAtoms.size(), numAtomsInGroup, currentIndexGroup.length, a1.getIndex()));
              }
              Bond[] b1 = a1.getBonds().toArray(new Bond[0]);
              for (Bond b : b1) {
                Atom a2 = b.get1_2(a1);
                int a2Index = a2.getIndex();
                boolean currentIndexGroupContains = false;
                for (int idx : currentIndexGroup) {
                  if (idx == a2Index) {
                    currentIndexGroupContains = true;
                    break;
                  }
                }
                if (!currentIndexGroupContains) {
                  for (int k = 0; k < numGroups; k++) {
                    int[] currentIndexGroup2 = smallIndexGroups[k];
                    boolean currentIndexGroup2Contains = false;
                    for (int idx : currentIndexGroup2) {
                      if (idx == a2Index) {
                        currentIndexGroup2Contains = true;
                        break;
                      }
                    }
                    if (!usedGroups.contains(k) && smallGroupsRMSD.get(k) < symTolerance && currentIndexGroup2Contains) {
                      for (int ind : currentIndexGroup2) {
                        queuedIndices.add(ind);
                      }

                      excludeAtoms = "";
                      for (int l = 0; l < nAtomsBase; l++) {
                        int ind = l + 1;
                        boolean exclude = !acceptedAtoms.contains(ind) && !queuedIndices.contains(ind);
                        if (exclude) {
                          if (excludeAtoms.length() == 0) {
                            excludeAtoms = String.valueOf(ind);
                          } else {
                            excludeAtoms += "," + ind;
                          }
                        }
                      }

                      excludeAtomsA = excludeAtoms;
                      excludeAtomsB = excludeAtoms;

                      if (logger.isLoggable(Level.FINE)) {
                        logger.fine(" Excluded atoms A: " + excludeAtomsA);
                        logger.fine(" Excluded atoms B: " + excludeAtomsB);
                      }

                      ProgressiveAlignmentOfCrystals pac = new ProgressiveAlignmentOfCrystals(baseFilter, targetFilter,
                          isSymmetric);
                      pac.setExpandMateMapping(expandMapping);
                      pac.setMappingReplicates(mappingReplicates1, mappingReplicates2);
                      runningStatistics =
                          pac.comparisons(numAU, inflationFactor, matchTol, hitTol, zPrime1, zPrime2, excludeAtomsA, excludeAtomsB,
                              alphaCarbons, includeHydrogen, massWeighted, crystalPriority, thorough, saveClusters, save,
                              restart, write, machineLearning, inertia, gyrationComponents, linkage, printSym,
                              lowMemory, createFE, false, pacFilename, new StringBuilder(""), new StringBuilder(""));
                      double min = runningStatistics.getMin();
                      if (min > symTolerance) {
                        if (logger.isLoggable(Level.FINE)) {
                          logger.fine(format(" Run %3d Group %3d failed with RMSD %9.3f > tolerance (%9.3f).", i, k, min, symTolerance));
                        }
                        queuedIndices.clear();
                      } else {
                        for (Integer value : queuedIndices) {
                          if (!acceptedAtoms.contains(value)) {
                            acceptedAtoms.add(value);
                          }
                        }
                        if (logger.isLoggable(Level.FINE)) {
                          logger.fine(format(" Run %3d Group %3d added to accepted with RMSD: %9.3f.", i, k, min));
                        }
                        usedGroups.add(k);
                      }
                    }
                  }
                }
              }
            }
          }
          ArrayList<Integer> clone = new ArrayList<>(acceptedAtoms.size());
          clone.addAll(acceptedAtoms);
          finalGroups.add(clone);
          if (logger.isLoggable(Level.FINE)) {
            logger.fine(format(" Run %3d accepted atoms (size: %3d) added to finalGroups (size: %3d)", i, acceptedAtoms.size(), finalGroups.size()));
          }
        }
      }

      validateAtomIndexGroupCoverage(eligibleAtoms, finalGroups, "Final");

      if (logger.isLoggable(Level.FINE)) {
        logger.fine(format(" Final Num Groups: %3d", finalGroups.size()));
      }

      if (loggerLevelChanged) {
        logger.setLevel(Level.INFO);
      }

      for (ArrayList<Integer> group : finalGroups) {
        int groupSize = group.size();
        if (logger.isLoggable(Level.FINE)) {
          logger.fine(format(" Final Size: %3d", groupSize));
        }
        if (groupSize <= 0) {
          logger.warning(" Final group of size zero was encountered. Check selection logic.");
          continue;
        }
        queuedIndices.clear();
        for (Integer ind : group) {
          queuedIndices.add(ind);
        }
        excludeAtoms = "";
        for (int l = 0; l < nAtomsBase; l++) {
          int ind = l + 1;
          if (!queuedIndices.contains(ind) && excludeAtoms.length() == 0) {
            excludeAtoms = String.valueOf(ind);
          } else if (!queuedIndices.contains(ind)) {
            excludeAtoms += "," + ind;
          }
        }
        excludeAtomsA = excludeAtoms;
        excludeAtomsB = excludeAtoms;
        if (logger.isLoggable(Level.FINE)) {
          logger.fine("A: " + excludeAtomsA);
          logger.fine("B: " + excludeAtomsB);
        }

        ProgressiveAlignmentOfCrystals pac = new ProgressiveAlignmentOfCrystals(baseFilter, targetFilter,
            isSymmetric);
        pac.setExpandMateMapping(expandMapping);
        pac.setMappingReplicates(mappingReplicates1, mappingReplicates2);
        pac.setCollectMappedAtomDistances(effectiveAlchemicalCutoff != null);
        runningStatistics =
            pac.comparisons(numAU, inflationFactor, matchTol, hitTol, zPrime1, zPrime2, excludeAtomsA, excludeAtomsB,
                alphaCarbons, includeHydrogen, massWeighted, crystalPriority, thorough, saveClusters, save,
                restart, write, machineLearning, inertia, gyrationComponents, linkage, printSym,
                lowMemory, createFE, writeSym, pacFilename, symOpsA, symOpsB);
        collectMappingResult(pac);
      }
    } else {
      if (excludeAtoms != null && !excludeAtoms.isEmpty()) {
        excludeAtomsA = excludeAtoms;
        excludeAtomsB = excludeAtoms;
      }
      ProgressiveAlignmentOfCrystals pac = new ProgressiveAlignmentOfCrystals(baseFilter, targetFilter,
          isSymmetric);
      pac.setExpandMateMapping(expandMapping);
      pac.setMappingReplicates(mappingReplicates1, mappingReplicates2);
      pac.setCollectMappedAtomDistances(effectiveAlchemicalCutoff != null);
      runningStatistics =
          pac.comparisons(numAU, inflationFactor, matchTol, hitTol, zPrime1, zPrime2, excludeAtomsA, excludeAtomsB,
              alphaCarbons, includeHydrogen, massWeighted, crystalPriority, thorough, saveClusters, save,
              restart, write, machineLearning, inertia, gyrationComponents, linkage, printSym,
              lowMemory, createFE, writeSym, pacFilename, symOpsA, symOpsB);
      collectMappingResult(pac);
    }

    if (printSym >= 0.0 || expandMapping) {
      int finalCharA = symOpsA.length() - 2;
      if (symOpsA.substring(finalCharA).equals("\\\n")) {
        symOpsA.setLength(finalCharA);
      }
      int finalCharB = symOpsB.length() - 2;
      if (symOpsB.substring(finalCharB).equals("\\\n")) {
        symOpsB.setLength(finalCharB);
      }
      if (symOpsA.indexOf("\\") >= 0 && symOpsB.indexOf("\\") >= 0) {
        logger.info(symOpsA.toString() + symOpsB.toString());
      } else if (logger.isLoggable(Level.FINE)) {
        logger.fine(" Following generated SymOp strings did not contain symmetry operators." + symOpsA.toString() + symOpsB.toString());
      }
    }

    if (effectiveAlchemicalCutoff != null) {
      logAlchemicalSelections(effectiveAlchemicalCutoff);
    }

    if (writeMappingCells) {
      ffx.potential.utils.MappingCellWriter.write(
          baseFilter.getActiveMolecularSystem(), targetFilter.getActiveMolecularSystem(),
          mappingReplicates1, mappingReplicates2, getMappingResult(),
          alchemicalSelectionFirst, alchemicalSelectionSecond);
    }
    baseFilter.closeReader();
    targetFilter.closeReader();
    return this;
  }

  private void addAtomIndex(Atom aAdded) {
    if (!previouslyIncludedBase.contains(aAdded)) {
      queueIndices.add(aAdded.getIndex());
      previouslyIncludedBase.add(aAdded);
      int numBondsAdded = aAdded.getNumBonds();
      int numHAdded = aAdded.getNumberOfBondedHydrogen();
      int nonHbonds = numBondsAdded - numHAdded;

      Bond[] bonds4Added = aAdded.getBonds().toArray(new Bond[0]);
      for (Bond b : bonds4Added) {
        Atom aBound2Added = b.get1_2(aAdded);
        if (nonHbonds == 1) {
          addAtomIndex(aBound2Added);
          for (Bond bAdded : bonds4Added) {
            Atom a3 = bAdded.get1_2(aAdded);
            if (a3.isHydrogen()) {
              addAtomIndex(a3);
            }
          }
        }

        int numBondsB2A = aBound2Added.getNumBonds();
        int numHB2A = aBound2Added.getNumberOfBondedHydrogen();
        int nonHB2A = numBondsB2A - numHB2A;
        Bond[] bondsB2A = aBound2Added.getBonds().toArray(new Bond[0]);
        if (nonHB2A == 1) {
          addAtomIndex(aBound2Added);
          for (Bond b2a : bondsB2A) {
            Atom aBond2B2A = b2a.get1_2(aBound2Added);
            if (aBond2B2A.isHydrogen()) {
              addAtomIndex(aBond2B2A);
            }
          }
        } else if (numBondsAdded == 1 || numBondsB2A == 1) {
          addAtomIndex(aBound2Added);
        } else if (nonHB2A == 2) {
          addAtomIndex(aBound2Added);
          for (Bond b2a : bondsB2A) {
            Atom aBond2B2A = b2a.get1_2(aBound2Added);
            if (aBond2B2A.isHydrogen()) {
              addAtomIndex(aBond2B2A);
            }
          }
        } else {
          for (Bond b2a : bondsB2A) {
            Atom aBond2B2A = b2a.get1_2(aBound2Added);
            if (!aBond2B2A.isHydrogen() && nonHbonds == 1) {
              int numBonds2B2A = aBond2B2A.getNumBonds();
              if ((numBonds2B2A == 1) && (aBond2B2A.isBonded(aBound2Added) || aBond2B2A.isBonded(aAdded))) {
                addAtomIndex(aBond2B2A);
              }
            }
          }
        }
      }
    }
  }

  private void collectMappingResult(ProgressiveAlignmentOfCrystals pac) {
    ProgressiveAlignmentOfCrystals.MappingResult mappingResult = pac.getMappingResult();
    mappingsA.addAll(mappingResult.mappingsA());
    mappingsB.addAll(mappingResult.mappingsB());
    atomPairDistances.addAll(mappingResult.atomPairDistances());
  }

  private void logAlchemicalSelections(double cutoff) {
    long mappedAtomCount = mappingsA.stream()
        .mapToLong(mapping -> mapping.firstSelection().length).sum();
    if (mappedAtomCount != atomPairDistances.size()) {
      throw new IllegalStateException(format(" Expected %d mapped atom-pair distances but found %d.",
          mappedAtomCount, atomPairDistances.size()));
    }
    AlchemicalSelections selections = selectAlchemicalAtoms(atomPairDistances, cutoff);
    alchemicalSelectionFirst = selections.firstSelection();
    alchemicalSelectionSecond = selections.secondSelection();

    StringBuilder separationReport = new StringBuilder(
        format("\n Mapped atom separations above %.6f Å:\n", cutoff));
    if (selections.selectedPairs().isEmpty()) {
      separationReport.append(" No mapped atom pairs exceeded the cutoff.\n");
    } else {
      separationReport.append(" First Second      Distance (A)\n");
      for (ProgressiveAlignmentOfCrystals.MappedAtomPair pair : selections.selectedPairs()) {
        separationReport.append(format(" %5d %6d %16.6f\n", pair.firstAtomIndex() + 1,
            pair.secondAtomIndex() + 1, pair.separation()));
      }
    }
    logger.info(separationReport.toString());
    logger.info(format(" %s:\n alchemical-atoms %s\n %s:\n alchemical-atoms %s",
        getBaseName(filenames.get(0)), alchemicalSelectionFirst,
        getBaseName(filenames.get(1)), alchemicalSelectionSecond));
    if (!includeHydrogen) {
      logger.info(" Hydrogen atoms are excluded from selection; use --ih to include them.");
    }
  }

  static AlchemicalSelections selectAlchemicalAtoms(
      List<ProgressiveAlignmentOfCrystals.MappedAtomPair> atomPairs, double cutoff) {
    if (!Double.isFinite(cutoff) || cutoff < 0.0) {
      throw new IllegalArgumentException(" The alchemical atom selection cutoff must be finite and nonnegative.");
    }
    TreeMap<Long, ProgressiveAlignmentOfCrystals.MappedAtomPair> selectedPairs = new TreeMap<>();
    for (ProgressiveAlignmentOfCrystals.MappedAtomPair pair : atomPairs) {
      if (pair.separation() > cutoff) {
        long key = ((long) pair.firstAtomIndex() << Integer.SIZE)
            | (pair.secondAtomIndex() & 0xFFFF_FFFFL);
        ProgressiveAlignmentOfCrystals.MappedAtomPair previous = selectedPairs.putIfAbsent(key,
            pair);
        if (previous != null && Math.abs(previous.separation() - pair.separation()) > 1.0e-10) {
          throw new IllegalArgumentException(format(
              " Conflicting distances were reported for mapped atom pair %d-%d.",
              pair.firstAtomIndex() + 1, pair.secondAtomIndex() + 1));
        }
      }
    }
    TreeSet<Integer> firstAtoms = new TreeSet<>();
    TreeSet<Integer> secondAtoms = new TreeSet<>();
    for (ProgressiveAlignmentOfCrystals.MappedAtomPair pair : selectedPairs.values()) {
      firstAtoms.add(pair.firstAtomIndex());
      secondAtoms.add(pair.secondAtomIndex());
    }
    return new AlchemicalSelections(atomSelectionString(firstAtoms), atomSelectionString(secondAtoms),
        List.copyOf(selectedPairs.values()));
  }

  private static String atomSelectionString(TreeSet<Integer> atomIndices) {
    if (atomIndices.isEmpty()) {
      return "NONE";
    }
    return writeAtomRanges(atomIndices.stream().mapToInt(Integer::intValue).toArray());
  }

  record AlchemicalSelections(String firstSelection, String secondSelection,
                              List<ProgressiveAlignmentOfCrystals.MappedAtomPair> selectedPairs) {
    AlchemicalSelections {
      selectedPairs = List.copyOf(selectedPairs);
    }
  }

  private void prepareMappingReplicates(SystemFilter baseFilter, SystemFilter targetFilter,
                                        int numFiles, boolean isSymmetric) {
    MolecularAssembly baseAssembly = baseFilter.getActiveMolecularSystem();
    MolecularAssembly targetAssembly = targetFilter.getActiveMolecularSystem();
    algorithmFunctions.energy(baseAssembly);
    algorithmFunctions.energy(targetAssembly);

    Crystal baseCrystal = baseAssembly.getCrystal();
    Crystal targetCrystal = targetAssembly.getCrystal();
    int[] lowerBound1 = MappingCellPreparation.lowerBound(baseCrystal);
    int[] lowerBound2 = MappingCellPreparation.lowerBound(targetCrystal);
    logIfCutoffUndersized(mappingReplicates1, lowerBound1, "first");
    logIfCutoffUndersized(mappingReplicates2, lowerBound2, "second");

    if (numFiles != 2 || isSymmetric) {
      throw new IllegalArgumentException(" Mapping-cell preparation requires two distinct "
          + "polymorph inputs.");
    }
    if (baseFilter.countNumModels() != 1 || targetFilter.countNumModels() != 1) {
      throw new IllegalArgumentException(" Mapping-cell preparation requires single-frame "
          + "polymorph inputs.");
    }

    String excludeFirst = excludeAtomsA;
    String excludeSecond = excludeAtomsB;
    if (excludeAtoms != null && !excludeAtoms.isEmpty()) {
      if (excludeFirst == null || excludeFirst.isEmpty()) {
        excludeFirst = excludeAtoms;
      }
      if (excludeSecond == null || excludeSecond.isEmpty()) {
        excludeSecond = excludeAtoms;
      }
    }
    int zPrimeFirst = ProgressiveAlignmentOfCrystals.determineZPrime(baseAssembly, excludeFirst,
        zPrime1, alphaCarbons, includeHydrogen, true);
    int zPrimeSecond = ProgressiveAlignmentOfCrystals.determineZPrime(targetAssembly, excludeSecond,
        zPrime2, alphaCarbons, includeHydrogen, false);
    if ((zPrimeFirst != 1 && zPrimeFirst != 2)
        || (zPrimeSecond != 1 && zPrimeSecond != 2)) {
      throw new IllegalArgumentException(format(" Mapping-cell preparation currently supports "
          + "Z-prime values of 1 or 2 independently (found %d and %d).", zPrimeFirst,
          zPrimeSecond));
    }
    validateMoleculeCorrespondence(baseAssembly, targetAssembly, zPrimeFirst, zPrimeSecond);
    zPrime1 = zPrimeFirst;
    zPrime2 = zPrimeSecond;
    MappingCellPreparation.Result result = MappingCellPreparation.balance(baseCrystal, lowerBound1,
        mappingReplicates1, zPrimeFirst, targetCrystal, lowerBound2, mappingReplicates2,
        zPrimeSecond);
    mappingReplicates1 = result.replicates1();
    mappingReplicates2 = result.replicates2();
    int[] zPrimes = {zPrimeFirst, zPrimeSecond};
    MolecularAssembly[] assemblies = {baseAssembly, targetAssembly};
    for (int input = 0; input < assemblies.length; input++) {
      long moleculeCopies = result.moleculeCount() / zPrimes[input];
      if (result.moleculeCount() % zPrimes[input] != 0
          || moleculeCopies * assemblies[input].getAtomArray().length > Integer.MAX_VALUE) {
        throw new IllegalArgumentException(" Expanded simulation atom indices exceed the supported range.");
      }
    }
    logger.info(format("\n Final mapping-cell replicates: first %s, second %s; %d molecules each.",
        formatReplicates(mappingReplicates1), formatReplicates(mappingReplicates2),
        result.moleculeCount()));
    normalizeMappingInput(baseAssembly);
    normalizeMappingInput(targetAssembly);
  }

  private static void normalizeMappingInput(MolecularAssembly assembly) {
    Atom[] atoms = assembly.getAtomArray();
    double[][] before = new double[atoms.length][3];
    for (int i = 0; i < atoms.length; i++) {
      atoms[i].getXYZ(before[i]);
    }
    assembly.moveAllIntoUnitCell();
    int[] molecules = assembly.getMoleculeNumbers();
    java.util.Set<Integer> reported = new java.util.HashSet<>();
    for (int i = 0; i < atoms.length; i++) {
      if (!reported.add(molecules[i])) {
        continue;
      }
      double[] shift = {atoms[i].getX() - before[i][0], atoms[i].getY() - before[i][1],
          atoms[i].getZ() - before[i][2]};
      assembly.getCrystal().getUnitCell().toFractionalCoordinates(shift, shift);
      logger.info(format(" Mapping frame %s molecule %d: lattice translation (% .0f,% .0f,% .0f).",
          assembly.getFile().getName(), molecules[i] + 1, shift[0], shift[1], shift[2]));
    }
  }

  private static void logIfCutoffUndersized(int[] replicates, int[] lowerBound,
                                            String polymorph) {
    if (replicates == null) {
      return;
    }
    for (int axis = 0; axis < 3; axis++) {
      if (replicates[axis] < lowerBound[axis]) {
        logger.fine(format(" The explicit %s replicate vector %s is below the cutoff-derived "
            + "minimum %s; keeping the requested cell dimensions.", polymorph,
            formatReplicates(replicates), formatReplicates(lowerBound)));
        return;
      }
    }
  }

  private static String formatReplicates(int[] replicates) {
    return format("(%d,%d,%d)", replicates[0], replicates[1], replicates[2]);
  }

  private static void validateMoleculeCorrespondence(MolecularAssembly first,
      MolecularAssembly second, int zPrimeFirst, int zPrimeSecond) {
    Atom[] atoms1 = first.getAtomArray();
    Atom[] atoms2 = second.getAtomArray();
    List<List<Integer>> molecules1 = indexedMolecules(first, zPrimeFirst, "first");
    List<List<Integer>> molecules2 = indexedMolecules(second, zPrimeSecond, "second");
    int numberOfMolecularFits = Math.max(zPrimeFirst, zPrimeSecond);
    for (int fit = 0; fit < numberOfMolecularFits; fit++) {
      List<Integer> molecule1 = molecules1.get(zPrimeFirst == 1 ? 0 : fit);
      List<Integer> molecule2 = molecules2.get(zPrimeSecond == 1 ? 0 : fit);
      validateMolecularFitCorrespondence(atoms1, molecule1, atoms2, molecule2, fit + 1);
    }
  }

  private static List<List<Integer>> indexedMolecules(MolecularAssembly assembly, int zPrime,
      String polymorph) {
    Atom[] atoms = assembly.getAtomArray();
    int[] moleculeNumbers = assembly.getMoleculeNumbers();
    if (moleculeNumbers == null || moleculeNumbers.length != atoms.length) {
      throw new IllegalArgumentException(format(" Mapping-cell preparation requires molecule "
          + "indices for the %s input.", polymorph));
    }
    Map<Integer, List<Integer>> molecules = new LinkedHashMap<>();
    for (int atom = 0; atom < atoms.length; atom++) {
      molecules.computeIfAbsent(moleculeNumbers[atom], key -> new ArrayList<>()).add(atom);
    }
    if (molecules.size() != zPrime) {
      throw new IllegalArgumentException(format(" Mapping-cell preparation expected %d indexed "
          + "molecules in the %s asymmetric unit, but found %d.", zPrime, polymorph,
          molecules.size()));
    }
    return new ArrayList<>(molecules.values());
  }

  private static void validateMolecularFitCorrespondence(Atom[] atoms1, List<Integer> molecule1,
      Atom[] atoms2, List<Integer> molecule2, int pairNumber) {
    if (molecule1.size() != molecule2.size()) {
      throw new IllegalArgumentException(format(" Mapping-cell preparation requires matching "
          + "atom counts for molecular pair %d (found %d and %d).", pairNumber, molecule1.size(),
          molecule2.size()));
    }
    Map<Integer, Integer> localIndices1 = localAtomIndices(atoms1, molecule1);
    Map<Integer, Integer> localIndices2 = localAtomIndices(atoms2, molecule2);
    for (int localAtom = 0; localAtom < molecule1.size(); localAtom++) {
      Atom atom1 = atoms1[molecule1.get(localAtom)];
      Atom atom2 = atoms2[molecule2.get(localAtom)];
      if (atom1.getAtomicNumber() != atom2.getAtomicNumber()) {
        throw new IllegalArgumentException(format(" Mapping-cell preparation requires matching "
            + "element correspondence at atom %d of molecular pair %d.", localAtom + 1,
            pairNumber));
      }
      AtomType type1 = atom1.getAtomType();
      AtomType type2 = atom2.getAtomType();
      if (type1 == null || type2 == null || type1.type != type2.type
          || type1.atomClass != type2.atomClass) {
        throw new IllegalArgumentException(format(" Mapping-cell preparation requires matching "
            + "force-field atom types at atom %d of molecular pair %d.", localAtom + 1,
            pairNumber));
      }
      if (!Double.isFinite(atom1.getX()) || !Double.isFinite(atom1.getY())
          || !Double.isFinite(atom1.getZ()) || !Double.isFinite(atom2.getX())
          || !Double.isFinite(atom2.getY()) || !Double.isFinite(atom2.getZ())) {
        throw new IllegalArgumentException(" Mapping-cell preparation requires finite coordinates.");
      }
      java.util.Set<Integer> neighbors1 = localNeighborIndices(atom1, localIndices1, pairNumber,
          localAtom + 1, "first");
      java.util.Set<Integer> neighbors2 = localNeighborIndices(atom2, localIndices2, pairNumber,
          localAtom + 1, "second");
      if (!neighbors1.equals(neighbors2)) {
        throw new IllegalArgumentException(format(" Mapping-cell preparation requires matching "
            + "indexed bonds at atom %d of molecular pair %d.", localAtom + 1, pairNumber));
      }
    }
  }

  private static Map<Integer, Integer> localAtomIndices(Atom[] atoms, List<Integer> molecule) {
    Map<Integer, Integer> localIndices = new HashMap<>();
    for (int local = 0; local < molecule.size(); local++) {
      int globalIndex = atoms[molecule.get(local)].getIndex();
      if (localIndices.put(globalIndex, local) != null) {
        throw new IllegalArgumentException(" Mapping-cell preparation found duplicate atom indices.");
      }
    }
    return localIndices;
  }

  private static java.util.Set<Integer> localNeighborIndices(Atom atom,
      Map<Integer, Integer> localIndices, int pairNumber, int localAtom, String polymorph) {
    java.util.Set<Integer> neighbors = new java.util.HashSet<>();
    for (Bond bond : atom.getBonds()) {
      Atom neighbor = bond.get1_2(atom);
      Integer localNeighbor = localIndices.get(neighbor.getIndex());
      if (localNeighbor == null) {
        throw new IllegalArgumentException(format(" Mapping-cell preparation found a bond across "
            + "molecule boundaries at atom %d in molecular pair %d (%s input).", localAtom,
            pairNumber, polymorph));
      }
      neighbors.add(localNeighbor);
    }
    return neighbors;
  }

  private boolean printSymOptionSpecified() {
    return parseResult != null && (parseResult.hasMatchedOption("--ps")
        || parseResult.hasMatchedOption("--printSymOp"));
  }

  static Double resolveAlchemicalCutoff(Double emaCutoff, double psCutoff,
      boolean psExplicitlySupplied, boolean mappingEnabled) {
    if (emaCutoff == null || !mappingEnabled) {
      return null;
    }
    if (!Double.isFinite(emaCutoff) || emaCutoff < 0.0) {
      throw new IllegalArgumentException(" The active --ema cutoff must be finite and nonnegative.");
    }

    double effectiveCutoff = emaCutoff;
    if (psExplicitlySupplied) {
      if (!Double.isFinite(psCutoff) || psCutoff < 0.0) {
        throw new IllegalArgumentException(" The effective --ps/--ema cutoff must be finite and nonnegative.");
      }
      effectiveCutoff = psCutoff;
      if (psCutoff != emaCutoff) {
        logger.info(format(" Explicit --ps cutoff %.6f Å overrides --ema cutoff %.6f Å; "
            + "using %.6f Å for reporting and selection.", psCutoff, emaCutoff, effectiveCutoff));
      }
    }
    return effectiveCutoff;
  }

  private static void validateMappingReplicates(int[] replicates, String polymorph) {
    if (replicates == null || replicates.length != 3) {
      throw new IllegalArgumentException(format(
          " The %s polymorph replicate vector must contain exactly three integers.", polymorph));
    }
    long product = 1L;
    try {
      for (int replicate : replicates) {
        if (replicate < 1) {
          throw new IllegalArgumentException(format(
              " The %s polymorph replicate dimensions must each be at least 1.", polymorph));
        }
        product = Math.multiplyExact(product, (long) replicate);
      }
    } catch (ArithmeticException e) {
      throw new IllegalArgumentException(format(
          " The %s polymorph replicate product exceeds the supported range.", polymorph), e);
    }
    if (product > Integer.MAX_VALUE) {
      throw new IllegalArgumentException(format(
          " The %s polymorph replicate product exceeds the supported range.", polymorph));
    }
  }

  @Override
  public List<Potential> getPotentials() {
    return Collections.emptyList();
  }

  private static void validateAtomGroupCoverage(List<Atom> eligibleAtoms,
      List<List<Atom>> atomGroups, String stage) {
    IdentityHashMap<Atom, Integer> atomCounts = new IdentityHashMap<>();
    for (Atom atom : eligibleAtoms) {
      if (atomCounts.put(atom, 0) != null) {
        throw new IllegalStateException(format(" %s eligibility contains atom %d more than once.",
            stage, atom.getIndex()));
      }
    }
    for (List<Atom> group : atomGroups) {
      for (Atom atom : group) {
        Integer count = atomCounts.get(atom);
        if (count == null) {
          throw new IllegalStateException(format(" %s group contains ineligible atom %d.",
              stage, atom.getIndex()));
        }
        atomCounts.put(atom, count + 1);
      }
    }
    for (Map.Entry<Atom, Integer> entry : atomCounts.entrySet()) {
      if (entry.getValue() != 1) {
        throw new IllegalStateException(format(" %s groups contain atom %d %d times.", stage,
            entry.getKey().getIndex(), entry.getValue()));
      }
    }
  }

  private static void validateAtomIndexGroupCoverage(List<Atom> eligibleAtoms,
      List<? extends List<Integer>> atomIndexGroups, String stage) {
    Map<Integer, Integer> atomCounts = new HashMap<>();
    for (Atom atom : eligibleAtoms) {
      if (atomCounts.put(atom.getIndex(), 0) != null) {
        throw new IllegalStateException(format(" %s eligibility contains atom %d more than once.",
            stage, atom.getIndex()));
      }
    }
    for (List<Integer> group : atomIndexGroups) {
      for (Integer atomIndex : group) {
        Integer count = atomCounts.get(atomIndex);
        if (count == null) {
          throw new IllegalStateException(format(" %s group contains ineligible atom %d.", stage,
              atomIndex));
        }
        atomCounts.put(atomIndex, count + 1);
      }
    }
    for (Map.Entry<Integer, Integer> entry : atomCounts.entrySet()) {
      if (entry.getValue() != 1) {
        throw new IllegalStateException(format(" %s groups contain atom %d %d times.", stage,
            entry.getKey(), entry.getValue()));
      }
    }
  }
}

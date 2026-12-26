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
package ffx.potential;

import ffx.crystal.Crystal;
import ffx.crystal.SpaceGroup;
import ffx.numerics.Potential;
import ffx.potential.MolecularAssembly.FractionalMode;
import ffx.potential.bonded.Atom;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

import static ffx.numerics.math.MatrixMath.vec3Mat3;
import static org.apache.commons.math3.util.FastMath.toDegrees;

/**
 * This class computes the energy and Cartesian coordinate gradient, plus finite difference
 * derivatives of lattice parameters.
 * <p>
 * When atomic coordinates and lattice parameters are optimized together, the atomic variables are
 * Cartesian coordinates for the unit cell that was current when the fractional coordinate mode was
 * set (the reference cell). The mode determines how atoms follow a change in the lattice parameters:
 * <ul>
 *   <li>OFF: atoms keep their Cartesian coordinates.</li>
 *   <li>MOLECULE: the center of mass of each molecule keeps its fractional coordinates, and the
 *   intramolecular geometry is unchanged.</li>
 *   <li>ATOM: every atom keeps its fractional coordinates.</li>
 * </ul>
 * The modes describe the same energy surface in different coordinates, and so they converge to the same minimum,
 * but at different rates because they differ in conditioning. If only lattice parameters are variables
 * (latticeOnly), atoms keep their fractional coordinates for the MOLECULE and ATOM modes.
 *
 * @author Jooyeon Park and Michael J. Schnieders
 * @since 1.0
 */
public class XtalEnergy implements Potential {

  private static final Logger logger = Logger.getLogger(XtalEnergy.class.getName());

  /**
   * MolecularAssembly to compute the crystal energy for.
   */
  private final MolecularAssembly molecularAssembly;
  /**
   * The ForceFieldEnergy to use.
   */
  private final ForceFieldEnergy forceFieldEnergy;
  /**
   * Array of active atoms.
   */
  private final Atom[] activeAtoms;
  /**
   * Number of active atoms.
   */
  private final int nActive;
  /**
   * Atomic coordinates
   */
  private final double[] xyz;
  private final double[] gr;
  private final int nParams;

  private final Crystal crystal;
  private final boolean latticeOnly;
  private final VARIABLE_TYPE[] type;
  private final double[] mass;
  private final Crystal unitCell;
  private double[] scaling;
  private double totalEnergy;
  private FractionalMode fractionalMode = FractionalMode.OFF;
  /**
   * The unit cell at the time the fractional coordinate mode was set. When atomic coordinates and
   * lattice parameters are optimized together in a fractional mode, the atomic variables are the
   * Cartesian coordinates for this reference cell.
   */
  private Crystal referenceCell;
  /**
   * The group (polymer, molecule, water or ion) of each active atom, numbered as in
   * {@link MolecularAssembly#getMoleculeNumbers()} (MOLECULE mode).
   */
  private int[] group;
  /**
   * The mass fraction of each active atom within its group (MOLECULE mode).
   */
  private double[] massFraction;
  /**
   * The number of groups (MOLECULE mode).
   */
  private int nGroups;
  /**
   * The linear map from the reference cell to the current cell (Cartesian to fractional for the
   * reference cell, followed by fractional to Cartesian for the current cell).
   */
  private final double[][] cellMap = new double[3][3];
  /**
   * The transpose of the cell map. MatrixMath.vec3Mat3(v, A) is the product of the transpose of A with v,
   * so S v is vec3Mat3(v, cellMapT) and the transpose of S times v is vec3Mat3(v, cellMap).
   */
  private final double[][] cellMapT = new double[3][3];

  /**
   * Constructor for XtalEnergy.
   *
   * @param forceFieldEnergy  a {@link ffx.potential.ForceFieldEnergy} object.
   * @param molecularAssembly a {@link ffx.potential.MolecularAssembly} object.
   */
  public XtalEnergy(ForceFieldEnergy forceFieldEnergy, MolecularAssembly molecularAssembly) {
    this(forceFieldEnergy, molecularAssembly, false);
  }

  /**
   * Constructor for XtalEnergy.
   *
   * @param forceFieldEnergy  a {@link ffx.potential.ForceFieldEnergy} object.
   * @param molecularAssembly a {@link ffx.potential.MolecularAssembly} object.
   * @param latticeOnly       if true, only lattice parameters are optimized.
   */
  public XtalEnergy(ForceFieldEnergy forceFieldEnergy, MolecularAssembly molecularAssembly, boolean latticeOnly) {
    this.forceFieldEnergy = forceFieldEnergy;
    this.molecularAssembly = molecularAssembly;
    this.latticeOnly = latticeOnly;

    if (!latticeOnly) {
      Atom[] atoms = molecularAssembly.getAtomArray();
      List<Atom> active = new ArrayList<>();
      for (Atom a : atoms) {
        if (a.isActive()) {
          active.add(a);
        }
      }
      nActive = active.size();
      activeAtoms = active.toArray(new Atom[0]);
      xyz = new double[3 * nActive];
      gr = new double[3 * nActive];
    } else {
      nActive = 0;
      activeAtoms = null;
      xyz = null;
      gr = null;
    }

    nParams = 3 * nActive + 6;
    crystal = forceFieldEnergy.getCrystal();

    logger.info(" XtalEnergy Crystal: " + crystal);

    unitCell = crystal.getUnitCell();
    type = new VARIABLE_TYPE[nParams];
    mass = new double[nParams];

    // Load atomic masses and variable types for atomic coordinates.
    int index = 0;
    for (int i = 0; i < nActive; i++) {
      double m = activeAtoms[i].getMass();
      mass[index] = m;
      mass[index + 1] = m;
      mass[index + 2] = m;
      type[index] = VARIABLE_TYPE.X;
      type[index + 1] = VARIABLE_TYPE.Y;
      type[index + 2] = VARIABLE_TYPE.Z;
      index += 3;
    }
    // Load variable types for lattice parameters.
    for (int i = nActive * 3; i < nActive * 3 + 6; i++) {
      mass[i] = 1.0;
      type[i] = VARIABLE_TYPE.OTHER;
    }
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public boolean destroy() {
    return forceFieldEnergy.destroy();
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double energy(double[] x) {

    // Un-scale coordinates if applicable.
    unscaleCoordinates(x);

    // Set atomic coordinates & lattice parameters.
    setCoordinates(x);

    // Compute energy.
    totalEnergy = forceFieldEnergy.energy(false, false);

    // Scale coordinates if applicable.
    scaleCoordinates(x);

    return totalEnergy;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double energyAndGradient(double[] x, double[] g) {
    // Un-scale coordinates if applicable.
    unscaleCoordinates(x);

    // Set atomic coordinates & lattice parameters.
    setCoordinates(x);

    if (latticeOnly) {
      // Only lattice parameters are optimized.
      totalEnergy = forceFieldEnergy.energy(false, false);
    } else {
      // Compute energy and gradient.
      totalEnergy = forceFieldEnergy.energyAndGradient(xyz, gr);
      // Load the Cartesian coordinate gradient into the optimizer's gradient array.
      if (fractionalMode == FractionalMode.OFF) {
        System.arraycopy(gr, 0, g, 0, 3 * nActive);
      } else {
        carryGradient(gr, g);
      }
    }

    // Both coordinates and gradient are scaled if applicable.
    packGradient(x, g);

    // Calculate finite-difference partial derivatives of lattice parameters.
    unitCellParameterDerivatives(x, g);

    return totalEnergy;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double[] getAcceleration(double[] acceleration) {
    throw new UnsupportedOperationException("Not supported yet.");
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double[] getCoordinates(double[] x) {
    int n = getNumberOfVariables();
    if (x == null || x.length < n) {
      x = new double[n];
    }
    int index = 0;
    for (int i = 0; i < nActive; i++) {
      Atom a = activeAtoms[i];
      x[index] = a.getX();
      index++;
      x[index] = a.getY();
      index++;
      x[index] = a.getZ();
      index++;
    }
    x[index] = unitCell.a;
    index++;
    x[index] = unitCell.b;
    index++;
    x[index] = unitCell.c;
    index++;
    x[index] = unitCell.alpha;
    index++;
    x[index] = unitCell.beta;
    index++;
    x[index] = unitCell.gamma;
    return x;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public STATE getEnergyTermState() {
    return forceFieldEnergy.getEnergyTermState();
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public void setEnergyTermState(STATE state) {
    forceFieldEnergy.setEnergyTermState(state);
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double[] getMass() {
    return mass;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public int getNumberOfVariables() {
    return nParams;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double[] getPreviousAcceleration(double[] previousAcceleration) {
    throw new UnsupportedOperationException("Not supported yet.");
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double[] getScaling() {
    return scaling;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public void setScaling(double[] scaling) {
    this.scaling = scaling;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double getTotalEnergy() {
    return totalEnergy;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public VARIABLE_TYPE[] getVariableTypes() {
    return type;
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public double[] getVelocity(double[] velocity) {
    throw new UnsupportedOperationException("Not supported yet.");
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public void setAcceleration(double[] acceleration) {
    throw new UnsupportedOperationException("Not supported yet.");
  }

  /**
   * setFractionalCoordinateMode.
   *
   * @param fractionalMode a {@link ffx.potential.MolecularAssembly.FractionalMode} object.
   */
  public void setFractionalCoordinateMode(FractionalMode fractionalMode) {
    this.fractionalMode = fractionalMode;
    molecularAssembly.setFractionalMode(fractionalMode);
    if (!latticeOnly && fractionalMode != FractionalMode.OFF) {
      // The atomic variables are Cartesian coordinates for the current (reference) cell.
      referenceCell = new Crystal(unitCell.a, unitCell.b, unitCell.c,
          unitCell.alpha, unitCell.beta, unitCell.gamma, unitCell.spaceGroup.shortName);
      defineGroups();
    }
  }

  /**
   * Assign each active atom to a group (polymer, molecule, water or ion) using the molecule numbers
   * of the assembly, and compute its mass fraction within the group.
   */
  private void defineGroups() {
    int[] molecule = molecularAssembly.getMoleculeNumbers();
    nGroups = molecularAssembly.getNumberOfMolecules();
    group = new int[nActive];
    massFraction = new double[nActive];
    // The center of mass of a group is defined by its active atoms.
    double[] groupMass = new double[nGroups];
    for (int i = 0; i < nActive; i++) {
      Atom atom = activeAtoms[i];
      group[i] = molecule[atom.getXyzIndex() - 1];
      groupMass[group[i]] += atom.getMass();
    }
    for (int i = 0; i < nActive; i++) {
      massFraction[i] = activeAtoms[i].getMass() / groupMass[group[i]];
    }
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public void setPreviousAcceleration(double[] previousAcceleration) {
    throw new UnsupportedOperationException("Not supported yet.");
  }

  /**
   * {@inheritDoc}
   */
  @Override
  public void setVelocity(double[] velocity) {
    throw new UnsupportedOperationException("Not supported yet.");
  }

  /**
   * Use finite-differences to compute unit cell derivatives.
   *
   * @param x Coordinates and unit cell parameters.
   * @param g gradient.
   */
  private void unitCellParameterDerivatives(double[] x, double[] g) {
    int index = 3 * nActive;
    double eps = 1.0e-5;
    double deps = toDegrees(eps);
    SpaceGroup spaceGroup = crystal.spaceGroup;
    switch (spaceGroup.latticeSystem) {
      case TRICLINIC_LATTICE -> {
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, deps);
        index++;
        g[index] = finiteDifference(x, index, deps);
        index++;
        g[index] = finiteDifference(x, index, deps);
      }
      case MONOCLINIC_LATTICE -> {
        // alpha = gamma = 90
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = 0.0;
        index++;
        g[index] = finiteDifference(x, index, deps);
        index++;
        g[index] = 0.0;
      }
      case ORTHORHOMBIC_LATTICE -> {
        // alpha = beta = gamma = 90
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = 0.0;
        index++;
        g[index] = 0.0;
        index++;
        g[index] = 0.0;
      }
      case TETRAGONAL_LATTICE, // a = b, alpha = beta = gamma = 90
           HEXAGONAL_LATTICE // a = b, alpha = beta = 90, gamma = 120
          -> {
        // The finite-difference derivative is with respect to the shared a = b length, which is
        // the sum of the derivatives for the two (identically weighted) variables, so each of
        // the two variables receives half.
        g[index] = 0.5 * finiteDifference2(x, index, index + 1, eps);
        index++;
        g[index] = g[index - 1];
        index++;
        g[index] = finiteDifference(x, index, eps);
        index++;
        g[index] = 0.0;
        index++;
        g[index] = 0.0;
        index++;
        g[index] = 0.0;
      }
      case RHOMBOHEDRAL_LATTICE -> {
        // a = b = c, alpha = beta = gamma
        // Each shared parameter (a = b = c, alpha = beta = gamma) receives one third of the
        // finite-difference derivative with respect to the shared value.
        g[index] = finiteDifference3(x, index, index + 1, index + 2, eps) / 3.0;
        index++;
        g[index] = g[index - 1];
        index++;
        g[index] = g[index - 2];
        index++;
        g[index] = finiteDifference3(x, index, index + 1, index + 2, deps) / 3.0;
        index++;
        g[index] = g[index - 1];
        index++;
        g[index] = g[index - 2];
      }
      // a = b, alpha = beta = 90, gamma = 120
      case CUBIC_LATTICE -> {
        // a = b = c, alpha = beta = gamma = 90
        g[index] = finiteDifference3(x, index, index + 1, index + 2, eps) / 3.0;
        index++;
        g[index] = g[index - 1];
        index++;
        g[index] = g[index - 2];
        index++;
        g[index] = 0.0;
        index++;
        g[index] = 0.0;
        index++;
        g[index] = 0.0;
      }
    }

    // Scale finite-difference partial derivatives of lattice parameters.
    // Coordinate scaling has already been applied.
    if (scaling != null) {
      index = 3 * nActive;
      for (int i = 0; i < 6; i++) {
        g[index] /= scaling[index];
        index++;
      }
    }

    // The finite-difference displacements leave the assembly at the last displaced lattice
    // parameters; restore the coordinates and lattice parameters from the optimizer.
    unscaleCoordinates(x);
    setCoordinates(x);
    scaleCoordinates(x);
  }

  /**
   * Calculate finite-difference derivative for any parameter.
   *
   * @param x     Coordinates and unit cell parameters.
   * @param index Parameter index.
   * @param eps   Step size.
   * @return Finite-difference derivative.
   */
  private double finiteDifference(double[] x, int index, double eps) {
    double scale = 1.0;
    if (scaling != null) {
      scale = scaling[index];
    }
    double x1 = x[index];
    final double param = x1 / scale;

    x[index] = (param + eps / 2.0) * scale;
    double ePlus = energy(x);
    x[index] = (param - eps / 2.0) * scale;
    double eMinus = energy(x);

    x[index] = x1;

    return (ePlus - eMinus) / eps;
  }

  /**
   * @param x      Coordinates and unit cell parameters.
   * @param index1 Parameter index 1.
   * @param index2 Parameter index 2.
   * @param eps    Step size.
   * @return Finite-difference derivative.
   */
  private double finiteDifference2(double[] x, int index1, int index2, double eps) {
    double scale1 = 1.0;
    double scale2 = 1.0;

    if (scaling != null) {
      scale1 = scaling[index1];
      scale2 = scaling[index2];
    }

    final double x1 = x[index1];
    final double x2 = x[index2];
    final double param1 = x1 / scale1;
    final double param2 = x2 / scale2;
    x[index1] = (param1 + eps / 2.0) * scale1;
    x[index2] = (param2 + eps / 2.0) * scale2;
    double ePlus = energy(x);
    x[index1] = (param1 - eps / 2.0) * scale1;
    x[index2] = (param2 - eps / 2.0) * scale2;
    double eMinus = energy(x);

    x[index1] = x1;
    x[index2] = x2;

    return (ePlus - eMinus) / eps;
  }

  /**
   * @param x      Coordinates and unit cell parameters.
   * @param index1 Parameter index 1.
   * @param index2 Parameter index 2.
   * @param index3 Parameter index 3.
   * @param eps    Step size.
   * @return finite-difference derivative.
   */
  private double finiteDifference3(double[] x, int index1, int index2, int index3, double eps) {
    double scale1 = 1.0;
    double scale2 = 1.0;
    double scale3 = 1.0;
    if (scaling != null) {
      scale1 = scaling[index1];
      scale2 = scaling[index2];
      scale3 = scaling[index3];
    }

    final double x1 = x[index1];
    final double x2 = x[index2];
    final double x3 = x[index3];

    final double param1 = x1 / scale1;
    final double param2 = x2 / scale2;
    final double param3 = x3 / scale3;
    x[index1] = (param1 + eps / 2.0) * scale1;
    x[index2] = (param2 + eps / 2.0) * scale2;
    x[index3] = (param3 + eps / 2.0) * scale3;
    final double ePlus = energy(x);
    x[index1] = (param1 - eps / 2.0) * scale1;
    x[index2] = (param2 - eps / 2.0) * scale2;
    x[index3] = (param3 - eps / 2.0) * scale3;
    final double eMinus = energy(x);

    x[index1] = x1;
    x[index2] = x2;
    x[index3] = x3;

    return (ePlus - eMinus) / eps;
  }

  /**
   * Apply scaling for the optimizer if applicable.
   *
   * @param x Coordinates and unit cell parameters.
   * @param g Atomic coordinate gradient.
   */
  private void packGradient(double[] x, double[] g) {
    // Scale fractional coordinates and gradient.
    if (scaling != null) {
      int len = x.length;
      for (int i = 0; i < len; i++) {
        if (latticeOnly && fractionalMode != FractionalMode.OFF) {
          // The atoms maintain their fractional coordinates, so their derivatives are zero.
          g[i] = 0.0;
        } else {
          g[i] /= scaling[i];
        }
        x[i] *= scaling[i];
      }
    }
  }

  /**
   * Position the atoms for the current unit cell. The optimizer's atomic coordinates are Cartesian
   * coordinates for the reference unit cell. In ATOM mode, each atom keeps its fractional
   * coordinates; in MOLECULE mode, the center of mass of each group keeps its fractional
   * coordinates, while the intramolecular geometry is unchanged.
   *
   * @param x The optimizer's coordinates (unscaled).
   */
  private void carryCoordinates(double[] x) {
    updateCellMap();
    double[] v = new double[3];
    double[] t = new double[3];
    double[][] com = null;
    if (fractionalMode == FractionalMode.MOLECULE) {
      com = new double[nGroups][3];
      for (int i = 0; i < nActive; i++) {
        int k = group[i];
        double w = massFraction[i];
        com[k][0] += w * x[3 * i];
        com[k][1] += w * x[3 * i + 1];
        com[k][2] += w * x[3 * i + 2];
      }
    }
    int index = 0;
    for (int i = 0; i < nActive; i++) {
      double xx = x[index];
      double yy = x[index + 1];
      double zz = x[index + 2];
      if (fractionalMode == FractionalMode.ATOM) {
        v[0] = xx;
        v[1] = yy;
        v[2] = zz;
        vec3Mat3(v, cellMapT, t);
        xx = t[0];
        yy = t[1];
        zz = t[2];
      } else {
        // Translate with the center of mass of the group.
        vec3Mat3(com[group[i]], cellMapT, t);
        xx += t[0] - com[group[i]][0];
        yy += t[1] - com[group[i]][1];
        zz += t[2] - com[group[i]][2];
      }
      xyz[index] = xx;
      xyz[index + 1] = yy;
      xyz[index + 2] = zz;
      activeAtoms[i].moveTo(xx, yy, zz);
      index += 3;
    }
  }

  /**
   * Chain rule: the derivative of the energy with respect to the optimizer's atomic coordinates
   * (Cartesian coordinates for the reference cell) from the Cartesian gradient for the current cell.
   * The cell map must correspond to the coordinates for which the gradient was computed.
   *
   * @param gr Cartesian coordinate gradient (current cell).
   * @param g  Gradient with respect to the optimizer's atomic coordinates.
   */
  private void carryGradient(double[] gr, double[] g) {
    double[] v = new double[3];
    double[] t = new double[3];
    if (fractionalMode == FractionalMode.ATOM) {
      for (int i = 0; i < nActive; i++) {
        v[0] = gr[3 * i];
        v[1] = gr[3 * i + 1];
        v[2] = gr[3 * i + 2];
        vec3Mat3(v, cellMap, t);
        g[3 * i] = t[0];
        g[3 * i + 1] = t[1];
        g[3 * i + 2] = t[2];
      }
      return;
    }
    // MOLECULE mode: the sum of the gradient over each group.
    double[][] sum = new double[nGroups][3];
    for (int i = 0; i < nActive; i++) {
      int k = group[i];
      sum[k][0] += gr[3 * i];
      sum[k][1] += gr[3 * i + 1];
      sum[k][2] += gr[3 * i + 2];
    }
    for (int i = 0; i < nActive; i++) {
      int k = group[i];
      vec3Mat3(sum[k], cellMap, t);
      double w = massFraction[i];
      g[3 * i] = gr[3 * i] + w * (t[0] - sum[k][0]);
      g[3 * i + 1] = gr[3 * i + 1] + w * (t[1] - sum[k][1]);
      g[3 * i + 2] = gr[3 * i + 2] + w * (t[2] - sum[k][2]);
    }
  }

  /**
   * Update the linear map from Cartesian coordinates for the reference cell to Cartesian
   * coordinates for the current cell with the same fractional coordinates.
   */
  private void updateCellMap() {
    double[] e = new double[3];
    double[] f = new double[3];
    double[] c = new double[3];
    for (int l = 0; l < 3; l++) {
      e[0] = 0.0;
      e[1] = 0.0;
      e[2] = 0.0;
      e[l] = 1.0;
      referenceCell.toFractionalCoordinates(e, f);
      unitCell.toCartesianCoordinates(f, c);
      for (int j = 0; j < 3; j++) {
        cellMap[j][l] = c[j];
        cellMapT[l][j] = c[j];
      }
    }
  }

  /**
   * Sets atomic coordinates and lattice parameters.
   *
   * @param x First 3*nActive parameters are coordinates, next 6 are x parameters.
   */
  @Override
  public void setCoordinates(double[] x) {
    assert (x != null);

    // Before applying new lattice parameters, store factional coordinates.
    // This is only needed if the atomic coordinates are not variables.
    if (latticeOnly && fractionalMode != FractionalMode.OFF) {
      molecularAssembly.computeFractionalCoordinates();
    }

    int index = nActive * 3;
    double a = x[index];
    double b = x[index + 1];
    double c = x[index + 2];
    double alpha = x[index + 3];
    double beta = x[index + 4];
    double gamma = x[index + 5];

    SpaceGroup spaceGroup = crystal.spaceGroup;

    // Enforce the lattice system.
    switch (spaceGroup.latticeSystem) {
      case TRICLINIC_LATTICE -> {
      }
      case MONOCLINIC_LATTICE -> {
        // alpha = gamma = 90
        alpha = 90.0;
        gamma = 90.0;
      }
      case ORTHORHOMBIC_LATTICE -> {
        // alpha = beta = gamma = 90
        alpha = 90.0;
        beta = 90.0;
        gamma = 90.0;
      }
      case TETRAGONAL_LATTICE -> {
        // a = b, alpha = beta = gamma = 90
        double ab = 0.5 * (a + b);
        a = ab;
        b = ab;
        alpha = 90.0;
        beta = 90.0;
        gamma = 90.0;
      }
      case RHOMBOHEDRAL_LATTICE -> {
        // a = b = c, alpha = beta = gamma.
        double abc = (a + b + c) / 3.0;
        a = abc;
        b = abc;
        c = abc;
        double angles = (alpha + beta + gamma) / 3.0;
        alpha = angles;
        beta = angles;
        gamma = angles;
      }
      case HEXAGONAL_LATTICE -> {
        // a = b, alpha = beta = 90 && gamma = 120
        double ab = 0.5 * (a + b);
        a = ab;
        b = ab;
        alpha = 90.0;
        beta = 90.0;
        gamma = 120.0;
      }
      case CUBIC_LATTICE -> {
        // a = b = c, alpha = beta = gamma = 90
        double abc = (a + b + c) / 3.0;
        a = abc;
        b = abc;
        c = abc;
        alpha = 90.0;
        beta = 90.0;
        gamma = 90.0;
      }
    }

    crystal.changeUnitCellParameters(a, b, c, alpha, beta, gamma);

    forceFieldEnergy.setCrystal(crystal);

    if (!latticeOnly && fractionalMode != FractionalMode.OFF) {
      // Carry the atomic coordinates from the optimizer along with the new unit cell.
      carryCoordinates(x);
    } else if (fractionalMode == FractionalMode.OFF) {
      // Use the atomic coordinates from the optimizer.
      index = 0;
      for (int i = 0; i < nActive; i++) {
        Atom atom = activeAtoms[i];
        double xx = x[index];
        double yy = x[index + 1];
        double zz = x[index + 2];
        xyz[index] = xx;
        xyz[index + 1] = yy;
        xyz[index + 2] = zz;
        index += 3;
        atom.moveTo(xx, yy, zz);
      }
    } else {
      // Maintain fractional coordinates of atoms that are not variables.
      molecularAssembly.moveToFractionalCoordinates();
      index = 0;
      for (int i = 0; i < nActive; i++) {
        Atom atom = activeAtoms[i];
        double xx = atom.getX();
        double yy = atom.getY();
        double zz = atom.getZ();
        xyz[index] = xx;
        xyz[index + 1] = yy;
        xyz[index + 2] = zz;
        index += 3;
      }
    }
  }

}

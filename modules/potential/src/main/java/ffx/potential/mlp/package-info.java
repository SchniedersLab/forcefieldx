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

/**
 * Machine-learned interatomic potentials (MLPs) evaluated through the Deep Java Library (DJL) from
 * TorchScript exports: {@link ffx.potential.mlp.AIMNet2Force}, {@link ffx.potential.mlp.MACEForce}
 * and {@link ffx.potential.mlp.UMAForce}, all derived from {@link ffx.potential.mlp.MLPForce}.
 * {@link ffx.potential.mlp.HybridMLPForce} combines one UMA model for a crystal with another for the
 * energy of each molecule.
 * <p>
 * The exports (interface version 1) are <em>energy only</em> with a float64 Java interface: forces
 * and the virial are obtained in Java with one forward and one backward pass using a strain tensor.
 * Artifacts are either {@code _mixed} (float32 network, float64 energy path) or {@code _f64}; their
 * embedded metadata supplies the cutoff, supported elements and, for UMA, the task, charge and spin.
 * {@link ffx.potential.mlp.MLPNeighborList} builds the edge graph, {@link ffx.potential.mlp.MLPDevice}
 * resolves the CPU or CUDA device, and {@link ffx.potential.mlp.TorchScriptModelPath} locates the
 * model files.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
@ParametersAreNonnullByDefault
package ffx.potential.mlp;

import javax.annotation.ParametersAreNonnullByDefault;

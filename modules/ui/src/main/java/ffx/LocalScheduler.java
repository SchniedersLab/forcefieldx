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
package ffx;

import edu.rit.pj.PJProperties;
import edu.rit.pj.cluster.JobScheduler;

import javax.annotation.Nullable;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import static java.lang.String.format;

/**
 * Start a Parallel Java scheduler within this process, so that several processes can be used on one computer without
 * the Scheduler command.
 *
 * @author Michael J. Schnieders
 * @since 26.0
 */
final class LocalScheduler {

  /**
   * The default memory of each process, which is also the default of the Scheduler command. The property pj.jvmflags
   * overrides it.
   */
  private static final String MEMORY = "-Xmx2G";

  /**
   * Private constructor to prevent instantiation.
   */
  private LocalScheduler() {
    // Empty constructor.
  }

  /**
   * Start a scheduler for the number of processes and threads given by the properties pj.nn, pj.np and pj.nt. The
   * properties pj.port and pj.nt are set for the job.
   *
   * @return The port of the scheduler.
   * @throws IOException              If the scheduler cannot be started.
   * @throws IllegalArgumentException If this computer is not suitable for the job.
   */
  static int start() throws IOException {
    checkHosts(System.getenv("PE_HOSTFILE"));
    int nodes = PJProperties.getPjNn();
    int processes = PJProperties.getPjNp();
    int threads = getThreads(processes, PJProperties.getPjNt(), Runtime.getRuntime().availableProcessors());
    System.setProperty("pj.nt", Integer.toString(threads));

    // The scheduler distributes the processes evenly among the nodes, so each node needs CPUs for the largest number.
    int processesPerNode = (processes + nodes - 1) / nodes;
    String vector = "--add-modules=jdk.incubator.vector";
    String verbose = "-Dpj.verbose=" + Boolean.getBoolean("pj.verbose");
    int port = JobScheduler.startLocal(nodes, processesPerNode * threads, MEMORY, vector, verbose);
    System.setProperty("pj.port", Integer.toString(port));
    System.err.println(format(" Starting %d processes with %d thread(s) each on this computer.", processes, threads));
    return port;
  }

  /**
   * Find the number of threads per process.
   *
   * @param processes The number of processes.
   * @param threads   The requested number of threads per process, or 0 to use all cores.
   * @param cores     The number of cores of this computer.
   * @return The number of threads per process.
   * @throws IllegalArgumentException If there are not enough cores.
   */
  static int getThreads(int processes, int threads, int cores) {
    int n = threads > 0 ? threads : cores / processes;
    if (n < 1 || (long) n * processes > cores) {
      throw new IllegalArgumentException(format("%d processes with %d thread(s) each need more than the %d cores of"
          + " this computer. To use several computers, start the scheduler with \"ffxc Scheduler\".", processes,
          Math.max(n, 1), cores));
    }
    return n;
  }

  /**
   * Check that a cluster job has only one host.
   *
   * @param hostFile A file with one line per host that begins with its name, or null.
   * @throws IllegalArgumentException If there are more hosts.
   */
  static void checkHosts(@Nullable String hostFile) {
    if (hostFile == null) {
      return;
    }
    try (var lines = Files.lines(Path.of(hostFile))) {
      long hosts = lines.map(line -> line.trim().split("\\s+")[0]).filter(host -> !host.isEmpty()).distinct().count();
      if (hosts > 1) {
        throw new IllegalArgumentException(format("there is no scheduler, and this job has %d hosts (%s). To use"
            + " all of them, start the scheduler with \"ffxc Scheduler\".", hosts, hostFile));
      }
    } catch (IOException e) {
      // The Scheduler command also uses only this computer if the file cannot be read.
    }
  }
}

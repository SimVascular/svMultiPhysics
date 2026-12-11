// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_PERFORMANCE_REPORTER_H
#define SV_PERFORMANCE_REPORTER_H

#include "RuntimeIdentity.h"
#include "SimulationTimings.h"

#include <mpi.h>

#include <string>

/// @brief Summarize elapsed times and solver activity across MPI ranks.
///
/// Create one reporter per rank after the simulation has finished, using that
/// rank's timing snapshot and runtime identity. Call write() on every rank
/// before MPI_Finalize(). Only rank zero of the supplied communicator writes
/// the summary to a file and to standard output. For multi-equation runs, the
/// timing snapshots must list equations in the same order on every rank.
class PerformanceReporter {
public:
  /// @brief Capture the timings for this rank and reference its runtime identity.
  /// @param timings Local phase timings and counters, stored by value.
  /// @param identity Runtime identity snapshot, which must outlive the reporter.
  PerformanceReporter(SimulationTimings::Snapshot timings,
                      const runtime_identity::Snapshot& identity);

  /// @brief Gather the rank-local durations and write the performance summary.
  /// @param input Solver input filename to include in the report.
  /// @param output_directory Existing report destination; empty uses the current directory.
  /// @param total_elapsed Total solver wall time measured locally on this rank.
  /// @param comm Simulation communicator; all ranks in it must call this method.
  void write(const std::string& input, const std::string& output_directory,
             SimulationTimings::Seconds total_elapsed, MPI_Comm comm) const;

private:
  SimulationTimings::Snapshot timings_;
  const runtime_identity::Snapshot& identity_;
};

#endif

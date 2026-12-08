// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_PERFORMANCE_REPORTER_H
#define SV_PERFORMANCE_REPORTER_H

#include "RuntimeIdentity.h"
#include "SimulationTimings.h"

#include <mpi.h>

#include <string>

class PerformanceReporter {
public:
  PerformanceReporter(SimulationTimings::Snapshot timings,
                      const runtime_identity::Snapshot& identity);

  void write(const std::string& input, const std::string& output_directory,
             double total_seconds, MPI_Comm comm) const;

private:
  SimulationTimings::Snapshot timings_;
  const runtime_identity::Snapshot& identity_;
};

#endif

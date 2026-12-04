// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "SimulationTimings.h"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>

SimulationTimings::Scope::Scope(SimulationTimings& timings, Phase phase)
  : timings_(timings), phase_(phase), start_(MPI_Wtime())
{
}

SimulationTimings::Scope::~Scope()
{
  timings_.add(phase_, MPI_Wtime() - start_);
}

void SimulationTimings::add(Phase phase, double seconds)
{
  seconds_[static_cast<std::size_t>(phase)] += seconds;
}

void SimulationTimings::report(double total_seconds, MPI_Comm comm) const
{
  constexpr std::size_t count = phase_count + 2;
  std::array<double, count> local{};
  local[0] = total_seconds;
  for (std::size_t i = 0; i < phase_count; ++i) {
    local[i + 1] = seconds_[i];
  }
  const double measured = std::accumulate(seconds_.begin(), seconds_.end(), 0.0);
  local[count - 1] = std::max(0.0, total_seconds - measured);

  std::array<double, count> minimum{}, sum{}, maximum{};
  MPI_Reduce(local.data(), minimum.data(), static_cast<int>(count), MPI_DOUBLE, MPI_MIN, 0, comm);
  MPI_Reduce(local.data(), sum.data(), static_cast<int>(count), MPI_DOUBLE, MPI_SUM, 0, comm);
  MPI_Reduce(local.data(), maximum.data(), static_cast<int>(count), MPI_DOUBLE, MPI_MAX, 0, comm);

  int rank = 0;
  int size = 0;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  if (rank != 0) {
    return;
  }

  constexpr const char* labels[count] = {
    "total", "input", "distribution", "initialization", "assembly",
    "linear_solve", "output", "other"
  };
  std::ostringstream report;
  report << "[svMultiPhysics] Timing summary (wall seconds; min/mean/max over "
         << size << " MPI ranks)\n";
  report << "[svMultiPhysics]   " << std::left << std::setw(15) << "phase"
         << std::right << std::setw(10) << "min"
         << std::setw(10) << "mean"
         << std::setw(10) << "max" << '\n';
  report << std::fixed << std::setprecision(3);
  for (std::size_t i = 0; i < count; ++i) {
    report << "[svMultiPhysics]   " << std::left << std::setw(15) << labels[i]
           << std::right << std::setw(10) << minimum[i]
           << std::setw(10) << sum[i] / size
           << std::setw(10) << maximum[i] << '\n';
  }
  std::cout << report.str() << std::flush;
}

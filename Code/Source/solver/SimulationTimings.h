// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_SIMULATION_TIMINGS_H
#define SV_SIMULATION_TIMINGS_H

#include <mpi.h>

#include <array>
#include <cstddef>

class SimulationTimings {
public:
  enum class Phase : std::size_t {
    input,
    distribution,
    initialization,
    assembly,
    linear_solve,
    output,
    count
  };

  class Scope {
  public:
    Scope(SimulationTimings& timings, Phase phase);
    ~Scope();
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;

  private:
    SimulationTimings& timings_;
    Phase phase_;
    double start_;
  };

  void report(double total_seconds, MPI_Comm comm) const;

private:
  static constexpr std::size_t phase_count = static_cast<std::size_t>(Phase::count);
  std::array<double, phase_count> seconds_{};

  void add(Phase phase, double seconds);
};

#endif

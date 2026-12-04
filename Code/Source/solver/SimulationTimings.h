// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_SIMULATION_TIMINGS_H
#define SV_SIMULATION_TIMINGS_H

#include "RuntimeIdentity.h"

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <ctime>
#include <string>

class SimulationTimings {
public:
  enum class Phase : std::size_t {
    input,
    distribution,
    initialization,
    time_stepping,
    finalization,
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

  void count_time_step() { ++time_steps_; }
  void count_newton_iteration() { ++newton_iterations_; }
  void count_linear_solve() { ++linear_solves_; }

  void report(const std::string& input, const std::string& output_directory,
              double total_seconds, const runtime_identity::Snapshot& identity,
              MPI_Comm comm) const;

private:
  static constexpr std::size_t phase_count = static_cast<std::size_t>(Phase::count);
  std::array<double, phase_count> seconds_{};
  std::uint64_t time_steps_ = 0;
  std::uint64_t newton_iterations_ = 0;
  std::uint64_t linear_solves_ = 0;
  std::time_t started_at_ = std::time(nullptr);

  void add(Phase phase, double seconds);
};

#endif

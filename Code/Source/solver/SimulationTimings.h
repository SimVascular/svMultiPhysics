// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_SIMULATION_TIMINGS_H
#define SV_SIMULATION_TIMINGS_H

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

/// @brief Accumulate wall-clock timings and work counts for one simulation.
///
/// Each MPI rank uses the single instance owned by its Simulation. To measure
/// a block, create a local Scope that references that instance and names the
/// phase. Repeated blocks of the same phase accumulate in the same total.
/// Nested scopes are inclusive, so their totals should not be added together.
class SimulationTimings {
public:
  /// @brief Elapsed duration in seconds, with fractional seconds preserved.
  using Seconds = std::chrono::duration<double>;

  /// @brief Categories used to accumulate elapsed time.
  enum class Phase : std::size_t {
    input,
    distribution,
    initialization,
    time_stepping,
    finalization,
    assembly,
    linear_solve,
    output,
    count ///< Number of phases; not a timing category.
  };

  /// @brief Assembly and linear-solver totals for one equation.
  struct EquationTiming {
    std::string symbol;
    Seconds assembly{};
    Seconds linear_solve{};
  };

  /// @brief Rank-local timing and counter totals for the performance report.
  struct Snapshot {
    /// Accumulated seconds, indexed by Phase.
    std::array<Seconds, static_cast<std::size_t>(Phase::count)> seconds;
    /// Number of completed time steps.
    std::uint64_t time_steps;
    /// Number of Newton iterations started across all equations.
    std::uint64_t newton_iterations;
    /// Number of linear solver calls, not linear solver iterations.
    std::uint64_t linear_solves;
    /// Calendar time when the SimulationTimings instance was created.
    std::chrono::system_clock::time_point started_at;
    /// Equation timings in solver equation order.
    std::vector<EquationTiming> equations;
  };

  /// @brief Measure elapsed time with a monotonic clock and record it on scope exit.
  ///
  /// Keep the timer in the block being timed. The accumulator must outlive
  /// the timer.
  class Scope {
  public:
    /// @brief Start timing a phase, optionally attributing it to an equation.
    /// @param timings Accumulator that outlives this scope.
    /// @param phase Timing category for this block.
    /// @param equation Zero-based equation index for assembly or a linear solve.
    Scope(SimulationTimings& timings, Phase phase,
          std::optional<std::size_t> equation = std::nullopt);
    /// @brief Add this block's elapsed seconds to its phase total.
    ~Scope();
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;

  private:
    SimulationTimings& timings_;
    Phase phase_;
    std::chrono::steady_clock::time_point start_;
    Seconds* equation_seconds_ = nullptr;
  };

  /// @brief Register symbols in solver equation order before timing any equations.
  /// Re-registering the same equations after remeshing preserves their totals.
  void set_equations(const std::vector<std::string>& symbols);
  /// @brief Record one completed time step.
  void count_time_step() { ++time_steps_; }
  /// @brief Record the start of a Newton iteration for one equation.
  void count_newton_iteration() { ++newton_iterations_; }
  /// @brief Record one call to the linear solver.
  void count_linear_solve() { ++linear_solves_; }
  /// @brief Copy the totals recorded so far on this rank.
  Snapshot snapshot() const;

private:
  std::array<Seconds, static_cast<std::size_t>(Phase::count)> seconds_{};
  std::uint64_t time_steps_ = 0;
  std::uint64_t newton_iterations_ = 0;
  std::uint64_t linear_solves_ = 0;
  std::chrono::system_clock::time_point started_at_ = std::chrono::system_clock::now();
  std::vector<EquationTiming> equations_;

  void add(Phase phase, Seconds seconds);
};

#endif

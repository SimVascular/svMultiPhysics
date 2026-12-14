// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "SimulationTimings.h"

#include "Core/Exception.h"

SimulationTimings::Scope::Scope(SimulationTimings& timings, Phase phase,
                               std::optional<std::size_t> equation)
  : timings_(timings), phase_(phase), start_(std::chrono::steady_clock::now())
{
  if (equation && (phase == Phase::assembly || phase == Phase::linear_solve)) {
    if (*equation >= timings_.equations_.size()) {
      svmp::check_index(*equation, timings_.equations_.size());
    }
    auto& entry = timings_.equations_[*equation];
    equation_seconds_ = phase == Phase::assembly ? &entry.assembly : &entry.linear_solve;
  }
}

SimulationTimings::Scope::~Scope()
{
  const Seconds elapsed = std::chrono::steady_clock::now() - start_;
  timings_.add(phase_, elapsed);
  if (equation_seconds_ != nullptr) {
    *equation_seconds_ += elapsed;
  }
}

void SimulationTimings::set_equations(const std::vector<std::string>& symbols)
{
  if (equations_.empty()) {
    equations_.reserve(symbols.size());
    for (const auto& symbol : symbols) {
      equations_.push_back({symbol});
    }
    return;
  }
  if (symbols.size() != equations_.size()) {
    svmp::raise<svmp::InternalErrorException>("Cannot change the set of timed equations during a simulation");
  }
  for (std::size_t i = 0; i < symbols.size(); ++i) {
    if (symbols[i] != equations_[i].symbol) {
      svmp::raise<svmp::InternalErrorException>("Cannot change the set of timed equations during a simulation");
    }
  }
}

void SimulationTimings::add(Phase phase, Seconds seconds)
{
  seconds_[static_cast<std::size_t>(phase)] += seconds;
}

SimulationTimings::Snapshot SimulationTimings::snapshot() const
{
  return {seconds_, time_steps_, newton_iterations_, linear_solves_, started_at_, equations_};
}

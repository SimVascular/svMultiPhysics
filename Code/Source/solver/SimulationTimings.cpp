// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "SimulationTimings.h"

#include <mpi.h>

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

SimulationTimings::Snapshot SimulationTimings::snapshot() const
{
  return {seconds_, time_steps_, newton_iterations_, linear_solves_, started_at_};
}

// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "SimulationTimings.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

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

void SimulationTimings::report(const std::string& input, const std::string& output_directory,
                               double total_seconds, const runtime_identity::Snapshot& identity,
                               MPI_Comm comm) const
{
  // Extra slots hold total wall time, unmeasured stepping work, and other overhead.
  constexpr std::size_t count = phase_count + 3;
  std::array<double, count> local{};
  local[0] = total_seconds;
  for (std::size_t i = 0; i < phase_count; ++i) {
    local[i + 1] = seconds_[i];
  }
  const double measured_step = seconds_[static_cast<std::size_t>(Phase::assembly)] +
      seconds_[static_cast<std::size_t>(Phase::linear_solve)] +
      seconds_[static_cast<std::size_t>(Phase::output)];
  local[phase_count + 1] = std::max(0.0,
      seconds_[static_cast<std::size_t>(Phase::time_stepping)] - measured_step);
  const double measured_total = seconds_[static_cast<std::size_t>(Phase::input)] +
      seconds_[static_cast<std::size_t>(Phase::distribution)] +
      seconds_[static_cast<std::size_t>(Phase::initialization)] +
      seconds_[static_cast<std::size_t>(Phase::time_stepping)] +
      seconds_[static_cast<std::size_t>(Phase::finalization)];
  local[phase_count + 2] = std::max(0.0, total_seconds - measured_total);

  int rank = 0;
  int size = 0;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  MPI_Comm node_comm;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node_comm);
  int node_rank = 0;
  MPI_Comm_rank(node_comm, &node_rank);
  MPI_Comm_free(&node_comm);
  const int node_leader = node_rank == 0 ? 1 : 0;
  int nodes = 0;
  MPI_Reduce(&node_leader, &nodes, 1, MPI_INT, MPI_SUM, 0, comm);

  std::vector<double> gathered(rank == 0 ? size * count : 0);
  MPI_Gather(local.data(), static_cast<int>(count), MPI_DOUBLE,
             gathered.data(), static_cast<int>(count), MPI_DOUBLE, 0, comm);
  if (rank != 0) {
    return;
  }

  struct Stats {
    double minimum = std::numeric_limits<double>::max();
    double mean = 0.0;
    double maximum = 0.0;
    int slowest_rank = 0;
  };
  auto stats = [&](std::size_t column) {
    Stats result;
    for (int i = 0; i < size; ++i) {
      const double value = gathered[i * count + column];
      result.minimum = std::min(result.minimum, value);
      result.mean += value;
      if (i == 0 || value > result.maximum) {
        result.maximum = value;
        result.slowest_rank = i;
      }
    }
    result.mean /= size;
    return result;
  };

  const std::tm* utc = std::gmtime(&started_at_);
  if (utc == nullptr) {
    throw std::runtime_error("Cannot format performance report start time");
  }
  std::ostringstream timestamp;
  timestamp << std::put_time(utc, "%Y%m%dT%H%M%SZ");
  std::ostringstream started_at;
  started_at << std::put_time(utc, "%Y-%m-%dT%H:%M:%SZ");

  std::ostringstream report;
  report << std::fixed << std::setprecision(3);
  report << "[svMultiPhysics] Performance summary\n"
         << "  Started at: " << started_at.str() << '\n'
         << "  Solver version: " << identity.version << '\n'
         << "  Source tag: " << identity.tag << '\n'
         << "  Source commit: " << identity.commit << '\n'
         << "  Configuration: " << identity.configuration << '\n'
         << "  Build type: " << identity.build_type << '\n'
         << "  Input: " << input << '\n'
         << "  Status: completed\n"
         << "  MPI ranks: " << size << " on " << nodes << " node" << (nodes == 1 ? "" : "s") << '\n'
         << "  Time steps: " << time_steps_ << '\n'
         << "  Newton iterations: " << newton_iterations_ << '\n'
         << "  Linear solves: " << linear_solves_ << '\n'
         << "  Solver wall time: " << stats(0).maximum << " s\n"
         << "  Compute nodes:\n";
  for (const auto& node : identity.nodes) {
    report << "    " << node << '\n';
  }
  report << '\n';

  report << "  Main phases (share of total time):\n";
  report << "  " << std::left << std::setw(34) << "Phase"
         << std::right << "  " << std::setw(14) << "Min/rank"
         << "  " << std::setw(14) << "Mean/rank"
         << "  " << std::setw(14) << "Max/rank"
         << "  " << std::setw(12) << "Slowest rank"
         << "  " << std::setw(10) << "Mean share" << '\n';
  auto seconds = [](double value) {
    std::ostringstream field;
    field << std::fixed << std::setprecision(3) << value << " s";
    return field.str();
  };
  auto row = [&](const char* label, std::size_t column, double parent_mean) {
    const auto values = stats(column);
    std::ostringstream share;
    share << std::fixed << std::setprecision(1)
          << (parent_mean > 0.0 ? 100.0 * values.mean / parent_mean : 0.0) << '%';
    report << "  " << std::left << std::setw(34) << label << std::right
           << "  " << std::setw(14) << seconds(values.minimum)
           << "  " << std::setw(14) << seconds(values.mean)
           << "  " << std::setw(14) << seconds(values.maximum)
           << "  " << std::setw(12) << values.slowest_rank
           << "  " << std::setw(10) << share.str() << '\n';
  };
  const double total_mean = stats(0).mean;
  const double stepping_mean = stats(1 + static_cast<std::size_t>(Phase::time_stepping)).mean;
  row("Read input and mesh", 1 + static_cast<std::size_t>(Phase::input), total_mean);
  row("Distribute mesh", 1 + static_cast<std::size_t>(Phase::distribution), total_mean);
  row("Initialize solver", 1 + static_cast<std::size_t>(Phase::initialization), total_mean);
  row("Time stepping (including I/O)", 1 + static_cast<std::size_t>(Phase::time_stepping), total_mean);
  row("Finalize solver", 1 + static_cast<std::size_t>(Phase::finalization), total_mean);
  row("Other overhead", phase_count + 2, total_mean);

  report << "\n  Within time stepping (share of time stepping):\n";
  row("Assemble systems", 1 + static_cast<std::size_t>(Phase::assembly), stepping_mean);
  row("Linear solves", 1 + static_cast<std::size_t>(Phase::linear_solve), stepping_mean);
  row("Update/coupling and other work", phase_count + 1, stepping_mean);
  row("Write results and restart files", 1 + static_cast<std::size_t>(Phase::output), stepping_mean);

  const std::filesystem::path directory = output_directory.empty() ? "." : output_directory;
  const auto path = directory / ("performance_summary_" + timestamp.str() + ".txt");
  std::ofstream file(path);
  if (!file) {
    throw std::runtime_error("Cannot create performance report: " + path.string());
  }
  file << report.str();
  file.close();
  if (!file) {
    throw std::runtime_error("Cannot write performance report: " + path.string());
  }
  std::cout << report.str() << std::flush;
}

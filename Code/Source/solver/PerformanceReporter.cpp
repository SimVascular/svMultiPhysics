// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "PerformanceReporter.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

PerformanceReporter::PerformanceReporter(SimulationTimings::Snapshot timings,
                                         const runtime_identity::Snapshot& identity)
  : timings_(timings), identity_(identity)
{
}

void PerformanceReporter::write(const std::string& input, const std::string& output_directory,
                                double total_seconds, MPI_Comm comm) const
{
  // Extra slots hold total wall time, unmeasured stepping work, and other overhead.
  constexpr std::size_t count = static_cast<std::size_t>(SimulationTimings::Phase::count) + 3;
  std::array<double, count> local{};
  local[0] = total_seconds;
  for (std::size_t i = 0; i < timings_.seconds.size(); ++i) {
    local[i + 1] = timings_.seconds[i];
  }
  const double measured_step = timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::assembly)] +
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::linear_solve)] +
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::output)];
  local[timings_.seconds.size() + 1] = std::max(0.0,
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::time_stepping)] - measured_step);
  const double measured_total = timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::input)] +
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::distribution)] +
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::initialization)] +
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::time_stepping)] +
      timings_.seconds[static_cast<std::size_t>(SimulationTimings::Phase::finalization)];
  local[timings_.seconds.size() + 2] = std::max(0.0, total_seconds - measured_total);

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

  const std::tm* utc = std::gmtime(&timings_.started_at);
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
         << "  Solver version: " << identity_.version << '\n'
         << "  Source tag: " << identity_.tag << '\n'
         << "  Source commit: " << identity_.commit << '\n'
         << "  Configuration: " << identity_.configuration << '\n'
         << "  Build type: " << identity_.build_type << '\n'
         << "  Input: " << input << '\n'
         << "  Status: completed\n"
         << "  MPI ranks: " << size << " on " << nodes << " node" << (nodes == 1 ? "" : "s") << '\n'
         << "  Time steps: " << timings_.time_steps << '\n'
         << "  Newton iterations: " << timings_.newton_iterations << '\n'
         << "  Linear solves: " << timings_.linear_solves << '\n'
         << "  Solver wall time: " << stats(0).maximum << " s\n"
         << "  Compute nodes:\n";
  for (const auto& node : identity_.nodes) {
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
  const double stepping_mean = stats(1 + static_cast<std::size_t>(SimulationTimings::Phase::time_stepping)).mean;
  row("Read input and mesh", 1 + static_cast<std::size_t>(SimulationTimings::Phase::input), total_mean);
  row("Distribute mesh", 1 + static_cast<std::size_t>(SimulationTimings::Phase::distribution), total_mean);
  row("Initialize solver", 1 + static_cast<std::size_t>(SimulationTimings::Phase::initialization), total_mean);
  row("Time stepping (including I/O)", 1 + static_cast<std::size_t>(SimulationTimings::Phase::time_stepping), total_mean);
  row("Finalize solver", 1 + static_cast<std::size_t>(SimulationTimings::Phase::finalization), total_mean);
  row("Other overhead", timings_.seconds.size() + 2, total_mean);

  report << "\n  Within time stepping (share of time stepping):\n";
  row("Assemble systems", 1 + static_cast<std::size_t>(SimulationTimings::Phase::assembly), stepping_mean);
  row("Linear solves", 1 + static_cast<std::size_t>(SimulationTimings::Phase::linear_solve), stepping_mean);
  row("Update/coupling and other work", timings_.seconds.size() + 1, stepping_mean);
  row("Write results and restart files", 1 + static_cast<std::size_t>(SimulationTimings::Phase::output), stepping_mean);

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

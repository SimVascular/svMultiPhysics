// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "PerformanceReporter.h"
#include "RuntimeIdentity.h"
#include "SimulationTimings.h"

#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>

namespace {

class MpiSession {
public:
  MpiSession()
  {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
      if (MPI_Init(nullptr, nullptr) != MPI_SUCCESS) {
        throw std::runtime_error("MPI_Init failed");
      }
      owns_mpi_ = true;
    }
  }

  ~MpiSession()
  {
    if (owns_mpi_) {
      MPI_Finalize();
    }
  }

private:
  bool owns_mpi_ = false;
};

MpiSession& mpi_session()
{
  static MpiSession session;
  return session;
}

class TemporaryDirectory {
public:
  TemporaryDirectory()
    : path(std::filesystem::temp_directory_path() /
           ("svmp-performance-reporter-" + std::to_string(
               std::chrono::steady_clock::now().time_since_epoch().count())))
  {
    std::filesystem::create_directory(path);
  }

  ~TemporaryDirectory()
  {
    std::error_code error;
    std::filesystem::remove_all(path, error);
  }

  const std::filesystem::path path;
};

std::string report_row(const std::string& report, const std::string& label)
{
  const auto start = report.find("  " + label + " ");
  if (start == std::string::npos) {
    return {};
  }
  return report.substr(start, report.find('\n', start) - start);
}

TEST(SimulationTimings, RecordsScopedTimeAndCounters)
{
  (void)mpi_session();
  SimulationTimings timings;
  const auto before = timings.snapshot();
  EXPECT_EQ(before.seconds[static_cast<std::size_t>(SimulationTimings::Phase::assembly)], 0.0);
  EXPECT_EQ(before.time_steps, 0u);
  EXPECT_GT(before.started_at, 0);

  timings.count_time_step();
  timings.count_newton_iteration();
  timings.count_newton_iteration();
  timings.count_linear_solve();
  {
    SimulationTimings::Scope scope(timings, SimulationTimings::Phase::assembly);
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }
  const auto first = timings.snapshot();
  const auto assembly = static_cast<std::size_t>(SimulationTimings::Phase::assembly);
  EXPECT_GT(first.seconds[assembly], 0.0);
  EXPECT_EQ(first.time_steps, 1u);
  EXPECT_EQ(first.newton_iterations, 2u);
  EXPECT_EQ(first.linear_solves, 1u);
  EXPECT_EQ(first.seconds[static_cast<std::size_t>(SimulationTimings::Phase::output)], 0.0);
  EXPECT_EQ(first.started_at, before.started_at);

  {
    SimulationTimings::Scope scope(timings, SimulationTimings::Phase::assembly);
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }
  EXPECT_GT(timings.snapshot().seconds[assembly], first.seconds[assembly]);
}

TEST(RuntimeIdentity, ReturnsAndPrintsSingleNodeSnapshot)
{
  (void)mpi_session();
  int rank = -1;
  int size = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  ASSERT_EQ(rank, 0);
  ASSERT_EQ(size, 1);

  testing::internal::CaptureStdout();
  const auto identity = runtime_identity::print_runtime_identity(rank, size);
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_FALSE(identity.version.empty());
  EXPECT_FALSE(identity.tag.empty());
  EXPECT_FALSE(identity.commit.empty());
  EXPECT_FALSE(identity.configuration.empty());
  EXPECT_FALSE(identity.build_type.empty());
  ASSERT_EQ(identity.nodes.size(), 1u);
  EXPECT_NE(identity.nodes[0].find("ranks 0/1 architecture "), std::string::npos);

  const std::string version_line = "[svMultiPhysics] rank 0/1 version " + identity.version +
      " tag " + identity.tag + " commit " + identity.commit +
      " configuration " + identity.configuration + " build_type " + identity.build_type + "\n";
  EXPECT_EQ(output, version_line + "[svMultiPhysics] " + identity.nodes[0] + "\n");
}

TEST(PerformanceReporter, WritesKnownSummaryToFileAndStdout)
{
  (void)mpi_session();
  SimulationTimings::Snapshot timings{};
  const auto set_phase = [&](SimulationTimings::Phase phase, double seconds) {
    timings.seconds[static_cast<std::size_t>(phase)] = seconds;
  };
  set_phase(SimulationTimings::Phase::input, 1.0);
  set_phase(SimulationTimings::Phase::distribution, 2.0);
  set_phase(SimulationTimings::Phase::initialization, 3.0);
  set_phase(SimulationTimings::Phase::time_stepping, 10.0);
  set_phase(SimulationTimings::Phase::finalization, 1.0);
  set_phase(SimulationTimings::Phase::assembly, 4.0);
  set_phase(SimulationTimings::Phase::linear_solve, 3.0);
  set_phase(SimulationTimings::Phase::output, 2.0);
  timings.time_steps = 2;
  timings.newton_iterations = 6;
  timings.linear_solves = 6;
  timings.started_at = 0;

  runtime_identity::Snapshot identity{
      "1.0.0.3", "v1.0.0.3", "0123456789abcdef0123456789abcdef01234567",
      "default", "Release", {"node test-host ranks 0/1 architecture test"}};
  TemporaryDirectory directory;

  testing::internal::CaptureStdout();
  PerformanceReporter(timings, identity).write("solver.xml", directory.path.string(), 18.0, MPI_COMM_WORLD);
  const std::string output = testing::internal::GetCapturedStdout();
  const auto report_path = directory.path / "performance_summary_19700101T000000Z.txt";
  ASSERT_TRUE(std::filesystem::exists(report_path));
  std::ifstream file(report_path);
  const std::string report(std::istreambuf_iterator<char>{file}, std::istreambuf_iterator<char>{});
  EXPECT_EQ(output, report);
  EXPECT_NE(report.find("  Started at: 1970-01-01T00:00:00Z\n"), std::string::npos);
  EXPECT_NE(report.find("  Solver version: 1.0.0.3\n"), std::string::npos);
  EXPECT_NE(report.find("  Input: solver.xml\n"), std::string::npos);
  EXPECT_NE(report.find("  MPI ranks: 1 on 1 node\n"), std::string::npos);
  EXPECT_NE(report.find("  Time steps: 2\n"), std::string::npos);
  EXPECT_NE(report.find("  Newton iterations: 6\n"), std::string::npos);
  EXPECT_NE(report.find("  Linear solves: 6\n"), std::string::npos);
  EXPECT_NE(report.find("  Solver wall time: 18.000 s\n"), std::string::npos);
  EXPECT_NE(report_row(report, "Assemble systems").find("4.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Assemble systems").find("40.0%"), std::string::npos);
  EXPECT_NE(report_row(report, "Linear solves").find("30.0%"), std::string::npos);
  EXPECT_NE(report_row(report, "Update/coupling and other work").find("1.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Other overhead").find("1.000 s"), std::string::npos);
}

} // namespace

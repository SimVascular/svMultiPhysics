// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "Core/Exception.h"
#include "PerformanceReporter.h"
#include "RuntimeIdentity.h"
#include "SimulationTimings.h"

#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <system_error>
#include <thread>

namespace {

using namespace std::chrono_literals;

class MpiSession {
public:
  MpiSession()
  {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
      if (MPI_Init(nullptr, nullptr) != MPI_SUCCESS) {
        svmp::raise<svmp::CoreException>("MPI_Init failed", svmp::StatusCode::MPIError);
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
  SimulationTimings timings;
  const auto before = timings.snapshot();
  EXPECT_EQ(before.seconds[static_cast<std::size_t>(SimulationTimings::Phase::assembly)], 0s);
  EXPECT_EQ(before.time_steps, 0u);
  EXPECT_GT(before.started_at, std::chrono::system_clock::from_time_t(0));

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
  EXPECT_GT(first.seconds[assembly], 0s);
  EXPECT_EQ(first.time_steps, 1u);
  EXPECT_EQ(first.newton_iterations, 2u);
  EXPECT_EQ(first.linear_solves, 1u);
  EXPECT_EQ(first.seconds[static_cast<std::size_t>(SimulationTimings::Phase::output)], 0s);
  EXPECT_EQ(first.started_at, before.started_at);

  {
    SimulationTimings::Scope scope(timings, SimulationTimings::Phase::assembly);
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }
  EXPECT_GT(timings.snapshot().seconds[assembly], first.seconds[assembly]);
}

TEST(SimulationTimings, AttributesAssemblyAndSolvesByEquation)
{
  using Phase = SimulationTimings::Phase;
  SimulationTimings timings;
  timings.set_equations({"EP", "ST"});
  {
    SimulationTimings::Scope scope(timings, Phase::assembly, 0);
    std::this_thread::sleep_for(2ms);
  }
  {
    SimulationTimings::Scope scope(timings, Phase::linear_solve, 1);
    std::this_thread::sleep_for(2ms);
  }

  timings.set_equations({"EP", "ST"});
  const auto snapshot = timings.snapshot();
  ASSERT_EQ(snapshot.equations.size(), 2u);
  EXPECT_GT(snapshot.equations[0].assembly, 0s);
  EXPECT_EQ(snapshot.equations[0].linear_solve, 0s);
  EXPECT_EQ(snapshot.equations[1].assembly, 0s);
  EXPECT_GT(snapshot.equations[1].linear_solve, 0s);
  EXPECT_EQ(snapshot.seconds[static_cast<std::size_t>(Phase::assembly)],
            snapshot.equations[0].assembly);
  EXPECT_EQ(snapshot.seconds[static_cast<std::size_t>(Phase::linear_solve)],
            snapshot.equations[1].linear_solve);
}

TEST(SimulationTimings, RejectsInvalidEquationScopesAndChangesAfterInitialization)
{
  using Phase = SimulationTimings::Phase;
  SimulationTimings timings;
  EXPECT_THROW(SimulationTimings::Scope(timings, Phase::assembly, 0), svmp::IndexOutOfRangeException);
  timings.set_equations({"EP", "ST"});
  EXPECT_THROW(SimulationTimings::Scope(timings, Phase::linear_solve, 2), svmp::IndexOutOfRangeException);
  EXPECT_THROW(timings.set_equations({"ST", "EP"}), svmp::InternalErrorException);
  EXPECT_THROW(timings.set_equations({"EP"}), svmp::InternalErrorException);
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
  const auto set_phase = [&](SimulationTimings::Phase phase, SimulationTimings::Seconds seconds) {
    timings.seconds[static_cast<std::size_t>(phase)] = seconds;
  };
  set_phase(SimulationTimings::Phase::input, 1s);
  set_phase(SimulationTimings::Phase::distribution, 2s);
  set_phase(SimulationTimings::Phase::initialization, 3s);
  set_phase(SimulationTimings::Phase::time_stepping, 10s);
  set_phase(SimulationTimings::Phase::finalization, 1s);
  set_phase(SimulationTimings::Phase::assembly, 4s);
  set_phase(SimulationTimings::Phase::linear_solve, 3s);
  set_phase(SimulationTimings::Phase::output, 2s);
  timings.time_steps = 2;
  timings.newton_iterations = 6;
  timings.linear_solves = 6;
  timings.started_at = std::chrono::system_clock::from_time_t(0);
  timings.equations = {{"NS", 4s, 3s}};

  runtime_identity::Snapshot identity{
      "1.0.0.3", "v1.0.0.3", "0123456789abcdef0123456789abcdef01234567",
      "default", "Release", {"node test-host ranks 0/1 architecture test"}};
  TemporaryDirectory directory;

  testing::internal::CaptureStdout();
  PerformanceReporter(timings, identity).write("solver.xml", directory.path.string(), 18500ms, MPI_COMM_WORLD);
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
  EXPECT_NE(report.find("  Solver wall time: 18.500 s\n"), std::string::npos);
  EXPECT_NE(report_row(report, "Assemble systems").find("4.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Assemble systems").find("40.0%"), std::string::npos);
  EXPECT_NE(report_row(report, "Linear solves").find("30.0%"), std::string::npos);
  EXPECT_NE(report_row(report, "Update/coupling and other work").find("1.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Other overhead").find("1.500 s"), std::string::npos);
  EXPECT_EQ(report.find("By equation"), std::string::npos);
}

TEST(PerformanceReporter, ReportsEquationTimingsWithoutChangingTotals)
{
  (void)mpi_session();
  int rank = 0;
  int size = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  using Phase = SimulationTimings::Phase;
  using Seconds = SimulationTimings::Seconds;
  SimulationTimings::Snapshot timings{};
  timings.seconds[static_cast<std::size_t>(Phase::time_stepping)] = 20s;
  timings.seconds[static_cast<std::size_t>(Phase::assembly)] = Seconds{4.0 + rank};
  timings.seconds[static_cast<std::size_t>(Phase::linear_solve)] = 7s;
  timings.started_at = std::chrono::system_clock::from_time_t(0);
  timings.equations = {{"EP", 1s, 5s}, {"ST", Seconds{3.0 + rank}, 2s}};
  const runtime_identity::Snapshot identity{};
  TemporaryDirectory directory;

  testing::internal::CaptureStdout();
  PerformanceReporter(timings, identity).write("solver.xml", directory.path.string(), 22s, MPI_COMM_WORLD);
  const auto report = testing::internal::GetCapturedStdout();
  if (rank != 0) {
    EXPECT_TRUE(report.empty());
    return;
  }

  EXPECT_NE(report.find("By equation (share of time stepping)"), std::string::npos);
  EXPECT_NE(report_row(report, "Assemble systems").find("4.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Linear solves").find("7.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Equation 1 (EP): Assembly").find("1.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Equation 1 (EP): Linear solve").find("5.000 s"), std::string::npos);
  EXPECT_NE(report_row(report, "Equation 2 (ST): Linear solve").find("2.000 s"), std::string::npos);

  const std::string label = "Equation 2 (ST): Assembly";
  const auto row = report_row(report, label);
  ASSERT_FALSE(row.empty());
  std::istringstream values(row.substr(2 + label.size()));
  double minimum = 0.0, mean = 0.0, maximum = 0.0;
  int slowest_rank = -1;
  std::string unit;
  ASSERT_TRUE(values >> minimum >> unit >> mean >> unit >> maximum >> unit >> slowest_rank);
  EXPECT_EQ(minimum, 3.0);
  EXPECT_EQ(mean, 3.0 + (size - 1) / 2.0);
  EXPECT_EQ(maximum, 3.0 + size - 1);
  EXPECT_EQ(slowest_rank, size - 1);
}

} // namespace

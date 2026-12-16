// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file test_fsils_commu.cpp
 * @brief Regression test for the sum of shared-node copies in FSILS (#842).
 *
 * Three processes share one node and contribute `1e16`, `-1e16` and `1`.
 * Summed in process order, every copy is exactly `1`. Adding the other copies
 * to the local one gave `(1 + 1e16) - 1e16 == 0` on the last process.
 *
 * The test is skipped unless it runs on three processes:
 * @code{.sh}
 * mpiexec -n 3 ./run_all_unit_tests --gtest_filter='FsilsCommu.*'
 * @endcode
 */

#include "commu.h"
#include "lhs.h"

#include <gtest/gtest.h>

namespace {

class MpiSession {
public:
  MpiSession()
  {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
      MPI_Init(nullptr, nullptr);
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

TEST(FsilsCommu, SharedNodeSumIsExactOnEveryProcess)
{
  static MpiSession mpi_session;
  int rank = 0;
  int size = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  if (size != 3) {
    GTEST_SKIP() << "Needs three processes.";
  }

  // Global node 0 is the only node of every process.
  fsi_linear_solver::FSILS_commuType commu;
  fsi_linear_solver::FSILS_lhsType lhs;
  Vector<int> gNodes{0};
  Vector<int> rowPtr{0, 1};
  Vector<int> colPtr{0};
  fsi_linear_solver::fsils_commu_create(commu, MPI_COMM_WORLD);
  fsi_linear_solver::fsils_lhs_create(lhs, commu, 1, 1, 1, gNodes, rowPtr, colPtr, 0);

  const double contribution[] = {1e16, -1e16, 1.0};

  Vector<double> scalar(1);
  scalar = contribution[rank];
  fsi_linear_solver::fsils_commus(lhs, scalar);
  EXPECT_EQ(scalar(0), 1.0) << "rank " << rank;

  const int dof = 3;
  Array<double> vector(dof, 1);
  vector = contribution[rank];
  fsi_linear_solver::fsils_commuv(lhs, dof, vector);
  for (int i = 0; i < dof; i++) {
    EXPECT_EQ(vector(i, 0), 1.0) << "rank " << rank << ", component " << i;
  }
}

} // namespace

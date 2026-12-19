// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file test_outward_normal_curved_face.cpp
 * @brief Tests that nn::gnnb returns the outward normal on a curved face.
 *
 * @par Setup
 * A mesh of one quadratic tetrahedron (TET10) whose face in the plane z = 0
 * is curved: the edge nodes of that face are moved to z < 0, out of the
 * element, which lies on the side z > 0. The element is thin and valid. On
 * the curved face the normal turns by up to 35 degrees, far enough for its
 * product with the vector from the opposite corner to the first face corner
 * to change sign, so that vector alone cannot tell which way is out.
 *
 * @test Elements/OutwardNormalOnCurvedFace.PointsOutOfElement checks that
 * the normal points to z < 0 at points all over the face, for both
 * orientations of the face nodes.
 *
 * @test Elements/OutwardNormalOnCurvedFace.IsUnchangedOnStraightFace checks
 * that on the same element with straight edges the normal is -z everywhere.
 *
 * @par Running the tests
 * @code{.sh}
 * ./run_all_unit_tests --gtest_filter='*OutwardNormalOnCurvedFace*'
 * @endcode
 */

#include "ComMod.h"
#include "SolutionStates.h"
#include "consts.h"
#include "nn.h"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using consts::ElementType;

// Height of the opposite corner above the face, its in-plane position, and
// how far the edge nodes of the face are moved out of the element.
constexpr double height = 0.2;
constexpr double apex_position = 0.4;
constexpr double bulge = 0.2;

// Edges of a quadratic tetrahedron in VTK node order: edge node 4 + k lies
// between the corners of edges[k].
constexpr std::array<std::array<int, 2>, 6> edges = {{{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}}};

// Points inside the face, in the reference coordinates of a triangle.
std::vector<std::array<double, 2>> face_points()
{
  std::vector<std::array<double, 2>> points;
  const int n = 8;
  for (int i = 1; i < n; i++) {
    for (int j = 1; i + j < n; j++) {
      points.push_back({static_cast<double>(i) / n, static_cast<double>(j) / n});
    }
  }
  return points;
}

class OutwardNormalOnCurvedFace : public testing::Test {
protected:
  /// Build the element, with the edge nodes of the face at z = -face_bulge,
  /// and its face z = 0 with the given node order.
  void build(const double face_bulge, const std::vector<int>& face_nodes)
  {
    const int nsd = 3;
    const int num_nodes = 10;
    com_mod.nsd = nsd;
    com_mod.mvMsh = false;

    const double corners[4][3] = {{0.0, 0.0, 0.0},
                                  {1.0, 0.0, 0.0},
                                  {0.0, 1.0, 0.0},
                                  {apex_position, apex_position, height}};

    com_mod.x.resize(nsd, num_nodes);
    for (int a = 0; a < 4; a++) {
      for (int i = 0; i < nsd; i++) {
        com_mod.x(i, a) = corners[a][i];
      }
    }
    for (int k = 0; k < 6; k++) {
      for (int i = 0; i < nsd; i++) {
        com_mod.x(i, 4 + k) = 0.5 * (corners[edges[k][0]][i] + corners[edges[k][1]][i]);
      }
      // The edges of face (0, 1, 2) are the first three
      if (k < 3) {
        com_mod.x(2, 4 + k) = -face_bulge;
      }
    }

    com_mod.msh.resize(1);
    auto& mesh = com_mod.msh[0];
    mesh.name = "mesh";
    mesh.lShl = false;
    mesh.eType = ElementType::TET10;
    mesh.eNoN = num_nodes;
    mesh.nEl = 1;
    mesh.IEN.resize(num_nodes, 1);
    for (int a = 0; a < num_nodes; a++) {
      mesh.IEN(a, 0) = a;
    }

    const int insd = 2;
    const auto points = face_points();
    face.name = "face";
    face.iM = 0;
    face.nEl = 1;
    face.eType = ElementType::TRI6;
    face.eNoN = 6;
    face.nG = static_cast<int>(points.size());
    face.gE.resize(1);
    face.gE(0) = 0;
    face.IEN.resize(face.eNoN, 1);
    for (int a = 0; a < face.eNoN; a++) {
      face.IEN(a, 0) = face_nodes[a];
    }

    face.xi.resize(insd, face.nG);
    for (int g = 0; g < face.nG; g++) {
      face.xi(0, g) = points[g][0];
      face.xi(1, g) = points[g][1];
    }
    face.N.resize(face.eNoN, face.nG);
    face.Nx.resize(insd, face.eNoN, face.nG);
    for (int g = 0; g < face.nG; g++) {
      nn::get_gnn(insd, face.eType, face.eNoN, g, face.xi, face.N, face.Nx);
    }
  }

  /// Area-weighted normal that nn::gnnb returns at point g, scaled to unit length.
  std::array<double, 3> unit_normal(const int g) const
  {
    const auto Nx = face.Nx.slice(g);
    const auto n = nn::gnnb(com_mod, face, 0, g, Nx, solutions);
    const double length = std::sqrt(n(0) * n(0) + n(1) * n(1) + n(2) * n(2));
    return {n(0) / length, n(1) / length, n(2) / length};
  }

  ComMod com_mod;
  faceType face;
  SolutionStates solutions;
};

TEST_F(OutwardNormalOnCurvedFace, PointsOutOfElement)
{
  // The face with its nodes in the two orientations.
  const std::vector<std::vector<int>> orders = {{0, 1, 2, 4, 5, 6}, {0, 2, 1, 6, 5, 4}};

  for (const auto& order : orders) {
    build(bulge, order);
    SCOPED_TRACE("face nodes " + std::to_string(order[0]) + " " + std::to_string(order[1]) + " " +
                 std::to_string(order[2]));

    double max_tilt = 0.0;
    for (int g = 0; g < face.nG; g++) {
      const auto n = unit_normal(g);
      EXPECT_LT(n[2], 0.0) << "point (" << face.xi(0, g) << ", " << face.xi(1, g) << ")";
      max_tilt = std::max(max_tilt, std::acos(std::min(1.0, -n[2])));
    }

    // The face is curved enough to matter.
    EXPECT_GT(max_tilt, 0.5);
  }
}

TEST_F(OutwardNormalOnCurvedFace, IsUnchangedOnStraightFace)
{
  build(0.0, {0, 1, 2, 4, 5, 6});

  for (int g = 0; g < face.nG; g++) {
    const auto n = unit_normal(g);
    EXPECT_NEAR(n[0], 0.0, 1.0e-14);
    EXPECT_NEAR(n[1], 0.0, 1.0e-14);
    EXPECT_NEAR(n[2], -1.0, 1.0e-14);
  }
}

} // namespace

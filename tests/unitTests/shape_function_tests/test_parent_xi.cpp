// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/// @file test_parent_xi.cpp
/// @brief Tests for nn::get_parent_xi, the reference coordinates of the Gauss
/// points of a face element within its parent element.
///
/// eq_assem::b_neu_folw_p evaluates the shape functions of the parent element
/// and their derivatives at these coordinates to assemble a follower pressure
/// load. The tests build one parent element with one face element, for every
/// face of every element type and in both orientations of the face nodes, and
/// check that the parent shape functions at the returned coordinates are the
/// face shape functions on the face nodes and zero on the other nodes. That
/// holds only at the points of the face where the face shape functions are
/// evaluated, so it ties the coordinates to the face shape functions and to the
/// solver node orderings of both elements.

#include "gtest/gtest.h"

#include "ComMod.h"
#include "FE/Common/FEException.h"
#include "consts.h"
#include "nn.h"

#include <cmath>
#include <string>
#include <utility>
#include <vector>

using namespace consts;

namespace {

struct FaceCase {
  ElementType eType;
  int nsd;
  int eNoN;
  ElementType face_eType;
  int face_eNoN;
  int num_corners;
  std::vector<std::vector<int>> faces;
  const char* name;
};

/// @brief Element types, and their faces in the node ordering of the face
/// element type (VTK ordering: corners, then edge nodes). The face center node
/// of a HEX27 face is added by add_face_center_nodes.
const std::vector<FaceCase> face_cases = {
  {ElementType::TRI3, 2, 3, ElementType::LIN1, 2, 2,
   {{0, 1}, {1, 2}, {2, 0}}, "TRI3"},
  {ElementType::TRI6, 2, 6, ElementType::LIN2, 3, 2,
   {{0, 1, 3}, {1, 2, 4}, {2, 0, 5}}, "TRI6"},
  {ElementType::QUD4, 2, 4, ElementType::LIN1, 2, 2,
   {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, "QUD4"},
  {ElementType::QUD8, 2, 8, ElementType::LIN2, 3, 2,
   {{0, 1, 4}, {1, 2, 5}, {2, 3, 6}, {3, 0, 7}}, "QUD8"},
  {ElementType::QUD9, 2, 9, ElementType::LIN2, 3, 2,
   {{0, 1, 4}, {1, 2, 5}, {2, 3, 6}, {3, 0, 7}}, "QUD9"},
  {ElementType::TET4, 3, 4, ElementType::TRI3, 3, 3,
   {{0, 1, 2}, {0, 1, 3}, {1, 2, 3}, {0, 2, 3}}, "TET4"},
  {ElementType::TET10, 3, 10, ElementType::TRI6, 6, 3,
   {{0, 1, 2, 4, 5, 6}, {0, 1, 3, 4, 8, 7}, {1, 2, 3, 5, 9, 8}, {0, 2, 3, 6, 9, 7}}, "TET10"},
  {ElementType::HEX8, 3, 8, ElementType::QUD4, 4, 4,
   {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}}, "HEX8"},
  {ElementType::HEX20, 3, 20, ElementType::QUD8, 8, 4,
   {{0, 1, 2, 3, 8, 9, 10, 11}, {4, 5, 6, 7, 12, 13, 14, 15}, {0, 1, 5, 4, 8, 17, 12, 16},
    {1, 2, 6, 5, 9, 18, 13, 17}, {2, 3, 7, 6, 10, 19, 14, 18}, {3, 0, 4, 7, 11, 16, 15, 19}}, "HEX20"},
  {ElementType::HEX27, 3, 27, ElementType::QUD9, 9, 4,
   {{0, 1, 2, 3, 8, 9, 10, 11}, {4, 5, 6, 7, 12, 13, 14, 15}, {0, 1, 5, 4, 8, 17, 12, 16},
    {1, 2, 6, 5, 9, 18, 13, 17}, {2, 3, 7, 6, 10, 19, 14, 18}, {3, 0, 4, 7, 11, 16, 15, 19}}, "HEX27"},
};

/// @brief Append to each face of a HEX27 the node at the center of the face:
/// the node whose reference coordinates are the average of the face corners.
void add_face_center_nodes(const FaceCase& elem, std::vector<std::vector<int>>& faces)
{
  Array<double> xiN(elem.nsd, elem.eNoN);
  nn::get_nodal_xi(elem.nsd, elem.eType, elem.eNoN, xiN);

  for (auto& face : faces) {
    std::vector<double> center(elem.nsd, 0.0);
    for (int c = 0; c < elem.num_corners; c++) {
      for (int i = 0; i < elem.nsd; i++) {
        center[i] += xiN(i, face[c]) / elem.num_corners;
      }
    }

    int center_node = -1;
    for (int b = 0; b < elem.eNoN; b++) {
      double distance = 0.0;
      for (int i = 0; i < elem.nsd; i++) {
        distance += std::fabs(xiN(i, b) - center[i]);
      }
      if (distance < 1.0e-12) {
        center_node = b;
      }
    }

    ASSERT_GE(center_node, 0) << elem.name << ": no node at the center of a face";
    face.push_back(center_node);
  }
}

/// @brief The same face with its nodes in the opposite orientation. The
/// corners are reversed, keeping the first one, and the edge nodes follow
/// their edges; a face center node stays last.
std::vector<int> reversed(const std::vector<int>& face, const int num_corners)
{
  std::vector<int> result(face);

  if (num_corners == 2) {
    std::swap(result[0], result[1]);
    return result;
  }

  for (int j = 1; j < num_corners; j++) {
    result[j] = face[num_corners - j];
  }

  // Edge node j lies between corners j and j+1.
  if (static_cast<int>(face.size()) >= 2 * num_corners) {
    for (int j = 0; j < num_corners; j++) {
      result[num_corners + j] = face[num_corners + (num_corners - 1 - j)];
    }
  }

  return result;
}

/// @brief Three points inside the reference element of a face, where the face
/// shape functions are evaluated in place of its Gauss points: a line spans
/// [-1,1], a triangle the unit triangle and a quadrilateral [-1,1]^2.
Array<double> face_points(const int num_corners, const int insd)
{
  Array<double> xi(insd, 3);

  if (insd == 1) {
    xi(0, 0) = -0.6;
    xi(0, 1) = 0.1;
    xi(0, 2) = 0.8;
  } else if (num_corners == 3) {
    xi(0, 0) = 1.0 / 3.0; xi(1, 0) = 1.0 / 3.0;
    xi(0, 1) = 0.6;       xi(1, 1) = 0.2;
    xi(0, 2) = 0.1;       xi(1, 2) = 0.7;
  } else {
    xi(0, 0) = -0.5; xi(1, 0) = -0.3;
    xi(0, 1) = 0.2;  xi(1, 1) = 0.7;
    xi(0, 2) = 0.9;  xi(1, 2) = -0.8;
  }

  return xi;
}

/// @brief One parent element whose nodes are numbered 0 to eNoN-1, and one
/// face element on it, with the face shape functions at the points of
/// face_points.
struct ParentAndFace {
  ParentAndFace(const FaceCase& elem, const std::vector<int>& face_nodes)
  {
    com_mod.nsd = elem.nsd;
    com_mod.msh.resize(1);

    auto& mesh = com_mod.msh[0];
    mesh.name = "mesh";
    mesh.eType = elem.eType;
    mesh.eNoN = elem.eNoN;
    mesh.nEl = 1;
    mesh.IEN.resize(elem.eNoN, 1);
    for (int a = 0; a < elem.eNoN; a++) {
      mesh.IEN(a, 0) = a;
    }

    const int insd = elem.nsd - 1;
    face.name = "face";
    face.iM = 0;
    face.nEl = 1;
    face.eType = elem.face_eType;
    face.eNoN = elem.face_eNoN;
    face.gE.resize(1);
    face.gE(0) = 0;
    face.IEN.resize(face.eNoN, 1);
    for (int a = 0; a < face.eNoN; a++) {
      face.IEN(a, 0) = face_nodes[a];
    }

    face.xi = face_points(elem.num_corners, insd);
    face.nG = face.xi.ncols();
    face.N.resize(face.eNoN, face.nG);
    face.Nx.resize(insd, face.eNoN, face.nG);
    for (int g = 0; g < face.nG; g++) {
      nn::get_gnn(insd, face.eType, face.eNoN, g, face.xi, face.N, face.Nx);
    }
  }

  ComMod com_mod;
  faceType face;
};

/// @brief Check that the parent shape functions at the coordinates
/// nn::get_parent_xi returns are the face shape functions on the face nodes
/// and zero on the other nodes of the parent element.
void expect_face_shape_functions(const FaceCase& elem, const std::vector<int>& face_nodes)
{
  ParentAndFace setup(elem, face_nodes);
  const auto& face = setup.face;

  const auto xi = nn::get_parent_xi(setup.com_mod, face, 0);
  ASSERT_EQ(xi.nrows(), elem.nsd);
  ASSERT_EQ(xi.ncols(), face.nG);

  for (int g = 0; g < face.nG; g++) {
    auto xi_g = xi.col(g);
    Vector<double> N(elem.eNoN);
    Array<double> Nxi(elem.nsd, elem.eNoN);
    nn::get_gnn(elem.nsd, elem.eType, elem.eNoN, xi_g, N, Nxi);

    for (int b = 0; b < elem.eNoN; b++) {
      double expected = 0.0;
      for (int a = 0; a < face.eNoN; a++) {
        if (face_nodes[a] == b) {
          expected = face.N(a, g);
        }
      }
      EXPECT_NEAR(N(b), expected, 1.0e-12) << "point " << g << ", parent node " << b;
    }
  }
}

TEST(ParentXi, ParentShapeFunctionsAreFaceShapeFunctionsOnTheFace)
{
  for (const auto& elem : face_cases) {
    auto faces = elem.faces;
    if (elem.eType == ElementType::HEX27) {
      add_face_center_nodes(elem, faces);
    }

    for (std::size_t f = 0; f < faces.size(); f++) {
      SCOPED_TRACE(std::string(elem.name) + ", face " + std::to_string(f));
      expect_face_shape_functions(elem, faces[f]);

      SCOPED_TRACE("reversed");
      expect_face_shape_functions(elem, reversed(faces[f], elem.num_corners));
    }
  }
}

/// @brief A face node that is not a node of the parent element, as in a face
/// file whose element IDs do not match the volume mesh, is an error.
TEST(ParentXi, RejectsFaceNodeNotInParentElement)
{
  const auto& tet4 = face_cases[5];
  ASSERT_EQ(tet4.eType, ElementType::TET4);

  ParentAndFace setup(tet4, {0, 1, 2});
  setup.face.IEN(2, 0) = 7;

  EXPECT_THROW(nn::get_parent_xi(setup.com_mod, setup.face, 0), svmp::FE::InvalidArgumentException);
}

} // namespace

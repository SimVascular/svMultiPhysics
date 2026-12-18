// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

namespace precond {

void pos_mul(const Array<int>& rowPtr, const Vector<int>& colPtr, const int nNo, const int nnz, const int dof, Array<double>& Val, const Array<double>& W);

/// @brief Apply the same diagonal scaling to rows and columns.
///
/// @param[in,out] lhs Distributed system and faces. Stores the scaled coupling vectors.
/// @param[in] rowPtr First and last block indices of each row.
/// @param[in] colPtr Column index of each block.
/// @param[in] diagPtr Diagonal block index of each row.
/// @param[in] dof Unknowns per node.
/// @param[in,out] Val Sparse matrix scaled on both sides by W.
/// @param[in,out] R Right-hand side scaled by W.
/// @param[out] W Diagonal weights, zero on Dirichlet components.
void precond_diag(fsi_linear_solver::FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr, const Vector<int>& diagPtr,
    const int dof, Array<double>& Val, Array<double>& R, Array<double>& W);

/// @brief Enforce Dirichlet constraints and scale rows and columns independently.
///
/// @param[in,out] lhs Distributed system and faces. Stores the scaled coupling vectors.
/// @param[in] rowPtr First and last block indices of each row.
/// @param[in] colPtr Column index of each block.
/// @param[in] diagPtr Diagonal block index of each row.
/// @param[in] dof Unknowns per node.
/// @param[in,out] Val Sparse matrix scaled on the left by W1 and right by W2.
/// @param[in,out] R Right-hand side scaled by W1 after applying constraints.
/// @param[out] W1 Accumulated row weights.
/// @param[out] W2 Accumulated column weights used to recover the solution.
void precond_rcs(fsi_linear_solver::FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr,
    const Vector<int>& diagPtr, const int dof, Array<double>& Val, Array<double>& R, Array<double>& W1, Array<double>& W2);

/// @brief Scale each coupled Neumann term consistently with the sparse matrix.
///
/// @param[in,out] lhs Stores the scaled vectors on each coupled face.
/// @param[in] dof Unknowns per node in the system.
/// @param[in] row_scaling Weights for the unit pressure load.
/// @param[in] column_scaling Weights for the flow rate derivative, including cap nodes.
void scale_coupled_faces(fsi_linear_solver::FSILS_lhsType& lhs, const int dof,
    const Array<double>& row_scaling, const Array<double>& column_scaling);

void pre_mul(const Array<int>& rowPtr, const int nNo, const int nnz, const int dof, Array<double>& Val, const Array<double>& W);

void scale_zero_diagonal_pressure(const fsi_linear_solver::FSILS_lhsType& lhs, const int dof, const Array<double>& Val,
    const Array<double>& diag, Array<double>& W);

};

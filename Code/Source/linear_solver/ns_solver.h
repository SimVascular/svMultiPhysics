// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

namespace ns_solver {

void depart(fsi_linear_solver::FSILS_lhsType& lhs, const int nsd, const int dof, const int nnz, 
    const Array<double>& Val, Array<double>& Gt, Array<double>& mK, Array<double>& mG, Array<double>& mD, Vector<double>& mL);

/// @brief Solve the velocity-pressure system with coupled Neumann terms in the momentum block.
///
/// @param[in,out] lhs Sparse matrix layout, communicator and face data. Stores face norms.
/// @param[in,out] ls Solver settings, workspace and convergence statistics.
/// @param[in] dof Velocity components plus one pressure unknown per node.
/// @param[in] Val Scaled sparse blocks `[K G]` and `[D L]` in block row order.
/// @param[in,out] Ri Right-hand side replaced by velocity and pressure (`dof x lhs.nNo`).
/// @param[in] symmetric_scaling Equal row and column scaling enables coupled-face
///   preconditioning in momentum GMRES and Schur CG.
void ns_solver(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_lsType& ls, const int dof, const Array<double>& Val, Array<double>& Ri, const bool symmetric_scaling);


};

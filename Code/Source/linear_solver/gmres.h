// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

namespace gmres {

/// @brief Solve the momentum system with GMRES, including coupled Neumann terms.
///
/// @param[in] lhs Sparse matrix layout, communicator and coupled faces.
/// @param[in,out] ls GMRES settings, workspace and convergence statistics.
/// @param[in] dof Velocity components per node.
/// @param[in] Val Scaled sparse momentum block.
/// @param[in] R Momentum right-hand side.
/// @param[out] X Velocity solution.
/// @param[in] precondition_faces Apply the face preconditioner to residuals
///   and matrix products. The products always include the coupled terms.
void gmres(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_subLsType& ls, const int dof,
    const Array<double>& Val, const Array<double>& R, Array<double>& X, const bool precondition_faces);

void gmres_s(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_subLsType& ls, const int dof,
    const Vector<double>& Val, Vector<double>& R);

/// @brief Solve the vector system with GMRES, including coupled Neumann terms.
///
/// @param[in,out] lhs Sparse matrix layout, communicator and face data. Stores face norms.
/// @param[in,out] ls GMRES settings, workspace and convergence statistics.
/// @param[in] dof Unknowns per node.
/// @param[in] Val Scaled sparse matrix.
/// @param[in,out] R Right-hand side on entry, solution on return.
void gmres_v(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_subLsType& ls, const int dof,
    const Array<double>& Val, Array<double>& R);

};

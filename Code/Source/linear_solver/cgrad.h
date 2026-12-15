// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

namespace cgrad {

using namespace fsi_linear_solver;

void cgrad_v(FSILS_lhsType& lhs, FSILS_subLsType& ls, const int dof, const Array<double>& K, Array<double>& R);

void cgrad_s(FSILS_lhsType& lhs, FSILS_subLsType& ls, const Vector<double>& K, Vector<double>& R);

/// @brief Solve the approximate pressure Schur system `(L - D M G) p = R` by CG.
///
/// @param[in] lhs Sparse matrix layout, communicator and coupled faces.
/// @param[in,out] ls CG settings and convergence statistics.
/// @param[in] dof Velocity components per node.
/// @param[in] D Negative transpose of G supplied by the NS solver.
/// @param[in] G Pressure gradient block.
/// @param[in] L Pressure block.
/// @param[in,out] R Right-hand side on entry, pressure solution on return.
/// @param[in] symmetric_scaling With equal row and column scaling, M applies
///   the coupled-face preconditioner. With RCS, M is the identity.
void schur(FSILS_lhsType& lhs, FSILS_subLsType& ls, const int dof, const Array<double>& D,
    const Array<double>& G, const Vector<double>& L, Vector<double>& R, const bool symmetric_scaling);

};

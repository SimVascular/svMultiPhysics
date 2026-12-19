// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

namespace bicgs {

/// @brief Solve the vector system with BiCGStab, including coupled Neumann terms.
///
/// @param[in] lhs Sparse matrix layout, communicator and coupled faces.
/// @param[in,out] ls BiCGStab settings and convergence statistics.
/// @param[in] dof Unknowns per node.
/// @param[in] K Scaled sparse matrix.
/// @param[in,out] R Right-hand side on entry, solution on return.
void bicgsv(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_subLsType& ls, const int dof,
    const Array<double>& K, Array<double>& R);

void bicgss(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_subLsType& ls, const Vector<double>& K, Vector<double>& R);

};

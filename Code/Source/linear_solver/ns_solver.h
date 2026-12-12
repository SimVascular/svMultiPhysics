// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

namespace ns_solver {

void depart(fsi_linear_solver::FSILS_lhsType& lhs, const int nsd, const int dof, const int nnz, 
    const Array<double>& Val, Array<double>& Gt, Array<int>& GtRow, Vector<int>& GtCol, Array<double>& mK, Array<double>& mG, Array<double>& mD, Vector<double>& mL);

void ns_solver(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_lsType& ls, const int dof, const Array<double>& Val, Array<double>& Ri);


};

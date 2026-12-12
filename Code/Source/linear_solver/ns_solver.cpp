// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

// This routine is mainley intended for solving incompressible NS or
// FSI equations with a form of AU=R, in which A = [K D;-G L] and
// G = -D^t

#include "ns_solver.h"

#include "fsils_api.hpp"
#include "fils_struct.hpp"

#include "add_bc_mul.h"
#include "cgrad.h"
#include "dot.h"
#include "gmres.h"
#include "norm.h"
#include "spar_mul.h"

#include "Array3.h"

#include <Eigen/QR>
#include <math.h>

namespace ns_solver {

/// @brief Store sections of the 'Val' into separate arrays: 'Gt', 'mK', etc.
///
/// Modifies: no globals
//
void depart(fsi_linear_solver::FSILS_lhsType& lhs, const int nsd, const int dof, const int nnz, 
    const Array<double>& Val, Array<double>& Gt, Array<int>& GtRow, Vector<int>& GtCol, Array<double>& mK, Array<double>& mG, Array<double>& mD, Vector<double>& mL)
{
  for (int i = 0; i < nnz; i++) {
    for (int a = 0; a < nsd; a++) {
      for (int b = 0; b < nsd; b++) {
        mK(a*nsd+b,i) = Val(a*dof+b,i);
      }
      mG(a,i) = Val(a*dof+nsd,i);
      mD(a,i) = Val(nsd*dof+a,i);
    }
    mL(i) = Val(nsd*dof+nsd,i);
  }

  // Gt = -G^T, so entry i takes the G block of its transposed entry. Exactly zero
  // blocks (e.g. Dirichlet columns) are omitted; GtRow and GtCol index the rest in
  // the column order of lhs, so the Schur product sums in the same order.
  int k = 0;
  for (int a = 0; a < lhs.nNo; a++) {
    GtRow(0,a) = k;
    for (int i = lhs.rowPtr(0,a); i <= lhs.rowPtr(1,a); i++) {
      int j = lhs.transPtr(i);
      bool zero = true;
      for (int m = 0; m < nsd; m++) {
        Gt(m,k) = j < 0 ? 0.0 : -mG(m,j);
        zero = zero && Gt(m,k) == 0.0;
      }
      if (!zero) {
        GtCol(k++) = lhs.colPtr(i);
      }
    }
    GtRow(1,a) = k - 1;
  }
}

/// @brief This routine is mainley intended for solving incompressible NS or
/// FSI equations with a form of AU=R, in which A = [K D;-G L] and
/// G = -D^t
///
/// Ri (dof, lhs.nNo )
//
void ns_solver(fsi_linear_solver::FSILS_lhsType& lhs, fsi_linear_solver::FSILS_lsType& ls, const int dof, const Array<double>& Val, Array<double>& Ri)
{
  using namespace consts;
  using namespace fsi_linear_solver;

  #define n_debug_ns_solver
  #ifdef debug_ns_solver
  DebugMsg dmsg(__func__,  lhs.commu.task);
  dmsg.banner();
  double time = fsi_linear_solver::fsils_cpu_t();
  #endif

  const int nNo = lhs.nNo;
  const int nnz = lhs.nnz;
  const int mynNo = lhs.mynNo;
  const int nsd = dof - 1;
  const int iB = ls.RI.mItr;
  const int nB = 2*iB;

  #ifdef debug_ns_solver
  dmsg << "dof: " << dof;
  dmsg << "nsd: " << nsd;
  dmsg << "nNo: " << nNo;
  dmsg << "nnz: " << nnz;
  dmsg << "mynNo: " << mynNo;
  dmsg << "iB: " << iB;
  dmsg << "nB: " << nB;
  Ri.write(msg_prefix+"Ri");
  #endif

  Vector<double> Rc(nNo), Rci(nNo), tmp(nB*nB+nB), tmpG(nB*nB+nB), B(nB), xB(nB), oldxB(nB); 
  Array<double> Rm(nsd,nNo), Rmi(nsd,nNo), A(nB,nB);

  for (int i = 0; i < nsd; i++) {
    for (int j = 0; j < Ri.ncols(); j++) {
      Rmi(i,j) = Ri(i,j);
    }
  }

  for (int i = 0; i < Ri.ncols(); i++) {
    Rci(i) = Ri(dof-1,i);
  }

  Rm = Rmi;
  Rc = Rci;

  double eps = sqrt(pow(norm::fsi_ls_normv(nsd,mynNo,lhs.commu,Rm),2.0) + 
                    pow(norm::fsi_ls_norms(mynNo,lhs.commu,Rc),2.0));

  #ifdef debug_ns_solver
  dmsg << "eps (Rm/Rc): " << eps;
  #endif

  ls.RI.iNorm = eps;
  ls.RI.fNorm = eps*eps;

  // Calling duration 
  ls.CG.callD = 0.0; 
  ls.GM.callD = 0.0;
  ls.RI.callD = fsi_linear_solver::fsils_cpu_t(); 

  ls.CG.itr   = 0;
  ls.GM.itr   = 0;
  ls.RI.itr   = 0;
  ls.RI.dB    = 0.0;
  ls.RI.success = false;
  eps = std::max(ls.RI.absTol, ls.RI.relTol*eps);
  const bool finite_norm = std::isfinite(ls.RI.iNorm);
  if (!finite_norm || ls.RI.iNorm <= eps) {
    Ri = 0.0;
    ls.RI.success = finite_norm;
    ls.Resc = finite_norm && ls.RI.fNorm > 0.0 ? static_cast<int>(100.0 *
        pow(norm::fsi_ls_norms(mynNo, lhs.commu, Rc), 2.0) / ls.RI.fNorm) : 0;
    ls.Resm = finite_norm && ls.RI.fNorm > 0.0 ? 100 - ls.Resc : 0;
    ls.RI.fNorm = ls.RI.iNorm;
    ls.RI.callD = fsi_linear_solver::fsils_cpu_t() - ls.RI.callD;
    return;
  }
  #ifdef debug_ns_solver
  dmsg << "eps: " << eps;
  dmsg << "ls.RI.iNorm: " << ls.RI.iNorm;
  dmsg << "ls.RI.fNorm: " << ls.RI.fNorm;
  #endif

  // The work arrays are kept in 'ls' and reallocated only when their shape
  // changes. Entries are written before they are read, so they are not zeroed.
  auto &Gt = ls.Gt, &mK = ls.mK, &mG = ls.mG, &mD = ls.mD, &P = ls.P, &MP = ls.MP;
  auto &mL = ls.mL;
  auto &U = ls.U, &MU = ls.MU;

  if (mK.nrows() != nsd*nsd || mK.ncols() != nnz || U.ncols() != nNo || U.nslices() != iB) {
    Gt.resize(nsd,nnz);
    ls.GtRow.resize(2,nNo);
    ls.GtCol.resize(nnz);
    mK.resize(nsd*nsd,nnz);
    mG.resize(nsd,nnz);
    mD.resize(nsd,nnz);
    mL.resize(nnz);
    P.resize(nNo,iB,false);
    MP.resize(nNo,nB,false);
    U.resize(nsd,nNo,iB,false);
    MU.resize(nsd,nNo,nB,false);
  }

  // Store sections of the 'Val' array into separate arrays: 'Gt', 'mK', etc.
  //
  // Modfies: Gt, mK, mG, mD, and mL.
  //
  depart(lhs, nsd, dof, nnz, Val, Gt, ls.GtRow, ls.GtCol, mK, mG, mD, mL);

  // Computes lhs.face[].nS for each face.
  //
  add_bc_mul::compute_coupled_face_norms(lhs, nsd);

  for (int faIn = 0; faIn < lhs.nFaces; faIn++) {
    auto& face = lhs.face[faIn];
    #ifdef debug_ns_solver
    dmsg << "faIn: " << faIn << "  face.nS: " << face.nS;
    #endif
   }

  #ifdef debug_ns_solver
  dmsg << "Loop i on ls.RI.mItr ... ";
  #endif
  // Note: iB and iBB appear to index into arrays.
  //
  for (int i = 0; i < ls.RI.mItr; i++) {
  //for (int i = 0; i < 1; i++) {
    #ifdef debug_ns_solver
    auto istr = "_" + std::to_string(i+1);
    dmsg << "---------- i " << i+1 << " ----------";
    #endif
   
    int iB = 2*i;
    int iBB = 2*i + 1;
    ls.RI.dB = ls.RI.fNorm;
    #ifdef debug_ns_solver
    dmsg << "iB: " << iB;
    dmsg << "iBB: " << iBB;
    dmsg << "ls.RI.fNorm: " << ls.RI.fNorm;
    #endif

    // Solve for U = inv(mK) * Rm
    //
    auto U_slice = U.rslice(i);
    gmres::gmres(lhs, ls.GM, nsd, mK, Rm, U_slice);

    // P = D*U
    //
    auto P_col = P.rcol(i);
    spar_mul::fsils_spar_mul_vs(lhs, lhs.rowPtr, lhs.colPtr, nsd, mD, U.rslice(i), P_col);
    //P.set_col(i, P_col);

    // P = Rc - P
    //
    P.set_col(i, Rc - P_col);

    // P = [L + G^t*G]^-1*P
    //
    P_col = P.rcol(i);
    cgrad::schur(lhs, ls.CG, nsd, Gt, ls.GtRow, ls.GtCol, mG, mL, P_col);
    //P.set_col(i, P_col);

    // MU1 = G*P
    //
    #ifdef debug_ns_solver
    dmsg << "i: " << i+1;
    dmsg << "iB: " << iB+1;
    #endif
    P_col = P.rcol(i);
    auto MU_iB = MU.rslice(iB);
    spar_mul::fsils_spar_mul_sv(lhs, lhs.rowPtr, lhs.colPtr, nsd, mG, P_col, MU_iB);
    //MU.set_slice(iB, MU_iB); 

    // MU2 = Rm - G*P
    //
    MU.set_slice(iBB, Rm - MU_iB);

    // U = inv(K) * [Rm - G*P]
    //
    lhs.debug_active = true;
    auto U_i = U.rslice(i);
    gmres::gmres(lhs, ls.GM, nsd, mK, MU.slice(iBB), U_i);
    //U.set_slice(i, U_i);

    // MU2 = K*U
    //
    auto MU_iBB = MU.rslice(iBB);
    spar_mul::fsils_spar_mul_vv(lhs, lhs.rowPtr, lhs.colPtr, nsd, mK, U.rslice(i), MU_iBB);
    //MU.set_slice(iBB, MU_iBB);

    add_bc_mul::add_bc_mul(lhs, BcopType::BCOP_TYPE_ADD, U.rslice(i), MU_iBB);
    //MU.set_slice(iBB, MU_iBB);

    // MP1 = L*P
    //
    auto MP_iB = MP.rcol(iB);
    spar_mul::fsils_spar_mul_ss(lhs, lhs.rowPtr, lhs.colPtr, mL, P.rcol(i), MP_iB);
    //MP.set_col(iB, MP_iB);

    // MP2 = D*U
    auto MP_iBB = MP.rcol(iBB);
    spar_mul::fsils_spar_mul_vs(lhs, lhs.rowPtr, lhs.colPtr, nsd, mD, U.rslice(i), MP_iBB);
    //MP.set_col(iBB, MP_iBB);

    int c = 0;

    for (int k = iB; k <= iBB; k++) {
      for (int j = 0; j <= k; j++) {
        tmp(c) = dot::fsils_nc_dot_v(nsd, mynNo, MU.slice(j), MU.slice(k))  +  
                 dot::fsils_nc_dot_s(mynNo, MP.col(j), MP.col(k));
        c = c + 1;
      }

      tmp(c) = dot::fsils_nc_dot_v(nsd, mynNo, MU.slice(k), Rmi)  +  
               dot::fsils_nc_dot_s(mynNo, MP.col(k), Rci);
      c = c + 1;
    }

    if (lhs.commu.nTasks > 1) {
      MPI_Allreduce(tmp.data(), tmpG.data(), c, cm_mod::mpreal, MPI_SUM, lhs.commu.comm);
      tmp = tmpG;
    }

    // Assemble the Gram matrix of the velocity and pressure direction images.
    //
    c = 0;

    for (int k = iB; k <= iBB; k++) {
      for (int j = 0; j <= k; j++) {
        A(j,k) = tmp(c);
        A(k,j) = tmp(c);
        c = c + 1;
      }

      B(k) = tmp(c);
      c  = c + 1;
    }

    // Inner solves can return zero or dependent directions even for an
    // invertible flow operator. Solve this small projection with rank-revealing
    // QR, scaling each direction so its magnitude does not determine its rank.
    const int size = iBB + 1;
    Eigen::MatrixXd projection(size, size);
    Eigen::VectorXd scale(size), projected_rhs(size);
    for (int j = 0; j < size; ++j) {
      scale(j) = A(j,j) == 0.0 ? 1.0 : sqrt(A(j,j));
      projected_rhs(j) = B(j) / scale(j);
    }
    for (int k = 0; k < size; ++k) {
      for (int j = 0; j < size; ++j) projection(j,k) = A(j,k) / scale(j) / scale(k);
    }
    if (!projection.allFinite() || !projected_rhs.allFinite()) break;
    const Eigen::VectorXd coefficients = projection.completeOrthogonalDecomposition()
        .solve(projected_rhs).cwiseQuotient(scale);
    if (!coefficients.allFinite()) break;
    oldxB = xB;
    for (int j = 0; j < size; ++j) xB(j) = coefficients(j);

    Rm = Rmi - xB(0)*MU.slice(0);
    Rc = Rci - xB(0)*MP.col(0);

    for (int j = 1; j <= iBB; j++) {
      Rm = Rm - xB(j)*MU.slice(j);
      Rc = Rc - xB(j)*MP.col(j);
    }

    // Avoid cancellation in ||r0||^2 - xB.B, and retain the best correction
    // if the projection cannot make progress. Rank loss alone is not failure.
    const double residual2 = pow(norm::fsi_ls_normv(nsd, mynNo, lhs.commu, Rm), 2.0)
                           + pow(norm::fsi_ls_norms(mynNo, lhs.commu, Rc), 2.0);
    if (!std::isfinite(residual2) || residual2 >= ls.RI.fNorm) {
      xB = oldxB;
      break;
    }
    ls.RI.fNorm = residual2;
    // Only accepted projections contribute to the returned correction.
    ls.RI.itr = i + 1;
    if (ls.RI.fNorm <= eps*eps) {
      ls.RI.success = true;
      break;
    }

  } // for i = 0; i < ls.RI.mItr

  Rc = Rci;
  for (int j = 0; j < 2*ls.RI.itr; ++j) {
    Rc = Rc - xB(j)*MP.col(j);
  }

  ls.Resc = ls.RI.fNorm > 0.0 ? static_cast<int>(100.0 *
      pow(norm::fsi_ls_norms(mynNo, lhs.commu, Rc),2.0) / ls.RI.fNorm) : 0;
  ls.Resm = ls.RI.fNorm > 0.0 ? 100 - ls.Resc : 0;

  #ifdef debug_ns_solver
  dmsg << "ls.Resc: " << ls.Resc;
  dmsg << "ls.Resm: " << ls.Resm;
  dmsg << "ls.RI.itr: " << ls.RI.itr;
  #endif

  Rmi = 0.0;
  Rci = 0.0;

  for (int i = 0; i < ls.RI.itr; i++) {
    int iB = 2*i;
    int iBB = 2*i + 1;
    Rmi = Rmi + xB(iBB) * U.slice(i);
    Rci = Rci + xB(iB) * P.col(i);
  }

  // Set Calling duration.
  ls.RI.callD = fsi_linear_solver::fsils_cpu_t() - ls.RI.callD;

  ls.RI.dB = ls.RI.fNorm > 0.0 && ls.RI.dB > 0.0
      ? 5.0 * log(ls.RI.fNorm / ls.RI.dB) : 0.0;

  ls.RI.fNorm = sqrt(ls.RI.fNorm);
  #ifdef debug_ns_solver
  dmsg << "ls.RI.callD: " << ls.RI.callD;
  dmsg << "ls.RI.dB: " << ls.RI.dB;
  dmsg << "ls.RI.fNorm: " << ls.RI.fNorm;
  #endif

  for (int i = 0; i < nsd; i++) {
    for (int j = 0; j < Rmi.ncols(); j++) {
      Ri(i, j) = Rmi(i, j);
    }
  }

  Ri.set_row(dof-1, Rci);

  if (lhs.commu.masF) {
    //CALL LOGFILE
  }

  #ifdef debug_ns_solver
  double exec_time = fsi_linear_solver::fsils_cpu_t() - time;
  dmsg << "Execution time: " << exec_time;
  dmsg << "Done";
  #endif
}

};


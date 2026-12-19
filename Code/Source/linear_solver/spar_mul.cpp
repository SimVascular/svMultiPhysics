// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

//--------------------------------------------------------------------
// Product of a sparse matrix and a vector. The matrix might be
// vector in neither, one or both dimensions.
//--------------------------------------------------------------------
//
// Reproduces code in SPARMUL.f.

#include "spar_mul.h"

#include "fsils_api.hpp"

#include <memory>
#include <stdexcept>

namespace spar_mul {

/// @brief Reproduces 'SUBROUTINE FSILS_SPARMULSS(lhs, rowPtr, colPtr, K, U, KU)'
//
void fsils_spar_mul_ss(FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr, 
    const Vector<double>& K, const Vector<double>& U, Vector<double>& KU)
{
  int nNo = lhs.nNo;
  KU = 0.0;

  for (int i = 0; i < nNo; i++) {
    for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
      KU(i) = KU(i) + K(j) * U(colPtr(j));
    } 
  }

  fsils_commus(lhs, KU);
}

/// @brief Reproduces 'SUBROUTINE FSILS_SPARMULSV(lhs, rowPtr, colPtr, dof, K, U, KU)'. 
//
void fsils_spar_mul_sv(FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr, 
    const int dof, const Array<double>& K, const Vector<double>& U, Array<double>& KU)
{
  int nNo = lhs.nNo;
  KU = 0.0;

  switch (dof) {

    case 1:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          KU(0,i) = KU(0,i) + K(0,j)*U(colPtr(j));
        }
      }
    break; 

    case 2: {
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(0,i) = KU(0,i) + K(0,j)*U(col);
          KU(1,i) = KU(1,i) + K(1,j)*U(col);
        }
      }

    } break; 

    case 3: {
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(0,i) += K(0,j) * U(col);
          KU(1,i) += K(1,j) * U(col);
          KU(2,i) += K(2,j) * U(col);
        }
      }
    } break; 

    case 4:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(0,i) = KU(0,i) + K(0,j)*U(col);
          KU(1,i) = KU(1,i) + K(1,j)*U(col);
          KU(2,i) = KU(2,i) + K(2,j)*U(col);
          KU(3,i) = KU(3,i) + K(3,j)*U(col);
        }
      }
    break; 

    default: 
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          for (int m = 0; m < KU.nrows(); m++) {
            KU(m,i) = KU(m,i) + K(m,j) * U(col);
          }
        }
      }
  } 

  fsils_commuv(lhs, dof, KU);
}

/// @brief Reproduces 'SUBROUTINE FSILS_SPARMULVS(lhs, rowPtr, colPtr, dof, K, U, KU)'.
//
void fsils_spar_mul_vs(FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr, 
    const int dof, const Array<double>& K, const Array<double>& U, Vector<double>& KU)
{
  int nNo = lhs.nNo;
  KU = 0.0;

  switch (dof) {

    case 1:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          KU(i) = KU(i) + K(0,j) * U(0,colPtr(j));
        }
      }
    break; 

    case 2:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(i) = KU(i) + K(0,j)*U(0,col) + K(1,j)*U(1,col);
        }
      }
    break; 

    case 3:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(i) = KU(i) + K(0,j)*U(0,col) + K(1,j)*U(1,col) + K(2,j)*U(2,col);
        }
      }
    break; 

    case 4:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(i) = KU(i) + K(0,j)*U(0,col) + K(1,j)*U(1,col) + K(2,j)*U(2,col) + K(3,j)*U(3,col);
        }
      }
    break; 

    default: 
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          double sum = 0.0;
          for (int m = 0; m < K.nrows(); m++) {
            sum += K(m,j) * U(m,col);
          }
          KU(i) = KU(i) + sum; 
          //KU(i) = KU(i) + SUM(K(:,j)*U(:,colPtr(j)))
        }
     }
  } 

  fsils_commus(lhs, KU);
}

/// @brief Reproduces 'SUBROUTINE FSILS_SPARMULVV(lhs, rowPtr, colPtr, dof, K, U, KU)'. 
//
void fsils_spar_mul_vv(FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr, 
    const int dof, const Array<double>& K, const Array<double>& U, Array<double>& KU)
{
  int nNo = lhs.nNo;
  KU = 0.0;

  switch (dof) {

    case 1:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          KU(0,i) = KU(0,i) + K(0,j)*U(0,colPtr(j));
        }
      }
    break;

    case 2:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(0,i) = KU(0,i) + K(0,j)*U(0,col) + K(1,j)*U(1,col);
          KU(1,i) = KU(1,i) + K(2,j)*U(0,col) + K(3,j)*U(1,col);
        }
      }
    break;

    case 3:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(0,i) = KU(0,i) + K(0,j)*U(0,col) + K(1,j)*U(1,col) + K(2,j)*U(2,col);
          KU(1,i) = KU(1,i) + K(3,j)*U(0,col) + K(4,j)*U(1,col) + K(5,j)*U(2,col);
          KU(2,i) = KU(2,i) + K(6,j)*U(0,col) + K(7,j)*U(1,col) + K(8,j)*U(2,col);
        }
      }
    break;

    case 4:
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          KU(0,i) = KU(0,i) + K(0 ,j)*U(0,col) + K(1 ,j)*U(1,col) + K(2 ,j)*U(2,col) + K(3 ,j)*U(3,col);
          KU(1,i) = KU(1,i) + K(4 ,j)*U(0,col) + K(5 ,j)*U(1,col) + K(6 ,j)*U(2,col) + K(7 ,j)*U(3,col);
          KU(2,i) = KU(2,i) + K(8 ,j)*U(0,col) + K(9,j)*U(1,col) + K(10,j)*U(2,col) + K(11,j)*U(3,col);
          KU(3,i) = KU(3,i) + K(12,j)*U(0,col) + K(13,j)*U(1,col) + K(14,j)*U(2,col) + K(15,j)*U(3,col);
        }
      }
    break;

    default: 
      for (int i = 0; i < nNo; i++) {
        for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
          int col = colPtr(j);
          for (int l = 0; l < dof; l++) {
            int e = l*dof;
            int s = e - dof + 1;;
            double sum = 0.0;
            for (int k = 0; k < dof; k++) {
              sum += K(k+s,j) * U(k,col);
            }
            KU(l,i) = KU(l,i) + sum;
          }
        }
     }
  } 

  fsils_commuv(lhs, dof, KU);
}

/// @brief KU = K * U for the n rows of K stored together per nonzero. Each row
/// sum keeps its order, and the compiler vectorizes across the n sums.
//
template <int n>
static void spar_mul_rows(const int nNo, const Array<int>& rowPtr, const Vector<int>& colPtr,
    const Array<double>& K, const Vector<double>& U, Array<double>& KU)
{
  for (int i = 0; i < nNo; i++) {
    double s[n] = {};
    for (int j = rowPtr(0,i); j <= rowPtr(1,i); j++) {
      double u = U(colPtr(j));
      for (int m = 0; m < n; m++) {
        s[m] += K(m,j) * u;
      }
    }
    for (int m = 0; m < n; m++) {
      KU(m,i) = s[m];
    }
  }
}

/// @brief KU = K * U and LU = L * U, summed in one traversal of the sparse graph
/// and exchanged together. Rows 0 to dof-1 of KL hold K and row dof holds L.
//
void fsils_spar_mul_sv_ss(FSILS_lhsType& lhs, const Array<int>& rowPtr, const Vector<int>& colPtr,
    const int dof, const Array<double>& KL, const Vector<double>& U, Array<double>& KU, Vector<double>& LU)
{
  int nNo = lhs.nNo;

  // Rows 0 to dof-1 hold K * U and row dof holds L * U. Every entry is set
  // below, so the work array is not zeroed.
  std::unique_ptr<double[]> work(new double[(dof+1)*nNo]);
  Array<double> KLU(dof+1, nNo, work.get());

  switch (dof) {
    case 1: spar_mul_rows<2>(nNo, rowPtr, colPtr, KL, U, KLU); break;
    case 2: spar_mul_rows<3>(nNo, rowPtr, colPtr, KL, U, KLU); break;
    case 3: spar_mul_rows<4>(nNo, rowPtr, colPtr, KL, U, KLU); break;
    default: throw std::runtime_error("[fsils_spar_mul_sv_ss] dof must not exceed consts::maxNSD");
  }

  fsils_commuv(lhs, dof+1, KLU);

  for (int i = 0; i < nNo; i++) {
    for (int m = 0; m < dof; m++) {
      KU(m,i) = KLU(m,i);
    }
    LU(i) = KLU(dof,i);
  }
}

};



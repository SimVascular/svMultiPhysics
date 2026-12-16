// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef FSI_LINEAR_SOLVER_H 
#define FSI_LINEAR_SOLVER_H 

#include "CmMod.h"

#include "mpi.h"

#include <map>

/// SELECTED_REAL_KIND(P,R) returns the kind value of a real data type with 
///
///  1) decimal precision of at least P digits, 
///
///  2) exponent range of at least R
///
/// \code {.f}
/// INTEGER, PARAMETER :: LSRP4  = SELECTED_REAL_KIND(6, 37)
/// INTEGER, PARAMETER :: LSRP8  = SELECTED_REAL_KIND(15, 307)      // C++ double
/// INTEGER, PARAMETER :: LSRP16 = SELECTED_REAL_KIND(33, 4931)     // C++ long double
/// INTEGER, PARAMETER :: LSRP = LSRP8
/// \endcode
///
/// The enums here replicate the PARAMETERs defined
/// in FSILS_STRUCT.h.
//
namespace fsi_linear_solver {

enum class BcType
{
  BC_TYPE_Dir = 0,
  BC_TYPE_Neu = 1
};

enum class BcopType
{
  BCOP_TYPE_ADD = 0,
  BCOP_TYPE_PRE = 1
};

enum LinearSolverType
{
  LS_TYPE_CG = 798,
  LS_TYPE_GMRES = 797, 
  LS_TYPE_NS = 796, 
  LS_TYPE_BICGS = 795
};

class FSILS_commuType 
{
  public:
    /// Free of created          (USE)
    int foC;         

    /// If this the master       (USE)    
    int masF;            
    
    /// Master ID                (USE)
    int master;          

    /// ID of this proc.         (USE)
    int task;            

    /// Task in FORTRAN indexing (USE)
    int tF;              

    /// Total number of tasks    (USE)
    int nTasks;          

    /// MPI communicator         (IN)
    MPI_Comm comm;       
};

class FSILS_cSType
{
  public:
    /// The processor to communicate with
    int iP = -1;

    /// Number of data to be commu
    int n = 0;

    /// Pointer to the data for commu
    Vector<int> ptr;
};

class FSILS_faceType
{
  public:
    /// Free or created                (USE)
    bool foC = false;

    /// Neu: P/Q coupling              (USE)
    bool coupledFlag = false;

    /// Neu: shared between proces     (USE)
    bool sharedFlag = false;

    /// Included in the computations   (IN)
    bool incFlag = false;

    /// Number of nodes                (IN)
    int nNo = 0;

    /// Components per node            (IN)
    int dof = 0;

    /// Dir/Neu                        (IN)
    BcType bGrp = BcType::BC_TYPE_Dir;

    /// Only for data alignment
    int reserved = 0;

    /// Global node number             (IN)
    Vector<int> glob;

    /// Neumann: squared norm of scaled_unit_pressure_load  (USE)
    double nS = 0.0;

    /// Neu: P = res*Q                 (IN)
    double res = 0.0;

    /// Dirichlet: 0 where a node component is constrained, nonzero where it
    /// is free. Size dof x nNo, nodes ordered as in glob.  (IN)
    Array<double> free_component_mask;

    // A coupled Neumann face adds to the matrix the rank-one operator
    //
    //   res * unit_pressure_load * flowrate_derivative^T
    //
    // whose two vectors are stored below. W is the diagonal scaling of the
    // linear system.

    /// Neumann: integral over the face of N_a * n, for each face node a
    /// (N_a: shape function, n: normal). Size dof x nNo, nodes ordered as in
    /// glob.  (IN)
    Array<double> unit_pressure_load;

    /// Neumann: W * unit_pressure_load  (TMP)
    Array<double> scaled_unit_pressure_load;

    /// Neumann: linear solver indices of the nodes of flowrate_derivative.
    /// Only nodes owned by this process. An index may repeat: its columns add
    /// up.  (IN)
    Vector<int> flowrate_derivative_node_indices;

    /// Neumann: derivative of the flow rate through the face and its cap
    /// with respect to the velocity of each node of
    /// flowrate_derivative_node_indices. Size dof x number of indices.  (IN)
    Array<double> flowrate_derivative;

    /// Neumann: W * flowrate_derivative  (TMP)
    Array<double> scaled_flowrate_derivative;
};

/// @brief Modified in:
///
///  fsils_lhs_create()
//
class FSILS_lhsType 
{
  public:
    /// Free of created                     (USE)
    bool foC = false; 

    bool debug_active = false; 

    /// Global number of nodes              (IN)
    int gnNo = 0;

    /// Number of nodes                     (IN)
    int nNo = 0;

    /// Number of non-zero in lhs           (IN)
    int nnz = 0;

    ///  Number of faces                     (IN)
    int nFaces = 0;

    /// nNo of this proc                    (USE)
    int mynNo = 0;

    /// nNo of shared with lower proc       (USE)
    int shnNo = 0;

    /// Number of communication requests    (USE)
    int nReq = 0;

    /// Column pointer                      (USE)
    Vector<int> colPtr;

    /// Row pointer                         (USE)
    Array<int> rowPtr;

    /// Diagonal pointer                    (USE)
    Vector<int> diagPtr;

    /// Transpose pointer, -1 if absent     (USE)
    Vector<int> transPtr;

    /// Mapping of nodes                    (USE)
    Vector<int> map;

    FSILS_commuType commu;

    std::vector<FSILS_cSType> cS;

    /// For each node shared by three or more processes, the cS index and
    /// position of each copy; fsils_commuv() sets every copy to the correctly
    /// rounded sum of the copies           (USE)
    std::vector<std::vector<std::pair<int,int>>> exactSumPtr;

    std::vector<FSILS_faceType> face;
};

class FSILS_subLsType 
{
  public:
    /// Successful solving          (OUT)
    bool success;

    /// Maximum iteration           (IN)
    int mItr;      

    /// Space dimension             (IN)
    int sD;        

    /// Number of iteration         (OUT)
    int itr;       

    /// Number of Ax multiply       (OUT)
    int cM;        

    /// Number of |x| norms         (OUT)
    int cN;        

    /// Number of <x.y> dot products(OUT)
    int cD;        

    /// Only for data alignment     (-)
    int reserve;   

    /// Absolute tolerance          (IN)
    double absTol; 

    /// Relative tolerance          (IN)
    double relTol; 

    /// Initial norm of residual    (OUT)
    double iNorm;  

    /// Final norm of residual      (OUT)
    double fNorm;  

    /// Res. rduction in last itr.  (OUT)
    double dB;     

    /// Calling duration            (OUT)
    double callD;  

    /// GMRES Krylov basis, kept between solves (TMP)
    Array3<double> u;
};

class FSILS_lsType 
{
  public:
    /// Free of created             (USE)
    int foC;                     

    /// Which one of LS             (IN)
    LinearSolverType LS_type;    

    /// Contribution of mom. res.   (OUT)
    int Resm;                    

    /// Contribution of cont. res.  (OUT)
    int Resc;                    
    
    FSILS_subLsType GM;
    FSILS_subLsType CG;
    FSILS_subLsType RI;

    /// NS solver blocks of Val and outer-iteration directions, kept between solves (TMP)
    Array<double> Gt, mK, mG, mD, P, MP;
    Vector<double> mL;
    Array3<double> U, MU;
};


};

#endif


// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

// The code here replicates the Fortran code in DISTRIBUTE.f.

#include "Core/Exception.h"

#include "initialize.h"

#include "distribute.h"

#include "all_fun.h"
#include "baf_ini.h"
#include "electrophysiology/cep_ion.h"
#include "consts.h"
#include "fs.h"
#include "lhsa.h"
#include "mat_fun.h"
#include "nn.h"
#include "output.h"
#include "post.h"
#include "prestrain.h"
#include "set_bc.h"
#include "txt.h"
#include "utils.h"
#include "vtk_xml.h"

#include "commu.h"
#include "fsils.hpp"
#include "lhs.h"

#include "CmMod.h"

//#include "set_equation_dof.h"

#include "mpi.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <math.h>

/// @brief This seems to deallocate a bunch of arrys.
///
/// \todo [TODO:DaveP] not implemented.
//
void finalize(Simulation* simulation)
{
}

/// @brief Using the svFSI specific format binary file for initialization
///
/// Reprodices 'SUBROUTINE INITFROMBIN(fName, timeP)' defined in INITIALIZE.f.
//
void init_from_bin(Simulation* simulation, const std::string& fName, std::array<double,3>& timeP,
                   SolutionStates& solutions)
{
  // Local aliases for solution arrays
  auto& Ao = solutions.old.get_acceleration();
  auto& Do = solutions.old.get_displacement();
  auto& Yo = solutions.old.get_velocity();

  auto& com_mod = simulation->com_mod;
  auto& cm = com_mod.cm;
  int task_id = cm.idcm();
  #ifdef debug_init_from_bin 
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  auto const recLn = com_mod.recLn;
  auto& cm_mod = simulation->cm_mod;
  auto& cep_mod = simulation->cep_mod;

  bool ibFlag = com_mod.ibFlag;
  bool dFlag = com_mod.dFlag;
  bool sstEq = com_mod.sstEq;
  bool compute_prestress = com_mod.compute_prestress;
  bool cepEq = cep_mod.cepEq;
  bool risFlag = com_mod.risFlag;
  bool urisFlag = com_mod.urisFlag;

  com_mod.timeP[0] = timeP[0];
  com_mod.timeP[1] = timeP[1];
  com_mod.timeP[2] = timeP[2];

  #ifdef debug_init_from_bin 
  dmsg << "dFlag: " << dFlag;
  dmsg << "sstEq: " << sstEq;
  dmsg << "compute_prestress: " << compute_prestress;
  dmsg << "cepEq: " << cepEq;
  dmsg << "cm.tF(): " << cm.tF(cm_mod); 
  #endif

  // Open file and position at the location in the file
  // for the current process.
  //
  std::ifstream bin_file(fName, std::ios::binary | std::ios::in);
  int process_id = cm.tF(cm_mod);
  std::streampos write_pos = (process_id  - 1) * recLn;
  bin_file.seekg(write_pos);
  //OPEN(fid, FILE=fName, ACCESS='DIRECT', RECL=recLn)

  std::array<int,7> tStamp;
  auto& cplBC = com_mod.cplBC;
  auto& Ad = com_mod.Ad;
  // Ao, Do, Yo now passed as parameters
  auto& pS0 = com_mod.pS0;
  auto& Xion = cep_mod.Xion;

  output::read_restart_header(com_mod, tStamp, timeP[0], bin_file);
  bin_file.read((char*)cplBC.xo.data(), cplBC.xo.msize());
  bin_file.read((char*)Yo.data(), Yo.msize());
  bin_file.read((char*)Ao.data(), Ao.msize());

  if (!ibFlag) {

    // Update mesh and Dn-Do variables
    //
    if (dFlag) {
      bin_file.read((char*)Do.data(), Do.msize());

      if (sstEq) {

        if (compute_prestress) {
          bin_file.read((char*)pS0.data(), pS0.msize());
          bin_file.read((char*)Ad.data(), Ad.msize());

        } else if (cepEq) {
          bin_file.read((char*)Ad.data(), Ad.msize());
          bin_file.read((char*)Xion.data(), Xion.msize());

        } else if (risFlag) {
          bin_file.read((char*)Ad.data(), Ad.msize());
          init_ris_data(com_mod, bin_file);

        } else if (urisFlag) {
          bin_file.read((char*)Ad.data(), Ad.msize());
          init_uris_data(com_mod, bin_file);

        } else {
          bin_file.read((char*)Ad.data(), Ad.msize());
        }

      } else {

        if (compute_prestress) {
          bin_file.read((char*)pS0.data(), pS0.msize());

        } else if (cepEq) {
          bin_file.read((char*)Xion.data(), Xion.msize());

        } else if (risFlag) {
          init_ris_data(com_mod, bin_file);

        } else if (urisFlag) {
          init_uris_data(com_mod, bin_file);
        }

      }

    // Mesh and Dn-Do variables not updated.
    //
    } else {

      if (cepEq) {
        bin_file.read((char*)Xion.data(), Xion.msize());

      } else if (risFlag) {
        init_ris_data(com_mod, bin_file); 

      } else if (urisFlag) {
        init_uris_data(com_mod, bin_file);
      }
    }

  // ibFlag
  //
  // [TODO:DaveP] not implemented.
  //
  }

  bin_file.close();

  // First checking all variables on master processor, since on the
  // other processor data will be shifted due to any change on the
  // sizes
  //
  if (cm.mas(cm_mod)) {
    auto stamp = com_mod.stamp;
    std::vector<std::string> error_msgs = {
      "The number of processors ",
      "The number of equations ",
      "The number of meshes ",
      "The number of nodes ",
      "The number of ncplBC.x ",
      "The number of dof ",
      "The dFlag specification "
    };

    std::string error_msg;

    for (int i = 0; i < stamp.size(); i++) {
      if (tStamp[i] != stamp[i]) {
        error_msg = error_msgs[i];
        error_msg += " " + std::to_string(tStamp[i]) + " ";
        break;
      }
    }

    if (error_msg != "") { 
      error_msg += "read from '" + fName + "' don't match.";
      throw std::runtime_error(error_msg);
    }
  }

  int i = 0;
  cm.bcast(cm_mod, &i);

  #ifdef debug_init_from_bin 
  dmsg << "cTS: " << com_mod.cTS; 
  dmsg << "time: " << com_mod.time; 
  dmsg << "timeP(1): " << timeP[0]; 
  #endif

  // if (ANY(tStamp != stamp)) err = "Simulation stamp"// " does not match with "//fName
}

void init_ris_data(ComMod& com_mod, std::ifstream& restart_file)
{
  std::vector<char> clsFlagChar(com_mod.ris.clsFlg.size());
  restart_file.read(clsFlagChar.data(), clsFlagChar.size()*sizeof(char));

  for (int i = 0; i < com_mod.ris.clsFlg.size(); i++) {
    com_mod.ris.clsFlg[i] = clsFlagChar[i];
  }
}

void init_uris_data(ComMod& com_mod, std::ifstream& restart_file)
{
  Vector<int> urisCnt(com_mod.nUris);
  restart_file.read((char*)urisCnt.data(), urisCnt.msize());

  std::vector<char> urisClsFlagChar(com_mod.nUris);
  restart_file.read(urisClsFlagChar.data(), urisClsFlagChar.size()*sizeof(char));

  for (int i = 0; i < com_mod.nUris; i++) {
    com_mod.uris[i].cnt = urisCnt(i);
    com_mod.uris[i].clsFlg = urisClsFlagChar[i];
  }
}

/// @brief Using the saved VTU files for initialization
///
/// Reproduces the Fortran 'INITFROMVTU' subroutine.
//
void init_from_vtu(Simulation* simulation, const std::string& fName, std::array<double,3>& timeP,
                   SolutionStates& solutions)
{
  // Local aliases for solution arrays
  auto& Ao = solutions.old.get_acceleration();
  auto& Do = solutions.old.get_displacement();
  auto& Yo = solutions.old.get_velocity();

  auto& com_mod = simulation->com_mod;
  auto& cm_mod = simulation->cm_mod;
  auto& cm = com_mod.cm;

  #ifdef debug_init_from_vtu
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  com_mod.cTS = 0;
  com_mod.time = 0.0;
  com_mod.timeP[0] = timeP[0];

  for (auto& eq : com_mod.eq) {
    eq.iNorm = 0.0;
  }

  const int gtnNo = com_mod.gtnNo;
  const int tDof = com_mod.tDof;

  Array<double> tmpA, tmpY, tmpD;

  if (cm.mas(cm_mod)) {
    tmpA.resize(tDof,gtnNo); 
    tmpY.resize(tDof,gtnNo); 
    tmpD.resize(tDof,gtnNo);
    vtk_xml::read_vtus(simulation, tmpA, tmpY, tmpD, fName);
  } else { 
    //ALLOCATE(tmpA(0,0), tmpY(0,0), tmpD(0,0))
  } 

  Ao = all_fun::local(com_mod, cm_mod, cm, tmpA);
  Yo = all_fun::local(com_mod, cm_mod, cm, tmpY);
  Do = all_fun::local(com_mod, cm_mod, cm, tmpD);
}

/// @brief Initialize cplBC.xo[] values for RCR boundary conditions 
/// from initial pressure and velocity data read from a VTK file.
///
static void initialize_rcr_data(Simulation* simulation, SolutionStates& solutions)
{
  #define n_debug_initialize_rcr_data 
  #ifdef debug_initialize_rcr_data
  DebugMsg dmsg(__func__, simulation->com_mod.cm.idcm());
  dmsg.banner();
  #endif
  auto& Ao = solutions.old.get_acceleration();
  auto& Do = solutions.old.get_displacement();
  auto& Yo = solutions.old.get_velocity();
     
  auto& com_mod = simulation->com_mod;
  auto& cm = com_mod.cm;
  auto& cm_mod = simulation->cm_mod;
  const int nsd = com_mod.nsd;
  const int iEq = 0;
  auto& eq = com_mod.eq[iEq];
  auto& cplBC = com_mod.cplBC;
    
  #ifdef debug_initialize_rcr_data
  dmsg << "Ao.size(): " << Ao.size();
  dmsg << "Yo.size(): " << Yo.size();
  dmsg << "eq.nBc: " << eq.nBc;
  dmsg << "cplBC.nX: " << cplBC.nX;
  #endif

  for (int iBc = 0; iBc < eq.nBc; iBc++) {
    auto& bc = eq.bc[iBc];
    int iFa = bc.iFa;
    int iM = bc.iM;
    int ptr = bc.cplBCptr;

    if (!utils::btest(bc.bType, consts::iBC_RCR)) {
      continue;
    }

    auto& face = com_mod.msh[iM].fa[iFa];

    constexpr unsigned int unused_displacement_index = 0;
    auto face_pressure = all_fun::integ(com_mod, cm_mod, face, Yo, nsd, solutions, 
        std::nullopt, false, consts::MechanicalConfigurationType::reference, unused_displacement_index);
    face_pressure /= face.area;

    auto face_flow = all_fun::integ(com_mod, cm_mod, face, Yo, 0, solutions, nsd-1, false,  
        consts::MechanicalConfigurationType::reference, unused_displacement_index);

    double rcr_init = face_pressure - face_flow * bc.RCR.Rp;
    cplBC.xo[ptr] = rcr_init;

    #ifdef debug_initialize_rcr_data
    dmsg << "Face name: " << face.name;
    dmsg << "face_pressure: " << face_pressure;
    dmsg << "face_flow: " << face_flow;
    dmsg << "rcr_init: " << rcr_init;
    #endif
  }
}

static void warn_fully_constrained_taylor_hood_elements(const ComMod& com_mod, const CmMod& cm_mod)
{
  if (std::none_of(com_mod.msh.begin(), com_mod.msh.end(), [](const mshType& msh) { return msh.nFs == 2; })) {
    return;
  }

  const auto& lhs = com_mod.lhs;
  const auto is_flow_domain = [](const dmnType& domain) {
    return domain.phys == consts::Equation_fluid || domain.phys == consts::Equation_stokes;
  };
  for (int iEq = 0; iEq < com_mod.nEq; ++iEq) {
    const auto& eq = com_mod.eq[iEq];
    if (std::none_of(eq.dmn.begin(), eq.dmn.end(), is_flow_domain)) {
      continue;
    }

    Array<double> fixed(com_mod.nsd, lhs.nNo);
    for (const auto& bc : eq.bc) {
      if (bc.lsPtr < 0 || lhs.face[bc.lsPtr].bGrp != fsi_linear_solver::BcType::BC_TYPE_Dir) {
        continue;
      }
      const auto& face = lhs.face[bc.lsPtr];
      for (int a = 0; a < face.nNo; ++a) {
        for (int i = 0; i < std::min(face.dof, com_mod.nsd); ++i) {
          if (face.free_component_mask(i,a) == 0.0) {
            fixed(i,face.glob(a)) = 1.0;
          }
        }
      }
    }
    fsi_linear_solver::fsils_commuv(lhs, com_mod.nsd, fixed);

    const auto fixed_components = mat_fun::eigen_view(fixed);
    int count = 0;
    for (const auto& msh : com_mod.msh) {
      if (msh.nFs != 2) {
        continue;
      }
      for (int e = 0; e < msh.nEl; ++e) {
        bool all_fixed = is_flow_domain(eq.dmn[all_fun::domain(com_mod, msh, iEq, e)]);
        for (int a = 0; a < msh.eNoN && all_fixed; ++a) {
          const int node = lhs.map(msh.IEN(a,e));
          all_fixed = fixed_components.col(node).minCoeff() > 0.0;
        }
        count += all_fixed;
      }
    }
    count = com_mod.cm.reduce(cm_mod, count);
    if (count > 0 && com_mod.cm.mas(cm_mod)) {
      std::cout << "WARNING: " << count << " Taylor-Hood element(s) of equation '" << eq.sym
                << "' have all of their nodes on faces with a strong Dirichlet velocity BC. The pressure at a corner"
                << " node shared only by such elements is undetermined, so it can be wrong and the linear solver may"
                << " fail to converge. Remesh so that every element has a node off these faces." << std::endl;
    }
  }
}

/// @brief Initialize or finalize svFSI variables/structures.
///
/// \code {.cpp}
/// Modifies the following for each com_mod.eq[].
///   eq.am
///   eq.dof
///   eq.pNorm
///   eq.af
///   eq.beta
//   eq.gam
///   eq.s
///   eq.e
///
///   com_mod.Ao.resize(tDof,tnNo);
///   com_mod.An.resize(tDof,tnNo);
///   com_mod.Yo.resize(tDof,tnNo);
///   com_mod.Yn.resize(tDof,tnNo);
///   com_mod.Do.resize(tDof,tnNo);
///   com_mod.Dn.resize(tDof,tnNo);
///   com_mod.Bf.resize(nsd,tnNo);
///
///   com_mod.An = com_mod.Ao;
///   com_mod.Yn = com_mod.Yo;
///   com_mod.Dn = com_mod.Do;
/// \endcode
///
/// This function replicates the Fortran 'SUBROUTINE INITIALIZE(timeP)' in INITIALIZE.f.
//
void initialize(Simulation* simulation, Vector<double>& timeP)
{
  using namespace consts;

  auto& com_mod = simulation->com_mod;
  auto& cm = com_mod.cm;
  auto& cm_mod = simulation->cm_mod;
  auto& cep_mod = simulation->cep_mod; 
  auto& chnl_mod = simulation->chnl_mod;
  int nsd = com_mod.nsd;
  #include "set_equation_dof.h"

  #define n_debug_initialize
  #ifdef debug_initialize
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  #ifdef debug_initialize
  dmsg << "Set time " << std::endl;
  dmsg << "com_mod.timeP[0]: " << com_mod.timeP[0] << std::endl;
  #endif
  com_mod.timeP[0] = timeP[0];
  com_mod.timeP[1] = timeP[1];
  com_mod.timeP[2] = timeP[2];

  // These are global variables that are set later in this function.
  #ifdef debug_initialize
  dmsg << "Get globals " << std::endl;
  #endif
  auto& tDof = com_mod.tDof;
  auto& dFlag = com_mod.dFlag;
  auto& nFacesLS = com_mod.nFacesLS;
  auto& recLn = com_mod.recLn;

  tDof = 0;
  dFlag = false;

  // Set faces for linear solver
  //
  #ifdef debug_initialize
  dmsg << "Set faces for linear solver " << std::endl;
  #endif
  nFacesLS = 0;
  for (auto& eq : com_mod.eq) {
    nFacesLS += eq.nBc;
  }

  // Remove LS pointer for faces with weakly applied Dir. BC
  #ifdef debug_initialize
  dmsg << "Remove LS pointer for faces" << std::endl;
  #endif
  for (int iEq = 0; iEq < com_mod.nEq; iEq++) {
    auto& eq = com_mod.eq[iEq];
    for (int i = 0; i < eq.nBc; i++) {
      if (eq.bc[i].weakDir) {
        nFacesLS = nFacesLS - 1;
      }
    }
  }

  // For FSI simulations, LS pointer to structure nodes
  if (com_mod.mvMsh) {
    nFacesLS = nFacesLS + 1;
  }

  // For initializing CMM, LS pointer to fixed edge nodes
  if (com_mod.cmmInit) {
    nFacesLS = nFacesLS + 1;
  }

  // Check for coupled faces (Dir, Neu via cplBC) or Coupled BCs
  for (unsigned int i = 0; i < com_mod.eq.size(); ++i) {
    for (auto &bc : com_mod.eq[i].bc) {

      if (bc.cplBCptr != -1 ||
          utils::btest(
              bc.bType,
              static_cast<int>(consts::BoundaryConditionType::bType_Coupled))) {
        svmp::throw_if<svmp::ParseException>(
            com_mod.cplBC.coupled && com_mod.cplBC.equationIndex != i,
            "Coupled boundary conditions can only be assigned in one equation, "
            "but they were assigned in equations " +
                std::to_string(com_mod.cplBC.equationIndex) + " and " +
                std::to_string(i) + ".");

        com_mod.cplBC.equationIndex = i;
        com_mod.cplBC.coupled = true;
      }
    }
  }

  for (const auto &eq : com_mod.eq) {
    // A prestress run accumulates the nodal stress over the assemblies of a
    // time step, so the assemblies a line search performs to measure a trial
    // solution would contribute to it as well. Line search for prestress runs
    // would have to exclude those assemblies from the accumulation, which is
    // not implemented.
    svmp::throw_if<svmp::NotImplementedException>(
        eq.line_search_enabled && com_mod.compute_prestress,
        "Line search (the " + LineSearchParameters::xml_element_name_ +
            " XML element) is not implemented for prestress simulations.");

    // Line search relies on data structures that are not allocated if using
    // native Trilinos assembly.
    svmp::throw_if<svmp::NotImplementedException>(
        eq.line_search_enabled &&
            eq.linear_algebra_type == consts::LinearAlgebraType::trilinos &&
            eq.linear_algebra_assembly_type != consts::LinearAlgebraType::fsils,
        "Line search is not implemented for native Trilinos assembly.");
  }

#ifdef debug_initialize
  dmsg << "nFacesLS: " << nFacesLS;
  dmsg << "com_mod.cplBC.coupled: " << com_mod.cplBC.coupled;
  #endif
  bool flag = false;

  for (int iEq = 0; iEq < com_mod.nEq; iEq++) {
    auto& eq = com_mod.eq[iEq];

    // Set eq dof, sym and possibly am data memebers.
    //
    // This replaces the Fortran 'SELECT CASE (eq(iEq)%phys)' code.
    //
    std::tie(eq.dof, eq.sym) = equation_dof_map.at(eq.phys);

    if (std::set<EquationType>{Equation_CEP, Equation_darcy, Equation_fluid, Equation_heatF, Equation_heatS, Equation_stokes}.count(eq.phys) == 0) {
       dFlag = true;
     }

    // For second order eqs. 
    if (std::set<EquationType>{Equation_lElas, Equation_struct, Equation_shell, Equation_mesh}.count(eq.phys) != 0) {
      eq.am = (2.0 - eq.roInf) / (1.0 + eq.roInf);

    // first order equations.
    } else {
      eq.am = 0.5 * (3.0 - eq.roInf) / (1.0 + eq.roInf);
    }

    if ((eq.phys == Equation_CMM) && com_mod.cmmInit) { 
      eq.dof = nsd;
    }

    // This code checks to see if the heatF equation is accompanied
    // by a fluid equation. If not, it adds the appropriate number of
    // degrees of freedom based on the precomputed state-variable (velocity)
    // data.
    if (eq.phys == Equation_heatF) {
        bool fflag = false;
        for (int jEq = 0; jEq < com_mod.nEq; jEq++) {
            if (std::set < EquationType >
                {Equation_fluid, Equation_FSI, Equation_CMM, Equation_stokes}.count(com_mod.eq[jEq].phys)) {
                fflag = true;
            }
        }
        if (com_mod.usePrecomp) {
            if (!fflag) {
                tDof = tDof + nsd;
            }
        } else {
            if (!fflag) {
                throw std::runtime_error(
                        "HeatF equation must be accompanied by a fluid equation or precomputed velocity data.");
            }
        }
    }
    eq.pNorm = std::numeric_limits<double>::max();
    eq.af = 1.0 / (1.0 + eq.roInf);
    eq.beta = 0.25 * pow((1.0 + eq.am - eq.af), 2.0);
    eq.gam = 0.5 + eq.am - eq.af;

    // These are indexes into arrays so need to be zero-based.

    eq.s = tDof;
    eq.e = tDof + eq.dof - 1;
    tDof = eq.e + 1;
    if (eq.useTLS) {
      flag = true;
    }

    #ifdef debug_initialize
    dmsg << "dFlag: " << dFlag;
    dmsg << "eq.dof: " << eq.dof;
    dmsg << "eq.sym: " << eq.sym;
    dmsg << "eq.s: " << eq.s;
    dmsg << "eq.pNorm: " << eq.pNorm;
    dmsg << "eq.af: " << eq.af;
    dmsg << "eq.beta: " << eq.beta;
    dmsg << "eq.gam: " << eq.gam;
    dmsg << "tDof: " << tDof;
    #endif
  }

  int ierr = 0;
  if (dFlag) {
    ierr = 1;
  }

  int i = 0;
  if (com_mod.cplBC.coupled) {
    i = com_mod.cplBC.nX;
  }

  com_mod.stamp = {cm.np(), com_mod.nEq, com_mod.nMsh, com_mod.tnNo, i, tDof, ierr};

  // Calculating the record length
  //

  i = 2*tDof;
  if (dFlag) i = 3*tDof;
  if (com_mod.compute_prestress) i = i + com_mod.nsymd;
  if (com_mod.sstEq) i = i + nsd;
  if (cep_mod.cepEq) {
    i = i + cep_mod.nXion;
  }
  if (com_mod.risFlag) {
    i = i + com_mod.ris.nbrRIS;
  }
  if (com_mod.urisFlag) {
    i = i + com_mod.nUris * 2;
  }

  i = sizeof(int)*(1+com_mod.stamp.size()) + sizeof(double)*(2 + com_mod.nEq + com_mod.cplBC.nX + i*com_mod.tnNo);

  if (com_mod.ibFlag) {
    i = i + sizeof(double)*(3*nsd + 1) * com_mod.ib.tnNo;
  }

  if (cm.seq()) {
    recLn = i;
  } else { 
    MPI_Allreduce(&i, &recLn, 1, cm_mod::mpint, MPI_MAX, cm.com());
  }

  // Initialize shell eIEN data structure. Used later in LHSA.
  //

  // [TODO:DaveP] this is not implemented.
  //
  // if (com_mod.shlEq) {
  //   for (int iM = 0; iM < com_mod.nMsh; iM++) { 
  //     auto& msh = com_mod.msh[iM];
  //     if (msh.lShl) {
  //       if (msh.eType == ElementType::NRB) {
  //         msh.sbc.resize(msh.eNoN, msh.nEl);
  //         //ALLOCATE(msh(iM)%eIEN(0,0))
  //         //ALLOCATE(msh(iM)%sbc(msh(iM)%eNoN,msh(iM)%nEl))
  //         msh.sbc = 0;
  //       } else if (msh.eType == ElementType::TRI3) {
  //         baf_ini_ns::set_shl_xien(simulation, msh);
  //         //CALL SETSHLXIEN(msh(iM))
  //       }
  //     }
  //   }
  // }
  

  if (com_mod.shlEq or com_mod.urisActFlag) {
    for (int iM = 0; iM < com_mod.nMsh; iM++) { 
      auto& msh = com_mod.msh[iM];
      if (msh.lShl) {
        if (msh.eType == ElementType::NRB) {
          msh.sbc.resize(msh.eNoN, msh.nEl);
          //ALLOCATE(msh(iM)%eIEN(0,0))
          //ALLOCATE(msh(iM)%sbc(msh(iM)%eNoN,msh(iM)%nEl))
          msh.sbc = 0;
        } else if (msh.eType == ElementType::TRI3) {
          baf_ini_ns::set_shl_xien(simulation, msh);
          //CALL SETSHLXIEN(msh(iM))
        }
      }
    }
  }

  if (com_mod.risFlag) {
    if (cm.mas(cm_mod)) {
      std::cout << "Finally the map is: " << std::endl;
      for (int iProj = 0; iProj < com_mod.ris.nbrRIS; iProj++) {
        std::cout << " -p " << cm.idcm() << " -pj " << iProj << " RIS node: " << std::endl;
        Vector<int> map0 = com_mod.grisMapList[iProj].map.row(0);
        for (int mapi = 0; mapi < map0.size(); mapi++) {
          std::cout << map0[mapi] << "\t";
        }
        std::cout <<  " " << std::endl;
        std::cout << " -p " << cm.idcm() << " -pj " << iProj << " RIS node: " << std::endl;
        Vector<int> map1 = com_mod.grisMapList[iProj].map.row(1);
        for (int mapi = 0; mapi < map1.size(); mapi++) {
          std::cout << map1[mapi] << "\t";
        }
        std::cout <<  " " << std::endl;
      }
    }
  }


  // Initialize tensor operations
  //
  mat_fun::ten_init(nsd);

  // Constructing stiffness matrix.
  //
  int nnz = 0;
  lhsa_ns::lhsa(simulation, nnz);

  int gnnz = nnz;
  MPI_Allreduce(&nnz, &gnnz, 1, cm_mod::mpint, MPI_SUM, cm.com());

  // Initialize FSILS structures
  //
  fsi_linear_solver::FSILS_commuType communicator;

  if (com_mod.resetSim) {
    if (communicator.foC) {
      fsils_commu_free(communicator);
    }

    if (com_mod.lhs.foC) {
      fsils_lhs_free(com_mod.lhs);
    }
  }

  fsi_linear_solver::fsils_commu_create(communicator, cm.com());

  fsi_linear_solver::fsils_lhs_create(com_mod.lhs, communicator, com_mod.gtnNo, com_mod.tnNo, nnz, 
      com_mod.ltg, com_mod.rowPtr, com_mod.colPtr, nFacesLS);

  // Variable allocation and initialization
  int tnNo = com_mod.tnNo; 

  // Create SolutionStates that will be moved to Integrator at end
  SolutionStates initial_solutions;
  initial_solutions.old.get_acceleration().resize(tDof, tnNo);
  initial_solutions.old.get_velocity().resize(tDof, tnNo);
  initial_solutions.old.get_displacement().resize(tDof, tnNo);
  // An, Yn, Dn will be created in Integrator class

  // Local aliases for convenience (these reference initial_solutions members)
  auto& Ao = initial_solutions.old.get_acceleration();
  auto& Yo = initial_solutions.old.get_velocity();
  auto& Do = initial_solutions.old.get_displacement();

  com_mod.Bf.resize(nsd,tnNo);

  // [TODO] DaveP not implemented?
  // IF (ibFlag) CALL IB_MEMALLOC() 

  // Additional physics dependent variables
  // USTRUCT phys
  //
  if (com_mod.sstEq) { 
    com_mod.Ad.resize(nsd,tnNo); 
    com_mod.Rd.resize(nsd,tnNo); 
    com_mod.Kd.resize((nsd+1)*nsd, nnz); 
  }

  // PRESTRESS
  if (com_mod.compute_prestress) {
    int nsymd = com_mod.nsymd; 
    com_mod.pS0.resize(nsymd,tnNo); 
    com_mod.pSn.resize(nsymd,tnNo); 
    com_mod.pSa.resize(tnNo); 
  } 

  // When computing prestrain, a mesh without a <Prestrain_file_path>
  // starts from F0 = I.
  if (com_mod.compute_prestrain) {
    for (auto& msh : com_mod.msh) {
      if (!msh.prestrain.has_prestrain()) {
        msh.prestrain.set_identity(nsd, msh.nG, msh.nEl);
      }
    }
  }

  // Electrophysiology
  //
  if (cep_mod.cepEq) {
    cep_mod.Xion.resize(cep_mod.nXion,tnNo);
    cep_ion::cep_init(simulation, initial_solutions);
  }

  // Electromechanics.
  // @todo[michelebucelli] There's probably a better solution than initializing
  //   these vectors all the time. E.g. we could put the calcium evaluation
  //   behind a getter, that returns zero if the vector has not been
  //   initialized.
  {
    cep_mod.calcium.resize(tnNo);
  }

  // Setup the initial conditions for the active stress models.
  for (auto &eq : com_mod.eq) {
    for (auto &dmn : eq.dmn) {
      if (dmn.active_stress != nullptr) {
        dmn.active_stress->init(tnNo);
      }
    }
  }

  // Setup data for remeshing.
  //
  auto& rmsh = com_mod.rmsh;
  int nMsh = com_mod.nMsh;

  if (!com_mod.resetSim) {
    if (rmsh.flag.size() == 0) {
      rmsh.flag.resize(nMsh);
    }
    std::fill(rmsh.flag.begin(), rmsh.flag.end(), false);
    rmsh.fTS = rmsh.freq;

    if (rmsh.isReqd) {
      rmsh.A0.resize(com_mod.tDof,com_mod.tnNo);
      rmsh.Y0.resize(com_mod.tDof,com_mod.tnNo);
      rmsh.D0.resize(com_mod.tDof,com_mod.tnNo);
      rmsh.iNorm.resize(com_mod.nEq);
    }

    if (FILE *file = fopen(com_mod.iniFilePath.c_str(), "r")) {
      fclose(file);
      flag = true;
    } else {
      flag = false;
    }

    if (flag) { 
      auto& iniFilePath = com_mod.iniFilePath;
      auto& timeP = com_mod.timeP;

      if (iniFilePath.find(".bin") != std::string::npos) { 
        init_from_bin(simulation, iniFilePath, timeP, initial_solutions);
      } else {
        init_from_vtu(simulation, iniFilePath, timeP, initial_solutions);
     }

    } else {
      if (com_mod.stFileFlag) {
        std::string fTmp = com_mod.stFileName + "_last.bin";

        if (FILE *file = fopen(fTmp.c_str(), "r")) {
          fclose(file);
          auto& timeP = com_mod.timeP;
          init_from_bin(simulation, fTmp, timeP, initial_solutions);
        } else {
          if (cm.mas(cm_mod)) {
            std::cout << "WARNING: No '" + fTmp + "' file to restart simulation from; Resetting restart flag to false";
          }
          com_mod.stFileFlag = false;
          zero_init(simulation, initial_solutions);
        }

        if (rmsh.isReqd) {
          auto& cTS = com_mod.cTS;
          rmsh.fTS = (cTS/rmsh.fTS + 1)*rmsh.freq;
          rmsh.rTS = cTS;
          rmsh.time = com_mod.time;
          for (int i = 0; i < rmsh.iNorm.size(); i++) {
            rmsh.iNorm(i) = com_mod.eq[i].iNorm;
          }
          rmsh.A0 = Ao;
          rmsh.Y0 = Yo;
          rmsh.D0 = Do;
        }

      } else {
        zero_init(simulation, initial_solutions);
      } 
    }

    com_mod.rsTS = com_mod.cTS;

  } else {
    com_mod.cTS  = rmsh.rTS;
    com_mod.time = rmsh.time;
    for (int i = 0; i < com_mod.eq.size(); i++) {
      com_mod.eq[i].iNorm = rmsh.iNorm[i];
    }

    Ao = all_fun::local(com_mod, cm_mod, cm, rmsh.A0);
    Yo = all_fun::local(com_mod, cm_mod, cm, rmsh.Y0);
    Do = all_fun::local(com_mod, cm_mod, cm, rmsh.D0);

    rmsh.A0.resize(tDof,tnNo); 
    rmsh.A0 = Ao;

    rmsh.Y0.resize(tDof,tnNo); 
    rmsh.Y0 = Yo;

    rmsh.D0.resize(tDof,tnNo); 
    rmsh.D0 = Do;
  } // resetSim

  // Initialize new variables
  // An, Yn, Dn moved to Integrator class (initialized there from Ao, Yo, Do)

  for (int iM = 0; iM < nMsh; iM++) { 
    if (cm.mas(cm_mod)) {
      std::string fTmp = chnl_mod.appPath + "partitioning_" + com_mod.msh[iM].name + ".bin";
      std::string sTmp = chnl_mod.appPath + "partitioning_" + com_mod.msh[iM].name + "_" + std::to_string(com_mod.cTS) + ".bin";

      if (FILE *file = fopen(fTmp.c_str(), "r")) {
        fclose(file);
        std::ifstream src(fTmp, std::ios::binary);
        std::ofstream dest(sTmp, std::ios::binary);
        dest << src.rdbuf();
      }
    }
  }

  // Initialize function spaces 
  //
  for (int iM = 0; iM < nMsh; iM++) { 
    auto& mesh = com_mod.msh[iM];
    fs::init_fs_msh(com_mod, mesh);
    for (int iFa = 0; iFa < com_mod.msh[iM].nFa; iFa++) { 
      fs::init_fs_face(com_mod, mesh, mesh.fa[iFa]);
    }
  }

  // Initialize Immersed Boundary data structures
  // [TODO:DaveP] not implemented but still need to allocate iblank.
  //
  com_mod.iblank.resize(tnNo);
  /* 
  ALLOCATE(iblank(tnNo))
  iblank = 0
  IF (ibFlag) CALL IB_INIT(Do)
  */

  // Calculating the volume of each domain
  //
  Array<double> s(1,tnNo);
  s = 1.0;
  
  for (int iEq = 0; iEq < com_mod.nEq; iEq++) {
    auto& eq = com_mod.eq[iEq];
    if (!com_mod.shlEq && !com_mod.cmmInit) {
      //std = " Eq. <"// CLR(eq(iEq)%sym, iEq)//">"
    }

    for (int iDmn = 0; iDmn < eq.nDmn; iDmn++) {
      int i = eq.dmn[iDmn].Id;
      eq.dmn[iDmn].v = all_fun::integ(com_mod, cm_mod, i, s, 0, 0, initial_solutions, false);
      if (!com_mod.shlEq && !com_mod.cmmInit) {
        //std = "    Volume of domain <"//STR(i)//"> is "// 2            STR(eq(iEq)%dmn(iDmn)%v)
        //IF (ISZERO(eq(iEq)%dmn(iDmn)%v)) wrn = "<< Volume of "// "domain "//iDmn//" of equation "//iEq//" is zero >>"
      }     
    } 
  }

  // Preparing faces and BCs
  //
  baf_ini_ns::baf_ini(simulation, initial_solutions);
  warn_fully_constrained_taylor_hood_elements(com_mod, cm_mod);

  // As all the arrays are allocated, call BIN to VTK for conversion
  //
  // This is set using the 'Convert_BIN_to_VTK_format' option.
  //
  if (com_mod.bin2VTK) {
    post::ppbin2vtk(simulation);
  }

  // Making sure the old solution satisfies BCs
  //
  // Modifies Ao, Yo, Do (local variables)
  //
  SolutionStates temp_solutions;
  temp_solutions.old.get_acceleration() = Ao;
  temp_solutions.old.get_velocity() = Yo;
  temp_solutions.old.get_displacement() = Do;
  temp_solutions.current.get_acceleration() = Ao;
  temp_solutions.current.get_velocity() = Yo;
  temp_solutions.current.get_displacement() = Do;
  set_bc::set_bc_dir(com_mod, temp_solutions);
  // Copy back modified values
  Ao = temp_solutions.current.get_acceleration();
  Yo = temp_solutions.current.get_velocity();
  Do = temp_solutions.current.get_displacement();

  // Preparing TXT files (pass solution states for initial output)
  SolutionStates init_txt_solutions;
  init_txt_solutions.current.get_acceleration() = Ao;
  init_txt_solutions.current.get_velocity() = Yo;
  init_txt_solutions.current.get_displacement() = Do;
  init_txt_solutions.old.get_displacement() = Do;
  txt_ns::txt(simulation, true, init_txt_solutions);

  // Printing the header of the history table and initializing timeP
  output::output_header(simulation, com_mod.timeP);

  std::fill(com_mod.rmsh.flag.begin(), com_mod.rmsh.flag.end(), false);
  com_mod.resetSim = false;

  if (com_mod.urisFlag) {
    for (int iUris = 0; iUris < com_mod.nUris; iUris++) {
      auto& uris_obj = com_mod.uris[iUris];
      uris_obj.sdf.resize(com_mod.tnNo);
      uris_obj.sdf = uris_obj.sdf_default;
      uris_obj.sdf_computed = false;
      if (uris_obj.scaffold_flag && !uris_obj.scaffold_udf.allocated()) {
        uris_obj.scaffold_udf.resize(com_mod.tnNo);
        uris_obj.scaffold_udf = uris_obj.sdf_default;
        uris_obj.scaffold_udf_computed = false;
      }
      if (uris_obj.include_uris_velocity && !uris_obj.valve_velocity_fluid.allocated()) {
        uris_obj.valve_velocity_fluid.resize(nsd, com_mod.tnNo);
        uris_obj.valve_velocity_fluid = 0.0;
      }
    }
  }

  // If initial pressure and velocity have been given from a VTK file.
  if ((com_mod.Pinit.size() != 0) && (com_mod.Vinit.size() != 0)) {
    initialize_rcr_data(simulation, initial_solutions);
  } 

  // Create Integrator now that initial_solutions (Ao, Do, Yo) are fully initialized
  // The Integrator takes ownership via move semantics
  simulation->initialize_integrator(std::move(initial_solutions));
}

//-----------
// zero_init
//-----------
// Initialize state variables Yo, Ao and Do.
//
void zero_init(Simulation* simulation, SolutionStates& solutions)
{
  // Local aliases for solution arrays
  auto& Ao = solutions.old.get_acceleration();
  auto& Do = solutions.old.get_displacement();
  auto& Yo = solutions.old.get_velocity();

  auto& com_mod = simulation->com_mod;
  auto& cm = com_mod.cm;
  const int nsd = com_mod.nsd;

  #define n_debug_zero_init
  #ifdef debug_zero_init
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  // Initialize precomputed state variables
  //

  if (com_mod.usePrecomp) {
    for (int l = 0; l < com_mod.nMsh; l++) {
      auto& msh = com_mod.msh[l];
      for (int a = 0; a < com_mod.tnNo; a++) {
        // In the future this should depend on the equation type.
        for (int i = 0; i < nsd; i++) {
          Yo(i,a) = msh.Ys(i,a,0);
        }
      }
    }
  }

  // Load any explicitly provided solution variables
  //
  if (com_mod.Vinit.size() != 0) {
     #ifdef debug_zero_init
     dmsg << "Initialize Yo to provided Vel solution";
     #endif
     for (int a = 0; a < com_mod.tnNo; a++) {
       for (int i = 0; i < nsd; i++) {
         Yo(i,a) = com_mod.Vinit(i,a);
       }
     }
  }

  if (com_mod.Pinit.size() != 0) {
    #ifdef debug_zero_init
    dmsg << "Initialize Yo to provided P solution";
    #endif
    for (const auto& eq : com_mod.eq) {
      const bool is_darcy = eq.phys == consts::EquationType::phys_darcy;
      // Skip equations without a pressure unknown.
      if (!is_darcy && eq.dof != nsd + 1) {
        continue;
      }
      const int pressure_dof = eq.s + (is_darcy ? 0 : nsd);
      for (int a = 0; a < com_mod.tnNo; ++a) {
        Yo(pressure_dof,a) = com_mod.Pinit(a);
      }
    }
  } else if (com_mod.have_initial_homogeneous_pressure) {
    #ifdef debug_zero_init
    dmsg << "Initialize Yo to homogeneous initial pressure from solver.xml";
    #endif
    for (const auto& eq : com_mod.eq) {
      const bool is_darcy = eq.phys == consts::EquationType::phys_darcy;
      // Skip equations without a pressure unknown.
      if (!is_darcy && eq.dof != nsd + 1) {
        continue;
      }
      const int pressure_dof = eq.s + (is_darcy ? 0 : nsd);
      for (int a = 0; a < com_mod.tnNo; ++a) {
        Yo(pressure_dof,a) = com_mod.initial_homogeneous_pressure;
      }
    }
  }

  if (com_mod.Dinit.size() != 0) {
     #ifdef debug_zero_init
     dmsg << "Initialize Do to provided D solution";
     #endif
     for (int a = 0; a < com_mod.tnNo; a++) {
       for (int i = 0; i < nsd; i++) {
         Do(i,a) = com_mod.Dinit(i,a);
       }
     }
  }
}

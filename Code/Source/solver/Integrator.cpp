// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "Integrator.h"
#include "Core/Exception.h"
#include "all_fun.h"
#include "bf.h"
#include "electrophysiology/cep_ion.h"
#include "contact.h"
#include "eq_assem.h"
#include "fs.h"
#include "fsils_api.hpp"
#include "ls.h"
#include "nn.h"
#include "output.h"
#include "post.h"
#include "ris.h"
#include "set_bc.h"
#include "solid/ustruct.h"
#include "utils.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>

#define n_debug_integrator_step

//------------------------
// Integrator Constructor
//------------------------
Integrator::Integrator(Simulation* simulation, SolutionStates&& solutions)
  : simulation_(simulation), solutions_(std::move(solutions)), newton_count_(0)
{
  initialize_arrays();
  initialize_adaptive_time_step();
}

//-----------------------------
// initialize_adaptive_time_step
//-----------------------------
void Integrator::initialize_adaptive_time_step() {
  auto& com_mod = simulation_->com_mod;
  const auto& cm_mod = simulation_->cm_mod;
  const auto& cm = com_mod.cm;

  // The parameters are only read on the master.
  if (cm.mas(cm_mod)) {
    const auto& params = simulation_->parameters.general_simulation_parameters.adaptive_time_step;
    if (params.defined()) {
      adaptive_time_step_enabled_ = true;
      adaptive_time_step_maximum_ = params.maximum_time_step.value();
      if (params.minimum_time_step.defined()) {
        adaptive_time_step_minimum_ = params.minimum_time_step.value();
      }
      if (params.maximum_growth_factor.defined()) {
        adaptive_time_step_maximum_growth_factor_ = params.maximum_growth_factor.value();
      }
    }
  }
  cm.bcast(cm_mod, &adaptive_time_step_enabled_);
  cm.bcast(cm_mod, &adaptive_time_step_maximum_);
  cm.bcast(cm_mod, &adaptive_time_step_minimum_);
  cm.bcast(cm_mod, &adaptive_time_step_maximum_growth_factor_);

  // The adaptive time step is currently only supported for prestrain.
  svmp::throw_if<svmp::NotImplementedException>(
      adaptive_time_step_enabled_ && !com_mod.compute_prestrain,
      "The adaptive time step (the " +
          AdaptiveTimeStepParameters::xml_element_name_ +
          " XML element) is only implemented for a Prestrain run.");
}

//------------------------
// initialize_arrays
//------------------------
void Integrator::initialize_arrays() {
  auto& com_mod = simulation_->com_mod;
  int tDof = com_mod.tDof;
  int tnNo = com_mod.tnNo;
  int nFacesLS = com_mod.nFacesLS;

  solutions_.intermediate.get_acceleration().resize(tDof, tnNo);
  solutions_.intermediate.get_velocity().resize(tDof, tnNo);
  solutions_.intermediate.get_displacement().resize(tDof, tnNo);
  solutions_.current.get_acceleration().resize(tDof, tnNo);
  solutions_.current.get_displacement().resize(tDof, tnNo);
  solutions_.current.get_velocity().resize(tDof, tnNo);
  res_.resize(nFacesLS);
  incL_.resize(nFacesLS);

  // old solution already initialized via move in constructor
  // Initialize current solution from old solution
  solutions_.current.get_acceleration() = solutions_.old.get_acceleration();
  solutions_.current.get_displacement() = solutions_.old.get_displacement();
  solutions_.current.get_velocity() = solutions_.old.get_velocity();
}

bool Integrator::step(bool save_results) {
  using namespace consts;

  auto& com_mod = simulation_->com_mod;

  int& cTS = com_mod.cTS;
  int& cEq = com_mod.cEq;

  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  // Newton iteration loop
  newton_count_ = 1;
  int iEqOld;

  // Looping over Newton iterations
  while (true) {
    #ifdef debug_integrator_step
    dmsg << "---------- Newton Iteration " + std::to_string(newton_count_) << " -----------" << std::endl;
    dmsg << "cEq: " << cEq;
    dmsg << "com_mod.eq[cEq].sym: " << com_mod.eq[cEq].sym;
    #endif

    istr_ = "_" + std::to_string(cTS) + "_" + std::to_string(newton_count_);
    iEqOld = cEq;
    auto& eq = com_mod.eq[cEq];

    eq.itr = eq.itr + 1;
    simulation_->timings.count_newton_iteration();

    assemble_linear_system(eq);

    // Write the unscaled residual force of each step of a prestrain run to
    // prestrain_residual.csv in the results folder, as a convergence diagnostic
    if (com_mod.compute_prestrain && eq.itr == 1) {
      Array<double> weights(com_mod.R.nrows(), com_mod.lhs.nNo);
      weights = 1.0;
      mask_constrained_dofs(weights);
      const double residual_force = residual_norm(weights);
      if (com_mod.cm.mas(simulation_->cm_mod)) {
        std::ofstream file(simulation_->get_chnl_mod().appPath + "prestrain_residual.csv",
            cTS == 1 ? std::ios::trunc : std::ios::app);
        if (cTS == 1) {
          file << "step,residual_force" << std::endl;
        }
        file << cTS << "," << std::scientific << std::setprecision(10) << residual_force << std::endl;
      }
    }

    // The residual at the current solution, which a line search measures the
    // trial solutions against. The linear solve overwrites com_mod.R with the
    // increment, and assembling a trial solution overwrites com_mod.Val, so
    // both the residual and the weights of its norm have to be taken here.
    Array<double> weights;
    double reference_norm = 0.0;

    if (eq.line_search_enabled) {
      compute_residual_weights(weights);
      reference_norm = residual_norm(weights);
    }

    solve_linear_system();

    const double step_length =
        eq.line_search_enabled
            ? line_search_step_length(eq, weights, reference_norm)
            : 1.0;

    apply_increment(eq, step_length);

    // If solving for prestrain, compose update into prestrain
    // and reset state to rest. This assumes homogeneous Dirichlet conditions
    // and a start from rest, which read_files checks.
    if (com_mod.compute_prestrain) {
      auto& An = solutions_.current.get_acceleration();
      auto& Yn = solutions_.current.get_velocity();
      auto& Dn = solutions_.current.get_displacement();
      const Array<double> u = eq.af * Dn.rows(eq.s, eq.s + com_mod.nsd - 1);
      for (auto& msh : com_mod.msh) {
        msh.prestrain.compose(com_mod, msh, u);
      }
      An = 0.0;
      Yn = 0.0;
      Dn = 0.0;
    }

    finalize_iteration();

    const bool all_converged =
        std::all_of(com_mod.eq.begin(), com_mod.eq.end(),
                    [](const eqType &eq) { return eq.ok; });

    // Writing out the time passed, residual, and etc. The converged iteration
    // is flagged with an 's' when the results of this time step are saved to a
    // file.
    {
      SimulationTimings::Scope output_time(simulation_->timings, SimulationTimings::Phase::output);
      output::output_result(simulation_, com_mod.timeP,
                            /* save_results = */ all_converged && save_results,
                            iEqOld);
    }

    // Check if all equations converged
    if (all_converged) {
      #ifdef debug_integrator_step
      dmsg << ">>> All OK" << std::endl;
      dmsg << "iEqOld: " << iEqOld + 1;
      #endif

      if (adaptive_time_step_enabled_) {
        // pNorm is the step's first residual relative to iNorm, the run's first.
        com_mod.dt = adapt_time_step(eq.pNorm * eq.iNorm);
      }
      return true;
    }

    newton_count_ += 1;
  } // End of Newton iteration loop
}

//------------------------
// initiator_step
//------------------------
void Integrator::initiator_step() {
  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, simulation_->com_mod.cm.idcm());
  dmsg << "Initiator step ..." << std::endl;
  #endif

  initiator(solutions_);

  #ifdef debug_integrator_step
  solutions_.intermediate.get_acceleration().write("Ag_pic" + istr_);
  solutions_.intermediate.get_velocity().write("Yg_pic" + istr_);
  solutions_.intermediate.get_displacement().write("Dg_pic" + istr_);
  solutions_.current.get_velocity().write("solutions_.current.Ypic" + istr_);
  #endif
}

//------------------------
// allocate_linear_system
//------------------------
void Integrator::allocate_linear_system(eqType& eq) {
  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, simulation_->com_mod.cm.idcm());
  dmsg << "Allocating the RHS and LHS" << std::endl;
  #endif

  ls_ns::ls_alloc(simulation_->com_mod, eq);

  #ifdef debug_integrator_step
  simulation_->com_mod.Val.write("Val_alloc" + istr_);
  #endif
}

//------------------------
// set_body_forces
//------------------------
void Integrator::set_body_forces() {
  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, simulation_->com_mod.cm.idcm());
  dmsg << "Set body forces ..." << std::endl;
  #endif

  bf::set_bf(simulation_->com_mod, solutions_);

  #ifdef debug_integrator_step
  simulation_->com_mod.Val.write("Val_bf" + istr_);
  #endif
}

//------------------------
// assemble_equations
//------------------------
void Integrator::assemble_equations() {
  auto& com_mod = simulation_->com_mod;
  auto& cep_mod = simulation_->get_cep_mod();

  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg << "Assembling equation: " << com_mod.eq[com_mod.cEq].sym;
  #endif

  for (int iM = 0; iM < com_mod.nMsh; iM++) {
    eq_assem::global_eq_assem(com_mod, cep_mod, com_mod.msh[iM], solutions_);
  }

  #ifdef debug_integrator_step
  com_mod.R.write("R_as" + istr_);
  com_mod.Val.write("Val_as" + istr_);
  #endif
}

//------------------------
// apply_boundary_conditions
//------------------------
void Integrator::apply_boundary_conditions() {
  auto& com_mod = simulation_->com_mod;
  auto& cm_mod = simulation_->cm_mod;

  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg << "Apply boundary conditions ..." << std::endl;
  solutions_.intermediate.get_velocity().write("Yg_vor_neu" + istr_);
  solutions_.intermediate.get_displacement().write("Dg_vor_neu" + istr_);
  #endif

  // Apply Neumann or Traction boundary conditions
  set_bc::set_bc_neu(com_mod, cm_mod, solutions_);

  // Apply CMM BC conditions
  if (!com_mod.cmmInit) {
    set_bc::set_bc_cmm(com_mod, cm_mod, solutions_);
  }

  // Apply weakly applied Dirichlet BCs
  set_bc::set_bc_dir_w(com_mod, solutions_);

  if (com_mod.risFlag) {
    ris::ris_resbc(com_mod, solutions_);
  }

  if (com_mod.ris0DFlag) {
    ris::ris0d_bc(com_mod, cm_mod, solutions_);
  }

  // Apply contact model and add its contribution to residual
  if (com_mod.iCntct) {
    contact::construct_contact_pnlty(com_mod, cm_mod, solutions_);
  }

  #ifdef debug_integrator_step
  com_mod.Val.write("Val_neu" + istr_);
  com_mod.R.write("R_neu" + istr_);
  solutions_.intermediate.get_velocity().write("Yg_neu" + istr_);
  solutions_.intermediate.get_displacement().write("Dg_neu" + istr_);
  #endif
}

//------------------------
// solve_linear_system
//------------------------
void Integrator::solve_linear_system() {
  SimulationTimings::Scope solve_time(simulation_->timings, SimulationTimings::Phase::linear_solve);
  simulation_->timings.count_linear_solve();
  auto& com_mod = simulation_->com_mod;
  auto& eq = com_mod.eq[com_mod.cEq];

  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg << "Solving equation: " << eq.sym;
  #endif

  ls_ns::ls_solve(com_mod, eq, incL_, res_);

  #ifdef debug_integrator_step
  com_mod.Val.write("Val_solve" + istr_);
  com_mod.R.write("R_solve" + istr_);
  #endif
}

//------------------------
// assemble_linear_system
//------------------------
void Integrator::assemble_linear_system(eqType& eq) {
  SimulationTimings::Scope assembly_time(simulation_->timings, SimulationTimings::Phase::assembly);
  using namespace consts;

  auto& com_mod = simulation_->com_mod;
  auto& cm_mod = simulation_->cm_mod;

  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  #endif

  if (com_mod.cEq == com_mod.cplBC.equationIndex && com_mod.cplBC.coupled) {
    #ifdef debug_integrator_step
    dmsg << "Set coupled BCs " << std::endl;
    #endif
    set_bc::set_bc_cpl(com_mod, cm_mod, solutions_);
    set_bc::set_bc_dir(com_mod, solutions_);
  }

  // Initiator step for Generalized α-Method (quantities at n+am, n+af).
  initiator_step();

  if (com_mod.Rd.size() != 0) {
    com_mod.Rd = 0.0;
    com_mod.Kd = 0.0;
  }

  // Allocate com_mod.R and com_mod.Val arrays
  allocate_linear_system(eq);

  // Compute body forces
  set_body_forces();

  // Implicit state coupling of the active stress: re-advance the state of the
  // active stress model from the displacement of the current nonlinear
  // iterate.
  if (supports_active_stress(eq.phys) &&
      has_implicit_active_stress_state_coupling()) {
    Vector<double> fiber_stretch;
    Vector<double> fiber_stretch_rate;
    compute_fiber_stretch(fiber_stretch, fiber_stretch_rate);

    update_active_stress(eq, fiber_stretch, fiber_stretch_rate,
                         /* within_nonlinear_iterations = */ true);
  }

  // Assemble equations
  assemble_equations();

  // Treatment of boundary conditions on faces
  apply_boundary_conditions();

  // Synchronize R across processes
  if (!eq.assmTLS) {
    #ifdef debug_integrator_step
    dmsg << "Synchronize R across processes ..." << std::endl;
    #endif
    all_fun::commu(com_mod, com_mod.R);
  }

  // Update residual in displacement equation for USTRUCT phys
  #ifdef debug_integrator_step
  dmsg << "com_mod.sstEq: " << com_mod.sstEq;
  #endif
  if (com_mod.sstEq) {
    ustruct::ustruct_r(com_mod, solutions_);
  }

  // Set the residual of the continuity equation to 0 on edge nodes
  if (std::set<EquationType>{Equation_stokes, Equation_fluid, Equation_ustruct, Equation_FSI}.count(eq.phys) != 0) {
    #ifdef debug_integrator_step
    dmsg << "thood_val_rc ..." << std::endl;
    #endif
    fs::thood_val_rc(com_mod);
  }

  // Treat Neumann boundaries that are not deforming
  #ifdef debug_integrator_step
  dmsg << "set_bc_undef_neu ..." << std::endl;
  #endif
  set_bc::set_bc_undef_neu(com_mod);

  // Update residual and increment arrays
  update_residual_arrays(eq);
}

//------------------------
// line_search_step_length
//------------------------
double Integrator::line_search_step_length(eqType &eq,
                                           const Array<double> &weights,
                                           const double reference_norm) {
  // com_mod.R holds the solution of the linear system, which is the direction
  // the search moves along. A zero direction is zero at every step length, so
  // it leaves the residual where it is and no step length would be accepted.
  // The linear solve returns one when the residual it starts from is already
  // below its own absolute tolerance.
  if (utils::is_zero(residual_norm(weights))) {
    return 1.0;
  }

  auto &com_mod = simulation_->com_mod;

  const bool report =
      eq.line_search_verbose && com_mod.cm.mas(simulation_->cm_mod);

  // The solution the search starts from and the direction it moves along, both
  // of which assembling a trial solution overwrites.
  const Array<double> initial_A = solutions_.current.get_acceleration();
  const Array<double> initial_Y = solutions_.current.get_velocity();
  const Array<double> initial_D = solutions_.current.get_displacement();
  const Array<double> search_direction = com_mod.R;

  const Array<double> initial_Ad = com_mod.Ad;
  const Array<double> search_direction_d = com_mod.Rd;

  auto restore_starting_point = [&]() {
    solutions_.current.get_acceleration() = initial_A;
    solutions_.current.get_velocity() = initial_Y;
    solutions_.current.get_displacement() = initial_D;
    com_mod.Ad = initial_Ad;
    com_mod.R = search_direction;
    com_mod.Rd = search_direction_d;
  };

  double step_length = 1.0;

  while (step_length > eq.line_search_minimum_step_length) {
    restore_starting_point();
    apply_increment(eq, step_length);

    // @todo[michelebucelli] This also reassembles the tangent matrix, which is
    //   not needed. Disabling the recomputation of the tangent would require
    //   changing the assembly code quite invasively, however, and repeatedly
    //   for all the equation types. This should be addressed as part of or
    //   after the refactoring of the assembly.
    // @todo[michelebucelli] The assembly step might have some other side
    //   effects besides those restored by restore_starting_point, which would
    //   make the search not a pure function of the step length. This should be
    //   considered carefully when refactoring the assembly code.
    assemble_linear_system(eq);

    const double norm = residual_norm(weights);
    const double limit =
        (1.0 - eq.line_search_minimum_decrease * step_length) * reference_norm;

    if (norm <= limit) {
      if (report && step_length < 1.0) {
        std::cout << "    Line search: step length " << step_length
                  << " accepted, residual " << norm << " at or below " << limit
                  << std::endl;
      }
      break;
    }

    if (report) {
      std::cout << "    Line search: step length " << step_length
                << " rejected, residual " << norm << " above " << limit
                << std::endl;
    }

    step_length *= eq.line_search_step_reduction_factor;
  }

  restore_starting_point();

  return step_length;
}

//------------------------
// adapt_time_step
//------------------------
//
double Integrator::adapt_time_step(const double residual)
{
  const double dt = simulation_->com_mod.dt;

  // The residual can be NaN or infinite when the solution diverges in a step
  // when it reaches Max_iterations, but still counts as converged.
  // In this case, the next time step is unchanged.

  if (!std::isfinite(residual)) {
    return dt;
  }

  // Adaptive time stepping: the next time step grows by the ratio of
  // the first residuals of the last two steps, within the bounds on dt and
  // its growth. The first step has no previous residual, so the time step is
  // unchanged.
  double next_dt = dt;
  if (residual_prev_ > 0.0) {
    next_dt = std::min(adaptive_time_step_maximum_, dt * residual_prev_ / residual);
    if (adaptive_time_step_maximum_growth_factor_ > 0.0) {
      next_dt = std::min(next_dt, adaptive_time_step_maximum_growth_factor_ * dt);
    }
    next_dt = std::max(adaptive_time_step_minimum_, next_dt);
  }
  residual_prev_ = residual;
  return next_dt;
}

//------------------------
// compute_residual_weights
//------------------------
void Integrator::compute_residual_weights(Array<double> &weights) const {
  const auto &com_mod = simulation_->com_mod;
  const auto &lhs = com_mod.lhs;
  const auto &Val = com_mod.Val;

  const int dof = com_mod.R.nrows();

  // The tangent holds one dense dof-by-dof block per nonzero of the nodal
  // sparsity pattern, and its nodes are numbered as those of the linear solver.
  weights.resize(dof, lhs.nNo);

  for (int Ac = 0; Ac < lhs.nNo; Ac++) {
    const int diagonal = lhs.diagPtr(Ac);

    for (int i = 0; i < dof; i++) {
      weights(i, Ac) = Val(i * dof + i, diagonal);
    }
  }

  fsi_linear_solver::fsils_commuv(lhs, dof, weights);

  for (int i = 0; i < weights.size(); i++) {
    // A degree of freedom the tangent does not reach is left unscaled.
    weights(i) = utils::is_zero(weights(i))
                     ? 1.0
                     : 1.0 / std::sqrt(std::fabs(weights(i)));
  }

  mask_constrained_dofs(weights);
}

//------------------------
// mask_constrained_dofs
//------------------------
void Integrator::mask_constrained_dofs(Array<double> &weights) const {
  const auto &lhs = simulation_->com_mod.lhs;
  const int dof = weights.nrows();

  // The linear solve eliminates the degrees of freedom constrained by a
  // Dirichlet condition, for which face.free_component_mask is zero, so their
  // residual is dropped from the norm as well: it is the reaction of the
  // constraint rather than an equation left to be satisfied. The faces the
  // linear system does not include are those the linear solve skips too.
  for (int faIn = 0; faIn < lhs.nFaces; faIn++) {
    const auto &face = lhs.face[faIn];

    if (incL_(faIn) == 0 ||
        face.bGrp != fsi_linear_solver::BcType::BC_TYPE_Dir) {
      continue;
    }

    for (int a = 0; a < face.nNo; a++) {
      for (int i = 0; i < std::min(face.dof, dof); i++) {
        weights(i, face.glob(a)) =
            weights(i, face.glob(a)) * face.free_component_mask(i, a);
      }
    }
  }
}

//------------------------
// residual_norm
//------------------------
double Integrator::residual_norm(const Array<double> &weights) const {
  const auto& com_mod = simulation_->com_mod;
  const auto &lhs = com_mod.lhs;
  const auto& R = com_mod.R;

  double sum_of_squares = 0.0;

  for (int a = 0; a < R.ncols(); a++) {
    // The nodes a process owns are those the linear solver numbers first.
    const int Ac = lhs.map(a);

    if (Ac >= lhs.mynNo) {
      continue;
    }

    for (int i = 0; i < R.nrows(); i++) {
      const double entry = weights(i, Ac) * R(i, a);
      sum_of_squares += entry * entry;
    }
  }

  return std::sqrt(com_mod.cm.reduce(simulation_->cm_mod, sum_of_squares));
}

//------------------------
// update_residual_arrays
//------------------------
void Integrator::update_residual_arrays(eqType& eq) {
  using namespace consts;

  auto& com_mod = simulation_->com_mod;
  int nFacesLS = com_mod.nFacesLS;
  double dt = com_mod.dt;

  #ifdef debug_integrator_step
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg << "Update res() and incL ..." << std::endl;
  #endif

  res_ = 0.0;
  incL_ = 0;
  if (eq.phys == Equation_mesh) {
    incL_(nFacesLS - 1) = 1;
  }

  if (com_mod.cmmInit) {
    incL_(nFacesLS - 1) = 1;
  }

  for (int iBc = 0; iBc < eq.nBc; iBc++) {
    int i = eq.bc[iBc].lsPtr;
    if (i != -1) {
      // Resistance term for coupled Neumann BC tangent contribution
      res_(i) = eq.gam * dt * eq.bc[iBc].r;
      incL_(i) = 1;
    }
  }
}

//------------------------
// compute_fiber_stretch
//------------------------
void Integrator::compute_fiber_stretch(Vector<double>& fiber_stretch, Vector<double>& fiber_stretch_rate) {
  using namespace consts;

  auto& com_mod = simulation_->com_mod;
  const auto& Dn = solutions_.current.get_displacement();

  // Determine if we need to compute fiber stretch and stretch rate, by going
  // through all domains of all equations until we find one for which active
  // stress is enabled and the active stress model needs the stretch or stretch rate.
  //
  // have_active_stress is tracked separately from need_fiber_stretch because
  // update() indexes both vectors for every node whether or not the
  // model reads the values, so they must be allocated either way.
  bool have_active_stress = false;
  bool need_fiber_stretch = false;
  bool need_fiber_stretch_rate = false;
  int fiber_stretch_eq_index = -1;
  for (int iEq = 0; iEq < com_mod.nEq; ++iEq) {
    const auto &eq = com_mod.eq[iEq];

    if (supports_active_stress(eq.phys)) {
      fiber_stretch_eq_index = iEq;

      for (const auto &dmn : eq.dmn) {
        if (dmn.active_stress != nullptr) {
          have_active_stress = true;
          need_fiber_stretch |= dmn.active_stress->needs_fiber_stretch();
          need_fiber_stretch_rate |=
              dmn.active_stress->needs_fiber_stretch_rate();
        }
      }
    }

    else if (eq.phys == Equation_CEP) {
      need_fiber_stretch = true;
    }
  }

  // If we need to compute fiber stretch, we iterate through all meshes, compute
  // the stretch for each mesh, and then copy the mesh-local resulting vector
  // into the global vector.
  if (have_active_stress || need_fiber_stretch) {
    fiber_stretch.resize(com_mod.tnNo);

    if (need_fiber_stretch && fiber_stretch_eq_index >= 0) {
      for (const auto &mesh : com_mod.msh) {
        Vector<double> tmp(mesh.nNo);

        post::fib_stretch(com_mod, fiber_stretch_eq_index, mesh, Dn, tmp);
        for (int a = 0; a < mesh.nNo; ++a)
          fiber_stretch[mesh.gN[a]] = tmp[a];
      }
    } else {
      // No domain solves for the displacement, or no model reads the stretch:
      // set the fiber stretch to 1, corresponding to no stretch.
      fiber_stretch = 1.0;
    }
  }

  // Same for fiber stretch rate.
  if (have_active_stress) {
    fiber_stretch_rate.resize(com_mod.tnNo);

    if (need_fiber_stretch_rate && fiber_stretch_eq_index >= 0) {
      for (const auto &mesh : com_mod.msh) {
        Vector<double> tmp(mesh.nNo);

        post::fib_stretch_rate(com_mod, fiber_stretch_eq_index, mesh,
                               solutions_, tmp);
        for (int a = 0; a < mesh.nNo; ++a)
          fiber_stretch_rate[mesh.gN[a]] = tmp[a];
      }
    } else {
      // No domain solves for displacement, or no model reads stretch rate:
      // Set the fiber stretch rate to 0, corresponding to no movement.
      fiber_stretch_rate = 0.0;
    }
  }
}

//------------------------
// has_implicit_active_stress_state_coupling
//------------------------
bool Integrator::has_implicit_active_stress_state_coupling() const {
  const auto& com_mod = simulation_->com_mod;

  for (const auto &eq : com_mod.eq) {
    if (!supports_active_stress(eq.phys))
      continue;

    for (const auto &dmn : eq.dmn) {
      if (dmn.active_stress != nullptr &&
          dmn.active_stress->implicit_state_coupling())
        return true;
    }
  }

  return false;
}

void Integrator::time_advance_active_stress(eqType &eq) {
  for (auto &dmn : eq.dmn) {
    if (dmn.active_stress != nullptr) {
      dmn.active_stress->time_advance();
    }
  }
}

//------------------------
// update_active_stress
//------------------------
void Integrator::update_active_stress(
    eqType &eq, const Vector<double> &fiber_stretch,
    const Vector<double> &fiber_stretch_rate,
    const bool within_nonlinear_iterations) {
  auto& com_mod = simulation_->com_mod;
  auto& cep_mod = simulation_->get_cep_mod();

  for (auto &dmn : eq.dmn) {
    if (dmn.active_stress == nullptr)
      continue;

    // Models with explicit coupling keep the state computed in the predictor.
    if (within_nonlinear_iterations &&
        !dmn.active_stress->implicit_state_coupling())
      continue;

    dmn.active_stress->update(com_mod.time, com_mod.dt, cep_mod.calcium,
                              fiber_stretch, fiber_stretch_rate);
  }
}

// The code here replicates the Fortran code in PIC.f.
//
// See the publications below, section 4.4 for theory and derivation:
//  1.  Bazilevs, et al. "Isogeometric fluid-structure interaction:
//      theory, algorithms, and computations.", Computational Mechanics,
//      43 (2008): 3-37. doi: 10.1007/s00466-008-0315-x
//  2. Bazilevs, et al. "Variational multiscale residual-based 
//      turbulence modeling for large eddy simulation of incompressible 
//      flows.", CMAME (2007)
//------------------------
// predictor (picp)
//------------------------
/// @brief Predictor step for next time step
///
/// Modifies:
///   com_mod.pS0
///   com_mod.Ad
///   solutions_.old (acceleration, velocity, displacement)
///   solutions_.current (acceleration, velocity, displacement)
///
void Integrator::predictor()
{
  using namespace consts;

  auto& com_mod = simulation_->com_mod;

  #define n_debug_picp
  #ifdef debug_picp
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  dmsg << "compute_prestress: " << com_mod.compute_prestress;
  #endif

  // Variables for prestress calculations
  auto& pS0 = com_mod.pS0;
  auto& pSn = com_mod.pSn;

  // time derivative of displacement
  auto& Ad = com_mod.Ad;

  auto& Ao = solutions_.old.get_acceleration();
  auto& An = solutions_.current.get_acceleration();
  auto& Yo = solutions_.old.get_velocity();
  auto& Yn = solutions_.current.get_velocity();
  auto& Do = solutions_.old.get_displacement();
  auto& Dn = solutions_.current.get_displacement();

  // Prestress initialization
  if (com_mod.compute_prestress) {
     pS0 = pS0 + pSn;
     Ao = 0.0;
     Yo = 0.0;
     Do = 0.0;
  }

  // IB treatment: Set dirichlet BC and update traces. For explicit
  // coupling, compute FSI forcing and freeze it for the time step.
  // For implicit coupling, project IB displacement on background
  // mesh and predict quantities at next time step
  //
  // [NOTE] not implemented.
  /*
  if (ibFlag) {
    // Set IB Dirichlet BCs
    CALL IB_SETBCDIR(ib.Yb, ib.Ubo)

    // Update IB location and tracers
    CALL IB_UPDATE(Do)

    if (ib.cpld == ibCpld_E) {
      // FSI forcing for immersed bodies (explicit coupling)
      CALL IB_CALCFFSI(Ao, Yo, Do, ib.Auo, ib.Ubo)

    } else { if (ib.cpld == ibCpld_I) {
      // Project IB displacement (Ubn) to background mesh
      CALL IB_PRJCTU(Do)

    //  Predictor step for implicit coupling
    CALL IB_PICP()
    }
  }
  */

  const auto& dt = com_mod.dt;
  #ifdef debug_picp
  dmsg << "dt: " << dt;
  dmsg << "dFlag: " << com_mod.dFlag;
  #endif

  Vector<double> fiber_stretch;
  Vector<double> fiber_stretch_rate;
  compute_fiber_stretch(fiber_stretch, fiber_stretch_rate);

  for (int iEq = 0; iEq < com_mod.nEq; iEq++) {
    auto& eq = com_mod.eq[iEq];
    int s = eq.s; // start row
    int e = eq.e; // end row

    #ifdef debug_picp
    dmsg << "----- iEq " << iEq << " -----";
    dmsg << "s: " << s;
    dmsg << "e: " << e;
    dmsg << "eq.gam: " << eq.gam;
    dmsg << "coef: " << coef;
    #endif

    // [TODO:DaveP] careful here with s amd e.
    double coef = (eq.gam - 1.0) / eq.gam;
    for (int i = s; i <= e; i++) {
      for (int j = 0; j < Ao.ncols(); j++) {
        // eqn 87 of Bazilevs 2007
        An(i,j) = Ao(i,j) * coef;
      }
    }

    // electrophysiology
    if (eq.phys == Equation_CEP) {
      if (fiber_stretch.size() != com_mod.tnNo)
        svmp::raise<svmp::InternalErrorException>(
            "Fiber stretch vector is not initialized correctly.");

      cep_ion::cep_integ(simulation_, iEq, e, solutions_, fiber_stretch);
    }

    // active stress
    if (supports_active_stress(eq.phys)) {
      time_advance_active_stress(eq);
      update_active_stress(eq, fiber_stretch, fiber_stretch_rate,
                           /* within_nonlinear_iterations = */ false);
    }

    // eqn 86 of Bazilevs 2007
    Yn.set_rows(s,e, Yo.rows(s,e));

    if (com_mod.dFlag) {

      // struct, lElas, FSI (struct, mesh)
      if (!com_mod.sstEq) {
        double coef = dt*dt*(0.5*eq.gam - eq.beta) / (eq.gam - 1.0);
        Dn.set_rows(s,e, Do.rows(s,e) + Yn.rows(s,e)*dt + An.rows(s,e)*coef);

      // ustruct, FSI
      //
      } else {

        if (eq.phys == Equation_ustruct || eq.phys == Equation_FSI) {
          double coef = (eq.gam - 1.0) / eq.gam;
          Ad = Ad*coef;
          Dn.set_rows(s,e, Do.rows(s,e));

        } else if (eq.phys == Equation_mesh) {
          double coef = dt*dt*(0.5*eq.gam - eq.beta) / (eq.gam - 1.0);
          Dn.set_rows(s,e, Do.rows(s,e) + Yn.rows(s,e)*dt + An.rows(s,e)*coef);
        }
      }
    } else {
      Dn.set_rows(s,e, Do.rows(s,e));
    }
  }
}

//------------------------
// initiator
//------------------------
/// @brief Initiator for Generalized α-Method
///
/// Uses Generalized α− Method for time stepping.
///
/// Modifes Ag from combination of An and Ao defined by coefs from eq.am, eq.af,
///   Ag = (1 - eq.am) * Ao  +  eq.am * An
///   Yg = (1 - eq.af) * Yo  +  eq.af * Yn
///   Dg = (1 - eq.af) * Do  +  eq.af * Dn
///
/// Modifies:
///   Ag - acceleration
///   Yg - velocity
///   Dg - displacement
///
void Integrator::initiator(SolutionStates& solutions)
{
  using namespace consts;

  auto& com_mod = simulation_->com_mod;

  #define n_debug_initiator
  #ifdef debug_initiator
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  const int cEq = com_mod.cEq;
  const int tnNo = com_mod.tnNo;
  auto& eq = com_mod.eq[cEq];
  auto &dof = com_mod.dof;

  // [NOTE] Setting gobal variable 'dof'.
  dof = eq.dof;
  #ifdef debug_initiator
  dmsg << "cEq: " << cEq;
  dmsg << "eq.itr: " << eq.itr;
  dmsg << "dof: " << dof;
  dmsg << "tnNo: " << tnNo;
  dmsg << "com_mod.compute_prestress: " << com_mod.compute_prestress;
  #endif

  const auto& Ao = solutions.old.get_acceleration();
  const auto& An = solutions.current.get_acceleration();
  const auto& Do = solutions.old.get_displacement();
  const auto& Dn = solutions.current.get_displacement();
  const auto& Yo = solutions.old.get_velocity();
  const auto& Yn = solutions.current.get_velocity();
  auto& Ag = solutions.intermediate.get_acceleration();
  auto& Yg = solutions.intermediate.get_velocity();
  auto& Dg = solutions.intermediate.get_displacement();

  for (int i = 0; i < com_mod.nEq; i++) {
    auto& eq = com_mod.eq[i];
    int s = eq.s;
    int e = eq.e;
    Vector<double> coef(4);
    coef(0) = 1.0 - eq.am;
    coef(1) = eq.am;
    coef(2) = 1.0 - eq.af;
    coef(3) = eq.af;
    #ifdef debug_initiator
    dmsg << "s: " << s;
    dmsg << "e: " << e;
    dmsg << "coef: " << coef[0] << " " << coef[1] << " " << coef[2] << " " << coef[3];
    #endif

    if ((eq.phys == Equation_heatF) && (com_mod.usePrecomp)){
        for (int a = 0; a < tnNo; a++) {
            for (int j = 0; j < com_mod.nsd; j++) {
                Ag(j, a) = Ao(j, a) * coef(0) + An(j, a) * coef(1);
                Yg(j, a) = Yo(j, a) * coef(2) + Yn(j, a) * coef(3);
                Dg(j, a) = Do(j, a) * coef(2) + Dn(j, a) * coef(3);
            }
        }
        for (int a = 0; a < tnNo; a++) {
            for (int j = s; j <= e; j++) {
                Ag(j, a) = Ao(j, a) * coef(0) + An(j, a) * coef(1);
                Yg(j, a) = Yo(j, a) * coef(2) + Yn(j, a) * coef(3);
                Dg(j, a) = Do(j, a) * coef(2) + Dn(j, a) * coef(3);
            }
        }
    } else {
        for (int a = 0; a < tnNo; a++) {
            for (int j = s; j <= e; j++) {
                // eqn 89 of Bazilevs 2007
                Ag(j, a) = Ao(j, a) * coef(0) + An(j, a) * coef(1);

                // eqn 90 of Bazilevs 2007
                Yg(j, a) = Yo(j, a) * coef(2) + Yn(j, a) * coef(3);

                Dg(j, a) = Do(j, a) * coef(2) + Dn(j, a) * coef(3);
            }
        }
    }
  }

  // prestress
  if (com_mod.compute_prestress) {
    com_mod.pSn = 0.0;
    com_mod.pSa = 0.0;
  }
}
//------------------------
// apply_increment
//------------------------
void Integrator::apply_increment(const eqType &eq, const double step_length) {
  using namespace consts;

  auto& com_mod = simulation_->com_mod;
  auto& cep_mod = simulation_->get_cep_mod();

  #define n_debug_corrector
  #ifdef debug_corrector
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  const int nsd = com_mod.nsd;
  const int tnNo = com_mod.tnNo;
  const double dt = com_mod.dt;

  const auto& R = com_mod.R;
  const auto& Rd = com_mod.Rd;

  auto& An = solutions_.current.get_acceleration();
  auto& Ad = com_mod.Ad;
  auto& Dn = solutions_.current.get_displacement();
  auto& Yn = solutions_.current.get_velocity();

  auto& Xion = cep_mod.Xion;

  int s = eq.s;
  int e = eq.e;

  const std::array<double, 4> coef = {eq.gam * dt, eq.beta * dt * dt,
                                      1.0 / eq.am, eq.af * coef[0] * coef[2]};

#ifdef debug_corrector
  dmsg << "eq.sym: " << eq.sym;
  dmsg << "s: " << s;
  dmsg << "e: " << e;
  dmsg << "coef: " << coef[0] << " " << coef[1] << " " << coef[2] << " " << coef[3];
  dmsg << "sstEq: " << com_mod.sstEq;
  dmsg << "An nrows: " << An.nrows_;
  dmsg << "   ncols: " << An.ncols_;
  #endif

  // ustruct, FSI (ustruct)
  //
  if (com_mod.sstEq) {
    if (eq.phys == EquationType::phys_ustruct || eq.phys == EquationType::phys_FSI) {
      Vector<double> dUl(nsd);

      for (int a = 0; a < tnNo; a++) {
        for (int i = 0; i < e-s+1; i++) {
          An(i + s, a) = An(i + s, a) - step_length * R(i, a);
          Yn(i + s, a) = Yn(i + s, a) - step_length * R(i, a) * coef[0];
        }

        for (int i = 0; i < e-s; i++) {
          dUl(i) = Rd(i, a) * coef[2] + step_length * R(i, a) * coef[3];
          Ad(i,a) = Ad(i,a) - dUl(i);
          Dn(i+s,a) = Dn(i+s,a) - dUl(i)*coef[0];
        }
      }

    } else if (eq.phys == EquationType::phys_mesh) {
      for (int a = 0; a < tnNo; a++) {
        for (int i = 0; i < e-s+1; i++) {
          An(i + s, a) = An(i + s, a) - step_length * R(i, a);
          Yn(i + s, a) = Yn(i + s, a) - step_length * R(i, a) * coef[0];
          Dn(i + s, a) = Dn(i + s, a) - step_length * R(i, a) * coef[1];
        }
      }
    }

  } else {
    for (int a = 0; a < tnNo; a++) {
      for (int i = 0; i < e-s+1; i++) {
        // eqn 94 of Bazilevs 2007 // here, -R contains the acceleration update (obtained from Newton solve))?
        An(i + s, a) = An(i + s, a) - step_length * R(i, a);

        // eqn 95 of Bazilevs 2007
        Yn(i + s, a) = Yn(i + s, a) - step_length * R(i, a) * coef[0];

        Dn(i + s, a) = Dn(i + s, a) - step_length * R(i, a) * coef[1];
      }
    }
  }

  if (std::set<EquationType>{Equation_stokes, Equation_fluid, Equation_ustruct, Equation_FSI}.count(eq.phys) != 0) {
    corrector_taylor_hood();
  }

  // If explicit geometric coupling is not used, update the acceleration,
  // velocity, and displacement for the FSI equation as usual
  if (eq.phys == Equation_FSI && !eq.expl_geom_cpl) {
    if (com_mod.eq[1].phys != Equation_mesh) {
      throw std::runtime_error("PICC: FSI simulation requires a mesh motion equation as the second equation.");
    }
    int s = com_mod.eq[1].s;
    int e = com_mod.eq[1].e;
    #ifdef debug_corrector
    dmsg << "eq.phys == Equation_FSI ";
    dmsg << "com_mod.eq[1].sym: " << com_mod.eq[1].sym;
    dmsg << "s: " << s;
    dmsg << "e: " << e;
    #endif

    for (int Ac = 0; Ac < tnNo; Ac++) {
      if (all_fun::is_domain(com_mod, eq, Ac, Equation_struct) ||
          all_fun::is_domain(com_mod, eq, Ac, Equation_ustruct) ||
          all_fun::is_domain(com_mod, eq, Ac, Equation_lElas)) {
        for (int i = 0; i < e-s+1; i++) {
          An(i+s,Ac) = An(i,Ac);
          Yn(i+s,Ac) = Yn(i,Ac);
          Dn(i+s,Ac) = Dn(i,Ac);
        }
      }
    }
  }

  // Update Xion for cardiac electrophysiology
  //
  if (eq.phys == Equation_CEP) {
    int s = eq.s;
    for (int a = 0; a < tnNo; a++) {
      Xion(0,a) = Yn(s,a);
    }
  }

  // Filter out the non-wall displacements for CMM equation
  //
  if (eq.phys == Equation_CMM && !com_mod.cmmInit) {
    for (int a = 0; a < tnNo; a++) {
      double r1 = static_cast<double>(com_mod.cmmBdry(a));
      for (int i = 0; i < e-s; i++) {
        Dn(i+s,a) = Dn(i+s,a)*r1;
      }
    }
  }
}

//------------------------
// finalize_iteration
//------------------------
void Integrator::finalize_iteration()
{
  using namespace consts;

  auto& com_mod = simulation_->com_mod;

  #ifdef debug_corrector
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  const int tnNo = com_mod.tnNo;

  auto& cEq = com_mod.cEq;
  auto& eq = com_mod.eq[cEq];

  auto& An = solutions_.current.get_acceleration();
  auto& Dn = solutions_.current.get_displacement();
  auto& Yn = solutions_.current.get_velocity();

  auto& pSa = com_mod.pSa;
  auto& pSn = com_mod.pSn;

  // Update prestress at the nodes and re-initialize
  //
  if (com_mod.compute_prestress) {
    all_fun::commu(com_mod, pSn);
    all_fun::commu(com_mod, pSa);

    for (int a = 0; a < tnNo; a++) {
      if (!utils::is_zero(pSa(a))) {
        for (int i = 0; i < pSn.nrows(); i++) {
          pSn(i,a) = pSn(i,a) / pSa(a);
        }
      }
    }

    pSa = 0.0;
  }

  // Computes norms and check for convergence of Newton iterations
  double eps = std::numeric_limits<double>::epsilon();

  if (utils::is_zero(eq.FSILS.RI.iNorm)) {
    eq.FSILS.RI.iNorm = eps;
  }

  if (utils::is_zero(eq.iNorm)) {
    eq.iNorm = eq.FSILS.RI.iNorm;
    #ifdef debug_corrector
    dmsg << "eq.iNorm: " << eq.iNorm;
    #endif
  }

  if (eq.itr == 1) {
     eq.pNorm = eq.FSILS.RI.iNorm / eq.iNorm;
    #ifdef debug_corrector
    dmsg << "eq.itr: " << eq.itr;
    dmsg << "eq.pNorm: " << eq.pNorm;
    #endif
  }

  double r1 = eq.FSILS.RI.iNorm / eq.iNorm;
  bool l1 = (eq.itr >= eq.maxItr);
  bool l2 = (r1 <= eq.tol);
  bool l3 = (r1 <= eq.tol*eq.pNorm);
  bool l4 = (eq.itr >= eq.minItr);

  #ifdef debug_corrector
  dmsg << "eq.itr: " << eq.itr;
  dmsg << "eq.minItr: " << eq.minItr;
  dmsg << "r1: " << r1;
  dmsg << "l1: " << l1;
  dmsg << "l2: " << l2;
  dmsg << "l3: " << l3;
  dmsg << "l4: " << l4;
  #endif

  if (l1 || ((l2 || l3) && l4)) {
    eq.ok = true;
    #ifdef debug_corrector
    dmsg << "eq.ok: " << eq.ok;
    dmsg << "com_mod.eq[0].ok: " << com_mod.eq[0].ok;
    dmsg << "com_mod.eq[1].ok: " << com_mod.eq[1].ok;
    #endif
  }

  auto& eqs = com_mod.eq;
  if (std::count_if(eqs.begin(),eqs.end(),[](eqType& eq){return eq.ok;}) == eqs.size()) {
    #ifdef debug_corrector
    dmsg << "all ok";
    #endif
    return;
  }
  //if (ALL(eq.ok)) RETURN

  if (eq.coupled) {
    if (!eq.expl_geom_cpl) {
      // For coupled equations, if explicit geometric coupling is not used,
      // increment the equation counter after each linear solve
      cEq = cEq + 1;
      #ifdef debug_corrector
      dmsg << "eq " << " coupled ";
      dmsg << "1st update cEq: " << cEq;
      #endif

      auto& eqs = com_mod.eq;
      if (std::count_if(eqs.begin(),eqs.end(),[](eqType& eq){return !eq.coupled || eq.ok;}) == eqs.size()) {
        while (cEq < com_mod.nEq) {
          if (!eqs[cEq].coupled) {
            break;
          }
          cEq = cEq + 1;
        }

      } else {
        if (cEq >= com_mod.nEq) {
          cEq = 0;
        }

        while (!eqs[cEq].coupled) {
          cEq = cEq + 1;
          if (cEq >= com_mod.nEq) {
            cEq = 0;
          }
        }
      }
    } else {
      // If explicit geometric coupling is used for coupled equations,
      // only update the equation counter if the current equation is converged
      if (eq.ok) {
        cEq = cEq + 1;
        if (cEq >= com_mod.nEq) {
            cEq = 0;
        }
      }
      // Update the acceleration, velocity, and displacement when the FSI equation is ok
      if (eq.ok && eq.phys == Equation_FSI) {
        if (com_mod.eq[1].phys != Equation_mesh) {
          throw std::runtime_error("PICC: FSI simulation requires a mesh motion equation as the second equation.");
        }
        int s = com_mod.eq[1].s;
        int e = com_mod.eq[1].e;
        for (int Ac = 0; Ac < tnNo; Ac++) {
          if (all_fun::is_domain(com_mod, eq, Ac, Equation_struct) ||
              all_fun::is_domain(com_mod, eq, Ac, Equation_ustruct) ||
              all_fun::is_domain(com_mod, eq, Ac, Equation_lElas)) {
            for (int i = 0; i < e-s+1; i++) {
              An(i+s,Ac) = An(i,Ac);
              Yn(i+s,Ac) = Yn(i,Ac);
              Dn(i+s,Ac) = Dn(i,Ac);
            }
          }
        }
      }
    }

  } else {
    if (eq.ok) {
      cEq = cEq + 1;
    }
  }
 #ifdef debug_corrector
 dmsg << "eq " << " coupled ";
 dmsg << "2nd update cEq: " << cEq;
 #endif
}

//------------------------
// corrector_taylor_hood
//------------------------
/// @brief Pressure correction at edge nodes for Taylor-Hood type element
///
/// Here, we interpolate pressure at the edge nodes by interpolating
/// using a reduced basis (such as P1) applied on element vertices
/// (i.e., corner nodes). For e.g., for a P2 element, pressure is
/// interpolated at the edge nodes using P1 vertices.
///
/// Modifies: solutions_.current.Y
///
void Integrator::corrector_taylor_hood()
{
  using namespace consts;

  auto& com_mod = simulation_->com_mod;

  const int nsd = com_mod.nsd;
  const int tnNo = com_mod.tnNo;
  const double dt = com_mod.dt;
  const auto& cEq = com_mod.cEq;
  const auto& eq = com_mod.eq[cEq];

  auto& cDmn = com_mod.cDmn;
  auto& Yn = solutions_.current.get_velocity();

  // Check for something ...
  //
  bool THflag = false;

  for (int iM = 0; iM < com_mod.nMsh; iM++) {
    if (com_mod.msh[iM].nFs == 2) {
      THflag = true;
      break;
     }
  }

  if (!THflag) {
    return;
  }

  Vector<double> sA(tnNo), sF(tnNo);
  int s = eq.s;

  for (int iM = 0; iM < com_mod.nMsh; iM++) {
    auto& msh = com_mod.msh[iM];
    if (msh.nFs == 1) {
      continue;
    }

    auto eType = msh.fs[1].eType;
    int eNoN = msh.fs[0].eNoN;
    int eNoNq = msh.fs[1].eNoN;

    Array<double> xl(nsd,eNoN), xql(nsd,eNoNq), Nqx(nsd,eNoNq);
    Vector<double> pl(eNoNq), Nq(eNoNq);

    Vector<double> xp(nsd), xi0(nsd), xi(nsd);
    Array<double> ksix(nsd,nsd);

    for (int g = 0; g < msh.fs[1].nG; g++) {
      for (int i = 0; i < nsd; i++) {
        xi0(i) = xi0(i) + msh.fs[1].xi(i,g);
      }
    }

    xi0 = xi0 / static_cast<double>(msh.fs[1].nG);

    for (int e = 0; e < msh.nEl; e++) {
      cDmn = all_fun::domain(com_mod, msh, cEq, e);       // setting global cDmn
      if ((eq.dmn[cDmn].phys != Equation_stokes) &&
          (eq.dmn[cDmn].phys != Equation_fluid)  &&
          (eq.dmn[cDmn].phys != Equation_ustruct)) {
        continue;
      }

      for (int a = 0; a < eNoN; a++) {
        int Ac = msh.IEN(a,e);
        for (int i = 0; i < nsd; i++) {
          xl(i,a) = com_mod.x(i,Ac);
        }
      }

      for (int a = 0; a < eNoNq; a++) {
        int Ac = msh.IEN(a,e);
        pl(a) = Yn(s+nsd,Ac);
        for (int i = 0; i < nsd; i++) {
          xql(i,a) = xl(i,a);
        }
      }

      double eVol = 0.0;
      double Jac = 0.0;

      for (int g = 0; g < msh.fs[1].nG; g++) {
        if (g == 0 || !msh.fs[1].lShpF) {
          auto Nx = msh.fs[1].Nx.slice(g);
          nn::gnn(eNoNq, nsd, nsd, Nx, xql, Nqx, Jac, ksix);

          if (utils::is_zero(Jac)) {
            throw std::runtime_error("[corrector_taylor_hood] Jacobian for element " + std::to_string(e) + " is < 0.");
          }
        }

        eVol = eVol + msh.fs[1].w(g)*Jac;
      }

      for (int a = eNoNq; a < eNoN; a++) {
        int Ac = msh.IEN(a,e);
        for (int i = 0; i < nsd; i++) {
          xp(i) = xl(i,a);
        }
        xi = xi0;
        nn::get_nnx(nsd, eType, eNoNq, xql, msh.fs[1].xib, msh.fs[1].Nb, xp, xi, Nq, Nqx);

        double p = 0.0;
        for (int b = 0; b < eNoNq; b++) {
          p = p + pl(b)*Nq(b);
        }

        sF(Ac) = sF(Ac) + p*eVol;
        sA(Ac) = sA(Ac) + eVol;
      }
    } // e-loop
  } // iM-loop

  all_fun::commu(com_mod, sA);
  all_fun::commu(com_mod, sF);

  for (int a = 0; a < tnNo; a++) {
    if (!utils::is_zero(sA(a))) {
      Yn(s+nsd,a) = sF(a) / sA(a);
    }
  }
}

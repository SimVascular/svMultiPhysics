// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "LPNSolverInterface.h"
#include <iostream>
#include <string>
#include "Core/Exception.h"

//--------------------
// LPNSolverInterface
//--------------------
//
LPNSolverInterface::LPNSolverInterface()
{
//// Set the default names of the LPN interface functions.
  lpn_initialize_name_ = "initialize";
  lpn_increment_time_name_ = "increment_time";
  lpn_run_simulation_name_ = "run_simulation";
  lpn_update_block_params_name_ = "update_block_params";
  lpn_read_block_params_name_ = "read_block_params";
  lpn_get_block_node_IDs_name_ = "get_block_node_IDs";
  lpn_update_state_name_ = "update_state";
  lpn_return_ydot_name_ = "return_ydot";
  lpn_return_y_name_ = "return_y";
  lpn_set_external_step_size_name_ = "set_external_step_size";
}

void LPNSolverInterface::load_library(const std::string& library_folder)
{
  library_ = std::make_unique<svmp::SharedLibrary>(library_folder, "libsvzero_interface");

  *(void**)(&lpn_initialize_)             = library_->get_symbol("initialize");
  *(void**)(&lpn_increment_time_)         = library_->get_symbol("increment_time");
  *(void**)(&lpn_run_simulation_)         = library_->get_symbol("run_simulation");
  *(void**)(&lpn_update_block_params_)    = library_->get_symbol("update_block_params");
  *(void**)(&lpn_read_block_params_)      = library_->get_symbol("read_block_params");
  *(void**)(&lpn_get_block_node_IDs_)     = library_->get_symbol("get_block_node_IDs");
  *(void**)(&lpn_update_state_)           = library_->get_symbol("update_state");
  *(void**)(&lpn_return_y_)               = library_->get_symbol("return_y");
  *(void**)(&lpn_return_ydot_)            = library_->get_symbol("return_ydot");
  *(void**)(&lpn_set_external_step_size_) = library_->get_symbol("set_external_step_size");
}

// Initialze the LPN solver.
//
// Parameters:
//
//   file_name: The name of the LPN configuration file (JSON).
//
void LPNSolverInterface::initialize(std::string file_name)
{
  lpn_initialize_(file_name, problem_id_, pts_per_cycle_, num_cycles_, num_output_steps_, block_names_, variable_names_);
  std::cout << "[LPNSolverInterface::initialize] Problem ID: " << problem_id_ << std::endl;
  system_size_ = variable_names_.size();
  std::cout << "[LPNSolverInterface::initialize] System size: " << system_size_ << std::endl;
  //solution_.resize(system_size_*num_output_steps_);
}

// Set the external time step variable in the svZeroD interface.
//
// Parameters:
//
//   step_size: The time step in the 3D (external) solver. 
//
void LPNSolverInterface::set_external_step_size(double step_size)
{
  lpn_set_external_step_size_(problem_id_, step_size);
}

// Increment the LPN solution in time.
//
// Parameters:
//
//   time: The solution time.
//
//   solution: The returned LPN solution.
//
void LPNSolverInterface::increment_time(const double time, std::vector<double>& solution)
{
  lpn_increment_time_(problem_id_, time, solution);
}

// Run the 0D simulation
//
// Parameters:
//
//   time: The solution time in the 3D external solver
//
//   output_times: The time points at which 0D solutions are returned.
//
//   output_solutions: The returned 0D solutions at all time steps.
//
//   error_code: Either 0 or 1 depending on whether the 0D simulation diverged.
//
void LPNSolverInterface::run_simulation(const double time, std::vector<double>& output_times, std::vector<double>& output_solutions, int& error_code)
{
  lpn_run_simulation_(problem_id_, time, output_times, output_solutions, error_code);
}

// Update the parameters of a particular 0D block
//
// Parameters:
//
//   block_name: The name of the 0D block.
//
//   new_params: The new parameters for the 0D block.
//
void LPNSolverInterface::update_block_params(std::string block_name, std::vector<double>& new_params)
{
  lpn_update_block_params_(problem_id_, block_name, new_params);
}

// Read the paramaters of a particular 0D block
//
// Parameters:
//
//   block_name: The name of the 0D block.
//
//   new_params: The parameters for the 0D block.
//
void LPNSolverInterface::read_block_params(std::string block_name, std::vector<double>& block_params)
{
  lpn_read_block_params_(problem_id_, block_name, block_params);
}

// Get the IDs of the inlet/outlet variables of a given block in the state vector 
//
// Parameters:
//
//   block_name: The name of the 0D block.
//
//   IDs: The solution IDs of the inlet and outlet nodes for the block.
//
void LPNSolverInterface::get_block_node_IDs(std::string block_name, std::vector<int>& IDs)
{
  lpn_get_block_node_IDs_(problem_id_, block_name, IDs);
}

// Overwrite the y and ydot state vectors in the 0D solver
//
// Parameters:
//
//   state_y: The y state vector
//
//   state_ydot: The ydot state vector
void LPNSolverInterface::update_state(std::vector<double> state_y, std::vector<double> state_ydot)
{
  lpn_update_state_(problem_id_, state_y, state_ydot);
}

// Return the 0D y state vector
//
// Parameters:
//
//   y: The y state vector
//
void LPNSolverInterface::return_y(std::vector<double>& y)
{
  lpn_return_y_(problem_id_, y);
}

// Return the 0D ydot state vector
//
// Parameters:
//
//   ydot: The y state vector
//
void LPNSolverInterface::return_ydot(std::vector<double>& ydot)
{
  lpn_return_ydot_(problem_id_, ydot);
}

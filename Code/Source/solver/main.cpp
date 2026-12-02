// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

// The functions defined here are used to run a simulation from the command line.
//
// Usage:
//
//   svMultiPhysics XML_FILE_NAME
//
#include "Simulation.h"
#include "Integrator.h"
#include "simvascular_version.h"

#include "all_fun.h"
#include "bf.h"
#include "contact.h"
#include "Core/Exception.h"
#include "distribute.h"
#include "eq_assem.h"
#include "fs.h"
#include "initialize.h"
#include "ls.h"
#include "output.h"
#include "read_files.h"
#include "read_msh.h"
#include "remesh.h"
#include "set_bc.h"
#include "txt.h"
#include "solid/ustruct.h"
#include "vtk_xml.h"
#include "ris.h"
#include "uris.h"

#include <stdlib.h>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#if defined(__linux__) || defined(__APPLE__)
#include <sys/utsname.h>
#endif
#if defined(__APPLE__)
#include <sys/sysctl.h>
#endif

//------------------------
// add_eq_linear_algebra
//------------------------
// Create a LinearAlgebra object for an equation.
//
void add_eq_linear_algebra(ComMod& com_mod, eqType& lEq)
{
  lEq.linear_algebra = LinearAlgebraFactory::create_interface(lEq.linear_algebra_type);
  lEq.linear_algebra->set_preconditioner(lEq.linear_algebra_preconditioner);
  lEq.linear_algebra->initialize(com_mod, lEq);

  if (lEq.linear_algebra_assembly_type != consts::LinearAlgebraType::none) {
    lEq.linear_algebra->set_assembly(lEq.linear_algebra_assembly_type);
  }
}

void finalize_linear_algebra(eqType& lEq)
{
  lEq.linear_algebra->finalize();
}

/// @brief Read in a solver XML file and all mesh and BC data.  
//
void read_files(Simulation* simulation, const std::string& file_name)
{
  simulation->com_mod.timer.set_time();

  if (simulation->com_mod.cm.slv(simulation->cm_mod)) {
    return;
  }

  read_files_ns::read_files(simulation, file_name);

/*
  try {
    read_files_ns::read_files(simulation, file_name);

  } catch (const std::exception& exception) {
    std::cout << "[svMultiPhysics] ERROR: The svMultiPhysics program has failed." << std::endl;
    std::cout << "[svMultiPhysics] ERROR: " << exception.what() << std::endl;
    exit(1);
  }
*/
  
}



/// @brief Iterate the precomputed state-variables in time using linear interpolation to the current time step size
//
void iterate_precomputed_time(Simulation* simulation, SolutionStates& solutions) {
  using namespace consts;

  auto& com_mod = simulation->com_mod;
  auto& cm_mod = simulation->cm_mod;
  auto& cm = com_mod.cm;
  auto& cep_mod = simulation->get_cep_mod();

  auto& An = solutions.current.get_acceleration();
  auto& Yn = solutions.current.get_velocity();
  auto& Ao = solutions.old.get_acceleration();
  auto& Yo = solutions.old.get_velocity();
  auto& Do = solutions.old.get_displacement();

  int nTS = com_mod.nTS;
  int stopTS = nTS;
  int tDof = com_mod.tDof;
  int tnNo = com_mod.tnNo;
  int nFacesLS = com_mod.nFacesLS;
  int nsd = com_mod.nsd;

  auto& Ad = com_mod.Ad;      // Time derivative of displacement
  auto& Rd = com_mod.Rd;      // Residual of the displacement equation
  auto& Kd = com_mod.Kd;      // LHS matrix for displacement equation

  int& cTS = com_mod.cTS;
  int& nITs = com_mod.nITs;
  double& dt = com_mod.dt;

  if (com_mod.usePrecomp) {
#ifdef debug_iterate_solution
        dmsg << "Use precomputed values ..." << std::endl;
#endif
    // This loop is used to interpolate between known time values of the precomputed
    // state-variable solution
    for (int l = 0; l < com_mod.nMsh; l++) {
      auto& Ys = com_mod.msh[l].Ys;
      if (Ys.nslices() > 1) {
        // If there is only one temporal slice, then the solution is assumed constant
        // in time and no interpolation is performed
        // If there are multiple temporal slices, then the solution is linearly interpolated
        // between the known time values and the current time.
        // Slice k is the solution at time k*Time_step. Periodic slices are one period of
        // nslices*Time_step, so slice 0 is not repeated at the end. Otherwise the last
        // slice is held after its time.
        const int nslices = Ys.nslices();
        double s = cTS * (dt / com_mod.precompDt);
        s = com_mod.precompPeriodic ? std::fmod(s, nslices) : std::fmin(s, nslices - 1.0);
        const int n1 = static_cast<int>(s);
        const int n2 = (n1 + 1) % nslices;
        const double alpha = s - n1;
        for (int i = 0; i < tnNo; i++) {
          for (int j = 0; j < nsd; j++) {
            if (alpha == 0.0) {
              Yn(j, i) = Ys(j, i, n1);
            } else {
              Yn(j, i) = (1.0 - alpha) * Ys(j, i, n1) + alpha * Ys(j, i, n2);
            }
          }
        }
      } else {
        for (int i = 0; i < tnNo; i++) {
          for (int j = 0; j < nsd; j++) {
            Yn(j, i) = Ys(j, i, 0);
          }
        }
      }
    }
  }
}

/// @brief Iterate the simulation in time.
///
/// Reproduces the outer and inner loops in Fortan MAIN.f.
//
void iterate_solution(Simulation* simulation)
{
  using namespace consts;

  auto& com_mod = simulation->com_mod;
  auto& cm_mod = simulation->cm_mod;
  auto& cm = com_mod.cm;
  auto& cep_mod = simulation->get_cep_mod();
  
  // number of time steps
  int nTS = com_mod.nTS;
  
  int stopTS = nTS;
  
  // total number of degrees of freedom per node
  int tDof = com_mod.tDof;
  
  // total number of nodes across all meshes, but only on current processor
  int tnNo = com_mod.tnNo;
  
  int nFacesLS = com_mod.nFacesLS;
  int nsd = com_mod.nsd;

  std::cout << std::scientific << std::setprecision(16);

  #define n_debug_iterate_solution
  #ifdef debug_iterate_solution
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  #ifdef debug_iterate_solution
  dmsg << "========== iterate_solution ==========" << std::endl;
  dmsg << "tDof: " << tDof;
  dmsg << "tnNo: " << tnNo;
  dmsg << "nFacesLS: " << nFacesLS;
  dmsg << "stopTS: " << stopTS;
  dmsg << "cmmInit: " << com_mod.cmmInit;
  #endif

  // Get Integrator object (created at end of initialize())
  auto& integrator = simulation->get_integrator();

  // current time step
  int& cTS = com_mod.cTS;
  
  int& nITs = com_mod.nITs;
  
  // time step size
  double& dt = com_mod.dt;
  
  #ifdef debug_iterate_solution
  dmsg;
  dmsg << "cTS: " << cTS;
  dmsg << "nITs: " << nITs;
  dmsg << "dt: " << dt;
  #endif

  if (cTS <= nITs) { 
    dt = dt / 10.0;
  }

  double& time = com_mod.time;
  auto& cEq = com_mod.cEq;

  auto& Ad = com_mod.Ad;      // Time derivative of displacement 
  auto& Rd = com_mod.Rd;      // Residual of the displacement equation
  auto& Kd = com_mod.Kd;      // LHS matrix for displacement equation

  // Get reference to solution states from integrator
  auto& solutions = integrator.get_solutions();

  // Local aliases for convenience
  auto& Ao = solutions.old.get_acceleration();    // Old time derivative of variables (acceleration)
  auto& Yo = solutions.old.get_velocity();        // Old variables (velocity)
  auto& Do = solutions.old.get_displacement();    // Old integrated variables (displacement)

  auto& An = solutions.current.get_acceleration(); // New time derivative of variables (acceleration)
  auto& Yn = solutions.current.get_velocity();     // New variables (velocity)
  auto& Dn = solutions.current.get_displacement(); // New integrated variables (displacement)

  #ifdef debug_iterate_solution
  dmsg << "Start Outer Loop ..." << std::endl;
  #endif

  bool exit_now = false;
  double elapsed_time = 0.0;

  // Uncomment these two lines to enable writting values to a file.
  //Array<double>::write_enabled = true;
  //Array3<double>::write_enabled = true;

  // Write the initial condition, which the Integrator has copied into the
  // current solution. cTS is non-zero when restarting from a file or when
  // continuing after remeshing, where the time step has already been written.
  if (com_mod.saveVTK && cTS == 0 && com_mod.saveATS == 0) {
    vtk_xml::write_vtus(simulation, solutions, /* lAvg = */ false);
  }

  // Outer loop for marching in time. When entering this loop, all old
  // variables are completely set and satisfy BCs.
  // 
  while (true) {
    #ifdef debug_iterate_solution
    dmsg << "========================================= " << std::endl;
    dmsg << "=============== Outer Loop ============== " << std::endl;
    dmsg << "========================================= " << std::endl;
    #endif

    // Adjusting the time step size once initialization stage is over
    //
    if (cTS == nITs) {
      dt = 10.0 * dt;
      #ifdef debug_iterate_solution
      dmsg << "New time step size (dt): " << dt;
      #endif
    }

    // Incrementing time step, hence cTS will be associated with new
    // variables, i.e. An, Yn, and Dn
    //
    cTS = cTS + 1;
    time = time + dt;
    cEq = 0;
    std::string cstr = "_cts_" + std::to_string(cTS);
    #ifdef debug_iterate_solution
    dmsg << "nITs: " << nITs;
    dmsg << "cTS: " << cTS;
    dmsg << "dt: " << dt;
    dmsg << "time: " << time;
    dmsg << "mvMsh: " << com_mod.mvMsh;
    dmsg << "rmsh.isReqd: " << com_mod.rmsh.isReqd;
    #endif

    for (auto& eq : com_mod.eq) {
      eq.itr = 0;
      eq.ok = false;
    }

    // Compute mesh properties to check if remeshing is required
    //
    if (com_mod.mvMsh && com_mod.rmsh.isReqd) {
      read_msh_ns::calc_mesh_props(com_mod, cm_mod, com_mod.nMsh, com_mod.msh, solutions);
      if (com_mod.resetSim) {
        #ifdef debug_iterate_solution
        dmsg << "#### resetSim is true " << std::endl;
        dmsg << "#### Breaking out from Outer Loop " << std::endl;
        #endif
        break;
      }
    }

    // Predictor step
    #ifdef debug_iterate_solution
    dmsg << "Predictor step ... " << std::endl;
    #endif
    integrator.predictor();

    // Apply Dirichlet BCs strongly
    //
    // Modifes
    //  An - New time derivative of variables
    //  Yn - New variables
    //  Dn -  New integrated variables
    //  com_mod.Ad - Time derivative of displacement
    //
    #ifdef debug_iterate_solution
    dmsg << "Apply Dirichlet BCs strongly ..." << std::endl;
    #endif

    set_bc::set_bc_dir(com_mod, solutions);

    if (com_mod.urisFlag) {uris::uris_calc_sdf(com_mod);}

    iterate_precomputed_time(simulation, solutions);

    // Inner loop for Newton iteration
    //
    #ifdef debug_iterate_solution
    dmsg << "Starting Newton iteration via Integrator ..." << std::endl;
    #endif

    // Results of this time step are written to a VTU file
    const bool save_vtu = com_mod.saveVTK && cTS % com_mod.saveIncr == 0 &&
                          cTS >= com_mod.saveATS;

    integrator.step(save_vtu);

    #ifdef debug_iterate_solution
    dmsg << ">>> End of Newton iteration" << std::endl;
    #endif

    // IB treatment: interpolate flow data on IB mesh from background
    // fluid mesh for explicit coupling, update old solution for implicit
    // coupling
    //
    /* [NOTE] Not implemented.
    if (ibFlag) {
      CALL IB_INTERPYU(Yn, Dn)
      if (ib.cpld == ibCpld_I) {
        ib.Auo = ib.Aun
        ib.Ubo = ib.Ubn
      }
    }
    */

    if (com_mod.risFlag) {
      ris::ris_meanq(com_mod, cm_mod, solutions);
      ris::ris_status(com_mod, cm_mod);
      if (cm.mas(cm_mod)) {
        std::cout << "Iteration: " << com_mod.cTS << std::endl;
        for (int iProj = 0; iProj < com_mod.ris.nbrRIS; iProj++) {
          std::cout << "Status for RIS projection: " << iProj << std::endl;
          std::cout << "            RIS iteration: " << com_mod.ris.nbrIter(iProj) << std::endl;
          std::cout << "       Is the valve close? " << com_mod.ris.clsFlg[iProj] << std::endl;
          std::cout << "            The status is: " << com_mod.ris.status[iProj] << std::endl;
        }
      }

      if (!std::all_of(com_mod.ris.status.begin(), com_mod.ris.status.end(), [](bool s) { return s; })) {
        if (std::any_of(com_mod.ris.nbrIter.begin(), com_mod.ris.nbrIter.end(), [](int iter) { return iter <= 1; })) {
          if (cm.mas(cm_mod)) {
            std::cout << "Valve status just changed. Do not update" << std::endl;
          }
        } else {
            ris::ris_updater(com_mod, cm_mod, solutions);
        }
        // goto label_11;
      }
    }

    // Saving the TXT files containing average and fluxes (or ECGs)
    #ifdef debug_iterate_solution
    dmsg << "Saving the TXT files containing average and fluxes ..." << std::endl;
    dmsg << "Saving the TXT files containing ECGs ..." << std::endl;
    #endif

    txt_ns::txt(simulation, false, solutions);

    if (com_mod.rmsh.isReqd &&           // remeshing is required...
        cTS % com_mod.rmsh.cpVar == 0) { // ...and this is a time step when the
                                         // solution is saved for remeshing
      #ifdef debug_iterate_solution
      dmsg << "Saving last solution for remeshing." << std::endl;
      #endif
      com_mod.rmsh.rTS = cTS - 1;
      com_mod.rmsh.time = time - dt;
      for (int i = 0; i < com_mod.rmsh.iNorm.size(); i++) {
        com_mod.rmsh.iNorm(i) = com_mod.eq[i].iNorm;
      }

      com_mod.rmsh.A0 = Ao;
      com_mod.rmsh.Y0 = Yo;
      com_mod.rmsh.D0 = Do;
    }

    // Look for a file containg a time step to stop the simulation.
    //
    // stopTrigName = "STOP_SIM"
    //
    auto &stopTrigName = com_mod.stopTrigName;
    int stopTS = 0;

    if (cm.mas(cm_mod)) {
      if (FILE *fp = fopen(stopTrigName.c_str(), "r")) {
        const int count = fscanf(fp, "%d", &stopTS);

        if (count == 0) {
          stopTS = cTS;
        }
        fclose(fp);

      } else {
        stopTS = nTS;
      }
    }

    #ifdef debug_iterate_solution
    dmsg << "cm.bcast(cm_mod, &stopTS)  ..." << std::endl; 
    #endif

    cm.bcast(cm_mod, &stopTS);

    const bool reached_stop_time_step = cTS >= stopTS;
    const bool is_restart_output_step = cTS % com_mod.stFileIncr == 0;

    #ifdef debug_iterate_solution
    dmsg;
    dmsg << "stFileIncr: " << com_mod.stFileIncr;
    dmsg << "reached_stop_time_step: " << reached_stop_time_step;
    dmsg << "is_restart_output_step: " << is_restart_output_step;
    #endif

    // Saving the result to restart bin file
    if (reached_stop_time_step || is_restart_output_step) {
      output::write_restart(simulation, com_mod.timeP, solutions);
    }

    // Writing results into the disk with VTU format
    //
    #ifdef debug_iterate_solution
    dmsg;
    dmsg << "saveVTK: " << com_mod.saveVTK;
    dmsg << "save_vtu: " << save_vtu;
    #endif

    if (save_vtu) {
      vtk_xml::write_vtus(simulation, solutions, /* lAvg = */ false);
    }

    if (com_mod.ibFlag) {
      //CALL IB_OUTCPUT()
    }

    // [HZ] Part related to RIS0D
    if (cEq == 0 && com_mod.ris0DFlag) {
      ris::ris0d_status(com_mod, cm_mod, solutions);
    }

    // [HZ] Part related to unfitted RIS
    // If the valve is active, look at the pressure difference 
    if (com_mod.urisFlag) {
      for (int iUris = 0; iUris < com_mod.nUris; iUris++) {
        com_mod.uris[iUris].cnt++;
        if (com_mod.uris[iUris].clsFlg) {
          uris::uris_meanp(com_mod, cm_mod, iUris, solutions);
          // if (com_mod.uris[iUris].cnt == 1) {
          //   // GOTO 11 // The GOTO Statement in the Fortran code
          // }
        } else {
          uris::uris_meanv(com_mod, cm_mod, iUris, solutions);
        }
        # ifdef debug_iterate_solution
        if (cm.mas(cm_mod)) {
          dmsg << " URIS surface: " + com_mod.uris[iUris].name + ", count: " 
               + std::to_string(com_mod.uris[iUris].cnt) << std::endl;
        }
        # endif
      }

      if (com_mod.mvMsh) {
        uris::uris_update_disp(com_mod, cm_mod, solutions);
      }

      if (cm.mas(cm_mod)) {
        if (save_vtu) {
          uris::uris_write_vtus(com_mod);
        }
      }
    }
    // end RIS/URIS stuff

    if (reached_stop_time_step) {
      break;
    }

    // Solution is stored here before replacing it at next time step
    //
    Ao = An;
    Yo = Yn;

    if (com_mod.dFlag) {
      Do = Dn;
    }
    com_mod.cplBC.xo = com_mod.cplBC.xn;

  } // End of outer loop

  #ifdef debug_iterate_solution
  dmsg << "End of outer loop" << std::endl;
  #endif

  //#ifdef debug_iterate_solution
  //dmsg << "=======  Simulation Finished   ========== " << std::endl;
  //#endif
}


void run_simulation(Simulation* simulation)
{
  iterate_solution(simulation);
}


static void print_version(int rank = -1, int size = 0)
{
#if defined(WITH_TRILINOS) && defined(USE_PETSC)
  const char* configuration = "trilinos-petsc";
#elif defined(WITH_TRILINOS)
  const char* configuration = "trilinos";
#elif defined(USE_PETSC)
  const char* configuration = "petsc";
#else
  const char* configuration = "default";
#endif
  std::cout << "[svMultiPhysics] ";
  if (rank >= 0) {
    std::cout << "rank " << rank << '/' << size << ' ';
  }
  std::cout << "version " << SV_FULL_VERSION
            << " tag " << SV_SOURCE_TAG
            << " commit " << SV_SOURCE_COMMIT
            << " configuration " << configuration << std::endl;
}


static std::string gpu_devices()
{
#if defined(__linux__)
  std::vector<std::string> devices;
  std::error_code error;
  std::filesystem::directory_iterator entry("/sys/bus/pci/devices", error);
  const std::filesystem::directory_iterator end;
  for (; !error && entry != end; entry.increment(error)) {
    std::string pci_class;
    std::string vendor;
    std::string device;
    std::ifstream(entry->path() / "class") >> pci_class;
    if (pci_class.compare(0, 4, "0x03") != 0) {
      continue;
    }
    std::ifstream(entry->path() / "vendor") >> vendor;
    std::ifstream(entry->path() / "device") >> device;
    if (!vendor.empty() && !device.empty()) {
      devices.push_back(entry->path().filename().string() + "=" + vendor + ":" + device);
    }
  }
  if (error) {
    return "unknown";
  }
  if (devices.empty()) {
    return "none";
  }
  std::sort(devices.begin(), devices.end());
  std::ostringstream result;
  for (const auto& device : devices) {
    if (result.tellp() > 0) {
      result << ',';
    }
    result << device;
  }
  return result.str();
#else
  return "unknown";
#endif
}


static std::string architecture_line(int rank, int size)
{
  std::string host = "unknown";
  std::string os = "unknown";
  std::string machine = "unknown";
#if defined(__linux__) || defined(__APPLE__)
  struct utsname system_info;
  if (uname(&system_info) == 0) {
    host = system_info.nodename;
    os = system_info.sysname;
    machine = system_info.machine;
  }
#endif

  std::string cpu_model = "unknown";
#if defined(__linux__)
  std::ifstream cpuinfo("/proc/cpuinfo");
  std::string cpuinfo_line;
  while (std::getline(cpuinfo, cpuinfo_line)) {
    if (cpuinfo_line.compare(0, 10, "model name") == 0) {
      const auto colon = cpuinfo_line.find(':');
      if (colon != std::string::npos) {
        const auto start = cpuinfo_line.find_first_not_of(" \t", colon + 1);
        if (start != std::string::npos) {
          cpu_model = cpuinfo_line.substr(start);
          break;
        }
      }
    }
  }
#elif defined(__APPLE__)
  size_t brand_size = 0;
  if (sysctlbyname("machdep.cpu.brand_string", nullptr, &brand_size, nullptr, 0) == 0 && brand_size > 0) {
    std::string brand(brand_size, '\0');
    if (sysctlbyname("machdep.cpu.brand_string", &brand[0], &brand_size, nullptr, 0) == 0) {
      brand.resize(brand_size - 1);
      cpu_model = brand;
    }
  }
#endif

  const auto logical_cpus = std::thread::hardware_concurrency();
  std::ostringstream line;
  line << "[svMultiPhysics] rank " << rank << '/' << size
       << " architecture host " << host
       << " os " << os << " machine " << machine
       << " cpu " << cpu_model
       << " logical_cpus " << (logical_cpus ? std::to_string(logical_cpus) : "unknown")
       << " node_gpus " << gpu_devices();
  return line.str();
}


static void print_runtime_identity(int rank, int size)
{
  const std::string local_line = architecture_line(rank, size);
  const int local_length = static_cast<int>(local_line.size());
  std::vector<int> lengths(rank == 0 ? size : 0);
  MPI_Gather(&local_length, 1, MPI_INT, lengths.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

  std::vector<int> offsets(rank == 0 ? size : 0);
  int total_length = 0;
  if (rank == 0) {
    for (int i = 0; i < size; ++i) {
      offsets[i] = total_length;
      total_length += lengths[i];
    }
  }
  std::vector<char> gathered(rank == 0 ? total_length : 0);
  MPI_Gatherv(local_line.data(), local_length, MPI_CHAR,
              gathered.data(), lengths.data(), offsets.data(), MPI_CHAR,
              0, MPI_COMM_WORLD);

  if (rank == 0) {
    print_version(rank, size);
    for (int i = 0; i < size; ++i) {
      std::cout.write(gathered.data() + offsets[i], lengths[i]);
      std::cout.put('\n');
    }
    std::cout.flush();
  }
}


/// @brief Run a simulation from the command line using the name of a solver input 
/// XML file as an argument.
//
int main(int argc, char *argv[])
{
  if (argc < 2) {
    std::cout << "[svMultiPhysics] ERROR: The svMultiPhysics program requires the solver input XML file name as an argument." << std::endl;
    exit(1);
  }

  if (std::string(argv[1]) == "--version") {
    print_version();
    return 0;
  }

  // Process extra arguments for XML parameter substitution.
  for (int i = 2; i < argc; i++) {
    std::string str(argv[i]);
    int pos = str.find("=");
    auto name = str.substr(0,pos);
    auto value = str.substr(pos+1,str.size());
  }

  std::cout << std::scientific << std::setprecision(16);

  // Initialize MPI.
  //
  int mpi_rank, mpi_size;
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

  print_runtime_identity(mpi_rank, mpi_size);
  if (std::string(argv[1]) == "--architecture") {
    MPI_Finalize();
    return 0;
  }

#ifdef ENABLE_ARRAY_INDEX_CHECKING
  if (mpi_rank == 0) {
    std::cout << "WARNING: Index checking is enabled" << std::endl;
  }
#endif

  // Create a Simulation object that stores all data structures for a simulation.
  //
  // The MPI prociess rank is set in the cmType::new_cm() method called
  // from the Simulation constructor. 
  //
  auto simulation = new Simulation();
  auto& cm = simulation->com_mod.cm;
  std::string file_name(argv[1]);

  #define n_debug_main
  #ifdef debug_main
  DebugMsg dmsg(__func__, cm.idcm());
  dmsg.banner();
  #endif

  try {
  // Iterate for restarting a simulation after remeshing. 
  //
  while (true) {

    // Read in the solver commands .xml file.
    //
    #ifdef debug_main
    dmsg << "Read files " << " ... ";
    #endif
    read_files(simulation, file_name);
    
    // Distribute data to processors.
    #ifdef debug_main
    dmsg << "Distribute data to processors " << " ... ";
    #endif
    distribute(simulation);

    // Initialize simulation data.
    //
    Vector<double> init_time(3);

    #ifdef debug_main
    dmsg << "Initialize " << " ... ";
    #endif
    initialize(simulation, init_time);

    // Create LinearAlgebra objects for each equation.
    //
    for (int iEq = 0; iEq < simulation->com_mod.nEq; iEq++) {
      auto& eq = simulation->com_mod.eq[iEq];
      add_eq_linear_algebra(simulation->com_mod, eq);
    }

    #ifdef debug_main
    for (int iM = 0; iM < simulation->com_mod.nMsh; iM++) {
      dmsg << "---------- iM " << iM;
      dmsg << "msh[iM].nNo: " << simulation->com_mod.msh[iM].nNo;
      dmsg << "msh[iM].gnNo: " << simulation->com_mod.msh[iM].gnNo;
      dmsg << "msh[iM].nEl: " << simulation->com_mod.msh[iM].nEl;
      dmsg << "msh[iM].gnEl: " << simulation->com_mod.msh[iM].gnEl;
    }
    #endif

    // Run the simulation.
    run_simulation(simulation);

    #ifdef debug_main
    dmsg << "resetSim: " << simulation->com_mod.resetSim;
    #endif

    // Remesh and continue the simulation.
    //
    if (simulation->com_mod.resetSim) {
      #ifdef debug_main
      dmsg << "Calling remesh_restart" << " ..."; 
      #endif
      remesh::remesh_restart(simulation);
      #ifdef debug_main
      dmsg << "Continue the simulation " << " ";
      #endif
    } else {
      break;
    }
  }

   for (int iEq = 0; iEq < simulation->com_mod.nEq; iEq++) {
      auto& eq = simulation->com_mod.eq[iEq];
      finalize_linear_algebra(eq);
    }

  MPI_Finalize();
  return 0;

  } catch (const svmp::ExceptionBase& exception) {
    if (mpi_rank == 0) {
      std::cerr << "[svMultiPhysics] ERROR: The svMultiPhysics program has failed due to unhandled exception." << std::endl;
      std::cerr << exception.what() << std::endl;
    }
    svmp::ExceptionRuntime::abort_mpi_if_needed(EXIT_FAILURE);
    svmp::ExceptionRuntime::finalize_mpi_if_needed();
    return EXIT_FAILURE;
  } catch (const std::exception& exception) {
    if (mpi_rank == 0) {
      std::cerr << "[svMultiPhysics] ERROR: The svMultiPhysics program has failed due to unhandled exception." << std::endl;
      std::cerr << exception.what() << std::endl;
    }
    svmp::ExceptionRuntime::abort_mpi_if_needed(EXIT_FAILURE);
    svmp::ExceptionRuntime::finalize_mpi_if_needed();
    return EXIT_FAILURE;
  } catch (...) {
    if (mpi_rank == 0) {
      std::cerr << "[svMultiPhysics] ERROR: The svMultiPhysics program has failed due to an unknown unhandled exception." << std::endl;
    }
    svmp::ExceptionRuntime::abort_mpi_if_needed(EXIT_FAILURE);
    svmp::ExceptionRuntime::finalize_mpi_if_needed();
    return EXIT_FAILURE;
  }
}

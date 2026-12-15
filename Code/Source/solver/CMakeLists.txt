# Copyright (c) 2014-2015 The Regents of the University of California.
# All Rights Reserved.
#
# Permission is hereby granted, free of charge, to any person obtaining
# a copy of this software and associated documentation files (the
# "Software"), to deal in the Software without restriction, including
# without limitation the rights to use, copy, modify, merge, publish,
# distribute, sublicense, and/or sell copies of the Software, and to
# permit persons to whom the Software is furnished to do so, subject
# to the following conditions:
#
# The above copyright notice and this permission notice shall be included
# in all copies or substantial portions of the Software.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
# IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
# TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
# PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER
# OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
# EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
# PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
# PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
# LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
# NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED True)

include_directories(${SV_SOURCE_DIR}/ThirdParty/eigen/include)
include_directories(${SV_SOURCE_DIR}/ThirdParty/eigen/include/eigen3)
include_directories(${SV_SOURCE_DIR}/ThirdParty/parmetis_internal/simvascular_parmetis_internal/ParMETISLib)
include_directories(${SV_SOURCE_DIR}/ThirdParty/tetgen/simvascular_tetgen)
include_directories(${SV_SOURCE_DIR}/ThirdParty/tinyxml/simvascular_tinyxml)
include_directories(${MPI_C_INCLUDE_PATH})
include_directories(${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/Core)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/FE)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/FE/Common)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/physics/fluid/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/physics/solid/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/physics/thermal/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/physics/porous/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/physics/electrophysiology/include)

# Find Trilinos package if requested
if(SV_USE_TRILINOS)

  # source: https://github.com/trilinos/Trilinos_tutorial/wiki/CMakeFindPackageTrilinosExample

  # It may be required to add a path for Trilinos
  # This can be accomplished by adding the Trilinos
  # -DCMAKE_PREFIX_PATH=~/sfw/Trilinos_build/lib/cmake/Trilinos
  FIND_PACKAGE(Trilinos)

  if(NOT Trilinos_FOUND)
    MESSAGE(FATAL_ERROR "SV_USE_TRILINOS is ON, but Trilinos was not found")
  endif()

  MESSAGE("\nTrilinos found!  Here are the details: ")
  MESSAGE("   Trilinos_DIR = ${Trilinos_DIR}")
  MESSAGE("   Trilinos_VERSION = ${Trilinos_VERSION}")
  MESSAGE("   Trilinos_PACKAGE_LIST = ${Trilinos_PACKAGE_LIST}")
  MESSAGE("   Trilinos_LIBRARIES = ${Trilinos_LIBRARIES}")
  MESSAGE("   Trilinos_INCLUDE_DIRS = ${Trilinos_INCLUDE_DIRS}")
  MESSAGE("   Trilinos_TPL_LIST = ${Trilinos_TPL_LIST}")
  MESSAGE("   Trilinos_TPL_INCLUDE_DIRS = ${Trilinos_TPL_INCLUDE_DIRS}")
  MESSAGE("   Trilinos_TPL_LIBRARIES = ${Trilinos_TPL_LIBRARIES}")
  MESSAGE("   Trilinos_BUILD_SHARED_LIBS = ${Trilinos_BUILD_SHARED_LIBS}")
  MESSAGE("   Trilinos_CXX_COMPILER = ${Trilinos_CXX_COMPILER}")
  MESSAGE("   Trilinos_C_COMPILER = ${Trilinos_C_COMPILER}")
  MESSAGE("   Trilinos_Fortran_COMPILER = ${Trilinos_Fortran_COMPILER}")
  MESSAGE("   Trilinos_CXX_COMPILER_FLAGS = ${Trilinos_CXX_COMPILER_FLAGS}")
  MESSAGE("   Trilinos_C_COMPILER_FLAGS = ${Trilinos_C_COMPILER_FLAGS}")
  MESSAGE("   Trilinos_Fortran_COMPILER_FLAGS = ${Trilinos_Fortran_COMPILER_FLAGS}")
  MESSAGE("   Trilinos_LINKER = ${Trilinos_LINKER}")
  MESSAGE("   Trilinos_EXTRA_LD_FLAGS = ${Trilinos_EXTRA_LD_FLAGS}")
  MESSAGE("   Trilinos_AR = ${Trilinos_AR}")
  MESSAGE("End of Trilinos details\n")

  if(NOT Trilinos_LIBRARIES)
    MESSAGE(FATAL_ERROR "SV_USE_TRILINOS is ON, but Trilinos_LIBRARIES is empty")
  endif()

  # Trilinos packages the solver includes, plus Amesos2, which provides
  # the KLU coarse solver of the MueLu preconditioner. We do not explicitly
  # check for Kokkos, because it might be built outside Trilinos. It is a
  # prerequisite for Tpetra anyways, so if Tpetra is found, Kokkos is available.
  set(SV_REQUIRED_TRILINOS_PACKAGES Teuchos Tpetra Belos Ifpack2 MueLu Xpetra Amesos2)
  set(_missing_trilinos_packages "")
  foreach(_package IN LISTS SV_REQUIRED_TRILINOS_PACKAGES)
    if(NOT _package IN_LIST Trilinos_PACKAGE_LIST)
      list(APPEND _missing_trilinos_packages ${_package})
    endif()
  endforeach()
  if(_missing_trilinos_packages)
    list(JOIN _missing_trilinos_packages ", " _missing_trilinos_packages)
    MESSAGE(FATAL_ERROR "SV_USE_TRILINOS is ON, but the Trilinos at ${Trilinos_DIR} lacks the packages: ${_missing_trilinos_packages}")
  endif()
endif()

# add trilinos flags and defines
if(SV_USE_TRILINOS)
  ADD_DEFINITIONS(-DWITH_TRILINOS)
endif()

# Build with the PETSc linear algebra package.
#
if(NOT "${SV_PETSC_DIR}" STREQUAL "")

   if(NOT EXISTS ${SV_PETSC_DIR})
      message(ERROR "The PETSc directory ${SV_PETSC_DIR} could not be found.")
   endif()

   if(NOT EXISTS "${SV_PETSC_DIR}/include")
      message(ERROR "The PETSc include directory ${SV_PETSC_DIR}/include could not be found.")
   endif()

   if(NOT EXISTS "${SV_PETSC_DIR}/lib")
      message(ERROR "The PETSc library directory ${SV_PETSC_DIR}/lib could not be found.")
   endif()

  set(PETSC_INCLUDE_DIRS "${SV_PETSC_DIR}/include;${SV_PETSC_DIR}/../include")
  find_library(PETSC_LIBRARY_DIRS NAMES petsc libpetsc PATHS "${SV_PETSC_DIR}/lib" NO_DEFAULT_PATH REQUIRED)
  message("\nBuilding with the PETSc package; the include and libraries directories are: ")
  message("  PETSC_LIBRARY_DIRS = ${PETSC_LIBRARY_DIRS}")
  message("  PETSC_INCLUDE_DIRS = ${PETSC_INCLUDE_DIRS}")

  # Set PETSc include and library directories.
  include_directories(${PETSC_INCLUDE_DIRS})
  #link_directories(${PETSC_LIBRARY_DIRS})

  # Set C++ directive to use PETSc.
  ADD_DEFINITIONS(-DUSE_PETSC)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -pedantic -std=c99")

  set(USE_PETSC 1)

else()

  set(USE_PETSC 0)

endif()

if(ENABLE_ARRAY_INDEX_CHECKING)
  ADD_DEFINITIONS(-DENABLE_ARRAY_INDEX_CHECKING)
endif()

# svMultiPhysics requires LAPACK
set(BLA_SIZEOF_INTEGER 4)
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)

# Include VTK either from a local build using SV_LOCAL_VTK_PATH
# or from a default installed version.
#
set(SV_VTK_COMPONENTS CommonCore CommonDataModel CommonMisc FiltersGeometry IOXML)
if("${SV_LOCAL_VTK_PATH}" STREQUAL "")
  find_package(VTK REQUIRED COMPONENTS ${SV_VTK_COMPONENTS})
else()
  find_package(VTK PATHS ${SV_LOCAL_VTK_PATH} NO_DEFAULT_PATH REQUIRED COMPONENTS ${SV_VTK_COMPONENTS})
endif()

include(${VTK_USE_FILE})

set(lib ${SV_LIB_SVFSI_NAME})

# coverage
if(ENABLE_COVERAGE)
  # set compiler flags
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O0 -coverage")

  # find required tools
  find_program(LCOV lcov REQUIRED)
  find_program(GENHTML genhtml REQUIRED)

  # add coverage target
  add_custom_target(coverage
    # gather data
    COMMAND ${LCOV} --directory . --capture --output-file coverage.info --ignore-errors mismatch --rc geninfo_unexecuted_blocks=1
    # exclude externals
    COMMAND ${LCOV} --remove coverage.info -o coverage.info '/usr/*' '/opt/*' "${PROJECT_SOURCE_DIR}/ThirdParty/*" '/Library/*' 'v1/*' --ignore-errors unused
    # generate report
    COMMAND ${GENHTML} --demangle-cpp -o coverage coverage.info
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
endif()

add_subdirectory(Core)
add_subdirectory(common/math)
add_subdirectory(FE/Common)
add_subdirectory(FE/Quadrature)
add_subdirectory(FE/Basis)

set(SVMP_ARCHITECTURE_TARGETS
  svmp_core
  svmp_fe_common
  svmp_math
  svmp_fe_basis
  svmp_fe_quadrature
)

set(CSRCS 
  Array3.h Array3.cpp 
  Array.h Array.cpp
  LinearAlgebra.h LinearAlgebra.cpp
  FsilsLinearAlgebra.h FsilsLinearAlgebra.cpp
  PetscLinearAlgebra.h PetscLinearAlgebra.cpp
  TrilinosLinearAlgebra.h TrilinosLinearAlgebra.cpp
  Tensor4.h Tensor4.cpp
  Vector.h Vector.cpp
  FourierInterpolation.cpp

  lapack_defs.h

  DebugMsg.h 
  Parameters.h Parameters.cpp
  Simulation.h Simulation.cpp
  SimulationLogger.h
  VtkData.h VtkData.cpp

  all_fun.h all_fun.cpp
  baf_ini.h baf_ini.cpp
  bf.h bf.cpp
  cmm.h cmm.cpp
  consts.h consts.cpp
  contact.h contact.cpp
  distribute.h distribute.cpp
  eq_assem.h eq_assem.cpp
  Fibers.h Fibers.cpp
  fsi.h fsi.cpp
  fs.h fs.cpp
  initialize.h initialize.cpp
  Integrator.h Integrator.cpp
  lhsa.h lhsa.cpp
  ls.h ls.cpp
  main.cpp
  mat_fun.h mat_fun.cpp
  mesh.h mesh.cpp
  nn.h nn.cpp
  output.h output.cpp
  load_msh.h load_msh.cpp
  post.h post.cpp
  read_files.h read_files.cpp
  read_msh.h read_msh.cpp
  remesh.h remesh.cpp
  remeshTet.cpp
  PerformanceReporter.h PerformanceReporter.cpp
  RuntimeIdentity.h RuntimeIdentity.cpp
  SimulationTimings.h SimulationTimings.cpp
  prestrain.h prestrain.cpp
  set_bc.h set_bc.cpp
  svZeroD_interface.h svZeroD_interface.cpp
  svOneD_interface.h svOneD_interface.cpp
  txt.h txt.cpp
  utils.h utils.cpp
  vtk_xml.h vtk_xml.cpp
  vtk_xml_parser.h vtk_xml_parser.cpp
  ris.h ris.cpp
  uris.h uris.cpp

  CepMod.h CepMod.cpp
  ChnlMod.h ChnlMod.cpp
  CmMod.h CmMod.cpp
  ComMod.h ComMod.cpp
  Timer.h
  ArtificialNeuralNetMaterial.h ArtificialNeuralNetMaterial.cpp

  physics/fluid/include/fluid/fluid.h physics/fluid/src/fluid.cpp
  physics/fluid/include/fluid/stokes.h physics/fluid/src/stokes.cpp
  physics/fluid/src/fluid_viscosity.cpp physics/fluid/src/viscosity_props.h

  physics/solid/include/solid/sv_struct.h physics/solid/src/sv_struct.cpp
  physics/solid/include/solid/ustruct.h physics/solid/src/ustruct.cpp
  physics/solid/include/solid/l_elas.h physics/solid/src/l_elas.cpp
  physics/solid/include/solid/shells.h physics/solid/src/shells.cpp
  physics/solid/include/solid/mat_models.h physics/solid/src/mat_models.cpp
  physics/solid/src/solid_viscosity.cpp physics/solid/src/viscosity_props.h

  physics/thermal/include/thermal/heats.h physics/thermal/src/heats.cpp
  physics/thermal/include/thermal/heatf.h physics/thermal/src/heatf.cpp

  physics/porous/include/porous/darcy.h physics/porous/src/darcy.cpp

  physics/electrophysiology/include/electrophysiology/cep.h physics/electrophysiology/src/cep.cpp
  physics/electrophysiology/include/electrophysiology/cep_ion.h physics/electrophysiology/src/cep_ion.cpp
  physics/electrophysiology/include/electrophysiology/IonicModel.h physics/electrophysiology/src/IonicModel.cpp
  physics/electrophysiology/src/IonicModelAlievPanfilov.h physics/electrophysiology/src/IonicModelAlievPanfilov.cpp
  physics/electrophysiology/src/IonicModelBuenoOrovio.h physics/electrophysiology/src/IonicModelBuenoOrovio.cpp
  physics/electrophysiology/src/IonicModelFitzHughNagumo.h physics/electrophysiology/src/IonicModelFitzHughNagumo.cpp
  physics/electrophysiology/src/IonicModelTTP.h physics/electrophysiology/src/IonicModelTTP.cpp

  ActiveStress.cpp
  ActiveStressUniformSteady.cpp
  ActiveStressUniformUnsteady.cpp
  ActiveStressODE.cpp
  ActiveStressNashPanfilov.cpp
  ActiveStressRegazzoni.cpp
  ActiveStressLandNiederer.cpp

  SPLIT.c

  svZeroD_interface/LPNSolverInterface.h svZeroD_interface/LPNSolverInterface.cpp
  svOneD_interface/OneDSolverInterface.h svOneD_interface/OneDSolverInterface.cpp

  BoundaryCondition.h BoundaryCondition.cpp
  RobinBoundaryCondition.h RobinBoundaryCondition.cpp
  CoupledBoundaryCondition.h CoupledBoundaryCondition.cpp
)

  # Set PETSc interace code.
  #if(USE_PETSC)
  #   set(CSRCS ${CSRCS} petsc_linear_solver.h petsc_linear_solver.c)
  #endif()

if(SV_USE_TRILINOS)
  #set(CSRCS ${CSRCS} trilinos_linear_solver.cpp)

  # trilinos directories and libraries
  include_directories(${Trilinos_TPL_INCLUDE_DIRS})
  include_directories(${Trilinos_INCLUDE_DIRS})
  link_directories(${Trilinos_LIBRARY_DIRS})
  link_directories(${Trilinos_TPL_LIBRARY_DIRS})
endif()

simvascular_add_executable(${SV_MULTIPHYSICS_EXE}
  SRCS ${CSRCS}
  DEV_SCRIPT_NAME "mysvmultiphysics"
  INSTALL_SCRIPT_NAME "svmultiphysics"
  INSTALL_COMP CoreExecutables
  INSTALL_DESTINATION ${SV_INSTALL_RUNTIME_DIR})

target_compile_definitions(${SV_MULTIPHYSICS_EXE} PRIVATE SV_CMAKE_BUILD_TYPE="$<CONFIG>")

target_link_libraries(${SV_MULTIPHYSICS_EXE}
  ${SVMP_ARCHITECTURE_TARGETS}
  ${GLOBAL_LIBRARIES}
  ${INTELRUNTIME_LIBRARIES}
  ${ZLIB_LIBRARY}
  ${BLAS_LIBRARIES}
  ${LAPACK_LIBRARIES}
  ${METIS_SVFSI_LIBRARY_NAME}
  ${PARMETIS_INTERNAL_LIBRARY_NAME}
  ${TETGEN_LIBRARY_NAME}
  ${TINYXML_LIBRARY_NAME}
  ${SV_LIB_LINEAR_SOLVER_NAME}${SV_MPI_NAME_EXT}
  ${VTK_LIBRARIES}
  )

set(_sv_multiphysics_rpath_libraries ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
set(_sv_multiphysics_rpath_dirs)
foreach(_sv_multiphysics_rpath_library IN LISTS _sv_multiphysics_rpath_libraries)
  if(IS_ABSOLUTE "${_sv_multiphysics_rpath_library}")
    get_filename_component(_sv_multiphysics_rpath_dir "${_sv_multiphysics_rpath_library}" DIRECTORY)
    list(APPEND _sv_multiphysics_rpath_dirs "${_sv_multiphysics_rpath_dir}")
  endif()
endforeach()
set(_sv_multiphysics_runtime_libraries)
foreach(_sv_multiphysics_runtime_library libstdc++.so libgfortran.so libquadmath.so libgcc_s.so)
  execute_process(
    COMMAND ${CMAKE_CXX_COMPILER} -print-file-name=${_sv_multiphysics_runtime_library}
    OUTPUT_VARIABLE _sv_multiphysics_runtime_library_path
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  if(IS_ABSOLUTE "${_sv_multiphysics_runtime_library_path}")
    get_filename_component(_sv_multiphysics_runtime_library_dir "${_sv_multiphysics_runtime_library_path}" DIRECTORY)
    list(APPEND _sv_multiphysics_runtime_libraries "${_sv_multiphysics_runtime_library_path}")
    list(APPEND _sv_multiphysics_rpath_dirs "${_sv_multiphysics_runtime_library_dir}")
  endif()
endforeach()
if(_sv_multiphysics_runtime_libraries)
  target_link_libraries(${SV_MULTIPHYSICS_EXE} ${_sv_multiphysics_runtime_libraries})
endif()
if(_sv_multiphysics_rpath_dirs)
  list(REMOVE_DUPLICATES _sv_multiphysics_rpath_dirs)
  set_property(TARGET ${SV_MULTIPHYSICS_EXE} APPEND PROPERTY INSTALL_RPATH "${_sv_multiphysics_rpath_dirs}")
endif()

# extra MPI libraries only if there are not set to NOT_FOUND or other null
if(SV_MPI_EXTRA_LIBRARY)
  target_link_libraries(${SV_MULTIPHYSICS_EXE} ${SV_MPI_EXTRA_LIBRARY})
endif()

if(SV_USE_TRILINOS)
  target_link_libraries(${SV_MULTIPHYSICS_EXE} ${Trilinos_LIBRARIES} ${Trilinos_TPL_LIBRARIES})
endif()

if(USE_PETSC)
  target_link_libraries(${SV_MULTIPHYSICS_EXE} ${PETSC_LIBRARY_DIRS})
endif()

# unit tests and Google Test
if(ENABLE_UNIT_TEST)

  # link pthread on ubuntu20
  find_package(Threads REQUIRED)
  include(FetchContent)
  # install Google Test
  #if(NOT TARGET gtest_main AND NOT TARGET gtest)
  FetchContent_Declare(
          googletest
          GIT_REPOSITORY https://github.com/google/googletest.git
          GIT_TAG v1.17.0
  )
  FetchContent_MakeAvailable(googletest)

  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND CMAKE_CXX_STANDARD GREATER_EQUAL 20)
    foreach(GTEST_TARGET gtest gtest_main gmock gmock_main)
      if(TARGET ${GTEST_TARGET})
        target_compile_options(${GTEST_TARGET} PRIVATE -std=gnu++17)
      endif()
    endforeach()
  endif()
  #endif()

  enable_testing()
  include(GoogleTest)

  # add test.cpp for unit test

  # Automatically find all test files under unitTests directory
  file(GLOB_RECURSE TEST_SOURCES 
    "../../../tests/unitTests/*.cpp"
  )
  list(LENGTH TEST_SOURCES TEST_SOURCES_COUNT)
  message(STATUS "Found ${TEST_SOURCES_COUNT} test files")
  foreach(TEST_SOURCE ${TEST_SOURCES})
    # Print the file being copied for debugging
    message(STATUS "TEST_SOURCE: ${TEST_SOURCE}")
  endforeach()  
  
  list(REMOVE_ITEM CSRCS "main.cpp")
  list(APPEND CSRCS ${TEST_SOURCES})

  # include source files (same as what svMultiPhysics does except for main.cpp)
  add_executable(run_all_unit_tests ${CSRCS})
  target_compile_definitions(run_all_unit_tests PRIVATE SV_CMAKE_BUILD_TYPE="$<CONFIG>")
  target_include_directories(run_all_unit_tests PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/physics/electrophysiology/src)
  
  if(SV_USE_TRILINOS)
    target_link_libraries(run_all_unit_tests ${Trilinos_LIBRARIES} ${Trilinos_TPL_LIBRARIES})
  endif()

  if(USE_PETSC)
    target_link_libraries(run_all_unit_tests ${PETSC_LIBRARY_DIRS})
  endif()

  # libraries
  target_link_libraries(run_all_unit_tests
    ${SVMP_ARCHITECTURE_TARGETS}
    ${GLOBAL_LIBRARIES}
    ${INTELRUNTIME_LIBRARIES}
    ${ZLIB_LIBRARY}
    ${BLAS_LIBRARIES}
    ${LAPACK_LIBRARIES}
    ${METIS_SVFSI_LIBRARY_NAME}
    ${PARMETIS_INTERNAL_LIBRARY_NAME}
    ${TETGEN_LIBRARY_NAME}
    ${TINYXML_LIBRARY_NAME}
    ${SV_LIB_LINEAR_SOLVER_NAME}${SV_MPI_NAME_EXT}
    ${VTK_LIBRARIES}
  )

  # link Google Test
  target_link_libraries(
    run_all_unit_tests
    gtest
    GTest::gtest_main 
    Threads::Threads
  )

  # Define the path to the unit-test reference-data directory as a preprocessor
  # macro.
  target_compile_definitions(run_all_unit_tests PRIVATE
    UNIT_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../../../tests/unitTests/reference_data"
  )

  # gtest_discover_tests(runUnitTest)
  add_test(NAME all_unit_tests COMMAND run_all_unit_tests)

endif()

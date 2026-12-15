// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

// The 'output_props_map' map defined here sets equation 
// output properties from the given OutputNameType.
//

#include <tuple>

/// @brief The 'OutputProps' tuple stores data for the 'outputType' object for
///
///   output.grp - The group that this belong to (one of outType_)
///   output.o - Offset from the first index
///   output.l - Length of the outputed variable 
///   output.name - The name to be used for the output and also in input file
//
using OutputProps = std::tuple<consts::OutputGroupType, int, int, std::string>; 

/// @brief Reproduces Fortran READOUTPUTS.
//
std::map<consts::OutputNameType, OutputProps> output_props_map = 
{
  //                                    ------------------------------------------------------------------------------------------------
  //                                                    output group                          o    l              name
  //                                    ------------------------------------------------------------------------------------------------
  {OutputNameType::absVelocity,         std::make_tuple(OutputGroupType::absV,                0,   nsd,           "Absolute_velocity") },
  {OutputNameType::acceleration,        std::make_tuple(OutputGroupType::acceleration,        0,   nsd,           "Acceleration") },
  {OutputNameType::cauchy,              std::make_tuple(OutputGroupType::cauchy,              0,   com_mod.nsymd, "Cauchy_stress") },

  {OutputNameType::CGInv1,              std::make_tuple(OutputGroupType::I1,                  0,   1,             "CG_Strain_Trace") },
  {OutputNameType::CGstrain,            std::make_tuple(OutputGroupType::CGstrain,            0,   com_mod.nsymd, "CG_Strain") },

  {OutputNameType::defGrad,             std::make_tuple(OutputGroupType::defGrad,             0,   nsd*nsd,       "Def_grad") },
  {OutputNameType::displacement,        std::make_tuple(OutputGroupType::displacement,        0,   nsd,           "Displacement") },
  {OutputNameType::divergence,          std::make_tuple(OutputGroupType::divV,                0,   1,             "Divergence") },
  {OutputNameType::energyFlux,          std::make_tuple(OutputGroupType::eFlx,                0,   nsd,           "Energy_flux") },

  {OutputNameType::fibAlign,            std::make_tuple(OutputGroupType::fA,                  0,   1,             "Fiber_alignment") },
  {OutputNameType::fibDir,              std::make_tuple(OutputGroupType::fN,                  0,   nsd,           "Fiber_direction") },
  {OutputNameType::fibStrn,             std::make_tuple(OutputGroupType::fS,                  0,   1,             "Fiber_shortening") },
  {OutputNameType::fibStretch,          std::make_tuple(OutputGroupType::fibStretch,          0,   1,             "Fiber_stretch") },
  {OutputNameType::fibStretchRate,      std::make_tuple(OutputGroupType::fibStretchRate,      0,   1,             "Fiber_stretch_rate") },
  {OutputNameType::activeTensionFibers, std::make_tuple(OutputGroupType::activeTensionFibers, 0,   1,             "Active_tension_fibers") },
  {OutputNameType::activeTensionSheets, std::make_tuple(OutputGroupType::activeTensionSheets, 0,   1,             "Active_tension_sheets") },
  {OutputNameType::activeTensionNormal, std::make_tuple(OutputGroupType::activeTensionNormal, 0,   1,             "Active_tension_normal") },

  {OutputNameType::heatFlux,            std::make_tuple(OutputGroupType::hFlx,                0,   nsd,           "Heat_flux") },
  {OutputNameType::integ,               std::make_tuple(OutputGroupType::integral,            0,   1,             nsd == 2 ?  "Area" : "Volume") },
  {OutputNameType::jacobian,            std::make_tuple(OutputGroupType::jacobian,            0,   1,             "Jacobian") },
  {OutputNameType::mises,               std::make_tuple(OutputGroupType::mises,               0,   1,             "VonMises_stress") },
  {OutputNameType::pressure,            std::make_tuple(OutputGroupType::unknowns,            nsd, 1,             "Pressure") },
  {OutputNameType::strain,              std::make_tuple(OutputGroupType::strain,              0,   com_mod.nsymd, "Strain") },
  {OutputNameType::strainInv,           std::make_tuple(OutputGroupType::stInv,               0,   nsd,           "Strain_invariants") },
  {OutputNameType::stress,              std::make_tuple(OutputGroupType::stress,              0,   com_mod.nsymd, "Stress") },
  {OutputNameType::temperature,         std::make_tuple(OutputGroupType::unknowns,            0,   1,             "Temperature") },
  {OutputNameType::traction,            std::make_tuple(OutputGroupType::trac,                0,   nsd,           "Traction") },
  {OutputNameType::velocity,            std::make_tuple(OutputGroupType::unknowns,            0,   nsd,           "Velocity") },
  {OutputNameType::viscosity,           std::make_tuple(OutputGroupType::Visc,                0,   1,             "Viscosity") },
  {OutputNameType::voltage,             std::make_tuple(OutputGroupType::unknowns,            0,   1,             "Membrane_potential") },
  {OutputNameType::vortex,              std::make_tuple(OutputGroupType::vortex,              0,   1,             "Vortex") },
  {OutputNameType::vorticity,           std::make_tuple(OutputGroupType::vort,                0,   maxNSD,        "Vorticity") },
  {OutputNameType::WSS,                 std::make_tuple(OutputGroupType::WSS,                 0,   maxNSD,        "WSS") },
  {OutputNameType::darcyPressure,       std::make_tuple(OutputGroupType::unknowns,            0,   1,             "Darcy_pressure") },
  {OutputNameType::darcyFlux,           std::make_tuple(OutputGroupType::darcyFlux,           0,   nsd,           "Darcy_flux") }
};

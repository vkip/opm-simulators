// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 *
 * \copydoc Opm::FlowProblem
 */
#ifndef OPM_FLOW_PROBLEM_PARAMETERS_HPP
#define OPM_FLOW_PROBLEM_PARAMETERS_HPP

#include <opm/input/eclipse/Parser/ParserKeywords/E.hpp>

namespace Opm::Parameters {

// Enable partial compensation of systematic mass losses via
// the source term of the next time step
struct EnableDriftCompensation { static constexpr bool value = false; };

// Enable compensation of systematic mass losses in
// the sequential energy equation
struct EnableDriftCompensationTemp { static constexpr bool value = true; };

// implicit or explicit pressure in rock compaction
struct ExplicitRockCompaction { static constexpr bool value = false; };

// Whether or not to check saturation function consistency requirements.
struct CheckSatfuncConsistency { static constexpr bool value = true; };

// Allow numerical aquifers which connect cells of different equilibration
// regions that are not in hydrostatic equilibrium with each other.
struct AllowInconsistentAquiferEquilibration { static constexpr bool value = false; };

// Maximum number of reported failures for each saturation function
// consistency check.
struct NumSatfuncConsistencySamplePoints { static constexpr int value = 5; };

// Parameterize equilibration accuracy
struct NumPressurePointsEquil
{ static constexpr int value = ParserKeywords::EQLDIMS::DEPTH_NODES_P::defaultValue; };

struct OutputMode { static constexpr auto value = "all"; };

// The frequency of writing restart (*.ers) files. This is the number of time steps
// between writing restart files
struct RestartWritingInterval { static constexpr int value = 0xffffff; }; // disable

// Path to the config file containing all Hybrid Newton parameters
struct HybridNewtonConfigFile { static constexpr auto value = "hybridNewtonConfig.json"; };

// Wheter or not to use Hybrid Newton nonlinear preconditioning
struct UseHybridNewton { static constexpr bool value = false; };

// Conserve inner energy instead of enthalpy even if THERMAL is used
struct ConserveInnerEnergyThermal { static constexpr bool value = false; };

// Feed the geomechanical pore-volume change back into the flow equations
// (rockMechPoroChange).  Default on for the TPSA solver (its native
// behaviour); mechanics problems without this feedback register the same
// parameter with default off, so backend comparisons can run with identical
// coupling.
struct MechPorosityCoupling { static constexpr bool value = true; };

// Minimum time, in DAYS, between consecutive parent summary samples written to
// the .FLUX file by a DUMPFLUX run.  Every time step is sampled unless doing so
// would place the sample within this interval of the previous one; report step
// boundaries are always sampled.  Zero samples every time step.
template<class Scalar>
struct FluxSummaryMinIntervalBetweenSamples { static constexpr Scalar value = 1.0; };

// Minimum time, in DAYS, between consecutive sector boundary records written to
// the .FLUX file by a DUMPFLUX run.  Every time step is written unless doing so
// would place the record within this interval of the previous one; report step
// boundaries are always written.  Zero writes every time step.
template<class Scalar>
struct FluxBoundaryMinIntervalBetweenSamples { static constexpr Scalar value = 1.0; };

// Write sector boundary data once per report step rather than per time step.
// This is the behaviour of earlier versions and is generally less accurate for
// models whose boundary flow varies within a report step.
struct FluxBoundaryReportStepsOnly { static constexpr bool value = false; };

// Interpolate a USEFLUX run's pressure-mode boundary state linearly in time
// between consecutive records, rather than holding each record's state over
// the whole interval it covers.
struct FluxBoundaryInterpolate { static constexpr bool value = true; };

// The exterior temperature of a USEFLUX run's pressure-mode boundary faces:
// "parent" (the FLUX file's FLXTEMP, or the boundary cell's initial
// temperature where the file has none), "initial" (always the boundary cell's
// initial temperature) or "column" (a heat-loss column behind each face).
struct FluxBoundaryTemperature { static constexpr auto value = "parent"; };

// Warn when a USEFLUX boundary cell whose exterior temperature is not the
// parent's has moved further than this [K] from its initial temperature.
template<class Scalar>
struct FluxBoundaryTemperatureWarning { static constexpr Scalar value = 5.0; };

// Heat-loss columns behind the grid's boundary faces in these directions,
// comma separated: X-, X+, Y-, Y+, Z-, Z+ (or I/J/K). Empty for none. A face
// with a BCCON condition conducts while BCPROP keeps it closed to flow.
struct HeatLossFaces { static constexpr auto value = ""; };

// Give heat-loss columns also to faces towards inactive cells inside the grid,
// not only to the outermost active cell's face on each grid line.
struct HeatLossInteriorFaces { static constexpr bool value = false; };
struct HeatLossColumnAdvection { static constexpr bool value = false; };

// Cells per heat-loss column, and the ratio of neighbouring cells' sizes.
struct HeatLossColumnCells { static constexpr int value = 20; };
template<class Scalar>
struct HeatLossColumnGrowth { static constexpr Scalar value = 1.3; };

// Length of a heat-loss column [m]; zero for five diffusion lengths over the
// whole schedule.
template<class Scalar>
struct HeatLossColumnLength { static constexpr Scalar value = 0.0; };

// Thermal conductivity [W/(m K)] and volumetric heat capacity [J/(m3 K)] of
// the rock in the heat-loss columns; negative for the boundary cell's own, at
// its initial state.
template<class Scalar>
struct HeatLossThermalConductivity { static constexpr Scalar value = -1.0; };
template<class Scalar>
struct HeatLossHeatCapacity { static constexpr Scalar value = -1.0; };

} // namespace Opm::Parameters

namespace Opm {

template<class Scalar>
void registerFlowProblemParameters();

}

#endif // OPM_FLOW_PROBLEM_PARAMETERS_HPP

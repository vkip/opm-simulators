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

#include <config.h>
#include <opm/simulators/flow/FlowProblemParameters.hpp>

#include <opm/models/common/multiphasebaseparameters.hh>
#include <opm/models/nonlinear/newtonmethodparams.hpp>
#include <opm/models/utils/parametersystem.hpp>

#include <opm/simulators/flow/EclWriter.hpp>

#if HAVE_DAMARIS
#include <opm/simulators/flow/DamarisParameters.hpp>
#endif

namespace Opm {

template<class Scalar>
void registerFlowProblemParameters()
{
    Parameters::Register<Parameters::EnableWriteAllSolutions>
       ("Write all solutions to disk instead of only the ones for the "
        "report steps");
#if HAVE_DAMARIS
    Parameters::Register<Parameters::EnableDamarisOutput>
        ("Write a specific variable using Damaris in a separate core");
#endif
    Parameters::Register<Parameters::EclOutputDoublePrecision>
        ("Tell the output writer to use double precision. Useful for 'perfect' restarts");
    Parameters::Register<Parameters::RestartWritingInterval>
        ("The frequencies of which time steps are serialized to disk");

    Parameters::Register<Parameters::EnableDriftCompensation>
        ("Enable partial compensation of systematic mass losses via "
         "the source term of the next time step");
    Parameters::Register<Parameters::EnableDriftCompensationTemp>
        ("Enable compensation of systematic mass losses "
         "in the energy equation (only TEMP option)");
    Parameters::Register<Parameters::OutputMode>
        ("Specify which messages are going to be printed. "
         "Valid values are: none, log, all (default)");
    Parameters::Register<Parameters::NumPressurePointsEquil>
        ("Number of pressure points (in each direction) in tables used for equilibration");
    Parameters::Hide<Parameters::NumPressurePointsEquil>(); // Users will typically not need to modify this parameter..
    Parameters::Register<Parameters::ExplicitRockCompaction>
        ("Use pressure from end of the last time step when evaluating rock compaction");
    Parameters::Hide<Parameters::ExplicitRockCompaction>(); // Users will typically not need to modify this parameter..

    Parameters::Register<Parameters::CheckSatfuncConsistency>
        ("Whether or not to check saturation function consistency requirements");

    Parameters::Register<Parameters::AllowInconsistentAquiferEquilibration>
        ("Allow the simulation to start when numerical aquifers connect cells of "
         "different equilibration regions (EQLNUM) which are not in hydrostatic "
         "equilibrium with each other, giving an initial transient. "
         "Otherwise the simulation stops and the deck changes resolving this are reported.");

    Parameters::Register<Parameters::NumSatfuncConsistencySamplePoints>
        ("Maximum number of reported failures for each individual saturation function consistency check");

    Parameters::Register<Parameters::HybridNewtonConfigFile>
        ("JSON Config file path for Hybrid Newton");

    Parameters::Register<Parameters::UseHybridNewton>
        ("Wheter or not to use Hybrid Newton");
    Parameters::Register<Parameters::ConserveInnerEnergyThermal>
        ("Conserve inner energy and not enthalpy "
         "even if THERMAL is used.");
    Parameters::Register<Parameters::EnableStateRollback>
        ("Enable in-memory state snapshotting and restoration on unconverged Newton iterations and chopped time steps");

    Parameters::Register<Parameters::FluxBoundaryTemperature>
        ("In a thermal USEFLUX run, the exterior temperature of the pressure-mode "
         "boundary faces: 'parent' (the FLUX file's FLXTEMP, or the boundary cell's "
         "initial temperature where the file has none), 'initial' (the boundary "
         "cell's initial temperature) or 'column' (a heat-loss column behind each "
         "side of a boundary cell with faces, non-neighbour connections included, "
         "see --heat-loss-faces)");
    Parameters::Register<Parameters::FluxBoundaryTemperatureWarning<Scalar>>
        ("Warn when a USEFLUX boundary cell whose exterior temperature is not the "
         "parent's has moved further than this from its initial temperature [K]");
    Parameters::Register<Parameters::HeatLossFaces>
        ("Thermal runs: conduct heat into rock outside the model, through a 1D "
         "column behind every boundary face of the grid in these directions, comma "
         "separated: X-, X+, Y-, Y+, Z-, Z+ (Z- is the top where depth grows with "
         "K), on the outermost active cell of each grid line. A face with a BCCON "
         "condition conducts while BCPROP keeps it closed to flow (NONE); faces "
         "with USEFLUX data are left to --flux-boundary-temperature, and in a "
         "USEFLUX run faces where the sector meets the parent through a "
         "non-neighbour connection, such as a fault with throw, get none but "
         "from --flux-boundary-temperature=column. Fully "
         "implicit (THERMAL) and sequential (TEMP) thermal runs. Empty for none");
    Parameters::Register<Parameters::HeatLossColumnAdvection>
        ("With --flux-boundary-temperature=column, the fluid that crosses a USEFLUX "
         "face flows through its heat-loss column too, carrying its heat: what flows "
         "out of the sector heats or cools the rock beyond, and what flows back in "
         "brings that rock's temperature. For a FLUX file without temperatures, "
         "from a parent without them. The columns may need to be longer than the "
         "default, see --heat-loss-column-length");
    Parameters::Register<Parameters::HeatLossInteriorFaces>
        ("Give heat-loss columns also to boundary faces towards inactive cells "
         "inside the grid, such as either side of a layer removed by MINPV or "
         "ACTNUM without PINCH. By default only the outermost active cell on each grid line, in "
         "each direction of --heat-loss-faces, gets one");
    Parameters::Register<Parameters::HeatLossColumnCells>
        ("Number of cells in each heat-loss column");
    Parameters::Register<Parameters::HeatLossColumnGrowth<Scalar>>
        ("Ratio of the sizes of neighbouring cells in a heat-loss column, from "
         "the face outwards");
    Parameters::Register<Parameters::HeatLossColumnLength<Scalar>>
        ("Length of the heat-loss columns [m]; 0 for five thermal diffusion "
         "lengths over the whole schedule");
    Parameters::Register<Parameters::HeatLossThermalConductivity<Scalar>>
        ("Thermal conductivity of the rock in the heat-loss columns [W/(m K)]; "
         "negative for the boundary cell's own");
    Parameters::Register<Parameters::HeatLossHeatCapacity<Scalar>>
        ("Volumetric heat capacity of the rock in the heat-loss columns "
         "[J/(m3 K)]; negative for the boundary cell's own, fluids included");

    // By default, stop it after the universe will probably have stopped
    // to exist. (the ECL problem will finish the simulation explicitly
    // after it simulated the last episode specified in the deck.)
    Parameters::SetDefault<Parameters::EndTime<Scalar>>(1e100);
    // The chosen value means that the size of the first time step is the
    // one of the initial episode (if the length of the initial episode is
    // not millions of trillions of years, that is...)
    Parameters::SetDefault<Parameters::InitialTimeStepSize<Scalar>>(3600*24);
    // Disable the VTK output by default for this problem ...
    Parameters::SetDefault<Parameters::EnableVtkOutput>(false);
    // the cache for intensive quantities can be used for ECL problems and also yields a
    // decent speedup...
    Parameters::SetDefault<Parameters::EnableIntensiveQuantityCache>(true);
    // the cache for the storage term can also be used and also yields a decent speedup
    Parameters::SetDefault<Parameters::EnableStorageCache>(true);
    // the default for the allowed volumetric error for oil per second
    Parameters::SetDefault<Parameters::NewtonTolerance<Scalar>>(1e-2);
    Parameters::SetDefault<Parameters::EnableGravity>(true);

    Parameters::SetDefault<Parameters::ConserveInnerEnergyThermal>(false);
}

template void registerFlowProblemParameters<double>();

#if FLOW_INSTANTIATE_FLOAT
template void registerFlowProblemParameters<float>();
#endif

}

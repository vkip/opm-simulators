/*
  Copyright 2015 SINTEF ICT, Applied Mathematics.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/

#include <config.h>
#include <opm/simulators/flow/BlackoilModelParameters.hpp>

#include <opm/simulators/linalg/FlowLinearSolverParameters.hpp>

#include <opm/models/discretization/common/fvbaseparameters.hh>

#include <opm/models/nonlinear/newtonmethodparams.hpp>

#include <opm/models/utils/parametersystem.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {

// Given on the command line (or in a parameter file) with an effect: a boolean
// option given as false is harmless wherever it does not apply.
template <class Param>
bool givenOn()
{
    if (!Opm::Parameters::IsSet<Param>()) {
        return false;
    }
    if constexpr (std::is_same_v<std::remove_const_t<decltype(Param::value)>, bool>) {
        return Opm::Parameters::Get<Param>();
    }
    return true;
}

template <class Param>
void requireNewton(const bool newton, const char* option, std::vector<std::string>& errors)
{
    if (!newton && givenOn<Param>()) {
        errors.push_back(fmt::format("{} applies only to --network-solver=newton or "
                                     "newton-hybrid", option));
    }
}

} // Anonymous namespace

namespace Opm {

template<class Scalar>
BlackoilModelParameters<Scalar>::BlackoilModelParameters()
{
    if (const auto error = applyNetworkSolverDefaults(); !error.empty()) {
        throw std::invalid_argument(error);
    }

    dbhp_max_rel_ = Parameters::Get<Parameters::DbhpMaxRel<Scalar>>();
    dwell_fraction_max_ = Parameters::Get<Parameters::DwellFractionMax<Scalar>>();
    inj_mult_osc_threshold_ = Parameters::Get<Parameters::InjMultOscThreshold<Scalar>>();
    inj_mult_damp_mult_ = Parameters::Get<Parameters::InjMultDampMult<Scalar>>();
    inj_mult_min_damp_factor_ = Parameters::Get<Parameters::InjMultMinDampFactor<Scalar>>();
    max_residual_allowed_ = Parameters::Get<Parameters::MaxResidualAllowed<Scalar>>();
    relaxed_max_pv_fraction_ = Parameters::Get<Parameters::RelaxedMaxPvFraction<Scalar>>();
    tolerance_mb_ = Parameters::Get<Parameters::ToleranceMb<Scalar>>();
    tolerance_mb_relaxed_ = std::max(tolerance_mb_, Parameters::Get<Parameters::ToleranceMbRelaxed<Scalar>>());
    tolerance_energy_balance_ = Parameters::Get<Parameters::ToleranceEnergyBalance<Scalar>>();
    tolerance_energy_balance_relaxed_ = std::max(tolerance_energy_balance_, Parameters::Get<Parameters::ToleranceEnergyBalanceRelaxed<Scalar>>());
    tolerance_cnv_ = Parameters::Get<Parameters::ToleranceCnv<Scalar>>();
    tolerance_cnv_relaxed_ = std::max(tolerance_cnv_, Parameters::Get<Parameters::ToleranceCnvRelaxed<Scalar>>());
    tolerance_cnv_energy_ = Parameters::Get<Parameters::ToleranceCnvEnergy<Scalar>>();
    tolerance_cnv_energy_relaxed_ = std::max(tolerance_cnv_energy_, Parameters::Get<Parameters::ToleranceCnvEnergyRelaxed<Scalar>>());
    tolerance_max_dp_ = Parameters::Get<Parameters::ToleranceMaxDp<Scalar>>();
    tolerance_max_ds_ = Parameters::Get<Parameters::ToleranceMaxDs<Scalar>>();
    tolerance_max_drs_ = Parameters::Get<Parameters::ToleranceMaxDrs<Scalar>>();
    tolerance_max_drv_ = Parameters::Get<Parameters::ToleranceMaxDrv<Scalar>>();
    tolerance_wells_ = Parameters::Get<Parameters::ToleranceWells<Scalar>>();
    tolerance_well_control_ = Parameters::Get<Parameters::ToleranceWellControl<Scalar>>();
    max_welleq_iter_ = Parameters::Get<Parameters::MaxWelleqIter>();
    use_multisegment_well_ = Parameters::Get<Parameters::UseMultisegmentWell>();
    tolerance_pressure_ms_wells_ = Parameters::Get<Parameters::TolerancePressureMsWells<Scalar>>();
    relaxed_tolerance_flow_well_ = Parameters::Get<Parameters::RelaxedWellFlowTol<Scalar>>();
    relaxed_tolerance_pressure_ms_well_ = Parameters::Get<Parameters::RelaxedPressureTolMsw<Scalar>>();
    max_pressure_change_ms_wells_ = Parameters::Get<Parameters::MaxPressureChangeMsWells<Scalar>>();
    max_inner_iter_ms_wells_ = Parameters::Get<Parameters::MaxInnerIterMsWells>();
    strict_inner_iter_wells_ = Parameters::Get<Parameters::StrictInnerIterWells>();
    strict_outer_iter_wells_ = Parameters::Get<Parameters::StrictOuterIterWells>();
    regularization_factor_wells_ = Parameters::Get<Parameters::RegularizationFactorWells<Scalar>>();
    relaxation_reduction_ms_wells_ = Parameters::Get<Parameters::RelaxationReductionMsWells<Scalar>>();
    min_relaxation_factor_ms_wells_ = Parameters::Get<Parameters::MinRelaxationFactorMsWells<Scalar>>();
    max_cycle_period_ms_wells_ = Parameters::Get<Parameters::MaxCyclePeriodMsWells>();
    max_niter_inner_well_iter_ = Parameters::Get<Parameters::MaxNewtonIterationsWithInnerWellIterations>();
    shut_unsolvable_wells_ = Parameters::Get<Parameters::ShutUnsolvableWells>();
    max_inner_iter_wells_ = Parameters::Get<Parameters::MaxInnerIterWells>();
    max_well_status_switch_inner_iter_ = Parameters::Get<Parameters::MaxWellStatusSwitchInInnerIterWells>();
    max_well_status_switch_ = Parameters::Get<Parameters::MaxWellStatusSwitchForWells>();
    maxSinglePrecisionTimeStep_ = Parameters::Get<Parameters::MaxSinglePrecisionDays<Scalar>>() * 24 * 60 * 60;
    min_strict_cnv_iter_ = Parameters::Get<Parameters::MinStrictCnvIter>();
    min_strict_mb_iter_ = Parameters::Get<Parameters::MinStrictMbIter>();
    solve_welleq_initially_ = Parameters::Get<Parameters::SolveWelleqInitially>();
    pre_solve_network_ = Parameters::Get<Parameters::PreSolveNetwork>();
    update_equations_scaling_ = Parameters::Get<Parameters::UpdateEquationsScaling>();
    use_update_stabilization_ = Parameters::Get<Parameters::UseUpdateStabilization>();
    matrix_add_well_contributions_ = Parameters::Get<Parameters::MatrixAddWellContributions>();
    check_well_operability_ = Parameters::Get<Parameters::EnableWellOperabilityCheck>();
    check_well_operability_iter_ = Parameters::Get<Parameters::EnableWellOperabilityCheckIter>();
    max_number_of_well_switches_ = Parameters::Get<Parameters::MaximumNumberOfWellSwitches>();
    max_number_of_group_switches_ = Parameters::Get<Parameters::MaximumNumberOfGroupSwitches>();
    use_average_density_ms_wells_ = Parameters::Get<Parameters::UseAverageDensityMsWells>();
    local_well_solver_control_switching_ = Parameters::Get<Parameters::LocalWellSolveControlSwitching>();
    use_implicit_ipr_ = Parameters::Get<Parameters::UseImplicitIpr>();
    check_group_constraints_inner_well_iterations_ = Parameters::Get<Parameters::CheckGroupConstraintsInnerWellIterations>();
    nonlinear_solver_ = Parameters::Get<Parameters::NonlinearSolver>();
    const auto approach = Parameters::Get<Parameters::LocalSolveApproach>();
    if (approach == "jacobi") {
        local_solve_approach_ = DomainSolveApproach::Jacobi;
    } else if (approach == "gauss-seidel") {
        local_solve_approach_ = DomainSolveApproach::GaussSeidel;
    } else {
        throw std::runtime_error("Invalid domain solver approach '" + approach + "' specified.");
    }

    max_local_solve_iterations_ = Parameters::Get<Parameters::MaxLocalSolveIterations>();
    local_tolerance_scaling_mb_ = Parameters::Get<Parameters::LocalToleranceScalingMb<Scalar>>();
    local_tolerance_scaling_cnv_ = Parameters::Get<Parameters::LocalToleranceScalingCnv<Scalar>>();
    newton_max_iter_ = Parameters::Get<Parameters::NewtonMaxIterations>();
    newton_min_iter_ = Parameters::Get<Parameters::NewtonMinIterations>();
    nldd_num_initial_newton_iter_ = Parameters::Get<Parameters::NlddNumInitialNewtonIter>();
    nldd_relative_mobility_change_tol_ = Parameters::Get<Parameters::NlddRelativeMobilityChangeTol<Scalar>>();
    nldd_num_overlap_layers_ = Parameters::Get<Parameters::NlddNumOverlapLayers>();
    nldd_second_sweep_ = domainSecondSweepFromString(Parameters::Get<Parameters::NlddSecondSweep>());
    if (nonlinear_solver_ == "nldd" &&
        local_solve_approach_ != DomainSolveApproach::GaussSeidel &&
        nldd_second_sweep_ != DomainSecondSweep::Never) {
        // The second sweep is only implemented for the Gauss-Seidel local
        // solve approach.
        throw std::runtime_error("--nldd-second-sweep=" +
                                 Parameters::Get<Parameters::NlddSecondSweep>() +
                                 " is only implemented for --local-solve-approach=gauss-seidel."
                                 " Use --nldd-second-sweep=never with --local-solve-approach=jacobi.");
    }
    num_local_domains_ = Parameters::Get<Parameters::NumLocalDomains>();
    local_domains_partition_imbalance_ = std::max(Scalar{1.0}, Parameters::Get<Parameters::LocalDomainsPartitioningImbalance<Scalar>>());
    local_domains_partition_method_ = Parameters::Get<Parameters::LocalDomainsPartitioningMethod>();
    local_domains_partition_well_neighbor_levels_ = Parameters::Get<Parameters::LocalDomainsPartitionWellNeighborLevels>();
    deck_file_name_ = Parameters::Get<Parameters::EclDeckFileName>();
    network_max_strict_outer_iterations_ = Parameters::Get<Parameters::NetworkMaxStrictOuterIterations>();
    network_max_outer_iterations_ = Parameters::Get<Parameters::NetworkMaxOuterIterations>();
    network_max_sub_iterations_ = Parameters::Get<Parameters::NetworkMaxSubIterations>();
    rc_network_loose_coupling_ = Parameters::Get<Parameters::RcNetworkLooseCoupling>();
    network_pressure_update_damping_factor_ = Parameters::Get<Parameters::NetworkPressureUpdateDampingFactor<Scalar>>();
    network_max_pressure_update_in_bars_ = Parameters::Get<Parameters::NetworkMaxPressureUpdateInBars<Scalar>>();
    network_pressure_update_secant_ = Parameters::Get<Parameters::NetworkPressureUpdateSecant>();
    {
        const std::string solver = Parameters::Get<Parameters::NetworkSolver>();
        network_newton_exact_group_targets_ = solver == "newton-hybrid";
        network_solver_ = solver == "newton-hybrid" ? "newton"
                        : solver == "fixed-point" ? "fixedpoint" : solver;
    }
    network_group_control_ = Parameters::Get<Parameters::NetworkGroupControl>();
    network_newton_max_failures_ = Parameters::Get<Parameters::NetworkNewtonMaxFailures>();
    network_newton_pin_blockers_ = Parameters::Get<Parameters::NetworkNewtonPinBlockers>();
    network_newton_late_group_switch_ = Parameters::Get<Parameters::NetworkNewtonLateGroupSwitch>();
    network_newton_late_group_switch_tolerance_ =
        Parameters::Get<Parameters::NetworkNewtonLateGroupSwitchTolerance<Scalar>>();
    network_newton_active_set_actual_rates_ = Parameters::Get<Parameters::NetworkNewtonActiveSetActualRates>();
    network_newton_ipr_tolerance_ = Parameters::Get<Parameters::NetworkNewtonIprTolerance<Scalar>>();
    network_newton_check_ = Parameters::Get<Parameters::NetworkNewtonCheck>();
    vfp_unclipped_flo_derivative_ = Parameters::Get<Parameters::VfpUnclippedFloDerivative>();
    network_newton_max_iterations_ = Parameters::Get<Parameters::NetworkNewtonMaxIterations>();
    network_newton_skip_confirmation_ = Parameters::Get<Parameters::NetworkNewtonSkipConfirmation>();
    network_backpressure_operability_ = Parameters::Get<Parameters::NetworkBackpressureOperability>();
    network_backpressure_group_aware_ = Parameters::Get<Parameters::NetworkBackpressureGroupAware>();
    network_newton_group_rows_ = Parameters::Get<Parameters::NetworkNewtonGroupRows>();
    network_newton_safeguarded_step_ = Parameters::Get<Parameters::NetworkNewtonSafeguardedStep>();
    network_newton_safeguard_share_ = Parameters::Get<Parameters::NetworkNewtonSafeguardShare<Scalar>>();
    well_test_network_precheck_ = Parameters::Get<Parameters::WellTestNetworkPrecheck>();
    network_reopen_flowing_point_ = Parameters::Get<Parameters::NetworkReopenFlowingPoint>();
    network_hold_dying_nodes_ = Parameters::Get<Parameters::NetworkHoldDyingNodes>();
    group_switch_tolerance_ = Parameters::Get<Parameters::GroupSwitchTolerance<Scalar>>();
    group_switch_on_balanced_network_ = Parameters::Get<Parameters::GroupSwitchOnBalancedNetwork>();
    network_newton_group_active_set_ = Parameters::Get<Parameters::NetworkNewtonGroupActiveSet>();
    network_autochoke_ = Parameters::Get<Parameters::NetworkAutochoke>();
    network_autochoke_bracket_samples_ = Parameters::Get<Parameters::NetworkAutochokeBracketSamples>();
    network_complementarity_ = Parameters::Get<Parameters::NetworkComplementarity>();
    network_count_reopens_ = Parameters::Get<Parameters::NetworkCountReopens>();
    gaslift_network_coupling_ = Parameters::Get<Parameters::GasLiftNetworkCoupling>();
    gaslift_network_optimizer_ = network_solver_ == "newton" && !gaslift_network_coupling_;
    network_dump_failures_ = Parameters::Get<Parameters::NetworkDumpFailures>();
    local_domains_ordering_ = domainOrderingMeasureFromString(Parameters::Get<Parameters::LocalDomainsOrderingMeasure>());
    write_partitions_ = Parameters::Get<Parameters::DebugEmitCellPartition>();

    monitor_params_.enabled_ = Parameters::Get<Parameters::ConvergenceMonitoring>();
    monitor_params_.cutoff_ = Parameters::Get<Parameters::ConvergenceMonitoringCutOff>();
    monitor_params_.decay_factor_ = Parameters::Get<Parameters::ConvergenceMonitoringDecayFactor<Scalar>>();

    nupcol_group_rate_tolerance_ = Parameters::Get<Parameters::NupcolGroupRateTolerance<Scalar>>();
    well_group_constraints_max_iterations_ = Parameters::Get<Parameters::WellGroupConstraintsMaxIterations>();
    group_control_fraction_tolerance_ = Parameters::Get<Parameters::GroupControlFractionTolerance<Scalar>>();
}

template<class Scalar>
void BlackoilModelParameters<Scalar>::registerParameters()
{
    Parameters::Register<Parameters::DbhpMaxRel<Scalar>>
        ("Maximum relative change of the bottom-hole pressure in a single iteration");
    Parameters::Register<Parameters::DwellFractionMax<Scalar>>
        ("Maximum absolute change of a well's volume fraction in a single iteration");
    Parameters::Register<Parameters::InjMultOscThreshold<Scalar>>
        ("Injection multiplier oscillation threshold (used for multiplier dampening)");
    Parameters::Register<Parameters::InjMultDampMult<Scalar>>
        ("Injection multiplier dampening factor (dampening multiplied by this each time oscillation is detected)");
    Parameters::Register<Parameters::InjMultMinDampFactor<Scalar>>
        ("Minimum injection multiplier dampening factor (maximum dampening level)");
    Parameters::Register<Parameters::MaxResidualAllowed<Scalar>>
        ("Absolute maximum tolerated for residuals without cutting the time step size");
    Parameters::Register<Parameters::RelaxedMaxPvFraction<Scalar>>
        ("The fraction of the pore volume of the reservoir "
         "where the volumetric error (CNV) may be violated "
         "during strict Newton iterations.");
    Parameters::Register<Parameters::ToleranceMb<Scalar>>
        ("Tolerated mass balance error relative to total mass present");
    Parameters::Register<Parameters::ToleranceMbRelaxed<Scalar>>
        ("Relaxed tolerated mass balance error that applies for iterations "
         "after the iterations with the strict tolerance");
    Parameters::Register<Parameters::ToleranceEnergyBalance<Scalar>>
        ("Tolerated energy balance error relative to (scaled) total energy present");
    Parameters::Register<Parameters::ToleranceEnergyBalanceRelaxed<Scalar>>
        ("Relaxed tolerated energy balance error that applies for iterations "
         "after the iterations with the strict tolerance");
    Parameters::Register<Parameters::ToleranceCnv<Scalar>>
        ("Local convergence tolerance (Maximum of local saturation errors)");
    Parameters::Register<Parameters::ToleranceCnvRelaxed<Scalar>>
        ("Relaxed local convergence tolerance that applies for iterations "
         "after the iterations with the strict tolerance");
    Parameters::Register<Parameters::ToleranceCnvEnergy<Scalar>>
        ("Local energy convergence tolerance (Maximum of local energy errors)");
    Parameters::Register<Parameters::ToleranceCnvEnergyRelaxed<Scalar>>
        ("Relaxed local energy convergence tolerance that applies for iterations "
         "after the iterations with the strict tolerance");
    Parameters::Register<Parameters::ToleranceMaxDp<Scalar>>
        ("Tolerance for max pressure change during a Newton iteration. "
         "A value greater than 0.0 allows for convergence regardless "
         "of residual tolerances. Use with care!");
    Parameters::Register<Parameters::ToleranceMaxDs<Scalar>>
        ("Tolerance for max saturation change during a Newton iteration. "
         "A value greater than 0.0 allows for convergence regardless "
         "of residual tolerances. Use with care!");
    Parameters::Register<Parameters::ToleranceMaxDrs<Scalar>>
        ("Tolerance for max RS change during a Newton iteration. "
         "A value greater than 0.0 allows for convergence regardless "
         "of residual tolerances. Use with care!");
    Parameters::Register<Parameters::ToleranceMaxDrv<Scalar>>
        ("Tolerance for max RV change during a Newton iteration. "
         "A value greater than 0.0 allows for convergence regardless "
         "of residual tolerances. Use with care!");
    Parameters::Register<Parameters::ToleranceWells<Scalar>>
        ("Well convergence tolerance");
    Parameters::Register<Parameters::ToleranceWellControl<Scalar>>
        ("Tolerance for the well control equations");
    Parameters::Register<Parameters::MaxWelleqIter>
        ("Maximum number of iterations to determine solution the well equations");
    Parameters::Register<Parameters::UseMultisegmentWell>
        ("Use the well model for multi-segment wells instead of the "
         "one for single-segment wells");
    Parameters::Register<Parameters::ConvertToMultisegmentWell>
        ("Convert plain single-segment wells into multisegment wells so the "
         "wellbore hydrostatic head is handled implicitly. 'none' (default) "
         "or 'per-connection' (one linear tubing, a segment per connection)");
    Parameters::Register<Parameters::TolerancePressureMsWells<Scalar>>
        ("Tolerance for the pressure equations for multi-segment wells");
    Parameters::Register<Parameters::RelaxedWellFlowTol<Scalar>>
        ("Relaxed tolerance for the well flow residual");
    Parameters::Register<Parameters::RelaxedPressureTolMsw<Scalar>>
        ("Relaxed tolerance for the MSW pressure solution");
    Parameters::Register<Parameters::MaxPressureChangeMsWells<Scalar>>
        ("Maximum relative pressure change for a single iteration "
         "of the multi-segment well model");
    Parameters::Register<Parameters::MaxInnerIterMsWells>
        ("Maximum number of inner iterations for multi-segment wells");
    Parameters::Register<Parameters::StrictInnerIterWells>
        ("Number of inner well iterations with strict tolerance");
    Parameters::Register<Parameters::StrictOuterIterWells>
        ("Number of newton iterations for which wells are checked with strict tolerance");
    Parameters::Register<Parameters::MaxNewtonIterationsWithInnerWellIterations>
        ("Maximum newton iterations with inner well iterations");
    Parameters::Register<Parameters::ShutUnsolvableWells>
        ("Shut unsolvable wells");
    Parameters::Register<Parameters::MaxInnerIterWells>
        ("Maximum number of inner iterations for standard wells");
    Parameters::Register<Parameters::MaxWellStatusSwitchInInnerIterWells>
        ("Maximum number of status switching (stop<->open) for a well during inner iterations.");
    Parameters::Register<Parameters::MaxWellStatusSwitchForWells>
        ("Maximum number of status switching (stop<->open) for a well during a time-step.");
    Parameters::Register<Parameters::AlternativeWellRateInit>
        ("Use alternative well rate initialization procedure");
    Parameters::Register<Parameters::RegularizationFactorWells<Scalar>>
        ("Regularization factor for wells");
    Parameters::Register<Parameters::RelaxationReductionMsWells<Scalar>>
        ("Factor by which the relaxation factor of the inner iterations of multisegment "
         "wells is reduced each time the residual measure is found to cycle "
         "(see MaxCyclePeriodMsWells)");
    Parameters::Register<Parameters::MinRelaxationFactorMsWells<Scalar>>
        ("Lower limit for the relaxation factor of the inner iterations of multisegment wells");
    Parameters::Register<Parameters::MaxCyclePeriodMsWells>
        ("Longest period of the cycles of the residual measure that are detected in the "
         "inner iterations of multisegment wells (the shortest is 2)");
    Parameters::Register<Parameters::MaxSinglePrecisionDays<Scalar>>
        ("Maximum time step size where single precision floating point "
         "arithmetic can be used solving for the linear systems of equations");
    Parameters::Register<Parameters::MinStrictCnvIter>
        ("Minimum number of Newton iterations before relaxed tolerances "
         "can be used for the CNV convergence criterion");
    Parameters::Register<Parameters::MinStrictMbIter>
        ("Minimum number of Newton iterations before relaxed tolerances "
         "can be used for the MB convergence criterion. "
         "Default -1 means that the relaxed tolerance is used when maximum "
         "number of Newton iterations are reached.");
    Parameters::Register<Parameters::SolveWelleqInitially>
        ("Fully solve the well equations before each iteration of the reservoir model");
    Parameters::Register<Parameters::PreSolveNetwork>
        ("Pre solve and iterate the network model at start-up");
    Parameters::Register<Parameters::UpdateEquationsScaling>
        ("Update scaling factors for mass balance equations during the run");
    Parameters::Register<Parameters::UseUpdateStabilization>
        ("Try to detect and correct oscillations or stagnation during the Newton method");
    Parameters::Register<Parameters::MatrixAddWellContributions>
        ("Explicitly specify the influences of wells between cells in "
         "the Jacobian and preconditioner matrices");
    Parameters::Register<Parameters::EnableWellOperabilityCheck>
        ("Enable the well operability checking");
    Parameters::Register<Parameters::EnableWellOperabilityCheckIter>
        ("Enable the well operability checking during iterations");
    Parameters::Register<Parameters::MaximumNumberOfWellSwitches>
        ("Maximum number of times a well can switch to the same control");
    Parameters::Register<Parameters::MaximumNumberOfGroupSwitches>
        ("Maximum number of times a group can switch to the same control");
    Parameters::Register<Parameters::UseAverageDensityMsWells>
        ("Approximate segment densitities by averaging over segment and its outlet");
    Parameters::Register<Parameters::LocalWellSolveControlSwitching>
        ("Allow control switching during local well solutions");
    Parameters::Register<Parameters::UseImplicitIpr>
        ("Compute implict IPR for stability checks and stable solution search");
    Parameters::Register<Parameters::CheckGroupConstraintsInnerWellIterations>
        ("Allow checking of group constraints during inner well iterations");
    Parameters::Register<Parameters::NetworkMaxStrictOuterIterations>
        ("Maximum outer iterations in network solver before relaxing tolerance");
    Parameters::Register<Parameters::NetworkMaxOuterIterations>
        ("Maximum outer number of iterations in the network solver before giving up");
    Parameters::Register<Parameters::NetworkMaxSubIterations>
        ("Maximum number of sub-iterations to update network pressures (within a single well/group control update)");
    Parameters::Register<Parameters::RcNetworkLooseCoupling>
        ("Reservoir coupling: exchange master/slave network pressures and rates only once per master outer "
         "network iteration (loose coupling) instead of the default once per inner sub-iteration (tight coupling)");
    Parameters::Register<Parameters::NetworkPressureUpdateDampingFactor<Scalar>>
        ("Damping factor in the inner network pressure update iterations");
    Parameters::Register<Parameters::NetworkMaxPressureUpdateInBars<Scalar>>
        ("Maximum pressure update in the inner network pressure update iterations");
    Parameters::Register<Parameters::NetworkSolver>
        ("How the production and injection networks are solved: fixedpoint (or fixed-point) "
         "relaxes the node pressures against the wells; newton solves node pressures and branch "
         "and well rates simultaneously, with linear well inflows and a Jacobian assembled from "
         "the VFP table derivatives, and falls back to the fixed point when it does not converge; "
         "newton-hybrid is newton with the groups the group active set puts on a target solved "
         "as exact rows of the network solve. The choice sets the defaults of the other network "
         "options: newton and newton-hybrid switch on --network-newton-skip-confirmation, "
         "--network-newton-group-rows, --network-newton-safeguarded-step, "
         "--network-newton-group-active-set (and with it --network-newton-late-group-switch, "
         "tolerance 0.02, and --network-newton-active-set-actual-rates) and "
         "--group-switch-on-balanced-network, and set --network-newton-pin-blockers=3, "
         "--group-switch-tolerance=0.005 and --network-pressure-update-secant=injection. "
         "Options given explicitly take precedence; combinations that do not fit stop the run");
    Parameters::Register<Parameters::NetworkGroupControl>
        ("Let the network hold a group's total (one pooled target for its group-controlled wells) "
         "and place the split itself, so a well that hits its own limit is taken up by the others "
         "(Newton network solvers only, and not with --network-newton-group-rows or "
         "--network-newton-group-active-set)");
    Parameters::Register<Parameters::NetworkNewtonMaxFailures>
        ("Number of failed simultaneous production network solves of a tree within one time "
         "step after which the rest of the step uses the relaxed update directly "
         "(Newton network solvers only; 0: no limit)");
    Parameters::Register<Parameters::NetworkNewtonPinBlockers>
        ("When a simultaneous production network solve fails, pin the wells that kept it from "
         "converging (control cycling, or own rows off at the last iterate -- typically a well "
         "on thp whose tubing curve jumps over its inflow) at the rates they have, and solve "
         "again; at most this many times. Pinned wells are left out of the group active set "
         "(Newton network solvers only, default 3 with them; 0: off)");
    Parameters::Register<Parameters::NetworkNewtonLateGroupSwitch>
        ("With --network-newton-group-active-set: when the Newton iterations of a time step "
         "converge with a production group's rate above one of its rate targets by more than "
         "--group-switch-tolerance, take another iteration in which the group goes to the usual "
         "group control for the rest of the attempt: its subtree's group controls and its wells' "
         "group constraints are checked as without the active set (default on with the active set)");
    Parameters::Register<Parameters::NetworkNewtonLateGroupSwitchTolerance<Scalar>>
        ("With --network-newton-late-group-switch: how far (as a fraction) a converged production "
         "group's rate must exceed a rate target to be handed to the usual group control; "
         "negative: --group-switch-tolerance (default 0.02 with the late group switch)");
    Parameters::Register<Parameters::NetworkNewtonActiveSetActualRates>
        ("With --network-newton-group-active-set: in the last network balance of the NUPCOL "
         "window, the group active set counts each well it leaves free at no less than the rate "
         "the well produces now, rather than only at the rate the network solution gives it "
         "(default on with the active set)");
    Parameters::Register<Parameters::ActionKeepWellState>
        ("An action (ACTIONX, PYACTION) that changes the limits of an open producer which stays "
         "open keeps the well's rates and pressures, rather than resetting them to the new targets "
         "(zero rates, bhp near the reservoir pressure) for the next time step");
    Parameters::Register<Parameters::NetworkNewtonIprTolerance<Scalar>>
        ("With --network-newton-skip-confirmation: relative tolerance on the inflow lines the "
         "production network solve used, measured at the operating points the wells reach in "
         "their own solves; above it the network is solved again with fresh inflows instead of "
         "leaving the difference to the next Newton iteration. Negative: off");
    Parameters::Register<Parameters::NetworkNewtonCheck>
        ("Newton network solvers: log, after each production network solve and after the "
         "wells' re-solves, how the rates sit against the group active set's decisions "
         "(diagnostic only)");
    Parameters::Register<Parameters::VfpUnclippedFloDerivative>
        ("Use the unclipped flow derivative of production VFP tables in the well equations "
         "(a negative d(bhp)/d(flow) is otherwise set to zero)");
    Parameters::Register<Parameters::NetworkNewtonMaxIterations>
        ("Maximum Newton iterations in one simultaneous network solve; a solve that has not "
         "converged by then is handed back to the relaxed update for that sub-iteration "
         "(Newton network solvers only)");
    Parameters::Register<Parameters::NetworkNewtonSkipConfirmation>
        ("End a network balance once the wells have been re-solved at a converged simultaneous "
         "solution of every network tree, instead of running another sub-iteration to confirm "
         "that the re-solved wells reproduce it; what remains is left to the next Newton "
         "iteration (Newton network solvers only, default on with them)");
    Parameters::Register<Parameters::NetworkBackpressureOperability>
        ("When a stopped producer under a production network is tested for re-opening, "
         "require an operable point at the THP that includes the back-pressure of its own "
         "rate on its network node (the rest of the network held fixed), not only at the "
         "current node pressure");
    Parameters::Register<Parameters::NetworkBackpressureGroupAware>
        ("In the back-pressure of a producer's own rate (--network-backpressure-operability, "
         "--well-test-network-precheck), let the rest of the network "
         "respond: with a Newton network solver, from the last solved network (group rows, pools "
         "and the other wells' tubing included); otherwise the other group-controlled wells of "
         "its controlling group give up what it adds in the group target's phase");
    Parameters::Register<Parameters::NetworkNewtonGroupRows>
        ("In the simultaneous production network solve, do not pin rate- and group-controlled "
         "producers at their current rates: each is held by the least of its tubing at the node "
         "pressure, its bhp limit and its own rate limits (WCONPROD/WELTARG, any phase), and the "
         "group-controlled producers of each controlling group share that group's target "
         "(ORAT/WRAT/GRAT/LRAT), so the target a well cannot deliver is taken up by the others "
         "in proportion to their targets (Newton network solvers only, default on with them)");
    Parameters::Register<Parameters::NetworkNewtonSafeguardedStep>
        ("Give the wells the solved production node pressures at once only where every producer "
         "flowing in the well model can still lift at them; otherwise take the bounded step "
         "(Newton network solvers only, default on with them)");
    Parameters::Register<Parameters::NetworkNewtonSafeguardShare<Scalar>>
        ("With --network-newton-safeguarded-step: take the bounded step only where the producers "
         "that cannot lift at the solved pressures carry at least this share of their node's "
         "flow (surface volume rate, all phases); 0 bounds on any one of them");
    Parameters::Register<Parameters::WellTestNetworkPrecheck>
        ("Before the full well test (WTEST) of a producer under a production network, check "
         "cheaply whether it has a stable operating point at its node pressure (and, with "
         "--network-backpressure-operability, against its own back-pressure); if not, the "
         "well is not re-opened without the full test");
    Parameters::Register<Parameters::NetworkReopenFlowingPoint>
        ("When a stopped producer under a production network has no stable operating point at "
         "its node pressure, test it instead at the node pressure its own flow would give (the "
         "self-consistent point down the branch chain, the rest of the network held fixed); if "
         "it is re-opened, its node starts the time step at that pressure");
    Parameters::Register<Parameters::NetworkHoldDyingNodes>
        ("Keep a production network node whose flow stops within a time step (all its wells "
         "stopped) at its pressure from the last converged time step for the rest of that step, "
         "instead of the pressure of its branch at zero flow, so its wells can come back");
    Parameters::Register<Parameters::GroupSwitchTolerance<Scalar>>
        ("Relative band around production rate targets: a group (or a well, on its group's "
         "share) is switched onto a rate target only when its rate exceeds the target by this "
         "fraction, and a group on a rate target is not released at the end of a time step "
         "while its rate is within this fraction below it; 0 off (default 0.005 with the Newton "
         "network solvers)");
    Parameters::Register<Parameters::GroupSwitchOnBalancedNetwork>
        ("Check production and injection group controls only on rates from a balanced (or, "
         "with a Newton network solver, simultaneously solved) network, except from the last "
         "NUPCOL iteration on, so groups are not switched on the transient rates of a network "
         "iteration (default on with the Newton network solvers)");
    Parameters::Register<Parameters::NetworkNewtonGroupActiveSet>
        ("Let the simultaneous production network solve decide the production groups' controls: "
         "every well is solved on its own limits, the groups' rate targets (ORAT, WRAT, GRAT, "
         "LRAT) are shared out by guide rate down the group tree from the solved rates, the "
         "wells given less than they deliver are held at their shares and the network solved "
         "again until the shares settle. The groups found on their targets and the wells held "
         "are then put on group control, the others released, instead of the group switching "
         "of the well model (Newton network solvers only, default on with them)");
    Parameters::Register<Parameters::NetworkAutochoke>
        ("Solve autochoke nodes inside the simultaneous network solve: the node pressure "
         "becomes the group's common thp and is raised until the oil through the node meets "
         "the group's target, instead of the bracketing search over well solves "
         "(Newton network solvers only).");
    Parameters::Register<Parameters::NetworkAutochokeBracketSamples>
        ("Samples the legacy autochoke search takes across its bracket before the root find; each "
         "sample solves every well in the group. 300 is the historical value; a dozen finds the "
         "same root for a fraction of the well solves.");
    Parameters::Register<Parameters::NetworkComplementarity>
        ("Close each production well's own limits -- rate, tubing, bhp -- with one complementarity "
         "row in the simultaneous network solve instead of an active set, so nothing switches "
         "(Newton network solvers only).");
    Parameters::Register<Parameters::NetworkCountReopens>
        ("Count each time a producer under a production network is stopped again after it became "
         "operable as a re-opening against --max-well-status-switch-for-wells.");
    Parameters::Register<Parameters::GasLiftNetworkCoupling>
        ("Instead of optimising the lift gas on the solved network, as the Newton network "
         "solvers do, keep the well model's gas lift optimiser and its trials at fixed thp, and "
         "add to each gradient the change of the tree's production through the node pressures, "
         "from one linearisation of the network solve. With the fixed point update the trees "
         "with optimised wells are also solved simultaneously for it.");
    Parameters::Register<Parameters::NetworkDumpFailures>
        ("Path prefix for writing out each network system that fails to converge, for replay in "
         "the standalone bench; empty disables it (Newton network solvers only)");
    Parameters::Register<Parameters::NetworkPressureUpdateSecant>
        ("Networks whose node pressures use the bracketing/secant update in the inner network "
         "iterations instead of the damped update: injection, all or none (default all with "
         "--network-solver=fixedpoint, injection with the Newton network solvers)");
    Parameters::Register<Parameters::NonlinearSolver>
        ("Choose nonlinear solver. Valid choices are newton or nldd.");
    Parameters::Register<Parameters::LocalSolveApproach>
        ("Choose local solve approach. Valid choices are jacobi and gauss-seidel");
    Parameters::SetDefault<Parameters::NewtonMaxIterations>(20);
    Parameters::Register<Parameters::NewtonMinIterations>
        ("The minimum number of Newton iterations per time step");
    Parameters::Register<Parameters::MaxLocalSolveIterations>
        ("Max iterations for local solves with NLDD nonlinear solver.");
    Parameters::Register<Parameters::LocalToleranceScalingMb<Scalar>>
        ("Set lower than 1.0 to use stricter convergence tolerance for local solves.");
    Parameters::Register<Parameters::LocalToleranceScalingCnv<Scalar>>
        ("Set lower than 1.0 to use stricter convergence tolerance for local solves.");
    Parameters::Register<Parameters::NlddNumInitialNewtonIter>
        ("Number of initial global Newton iterations when running the NLDD nonlinear solver.");
    Parameters::Register<Parameters::NlddRelativeMobilityChangeTol<Scalar>>
        ("Threshold for single cell relative mobility change in the NLDD solver");
    Parameters::Register<Parameters::NlddNumOverlapLayers>
        ("Number of layers of overlap cells added around each NLDD subdomain. "
         "Overlap cells are solved for in the local problem, but are owned by "
         "another subdomain. Overlap is not extended across MPI ranks.");
    Parameters::Register<Parameters::NlddSecondSweep>
        ("When to solve the NLDD subdomains a second time in an outer iteration, after "
         "updating the cells owned by other processes: never; always (in every local stage "
         "after the first one of each time step); or rank-boundary (as always, but only from "
         "the time the cell with the largest CNV is next to a process boundary until the end "
         "of the time step). Only implemented for the gauss-seidel local solve approach: with "
         "jacobi, this parameter must be set to never.");
    Parameters::Register<Parameters::NumLocalDomains>
        ("Number of local domains for NLDD nonlinear solver.");
    Parameters::Register<Parameters::LocalDomainsPartitioningImbalance<Scalar>>
        ("Subdomain partitioning imbalance tolerance. 1.03 is 3 percent imbalance.");
    Parameters::Register<Parameters::LocalDomainsPartitioningMethod>
        ("Subdomain partitioning method. Allowed values are "
         "'zoltan', "
         "'simple', "
         "and the name of a partition file ending with '.partition'.");
    Parameters::Register<Parameters::LocalDomainsPartitionWellNeighborLevels>
        ("Number of neighbor levels around wells to include in the same domain during NLDD partitioning");
    Parameters::Register<Parameters::LocalDomainsOrderingMeasure>
        ("Subdomain ordering measure. Allowed values are "
         "'maxpressure', "
         "'averagepressure' "
         "and  'residual'.");
    Parameters::Register<Parameters::DebugEmitCellPartition>
        ("Whether or not to emit cell partitions as a debugging aid.");

    Parameters::Register<Parameters::ConvergenceMonitoring>
        ("Enable convergence monitoring");
    Parameters::Register<Parameters::ConvergenceMonitoringCutOff>
        ("Cut off limit for convergence monitoring");
    Parameters::Register<Parameters::ConvergenceMonitoringDecayFactor<Scalar>>
        ("Decay factor for convergence monitoring");

    Parameters::Register<Parameters::NupcolGroupRateTolerance<Scalar>>
        ("Tolerance for acceptable changes in VREP/RAIN group rates");

    Parameters::Hide<Parameters::DebugEmitCellPartition>();

    Parameters::Register<Parameters::WellGroupConstraintsMaxIterations>
        ("Maximum number of iterations in the well/group switching algorithm");

    Parameters::Register<Parameters::GroupControlFractionTolerance<Scalar>>
        ("Tolerance for minimal allowed fraction for controlled phase before employing a fallback control");

    // if openMP is available, use two threads per mpi rank by default
#if _OPENMP
    Parameters::SetDefault<Parameters::ThreadsPerProcess>(2);
#endif
}

template<class Scalar>
std::string BlackoilModelParameters<Scalar>::applyNetworkSolverDefaults()
{
    const std::string solver = Parameters::Get<Parameters::NetworkSolver>();
    const bool hybrid = solver == "newton-hybrid";
    const bool newton = hybrid || solver == "newton";
    if (!newton && solver != "fixedpoint" && solver != "fixed-point") {
        return fmt::format("Invalid value '{}' for --network-solver; expected fixedpoint, "
                           "newton or newton-hybrid", solver);
    }

    // The Newton solvers' configuration as tested on a field model and Norne. The options
    // all solvers share default (in their definitions) to the same tested values.
    Parameters::SetDefault<Parameters::NetworkNewtonSkipConfirmation>(newton);
    Parameters::SetDefault<Parameters::NetworkNewtonGroupRows>(newton);
    Parameters::SetDefault<Parameters::NetworkNewtonSafeguardedStep>(newton);
    Parameters::SetDefault<Parameters::NetworkNewtonGroupActiveSet>(newton);
    Parameters::SetDefault<Parameters::NetworkNewtonPinBlockers>(newton ? 3 : 0);
    Parameters::SetDefault<Parameters::GroupSwitchTolerance<Scalar>>(newton ? Scalar{0.005} : Scalar{0});
    Parameters::SetDefault<Parameters::GroupSwitchOnBalancedNetwork>(newton);
    Parameters::SetDefault<Parameters::NetworkPressureUpdateSecant>(newton ? "injection" : "all");
    const bool active_set = Parameters::Get<Parameters::NetworkNewtonGroupActiveSet>();
    Parameters::SetDefault<Parameters::NetworkNewtonLateGroupSwitch>(active_set);
    Parameters::SetDefault<Parameters::NetworkNewtonActiveSetActualRates>(active_set);
    const bool late_switch = Parameters::Get<Parameters::NetworkNewtonLateGroupSwitch>();
    Parameters::SetDefault<Parameters::NetworkNewtonLateGroupSwitchTolerance<Scalar>>
        (late_switch ? Scalar{0.02} : Scalar{-1});

    std::vector<std::string> errors;
    requireNewton<Parameters::NetworkNewtonSkipConfirmation>(newton, "--network-newton-skip-confirmation", errors);
    requireNewton<Parameters::NetworkNewtonGroupRows>(newton, "--network-newton-group-rows", errors);
    requireNewton<Parameters::NetworkNewtonSafeguardedStep>(newton, "--network-newton-safeguarded-step", errors);
    requireNewton<Parameters::NetworkNewtonSafeguardShare<Scalar>>(newton, "--network-newton-safeguard-share", errors);
    requireNewton<Parameters::NetworkNewtonGroupActiveSet>(newton, "--network-newton-group-active-set", errors);
    requireNewton<Parameters::NetworkNewtonPinBlockers>(newton, "--network-newton-pin-blockers", errors);
    requireNewton<Parameters::NetworkNewtonLateGroupSwitch>(newton, "--network-newton-late-group-switch", errors);
    requireNewton<Parameters::NetworkNewtonLateGroupSwitchTolerance<Scalar>>
        (newton, "--network-newton-late-group-switch-tolerance", errors);
    requireNewton<Parameters::NetworkNewtonActiveSetActualRates>(newton, "--network-newton-active-set-actual-rates", errors);
    requireNewton<Parameters::NetworkNewtonIprTolerance<Scalar>>(newton, "--network-newton-ipr-tolerance", errors);
    requireNewton<Parameters::NetworkNewtonCheck>(newton, "--network-newton-check", errors);
    requireNewton<Parameters::NetworkNewtonMaxFailures>(newton, "--network-newton-max-failures", errors);
    requireNewton<Parameters::NetworkNewtonMaxIterations>(newton, "--network-newton-max-iterations", errors);
    requireNewton<Parameters::NetworkGroupControl>(newton, "--network-group-control", errors);
    requireNewton<Parameters::NetworkAutochoke>(newton, "--network-autochoke", errors);
    requireNewton<Parameters::NetworkComplementarity>(newton, "--network-complementarity", errors);
    requireNewton<Parameters::NetworkDumpFailures>(newton, "--network-dump-failures", errors);

    if (newton) {
        if (givenOn<Parameters::NetworkNewtonLateGroupSwitch>() && !active_set) {
            errors.emplace_back("--network-newton-late-group-switch needs --network-newton-group-active-set");
        }
        if (givenOn<Parameters::NetworkNewtonActiveSetActualRates>() && !active_set) {
            errors.emplace_back("--network-newton-active-set-actual-rates needs "
                                "--network-newton-group-active-set");
        }
        if (Parameters::IsSet<Parameters::NetworkNewtonLateGroupSwitchTolerance<Scalar>>() && !late_switch) {
            errors.emplace_back("--network-newton-late-group-switch-tolerance needs "
                                "--network-newton-late-group-switch");
        }
        if (Parameters::IsSet<Parameters::NetworkNewtonSafeguardShare<Scalar>>()
            && !Parameters::Get<Parameters::NetworkNewtonSafeguardedStep>())
        {
            errors.emplace_back("--network-newton-safeguard-share needs --network-newton-safeguarded-step");
        }
        if (Parameters::Get<Parameters::NetworkNewtonIprTolerance<Scalar>>() >= Scalar{0}
            && !Parameters::Get<Parameters::NetworkNewtonSkipConfirmation>())
        {
            errors.emplace_back("--network-newton-ipr-tolerance needs --network-newton-skip-confirmation");
        }
        // The pooled group target takes the group-controlled wells before the
        // group rows and the active set can.
        if (Parameters::Get<Parameters::NetworkGroupControl>()
            && (Parameters::Get<Parameters::NetworkNewtonGroupRows>() || active_set))
        {
            errors.emplace_back("--network-group-control cannot be combined with "
                                "--network-newton-group-rows or --network-newton-group-active-set "
                                "(both on by default with --network-solver=newton and newton-hybrid); "
                                "give them as false to use it");
        }
        if (hybrid && !active_set) {
            errors.emplace_back("--network-solver=newton-hybrid solves the groups the group active "
                                "set decides; it cannot be combined with "
                                "--network-newton-group-active-set=false");
        }
    }

    std::string message;
    for (const auto& error : errors) {
        message += (message.empty() ? "" : "\n") + error;
    }
    return message;
}

template<class Scalar>
BlackoilModelParameters<Scalar>
BlackoilModelParameters<Scalar>::serializationTestObject()
{
    BlackoilModelParameters result;
    result.tolerance_cnv_ = 1.1;
    result.tolerance_cnv_relaxed_ = 1.2;
    result.tolerance_mb_ = 1.3;
    result.tolerance_mb_relaxed_ = 1.4;
    result.newton_max_iter_ = 15;
    result.newton_min_iter_ = 2;
    result.tolerance_max_dp_ = 1.5;
    result.tolerance_max_ds_ = 1.6;
    result.tolerance_max_drs_ = 1.7;
    result.tolerance_max_drv_ = 1.8;
    return result;
}

template<class Scalar>
bool BlackoilModelParameters<Scalar>::
operator==(const BlackoilModelParameters& other) const
{
    return tolerance_cnv_ == other.tolerance_cnv_ &&
           tolerance_cnv_relaxed_ == other.tolerance_cnv_relaxed_ &&
           tolerance_mb_ == other.tolerance_mb_ &&
           tolerance_mb_relaxed_ == other.tolerance_mb_relaxed_ &&
           newton_max_iter_ == other.newton_max_iter_ &&
           newton_min_iter_ == other.newton_min_iter_ &&
           tolerance_max_dp_ == other.tolerance_max_dp_ &&
           tolerance_max_ds_ == other.tolerance_max_ds_ &&
           tolerance_max_drs_ == other.tolerance_max_drs_ &&
           tolerance_max_drv_ == other.tolerance_max_drv_;
}

template struct BlackoilModelParameters<double>;

#if FLOW_INSTANTIATE_FLOAT
template struct BlackoilModelParameters<float>;
#endif

} // namespace Opm

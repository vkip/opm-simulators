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

#ifndef OPM_BLACKOILMODELPARAMETERS_HEADER_INCLUDED
#define OPM_BLACKOILMODELPARAMETERS_HEADER_INCLUDED

#include <opm/simulators/flow/SubDomain.hpp>

#include <string>

namespace Opm::Parameters {

template<class Scalar>
struct DbhpMaxRel { static constexpr Scalar value = 1.0; };

template<class Scalar>
struct DwellFractionMax { static constexpr Scalar value = 0.2; };

struct EclDeckFileName { static constexpr auto value = ""; };

template<class Scalar>
struct InjMultOscThreshold { static constexpr Scalar value = 0.1; };

template<class Scalar>
struct InjMultDampMult { static constexpr Scalar value = 0.9; };

template<class Scalar>
struct InjMultMinDampFactor { static constexpr Scalar value = 0.05; };

template<class Scalar>
struct MaxResidualAllowed { static constexpr Scalar value = 1e7; };

template<class Scalar>
struct RelaxedMaxPvFraction { static constexpr Scalar value = 0.03; };

template<class Scalar>
struct ToleranceMb { static constexpr Scalar value = 1e-7; };

template<class Scalar>
struct ToleranceMbRelaxed { static constexpr Scalar value = 1e-6; };

//TODO change to a simpler number with fewer digits
//converting J -> RM3 (entalpy / (cp * deltaK * rho) assuming change of 1e-5K of water
template<class Scalar>
struct ToleranceEnergyBalance { static constexpr Scalar value = 1e-7*41.82; };

template<class Scalar>
struct ToleranceEnergyBalanceRelaxed { static constexpr Scalar value = 1e-6*41.82; };

template<class Scalar>
struct ToleranceCnv { static constexpr Scalar value = 1e-2; };

template<class Scalar>
struct ToleranceCnvRelaxed { static constexpr Scalar value = 1.0; };

template<class Scalar>
struct ToleranceCnvEnergy { static constexpr Scalar value = 1e-2*41.82; };

template<class Scalar>
struct ToleranceCnvEnergyRelaxed { static constexpr Scalar value = 1.0*41.82; };

template<class Scalar>
struct ToleranceMaxDp { static constexpr Scalar value = 0.0; };

template<class Scalar>
struct ToleranceMaxDs { static constexpr Scalar value = 0.0; };

template<class Scalar>
struct ToleranceMaxDrs { static constexpr Scalar value = 0.0; };

template<class Scalar>
struct ToleranceMaxDrv { static constexpr Scalar value = 0.0; };

template<class Scalar>
struct ToleranceWells { static constexpr Scalar value = 1e-4; };

template<class Scalar>
struct ToleranceWellControl { static constexpr Scalar value = 1e-7; };

struct MaxWelleqIter { static constexpr int value = 30; };

template<class Scalar>
struct MaxSinglePrecisionDays { static constexpr Scalar value = 20.0; };

struct MinStrictCnvIter { static constexpr int value = -1; };
struct MinStrictMbIter { static constexpr int value = -1; };
struct SolveWelleqInitially { static constexpr bool value = true; };
struct PreSolveNetwork { static constexpr bool value = true; };
struct UpdateEquationsScaling { static constexpr bool value = false; };
struct UseUpdateStabilization { static constexpr bool value = true; };
struct MatrixAddWellContributions { static constexpr bool value = false; };

struct EnableGroupTreeBalancer { static constexpr bool value = false; };
struct NetworkGroupTreeBalancer { static constexpr bool value = false; };
struct NetworkGroupTreeBalancerBackpressure { static constexpr bool value = false; };
template<class Scalar>
struct GroupTreeBalancerTolerance { static constexpr Scalar value = 1e-5; };

struct UseMultisegmentWell { static constexpr bool value = true; };

// Convert plain (single-segment) wells into multisegment wells at
// construction, so the wellbore hydrostatic head is handled implicitly.
// A string rather than a bool because more than one topology is useful:
// "per-connection" gives one segment per connection. "none" is the default.
struct ConvertToMultisegmentWell { static constexpr auto value = "none"; };

template<class Scalar>
struct TolerancePressureMsWells { static constexpr Scalar value = 0.01*1e5; };

template<class Scalar>
struct MaxPressureChangeMsWells { static constexpr Scalar value = 10*1e5; };

struct MaxNewtonIterationsWithInnerWellIterations { static constexpr int value = 99; };
struct MaxInnerIterMsWells { static constexpr int value = 100; };
struct MaxInnerIterWells { static constexpr int value = 50; };
struct MaxWellStatusSwitchInInnerIterWells { static constexpr int value = 99; };
struct MaxWellStatusSwitchForWells { static constexpr int value = 99; };
struct ShutUnsolvableWells { static constexpr bool value = true; };
struct AlternativeWellRateInit { static constexpr bool value = true; };
struct StrictOuterIterWells { static constexpr int value = 6; };
struct StrictInnerIterWells { static constexpr int value = 40; };

template<class Scalar>
struct RegularizationFactorWells { static constexpr Scalar value = 100.0; };

struct EnableWellOperabilityCheck { static constexpr bool value = true; };
struct EnableWellOperabilityCheckIter { static constexpr bool value = false; };
struct DebugEmitCellPartition { static constexpr bool value = false; };

template<class Scalar>
struct RelaxedWellFlowTol { static constexpr Scalar value = 1e-3; };

template<class Scalar>
struct RelaxedPressureTolMsw { static constexpr Scalar value = 1e4; };

struct MaximumNumberOfWellSwitches { static constexpr int value = 3; };
struct MaximumNumberOfGroupSwitches { static constexpr int value = 3; };
struct UseAverageDensityMsWells { static constexpr bool value = false; };
struct LocalWellSolveControlSwitching { static constexpr bool value = true; };
struct UseImplicitIpr { static constexpr bool value = true; };
struct CheckGroupConstraintsInnerWellIterations { static constexpr bool value = true; };

// Network solver parameters
struct NetworkMaxStrictOuterIterations { static constexpr int value = 10; };
struct NetworkMaxOuterIterations { static constexpr int value = 3; };
struct NetworkMaxSubIterations { static constexpr int value = 100; };
template<class Scalar>
struct NetworkPressureUpdateDampingFactor { static constexpr Scalar value = 0.1; };
template<class Scalar>
struct NetworkMaxPressureUpdateInBars { static constexpr Scalar value = 5.0; };
struct NetworkPressureUpdateSecant { static constexpr auto value = "injection"; };
struct NetworkSolver { static constexpr auto value = "fixedpoint"; };
struct NetworkGroupControl { static constexpr bool value = false; };
struct NetworkNewtonMaxFailures { static constexpr int value = 3; };
struct NetworkNewtonRelaxedRetry { static constexpr bool value = false; };
struct NetworkNewtonPinBlockers { static constexpr int value = 0; };
struct NetworkNewtonLateGroupChecks { static constexpr int value = 0; };
struct NetworkNewtonLateGroupSwitch { static constexpr bool value = false; };
template<class Scalar>
struct NetworkNewtonLateGroupSwitchTolerance { static constexpr Scalar value = -1.0; };
struct NetworkNewtonActiveSetActualRates { static constexpr bool value = false; };
struct NetworkNewtonActiveSetActualRatesAll { static constexpr bool value = false; };
struct ActionKeepWellState { static constexpr bool value = false; };
struct NetworkNewtonFixedControls { static constexpr bool value = false; };
struct NetworkNewtonExactGroupTargets { static constexpr bool value = false; };
template<class Scalar>
struct NetworkNewtonIprTolerance { static constexpr Scalar value = -1.0; };
struct NetworkNewtonReopenCandidates { static constexpr bool value = false; };
struct NetworkNewtonCheck { static constexpr bool value = false; };
struct VfpUnclippedFloDerivative { static constexpr bool value = false; };
struct ReopenIgnoreThpAtFixedControl { static constexpr bool value = false; };
struct NetworkNewtonMaxIterations { static constexpr int value = 50; };
struct NetworkNewtonDampedStep { static constexpr bool value = false; };
struct NetworkNewtonBhpResolve { static constexpr bool value = true; };
struct NetworkNewtonSkipConfirmation { static constexpr bool value = false; };
struct NetworkBackpressureOperability { static constexpr bool value = false; };
struct NetworkBackpressureGroupAware { static constexpr bool value = false; };
struct KeepStoppedAfterFailedReopen { static constexpr bool value = false; };
struct NetworkNewtonFreeWells { static constexpr bool value = false; };
struct NetworkNewtonGroupRows { static constexpr bool value = false; };
struct NetworkNewtonSafeguardedStep { static constexpr bool value = false; };
template<class Scalar>
struct NetworkNewtonSafeguardShare { static constexpr Scalar value = 0.1; };
struct WellTestNetworkPrecheck { static constexpr bool value = false; };
struct NetworkReopenFlowingPoint { static constexpr bool value = false; };
struct NetworkHoldDyingNodes { static constexpr bool value = false; };
template<class Scalar>
struct NetworkNewtonMarginalShut { static constexpr Scalar value = 0.0; };
struct NetworkNewtonCliffShut { static constexpr bool value = false; };
struct NetworkNewtonLineSearch { static constexpr bool value = false; };
struct NetworkKeepFlowingProducers { static constexpr bool value = false; };
template<class Scalar>
struct GroupSwitchTolerance { static constexpr Scalar value = 0.0; };
struct GroupSwitchOnBalancedNetwork { static constexpr bool value = false; };
struct NetworkNewtonGroupActiveSet { static constexpr bool value = false; };
struct NetworkAutochoke { static constexpr bool value = false; };
struct NetworkAutochokeBracketSamples { static constexpr int value = 300; };
struct NetworkComplementarity { static constexpr bool value = false; };
struct GasLiftNetworkResponse { static constexpr bool value = false; };
struct NetworkDumpFailures { static constexpr auto value = ""; };
// Reservoir coupling: when false (default) the master exchanges node pressures
// and slave rates with the slaves once per master inner network sub-iteration
// (tight coupling).  When true, the exchange happens only once per master outer network
// iteration (loose coupling).
struct RcNetworkLooseCoupling { static constexpr bool value = false; };
struct NonlinearSolver { static constexpr auto value = "newton"; };
struct LocalSolveApproach { static constexpr auto value = "gauss-seidel"; };
struct MaxLocalSolveIterations { static constexpr int value = 20; };
struct NewtonMinIterations { static constexpr int value = 1; };

struct WellGroupConstraintsMaxIterations { static constexpr int value = 1; };
template<class Scalar>
struct GroupControlFractionTolerance { static constexpr Scalar value = 1e-4; };
template<class Scalar>
struct LocalToleranceScalingMb { static constexpr Scalar value = 1.0; };

template<class Scalar>
struct LocalToleranceScalingCnv { static constexpr Scalar value = 0.1; };
struct NlddNumInitialNewtonIter { static constexpr int value = 1; };
template<class Scalar>
struct NlddRelativeMobilityChangeTol { static constexpr Scalar value = 0.1; };
struct NlddNumOverlapLayers { static constexpr int value = 1; };
struct NlddSkipDistributedWellDomains { static constexpr bool value = false; };
template<class Scalar>
struct NlddGlobalStepDamping { static constexpr Scalar value = 1.0; };
struct NlddRelaxOnStagnation { static constexpr bool value = false; };
struct NumLocalDomains { static constexpr int value = 0; };

template<class Scalar>
struct LocalDomainsPartitioningImbalance { static constexpr Scalar value = 1.03; };

struct LocalDomainsPartitioningMethod { static constexpr auto value = "zoltan"; };
struct LocalDomainsPartitionWellNeighborLevels { static constexpr int value = 1; };
struct LocalDomainsOrderingMeasure { static constexpr auto value = "maxpressure"; };

struct ConvergenceMonitoring { static constexpr bool value = false; };
struct ConvergenceMonitoringCutOff { static constexpr int value = 6; };
template<class Scalar>
struct ConvergenceMonitoringDecayFactor { static constexpr Scalar value = 0.75; };


template<class Scalar>
struct NupcolGroupRateTolerance { static constexpr Scalar value = 0.001; };

} // namespace Opm::Parameters

namespace Opm {

/// Solver parameters for the NonlinearSystemBlackOilReservoir.
template <class Scalar>
struct BlackoilModelParameters
{
public:
    /// Max relative change in bhp in single iteration.
    Scalar dbhp_max_rel_;
    /// Max absolute change in well volume fraction in single iteration.
    Scalar dwell_fraction_max_;
    /// Injectivity multiplier oscillation threshold
    Scalar inj_mult_osc_threshold_;
    /// Injectivity multiplier dampening multiplier
    Scalar inj_mult_damp_mult_;
    /// Minimum damping factor for injectivity multipliers
    Scalar inj_mult_min_damp_factor_;
    /// Absolute max limit for residuals.
    Scalar max_residual_allowed_;
    //// Max allowed pore volume faction where CNV is violated. Below the
    //// relaxed tolerance tolerance_cnv_relaxed_ is used.
    Scalar relaxed_max_pv_fraction_;
    /// Relative mass balance tolerance (total mass balance error).
    Scalar tolerance_mb_;
    /// Relaxed mass balance tolerance (can be used when iter >= min_strict_mb_iter_).
    Scalar tolerance_mb_relaxed_;
    /// Relative energy balance tolerance (total energy balance error).
    Scalar tolerance_energy_balance_;
    /// Relaxed energy balance tolerance (can be used when iter >= min_strict_mb_iter_).
    Scalar tolerance_energy_balance_relaxed_;
    /// Local convergence tolerance (max of local saturation errors).
    Scalar tolerance_cnv_;
    /// Relaxed local convergence tolerance (can be used when iter >= min_strict_cnv_iter_ && cnvViolatedPV < relaxed_max_pv_fraction_).
    Scalar tolerance_cnv_relaxed_;
    /// Local energy convergence tolerance (max of local energy errors).
    Scalar tolerance_cnv_energy_;
    /// Relaxed local energy convergence tolerance (can be used when iter >= min_strict_cnv_iter_ && cnvViolatedPV < relaxed_max_pv_fraction_).
    Scalar tolerance_cnv_energy_relaxed_;
    /// Max pressure change during a Newton iteration (TUNINGDP item = TRGDDP)
    Scalar tolerance_max_dp_;
    /// Max saturation change during a Newton iteration (TUNINGDP item = TRGDDS)
    Scalar tolerance_max_ds_;
    /// Max RS change during a Newton iteration (TUNINGDP item = TRGDDRS)
    Scalar tolerance_max_drs_;
    /// Max RV change during a Newton iteration (TUNINGDP item = TRGDDRV)
    Scalar tolerance_max_drv_;
    /// Well convergence tolerance.
    Scalar tolerance_wells_;
    /// Tolerance for the well control equations
    //  TODO: it might need to distinguish between rate control and pressure control later
    Scalar tolerance_well_control_;
    /// Tolerance for the pressure equations for multisegment wells
    Scalar tolerance_pressure_ms_wells_;
    /// Relaxed tolerance for for the well flow residual
    Scalar relaxed_tolerance_flow_well_;

    /// Relaxed tolerance for the MSW pressure solution
    Scalar relaxed_tolerance_pressure_ms_well_;

    /// Maximum pressure change over an iteratio for ms wells
    Scalar max_pressure_change_ms_wells_;

    /// Maximum inner iteration number for ms wells
    int max_inner_iter_ms_wells_;

    /// Strict inner iteration number for wells
    int strict_inner_iter_wells_;

    /// Newton iteration where wells are stricly convergent
    int strict_outer_iter_wells_;

    /// Regularization factor for wells
    Scalar regularization_factor_wells_;

    /// Maximum newton iterations with inner well iterations
    int max_niter_inner_well_iter_;

    /// Whether to shut unsolvable well
    bool shut_unsolvable_wells_;

    /// Maximum inner iteration number for standard wells
    int max_inner_iter_wells_;

    /// Maximum iteration number of the well equation solution
    int max_welleq_iter_;

    /// Tolerance for time step in seconds where single precision can be used
    /// for solving for the Jacobian
    Scalar maxSinglePrecisionTimeStep_;

    /// Minimum number of Newton iterations before we can use relaxed CNV convergence criterion
    int min_strict_cnv_iter_;

    /// Minimum number of Newton iterations before we can use relaxed MB convergence criterion
    int min_strict_mb_iter_;

    /// Solve well equation initially
    bool solve_welleq_initially_;

    /// Pre solve and iterate network model
    bool pre_solve_network_;

    /// Update scaling factors for mass balance equations
    bool update_equations_scaling_;

    /// Try to detect oscillation or stagnation
    bool use_update_stabilization_;

    /// Whether to use MultisegmentWell to handle multisegment wells
    /// it is something temporary before the multisegment well model is considered to be
    /// well developed and tested.
    /// if it is false, we will handle multisegment wells as standard wells, which will be
    /// the default behavoir for the moment. Later, we might set it to be true by default if necessary
    bool use_multisegment_well_;

    /// The file name of the deck
    std::string deck_file_name_;

    /// Whether to add influences of wells between cells to the matrix and preconditioner matrix
    bool matrix_add_well_contributions_;

    /// Whether to check well operability
    bool check_well_operability_;
    /// Whether to check well operability during iterations
    bool check_well_operability_iter_;

    /// Maximum number of times a well can switch to the same control
    int max_number_of_well_switches_;

    /// Maximum number of times group can switch to the same control
    int max_number_of_group_switches_;

    /// Whether to approximate segment densities by averaging over segment and its outlet
    bool use_average_density_ms_wells_;

    /// Whether to allow control switching during local well solutions
    bool local_well_solver_control_switching_;

    /// Whether to use implicit IPR for thp stability checks and solution search
    bool use_implicit_ipr_;

    /// Whether to allow checking/changing to group controls during inner well iterations
    bool check_group_constraints_inner_well_iterations_;

    /// Maximum number of iterations in the network solver before relaxing tolerance
    int network_max_strict_outer_iterations_;

    /// Maximum number of iterations in the network solver before giving up
    int network_max_outer_iterations_;

    /// Maximum number of sub-iterations to update network pressures (within a single well/group control update)
    int network_max_sub_iterations_;

    /// Damping factor in the inner network pressure update iterations
    Scalar network_pressure_update_damping_factor_;

    /// Maximum pressure update in the inner network pressure update iterations
    Scalar network_max_pressure_update_in_bars_;

    /// Which networks use the bracketing/secant node-pressure update in the inner network
    /// iterations instead of the damped one: "injection" (default), "all" or "none"
    std::string network_pressure_update_secant_;

    /// How the production and injection networks are solved: "fixedpoint"
    /// (default) relaxes the node pressures against the wells; "newton" solves
    /// pressures and rates simultaneously with an analytic Jacobian, falling
    /// back to the fixed point when it does not converge.
    std::string network_solver_;

    /// Let the network place the split of a group's injection total itself.
    bool network_group_control_;

    /// Failed production network solves per tree and time step after which the
    /// rest of the step uses the relaxed update (--network-solver=newton; 0: no limit).
    int network_newton_max_failures_;

    /// When that limit is reached, fail the time step and redo it with the
    /// relaxed update from its start instead of finishing it with it.
    bool network_newton_relaxed_retry_;

    /// Re-solves of a failed production network solve with the wells blocking
    /// it pinned at their current rates; 0 off.
    int network_newton_pin_blockers_;

    /// Past the network's balancing window, balance it again when a production
    /// group is over a rate target; at most this many times per time step.
    int network_newton_late_group_checks_;

    /// A production group above a rate target when the Newton iterations converge
    /// goes to OPM's group control for the rest of the attempt.
    bool network_newton_late_group_switch_;

    /// How far over a target a converged group must be to be handed over; < 0: the
    /// group switch tolerance.
    Scalar network_newton_late_group_switch_tolerance_;

    /// In the last network balance of the window, the group active set counts each
    /// free well at no less than it produces now.
    bool network_newton_active_set_actual_rates_;
    /// The same in every network balance.
    bool network_newton_active_set_actual_rates_all_;

    /// Keep each well's control through a Newton network solve, decided from its
    /// start; re-decide and solve again outside the Newton until it holds.
    bool network_newton_fixed_controls_;

    /// The group active set's decided groups as exact target rows of the network
    /// solve, with the limited wells on their shares at the rows' multipliers.
    bool network_newton_exact_group_targets_;

    /// Relative tolerance on the inflow lines the Newton network solve used, at the
    /// wells' re-solved operating points; above it the network is solved again.
    Scalar network_newton_ipr_tolerance_;

    /// Offer dynamically stopped producers to the Newton network solve with a
    /// trial inflow, and reopen those that flow in its solution.
    bool network_newton_reopen_candidates_;

    /// Log how the Newton network solution and the wells' rates sit against the
    /// group active set's decisions.
    bool network_newton_check_;

    /// Use the unclipped flow derivative of production VFP tables.
    bool vfp_unclipped_flo_derivative_;

    /// In a solve at a fixed BHP, reopen a stopped well without its THP threshold.
    bool reopen_ignore_thp_at_fixed_control_;

    /// Maximum Newton iterations in one simultaneous network solve.
    int network_newton_max_iterations_;

    /// Bound the step from the previous node pressures to the solved ones
    /// (bracketing/secant update) instead of taking the solved pressures.
    bool network_newton_damped_step_;

    /// In the network sub-iterations, solve each THP well that the network
    /// solution has on its tubing at the BHP from that solution.
    bool network_newton_bhp_resolve_;
    /// Check a producer's re-opening against the back-pressure its own rate
    /// puts on its network node.
    bool network_backpressure_operability_;
    /// The back-pressure check lets the group's other wells give way: from the
    /// solved network under the Newton solver, by group compensation otherwise.
    bool network_backpressure_group_aware_;

    /// Do not re-open a well, stopped during its local solve, whose re-open
    /// trial in the same solve failed.
    bool keep_stopped_after_failed_reopen_;

    /// End a network balance after the wells are re-solved at a converged
    /// simultaneous solution, without a sub-iteration to confirm it.
    bool network_newton_skip_confirmation_;

    /// Newton network solve: no well pinned at its rate; each well is held by
    /// the least of its tubing, bhp limit, own rate limits and group target.
    bool network_newton_free_wells_;
    /// Newton network solve: group-controlled wells share their controlling
    /// group's target, redistributed when some of them cannot deliver.
    bool network_newton_group_rows_;
    /// Full step only for trees whose solved pressures every flowing well lifts.
    bool network_newton_safeguarded_step_;
    /// Share of a node's flow its unlifted wells must carry before the
    /// safeguard bounds the step.
    Scalar network_newton_safeguard_share_;
    /// Skip the full well test of a producer under a production network when
    /// a cheap check finds no operable point at its node pressure.
    bool well_test_network_precheck_;
    /// Test a producer whose node pressure leaves it no stable point at the
    /// node pressure its own flow would give, and start its node there.
    bool network_reopen_flowing_point_;
    /// Keep a node whose flow dies within a time step at its last converged
    /// pressure for the rest of that step.
    bool network_hold_dying_nodes_;
    /// Newton network solve: shut wells whose tubing allows less than this
    /// fraction of their current rate at the start pressure; 0 off.
    Scalar network_newton_marginal_shut_;
    /// Newton network solve: shut wells whose thp crossing is a jump of the tubing curve.
    bool network_newton_cliff_shut_;
    /// Newton network solve: backtracking line search instead of the full step.
    bool network_newton_line_search_;
    /// Do not shut a producer that flows at the end of a time step only because
    /// it fails the THP operability check at its network node pressure.
    bool network_keep_flowing_producers_;
    /// Relative band around production rate targets for switching groups and
    /// wells onto them, and for releasing groups from them; 0 off.
    Scalar group_switch_tolerance_;
    /// Check group controls only on rates from a balanced (or solved) network.
    bool group_switch_on_balanced_network_;
    /// The simultaneous production network solve decides which production
    /// groups are on their rate targets and which wells on group control.
    bool network_newton_group_active_set_;

    /// Path prefix for writing network systems that fail to converge; empty off.
    std::string network_dump_failures_;
    bool network_autochoke_ = false;
    int network_autochoke_bracket_samples_ = 300;
    bool network_complementarity_ = false;
    bool gaslift_network_response_ = false;

    /// Reservoir coupling: use loose (per-outer-iteration) master/slave network
    /// coupling instead of the default tight (per-sub-iteration) coupling.
    bool rc_network_loose_coupling_;

    /// Maximum number of iterations in the well/group switch algorithm
    int well_group_constraints_max_iterations_;

    /// Maximum number of status switches (open<->stop> in local well iterations
    int max_well_status_switch_inner_iter_;

    /// Maximum number of status switches (open<->stop> during a time step
    int max_well_status_switch_;

    /// Lower tolerance for the guiderate ratio or well-fraction of active phase before switching to group fallback control
    Scalar group_control_fraction_tolerance_;

    /// Nonlinear solver type: newton or nldd
    std::string nonlinear_solver_;

    /// 'jacobi' and 'gauss-seidel' supported
    DomainSolveApproach local_solve_approach_{DomainSolveApproach::Jacobi};

    /// Maximum number of Newton iterations per time step
    int newton_max_iter_;

    /// Minimum number of Newton iterations per time step
    int newton_min_iter_;

    int max_local_solve_iterations_;

    Scalar local_tolerance_scaling_mb_;
    Scalar local_tolerance_scaling_cnv_;

    int nldd_num_initial_newton_iter_{1};
    /// Threshold for single cell relative mobility change in NLDD
    Scalar nldd_relative_mobility_change_tol_;
    /// Number of layers of overlap cells added around each NLDD subdomain
    int nldd_num_overlap_layers_{1};
    /// Leave subdomains with connections of distributed wells to the global iterations
    bool nldd_skip_distributed_well_domains_{false};
    /// Scale of the reservoir update of the global Newton step after the subdomain solves
    Scalar nldd_global_step_damping_{1.0};
    /// Relax the global step also when the NLDD iterations stagnate
    bool nldd_relax_on_stagnation_{false};
    int num_local_domains_{0};
    Scalar local_domains_partition_imbalance_{1.03};
    std::string local_domains_partition_method_;
    int local_domains_partition_well_neighbor_levels_{1};
    DomainOrderingMeasure local_domains_ordering_{DomainOrderingMeasure::MaxPressure};

    bool write_partitions_{false};

    /// Struct holding convergence monitor params
    struct ConvergenceMonitorParams
    {
        /// Whether to enable convergence monitoring
        bool enabled_;
        /// Cut-off limit for convergence monitoring
        int cutoff_;
        /// Decay factor used in convergence monitoring
        Scalar decay_factor_;
    };

    ConvergenceMonitorParams monitor_params_; //!< Convergence monitoring parameters

    // Relative tolerance of group rates (VREP, REIN)
    // If violated the nupcol wellstate is updated
    Scalar nupcol_group_rate_tolerance_;

    /// Enable the production group-tree balancing predictor
    bool enable_group_tree_balancer_;

    /// Run the production group-tree balancer once before each network
    /// sub-iteration, so the network solve sees balanced group targets.
    bool network_group_tree_balancer_;

    /// Under network_group_tree_balancer_, include each network well's own
    /// back-pressure in its balancer limit.
    bool network_group_tree_balancer_backpressure_;

    /// Relative tolerance for the group-tree balancer convergence check
    Scalar group_tree_balancer_tolerance_;

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
      // Only dynamic state is serialized. Static configuration remains sourced
      // from CLI/deck parameters and defaults on construction.
      serializer(tolerance_cnv_);
      serializer(tolerance_cnv_relaxed_);
      serializer(tolerance_mb_);
      serializer(tolerance_mb_relaxed_);
      serializer(newton_max_iter_);
      serializer(newton_min_iter_);
      serializer(tolerance_max_dp_);
      serializer(tolerance_max_ds_);
      serializer(tolerance_max_drs_);
      serializer(tolerance_max_drv_);
    }

    static BlackoilModelParameters serializationTestObject();

    bool operator==(const BlackoilModelParameters& other) const;

    /// Construct from user parameters or defaults.
    BlackoilModelParameters();

    static void registerParameters();
};

} // namespace Opm

#endif // OPM_BLACKOILMODELPARAMETERS_HEADER_INCLUDED

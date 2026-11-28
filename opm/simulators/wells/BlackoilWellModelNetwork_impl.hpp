/*
  Copyright 2016 - 2019 SINTEF Digital, Mathematics & Cybernetics.
  Copyright 2016 - 2018 Equinor ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 Norce AS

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

#ifndef OPM_BLACKOILWELLMODEL_NETWORK_IMPL_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_NETWORK_IMPL_HEADER_INCLUDED

// Improve IDE experience
#ifndef OPM_BLACKOILWELLMODEL_NETWORK_HEADER_INCLUDED
#include <config.h>
#include <opm/simulators/wells/BlackoilWellModelNetwork.hpp>
#include <opm/simulators/wells/WellHelpers.hpp>
#endif

#include <opm/common/TimingMacros.hpp>
#include <opm/common/utility/numeric/RootFinders.hpp>

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/TargetCalculator.hpp>
#include <opm/simulators/wells/WellBhpThpCalculator.hpp>
#include <opm/simulators/wells/WellSolveRecovery.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <optional>
#include <string>
#include <type_traits>

namespace Opm {

template<typename TypeTag>
BlackoilWellModelNetwork<TypeTag>::
BlackoilWellModelNetwork(BlackoilWellModel<TypeTag>& well_model)
    : BaseType(well_model)
    , well_model_(well_model)
{}

template<typename TypeTag>
void
BlackoilWellModelNetwork<TypeTag>::
doPreStepRebalance(DeferredLogger& deferred_logger)
{
    OPM_TIMEFUNCTION();
    const double dt = well_model_.simulator().timeStepSize();
    // TODO: should we also have the group and network backed-up
    //       here in case the solution did not get converged?
    auto& well_state = well_model_.wellState();

    const bool changed_well_group =
        well_model_.updateWellControlsAndNetwork(/*mandatory_network_balance=*/true,
                                                 dt,
                                                 deferred_logger);
    well_model_.assembleWellEqWithoutIteration(dt);
    const bool converged =
        well_model_.getWellConvergence(well_model_.B_avg(), true).converged() &&
        !changed_well_group;

    OPM_BEGIN_PARALLEL_TRY_CATCH();
    // A well that fails numerically should not make the whole time step fail. It is stopped
    // and solved with zero rate, as is done for wells that can not be solved in the inner well
    // iterations. The well is solved again, and can be reopened, in the Newton iterations of the
    // time step. A well can be distributed over several ranks, so if it fails on one of them,
    // all ranks of the well recover, as the recovery contains collective operations. Other failures
    // are thrown after all wells are solved, so that the ranks of a well are not left waiting for
    // a rank that has stopped solving the wells.
    // The state of the well that is solved is kept to be able to restore it if the well fails. The recovery
    // is done before the next well is solved, so only one state is needed.
    std::optional<std::remove_cvref_t<decltype(well_state.well(0))>> state_before_step;
    solveWellsWithSharedRecovery(
        this->well_model_,
        [](const auto& well) -> const auto& { return well->parallelWellInfo().communication(); },
        [&](auto& well) {
            state_before_step = well_state.well(well->indexOfWell());
            well->solveEqAndUpdateWellState(well_model_.simulator(),
                                            well_model_.groupStateHelper(),
                                            well_state);
        },
        [&](auto& well, const bool failed_on_this_rank, const std::string& reason) {
            // log on the ranks where the well failed only, not once more for each other rank of the well
            if (failed_on_this_rank) {
                deferred_logger.warning("PRESTEP_NETWORK_REBALANCE_WELL_FAILED",
                                        fmt::format("Well {} failed during the initial (pre-step) network balance ({}). "
                                                    "The well is stopped and solved with zero rate.",
                                                    well->name(), reason));
            }
            well_state.well(well->indexOfWell()) = state_before_step.value();
            try {
                well->updatePrimaryVariables(well_model_.groupStateHelper());
            } catch (const NumericalProblem&) {
                // The recovery must not fail the time step. The solve with zero rate below
                // handles a state that is not finite.
            }
            well->stopWellAndSolveWithZeroRate(well_model_.simulator(),
                                               dt,
                                               well_model_.groupStateHelper(),
                                               well_state);
        });
    OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModelNetwork::doPreStepRebalance() failed: ",
                                well_model_.simulator().vanguard().grid().comm());

    if (!converged) {
        deferred_logger.warning("Initial (pre-step) network balance did not converge.");
    }
}

template<typename TypeTag>
std::tuple<bool, typename BlackoilWellModelNetwork<TypeTag>::Scalar>
BlackoilWellModelNetwork<TypeTag>::
update(const bool mandatory_network_balance,
       DeferredLogger& deferred_logger,
       const bool relax_network_tolerance)
{
    OPM_TIMEFUNCTION();
    const int episodeIdx = well_model_.simulator().episodeIndex();
    if (!well_model_.wellsActive() && !details::anyNetworkActive(well_model_.schedule(), episodeIdx)) {
        return {/*more_network_update=*/false, /*network_imbalance=*/0.0};
    }

    const auto& comm = well_model_.simulator().vanguard().grid().comm();

    if (well_model_.param().network_backpressure_operability_) {
        // Let each producer under the production network see what its own rate
        // does to its node pressure, for its operability checks.
        const auto& prod_network = well_model_.schedule()[episodeIdx].network();
        for (const auto& well : well_model_) {
            if (well->isProducer() && prod_network.active()
                && prod_network.has_node(well->wellEcl().groupName())) {
                const std::string name = well->name();
                well->setNetworkThpFunction([this, name](const std::vector<Scalar>& rates) {
                    return this->wellBackpressureThp(name, rates);
                });
            } else {
                well->setNetworkThpFunction({});
            }
        }
    }

    // network related
    Scalar network_imbalance = 0.0;
    bool more_network_update = false;
    if (this->shouldBalance(episodeIdx) || mandatory_network_balance) {
        OPM_TIMEBLOCK(BalanceNetwork);
        const double dt = well_model_.simulator().timeStepSize();
        this->noteNetworkTimeStep(well_model_.simulator().time(), dt);
        // Calculate common THP for subsea manifold well group (item 3 of NODEPROP set to YES)
        const bool well_group_thp_updated = computeWellGroupThp(dt, deferred_logger);
        const int max_number_of_sub_iterations =
            well_model_.param().network_max_sub_iterations_;
        const Scalar network_pressure_update_damping_factor =
            well_model_.param().network_pressure_update_damping_factor_;
        const Scalar network_max_pressure_update =
            well_model_.param().network_max_pressure_update_in_bars_ * unit::barsa;
        const auto& secant_mode = well_model_.param().network_pressure_update_secant_;
        if (secant_mode != "injection" && secant_mode != "all" && secant_mode != "none") {
            OPM_DEFLOG_THROW(std::runtime_error,
                             "Invalid value '" + secant_mode + "' for --network-pressure-update-secant; "
                             "expected injection, all or none", deferred_logger);
        }
        const bool use_secant = secant_mode != "none";
        const bool secant_production = secant_mode == "all";
        // Only a deck with both a production and an injection network can have the
        // producers re-solved here feed an injection group target in the same
        // sub-iteration; nothing else pays for the extra group update.
        const auto active_networks = details::activeNetworks(well_model_.schedule(), episodeIdx);
        const auto has_domain = [&active_networks](const bool production)
        {
            return std::any_of(active_networks.begin(), active_networks.end(),
                               [production](const auto& n)
                               { return (n.domain == details::NetworkDomain::Production) == production; });
        };
        const bool refresh_group_data_between =
            has_domain(/*production=*/true) && has_domain(/*production=*/false);
        const auto& solver_mode = well_model_.param().network_solver_;
        if (solver_mode != "fixedpoint" && solver_mode != "newton") {
            OPM_DEFLOG_THROW(std::runtime_error,
                             "Invalid value '" + solver_mode + "' for --network-solver; "
                             "expected fixedpoint or newton", deferred_logger);
        }
        this->useNewtonSolver(solver_mode == "newton");
        // A differenced Jacobian is too coarse for stiff wells (a tenth of a bar
        // of drawdown): it fails where the assembled one converges, at a
        // multiple of the cost.
        this->useAnalyticJacobian(solver_mode == "newton");
        this->useNetworkGroupControl(well_model_.param().network_group_control_);
        this->useNetworkAutochoke(well_model_.param().network_autochoke_);
        this->setNewtonMaxFailures(well_model_.param().network_newton_max_failures_);
        this->useNewtonRelaxedRetry(solver_mode == "newton"
                                    && well_model_.param().network_newton_relaxed_retry_);
        this->setNewtonPinBlockers(well_model_.param().network_newton_pin_blockers_);
        this->setNewtonMaxIterations(well_model_.param().network_newton_max_iterations_);
        this->useNewtonFullStep(!well_model_.param().network_newton_damped_step_);
        // The BHP from the solution belongs to the THP the well is given only
        // when the wells get the solved pressures at once.
        const bool bhp_resolve = solver_mode == "newton" && this->newtonFullStep()
            && well_model_.param().network_newton_bhp_resolve_;
        const bool skip_confirmation = solver_mode == "newton" && this->newtonFullStep()
            && well_model_.param().network_newton_skip_confirmation_;
        this->useNetworkComplementarity(well_model_.param().network_complementarity_);
        this->useNetworkFreeWells(well_model_.param().network_newton_free_wells_);
        this->useNetworkGroupRows(well_model_.param().network_newton_group_rows_);
        this->useNetworkSafeguardedStep(well_model_.param().network_newton_safeguarded_step_,
                                        well_model_.param().network_newton_safeguard_share_);
        this->useNewtonMarginalShut(well_model_.param().network_newton_marginal_shut_);
        this->useNewtonCliffShut(well_model_.param().network_newton_cliff_shut_);
        this->useNewtonLineSearch(well_model_.param().network_newton_line_search_);
        this->useNewtonGroupActiveSet(solver_mode == "newton"
                                      && well_model_.param().network_newton_group_active_set_);
        this->useActiveSetActualRates(well_model_.param().network_newton_active_set_actual_rates_,
                                      well_model_.param().network_newton_active_set_actual_rates_all_);
        this->useNewtonFixedControls(well_model_.param().network_newton_fixed_controls_);
        this->useNewtonExactTargets(well_model_.param().network_newton_exact_group_targets_);
        this->useNewtonReopenCandidates(solver_mode == "newton"
                                        && well_model_.param().network_newton_reopen_candidates_);
        this->useNewtonCheck(well_model_.param().network_newton_check_);
        this->setGroupSwitchTolerance(well_model_.param().group_switch_tolerance_);
        this->useGasLiftNetworkResponse(well_model_.param().gaslift_network_response_);
        this->useBalancerBackpressure(well_model_.param().network_group_tree_balancer_
                                      && well_model_.param().network_group_tree_balancer_backpressure_);
        this->useBackpressureGroupAware(well_model_.param().network_backpressure_group_aware_);
        // Every rank solves the same system; one writes it.
        this->dumpNetworkFailuresTo(well_model_.comm().rank() == 0
                                    ? well_model_.param().network_dump_failures_ : std::string{});
        if (solver_mode == "newton") {
            // The simultaneous solve needs every well's rate response to its own
            // bhp. That is the implicit IPR, which the well solve maintains only
            // where its own control logic happens to need it -- never for
            // injectors, and for producers only on some paths. Refresh it here
            // for all of them, or a network solve arrives with a well it cannot
            // linearise and hands the whole network back to the relaxed update.
            const auto& prod_network = well_model_.schedule()[episodeIdx].network();
            for (const auto& well : well_model_) {
                if (well->wellEcl().predictionMode()) {
                    well->updateIPRImplicit(well_model_.simulator(),
                                            well_model_.groupStateHelper(),
                                            well_model_.wellState());
                    if (this->newton_reopen_candidates_ && well->isProducer() && well->wellIsStopped()
                        && !well->networkTrialTried() && !well->networkReopened()
                        && well->wellEcl().vfp_table_number() > 0
                        && well->wellHasTHPConstraints(well_model_.summaryState())
                        && prod_network.active() && prod_network.has_node(well->wellEcl().groupName())
                        && well_model_.wellState().well(well->indexOfWell()).status == WellStatus::OPEN) {
                        well->computeNetworkTrialIpr(well_model_.simulator(),
                                                     well_model_.groupStateHelper(),
                                                     well_model_.wellState());
                    }
                    // The tubing table's datum is not the well's reference
                    // depth; the well's thp evaluation corrects for it and
                    // the network system has to apply the same.
                    const int table = well->wellEcl().vfp_table_number();
                    Scalar dp = 0.0;
                    if (table > 0) {
                        const auto& vfp = well_model_.getVFPProperties();
                        const Scalar datum = well->isInjector()
                            ? vfp.getInj()->getTable(table).getDatumDepth()
                            : vfp.getProd()->getTable(table).getDatumDepth();
                        // wellhelpers::computeHydrostaticCorrection, inline.
                        dp = well->refDensity() * well->gravity() * (datum - well->refDepth());
                    }
                    this->setWellVfpDp(well->name(), dp);
                }
            }
        }

        bool more_network_sub_update = false;
        const bool balance_group_tree = well_model_.param().network_group_tree_balancer_
            && has_domain(/*production=*/true);
        for (int i = 0; i < max_number_of_sub_iterations; i++) {
            if (balance_group_tree) {
                // Group targets balanced at the current node pressures, so the
                // network solve pins the group-controlled wells at rates the
                // group tree can deliver. The newton path has just refreshed
                // every IPR before the first sub-iteration.
                well_model_.balanceProductionGroupTree(/*refresh_ipr=*/!(solver_mode == "newton" && i == 0),
                                                       deferred_logger);
            }
            const auto local_network_imbalance =
                this->updatePressures(episodeIdx,
                                      network_pressure_update_damping_factor,
                                      network_max_pressure_update,
                                      use_secant,
                                      secant_production);
            network_imbalance = comm.max(local_network_imbalance);
            // Candidates the solve lets flow are opened at its operating point;
            // their own solve below decides whether they stay open.
            const auto reopens = this->takeNetworkReopens();
            for (const auto& [name, point] : reopens) {
                for (const auto& well : well_model_) {
                    if (well->name() != name || !well->wellIsStopped()) {
                        continue;
                    }
                    well->openWell();
                    well->setNetworkReopened();
                    auto& ws = well_model_.wellState().well(well->indexOfWell());
                    const auto& pu = well_model_.phaseUsage();
                    const std::array<int, 3> canonical{IndexTraits::waterPhaseIdx, IndexTraits::oilPhaseIdx,
                                                       IndexTraits::gasPhaseIdx};
                    for (int ph = 0; ph < 3; ++ph) {
                        if (pu.phaseIsActive(canonical[ph])) {
                            ws.surface_rates[pu.canonicalToActivePhaseIdx(canonical[ph])] = -point.q[ph];
                        }
                    }
                    ws.bhp = point.bhp;
                    ws.thp = point.thp;
                    ws.production_cmode = Well::ProducerCMode::THP;
                    well->updatePrimaryVariables(well_model_.groupStateHelper());
                }
                if (comm.rank() == 0) {
                    OpmLog::debug(fmt::format("Network: reopening {} at bhp {:.2f} bar, thp {:.2f} bar, "
                                              "where the production solve has it flowing",
                                              name, point.bhp / unit::barsa, point.thp / unit::barsa));
                }
            }
            if (this->newton_relaxed_retry_ && comm.max(this->newton_retry_requested_ ? 1 : 0) > 0) {
                // The step will be redone; balancing it further is wasted.
                break;
            }
            const auto& balance = well_model_.schedule()[episodeIdx].network_balance();
            constexpr Scalar relaxation_factor = 10.0;
            const Scalar tolerance =
                relax_network_tolerance ? relaxation_factor * balance.pressure_tolerance()
                                        : balance.pressure_tolerance();
            more_network_sub_update = this->active() && (network_imbalance > tolerance || !reopens.empty());
#ifdef RESERVOIR_COUPLING_ENABLED
            if (well_model_.isReservoirCouplingMaster()) {
                // Tight reservoir-coupling: exchange node pressures and slave rates with the
                // slaves per inner sub-iteration. Must run before the break below so the converged
                // sub-iteration still feeds back the slaves' rates.
                well_model_.rescoupHelper().maybeExchangeNetworkSubIterationWithSlaves();
            }
#endif
            if (!more_network_sub_update) {
                break;
            }

            // Re-solve the producers before the injectors: an injection group target
            // (GCONINJE VREP/REIN) is a function of the produced voidage, so the
            // injectors must see this sub-iteration's production, not the previous
            // one's. The intermediate group update is skipped when no injection
            // network is active, which keeps production-only runs unchanged.
            // A rank leaving this loop at a failing well would meet the next distributed
            // well's collectives, and the global ones below, alone: finish, then fail together.
            std::string failed_wells;
            const auto resolve = [&](const bool injectors)
            {
                for (const auto& well : well_model_) {
                    if (well->isInjector() != injectors || !well->wellEcl().predictionMode()) {
                        continue;
                    }
                    const auto domain = details::domainForWell(*well);
                    if (!domain.has_value()) {
                        continue;
                    }
                    const auto it = this->nodePressures(*domain).find(well->wellEcl().groupName());
                    if (it != this->nodePressures(*domain).end()) try {
                        // A THP producer the network solution has on its tubing is
                        // solved at the solution's BHP: its THP control would
                        // land there too (the system and the well model agree),
                        // at more cost. The well solves after the balance
                        // restore THP control.
                        bool solved = false;
                        if (bhp_resolve && well->isProducer()
                            && well_model_.wellState().well(well->indexOfWell()).production_cmode
                                   == Well::ProducerCMode::THP) {
                            auto& ws = well_model_.wellState().well(well->indexOfWell());
                            std::vector<Scalar> rates(ws.surface_rates.begin(), ws.surface_rates.end());
                            Scalar bhp = ws.bhp;
                            if (this->predictedWellState(well->name(), rates, bhp)) {
                                solved = well->solveWellAtFixedBhp(well_model_.simulator(), dt, bhp,
                                                                   well_model_.groupStateHelper(),
                                                                   well_model_.wellState());
                                ws.thp = well->getTHPConstraint(well_model_.summaryState());
                            }
                        }
                        if (!solved) {
                            well->prepareWellBeforeAssembling(well_model_.simulator(),
                                                              dt,
                                                              well_model_.groupStateHelper(),
                                                              well_model_.wellState());
                        }
                        // Option B: after re-solving at the current network THP, update
                        // ws.well_potentials for injection wells.  The rate_less_than_potential
                        // check in WellConstraints::activeInjectionConstraint compares current
                        // injection rates against ws.well_potentials to decide whether switching
                        // to THP mode would increase or decrease injection.  The potentials are
                        // normally computed once per timestep at the static WCONINJE THP and are
                        // stale during network iterations.  Refreshing them here (from the rate
                        // the well just solved to under the current network THP) makes the check
                        // accurate for subsequent outer iterations.
                        if (well->isInjector()) {
                            auto& ws = well_model_.wellState().well(well->indexOfWell());
                            if (ws.injection_cmode == Well::InjectorCMode::THP) {
                                const int np = well_model_.numPhases();
                                for (int p = 0; p < np; ++p) {
                                    ws.well_potentials[p] =
                                        std::max(Scalar{0.0}, ws.surface_rates[p]);
                                }
                            }
                        }
                    } catch (const std::exception& e) {
                        failed_wells += fmt::format(" {} ({})", well->name(), e.what());
                    }
                }
            };
            resolve(/*injectors=*/false);
            if (refresh_group_data_between) {
                well_model_.updateAndCommunicateGroupData(episodeIdx, /*update_wellgrouptarget*/ true);
            }
            resolve(/*injectors=*/true);
            if (comm.max(failed_wells.empty() ? 0 : 1) > 0) {
                const std::string msg = failed_wells.empty()
                    ? std::string{"A well solve in the network update failed on another rank"}
                    : "Well solves in the network update failed:" + failed_wells;
                OPM_THROW_NOLOG(NumericalProblem, msg);
            }
            well_model_.updateAndCommunicateGroupData(episodeIdx, /*update_wellgrouptarget*/ true);
            if (skip_confirmation && this->lastUpdateSolvedByNewton()) {
                // The inflow lines the solve used, at the bhp the wells reached in
                // their own solves: off by more than the tolerance, solve again
                // with fresh ones rather than leave it to the next Newton iteration.
                const Scalar ipr_tolerance = well_model_.param().network_newton_ipr_tolerance_;
                if (ipr_tolerance > Scalar{0} && i + 1 < max_number_of_sub_iterations) {
                    const Scalar mismatch = comm.max(this->productionIprMismatch());
                    if (mismatch > ipr_tolerance) {
                        if (comm.rank() == 0) {
                            OpmLog::debug(fmt::format("Network: inflow lines off by {:.3g} at the re-solved "
                                                      "wells (tolerance {:.3g}); solving the network again",
                                                      mismatch, ipr_tolerance));
                        }
                        for (const auto& well : well_model_) {
                            if (well->isProducer() && well->wellEcl().predictionMode()) {
                                well->updateIPRImplicit(well_model_.simulator(),
                                                        well_model_.groupStateHelper(),
                                                        well_model_.wellState());
                            }
                        }
                        continue;
                    }
                }
                // The wells now sit at a converged simultaneous solution; what
                // the re-solves left over is taken up by the next Newton
                // iteration instead of another sub-iteration here.
                more_network_sub_update = false;
                network_imbalance = 0.0;
                break;
            }
        }
        more_network_update = more_network_sub_update || well_group_thp_updated;
        if (solver_mode == "newton" && this->newton_check_) {
            this->logActiveSetStateCheck(episodeIdx);
        }
        if (solver_mode == "newton" && comm.rank() == 0) {
            const auto [solves, failed, seconds] = this->newtonSolveStats();
            OpmLog::debug(fmt::format("Network: {} simultaneous production solves so far, "
                                      "{} not converged, {:.2f} s", solves, failed, seconds));
            if (this->newton_fixed_controls_) {
                const auto [fixed, rounds, fallbacks] = this->newtonFixedStats();
                OpmLog::debug(fmt::format("Network: {} fixed-control solves so far, {} re-decided, "
                                          "{} solved with switching instead", fixed, rounds, fallbacks));
            }
        }
        if (balance_group_tree && comm.rank() == 0) {
            const auto [balances, seconds] = well_model_.groupTreeBalanceStats();
            OpmLog::debug(fmt::format("Network: {} group tree balances so far, {:.2f} s",
                                      balances, seconds));
        }
    }
    return { more_network_update, network_imbalance };
}

template <typename TypeTag>
bool
BlackoilWellModelNetwork<TypeTag>::
computeWellGroupThp(const double dt, DeferredLogger& local_deferredLogger)
{
    OPM_TIMEFUNCTION();
    const int reportStepIdx = well_model_.simulator().episodeIndex();
    // This function is only relevant for auto-choke groups, and
    // therefore as of now only relevant for the production network.
    // \TODO: If we later also want to support auto-choke groups in the
    // injection network, we should change this function also.
    const auto& network = well_model_.schedule()[reportStepIdx].network();
    const auto& balance = well_model_.schedule()[reportStepIdx].network_balance();
    const Scalar thp_tolerance = balance.thp_tolerance();

    if (!network.active()) {
        return false;
    }

    // With the simultaneous solve owning the choke nodes, the group thp is
    // already in the group state and the search below would fight it. Read
    // the parameters, not the flags: this runs before the flags are set on
    // the first pass of a step, and one pass of the search is enough to
    // register the group with a pressure nothing else will overwrite.
    if (well_model_.param().network_solver_ == "newton"
        && well_model_.param().network_autochoke_) {
        return false;
    }

    auto& well_state = well_model_.wellState();
    auto& group_state = well_model_.groupState();

    bool well_group_thp_updated = false;
    for (const std::string& nodeName : network.node_names()) {
        const bool has_choke = network.node(nodeName).as_choke();
        if (has_choke) {
            const auto& summary_state = well_model_.simulator().vanguard().summaryState();
            const Group& group = well_model_.schedule().getGroup(nodeName, reportStepIdx);

            //TODO: Auto choke combined with RESV control is not supported
            std::vector<Scalar> resv_coeff(Indices::numPhases, 1.0);

            const auto ctrl = group.productionControls(summary_state);
            auto cmode_tmp = ctrl.cmode;
            Scalar target_tmp{0.0};
            bool fld_none = false;
            if (cmode_tmp == Group::ProductionCMode::FLD || cmode_tmp == Group::ProductionCMode::NONE) {
                fld_none = true;
                // Target is set for an ancestor group. Target for autochoke group to be
                // derived via group guide rates
                const Scalar efficiencyFactor = 1.0;
                const Group& parentGroup = well_model_.schedule().getGroup(group.parent(), reportStepIdx);
                auto target = well_model_.groupStateHelper().
                    getAutoChokeGroupProductionTargetRate(group,
                                                          parentGroup,
                                                          resv_coeff,
                                                          efficiencyFactor);
                target_tmp = target.first;
                cmode_tmp = target.second;
            }
            using TargetCalculatorType =  GroupStateHelpers::TargetCalculator<Scalar, IndexTraits>;
            // Built on the control decided on above, not the group state's:
            // the state says NONE for a group under its limit, and the
            // calculator asserts on NONE.
            TargetCalculatorType tcalc{well_model_.groupStateHelper(), resv_coeff, cmode_tmp};
            if (!fld_none)
            {
                // Target is set for the autochoke group itself. Read it off the
                // deck control decided on above -- the group *state* may say NONE
                // when the group is under its limit, and asking the state for a
                // target then throws (NETWORK_MODEL5_STDW_AUTOCHK, day 3.2). A
                // group under its limit is simply a choke that ends up open.
                switch (cmode_tmp) {
                case Group::ProductionCMode::ORAT: target_tmp = ctrl.oil_target;    break;
                case Group::ProductionCMode::WRAT: target_tmp = ctrl.water_target;  break;
                case Group::ProductionCMode::GRAT: target_tmp = ctrl.gas_target;    break;
                case Group::ProductionCMode::LRAT: target_tmp = ctrl.liquid_target; break;
                case Group::ProductionCMode::RESV: target_tmp = ctrl.resv_target;   break;
                default:
                    target_tmp = well_model_.groupStateHelper().getProductionGroupTarget(group);
                }
            }

            const Scalar orig_target = target_tmp;

            auto mismatch = [&] (auto group_thp) {
                Scalar group_rate(0.0);
                Scalar rate(0.0);
                for (auto& well : well_model_) {
                    // The choke regulates the production of the group, so
                    // an injector in the group takes no part in the rate
                    // that is matched against the target.
                    if (well->isInjector()) {
                        continue;
                    }
                    std::string well_name = well->name();
                    auto& ws = well_state.well(well_name);
                    if (group.hasWell(well_name)) {
                        // A well without a VFP table cannot be put under THP
                        // control, so the common THP is not imposed on it.
                        if (well->wellEcl().vfp_table_number() > 0) {
                            well->setDynamicThpLimit(group_thp);
                        }
                        const auto inj_controls = Well::InjectionControls(0);
                        // The well equations are solved here to find the group
                        // THP, so the controls must carry the drawdown limit;
                        // callers that pass controls explicitly are required to
                        // have applied it.
                        const auto prod_controls =
                            well->productionControlsWithWeldraw(summary_state, ws);
                        well->iterateWellEqWithSwitching(well_model_.simulator(),
                                                         dt,
                                                         inj_controls,
                                                         prod_controls,
                                                         well_model_.groupStateHelper(),
                                                         well_state,
                                                         /*fixed_control=*/false,
                                                         /*fixed_status=*/false,
                                                         /*solving_with_zero_rate=*/false);
                        rate = -tcalc.calcModeRateFromRates(ws.surface_rates);
                        group_rate += rate;
                    }
                }
                return (group_rate - orig_target)/orig_target;
            };

            const auto upbranch = network.uptree_branch(nodeName);
            const auto it = this->node_pressures_.find((*upbranch).uptree_node());
            // Empty on the first pass of a run; dereferencing end() here
            // handed the group a garbage pressure.
            const Scalar nodal_pressure = (it != this->node_pressures_.end())
                ? it->second
                : network.node(nodeName).terminal_pressure().value_or(Scalar{0});
            Scalar well_group_thp = nodal_pressure;

            std::optional<Scalar> autochoke_thp;
            if (auto iter = this->well_group_thp_calc_.find(nodeName);
                iter != this->well_group_thp_calc_.end())
            {
                autochoke_thp = this->well_group_thp_calc_.at(nodeName);
            }

            using WellBhpThpCalculatorType = WellBhpThpCalculator<Scalar, IndexTraits>;
            //Find an initial bracket
            std::array<Scalar, 2> range_initial;
            if (!autochoke_thp.has_value()){
                Scalar min_thp, max_thp;
                // Retrieve the terminal pressure of the associated root of the manifold group
                std::string node_name =  nodeName;
                while (!network.node(node_name).terminal_pressure().has_value()) {
                    auto branch = network.uptree_branch(node_name).value();
                    node_name = branch.uptree_node();
                }
                min_thp = network.node(node_name).terminal_pressure().value();
                WellBhpThpCalculatorType::bruteForceBracketCommonTHP(mismatch, min_thp, max_thp);
                // Narrow down the bracket
                Scalar low1, high1;
                std::array<Scalar, 2> range = {Scalar{0.9}*min_thp, Scalar{1.1}*max_thp};
                std::optional<Scalar> appr_sol;
                WellBhpThpCalculatorType::bruteForceBracketCommonTHP(mismatch,
                                                                     range,
                                                                     low1,
                                                                     high1,
                                                                     appr_sol,
                                                                     0.0,
                                                                     local_deferredLogger,
                                                                     well_model_.param().network_autochoke_bracket_samples_);
                min_thp = low1;
                max_thp = high1;
                range_initial = {min_thp, max_thp};
            }

            if (!autochoke_thp.has_value() || autochoke_thp.value() > nodal_pressure) {
                // The bracket is based on the initial bracket or
                // on a range based on a previous calculated group thp
                std::array<Scalar, 2> range = autochoke_thp.has_value() ?
                    std::array<Scalar, 2>{Scalar{0.9} * autochoke_thp.value(),
                                          Scalar{1.1} * autochoke_thp.value()} : range_initial;
                Scalar low, high;
                std::optional<Scalar> approximate_solution;
                const Scalar tolerance1 = thp_tolerance;
                local_deferredLogger.debug("Using brute force search to bracket the group THP");
                const bool finding_bracket = WellBhpThpCalculatorType::
                    bruteForceBracketCommonTHP(mismatch,
                                               range,
                                               low,
                                               high,
                                               approximate_solution,
                                               tolerance1,
                                               local_deferredLogger,
                                               well_model_.param().network_autochoke_bracket_samples_);

                if (approximate_solution.has_value()) {
                    autochoke_thp = *approximate_solution;
                    local_deferredLogger.debug("Approximate group THP value found: "  +
                                               std::to_string(autochoke_thp.value()));
                } else if (finding_bracket) {
                    const Scalar tolerance2 = thp_tolerance;
                    const int max_iteration_solve = 100;
                    int iteration = 0;
                    autochoke_thp = RegulaFalsiBisection<ThrowOnError>::
                                     solve(mismatch,
                                           low,
                                           high,
                                           max_iteration_solve,
                                           tolerance2,
                                           iteration);
                    local_deferredLogger.debug(" bracket = [" + std::to_string(low) + ", " +
                                               std::to_string(high) + "], " +
                                               "iteration = " + std::to_string(iteration));
                    local_deferredLogger.debug("Group THP value = " + std::to_string(autochoke_thp.value()));
                } else {
                    autochoke_thp.reset();
                    local_deferredLogger.debug("Group THP solve failed due to bracketing failure");
                }
            }
             if (autochoke_thp.has_value()) {
                this->well_group_thp_calc_[nodeName] = autochoke_thp.value();
                // Note: The node pressure of the auto-choke node is set
                // to well_group_thp in computeNetworkPressures()
                // and must be larger or equal to the pressure of the uptree node of its branch.
                well_group_thp = std::max(autochoke_thp.value(), nodal_pressure);
            }

            for (auto& well : well_model_) {
                std::string well_name = well->name();

                if (well->isInjector() || !well->wellEcl().predictionMode())
                    continue;

                // As above: a well without a VFP table cannot be put under THP
                // control, so the auto-choke group THP is not imposed on it.
                if (group.hasWell(well_name)
                    && well->wellEcl().vfp_table_number() > 0) {
                    well->setDynamicThpLimit(well_group_thp);
                }
                const auto& ws = well_model_.wellState().well(well->indexOfWell());
                const bool thp_is_limit = ws.production_cmode == Well::ProducerCMode::THP;
                if (thp_is_limit) {
                    well->prepareWellBeforeAssembling(well_model_.simulator(),
                                                      dt,
                                                      well_model_.groupStateHelper(),
                                                      well_model_.wellState());
                }
            }

            // Use the group THP in computeNetworkPressures().
            const auto& current_well_group_thp = group_state.is_autochoke_group(nodeName)
                ? group_state.well_group_thp(nodeName)
                : 1e30;
            if (std::abs(current_well_group_thp - well_group_thp) > balance.pressure_tolerance()) {
                well_group_thp_updated = true;
                group_state.update_well_group_thp(nodeName, well_group_thp);
            }
        }
    }
    return well_group_thp_updated;
}

} // namespace Opm

#endif // OPM_BLACKOILWELLMODEL_NETWORK_IMPL_HEADER_INCLUDED

/*
  Copyright 2016 SINTEF ICT, Applied Mathematics.
  Copyright 2016 - 2017 Statoil ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 IRIS AS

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
#include <opm/simulators/wells/BlackoilWellModelNetworkGeneric.hpp>

#include <opm/input/eclipse/Schedule/GasLiftOpt.hpp>
#include <opm/input/eclipse/Schedule/Group/GSatProd.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>
#include <opm/input/eclipse/Schedule/VFPProdTable.hpp>
#include <opm/simulators/wells/network/NetworkGasLift.hpp>
#include <opm/simulators/wells/network/NetworkInjectionSystem.hpp>
#include <opm/simulators/wells/network/NetworkProductionSystem.hpp>

#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <dune/common/timer.hh>
#include <opm/simulators/wells/WellInterfaceGeneric.hpp>

#include <opm/common/TimingMacros.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Network/Balance.hpp>

#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/BlackoilWellModelNetworkPressureComputation.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>

#include <opm/input/eclipse/Schedule/VFPInjTable.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <map>
#include <string>
#include <utility>

namespace Opm {

namespace details {
    /// Helper to check if any network (production, gas injection, water injection) is active at a given time step.
    bool anyNetworkActive(const Schedule& schedule, const int timeStepIdx)
    {
        const auto& sstate = schedule[timeStepIdx];
        return sstate.network().active()
            || (sstate.injectionNetwork.get_ptr(Phase::GAS) != nullptr
                && sstate.injectionNetwork.get_ptr(Phase::GAS)->active())
            || (sstate.injectionNetwork.get_ptr(Phase::WATER) != nullptr
                && sstate.injectionNetwork.get_ptr(Phase::WATER)->active());
    }

    /// Helper to get all active networks (production, gas injection, water injection) at a given time step.
    std::vector<NetworkDescriptor>
    activeNetworks(const Schedule& schedule, const int timeStepIdx)
    {
        std::vector<NetworkDescriptor> active_networks;
        const auto& sstate = schedule[timeStepIdx];
        if (sstate.network().active()) {
            active_networks.push_back({NetworkDomain::Production, std::cref(sstate.network())});
        }
        if (sstate.injectionNetwork.get_ptr(Phase::GAS) != nullptr
            && sstate.injectionNetwork.get_ptr(Phase::GAS)->active()) {
            active_networks.push_back({NetworkDomain::InjectionGas, std::cref(*sstate.injectionNetwork.get_ptr(Phase::GAS))});
        }
        if (sstate.injectionNetwork.get_ptr(Phase::WATER) != nullptr
            && sstate.injectionNetwork.get_ptr(Phase::WATER)->active()) {
            active_networks.push_back({NetworkDomain::InjectionWater, std::cref(*sstate.injectionNetwork.get_ptr(Phase::WATER))});
        }
        return active_networks;
    }

    /// Helper to get all networks (production, gas injection, water injection) at a given time step,
    /// whether active or not.
    std::vector<NetworkDescriptor>
    networks(const Schedule& schedule, const int timeStepIdx)
    {
        std::vector<NetworkDescriptor> nw;
        const auto& sstate = schedule[timeStepIdx];
        nw.push_back({NetworkDomain::Production, std::cref(sstate.network())});
        if (sstate.injectionNetwork.get_ptr(Phase::GAS) != nullptr) {
            nw.push_back({NetworkDomain::InjectionGas, std::cref(*sstate.injectionNetwork.get_ptr(Phase::GAS))});
        }
        if (sstate.injectionNetwork.get_ptr(Phase::WATER) != nullptr) {
            nw.push_back({NetworkDomain::InjectionWater, std::cref(*sstate.injectionNetwork.get_ptr(Phase::WATER))});
        }
        return nw;
    }
} // namespace details



namespace {
    /// A simultaneous solve replaces node pressures that computePressures() derived
    /// by walking the tree, so every branch below a moved node has a pressure drop
    /// belonging to the pressures it no longer has. Recompute those; the rates are
    /// left alone, since the solve does not write rates back to the group state and
    /// everything else reports the group's.
    template<class Scalar>
    void refreshBranchPressureDrops(const Network::ExtNetwork& network,
                                    const std::set<std::string>& solved,
                                    const std::map<std::string, Scalar>& node_pressures,
                                    std::map<std::string, data::BranchData>& branch_data)
    {
        for (const auto& node : solved) {
            const auto branch = network.uptree_branch(node);
            if (!branch) {
                continue;   // a root: its placeholder drop stays zero
            }
            const auto down = node_pressures.find(node);
            const auto up = node_pressures.find(branch->uptree_node());
            const auto entry = branch_data.find(node);
            if (down != node_pressures.end() && up != node_pressures.end()
                && entry != branch_data.end()) {
                entry->second.pressure_drop = down->second - up->second;
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
BlackoilWellModelNetworkGeneric(BlackoilWellModelGeneric<Scalar,IndexTraits>& well_model)
    : well_model_(well_model)
{
    this->setFromRestart(well_model_.eclState().getRestartNetworkPressures());
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
setFromRestart(const std::optional<std::map<std::string, double>>& node_pressures)
{
    if (node_pressures.has_value()) {
        if constexpr (std::is_same_v<Scalar,double>) {
            this->node_pressures_ = node_pressures.value();
        } else {
            for (const auto& it : node_pressures.value()) {
                this->node_pressures_[it.first] = it.second;
            }
        }
        this->syncProductionDomainState_();
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updateActiveState(const int report_step)
{
    this->active_ = false;
    for (const auto& network : details::activeNetworks(well_model_.schedule(), report_step)) {
        updateActiveStateImpl(network.network.get());
    }
    this->active_ = well_model_.comm().max(active_);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updateActiveStateImpl(const Network::ExtNetwork& network)
{
    // Accumulates into active_ across the domains; an inactive network must not
    // clear what an earlier domain set.
    if (!network.active()) {
        return;
    }
    bool network_active = false;
    for (const auto& well : well_model_.genericWells()) {
        const bool is_partof_network = network.has_node(well->wellEcl().groupName());
        const bool prediction_mode = well->wellEcl().predictionMode();
        if (is_partof_network && prediction_mode) {
            network_active = true;
            break;
        }
    }
#ifdef RESERVOIR_COUPLING_ENABLED
    // A reservoir coupling master may have no local wells in the network
    // leaf groups, the leaf rates come from slave-reported
    // network_surface_rates instead.  Without this clause the master's
    // network solver short-circuits via active_=false and the leaf
    // pressures are never iterated.
    const auto& rescoup_proxy = well_model_.groupStateHelper().rescoup();
    if (!network_active && rescoup_proxy.isMaster()) {
        const auto& rescoup_master = rescoup_proxy.master();
        const auto num_slaves = rescoup_master.numSlaves();
        for (std::size_t s = 0; s < num_slaves && !network_active; ++s) {
            // Only a coupled slave supplies leaf rates this step; a master
            // group whose slave has not activated yet, or has already ended,
            // must not keep the network active (it would be solved against
            // missing/stale slave rates).
            if (!rescoup_master.slaveIsCoupled(s)) {
                continue;
            }
            for (const auto& master_group : rescoup_master.getMasterGroupNamesForSlave(s)) {
                if (network.has_node(master_group)) {
                    network_active = true;
                    break;
                }
            }
        }
    }
#endif
    this->active_ = this->active_ || network_active;
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
needPreStepRebalance(const int report_step) const
{
    const auto active_networks = details::activeNetworks(well_model_.schedule(), report_step);
    bool network_rebalance_necessary = false;
    for (const auto& well : well_model_.genericWells()) {
        const bool is_partof_network = std::any_of(active_networks.begin(),
                                                   active_networks.end(),
                                                   [&](const auto& network)
                                                   {
                                                       return network.network.get().has_node(well->wellEcl().groupName());
                                                   });
        // TODO: we might find more relevant events to be included here (including network change events?)
        const auto& events = well_model_.wellState().well(well->indexOfWell()).events;
        if (is_partof_network && events.hasEvent(ScheduleEvents::WELL_STATUS_CHANGE)) {
            network_rebalance_necessary = true;
            break;
        }
    }
    network_rebalance_necessary = well_model_.comm().max(network_rebalance_necessary);
    return network_rebalance_necessary;
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
shouldBalance(const int reportStepIdx) const
{
    // if network is not active, we do not need to balance the network
    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return false;
    }

    const auto& balance = well_model_.schedule()[reportStepIdx].network_balance();
    const auto& iterCtx = well_model_.iterationContext();
    if (balance.mode() == Network::Balance::CalcMode::TimeStepStart) {
        return iterCtx.isFirstGlobalIteration();
    } else if (balance.mode() == Network::Balance::CalcMode::NUPCOL) {
        const int nupcol = well_model_.schedule()[reportStepIdx].nupcol();
        return iterCtx.withinNupcol(nupcol);
    } else {
        // We do not support any other rebalancing modes,
        // i.e. TimeInterval based rebalancing is not available.
        // This should be warned about elsewhere, so we choose to
        // avoid spamming with a warning here.
        return false;
    }
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
willBalanceOnNextIteration(const int reportStepIdx) const
{
    // if network is not active, we do not need to balance the network
    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return false;
    }

    const auto& schedule_state = well_model_.schedule()[reportStepIdx];
    if (schedule_state.network_balance().mode() == Network::Balance::CalcMode::NUPCOL) {
        const int nupcol = schedule_state.nupcol();
        return well_model_.iterationContext().withinNupcol(nupcol - 1); // Note the -1 here!
    } else {
        // Any other rebalancing mode will only rebalance
        // at the start of the timestep.
        return false;
    }
}


template<typename Scalar, typename IndexTraits>
std::optional<std::map<std::string, Scalar>>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
newtonInjectionNodePressures(const Network::ExtNetwork& network,
                    const Phase injection_phase,
                    const int reportStepIdx,
                    const Network::Node& root) const
{
    OPM_TIMEFUNCTION();
    // Every way out of here hands the network back to the relaxed update, so say
    // which one was taken. It runs once per network sub-iteration, so this is
    // debug level -- it lands in the .DBG file alongside the network trace.
    const std::string domain_name = (injection_phase == Phase::GAS) ? "gas" : "water";
    auto giveUp = [&](const std::string& why) {
        OpmLog::debug(fmt::format("Network: solving the {} injection network simultaneously is not "
                                  "possible at report step {} ({}); using the relaxed update.",
                                  domain_name, reportStepIdx, why));
        return std::optional<std::map<std::string, Scalar>>{};
    };

    if (!root.terminal_pressure().has_value()) {
        return giveUp(fmt::format("the tree under {} has no terminal pressure", root.name()));
    }
    const Scalar terminal = *root.terminal_pressure();

    NetworkSolve::InjectionSystem<Scalar> system(*well_model_.getVFPProperties().getInj(), injection_phase);
    system.setTerminalPressure(terminal);

    // Nodes, parents before children.
    std::map<std::string, int> index;
    std::vector<std::string> order{root.name()};
    system.addNode(NetworkSolve::Node{order.front(), -1, NetworkSolve::NoTable});
    index[order.front()] = 0;
    for (std::size_t at = 0; at < order.size(); ++at) {
        for (const auto& branch : network.downtree_branches(order[at])) {
            const auto& child = branch.downtree_node();
            if (index.count(child)) {
                continue;
            }
            index[child] = static_cast<int>(order.size());
            order.push_back(child);
            NetworkSolve::Node node{child, static_cast<int>(at),
                                    branch.vfp_table().value_or(NetworkSolve::NoTable)};
            node.efficiency = network.node(child).efficiency();
            system.addNode(std::move(node));
            if (well_model_.schedule().hasGroup(child, reportStepIdx)
                && well_model_.schedule().getGroup(child, reportStepIdx).hasSatelliteInjection()) {
                return giveUp(fmt::format("{} carries satellite injection, which arrives as a "
                                          "rate rather than as wells", child));
            }
        }
    }

    const auto& summary_state = well_model_.summaryState();
    const int phase_pos = well_model_.phaseUsage().canonicalToActivePhaseIdx(
        injection_phase == Phase::GAS ? IndexTraits::gasPhaseIdx : IndexTraits::waterPhaseIdx);
    if (phase_pos < 0) {
        return giveUp("the injected phase is not active");
    }

    // Every rank has to solve the same system, so the input has to be the same
    // on every rank -- as it is for the group and node quantities the relaxed
    // computation works from. The well *list* and everything static about a well
    // come from the schedule, which is replicated. Only what the well is
    // currently doing is rank-local, so that is summed, contributed once by the
    // rank that owns the well. Distributed wells appear on several ranks with
    // the same values, which is why it is the owner and not every holder.
    const auto& schedule = well_model_.schedule();
    std::map<std::string, const WellInterfaceGeneric<Scalar, IndexTraits>*> local;
    for (const auto& well : well_model_.genericWells()) {
        local.emplace(well->name(), well);
    }

    struct Candidate {
        std::string name;
        int node, vfp_table;
        Scalar bhp_limit, rate_limit, efficiency;
    };
    std::vector<Candidate> candidates;
    for (const auto& name : schedule.wellNames(reportStepIdx)) {
        const auto& well = schedule.getWell(name, reportStepIdx);
        if (!well.isInjector() || !well.predictionMode() || !index.count(well.groupName())) {
            continue;
        }
        const auto type = well.injectionControls(summary_state).injector_type;
        const bool wanted = (injection_phase == Phase::GAS) ? (type == InjectorType::GAS)
                                                            : (type == InjectorType::WATER);
        if (!wanted) {
            continue;
        }
        const auto controls = well.injectionControls(summary_state);
        candidates.push_back({name, index.at(well.groupName()), controls.vfp_table_number,
                              static_cast<Scalar>(controls.bhp_limit),
                              static_cast<Scalar>(controls.surface_rate),
                              static_cast<Scalar>(well.getEfficiencyFactor(/*network=*/true))});
    }
    if (candidates.empty()) {
        return giveUp("no injectors of this phase hang off it");
    }

    // Per candidate: present, usable, ipr_a, ipr_b, current rate, on group,
    // efficiency scaling, tubing-table correction.
    constexpr int kEntries = 8;
    std::vector<Scalar> shared(candidates.size() * kEntries, 0.0);
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const auto it = local.find(candidates[i].name);
        if (it == local.end() || !it->second->parallelWellInfo().isOwner()) {
            continue;
        }
        const auto& ws = well_model_.wellState()[it->second->indexOfWell()];
        if (ws.status != WellStatus::OPEN) {
            continue;
        }
        Scalar* e = &shared[i * kEntries];
        e[0] = 1.0;
        if (static_cast<int>(ws.implicit_ipr_b.size()) > phase_pos
            && ws.implicit_ipr_b[phase_pos] > Scalar{0}) {
            e[1] = 1.0;
            // The well state stores the linearisation as q = b*bhp - a.
            e[2] = ws.implicit_ipr_a[phase_pos];
            e[3] = ws.implicit_ipr_b[phase_pos];
        }
        e[4] = std::max(ws.surface_rates[phase_pos], Scalar{0});
        e[5] = (ws.injection_cmode == Well::InjectorCMode::GRUP) ? 1.0 : 0.0;
        e[6] = ws.efficiency_scaling_factor;
        if (const auto dp = well_vfp_dp_.find(candidates[i].name); dp != well_vfp_dp_.end()) {
            e[7] = dp->second;
        }
    }
    well_model_.comm().sum(shared.data(), shared.size());

    // From here on every rank is working from the same numbers, so every
    // decision below -- including giving up -- is reached by all of them.
    Scalar group_target = 0.0;
    const bool use_group_target = this->network_group_control_;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const Scalar* e = &shared[i * kEntries];
        if (e[0] <= Scalar{0}) {
            continue;                 // open on no rank; not part of the network
        }
        if (e[1] <= Scalar{0}) {
            return giveUp(fmt::format("{} has no usable inflow performance", candidates[i].name));
        }
        const auto& candidate = candidates[i];
        NetworkSolve::Well<Scalar> w;
        w.name = candidate.name;
        w.node = candidate.node;
        w.vfp_table = candidate.vfp_table;
        w.ipr_a = e[2];
        w.ipr_b = e[3];
        w.bhp_limit = candidate.bhp_limit;
        w.efficiency = candidate.efficiency * e[6];
        w.vfp_dp = e[7];
        const Scalar current = e[4];
        const bool on_group = e[5] > Scalar{0};
        w.q_start = current;
        if (on_group && use_group_target) {
            // The group machinery has already set the total these wells inject.
            // Hand the network that total and let it place the split, so a well
            // that runs into its own bhp or rate limit is taken up by the others
            // instead of the total quietly dropping.
            group_target += current;
            w.in_group = true;
            w.rate_limit = candidate.rate_limit;
            w.guide = current;
        } else if (on_group) {
            // Otherwise the well is simply held where the group put it.
            w.rate_limit = current;
            w.guide = current;
        } else {
            w.rate_limit = candidate.rate_limit;
            w.guide = w.rate_limit;
        }
        // A well the group has placed at zero injects nothing, so it changes no
        // node balance; leaving it out is the same system with two unknowns
        // fewer. A well with no rate limit at all is not limited to nothing --
        // its thp and bhp still bound it, and the system reads a rate limit of
        // zero as "rate control has nothing to say here".
        if (on_group && !(current > Scalar{0})) {
            continue;
        }
        system.addWell(std::move(w));
    }
    // No injectors is not a failure, it is an idle network: nothing flows, so
    // every branch is at zero rate and the system says so in one iteration.
    // Handing that to the relaxed update instead would be handing it the same
    // answer, more slowly.
    if (group_target > Scalar{0} && use_group_target) {
        system.setGroupTarget(group_target);
        // The share each well takes of the total follows from what it can inject
        // at the pressure the network gives it, not from what it happens to be
        // injecting now -- that is the split being decided.
        system.setGuidesFromPotential(true);
    }
    system.setAnalyticJacobian(analytic_jacobian_);
    system.finish();

    // Start from where the network is now, so a converged state costs one
    // residual evaluation.
    const auto domain = (injection_phase == Phase::GAS) ? details::NetworkDomain::InjectionGas
                                                        : details::NetworkDomain::InjectionWater;
    const auto& previous = this->nodePressures(domain);
    std::vector<Scalar> guess(order.size(), terminal);
    for (std::size_t n = 0; n < order.size(); ++n) {
        const auto it = previous.find(order[n]);
        if (it != previous.end() && it->second > Scalar{0}) {
            guess[n] = it->second;
        }
    }

    const auto result = NetworkSolve::solve(system, guess, this->solveParams(), NetworkSolve::FullStep{});
    if (!result.converged && !this->network_dump_prefix_.empty()) {
        // Everything the solve worked from, so it can be replayed in the bench
        // against the same tables without a simulator.
        const auto path = fmt::format("{}_{}_{}.txt", this->network_dump_prefix_,
                                      domain_name, this->network_dumps_written_++);
        std::ofstream out(path);
        if (out) {
            NetworkSolve::write(system, guess, out);
        }
    }
    if (!result.converged) {
        return giveUp(fmt::format("it did not converge in {} iterations; residual {:.3g}{}{}",
                                  result.iterations - 1, result.residual,
                                  result.controls_moving ? ", a control was still switching" : "",
                                  result.guides_moving ? ", group shares still moving" : "")
                          + (result.control_trace.empty()
                                 ? std::string{}
                                 : fmt::format("; controls {}", result.control_trace)));
    }
    OpmLog::debug(fmt::format("Network: solved the {} injection network simultaneously at report "
                              "step {} in {} iterations.",
                              domain_name, reportStepIdx, result.iterations));
    std::map<std::string, Scalar> pressures;
    for (std::size_t n = 0; n < order.size(); ++n) {
        pressures[order[n]] = result.node_pressure[n];
    }
    return pressures;
}

template<typename Scalar, typename IndexTraits>
std::optional<std::map<std::string, Scalar>>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
newtonProductionNodePressures(const Network::ExtNetwork& network,
                              const int reportStepIdx,
                              const Network::Node& root) const
{
    OPM_TIMEFUNCTION();
    using Sys = NetworkSolve::ProductionSystem<Scalar>;

    auto giveUp = [&](const std::string& why) {
        OpmLog::debug(fmt::format("Network: solving the production network simultaneously is not "
                                  "possible at report step {} ({}); using the relaxed update.",
                                  reportStepIdx, why));
        return std::optional<std::map<std::string, Scalar>>{};
    };

    if (!root.terminal_pressure().has_value()) {
        return giveUp(fmt::format("the tree under {} has no terminal pressure", root.name()));
    }
    if (this->newton_max_failures_ > 0
        && this->newton_step_failures_[root.name()] >= this->newton_max_failures_) {
        return giveUp(fmt::format("{} solves of the tree under {} failed in this time step",
                                  this->newton_step_failures_[root.name()], root.name()));
    }

    const auto& schedule = well_model_.schedule();
    const auto& units = schedule.getUnits();
    const Scalar terminal = *root.terminal_pressure();
    Sys system(*well_model_.getVFPProperties().getProd(), units);
    system.setTerminalPressure(terminal);

    // Nodes, parents before children.
    std::map<std::string, int> index;
    std::vector<std::string> order{root.name()};
    system.addNode(NetworkSolve::Node{order.front(), -1, NetworkSolve::NoTable}, Scalar{0});
    index[order.front()] = 0;
    for (std::size_t at = 0; at < order.size(); ++at) {
        for (const auto& branch : network.downtree_branches(order[at])) {
            const auto& child = branch.downtree_node();
            if (index.count(child)) {
                continue;
            }
            index[child] = static_cast<int>(order.size());
            order.push_back(child);
            const auto& child_node = network.node(child);
            // A node given its own pressure part-way down the tree is a boundary
            // the extended network holds fixed; this system would compute it
            // from the branch table instead.
            if (child_node.terminal_pressure().has_value()) {
                return giveUp(fmt::format("{} is a fixed-pressure node below the root", child));
            }
            std::optional<Scalar> choke_target;
            if (child_node.as_choke()) {
                // Without the option the legacy bracketing owns this node's
                // pressure, and solving the tree here would overwrite it.
                if (!this->network_autochoke_) {
                    return giveUp(fmt::format("{} is an autochoke node (--network-autochoke is off)",
                                              child));
                }
                const auto& group = schedule.getGroup(child, reportStepIdx);
                const auto ctrl = group.productionControls(well_model_.summaryState());
                auto cmode = ctrl.cmode;
                Scalar target = 0.0;
                if (cmode == Group::ProductionCMode::FLD || cmode == Group::ProductionCMode::NONE) {
                    // The target is an ancestor's; the group's share of it.
                    const std::vector<Scalar> resv_coeff(well_model_.phaseUsage().numActivePhases(), 1.0);
                    const auto& parent = schedule.getGroup(group.parent(), reportStepIdx);
                    const auto derived = well_model_.groupStateHelper()
                        .getAutoChokeGroupProductionTargetRate(group, parent, resv_coeff, Scalar{1});
                    target = derived.first;
                    cmode = derived.second;
                } else if (cmode == Group::ProductionCMode::ORAT) {
                    target = ctrl.oil_target;
                }
                if (cmode != Group::ProductionCMode::ORAT) {
                    return giveUp(fmt::format("{} is an autochoke with a {} target; only ORAT yet",
                                              child, Group::ProductionCMode2String(cmode)));
                }
                choke_target = target;
            }
            // A branch's alq is quoted in the units of its own table's alq type.
            Scalar alq = 0.0;
            if (branch.vfp_table().has_value()) {
                const auto& table = well_model_.getVFPProperties().getProd()
                                        ->getTable(*branch.vfp_table());
                alq = branch.alq_value(VFPProdTable::ALQDimension(table.getALQType(), units))
                          .value_or(0.0);
            }
            NetworkSolve::Node node{child, static_cast<int>(at),
                                    branch.vfp_table().value_or(NetworkSolve::NoTable)};
            node.efficiency = child_node.efficiency();
            system.addNode(std::move(node), alq);
            if (choke_target.has_value()) {
                system.setChokeTarget(index.at(child), *choke_target);
            }

            // Satellite production arrives as a rate with no well behind it.
            // The group sum returns it *instead of* its wells, so its wells are
            // left out below to match. Lift gas the node is told to add is the
            // satellite's own here; each well's is carried on the well.
            // Not every network node is a group: a manifold may exist in
            // BRANPROP/NODEPROP only.
            if (schedule.hasGroup(child, reportStepIdx)
                && schedule.getGroup(child, reportStepIdx).hasSatelliteProduction()) {
                using Rate = GSatProd::Rate;
                const auto sat = schedule[reportStepIdx].satelliteProduction(child)
                    .getRates(well_model_.summaryState());
                std::array<Scalar, Sys::NP> source{
                    static_cast<Scalar>(sat[Rate::Water]),
                    static_cast<Scalar>(sat[Rate::Oil]),
                    static_cast<Scalar>(sat[Rate::Gas])};
                if (child_node.add_gas_lift_gas()) {
                    source[2] += static_cast<Scalar>(sat[Rate::GLift]);
                }
                system.setNodeSource(index.at(child), source);
            }
        }
    }

    // Water, oil, gas -- the order VFPPROD wants -- as positions in the well
    // state's active-phase arrays.
    const auto& pu = well_model_.phaseUsage();
    const std::array<int, Sys::NP> pos{
        pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx),
        pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx),
        pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)};
    if (std::any_of(pos.begin(), pos.end(), [](const int p) { return p < 0; })) {
        return giveUp("the network needs all three phases and one of them is inactive");
    }

    // GCONSUMP: gas consumed (or imported) at a node leaves (or enters) the
    // stream in the node's outlet branch, at the same nodes as in the relaxed
    // evaluation. That evaluation clamps the remaining gas at zero; here the
    // consumption is taken as small against the stream, so the sink is linear.
    for (const auto& [name, net_rate] : networkGasConsumptionRates<Scalar>(
             network, schedule[reportStepIdx], well_model_.summaryState())) {
        const auto it = index.find(name);
        if (it == index.end() || it->second == 0) {
            continue;          // not in this tree, or at its fixed-pressure root
        }
        auto source = system.nodeSource(it->second);
        source[2] -= net_rate;
        system.setNodeSource(it->second, source);
    }

    // Same reasoning as the injection network: every rank must solve the same
    // system, so the static data comes from the replicated schedule and only
    // what the well is currently doing is summed, contributed once by the rank
    // that owns it.
    const auto& summary_state = well_model_.summaryState();
    std::map<std::string, const WellInterfaceGeneric<Scalar, IndexTraits>*> local;
    for (const auto& well : well_model_.genericWells()) {
        local.emplace(well->name(), well);
    }

    struct Candidate {
        std::string name;
        int node, vfp_table;
        Scalar bhp_limit, oil_rate_limit, efficiency;
        bool node_adds_lift_gas, node_is_choke, under_glo;
        Scalar water_rate_limit, gas_rate_limit;
        /// The deck's rate limits that are in force (WCONPROD/WELTARG), as
        /// ORAT, WRAT, GRAT, LRAT; zero where the well has none.
        std::array<Scalar, 4> limits;
        /// The deck's rate limit in phase cp (water 0, oil 1, gas 2).
        Scalar rateLimit(const int cp) const
        { return cp == 1 ? oil_rate_limit : (cp == 2 ? gas_rate_limit : water_rate_limit); }
    };
    // Water, oil, gas weights of the rate a mode limits; ORAT, WRAT, GRAT, LRAT.
    constexpr std::array<std::array<Scalar, 3>, 4> limit_modes{{
        {0, 1, 0}, {1, 0, 0}, {0, 0, 1}, {1, 1, 0}}};
    const auto& group_names = schedule.groupNames(reportStepIdx);
    std::vector<Candidate> candidates;
    for (const auto& name : schedule.wellNames(reportStepIdx)) {
        const auto& well = schedule.getWell(name, reportStepIdx);
        if (!well.isProducer() || !well.predictionMode() || !index.count(well.groupName())) {
            continue;
        }
        if (schedule.getGroup(well.groupName(), reportStepIdx).hasSatelliteProduction()) {
            continue;                 // the satellite rate stands in for its wells
        }
        // A well under gas lift optimisation gets its alq from an optimiser
        // that runs between network passes and reacts to the node pressures it
        // saw. Taking the alq as a constant here is right within one solve, but
        // the runs diverge from the relaxed update by 100 % and more over a
        // schedule (GASLIFT-13/14), so until that coupling is understood the
        // network is handed back.
        const bool under_glo = schedule[reportStepIdx].glo().has_well(name);
        if (under_glo && !this->gasLiftOnNetwork_()) {
            return giveUp(fmt::format("{} is under gas lift optimisation", name));
        }
        const auto controls = well.productionControls(summary_state);
        auto limitIf = [&](const Well::ProducerCMode mode, const double rate) {
            return (controls.hasControl(mode) && rate > 0.0) ? static_cast<Scalar>(rate) : Scalar{0};
        };
        candidates.push_back({name, index.at(well.groupName()), controls.vfp_table_number,
                              static_cast<Scalar>(controls.bhp_limit),
                              static_cast<Scalar>(controls.oil_rate),
                              static_cast<Scalar>(well.getEfficiencyFactor(/*network=*/true)),
                              network.node(well.groupName()).add_gas_lift_gas(),
                              network.node(well.groupName()).as_choke(), under_glo,
                              static_cast<Scalar>(controls.water_rate),
                              static_cast<Scalar>(controls.gas_rate),
                              {limitIf(Well::ProducerCMode::ORAT, controls.oil_rate),
                               limitIf(Well::ProducerCMode::WRAT, controls.water_rate),
                               limitIf(Well::ProducerCMode::GRAT, controls.gas_rate),
                               limitIf(Well::ProducerCMode::LRAT, controls.liquid_rate)}});
    }
    if (candidates.empty()) {
        return giveUp("no producers hang off it");
    }

    // Per candidate: present, usable, three ipr_a, three ipr_b, current rate
    // in the control phase, on group, efficiency scaling, alq, tubing-table
    // correction, current thp, control mode, control phase, and the well's
    // group target: value, the group's control mode, 1 + the controlling
    // group's index in the schedule's group names (0 for none); its guide
    // rates for ORAT, WRAT, GRAT and LRAT targets and its efficiency in its
    // groups' rates (--network-newton-group-active-set).
    constexpr int kEntries = 24;
    std::vector<Scalar> shared(candidates.size() * kEntries, 0.0);
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const auto it = local.find(candidates[i].name);
        if (it == local.end() || !it->second->parallelWellInfo().isOwner()) {
            continue;
        }
        const auto& ws = well_model_.wellState()[it->second->indexOfWell()];
        if (ws.status != WellStatus::OPEN) {
            continue;
        }
        Scalar* e = &shared[i * kEntries];
        e[0] = 1.0;
        // The control phase: oil where the well has an oil inflow, else gas
        // (a gas producer without vaporised oil), else water. An inflow that
        // is a millionth of another phase's is numerically none: a gas well's
        // oil can be 1e-16 of its gas, and rows in it are degenerate.
        int cp = 1;
        if (static_cast<int>(ws.implicit_ipr_b.size()) >= pu.numActivePhases()) {
            const auto b = [&](const int ph) { return ws.implicit_ipr_b[pos[ph]]; };
            constexpr Scalar negligible = 1e-6;
            for (const int ph : {1, 2, 0}) {
                const Scalar others = std::max({b(0), b(1), b(2)});
                if (b(ph) > Scalar{0} && b(ph) >= negligible * others) {
                    cp = ph;
                    e[1] = 1.0;
                    break;
                }
            }
        }
        e[15] = cp;
        if (e[1] > Scalar{0}) {
            for (int ph = 0; ph < Sys::NP; ++ph) {
                // The well state holds q = b*bhp - a in opm's signed rates,
                // where production is negative. The system wants production
                // positive and falling with bhp, which is the same line negated.
                e[2 + ph] = ws.implicit_ipr_a[pos[ph]];
                e[5 + ph] = -ws.implicit_ipr_b[pos[ph]];
            }
            // An inflow linearised where the well hardly flows can have no
            // slope to speak of (a slope of 1e-16 gives an absurd rate at any
            // bhp), and one such well takes the whole tree's solve with it.
            constexpr Scalar max_zero_rate_bhp = 1000.0 * unit::barsa;
            if (Sys::implausibleInflow({e[2], e[3], e[4]}, {e[5], e[6], e[7]}, max_zero_rate_bhp)) {
                OpmLog::debug(fmt::format("Network: the inflow of {} at report step {} only stops "
                                          "above {:.0f} bar; it enters the production solve at "
                                          "the rates it has", candidates[i].name, reportStepIdx,
                                          max_zero_rate_bhp / unit::barsa));
                e[1] = 0.0;
            }
        }
        e[8] = std::max(-ws.surface_rates[pos[cp]], Scalar{0});
        if (e[1] <= Scalar{0}) {
            // No inflow performance in any phase. A well that still flows
            // enters the system as a fixed source at its current rates, in the
            // ipr_a slots; e[8] is then its total rate.
            e[8] = 0.0;
            for (int ph = 0; ph < Sys::NP; ++ph) {
                e[2 + ph] = std::max(-ws.surface_rates[pos[ph]], Scalar{0});
                e[8] += e[2 + ph];
            }
        }
        e[9] = (ws.production_cmode == Well::ProducerCMode::GRUP) ? 1.0 : 0.0;
        e[10] = ws.efficiency_scaling_factor;
        // The alq the well's own tubing table sees. Under WLIFTOPT the
        // optimiser sets it, before the network runs, and the well model runs
        // the network again when it changes -- so inside one solve it is a
        // constant, whoever decided it.
        e[11] = ws.alq_state.get();
        if (const auto dp = well_vfp_dp_.find(candidates[i].name); dp != well_vfp_dp_.end()) {
            e[12] = dp->second;
        }
        e[13] = ws.thp;
        e[14] = static_cast<Scalar>(ws.production_cmode);
        const auto& gt = ws.use_group_target_fallback ? ws.group_target_fallback : ws.group_target;
        if (gt.has_value()) {
            const auto g = std::find(group_names.begin(), group_names.end(), gt->group_name);
            if (g != group_names.end()) {
                e[16] = gt->target_value;
                e[17] = static_cast<Scalar>(gt->production_cmode);
                e[18] = static_cast<Scalar>(1 + std::distance(group_names.begin(), g));
            }
        }
        if (this->newton_group_active_set_) {
            const auto& gr = well_model_.guideRate();
            const auto& name = candidates[i].name;
            if (gr.has(name) || gr.hasPotentials(name)) {
                const auto rv = well_model_.groupStateHelper().getWellRateVector(name);
                const std::array<GuideRateModel::Target, 4> targets{
                    GuideRateModel::Target::OIL, GuideRateModel::Target::WAT,
                    GuideRateModel::Target::GAS, GuideRateModel::Target::LIQ};
                for (int k = 0; k < 4; ++k) {
                    e[19 + k] = static_cast<Scalar>(gr.get(name, targets[k], rv));
                }
            }
            e[23] = static_cast<Scalar>(schedule.getWell(name, reportStepIdx).getEfficiencyFactor())
                * ws.efficiency_scaling_factor;
        }
    }
    well_model_.comm().sum(shared.data(), shared.size());

    // From here every rank works from the same numbers, so every decision below
    // -- including giving up -- is reached by all of them.
    Scalar group_target = 0.0;
    const bool shut_rows = this->network_complementarity_ && this->analytic_jacobian_;
    const bool use_group_target = this->network_group_control_;
    std::map<int, int> pinned_cmode;   // why the pinned wells were pinned
    // Does anything already give the solve something to place? If not, the
    // tree would be declined, and a well on thp control is then worth freeing:
    // its thp is the node pressure, so the network can place it after all.
    // Only as a last resort -- where wells are already free, moving the rest
    // off the operating point the well solve agreed on costs more well solves
    // than it saves (AUTOCHK: 4603 -> 10446).
    const bool free_thp_wells = std::none_of(
        candidates.begin(), candidates.end(),
        [&, i = 0](const auto& c) mutable {
            const Scalar* e = &shared[i++ * kEntries];
            if (e[0] <= Scalar{0}) { return false; }
            return (c.node_is_choke && this->network_autochoke_)
                || (c.under_glo && this->gasLiftOnNetwork_())
                || (e[9] > Scalar{0} && use_group_target);
        });

    // --network-newton-group-rows and --network-newton-group-active-set: a well's rate
    // limits as one limit in its control phase, on its inflow line -- exact in
    // the system, whose inflow is that line -- and, on group control, either
    // its group target the same way or its place in its controlling group's
    // pool. Nothing for a well on RESV or a group mode the system cannot
    // express; it is pinned as before.
    const bool active_set = this->newton_group_active_set_;
    const bool free_wells = this->network_group_rows_ || active_set;
    using FreeLimit = std::tuple<Scalar, int, Scalar, int>;   // limit, pool mode, pool target, pool group
    constexpr Scalar unbounded = std::numeric_limits<Scalar>::max();
    std::map<long, int> pool_of;
    std::map<int, Scalar> pool_targets;
    int free_count = 0;
    auto free_rate_limit = [&](const typename Sys::Well& w, const Candidate& c,
                               const Scalar* e) -> std::optional<FreeLimit> {
        const auto cmode = static_cast<Well::ProducerCMode>(e[14]);
        if (cmode == Well::ProducerCMode::RESV || !(w.ipr_b[w.cp] < Scalar{0})) {
            return std::nullopt;
        }
        auto modeLine = [&](const std::array<Scalar, 3>& mode) {
            Scalar a = 0.0, b = 0.0;
            for (int ph = 0; ph < Sys::NP; ++ph) {
                a += mode[ph] * w.ipr_a[ph];
                b += mode[ph] * w.ipr_b[ph];
            }
            return std::pair{a, b};
        };
        auto toCp = [&](const std::array<Scalar, 3>& mode, const Scalar limit) {
            const auto [a, b] = modeLine(mode);
            if (!(b < Scalar{0})) {
                return unbounded;      // the limited rate does not answer to the bhp
            }
            return std::max(Sys::ipr(w, w.cp, (limit - a) / b), Scalar{0});
        };
        Scalar limit = unbounded;
        for (int i = 0; i < 4; ++i) {
            if (c.limits[i] > Scalar{0}) {
                limit = std::min(limit, toCp(limit_modes[i], c.limits[i]));
            }
        }
        int pool_mode = -1, pool_group = -1;
        Scalar pool_target = 0.0;
        // Under --network-newton-group-active-set the targets are shared out
        // after the solve; each well is solved on its own limits first.
        if (cmode == Well::ProducerCMode::GRUP && !active_set) {
            const auto gmode = static_cast<Group::ProductionCMode>(e[17]);
            const int m = gmode == Group::ProductionCMode::ORAT ? 0
                        : gmode == Group::ProductionCMode::WRAT ? 1
                        : gmode == Group::ProductionCMode::GRAT ? 2
                        : gmode == Group::ProductionCMode::LRAT ? 3 : -1;
            if (m < 0 || !(e[18] > Scalar{0}) || !(e[16] > Scalar{0})
                || !(modeLine(limit_modes[m]).second < Scalar{0})) {
                return std::nullopt;
            }
            if (this->network_group_rows_ && e[8] > Scalar{0}) {
                pool_mode = m;
                pool_group = static_cast<int>(e[18]) - 1;
                pool_target = e[16];
            } else {
                limit = std::min(limit, toCp(limit_modes[m], e[16]));
            }
        }
        return FreeLimit{limit == unbounded ? Scalar{0} : limit, pool_mode, pool_target, pool_group};
    };
    std::vector<typename Sys::Well> idle_glo;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const Scalar* e = &shared[i * kEntries];
        if (e[0] <= Scalar{0}) {
            continue;                 // open on no rank; not part of the network
        }
        const auto& candidate = candidates[i];
        typename Sys::Well w;
        if (e[1] <= Scalar{0}) {
            if (!shut_rows) {
                // Frozen at its current rates for this solve, as the relaxed
                // evaluation also has it; nothing to place, but its flow loads
                // the branches above it.
                if (e[8] > Scalar{0}) {
                    auto source = system.nodeSource(candidate.node);
                    for (int ph = 0; ph < Sys::NP; ++ph) {
                        source[ph] += candidate.efficiency * e[10] * e[2 + ph];
                    }
                    system.setNodeSource(candidate.node, source);
                }
                continue;
            }
            // No inflow performance: the well model has it at zero rate. It
            // is shut in the system rather than the system refused.
            w.name = candidate.name;
            w.node = candidate.node;
            w.vfp_table = candidate.vfp_table;
            w.bhp_limit = candidate.bhp_limit;
            w.efficiency = candidate.efficiency * e[10];
            w.shut = true;
            system.addWell(std::move(w));
            continue;
        }
        // Carrying a shut across the well model's iterations made the step
        // chop on both decks (the well model re-opens what the network holds
        // shut); kept behind OPM_NETWORK_CARRY_SHUT for the record.
        static const bool carry = std::getenv("OPM_NETWORK_CARRY_SHUT") != nullptr;
        if (shut_rows && carry && this->network_shut_.count(candidate.name)) {
            w.shut = true;
        }
        w.name = candidate.name;
        w.node = candidate.node;
        w.vfp_table = candidate.vfp_table;
        w.alq = e[11];
        w.vfp_dp = e[12];
        w.efficiency = candidate.efficiency * e[10];
        w.node_adds_lift_gas = candidate.node_adds_lift_gas;
        if (candidate.node_adds_lift_gas) {
            w.lift_gas = e[11];
        }
        // A phase whose inflow is a millionth of the dominant one's is noise
        // (a gas well's oil at 1e-16): its zero-flow pressure -a/b lands at
        // thousands of bar and stretches every bracket the system searches,
        // so that thpPotential() reports a lifting well as unbounded.
        const Scalar b_max = -std::min({e[5], e[6], e[7]});
        for (int ph = 0; ph < Sys::NP; ++ph) {
            const bool negligible = !(-e[5 + ph] >= Scalar{1e-6} * b_max);
            w.ipr_a[ph] = negligible ? Scalar{0} : e[2 + ph];
            w.ipr_b[ph] = negligible ? Scalar{0} : e[5 + ph];
        }
        w.bhp_limit = candidate.bhp_limit;
        w.cp = static_cast<int>(e[15]);
        const Scalar rate_limit = candidate.rateLimit(w.cp);
        const Scalar current = e[8];
        const bool on_group = e[9] > Scalar{0};
        w.q_start = current;
        const bool free_for_gas_lift = candidate.under_glo && this->gasLiftOnNetwork_();
        if ((candidate.node_is_choke && this->network_autochoke_) || free_for_gas_lift) {
            // The choke decides these wells' rates through the node pressure;
            // pinning them at what they do now would leave it nothing to act
            // on. They keep only their own deck limits.
            w.oil_rate_limit = rate_limit;
            w.guide = std::max(current, rate_limit);
            // A well the well model has at zero rate is dead at its thp, and
            // the linearised inflow with the tubing table would still find a
            // flowing crossing for it. More back-pressure cannot revive it.
            if (!(current > Scalar{0}) && e[13] > Scalar{0}) {
                w.dead_above = e[13];
            }
        } else if (on_group && use_group_target) {
            // The group has set the total; hand the network that and let it
            // place the split, bounded by each well's own limit.
            group_target += current;
            w.in_group = true;
            w.oil_rate_limit = rate_limit;
            w.guide = current;
        } else if (const auto fl = free_wells ? free_rate_limit(w, candidate, e) : std::optional<FreeLimit>{};
                   fl.has_value()) {
            // Held by the least of its tubing, its bhp limit, its own rate
            // limits and its group target -- not pinned at the rate it has,
            // which lets the solve put a node pressure under it that its
            // tubing cannot lift against.
            const auto [limit, pool_mode, pool_target, pool_group] = *fl;
            w.oil_rate_limit = limit;
            w.guide = std::max(current, limit);
            if (pool_group >= 0) {
                const long key = 16L * pool_group + static_cast<long>(e[17]);
                auto [it, fresh] = pool_of.try_emplace(key, -1);
                if (fresh) {
                    it->second = system.addPool({fmt::format("{}/{}", group_names[pool_group],
                                                             Group::ProductionCMode2String(
                                                                 static_cast<Group::ProductionCMode>(e[17]))),
                                                 limit_modes[pool_mode], Scalar{0}});
                }
                w.pool = it->second;
                w.pool_guide = pool_target;
                pool_targets[w.pool] += pool_target;
            }
            ++free_count;
        } else if (free_thp_wells && candidate.vfp_table > 0
                   && static_cast<Well::ProducerCMode>(e[14]) == Well::ProducerCMode::THP) {
            // A well on thp control under a network node is the one the solve
            // exists to place: its thp *is* the node pressure. Pinning it at
            // the rate it already has left nothing to solve, which is why
            // --network-solver=newton declined these trees outright -- the
            // whole NETWORK-01 family among them.
            w.oil_rate_limit = rate_limit;
            w.guide = std::max(current, rate_limit);
        } else {
            // Otherwise the well is held where it already is. Re-deriving it
            // from the deck's WCONPROD limit would overwrite an operating point
            // the group and the well solve have already agreed on, and a limit
            // that is not binding in the simulator would become one here.
            w.oil_rate_limit = current;
            w.guide = current;
            w.pinned = true;          // a source; not offered thp
            ++pinned_cmode[static_cast<int>(e[14])];
        }
        if (!(current > Scalar{0}) && !w.in_group && !candidate.node_is_choke) {
            // --gas-lift-network-optimizer: an optimised well that does not lift
            // now is the optimiser's to revive; it is kept for it, shut.
            if (free_for_gas_lift && this->gaslift_network_optimizer_ && Sys::hasTubing(w)) {
                w.shut = true;
                w.dead_above = 0.0;
                idle_glo.push_back(std::move(w));
            }
            continue;                 // producing nothing; not part of the network
        }
        system.addWell(std::move(w));
    }
    if (use_group_target && group_target > Scalar{0}) {
        system.setGroupTarget(group_target);
    }
    for (const auto& [k, target] : pool_targets) {
        system.setPoolTarget(k, target);
    }
    // With every well a pinned source and nothing to place, the system is the
    // relaxed evaluation with extra steps -- and a different path through the
    // sub-iterations, which a well test downstream can turn into a different
    // decision. Leave it to the evaluation it would only reproduce.
    const bool anything_to_decide = system.grouped()
        || std::any_of(system.wells().begin(), system.wells().end(),
                       [](const auto& w) { return !w.pinned; });
    if (!anything_to_decide) {
        std::string modes;
        for (const auto& [cmode, n] : pinned_cmode) {
            modes += fmt::format("{}{} on {}", modes.empty() ? "" : ", ", n,
                                 WellProducerCMode2String(static_cast<Well::ProducerCMode>(cmode)));
        }
        OpmLog::debug(fmt::format("Network: nothing to place under {} at report step {}: all {} "
                                  "producers are pinned at the rate they already have ({}). "
                                  "Only wells the network can move -- on group control with "
                                  "--network-group-control, under an autochoke, or under gas lift "
                                  "-- give it something to solve. Using the relaxed evaluation.",
                                  root.name(), reportStepIdx, system.numWells(), modes));
        return std::optional<std::map<std::string, Scalar>>{};
    }
    system.setAnalyticJacobian(analytic_jacobian_);
    system.setComplementarity(network_complementarity_);
    system.finish();

    // --network-newton-group-active-set: the production groups above the
    // wells of this tree, up to FIELD, with their rate limits. Built from the
    // replicated schedule and the shared well data, so the same on every rank.
    struct AsGroup
    {
        std::string name;
        int parent = -1;
        std::vector<int> children;
        std::vector<int> wells;                       // system well indices
        std::vector<std::pair<int, Scalar>> limits;   // mode (ORAT, WRAT, GRAT, LRAT), target
        bool available = false;
        Scalar gefac = 1.0;
        bool own_guide = false;
        std::array<Scalar, 4> guide{};
        std::array<Scalar, 3> other{};   // water, oil, gas of its producers outside this solve
    };
    constexpr std::array<Group::ProductionCMode, 4> as_modes{
        Group::ProductionCMode::ORAT, Group::ProductionCMode::WRAT,
        Group::ProductionCMode::GRAT, Group::ProductionCMode::LRAT};
    std::vector<AsGroup> as_groups;
    std::vector<int> as_cand(system.numWells(), -1);
    std::vector<char> as_free(system.numWells(), 0);   // shares in its groups' targets
    std::vector<Scalar> as_eff(system.numWells(), Scalar{0});
    std::vector<std::array<Scalar, 4>> as_guide(system.numWells(), std::array<Scalar, 4>{});
    std::vector<int> as_group_of(system.numWells(), -1);
    std::string as_unsupported;
    if (active_set) {
        std::map<std::string, int> gidx;
        const auto& gr = well_model_.guideRate();
        std::function<int(const std::string&)> addGroup = [&](const std::string& name) -> int {
            if (const auto it = gidx.find(name); it != gidx.end()) {
                return it->second;
            }
            const auto& group = schedule.getGroup(name, reportStepIdx);
            const int parent = (name == "FIELD") ? -1 : addGroup(group.parent());
            AsGroup g;
            g.name = name;
            g.parent = parent;
            g.available = name != "FIELD" && group.productionGroupControlAvailable();
            g.gefac = group.getGroupEfficiencyFactor();
            if (group.isProductionGroup()) {
                const auto controls = group.productionControls(summary_state);
                const std::array<double, 4> targets{controls.oil_target, controls.water_target,
                                                    controls.gas_target, controls.liquid_target};
                for (int m = 0; m < 4; ++m) {
                    if (group.has_control(as_modes[m]) && targets[m] > 0.0) {
                        g.limits.emplace_back(m, static_cast<Scalar>(targets[m]));
                    }
                }
                if (group.has_control(Group::ProductionCMode::RESV)
                    || group.has_gpmaint_control(Group::ProductionCMode::RESV)) {
                    as_unsupported = name + " has a RESV target";
                }
            }
            if (gr.has(name)) {
                g.own_guide = true;
                const auto rv = well_model_.groupStateHelper().getProductionGroupRateVector(name);
                const std::array<GuideRateModel::Target, 4> targets{
                    GuideRateModel::Target::OIL, GuideRateModel::Target::WAT,
                    GuideRateModel::Target::GAS, GuideRateModel::Target::LIQ};
                for (int m = 0; m < 4; ++m) {
                    g.guide[m] = static_cast<Scalar>(gr.get(name, targets[m], rv));
                }
            }
            const int k = static_cast<int>(as_groups.size());
            gidx[name] = k;
            as_groups.push_back(std::move(g));
            if (parent >= 0) {
                as_groups[parent].children.push_back(k);
            }
            return k;
        };
        std::map<std::string, int> cand_of;
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            cand_of[candidates[i].name] = static_cast<int>(i);
        }
        for (int w = 0; w < system.numWells(); ++w) {
            const auto& sw = system.wells()[w];
            const int ci = cand_of.at(sw.name);
            const Scalar* e = &shared[ci * kEntries];
            as_cand[w] = ci;
            as_eff[w] = e[23];
            for (int m = 0; m < 4; ++m) {
                as_guide[w][m] = e[19 + m];
            }
            const auto& well = schedule.getWell(sw.name, reportStepIdx);
            as_free[w] = !sw.pinned && !sw.shut && sw.ipr_b[sw.cp] < Scalar{0}
                && well.isAvailableForGroupControl();
            as_group_of[w] = addGroup(well.groupName());
            as_groups[as_group_of[w]].wells.push_back(w);
        }
        // Producers under these groups that are not in this solve load the
        // nearest of them with what they produce now, efficiency-weighted up to
        // it; the group sums carry them further up.
        std::vector<Scalar> other(3 * as_groups.size(), Scalar{0});
        for (const auto& well : well_model_.genericWells()) {
            if (!well->isProducer() || system.wellIndex(well->name()) >= 0
                || !well->parallelWellInfo().isOwner()) {
                continue;
            }
            const auto& ws = well_model_.wellState()[well->indexOfWell()];
            if (ws.status != WellStatus::OPEN) {
                continue;
            }
            Scalar f = static_cast<Scalar>(well->wellEcl().getEfficiencyFactor()) * ws.efficiency_scaling_factor;
            std::string h = well->wellEcl().groupName();
            while (true) {
                if (const auto it = gidx.find(h); it != gidx.end()) {
                    for (int ph = 0; ph < Sys::NP; ++ph) {
                        other[3 * it->second + ph] += f * std::max(-ws.surface_rates[pos[ph]], Scalar{0});
                    }
                    break;
                }
                if (h == "FIELD") {
                    break;
                }
                const auto& hg = schedule.getGroup(h, reportStepIdx);
                f *= static_cast<Scalar>(hg.getGroupEfficiencyFactor());
                h = hg.parent();
            }
        }
        well_model_.comm().sum(other.data(), other.size());
        // Satellite production (GSATPROD) counts in the group rates the targets apply to.
        for (const auto& sat_name : schedule.groupNames(reportStepIdx)) {
            if (!schedule.getGroup(sat_name, reportStepIdx).hasSatelliteProduction()) {
                continue;
            }
            using Rate = GSatProd::Rate;
            const auto sat = schedule[reportStepIdx].satelliteProduction(sat_name).getRates(summary_state);
            const std::array<Scalar, Sys::NP> q{static_cast<Scalar>(sat[Rate::Water]),
                                                static_cast<Scalar>(sat[Rate::Oil]),
                                                static_cast<Scalar>(sat[Rate::Gas])};
            Scalar f = 1.0;
            std::string h = sat_name;
            while (true) {
                if (const auto it = gidx.find(h); it != gidx.end()) {
                    for (int ph = 0; ph < Sys::NP; ++ph) {
                        other[3 * it->second + ph] += f * q[ph];
                    }
                    break;
                }
                if (h == "FIELD") {
                    break;
                }
                const auto& hg = schedule.getGroup(h, reportStepIdx);
                f *= static_cast<Scalar>(hg.getGroupEfficiencyFactor());
                h = hg.parent();
            }
        }
        for (std::size_t k = 0; k < as_groups.size(); ++k) {
            for (int ph = 0; ph < Sys::NP; ++ph) {
                as_groups[k].other[ph] = other[3 * k + ph];
            }
        }
        if (!as_unsupported.empty()) {
            OpmLog::debug(fmt::format("Network: no group active set under {} at report step {}: {}.",
                                      root.name(), reportStepIdx, as_unsupported));
        }
    }
    const bool as_on = active_set && as_unsupported.empty() && !as_groups.empty()
        && std::any_of(as_groups.begin(), as_groups.end(),
                       [](const AsGroup& g) { return !g.limits.empty(); });
    // --network-newton-active-set-actual-rates: by the last balance of the window
    // the wells' rates are close to converged.
    const bool actual_floor = as_on && this->as_actual_rates_ && this->shouldBalance(reportStepIdx)
        && !this->willBalanceOnNextIteration(reportStepIdx);

    // --network-hold-dying-nodes keeps a node whose flow died at its last converged
    // pressure for the rest of the step, and its wells flowing. Unless the solve
    // holds it there too, the group active set counts those wells at zero.
    if (this->hold_dying_nodes_) {
        for (int n = 1; n <= system.numNodes(); ++n) {
            const auto h = this->hold_.find(order[n]);
            if (h != this->hold_.end()
                && (this->hold_logged_.count(order[n]) || this->newton_held_nodes_.count(order[n]))) {
                system.setHeldPressure(n, h->second.pressure);
            }
        }
    }

    // Everything the solve depends on. Inside a sub-loop the wells are frozen
    // and this comes back unchanged, and re-solving it from a different guess
    // is at best a repeat and at worst a different root.
    std::vector<Scalar> inputs{terminal, group_target, static_cast<Scalar>(system.numWells())};
    for (const auto& w : system.wells()) {
        inputs.insert(inputs.end(), {static_cast<Scalar>(w.node), static_cast<Scalar>(w.vfp_table),
                                     w.ipr_a[0], w.ipr_a[1], w.ipr_a[2], w.ipr_b[0], w.ipr_b[1], w.ipr_b[2],
                                     w.bhp_limit, w.oil_rate_limit, w.guide, w.efficiency, w.vfp_dp,
                                     w.alq, w.lift_gas, w.dead_above,
                                     static_cast<Scalar>(w.pinned), static_cast<Scalar>(w.in_group),
                                     static_cast<Scalar>(w.cp), static_cast<Scalar>(w.pool),
                                     w.pool_guide});
    }
    for (const auto& pool : system.pools()) {
        inputs.push_back(pool.target);
    }
    for (const auto& w : idle_glo) {
        inputs.insert(inputs.end(), {static_cast<Scalar>(w.node), w.alq, w.ipr_a[0], w.ipr_a[1], w.ipr_a[2],
                                     w.ipr_b[0], w.ipr_b[1], w.ipr_b[2]});
    }
    for (int n = 1; n <= system.numNodes(); ++n) {
        const auto& source = system.nodeSource(n);
        inputs.insert(inputs.end(), {system.chokeTarget(n), system.nodes()[n].efficiency,
                                     source[0], source[1], source[2], system.heldPressure(n)});
    }
    if (as_on) {
        for (int w = 0; w < system.numWells(); ++w) {
            inputs.insert(inputs.end(), {as_eff[w], static_cast<Scalar>(as_free[w])});
            inputs.insert(inputs.end(), as_guide[w].begin(), as_guide[w].end());
        }
        for (const auto& g : as_groups) {
            for (const auto& [m, t] : g.limits) {
                inputs.insert(inputs.end(), {static_cast<Scalar>(m), t});
            }
            inputs.insert(inputs.end(), {g.gefac, static_cast<Scalar>(g.available),
                                         static_cast<Scalar>(g.own_guide)});
            inputs.insert(inputs.end(), g.guide.begin(), g.guide.end());
            inputs.insert(inputs.end(), g.other.begin(), g.other.end());
        }
        if (actual_floor) {
            for (const auto& w : system.wells()) {
                inputs.push_back(w.q_start);
            }
        }
    }
    if (const auto it = last_production_solve_.find(root.name());
        it != last_production_solve_.end() && it->second.inputs == inputs) {
        it->second.update = this->pressure_update_;
        if (it->second.bounded) {
            this->newton_bounded_nodes_.insert(it->second.order.begin(), it->second.order.end());
        }
        if (it->second.active_set.has_value()) {
            this->group_active_set_ = it->second.active_set;
            this->group_active_set_->update = this->pressure_update_;
        }
        return it->second.pressures;
    }

    std::vector<Scalar> guess(order.size(), terminal);
    const auto& previous = this->nodePressures(details::NetworkDomain::Production);
    for (std::size_t n = 0; n < order.size(); ++n) {
        const auto it = previous.find(order[n]);
        if (it != previous.end() && it->second > Scalar{0}) {
            guess[n] = it->second;
        }
        if (n > 0 && system.heldPressure(static_cast<int>(n)) > Scalar{0}) {
            guess[n] = system.heldPressure(static_cast<int>(n));
        }
    }

    Dune::Timer solve_timer;
    // Set while the group active set's exact group rows are in the system.
    bool exact_rows = false;
    solve_timer.start();
    auto solveOnce = [&](const std::vector<Scalar>& start) {
        std::vector<int> pinned;
        auto solvePinning = [&](const std::vector<Scalar>& from) {
            ++this->newton_solves_;
            return NetworkSolve::solvePinningBlockers(system, from, this->solveParams(), NetworkSolve::FullStep{},
                                                      this->newton_pin_blockers_, pinned);
        };
        // With the exact group rows the Newton keeps the controls decided where
        // it starts; the decision is revisited between solves. A decision that
        // does not settle, or a solve that fails, goes back to switching.
        auto solveDecided = [&](const std::vector<Scalar>& from) {
            if (!exact_rows) {
                return solvePinning(from);
            }
            ++this->newton_fixed_solves_;
            system.setFixedControls(true);
            auto r = solvePinning(from);
            for (int round = 1; round < 6 && r.converged && system.controlsWouldChange(r.state); ++round) {
                ++this->newton_fixed_rounds_;
                system.keepExactMultipliers(r.state);
                system.finish();
                r = solvePinning(r.node_pressure);
            }
            const bool held = r.converged && !system.controlsWouldChange(r.state);
            system.setFixedControls(false);
            if (!held) {
                ++this->newton_fixed_fallbacks_;
                system.finish();
                r = solvePinning(from);
            }
            return r;
        };
        auto r = solveDecided(start);
        // A node whose flow dies in the solution is held where the pressure
        // update would hold it, and the tree solved again.
        for (int round = 0; round < 3 && r.converged && this->hold_dying_nodes_; ++round) {
            // Lift gas a node adds outlives its wells' flow; it is not theirs.
            std::vector<Scalar> lift(system.numNodes() + 1, Scalar{0});
            for (const auto& w : system.wells()) {
                for (int k = w.node; k > 0; k = system.nodes()[k].parent) {
                    lift[k] += w.efficiency * w.lift_gas;
                }
            }
            std::string newly;
            for (int n = 1; n <= system.numNodes(); ++n) {
                const auto h = this->hold_.find(order[n]);
                if (system.heldPressure(n) > Scalar{0} || h == this->hold_.end()
                    || !(r.node_pressure[n] > h->second.pressure)) {
                    continue;
                }
                const Scalar liquid = std::abs(r.state[system.qIdx(n, 0)]) + std::abs(r.state[system.qIdx(n, 1)]);
                const Scalar gas = std::max(std::abs(r.state[system.qIdx(n, 2)]) - lift[n], Scalar{0});
                constexpr Scalar dead = 0.01;   // as holdDyingNode_()
                // Every phase it carried has to have stopped: the system drops a gas
                // well's negligible oil and water, so its liquid alone reads as dead.
                const bool dying = (!(h->second.liquid > Scalar{0}) || liquid <= dead * h->second.liquid)
                                && (!(h->second.gas > Scalar{0}) || gas <= dead * h->second.gas);
                if (!dying) {
                    continue;
                }
                system.setHeldPressure(n, h->second.pressure);
                this->newton_held_nodes_.insert(order[n]);
                newly += fmt::format(" {}({:.2f})", order[n], h->second.pressure / unit::barsa);
            }
            if (newly.empty()) {
                break;
            }
            OpmLog::debug(fmt::format("Network: holding in the production solve under {} at report step {} "
                                      "the nodes whose flow stopped in its solution:{}",
                                      root.name(), reportStepIdx, newly));
            auto from = r.node_pressure;
            for (int n = 1; n <= system.numNodes(); ++n) {
                if (system.heldPressure(n) > Scalar{0}) {
                    from[n] = system.heldPressure(n);
                }
            }
            system.finish();
            r = solveDecided(from);
        }
        if (!pinned.empty()) {
            std::string names;
            for (const int w : pinned) {
                // A pinned well is a fixed source to the active set, not a share-taker.
                as_free[w] = 0;
                names += fmt::format(" {}({:.4g})", system.wells()[w].name,
                                     system.wells()[w].q_start * 86400);
            }
            OpmLog::debug(fmt::format("Network: the production solve under {} at report step {} {} "
                                      "with {} wells pinned at the rates they have:{}",
                                      root.name(), reportStepIdx,
                                      r.converged ? "converged" : "still failed", pinned.size(), names));
        }
        return r;
    };
    auto result = solveOnce(guess);
    std::optional<GroupActiveSet> decided;
    if (as_on && result.converged) {
        // Share each limited group's target out by guide rate from what the
        // wells deliver in the solved network, hold the wells given less than
        // they deliver at their shares, and solve again from there until the
        // held set and the shares settle.
        const int nw = system.numWells();
        const int ng = static_cast<int>(as_groups.size());
        auto modeRate = [&](const std::array<Scalar, 3>& q, const int m) {
            Scalar r = 0.0;
            for (int ph = 0; ph < Sys::NP; ++ph) {
                r += limit_modes[m][ph] * q[ph];
            }
            return r;
        };
        std::vector<Scalar> own_limit(nw), own_guide_cp(nw);
        for (int w = 0; w < nw; ++w) {
            own_limit[w] = system.wells()[w].oil_rate_limit;
            own_guide_cp[w] = system.wells()[w].guide;
        }
        // Phase rates a held well would deliver on its own limits at node pressure p.
        auto deliverable = [&](const int w, const Scalar p) {
            auto free_well = system.wells()[w];
            free_well.pinned = false;
            free_well.oil_rate_limit = own_limit[w];
            Scalar allow = Sys::ipr(free_well, free_well.cp, free_well.bhp_limit);
            if (own_limit[w] > Scalar{0}) {
                allow = std::min(allow, own_limit[w]);
            }
            if (Sys::hasTubing(free_well)) {
                const Scalar tp = system.thpPotential(free_well, p);
                allow = tp > Scalar{0} ? std::min(allow, tp) : Scalar{0};
            }
            std::array<Scalar, 3> q{};
            const Scalar b = free_well.ipr_b[free_well.cp];
            if (allow > Scalar{0} && b < Scalar{0}) {
                const Scalar bhp = (allow - free_well.ipr_a[free_well.cp]) / b;
                for (int ph = 0; ph < Sys::NP; ++ph) {
                    q[ph] = std::max(Sys::ipr(free_well, ph, bhp), Scalar{0});
                }
            }
            return q;
        };
        // What each free well produces now: its inflow at the bhp that gives its current rate.
        std::vector<std::array<Scalar, 3>> q_now(actual_floor ? nw : 0);
        for (std::size_t w = 0; w < q_now.size(); ++w) {
            const auto& sw = system.wells()[w];
            const Scalar b = sw.ipr_b[sw.cp];
            if (as_free[w] && sw.q_start > Scalar{0} && b < Scalar{0}) {
                const Scalar bhp = (sw.q_start - sw.ipr_a[sw.cp]) / b;
                for (int ph = 0; ph < Sys::NP; ++ph) {
                    q_now[w][ph] = std::max(Sys::ipr(sw, ph, bhp), Scalar{0});
                }
            }
        }
        std::vector<std::pair<int, Scalar>> held(nw, {-1, Scalar{0}});   // mode, share (well rate)
        std::vector<Group::ProductionCMode> cmode(ng, Group::ProductionCMode::NONE);
        int solves = 1;
        bool settled = false;
        std::string limits_seen;
        // --network-solver=newton-hybrid: the decided groups' targets are rows of
        // the solve and the limited wells take their shares at the rows' multipliers.
        // Cleared for the rest of the decision if a solve with them fails.
        bool exact = this->newton_exact_targets_;
        // A held well that is on its share in the solution (with exact rows a held
        // well may end on its own control instead).
        const auto onShare = [&](const int w) {
            return held[w].first >= 0 && (!exact || system.control(w) == Sys::Control::Pool);
        };
        for (int outer = 0; outer < (exact ? 4 : 6) && result.converged; ++outer) {
            std::vector<std::array<Scalar, 3>> q(nw);
            for (int w = 0; w < nw; ++w) {
                q[w] = onShare(w)
                    ? deliverable(w, result.node_pressure[system.wells()[w].node])
                    : result.well_phase_rates[w];
                if (actual_floor) {
                    for (int ph = 0; ph < Sys::NP; ++ph) {
                        q[w][ph] = std::max(q[w][ph], q_now[w][ph]);
                    }
                }
            }
            // Deliverable per group and mode, own limits applied, bottom-up:
            // a group's index is above its parent's.
            std::vector<std::array<Scalar, 4>> raw(ng), eff(ng), guide(ng);
            for (int k = ng - 1; k >= 0; --k) {
                const auto& g = as_groups[k];
                for (int m = 0; m < 4; ++m) {
                    Scalar d = modeRate(g.other, m), gd = 0.0;
                    for (const int w : g.wells) {
                        d += as_eff[w] * modeRate(q[w], m);
                        if (as_free[w]) {
                            gd += as_guide[w][m];
                        }
                    }
                    for (const int c : g.children) {
                        d += as_groups[c].gefac * eff[c][m];
                        if (as_groups[c].available) {
                            gd += as_groups[c].gefac * guide[c][m];
                        }
                    }
                    raw[k][m] = d;
                    guide[k][m] = g.own_guide ? g.guide[m] : gd;
                }
                Scalar f = 1.0;
                for (const auto& [m, t] : g.limits) {
                    if (raw[k][m] > t) {
                        f = std::min(f, t / raw[k][m]);
                    }
                }
                for (int m = 0; m < 4; ++m) {
                    eff[k][m] = f * raw[k][m];
                }
            }
            limits_seen.clear();
            for (int k = 0; k < ng; ++k) {
                for (const auto& [m, t] : as_groups[k].limits) {
                    limits_seen += fmt::format(" {} {} {:.6g}/{:.6g}", as_groups[k].name,
                                               Group::ProductionCMode2String(as_modes[m]),
                                               raw[k][m] * 86400, t * 86400);
                }
            }
            std::vector<std::pair<int, Scalar>> next(nw, {-1, Scalar{0}});
            std::vector<Group::ProductionCMode> next_mode(ng, Group::ProductionCMode::NONE);
            std::vector<int> next_b(ng, -1);
            std::vector<Scalar> next_cap(ng, Scalar{0});   // in the group's own frame
            std::function<void(int, int, Scalar)> distribute = [&](const int k, const int pm, const Scalar cap) {
                const auto& g = as_groups[k];
                // A group on a target stays on it down to (1 - tol) of it, one
                // off a target goes on it only above (1 + tol): no flip-flop at
                // a deliverability that is about the target.
                const auto& gs = well_model_.groupState();
                const auto now = gs.has_production_control(g.name) ? gs.production_control(g.name)
                                                                   : Group::ProductionCMode::NONE;
                const Scalar tol = this->group_switch_tolerance_;
                const auto threshold = [&](const bool on_now) {
                    return on_now ? Scalar{1} / (Scalar{1} - tol) : Scalar{1} / (Scalar{1} + tol);
                };
                Scalar f = 1.0, best = std::numeric_limits<Scalar>::max();
                int b = -1;
                bool from_parent = false;
                if (pm >= 0 && raw[k][pm] > Scalar{0}) {
                    const Scalar r = cap / raw[k][pm];
                    if (r < threshold(now == Group::ProductionCMode::FLD)) {
                        best = r;
                        b = pm;
                        from_parent = true;
                    }
                }
                for (const auto& [m, t] : g.limits) {
                    if (!(raw[k][m] > Scalar{0})) {
                        continue;
                    }
                    const Scalar r = t / raw[k][m];
                    if (r < best && r < threshold(now == as_modes[m])) {
                        best = r;
                        b = m;
                        from_parent = false;
                    }
                }
                f = std::min(Scalar{1}, best);
                if (b < 0) {
                    for (const int c : g.children) {
                        distribute(c, -1, Scalar{0});
                    }
                    return;
                }
                next_mode[k] = from_parent ? Group::ProductionCMode::FLD : as_modes[b];
                const Scalar cap_b = f * raw[k][b];
                next_b[k] = b;
                next_cap[k] = cap_b;
                // Members: the wells that take shares and the subgroups that
                // answer to this group; the rest is fixed.
                std::vector<Scalar> mg, own;
                std::vector<char> in;
                std::vector<int> member;   // >= 0 well, < 0 subgroup (-1 - index)
                Scalar fixed = modeRate(g.other, b);
                for (const int w : g.wells) {
                    const Scalar o = as_eff[w] * modeRate(q[w], b);
                    if (as_free[w] && as_guide[w][b] > Scalar{0}) {
                        member.push_back(w);
                        mg.push_back(as_guide[w][b]);
                        own.push_back(o);
                        in.push_back(1);
                    } else {
                        fixed += o;
                    }
                }
                for (const int c : g.children) {
                    const auto& cg = as_groups[c];
                    const Scalar o = cg.gefac * eff[c][b];
                    if (cg.available && guide[c][b] > Scalar{0}) {
                        member.push_back(-1 - c);
                        mg.push_back(cg.gefac * guide[c][b]);
                        own.push_back(o);
                        in.push_back(1);
                    } else {
                        fixed += o;
                        distribute(c, -1, Scalar{0});
                    }
                }
                const Scalar rest = std::max(cap_b - fixed, Scalar{1e-12} * cap_b);
                const auto share = NetworkSolve::shareByGuide(mg, in, own, rest);
                for (std::size_t i = 0; i < member.size(); ++i) {
                    const bool limited = share[i] < own[i] * (Scalar{1} - Scalar{1e-9});
                    if (member[i] >= 0) {
                        const int w = member[i];
                        if (limited) {
                            next[w] = {b, share[i] / as_eff[w]};
                        }
                    } else {
                        const int c = -1 - member[i];
                        if (limited) {
                            distribute(c, b, share[i] / as_groups[c].gefac);
                        } else {
                            distribute(c, -1, Scalar{0});
                        }
                    }
                }
            };
            distribute(0, -1, Scalar{0});

            bool same = std::equal(cmode.begin(), cmode.end(), next_mode.begin());
            for (int w = 0; w < nw && same; ++w) {
                // With exact rows the shares follow from the multipliers; the
                // decision is which groups are on what and which wells are held.
                same = next[w].first == held[w].first
                    && (exact || std::abs(next[w].second - held[w].second)
                                     <= Scalar{1e-3} * std::max(next[w].second, held[w].second) + Scalar{1e-12});
            }
            cmode = next_mode;
            if (same) {
                settled = true;
                break;
            }
            held = next;
            if (exact) {
                // One row per decided group, parents first (a group's index is
                // above its parent's); every well under it counts in its rate with
                // its efficiency into the group.
                std::vector<std::vector<std::pair<int, Scalar>>> members(ng);
                for (int w = 0; w < nw; ++w) {
                    Scalar f = as_eff[w];
                    for (int k = as_group_of[w]; k >= 0; k = as_groups[k].parent) {
                        members[k].emplace_back(w, f);
                        f *= as_groups[k].gefac;
                    }
                }
                system.clearPools();
                // The producers outside the solve anywhere under each group, as
                // its members are all the solve's wells under it.
                std::vector<std::array<Scalar, 3>> other_sub(ng);
                for (int k = ng - 1; k >= 0; --k) {
                    other_sub[k] = as_groups[k].other;
                    for (const int c : as_groups[k].children) {
                        for (int ph = 0; ph < Sys::NP; ++ph) {
                            other_sub[k][ph] += as_groups[c].gefac * other_sub[c][ph];
                        }
                    }
                }
                std::vector<int> row(ng, -1);
                for (int k = 0; k < ng; ++k) {
                    if (next_mode[k] == Group::ProductionCMode::NONE || next_b[k] < 0) {
                        continue;
                    }
                    const int b = next_b[k];
                    typename Sys::Pool p;
                    p.name = as_groups[k].name;
                    p.mode = limit_modes[b];
                    p.target = next_cap[k];
                    p.exact = true;
                    p.members = std::move(members[k]);
                    p.fixed = modeRate(other_sub[k], b);
                    if (next_mode[k] == Group::ProductionCMode::FLD && as_groups[k].parent >= 0) {
                        p.parent = row[as_groups[k].parent];
                        p.guide = next_cap[k];
                    }
                    row[k] = system.addPool(std::move(p));
                }
                for (int w = 0; w < nw; ++w) {
                    if (!as_free[w]) {
                        continue;
                    }
                    auto& sw = system.wellToModify(w);
                    sw.pinned = false;
                    sw.oil_rate_limit = own_limit[w];
                    sw.guide = own_guide_cp[w];
                    if (held[w].first >= 0 && row[as_group_of[w]] >= 0) {
                        sw.pool = row[as_group_of[w]];
                        sw.pool_guide = held[w].second;
                    } else {
                        held[w] = {-1, Scalar{0}};
                    }
                }
                exact_rows = true;
                system.finish();
                auto tried = solveOnce(result.node_pressure);
                exact_rows = false;
                ++solves;
                if (tried.converged) {
                    result = std::move(tried);
                    continue;
                }
                // The rows did not solve: hold the wells at their shares instead.
                OpmLog::debug(fmt::format("Network: the exact group rows under {} at report step {} "
                                          "did not solve; holding the wells at their shares",
                                          root.name(), reportStepIdx));
                exact = false;
                held = next;
                system.clearPools();
            }
            // Hold the wells at their shares, in their control phase on their
            // inflow line; release the others.
            for (int w = 0; w < nw; ++w) {
                auto& sw = system.wellToModify(w);
                const int m = held[w].first;
                Scalar a = 0.0, bb = 0.0;
                if (m >= 0) {
                    for (int ph = 0; ph < Sys::NP; ++ph) {
                        a += limit_modes[m][ph] * sw.ipr_a[ph];
                        bb += limit_modes[m][ph] * sw.ipr_b[ph];
                    }
                }
                if (m >= 0 && bb < Scalar{0}) {
                    const Scalar rate = std::max(Sys::ipr(sw, sw.cp, (held[w].second - a) / bb), Scalar{0});
                    sw.pinned = true;
                    sw.oil_rate_limit = rate;
                    sw.guide = rate;
                } else if (as_free[w]) {
                    held[w] = {-1, Scalar{0}};
                    sw.pinned = false;
                    sw.oil_rate_limit = own_limit[w];
                    sw.guide = own_guide_cp[w];
                }
            }
            system.finish();
            result = solveOnce(result.node_pressure);
            ++solves;
        }
        if (this->newton_check_ && result.converged) {
            // The solution against the decision it was solved for: groups on a
            // target that the network does not hold there, groups over a limit
            // they were not put on, held wells that cannot deliver their share.
            constexpr Scalar tol = 0.02;
            std::vector<std::array<Scalar, 4>> total(ng);
            for (int k = ng - 1; k >= 0; --k) {
                const auto& g = as_groups[k];
                for (int m = 0; m < 4; ++m) {
                    Scalar d = modeRate(g.other, m);
                    for (const int w : g.wells) {
                        d += as_eff[w] * modeRate(result.well_phase_rates[w], m);
                    }
                    for (const int c : g.children) {
                        d += as_groups[c].gefac * total[c][m];
                    }
                    total[k][m] = d;
                }
            }
            std::string issues;
            int off = 0, over = 0, short_held = 0;
            for (int k = 0; k < ng; ++k) {
                for (const auto& [m, t] : as_groups[k].limits) {
                    const Scalar v = total[k][m];
                    if (cmode[k] == as_modes[m] && std::abs(v - t) > tol * t) {
                        ++off;
                        issues += fmt::format(" {} on {} at {:.6g}/{:.6g};", as_groups[k].name,
                                              Group::ProductionCMode2String(as_modes[m]), v * unit::day, t * unit::day);
                    } else if (cmode[k] != as_modes[m] && v > (Scalar{1} + tol) * t) {
                        ++over;
                        issues += fmt::format(" {} ({}) over {} at {:.6g}/{:.6g};", as_groups[k].name,
                                              Group::ProductionCMode2String(cmode[k]),
                                              Group::ProductionCMode2String(as_modes[m]), v * unit::day, t * unit::day);
                    }
                }
            }
            for (int w = 0; w < nw; ++w) {
                const int m = held[w].first;
                if (m < 0) {
                    continue;
                }
                const Scalar share = exact ? modeRate(result.well_phase_rates[w], m) : held[w].second;
                const Scalar can = modeRate(deliverable(w, result.node_pressure[system.wells()[w].node]), m);
                if (can < (Scalar{1} - tol) * share) {
                    ++short_held;
                    issues += fmt::format(" {} held at {:.6g} delivers {:.6g};", system.wells()[w].name,
                                          share * unit::day, can * unit::day);
                }
            }
            OpmLog::debug(fmt::format("NetworkCheck under {} at report step {} (solution): {}", root.name(),
                                      reportStepIdx, issues.empty() ? std::string("consistent")
                                          : fmt::format("{} off target, {} over a limit, {} held short:{}",
                                                        off, over, short_held, issues)));
        }
        if (result.converged) {
            GroupActiveSet set;
            set.update = this->pressure_update_;
            std::string on, fld;
            int n_held = 0;
            for (int k = 0; k < ng; ++k) {
                set.groups[as_groups[k].name] = cmode[k];
                if (cmode[k] == Group::ProductionCMode::FLD) {
                    fld += " " + as_groups[k].name;
                } else if (cmode[k] != Group::ProductionCMode::NONE) {
                    on += fmt::format(" {} ({})", as_groups[k].name, Group::ProductionCMode2String(cmode[k]));
                }
            }
            for (int w = 0; w < nw; ++w) {
                if (as_free[w]) {
                    set.wells[system.wells()[w].name] = onShare(w);
                    n_held += onShare(w) ? 1 : 0;
                }
            }
            OpmLog::debug(fmt::format("Network: group active set under {} at report step {} after {} "
                                      "solves{}{}{}: on target{}; following their parents{}; {} wells held; "
                                      "deliverable/target{}",
                                      root.name(), reportStepIdx, solves,
                                      exact ? " with exact group rows" : "",
                                      settled ? "" : " (shares not settled)",
                                      actual_floor ? " (wells at no less than their rates now)" : "",
                                      on.empty() ? " none" : on, fld.empty() ? " none" : fld, n_held,
                                      limits_seen));
            decided = std::move(set);
        }
    }
    this->newton_solve_time_ += solve_timer.stop();
    if (!result.converged) {
        ++this->newton_failed_solves_;
        ++this->newton_step_failures_[root.name()];
    }
    // OPM_NETWORK_DUMP_ALL=N writes the first N solved systems too, not only
    // the failures: a converged answer can still be the wrong root, and that
    // is only visible by replaying the same system both ways in the bench.
    static const int dump_all = [] {
        const char* v = std::getenv("OPM_NETWORK_DUMP_ALL");
        return v ? std::atoi(v) : 0;
    }();
    if (!this->network_dump_prefix_.empty()
        && (!result.converged || this->network_dumps_written_ < dump_all)) {
        std::ofstream out(fmt::format("{}_prod_{}.txt", this->network_dump_prefix_,
                                      this->network_dumps_written_++));
        if (out) { NetworkSolve::write(system, guess, out); }
    }
    if (!result.converged) {
        // Which free wells the system could not put on their tubing: a well the
        // simulator has on thp control does lift at its node pressure, so a 'B'
        // here is a disagreement between the system's tubing/inflow and the
        // well model's.
        std::string unlifted;
        int listed = 0;
        for (int w = 0; w < system.numWells() && listed < 8; ++w) {
            const auto& well = system.wells()[w];
            if (well.pinned || system.control(w) != Sys::Control::Bhp || !Sys::hasTubing(well)) {
                continue;
            }
            const Scalar p = result.node_pressure.empty() ? terminal
                                                          : result.node_pressure[well.node];
            unlifted += fmt::format(" {}(cp {}, p {:.1f} bar, q {:.4g}, thp-pot {:.4g}, bhp-pot {:.4g})",
                                    well.name, well.cp, p / unit::barsa, well.q_start * 86400,
                                    system.thpPotential(well, p) * 86400,
                                    Sys::ipr(well, well.cp, well.bhp_limit) * 86400);
            ++listed;
        }
        if (!unlifted.empty()) {
            OpmLog::debug("Network: free wells on bhp in the unconverged solve:" + unlifted);
        }
        return giveUp(fmt::format("it did not converge in {} iterations; residual {:.3g}{}",
                                  result.iterations - 1, result.residual,
                                  result.control_trace.empty()
                                      ? std::string{}
                                      : fmt::format("; controls {}", result.control_trace)));
    }
    OpmLog::debug(fmt::format("Network: solved the production network under {} simultaneously at "
                              "report step {} in {} iterations ({} free wells, {} pools).",
                              root.name(), reportStepIdx, result.iterations, free_count,
                              system.numPools()));
    // Safeguard: the wells are given the solved pressures at once only if
    // every producer the well model has flowing can still lift against them.
    // One that the solution leaves without a tubing crossing would be stopped
    // by the well model, and the pressure it then leaves behind is not the one
    // solved for -- the full step overshoots, the bounded one does not. How far
    // it overshoots depends on how much of its node's flow the well carries: a
    // marginal well on a busy node changes the node's pressure drop by little,
    // and bounding the whole tree for it slows every other node down. Below
    // --network-newton-safeguard-share it is let go.
    bool bounded = false;
    if (this->network_safeguarded_step_) {
        // What the well puts into the branch now (surface volume, all phases):
        // its inflow at the bhp that gives the rate it has.
        const auto flowNow = [](const auto& well) {
            const Scalar b = well.ipr_b[well.cp];
            if (well.shut || !(well.q_start > Scalar{0}) || !(b < Scalar{0})) {
                return Scalar{0};
            }
            const Scalar bhp = (well.q_start - well.ipr_a[well.cp]) / b;
            Scalar q = well.lift_gas;
            for (int ph = 0; ph < Sys::NP; ++ph) {
                q += std::max(Sys::ipr(well, ph, bhp), Scalar{0});
            }
            return well.efficiency * q;
        };
        std::vector<Scalar> node_flow(system.numNodes() + 1, Scalar{0});
        std::vector<Scalar> node_lost(system.numNodes() + 1, Scalar{0});
        for (int n = 1; n <= system.numNodes(); ++n) {
            const auto& source = system.nodeSource(n);
            node_flow[n] = std::max(source[0] + source[1] + source[2], Scalar{0});
        }
        std::vector<int> unlifted;
        for (int w = 0; w < system.numWells(); ++w) {
            const auto& well = system.wells()[w];
            const Scalar q = flowNow(well);
            node_flow[well.node] += q;
            if (well.shut || !(well.q_start > Scalar{0}) || !Sys::hasTubing(well)) {
                continue;
            }
            const Scalar p_old = guess[well.node];
            const Scalar p_new = result.node_pressure[well.node];
            if (p_new > p_old && system.thpPotential(well, p_new) <= Scalar{0}
                && system.thpPotential(well, p_old) > Scalar{0}) {
                unlifted.push_back(w);
                node_lost[well.node] += q;
            }
        }
        const auto share = [&](const int n) {
            return node_flow[n] > Scalar{0} ? node_lost[n] / node_flow[n] : Scalar{1};
        };
        std::string lost, tolerated;
        for (const int w : unlifted) {
            const auto& well = system.wells()[w];
            const Scalar s = share(well.node);
            const bool bounds = s >= this->network_safeguard_share_;
            bounded = bounded || bounds;
            (bounds ? lost : tolerated) += fmt::format(" {} ({:.1f}% of {})", well.name, 100 * s,
                                                       system.nodes()[well.node].name);
        }
        if (bounded) {
            for (const auto& name : order) {
                this->newton_bounded_nodes_.insert(name);
            }
            OpmLog::debug(fmt::format("Network: bounded step under {} at report step {}: no tubing "
                                      "crossing at the solved pressures for{}{}",
                                      root.name(), reportStepIdx, lost,
                                      tolerated.empty() ? std::string{}
                                                        : "; below the share limit:" + tolerated));
        } else if (!tolerated.empty()) {
            OpmLog::debug(fmt::format("Network: full step under {} at report step {} although no "
                                      "tubing crossing at the solved pressures for{}: below the "
                                      "share limit {:.3g} of their node's flow",
                                      root.name(), reportStepIdx, tolerated,
                                      this->network_safeguard_share_));
        }
    }
    std::map<std::string, Scalar> pressures;
    for (std::size_t n = 0; n < order.size(); ++n) {
        pressures[order[n]] = result.node_pressure[n];
    }
    for (int w = 0; w < system.numWells(); ++w) {
        if (system.control(w) == NetworkSolve::ProductionSystem<Scalar>::Control::Shut) {
            this->network_shut_.insert(system.wells()[w].name);
        }
    }
    std::map<std::string, std::pair<std::array<Scalar, 3>, Scalar>> predicted;
    if (result.well_phase_rates.size() == static_cast<std::size_t>(system.numWells())
        && result.well_bhp.size() == static_cast<std::size_t>(system.numWells())) {
        for (int w = 0; w < system.numWells(); ++w) {
            predicted[system.wells()[w].name] = {result.well_phase_rates[w], result.well_bhp[w]};
        }
    }
    last_production_solve_[root.name()] = SolvedTree{
        std::move(inputs), pressures, order,
        std::make_shared<const NetworkSolve::ProductionSystem<Scalar>>(system), std::move(predicted),
        bounded, result.state, this->pressure_update_, {}, {}, decided};
    last_production_solve_[root.name()].idle_glo = std::move(idle_glo);
    if (decided.has_value()) {
        if (this->group_active_set_.has_value() && this->group_active_set_->update == this->pressure_update_) {
            // Another tree of the same network decided first; the groups above both are
            // taken from the later one.
            for (const auto& [g, mode] : decided->groups) {
                this->group_active_set_->groups[g] = mode;
            }
            this->group_active_set_->wells.insert(decided->wells.begin(), decided->wells.end());
        } else {
            this->group_active_set_ = decided;
        }
    }
    return pressures;
}

template<typename Scalar, typename IndexTraits>
Scalar
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
productionIprMismatch() const
{
    using Sys = NetworkSolve::ProductionSystem<Scalar>;
    const auto& pu = well_model_.phaseUsage();
    const std::array<int, Sys::NP> pos{
        pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx),
        pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx),
        pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)};
    if (std::any_of(pos.begin(), pos.end(), [](const int p) { return p < 0; })) {
        return 0.0;
    }
    std::map<std::string, const WellInterfaceGeneric<Scalar, IndexTraits>*> local;
    for (const auto& well : well_model_.genericWells()) {
        if (well->parallelWellInfo().isOwner() && !well->wellIsStopped()) {
            local.emplace(well->name(), well);
        }
    }
    // Below this (about 0.01 m3/day) a rate says nothing.
    constexpr Scalar floor = 1.0e-7;
    Scalar worst = 0.0;
    for (const auto& [root, tree] : last_production_solve_) {
        if (tree.update != this->pressure_update_ || !tree.system) {
            continue;
        }
        for (const auto& w : tree.system->wells()) {
            const auto it = local.find(w.name);
            if (it == local.end() || w.pinned || w.shut) {
                continue;
            }
            const auto& ws = well_model_.wellState()[it->second->indexOfWell()];
            if (ws.status != WellStatus::OPEN) {
                continue;
            }
            std::array<Scalar, Sys::NP> predicted{}, actual{};
            Scalar largest = 0.0;
            for (int ph = 0; ph < Sys::NP; ++ph) {
                predicted[ph] = std::max(Sys::ipr(w, ph, ws.bhp), Scalar{0});
                actual[ph] = std::max(-ws.surface_rates[pos[ph]], Scalar{0});
                largest = std::max({largest, predicted[ph], actual[ph]});
            }
            for (int ph = 0; ph < Sys::NP; ++ph) {
                const Scalar scale = std::max(predicted[ph], actual[ph]);
                if (scale > floor && scale > Scalar{1e-3} * largest) {
                    worst = std::max(worst, std::abs(actual[ph] - predicted[ph]) / scale);
                }
            }
        }
    }
    return worst;
}

template<typename Scalar, typename IndexTraits>
void
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
logActiveSetStateCheck(const int reportStepIdx) const
{
    if (!group_active_set_.has_value()) {
        return;
    }
    const auto& schedule = well_model_.schedule();
    const auto& summary_state = well_model_.summaryState();
    const auto& pu = well_model_.phaseUsage();
    const std::array<int, 3> pos{
        pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx),
        pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx),
        pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)};
    if (std::any_of(pos.begin(), pos.end(), [](const int p) { return p < 0; })) {
        return;
    }
    std::vector<std::string> names;
    std::map<std::string, int> index;
    for (const auto& [name, mode] : group_active_set_->groups) {
        if (schedule.hasGroup(name, reportStepIdx)) {
            index[name] = static_cast<int>(names.size());
            names.push_back(name);
        }
    }
    // Water, oil, gas per group from the well state, efficiency-weighted up the tree.
    std::vector<Scalar> rates(3 * names.size(), Scalar{0});
    auto addUp = [&](std::string h, Scalar f, const std::array<Scalar, 3>& q) {
        while (true) {
            if (const auto it = index.find(h); it != index.end()) {
                for (int ph = 0; ph < 3; ++ph) {
                    rates[3 * it->second + ph] += f * q[ph];
                }
            }
            if (h == "FIELD") {
                break;
            }
            const auto& hg = schedule.getGroup(h, reportStepIdx);
            f *= static_cast<Scalar>(hg.getGroupEfficiencyFactor());
            h = hg.parent();
        }
    };
    for (const auto& well : well_model_.genericWells()) {
        if (!well->isProducer() || !well->parallelWellInfo().isOwner()) {
            continue;
        }
        const auto& ws = well_model_.wellState()[well->indexOfWell()];
        if (ws.status != WellStatus::OPEN) {
            continue;
        }
        std::array<Scalar, 3> q{};
        for (int ph = 0; ph < 3; ++ph) {
            q[ph] = std::max(-ws.surface_rates[pos[ph]], Scalar{0});
        }
        addUp(well->wellEcl().groupName(),
              static_cast<Scalar>(well->wellEcl().getEfficiencyFactor()) * ws.efficiency_scaling_factor, q);
    }
    well_model_.comm().sum(rates.data(), rates.size());
    if (well_model_.comm().rank() != 0) {
        return;
    }
    for (const auto& sat_name : schedule.groupNames(reportStepIdx)) {
        if (!schedule.getGroup(sat_name, reportStepIdx).hasSatelliteProduction()) {
            continue;
        }
        using Rate = GSatProd::Rate;
        const auto sat = schedule[reportStepIdx].satelliteProduction(sat_name).getRates(summary_state);
        addUp(sat_name, Scalar{1}, {static_cast<Scalar>(sat[Rate::Water]), static_cast<Scalar>(sat[Rate::Oil]),
                                    static_cast<Scalar>(sat[Rate::Gas])});
    }
    constexpr std::array<Group::ProductionCMode, 4> modes{
        Group::ProductionCMode::ORAT, Group::ProductionCMode::WRAT,
        Group::ProductionCMode::GRAT, Group::ProductionCMode::LRAT};
    constexpr std::array<std::array<Scalar, 3>, 4> weights{{{0, 1, 0}, {1, 0, 0}, {0, 0, 1}, {1, 1, 0}}};
    constexpr Scalar tol = 0.02;
    std::string issues;
    int off = 0, over = 0;
    for (std::size_t k = 0; k < names.size(); ++k) {
        const auto& group = schedule.getGroup(names[k], reportStepIdx);
        if (!group.isProductionGroup()) {
            continue;
        }
        const auto controls = group.productionControls(summary_state);
        const std::array<double, 4> targets{controls.oil_target, controls.water_target,
                                            controls.gas_target, controls.liquid_target};
        const auto decided = group_active_set_->groups.at(names[k]);
        for (int m = 0; m < 4; ++m) {
            if (!group.has_control(modes[m]) || !(targets[m] > 0.0)) {
                continue;
            }
            const Scalar t = static_cast<Scalar>(targets[m]);
            Scalar v = 0.0;
            for (int ph = 0; ph < 3; ++ph) {
                v += weights[m][ph] * rates[3 * k + ph];
            }
            if (decided == modes[m] && std::abs(v - t) > tol * t) {
                ++off;
                issues += fmt::format(" {} on {} at {:.6g}/{:.6g};", names[k],
                                      Group::ProductionCMode2String(modes[m]), v * unit::day, t * unit::day);
            } else if (decided != modes[m] && v > (Scalar{1} + tol) * t) {
                ++over;
                issues += fmt::format(" {} ({}) over {} at {:.6g}/{:.6g};", names[k],
                                      Group::ProductionCMode2String(decided),
                                      Group::ProductionCMode2String(modes[m]), v * unit::day, t * unit::day);
            }
        }
    }
    OpmLog::debug(fmt::format("NetworkCheck at report step {} (well state): {}", reportStepIdx,
                              issues.empty() ? std::string("consistent")
                                  : fmt::format("{} off target, {} over a limit:{}", off, over, issues)));
}

template<typename Scalar, typename IndexTraits>
bool
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
predictedWellState(const std::string& well,
                   std::vector<Scalar>& surface_rates,
                   Scalar& bhp) const
{
    const auto& pu = well_model_.phaseUsage();
    const std::array<int, 3> canon{IndexTraits::waterPhaseIdx, IndexTraits::oilPhaseIdx,
                                   IndexTraits::gasPhaseIdx};
    for (const auto& [root, tree] : last_production_solve_) {
        const auto it = tree.wells.find(well);
        if (it == tree.wells.end()) {
            continue;
        }
        // Only a well the solution has on its tubing: that is the one whose
        // state the thp it is given determines.
        const int w = tree.system ? tree.system->wellIndex(well) : -1;
        if (tree.bounded || w < 0 || tree.system->control(w) != NetworkSolve::ProductionSystem<Scalar>::Control::Thp) {
            return false;
        }
        const auto& [q, b] = it->second;
        if (!(b > Scalar{0}) || !(q[0] + q[1] + q[2] > Scalar{0})) {
            return false;
        }
        for (int ph = 0; ph < 3; ++ph) {
            const int a = pu.canonicalToActivePhaseIdx(canon[ph]);
            if (a >= 0 && a < static_cast<int>(surface_rates.size())) {
                surface_rates[a] = -q[ph];
            }
        }
        bhp = b;
        return true;
    }
    return false;
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
wellBackpressureThp(const std::string& well,
                    const std::vector<Scalar>& surface_rates,
                    const bool chain_only) const
{
    const auto ref_it = this->backpressure_ref_.find(well);
    if (this->backpressure_step_ < 0) {
        return std::nullopt;
    }
    // A well that is not open (a shut well under test) is not in the branch
    // rates: its reference is zero flow at its leaf.
    std::optional<BackpressureRef> closed_ref;
    if (ref_it == this->backpressure_ref_.end()) {
        const auto& schedule = well_model_.schedule();
        if (!schedule.hasWell(well, this->backpressure_step_)) {
            return std::nullopt;
        }
        const auto& w = schedule.getWell(well, this->backpressure_step_);
        if (!w.isProducer()) {
            return std::nullopt;
        }
        closed_ref = BackpressureRef{w.groupName(),
                                     static_cast<Scalar>(w.getEfficiencyFactor(/*network=*/true)), {}};
    }
    const auto& ref = closed_ref.has_value() ? *closed_ref : ref_it->second;
    const auto& network = well_model_.schedule()[this->backpressure_step_].network();
    if (!network.active() || !network.has_node(ref.node)) {
        return std::nullopt;
    }
    const auto& pressures = this->nodePressures(details::NetworkDomain::Production);
    const auto& branches = this->branchData(details::NetworkDomain::Production);
    const auto& invalid = this->invalidNodes(details::NetworkDomain::Production);

    // The well's rate change at its leaf, network-weighted, in the canonical
    // phase order of the pressure computation's inflow vectors.
    const auto& pu = well_model_.phaseUsage();
    const std::array<int, 3> canon{IndexTraits::waterPhaseIdx, IndexTraits::oilPhaseIdx,
                                   IndexTraits::gasPhaseIdx};
    std::vector<Scalar> delta(3, Scalar{0});
    for (int ph = 0; ph < 3; ++ph) {
        const int a = pu.canonicalToActivePhaseIdx(canon[ph]);
        const Scalar q = (a >= 0 && a < static_cast<int>(surface_rates.size()))
            ? std::max(-surface_rates[a], Scalar{0}) : Scalar{0};
        delta[canon[ph]] = ref.efficiency * (q - ref.rates[ph]);
    }

    // The chain from the leaf up to the uppermost node whose pressure is held:
    // a fixed-pressure node, or one a reservoir coupling master imposes.
    std::vector<std::string> chain{ref.node};
    while (true) {
        const auto& name = chain.back();
        if (invalid.count(name) > 0 || network.node(name).as_choke()) {
            return std::nullopt;     // no valid pressure, or set by the autochoke
        }
        if (network.node(name).terminal_pressure().has_value()
            || this->node_pressure_overrides_.count(name) > 0) {
            break;
        }
        const auto up = network.uptree_branch(name);
        if (!up) {
            return std::nullopt;
        }
        chain.push_back(up->uptree_node());
    }
    const auto top = pressures.find(chain.back());
    const auto leaf = pressures.find(ref.node);
    if (top == pressures.end() || leaf == pressures.end()) {
        return std::nullopt;
    }
    if (chain.size() == 1) {
        return leaf->second;         // the leaf itself is held
    }
    if (this->backpressure_group_aware_ && this->newton_solver_ && !chain_only) {
        if (const auto dp = this->solvedNetworkResponse_(well, ref.node, delta)) {
            return leaf->second + *dp;
        }
    }

    // Under a controlling group at its target, the group's other
    // group-controlled wells give up what this one adds, in the target's mode,
    // each in proportion to its own rate and at its own phase split.
    std::vector<std::array<Scalar, 3>> comp(chain.size(), std::array<Scalar, 3>{});   // IndexTraits order
    if (this->backpressure_group_aware_) {
        const auto& gc = this->groupCompensation_(well);
        if (gc.total > Scalar{0}) {
            Scalar added = 0.0;
            for (int ph = 0; ph < 3; ++ph) {
                added += gc.mode[ph] * delta[canon[ph]];
            }
            const Scalar f = std::clamp(added / gc.total, Scalar{-1}, Scalar{1});
            for (std::size_t k = 0; k < chain.size(); ++k) {
                const auto u = gc.under.find(chain[k]);
                if (u == gc.under.end()) {
                    continue;
                }
                for (int ph = 0; ph < 3; ++ph) {
                    comp[k][canon[ph]] = -f * u->second[ph];
                }
            }
        }
    }

    using Calc = NetworkVfpPressureCalculator<Scalar, IndexTraits, VFPProdProperties<Scalar>>;
    // The change reaches each branch scaled by the efficiencies of the nodes
    // below it, as the pressure computation accumulates inflows.
    std::vector<Scalar> scale(chain.size(), Scalar{1});
    for (std::size_t i = 1; i < chain.size(); ++i) {
        scale[i] = scale[i - 1] * network.node(chain[i - 1]).efficiency();
    }
    // The leaf pressure down the chain for the branch rates with the change
    // scaled by `factor`: 0 reproduces the evaluation as it was, 1 adds this
    // well's change. Only the difference is used: the stored node pressure
    // the well sees is the relaxed (damped or bracketed) one, not the one the
    // branch rates give, and the check is about this well's own effect.
    auto leafPressure = [&](const Scalar factor) -> std::optional<Scalar> {
    Scalar p = top->second;
    for (std::size_t k = chain.size() - 1; k-- > 0;) {
        const auto& name = chain[k];
        const auto branch = network.uptree_branch(name);
        const auto bd = branches.find(name);
        if (!branch || bd == branches.end()) {
            return std::nullopt;
        }
        if (!branch->vfp_table().has_value()) {
            continue;                // no pressure loss (9999)
        }
        std::vector<Scalar> rates(3, Scalar{0});
        rates[IndexTraits::oilPhaseIdx] = bd->second.oil_rate;
        rates[IndexTraits::waterPhaseIdx] = bd->second.water_rate;
        rates[IndexTraits::gasPhaseIdx] = bd->second.gas_rate;
        for (int i = 0; i < 3; ++i) {
            rates[i] = std::max(rates[i] + factor * scale[k] * (delta[i] + comp[k][i]), Scalar{0});
        }
        Calc::prepareRates(rates);
        const auto res = Calc::compute(*well_model_.getVFPProperties().getProd(), *branch->vfp_table(),
                                       rates, p, *branch, well_model_.schedule().getUnits());
        if (!res.valid) {
            return std::nullopt;
        }
        p = res.pressure;
    }
    return std::optional<Scalar>{p};
    };
    const auto with = leafPressure(Scalar{1});
    const auto without = leafPressure(Scalar{0});
    if (!with.has_value() || !without.has_value()) {
        return std::nullopt;
    }
    return leaf->second + (*with - *without);
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
solvedNetworkResponse_(const std::string& well,
                       const std::string& leaf,
                       const std::vector<Scalar>& delta) const
{
    using Sys = NetworkSolve::ProductionSystem<Scalar>;
    const std::array<int, 3> canon{IndexTraits::waterPhaseIdx, IndexTraits::oilPhaseIdx,
                                   IndexTraits::gasPhaseIdx};
    for (auto& [root, tree] : this->last_production_solve_) {
        if (!tree.system || tree.update != this->pressure_update_ || tree.state.empty()) {
            continue;
        }
        const auto at = std::find(tree.order.begin(), tree.order.end(), leaf);
        if (at == tree.order.end()) {
            continue;
        }
        const int n = static_cast<int>(at - tree.order.begin());
        if (n == 0) {
            return Scalar{0};        // the root's pressure is held
        }
        // A well the solve has flowing answers through its own rows: a source
        // at its node would be offset by its own tubing.
        const int w = tree.system->wellIndex(well);
        if (w >= 0 && tree.system->control(w) != Sys::Control::Shut) {
            return std::nullopt;
        }
        auto sens = tree.sensitivity.find(n);
        if (sens == tree.sensitivity.end()) {
            // One transposed solve gives the node's pressure response to a
            // source of each phase at the node: row pIdx(n) of J^-1.
            auto system = *tree.system;
            system.setVfpProperties(*well_model_.getVFPProperties().getProd());
            const auto J = system.jacobian(tree.state);
            const int size = system.size();
            NetworkSolve::DenseMatrix<Scalar> Jt(size);
            for (int i = 0; i < size; ++i) {
                for (int j = 0; j < size; ++j) {
                    Jt(i, j) = J(j, i);
                }
            }
            std::vector<Scalar> e(size, Scalar{0}), z;
            e[system.pIdx(n)] = Scalar{1};
            std::array<Scalar, 3> g;
            g.fill(std::numeric_limits<Scalar>::quiet_NaN());
            if (Jt.solve(e, z)) {
                for (int ph = 0; ph < Sys::NP; ++ph) {
                    // The balance rows are scaled by the rate scale; a source s
                    // enters them as -s / scale.
                    g[ph] = z[system.qIdx(n, ph)] / system.columnScale(system.qIdx(n, ph));
                }
            }
            sens = tree.sensitivity.emplace(n, g).first;
        }
        if (!std::isfinite(sens->second[0])) {
            return std::nullopt;
        }
        std::array<Scalar, 3> ds{};
        Scalar dp = 0.0;
        for (int ph = 0; ph < Sys::NP; ++ph) {
            ds[ph] = delta[canon[ph]];
            dp += sens->second[ph] * ds[ph];
        }
        if (std::abs(dp) > unit::barsa) {
            // Large enough for the linearisation to matter: solve once with the
            // source added, from the solution, and scale the linear response
            // to it for this well until the next pressure update.
            auto sc = tree.secant.find(well);
            if (sc == tree.secant.end()) {
                Scalar ratio = 1.0;
                auto system = *tree.system;
                system.setVfpProperties(*well_model_.getVFPProperties().getProd());
                auto src = system.nodeSource(n);
                for (int ph = 0; ph < Sys::NP; ++ph) {
                    src[ph] += ds[ph];
                }
                system.setNodeSource(n, src);
                std::vector<Scalar> guess(tree.order.size(), system.terminalPressure());
                for (std::size_t i = 0; i < tree.order.size(); ++i) {
                    if (const auto p = tree.pressures.find(tree.order[i]); p != tree.pressures.end()) {
                        guess[i] = p->second;
                    }
                }
                const auto r = NetworkSolve::solve(system, guess, this->solveParams(), NetworkSolve::FullStep{});
                Scalar nonlinear = std::numeric_limits<Scalar>::quiet_NaN();
                if (r.converged) {
                    nonlinear = r.node_pressure[n] - guess[n];
                    // Can change sign: gas added to a riser can lighten its column.
                    ratio = std::clamp(nonlinear / dp, Scalar{-10}, Scalar{10});
                }
                OpmLog::debug(fmt::format("Network: back-pressure of {} at {} from the solved network: "
                                          "linear {:.3f} bar, re-solved {:.3f} bar",
                                          well, leaf, dp / unit::barsa, nonlinear / unit::barsa));
                sc = tree.secant.emplace(well, ratio).first;
            }
            dp *= sc->second;
        }
        return dp;
    }
    return std::nullopt;
}

template<typename Scalar, typename IndexTraits>
const typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::GroupCompensation&
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
groupCompensation_(const std::string& well) const
{
    auto& gc = this->group_compensation_[well];
    if (gc.update == this->pressure_update_) {
        return gc;
    }
    gc = GroupCompensation{};
    gc.update = this->pressure_update_;
    const auto& schedule = well_model_.schedule();
    const int step = this->backpressure_step_;
    if (step < 0 || !schedule.hasWell(well, step)) {
        return gc;
    }
    const auto& gs = well_model_.groupState();
    auto parentOf = [&](const std::string& g) {
        return g == "FIELD" ? std::string{} : schedule.getGroup(g, step).parent();
    };
    // The nearest group up the tree that is held at a rate target.
    std::string ctrl;
    for (std::string g = schedule.getWell(well, step).groupName(); !g.empty(); g = parentOf(g)) {
        if (!gs.has_production_control(g)) {
            continue;
        }
        using M = Group::ProductionCMode;
        switch (gs.production_control(g)) {
        case M::ORAT: gc.mode = {0, 1, 0}; ctrl = g; break;
        case M::WRAT: gc.mode = {1, 0, 0}; ctrl = g; break;
        case M::GRAT: gc.mode = {0, 0, 1}; ctrl = g; break;
        case M::LRAT: gc.mode = {1, 1, 0}; ctrl = g; break;
        default: break;
        }
        if (!ctrl.empty()) {
            break;
        }
    }
    if (ctrl.empty()) {
        return gc;
    }
    const auto& network = schedule[step].network();
    auto isUnderCtrl = [&](std::string g) {
        for (; !g.empty(); g = parentOf(g)) {
            if (g == ctrl) {
                return true;
            }
        }
        return false;
    };
    for (const auto& [name, ref] : this->backpressure_ref_) {
        if (name == well || !ref.grup || !network.has_node(ref.node) || !isUnderCtrl(ref.node)) {
            continue;
        }
        std::array<Scalar, 3> q;
        Scalar m = 0.0;
        for (int ph = 0; ph < 3; ++ph) {
            q[ph] = ref.efficiency * ref.rates[ph];
            m += gc.mode[ph] * q[ph];
        }
        if (!(m > Scalar{0})) {
            continue;
        }
        gc.total += m;
        for (std::string node = ref.node;;) {
            auto& u = gc.under[node];
            for (int ph = 0; ph < 3; ++ph) {
                u[ph] += q[ph];
            }
            const auto up = network.uptree_branch(node);
            if (!up) {
                break;
            }
            node = up->uptree_node();
        }
    }
    OpmLog::debug(fmt::format("Network: back-pressure of {}: group {} at its target, the other "
                              "group-controlled wells under it give way ({:.4g} in the target's mode)",
                              well, ctrl, gc.total * 86400.0));
    return gc;
}

template<typename Scalar, typename IndexTraits>
std::optional<std::array<Scalar, 4>>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
gasLiftTrial(const std::string& well, const Scalar alq) const
{
    for (const auto& [root, tree] : last_production_solve_) {
        if (!tree.system) {
            continue;
        }
        const int w = tree.system->wellIndex(well);
        if (w < 0) {
            continue;
        }
        // A copy with the trial alq, solved from where the tree was.
        // The well keeps its limits here, so the network state the trial solves
        // is one the field could actually be in; the potential is then read off
        // at the node pressure that state gives. Freeing the well instead lets
        // it flow at a rate it is never allowed, which moves the node pressure
        // to somewhere it never sits and the optimiser then applies the limit on
        // top of a potential taken at the wrong pressure.
        auto trial = *tree.system;
        trial.setVfpProperties(*well_model_.getVFPProperties().getProd());
        trial.setWellAlq(w, alq);
        std::vector<Scalar> guess(tree.order.size(), Scalar{0});
        for (std::size_t n = 0; n < tree.order.size(); ++n) {
            if (const auto it = tree.pressures.find(tree.order[n]); it != tree.pressures.end()) {
                guess[n] = it->second;
            }
        }
        const auto result = NetworkSolve::solve(trial, guess, this->solveParams(), NetworkSolve::FullStep{});
        if (!result.converged) {
            // A failed trial falls back to the well-solve oracle silently, which
            // changes the optimiser's path without a trace; leave one.
            if (!this->network_dump_prefix_.empty()) {
                std::ofstream out(fmt::format("{}_trial_{}.txt", this->network_dump_prefix_,
                                              this->network_dumps_written_++));
                if (out) { NetworkSolve::write(trial, guess, out); }
            }
            OpmLog::debug(fmt::format("Network: gas lift trial for {} at alq {:.4g} did not converge; "
                                      "the well solve answers it", well, alq * 86400.0));
            return std::nullopt;
        }
        const int node = trial.wells()[w].node;
        const Scalar p_node = (node == 0) ? trial.terminalPressure() : result.node_pressure[node];
        const auto potential = trial.potentialAt(w, p_node);
        if (!potential.has_value()) {
            return std::nullopt;
        }
        return std::array<Scalar, 4>{(*potential)[0], (*potential)[1], (*potential)[2],
                                     (*potential)[3]};
    }
    return std::nullopt;
}

template<typename Scalar, typename IndexTraits>
std::optional<std::array<Scalar, 3>>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
gasLiftCoupling(const std::string& well, const Scalar alq, const Scalar new_alq,
                const std::array<Scalar, 3>& own_change) const
{
    using Sys = NetworkSolve::ProductionSystem<Scalar>;
    for (const auto& [root, tree] : last_production_solve_) {
        if (!tree.system) {
            continue;
        }
        const int w = tree.system->wellIndex(well);
        if (w < 0) {
            continue;
        }
        // A bounded step is not a solution; its Jacobian is not the response.
        // A tree an earlier pressure update solved is an earlier iteration's.
        if (tree.bounded || tree.update != this->pressure_update_
            || static_cast<int>(tree.state.size()) != tree.system->size()) {
            return std::nullopt;
        }
        auto& c = coupling_cache_[root];
        if (c.solve != tree.system.get() || c.update != tree.update) {
            c = CouplingCache{};
            c.solve = tree.system.get();
            c.update = tree.update;
            // The solved system keeps the controls it ended on, which the
            // Jacobian at its state needs: no finish() here.
            c.system = std::make_shared<Sys>(*tree.system);
            c.system->setVfpProperties(*well_model_.getVFPProperties().getProd());
            c.system->setAnalyticJacobian(true);
            c.jacobian = c.system->jacobian(tree.state);
        }
        // The tables can be rebuilt between calls; never keep a stale pointer.
        c.system->setVfpProperties(*well_model_.getVFPProperties().getProd());
        const auto& sys = *c.system;
        const auto& J = *c.jacobian;
        const int n = sys.size();
        const Scalar eff = sys.wells()[w].efficiency;
        if (!(eff > Scalar{0})) {
            return std::nullopt;
        }
        const std::array<int, 4> idx{sys.qwIdx(w, 0), sys.qwIdx(w, 1), sys.qwIdx(w, 2), sys.bhpIdx(w)};
        const auto own = [&](const int k) { return std::find(idx.begin(), idx.end(), k) != idx.end(); };

        auto it = c.lambda.find(w);
        if (it == c.lambda.end()) {
            // The well's rates are prescribed -- the well model's answer -- so
            // its rows are unit rows; what responds is the rest of the tree.
            // The functional is the other wells' production plus the well's
            // own change at its new node pressure, -J_ww^-1 J_w,rest dx_rest.
            NetworkSolve::DenseMatrix<Scalar> JT(n);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    JT(i, j) = own(j) ? Scalar(i == j) : J(j, i);
                }
            }
            NetworkSolve::DenseMatrix<Scalar> Jw(4);
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    Jw(a, b) = J(idx[a], idx[b]);
                }
            }
            std::array<std::vector<Scalar>, 3> g;
            for (auto& v : g) {
                v.assign(n, Scalar{0});
            }
            bool ok = true;
            for (int k = 0; k < n && ok; ++k) {
                if (own(k)) {
                    continue;
                }
                std::vector<Scalar> col(4), z;
                bool any = false;
                for (int a = 0; a < 4; ++a) {
                    col[a] = J(idx[a], k);
                    any = any || col[a] != Scalar{0};
                }
                if (any && (ok = Jw.solve(col, z))) {
                    for (int ph = 0; ph < 3; ++ph) {
                        g[ph][k] -= eff * z[ph];
                    }
                }
            }
            std::array<std::vector<Scalar>, 3> lam;
            for (int ph = 0; ph < 3 && ok; ++ph) {
                for (int j = 0; j < sys.numWells(); ++j) {
                    if (j != w) {
                        g[ph][sys.qwIdx(j, ph)] += sys.wells()[j].efficiency;
                    }
                }
                ok = JT.solve(g[ph], lam[ph]);
            }
            if (!ok) {
                lam = {};
            }
            it = c.lambda.emplace(w, std::move(lam)).first;
        }
        const auto& lam = it->second;
        if (lam[0].empty()) {
            return std::nullopt;
        }
        // The residual change: the prescribed rates, and the lift gas the
        // well's node adds.
        std::vector<std::pair<int, Scalar>> dF;
        for (int ph = 0; ph < 3; ++ph) {
            dF.emplace_back(idx[ph], -own_change[ph]);
        }
        for (const auto& [row, d] : sys.alqResidualChange(tree.state, w, new_alq)) {
            if (!own(row)) { dF.emplace_back(row, d); }
        }
        for (const auto& [row, d] : sys.alqResidualChange(tree.state, w, alq)) {
            if (!own(row)) { dF.emplace_back(row, -d); }
        }
        std::array<Scalar, 3> coupling{};
        for (const auto& [row, d] : dF) {
            for (int ph = 0; ph < 3; ++ph) {
                coupling[ph] -= lam[ph][row] * d;
            }
        }
        for (auto& v : coupling) {
            v /= eff;
        }
        static const bool trace = std::getenv("OPM_GLIFT_TRACE") != nullptr;
        if (trace) {
            constexpr Scalar day = 86400.0;
            OpmLog::debug(fmt::format("Network: gas lift coupling of {} from alq {:.6g} to {:.6g}: "
                                      "oil {:+.4g} gas {:+.4g} for own oil {:+.4g} gas {:+.4g}",
                                      well, alq * day, new_alq * day, coupling[1] * day,
                                      coupling[2] * day, own_change[1] * day, own_change[2] * day));
        }
        return coupling;
    }
    return std::nullopt;
}

template<typename Scalar, typename IndexTraits>
std::optional<typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::GasLiftDecision>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
optimizeGasLift(const int reportStepIdx) const
{
    OPM_TIMEFUNCTION();
    using Sys = NetworkSolve::ProductionSystem<Scalar>;
    constexpr Scalar day = 86400.0;
    const auto& schedule = well_model_.schedule();
    const auto& glo = schedule.glo(reportStepIdx);
    const auto& names = schedule.wellNames(reportStepIdx);
    const auto& pu = well_model_.phaseUsage();
    const std::array<int, 3> pos{pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx),
                                 pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx),
                                 pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)};

    // Per producer, from the rank that owns it: open, lift gas, water, oil and
    // gas (production positive), efficiency.
    constexpr int kEntries = 6;
    std::map<std::string, std::size_t> slot;
    for (std::size_t k = 0; k < names.size(); ++k) {
        slot[names[k]] = k;
    }
    std::vector<Scalar> shared(kEntries * names.size(), Scalar{0});
    for (const auto& well : well_model_.genericWells()) {
        const auto it = slot.find(well->name());
        if (it == slot.end() || !well->isProducer() || !well->parallelWellInfo().isOwner()) {
            continue;
        }
        const auto& ws = well_model_.wellState()[well->indexOfWell()];
        Scalar* e = &shared[kEntries * it->second];
        e[0] = ws.status == WellStatus::OPEN ? Scalar{1} : Scalar{0};
        e[1] = ws.alq_state.get();
        for (int ph = 0; ph < 3; ++ph) {
            e[2 + ph] = pos[ph] >= 0 ? std::max(-ws.surface_rates[pos[ph]], Scalar{0}) : Scalar{0};
        }
        e[5] = static_cast<Scalar>(well->wellEcl().getEfficiencyFactor()) * ws.efficiency_scaling_factor;
    }
    well_model_.comm().sum(shared.data(), shared.size());
    const auto open = [&](const std::size_t k) { return shared[kEntries * k] > Scalar{0}; };

    // The trees the last pressure update solved, and the optimised open
    // producers under each. One that hangs off none of them hands the call over.
    std::map<std::string, std::string> root_of;
    for (const auto& [root, tree] : last_production_solve_) {
        if (!tree.system || tree.update != this->pressure_update_) {
            continue;
        }
        for (const auto& node : tree.order) {
            root_of[node] = root;
        }
    }
    std::map<std::string, std::vector<std::string>> optimised;
    for (std::size_t k = 0; k < names.size(); ++k) {
        const auto& name = names[k];
        if (!glo.has_well(name) || !glo.well(name).use_glo() || !open(k)) {
            continue;
        }
        const auto& well = schedule.getWell(name, reportStepIdx);
        if (!well.isProducer() || !well.predictionMode()) {
            continue;
        }
        const auto it = root_of.find(well.groupName());
        if (it == root_of.end()) {
            OpmLog::debug(fmt::format("Network gas lift at report step {}: {} is in no tree the last "
                                      "pressure update solved; the well model's optimiser takes the call",
                                      reportStepIdx, name));
            return std::nullopt;
        }
        optimised[it->second].push_back(name);
    }

    const auto under = [&](std::string g, const std::string& group) {
        while (true) {
            if (g == group) {
                return true;
            }
            if (g == "FIELD" || !schedule.hasGroup(g, reportStepIdx)) {
                return false;
            }
            g = schedule.getGroup(g, reportStepIdx).parent();
        }
    };
    const auto& props = *well_model_.getVFPProperties().getProd();
    GasLiftDecision decision;
    for (const auto& [root, wells] : optimised) {
        const auto& tree = last_production_solve_.at(root);
        Sys system = *tree.system;
        for (const auto& w : tree.idle_glo) {
            system.addWell(w);
        }
        system.setVfpProperties(props);
        const int nw = system.numWells();
        NetworkSolve::GasLiftSettings<Scalar> settings;
        settings.eco_gradient = static_cast<Scalar>(glo.min_eco_gradient());
        settings.oil_weight.assign(nw, Scalar{1});
        settings.gas_weight.assign(nw, Scalar{0});
        std::vector<NetworkSolve::GasLiftWell<Scalar>> lifted;
        for (int w = 0; w < nw; ++w) {
            const auto& name = system.wells()[w].name;
            if (!glo.has_well(name)) {
                continue;
            }
            const auto& gw = glo.well(name);
            settings.oil_weight[w] = gw.weight_factor() > 0.0 ? static_cast<Scalar>(gw.weight_factor()) : Scalar{1};
            settings.gas_weight[w] = static_cast<Scalar>(gw.inc_weight_factor());
            if (std::find(wells.begin(), wells.end(), name) == wells.end()) {
                continue;
            }
            NetworkSolve::GasLiftWell<Scalar> l;
            l.well = w;
            l.increment = static_cast<Scalar>(glo.gaslift_increment());
            const int table = system.wells()[w].vfp_table;
            l.max_alq = gw.max_rate().has_value() ? static_cast<Scalar>(*gw.max_rate())
                      : table > 0 ? static_cast<Scalar>(props.getTable(table).getALQAxis().back())
                                  : Scalar{0};
            l.min_alq = std::max(static_cast<Scalar>(gw.min_rate()), Scalar{0});
            l.keep_flowing = gw.min_rate() < 0.0;
            if (l.min_alq >= l.max_alq) {
                l.min_alq = 0.0;
            }
            if (l.increment > Scalar{0} && l.max_alq > Scalar{0}) {
                lifted.push_back(l);
            }
        }
        if (lifted.empty()) {
            continue;
        }

        std::vector<NetworkSolve::GasLiftGroup<Scalar>> groups;
        for (const auto& gname : schedule.groupNames(reportStepIdx)) {
            if (!glo.has_group(gname)) {
                continue;
            }
            const auto& gg = glo.group(gname);
            if (!gg.max_lift_gas().has_value() && !gg.max_total_gas().has_value()) {
                continue;
            }
            NetworkSolve::GasLiftGroup<Scalar> g;
            g.name = gname;
            g.max_lift = gg.max_lift_gas().has_value() ? static_cast<Scalar>(*gg.max_lift_gas()) : Scalar{-1};
            g.max_total_gas = gg.max_total_gas().has_value() ? static_cast<Scalar>(*gg.max_total_gas()) : Scalar{-1};
            for (int w = 0; w < nw; ++w) {
                if (under(schedule.getWell(system.wells()[w].name, reportStepIdx).groupName(), gname)) {
                    g.wells.push_back(w);
                }
            }
            if (g.wells.empty()) {
                continue;
            }
            // Producers under it outside this solve, at the lift gas decided
            // for them earlier in this call if they are in another tree.
            for (std::size_t k = 0; k < names.size(); ++k) {
                if (!open(k) || system.wellIndex(names[k]) >= 0) {
                    continue;
                }
                const auto& well = schedule.getWell(names[k], reportStepIdx);
                if (!well.isProducer() || !under(well.groupName(), gname)) {
                    continue;
                }
                const Scalar* e = &shared[kEntries * k];
                const auto d = decision.alq.find(names[k]);
                g.outside_lift += e[5] * (d != decision.alq.end() ? d->second : e[1]);
                g.outside_gas += e[5] * e[4];
            }
            // Satellite production under it, with its lift gas (GSATPROD item 6).
            for (const auto& sname : schedule.groupNames(reportStepIdx)) {
                if (!schedule.getGroup(sname, reportStepIdx).hasSatelliteProduction() || !under(sname, gname)) {
                    continue;
                }
                using Rate = GSatProd::Rate;
                const auto sat = schedule[reportStepIdx].satelliteProduction(sname)
                    .getRates(well_model_.summaryState());
                g.outside_lift += static_cast<Scalar>(sat[Rate::GLift]);
                g.outside_gas += static_cast<Scalar>(sat[Rate::Gas]);
            }
            groups.push_back(std::move(g));
        }

        // The production groups above the wells, parents first, with their
        // rate targets and what producers outside the solve and satellites
        // put into them.
        std::map<std::string, int> limit_index;
        auto& limits = settings.rate_limits;
        std::function<int(const std::string&)> addLimit = [&](const std::string& gname) -> int {
            if (const auto it = limit_index.find(gname); it != limit_index.end()) {
                return it->second;
            }
            const auto& group = schedule.getGroup(gname, reportStepIdx);
            const int parent = gname == "FIELD" ? -1 : addLimit(group.parent());
            NetworkSolve::GasLiftRateLimit<Scalar> l;
            l.parent = parent;
            l.efficiency = static_cast<Scalar>(group.getGroupEfficiencyFactor());
            if (group.isProductionGroup()) {
                const auto controls = group.productionControls(well_model_.summaryState());
                const std::array<std::pair<Group::ProductionCMode, double>, 4> modes{{
                    {Group::ProductionCMode::ORAT, controls.oil_target},
                    {Group::ProductionCMode::WRAT, controls.water_target},
                    {Group::ProductionCMode::GRAT, controls.gas_target},
                    {Group::ProductionCMode::LRAT, controls.liquid_target}}};
                for (int m = 0; m < 4; ++m) {
                    if (group.has_control(modes[m].first) && modes[m].second > 0.0) {
                        l.target[m] = static_cast<Scalar>(modes[m].second);
                    }
                }
            }
            const int k = static_cast<int>(limits.size());
            limit_index[gname] = k;
            limits.push_back(std::move(l));
            return k;
        };
        for (int w = 0; w < nw; ++w) {
            const int k = addLimit(schedule.getWell(system.wells()[w].name, reportStepIdx).groupName());
            limits[k].wells.push_back(w);
        }
        const auto addOther = [&](const std::string& from, Scalar f, const std::array<Scalar, 3>& q) {
            for (std::string h = from; schedule.hasGroup(h, reportStepIdx);) {
                if (const auto it = limit_index.find(h); it != limit_index.end()) {
                    for (int ph = 0; ph < 3; ++ph) {
                        limits[it->second].other[ph] += f * q[ph];
                    }
                    return;
                }
                if (h == "FIELD") {
                    return;
                }
                const auto& hg = schedule.getGroup(h, reportStepIdx);
                f *= static_cast<Scalar>(hg.getGroupEfficiencyFactor());
                h = hg.parent();
            }
        };
        for (std::size_t k = 0; k < names.size(); ++k) {
            if (!open(k) || system.wellIndex(names[k]) >= 0) {
                continue;
            }
            const auto& well = schedule.getWell(names[k], reportStepIdx);
            if (well.isProducer()) {
                const Scalar* e = &shared[kEntries * k];
                addOther(well.groupName(), e[5], {e[2], e[3], e[4]});
            }
        }
        for (const auto& gname : schedule.groupNames(reportStepIdx)) {
            if (schedule.getGroup(gname, reportStepIdx).hasSatelliteProduction()) {
                using Rate = GSatProd::Rate;
                const auto sat = schedule[reportStepIdx].satelliteProduction(gname)
                    .getRates(well_model_.summaryState());
                addOther(gname, Scalar{1}, {static_cast<Scalar>(sat[Rate::Water]),
                                            static_cast<Scalar>(sat[Rate::Oil]),
                                            static_cast<Scalar>(sat[Rate::Gas])});
            }
        }

        std::vector<Scalar> guess(tree.order.size(), Scalar{0});
        for (std::size_t n = 0; n < tree.order.size(); ++n) {
            if (const auto it = tree.pressures.find(tree.order[n]); it != tree.pressures.end()) {
                guess[n] = it->second;
            }
        }
        std::vector<std::pair<std::string, Scalar>> before;
        for (const auto& l : lifted) {
            before.emplace_back(system.wells()[l.well].name, system.wells()[l.well].alq);
        }
        static const bool dump_glo = std::getenv("OPM_GLIFT_DUMP") != nullptr;
        if (dump_glo && !this->network_dump_prefix_.empty()) {
            std::ofstream out(fmt::format("{}_glo_{}.txt", this->network_dump_prefix_,
                                          this->network_dumps_written_++));
            if (out) { NetworkSolve::write(system, guess, out); }
        }
        Dune::Timer timer;
        timer.start();
        const auto outcome = NetworkSolve::optimizeGasLift(std::move(system), guess, this->solveParams(),
                                                           lifted, groups, settings);
        this->newton_solves_ += outcome.solves;
        if (!outcome.solved) {
            OpmLog::debug(fmt::format("Network gas lift under {} at report step {}: the solve it starts "
                                      "from does not converge; the well model's optimiser takes the call",
                                      root, reportStepIdx));
            return std::nullopt;
        }
        std::string changed;
        for (std::size_t i = 0; i < lifted.size(); ++i) {
            const auto& [name, alq] = before[i];
            decision.alq[name] = outcome.alq[i];
            if (outcome.alq[i] != alq) {
                decision.potential[name] = outcome.potential[i];
                changed += fmt::format(" {} {:.6g}->{:.6g}", name, alq * day, outcome.alq[i] * day);
            }
        }
        OpmLog::debug(fmt::format("Network gas lift under {} at report step {}: value {:.6g} -> {:.6g}, "
                                  "weighted oil {:.6g} -> {:.6g}, lift gas {:.6g} -> {:.6g} sm3/d; {} moves, "
                                  "{} undone, {} solves, {} trials, {:.3f} s; changed:{}; moves:{}",
                                  root, reportStepIdx, outcome.value_before * day, outcome.value_after * day,
                                  outcome.oil_before * day, outcome.oil_after * day,
                                  outcome.lift_before * day, outcome.lift_after * day, outcome.moves,
                                  outcome.undone, outcome.solves, outcome.trials, timer.stop(),
                                  changed.empty() ? std::string(" none") : changed, outcome.log));
    }
    return decision;
}

template<typename Scalar, typename IndexTraits>
Scalar
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updatePressures(const int reportStepIdx,
                const Scalar damping_factor,
                const Scalar upper_update_bound,
                const bool use_secant,
                const bool secant_for_production)
{
    OPM_TIMEFUNCTION();
    this->newton_trees_attempted_ = 0;
    this->newton_trees_solved_ = 0;
    this->newton_bounded_nodes_.clear();
    for (auto& invalid_nodes : this->domain_invalid_nodes_) {
        invalid_nodes.clear();
    }
    this->invalid_nodes_report_step_ = -1;

    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return 0.0;
    }

    this->syncProductionDomainState_();
    const auto previous_node_pressures = this->domain_node_pressures_;

    // The rates the production branch data below are computed with, for the
    // back-pressure a single well's rate change puts on its node.
    this->backpressure_ref_.clear();
    this->backpressure_step_ = reportStepIdx;
    ++this->pressure_update_;
    {
        const auto& pu = well_model_.phaseUsage();
        const std::array<int, 3> canon{IndexTraits::waterPhaseIdx, IndexTraits::oilPhaseIdx,
                                       IndexTraits::gasPhaseIdx};
        const auto& prod_network = well_model_.schedule()[reportStepIdx].network();
        for (const auto& well : well_model_.genericWells()) {
            if (!well->isProducer() || !prod_network.has_node(well->wellEcl().groupName())) {
                continue;
            }
            const auto& ws = well_model_.wellState()[well->indexOfWell()];
            BackpressureRef ref{well->wellEcl().groupName(),
                                static_cast<Scalar>(well->wellEcl().getEfficiencyFactor(/*network=*/true))
                                    * ws.efficiency_scaling_factor,
                                {}, ws.production_cmode == Well::ProducerCMode::GRUP};
            for (int ph = 0; ph < 3; ++ph) {
                const int a = pu.canonicalToActivePhaseIdx(canon[ph]);
                ref.rates[ph] = (a >= 0) ? std::max(-ws.surface_rates[a], Scalar{0}) : Scalar{0};
            }
            this->backpressure_ref_.emplace(well->name(), std::move(ref));
        }
        if (this->backpressure_group_aware_) {
            // The group compensation must be the same on every rank, so every
            // rank needs every well's reference, not only its own wells'. Rates
            // and efficiencies are non-negative and equal on the ranks that
            // share a well: the max gathers them.
            const auto& schedule = well_model_.schedule();
            std::vector<std::string> names;
            for (const auto& name : schedule.wellNames(reportStepIdx)) {
                const auto& w = schedule.getWell(name, reportStepIdx);
                if (w.isProducer() && prod_network.has_node(w.groupName())) {
                    names.push_back(name);
                }
            }
            constexpr int k = 5;
            std::vector<Scalar> buf(k * names.size(), Scalar{0});
            for (std::size_t i = 0; i < names.size(); ++i) {
                const auto it = this->backpressure_ref_.find(names[i]);
                if (it != this->backpressure_ref_.end()) {
                    buf[k * i] = it->second.efficiency;
                    for (int ph = 0; ph < 3; ++ph) {
                        buf[k * i + 1 + ph] = it->second.rates[ph];
                    }
                    buf[k * i + 4] = it->second.grup ? Scalar{1} : Scalar{0};
                }
            }
            well_model_.comm().max(buf.data(), buf.size());
            for (std::size_t i = 0; i < names.size(); ++i) {
                if (!(buf[k * i] > Scalar{0})) {
                    continue;
                }
                const auto& w = schedule.getWell(names[i], reportStepIdx);
                BackpressureRef ref{w.groupName(), buf[k * i], {buf[k * i + 1], buf[k * i + 2], buf[k * i + 3]},
                                    buf[k * i + 4] > Scalar{0}};
                this->backpressure_ref_.insert_or_assign(names[i], std::move(ref));
            }
        }
    }

    // Per domain and leaf: the lowest wellhead pressure of the wells that are open,
    // flowing and not on THP control. The leaf rate does not depend on the node
    // pressure above it (see NodePressureUpdater::next).
    std::array<std::map<std::string, Scalar>, details::domainIndex(details::NetworkDomain::Count)> plateau_floor;
    for (const auto& well : well_model_.genericWells()) {
        const auto domain = details::domainForWell(*well);
        if (!domain.has_value() || !well->wellEcl().predictionMode()) {
            continue;
        }
        const auto& ws = well_model_.wellState()[well->indexOfWell()];
        const bool on_thp = well->isProducer() ? ws.production_cmode == Well::ProducerCMode::THP
                                               : ws.injection_cmode == Well::InjectorCMode::THP;
        const bool flowing = ws.status == WellStatus::OPEN
            && std::any_of(ws.surface_rates.begin(), ws.surface_rates.end(),
                           [](const Scalar q) { return q != Scalar{0}; });
        if (on_thp || !flowing || ws.thp <= 0.0) {
            continue;
        }
        auto& floors = plateau_floor[details::domainIndex(*domain)];
        auto [it, inserted] = floors.try_emplace(well->wellEcl().groupName(), ws.thp);
        if (!inserted) {
            it->second = std::min(it->second, ws.thp);
        }
    }
    // Over every rank's wells: a node's pressure must come out the same on all of them.
    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        auto& floors = plateau_floor[details::domainIndex(network.domain)];
        const auto& names = network.network.get().node_names();
        std::vector<Scalar> buf(names.size(), std::numeric_limits<Scalar>::max());
        for (std::size_t n = 0; n < names.size(); ++n) {
            if (const auto f = floors.find(names[n]); f != floors.end()) {
                buf[n] = f->second;
            }
        }
        well_model_.comm().min(buf.data(), static_cast<int>(buf.size()));
        floors.clear();
        for (std::size_t n = 0; n < names.size(); ++n) {
            if (buf[n] < std::numeric_limits<Scalar>::max()) {
                floors[names[n]] = buf[n];
            }
        }
    }

    // Nodes a simultaneous solve has placed this pass, per domain; the update
    // below treats them differently.
    std::array<std::set<std::string>, details::domainIndex(details::NetworkDomain::Count)> solved_nodes;
    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        NetworkPressures result;
        if (network.domain == details::NetworkDomain::Production) {
            if (this->newton_solver_ && this->network_autochoke_) {
                // The relaxed evaluation below reads a choke node's pressure
                // from the group state. Until a solve has placed the choke,
                // give it the upstream pressure -- an open valve -- from the
                // last pass, or the terminal pressure on the very first.
                const auto& net = network.network.get();
                const auto& previous = this->nodePressures(details::NetworkDomain::Production);
                for (const auto& name : net.node_names()) {
                    if (!net.node(name).as_choke()) {
                        continue;
                    }
                    auto& gs = well_model_.groupState();
                    if (gs.is_autochoke_group(name) && gs.well_group_thp(name) > Scalar{0}) {
                        continue;
                    }
                    Scalar p_up = 0.0;
                    std::string at = name;
                    while (true) {
                        const auto up = net.uptree_branch(at);
                        if (!up) {
                            p_up = net.node(at).terminal_pressure().value_or(Scalar{0});
                            break;
                        }
                        at = (*up).uptree_node();
                        if (const auto it = previous.find(at); it != previous.end() && it->second > 0) {
                            p_up = it->second;
                            break;
                        }
                    }
                    gs.update_well_group_thp(name, p_up);
                }
            }
            result = this->computePressures(network.network.get(),
                                            *well_model_.getVFPProperties().getProd(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
            if (this->newton_solver_) {
                // A network with several roots is a forest of independent trees
                // -- every node has one parent, so they share nothing. Solve
                // each and keep the relaxed answer for any that does not.
                for (const auto& tree : network.network.get().roots()) {
                    ++this->newton_trees_attempted_;
                    if (auto solved = this->newtonProductionNodePressures(
                            network.network.get(), reportStepIdx, tree.get())) {
                        ++this->newton_trees_solved_;
                        for (const auto& [name, pressure] : *solved) {
                            result.node_pressures[name] = pressure;
                            result.invalid_nodes.erase(name);
                            solved_nodes[details::domainIndex(network.domain)].insert(name);
                            // A choke node's pressure is the group thp. Hand it
                            // to the group state, where the relaxed evaluation
                            // and the wells' dynamic thp limits read it from.
                            if (this->network_autochoke_
                                && network.network.get().node(name).as_choke()) {
                                well_model_.groupState().update_well_group_thp(name, pressure);
                            }
                        }
                    }
                }
            }
        } else {
            result = this->computePressures(network.network.get(),
                                            *well_model_.getVFPProperties().getInj(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
            if (this->newton_solver_) {
                // Solved simultaneously, the node pressures are already the fixed
                // point, so the relaxation below sees no imbalance and stops. The
                // branch data from the evaluation above is kept for the output.
                // Several roots means a forest of independent trees; solve each.
                for (const auto& tree : network.network.get().roots()) {
                    ++this->newton_trees_attempted_;
                    if (auto solved = this->newtonInjectionNodePressures(
                            network.network.get(),
                            network.domain == details::NetworkDomain::InjectionGas ? Phase::GAS : Phase::WATER,
                            reportStepIdx, tree.get())) {
                        ++this->newton_trees_solved_;
                        for (const auto& [name, pressure] : *solved) {
                            result.node_pressures[name] = pressure;
                            result.invalid_nodes.erase(name);
                            solved_nodes[details::domainIndex(network.domain)].insert(name);
                        }
                    }
                }
            }
        }
        this->nodePressures(network.domain) = std::move(result.node_pressures);
        this->branchData(network.domain) = std::move(result.branch_data);
        this->invalidNodes(network.domain) = std::move(result.invalid_nodes);
    }
    this->syncLegacyProductionState_();

    // here, the network imbalance is the difference between the previous nodal pressure and the new nodal pressure
    Scalar network_imbalance = 0.;
    if (!this->active()) {
        return network_imbalance;
    }

    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        auto& domain_pressures = this->nodePressures(network.domain);
        const auto& invalid = this->invalidNodes(network.domain);
        const auto& previous_domain_pressures = previous_node_pressures[details::domainIndex(network.domain)];

        if (!invalid.empty()) {
            // The VFP tables gave no pressure for these nodes (rate/pressure outside what
            // the tables can deliver).
            if (this->invalid_nodes_report_step_ != reportStepIdx) {
                this->invalid_nodes_report_step_ = reportStepIdx;
                OpmLog::warning(fmt::format("Network: no VFP solution for node(s) {} at report step {}; "
                                            "treating them as too high.",
                                            fmt::join(invalid, ", "), reportStepIdx + 1));
            }
        }

        if (!previous_domain_pressures.empty()) {
            auto& updaters = this->pressure_updaters_[details::domainIndex(network.domain)];
            for (auto& [name, computed_pressure]: domain_pressures) {
                if (network.domain == details::NetworkDomain::Production
                    && this->node_pressure_overrides_.count(name) > 0) {
                    // Imposed by a reservoir coupling master: neither damped nor part of
                    // the imbalance, which only measures this network's own iteration.  It
                    // is already at the imposed value, see setNodePressureOverrides(), so
                    // what is computed from it before this update is not stale.
                    continue;
                }
                if (network.domain == details::NetworkDomain::Production
                    && this->holdDyingNode_(name, computed_pressure, reportStepIdx)) {
                    // Not part of the imbalance: its wells either come back at
                    // the held pressure or stay stopped for the rest of the step.
                    this->invalidNodes(network.domain).erase(name);
                    continue;
                }
                if (previous_domain_pressures.count(name) <= 0) {
                    if (std::abs(computed_pressure) > network_imbalance) {
                        network_imbalance = std::abs(computed_pressure);
                    }
                    continue;
                }

                // pressure is what the wells were last solved with, computed_pressure what
                // the network gives for the resulting rates.
                const auto pressure = previous_domain_pressures.at(name);
                const bool valid = invalid.count(name) == 0;
                // A node a simultaneous solve has placed is at its fixed point,
                // and the wells get its pressure at once. The bounded step was
                // needed while the system and the well model disagreed on gas
                // wells' inflow; with negligible phases dropped from the inflow
                // they agree to 0.02%.
                const bool solved_here = solved_nodes[details::domainIndex(network.domain)].count(name) > 0;
                const bool secant_here = use_secant
                    && (secant_for_production || solved_here
                        || network.domain != details::NetworkDomain::Production);
                if (solved_here && valid
                    && this->newton_bounded_nodes_.count(name) == 0
                    && network.domain == details::NetworkDomain::Production) {
                    // The simultaneous solve has placed this node, consistently
                    // with the wells' inflow and tubing: give the wells its
                    // pressure at once. Injection networks keep the bounded
                    // step their bracketing update was tuned on.
                    network_imbalance = std::max(network_imbalance, std::abs(computed_pressure - pressure));
                } else if (secant_here) {
                    auto& updater = updaters[name];
                    const auto& floors = plateau_floor[details::domainIndex(network.domain)];
                    std::optional<Scalar> floor;
                    if (const auto f = floors.find(name); f != floors.end()) {
                        floor = f->second;
                    }
                    computed_pressure = updater.next(pressure, computed_pressure, valid,
                                                     damping_factor, upper_update_bound, floor);
                    // The residual is amplified by the well response; judge convergence on
                    // the remaining pressure uncertainty instead.
                    network_imbalance = std::max(network_imbalance, updater.error());
                } else if (!valid) {
                    // Keep the previous value; report as unbalanced so the wells get another
                    // chance to move into range.
                    network_imbalance = std::max(network_imbalance, upper_update_bound);
                    computed_pressure = pressure;
                } else {
                    network_imbalance = std::max(network_imbalance, std::abs(computed_pressure - pressure));
                    // We dampen the nodal pressure change during one iteration since our nodal pressure calculation
                    // is somewhat explicit. There is a relative dampening factor applied to the update value, and also
                    // the maximum update is limited (to 5 bar by default, can be changed with --network-max-pressure-update-in-bars).
                    computed_pressure = NodePressureUpdater<Scalar>::damped(pressure, computed_pressure - pressure,
                                                                            damping_factor, upper_update_bound);
                }
            }
            continue;
        }

        for (const auto& [name, pressure]: domain_pressures) {
            if (std::abs(pressure) > network_imbalance) {
                network_imbalance = std::abs(pressure);
            }
        }
    }
    // Every rank takes rank 0's node pressures: the ranks of a distributed well
    // must get the same THP limit, whatever rank-local input reached the update.
    if (const auto& comm = well_model_.comm(); comm.size() > 1) {
        constexpr Scalar missing = std::numeric_limits<Scalar>::max();
        Scalar spread = 0.0;
        std::string where;
        for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
            auto& pressures = this->nodePressures(network.domain);
            auto& invalid = this->invalidNodes(network.domain);
            const auto& names = network.network.get().node_names();
            std::vector<Scalar> buf(2 * names.size(), missing);
            for (std::size_t n = 0; n < names.size(); ++n) {
                if (const auto it = pressures.find(names[n]); it != pressures.end()) {
                    buf[2 * n] = it->second;
                }
                buf[2 * n + 1] = invalid.count(names[n]) > 0 ? Scalar{1} : Scalar{0};
            }
            const auto mine = buf;
            comm.broadcast(buf.data(), static_cast<int>(buf.size()), 0);
            for (std::size_t n = 0; n < names.size(); ++n) {
                const Scalar diff = (buf[2 * n] == missing) != (mine[2 * n] == missing)
                    ? missing : std::abs(buf[2 * n] - mine[2 * n]);
                if (diff > spread) {
                    spread = diff;
                    where = names[n];
                }
                if (buf[2 * n] == missing) {
                    pressures.erase(names[n]);
                } else {
                    pressures[names[n]] = buf[2 * n];
                }
                if (buf[2 * n + 1] > Scalar{0}) {
                    invalid.insert(names[n]);
                } else {
                    invalid.erase(names[n]);
                }
            }
        }
        if (spread > Scalar{0}) {
            std::cerr << fmt::format("NETWORK RANK CHECK report step {} rank {}: node {} pressure differs from "
                                     "rank 0's by {:.6g} bar; rank 0's is used\n",
                                     reportStepIdx, comm.rank(), where,
                                     spread == missing ? spread : spread / unit::barsa)
                      << std::flush;
        }
    }

    // The relaxed update above moves the stored node pressures after
    // computePressures() derived the branch data, so a branch below a node the
    // simultaneous solve placed reports a drop belonging to pressures the node no
    // longer has. Recompute those. Nodes the solve did not place are left alone:
    // the same drift exists there and on the default path, and correcting it would
    // change GPRB on every network deck.
    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        refreshBranchPressureDrops(network.network.get(),
                                   solved_nodes[details::domainIndex(network.domain)],
                                   this->nodePressures(network.domain),
                                   this->branchData(network.domain));
    }
    this->syncLegacyProductionState_();

    for (auto& well : well_model_.genericWells()) {
        if (!well->wellEcl().predictionMode()) {
            continue;
        }
        const auto domain = details::domainForWell(*well);
        if (!domain.has_value()) {
            continue;
        }
        // The network cannot put a well without a VFP table under THP
        // control, so no THP limit is imposed on such a well, while its
        // rates still contribute to the network flows.
        if (well->wellEcl().vfp_table_number() > 0) {
            const auto it = this->nodePressures(*domain).find(well->wellEcl().groupName());
            if (it != this->nodePressures(*domain).end()) {
                if (this->invalidNodes(*domain).count(well->wellEcl().groupName()) > 0) {
                    // No valid leaf pressure this iteration; keep the well's current THP limit.
                    continue;
                }
                // The well belongs to a group that has a network pressure constraint;
                // set the dynamic THP constraint of the well accordingly.
                if (well->isProducer()) {
                    // For producers the leaf-node pressure is the group wellhead THP;
                    // apply it directly as a dynamic THP constraint.
                    this->imposeWellThpLimit(*well, it->second);
                    SingleWellState<Scalar, IndexTraits>& ws = well_model_.wellState()[well->indexOfWell()];
                    const bool thp_is_limit = ws.production_cmode == Well::ProducerCMode::THP;
                    // TODO: not sure why the thp is NOT updated properly elsewhere
                    if (thp_is_limit) {
                        ws.thp = well->getTHPConstraint(well_model_.summaryState());
                    }
                } else if (well->isInjector() && well->wellEcl().vfp_table_number() > 0) {
                    // For injectors the leaf-node pressure is the available wellhead pressure.
                    // Clamp it to the well's VFPINJ THP axis: outside the axis the well's own
                    // THP->BHP lookup would extrapolate, and a limit at the axis end is the
                    // closest statement the table can make (the BHP/rate limits then bind).
                    const auto& inj_vfp = *well_model_.getVFPProperties().getInj();
                    const int table_id = well->wellEcl().injectionControls(
                        well_model_.summaryState()).vfp_table_number;
                    if (inj_vfp.hasTable(table_id)) {
                        const auto& thp_axis = inj_vfp.getTable(table_id).getTHPAxis();
                        const Scalar min_thp = static_cast<Scalar>(thp_axis.front());
                        const Scalar max_thp = static_cast<Scalar>(thp_axis.back());
                        const Scalar new_limit = std::clamp(it->second, min_thp, max_thp);
                        this->imposeWellThpLimit(*well, new_limit);
                        SingleWellState<Scalar, IndexTraits>& ws =
                            well_model_.wellState()[well->indexOfWell()];
                        if (ws.injection_cmode == Well::InjectorCMode::THP) {
                            ws.thp = well->getTHPConstraint(well_model_.summaryState());
                        }
                    }
                }
            }
        }
    }
    return network_imbalance;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
assignNodeAndBranchValues(data::GroupAndNetworkValues& values,
                          const int reportStepIdx) const
{
    auto& nodevalues = values.nodeData;
    auto& branchvalues = values.branchData;
    auto& converged_branchvalues = values.convergedBranchData;
    nodevalues.clear();
    branchvalues.clear();
    converged_branchvalues.clear();
    values.gasInjNodeData.clear();
    values.gasInjBranchData.clear();
    values.waterInjNodeData.clear();
    values.waterInjBranchData.clear();
    if (reportStepIdx < 0) return;

    const auto& sched = well_model_.schedule();
    // Node values are also assigned to the wells of the node's group (GPR:WELLNAME).
    auto assign_nodes = [&sched, reportStepIdx](const std::map<std::string, Scalar>& pressures,
                                                std::map<std::string, data::NodeData>& out)
    {
        for (const auto& [node, pressure] : pressures) {
            out.emplace(node, data::NodeData{pressure});
            if (!sched.hasGroup(node, reportStepIdx)) {
                continue;
            }
            for (const std::string& wellname : sched.getGroup(node, reportStepIdx).wells()) {
                out.emplace(wellname, data::NodeData{pressure});
            }
        }
    };

    assign_nodes(node_pressures_, nodevalues);
    for (const auto& [branch, branch_data] : branch_data_) {
        branchvalues.emplace(branch, branch_data);
        // Skip wells (do not consider well->group a branch, at least not for now)
    }

    // Injection networks: current pressures only (no converged variant reported).
    assign_nodes(this->nodePressures(details::NetworkDomain::InjectionGas), values.gasInjNodeData);
    values.gasInjBranchData = this->branchData(details::NetworkDomain::InjectionGas);
    assign_nodes(this->nodePressures(details::NetworkDomain::InjectionWater), values.waterInjNodeData);
    values.waterInjBranchData = this->branchData(details::NetworkDomain::InjectionWater);

    const auto& network = sched[reportStepIdx].network();
    if (!network.active()) {
        return;
    }

    auto converged = this->computePressures(network,
                                            *well_model_.getVFPProperties().getProd(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
    const auto& converged_pressures = converged.node_pressures;
    converged_branchvalues = std::move(converged.branch_data);
    for (const auto& [node, converged_pressure] : converged_pressures) {
        auto it = nodevalues.find(node);
        assert(it != nodevalues.end() );
        it->second.converged_pressure = converged_pressure;
        // Assign node values of group to GPR:WELLNAME
        if (!sched.hasGroup(node, reportStepIdx)) {
            continue;
        }
        const auto& group = sched.getGroup(node, reportStepIdx);
        for (const std::string& wellname : group.wells()) {
            auto it2 = nodevalues.find(wellname);
            assert(it2 != nodevalues.end());
            it2->second.converged_pressure = converged_pressure;
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
initialize(const int report_step)
{
    const auto networks = details::networks(well_model_.schedule(), report_step);
    for (const auto& [domain, network] : networks) {
        // Discard pressures for nodes that are absent from the current network.
        // Retained per-well limits are kept because they can outlive the network.
        auto& node_pressures = this->nodePressures(domain);
        auto& branch_data = this->branchData(domain);
        auto& invalid_nodes = this->invalidNodes(domain);
        auto& last_valid_node_pressures = this->last_valid_domain_node_pressures_[details::domainIndex(domain)];
        auto& last_valid_branch_data = this->last_valid_domain_branch_data_[details::domainIndex(domain)];
        if (!network.get().active()) {
            node_pressures.clear();
            branch_data.clear();
            last_valid_node_pressures.clear();
            last_valid_branch_data.clear();
            invalid_nodes.clear();
        }
        else {
            const auto is_stale = [&network](const auto& node_pressure)
                { return !network.get().has_node(node_pressure.first); };

            std::erase_if(node_pressures, is_stale);
            std::erase_if(branch_data, is_stale);
            std::erase_if(last_valid_node_pressures, is_stale);
            std::erase_if(last_valid_branch_data, is_stale);
            std::erase_if(invalid_nodes, [&network](const auto& node)
                { return !network.get().has_node(node); });
        }
        if (domain == details::NetworkDomain::Production) {
            this->syncLegacyProductionState_();
        }
    }
    this->invalid_nodes_report_step_ = -1;

    // Retained THP limits can outlive network activity, so initialize every well.
    for (auto& well : well_model_.genericWells()) {
        this->initializeWell(*well);
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
initializeWell(WellInterfaceGeneric<Scalar,IndexTraits>& well)
{
    // The network cannot put a well without a VFP table under
    // THP control, so no THP limit is imposed on or retained for such a well,
    // while its rates still contribute to the network flows.
    if (well.wellEcl().vfp_table_number() <= 0) {
        return;
    }

    const auto domain = details::domainForWell(well);
    if (!domain.has_value()) {
        return;
    }
    const auto it = this->nodePressures(*domain).find(well.wellEcl().groupName());
    if (it != this->nodePressures(*domain).end()
        && this->invalidNodes(*domain).count(it->first) == 0) {
        // Carry forward the previous step's converged network pressure so that
        // prepareTimeStep() starts with the right THP constraint. Without it an
        // injector starts a new report step at its WCONINJE THP, injects at its
        // rate limit, and starves the other leaves of the network before the
        // first network balance.
        Scalar limit = it->second;
        if (well.isInjector()) {
            const auto& inj_vfp = *well_model_.getVFPProperties().getInj();
            const int table_id = well.wellEcl().injectionControls(
                well_model_.summaryState()).vfp_table_number;
            if (!inj_vfp.hasTable(table_id)) {
                return;
            }
            const auto& thp_axis = inj_vfp.getTable(table_id).getTHPAxis();
            limit = std::clamp(limit, static_cast<Scalar>(thp_axis.front()),
                               static_cast<Scalar>(thp_axis.back()));
        }
        this->imposeWellThpLimit(well, limit);
    } else {
        // Reapply a retained limit after network detachment or well reconstruction,
        // or when the current node pressure is only a no-solution placeholder.
        const auto& ws = well_model_.wellState().well(well.indexOfWell());
        if (ws.network_thp_limit.has_value()) {
            well.setDynamicThpLimit(*ws.network_thp_limit);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
setNodePressureOverrides(std::map<std::string, Scalar> overrides)
{
    this->node_pressure_overrides_ = std::move(overrides);
    this->applyNodePressureOverrides_();
    this->syncLegacyProductionState_();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
applyNodePressureOverrides_()
{
    auto& pressures = this->nodePressures(details::NetworkDomain::Production);
    for (const auto& [name, pressure] : this->node_pressure_overrides_) {
        if (const auto it = pressures.find(name); it != pressures.end()) {
            it->second = pressure;
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
resetState()
{
    this->node_pressures_ = this->last_valid_node_pressures_;
    this->branch_data_ = this->last_valid_branch_data_;
    this->domain_node_pressures_ = this->last_valid_domain_node_pressures_;
    this->domain_branch_data_ = this->last_valid_domain_branch_data_;
    // The restored pressures predate the overrides in force now.
    this->applyNodePressureOverrides_();
    this->syncLegacyProductionState_();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
imposeWellThpLimit(WellInterfaceGeneric<Scalar,IndexTraits>& well, const Scalar limit)
{
    well.setDynamicThpLimit(limit);
    well_model_.wellState().well(well.indexOfWell()).network_thp_limit = limit;
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
holdDyingNode_(const std::string& name, Scalar& computed_pressure, const int reportStepIdx)
{
    const auto h = this->hold_.find(name);
    if (h == this->hold_.end() || !(computed_pressure > h->second.pressure)) {
        return false;
    }
    Scalar liquid = 0.0, gas = 0.0;
    const auto& branches = this->branchData(details::NetworkDomain::Production);
    if (const auto b = branches.find(name); b != branches.end()) {
        liquid = std::abs(b->second.oil_rate) + std::abs(b->second.water_rate);
        gas = std::abs(b->second.gas_rate);
    }
    // Lift gas a node adds can outlast its wells' liquid; judge oil nodes on liquid.
    constexpr Scalar dead = 0.01;
    const bool dying = h->second.liquid > Scalar{0} ? liquid <= dead * h->second.liquid
                                                    : gas <= dead * h->second.gas;
    if (!dying) {
        return false;
    }
    if (this->hold_logged_.insert(name).second) {
        OpmLog::debug(fmt::format("Network: holding node {} at {:.3f} bar for the rest of the time step "
                                  "at report step {}: its flow stopped, and at zero flow its branch "
                                  "gives {:.3f} bar",
                                  name, h->second.pressure / unit::barsa, reportStepIdx,
                                  computed_pressure / unit::barsa));
    }
    computed_pressure = h->second.pressure;
    return true;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
seedNodePressures(const int reportStepIdx,
                  const std::vector<std::tuple<std::string, Scalar, Scalar, Scalar>>& local)
{
    const auto& network = well_model_.schedule()[reportStepIdx].network();
    if (!network.active()) {
        return;
    }
    const auto names = network.node_names();
    const std::size_t n = names.size();
    constexpr Scalar none = std::numeric_limits<Scalar>::max();
    std::vector<Scalar> thp(n, none), liquid(n, Scalar{0}), gas(n, Scalar{0});
    for (const auto& [node, p, l, g] : local) {
        const auto it = std::find(names.begin(), names.end(), node);
        if (it == names.end()) {
            continue;
        }
        const auto i = static_cast<std::size_t>(std::distance(names.begin(), it));
        thp[i] = std::min(thp[i], p);
        liquid[i] = std::max(liquid[i], l);
        gas[i] = std::max(gas[i], g);
    }
    const auto& comm = well_model_.comm();
    comm.min(thp.data(), n);
    comm.max(liquid.data(), n);
    comm.max(gas.data(), n);

    auto& pressures = this->nodePressures(details::NetworkDomain::Production);
    for (std::size_t i = 0; i < n; ++i) {
        if (!(thp[i] < none)) {
            continue;
        }
        const auto it = pressures.find(names[i]);
        if (it != pressures.end() && thp[i] < it->second) {
            OpmLog::debug(fmt::format("Network: node {} starts the time step at {:.3f} bar, where the "
                                      "flow of the wells re-opened there puts it (was {:.3f} bar)",
                                      names[i], thp[i] / unit::barsa, it->second / unit::barsa));
            it->second = thp[i];
        }
        if (this->hold_dying_nodes_) {
            this->hold_.insert_or_assign(names[i], HoldRef{thp[i], liquid[i], gas[i]});
        }
    }
    this->syncLegacyProductionState_();
}

template <typename Scalar, typename IndexTraits>
typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::NetworkPressures
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
computePressures(const Network::ExtNetwork& network,
                 const VFPProdProperties<Scalar>& vfp_prod_props,
                 const UnitSystem& unit_system,
                 const int reportStepIdx,
                 const Parallel::Communication& comm) const
{
    OPM_TIMEFUNCTION();
    if (!network.active()) {
        return {};
    }

    auto node_gas_consumption = std::map<std::string, Scalar>{};
    if (well_model_.phaseUsage().phaseIsActive(IndexTraits::gasPhaseIdx)) {
        node_gas_consumption = networkGasConsumptionRates<Scalar>(network,
                                                                  well_model_.schedule()[reportStepIdx],
                                                                  well_model_.summaryState());
    }

    NetworkPressureComputation<BlackoilWellModelGeneric<Scalar, IndexTraits>,
                               VFPProdProperties<Scalar>>
        network_pressure_computation(
            well_model_, network, vfp_prod_props, unit_system, reportStepIdx, comm,
            &this->node_pressure_overrides_,
            std::move(node_gas_consumption));

    auto [node_pressures, branch_data] = network_pressure_computation.run();
    return {std::move(node_pressures), std::move(branch_data), network_pressure_computation.invalidNodes()};
}

template <typename Scalar, typename IndexTraits>
typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::NetworkPressures
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
computePressures(const Network::ExtNetwork& network,
                 const VFPInjProperties<Scalar>& vfp_inj_props,
                 const UnitSystem& unit_system,
                 const int reportStepIdx,
                 const Parallel::Communication& comm) const
{
    OPM_TIMEFUNCTION();
    if (!network.active()) {
        return {};
    }

    NetworkPressureComputation<BlackoilWellModelGeneric<Scalar, IndexTraits>,
                               VFPInjProperties<Scalar>>
        network_pressure_computation(
            well_model_, network, vfp_inj_props, unit_system, reportStepIdx, comm);

    auto [node_pressures, branch_data] = network_pressure_computation.run();
    return {std::move(node_pressures), std::move(branch_data), network_pressure_computation.invalidNodes()};
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
operator==(const BlackoilWellModelNetworkGeneric<Scalar,IndexTraits>& rhs) const
{
    return
           this->active_ == rhs.active_
        && this->node_pressures_ == rhs.node_pressures_
        && this->last_valid_node_pressures_ == rhs.last_valid_node_pressures_
        && this->branch_data_ == rhs.branch_data_
        && this->last_valid_branch_data_ == rhs.last_valid_branch_data_
        && this->domain_node_pressures_ == rhs.domain_node_pressures_
        && this->last_valid_domain_node_pressures_ == rhs.last_valid_domain_node_pressures_
        && this->domain_branch_data_ == rhs.domain_branch_data_
        && this->last_valid_domain_branch_data_ == rhs.last_valid_domain_branch_data_;
}

template class BlackoilWellModelNetworkGeneric<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class BlackoilWellModelNetworkGeneric<float, BlackOilDefaultFluidSystemIndices>;
#endif

}

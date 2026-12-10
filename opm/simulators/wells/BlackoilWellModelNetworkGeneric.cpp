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

#include <algorithm>
#include <cassert>
#include <limits>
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
Scalar
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updatePressures(const int reportStepIdx,
                const Scalar damping_factor,
                const Scalar upper_update_bound,
                const bool use_secant,
                const bool secant_for_production)
{
    OPM_TIMEFUNCTION();
    for (auto& invalid_nodes : this->domain_invalid_nodes_) {
        invalid_nodes.clear();
    }
    this->invalid_nodes_report_step_ = -1;

    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return 0.0;
    }

    this->syncProductionDomainState_();
    const auto previous_node_pressures = this->domain_node_pressures_;

    if (this->backpressure_on_) {
        this->updateBackpressureReference_(reportStepIdx);
    }

    const auto secantFor = [use_secant, secant_for_production](const details::NetworkDomain domain)
    {
        return use_secant && (secant_for_production || domain != details::NetworkDomain::Production);
    };

    // Per domain and leaf: the lowest wellhead pressure of the wells that are open,
    // flowing and not on THP control. The leaf rate does not depend on the node
    // pressure above it (see NodePressureUpdater::next).
    std::array<std::map<std::string, Scalar>, details::domainIndex(details::NetworkDomain::Count)> plateau_floor;
    if (use_secant) {
        for (const auto& well : well_model_.genericWells()) {
            const auto domain = details::domainForWell(*well);
            if (!domain.has_value() || !well->wellEcl().predictionMode() || !secantFor(*domain)) {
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
            if (!secantFor(network.domain)) {
                continue;
            }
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
    }

    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        NetworkPressures result;
        if (network.domain == details::NetworkDomain::Production) {
            result = this->computePressures(network.network.get(),
                                            *well_model_.getVFPProperties().getProd(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
        } else {
            result = this->computePressures(network.network.get(),
                                            *well_model_.getVFPProperties().getInj(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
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
        const bool secant = secantFor(network.domain);

        if (!invalid.empty()) {
            // The VFP tables gave no pressure for these nodes (rate/pressure outside what
            // the tables can deliver). The damped update keeps the previous value and
            // reports the network as unbalanced so that the wells get another chance to
            // move into range; the secant update takes the pressure as too high.
            if (!secant) {
                network_imbalance = std::max(network_imbalance, upper_update_bound);
            }
            if (this->invalid_nodes_report_step_ != reportStepIdx) {
                this->invalid_nodes_report_step_ = reportStepIdx;
                OpmLog::warning(fmt::format("Network: no VFP solution for node(s) {} at report step {}; {}.",
                                            fmt::join(invalid, ", "), reportStepIdx + 1,
                                            secant ? "treating them as too high"
                                                   : "keeping the previous node pressure(s)"));
            }
        }

        if (!previous_domain_pressures.empty()) {
            auto& updaters = this->pressure_updaters_[details::domainIndex(network.domain)];
            const auto& floors = plateau_floor[details::domainIndex(network.domain)];
            for (auto& [name, new_pressure]: domain_pressures) {
                if (network.domain == details::NetworkDomain::Production
                    && this->node_pressure_overrides_.count(name) > 0) {
                    // Imposed by a reservoir coupling master: neither damped nor part of
                    // the imbalance, which only measures this network's own iteration.  It
                    // is already at the imposed value, see setNodePressureOverrides(), so
                    // what is computed from it before this update is not stale.
                    continue;
                }
                if (network.domain == details::NetworkDomain::Production
                    && this->holdDyingNode_(name, new_pressure, reportStepIdx)) {
                    // Not part of the imbalance: its wells either come back at
                    // the held pressure or stay stopped for the rest of the step.
                    this->invalidNodes(network.domain).erase(name);
                    continue;
                }
                if (previous_domain_pressures.count(name) <= 0) {
                    if (std::abs(new_pressure) > network_imbalance) {
                        network_imbalance = std::abs(new_pressure);
                    }
                    continue;
                }

                // pressure is what the wells were last solved with, new_pressure what
                // the network gives for the resulting rates.
                const auto pressure = previous_domain_pressures.at(name);
                const bool valid = invalid.count(name) == 0;
                if (secant) {
                    std::optional<Scalar> floor;
                    if (const auto f = floors.find(name); f != floors.end()) {
                        floor = f->second;
                    }
                    new_pressure = updaters[name].next(pressure, new_pressure, valid,
                                                       damping_factor, upper_update_bound, floor);
                    // The residual is amplified by the well response; judge convergence on
                    // the remaining pressure uncertainty instead.
                    network_imbalance = std::max(network_imbalance, updaters[name].error());
                    continue;
                }
                if (!valid) {
                    new_pressure = pressure;
                    continue;
                }
                const Scalar change = (new_pressure - pressure);
                if (std::abs(change) > network_imbalance) {
                    network_imbalance = std::abs(change);
                }
                // We dampen the nodal pressure change during one iteration since our nodal pressure calculation
                // is somewhat explicit. There is a relative dampening factor applied to the update value, and also
                // the maximum update is limited (to 5 bar by default, can be changed with --network-max-pressure-update-in-bars).
                new_pressure = NodePressureUpdater<Scalar>::damped(pressure, change,
                                                                   damping_factor, upper_update_bound);
            }
            continue;
        }

        for (const auto& [name, pressure]: domain_pressures) {
            if (std::abs(pressure) > network_imbalance) {
                network_imbalance = std::abs(pressure);
            }
        }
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
                    // For injectors, apply the network leaf-node pressure as a dynamic THP only
                    // if it falls within the individual well's VFPINJ table THP range.
                    // If P_leaf is outside the range, computeBhpAtThpLimitInj would extrapolate
                    // to invalid values and mark the well inoperable, causing a rate collapse.
                    const auto& inj_vfp = *well_model_.getVFPProperties().getInj();
                    const int table_id = well->wellEcl().injectionControls(
                        well_model_.summaryState()).vfp_table_number;
                    if (inj_vfp.hasTable(table_id)) {
                        const auto& thp_axis = inj_vfp.getTable(table_id).getTHPAxis();
                        const Scalar min_thp = static_cast<Scalar>(thp_axis.front());
                        const Scalar max_thp = static_cast<Scalar>(thp_axis.back());
                        const Scalar new_limit = it->second;
                        if (new_limit >= min_thp && new_limit <= max_thp) {
                            this->imposeWellThpLimit(*well, new_limit);
                            SingleWellState<Scalar, IndexTraits>& ws =
                                well_model_.wellState()[well->indexOfWell()];
                            const bool thp_is_limit =
                                ws.injection_cmode == Well::InjectorCMode::THP;
                            if (thp_is_limit) {
                                ws.thp = well->getTHPConstraint(well_model_.summaryState());
                            }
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
updateBackpressureReference_(const int reportStepIdx)
{
    // The rates the production branch data are computed with, for the
    // back-pressure a single well's rate change puts on its node.
    this->backpressure_ref_.clear();
    this->backpressure_step_ = reportStepIdx;
    ++this->pressure_update_;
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

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
wellBackpressureThp(const std::string& well,
                    const std::vector<Scalar>& surface_rates) const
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
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
assignNodeAndBranchValues(std::map<std::string, data::NodeData>& nodevalues,
                          std::map<std::string, data::BranchData>& branchvalues,
                          std::map<std::string, data::BranchData>& converged_branchvalues,
                          const int reportStepIdx) const
{
    nodevalues.clear();
    branchvalues.clear();
    converged_branchvalues.clear();
    if (reportStepIdx < 0) return;
    for (const auto& [node, pressure] : node_pressures_) {
        nodevalues.emplace(node, data::NodeData{pressure});
        // Assign node values of well groups to GPR:WELLNAME
        const auto& sched = well_model_.schedule();
        if (!sched.hasGroup(node, reportStepIdx)) {
            continue;
        }
        const auto& group = sched.getGroup(node, reportStepIdx);
        for (const std::string& wellname : group.wells()) {
            nodevalues.emplace(wellname, data::NodeData{pressure});
        }
    }
    for (const auto& [branch, branch_data] : branch_data_) {
        branchvalues.emplace(branch, branch_data);
        // Skip wells (do not consider well->group a branch, at least not for now)
    }

    const auto& network = well_model_.schedule()[reportStepIdx].network();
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
        const auto& sched = well_model_.schedule();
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
    if (domain.has_value()) {
        const auto it = this->nodePressures(*domain).find(well.wellEcl().groupName());
        if (it != this->nodePressures(*domain).end() && well.isProducer()
            && this->invalidNodes(*domain).count(it->first) == 0) {
            // Carry the converged production-network pressure into the next
            // report step as the producer's starting THP constraint.
            this->imposeWellThpLimit(well, it->second);
        } else if (it == this->nodePressures(*domain).end()
                   || (well.isProducer() && this->invalidNodes(*domain).count(it->first) > 0)) {
            // Reapply a retained limit after network detachment or well reconstruction,
            // or when the current node pressure is only a no-solution placeholder.
            const auto& ws = well_model_.wellState().well(well.indexOfWell());
            if (ws.network_thp_limit.has_value()) {
                well.setDynamicThpLimit(*ws.network_thp_limit);
            }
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

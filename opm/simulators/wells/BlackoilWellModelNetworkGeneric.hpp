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

#ifndef OPM_BLACKOILWELLMODEL_NETWORK_GENERIC_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_NETWORK_GENERIC_HEADER_INCLUDED

#include <opm/input/eclipse/EclipseState/Phase.hpp>
#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/ScheduleTypes.hpp>

#include <opm/output/data/Groups.hpp>

#include <opm/simulators/flow/NewtonIterationContext.hpp>
#include <opm/simulators/wells/network/NetworkNodePressureUpdater.hpp>
#include <opm/simulators/wells/network/NetworkInjectionSystem.hpp>
#include <opm/simulators/wells/network/NetworkProductionSystem.hpp>
#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace Opm {
    class Schedule;
    class UnitSystem;
    template<class Scalar, class IndexTraits> class BlackoilWellModelGeneric;
    template<typename Scalar, typename IndexTraits> class WellInterfaceGeneric;
    template<typename Scalar> class VFPInjProperties;
    template<typename Scalar> class VFPProdProperties;
}

namespace Opm {

namespace details {

    enum class NetworkDomain : std::size_t {
        Production = 0,
        InjectionGas,
        InjectionWater,
        Count
    };

    constexpr std::size_t domainIndex(const NetworkDomain domain)
    {
        return static_cast<std::size_t>(domain);
    }

    struct NetworkDescriptor {
        NetworkDomain domain;
        std::reference_wrapper<const Network::ExtNetwork> network;
    };

    /// The network domain corresponding to a well's type
    /// (producer, or injector and water/gas injection phase), or nullopt.
    template<class Well>
    std::optional<NetworkDomain> domainForWell(const Well& well)
    {
        if (well.isProducer()) {
            return NetworkDomain::Production;
        }
        if (well.isInjector()) {
            if (well.wellEcl().injectorType() == InjectorType::GAS) {
                return NetworkDomain::InjectionGas;
            }
            if (well.wellEcl().injectorType() == InjectorType::WATER) {
                return NetworkDomain::InjectionWater;
            }
        }
        return std::nullopt;
    }

    /// Helper to check if any network (production, gas injection, water injection) is active at a given time step.
    bool anyNetworkActive(const Schedule& schedule, const int timeStepIdx);

    /// Helper to get all active networks (production, gas injection, water injection) at a given time step.
    std::vector<NetworkDescriptor>
    activeNetworks(const Schedule& schedule, const int timeStepIdx);

    /// Helper to get all networks (production, gas injection, water injection) at a given time step,
    /// whether active or not.
    std::vector<NetworkDescriptor>
    networks(const Schedule& schedule, const int timeStepIdx);

} // namespace details


/// Class for handling the blackoil well network model.
template<typename Scalar, typename IndexTraits>
class BlackoilWellModelNetworkGeneric
{
public:
    BlackoilWellModelNetworkGeneric(BlackoilWellModelGeneric<Scalar,IndexTraits>& well_model);

    virtual ~BlackoilWellModelNetworkGeneric() = default;

    /// return true if network is active (at least one network well in prediction mode)
    bool active() const
    { return active_; }

    const std::map<std::string, Scalar>&
    nodePressures() const { return node_pressures_; }

    // do not use, only needed for serialization testing
    void setNodePressures(const std::map<std::string, Scalar>& values)
    { node_pressures_ = values; }

    void setFromRestart(const std::optional<std::map<std::string, double>>& restart_pressures);

    //! \brief Pressures that a reservoir coupling master imposes on nodes of the
    //!        production network, by node (group) name.
    //!
    //! A reservoir coupling slave takes the pressure of a node that is a master
    //! group's leaf in the master's network from the master.  The pressure
    //! computation uses it as the fixed pressure of the node, instead of the one
    //! in the deck, and the nodes below it follow from it with the pressure drops
    //! in their branches.  So the THP limits of the slave's wells are the master's pressure
    //! plus those drops whenever they are set, and not only after the master's
    //! message is received.  The node itself is not damped by updatePressures().
    //! Only production network nodes with a fixed pressure in the deck are
    //! overridden.
    //! The cached pressures of the overridden nodes are set to the imposed values at once, so
    //! that what is computed from them before the next pressure update, such as the common THP
    //! of an auto-choke group below such a node, uses the current imposed pressure.
    void setNodePressureOverrides(std::map<std::string, Scalar> overrides);

    //! \brief Initialize wells according to network configuration.
    void initialize(const int report_step);

    //! \brief Initialize a single well according to network configuration.
    void initializeWell(WellInterfaceGeneric<Scalar,IndexTraits>& well);

    /// Checks if network is active (at least one network well on prediction).
    void updateActiveState(const int report_step);

    /// Checks if there are reasons to perform a pre-step network re-balance.
    /// (Currently, the only reasons are network well status changes.)
    /// (TODO: Consider if adding network change events would be helpful.)
    bool needPreStepRebalance(const int report_step) const;

    /// Checks if we shall perform a network re-balance.
    /// This is typically controlled by the NETBALAN keyword.
    bool shouldBalance(const int reportStepIndex) const;
    /// Checks if we will perform a network re-balance on the next Newton iteration.
    bool willBalanceOnNextIteration(const int reportStepIndex) const;

    /// Recompute the node pressures from the current leaf rates and move the applied
    /// pressures towards them. With use_secant the per-node update is a secant step on
    /// r(P) = P_computed(P) - P (clipped to the bracket [P, P_computed], which contains
    /// the fixed point when the wells respond monotonically); otherwise, and as fallback,
    /// the change is damped by damping_factor and capped at update_upper_bound.
    /// Returns the largest |r| over the nodes.
    Scalar updatePressures(const int reportStepIdx,
                           const Scalar damping_factor,
                           const Scalar update_upper_bound,
                           const bool use_secant,
                           const bool secant_for_production);

    /// Forget the secant history; call at the start of every time step.
    void beginTimeStep()
    {
        for (auto& u : pressure_updaters_) {
            u.clear();
        }
        this->hold_.clear();
        this->hold_logged_.clear();
        this->newton_held_nodes_.clear();
        if (!this->hold_dying_nodes_) {
            return;
        }
        const auto prod = details::domainIndex(details::NetworkDomain::Production);
        const auto& pressures = this->last_valid_domain_node_pressures_[prod];
        for (const auto& [name, bd] : this->last_valid_domain_branch_data_[prod]) {
            const auto p = pressures.find(name);
            const Scalar liquid = std::abs(bd.oil_rate) + std::abs(bd.water_rate);
            const Scalar gas = std::abs(bd.gas_rate);
            if (p != pressures.end() && p->second > Scalar{0} && (liquid > Scalar{0} || gas > Scalar{0})) {
                this->hold_[name] = HoldRef{p->second, liquid, gas};
            }
        }
    }

    /// See --network-hold-dying-nodes; takes effect at the next beginTimeStep().
    void useHoldDyingNodes(const bool on) { hold_dying_nodes_ = on; }

    /// --network-reopen-flowing-point: start each production node in \p local
    /// (node, THP, liquid and gas rate of the wells re-opened there) at the
    /// lowest THP a well was re-opened at, where it is below the node's
    /// pressure. Collective.
    void seedNodePressures(int reportStepIdx,
                           const std::vector<std::tuple<std::string, Scalar, Scalar, Scalar>>& local);

    /// Fill the production node/branch values (GPR, GPRB, ..., with the converged
    /// pressures recomputed from the current rates) and the gas/water injection
    /// network node and branch values (GPRG, GPRW) of `values`.
    void assignNodeAndBranchValues(data::GroupAndNetworkValues& values,
                                   const int reportStepIdx) const;

    void commitState()
    {
        this->last_valid_node_pressures_ = this->node_pressures_;
        this->last_valid_branch_data_ = this->branch_data_;
        this->last_valid_domain_node_pressures_ = this->domain_node_pressures_;
        this->last_valid_domain_branch_data_ = this->domain_branch_data_;
    }

    /// Restores the state saved by commitState().  The node pressure
    /// overrides are kept, as they are the current boundary condition, so
    /// they are applied to the restored pressures again.
    void resetState();

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(node_pressures_);
        serializer(last_valid_node_pressures_);
        serializer(branch_data_);
        serializer(last_valid_branch_data_);
        serializer(domain_node_pressures_);
        serializer(last_valid_domain_node_pressures_);
        serializer(domain_branch_data_);
        serializer(last_valid_domain_branch_data_);
        serializer(well_group_thp_calc_);
    }

    bool operator==(const BlackoilWellModelNetworkGeneric<Scalar,IndexTraits>& rhs) const;


    /// Solve an injection network simultaneously in its pressures and rates
    /// instead of relaxing the node pressures against the wells. Off by default;
    /// --network-solver=newton turns it on. Requires the injectors' implicit IPR
    /// to have been refreshed, which the templated caller does.
    void useNewtonSolver(const bool on) { newton_solver_ = on; }
    bool usesNewtonSolver() const { return newton_solver_; }

    /// Assemble the network Jacobian from the VFP table derivatives instead of
    /// differencing the residual.
    void useAnalyticJacobian(const bool on) { analytic_jacobian_ = on; }

    /// Let the network hold the group's total and place the split itself, rather
    /// than taking each group-controlled well's rate as fixed.
    void useNetworkGroupControl(const bool on) { network_group_control_ = on; }
    void useNetworkAutochoke(const bool on) { network_autochoke_ = on; }
    void setNewtonMaxFailures(const int n) { newton_max_failures_ = n; }
    /// See --network-newton-relaxed-retry.
    void useNewtonRelaxedRetry(const bool on) { newton_relaxed_retry_ = on; }
    bool newtonRelaxedRetry() const { return newton_relaxed_retry_; }
    /// See --network-newton-pin-blockers.
    void setNewtonPinBlockers(const int rounds) { newton_pin_blockers_ = rounds; }
    /// A production solve on this rank reached the failure limit since the last clear.
    bool newtonRetryRequested() const { return newton_retry_requested_; }
    void clearNewtonRetryRequest() { newton_retry_requested_ = false; }
    void setNewtonMaxIterations(const int n) { newton_max_iterations_ = n; }
    /// Give the wells the solved production node pressures at once (default),
    /// rather than a step bounded by the bracketing/secant update. Injection
    /// networks always use the bounded step.
    void useNewtonFullStep(const bool on) { newton_full_step_ = on; }
    bool newtonFullStep() const { return newton_full_step_; }
    /// Whether the last pressure update solved every network tree it was
    /// offered simultaneously (and was offered at least one).
    bool lastUpdateSolvedByNewton() const
    { return newton_trees_attempted_ > 0 && newton_trees_solved_ == newton_trees_attempted_
             && newton_bounded_nodes_.empty(); }

    /// See --network-newton-free-wells, --network-newton-group-rows and
    /// --network-newton-safeguarded-step.
    void useNetworkFreeWells(const bool on) { network_free_wells_ = on; }
    void useNetworkGroupRows(const bool on) { network_group_rows_ = on; }
    void useNetworkSafeguardedStep(const bool on, const Scalar share)
    { network_safeguarded_step_ = on; network_safeguard_share_ = share; }
    /// See --network-newton-marginal-shut and --network-newton-line-search.
    void useNewtonMarginalShut(const Scalar fraction) { newton_marginal_shut_ = fraction; }
    void useNewtonCliffShut(const bool on) { newton_cliff_shut_ = on; }
    void useNewtonLineSearch(const bool on) { newton_line_search_ = on; }

    /// What --network-newton-group-active-set decided in a production solve:
    /// each production group's control mode (NONE, FLD or the rate mode on
    /// which it is at its target), and per well whether it is held at its
    /// group share. The same on every rank.
    struct GroupActiveSet
    {
        std::map<std::string, Group::ProductionCMode> groups;
        std::map<std::string, bool> wells;
        int update = -1;
    };
    void useNewtonGroupActiveSet(const bool on) { newton_group_active_set_ = on; }
    /// See --network-newton-active-set-actual-rates.
    void useActiveSetActualRates(const bool on, const bool always = false)
    {
        as_actual_rates_ = on;
        as_actual_rates_all_ = always;
    }
    /// See --network-newton-fixed-controls, --network-newton-reopen-candidates
    /// and --network-newton-check.
    void useNewtonFixedControls(const bool on) { newton_fixed_controls_ = on; }
    void useNewtonExactTargets(const bool on) { newton_exact_targets_ = on; }
    void useNewtonReopenCandidates(const bool on) { newton_reopen_candidates_ = on; }
    void useNewtonCheck(const bool on) { newton_check_ = on; }
    /// Fixed-control solves: solves, extra decisions, fallbacks to switching.
    std::tuple<long, long, long> newtonFixedStats() const
    { return {newton_fixed_solves_, newton_fixed_rounds_, newton_fixed_fallbacks_}; }

    /// A stopped producer the last production solve lets flow on its tubing:
    /// its water, oil and gas rates (production positive), bhp and thp.
    struct ReopenPoint { std::array<Scalar, 3> q{}; Scalar bhp = 0.0; Scalar thp = 0.0; };
    /// The reopen candidates (--network-newton-reopen-candidates) the solves of
    /// the current pressure update let flow; the same on every rank.
    std::map<std::string, ReopenPoint> takeNetworkReopens() const
    { return std::exchange(network_reopens_, {}); }

    /// Largest relative difference, over this rank's producers in the last
    /// production solves, between the rates the solve's inflow lines give at
    /// the wells' current bhp and their current rates.
    Scalar productionIprMismatch() const;

    /// --network-newton-check: the production groups of the last active set,
    /// their rates from the well state against their targets. Collective.
    void logActiveSetStateCheck(int reportStepIdx) const;
    void setGroupSwitchTolerance(const Scalar tol) { group_switch_tolerance_ = tol; }
    /// The set from the current pressure update; nullopt if none was decided in it.
    const GroupActiveSet* currentGroupActiveSet() const
    {
        return (group_active_set_.has_value() && group_active_set_->update == pressure_update_)
            ? &*group_active_set_ : nullptr;
    }

    /// The last production solve's rates (opm's signed active-phase rates) and
    /// bhp for a well it has on THP control; false if no solve covers it so.
    bool predictedWellState(const std::string& well,
                            std::vector<Scalar>& surface_rates,
                            Scalar& bhp) const;

    /// The THP of a producer's network node if the producer's rates were
    /// \p surface_rates (opm's signed active-phase rates) and everything
    /// else in the production network stayed as in the last pressure update:
    /// the stored node pressure plus the change in the leaf pressure, computed
    /// down the branch chain from the uppermost fixed-pressure node, that this
    /// well's rate change alone causes. nullopt where it cannot be evaluated (no snapshot of the well,
    /// an autochoke or invalid node on the chain, a missing branch).
    /// \p chain_only skips the solved-network response of --network-backpressure-group-aware.
    std::optional<Scalar> wellBackpressureThp(const std::string& well,
                                              const std::vector<Scalar>& surface_rates,
                                              bool chain_only = false) const;

    /// Set the group-tree balancer's limit of every well in the last solved
    /// production trees to what that well can produce at its node's solved
    /// pressure: the THP crossing on its inflow, its BHP limit and its own
    /// rate limits, the strictest of these. A well that cannot lift there is
    /// removed; one the well model left out (stopped, or at zero rate) but
    /// which the network can lift is put back. Limits are
    /// {Well::ProducerCMode, limit}; the same on every rank, as the solved
    /// trees are.
    void overrideBalancerLimits(int reportStepIdx,
                                std::unordered_map<std::string, std::pair<int, Scalar>>& limits) const;
    /// Production network solves so far: count, failures, seconds.
    std::tuple<long, long, double> newtonSolveStats() const
    { return {newton_solves_, newton_failed_solves_, newton_solve_time_}; }
    void useNetworkComplementarity(const bool on) { network_complementarity_ = on; }
    /// Per local well, the hydrostatic correction its tubing table needs;
    /// computed on the typed side, where the well's density lives.
    void setWellVfpDp(const std::string& well, const Scalar dp) { well_vfp_dp_[well] = dp; }
    bool networkAutochoke() const { return network_autochoke_; }
    /// Answer the gas lift optimiser's trials from the network instead of
    /// from a well solve at a fixed thp.
    void useGasLiftNetworkResponse(const bool on) { gaslift_network_response_ = on; }
    /// Include each network well's own back-pressure in its group-tree
    /// balancer limit (overrideBalancerLimits); keeps the back-pressure
    /// references of all wells on every rank.
    void useBalancerBackpressure(const bool on) { balancer_backpressure_ = on; }
    /// See --network-backpressure-group-aware.
    void useBackpressureGroupAware(const bool on) { backpressure_group_aware_ = on; }
    bool gasLiftNetworkResponse() const { return gaslift_network_response_; }

    /// What a well would produce, and at what bhp, with its lift gas set to
    /// alq -- with every node pressure responding. Water, oil, gas, bhp, all
    /// SI and production positive; nullopt if the well is in no solved tree
    /// or the trial does not converge.
    std::optional<std::array<Scalar, 4>>
    gasLiftTrial(const std::string& well, const Scalar alq) const;

    /// Write each network system that fails to converge, for replay in
    /// tests/test_networksolve.cpp. Empty disables it.
    void dumpNetworkFailuresTo(const std::string& prefix) { network_dump_prefix_ = prefix; }

protected:
    /// See setNodePressureOverrides().
    std::map<std::string, Scalar> node_pressure_overrides_;

    //! \brief Apply a network THP limit and retain it across well
    //! reconstruction or network detachment.
    void imposeWellThpLimit(WellInterfaceGeneric<Scalar,IndexTraits>& well,
                            const Scalar limit);

    /// Result of one network pressure evaluation for one network (domain).
    struct NetworkPressures
    {
        std::map<std::string, Scalar> node_pressures;
        std::map<std::string, data::BranchData> branch_data;
        // Nodes (and their descendants) whose VFP lookup has no solution; their
        // node_pressures entries are placeholders and must not be used.
        std::set<std::string> invalid_nodes;
    };

    NetworkPressures
    computePressures(const Network::ExtNetwork& network,
                     const VFPProdProperties<Scalar>& vfp_prod_props,
                     const UnitSystem& unit_system,
                     const int reportStepIdx,
                     const Parallel::Communication& comm) const;

    NetworkPressures
    computePressures(const Network::ExtNetwork& network,
                     const VFPInjProperties<Scalar>& vfp_inj_props,
                     const UnitSystem& unit_system,
                     const int reportStepIdx,
                     const Parallel::Communication& comm) const;

    void updateActiveStateImpl(const Network::ExtNetwork& network);

    static constexpr details::NetworkDomain productionNetworkDomain()
    {
        return details::NetworkDomain::Production;
    }

    const std::map<std::string, Scalar>& nodePressures(const details::NetworkDomain domain) const
    {
        return domain_node_pressures_[details::domainIndex(domain)];
    }

    std::map<std::string, Scalar>& nodePressures(const details::NetworkDomain domain)
    {
        return domain_node_pressures_[details::domainIndex(domain)];
    }

    const std::map<std::string, data::BranchData>& branchData(const details::NetworkDomain domain) const
    {
        return domain_branch_data_[details::domainIndex(domain)];
    }

    std::map<std::string, data::BranchData>& branchData(const details::NetworkDomain domain)
    {
        return domain_branch_data_[details::domainIndex(domain)];
    }

    const std::set<std::string>& invalidNodes(const details::NetworkDomain domain) const
    {
        return domain_invalid_nodes_[details::domainIndex(domain)];
    }

    std::set<std::string>& invalidNodes(const details::NetworkDomain domain)
    {
        return domain_invalid_nodes_[details::domainIndex(domain)];
    }

    /// Sets the cached production node pressures of the overridden nodes to
    /// the override values.  Does not sync the legacy state.
    void applyNodePressureOverrides_();

    void syncLegacyProductionState_()
    {
        this->node_pressures_ = this->nodePressures(productionNetworkDomain());
        this->branch_data_ = this->branchData(productionNetworkDomain());
    }

    void syncProductionDomainState_()
    {
        this->nodePressures(productionNetworkDomain()) = this->node_pressures_;
        this->branchData(productionNetworkDomain()) = this->branch_data_;
    }

    bool active_{false};
    BlackoilWellModelGeneric<Scalar,IndexTraits>& well_model_;

    // Network pressures for output and initialization
    std::map<std::string, Scalar> node_pressures_;
    // Network branch pressure drops and flow rates for output (outlet branch for production network, inlet branch for injection network)
    std::map<std::string, data::BranchData> branch_data_;
    // Domain-scoped pressure state to avoid collisions between production and injection networks.
    std::array<std::map<std::string, Scalar>, details::domainIndex(details::NetworkDomain::Count)> domain_node_pressures_;
    std::array<std::map<std::string, data::BranchData>, details::domainIndex(details::NetworkDomain::Count)> domain_branch_data_;
    /// Node pressures from the simultaneous solve, or nullopt if it did not
    /// converge -- in which case the caller keeps the fixed-point result.
    std::optional<std::map<std::string, Scalar>>
    newtonInjectionNodePressures(const Network::ExtNetwork& network,
                        const Phase injection_phase,
                        const int reportStepIdx,
                        const Network::Node& root) const;

    /// The same for a production network. A rate is three numbers instead of
    /// one and the wells are producers, which is the whole difference.
    std::optional<std::map<std::string, Scalar>>
    newtonProductionNodePressures(const Network::ExtNetwork& network,
                                  const int reportStepIdx,
                                  const Network::Node& root) const;

    bool newton_solver_ = false;
    bool analytic_jacobian_ = false;
    bool network_group_control_ = false;
    bool network_autochoke_ = false;
    bool network_complementarity_ = false;
    bool network_free_wells_ = false;
    bool network_group_rows_ = false;
    bool network_safeguarded_step_ = false;
    Scalar network_safeguard_share_ = 0.0;
    Scalar newton_marginal_shut_ = 0.0;
    bool newton_cliff_shut_ = false;
    bool newton_line_search_ = false;
    bool newton_group_active_set_ = false;
    bool as_actual_rates_ = false;
    bool as_actual_rates_all_ = false;
    bool newton_fixed_controls_ = false;
    bool newton_exact_targets_ = false;
    bool newton_reopen_candidates_ = false;
    bool newton_check_ = false;
    mutable long newton_fixed_solves_ = 0;
    mutable long newton_fixed_rounds_ = 0;
    mutable long newton_fixed_fallbacks_ = 0;
    mutable std::map<std::string, ReopenPoint> network_reopens_;
    Scalar group_switch_tolerance_ = 0.0;
    mutable std::optional<GroupActiveSet> group_active_set_;
    /// --network-hold-dying-nodes: per production node, the pressure to hold
    /// it at this time step if its flow dies, and the liquid and gas rates it
    /// had (the last converged ones, or those of the wells re-opened there).
    struct HoldRef { Scalar pressure; Scalar liquid; Scalar gas; };
    bool hold_dying_nodes_ = false;
    std::map<std::string, HoldRef> hold_;
    std::set<std::string> hold_logged_;
    /// Nodes the simultaneous solve has held this time step, as holdDyingNode_() would.
    mutable std::set<std::string> newton_held_nodes_;
    /// Holds \p name at its HoldRef pressure if its flow has died and
    /// \p computed_pressure is above it; true if it did.
    bool holdDyingNode_(const std::string& name, Scalar& computed_pressure, int reportStepIdx);
    /// Nodes of trees whose solution the safeguard did not give the wells at
    /// once in the current pressure update.
    mutable std::set<std::string> newton_bounded_nodes_;
    std::map<std::string, Scalar> well_vfp_dp_;
    /// Last production solve per tree root: the inputs it was built from and
    /// what it gave. Inside a network sub-loop the wells are frozen, so the
    /// same inputs come back sub-iteration after sub-iteration.
    struct SolvedTree {
        std::vector<Scalar> inputs;
        std::map<std::string, Scalar> pressures;
        std::vector<std::string> order;                     // node names by index
        std::shared_ptr<const NetworkSolve::ProductionSystem<Scalar>> system;
        /// Per well: water/oil/gas rates (production positive) and bhp at the solution.
        std::map<std::string, std::pair<std::array<Scalar, 3>, Scalar>> wells;
        /// The safeguard gave its nodes the bounded step, not the solution.
        bool bounded = false;
        /// The converged unknowns, and the pressure update that last confirmed them.
        std::vector<Scalar> state;
        int update = -1;
        /// Per node index: d(node pressure)/d(extra water, oil, gas source at the node).
        std::map<int, std::array<Scalar, 3>> sensitivity;
        /// Per well: nonlinear over linear pressure response, for wells large
        /// enough to need it.
        std::map<std::string, Scalar> secant;
        /// --network-newton-group-active-set: what this solve decided.
        std::optional<GroupActiveSet> active_set;
        /// --network-newton-reopen-candidates: the candidates it lets flow.
        std::map<std::string, ReopenPoint> reopens;
    };
    mutable std::map<std::string, SolvedTree> last_production_solve_;
    /// The change of \p leaf's pressure when \p delta (network-weighted, by
    /// IndexTraits phase) is added there, from the last solved tree holding it:
    /// group rows, pools and the other wells' tubing respond. nullopt where no
    /// current solve covers the leaf or the well is in that solve.
    std::optional<Scalar> solvedNetworkResponse_(const std::string& well, const std::string& leaf,
                                                 const std::vector<Scalar>& delta) const;
    /// What the other group-controlled wells of a well's controlling group
    /// would give up to keep the group's target: per network node, the
    /// water/oil/gas rates of those under it, and their total in the target's mode.
    struct GroupCompensation {
        int update = -1;
        std::array<Scalar, 3> mode{};
        Scalar total = 0.0;
        std::map<std::string, std::array<Scalar, 3>> under;
    };
    const GroupCompensation& groupCompensation_(const std::string& well) const;
    mutable std::map<std::string, GroupCompensation> group_compensation_;
    /// The rate (control phase) a well of a solved tree can produce against
    /// its own back-pressure: the q at which its THP potential at the node
    /// pressure, moved by its own rate change from the solved rate with the
    /// rest of the network fixed, equals q. nullopt where the back-pressure
    /// cannot be evaluated (no reference, autochoke on the chain, no solved
    /// rates for the well).
    std::optional<Scalar>
    ownBackpressurePotential_(const SolvedTree& tree,
                              const NetworkSolve::ProductionSystem<Scalar>& system,
                              const typename NetworkSolve::ProductionSystem<Scalar>::Well& well,
                              Scalar node_pressure) const;
    /// Wells the complementarity solve shut earlier in this report step. A
    /// dying well the network shuts, the well model stops, and the pressure
    /// it leaves behind re-opens -- 581 stops on one well in one run.
    mutable std::set<std::string> network_shut_;
    double network_shut_time_ = -1.0, network_shut_dt_ = -1.0;
    /// Fail fast: after this many failed production solves of a tree in one
    /// time step, the rest of the step uses the relaxed update (0: no limit).
    int newton_max_failures_ = 0;
    int newton_pin_blockers_ = 0;
    bool newton_relaxed_retry_ = false;
    mutable bool newton_retry_requested_ = false;
    /// Start of the time step being redone with the relaxed update; every
    /// attempt at a step starting there skips the simultaneous solve.
    mutable std::optional<double> newton_relaxed_time_;
    int newton_max_iterations_ = 50;
    int newton_trees_attempted_ = 0;
    int newton_trees_solved_ = 0;
    bool newton_full_step_ = true;
    /// What the simulator asks of a network solve. The tolerance is on the
    /// scaled residual, so it is dimensionless; past the iteration limit the
    /// relaxed update takes over for that sub-iteration. A solve whose residual
    /// has not improved for 8 iterations with a fixed active set is handed back
    /// at once: every rank solves the system, so a failing solve costs all of them.
    NetworkSolve::Parameters<Scalar> solveParams() const
    { return {Scalar{1e-2}, newton_max_iterations_, 8}; }
    /// Producers' network-weighted rates (water, oil, gas; production
    /// positive) and leaf node at the last production pressure update: the
    /// rates the branch data were computed with.
    struct BackpressureRef { std::string node; Scalar efficiency; std::array<Scalar, 3> rates; bool grup = false; };
    std::map<std::string, BackpressureRef> backpressure_ref_;
    int backpressure_step_ = -1;
    /// Counts production pressure updates; solved trees and caches carry the one they belong to.
    int pressure_update_ = 0;
    mutable std::map<std::string, int> newton_step_failures_;
    mutable double newton_solve_time_ = 0.0;
    mutable long newton_solves_ = 0;
    mutable long newton_failed_solves_ = 0;
public:
    /// Called at each network balance; a new time step forgets the shuts.
    /// A report step was too long: wells shut on an early iterate stayed
    /// shut for weeks and the step chopped (27 -> 88 time steps).
    void noteNetworkTimeStep(const double time, const double dt)
    {
        if (time != network_shut_time_ || dt != network_shut_dt_) {
            network_shut_.clear();
            newton_step_failures_.clear();
            network_shut_time_ = time;
            network_shut_dt_ = dt;
        }
    }
protected:
    bool gaslift_network_response_ = false;
    bool balancer_backpressure_ = false;
    bool backpressure_group_aware_ = false;
    std::string network_dump_prefix_;
    mutable int network_dumps_written_ = 0;

    // Nodes without a valid VFP solution in the last evaluation (per domain); not serialized,
    // recomputed on every updatePressures().
    std::array<std::set<std::string>, details::domainIndex(details::NetworkDomain::Count)> domain_invalid_nodes_;
    int invalid_nodes_report_step_{-1};
    // Per node: state of the bracketing/secant pressure update. Not serialized.
    std::array<std::map<std::string, NodePressureUpdater<Scalar>>,
               details::domainIndex(details::NetworkDomain::Count)> pressure_updaters_;
    // Valid network pressures for output and initialization for safe restart after failed iterations
    std::map<std::string, Scalar> last_valid_node_pressures_;
    // Valid network branch pressure drops and flow rates for output (outlet branch for production network, inlet branch for injection network) for safe restart after failed iterations
    std::map<std::string, data::BranchData> last_valid_branch_data_;
    std::array<std::map<std::string, Scalar>, details::domainIndex(details::NetworkDomain::Count)> last_valid_domain_node_pressures_;
    std::array<std::map<std::string, data::BranchData>, details::domainIndex(details::NetworkDomain::Count)> last_valid_domain_branch_data_;
    // Cached auto-choke THP values used when balancing network groups.
    std::map<std::string, Scalar> well_group_thp_calc_;
};

} // namespace Opm

#endif

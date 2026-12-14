/*
  Copyright 2026 Equinor ASA.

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
#ifndef OPM_NETWORK_GAS_LIFT_HEADER_INCLUDED
#define OPM_NETWORK_GAS_LIFT_HEADER_INCLUDED

#include <opm/simulators/wells/network/NetworkProductionSystem.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Opm::NetworkSolve {

// ---------------------------------------------------------------------------
// Gas lift optimisation on a solved production network
//
// The economics are those of LIFTOPT/WLIFTOPT/GLIFTOPT: lift gas moves in
// whole increments while the weighted oil it gains exceeds the minimum
// economic gradient times the lift gas spent plus the weighted produced gas,
// that is, while
//
//     V = sum_j alpha_w,j q_o,j  -  e (sum_i a_i + sum_j alpha_g,j q_g,j)
//
// rises. The rates are those of the whole tree, with every node pressure, rate
// limit and group share responding: an increment that only takes oil from the
// well's neighbours gains nothing, and neither does one for a well held at its
// share of a group target.
//
// Moves are ranked from one linearisation about the converged state. With F_x
// the converged Jacobian, F_x^T lambda = grad V gives every candidate's change
// of V as -lambda . dF, where dF is the change of the residual the new alq
// makes at the converged state: the well's tubing row and its node's gas
// balance. The best move is then made and the tree solved again, and the move
// is kept only if the solved tree gains what it costs. Every kept move raises
// V, so the allocation cannot cycle.
// ---------------------------------------------------------------------------

/// A well whose lift gas is optimised (WLIFTOPT item 2 YES).
template<class Scalar>
struct GasLiftWell
{
    int well = -1;              ///< index in the system
    Scalar increment = 0.0;     ///< LIFTOPT item 1
    Scalar min_alq = 0.0;       ///< WLIFTOPT item 5, at least zero
    Scalar max_alq = 0.0;       ///< WLIFTOPT item 3, or the largest ALQ of its table
    /// WLIFTOPT item 5 negative: at least the lift gas it needs to flow,
    /// whatever that is worth.
    bool keep_flowing = false;
};

/// A group with a GLIFTOPT limit on its lift gas or on its total gas.
template<class Scalar>
struct GasLiftGroup
{
    std::string name;
    std::vector<int> wells;          ///< every well of the system under it
    Scalar max_lift = -1.0;          ///< none if negative
    Scalar max_total_gas = -1.0;     ///< none if negative
    Scalar outside_lift = 0.0;       ///< lift gas of its producers outside the system
    Scalar outside_gas = 0.0;        ///< produced gas of its producers outside the system
};

/// A production group with rate targets (GCONPROD) above wells of the system.
/// Production beyond a target is not produced: the group's wells are cut
/// back by the ratio of target to rate, as group control would.
template<class Scalar>
struct GasLiftRateLimit
{
    int parent = -1;                  ///< index of the parent; parents first
    Scalar efficiency = 1.0;          ///< GEFAC: what it passes on to its parent
    std::vector<int> wells;           ///< the system wells directly under it
    /// ORAT, WRAT, GRAT, LRAT targets; none where not positive.
    std::array<Scalar, 4> target{};
    /// Water, oil, gas of its producers outside the system and of satellites.
    std::array<Scalar, 3> other{};
};

template<class Scalar>
struct GasLiftSettings
{
    Scalar eco_gradient = 0.0;       ///< LIFTOPT item 2
    /// Per system well: WLIFTOPT items 4 and 6; 1 and 0 for the other wells.
    std::vector<Scalar> oil_weight;
    std::vector<Scalar> gas_weight;
    std::vector<GasLiftRateLimit<Scalar>> rate_limits;
    /// Nonlinear solves allowed in one call; each confirms or undoes one move.
    int max_solves = 200;
    /// A move that shifts a node pressure by more than this per increment has
    /// landed on another root of the network, not on its response to the move.
    Scalar max_pressure_jump = Scalar{20} * unit::barsa;
};

template<class Scalar>
struct GasLiftOutcome
{
    bool solved = false;                          ///< the solve it started from converged
    std::vector<Scalar> alq;                      ///< per GasLiftWell
    /// Per GasLiftWell: water, oil and gas it could produce at its node
    /// pressure in the final solve, its limits aside; zero if it cannot lift.
    std::vector<std::array<Scalar, 3>> potential;
    Scalar oil_before = 0.0, oil_after = 0.0;     ///< weighted oil
    Scalar lift_before = 0.0, lift_after = 0.0;
    Scalar value_before = 0.0, value_after = 0.0;
    int moves = 0, undone = 0, solves = 0, trials = 0;
    std::string log;
};

template<class Scalar>
GasLiftOutcome<Scalar>
optimizeGasLift(ProductionSystem<Scalar> system,
                const std::vector<Scalar>& node_pressure,
                const Parameters<Scalar>& params,
                const std::vector<GasLiftWell<Scalar>>& lifted,
                const std::vector<GasLiftGroup<Scalar>>& groups,
                const GasLiftSettings<Scalar>& settings)
{
    using Sys = ProductionSystem<Scalar>;
    using State = typename Sys::State;
    const int nl = static_cast<int>(lifted.size());
    const int nw = system.numWells();
    const int ng = static_cast<int>(groups.size());
    const Scalar e = settings.eco_gradient;
    constexpr Scalar day = 86400.0;

    GasLiftOutcome<Scalar> out;
    std::vector<Scalar> a(nl);
    std::vector<int> lifted_of(nw, -1);
    for (int i = 0; i < nl; ++i) {
        a[i] = system.wells()[lifted[i].well].alq;
        lifted_of[lifted[i].well] = i;
    }
    out.alq = a;
    out.potential.assign(nl, std::array<Scalar, 3>{});

    // A well the network holds at its group share is held by a rate limit
    // here: whether it still delivers that at less lift gas is then the
    // network's answer, not an assumption.
    for (const auto& l : lifted) {
        system.wellToModify(l.well).pinned = false;
    }
    system.setAnalyticJacobian(true);
    system.finish();

    const auto nodeP = [&](const std::vector<Scalar>& p, const int node) {
        return node == 0 ? system.terminalPressure() : p[node];
    };
    // On a rate or bhp control although its tubing cannot lift at its node
    // pressure: the control rule takes thp as unavailable there, and the rate
    // shown is the limit's, which the well never produces.
    const auto unlifted = [&](const std::vector<Scalar>& p, const int w) {
        const auto& well = system.wells()[w];
        const auto c = system.control(w);
        return !well.pinned && !well.shut && Sys::hasTubing(well)
            && c != Sys::Control::Thp && c != Sys::Control::Shut && c != Sys::Control::Cmpl
            && !(system.thpPotential(well, nodeP(p, well.node)) > Scalar{0});
    };
    const auto solveFrom = [&](const std::vector<Scalar>& p) {
        ++out.solves;
        return solve(system, p, params, FullStep{});
    };

    // The solve the optimisation starts from. An optimised well its tubing
    // cannot lift there is dead, and shut: lift gas may revive it, and the
    // gain is then measured from nothing, not from a rate it never had.
    auto r = solveFrom(node_pressure);
    for (int round = 0; round < 3 && r.converged; ++round) {
        std::string dead;
        for (const auto& l : lifted) {
            if (unlifted(r.node_pressure, l.well)) {
                system.wellToModify(l.well).shut = true;
                dead += " " + system.wells()[l.well].name;
            }
        }
        if (dead.empty()) {
            break;
        }
        out.log += fmt::format(" dead:{};", dead);
        system.finish();
        r = solveFrom(r.node_pressure);
    }
    if (!r.converged) {
        return out;
    }
    out.solved = true;
    State x = r.state;
    std::vector<Scalar> p = r.node_pressure;

    // Per well, the share of its rates its groups' targets let through, and
    // whether any group above it is at a target, so that more of its rate is
    // not produced (for the linearisation, which cannot see the cut).
    const auto& limits = settings.rate_limits;
    const int nlim = static_cast<int>(limits.size());
    std::vector<int> limit_of(nw, -1);
    for (int k = 0; k < nlim; ++k) {
        for (const int w : limits[k].wells) {
            limit_of[w] = k;
        }
    }
    const auto cuts = [&](const Sys& sys, const State& s) {
        std::vector<std::array<Scalar, 3>> rate(nlim);
        std::vector<Scalar> f(nlim, Scalar{1});
        std::vector<char> at(nlim, 0);
        for (int k = nlim - 1; k >= 0; --k) {
            for (int ph = 0; ph < 3; ++ph) {
                rate[k][ph] += limits[k].other[ph];
            }
            for (const int w : limits[k].wells) {
                for (int ph = 0; ph < 3; ++ph) {
                    rate[k][ph] += sys.wells()[w].efficiency * std::max(s[sys.qwIdx(w, ph)], Scalar{0});
                }
            }
            const std::array<Scalar, 4> mode{rate[k][1], rate[k][0], rate[k][2], rate[k][0] + rate[k][1]};
            for (int m = 0; m < 4; ++m) {
                const Scalar t = limits[k].target[m];
                if (t > Scalar{0} && mode[m] > Scalar{0}) {
                    f[k] = std::min(f[k], t / mode[m]);
                    at[k] |= mode[m] >= t * (Scalar{1} - Scalar{1e-4});
                }
            }
            if (const int up = limits[k].parent; up >= 0) {
                for (int ph = 0; ph < 3; ++ph) {
                    rate[up][ph] += limits[k].efficiency * f[k] * rate[k][ph];
                }
            }
        }
        std::vector<Scalar> share(nw, Scalar{1});
        std::vector<char> limited(nw, 0);
        for (int w = 0; w < nw; ++w) {
            for (int k = limit_of[w]; k >= 0; k = limits[k].parent) {
                share[w] *= f[k];
                limited[w] |= at[k];
            }
        }
        return std::pair{share, limited};
    };

    struct Totals { Scalar oil = 0.0, gas = 0.0, lift = 0.0; };
    const auto totals = [&](const Sys& sys, const State& s, const std::vector<Scalar>& alq) {
        Totals t;
        const auto share = cuts(sys, s).first;
        for (int w = 0; w < nw; ++w) {
            const Scalar eff = sys.wells()[w].efficiency * share[w];
            t.oil += settings.oil_weight[w] * eff * s[sys.qwIdx(w, 1)];
            t.gas += settings.gas_weight[w] * eff * s[sys.qwIdx(w, 2)];
        }
        for (const Scalar v : alq) {
            t.lift += v;
        }
        return t;
    };
    const auto value = [&](const Totals& t) { return t.oil - e * (t.lift + t.gas); };
    // A group's lift gas, and its produced gas, at a state.
    const auto groupLift = [&](const int k, const std::vector<Scalar>& alq) {
        Scalar s = groups[k].outside_lift;
        for (const int w : groups[k].wells) {
            const int i = lifted_of[w];
            s += system.wells()[w].efficiency * (i >= 0 ? alq[i] : system.wells()[w].alq);
        }
        return s;
    };
    const auto groupGas = [&](const int k, const State& s) {
        Scalar g = groups[k].outside_gas;
        for (const int w : groups[k].wells) {
            g += system.wells()[w].efficiency * std::max(s[system.qwIdx(w, 2)], Scalar{0});
        }
        return g;
    };
    const auto overLimits = [&](const State& s, const std::vector<Scalar>& alq) {
        constexpr Scalar tol = Scalar{1e-6} / day;
        std::vector<char> over(ng, 0);
        for (int k = 0; k < ng; ++k) {
            const Scalar lift = groupLift(k, alq);
            over[k] = (groups[k].max_lift >= Scalar{0} && lift > groups[k].max_lift + tol)
                   || (groups[k].max_total_gas >= Scalar{0}
                       && groupGas(k, s) + lift > groups[k].max_total_gas + tol);
        }
        return over;
    };
    const auto inGroup = [&](const int k, const int i) {
        const auto& w = groups[k].wells;
        return std::find(w.begin(), w.end(), lifted[i].well) != w.end();
    };

    Totals t = totals(system, x, a);
    out.oil_before = t.oil;
    out.lift_before = t.lift;
    out.value_before = value(t);

    // Make the move (lifted index and new alq per change), solve, and keep it
    // if the solved tree is worth more for it -- or, for a move a group limit
    // forces, if it leaves no group newly over its limit. Undone otherwise.
    const auto tryMove = [&](const std::vector<std::pair<int, Scalar>>& changes,
                             const bool forced, const char* what, const Scalar predicted) {
        std::vector<char> unlifted_before(nw, 0);
        for (int w = 0; w < nw; ++w) {
            unlifted_before[w] = unlifted(p, w);
        }
        const auto over_before = overLimits(x, a);
        auto saved = system;
        auto b = a;
        bool refinish = false;
        Scalar increments = 0.0;
        std::string desc;
        for (const auto& [i, alq] : changes) {
            b[i] = alq;
            increments += std::abs(alq - a[i]) / lifted[i].increment;
            system.setWellAlq(lifted[i].well, alq);
            auto& well = system.wellToModify(lifted[i].well);
            if (well.shut && alq > a[i]) {
                well.shut = false;
                refinish = true;
            }
            desc += fmt::format(" {} {:.6g}->{:.6g}", well.name, a[i] * day, alq * day);
        }
        if (refinish) {
            system.finish();
        }
        const auto rn = solveFrom(p);
        std::string why;
        Totals tn;
        if (!rn.converged) {
            why = "no solve";
        } else {
            Scalar jump = 0.0;
            for (std::size_t n = 1; n < p.size(); ++n) {
                jump = std::max(jump, std::abs(rn.node_pressure[n] - p[n]));
            }
            if (jump > settings.max_pressure_jump * std::max(increments, Scalar{1})) {
                why = fmt::format("a node moved {:.3g} bar", jump / unit::barsa);
            }
            for (int w = 0; w < nw && why.empty(); ++w) {
                if (!unlifted_before[w] && unlifted(rn.node_pressure, w)) {
                    why = fmt::format("{} cannot lift", system.wells()[w].name);
                }
            }
            const auto over_after = overLimits(rn.state, b);
            for (int k = 0; k < ng && why.empty(); ++k) {
                if (over_after[k] && !over_before[k]) {
                    why = fmt::format("{} over its GLIFTOPT limit", groups[k].name);
                }
            }
            tn = totals(system, rn.state, b);
            const Scalar gain = value(tn) - value(t);
            if (why.empty() && !forced && !(gain > Scalar{1e-3} / day)) {
                why = fmt::format("value {:+.4g}", gain * day);
            }
        }
        if (!why.empty()) {
            system = std::move(saved);
            ++out.undone;
            out.log += fmt::format(" {}{} (predicted {:+.4g}) undone: {};", what, desc,
                                   predicted * day, why);
            return false;
        }
        ++out.moves;
        out.log += fmt::format(" {}{} value {:+.4g} (predicted {:+.4g});", what, desc,
                               (value(tn) - value(t)) * day, predicted * day);
        x = rn.state;
        p = rn.node_pressure;
        a = std::move(b);
        t = tn;
        return true;
    };

    // A candidate change of one well's lift gas: its predicted change of V,
    // and of the produced gas of each group with a total gas limit.
    struct Candidate
    {
        int i = -1;
        Scalar alq = 0.0;
        Scalar gain = 0.0;
        std::vector<Scalar> d_gas;
    };
    std::vector<char> no_inc(nl, 0), no_dec(nl, 0);
    while (out.solves < settings.max_solves) {
        const int n = system.size();
        const auto J = system.jacobian(x);
        DenseMatrix<Scalar> JT(n);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                JT(i, j) = J(j, i);
            }
        }
        std::vector<Scalar> go(n, Scalar{0}), gg(n, Scalar{0}), lam_oil, lam_gas;
        const auto [share, limited] = cuts(system, x);
        for (int w = 0; w < nw; ++w) {
            const Scalar eff = limited[w] ? Scalar{0} : system.wells()[w].efficiency * share[w];
            go[system.qwIdx(w, 1)] = settings.oil_weight[w] * eff;
            gg[system.qwIdx(w, 2)] = settings.gas_weight[w] * eff;
        }
        if (!JT.solve(go, lam_oil) || !JT.solve(gg, lam_gas)) {
            out.log += " singular Jacobian;";
            break;
        }
        std::vector<std::vector<Scalar>> lam_group(ng);
        for (int k = 0; k < ng; ++k) {
            if (groups[k].max_total_gas < Scalar{0}) {
                continue;
            }
            std::vector<Scalar> gk(n, Scalar{0});
            for (const int w : groups[k].wells) {
                gk[system.qwIdx(w, 2)] = system.wells()[w].efficiency;
            }
            if (!JT.solve(gk, lam_group[k])) {
                lam_group[k].clear();
            }
        }

        const auto predict = [&](const int i, const Scalar alq) -> std::optional<Candidate> {
            ++out.trials;
            Candidate c;
            c.i = i;
            c.alq = alq;
            c.d_gas.assign(ng, Scalar{0});
            Scalar d_oil = 0.0, d_wgas = 0.0;
            const auto& well = system.wells()[lifted[i].well];
            if (well.shut && alq > a[i]) {
                // Dead at its current lift gas, so its linearisation says
                // nothing: solve the tree with it revived.
                auto probe = system;
                probe.setWellAlq(lifted[i].well, alq);
                probe.wellToModify(lifted[i].well).shut = false;
                probe.finish();
                ++out.solves;
                const auto rp = solve(probe, p, params, FullStep{});
                if (!rp.converged) {
                    return std::nullopt;
                }
                const auto tp = totals(probe, rp.state, a);
                d_oil = tp.oil - t.oil;
                d_wgas = tp.gas - t.gas;
            } else {
                for (const auto& [row, dF] : system.alqResidualChange(x, lifted[i].well, alq)) {
                    d_oil -= lam_oil[row] * dF;
                    d_wgas -= lam_gas[row] * dF;
                    for (int k = 0; k < ng; ++k) {
                        if (!lam_group[k].empty()) {
                            c.d_gas[k] -= lam_group[k][row] * dF;
                        }
                    }
                }
            }
            c.gain = d_oil - e * (alq - a[i] + d_wgas);
            return c;
        };
        // The groups whose limit the candidate would take it over.
        const auto limitsHit = [&](const Candidate& c) {
            std::vector<int> hit;
            const Scalar d_lift = system.wells()[lifted[c.i].well].efficiency * (c.alq - a[c.i]);
            for (int k = 0; k < ng; ++k) {
                if (!inGroup(k, c.i)) {
                    continue;
                }
                const Scalar lift = groupLift(k, a) + d_lift;
                const bool lift_hit = groups[k].max_lift >= Scalar{0} && d_lift > Scalar{0}
                    && lift > groups[k].max_lift * (Scalar{1} + Scalar{1e-9});
                const bool gas_hit = groups[k].max_total_gas >= Scalar{0}
                    && d_lift + c.d_gas[k] > Scalar{0}
                    && groupGas(k, x) + c.d_gas[k] + lift > groups[k].max_total_gas;
                if (lift_hit || gas_hit) {
                    hit.push_back(k);
                }
            }
            return hit;
        };

        std::vector<Candidate> increases, decreases;
        for (int i = 0; i < nl; ++i) {
            const auto& l = lifted[i];
            const auto& well = system.wells()[l.well];
            if (!no_inc[i] && a[i] < l.max_alq) {
                Scalar alq = std::min(a[i] + l.increment, l.max_alq);
                if (well.shut) {
                    // A dead well gets what it needs to lift at its node
                    // pressure, in whole increments (findFirstFlowingALQ_).
                    auto revived = well;
                    revived.shut = false;
                    for (;; alq = std::min(alq + l.increment, l.max_alq)) {
                        revived.alq = alq;
                        if (system.thpPotential(revived, nodeP(p, well.node)) > Scalar{0}
                            || !(alq < l.max_alq)) {
                            break;
                        }
                    }
                    revived.alq = alq;
                    if (!(system.thpPotential(revived, nodeP(p, well.node)) > Scalar{0})) {
                        alq = a[i];
                    }
                }
                if (alq > a[i]) {
                    if (auto c = predict(i, alq)) {
                        increases.push_back(std::move(*c));
                    }
                }
            }
            // A dead well keeps what it has: taking it away is no test of whether it lifts.
            if (!no_dec[i] && !well.shut && a[i] > l.min_alq) {
                if (auto c = predict(i, std::max(a[i] - l.increment, l.min_alq))) {
                    decreases.push_back(std::move(*c));
                }
            }
        }
        static const bool trace = std::getenv("OPM_GLIFT_TRACE") != nullptr;
        if (trace) {
            out.log += " [";
            for (const auto* list : {&increases, &decreases}) {
                for (const auto& c : *list) {
                    const auto& well = system.wells()[lifted[c.i].well];
                    out.log += fmt::format(" {}{}{} {:.6g}->{:.6g} {:+.4g}", well.name, well.shut ? "/dead" : "",
                                           list == &increases ? "+" : "-", a[c.i] * day, c.alq * day, c.gain * day);
                }
            }
            for (int i = 0; i < nl; ++i) {
                const auto& well = system.wells()[lifted[i].well];
                if (well.shut && !std::any_of(increases.begin(), increases.end(),
                                              [i](const Candidate& c) { return c.i == i; })) {
                    out.log += fmt::format(" {}/dead no revival (no_inc {}, p {:.2f}, b {:.3g})", well.name,
                                           int(no_inc[i]), nodeP(p, well.node) / unit::barsa,
                                           well.ipr_b[well.cp]);
                }
            }
            out.log += " ]";
        }

        // A dead well that is to be kept flowing gets what it needs first.
        bool revived = false;
        for (const auto& c : increases) {
            const auto& l = lifted[c.i];
            if (!l.keep_flowing || !system.wells()[l.well].shut) {
                continue;
            }
            if (tryMove({{c.i, c.alq}}, /*forced=*/true, "flow", c.gain)) {
                std::fill(no_inc.begin(), no_inc.end(), 0);
                std::fill(no_dec.begin(), no_dec.end(), 0);
                revived = true;
            } else {
                no_inc[c.i] = 1;
            }
            break;
        }
        if (revived || std::any_of(increases.begin(), increases.end(), [&](const Candidate& c) {
                return lifted[c.i].keep_flowing && system.wells()[lifted[c.i].well].shut && !no_inc[c.i];
            })) {
            continue;
        }

        // A group over its limit gives up lift gas first, the least valuable first.
        const auto over = overLimits(x, a);
        const auto first_over = std::find(over.begin(), over.end(), char{1});
        if (first_over != over.end()) {
            const int k = static_cast<int>(std::distance(over.begin(), first_over));
            const Candidate* best = nullptr;
            for (const auto& c : decreases) {
                if (inGroup(k, c.i) && (!best || c.gain > best->gain)) {
                    best = &c;
                }
            }
            if (!best) {
                out.log += fmt::format(" {} over its limit with nothing to take back;", groups[k].name);
                break;
            }
            if (tryMove({{best->i, best->alq}}, /*forced=*/true, "limit", best->gain)) {
                std::fill(no_inc.begin(), no_inc.end(), 0);
                std::fill(no_dec.begin(), no_dec.end(), 0);
                no_inc[best->i] = 1;
            } else {
                no_dec[best->i] = 1;
            }
            continue;
        }

        // The move that gains most: an increase within the limits, a decrease,
        // or, for an increase a limit blocks, that increase paid for by a
        // decrease of another well in every group it would take over (stage 2).
        struct Move
        {
            std::vector<std::pair<int, Scalar>> changes;
            Scalar gain = 0.0;
            const char* what = "";
            std::vector<int> given, taken;
        };
        std::optional<Move> best;
        const auto consider = [&](Move m) {
            if (m.gain > Scalar{0} && (!best || m.gain > best->gain)) {
                best = std::move(m);
            }
        };
        for (const auto& c : increases) {
            if (!(c.gain > Scalar{0})) {
                continue;
            }
            const auto hit = limitsHit(c);
            if (hit.empty()) {
                consider({{{c.i, c.alq}}, c.gain, "+", {c.i}, {}});
                continue;
            }
            for (const auto& d : decreases) {
                const bool donor = d.i != c.i
                    && std::all_of(hit.begin(), hit.end(), [&](const int k) { return inGroup(k, d.i); });
                if (donor) {
                    consider({{{c.i, c.alq}, {d.i, d.alq}}, c.gain + d.gain, "swap", {c.i}, {d.i}});
                }
            }
        }
        for (const auto& d : decreases) {
            consider({{{d.i, d.alq}}, d.gain, "-", {}, {d.i}});
        }
        if (!best) {
            break;
        }
        if (tryMove(best->changes, /*forced=*/false, best->what, best->gain)) {
            // The network moved: every candidate is open again, except taking
            // back what was just given and giving back what was just taken.
            std::fill(no_inc.begin(), no_inc.end(), 0);
            std::fill(no_dec.begin(), no_dec.end(), 0);
            for (const int i : best->given) { no_dec[i] = 1; }
            for (const int i : best->taken) { no_inc[i] = 1; }
        } else {
            for (const int i : best->given) { no_inc[i] = 1; }
            for (const int i : best->taken) { no_dec[i] = 1; }
        }
    }

    out.alq = a;
    out.oil_after = t.oil;
    out.lift_after = t.lift;
    out.value_after = value(t);
    for (int i = 0; i < nl; ++i) {
        const auto& well = system.wells()[lifted[i].well];
        if (well.shut) {
            continue;
        }
        if (const auto pot = system.potentialAt(lifted[i].well, nodeP(p, well.node))) {
            out.potential[i] = {(*pot)[0], (*pot)[1], (*pot)[2]};
        }
    }
    return out;
}

} // namespace Opm::NetworkSolve

#endif // OPM_NETWORK_GAS_LIFT_HEADER_INCLUDED

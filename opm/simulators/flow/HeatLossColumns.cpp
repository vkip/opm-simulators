/*
  Copyright 2026 Equinor ASA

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

#include <opm/simulators/flow/HeatLossColumns.hpp>

#include <opm/common/ErrorMacros.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace {

// Thomas algorithm for a tridiagonal system; lower[0] and upper[n-1] are not
// used. The solution replaces rhs.
void solveTridiagonal(const std::vector<double>& lower,
                      std::vector<double> diag,
                      const std::vector<double>& upper,
                      std::vector<double>& rhs)
{
    const auto n = diag.size();
    for (std::size_t j = 1; j < n; ++j) {
        const double w = lower[j] / diag[j - 1];
        diag[j] -= w * upper[j - 1];
        rhs[j] -= w * rhs[j - 1];
    }
    rhs[n - 1] /= diag[n - 1];
    for (std::size_t j = n - 1; j-- > 0;) {
        rhs[j] = (rhs[j] - upper[j] * rhs[j + 1]) / diag[j];
    }
}

} // anonymous namespace

namespace Opm {

HeatLossColumns::HeatLossColumns()
    : HeatLossColumns(Discretisation{})
{}

HeatLossColumns::HeatLossColumns(const Discretisation& discretisation)
    : discretisation_(discretisation)
{
    if (discretisation_.numCells < 1) {
        OPM_THROW(std::invalid_argument, "Heat-loss columns need at least one cell, not "
                  + std::to_string(discretisation_.numCells));
    }
    if (!(discretisation_.growth >= 1.0)) {
        OPM_THROW(std::invalid_argument, "Heat-loss column cells must not shrink away from the face: "
                  "growth " + std::to_string(discretisation_.growth));
    }
}

std::size_t HeatLossColumns::addColumn(const Column& column)
{
    if (!(column.area > 0.0) || !(column.length > 0.0) || !(column.conductivity > 0.0)
        || !(column.heatCapacity > 0.0) || !(column.cellConductance >= 0.0)) {
        OPM_THROW(std::invalid_argument, "Heat-loss column: area, length, conductivity and heat "
                  "capacity must be positive and the cell's conductance non-negative");
    }

    State state;
    state.column = column;
    const auto n = static_cast<std::size_t>(discretisation_.numCells);
    state.sizes.resize(n);
    double sum = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        state.sizes[j] = std::pow(discretisation_.growth, static_cast<double>(j));
        sum += state.sizes[j];
    }
    for (auto& size : state.sizes) {
        size *= column.length / sum;
    }
    state.deltaT.assign(n, 0.0);
    state.exteriorTemperature = column.initialTemperature;
    state.inletTemperature = column.initialTemperature;
    columns_.push_back(std::move(state));
    return columns_.size() - 1;
}

void HeatLossColumns::setFlow(const std::size_t idx, const double heatCapacityRate,
                              const double inletTemperature)
{
    auto& state = columns_[idx];
    state.flow = heatCapacityRate;
    state.inletTemperature = inletTemperature;
}

double HeatLossColumns::faceConductance_(const State& state)
{
    const auto& column = state.column;
    if (!(column.cellConductance > 0.0)) {
        return 0.0;
    }
    const double cell = column.cellConductance / column.area;
    const double first = column.conductivity / (0.5 * state.sizes.front());
    return 1.0 / (1.0 / cell + 1.0 / first);
}

void HeatLossColumns::assemble_(const State& state, const double dt, const bool coupled,
                                std::vector<double>& lower, std::vector<double>& diag,
                                std::vector<double>& upper, std::vector<double>& rhs) const
{
    const auto& column = state.column;
    const auto& sizes = state.sizes;
    const auto n = sizes.size();
    lower.assign(n, 0.0);
    diag.assign(n, 0.0);
    upper.assign(n, 0.0);
    rhs.assign(n, 0.0);

    for (std::size_t j = 0; j < n; ++j) {
        const double storage = column.heatCapacity * sizes[j] / dt;
        diag[j] = storage;
        rhs[j] = storage * state.deltaT[j];
    }
    for (std::size_t j = 0; j + 1 < n; ++j) {
        const double g = column.conductivity / (0.5 * (sizes[j] + sizes[j + 1]));
        diag[j] += g;
        diag[j + 1] += g;
        upper[j] = -g;
        lower[j + 1] = -g;
    }
    // The far end is held at the initial temperature.
    diag[n - 1] += column.conductivity / (0.5 * sizes[n - 1]);
    if (coupled) {
        diag[0] += faceConductance_(state);
    }

    // Fluid flowing through, upwind: each cell takes in its upstream
    // neighbour's temperature and passes on its own. Away from the face it
    // comes in at the inlet temperature and leaves at the far end; towards
    // the face it comes in at the far end at the initial temperature, which
    // is no change, and leaves through the face.
    const double w = state.flow / column.area;
    if (w > 0.0) {
        for (std::size_t j = 0; j < n; ++j) {
            diag[j] += w;
            if (j > 0) {
                lower[j] -= w;
            }
        }
        rhs[0] += w * (state.inletTemperature - column.initialTemperature);
    }
    else if (w < 0.0) {
        for (std::size_t j = 0; j < n; ++j) {
            diag[j] -= w;
            if (j + 1 < n) {
                upper[j] += w;
            }
        }
    }
}

void HeatLossColumns::prepareStep(const double dt)
{
    if (!(dt > 0.0)) {
        OPM_THROW(std::invalid_argument, "Heat-loss columns: the step length must be positive");
    }

    std::vector<double> lower, diag, upper, a, b;
    for (auto& state : columns_) {
        const auto& column = state.column;
        const double g = faceConductance_(state);
        if (!(g > 0.0)) {
            // No heat conducted, but fluid flowing out of the column through
            // the face leaves at its first cell's temperature.
            state.conductance = 0.0;
            state.exteriorTemperature = column.initialTemperature;
            if (state.flow < 0.0) {
                this->assemble_(state, dt, /*coupled=*/false, lower, diag, upper, a);
                solveTridiagonal(lower, diag, upper, a);
                state.exteriorTemperature += a.front();
            }
            continue;
        }

        // The column's temperatures at the end of the step are a + b dT_cell,
        // dT_cell the cell's change from the initial temperature; the heat
        // leaving the cell is g (dT_cell - dT_0) per unit area.
        this->assemble_(state, dt, /*coupled=*/true, lower, diag, upper, a);
        b.assign(a.size(), 0.0);
        b[0] = g;
        solveTridiagonal(lower, diag, upper, a);
        solveTridiagonal(lower, diag, upper, b);

        const double oneMinusB = 1.0 - b[0];
        state.conductance = column.area * g * oneMinusB;
        state.exteriorTemperature = column.initialTemperature + a[0] / oneMinusB;
    }
}

void HeatLossColumns::finishStep(const std::size_t idx, const double dt, const double heatRate)
{
    if (!(dt > 0.0)) {
        OPM_THROW(std::invalid_argument, "Heat-loss columns: the step length must be positive");
    }

    auto& state = columns_[idx];
    std::vector<double> lower, diag, upper, rhs;
    this->assemble_(state, dt, /*coupled=*/false, lower, diag, upper, rhs);
    rhs[0] += heatRate / state.column.area;
    solveTridiagonal(lower, diag, upper, rhs);
    state.deltaT = std::move(rhs);

    // What the fluid brought in through the face and took out at the far
    // end, as the upwind fluxes above had it.
    const double carried = (state.flow > 0.0)
        ? state.flow * (state.inletTemperature - state.column.initialTemperature)
        : state.flow * state.deltaT.front();
    state.cumulativeHeat += (heatRate + carried) * dt;
    state.cumulativeCarriedHeat += carried * dt;
    if (state.flow > 0.0) {
        state.cumulativeOutflowHeat += state.flow * state.deltaT.back() * dt;
        this->extend_(state);
    }
}

void HeatLossColumns::extend_(State& state) const
{
    // The far end holds the initial temperature, which a change the fluid
    // carries there, about to flow out, should not see. A hundredth of the
    // largest change, so as not to grow for conduction's tail.
    const auto largest = std::abs(*std::max_element(state.deltaT.begin(), state.deltaT.end(),
                                                    [](const double a, const double b)
                                                    { return std::abs(a) < std::abs(b); }));
    if (!(largest > 0.0) || !(std::abs(state.deltaT.back()) > 0.01 * largest)) {
        return;
    }
    const double target = 2.0 * state.column.length;
    while (state.column.length < target) {
        const double size = state.sizes.back() * discretisation_.growth;
        state.sizes.push_back(size);
        state.deltaT.push_back(0.0);
        state.column.length += size;
    }
}

std::vector<double> HeatLossColumns::cellCentres(const std::size_t idx) const
{
    const auto& sizes = columns_[idx].sizes;
    std::vector<double> centres(sizes.size());
    double face = 0.0;
    for (std::size_t j = 0; j < sizes.size(); ++j) {
        centres[j] = face + 0.5 * sizes[j];
        face += sizes[j];
    }
    return centres;
}

std::vector<double> HeatLossColumns::cellTemperatures(const std::size_t idx) const
{
    const auto& state = columns_[idx];
    std::vector<double> temperatures(state.deltaT.size());
    std::transform(state.deltaT.begin(), state.deltaT.end(), temperatures.begin(),
                   [&state](const double dT) { return state.column.initialTemperature + dT; });
    return temperatures;
}

double HeatLossColumns::defaultLength(const double conductivity, const double heatCapacity,
                                      const double duration)
{
    const double diffusivity = conductivity / heatCapacity;
    return std::max(1.0, 5.0 * std::sqrt(diffusivity * std::max(duration, 0.0)));
}

} // namespace Opm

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

#define BOOST_TEST_MODULE HeatLossColumnsTest
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/HeatLossColumns.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace {

constexpr double day = 86400.0;
constexpr double year = 365.0 * day;

// Rock of the model5 decks: THCROCK 124.6 kJ/(m day K), SPECROCK 2146 kJ/(m3 K).
constexpr double conductivity = 124.6e3 / day;
constexpr double heatCapacity = 2146.1e3;
constexpr double diffusivity = conductivity / heatCapacity;
constexpr double initialTemperature = 363.15;

Opm::HeatLossColumns::Column column(const double length, const double cellConductance)
{
    Opm::HeatLossColumns::Column c;
    c.area = 1.0;
    c.length = length;
    c.conductivity = conductivity;
    c.heatCapacity = heatCapacity;
    c.cellConductance = cellConductance;
    c.initialTemperature = initialTemperature;
    return c;
}

// Holds the face at initial + dT for the given time, returning the heat that
// entered the column [J] and the rate at the end [W].
std::pair<double, double> fixedFace(const double dT, const double duration, const double dt,
                                    const Opm::HeatLossColumns::Discretisation& disc = {})
{
    Opm::HeatLossColumns columns(disc);
    const double length = Opm::HeatLossColumns::defaultLength(conductivity, heatCapacity, duration);
    // A cell conductance far above the column's: the face is at the cell's temperature.
    columns.addColumn(column(length, 1.0e9));
    double rate = 0.0;
    for (double t = 0.0; t < duration - 0.5 * dt; t += dt) {
        columns.prepareStep(dt);
        rate = columns.conductance(0) * (initialTemperature + dT - columns.exteriorTemperature(0));
        columns.finishStep(0, dt, rate);
    }
    return {columns.cumulativeHeat(0), rate};
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(SemiInfiniteFixedFaceTemperature)
{
    // Semi-infinite rock whose face is suddenly cooled by 60 K: per unit area
    // the heat flow is lambda dT / sqrt(pi alpha t), and the heat that has
    // crossed 2 lambda dT sqrt(t / (pi alpha)).
    const double dT = -60.0;
    const double duration = 10.0 * year;
    const auto [heat, rate] = fixedFace(dT, duration, 10.0 * day);

    const double exactHeat = 2.0 * conductivity * dT * std::sqrt(duration / (std::numbers::pi * diffusivity));
    const double exactRate = conductivity * dT / std::sqrt(std::numbers::pi * diffusivity * duration);
    BOOST_TEST_MESSAGE("heat " << heat << " (exact " << exactHeat << "), rate " << rate
                       << " (exact " << exactRate << ")");
    BOOST_CHECK_CLOSE(heat, exactHeat, 2.0);
    BOOST_CHECK_CLOSE(rate, exactRate, 3.0);
}

BOOST_AUTO_TEST_CASE(StepLengthConvergence)
{
    const double duration = 3.0 * year;
    const auto [fine, fineRate] = fixedFace(-60.0, duration, 1.0 * day);
    const auto [coarse, coarseRate] = fixedFace(-60.0, duration, 30.0 * day);
    BOOST_TEST_MESSAGE("heat with 1-day steps " << fine << ", with 30-day steps " << coarse);
    BOOST_CHECK_CLOSE(coarse, fine, 3.0);
}

BOOST_AUTO_TEST_CASE(EnergyConservedWithCell)
{
    // A lumped cell, 60 K colder than the rock, warmed by the column alone:
    // what it gains, the column loses, to round-off. The column is long
    // enough that nothing reaches its far end.
    const double cellCapacity = 2.0e7;      // J/K
    const double cellConductance = 5.0;     // W/K
    const double duration = 2.0 * year;
    const double dt = 15.0 * day;

    Opm::HeatLossColumns columns;
    columns.addColumn(column(Opm::HeatLossColumns::defaultLength(conductivity, heatCapacity, duration),
                             cellConductance));

    const double startTemperature = initialTemperature - 60.0;
    double cellTemperature = startTemperature;
    for (double t = 0.0; t < duration - 0.5 * dt; t += dt) {
        columns.prepareStep(dt);
        const double K = columns.conductance(0);
        const double ext = columns.exteriorTemperature(0);
        // Backward Euler for the cell with the eliminated column.
        cellTemperature = (cellCapacity / dt * cellTemperature + K * ext) / (cellCapacity / dt + K);
        columns.finishStep(0, dt, K * (cellTemperature - ext));
    }

    BOOST_CHECK_GT(cellTemperature, startTemperature + 1.0);
    BOOST_CHECK_CLOSE(cellCapacity * (cellTemperature - startTemperature), -columns.cumulativeHeat(0), 1.0e-8);

    // The column's own heat content matches what crossed the face.
    const auto centres = columns.cellCentres(0);
    const auto temperatures = columns.cellTemperatures(0);
    double content = 0.0;
    double face = 0.0;
    for (std::size_t j = 0; j < centres.size(); ++j) {
        const double size = 2.0 * (centres[j] - face);
        face += size;
        content += heatCapacity * size * (temperatures[j] - initialTemperature);
    }
    BOOST_CHECK_CLOSE(face, columns.column(0).length, 1.0e-10);
    BOOST_CHECK_CLOSE(content, columns.cumulativeHeat(0), 0.1);
}

namespace {

// Water flowing at a Darcy velocity of 0.01 m/day: its heat capacity rate per
// unit area [W/(m2 K)].
constexpr double waterFlow = 4.18e6 * 0.01 / day;

// The column's temperature change at x [m] after t [s] of fluid flowing in
// at dT through a face held at it, in semi-infinite rock (Ogata and Banks).
double ogataBanks(const double dT, const double x, const double t)
{
    const double v = waterFlow / heatCapacity;
    const double s = 2.0 * std::sqrt(diffusivity * t);
    return 0.5 * dT * (std::erfc((x - v * t) / s) + std::exp(v * x / diffusivity) * std::erfc((x + v * t) / s));
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(AdvectionFromFixedFace)
{
    // Cold water flowing from the face into rock whose face is held at its
    // temperature: the front moves at the water's heat capacity rate over the
    // rock's heat capacity, smeared by conduction.
    const double dT = -60.0;
    const double duration = 2.0 * year;
    const double dt = 5.0 * day;
    const double length = 60.0;

    Opm::HeatLossColumns columns({200, 1.0});
    columns.addColumn(column(length, 1.0e9));
    columns.setFlow(0, waterFlow, initialTemperature + dT);
    for (double t = 0.0; t < duration - 0.5 * dt; t += dt) {
        columns.prepareStep(dt);
        const double rate = columns.conductance(0) * (initialTemperature + dT - columns.exteriorTemperature(0));
        columns.finishStep(0, dt, rate);
    }

    const auto centres = columns.cellCentres(0);
    const auto temperatures = columns.cellTemperatures(0);
    double worst = 0.0;
    double front = 0.0;
    double exactFront = 0.0;
    for (std::size_t j = 0; j < centres.size() && centres[j] < 30.0; ++j) {
        const double exact = ogataBanks(dT, centres[j], duration);
        worst = std::max(worst, std::abs(temperatures[j] - initialTemperature - exact));
        if (temperatures[j] - initialTemperature < 0.5 * dT) {
            front = centres[j];
        }
        if (exact < 0.5 * dT) {
            exactFront = centres[j];
        }
    }
    BOOST_TEST_MESSAGE("half the change reaches " << front << " m (exact " << exactFront
                       << " m, advective " << waterFlow / heatCapacity * duration
                       << " m), worst error " << worst << " K");
    BOOST_CHECK_LT(worst, 0.02 * std::abs(dT));
    BOOST_CHECK_CLOSE(front, exactFront, 3.0);

    // Whatever came in through the face is in the column, nothing having
    // reached its far end.
    double content = 0.0;
    for (std::size_t j = 0; j < centres.size(); ++j) {
        content += heatCapacity * (length / centres.size()) * (temperatures[j] - initialTemperature);
    }
    BOOST_CHECK_SMALL(columns.cumulativeOutflowHeat(0), 1.0e-6 * std::abs(content));
    BOOST_CHECK_CLOSE(content, columns.cumulativeHeat(0), 0.01);
}

BOOST_AUTO_TEST_CASE(ColumnGrowsWithTheFluid)
{
    // The same flow into a column far too short for it, with the default
    // cells: it lengthens as the change reaches its end, and follows the
    // exact solution as closely as its growing cells allow.
    const double dT = -60.0;
    const double duration = 2.0 * year;
    const double dt = 5.0 * day;

    Opm::HeatLossColumns columns;
    columns.addColumn(column(2.0, 1.0e9));
    columns.setFlow(0, waterFlow, initialTemperature + dT);
    for (double t = 0.0; t < duration - 0.5 * dt; t += dt) {
        columns.prepareStep(dt);
        const double rate = columns.conductance(0) * (initialTemperature + dT - columns.exteriorTemperature(0));
        columns.finishStep(0, dt, rate);
    }

    const auto centres = columns.cellCentres(0);
    const auto temperatures = columns.cellTemperatures(0);
    double worst = 0.0;
    for (std::size_t j = 0; j < centres.size(); ++j) {
        worst = std::max(worst, std::abs(temperatures[j] - initialTemperature
                                         - ogataBanks(dT, centres[j], duration)));
    }
    BOOST_TEST_MESSAGE("grown to " << columns.column(0).length << " m in " << centres.size()
                       << " cells, worst error " << worst << " K");
    BOOST_CHECK_GT(columns.column(0).length, 25.0);
    BOOST_CHECK_LT(worst, 0.1 * std::abs(dT));
    BOOST_CHECK_SMALL(columns.cumulativeOutflowHeat(0), 1.0e-2 * std::abs(columns.cumulativeHeat(0)));
}

BOOST_AUTO_TEST_CASE(FlowReversalBringsBackTheFluid)
{
    // A year of cold water flowing out through the face, then the flow
    // reverses: half a year later the water reaching the face is the water
    // that left half a year before it stopped, spread by conduction on the
    // way. The face conducts nothing, to see the fluid alone, and the fluid
    // leaves the column at its first cell's temperature. The default
    // discretisation has to follow a fine one.
    const double dT = -60.0;
    const double dt = 5.0 * day;
    const double length = Opm::HeatLossColumns::defaultLength(conductivity, heatCapacity, 2.0 * year);

    // The temperature change of the water reaching the face, and the
    // fraction of the heat that went out that has come back.
    const auto reverse = [&](const Opm::HeatLossColumns::Discretisation& disc)
    {
        Opm::HeatLossColumns columns(disc);
        columns.addColumn(column(length, 0.0));
        columns.setFlow(0, waterFlow, initialTemperature + dT);
        for (double t = 0.0; t < year - 0.5 * dt; t += dt) {
            columns.prepareStep(dt);
            columns.finishStep(0, dt, 0.0);
        }
        const double stored = columns.cumulativeHeat(0);
        columns.setFlow(0, -waterFlow, initialTemperature);
        for (double t = 0.0; t < 0.5 * year - 0.5 * dt; t += dt) {
            columns.prepareStep(dt);
            columns.finishStep(0, dt, 0.0);
        }
        columns.prepareStep(dt);
        return std::make_pair(columns.exteriorTemperature(0) - initialTemperature,
                              (stored - columns.cumulativeHeat(0)) / stored);
    };

    const auto [coarse, coarseReturned] = reverse({});
    const auto [fine, fineReturned] = reverse({400, 1.0});
    BOOST_TEST_MESSAGE("water reaching the face half a year after the reversal: " << coarse
                       << " K (fine " << fine << " K), having brought back " << coarseReturned
                       << " (fine " << fineReturned << ") of what went out");
    BOOST_CHECK_LT(fine, 0.4 * dT);
    BOOST_CHECK_CLOSE(coarse, fine, 10.0);
    BOOST_CHECK_CLOSE(coarseReturned, fineReturned, 10.0);
    BOOST_CHECK_GT(fineReturned, 0.25);
    BOOST_CHECK_LT(fineReturned, 0.5);
}

BOOST_AUTO_TEST_CASE(OutflowWithoutConduction)
{
    // Fluid that leaves the column through a face that conducts nothing
    // leaves at its first cell's temperature.
    Opm::HeatLossColumns columns;
    columns.addColumn(column(10.0, 0.0));
    columns.setFlow(0, waterFlow, initialTemperature - 60.0);
    for (int step = 0; step < 20; ++step) {
        columns.prepareStep(10.0 * day);
        columns.finishStep(0, 10.0 * day, 0.0);
    }
    columns.setFlow(0, -waterFlow, initialTemperature);
    columns.prepareStep(day);
    BOOST_CHECK_EQUAL(columns.conductance(0), 0.0);
    BOOST_CHECK_LT(columns.exteriorTemperature(0), initialTemperature - 30.0);
}

BOOST_AUTO_TEST_CASE(UncoupledColumn)
{
    Opm::HeatLossColumns columns;
    columns.addColumn(column(10.0, 0.0));
    columns.prepareStep(day);
    BOOST_CHECK_EQUAL(columns.conductance(0), 0.0);
    BOOST_CHECK_EQUAL(columns.exteriorTemperature(0), initialTemperature);
}

BOOST_AUTO_TEST_CASE(InvalidInput)
{
    BOOST_CHECK_THROW(Opm::HeatLossColumns({0, 1.3}), std::invalid_argument);
    BOOST_CHECK_THROW(Opm::HeatLossColumns({10, 0.9}), std::invalid_argument);

    Opm::HeatLossColumns columns;
    BOOST_CHECK_THROW(columns.addColumn(column(0.0, 1.0)), std::invalid_argument);
    BOOST_CHECK_THROW(columns.prepareStep(0.0), std::invalid_argument);
}

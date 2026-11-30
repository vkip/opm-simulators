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

#ifndef OPM_HEAT_LOSS_COLUMNS_HPP
#define OPM_HEAT_LOSS_COLUMNS_HPP

#include <cstddef>
#include <vector>

namespace Opm {

//! \brief Heat conduction into rock outside the model, one 1D column behind
//!        each boundary face it is attached to.
//!
//! \details A column runs from the face along its normal, through rock at
//!   rest that starts at the boundary cell's initial temperature and is held
//!   at it at the far end. Its cells grow geometrically away from the face.
//!   Over a time step the column is solved implicitly (backward Euler)
//!   together with the boundary cell; since the column is linear, its
//!   unknowns can be eliminated beforehand, and what the cell sees is a
//!   conductance K and an exterior temperature T_ext for the step: the heat
//!   leaving the cell through the face is K (T_cell - T_ext), exactly as the
//!   coupled system would give it. At the end of the step the column takes
//!   the heat that actually crossed the face, so energy is conserved even if
//!   the cell's conductivity changed during the step.
//!
//!   Fluid may also flow through a column (setFlow()), along it from the
//!   face or towards it, and carry its heat: upwind and implicit within the
//!   column, the fluid flowing in from the face at the temperature it was
//!   given, the boundary cell's, at the start of the step when eliminating
//!   and at its end when advancing; and from the far end at the initial
//!   temperature. The rock stands in for whatever lies beyond the face, so
//!   fluid that leaves the model and comes back later brings back the
//!   temperature it left with, as far as the rock has not changed it. How
//!   far the fluid carries a change is not known beforehand, so a column the
//!   fluid flows out through doubles its length, continuing its cells'
//!   growth, whenever the change reaches its far end.
//!
//!   All quantities are SI: m, s, K, W.
class HeatLossColumns
{
public:
    struct Discretisation
    {
        int numCells = 20;     //!< Cells per column.
        double growth = 1.3;   //!< Ratio of the sizes of neighbouring cells, from the face outwards.
    };

    struct Column
    {
        double area = 0.0;               //!< Face area [m2].
        double length = 0.0;             //!< Column length [m].
        double conductivity = 0.0;       //!< Thermal conductivity of the column's rock [W/(m K)].
        double heatCapacity = 0.0;       //!< Volumetric heat capacity of the column's rock [J/(m3 K)].
        double cellConductance = 0.0;    //!< The boundary cell's half-cell to the face [W/K].
        double initialTemperature = 0.0; //!< Of the column and the boundary cell [K].
    };

    HeatLossColumns();
    explicit HeatLossColumns(const Discretisation& discretisation);

    //! \brief Add a column, returning its index.
    std::size_t addColumn(const Column& column);

    std::size_t size() const { return columns_.size(); }

    //! \brief The column's description, as added, but for its length, which
    //!        grows as fluid carries a change to its far end.
    const Column& column(std::size_t idx) const { return columns_[idx].column; }

    //! \brief Fluid flowing through column \p idx over the coming step, until
    //!        changed: its heat capacity rate [W/K], mass rate times specific
    //!        heat, positive from the face into the column; and the
    //!        temperature [K] it has when it enters the column from the face.
    void setFlow(std::size_t idx, double heatCapacityRate, double inletTemperature);

    //! \brief Eliminate the columns for a step of length \p dt [s].
    void prepareStep(double dt);

    //! \brief Conductance K [W/K] of column \p idx over the prepared step.
    double conductance(std::size_t idx) const { return columns_[idx].conductance; }

    //! \brief Exterior temperature T_ext [K] of column \p idx over the prepared step.
    double exteriorTemperature(std::size_t idx) const { return columns_[idx].exteriorTemperature; }

    //! \brief Advance column \p idx over a step of length \p dt [s], in which
    //!        heat was conducted into it through the face at the rate
    //!        \p heatRate [W], and fluid flowed as last set.
    void finishStep(std::size_t idx, double dt, double heatRate);

    //! \brief Heat that has entered column \p idx through the face [J],
    //!        conducted and, relative to the initial temperature, carried by
    //!        the fluid.
    double cumulativeHeat(std::size_t idx) const { return columns_[idx].cumulativeHeat; }

    //! \brief The part of cumulativeHeat() that the fluid carried [J].
    double cumulativeCarriedHeat(std::size_t idx) const { return columns_[idx].cumulativeCarriedHeat; }

    //! \brief Heat that fluid has carried out of column \p idx at its far
    //!        end, relative to the initial temperature [J].
    double cumulativeOutflowHeat(std::size_t idx) const { return columns_[idx].cumulativeOutflowHeat; }

    //! \brief Distances of the column's cell centres from the face [m].
    std::vector<double> cellCentres(std::size_t idx) const;

    //! \brief Temperatures of the column's cells [K].
    std::vector<double> cellTemperatures(std::size_t idx) const;

    //! \brief A length that the column's temperature change does not reach
    //!        over \p duration [s]: five diffusion lengths, at least 1 m.
    static double defaultLength(double conductivity, double heatCapacity, double duration);

private:
    struct State
    {
        Column column;
        std::vector<double> sizes;         // cell sizes from the face outwards [m]
        std::vector<double> deltaT;        // cell temperatures minus the initial one [K]
        double conductance = 0.0;
        double exteriorTemperature = 0.0;
        double cumulativeHeat = 0.0;
        double cumulativeCarriedHeat = 0.0;
        double cumulativeOutflowHeat = 0.0;
        double flow = 0.0;                 // heat capacity rate into the column from the face [W/K]
        double inletTemperature = 0.0;     // of the fluid flowing in from the face [K]
    };

    // Per unit area: the column's matrix for a step, its right hand side, and
    // the conductance between the boundary cell's centre and the first cell's.
    void assemble_(const State& state, double dt, bool coupled,
                   std::vector<double>& lower, std::vector<double>& diag,
                   std::vector<double>& upper, std::vector<double>& rhs) const;

    static double faceConductance_(const State& state);

    // Double the column's length if fluid flowing out through it has carried
    // a change to its far end.
    void extend_(State& state) const;

    Discretisation discretisation_;
    std::vector<State> columns_;
};

} // namespace Opm

#endif // OPM_HEAT_LOSS_COLUMNS_HPP

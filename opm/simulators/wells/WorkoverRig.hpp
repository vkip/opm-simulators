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

#ifndef OPM_WORKOVER_RIG_HEADER_INCLUDED
#define OPM_WORKOVER_RIG_HEADER_INCLUDED

#include <algorithm>
#include <limits>

namespace Opm {

//! \brief The workover rig shared by the whole field, which limits the rate
//!        of automatic workovers when each takes a time (WORKLIM).
//!
//! Workovers are performed at the end of a time step.  The rig can take a
//! workover unless it is occupied until the end of that time step.  The
//! workover then occupies the rig from the start of the time step, or from
//! the end of its previous workover if that is later.
class WorkoverRig
{
public:
    static WorkoverRig serializationTestObject()
    {
        WorkoverRig result;
        result.free_time_ = 1234.5;
        return result;
    }

    //! \brief Assign the rig to a workover at the end of the time step
    //!        [\p step_start, \p step_end] that takes \p duration.
    //!
    //! \return Whether the rig could be assigned.  An occupied rig is left
    //!         unchanged, and the workover is postponed.
    bool assign(const double step_start, const double step_end, const double duration)
    {
        if (!(this->free_time_ < step_end)) {
            return false;
        }

        this->free_time_ = std::max(this->free_time_, step_start) + duration;
        return true;
    }

    //! \brief The time at which the rig finishes its last workover.
    double freeTime() const
    {
        return this->free_time_;
    }

    bool operator==(const WorkoverRig& rhs) const
    {
        return this->free_time_ == rhs.free_time_;
    }

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(free_time_);
    }

private:
    double free_time_{std::numeric_limits<double>::lowest()};
};

} // namespace Opm

#endif // OPM_WORKOVER_RIG_HEADER_INCLUDED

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

#include <config.h>

#define BOOST_TEST_MODULE WorkoverRigTest

#include <boost/test/unit_test.hpp>

#include <opm/simulators/wells/WorkoverRig.hpp>

BOOST_AUTO_TEST_CASE(NoDuration)
{
    Opm::WorkoverRig rig;

    BOOST_CHECK(rig.assign(0.0, 10.0, 0.0));
    BOOST_CHECK(rig.assign(0.0, 10.0, 0.0));
    BOOST_CHECK(rig.assign(10.0, 20.0, 0.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 10.0);
}

BOOST_AUTO_TEST_CASE(OccupiedUntilEndOfStep)
{
    Opm::WorkoverRig rig;

    // Two workovers due at the end of [270, 300], each taking 40 days.
    BOOST_CHECK(rig.assign(270.0, 300.0, 40.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 310.0);
    BOOST_CHECK(!rig.assign(270.0, 300.0, 40.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 310.0);

    // The rig is free before the end of [300, 330], and the next workover
    // starts when it is.
    BOOST_CHECK(rig.assign(300.0, 330.0, 40.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 350.0);

    // The rig starts a workover at the start of the step when it is free
    // by then.
    BOOST_CHECK(rig.assign(360.0, 375.0, 40.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 400.0);

    // Occupied until exactly the end of the step.
    BOOST_CHECK(!rig.assign(375.0, 400.0, 40.0));
    BOOST_CHECK(rig.assign(400.0, 410.0, 40.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 440.0);
}

BOOST_AUTO_TEST_CASE(ShortWorkovers)
{
    Opm::WorkoverRig rig;

    // Workovers of 20 days at the end of a step of 30 days: the second one
    // starts when the first one finishes, before the end of the step.
    BOOST_CHECK(rig.assign(270.0, 300.0, 20.0));
    BOOST_CHECK(rig.assign(270.0, 300.0, 20.0));
    BOOST_CHECK_EQUAL(rig.freeTime(), 310.0);
    BOOST_CHECK(!rig.assign(270.0, 300.0, 20.0));
}

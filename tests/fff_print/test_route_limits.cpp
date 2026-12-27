// Continuous routes: how far a step of a path and the seam may move.

#include <catch2/catch_test_macros.hpp>

#include <limits>

#include "libslic3r/GCode/RouteDefaults.hpp"

using namespace Slic3r::GCode::Routes;

TEST_CASE("Routes limits: there is none by default", "[Routes][Limits]")
{
    CHECK(MoveLimits{}.seam == std::numeric_limits<double>::infinity());
    CHECK(MoveLimits{}.hidden == std::numeric_limits<double>::infinity());
}

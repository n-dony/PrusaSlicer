#include "RouteOneCrossing.hpp"

namespace Slic3r::GCode::Routes {

PlanResult one_crossing(const Request &)
{
    return {std::nullopt, Refusal::NoRoom}; // STEP-21
}

} // namespace Slic3r::GCode::Routes

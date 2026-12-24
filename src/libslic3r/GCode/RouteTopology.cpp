#include "RouteTopology.hpp"

namespace Slic3r::GCode::Routes {

PlanResult plain_laps(const Request & /* request */)
{
    return {};
}

bool is_valid(const Plan & /* plan */, std::size_t /* loops */, double /* length */, std::string * /* why */)
{
    return false;
}

} // namespace Slic3r::GCode::Routes

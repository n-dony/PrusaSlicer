#include "RouteWalls.hpp"

namespace Slic3r::GCode::Routes {

WallSearch find_walls(const ExtrusionEntityCollection & /* island */, double /* layer_height */)
{
    return {};
}

} // namespace Slic3r::GCode::Routes

#include "RouteGeometry.hpp"

namespace Slic3r::GCode::Routes {

double sigmoid(double /* u */, double /* steepness */)
{
    return 0.;
}

std::optional<Built> build(const std::vector<LoopLine> & /* loops */, const Plan & /* plan */, const Shape & /* shape */, double /* reference_t0 */)
{
    return std::nullopt;
}

SmoothPath to_smooth_path(const std::vector<Sample> & /* samples */, const std::vector<LoopLine> & /* loops */, double /* layer_height */)
{
    return {};
}

} // namespace Slic3r::GCode::Routes

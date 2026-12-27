#include "libslic3r/GCode/RouteJoin.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

// The place of the loop nearest to `point`: the place, its arc on the loop and how far off it is.
struct Nearest
{
    Vec2d point;
    double arc, distance;
};

Nearest nearest(const LoopLine &line, const Vec2d &point)
{
    Nearest result{line.points.front(), 0., std::numeric_limits<double>::infinity()};
    for (std::size_t i = 0; i + 1 < line.points.size(); ++i) {
        Vec2d on;
        const double distance{std::sqrt(
            line_alg::distance_to_squared(Linef{line.points[i], line.points[i + 1]}, point, &on))};
        if (distance < result.distance)
            result = {on, line.arc[i] + (on - line.points[i]).norm(), distance};
    }
    return result;
}

// Mean spacing of a line, mm.
double spacing_of(const LoopLine &line)
{
    double sum{0.};
    for (std::size_t i = 0; i < line.attributes.size(); ++i)
        sum += (line.arc[i + 1] - line.arc[i]) *
            Flow::rounded_rectangle_extrusion_spacing(line.attributes[i].width, line.attributes[i].height);
    return sum / line.arc.back();
}

} // namespace

JoinChoice choose_join(const std::vector<JoinWall> &walls, const Points &starts, const double max_seam_move)
{
    // The order of preference, the better one first. The place of the start decides between equals, so that the
    // order of the lists does not.
    using Rank = std::tuple<bool, bool, long long, std::size_t, coord_t, coord_t>;

    JoinChoice result;
    Rank best{};
    double least{std::numeric_limits<double>::infinity()};
    for (const JoinWall &wall : walls) {
        const double length{wall.external.arc.back()};
        const double reach{JoinReach * spacing_of(wall.innermost)};
        for (std::size_t i = 0; i < starts.size(); ++i) {
            const Nearest beside_it{nearest(wall.innermost, unscaled(starts[i]))};
            double seam{std::fmod(nearest(wall.external, beside_it.point).arc - wall.behind, length)};
            seam += seam < 0. ? length : 0.;
            double moved{std::fmod(seam - wall.seam, length)};
            moved += moved > length / 2. ? -length : (moved < -length / 2. ? length : 0.);
            least = std::min(least, std::abs(moved));
            if (std::abs(moved) > max_seam_move)
                continue;
            const bool beside{beside_it.distance <= reach};
            const Rank rank{!beside, !wall.contour, std::llround(std::abs(moved) * 1e6), wall.index, starts[i].x(),
                starts[i].y()};
            if (!result.join || rank < best) {
                best = rank;
                result.join = Join{wall.index, i, seam, moved, beside};
            }
        }
    }
    if (!result.join && std::isfinite(least))
        result.needed = least;
    return result;
}

} // namespace Slic3r::GCode::Routes

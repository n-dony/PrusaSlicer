#include "libslic3r/GCode/RouteJoin.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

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

Vec2d point_at_arc(const LoopLine &line, const double arc)
{
    const double length{line.arc.back()};
    double at{std::fmod(arc, length)};
    at += at < 0. ? length : 0.;
    const auto after{std::upper_bound(line.arc.begin() + 1, line.arc.end() - 1, at)};
    const std::size_t i{std::size_t(after - line.arc.begin()) - 1};
    const double way{line.arc[i + 1] - line.arc[i]};
    return line.points[i] + (line.points[i + 1] - line.points[i]) * (way > 0. ? (at - line.arc[i]) / way : 0.);
}

double arc_near(const LoopLine &line, const Vec2d &point) { return nearest(line, point).arc; }

bool stretch_blocked(const LoopLine &line, const double from, const double to,
    const std::function<bool(const Vec2d &)> &blocked)
{
    if (!blocked)
        return false;
    const int steps{int(std::ceil((to - from) / BlockedStep))};
    for (int i = 0; i <= steps; ++i)
        if (blocked(point_at_arc(line, from + (to - from) * i / std::max(steps, 1))))
            return true;
    return false;
}

bool beside_line(const LoopLine &line, const Vec2d &point)
{
    return nearest(line, point).distance <= JoinReach * spacing_of(line);
}

JoinChoice choose_join(const std::vector<JoinWall> &walls, const Points &starts, const double max_seam_move)
{
    // The order of preference, the better one first. The place of the start decides between equals, so that the
    // order of the lists does not.
    using Rank = std::tuple<bool, long long, long long, std::size_t, coord_t, coord_t>;

    std::vector<std::pair<Rank, Join>> ranked;
    double least{std::numeric_limits<double>::infinity()};
    bool refused{false};
    for (const JoinWall &wall : walls) {
        const double length{wall.external.arc.back()};
        const double reach{JoinReach * spacing_of(wall.innermost)};
        // STEP-07: the place of the innermost line at which the nozzle arrives, if it is on it, and its arc on the
        // external.
        std::optional<Vec2d> arrives_at;
        double arrival_arc{0.};
        if (wall.short_start && wall.arrival) {
            if (const Nearest on{nearest(wall.innermost, *wall.arrival)}; on.distance <= reach) {
                arrives_at = on.point;
                arrival_arc = nearest(wall.external, on.point).arc;
            }
        }
        // The seam `seam` on the external, for the path which is to end at start `i`, or to start where the nozzle
        // arrives.
        const auto take = [&](double seam, const std::optional<std::size_t> i, const bool beside) {
            seam = std::fmod(seam, length);
            seam += seam < 0. ? length : 0.;
            if (wall.forbidden && wall.forbidden(seam)) {
                refused = true;
                return;
            }
            double moved{std::fmod(seam - wall.seam, length)};
            moved += moved > length / 2. ? -length : (moved < -length / 2. ? length : 0.);
            least = std::min(least, std::abs(moved));
            if (std::abs(moved) > max_seam_move)
                return;
            double travel{0.}, second{std::abs(moved)};
            bool lands{false};
            if (wall.arrival) {
                const Vec2d on_external{point_at_arc(wall.external, seam - wall.ahead)};
                const Vec2d tip{nearest(wall.innermost, on_external).point};
                travel = wall.before + (tip - *wall.arrival).norm();
                if (arrives_at) {
                    // STEP-07: the short start where the nozzle arrives, or at the nearer end of where it may.
                    const auto [from, to]{*wall.short_start};
                    double way{std::fmod(arrival_arc - seam - from, length)};
                    way += way < 0. ? length : 0.;
                    Vec2d start{*arrives_at};
                    if (const double wide{to - from}; way > wide)
                        start = nearest(wall.innermost,
                            point_at_arc(wall.external, seam + (way - wide < length - way ? to : from)))
                                    .point;
                    if (const double short_travel{wall.before + (start - *wall.arrival).norm()};
                        short_travel < travel - ShortGain) {
                        travel = short_travel;
                        lands = true;
                    }
                }
                if (i)
                    second = (unscaled(starts[*i]) - *wall.arrival).norm();
            }
            const Point start{i ? starts[*i] : Point{0, 0}};
            ranked.push_back({{!beside, std::llround(travel * 1e3), std::llround(second * 1e3), wall.index, start.x(),
                                  start.y()},
                {wall.index, i, seam, moved, beside, travel, lands}});
        };
        if (starts.empty()) {
            if (wall.arrival) {
                const Vec2d tip{nearest(wall.innermost, *wall.arrival).point};
                take(nearest(wall.external, tip).arc + wall.ahead, std::nullopt, true);
            }
            continue;
        }
        for (std::size_t i = 0; i < starts.size(); ++i) {
            const Nearest beside_it{nearest(wall.innermost, unscaled(starts[i]))};
            take(nearest(wall.external, beside_it.point).arc - wall.behind, i, beside_it.distance <= reach);
        }
    }
    std::sort(ranked.begin(), ranked.end(),
        [](const std::pair<Rank, Join> &a, const std::pair<Rank, Join> &b) { return a.first < b.first; });

    JoinChoice result;
    for (const auto &[rank, join] : ranked)
        result.joins.push_back(join);
    if (result.joins.empty() && std::isfinite(least))
        result.needed = least;
    result.blocked = result.joins.empty() && !std::isfinite(least) && refused;
    return result;
}

} // namespace Slic3r::GCode::Routes

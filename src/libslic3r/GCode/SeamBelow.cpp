#include "libslic3r/GCode/SeamBelow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

// What a line encloses.
struct Area
{
    Polygon polygon; // anticlockwise
    BoundingBox box;
};

std::vector<Area> areas_of(const std::vector<OuterLine> &lines)
{
    std::vector<Area> result;
    for (const OuterLine &line : lines) {
        Area area{line.loop->polygon(), {}};
        area.polygon.make_counter_clockwise();
        area.box = get_extents(area.polygon);
        result.push_back(std::move(area));
    }
    return result;
}

// The place of the loop nearest to `point`, mm.
Vec2d nearest_on_loop(const ExtrusionLoop &loop, const Vec2d &point)
{
    Vec2d result{Vec2d::Zero()};
    double least{std::numeric_limits<double>::infinity()};
    for (const ExtrusionPath &path : loop.paths)
        for (std::size_t i = 1; i < path.polyline.size(); ++i) {
            Vec2d on;
            const double distance{line_alg::distance_to_squared(
                Linef{unscaled(path.polyline.points[i - 1]), unscaled(path.polyline.points[i])}, point, &on)};
            if (distance < least) {
                least = distance;
                result = on;
            }
        }
    return result;
}

} // namespace

std::vector<LinePair> overlapping(const std::vector<OuterLine> &above, const std::vector<OuterLine> &below)
{
    const std::vector<Area> of_above{areas_of(above)}, of_below{areas_of(below)};
    std::vector<LinePair> result;
    for (std::size_t a = 0; a < above.size(); ++a)
        for (std::size_t b = 0; b < below.size(); ++b) {
            if (above[a].hole != below[b].hole || !of_above[a].box.overlap(of_below[b].box))
                continue;
            double area{0.};
            for (const Polygon &piece : intersection(Polygons{of_above[a].polygon}, Polygons{of_below[b].polygon}))
                area += piece.area();
            if (area > 0.)
                result.push_back({a, b, area * SCALING_FACTOR * SCALING_FACTOR});
        }
    return result;
}

std::vector<Held> held_places(const std::vector<OuterLine> &above, const std::vector<OuterLine> &below,
    const std::vector<LinePair> &pairs, const std::vector<std::optional<Vec2d>> &seams_below)
{
    std::vector<Held> result(above.size());
    std::vector<bool> taken_above(above.size(), false), taken_below(below.size(), false);
    // The best first: the distance, where all up to a line width are equal, the overlap, the order.
    using Rank = std::tuple<double, double, std::size_t, std::size_t>;
    std::vector<std::pair<Rank, Vec2d>> known;
    std::vector<Rank> unknown;
    for (const LinePair &pair : pairs) {
        if (!seams_below[pair.below]) {
            unknown.emplace_back(0., -pair.overlap, pair.above, pair.below);
            continue;
        }
        const Vec2d &seam{*seams_below[pair.below]};
        const Vec2d place{nearest_on_loop(*above[pair.above].loop, seam)};
        const double distance{(place - seam).norm()};
        if (distance <= above[pair.above].reach)
            known.push_back(
                {{std::max(distance, above[pair.above].width), -pair.overlap, pair.above, pair.below}, place});
    }
    // Whether neither line of the pair is taken yet; then both are.
    const auto take = [&](const Rank &rank) {
        const std::size_t a{std::get<2>(rank)}, b{std::get<3>(rank)};
        if (taken_above[a] || taken_below[b])
            return false;
        taken_above[a] = taken_below[b] = true;
        return true;
    };
    std::sort(known.begin(), known.end(),
        [](const std::pair<Rank, Vec2d> &a, const std::pair<Rank, Vec2d> &b) { return a.first < b.first; });
    for (const auto &[rank, place] : known)
        if (take(rank))
            result[std::get<2>(rank)].place = place;
    std::sort(unknown.begin(), unknown.end());
    for (const Rank &rank : unknown)
        if (take(rank))
            result[std::get<2>(rank)].unknown = true;
    return result;
}

HeldTries held_tries(const LoopLine &line, const double held, const double setting, const double limit,
    const double link, const std::function<bool(double)> &forbidden)
{
    const double length{line.arc.back()};
    const auto wrapped = [length](double at) {
        at = std::fmod(at, length);
        return at < 0. ? at + length : at;
    };
    const auto allowed = [&forbidden](const double at) { return !forbidden || !forbidden(at); };

    HeldTries result;
    std::optional<double> first;
    for (int step = 0; !first && step * HoldStep <= length / 2.; ++step)
        for (const int side : {1, -1}) {
            const double at{wrapped(held + side * step * HoldStep)};
            if (!first && allowed(at))
                first = at;
        }
    if (!first) {
        result.blocked = true;
        return result;
    }
    result.first = *first;
    std::vector<double> places{*first};
    for (const int side : {1, -1})
        for (double way = link; way <= length - link; way += HoldStep)
            if (const double at{wrapped(*first + side * way)}; allowed(at)) {
                // The two ways can meet on a short line.
                if (std::none_of(places.begin(), places.end(), [&](const double other) {
                        return std::abs(std::remainder(at - other, length)) < HoldStep / 2.;
                    }))
                    places.push_back(at);
                break;
            }

    double least{std::numeric_limits<double>::infinity()};
    for (const double at : places) {
        const double moved{std::abs(std::remainder(at - setting, length))};
        if (moved <= limit + 1e-6)
            result.arcs.push_back(at);
        else
            least = std::min(least, moved);
    }
    if (result.arcs.empty())
        result.needed = least;
    return result;
}

} // namespace Slic3r::GCode::Routes

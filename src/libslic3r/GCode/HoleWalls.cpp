#include "HoleWalls.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include <boost/log/trivial.hpp>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/I18N.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/format.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::HoleWalls {

namespace {

// mm: a bend of the ramp this close to a point of the line is at that point, so that no move is shorter.
constexpr double SamePlace{0.01};
// The search for the stop: mm along the line between two places, the stretch over which the distance to the walls
// must fall, the fall it must have there, and how far it looks ahead for a nearer place.
constexpr double StopStep{0.01};
constexpr double FallStretch{0.05};
constexpr double LeastFall{0.005};
constexpr double LookAhead{0.5};
// mm: the step in which a ramp is shortened.
constexpr double ShortenStep{0.1};

// The points of a line and their places along it, mm.
struct Walk
{
    std::vector<Vec2d> points;
    std::vector<double> places;

    explicit Walk(const Points &line)
    {
        for (const Point &point : line) {
            const Vec2d to{unscaled(point)};
            places.push_back(points.empty() ? 0. : places.back() + (to - points.back()).norm());
            points.push_back(to);
        }
    }

    Vec2d at(const double place) const
    {
        const auto next{std::lower_bound(places.begin() + 1, places.end() - 1, place)};
        const std::size_t i{std::size_t(next - places.begin())};
        const double step{places[i] - places[i - 1]};
        const double t{step > 0. ? std::clamp((place - places[i - 1]) / step, 0., 1.) : 0.};
        return points[i - 1] + t * (points[i] - points[i - 1]);
    }
};

// The centre lines of the paths of a line, mm.
void add_segments(std::vector<Linef> &segments, const ExtrusionEntity &line)
{
    for (const ExtrusionPath *path : Routes::paths_of(line))
        for (std::size_t i = 1; i < path->polyline.points.size(); ++i)
            segments.emplace_back(unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]));
}

double point_distance(const Vec2d &point, const Vec2d &a, const Vec2d &b)
{
    const Vec2d along{b - a};
    const double squared{along.squaredNorm()};
    const double t{squared > 0. ? std::clamp((point - a).dot(along) / squared, 0., 1.) : 0.};
    return (point - a - t * along).norm();
}

double segments_distance(const Linef &a, const Linef &b)
{
    const auto side = [](const Vec2d &from, const Vec2d &to, const Vec2d &point) {
        return (to - from).x() * (point - from).y() - (to - from).y() * (point - from).x();
    };
    if (side(a.a, a.b, b.a) * side(a.a, a.b, b.b) < 0. && side(b.a, b.b, a.a) * side(b.a, b.b, a.b) < 0.)
        return 0.;
    return std::min({point_distance(a.a, b.a, b.b), point_distance(a.b, b.a, b.b),
        point_distance(b.a, a.a, a.b), point_distance(b.b, a.a, a.b)});
}

// The first t in [0, 1] at which a + t (b - a) is within `reach` of the segment; more than 1: never. What is
// within reach of a segment is convex, so the first point of its border on the way is the first one within.
double entry(const Vec2d &a, const Vec2d &b, const Linef &segment, const double reach)
{
    if (point_distance(a, segment.a, segment.b) <= reach)
        return 0.;
    double result{2.};
    const Vec2d way{b - a};
    // Its round ends.
    for (const Vec2d &centre : {segment.a, segment.b}) {
        const Vec2d from{a - centre};
        const double quadratic{way.squaredNorm()};
        const double linear{2. * from.dot(way)};
        const double constant{from.squaredNorm() - reach * reach};
        const double root{linear * linear - 4. * quadratic * constant};
        if (quadratic > 0. && root >= 0.) {
            const double t{(-linear - std::sqrt(root)) / (2. * quadratic)};
            if (t >= 0. && t <= 1.)
                result = std::min(result, t);
        }
    }
    // Its two straight sides.
    const Vec2d along{segment.b - segment.a};
    const double length{along.norm()};
    if (length > 0.) {
        const Vec2d unit{along / length};
        const Vec2d normal{-unit.y(), unit.x()};
        const double start{normal.dot(a - segment.a)};
        const double rate{normal.dot(way)};
        if (rate != 0.)
            for (const double side : {reach, -reach}) {
                const double t{(side - start) / rate};
                const double at{unit.dot(a + t * way - segment.a)};
                if (t >= 0. && t <= 1. && at >= 0. && at <= length)
                    result = std::min(result, t);
            }
    }
    return result;
}

// The points of a line as it is printed.
Points printed_points(const ExtrusionEntity &line, const bool flipped)
{
    Points points;
    for (const ExtrusionPath *path : Routes::paths_of(line))
        points.insert(points.end(), path->polyline.points.begin(), path->polyline.points.end());
    if (flipped)
        std::reverse(points.begin(), points.end());
    return points;
}

// What a warning says of the sets with this outcome, after the layers; empty: nothing is said.
std::string told(const Outcome outcome)
{
    switch (outcome) {
    case Outcome::Waits:
        return _u8L("the seam of holes is where the infill arrives, not where the seam settings put it.");
    case Outcome::PaintedSeam:
        return _u8L("the walls of a hole are printed before the infill because of a painted seam.");
    case Outcome::BlockedStart:
        return _u8L("the walls of a hole are printed before the infill because the place where they would start is "
                    "painted as no place for a seam.");
    case Outcome::HopTooLong:
        return _u8L("the walls of a hole are printed before the infill because they are further from where the infill "
                    "arrives than 'Minimum travel after retraction'.");
    case Outcome::TooFar:
        return _u8L("the walls of a hole are printed before the infill because they are too far from where the infill "
                    "arrives.");
    case Outcome::InfillFirst:
        return _u8L("the walls of a hole are printed before the infill because 'Infill before perimeters' is on.");
    case Outcome::OtherExtruder:
        return _u8L("the walls of a hole are printed before the infill because another extruder prints a part of "
                    "them or of the infill, or a part is used for wiping.");
    case Outcome::Bridging:
        return _u8L("the walls of a hole are printed before the infill because a wall there bridges or is printed in "
                    "two passes.");
    case Outcome::SeamLimit:
        return _u8L("the walls of a hole are printed before the infill because the seam would have to move further "
                    "than 'Continuous route: seam move limit' allows.");
    case Outcome::NoPath:
        return _u8L("the walls of a hole are printed before the infill because their path cannot start and end at "
                    "the infill.");
    case Outcome::TooClose:
        return _u8L("the walls of a hole are printed before the infill because there is no room to go down to them: "
                    "the infill line is too short there, or another line or wall is too close.");
    case Outcome::NoInfill:
    case Outcome::SolidFirst:
    case Outcome::VisibleFirst: break;
    }
    return {};
}

const char *name_of(const Outcome outcome)
{
    switch (outcome) {
    case Outcome::Waits: return "waits";
    case Outcome::NoInfill: return "no infill";
    case Outcome::SolidFirst: return "solid first";
    case Outcome::VisibleFirst: return "top or bridge first";
    case Outcome::PaintedSeam: return "painted seam";
    case Outcome::BlockedStart: return "blocked start";
    case Outcome::HopTooLong: return "hop too long";
    case Outcome::InfillFirst: return "infill first";
    case Outcome::OtherExtruder: return "other extruder or wiping";
    case Outcome::Bridging: return "bridging";
    case Outcome::SeamLimit: return "seam move limit";
    case Outcome::NoPath: return "no path";
    case Outcome::TooClose: return "too close";
    case Outcome::TooFar: return "too far";
    }
    return "";
}

} // namespace

void merge(Report &to, const Report &from)
{
    for (const auto &[object, counts] : from) {
        ObjectCounts &sum{to[object]};
        for (const auto &[outcome, counted] : counts.of) {
            Counted &of{sum.of[outcome]};
            of.sets += counted.sets;
            of.layers.insert(counted.layers.begin(), counted.layers.end());
        }
        sum.needed_hop = std::max(sum.needed_hop, counts.needed_hop);
    }
}

bool thread_fits(const ExPolygon &boundary, const Point &from, const Point &to)
{
    return boundary.contains(Line{from, to});
}

bool any_hole_walls(const PrintObject &object)
{
    for (const PrintRegion &region : object.all_regions())
        if (region.config().hole_walls_order.value != HoleWallsOrder::BeforeInfill)
            return true;
    return false;
}

std::optional<Outcome> cannot_wait(const Print &print, const Layer &layer, const WallSet &set, const bool has_infill,
    const bool all_infill, const Seams::Placer &seams, const bool may_wait)
{
    if (!may_wait)
        return Outcome::OtherExtruder;
    if (print.config().infill_first)
        return has_infill ? Outcome::InfillFirst : Outcome::NoInfill;
    if (!all_infill)
        return Outcome::OtherExtruder;
    if (!has_infill)
        return Outcome::NoInfill;
    for (const ExtrusionEntity *line : set.lines)
        for (const ExtrusionPath *path : Routes::paths_of(*line))
            if (path->attributes().pass_index.has_value() || path->role().is_bridge())
                return Outcome::Bridging;
    for (const ExtrusionEntity *line : set.lines) {
        const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
        if (loop != nullptr && is_outer_line(*loop) && seams.seam_painted(&layer, *loop))
            return Outcome::PaintedSeam;
    }
    return std::nullopt;
}

bool is_outer_line(const ExtrusionEntity &line)
{
    const std::vector<const ExtrusionPath *> paths{Routes::paths_of(line)};
    return std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath *path) {
        return path->role().is_external() || path->attributes().perimeter_index == std::uint16_t{0};
    });
}

std::vector<std::string> hole_walls_warnings(const Print &print, const Report &report)
{
    std::vector<std::string> result;
    for (const PrintObject *object : print.objects()) {
        const auto counts{report.find(object)};
        if (counts == report.end())
            continue;
        const std::string &name{object->model_object()->name};
        std::string lines;
        for (const auto &[outcome, counted] : counts->second.of) {
            if (counted.layers.empty())
                continue;
            BOOST_LOG_TRIVIAL(info) << "Hole walls of " << name << ": " << name_of(outcome) << ": " << counted.sets
                                    << " hole(s) on " << counted.layers.size() << " layer(s)";
            const std::string text{told(outcome)};
            if (text.empty())
                continue;
            lines += "\n" + Slic3r::format(_u8L("On %1% layer(s), first at height %2% mm, %3%"), counted.layers.size(),
                                           *counted.layers.begin(), text);
            // What is needed is rounded up.
            if (outcome == Outcome::HopTooLong)
                lines += " " + Slic3r::format(_u8L("%1% mm would be enough."),
                                   Slic3r::format("%.1f", std::ceil(counts->second.needed_hop * 10. + 1e-3) / 10.));
        }
        if (!lines.empty())
            result.push_back(name + "\nHole walls:" + lines);
    }
    return result;
}

std::vector<WallSet> hole_sets(const ExtrusionEntityCollection &island, const double apart)
{
    std::vector<const ExtrusionEntity *> lines;
    std::vector<Linef> segments;
    std::vector<std::size_t> of; // the line of each segment
    for (const ExtrusionEntity *line : island.entities) {
        const std::size_t before{segments.size()};
        add_segments(segments, *line);
        if (segments.size() > before) {
            of.resize(segments.size(), lines.size());
            lines.push_back(line);
        }
    }

    std::vector<std::size_t> first(lines.size());
    std::iota(first.begin(), first.end(), std::size_t{0});
    const auto root = [&first](std::size_t i) {
        while (first[i] != i)
            i = first[i] = first[first[i]];
        return i;
    };
    const AABBTreeLines::LinesDistancer<Linef> distancer{segments};
    for (std::size_t i = 0; i < segments.size(); ++i) {
        const Linef &segment{segments[i]};
        const Vec2d middle{(segment.a + segment.b) / 2.};
        const double radius{(segment.b - segment.a).norm() / 2. + apart};
        for (const std::size_t j : distancer.all_lines_in_radius(middle, radius)) {
            const std::size_t mine{root(of[i])}, other{root(of[j])};
            if (mine != other && segments_distance(segment, segments[j]) < apart)
                first[std::max(mine, other)] = std::min(mine, other);
        }
    }

    // A set is a hole's if it has outer lines and each of them is a hole: a clockwise loop. A contour's outer line
    // is a loop the other way round; of an open outer line it cannot be told whose it is.
    std::vector<bool> outer(lines.size(), false), other(lines.size(), false);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (!is_outer_line(*lines[i]))
            continue;
        const auto *loop{dynamic_cast<const ExtrusionLoop *>(lines[i])};
        (loop != nullptr && loop->is_clockwise() ? outer : other)[root(i)] = true;
    }

    std::vector<WallSet> result;
    std::vector<std::size_t> set_of(lines.size(), std::numeric_limits<std::size_t>::max());
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const std::size_t of_set{root(i)};
        if (!outer[of_set] || other[of_set])
            continue;
        if (set_of[of_set] == std::numeric_limits<std::size_t>::max()) {
            set_of[of_set] = result.size();
            result.emplace_back();
        }
        result[set_of[of_set]].lines.push_back(lines[i]);
    }
    return result;
}

Outcome too_far(ObjectCounts &counts, const double hop)
{
    if (hop > MostAdvisedTravel)
        return Outcome::TooFar;
    counts.needed_hop = std::max(counts.needed_hop, hop);
    return Outcome::HopTooLong;
}

std::optional<Outcome> refused_by(const ExtrusionRole role, const HoleWallsOrder order)
{
    if (role == ExtrusionRole::InternalInfill || role == ExtrusionRole::GapFill)
        return std::nullopt;
    // A pause would leave a mark on a face which is seen, and a bridge needs the finished wall to hold on to.
    if (role.is_external() || role.is_bridge())
        return Outcome::VisibleFirst;
    if (order == HoleWallsOrder::AtInfill && role.is_solid_infill())
        return std::nullopt;
    return Outcome::SolidFirst;
}

Arrival arrival_at(const std::vector<ExtrusionOrder::FillLine> &fills, const WallSet &set, const double reach)
{
    std::vector<Linef> walls;
    for (const ExtrusionEntity *line : set.lines)
        add_segments(walls, *line);
    if (walls.empty())
        return {};
    BoundingBoxf box;
    for (const Linef &wall : walls) {
        box.merge(wall.a);
        box.merge(wall.b);
    }
    box.offset(reach);
    const AABBTreeLines::LinesDistancer<Linef> distancer{walls};

    for (std::size_t i = 0; i < fills.size(); ++i) {
        const ExtrusionEntity &line{*fills[i].entity};
        const Points points{printed_points(line, fills[i].flipped)};
        const bool gap{line.role() == ExtrusionRole::GapFill};
        const bool cuttable{!gap &&
            (dynamic_cast<const ExtrusionPath *>(&line) != nullptr ||
                dynamic_cast<const ExtrusionMultiPath *>(&line) != nullptr)};
        double length{0.};
        for (std::size_t j = 1; j < points.size(); ++j) {
            const Vec2d a{unscaled(points[j - 1])}, b{unscaled(points[j])};
            const double step{(b - a).norm()};
            if (std::min(a.x(), b.x()) > box.max.x() || std::max(a.x(), b.x()) < box.min.x() ||
                std::min(a.y(), b.y()) > box.max.y() || std::max(a.y(), b.y()) < box.min.y()) {
                length += step;
                continue;
            }
            double t{2.};
            const Vec2d middle{(a + b) / 2.};
            for (const std::size_t wall : distancer.all_lines_in_radius(middle, step / 2. + reach))
                t = std::min(t, entry(a, b, walls[wall], reach));
            if (t > 1.) {
                length += step;
                continue;
            }
            const double at{cuttable ? length + t * step : 0.};
            if (at < StartSnap)
                return {Stop{i, 0., fills[i].from}, line.role()};
            return {Stop{i, at, Point::new_scale(Vec2d{a + t * (b - a)})}, line.role()};
        }
    }
    return {};
}

std::pair<ExtrusionPath, ExtrusionPath> cut(const ExtrusionPath &path, const bool flipped, const double at)
{
    Points points{path.polyline.points};
    if (flipped)
        std::reverse(points.begin(), points.end());
    Polyline first, second;
    double length{0.};
    std::size_t i{0};
    first.points.push_back(points.front());
    for (i = 1; i < points.size(); ++i) {
        const double step{unscaled((points[i] - points[i - 1]).cast<double>().norm())};
        if (length + step >= at) {
            const double t{step > 0. ? std::clamp((at - length) / step, 0., 1.) : 0.};
            const Point middle{(points[i - 1].cast<double>() + t * (points[i] - points[i - 1]).cast<double>())
                                   .array().round().matrix().cast<coord_t>()};
            if (middle != first.points.back())
                first.points.push_back(middle);
            second.points.push_back(middle);
            if (middle == points[i])
                ++i;
            break;
        }
        first.points.push_back(points[i]);
        length += step;
    }
    second.points.insert(second.points.end(), points.begin() + std::min(i, points.size()), points.end());
    return {ExtrusionPath{std::move(first), path.attributes()}, ExtrusionPath{std::move(second), path.attributes()}};
}

std::pair<ExtrusionPaths, ExtrusionPaths> cut(const ExtrusionPaths &paths, const bool flipped, const double at)
{
    ExtrusionPaths printed{paths};
    if (flipped) {
        std::reverse(printed.begin(), printed.end());
        for (ExtrusionPath &path : printed)
            path.reverse();
    }
    std::pair<ExtrusionPaths, ExtrusionPaths> result;
    double done{0.};
    for (ExtrusionPath &path : printed) {
        const double length{unscaled(path.length())};
        if (done + length <= at) {
            result.first.push_back(std::move(path));
        } else if (done >= at) {
            result.second.push_back(std::move(path));
        } else {
            auto [head, tail]{cut(path, false, at - done)};
            if (head.polyline.size() > 1)
                result.first.push_back(std::move(head));
            if (tail.polyline.size() > 1)
                result.second.push_back(std::move(tail));
        }
        done += length;
    }
    return result;
}

RampShape ramp_shape(const PrintRegionConfig &config)
{
    RampShape shape;
    shape.lead = config.hole_walls_ramp_lead.value;
    shape.margin = config.hole_walls_ramp_margin.value;
    shape.level = config.hole_walls_shortest_level.value;
    shape.shortest = config.hole_walls_shortest_ramp.value;
    shape.piece = config.hole_walls_ramp_piece.value;
    shape.refill_extra = config.hole_walls_refill_extra.value / 100.;
    shape.thread = config.hole_walls_thread_flow.value / 100.;
    return shape;
}

std::optional<Stop> nearest_after(const std::vector<ExtrusionOrder::FillLine> &fills, const WallSet &set,
    const Stop &entry)
{
    if (entry.at <= 0.)
        return entry;
    std::vector<Linef> walls;
    for (const ExtrusionEntity *line : set.lines)
        add_segments(walls, *line);
    if (walls.empty() || entry.line >= fills.size())
        return std::nullopt;
    const Walk walk{printed_points(*fills[entry.line].entity, fills[entry.line].flipped)};
    const AABBTreeLines::LinesDistancer<Linef> distancer{walls};
    const auto distance = [&](const double place) { return distancer.distance_from_lines<false>(walk.at(place)); };
    const double length{walk.places.back()};

    // On while the line comes closer.
    double stop{std::min(entry.at, length)};
    while (stop < length && distance(stop) - distance(std::min(stop + FallStretch, length)) >= LeastFall)
        stop = std::min(stop + StopStep, length);
    // A line which only passes comes closer ever more slowly: the nearest place is a little further on.
    for (bool nearer{true}; nearer;) {
        nearer = false;
        const double here{distance(stop)};
        double best{here}, there{stop};
        const auto look = [&](const double place) {
            if (const double of{distance(place)}; of < best) {
                best = of;
                there = place;
            }
        };
        const double end{std::min(stop + LookAhead, length)};
        for (double place = stop + StopStep; place < end; place += StopStep)
            look(place);
        look(end);
        for (const double place : walk.places)
            if (place > stop && place <= end)
                look(place);
        if (here - best >= LeastFall) {
            stop = there;
            nearer = true;
        }
    }
    return Stop{entry.line, stop, Point::new_scale(walk.at(stop))};
}

std::optional<Ramp> ramp_at(const Points &line, const double entry, const double at, const double print_z,
    const double drop, const double wanted, const double earliest,
    const std::function<bool(const std::vector<Routes::LoweredSegment> &, double)> &clear, const RampShape &shape)
{
    const Walk walk{line};
    const double end{std::min(entry - shape.margin, at - shape.level)};
    for (double length{std::max(wanted, shape.shortest)};; length = std::max(length - ShortenStep, shape.shortest)) {
        const Ramp ramp{end - length - shape.lead, length, drop};
        if (ramp.from >= earliest - 1e-6) {
            // The nozzle goes down from `top` to the end of the ramp and stays there.
            const double top{ramp.from + shape.lead};
            const auto below = [&](const double place) { return drop * std::clamp((place - top) / length, 0., 1.); };
            std::vector<double> places{top, end, at};
            for (const double place : walk.places)
                if (place > top && place < at)
                    places.push_back(place);
            std::sort(places.begin(), places.end());
            std::vector<Routes::LoweredSegment> lowered;
            for (std::size_t i = 1; i < places.size(); ++i) {
                const double step{places[i] - places[i - 1]};
                const int count{std::max(1, int(std::ceil(step / shape.piece - 1e-6)))};
                for (int k = 0; k < count; ++k) {
                    const double from{places[i - 1] + step * k / count}, to{places[i - 1] + step * (k + 1) / count};
                    if (to > from)
                        lowered.push_back({walk.at(from), walk.at(to), print_z - below(to)});
                }
            }
            if (clear(lowered, ramp.from))
                return ramp;
        }
        if (length <= shape.shortest)
            return std::nullopt;
    }
}

RampMoves ramp_moves(const Points &line, const Ramp &ramp, const double at, const double section, const double height,
    const RampShape &shape)
{
    const Walk walk{line};

    // Places x, mm from the start of the ramp, at which pieces end: the ends, the points of the line, and where the
    // height or the flow bends.
    const double whole{at - ramp.from};
    std::vector<double> places{0., whole};
    for (const double place : walk.places)
        if (place - ramp.from > SamePlace && at - place > SamePlace)
            places.push_back(place - ramp.from);
    for (const double place : {shape.lead, ramp.length, ramp.length + shape.lead})
        if (std::none_of(places.begin(), places.end(),
                [place](const double other) { return std::abs(other - place) < SamePlace; }) &&
            place < whole)
            places.push_back(place);
    std::sort(places.begin(), places.end());
    std::vector<double> ends{0.};
    for (std::size_t i = 1; i < places.size(); ++i) {
        const double step{places[i] - places[i - 1]};
        const int count{std::max(1, int(std::ceil(step / shape.piece - 1e-6)))};
        for (int k = 1; k <= count; ++k)
            ends.push_back(places[i - 1] + step * k / count);
    }

    const auto below = [&](const double x) { return ramp.drop * std::clamp((x - shape.lead) / ramp.length, 0., 1.); };
    // mm2: what the nozzle's way down takes off the line at x.
    const auto wedge = [&](const double x) {
        return section / height * ramp.drop * std::clamp(x / ramp.length, 0., 1.);
    };
    const double thread{shape.thread * section};

    RampMoves result;
    result.down.push_back({walk.at(ramp.from), 0., 0.});
    result.back.push_back({walk.at(at), 0., 0.});
    result.forward.push_back({walk.at(ramp.from), 0., 0.});
    for (std::size_t i = 1; i < ends.size(); ++i) {
        const Vec2d to{walk.at(ramp.from + ends[i])};
        const double middle{(ends[i - 1] + ends[i]) / 2.};
        result.down.push_back({to, below(ends[i]), section - wedge(middle)});
        result.forward.push_back({to, 0., std::max((1. + shape.refill_extra) * wedge(middle) - thread, thread)});
    }
    for (std::size_t i = ends.size(); i-- > 1;)
        result.back.push_back({walk.at(ramp.from + ends[i - 1]), 0., thread});
    return result;
}

} // namespace Slic3r::GCode::HoleWalls

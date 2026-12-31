#include "JoinShape.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <utility>
#include <vector>

#include "libslic3r/Geometry/ArcWelder.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::JoinedPath {

namespace {

namespace Arc = Geometry::ArcWelder;

// The radius of the piece of an arc from `from` to `to`: negative where it goes round by more than half a circle.
float radius_of(const Point &from, const Point &to, const Point &centre, const float radius, const bool ccw)
{
    const double angle{Arc::arc_angle(from.cast<double>(), to.cast<double>(), centre.cast<double>(), ccw)};
    return float(angle > M_PI ? -std::abs(radius) : std::abs(radius));
}

// The first `distance` (scaled) of a path, and the rest. Both hold the point of the cut.
std::pair<SmoothPath, SmoothPath> split(const SmoothPath &path, double distance)
{
    std::pair<SmoothPath, SmoothPath> result;
    bool cut{false};
    for (const SmoothPathElement &element : path) {
        if (cut) {
            result.second.push_back(element);
            continue;
        }
        if (element.path.size() < 2) {
            continue;
        }
        SmoothPathElement head{element.path_attributes, {element.path.front()}};
        for (std::size_t i = 1; i < element.path.size(); ++i) {
            const Arc::Segment &from{element.path[i - 1]};
            const Arc::Segment &to{element.path[i]};
            const double length{Arc::segment_length<double>(from, to)};
            if (length < distance - 1.) {
                head.path.push_back(to);
                distance -= length;
                continue;
            }
            // The cut lies in this segment, or at its end.
            Arc::Segment first{to};
            SmoothPathElement tail{element.path_attributes, {}};
            const double at{std::clamp(distance, 0., length)};
            if (at < length - 1.) {
                if (to.linear()) {
                    const Vec2d way{(to.point - from.point).cast<double>()};
                    first.point = from.point + (way * (at / length)).cast<coord_t>();
                } else {
                    const Vec2d start{from.point.cast<double>()}, end{to.point.cast<double>()};
                    const Vec2d centre{Arc::arc_center(start, end, double(to.radius), to.ccw())};
                    first.point = Arc::arc_point_at_distance(start, end, centre, to.ccw(), at).cast<coord_t>();
                    first.radius = radius_of(from.point, first.point, centre.cast<coord_t>(), to.radius, to.ccw());
                }
                // The first point of a path is a point only.
                tail.path.push_back(first);
                tail.path.back().radius = 0.f;
                Arc::Segment second{to};
                if (!to.linear()) {
                    const Vec2d centre{Arc::arc_center(Vec2d{from.point.cast<double>()}, Vec2d{to.point.cast<double>()},
                        double(to.radius), to.ccw())};
                    second.radius = radius_of(first.point, to.point, centre.cast<coord_t>(), to.radius, to.ccw());
                }
                tail.path.push_back(second);
            } else {
                tail.path.push_back(to);
                tail.path.back().radius = 0.f;
            }
            head.path.push_back(first);
            tail.path.insert(tail.path.end(), element.path.begin() + i + 1, element.path.end());
            if (tail.path.size() > 1) {
                result.second.push_back(std::move(tail));
            }
            cut = true;
            distance = 0.;
            break;
        }
        if (head.path.size() > 1) {
            result.first.push_back(std::move(head));
        }
    }
    return result;
}

// The points of an element in straight moves, its first point included.
Points straight(const Arc::Path &path, const double resolution)
{
    Points result{path.front().point};
    for (std::size_t i = 1; i < path.size(); ++i) {
        if (path[i].linear()) {
            result.push_back(path[i].point);
        } else {
            const Points arc{Arc::arc_discretize(path[i - 1].point, path[i].point, path[i].radius, path[i].ccw(),
                resolution)};
            result.insert(result.end(), arc.begin() + 1, arc.end());
        }
    }
    return result;
}

// A path as a line of straight moves: where it is after `s` (scaled), and the plastic per mm there.
class Along
{
public:
    Along(const SmoothPath &path, const double resolution)
    {
        for (const SmoothPathElement &element : path) {
            if (element.path.size() < 2) {
                continue;
            }
            for (const Point &point : straight(element.path, resolution)) {
                const double s{m_points.empty() ? 0. : m_at.back() + (point - m_points.back()).cast<double>().norm()};
                m_points.push_back(point);
                m_at.push_back(s);
                m_flow.push_back(element.path_attributes.mm3_per_mm);
            }
        }
    }

    bool empty() const { return m_points.size() < 2; }

    Vec2d point(const double s) const
    {
        const std::size_t i{after(s)};
        const double length{m_at[i] - m_at[i - 1]};
        const double part{length > 0. ? std::clamp((s - m_at[i - 1]) / length, 0., 1.) : 1.};
        const Vec2d from{m_points[i - 1].cast<double>()}, to{m_points[i].cast<double>()};
        return from + (to - from) * part;
    }

    double flow(const double s) const { return m_flow[after(s)]; }

private:
    // The first point at or behind s, never the first of all.
    std::size_t after(const double s) const
    {
        const auto found{std::lower_bound(m_at.begin(), m_at.end(), s)};
        return std::clamp<std::size_t>(std::size_t(found - m_at.begin()), 1, m_at.size() - 1);
    }

    Points m_points;
    std::vector<double> m_at;
    std::vector<double> m_flow;
};

// The first `climb.length` of `lap` cut into moves of at most `climb.piece`. `place(s, point)` moves a point, and
// `height(s)` and `flow(s, mm3 per mm)` give the fractions of the layer and of the flow; s scaled, from the start.
Shaped shaped(const SmoothPath &lap, const Climb &climb, const std::function<Point(double, const Point &)> &place,
    const std::function<double(double)> &height, const std::function<double(double, double)> &flow)
{
    auto [head, rest]{split(lap, scaled<double>(climb.length))};
    Shaped result;
    result.rest = std::move(rest);
    const double longest{scaled<double>(climb.piece)};
    double s{0.};
    for (const SmoothPathElement &element : head) {
        const Points points{straight(element.path, climb.resolution)};
        SmoothPathElement moves{element.path_attributes, {}};
        const auto add = [&](const Point &point, const double at, const double e) {
            Arc::Segment segment{point};
            segment.height_fraction = float(height(at));
            segment.e_fraction = float(e);
            moves.path.push_back(segment);
        };
        add(place(s, points.front()), s, 1.);
        for (std::size_t i = 1; i < points.size(); ++i) {
            const Vec2d way{(points[i] - points[i - 1]).cast<double>()};
            const double length{way.norm()};
            const int count{std::max(1, int(std::ceil(length / longest - 1e-6)))};
            for (int k = 1; k <= count; ++k) {
                const double at{s + length * k / count};
                const Point point{points[i - 1] + (way * (double(k) / count)).cast<coord_t>()};
                add(place(at, point), at, flow(s + length * (k - 0.5) / count, element.path_attributes.mm3_per_mm));
            }
            s += length;
        }
        result.stretch.push_back(std::move(moves));
    }
    // The rest goes on from the very point at which the stretch ends.
    if (!result.stretch.empty() && !result.rest.empty()) {
        result.rest.front().path.front().point = result.stretch.back().path.back().point;
    }
    return result;
}

double share(const double s, const Climb &climb)
{
    return std::clamp(s / scaled<double>(climb.length), 0., 1.);
}

} // namespace

Shaped first_start(const SmoothPath &lap, const Climb &climb)
{
    return shaped(lap, climb, [](double, const Point &point) { return point; },
        [&climb](const double s) { return share(s, climb); },
        [&climb](const double s, double) { return share(s, climb); });
}

Shaped climb_over(const SmoothPath &lap, const SmoothPath &below, const Climb &climb)
{
    const Along under{below, climb.resolution};
    if (under.empty()) {
        return first_start(lap, climb);
    }
    return shaped(lap, climb,
        // From the line of the lap below to its own.
        [&](const double s, const Point &point) {
            const double up{share(s, climb)};
            const Vec2d between{under.point(s) * (1. - up) + point.cast<double>() * up};
            return up >= 1. ? point : Point{between.cast<coord_t>()};
        },
        [&climb](const double s) { return share(s, climb); },
        // Its own share of this layer's bead, and what the climb below left of that one's.
        [&](const double s, const double mm3_per_mm) {
            const double up{share(s, climb)};
            return up + (1. - up) * under.flow(s) / mm3_per_mm;
        });
}

SmoothPath last_end(const SmoothPath &lap, const Climb &climb)
{
    return shaped(lap, climb, [](double, const Point &point) { return point; },
        [](double) { return 1.; },
        [&climb](const double s, double) { return 1. - share(s, climb); }).stretch;
}

ClimbAt climb_at(const double x, const double length, const std::optional<double> &steepness, const double extra)
{
    const double risen{steepness ? Routes::sigmoid(x / length, *steepness) : std::clamp(x / length, 0., 1.)};
    return {risen, (1. + extra) * risen};
}

ClimbModel climb_model(const double length, const double layer_height, const double narrowest, const double widest,
    const double steepness)
{
    using namespace ClimbRange;
    // Widths and heights come from scaled and single precision numbers.
    constexpr double Width{0.005}, Height{1e-4};
    ClimbModel result;
    const bool narrow{widest <= NarrowLine + Width};
    result.shortest = narrow ? NarrowJoins : WideJoins;
    result.full = narrow ? NarrowFull : WideFull;
    if (length < Shortest - EPSILON || length > Longest + EPSILON || layer_height < LowestLayer - Height ||
        layer_height > HighestLayer + Height || narrowest < Narrowest - Width || widest > Widest + Width ||
        steepness < Flattest - EPSILON || steepness > Steepest + EPSILON)
        result.verdict = ClimbVerdict::NoResult;
    else
        result.verdict = length < result.shortest - EPSILON ? ClimbVerdict::TooShort : ClimbVerdict::Joins;
    return result;
}

InsideAt inside_at(const double x, const double start, const double end, const double length, const double steepness,
    const double aside, const double aside_over)
{
    // Smoothly aside behind B and back before P.
    const double u{std::clamp(std::min(x, length - x) / std::max(aside_over, EPSILON), 0., 1.)};
    return {std::clamp(x / start, 0., 1.), Routes::sigmoid((x - start) / (end - start), steepness) / 2.,
        aside * u * u * (3. - 2. * u)};
}

ClimbVerdict inside_climb_model(const double layer_height, const double outer, const double middle, const double hole,
    const double link, const double steepness)
{
    using namespace InsideRange;
    // Widths and heights come from scaled and single precision numbers.
    constexpr double Width{0.005}, Height{1e-4};
    const auto within = [](const double value, const double low, const double high, const double slack) {
        return value >= low - slack && value <= high + slack;
    };
    const bool read{within(layer_height, LowestLayer, HighestLayer, Height) &&
        within(middle, NarrowestMiddle, WidestMiddle, Width) && within(outer, NarrowestFace, WidestFace, Width) &&
        within(hole, NarrowestFace, WidestFace, Width) && within(link, ShortestLink, LongestLink, EPSILON) &&
        within(steepness, Flattest, Steepest, EPSILON)};
    return read ? ClimbVerdict::Joins : ClimbVerdict::NoResult;
}

} // namespace Slic3r::GCode::JoinedPath

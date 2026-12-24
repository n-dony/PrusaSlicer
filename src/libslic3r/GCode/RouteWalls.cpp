#include "RouteWalls.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

// Radians: a loop that turns by more than this at one vertex has a corner there. The corner limit of
// STEP-04 applies within one bead width of such a vertex. A smooth curve turns far less per vertex.
constexpr double CornerAngle{PI / 6.};

struct SamplePoint
{
    Vec2d point;
    double width;
    bool corner{false};
};

// A closed loop with perimeter roles, prepared for the neighbour test. Units are mm.
struct LoopData
{
    const ExtrusionLoop *loop{};
    // Why the loop cannot be a member of a wall. It still takes part in the search, so that the
    // wall it belongs to is refused and not cut short.
    std::optional<WallIssue> issue;
    AABBTreeLines::LinesDistancer<Linef> lines;
    std::vector<double> widths; // one per line
    std::vector<SamplePoint> samples;
    Vec2d min{Vec2d::Zero()};
    Vec2d max{Vec2d::Zero()};
    double max_width{0.};
    bool external{false};
    bool used{false};
};

bool is_candidate(const ExtrusionLoop &loop)
{
    return !loop.paths.empty() &&
        std::all_of(loop.paths.begin(), loop.paths.end(), [](const ExtrusionPath &path) {
               return path.role().is_perimeter() && path.size() >= 2;
           }) &&
        loop.paths.front().first_point() == loop.paths.back().last_point();
}

std::optional<WallIssue> issue_of(const ExtrusionLoop &loop, const double layer_height)
{
    for (const ExtrusionPath &path : loop.paths)
        if (path.role().is_bridge() || path.attributes().pass_index.has_value())
            return WallIssue::Overhang;
    for (const ExtrusionPath &path : loop.paths)
        if (std::abs(path.height() - layer_height) > EPSILON)
            return WallIssue::Height;
    return {};
}

// Points at every vertex and at most NeighbourSampleStep apart, marked where the loop has a corner.
std::vector<SamplePoint> sample(const Linesf &lines, const std::vector<double> &widths)
{
    std::vector<SamplePoint> samples;
    std::vector<Vec2d> corners;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const Vec2d direction{lines[i].b - lines[i].a};
        const Linef &previous{lines[i == 0 ? lines.size() - 1 : i - 1]};
        const Vec2d incoming{previous.b - previous.a};
        const double turn{std::atan2(cross2(incoming, direction), incoming.dot(direction))};
        if (std::abs(turn) > CornerAngle)
            corners.push_back(lines[i].a);

        const int steps{std::max(1, int(std::ceil(direction.norm() / NeighbourSampleStep)))};
        for (int step = 0; step < steps; ++step)
            samples.push_back({lines[i].a + direction * (double(step) / steps), widths[i]});
    }
    for (SamplePoint &at : samples)
        at.corner = std::any_of(corners.begin(), corners.end(), [&at](const Vec2d &corner) {
            return (at.point - corner).squaredNorm() <= at.width * at.width;
        });
    return samples;
}

LoopData prepare(const ExtrusionLoop &loop, const double layer_height)
{
    LoopData data;
    data.loop = &loop;
    data.issue = issue_of(loop, layer_height);
    data.external = loop.paths.front().role().is_external();

    Linesf lines;
    for (const ExtrusionPath &path : loop.paths)
        for (std::size_t i = 1; i < path.polyline.size(); ++i) {
            const Vec2d a{unscaled(path.polyline.points[i - 1])};
            const Vec2d b{unscaled(path.polyline.points[i])};
            if (a == b)
                continue;
            lines.emplace_back(a, b);
            data.widths.push_back(path.width());
            data.max_width = std::max(data.max_width, double(path.width()));
        }
    if (lines.empty())
        return data;

    data.min = data.max = lines.front().a;
    for (const Linef &line : lines) {
        data.min = data.min.cwiseMin(line.a);
        data.max = data.max.cwiseMax(line.a);
    }
    data.samples = sample(lines, data.widths);
    data.lines = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
    return data;
}

struct Distance
{
    double value;
    double mean_width;
};

Distance distance_to(const SamplePoint &from, const LoopData &to)
{
    const auto [distance, line, point]{to.lines.distance_from_lines_extra<false>(from.point)};
    return {distance, (from.width + to.widths[line]) / 2.};
}

// Every point of each loop has the other within the limits: so the bounding boxes of neighbours
// differ by no more than the largest allowed distance. Cheap rejection of most pairs.
bool may_be_neighbours(const LoopData &a, const LoopData &b)
{
    const double limit{NeighbourMaxCornerDistance * std::max(a.max_width, b.max_width)};
    return (a.min - b.min).cwiseAbs().maxCoeff() <= limit && (a.max - b.max).cwiseAbs().maxCoeff() <= limit;
}

bool follows(const LoopData &from, const LoopData &to)
{
    return std::all_of(from.samples.begin(), from.samples.end(), [&to](const SamplePoint &at) {
        const Distance distance{distance_to(at, to)};
        const double max{at.corner ? NeighbourMaxCornerDistance : NeighbourMaxDistance};
        return distance.value >= NeighbourMinDistance * distance.mean_width &&
            distance.value <= max * distance.mean_width;
    });
}

bool neighbours(const LoopData &a, const LoopData &b)
{
    return !a.samples.empty() && !b.samples.empty() && may_be_neighbours(a, b) && follows(a, b) && follows(b, a);
}

// Some part of `other` lies beside `loop`.
bool is_near(const LoopData &loop, const LoopData &other)
{
    const double limit{NeighbourMaxDistance * std::max(loop.max_width, other.max_width)};
    if (other.samples.empty() || (other.min - loop.max).maxCoeff() > limit || (loop.min - other.max).maxCoeff() > limit)
        return false;
    return std::any_of(loop.samples.begin(), loop.samples.end(), [&other](const SamplePoint &at) {
        const Distance distance{distance_to(at, other)};
        return distance.value <= NeighbourMaxDistance * distance.mean_width;
    });
}

// The loops from the external `start` inwards, while there is exactly one unused neighbour.
std::vector<const LoopData *> chain_from(LoopData &start, std::vector<LoopData> &loops)
{
    start.used = true;
    std::vector<const LoopData *> chain{&start};
    while (true) {
        LoopData *next{nullptr};
        std::size_t count{0};
        for (LoopData &loop : loops)
            if (!loop.used && neighbours(*chain.back(), loop)) {
                next = &loop;
                ++count;
            }
        if (count != 1)
            break;
        next->used = true;
        chain.push_back(next);
        if (next->external)
            break;
    }
    return chain;
}

void add_wall(const std::vector<const LoopData *> &chain, const std::vector<LoopData> &loops, WallSearch &search)
{
    const LoopData &reference{*chain.front()};
    const auto refuse = [&search, &reference](const WallIssue issue) {
        search.refused.emplace_back(reference.loop, issue);
    };

    if (chain.size() == 1) {
        // With an internal beside it, it is not a wall of one loop by choice: its loops do not
        // follow each other all the way round. Another external there is another wall.
        const bool internal_beside{std::any_of(loops.begin(), loops.end(), [&reference](const LoopData &other) {
            return !other.external && is_near(reference, other);
        })};
        refuse(internal_beside ? WallIssue::NotNested : WallIssue::SingleLoop);
        return;
    }
    for (const LoopData *loop : chain)
        if (loop->issue) {
            refuse(*loop->issue);
            return;
        }
    const bool two_externals{chain.back()->external};
    if (two_externals && chain.size() == 2) {
        refuse(WallIssue::TwoExternalsOnly);
        return;
    }

    Wall wall;
    wall.two_externals = two_externals;
    for (auto loop{chain.rbegin()}; loop != chain.rend(); ++loop)
        wall.loops.push_back((*loop)->loop);
    search.walls.push_back(std::move(wall));
}

} // namespace

WallSearch find_walls(const ExtrusionEntityCollection &island, const double layer_height)
{
    std::vector<LoopData> loops;
    for (const ExtrusionEntity *entity : island.entities)
        if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)}; loop != nullptr && is_candidate(*loop))
            loops.push_back(prepare(*loop, layer_height));

    WallSearch search;
    // The contour side first, so that its external is the reference of a wall with two externals.
    for (const bool hole_side : {false, true})
        for (LoopData &loop : loops)
            if (loop.external && !loop.used && loop.loop->is_clockwise() == hole_side)
                add_wall(chain_from(loop, loops), loops, search);
    return search;
}

} // namespace Slic3r::GCode::Routes

#include "RouteWalls.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <optional>

#include <boost/variant.hpp>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/SeamOffsetPlan.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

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

// Points at every vertex and at most NeighbourSampleStep apart, marked where the loop has a corner:
// within one bead width of a vertex that turns by more than CornerAngle. A smooth curve turns far less
// per vertex.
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

// Points along a gap fill, at most NeighbourSampleStep apart.
void sample_gap_fill(const ExtrusionEntity &entity, std::vector<SamplePoint> &samples)
{
    const auto add = [&samples](const ExtrusionPath &path) {
        if (path.role() != ExtrusionRole::GapFill)
            return;
        for (std::size_t i = 1; i < path.polyline.size(); ++i) {
            const Vec2d a{unscaled(path.polyline.points[i - 1])};
            const Vec2d direction{unscaled(path.polyline.points[i]) - a};
            const int steps{std::max(1, int(std::ceil(direction.norm() / NeighbourSampleStep)))};
            for (int step = 0; step <= steps; ++step)
                samples.push_back({a + direction * (double(step) / steps), path.width()});
        }
    };
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *member : collection->entities)
            sample_gap_fill(*member, samples);
    } else if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        std::for_each(loop->paths.begin(), loop->paths.end(), add);
    } else if (const auto *multi{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        std::for_each(multi->paths.begin(), multi->paths.end(), add);
    } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}) {
        add(*path);
    }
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

// The region of an external loop of the layer.
const PrintRegion &region_of(const Layer &layer, const ExtrusionLoop *loop)
{
    const auto holds_loop = [loop](const ExtrusionEntity *entity) {
        const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)};
        return island != nullptr &&
            std::find(island->entities.begin(), island->entities.end(), loop) != island->entities.end();
    };
    for (const LayerRegion *layerm : layer.regions()) {
        const ExtrusionEntitiesPtr &islands{layerm->perimeters().entities};
        if (std::any_of(islands.begin(), islands.end(), holds_loop))
            return layerm->region();
    }
    assert(false);
    return layer.regions().front()->region();
}

// Where the walk starts: the seam of the external, of a scarf at its full-height point.
Vec2d seam_of(const Layer &layer, const Seams::Offset::Bead &external, const Seams::Placer &seam_placer)
{
    // The position of the nozzle matters only to "Nearest" without an internal seam offset, and without
    // an offset no wall is routed.
    const boost::variant<Point, Seams::Scarf::Scarf> seam{seam_placer.place_seam(
        &layer, &region_of(layer, external.loop), *external.loop, external.flipped, Point::Zero())};
    const Seams::Scarf::Scarf *scarf{boost::get<Seams::Scarf::Scarf>(&seam)};
    return unscaled(scarf != nullptr ? scarf->end_point : boost::get<Point>(seam));
}

// `walk` goes from a contour's external to a hole's external. The route adds its own conditions to
// the walk's: loops of this layer which can be members, and neighbours all the way round.
void add_thin_wall(
    const std::vector<Seams::Offset::Bead> &beads,
    const std::vector<std::size_t> &walk,
    const double layer_height,
    WallSearch &search
)
{
    const auto refuse = [&](const WallIssue issue) {
        search.refused.emplace_back(beads[walk.front()].loop, issue);
        std::vector<const ExtrusionLoop *> &chain{search.refused_chains.emplace_back()};
        for (auto index{walk.rbegin()}; index != walk.rend(); ++index)
            if (beads[*index].loop != nullptr)
                chain.push_back(beads[*index].loop);
    };

    std::vector<LoopData> loops;
    for (const std::size_t index : walk) {
        const Seams::Offset::Bead &bead{beads[index]};
        // A combined perimeter of a layer above.
        if (!bead.on_this_layer) {
            refuse(WallIssue::Height);
            return;
        }
        // An open line.
        if (bead.loop == nullptr || !is_candidate(*bead.loop)) {
            refuse(WallIssue::NotNested);
            return;
        }
        loops.push_back(prepare(*bead.loop, layer_height));
        if (loops.back().issue) {
            refuse(*loops.back().issue);
            return;
        }
    }
    if (loops.size() == 2) {
        refuse(WallIssue::TwoExternalsOnly);
        return;
    }
    for (std::size_t i = 1; i < loops.size(); ++i)
        if (!neighbours(loops[i - 1], loops[i])) {
            refuse(WallIssue::NotNested);
            return;
        }

    Wall wall;
    wall.two_externals = true;
    for (auto loop{loops.rbegin()}; loop != loops.rend(); ++loop)
        wall.loops.push_back(loop->loop);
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
    // Only now is it known which loops no chain has taken.
    for (Wall &wall : search.walls) {
        const auto innermost{std::find_if(loops.begin(), loops.end(),
            [&wall](const LoopData &loop) { return loop.loop == wall.loops.front(); })};
        wall.inner_left_out = std::any_of(loops.begin(), loops.end(), [&innermost](const LoopData &other) {
            return !other.used && !other.external && is_near(*innermost, other);
        });
    }
    return search;
}

bool gap_fill_between(
    const std::vector<const ExtrusionLoop *> &externals, const std::vector<const ExtrusionEntity *> &fills
)
{
    if (externals.size() < 2)
        return false;
    std::vector<SamplePoint> samples;
    for (const ExtrusionEntity *fill : fills)
        sample_gap_fill(*fill, samples);
    if (samples.empty())
        return false;

    std::vector<LoopData> loops;
    for (const ExtrusionLoop *loop : externals)
        loops.push_back(prepare(*loop, 0.)); // of the loops only the geometry is used
    return std::any_of(samples.begin(), samples.end(), [&loops](const SamplePoint &at) {
        return std::count_if(loops.begin(), loops.end(), [&at](const LoopData &loop) {
                   if (loop.samples.empty())
                       return false;
                   const Distance distance{distance_to(at, loop)};
                   return distance.value <= NeighbourMaxDistance * distance.mean_width;
               }) >= 2;
    });
}

WallSearch find_thin_walls(
    const PrintObject &object, const std::size_t layer_index, const Seams::Placer &seam_placer
)
{
    const Layer &layer{*object.layers()[layer_index]};
    const std::vector<Seams::Offset::Bead> beads{Seams::Offset::collect_beads(
        object, layer_index, object.print()->config().prefer_clockwise_movements.value)};

    WallSearch search;
    for (std::size_t i = 0; i < beads.size(); ++i) {
        const Seams::Offset::Bead &external{beads[i]};
        if (!external.external || !external.contour_side || external.loop == nullptr || !external.on_this_layer)
            continue;
        const std::vector<std::size_t> walk{Seams::Offset::walk_wall(
            beads, i, seam_of(layer, external, seam_placer), layer.print_z - layer.height, layer.print_z)};
        const Seams::Offset::Bead &last{beads[walk.back()]};
        if (walk.size() > 1 && last.external && !last.contour_side)
            add_thin_wall(beads, walk, layer.height, search);
    }
    return search;
}

} // namespace Slic3r::GCode::Routes

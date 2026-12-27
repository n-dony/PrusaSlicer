#include "RouteWalls.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <optional>

#include <boost/variant.hpp>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Flow.hpp"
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

std::optional<WallIssue> issue_of(const std::vector<const ExtrusionPath *> &paths, const double layer_height)
{
    for (const ExtrusionPath *path : paths)
        if (path->role().is_bridge() || path->attributes().pass_index.has_value())
            return WallIssue::Overhang;
    for (const ExtrusionPath *path : paths)
        if (std::abs(path->height() - layer_height) > EPSILON)
            return WallIssue::Height;
    return {};
}

// The vertices of a loop where it turns by more than CornerAngle.
std::vector<Vec2d> corners_of(const Linesf &lines)
{
    std::vector<Vec2d> corners;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const Vec2d direction{lines[i].b - lines[i].a};
        const Linef &previous{lines[i == 0 ? lines.size() - 1 : i - 1]};
        const Vec2d incoming{previous.b - previous.a};
        const double turn{std::atan2(cross2(incoming, direction), incoming.dot(direction))};
        if (std::abs(turn) > CornerAngle)
            corners.push_back(lines[i].a);
    }
    return corners;
}

// Within one bead width of one of the corners.
bool at_corner(const SamplePoint &at, const std::vector<Vec2d> &corners)
{
    return std::any_of(corners.begin(), corners.end(), [&at](const Vec2d &corner) {
        return (at.point - corner).squaredNorm() <= at.width * at.width;
    });
}

// Points at every vertex and at most NeighbourSampleStep apart, marked where the loop has a corner:
// within one bead width of a vertex that turns by more than CornerAngle. A smooth curve turns far less
// per vertex.
std::vector<SamplePoint> sample(const Linesf &lines, const std::vector<double> &widths)
{
    std::vector<SamplePoint> samples;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const Vec2d direction{lines[i].b - lines[i].a};
        const int steps{std::max(1, int(std::ceil(direction.norm() / NeighbourSampleStep)))};
        for (int step = 0; step < steps; ++step)
            samples.push_back({lines[i].a + direction * (double(step) / steps), widths[i]});
    }
    const std::vector<Vec2d> corners{corners_of(lines)};
    for (SamplePoint &at : samples)
        at.corner = at_corner(at, corners);
    return samples;
}

// Of a line, closed or open. `loop` is left empty. A closed one is taken round; of an open one the corner test
// at its two ends reads the other end, which only allows a little more there.
LoopData prepare(const std::vector<const ExtrusionPath *> &paths, const double layer_height)
{
    LoopData data;
    data.issue = issue_of(paths, layer_height);
    data.external = paths.front()->role().is_external();

    Linesf lines;
    for (const ExtrusionPath *path : paths)
        for (std::size_t i = 1; i < path->polyline.size(); ++i) {
            const Vec2d a{unscaled(path->polyline.points[i - 1])};
            const Vec2d b{unscaled(path->polyline.points[i])};
            if (a == b)
                continue;
            lines.emplace_back(a, b);
            data.widths.push_back(path->width());
            data.max_width = std::max(data.max_width, double(path->width()));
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

LoopData prepare(const ExtrusionLoop &loop, const double layer_height)
{
    LoopData data{prepare(paths_of(loop), layer_height)};
    data.loop = &loop;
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

// The loop `to` lies beside this place of a neighbour.
bool is_beside(const SamplePoint &at, const LoopData &to)
{
    const Distance distance{distance_to(at, to)};
    const double max{at.corner ? NeighbourMaxCornerDistance : NeighbourMaxDistance};
    return distance.value >= NeighbourMinDistance * distance.mean_width &&
        distance.value <= max * distance.mean_width;
}

bool follows(const LoopData &from, const LoopData &to)
{
    return std::all_of(from.samples.begin(), from.samples.end(),
        [&to](const SamplePoint &at) { return is_beside(at, to); });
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
    const auto refuse = [&search, &reference, &chain](const WallIssue issue) {
        search.refused.emplace_back(reference.loop, issue);
        std::vector<const ExtrusionLoop *> &loops_of_chain{search.refused_chains.emplace_back()};
        for (const LoopData *loop : chain)
            loops_of_chain.push_back(loop->loop);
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
    wall.all_round = wall.loops.size();
    search.walls.push_back(std::move(wall));
}

// An internal loop which no wall has taken lies beside the innermost of this one (D16).
bool inner_left_out(const Wall &wall, const std::vector<LoopData> &loops)
{
    const auto innermost{std::find_if(loops.begin(), loops.end(),
        [&wall](const LoopData &loop) { return loop.loop == wall.loops.front(); })};
    return std::any_of(loops.begin(), loops.end(), [&innermost](const LoopData &other) {
        return !other.used && !other.external && is_near(*innermost, other);
    });
}

// A closed line with the arc length of each of its segments: the places along it (STEP-42).
class Track
{
public:
    explicit Track(const LoopData &loop) : m_loop{&loop}, m_corners{corners_of(loop.lines.get_lines())}
    {
        double at{0.};
        m_arc.push_back(at);
        for (const Linef &line : loop.lines.get_lines())
            m_arc.push_back(at += (line.b - line.a).norm());
    }

    // Arc s, taken round the line.
    Vec2d point(const double s) const
    {
        const auto [index, along]{this->at(s)};
        const Linef &line{m_loop->lines.get_line(index)};
        return line.a + (line.b - line.a).normalized() * along;
    }

    Vec2d direction(const double s) const
    {
        const Linef &line{m_loop->lines.get_line(this->at(s).first)};
        return (line.b - line.a).normalized();
    }

    double length() const { return m_arc.back(); }

    double nearest(const Vec2d &point) const
    {
        const auto [distance, index, nearest]{m_loop->lines.distance_from_lines_extra<false>(point)};
        return m_arc[index] + (nearest - m_loop->lines.get_line(index).a).norm();
    }

    SamplePoint sample(const double s) const
    {
        SamplePoint result{this->point(s), m_loop->widths[this->at(s).first]};
        result.corner = at_corner(result, m_corners);
        return result;
    }

private:
    // The segment of arc s and the way along it.
    std::pair<std::size_t, double> at(const double s) const
    {
        const double length{m_arc.back()};
        double rest{std::fmod(s, length)};
        rest += rest < 0. ? length : 0.;
        const auto end{std::upper_bound(m_arc.begin(), m_arc.end(), rest)};
        const std::size_t index{std::min(std::size_t(std::max<std::ptrdiff_t>(1, end - m_arc.begin())),
            m_arc.size() - 1) - 1};
        return {index, rest - m_arc[index]};
    }

    const LoopData *m_loop;
    std::vector<double> m_arc; // at the start of each segment, and the length of the loop
    std::vector<Vec2d> m_corners;
};

// Where the path of a wall is on one of its lines: the arc of the seam there, and whether it goes the way of
// the points of the line.
struct OnLine
{
    Track track;
    double arc;
    bool forwards;

    // Arc of the place `way` mm on in print direction.
    double on(const double way) const { return arc + (forwards ? way : -way); }
};

// The place of the seam on `line`, from that of the line outside it: the nearest point, and print direction
// as it runs there.
OnLine inwards(const OnLine &outer, const LoopData &line)
{
    const Track track{line};
    const double arc{track.nearest(outer.track.point(outer.arc))};
    const Vec2d direction{outer.track.direction(outer.arc) * (outer.forwards ? 1. : -1.)};
    return {track, arc, track.direction(arc).dot(direction) >= 0.};
}

// Where a candidate lies beside a line, every StepZoneSample from the place `line` in print direction (STEP-42,
// STEP-46).
class Along
{
public:
    Along(const OnLine &line, const LoopData &candidate)
        : m_lap{line.track.length()}
        , m_count{std::max(1, int(std::ceil(m_lap / StepZoneSample)))}
        , m_step{m_lap / m_count}
        , m_missing(2 * std::size_t(m_count) + 1, 0)
    {
        std::vector<int> missing(m_count);
        for (int i = 0; i < m_count; ++i)
            missing[i] = !is_beside(line.track.sample(line.on(i * m_step)), candidate);
        for (int i = 0; i < 2 * m_count; ++i)
            m_missing[i + 1] = m_missing[i] + missing[i % m_count];
    }

    // All of the line from `from` to `to`, mm from its place, has the candidate beside it.
    bool all(const double from, const double to) const
    {
        const int first{int(std::floor(from / m_step))};
        const int count{std::min(m_count, int(std::ceil(to / m_step)) - first + 1)};
        const int start{(first % m_count + m_count) % m_count};
        return m_missing[start + count] == m_missing[start];
    }

    // The way nearest to 0, on (1), back (-1) or either (0), up to `most`, by which [from, to] is moved until
    // the candidate is beside all of it.
    std::optional<double> way(const double from, const double to, const int direction, const double most) const
    {
        for (int i = 0; i * m_step <= most; ++i)
            for (const int sign : {1, -1})
                if ((direction == 0 || sign == direction) && this->all(from + sign * i * m_step, to + sign * i * m_step))
                    return sign * i * m_step;
        return std::nullopt;
    }

private:
    double m_lap;
    int m_count;
    double m_step;
    std::vector<int> m_missing; // [i]: samples before i without the candidate, over two laps
};

// By how far the steps onto a candidate and off it have to move from their places on the line (mm), and by how
// much the two together: what the choice between candidates goes by.
struct Slides
{
    double lower{0.}, upper{0.};
    double cost() const { return std::abs(lower) + std::abs(upper); }
};

// STEP-42: the candidate is beside the line all along where the path steps off it and back onto it, from a link
// before the seam to the seam, and from behind the ramp a link on. `lower` and `upper` are those places of the
// two halves. STEP-46, with `sliding`: somewhere along the line. `onto_external`: the line is the external, so
// that the two steps are the joint at its seam, which moves as one; off it the path may step later by up to a
// link, and the seam moves only otherwise, and not if it is painted. `gone`: how far the steps before these have
// moved, which carry them along. Nothing is returned for steps further than `limits` in all: `past` says how far.
std::optional<Slides> steps_onto(
    const OnLine &lower, const OnLine &upper, const LoopData &candidate, const double link, const double ramp,
    const bool sliding, const bool onto_external, const bool painted, const Slides &gone, const MoveLimits &limits,
    Beyond &past
)
{
    past = {};
    // The places here are found to one StepZoneSample. half_height_steps() is exact.
    const auto allowed = [](const double way, const double limit) { return way <= limit + StepZoneSample; };
    const std::pair<double, double> before{-link - StepZoneMargin, StepZoneMargin};
    const std::pair<double, double> behind{ramp - StepZoneMargin, ramp + link + StepZoneMargin};
    if (!sliding) {
        for (const auto &[line, zone] : {std::make_pair(&lower, before), std::make_pair(&upper, behind)}) {
            const int steps{std::max(1, int(std::ceil((zone.second - zone.first) / StepZoneSample)))};
            for (int step = 0; step <= steps; ++step)
                if (!is_beside(line->track.sample(line->on(zone.first + (zone.second - zone.first) * step / steps)),
                        candidate))
                    return std::nullopt;
        }
        return Slides{};
    }
    const Along below{lower, candidate};
    const double lap{lower.track.length()};
    if (onto_external) {
        if (below.all(before.first, before.second))
            if (const std::optional<double> later{below.way(behind.first, behind.second, 1, link)}) {
                if (allowed(*later, limits.hidden))
                    return Slides{0., *later};
                (painted ? past.at_paint : past.hidden) = *later;
            }
        if (painted)
            return std::nullopt;
        // Both zones move together.
        for (int i = 1; i * StepZoneSample <= lap / 2.; ++i)
            for (const double way : {i * StepZoneSample, -i * StepZoneSample})
                if (below.all(before.first + way, before.second + way) &&
                    below.all(behind.first + way, behind.second + way)) {
                    if (allowed(std::abs(way), limits.seam))
                        return Slides{way, way};
                    past = {std::abs(way), 0.};
                    return std::nullopt;
                }
        return std::nullopt;
    }
    const Along above{upper, candidate};
    const std::optional<double> back{below.way(before.first, before.second, -1, lap)};
    const std::optional<double> on{above.way(behind.first, behind.second, 1, upper.track.length())};
    if (!back || !on)
        return std::nullopt;
    const double farthest{std::max(std::abs(gone.lower + *back), std::abs(gone.upper + *on))};
    if (!allowed(farthest, limits.hidden)) {
        past.hidden = farthest;
        return std::nullopt;
    }
    return Slides{*back, *on};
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
    const boost::variant<Point, Seams::Scarf::Scarf> seam{seam_placer.route_seam(
        &layer, &region_of(layer, external.loop), *external.loop, external.flipped)};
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
    wall.all_round = wall.loops.size();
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
    for (Wall &wall : search.walls)
        wall.inner_left_out = inner_left_out(wall, loops);
    return search;
}

void extend_at_seam(
    WallSearch &search,
    const ExtrusionEntityCollection &island,
    const double layer_height,
    const std::function<SeamStart(const ExtrusionLoop &)> &seam_of_external,
    const double link,
    const double ramp,
    const std::unordered_set<const ExtrusionLoop *> &taken,
    const MoveLimits &limits
)
{
    std::vector<LoopData> loops;
    for (const ExtrusionEntity *entity : island.entities)
        if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)}; loop != nullptr && is_candidate(*loop))
            loops.push_back(prepare(*loop, layer_height));
    const auto data_of = [&loops](const ExtrusionLoop *loop) {
        return std::find_if(loops.begin(), loops.end(), [loop](const LoopData &data) { return data.loop == loop; });
    };
    const auto mark = [&](const auto &of_wall) {
        for (const ExtrusionLoop *loop : of_wall)
            if (const auto data{data_of(loop)}; data != loops.end())
                data->used = true;
    };
    for (const Wall &wall : search.walls)
        mark(wall.loops);
    for (const std::vector<const ExtrusionLoop *> &chain : search.refused_chains)
        mark(chain);
    mark(taken);

    // STEP-46: first what fits at the seam, so that it stays with the wall it is with there.
    for (const bool sliding : {false, true})
    for (const bool hole_side : {false, true})
        for (LoopData &external : loops) {
            if (!external.external || external.loop->is_clockwise() != hole_side || external.issue ||
                external.samples.empty() || taken.count(external.loop) != 0)
                continue;
            auto wall{std::find_if(search.walls.begin(), search.walls.end(), [&external](const Wall &of_search) {
                return !of_search.two_externals && of_search.loops.back() == external.loop;
            })};
            std::size_t refused{0};
            while (refused < search.refused.size() && search.refused[refused].first != external.loop)
                ++refused;
            const bool alone{refused < search.refused.size() &&
                search.refused[refused].second == WallIssue::NotNested &&
                search.refused_chains[refused].size() == 1};
            if (wall == search.walls.end() && !alone)
                continue;

            std::vector<const ExtrusionLoop *> chain{external.loop};
            if (wall != search.walls.end())
                chain = wall->loops;

            // The place of the seam, from the external inwards line by line: that of the lower half and that of
            // the upper one.
            const SeamStart seam{seam_of_external(*external.loop)};
            const Track track{external};
            OnLine place{track, track.nearest(seam.point), external.loop->is_clockwise() == seam.clockwise};
            for (auto loop{std::next(chain.rbegin())}; loop != chain.rend(); ++loop)
                place = inwards(place, *data_of(*loop));
            OnLine above{place};

            const std::size_t before{chain.size()};
            Slides gone; // of the steps between inner lines, and the late one off the external
            while (true) {
                const auto index{chain.front()->paths.front().attributes().perimeter_index};
                if (!index)
                    break;
                LoopData &current{*data_of(chain.front())};
                LoopData *next{nullptr};
                Slides slides;
                std::optional<OutOfReach> nearest;
                std::pair<double, double> best{std::numeric_limits<double>::max(), 0.};
                for (LoopData &candidate : loops) {
                    if (candidate.used || candidate.external || candidate.issue || candidate.samples.empty() ||
                        candidate.loop->paths.front().attributes().perimeter_index != *index + 1 ||
                        !is_near(current, candidate))
                        continue;
                    Beyond past;
                    const std::optional<Slides> steps{steps_onto(place, above, candidate, link, ramp, sliding,
                        chain.size() == 1, seam.painted, gone, limits, past)};
                    const auto way = [](const Beyond &of) { return std::max({of.seam, of.hidden, of.at_paint}); };
                    if (!steps && way(past) > 0. && (!nearest || way(past) < way(nearest->beyond)))
                        nearest = OutOfReach{candidate.loop, external.loop, past};
                    if (!steps)
                        continue;
                    // Of equal ones the nearest to the seam.
                    const std::pair<double, double> rank{
                        steps->cost(), distance_to(place.track.sample(place.arc), candidate).value};
                    if (rank < best) {
                        best = rank;
                        next = &candidate;
                        slides = *steps;
                    }
                }
                if (next == nullptr) {
                    if (nearest)
                        search.out_of_reach.push_back(*nearest);
                    break;
                }
                next->used = true;
                // A moved seam takes the places of the other steps with it.
                if (chain.size() == 1)
                    gone = {0., slides.lower == 0. ? slides.upper : 0.};
                else
                    gone = {gone.lower + slides.lower, gone.upper + slides.upper};
                chain.insert(chain.begin(), next->loop);
                place = inwards({place.track, place.on(slides.lower), place.forwards}, *next);
                above = inwards({above.track, above.on(slides.upper), above.forwards}, *next);
            }
            if (chain.size() == before)
                continue;

            if (wall != search.walls.end()) {
                wall->loops = std::move(chain);
            } else {
                Wall added;
                added.loops = std::move(chain);
                added.all_round = 1;
                search.walls.push_back(std::move(added));
                search.refused.erase(search.refused.begin() + refused);
                search.refused_chains.erase(search.refused_chains.begin() + refused);
            }
        }
    for (Wall &wall : search.walls)
        if (!wall.two_externals)
            wall.inner_left_out = inner_left_out(wall, loops);
    search.out_of_reach.erase(std::remove_if(search.out_of_reach.begin(), search.out_of_reach.end(),
        [&data_of](const OutOfReach &note) { return data_of(note.line)->used; }), search.out_of_reach.end());
}

std::vector<const ExtrusionEntity *> lines_to_halve(
    const ExtrusionEntityCollection &island,
    const double layer_height,
    const std::vector<const ExtrusionEntity *> &routed,
    const std::vector<const ExtrusionEntity *> &kept
)
{
    const auto holds = [](const std::vector<const ExtrusionEntity *> &lines, const ExtrusionEntity *line) {
        return std::find(lines.begin(), lines.end(), line) != lines.end();
    };
    // What lies beside a routed or a kept line is asked only where there is a kept one.
    std::vector<LoopData> of_routed, of_kept;
    for (const auto &[lines, data] : {std::make_pair(&routed, &of_routed), std::make_pair(&kept, &of_kept)})
        if (!kept.empty())
            for (const ExtrusionEntity *line : *lines)
                if (const std::vector<const ExtrusionPath *> paths{paths_of(*line)}; !paths.empty())
                    data->push_back(prepare(paths, layer_height));

    std::vector<const ExtrusionEntity *> result;
    for (const ExtrusionEntity *line : island.entities) {
        if (holds(routed, line) || holds(kept, line))
            continue;
        const std::vector<const ExtrusionPath *> paths{paths_of(*line)};
        const bool internal{!paths.empty() && std::all_of(paths.begin(), paths.end(), [](const ExtrusionPath *path) {
            return path->role().is_perimeter() && !path->role().is_external() && path->size() >= 2;
        })};
        if (!internal || issue_of(paths, layer_height))
            continue;
        if (!of_kept.empty()) {
            const LoopData data{prepare(paths, layer_height)};
            const auto beside = [&data](const std::vector<LoopData> &others) {
                return std::any_of(others.begin(), others.end(),
                    [&data](const LoopData &other) { return is_near(other, data); });
            };
            if (beside(of_kept) && !beside(of_routed))
                continue;
        }
        result.push_back(line);
    }
    return result;
}

bool is_filler(const ExtrusionEntity &line)
{
    const std::vector<const ExtrusionPath *> paths{paths_of(line)};
    if (paths.empty() || paths.front()->first_point() != paths.back()->last_point())
        return false;
    Polygon outline;
    for (const ExtrusionPath *path : paths)
        outline.points.insert(outline.points.end(), path->polyline.points.begin(), path->polyline.points.end() - 1);
    if (outline.points.size() < 3)
        return true;
    outline.make_counter_clockwise();
    const float spacing{Flow::rounded_rectangle_extrusion_spacing(paths.front()->width(), paths.front()->height())};
    return offset(outline, -float(scaled(double(spacing)))).empty();
}

std::vector<const ExtrusionEntity *> lines_beside(
    const std::vector<const ExtrusionEntity *> &lines,
    const std::vector<const ExtrusionEntity *> &others,
    const double layer_height
)
{
    std::vector<LoopData> of_others;
    for (const ExtrusionEntity *line : others)
        if (const std::vector<const ExtrusionPath *> paths{paths_of(*line)}; !paths.empty())
            of_others.push_back(prepare(paths, layer_height));
    std::vector<const ExtrusionEntity *> result;
    for (const ExtrusionEntity *line : lines) {
        const std::vector<const ExtrusionPath *> paths{paths_of(*line)};
        if (paths.empty())
            continue;
        const LoopData data{prepare(paths, layer_height)};
        if (std::any_of(of_others.begin(), of_others.end(),
                [&data](const LoopData &other) { return is_near(data, other) || is_near(other, data); }))
            result.push_back(line);
    }
    return result;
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

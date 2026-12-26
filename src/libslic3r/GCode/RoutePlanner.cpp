#include "RoutePlanner.hpp"

#include <algorithm>
#include <iterator>
#include <numeric>
#include <optional>
#include <set>
#include <unordered_set>

#include <boost/variant.hpp>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteMaterial.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RouteProtection.hpp"
#include "libslic3r/GCode/RouteSteps.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// What plan_wall() notes of a route; it counts once the route is kept.
struct RouteNotes
{
    bool lined_up{}, strict_unmet{}, hole_join{}, outer_only{};
};

// What one layer adds to the table and to the report of its object.
struct LayerResult
{
    std::vector<Route> routes;
    std::vector<RouteNotes> notes; // of each of them
    std::set<Reason> reasons;
    bool lined_up{}; // a route is kept although all its joints line up (STEP-17)
    bool strict_unmet{}; // a route is kept although Strict is not met
    bool hole_join{};    // a route of Half height joins the hole at the seam, another place being asked for
    TooClose too_close; // what stands too close for the lowered nozzle of a route
    std::optional<NoRoomWall> no_room; // as in Report
    bool no_room_thin{};
    bool no_room_ramp{};
    // Of both Half heights: the orders in which lines are printed (STEP-41), each with the islands which share
    // it, the lines in halves, and whether any inner perimeter is in no path.
    std::vector<std::pair<std::vector<const ExtrusionEntityCollection *>, std::vector<PrintedLine>>> orders;
    std::vector<const ExtrusionEntity *> halved;
    std::vector<const ExtrusionEntity *> unscarfed; // the outer lines of walls which gave up their path
    bool separate{};
    bool other_side{}; // as Report::other_side_layers
    bool touching{};   // as Report::touching_layers
    // STEP-46: what was moved on the layer, and whether a painted seam stopped a path.
    Moved moved;
    bool painted{};
};

Shape shape_of(const PrintObjectConfig &config)
{
    const double link{config.continuous_route_link_length.value};
    return {link, link * config.continuous_route_overlap.value / 100., config.continuous_route_ramp_length.value,
        config.continuous_route_crossing_taper.value / 100., config.continuous_route_steepness.value};
}

// The loop as one closed line in mm, going round clockwise or not as asked.
LoopLine loop_line(const ExtrusionLoop &loop, const bool clockwise)
{
    std::vector<Vec2d> points;
    std::vector<ExtrusionAttributes> attributes;
    for (const ExtrusionPath &path : loop.paths)
        // The paths of a loop join end to end: the first point of each but the first is there already.
        for (std::size_t i = points.empty() ? 0 : 1; i < path.polyline.size(); ++i) {
            if (!points.empty())
                attributes.push_back(path.attributes());
            points.push_back(unscaled(path.polyline.points[i]));
        }
    if (loop.is_clockwise() != clockwise) {
        std::reverse(points.begin(), points.end());
        std::reverse(attributes.begin(), attributes.end());
    }
    return make_loop_line(points, attributes);
}

// The place of the loop nearest to `point`, and its arc length on the loop.
std::pair<Vec2d, double> nearest_on(const LoopLine &line, const Vec2d &point)
{
    Linesf lines;
    for (std::size_t i = 0; i + 1 < line.points.size(); ++i)
        lines.emplace_back(line.points[i], line.points[i + 1]);
    const AABBTreeLines::LinesDistancer<Linef> distancer{std::move(lines)};
    const auto [distance, index, nearest]{distancer.distance_from_lines_extra<false>(point)};
    return {nearest, line.arc[index] + (nearest - line.points[index]).norm()};
}

HoleSeam hole_seam_of(const InternalSeamOffsetHoles holes)
{
    switch (holes) {
    case isohSame: return HoleSeam::SameAsOuter;
    case isohOpposite: return HoleSeam::Opposite;
    case isohAlternate: break;
    }
    return HoleSeam::Alternate;
}

PlanResult plan_of(const ContinuousRoute menu, const Request &request)
{
    switch (menu) {
    case ContinuousRoute::HalfHeight: return half_height(request);
    case ContinuousRoute::HalfHeightHalfLoops: return half_height_half_loops(request);
    case ContinuousRoute::OneCrossing: return one_crossing(request);
    case ContinuousRoute::Off:
    case ContinuousRoute::HalfLoops: break;
    }
    return half_loops(request);
}

// The length of the outer perimeter at which the plan of this wall has room, all its perimeters longer by the
// same; nothing up to 500 mm more. Found in steps of 1 mm, then of 0.05 mm.
std::optional<double> length_with_room(
    const Request &request, const ContinuousRoute menu, const Seams::Offset::Settings &offset
)
{
    const double length{request.lengths.back()};
    const auto fits = [&](const double more) {
        Request longer{request};
        for (double &of_loop : longer.lengths)
            of_loop += more;
        longer.offset = offset.length_on(longer.lengths.back());
        if (longer.thin && longer.thin->painted)
            *longer.thin->painted *= longer.lengths.back() / length;
        return plan_of(menu, longer).plan.has_value();
    };
    if (fits(0.))
        return length;
    for (int whole = 1; whole <= 500; ++whole)
        if (fits(whole)) {
            for (int part = 1; part < 20; ++part)
                if (fits(whole - 1 + part * 0.05))
                    return length + whole - 1 + part * 0.05;
            return length + whole;
        }
    return std::nullopt;
}

// What the warning says of a wall whose plan has no room.
void add_no_room(
    Request request, const ContinuousRoute menu, const Seams::Offset::Settings &offset, LayerResult &result
)
{
    result.no_room_thin = result.no_room_thin || request.thin.has_value();
    // The lengths are searched for one wall of the layer: with many small ones each would cost as much.
    if (result.no_room)
        return;
    const std::optional<double> needed{length_with_room(request, menu, offset)};
    result.no_room = NoRoomWall{request.lengths.back(), needed.value_or(0.)};
    // A shorter ramp helps where with the shortest one a shorter wall would do.
    if (prints_half_heights(menu) && request.shape.ramp > MinRampLength) {
        request.shape.ramp = MinRampLength;
        const std::optional<double> shorter{length_with_room(request, menu, offset)};
        result.no_room_ramp = result.no_room_ramp || (shorter && (!needed || *shorter < *needed - 0.01));
    }
}

// With the internal seam offset off the Rotating seam places the seams of holes itself, by "Seam on holes"
// (STEP-38). A seam painted on the hole wins over it.
bool rotating_asks_elsewhere(Request request, const PrintObjectConfig &config)
{
    if (!request.thin || request.thin->painted || config.seam_position.value != spRotating ||
        config.seam_rotation_hole_offset.value != srhoOpposite ||
        Seams::Offset::Settings::from_config(config).enabled)
        return false;
    request.thin->holes = HoleSeam::Opposite;
    return hole_join_asked_elsewhere(request);
}

// The seam of an external as its wall is printed, of a scarf at its full-height point (D19).
SeamStart seam_start(
    const Layer &layer,
    const PrintRegion &region,
    const ExtrusionLoop &external,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements
)
{
    // As GCode::ExtrusionOrder prints the external: the whole wall goes that way round.
    const bool flipped{Seams::Offset::prints_reversed(external, prefer_clockwise_movements)};
    const boost::variant<Point, Seams::Scarf::Scarf> seam{seam_placer.route_seam(&layer, &region, external, flipped)};
    const Seams::Scarf::Scarf *scarf{boost::get<Seams::Scarf::Scarf>(&seam)};
    return {unscaled(scarf != nullptr ? scarf->end_point : boost::get<Point>(seam)),
        external.is_clockwise() != flipped,
        seam_placer.painted_seam(&layer, &region, external, flipped).has_value()};
}

// STEP-44: a loop which is beside its neighbour where the path steps only is not joined if it brings a refusal of
// its own; what is further in goes with it.
void drop_refused(Wall &wall, const Layer &layer, const PrintRegion &region)
{
    for (std::size_t members = wall.all_round + 1; members <= wall.loops.size(); ++members) {
        Wall longer{wall};
        longer.loops.erase(longer.loops.begin(), longer.loops.end() - members);
        if (wall_refusal(longer, layer, region)) {
            wall.loops.erase(wall.loops.begin(), wall.loops.end() - (members - 1));
            return;
        }
    }
}

// What Half height needs to know of the print.
struct LoweredChecks
{
    const PrintConfig &config;
    const FinishedMaterial material;
    // An extruder switch by height prints a layer with another nozzle than its settings name.
    const bool switches_extruders;
    // STEP-47: UnjoinedLinesPrinted.
    const UnjoinedLines unjoined;
};

// The fills which are printed after the perimeters of `island` as part of the same island of the layer,
// with the settings of their regions.
struct IslandFills
{
    std::vector<const ExtrusionEntity *> entities;
    std::vector<const PrintRegionConfig *> regions;
};

IslandFills fills_of(const Layer &layer, const ExtrusionEntityCollection &island)
{
    IslandFills result;
    for (std::size_t region = 0; region < layer.regions().size(); ++region) {
        const ExtrusionEntitiesPtr &islands{layer.regions()[region]->perimeters().entities};
        const auto found{std::find(islands.begin(), islands.end(), &island)};
        if (found == islands.end())
            continue;
        const std::uint32_t index{std::uint32_t(found - islands.begin())};
        for (const LayerSlice &slice : layer.lslices_ex)
            for (const LayerIsland &of_slice : slice.islands) {
                if (of_slice.perimeters.region() != region || index < *of_slice.perimeters.begin() ||
                    index >= *of_slice.perimeters.end())
                    continue;
                for (const LayerExtrusionRange &range : of_slice.fills)
                    for (const std::uint32_t fill : range) {
                        const LayerRegion &of_fill{*layer.regions()[range.region()]};
                        result.entities.push_back(of_fill.fills().entities[fill]);
                        result.regions.push_back(&of_fill.region().config());
                    }
            }
    }
    return result;
}

// D23: something of this island may be printed before its perimeters, beside the lowered nozzle.
bool infill_may_come_first(
    const Layer &layer, const PrintRegion &region, const IslandFills &fills, const PrintConfig &config
)
{
    if (config.infill_first.value)
        return true;
    // Purging into the infill or the object is printed first.
    if (prints_wipe_tower(*layer.object()->print())) {
        if (layer.object()->config().wipe_into_objects.value)
            return true;
        for (const LayerRegion *of_layer : layer.regions())
            if (of_layer->region().config().wipe_into_infill.value)
                return true;
    }
    // Another extruder may have its turn before that of the perimeters.
    if (config.nozzle_diameter.size() > 1) {
        const int perimeters{region.config().perimeter_extruder.value};
        for (const PrintRegionConfig *of_fill : fills.regions)
            if (of_fill->infill_extruder.value != perimeters || of_fill->solid_infill_extruder.value != perimeters)
                return true;
    }
    return false;
}

// The nozzle flat of the extruder of a wall, or the widest one where that extruder is not certain.
double flat_of(const PrintRegion &region, const LoweredChecks &checks)
{
    const std::vector<double> &flats{checks.config.nozzle_flat_diameter.values};
    if (checks.switches_extruders && !flats.empty())
        return *std::max_element(flats.begin(), flats.end());
    return checks.config.nozzle_flat_diameter.get_at(std::max(region.config().perimeter_extruder.value, 1) - 1);
}

// What refuses Half height for a whole island; nothing of it is printed in halves then.
std::optional<Reason> island_refusal(
    const Layer &layer, const PrintRegion &region, const IslandFills &fills, const LoweredChecks &checks
)
{
    if (const std::optional<Reason> reason{half_height_refusal(
            checks.config, region.config().perimeter_extruder.value, layer.height)})
        return reason;
    if (infill_may_come_first(layer, region, fills, checks.config))
        return Reason::InfillFirst;
    if (checks.material.two_pass_bridge_at(layer.print_z))
        return Reason::TwoPassBridge;
    return std::nullopt;
}

// What the walls of one island ask of its order (STEP-41).
struct IslandWalls
{
    std::vector<const ExtrusionEntity *> kept;      // lines of walls which are printed as they are
    std::vector<const ExtrusionEntity *> hole_last; // the hole's line of a thin wall without a path
};

// The lowered moves of the lower half of a line.
void add_lower_half(std::vector<LoweredSegment> &lowered, const ExtrusionEntity &line, const double print_z)
{
    for (const ExtrusionPath *path : paths_of(line))
        for (std::size_t i = 1; i < path->polyline.size(); ++i)
            lowered.push_back({unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]),
                print_z - path->height() / 2.});
}

// An island of both Half heights on its way into an order.
struct OrderedIsland
{
    const ExtrusionEntityCollection *lines;
    const PrintRegion *region;
    const IslandWalls *walls;
    const std::vector<std::size_t> *routes; // indices in LayerResult::routes
    IslandFills fills{};
    // The inner perimeters in no path which may be printed on their own.
    std::vector<const ExtrusionEntity *> separate{};
    std::vector<LoweredSegment> lowered{}; // what may be printed below the layer
    std::vector<FinishedLine> finished{};  // all its lines, as they stand in the end
    Eigen::AlignedBox2d lowered_box{}, finished_box{};
};

// A line as it stands when it is finished.
void add_finished(std::vector<FinishedLine> &finished, const ExtrusionEntity &line, const double print_z)
{
    for (const ExtrusionPath *path : paths_of(line))
        for (std::size_t i = 1; i < path->polyline.size(); ++i)
            finished.push_back({unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]),
                path->width(), print_z});
}

// What may be lowered in this island and where its lines are, to see which islands come close to each other.
void measure(OrderedIsland &island, const double print_z, const std::vector<Route> &routes)
{
    for (const std::size_t index : *island.routes)
        for (const LoweredSegment &segment : lowered_segments(routes[index].path, print_z))
            island.lowered.push_back(segment);
    for (const ExtrusionEntity *line : island.separate)
        add_lower_half(island.lowered, *line, print_z);
    for (const ExtrusionEntity *line : island.lines->entities)
        add_finished(island.finished, *line, print_z);
    for (const LoweredSegment &segment : island.lowered) {
        island.lowered_box.extend(segment.from);
        island.lowered_box.extend(segment.to);
    }
    for (const FinishedLine &line : island.finished) {
        island.finished_box.extend(line.from);
        island.finished_box.extend(line.to);
    }
}

// Whether the lowered nozzle of one island comes too close to a line of the other.
bool runs_beside(const OrderedIsland &lowered, const OrderedIsland &finished, const double flat)
{
    if (lowered.lowered.empty() || finished.finished.empty())
        return false;
    // No bead is wider than the flat of the nozzle and 1 mm.
    const double reach{clearance(flat, flat + 1.)};
    const Eigen::AlignedBox2d near{(lowered.lowered_box.min().array() - reach).matrix(),
        (lowered.lowered_box.max().array() + reach).matrix()};
    return near.intersects(finished.finished_box) && too_close(lowered.lowered, finished.finished, flat).materials != 0;
}

// The islands of a layer in groups: two which come close to each other where one of them is lowered are printed
// in one order, as whichever of them came second would run beside the finished first. Only islands of one region,
// which are printed with the same settings.
std::vector<std::vector<std::size_t>> grouped(
    const std::vector<OrderedIsland> &islands, const LoweredChecks &checks
)
{
    std::vector<std::size_t> first(islands.size()); // of its group
    std::iota(first.begin(), first.end(), std::size_t{0});
    const auto root = [&first](std::size_t i) {
        while (first[i] != i)
            i = first[i] = first[first[i]];
        return i;
    };
    for (std::size_t a = 0; a < islands.size(); ++a)
        for (std::size_t b = a + 1; b < islands.size(); ++b) {
            if (islands[a].region != islands[b].region || root(a) == root(b))
                continue;
            const double flat{flat_of(*islands[a].region, checks)};
            if (runs_beside(islands[a], islands[b], flat) || runs_beside(islands[b], islands[a], flat))
                first[std::max(root(a), root(b))] = std::min(root(a), root(b));
        }
    std::vector<std::vector<std::size_t>> result(islands.size());
    for (std::size_t i = 0; i < islands.size(); ++i)
        result[root(i)].push_back(i);
    result.erase(std::remove_if(result.begin(), result.end(),
        [](const std::vector<std::size_t> &group) { return group.empty(); }), result.end());
    return result;
}

// Whether the wall within `a` comes before that within `b`: by the middle, from left to right and then from front
// to back, and of two around one middle the wider one first. It stays the same from layer to layer.
bool stands_before(const BoundingBoxf &a, const BoundingBoxf &b)
{
    constexpr double Same{0.1};
    for (const int axis : {0, 1}) {
        const double by{a.center()[axis] - b.center()[axis]};
        if (std::abs(by) > Same)
            return by < 0.;
    }
    return a.size().sum() > b.size().sum() + Same;
}

// Which paths of these, by their index in `routes`, give up because another one would run with the lowered nozzle
// beside them or they beside it, and the order of the others.
PathChoice choose_among(
    const std::vector<std::size_t> &of_group, const std::vector<Route> &routes, const double print_z, const double flat
)
{
    const std::size_t count{of_group.size()};
    std::vector<double> lengths(count, 0.);
    std::vector<std::vector<bool>> beside(count, std::vector<bool>(count, false));
    std::vector<std::vector<FinishedLine>> finished(count);
    std::vector<BoundingBoxf> boxes(count);
    for (std::size_t i = 0; i < count; ++i)
        for (const ExtrusionLoop *loop : routes[of_group[i]].members) {
            lengths[i] += unscaled(loop->length());
            add_finished(finished[i], *loop, print_z);
            for (const ExtrusionPath &path : loop->paths)
                for (const Point &point : path.polyline.points)
                    boxes[i].merge(unscaled(point));
        }
    // Of walls of nearly equal length the same one gives up on every layer: the one further on in this order.
    std::vector<std::size_t> rank(count, 0);
    for (std::size_t i = 0; i < count; ++i)
        for (std::size_t other = 0; other < count; ++other)
            rank[i] += other != i && stands_before(boxes[other], boxes[i]);
    for (std::size_t b = 0; b < count && count > 1; ++b) {
        const std::vector<LoweredSegment> lowered{lowered_segments(routes[of_group[b]].path, print_z)};
        for (std::size_t a = 0; a < count; ++a)
            beside[a][b] = a != b && too_close(lowered, finished[a], flat).materials != 0;
    }
    return choose_paths(lengths, beside, rank);
}

// STEP-41: the order of an island of both Half heights, or of several printed as one, and the check of what is
// lowered in it (D24). A path which gives up is marked in `given_up`.
void order_group(
    const std::vector<const OrderedIsland *> &islands,
    const Layer &layer,
    const LoweredChecks &checks,
    std::vector<bool> &given_up,
    LayerResult &result
)
{
    std::vector<std::size_t> of_group;
    ExtrusionEntitiesPtr lines;
    std::vector<const ExtrusionEntityCollection *> collections;
    std::vector<const ExtrusionEntity *> fills, separate, kept, hole_last, halved;
    const auto append = [](auto &to, const auto &from) { to.insert(to.end(), from.begin(), from.end()); };
    for (const OrderedIsland *island : islands) {
        append(of_group, *island->routes);
        append(lines, island->lines->entities);
        append(fills, island->fills.entities);
        append(separate, island->separate);
        append(kept, island->walls->kept);
        append(hole_last, island->walls->hole_last);
        collections.push_back(island->lines);
    }
    // The paths in the order of the part's own lines, not in that in which they were planned.
    const auto place = [&lines, &result](const std::size_t index) {
        return std::find(lines.begin(), lines.end(), result.routes[index].carrier) - lines.begin();
    };
    std::sort(of_group.begin(), of_group.end(),
        [&place](const std::size_t a, const std::size_t b) { return place(a) < place(b); });
    const double flat{flat_of(*islands.front()->region, checks)};
    const PathChoice choice{choose_among(of_group, result.routes, layer.print_z, flat)};

    std::vector<const ExtrusionEntity *> carriers, routed;
    for (const std::size_t i : choice.order) {
        const Route &route{result.routes[of_group[i]]};
        carriers.push_back(route.carrier);
        append(routed, route.members);
    }
    // A wall which gives up its path is printed as separate lines: its inner perimeters in halves, its outer one
    // whole after the paths, and that of the other side of a thin wall after everything.
    for (const std::size_t i : choice.given_up) {
        given_up[of_group[i]] = true;
        result.touching = true;
        const std::vector<const ExtrusionLoop *> &members{result.routes[of_group[i]].members};
        for (const ExtrusionLoop *member : members)
            if (is_outer_line(*member))
                result.unscarfed.push_back(member);
            else
                halved.push_back(member);
        if (members.size() > 1 && is_outer_line(*members.front())) {
            hole_last.push_back(members.front());
            result.other_side = true;
        }
    }

    result.separate = result.separate || !separate.empty();
    // STEP-47, the one place which decides how a line in no path is printed: a filler once at the end; else one
    // with a path beside it in halves; any other once after the paths.
    std::vector<const ExtrusionEntity *> once, fillers;
    for (const ExtrusionEntity *line : separate)
        if (checks.unjoined == UnjoinedLines::IfNeeded && is_filler(*line))
            fillers.push_back(line);
        else if (checks.unjoined == UnjoinedLines::AllInHalves ||
            (checks.unjoined == UnjoinedLines::IfNeeded && !lines_beside({line}, routed, layer.height).empty()))
            halved.push_back(line);
        else
            once.push_back(line);
    std::vector<PrintedLine> order{
        order_of_lines(lines, carriers, routed, halved, once, kept, hole_last, fillers)};
    if (order.empty())
        return;

    // D24, STEP-44. What stands too close at any instance is warned about; nothing is changed (STEP-38). What is
    // finished for a lowered move of these islands: everything but their lines, except the paths printed before
    // it. Every other line of them is printed later, or half a layer lower.
    const std::vector<const ExtrusionEntity *> all{lines.begin(), lines.end()};
    std::vector<LoweredSegment> halves;
    for (const ExtrusionEntity *line : halved)
        add_lower_half(halves, *line, layer.print_z);
    result.too_close.add(checks.material.too_close(halves, {layer.object(), &layer, all, fills}, flat));
    std::vector<const ExtrusionEntity *> finished;
    for (const std::size_t i : choice.order) {
        const Route &route{result.routes[of_group[i]]};
        OwnRoute own{layer.object(), &layer, {}, fills};
        std::copy_if(all.begin(), all.end(), std::back_inserter(own.loops), [&finished](const ExtrusionEntity *line) {
            return std::find(finished.begin(), finished.end(), line) == finished.end();
        });
        result.too_close.add(checks.material.too_close(lowered_segments(route.path, layer.print_z), own, flat));
        append(finished, route.members);
    }

    result.halved.insert(result.halved.end(), halved.begin(), halved.end());
    result.orders.emplace_back(std::move(collections), std::move(order));
}

// The orders of the islands of a layer. Those with a refusal of the whole island have none.
void order_layer(
    std::vector<OrderedIsland> &islands,
    const Layer &layer,
    const LoweredChecks &checks,
    std::vector<bool> &given_up,
    LayerResult &result
)
{
    islands.erase(std::remove_if(islands.begin(), islands.end(), [&](OrderedIsland &island) {
        island.fills = fills_of(layer, *island.lines);
        return island_refusal(layer, *island.region, island.fills, checks).has_value();
    }), islands.end());
    std::vector<const ExtrusionEntity *> routed;
    for (const Route &route : result.routes)
        routed.insert(routed.end(), route.members.begin(), route.members.end());
    for (OrderedIsland &island : islands) {
        island.separate = lines_to_halve(*island.lines, layer.height, routed, island.walls->kept);
        if (islands.size() > 1)
            measure(island, layer.print_z, result.routes);
    }
    for (const std::vector<std::size_t> &group : grouped(islands, checks)) {
        std::vector<const OrderedIsland *> of_group;
        for (const std::size_t i : group)
            of_group.push_back(&islands[i]);
        order_group(of_group, layer, checks, given_up, result);
    }
}

// Counts what was noted of the routes which are kept and forgets those which gave up.
void count_routes(const std::vector<bool> &given_up, LayerResult &result)
{
    std::vector<Route> kept;
    for (std::size_t i = 0; i < result.routes.size(); ++i) {
        if (given_up[i])
            continue;
        const RouteNotes &notes{result.notes[i]};
        result.lined_up = result.lined_up || notes.lined_up;
        result.strict_unmet = result.strict_unmet || notes.strict_unmet;
        result.hole_join = result.hole_join || notes.hole_join;
        if (notes.outer_only)
            result.reasons.insert(Reason::OuterOnly); // D16
        const Moved &moved{result.routes[i].moved};
        result.moved.inner = std::max(result.moved.inner, moved.inner);
        result.moved.seam = std::max(result.moved.seam, moved.seam);
        result.moved.hole = std::max(result.moved.hole, moved.hole);
        kept.push_back(std::move(result.routes[i]));
    }
    result.routes = std::move(kept);
}

// What became of a wall.
enum class Outcome {
    Routed,
    Refused, // it is printed as it is
    NoPath,  // no room
    NoFit,   // a link does not fit, or the lines are not beside each other
};

// What was moved of a wall, and whether a painted seam stopped its path (STEP-46).
struct Moves
{
    Moved moved;
    bool painted{false};
};

// The path of a wall, or why there is none.
struct Path
{
    PlanResult planned{};
    std::optional<Built> built{};
    Refusal refusal{Refusal::None};
    bool not_nested{false}; // the lines are not beside each other at the seam
};

// The most places of steps which build() may refuse before the wall gives up its innermost line.
constexpr int MaxStepRounds{8};

// What the search of the places has to pass over, as build() could not follow link `failed` of `plan`.
BadPlace bad_place(
    const Plan &plan, const std::size_t failed, const HalfHeightSteps &steps, const bool thin, const double seam_move
)
{
    const Link &link{plan.links[failed]};
    const std::size_t external{steps.lines.size() - 1}, inner{std::min(link.from, link.to)};
    if (thin && link.kind == LinkKind::Joint && inner == 0)
        return {external - 1, true, steps.hole, 0.};
    const std::size_t step{external - 1 - inner};
    const bool upper{link.level_after == Level::Upper};
    if (step == 0)
        return {0, false, seam_move, steps.upper[0]};
    return {step, upper, upper ? steps.upper[step] : steps.lower[step], 0.};
}

// The path of a wall of Half height. All its steps at the seam; if one does not fit there, at the nearest places
// where they do (STEP-46); if there is none, without its innermost line (STEP-44). `lines`, `wall` and `request`
// end up as the path has them, `seam` moved if it had to be.
Path half_height_path(
    std::vector<LoopLine> &lines, Wall &wall, Request &request, double &seam, const bool seam_painted, Moves &moves
)
{
    const Shape shape{request.shape};
    const bool thin{wall.two_externals};
    const std::optional<double> hole_painted{request.thin ? request.thin->painted : std::nullopt};
    while (true) {
        Path path;
        const std::size_t count{lines.size()};
        if (count < 2) {
            path.not_nested = true;
            return path;
        }
        const LinkLengths at_seam{
            link_lengths(lines, std::min(wall.all_round, count), seam, shape.link, shape.ramp)};
        request.lengths = at_seam.lengths;
        if (at_seam.fitting >= count) {
            path.planned = half_height(request);
            if (path.planned.plan)
                path.built = build(lines, *path.planned.plan, shape, seam, &path.refusal, request.lengths);
            if (path.built)
                return path;
        } else {
            path.not_nested = true;
        }

        // STEP-46, not for want of room.
        const bool no_room{!path.not_nested && (!path.planned.plan || path.refusal == Refusal::NoRoom)};
        std::vector<BadPlace> bad;
        for (int round = 0; !no_room && round < MaxStepRounds; ++round) {
            bool painted{false};
            const std::optional<HalfHeightSteps> steps{half_height_steps(lines, std::min(wall.all_round, count),
                shape, seam, seam_painted, thin, hole_painted, bad, painted)};
            moves.painted = moves.painted || painted;
            if (!steps)
                break;
            Request moved{request};
            moved.lengths = steps->lengths;
            Path found{half_height(moved)};
            if (!found.planned.plan)
                break;
            steps->put_on(*found.planned.plan, thin);
            std::size_t failed{std::numeric_limits<std::size_t>::max()};
            found.built = build(steps->lines, *found.planned.plan, shape, steps->seam, &found.refusal,
                steps->lengths, &failed);
            if (found.built) {
                wall.loops.erase(wall.loops.begin(), wall.loops.end() - steps->lines.size());
                lines = steps->lines;
                request = moved;
                seam = steps->seam;
                moves = {steps->moved, false};
                return found;
            }
            if (found.refusal == Refusal::NoRoom || failed >= found.planned.plan->links.size())
                break;
            bad.push_back(bad_place(*found.planned.plan, failed, *steps, thin, steps->seam - seam));
        }
        if (thin || count <= 2)
            return path;
        wall.loops.erase(wall.loops.begin());
        lines.erase(lines.begin());
    }
}

// The path of a wall in the modes which read the offset: as planned; if a link does not fit, with its step moved
// (STEP-46).
Path offset_path(
    const std::vector<LoopLine> &lines, const ContinuousRoute menu, Request &request, double &seam,
    const bool seam_painted, Moves &moves
)
{
    Path path{plan_of(menu, request)};
    if (path.planned.plan)
        path.built = build(lines, *path.planned.plan, request.shape, seam, &path.refusal, request.lengths);
    if (path.built || !path.planned.plan || path.refusal == Refusal::NoRoom)
        return path;
    Plan plan;
    Moved moved;
    Refusal refusal;
    Request with_moves{request};
    double at{seam};
    std::optional<Built> built{move_steps(
        lines, [menu](const Request &of) { return plan_of(menu, of); }, menu == ContinuousRoute::OneCrossing,
        with_moves, at, seam_painted, plan, moved, moves.painted, refusal)};
    if (built) {
        path.planned = {std::move(plan), Refusal::None};
        path.built = std::move(built);
        path.refusal = Refusal::None;
        request = with_moves;
        seam = at;
        moves.moved = moved;
    }
    return path;
}

Outcome plan_wall(
    Wall wall, // lines may be left out of it, from the inside (STEP-44)
    const ExtrusionEntityCollection &island,
    const Layer &layer,
    const PrintRegion &region,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered, // of both Half heights, else nullptr
    const bool report_no_path,    // count why there is no path
    LayerResult &result
)
{
    // Stream B (STEP-16): what refuses a wall is in RouteFallback. Asked of the loops which follow each other all
    // the way round first.
    Wall all_round{wall};
    all_round.loops.erase(all_round.loops.begin(), all_round.loops.end() - wall.all_round);
    if (const std::optional<Reason> reason{wall_refusal(all_round, layer, region)}) {
        result.reasons.insert(*reason);
        return Outcome::Refused;
    }

    const PrintObjectConfig &config{layer.object()->config()};
    const ContinuousRoute menu{config.continuous_route.value};
    const bool halves{prints_half_heights(menu)};
    if (halves)
        if (const std::optional<Reason> reason{
                island_refusal(layer, region, fills_of(layer, island), *lowered)}) {
            result.reasons.insert(*reason);
            return Outcome::Refused;
        }
    drop_refused(wall, layer, region);
    const SeamStart seam{
        seam_start(layer, region, *wall.loops.back(), seam_placer, prefer_clockwise_movements)};

    std::vector<LoopLine> lines;
    for (const ExtrusionLoop *loop : wall.loops)
        lines.push_back(loop_line(*loop, seam.clockwise));
    // The wall coordinate is 0 at the seam of the external.
    double seam_arc{nearest_on(lines.back(), seam.point).second};
    const Shape shape{shape_of(config)};
    // STEP-43: of the lines which are beside their neighbour where the path steps only.
    run_as_outer(lines, wall.all_round, seam_arc);
    const LinkLengths at_seam{link_lengths(lines, wall.all_round, seam_arc, shape.link, shape.ramp)};
    const double length{at_seam.lengths.back()};

    const Seams::Offset::Settings offset{Seams::Offset::Settings::from_config(config)};
    Request request{at_seam.lengths, offset.length_on(length), shape};
    if (wall.two_externals) {
        // The hole's joint is not where place_seam() would start the hole: a route counts joints, not loops
        // (D28). A painted seam is kept. Half height joins at the seam and reads this for its warning only.
        request.thin = ThinWall{hole_seam_of(offset.holes)};
        const ExtrusionLoop &hole{*wall.loops.front()};
        const std::optional<Point> painted{seam_placer.painted_seam(
            &layer, &region, hole, Seams::Offset::prints_reversed(hole, prefer_clockwise_movements))};
        if (painted) {
            // To the wall coordinate as build() goes from there to a loop: nearest point by nearest point.
            Vec2d point{unscaled(*painted)};
            for (std::size_t i = 1; i + 1 < lines.size(); ++i)
                point = nearest_on(lines[i], point).first;
            request.thin->painted = nearest_on(lines.back(), point).second - seam_arc;
        }
    }
    // STEP-38: an offset of 0 refuses a wall only where the plan would put something at it. Half height reads
    // no offset.
    if (menu != ContinuousRoute::HalfHeight && !(request.offset > 0.) && uses_offset(request)) {
        result.reasons.insert(Reason::NoOffset);
        return Outcome::Refused;
    }
    Moves moves;
    Path path_of{menu == ContinuousRoute::HalfHeight ?
            half_height_path(lines, wall, request, seam_arc, seam.painted, moves) :
            offset_path(lines, menu, request, seam_arc, seam.painted, moves)};
    const PlanResult &planned{path_of.planned};
    const std::optional<Built> &built{path_of.built};
    const Refusal refusal{path_of.refusal};
    if (!built) {
        const Outcome outcome{!path_of.not_nested && refusal != Refusal::None ? Outcome::NoPath : Outcome::NoFit};
        const bool no_room{!path_of.not_nested && (!planned.plan || refusal == Refusal::NoRoom)};
        if (!report_no_path)
            return no_room ? Outcome::NoPath : Outcome::NoFit;
        if (moves.painted) {
            result.painted = true;
        }
        if (path_of.not_nested) {
            result.reasons.insert(Reason::NotNested);
            return Outcome::NoFit;
        }
        if (!planned.plan) {
            result.reasons.insert(Reason::NoRoom); // the walls of two loops or more are taken
            add_no_room(request, menu, offset, result);
            return Outcome::NoPath;
        }
        result.reasons.insert(no_room ? Reason::NoRoom : Reason::Corner); // D18
        if (no_room) {
            result.no_room_thin = result.no_room_thin || wall.two_externals;
            result.no_room_ramp = result.no_room_ramp || (halves && shape.ramp > MinRampLength);
        }
        return outcome;
    }
    // STEP-17: the default counts a line-up. Strict that is not met is counted too and the route is kept
    // (STEP-38: a selected feature does not switch itself off).
    const bool strict{config.continuous_route_protection.value == RouteProtection::Strict};
    const bool strict_unmet{strict && most_joined_loops(*planned.plan, request) >= lines.size()};
    std::vector<Limit> limits;
    GCode::SmoothPath path{to_smooth_path(built->samples, lines, layer.height, &limits)};
    Route route{wall.loops, nullptr, std::move(path), 0., built->tightest_bend};
    route.steepest_rise = built->steepest_rise * layer.height;
    route.limits = std::move(limits);
    route.all_round = std::min(wall.all_round, wall.loops.size());
    route.moved = moves.moved;
    const auto first{std::find_if(island.entities.begin(), island.entities.end(), [&wall](const ExtrusionEntity *entity) {
        return std::find(wall.loops.begin(), wall.loops.end(), entity) != wall.loops.end();
    })};
    route.carrier = static_cast<const ExtrusionLoop *>(*first);
    for (const GCode::SmoothPathElement &element : route.path)
        route.max_mm3_per_mm = std::max(route.max_mm3_per_mm, double(element.path_attributes.mm3_per_mm));
    result.routes.push_back(std::move(route));
    result.notes.push_back({
        !strict && most_joined_pairs(*planned.plan, request) + 1 >= lines.size(),
        strict_unmet,
        // Warned only (STEP-37): no setting is changed.
        menu == ContinuousRoute::HalfHeight &&
            (hole_join_asked_elsewhere(request) || rotating_asks_elsewhere(request, config)),
        wall.inner_left_out,
    });
    return Outcome::Routed;
}

// The island which holds all loops of the wall, and its region; nothing if they are in several.
std::optional<std::pair<const ExtrusionEntityCollection *, const PrintRegion *>> island_of(
    const Wall &wall, const Layer &layer
)
{
    for (const LayerRegion *layer_region : layer.regions())
        for (const ExtrusionEntity *entity : layer_region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
                const auto in_island = [island](const ExtrusionLoop *loop) {
                    return std::find(island->entities.begin(), island->entities.end(), loop) != island->entities.end();
                };
                if (std::all_of(wall.loops.begin(), wall.loops.end(), in_island))
                    return std::make_pair(island, &layer_region->region());
            }
    return std::nullopt;
}

// `layer_index` is the position in PrintObject::layers(). `refusals`: those of the object. With any of
// them, nothing is planned and they are counted.
LayerResult plan_layer(
    const PrintObject &object,
    const std::size_t layer_index,
    const std::vector<Reason> &refusals,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered
)
{
    const Layer &layer{*object.layers()[layer_index]};
    LayerResult result;

    std::vector<std::pair<const ExtrusionEntityCollection *, const LayerRegion *>> islands;
    for (const LayerRegion *layer_region : layer.regions())
        for (const ExtrusionEntity *entity : layer_region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)};
                island != nullptr && !island->empty())
                islands.emplace_back(island, layer_region);
    if (!refusals.empty()) {
        if (!islands.empty())
            result.reasons.insert(refusals.begin(), refusals.end());
        return result;
    }

    std::vector<WallSearch> searches;
    // The externals which head a wall with one visible side.
    std::unordered_set<const ExtrusionLoop *> heads;
    for (const auto &[island, layer_region] : islands) {
        searches.push_back(find_walls(*island, layer.height));
        for (const Wall &wall : searches.back().walls)
            if (!wall.two_externals)
                heads.insert(wall.loops.back());
    }

    // What the walls of each island ask of its order. In Half height the lines of a wall without a path are
    // printed in halves around its external; in the other modes such a wall is printed as it is.
    const ContinuousRoute menu{object.config().continuous_route.value};
    const bool halves_without_path{menu == ContinuousRoute::HalfHeight};
    std::vector<IslandWalls> walls_of(islands.size());
    // The routes of each island, by their index in result.routes.
    std::vector<std::vector<std::size_t>> routes_of(islands.size());
    const auto island_holding = [&islands](const ExtrusionLoop *loop) {
        const auto found{std::find_if(islands.begin(), islands.end(), [loop](const auto &island) {
            const ExtrusionEntitiesPtr &lines{island.first->entities};
            return std::find(lines.begin(), lines.end(), loop) != lines.end();
        })};
        return std::size_t(found - islands.begin());
    };
    const auto keep = [&](const std::vector<const ExtrusionLoop *> &loops) {
        for (const ExtrusionLoop *loop : loops)
            if (const std::size_t island{island_holding(loop)}; island < islands.size())
                walls_of[island].kept.push_back(loop);
    };
    // A wall that is not taken: counted, and kept as it is where the mode or the reason asks it.
    const auto refuse = [&](const WallIssue issue, const std::vector<const ExtrusionLoop *> &externals,
                            const std::vector<const ExtrusionLoop *> &chain) {
        const std::optional<Reason> reason{reason_of(issue, externals, layer)};
        if (reason)
            result.reasons.insert(*reason);
        if (!halves_without_path || reason == Reason::Overhang || reason == Reason::FuzzySkin)
            keep(chain);
    };
    const auto plan = [&](const Wall &wall, const std::size_t island, const bool report_no_path) {
        const auto &[collection, layer_region]{islands[island]};
        const std::size_t routes{result.routes.size()};
        const Outcome outcome{plan_wall(wall, *collection, layer, layer_region->region(), seam_placer,
            prefer_clockwise_movements, lowered, report_no_path, result)};
        if (outcome == Outcome::Routed)
            routes_of[island].push_back(routes);
        // STEP-46: in Half height + half loops a wall whose link fits nowhere is printed in halves too.
        else if (outcome == Outcome::Refused ||
            !(halves_without_path || (outcome == Outcome::NoFit && menu == ContinuousRoute::HalfHeightHalfLoops)))
            keep(wall.loops);
        return outcome;
    };
    const auto is_fuzzy = [&layer](const std::vector<const ExtrusionLoop *> &externals) {
        return reason_of(WallIssue::NotNested, externals, layer) == Reason::FuzzySkin;
    };

    // Thin walls first: their loops are not looked at again below.
    const WallSearch thin{find_thin_walls(object, layer_index, seam_placer)};
    std::unordered_set<const ExtrusionLoop *> thin_loops;
    for (std::size_t i = 0; i < thin.refused.size(); ++i) {
        const std::vector<const ExtrusionLoop *> &chain{thin.refused_chains[i]};
        // Thin only here: both sides are walls of their own all the way round, and are taken as such.
        if (thin.refused[i].second == WallIssue::NotNested && heads.count(chain.front()) != 0 &&
            heads.count(chain.back()) != 0)
            continue;
        // STEP-44: in Half height such a wall is taken from its two sides, if it has an internal loop to take.
        if (halves_without_path && thin.refused[i].second == WallIssue::NotNested &&
            !is_fuzzy({chain.front(), chain.back()}) &&
            std::any_of(chain.begin(), chain.end(),
                [](const ExtrusionLoop *loop) { return !loop->paths.front().role().is_external(); }))
            continue;
        thin_loops.insert(chain.begin(), chain.end());
        refuse(thin.refused[i].second, {chain.front(), chain.back()}, chain);
    }
    for (const Wall &wall : thin.walls) {
        // STEP-44: Half height takes a thin wall without a path from one side, below.
        bool taken{true};
        // One path cannot be in two islands.
        if (island_of(wall, layer)) {
            const std::size_t island{island_holding(wall.loops.back())};
            const Outcome outcome{plan(wall, island, !halves_without_path)};
            taken = !halves_without_path || outcome == Outcome::Routed || outcome == Outcome::Refused;
            // STEP-46: its second outer perimeter waits for the lowered moves of the halves.
            if (outcome == Outcome::NoFit && menu == ContinuousRoute::HalfHeightHalfLoops) {
                walls_of[island].hole_last.push_back(wall.loops.front());
                result.other_side = true;
            }
        } else if (halves_without_path) {
            taken = false;
        } else {
            result.reasons.insert(Reason::NotNested);
            keep(wall.loops);
        }
        if (taken)
            thin_loops.insert(wall.loops.begin(), wall.loops.end());
    }
    const auto is_thin = [&thin_loops](const ExtrusionLoop *loop) { return thin_loops.count(loop) != 0; };

    for (std::size_t i = 0; i < islands.size(); ++i) {
        const auto &[island, layer_region]{islands[i]};
        if (halves_without_path) {
            // STEP-44: a wall with two externals which is not one path is taken from its contour's side. The
            // other external waits until all lowered moves of the island are done.
            for (Wall &wall : searches[i].walls) {
                if (!wall.two_externals || std::any_of(wall.loops.begin(), wall.loops.end(), is_thin) ||
                    is_fuzzy({wall.loops.front(), wall.loops.back()}) ||
                    wall_refusal(wall, layer, layer_region->region()))
                    continue;
                walls_of[i].hole_last.push_back(wall.loops.front());
                result.other_side = true;
                wall.loops.erase(wall.loops.begin());
                wall.two_externals = false;
                wall.all_round = wall.loops.size();
            }
            // STEP-42.
            const Shape shape{shape_of(object.config())};
            extend_at_seam(
                searches[i], *island, layer.height,
                [&, region{&layer_region->region()}](const ExtrusionLoop &external) {
                    return seam_start(layer, *region, external, seam_placer, prefer_clockwise_movements);
                },
                shape.link, shape.ramp, thin_loops);
        }
        std::vector<const ExtrusionLoop *> alone;
        for (std::size_t k = 0; k < searches[i].refused.size(); ++k) {
            const auto &[loop, issue]{searches[i].refused[k]};
            if (!is_thin(loop)) {
                refuse(issue, {loop}, searches[i].refused_chains[k]);
                if (issue == WallIssue::SingleLoop)
                    alone.push_back(loop);
            }
        }
        // The warning only: single externals which are in fact a wall of two with gap fill between them.
        if (gap_fill_between(alone, fills_of(layer, *island).entities))
            result.reasons.insert(Reason::TwoExternalsOnly);
        for (const Wall &wall : searches[i].walls) {
            if (std::any_of(wall.loops.begin(), wall.loops.end(), is_thin))
                continue;
            // Two externals which the wall walk of the seam does not join: it is not a thin wall, and
            // no wall with one visible side either.
            if (!wall.two_externals) {
                plan(wall, i, true);
                continue;
            }
            // Half height: what refuses the wall by itself, an overhang above all, is what is said, and the wall
            // is kept as it is.
            if (const std::optional<Reason> reason{halves_without_path ?
                    wall_refusal(wall, layer, layer_region->region()) : std::nullopt}) {
                result.reasons.insert(*reason);
                keep(wall.loops);
            } else {
                refuse(WallIssue::NotNested, {wall.loops.front(), wall.loops.back()}, wall.loops);
            }
        }
    }
    std::vector<bool> given_up(result.routes.size(), false);
    if (lowered != nullptr && prints_half_heights(menu)) {
        std::vector<OrderedIsland> ordered;
        for (std::size_t i = 0; i < islands.size(); ++i)
            ordered.push_back({islands[i].first, &islands[i].second->region(), &walls_of[i], &routes_of[i]});
        order_layer(ordered, layer, *lowered, given_up, result);
    }
    count_routes(given_up, result);
    // The inner perimeters left out of a route are then those of the separate lines, which have their warning.
    if (result.separate)
        result.reasons.erase(Reason::OuterOnly);
    return result;
}

} // namespace

void Planner::init(
    const Print &print,
    const Seams::Placer &seam_placer,
    const PrintConfig &config,
    const std::function<void()> &throw_if_canceled
)
{
    m_routes.clear();
    m_table.clear();
    m_orders.clear();
    m_halves.clear();
    m_unscarfed.clear();
    m_route_layers.clear();
    m_slowed.clear();
    m_reports.clear();
    if (config.spiral_vase.value)
        return;

    // The finished material is collected once for all objects, and only if a route lowers the nozzle.
    std::optional<LoweredChecks> lowered;
    if (std::any_of(print.objects().begin(), print.objects().end(), [](const PrintObject *object) {
            return prints_half_heights(object->config().continuous_route.value);
        })) {
        const auto &gcodes{print.model().custom_gcode_per_print_z().gcodes};
        const bool switches{std::any_of(gcodes.begin(), gcodes.end(),
            [](const CustomGCode::Item &item) { return item.type == CustomGCode::ToolChange; })};
        lowered.emplace(LoweredChecks{config, FinishedMaterial{print}, switches, unjoined_lines});
    }

    for (const PrintObject *object : print.objects()) {
        const PrintObjectConfig &object_config{object->config()};
        if (object_config.continuous_route.value == ContinuousRoute::Off)
            continue;
        const std::vector<Reason> refusals{object_refusals(*object)};

        // D14: the first layer, which on a raft is the first one above it, is left alone.
        const auto layers{object->layers()};
        if (layers.size() < 2)
            continue;
        std::vector<LayerResult> results(layers.size());
        tbb::parallel_for(tbb::blocked_range<std::size_t>(1, layers.size()),
            [&](const tbb::blocked_range<std::size_t> &range) {
                for (std::size_t i = range.begin(); i < range.end(); ++i) {
                    throw_if_canceled();
                    results[i] = plan_layer(*object, i, refusals, seam_placer,
                        config.prefer_clockwise_movements.value, lowered ? &*lowered : nullptr);
                }
            });

        Report &report{m_reports[object]};
        for (std::size_t i = 1; i < results.size(); ++i) {
            // The lengths of the warning are those of the first layer without room.
            if (results[i].reasons.count(Reason::NoRoom) > 0 && report.normal.count(Reason::NoRoom) == 0)
                report.no_room = results[i].no_room;
            report.no_room_thin = report.no_room_thin || results[i].no_room_thin;
            report.no_room_ramp = report.no_room_ramp || results[i].no_room_ramp;
            if (results[i].too_close.materials != 0) {
                if (report.too_close_layers++ == 0)
                    report.too_close_z = layers[i]->print_z;
                report.too_close.add(results[i].too_close);
                report.too_close_above_half = report.too_close_above_half ||
                    results[i].too_close.above > layers[i]->height / 2. + EPSILON;
            }
            for (const Reason reason : results[i].reasons)
                ++report.normal.try_emplace(reason, 0, layers[i]->print_z).first->second.first;
            if (results[i].lined_up)
                ++report.lined_up_layers;
            if (results[i].strict_unmet)
                ++report.strict_unmet_layers;
            if (results[i].hole_join)
                ++report.hole_join_layers;
            if (!results[i].routes.empty())
                ++report.routed_layers;
            if (results[i].separate && report.separate_layers++ == 0)
                report.separate_z = layers[i]->print_z;
            if (results[i].other_side && report.other_side_layers++ == 0)
                report.other_side_z = layers[i]->print_z;
            if (results[i].touching) {
                if (report.touching_layers++ == 0)
                    report.touching_z = layers[i]->print_z;
                report.touching_at.push_back(i);
            }
            const auto count_moved = [&](Report::MovedSteps &steps, const double mm) {
                if (mm > 0.) {
                    if (steps.layers++ == 0)
                        steps.z = layers[i]->print_z;
                    steps.mm = std::max(steps.mm, mm);
                }
            };
            count_moved(report.moved_inner, results[i].moved.inner);
            count_moved(report.moved_seam, results[i].moved.seam);
            count_moved(report.moved_hole, results[i].moved.hole);
            if (results[i].painted && report.painted_layers++ == 0)
                report.painted_z = layers[i]->print_z;
            m_halves.insert(results[i].halved.begin(), results[i].halved.end());
            m_unscarfed.insert(results[i].unscarfed.begin(), results[i].unscarfed.end());
            for (auto &[islands, order] : results[i].orders) {
                const auto shared{std::make_shared<const std::vector<PrintedLine>>(std::move(order))};
                for (const ExtrusionEntityCollection *island : islands)
                    m_orders.emplace(island, shared);
            }
            std::move(results[i].routes.begin(), results[i].routes.end(), std::back_inserter(m_routes));
            m_route_layers.resize(m_routes.size(), {object, i});
        }
    }

    if (change_route_for_test)
        for (Route &route : m_routes)
            change_route_for_test(route);

    for (std::size_t i = 0; i < m_routes.size(); ++i)
        for (const ExtrusionLoop *member : m_routes[i].members)
            m_table.emplace(member, i);
}

const Route *Planner::find(const ExtrusionEntity *entity) const
{
    const auto found{m_table.find(entity)};
    return found == m_table.end() ? nullptr : &m_routes[found->second];
}

const std::vector<PrintedLine> *Planner::order_of(const ExtrusionEntityCollection *island) const
{
    const auto found{m_orders.find(island)};
    return found == m_orders.end() ? nullptr : found->second.get();
}

void Planner::count_slowed(const ExtrusionEntity *entity) const
{
    const auto found{m_table.find(entity)};
    if (found == m_table.end())
        return;
    const std::pair<const PrintObject *, std::size_t> &layer{m_route_layers[found->second]};
    const std::lock_guard<std::mutex> lock{m_mutex};
    if (m_slowed.insert(layer).second)
        ++m_reports.at(layer.first).slowed_layers;
}

} // namespace Slic3r::GCode::Routes

#include "RoutePlanner.hpp"

#include <algorithm>
#include <deque>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include <boost/log/trivial.hpp>
#include <boost/variant.hpp>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/JoinedPath/JoinShape.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteJoin.hpp"
#include "libslic3r/GCode/RouteMaterial.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RoutePickup.hpp"
#include "libslic3r/GCode/RouteProtection.hpp"
#include "libslic3r/GCode/RouteSteps.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/SeamBelow.hpp"
#include "libslic3r/GCode/TemperatureSettings.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// ---- The join at the infill start (RouteJoin) ----

// Places which are tried for the join of one wall, at most.
constexpr std::size_t JoinTries{3};
// The seam is moved once more where the path's tip is further than this from where it is meant to be, mm.
constexpr double JoinAim{0.5};

// One of the places for the join of a wall.
struct JoinTry
{
    Vec2d seam;   // the new seam, a point of the external
    double moved; // signed way from the seam of the setting, mm
    // Of the island's infill; none on a layer without infill.
    std::optional<ExtrusionOrder::InfillStart> start;
    Vec2d target; // where the path is to end, at the start of the infill, or, without one, to begin
    bool beside;  // the start of the infill is beside the wall
};

// The join of one island, as the paths are planned with it.
struct WallJoin
{
    const ExtrusionEntityCollection *lines; // the island's
    const ExtrusionLoop *external;          // of the join wall
    ContinuousRoute route;
    std::vector<JoinTry> tries; // the best first; none: the seam stays
    // STEP-07: where the nozzle arrives, if nothing else of the island is printed before this wall.
    std::optional<Vec2d> arrival{};
    // What the island prints before the path of this wall, as the join was chosen: the externals of these walls.
    std::vector<const ExtrusionLoop *> after{};
    bool last{false}; // the path is the island's last line, as the infill follows it
    bool first{false}; // the path is to be printed first of the island's, as it starts at the nozzle
    // An island without infill, where a join is there to save travel through the island: it picks which path is
    // printed first and starts it short, and moves a seam only where the wall asks for it. `from` is where the
    // nozzle comes from to it, if that is known.
    bool bare{false};
    std::optional<Vec2d> from{};
    // Of a hole set which waits for the infill: the path is to end at the stop, which is also where the nozzle
    // arrives. It is no join of the island's order and is told apart from it.
    bool visit{false};
    // mm: the search for its place stops when the tip is this close to where it is meant to be.
    double aim{JoinAim};
    double min_gain{JoinGain}; // as JoinWall::min_gain
    // 'Join layers' of Arachne 3D: the path of this wall is the first of its layer and climbs from where the nozzle
    // comes from, mm in the object. With this alone no seam moves and no order changes.
    std::optional<Vec2d> climb{};
};

// Why an island has no join.
struct NoJoin
{
    ContinuousRoute route;
    double beyond{0.}; // the seam move limit refused every place: the least move which one would need, mm
    bool painted{false};
    bool blocked{false}; // every place is one painted as no place for a seam
    bool apart{false};   // the infill does not follow the path of any wall which may join
    // On a layer without infill a wall asks for its seam where the nozzle arrives, and that place is not known.
    std::optional<ArrivalUnknown> unknown{};
};

// An outer line whose seam is not held, and why; of the seam move limit with the way which one would need, mm.
struct HoldFailed
{
    const ExtrusionLoop *line;
    ContinuousRoute route;
    HoldFailure cause;
    double mm;
};

struct LayerJoins
{
    std::vector<WallJoin> walls;
    std::vector<NoJoin> none;
    // Where the nozzle comes from to this layer, and, while that is not known, why.
    std::optional<Vec2d> position{};
    ArrivalUnknown unknown{ArrivalUnknown::Before};
    // The seams which are held on this layer, without infill in their islands, and those which are not.
    HeldSeams held{};
    std::vector<HoldFailed> failed{};
    // Where a climb is asked of the layer and the choice already tells why there is none.
    std::optional<ClimbOutcome> climb{};
};

// A hole set which may wait on a layer, and the walls of islands which have such sets.
struct HoleCandidate
{
    HoleWalls::WallSet set;
    double width{}; // the widest of its paths, mm
};
struct HoleIsland
{
    const LayerIsland *island;
    const LayerRegion *holder;
    const ExtrusionEntityCollection *lines;
    std::vector<HoleCandidate> sets;
};
using HoleSplit = std::vector<HoleIsland>;

// The wall of a hole set as it was planned, so that its path can be aimed at a stop.
struct HoleRecord
{
    const ExtrusionLoop *external;
    LoopLine line; // of the external
    ContinuousRoute route{};
};

// What the plan of a layer without joins tells of a wall of Half height whose setting asks for one.
struct WallRecord
{
    const ExtrusionLoop *external;
    JoinWall wall; // as the choice needs it; its arrival is set when the layers are gone through
    ContinuousRoute route;
    double limit;   // of the move of its seam
    double seam;    // where its path has it, arc on the external, mm
    bool painted;   // a painted seam stays
    bool thin;      // with two visible sides
    bool all_lines; // the wall is all the lines of its island
    bool arrives;   // on a layer without infill its seam goes where the nozzle arrives
    // Its setting asks for the join at the infill start, so its seam may move. Else it is recorded for a climb alone.
    bool joins{true};
};

// What plan_wall() notes of a route; it counts once the route is kept.
struct RouteNotes
{
    bool lined_up{}, strict_unmet{}, hole_join{}, outer_only{}, overhang{};
    Beyond beyond{}; // of the lines left out of it for their limit
    InternalSeamOffsetHoles holes{isohAlternate}; // of its layer
    // Of the path which joins: the way of its seam from where the setting puts it, mm, whether its infill start
    // is beside no wall, and where the infill is to start.
    std::optional<double> join_moved{};
    bool join_far{};
    std::optional<ExtrusionOrder::InfillStart> join_start{};
    bool join_first{}; // the path is to be printed first
    bool join_arrived{}; // its seam is where the nozzle arrives, on a layer without infill
    const ExtrusionEntityCollection *island{}; // of the wall
    // The thin wall order 'crossing': how far the joint of a path in it reaches behind the seam, mm, or why a wall
    // which asks for it keeps the hole last; the length a line needed for it, mm, and the least joint flow, %.
    std::optional<double> crossing_reach{};
    std::optional<CrossingUnfit> hole_last{};
    double crossing_needs{}, joint_flow{};
    // Of a path whose seam is held: the way of its seam from where the setting puts it and from the held place, mm;
    // of one which was to be held: why it is not.
    std::optional<double> held{};
    double held_off{};
    std::optional<HoldFailure> hold_failed{};
    double hold_needed{}; // of the seam move limit, mm
};

// What one layer adds to the report of its object, of the islands which take one route.
struct Findings
{
    std::set<Reason> reasons;
    bool routed{};   // a wall has a route
    bool lined_up{}; // a route is kept although all its joints line up (STEP-17)
    bool strict_unmet{}; // a route is kept although Strict is not met
    bool hole_join{};    // a route of Half height joins the hole at the seam, another place being asked for
    // As Report::crossing_layers and the following.
    bool crossing{};
    std::set<CrossingUnfit> hole_last;
    double crossing_needs{}, joint_flow{};
    std::optional<double> crossing_hole_join;
    TooClose too_close; // what stands too close for the lowered nozzle of a route
    std::optional<NoRoomWall> no_room; // as in Report
    std::optional<InternalSeamOffsetHoles> no_room_holes, strict_holes; // as in Report
    bool no_room_thin{};
    bool no_room_ramp{};
    // Of both Half heights: whether any inner perimeter is in no path (STEP-41).
    bool separate{};
    bool other_side{}; // as Report::other_side_layers
    bool touching{};   // as Report::touching_layers
    // STEP-46: what was moved on the layer, and whether a painted seam stopped a path.
    Moved moved;
    bool painted{};
    Beyond beyond; // as Report::beyond_seam, beyond_hidden and beyond_at_paint
    // The join at the infill start, as Report::join_moved and the following.
    std::optional<double> join_moved, join_beyond, join_arrived;
    bool join_arrival{}; // as Report::join_arrival
    std::set<ArrivalUnknown> join_unknown; // as Report::join_unknown
    std::optional<double> held; // as Report::held
    double held_off{};          // as Report::held_off
    std::map<HoldFailure, double> hold_failed; // as Report::hold_failed
    bool join_painted{}, join_blocked{}, join_unfit{}, join_far{}, join_apart{};
    std::size_t join_short{}, join_clamped{};
    bool covered{};  // as Report::covered_layers
    bool other_extruder{}; // as Report::other_extruder_layers
    bool overhang{};       // as Report::overhang_layers
    // Of STEP-55: small loops which were to be joined and were not, and those which were.
    std::map<LoopIssue, std::size_t> unjoined;
    std::size_t joined_loops{};
};

// The path of a route before it is put into elements: small loops can still be cut into it (STEP-54).
struct Draft
{
    std::vector<Sample> samples;
    std::vector<LoopLine> lines; // those of build(), the members of the route
    // Where no small loop is picked up: on the joint of the crossing order. Empty: nowhere.
    std::function<bool(const Vec2d &)> closed{};
    double thread_flow{MinFlowFraction}; // Tuning, of the wall of the path
    // Of a chain of layer changes inside a thin wall: where the path can be cut (Built), which the pick-ups of small
    // loops keep, and the shape of the wall.
    std::optional<std::size_t> start_to{}, head_to{}, end_from{};
    Shape shape{};
    std::vector<std::size_t *> marks()
    {
        std::vector<std::size_t *> result;
        for (std::optional<std::size_t> *mark : {&start_to, &head_to, &end_from})
            if (*mark)
                result.push_back(&**mark);
        return result;
    }
};

// Of a chain of layer changes inside a thin wall: why a layer does not start where the one below ends.
ClimbOutcome stopped(const JoinedPath::Reason why, const std::optional<CrossingUnfit> unfit = {})
{
    ClimbOutcome result{why};
    result.inside = true;
    result.unfit = unfit;
    return result;
}

// The same, of a wall whose path is not in the crossing order.
ClimbOutcome no_crossing(const CrossingUnfit unfit)
{
    switch (unfit) {
    case CrossingUnfit::Blocked: return stopped(JoinedPath::Reason::PaintedSeam);
    case CrossingUnfit::ShortHole: return stopped(JoinedPath::Reason::ShortLoop);
    default: return stopped(JoinedPath::Reason::NoLowStart, unfit);
    }
}

// What one layer adds to the table and to the reports of its object.
struct LayerResult
{
    std::vector<Route> routes;
    std::vector<Draft> drafts;     // of each of them
    std::vector<RouteNotes> notes; // of each of them
    // Of both Half heights: the orders in which lines are printed (STEP-41), each with the islands which share
    // it, and the lines in halves.
    std::vector<std::pair<std::vector<const ExtrusionEntityCollection *>, std::vector<PrintedLine>>> orders;
    std::vector<const ExtrusionEntity *> halved;
    std::vector<const ExtrusionEntity *> once;      // of these orders: printed once, after the paths
    std::vector<const ExtrusionEntity *> unscarfed; // as Planner::takes_no_scarf(), besides those in halves
    // Where the infill of these islands is to start, by their perimeters.
    std::vector<std::pair<const ExtrusionEntityCollection *, ExtrusionOrder::InfillStart>> starts;
    std::map<ContinuousRoute, Findings> findings; // by the route of the islands
    // 'Join layers' of Arachne 3D: what is asked of this layer, what became of it, and, on the second layer, where
    // the walls and infill of the first one end, which no plan of routes tells.
    bool ask{false};
    std::optional<ClimbOutcome> climb{};
    std::optional<Vec2d> below_end{};
    // Of a chain of layer changes inside a thin wall: why plan_wall() did not put a seam where it was held only for
    // the change (HeldSeam::only_joined).
    std::optional<ClimbOutcome> inside_refused{};
    // For the choice of the joins, of a plan without them: whether it is recorded, the walls which ask for one, and
    // the carriers of the paths after which no path of their island runs beside them with the nozzle lowered.
    bool recording{false};
    std::vector<WallRecord> records;
    std::unordered_set<const ExtrusionEntity *> may_come_last, may_come_first;
    // Where lines which are printed before the first path of an order end, by the carrier of that path.
    std::unordered_map<const ExtrusionEntity *, Vec2d> lines_end;
    // And where the line printed right after a path begins, where that is not a path.
    std::unordered_map<const ExtrusionEntity *, Vec2d> lines_next;
    // Of hole sets which wait: their outer lines, their walls (of a recording plan), and the lines of each set taken
    // out of the order of its island. An order which islands share keeps its lines; those islands are `shared`.
    std::unordered_set<const ExtrusionLoop *> hole_externals;
    std::vector<HoleRecord> hole_records;
    std::map<const ExtrusionEntityCollection *, std::vector<std::vector<PrintedLine>>> taken;
    std::set<const ExtrusionEntityCollection *> shared;
    // Outer lines which are printed on their own with a held seam, and where they start.
    std::unordered_map<const ExtrusionEntity *, Point> held_starts;
    // Externals of sets whose path may not end at their stop, and why.
    std::unordered_map<const ExtrusionLoop *, HoleWalls::Outcome> visit_refused;
    // The sets which wait, with their stops, by the walls of their island.
    std::vector<std::pair<const ExtrusionEntityCollection *, std::vector<HoleVisit>>> visits;
};

void add_beyond(Beyond &to, const Beyond &beyond)
{
    to.seam = std::max(to.seam, beyond.seam);
    to.hidden = std::max(to.hidden, beyond.hidden);
    to.at_paint = std::max(to.at_paint, beyond.at_paint);
}

// Puts the path of a route into elements.
void finish(Route &route, const Draft &draft, const double layer_height)
{
    route.path = to_smooth_path(draft.samples, draft.lines, layer_height, &route.limits, draft.thread_flow);
    route.max_mm3_per_mm = 0.;
    for (const GCode::SmoothPathElement &element : route.path) {
        float flow{0.f};
        for (std::size_t i = 1; i < element.path.size(); ++i)
            flow = std::max(flow, element.path[i].e_fraction);
        route.max_mm3_per_mm = std::max(route.max_mm3_per_mm, element.path_attributes.mm3_per_mm * flow);
    }
}

Shape shape_of(const WallChoice &choice)
{
    return {choice.link, choice.link * choice.overlap_percent / 100., choice.ramp, choice.taper_percent / 100.,
        choice.steepness, true, choice.tuning};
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

// The advice speaks of 'Same as outer' alone: once noted it stays.
void note_holes(std::optional<InternalSeamOffsetHoles> &noted, const std::optional<InternalSeamOffsetHoles> holes)
{
    if (holes && noted != isohSame)
        noted = holes;
}

// What the warning says of a wall whose plan has no room.
void add_no_room(
    Request request, const ContinuousRoute menu, const Seams::Offset::Settings &offset, Findings &result
)
{
    result.no_room_thin = result.no_room_thin || request.thin.has_value();
    if (request.thin)
        note_holes(result.no_room_holes, offset.holes);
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
bool rotating_asks_elsewhere(Request request, const PrintObjectConfig &config, const std::optional<double> reach)
{
    if (!request.thin || request.thin->painted || config.seam_position.value != spRotating ||
        config.seam_rotation_hole_offset.value != srhoOpposite ||
        Seams::Offset::Settings::from_config(config).enabled)
        return false;
    request.thin->holes = HoleSeam::Opposite;
    return hole_join_asked_elsewhere(request, reach);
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
        seam_placer.painted_seam(&layer, &region, external, flipped).has_value(),
        seam_placer.blocked_places(&layer, external)};
}

// Where a line which is printed on its own begins, or where the nozzle is after it: a loop does both at its seam. A
// line whose seam is held from the layer below starts elsewhere (Planner::held_start()); as this only weighs travels,
// for both plans alike, the place of the seam setting is kept here.
Vec2d tip_of_line(const ExtrusionEntity &line, const bool at_start, const Layer &layer, const PrintRegion &region,
    const Seams::Placer &seam_placer, const bool prefer_clockwise_movements)
{
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&line)})
        return seam_start(layer, region, *loop, seam_placer, prefer_clockwise_movements).point;
    return unscaled(at_start ? line.first_point() : line.last_point());
}

// With the nearest seam the places of the lines which are printed on their own are those nearest to the nozzle,
// which only the export knows: nothing is chosen by them.
bool lines_placed_at_export(const Layer &layer)
{
    return layer.object()->config().seam_position.value == spNearest;
}

// What refuses a wall, asked of the loops which follow each other all the way round. In Half height that can be the
// outer line alone: where that one is refused it is asked with the line beside it at the seam, as a line which hangs
// out has to have one to hang from (STEP-13).
std::optional<Reason> all_round_refusal(const Wall &wall, const Layer &layer, const WallChoice &choice)
{
    const auto of_outermost = [&](const std::size_t count) {
        Wall outermost{wall};
        outermost.loops.erase(outermost.loops.begin(), outermost.loops.end() - count);
        return wall_refusal(outermost, layer, choice);
    };
    std::optional<Reason> reason{of_outermost(wall.all_round)};
    if (reason && wall.all_round == 1 && wall.loops.size() > 1)
        reason = of_outermost(2);
    return reason;
}

// STEP-44: a loop which is beside its neighbour where the path steps only is not joined if it brings a refusal of
// its own; what is further in goes with it.
void drop_refused(Wall &wall, const Layer &layer, const WallChoice &choice)
{
    for (std::size_t members = wall.all_round + 1; members <= wall.loops.size(); ++members) {
        Wall longer{wall};
        longer.loops.erase(longer.loops.begin(), longer.loops.end() - members);
        if (wall_refusal(longer, layer, choice)) {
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
    // 'Join layers' of Arachne 3D: which layers may climb.
    ClimbAsks climbs{};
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

// The margin of the same nozzle, taken the same way.
double margin_of(const PrintRegion &region, const LoweredChecks &checks)
{
    const std::vector<double> &margins{checks.config.nozzle_flat_margin.values};
    if (checks.switches_extruders && !margins.empty())
        return *std::max_element(margins.begin(), margins.end());
    return checks.config.nozzle_flat_margin.get_at(std::max(region.config().perimeter_extruder.value, 1) - 1);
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

// An island of perimeters which takes a route (STEP-49).
struct Island
{
    const ExtrusionEntityCollection *lines;
    const LayerRegion *holder; // the region which holds them
    WallChoice choice;
};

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

// An island on its way into an order: one of both Half heights, or anything else of the layer which has to wait for
// the lowered moves of such a one.
struct OrderedIsland
{
    const ExtrusionEntityCollection *lines; // nullptr: an area without perimeters
    const LayerRegion *holder;
    ContinuousRoute route;
    IslandFills fills;
    // Of an island which is printed in halves around its paths. nullptr: nothing of it is lowered, and its lines
    // are printed as they are.
    const IslandWalls *walls{nullptr};
    const std::vector<std::size_t> *routes{nullptr}; // indices in LayerResult::routes
    // The inner perimeters in no path which may be printed on their own.
    std::vector<const ExtrusionEntity *> separate{};
    std::vector<LoweredSegment> lowered{}; // what may be printed below the layer
    std::vector<FinishedLine> finished{};  // all its lines and fills, as they stand in the end
    Eigen::AlignedBox2d lowered_box{}, finished_box{};
    double longest_overhang{MaxOverhangLength}; // Tuning::max_overhang_length of its walls

    bool is_lowered() const { return walls != nullptr; }
};

// A line as it stands when it is finished.
void add_finished(std::vector<FinishedLine> &finished, const ExtrusionEntity &line, const double print_z)
{
    for (const ExtrusionPath *path : paths_of(line))
        for (std::size_t i = 1; i < path->polyline.size(); ++i)
            finished.push_back({unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]),
                path->width(), print_z});
}

// As add_finished(), of a fill, which can be a collection.
void add_finished_fill(std::vector<FinishedLine> &finished, const ExtrusionEntity &fill, const double print_z)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&fill)}) {
        for (const ExtrusionEntity *entity : collection->entities)
            if (entity != nullptr)
                add_finished_fill(finished, *entity, print_z);
    } else {
        add_finished(finished, fill, print_z);
    }
}

// What may be lowered in this island and where its lines are, to see which islands come close to each other.
void measure(OrderedIsland &island, const double print_z, const std::vector<Route> &routes)
{
    if (island.is_lowered())
        for (const std::size_t index : *island.routes)
            for (const LoweredSegment &segment : lowered_segments(routes[index].path, print_z))
                island.lowered.push_back(segment);
    for (const ExtrusionEntity *line : island.separate)
        add_lower_half(island.lowered, *line, print_z);
    if (island.lines != nullptr)
        for (const ExtrusionEntity *line : island.lines->entities)
            add_finished(island.finished, *line, print_z);
    for (const ExtrusionEntity *fill : island.fills.entities)
        add_finished_fill(island.finished, *fill, print_z);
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
bool runs_beside(const OrderedIsland &lowered, const OrderedIsland &finished, const double flat, const double margin)
{
    if (lowered.lowered.empty() || finished.finished.empty())
        return false;
    // No bead is wider than the flat of the nozzle and 1 mm.
    const double reach{clearance(flat, flat + 1., margin)};
    const Eigen::AlignedBox2d near{(lowered.lowered_box.min().array() - reach).matrix(),
        (lowered.lowered_box.max().array() + reach).matrix()};
    return near.intersects(finished.finished_box) &&
        too_close(lowered.lowered, finished.finished, flat, margin).materials != 0;
}

// The one extruder which prints everything of an island, 1-based; 0: several do, or it is not certain.
int extruder_of(const OrderedIsland &island, const PrintConfig &config)
{
    if (config.nozzle_diameter.size() < 2)
        return 1;
    std::optional<int> result;
    const auto add = [&result](const int extruder) { result = !result || *result == extruder ? extruder : 0; };
    if (island.lines != nullptr)
        add(island.holder->region().config().perimeter_extruder.value);
    for (const PrintRegionConfig *of_fill : island.fills.regions) {
        add(of_fill->infill_extruder.value);
        add(of_fill->solid_infill_extruder.value);
    }
    return result.value_or(0);
}

// The nozzle does not run low beside the finished lines of another area of the layer. Two areas of one extruder
// share an order for that (grouped()). Of two extruders it cannot be told which area is finished first: the one
// whose nozzle would come too close is printed as usual then. Its routes are marked in `given_up`.
void leave_other_extruders(
    std::vector<OrderedIsland> &islands, const LoweredChecks &checks, std::vector<bool> &given_up, LayerResult &result
)
{
    std::vector<int> extruders;
    for (const OrderedIsland &island : islands)
        extruders.push_back(extruder_of(island, checks.config));
    for (std::size_t a = 0; a < islands.size(); ++a) {
        OrderedIsland &island{islands[a]};
        if (!island.is_lowered())
            continue;
        const double flat{flat_of(island.holder->region(), checks)};
        const double margin{margin_of(island.holder->region(), checks)};
        for (std::size_t b = 0; b < islands.size(); ++b) {
            if (a == b || (extruders[a] != 0 && extruders[a] == extruders[b]) ||
                !runs_beside(island, islands[b], flat, margin))
                continue;
            for (const std::size_t route : *island.routes)
                given_up[route] = true;
            Findings &findings{result.findings[island.route]};
            findings.other_extruder = true;
            island.walls = nullptr;
            island.routes = nullptr;
            island.separate.clear();
            island.lowered.clear();
            break;
        }
    }
}

// The islands of a layer in groups: two which come close to each other where one of them is lowered are printed
// in one order, as whichever of them came second would run beside the finished first. After
// leave_other_extruders() such two have the same extruder.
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
    const auto beside = [&](const OrderedIsland &lowered, const OrderedIsland &other) {
        return lowered.is_lowered() && runs_beside(lowered, other, flat_of(lowered.holder->region(), checks),
            margin_of(lowered.holder->region(), checks));
    };
    for (std::size_t a = 0; a < islands.size(); ++a)
        for (std::size_t b = a + 1; b < islands.size(); ++b)
            if (root(a) != root(b) && (beside(islands[a], islands[b]) || beside(islands[b], islands[a])))
                first[std::max(root(a), root(b))] = std::min(root(a), root(b));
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
// `beside[a][b]`: the lowered moves of path b run beside path a, finished.
PathChoice choose_among(
    const std::vector<std::size_t> &of_group, const std::vector<Route> &routes, const double print_z, const double flat,
    const double margin, std::vector<std::vector<bool>> &beside
)
{
    const std::size_t count{of_group.size()};
    std::vector<double> lengths(count, 0.);
    beside.assign(count, std::vector<bool>(count, false));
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
            beside[a][b] = a != b && too_close(lowered, finished[a], flat, margin).materials != 0;
    }
    return choose_paths(lengths, beside, rank);
}

// ---- STEP-54: small loops which a path takes along ----

// A small loop which its setting wants joined to a path.
struct SmallLoop
{
    const ExtrusionLoop *loop;
    PickupShape shape;
    ContinuousRoute route; // of its island
    double longest_overhang; // Tuning::max_overhang_length of its island
};

// The small loops of an island which are to be joined. Those which cannot be, whatever the path is, are counted.
// `kept`: the lines of the walls which are printed as they are, with which their small loops go.
std::vector<SmallLoop> small_loops_to_join(
    const Layer &layer,
    const ExtrusionEntityCollection &island,
    const LayerRegion &holder,
    const ContinuousRoute route,
    const double longest_overhang,
    const std::vector<const ExtrusionEntity *> &kept,
    LayerResult &result
)
{
    // Nothing is looked at where no region asks for it.
    const auto regions{layer.regions()};
    if (std::none_of(regions.begin(), regions.end(), [](const LayerRegion *region) {
            return joins_small_loops(region->region().config().continuous_route_small_loops.value);
        }))
        return {};
    std::vector<const ExtrusionEntity *> routed;
    for (const Route &of_layer : result.routes)
        routed.insert(routed.end(), of_layer.members.begin(), of_layer.members.end());
    const auto holds = [](const std::vector<const ExtrusionEntity *> &lines, const ExtrusionEntity *line) {
        return std::find(lines.begin(), lines.end(), line) != lines.end();
    };
    const std::vector<const ExtrusionEntity *> free{lines_to_halve(island, layer.height, routed, kept)};

    std::vector<SmallLoop> loops;
    for (const ExtrusionEntity *line : island.entities) {
        const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
        if (loop == nullptr || holds(routed, line) || holds(kept, line) || is_outer_line(*line) || !is_filler(*line) ||
            std::any_of(loop->paths.begin(), loop->paths.end(), [](const ExtrusionPath &path) {
                return !path.role().is_perimeter() || path.role().is_external_perimeter() || path.size() < 2;
            }))
            continue;
        PickupShape shape{PickupShape::UTurn};
        switch (small_loops_of(layer, holder, *line)) {
        case RouteSmallLoops::UTurn: break;
        case RouteSmallLoops::Crossing: shape = PickupShape::Crossing; break;
        case RouteSmallLoops::CrossingHalf: shape = PickupShape::CrossingHalf; break;
        case RouteSmallLoops::After:
        case RouteSmallLoops::Halves: continue;
        }
        std::map<LoopIssue, std::size_t> &unjoined{result.findings[route].unjoined};
        const bool plain{std::all_of(loop->paths.begin(), loop->paths.end(), [&layer](const ExtrusionPath &path) {
            return !path.role().is_bridge() && !path.attributes().pass_index.has_value() &&
                std::abs(path.height() - layer.height) <= EPSILON;
        })};
        if (!plain)
            ++unjoined[LoopIssue::Overhang];
        else if (!holds(free, line))
            ++unjoined[LoopIssue::NotBeside]; // only beside a wall which is printed as it is
        else
            loops.push_back({loop, shape, route, longest_overhang});
    }
    return loops;
}

// Joins these small loops to one of the paths of `routes`, by their index in `result`. One which is near two paths is
// not joined: the second path would run low beside the finished loop, or in the first one beside the other path.
// `flat`, `margin`: those of the nozzle where the paths are lowered.
void join_small_loops(
    const std::vector<SmallLoop> &loops,
    const std::vector<std::size_t> &routes,
    const std::vector<bool> &given_up,
    const Layer &layer,
    const std::optional<double> flat,
    const double margin,
    LayerResult &result
)
{
    if (loops.empty())
        return;
    std::vector<std::vector<const ExtrusionEntity *>> members(result.routes.size()), inner(result.routes.size());
    for (std::size_t i = 0; i < result.routes.size(); ++i)
        if (!given_up[i])
            for (const ExtrusionLoop *member : result.routes[i].members) {
                members[i].push_back(member);
                if (!is_outer_line(*member))
                    inner[i].push_back(member);
            }
    // Whether the small loop and a path would come too close to each other, whichever of the two is finished first.
    const auto rub = [&](const ExtrusionLoop &loop, const std::size_t other) {
        std::vector<LoweredSegment> lowered;
        add_lower_half(lowered, loop, layer.print_z);
        std::vector<FinishedLine> of_loop, of_other;
        add_finished(of_loop, loop, layer.print_z);
        for (const ExtrusionEntity *member : members[other])
            add_finished(of_other, *member, layer.print_z);
        return too_close(lowered, of_other, *flat, margin).materials != 0 ||
            too_close(lowered_segments(result.routes[other].path, layer.print_z), of_loop, *flat, margin).materials !=
                0;
    };
    // The same for two small loops, of which each is taken along by a lowered path.
    const auto loops_rub = [&](const ExtrusionLoop &a, const ExtrusionLoop &b) {
        std::vector<LoweredSegment> lowered_a, lowered_b;
        add_lower_half(lowered_a, a, layer.print_z);
        add_lower_half(lowered_b, b, layer.print_z);
        std::vector<FinishedLine> finished_a, finished_b;
        add_finished(finished_a, a, layer.print_z);
        add_finished(finished_b, b, layer.print_z);
        return too_close(lowered_a, finished_b, *flat, margin).materials != 0 ||
            too_close(lowered_b, finished_a, *flat, margin).materials != 0;
    };
    // Whether a loop which another lowered path has taken along already is too close to this one: each of them is
    // beside its own path only, but one path would run low beside the loop which the other one finished.
    const auto rubs_joined = [&](const ExtrusionLoop &loop, const std::size_t path) {
        if (!flat || !prints_half_heights(result.routes[path].mode))
            return false;
        for (std::size_t i = 0; i < result.routes.size(); ++i)
            if (i != path && !given_up[i] && prints_half_heights(result.routes[i].mode))
                for (const ExtrusionLoop *joined : result.routes[i].joined)
                    if (loops_rub(loop, *joined))
                        return true;
        return false;
    };

    // By their path and their place on it, so that the result does not depend on the order in the island.
    struct Placed
    {
        const SmallLoop *loop;
        std::size_t route, host;
        double arc;
    };
    std::vector<Placed> placed;
    for (const SmallLoop &small : loops) {
        std::optional<std::size_t> path;
        std::size_t paths{0};
        for (std::size_t i = 0; i < result.routes.size(); ++i) {
            if (given_up[i] || lines_beside({small.loop}, members[i], layer.height).empty())
                if (given_up[i] || !flat || !prints_half_heights(result.routes[i].mode) || !rub(*small.loop, i))
                    continue;
            ++paths;
            if (std::find(routes.begin(), routes.end(), i) != routes.end() &&
                !lines_beside({small.loop}, inner[i], layer.height).empty())
                path = i;
        }
        if (paths != 1 || !path) {
            ++result.findings[small.route].unjoined[LoopIssue::NotBeside];
            continue;
        }
        Wall alone;
        alone.loops = {small.loop};
        alone.all_round = 1;
        // A line alone takes no setting but the length of its overhang: its centre line stays on the layer below.
        WallChoice of_line;
        of_line.tuning.max_overhang_length = small.longest_overhang;
        if (wall_refusal(alone, layer, of_line)) {
            ++result.findings[small.route].unjoined[LoopIssue::Overhang];
            continue;
        }
        const Vec2d middle{unscaled(get_extents(small.loop->polygon()).center())};
        const std::vector<LoopLine> &lines{result.drafts[*path].lines};
        Placed place{&small, *path, 0, 0.};
        double nearest{std::numeric_limits<double>::max()};
        for (std::size_t i = 0; i < result.routes[*path].members.size(); ++i) {
            if (is_outer_line(*result.routes[*path].members[i]))
                continue;
            const auto [point, arc]{nearest_on(lines[i], middle)};
            if (const double distance{(point - middle).norm()}; distance < nearest) {
                nearest = distance;
                place.host = i;
                place.arc = arc;
            }
        }
        placed.push_back(place);
    }
    std::stable_sort(placed.begin(), placed.end(), [](const Placed &a, const Placed &b) {
        return std::tie(a.route, a.host, a.arc) < std::tie(b.route, b.host, b.arc);
    });

    std::set<std::size_t> changed;
    for (const Placed &place : placed) {
        Route &route{result.routes[place.route]};
        Draft &draft{result.drafts[place.route]};
        std::vector<std::size_t> hosts;
        for (std::size_t i = 0; i < route.members.size(); ++i)
            if (!is_outer_line(*route.members[i]))
                hosts.push_back(i);
        const ExtrusionLoop &loop{*place.loop->loop};
        if (rubs_joined(loop, place.route)) {
            ++result.findings[place.loop->route].unjoined[LoopIssue::NotBeside];
            continue;
        }
        const PickupResult picked{pick_up(
            draft.samples, draft.lines, loop_line(loop, loop.is_clockwise()), hosts, place.loop->shape, draft.closed,
            draft.thread_flow, draft.marks())};
        Findings &findings{result.findings[place.loop->route]};
        switch (picked.failure) {
        case PickupFailure::None:
            route.joined.push_back(&loop);
            ++findings.joined_loops;
            changed.insert(place.route);
            break;
        case PickupFailure::NoLineBeside:
        case PickupFailure::ExternalLoop: ++findings.unjoined[LoopIssue::NotBeside]; break;
        case PickupFailure::NoStraightPiece: ++findings.unjoined[LoopIssue::NoStraightPiece]; break;
        case PickupFailure::StepInTheWay: ++findings.unjoined[LoopIssue::StepInTheWay]; break;
        }
    }
    for (const std::size_t i : changed)
        finish(result.routes[i], result.drafts[i], layer.height);
}

// STEP-41: the order of an island of both Half heights, or of several printed as one, and the check of what is
// lowered in it (D24). A path which gives up is marked in `given_up`. The lines of an island of which nothing is
// lowered are printed as they are, after everything lowered.
void order_group(
    const std::vector<const OrderedIsland *> &islands,
    const Layer &layer,
    const LoweredChecks &checks,
    std::vector<bool> &given_up,
    LayerResult &result
)
{
    const auto lowered_one{std::find_if(islands.begin(), islands.end(),
        [](const OrderedIsland *island) { return island->is_lowered(); })};
    if (lowered_one == islands.end())
        return;
    std::vector<std::size_t> of_group;
    ExtrusionEntitiesPtr lines;
    std::vector<const ExtrusionEntityCollection *> collections;
    std::vector<const ExtrusionEntity *> fills, kept, hole_last, halved;
    std::unordered_map<const ExtrusionEntity *, const PrintRegion *> region_of_line;
    std::unordered_map<const ExtrusionEntity *, double> longest_of_line; // OrderedIsland::longest_overhang
    const auto append = [](auto &to, const auto &from) { to.insert(to.end(), from.begin(), from.end()); };
    for (const OrderedIsland *island : islands) {
        append(fills, island->fills.entities);
        if (island->lines == nullptr) {
            for (const ExtrusionEntity *fill : island->fills.entities)
                if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(fill)})
                    collections.push_back(collection);
            continue;
        }
        append(lines, island->lines->entities);
        collections.push_back(island->lines);
        for (const ExtrusionEntity *line : island->lines->entities) {
            region_of_line.emplace(line, &island->holder->region());
            longest_of_line.emplace(line, island->longest_overhang);
        }
        if (island->is_lowered()) {
            append(of_group, *island->routes);
            append(kept, island->walls->kept);
            append(hole_last, island->walls->hole_last);
        } else {
            append(kept, island->lines->entities);
        }
    }
    // The paths in the order of the part's own lines, not in that in which they were planned.
    const auto place = [&lines, &result](const std::size_t index) {
        return std::find(lines.begin(), lines.end(), result.routes[index].carrier) - lines.begin();
    };
    std::sort(of_group.begin(), of_group.end(),
        [&place](const std::size_t a, const std::size_t b) { return place(a) < place(b); });
    const double flat{flat_of((*lowered_one)->holder->region(), checks)};
    const double margin{margin_of((*lowered_one)->holder->region(), checks)};
    std::vector<std::vector<bool>> beside;
    PathChoice choice{choose_among(of_group, result.routes, layer.print_z, flat, margin, beside)};
    for (const std::size_t i : choice.given_up)
        given_up[of_group[i]] = true;
    for (auto at{choice.order.begin()}; at != choice.order.end(); ++at) {
        if (std::none_of(std::next(at), choice.order.end(),
                [&](const std::size_t other) { return beside[other][*at]; }))
            result.may_come_last.insert(result.routes[of_group[*at]].carrier);
        if (std::none_of(choice.order.begin(), choice.order.end(),
                [&](const std::size_t other) { return beside[*at][other]; }))
            result.may_come_first.insert(result.routes[of_group[*at]].carrier);
    }

    // The path which ends at the infill comes last, if no path which is then printed before it is beside it with
    // its lowered moves.
    std::vector<std::size_t> joining; // positions in of_group
    for (const std::size_t i : choice.order)
        if (result.notes[of_group[i]].join_moved)
            joining.push_back(i);
    bool apart{joining.size() > 1};
    if (joining.size() == 1) {
        const std::size_t join{joining.front()};
        const auto at{std::find(choice.order.begin(), choice.order.end(), join)};
        if (std::none_of(std::next(at), choice.order.end(), [&](const std::size_t other) {
                return beside[other][join];
            }))
            std::rotate(at, std::next(at), choice.order.end());
        else
            apart = true;
    }

    // The one which starts at the nozzle comes first, if it is beside none of those then printed after it.
    for (auto at{choice.order.begin()}; at != choice.order.end(); ++at)
        if (const std::size_t first{*at}; result.notes[of_group[first]].join_first) {
            if (std::none_of(choice.order.begin(), at, [&](const std::size_t other) { return beside[first][other]; }))
                std::rotate(choice.order.begin(), at, std::next(at));
            break;
        }

    // STEP-54.
    for (const OrderedIsland *island : islands)
        if (island->is_lowered())
            join_small_loops(small_loops_to_join(layer, *island->lines, *island->holder, island->route,
                island->longest_overhang, island->walls->kept, result), *island->routes, given_up, layer, flat,
                margin, result);

    std::vector<const ExtrusionEntity *> carriers, routed;
    for (const std::size_t i : choice.order) {
        const Route &route{result.routes[of_group[i]]};
        carriers.push_back(route.carrier);
        append(routed, route.members);
        append(routed, route.joined);
    }
    // What is printed with a path. Those of the other modes in the group stay where they are among the kept lines.
    std::vector<const ExtrusionEntity *> with_path{routed};
    for (const Route &route : result.routes)
        if (!prints_half_heights(route.mode)) {
            for (const ExtrusionLoop *member : route.members)
                if (member != route.carrier)
                    with_path.push_back(member);
            append(with_path, route.joined);
        }
    // A wall which gives up its path is printed as separate lines: its inner perimeters as every line in no path
    // (below), its outer one whole after the paths, and that of the other side of a thin wall after everything.
    std::vector<const ExtrusionEntity *> inner_given_up;
    for (const std::size_t i : choice.given_up) {
        const Route &route{result.routes[of_group[i]]};
        Findings &findings{result.findings[route.mode]};
        findings.touching = true;
        for (const ExtrusionLoop *member : route.members)
            if (is_outer_line(*member))
                result.unscarfed.push_back(member);
            else
                inner_given_up.push_back(member);
        if (route.members.size() > 1 && is_outer_line(*route.members.front())) {
            hole_last.push_back(route.members.front());
            findings.other_side = true;
        }
    }

    // STEP-13. Where an outer line of a wall hangs out by more than half, the inner lines must rest fully on the
    // layer below. One which does not and is beside that wall would lie over air with its lower half. These are the
    // lines of such walls, with or without their path; of a wall taken from one side the other outer line is in
    // `hole_last`.
    const auto hangs = [&](const ExtrusionEntity *line) {
        return is_outer_line(*line) && hangs_past_half(*line, layer, longest_of_line.at(line));
    };
    std::vector<const ExtrusionEntity *> hanging;
    for (const std::size_t i : of_group)
        if (const Route &route{result.routes[i]}; std::any_of(route.members.begin(), route.members.end(), hangs)) {
            append(hanging, route.members);
            append(hanging, route.joined);
        }
    std::copy_if(hole_last.begin(), hole_last.end(), std::back_inserter(hanging), hangs);
    const auto low_over_air = [&](const ExtrusionEntity *line) {
        return !hanging.empty() && !rests_fully(*line, layer, longest_of_line.at(line)) &&
            !lines_beside({line}, hanging, layer.height).empty();
    };

    // STEP-47, the one place which decides how a line in no path is printed: a filler, which is a small loop, as
    // its setting says (STEP-51), in halves or once at the end; else one with a path beside it in halves; any other
    // once after the paths. None is laid in halves where that is low over air (STEP-13): it is printed once after
    // the paths. A filler which was to be joined and could not be is printed once at the end.
    std::vector<const ExtrusionEntity *> once, fillers;
    for (const OrderedIsland *island : islands) {
        std::vector<const ExtrusionEntity *> in_no_path;
        for (const ExtrusionEntity *line : island->separate)
            if (std::find(routed.begin(), routed.end(), line) == routed.end())
                in_no_path.push_back(line);
        const bool separate{!in_no_path.empty()};
        if (island->lines != nullptr)
            for (const ExtrusionEntity *line : island->lines->entities)
                if (std::find(inner_given_up.begin(), inner_given_up.end(), line) != inner_given_up.end())
                    in_no_path.push_back(line);
        for (const ExtrusionEntity *line : in_no_path) {
            const bool filler{checks.unjoined == UnjoinedLines::IfNeeded && is_filler(*line)};
            const bool halves{filler ?
                    small_loops_of(layer, *island->holder, *line) == RouteSmallLoops::Halves :
                    checks.unjoined == UnjoinedLines::AllInHalves || (checks.unjoined == UnjoinedLines::IfNeeded &&
                        !lines_beside({line}, routed, layer.height).empty())};
            if (halves && !low_over_air(line))
                halved.push_back(line);
            else if (filler && !halves)
                fillers.push_back(line);
            else
                once.push_back(line);
        }
        if (separate)
            result.findings[island->route].separate = true;
    }
    std::vector<PrintedLine> order{
        order_of_lines(lines, carriers, with_path, halved, once, kept, hole_last, fillers)};
    if (joining.size() == 1 && !order.empty())
        apart = apart || order.back().entity != result.routes[of_group[joining.front()]].carrier;
    // The infill is then left to the nozzle's place.
    if (apart)
        for (const std::size_t i : joining)
            result.notes[of_group[i]].join_start.reset();
    if (order.empty())
        return;
    for (PrintedLine &printed : order)
        printed.region = region_of_line.at(printed.entity);

    // D24, STEP-44. What stands too close at any instance is warned about; nothing is changed (STEP-38). What is
    // finished for a lowered move of these islands: everything but their lines, except the paths printed before
    // it. Every other line of them is printed later, or half a layer lower.
    const std::vector<const ExtrusionEntity *> all{lines.begin(), lines.end()};
    for (const OrderedIsland *island : islands) {
        if (!island->is_lowered())
            continue;
        std::vector<LoweredSegment> halves;
        for (const ExtrusionEntity *line : island->lines->entities)
            if (std::find(halved.begin(), halved.end(), line) != halved.end())
                add_lower_half(halves, *line, layer.print_z);
        result.findings[island->route].too_close.add(
            checks.material.too_close(halves, {layer.object(), &layer, all, fills}, flat, margin));
    }
    std::vector<const ExtrusionEntity *> finished;
    for (const std::size_t i : choice.order) {
        const Route &route{result.routes[of_group[i]]};
        OwnRoute own{layer.object(), &layer, {}, fills};
        std::copy_if(all.begin(), all.end(), std::back_inserter(own.loops), [&finished](const ExtrusionEntity *line) {
            return std::find(finished.begin(), finished.end(), line) == finished.end();
        });
        result.findings[route.mode].too_close.add(
            checks.material.too_close(lowered_segments(route.path, layer.print_z), own, flat, margin));
        append(finished, route.members);
        append(finished, route.joined);
    }

    result.halved.insert(result.halved.end(), halved.begin(), halved.end());
    append(result.once, once);
    result.orders.emplace_back(std::move(collections), std::move(order));
}

// Adds what else is printed on the layer, so that it can wait for the lowered moves of `islands`.
void add_other_areas(std::vector<OrderedIsland> &islands, const Layer &layer)
{
    std::unordered_set<const ExtrusionEntityCollection *> lowered;
    for (const OrderedIsland &island : islands)
        lowered.insert(island.lines);
    for (const LayerSlice &slice : layer.lslices_ex)
        for (const LayerIsland &of_slice : slice.islands) {
            const auto fills = [&]() {
                IslandFills result;
                for (const LayerExtrusionRange &range : of_slice.fills)
                    for (const std::uint32_t fill : range) {
                        const LayerRegion &of_fill{*layer.regions()[range.region()]};
                        result.entities.push_back(of_fill.fills().entities[fill]);
                        result.regions.push_back(&of_fill.region().config());
                    }
                return result;
            };
            const LayerRegion &holder{*layer.regions()[of_slice.perimeters.region()]};
            if (of_slice.perimeters.empty() && !of_slice.fills.empty())
                islands.push_back({nullptr, &holder, ContinuousRoute::Off, fills()});
            for (const std::uint32_t index : of_slice.perimeters) {
                const auto *lines{
                    dynamic_cast<const ExtrusionEntityCollection *>(holder.perimeters().entities[index])};
                if (lines != nullptr && !lines->empty() && lowered.count(lines) == 0)
                    islands.push_back({lines, &holder, ContinuousRoute::Off, fills()});
            }
        }
}

// The orders of the islands of a layer, of both Half heights. Those with a refusal of the whole island have none.
void order_layer(
    std::vector<OrderedIsland> islands,
    const Layer &layer,
    const LoweredChecks &checks,
    std::vector<bool> &given_up,
    LayerResult &result
)
{
    islands.erase(std::remove_if(islands.begin(), islands.end(), [&](const OrderedIsland &island) {
        return island_refusal(layer, island.holder->region(), island.fills, checks).has_value();
    }), islands.end());
    if (islands.empty())
        return;
    std::vector<const ExtrusionEntity *> routed;
    for (const Route &route : result.routes)
        routed.insert(routed.end(), route.members.begin(), route.members.end());
    for (OrderedIsland &island : islands)
        island.separate = lines_to_halve(*island.lines, layer.height, routed, island.walls->kept);
    add_other_areas(islands, layer);
    if (islands.size() > 1) {
        for (OrderedIsland &island : islands)
            measure(island, layer.print_z, result.routes);
        leave_other_extruders(islands, checks, given_up, result);
    }
    for (const std::vector<std::size_t> &group : grouped(islands, checks)) {
        std::vector<const OrderedIsland *> of_group;
        for (const std::size_t i : group)
            of_group.push_back(&islands[i]);
        order_group(of_group, layer, checks, given_up, result);
    }
}

// A scarf seam starts below the height of the layer. A line which has one is no part of a path, and nothing says
// that it comes before the paths: where its scarf would run beside a finished path, beside a line in halves, or
// beside a line printed after the paths and before it, it takes a plain seam. To be called when the routes and the
// orders of the layer are known.
void leave_out_scarfs(
    const Layer &layer,
    const LoweredChecks &checks,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    LayerResult &result
)
{
    std::vector<FinishedLine> finished;
    std::unordered_set<const ExtrusionEntity *> taken{result.halved.begin(), result.halved.end()};
    for (const Route &route : result.routes)
        for (const std::vector<const ExtrusionLoop *> *loops : {&route.members, &route.joined})
            for (const ExtrusionLoop *loop : *loops) {
                taken.insert(loop);
                if (prints_half_heights(route.mode))
                    add_finished(finished, *loop, layer.print_z);
            }
    for (const ExtrusionEntity *line : result.halved)
        add_finished(finished, *line, layer.print_z);
    if (finished.empty())
        return;
    taken.insert(result.unscarfed.begin(), result.unscarfed.end());

    // The lines printed whole after the paths, with their place in their order.
    using Turn = std::pair<std::size_t, std::size_t>; // the order, the place in it
    std::unordered_map<const ExtrusionEntity *, Turn> turns;
    for (std::size_t i = 0; i < result.orders.size(); ++i)
        for (std::size_t j = 0; j < result.orders[i].second.size(); ++j)
            turns.emplace(result.orders[i].second[j].entity, Turn{i, j});
    std::vector<const ExtrusionEntity *> after_paths{result.once};
    after_paths.insert(after_paths.end(), result.unscarfed.begin(), result.unscarfed.end());
    // Those which are finished, or can be, when `line` is printed.
    const auto finished_before = [&](const ExtrusionEntity *line) {
        std::vector<FinishedLine> before;
        const auto own{turns.find(line)};
        for (const ExtrusionEntity *other : after_paths) {
            const auto turn{turns.find(other)};
            const bool later{own != turns.end() && turn != turns.end() && own->second.first == turn->second.first &&
                turn->second.second > own->second.second};
            if (other != line && !later)
                add_finished(before, *other, layer.print_z);
        }
        return before;
    };
    // With the Nearest seam a line in no path starts where the nozzle comes from: any place of it can have the scarf.
    const PrintObjectConfig &object_config{layer.object_config()};
    const bool anywhere{object_config.seam_position.value == spNearest &&
        !Seams::Offset::Settings::from_config(object_config).enabled};

    for (const LayerRegion *layer_region : layer.regions()) {
        const PrintRegion &region{layer_region->region()};
        if (region.config().scarf_seam_placement.value == ScarfSeamPlacement::nowhere)
            continue;
        for (const ExtrusionEntity *entity : layer_region->perimeters().entities) {
            const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)};
            if (island == nullptr)
                continue;
            for (const ExtrusionEntity *line : island->entities) {
                const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                if (loop == nullptr || taken.count(line) != 0 || !loop->role().is_perimeter())
                    continue;
                const bool flipped{Seams::Offset::prints_reversed(*loop, prefer_clockwise_movements)};
                // The way from the start of the scarf to its end, at the lowest height it has.
                const LoopLine way{loop_line(*loop, loop->is_clockwise() != flipped)};
                const double length{way.arc.back()};
                double from{0.}, to{length};
                double start_height{std::min(region.config().scarf_seam_start_height.get_abs_value(1.), 1.)};
                if (!anywhere) {
                    const boost::variant<Point, Seams::Scarf::Scarf> seam{
                        seam_placer.route_seam(&layer, &region, *loop, flipped)};
                    const Seams::Scarf::Scarf *scarf{boost::get<Seams::Scarf::Scarf>(&seam)};
                    if (scarf == nullptr)
                        continue;
                    start_height = scarf->start_height;
                    from = nearest_on(way, unscaled(scarf->start_point)).second;
                    to = nearest_on(way, unscaled(scarf->end_point)).second;
                    if (to <= from + EPSILON)
                        to += length;
                    if (scarf->entire_loop)
                        to = from + length;
                }
                std::vector<LoweredSegment> lowered;
                const double nozzle_z{layer.print_z - (1. - start_height) * loop->paths.front().height()};
                for (std::size_t lap = 0; lap < 2; ++lap)
                    for (std::size_t i = 0; i + 1 < way.points.size(); ++i) {
                        const double begin{way.arc[i] + lap * length}, end{way.arc[i + 1] + lap * length};
                        if (end <= from || begin >= to)
                            continue;
                        const auto at = [&](const double arc) {
                            const double share{std::clamp((arc - begin) / (end - begin), 0., 1.)};
                            return Vec2d{way.points[i] + (way.points[i + 1] - way.points[i]) * share};
                        };
                        lowered.push_back({at(from), at(to), nozzle_z});
                    }
                const double flat{flat_of(region, checks)}, margin{margin_of(region, checks)};
                if (too_close(lowered, finished, flat, margin).materials != 0 ||
                    too_close(lowered, finished_before(line), flat, margin).materials != 0)
                    result.unscarfed.push_back(line);
            }
        }
    }
}

// Counts what was noted of the routes which are kept and forgets those which gave up.
void count_routes(const std::vector<bool> &given_up, LayerResult &result)
{
    std::vector<Route> kept;
    std::vector<Draft> drafts; // and their drafts and notes, by the same index
    std::vector<RouteNotes> of_kept;
    for (std::size_t i = 0; i < result.routes.size(); ++i) {
        if (given_up[i])
            continue;
        const RouteNotes &notes{result.notes[i]};
        const Moved &moved{result.routes[i].moved};
        Findings &findings{result.findings[result.routes[i].mode]};
        findings.routed = true;
        findings.lined_up = findings.lined_up || notes.lined_up;
        findings.strict_unmet = findings.strict_unmet || notes.strict_unmet;
        if (notes.strict_unmet)
            note_holes(findings.strict_holes, notes.holes);
        findings.hole_join = findings.hole_join || (notes.hole_join && !notes.crossing_reach);
        if (notes.crossing_reach) {
            findings.crossing = true;
            findings.joint_flow = std::max(findings.joint_flow, notes.joint_flow);
            if (notes.hole_join)
                findings.crossing_hole_join =
                    std::max(findings.crossing_hole_join.value_or(0.), *notes.crossing_reach);
        }
        if (notes.hole_last) {
            findings.hole_last.insert(*notes.hole_last);
            findings.crossing_needs = std::max(findings.crossing_needs, notes.crossing_needs);
        }
        findings.overhang = findings.overhang || notes.overhang;
        if (notes.outer_only)
            findings.reasons.insert(Reason::OuterOnly); // D16
        findings.moved.inner = std::max(findings.moved.inner, moved.inner);
        findings.moved.seam = std::max(findings.moved.seam, moved.seam);
        findings.moved.hole = std::max(findings.moved.hole, moved.hole);
        add_beyond(findings.beyond, notes.beyond);
        if (notes.join_moved)
            findings.join_moved = std::max(findings.join_moved.value_or(0.), *notes.join_moved);
        if (notes.join_moved && notes.join_arrived)
            findings.join_arrived = std::max(findings.join_arrived.value_or(0.), *notes.join_moved);
        findings.join_far = findings.join_far || notes.join_far;
        if (notes.held) {
            findings.held = std::max(findings.held.value_or(0.), *notes.held);
            findings.held_off = std::max(findings.held_off, notes.held_off);
        }
        if (notes.hold_failed) {
            double &mm{findings.hold_failed[*notes.hold_failed]};
            mm = std::max(mm, notes.hold_needed);
        }
        if (notes.join_start)
            result.starts.emplace_back(notes.island, *notes.join_start);
        kept.push_back(std::move(result.routes[i]));
        drafts.push_back(std::move(result.drafts[i]));
        of_kept.push_back(result.notes[i]);
    }
    result.routes = std::move(kept);
    result.drafts = std::move(drafts);
    result.notes = std::move(of_kept);
}

// What became of a wall.
enum class Outcome {
    Routed,
    Refused, // it is printed as it is
    NoPath,  // no room
    NoFit,   // a link does not fit, or the lines are not beside each other
};

// What was moved of a wall, and whether a painted seam stopped its path (STEP-46). `beyond`: what had no place within
// its limit; with a path, of the lines left out of it.
struct Moves
{
    Moved moved;
    bool painted{false};
    Beyond beyond{};
};

// The path of a wall, or why there is none.
struct Path
{
    PlanResult planned{};
    std::optional<Built> built{};
    Refusal refusal{Refusal::None};
    bool not_nested{false}; // the lines are not beside each other at the seam
};

// Of the aim of a hole set's path at its stop: the most places tried, and the step, mm, to another where the path
// cannot be built.
constexpr int VisitRounds{8};
// mm: the same for a set with a ramp, whose path is to start and end at the stop itself.
constexpr double RampAim{0.1};
constexpr double VisitNudge{0.7};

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
    std::vector<LoopLine> &lines, Wall &wall, Request &request, double &seam, const bool seam_painted,
    const MoveLimits &limits, Moves &moves,
    const double seam_gone // as half_height_steps()
)
{
    const Shape shape{request.shape};
    const bool thin{wall.two_externals};
    const std::optional<double> hole_painted{request.thin ? request.thin->painted : std::nullopt};
    double left_out{0.}; // the way needed for a line which is left out by now
    while (true) {
        Path path;
        moves.beyond = {};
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
            if (path.built) {
                moves.beyond = {0., left_out};
                return path;
            }
        } else {
            path.not_nested = true;
        }

        // STEP-46, not for want of room.
        const bool no_room{!path.not_nested && (!path.planned.plan || path.refusal == Refusal::NoRoom)};
        std::vector<BadPlace> bad;
        for (int round = 0; !no_room && round < MaxStepRounds; ++round) {
            bool painted{false};
            const std::optional<HalfHeightSteps> steps{half_height_steps(lines, std::min(wall.all_round, count),
                shape, seam, seam_painted, thin, hole_painted, bad, painted, limits, &moves.beyond, seam_gone)};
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
                moves = {steps->moved, false, {0., std::max(left_out, moves.beyond.hidden)}};
                return found;
            }
            if (found.refusal == Refusal::NoRoom || failed >= found.planned.plan->links.size())
                break;
            bad.push_back(bad_place(*found.planned.plan, failed, *steps, thin, steps->seam - seam));
        }
        if (thin || count <= 2)
            return path;
        // Should the wall have a path without the line, the way behind a painted seam is one of a line left out.
        left_out = std::max({left_out, moves.beyond.hidden, moves.beyond.at_paint});
        wall.loops.erase(wall.loops.begin());
        lines.erase(lines.begin());
    }
}

// What the crossing order of a thin wall needs besides its lines (plan 2026-12-27-thin-wall-crossing-order).
struct CrossingAsk
{
    double min_flow; // the least plastic of a piece of the joint, in full lines of the hole
    double flat;     // mm: of the nozzle
    double margin;   // mm: kept beside it
    double height;   // mm: of the layer
    bool hangs;      // the hole's line or the internal hangs out by more than half
    std::function<bool(const Vec2d &)> painted; // places painted as no place for a seam, of both faces
};

// The path of a thin wall in the crossing order with the request it is made from, or why the wall keeps the hole last.
struct CrossingTry
{
    std::optional<CrossingUnfit> unfit{};
    Path path{};
    Request request{};
    double needs{}; // mm: the length a line needs, of a wall refused as ShortHole
};

// What `line` is beside the point `at`.
const ExtrusionAttributes &attributes_beside(const LoopLine &line, const Vec2d &at)
{
    const double arc{nearest_on(line, at).second};
    const auto after{std::upper_bound(line.arc.begin() + 1, line.arc.end() - 1, arc)};
    return line.attributes[std::size_t(after - line.arc.begin()) - 1];
}

// The hole's line, the internal and the outer line are `lines`. Nothing of them, of `request` or of the seam is
// changed: the order with the hole last starts from them as they are. No step is moved and no line left out.
CrossingTry crossing_path(const std::vector<LoopLine> &lines, const std::size_t all_round, const Request &request,
    const double seam, const CrossingAsk &ask)
{
    const auto refused = [](const CrossingUnfit cause) { return CrossingTry{cause}; };
    if (lines.size() != 3)
        return refused(CrossingUnfit::NotOneInternal);
    const Shape &shape{request.shape};
    if (shape.link < JointRuleMinLink)
        return refused(CrossingUnfit::ShortLink);
    const LinkLengths at_seam{link_lengths(lines, std::min(all_round, lines.size()), seam, shape.link, shape.ramp)};
    if (at_seam.fitting < lines.size())
        return refused(CrossingUnfit::NoPath);
    CrossingTry result;
    result.request = request;
    result.request.lengths = at_seam.lengths;

    // The lines as they are where the outer line has its seam.
    const Vec2d at{point_at_arc(lines.back(), seam)};
    const ExtrusionAttributes &hole{attributes_beside(lines[0], at)}, &internal{attributes_beside(lines[1], at)},
        &outer{attributes_beside(lines[2], at)};
    const auto spacing = [](const ExtrusionAttributes &of) {
        return double(Flow::rounded_rectangle_extrusion_spacing(of.width, of.height));
    };
    const std::optional<CrossingSpan> span{crossing_span(
        {outer.mm3_per_mm, internal.mm3_per_mm, hole.mm3_per_mm, spacing(outer), spacing(internal), spacing(hole),
            outer.width, ask.height, ask.flat, ask.margin},
        shape, ask.min_flow)};
    if (!span)
        return refused(CrossingUnfit::NoPlace);
    const CrossingPlan planned{half_height_crossing(result.request, *span)};
    if (!planned.plan) {
        CrossingTry short_line{refused(*planned.unfit)};
        if (planned.unfit == CrossingUnfit::ShortHole)
            short_line.needs = shape.link + span->x1 + CrossingHoleMargin;
        return short_line;
    }
    if (const std::optional<CrossingUnfit> unfit{crossing_unfit(lines, *span, shape, seam, ask.hangs)})
        return refused(*unfit);
    if (stretch_blocked(lines.back(), seam - shape.link, seam + crossing_reach(result.request, *span), ask.painted))
        return refused(CrossingUnfit::Blocked);
    Refusal refusal{Refusal::None};
    result.path.built = build(lines, *planned.plan, shape, seam, &refusal, result.request.lengths);
    if (!result.path.built)
        return refused(CrossingUnfit::NoPath);
    if (const std::optional<CrossingUnfit> unfit{
            crossing_unfit(lines, *span, shape, seam, ask.hangs, &*result.path.built)})
        return refused(*unfit);
    result.path.planned = {*planned.plan, Refusal::None};
    return result;
}

// The path of a wall in the modes which read the offset: as planned; if a link does not fit, with its step moved
// (STEP-46).
Path offset_path(
    const std::vector<LoopLine> &lines, const ContinuousRoute menu, Request &request, double &seam,
    const bool seam_painted, const MoveLimits &limits, Moves &moves, const double seam_gone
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
        with_moves, at, seam_painted, plan, moved, moves.painted, refusal, limits, &moves.beyond, seam_gone)};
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

// Whether the climb of a path turns by more than ClimbCorner within ClimbCornerWithin of its way.
bool climbs_a_corner(const Built &built)
{
    std::vector<std::pair<double, Vec2d>> headings; // of the pieces, at the way from the start at which they end
    double way{0.};
    for (std::size_t i = 1; i < built.samples.size() && built.samples[i].climb; ++i) {
        const Vec2d step{built.samples[i].point - built.samples[i - 1].point};
        const double length{step.norm()};
        if (!(length > 0.))
            continue;
        for (auto before{headings.rbegin()};
             before != headings.rend() && way - before->first <= ClimbCornerWithin; ++before)
            if (std::acos(std::clamp(step.dot(before->second) / length, -1., 1.)) > ClimbCorner * PI / 180.)
                return true;
        way += length;
        headings.emplace_back(way, step / length);
    }
    return false;
}

Outcome plan_wall(
    Wall wall, // lines may be left out of it, from the inside (STEP-44)
    const Island &of,
    const Layer &layer,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered, // of both Half heights, else nullptr
    const bool report_no_path,    // count why there is no path
    LayerResult &result,
    Beyond &beyond,               // what had no place within its limit; it is counted here
    const WallJoin *join,         // where this wall may join the infill; nullptr: it does not
    const HeldSeam *held          // where its seam is held; nullptr: it is not
)
{
    const ExtrusionEntityCollection &island{*of.lines};
    const PrintRegion &region{of.holder->region()};
    const WallChoice &choice{of.choice};
    Findings &findings{result.findings[choice.route]};

    // Stream B (STEP-16): what refuses a wall is in RouteFallback. Asked of the loops which follow each other all
    // the way round first.
    if (const std::optional<Reason> reason{all_round_refusal(wall, layer, choice)}) {
        findings.reasons.insert(*reason);
        return Outcome::Refused;
    }

    const PrintObjectConfig &config{layer.object_config()};
    const ContinuousRoute menu{choice.route};
    const bool halves{prints_half_heights(menu)};
    if (halves)
        if (const std::optional<Reason> reason{
                island_refusal(layer, region, fills_of(layer, island), *lowered)}) {
            findings.reasons.insert(*reason);
            return Outcome::Refused;
        }
    drop_refused(wall, layer, choice);
    const SeamStart seam{
        seam_start(layer, region, *wall.loops.back(), seam_placer, prefer_clockwise_movements)};
    const Shape shape{shape_of(choice)};
    const Seams::Offset::Settings offset{Seams::Offset::Settings::from_config(config)};

    // The joints of the path lie on the outer line from a link before the seam to a link behind the ramp. None of
    // that stretch may be painted as no place for a seam.
    // Of a thin wall the other side shows too.
    std::function<bool(const Vec2d &)> paint{seam.blocked};
    if (wall.two_externals)
        if (auto other{seam_placer.blocked_places(&layer, *wall.loops.front())})
            paint = paint ? [first = paint, other](const Vec2d &at) { return first(at) || other(at); } : other;
    // The thin wall order 'crossing': of thin walls in Half height.
    std::optional<CrossingAsk> crossing;
    if (menu == ContinuousRoute::HalfHeight && wall.two_externals &&
        choice.thin_wall_order == RouteThinWallOrder::Crossing) {
        const bool three{wall.loops.size() == 3};
        crossing = CrossingAsk{choice.min_joint_flow_percent / 100., flat_of(region, *lowered),
            margin_of(region, *lowered), layer.height,
            three && (hangs_past_half(*wall.loops[0], layer, choice.tuning.max_overhang_length) ||
                         hangs_past_half(*wall.loops[1], layer, choice.tuning.max_overhang_length)),
            paint};
    }

    // The search of a path with the seam at `point`, `gone` mm from where the seam setting puts it.
    struct Attempt
    {
        Wall wall;
        std::vector<LoopLine> lines;
        Request request;
        double seam_arc;
        Moves moves;
        Path path;
        bool no_offset;
        // Of a wall which asks for the crossing order and keeps the hole last: why, and the length it needs.
        std::optional<CrossingUnfit> hole_last{};
        double crossing_needs{};
    };
    const auto attempt = [&](const Vec2d &point, const double gone) {
        Attempt result{wall, {}, {}, 0., {}, {}, false};
        std::vector<LoopLine> &lines{result.lines};
        for (const ExtrusionLoop *loop : wall.loops)
            lines.push_back(loop_line(*loop, seam.clockwise));
        // The wall coordinate is 0 at the seam of the external.
        double &seam_arc{result.seam_arc};
        seam_arc = nearest_on(lines.back(), point).second;
        // STEP-43: of the lines which are beside their neighbour where the path steps only.
        run_as_outer(lines, wall.all_round, seam_arc);
        const LinkLengths at_seam{link_lengths(lines, wall.all_round, seam_arc, shape.link, shape.ramp)};
        const double length{at_seam.lengths.back()};

        Request &request{result.request};
        request = Request{at_seam.lengths, offset.length_on(length), shape};
        if (wall.two_externals) {
            // The hole's joint is not where place_seam() would start the hole: a route counts joints, not loops
            // (D28). A painted seam is kept. Half height joins at the seam and reads this for its warning only.
            request.thin = ThinWall{hole_seam_of(offset.holes)};
            const ExtrusionLoop &hole{*wall.loops.front()};
            const std::optional<Point> painted{seam_placer.painted_seam(
                &layer, &region, hole, Seams::Offset::prints_reversed(hole, prefer_clockwise_movements))};
            if (painted) {
                // To the wall coordinate as build() goes from there to a loop: nearest point by nearest point.
                Vec2d on{unscaled(*painted)};
                for (std::size_t i = 1; i + 1 < lines.size(); ++i)
                    on = nearest_on(lines[i], on).first;
                request.thin->painted = nearest_on(lines.back(), on).second - seam_arc;
            }
        }
        // STEP-38: an offset of 0 refuses a wall only where the plan would put something at it. Half height reads
        // no offset.
        result.no_offset =
            menu != ContinuousRoute::HalfHeight && !(request.offset > 0.) && uses_offset(request);
        if (crossing) {
            CrossingTry tried{crossing_path(lines, result.wall.all_round, request, seam_arc, *crossing)};
            if (!tried.unfit) {
                result.path = std::move(tried.path);
                request = std::move(tried.request);
                return result;
            }
            result.hole_last = tried.unfit;
            result.crossing_needs = tried.needs;
        }
        if (!result.no_offset)
            result.path = menu == ContinuousRoute::HalfHeight ?
                half_height_path(lines, result.wall, request, seam_arc, seam.painted, choice.limits, result.moves,
                    gone) :
                offset_path(lines, menu, request, seam_arc, seam.painted, choice.limits, result.moves, gone);
        return result;
    };

    // With the seam where the setting puts it; searched once, where it is asked for.
    std::optional<Attempt> setting;
    const auto as_set = [&]() -> const Attempt & {
        if (!setting)
            setting = attempt(seam.point, 0.);
        return *setting;
    };
    // Whether this attempt takes the wall out of the crossing order, which it has where its seam is not moved. Neither
    // the join nor a held seam does that.
    const auto leaves_crossing = [&](const Attempt &of) {
        return of.hole_last && as_set().path.built && !as_set().hole_last;
    };
    // The join at the infill start: the first of its places at which the path is built as meant.
    std::optional<Attempt> found;
    const JoinTry *joined{nullptr};
    bool refused_blocked{false};
    // A path of the crossing order is only built where its longer joint is not painted.
    const auto blocked = [&](const Attempt &of) {
        return stretch_blocked(
            of.lines.back(), of.seam_arc - shape.link, of.seam_arc + shape.ramp + shape.link, paint);
    };
    if (join != nullptr && join->visit) {
        // The path of a hole set ends or lies at its stop. It ends on an inner line, which is not as long as the external
        // on which the seam moves: the place of the seam is found in steps.
        const JoinTry &way{join->tries.front()};
        const LoopLine external{loop_line(*wall.loops.back(), seam.clockwise)};
        const double length{external.arc.back()};
        const double set{nearest_on(external, seam.point).second};
        double at{nearest_on(external, way.seam).second};
        double best{std::numeric_limits<double>::infinity()}, nearest{std::numeric_limits<double>::infinity()};
        std::optional<HoleWalls::Outcome> refused;
        for (int round = 0; round < VisitRounds; ++round) {
            const double moved{std::remainder(at - set, length)};
            Attempt of{attempt(point_at_arc(external, at), moved)};
            if (!of.path.built) {
                at += VisitNudge;
                continue;
            }
            const Sample &tip{of.path.built->samples.back()};
            const LoopLine &line{of.lines[tip.loop]};
            // Half height starts its path short, at the stop, further on. The other paths begin and end where
            // they are built, with end ramps one link apart: the stop is aimed at the middle of the two tips.
            double reached{nearest_on(line, tip.point).second};
            if (menu != ContinuousRoute::HalfHeight)
                reached += std::remainder(
                               nearest_on(line, of.path.built->samples.front().point).second - reached,
                               line.arc.back()) /
                    2.;
            const double off{std::remainder(nearest_on(line, way.target).second - reached, line.arc.back())};
            const double worse{std::abs(off) + of.moves.moved.seam};
            const bool painted{blocked(of)};
            const bool far{std::abs(moved) + of.moves.moved.seam > choice.limits.seam + 1e-6};
            if ((painted || far) && std::abs(off) <= nearest) {
                nearest = std::abs(off);
                refused = painted ? HoleWalls::Outcome::BlockedStart : HoleWalls::Outcome::SeamLimit;
            }
            if (!painted && !far && worse < best) {
                best = worse;
                found = std::move(of);
                joined = &way;
            }
            if (std::abs(off) <= join->aim)
                break;
            at += off * length / line.arc.back();
        }
        if (refused && nearest < best)
            result.visit_refused.emplace(wall.loops.back(), *refused);
    } else if (join != nullptr && !join->tries.empty()) {
        // Along the line of the path's tip, the way from the tip to where it is meant to be. The seam moves by that:
        // on a straight stretch both are the same way.
        const auto miss = [](const Attempt &of, const JoinTry &way) {
            const std::vector<Sample> &samples{of.path.built->samples};
            const Sample &tip{way.start ? samples.back() : samples.front()};
            const LoopLine &line{of.lines[tip.loop]};
            return std::remainder(
                nearest_on(line, way.target).second - nearest_on(line, tip.point).second, line.arc.back());
        };
        double best{std::numeric_limits<double>::infinity()};
        for (const JoinTry &way : join->tries) {
            Attempt of{attempt(way.seam, way.moved)};
            if (!of.path.built)
                continue;
            double off{miss(of, way)};
            // The place was reckoned from the middle of the lines: on a tight curve it is off by some mm.
            if (std::abs(off) > JoinAim && of.moves.moved.seam == 0. &&
                std::abs(way.moved + off) <= choice.limits.seam) {
                const Vec2d again{point_at_arc(of.lines.back(), of.seam_arc + off)};
                Attempt aimed{attempt(again, way.moved + off)};
                if (aimed.path.built && aimed.moves.moved.seam == 0. && aimed.lines.size() >= of.lines.size() &&
                    aimed.hole_last.has_value() == of.hole_last.has_value() &&
                    std::abs(miss(aimed, way)) < std::abs(off) && !blocked(aimed)) {
                    off = miss(aimed, way);
                    of = std::move(aimed);
                }
            }
            // Also where the steps have moved the seam on to.
            if (blocked(of)) {
                refused_blocked = true;
                continue;
            }
            if (leaves_crossing(of)) {
                refused_blocked = refused_blocked || of.hole_last == CrossingUnfit::Blocked;
                continue;
            }
            // A step which moves the seam on takes the tip with it.
            const double worse{std::abs(off) + of.moves.moved.seam};
            if (worse < best) {
                best = worse;
                found = std::move(of);
                joined = &way;
            }
            if (worse <= JoinAim)
                break;
        }
        // No line is left out for the join.
        if (found && found->lines.size() < wall.loops.size() && as_set().path.built &&
            as_set().lines.size() > found->lines.size()) {
            found = as_set();
            joined = nullptr;
        }
    }
    // A held seam: the first of its places at which the path is as good as where the setting puts it, with no line
    // left out, no paint and not out of the crossing order. Not where the join moves the seam.
    const bool holds_here{held != nullptr && (join == nullptr || (!join->visit && join->tries.empty()))};
    bool is_held{false};
    // Why the path does not take the first of its places, and the way the limit would need.
    std::optional<std::pair<HoldFailure, double>> held_elsewhere;
    if (holds_here) {
        const LoopLine external{loop_line(*wall.loops.back(), seam.clockwise)};
        const double set{nearest_on(external, seam.point).second};
        for (const Vec2d &place : held->tries) {
            Attempt of{attempt(place, std::remainder(nearest_on(external, place).second - set, external.arc.back()))};
            // A chain of layer changes inside a thin wall: the start is moved only where the change is joined, so the
            // path has its seam at the wanted place, in the crossing order, with all its lines, or the wall keeps what
            // it has.
            if (held->only_joined) {
                using Stop = JoinedPath::Reason;
                std::optional<ClimbOutcome> refused;
                if (of.hole_last) {
                    refused = no_crossing(*of.hole_last);
                } else if (of.path.built && blocked(of)) {
                    refused = stopped(Stop::PaintedSeam);
                } else if (!of.path.built || of.moves.moved.seam > 0. ||
                    (point_at_arc(of.lines.back(), of.seam_arc) - place).norm() > HoldSame) {
                    refused = stopped(Stop::NoLowStart);
                } else if (of.lines.size() < wall.loops.size()) {
                    refused = stopped(Stop::OtherFirst);
                }
                if (refused) {
                    result.inside_refused = refused;
                } else {
                    found = std::move(of);
                    is_held = true;
                }
                break;
            }
            if (of.path.built && !blocked(of) && !leaves_crossing(of) &&
                (of.lines.size() == wall.loops.size() || !as_set().path.built ||
                    as_set().lines.size() <= of.lines.size())) {
                found = std::move(of);
                is_held = true;
                if (&place == &held->tries.front())
                    held_elsewhere = held->off;
                break;
            }
            if (&place == &held->tries.front())
                held_elsewhere = {of.path.built && blocked(of) ? HoldFailure::BlockedThere : HoldFailure::Unfit, 0.};
            // A wall which has no path where the setting puts its seam is not searched further.
            if (!as_set().path.built)
                break;
        }
    }
    if (!found) {
        as_set();
        found = std::move(setting);
    }
    // A wall which has no path either way is told as such and no more.
    if (join != nullptr && !join->visit && !join->tries.empty() && !joined && !found->no_offset && found->path.built)
        (refused_blocked ? findings.join_blocked : findings.join_unfit) = true;
    // STEP-07: the path starts where the nozzle arrives. The seam and the end stay; if that cannot be built, the
    // plain form is.
    if (join != nullptr && join->arrival && menu == ContinuousRoute::HalfHeight && !found->no_offset &&
        found->path.built) {
        const Vec2d &arrival{*join->arrival};
        Request request{found->request};
        request.lands = nearest_on(found->lines.back(), nearest_on(found->lines.front(), arrival).first).second -
            found->seam_arc;
        Plan plan{*found->path.planned.plan};
        land(plan, request);
        if (plan.lands) {
            Refusal refusal{};
            std::optional<Built> built{
                build(found->lines, plan, request.shape, found->seam_arc, &refusal, request.lengths)};
            const double plain{(found->path.built->samples.front().point - arrival).norm()};
            if (built && (built->samples.front().point - arrival).norm() < plain - ShortGain) {
                if (!join->visit) {
                    ++findings.join_short;
                    const double off{(nearest_on(found->lines.front(), arrival).first - arrival).norm()};
                    if ((built->samples.front().point - arrival).norm() > off + ShortGain)
                        ++findings.join_clamped;
                }
                found->path.built = std::move(built);
                found->path.planned.plan = std::move(plan);
                found->request = std::move(request);
            }
        }
    }
    // 'Join layers' of Arachne 3D (plan of the order, CL-01): the path climbs from the top of the layer below, starting
    // where the nozzle comes from. Only its first millimetres change. Else the wall keeps what it has.
    const auto climb_from = [&](const Vec2d &from) -> ClimbOutcome {
        using JoinedPath::Reason;
        namespace Model = JoinedPath::ClimbRange;
        if (!region.config().arachne_3d_join_layers.value)
            return {Reason::RangeBorder};
        const double length{region.config().arachne_3d_climb_length.value};
        // The longest way to the start without plastic and without retraction.
        const double reach{lowered->config.retract_before_travel.get_at(
            std::max(region.config().perimeter_extruder.value, 1) - 1)};
        // A length, a layer height or a steepness of which the bead model says nothing.
        if (JoinedPath::climb_model(length, layer.height, Model::NarrowLine, Model::NarrowLine, shape.steepness)
                .verdict == JoinedPath::ClimbVerdict::NoResult)
            return {Reason::NoResultForJoin};
        if (menu != ContinuousRoute::HalfHeight || found->wall.two_externals || found->no_offset || !found->path.built ||
            !found->path.planned.plan || !landing_of(*found->path.planned.plan, found->request))
            return {Reason::NoLowStart};
        Request request{found->request};
        request.lands = nearest_on(found->lines.back(), nearest_on(found->lines.front(), from).first).second -
            found->seam_arc;
        struct Climbed
        {
            Plan plan;
            Built built;
            Request request;
        };
        // The path with a climb of `over` mm; nothing: there is no room for it before the first step inwards.
        const auto climbed = [&](const double over) -> std::optional<Climbed> {
            Request with{request};
            with.climb = Climbing{over, shape.steepness, shape.tuning.joint_extra};
            Plan plan{*found->path.planned.plan};
            plan.lands = false;
            land(plan, with);
            if (!plan.lands)
                return std::nullopt;
            Refusal refusal{};
            std::optional<Built> built{build(found->lines, plan, with.shape, found->seam_arc, &refusal, with.lengths)};
            if (!built)
                return std::nullopt;
            return Climbed{std::move(plan), std::move(*built), std::move(with)};
        };
        const auto near = [&from, reach](const Climbed &of) {
            return (of.built.samples.front().point - from).norm() < reach;
        };
        // What the model says of a climb of `over` mm: by the widths of the line over it.
        const auto judged = [&](const double over, const Built &built) {
            double narrowest{std::numeric_limits<double>::infinity()}, widest{0.};
            for (const Sample &sample : built.samples)
                if (sample.climb) {
                    const double width{found->lines[sample.loop].attributes[sample.segment].width};
                    narrowest = std::min(narrowest, width);
                    widest = std::max(widest, width);
                }
            return JoinedPath::climb_model(over, layer.height, narrowest, widest, shape.steepness);
        };
        // The climb length set may be what keeps the start from the infill or leaves the wall no room: whether the
        // shortest one which the model joins would be made here, so that the report can name it.
        const auto not_made = [&](const Reason why) {
            ClimbOutcome result{why};
            double over{JoinedPath::climb_model(
                length, layer.height, Model::NarrowLine, Model::NarrowLine, shape.steepness).shortest};
            // Twice at most: the line over a climb, which says what is shortest, is known once it is laid.
            while (over < length - EPSILON) {
                const std::optional<Climbed> probe{climbed(over)};
                if (!probe || !near(*probe))
                    break;
                const JoinedPath::ClimbModel model{judged(over, probe->built)};
                if (model.verdict == JoinedPath::ClimbVerdict::TooShort) {
                    over = model.shortest;
                    continue;
                }
                if (model.verdict == JoinedPath::ClimbVerdict::Joins) {
                    result.joins_shorter = over;
                    result.shorter_rise = probe->built.steepest_climb * layer.height;
                }
                break;
            }
            return result;
        };
        std::optional<Climbed> made{climbed(length)};
        if (!made)
            return not_made(Reason::ShortLoop);
        if (!near(*made))
            return not_made(Reason::InfillAway);
        const JoinedPath::ClimbModel model{judged(length, made->built)};
        if (model.verdict == JoinedPath::ClimbVerdict::NoResult)
            return {Reason::NoResultForJoin};
        if (model.verdict == JoinedPath::ClimbVerdict::TooShort) {
            // Whether a climb which is long enough would be made here.
            const std::optional<Climbed> longer{climbed(model.shortest)};
            if (!longer)
                return {Reason::ShortLoop};
            if (!near(*longer))
                return {Reason::InfillAway};
            return {Reason::ClimbTooShort, false, model.shortest, model.full, length};
        }
        const ClimbOutcome joined{std::nullopt, climbs_a_corner(made->built)};
        found->path.built = std::move(made->built);
        found->path.planned.plan = std::move(made->plan);
        found->request = std::move(made->request);
        return joined;
    };
    bool climbs{false};
    if (join != nullptr && join->climb && halves) {
        result.climb = climb_from(*join->climb);
        climbs = !result.climb->stop;
    }
    if (result.recording && !found->lines.empty() && result.hole_externals.count(wall.loops.back()) != 0) {
        result.hole_records.push_back({wall.loops.back(), found->lines.back(), menu});
    }
    const bool arrives{choice.seam_without_infill == RouteSeamWithoutInfill::NozzleArrival};
    findings.join_arrival = findings.join_arrival || (halves && choice.join_at_infill && arrives);
    if (result.recording && halves && (choice.join_at_infill || result.ask) && !found->lines.empty()) {
        const double ahead{shape.link}, behind{shape.ramp + shape.link};
        const LoopLine &external{found->lines.back()};
        // A held seam counts as the one of the setting: the join does not move it.
        WallRecord record{wall.loops.back(),
            {result.records.size(), external, found->lines.front(),
                is_held ? found->seam_arc : nearest_on(external, seam.point).second, behind, ahead},
            menu, choice.limits.seam, found->seam_arc,
            seam.painted || (found->request.thin && found->request.thin->painted), wall.two_externals,
            wall.loops.size() == island.entities.size(), arrives && choice.join_at_infill, choice.join_at_infill};
        // As far behind the seam as paint would stop the path; the joint of the crossing order reaches further.
        const double closed{found->path.built && found->path.planned.plan && found->path.planned.plan->crossing ?
            std::max(behind, crossing_reach(found->request, *found->path.planned.plan->crossing)) : behind};
        record.wall.reach = choice.tuning.join_reach;
        record.wall.min_gain = choice.tuning.join_min_gain;
        if (paint)
            record.wall.forbidden = [line = external, paint, ahead, closed](const double at) {
                return stretch_blocked(line, at - ahead, at + closed, paint);
            };
        // STEP-07: where a short form of the path may start, from its seam on.
        if (menu == ContinuousRoute::HalfHeight && !wall.two_externals && found->path.built)
            if (const std::optional<Landing> room{landing_of(*found->path.planned.plan, found->request)})
                record.wall.short_start = {room->from, room->to};
        result.records.push_back(std::move(record));
    }
    if (found->no_offset) {
        findings.reasons.insert(Reason::NoOffset);
        return Outcome::Refused;
    }
    wall = std::move(found->wall);
    std::vector<LoopLine> &lines{found->lines};
    Request &request{found->request};
    const Moves &moves{found->moves};
    Path &path_of{found->path};
    beyond = moves.beyond;
    const PlanResult &planned{path_of.planned};
    const std::optional<Built> &built{path_of.built};
    const Refusal refusal{path_of.refusal};
    if (!built) {
        const Outcome outcome{!path_of.not_nested && refusal != Refusal::None ? Outcome::NoPath : Outcome::NoFit};
        const bool no_room{!path_of.not_nested && (!planned.plan || refusal == Refusal::NoRoom)};
        add_beyond(findings.beyond, moves.beyond);
        if (!report_no_path)
            return no_room ? Outcome::NoPath : Outcome::NoFit;
        if (moves.painted) {
            findings.painted = true;
        }
        if (path_of.not_nested) {
            findings.reasons.insert(Reason::NotNested);
            return Outcome::NoFit;
        }
        if (!planned.plan) {
            findings.reasons.insert(Reason::NoRoom); // the walls of two loops or more are taken
            add_no_room(request, menu, offset, findings);
            return Outcome::NoPath;
        }
        findings.reasons.insert(no_room ? Reason::NoRoom : Reason::Corner); // D18
        if (no_room) {
            findings.no_room_thin = findings.no_room_thin || wall.two_externals;
            if (wall.two_externals)
                note_holes(findings.no_room_holes, offset.holes);
            findings.no_room_ramp = findings.no_room_ramp || (halves && shape.ramp > MinRampLength);
        }
        return outcome;
    }
    // STEP-17: the default counts a line-up. Strict that is not met is counted too and the route is kept
    // (STEP-38: a selected feature does not switch itself off).
    const bool strict{choice.protection == RouteProtection::Strict};
    const bool strict_unmet{strict && most_joined_loops(*planned.plan, request) >= lines.size()};
    Route route{wall.loops, nullptr, {}, 0., built->tightest_bend};
    route.steepest_rise = built->steepest_rise * layer.height;
    route.climbs = climbs;
    if (climbs)
        route.climbs_after = planned.plan->climb->after;
    route.steepest_climb = built->steepest_climb * layer.height;
    route.all_round = std::min(wall.all_round, wall.loops.size());
    route.moved = moves.moved;
    route.mode = menu;
    route.seam = point_at_arc(lines.back(), found->seam_arc);
    for (const Vec2d &point : built->retreat)
        route.retreat.push_back(Point{scaled<coord_t>(point)});
    const auto first{std::find_if(island.entities.begin(), island.entities.end(), [&wall](const ExtrusionEntity *entity) {
        return std::find(wall.loops.begin(), wall.loops.end(), entity) != wall.loops.end();
    })};
    route.carrier = static_cast<const ExtrusionLoop *>(*first);
    const std::optional<double> reach{planned.plan->crossing ?
        std::optional<double>{crossing_reach(request, *planned.plan->crossing)} : std::nullopt};
    Draft draft{built->samples, std::move(lines)};
    const bool joined_inside{is_held && held->only_joined};
    if (reach) {
        // From a link before the seam to the end of the joint. Where the layer starts on the one below, its head
        // begins a little further back.
        const double back{shape.link + (joined_inside ? CrossingBackExtra : 0.)};
        draft.closed = [outer = draft.lines.back(), from = found->seam_arc - back, way = back + *reach](
                           const Vec2d &point) {
            double behind{std::fmod(nearest_on(outer, point).second - from, outer.arc.back())};
            behind += behind < 0. ? outer.arc.back() : 0.;
            return behind <= way;
        };
    }
    draft.thread_flow = shape.tuning.thread_flow;
    if (choice.inside_climb) {
        draft.start_to = built->start_to;
        draft.head_to = built->head_to;
        draft.end_from = built->end_from;
        draft.shape = shape;
    }
    finish(route, draft, layer.height);
    result.drafts.push_back(std::move(draft));
    result.routes.push_back(std::move(route));
    RouteNotes of_route{
        !strict && most_joined_pairs(*planned.plan, request) + 1 >= wall.loops.size(),
        strict_unmet,
        // Warned only (STEP-37): no setting is changed.
        menu == ContinuousRoute::HalfHeight &&
            (hole_join_asked_elsewhere(request, reach) || rotating_asks_elsewhere(request, config, reach)),
        wall.inner_left_out,
        // In both Half heights the lower halves of the inner lines are there before the outer line.
        !halves && outer_line_hangs_over(wall, layer, region, choice.tuning.max_overhang_length),
        moves.beyond,
        offset.holes,
    };
    of_route.island = of.lines;
    of_route.join_first = join != nullptr && join->first;
    of_route.crossing_reach = reach;
    of_route.joint_flow = reach ? choice.min_joint_flow_percent : 0.;
    of_route.hole_last = found->hole_last;
    of_route.crossing_needs = found->crossing_needs;
    if (joined_inside) {
        // Told as a joined change, not as a held seam.
    } else if (is_held) {
        const LoopLine &external{result.drafts.back().lines.back()};
        of_route.held = std::abs(std::remainder(
            found->seam_arc - nearest_on(external, seam.point).second, external.arc.back()));
        of_route.held_off = (*result.routes.back().seam - held->place).norm();
        // Held, but not where the layer below has it: told, with the cause.
        if (of_route.held_off > HoldWarnDistance) {
            const auto [cause, mm]{held_elsewhere.value_or(std::pair{HoldFailure::Unfit, 0.})};
            of_route.hold_failed = cause;
            of_route.hold_needed = mm;
        }
    } else if (holds_here && !held->only_joined) {
        of_route.hold_failed = HoldFailure::Unfit;
    }
    if (joined && !join->visit) {
        // From where the seam setting puts it to where the path has it, the shorter way round.
        const LoopLine &external{result.drafts.back().lines.back()};
        of_route.join_moved = std::abs(std::remainder(
            found->seam_arc - nearest_on(external, seam.point).second, external.arc.back()));
        of_route.join_far = !joined->beside;
        of_route.join_start = joined->start;
        of_route.join_arrived = !joined->start;
    }
    result.notes.push_back(std::move(of_route));
    return Outcome::Routed;
}

// Whether one island holds all loops of the wall.
bool in_one_island(const Wall &wall, const std::vector<Island> &islands)
{
    return std::any_of(islands.begin(), islands.end(), [&wall](const Island &island) {
        const ExtrusionEntitiesPtr &lines{island.lines->entities};
        return std::all_of(wall.loops.begin(), wall.loops.end(), [&lines](const ExtrusionLoop *loop) {
            return std::find(lines.begin(), lines.end(), loop) != lines.end();
        });
    });
}

// ---- The join at the infill start: what the plan of a layer without joins prints ----

// Where the path of a route begins and where the nozzle is after it.
std::pair<Vec2d, Vec2d> tips_of_path(const Route &route)
{
    return {unscaled(route.path.front().path.front().point),
        unscaled(route.retreat.empty() ? route.path.back().path.back().point : route.retreat.back())};
}

// A path in the order in which its island's lines are printed.
struct PrintedPath
{
    const WallRecord *record;       // of its wall; nullptr: the setting asks for no join
    const ExtrusionLoop *external;  // of its wall
    Vec2d first, last;              // its tips, mm
    bool may_come_last;             // no path after which it could be printed runs beside it
    bool may_come_first;            // and none before which it could be
    std::optional<Vec2d> then{};    // where a line printed right after it, which is no path, begins
};

struct PrintedIsland
{
    const LayerIsland *island;
    const ExtrusionEntityCollection *lines{nullptr}; // of its walls; nullptr: none of them has a path or a record
    std::vector<PrintedPath> paths;      // in the order printed
    std::vector<const WallRecord *> walls; // of those whose setting asks for a join
    bool first_is_path{false};           // nothing of the island is printed before the first path
    bool ends_with_path{false};          // and nothing after the last
    bool shared{false};                  // its lines are printed in one order with those of another island
    std::optional<Vec2d> lines_end{};    // of the lines printed before the first path
};

Vec2d tip_of(const WallRecord &record, const double arc)
{
    return nearest_on(record.wall.innermost, point_at_arc(record.wall.external, arc)).first;
}

PrintedIsland printed_island(const Layer &layer, const LayerIsland &island, const LayerResult &plan)
{
    PrintedIsland result{&island};
    const LayerRegion &holder{*layer.regions()[island.perimeters.region()]};
    for (const std::uint32_t index : island.perimeters) {
        const auto *lines{dynamic_cast<const ExtrusionEntityCollection *>(holder.perimeters().entities[index])};
        if (lines == nullptr || lines->empty())
            continue;
        const auto holds_line = [lines](const ExtrusionEntity *line) {
            return std::find(lines->entities.begin(), lines->entities.end(), line) != lines->entities.end();
        };
        for (const WallRecord &record : plan.records)
            if (holds_line(record.external))
                result.walls.push_back(&record);
        for (const auto &[collections, order] : plan.orders) {
            if (std::find(collections.begin(), collections.end(), lines) == collections.end())
                continue;
            for (const LayerRegion *region : layer.regions())
                for (const ExtrusionEntity *other : region->perimeters().entities)
                    result.shared = result.shared || (other != lines &&
                        std::find(collections.begin(), collections.end(), other) != collections.end());
            for (std::size_t i = 0; i < order.size(); ++i) {
                const auto route{std::find_if(plan.routes.begin(), plan.routes.end(), [&](const Route &of) {
                    return order[i].part == Part::Whole && of.carrier == order[i].entity;
                })};
                if (route == plan.routes.end())
                    continue;
                if (const auto end{plan.lines_end.find(route->carrier)}; end != plan.lines_end.end())
                    result.lines_end = end->second;
                const auto [first_tip, last_tip]{tips_of_path(*route)};
                PrintedPath path{nullptr, route->members.back(), first_tip, last_tip,
                    plan.may_come_last.count(route->carrier) != 0, plan.may_come_first.count(route->carrier) != 0};
                if (const auto next{plan.lines_next.find(route->carrier)}; next != plan.lines_next.end())
                    path.then = next->second;
                for (const WallRecord *record : result.walls)
                    if (record->external == path.external)
                        path.record = record;
                result.first_is_path = result.first_is_path || i == 0;
                result.ends_with_path = i + 1 == order.size();
                result.paths.push_back(path);
            }
        }
        if (!result.paths.empty() || !result.walls.empty()) {
            result.lines = lines;
            break;
        }
    }
    return result;
}

// ---- The choice, from the bottom up ----

// What is printed between the end of the layer below and the walls of this layer, if anything is.
std::optional<ArrivalUnknown> printed_between(
    const Print &print, const PrintObject &object, const std::size_t layer_index)
{
    const Layer &layer{*object.layers()[layer_index]}, &below{*object.layers()[layer_index - 1]};
    const auto between = [&](const double z) {
        return z > below.print_z + EPSILON && z <= layer.print_z + EPSILON;
    };
    for (const SupportLayer *support : object.support_layers())
        if (between(support->print_z) && !support->support_fills.empty())
            return ArrivalUnknown::Support;
    if (print.has_skirt() && (layer_index < std::size_t(print.config().skirt_height.value) ||
                                 print.config().draft_shield.value != dsDisabled))
        return ArrivalUnknown::Skirt;
    for (const LayerRegion *region : below.regions())
        for (const ExtrusionEntity *fill : region->fills().entities)
            if (fill->role() == ExtrusionRole::Ironing)
                return ArrivalUnknown::Ironing;
    const auto &gcodes{print.model().custom_gcode_per_print_z().gcodes};
    if (std::any_of(gcodes.begin(), gcodes.end(),
            [&](const CustomGCode::Item &item) { return between(item.print_z); }))
        return ArrivalUnknown::CustomGcode;
    return std::nullopt;
}

// Where the infill of the island ends when the nozzle comes from `from` and nothing else is told.
Vec2d after_infill(const Layer &layer, const LayerIsland &island, const Vec2d &from)
{
    const Point at{Point::new_scale(from.x(), from.y())};
    const std::optional<ExtrusionOrder::InfillRun> run{ExtrusionOrder::infill_run(layer, island, {at, at})};
    return run ? unscaled(run->last) : from;
}

// The nozzle's place after the first layer of an object, which no plan of routes tells: behind the outer line of its
// part, then its infill. Nothing where it has several parts.
std::optional<Vec2d> end_of_first_layer(
    const PrintObject &object, const Seams::Placer &seam_placer, const bool prefer_clockwise_movements)
{
    const Layer &layer{*object.layers().front()};
    if (layer.lslices_ex.size() != 1 || layer.lslices_ex.front().islands.size() != 1)
        return std::nullopt;
    const LayerIsland &island{layer.lslices_ex.front().islands.front()};
    const LayerRegion &holder{*layer.regions()[island.perimeters.region()]};
    const ExtrusionLoop *external{nullptr};
    for (const std::uint32_t index : island.perimeters)
        if (const auto *lines{dynamic_cast<const ExtrusionEntityCollection *>(holder.perimeters().entities[index])})
            for (const ExtrusionEntity *line : lines->entities)
                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                    loop != nullptr && loop->role().is_external_perimeter())
                    external = loop;
    if (external == nullptr)
        return std::nullopt;
    return after_infill(layer, island,
        seam_start(layer, holder.region(), *external, seam_placer, prefer_clockwise_movements).point);
}

// Chooses the join of one island, where the nozzle comes from `position`, and says where it leaves the island:
// nothing where that is not known. `unknown`: why `position` is not known, where it is not.
std::optional<Vec2d> join_island(
    const Print &print,
    const Layer &layer,
    const PrintedIsland &of,
    const std::optional<Vec2d> &position,
    const ArrivalUnknown unknown,
    LayerJoins &joins,
    const HeldSeams &held, // the seams which are held on the layer
    const LayerResult &plan,
    const bool first_island // of the layer, in the order it is printed
)
{
    // 'Join layers' of Arachne 3D: why the first path of the layer cannot climb from the layer below.
    const bool asked{plan.ask && first_island};
    const auto no_climb = [&joins, asked](const JoinedPath::Reason why) {
        if (asked)
            joins.climb = ClimbOutcome{why};
    };
    if (of.lines == nullptr) {
        no_climb(JoinedPath::Reason::NoLowStart);
        return std::nullopt;
    }
    const bool infill_first{print.config().infill_first.value};
    std::optional<Vec2d> arrival{position};
    if (arrival && infill_first)
        arrival = after_infill(layer, *of.island, *arrival);

    std::vector<PrintedPath> paths{of.paths};
    bool first_is_path{of.first_is_path}, ends_with_path{of.ends_with_path};
    // A held wall has its seam where it is held: what the choice knows of it is moved there, in copies.
    std::vector<const WallRecord *> records{of.walls};
    std::deque<WallRecord> moved_records;
    for (const WallRecord *&record : records) {
        const auto at{held.find(record->external)};
        if (at == held.end())
            continue;
        WallRecord &copy{moved_records.emplace_back(*record)};
        copy.seam = copy.wall.seam = arc_near(record->wall.external, at->second.tries.front());
        const double by{copy.seam - record->seam};
        for (PrintedPath &path : paths)
            if (path.record == record) {
                path.first = tip_of(copy, arc_near(record->wall.external, path.first) + by);
                path.last = tip_of(copy, arc_near(record->wall.external, path.last) + by);
                path.record = &copy;
            }
        record = &copy;
    }
    // A single wall without a path may get one with its seam moved.
    if (paths.empty() && records.size() == 1 && records.front()->all_lines && records.front()->joins) {
        const WallRecord &record{*records.front()};
        paths.push_back({&record, record.external, tip_of(record, record.wall.seam - record.wall.ahead),
            tip_of(record, record.wall.seam + record.wall.behind), true, true});
        first_is_path = ends_with_path = true;
    }
    if (paths.empty()) {
        no_climb(JoinedPath::Reason::NoLowStart);
        return std::nullopt;
    }

    // Lines which are printed first are where the walls arrive from: no start is chosen for them.
    std::vector<ExtrusionOrder::InfillStart> starts;
    if (!infill_first)
        starts = ExtrusionOrder::infill_starts(
            layer, *of.island, Point::new_scale(paths.back().last.x(), paths.back().last.y()));
    const bool infill{!starts.empty()};
    // A wall which has a path only with its seam moved has none without infill, unless it asks for that.
    if (!infill && of.paths.empty() && !paths.front().record->arrives) {
        no_climb(JoinedPath::Reason::NoLowStart);
        return std::nullopt;
    }

    // The order of the paths with path `last` at their end, where it can go there, and path `first` in front.
    const auto order_of = [&paths, &ends_with_path](
                              const std::optional<std::size_t> last, const std::optional<std::size_t> first) {
        std::vector<std::size_t> result(paths.size());
        std::iota(result.begin(), result.end(), std::size_t{0});
        const auto at = [&result](const std::size_t of) { return std::find(result.begin(), result.end(), of); };
        if (last && paths[*last].may_come_last && ends_with_path)
            std::rotate(at(*last), std::next(at(*last)), result.end());
        if (first)
            std::rotate(result.begin(), at(*first), std::next(at(*first)));
        return result;
    };
    // Where the nozzle comes from to the first path: from the layer below, or from lines of the island which are
    // printed before all paths, as the lower halves of lines on their own.
    const std::optional<Vec2d> before_paths{of.shared ? std::nullopt : first_is_path ? arrival : of.lines_end};
    // Without infill a wall may ask for its seam where the nozzle arrives. Where that place is not known the choice
    // does nothing, which is told.
    if (!infill && !before_paths) {
        const auto asks{std::find_if(paths.begin(), paths.end(),
            [](const PrintedPath &path) { return path.record != nullptr && path.record->arrives; })};
        if (asks != paths.end())
            joins.none.push_back({asks->record->route, 0., false, false, false,
                arrival ? ArrivalUnknown::Before : unknown});
    }
    // STEP-07: of the paths the one printed first starts there, by its short form, whether or not its seam is
    // moved. Which of them that is, where path `last` is to end at the infill: the one whose short start is the
    // nearest, if it may come first and gains by it.
    struct First
    {
        std::size_t path;
        double way;
    };
    const auto first_for = [&](const std::optional<std::size_t> last) {
        std::optional<First> result;
        for (std::size_t f = 0; f < paths.size(); ++f) {
            const WallRecord *record{paths[f].record};
            if (record == nullptr || !record->joins || record->thin || !record->wall.short_start || !before_paths ||
                (paths.size() > 1 && (last == f || (f != 0 && !paths[f].may_come_first))))
                continue;
            const Way way{way_to(record->wall, record->wall.seam, *before_paths)};
            if (way.lands && (f == 0 || way.length < (paths.front().first - *before_paths).norm() - ShortGain) &&
                (!result || way.length < result->way))
                result = First{f, way.length};
        }
        return result;
    };
    const auto first_join = [&](const First &first) {
        const WallRecord &record{*paths[first.path].record};
        WallJoin join{of.lines, record.external, record.route, {}, before_paths};
        join.first = true;
        join.bare = !infill;
        join.from = arrival;
        join.min_gain = record.wall.min_gain;
        return join;
    };

    std::vector<JoinWall> walls;
    std::vector<std::optional<First>> firsts(paths.size()); // for each path as the last one
    bool painted{false}, apart{false};
    // Where a path ends with its seam at `seam`: as far behind it as the plain path ends behind its own.
    const auto end_at = [](const PrintedPath &path, const double seam) {
        const WallRecord &record{*path.record};
        const double behind{std::remainder(
            arc_near(record.wall.external, path.last) - record.seam, record.wall.external.arc.back())};
        return tip_of(record, seam + behind);
    };
    // Without infill the seam goes where the nozzle arrives, for the travel alone: whether that of `wall`, whose
    // arrival is known, saves its least travel there, on the way to its path and, where something is printed after
    // that, on from its end.
    const auto saves_travel = [&](const JoinWall &wall) {
        JoinWall anywhere{wall};
        anywhere.forbidden = {};
        const Join join{choose_join({anywhere}, {}, std::numeric_limits<double>::infinity()).joins.front()};
        const std::size_t k{wall.index};
        const std::vector<std::size_t> order{
            order_of(k, firsts[k] ? std::optional<std::size_t>{firsts[k]->path} : std::nullopt)};
        const auto after{std::next(std::find(order.begin(), order.end(), k))};
        const std::optional<Vec2d> next{paths[k].then ? paths[k].then :
            after != order.end() ? std::optional<Vec2d>{paths[*after].first} : std::nullopt};
        double as_set{wall.before + way_to(wall, wall.seam, *wall.arrival).length};
        double moved{join.travel};
        if (next) {
            as_set += (paths[k].last - *next).norm();
            moved += (end_at(paths[k], join.seam) - *next).norm();
        }
        return moved <= as_set - wall.min_gain;
    };
    for (std::size_t k = 0; k < paths.size(); ++k) {
        const WallRecord *record{paths[k].record};
        // Without infill a seam moves only where the wall asks for it. With infill a thin wall keeps its seam, as it
        // shows on both sides.
        if (record == nullptr || !record->joins || (infill ? record->thin : !record->arrives))
            continue;
        if (infill && record->painted) {
            painted = true;
            continue;
        }
        // The path goes to the end of the island's paths where no path is beside it which it would then follow;
        // the infill follows it where nothing but paths comes after it.
        if (infill && !(paths[k].may_come_last && ends_with_path)) {
            apart = true;
            continue;
        }
        JoinWall wall{record->wall};
        wall.index = k;
        if (paths.size() > 1)
            wall.short_start.reset();
        // Where the nozzle comes from to this path: from the path printed before it.
        if (before_paths) {
            firsts[k] = first_for(k);
            const std::optional<std::size_t> first{
                firsts[k] ? std::optional<std::size_t>{firsts[k]->path} : std::nullopt};
            const std::vector<std::size_t> order{order_of(k, first)};
            if (order.front() == k) {
                wall.arrival = before_paths;
            } else {
                wall.arrival = paths[*std::prev(std::find(order.begin(), order.end(), k))].last;
                wall.before = first == order.front() ? firsts[k]->way :
                                                       (paths[order.front()].first - *before_paths).norm();
            }
        }
        // Without infill a wall takes part only where the nozzle arrives at a known place and a seam moved there
        // saves travel: of no other is anything told, its paint included, as its seam would not have moved.
        if (!infill) {
            if (!wall.arrival || !saves_travel(wall))
                continue;
            if (record->painted) {
                painted = true;
                continue;
            }
        }
        walls.push_back(std::move(wall));
    }
    // 'Join layers': the path which is printed first climbs, if nothing else is printed before it. It takes the join
    // of its wall, or one of its own which moves no seam and changes no order.
    const auto climb_on = [&](const std::size_t front) {
        if (!asked)
            return;
        const WallRecord *record{paths[front].record};
        // On the second layer no plan of routes tells where the first one ends. That end is not the place of the
        // nozzle where the order of the islands is known at the export only.
        const std::optional<Vec2d> from{
            position ? position : unknown == ArrivalUnknown::Before ? plan.below_end : std::nullopt};
        if (record == nullptr || record->thin || !record->wall.short_start) {
            no_climb(JoinedPath::Reason::NoLowStart);
        } else if (infill_first || !first_is_path) {
            no_climb(JoinedPath::Reason::OtherFirst);
        } else if (of.shared) {
            no_climb(JoinedPath::Reason::OtherPart);
        } else if (!from) {
            no_climb(join_reason(unknown));
        } else {
            auto found{std::find_if(joins.walls.begin(), joins.walls.end(),
                [record](const WallJoin &join) { return join.external == record->external; })};
            if (found == joins.walls.end()) {
                joins.walls.push_back({of.lines, record->external, record->route, {}});
                found = std::prev(joins.walls.end());
            }
            found->climb = *from;
        }
    };
    Points points;
    for (const ExtrusionOrder::InfillStart &start : starts)
        points.push_back(start.at);
    const JoinChoice choice{walls.empty() ? JoinChoice{} : choose_join(walls, points, records.front()->limit)};

    const ContinuousRoute route{records.empty() ? ContinuousRoute::Off : records.front()->route};
    const auto left_at = [&](const std::optional<Vec2d> &tip) -> std::optional<Vec2d> {
        if (!tip)
            return std::nullopt;
        return infill_first ? *tip : after_infill(layer, *of.island, *tip);
    };
    if (choice.joins.empty()) {
        const std::optional<First> first{first_for(std::nullopt)};
        if (first)
            joins.walls.push_back(first_join(*first));
        if (choice.needed > 0.)
            joins.none.push_back({route, choice.needed, false});
        else if (choice.blocked)
            joins.none.push_back({route, 0., false, true});
        else if (walls.empty() && painted)
            joins.none.push_back({route, 0., true});
        else if (walls.empty() && apart)
            joins.none.push_back({route, 0., false, false, true});
        const std::vector<std::size_t> order{
            order_of(std::nullopt, first ? std::optional<std::size_t>{first->path} : std::nullopt)};
        const std::size_t last{order.back()};
        climb_on(order.front());
        // Without infill, a wall which has a path only with its seam moved is printed as lines, whose end is not
        // known.
        return left_at(ends_with_path && (infill || !of.paths.empty()) ?
                std::optional<Vec2d>{paths[last].last} : std::nullopt);
    }

    const Join &best{choice.joins.front()};
    const std::size_t k{best.wall};
    const WallRecord &record{*paths[k].record};
    const std::optional<First> &first{firsts[k]};
    const std::vector<std::size_t> order{
        order_of(k, first ? std::optional<std::size_t>{first->path} : std::nullopt)};
    if (first && first->path != k)
        joins.walls.push_back(first_join(*first));
    WallJoin join{of.lines, record.external, record.route, {},
        order.front() == k ? before_paths : std::nullopt};
    for (auto other{order.begin()}; *other != k; ++other)
        join.after.push_back(paths[*other].external);
    join.last = infill;
    join.bare = !infill;
    join.from = arrival;
    join.min_gain = record.wall.min_gain;
    const JoinWall &chosen{*std::find_if(walls.begin(), walls.end(),
        [k](const JoinWall &wall) { return wall.index == k; })};
    for (const Join &other : choice.joins) {
        if (other.wall != k || join.tries.size() == JoinTries)
            continue;
        std::optional<ExtrusionOrder::InfillStart> start;
        if (other.start)
            start = starts[*other.start];
        join.tries.push_back({point_at_arc(record.wall.external, other.seam), other.moved, start,
            start ? unscaled(start->at) : *chosen.arrival, other.beside});
    }
    joins.walls.push_back(std::move(join));
    climb_on(order.front());

    if (best.start)
        if (const auto run{ExtrusionOrder::infill_run(layer, *of.island, starts[*best.start])})
            return unscaled(run->last);
    if (!ends_with_path)
        return std::nullopt;
    return left_at(order.back() == k ? end_at(paths[k], best.seam) : paths[order.back()].last);
}

// The joins of one layer, above the first, with its plan `plan`. `position`, `unknown`: where the nozzle comes from
// to it; those of the layer above on return.
LayerJoins choose_on_layer(
    const Print &print,
    const PrintObject &object,
    const std::size_t i,
    const LayerResult &plan,
    std::optional<Vec2d> &position,
    ArrivalUnknown &unknown,
    const HeldSeams &held = {}
)
{
    LayerJoins result;
    // The nozzle's way from layer to layer is that of one part, printed by one extruder.
    std::size_t copies{0};
    for (const PrintObject *of_print : print.objects())
        copies += of_print->instances().size();
    // What makes it so that this is not the case, on every layer.
    std::optional<ArrivalUnknown> together;
    if (copies > 1 && !print.config().complete_objects.value)
        together = ArrivalUnknown::Objects;
    else if (print.extruders().size() > 1 || print.has_wipe_tower())
        together = ArrivalUnknown::Extruders;
    const std::optional<ArrivalUnknown> hidden{together ? together : printed_between(print, object, i)};
    if (hidden) {
        position.reset();
        unknown = *hidden;
    }
    result.position = position;
    result.unknown = unknown;
    const Layer &layer{*object.layers()[i]};
    const bool ironed{std::any_of(layer.regions().begin(), layer.regions().end(), [](const LayerRegion *region) {
        const ExtrusionEntityCollection fills{region->fills().flatten()};
        return std::any_of(fills.entities.begin(), fills.entities.end(),
            [](const ExtrusionEntity *fill) { return fill->role() == ExtrusionRole::Ironing; });
    })};
    // The slices are printed one after another, the islands of one slice in an order which is only known at
    // the export.
    bool first_island{true};
    for (const std::size_t slice : layer.print_order()) {
        const bool several{layer.lslices_ex[slice].islands.size() != 1};
        for (const LayerIsland &island : layer.lslices_ex[slice].islands) {
            const PrintedIsland printed{printed_island(layer, island, plan)};
            if (several || printed.shared) {
                position.reset();
                unknown = hidden.value_or(ArrivalUnknown::Areas);
            }
            position = join_island(print, layer, printed, position, unknown, result, held, plan, first_island);
            first_island = false;
            unknown = several || printed.shared ? ArrivalUnknown::Areas :
                ironed                          ? ArrivalUnknown::Ironing :
                                                  ArrivalUnknown::Before;
            if (several || printed.shared || ironed)
                position.reset();
        }
    }
    return result;
}

std::vector<LayerJoins> choose_joins(
    const Print &print,
    const PrintObject &object,
    const std::vector<LayerResult> &plans, // of the layers, without joins
    const std::function<void()> &throw_if_canceled
)
{
    std::vector<LayerJoins> result(plans.size());
    // Where the nozzle is, mm in the object, and, while that is not known, why.
    std::optional<Vec2d> position;
    ArrivalUnknown unknown{ArrivalUnknown::Before};
    for (std::size_t i = 1; i < plans.size(); ++i) {
        throw_if_canceled();
        result[i] = choose_on_layer(print, object, i, plans[i], position, unknown);
    }
    return result;
}

// The islands of a layer with their walls, in the order of the layer.
template<typename Function> void for_each_walls(const Layer &layer, const Function &of)
{
    for (const LayerSlice &slice : layer.lslices_ex)
        for (const LayerIsland &island : slice.islands) {
            const LayerRegion *holder{layer.regions()[island.perimeters.region()]};
            for (const std::uint32_t index : island.perimeters)
                if (const auto *lines{dynamic_cast<const ExtrusionEntityCollection *>(holder->perimeters().entities[index])};
                    lines != nullptr && !lines->empty())
                    of(island, *holder, *lines);
        }
}

// ---- The seam of the layer below ----

// What is known of one outer closed line of a layer, for holding its seam.
struct OuterAt
{
    const ExtrusionEntityCollection *lines; // of its island's walls
    const LayerRegion *holder;
    WallChoice choice;
    bool infill; // its island has infill
    bool holds;  // its seam is held: no infill, 'Same as the layer below', and nothing refuses the island
};

// All outer closed lines of a layer.
struct LayerOuter
{
    std::vector<OuterLine> lines;
    std::vector<OuterAt> of; // the same ones
};

LayerOuter outer_lines(const Layer &layer, const LoweredChecks &checks)
{
    LayerOuter result;
    for_each_walls(layer,
        [&](const LayerIsland &island, const LayerRegion &holder, const ExtrusionEntityCollection &lines) {
            const WallChoice choice{choice_of(layer, holder, lines)};
            const bool infill{!ExtrusionOrder::infill_starts(layer, island, Point{0, 0}).empty()};
            const bool holds{!infill && holds_seam(choice) &&
                setting_refusals(choice, holder.region(), layer.object_config(), !holder.arachne_3d_walls()).empty() &&
                !island_refusal(layer, holder.region(), fills_of(layer, lines), checks)};
            for (const ExtrusionEntity *line : lines.entities)
                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                    loop != nullptr && HoleWalls::is_outer_line(*loop)) {
                    result.lines.push_back(
                        {loop, loop->is_clockwise(), loop->paths.front().width(), choice.tuning.seam_below_reach});
                    result.of.push_back({&lines, &holder, choice, infill, holds});
                }
        });
    return result;
}

// Where the outer lines of a layer have their seams as `result` prints it, one for each line of `outer`; nothing
// where that is not known.
std::vector<std::optional<Vec2d>> seams_of(
    const Layer &layer,
    const LayerOuter &outer,
    const LayerResult &result,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements
)
{
    const auto contains = [](const auto &lines, const ExtrusionEntity *line) {
        return std::find(lines.begin(), lines.end(), line) != lines.end();
    };
    const auto nearest = [](const ExtrusionLoop &loop, const Vec2d &point) {
        return nearest_on(loop_line(loop, loop.is_clockwise()), point).first;
    };
    std::vector<std::optional<Vec2d>> seams(outer.lines.size());
    for (std::size_t k = 0; k < outer.lines.size(); ++k) {
        const ExtrusionLoop *loop{outer.lines[k].loop};
        const OuterAt &at{outer.of[k]};
        const auto route{std::find_if(result.routes.begin(), result.routes.end(),
            [&](const Route &of) { return contains(of.members, loop) || contains(of.joined, loop); })};
        if (route != result.routes.end()) {
            if (route->members.back() == loop)
                seams[k] = route->seam;
            // The hole's line of a thin wall: where its two sides meet at the seam.
            else if (route->mode == ContinuousRoute::HalfHeight && contains(route->members, loop) && route->seam)
                seams[k] = nearest(*loop, *route->seam);
            continue;
        }
        if (const auto held{result.held_starts.find(loop)}; held != result.held_starts.end()) {
            seams[k] = unscaled(held->second);
            continue;
        }
        // A hole which waits for the infill starts where the infill line meets it.
        for (const auto &[island, visits] : result.visits)
            for (const HoleVisit &visit : visits)
                for (const PrintedLine &line : visit.lines)
                    if (line.entity == loop)
                        seams[k] = nearest(*loop, unscaled(visit.stop.point));
        // With the nearest seam a line on its own starts nearest to the nozzle, which only the export knows.
        if (seams[k] || lines_placed_at_export(layer))
            continue;
        // As does a hole which the export itself lets wait.
        const bool planned{std::any_of(result.orders.begin(), result.orders.end(),
                               [&](const auto &of) { return contains(of.first, at.lines); }) ||
            std::any_of(result.routes.begin(), result.routes.end(),
                [&](const Route &of) { return contains(at.lines->entities, of.members.back()); })};
        if (outer.lines[k].hole && at.infill && at.choice.hole_walls != HoleWallsOrder::BeforeInfill && !planned)
            continue;
        seams[k] =
            seam_start(layer, at.holder->region(), *loop, seam_placer, prefer_clockwise_movements).point;
    }
    return seams;
}

// The seams of a layer before it is finished, from those of its plan `plain` without joins: a held or joined seam is
// at the first place at which it is tried, and the hole's line of a thin wall follows it. A wall which has no path
// without joins rarely gets one with its seam moved: its join is not counted on.
void estimate_seams(std::vector<std::optional<Vec2d>> &seams, const LayerOuter &outer, const LayerJoins &joins,
    const LayerResult &plain)
{
    for (std::size_t k = 0; k < outer.lines.size(); ++k) {
        const ExtrusionLoop *loop{outer.lines[k].loop};
        if (const auto held{joins.held.find(loop)}; held != joins.held.end())
            seams[k] = held->second.tries.front();
        const bool routed{std::any_of(plain.routes.begin(), plain.routes.end(), [loop](const Route &route) {
            return std::find(route.members.begin(), route.members.end(), loop) != route.members.end();
        })};
        for (const WallJoin &join : joins.walls)
            if (join.external == loop && !join.tries.empty() && routed)
                seams[k] = join.tries.front().seam;
    }
    const auto at = [&outer](const ExtrusionLoop *loop) {
        std::size_t k{0};
        while (k < outer.lines.size() && outer.lines[k].loop != loop)
            ++k;
        return k;
    };
    for (const Route &route : plain.routes) {
        const std::size_t contour{at(route.members.back())};
        if (route.mode != ContinuousRoute::HalfHeight || contour == outer.lines.size() || !seams[contour])
            continue;
        for (const ExtrusionLoop *line : route.members)
            if (const std::size_t k{at(line)}; line != route.members.back() && k < outer.lines.size())
                seams[k] = nearest_on(loop_line(*line, line->is_clockwise()), *seams[contour]).first;
    }
}

// The held lines of a layer which no path of `result` holds and which do not wait for the infill: they are printed
// on their own, starting at their held places (Planner::held_start()). The inner lines of their walls, printed before
// and after the outer one, move with it: each starts as far along from there as the seam settings put it from the
// outer line's place, so staggered and offset inner seams stay so.
void hold_lines_on_their_own(
    const Layer &layer,
    const LayerOuter &outer,
    const LayerJoins &joins,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    LayerResult &result
)
{
    result.held_starts.clear();
    // Whether a line is in a path or in a hole set which waits.
    const auto taken = [&result](const ExtrusionLoop *loop) {
        const auto contains = [loop](const auto &lines) {
            return std::find(lines.begin(), lines.end(), loop) != lines.end();
        };
        return std::any_of(result.routes.begin(), result.routes.end(),
                   [&](const Route &of) { return contains(of.members) || contains(of.joined); }) ||
            std::any_of(result.visits.begin(), result.visits.end(), [loop](const auto &of) {
                return std::any_of(of.second.begin(), of.second.end(), [loop](const HoleVisit &visit) {
                    return std::any_of(visit.lines.begin(), visit.lines.end(),
                        [loop](const PrintedLine &line) { return line.entity == loop; });
                });
            });
    };
    std::map<const ExtrusionEntityCollection *, WallSearch> searched; // the walls of the islands
    for (std::size_t k = 0; k < outer.lines.size(); ++k) {
        const ExtrusionLoop *loop{outer.lines[k].loop};
        const auto held{joins.held.find(loop)};
        // A seam held only for a change inside a thin wall is not held on a line of its own.
        if (held == joins.held.end() || held->second.only_joined || taken(loop))
            continue;
        const Vec2d &at{held->second.tries.front()};
        result.held_starts.emplace(loop, Point::new_scale(at.x(), at.y()));
        const auto [search, made]{searched.try_emplace(outer.of[k].lines)};
        if (made)
            search->second = find_walls(*outer.of[k].lines, layer.height);
        const PrintRegion &region{outer.of[k].holder->region()};
        const SeamStart seam{seam_start(layer, region, *loop, seam_placer, prefer_clockwise_movements)};
        const auto start_beside = [&](const std::vector<const ExtrusionLoop *> &wall) {
            if (std::find(wall.begin(), wall.end(), loop) == wall.end())
                return;
            for (const ExtrusionLoop *line : wall)
                if (!HoleWalls::is_outer_line(*line) && !taken(line)) {
                    const SeamStart own{seam_start(layer, region, *line, seam_placer, prefer_clockwise_movements)};
                    const LoopLine inner{loop_line(*line, own.clockwise)};
                    const double moved{nearest_on(inner, at).second - nearest_on(inner, seam.point).second};
                    double arc{std::fmod(nearest_on(inner, own.point).second + moved, inner.arc.back())};
                    if (arc < 0.)
                        arc += inner.arc.back();
                    const Vec2d start{point_at_arc(inner, arc)};
                    result.held_starts.emplace(line, Point::new_scale(start.x(), start.y()));
                }
        };
        for (const Wall &wall : search->second.walls)
            start_beside(wall.loops);
        for (const std::vector<const ExtrusionLoop *> &chain : search->second.refused_chains)
            start_beside(chain);
        // It is told as a held path is.
        const LoopLine line{loop_line(*loop, seam.clockwise)};
        Findings &findings{result.findings[outer.of[k].choice.route]};
        if (held->second.off && (at - held->second.place).norm() > HoldWarnDistance) {
            double &mm{findings.hold_failed[held->second.off->first]};
            mm = std::max(mm, held->second.off->second);
        }
        findings.held = std::max(findings.held.value_or(0.),
            std::abs(std::remainder(
                nearest_on(line, at).second - nearest_on(line, seam.point).second, line.arc.back())));
    }
}

struct LayerHeld
{
    HeldSeams held;
    std::vector<HoldFailed> failed;
};

// The seams which a layer holds where the layer below has its seams at `seams_below` (DESIGN-02 and -03).
LayerHeld held_on_layer(
    const PrintObject &object,
    const std::size_t layer_index,
    const LayerOuter &above,
    const LayerOuter &below,
    const std::vector<LinePair> &pairs,
    const std::vector<std::optional<Vec2d>> &seams_below,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements
)
{
    const Layer &layer{*object.layers()[layer_index]};
    const std::vector<Held> places{held_places(above.lines, below.lines, pairs, seams_below)};
    // The thin walls of the layer; looked for where a hole of an island which holds is painted.
    std::optional<WallSearch> thin;
    LayerHeld result;
    for (std::size_t k = 0; k < above.lines.size(); ++k) {
        const OuterAt &at{above.of[k]};
        if (!at.holds)
            continue;
        const ExtrusionLoop &loop{*above.lines[k].loop};
        const auto fail = [&](const HoldFailure cause, const double mm = 0.) {
            result.failed.push_back({&loop, at.choice.route, cause, mm});
        };
        if (places[k].unknown)
            fail(HoldFailure::Unknown);
        if (!places[k].place)
            continue;
        const Vec2d &place{*places[k].place};
        const PrintRegion &region{at.holder->region()};
        const SeamStart seam{seam_start(layer, region, loop, seam_placer, prefer_clockwise_movements)};
        std::function<bool(const Vec2d &)> paint{seam.blocked};
        std::optional<Vec2d> painted{seam.painted ? std::optional<Vec2d>{seam.point} : std::nullopt};
        // Of a thin wall the other side shows too: its paint counts, as in plan_wall().
        const bool painted_hole{!above.lines[k].hole && [&]() {
            for (std::size_t j = 0; j < above.lines.size(); ++j)
                if (above.of[j].lines == at.lines && above.lines[j].hole &&
                    (seam_placer.seam_painted(&layer, *above.lines[j].loop) ||
                        seam_placer.blocked_places(&layer, *above.lines[j].loop)))
                    return true;
            return false;
        }()};
        if (painted_hole) {
            if (!thin)
                thin = find_thin_walls(object, layer_index, seam_placer);
            for (const Wall &wall : thin->walls) {
                if (!wall.two_externals || wall.loops.back() != &loop)
                    continue;
                const ExtrusionLoop &hole{*wall.loops.front()};
                if (auto other{seam_placer.blocked_places(&layer, hole)})
                    paint = paint ?
                        [first = paint, other](const Vec2d &point) { return first(point) || other(point); } :
                        other;
                if (const std::optional<Point> on{seam_placer.painted_seam(&layer, &region, hole,
                        Seams::Offset::prints_reversed(hole, prefer_clockwise_movements))};
                    on && !painted)
                    painted = nearest_on(loop_line(loop, seam.clockwise), unscaled(*on)).first;
            }
        }
        // A painted seam stays where it is painted.
        if (painted) {
            if ((*painted - place).norm() > HoldWarnDistance)
                fail(HoldFailure::Painted);
            continue;
        }
        const LoopLine line{loop_line(loop, seam.clockwise)};
        const Shape shape{shape_of(at.choice)};
        std::function<bool(double)> forbidden;
        if (paint)
            forbidden = [&line, &paint, &shape](const double arc) {
                return stretch_blocked(line, arc - shape.link, arc + shape.ramp + shape.link, paint);
            };
        const HeldTries tries{held_tries(line, nearest_on(line, place).second, nearest_on(line, seam.point).second,
            at.choice.limits.seam, shape.link, forbidden)};
        if (tries.blocked) {
            fail(HoldFailure::Blocked);
        } else if (tries.arcs.empty()) {
            fail(HoldFailure::Limit, tries.needed);
        } else {
            HeldSeam &held{result.held[&loop]};
            const double at_place{nearest_on(line, place).second}, length{line.arc.back()};
            const auto apart = [length](const double a, const double b) {
                return std::abs(std::remainder(a - b, length));
            };
            if (apart(tries.arcs.front(), tries.first) > EPSILON)
                held.off = {HoldFailure::Limit, apart(tries.first, nearest_on(line, seam.point).second)};
            else if (apart(tries.first, at_place) > HoldWarnDistance)
                held.off = {HoldFailure::BlockedThere, 0.};
            held.place = nearest_on(line, place).first;
            for (const double arc : tries.arcs)
                held.tries.push_back(point_at_arc(line, arc));
        }
    }
    return result;
}

// Whether a layer which was finished with `used` can stay as it is where the layer below asks for `now`.
bool same_holds(const LayerJoins &used, const LayerHeld &now)
{
    const auto close = [](const Vec2d &a, const Vec2d &b) { return (a - b).norm() <= HoldSame; };
    if (used.held.size() != now.held.size() ||
        !std::equal(used.failed.begin(), used.failed.end(), now.failed.begin(), now.failed.end(),
            [](const HoldFailed &a, const HoldFailed &b) {
                return a.line == b.line && a.cause == b.cause && std::abs(a.mm - b.mm) <= HoldSame;
            }))
        return false;
    return std::all_of(now.held.begin(), now.held.end(), [&](const auto &of) {
        const auto was{used.held.find(of.first)};
        return was != used.held.end() && close(was->second.place, of.second.place) &&
            std::equal(was->second.tries.begin(), was->second.tries.end(), of.second.tries.begin(),
                of.second.tries.end(), close);
    });
}

// choose_joins() where seams are held: each layer holds them from the layer below as far as that is known.
std::vector<LayerJoins> choose_held_joins(
    const Print &print,
    const PrintObject &object,
    const std::vector<LayerResult> &plans, // of the layers, without joins
    const std::vector<LayerOuter> &outer,
    const std::vector<std::vector<LinePair>> &pairs,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const std::function<void()> &throw_if_canceled
)
{
    std::vector<LayerJoins> result(plans.size());
    std::optional<Vec2d> position;
    ArrivalUnknown unknown{ArrivalUnknown::Before};
    for (std::size_t i = 1; i < plans.size(); ++i) {
        throw_if_canceled();
        std::vector<std::optional<Vec2d>> below{
            seams_of(*object.layers()[i - 1], outer[i - 1], plans[i - 1], seam_placer, prefer_clockwise_movements)};
        estimate_seams(below, outer[i - 1], result[i - 1], plans[i - 1]);
        LayerHeld holds{held_on_layer(object, i, outer[i], outer[i - 1], pairs[i], below, seam_placer,
            prefer_clockwise_movements)};
        result[i] = choose_on_layer(print, object, i, plans[i], position, unknown, holds.held);
        result[i].held = std::move(holds.held);
        result[i].failed = std::move(holds.failed);
    }
    return result;
}

// `layer_index` is the position in PrintObject::layers(). `joins`: where the walls of the layer are to join.
LayerResult plan_layer_with(
    const PrintObject &object,
    const std::size_t layer_index,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered,
    const std::vector<WallJoin> &joins,
    const bool record, // what choose_joins() needs
    const HoleSplit *split = nullptr, // hole sets which wait: their lines are taken out of the orders
    const HeldSeams *held = nullptr   // the seams which are held
)
{
    const Layer &layer{*object.layers()[layer_index]};
    LayerResult result;
    result.recording = record;
    if (lowered != nullptr && lowered->climbs)
        result.ask = !lowered->climbs(object, layer_index);
    if (result.ask && layer_index == 1)
        result.below_end = end_of_first_layer(object, seam_placer, prefer_clockwise_movements);
    if (split != nullptr)
        for (const HoleIsland &island : *split)
            for (const HoleCandidate &candidate : island.sets)
                for (const ExtrusionEntity *line : candidate.set.lines)
                    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                        loop != nullptr && HoleWalls::is_outer_line(*loop))
                        result.hole_externals.insert(loop);

    // STEP-49: each island takes the settings of its region. One whose route is off takes no part: no walls,
    // no reasons, no order, no halves. One which its settings refuse is counted and takes no part either.
    std::vector<Island> islands;
    for (const LayerRegion *layer_region : layer.regions())
        for (const ExtrusionEntity *entity : layer_region->perimeters().entities) {
            const auto *lines{dynamic_cast<const ExtrusionEntityCollection *>(entity)};
            if (lines == nullptr || lines->empty())
                continue;
            const WallChoice choice{choice_of(layer, *layer_region, *lines)};
            // STEP-50: of the route which is used, or of the one which is not, if the used one is off.
            if (const std::optional<WallChoice> other{smaller_part_choice(layer, *lines, choice)})
                result.findings[choice.route != ContinuousRoute::Off ? choice.route : other->route].covered = true;
            if (choice.route == ContinuousRoute::Off)
                continue;
            const std::vector<Reason> refusals{setting_refusals(
                choice, layer_region->region(), layer.object_config(), !layer_region->arachne_3d_walls())};
            if (refusals.empty())
                islands.push_back({lines, layer_region, choice});
            else
                result.findings[choice.route].reasons.insert(refusals.begin(), refusals.end());
        }
    if (islands.empty())
        return result;

    std::vector<WallSearch> searches;
    // The externals which head a wall with one visible side.
    std::unordered_set<const ExtrusionLoop *> heads;
    for (const Island &island : islands) {
        result.findings[island.choice.route]; // every route has its report
        searches.push_back(find_walls(*island.lines, layer.height));
        for (const Wall &wall : searches.back().walls)
            if (!wall.two_externals)
                heads.insert(wall.loops.back());
    }

    // What the walls of each island ask of its order.
    std::vector<IslandWalls> walls_of(islands.size());
    // The routes of each island, by their index in result.routes.
    std::vector<std::vector<std::size_t>> routes_of(islands.size());
    const auto island_holding = [&islands](const ExtrusionLoop *loop) {
        const auto found{std::find_if(islands.begin(), islands.end(), [loop](const Island &island) {
            const ExtrusionEntitiesPtr &lines{island.lines->entities};
            return std::find(lines.begin(), lines.end(), loop) != lines.end();
        })};
        return std::size_t(found - islands.begin());
    };
    const auto keep = [&](const std::vector<const ExtrusionLoop *> &loops) {
        for (const ExtrusionLoop *loop : loops)
            if (const std::size_t island{island_holding(loop)}; island < islands.size())
                walls_of[island].kept.push_back(loop);
    };
    const auto findings_of = [&](const std::size_t island) -> Findings & {
        return result.findings[islands[island].choice.route];
    };
    // In Half height the lines of a wall without a path are printed in halves around its external; in the other
    // modes such a wall is printed as it is.
    const auto halves_without_path = [&islands](const std::size_t island) {
        return islands[island].choice.route == ContinuousRoute::HalfHeight;
    };
    // A wall that is not taken: counted, and kept as it is where the mode or the reason asks it.
    const auto refuse = [&](const std::size_t island, const WallIssue issue,
                            const std::vector<const ExtrusionLoop *> &externals,
                            const std::vector<const ExtrusionLoop *> &chain) {
        const std::optional<Reason> reason{reason_of(issue, externals, layer)};
        if (reason)
            findings_of(island).reasons.insert(*reason);
        if (!halves_without_path(island) || reason == Reason::Overhang || reason == Reason::FuzzySkin)
            keep(chain);
    };
    // The externals of the walls whose own search says what is past a limit, or which are refused for another reason:
    // the notes of extend_at_seam() are not asked for them.
    std::unordered_set<const ExtrusionLoop *> judged;
    const auto join_on = [&joins](const ExtrusionLoop *external) -> const WallJoin * {
        const auto found{std::find_if(joins.begin(), joins.end(),
            [external](const WallJoin &join) { return join.external == external; })};
        return found == joins.end() ? nullptr : &*found;
    };
    const auto held_on = [held](const ExtrusionLoop *external) -> const HeldSeam * {
        if (held == nullptr)
            return nullptr;
        const auto found{held->find(external)};
        return found == held->end() ? nullptr : &found->second;
    };
    const auto plan = [&](const Wall &wall, const std::size_t island, const bool report_no_path) {
        const std::size_t routes{result.routes.size()};
        Beyond beyond;
        const WallJoin *join{join_on(wall.loops.back())};
        const Outcome outcome{plan_wall(wall, islands[island], layer, seam_placer, prefer_clockwise_movements,
            lowered, report_no_path, result, beyond, join, held_on(wall.loops.back()))};
        if (outcome == Outcome::Refused || beyond.seam > 0. || beyond.hidden > 0. || beyond.at_paint > 0.)
            judged.insert(wall.loops.back());
        if (outcome == Outcome::Routed)
            routes_of[island].push_back(routes);
        // STEP-46: in Half height + half loops a wall whose link fits nowhere is printed in halves too.
        else if (outcome == Outcome::Refused ||
            !(halves_without_path(island) ||
                (outcome == Outcome::NoFit && islands[island].choice.route == ContinuousRoute::HalfHeightHalfLoops)))
            keep(wall.loops);
        return outcome;
    };
    const auto is_fuzzy = [&layer](const std::vector<const ExtrusionLoop *> &externals) {
        return reason_of(WallIssue::NotNested, externals, layer) == Reason::FuzzySkin;
    };

    // Thin walls first: their loops are not looked at again below. Such a wall belongs to the island of its
    // contour; without a route there it is not looked at.
    const WallSearch thin{find_thin_walls(object, layer_index, seam_placer)};
    std::unordered_set<const ExtrusionLoop *> thin_loops;
    for (std::size_t i = 0; i < thin.refused.size(); ++i) {
        const std::vector<const ExtrusionLoop *> &chain{thin.refused_chains[i]};
        const std::size_t island{island_holding(chain.back())};
        if (island == islands.size())
            continue;
        // Thin only here: both sides are walls of their own all the way round, and are taken as such.
        if (thin.refused[i].second == WallIssue::NotNested && heads.count(chain.front()) != 0 &&
            heads.count(chain.back()) != 0)
            continue;
        // STEP-44: in Half height such a wall is taken from its two sides, if it has an internal loop to take.
        if (halves_without_path(island) && thin.refused[i].second == WallIssue::NotNested &&
            !is_fuzzy({chain.front(), chain.back()}) &&
            std::any_of(chain.begin(), chain.end(),
                [](const ExtrusionLoop *loop) { return !loop->paths.front().role().is_external(); }))
            continue;
        thin_loops.insert(chain.begin(), chain.end());
        refuse(island, thin.refused[i].second, {chain.front(), chain.back()}, chain);
    }
    for (const Wall &wall : thin.walls) {
        const std::size_t island{island_holding(wall.loops.back())};
        if (island == islands.size())
            continue;
        // STEP-44: Half height takes a thin wall without a path from one side, below.
        bool taken{true};
        // One path cannot be in two islands.
        if (in_one_island(wall, islands)) {
            const Outcome outcome{plan(wall, island, !halves_without_path(island))};
            taken = !halves_without_path(island) || outcome == Outcome::Routed || outcome == Outcome::Refused;
            // STEP-46: its second outer perimeter waits for the lowered moves of the halves.
            if (outcome == Outcome::NoFit && islands[island].choice.route == ContinuousRoute::HalfHeightHalfLoops) {
                walls_of[island].hole_last.push_back(wall.loops.front());
                findings_of(island).other_side = true;
            }
        } else if (halves_without_path(island)) {
            taken = false;
        } else {
            findings_of(island).reasons.insert(Reason::NotNested);
            keep(wall.loops);
        }
        if (taken)
            thin_loops.insert(wall.loops.begin(), wall.loops.end());
    }
    const auto is_thin = [&thin_loops](const ExtrusionLoop *loop) { return thin_loops.count(loop) != 0; };

    for (std::size_t i = 0; i < islands.size(); ++i) {
        const Island &island{islands[i]};
        const PrintRegion &region{island.holder->region()};
        if (halves_without_path(i)) {
            // STEP-44: a wall with two externals which is not one path is taken from its contour's side. The
            // other external waits until all lowered moves of the island are done.
            for (Wall &wall : searches[i].walls) {
                if (!wall.two_externals || std::any_of(wall.loops.begin(), wall.loops.end(), is_thin) ||
                    is_fuzzy({wall.loops.front(), wall.loops.back()}) || wall_refusal(wall, layer, island.choice))
                    continue;
                walls_of[i].hole_last.push_back(wall.loops.front());
                findings_of(i).other_side = true;
                wall.loops.erase(wall.loops.begin());
                wall.two_externals = false;
                wall.all_round = wall.loops.size();
            }
            // STEP-42.
            const Shape shape{shape_of(island.choice)};
            extend_at_seam(
                searches[i], *island.lines, layer.height,
                [&](const ExtrusionLoop &external) {
                    SeamStart seam{seam_start(layer, region, external, seam_placer, prefer_clockwise_movements)};
                    // The lines which are beside each other are those where the join is.
                    if (const WallJoin *join{join_on(&external)}; join != nullptr && !join->tries.empty())
                        seam.point = join->tries.front().seam;
                    else if (const HeldSeam *at{held_on(&external)};
                             at != nullptr && !(join != nullptr && join->visit))
                        seam.point = at->tries.front();
                    return seam;
                },
                shape.link, shape.ramp, thin_loops, island.choice.limits);
        }
        std::vector<const ExtrusionLoop *> alone;
        for (std::size_t k = 0; k < searches[i].refused.size(); ++k) {
            const auto &[loop, issue]{searches[i].refused[k]};
            if (!is_thin(loop)) {
                refuse(i, issue, {loop}, searches[i].refused_chains[k]);
                if (issue == WallIssue::SingleLoop)
                    alone.push_back(loop);
            }
        }
        // The warning only: single externals which are in fact a wall of two with gap fill between them.
        if (gap_fill_between(alone, fills_of(layer, *island.lines).entities))
            findings_of(i).reasons.insert(Reason::TwoExternalsOnly);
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
            if (const std::optional<Reason> reason{halves_without_path(i) ?
                    wall_refusal(wall, layer, island.choice) : std::nullopt}) {
                findings_of(i).reasons.insert(*reason);
                keep(wall.loops);
            } else {
                refuse(i, WallIssue::NotNested, {wall.loops.front(), wall.loops.back()}, wall.loops);
            }
        }
        for (const OutOfReach &note : searches[i].out_of_reach) {
            Wall with_line; // the external, and the line which would have joined it
            with_line.loops = {note.line, note.external};
            with_line.all_round = 1;
            // Without the limit such a wall would have no path either.
            if (judged.count(note.external) == 0 && !all_round_refusal(with_line, layer, island.choice) &&
                !island_refusal(layer, region, fills_of(layer, *island.lines), *lowered))
                add_beyond(findings_of(i).beyond, note.beyond);
        }
    }
    std::vector<bool> given_up(result.routes.size(), false);
    // STEP-54, in the modes without lowered moves; those of both Half heights are joined when their paths are chosen.
    for (std::size_t i = 0; i < islands.size(); ++i)
        if (!prints_half_heights(islands[i].choice.route))
            join_small_loops(small_loops_to_join(layer, *islands[i].lines, *islands[i].holder, islands[i].choice.route,
                islands[i].choice.tuning.max_overhang_length,
                walls_of[i].kept, result), routes_of[i], given_up, layer, std::nullopt, 0., result);
    if (lowered != nullptr) {
        std::vector<OrderedIsland> ordered;
        for (std::size_t i = 0; i < islands.size(); ++i)
            if (prints_half_heights(islands[i].choice.route)) {
                ordered.push_back({islands[i].lines, islands[i].holder, islands[i].choice.route,
                    fills_of(layer, *islands[i].lines), &walls_of[i], &routes_of[i]});
                ordered.back().longest_overhang = islands[i].choice.tuning.max_overhang_length;
            }
        order_layer(std::move(ordered), layer, *lowered, given_up, result);
    }
    // Hole sets which wait are taken out of the order of their island; the order of the other lines stays.
    if (split != nullptr)
        for (const HoleIsland &island : *split) {
            std::vector<std::vector<PrintedLine>> &taken{result.taken[island.lines]};
            taken.assign(island.sets.size(), {});
            const auto order{std::find_if(result.orders.begin(), result.orders.end(), [&island](const auto &of) {
                return std::find(of.first.begin(), of.first.end(), island.lines) != of.first.end();
            })};
            if (order != result.orders.end() && order->first.size() > 1) {
                result.shared.insert(island.lines);
                continue;
            }
            for (std::size_t k = 0; k < island.sets.size(); ++k) {
                const std::vector<const ExtrusionEntity *> &lines{island.sets[k].set.lines};
                if (order == result.orders.end()) {
                    for (const ExtrusionEntity *line : lines)
                        taken[k].push_back({line, Part::Whole, nullptr});
                    continue;
                }
                std::vector<PrintedLine> &printed{order->second};
                const auto rest{std::stable_partition(printed.begin(), printed.end(), [&lines](const PrintedLine &line) {
                    return std::find(lines.begin(), lines.end(), line.entity) == lines.end();
                })};
                taken[k].assign(rest, printed.end());
                printed.erase(rest, printed.end());
            }
        }
    if (result.recording && !lines_placed_at_export(layer))
        for (const auto &[collections, order] : result.orders) {
            // As in printed_island(): the halves of a carrier are lines, not a path.
            const auto is_path = [&result](const PrintedLine &line) {
                return line.part == Part::Whole && std::any_of(result.routes.begin(), result.routes.end(),
                    [&line](const Route &of) { return of.carrier == line.entity; });
            };
            bool first{true};
            for (std::size_t i = 0; i < order.size(); ++i) {
                if (!is_path(order[i]))
                    continue;
                if (first && i > 0 && order[i - 1].region != nullptr)
                    result.lines_end.emplace(order[i].entity, tip_of_line(*order[i - 1].entity, false, layer,
                        *order[i - 1].region, seam_placer, prefer_clockwise_movements));
                first = false;
                if (i + 1 < order.size() && order[i + 1].region != nullptr && !is_path(order[i + 1]))
                    result.lines_next.emplace(order[i].entity, tip_of_line(*order[i + 1].entity, true, layer,
                        *order[i + 1].region, seam_placer, prefer_clockwise_movements));
            }
        }
    count_routes(given_up, result);
    if (lowered != nullptr)
        leave_out_scarfs(layer, *lowered, seam_placer, prefer_clockwise_movements, result);
    // The inner perimeters left out of a route are then those of the separate lines, which have their warning.
    for (auto &[route, findings] : result.findings)
        if (findings.separate)
            findings.reasons.erase(Reason::OuterOnly);
    return result;
}

// The lines in the paths of a layer; of one island's lines only, where they are given.
std::size_t routed_lines(const LayerResult &result, const ExtrusionEntityCollection *of = nullptr)
{
    std::size_t count{0};
    for (const Route &route : result.routes)
        if (of == nullptr ||
            std::find(of->entities.begin(), of->entities.end(), route.members.back()) != of->entities.end())
            count += route.members.size() + route.joined.size();
    return count;
}

// Whether the plan with a join prints the island in the order for which the join was chosen.
// A join which is there for its climb alone: no seam and no order follow from it.
bool climb_only(const WallJoin &join)
{
    return join.climb && join.tries.empty() && !join.arrival && !join.first && !join.last && !join.visit;
}

// Whether the path of the wall `external` is the first thing which is printed of its island.
bool printed_first(const LayerResult &result, const WallJoin &join)
{
    const auto route{std::find_if(result.routes.begin(), result.routes.end(),
        [&join](const Route &of) { return of.members.back() == join.external; })};
    if (route == result.routes.end())
        return true;
    for (const auto &[collections, order] : result.orders)
        if (std::find(collections.begin(), collections.end(), join.lines) != collections.end())
            return !order.empty() && order.front().part == Part::Whole && order.front().entity == route->carrier;
    return true;
}

bool holds(const LayerResult &result, const WallJoin &join)
{
    if (climb_only(join))
        return true;
    const auto route{std::find_if(result.routes.begin(), result.routes.end(),
        [&join](const Route &of) { return of.members.back() == join.external; })};
    if (route == result.routes.end())
        return true; // it has no path: nothing of the order depends on it
    for (const auto &[collections, order] : result.orders) {
        if (std::find(collections.begin(), collections.end(), join.lines) == collections.end())
            continue;
        const auto at{std::find_if(order.begin(), order.end(), [&](const PrintedLine &line) {
            return line.part == Part::Whole && line.entity == route->carrier;
        })};
        if (join.last && (at == order.end() || std::next(at) != order.end()))
            return false;
        // Where the path starts, or ends without infill, was chosen by what is printed before it.
        if (!join.arrival && join.last)
            return true;
        if (at == order.end())
            return false;
        // The paths before it are those of the choice; lines on their own do not count.
        std::size_t before{0};
        for (auto line{order.begin()}; line != at; ++line) {
            const auto other{std::find_if(result.routes.begin(), result.routes.end(),
                [&](const Route &of) { return of.carrier == line->entity; })};
            if (other == result.routes.end())
                continue;
            if (before == join.after.size() || other->members.back() != join.after[before])
                return false;
            ++before;
        }
        return before == join.after.size();
    }
    return true;
}

// The way of the nozzle through an island in the order in which `result` prints it, coming from `from`: between
// its lines and paths, not along them, mm. Nothing where the plan has no order for the island, or one path or
// line alone in it: there is nothing to weigh against the way to it then.
std::optional<double> way_through(
    const LayerResult &result,
    const ExtrusionEntityCollection *lines,
    const std::optional<Vec2d> &from,
    const Layer &layer,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements
)
{
    const PrintRegion *holder{nullptr};
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (entity == lines)
                holder = &region->region();
    for (const auto &[collections, order] : result.orders) {
        if (std::find(collections.begin(), collections.end(), lines) == collections.end() || order.size() < 2)
            continue;
        std::optional<Vec2d> at{from};
        double way{0.};
        for (const PrintedLine &line : order) {
            const auto route{std::find_if(result.routes.begin(), result.routes.end(), [&line](const Route &of) {
                return line.part == Part::Whole && of.carrier == line.entity;
            })};
            const PrintRegion *region{line.region != nullptr ? line.region : holder};
            Vec2d first, last;
            if (route != result.routes.end()) {
                std::tie(first, last) = tips_of_path(*route);
            } else if (region != nullptr) {
                first = tip_of_line(
                    *line.entity, true, layer, *region, seam_placer, prefer_clockwise_movements);
                last = tip_of_line(
                    *line.entity, false, layer, *region, seam_placer, prefer_clockwise_movements);
            } else {
                continue;
            }
            if (at)
                way += (first - *at).norm();
            at = last;
        }
        return way;
    }
    return std::nullopt;
}

// `plain`: the plan of the layer without joins.
LayerResult plan_layer(
    const PrintObject &object,
    const std::size_t layer_index,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered,
    LayerResult plain,
    const LayerJoins &joins,
    const HoleSplit *split = nullptr,
    std::vector<WallJoin> *kept = nullptr // the joins which the plan holds
)
{
    std::vector<WallJoin> walls{joins.walls};
    std::set<ContinuousRoute> unfit, apart;
    LayerResult result;
    // With held seams, the layer without joins is what has them: the joins are measured against it. A hold which
    // costs a path or a line of one is given up.
    HeldSeams held{joins.held};
    std::vector<ContinuousRoute> given_up;
    const auto held_seams = [&held]() -> const HeldSeams * { return held.empty() ? nullptr : &held; };
    if (!held.empty()) {
        const LayerResult without{std::move(plain)};
        const Layer &layer{*object.layers()[layer_index]};
        const auto route_of_wall = [](const LayerResult &of, const ExtrusionLoop *external) {
            return std::find_if(of.routes.begin(), of.routes.end(),
                [external](const Route &route) { return route.members.back() == external; });
        };
        while (!held.empty()) {
            plain = plan_layer_with(object, layer_index, seam_placer, prefer_clockwise_movements, lowered, {}, false,
                split, &held);
            std::vector<const ExtrusionLoop *> lost;
            for (const Route &route : without.routes) {
                const ExtrusionLoop *external{route.members.back()};
                const auto now{route_of_wall(plain, external)};
                if (held.count(external) != 0 &&
                    (now == plain.routes.end() ||
                        now->members.size() + now->joined.size() < route.members.size() + route.joined.size()))
                    lost.push_back(external);
            }
            // A line which an island loses beside its held walls is taken to be lost by them.
            if (lost.empty())
                for_each_walls(layer,
                    [&](const LayerIsland &, const LayerRegion &, const ExtrusionEntityCollection &lines) {
                        if (routed_lines(plain, &lines) < routed_lines(without, &lines))
                            for (const ExtrusionEntity *line : lines.entities)
                                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                                    loop != nullptr && held.count(loop) != 0)
                                    lost.push_back(loop);
                    });
            if (lost.empty() && routed_lines(plain) < routed_lines(without))
                for (const auto &[loop, seam] : held)
                    lost.push_back(loop);
            if (lost.empty())
                break;
            for (const ExtrusionLoop *loop : lost) {
                // One held only for a change inside a thin wall is told by that change, not as a held seam.
                const auto of{held.find(loop)};
                const bool only_joined{of != held.end() && of->second.only_joined};
                held.erase(loop);
                if (const auto was{route_of_wall(without, loop)}; !only_joined && was != without.routes.end())
                    given_up.push_back(was->mode);
            }
        }
        if (held.empty())
            plain = without;
    }
    // What the last plan with a climb said of it, where it was none.
    std::optional<ClimbOutcome> refused_climb;
    while (!walls.empty()) {
        result = plan_layer_with(object, layer_index, seam_placer, prefer_clockwise_movements, lowered, walls, false,
            split, held_seams());
        if (result.climb && result.climb->stop)
            refused_climb = result.climb;
        // A climb is the first thing of its layer: one which would not be is taken back.
        bool unclimbed{false};
        for (auto join{walls.begin()}; join != walls.end();) {
            if (!join->climb || printed_first(result, *join)) {
                ++join;
                continue;
            }
            refused_climb = ClimbOutcome{JoinedPath::Reason::OtherFirst};
            unclimbed = true;
            if (climb_only(*join)) {
                join = walls.erase(join);
            } else {
                join->climb.reset();
                ++join;
            }
        }
        if (unclimbed)
            continue;
        // No line which the island has in a path without the join is left out with it. Nor is a seam moved for an
        // order which the island does not have.
        std::set<const ExtrusionEntityCollection *> dropped;
        // Without infill the join is there for the travel alone: it is dropped where the way through the island as it
        // is planned, which the choice could only estimate, gets longer, and one which moves a seam also where that
        // way does not get shorter. A moved seam can change which lines go into the path.
        const Layer &layer{*object.layers()[layer_index]};
        const auto saves_nothing = [&](const WallJoin &join) {
            if (!join.bare || lines_placed_at_export(layer))
                return false;
            const std::optional<double> as_set{way_through(
                plain, join.lines, join.from, layer, seam_placer, prefer_clockwise_movements)};
            const std::optional<double> joined{way_through(
                result, join.lines, join.from, layer, seam_placer, prefer_clockwise_movements)};
            // A short start alone moves no seam.
            return as_set && joined && *joined > *as_set - (join.tries.empty() ? 0. : join.min_gain);
        };
        for (const WallJoin &join : walls)
            if (climb_only(join)) {
                continue; // it changes no line and no order: it is never dropped
            } else if (routed_lines(result, join.lines) < routed_lines(plain, join.lines)) {
                dropped.insert(join.lines);
                if (!join.tries.empty() && !join.visit)
                    unfit.insert(join.route);
            } else if (join.visit) {
                continue; // it is checked against its stop
            } else if (!holds(result, join)) {
                dropped.insert(join.lines);
                if (join.last)
                    apart.insert(join.route);
            } else if (saves_nothing(join)) {
                dropped.insert(join.lines);
            }
        // A line which another island loses is taken to be lost by the joins beside it.
        if (dropped.empty() && routed_lines(result) < routed_lines(plain)) {
            for (const WallJoin &join : walls) {
                if (climb_only(join))
                    continue;
                dropped.insert(join.lines);
                if (!join.tries.empty())
                    unfit.insert(join.route);
            }
        }
        if (dropped.empty())
            break;
        // What a climb asks does not go with the join: it stays, on its own.
        for (WallJoin &join : walls)
            if (dropped.count(join.lines) != 0 && join.climb && !climb_only(join))
                join = WallJoin{join.lines, join.external, join.route, {}, {}, {}, false, false, false, {}, {},
                    join.aim, join.min_gain, join.climb};
        walls.erase(std::remove_if(walls.begin(), walls.end(),
                        [&dropped](const WallJoin &join) {
                            return dropped.count(join.lines) != 0 && !climb_only(join);
                        }),
            walls.end());
    }
    if (walls.empty())
        result = std::move(plain);
    if (!result.climb)
        result.climb = joins.climb ? joins.climb : refused_climb;
    if (kept != nullptr)
        *kept = walls;
    for (const ContinuousRoute route : unfit)
        result.findings[route].join_unfit = true;
    for (const ContinuousRoute route : apart)
        result.findings[route].join_apart = true;
    for (const ContinuousRoute route : given_up)
        result.findings[route].hold_failed.try_emplace(HoldFailure::Unfit, 0.);
    for (const HoldFailed &failed : joins.failed) {
        // The hole's line of a thin wall has no seam of its own in its path.
        if (std::any_of(result.routes.begin(), result.routes.end(), [&failed](const Route &of) {
                return of.members.back() != failed.line &&
                    std::find(of.members.begin(), of.members.end(), failed.line) != of.members.end();
            }))
            continue;
        double &mm{result.findings[failed.route].hold_failed[failed.cause]};
        mm = std::max(mm, failed.mm);
    }
    for (const NoJoin &none : joins.none) {
        Findings &findings{result.findings[none.route]};
        if (none.beyond > 0.)
            findings.join_beyond = std::max(findings.join_beyond.value_or(0.), none.beyond);
        findings.join_painted = findings.join_painted || none.painted;
        findings.join_blocked = findings.join_blocked || none.blocked;
        findings.join_apart = findings.join_apart || none.apart;
        if (none.unknown)
            findings.join_unknown.insert(*none.unknown);
    }
    return result;
}

// ---- 'Hole walls' with a route ----

void count_hole(HoleWalls::Report &report, const Layer &layer, const HoleWalls::Outcome outcome)
{
    HoleWalls::Counted &counted{report[layer.object()].of[outcome]};
    ++counted.sets;
    counted.layers.insert(layer.print_z);
}

// Whether the extruder which prints these walls prints all infill of their island, and nothing of it is used for
// wiping: what the export asks for. It checks that again.
bool one_extruder(const Print &print, const Layer &layer, const LayerIsland &island, const PrintRegion &walls)
{
    if (print.extruders().size() < 2)
        return true;
    if (layer.object()->config().wipe_into_objects.value)
        return false;
    for (const LayerExtrusionRange &range : island.fills) {
        const PrintRegionConfig &config{layer.get_region(range.region())->region().config()};
        if (config.wipe_into_infill.value || config.infill_extruder.value != walls.config().perimeter_extruder.value ||
            config.solid_infill_extruder.value != walls.config().perimeter_extruder.value)
            return false;
    }
    return true;
}

// The hole sets of a layer which may wait, of the islands which its plan `plan` has in an order or a path. The
// other islands are left to the export. Those which cannot wait are counted.
HoleSplit hole_candidates(
    const Print &print,
    const Layer &layer,
    const LayerResult &plan,
    const Seams::Placer &seam_placer,
    HoleWalls::Report &report
)
{
    HoleSplit result;
    for_each_walls(layer, [&](const LayerIsland &island, const LayerRegion &holder,
                              const ExtrusionEntityCollection &lines) {
        const bool ordered{std::any_of(plan.orders.begin(), plan.orders.end(), [&lines](const auto &order) {
            return std::find(order.first.begin(), order.first.end(), &lines) != order.first.end();
        })};
        const bool routed{std::any_of(plan.routes.begin(), plan.routes.end(), [&lines](const Route &route) {
            return std::find(lines.entities.begin(), lines.entities.end(), route.members.back()) != lines.entities.end();
        })};
        if (!ordered && !routed)
            return;
        double widest{0.};
        for (const ExtrusionEntity *line : lines.entities)
            for (const ExtrusionPath *path : paths_of(*line))
                widest = std::max(widest, double(path->width()));
        std::vector<HoleWalls::WallSet> sets{HoleWalls::hole_sets(lines, widest + HoleWalls::ApartMargin)};
        if (sets.empty())
            return;
        const bool has_infill{!ExtrusionOrder::printed_fills(layer, island, std::nullopt).empty()};
        const bool all_infill{one_extruder(print, layer, island, holder.region())};
        HoleIsland of{&island, &holder, &lines, {}};
        for (HoleWalls::WallSet &set : sets) {
            const PrintRegion &deciding{deciding_region(layer, holder, set.lines)};
            if (deciding.config().hole_walls_order.value == HoleWallsOrder::BeforeInfill)
                continue;
            if (const std::optional<HoleWalls::Outcome> outcome{HoleWalls::cannot_wait(
                    print, layer, set, has_infill, all_infill, seam_placer, true)})
                count_hole(report, layer, *outcome);
            // Lowered, and without the short start of Half height: its path is not aimed at a stop.
            else if (choice_of(layer, holder, lines).route == ContinuousRoute::HalfHeightHalfLoops)
                count_hole(report, layer, HoleWalls::Outcome::NoPath);
            else
                of.sets.push_back({std::move(set), widest});
        }
        if (!of.sets.empty())
            result.push_back(std::move(of));
    });
    return result;
}

// Where the infill of an island with waiting sets starts: beside where the other walls end, mm, or at its first start.
std::optional<ExtrusionOrder::InfillStart> start_beside(
    const Layer &layer, const LayerIsland &island, const std::optional<Vec2d> &end)
{
    const Point near{end ? Point::new_scale(end->x(), end->y()) : Point{0, 0}};
    const std::vector<ExtrusionOrder::InfillStart> starts{ExtrusionOrder::infill_starts(layer, island, near)};
    if (starts.empty())
        return std::nullopt;
    if (!end)
        return starts.front();
    return *std::min_element(starts.begin(), starts.end(), [&near](const auto &a, const auto &b) {
        return (a.at - near).template cast<double>().squaredNorm() < (b.at - near).template cast<double>().squaredNorm();
    });
}

// The beads of the lines of a set or of the other walls, or of a part of a fill, all finished at print_z.
void add_finished(std::vector<FinishedLine> &finished, const ExtrusionEntity &line, const bool flipped,
    const double print_z, const Material material, double length = std::numeric_limits<double>::infinity())
{
    std::vector<std::pair<Vec2d, double>> points; // and the width of the piece which ends there
    for (const ExtrusionPath *path : paths_of(line))
        for (const Point &point : path->polyline.points)
            points.push_back({unscaled(point), double(path->width())});
    if (flipped)
        std::reverse(points.begin(), points.end());
    for (std::size_t i = 1; i < points.size() && length > 0.; ++i) {
        const Vec2d &from{points[i - 1].first};
        Vec2d to{points[i].first};
        const double step{(to - from).norm()};
        if (step > length)
            to = from + (to - from) * (length / step);
        length -= step;
        finished.push_back({from, to, points[i].second, print_z, material});
    }
}

// One try to have the sets of `split` wait. What cannot is counted and taken out of `split`: then nothing is returned,
// and the layer is to be planned again.
std::optional<LayerResult> try_visits(
    const Print &print,
    const PrintObject &object,
    const std::size_t layer_index,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered, // where an object has Half height, else nullptr
    const LayerJoins *base,
    HoleSplit &split,
    HoleWalls::Report &report
)
{
    const Layer &layer{*object.layers()[layer_index]};
    bool removed{false};
    const auto remove_where = [&](const auto &fails) {
        for (std::size_t i = 0; i < split.size(); ++i)
            for (std::size_t k = 0; k < split[i].sets.size(); ++k)
                if (const std::optional<HoleWalls::Outcome> outcome{fails(i, k)}) {
                    count_hole(report, layer, *outcome);
                    split[i].sets[k].set.lines.clear();
                    removed = true;
                }
        for (HoleIsland &island : split)
            island.sets.erase(std::remove_if(island.sets.begin(), island.sets.end(),
                                  [](const HoleCandidate &of) { return of.set.lines.empty(); }),
                island.sets.end());
        split.erase(std::remove_if(split.begin(), split.end(),
                        [](const HoleIsland &of) { return of.sets.empty(); }),
            split.end());
    };

    // An island without infill beside the sets keeps the walls which the layer holds from the one below.
    const HeldSeams *held_walls{base != nullptr && !base->held.empty() ? &base->held : nullptr};
    LayerResult plain{plan_layer_with(object, layer_index, seam_placer, prefer_clockwise_movements, lowered, {}, true,
        &split, held_walls)};
    remove_where([&](const std::size_t i, std::size_t) {
        return plain.shared.count(split[i].lines) != 0 ? std::optional{HoleWalls::Outcome::TooClose} : std::nullopt;
    });
    if (removed)
        return std::nullopt;

    // The joins of the other walls, chosen without the sets: the walls of these ask for none.
    plain.records.erase(std::remove_if(plain.records.begin(), plain.records.end(),
                            [&plain](const WallRecord &record) { return plain.hole_externals.count(record.external) != 0; }),
        plain.records.end());
    LayerJoins joins;
    if (base != nullptr) {
        std::optional<Vec2d> position{base->position};
        ArrivalUnknown unknown{base->unknown};
        joins = choose_on_layer(
            print, object, layer_index, plain, position, unknown, held_walls != nullptr ? *held_walls : HeldSeams{});
        joins.held = base->held;
        joins.failed = base->failed;
    }
    std::vector<WallJoin> contour;
    LayerResult result{plan_layer(object, layer_index, seam_placer, prefer_clockwise_movements, lowered, plain, joins,
        &split, &contour)};

    // The stops.
    struct Of
    {
        std::vector<ExtrusionOrder::FillLine> fills;
        ExtrusionOrder::InfillStart start{};
        std::vector<HoleWalls::Stop> stops;
        std::vector<double> entries; // mm along the line of each stop, where it first comes within reach
        // Of a set joined to the infill with something lowered: its ramp, none where its line starts at the stop,
        // and the first and last point of its paths.
        std::vector<std::optional<HoleWalls::Ramp>> ramps;
        std::vector<std::optional<Vec2d>> starts, ends;
        std::vector<HoleWalls::RampShape> shapes; // the numbers of the settings of each set
    };
    std::vector<Of> of(split.size());
    std::vector<WallJoin> aimed;
    remove_where([&](const std::size_t i, const std::size_t k) -> std::optional<HoleWalls::Outcome> {
        const HoleIsland &island{split[i]};
        if (k == 0) {
            std::optional<ExtrusionOrder::InfillStart> start;
            for (const auto &[lines, told] : result.starts)
                if (lines == island.lines)
                    start = told;
            if (!start) {
                // Where the other walls of the island end.
                std::optional<Vec2d> end;
                const PrintRegion &region{island.holder->region()};
                for (const auto &[collections, order] : result.orders)
                    if (std::find(collections.begin(), collections.end(), island.lines) != collections.end() &&
                        !order.empty()) {
                        const PrintedLine &last{order.back()};
                        const auto route{std::find_if(result.routes.begin(), result.routes.end(), [&last](const Route &r) {
                            return last.part == Part::Whole && r.carrier == last.entity;
                        })};
                        end = route != result.routes.end() ?
                            tips_of_path(*route).second :
                            tip_of_line(*last.entity, false, layer, last.region ? *last.region : region, seam_placer,
                                prefer_clockwise_movements);
                    }
                start = start_beside(layer, *island.island, end);
            }
            if (start) {
                of[i].start = *start;
                of[i].fills = ExtrusionOrder::printed_fills(layer, *island.island, std::nullopt, &*start);
            }
            of[i].stops.clear();
            of[i].entries.clear();
            of[i].ramps.clear();
            of[i].starts.clear();
            of[i].ends.clear();
            of[i].shapes.clear();
        }
        of[i].stops.push_back({});
        of[i].entries.push_back(0.);
        of[i].ramps.emplace_back();
        of[i].starts.emplace_back();
        of[i].ends.emplace_back();
        of[i].shapes.emplace_back();
        if (of[i].fills.empty())
            return HoleWalls::Outcome::NoInfill;

        const HoleWalls::WallSet &set{island.sets[k].set};
        const std::vector<PrintedLine> &taken{result.taken.at(island.lines)[k]};
        std::vector<const Route *> routes;
        for (const Route &route : result.routes)
            if (std::find(set.lines.begin(), set.lines.end(), route.members.back()) != set.lines.end())
                routes.push_back(&route);
        // Only the Half heights lower the nozzle: by their paths, and by lines printed in halves.
        const bool low{std::any_of(routes.begin(), routes.end(),
                           [](const Route *route) { return prints_half_heights(route->mode); }) ||
            std::any_of(taken.begin(), taken.end(), [](const PrintedLine &line) { return line.part != Part::Whole; })};
        double width{0.};
        for (const ExtrusionOrder::FillLine &fill : of[i].fills)
            for (const ExtrusionPath *path : paths_of(*fill.entity))
                width = std::max(width, double(path->width()));
        const double reach{low ? clearance(flat_of(island.holder->region(), *lowered), width,
                                     margin_of(island.holder->region(), *lowered)) :
                                 (width + island.sets[k].width) / 2.};
        const HoleWalls::Arrival arrival{HoleWalls::arrival_at(of[i].fills, set, reach)};
        if (!arrival.stop)
            return HoleWalls::Outcome::NoInfill;
        if (const std::optional<HoleWalls::Outcome> refused{HoleWalls::refused_by(arrival.role,
                deciding_region(layer, *island.holder, set.lines).config().hole_walls_order.value)})
            return refused;
        // Half height: its walls start and end beside the hole, where the line comes no closer.
        HoleWalls::Stop stop{*arrival.stop};
        of[i].entries.back() = stop.at;
        if (low)
            if (const std::optional<HoleWalls::Stop> beside{HoleWalls::nearest_after(of[i].fills, set, stop)})
                stop = *beside;
        of[i].stops.back() = stop;
        // Lines in halves without a path do not start and end at one place.
        if (low && routes.empty())
            return HoleWalls::Outcome::NoPath;
        const Vec2d target{unscaled(stop.point)};
        std::vector<WallJoin> to_stop;
        for (const Route *route : routes) {
            const auto record{std::find_if(plain.hole_records.begin(), plain.hole_records.end(),
                [route](const HoleRecord &r) { return r.external == route->members.back(); })};
            if (record == plain.hole_records.end() || !route->retreat.empty())
                return HoleWalls::Outcome::NoPath;
            WallJoin join{island.lines, record->external, record->route,
                {{point_at_arc(record->line, nearest_on(record->line, target).second), 0., std::nullopt, target, true}},
                target};
            join.visit = true;
            if (low)
                join.aim = RampAim;
            to_stop.push_back(std::move(join));
        }
        aimed.insert(aimed.end(), to_stop.begin(), to_stop.end());
        return std::nullopt;
    });
    if (removed)
        return std::nullopt;

    // The paths of the sets aimed at their stops, with the joins of the other walls.
    LayerJoins all{contour, joins.none};
    all.held = joins.held;
    all.failed = joins.failed;
    all.walls.insert(all.walls.end(), aimed.begin(), aimed.end());
    std::vector<WallJoin> held;
    LayerResult final{plan_layer(object, layer_index, seam_placer, prefer_clockwise_movements, lowered, plain, all,
        &split, &held)};
    const auto holds_join = [&held](const WallJoin &join) {
        return std::any_of(held.begin(), held.end(),
            [&join](const WallJoin &of) { return of.external == join.external && of.visit == join.visit; });
    };
    const double limit{print.config().retract_before_travel.get_at(
        std::max(split.front().holder->region().config().perimeter_extruder.value, 1) - 1)};
    remove_where([&](const std::size_t i, const std::size_t k) -> std::optional<HoleWalls::Outcome> {
        const HoleIsland &island{split[i]};
        // No line may be left out of a path for the stop, and the other walls keep their joins.
        if (routed_lines(final, island.lines) < routed_lines(plain, island.lines) ||
            std::any_of(contour.begin(), contour.end(),
                [&](const WallJoin &join) { return join.lines == island.lines && !holds_join(join); }))
            return HoleWalls::Outcome::NoPath;
        const HoleWalls::WallSet &set{island.sets[k].set};
        const std::vector<PrintedLine> &taken{final.taken.at(island.lines)[k]};
        for (const WallJoin &join : aimed)
            if (std::find(set.lines.begin(), set.lines.end(), join.external) != set.lines.end()) {
                if (const auto refused{final.visit_refused.find(join.external)}; refused != final.visit_refused.end())
                    return refused->second;
                if (!holds_join(join))
                    return HoleWalls::Outcome::NoPath;
            }
        const HoleWalls::Stop &stop{of[i].stops[k]};
        const Vec2d at{unscaled(stop.point)};
        const auto route_of = [&final](const PrintedLine &line) -> const Route * {
            const auto found{std::find_if(final.routes.begin(), final.routes.end(), [&line](const Route &route) {
                return line.part == Part::Whole && route.carrier == line.entity;
            })};
            return found == final.routes.end() ? nullptr : &*found;
        };
        // Both travels without a retraction. A line without a path is printed as without a route: a loop from its
        // place nearest to where the nozzle is, which must be none painted as no place for a seam.
        Vec2d position{at};
        std::optional<Vec2d> first;
        for (const PrintedLine &line : taken) {
            if (const Route *route{route_of(line)}) {
                const auto [from, to]{tips_of_path(*route)};
                first = first.value_or(from);
                position = to;
            } else if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line.entity)}) {
                position = nearest_on(loop_line(*loop, loop->is_clockwise()), position).first;
                first = first.value_or(position);
                if (HoleWalls::is_outer_line(*loop))
                    if (const std::function<bool(const Vec2d &)> blocked{seam_placer.blocked_places(&layer, *loop)};
                        blocked && blocked(position))
                        return HoleWalls::Outcome::BlockedStart;
            } else if (const std::vector<const ExtrusionPath *> paths{paths_of(*line.entity)}; !paths.empty()) {
                first = first.value_or(unscaled(paths.front()->polyline.first_point()));
                position = unscaled(paths.back()->polyline.last_point());
            }
        }
        // What is lowered.
        std::vector<LoweredSegment> segments;
        for (const PrintedLine &line : taken)
            if (const Route *route{route_of(line)}) {
                const std::vector<LoweredSegment> of_path{lowered_segments(route->path, layer.print_z)};
                segments.insert(segments.end(), of_path.begin(), of_path.end());
            } else if (line.part == Part::Lower) {
                add_lower_half(segments, *line.entity, layer.print_z);
            }
        // With nothing lowered the travels to the walls and back stay without a retraction. With lowered paths the
        // ways are laid: a ramp on the infill line, and two short steps with a thread.
        const double hop{first ? std::max((*first - at).norm(), (position - at).norm()) : 0.};
        if (segments.empty() && hop >= limit)
            return HoleWalls::too_far(report[layer.object()], hop);
        // The lines which are there when the set is printed: the infill up to the line of the stop, the other walls
        // of the island and the sets with earlier stops.
        std::vector<FinishedLine> finished;
        for (std::size_t n = 0; n < stop.line && n < of[i].fills.size(); ++n)
            add_finished(finished, *of[i].fills[n].entity, of[i].fills[n].flipped, layer.print_z, Material::Infill);
        std::unordered_set<const ExtrusionEntity *> later;
        double earliest{0.}; // mm along the line of the stop: the last stop before this one
        for (std::size_t other = 0; other < island.sets.size(); ++other) {
            const HoleWalls::Stop &its{of[i].stops[other]};
            if (other == k || std::tie(its.line, its.at) > std::tie(stop.line, stop.at) ||
                (std::tie(its.line, its.at) == std::tie(stop.line, stop.at) && other > k))
                later.insert(island.sets[other].set.lines.begin(), island.sets[other].set.lines.end());
            else if (its.line == stop.line)
                earliest = std::max(earliest, its.at);
        }
        for (const ExtrusionEntity *line : island.lines->entities)
            if (later.count(line) == 0 && std::find(set.lines.begin(), set.lines.end(), line) == set.lines.end())
                add_finished(finished, *line, false, layer.print_z, Material::Wall);
        const ExtrusionOrder::FillLine &arriving{of[i].fills[stop.line]};
        // Of the nozzle where something is lowered; nothing below asks for them elsewhere.
        const double flat{segments.empty() ? 0. : flat_of(island.holder->region(), *lowered)};
        const double margin{segments.empty() ? 0. : margin_of(island.holder->region(), *lowered)};
        // The arriving line up to `length` mm, at the height of the layer.
        const auto arrived = [&](const double length) {
            std::vector<FinishedLine> result{finished};
            add_finished(result, *arriving.entity, arriving.flipped, layer.print_z, Material::Infill, length);
            return result;
        };
        if (segments.empty())
            return std::nullopt;
        const Route *front{route_of(taken.front())}, *back{route_of(taken.back())};
        // A set with something lowered begins one drop low at the stop, and ends there at the height of the layer.
        if (front == nullptr || back == nullptr || front->path.front().path.front().height_fraction >= 1.f ||
            back->path.back().path.back().height_fraction < 1.f)
            return HoleWalls::Outcome::NoPath;
        const Vec2d starts{unscaled(front->path.front().path.front().point)};
        const Vec2d ends{unscaled(back->path.back().path.back().point)};
        const PrintRegion &deciding{deciding_region(layer, *island.holder, set.lines)};
        // The steps between the line and the walls stay short.
        const double width{paths_of(*arriving.entity).front()->width()};
        const double reach{clearance(flat, width, margin)};
        const double step{reach + JoinAim};
        if ((starts - at).norm() > step || (ends - at).norm() > step)
            return HoleWalls::Outcome::NoPath;
        const GCode::SmoothPathElement &element{front->path.front()};
        const double drop{(1. - element.path.front().height_fraction) * element.path_attributes.height};
        const HoleWalls::RampShape shape{HoleWalls::ramp_shape(deciding.config())};
        of[i].shapes[k] = shape;
        std::vector<FinishedLine> behind{arrived(stop.at)};
        if (stop.at > 0.) {
            Points printed;
            for (const ExtrusionPath *path : paths_of(*arriving.entity))
                printed.insert(printed.end(), path->polyline.points.begin(), path->polyline.points.end());
            if (arriving.flipped)
                std::reverse(printed.begin(), printed.end());
            const OwnRoute own{layer.object(), &layer, {island.lines->entities.begin(), island.lines->entities.end()},
                fills_of(layer, *island.lines).entities};
            const std::optional<HoleWalls::Ramp> ramp{HoleWalls::ramp_at(printed, of[i].entries[k], stop.at,
                layer.print_z, drop, deciding.config().continuous_route_ramp_length.value, earliest,
                [&](const std::vector<LoweredSegment> &pieces, const double from) {
                    // The line's own last 1 mm before the ramp: the nozzle leaves it behind. More of it where the
                    // clearance reaches further back, or the straight line itself would refuse every ramp.
                    const double behind_it{std::max(1., reach - shape.lead)};
                    return stays_clear(pieces, arrived(std::max(from - behind_it, earliest)), flat, margin) &&
                        lowered->material.too_close(pieces, own, flat, margin).materials == 0;
                },
                shape)};
            if (!ramp)
                return HoleWalls::Outcome::TooClose;
            of[i].ramps[k] = ramp;
            // The arriving line with its ramp, whose pieces are as high as their higher end.
            behind = arrived(ramp->from);
            std::vector<FinishedLine> before_step{behind};
            const std::vector<HoleWalls::RampMove> down{
                HoleWalls::ramp_moves(printed, *ramp, stop.at, element.path_attributes.mm3_per_mm,
                    element.path_attributes.height, shape).down};
            double along{ramp->from};
            // For the step: the last 1 mm of the ramp is the line's own, more of it as before the ramp.
            const double last_mm{ramp->from + shape.lead + ramp->length - std::max(1., reach - shape.level)};
            for (std::size_t n = 1; n < down.size(); ++n) {
                const FinishedLine piece{down[n - 1].to, down[n].to, width,
                    layer.print_z - std::min(down[n - 1].below, down[n].below), Material::Infill};
                behind.push_back(piece);
                along += (down[n].to - down[n - 1].to).norm();
                if (along <= last_mm)
                    before_step.push_back(piece);
            }
            // The step from the stop to the path, one drop low.
            const std::vector<LoweredSegment> to_path{{at, starts, layer.print_z - drop}};
            if (!stays_clear(to_path, before_step, flat, margin) ||
                lowered->material.too_close(to_path, own, flat, margin).materials != 0)
                return HoleWalls::Outcome::TooClose;
        }
        if (!stays_clear(segments, behind, flat, margin))
            return HoleWalls::Outcome::TooClose;
        of[i].starts[k] = starts;
        of[i].ends[k] = ends;
        return std::nullopt;
    });
    if (removed)
        return std::nullopt;

    // What the plan of the other walls found of their joins.
    for (const auto &[route, findings] : result.findings) {
        final.findings[route].join_unfit = final.findings[route].join_unfit || findings.join_unfit;
        final.findings[route].join_apart = final.findings[route].join_apart || findings.join_apart;
    }
    for (std::size_t i = 0; i < split.size(); ++i) {
        const HoleIsland &island{split[i]};
        std::vector<HoleVisit> visits;
        for (std::size_t k = 0; k < island.sets.size(); ++k)
            visits.push_back({of[i].stops[k], final.taken.at(island.lines)[k], of[i].ramps[k], of[i].starts[k],
                of[i].ends[k], of[i].shapes[k]});
        final.visits.push_back({island.lines, std::move(visits)});
        final.starts.erase(std::remove_if(final.starts.begin(), final.starts.end(),
                               [&island](const auto &start) { return start.first == island.lines; }),
            final.starts.end());
        final.starts.push_back({island.lines, of[i].start});
    }
    return final;
}

// The layer with the hole sets which can wait; nothing: none can, and the layer stays as `plan` has it.
std::optional<LayerResult> plan_visits(
    const Print &print,
    const PrintObject &object,
    const std::size_t layer_index,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks *lowered,
    const LayerResult &plan,
    const LayerJoins *joins, // nullptr: no wall of the object joins the infill
    HoleWalls::Report &report
)
{
    HoleSplit split{hole_candidates(print, *object.layers()[layer_index], plan, seam_placer, report)};
    while (!split.empty())
        if (std::optional<LayerResult> result{try_visits(print, object, layer_index, seam_placer,
                prefer_clockwise_movements, lowered, joins, split, report)})
            return result;
    return std::nullopt;
}

// The layers of an object which holds seams, from their plans without joins in `results` to the final ones
// (DESIGN-04). Joins are chosen from estimates of the held seams. The layers which hold none are finished first, then
// those which may hold, each from the finished layer below it or, above another which may hold, from an estimate. From
// the bottom up, a layer whose seams were estimated wrongly is then finished again. Every round finishes the lowest
// such layer rightly; after Planner::held_rounds of them the rest is done one layer after another.
void plan_held_layers(
    const Print &print,
    const PrintObject &object,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks &checks,
    std::vector<LayerResult> &results,
    std::vector<HoleWalls::Report> &counted,
    const std::function<void()> &throw_if_canceled
)
{
    const auto layers{object.layers()};
    const auto each = [&throw_if_canceled](const std::size_t from, const std::size_t to, const auto &of) {
        tbb::parallel_for(tbb::blocked_range<std::size_t>(from, to), [&](const tbb::blocked_range<std::size_t> &range) {
            for (std::size_t i = range.begin(); i < range.end(); ++i) {
                throw_if_canceled();
                of(i);
            }
        });
    };
    std::vector<LayerOuter> outer(layers.size());
    each(0, layers.size(), [&](const std::size_t i) { outer[i] = outer_lines(*layers[i], checks); });
    std::vector<std::vector<LinePair>> pairs(layers.size());
    each(1, layers.size(), [&](const std::size_t i) { pairs[i] = overlapping(outer[i].lines, outer[i - 1].lines); });
    std::vector<LayerJoins> joins{choose_held_joins(print, object, results, outer, pairs, seam_placer,
        prefer_clockwise_movements, throw_if_canceled)};
    if (Planner::change_held_for_test)
        for (std::size_t i = 1; i < layers.size(); ++i)
            Planner::change_held_for_test(object, i, joins[i].held);

    // A layer which may hold is finished from its plan without joins each time; another one once.
    std::vector<std::optional<LayerResult>> plain(layers.size());
    std::vector<std::size_t> holding, others;
    for (std::size_t i = 1; i < layers.size(); ++i)
        if (std::any_of(outer[i].of.begin(), outer[i].of.end(), [](const OuterAt &of) { return of.holds; })) {
            plain[i] = results[i];
            holding.push_back(i);
        } else {
            others.push_back(i);
        }
    const bool waiting{HoleWalls::any_hole_walls(object)};
    const auto finish = [&](const std::size_t i) {
        results[i] = plan_layer(object, i, seam_placer, prefer_clockwise_movements, &checks,
            plain[i] ? *plain[i] : std::move(results[i]), joins[i]);
        if (waiting) {
            counted[i] = {};
            if (std::optional<LayerResult> visited{plan_visits(print, object, i, seam_placer,
                    prefer_clockwise_movements, &checks, results[i], &joins[i], counted[i])})
                results[i] = std::move(*visited);
        }
        hold_lines_on_their_own(*layers[i], outer[i], joins[i], seam_placer, prefer_clockwise_movements, results[i]);
    };
    const auto finish_all = [&](const std::vector<std::size_t> &these) {
        each(0, these.size(), [&](const std::size_t k) { finish(these[k]); });
    };

    // The seams which layer i holds by the layer below as it is now. `finished`: that layer is as it will be; else its
    // seams are estimated.
    const auto holds_of = [&](const std::size_t i, const bool finished) {
        std::vector<std::optional<Vec2d>> below{
            seams_of(*layers[i - 1], outer[i - 1], results[i - 1], seam_placer, prefer_clockwise_movements)};
        if (!finished)
            estimate_seams(below, outer[i - 1], joins[i - 1], results[i - 1]);
        return held_on_layer(
            object, i, outer[i], outer[i - 1], pairs[i], below, seam_placer, prefer_clockwise_movements);
    };
    // Takes them; whether they differ from those which the layer had.
    const auto take = [&joins](const std::size_t i, LayerHeld now) {
        if (same_holds(joins[i], now))
            return false;
        joins[i].held = std::move(now.held);
        joins[i].failed = std::move(now.failed);
        return true;
    };

    finish_all(others);
    for (const std::size_t i : holding) {
        throw_if_canceled();
        take(i, holds_of(i, !plain[i - 1]));
    }
    finish_all(holding);

    int round{0};
    std::size_t again_count{0};
    bool settled{false};
    for (; !settled && round < Planner::held_rounds; ++round) {
        std::vector<LayerHeld> now(layers.size());
        each(0, holding.size(), [&](const std::size_t k) { now[holding[k]] = holds_of(holding[k], true); });
        std::vector<std::size_t> again;
        for (const std::size_t i : holding) {
            throw_if_canceled();
            const bool finished{again.empty() || again.back() != i - 1};
            if (take(i, finished ? std::move(now[i]) : holds_of(i, false)))
                again.push_back(i);
        }
        settled = again.empty();
        finish_all(again);
        again_count += again.size();
    }
    std::size_t in_turn{0};
    if (!settled)
        for (const std::size_t i : holding) {
            throw_if_canceled();
            if (take(i, holds_of(i, true))) {
                finish(i);
                ++in_turn;
            }
        }
    BOOST_LOG_TRIVIAL(debug) << "Continuous route, seams of the layer below: " << holding.size()
                             << " layers may hold, " << round << " rounds with " << again_count
                             << " layers planned again, then " << in_turn << " one after another";
}

// ---- The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md) ----

// The layers of a chain are finished one after another from the bottom up. Each starts where the path of the layer
// below ends, and only then does that layer give its end up to it. A start is moved only where the change is joined:
// else the layer is planned with its own seam, and a chain begins again with it.

bool has_fills(const Layer &layer)
{
    return std::any_of(layer.regions().begin(), layer.regions().end(),
        [](const LayerRegion *region) { return !region->fills().flatten().entities.empty(); });
}

// Whether the method is chosen for a wall of the layer.
bool chain_chosen(const PrintObject &object, const Layer &layer)
{
    bool result{false};
    for_each_walls(layer,
        [&](const LayerIsland &, const LayerRegion &holder, const ExtrusionEntityCollection &lines) {
            result = result || chains(object, choice_of(layer, holder, lines));
        });
    return result;
}

// The thin wall of a layer inside which its layer changes are made.
struct ChainWall
{
    std::vector<const ExtrusionLoop *> loops; // the hole's line H, the middle line M, the outer face line E
    std::vector<LoopLine> lines;              // the same, going round as plan_wall() builds from them
    SeamStart seam;                           // of E, as the seam setting puts it
    WallChoice choice;
    const LayerRegion *holder;
};

std::optional<ChainWall> chain_wall(const PrintObject &object, const std::size_t layer_index,
    const Seams::Placer &seam_placer, const bool prefer_clockwise_movements)
{
    const Layer &layer{*object.layers()[layer_index]};
    for (const Wall &wall : find_thin_walls(object, layer_index, seam_placer).walls) {
        if (wall.loops.size() != 3)
            continue;
        const ExtrusionLoop *external{wall.loops.back()};
        std::optional<ChainWall> result;
        for_each_walls(layer,
            [&](const LayerIsland &, const LayerRegion &holder, const ExtrusionEntityCollection &lines) {
                if (std::find(lines.entities.begin(), lines.entities.end(), external) != lines.entities.end())
                    result = ChainWall{wall.loops, {}, {}, choice_of(layer, holder, lines), &holder};
            });
        if (!result || !chains(object, result->choice))
            continue;
        result->seam =
            seam_start(layer, result->holder->region(), *external, seam_placer, prefer_clockwise_movements);
        for (const ExtrusionLoop *loop : wall.loops)
            result->lines.push_back(loop_line(*loop, result->seam.clockwise));
        return result;
    }
    return std::nullopt;
}

// The finished path of a route, as join_inside() takes it.
Built built_of(const Route &route, const Draft &draft)
{
    Built result{draft.samples, route.tightest_bend};
    result.start_to = draft.start_to;
    result.head_to = draft.head_to;
    result.end_from = draft.end_from;
    return result;
}

// Puts the pieces of join_inside() into the route and its draft.
void put_together(Route &route, Draft &draft, const Built &built, const double layer_height)
{
    draft.samples = built.samples;
    draft.start_to = built.start_to;
    draft.head_to = built.head_to;
    draft.end_from = built.end_from;
    route.steepest_rise = built.steepest_rise * layer_height;
    route.steepest_climb = built.steepest_climb * layer_height;
    finish(route, draft, layer_height);
}

// What a finished layer of a chain hands to the one above.
struct ChainEnd
{
    std::size_t route{0};               // of its thin wall, in the layer's result
    std::optional<ClimbOutcome> stop{}; // why the layer above cannot start on it; nothing: it can
};

// Where the path of the thin wall `wall` of a finished layer ends, which its route then carries. A layer above can
// start there only if nothing of the walls is printed after that path and it is in the crossing order.
ChainEnd end_of(const Layer &layer, const ChainWall &wall, LayerResult &result)
{
    const auto found{std::find_if(result.routes.begin(), result.routes.end(),
        [&wall](const Route &route) { return route.members.back() == wall.loops.back(); })};
    if (found == result.routes.end())
        return {0, stopped(JoinedPath::Reason::NoLowStart)};
    const std::size_t k{std::size_t(found - result.routes.begin())};
    Draft &draft{result.drafts[k]};
    if (result.notes[k].hole_last)
        return {k, no_crossing(*result.notes[k].hole_last)};
    if (!draft.end_from)
        return {k, stopped(JoinedPath::Reason::NoLowStart)};
    bool all{result.visits.empty()};
    for_each_walls(layer,
        [&](const LayerIsland &, const LayerRegion &, const ExtrusionEntityCollection &lines) {
            for (const ExtrusionEntity *line : lines.entities)
                all = all &&
                    (std::find(found->members.begin(), found->members.end(), line) != found->members.end() ||
                        std::find(found->joined.begin(), found->joined.end(), line) != found->joined.end());
        });
    if (!all)
        return {k, stopped(JoinedPath::Reason::OtherFirst)};
    found->end_inside = inside_end(built_of(*found, draft), draft.lines, layer.height);
    if (!found->end_inside)
        return {k, stopped(JoinedPath::Reason::NoLowStart)};
    return {k, {}};
}

// The layer below, as the layer above needs it.
struct ChainBelow
{
    ChainWall wall;
    ChainEnd end;
};

// Whether the bead model has read the walls at these samples of a path of `lines`: the widths of the three lines there.
bool judged_at(const std::vector<Sample> &samples, const std::vector<LoopLine> &lines, const double layer_height,
    const Shape &shape)
{
    return std::all_of(samples.begin(), samples.end(), [&](const Sample &sample) {
        return JoinedPath::inside_climb_model(layer_height, attributes_beside(lines[2], sample.point).width,
                   attributes_beside(lines[1], sample.point).width, attributes_beside(lines[0], sample.point).width,
                   shape.link, shape.steepness) == JoinedPath::ClimbVerdict::Joins;
    });
}

// Whether a move of the climbing head, up to the sample `to`, has less plastic than `least` of a full line of the hole.
bool thinner_than(const std::vector<Sample> &samples, const std::size_t to, const LoopLine &hole, const double least)
{
    for (std::size_t i = 1; i <= to; ++i)
        if ((samples[i].point - samples[i - 1].point).norm() > ExtrusionOrder::min_gcode_segment_length &&
            samples[i].section < least * attributes_beside(hole, samples[i].point).mm3_per_mm)
            return true;
    return false;
}

// Layer `layer_index` with its thin wall `wall` starting where the layer below ends, and `below`, that layer's result,
// cut there. Nothing: it cannot; `outcome` says why, and `below_result` is as it was.
std::optional<LayerResult> start_on_below(
    const Print &print,
    const PrintObject &object,
    const std::size_t layer_index,
    const ChainWall &wall,
    const ChainBelow &below,
    LayerResult &below_result,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks &checks,
    const LayerResult &plain,
    HoleWalls::Report &counted,
    ClimbOutcome &outcome
)
{
    using Stop = JoinedPath::Reason;
    const Layer &layer{*object.layers()[layer_index]}, &under{*object.layers()[layer_index - 1]};
    const auto refuse = [&outcome](const Stop why) {
        outcome = stopped(why);
        return std::nullopt;
    };
    // Everything which can be told without the path, before the start is moved.
    Route &under_route{below_result.routes[below.end.route]};
    const InsideEnd &end{*under_route.end_inside};
    const Shape shape{shape_of(wall.choice)};
    const std::optional<Vec2d> place{inside_seam(end, wall.lines, shape)};
    if (!place)
        return refuse(Stop::ShortLoop);
    const PrintRegion &region{wall.holder->region()};
    const ExtrusionLoop &hole{*wall.loops.front()};
    if (wall.seam.painted ||
        seam_placer.painted_seam(&layer, &region, hole, Seams::Offset::prints_reversed(hole, prefer_clockwise_movements)))
        return refuse(Stop::PaintedSeam);
    const LoopLine &outer{wall.lines.back()};
    if (std::abs(std::remainder(nearest_on(outer, *place).second - nearest_on(outer, wall.seam.point).second,
            outer.arc.back())) > wall.choice.limits.seam + 1e-6)
        return refuse(Stop::SeamLimit);

    LayerJoins joins;
    HeldSeam &held{joins.held[wall.loops.back()]};
    held.place = *place;
    held.tries = {*place};
    held.only_joined = true;
    LayerResult result{plan_layer(
        object, layer_index, seam_placer, prefer_clockwise_movements, &checks, LayerResult{plain}, joins)};
    HoleWalls::Report visits;
    if (HoleWalls::any_hole_walls(object))
        if (std::optional<LayerResult> visited{plan_visits(print, object, layer_index, seam_placer,
                prefer_clockwise_movements, &checks, result, &joins, visits)})
            result = std::move(*visited);

    // Accepted from the finished layer only: what is done behind plan_wall() can give the held seam up, too.
    if (result.inside_refused) {
        outcome = *result.inside_refused;
        return std::nullopt;
    }
    const ChainEnd finished{end_of(layer, wall, result)};
    if (finished.stop) {
        outcome = *finished.stop;
        return std::nullopt;
    }
    Route &route{result.routes[finished.route]};
    // Given up in plan_layer(), as a line would be lost: the wall has its own seam there.
    if (!route.seam || (*route.seam - *place).norm() > HoldSame)
        return refuse(Stop::OtherFirst);
    Draft &draft{result.drafts[finished.route]};
    const std::optional<Built> joined{join_inside(built_of(route, draft), draft.lines, shape, &end, false)};
    if (!joined)
        return refuse(end.clockwise != wall.seam.clockwise ? Stop::WallMoved : Stop::ShortLoop);
    if (!judged_at({joined->samples.begin(), joined->samples.begin() + *joined->head_to + 1}, wall.lines,
            layer.height, shape) ||
        !judged_at(end.tail, below.wall.lines, under.height, shape))
        return refuse(Stop::NoResultForJoin);
    if (thinner_than(joined->samples, *joined->head_to, wall.lines.front(), wall.choice.min_joint_flow_percent / 100.))
        return refuse(Stop::ThinFlow);
    Draft &under_draft{below_result.drafts[below.end.route]};
    const std::optional<Built> cut{
        join_inside(built_of(under_route, under_draft), under_draft.lines, under_draft.shape, nullptr, true)};
    if (!cut)
        return refuse(Stop::NoLowStart);

    under_route.tail = to_smooth_path({under_draft.samples.begin() + *under_draft.end_from, under_draft.samples.end()},
        under_draft.lines, under.height, nullptr, under_draft.thread_flow);
    under_route.retreat.clear();
    put_together(under_route, under_draft, *cut, under.height);
    put_together(route, draft, *joined, layer.height);
    route.climbs = true;
    route.climbs_after = PrintedLast::Wall;
    outcome = ClimbOutcome{};
    outcome.inside = true;
    if (under_route.seam) {
        outcome.lap = outer.arc.back();
        outcome.moved = std::fmod(nearest_on(outer, *route.seam).second -
            nearest_on(outer, *under_route.seam).second + outcome.lap, outcome.lap);
    }
    if (HoleWalls::any_hole_walls(object))
        HoleWalls::merge(counted, visits);
    return result;
}

// An object with such walls: its layers from the bottom up, one after another, as each starts where the one below
// ends. Layers without such a wall are finished as without it, from where the one below ends.
void plan_chain_layers(
    const Print &print,
    const PrintObject &object,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    const LoweredChecks &checks,
    std::vector<LayerResult> &results,
    std::vector<HoleWalls::Report> &counted,
    const std::function<void()> &throw_if_canceled
)
{
    const auto layers{object.layers()};
    // 'Same as the layer below' on some layers: they hold from the finished layer below, a chain's one too.
    const bool holding{any_held_seam(object)}, waiting{HoleWalls::any_hole_walls(object)};
    std::vector<LayerOuter> outer(holding ? layers.size() : 0);
    for (std::size_t i = 0; i < outer.size(); ++i) {
        throw_if_canceled();
        outer[i] = outer_lines(*layers[i], checks);
    }
    std::optional<Vec2d> position;
    ArrivalUnknown unknown{ArrivalUnknown::Before};
    std::optional<ChainBelow> below;
    bool chosen_below{chain_chosen(object, *layers.front())};
    for (std::size_t i = 1; i < layers.size(); ++i) {
        throw_if_canceled();
        const Layer &layer{*layers[i]};
        LayerHeld held;
        if (holding && std::any_of(outer[i].of.begin(), outer[i].of.end(), [](const OuterAt &of) { return of.holds; }))
            held = held_on_layer(object, i, outer[i], outer[i - 1], overlapping(outer[i].lines, outer[i - 1].lines),
                seams_of(*layers[i - 1], outer[i - 1], results[i - 1], seam_placer, prefer_clockwise_movements),
                seam_placer, prefer_clockwise_movements);
        const bool chosen{chain_chosen(object, layer)};
        // A change inside the thin wall, from a layer without infill to climb from, where the method is chosen on
        // either of the two layers.
        const bool inside{(chosen || chosen_below) && !has_fills(*layers[i - 1])};
        chosen_below = chosen;
        if (inside)
            results[i].ask = false;
        LayerJoins joins{choose_on_layer(print, object, i, results[i], position, unknown, held.held)};
        joins.held = std::move(held.held);
        joins.failed = std::move(held.failed);
        if (Planner::change_held_for_test)
            Planner::change_held_for_test(object, i, joins.held);

        const std::optional<ChainWall> wall{
            chosen ? chain_wall(object, i, seam_placer, prefer_clockwise_movements) : std::nullopt};
        ClimbOutcome outcome{stopped(JoinedPath::Reason::NoLowStart)};
        std::optional<LayerResult> on_below;
        if (inside) {
            if (const std::optional<JoinedPath::Reason> stop{
                    checks.climbs ? checks.climbs(object, i) : std::nullopt})
                outcome = stopped(*stop);
            else if (!chosen)
                outcome = stopped(JoinedPath::Reason::RangeBorder);
            else if (!wall)
                outcome = stopped(JoinedPath::Reason::NoLowStart, CrossingUnfit::NotOneInternal);
            else if (below && below->end.stop)
                outcome = *below->end.stop;
            else if (below)
                on_below = start_on_below(print, object, i, *wall, *below, results[i - 1], seam_placer,
                    prefer_clockwise_movements, checks, results[i], counted[i], outcome);
        }
        if (on_below) {
            results[i] = std::move(*on_below);
        } else {
            results[i] = plan_layer(object, i, seam_placer, prefer_clockwise_movements, &checks,
                std::move(results[i]), joins);
            if (waiting)
                if (std::optional<LayerResult> visited{plan_visits(print, object, i, seam_placer,
                        prefer_clockwise_movements, &checks, results[i], &joins, counted[i])})
                    results[i] = std::move(*visited);
            if (holding)
                hold_lines_on_their_own(layer, outer[i], joins, seam_placer, prefer_clockwise_movements, results[i]);
        }
        if (inside) {
            results[i].ask = true;
            results[i].climb = outcome;
        }
        below.reset();
        if (wall) {
            below = ChainBelow{*wall, end_of(layer, *wall, results[i])};
            // Where the nozzle is after the layer, for the one above: where the finished path ends.
            if (below->end.route < results[i].routes.size()) {
                const Route &route{results[i].routes[below->end.route]};
                if (route.members.back() == wall->loops.back() && !route.path.empty()) {
                    position = unscaled(route.path.back().path.back().point);
                    unknown = ArrivalUnknown::Before;
                }
            }
        }
    }
}

// Adds what one layer, the one at `index` in PrintObject::layers(), found to the report of its object and route.
void add_layer(Report &report, const Findings &found, const Layer &layer, const std::size_t index)
{
    const double z{layer.print_z};
    // The lengths of the warning are those of the first layer without room.
    if (found.reasons.count(Reason::NoRoom) > 0 && report.normal.count(Reason::NoRoom) == 0)
        report.no_room = found.no_room;
    note_holes(report.no_room_holes, found.no_room_holes);
    note_holes(report.strict_holes, found.strict_holes);
    report.no_room_thin = report.no_room_thin || found.no_room_thin;
    report.no_room_ramp = report.no_room_ramp || found.no_room_ramp;
    if (found.too_close.materials != 0) {
        if (report.too_close_layers++ == 0)
            report.too_close_z = z;
        report.too_close.add(found.too_close);
        report.too_close_above_half =
            report.too_close_above_half || found.too_close.above > layer.height / 2. + EPSILON;
    }
    for (const Reason reason : found.reasons)
        ++report.normal.try_emplace(reason, 0, z).first->second.first;
    if (found.lined_up)
        ++report.lined_up_layers;
    if (found.strict_unmet)
        ++report.strict_unmet_layers;
    if (found.hole_join)
        ++report.hole_join_layers;
    if (found.routed)
        ++report.routed_layers;
    if (found.separate && report.separate_layers++ == 0)
        report.separate_z = z;
    if (found.other_side && report.other_side_layers++ == 0)
        report.other_side_z = z;
    if (found.touching) {
        if (report.touching_layers++ == 0)
            report.touching_z = z;
        report.touching_at.push_back(index);
    }
    const auto count_moved = [z](Report::MovedSteps &steps, const double mm) {
        if (mm > 0.) {
            if (steps.layers++ == 0)
                steps.z = z;
            steps.mm = std::max(steps.mm, mm);
        }
    };
    count_moved(report.moved_inner, found.moved.inner);
    count_moved(report.moved_seam, found.moved.seam);
    count_moved(report.moved_hole, found.moved.hole);
    count_moved(report.beyond_seam, found.beyond.seam);
    count_moved(report.beyond_hidden, found.beyond.hidden);
    count_moved(report.beyond_at_paint, found.beyond.at_paint);
    const auto count_layer = [z](auto &of, const bool is) {
        if (is && of.layers++ == 0)
            of.z = z;
    };
    report.join_arrival = report.join_arrival || found.join_arrival;
    for (const auto &[of, mm] : {std::pair{&report.join_moved, found.join_moved},
             std::pair{&report.join_arrived, found.join_arrived}, std::pair{&report.join_beyond, found.join_beyond}})
        if (mm) {
            count_layer(*of, true);
            of->mm = std::max(of->mm, *mm);
        }
    count_layer(report.join_painted, found.join_painted);
    count_layer(report.join_blocked, found.join_blocked);
    count_layer(report.join_unfit, found.join_unfit);
    count_layer(report.join_far, found.join_far);
    count_layer(report.join_apart, found.join_apart);
    for (const ArrivalUnknown cause : found.join_unknown)
        count_layer(report.join_unknown[cause], true);
    // A held seam counts although it may be where the setting puts it.
    if (found.held) {
        count_layer(report.held, true);
        report.held.mm = std::max(report.held.mm, *found.held);
    }
    report.held_off = std::max(report.held_off, found.held_off);
    for (const auto &[cause, mm] : found.hold_failed) {
        Report::MovedSteps &of{report.hold_failed[cause]};
        count_layer(of, true);
        of.mm = std::max(of.mm, mm);
    }
    report.join_short += found.join_short;
    report.join_clamped += found.join_clamped;
    if (found.crossing)
        ++report.crossing_layers;
    for (const CrossingUnfit cause : found.hole_last) {
        Report::LayersOf &of{report.hole_last[cause]};
        if (of.layers++ == 0)
            of.z = z;
    }
    report.crossing_needs = std::max(report.crossing_needs, found.crossing_needs);
    report.joint_flow = std::max(report.joint_flow, found.joint_flow);
    if (found.crossing_hole_join) {
        count_layer(report.crossing_hole_join, true);
        report.crossing_hole_join.mm = std::max(report.crossing_hole_join.mm, *found.crossing_hole_join);
    }
    // Of the walls which ask for the crossing order: whether the layer has other orders than the one below it.
    if (found.crossing || !found.hole_last.empty()) {
        const std::pair<bool, bool> orders{found.crossing, !found.hole_last.empty()};
        if (report.last_orders != std::pair<bool, bool>{} && orders != report.last_orders)
            ++report.order_changes;
        report.last_orders = orders;
    }
    if (found.painted && report.painted_layers++ == 0)
        report.painted_z = z;
    if (found.covered && report.covered_layers++ == 0)
        report.covered_z = z;
    if (found.other_extruder && report.other_extruder_layers++ == 0)
        report.other_extruder_z = z;
    if (found.overhang && report.overhang_layers++ == 0)
        report.overhang_z = z;
    for (const auto &[issue, loops] : found.unjoined) {
        Report::UnjoinedLoops &unjoined{report.unjoined[issue]};
        if (unjoined.layers++ == 0)
            unjoined.z = z;
        unjoined.loops += loops;
    }
    report.joined_loops += found.joined_loops;
}

} // namespace

JoinedPath::Reason join_reason(const ArrivalUnknown unknown)
{
    using JoinedPath::Reason;
    switch (unknown) {
    case ArrivalUnknown::Objects:
    case ArrivalUnknown::Extruders:
    case ArrivalUnknown::Before: return Reason::OtherFirst;
    case ArrivalUnknown::Support: return Reason::Support;
    case ArrivalUnknown::Skirt: return Reason::Skirt;
    case ArrivalUnknown::Ironing: return Reason::Ironing;
    case ArrivalUnknown::CustomGcode: return Reason::CustomGcode;
    case ArrivalUnknown::Areas: return Reason::OtherPart;
    }
    return Reason::Other;
}

void Planner::init(
    const Print &print,
    const Seams::Placer &seam_placer,
    const PrintConfig &config,
    const std::function<void()> &throw_if_canceled,
    const ClimbAsks &climbs
)
{
    m_climbs.clear();
    m_routes.clear();
    m_table.clear();
    m_orders.clear();
    m_halves.clear();
    m_unscarfed.clear();
    m_held_starts.clear();
    m_infill_starts.clear();
    m_route_layers.clear();
    m_slowed.clear();
    m_reports.clear();
    m_visits.clear();
    m_hole_walls.clear();
    m_counts.clear();
    if (config.spiral_vase.value)
        return;

    // The finished material is collected once for all objects, and only if a route lowers the nozzle.
    std::optional<LoweredChecks> lowered;
    if (std::any_of(print.objects().begin(), print.objects().end(),
            [](const PrintObject *object) { return any_half_height(*object); })) {
        const auto &gcodes{print.model().custom_gcode_per_print_z().gcodes};
        const bool switches{std::any_of(gcodes.begin(), gcodes.end(),
            [](const CustomGCode::Item &item) { return item.type == CustomGCode::ToolChange; })};
        lowered.emplace(LoweredChecks{config, FinishedMaterial{print}, switches, unjoined_lines, climbs});
    }

    for (const PrintObject *object : print.objects()) {
        if (!any_route(*object))
            continue;

        // D14: the first layer, which on a raft is the first one above it, is left alone.
        const auto layers{object->layers()};
        if (layers.size() < 2)
            continue;
        // The joins at the infill start are chosen from what the layers print without them, then from the layer
        // below up, as each one starts where the one below it ended.
        // The layer changes inside a thin wall: such an object has its layers finished one after another.
        const bool chaining{lowered && any_chain(*object)};
        const bool joining{lowered && (any_join(*object) || climbs || chaining)};
        const bool holding{joining && any_held_seam(*object)};
        std::vector<LayerResult> results(layers.size());
        tbb::parallel_for(tbb::blocked_range<std::size_t>(1, layers.size()),
            [&](const tbb::blocked_range<std::size_t> &range) {
                for (std::size_t i = range.begin(); i < range.end(); ++i) {
                    throw_if_canceled();
                    results[i] = plan_layer_with(*object, i, seam_placer, config.prefer_clockwise_movements.value,
                        lowered ? &*lowered : nullptr, {}, joining);
                }
            });
        std::vector<LayerJoins> joins;
        // 'Hole walls': what the planned sets of each layer add to the report.
        std::vector<HoleWalls::Report> holes(layers.size());
        // With held seams each layer needs the finished one below it; the hole sets which wait are planned with it.
        // So does each layer of a chain.
        if (holding || chaining) {
            std::vector<HoleWalls::Report> counted(layers.size());
            (chaining ? plan_chain_layers : plan_held_layers)(print, *object, seam_placer,
                config.prefer_clockwise_movements.value, *lowered, results, counted, throw_if_canceled);
            if (HoleWalls::any_hole_walls(*object))
                holes = std::move(counted);
        } else if (joining) {
            joins = choose_joins(print, *object, results, throw_if_canceled);
            if (change_held_for_test)
                for (std::size_t i = 1; i < layers.size(); ++i)
                    change_held_for_test(*object, i, joins[i].held);
            tbb::parallel_for(tbb::blocked_range<std::size_t>(1, layers.size()),
                [&](const tbb::blocked_range<std::size_t> &range) {
                    for (std::size_t i = range.begin(); i < range.end(); ++i) {
                        throw_if_canceled();
                        results[i] = plan_layer(*object, i, seam_placer,
                            config.prefer_clockwise_movements.value, &*lowered, std::move(results[i]), joins[i]);
                    }
                });
        }
        // 'Hole walls': the layers with sets which can wait are planned again without them in the orders.
        if (!holding && !chaining && HoleWalls::any_hole_walls(*object)) {
            std::vector<HoleWalls::Report> counted(layers.size());
            tbb::parallel_for(tbb::blocked_range<std::size_t>(1, layers.size()),
                [&](const tbb::blocked_range<std::size_t> &range) {
                    for (std::size_t i = range.begin(); i < range.end(); ++i) {
                        throw_if_canceled();
                        if (std::optional<LayerResult> visited{plan_visits(print, *object, i, seam_placer,
                                config.prefer_clockwise_movements.value, lowered ? &*lowered : nullptr, results[i],
                                joining ? &joins[i] : nullptr, counted[i])})
                            results[i] = std::move(*visited);
                    }
                });
            holes = std::move(counted);
        }

        // Routes start above the first layer; the 'Hole walls' of the first are counted as well.
        if (!holes.empty())
            m_counts.emplace_back(layers.front(),
                [this, of_holes = std::move(holes.front())]() { HoleWalls::merge(m_hole_walls, of_holes); });
        for (std::size_t i = 1; i < results.size(); ++i) {
            if (results[i].ask) {
                // Climbing paths say so themselves; of the others the plan tells the reason, if it has one.
                const bool climbs_one{std::any_of(results[i].routes.begin(), results[i].routes.end(),
                    [](const Route &route) { return route.climbs; })};
                ClimbOutcome outcome{results[i].climb.value_or(ClimbOutcome{JoinedPath::Reason::NoLowStart})};
                if (climbs_one)
                    outcome.stop.reset();
                else if (!outcome.stop)
                    outcome.stop = JoinedPath::Reason::NoLowStart;
                m_climbs.emplace(layers[i], outcome);
            }
            const bool waits{config.autoemit_temperature_commands.value &&
                TemperatureSettings::from_config(layers[i]->object_config()).waits_between_perimeters()};
            for (const auto &[route, findings] : results[i].findings)
                m_reports[object][route]; // the export counts into it
            m_counts.emplace_back(layers[i],
                [this, object, layer = static_cast<const Layer *>(layers[i]), i, waits,
                    findings = results[i].findings, of_holes = std::move(holes[i])]() {
                    for (const auto &[route, of_route] : findings) {
                        add_layer(m_reports[object][route], of_route, *layer, i);
                        if (of_route.routed && waits)
                            ++m_reports[object][route].temperature_wait_layers;
                    }
                    HoleWalls::merge(m_hole_walls, of_holes);
                });
            m_halves.insert(results[i].halved.begin(), results[i].halved.end());
            m_unscarfed.insert(results[i].unscarfed.begin(), results[i].unscarfed.end());
            m_held_starts.insert(results[i].held_starts.begin(), results[i].held_starts.end());
            for (auto &[islands, order] : results[i].orders) {
                const auto shared{std::make_shared<const std::vector<PrintedLine>>(std::move(order))};
                for (const ExtrusionEntityCollection *island : islands)
                    m_orders.emplace(island, shared);
            }
            for (const auto &[island, start] : results[i].starts)
                m_infill_starts.emplace(island, start);
            for (auto &[island, visits] : results[i].visits)
                m_visits.emplace(island, std::move(visits));
            std::move(results[i].routes.begin(), results[i].routes.end(), std::back_inserter(m_routes));
            m_route_layers.resize(m_routes.size(), {object, i});
        }
    }

    for (const auto &[layer, count] : m_counts)
        count();
    for (const auto &[object, reports] : m_reports)
        for (const auto &[route, report] : reports)
            if (report.join_short > 0)
                BOOST_LOG_TRIVIAL(debug) << "Continuous route join: " << report.join_short
                                         << " walls start where the nozzle arrives, " << report.join_clamped
                                         << " of them at the nearest place which may";

    if (change_route_for_test)
        for (Route &route : m_routes)
            change_route_for_test(route);
    if (change_infill_starts_for_test)
        change_infill_starts_for_test(m_infill_starts);

    for (std::size_t i = 0; i < m_routes.size(); ++i)
        for (const std::vector<const ExtrusionLoop *> *loops : {&m_routes[i].members, &m_routes[i].joined})
            for (const ExtrusionLoop *loop : *loops)
                m_table.emplace(loop, i);
}

void Planner::recount(const std::function<bool(const Layer &)> &printed_elsewhere)
{
    for (auto &[object, reports] : m_reports)
        for (auto &[route, report] : reports)
            report = {};
    m_hole_walls.clear();
    for (const auto &[layer, count] : m_counts)
        if (!printed_elsewhere(*layer))
            count();
}

const ClimbOutcome *Planner::climb_of(const Layer &layer) const
{
    const auto found{m_climbs.find(&layer)};
    return found == m_climbs.end() ? nullptr : &found->second;
}

const Route *Planner::find(const ExtrusionEntity *entity) const
{
    const auto found{m_table.find(entity)};
    return found == m_table.end() ? nullptr : &m_routes[found->second];
}

const Point *Planner::held_start(const ExtrusionEntity *entity) const
{
    const auto found{m_held_starts.find(entity)};
    return found == m_held_starts.end() ? nullptr : &found->second;
}

const std::vector<HoleVisit> *Planner::visits_of(const ExtrusionEntityCollection *island) const
{
    const auto found{m_visits.find(island)};
    return found == m_visits.end() ? nullptr : &found->second;
}

const std::vector<PrintedLine> *Planner::order_of(const ExtrusionEntityCollection *island) const
{
    const auto found{m_orders.find(island)};
    return found == m_orders.end() ? nullptr : found->second.get();
}

const ExtrusionOrder::InfillStart *Planner::infill_start_of(const ExtrusionEntityCollection *island) const
{
    const auto found{m_infill_starts.find(island)};
    return found == m_infill_starts.end() ? nullptr : &found->second;
}

void Planner::count_slowed(const ExtrusionEntity *entity) const
{
    const auto found{m_table.find(entity)};
    if (found == m_table.end())
        return;
    const std::pair<const PrintObject *, std::size_t> &layer{m_route_layers[found->second]};
    const ContinuousRoute route{m_routes[found->second].mode};
    const std::lock_guard<std::mutex> lock{m_mutex};
    if (m_slowed.insert({layer.first, layer.second, route}).second)
        ++m_reports.at(layer.first).at(route).slowed_layers;
}

} // namespace Slic3r::GCode::Routes

#ifndef libslic3r_RoutePlanner_hpp_
#define libslic3r_RoutePlanner_hpp_

#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/JoinedPath/Reasons.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/RouteSteps.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::Seams {
class Placer;
}

// Continuous routes: seams, settings, reasons and the table of routes.
namespace Slic3r::GCode::Routes {

struct Route
{
    std::vector<const ExtrusionLoop *> members;
    const ExtrusionLoop *carrier;
    SmoothPath path;
    double max_mm3_per_mm, tightest_bend;
    // The steepest climb of the path, mm of Z per mm of path: what the speed on the ramp has to respect for
    // the Z jerk. 0: it stays at one height.
    double steepest_rise{0.};
    // [i]: what limits the speed of path[i], a link, an end bead or the ramp (STEP-35). Empty: nothing
    // limits any.
    std::vector<Limit> limits{};
    // As Wall::all_round: the members in front of these are beside their neighbour where the path steps only.
    std::size_t all_round{};
    Moved moved{}; // STEP-46: what of its steps is not at its place
    ContinuousRoute mode{ContinuousRoute::Off}; // of the island it is in (STEP-49)
    // STEP-54: the small loops the path takes along. They are no members of the wall: they decide neither its speed
    // nor what is beside it, and like the members they print nothing of their own.
    std::vector<const ExtrusionLoop *> joined{};
    // Where the path ends on a face (Half height, a thin wall): the nozzle goes on to these points without plastic, over
    // the finished wall, and retracts at the last.
    Points retreat{};
    // Where the path has its seam: the point of its outer line, mm.
    std::optional<Vec2d> seam{};
    // 'Join layers' of Arachne 3D (plan of the order, CL-01): it starts at the height of the layer below, where the
    // infill of that layer ends, and climbs; it is the first thing printed on its layer. The steepest rise of that
    // climb, mm of Z per mm of path, which steepest_rise does not count.
    bool climbs{false};
    double steepest_climb{0.};
    PrintedLast climbs_after{PrintedLast::Infill}; // what it climbs from
    // The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md). Of a layer of a chain: where its
    // path ends, so that the layer above can start there (B and P, InsideEnd); nothing: it cannot.
    std::optional<InsideEnd> end_inside{};
    // Where the layer above starts on it: `path` ends at B, and this is what it printed from there on. The export
    // writes it only where the layer above does not start where the nozzle is.
    SmoothPath tail{};
};

// 'Join layers' of Arachne 3D, of the layer `index` of PrintObject::layers(): nothing, its first path may be joined to
// the layer below as far as the order of the print says: it climbs from the infill of that layer (plan of the order,
// CL-01), or, where that layer has none, it starts inside the thin wall where that one ends. Else what stops it;
// Other: nothing is asked of that layer. The climb is that of the settings of its wall's region.
using ClimbAsks = std::function<std::optional<JoinedPath::Reason>(const PrintObject &object, std::size_t index)>;

// What became of such a layer.
struct ClimbOutcome
{
    std::optional<JoinedPath::Reason> stop{}; // nothing: the first path climbs
    bool corner{false}; // of a climb: it crosses a corner of more than ClimbCorner
    // Of ClimbTooShort: the climb length set, the one from which this one would be joined, and the one from which it
    // fills fully, mm.
    double joins_from{0.}, fills_from{0.}, length{0.};
    // Of InfillAway and ShortLoop: the climb length at which this one would be joined, where the length set keeps it
    // away, mm, and the rise of that climb, mm per mm. 0: it would not.
    double joins_shorter{0.}, shorter_rise{0.};
    // Of a layer of a chain: it is, or was to be, joined inside its thin wall; and of NoLowStart there, why the wall
    // has no crossing.
    bool inside{false};
    std::optional<CrossingUnfit> unfit{};
    // Of a layer joined inside its thin wall: how far its seam lies on from that of the layer below, in print
    // direction, and the length of its outer line there, mm.
    double moved{0.}, lap{0.};
};

// Why a seam on a layer without infill is not that of the layer below.
enum class HoldFailure {
    Painted, // it was painted elsewhere
    Blocked, // the whole perimeter is painted as no place for a seam
    BlockedThere, // that place is painted as no place for a seam: it is held beside it
    Limit,   // the seam move limit
    Unfit,   // no unbroken path fits there
    Unknown, // the place on the layer below is not known
};

// 'Seam on layers without infill' is 'Same as the layer below': where an outer line is to have its seam, and the
// places at which its path is tried with it.
struct HeldSeam
{
    Vec2d place;              // mm, on the line: the seam of the same wall on the layer below
    std::vector<Vec2d> tries; // the best first (held_tries()); not empty
    // Why the first of them is not the held place, and of the seam move limit the way which that would need, mm.
    std::optional<std::pair<HoldFailure, double>> off{};
    // Of a chain of layer changes inside a thin wall: the seam is put at `place`, the one of `tries`, with the path in
    // the crossing order, or the wall keeps the seam of the seam setting. It is not reported as held.
    bool only_joined{false};
};
// By the outer line.
using HeldSeams = std::unordered_map<const ExtrusionLoop *, HeldSeam>;


// Why a small loop which was to be joined to a path is not (STEP-55).
enum class LoopIssue {
    NotBeside,       // no inner line of a path is beside it, or lines of two paths are, or it has no path at all
    NoStraightPiece, // nowhere is it beside the line for long enough
    StepInTheWay,    // a step of the path, its start or end, or another small loop is there
    Overhang,        // a bridge, a line outside the layer below, or another height
};

// A wall without room for its links and joints (Reason::NoRoom): the length of its outer perimeter and the
// length at which they would have room, mm; 0: none was found.
struct NoRoomWall
{
    double length, needed;
};

// 'Continuous route: seam on layers without infill' is 'Where the nozzle arrives': why it is not known where the
// nozzle comes from to a wall, so that the choice does nothing there.
enum class ArrivalUnknown {
    Objects,     // several objects or copies are printed at once
    Extruders,   // several extruders, or a wipe tower
    Support,     // support is printed first
    Skirt,       // so is a skirt or draft shield
    Ironing,     // so is ironing
    CustomGcode, // a colour change, a pause or other custom G-code comes first
    Areas,       // several areas of walls whose order is not known, or which are printed as one
    Before,      // what is printed just before ends at no known place
};

// Why the first path of a layer cannot climb where it is not known where the nozzle comes from.
JoinedPath::Reason join_reason(ArrivalUnknown unknown);

// What the planner and the export counted in one object, of the islands which take one route (STEP-50). The
// warnings of STEP-18 (RouteWarnings) read it; Planner fills it.
struct Report
{
    // Layers and first z of each reason.
    std::map<Reason, std::pair<std::size_t, double>> normal;
    std::size_t routed_layers{};
    // Of them: those on which the temperature of a perimeter role is to be waited for, which happens only before
    // the route starts.
    std::size_t temperature_wait_layers{};
    // Half height: layers with inner perimeters which are in no path, printed as lines of their own (STEP-41,
    // STEP-47), and the first z of them.
    std::size_t separate_layers{};
    double separate_z{};
    // Half height: layers with a thin wall whose outer perimeter on the other side is in no path (STEP-44), and
    // the first z of them.
    std::size_t other_side_layers{};
    double other_side_z{};
    // Both Half heights: layers on which a wall which comes too close to the path of another one gave up its own
    // path, as the second one would run with the lowered nozzle beside the finished first one, and the first z of
    // them. Its perimeters are separate lines.
    std::size_t touching_layers{};
    double touching_z{};
    std::vector<std::size_t> touching_at; // those layers, as indices in PrintObject::layers()
    // STEP-46: layers on which a step was moved because it did not fit at its place, the first z of them and the
    // farthest way, mm: between inner perimeters, at the seam of the outer one, onto a hole's external.
    struct MovedSteps
    {
        std::size_t layers{};
        double z{}, mm{};
    };
    MovedSteps moved_inner, moved_seam, moved_hole;
    // The join at the infill start (RouteJoin): the layers on which a wall joins there, and the farthest way its seam
    // moved from where the seam setting puts it, mm; the layers on which the seam move limit refused every start, with
    // the farthest way one would have needed; those on which the join stays at a painted seam, on which every place
    // is painted as no place for one, on which the path does not fit at the start, on which no start is beside the
    // wall, and on which other lines are printed after the paths.
    MovedSteps join_moved, join_beyond;
    struct LayersOf
    {
        std::size_t layers{};
        double z{};
    };
    LayersOf join_painted, join_blocked, join_unfit, join_far, join_apart;
    // 'Continuous route: seam on layers without infill' is 'Where the nozzle arrives': whether walls ask for it, and
    // the layers without infill on which a seam was moved for it, with the farthest way from where the seam setting
    // puts it, mm.
    bool join_arrival{};
    MovedSteps join_arrived;
    // Of walls which ask for it: the layers without infill on which the choice does nothing, as it is not known where
    // the nozzle comes from, by the cause.
    std::map<ArrivalUnknown, LayersOf> join_unknown;
    // 'Same as the layer below': the layers on which a path has its seam where it is held, with the farthest way from
    // where the seam setting puts it, mm; the farthest way of such a seam from the held place, mm; and the layers on
    // which a seam is not held, by the cause, with the farthest way one would have needed for the seam move limit.
    MovedSteps held;
    double held_off{};
    std::map<HoldFailure, MovedSteps> hold_failed;
    // STEP-07: walls which start where the nozzle arrives, and of them those for which that place is outside where a
    // short start may be, so that they start at the nearest place which may.
    std::size_t join_short{}, join_clamped{};
    // The crossing order of a thin wall (Half height, 'Continuous route: thin wall order'): the layers on which a thin
    // wall is printed in it, and those on which one which asks for it is printed with the hole last, by the cause,
    // with the first z of each.
    std::size_t crossing_layers{};
    std::map<CrossingUnfit, LayersOf> hole_last;
    // mm: the longest line which the crossing needed of a wall refused for a short one.
    double crossing_needs{};
    // Layers with a wall in the crossing order whose hole seam is asked for elsewhere than at its joint, and the
    // most that joint reaches behind the outer seam there, mm.
    MovedSteps crossing_hole_join;
    // %: the highest 'minimum joint flow' of the walls in the crossing order.
    double joint_flow{};
    // Layers on which the thin walls are printed in other orders than on the layer below which has some.
    std::size_t order_changes{};
    // Of that layer: whether walls are in the crossing order on it and whether walls keep the hole last.
    std::pair<bool, bool> last_orders{};
    // The same of steps which had no place within their limit (MoveLimits), with the farthest way one would have
    // needed: those of a wall which has no path for it, and of inner perimeters which are in none. at_paint: walls
    // without a path as the step off the external behind a painted seam is past the hidden limit.
    MovedSteps beyond_seam, beyond_hidden, beyond_at_paint;
    // Layers on which a painted seam stopped a path: the step onto the external does not fit there.
    std::size_t painted_layers{};
    double painted_z{};
    std::size_t slowed_layers{}; // D27 and the Z jerk, counted by count_slowed() during the export
    // Layers with a route that is kept although all its joints line up (STEP-17, default protection).
    std::size_t lined_up_layers{};
    // Layers with a route that is kept although Strict is not met: Strict only warns (STEP-38).
    std::size_t strict_unmet_layers{};
    // Layers with a route of Half height on a thin wall which joins the hole's external at the outer seam
    // although the holes setting, the Rotating seam's "Seam on holes" or a seam painted on the hole asks for
    // another place (STEP-37, STEP-38).
    std::size_t hole_join_layers{};
    // D24, STEP-38: layers with a route beside which finished material stands too close for the lowered nozzle,
    // the first z of them, what it is and how close.
    std::size_t too_close_layers{};
    double too_close_z{};
    TooClose too_close;
    // On some layer it stands more than half that layer above the nozzle: only what is finished when one object
    // is printed after the other does.
    bool too_close_above_half{};
    // Of the walls without room: one on the first such layer, nothing where its plan had room and its geometry
    // had not; whether a thin wall was among them, and whether a shorter ramp would make room.
    std::optional<NoRoomWall> no_room;
    bool no_room_thin{};
    bool no_room_ramp{};
    // 'Internal seam offset: holes' on the layers of which an advice speaks, as a height range can set it: those
    // with a thin wall without room, and those on which Strict is not met. 'Same as outer' if one of them has
    // it; nothing: no such layer.
    std::optional<InternalSeamOffsetHoles> no_room_holes, strict_holes;
    // STEP-50: layers with a wall of which a modifier or a part with another continuous route covers only the
    // smaller part, and the first z of them.
    std::size_t covered_layers{};
    double covered_z{};
    // STEP-55: the small loops which were to be joined to a path and were not, by the reason: layers, the first z
    // of them and loops; and how many were joined.
    struct UnjoinedLoops
    {
        std::size_t layers{};
        double z{};
        std::size_t loops{};
    };
    std::map<LoopIssue, UnjoinedLoops> unjoined;
    std::size_t joined_loops{};
    // Both Half heights: layers on which walls are printed as usual because an area printed with another extruder
    // comes too close to their lowered moves: which of the two is finished first cannot be told. And the first z.
    std::size_t other_extruder_layers{};
    double other_extruder_z{};
    // Half loops and One crossing: layers with a route on a wall whose outer perimeter hangs over so far that the
    // dynamic overhang speed or fan acts on it, a part of it being laid before its inner neighbour; and the first z.
    std::size_t overhang_layers{};
    double overhang_z{};
};

// The reports of one object, by route: an object with height ranges or modifiers can have several.
using Reports = std::map<ContinuousRoute, Report>;

// 'Hole walls' in Half height: a hole set which waits for the infill of its island.
struct HoleVisit
{
    HoleWalls::Stop stop;           // its line: in printed_fills(layer, island, nothing, infill_start_of(the walls))
    std::vector<PrintedLine> lines; // taken out of the island's order, as they are printed
    // Of a set with lowered paths: the ramp of the infill line down to the stop, none where the line starts there,
    // and the first and last point of the paths, mm.
    std::optional<HoleWalls::Ramp> ramp{};
    std::optional<Vec2d> starts{}, ends{};
    HoleWalls::RampShape shape{}; // the numbers of the ramp's settings
};

class Planner
{
public:
    // Plans the routes of all objects of `print` and forgets those of an earlier call. `seam_placer`
    // must have been initialized with the same objects. The routes hold pointers to the loops of the
    // objects. `config` is that of the print, or what a test changed of it.
    void init(
        const Print &print,
        const Seams::Placer &seam_placer,
        const PrintConfig &config,
        const std::function<void()> &throw_if_canceled,
        const ClimbAsks &climbs = {}
    );
    // Of a layer of which a climb was asked, what became of it; nullptr: none was asked, or no route was planned.
    const ClimbOutcome *climb_of(const Layer &layer) const;
    const Route *find(const ExtrusionEntity *entity) const; // nullptr: not part of a route
    // The hole sets of this island which wait for its infill; nullptr: none. Its order holds the other lines.
    // Where an outer line which is printed on its own starts, so that its seam is that of the layer below; nullptr:
    // the seam setting places it.
    const Point *held_start(const ExtrusionEntity *entity) const;

    const std::vector<HoleVisit> *visits_of(const ExtrusionEntityCollection *island) const;
    // 'Hole walls': the sets of the islands with a route which do not wait, and why.
    const HoleWalls::Report &hole_walls_report() const { return m_hole_walls; }
    // The order in which the lines of this island are printed (STEP-41); nullptr: that of the island. Islands
    // which come close to each other where the nozzle is lowered share one order, the same vector: it is to be
    // printed once, at the first of them. Also asked of a fill of an area without perimeters.
    const std::vector<PrintedLine> *order_of(const ExtrusionEntityCollection *island) const;
    // Where the infill of this island of perimeters is to start; nullptr: where the chain of the fills takes it.
    const ExtrusionOrder::InfillStart *infill_start_of(const ExtrusionEntityCollection *island) const;
    // Whether this line is printed as two halves, one before and one after the paths of its island.
    bool in_halves(const ExtrusionEntity *entity) const { return m_halves.count(entity) > 0; }
    // Whether this line must not start with a scarf, which begins below the layer: a line in halves, an outer one of
    // a wall which gave up its path, and any line whose scarf would run beside a finished path or line in halves.
    bool takes_no_scarf(const ExtrusionEntity *entity) const { return in_halves(entity) || m_unscarfed.count(entity) > 0; }
    const std::map<const PrintObject *, Reports> &reports() const { return m_reports; }
    // Counts the reports again without the layers all of whose walls something else orders (a planner of the export):
    // the reports tell of what the routes print. After init(), before anything reads them.
    void recount(const std::function<bool(const Layer &)> &printed_elsewhere);
    // Counts the layer of the route of `entity` in slowed_layers of its object and route (D27): each layer
    // once, however often it is called. Thread-safe against other calls of itself; reports() is to be read
    // when the export is done.
    void count_slowed(const ExtrusionEntity *entity) const;
    // For tests only: when set, init() calls it for each route it planned, so that a test can export a
    // path that no topology builds yet. Empty otherwise.
    inline static std::function<void(Route &)> change_route_for_test{};
    // For tests only: when set, init() hands it the starts of the infill, so that a test can set them.
    inline static std::function<void(std::unordered_map<const ExtrusionEntityCollection *, ExtrusionOrder::InfillStart> &)>
        change_infill_starts_for_test{};
    // For tests only: when set, init() hands it the held seams of each layer which joins, so that a test can set them;
    // where they are taken from the layer below, those are the estimates.
    inline static std::function<void(const PrintObject &, std::size_t layer, HeldSeams &)> change_held_for_test{};
    // 'Same as the layer below': how many times the layers whose held seams were estimated wrongly are planned again
    // together, before the rest is finished one layer after another. A test sets 0.
    inline static int held_rounds{3};
    // How init() has lines in no path printed (STEP-47). Changed by tests and measurements only.
    inline static UnjoinedLines unjoined_lines{UnjoinedLinesPrinted};

private:
    std::vector<Route> m_routes;
    std::unordered_map<const ExtrusionEntity *, std::size_t> m_table; // loop -> its route in m_routes
    std::unordered_map<const Layer *, ClimbOutcome> m_climbs;
    // Of both Half heights: the islands whose lines are printed in another order, or the fills of an area without
    // perimeters which wait for one, the lines in halves, and those which take no scarf.
    std::unordered_map<const ExtrusionEntityCollection *, std::shared_ptr<const std::vector<PrintedLine>>> m_orders;
    std::unordered_set<const ExtrusionEntity *> m_halves;
    std::unordered_set<const ExtrusionEntity *> m_unscarfed;
    // Outer lines printed on their own, where they start.
    std::unordered_map<const ExtrusionEntity *, Point> m_held_starts;
    std::unordered_map<const ExtrusionEntityCollection *, std::vector<HoleVisit>> m_visits;
    HoleWalls::Report m_hole_walls;
    // Of each planned layer, what it adds to the reports.
    std::vector<std::pair<const Layer *, std::function<void()>>> m_counts;
    // By the island of perimeters.
    std::unordered_map<const ExtrusionEntityCollection *, ExtrusionOrder::InfillStart> m_infill_starts;
    // Object and layer index of each route of m_routes.
    std::vector<std::pair<const PrintObject *, std::size_t>> m_route_layers;
    // What count_slowed() writes: the layers counted so far, and m_reports.
    mutable std::set<std::tuple<const PrintObject *, std::size_t, ContinuousRoute>> m_slowed;
    mutable std::map<const PrintObject *, Reports> m_reports;
    mutable std::mutex m_mutex;
};

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RoutePlanner_hpp_

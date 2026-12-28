#ifndef libslic3r_RouteHalfHeight_hpp_
#define libslic3r_RouteHalfHeight_hpp_

#include <optional>

#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/PrintConfig.hpp"

// Continuous routes: the two plans of Half height (STEP-23 and STEP-32, thin walls STEP-25). The planner
// takes them only behind the checks of STEP-24, which make the lowered nozzle safe.
namespace Slic3r::GCode::Routes {

// Both plans lay all internals in the lower half of the layer, go onto the external, ramp up to the full
// height, lap it and fade over its own ramp, go back and lay all internals in the upper half. The link onto
// the external ends at the wall coordinate 0, where the ramp starts. They have end ramps: `start` and `end`
// are the middles of the fades, each as long as the link onto and off the external.
// A thin wall: the internals are the loops between the two externals, and the reference external is the
// contour's. The hole's external is printed once, at full height and without a ramp, after the internals
// of the lower half, so nothing is laid below the height of the layer after it. The two orders differ in
// when and how (shape.overlap is not read by either Half height).
// NoRoom if two links and the ramp do not fit into half a lap; else as below. Nothing is moved.

// Half height (route B of the prototype, variant b1): every internal is printed whole. The path starts on
// the innermost internal, takes the internals outwards, the external, and the internals inwards again. The
// links of the lower half are all just before the seam, one lap apart, those of the upper half all just
// behind the ramp. A wall with infill ends there, where it started. A thin wall goes on from the innermost
// internal onto the hole's external, beside the links of the upper half, laps it once and ends on it: one
// link onto it and none back, so no two links cross (STEP-37). Neither the offset nor the holes setting nor
// a painted seam is read.
PlanResult half_height(const Request &request);

// Half height + half loops (variant b3 with upper shift 0, D29): the path starts on the loop beside the
// external, and each half goes inwards and back with one crossing per pair of internals. Next to the
// external the crossing is at the offset, each further one inwards follows CrossingGap after the previous
// one. A thin wall goes onto the hole's external in the upper half, at the innermost internal, and
// back: the two links cross, both centred on hole_joint_place().
// NoRoom if a crossing does not fit between the links onto and off the external; a thin wall also if the
// hole's joint meets the contour's joint and ramp on the one internal, or the crossing beside the hole.
PlanResult half_height_half_loops(const Request &request);

// The three lines and the layer of a thin wall, for crossing_span().
struct CrossingWall
{
    double external_section, internal_section, hole_section; // mm2
    double external_spacing, internal_spacing, hole_spacing; // mm
    double external_width, height, nozzle_flat;              // mm
    double margin{ClearanceMargin};                          // mm, kept beside the flat
};

// Where the parts of the joint of the crossing order lie (CrossingSpan); `min_flow` is the least plastic of a piece,
// in full lines of the hole. Nothing if the nozzle would have to go down too near the outer line (NoPlace).
std::optional<CrossingSpan> crossing_span(const CrossingWall &wall, const Shape &shape, double min_flow);

struct CrossingPlan
{
    std::optional<Plan> plan;
    std::optional<CrossingUnfit> unfit;
};

// The crossing order of a thin wall (plan 2026-12-27-thin-wall-crossing-order): as half_height() up to the outer
// line's second passage; from there across the internal onto the hole's line, which starts low, and back onto the
// internal in the upper half, where the path ends. Nothing and why: NotOneInternal, ShortLink or ShortHole.
CrossingPlan half_height_crossing(const Request &request, const CrossingSpan &span);

// The way behind the seam up to which the joint of the crossing order reaches, mm of the outer line: span.x1 is a
// length on the internal, which is shorter on a round wall. For a request half_height_crossing() has planned.
double crossing_reach(const Request &request, const CrossingSpan &span);

// STEP-06: where the path of a plan of half_height() may start, in the wall coordinate: from its last tip forwards to
// a link before its first lower link leaves. `from` <= `to`, less than a lap apart. Nothing for a plan which has no
// short form: of a thin wall, or with one inner line only.
struct Landing
{
    double from, to;
};
std::optional<Landing> landing_of(const Plan &plan, const Request &request);

// STEP-06: moves the start of a plan of half_height() to request.lands, or to the nearer end of where it may start,
// by the places of its links, slid ones included. Without request.lands or a short form the plan stays as it is.
void land(Plan &plan, const Request &request);

// Thin walls: half_height() joins the hole's external at the outer seam, beside the other joins. True if
// the holes setting, or a seam painted on the hole, asks for a place away from them (hole_joint_place()).
// `reach`: of the crossing order, up to which the joins lie (crossing_reach()); without it a link behind the ramp.
bool hole_join_asked_elsewhere(const Request &request, std::optional<double> reach = std::nullopt);

// HalfTooThin if half a layer is below the minimum layer height of the extruder (1-based).
std::optional<Reason> half_height_refusal(const PrintConfig &config, int extruder, double layer_height);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteHalfHeight_hpp_

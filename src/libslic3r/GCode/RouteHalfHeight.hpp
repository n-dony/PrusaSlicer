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
// contour's. In the upper half only, at the innermost internal, the path goes onto the hole's external,
// which it prints at full height as a joint without a ramp and back: the two links cross, both centred on
// hole_joint_place() (shape.overlap is not read by either Half height). So nothing is laid below the height
// of the layer after it.
// NoRoom if two links and the ramp do not fit into half a lap; else as below. Nothing is moved.

// Half height (route B of the prototype, variant b1): every internal is printed whole. The path starts on
// the innermost internal, takes the internals outwards, the external, and the internals inwards again, and
// ends where it started. The links of the lower half are all just before the seam, one lap apart, those of
// the upper half all just behind the ramp. The offset is not read; on a thin wall it may set the hole's
// joint. A thin wall is NoRoom if that joint meets the contour's joint and ramp on the one internal, or the
// links of the upper half.
PlanResult half_height(const Request &request);

// Half height + half loops (variant b3 with upper shift 0, D29): the path starts on the loop beside the
// external, and each half goes inwards and back with one crossing per pair of internals. Next to the
// external the crossing is at the offset, each further one inwards follows CrossingGap after the previous
// one. NoRoom if a crossing does not fit between the links onto and off the external; a thin wall also if
// the hole's joint meets the contour's joint and ramp on the one internal, or the crossing beside the hole.
PlanResult half_height_half_loops(const Request &request);

// HalfTooThin if half a layer is below the minimum layer height of the extruder (1-based).
std::optional<Reason> half_height_refusal(const PrintConfig &config, int extruder, double layer_height);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteHalfHeight_hpp_

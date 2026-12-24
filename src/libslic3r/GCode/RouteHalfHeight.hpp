#ifndef libslic3r_RouteHalfHeight_hpp_
#define libslic3r_RouteHalfHeight_hpp_

#include <optional>

#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/PrintConfig.hpp"

// Continuous routes: the plan of Half height (STEP-23, thin walls STEP-25). The planner takes it only
// behind the checks of STEP-24, which make the lowered nozzle safe.
namespace Slic3r::GCode::Routes {

// Half height (route B of the prototype, variant b3 with upper shift 0, D29). The path starts on the loop beside the external, lays all internals in the lower half of the
// layer, goes onto the external, ramps up to the full height, laps it and fades over its own ramp, goes
// back and lays all internals in the upper half, ending where it started. The link onto the external ends
// at the wall coordinate 0, where the ramp starts. In each half the crossing between the loop beside the
// external and the next one inwards is at the offset, each further one inwards follows CrossingGap after
// the previous one. The plan has end ramps: `start` and `end` are the middles of the fades, each as long
// as the link onto and off the external, whose place they share.
// A thin wall: the internals are the loops between the two externals, and the reference external is the
// contour's. In the upper half only, at the innermost internal, the path goes onto the hole's external,
// which it prints at full height as a joint with an overlap and without a ramp, centred on
// hole_joint_place(), and back. So nothing is laid below the height of the layer after it.
// NoRoom if two links and the ramp do not fit into half a lap, or if a crossing does not fit between
// the links onto and off the external; thin walls also if the hole's joint meets the contour's joint and
// ramp on the one internal, or the crossing beside the hole: nothing is moved.
PlanResult half_height(const Request &request);

// HalfTooThin if half a layer is below the minimum layer height of the extruder (1-based).
std::optional<Reason> half_height_refusal(const PrintConfig &config, int extruder, double layer_height);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteHalfHeight_hpp_

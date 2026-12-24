#ifndef libslic3r_RouteOneCrossing_hpp_
#define libslic3r_RouteOneCrossing_hpp_

#include "libslic3r/GCode/RouteTopology.hpp"

// Continuous routes: the plan of One crossing (STEP-21). Owner: stream F (round 2).
namespace Slic3r::GCode::Routes {

// One crossing (route C of the prototype). The path starts on the loop beside the external at the
// offset, enters the external at the wall coordinate 0 (the joint of half_loops()), laps it, comes back
// to the offset and prints the other loops one lap each, joined there by parallel links, ending on the
// innermost one. So the loops are crossed at one place only, the external joint. The plan has end ramps:
// `start` and `end` are the places of their middles, both at the offset, and each reaches half a link
// beyond. NoRoom if the offset is closer to 0 than half the overlap and half of the two links that would
// meet on the loop beside the external, or if two links would meet elsewhere: nothing is moved.
// With 2 loops there is no other link: the plan is that of half_loops(), without end ramps.
// A thin wall has a joint on both externals, the hole's at hole_joint_place(): the parallel links join the
// internals only, and on the internal beside the hole the path goes onto the hole's external and back. The
// same room is asked there as beside the contour's external. With one internal there is no parallel link:
// the plan is that of half_loops().
PlanResult one_crossing(const Request &request);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteOneCrossing_hpp_

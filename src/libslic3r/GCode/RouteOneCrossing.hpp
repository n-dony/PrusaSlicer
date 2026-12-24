#ifndef libslic3r_RouteOneCrossing_hpp_
#define libslic3r_RouteOneCrossing_hpp_

#include "libslic3r/GCode/RouteTopology.hpp"

// Continuous routes: the plan of One crossing (STEP-21). Owner: stream F (round 2).
namespace Slic3r::GCode::Routes {

// Stream F writes; the Lead calls it from the planner when merging round 2. With 2 loops it returns
// what half_loops() returns (FINDING-14). Refuses everything until it is written.
PlanResult one_crossing(const Request &request);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteOneCrossing_hpp_

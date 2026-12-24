#ifndef libslic3r_RouteProtection_hpp_
#define libslic3r_RouteProtection_hpp_

#include <cstddef>

#include "libslic3r/GCode/RouteTopology.hpp"

// Continuous routes: the two protection rules (STEP-17). Owner: stream E (round 2).
namespace Slic3r::GCode::Routes {

// A loop, or a pair of neighbour loops, is joined at a wall coordinate by a link which covers it there,
// over the whole length of the link; a joint onto and off an external covers everything from the start
// of its first link to the end of its second. `request` is the one the plan was made from.

// The most loops which have a link, or the start or end of the path, at one place of the wall, on
// whatever level. "Strict" holds if it is below the number of loops.
std::size_t most_joined_loops(const Plan &plan, const Request &request);

// The most pairs of neighbour loops joined at one place of the wall on one level. An external joint is
// on every level. "No lined-up opening" holds if it is below the number of pairs, loops - 1.
std::size_t most_joined_pairs(const Plan &plan, const Request &request);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteProtection_hpp_

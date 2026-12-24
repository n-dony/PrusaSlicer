#ifndef libslic3r_RouteClearance_hpp_
#define libslic3r_RouteClearance_hpp_

#include <vector>

#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/Point.hpp"

// Continuous routes: whether the lowered moves of a route stay clear of finished material (D24).
// Owner: stream C (from STEP-24). No Print in the check itself, so that it can be tested without one.
namespace Slic3r::GCode::Routes {

// A piece of a route below the height of its layer: a lower half or a ramp.
struct LoweredSegment
{
    Vec2d from, to;  // mm
    double nozzle_z; // mm, the lowest of the two ends
};

// Finished material: the centre line of a bead.
struct FinishedLine
{
    Vec2d from, to; // mm
    double width;   // mm
    double top_z;   // mm
};

// The lowered segments of the path of a route printed at `print_z`, at the heights _extrude() writes.
std::vector<LoweredSegment> lowered_segments(const GCode::SmoothPath &path, double print_z);

// Smallest allowed distance in mm, centre to centre, from a lowered nozzle to a bead of this width that
// stands higher than it (D24).
double clearance(double nozzle_flat_diameter, double bead_width);

// Whether every lowered segment keeps that distance from every finished line that stands higher than its
// nozzle. `finished` must hold neither the route itself nor what is certainly printed after it; anything
// else may be in it.
bool stays_clear(
    const std::vector<LoweredSegment> &lowered,
    const std::vector<FinishedLine> &finished,
    double nozzle_flat_diameter
);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteClearance_hpp_

#ifndef libslic3r_RouteClearance_hpp_
#define libslic3r_RouteClearance_hpp_

#include <algorithm>
#include <limits>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"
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

// What finished material is, as the warning names it. Unknown: it cannot be told what stands there.
enum class Material { GapFill, Wall, Infill, Support, Skirt, Brim, WipeTower, OtherObject, Unknown };

// A set of them, one bit each.
using Materials = unsigned;
constexpr Materials materials_of(const Material material) { return 1u << static_cast<unsigned>(material); }

// Finished material: the centre line of a bead.
struct FinishedLine
{
    Vec2d from, to; // mm
    double width;   // mm
    double top_z;   // mm
    Material material{Material::Wall};
};

// The lowered segments of the path of a route printed at `print_z`, at the heights _extrude() writes.
std::vector<LoweredSegment> lowered_segments(const GCode::SmoothPath &path, double print_z);

// Smallest allowed distance in mm, centre to centre, from a lowered nozzle to a bead of this width that
// stands higher than it (D24).
double clearance(double nozzle_flat_diameter, double bead_width, double margin = ClearanceMargin);

// What stands too close for the lowered nozzle, as the warning tells it (STEP-38).
struct TooClose
{
    Materials materials{0}; // 0: nothing
    // mm, the smallest gap between the flat of the nozzle and a bead of these: the distance of the centre lines
    // less half the flat and half the width; negative: they overlap. Infinity: not known.
    double gap{std::numeric_limits<double>::infinity()};
    // mm, how far the highest of these stands above a nozzle it is too close to; 0: not known.
    double above{0.};

    void add(const TooClose &other)
    {
        materials |= other.materials;
        gap = std::min(gap, other.gap);
        above = std::max(above, other.above);
    }
};

// The finished lines that stand higher than the nozzle of a lowered segment and closer to it than that.
// `finished` must hold neither the route itself nor what is certainly printed after it; anything else may be
// in it.
TooClose too_close(
    const std::vector<LoweredSegment> &lowered,
    const std::vector<FinishedLine> &finished,
    double nozzle_flat_diameter,
    double margin = ClearanceMargin
);

// Whether too_close() finds nothing.
bool stays_clear(
    const std::vector<LoweredSegment> &lowered,
    const std::vector<FinishedLine> &finished,
    double nozzle_flat_diameter,
    double margin = ClearanceMargin
);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteClearance_hpp_

#ifndef libslic3r_RouteGeometry_hpp_
#define libslic3r_RouteGeometry_hpp_

#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/Point.hpp"

// Continuous routes: points, flow and height. No Print, Layer or config here.
namespace Slic3r::GCode::Routes {

struct LoopLine // closed, print direction, one attribute per segment
{
    std::vector<Vec2d> points; // mm; the last point repeats the first
    std::vector<ExtrusionAttributes> attributes; // [i] belongs to the segment points[i] -> points[i + 1]
    std::vector<double> arc; // mm along the loop at each point; back() is the length of the loop
};

// A loop from its closed polyline and the attributes of its segments. Segments of no length are
// dropped.
LoopLine make_loop_line(const std::vector<Vec2d> &points, const std::vector<ExtrusionAttributes> &attributes);

struct Sample
{
    Vec2d point;
    double t;
    double section; // mm2, of the segment ending here
    double z;       // 0..1 of the layer, of the segment ending here
    std::size_t loop;
    std::size_t segment; // of that loop: the segment ending here takes its attributes
};

struct Built
{
    std::vector<Sample> samples;
    double tightest_bend; // mm
};

// Logistic curve of steepness k, scaled to go from 0 at u <= 0 to 1 at u >= 1.
double sigmoid(double u, double steepness);

// Flow of the two passes of an external joint with an overlap, as fractions of a full bead: the one that
// enters the external and, one lap later, the one that leaves it (ringlib.joint_flows of the prototype).
// x is mm of the external from the centre of the entry link, `half` half the link and `shift` the overlap,
// which is above 0. Both are 1 below -half and above shift + half.
std::pair<double, double> joint_flows(double x, double half, double shift, double steepness);

// Flow of a pass at u, 0 to 1 along its link, where two passes cross: dips by the taper, so that with a
// full taper the two add up to one bead in the middle.
double crossing_flow(double u, const Shape &shape);

// The points of a route. `loops` are those of the wall, innermost first; the last one is the reference
// external, and `reference_t0` is the arc length on it where the wall coordinate is 0. Nothing is
// returned if a link cannot be followed (neither of its loops has the other beside it all along; the two
// links of a joint have to follow the same one), if two links overlap on one pass, or if the plan has
// levels, which are not built yet. A joint with an overlap fades its two passes by joint_flows(); a
// crossing, and a joint without an overlap, dips by crossing_flow().
// End ramps: a plan with them starts and ends with a narrowed bead, one link long, whose middle is at
// plan.start and plan.end, so the path reaches half a link beyond both. Each ramp fills what a Plain link
// of the plan at the same place leaves of it (off the first loop at the start, onto the last loop at the
// end): the two beads lie side by side and their flows add up. Without such a link nothing is returned.
std::optional<Built> build(
    const std::vector<LoopLine> &loops, const Plan &plan, const Shape &shape, double reference_t0
);

// One element per stretch of one loop, width and height, with the attributes of that loop and without
// its overhang attributes. The first point of an element repeats the last point of the previous one.
SmoothPath to_smooth_path(const std::vector<Sample> &samples, const std::vector<LoopLine> &loops, double layer_height);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteGeometry_hpp_

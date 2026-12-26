#ifndef libslic3r_RouteGeometry_hpp_
#define libslic3r_RouteGeometry_hpp_

#include <cstddef>
#include <limits>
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
    // Height of the element of the segment ending here, as a share of the layer height: 0.5 for a half
    // bead of Half height.
    double height{1.};
    // Tightest bend (mm) of the link or end bead the segment ending here belongs to; infinity: it is on
    // neither.
    double bend{std::numeric_limits<double>::infinity()};
    // Set on the link onto the hole's external of Half height alone: the width (mm) to be written. The height of
    // the segment then follows from it and its section.
    std::optional<double> across;
};

// What limits the speed of one element of the path of a route besides the speed of the route (STEP-35).
struct Limit
{
    // mm, of its link or end bead; infinity: it is on neither.
    double bend{std::numeric_limits<double>::infinity()};
    bool climbs{false}; // on the ramp: Z rises
    bool operator==(const Limit &other) const { return bend == other.bend && climbs == other.climbs; }
};

struct Built
{
    std::vector<Sample> samples;
    double tightest_bend; // mm
    // The steepest climb of the path, in layer heights per mm of path; 0: it stays at one height.
    double steepest_rise{0.};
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
// levels other than those of Half height (below). Nothing either if a loop is too short for the links on
// it, their halves lying over each other; `refusal`, if given, is then set to NoRoom.
// A joint with an overlap fades its two passes by joint_flows(); a crossing, and a joint without an
// overlap, dips by crossing_flow().
// End ramps: a plan with them starts and ends with a narrowed bead, one link long, whose middle is at
// plan.start and plan.end, so the path reaches half a link beyond both. Each ramp fills what a Plain link
// of the plan at the same place leaves of it (off the first loop at the start, onto the last loop at the
// end): the two beads lie side by side and their flows add up. Without such a link nothing is returned.
// Half height (a plan of half_height() or half_height_half_loops()): the path on the lower and upper level has
// half beads, at half the
// layer height and at the full one; its end ramps share their places with the links onto and off the
// external. The link onto the external ends at its place in the plan; on a wall without a corner there it
// may miss that place by spacing x CornerAngle / 2, as on a hole no link ends everywhere. There the
// external climbs from half to full height on a straight ramp of shape.ramp mm, its flow rising with it,
// laps at full height and fades over its own ramp. The ramp and the fade are cut at the same places, in
// segments of at most RampStep, so that the two add up to one bead.
// A thin wall in Half height also goes onto the hole's external, loop 0, from the upper level, at the
// height of the layer and without a ramp. A link of it is as high as the wall it is on: up to its middle as
// the loop it leaves, after it as the loop it goes to, so half a bead on the internal and a full one on the
// external. In half_height_half_loops() two links, onto it and off it, cross, and each has the bead of the
// wall it is on (STEP-36). In half_height() there is one link, onto it: its plastic goes from the half bead to
// the full one along the S-curve, its written width from that of the one wall to that of the other, with the
// height which gives both (STEP-38), and the path ends on the external with its narrowed bead there, on the side
// of the hole's face (STEP-37). Half height reads neither shape.overlap nor, at this joint, shape.taper.
std::optional<Built> build(
    const std::vector<LoopLine> &loops, const Plan &plan, const Shape &shape, double reference_t0,
    Refusal *refusal = nullptr
);

// One element per stretch of one loop, width and height, with the attributes of that loop and without
// its overhang attributes. The first point of an element repeats the last point of the previous one.
// With `limits`, an element also ends where what limits its speed changes, and (*limits)[i] is that of
// element i.
SmoothPath to_smooth_path(
    const std::vector<Sample> &samples, const std::vector<LoopLine> &loops, double layer_height,
    std::vector<Limit> *limits = nullptr
);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteGeometry_hpp_

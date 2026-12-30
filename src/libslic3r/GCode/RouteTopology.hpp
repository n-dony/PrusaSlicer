#ifndef libslic3r_RouteTopology_hpp_
#define libslic3r_RouteTopology_hpp_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"

// Continuous routes: which loop, where and in which order. No Print, Layer or config here.
namespace Slic3r::GCode::Routes {

enum class Level { Full, Lower, Upper };
enum class LinkKind { Crossing, Joint, Plain }; // Joint = onto or off an external

struct Link
{
    double at;
    std::size_t from, to;
    LinkKind kind;
    Level level_after{Level::Full};
    // STEP-46, Half height: mm along the outer one of its two loops, from the place of the neighbouring step nearer
    // the external; 0 or below in the lower half, 0 or above in the upper one. Of the step off the external: how
    // much later than the ramp behind the step onto it.
    double slide{0.};
};

// The joint of the crossing order of a thin wall (half_height_crossing()): mm along the wall, measured on the
// internal, from the end of the link onto the outer line one lap after its ramp began: the outer line's second
// passage.
struct CrossingSpan
{
    double fade_lag; // the outer line's fade starts this late
    double thread;   // the least plastic of the first piece of the internal, in full lines of the hole
    double xs;       // the first piece leaves the outer line
    double d0;       // it is over the internal and starts to go down
    double d1;       // it is on the hole's line, at half height
    double h1;       // the hole's line has reached the full height
    double x0, x1;   // the step off the hole's line onto the internal; x1 ends the joint
    double place;    // wall coordinate of 0; set by half_height_crossing()
    double flat;     // mm: the nozzle's flat the span is made for
    double margin{ClearanceMargin}; // mm: kept beside it
};

// Why a thin wall which asks for the crossing order is printed with the hole last.
enum class CrossingUnfit { NotOneInternal, ShortLink, ShortHole, NoPlace, Corner, HangsOut, Blocked, TooLow, NoPath };

// What is printed last before a climb: the path climbs from where that ends.
enum class PrintedLast { Infill, Wall };

// 'Join layers' of Arachne 3D (plan of the order, CL-01): a short start which climbs from the top of the layer below to
// the lower half, over `length` mm of the innermost line in place of one link length.
struct Climbing
{
    double length;
    std::optional<double> steepness; // of its S-shaped curve, that of the links; none: a straight slope
    double extra;                    // more plastic on it, a share
    PrintedLast after{PrintedLast::Infill};
};

struct Plan
{
    double start, end;      // wall coordinate; end >= start
    std::size_t first_loop; // 0-based, 0 = innermost (thin wall: the hole's external)
    Level first_level{Level::Full};
    std::vector<Link> links; // strictly increasing `at`
    bool end_ramps{false};   // narrowed beads at both ends (One crossing, both Half heights)
    // STEP-06, half_height(): the path starts on its first loop at `start` without a narrowed bead, the flow rising
    // over one link length (Request::lands).
    bool lands{false};
    // With it, set: that start climbs (Request::climb).
    std::optional<Climbing> climb{};
    // Set: the crossing order of a thin wall, three loops and one internal.
    std::optional<CrossingSpan> crossing{};
};

struct Shape
{
    double link, overlap, ramp, taper, steepness; // mm, mm, mm, 0..1, -
    // false: build() leaves out the flow rule at joints (RouteDefaults), as the prototypes do. Only tests set it.
    bool joint_flow{true};
    Tuning tuning{};
};

// Thin walls (D28): where the external of the hole joins the route (not read by half_height(), which joins it
// at the seam). Alternate: the joints go through the wall from the contour's at 0, in turn at the offset and
// at 0. SameAsOuter: at 0. Opposite: half the reference external from 0.
enum class HoleSeam { Alternate, SameAsOuter, Opposite };

struct ThinWall
{
    HoleSeam holes{HoleSeam::Alternate};
    std::optional<double> painted{}; // wall coordinate of a seam painted on the hole; wins over `holes`
};

// What a plan is made from and checked against. Read by RouteTopology, RouteOneCrossing and
// RoutePlanner.
struct Request
{
    // mm, of each loop of the wall, innermost first; back() is the reference external. In a thin wall
    // [0] is the hole's external. The number of loops is the size.
    std::vector<double> lengths;
    double offset; // mm on the external
    Shape shape;
    std::optional<ThinWall> thin{}; // set: lengths[0] is the hole's external
    // STEP-46: mm of the wall coordinate added to the place of the crossing or parallel link between loops i and
    // i + 1, and at i = 0 of a thin wall to that of the hole's joint. Empty: nothing is moved.
    std::vector<double> moves{};
    // STEP-06: the wall coordinate at which the path of half_height() is wanted to start, as far as landing_of()
    // allows. Not set: the plain form.
    std::optional<double> lands{};
    // With `lands`: the short start climbs from the layer below.
    std::optional<Climbing> climb{};
    double move(const std::size_t inner) const { return inner < moves.size() ? moves[inner] : 0.; }
};

// Whether half_loops(), one_crossing() or half_height_half_loops() put something at request.offset: a
// crossing or a parallel link between two internals, or the hole's joint of HoleSeam::Alternate. With one
// internal or none, a thin wall's one internal included, only that joint. half_height() reads no offset.
bool uses_offset(const Request &request);

// Wall coordinate of the centre of the joint of the hole's external of a thin wall, from 0 to below the
// length of the reference external. `request.thin` is set.
double hole_joint_place(const Request &request);

enum class Refusal { None, TooFewLoops, NoRoom };

struct PlanResult
{
    std::optional<Plan> plan;
    Refusal refusal{Refusal::None};
};

// Half loops (route A of the prototype). Out from the innermost loop, crossing by crossing, round the
// external once and back the same way. The external joint is centred on the wall coordinate 0: onto
// the external at minus half the overlap, off it one lap and the overlap later. Next to the external the
// crossing is at the offset, further inwards at 0 and the offset in turn. The path starts on the innermost
// loop in the middle of the largest stretch without a link.
// A thin wall has a joint on both externals, the hole's at hole_joint_place(); the path starts on the
// internal beside the hole, never on an external.
// NoRoom if two links, the overlap included, would meet: nothing is moved.
PlanResult half_loops(const Request &request);

// A distance measured on the middle line between two loops (link length, overlap), in mm of the wall
// coordinate, which is that of the reference external. `length_a` and `length_b` are those of the two
// loops. build() and whoever places or checks links use this one formula.
double on_external(double distance, double external_length, double length_a, double length_b);

// Each loop is covered exactly once per level it is printed on (once at full height, or once in each
// half); at a joint between full height passes the external is covered one lap plus the overlap and the
// loop beside it one lap minus it (the hole's joint of a thin wall in both Half heights has no overlap);
// in a plan with end ramps, the reference external reached from a lower half (both Half heights) is covered one
// lap, the ramp and one link length. Each pair of neighbours is joined by a link, `at` increases strictly,
// and the path ends at the wall coordinate where it began (not asked of a plan with end ramps). `why`
// gets the first rule that is broken.
// A plan of the crossing order has its own rules: the internal one lap in the lower half, the outer line and the
// hole's line once at full height, over the stretches its CrossingSpan says, and the internal one lap in the upper.
// `request` is the one the plan was made from.
bool is_valid(const Plan &plan, const Request &request, std::string *why = nullptr);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteTopology_hpp_

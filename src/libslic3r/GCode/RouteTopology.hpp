#ifndef libslic3r_RouteTopology_hpp_
#define libslic3r_RouteTopology_hpp_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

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
};

struct Plan
{
    double start, end;      // wall coordinate; end >= start
    std::size_t first_loop; // 0-based, 0 = innermost (thin wall: the hole's external)
    Level first_level{Level::Full};
    std::vector<Link> links; // strictly increasing `at`
    bool end_ramps{false};   // narrowed beads at both ends (One crossing, Half height)
};

struct Shape
{
    double link, overlap, ramp, taper, steepness; // mm, mm, mm, 0..1, -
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
};

enum class Refusal { None, TooFewLoops, NoRoom };

struct PlanResult
{
    std::optional<Plan> plan;
    Refusal refusal{Refusal::None};
};

// Temporary, removed by STEP-10: one lap per loop from the innermost outwards, joined by Plain links at
// the external seam. No joint rule, no crossing, no offset.
PlanResult plain_laps(const Request &request);

// A distance measured on the middle line between two loops (link length, overlap), in mm of the wall
// coordinate, which is that of the reference external. `length_a` and `length_b` are those of the two
// loops. build() and whoever places or checks links use this one formula.
double on_external(double distance, double external_length, double length_a, double length_b);

// Each loop is covered exactly once per level it is printed on (once at full height, or once in each
// half), each pair of neighbours is joined by a link, `at` increases strictly, and the path ends at the
// wall coordinate where it began (not asked of a plan with end ramps). `why` gets the first rule that
// is broken.
// `request` is the one the plan was made from. Its other lengths and its shape are there for the joint
// overlap (an external one lap plus the overlap, its neighbour one lap minus it), which is not accepted
// yet: stream A adds it (STEP-10).
bool is_valid(const Plan &plan, const Request &request, std::string *why = nullptr);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteTopology_hpp_

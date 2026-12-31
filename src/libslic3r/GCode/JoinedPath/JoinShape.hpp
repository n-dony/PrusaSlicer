#ifndef slic3r_GCode_JoinedPath_JoinShape_hpp_
#define slic3r_GCode_JoinedPath_JoinShape_hpp_

#include <optional>

#include "libslic3r/GCode/SmoothPath.hpp"

// The shapes of the climb of a wall of one line (plan Arachne3D2, SH-S2): W4, a climb over the climb of the layer
// below, and W5, its first start and its last end (tests/fff_print/arachne3d_joins.hpp: OneLine, FirstStart, LastEnd).
//
// A lap is a smooth path which goes once round the wall, from a point back to it. The climb rises by the height of its
// layer over the join length with the full bead: what lies below the old height belongs to the layer below, what lies
// above to the layer above.
namespace Slic3r::GCode::JoinedPath {

struct Climb
{
    double length{0.};      // mm of wall on which it climbs: the join length
    double piece{0.};       // mm, the longest move on it
    double resolution{0.};  // scaled: arcs on it are cut into straight moves with this deviation
};

// A lap with a climb: the stretch of the join, in straight moves whose heights and flows are in the points, and the
// rest of the lap as it was.
struct Shaped
{
    SmoothPath stretch;
    SmoothPath rest;
};

// The first lap of a chain: it starts a layer's height below its own with no flow, and climbs while the flow grows.
Shaped first_start(const SmoothPath &lap, const Climb &climb);

// A later lap: it goes on where the lap of the layer below ended and climbs at full flow, from that lap's line to its
// own. `below`: that lap, which starts where `lap` does or beside it.
Shaped climb_over(const SmoothPath &lap, const SmoothPath &below, const Climb &climb);

// After the last lap: once more over the join length at the height of the layer, its flow fading to nothing.
SmoothPath last_end(const SmoothPath &lap, const Climb &climb);

// What the bead model has judged of the climb of a wall of one line (W4), as climb_over() lays it, a straight slope
// without extra plastic: everything in these ranges meets the bar.
namespace LineRange {
constexpr double Shortest{0.5}, Longest{30.};          // mm of climb
constexpr double LowestLayer{0.10}, HighestLayer{0.30}; // mm
constexpr double Narrowest{0.34}, Widest{0.68};        // mm of the line
} // namespace LineRange

// ---- The climb from the infill onto the first wall of a Half height (plan of the order, CL-01) ----

// Of a climb which takes `length` mm, x mm from its start: the share of the rise, and the share of the bead, its extra
// plastic `extra` included. The curve is that of the route's links (Routes::sigmoid()), of `steepness`; without one it
// is a straight slope.
struct ClimbAt
{
    double height, flow;
};
ClimbAt climb_at(double x, double length, const std::optional<double> &steepness, double extra);

// What the bead model says of such a climb (test_arachne3d_joins: "the climb from the infill over its ranges"), and
// the ranges for which it says anything.
namespace ClimbRange {
constexpr double Shortest{0.5}, Longest{30.};          // mm of climb
constexpr double LowestLayer{0.10}, HighestLayer{0.30}; // mm
constexpr double Narrowest{0.34}, Widest{0.68};        // mm of the line which climbs
constexpr double Flattest{6.}, Steepest{20.};          // curve steepness
// Up to NarrowLine the climb joins from 1.5 mm on and fills fully from 2.5 mm; a wider line needs 2.5 and 3.75.
constexpr double NarrowLine{0.42};
constexpr double NarrowJoins{1.5}, NarrowFull{2.5}, WideJoins{2.5}, WideFull{3.75};
} // namespace ClimbRange

enum class ClimbVerdict { Joins, TooShort, NoResult };
struct ClimbModel
{
    ClimbVerdict verdict{ClimbVerdict::NoResult};
    double shortest{0.}, full{0.}; // mm: it joins from `shortest` on and fills fully from `full` on
};
// `narrowest`, `widest`: of the line over the climb, mm.
ClimbModel climb_model(double length, double layer_height, double narrowest, double widest, double steepness);

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_JoinShape_hpp_

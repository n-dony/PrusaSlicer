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

// ---- The climb inside a thin wall (plan 2026-12-30-inside-climb-plan.md: RESULTS-01, form O) ----
//
// The layer below ends inside its wall: the path's end narrows on the middle line M, from B to P. The next layer starts
// on that stretch, the middle of its start's link, S to T, on the middle of B to P, and the two are one bead which
// climbs half a layer. Both are today's plastic (Routes::join_inside()).
namespace Inside {
constexpr double StartPlace{0.}; // mm of M by which the start's middle lies behind the middle of B to P
constexpr double Aside{0.06};    // mm: the bead lies this far beside M's middle, towards the hole ...
constexpr double AsideOver{1.};  // ... goes there over this many mm behind B and back over as many before P
} // namespace Inside

// Of that bead, at x mm of M behind B.
struct InsideAt
{
    double own;   // share of the way from the M of the layer below to the layer's own: 0 at B, 1 from S on
    double rise;  // how far the nozzle is above the top of the layer below, in layers: 0 to S, 0.5 from T on
    double aside; // mm towards the hole beside M
};
// `start`, `end`: S and T, mm of M behind B; `length`: from B to P; `steepness`: of the curve of the rise.
InsideAt inside_at(double x, double start, double end, double length, double steepness);

// The walls the bead model has read (RESULTS-01: W1 to W4 and its range rows, one value at a time on W1), outside
// which it says nothing.
namespace InsideRange {
constexpr double LowestLayer{0.14}, HighestLayer{0.30};     // mm
constexpr double NarrowestMiddle{0.55}, WidestMiddle{0.70}; // mm of M
constexpr double NarrowestFace{0.42}, WidestFace{0.50};     // mm of the outer face line E and the hole's line H
constexpr double ShortestLink{3.}, LongestLink{5.};         // mm
constexpr double Flattest{12.}, Steepest{20.};              // curve steepness
// mm: M moved this far sideways from one layer to the next reads as failing. 0.05 is the smallest move read.
constexpr double FailingMove{0.05};
} // namespace InsideRange

// Joins or NoResult; `outer`, `middle`, `hole`: widths of E, M and H.
ClimbVerdict inside_climb_model(
    double layer_height, double outer, double middle, double hole, double link, double steepness
);

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_JoinShape_hpp_

#ifndef slic3r_GCode_JoinedPath_JoinShape_hpp_
#define slic3r_GCode_JoinedPath_JoinShape_hpp_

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

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_JoinShape_hpp_

#ifndef libslic3r_SeamBelow_hpp_
#define libslic3r_SeamBelow_hpp_

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/Point.hpp"

namespace Slic3r {
class ExtrusionLoop;
} // namespace Slic3r

// Continuous routes, 'seam on layers without infill' is 'Same as the layer below': which outer line of a layer is
// the same wall as which of the layer below, and the places at which it can keep the seam of that wall. No Print
// and no settings here.
namespace Slic3r::GCode::Routes {

// A closed outer line of one layer.
struct OuterLine
{
    const ExtrusionLoop *loop;
    bool hole;
    double width; // mm
    // How near to the seam below the line must pass to take it, mm.
    double reach{HoldReach};
};

// Two lines of one kind, of two layers, whose enclosed areas overlap.
struct LinePair
{
    std::size_t above, below; // in their lists
    double overlap;           // mm2
};

std::vector<LinePair> overlapping(const std::vector<OuterLine> &above, const std::vector<OuterLine> &below);

struct Held
{
    std::optional<Vec2d> place; // on the line above, mm; nothing: no wall below
    bool unknown{false};        // matched, but no known seam below
};

// For each line above, the place on it which holds the seam of the same wall below. `seams_below`: of each line
// below, in mm; nothing: not known. The pairs are taken one to one, the best first: by the distance from the seam
// below to the line above, where all up to one line width count as equal, then by the larger overlap, then by the
// order in the lists. Lines whose seam below is not known are paired last. A distance over the reach of the line
// above is no match.
std::vector<Held> held_places(const std::vector<OuterLine> &above, const std::vector<OuterLine> &below,
    const std::vector<LinePair> &pairs, const std::vector<std::optional<Vec2d>> &seams_below);

struct HeldTries
{
    std::vector<double> arcs; // on the line, the best first
    bool blocked{false};      // every place of the line is forbidden
    double first{0.};         // else: the allowed place nearest to the held one, on the line
    double needed{0.};        // where the limit refuses all places: the least move which one would need, mm
};

// The places of a line at which its seam is tried, at most three: the held one or the nearest to it which is not
// forbidden, then the nearest allowed one at least `link` further along, then the same the other way. Each within
// `limit` (infinity: no limit) of the setting place, the shorter way round.
HeldTries held_tries(const LoopLine &line, double held, double setting, double limit, double link,
    const std::function<bool(double)> &forbidden);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_SeamBelow_hpp_

#ifndef libslic3r_HoleWalls_hpp_
#define libslic3r_HoleWalls_hpp_

#include <cstddef>
#include <functional>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionRole.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/Point.hpp"

namespace Slic3r {
class ExtrusionEntityCollection;
} // namespace Slic3r

// 'Hole walls': the walls of a hole which are printed when the infill arrives there. The infill pauses just before
// it would come within reach of them, they are printed from there, and the infill goes on. No G-code here.
namespace Slic3r::GCode::HoleWalls {

// mm: a stop closer than this to the start of its line is at the start, the line is not cut.
constexpr double StartSnap{0.5};
// mm: added to half of both widths to tell which lines belong to one set.
constexpr double ApartMargin{0.17};

// The walls of one hole, or of several which share walls.
struct WallSet
{
    std::vector<const ExtrusionEntity *> lines; // in the island's order
};

// The hole sets of an island of perimeters: lines whose centre lines come closer than `apart` (mm) belong together.
// Only sets with an outer line and without a contour's, in the order of their first line.
std::vector<WallSet> hole_sets(const ExtrusionEntityCollection &island, double apart);

struct Stop
{
    std::size_t line; // of the fills, in the printed order
    double at;        // mm along it as printed; 0: before it
    Point point;      // there, local to the object
};

struct Arrival
{
    std::optional<Stop> stop;                    // nothing: no infill comes near
    ExtrusionRole role{ExtrusionRole::None};     // of the line which comes first
};

// Where the fills first come within `reach` (mm, between centre lines) of the set. Only a plain line of infill is
// cut; before a closed line, a multi-path and gap fill the set comes before the whole line.
Arrival arrival_at(const std::vector<ExtrusionOrder::FillLine> &fills, const WallSet &set, double reach);

// For tests only: when set, the export has every hole set of an island wait for which this gives a stop in the
// fills, whatever the setting says.
inline std::function<std::optional<Stop>(const std::vector<ExtrusionOrder::FillLine> &, const WallSet &)>
    stop_for_test{};

// The two parts of a path, as printed (`flipped`: from its last point), cut `at` mm along it.
std::pair<ExtrusionPath, ExtrusionPath> cut(const ExtrusionPath &path, bool flipped, double at);

} // namespace Slic3r::GCode::HoleWalls

#endif // libslic3r_HoleWalls_hpp_

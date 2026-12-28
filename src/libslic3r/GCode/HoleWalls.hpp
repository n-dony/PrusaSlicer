#ifndef libslic3r_HoleWalls_hpp_
#define libslic3r_HoleWalls_hpp_

#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionRole.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class ExtrusionEntityCollection;
} // namespace Slic3r

// 'Hole walls': the walls of a hole which are printed when the infill arrives there. The infill pauses just before
// it would come within reach of them, they are printed from there, and the infill goes on. No G-code here.
namespace Slic3r {
class Layer;
class Print;
class PrintObject;
namespace Seams {
class Placer;
}
} // namespace Slic3r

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
// cut; before a closed line and gap fill the set comes before the whole line.
Arrival arrival_at(const std::vector<ExtrusionOrder::FillLine> &fills, const WallSet &set, double reach);

// The outer line of a wall: with an external path, or a path of perimeter index 0.
bool is_outer_line(const ExtrusionEntity &line);

// Why the walls of a hole are printed before the infill, or that they wait for it.
enum class Outcome
{
    Waits,
    NoInfill,     // none comes near
    SolidFirst,   // solid infill comes first
    VisibleFirst, // a top surface or a bridge comes first
    PaintedSeam,
    BlockedStart, // the start would be painted as no place for a seam
    HopTooLong,   // the travels to them and back would retract
    InfillFirst,
    OtherExtruder, // also a part used for wiping
    Bridging,      // a wall with a bridging part, or printed in two passes
    SeamLimit,     // the seam would have to move further than a route allows
    NoPath,        // a route has no path which starts and ends at the infill
    TooClose,      // the lowered nozzle of a route would come too close to what is there by then
};

// The hole sets of one object with one outcome: how many, and the print heights of their layers, mm.
struct Counted
{
    std::size_t sets{0};
    std::set<double> layers;
};

struct ObjectCounts
{
    std::map<Outcome, Counted> of;
    double needed_hop{0.}; // mm, the longest of the hops which were too long
};

using Report = std::map<const PrintObject *, ObjectCounts>;

// mm: the longest travel without a retraction which is advised. Nobody sets 'Minimum travel after retraction' higher,
// and walls which need more are too far from where the infill arrives.
inline constexpr double MostAdvisedTravel{5.};

// Why walls are printed before the infill whose travels to them and back are `hop` mm, a travel which retracts.
// The longest one which can be advised is kept in `counts`.
Outcome too_far(ObjectCounts &counts, double hop);

// Why infill of this role is not paused for the walls of a hole with this setting; nothing: it is.
std::optional<Outcome> refused_by(ExtrusionRole role, HoleWallsOrder order);

// What the export gives the choice of the sets, and where it counts them.
struct Export
{
    const Seams::Placer &seams;
    Report &report;
    bool may_wait{true}; // false: these walls are printed for wiping
};

// For tests only: mm by which the export moves each stop on along its line.
inline double move_stop_for_test{0.};

// Adds what `from` counted to `to`.
void merge(Report &to, const Report &from);

// Whether a region of the object asks for walls which wait.
bool any_hole_walls(const PrintObject &object);

// Why the walls of this set cannot wait, whatever the infill does; nothing: they may. `has_infill`: their island has
// infill; `all_infill`: the extruder which prints them prints all of it. `may_wait`: false for walls printed for wiping.
std::optional<Outcome> cannot_wait(const Print &print, const Layer &layer, const WallSet &set, bool has_infill,
    bool all_infill, const Seams::Placer &seams, bool may_wait);

// The warnings of all objects, one per object at most. Sets no infill comes near, and those where solid infill, a
// top surface or a bridge comes first, are not told: the tooltip says so.
std::vector<std::string> hole_walls_warnings(const Print &print, const Report &report);

// For tests only: when set, the export has every hole set of an island wait for which this gives a stop in the
// fills, whatever the setting says.
inline std::function<std::optional<Stop>(const std::vector<ExtrusionOrder::FillLine> &, const WallSet &)>
    stop_for_test{};

// The two parts of a path, as printed (`flipped`: from its last point), cut `at` mm along it.
std::pair<ExtrusionPath, ExtrusionPath> cut(const ExtrusionPath &path, bool flipped, double at);
// The same for a line of several paths, one after the other. No part has a path of a single point.
std::pair<ExtrusionPaths, ExtrusionPaths> cut(const ExtrusionPaths &paths, bool flipped, double at);

} // namespace Slic3r::GCode::HoleWalls

#endif // libslic3r_HoleWalls_hpp_

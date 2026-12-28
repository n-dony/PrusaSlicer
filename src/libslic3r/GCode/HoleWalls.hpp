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
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class ExtrusionEntityCollection;
} // namespace Slic3r

// 'Hole walls': the walls of a hole which are printed when the infill arrives there. The infill line is cut where it
// comes within reach of them, they are printed from there, and the line goes on; the ways to them and back are threads
// of plastic. Half height, walls with lowered halves: the line is cut where it comes no closer, its end ramps down to
// them, and after them the nozzle goes back over it and fills it up. No G-code here.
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
    HopTooLong,   // further from where the infill arrives than a travel which does not retract
    InfillFirst,
    OtherExtruder, // also a part used for wiping
    Bridging,      // a wall with a bridging part, or printed in two passes
    SeamLimit,     // the seam would have to move further than a route allows
    NoPath,        // a route has no path which starts and ends at the infill
    TooClose,      // the lowered nozzle of a route would come too close to what is there by then
    TooFar,        // the walls end further from where the infill arrives than any travel which retracts would be set to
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

// Why walls are printed before the infill which are `hop` mm from where the infill arrives, a travel which retracts.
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

// Whether a thread of plastic from `from` to `to` stays inside an island: it must not span a hole or leave the
// outline.
bool thread_fits(const ExPolygon &boundary, const Point &from, const Point &to);

// For tests only: mm by which the export moves each stop on along its line.
inline double move_stop_for_test{0.};
// For tests only: mm by which the export lays each ramp closer to its stop, unchecked.
inline double late_ramp_for_test{0.};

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

// Half height: the infill line goes down to the walls of a hole, waits one drop below the layer while they are
// printed, goes back over itself and fills what it left open.

// The numbers of the ramp. The defaults are those of the settings.
struct RampShape
{
    double lead{0.15};         // mm: the flow falls this far ahead of the height
    double margin{0.05};       // mm: the ramp ends this far before the infill comes within clearance of the hole
    double level{0.4};         // mm: the level stretch before the walls is at least this long
    double shortest{1.5};      // mm: a ramp is not shortened below this
    double piece{0.2};         // mm: no piece of the ramp and of the refill is longer
    double refill_extra{0.04}; // share of the wedge laid on top of it, so that it fills flat
    // Share of the line's section on the way back and in the steps between line and walls.
    double thread{Routes::MinFlowFraction};
};

// Where the infill line goes down, mm along it as printed: from `from` it falls by `drop` over `length`, and runs on
// level to the stop.
struct Ramp
{
    double from;
    double length;
    double drop;
};

struct RampMove
{
    Vec2d to;       // mm
    double below;   // mm the nozzle is under the layer height at `to`
    double section; // mm2: the plastic per mm of the move which ends at `to`
};

// The passes over the stretch from the start of the ramp to the stop. Each begins with its start point, which has no
// section.
struct RampMoves
{
    std::vector<RampMove> down;    // the infill line arrives
    std::vector<RampMove> back;    // after the walls, from the stop back to the start of the ramp
    std::vector<RampMove> forward; // to the stop again, filling what the line left open
};

// `line`: the infill line as printed. `at`: the stop, mm along it. `section`, `height`: of the line, mm2 and mm.
RampMoves ramp_moves(const Points &line, const Ramp &ramp, double at, double section, double height,
    const RampShape &shape);

// The numbers as the settings 'Hole walls: ...' of a region have them.
RampShape ramp_shape(const PrintRegionConfig &config);

// The stop beside the hole: from where the line first comes within reach of the set (`entry`), on along the line
// until it comes no closer. A stop before its line stays there.
std::optional<Stop> nearest_after(const std::vector<ExtrusionOrder::FillLine> &fills, const WallSet &set,
    const Stop &entry);

// The ramp to a stop `at` mm along the line, which comes within clearance of the set at `entry`. The ramp ends before
// that, and shape.level before the stop at the latest; it is `wanted` long, or shorter down to shape.shortest, and
// starts at `earliest` mm along the line at the earliest. `clear` gets the lowered pieces from where the nozzle begins
// to go down to the stop, at their heights in a layer of top `print_z`, and the start of the ramp. Nothing: no room.
std::optional<Ramp> ramp_at(const Points &line, double entry, double at, double print_z, double drop, double wanted,
    double earliest, const std::function<bool(const std::vector<Routes::LoweredSegment> &, double from)> &clear,
    const RampShape &shape);

} // namespace Slic3r::GCode::HoleWalls

#endif // libslic3r_HoleWalls_hpp_

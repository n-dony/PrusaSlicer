#ifndef libslic3r_RouteFallback_hpp_
#define libslic3r_RouteFallback_hpp_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "libslic3r/GCode/RouteWalls.hpp"

namespace Slic3r {
class DynamicPrintConfig;
class Layer;
class Print;
class PrintObject;
class PrintObjectConfig;
class PrintRegion;
} // namespace Slic3r

// Continuous routes: when a wall or an object is printed normally, and which settings stop the slicing.
// Owner: stream B (STEP-16). The planner calls the first three functions; what they refuse is decided here
// alone.
namespace Slic3r::GCode::Routes {

struct WallChoice;

// Why a wall or an object is printed normally. RoutePlanner counts them and RouteWarnings names them.
// OuterOnly is no refusal: the wall has a route, over its outer perimeters only.
enum class Reason {
    NoOffset, BadValue, TwoExternalsOnly, NotNested, Overhang, NoRoom, Corner,
    Combined, SubLayers, FuzzySkin, InfillFirst, HalfTooThin, TwoPassBridge,
    OuterOnly
};

// Why an island of perimeters which takes `choice` is printed normally, whatever its walls are; empty: it is
// not. `holder` is the region which holds its perimeters, `config` the object settings of its layer.
// `walls_combinable`: false where the wall is printed on every layer whatever the combining settings say, that is
// where Arachne 3D acts (LayerRegion::arachne_3d_walls()).
std::vector<Reason> setting_refusals(const WallChoice &choice, const PrintRegion &holder, const PrintObjectConfig &config,
    bool walls_combinable = true);

// The reason counted for a wall that find_walls() or find_thin_walls() refused; nothing: not reported.
// `externals` are those of the refused wall: fuzzy skin on one of them is named instead of NotNested,
// which follows from it.
std::optional<Reason> reason_of(
    WallIssue issue, const std::vector<const ExtrusionLoop *> &externals, const Layer &layer
);

// Why this wall is printed normally, asked before it is planned. Of the settings only `choice` acts, in both Half
// heights with its largest overhang (STEP-13): dynamic overhang speed and fan act inside a route. Called from several
// threads, for different layers.
std::optional<Reason> wall_refusal(const Wall &wall, const Layer &layer, const WallChoice &choice);

// STEP-13. Whether this outer line hangs out by more than half: its centre line is outside the layer below for more
// than `longest` mm (Tuning::max_overhang_length) in one stretch.
// For more than `longest` mm in one stretch the centre line of a line, closed or open, is farther outside the layer
// below than `allowed` times the width of its path there; below 0: it is less far inside than that.
bool leaves_layer_below(const ExtrusionEntity &line, const Layer &layer, double allowed, double longest);

bool hangs_past_half(const ExtrusionEntity &line, const Layer &layer, double longest = MaxOverhangLength);
// STEP-13. Whether this inner line, closed or open, rests fully on the layer below, but for stretches of up to
// `longest` mm: what the inner lines of a wall with such an outer line have to do.
bool rests_fully(const ExtrusionEntity &line, const Layer &layer, double longest = MaxOverhangLength);

// Whether an outer line of this wall hangs over: dynamic overhang speed would slow it by OverhangSlowdownTolerance
// of its own speed or more, or dynamic fan raise its fan, for more than `longest` mm in one stretch.
// False with both options off. `region` is that of its island. For a warning only.
bool outer_line_hangs_over(
    const Wall &wall, const Layer &layer, const PrintRegion &region, double longest = MaxOverhangLength
);

// Asked by Print::validate(), per object: the error of a region with a route on which has a setting outside its
// limits, or of one with a Half height and a nozzle flat which is not above the nozzle diameter; empty: none.
std::string route_error(const Print &print, const PrintObject &object);

// A single-extruder multi-material printer has one nozzle: with it, the flat of every extruder becomes that
// of `extruder` (0-based). Nothing for other printers.
void follow_single_nozzle(DynamicPrintConfig &config, std::size_t extruder);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteFallback_hpp_

#ifndef libslic3r_RouteFallback_hpp_
#define libslic3r_RouteFallback_hpp_

#include <optional>
#include <vector>

#include "libslic3r/GCode/RouteWalls.hpp"

namespace Slic3r {
class Layer;
class PrintObject;
class PrintRegion;
} // namespace Slic3r

// Continuous routes: when a wall or an object is printed normally. Owner: stream B (STEP-16). The
// planner calls these three functions; what they refuse is decided here alone.
namespace Slic3r::GCode::Routes {

// Why a wall or an object is printed normally. RoutePlanner counts them and RouteWarnings names them.
enum class Reason {
    NoOffset, BadValue, TwoExternalsOnly, NotNested, Overhang, NoRoom, Corner, StrictNotMet,
    Combined, SubLayers, FuzzySkin, InfillFirst, HalfTooThin, NearbyMaterial, ThinWall, TwoPassBridge
};

// Why the whole object is printed normally; empty: it is not.
std::vector<Reason> object_refusals(const PrintObject &object);

// The reason counted for a wall that find_walls() or find_thin_walls() refused; nothing: not reported.
std::optional<Reason> reason_of(WallIssue issue);

// Why this wall is printed normally, asked before it is planned. `region` is that of its island.
// Called from several threads, for different layers.
std::optional<Reason> wall_refusal(const Wall &wall, const Layer &layer, const PrintRegion &region);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteFallback_hpp_

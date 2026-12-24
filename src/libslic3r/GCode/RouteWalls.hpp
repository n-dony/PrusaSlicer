#ifndef libslic3r_RouteWalls_hpp_
#define libslic3r_RouteWalls_hpp_

#include <cstddef>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"

namespace Slic3r {
class PrintObject;
} // namespace Slic3r

namespace Slic3r::Seams {
class Placer;
} // namespace Slic3r::Seams

// Continuous routes: which loops form a wall. Owner: stream D.
namespace Slic3r::GCode::Routes {

struct Wall
{
    std::vector<const ExtrusionLoop *> loops; // [0] innermost, back() = reference external
    bool two_externals{};
};

enum class WallIssue { SingleLoop, TwoExternalsOnly, NotNested, Overhang, Height };

struct WallSearch
{
    std::vector<Wall> walls;
    std::vector<std::pair<const ExtrusionLoop *, WallIssue>> refused;
};

// The walls of one island of perimeters, from each external loop inwards while there is exactly one
// loop that follows it all the way round. Only the geometry of the loops is used. A wall that cannot
// be taken is reported in `refused` with its reference external. Open lines are ignored.
// The pointers are those of the loops in `island`.
WallSearch find_walls(const ExtrusionEntityCollection &island, double layer_height);

// Stream D writes (first part of STEP-15), stream E calls from the planner, once per layer.
// The thin walls of one layer: `two_externals` is set, loops[0] is the hole's external, back() the
// contour's, and the members are those of the seam offset's wall walk. `layer_index` is the position in
// PrintObject::layers(), `seam_placer` that of the export. A chain that cannot be taken is in
// `refused`. The pointers are those of the loops of the object. Returns nothing until it is written.
WallSearch find_thin_walls(const PrintObject &object, std::size_t layer_index, const Seams::Placer &seam_placer);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteWalls_hpp_

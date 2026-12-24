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
    // Of find_walls(): an internal loop beside the innermost member is in no wall, as where the inner
    // perimeters split up (D16). It is printed normally.
    bool inner_left_out{};
};

enum class WallIssue { SingleLoop, TwoExternalsOnly, NotNested, Overhang, Height };

struct WallSearch
{
    std::vector<Wall> walls;
    std::vector<std::pair<const ExtrusionLoop *, WallIssue>> refused;
    // Of find_thin_walls(), parallel to `refused`: the loops of each refused chain, ordered as
    // Wall::loops, open lines left out.
    std::vector<std::vector<const ExtrusionLoop *>> refused_chains{};
};

// The walls of one island of perimeters, from each external loop inwards while there is exactly one
// loop that follows it all the way round. Only the geometry of the loops is used. A wall that cannot
// be taken is reported in `refused` with its reference external. Open lines are ignored.
// The pointers are those of the loops in `island`.
WallSearch find_walls(const ExtrusionEntityCollection &island, double layer_height);

// For the warning only, no wall is made of it: a gap fill of `fills` lies against two of `externals`,
// those find_walls() refused as SingleLoop. That is a thin wall of two externals which a wider gap fill
// keeps apart.
bool gap_fill_between(
    const std::vector<const ExtrusionLoop *> &externals, const std::vector<const ExtrusionEntity *> &fills
);

// The thin walls of one layer: `two_externals` is set, loops[0] is the hole's external, back() the
// contour's, and the members are those of the seam offset's wall walk, taken from the seam of the
// contour's external. A chain is taken only if its neighbours also follow each other all the way round.
// `layer_index` is the position in PrintObject::layers(), `seam_placer` that of the export. A chain that
// cannot be taken is in `refused` with its contour's external and all its loops in `refused_chains`. The
// pointers are those of the loops of the object. Where the walk does not reach a hole's external, as with gap fill between the two
// externals, there is no thin wall. The same loops may also be in a wall or a refusal of find_walls().
WallSearch find_thin_walls(const PrintObject &object, std::size_t layer_index, const Seams::Placer &seam_placer);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteWalls_hpp_

#ifndef libslic3r_RouteWalls_hpp_
#define libslic3r_RouteWalls_hpp_

#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"

// Continuous routes: which loops form a wall.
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

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteWalls_hpp_

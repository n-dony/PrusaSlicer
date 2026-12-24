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

// Stub: finds nothing.
WallSearch find_walls(const ExtrusionEntityCollection &island, double layer_height);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteWalls_hpp_

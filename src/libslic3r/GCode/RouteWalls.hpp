#ifndef libslic3r_RouteWalls_hpp_
#define libslic3r_RouteWalls_hpp_

#include <cstddef>
#include <functional>
#include <unordered_set>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/RouteSteps.hpp"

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
    // perimeters split up (D16). It is printed normally, or in halves (lines_to_halve()).
    bool inner_left_out{};
    // STEP-42: how many of the loops, counted from the external, follow each other all the way round. Those
    // of extend_at_seam(), in front of them, are beside their neighbour where the path steps only.
    std::size_t all_round{};
};

enum class WallIssue { SingleLoop, TwoExternalsOnly, NotNested, Overhang, Height };

// A line which no wall has taken, as the steps onto it would have to move further than their limits (extend_at_seam()).
struct OutOfReach
{
    const ExtrusionLoop *line, *external; // the external of the wall it is nearest to join
    Beyond beyond;                        // an estimate, to StepZoneSample
};

struct WallSearch
{
    std::vector<Wall> walls;
    std::vector<std::pair<const ExtrusionLoop *, WallIssue>> refused;
    // Parallel to `refused`: the loops of each refused chain, open lines left out. Of find_thin_walls() they
    // are ordered as Wall::loops.
    std::vector<std::vector<const ExtrusionLoop *>> refused_chains{};
    std::vector<OutOfReach> out_of_reach{};
};

// The walls of one island of perimeters, from each external loop inwards while there is exactly one
// loop that follows it all the way round. Only the geometry of the loops is used. A wall that cannot
// be taken is reported in `refused` with its reference external. Open lines are ignored.
// The pointers are those of the loops in `island`.
WallSearch find_walls(const ExtrusionEntityCollection &island, double layer_height);

// The seam of an external as its wall is printed: where the path of the wall starts and which way it goes.
struct SeamStart
{
    Vec2d point; // mm
    bool clockwise;
    bool painted{false}; // a painted seam is never moved (STEP-46)
    // Whether a point is painted as no place for a seam; empty where nothing of the loop is.
    std::function<bool(const Vec2d &)> blocked{};
};

// STEP-42, the second pass, after find_walls() and for Half height only. Each wall with one visible side, and
// each external refused as NotNested, takes further closed lines from the outside inwards, which are beside the
// line outside them where the path steps: within a link length before the seam of the external, and behind the
// ramp. A line is of the next perimeter. Contours come before holes, and a line is taken once. First each line
// which is beside its outer one at the seam; then (STEP-46) those which are beside it somewhere along it: the
// step can move there, back in the lower half and on in the upper one, the step onto the external either way
// unless the seam is painted. Of these the one whose steps move least. Lines of `taken`, as those of thin walls,
// are not touched. An external which gets a line becomes a wall.
// A line whose steps would move further than `limits` allow, by this estimate and by more than its error, is left to
// another wall. Where a wall could go on with such a line only, the nearest one is noted, if no wall takes it.
void extend_at_seam(
    WallSearch &search,
    const ExtrusionEntityCollection &island,
    double layer_height,
    const std::function<SeamStart(const ExtrusionLoop &)> &seam_of_external,
    double link,
    double ramp,
    const std::unordered_set<const ExtrusionLoop *> &taken = {},
    const MoveLimits &limits = {}
);

// The lines of `island`, closed or open, which may be printed as two halves, one above the other (STEP-41):
// those of internal perimeters only, of this layer's height, without bridge or pass of a two-pass bridge.
// `routed`, the members of the paths of the island, are not taken. `kept`, the lines of the walls which are
// printed as they are, are not taken either, nor what lies beside one of them and beside no routed line.
std::vector<const ExtrusionEntity *> lines_to_halve(
    const ExtrusionEntityCollection &island,
    double layer_height,
    const std::vector<const ExtrusionEntity *> &routed,
    const std::vector<const ExtrusionEntity *> &kept
);

// STEP-47: a closed line with no room inside it for another line: no point inside it is a line spacing from its
// centre line. Its two sides touch, it sits in a pocket of the line around it, and it is a filler.
bool is_filler(const ExtrusionEntity &line);

// Those of `lines` which have some part of one of `others` beside them (STEP-47: a line of a path laid against).
std::vector<const ExtrusionEntity *> lines_beside(
    const std::vector<const ExtrusionEntity *> &lines,
    const std::vector<const ExtrusionEntity *> &others,
    double layer_height
);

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

#ifndef libslic3r_RouteJoin_hpp_
#define libslic3r_RouteJoin_hpp_

#include <cstddef>
#include <optional>
#include <vector>

#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/Point.hpp"

// Continuous routes, both Half heights: which wall of an island ends at the start of its infill, and where its seam
// goes for that. No Print and no settings here.
namespace Slic3r::GCode::Routes {

// A wall which may take the join of its island.
struct JoinWall
{
    std::size_t index;
    bool contour;
    LoopLine external, innermost; // turned as printed
    double seam;                  // where the seam setting puts it: arc on the external, mm
    double behind;                // the path's last tip lies that far behind its seam, mm
};

struct Join
{
    std::size_t wall, start; // JoinWall::index and the index of the start
    double seam;             // the new seam, arc on the external, mm
    double moved;            // signed way from the seam of the setting, the shorter way round, mm
    bool beside;             // the start is beside the innermost line
};

struct JoinChoice
{
    std::optional<Join> join;
    double needed{0.}; // where the limit refused every start: the least move which one would need, mm
};

// The wall and the start of the infill (mm in the object, scaled) for which the path of that wall ends there. A
// seam moves by `max_seam_move` mm at most, infinity: any way. Of those which it allows: a start beside the wall
// before one further off, the contour before a hole, then the least move.
JoinChoice choose_join(const std::vector<JoinWall> &walls, const Points &starts, double max_seam_move);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteJoin_hpp_

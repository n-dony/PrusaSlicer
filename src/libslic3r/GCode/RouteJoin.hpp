#ifndef libslic3r_RouteJoin_hpp_
#define libslic3r_RouteJoin_hpp_

#include <cstddef>
#include <functional>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/Point.hpp"

// Continuous routes, both Half heights: which wall of an island ends at the start of its infill, or starts where the
// nozzle arrives, and where its seam goes for that. No Print and no settings here.
namespace Slic3r::GCode::Routes {

// A wall which may take the join of its island.
struct JoinWall
{
    std::size_t index;
    LoopLine external, innermost; // turned as printed
    double seam;                  // where the seam setting puts it: arc on the external, mm
    double behind;                // the path's last tip lies that far behind its seam, mm
    double ahead{0.};             // the path's first tip lies that far before its seam, mm
    // Where the nozzle comes from to this wall's path, if that is known, and what it travels before it gets there.
    std::optional<Vec2d> arrival{};
    double before{0.};
    // STEP-07: where the path may start in place of `ahead` before its seam, if it has a short form (Landing), in mm
    // on the external from the seam on.
    std::optional<std::pair<double, double>> short_start{};
    // Whether the seam may not be at this arc of the external, mm; empty: it may be anywhere.
    std::function<bool(double)> forbidden{};
    // Tuning of the wall: how far off a start of the infill is beside it, in spacings of its innermost line, and
    // the least travel for which its seam goes where the nozzle arrives, mm.
    double reach{JoinReach};
    double min_gain{JoinGain};
};

struct Join
{
    std::size_t wall;                 // JoinWall::index
    std::optional<std::size_t> start; // in the starts; none on a layer without infill
    double seam;                      // the new seam, arc on the external, mm
    double moved;                     // signed way from the seam of the setting, the shorter way round, mm
    bool beside;                      // the start is beside the innermost line
    double travel;                    // from the arrival to the path's first tip, with `before`; 0 if not known
    bool lands{false};                // the travel is that to a short start
};

struct JoinChoice
{
    std::vector<Join> joins; // those which the limit allows, the best first
    double needed{0.};       // where it allows none: the least move which one would need, mm
    bool blocked{false};     // every place is one where the seam may not be
};

// The wall and the start of the infill (mm in the object, scaled) for which the path of that wall ends there, the
// smoothest first: a start beside the wall before one further off, then the least travel to the path's first tip,
// then the start nearest to where the nozzle arrives, and where that is not known the least move of the seam. A seam
// moves by `max_seam_move` mm at most, infinity: any way.
// Without a start, on a layer without infill, the path of a wall starts where the nozzle arrives; without that too
// there is nothing to join.
JoinChoice choose_join(const std::vector<JoinWall> &walls, const Points &starts, double max_seam_move);

// The way from where the nozzle arrives to where the wall's path starts with its seam at `seam`, without
// `before`, and whether that is to its short start (STEP-07), which is taken where it is shorter.
struct Way
{
    double length;
    bool lands;
};
Way way_to(const JoinWall &wall, double seam, const Vec2d &arrival);

// Whether any place of the loop from arc `from` to arc `to`, taken round the loop, is blocked.
bool stretch_blocked(const LoopLine &line, double from, double to, const std::function<bool(const Vec2d &)> &blocked);

// The place of the loop at arc `arc`, taken round the loop.
Vec2d point_at_arc(const LoopLine &line, double arc);
// The arc of the place of the loop nearest to `point`.
double arc_near(const LoopLine &line, const Vec2d &point);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteJoin_hpp_

#ifndef libslic3r_RouteSteps_hpp_
#define libslic3r_RouteSteps_hpp_

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"

// Continuous routes, STEP-46: a step which cannot be made where it belongs is made at the nearest place where it
// can. The places of the steps are chosen here and nowhere else.
namespace Slic3r::GCode::Routes {

// What was moved on a wall, mm along it, the farthest of each kind; 0: nothing.
struct Moved
{
    double inner{0.}; // a step between inner lines, a late step off the external included
    double seam{0.};  // the step onto the outer perimeter: its seam
    double hole{0.};  // the step onto the hole's external of a thin wall
};

// How far a step would have to go which has no place within its limit: the whole way from its normal place, the
// farthest of each kind, mm; 0: none. seam: the step onto the external, and that onto the hole's of a thin wall.
// at_paint: the late step off the external behind a painted seam, past the hidden limit; the wall then has no path.
struct Beyond
{
    double seam{0.}, hidden{0.}, at_paint{0.};
};

struct HalfHeightSteps
{
    double seam;                 // arc on the external, as build()'s reference_t0
    std::vector<LoopLine> lines; // those which are joined, turned as the path runs
    std::vector<double> lengths; // for Request::lengths and build()
    // [k]: Link::slide of the step k from the external, k = 0 the step onto it and off it. lower[0] is 0 and
    // upper[0] the way by which the path steps off later.
    std::vector<double> lower, upper;
    double hole{0.}; // thin walls: Link::slide of the step onto the hole's external
    Moved moved;

    // Puts the slides on a plan of half_height() over `lines`.
    void put_on(Plan &plan, bool thin) const;
};

// A place of a step which build() has refused: the search passes it over.
struct BadPlace
{
    std::size_t step; // k, as HalfHeightSteps::lower; the hole's step: the last one, upper
    bool upper;
    double at;   // the slide; of step 0 the way the seam was moved
    double late; // of step 0
};

// Half height. `lines`: the loops of the wall, innermost first, turned as at the seam, `seam` the arc of the
// external there. A step which fits there stays. The step onto the external moves only if there is no other way,
// and not at all if `seam_painted`; `painted` is set if that leaves the wall without a path. A line whose step
// has no place is left out, with all further in; a thin wall (`lines`[0] the hole's external) then has no path.
// `hole_painted`: wall coordinate of a seam painted on the hole, taken if its step has to move anyway.
// `limits`: a step whose nearest place is further from its normal one than this has none. Those between inner lines
// and the late step off the external count as hidden; the step onto the hole's external as a seam, with the way by
// which the steps before it and a seam moved forwards carry it along, but at a painted seam it has no limit.
// `beyond`, if given, is set to what had no place for its limit. `seam_gone`: the signed way by which the seam at
// `seam` has been moved before, mm of the external: the limit of the seam holds for the whole way, which is also what
// `beyond` says; `moved` says what was moved here.
std::optional<HalfHeightSteps> half_height_steps(
    const std::vector<LoopLine> &lines,
    std::size_t all_round,
    const Shape &shape,
    double seam,
    bool seam_painted,
    bool thin,
    std::optional<double> hole_painted,
    const std::vector<BadPlace> &bad,
    bool &painted,
    const MoveLimits &limits = {},
    Beyond *beyond = nullptr,
    double seam_gone = 0.
);

// The modes which read the offset: each step which build() refuses moves to the nearest place, both ways, where it
// goes and the plan has room. Both passes of a crossing keep one place; the parallel links of One crossing move
// together; a moved external joint takes its shift out of the other steps. `plan_of` is that of the mode;
// `request` gets the moved offset and Request::moves, `seam` the moved seam, `plan` the plan of the path. A painted
// seam (of the external: `seam_painted`; of a hole: request.thin->painted) is not moved. Nothing is returned if a
// step has no place; `refusal` is then what build() or the plan said last. `limits` and `beyond` as above, of the
// whole way of each step over all rounds; in Half height + half loops with that of the crossings outside it.
// `seam_gone` as above.
std::optional<Built> move_steps(
    const std::vector<LoopLine> &lines,
    const std::function<PlanResult(const Request &)> &plan_of,
    bool parallel_together,
    Request &request,
    double &seam,
    bool seam_painted,
    Plan &plan,
    Moved &moved,
    bool &painted,
    Refusal &refusal,
    const MoveLimits &limits = {},
    Beyond *beyond = nullptr,
    double seam_gone = 0.
);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteSteps_hpp_

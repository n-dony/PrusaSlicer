#ifndef libslic3r_RoutePickup_hpp_
#define libslic3r_RoutePickup_hpp_

#include <cstddef>
#include <functional>
#include <vector>

#include "libslic3r/GCode/RouteGeometry.hpp"

// Continuous routes: a small loop is picked up from the line beside it (STEP-52, STEP-53). The finished path of
// build() is cut: at one place of each pass of that line the path leaves it by a step, runs round the small loop
// and comes back by a second step. No Print, Layer or config here: which method is taken is the caller's choice.
namespace Slic3r::GCode::Routes {

enum class PickupShape {
    // Two steps side by side; the loop is run against the print direction of the host. The steps take over the
    // plastic of the two pieces they replace, but at most one full bead each.
    UTurn,
    // Two crossed steps; the loop keeps the print direction. The first step keeps the spot the two share, the
    // second one pauses its flow there (thread_flow). Where a line beside a crossed step is narrower than the
    // mean of the two, the step has only its bead: it lacks rather than lies on top.
    Crossing,
    // The same crossed steps; on the shared spot each of them lays half of its flow.
    CrossingHalf,
};

enum class PickupFailure {
    None,
    NoLineBeside,    // no place of the loop is beside one of the hosts
    NoStraightPiece, // beside a host, but nowhere long enough for a pick-up
    StepInTheWay,    // no place is clean on every pass of its host: a step, an end bead, another pick-up
    ExternalLoop,    // the small loop is, or has a piece of, an outer perimeter: a face is never opened
};

struct PickupResult
{
    bool joined;
    PickupFailure failure; // None if joined
};

// `samples` is the path of build() (Built::samples), `lines` a copy of the loops it was given, `hosts` the
// indices in `lines` of the internal loops of the wall, innermost first. `small` is a closed internal loop in no
// path, at the height of the layer. A line with an external segment is never a host and never picked up. Which
// of the other loops are to be picked up is the caller's choice: size, a bridge, an overhang or another height
// is not looked for.
// If joined, `small` is appended to `lines` and every pass of its host in `samples` has the pick-up: one pass at
// full height, or one lower and one upper with the same points. The samples of the pick-up have
// Sample::pickup, the number of `small` in Sample::loop, and on the two steps a Sample::bend, which slows them.
// Sample::t never falls. Else `samples` and `lines` are unchanged.
// A step has the attributes of `small`, but its Sample::section is up to the mean bead of the two lines, and on
// crossed steps it may change along the step: a volumetric limit has to take the flow of the points
// (section / attributes) into account.
// Several small loops of a wall are picked up one call after the other.
// Nothing is picked up where `closed` says so of a point of the host, as on the joint of the crossing order.
// `thread_flow`: Tuning::thread_flow of the path.
// `marks`: indices of samples (Built::start_to and the like) which stay with their samples. Where a pick-up would
// take one of them away, no pick-up is made there.
PickupResult pick_up(
    std::vector<Sample> &samples, std::vector<LoopLine> &lines, const LoopLine &small,
    const std::vector<std::size_t> &hosts, PickupShape shape,
    const std::function<bool(const Vec2d &)> &closed = {}, double thread_flow = MinFlowFraction,
    const std::vector<std::size_t *> &marks = {}
);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RoutePickup_hpp_

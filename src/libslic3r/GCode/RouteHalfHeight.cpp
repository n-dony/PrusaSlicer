#include "RouteHalfHeight.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "libslic3r/GCode/RouteDefaults.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// Rounding of wall coordinates, relative to the length of the loop.
constexpr double Tolerance{1e-9};

} // namespace

namespace {

// What both orders of Half height take from a request.
struct Halves
{
    double length, ramp, tolerance;
    std::size_t external, beside;
    std::size_t innermost; // the innermost internal; in a thin wall the hole's external lies inside it
    double onto;           // the links onto and off the external, in mm of the wall coordinate
    bool thin;
    double hole, hole_overlap; // thin walls: hole_joint_place() and the overlap of that joint
};

// From 0 to below the length.
double wrapped(const double t, const double length)
{
    const double rest{std::fmod(t, length)};
    return rest < 0. ? rest + length : rest;
}

// Length of the link between loops `inner` and inner + 1, in mm of the wall coordinate.
double span(const Request &request, const std::size_t inner)
{
    return on_external(
        request.shape.link, request.lengths.back(), request.lengths[inner], request.lengths[inner + 1]);
}

Refusal take(const Request &request, Halves &halves)
{
    const std::size_t loops{request.lengths.size()};
    const bool thin{request.thin.has_value()};
    // A thin wall needs an internal between its two externals.
    if (loops < (thin ? 3 : 2))
        return Refusal::TooFewLoops;
    const double length{request.lengths.back()};
    const double ramp{request.shape.ramp};
    // The room of the prototype: two links and the ramp within half a lap.
    if (!(length > 0.) || !(request.shape.link > 0.) || !(ramp > 0.) ||
        !(2. * request.shape.link + ramp < length / 2.))
        return Refusal::NoRoom;
    halves = {length, ramp, Tolerance * length, loops - 1, loops - 2, thin ? std::size_t{1} : std::size_t{0},
        span(request, loops - 2), thin, thin ? hole_joint_place(request) : 0.,
        thin ? on_external(request.shape.overlap, length, request.lengths[0], request.lengths[1]) : 0.};
    return Refusal::None;
}

// A thin wall with one internal: the hole's joint must not meet the contour's joint and ramp on it.
bool hole_fits_beside_the_contour(const Request &request, const Halves &wall)
{
    const double half{(wall.hole_overlap + span(request, 0)) / 2.}; // half of all the joint takes
    const double from{wrapped(wall.hole - half, wall.length)};
    return !(from < wall.ramp + wall.onto - wall.tolerance ||
        from + 2. * half > wall.length - wall.onto + wall.tolerance);
}

// The joint onto the hole's external, at full height and with an overlap, at the first place behind `t`,
// the end of the last link, which leaves room for it: onto it half the overlap before the centre of the
// joint, off it one lap and the overlap later. Returns the end of the link off it.
double add_hole_joint(Plan &plan, const Request &request, const Halves &wall, const double t)
{
    const double half{span(request, 0) / 2.};
    const double way{wrapped(wall.hole - wall.hole_overlap / 2. - (t + half), wall.length)};
    const double at{t + half + (way > wall.length - wall.tolerance ? 0. : way)};
    plan.links.push_back({at, wall.innermost, 0, LinkKind::Joint, Level::Full});
    const double off{at + wall.length + wall.hole_overlap};
    plan.links.push_back({off, 0, wall.innermost, LinkKind::Joint, Level::Upper});
    return off + half;
}

} // namespace

PlanResult half_height_half_loops(const Request &request)
{
    Halves wall;
    if (const Refusal refusal{take(request, wall)}; refusal != Refusal::None)
        return {std::nullopt, refusal};
    const double length{wall.length}, ramp{wall.ramp}, tolerance{wall.tolerance}, onto{wall.onto};
    const std::size_t external{wall.external}, beside{wall.beside}, innermost{wall.innermost};
    const bool thin{wall.thin};
    const double hole{wall.hole}, hole_overlap{wall.hole_overlap};

    // The crossing between loops i and i + 1, the same in both halves.
    std::vector<double> places(beside, wrapped(request.offset, length));
    for (std::size_t inner = beside; inner-- > innermost;) {
        if (inner + 1 < beside)
            places[inner] = wrapped(
                places[inner + 1] + (span(request, inner + 1) + span(request, inner)) / 2. + CrossingGap, length);
        // It has to stay clear of the link onto the external, which ends at 0, and of the ramp and the
        // link off the external behind it.
        const double from{wrapped(places[inner] - span(request, inner) / 2., length)};
        if (from < ramp + onto - tolerance || from + span(request, inner) > length - onto + tolerance)
            return {std::nullopt, Refusal::NoRoom};
    }

    // Thin walls: the hole's joint must not meet what else is on the internal beside the hole: the
    // contour's joint with its ramp, or the crossing to the next internal. Nothing is moved.
    if (thin) {
        if (beside == innermost) {
            if (!hole_fits_beside_the_contour(request, wall))
                return {std::nullopt, Refusal::NoRoom};
        } else {
            const double way{wrapped(places[innermost] - hole, length)};
            const double half{(hole_overlap + span(request, 0)) / 2.};
            if (std::min(way, length - way) < half + span(request, innermost) / 2. - tolerance)
                return {std::nullopt, Refusal::NoRoom};
        }
    }

    Plan plan{-onto / 2., 0., beside, Level::Lower, {}, true};
    double t{plan.start + onto / 2.}; // end of the last link or of the fade at the start
    // One half: from the loop beside the external to the innermost internal and back, one crossing per
    // pair. In a thin wall the upper half goes onto the hole's external at the innermost internal.
    const auto crossed = [&](const Level level) {
        const auto cross = [&](const std::size_t from, const std::size_t to) {
            const std::size_t inner{std::min(from, to)};
            const double half{span(request, inner) / 2.};
            // The next time the crossing comes by which leaves room for all of it.
            const double way{wrapped(places[inner] - (t + half), length)};
            const double at{t + half + (way > length - tolerance ? 0. : way)};
            plan.links.push_back({at, from, to, LinkKind::Crossing, level});
            t = at + half;
        };
        for (std::size_t loop = beside; loop > innermost; --loop)
            cross(loop, loop - 1);
        if (thin && level == Level::Upper)
            t = add_hole_joint(plan, request, wall, t);
        for (std::size_t loop = innermost; loop < beside; ++loop)
            cross(loop, loop + 1);
    };

    // Each half is one lap per internal; the hole's external adds one to the upper half.
    crossed(Level::Lower);
    const double on_at{plan.start + double(external - innermost) * length};
    plan.links.push_back({on_at, beside, external, LinkKind::Joint, Level::Full});
    // The ramp and a lap lie between the link onto the external and the one off it.
    const double off_at{on_at + length + ramp + onto};
    plan.links.push_back({off_at, external, beside, LinkKind::Joint, Level::Upper});
    t = off_at + onto / 2.;
    crossed(Level::Upper);
    plan.end = off_at + double(external) * length;
    // The last link has to end before the fade at the end starts.
    if (t > plan.end - onto / 2. + tolerance)
        return {std::nullopt, Refusal::NoRoom};
    return {std::move(plan), Refusal::None};
}

PlanResult half_height(const Request &request)
{
    Halves wall;
    if (const Refusal refusal{take(request, wall)}; refusal != Refusal::None)
        return {std::nullopt, refusal};
    const double length{wall.length}, ramp{wall.ramp}, tolerance{wall.tolerance}, onto{wall.onto};
    const std::size_t external{wall.external}, beside{wall.beside}, innermost{wall.innermost};
    const std::size_t internals{external - innermost};

    // Thin walls: the hole's joint is on the last lap of the upper half, that of the innermost internal.
    // It must not meet the links of that half, which are all at one place, `ramp` and half a link behind
    // the seam; with one internal, the contour's joint and ramp are on that loop too. Nothing is moved.
    if (wall.thin) {
        if (internals == 1) {
            if (!hole_fits_beside_the_contour(request, wall))
                return {std::nullopt, Refusal::NoRoom};
        } else {
            const double way{wrapped(wall.hole - (ramp + onto / 2.), length)};
            const double half{(wall.hole_overlap + span(request, 0)) / 2.};
            if (std::min(way, length - way) < half + span(request, innermost) / 2. - tolerance)
                return {std::nullopt, Refusal::NoRoom};
        }
    }

    // The path starts in the middle of the link onto the external, a whole lap per internal before it. The
    // centres of the links of one half are one lap apart, so that each loop is exactly one lap.
    Plan plan{-onto / 2., 0., innermost, Level::Lower, {}, true};
    for (std::size_t i = 1; i < internals; ++i)
        plan.links.push_back({plan.start + double(i) * length, innermost + i - 1, innermost + i, LinkKind::Plain,
            Level::Lower});
    const double on_at{plan.start + double(internals) * length};
    plan.links.push_back({on_at, beside, external, LinkKind::Joint, Level::Full});
    // The ramp and a lap lie between the link onto the external and the one off it.
    const double off_at{on_at + length + ramp + onto};
    plan.links.push_back({off_at, external, beside, LinkKind::Joint, Level::Upper});
    for (std::size_t j = 1; j < internals; ++j)
        plan.links.push_back({off_at + double(j) * length, beside - j + 1, beside - j, LinkKind::Plain, Level::Upper});
    // A lap on the innermost internal behind the last link; a thin wall goes onto the hole's external on
    // that lap, which costs one lap more.
    plan.end = off_at + double(external) * length;
    double t{off_at + double(internals - 1) * length + (internals > 1 ? span(request, innermost) : onto) / 2.};
    if (wall.thin)
        t = add_hole_joint(plan, request, wall, t);
    // The last link has to end before the fade at the end starts.
    if (t > plan.end - onto / 2. + tolerance)
        return {std::nullopt, Refusal::NoRoom};
    return {std::move(plan), Refusal::None};
}

std::optional<Reason> half_height_refusal(const PrintConfig &config, const int extruder, const double layer_height)
{
    if (two_pass_height_allowed(config, extruder, layer_height))
        return std::nullopt;
    return Reason::HalfTooThin;
}

} // namespace Slic3r::GCode::Routes

#include "RouteHalfHeight.hpp"

#include <cmath>
#include <utility>

#include "libslic3r/GCode/RouteDefaults.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// Rounding of wall coordinates, relative to the length of the loop.
constexpr double Tolerance{1e-9};

} // namespace

PlanResult half_height(const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    const bool thin{request.thin.has_value()};
    // A thin wall needs an internal between its two externals.
    if (loops < (thin ? 3 : 2))
        return {std::nullopt, Refusal::TooFewLoops};
    const double length{request.lengths.back()};
    const double ramp{request.shape.ramp};
    // The room of the prototype: two links and the ramp within half a lap.
    if (!(length > 0.) || !(request.shape.link > 0.) || !(ramp > 0.) ||
        !(2. * request.shape.link + ramp < length / 2.))
        return {std::nullopt, Refusal::NoRoom};
    const double tolerance{Tolerance * length};

    const auto wrap = [length](const double t) {
        const double rest{std::fmod(t, length)};
        return rest < 0. ? rest + length : rest;
    };
    // Length of the link between loops `inner` and inner + 1, in mm of the wall coordinate.
    const auto span = [&request, length](const std::size_t inner) {
        return on_external(request.shape.link, length, request.lengths[inner], request.lengths[inner + 1]);
    };

    const std::size_t external{loops - 1};
    const std::size_t beside{loops - 2};
    // The innermost internal; in a thin wall the hole's external lies inside it.
    const std::size_t innermost{thin ? std::size_t{1} : std::size_t{0}};
    const double onto{span(beside)}; // the links onto and off the external

    // The crossing between loops i and i + 1, the same in both halves.
    std::vector<double> places(beside, wrap(request.offset));
    for (std::size_t inner = beside; inner-- > innermost;) {
        if (inner + 1 < beside)
            places[inner] = wrap(places[inner + 1] + (span(inner + 1) + span(inner)) / 2. + CrossingGap);
        // It has to stay clear of the link onto the external, which ends at 0, and of the ramp and the
        // link off the external behind it.
        const double from{wrap(places[inner] - span(inner) / 2.)};
        if (from < ramp + onto - tolerance || from + span(inner) > length - onto + tolerance)
            return {std::nullopt, Refusal::NoRoom};
    }

    // Thin walls: the joint onto the hole's external, at full height and with an overlap. It must not meet
    // what else is on the internal beside the hole: the contour's joint with its ramp, or the crossing to
    // the next internal. Nothing is moved.
    const double hole{thin ? hole_joint_place(request) : 0.};
    const double hole_overlap{
        thin ? on_external(request.shape.overlap, length, request.lengths[0], request.lengths[1]) : 0.};
    if (thin) {
        const double half{(hole_overlap + span(0)) / 2.}; // half of all the joint takes
        if (beside == innermost) {
            const double from{wrap(hole - half)};
            if (from < ramp + onto - tolerance || from + 2. * half > length - onto + tolerance)
                return {std::nullopt, Refusal::NoRoom};
        } else {
            const double way{wrap(places[innermost] - hole)};
            if (std::min(way, length - way) < half + span(innermost) / 2. - tolerance)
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
            const double half{span(inner) / 2.};
            // The next time the crossing comes by which leaves room for all of it.
            const double way{wrap(places[inner] - (t + half))};
            const double at{t + half + (way > length - tolerance ? 0. : way)};
            plan.links.push_back({at, from, to, LinkKind::Crossing, level});
            t = at + half;
        };
        for (std::size_t loop = beside; loop > innermost; --loop)
            cross(loop, loop - 1);
        if (thin && level == Level::Upper) {
            // Onto it half the overlap before the centre of the joint, off it one lap and the overlap later.
            const double half{span(0) / 2.};
            const double way{wrap(hole - hole_overlap / 2. - (t + half))};
            const double at{t + half + (way > length - tolerance ? 0. : way)};
            plan.links.push_back({at, innermost, 0, LinkKind::Joint, Level::Full});
            const double off{at + length + hole_overlap};
            plan.links.push_back({off, 0, innermost, LinkKind::Joint, Level::Upper});
            t = off + half;
        }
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

std::optional<Reason> half_height_refusal(const PrintConfig &config, const int extruder, const double layer_height)
{
    if (two_pass_height_allowed(config, extruder, layer_height))
        return std::nullopt;
    return Reason::HalfTooThin;
}

} // namespace Slic3r::GCode::Routes

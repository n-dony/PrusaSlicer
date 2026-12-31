#include "RouteHalfHeight.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// Rounding of wall coordinates, relative to the length of the loop.
constexpr double Tolerance{1e-9};
// mm: a short start ends its rise at least this much before the first link begins: what a corner between them takes
// from the way on the innermost loop against that of the wall coordinate.
constexpr double LandingSlack{2.};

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
    double hole; // thin walls: hole_joint_place()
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
        span(request, loops - 2), thin, thin ? wrapped(hole_joint_place(request) + request.move(0), length) : 0.};
    return Refusal::None;
}

// half_height_half_loops, a thin wall with one internal: the hole's joint must not meet the contour's joint
// and ramp on it.
bool hole_fits_beside_the_contour(const Request &request, const Halves &wall)
{
    const double half{span(request, 0) / 2.}; // half of all the joint takes
    const double from{wrapped(wall.hole - half, wall.length)};
    return !(from < wall.ramp + wall.onto - wall.tolerance ||
        from + 2. * half > wall.length - wall.onto + wall.tolerance);
}

// half_height_half_loops: the joint onto the hole's external, at full height, at the first place behind `t`,
// the end of the last link, which leaves room for it: onto it at the centre of the joint, off it one lap
// later, so that the two links lie in the same stretch of wall and cross, whatever the overlap (STEP-36).
// Returns the end of the link off it.
double add_hole_joint(Plan &plan, const Request &request, const Halves &wall, const double t)
{
    const double half{span(request, 0) / 2.};
    const double way{wrapped(wall.hole - (t + half), wall.length)};
    const double at{t + half + (way > wall.length - wall.tolerance ? 0. : way)};
    plan.links.push_back({at, wall.innermost, 0, LinkKind::Joint, Level::Full});
    const double off{at + wall.length};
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
    const double hole{wall.hole};

    // The crossing between loops i and i + 1, the same in both halves.
    std::vector<double> places(beside, wrapped(request.offset, length));
    for (std::size_t inner = beside; inner-- > innermost;) {
        if (inner + 1 < beside)
            places[inner] = wrapped(
                places[inner + 1] + (span(request, inner + 1) + span(request, inner)) / 2. + CrossingGap, length);
        // STEP-46: before the next one further in is derived.
        if (request.move(inner) != 0.)
            places[inner] = wrapped(places[inner] + request.move(inner), length);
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
            if (std::min(way, length - way) < (span(request, 0) + span(request, innermost)) / 2. - tolerance)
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
    // A lap on the innermost internal behind the last link. A thin wall has one lap more: the hole's
    // external, in one pass. One link leads onto it, at the seam beside the others, and none back, so that
    // no two links cross (STEP-37).
    plan.end = off_at + double(external) * length;
    double t{off_at + double(internals - 1) * length + (internals > 1 ? span(request, innermost) : onto) / 2.};
    if (wall.thin) {
        const double on_hole{plan.end - length};
        plan.links.push_back({on_hole, innermost, 0, LinkKind::Joint, Level::Full});
        t = on_hole + span(request, 0) / 2.;
    }
    // The last link has to end before the fade at the end starts.
    if (t > plan.end - onto / 2. + tolerance)
        return {std::nullopt, Refusal::NoRoom};
    land(plan, request);
    return {std::move(plan), Refusal::None};
}

std::optional<CrossingSpan> crossing_span(const CrossingWall &wall, const Shape &shape, const double min_flow)
{
    // From the outer line's inner edge the nozzle may go down only this far away.
    const double gap{clearance(wall.nozzle_flat, wall.external_width, wall.margin) - wall.external_spacing / 2.};
    if (gap - wall.internal_spacing / 2. > (wall.internal_spacing + wall.hole_spacing) / 2.)
        return std::nullopt;

    const double step_off{shape.link + CrossingBackExtra};
    CrossingSpan span{};
    span.fade_lag = shape.tuning.crossing_fade_lag * wall.external_spacing;
    span.thread = min_flow + CrossingThreadMargin;
    span.flat = wall.nozzle_flat;
    span.margin = wall.margin;
    // Where the outer line's fade is down to the least flow.
    span.xs = span.fade_lag +
        std::max(0., shape.ramp * (1. - 2. * min_flow * wall.hole_section / wall.external_section));
    span.d0 = span.xs + shape.link + CrossingStepExtra;
    span.d1 = span.d0 + shape.tuning.crossing_descent * std::max(1., wall.height / CrossingDescentHeight) *
        std::max(1., wall.nozzle_flat / CrossingDescentFlat);
    span.h1 = span.d1 + shape.ramp;

    // Whether a step off the hole's line from x keeps the least flow all along: the hole's fade over its own start,
    // half a line, and what of the internal's half line has arrived.
    const auto keeps = [&](const double x) {
        const int count{int(std::ceil(step_off / CrossingSearchStep))};
        for (int i = 0; i <= count; ++i) {
            const double s{x + std::min(step_off, i * CrossingSearchStep)};
            const double fade{wall.hole_section / 2. *
                std::clamp(1. - (s - span.fade_lag - span.d1) / shape.ramp, 0., 1.)};
            const double arrived{wall.internal_section / 2. * sigmoid((s - x) / step_off, shape.steepness)};
            if (fade + arrived < min_flow * wall.hole_section)
                return false;
        }
        return true;
    };
    double low{span.d1 - 2.}, high{span.h1 + 1.};
    for (int i = 0; i < 25; ++i) {
        const double middle{(low + high) / 2.};
        (keeps(middle) ? low : high) = middle;
    }
    span.x0 = low;
    span.x1 = low + step_off;
    return span;
}

CrossingPlan half_height_crossing(const Request &request, const CrossingSpan &span)
{
    if (!request.thin || request.lengths.size() != 3)
        return {std::nullopt, CrossingUnfit::NotOneInternal};
    if (request.shape.link < JointRuleMinLink)
        return {std::nullopt, CrossingUnfit::ShortLink};
    if (*std::min_element(request.lengths.begin(), request.lengths.end()) <
        request.shape.link + span.x1 + CrossingHoleMargin)
        return {std::nullopt, CrossingUnfit::ShortHole};
    // The start, the internal's lower half and the link onto the outer line are those of the order with the hole last.
    Request plain{request};
    plain.lands.reset();
    const PlanResult today{half_height(plain)};
    if (!today.plan)
        return {std::nullopt, CrossingUnfit::ShortHole};

    Plan plan{*today.plan};
    plan.links.resize(1);
    const double length{request.lengths.back()};
    const auto wall = [&](const double s) {
        return on_external(s, length, request.lengths[1], request.lengths[1]);
    };
    // The second passage of the outer line begins one lap behind the first, where the link onto it ended.
    const double second{plan.links.front().at +
        on_external(request.shape.link, length, request.lengths[1], request.lengths[2]) / 2. + length};
    plan.links.push_back({second + wall((span.xs + span.d1) / 2.), 2, 0, LinkKind::Joint, Level::Full});
    plan.links.push_back({second + length + wall((span.x0 + span.x1) / 2.), 0, 1, LinkKind::Joint, Level::Upper});
    plan.end = second + 2. * length + crossing_reach(request, span);
    plan.crossing = span;
    plan.crossing->place = second;
    return {std::move(plan), std::nullopt};
}

double crossing_reach(const Request &request, const CrossingSpan &span)
{
    return on_external(span.x1, request.lengths.back(), request.lengths[1], request.lengths[1]);
}

namespace {

// Where the centre of the first lower link and that of the last upper one are, in the wall coordinate. Where a step
// has slid (STEP-46), each centre follows from that of the step beside it nearer the external, and its slide is mm on
// the outer loop of its link; `at` of the links holds only where nothing has slid.
std::pair<double, double> end_centres(const Plan &plan, const Request &request)
{
    if (std::none_of(plan.links.begin(), plan.links.end(), [](const Link &link) { return link.slide != 0.; }))
        return {plan.links.front().at, plan.links.back().at};
    const double length{request.lengths.back()};
    const auto slid = [&](const Link &link) {
        return link.slide * length / request.lengths[std::max(link.from, link.to)];
    };
    double first{0.}, last{0.};
    for (const Link &link : plan.links)
        if (link.kind == LinkKind::Joint)
            (link.level_after == Level::Upper ? last : first) += link.at + slid(link);
        else
            (link.level_after == Level::Upper ? last : first) += slid(link);
    return {first, last};
}

} // namespace

std::optional<Landing> landing_of(const Plan &plan, const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    if (loops < 3 || request.thin || plan.first_level != Level::Lower || plan.links.empty() ||
        plan.links.front().kind != LinkKind::Plain)
        return std::nullopt;
    const double length{request.lengths.back()};
    const double innermost{request.lengths[plan.first_loop]};
    // The last tip is half the end bead beyond the end. The first lower link begins half of it before its centre, and
    // the flow has risen over one link length there.
    const auto [first, last]{end_centres(plan, request)};
    const double from{wrapped(last + span(request, 0) / 2., length)};
    // A climb takes its own length in place of the link length.
    const double rise{on_external(
        request.climb ? request.climb->length : request.shape.link, length, innermost, innermost)};
    const double latest{first - span(request, 0) / 2. - rise - LandingSlack};
    // It may be long for the wall, and there may be no room for it.
    if (request.climb && wrapped(first - span(request, 0) / 2. - from, length) < rise + LandingSlack)
        return std::nullopt;
    return Landing{from, from + wrapped(latest - from, length)};
}

void land(Plan &plan, const Request &request)
{
    if (!request.lands)
        return;
    const std::optional<Landing> room{landing_of(plan, request)};
    if (!room)
        return;
    const double length{request.lengths.back()};
    const double wide{room->to - room->from};
    double way{wrapped(*request.lands - room->from, length)};
    // In the stretch where no path can start: the nearer end of where it can.
    if (way > wide)
        way = way - wide < length - way ? wide : 0.;
    // The place of the start itself. `start` is not after the first link's `at`, as for every plan.
    plan.start = plan.links.front().at - wrapped(plan.links.front().at - (room->from + way), length);
    plan.lands = true;
    plan.climb = request.climb;
}

bool hole_join_asked_elsewhere(const Request &request, const std::optional<double> reach)
{
    if (!request.thin)
        return false;
    const double length{request.lengths.back()};
    const double onto{span(request, request.lengths.size() - 2)};
    // The joins at the seam reach from the start of the link onto the contour's external, a link before the
    // seam, to the end of the links of the upper half, the ramp and a link behind it.
    return wrapped(hole_joint_place(request) + onto, length) > onto + reach.value_or(request.shape.ramp + onto);
}

std::optional<Reason> half_height_refusal(const PrintConfig &config, const int extruder, const double layer_height)
{
    if (two_pass_height_allowed(config, extruder, layer_height))
        return std::nullopt;
    return Reason::HalfTooThin;
}

} // namespace Slic3r::GCode::Routes

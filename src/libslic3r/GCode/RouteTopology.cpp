#include "RouteTopology.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace Slic3r::GCode::Routes {

namespace {

// Rounding of wall coordinates, relative to the length of the loop.
constexpr double Tolerance{1e-9};

std::size_t index_of(const Level level) { return static_cast<std::size_t>(level); }

// t without whole laps: from 0 to below the length.
double wrapped(const double t, const double length)
{
    const double rest{std::fmod(t, length)};
    return rest < 0. ? rest + length : rest;
}

// The overlap of a joint between two loops, in mm of the wall coordinate.
double joint_overlap(const Request &request, const std::size_t external, const std::size_t beside)
{
    return on_external(request.shape.overlap, request.lengths.back(), request.lengths[external],
        request.lengths[beside]);
}

// No two links meet on one pass, and none runs past an end of the path.
bool links_fit(const Plan &plan, const Request &request)
{
    const double length{request.lengths.back()};
    const double tolerance{Tolerance * length};
    double free_from{plan.start};
    for (const Link &link : plan.links) {
        const double half{
            on_external(request.shape.link, length, request.lengths[link.from], request.lengths[link.to]) / 2.};
        if (link.at - half < free_from - tolerance)
            return false;
        free_from = link.at + half;
    }
    return free_from <= plan.end + tolerance;
}

} // namespace

PlanResult half_loops(const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    const bool thin{request.thin.has_value()};
    // A thin wall needs an internal between its two externals.
    if (loops < (thin ? 3 : 2))
        return {std::nullopt, Refusal::TooFewLoops};
    const double length{request.lengths.back()};
    if (!(length > 0.) || !(request.shape.link > 0.))
        return {std::nullopt, Refusal::NoRoom};

    const std::size_t external{loops - 1};
    const auto is_external = [thin, external](const std::size_t loop) { return loop == external || (thin && loop == 0); };
    // The first wall coordinate after t that is `place`, whole laps apart.
    const auto after = [length](const double t, const double place) {
        const double way{wrapped(place - t, length)};
        return t + (way > Tolerance * length ? way : length);
    };
    const double offset{wrapped(request.offset, length)};
    const double hole{thin ? hole_joint_place(request) : 0.};
    // The crossing between loops `inner` and inner + 1, the last one being that below the external.
    const auto crossing = [loops, offset](const std::size_t inner) {
        return (loops - 3 - inner) % 2 == 0 ? offset : 0.;
    };
    // The centre of the joint or crossing between loops `inner` and inner + 1.
    const auto place = [&](const std::size_t inner) {
        if (inner + 2 == loops)
            return 0.;
        const double at{thin && inner == 0 ? hole : crossing(inner)};
        return request.move(inner) == 0. ? at : wrapped(at + request.move(inner), request.lengths.back());
    };

    // The middle of the longest stretch without a link, of two equal ones the first after 0.
    std::vector<double> places;
    for (std::size_t inner = 0; inner + 1 < loops; ++inner)
        places.push_back(place(inner));
    std::sort(places.begin(), places.end());
    double start{0.}, longest{0.};
    for (std::size_t i = 0; i < places.size(); ++i) {
        const double next{i + 1 < places.size() ? places[i + 1] : places.front() + length};
        if (next - places[i] > longest + Tolerance * length) {
            longest = next - places[i];
            start = wrapped(places[i] + longest / 2., length);
        }
    }

    // The loops in the order the path takes them.
    std::vector<std::size_t> visits;
    const auto go = [&visits](const std::size_t to) {
        while (visits.back() != to)
            visits.push_back(visits.back() < to ? visits.back() + 1 : visits.back() - 1);
    };
    if (thin) {
        // From the internal beside the hole to both externals and back. It is covered once only if the
        // path, on leaving the start, goes on towards the link the start lies before.
        const double to_hole{place(0)}, to_contour{place(1)};
        const bool contour_first{
            wrapped(start - to_hole, length) < wrapped(to_contour - to_hole, length)};
        visits.push_back(1);
        go(contour_first ? external : 0);
        go(contour_first ? 0 : external);
        go(1);
    } else {
        visits.push_back(0);
        go(external);
        go(0);
    }

    Plan plan{start, start + double(loops) * length, visits.front(), Level::Full, {}};
    double t{plan.start};
    for (std::size_t i = 1; i < visits.size(); ++i) {
        const std::size_t from{visits[i - 1]}, to{visits[i]};
        const std::size_t inner{std::min(from, to)};
        if (is_external(to)) {
            // Onto an external, half the overlap before the centre of the joint.
            t = after(t, place(inner) - joint_overlap(request, to, from) / 2.);
            plan.links.push_back({t, from, to, LinkKind::Joint});
        } else if (is_external(from)) {
            // Off it again, one lap and the overlap later.
            t += length + joint_overlap(request, from, to);
            plan.links.push_back({t, from, to, LinkKind::Joint});
        } else {
            t = after(t, place(inner));
            plan.links.push_back({t, from, to, LinkKind::Crossing});
        }
    }

    // A link which falls inside a joint costs a lap more, and the last links then run past the end.
    if (!links_fit(plan, request))
        return {std::nullopt, Refusal::NoRoom};
    return {std::move(plan), Refusal::None};
}

bool uses_offset(const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    const bool thin{request.thin.has_value()};
    if (loops > (thin ? 3u : 2u))
        return true;
    return thin && !request.thin->painted && request.thin->holes == HoleSeam::Alternate && loops % 2 == 1;
}

double hole_joint_place(const Request &request)
{
    const double length{request.lengths.back()};
    const ThinWall &thin{*request.thin};
    if (thin.painted)
        return wrapped(*thin.painted, length);
    switch (thin.holes) {
    case HoleSeam::SameAsOuter: return 0.;
    case HoleSeam::Opposite: return length / 2.;
    case HoleSeam::Alternate: break;
    }
    // D28: the joints alternate through the wall, 0 on the contour's external, so the hole's is at the
    // offset behind an odd number of internals and at 0 behind an even one.
    return request.lengths.size() % 2 == 1 ? wrapped(request.offset, length) : 0.;
}

double on_external(const double distance, const double external_length, const double length_a, const double length_b)
{
    return distance * external_length / ((length_a + length_b) / 2.);
}

namespace {

// The crossing order of a thin wall: which link goes where, and what each loop is covered over. `broken` notes why not.
template<typename Broken> bool is_valid_crossing(const Plan &plan, const Request &request, const Broken &broken)
{
    if (!request.thin || request.lengths.size() != 3 || plan.first_loop != 1 || plan.first_level != Level::Lower ||
        !plan.end_ramps)
        return broken("not the crossing order of a thin wall with one internal");
    const double length{request.lengths.back()};
    const double tolerance{Tolerance * length};
    const CrossingSpan &span{*plan.crossing};
    // From the hole's line outwards: the internal to the outer line, over to the hole's, back to the internal.
    constexpr std::array<std::pair<std::size_t, std::size_t>, 3> ways{{{1, 2}, {2, 0}, {0, 1}}};
    constexpr std::array<Level, 3> levels{Level::Full, Level::Full, Level::Upper};
    if (plan.links.size() != ways.size())
        return broken("not the links of the crossing order");
    for (std::size_t i = 0; i < ways.size(); ++i) {
        const Link &link{plan.links[i]};
        if (link.from != ways[i].first || link.to != ways[i].second || link.level_after != levels[i])
            return broken("not the links of the crossing order");
        if (link.at < plan.start || link.at > plan.end || (i > 0 && !(link.at > plan.links[i - 1].at)))
            return broken("the links do not go forwards within the path");
    }
    const auto wall = [&](const double s) {
        return on_external(s, length, request.lengths[1], request.lengths[1]);
    };
    const double onto{on_external(request.shape.link, length, request.lengths[1], request.lengths[2])};
    const auto is = [tolerance](const double value, const double expected) {
        return std::abs(value - expected) <= tolerance;
    };
    if (!is(plan.links[0].at - plan.start, length))
        return broken("the internal is not one lap in the lower half");
    if (!is(plan.links[1].at - plan.links[0].at, length + onto / 2. + wall((span.xs + span.d1) / 2.)))
        return broken("the outer line is not covered up to the link onto the hole's line");
    if (!is(plan.links[2].at - plan.links[1].at, length + wall((span.x0 + span.x1) / 2. - (span.xs + span.d1) / 2.)))
        return broken("the hole's line is not covered once");
    if (!is(plan.end - plan.links[2].at, length + wall((span.x1 - span.x0) / 2.)))
        return broken("the internal is not one lap in the upper half");
    return true;
}

} // namespace

bool is_valid(const Plan &plan, const Request &request, std::string *why)
{
    const std::size_t loops{request.lengths.size()};
    const double length{loops > 0 ? request.lengths.back() : 0.};
    const auto broken = [why](const std::string &rule) {
        if (why != nullptr)
            *why = rule;
        return false;
    };
    const double tolerance{Tolerance * length};

    if (!(length > 0.) || plan.first_loop >= loops)
        return broken("no such loop or no length");
    if (plan.end < plan.start)
        return broken("the path ends before it starts");
    if (plan.crossing)
        return is_valid_crossing(plan, request, broken);

    // Length covered on each loop at each level.
    std::vector<std::array<double, 3>> covered(loops, {0., 0., 0.});
    // What each loop is to be covered at full height: a lap, moved by the overlap of the joints.
    std::vector<double> lap(loops, length);
    std::vector<bool> overlapped(loops - 1, false); // [i]: a joint between loops i and i + 1 is counted
    std::vector<bool> joined(loops - 1, false); // [i]: loops i and i + 1
    const bool thin_halves{request.thin.has_value() && plan.first_level != Level::Full && loops >= 3};
    double at{plan.start};
    std::size_t loop{plan.first_loop};
    Level level{plan.first_level};
    for (std::size_t i = 0; i < plan.links.size(); ++i) {
        const Link &link{plan.links[i]};
        if (link.at < at || (i > 0 && link.at == at) || link.at > plan.end)
            return broken("the links do not go forwards within the path");
        if (link.from != loop)
            return broken("a link leaves a loop the path is not on");
        if (link.to >= loops || (link.to != loop + 1 && link.to + 1 != loop))
            return broken("a link does not go to a neighbour loop");
        covered[loop][index_of(level)] += link.at - at;
        const std::size_t pair{std::min(link.from, link.to)};
        joined[pair] = true;
        // The first link of a joint leads onto the external.
        if (link.kind == LinkKind::Joint && level == Level::Full && link.level_after == Level::Full &&
            !overlapped[pair]) {
            overlapped[pair] = true;
            const double overlap{joint_overlap(request, link.to, link.from)};
            lap[link.to] += overlap;
            lap[link.from] -= overlap;
        }
        // Half height (levels and end ramps), onto the reference external from the lower half: it is covered
        // one link length and the ramp more than a lap, the fade over the ramp included.
        if (link.kind == LinkKind::Joint && plan.end_ramps && level != Level::Full &&
            link.level_after == Level::Full && link.to + 1 == loops)
            lap[link.to] += request.shape.ramp + on_external(request.shape.link, length, request.lengths[link.from],
                                                     request.lengths[link.to]);
        at = link.at;
        loop = link.to;
        level = link.level_after;
    }
    covered[loop][index_of(level)] += plan.end - at;

    const auto is = [tolerance](const double value, const double expected) {
        return std::abs(value - expected) <= tolerance;
    };
    for (std::size_t i = 0; i < loops; ++i) {
        const double full{covered[i][index_of(Level::Full)]};
        const double lower{covered[i][index_of(Level::Lower)]};
        const double upper{covered[i][index_of(Level::Upper)]};
        const bool once_at_full_height{is(full, lap[i]) && is(lower, 0.) && is(upper, 0.)};
        // STEP-06: of the loop on which a short path starts, the lower half from the start to its first link.
        const double lower_lap{plan.lands && i == plan.first_loop && !plan.links.empty() ?
                std::min(length, plan.links.front().at - plan.start) : length};
        const bool once_in_each_half{is(full, 0.) && is(lower, lower_lap) && is(upper, length)};
        // Both externals of a thin wall are printed in one pass of full height.
        if (thin_halves && (i == 0 || i + 1 == loops) && !once_at_full_height)
            return broken("an external of a thin wall is not printed once at full height");
        if (!once_at_full_height && !once_in_each_half)
            return broken("a loop is not covered exactly once per level");
    }
    for (const bool pair : joined)
        if (!pair)
            return broken("two neighbour loops are not joined");
    const double turns{(plan.end - plan.start) / length};
    if (!plan.end_ramps && !is(std::round(turns) * length, plan.end - plan.start))
        return broken("the path does not end where it began");
    return true;
}

} // namespace Slic3r::GCode::Routes

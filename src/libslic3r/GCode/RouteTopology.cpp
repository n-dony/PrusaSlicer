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
    if (loops < 2)
        return {std::nullopt, Refusal::TooFewLoops};
    const double length{request.lengths.back()};
    if (!(length > 0.) || !(request.shape.link > 0.))
        return {std::nullopt, Refusal::NoRoom};

    const auto wrap = [length](const double t) {
        const double rest{std::fmod(t, length)};
        return rest < 0. ? rest + length : rest;
    };
    // The first wall coordinate after t that is `place`, whole laps apart.
    const auto after = [&wrap, length](const double t, const double place) {
        const double way{wrap(place - t)};
        return t + (way > Tolerance * length ? way : length);
    };
    const double offset{wrap(request.offset)};
    // The crossing between loops `inner` and inner + 1, the last one being that below the external.
    const auto place = [loops, offset](const std::size_t inner) { return (loops - 3 - inner) % 2 == 0 ? offset : 0.; };

    // The middle of the longest stretch without a link. With two loops the joint at 0 is the only place;
    // else the longer of the two stretches between 0 and the offset, of two equal ones that after 0.
    double start{length / 2.};
    if (loops > 2)
        start = offset >= length - offset - Tolerance * length ? offset / 2. : (offset + length) / 2.;
    Plan plan{start, 0., 0, Level::Full, {}};
    plan.end = plan.start + double(loops) * length;

    double t{plan.start};
    for (std::size_t inner = 0; inner + 2 < loops; ++inner) {
        t = after(t, place(inner));
        plan.links.push_back({t, inner, inner + 1, LinkKind::Crossing});
    }
    const std::size_t external{loops - 1};
    const double overlap{joint_overlap(request, external, external - 1)};
    t = after(t, -overlap / 2.);
    plan.links.push_back({t, external - 1, external, LinkKind::Joint});
    t += length + overlap;
    plan.links.push_back({t, external, external - 1, LinkKind::Joint});
    for (std::size_t inner = loops - 2; inner-- > 0;) {
        t = after(t, place(inner));
        plan.links.push_back({t, inner + 1, inner, LinkKind::Crossing});
    }

    if (!links_fit(plan, request))
        return {std::nullopt, Refusal::NoRoom};
    return {std::move(plan), Refusal::None};
}

double on_external(const double distance, const double external_length, const double length_a, const double length_b)
{
    return distance * external_length / ((length_a + length_b) / 2.);
}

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

    // Length covered on each loop at each level.
    std::vector<std::array<double, 3>> covered(loops, {0., 0., 0.});
    // What each loop is to be covered at full height: a lap, moved by the overlap of the joints.
    std::vector<double> lap(loops, length);
    std::vector<bool> overlapped(loops - 1, false); // [i]: a joint between loops i and i + 1 is counted
    std::vector<bool> joined(loops - 1, false); // [i]: loops i and i + 1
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
        const bool once_in_each_half{is(full, 0.) && is(lower, length) && is(upper, length)};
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

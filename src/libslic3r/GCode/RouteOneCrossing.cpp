#include "RouteOneCrossing.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace Slic3r::GCode::Routes {

namespace {

// Rounding of wall coordinates, relative to the length of the loop.
constexpr double Tolerance{1e-9};

} // namespace

PlanResult one_crossing(const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    const bool thin{request.thin.has_value()};
    // With one internal or none there is no parallel link.
    if (loops <= (thin ? 3 : 2))
        return half_loops(request);
    const double length{request.lengths.back()};
    if (!(length > 0.) || !(request.shape.link > 0.))
        return {std::nullopt, Refusal::NoRoom};
    const double tolerance{Tolerance * length};

    const auto wrap = [length](const double t) {
        const double rest{std::fmod(t, length)};
        return rest < 0. ? rest + length : rest;
    };
    // The first wall coordinate after t that is `place`, whole laps apart.
    const auto after = [&wrap, length, tolerance](const double t, const double place) {
        const double way{wrap(place - t)};
        return t + (way > tolerance ? way : length);
    };
    // Half a link between loops `inner` and inner + 1, in mm of the wall coordinate.
    const auto half = [&request, length](const std::size_t inner) {
        return on_external(request.shape.link, length, request.lengths[inner], request.lengths[inner + 1]) / 2.;
    };

    const std::size_t external{loops - 1};
    const std::size_t beside{loops - 2};
    // The internal the path ends on; in a thin wall the hole's external lies inside it.
    const std::size_t last{thin ? std::size_t{1} : std::size_t{0}};
    const double offset{wrap(request.offset)};
    const auto joint_overlap = [&request, length](const std::size_t of, const std::size_t inside) {
        return on_external(request.shape.overlap, length, request.lengths[of], request.lengths[inside]);
    };
    // On the internal beside an external: its joint at `place` and the parallel link at the offset must
    // not meet, whichever way round from the joint the offset is. `joint` and `plain` as in half().
    const auto has_room = [&](const double place, const double overlap, const std::size_t joint,
                              const std::size_t plain) {
        const double way{wrap(offset - place)};
        return std::min(way, length - way) >= overlap / 2. + half(joint) + half(plain) - tolerance;
    };
    const double overlap{joint_overlap(external, beside)};
    const double hole{thin ? wrap(hole_joint_place(request) + request.move(0)) : 0.};
    const double hole_overlap{thin ? joint_overlap(0, 1) : 0.};
    if (!has_room(0., overlap, beside, beside - 1) || (thin && !has_room(hole, hole_overlap, 0, 1)))
        return {std::nullopt, Refusal::NoRoom};

    Plan plan{offset, 0., beside, Level::Full, {}, true};
    double t{after(offset, -overlap / 2.)};
    plan.links.push_back({t, beside, external, LinkKind::Joint});
    t += length + overlap;
    plan.links.push_back({t, external, beside, LinkKind::Joint});
    t = after(t, offset);
    for (std::size_t from = beside; from > last; --from, t += length)
        plan.links.push_back({t, from, from - 1, LinkKind::Plain});
    plan.end = t; // a lap on the last internal after the last link
    if (thin) {
        // On that lap onto the hole's external and off it again, which costs one lap more.
        t = after(t - length, hole - hole_overlap / 2.);
        plan.links.push_back({t, last, 0, LinkKind::Joint});
        plan.links.push_back({t + length + hole_overlap, 0, last, LinkKind::Joint});
        plan.end += length;
    }

    // No two links, the end ramps included, meet on one pass.
    double free_from{plan.start + half(beside - 1)};
    for (const Link &link : plan.links) {
        const double reach{half(std::min(link.from, link.to))};
        if (link.at - reach < free_from - tolerance)
            return {std::nullopt, Refusal::NoRoom};
        free_from = link.at + reach;
    }
    if (free_from > plan.end - half(last) + tolerance)
        return {std::nullopt, Refusal::NoRoom};
    return {std::move(plan), Refusal::None};
}

} // namespace Slic3r::GCode::Routes

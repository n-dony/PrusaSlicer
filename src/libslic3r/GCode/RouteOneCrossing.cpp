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
    if (loops <= 2)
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
    const double overlap{on_external(request.shape.overlap, length, request.lengths[external], request.lengths[beside])};
    const double offset{wrap(request.offset)};
    // On the loop beside the external: the external joint and the first parallel link must not meet,
    // whichever way round from the seam the offset is.
    if (std::min(offset, length - offset) < overlap / 2. + half(beside) + half(beside - 1) - tolerance)
        return {std::nullopt, Refusal::NoRoom};

    Plan plan{offset, 0., beside, Level::Full, {}, true};
    double t{after(offset, -overlap / 2.)};
    plan.links.push_back({t, beside, external, LinkKind::Joint});
    t += length + overlap;
    plan.links.push_back({t, external, beside, LinkKind::Joint});
    t = after(t, offset);
    for (std::size_t from = beside; from > 0; --from, t += length)
        plan.links.push_back({t, from, from - 1, LinkKind::Plain});
    plan.end = t; // a lap on the innermost loop after the last link

    // No two links, the end ramps included, meet on one pass.
    double free_from{plan.start + half(beside - 1)};
    for (const Link &link : plan.links) {
        const double reach{half(std::min(link.from, link.to))};
        if (link.at - reach < free_from - tolerance)
            return {std::nullopt, Refusal::NoRoom};
        free_from = link.at + reach;
    }
    if (free_from > plan.end - half(0) + tolerance)
        return {std::nullopt, Refusal::NoRoom};
    return {std::move(plan), Refusal::None};
}

} // namespace Slic3r::GCode::Routes

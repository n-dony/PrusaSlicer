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

} // namespace

PlanResult plain_laps(const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    if (loops < 2)
        return {std::nullopt, Refusal::TooFewLoops};
    const double length{request.lengths.back()};
    // The links are one lap apart and each one link long.
    if (!(request.shape.link > 0.) || request.shape.link >= length)
        return {std::nullopt, Refusal::NoRoom};

    Plan plan{0., double(loops) * length, 0, Level::Full, {}};
    for (std::size_t loop = 1; loop < loops; ++loop)
        plan.links.push_back({double(loop) * length, loop - 1, loop, LinkKind::Plain});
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
        joined[std::min(link.from, link.to)] = true;
        at = link.at;
        loop = link.to;
        level = link.level_after;
    }
    covered[loop][index_of(level)] += plan.end - at;

    const auto is = [tolerance](const double value, const double expected) {
        return std::abs(value - expected) <= tolerance;
    };
    for (const std::array<double, 3> &of_loop : covered) {
        const double full{of_loop[index_of(Level::Full)]};
        const double lower{of_loop[index_of(Level::Lower)]};
        const double upper{of_loop[index_of(Level::Upper)]};
        const bool once_at_full_height{is(full, length) && is(lower, 0.) && is(upper, 0.)};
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

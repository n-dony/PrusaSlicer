#include "RouteProtection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace Slic3r::GCode::Routes {

namespace {

// Rounding of wall coordinates, relative to the length of the loop.
constexpr double Tolerance{1e-9};

// What joins loops `a` and `b`, or holds loop a = b, from wall coordinate `from` over `length`. Both
// within one lap of the reference external.
struct Stretch
{
    double from, length;
    std::size_t a, b;
    bool every_level;
    Level level;
};

double wrapped(const double t, const double lap)
{
    const double rest{std::fmod(t, lap)};
    return rest < 0. ? rest + lap : rest;
}

std::vector<Stretch> stretches(const Plan &plan, const Request &request)
{
    const double lap{request.lengths.back()};
    const auto span = [&request, lap](const Link &link) {
        return on_external(request.shape.link, lap, request.lengths[link.from], request.lengths[link.to]);
    };

    std::vector<Stretch> result;
    std::vector<bool> taken(plan.links.size(), false); // the second link of a joint
    Level level{plan.first_level};
    std::size_t loop{plan.first_loop};
    for (std::size_t i = 0; i < plan.links.size(); ++i) {
        const Link &link{plan.links[i]};
        const double half{span(link) / 2.};
        const Level before{level};
        level = link.level_after;
        loop = link.to;
        if (taken[i])
            continue;
        // A joint: from the start of the link onto the external to the end of the link off it again.
        double between{0.};
        if (link.kind == LinkKind::Joint)
            for (std::size_t k = i + 1; k < plan.links.size(); ++k)
                if (const Link &off{plan.links[k]};
                    !taken[k] && off.kind == LinkKind::Joint && off.from == link.to && off.to == link.from) {
                    taken[k] = true;
                    // The lap on the external does not count.
                    between = std::max(0., off.at - link.at - lap);
                    break;
                }
        result.push_back({wrapped(link.at - half, lap), between + 2. * half, link.from, link.to,
            link.kind == LinkKind::Joint, before});
    }
    // The start and the end of the path.
    result.push_back({wrapped(plan.start, lap), 0., plan.first_loop, plan.first_loop, false, plan.first_level});
    result.push_back({wrapped(plan.end, lap), 0., loop, loop, false, level});
    return result;
}

// The places where the set of stretches covering them can be largest: between all ends of the stretches,
// and at the two ends of the path.
std::vector<double> places(const std::vector<Stretch> &all, const double lap)
{
    std::vector<double> edges, result;
    for (const Stretch &stretch : all) {
        edges.push_back(stretch.from);
        edges.push_back(wrapped(stretch.from + stretch.length, lap));
        if (stretch.length == 0.)
            result.push_back(stretch.from);
    }
    std::sort(edges.begin(), edges.end());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const double next{i + 1 < edges.size() ? edges[i + 1] : edges.front() + lap};
        if (next - edges[i] > 2. * Tolerance * lap)
            result.push_back(wrapped((edges[i] + next) / 2., lap));
    }
    return result;
}

bool covers(const Stretch &stretch, const double at, const double lap)
{
    const double way{wrapped(at - stretch.from, lap)};
    return stretch.length > 0. ? way < stretch.length : way < Tolerance * lap;
}

std::size_t distinct(std::vector<std::size_t> &values)
{
    std::sort(values.begin(), values.end());
    return std::size_t(std::unique(values.begin(), values.end()) - values.begin());
}

} // namespace

std::size_t most_joined_loops(const Plan &plan, const Request &request)
{
    const double lap{request.lengths.back()};
    const std::vector<Stretch> all{stretches(plan, request)};
    std::size_t most{0};
    for (const double at : places(all, lap)) {
        std::vector<std::size_t> loops;
        for (const Stretch &stretch : all)
            if (covers(stretch, at, lap))
                // With all between them: the link of the crossing order onto the hole's line passes over the internal.
                for (std::size_t loop = std::min(stretch.a, stretch.b); loop <= std::max(stretch.a, stretch.b); ++loop)
                    loops.push_back(loop);
        most = std::max(most, distinct(loops));
    }
    return most;
}

std::size_t most_joined_pairs(const Plan &plan, const Request &request)
{
    const double lap{request.lengths.back()};
    const std::vector<Stretch> all{stretches(plan, request)};
    const bool halves{plan.first_level != Level::Full ||
        std::any_of(plan.links.begin(), plan.links.end(),
            [](const Link &link) { return link.level_after != Level::Full; })};
    const std::vector<Level> levels{
        halves ? std::vector<Level>{Level::Lower, Level::Upper} : std::vector<Level>{Level::Full}};

    std::size_t most{0};
    for (const double at : places(all, lap))
        for (const Level level : levels) {
            std::vector<std::size_t> pairs; // by the inner loop of each
            for (const Stretch &stretch : all)
                if ((stretch.every_level || stretch.level == level) && covers(stretch, at, lap))
                    for (std::size_t inner = std::min(stretch.a, stretch.b); inner < std::max(stretch.a, stretch.b); ++inner)
                        pairs.push_back(inner);
            most = std::max(most, distinct(pairs));
        }
    return most;
}

} // namespace Slic3r::GCode::Routes

#ifndef route_crossings_hpp_
#define route_crossings_hpp_

// Continuous routes: whether a path round a ring, or round a square wall, crosses its own earlier pass.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "libslic3r/Point.hpp"

namespace RouteTest {

// The distance from (0, 0) whose level lines are circles, and the one whose level lines are squares along the
// axes.
inline double round_radius(const Slic3r::Vec2d &point) { return point.norm(); }
inline double square_radius(const Slic3r::Vec2d &point) { return point.cwiseAbs().maxCoeff(); }

// How often a path round (0, 0) changes sides with an earlier pass of itself at one height of the nozzle.
// `path`: its points and the height of the nozzle there, in print order. It is read as radius and height
// over the angle, and each lap is compared with each earlier one: a crossing through a shared point counts,
// and two passes lying over each other, closer than `near` mm, do not. `radius`: square_radius() for the
// walls of a square.
inline std::size_t crossings_at_one_height(
    const std::vector<std::pair<Slic3r::Vec2d, double>> &path, const double near = 0.03,
    double (*radius)(const Slic3r::Vec2d &) = round_radius)
{
    if (path.size() < 2)
        return 0;
    double total{0.};
    for (std::size_t i = 1; i < path.size(); ++i)
        total += std::atan2(Slic3r::cross2(path[i - 1].first, path[i].first), path[i - 1].first.dot(path[i].first));
    const double sense{total < 0. ? -1. : 1.};
    std::vector<double> angles{0.};
    for (std::size_t i = 1; i < path.size(); ++i) {
        const double turn{sense *
            std::atan2(Slic3r::cross2(path[i - 1].first, path[i].first), path[i - 1].first.dot(path[i].first))};
        angles.push_back(std::max(angles.back(), angles.back() + turn));
    }
    // Radius and height at an angle of the path.
    const auto at = [&path, &angles, radius](const double angle) {
        const std::size_t next{std::clamp<std::size_t>(
            std::lower_bound(angles.begin(), angles.end(), angle) - angles.begin(), 1, angles.size() - 1)};
        const double span{angles[next] - angles[next - 1]};
        const double share{span > 0. ? std::clamp((angle - angles[next - 1]) / span, 0., 1.) : 1.};
        return std::make_pair(
            radius(path[next - 1].first) + share * (radius(path[next].first) - radius(path[next - 1].first)),
            path[next - 1].second + share * (path[next].second - path[next - 1].second));
    };
    constexpr double step{0.002}; // radians: well below the length of a link
    std::size_t result{0};
    for (int lap = 1; lap * 2. * M_PI < angles.back(); ++lap) {
        int side{0};
        for (double angle = 0.; angle + lap * 2. * M_PI <= angles.back(); angle += step) {
            const auto [early, early_z]{at(angle)};
            const auto [late, late_z]{at(angle + lap * 2. * M_PI)};
            if (std::abs(late_z - early_z) > 1e-3) {
                side = 0;
            } else if (std::abs(late - early) > near) {
                const int now{late > early ? 1 : -1};
                result += side != 0 && now != side;
                side = now;
            }
        }
    }
    return result;
}

} // namespace RouteTest

#endif // route_crossings_hpp_

#ifndef route_joint_hpp_
#define route_joint_hpp_

// Continuous routes: where a route of half loops joins its external, for the tests.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "libslic3r/GCode/RoutePlanner.hpp"

namespace RouteTest {

// The centre of the joint of a half loops route and the length of its overlap, both along the external
// loop: half way between where the route turns onto the external and where it leaves it one lap later.
struct JointPlace
{
    Slic3r::Vec2d centre;
    double overlap; // mm
};

inline JointPlace joint_of(const Slic3r::GCode::Routes::Route &route)
{
    using namespace Slic3r;
    const auto external{std::find_if(route.members.begin(), route.members.end(),
        [](const ExtrusionLoop *loop) { return loop->paths.front().role().is_external(); })};
    REQUIRE(external != route.members.end());
    std::vector<Vec2d> points;
    for (const ExtrusionPath &path : (*external)->paths)
        for (std::size_t i = points.empty() ? 0 : 1; i < path.polyline.size(); ++i)
            points.push_back(unscaled(path.polyline.points[i]));
    std::vector<double> arc{0.};
    for (std::size_t i = 1; i < points.size(); ++i)
        arc.push_back(arc.back() + (points[i] - points[i - 1]).norm());

    const auto arc_beside = [&](const Point &point) {
        double nearest{1e9}, result{0.};
        for (std::size_t i = 0; i + 1 < points.size(); ++i) {
            const Vec2d along{points[i + 1] - points[i]};
            const double u{std::clamp((unscaled(point) - points[i]).dot(along) / along.squaredNorm(), 0., 1.)};
            const double apart{(points[i] + u * along - unscaled(point)).norm()};
            if (apart < nearest) {
                nearest = apart;
                result = arc[i] + u * along.norm();
            }
        }
        return result;
    };

    const GCode::SmoothPathElement *first{nullptr}, *last{nullptr};
    for (const GCode::SmoothPathElement &element : route.path)
        if (element.path_attributes.role.is_external()) {
            first = first == nullptr ? &element : first;
            last = &element;
        }
    REQUIRE(first != nullptr);
    const double in{arc_beside(first->path.front().point)};
    double way{arc_beside(last->path.back().point) - in};
    way -= std::round(way / arc.back()) * arc.back(); // the shorter way, either print direction
    double at{std::fmod(in + way / 2., arc.back())};
    at += at < 0. ? arc.back() : 0.;

    const std::size_t next{std::size_t(std::upper_bound(arc.begin(), arc.end(), at) - arc.begin())};
    const std::size_t i{std::min(next, points.size() - 1) - 1};
    return {points[i] + (points[i + 1] - points[i]) * ((at - arc[i]) / (arc[i + 1] - arc[i])), std::abs(way)};
}

} // namespace RouteTest

#endif // route_joint_hpp_

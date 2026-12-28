// Continuous routes: routes in the G-code.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <functional>
#include <map>
#include <set>

#include <tbb/parallel_for.h>

#include <boost/filesystem.hpp>
#include <boost/nowide/cstdio.hpp>

#include "libslic3r/GCode.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteWarnings.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_crossings.hpp"
#include "route_fixtures.hpp"
#include "route_joint.hpp"

using namespace RouteTest;
using Catch::Approx;

namespace {

// The F values (mm/min) at which the walls of one instance start, one per layer above the first. Fails if a wall
// is not one unbroken extrusion, or, for a wall of one speed, if it changes.
std::vector<double> route_feedrates(const Sliced &sliced, const std::vector<GcodeLine> &lines,
    const bool one_speed = false)
{
    std::vector<double> feedrates;
    const std::size_t layers{sliced.print.objects().front()->layers().size()};
    for (std::size_t layer = 1; layer < layers; ++layer) {
        INFO("layer " << layer);
        const std::vector<Vec2d> centres{centres_of(sliced.print)};
        for (const WallRange &range : wall_ranges(lines, int(layer), centres)) {
            REQUIRE_FALSE(range.empty);
            const Breaks breaks{breaks_in(lines, range)};
            REQUIRE(breaks.travels == 0);
            REQUIRE(breaks.retractions == 0);
            REQUIRE(breaks.waits == 0);
            if (one_speed)
                REQUIRE(breaks.speed_changes == 0);
            feedrates.push_back(lines[range.first].f);
        }
    }
    return feedrates;
}

void check_feedrate(const Sliced &sliced, const std::vector<GcodeLine> &lines, const double feedrate)
{
    for (const double f : route_feedrates(sliced, lines, true))
        REQUIRE(f == Approx(feedrate).margin(0.01));
}

// The speeds in the wall of each layer above the first of a route at 100 mm/s, at this acceleration: that,
// and on each link what its own bend allows. Returns the slowest of each layer, that of its tightest bend.
std::vector<double> check_bend_limit(const Sliced &sliced, const double acceleration)
{
    const Planned planned{sliced.print};
    const std::vector<GcodeLine> lines{parse(sliced.gcode)};
    const std::size_t layers{sliced.print.objects().front()->layers().size()};
    std::vector<double> slowest;
    for (std::size_t layer = 1; layer < layers; ++layer) {
        INFO("layer " << layer);
        const Route *route{route_of(sliced.print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        const double expected{60. * std::sqrt(acceleration * route->tightest_bend)};
        REQUIRE(expected < 6000.);
        std::vector<double> allowed{6000.};
        for (const Limit &limit : route->limits)
            allowed.push_back(std::min(6000., 60. * std::sqrt(acceleration * limit.bend)));
        for (const WallRange &range : wall_ranges(lines, int(layer), centres_of(sliced.print))) {
            REQUIRE_FALSE(range.empty);
            const Breaks breaks{breaks_in(lines, range)};
            REQUIRE(breaks.travels == 0);
            REQUIRE(breaks.retractions == 0);
            REQUIRE(breaks.waits == 0);
            double low{1e9}, high{0.};
            std::size_t unknown{0};
            for (std::size_t i = range.first; i <= range.last; ++i) {
                if (lines[i].kind != MoveKind::Extrusion)
                    continue;
                const double f{lines[i].f};
                low = std::min(low, f);
                high = std::max(high, f);
                unknown += std::none_of(allowed.begin(), allowed.end(),
                    [f](const double value) { return std::abs(value - f) < 0.01; });
            }
            CHECK(unknown == 0);
            CHECK(low == Approx(expected).margin(0.01));
            CHECK(high == Approx(6000.));
            slowest.push_back(low);
        }
    }
    return slowest;
}

const Items all_at_100{
    {"external_perimeter_speed", "100"},
    {"first_internal_perimeter_speed", "100"},
    {"second_internal_perimeter_speed", "100"},
    {"perimeter_speed", "100"},
    {"default_acceleration", "1500"},
    {"external_perimeter_acceleration", "0"},
    {"first_internal_perimeter_acceleration", "0"},
    {"second_internal_perimeter_acceleration", "0"},
    {"perimeter_acceleration", "0"},
};

Items with(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// An L of 30 x 30 mm with arms of 10 mm, 2 mm high.
TriangleMesh l_mesh()
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{0., 0.}, {30., 0.}, {30., 10.}, {10., 10.}, {10., 30.}, {0., 30.}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    indexed_triangle_set its;
    const auto add_triangles = [&its](const std::vector<Vec3d> &vertices) {
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    };
    add_triangles(triangulate_expolygon_3d(shape, 2., NORMALS_UP));
    add_triangles(triangulate_expolygon_3d(shape, 0., NORMALS_DOWN));
    its_merge(its, wall_strip(shape.contour, 0., 2.));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// The extrusions of the walls of one instance on one layer, in print order: index into the lines.
std::vector<std::size_t> extrusions_in(const std::vector<GcodeLine> &lines, const WallRange &range)
{
    std::vector<std::size_t> result;
    for (std::size_t i = range.first; i <= range.last; ++i)
        if (lines[i].kind == MoveKind::Extrusion)
            result.push_back(i);
    return result;
}

double distance_to_segment(const Vec2d &point, const Vec2d &a, const Vec2d &b)
{
    const Vec2d along{b - a};
    const double share{along.squaredNorm() > 0. ? std::clamp((point - a).dot(along) / along.squaredNorm(), 0., 1.) : 0.};
    return (a + along * share - point).norm();
}

double length_of(const std::vector<GcodeLine> &lines, const std::size_t i)
{
    return std::hypot(lines[i].x - lines[i - 1].x, lines[i].y - lines[i - 1].y);
}

} // namespace

TEST_CASE("Routes G-code: a route slows only at its links", "[Routes][Gcode]")
{
    const auto sliced{slice(config_with(all_at_100))};
    const Planned planned{sliced->print};
    const std::vector<GcodeLine> lines{parse(sliced->gcode)};
    const Vec2d centre{centres_of(sliced->print).front()};
    const std::size_t layers{sliced->print.objects().front()->layers().size()};

    for (std::size_t layer = 1; layer < layers; ++layer) {
        INFO("layer " << layer);
        const Route *route{route_of(sliced->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        // The loop a G-code line ends on, or -1 between two perimeters. The cylinder is centred.
        const auto loop_at = [&](const std::size_t i) {
            const Vec2d point{Vec2d{lines[i].x, lines[i].y} - centre};
            for (std::size_t loop = 0; loop < route->members.size(); ++loop) {
                const Polyline polyline{route->members[loop]->polygon().split_at_first_point()};
                for (std::size_t k = 1; k < polyline.size(); ++k)
                    if (distance_to_segment(point, unscaled(polyline.points[k - 1]), unscaled(polyline.points[k])) <
                        0.02)
                        return int(loop);
            }
            return -1;
        };

        // The stretches below the route speed: from where to where, how long, at which speeds.
        struct Stretch { std::size_t first, last; double length; std::set<double> f; };
        std::vector<Stretch> slow;
        double fast{0.}, total{0.};
        const std::vector<std::size_t> moves{extrusions_in(lines, wall_ranges(lines, int(layer), {centre}).front())};
        bool open{false};
        for (const std::size_t i : moves) {
            const double length{length_of(lines, i)};
            total += length;
            REQUIRE(lines[i].f <= 6000.01);
            if (lines[i].f > 5999.5) {
                // Between two perimeters the route is always on a link, so below its speed.
                INFO("from " << lines[i - 1].x << " " << lines[i - 1].y << " to " << lines[i].x << " " << lines[i].y);
                REQUIRE((loop_at(i - 1) >= 0 && loop_at(i) >= 0));
                fast += length;
                open = false;
                continue;
            }
            if (!open)
                slow.push_back({i, i, 0., {}});
            open = true;
            slow.back().last = i;
            slow.back().length += length;
            slow.back().f.insert(lines[i].f);
        }
        // Three perimeters in Half loops: two crossings and the joint's two links.
        REQUIRE(slow.size() == 4);
        double lowest{6000.};
        std::set<double> speeds;
        for (const Stretch &stretch : slow) {
            CHECK(stretch.length <= 5.5);
            // From one perimeter to another one.
            CHECK(loop_at(stretch.first - 1) >= 0);
            CHECK(loop_at(stretch.last) >= 0);
            CHECK(loop_at(stretch.first - 1) != loop_at(stretch.last));
            CHECK(stretch.f.size() == 1);
            lowest = std::min(lowest, *stretch.f.begin());
            speeds.insert(*stretch.f.begin());
        }
        CHECK(fast > 0.8 * total);
        // Each link has the speed of its own bend: the tightest one that of the route's tightest bend.
        CHECK(lowest == Approx(60. * std::sqrt(1500. * route->tightest_bend)).margin(0.01));
        CHECK(speeds.size() > 1);
    }
}

TEST_CASE("Routes G-code: the cooling slowdown raises no limited speed", "[Routes][Gcode]")
{
    // Links and ramp are limited, the rest runs at 100 mm/s. Combined infill gives the cooling its sub-layers.
    const Items limited{with(all_at_100, {{"continuous_route", "half_height"}, {"machine_max_jerk_z", "1"},
        {"fill_density", "20%"}, {"infill_every_layers", "2"}, {"min_print_speed", "5"},
        {"fan_below_layer_time", "60"}})};
    struct At { double x, y, z, f; };
    const auto walls = [](const DynamicPrintConfig &config) {
        std::vector<At> result;
        for (const GcodeLine &line : parse(slice(config)->gcode))
            if (line.layer > 0 && is_wall(line))
                result.push_back({line.x, line.y, line.z, line.f});
        return result;
    };
    for (const std::string logic : {"uniform_cooling", "consistent_surface", "proportional"})
        for (const std::string combine : {"group_time", "top_layer_ceiling"}) {
            const Items items{with(limited, {{"cooling_slowdown_logic", logic}, {"cooling_combine_logic", combine}})};
            const std::vector<At> free{walls(config_with(with(items, {{"cooling", "0"}})))};
            // A layer and the one combined under it take about 9 s, the upper one of them alone 6 s: a mild
            // slowdown, then one which reaches every move.
            const std::string mild{combine == "group_time" ? "9" : "6.5"};
            for (const std::string &below : {mild, std::string{"60"}}) {
                INFO(logic << ", " << combine << ", slowdown below " << below << " s");
                const std::vector<At> cooled{walls(config_with(
                    with(items, {{"cooling", "1"}, {"slowdown_below_layer_time", below}})))};
                REQUIRE(cooled.size() == free.size());
                std::size_t raised{0}, slowed{0}, fastest{0}, kept{0};
                for (std::size_t i = 0; i < free.size(); ++i) {
                    REQUIRE(std::abs(cooled[i].x - free[i].x) < 1e-6);
                    REQUIRE(std::abs(cooled[i].y - free[i].y) < 1e-6);
                    // F is rewritten in whole mm/min.
                    raised += cooled[i].f > free[i].f + 1.;
                    slowed += cooled[i].f < free[i].f - 1.;
                    fastest += free[i].f > 5999.;
                    kept += free[i].f < 5999. && cooled[i].f > free[i].f - 1.;
                }
                CHECK(raised == 0);
                CHECK(slowed > 0);
                CHECK(fastest > free.size() / 4);
                // A mild slowdown of the fast stretches leaves the limited ones as they are.
                if (logic == "uniform_cooling" && below == mild)
                    CHECK(kept > 0);
            }
        }
}

TEST_CASE("Routes G-code: one width tag in a route, and only when the width changes", "[Routes][Gcode]")
{
    for (const std::string route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"}) {
        INFO(route);
        const auto sliced{slice(config_with({{"continuous_route", route}}))};
        std::size_t tags{0}, repeated{0}, doubled{0};
        std::string width;
        bool moved{true};
        for (const GcodeLine &line : parse(sliced->gcode)) {
            if (line.kind == MoveKind::Extrusion || line.kind == MoveKind::Travel)
                moved = true;
            if (line.text.rfind(";WIDTH:", 0) != 0)
                continue;
            if (line.layer > 0) {
                ++tags;
                repeated += line.text == width;
                doubled += !moved;
            }
            width = line.text;
            moved = false;
        }
        CHECK(tags > 10);
        CHECK(repeated == 0);
        CHECK(doubled == 0);
    }
}

namespace {

} // namespace

namespace {

// What the lines of one role have, by the length printed: speed (mm/s), acceleration, temperature.
struct RoleLengths
{
    std::map<int, double> speeds, accelerations, temperatures;
    double total{0.};
    double share(const std::map<int, double> &of, const int value) const
    {
        const auto found{of.find(value)};
        return found == of.end() ? 0. : found->second / total;
    }
    double highest() const { return speeds.empty() ? 0. : speeds.rbegin()->first; }
};

std::map<std::string, RoleLengths> by_role(const std::vector<GcodeLine> &lines)
{
    std::map<std::string, RoleLengths> result;
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        if (line.layer < 1 || !is_wall(line))
            continue;
        const double length{std::hypot(line.x - lines[i - 1].x, line.y - lines[i - 1].y)};
        RoleLengths &role{result[line.type]};
        role.total += length;
        role.speeds[int(std::lround(line.f / 60.))] += length;
        role.accelerations[int(line.acceleration)] += length;
        role.temperatures[int(line.temperature)] += length;
    }
    return result;
}

const std::vector<std::string> all_routes{"half_loops", "one_crossing", "half_height", "half_height_half_loops"};

struct OfRole { const char *type; int speed, acceleration, temperature; };
const std::vector<OfRole> of_roles{{"External perimeter", 30, 800, 190}, {"First internal perimeter", 50, 1200, 205},
    {"Second internal perimeter", 70, 1500, 210}};
const Items distinct{{"first_internal_perimeter_speed", "50"}, {"second_internal_perimeter_speed", "70"}};

} // namespace

TEST_CASE("Routes G-code: every role keeps its speed, acceleration and temperature in a route", "[Routes][Gcode]")
{
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string &route : all_routes)
            for (const bool wait : {false, true}) {
                INFO(generator << ", " << route << ", wait " << wait);
                const auto sliced{slice(config_with(with(distinct, {{"perimeter_generator", generator},
                    {"continuous_route", route}, {"temperature_wait_for_region_change", wait ? "1" : "0"}})), 20.)};
                const std::vector<GcodeLine> lines{parse(sliced->gcode)};
                const auto roles{by_role(lines)};
                REQUIRE(roles.size() == 3);
                for (const OfRole &expected : of_roles) {
                    INFO(expected.type);
                    const RoleLengths &found{roles.at(expected.type)};
                    // The rest is links, ramp and end beads, which have the lower values of their two lines.
                    CHECK(found.share(found.speeds, expected.speed) > 0.75);
                    CHECK(found.highest() == expected.speed);
                    CHECK(found.share(found.accelerations, expected.acceleration) > 0.85);
                    CHECK(found.accelerations.rbegin()->first == expected.acceleration);
                    CHECK(found.share(found.temperatures, expected.temperature) > 0.85);
                }
                const RoleLengths &external{roles.at("External perimeter")};
                CHECK(external.share(external.accelerations, 800) == Approx(1.));
                CHECK(external.share(external.temperatures, 190) == Approx(1.));
                for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer)
                    for (const WallRange &range : wall_ranges(lines, int(layer), centres_of(sliced->print))) {
                        const Breaks breaks{breaks_in(lines, range)};
                        CHECK(breaks.travels == 0);
                        CHECK(breaks.retractions == 0);
                        CHECK(breaks.waits == 0);
                    }
                CHECK(sliced->gcode.find(";_") == std::string::npos);
            }
}

TEST_CASE("Routes G-code: percentages, small perimeters, volumetric limits and automatic speed in a route",
          "[Routes][Gcode]")
{
    const std::vector<Items> settings{
        {{"external_perimeter_speed", "40%"}, {"perimeter_speed", "80"}, {"first_internal_perimeter_speed", "75%"},
         {"second_internal_perimeter_speed", "100%"}},
        // All three lines, or the two inner ones of the second cylinder, are small.
        {{"small_perimeter_speed", "22"}},
        // 0.45 x 0.2 mm is about 0.08 mm2: limits 70 and 50, not 30.
        {{"max_volumetric_speed", "3.2"}},
        {{"external_perimeter_speed", "0"}, {"first_internal_perimeter_speed", "0"},
         {"second_internal_perimeter_speed", "0"}, {"perimeter_speed", "0"}, {"small_perimeter_speed", "0"},
         {"max_print_speed", "60"}, {"max_volumetric_speed", "4"}},
    };
    for (const Items &of : settings)
        for (const double radius : {6., 7., 15.})
            for (const std::string &route : all_routes) {
                INFO(of.front().first << ", radius " << radius << ", " << route);
                // No bend limits anything at this acceleration.
                const Items items{with(with(distinct, of), {{"default_acceleration", "0"},
                    {"machine_max_acceleration_extruding", "0"}, {"machine_max_jerk_z", "0"}})};
                const auto routed{by_role(parse(slice(config_with(with(items, {{"continuous_route", route}})), radius)->gcode))};
                const auto off{by_role(parse(slice(config_with(with(items, {{"continuous_route", "off"}})), radius)->gcode))};
                for (const auto &[type, normal] : off) {
                    INFO(type << ": " << normal.highest() << " mm/s without a route");
                    REQUIRE(normal.speeds.size() == 1);
                    CHECK(routed.at(type).highest() == normal.highest());
                    // Where a volumetric limit sets the speed, an element with the reserve of the flow rule at joints
                    // (RouteDefaults) is that much slower.
                    const int capped{int(std::lround(normal.highest() / (1. + JointReserve)))};
                    double share{routed.at(type).share(routed.at(type).speeds, int(normal.highest()))};
                    if (capped != int(normal.highest()))
                        share += routed.at(type).share(routed.at(type).speeds, capped);
                    CHECK(share > 0.6);
                }
            }
}

TEST_CASE("Routes G-code: the cooling slowdown reaches the layer time of a normal print", "[Routes][Gcode]")
{
    // The time the walls of each layer above the first take at their set speeds, s.
    const auto wall_times = [](const std::string &gcode) {
        std::map<int, double> times;
        const std::vector<GcodeLine> lines{parse(gcode)};
        for (std::size_t i = 1; i < lines.size(); ++i)
            if (lines[i].layer > 0 && is_wall(lines[i]))
                times[lines[i].layer] += 60. * std::hypot(lines[i].x - lines[i - 1].x, lines[i].y - lines[i - 1].y) /
                    lines[i].f;
        return times;
    };
    // The three lines take about 9 s at 30, 50 and 70 mm/s, 25 s with the external at 10 mm/s and the others as many
    // times faster as they are, and 37 s with all of them at 10 mm/s.
    for (const std::string logic : {"uniform_cooling", "consistent_surface", "proportional"})
        for (const std::string &route : all_routes)
            for (const bool equalizer : {false, true})
                for (const std::string below : {"20", "33"}) {
                    INFO(logic << ", " << route << ", equalizer " << equalizer << ", below " << below);
                    Items items{with(distinct, {{"cooling_slowdown_logic", logic}, {"cooling", "1"},
                        {"slowdown_below_layer_time", below}, {"fan_below_layer_time", "10"}, {"min_print_speed", "10"},
                        {"machine_max_jerk_z", "0"}})}; // the ramp has no limit of its own
                    if (equalizer)
                        items = with(items, {{"max_volumetric_extrusion_rate_slope_positive", "50"},
                            {"max_volumetric_extrusion_rate_slope_negative", "50"}, {"use_relative_e_distances", "1"},
                            {"layer_gcode", "G92 E0"}});
                    const auto routed{slice(config_with(with(items, {{"continuous_route", route}})), 20.)};
                    const auto off{slice(config_with(with(items, {{"continuous_route", "off"}})), 20.)};
                    const std::map<int, double> of_route{wall_times(routed->gcode)}, normal{wall_times(off->gcode)};
                    REQUIRE(of_route.size() == normal.size());
                    for (const auto &[layer, time] : of_route) {
                        INFO("layer " << layer << ": " << time << " s, " << normal.at(layer) << " s without a route");
                        // Travels are not counted, and the slowdown is content with 95 %.
                        CHECK(time > 0.93 * std::stod(below));
                        CHECK(time > 0.95 * normal.at(layer));
                    }
                    const std::map<std::string, int> own{{"External perimeter", 30}, {"First internal perimeter", 50},
                        {"Second internal perimeter", 70}};
                    std::size_t too_slow{0}, too_fast{0};
                    for (const GcodeLine &line : parse(routed->gcode))
                        if (line.layer > 0 && is_wall(line)) {
                            too_slow += line.f < 10. * 60. - 1.;
                            too_fast += line.f > own.at(line.type) * 60. + 1.;
                        }
                    CHECK(too_slow == 0);
                    CHECK(too_fast == 0);
                }
}

TEST_CASE("Routes G-code: the cooling slowdown slows the lines of a route as a normal print does", "[Routes][Gcode]")
{
    // Every layer takes about 9 s before. Travels take less in a route, so the speeds differ a little.
    for (const std::string logic : {"uniform_cooling", "consistent_surface", "proportional"})
        for (const std::string below : {"12", "20", "600"}) {
            const Items items{with(distinct, {{"cooling_slowdown_logic", logic}, {"cooling", "1"},
                {"slowdown_below_layer_time", below}, {"fan_below_layer_time", "10"}, {"min_print_speed", "10"},
                {"default_acceleration", "0"}, {"machine_max_acceleration_extruding", "0"},
                {"machine_max_jerk_z", "0"}})};
            const auto normal{by_role(parse(slice(config_with(with(items, {{"continuous_route", "off"}})), 20.)->gcode))};
            for (const std::string &route : all_routes) {
                const auto sliced{slice(config_with(with(items, {{"continuous_route", route}})), 20.)};
                const auto routed{by_role(parse(sliced->gcode))};
                // Half height prints the second internal line twice: its layers take longer, so they need less slowdown.
                const bool longer{route.rfind("half_height", 0) == 0};
                for (const auto &[type, of_normal] : normal) {
                    INFO(logic << ", below " << below << ", " << route << ", " << type);
                    CHECK(routed.at(type).highest() > 0.88 * of_normal.highest() - 1.);
                    if (!longer || below == "600")
                        CHECK(routed.at(type).highest() < 1.12 * of_normal.highest() + 1.);
                }
                // The lines faster than the external come first: it keeps its speed.
                if (below == "12")
                    CHECK(routed.at("External perimeter").highest() == 30.);
                CHECK(sliced->gcode.find(";_") == std::string::npos);
            }
        }
}

TEST_CASE("Routes G-code: the end of the slowed inner lines runs at its own speed over the transition distance",
          "[Routes][Gcode]")
{
    // Of each layer above the first: the moves of the second internal line, with their speed in mm/s, and the width tags.
    struct Move { double length, speed; };
    struct OfLayer { std::vector<Move> moves; double length{0.}, e{0.}; std::vector<std::string> widths; };
    const auto layers_of = [](const std::string &gcode) {
        std::map<int, OfLayer> result;
        const std::vector<GcodeLine> lines{parse(gcode)};
        for (std::size_t i = 1; i < lines.size(); ++i) {
            if (lines[i].layer < 1)
                continue;
            OfLayer &layer{result[lines[i].layer]};
            if (lines[i].text.rfind(";WIDTH:", 0) == 0)
                layer.widths.push_back(lines[i].text);
            if (!is_wall(lines[i]))
                continue;
            layer.e += lines[i].e;
            if (lines[i].type == "Second internal perimeter") {
                layer.moves.push_back({std::hypot(lines[i].x - lines[i - 1].x, lines[i].y - lines[i - 1].y), lines[i].f / 60.});
                layer.length += layer.moves.back().length;
            }
        }
        return result;
    };
    const auto speed_at = [](const OfLayer &layer, const double at) {
        double length{0.};
        for (const Move &move : layer.moves)
            if ((length += move.length) >= at)
                return move.speed;
        return layer.moves.back().speed;
    };
    std::vector<std::string> routes{all_routes};
    routes.push_back("off");
    // The slowdown takes the second internal line below its speed, or everything to the lowest speed.
    for (const std::string below : {"16", "600"})
        for (const std::string relative : {"0", "1"})
            for (const std::string &route : routes) {
                const auto sliced = [&](const std::string &distance, const std::string &cooling) {
                    return layers_of(slice(config_with(with(distinct, {{"continuous_route", route}, {"cooling", cooling},
                        {"cooling_slowdown_logic", "consistent_surface"}, {"slowdown_below_layer_time", below},
                        {"fan_below_layer_time", "10"}, {"min_print_speed", "10"}, {"default_acceleration", "0"},
                        {"machine_max_acceleration_extruding", "0"}, {"machine_max_jerk_z", "0"},
                        {"use_relative_e_distances", relative}, {"layer_gcode", relative == "1" ? "G92 E0" : ""},
                        {"cooling_perimeter_transition_distance", distance}})), 20.)->gcode);
                };
                const auto free{sliced("0", "0")}, none{sliced("0", "1")};
                for (const std::string distance : {"1", "3", "10"}) {
                    const auto with_distance{sliced(distance, "1")};
                    REQUIRE(with_distance.size() == none.size());
                    for (const auto &[index, layer] : with_distance) {
                        INFO(route << ", below " << below << ", relative E " << relative << ", " << distance
                             << " mm, layer " << index);
                        REQUIRE(layer.length == Approx(free.at(index).length).margin(0.02));
                        CHECK(layer.widths == none.at(index).widths);
                        CHECK(layer.e == Approx(none.at(index).e).epsilon(1e-4));
                        std::size_t slow{0}, fast{0};
                        for (double from_end = 0.1; from_end < layer.length; from_end += 0.2) {
                            const double at{layer.length - from_end}, own{speed_at(free.at(index), at)};
                            // Not at a point, where the lengths of the prints differ by the rounding.
                            if (std::abs(from_end - std::stod(distance)) < 0.05 ||
                                own != speed_at(free.at(index), at - 0.03) || own != speed_at(free.at(index), at + 0.03))
                                continue;
                            const double speed{speed_at(layer, at)};
                            if (from_end < std::stod(distance))
                                slow += std::abs(speed - own) > 0.1;
                            else
                                fast += own > 60. && speed > 50.;
                        }
                        CHECK(slow == 0);
                        CHECK(fast == 0);
                    }
                }
            }
}

TEST_CASE("Routes G-code: a wall is one unbroken extrusion", "[Routes][Gcode]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        for (const bool relative : {false, true}) {
            INFO(generator << ", relative E " << relative);
            const DynamicPrintConfig config{config_with({
                {"perimeter_generator", generator},
                {"use_relative_e_distances", relative ? "1" : "0"},
                {"layer_gcode", relative ? "G92 E0" : ""},
            })};
            const auto sliced{slice(config, 10., 2)};
            REQUIRE(sliced->print.objects().front()->instances().size() == 2);
            const Planned planned{sliced->print};
            const std::vector<GcodeLine> lines{parse(sliced->gcode)};
            const std::vector<Vec2d> centres{centres_of(sliced->print)};
            const std::size_t layers{sliced->print.objects().front()->layers().size()};

            route_feedrates(*sliced, lines);

            std::size_t move_inwards{0};
            for (const GcodeLine &line : lines)
                move_inwards += line.text.find("move inwards") != std::string::npos;
            // Only the normal walls, those of the first layer, move inwards.
            CHECK(move_inwards == centres.size());

            for (std::size_t layer = 1; layer < layers; ++layer) {
                INFO("layer " << layer);
                const Route *route{route_of(sliced->print, planned.planner, layer)};
                REQUIRE(route != nullptr);
                const std::vector<WallRange> ranges{wall_ranges(lines, int(layer), centres)};
                for (std::size_t instance = 0; instance < ranges.size(); ++instance) {
                    const WallRange &range{ranges[instance]};
                    CHECK(extruded_volume(lines, range, sliced->config) ==
                          Approx(volume_of(*route)).epsilon(0.005));
                    // The preview shows the real roles.
                    std::set<std::string> types;
                    for (std::size_t i = range.first; i <= range.last; ++i)
                        types.insert(lines[i].type);
                    CHECK(types.size() == 3);
                    // The path is not clipped at its end.
                    const Vec2d end{unscaled(route->path.back().path.back().point) + centres[instance]};
                    CHECK((Vec2d{lines[range.last].x, lines[range.last].y} - end).norm() < 0.01);
                }
            }
        }
    }
}

TEST_CASE("Routes G-code: the width shown inside a route is that of the bead", "[Routes][Gcode]")
{
    for (const std::string route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"}) {
        INFO(route);
        const auto sliced{slice(config_with({{"continuous_route", route}}))};
        const std::vector<GcodeLine> lines{parse(sliced->gcode)};
        const std::vector<Vec2d> centres{centres_of(sliced->print)};
        const double filament{sliced->config.opt<ConfigOptionFloats>("filament_diameter")->get_at(0)};
        const double filament_area{0.25 * PI * filament * filament};

        std::size_t narrow{0}, checked{0}, wrong{0};
        double width{0.}, height{0.};
        int layer{-1};
        std::vector<WallRange> ranges;
        for (std::size_t i = 1; i < lines.size(); ++i) {
            const GcodeLine &line{lines[i]};
            if (line.text.rfind(";WIDTH:", 0) == 0)
                width = std::stod(line.text.substr(7));
            if (line.text.rfind(";HEIGHT:", 0) == 0)
                height = std::stod(line.text.substr(8));
            if (line.layer != layer) {
                layer = line.layer;
                ranges = layer > 0 ? wall_ranges(lines, layer, centres) : std::vector<WallRange>{};
            }
            const bool inside{std::any_of(ranges.begin(), ranges.end(),
                [i](const WallRange &range) { return !range.empty && i >= range.first && i <= range.last; })};
            const double length{std::hypot(line.x - lines[i - 1].x, line.y - lines[i - 1].y)};
            // Short moves round their E too much; on the ramp the bead is lower than its tag says.
            if (!inside || line.kind != MoveKind::Extrusion || length < 0.15 || std::abs(line.z - lines[i - 1].z) > 1e-6)
                continue;
            const double bead{line.e * filament_area / length / height + height * (1. - 0.25 * PI)};
            ++checked;
            narrow += bead < 0.2;
            wrong += std::abs(width - bead) > 0.02;
        }
        CHECK(checked > 100);
        CHECK(narrow > 0);
        CHECK(wrong == 0);
    }
}

TEST_CASE("Routes G-code: the bends of a route limit its speed", "[Routes][Gcode]")
{
    SECTION("acceleration of the external") {
        const auto sliced{slice(config_with(all_at_100))};
        check_bend_limit(*sliced, 1500.);

        // A normal wall still gets 100 mm/s.
        const auto off{slice(config_with(with(all_at_100, {{"continuous_route", "off"}})))};
        const std::vector<GcodeLine> lines{parse(off->gcode)};
        for (const GcodeLine &line : lines)
            if (line.layer > 0 && is_wall(line))
                REQUIRE(line.f == Approx(6000.));
    }
    SECTION("no acceleration sent: that of the machine") {
        const auto sliced{slice(config_with(with(all_at_100,
            {{"default_acceleration", "0"}, {"machine_max_acceleration_extruding", "1100"}})))};
        CHECK(sliced->gcode.find("M204") == std::string::npos);
        check_bend_limit(*sliced, 1100.);
    }
    SECTION("no acceleration known: no limit from the bends") {
        const auto sliced{slice(config_with(with(all_at_100,
            {{"default_acceleration", "0"}, {"machine_max_acceleration_extruding", "0"}})))};
        check_feedrate(*sliced, parse(sliced->gcode), 6000.);
    }
    SECTION("the acceleration the writer lowers to that of the machine") {
        const auto sliced{slice(config_with(with(all_at_100, {{"gcode_flavor", "marlin2"},
            {"machine_limits_usage", "emit_to_gcode"}, {"machine_max_acceleration_extruding", "500"}})))};
        const std::vector<GcodeLine> lines{parse(sliced->gcode)};
        const std::vector<WallRange> ranges{wall_ranges(lines, 1, centres_of(sliced->print))};
        CHECK(lines[ranges.front().first].acceleration == 500.);
        check_bend_limit(*sliced, 500.);
    }
}

TEST_CASE("Routes G-code: a gentler bend allows more speed", "[Routes][Gcode]")
{
    // Steepness below, at and above the default of 12. The bends limit all three below 100 mm/s.
    std::vector<double> feedrates;
    for (const std::string steepness : {"8", "12", "16"}) {
        INFO("steepness " << steepness);
        const auto sliced{slice(config_with(with(all_at_100,
            {{"default_acceleration", "1000"}, {"continuous_route_steepness", steepness}})))};
        const std::vector<double> of_layers{check_bend_limit(*sliced, 1000.)};
        REQUIRE_FALSE(of_layers.empty());
        feedrates.push_back(of_layers.front());
    }
    INFO("F" << feedrates[0] << ", F" << feedrates[1] << ", F" << feedrates[2]);
    CHECK(feedrates[0] > 1.2 * feedrates[1]);
    CHECK(feedrates[1] > 1.1 * feedrates[2]);
}

TEST_CASE("Routes G-code: a change of flow does not limit the speed", "[Routes][Gcode]")
{
    // Loops of two widths, so the flow changes in the links, and no acceleration known for the bends.
    const auto sliced{slice(config_with(with(all_at_100, {
        {"default_acceleration", "0"},
        {"machine_max_acceleration_extruding", "0"},
        {"external_perimeter_extrusion_width", "0.6"},
        {"perimeter_extrusion_width", "0.4"},
    })))};
    check_feedrate(*sliced, parse(sliced->gcode), 6000.);
}

TEST_CASE("Routes G-code: a rounded inner corner does not slow an Arachne wall", "[Routes][Gcode]")
{
    // An L with the aligned seam in its inner corner, which Arachne rounds and classic does not.
    std::vector<double> feedrates;
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto sliced{slice_mesh(config_with(with(all_at_100, {{"perimeter_generator", generator}})), l_mesh())};
        const Planned planned{sliced->print};
        const Route *route{route_of(sliced->print, planned.planner, 1)};
        REQUIRE(route != nullptr);
        // The object is centred: the inner corner of the L is at (-5, -5) from its middle.
        REQUIRE((joint_of(*route).centre - Vec2d{-5., -5.}).norm() < 2.);
        // The slowest link.
        const std::vector<double> of_layers{check_bend_limit(*sliced, 1500.)};
        REQUIRE_FALSE(of_layers.empty());
        feedrates.push_back(of_layers.front());
    }
    INFO("classic F" << feedrates[0] << ", arachne F" << feedrates[1]);
    CHECK(feedrates[1] >= 0.9 * feedrates[0]);
}

TEST_CASE("Routes G-code: the export counts the layers it slows", "[Routes][Gcode]")
{
    // At 100 mm/s the bends of every route lower the speed, at 30 mm/s of none.
    for (const bool fast : {true, false}) {
        INFO("fast " << fast);
        // Processed, not exported: an export adds its warnings only while its step is not done yet.
        const auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_with(fast ? all_at_100 : Items{});
        Test::init_print({make_cylinder(10., 2.)}, sliced->print, sliced->model, sliced->config);
        sliced->print.process();
        GCodeGenerator generator{&sliced->print};
        const boost::filesystem::path path{boost::filesystem::unique_path()};
        generator.do_export(&sliced->print, path.string().c_str(), nullptr, nullptr);
        boost::nowide::remove(path.string().c_str());

        const PrintObject *object{sliced->print.objects().front()};
        const std::size_t layers{object->layers().size()};
        const Report &report{only_report(generator.routes(), object)};
        CHECK(report.routed_layers == layers - 1);
        CHECK(report.slowed_layers == (fast ? layers - 1 : 0));
    }
}

TEST_CASE("Routes G-code: the print order of the loops does not change the route", "[Routes][Gcode]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        const Items base{{"perimeter_generator", generator}, {"use_relative_e_distances", "1"},
            {"layer_gcode", "G92 E0"}};
        const auto reference{slice(config_with(base))};
        const std::vector<GcodeLine> reference_lines{parse(reference->gcode)};
        route_feedrates(*reference, reference_lines);
        for (const std::string option :
             {"first_internal_perimeter_last", "external_perimeters_first", "reverse_internal_perimeters"}) {
            INFO(generator << ", " << option);
            const auto sliced{slice(config_with(with(base, {{option, "1"}})))};
            const std::vector<GcodeLine> lines{parse(sliced->gcode)};
            route_feedrates(*sliced, lines);
            // The first layer is printed normally, in the order asked for.
            const auto above_first = [](const std::vector<GcodeLine> &all) {
                std::vector<std::string> moves{wall_moves(all)};
                moves.erase(std::remove_if(moves.begin(), moves.end(),
                    [](const std::string &move) { return move.rfind("0 ", 0) == 0; }), moves.end());
                return moves;
            };
            CHECK(above_first(lines) == above_first(reference_lines));
            // The option does change the order of a normal wall.
            if (option == "external_perimeters_first")
                CHECK(wall_moves(lines) != wall_moves(reference_lines));
        }
    }
}

TEST_CASE("Routes G-code: with the menu Off the new settings change nothing", "[Routes][Gcode]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        DynamicPrintConfig with_keys{config_with({
            {"perimeter_generator", generator},
            {"continuous_route", "off"},
            {"continuous_route_link_length", "3"},
            {"continuous_route_overlap", "20%"},
            {"continuous_route_steepness", "8"},
            {"continuous_route_protection", "strict"},
        })};
        DynamicPrintConfig without{with_keys};
        for (const char *key : {"continuous_route", "continuous_route_protection", "continuous_route_link_length",
                 "continuous_route_overlap", "continuous_route_ramp_length", "continuous_route_crossing_taper",
                 "continuous_route_steepness"})
            REQUIRE(without.erase(key));
        CHECK(body_of(slice(with_keys)->gcode) == body_of(slice(without)->gcode));
    }
}

TEST_CASE("Routes planner: each slowed layer is counted once", "[Routes][Gcode]")
{
    const auto sliced{slice(config_with({}))};
    const Planned planned{sliced->print};
    const PrintObject *object{sliced->print.objects().front()};
    const std::size_t layers{object->layers().size()};
    const auto slowed = [&]() { return only_report(planned.planner, object).slowed_layers; };
    const auto loop_of = [&](const std::size_t layer) {
        return route_of(sliced->print, planned.planner, layer)->members.front();
    };

    CHECK(slowed() == 0);
    planned.planner.count_slowed(loop_of(1));
    planned.planner.count_slowed(loop_of(1));
    planned.planner.count_slowed(route_of(sliced->print, planned.planner, 1)->members.back());
    CHECK(slowed() == 1);
    planned.planner.count_slowed(loop_of(2));
    CHECK(slowed() == 2);
    // Not part of a route.
    planned.planner.count_slowed(nullptr);
    CHECK(slowed() == 2);

    tbb::parallel_for(std::size_t{0}, 50 * (layers - 1),
        [&](const std::size_t i) { planned.planner.count_slowed(loop_of(1 + i % (layers - 1))); });
    CHECK(slowed() == layers - 1);
}

// STEP-24: lowered starts. No topology builds a lowered path yet, so the export gets a hand-made one.

namespace {

// Makes the path of a route a lower stretch of half the layer, a ramp up and an upper rest. With
// `all_low` the whole path stays on the lower half, which no route does.
void lower_path(Route &route, const bool all_low)
{
    using Geometry::ArcWelder::Path;
    Path points;
    for (const GCode::SmoothPathElement &element : route.path)
        points.insert(points.end(), element.path.begin() + (points.empty() ? 0 : 1), element.path.end());

    const std::size_t lower_end{points.size() / 3};
    const std::size_t ramp_end{points.size() / 2};
    ExtrusionAttributes full{route.path.front().path_attributes};
    ExtrusionAttributes half{full};
    half.height = full.height / 2.f;
    half.mm3_per_mm = full.mm3_per_mm / 2.;

    const auto element = [&points](
        const ExtrusionAttributes &attributes, const std::size_t first, const std::size_t last,
        const auto &height_fraction
    ) {
        GCode::SmoothPathElement result{attributes, {}};
        for (std::size_t i = first; i <= last; ++i) {
            Geometry::ArcWelder::Segment segment{points[i]};
            segment.height_fraction = height_fraction(i);
            result.path.push_back(segment);
        }
        return result;
    };
    const auto lower = [](std::size_t) { return 0.f; };

    // The hand-made path has no links and no ramp that its speed would know of.
    route.limits.clear();
    if (all_low) {
        route.path = {element(half, 0, points.size() - 1, lower)};
        return;
    }
    route.path = {
        element(half, 0, lower_end, lower),
        element(full, lower_end, ramp_end, [=](const std::size_t i) {
            return 0.5f + 0.5f * float(i - lower_end) / float(ramp_end - lower_end);
        }),
        element(half, ramp_end, points.size() - 1, [](std::size_t) { return 1.f; }),
    };
}

// While one exists, every export gets lowered routes.
struct LoweredRoutes
{
    explicit LoweredRoutes(const bool all_low = false)
    {
        Planner::change_route_for_test = [all_low](Route &route) { lower_path(route, all_low); };
    }
    ~LoweredRoutes() { Planner::change_route_for_test = {}; }
};

// Where the routes of each layer start in the G-code, all objects and instances.
// A height of the G-code, as a key.
long height_key(const double z) { return std::lround(z * 1000.); }

// Where the routes of each height start in the G-code, all objects and instances.
std::map<long, std::vector<Vec2d>> route_starts(const Print &print)
{
    const Planned planned{print};
    std::map<long, std::vector<Vec2d>> starts;
    for (const PrintObject *object : print.objects())
        for (std::size_t layer = 1; layer < object->layers().size(); ++layer) {
            std::set<const Route *> routes;
            for (const LayerRegion *region : object->layers()[layer]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                        for (const ExtrusionEntity *loop : island->entities)
                            if (const Route *route{planned.planner.find(loop)})
                                routes.insert(route);
            for (const Route *route : routes)
                for (const PrintInstance &instance : object->instances())
                    starts[height_key(object->layers()[layer]->print_z)].push_back(
                        unscaled(Point{route->path.front().path.front().point + instance.shift}));
        }
    return starts;
}

// Reads every move of the G-code, whatever wrote it, on the layers with routes. Each route must start
// at z - h/2 and at z again afterwards; the head goes down only there, straight; nothing goes below
// z - h/2; nothing moves sideways without extruding below the layer's height; no extrusion falls.
void check_head_heights(const Sliced &sliced, const double height = 0.2)
{
    // Z is written to 0.001 mm, and h/2 may not be a multiple of that.
    constexpr double tolerance{0.0011};
    const std::map<long, std::vector<Vec2d>> starts{route_starts(sliced.print)};
    const std::vector<GcodeLine> lines{parse(sliced.gcode)};

    const auto start_at = [&starts](const double z, const Vec2d &point) -> std::size_t {
        const auto found{starts.find(height_key(z))};
        if (found != starts.end())
            for (std::size_t i = 0; i < found->second.size(); ++i)
                if ((found->second[i] - point).norm() < 0.002)
                    return i;
        return std::size_t(-1);
    };

    double layer_z{0.};
    bool arrived{false};
    std::map<long, std::set<std::size_t>> started;
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        const GcodeLine &before{lines[i - 1]};
        if (line.text.rfind(";Z:", 0) == 0) {
            layer_z = std::stod(line.text.substr(3));
            arrived = false;
        }
        // The first layer of an object has no route.
        if (line.layer < 1 || layer_z < 1.5 * height ||
            (line.text.rfind("G1 ", 0) != 0 && line.text.rfind("G0 ", 0) != 0))
            continue;
        INFO("line " << i << ", layer " << line.layer << " at z " << layer_z << ": " << line.text
             << " from z " << before.z);
        const Vec2d from{before.x, before.y};
        const Vec2d to{line.x, line.y};
        const bool moves_xy{(to - from).norm() > 0.0005};
        const bool extrudes{line.kind == MoveKind::Extrusion};
        const bool low{line.z < layer_z - tolerance};
        const bool was_low{before.z < layer_z - tolerance};
        const double floor_z{layer_z - height / 2. - tolerance};

        // Downwards only to half a layer below, never further.
        if (line.z < before.z - tolerance)
            REQUIRE(line.z >= floor_z);
        if (extrudes) {
            REQUIRE(before.z >= floor_z);
            REQUIRE(line.z >= floor_z);
            REQUIRE(line.z >= before.z - tolerance);
        }
        if (arrived && !extrudes) {
            // Travels and wipes keep the height of the layer.
            if (moves_xy) {
                REQUIRE_FALSE(low);
                REQUIRE_FALSE(was_low);
            } else if (low && line.z < before.z - tolerance) {
                // The head goes down only above the start of a route.
                REQUIRE(start_at(layer_z, to) != std::size_t(-1));
            }
        }
        if (extrudes) {
            const std::size_t start{start_at(layer_z, from)};
            if (start != std::size_t(-1) && std::abs(before.z - (layer_z - height / 2.)) < tolerance)
                started[height_key(layer_z)].insert(start);
        }
        arrived = arrived || line.z >= layer_z - tolerance;
    }
    REQUIRE_FALSE(starts.empty());
    for (const auto &[z, of_height] : starts) {
        INFO("height " << z / 1000.);
        CHECK(started[z].size() == of_height.size());
    }
}

Items travel_items(const bool ramping_lift, const bool retract_at_layer_change, const bool wipe)
{
    return {
        {"travel_ramping_lift", ramping_lift ? "1" : "0"},
        {"travel_max_lift", "0.4"},
        {"travel_slope", "3"},
        {"retract_lift", "0.2"},
        {"retract_length", "0.8"},
        {"retract_before_travel", "1"},
        {"retract_layer_change", retract_at_layer_change ? "1" : "0"},
        {"wipe", wipe ? "1" : "0"},
    };
}

// The outline with its holes, `height` mm high.
TriangleMesh prism_of(const ExPolygon &shape, const double height)
{
    indexed_triangle_set its;
    const auto add_triangles = [&its](const std::vector<Vec3d> &vertices) {
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    };
    add_triangles(triangulate_expolygon_3d(shape, height, NORMALS_UP));
    add_triangles(triangulate_expolygon_3d(shape, 0., NORMALS_DOWN));
    its_merge(its, wall_strip(shape.contour, 0., height));
    for (const Polygon &hole : shape.holes)
        its_merge(its, wall_strip(hole, 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A ring of 2 mm height, or of `height`, between two circles around the same centre.
TriangleMesh ring_mesh(const double outer_radius, const double inner_radius, const double height = 2.)
{
    const auto circle = [](const double radius, const bool clockwise) {
        Polygon result;
        for (int i = 0; i < 180; ++i) {
            const double angle{(clockwise ? -2. : 2.) * PI * i / 180};
            result.points.emplace_back(Point::new_scale(radius * std::cos(angle), radius * std::sin(angle)));
        }
        return result;
    };
    ExPolygon shape;
    shape.contour = circle(outer_radius, false);
    shape.holes = {circle(inner_radius, true)};
    return prism_of(shape, height);
}

// A ring which is two walls of two loops, side by side with next to no space between them.
TriangleMesh wall_of_two_contours() { return ring_mesh(10., 8.); }

// Two cylinders, each an object of its own.
std::unique_ptr<Sliced> slice_two(
    const DynamicPrintConfig &config, const std::function<void(Model &)> &change)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print({make_cylinder(10., 2.), make_cylinder(10., 2.)}, sliced->print, sliced->model,
        sliced->config);
    change(sliced->model);
    sliced->print.apply(sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

} // namespace

TEST_CASE("Routes G-code: a lowered route starts half a layer down, above its start", "[Routes][Gcode]")
{
    const LoweredRoutes lowered;
    for (const bool ramping_lift : {false, true})
        for (const bool retract_at_layer_change : {false, true})
            for (const bool wipe : {false, true}) {
                INFO("ramped lift " << ramping_lift << ", retract at layer change "
                     << retract_at_layer_change << ", wipe " << wipe);
                // Two instances: each layer has a first and a later island.
                const auto sliced{slice(
                    config_with(travel_items(ramping_lift, retract_at_layer_change, wipe)), 10., 2)};
                check_head_heights(*sliced);
            }
}

TEST_CASE("Routes G-code: a lowered route after a tool change", "[Routes][Gcode]")
{
    const LoweredRoutes lowered;
    for (const bool wipe_tower : {false, true})
        for (const bool ramping_lift : {false, true}) {
            INFO("wipe tower " << wipe_tower << ", ramped lift " << ramping_lift);
            Items items{travel_items(ramping_lift, false, true)};
            items.insert(items.end(), {
                {"nozzle_diameter", "0.4,0.4"},
                {"extruder_offset", "0x0,0x0"},
                {"filament_diameter", "1.75,1.75"},
                {"temperature", "200,200"},
                {"first_layer_temperature", "200,200"},
            });
            if (wipe_tower)
                items.insert(items.end(), {
                    {"wipe_tower", "1"},
                    {"use_relative_e_distances", "1"},
                    {"layer_gcode", "G92 E0"},
                });
            else
                items.emplace_back("toolchange_gcode", "T[next_extruder]\nG1 Z{layer_z+3} F600");
            const auto sliced{slice_two(config_with(items), [](Model &model) {
                model.objects.back()->config.set("extruder", 2);
            })};
            REQUIRE(sliced->gcode.find("\nT1") != std::string::npos);
            REQUIRE((sliced->gcode.find(";TYPE:Wipe tower") != std::string::npos) == wipe_tower);
            check_head_heights(*sliced);
        }
}

TEST_CASE("Routes G-code: a lowered route after custom G-code", "[Routes][Gcode]")
{
    const LoweredRoutes lowered;
    for (const bool ramping_lift : {false, true}) {
        INFO("ramped lift " << ramping_lift);
        Items items{travel_items(ramping_lift, false, false)};
        // It moves the head without the knowledge of the writer.
        items.emplace_back("layer_gcode", "G1 Z{layer_z+3} F600");
        items.emplace_back("color_change_gcode", "M600 ; change colour");
        const auto sliced{slice_two(config_with(items), [](Model &model) {
            model.custom_gcode_per_print_z().gcodes.push_back(
                {0.6, CustomGCode::ColorChange, 1, "#FF0000", ""});
        })};
        REQUIRE(sliced->gcode.find("M600 ; change colour") != std::string::npos);
        check_head_heights(*sliced);
    }
}

TEST_CASE("Routes G-code: the head is at the layer's height after a route", "[Routes][Gcode]")
{
    // A path that ends on the lower half: whatever a route does, the head must not leave it low.
    const LoweredRoutes lowered{true};
    for (const bool ramping_lift : {false, true}) {
        INFO("ramped lift " << ramping_lift);
        const auto sliced{slice(config_with(travel_items(ramping_lift, false, true)), 10., 2)};
        check_head_heights(*sliced);
    }
}

// STEP-24: Half height in real slices.

namespace {

// A cylinder wall in Half height with a ramp of 3 mm.
DynamicPrintConfig half_height_with(const Items &items)
{
    return config_with(with({{"continuous_route", "half_height"}, {"continuous_route_ramp_length", "3"}}, items));
}

double flat_of(const Sliced &sliced)
{
    return sliced.config.option<ConfigOptionFloats>("nozzle_flat_diameter")->get_at(0);
}

// One extrusion of the G-code, with what the last ";Z:", ";HEIGHT:" and ";WIDTH:" tags said.
struct Move
{
    Vec2d from, to;
    double z_from, z_to, layer_z, height, width;
    int layer;
    std::size_t run; // extrusions without a travel or a retraction between them
    double f;        // mm/min
    double e;        // mm of filament
};

std::vector<Move> extrusions_of(const std::string &gcode)
{
    const std::vector<GcodeLine> lines{parse(gcode)};
    std::vector<Move> moves;
    double layer_z{0.}, height{0.}, width{0.};
    std::size_t run{0};
    bool broken{true};
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        if (line.text.rfind(";Z:", 0) == 0)
            layer_z = std::stod(line.text.substr(3));
        else if (line.text.rfind(";HEIGHT:", 0) == 0)
            height = std::stod(line.text.substr(8));
        else if (line.text.rfind(";WIDTH:", 0) == 0)
            width = std::stod(line.text.substr(7));
        if (line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction)
            broken = true;
        if (line.kind != MoveKind::Extrusion)
            continue;
        run += broken;
        broken = false;
        const GcodeLine &before{lines[i - 1]};
        moves.push_back({{before.x, before.y}, {line.x, line.y}, before.z, line.z, layer_z, height, width,
            line.layer, run, line.f, line.e});
    }
    return moves;
}

constexpr double ZTolerance{0.0011};

// An independent reader of D24: no lowered extrusion passes closer to another extrusion which stands
// higher than its nozzle than the flat, half that bead and the margin allow. The other one may be printed
// later at the same height (the order in a layer does not count unless asked for), but not on a higher layer.
void check_clear_of_material(const Sliced &sliced, const bool printed_before_only = false)
{
    const std::vector<Move> moves{extrusions_of(sliced.gcode)};
    std::size_t lowered{0};
    for (const Move &low : moves) {
        const double nozzle{std::min(low.z_from, low.z_to)};
        if (low.layer < 1 || nozzle > low.layer_z - ZTolerance)
            continue;
        ++lowered;
        for (const Move &other : moves) {
            // `printed_before_only`: only what stands there when the nozzle comes by.
            if (printed_before_only && &other >= &low)
                break;
            if (other.run == low.run || std::max(other.z_from, other.z_to) <= nozzle + ZTolerance ||
                other.layer_z > low.layer_z + ZTolerance)
                continue;
            const double needed{flat_of(sliced) / 2. + other.width / 2. + ClearanceMargin - 0.005};
            const int steps{std::max(1, int(std::ceil((low.to - low.from).norm() / 0.1)))};
            for (int i = 0; i <= steps; ++i) {
                const Vec2d point{low.from + (low.to - low.from) * (double(i) / steps)};
                if (distance_to_segment(point, other.from, other.to) < needed) {
                    INFO("lowered nozzle at " << point.x() << ", " << point.y() << " z " << nozzle
                         << " beside a bead up to z " << std::max(other.z_from, other.z_to));
                    FAIL_CHECK("closer than " << needed << " mm");
                    return;
                }
            }
        }
    }
    CHECK(lowered > 0);
}

// How far the highest bead beside a lowered move stands above its nozzle, mm, read from the G-code: of the beads
// of other extrusions within the clearance of D24, those printed before it or at its height or below (the order in
// a layer does not count). 0: there is none.
double height_beside_lowered(const Sliced &sliced)
{
    const std::vector<Move> moves{extrusions_of(sliced.gcode)};
    double height{0.};
    for (std::size_t i = 0; i < moves.size(); ++i) {
        const Move &low{moves[i]};
        const double nozzle{std::min(low.z_from, low.z_to)};
        if (low.layer < 1 || nozzle > low.layer_z - ZTolerance)
            continue;
        const int steps{std::max(1, int(std::ceil((low.to - low.from).norm() / 0.1)))};
        for (std::size_t j = 0; j < moves.size(); ++j) {
            const Move &other{moves[j]};
            const double above{std::max(other.z_from, other.z_to) - nozzle};
            if (above <= height + ZTolerance || other.run == low.run ||
                (j > i && other.layer_z > low.layer_z + ZTolerance))
                continue;
            const double needed{flat_of(sliced) / 2. + other.width / 2. + ClearanceMargin - 0.005};
            for (int step = 0; step <= steps; ++step)
                if (distance_to_segment(low.from + (low.to - low.from) * (double(step) / steps), other.from,
                        other.to) < needed) {
                    height = above;
                    break;
                }
        }
    }
    return height;
}

// The promise of the warning, read from the G-code: no route goes further down than half a layer, and nothing
// printed before a lowered move stands higher above it than that.
void check_half_a_layer(const Sliced &sliced)
{
    const double half{sliced.config.opt_float("layer_height") / 2.};
    for (const Move &move : extrusions_of(sliced.gcode))
        if (move.layer >= 1)
            REQUIRE(std::min(move.z_from, move.z_to) >= move.layer_z - half - ZTolerance);
    const double height{height_beside_lowered(sliced)};
    CHECK(height > 0.);
    CHECK(height <= half + ZTolerance);
}

// Each route of the G-code: half beads at z - h/2 first, a ramp of full height elements up to z, the
// external at z, half beads at z last. The ";HEIGHT:" tags are right all along.
// `thin`: a thin wall, whose hole's external is printed at full height, in half_height_half_loops on the way
// through the upper half and back, with `hole_last` (half_height) at the end of the path.
void check_half_height_routes(
    const Sliced &sliced, const double height, const std::size_t expected_per_layer, const bool thin = false,
    const bool hole_last = false
)
{
    const std::map<long, std::vector<Vec2d>> starts{route_starts(sliced.print)};
    const std::vector<Move> moves{extrusions_of(sliced.gcode)};
    std::map<long, std::size_t> found;
    for (std::size_t first = 0; first < moves.size();) {
        std::size_t end{first + 1};
        while (end < moves.size() && moves[end].run == moves[first].run)
            ++end;
        const Move &start{moves[first]};
        const bool low{start.layer >= 1 && start.z_from < start.layer_z - height / 2. + ZTolerance};
        if (!low) {
            // Only a route goes below the height of its layer.
            for (std::size_t i = first; i < end; ++i)
                if (moves[i].layer >= 1) {
                    REQUIRE(moves[i].z_from >= moves[i].layer_z - ZTolerance);
                    REQUIRE(moves[i].z_to >= moves[i].layer_z - ZTolerance);
                }
            first = end;
            continue;
        }
        INFO("route from line of layer " << start.layer << " at " << start.from.x() << ", " << start.from.y());
        ++found[height_key(start.layer_z)];
        const double top{start.layer_z};
        double lower{0.}, ramp{0.}, full{0.}, upper{0.}, hole{0.};
        // 0 lower half, 1 ramp, 2 external, 3 upper half; thin walls: 4 the hole's external, 5 upper half.
        int phase{0};
        for (std::size_t i = first; i < end; ++i) {
            const Move &move{moves[i]};
            const double length{(move.to - move.from).norm()};
            const bool half{std::abs(move.height - height / 2.) < ZTolerance};
            const bool whole{std::abs(move.height - height) < ZTolerance};
            // STEP-38: on the one link onto the hole's external the height grows from half to full.
            const bool joining{!half && !whole && thin && hole_last && (phase == 3 || phase == 4) &&
                move.height > height / 2. && move.height < height};
            REQUIRE((half || whole || joining));
            const bool at_low{std::abs(move.z_to - (top - height / 2.)) < ZTolerance};
            const bool at_top{std::abs(move.z_to - top) < ZTolerance};
            if (half) {
                // A half bead keeps its height over the move.
                REQUIRE((at_low || at_top));
                REQUIRE(std::abs(move.z_from - move.z_to) < ZTolerance);
            }
            const bool rising{move.z_to > move.z_from + ZTolerance / 2. || (whole && !at_top)};
            if (half && at_low) {
                REQUIRE(phase == 0);
                lower += length;
            } else if (rising) {
                REQUIRE(whole);
                REQUIRE(phase <= 1);
                phase = 1;
                ramp += length;
            } else if (joining || (whole && thin && (phase == 3 || phase == 4))) {
                REQUIRE(at_top);
                phase = 4;
                hole += length;
            } else if (whole) {
                REQUIRE(at_top);
                REQUIRE((phase == 1 || phase == 2));
                phase = 2;
                full += length;
            } else {
                REQUIRE(phase >= 2);
                phase = phase >= 4 ? 5 : 3;
                upper += length;
            }
        }
        CHECK(ramp == Approx(3.).margin(0.3));
        CHECK(lower > 10.);
        CHECK(full > 10.);
        CHECK(upper > 10.);
        if (thin) {
            CHECK(phase == (hole_last ? 4 : 5));
            CHECK(hole > 10.);
        }
        first = end;
    }
    for (const auto &[z, of_height] : starts) {
        INFO("height " << z / 1000.);
        CHECK(of_height.size() == expected_per_layer);
        CHECK(found[z] == expected_per_layer);
    }
}

void check_half_height(const Sliced &sliced, const std::size_t routes_per_layer, const double height = 0.2)
{
    check_head_heights(sliced, height);
    check_half_height_routes(sliced, height, routes_per_layer);
    check_clear_of_material(sliced);
}

// Objects at chosen places: `places[i]` are those of the instances of meshes[i].
std::unique_ptr<Sliced> slice_placed(
    const DynamicPrintConfig &config, const std::vector<TriangleMesh> &meshes,
    const std::vector<std::vector<Vec2d>> &places, const std::function<void(Model &)> &change = {}
)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print(std::vector<TriangleMesh>{meshes}, sliced->print, sliced->model, sliced->config);
    for (std::size_t i = 0; i < places.size(); ++i) {
        ModelObject &object{*sliced->model.objects[i]};
        while (object.instances.size() < places[i].size())
            object.add_instance(*object.instances.front());
        for (std::size_t j = 0; j < places[i].size(); ++j) {
            Vec3d offset{object.instances[j]->get_offset()};
            offset.x() = places[i][j].x();
            offset.y() = places[i][j].y();
            object.instances[j]->set_offset(offset);
        }
        object.invalidate_bounding_box();
    }
    if (change)
        change(sliced->model);
    sliced->print.apply(sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

const Report &report_of(const Planned &planned, const Sliced &sliced, const std::size_t object = 0)
{
    return only_report(planned.planner, sliced.print.objects()[object]);
}

std::size_t layers_of(const Sliced &sliced, const std::size_t object = 0)
{
    return sliced.print.objects()[object]->layers().size();
}

// No move of the G-code is below the height of its layer.
bool never_low(const Sliced &sliced)
{
    for (const Move &move : extrusions_of(sliced.gcode))
        if (move.layer >= 1 && std::min(move.z_from, move.z_to) < move.layer_z - ZTolerance)
            return false;
    return true;
}

// The object is printed normally on every layer above the first, and `reason` says why.
void check_refused(const Sliced &sliced, const Reason reason, const std::size_t object = 0)
{
    const Planned planned{sliced.print};
    const Report &report{report_of(planned, sliced, object)};
    CHECK(report.routed_layers == 0);
    REQUIRE(report.normal.count(reason) == 1);
    CHECK(report.normal.at(reason).first == layers_of(sliced, object) - 1);
}

// Every layer above the first of every object is routed, and the G-code is safe.
void check_routed(const Sliced &sliced, const std::size_t routes_per_layer)
{
    const Planned planned{sliced.print};
    for (std::size_t i = 0; i < sliced.print.objects().size(); ++i) {
        INFO("object " << i);
        const Report &report{report_of(planned, sliced, i)};
        CHECK(report.normal.empty());
        REQUIRE(report.routed_layers == layers_of(sliced, i) - 1);
    }
    check_half_height(sliced, routes_per_layer);
}

// The route warnings of the print, as the export words them.
std::string warnings_of(const Sliced &sliced)
{
    const Planned planned{sliced.print};
    std::string result;
    for (const std::string &warning : route_warnings(sliced.print, planned.planner))
        result += warning + "\n";
    return result;
}

bool mentions(const std::string &text, const std::string &part) { return text.find(part) != std::string::npos; }

// STEP-38: the smallest gap the warning tells, negative where it says that they overlap.
double told_gap(const std::string &warning)
{
    for (const auto &[words, sign] : {std::pair<std::string, double>{"between the nozzle flat and it is ", 1.},
             std::pair<std::string, double>{"The nozzle flat overlaps it by ", -1.}})
        if (const std::size_t at{warning.find(words)}; at != std::string::npos)
            return sign * std::stod(warning.substr(at + words.size()));
    FAIL("no gap in: " << warning);
    return 0.;
}

// The same read from the G-code, for two parts on either side of y = `split`: the smallest distance of a lowered
// move of one from a bead of the other which stands higher than its nozzle, less half the flat and half the bead.
double gap_between_halves(const Sliced &sliced, const double split)
{
    const std::vector<Move> moves{extrusions_of(sliced.gcode)};
    double gap{std::numeric_limits<double>::infinity()};
    for (const Move &low : moves) {
        const double nozzle{std::min(low.z_from, low.z_to)};
        if (low.layer < 1 || nozzle > low.layer_z - ZTolerance)
            continue;
        for (const Move &other : moves) {
            if ((other.from.y() < split) == (low.from.y() < split) || other.layer != low.layer ||
                std::max(other.z_from, other.z_to) <= nozzle + ZTolerance ||
                (other.from - low.from).norm() > 5.)
                continue;
            const int steps{std::max(1, int(std::ceil((low.to - low.from).norm() / 0.01)))};
            for (int i = 0; i <= steps; ++i)
                gap = std::min(gap, distance_to_segment(low.from + (low.to - low.from) * (double(i) / steps),
                    other.from, other.to) - flat_of(sliced) / 2. - other.width / 2.);
        }
    }
    return gap;
}

// STEP-38: what stands too close for the lowered nozzle is warned about and nothing else. Every layer above
// the first is routed and the nozzle is lowered; the warning says `what` stands too close, on how many layers
// (`layers`, 0: not asked), and that the nozzle may brush it by at most half a layer.
void check_warned(const Sliced &sliced, const std::vector<std::string> &what, const std::size_t layers = 0,
    const std::size_t object = 0)
{
    const Planned planned{sliced.print};
    const Report &report{report_of(planned, sliced, object)};
    CHECK(report.normal.empty());
    CHECK(report.routed_layers == layers_of(sliced, object) - 1);
    CHECK_FALSE(never_low(sliced));
    check_half_a_layer(sliced);
    const std::string warning{warnings_of(sliced)};
    INFO(warning);
    CHECK(mentions(warning, "The route is kept although finished material is too close for the lowered nozzle on "));
    CHECK(mentions(warning, "The nozzle may brush it by at most half a layer."));
    CHECK(mentions(warning, "'Nozzle flat diameter'"));
    CHECK((mentions(warning, "The smallest gap between the nozzle flat and it is ") ||
        mentions(warning, "The nozzle flat overlaps it by ")));
    CHECK_FALSE(mentions(warning, "further from the wall"));
    CHECK_FALSE(mentions(warning, "printed normally"));
    // What is named as standing too close, apart from the advice behind it.
    const std::size_t begin{warning.find("too close for the lowered nozzle on ")};
    const std::size_t end{warning.find("The nozzle may brush it")};
    const std::string listed{begin < end && end != std::string::npos ? warning.substr(begin, end - begin) : ""};
    for (const std::string &part : what)
        CHECK(mentions(listed, part));
    if (layers > 0)
        CHECK(mentions(warning, "too close for the lowered nozzle on " + std::to_string(layers) + " layer(s)"));
}

TriangleMesh cylinder(const double radius = 10., const double height = 2.) { return make_cylinder(radius, height); }

// A cylinder with a wider disk on top, which needs support all around the wall below.
TriangleMesh mushroom()
{
    TriangleMesh mesh{make_cylinder(10., 2.)};
    TriangleMesh cap{make_cylinder(13., 0.6)};
    cap.translate(0.f, 0.f, 2.f);
    mesh.merge(cap);
    return mesh;
}

Items two_extruders(const Items &more)
{
    return with({{"nozzle_diameter", "0.4,0.4"}, {"extruder_offset", "0x0,0x0"}, {"filament_diameter", "1.75,1.75"},
        {"temperature", "200,200"}, {"first_layer_temperature", "200,200"}}, more);
}

// Two cylinders, the second one with extruder 2, and a wipe tower whose near edge is `gap` mm behind the
// first one, where its seam is.
std::unique_ptr<Sliced> with_wipe_tower(const double gap, const std::string &route)
{
    return slice_placed(
        half_height_with(two_extruders({{"continuous_route", route}, {"wipe_tower", "1"},
            {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}, {"seam_position", "rear"}})),
        {cylinder(), cylinder()}, {{{100., 100.}}, {{60., 70.}}}, [gap](Model &model) {
            model.objects.back()->config.set("extruder", 2);
            model.wipe_tower().position = Vec2d{70., 110. + gap};
            model.wipe_tower().rotation = 0.;
        });
}

} // namespace

TEST_CASE("Routes G-code: Half height on a cylinder", "[Routes][Gcode][HalfHeight]")
{
    for (const std::string route : {"half_height", "half_height_half_loops"})
        for (const std::string generator : {"classic", "arachne"})
            for (const std::string perimeters : {"3", "4"}) {
                INFO(route << ", " << generator << ", " << perimeters << " perimeters");
                const auto sliced{slice(half_height_with({{"continuous_route", route},
                    {"perimeter_generator", generator}, {"perimeters", perimeters}}), 10., 2)};
                check_routed(*sliced, 2);
            }
}

TEST_CASE("Routes G-code: Half height starts and ends on the innermost perimeter", "[Routes][Gcode][HalfHeight]")
{
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string perimeters : {"3", "4"}) {
            INFO(generator << ", " << perimeters << " perimeters");
            const auto sliced{slice(half_height_with({{"perimeter_generator", generator},
                {"perimeters", perimeters}}))};
            const Planned planned{sliced->print};
            const Vec2d centre{centres_of(sliced->print).front()};
            const std::vector<Move> moves{extrusions_of(sliced->gcode)};
            std::size_t routes{0};
            for (std::size_t first = 0; first < moves.size();) {
                std::size_t end{first + 1};
                while (end < moves.size() && moves[end].run == moves[first].run)
                    ++end;
                const Move &start{moves[first]};
                if (start.layer >= 1 && start.z_from < start.layer_z - ZTolerance) {
                    INFO("layer " << start.layer);
                    ++routes;
                    const Route *route{route_of(sliced->print, planned.planner, start.layer)};
                    REQUIRE(route != nullptr);
                    const double innermost{unscaled(route->members.front()->as_polyline().points.front()).norm()};
                    const double next{unscaled(route->members[1]->as_polyline().points.front()).norm()};
                    const double spacing{next - innermost};
                    REQUIRE(spacing > 0.3);
                    // The narrowed beads of the two ends lie on the innermost loop, on its side towards the infill.
                    for (const Vec2d &point : {start.from, start.to, moves[end - 1].from, moves[end - 1].to}) {
                        const double radius{(point - centre).norm()};
                        CHECK(radius >= innermost - spacing / 2. - 0.02);
                        CHECK(radius <= innermost + 0.02);
                    }
                }
                first = end;
            }
            CHECK(routes == layers_of(*sliced) - 1);
        }
}

TEST_CASE("Routes G-code: Half height with gap fill just inside the innermost perimeter",
    "[Routes][Gcode][HalfHeight]")
{
    // A bar of three loops: the fourth does not fit, and gap fill takes its place between the two long sides
    // of the innermost one.
    const TriangleMesh mesh{make_cube(30., 2.7, 2.)};
    for (const std::string route : {"half_height", "half_height_half_loops"}) {
        INFO(route);
        const Items bar{{"continuous_route", route}, {"perimeters", "4"}, {"perimeter_generator", "classic"},
            {"seam_position", "rear"}, {"internal_seam_offset", "25%"}, {"gap_fill_speed", "20"}};
        const auto with_gap_fill{slice_mesh(half_height_with(with(bar, {{"gap_fill_enabled", "1"}})), mesh)};
        REQUIRE(with_gap_fill->gcode.find(";TYPE:Gap fill") != std::string::npos);
        check_warned(*with_gap_fill, {"gap fill"});

        const auto without{slice_mesh(half_height_with(with(bar, {{"gap_fill_enabled", "0"}})), mesh)};
        const Planned planned{without->print};
        check_routed(*without, 1);
        const Route *route_on_bar{route_of(without->print, planned.planner, 1)};
        REQUIRE(route_on_bar != nullptr);
        CHECK(route_on_bar->members.size() == 3);
    }
}

TEST_CASE("Routes G-code: Half height with other layer heights and filters", "[Routes][Gcode][HalfHeight]")
{
    SECTION("0.15 mm layers") {
        const auto sliced{slice(half_height_with({{"layer_height", "0.15"}}))};
        const Planned planned{sliced->print};
        CHECK(report_of(planned, *sliced).routed_layers == layers_of(*sliced) - 1);
        check_half_height(*sliced, 1, 0.15);
    }
    SECTION("travel settings") {
        for (const bool ramping_lift : {false, true})
            for (const bool wipe : {false, true}) {
                INFO("ramped lift " << ramping_lift << ", wipe " << wipe);
                check_routed(*slice(half_height_with(travel_items(ramping_lift, ramping_lift != wipe, wipe)), 10., 2), 2);
            }
    }
    SECTION("firmware retraction with a lift") {
        check_routed(*slice(half_height_with({{"use_firmware_retraction", "1"}, {"retract_lift", "0.2"}})), 1);
    }
    SECTION("a Z offset moves the whole print") {
        const auto at_zero{slice(half_height_with({}))};
        const auto shifted{slice(half_height_with({{"z_offset", "0.1"}}))};
        const std::vector<Move> expected{extrusions_of(at_zero->gcode)};
        const std::vector<Move> moves{extrusions_of(shifted->gcode)};
        REQUIRE(moves.size() == expected.size());
        std::size_t wrong{0};
        for (std::size_t i = 0; i < moves.size(); ++i)
            wrong += std::abs(moves[i].z_from - expected[i].z_from - 0.1) > ZTolerance ||
                std::abs(moves[i].z_to - expected[i].z_to - 0.1) > ZTolerance;
        CHECK(wrong == 0);
    }
    SECTION("cooling slowdown") {
        check_routed(*slice(half_height_with({{"cooling", "1"}, {"slowdown_below_layer_time", "60"},
            {"fan_below_layer_time", "60"}, {"min_print_speed", "5"}})), 1);
    }
    SECTION("pressure equalizer") {
        check_routed(*slice(half_height_with({{"max_volumetric_extrusion_rate_slope_positive", "1.8"},
            {"max_volumetric_extrusion_rate_slope_negative", "1.8"}, {"use_relative_e_distances", "1"},
            {"layer_gcode", "G92 E0"}})), 1);
    }
    SECTION("arc fitting") {
        check_routed(*slice(half_height_with({{"arc_fitting", "emit_center"}})), 1);
    }
}

TEST_CASE("Routes G-code: Half height with skirt, brim, support and wipe tower far enough", "[Routes][Gcode][HalfHeight]")
{
    const std::string route = GENERATE(as<std::string>{}, "half_height", "half_height_half_loops");
    INFO(route);
    const auto configured = [&route](const Items &items) {
        return half_height_with(with({{"continuous_route", route}}, items));
    };
    SECTION("skirt and brim") {
        const auto sliced{slice(configured({{"skirts", "2"}, {"skirt_distance", "6"}, {"skirt_height", "100"},
            {"brim_width", "3"}}), 10., 2)};
        REQUIRE(sliced->gcode.find(";TYPE:Skirt/Brim") != std::string::npos);
        check_routed(*sliced, 2);
    }
    SECTION("a skirt lower than the lowered nozzle") {
        check_routed(*slice(configured({{"skirts", "1"}, {"skirt_distance", "0.5"}, {"skirt_height", "1"}})), 1);
    }
    SECTION("wipe tower") {
        const auto sliced{with_wipe_tower(15., route)};
        REQUIRE(sliced->gcode.find(";TYPE:Wipe tower") != std::string::npos);
        check_routed(*sliced, 2);
    }
    SECTION("a wipe tower enabled which is not printed") {
        const auto sliced{slice(configured(two_extruders({{"wipe_tower", "1"},
            {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}})))};
        REQUIRE(sliced->gcode.find(";TYPE:Wipe tower") == std::string::npos);
        check_routed(*sliced, 1);
    }
    SECTION("instances 3 mm apart") {
        check_routed(*slice_placed(configured({{"seam_position", "rear"}}), {cylinder()},
            {{{100., 80.}, {100., 103.}}}), 2);
    }
    SECTION("sequential printing") {
        const auto sliced{slice_placed(configured({{"complete_objects", "1"}}), {cylinder(), cylinder()},
            {{{60., 60.}}, {{140., 140.}}})};
        const Planned planned{sliced->print};
        for (std::size_t i = 0; i < 2; ++i) {
            INFO("object " << i);
            CHECK(report_of(planned, *sliced, i).normal.empty());
            CHECK(report_of(planned, *sliced, i).routed_layers == layers_of(*sliced, i) - 1);
        }
        // One object after the other: each height comes twice, with one route each.
        check_half_height(*sliced, 2);
    }
}

TEST_CASE("Routes G-code: Half height beside finished material", "[Routes][Gcode][HalfHeight]")
{
    const std::string route = GENERATE(as<std::string>{}, "half_height", "half_height_half_loops");
    INFO(route);
    const auto configured = [&route](const Items &items) {
        return half_height_with(with({{"continuous_route", route}}, items));
    };
    // The seam, where the nozzle is low on the external, is at the back (+Y).
    const Items rear{{"seam_position", "rear"}};
    SECTION("two instances 0.8 mm apart, centre line to centre line") {
        // External centre lines at radius 9.775: 0.8 mm between those of the two walls.
        const auto sliced{slice_placed(configured(rear), {cylinder()}, {{{100., 80.}, {100., 100.35}}})};
        check_warned(*sliced, {"another object or copy"}, layers_of(*sliced) - 1);
        // The gap told is that of the G-code.
        CHECK(told_gap(warnings_of(*sliced)) == Approx(gap_between_halves(*sliced, 90.175)).margin(0.012));
    }
    SECTION("one object after the other: the finished neighbour stands higher than half a layer") {
        // The second one is in front: its ramp, at the back, passes beside the first, which is 2 mm high.
        const auto sliced{slice_placed(configured(with(rear, {{"complete_objects", "1"}})),
            {cylinder(), cylinder()}, {{{100., 100.35}}, {{100., 80.}}})};
        const std::string warning{warnings_of(*sliced)};
        INFO(warning);
        CHECK(mentions(warning, "another object or copy"));
        CHECK_FALSE(mentions(warning, "half a layer"));
        // The height told is that of the G-code: the first route is at 0.4 mm.
        const double height{height_beside_lowered(*sliced)};
        CHECK(height > 1.6 - ZTolerance);
        const std::string words{" It stands up to "};
        const std::size_t at{warning.find(words)};
        REQUIRE(at != std::string::npos);
        CHECK(std::stod(warning.substr(at + words.size())) == Approx(height).margin(0.012));
        CHECK(mentions(warning, " mm higher than the nozzle. The gap is reckoned from 'Nozzle flat diameter'."));
    }
    SECTION("one object after the other, joined at the infill start: no lowered move more") {
        const Items alone{with(rear, {{"complete_objects", "1"}, {"fill_density", "20%"},
            {"solid_infill_below_area", "0"}, {"fill_pattern", "rectilinear"}})};
        const auto sliced{[&](const bool join) {
            return slice_placed(configured(with(alone, {{"continuous_route_join_at_infill", join ? "1" : "0"}})),
                {cylinder(), cylinder()}, {{{100., 100.35}}, {{100., 80.}}});
        }};
        const auto off{sliced(false)}, on{sliced(true)};
        const Planned without{off->print}, with_join{on->print};
        for (std::size_t i = 0; i < 2; ++i) {
            INFO("object " << i);
            const Report &plain{report_of(without, *off, i)}, &joined{report_of(with_join, *on, i)};
            if (route == "half_height")
                CHECK(joined.join_short > 0);
            CHECK(joined.too_close_layers <= plain.too_close_layers);
        }
        CHECK(height_beside_lowered(*on) <= height_beside_lowered(*off) + ZTolerance);
    }
    SECTION("two objects, the other one normal and with thinner layers") {
        const auto sliced{slice_placed(configured(rear), {cylinder(), cylinder()},
            {{{100., 80.}}, {{100., 100.35}}}, [](Model &model) {
                model.objects.back()->config.set_deserialize_strict("continuous_route", "off");
                model.objects.back()->config.set_deserialize_strict("layer_height", "0.15");
            })};
        // A layer of the other one stands above the nozzle, half a layer down, on some layers only.
        std::size_t beside{0};
        const auto &layers{sliced->print.objects()[0]->layers()};
        for (std::size_t i = 1; i < layers.size(); ++i)
            beside += std::any_of(sliced->print.objects()[1]->layers().begin(),
                sliced->print.objects()[1]->layers().end(), [&](const Layer *other) {
                    return other->print_z > layers[i]->print_z - layers[i]->height / 2. + EPSILON &&
                        other->print_z < layers[i]->print_z + EPSILON;
                });
        REQUIRE(beside > 3);
        REQUIRE(beside < layers.size() - 1);
        check_warned(*sliced, {"another object or copy"}, beside);
    }
    SECTION("support touching the wall") {
        const Items support{{"support_material", "1"}, {"support_material_spacing", "0.5"},
            {"support_material_xy_spacing", "0.15"}, {"raft_layers", "0"},
            {"support_material_contact_distance", "0"}};
        const auto sliced{slice_mesh(configured(with(rear, support)), mushroom())};
        REQUIRE(sliced->gcode.find(";TYPE:Support material") != std::string::npos);
        // The support stands above the nozzle where one of its layers lies in the upper half of the layer.
        std::size_t beside{0};
        const PrintObject *object{sliced->print.objects().front()};
        for (std::size_t i = 1; i < object->layers().size() && object->layers()[i]->print_z < 2.01; ++i)
            beside += std::any_of(object->support_layers().begin(), object->support_layers().end(),
                [layer = object->layers()[i]](const SupportLayer *support) {
                    return support->print_z > layer->print_z - layer->height / 2. + EPSILON &&
                        support->print_z < layer->print_z + EPSILON;
                });
        REQUIRE(beside >= 5);
        // The first layer of the cap hangs over and is printed normally; nothing else is.
        const Planned planned{sliced->print};
        const Report &report{report_of(planned, *sliced)};
        CHECK(report.normal.size() == report.normal.count(Reason::Overhang));
        const std::string warning{warnings_of(*sliced)};
        INFO(warning);
        CHECK(mentions(warning, "too close for the lowered nozzle on " + std::to_string(beside) +
            " layer(s), first at height 0.8 mm: support. The nozzle flat overlaps it by "));
        CHECK(mentions(warning, " The nozzle may brush it by at most half a layer."));
        check_head_heights(*sliced);
        check_half_a_layer(*sliced);

        const auto away{slice_mesh(configured(with(rear, with(support,
            {{"support_material_xy_spacing", "2"}}))), mushroom())};
        REQUIRE(away->gcode.find(";TYPE:Support material") != std::string::npos);
        const Planned far_planned{away->print};
        CHECK(report_of(far_planned, *away).routed_layers >= 8);
        CHECK_FALSE(mentions(warnings_of(*away), "too close"));
        check_head_heights(*away);
        check_clear_of_material(*away);
    }
    // Its distance is that between the two edges: 0.2 mm leaves 0.64 mm between the centre lines.
    SECTION("a skirt close to the wall") {
        const auto sliced{slice(configured(with(rear,
            {{"skirts", "1"}, {"skirt_distance", "0.2"}, {"skirt_height", "100"}})))};
        check_warned(*sliced, {"the skirt"}, layers_of(*sliced) - 1);
    }
    SECTION("gap fill beside a routed loop") {
        // Two loops in a bar leave a gap in the middle, between the two sides of the inner loop.
        const Items bar{{"perimeters", "3"}, {"perimeter_generator", "classic"}, {"seam_position", "rear"},
            {"internal_seam_offset", "25%"}};
        const TriangleMesh mesh{make_cube(30., 2., 2.)};
        const auto with_gap_fill{slice_mesh(configured(with(bar, {{"gap_fill_enabled", "1"},
            {"gap_fill_speed", "20"}})), mesh)};
        REQUIRE(with_gap_fill->gcode.find(";TYPE:Gap fill") != std::string::npos);
        check_warned(*with_gap_fill, {"gap fill"});

        const auto without{slice_mesh(configured(with(bar, {{"gap_fill_enabled", "0"}})), mesh)};
        check_routed(*without, 1);
    }
    SECTION("a wipe tower close by") {
        const auto sliced{with_wipe_tower(0.15, route)};
        const std::string warning{warnings_of(*sliced)};
        INFO(warning);
        const Planned planned{sliced->print};
        const Report &report{report_of(planned, *sliced)};
        CHECK(report.normal.empty());
        CHECK(report.routed_layers == layers_of(*sliced) - 1);
        CHECK(mentions(warning, ": the wipe tower"));
    }
    // With a path each, the second would run low beside the finished first: one wall gives up its path, and
    // nothing is left to warn of but that.
    SECTION("the walls of a ring which touch each other") {
        const auto sliced{slice_mesh(configured({{"perimeters", "2"}, {"perimeter_generator", "classic"}}),
            wall_of_two_contours())};
        const Planned planned{sliced->print};
        const Report &report{report_of(planned, *sliced)};
        CHECK(report.touching_layers == layers_of(*sliced) - 1);
        CHECK(report.too_close_layers == 0);
        CHECK_FALSE(never_low(*sliced));
        check_clear_of_material(*sliced, true);
        const std::string warning{warnings_of(*sliced)};
        INFO(warning);
        CHECK(mentions(warning, "Two walls come so close on "));
        CHECK_FALSE(mentions(warning, "too close for the lowered nozzle"));
    }
}

TEST_CASE("Routes G-code: what Half height refuses", "[Routes][Gcode][HalfHeight]")
{
    SECTION("infill before perimeters") {
        const auto sliced{slice(half_height_with({{"infill_first", "1"}, {"fill_density", "15%"}}))};
        check_refused(*sliced, Reason::InfillFirst);
        CHECK(never_low(*sliced));
    }
    SECTION("infill on another extruder") {
        const auto sliced{slice(half_height_with(two_extruders({{"fill_density", "15%"}, {"infill_extruder", "2"}})))};
        const Planned planned{sliced->print};
        CHECK(report_of(planned, *sliced).routed_layers == 0);
        CHECK(report_of(planned, *sliced).normal.count(Reason::InfillFirst) == 1);
        CHECK(never_low(*sliced));
    }
    SECTION("infill on the same extruder, after the perimeters") {
        const auto sliced{slice(half_height_with({{"fill_density", "15%"}}))};
        const Planned planned{sliced->print};
        CHECK(report_of(planned, *sliced).normal.empty());
        CHECK(report_of(planned, *sliced).routed_layers == layers_of(*sliced) - 1);
        check_head_heights(*sliced);
    }
    SECTION("half a layer below the minimum layer height") {
        const auto sliced{slice(half_height_with({{"layer_height", "0.1"}, {"min_layer_height", "0.07"}}))};
        check_refused(*sliced, Reason::HalfTooThin);
        CHECK(never_low(*sliced));
    }
    SECTION("a two-pass bridge at the same height") {
        // A tube with a lid: the first layer of the lid is a bridge.
        TriangleMesh lidded{ring_mesh(10., 8., 1.)};
        TriangleMesh lid{make_cylinder(10., 0.4)};
        lid.translate(0.f, 0.f, 1.f);
        lidded.merge(lid);
        const auto sliced{slice_placed(half_height_with({{"two_pass_bridge_scope", "bridge_infill_only"},
            {"bottom_solid_layers", "2"}}), {cylinder(), lidded}, {{{60., 60.}}, {{140., 140.}}})};
        const Planned planned{sliced->print};
        const Report &report{report_of(planned, *sliced, 0)};
        REQUIRE(report.normal.count(Reason::TwoPassBridge) == 1);
        CHECK(report.normal.at(Reason::TwoPassBridge).first == 1);
        CHECK(report.normal.at(Reason::TwoPassBridge).second == Approx(1.2));
    }
    SECTION("two loops: kept and counted, in Strict too") {
        const auto kept{slice(half_height_with({{"perimeters", "2"}}))};
        const Planned planned{kept->print};
        CHECK(report_of(planned, *kept).routed_layers == layers_of(*kept) - 1);
        CHECK(report_of(planned, *kept).lined_up_layers == layers_of(*kept) - 1);
        check_routed(*kept, 1);

        const auto strict{slice(half_height_with({{"perimeters", "2"}, {"continuous_route_protection", "strict"}}))};
        const Planned other{strict->print};
        CHECK(report_of(other, *strict).strict_unmet_layers == layers_of(*strict) - 1);
        check_routed(*strict, 1);
    }
}

TEST_CASE("Routes G-code: the Z jerk limits the speed of the ramp of a Half height route", "[Routes][Gcode][HalfHeight]")
{
    // The acceleration is high enough that no bend limits anything.
    const Items fast{with(all_at_100, {{"default_acceleration", "20000"}, {"continuous_route_ramp_length", "2"}})};
    for (const std::string jerk : {"0.4", "1"}) {
        INFO("Z jerk " << jerk);
        const auto sliced{slice(half_height_with(with(fast, {{"machine_max_jerk_z", jerk}})))};
        const Planned planned{sliced->print};
        std::size_t climbing{0}, level{0};
        for (const Move &move : extrusions_of(sliced->gcode)) {
            if (move.layer < 1)
                continue;
            const Route *route{route_of(sliced->print, planned.planner, std::size_t(move.layer))};
            REQUIRE(route != nullptr);
            // Half a layer of 0.2 mm over 2 mm, or a little steeper where the first segment is longer.
            REQUIRE(route->steepest_rise >= 0.049);
            const double allowed{60. * std::stod(jerk) / route->steepest_rise};
            REQUIRE(allowed < 6000.);
            INFO("layer " << move.layer << ", z " << move.z_from << " to " << move.z_to);
            if (move.z_to > move.z_from + ZTolerance) {
                ++climbing;
                REQUIRE(move.f == Approx(allowed).margin(0.01));
                // As the G-code has it: no move climbs faster than the jerk allows.
                CHECK((move.z_to - move.z_from) / (move.to - move.from).norm() * move.f / 60. <=
                    std::stod(jerk) * 1.03);
            } else {
                ++level;
                REQUIRE(move.f == Approx(6000.));
            }
        }
        CHECK(climbing >= 2 * (layers_of(*sliced) - 1));
        CHECK(level > 10 * climbing);
    }
}

namespace {

// The radius (mm) of the tightest bend of a path, read off its vertices: at each, the circle through it and
// the first vertices at least `reach` mm before and after it along the path. Only bends whose middle is
// within the first `length` mm of the path are taken.
double tightest_radius_of(const std::vector<Vec2d> &points, const double length, const double reach)
{
    std::vector<double> arc{0.};
    for (std::size_t i = 1; i < points.size(); ++i)
        arc.push_back(arc.back() + (points[i] - points[i - 1]).norm());
    double radius{std::numeric_limits<double>::infinity()};
    for (std::size_t i = 1; i + 1 < points.size() && arc[i] <= length; ++i) {
        std::size_t before{i - 1}, after{i + 1};
        while (before > 0 && arc[i] - arc[before] < reach)
            --before;
        while (after + 1 < points.size() && arc[after] - arc[i] < reach)
            ++after;
        const Vec2d a{points[i] - points[before]}, b{points[after] - points[i]}, c{points[after] - points[before]};
        const double twice_area{std::abs(a.x() * b.y() - a.y() * b.x())};
        if (twice_area > 0.)
            radius = std::min(radius, a.norm() * b.norm() * c.norm() / (2. * twice_area));
    }
    return radius;
}

} // namespace

TEST_CASE("Routes G-code: the narrowed beads at the two ends of a route are no faster than their bend allows",
    "[Routes][Gcode][HalfHeight]")
{
    constexpr double acceleration{1500.};
    for (const std::string route : {"half_height", "half_height_half_loops", "one_crossing"})
        for (const double link : {2., 5.}) {
            // A fine resolution: the facets of the circle would else read as bends of their own.
            const auto sliced{slice(half_height_with(with(all_at_100, {{"continuous_route", route},
                {"continuous_route_link_length", std::to_string(link)}, {"gcode_resolution", "0.001"}})))};
            const std::vector<GcodeLine> lines{parse(sliced->gcode)};
            const Vec2d centre{centres_of(sliced->print).front()};
            const std::size_t layers{sliced->print.objects().front()->layers().size()};
            for (std::size_t layer = 1; layer < layers; ++layer) {
                const std::vector<std::size_t> moves{
                    extrusions_in(lines, wall_ranges(lines, int(layer), {centre}).front())};
                REQUIRE(moves.size() > 100);
                double slowest{6000.}, widest{0.};
                for (const std::size_t i : moves) {
                    slowest = std::min(slowest, lines[i].f);
                    if (length_of(lines, i) > 0.1)
                        widest = std::max(widest, lines[i].e / length_of(lines, i));
                }
                for (const bool at_start : {true, false}) {
                    INFO(route << ", link " << link << " mm, layer " << layer << (at_start ? ", start" : ", end"));
                    // The wall from this end on.
                    std::vector<std::size_t> from_end{moves};
                    if (!at_start)
                        std::reverse(from_end.begin(), from_end.end());
                    const auto point = [&lines](const std::size_t i) { return Vec2d{lines[i].x, lines[i].y}; };
                    std::vector<Vec2d> points{point(at_start ? from_end.front() - 1 : from_end.front())};
                    for (const std::size_t i : from_end)
                        points.push_back(point(at_start ? i : i - 1));
                    // This is a narrowed bead: it has next to no plastic at its tip.
                    const std::size_t tip{from_end.front()};
                    REQUIRE(lines[tip].e / length_of(lines, tip) < 0.1 * widest);

                    const double radius{tightest_radius_of(points, link, 0.12 * link)};
                    const double allowed{60. * std::sqrt(acceleration * radius)};
                    // The bend is what limits it, not the speed of the route.
                    REQUIRE(allowed < 0.9 * 6000.);
                    // The moves of the bead, which is one link long; the last one of them may reach past it.
                    double done{0.};
                    for (const std::size_t i : from_end) {
                        done += length_of(lines, i);
                        if (done > 0.9 * link)
                            break;
                        INFO("F" << lines[i].f << ", radius " << radius << " mm allows F" << allowed);
                        // The radius read off points rounded to 0.001 mm is good to some 15 percent.
                        REQUIRE(lines[i].f <= 1.08 * allowed);
                        // Not slower than its own curve asks, which bends about half as much as a link: the
                        // links, or the ramp, are slower.
                        REQUIRE(lines[i].f >= 0.75 * allowed);
                        REQUIRE(lines[i].f > 1.1 * slowest);
                    }
                }
            }
        }
}

TEST_CASE("Routes G-code: no wait and no colour change while the nozzle is lowered", "[Routes][Gcode][HalfHeight]")
{
    for (const bool ramping_lift : {false, true}) {
        INFO("ramped lift " << ramping_lift);
        Items items{travel_items(ramping_lift, false, false)};
        items.emplace_back("temperature_wait_for_region_change", "1");
        items.emplace_back("fill_density", "15%");
        items.emplace_back("infill_temperature_offset", "15");
        // It parks the head and does not take it back.
        items.emplace_back("color_change_gcode", "G1 Z20 F600\nG1 X10 Y10 F6000\nM600 ; change colour");
        const auto sliced{slice_placed(half_height_with(items), {cylinder()}, {{{100., 100.}}}, [](Model &model) {
            model.custom_gcode_per_print_z().gcodes.push_back({0.6, CustomGCode::ColorChange, 1, "#FF0000", ""});
        })};
        check_head_heights(*sliced);
        double layer_z{0.};
        std::size_t waits{0}, changes{0};
        for (const GcodeLine &line : parse(sliced->gcode)) {
            if (line.text.rfind(";Z:", 0) == 0)
                layer_z = std::stod(line.text.substr(3));
            const bool wait{line.text.rfind("M109", 0) == 0};
            const bool change{line.text.rfind("M600", 0) == 0};
            if (line.layer < 1 || !(wait || change))
                continue;
            INFO("layer " << line.layer << ": " << line.text << " at z " << line.z << " of " << layer_z);
            CHECK(line.z >= layer_z - ZTolerance);
            waits += wait;
            changes += change;
        }
        CHECK(waits >= layers_of(*sliced) - 1);
        CHECK(changes == 1);
    }
}

TEST_CASE("Routes G-code: Half height on thin walls", "[Routes][Gcode][HalfHeight]")
{
    const std::string route = GENERATE(as<std::string>{}, "half_height", "half_height_half_loops");
    INFO(route);
    const auto configured = [&route](const Items &items) {
        return half_height_with(with({{"continuous_route", route}}, items));
    };
    const Items rear{{"seam_position", "rear"}};
    const bool hole_last{route == "half_height"};
    // Every layer above the first is one route, and STEP-24's checks hold.
    const auto check_thin = [hole_last](const Sliced &sliced) {
        const Planned planned{sliced.print};
        const Report &report{report_of(planned, sliced)};
        CHECK(report.normal.empty());
        REQUIRE(report.routed_layers == layers_of(sliced) - 1);
        check_head_heights(sliced);
        check_half_height_routes(sliced, 0.2, 1, true, hole_last);
        check_clear_of_material(sliced);
    };
    SECTION("1.3 mm, one internal, also in Strict") {
        for (const std::string protection : {"no_opening", "strict"})
            for (const std::string clockwise : {"0", "1"}) {
                INFO(protection << ", clockwise " << clockwise);
                check_thin(*slice_mesh(configured(with(rear, {{"perimeter_generator", "arachne"},
                    {"continuous_route_protection", protection}, {"prefer_clockwise_movements", clockwise}})),
                    ring_mesh(10., 8.7)));
            }
    }
    SECTION("1.7 mm, two internals") {
        for (const std::string generator : {"classic", "arachne"}) {
            INFO(generator);
            const Items items{with(rear, {{"perimeter_generator", generator}, {"gap_fill_enabled", "0"}})};
            // Whole walls do not follow the holes setting (STEP-37).
            if (route == "half_height")
                check_thin(*slice_mesh(configured(with(items, {{"internal_seam_offset_holes", "opposite"}})),
                    ring_mesh(10., 8.3)));
            check_thin(*slice_mesh(configured(items), ring_mesh(10., 8.3)));
        }
    }
    SECTION("travel settings, two islands, the route after the other") {
        for (const bool ramping_lift : {false, true}) {
            INFO("ramped lift " << ramping_lift);
            const auto sliced{slice_placed(configured(with(travel_items(ramping_lift, true, true),
                {{"perimeter_generator", "arachne"}, {"seam_position", "rear"}})), {ring_mesh(10., 8.7)},
                {{{100., 100.}, {130., 100.}}})};
            check_head_heights(*sliced);
            check_half_height_routes(*sliced, 0.2, 2, true, hole_last);
            check_clear_of_material(*sliced);
        }
    }
    SECTION("what keeps the nozzle up") {
        const Items arachne{with(rear, {{"perimeter_generator", "arachne"}})};
        // 0.8 mm between the centre lines of the two walls.
        const auto beside{slice_placed(configured(arachne), {ring_mesh(10., 8.7)},
            {{{100., 80.}, {100., 100.35}}})};
        check_warned(*beside, {"another object or copy"});
        const auto skirt{slice_mesh(configured(with(arachne,
            {{"skirts", "1"}, {"skirt_distance", "0.2"}, {"skirt_height", "100"}})), ring_mesh(10., 8.7))};
        check_warned(*skirt, {"the skirt"});
        const auto same{slice_mesh(configured(with(arachne, {{"internal_seam_offset_holes", "same"}})),
            ring_mesh(10., 8.7))};
        // Half height places no join by this setting; the other order needs room for the hole's two links.
        if (hole_last) {
            check_thin(*same);
        } else {
            check_refused(*same, Reason::NoRoom);
            CHECK(never_low(*same));
        }
        const auto two{slice_mesh(configured(arachne), ring_mesh(10., 9.1))};
        check_refused(*two, Reason::TwoExternalsOnly);
        CHECK(never_low(*two));
    }
}

// Without an offset. Half height joins the hole's external at the outer seam whatever the holes setting
// says, and warns where that asks for another place (STEP-37): no thin wall is refused for it.
TEST_CASE("Routes G-code: Half height without an internal seam offset", "[Routes][Gcode][HalfHeight]")
{
    const Items zero{{"internal_seam_offset", "0"}, {"seam_position", "rear"}};
    SECTION("a cylinder") {
        check_routed(*slice(half_height_with(zero)), 1);
    }
    SECTION("thin walls, one internal and two") {
        for (const auto &[inner, generator] : {std::pair{8.7, "arachne"}, std::pair{8.3, "classic"},
                 std::pair{8.3, "arachne"}}) {
            INFO(generator << ", inner radius " << inner);
            const Items items{with(zero, {{"perimeter_generator", generator}, {"gap_fill_enabled", "0"}})};
            for (const std::string holes : {"alternate", "same", "opposite"}) {
                INFO(holes);
                const auto sliced{slice_mesh(half_height_with(with(items, {{"internal_seam_offset_holes", holes}})),
                    ring_mesh(10., inner))};
                const Planned planned{sliced->print};
                const Report &report{report_of(planned, *sliced)};
                CHECK(report.normal.empty());
                REQUIRE(report.routed_layers == layers_of(*sliced) - 1);
                CHECK(report.hole_join_layers == (holes == "opposite" ? report.routed_layers : 0));
                check_head_heights(*sliced);
                check_half_height_routes(*sliced, 0.2, 1, true, true);
                check_clear_of_material(*sliced);
                const auto state{sliced->print.step_state_with_warnings(psGCodeExport)};
                const bool told{std::any_of(state.warnings.begin(), state.warnings.end(),
                    [](const PrintStateBase::Warning &warning) {
                        return warning.current &&
                            warning.message.find("the hole's join is at the outer seam") != std::string::npos;
                    })};
                CHECK(told == (holes == "opposite"));
            }
        }
    }
}

namespace {

// How often the routes of `moves`, one run each, cross themselves at one height of the nozzle round `centre`.
std::size_t crossings_of(
    const std::vector<Move> &moves, const Vec2d &centre, double (*radius)(const Vec2d &) = RouteTest::round_radius)
{
    std::size_t result{0};
    std::vector<std::pair<Vec2d, double>> path;
    for (std::size_t i = 0; i < moves.size(); ++i) {
        if (path.empty())
            path.emplace_back(moves[i].from - centre, moves[i].z_from);
        path.emplace_back(moves[i].to - centre, moves[i].z_to);
        if (i + 1 == moves.size() || moves[i + 1].run != moves[i].run) {
            // A route starts below the height of its layer; other walls have one pass each.
            if (path.front().second < moves[i].layer_z - ZTolerance)
                result += crossings_at_one_height(path, 0.03, radius);
            path.clear();
        }
    }
    return result;
}

// The plastic which the upper level of one route lays on the hole's line, in 120 sectors round `centre`, in
// full beads of that line. `hole` and `internal`: the radii of the hole's line and of the internal beside it,
// `full` and `internal_full`: their mm3 per mm. Of what a link lays between the two, the share that is the
// internal's half bead there is taken off.
std::vector<double> plastic_of_hole_line(const std::vector<Move> &moves, const Vec2d &centre, const double hole,
    const double internal, const double full, const double internal_full)
{
    constexpr int sectors{120};
    constexpr double sector{2. * PI / sectors};
    std::vector<double> result(sectors, 0.);
    for (const Move &move : moves) {
        const Vec2d a{move.from - centre}, b{move.to - centre};
        const double radius{(a + b).norm() / 2.};
        if (radius > internal - 0.02 || std::abs(move.z_to - move.layer_z) > ZTolerance)
            continue;
        const double on_internal{std::clamp((radius - hole) / (internal - hole), 0., 1.)};
        const double volume{move.e * PI * 0.25 * 1.75 * 1.75 -
            on_internal * 0.5 * internal_full * (move.to - move.from).norm()};
        const double from{std::atan2(a.y(), a.x())};
        const double turn{std::atan2(cross2(a, b), a.dot(b))};
        const double low{std::min(from, from + turn)}, high{std::max(from, from + turn)};
        for (int i = int(std::floor(low / sector)); i * sector < high; ++i) {
            const double part{std::min(high, (i + 1) * sector) - std::max(low, i * sector)};
            result[((i % sectors) + sectors) % sectors] += volume * part / (high - low) / (full * hole * sector);
        }
    }
    return result;
}

} // namespace

// STEP-37, on the G-code of the owner's kind of wall: a wide internal between two externals, no offset.
TEST_CASE("Routes G-code: Half height prints the hole's line of a thin wall last, and no two links cross",
    "[Routes][Gcode][HalfHeight]")
{
    for (const auto &[inner, internals] : {std::pair{8.7, 1u}, std::pair{8.3, 2u}}) {
        INFO("internals " << internals);
        const auto sliced{slice_mesh(half_height_with({{"internal_seam_offset", "0"},
            {"internal_seam_offset_holes", "alternate"}, {"seam_position", "rear"},
            {"perimeter_generator", "arachne"}, {"gap_fill_enabled", "0"}}), ring_mesh(10., inner))};
        const Planned planned{sliced->print};
        CHECK(report_of(planned, *sliced).normal.empty());
        REQUIRE(report_of(planned, *sliced).routed_layers == layers_of(*sliced) - 1);
        const Route *route{route_of(sliced->print, planned.planner, 1)};
        REQUIRE(route != nullptr);
        REQUIRE(route->members.size() == internals + 2);
        const Vec2d centre{centres_of(sliced->print).front()};
        const double hole{unscaled(route->members.front()->paths.front().polyline.points.front()).norm()};
        const auto radius = [&centre](const Vec2d &point) { return (point - centre).norm(); };

        const std::vector<Move> moves{extrusions_of(sliced->gcode)};
        std::size_t routes{0};
        for (std::size_t first = 0; first < moves.size();) {
            std::size_t end{first + 1};
            while (end < moves.size() && moves[end].run == moves[first].run)
                ++end;
            const Move &start{moves[first]};
            if (!(start.layer >= 1 && start.z_from < start.layer_z - ZTolerance)) {
                first = end;
                continue;
            }
            INFO("layer " << start.layer);
            ++routes;
            const std::vector<Move> of_route(moves.begin() + first, moves.begin() + end);
            CHECK(crossings_of(of_route, centre) == 0);

            // From the first move on the hole's line on, the path stays there or towards the hole's face, at
            // full height: the line is printed once, whole, last.
            std::size_t on_hole{first};
            while (on_hole < end && radius((moves[on_hole].from + moves[on_hole].to) / 2.) > hole + 0.03)
                ++on_hole;
            REQUIRE(on_hole < end);
            double length{0.};
            for (std::size_t i = on_hole; i < end; ++i) {
                const Move &move{moves[i]};
                REQUIRE(radius((move.from + move.to) / 2.) <= hole + 0.03);
                REQUIRE(move.z_to == Approx(move.layer_z).margin(ZTolerance));
                // Full height, but for the end of the link onto it, whose height grows with its plastic.
                if (radius((move.from + move.to) / 2.) > hole + 0.005) {
                    REQUIRE(move.height > 0.18);
                    REQUIRE(move.height < 0.2 + 1e-3);
                } else {
                    REQUIRE(move.height == Approx(0.2).margin(4e-3));
                }
                length += (move.to - move.from).norm();
            }
            // No bead is wider than the walls are.
            double widest{0.};
            for (const ExtrusionLoop *member : route->members)
                for (const ExtrusionPath &path : member->paths)
                    widest = std::max(widest, double(path.width()));
            double written{0.};
            for (std::size_t i = first; i < end; ++i)
                written = std::max(written, moves[i].width);
            INFO("widest written " << written << ", widest wall " << widest);
            CHECK(written <= widest + 0.002);
            CHECK(length > 2. * PI * hole - 0.5);
            CHECK(length < 2. * PI * hole + 6.);
            // It ends there with the narrowed bead, beside the line, towards the face, but no more than 0.1 mm from the
            // middle of the line (0.03: of a polygon, whose chords lie inside its corners).
            const Move &last{moves[end - 1]};
            CHECK(radius(last.to) < hole - 0.05);
            CHECK(radius(last.to) > hole - 0.13);
            CHECK(last.width < 0.2);

            // The hole's line has one full bead of plastic all round, also where it begins and ends: its start
            // is the link's, and the narrowed bead at its end, as high as the line (above), is what that leaves.
            const double internal{unscaled(route->members[1]->paths.front().polyline.points.front()).norm()};
            const std::vector<double> laid_on_hole{plastic_of_hole_line(of_route, centre, hole, internal,
                route->members[0]->paths.front().mm3_per_mm(), route->members[1]->paths.front().mm3_per_mm())};
            const auto [least, most]{std::minmax_element(laid_on_hole.begin(), laid_on_hole.end())};
            INFO("plastic on the hole's line from " << *least << " to " << *most << " beads");
            CHECK(*least > 0.93);
            CHECK(*most < 1.07);

            // Each written width and height matches the plastic.
            const double filament{PI * 0.25 * 1.75 * 1.75};
            std::size_t wrong{0}, seen{0};
            for (std::size_t i = first; i < end; ++i) {
                const Move &move{moves[i]};
                const double step{(move.to - move.from).norm()};
                if (step < 0.1 || std::abs(move.z_from - move.z_to) > ZTolerance)
                    continue;
                ++seen;
                const double written{move.height * (move.width - move.height * (1. - 0.25 * PI))};
                const double laid{move.e * filament / step};
                wrong += std::abs(laid - written) > 0.03 * written + 0.002;
            }
            CHECK(seen > 200);
            CHECK(wrong == 0);
            first = end;
        }
        CHECK(routes == layers_of(*sliced) - 1);
    }
    // The check sees the two links of the other order, which cross once on each layer.
    const auto other{slice_mesh(half_height_with({{"continuous_route", "half_height_half_loops"},
        {"seam_position", "rear"}, {"perimeter_generator", "arachne"}}), ring_mesh(10., 8.7))};
    const std::vector<Move> moves{extrusions_of(other->gcode)};
    CHECK(crossings_of(moves, centres_of(other->print).front()) == layers_of(*other) - 1);
}

namespace {

// plastic_of_hole_line() for a square wall round `centre`: the upper level of one route on the hole's line, in
// 120 sectors, in full beads of that line. `hole` and `internal`: half the side of the hole's line and of the
// internal beside it.
std::vector<double> plastic_of_square_hole(const std::vector<Move> &moves, const Vec2d &centre, const double hole,
    const double internal, const double full, const double internal_full)
{
    constexpr int sectors{120};
    constexpr double sector{2. * PI / sectors};
    const auto sector_of = [](const Vec2d &point) {
        const double angle{std::atan2(point.y(), point.x())};
        return std::min(sectors - 1, int((angle < 0. ? angle + 2. * PI : angle) / sector));
    };
    // The length of the hole's line in each sector.
    std::vector<double> line(sectors, 0.);
    constexpr int pieces{4000};
    const Vec2d corners[]{{hole, -hole}, {hole, hole}, {-hole, hole}, {-hole, -hole}, {hole, -hole}};
    for (std::size_t side = 0; side < 4; ++side)
        for (int i = 0; i < pieces; ++i)
            line[sector_of(corners[side] + (corners[side + 1] - corners[side]) * ((i + 0.5) / pieces))] +=
                2. * hole / pieces;
    std::vector<double> result(sectors, 0.);
    for (const Move &move : moves) {
        if (std::abs(move.z_to - move.layer_z) > ZTolerance)
            continue;
        const double length{(move.to - move.from).norm()};
        const int parts{std::max(1, int(std::ceil(length / 0.02)))};
        for (int i = 0; i < parts; ++i) {
            const Vec2d point{move.from - centre + (move.to - move.from) * ((i + 0.5) / parts)};
            const double radius{RouteTest::square_radius(point)};
            if (radius > internal - 0.02)
                continue;
            const double on_internal{std::clamp((radius - hole) / (internal - hole), 0., 1.)};
            const int at{sector_of(point)};
            result[at] += (move.e * PI * 0.25 * 1.75 * 1.75 - on_internal * 0.5 * internal_full * length) / parts /
                (full * line[at]);
        }
    }
    return result;
}

// A square thin wall of 1.7 mm with sharp corners, 2 mm high: its sides are along the axes.
TriangleMesh square_wall()
{
    const auto square = [](const double half, const bool clockwise) {
        Polygon result;
        for (const Vec2d &corner : {Vec2d{-1., -1.}, {1., -1.}, {1., 1.}, {-1., 1.}})
            result.points.emplace_back(Point::new_scale(half * corner.x(), half * corner.y()));
        if (clockwise)
            result.reverse();
        return result;
    };
    ExPolygon shape;
    shape.contour = square(10., false);
    shape.holes = {square(8.3, true)};
    indexed_triangle_set its;
    const auto add_triangles = [&its](const std::vector<Vec3d> &vertices) {
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    };
    add_triangles(triangulate_expolygon_3d(shape, 2., NORMALS_UP));
    add_triangles(triangulate_expolygon_3d(shape, 0., NORMALS_DOWN));
    its_merge(its, wall_strip(shape.contour, 0., 2.));
    for (const Polygon &hole : shape.holes)
        its_merge(its, wall_strip(hole, 0., 2.));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

} // namespace

// The end on the hole's line beside a corner: the rings above do not have one.
TEST_CASE("Routes G-code: Half height on a square thin wall prints the hole's line last, whole, and crosses nothing",
    "[Routes][Gcode][HalfHeight]")
{
    const Items classic{{"internal_seam_offset", "0"}, {"seam_position", "rear"}, {"perimeter_generator", "classic"},
        {"gap_fill_enabled", "0"}};
    const auto sliced{slice_mesh(half_height_with(classic), square_wall())};
    const Planned planned{sliced->print};
    CHECK(report_of(planned, *sliced).normal.empty());
    REQUIRE(report_of(planned, *sliced).routed_layers == layers_of(*sliced) - 1);
    const Route *route{route_of(sliced->print, planned.planner, 1)};
    REQUIRE(route != nullptr);
    REQUIRE(route->members.size() >= 3);
    const Vec2d centre{centres_of(sliced->print).front()};
    const auto radius = [&centre](const Vec2d &point) { return RouteTest::square_radius(point - centre); };
    // Half the side of the hole's line and of the internal beside it.
    const auto half_side = [](const ExtrusionLoop &loop) {
        const BoundingBox box{loop.polygon().bounding_box()};
        return unscaled(box.size().x()) / 2.;
    };
    const double hole{half_side(*route->members[0])}, internal{half_side(*route->members[1])};
    double widest{0.}, volume{0.};
    for (const ExtrusionLoop *member : route->members)
        for (const ExtrusionPath &path : member->paths) {
            widest = std::max(widest, double(path.width()));
            volume += unscaled(path.length()) * path.mm3_per_mm();
        }

    const std::vector<Move> moves{extrusions_of(sliced->gcode)};
    std::size_t routes{0};
    for (std::size_t first = 0; first < moves.size();) {
        std::size_t end{first + 1};
        while (end < moves.size() && moves[end].run == moves[first].run)
            ++end;
        const Move &start{moves[first]};
        if (!(start.layer >= 1 && start.z_from < start.layer_z - ZTolerance)) {
            first = end;
            continue;
        }
        INFO("layer " << start.layer);
        ++routes;
        const std::vector<Move> of_route(moves.begin() + first, moves.begin() + end);
        CHECK(crossings_of(of_route, centre, RouteTest::square_radius) == 0);

        // Once, whole, last.
        std::size_t on_hole{first};
        while (on_hole < end && radius((moves[on_hole].from + moves[on_hole].to) / 2.) > hole + 0.03)
            ++on_hole;
        REQUIRE(on_hole < end);
        double length{0.};
        for (std::size_t i = on_hole; i < end; ++i) {
            REQUIRE(radius((moves[i].from + moves[i].to) / 2.) <= hole + 0.03);
            REQUIRE(moves[i].z_to == Approx(moves[i].layer_z).margin(ZTolerance));
            length += (moves[i].to - moves[i].from).norm();
        }
        CHECK(length > 8. * hole - 0.5);
        CHECK(length < 8. * hole + 6.);

        // The plastic of the layer is that of its loops, and one bead all round the hole's line.
        double laid{0.}, written_widest{0.};
        std::size_t wrong{0};
        const double filament{PI * 0.25 * 1.75 * 1.75};
        for (std::size_t i = first; i < end; ++i) {
            const Move &move{moves[i]};
            const double step{(move.to - move.from).norm()};
            laid += move.e * filament;
            written_widest = std::max(written_widest, move.width);
            if (step < 0.1 || std::abs(move.z_from - move.z_to) > ZTolerance)
                continue;
            const double written{move.height * (move.width - move.height * (1. - 0.25 * PI))};
            wrong += std::abs(move.e * filament / step - written) > 0.03 * written + 0.002;
        }
        CHECK(laid == Approx(volume).epsilon(0.015));
        CHECK(wrong == 0);
        // The flow rule at joints (RouteDefaults) gives the joint moves more plastic, which shows as width.
        CHECK(written_widest <= widest + JointReserve * (widest - 0.2 * (1. - 0.25 * PI)) + 0.002);
        const std::vector<double> laid_on_hole{plastic_of_square_hole(of_route, centre, hole, internal,
            route->members[0]->paths.front().mm3_per_mm(), route->members[1]->paths.front().mm3_per_mm())};
        const auto [least, most]{std::minmax_element(laid_on_hole.begin(), laid_on_hole.end())};
        INFO("plastic on the hole's line from " << *least << " to " << *most << " beads");
        CHECK(*least > 0.9);
        CHECK(*most < 1.1);
        first = end;
    }
    CHECK(routes == layers_of(*sliced) - 1);
    // The check sees the two links of the other order, which cross once on each layer.
    const auto other{slice_mesh(half_height_with(with(classic, {{"continuous_route", "half_height_half_loops"},
        {"internal_seam_offset", "50%"}})), square_wall())};
    const std::vector<Move> other_moves{extrusions_of(other->gcode)};
    CHECK(crossings_of(other_moves, centres_of(other->print).front(), RouteTest::square_radius) > 0);
}

// STEP-38: the contour's ramp and its fade are moves of constant plastic each. In the bead model of audit 020
// moves of 1 mm leave 88 % of the upper half; 0.2 mm ones 99 %.
TEST_CASE("Routes G-code: the ramp and the fade of Half height are written in short moves of their own plastic",
    "[Routes][Gcode][HalfHeight]")
{
    for (const double ramp : {1., 3.}) {
        INFO("ramp " << ramp);
        const auto sliced{slice(half_height_with({{"continuous_route_ramp_length", std::to_string(ramp)},
            {"seam_position", "rear"}}))};
        const Planned planned{sliced->print};
        const Route *route{route_of(sliced->print, planned.planner, 1)};
        REQUIRE(route != nullptr);
        const double full{route->members.back()->paths.front().mm3_per_mm()};
        // The flow rule at joints (RouteDefaults): the reserve on both, and the fade runs late by this much.
        const double late{JointFadeLag * full / route->members.back()->paths.front().height()};
        // The fade starts one lap of the external after the ramp does.
        const double lap{unscaled(route->members.back()->length())};
        const double filament{PI * 0.25 * 1.75 * 1.75};

        const std::vector<Move> moves{extrusions_of(sliced->gcode)};
        std::size_t routes{0};
        for (std::size_t first = 0; first < moves.size();) {
            std::size_t end{first + 1};
            while (end < moves.size() && moves[end].run == moves[first].run)
                ++end;
            const Move &start{moves[first]};
            if (!(start.layer >= 1 && start.z_from < start.layer_z - ZTolerance)) {
                first = end;
                continue;
            }
            INFO("layer " << start.layer);
            ++routes;
            std::size_t bottom{first};
            while (bottom < end && moves[bottom].z_to <= moves[bottom].z_from + 2e-4)
                ++bottom;
            double along{0.}, climbed{0.}, faded{0.};
            std::size_t climbing{0};
            for (std::size_t i = bottom; i < end; ++i) {
                const Move &move{moves[i]};
                const double length{(move.to - move.from).norm()};
                const double middle{along + length / 2.};
                along += length;
                // Each has the plastic of a straight ramp, or of its fade, at its middle.
                double share;
                if (move.z_to > move.z_from + 2e-4) {
                    share = (1. + JointReserve) * (1. + middle / ramp) / 2.;
                    climbed += length;
                    ++climbing;
                } else if (middle > lap && middle < lap + ramp) {
                    share = (1. + JointReserve) * std::min(1., 1. - (middle - lap - late) / ramp) / 2.;
                    faded += length;
                } else
                    continue;
                CHECK(length <= 0.21);
                CHECK(move.e * filament / length == Approx(share * full).margin(0.03 * full));
            }
            CHECK(climbing >= std::size_t(ramp / 0.21));
            CHECK(climbed == Approx(ramp).margin(0.02));
            CHECK(faded == Approx(ramp).margin(0.15));
            first = end;
        }
        CHECK(routes == layers_of(*sliced) - 1);
    }
}

// STEP-38: an offset of 0 refuses a wall only where the route would put something at it, and Strict only warns.
TEST_CASE("Routes G-code: an offset of 0 refuses no wall on which nothing is put at it", "[Routes][Gcode]")
{
    const Items zero{{"internal_seam_offset", "0"}, {"seam_position", "rear"}};
    for (const std::string route : {"half_loops", "one_crossing", "half_height_half_loops"}) {
        INFO(route);
        // Two perimeters: no crossing between two internals.
        const auto two{slice(half_height_with(with(zero, {{"continuous_route", route}, {"perimeters", "2"}})))};
        const Planned planned{two->print};
        CHECK(report_of(planned, *two).normal.empty());
        CHECK(report_of(planned, *two).routed_layers == layers_of(*two) - 1);
        // Three: the crossing is at the offset.
        const auto three{slice(half_height_with(with(zero, {{"continuous_route", route}})))};
        const Planned other{three->print};
        CHECK(report_of(other, *three).normal.count(Reason::NoOffset) == 1);
        CHECK(report_of(other, *three).routed_layers == 0);
        // A thin wall with one internal: the hole's joint is at the offset with "Alternate" only.
        const Items thin{with(zero, {{"continuous_route", route}, {"perimeter_generator", "arachne"}})};
        const auto opposite{slice_mesh(half_height_with(with(thin, {{"internal_seam_offset_holes", "opposite"}})),
            ring_mesh(10., 8.7))};
        const Planned across{opposite->print};
        CHECK(report_of(across, *opposite).normal.empty());
        CHECK(report_of(across, *opposite).routed_layers == layers_of(*opposite) - 1);
        const auto alternate{slice_mesh(half_height_with(with(thin, {{"internal_seam_offset_holes", "alternate"}})),
            ring_mesh(10., 8.7))};
        const Planned in_turn{alternate->print};
        CHECK(report_of(in_turn, *alternate).normal.count(Reason::NoOffset) == 1);
    }
}

TEST_CASE("Routes G-code: Strict that cannot be met is warned about in every mode", "[Routes][Gcode]")
{
    for (const std::string route : {"half_loops", "one_crossing", "half_height_half_loops", "half_height"}) {
        INFO(route);
        const auto strict{slice(half_height_with({{"continuous_route", route}, {"perimeters", "2"},
            {"seam_position", "rear"}, {"continuous_route_protection", "strict"}}))};
        const Planned planned{strict->print};
        CHECK(report_of(planned, *strict).normal.empty());
        CHECK(report_of(planned, *strict).routed_layers == layers_of(*strict) - 1);
        CHECK(report_of(planned, *strict).strict_unmet_layers == layers_of(*strict) - 1);
        const std::string warning{warnings_of(*strict)};
        INFO(warning);
        CHECK(mentions(warning, "The route is kept although 'Strict' joint protection is not met on "));
        CHECK_FALSE(mentions(warning, "printed normally"));
    }
}

TEST_CASE("Routes G-code: Half height routes a round hole on every layer", "[Routes][Gcode][HalfHeight]")
{
    const std::string route = GENERATE(as<std::string>{}, "half_height", "half_height_half_loops");
    INFO(route);
    const auto configured = [&route](const Items &items) {
        return half_height_with(with({{"continuous_route", route}}, items));
    };
    // A tube with a wall of 6 mm: the walls of its contour and of its hole. Arachne's vertices fall elsewhere
    // on each layer relative to the aligned seam.
    const auto sliced{slice_mesh(
        configured({{"perimeter_generator", "arachne"}, {"seam_position", "aligned"}}),
        ring_mesh(15., 9., 3.2))};
    const Planned planned{sliced->print};
    const Report &report{report_of(planned, *sliced)};
    CHECK(report.normal.empty());
    check_half_height(*sliced, 2);
}

TEST_CASE("Routes G-code: the hole's join of a thin wall does not follow the overlap or the crossing taper",
    "[Routes][Gcode][HalfHeight]")
{
    const std::string route = GENERATE(as<std::string>{}, "half_height", "half_height_half_loops");
    INFO(route);
    // 1.3 mm, one internal: no crossing anywhere else in the wall.
    const auto sliced = [&route](const std::string &overlap, const std::string &taper) {
        return slice_mesh(half_height_with({{"continuous_route", route}, {"seam_position", "rear"},
            {"perimeter_generator", "arachne"}, {"continuous_route_overlap", overlap},
            {"continuous_route_crossing_taper", taper}}), ring_mesh(10., 8.7));
    };
    const auto reference{sliced("0%", "0%")};
    CHECK(body_of(sliced("2%", "0%")->gcode) == body_of(reference->gcode));
    CHECK(body_of(sliced("75%", "0%")->gcode) == body_of(reference->gcode));
    CHECK(body_of(sliced("75%", "100%")->gcode) == body_of(reference->gcode));
    CHECK(body_of(sliced("0%", "100%")->gcode) == body_of(reference->gcode));
}

// Half height + half loops: the hole's join is two links which cross. Half height has one, up to its middle
// at half the height and beyond it at the full one.
TEST_CASE("Routes G-code: each link of the hole's join is as wide and high as the wall it is on",
    "[Routes][Gcode][HalfHeight]")
{
    const std::string order = GENERATE(as<std::string>{}, "half_height", "half_height_half_loops");
    INFO(order);
    const bool crossing{order == "half_height_half_loops"};
    const auto sliced{slice_mesh(half_height_with({{"continuous_route", order}, {"seam_position", "rear"},
        {"perimeter_generator", "arachne"}, {"continuous_route_overlap", "75%"},
        {"external_perimeter_extrusion_width", "0.45"}, {"perimeter_extrusion_width", "0.55"}}),
        ring_mesh(10., 8.7))};
    const Planned planned{sliced->print};
    const Route *route{route_of(sliced->print, planned.planner, 1)};
    REQUIRE(route != nullptr);
    REQUIRE(route->members.size() == 3);
    const Vec2d centre{centres_of(sliced->print).front()};
    // Innermost first: the hole's external, the internal.
    // The widths as written: a half bead is half the flow at half the height, 0.1 (1 - pi/4) mm less wide
    // than its loop's bead.
    double radius[2], narrowest[2]{1e9, 1e9}, widest[2]{0., 0.}; // Arachne varies the width along a loop
    for (std::size_t i = 0; i < 2; ++i) {
        radius[i] = unscaled(route->members[i]->paths.front().polyline.points.front()).norm();
        for (const ExtrusionPath &path : route->members[i]->paths) {
            narrowest[i] = std::min(narrowest[i], double(path.width()));
            widest[i] = std::max(widest[i], double(path.width()));
        }
    }
    narrowest[1] -= 0.1 * (1. - 0.25 * PI);
    widest[1] -= 0.1 * (1. - 0.25 * PI);
    REQUIRE(radius[0] < radius[1]);
    // A link: moves between the two perimeters, from one of them to the other. The end ramps also reach in
    // between, but come back to their own.
    const auto at_radius = [&centre](const Vec2d &point) { return (point - centre).norm(); };
    const std::vector<Move> moves{extrusions_of(sliced->gcode)};
    const auto between = [&](const Move &move) {
        const double r{at_radius((move.from + move.to) / 2.)};
        return move.layer >= 1 && r > radius[0] + 0.03 && r < radius[1] - 0.03;
    };
    std::size_t on_hole{0}, on_internal{0}, links{0}, between_heights{0};
    for (std::size_t first = 0; first < moves.size();) {
        if (!between(moves[first])) {
            ++first;
            continue;
        }
        std::size_t end{first + 1};
        while (end < moves.size() && between(moves[end]) && moves[end].run == moves[first].run)
            ++end;
        const bool from_hole{at_radius(moves[first].from) < radius[0] + 0.06};
        const bool to_internal{at_radius(moves[end - 1].to) > radius[1] - 0.06};
        const bool from_internal{at_radius(moves[first].from) > radius[1] - 0.06};
        const bool to_hole{at_radius(moves[end - 1].to) < radius[0] + 0.06};
        if ((from_hole && to_internal) || (from_internal && to_hole)) {
            ++links;
            for (std::size_t i = first; i < end; ++i) {
                const Move &move{moves[i]};
                const double r{at_radius((move.from + move.to) / 2.)};
                const bool nearer_hole{r < (radius[0] + radius[1]) / 2.};
                INFO("layer " << move.layer << " at radius " << r << " of " << radius[0] << " and " << radius[1]);
                const int wall{nearer_hole ? 0 : 1};
                if (crossing) {
                    CHECK(move.height == Approx(nearer_hole ? 0.2 : 0.1));
                    CHECK(move.width >= narrowest[wall] - 0.002);
                    CHECK(move.width <= widest[wall] + 0.002);
                } else {
                    // The one link of half_height blends the plastic of the two walls: its width goes from that
                    // of one to that of the other, and its height follows from the two (STEP-38).
                    CHECK(move.width >= narrowest[0] - 0.002);
                    CHECK(move.width <= widest[1] + JointReserve * (widest[1] - 0.1 * (1. - 0.25 * PI)) + 0.002);
                    CHECK(move.height >= 0.1 - 1e-3);
                    CHECK(move.height <= 0.2 + 1e-3);
                    between_heights += move.height > 0.11 && move.height < 0.19;
                }
                ++(nearer_hole ? on_hole : on_internal);
            }
        }
        first = end;
    }
    CHECK(links == (crossing ? 2 : 1) * (layers_of(*sliced) - 1));
    if (!crossing)
        CHECK(between_heights > 0);
    CHECK(on_hole > 10);
    CHECK(on_internal > 10);
}

TEST_CASE("Routes G-code: no move of a route passes the volumetric limit, the extra plastic included", "[Routes][Gcode]")
{
    constexpr double Limit{3.2}; // mm3/s, which the walls of the second cylinder reach
    for (const std::string &route : all_routes) {
        INFO(route);
        // Fast enough for the limit to set the speed of half beads too.
        const Items items{with(distinct, {{"max_volumetric_speed", "3.2"}, {"continuous_route", route},
            {"external_perimeter_speed", "100"}, {"perimeter_speed", "100"}, {"first_internal_perimeter_speed", "100"},
            {"second_internal_perimeter_speed", "100"}})};
        const auto sliced{slice(config_with(items), 15.)};
        const double filament{sliced->config.opt<ConfigOptionFloats>("filament_diameter")->get_at(0)};
        std::size_t at_the_limit{0};
        for (const Move &move : extrusions_of(sliced->gcode)) {
            const double length{(move.to - move.from).norm()};
            // Shorter moves say too little: E has five decimals.
            if (move.layer < 1 || length < 0.5)
                continue;
            const double flow{move.e * PI * filament * filament / 4. / length * move.f / 60.};
            CHECK(flow <= 1.005 * Limit);
            at_the_limit += flow > 0.98 * Limit;
        }
        CHECK(at_the_limit > 0);
    }
}

// Audit 2026-12-27-049: the narrowing end of Half height on the hole of a thin wall was a thread on the hole face, with
// the retraction there.
TEST_CASE("Routes G-code: a path which ends on a hole face stops short of a thread and leaves it before it retracts",
    "[Routes][Gcode][HalfHeight]")
{
    for (const bool wipe : {false, true})
        for (const auto &[inner, generator] : {std::pair{8.7, "arachne"}, std::pair{8.3, "classic"}}) {
            INFO(generator << ", inner radius " << inner << ", wipe " << wipe);
            const auto sliced{slice_mesh(half_height_with(with(travel_items(false, true, wipe),
                {{"seam_position", "rear"}, {"perimeter_generator", generator}, {"gap_fill_enabled", "0"}})),
                ring_mesh(10., inner))};
            const std::vector<GcodeLine> lines{parse(sliced->gcode)};

            // The centre of the ring, from the box of what is extruded.
            Vec2d low{1e9, 1e9}, high{-1e9, -1e9};
            for (const GcodeLine &line : lines)
                if (line.kind == MoveKind::Extrusion && line.layer >= 1) {
                    low = low.cwiseMin(Vec2d{line.x, line.y});
                    high = high.cwiseMax(Vec2d{line.x, line.y});
                }
            const Vec2d centre{(low + high) / 2.};
            const auto radius = [&](const GcodeLine &line) { return (Vec2d{line.x, line.y} - centre).norm(); };
            const auto length = [&](const std::size_t i) {
                return std::hypot(lines[i].x - lines[i - 1].x, lines[i].y - lines[i - 1].y);
            };

            // The routes: unbroken runs of extrusion which go below the height of their layer.
            double layer_z{0.};
            std::size_t first{0}, last{0}, routes{0};
            bool lowered{false};
            for (std::size_t i = 1; i < lines.size(); ++i) {
                const GcodeLine &line{lines[i]};
                if (line.text.rfind(";Z:", 0) == 0)
                    layer_z = std::stod(line.text.substr(3));
                if (line.kind == MoveKind::Extrusion) {
                    if (first == 0)
                        first = i;
                    lowered |= line.layer >= 1 && line.z < layer_z - 0.05;
                    last = i;
                }
                if ((line.kind != MoveKind::Travel && line.kind != MoveKind::Retraction) || first == 0)
                    continue;
                if (lowered) {
                    ++routes;
                    INFO("path ending in layer " << lines[last].layer << ": " << lines[last].text);
                    // The hole's line: the middle radius and filament per mm of the last 100 mm.
                    std::vector<double> radii, flows;
                    double back{0.};
                    for (std::size_t j = last; j > first && back < 100.; --j) {
                        back += length(j);
                        if (length(j) > 0.05) {
                            radii.push_back(radius(lines[j]));
                            flows.push_back(lines[j].e / length(j));
                        }
                    }
                    REQUIRE(radii.size() > 20);
                    std::sort(radii.begin(), radii.end());
                    std::sort(flows.begin(), flows.end());
                    const double hole{radii[radii.size() / 2]}, full{flows[flows.size() / 2]};
                    CHECK(hole < inner + 0.4);
                    // The plastic stops at 5 % of the line ...
                    std::size_t tip{last};
                    while (length(tip) < 0.05)
                        --tip;
                    CHECK(lines[tip].e / length(tip) >= 0.04 * full);
                    CHECK(lines[tip].e / length(tip) <= 0.2 * full);
                    // ... with the nozzle no more than 0.1 mm outside the middle of the line, toward the centre.
                    double behind{0.};
                    for (std::size_t j = last; j > first && behind < 6.; --j) {
                        behind += length(j);
                        // 0.03: the middle radius is of a polygon, whose chords lie inside its corners.
                        CHECK(radius(lines[j]) >= hole - 0.1 - 0.03);
                    }
                    // Then without a stop inwards, over the wall, and only there the retraction: no wipe back.
                    double away{0.};
                    std::size_t end{last}, moves{0};
                    std::size_t j{last + 1};
                    for (; j < lines.size() && lines[j].kind != MoveKind::Retraction; ++j) {
                        if (lines[j].kind != MoveKind::Travel)
                            continue;
                        REQUIRE(lines[j].e == 0.);
                        CHECK(lines[j].z == Approx(lines[last].z).margin(1e-6));
                        away += std::hypot(lines[j].x - lines[end].x, lines[j].y - lines[end].y);
                        end = j;
                        ++moves;
                    }
                    REQUIRE(moves > 0);
                    CHECK(away >= 2.);
                    CHECK(away <= 3.);
                    CHECK(radius(lines[end]) >= hole + 0.3);
                    CHECK(radius(lines[end]) <= hole + 0.8);
                }
                first = 0;
                lowered = false;
            }
            CHECK(routes == layers_of(*sliced) - 1);
        }
}

// ---- The crossing order of a thin wall (plan 2026-12-27-thin-wall-crossing-order, STEP-07 and -08) ----

namespace {

// Half height on a thin wall of three lines of 0.45 mm: at 0.15 mm layers the nozzle still has room to go down.
// Without `order` the setting stays as it is by default.
DynamicPrintConfig crossing_with(const std::string &order, const Items &items = {})
{
    // No internal seam offset: the hole's join is asked at the outer seam, where the crossing order has its joint.
    Items base{{"layer_height", "0.15"}, {"first_layer_height", "0.2"}, {"perimeter_generator", "arachne"},
        {"seam_position", "rear"}, {"internal_seam_offset", "0"}};
    if (!order.empty())
        base.emplace_back("continuous_route_thin_wall_order", order);
    return half_height_with(with(base, items));
}

// A round wall with a hole of this radius; three lines are 1.29 mm of wall.
TriangleMesh thin_ring(const double hole, const double wall = 1.29, const double height = 2.)
{
    return ring_mesh(hole + wall, hole, height);
}

// The same wall round a square; `corner`: the radius of the corners of its hole, mm, 0 sharp ones.
TriangleMesh thin_square(const double side, const double corner = 0., const double wall = 1.29, const double height = 2.)
{
    const auto square = [](const double half, const double radius, const bool clockwise) {
        Polygon result;
        const std::array<Vec2d, 4> centres{Vec2d{half - radius, -half + radius}, Vec2d{half - radius, half - radius},
            Vec2d{-half + radius, half - radius}, Vec2d{-half + radius, -half + radius}};
        for (int at = 0; at < 4; ++at)
            for (int i = 0; i <= (radius > 0. ? 12 : 0); ++i) {
                const double angle{PI / 2. * (at - 1 + i / 12.)};
                const Vec2d point{centres[at] + radius * Vec2d{std::cos(angle), std::sin(angle)}};
                result.points.emplace_back(Point::new_scale(point.x(), point.y()));
            }
        if (clockwise)
            result.reverse();
        return result;
    };
    ExPolygon shape;
    shape.contour = square(side / 2. + wall, corner > 0. ? corner + wall : 0., false);
    shape.holes = {square(side / 2., corner, true)};
    return prism_of(shape, height);
}

// The extrusions of each layer: where each ends, at which height and with how much filament.
std::map<int, std::vector<std::string>> extrusions_by_layer(const std::string &gcode)
{
    std::map<int, std::vector<std::string>> result;
    for (const Move &move : extrusions_of(gcode))
        result[move.layer].push_back(std::to_string(move.to.x()) + " " + std::to_string(move.to.y()) + " " +
            std::to_string(move.z_to) + " " + std::to_string(move.e));
    return result;
}

std::unique_ptr<Sliced> slice_changed(
    const DynamicPrintConfig &config, TriangleMesh mesh, const std::function<void(ModelObject &)> &change)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    change(*sliced->model.objects.front());
    sliced->print.apply(sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

} // namespace

// The causes for the hole last with their layers, for the messages of a failure.
std::string causes_of(const Report &report)
{
    std::string result{"refused:"};
    for (const auto &[cause, of] : report.hole_last)
        result += " cause " + std::to_string(int(cause)) + " on " + std::to_string(of.layers) + " layers from " +
            std::to_string(of.z) + ";";
    return result + " routed " + std::to_string(report.routed_layers) + ", crossing " +
        std::to_string(report.crossing_layers) + [&report]() {
            std::string normal;
            for (const auto &[reason, of] : report.normal)
                normal += ", normal " + std::to_string(int(reason)) + " on " + std::to_string(of.first);
            return normal;
        }();
}

TEST_CASE("Routes crossing: a thin ring takes the new order on every layer", "[Routes][Gcode][CrossingOrder]")
{
    const auto crossing{slice_mesh(crossing_with("crossing"), thin_ring(10.))};
    const auto last{slice_mesh(crossing_with("hole_last"), thin_ring(10.))};
    const auto as_set{slice_mesh(crossing_with(""), thin_ring(10.))};
    const Planned planned{crossing->print};
    const Report &report{report_of(planned, *crossing)};
    INFO(causes_of(report));
    CHECK(report.normal.empty());
    REQUIRE(report.routed_layers == layers_of(*crossing) - 1);
    CHECK(report.crossing_layers == report.routed_layers);
    CHECK(report.hole_last.empty());
    CHECK(report.order_changes == 0);
    CHECK(report.crossing_hole_join.layers == 0);
    CHECK(report.joint_flow == 15.);
    const Planned other{last->print};
    CHECK(report_of(other, *last).crossing_layers == 0);
    CHECK(report_of(other, *last).hole_last.empty());
    CHECK(body_of(last->gcode) == body_of(as_set->gcode));
    CHECK(body_of(crossing->gcode) != body_of(last->gcode));
}

// Arachne widens the internal of this wall in thicker layers, so there is room for the way down there too.
TEST_CASE("Routes crossing: a wall of 1.29 mm takes the new order in layers of 0.2 mm", "[Routes][Gcode][CrossingOrder]")
{
    const auto crossing{slice_mesh(crossing_with("crossing", {{"layer_height", "0.2"}}), thin_ring(10.))};
    const Planned planned{crossing->print};
    const Report &report{report_of(planned, *crossing)};
    INFO(causes_of(report));
    CHECK(report.crossing_layers == report.routed_layers);
    CHECK(report.routed_layers > 0);
}

// The internal seam offset asks for the hole's join away from the seam: the new order has it at the seam all the
// same, and says so.
TEST_CASE("Routes crossing: a hole join asked elsewhere is counted", "[Routes][Gcode][CrossingOrder]")
{
    const Items offset{{"internal_seam_offset", "50%"}};
    const auto crossing{slice_mesh(crossing_with("crossing", offset), thin_ring(10.))};
    const Planned planned{crossing->print};
    const Report &report{report_of(planned, *crossing)};
    INFO(causes_of(report));
    CHECK(report.crossing_layers == report.routed_layers);
    CHECK(report.crossing_hole_join.layers == report.routed_layers);
    CHECK(report.crossing_hole_join.mm > 25.);
    CHECK(report.crossing_hole_join.mm < 27.);
    CHECK(report.hole_join_layers == 0);
}

TEST_CASE("Routes crossing: a wall which does not allow the new order keeps the hole last and is counted",
    "[Routes][Gcode][CrossingOrder]")
{
    struct Case
    {
        std::string name;
        TriangleMesh mesh;
        Items items;
        CrossingUnfit cause;
    };
    const std::vector<Case> cases{
        {"a hole of radius 4 mm", thin_ring(4.), {}, CrossingUnfit::ShortHole},
        {"four lines", thin_ring(10., 1.71), {}, CrossingUnfit::NotOneInternal},
        {"a square of 20 mm with corners of 1 mm radius", thin_square(20., 1.), {}, CrossingUnfit::Corner},
        {"links of 2.5 mm", thin_ring(10.), {{"continuous_route_link_length", "2.5"}}, CrossingUnfit::ShortLink},
        {"a nozzle flat of 1.2 mm", thin_ring(10.), {{"nozzle_flat_diameter", "1.2"}}, CrossingUnfit::NoPlace},
    };
    for (const Case &tested : cases) {
        INFO(tested.name);
        const auto crossing{slice_mesh(crossing_with("crossing", tested.items), tested.mesh)};
        const auto last{slice_mesh(crossing_with("hole_last", tested.items), tested.mesh)};
        CHECK(body_of(crossing->gcode) == body_of(last->gcode));
        const Planned planned{crossing->print};
        const Report &report{report_of(planned, *crossing)};
        INFO(causes_of(report));
        REQUIRE(report.routed_layers > 0);
        CHECK(report.crossing_layers == 0);
        REQUIRE(report.hole_last.size() == 1);
        REQUIRE(report.hole_last.count(tested.cause) == 1);
        CHECK(report.hole_last.at(tested.cause).layers == report.routed_layers);
        CHECK(report.hole_last.at(tested.cause).z > 0.);
        // The length a line needs: the link, the joint behind the seam and 2 mm.
        if (tested.cause == CrossingUnfit::ShortHole) {
            CHECK(report.crossing_needs > 30.);
            CHECK(report.crossing_needs < 35.);
        }
    }
}

// Sharp corners: Arachne's lines there are not one in the other, and the wall has no path whatever the order is.
TEST_CASE("Routes crossing: a square with sharp corners is printed as with the hole last", "[Routes][Gcode][CrossingOrder]")
{
    const auto crossing{slice_mesh(crossing_with("crossing"), thin_square(20.))};
    const auto last{slice_mesh(crossing_with("hole_last"), thin_square(20.))};
    CHECK(body_of(crossing->gcode) == body_of(last->gcode));
    const Planned planned{crossing->print};
    CHECK(report_of(planned, *crossing).crossing_layers == 0);
}

TEST_CASE("Routes crossing: a height range and a modifier hold in their part only", "[Routes][Gcode][CrossingOrder]")
{
    const TriangleMesh mesh{thin_ring(10., 1.29, 4.)};
    const auto last{slice_mesh(crossing_with("hole_last"), mesh)};
    const auto modifier{GENERATE(false, true)};
    INFO((modifier ? "a modifier" : "a height range"));
    const auto changed{slice_changed(crossing_with("hole_last"), mesh, [modifier](ModelObject &object) {
        if (modifier) {
            const BoundingBoxf3 box{object.raw_mesh_bounding_box()};
            TriangleMesh part{make_cube(box.size().x() + 2., box.size().y() + 2., 2.)};
            part.translate(float(box.min.x() - 1.), float(box.min.y() - 1.), float(box.min.z() + 1.));
            ModelVolume *volume{object.add_volume(std::move(part), ModelVolumeType::PARAMETER_MODIFIER)};
            volume->config.set_deserialize_strict("continuous_route_thin_wall_order", "crossing");
        } else {
            ModelConfig &range{object.layer_config_ranges[{1., 3.}]};
            range.set_deserialize_strict("layer_height", "0.15");
            range.set_deserialize_strict("continuous_route_thin_wall_order", "crossing");
        }
    })};
    const auto walls{extrusions_by_layer(changed->gcode)}, unchanged{extrusions_by_layer(last->gcode)};
    std::size_t inside{0};
    const PrintObject &object{*changed->print.objects().front()};
    for (std::size_t layer = 1; layer < object.layers().size(); ++layer) {
        INFO("layer " << layer);
        const double z{object.layers()[layer]->slice_z};
        if (z >= 1. && z < 3.) {
            CHECK(walls.at(int(layer)) != unchanged.at(int(layer)));
            ++inside;
        } else {
            CHECK(walls.at(int(layer)) == unchanged.at(int(layer)));
        }
    }
    REQUIRE(inside > 10);
    const Planned planned{changed->print};
    CHECK(report_of(planned, *changed).crossing_layers == inside);
    // Nothing is asked for below and above: that is no change of order.
    CHECK(report_of(planned, *changed).order_changes == 0);
}

TEST_CASE("Routes crossing: layers which stop allowing the new order are counted", "[Routes][Gcode][CrossingOrder]")
{
    const auto changed{slice_changed(crossing_with("crossing"), thin_ring(10., 1.29, 4.), [](ModelObject &object) {
        ModelConfig &range{object.layer_config_ranges[{1., 3.}]};
        range.set_deserialize_strict("layer_height", "0.15");
        range.set_deserialize_strict("continuous_route_link_length", "2.5");
    })};
    const Planned planned{changed->print};
    const Report &report{report_of(planned, *changed)};
    REQUIRE(report.hole_last.count(CrossingUnfit::ShortLink) == 1);
    CHECK(report.crossing_layers + report.hole_last.at(CrossingUnfit::ShortLink).layers == report.routed_layers);
    CHECK(report.crossing_layers > 0);
    CHECK(report.order_changes == 2);
}

// The crossing order of a thin wall as it stands in the G-code: the only extrusion of the layer, whose nozzle goes low
// (the internal), rises (onto the outer line), stays at the top (that line), falls (across to the hole), rises (the
// hole's ramp) and stays at the top (the hole's line, the internal's upper half).
TEST_CASE("Routes crossing: the G-code of a thin wall in the new order", "[Routes][Gcode][CrossingOrder]")
{
    constexpr double Height{0.15}, Hole{10.}, Limit{3.2};
    const Items items{{"max_volumetric_speed", "3.2"}};
    const auto sliced{slice_mesh(crossing_with("crossing", items), thin_ring(Hole))};
    const auto last{slice_mesh(crossing_with("hole_last", items), thin_ring(Hole))};
    // Not check_head_heights(): in this order the nozzle goes down again inside the path.
    check_clear_of_material(*sliced);

    const std::vector<Move> moves{extrusions_of(sliced->gcode)};
    Vec2d low{1e9, 1e9}, high{-1e9, -1e9};
    for (const Move &move : moves)
        if (move.layer >= 1) {
            low = low.cwiseMin(move.to);
            high = high.cwiseMax(move.to);
        }
    const Vec2d centre{(low + high) / 2.};
    const double filament{sliced->config.opt<ConfigOptionFloats>("filament_diameter")->get_at(0)};
    const double z_speed{sliced->config.opt<ConfigOptionFloats>("machine_max_feedrate_z")->get_at(0)};

    std::map<int, std::vector<Move>> of_layer;
    for (const Move &move : moves)
        if (move.layer >= 1)
            of_layer[move.layer].push_back(move);
    REQUIRE(of_layer.size() == layers_of(*sliced) - 1);
    // The preview draws the written width and height. The widest line the slicer itself draws in this wall.
    double widest{0.};
    for (const Move &move : extrusions_of(slice_mesh(crossing_with("hole_last",
             {{"continuous_route", "off"}, {"max_volumetric_speed", "3.2"}}), thin_ring(Hole))->gcode))
        if (move.layer >= 1)
            widest = std::max(widest, double(move.width));
    double written{0.};
    for (const auto &[layer, path] : of_layer)
        for (const Move &move : path)
            written = std::max(written, double(move.width));
    INFO("widest written " << written << " mm, widest of the wall " << widest << " mm");
    // The bead of a link may be somewhat wider, never a multiple.
    CHECK(written <= 1.3 * widest);
    for (const auto &[layer, path] : of_layer) {
        INFO("layer " << layer);
        const double top{path.front().layer_z};
        std::string heights;
        for (const Move &move : path) {
            // One extrusion from start to end.
            REQUIRE(move.run == path.front().run);
            const double length{(move.to - move.from).norm()};
            const double rise{move.z_to - move.z_from};
            // Between the half layer and the layer's height.
            CHECK(std::min(move.z_from, move.z_to) >= top - Height / 2. - ZTolerance);
            CHECK(std::max(move.z_from, move.z_to) <= top + ZTolerance);
            char state{0};
            if (rise > 0.0005)
                state = 'R';
            else if (rise < -0.0005) {
                state = 'F';
                // Never on the outer line: the nozzle falls beside the hole's line.
                CHECK((move.to - centre).norm() < Hole + 0.6);
            } else if (std::abs(move.z_to - top) < ZTolerance)
                state = 'T';
            else if (std::abs(move.z_to - (top - Height / 2.)) < ZTolerance)
                state = 'L';
            if (state != 0 && (heights.empty() || heights.back() != state))
                heights += state;
            if (length > 0.) {
                CHECK(std::abs(rise) / std::hypot(length, rise) * move.f / 60. <= z_speed);
                if (length >= 0.5)
                    CHECK(move.e * PI * filament * filament / 4. / length * move.f / 60. <= 1.005 * Limit);
            }
        }
        INFO(heights);
        CHECK((heights == "LRTFRT" || heights == "LRTFLRT"));
        CHECK(std::abs(path.back().height - Height / 2.) < ZTolerance);
        CHECK(std::abs(path.back().z_to - top) < ZTolerance);
    }

    // The plastic of a layer: that of the hole last, and the reserve on a part of the path.
    const auto plastic = [](const std::string &gcode) {
        std::map<int, double> result;
        for (const Move &move : extrusions_of(gcode))
            if (move.layer >= 1)
                result[move.layer] += move.e;
        return result;
    };
    const auto with{plastic(sliced->gcode)}, without{plastic(last->gcode)};
    double most{0.};
    for (const auto &[layer, e] : with)
        most = std::max(most, std::abs(e / without.at(layer) - 1.));
    WARN("plastic of a layer: " << 100. * most << " % from the hole last");
    CHECK(most <= 0.015);
}

// The thinnest and the thickest layers: every wall is printed, in the new order or with the hole last and counted, and
// the joint reaches as far behind the seam as crossing_span() says of these lines, a length on the internal which is
// told as one on the outer line.
TEST_CASE("Routes crossing: layers of 0.05 and 0.3 mm", "[Routes][Gcode][CrossingOrder]")
{
    const auto height{GENERATE(as<std::string>{}, "0.05", "0.3")};
    INFO(height);
    const auto sliced{slice_mesh(crossing_with("crossing", {{"layer_height", height}, {"min_layer_height", "0.02"},
        {"internal_seam_offset", "50%"}}), thin_ring(15., 1.29, 1.))};
    const Planned planned{sliced->print};
    const Report &report{report_of(planned, *sliced)};
    INFO(causes_of(report));
    REQUIRE(report.routed_layers == layers_of(*sliced) - 1);
    CHECK(report.crossing_layers == report.routed_layers);
    CHECK(report.hole_last.empty());

    // The three lines of the wall of the last layer as sliced: the hole's, the internal, the outer one.
    std::vector<std::pair<double, ExtrusionAttributes>> lines;
    const Layer &layer{*sliced->print.objects().front()->layers().back()};
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters().flatten().entities)
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)})
                lines.emplace_back(std::abs(loop->polygon().area()), loop->paths.front().attributes());
    REQUIRE(lines.size() == 3);
    std::sort(lines.begin(), lines.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
    const auto spacing = [&lines](const std::size_t line) {
        return double(Flow::rounded_rectangle_extrusion_spacing(lines[line].second.width, lines[line].second.height));
    };
    const std::optional<CrossingSpan> span{crossing_span(
        {lines[2].second.mm3_per_mm, lines[1].second.mm3_per_mm, lines[0].second.mm3_per_mm, spacing(2), spacing(1),
            spacing(0), lines[2].second.width, std::stod(height), 1.},
        Shape{5., 3.75, 3., 0., 12.}, 0.15)};
    REQUIRE(span.has_value());
    WARN(height << " mm layers: the joint reaches " << report.crossing_hole_join.mm << " mm behind the seam");
    // The lines are circles round one middle: their lengths are as the roots of their areas.
    CHECK(report.crossing_hole_join.mm == Approx(span->x1 * std::sqrt(lines[2].first / lines[1].first)).margin(0.2));
}

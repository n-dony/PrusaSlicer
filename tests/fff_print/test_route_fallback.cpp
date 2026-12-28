// Continuous routes: when a wall is printed normally.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;

namespace {

Items with(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// A round wall of 10 mm radius at the bottom that grows outwards by `angle` degrees from the vertical:
// solid, or `wall` mm thick.
TriangleMesh cone(const double angle, const double wall = 0., const double height = 4.)
{
    constexpr double bottom_radius{10.};
    const double top_radius{bottom_radius + height * std::tan(angle * PI / 180.)};
    constexpr int segments{180};

    indexed_triangle_set its;
    const auto circle = [&its](const double radius, const double z) {
        for (int i = 0; i < segments; ++i) {
            const double at{2. * PI * i / segments};
            its.vertices.emplace_back(float(radius * std::cos(at)), float(radius * std::sin(at)), float(z));
        }
    };
    circle(bottom_radius, 0.);
    circle(top_radius, height);
    if (wall > 0.) {
        circle(bottom_radius - wall, 0.);
        circle(top_radius - wall, height);
    } else {
        its.vertices.emplace_back(0.f, 0.f, 0.f);
        its.vertices.emplace_back(0.f, 0.f, float(height));
    }
    for (int i = 0; i < segments; ++i) {
        const int next{(i + 1) % segments}, n{segments};
        its.indices.emplace_back(i, next, n + next);
        its.indices.emplace_back(i, n + next, n + i);
        if (wall > 0.) {
            its.indices.emplace_back(2 * n + i, 3 * n + next, 2 * n + next); // inside, facing the axis
            its.indices.emplace_back(2 * n + i, 3 * n + i, 3 * n + next);
            its.indices.emplace_back(i, 2 * n + i, 2 * n + next); // bottom
            its.indices.emplace_back(i, 2 * n + next, next);
            its.indices.emplace_back(n + i, n + next, 3 * n + next); // top
            its.indices.emplace_back(n + i, 3 * n + next, 3 * n + i);
        } else {
            its.indices.emplace_back(2 * n, next, i);
            its.indices.emplace_back(2 * n + 1, n + i, n + next);
        }
    }
    return TriangleMesh{its};
}

// A processed print. No G-code: the routes alone are asked.
std::unique_ptr<Sliced> process(const Items &items, TriangleMesh mesh)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    sliced->print.process();
    return sliced;
}

const PrintObject &object_of(const Sliced &sliced) { return *sliced.print.objects().front(); }

// The layers, by index, that have at least one routed loop.
std::set<std::size_t> routed_layers(const Sliced &sliced, const Planner &planner)
{
    std::set<std::size_t> result;
    for (std::size_t i = 0; i < object_of(sliced).layers().size(); ++i)
        if (route_of(sliced.print, planner, i) != nullptr)
            result.insert(i);
    return result;
}

// The number of layers on which `reason` is counted.
std::size_t layers_with(const Sliced &sliced, const Planner &planner, const Reason reason)
{
    const auto report{planner.reports().find(&object_of(sliced))};
    if (report == planner.reports().end())
        return 0;
    std::size_t result{0};
    for (const auto &[route, of] : report->second)
        if (const auto found{of.normal.find(reason)}; found != of.normal.end())
            result += found->second.first;
    return result;
}

void check_all_routed(const Sliced &sliced)
{
    const Planned planned{sliced.print};
    const std::size_t layers{object_of(sliced).layers().size()};
    CHECK(routed_layers(sliced, planned.planner).size() == layers - 1);
    const Report &report{only_report(planned.planner, &object_of(sliced))};
    CHECK(report.routed_layers == layers - 1);
    CHECK(report.normal.empty());
}

// Every layer above the first is printed normally, for `reason` alone.
void check_all_refused(const Sliced &sliced, const Reason reason)
{
    const Planned planned{sliced.print};
    const std::size_t layers{object_of(sliced).layers().size()};
    CHECK(routed_layers(sliced, planned.planner).empty());
    const Report &report{only_report(planned.planner, &object_of(sliced))};
    CHECK(report.routed_layers == 0);
    CHECK(report.normal.size() == 1);
    CHECK(layers_with(sliced, planned.planner, reason) == layers - 1);
}

// STEP-13. Of the lines of one layer the farthest their centre line is outside the layer below, as a share of the
// width there; below 0: inside. An outer line hangs out by more than half where this is above 0, and an internal one
// does not rest fully where it is above -0.5.
struct Outside
{
    double contour{-1e9}, hole{-1e9}, inner{-1e9}; // the external of the contour, that of a hole, the internal lines
};
Outside outside_of(const Layer &layer)
{
    const AABBTreeLines::LinesDistancer<Linef> below{to_unscaled_linesf(layer.lower_layer->lslices)};
    Outside result;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *island : region->perimeters().entities)
            for (const ExtrusionEntity *entity : dynamic_cast<const ExtrusionEntityCollection &>(*island).entities) {
                const auto &loop{dynamic_cast<const ExtrusionLoop &>(*entity)};
                const bool external{std::any_of(loop.paths.begin(), loop.paths.end(), [](const ExtrusionPath &path) {
                    return path.attributes().perimeter_index == std::uint16_t{0};
                })};
                double &farthest{!external ? result.inner : loop.is_clockwise() ? result.hole : result.contour};
                for (const ExtrusionPath &path : loop.paths)
                    for (const Line &line : path.polyline.lines()) {
                        const Vec2d from{unscaled(line.a)}, along{unscaled(line.b) - from};
                        const int steps{std::max(1, int(std::ceil(along.norm() / 0.2)))};
                        for (int step = 0; step < steps; ++step)
                            farthest = std::max(farthest, below.distance_from_lines<true>(
                                Vec2d{from + along * ((step + .5) / steps)}) / path.width());
                    }
            }
    return result;
}

// What every layer above the first has: the outer line of the contour, over air by `least` to `most` of its width,
// and the internal lines resting fully on the layer below, or not.
void require_outside(const Sliced &sliced, const double least, const double most, const bool inner_rests)
{
    const auto layers{object_of(sliced).layers()};
    for (std::size_t i = 1; i < layers.size(); ++i) {
        const Outside of{outside_of(*layers[i])};
        INFO("layer " << i << ", outer over air " << .5 + of.contour << ", inner " << of.inner);
        REQUIRE(.5 + of.contour > least);
        REQUIRE(.5 + of.contour < most);
        REQUIRE((of.inner <= -0.5) == inner_rests);
    }
}

const std::vector<std::string> half_heights{"half_height", "half_height_half_loops"};

const Items speed_on{{"enable_dynamic_overhang_speeds", "1"}};
// Fan values that would act on the 45 degree cone.
const Items fan_on{{"enable_dynamic_fan_speeds", "1"}, {"overhang_fan_speed_0", "100"},
                   {"overhang_fan_speed_1", "100"}, {"overhang_fan_speed_2", "80"}, {"overhang_fan_speed_3", "60"}};

} // namespace

TEST_CASE("Routes fallback: a 45 degree cone and the dynamic overhang options", "[Routes][Fallback]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const Items base{{"perimeter_generator", generator}};
        // Half of the bead hangs over: no bridge role, and the centre line stays on the layer below. The options
        // slow and fan the route (GCodeGenerator); they never keep a wall out of it.
        for (const Items &options : {Items{}, speed_on, fan_on, with(speed_on, fan_on)}) {
            check_all_routed(*process(with(base, options), cone(45.)));
            check_all_routed(*process(with(base, options), make_cylinder(10., 2.)));
            // Real geometry does.
            check_all_refused(*process(with(base, options), cone(60.)), Reason::Overhang);
        }
    }
}

TEST_CASE("Routes fallback: overhanging walls of which the outer line comes first are counted",
          "[Routes][Fallback]")
{
    const auto counted = [](const Items &items, const TriangleMesh &mesh) {
        const auto sliced{process(items, mesh)};
        const Planned planned{sliced->print};
        const Report &report{only_report(planned.planner, &object_of(*sliced))};
        CHECK(report.routed_layers == object_of(*sliced).layers().size() - 1);
        CHECK((report.overhang_layers == 0 || report.overhang_layers == report.routed_layers));
        CHECK(report.overhang_z == Approx(report.overhang_layers == 0 ? 0. : 0.4));
        return report.overhang_layers > 0;
    };
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"}) {
            INFO(generator << ", " << route);
            const Items base{{"perimeter_generator", generator}, {"continuous_route", route}};
            const bool outer_first{route == "half_loops" || route == "one_crossing"};
            CHECK(counted(with(base, speed_on), cone(45.)) == outer_first);
            CHECK(counted(with(base, fan_on), cone(45.)) == outer_first);
            CHECK_FALSE(counted(with(base, with(speed_on, fan_on)), make_cylinder(10., 2.)));
            CHECK_FALSE(counted(base, cone(45.)));
        }
}

TEST_CASE("Routes fallback: an external centre line outside the layer below", "[Routes][Fallback]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const Items base{{"perimeter_generator", generator}};
        // 70 degrees: a bridge role. 60 degrees: the centre line is outside, but by less than half a
        // nozzle, so there is no bridge role. Without overhang detection there is never one.
        check_all_refused(*process(base, cone(70.)), Reason::Overhang);
        check_all_refused(*process(base, cone(60.)), Reason::Overhang);
        check_all_refused(*process(with(base, {{"overhangs", "0"}}), cone(70.)), Reason::Overhang);
        check_all_routed(*process(with(base, {{"overhangs", "0"}}), cone(45.)));
    }
}

TEST_CASE("Routes fallback: in both Half heights an outer line hanging out up to the largest overhang is routed",
          "[Routes][Fallback]")
{
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string &route : half_heights) {
            INFO(generator << ", " << route);
            const Items base{{"perimeter_generator", generator}, {"continuous_route", route}};
            // 55 degrees: 63 % of the outer line over air, the inner lines on the layer below.
            const auto routed{process(base, cone(55.))};
            require_outside(*routed, 0.6, 0.7, true);
            // Dynamic overhang speed and fan change nothing about which walls are routed.
            for (const Items &options : {Items{}, speed_on, fan_on, with(speed_on, fan_on)})
                check_all_routed(*process(with(base, options), cone(55.)));
            // 50 % is the rule of before: the centre line stays on the layer below.
            check_all_refused(*process(with(base, {{"continuous_route_max_overhang", "50%"}}), cone(55.)),
                Reason::Overhang);

            // 60 degrees: 77 %. Above the default of 75 %, below 80 %.
            const auto steeper{process(base, cone(60.))};
            require_outside(*steeper, 0.75, 0.8, true);
            check_all_refused(*steeper, Reason::Overhang);
            check_all_routed(*process(with(base, {{"continuous_route_max_overhang", "80%"}}), cone(60.)));
        }
}

TEST_CASE("Routes fallback: an inner line over air and a bridge line stay refused at any largest overhang",
          "[Routes][Fallback]")
{
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string &route : half_heights) {
            INFO(generator << ", " << route);
            const Items base{{"perimeter_generator", generator}, {"continuous_route", route},
                {"continuous_route_max_overhang", "100%"}};
            // 65 degrees without bridge detection: the outer line is within 100 %, the inner line beside it does
            // not rest.
            const auto steep{process(with(base, {{"overhangs", "0"}}), cone(65.))};
            require_outside(*steep, 0.9, 1., false);
            check_all_refused(*steep, Reason::Overhang);
            // 70 degrees: the outer line has the bridge role.
            const auto bridged{process(base, cone(70.))};
            for (std::size_t i = 1; i < object_of(*bridged).layers().size(); ++i) {
                INFO("layer " << i);
                bool bridge{false};
                for (const LayerRegion *region : object_of(*bridged).layers()[i]->regions())
                    for (const ExtrusionEntity *island : region->perimeters().entities)
                        for (const ExtrusionEntity *entity :
                            dynamic_cast<const ExtrusionEntityCollection &>(*island).entities)
                            for (const ExtrusionPath &path : dynamic_cast<const ExtrusionLoop &>(*entity).paths)
                                bridge = bridge || path.role().is_bridge();
                REQUIRE(bridge);
            }
            check_all_refused(*bridged, Reason::Overhang);
        }
}

TEST_CASE("Routes fallback: Half loops and One crossing do not read the largest overhang", "[Routes][Fallback]")
{
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string route : {"half_loops", "one_crossing"}) {
            INFO(generator << ", " << route);
            check_all_refused(*process({{"perimeter_generator", generator}, {"continuous_route", route},
                                          {"continuous_route_max_overhang", "100%"}}, cone(55.)),
                Reason::Overhang);
        }
}

TEST_CASE("Routes fallback: a hanging outer line asks the inner lines all round", "[Routes][Fallback]")
{
    // Two squares of 20 mm, one on the other. In the second layer of the lower one a slot of 0.4 mm lies under the
    // first inner line on the left, under no outer line. The upper one is wider by `wider` on the right.
    const auto printed = [](const double wider, const bool slot, const std::string &route) {
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_with({{"continuous_route", route}});
        TriangleMesh mesh{make_cube(20., 20., 1.)};
        TriangleMesh upper{make_cube(20. + wider, 20., 1.)};
        upper.translate(0.f, 0.f, 1.f);
        mesh.merge(upper);
        Test::init_print({mesh}, sliced->print, sliced->model, sliced->config);
        if (slot) {
            const BoundingBoxf3 box{sliced->model.objects.front()->raw_mesh_bounding_box()};
            TriangleMesh cut{make_cube(0.4, 6., 0.2)};
            cut.translate(float(box.min.x() + 0.45), float(box.min.y() + 7.), float(box.min.z() + 0.8));
            sliced->model.objects.front()->add_volume(std::move(cut), ModelVolumeType::NEGATIVE_VOLUME);
            sliced->print.apply(sliced->model, sliced->config);
        }
        sliced->print.process();
        return sliced;
    };
    constexpr std::size_t above{5}; // the first layer of the upper square
    for (const std::string &route : half_heights) {
        INFO(route);
        const auto routed = [](const Sliced &sliced) {
            const Planned planned{sliced.print};
            return route_of(sliced.print, planned.planner, above) != nullptr;
        };
        const auto both{printed(0.3, true, route)};
        const Outside of_both{outside_of(*object_of(*both).layers()[above])};
        REQUIRE(of_both.contour > 0.1); // hangs out on the right
        REQUIRE(of_both.inner > 0.);    // over the slot on the left
        CHECK_FALSE(routed(*both));

        const auto slot_only{printed(0., true, route)};
        const Outside of_slot{outside_of(*object_of(*slot_only).layers()[above])};
        REQUIRE(of_slot.contour <= 0.);
        REQUIRE(of_slot.inner > 0.);
        CHECK(routed(*slot_only));

        const auto wider_only{printed(0.3, false, route)};
        const Outside of_wider{outside_of(*object_of(*wider_only).layers()[above])};
        REQUIRE(of_wider.contour > 0.1);
        REQUIRE(of_wider.inner <= -0.5);
        CHECK(routed(*wider_only));
    }
}

TEST_CASE("Routes fallback: a hanging outer line alone all round is judged with the line beside it at the seam",
          "[Routes][Fallback]")
{
    // A square with a fin of 0.9 mm on its front, which the inner lines do not go into, leaning to the right. The
    // seam is at the rear, where the first inner line is beside the outer one.
    TriangleMesh mesh{make_cube(20., 20., 1.)};
    TriangleMesh fin{make_cube(0.9, 6., 1.)};
    fin.translate(9.55f, -5.f, 0.f);
    mesh.merge(fin);
    Transform3d lean{Transform3d::Identity()};
    lean(0, 2) = std::tan(55. * PI / 180.);
    mesh.transform(lean);
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const Items base{{"perimeter_generator", generator}, {"continuous_route", "half_height"},
            {"seam_position", "rear"}};
        const auto sliced{process(base, mesh)};
        require_outside(*sliced, 0.6, 0.7, true);
        const Planned planned{sliced->print};
        for (std::size_t i = 1; i < object_of(*sliced).layers().size(); ++i) {
            INFO("layer " << i);
            const Route *route{route_of(sliced->print, planned.planner, i)};
            REQUIRE(route != nullptr);
            CHECK(route->all_round == 1);
            CHECK(route->members.size() >= 2);
        }
        CHECK(only_report(planned.planner, &object_of(*sliced)).normal.count(Reason::Overhang) == 0);
        const auto before{process(with(base, {{"continuous_route_max_overhang", "50%"}}), mesh)};
        const Planned as_before{before->print};
        CHECK(routed_layers(*before, as_before.planner).empty());
        CHECK(layers_with(*before, as_before.planner, Reason::Overhang) == object_of(*before).layers().size() - 1);
    }
}

TEST_CASE("Routes fallback: a thin wall of which the hole's outer line hangs out", "[Routes][Fallback]")
{
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string &route : half_heights) {
            INFO(generator << ", " << route);
            const Items base{{"perimeter_generator", generator}, {"continuous_route", route}};
            // A tube of 1.7 mm which narrows: the contour leans inwards, the hole's side over the hole.
            const auto sliced{process(base, cone(-55., 1.7, 1.))};
            const auto layers{object_of(*sliced).layers()};
            const Planned planned{sliced->print};
            for (std::size_t i = 1; i < layers.size(); ++i) {
                const Outside of{outside_of(*layers[i])};
                INFO("layer " << i << ", contour " << of.contour << ", hole " << of.hole << ", inner " << of.inner);
                REQUIRE(of.contour < -0.5);
                REQUIRE(.5 + of.hole > 0.6);
                REQUIRE(.5 + of.hole < 0.7);
                REQUIRE(of.inner <= -0.5);
                const Route *path{route_of(sliced->print, planned.planner, i)};
                REQUIRE(path != nullptr);
                CHECK(std::count_if(path->members.begin(), path->members.end(), [](const ExtrusionLoop *loop) {
                          return loop->paths.front().role().is_external();
                      }) == 2);
            }
            check_all_refused(*process(with(base, {{"continuous_route_max_overhang", "50%"}}), cone(-55., 1.7, 1.)),
                Reason::Overhang);

            // Steeper, the inner line beside the hole's outer line is out too.
            const auto steep{process(with(base, {{"continuous_route_max_overhang", "100%"}, {"overhangs", "0"}}),
                cone(-64.5, 1.7, 1.))};
            for (std::size_t i = 1; i < object_of(*steep).layers().size(); ++i) {
                const Outside of{outside_of(*object_of(*steep).layers()[i])};
                INFO("layer " << i << ", hole " << of.hole << ", inner " << of.inner);
                REQUIRE(.5 + of.hole < 1.);
                REQUIRE(of.inner > -0.5);
            }
            check_all_refused(*steep, Reason::Overhang);
        }
}

TEST_CASE("Routes fallback: the largest overhang of a modifier decides in it only", "[Routes][Fallback]")
{
    // Two walls of 55 degrees side by side in one object; a modifier holds the right one.
    for (const auto &[of_print, of_modifier] : Items{{"75%", "50%"}, {"50%", "75%"}}) {
        INFO(of_print << " in the print, " << of_modifier << " in the modifier");
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_with({{"continuous_route", "half_height"},
            {"continuous_route_max_overhang", of_print}});
        TriangleMesh mesh{cone(55., 0., 1.)};
        TriangleMesh second{cone(55., 0., 1.)};
        second.translate(30.f, 0.f, 0.f);
        mesh.merge(second);
        Test::init_print({mesh}, sliced->print, sliced->model, sliced->config);
        const BoundingBoxf3 box{sliced->model.objects.front()->raw_mesh_bounding_box()};
        TriangleMesh modifier{make_cube(26., 26., 2.)};
        modifier.translate(float(box.max.x() - 24.5), float(box.center().y() - 13.), float(box.min.z() - 0.5));
        ModelVolume *volume{
            sliced->model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER)};
        volume->config.set_deserialize_strict("continuous_route_max_overhang", of_modifier);
        sliced->print.apply(sliced->model, sliced->config);
        sliced->print.process();

        const Planned planned{sliced->print};
        const PrintObject &object{object_of(*sliced)};
        for (std::size_t i = 1; i < object.layers().size(); ++i) {
            INFO("layer " << i);
            std::size_t walls{0};
            for (const LayerRegion *region : object.layers()[i]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities) {
                    const auto &island{dynamic_cast<const ExtrusionEntityCollection &>(*entity)};
                    const bool right{unscaled(island.entities.front()->first_point()).x() > 0.};
                    const bool found{std::any_of(island.entities.begin(), island.entities.end(),
                        [&planned](const ExtrusionEntity *loop) { return planned.planner.find(loop) != nullptr; })};
                    ++walls;
                    CHECK(found == (right == (of_modifier == "75%")));
                }
            CHECK(walls == 2);
        }
    }
}

TEST_CASE("Routes fallback: a horizontal hole makes only its layers normal", "[Routes][Fallback]")
{
    // A cylinder of 10 mm height with a hole of 3 mm radius along X, its axis at z = 5. Its wall is
    // unsupported where the hole closes at the top.
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with({});
    Test::init_print({make_cylinder(10., 10.)}, sliced->print, sliced->model, sliced->config);
    TriangleMesh hole{make_cylinder(3., 30.)};
    hole.rotate_y(float(PI / 2.));
    // The object was centred on the bed by init_print; the hole is added in the same frame.
    const BoundingBoxf3 box{sliced->model.objects.front()->raw_mesh_bounding_box()};
    hole.translate(float(box.center().x() - 15.), float(box.center().y()), float(box.min.z() + 5.));
    sliced->model.objects.front()->add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
    sliced->print.apply(sliced->model, sliced->config);
    sliced->print.process();

    const Planned planned{sliced->print};
    const std::set<std::size_t> routed{routed_layers(*sliced, planned.planner)};
    const auto layers{object_of(*sliced).layers()};
    std::size_t refused_at_top{0};
    for (std::size_t i = 1; i < layers.size(); ++i) {
        const double z{layers[i]->print_z};
        INFO("layer " << i << " at " << z);
        // Below the hole and above its top the wall is whole.
        if (z < 2. || z > 8.4)
            CHECK(routed.count(i) == 1);
        else if (z > 7.6)
            refused_at_top += routed.count(i) == 0;
    }
    CHECK(refused_at_top > 0);
    CHECK(layers_with(*sliced, planned.planner, Reason::Overhang) > 0);
    CHECK(layers_with(*sliced, planned.planner, Reason::Overhang) < 5);
}

TEST_CASE("Routes fallback: a bridged layer is printed normally", "[Routes][Fallback]")
{
    const auto sliced{process({}, Test::mesh(Test::TestMesh::bridge))};
    const Planned planned{sliced->print};
    const std::set<std::size_t> routed{routed_layers(*sliced, planned.planner)};
    const auto layers{object_of(*sliced).layers()};
    CHECK(layers_with(*sliced, planned.planner, Reason::Overhang) == 1);
    for (std::size_t i = 1; i < layers.size(); ++i) {
        const double bottom{layers[i]->print_z - layers[i]->height};
        INFO("layer " << i << " at " << layers[i]->print_z);
        // The first layer over the gap starts at z = 5.
        if (std::abs(bottom - 5.) < 0.1)
            CHECK(routed.count(i) == 0);
    }
    CHECK(routed.size() > layers.size() / 2);
}

TEST_CASE("Routes fallback: what the whole object is refused for", "[Routes][Fallback]")
{
    const auto reasons = [](const Items &items) {
        const auto sliced{process(items, make_cylinder(10., 2.))};
        const PrintRegion &region{object_of(*sliced).printing_region(0)};
        return setting_refusals(choice_from(region.config()), region, object_of(*sliced).config());
    };
    CHECK(reasons({}).empty());
    CHECK(reasons({{"seam_position", "nearest"}}).empty());
    CHECK(reasons({{"first_internal_perimeter_every_layers", "2"}}) == std::vector<Reason>{Reason::Combined});
    CHECK(reasons({{"second_internal_perimeter_every_layers", "2"}}) == std::vector<Reason>{Reason::Combined});
    CHECK(reasons({{"automatic_internal_perimeters_combination", "1"}}) == std::vector<Reason>{Reason::Combined});
    CHECK(reasons({{"external_perimeter_sublayers", "2"}}) == std::vector<Reason>{Reason::SubLayers});
    // Fuzzy skin refuses walls, not the object.
    CHECK(reasons({{"fuzzy_skin", "external"}}).empty());
}

TEST_CASE("Routes fallback: external sub-layers refuse the layers of the height range which asks for them",
          "[Routes][Fallback]")
{
    for (const bool range_on : {true, false}) {
        CAPTURE(range_on);
        // Sub-layers asked by a height range alone, or by the print and switched off by the range.
        Sliced sliced;
        sliced.config = config_with(range_on ? Items{} : Items{{"external_perimeter_sublayers", "2"}});
        sliced.config.set_deserialize_strict("perimeter_generator", "arachne");
        Test::init_print({make_cylinder(10., 6.)}, sliced.print, sliced.model, sliced.config);
        ModelConfig &range{sliced.model.objects.front()->layer_config_ranges[{2., 4.}]};
        range.set_deserialize_strict("layer_height", "0.2");
        range.set_deserialize_strict("external_perimeter_sublayers", range_on ? "2" : "1");
        sliced.print.apply(sliced.model, sliced.config);
        sliced.print.process();

        const Planned planned{sliced.print};
        const std::set<std::size_t> routed{routed_layers(sliced, planned.planner)};
        std::size_t inside{0};
        for (std::size_t i = 1; i < object_of(sliced).layers().size(); ++i) {
            const Layer &layer{*object_of(sliced).layers()[i]};
            const bool in_range{layer.slice_z > 2. && layer.slice_z < 4.};
            inside += in_range;
            INFO(layer.slice_z);
            CHECK(routed.count(i) == (in_range == range_on ? 0 : 1));
        }
        CHECK(layers_with(sliced, planned.planner, Reason::SubLayers) ==
              (range_on ? inside : object_of(sliced).layers().size() - 1 - inside));
    }
}

TEST_CASE("Routes fallback: a move limit below 0 in a height range stops slicing and refuses its walls",
          "[Routes][Fallback]")
{
    for (const auto &[key, label] : Items{{"continuous_route_max_seam_move", "'Continuous route: seam move limit'"},
             {"continuous_route_max_step_move", "'Continuous route: hidden step limit'"}}) {
        for (const std::string value : {"-1", "0", "10"}) {
            INFO(key << " = " << value);
            Sliced sliced;
            sliced.config = config_with({});
            Test::init_print({make_cylinder(10., 4.)}, sliced.print, sliced.model, sliced.config);
            ModelConfig &range{sliced.model.objects.front()->layer_config_ranges[{1., 3.}]};
            range.set_deserialize_strict("layer_height", "0.2");
            range.set_deserialize_strict(key, value);
            sliced.print.apply(sliced.model, sliced.config);
            const std::string error{sliced.print.validate()};
            INFO(error);
            CHECK(Test::contains(error, label) == (value == "-1"));
            CHECK(error.empty() == (value != "-1"));

            // Were it sliced all the same, as by a program which does not ask, the range has no route.
            const PrintObject &object{object_of(sliced)};
            std::size_t refused{0};
            for (const PrintRegion &region : object.all_regions())
                refused += setting_refusals(choice_from(region.config()), region, object.config()) ==
                    std::vector<Reason>{Reason::BadValue};
            CHECK(refused == (value == "-1" ? 1 : 0));
        }
    }
}

TEST_CASE("Routes fallback: a largest overhang outside its limits in a height range stops slicing", "[Routes][Fallback]")
{
    for (const std::string value : {"49%", "50%", "100%", "101%"}) {
        INFO(value);
        const bool bad{value == "49%" || value == "101%"};
        Sliced sliced;
        sliced.config = config_with({});
        Test::init_print({make_cylinder(10., 4.)}, sliced.print, sliced.model, sliced.config);
        ModelConfig &range{sliced.model.objects.front()->layer_config_ranges[{1., 3.}]};
        range.set_deserialize_strict("layer_height", "0.2");
        range.set_deserialize_strict("continuous_route_max_overhang", value);
        sliced.print.apply(sliced.model, sliced.config);
        const std::string error{sliced.print.validate()};
        INFO(error);
        CHECK(Test::contains(error, "'Continuous route: largest overhang'") == bad);
        CHECK(error.empty() != bad);

        // Were it sliced all the same, the range has no route.
        const PrintObject &object{object_of(sliced)};
        std::size_t refused{0};
        for (const PrintRegion &region : object.all_regions())
            refused += setting_refusals(choice_from(region.config()), region, object.config()) ==
                std::vector<Reason>{Reason::BadValue};
        CHECK(refused == (bad ? 1 : 0));
    }
}

TEST_CASE("Routes fallback: a fine tuning value outside its limits in a height range stops slicing",
          "[Routes][Fallback][Tuning]")
{
    for (const std::string value : {"0.09", "0.1", "1", "1.1"}) {
        INFO(value);
        const bool bad{value == "0.09" || value == "1.1"};
        Sliced sliced;
        sliced.config = config_with({});
        Test::init_print({make_cylinder(10., 4.)}, sliced.print, sliced.model, sliced.config);
        ModelConfig &range{sliced.model.objects.front()->layer_config_ranges[{1., 3.}]};
        range.set_deserialize_strict("layer_height", "0.2");
        range.set_deserialize_strict("continuous_route_ramp_step", value);
        sliced.print.apply(sliced.model, sliced.config);
        const std::string error{sliced.print.validate()};
        INFO(error);
        CHECK(Test::contains(error, "'Continuous route: ramp piece length': 0.1 to 1") == bad);
        CHECK(error.empty() != bad);

        // Were it sliced all the same, the range has no route.
        const PrintObject &object{object_of(sliced)};
        std::size_t refused{0};
        for (const PrintRegion &region : object.all_regions())
            refused += setting_refusals(choice_from(region.config()), region, object.config()) ==
                std::vector<Reason>{Reason::BadValue};
        CHECK(refused == (bad ? 1 : 0));
    }
}

TEST_CASE("Routes fallback: fuzzy skin refuses the walls that have it", "[Routes][Fallback]")
{
    check_all_refused(*process({{"fuzzy_skin", "external"}, {"fuzzy_skin_thickness", "0.05"}},
        make_cylinder(10., 2.)), Reason::FuzzySkin);

    // Two walls side by side in one object; a modifier gives one of them fuzzy skin.
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with({{"fuzzy_skin_thickness", "0.05"}});
    TriangleMesh mesh{make_cylinder(6., 2.)};
    TriangleMesh second{make_cylinder(6., 2.)};
    second.translate(20.f, 0.f, 0.f);
    mesh.merge(second);
    Test::init_print({mesh}, sliced->print, sliced->model, sliced->config);
    const BoundingBoxf3 box{sliced->model.objects.front()->raw_mesh_bounding_box()};
    TriangleMesh modifier{make_cube(16., 16., 4.)};
    modifier.translate(float(box.max.x() - 14.), float(box.center().y() - 8.), float(box.min.z() - 1.));
    ModelVolume *volume{sliced->model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER)};
    volume->config.set_deserialize_strict("fuzzy_skin", "external");
    sliced->print.apply(sliced->model, sliced->config);
    sliced->print.process();

    const Planned planned{sliced->print};
    const PrintObject &object{object_of(*sliced)};
    const std::size_t layers{object.layers().size()};
    for (std::size_t i = 1; i < layers; ++i) {
        INFO("layer " << i);
        std::size_t walls{0}, routed{0};
        for (const LayerRegion *region : object.layers()[i]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
                    ++walls;
                    const bool found{std::any_of(island->entities.begin(), island->entities.end(),
                        [&planned](const ExtrusionEntity *loop) { return planned.planner.find(loop) != nullptr; })};
                    // The plain wall is the one on the left.
                    if (found)
                        CHECK(unscaled(island->entities.front()->first_point()).x() < 0.);
                    routed += found;
                }
        CHECK(walls == 2);
        CHECK(routed == 1);
    }
    CHECK(layers_with(*sliced, planned.planner, Reason::FuzzySkin) == layers - 1);
}

TEST_CASE("Routes fallback: a 4 mm tube has no room", "[Routes][Fallback]")
{
    // The external loop is about 11 mm long: too short for the joints of the default link.
    const auto sliced{process({}, make_cylinder(2., 2.))};
    const Planned planned{sliced->print};
    const std::size_t layers{object_of(*sliced).layers().size()};
    CHECK(routed_layers(*sliced, planned.planner).empty());
    // build() can refuse overlapping links, which the planner reports as a corner (review, FINDING-04).
    CHECK(layers_with(*sliced, planned.planner, Reason::NoRoom) +
          layers_with(*sliced, planned.planner, Reason::Corner) == layers - 1);
}

TEST_CASE("Routes fallback: an innermost perimeter too short for the links is left out of the path",
          "[Routes][Fallback]")
{
    // Twelve perimeters fill the cube to its centre, and the innermost loop is about 3.3 mm long: with the
    // seam at some places of it, the two halves of a 5 mm link take more than a lap.
    const auto sliced{process({{"continuous_route", "half_height"}, {"perimeters", "12"}, {"layer_height", "0.15"},
        {"first_layer_height", "0.15"}, {"seam_position", "random"}}, make_cube(10.47, 10.47, 6.))};
    const Planned planned{sliced->print};
    // STEP-44: no layer loses its path for it. The line which is left out has no room inside it: it is a filler,
    // printed once, after the lowered moves (STEP-47).
    CHECK(layers_with(*sliced, planned.planner, Reason::NoRoom) == 0);
    std::size_t shortened{0};
    for (std::size_t i = 1; i < object_of(*sliced).layers().size(); ++i) {
        for (const LayerRegion *region : object_of(*sliced).layers()[i]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
                    std::size_t members{0}, left_out{0};
                    for (const ExtrusionEntity *loop : island->entities) {
                        if (planned.planner.find(loop) != nullptr) {
                            ++members;
                            continue;
                        }
                        ++left_out;
                        CHECK_FALSE(planned.planner.in_halves(loop));
                    }
                    CHECK(members >= 2);
                    if (left_out > 0)
                        ++shortened;
                }
    }
    CHECK(shortened > 0);
}

TEST_CASE("Routes fallback: refused walls are left to today's code", "[Routes][Fallback][Gcode]")
{
    const auto body = [](const Items &items, const TriangleMesh &mesh) {
        return body_of(slice_mesh(config_with(items), mesh)->gcode);
    };
    const Items off{{"continuous_route", "off"}};
    SECTION("combined perimeters") {
        const Items combining{{"first_internal_perimeter_every_layers", "2"},
                              {"second_internal_perimeter_every_layers", "2"}};
        CHECK(body(combining, make_cylinder(10., 2.)) == body(with(combining, off), make_cylinder(10., 2.)));
    }
    SECTION("every wall outside the layer below") {
        const Items dynamic{with(speed_on, fan_on)};
        CHECK(body(dynamic, cone(60.)) == body(with(dynamic, off), cone(60.)));
    }
    SECTION("every wall past a largest overhang of 50 %") {
        const Items half_height{{"continuous_route", "half_height"}, {"continuous_route_max_overhang", "50%"}};
        CHECK(body(half_height, cone(55.)) == body(with(half_height, off), cone(55.)));
    }
    SECTION("fuzzy skin") {
        // The random numbers of fuzzy skin start anew with each slice of a fresh process only, so the
        // walls are compared by their count, not by their points.
        const auto fuzzy{slice_mesh(config_with({{"fuzzy_skin", "external"}}), make_cylinder(10., 2.))};
        const Planned planned{fuzzy->print};
        CHECK(routed_layers(*fuzzy, planned.planner).empty());
    }
}

TEST_CASE("Routes fallback: the internal seam offset of a height range decides the routes of its layers",
          "[Routes][Fallback]")
{
    for (const bool on_in_range : {true, false}) {
        CAPTURE(on_in_range);
        // Switched on by a height range alone, or set by the print and switched off by the range.
        Sliced sliced;
        sliced.config = config_with({{"internal_seam_offset", on_in_range ? "0" : "50%"}});
        Test::init_print({make_cylinder(10., 6.)}, sliced.print, sliced.model, sliced.config);
        ModelConfig &range{sliced.model.objects.front()->layer_config_ranges[{2., 4.}]};
        range.set_deserialize_strict("layer_height", "0.2");
        range.set_deserialize_strict("internal_seam_offset", on_in_range ? "50%" : "0");
        sliced.print.apply(sliced.model, sliced.config);
        sliced.print.process();

        const Planned planned{sliced.print};
        const std::set<std::size_t> routed{routed_layers(sliced, planned.planner)};
        std::size_t inside{0};
        for (std::size_t i = 1; i < object_of(sliced).layers().size(); ++i) {
            const Layer &layer{*object_of(sliced).layers()[i]};
            const bool in_range{layer.slice_z > 2. && layer.slice_z < 4.};
            inside += in_range;
            INFO(layer.slice_z);
            CHECK(routed.count(i) == (in_range == on_in_range ? 1 : 0));
        }
        CHECK(layers_with(sliced, planned.planner, Reason::NoOffset) ==
              (on_in_range ? object_of(sliced).layers().size() - 1 - inside : inside));
    }
}

TEST_CASE("Routes fallback: an internal seam offset below 0 in a height range stops slicing", "[Routes][Fallback]")
{
    for (const std::string value : {"-1", "0", "10%"}) {
        INFO(value);
        Sliced sliced;
        sliced.config = config_with({});
        Test::init_print({make_cylinder(10., 4.)}, sliced.print, sliced.model, sliced.config);
        ModelConfig &range{sliced.model.objects.front()->layer_config_ranges[{1., 3.}]};
        range.set_deserialize_strict("layer_height", "0.2");
        range.set_deserialize_strict("internal_seam_offset", value);
        sliced.print.apply(sliced.model, sliced.config);
        const std::string error{sliced.print.validate()};
        INFO(error);
        CHECK(Test::contains(error, "Internal seam offset") == (value == "-1"));
    }
}

// The crossing order of a thin wall starts its hole's line low and lays the internal's thread beside it: neither may
// hang out by more than half. A round wall of three lines, upright and leaning so far inwards that the hole's line does.
TEST_CASE("Crossing order: a wall which hangs out on the hole side does not take it", "[Routes][HalfHeight][CrossingOrder]")
{
    for (const double lean : {0., -62.}) {
        CAPTURE(lean);
        const auto sliced{process({{"layer_height", "0.15"}, {"first_layer_height", "0.15"},
            {"external_perimeter_extrusion_width", "0.5"}, {"perimeter_extrusion_width", "0.5"},
            {"perimeter_generator", "arachne"}}, cone(lean, 1.44, 1.5))};
        const Layer &layer{*object_of(*sliced).layers()[5]};

        const ExtrusionLoop *outer{nullptr}, *internal{nullptr}, *hole{nullptr};
        std::size_t lines{0};
        for (const LayerRegion *region : layer.regions())
            for (const ExtrusionEntity *island : region->perimeters().entities)
                for (const ExtrusionEntity *entity :
                     dynamic_cast<const ExtrusionEntityCollection &>(*island).entities) {
                    const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)};
                    REQUIRE(loop != nullptr);
                    ++lines;
                    if (loop->paths.front().attributes().perimeter_index == std::uint16_t{0})
                        (loop->is_clockwise() ? hole : outer) = loop;
                    else
                        internal = loop;
                }
        REQUIRE(lines == 3);
        REQUIRE((outer != nullptr && internal != nullptr && hole != nullptr));

        // As the planner will: the hole's line first, all going round the same way.
        std::vector<LoopLine> loops;
        for (const ExtrusionLoop *loop : {hole, internal, outer}) {
            std::vector<Vec2d> points;
            std::vector<ExtrusionAttributes> attributes;
            for (const ExtrusionPath &path : loop->paths)
                for (std::size_t i = points.empty() ? 0 : 1; i < path.polyline.size(); ++i) {
                    if (!points.empty())
                        attributes.push_back(path.attributes());
                    points.push_back(unscaled(path.polyline.points[i]));
                }
            if (loop->is_clockwise()) {
                std::reverse(points.begin(), points.end());
                std::reverse(attributes.begin(), attributes.end());
            }
            loops.push_back(make_loop_line(points, attributes));
        }
        const auto first = [&loops](const std::size_t line) { return loops[line].attributes.front(); };
        const auto spacing_of = [&first](const std::size_t line) {
            return double(Flow::rounded_rectangle_extrusion_spacing(first(line).width, first(line).height));
        };
        const Shape shape{5., 3.75, 3., 0., 12.};
        const std::optional<CrossingSpan> span{crossing_span({first(2).mm3_per_mm, first(1).mm3_per_mm,
            first(0).mm3_per_mm, spacing_of(2), spacing_of(1), spacing_of(0), first(2).width, first(2).height,
            NozzleFlatDiameter}, shape, 0.15)};
        REQUIRE(span.has_value());

        const bool hangs{hangs_past_half(*hole, layer) || hangs_past_half(*internal, layer)};
        CHECK(hangs == (lean != 0.));
        CHECK_FALSE(hangs_past_half(*outer, layer));
        const std::optional<CrossingUnfit> unfit{crossing_unfit(loops, *span, shape, 0., hangs)};
        CHECK(unfit == (lean != 0. ? std::optional{CrossingUnfit::HangsOut} : std::nullopt));
    }
}

TEST_CASE("Routes fallback: how long an outer line may hang out in one stretch is a value",
    "[Routes][Fallback][Tuning]")
{
    Items items{{"perimeter_generator", "classic"}, {"continuous_route", "half_height"}};
    const auto sliced{process(with(items, speed_on), cone(60.))};
    const Layer &layer{*object_of(*sliced).layers()[5]};
    const PrintRegion &region{layer.regions().front()->region()};

    // The wall of the layer: its loops, the innermost one first.
    Wall wall;
    for (const ExtrusionEntity *island : layer.regions().front()->perimeters().entities)
        for (const ExtrusionEntity *entity : dynamic_cast<const ExtrusionEntityCollection &>(*island).entities)
            wall.loops.push_back(dynamic_cast<const ExtrusionLoop *>(entity));
    std::sort(wall.loops.begin(), wall.loops.end(),
        [](const ExtrusionLoop *a, const ExtrusionLoop *b) { return a->length() < b->length(); });
    wall.all_round = wall.loops.size();

    // The outer line of this cone hangs out all round, about 69 mm in one stretch.
    WallChoice choice{choice_from(region.config())};
    CHECK(wall_refusal(wall, layer, choice) == std::optional{Reason::Overhang});
    CHECK(hangs_past_half(*wall.loops.back(), layer));
    CHECK(outer_line_hangs_over(wall, layer, region));
    choice.tuning.max_overhang_length = 1000.;
    CHECK_FALSE(wall_refusal(wall, layer, choice));
    CHECK_FALSE(hangs_past_half(*wall.loops.back(), layer, 1000.));
    CHECK_FALSE(outer_line_hangs_over(wall, layer, region, 1000.));

    // A line which leaves the layer below for 0.6 mm in all.
    const BoundingBox below{get_extents(layer.lower_layer->lslices)};
    const double radius{unscaled(below.size().x()) / 2.};
    const auto at = [&below](const double x, const double y) {
        return Point{below.center().x() + scaled<coord_t>(x), below.center().y() + scaled<coord_t>(y)};
    };
    const ExtrusionPath path{
        Polyline{at(radius - 0.3, 0.), at(radius + 0.1, 0.), at(radius + 0.1, 0.4), at(radius - 0.3, 0.4)},
        ExtrusionAttributes{ExtrusionRole::ExternalPerimeter, ExtrusionFlow{0.08, 0.45f, 0.2f}}};
    CHECK_FALSE(hangs_past_half(path, layer));
    CHECK(hangs_past_half(path, layer, 0.3));
    CHECK(hangs_past_half(path, layer, 0.));
}

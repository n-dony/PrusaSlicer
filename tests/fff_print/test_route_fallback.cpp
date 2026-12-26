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

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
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

// A round solid of 4 mm height, 10 mm radius at the bottom, that grows outwards by `angle` degrees
// from the vertical.
TriangleMesh cone(const double angle)
{
    constexpr double bottom_radius{10.};
    constexpr double height{4.};
    const double top_radius{bottom_radius + height * std::tan(angle * PI / 180.)};
    constexpr int segments{180};

    indexed_triangle_set its;
    for (const auto &[radius, z] : {std::pair{bottom_radius, 0.}, std::pair{top_radius, height}})
        for (int i = 0; i < segments; ++i) {
            const double at{2. * PI * i / segments};
            its.vertices.emplace_back(float(radius * std::cos(at)), float(radius * std::sin(at)), float(z));
        }
    its.vertices.emplace_back(0.f, 0.f, 0.f);
    its.vertices.emplace_back(0.f, 0.f, float(height));
    for (int i = 0; i < segments; ++i) {
        const int next{(i + 1) % segments};
        its.indices.emplace_back(i, next, segments + next);
        its.indices.emplace_back(i, segments + next, segments + i);
        its.indices.emplace_back(2 * segments, next, i);
        its.indices.emplace_back(2 * segments + 1, segments + i, segments + next);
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
        // Half of the bead hangs over: no bridge role, and the centre line stays on the layer below.
        check_all_routed(*process(base, cone(45.)));
        check_all_refused(*process(with(base, speed_on), cone(45.)), Reason::Overhang);
        check_all_refused(*process(with(base, fan_on), cone(45.)), Reason::Overhang);
        check_all_refused(*process(with(with(base, speed_on), fan_on), cone(45.)), Reason::Overhang);
    }
}

TEST_CASE("Routes fallback: only an overhang speed or fan that acts refuses a wall", "[Routes][Fallback]")
{
    // With one of the options on every perimeter path has overhang attributes: a plain cylinder.
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const Items base{{"perimeter_generator", generator}};
        check_all_routed(*process(with(base, speed_on), make_cylinder(10., 2.)));
        check_all_routed(*process(with(base, fan_on), make_cylinder(10., 2.)));
        check_all_routed(*process(with(with(base, speed_on), fan_on), make_cylinder(10., 2.)));
    }
    SECTION("sharp corners of vertical walls act on nothing") {
        const auto routed_with = [](const Items &items) {
            const auto sliced{process(items, make_cube(20., 20., 2.))};
            const Planned planned{sliced->print};
            return routed_layers(*sliced, planned.planner);
        };
        const std::set<std::size_t> without{routed_with({})};
        CHECK_FALSE(without.empty());
        CHECK(routed_with(with(speed_on, fan_on)) == without);
    }
    SECTION("fan values of 0 raise no fan") {
        check_all_routed(*process({{"enable_dynamic_fan_speeds", "1"}}, cone(45.)));
    }
    SECTION("an overhang speed above the route's speed slows nothing") {
        check_all_routed(*process(with(speed_on, {{"external_perimeter_speed", "10"}}), cone(45.)));
    }
    SECTION("percentages are of the external speed") {
        const Items percent{{"overhang_speed_0", "50%"}, {"overhang_speed_1", "50%"},
                            {"overhang_speed_2", "50%"}, {"overhang_speed_3", "50%"}};
        check_all_refused(*process(with(speed_on, percent), cone(45.)), Reason::Overhang);
    }
    SECTION("automatic speeds are taken at their limit") {
        const Items automatic{{"external_perimeter_speed", "0"}, {"first_internal_perimeter_speed", "0"},
                              {"second_internal_perimeter_speed", "0"}, {"perimeter_speed", "0"},
                              {"max_print_speed", "100"}};
        check_all_refused(*process(with(speed_on, automatic), cone(45.)), Reason::Overhang);
        check_all_routed(*process(with(speed_on, automatic), make_cylinder(10., 2.)));
    }
}

TEST_CASE("Routes fallback: an overhang slowdown below 5 percent of the route speed refuses nothing",
          "[Routes][Fallback]")
{
    // The external of the 45 degree cone lies far enough out to be printed at the overhang speed itself
    // when all four of them are equal. The route speed is that of the external, 30 mm/s: 28.6 is 4.7 %
    // slower, 28.4 is 5.3 % slower.
    const auto speeds = [](const std::string &value) {
        return with(speed_on, {{"overhang_speed_0", value}, {"overhang_speed_1", value},
                               {"overhang_speed_2", value}, {"overhang_speed_3", value}});
    };
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const Items base{{"perimeter_generator", generator}};
        check_all_routed(*process(with(base, speeds("28.6")), cone(45.)));
        check_all_refused(*process(with(base, speeds("28.4")), cone(45.)), Reason::Overhang);
        // The fan has no such allowance: with it raised, the small slowdown does not help.
        check_all_refused(*process(with(with(base, speeds("28.6")), fan_on), cone(45.)), Reason::Overhang);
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
        return setting_refusals(choice_from(region.config()), region, object_of(*sliced));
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
    SECTION("every wall of an overhanging object") {
        const Items dynamic{with(speed_on, fan_on)};
        CHECK(body(dynamic, cone(45.)) == body(with(dynamic, off), cone(45.)));
    }
    SECTION("fuzzy skin") {
        // The random numbers of fuzzy skin start anew with each slice of a fresh process only, so the
        // walls are compared by their count, not by their points.
        const auto fuzzy{slice_mesh(config_with({{"fuzzy_skin", "external"}}), make_cylinder(10., 2.))};
        const Planned planned{fuzzy->print};
        CHECK(routed_layers(*fuzzy, planned.planner).empty());
    }
}

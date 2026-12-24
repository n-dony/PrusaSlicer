// Continuous routes: planner and table of routes.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <boost/variant.hpp>

#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "route_joint.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

using Items = std::vector<std::pair<std::string, std::string>>;

DynamicPrintConfig config_with(const Items &items)
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config_with({
        {"perimeters", "3"},
        {"layer_height", "0.2"},
        {"first_layer_height", "0.2"},
        {"nozzle_diameter", "0.4"},
        {"perimeter_extrusion_width", "0.45"},
        {"external_perimeter_extrusion_width", "0.45"},
        {"first_layer_extrusion_width", "0.45"},
        {"top_one_perimeter_type", "none"},
        {"fill_density", "0"},
        {"skirts", "0"},
        {"overhangs", "1"},
        {"seam_position", "aligned"},
        {"continuous_route", "half_loops"},
        {"internal_seam_offset", "50%"},
    })};
    for (const auto &[key, value] : items)
        config.set_deserialize_strict(key, value);
    return config;
}

TriangleMesh cylinder(const double radius = 10.)
{
    return make_cylinder(radius, 2.);
}

// A ring of 2 mm height. 6 mm between the radii give two walls.
TriangleMesh ring(const double outer_radius, const double inner_radius)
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

    constexpr double height{2.};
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

// A processed print. `objects` are per-object settings, by object number.
struct Sliced
{
    Print print;
    Model model;
    DynamicPrintConfig config;

    void apply()
    {
        print.apply(model, config);
        print.process();
    }
};

std::unique_ptr<Sliced> slice_meshes(std::vector<TriangleMesh> meshes, const Items &items,
                                     const std::vector<Items> &objects = {})
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print(std::move(meshes), sliced->print, sliced->model, sliced->config);
    for (std::size_t i = 0; i < objects.size(); ++i)
        for (const auto &[key, value] : objects[i])
            sliced->model.objects[i]->config.set_deserialize_strict(key, value);
    sliced->apply();
    return sliced;
}

std::unique_ptr<Sliced> slice(const TriangleMesh &mesh, const Items &items = {}, const std::vector<Items> &objects = {})
{
    return slice_meshes({mesh}, items, objects);
}

// The seam placer and the planner of one export of a print.
struct Planned
{
    Seams::Placer placer;
    Planner planner;

    Planned(const Print &print) { this->init(print, print.config()); }

    void init(const Print &print, const PrintConfig &config)
    {
        placer = Seams::Placer{};
        placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
        planner.init(print, placer, config, []() {});
    }
};

struct Island
{
    std::size_t layer_index;
    const Layer *layer;
    const LayerRegion *region;
    const ExtrusionEntityCollection *collection;
    std::vector<const ExtrusionLoop *> loops;
};

std::vector<Island> islands(const PrintObject &object)
{
    std::vector<Island> result;
    std::size_t layer_index{0};
    for (const Layer *layer : object.layers()) {
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
                    Island island{layer_index, layer, region, collection, {}};
                    for (const ExtrusionEntity *member : collection->entities)
                        if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(member)})
                            island.loops.push_back(loop);
                    result.push_back(std::move(island));
                }
        ++layer_index;
    }
    return result;
}

std::vector<Island> islands(const Print &print)
{
    return islands(*print.objects().front());
}

// The routes of an object, each once, with their islands.
std::vector<std::pair<Island, const Route *>> routes(const PrintObject &object, const Planner &planner)
{
    std::vector<std::pair<Island, const Route *>> result;
    for (const Island &island : islands(object)) {
        std::set<const Route *> seen;
        for (const ExtrusionLoop *loop : island.loops)
            if (const Route *route{planner.find(loop)}; route != nullptr && seen.insert(route).second)
                result.emplace_back(island, route);
    }
    return result;
}

std::size_t routed_loops(const Print &print, const Planner &planner)
{
    std::size_t count{0};
    for (const PrintObject *object : print.objects())
        for (const Island &island : islands(*object))
            for (const ExtrusionLoop *loop : island.loops)
                count += planner.find(loop) != nullptr;
    return count;
}

// The object is printed normally, and `reason` is counted on every layer above the first.
void check_all_normal(const Print &print, const Planner &planner, const Reason reason)
{
    const PrintObject *object{print.objects().front()};
    CHECK(routed_loops(print, planner) == 0);
    REQUIRE(planner.reports().count(object) == 1);
    const Report &report{planner.reports().at(object)};
    CHECK(report.routed_layers == 0);
    REQUIRE(report.normal.size() == 1);
    REQUIRE(report.normal.count(reason) == 1);
    CHECK(report.normal.at(reason).first == object->layers().size() - 1);
    CHECK(report.normal.at(reason).second == Approx(object->layers()[1]->print_z));
}

std::vector<Vec2d> points_of(const Route &route)
{
    std::vector<Vec2d> points;
    for (const GCode::SmoothPathElement &element : route.path)
        for (const Geometry::ArcWelder::Segment &segment : element.path)
            points.push_back(unscaled(segment.point));
    return points;
}

// Radians turned around the middle of the object, positive counter-clockwise.
double turned(const Route &route)
{
    const std::vector<Vec2d> points{points_of(route)};
    double angle{0.};
    for (std::size_t i = 1; i < points.size(); ++i)
        angle += std::atan2(cross2(points[i - 1], points[i]), points[i - 1].dot(points[i]));
    return angle;
}

bool same_path(const Route &a, const Route &b)
{
    if (a.path.size() != b.path.size())
        return false;
    for (std::size_t i = 0; i < a.path.size(); ++i) {
        if (!(a.path[i].path_attributes == b.path[i].path_attributes) || a.path[i].path.size() != b.path[i].path.size())
            return false;
        for (std::size_t k = 0; k < a.path[i].path.size(); ++k) {
            const Geometry::ArcWelder::Segment &p{a.path[i].path[k]};
            const Geometry::ArcWelder::Segment &q{b.path[i].path[k]};
            if (p.point != q.point || p.height_fraction != q.height_fraction || p.e_fraction != q.e_fraction)
                return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE("Routes planner: a cylinder has one route per layer from the second", "[Routes][Planner]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto sliced{slice(cylinder(), {{"perimeter_generator", generator}})};
        const Planned planned{sliced->print};
        const std::vector<Island> all{islands(sliced->print)};
        const std::size_t layers{sliced->print.objects().front()->layers().size()};
        REQUIRE(all.size() == layers);

        for (const Island &island : all) {
            INFO("layer " << island.layer_index);
            REQUIRE(island.loops.size() == 3);
            const Route *route{planned.planner.find(island.loops.front())};
            if (island.layer_index == 0) {
                for (const ExtrusionLoop *loop : island.loops)
                    CHECK(planned.planner.find(loop) == nullptr);
                continue;
            }
            REQUIRE(route != nullptr);
            for (const ExtrusionLoop *loop : island.loops)
                CHECK(planned.planner.find(loop) == route);
            CHECK(route->members.size() == 3);
            CHECK(std::set<const ExtrusionLoop *>(route->members.begin(), route->members.end()) ==
                  std::set<const ExtrusionLoop *>(island.loops.begin(), island.loops.end()));
            CHECK(route->carrier == island.loops.front());
            CHECK_FALSE(route->path.empty());
            CHECK(route->tightest_bend > 0.);
            CHECK(std::isfinite(route->tightest_bend));
            double thickest{0.};
            for (const ExtrusionLoop *loop : island.loops)
                for (const ExtrusionPath &path : loop->paths)
                    thickest = std::max(thickest, path.mm3_per_mm());
            CHECK(route->max_mm3_per_mm == Approx(thickest));
        }
        CHECK(planned.planner.find(nullptr) == nullptr);

        const PrintObject *object{sliced->print.objects().front()};
        REQUIRE(planned.planner.reports().count(object) == 1);
        const Report &report{planned.planner.reports().at(object)};
        CHECK(report.routed_layers == layers - 1);
        CHECK(report.normal.empty());
    }
}

TEST_CASE("Routes planner: the menu Off and the spiral vase leave the table empty", "[Routes][Planner]")
{
    const auto off{slice(cylinder(), {{"continuous_route", "off"}})};
    const Planned nothing{off->print};
    CHECK(routed_loops(off->print, nothing.planner) == 0);
    CHECK(nothing.planner.reports().empty());

    const auto sliced{slice(cylinder())};
    Planned planned{sliced->print};
    CHECK(routed_loops(sliced->print, planned.planner) > 0);
    PrintConfig vase{sliced->print.config()};
    vase.spiral_vase.value = true;
    planned.init(sliced->print, vase);
    CHECK(routed_loops(sliced->print, planned.planner) == 0);
    CHECK(planned.planner.reports().empty());
}

TEST_CASE("Routes planner: offset 0 prints the object normally", "[Routes][Planner]")
{
    // 100 % is a whole turn of the loop: no offset either.
    for (const std::string offset : {"0", "0%", "100%"}) {
        for (const std::string route : {"half_loops", "one_crossing", "half_height"}) {
            INFO(route << ", offset " << offset);
            const auto sliced{slice(cylinder(), {{"internal_seam_offset", offset}, {"continuous_route", route}})};
            const Planned planned{sliced->print};
            check_all_normal(sliced->print, planned.planner, Reason::NoOffset);
        }
    }
}

// D20: with an offset above 0, which a route needs, the seam offset holds the Nearest seam from layer to
// layer, wherever the nozzle comes from.
TEST_CASE("Routes planner: the seam position Nearest routes and holds the external seam", "[Routes][Planner]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto sliced{slice(cylinder(), {{"seam_position", "nearest"}, {"perimeter_generator", generator}})};
        const Planned planned{sliced->print};
        const PrintObject *object{sliced->print.objects().front()};
        const auto found{routes(*object, planned.planner)};
        REQUIRE(found.size() == object->layers().size() - 1);
        CHECK(planned.planner.reports().at(object).normal.empty());
        // The path ends on the external, at its seam.
        for (const auto &[island, route] : found) {
            INFO("layer " << island.layer_index);
            CHECK((points_of(*route).back() - points_of(*found.front().second).back()).norm() < 0.1);
        }
    }
}

TEST_CASE("Routes planner: per-object values outside the limits", "[Routes][Planner]")
{
    const Items bad{
        {"continuous_route_link_length", "0.5"},
        {"continuous_route_overlap", "101%"},
        {"continuous_route_overlap", "-1%"},
        {"continuous_route_ramp_length", "0"},
        {"continuous_route_crossing_taper", "101%"},
        {"continuous_route_crossing_taper", "-1%"},
        {"continuous_route_steepness", "5"},
        {"continuous_route_steepness", "21"},
    };
    for (const auto &[key, value] : bad) {
        INFO(key << " = " << value);
        const auto sliced{slice(cylinder(), {}, {{{key, value}}})};
        const Planned planned{sliced->print};
        check_all_normal(sliced->print, planned.planner, Reason::BadValue);
    }
}

TEST_CASE("Routes planner: routes that are not built yet leave the walls alone", "[Routes][Planner]")
{
    for (const std::string route : {"one_crossing", "half_height"}) {
        INFO(route);
        const auto sliced{slice(cylinder(), {{"continuous_route", route}})};
        const Planned planned{sliced->print};
        CHECK(routed_loops(sliced->print, planned.planner) == 0);
        for (const auto &[object, report] : planned.planner.reports())
            CHECK(report.normal.empty());
    }
}

TEST_CASE("Routes planner: walls that cannot take a route", "[Routes][Planner]")
{
    SECTION("one loop: not reported") {
        const auto sliced{slice(cylinder(), {{"perimeters", "1"}})};
        const Planned planned{sliced->print};
        CHECK(routed_loops(sliced->print, planned.planner) == 0);
        for (const auto &[object, report] : planned.planner.reports())
            CHECK(report.normal.empty());
    }
    SECTION("a link longer than the wall: no room") {
        const auto sliced{slice(cylinder(2.5), {{"continuous_route_link_length", "30"}})};
        const Planned planned{sliced->print};
        check_all_normal(sliced->print, planned.planner, Reason::NoRoom);
    }
    SECTION("two externals only: counted") {
        const auto sliced{slice(ring(10., 9.1), {{"perimeter_generator", "arachne"}})};
        const std::vector<Island> all{islands(sliced->print)};
        const WallSearch search{find_walls(*all.back().collection, all.back().layer->height)};
        REQUIRE(search.walls.empty());
        REQUIRE(search.refused.size() == 1);
        REQUIRE(search.refused.front().second == WallIssue::TwoExternalsOnly);
        const Planned planned{sliced->print};
        check_all_normal(sliced->print, planned.planner, Reason::TwoExternalsOnly);
    }
    SECTION("a thin wall with internals: not routed yet") {
        const auto sliced{slice(ring(10., 8.7), {{"perimeter_generator", "arachne"}})};
        const std::vector<Island> all{islands(sliced->print)};
        const WallSearch search{find_walls(*all.back().collection, all.back().layer->height)};
        REQUIRE(search.walls.size() == 1);
        REQUIRE(search.walls.front().two_externals);
        const Planned planned{sliced->print};
        CHECK(routed_loops(sliced->print, planned.planner) == 0);
        for (const auto &[object, report] : planned.planner.reports())
            CHECK(report.normal.empty());
    }
}

TEST_CASE("Routes planner: the joint of the external is centred on the seam", "[Routes][Planner]")
{
    const std::vector<Items> seams{
        {{"seam_position", "aligned"}},
        {{"seam_position", "rear"}},
        {{"seam_position", "rear"}, {"scarf_seam_placement", "everywhere"}, {"scarf_seam_length", "10"},
         {"scarf_seam_only_on_smooth", "0"}},
    };
    for (const std::string generator : {"classic", "arachne"}) {
        for (std::size_t variant = 0; variant < seams.size(); ++variant) {
            INFO(generator << ", seam setting " << variant);
            Items items{seams[variant]};
            items.emplace_back("perimeter_generator", generator);
            // A contour wall and a hole wall per layer.
            const auto sliced{slice(ring(15., 9.), items)};
            const Planned planned{sliced->print};
            const auto found{routes(*sliced->print.objects().front(), planned.planner)};
            const std::size_t layers{sliced->print.objects().front()->layers().size()};
            REQUIRE(found.size() == 2 * (layers - 1));

            std::size_t scarfs{0};
            for (const auto &[island, route] : found) {
                INFO("layer " << island.layer_index);
                const auto external{std::find_if(route->members.begin(), route->members.end(),
                    [](const ExtrusionLoop *loop) { return loop->paths.front().role().is_external(); })};
                REQUIRE(external != route->members.end());
                const RouteTest::JointPlace joint{RouteTest::joint_of(*route)};
                const bool flipped{Seams::Offset::prints_reversed(**external, false)};
                const auto seam{planned.placer.place_seam(
                    island.layer, &island.region->region(), **external, flipped, Point::Zero())};
                const Seams::Scarf::Scarf *scarf{boost::get<Seams::Scarf::Scarf>(&seam)};
                scarfs += scarf != nullptr;
                const Point expected{scarf != nullptr ? scarf->end_point : boost::get<Point>(seam)};
                CHECK((joint.centre - unscaled(expected)).norm() < 0.2);
                // 75 % of the 5 mm link, a little more or less on the external than between the loops.
                CHECK(joint.overlap == Approx(3.75).margin(0.3));
            }
            CHECK((scarfs > 0) == (variant == 2));
        }
    }
}

TEST_CASE("Routes planner: all loops of a wall go the print direction of its external", "[Routes][Planner]")
{
    for (const bool clockwise : {false, true}) {
        INFO("prefer clockwise " << clockwise);
        const auto sliced{slice(ring(15., 9.), {{"prefer_clockwise_movements", clockwise ? "1" : "0"}})};
        const Planned planned{sliced->print};
        const auto found{routes(*sliced->print.objects().front(), planned.planner)};
        REQUIRE_FALSE(found.empty());
        for (const auto &[island, route] : found) {
            INFO("layer " << island.layer_index);
            // One lap per loop, hole side included.
            CHECK(turned(*route) == Approx((clockwise ? -2. : 2.) * PI * route->members.size()).margin(0.1));
        }
    }
}

TEST_CASE("Routes planner: two runs give the same paths", "[Routes][Planner]")
{
    const auto sliced{slice(ring(15., 9.))};
    const Planned first{sliced->print};
    const Planned second{sliced->print};
    const auto a{routes(*sliced->print.objects().front(), first.planner)};
    const auto b{routes(*sliced->print.objects().front(), second.planner)};
    REQUIRE_FALSE(a.empty());
    REQUIRE(a.size() == b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        INFO("route " << i);
        CHECK(a[i].second->carrier == b[i].second->carrier);
        CHECK(a[i].second->members == b[i].second->members);
        CHECK(same_path(*a[i].second, *b[i].second));
    }
}

TEST_CASE("Routes planner: a second init leaves nothing of the first", "[Routes][Planner]")
{
    const auto sliced{slice(cylinder())};
    const PrintObject *object{sliced->print.objects().front()};
    Planned planned{sliced->print};
    const std::size_t layers{object->layers().size()};
    CHECK(routed_loops(sliced->print, planned.planner) == 3 * (layers - 1));

    // The menu alone keeps the extrusions: the same pointers must be gone from the table.
    sliced->config.set_deserialize_strict("continuous_route", "off");
    sliced->apply();
    planned.init(sliced->print, sliced->print.config());
    CHECK(routed_loops(sliced->print, planned.planner) == 0);
    CHECK(planned.planner.reports().empty());

    sliced->config.set_deserialize_strict("continuous_route", "half_loops");
    sliced->config.set_deserialize_strict("perimeters", "4");
    sliced->apply();
    object = sliced->print.objects().front();
    planned.init(sliced->print, sliced->print.config());
    const auto found{routes(*object, planned.planner)};
    REQUIRE(found.size() == layers - 1);
    for (const auto &[island, route] : found) {
        CHECK(route->members.size() == 4);
        CHECK(std::set<const ExtrusionLoop *>(route->members.begin(), route->members.end()) ==
              std::set<const ExtrusionLoop *>(island.loops.begin(), island.loops.end()));
    }
    REQUIRE(planned.planner.reports().count(object) == 1);
    CHECK(planned.planner.reports().at(object).routed_layers == layers - 1);
}

TEST_CASE("Routes planner: two objects with different settings", "[Routes][Planner]")
{
    const std::vector<Items> second{
        {{"continuous_route", "off"}},
        {{"continuous_route_link_length", "0.5"}},
        {{"continuous_route_link_length", "3"}},
    };
    for (std::size_t variant = 0; variant < second.size(); ++variant) {
        INFO("variant " << variant);
        const auto sliced{slice_meshes({cylinder(), cylinder()}, {}, {{}, second[variant]})};
        const Planned planned{sliced->print};
        REQUIRE(sliced->print.objects().size() == 2);

        const PrintObject *plain{nullptr};
        const PrintObject *changed{nullptr};
        for (const PrintObject *object : sliced->print.objects())
            (object->model_object()->config.keys().empty() ? plain : changed) = object;
        REQUIRE(plain != nullptr);
        REQUIRE(changed != nullptr);

        const auto plain_routes{routes(*plain, planned.planner)};
        const auto changed_routes{routes(*changed, planned.planner)};
        CHECK(plain_routes.size() == plain->layers().size() - 1);
        REQUIRE(planned.planner.reports().count(plain) == 1);
        CHECK(planned.planner.reports().at(plain).normal.empty());

        if (variant == 0) {
            CHECK(changed_routes.empty());
            CHECK(planned.planner.reports().count(changed) == 0);
        } else if (variant == 1) {
            CHECK(changed_routes.empty());
            REQUIRE(planned.planner.reports().count(changed) == 1);
            CHECK(planned.planner.reports().at(changed).normal.count(Reason::BadValue) == 1);
        } else {
            REQUIRE(changed_routes.size() == plain_routes.size());
            // The shorter link bends more.
            CHECK(changed_routes.back().second->tightest_bend < plain_routes.back().second->tightest_bend);
        }
    }
}

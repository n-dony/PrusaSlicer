// Continuous routes: planner and table of routes.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <initializer_list>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <boost/variant.hpp>

#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "route_joint.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

// The one report of an object whose walls all take the same route.
const Report &only_report(const Planner &planner, const PrintObject *object)
{
    const Reports &reports{planner.reports().at(object)};
    REQUIRE(reports.size() == 1);
    return reports.begin()->second;
}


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
TriangleMesh eccentric_ring(const double outer_radius, const double inner_radius, const Vec2d &shift)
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
    shape.holes.front().translate(Point::new_scale(shift.x(), shift.y()));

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

TriangleMesh ring(const double outer_radius, const double inner_radius)
{
    return eccentric_ring(outer_radius, inner_radius, Vec2d::Zero());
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
    const Report &report{only_report(planner, object)};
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
        const Report &report{only_report(planned.planner, object)};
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
        for (const std::string route : {"half_loops", "one_crossing", "half_height_half_loops"}) {
            INFO(route << ", offset " << offset);
            const auto sliced{slice(cylinder(), {{"internal_seam_offset", offset}, {"continuous_route", route}})};
            const Planned planned{sliced->print};
            check_all_normal(sliced->print, planned.planner, Reason::NoOffset);
        }
    }
}

// Whole walls: the order does not use the offset, so none is asked for.
TEST_CASE("Routes planner: Half height needs no internal seam offset", "[Routes][Planner]")
{
    for (const std::string offset : {"0", "0%", "100%"}) {
        INFO("offset " << offset);
        const auto sliced{slice(cylinder(), {{"internal_seam_offset", offset}, {"continuous_route", "half_height"}})};
        const Planned planned{sliced->print};
        const PrintObject *object{sliced->print.objects().front()};
        CHECK(routes(*object, planned.planner).size() == object->layers().size() - 1);
        REQUIRE(planned.planner.reports().count(object) == 1);
        CHECK(only_report(planned.planner, object).normal.empty());
    }
}

// D20: with an offset above 0, which all routes but Half height need, the seam offset holds the Nearest seam from layer to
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
        CHECK(only_report(planned.planner, object).normal.empty());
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

TEST_CASE("Routes planner: a ramp length of 0 refuses Half height only", "[Routes][Planner]")
{
    for (const std::string route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"}) {
        INFO(route);
        const auto sliced{slice(cylinder(), {{"continuous_route", route}}, {{{"continuous_route_ramp_length", "0"}}})};
        const Planned planned{sliced->print};
        const PrintObject *object{sliced->print.objects().front()};
        if (route == "half_height" || route == "half_height_half_loops") {
            check_all_normal(sliced->print, planned.planner, Reason::BadValue);
        } else {
            CHECK(routes(*object, planned.planner).size() == object->layers().size() - 1);
            REQUIRE(planned.planner.reports().count(object) == 1);
            CHECK(only_report(planned.planner, object).normal.empty());
        }
    }
}

TEST_CASE("Routes planner: Half height routes a cylinder", "[Routes][Planner]")
{
    for (const std::string value : {"half_height", "half_height_half_loops"}) {
        INFO(value);
        const auto sliced{slice(cylinder(), {{"continuous_route", value}})};
        const Planned planned{sliced->print};
        const PrintObject *object{sliced->print.objects().front()};
        REQUIRE(routes(*object, planned.planner).size() == object->layers().size() - 1);
        CHECK(only_report(planned.planner, object).normal.empty());
        for (const auto &[island, route] : routes(*object, planned.planner))
            CHECK(route->steepest_rise > 0.);
    }
}

TEST_CASE("Routes planner: walls that cannot take a route", "[Routes][Planner]")
{
    SECTION("one loop: not reported") {
        const auto sliced{slice(cylinder(), {{"perimeters", "1"}})};
        const Planned planned{sliced->print};
        CHECK(routed_loops(sliced->print, planned.planner) == 0);
        for (const auto &[object, reports] : planned.planner.reports())
            for (const auto &[route, report] : reports)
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
    CHECK(only_report(planned.planner, object).routed_layers == layers - 1);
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
        CHECK(only_report(planned.planner, plain).normal.empty());

        if (variant == 0) {
            CHECK(changed_routes.empty());
            CHECK(planned.planner.reports().count(changed) == 0);
        } else if (variant == 1) {
            CHECK(changed_routes.empty());
            REQUIRE(planned.planner.reports().count(changed) == 1);
            CHECK(only_report(planned.planner, changed).normal.count(Reason::BadValue) == 1);
        } else {
            REQUIRE(changed_routes.size() == plain_routes.size());
            // The shorter link bends more.
            CHECK(changed_routes.back().second->tightest_bend < plain_routes.back().second->tightest_bend);
        }
    }
}

// ---- Thin walls ----

namespace {

// The thin walls of one layer as the seam walk of the export finds them.
WallSearch thin_walls(const Print &print, const Planned &planned, const std::size_t layer_index)
{
    return find_thin_walls(*print.objects().front(), layer_index, planned.placer);
}

// Above the first layer: each thin wall of the walk is one route with its members, or it is counted; no
// other route has two externals. Returns the number of routed thin walls.
std::size_t check_thin_routes(const Print &print, const Planned &planned)
{
    const PrintObject &object{*print.objects().front()};
    const auto found{routes(object, planned.planner)};
    std::size_t routed{0};
    for (std::size_t i = 1; i < object.layers().size(); ++i) {
        INFO("layer " << i);
        const WallSearch thin{thin_walls(print, planned, i)};
        for (const Wall &wall : thin.walls) {
            const Route *route{planned.planner.find(wall.loops.front())};
            for (const ExtrusionLoop *loop : wall.loops)
                CHECK(planned.planner.find(loop) == route);
            if (route != nullptr) {
                ++routed;
                CHECK(route->members == wall.loops);
            } else {
                CHECK_FALSE(only_report(planned.planner, &object).normal.empty());
            }
        }
        // A refused chain is left alone, unless its two sides are walls of their own. Where those come too close
        // in a Half height, one of the two gives up its path, and that is counted.
        for (const std::vector<const ExtrusionLoop *> &chain : thin.refused_chains) {
            const Route *contour{planned.planner.find(chain.back())};
            const Route *hole{planned.planner.find(chain.front())};
            if (contour != nullptr && hole != nullptr) {
                CHECK(contour != hole);
            } else if (contour != nullptr || hole != nullptr) {
                const std::vector<std::size_t> &touching{only_report(planned.planner, &object).touching_at};
                CHECK(std::count(touching.begin(), touching.end(), i) == 1);
            } else
                CHECK_FALSE(only_report(planned.planner, &object).normal.empty());
        }
    }
    const auto externals = [](const Route &route) {
        return std::count_if(route.members.begin(), route.members.end(),
            [](const ExtrusionLoop *loop) { return loop->paths.front().role().is_external(); });
    };
    CHECK(std::size_t(std::count_if(found.begin(), found.end(), [&externals](const auto &item) {
        return externals(*item.second) == 2;
    })) == routed);
    return routed;
}

double degrees_of(const Vec2d &point)
{
    const double angle{std::atan2(point.y(), point.x()) * 180. / PI};
    return angle < 0. ? angle + 360. : angle;
}

// The side facets at this radius within 5 degrees of `angle` degrees get an enforcer.
void paint(ModelVolume &volume, const double radius, const double angle)
{
    TriangleSelector selector{volume.mesh()};
    const indexed_triangle_set &its{volume.mesh().its};
    std::size_t painted{0};
    for (std::size_t i{0}; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f)
            continue;
        const Vec2d middle{((a + b + c) / 3.f).head<2>().cast<double>()};
        if (std::abs(middle.norm() - radius) > .5 || std::abs(std::remainder(degrees_of(middle) - angle, 360.)) > 5.)
            continue;
        selector.set_facet(int(i), TriangleStateType::ENFORCER);
        ++painted;
    }
    REQUIRE(painted > 0);
    REQUIRE(volume.seam_facets.set(selector));
}

std::unique_ptr<Sliced> painted_hole(const double inner_radius, const double angle, const Items &items)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    ModelObject *object{sliced->model.add_object()};
    object->name = "ring.stl";
    ModelVolume *volume{object->add_volume(ring(10., inner_radius))};
    object->add_instance();
    paint(*volume, inner_radius, angle);
    Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
    sliced->print.process();
    return sliced;
}

} // namespace

TEST_CASE("Routes planner: a thin wall is one path through both externals", "[Routes][Planner]")
{
    struct Ring
    {
        double thickness;
        const char *generator;
        std::size_t loops;
    };
    for (const Ring &ring_case : {Ring{1.3, "arachne", 3}, Ring{1.7, "classic", 4}, Ring{1.7, "arachne", 4}}) {
        for (const bool clockwise : {false, true}) {
            INFO("thickness " << ring_case.thickness << ", " << ring_case.generator << ", clockwise " << clockwise);
            const auto sliced{slice(ring(10., 10. - ring_case.thickness),
                {{"perimeter_generator", ring_case.generator}, {"prefer_clockwise_movements", clockwise ? "1" : "0"}})};
            const Planned planned{sliced->print};
            const PrintObject &object{*sliced->print.objects().front()};
            const std::size_t layers{object.layers().size()};
            CHECK(check_thin_routes(sliced->print, planned) == layers - 1);

            const auto found{routes(object, planned.planner)};
            REQUIRE(found.size() == layers - 1);
            for (const auto &[island, route] : found) {
                INFO("layer " << island.layer_index);
                REQUIRE(route->members.size() == ring_case.loops);
                CHECK(route->carrier == island.loops.front());
                CHECK(route->members.front()->is_clockwise());
                CHECK(route->members.back()->is_counter_clockwise());
                // One lap per loop, the hole side in the contour's direction.
                CHECK(turned(*route) == Approx((clockwise ? -2. : 2.) * PI * ring_case.loops).margin(0.1));
                // It starts on an internal.
                CHECK_FALSE(route->path.front().path_attributes.role.is_external());
                CHECK_FALSE(route->path.back().path_attributes.role.is_external());
            }
            const Report &report{only_report(planned.planner, &object)};
            CHECK(report.routed_layers == layers - 1);
            CHECK(report.normal.empty());
        }
    }
}

TEST_CASE("Routes planner: thin walls that are not routed", "[Routes][Planner]")
{
    // Classic, 1.3 mm: two externals with gap fill between them. The seam walk sees no wall there, but it
    // is counted like the wall without the gap fill.
    for (const char *perimeters : {"3", "2"}) {
        INFO("perimeters " << perimeters);
        const auto gap{slice(ring(10., 8.7), {{"perimeter_generator", "classic"}, {"perimeters", perimeters}})};
        const Planned planned{gap->print};
        check_all_normal(gap->print, planned.planner, Reason::TwoExternalsOnly);
    }

    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto two{slice(ring(10., 9.1), {{"perimeter_generator", generator}})};
        const Planned planned{two->print};
        check_all_normal(two->print, planned.planner, Reason::TwoExternalsOnly);
    }
}

TEST_CASE("Routes planner: every thin wall of the walk is routed or counted", "[Routes][Planner]")
{
    for (const std::string route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"})
        for (const char *generator : {"classic", "arachne"}) {
            for (const double thickness : {0.9, 1.3, 1.7, 2.1, 2.5, 6.}) {
                INFO(route << ", thickness " << thickness << ", " << generator);
                const auto sliced{slice(ring(10., 10. - thickness),
                    {{"perimeter_generator", generator}, {"continuous_route", route}})};
                const Planned planned{sliced->print};
                check_thin_routes(sliced->print, planned);
            }
            INFO(route << ", eccentric, " << generator);
            // 1.3 to 3.7 mm thick, thin at the rear, where the seam is.
            for (const std::string seam : {"aligned", "rear"}) {
                const auto sliced{slice(eccentric_ring(10., 7.5, {1.2, 0.}),
                    {{"perimeter_generator", generator}, {"seam_position", seam}, {"continuous_route", route}})};
                const Planned planned{sliced->print};
                check_thin_routes(sliced->print, planned);
            }
        }
}

TEST_CASE("Routes planner: the hole's joint is where the menu says", "[Routes][Planner]")
{
    struct Case
    {
        double thickness;
        const char *holes;
        const char *offset;
        std::optional<double> degrees; // of the hole's joint, the contour's being at 90; none: no room
    };
    const std::vector<Case> cases{
        // One internal: the joints alternate, 0 and the offset.
        {1.3, "alternate", "50%", 270.},
        {1.3, "opposite", "50%", 270.},
        {1.3, "alternate", "25%", 180.},
        {1.3, "opposite", "25%", 270.},
        {1.3, "same", "50%", std::nullopt},
        // Two internals: 0, offset, 0.
        {1.7, "alternate", "50%", 90.},
        {1.7, "same", "50%", 90.},
        {1.7, "opposite", "25%", 270.},
        // The crossing of the internals is already there.
        {1.7, "opposite", "50%", std::nullopt},
    };
    for (const Case &asked : cases) {
        INFO("thickness " << asked.thickness << ", " << asked.holes << ", offset " << asked.offset);
        const auto sliced{slice(ring(10., 10. - asked.thickness),
            {{"perimeter_generator", "arachne"}, {"seam_position", "rear"},
             {"internal_seam_offset_holes", asked.holes}, {"internal_seam_offset", asked.offset}})};
        const Planned planned{sliced->print};
        if (!asked.degrees) {
            check_all_normal(sliced->print, planned.planner, Reason::NoRoom);
            continue;
        }
        const auto found{routes(*sliced->print.objects().front(), planned.planner)};
        REQUIRE(found.size() == sliced->print.objects().front()->layers().size() - 1);
        for (const auto &[island, route] : found) {
            INFO("layer " << island.layer_index);
            // The contour's joint is at the seam of the method, whatever the hole's menu says.
            const Vec2d contour{RouteTest::joint_on(*route, *route->members.back()).centre};
            CHECK(std::abs(std::remainder(degrees_of(contour) - 90., 360.)) < 2.);
            const Vec2d hole{RouteTest::joint_on(*route, *route->members.front()).centre};
            CHECK(std::abs(std::remainder(degrees_of(hole) - *asked.degrees, 360.)) < 2.);
        }
    }
}

TEST_CASE("Routes planner: a painted seam on the hole wins over the menu", "[Routes][Planner]")
{
    const Items items{{"perimeter_generator", "arachne"}, {"seam_position", "rear"}};
    const auto sliced{painted_hole(8.7, 200., items)};
    const Planned planned{sliced->print};
    const auto found{routes(*sliced->print.objects().front(), planned.planner)};
    REQUIRE(found.size() == sliced->print.objects().front()->layers().size() - 1);
    for (const auto &[island, route] : found) {
        INFO("layer " << island.layer_index);
        const Vec2d hole{RouteTest::joint_on(*route, *route->members.front()).centre};
        CHECK(std::abs(std::remainder(degrees_of(hole) - 200., 360.)) < 6.);
    }
    // Painted beside the contour's seam: the two joints do not fit on the one internal.
    const auto close{painted_hole(8.7, 90., items)};
    const Planned refused{close->print};
    check_all_normal(close->print, refused.planner, Reason::NoRoom);
}

// STEP-38: with Nearest and no internal seam offset the export takes the seam nearest to the nozzle, which is
// not known when a route is planned. A route takes the held one, from layer to layer.
TEST_CASE("Routes planner: with Nearest and no offset the seam of a route stays where it was", "[Routes][Planner]")
{
    // A leaning cylinder: its middle moves from one side of the middle of the object to the other.
    indexed_triangle_set its{make_cylinder(10., 2.).its};
    for (stl_vertex &vertex : its.vertices)
        vertex.x() += vertex.z() - 1.f;
    const auto sliced{slice(TriangleMesh{its}, {{"seam_position", "nearest"}, {"internal_seam_offset", "0"},
        {"continuous_route", "half_height"}, {"overhangs", "0"}})};
    const Planned planned{sliced->print};
    const auto found{routes(*sliced->print.objects().front(), planned.planner)};
    REQUIRE(found.size() == sliced->print.objects().front()->layers().size() - 1);
    std::optional<double> below;
    for (const auto &[island, route] : found) {
        INFO("layer " << island.layer_index);
        const auto external{std::find_if(route->path.begin(), route->path.end(),
            [](const GCode::SmoothPathElement &element) { return element.path_attributes.role.is_external(); })};
        REQUIRE(external != route->path.end());
        const Polygon outline{route->members.back()->polygon()};
        Vec2d middle{Vec2d::Zero()};
        for (const Point &point : outline.points)
            middle += unscaled(point) / double(outline.points.size());
        const double angle{degrees_of(unscaled(external->path.front().point) - middle)};
        if (below)
            CHECK(std::abs(std::remainder(angle - *below, 360.)) < 10.);
        below = angle;
    }
}

TEST_CASE("Routes planner: with Nearest and no offset a seam painted on the hole is known", "[Routes][Planner]")
{
    const auto sliced{painted_hole(8.7, 200., {{"perimeter_generator", "arachne"}, {"seam_position", "nearest"},
        {"internal_seam_offset", "0"}, {"continuous_route", "half_height"}})};
    const Planned planned{sliced->print};
    std::size_t seen{0};
    for (const Island &island : islands(sliced->print)) {
        INFO("layer " << island.layer_index);
        for (const ExtrusionLoop *loop : island.loops) {
            const Polygon outline{loop->polygon()};
            if (!loop->paths.front().role().is_external() ||
                std::abs(unscaled(outline.points.front()).norm() - 8.9) > 0.2)
                continue;
            const std::optional<Point> painted{
                planned.placer.painted_seam(island.layer, &island.region->region(), *loop, false)};
            REQUIRE(painted.has_value());
            CHECK(std::abs(std::remainder(degrees_of(unscaled(*painted)) - 200., 360.)) < 6.);
            ++seen;
        }
    }
    CHECK(seen == sliced->print.objects().front()->layers().size());
}

// STEP-38: without an internal seam offset the Rotating seam has a "Seam on holes" of its own, and Half height
// joins the hole at the outer seam whatever it says.
TEST_CASE("Routes planner: Half height counts what the Rotating seam asks for its holes", "[Routes][Planner]")
{
    struct Asked
    {
        const char *option, *offset;
        bool counted;
    };
    for (const Asked &asked : {Asked{"opposite", "0", true}, Asked{"same", "0", false},
             // With the offset on, its own holes setting replaces the option.
             Asked{"opposite", "50%", false}}) {
        INFO(asked.option << ", offset " << asked.offset);
        const auto sliced{slice(ring(10., 8.7), {{"perimeter_generator", "arachne"},
            {"continuous_route", "half_height"}, {"seam_position", "rotating"},
            {"internal_seam_offset", asked.offset}, {"internal_seam_offset_holes", "same"},
            {"seam_rotation_hole_offset", asked.option}})};
        const Planned planned{sliced->print};
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        const std::size_t layers{sliced->print.objects().front()->layers().size()};
        CHECK(report.routed_layers == layers - 1);
        CHECK(report.hole_join_layers == (asked.counted ? layers - 1 : 0));
    }
}

TEST_CASE("Routes planner: One crossing on a thin wall", "[Routes][Planner]")
{
    // One internal: the path of Half loops.
    for (const std::string holes : {"alternate", "opposite"}) {
        INFO(holes);
        const Items items{{"perimeter_generator", "arachne"}, {"internal_seam_offset_holes", holes}};
        const auto one{slice(ring(10., 8.7), {items[0], items[1], {"continuous_route", "one_crossing"}})};
        const auto half{slice(ring(10., 8.7), items)};
        const Planned planned{one->print}, other{half->print};
        const auto routed{routes(*one->print.objects().front(), planned.planner)};
        const auto expected{routes(*half->print.objects().front(), other.planner)};
        REQUIRE(routed.size() == expected.size());
        REQUIRE_FALSE(routed.empty());
        for (std::size_t i = 0; i < routed.size(); ++i)
            CHECK(same_path(*routed[i].second, *expected[i].second));
    }

    struct Case
    {
        double thickness;
        const char *holes;
        const char *offset;
        std::optional<double> degrees; // of the hole's joint, the contour's being at 90; none: no room
    };
    const std::vector<Case> cases{
        // Two internals: the hole's joint at 0.
        {1.7, "alternate", "50%", 90.},
        {1.7, "same", "50%", 90.},
        {1.7, "opposite", "25%", 270.},
        // The parallel link of the internals is there.
        {1.7, "opposite", "50%", std::nullopt},
        // Three internals: "alternate" puts the hole's joint at the offset, where the link is.
        {2.1, "alternate", "50%", std::nullopt},
        {2.1, "same", "50%", 90.},
        {2.1, "opposite", "25%", 270.},
        {2.5, "alternate", "50%", 90.},
    };
    for (const Case &asked : cases) {
        INFO("thickness " << asked.thickness << ", " << asked.holes << ", offset " << asked.offset);
        const auto sliced{slice(ring(10., 10. - asked.thickness),
            {{"perimeter_generator", "arachne"}, {"seam_position", "rear"}, {"continuous_route", "one_crossing"},
             {"internal_seam_offset_holes", asked.holes}, {"internal_seam_offset", asked.offset}})};
        const Planned planned{sliced->print};
        if (!asked.degrees) {
            check_all_normal(sliced->print, planned.planner, Reason::NoRoom);
            continue;
        }
        const auto found{routes(*sliced->print.objects().front(), planned.planner)};
        REQUIRE(found.size() == sliced->print.objects().front()->layers().size() - 1);
        for (const auto &[island, route] : found) {
            INFO("layer " << island.layer_index);
            const Vec2d contour{RouteTest::joint_on(*route, *route->members.back()).centre};
            CHECK(std::abs(std::remainder(degrees_of(contour) - 90., 360.)) < 2.);
            const Vec2d hole{RouteTest::joint_on(*route, *route->members.front()).centre};
            CHECK(std::abs(std::remainder(degrees_of(hole) - *asked.degrees, 360.)) < 2.);
        }
    }

    // A painted seam on the hole wins over the menu.
    const auto painted{painted_hole(8.3, 200.,
        {{"perimeter_generator", "arachne"}, {"seam_position", "rear"}, {"continuous_route", "one_crossing"}})};
    const Planned planned{painted->print};
    const auto found{routes(*painted->print.objects().front(), planned.planner)};
    REQUIRE(found.size() == painted->print.objects().front()->layers().size() - 1);
    for (const auto &[island, route] : found) {
        const Vec2d hole{RouteTest::joint_on(*route, *route->members.front()).centre};
        CHECK(std::abs(std::remainder(degrees_of(hole) - 200., 360.)) < 6.);
    }
}

// Two 20 mm squares joined by a narrow neck: the third loop does not pass it.
TEST_CASE("Routes planner: inner perimeters that split are left out and counted", "[Routes][Planner]")
{
    ExPolygon shape;
    for (const Vec2d &point : std::initializer_list<Vec2d>{{-23., -10.}, {-3., -10.}, {-3., -1.05}, {3., -1.05},
             {3., -10.}, {23., -10.}, {23., 10.}, {3., 10.}, {3., 1.05}, {-3., 1.05}, {-3., 10.}, {-23., 10.}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    indexed_triangle_set its;
    for (const double z : {0., 1.}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., 1.));
    its_merge_vertices(its);

    for (const char *route : {"half_loops", "one_crossing"}) {
        INFO(route);
        const auto sliced{slice(TriangleMesh{its}, {{"continuous_route", route}})};
        const Planned planned{sliced->print};
        const PrintObject &object{*sliced->print.objects().front()};
        const std::size_t layers{object.layers().size()};
        const auto found{routes(object, planned.planner)};
        REQUIRE(found.size() == layers - 1);
        for (const auto &[island, one] : found) {
            CHECK(one->members.size() == 2);
            CHECK(island.loops.size() > 2);
        }
        const Report &report{only_report(planned.planner, &object)};
        REQUIRE(report.normal.size() == 1);
        REQUIRE(report.normal.count(Reason::OuterOnly) == 1);
        CHECK(report.normal.at(Reason::OuterOnly).first == layers - 1);
    }

    // All loops of the wall are in the route: nothing to say. Two walls side by side likewise.
    for (const TriangleMesh &mesh : {cylinder(), ring(10., 4.)}) {
        const auto sliced{slice(mesh)};
        const Planned planned{sliced->print};
        CHECK(only_report(planned.planner, sliced->print.objects().front()).normal.empty());
    }
}

// ---- Protection ----

TEST_CASE("Routes planner: the two protections", "[Routes][Planner]")
{
    struct Case
    {
        const char *name;
        TriangleMesh mesh;
        Items items;
        bool lined_up, strict;
    };
    const std::vector<Case> cases{
        {"cylinder, 2 loops", cylinder(), {{"perimeters", "2"}}, true, false},
        {"cylinder, 3 loops", cylinder(), {{"perimeters", "3"}}, false, true},
        {"cylinder, 4 loops", cylinder(), {{"perimeters", "4"}}, false, false},
        {"cylinder, 5 loops", cylinder(), {{"perimeters", "5"}}, false, true},
        {"thin ring, one internal", ring(10., 8.7), {{"perimeter_generator", "arachne"}}, false, true},
        {"thin ring, two internals", ring(10., 8.3), {}, false, false},
    };
    for (const Case &asked : cases) {
        INFO(asked.name);
        const auto sliced{slice(asked.mesh, asked.items)};
        const Planned planned{sliced->print};
        const PrintObject &object{*sliced->print.objects().front()};
        const std::size_t layers{object.layers().size()};
        // No lined-up opening: the route is kept, a line-up is counted.
        const auto found{routes(object, planned.planner)};
        CHECK(found.size() == layers - 1);
        CHECK(only_report(planned.planner, &object).normal.empty());
        CHECK(only_report(planned.planner, &object).lined_up_layers == (asked.lined_up ? layers - 1 : 0));

        Items items{asked.items};
        items.emplace_back("continuous_route_protection", "strict");
        const auto strict{slice(asked.mesh, items)};
        const Planned other{strict->print};
        // Strict never changes a route: where it is not met, that is counted and no more (STEP-38).
        const auto kept{routes(*strict->print.objects().front(), other.planner)};
        REQUIRE(kept.size() == found.size());
        for (std::size_t i = 0; i < kept.size(); ++i)
            CHECK(same_path(*kept[i].second, *found[i].second));
        const Report &report{only_report(other.planner, strict->print.objects().front())};
        CHECK(report.normal.empty());
        CHECK(report.strict_unmet_layers == (asked.strict ? 0 : layers - 1));
        CHECK(report.lined_up_layers == 0);
    }
}

// The rule that cannot be met is warned about, and no joint is moved.
TEST_CASE("Routes planner: Strict does not turn Half height off", "[Routes][Planner]")
{
    for (const std::string loops : {"2", "4"}) {
        INFO(loops << " loops");
        const Items items{{"perimeters", loops}, {"continuous_route", "half_height"}};
        const auto kept{slice(cylinder(), items)};
        const Planned planned{kept->print};
        Items strict_items{items};
        strict_items.emplace_back("continuous_route_protection", "strict");
        const auto strict{slice(cylinder(), strict_items)};
        const Planned other{strict->print};
        const PrintObject &object{*strict->print.objects().front()};
        const std::size_t layers{object.layers().size()};

        const auto before{routes(*kept->print.objects().front(), planned.planner)};
        const auto after{routes(object, other.planner)};
        REQUIRE(before.size() == layers - 1);
        REQUIRE(after.size() == before.size());
        for (std::size_t i = 0; i < after.size(); ++i)
            CHECK(same_path(*after[i].second, *before[i].second));
        const Report &report{only_report(other.planner, &object)};
        CHECK(report.normal.empty());
        CHECK(report.strict_unmet_layers == layers - 1);
        CHECK(report.lined_up_layers == 0);
        CHECK(only_report(planned.planner, kept->print.objects().front()).strict_unmet_layers == 0);
    }
}

// The wall walk of the seam crosses the whole wall, but the chain does not follow all the way round.
TEST_CASE("Routes planner: a wall thin at the seam only", "[Routes][Planner]")
{
    struct Case
    {
        double outer, inner, shift;
        const char *generator;
        std::size_t loops; // of each of the two walls with one visible side; 0: no route
    };
    const std::vector<Case> cases{
        // 2.6 mm at the rear, where the seam is, and 4.6 mm at the front: each side is a wall all the
        // way round and is routed as such.
        {15., 11.4, 1., "arachne", 3},
        // 1.7 mm and 4.3 mm: two walls of two loops.
        {10., 7., 1.3, "classic", 2},
        // The two sides are no walls of their own: left alone and counted.
        {10., 8.3, 0.2, "classic", 0},
    };
    for (const Case &asked : cases) {
        INFO("inner " << asked.inner << ", shift " << asked.shift << ", " << asked.generator);
        const auto sliced{slice(eccentric_ring(asked.outer, asked.inner, {0., asked.shift}),
            {{"seam_position", "rear"}, {"perimeter_generator", asked.generator}})};
        const Planned planned{sliced->print};
        const PrintObject &object{*sliced->print.objects().front()};
        // The walk does reach the hole, and the chain is refused.
        REQUIRE(thin_walls(sliced->print, planned, 2).refused_chains.size() == 1);
        if (asked.loops == 0) {
            check_all_normal(sliced->print, planned.planner, Reason::NotNested);
            continue;
        }
        const auto found{routes(object, planned.planner)};
        CHECK(found.size() == 2 * (object.layers().size() - 1));
        for (const auto &[island, route] : found)
            CHECK(route->members.size() == asked.loops);
        const Report &report{only_report(planned.planner, &object)};
        // With walls of two loops the third perimeter is a crescent on the thick side, in no route.
        std::size_t loops{0};
        for (const Island &island : islands(object))
            if (island.layer_index == 2)
                loops += island.loops.size();
        CHECK((loops > 2 * asked.loops) == (asked.loops == 2));
        CHECK(report.normal.count(Reason::OuterOnly) == (asked.loops == 2 ? 1 : 0));
        CHECK(report.normal.size() == report.normal.count(Reason::OuterOnly));
        CHECK(report.lined_up_layers == (asked.loops == 2 ? object.layers().size() - 1 : 0));
    }
}

// The pot of the owner, not part of the repository: ROUTES_POT_3MF names a copy without post_process.
// Sliced with combining off and the offset at 50 %: every thin wall of the walk is routed or counted.
TEST_CASE("Routes planner: the pot", "[.][Routes][PlannerPot]")
{
    const char *path{std::getenv("ROUTES_POT_3MF")};
    if (path == nullptr)
        SKIP("ROUTES_POT_3MF is not set");

    for (const auto &[route_name, protection] : {std::pair{"half_loops", "no_opening"}, std::pair{"half_loops", "strict"},
             std::pair{"one_crossing", "no_opening"}, std::pair{"one_crossing", "strict"},
             std::pair{"half_height", "no_opening"}, std::pair{"half_height", "strict"},
             std::pair{"half_height_half_loops", "no_opening"}, std::pair{"half_height_half_loops", "strict"}}) {
        Sliced sliced;
        ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
        boost::optional<Semver> version;
        REQUIRE(load_3mf(path, sliced.config, context, &sliced.model, false, version));
        for (const std::string &script : sliced.config.option<ConfigOptionStrings>("post_process", true)->values)
            REQUIRE(script.empty());
        for (const auto &[key, value] : Items{{"continuous_route", route_name}, {"internal_seam_offset", "50%"},
                 {"continuous_route_protection", protection}, {"first_internal_perimeter_every_layers", "1"},
                 {"second_internal_perimeter_every_layers", "1"},
                 {"automatic_internal_perimeters_combination", "0"}})
            sliced.config.set_deserialize_strict(key, value);
        Test::init_print(std::vector<TriangleMesh>{}, sliced.print, sliced.model, sliced.config);
        sliced.print.process();

        const Planned planned{sliced.print};
        check_thin_routes(sliced.print, planned);
        const PrintObject &object{*sliced.print.objects().front()};

        // What happened on each layer, and the first and last layer of each case.
        std::map<std::string, std::vector<std::size_t>> cases;
        for (std::size_t i = 0; i < object.layers().size(); ++i) {
            const WallSearch thin{thin_walls(sliced.print, planned, i)};
            std::string what;
            for (const Wall &wall : thin.walls)
                what += std::string("thin wall of ") + std::to_string(wall.loops.size()) + " loops " +
                    (planned.planner.find(wall.loops.front()) != nullptr ? "routed; " : "not routed; ");
            for (const auto &[loop, issue] : thin.refused)
                what += "thin chain refused, issue " + std::to_string(int(issue)) + "; ";
            std::size_t others{0};
            for (const Island &island : islands(object))
                if (island.layer_index == i)
                    for (const ExtrusionLoop *loop : island.loops) {
                        const Route *route{planned.planner.find(loop)};
                        others += route != nullptr && loop == route->members.back() &&
                            !route->members.front()->paths.front().role().is_external();
                    }
            what += std::to_string(others) + " other routes";
            cases[what].push_back(i);
        }
        const Report &report{only_report(planned.planner, &object)};
        std::string summary{std::string(route_name) + ", " + protection + ": " + std::to_string(object.layers().size()) + " layers, " +
            std::to_string(report.routed_layers) + " with a route, " + std::to_string(report.lined_up_layers) +
            " lined up."};
        for (const auto &[reason, count] : report.normal)
            summary += "\n  reason " + std::to_string(int(reason)) + " on " + std::to_string(count.first) +
                " layers, first at z " + std::to_string(count.second);
        for (const auto &[what, layers] : cases)
            summary += "\n  " + std::to_string(layers.size()) + " layers (" + std::to_string(layers.front()) + " to " +
                std::to_string(layers.back()) + "): " + what;
        WARN(summary);
    }
}

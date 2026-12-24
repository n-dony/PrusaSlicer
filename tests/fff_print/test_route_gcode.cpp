// Continuous routes: routes in the G-code.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <functional>
#include <set>

#include <tbb/parallel_for.h>

#include <boost/filesystem.hpp>
#include <boost/nowide/cstdio.hpp>

#include "libslic3r/GCode.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_fixtures.hpp"
#include "route_joint.hpp"

using namespace RouteTest;
using Catch::Approx;

namespace {

// The F values (mm/min) of the walls of one instance, one per layer above the first. Fails if a wall
// is not one unbroken extrusion.
std::vector<double> route_feedrates(const Sliced &sliced, const std::vector<GcodeLine> &lines)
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
            REQUIRE(breaks.accelerations == 0);
            REQUIRE(breaks.temperatures == 0);
            REQUIRE(breaks.speed_changes == 0);
            feedrates.push_back(lines[range.first].f);
        }
    }
    return feedrates;
}

void check_feedrate(const Sliced &sliced, const std::vector<GcodeLine> &lines, const double feedrate)
{
    for (const double f : route_feedrates(sliced, lines))
        REQUIRE(f == Approx(feedrate).margin(0.01));
}

// The F the bends of the routes of this print allow at this acceleration, on each layer above the first.
void check_bend_limit(const Sliced &sliced, const double acceleration)
{
    const Planned planned{sliced.print};
    const std::vector<double> feedrates{route_feedrates(sliced, parse(sliced.gcode))};
    REQUIRE(feedrates.size() == sliced.print.objects().front()->layers().size() - 1);
    for (std::size_t i = 0; i < feedrates.size(); ++i) {
        const Route *route{route_of(sliced.print, planned.planner, i + 1)};
        REQUIRE(route != nullptr);
        const double expected{60. * std::sqrt(acceleration * route->tightest_bend)};
        REQUIRE(expected < 6000.);
        CHECK(feedrates[i] == Approx(expected).margin(0.01));
    }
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

} // namespace

TEST_CASE("Routes G-code: a wall is one unbroken extrusion with one speed", "[Routes][Gcode]")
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

            // The lowest speed, that of the external.
            check_feedrate(*sliced, lines, 30. * 60.);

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
                    CHECK(lines[range.first].acceleration == 800.);
                    CHECK(lines[range.first].temperature == 190.);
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

TEST_CASE("Routes G-code: the cooling slowdown slows the whole wall evenly", "[Routes][Gcode]")
{
    for (const std::string logic : {"uniform_cooling", "consistent_surface", "proportional"}) {
        for (const std::string generator : {"classic", "arachne"}) {
            INFO(logic << ", " << generator);
            const auto sliced{slice(config_with({
                {"perimeter_generator", generator},
                {"cooling", "1"},
                {"slowdown_below_layer_time", "60"},
                {"fan_below_layer_time", "60"},
                {"min_print_speed", "5"},
                {"cooling_slowdown_logic", logic},
            }))};
            for (const double f : route_feedrates(*sliced, parse(sliced->gcode)))
                CHECK(f < 30. * 60.);
            CHECK(sliced->gcode.find(";_") == std::string::npos);
        }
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
        check_bend_limit(*sliced, 1000.);
        const std::vector<double> of_layers{route_feedrates(*sliced, parse(sliced->gcode))};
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
        const std::vector<double> of_layers{route_feedrates(*sliced, parse(sliced->gcode))};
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
        const Report &report{generator.routes().reports().at(object)};
        CHECK(report.routed_layers == layers - 1);
        CHECK(report.slowed_layers == (fast ? layers - 1 : 0));
    }
}

TEST_CASE("Routes G-code: the speed of a route is the lowest its loops would have", "[Routes][Gcode]")
{
    SECTION("any role") {
        const auto sliced{slice(config_with({{"second_internal_perimeter_speed", "20"}}))};
        check_feedrate(*sliced, parse(sliced->gcode), 20. * 60.);
    }
    SECTION("small perimeter speed of the inner loops only") {
        // The external is longer than a small perimeter, the two internals are not.
        const auto sliced{slice(config_with({{"small_perimeter_speed", "15"}}), 7.)};
        check_feedrate(*sliced, parse(sliced->gcode), 15. * 60.);
    }
    SECTION("volumetric limit") {
        const auto sliced{slice(config_with({{"max_volumetric_speed", "1.5"}}))};
        const Planned planned{sliced->print};
        const Route *route{route_of(sliced->print, planned.planner, 1)};
        REQUIRE(route != nullptr);
        check_feedrate(*sliced, parse(sliced->gcode), 60. * 1.5 / route->max_mm3_per_mm);
    }
    SECTION("speed 0: automatic") {
        const auto sliced{slice(config_with({
            {"external_perimeter_speed", "0"},
            {"first_internal_perimeter_speed", "0"},
            {"second_internal_perimeter_speed", "0"},
            {"perimeter_speed", "0"},
            {"max_volumetric_speed", "2"},
        }))};
        const Planned planned{sliced->print};
        const Route *route{route_of(sliced->print, planned.planner, 1)};
        REQUIRE(route != nullptr);
        check_feedrate(*sliced, parse(sliced->gcode), 60. * 2. / route->max_mm3_per_mm);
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
    const auto slowed = [&]() { return planned.planner.reports().at(object).slowed_layers; };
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
std::vector<std::vector<Vec2d>> route_starts(const Print &print)
{
    const Planned planned{print};
    std::vector<std::vector<Vec2d>> starts;
    for (const PrintObject *object : print.objects())
        for (std::size_t layer = 1; layer < object->layers().size(); ++layer) {
            starts.resize(std::max(starts.size(), layer + 1));
            std::set<const Route *> routes;
            for (const LayerRegion *region : object->layers()[layer]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                        for (const ExtrusionEntity *loop : island->entities)
                            if (const Route *route{planned.planner.find(loop)})
                                routes.insert(route);
            for (const Route *route : routes)
                for (const PrintInstance &instance : object->instances())
                    starts[layer].push_back(
                        unscaled(Point{route->path.front().path.front().point + instance.shift}));
        }
    return starts;
}

// Reads every move of the G-code, whatever wrote it, on the layers with routes (h = 0.2 mm). Each
// route must start at z - h/2 and at z again afterwards; the head goes down only there, straight;
// nothing goes below z - h/2; nothing moves sideways without extruding below the layer's height.
void check_head_heights(const Sliced &sliced)
{
    constexpr double height{0.2};
    constexpr double tolerance{0.001};
    const std::vector<std::vector<Vec2d>> starts{route_starts(sliced.print)};
    const std::vector<GcodeLine> lines{parse(sliced.gcode)};

    const auto start_at = [&starts](const int layer, const Vec2d &point) -> std::size_t {
        for (std::size_t i = 0; i < starts[layer].size(); ++i)
            if ((starts[layer][i] - point).norm() < 0.002)
                return i;
        return std::size_t(-1);
    };

    double layer_z{0.};
    bool arrived{false};
    std::vector<std::set<std::size_t>> started(starts.size());
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        const GcodeLine &before{lines[i - 1]};
        if (line.text.rfind(";Z:", 0) == 0) {
            layer_z = std::stod(line.text.substr(3));
            arrived = false;
        }
        if (line.layer < 1 || line.layer >= int(starts.size()) ||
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
        }
        if (arrived && !extrudes) {
            // Travels and wipes keep the height of the layer.
            if (moves_xy) {
                REQUIRE_FALSE(low);
                REQUIRE_FALSE(was_low);
            } else if (low && line.z < before.z - tolerance) {
                // The head goes down only above the start of a route.
                REQUIRE(start_at(line.layer, to) != std::size_t(-1));
            }
        }
        if (extrudes) {
            const std::size_t start{start_at(line.layer, from)};
            if (start != std::size_t(-1) && std::abs(before.z - (layer_z - height / 2.)) < tolerance)
                started[line.layer].insert(start);
        }
        arrived = arrived || line.z >= layer_z - tolerance;
    }
    for (std::size_t layer = 1; layer < starts.size(); ++layer) {
        INFO("layer " << layer);
        REQUIRE_FALSE(starts[layer].empty());
        CHECK(started[layer].size() == starts[layer].size());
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

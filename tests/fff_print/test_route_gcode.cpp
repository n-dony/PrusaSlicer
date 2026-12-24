// Continuous routes: routes in the G-code.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <tbb/parallel_for.h>

#include <boost/filesystem.hpp>
#include <boost/nowide/cstdio.hpp>

#include "libslic3r/GCode.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_fixtures.hpp"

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

// Stream A updates this case with STEP-11 if needed: it expects the path to end at the seam.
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
        REQUIRE((unscaled(route->path.back().path.back().point) - Vec2d{-5., -5.}).norm() < 2.);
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
        const auto sliced{slice(config_with(fast ? all_at_100 : Items{}))};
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

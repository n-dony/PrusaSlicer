/**
 * Mostly ported from t/gcode.t
 */

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <cstdio>
#include <memory>
#include <regex>
#include <fstream>
#include <sstream>

#include "libslic3r/GCode.hpp"
#include "libslic3r/GCode/PressureEqualizer.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Test;
using namespace Catch;

constexpr bool debug_files = false;

SCENARIO("Origin manipulation", "[GCode]") {
	Slic3r::GCodeGenerator gcodegen;
	WHEN("set_origin to (10,0)") {
    	gcodegen.set_origin(Vec2d(10,0));
    	REQUIRE(gcodegen.origin() == Vec2d(10, 0));
    }
	WHEN("set_origin to (10,0) and translate by (5, 5)") {
		gcodegen.set_origin(Vec2d(10,0));
		gcodegen.set_origin(gcodegen.origin() + Vec2d(5, 5));
		THEN("origin returns reference to point") {
    		REQUIRE(gcodegen.origin() == Vec2d(15,5));
    	}
    }
}


TEST_CASE("Wiping speeds", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
	    { "wipe", "1" },
        { "retract_layer_change", "0" },
    });
    bool have_wipe = false;
    std::vector<double> retract_speeds;
    bool extruded_on_this_layer = false;
    bool wiping_on_new_layer = false;

	GCodeReader parser;
    std::string gcode = Slic3r::Test::slice({TestMesh::cube_20x20x20}, config);
    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        if (line.travel() && line.dist_Z(self) != 0) {
            extruded_on_this_layer = false;
        } else if (line.extruding(self) && line.dist_XY(self) > 0) {
            extruded_on_this_layer = true;
        } else if (line.retracting(self) && line.dist_XY(self) > 0) {
            have_wipe = true;
            wiping_on_new_layer = !extruded_on_this_layer;
            const double f = line.has_f() ? line.f() : self.f();
            double move_time = line.dist_XY(self) / f;
            retract_speeds.emplace_back(std::abs(line.dist_E(self)) / move_time);
        }
    });
    CHECK(have_wipe);
    double expected_retract_speed = config.option<ConfigOptionFloats>("retract_speed")->get_at(0) * 60;
    for (const double retract_speed : retract_speeds) {
        INFO("Wipe moves don\'t retract faster than configured speed");
        CHECK(retract_speed < expected_retract_speed);
    }
    INFO("No wiping after layer change");
    CHECK(!wiping_on_new_layer);
}

bool has_moves_below_z_offset(const DynamicPrintConfig& config) {
	GCodeReader parser;
    std::string gcode = Slic3r::Test::slice({TestMesh::cube_20x20x20}, config);

    unsigned moves_below_z_offset{};
    double configured_offset = config.opt_float("z_offset");
    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        if (line.travel() && line.has_z() && line.z() < configured_offset) {
            moves_below_z_offset++;
        }
    });
    return moves_below_z_offset > 0;
}

TEST_CASE("Z moves with offset", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
	    { "z_offset", 5 },
        { "start_gcode", "" },
    });

    INFO("No lift");
    CHECK(!has_moves_below_z_offset(config));

    config.set_deserialize_strict({{ "retract_lift", "3" }});
    INFO("Lift < z offset");
    CHECK(!has_moves_below_z_offset(config));

    config.set_deserialize_strict({{ "retract_lift", "6" }});
    INFO("Lift > z offset");
    CHECK(!has_moves_below_z_offset(config));
}

std::optional<double> parse_axis(const std::string& line, const std::string& axis) {
    std::smatch matches;
    if (std::regex_search(line, matches, std::regex{axis + "(\\d+)"})) {
        std::string matchedValue = matches[1].str();
        return std::stod(matchedValue);
    }
    return std::nullopt;
}

/**
* This tests the following behavior:
* - complete objects does not crash
* - no hard-coded "E" are generated
* - Z moves are correctly generated for both objects
* - no travel moves go outside skirt
* - temperatures are set correctly
*/
TEST_CASE("Extrusion, travels, temperatures", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "gcode_comments", 1 },
        { "complete_objects", 1 },
        { "extrusion_axis", "A" },
        { "start_gcode", "" },  // prevent any default extra Z move
        { "layer_height", 0.4 },
        { "first_layer_height", 0.4 },
        { "temperature", "200" },
        { "first_layer_temperature", "210" },
        { "retract_length", "0" }
    });

    std::vector<double> z_moves;
    Points travel_moves;
    Points extrusions;
    std::vector<double> temps;

	GCodeReader parser;

    Print print;
    Model model;
    Test::init_print({TestMesh::cube_20x20x20}, print, model, config, false, 2);
    std::string gcode = Test::gcode(print);

    if constexpr (debug_files) {
        std::ofstream gcode_file{"sequential_print.gcode"};
        gcode_file << gcode;
    }

    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        INFO("Unexpected E argument");
        CHECK(!line.has_e());

        if (line.has_z() && std::abs(line.dist_Z(self)) > 0) {
            z_moves.emplace_back(line.z());
        }
        if (line.has_x() || line.has_y()) {
            if (line.extruding(self) || line.has_unknown_axis()) {
                extrusions.emplace_back(scaled(line.x()), scaled(line.y()));
            } else if (!extrusions.empty()){ // skip initial travel move to first skirt point
                travel_moves.emplace_back(scaled(line.x()), scaled(line.y()));
            }
        } else if (line.cmd_is("M104") || line.cmd_is("M109")) {
            const std::optional<double> parsed_temperature = parse_axis(line.raw(), "S");
            if (!parsed_temperature) {
                FAIL("Failed to parse temperature!");
            }
            if (temps.empty() || temps.back() != parsed_temperature) {
                temps.emplace_back(*parsed_temperature);
            }
        }
    });

    // Remove last travel_moves returning to origin
    if (travel_moves.back().x() == 0 && travel_moves.back().y() == 0) {
        travel_moves.pop_back();
    }

    const unsigned layer_count = 20 / 0.4;
    INFO("Complete_objects generates the correct number of Z moves.");
    CHECK(z_moves.size() == layer_count * 2);
    auto first_moves = tcb::span{z_moves}.subspan(0, layer_count);
    auto second_moves = tcb::span{z_moves}.subspan(layer_count);

    CHECK( std::vector(first_moves.begin(), first_moves.end()) == std::vector(second_moves.begin(), second_moves.end()));
    const Polygon convex_hull{Geometry::convex_hull(extrusions)};
    INFO("All travel moves happen within skirt.");
    for (const Point& travel_move : travel_moves) {
        CHECK(convex_hull.contains(travel_move));
    }
    INFO("Expected temperature changes");
    CHECK(temps == std::vector<double>{210, 200, 210, 200, 0});
}


TEST_CASE("Used filament", "[GCode]") {
    DynamicPrintConfig config1 = Slic3r::DynamicPrintConfig::full_print_config();
    config1.set_deserialize_strict({
        { "retract_length", "0" },
        { "use_relative_e_distances", 1 },
        { "layer_gcode", "G92 E0\n" },
    });
    Print print1;
    Model model1;
    Test::init_print({TestMesh::cube_20x20x20}, print1, model1, config1);
    Test::gcode(print1);

    DynamicPrintConfig config2 = Slic3r::DynamicPrintConfig::full_print_config();
    config2.set_deserialize_strict({
        { "retract_length", "999" },
        { "use_relative_e_distances", 1 },
        { "layer_gcode", "G92 E0\n" },
    });
    Print print2;
    Model model2;
    Test::init_print({TestMesh::cube_20x20x20}, print2, model2, config2);
    Test::gcode(print2);

    INFO("Final retraction is not considered in total used filament");
    CHECK(print1.print_statistics().total_used_filament == print2.print_statistics().total_used_filament);
}

void check_m73s(Print& print){
    std::vector<double> percent{};
    bool got_100 = false;
    bool extruding_after_100 = 0;

	GCodeReader parser;
    std::string gcode = Slic3r::Test::gcode(print);
    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {

        if (line.cmd_is("M73")) {
            std::optional<double> p = parse_axis(line.raw(), "P");
            if (!p) {
                FAIL("Failed to parse percent");
            }
            percent.emplace_back(*p);
            got_100 = p == Approx(100);
        }
        if (line.extruding(self) && got_100) {
            extruding_after_100 = true;
        }
    });
    INFO("M73 is never given more than 100%");
    for (const double value : percent) {
        CHECK(value <= 100);
    }
    INFO("No extrusions after M73 P100.");
    CHECK(!extruding_after_100);
}


TEST_CASE("M73s have correct percent values", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();

    SECTION("Single object") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
            {" raft_layers", 3 },
        });

        Print print;
        Model model;
        Test::init_print({TestMesh::cube_20x20x20}, print, model, config);
        check_m73s(print);
    }

    SECTION("Two copies of single object") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
        });
        Print print;
        Model model;

        Test::init_print({TestMesh::cube_20x20x20}, print, model, config, false, 2);
        check_m73s(print);

        if constexpr (debug_files) {
            std::ofstream gcode_file{"M73_2_copies.gcode"};
            gcode_file << Test::gcode(print);
        }
    }

    SECTION("Two objects") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
        });
        Print print;
        Model model;
        Test::init_print({TestMesh::cube_20x20x20, TestMesh::cube_20x20x20}, print, model, config);
        check_m73s(print);
    }

    SECTION("One layer object") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
        });
        Print print;
        Model model;
        TriangleMesh test_mesh{mesh(TestMesh::cube_20x20x20)};
        const auto layer_height = static_cast<float>(config.opt_float("layer_height"));
        test_mesh.scale(Vec3f{1.0F, 1.0F, layer_height/20.0F});
        Test::init_print({test_mesh}, print, model, config);
        check_m73s(print);

        if constexpr (debug_files) {
            std::ofstream gcode_file{"M73_one_layer.gcode"};
            gcode_file << Test::gcode(print);
        }
    }
}


TEST_CASE("M201 for acceleation reset", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
	    { "gcode_flavor", "repetier" },
        { "default_acceleration", 1337 },
    });

	GCodeReader parser;
    std::string gcode = Slic3r::Test::slice({TestMesh::cube_with_hole}, config);

    bool has_accel = false;
    bool has_m204 = false;

    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        if (line.cmd_is("M201") && line.has_x() && line.has_y()) {
            if (line.x() == 1337 && line.y() == 1337) {
                has_accel = true;
            }
        }
        if (line.cmd_is("M204") && line.raw().find('S') != std::string::npos) {
            has_m204 = true;
        }
    });

    INFO("M201 is generated for repetier firmware.");
    CHECK(has_accel);
    INFO("M204 is not generated for repetier firmware");
    CHECK(!has_m204);
}


// One layer of extrusions for the pressure equalizer, each with its role tag as GCodeGenerator writes it.
static std::string equalize(const std::vector<std::pair<GCodeExtrusionRole, int>> &moves)
{
    GCodeConfig config;
    config.apply(FullPrintConfig::defaults(), true);
    config.use_relative_e_distances.value = true;
    config.max_volumetric_extrusion_rate_slope_positive.value = 1.;
    config.max_volumetric_extrusion_rate_slope_negative.value = 1.;

    std::string gcode;
    double      x = 0.;
    for (const auto &[role, feedrate] : moves) {
        x += 20.;
        gcode += ";_EXTRUSION_ROLE:" + std::to_string(int(role)) + "\n";
        gcode += "G1 F" + std::to_string(feedrate) + ";_EXTRUDE_SET_SPEED\n";
        gcode += "G1 X" + std::to_string(int(x)) + " Y0 E1\n";
        gcode += ";_EXTRUDE_END\n";
    }

    PressureEqualizer equalizer(config);
    equalizer.process_layer(LayerResult{gcode, 0});
    return equalizer.process_layer(LayerResult::make_nop_layer_result()).gcode;
}

TEST_CASE("Fork: the pressure equalizer treats all inner walls as one role", "[GCode]")
{
    // Upstream has one role for all inner walls and the equalizer keeps state per role. Around an
    // ironing move that state decides how fast the flow may rise.
    const auto print = [](const GCodeExtrusionRole first, const GCodeExtrusionRole second) {
        return equalize({ { first, 3000 }, { GCodeExtrusionRole::Ironing, 3000 }, { second, 600 },
            { second, 6000 }, { second, 6000 } });
    };

    const std::string upstream = print(GCodeExtrusionRole::Perimeter, GCodeExtrusionRole::Perimeter);
    // The equalizer is at work: it splits some of the five moves to change their speed along the way.
    size_t moves = 0;
    for (size_t at = upstream.find("G1 X"); at != std::string::npos; at = upstream.find("G1 X", at + 1))
        ++ moves;
    REQUIRE(moves > 5);
    CHECK(print(GCodeExtrusionRole::FirstInternalPerimeter, GCodeExtrusionRole::SecondInternalPerimeter) == upstream);
}

namespace {
// One run of short fast moves of an inner wall which ends slow, long enough that the equalizer's window of 128
// lines decides where the flow starts to fall. `change` is what the generator writes at its middle, where a path
// of the next inner wall starts.
std::string inner_wall_run(const std::string &change)
{
    std::string gcode = ";_EXTRUSION_ROLE:" + std::to_string(int(GCodeExtrusionRole::FirstInternalPerimeter)) + "\n";
    gcode += "G1 F3000;_EXTRUDE_SET_SPEED;_INTERNAL_PERIMETER1\n";
    double x = 0.;
    auto   move = [&gcode, &x]() {
        char line[64];
        snprintf(line, sizeof(line), "G1 X%.1f Y0 E0.02\n", x += 0.5);
        gcode += line;
    };
    for (int i = 0; i < 200; ++ i) {
        if (i == 150)
            gcode += ";_EXTRUDE_END\n" + change + "G1 F3000;_EXTRUDE_SET_SPEED\n";
        move();
    }
    gcode += ";_EXTRUDE_END\nG1 F600;_EXTRUDE_SET_SPEED\n";
    for (int i = 0; i < 10; ++ i)
        move();
    return gcode + ";_EXTRUDE_END\n";
}

std::string equalize_text(const std::string &gcode)
{
    GCodeConfig config;
    config.apply(FullPrintConfig::defaults(), true);
    config.use_relative_e_distances.value = true;
    config.max_volumetric_extrusion_rate_slope_positive.value = 1.;
    config.max_volumetric_extrusion_rate_slope_negative.value = 1.;
    PressureEqualizer equalizer(config);
    equalizer.process_layer(LayerResult{gcode, 0});
    return equalizer.process_layer(LayerResult::make_nop_layer_result()).gcode;
}

std::string without_type_lines(const std::string &gcode)
{
    std::string        out, line;
    std::istringstream in(gcode);
    while (std::getline(in, line))
        if (line.rfind(";TYPE:", 0) != 0)
            out += line + "\n";
    return out;
}
} // namespace

TEST_CASE("Fork: the names of the inner walls change nothing in the pressure equalizer", "[GCode]")
{
    // Upstream writes nothing where one inner wall follows another. The fork writes the role tag and the name
    // of the new wall, after a tag which says that upstream has no such line.
    const std::string fork_change =
        ";_EXTRUSION_ROLE:" + std::to_string(int(GCodeExtrusionRole::SecondInternalPerimeter)) + "\n" +
        std::string(PressureEqualizer::UNCOUNTED_LINE_TAG) + "\n;TYPE:Second internal perimeter\n";
    const std::string input    = inner_wall_run("");
    const std::string upstream = equalize_text(input);
    const std::string fork     = equalize_text(inner_wall_run(fork_change));

    // The equalizer is at work: it slows the fast moves before the slow ones down.
    REQUIRE(upstream != input);
    CHECK(fork.find(PressureEqualizer::UNCOUNTED_LINE_TAG) == std::string::npos);
    CHECK(fork.find(";TYPE:Second internal perimeter") != std::string::npos);
    CHECK(without_type_lines(fork) == upstream);
}

TEST_CASE("Fork: without a bridge pass the travel height is rounded as upstream does", "[GCode]")
{
    // A lift of 0.2005 puts the lifted height on the half of the last digit written, so one nanometre in the
    // height of the layer decides it. Upstream keeps the layer height in float, which gives these values.
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config_with({
        { "layer_height",          "0.2" },
        { "first_layer_height",    "0.2" },
        { "perimeters",            "1" },
        { "fill_density",          "0" },
        { "top_solid_layers",      "0" },
        { "bottom_solid_layers",   "0" },
        { "skirts",                "0" },
        { "travel_ramping_lift",   "0" },
        { "retract_lift",          "0.2005" },
        { "retract_before_travel", "1" },
    });
    // Two objects, so that there is a travel long enough for a lift on every layer.
    const std::string gcode = Slic3r::Test::slice({ TestMesh::cube_20x20x20, TestMesh::cube_20x20x20 }, config);

    for (const char *lifted : { "G1 Z1.601 ", "G1 Z2.801 ", "G1 Z4.401 " }) {
        INFO(lifted);
        CHECK(gcode.find(lifted) != std::string::npos);
    }
}

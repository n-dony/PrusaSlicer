#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <numeric>
#include <sstream>

#include "test_data.hpp" // get access to init_print, etc

#include "libslic3r/Config.hpp"
#include "libslic3r/GCode.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/GCode/CoolingBuffer.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;

std::unique_ptr<CoolingBuffer> make_cooling_buffer(
    GCodeGenerator                  &gcode,
    const DynamicPrintConfig        &config         = DynamicPrintConfig{}, 
    const std::vector<unsigned int> &extruder_ids   = { 0 })
{
    PrintConfig print_config;
    print_config.apply(config, true); // ignore_nonexistent
    gcode.apply_print_config(print_config);
    gcode.set_layer_count(10);
    gcode.writer().set_extruders(extruder_ids);
    gcode.writer().set_extruder(0);
    return std::make_unique<CoolingBuffer>(gcode);
}

SCENARIO("Cooling unit tests", "[Cooling]") {
    const std::string   gcode1        = "G1 X100 E1 F3000\n";
    // 2 sec
    const double        print_time1   = 100. / (3000. / 60.);
    const std::string   gcode2        = gcode1 + "G1 X0 E1 F3000\n";
    // 4 sec
    const double        print_time2   = 2. * print_time1;

    auto config = DynamicPrintConfig::full_print_config_with({
        // Default cooling settings.
        { "bridge_fan_speed",            "100" },
        { "cooling",                     "1" },
        { "fan_always_on",               "0" },
        { "fan_below_layer_time",        "60" },
        { "max_fan_speed",               "100" },
        { "min_print_speed",             "10" },
        { "slowdown_below_layer_time",   "5" },
        // Default print speeds.
        { "bridge_speed",                60 },
        { "external_perimeter_speed",    "50%" },
        { "first_layer_speed",           30 },
        { "gap_fill_speed",              20 },
        { "infill_speed",                80 },
        { "perimeter_speed",             60 },
        { "small_perimeter_speed",       15 },
        { "solid_infill_speed",          20 },
        { "top_solid_infill_speed",      15 },
        { "max_print_speed",             80 },
        // Override for tests.
        { "disable_fan_first_layers",    "0" }
    });

    WHEN("G-code block 3") {
        THEN("speed is not altered when elapsed time is greater than slowdown threshold") {
            // Print time of gcode.
            const double print_time = 100. / (3000. / 60.);
            //FIXME slowdown_below_layer_time is rounded down significantly from 1.8s to 1s.
            config.set_deserialize_strict({ { "slowdown_below_layer_time", { int(print_time * 0.999) } } });
            GCodeGenerator gcodegen;
            auto buffer = make_cooling_buffer(gcodegen, config);
            std::string gcode = buffer->process_layer("G1 F3000;_EXTRUDE_SET_SPEED\nG1 X100 E1", 0, true);
            bool speed_not_altered = gcode.find("F3000") != gcode.npos;
            REQUIRE(speed_not_altered);
        }
    }

    WHEN("G-code block 4") {
        const std::string gcode_src = 
            "G1 X50 F2500\n"
            "G1 F3000;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n"
            "G1 E4 F400";
        // Print time of gcode.
        const double print_time = 50. / (2500. / 60.) + 100. / (3000. / 60.) + 4. / (400. / 60.);
        config.set_deserialize_strict({ { "slowdown_below_layer_time", { int(print_time * 1.001) } } });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        std::string gcode = buffer->process_layer(gcode_src, 0, true);
        THEN("speed is altered when elapsed time is lower than slowdown threshold") {
            bool speed_is_altered = gcode.find("F3000") == gcode.npos;
            REQUIRE(speed_is_altered);
        }
        THEN("speed is not altered for travel moves") {
            bool speed_not_altered = gcode.find("F2500") != gcode.npos;
            REQUIRE(speed_not_altered);
        }
        THEN("speed is not altered for extruder-only moves") {
            bool speed_not_altered = gcode.find("F400") != gcode.npos;
            REQUIRE(speed_not_altered);   
        }
    }

    WHEN("G-code block 1") {
        THEN("fan is not activated when elapsed time is greater than fan threshold") {
            config.set_deserialize_strict({
                { "fan_below_layer_time"      , int(print_time1 * 0.88) },
                { "slowdown_below_layer_time" , int(print_time1 * 0.99) }
            });
            GCodeGenerator gcodegen;
            auto buffer = make_cooling_buffer(gcodegen, config);
            std::string gcode = buffer->process_layer(gcode1, 0, true);
            bool fan_not_activated = gcode.find("M106") == gcode.npos;
            REQUIRE(fan_not_activated);      
        }
    }
    WHEN("G-code block 1 with two extruders") {
        config.set_deserialize_strict({
            { "cooling",                   "1, 0" },
            { "fan_below_layer_time",      { int(print_time2 + 1.), int(print_time2 + 1.) } },
            { "slowdown_below_layer_time", { int(print_time2 + 2.), int(print_time2 + 2.) } }
        });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config, { 0, 1 });
        std::string gcode = buffer->process_layer(gcode1 + "T1\nG1 X0 E1 F3000\n", 0, true);
        THEN("fan is activated for the 1st tool") {
            bool ok = gcode.find("M106") == 0;
            REQUIRE(ok);      
        }
        THEN("fan is disabled for the 2nd tool") {
            bool ok = gcode.find("\nM107") > 0;
            REQUIRE(ok);      
        }
    }
    WHEN("G-code block 2") {
        THEN("slowdown is computed on all objects printing at the same Z") {
            config.set_deserialize_strict({ { "slowdown_below_layer_time", int(print_time2 * 0.99) } });
            GCodeGenerator gcodegen;
            auto buffer = make_cooling_buffer(gcodegen, config);
            std::string gcode = buffer->process_layer(gcode2, 0, true);
            bool ok = gcode.find("F3000") != gcode.npos;
            REQUIRE(ok);      
        }
        THEN("fan is not activated on all objects printing at different Z") {
            config.set_deserialize_strict({ 
                { "fan_below_layer_time",      int(print_time2 * 0.65) },
                { "slowdown_below_layer_time", int(print_time2 * 0.7) }
            });
            GCodeGenerator gcodegen;
            auto buffer = make_cooling_buffer(gcodegen, config);
            // use an elapsed time which is < the threshold but greater than it when summed twice
            std::string gcode = buffer->process_layer(gcode2, 0, true) + buffer->process_layer(gcode2, 1, true);
            bool fan_not_activated = gcode.find("M106") == gcode.npos;
            REQUIRE(fan_not_activated);      
        }
        THEN("fan is activated on all objects printing at different Z") {
            // use an elapsed time which is < the threshold even when summed twice
            config.set_deserialize_strict({ 
                { "fan_below_layer_time",      int(print_time2 + 1) },
                { "slowdown_below_layer_time", int(print_time2 + 1) }
            });
            GCodeGenerator gcodegen;
            auto buffer = make_cooling_buffer(gcodegen, config);
            // use an elapsed time which is < the threshold but greater than it when summed twice
            std::string gcode = buffer->process_layer(gcode2, 0, true) + buffer->process_layer(gcode2, 1, true);
            bool fan_activated = gcode.find("M106") != gcode.npos;
            REQUIRE(fan_activated);      
        }
    }
}

SCENARIO("Cooling integration tests", "[Cooling]") {
    GIVEN("overhang") {
        auto config = Slic3r::DynamicPrintConfig::full_print_config_with({
            { "cooling",                    { 1 } },
            { "bridge_fan_speed",           { 100 } },
            { "fan_below_layer_time",       { 0 } },
            { "slowdown_below_layer_time",  { 0 } },
            { "bridge_speed",               99 },
            { "enable_dynamic_overhang_speeds", false },
            // internal bridges use solid_infil speed
            { "bottom_solid_layers",        1 },
            // internal bridges use solid_infil speed
        });
    
        GCodeReader parser;
        int fan = 0;
        int fan_with_incorrect_speeds = 0;
        int fan_with_incorrect_print_speeds = 0;
        int bridge_with_no_fan = 0;
        const double bridge_speed = config.opt_float("bridge_speed") * 60;
        parser.parse_buffer(
            Slic3r::Test::slice({ Slic3r::Test::TestMesh::overhang }, config),
            [&fan, &fan_with_incorrect_speeds, &fan_with_incorrect_print_speeds, &bridge_with_no_fan, bridge_speed]
                (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line)
        {
            if (line.cmd_is("M106")) {
                line.has_value('S', fan);
                if (fan != 255)
                    ++ fan_with_incorrect_speeds;
            } else if (line.cmd_is("M107")) {
                fan = 0;
            } else if (line.extruding(self) && line.dist_XY(self) > 0) {
                if (is_approx<double>(line.new_F(self), bridge_speed)) {
                    if (fan != 255)
                        ++ bridge_with_no_fan;
                } else {
                    if (fan != 0)
                        ++ fan_with_incorrect_print_speeds;
                }
            }
        });
        THEN("bridge fan speed is applied correctly") {
            REQUIRE(fan_with_incorrect_speeds == 0);
        }
        THEN("bridge fan is only turned on for bridges") {
            REQUIRE(fan_with_incorrect_print_speeds == 0);
        }
        THEN("bridge fan is turned on for all bridges") {
            REQUIRE(bridge_with_no_fan == 0);
        }
    }
    GIVEN("20mm cube") {
        auto config = Slic3r::DynamicPrintConfig::full_print_config_with({
            { "cooling",                    { 1 } },
            { "fan_below_layer_time",       { 0 } },
            { "slowdown_below_layer_time",  { 10 } },
            { "min_print_speed",            { 0 } },
            { "start_gcode",                "" },
            { "first_layer_speed",          "100%" },
            { "external_perimeter_speed",   99 }
        });
        GCodeReader parser;
        const double external_perimeter_speed = config.opt<ConfigOptionFloatOrPercent>("external_perimeter_speed")->value * 60;
        std::vector<double> layer_times;
        // z => 1
        std::map<coord_t, int> layer_external;
        parser.parse_buffer(
            Slic3r::Test::slice({ Slic3r::Test::TestMesh::cube_20x20x20 }, config),
            [&layer_times, &layer_external, external_perimeter_speed]
                (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line)
        {
            if (line.cmd_is("G1")) {
                if (line.dist_Z(self) != 0) {
                    layer_times.emplace_back(0.);
                    layer_external[scaled<coord_t>(line.new_Z(self))] = 0;
                }
                double l = line.dist_XY(self);
                if (l == 0)
                    l = line.dist_E(self);
                if (l == 0)
                    l = line.dist_Z(self);
                if (l > 0.) {
                    if (!layer_times.empty()) { // Ignore anything before first z move.
                        layer_times.back() += 60. * std::abs(l) / line.new_F(self);
                    }
                }
                if (line.has('F') && line.f() == external_perimeter_speed)
                    ++ layer_external[scaled<coord_t>(self.z())];
            }
        });            
        THEN("slowdown_below_layer_time is honored") {
            // Account for some inaccuracies.
            const double slowdown_below_layer_time = config.opt<ConfigOptionInts>("slowdown_below_layer_time")->values.front() - 0.5;
            size_t minimum_time_honored = std::count_if(layer_times.begin(), layer_times.end(), 
                [slowdown_below_layer_time](double t){ return t > slowdown_below_layer_time; });
            REQUIRE(minimum_time_honored == layer_times.size());
        }
        THEN("slowdown_below_layer_time does not alter external perimeters") {
            // Broken by Vojtech
            // check that all layers have at least one unaltered external perimeter speed
            // my $external = all { $_ > 0 } values %layer_external;
            // ok $external, '';
        }
    }
}

// Collect the emitted feedrates (mm/min) of all XY extrusion moves in the given G-code.
static std::vector<int> extrusion_feedrates_mm_per_min(const std::string &gcode)
{
    std::vector<int> feedrates;
    GCodeReader parser;
    parser.parse_buffer(gcode, [&feedrates](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (line.cmd() != "G1")
            return;
        const std::string &raw = line.raw();
        const size_t       comment = raw.find(';');
        const std::string  cmd_part = raw.substr(0, comment == std::string::npos ? raw.size() : comment);
        if (cmd_part.find('E') != std::string::npos &&
            (cmd_part.find('X') != std::string::npos || cmd_part.find('Y') != std::string::npos)) {
            const float f = line.new_F(self);
            if (f > 0.f)
                feedrates.push_back(int(f + 0.5f));
        }
    });
    return feedrates;
}

SCENARIO("Fork: saturating slowdown must never go below min_print_speed", "[Cooling]")
{
    // A slowdown target far above any achievable layer time saturates the slowdown:
    // every adjustable line is slowed to its floor. No emitted extrusion feedrate may
    // end up below min_print_speed (15 mm/s = F900), whatever the slowdown logic.
    auto config = DynamicPrintConfig::full_print_config_with({
        { "cooling",                     "1" },
        { "min_print_speed",             15 },
        { "slowdown_below_layer_time",    100 },
        { "disable_fan_first_layers",    "0" }
    });

    GIVEN("uniform cooling, one speed block") {
        config.set_deserialize_strict({ { "cooling_slowdown_logic", "uniform_cooling" } });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        std::string gcode = buffer->process_layer(
            "G1 F2700;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n", 1, true);
        THEN("no extrusion feedrate is below min_print_speed") {
            for (const int f : extrusion_feedrates_mm_per_min(gcode))
                REQUIRE(f >= 899);
        }
    }

    GIVEN("uniform cooling, two speed blocks at different speeds") {
        config.set_deserialize_strict({ { "cooling_slowdown_logic", "uniform_cooling" } });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        std::string gcode = buffer->process_layer(
            "G1 F2700;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n"
            "G1 F1800;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n", 1, true);
        THEN("no extrusion feedrate is below min_print_speed") {
            for (const int f : extrusion_feedrates_mm_per_min(gcode))
                REQUIRE(f >= 899);
        }
    }

    GIVEN("deferred combine group, uniform cooling, saturating slowdown") {
        // The fork's combine-group shape: a sub-layer chunk buffered without flush,
        // the group top flushed with it — the whole group slowed as one unit.
        config.set_deserialize_strict({ { "cooling_slowdown_logic", "uniform_cooling" } });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        buffer->process_layer(
            "G1 F2700;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n", 1, false, true);
        std::string gcode = buffer->process_layer(
            "G1 F2700;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n", 2, true, false);
        THEN("no extrusion feedrate is below min_print_speed") {
            const std::vector<int> feedrates = extrusion_feedrates_mm_per_min(gcode);
            REQUIRE(! feedrates.empty());
            for (const int f : feedrates) {
                INFO("feedrate " << f << " mm/min");
                REQUIRE(f >= 899);
            }
        }
    }

    GIVEN("uniform cooling, many short lines at mixed speeds") {
        config.set_deserialize_strict({ { "cooling_slowdown_logic", "uniform_cooling" } });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        std::string gcode = buffer->process_layer(
            "G1 F2700;_EXTRUDE_SET_SPEED\n"
            "G1 X10 E1\n"
            "G1 X20 E1\n"
            "G1 X30 E1\n"
            ";_EXTRUDE_END\n"
            "G1 F4200;_EXTRUDE_SET_SPEED\n"
            "G1 X10 E1\n"
            "G1 X10 E1\n"
            ";_EXTRUDE_END\n"
            "G1 F1200;_EXTRUDE_SET_SPEED\n"
            "G1 X10 E1\n"
            ";_EXTRUDE_END\n", 1, true);
        THEN("no extrusion feedrate is below min_print_speed") {
            for (const int f : extrusion_feedrates_mm_per_min(gcode)) {
                INFO("feedrate " << f << " mm/min");
                REQUIRE(f >= 899);
            }
        }
    }

    GIVEN("consistent surface with a transition distance, long block, extra lines after") {
        // A 100 mm block at F2700 with a 20 mm non-adjustable tail: the adjustable part
        // slows down, the tail keeps its speed. Both emitted feedrates must be at or
        // above min_print_speed — the split emission must not apply the adjustable
        // part's feedrate to the whole move.
        config.set_deserialize_strict({
            { "cooling_slowdown_logic", "consistent_surface" },
            { "cooling_perimeter_transition_distance", 20 },
        });
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        std::string gcode = buffer->process_layer(
            "G1 F2700;_EXTRUDE_SET_SPEED\n"
            "G1 X100 E1\n"
            ";_EXTRUDE_END\n"
            "G1 F1200;_EXTRUDE_SET_SPEED\n"
            "G1 X50 E1\n"
            ";_EXTRUDE_END\n", 1, true);
        THEN("no extrusion feedrate is below min_print_speed") {
            const std::vector<int> feedrates = extrusion_feedrates_mm_per_min(gcode);
            REQUIRE(! feedrates.empty());
            for (const int f : feedrates) {
                INFO("feedrate " << f << " mm/min");
                REQUIRE(f >= 899);
            }
        }
    }
}

namespace {
// All "M106 S<value>" values of a G-code text, in order.
std::vector<int> fan_values(const std::string &gcode)
{
    std::vector<int> out;
    std::istringstream in(gcode);
    std::string line;
    while (std::getline(in, line))
        if (line.compare(0, 6, "M106 S") == 0)
            out.push_back(std::atoi(line.c_str() + 6));
    return out;
}
// The fan value (0..255, truncated as GCodeWriter::set_fan does) of the interpolation between max_fan_speed and min_fan_speed for a layer time.
int expected_fan_255(double layer_time, double slowdown_below, double fan_below, double min_fan, double max_fan)
{
    const double t   = (layer_time - slowdown_below) / (fan_below - slowdown_below);
    const int    pct = int(std::floor(t * min_fan + (1. - t) * max_fan) + 0.5);
    return int(pct / 100. * 255.);
}
}

SCENARIO("Fan group: levels of one print_z share one fan value", "[Cooling]")
{
    // slowdown_below_layer_time is below every chunk time, so the slowdown does not interfere
    // and the fan is the pure interpolation between max_fan_speed and min_fan_speed.
    auto config = DynamicPrintConfig::full_print_config_with({
        { "cooling",                   "1" },
        { "fan_always_on",             "0" },
        { "min_fan_speed",             "40" },
        { "max_fan_speed",             "100" },
        { "slowdown_below_layer_time", "1" },
        { "fan_below_layer_time",      "60" },
        { "min_print_speed",           "10" },
        { "disable_fan_first_layers",  "0" },
        { "full_fan_speed_layer",      "0" },
    });
    // 2 s lower level chunks, a 20 s top chunk.
    // Every chunk starts with ;LAYER_CHANGE and ends with an M204 line like the real layer G-code, so that
    // the chunk boundary lies in a raw-text gap, where the fan is emitted.
    const std::string lower1 = ";LAYER_CHANGE\nG1 F3000;_EXTRUDE_SET_SPEED\nG1 X100 E1\n;_EXTRUDE_END\nM204 P3000\n";
    const std::string lower2 = ";LAYER_CHANGE\nG1 F3000;_EXTRUDE_SET_SPEED\nG1 X0 E1\n;_EXTRUDE_END\nM204 P3000\n";
    std::string top = ";LAYER_CHANGE\nG1 F3000;_EXTRUDE_SET_SPEED\n";
    for (int i = 0; i < 10; ++ i)
        top += (i % 2 == 0) ? "G1 X100 E1\n" : "G1 X0 E1\n";
    top += ";_EXTRUDE_END\nM204 P3000\n";
    const int fan_lower = expected_fan_255(2.,  1., 60., 40., 100.);
    const int fan_top   = expected_fan_255(20., 1., 60., 40., 100.);
    const int fan_group = expected_fan_255(24., 1., 60., 40., 100.);
    REQUIRE(fan_lower != fan_top);
    REQUIRE(fan_group != fan_top);

    auto run = [&](size_t g1, size_t g2, size_t g3) {
        GCodeGenerator gcodegen;
        auto buffer = make_cooling_buffer(gcodegen, config);
        std::string out;
        out += buffer->process_layer(lower1, 3, false, true, g1);
        out += buffer->process_layer(lower2, 3, false, true, g2);
        out += buffer->process_layer(top,    3, true,  false, g3);
        return fan_values(out);
    };

    GIVEN("chunks without a fan group") {
        const std::vector<int> fans = run(0, 0, 0);
        THEN("every chunk has the fan of its own time (unchanged behavior)") {
            REQUIRE(fans == std::vector<int>{ fan_lower, fan_top });
        }
    }
    GIVEN("two lower chunks and the top chunk tagged with one fan group") {
        const std::vector<int> fans = run(7, 7, 7);
        THEN("the whole group has the single fan value of the summed time") {
            REQUIRE(fans == std::vector<int>{ fan_group });
        }
    }
    GIVEN("the lower chunks and the top chunk in different fan groups") {
        const std::vector<int> fans = run(7, 7, 8);
        THEN("each group has the fan of its own total") {
            REQUIRE(fans == std::vector<int>{ expected_fan_255(4., 1., 60., 40., 100.), fan_top });
        }
    }
}

SCENARIO("Fork: support layers are cooled with their object layer, as upstream", "[Cooling]")
{
    // A support layer between two object layers is buffered and written with the next object layer. Upstream
    // cools the two as one layer: one fan value from their summed time and the number of the object layer.
    auto config = DynamicPrintConfig::full_print_config_with({
        { "cooling",                   "1" },
        { "fan_always_on",             "0" },
        { "min_fan_speed",             "40" },
        { "max_fan_speed",             "100" },
        { "slowdown_below_layer_time", "1" },
        { "fan_below_layer_time",      "60" },
        { "min_print_speed",           "10" },
        { "disable_fan_first_layers",  "0" },
        { "full_fan_speed_layer",      "6" },
    });
    const std::string support = ";LAYER_CHANGE\nG1 F3000;_EXTRUDE_SET_SPEED\nG1 X100 E1\n;_EXTRUDE_END\nM204 P3000\n";
    std::string object = ";LAYER_CHANGE\nG1 F3000;_EXTRUDE_SET_SPEED\n";
    for (int i = 0; i < 10; ++ i)
        object += (i % 2 == 0) ? "G1 X0 E1\n" : "G1 X100 E1\n";
    object += ";_EXTRUDE_END\nM204 P3000\n";

    GCodeGenerator one_gcodegen;
    const std::string as_one_layer = make_cooling_buffer(one_gcodegen, config)->process_layer(support + object, 3, true);
    REQUIRE(fan_values(as_one_layer).size() == 1);

    GCodeGenerator gcodegen;
    auto buffer = make_cooling_buffer(gcodegen, config);
    std::string out = buffer->process_layer(support, 1, false);
    out += buffer->process_layer(object, 3, true);

    CHECK(out == as_one_layer);
}

// Continuous routes: option registration, validation and invalidation.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <boost/filesystem.hpp>

#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include "test_data.hpp"

using namespace Slic3r;

namespace {

// Key and default (D1 to D5 of the plan).
const std::vector<std::pair<std::string, std::string>> route_defaults = {
    {"continuous_route", "off"},
    {"continuous_route_protection", "no_opening"},
    {"continuous_route_link_length", "5"},
    {"continuous_route_overlap", "75%"},
    {"continuous_route_ramp_length", "3"},
    {"continuous_route_crossing_taper", "0%"},
    {"continuous_route_steepness", "12"},
    {"continuous_route_small_loops", "after"},
    {"continuous_route_max_seam_move", "0"},
    {"continuous_route_max_step_move", "0"},
    {"continuous_route_max_overhang", "75%"},
    {"continuous_route_join_at_infill", "0"},
    {"continuous_route_seam_without_infill", "seam_settings"},
    {"continuous_route_thin_wall_order", "hole_last"},
    {"continuous_route_min_joint_flow", "15%"},
    // 'Continuous route: fine tuning'.
    {"continuous_route_joint_lag", "0.5"},
    {"continuous_route_joint_lag_inner", "0.4"},
    {"continuous_route_joint_lag_hole", "0.25"},
    {"continuous_route_fade_lag", "0.8"},
    {"continuous_route_joint_extra_flow", "2%"},
    {"continuous_route_last_step_lag", "0.4"},
    {"continuous_route_last_step_bead_lag", "1"},
    {"continuous_route_last_step_extra_flow", "5%"},
    {"continuous_route_last_step_behind_extra_flow", "3%"},
    {"continuous_route_face_end_flow", "5%"},
    {"continuous_route_face_end_outside", "0.1"},
    {"continuous_route_face_end_retreat", "2.5"},
    {"continuous_route_thread_flow", "1%"},
    {"continuous_route_ramp_step", "0.2"},
    {"continuous_route_link_step", "0.2"},
    {"continuous_route_flat_after_ramp", "1.05"},
    {"continuous_route_late_step", "1"},
    {"continuous_route_max_overhang_length", "1"},
    {"continuous_route_join_reach", "1.5"},
    {"continuous_route_join_min_gain", "1"},
    {"continuous_route_seam_below_reach", "5"},
    {"continuous_route_crossing_extra_flow", "3.5%"},
    {"continuous_route_crossing_fade_lag", "0.83"},
    {"continuous_route_crossing_back_lag", "0.56"},
    {"continuous_route_crossing_descent", "10.7"},
    {"continuous_route_inside_aside", "0.06"},
    {"continuous_route_inside_aside_length", "1"},
    {"continuous_route_inside_wall_move", "0.05"},
    // No route setting, but read where the route settings are (WallChoice).
    {"hole_walls_order", "before_infill"},
};

// Key and a value that is not the default.
const std::vector<std::pair<std::string, std::string>> route_changes = {
    {"continuous_route", "half_loops"},
    {"continuous_route_protection", "strict"},
    {"continuous_route_link_length", "7.5"},
    {"continuous_route_overlap", "60%"},
    {"continuous_route_ramp_length", "4"},
    {"continuous_route_crossing_taper", "100%"},
    {"continuous_route_steepness", "8"},
    {"continuous_route_small_loops", "halves"},
    {"continuous_route_max_seam_move", "12.5"},
    {"continuous_route_max_step_move", "30"},
    {"continuous_route_max_overhang", "90%"},
    {"continuous_route_join_at_infill", "1"},
    {"continuous_route_seam_without_infill", "nozzle_arrival"},
    {"continuous_route_thin_wall_order", "crossing"},
    {"continuous_route_min_joint_flow", "20%"},
    // 'Continuous route: fine tuning'.
    {"continuous_route_joint_lag", "0.7"},
    {"continuous_route_joint_lag_inner", "0.6"},
    {"continuous_route_joint_lag_hole", "0.35"},
    {"continuous_route_fade_lag", "1.2"},
    {"continuous_route_joint_extra_flow", "4%"},
    {"continuous_route_last_step_lag", "0.6"},
    {"continuous_route_last_step_bead_lag", "1.5"},
    {"continuous_route_last_step_extra_flow", "8%"},
    {"continuous_route_last_step_behind_extra_flow", "6%"},
    {"continuous_route_face_end_flow", "10%"},
    {"continuous_route_face_end_outside", "0.2"},
    {"continuous_route_face_end_retreat", "3"},
    {"continuous_route_thread_flow", "2%"},
    {"continuous_route_ramp_step", "0.3"},
    {"continuous_route_link_step", "0.25"},
    {"continuous_route_flat_after_ramp", "1.5"},
    {"continuous_route_late_step", "2"},
    {"continuous_route_max_overhang_length", "2.5"},
    {"continuous_route_join_reach", "2"},
    {"continuous_route_join_min_gain", "3"},
    {"continuous_route_seam_below_reach", "8"},
    {"continuous_route_crossing_extra_flow", "5%"},
    {"continuous_route_crossing_fade_lag", "1"},
    {"continuous_route_crossing_back_lag", "0.7"},
    {"continuous_route_crossing_descent", "15"},
    {"continuous_route_inside_aside", "0.1"},
    {"continuous_route_inside_aside_length", "1.5"},
    {"continuous_route_inside_wall_move", "0.1"},
    {"hole_walls_order", "at_sparse_infill"},
};

std::vector<std::string> route_keys()
{
    std::vector<std::string> keys;
    for (const auto &[key, value] : route_defaults)
        keys.emplace_back(key);
    return keys;
}

void require_route_keys()
{
    for (const std::string &key : route_keys()) {
        INFO(key);
        REQUIRE(print_config_def.get(key) != nullptr);
    }
}

std::string to_ini(const DynamicPrintConfig &cfg, const std::vector<std::string> &skip = {})
{
    std::string ini;
    for (const std::string &key : cfg.keys())
        if (std::find(skip.begin(), skip.end(), key) == skip.end())
            ini += key + " = " + cfg.opt_serialize(key) + "\n";
    return ini;
}

std::string validation_message(const std::string &key, const std::string &value, const std::string &route = "off")
{
    DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
    cfg.set_deserialize_strict("continuous_route", route);
    cfg.set_deserialize_strict(key, value);
    FullPrintConfig full;
    full.apply(cfg, true);
    return validate(full);
}

} // namespace

TEST_CASE("Route option defaults", "[Routes][Config]")
{
    const DynamicPrintConfig def = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : route_defaults) {
        INFO(key);
        REQUIRE(def.has(key));
        CHECK(def.opt_serialize(key) == value);
    }
}

TEST_CASE("Route config ini round trip", "[Routes][Config]")
{
    require_route_keys();

    // In the order of the enum values.
    const std::vector<std::string> routes      = {"off", "half_loops", "one_crossing", "half_height",
                                                  "half_height_half_loops"};
    const std::vector<std::string> protections = {"no_opening", "strict"};

    for (std::size_t route = 0; route < routes.size(); ++route)
        for (std::size_t protection = 0; protection < protections.size(); ++protection) {
            INFO(routes[route] << " " << protections[protection]);
            DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
            for (const auto &[key, value] : route_changes)
                cfg.set_deserialize_strict(key, value);
            cfg.set_deserialize_strict("continuous_route", routes[route]);
            cfg.set_deserialize_strict("continuous_route_protection", protections[protection]);
            CHECK(cfg.option("continuous_route")->getInt() == int(route));
            CHECK(cfg.option("continuous_route_protection")->getInt() == int(protection));

            DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
            REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(cfg), ForwardCompatibilitySubstitutionRule::Disable));
            for (const std::string &key : route_keys()) {
                INFO(key);
                CHECK(back.opt_serialize(key) == cfg.opt_serialize(key));
            }

            const boost::filesystem::path file = boost::filesystem::temp_directory_path() /
                                                 boost::filesystem::unique_path("routes-%%%%-%%%%.ini");
            cfg.save(file.string());
            DynamicPrintConfig loaded = DynamicPrintConfig::full_print_config();
            REQUIRE_NOTHROW(loaded.load(file.string(), ForwardCompatibilitySubstitutionRule::Disable));
            boost::filesystem::remove(file);
            for (const std::string &key : route_keys()) {
                INFO(key);
                CHECK(loaded.opt_serialize(key) == cfg.opt_serialize(key));
            }
        }
}

TEST_CASE("Route small loop values", "[Routes][Config]")
{
    // In the order of the enum values.
    const std::vector<std::string> values{"after", "u_turn", "crossing", "crossing_half", "halves"};
    for (std::size_t i = 0; i < values.size(); ++i) {
        INFO(values[i]);
        DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
        cfg.set_deserialize_strict("continuous_route_small_loops", values[i]);
        CHECK(cfg.option("continuous_route_small_loops")->getInt() == int(i));
        DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
        REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(cfg), ForwardCompatibilitySubstitutionRule::Disable));
        CHECK(back.opt_serialize("continuous_route_small_loops") == values[i]);
    }
}

TEST_CASE("Route seam without infill values", "[Routes][Config]")
{
    require_route_keys();
    // In the order of the enum values.
    const std::vector<std::string> values{"seam_settings", "nozzle_arrival", "layer_below", "layer_end"};
    const ConfigOptionDef *def{print_config_def.get("continuous_route_seam_without_infill")};
    CHECK(def->enum_def->values() == values);
    CHECK(def->enum_def->label(3) == "Where the layer below ends, and go on without a stop");
    CHECK(def->default_value->serialize() == "seam_settings");
    // A file from before the setting, or before its last entry, keeps what it has.
    for (const std::string older : {"", "continuous_route_seam_without_infill = layer_below\n"}) {
        DynamicPrintConfig loaded = DynamicPrintConfig::full_print_config();
        REQUIRE_NOTHROW(loaded.load_from_ini_string(older + "layer_height = 0.2\n",
            ForwardCompatibilitySubstitutionRule::Disable));
        CHECK(loaded.opt_serialize("continuous_route_seam_without_infill") ==
            (older.empty() ? "seam_settings" : "layer_below"));
    }
    for (std::size_t i = 0; i < values.size(); ++i) {
        INFO(values[i]);
        DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
        cfg.set_deserialize_strict("continuous_route_seam_without_infill", values[i]);
        CHECK(cfg.option("continuous_route_seam_without_infill")->getInt() == int(i));
        DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
        REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(cfg), ForwardCompatibilitySubstitutionRule::Disable));
        CHECK(back.opt_serialize("continuous_route_seam_without_infill") == values[i]);
    }
}

TEST_CASE("Route thin wall order values", "[Routes][Config][CrossingOrder]")
{
    require_route_keys();
    // In the order of the enum values.
    const std::vector<std::string> values{"hole_last", "crossing"};
    for (std::size_t i = 0; i < values.size(); ++i) {
        INFO(values[i]);
        DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
        cfg.set_deserialize_strict("continuous_route_thin_wall_order", values[i]);
        CHECK(cfg.option("continuous_route_thin_wall_order")->getInt() == int(i));
        DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
        REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(cfg), ForwardCompatibilitySubstitutionRule::Disable));
        CHECK(back.opt_serialize("continuous_route_thin_wall_order") == values[i]);
    }
}

TEST_CASE("Route keys are print options", "[Routes][Config]")
{
    const std::vector<std::string> &options = Preset::print_options();
    for (const std::string &key : route_keys()) {
        INFO(key);
        CHECK(std::find(options.begin(), options.end(), key) != options.end());
    }
}

TEST_CASE("Route keys have a label, a tooltip and their category", "[Routes][Config]")
{
    for (const std::string &key : route_keys()) {
        INFO(key);
        const ConfigOptionDef *def{print_config_def.get(key)};
        REQUIRE(def != nullptr);
        CHECK_FALSE(def->label.empty());
        CHECK_FALSE(def->tooltip.empty());
        CHECK(def->category == "Layers and Perimeters");
    }
}

TEST_CASE("The largest overhang is an Expert setting of 50 to 100 %", "[Routes][Config]")
{
    const ConfigOptionDef *def{print_config_def.get("continuous_route_max_overhang")};
    REQUIRE(def != nullptr);
    CHECK(def->mode == comExpert);
    CHECK(def->type == coPercent);
    // The field does not take what the checks refuse.
    CHECK(def->min == 50.);
    CHECK(def->max == 100.);
}

TEST_CASE("The fine tuning keys are Expert settings", "[Routes][Config][Tuning]")
{
    const std::vector<std::tuple<std::string, double, double>> limits{
        {"continuous_route_joint_lag", 0, 2},
        {"continuous_route_joint_lag_inner", 0, 2},
        {"continuous_route_joint_lag_hole", 0, 2},
        {"continuous_route_fade_lag", 0, 2},
        {"continuous_route_joint_extra_flow", 0, 20},
        {"continuous_route_last_step_lag", 0, 2},
        {"continuous_route_last_step_bead_lag", 0, 2},
        {"continuous_route_last_step_extra_flow", 0, 20},
        {"continuous_route_last_step_behind_extra_flow", 0, 20},
        {"continuous_route_face_end_flow", 0.5, 50},
        {"continuous_route_face_end_outside", 0, 0.3},
        {"continuous_route_face_end_retreat", 0.5, 10},
        {"continuous_route_thread_flow", 0.5, 10},
        {"continuous_route_ramp_step", 0.1, 1},
        {"continuous_route_link_step", 0.15, 1},
        {"continuous_route_flat_after_ramp", 0.15, 5},
        {"continuous_route_late_step", 0, 5},
        {"continuous_route_max_overhang_length", 0, 20},
        {"continuous_route_join_reach", 0.5, 5},
        {"continuous_route_join_min_gain", 0, 50},
        {"continuous_route_seam_below_reach", 0.5, 50},
        {"continuous_route_crossing_extra_flow", 0, 20},
        {"continuous_route_crossing_fade_lag", 0, 2},
        {"continuous_route_crossing_back_lag", 0, 2},
        {"continuous_route_crossing_descent", 10.7, 50},
        {"continuous_route_inside_aside", 0, 0.2},
        {"continuous_route_inside_aside_length", 0.1, 3},
        {"continuous_route_inside_wall_move", 0.01, 0.5},
    };
    for (const auto &[key, least, most] : limits) {
        INFO(key);
        const ConfigOptionDef *def{print_config_def.get(key)};
        REQUIRE(def != nullptr);
        CHECK(def->mode == comExpert);
        // The field does not take what the checks refuse.
        CHECK(def->min == float(least));
        CHECK(def->max == float(most));
    }
    // The list which the checks, the page and the invalidation go through, in the order of the page.
    REQUIRE(route_tuning_keys().size() == limits.size());
    for (std::size_t i = 0; i < limits.size(); ++i)
        CHECK(route_tuning_keys()[i] == std::get<0>(limits[i]));
}

TEST_CASE("Route keys appear in the G-code footer", "[Routes][Config]")
{
    require_route_keys();
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : route_changes)
        config.set_deserialize_strict(key, value);
    const std::string gcode = Test::slice({make_cylinder(10., 1.)}, config);
    for (const auto &[key, value] : route_changes) {
        INFO(key);
        CHECK(Test::contains(gcode, "; " + key + " = " + value));
    }
}

TEST_CASE("Route values are validated", "[Routes][Config]")
{
    require_route_keys();

    const std::vector<std::pair<std::string, std::vector<std::string>>> rejected = {
        {"continuous_route_link_length", {"-1", "0", "0.99"}},
        {"continuous_route_overlap", {"-1%", "101%"}},
        {"continuous_route_ramp_length", {"-1"}},
        {"continuous_route_crossing_taper", {"-1%", "101%"}},
        {"continuous_route_steepness", {"-1", "0", "5.9", "20.1"}},
        {"continuous_route_max_seam_move", {"-1", "-0.01"}},
        {"continuous_route_max_step_move", {"-1", "-0.01"}},
        {"continuous_route_max_overhang", {"-1%", "0%", "49%", "101%"}},
        {"continuous_route_min_joint_flow", {"-1%", "0%", "9%", "26%", "101%"}},
        {"continuous_route_joint_lag", {"-0.1", "2.1"}},
        {"continuous_route_joint_lag_inner", {"-0.1", "2.1"}},
        {"continuous_route_joint_lag_hole", {"-0.1", "2.1"}},
        {"continuous_route_fade_lag", {"-0.1", "2.1"}},
        {"continuous_route_joint_extra_flow", {"-1%", "21%"}},
        {"continuous_route_last_step_lag", {"-0.1", "2.1"}},
        {"continuous_route_last_step_bead_lag", {"-0.1", "2.1"}},
        {"continuous_route_last_step_extra_flow", {"-1%", "21%"}},
        {"continuous_route_last_step_behind_extra_flow", {"-1%", "21%"}},
        {"continuous_route_face_end_flow", {"0.4%", "51%"}},
        {"continuous_route_face_end_outside", {"-0.01", "0.31"}},
        {"continuous_route_face_end_retreat", {"0.49", "10.1"}},
        {"continuous_route_thread_flow", {"0.4%", "11%"}},
        {"continuous_route_ramp_step", {"0.09", "1.1"}},
        {"continuous_route_link_step", {"0.14", "1.1"}},
        {"continuous_route_flat_after_ramp", {"0.14", "5.1"}},
        {"continuous_route_late_step", {"-0.1", "5.1"}},
        {"continuous_route_max_overhang_length", {"-0.1", "20.1"}},
        {"continuous_route_join_reach", {"0.4", "5.1"}},
        {"continuous_route_join_min_gain", {"-0.1", "50.1"}},
        {"continuous_route_seam_below_reach", {"0.4", "50.1"}},
        {"continuous_route_crossing_extra_flow", {"-1%", "21%"}},
        {"continuous_route_crossing_fade_lag", {"-0.1", "2.1"}},
        {"continuous_route_crossing_back_lag", {"-0.1", "2.1"}},
        {"continuous_route_crossing_descent", {"10.6", "50.1"}},
        {"continuous_route_inside_aside", {"-0.01", "0.21"}},
        {"continuous_route_inside_aside_length", {"0", "0.09", "3.1"}},
        {"continuous_route_inside_wall_move", {"0", "0.009", "0.51"}},
    };
    for (const auto &[key, values] : rejected)
        for (const std::string &value : values) {
            const std::string message = validation_message(key, value);
            std::string option = key;
            std::replace(option.begin(), option.end(), '_', '-');
            INFO(key << " = " << value << ": " << message);
            CHECK(Test::contains(message, "--" + option));
        }

    const std::vector<std::pair<std::string, std::vector<std::string>>> accepted = {
        {"continuous_route_link_length", {"1", "5", "40"}},
        {"continuous_route_overlap", {"0%", "75%", "100%"}},
        {"continuous_route_ramp_length", {"0.1", "3", "15"}},
        {"continuous_route_crossing_taper", {"0%", "50%", "100%"}},
        {"continuous_route_steepness", {"6", "12", "20"}},
        {"continuous_route_max_seam_move", {"0", "0.5", "50", "1000"}},
        {"continuous_route_max_step_move", {"0", "0.5", "50", "1000"}},
        {"continuous_route_max_overhang", {"50%", "75%", "100%"}},
        {"continuous_route_min_joint_flow", {"10%", "15%", "25%"}},
        // Both limits of each: 0.1 and 0.15 are within lower limits which a float holds a little above them.
        {"continuous_route_joint_lag", {"0", "2"}},
        {"continuous_route_joint_lag_inner", {"0", "2"}},
        {"continuous_route_joint_lag_hole", {"0", "2"}},
        {"continuous_route_fade_lag", {"0", "2"}},
        {"continuous_route_joint_extra_flow", {"0%", "20%"}},
        {"continuous_route_last_step_lag", {"0", "2"}},
        {"continuous_route_last_step_bead_lag", {"0", "2"}},
        {"continuous_route_last_step_extra_flow", {"0%", "20%"}},
        {"continuous_route_last_step_behind_extra_flow", {"0%", "20%"}},
        {"continuous_route_face_end_flow", {"0.5%", "50%"}},
        {"continuous_route_face_end_outside", {"0", "0.3"}},
        {"continuous_route_face_end_retreat", {"0.5", "10"}},
        {"continuous_route_thread_flow", {"0.5%", "10%"}},
        {"continuous_route_ramp_step", {"0.1", "1"}},
        {"continuous_route_link_step", {"0.15", "1"}},
        {"continuous_route_flat_after_ramp", {"0.15", "5"}},
        {"continuous_route_late_step", {"0", "5"}},
        {"continuous_route_max_overhang_length", {"0", "20"}},
        {"continuous_route_join_reach", {"0.5", "5"}},
        {"continuous_route_join_min_gain", {"0", "50"}},
        {"continuous_route_seam_below_reach", {"0.5", "50"}},
        {"continuous_route_crossing_extra_flow", {"0%", "20%"}},
        {"continuous_route_crossing_fade_lag", {"0", "2"}},
        {"continuous_route_crossing_back_lag", {"0", "2"}},
        {"continuous_route_crossing_descent", {"10.7", "50"}},
        {"continuous_route_inside_aside", {"0", "0.2"}},
        {"continuous_route_inside_aside_length", {"0.1", "3"}},
        {"continuous_route_inside_wall_move", {"0.01", "0.5"}},
    };
    for (const auto &[key, values] : accepted)
        for (const std::string &value : values) {
            const std::string message = validation_message(key, value);
            INFO(key << " = " << value << ": " << message);
            CHECK(message.empty());
        }
}

TEST_CASE("A ramp length of 0 is refused for Half height only", "[Routes][Config]")
{
    for (const std::string route : {"off", "half_loops", "one_crossing"}) {
        const std::string message = validation_message("continuous_route_ramp_length", "0", route);
        INFO(route << ": " << message);
        CHECK(message.empty());
    }
    for (const std::string route : {"half_height", "half_height_half_loops"}) {
        const std::string message = validation_message("continuous_route_ramp_length", "0", route);
        INFO(route << ": " << message);
        CHECK(Test::contains(message, "--continuous-route-ramp-length"));
    }
}

TEST_CASE("The nozzle flat is shown in the mode of the route options", "[Routes][Config]")
{
    require_route_keys();
    const ConfigOptionDef *flat = print_config_def.get("nozzle_flat_diameter");
    REQUIRE(flat != nullptr);
    CHECK(flat->mode == print_config_def.get("continuous_route")->mode);
}

TEST_CASE("Route keys invalidate the G-code export only", "[Routes][Config]")
{
    require_route_keys();
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.)}, print, model, config);

    for (const auto &[key, value] : route_changes) {
        INFO(key);
        Test::gcode(print);
        // Control: the same config again invalidates nothing.
        print.apply(model, config);
        REQUIRE(print.is_step_done(psGCodeExport));
        REQUIRE(print.is_step_done(posPerimeters));

        config.set_deserialize_strict(key, value);
        print.apply(model, config);
        CHECK_FALSE(print.is_step_done(psGCodeExport));
        CHECK(print.is_step_done(posPerimeters));
    }
}

TEST_CASE("Route per-object override", "[Routes][Config]")
{
    require_route_keys();
    const DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.), make_cube(10., 10., 1.)}, print, model, config);
    REQUIRE(model.objects.size() == 2);
    for (const auto &[key, value] : route_changes)
        model.objects[1]->config.set_deserialize_strict(key, value);
    print.apply(model, config);

    REQUIRE(print.objects().size() == 2);
    std::size_t overridden_count = 0;
    for (const PrintObject *object : print.objects()) {
        const bool overridden = object->model_object()->config.has("continuous_route");
        overridden_count += overridden;
        // A value of the object is that of its region, which takes the ones of height ranges and modifiers too.
        REQUIRE(object->all_regions().size() == 1);
        const PrintRegion &region = object->all_regions().front();
        for (std::size_t i = 0; i < route_changes.size(); ++i) {
            const std::string &key = route_changes[i].first;
            INFO(key);
            const ConfigOption *option = region.config().option(key);
            REQUIRE(option != nullptr);
            CHECK(option->serialize() == (overridden ? route_changes[i].second : route_defaults[i].second));
        }
    }
    CHECK(overridden_count == 1);
}

TEST_CASE("Hole walls: the setting has two values, in the order of the menu", "[HoleWalls][Config]")
{
    const ConfigOptionDef *def{print_config_def.get("hole_walls_order")};
    REQUIRE(def != nullptr);
    CHECK(def->type == coEnum);
    CHECK(def->mode == comAdvanced);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    int value{0};
    for (const std::string name : {"before_infill", "at_sparse_infill"}) {
        INFO(name);
        config.set_deserialize_strict("hole_walls_order", name);
        CHECK(config.option("hole_walls_order")->getInt() == value++);
    }
}

TEST_CASE("Route keys are not substituted into old projects", "[Routes][Config]")
{
    const DynamicPrintConfig old_project = DynamicPrintConfig::full_print_config_with({
        {"internal_seam_offset", "50%"},
        {"internal_seam_offset_holes", "same"},
    });

    DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
    const ConfigSubstitutions substitutions = back.load_from_ini_string(
        to_ini(old_project, route_keys()), ForwardCompatibilitySubstitutionRule::Enable);
    CHECK(substitutions.empty());
    CHECK(back.opt_serialize("internal_seam_offset") == "50%");
    CHECK(back.opt_serialize("internal_seam_offset_holes") == "same");
    for (const auto &[key, value] : route_defaults) {
        INFO(key);
        REQUIRE(back.has(key));
        CHECK(back.opt_serialize(key) == value);
    }
}

// STEP-22b: the flat of the nozzle is a printer setting, one value per nozzle.

TEST_CASE("Nozzle flat diameter is a printer setting of each nozzle", "[Routes][Config]")
{
    REQUIRE(print_config_def.get("nozzle_flat_diameter") != nullptr);
    CHECK(print_config_def.get("nozzle_flat_diameter")->type == coFloats);

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    REQUIRE(config.has("nozzle_flat_diameter"));
    CHECK(config.opt_float("nozzle_flat_diameter", 0) == GCode::Routes::NozzleFlatDiameter);
    CHECK(config.opt_serialize("nozzle_flat_diameter") == "1");

    const auto contains = [](const std::vector<std::string> &options) {
        return std::find(options.begin(), options.end(), "nozzle_flat_diameter") != options.end();
    };
    CHECK(contains(Preset::printer_options()));
    CHECK(contains(Preset::nozzle_options()));
    CHECK_FALSE(contains(Preset::print_options()));

    // One value for each nozzle; a new one starts with that of the first, as other nozzle settings do.
    config.set_deserialize_strict("nozzle_flat_diameter", "0.8");
    config.set_num_extruders(3);
    CHECK(config.opt_serialize("nozzle_flat_diameter") == "0.8,0.8,0.8");

    config.set_deserialize_strict("nozzle_flat_diameter", "0.8,1.25,1");
    DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
    REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(config), ForwardCompatibilitySubstitutionRule::Disable));
    CHECK(back.opt_serialize("nozzle_flat_diameter") == "0.8,1.25,1");

    // An older project has no such key.
    const ConfigSubstitutions substitutions = back.load_from_ini_string(
        to_ini(DynamicPrintConfig::full_print_config(), {"nozzle_flat_diameter"}),
        ForwardCompatibilitySubstitutionRule::Enable);
    CHECK(substitutions.empty());
}

TEST_CASE("Nozzle flat diameter is validated", "[Routes][Config]")
{
    REQUIRE(print_config_def.get("nozzle_flat_diameter") != nullptr);
    for (const std::string value : {"0", "-1", "1,0"}) {
        const std::string message = validation_message("nozzle_flat_diameter", value);
        INFO(value << ": " << message);
        CHECK(Test::contains(message, "--nozzle-flat-diameter"));
    }
    // Below the minimum of the field too: with routes off nothing reads the flat.
    for (const std::string value : {"0.05", "0.4", "1", "1.5,1"}) {
        const std::string message = validation_message("nozzle_flat_diameter", value);
        INFO(value << ": " << message);
        CHECK(message.empty());
    }
}

TEST_CASE("Nozzle flat diameter re-exports only and is written to the G-code", "[Routes][Config]")
{
    REQUIRE(print_config_def.get("nozzle_flat_diameter") != nullptr);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.)}, print, model, config);

    Test::gcode(print);
    print.apply(model, config);
    REQUIRE(print.is_step_done(psGCodeExport));

    config.set_deserialize_strict("nozzle_flat_diameter", "0.8");
    print.apply(model, config);
    CHECK_FALSE(print.is_step_done(psGCodeExport));
    CHECK(print.is_step_done(psSkirtBrim));
    CHECK(print.is_step_done(posPerimeters));
    CHECK(Test::contains(Test::gcode(print), "; nozzle_flat_diameter = 0.8"));
}

// STEP-38: what Print::validate() says before slicing.

namespace {

using Settings = std::vector<std::pair<std::string, std::string>>;

// Of one cube; `of_object`: settings of the object itself.
std::string print_error(const Settings &settings, const Settings &of_object = {})
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict("internal_seam_offset", "50%");
    for (const auto &[key, value] : settings)
        config.set_deserialize_strict(key, value);
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.)}, print, model, config);
    for (const auto &[key, value] : of_object)
        model.objects.front()->config.set_deserialize_strict(key, value);
    print.apply(model, config);
    return print.validate();
}

Settings with(Settings settings, const Settings &more)
{
    settings.insert(settings.end(), more.begin(), more.end());
    return settings;
}

} // namespace

TEST_CASE("A nozzle flat not above the nozzle diameter is an error before slicing with a Half height on",
    "[Routes][Config]")
{
    for (const std::string route : {"half_height", "half_height_half_loops"}) {
        INFO(route);
        const Settings on{{"continuous_route", route}};
        CHECK(print_error(with(on, {{"nozzle_flat_diameter", "0.41"}})).empty());
        for (const std::string flat : {"0.4", "0.1"}) {
            const std::string error = print_error(with(on, {{"nozzle_flat_diameter", flat}}));
            INFO(flat << ": " << error);
            CHECK(Test::contains(error, "'Nozzle flat diameter'"));
        }
    }
    for (const std::string route : {"off", "half_loops", "one_crossing"}) {
        INFO(route);
        CHECK(print_error({{"continuous_route", route}, {"nozzle_flat_diameter", "0.1"}}).empty());
    }
    // The route of an object, and the extruder which prints its perimeters.
    CHECK(Test::contains(print_error({{"nozzle_flat_diameter", "0.4"}}, {{"continuous_route", "half_height"}}),
        "'Nozzle flat diameter'"));
    const Settings two{{"continuous_route", "half_height"}, {"nozzle_diameter", "0.4,0.6"},
        {"filament_diameter", "1.75,1.75"}, {"temperature", "200,200"}, {"first_layer_temperature", "200,200"},
        {"nozzle_flat_diameter", "1,0.6"}};
    CHECK(print_error(two).empty());
    CHECK(Test::contains(print_error(with(two, {{"perimeter_extruder", "2"}})), "'Nozzle flat diameter'"));
}

TEST_CASE("The new route settings are checked per object before slicing", "[Routes][Config]")
{
    const std::vector<std::pair<std::pair<std::string, std::string>, std::string>> bad{
        {{"continuous_route_link_length", "0.5"}, "'Continuous route: link length'"},
        {{"continuous_route_overlap", "101%"}, "'Continuous route: overlap'"},
        {{"continuous_route_crossing_taper", "101%"}, "'Continuous route: crossing taper'"},
        {{"continuous_route_steepness", "30"}, "'Continuous route: curve steepness'"},
        {{"continuous_route_ramp_length", "0.5"}, "'Continuous route: ramp length'"},
        {{"continuous_route_max_seam_move", "-1"}, "'Continuous route: seam move limit'"},
        {{"continuous_route_max_step_move", "-1"}, "'Continuous route: hidden step limit'"},
        {{"continuous_route_max_overhang", "49%"}, "'Continuous route: largest overhang'"},
        {{"internal_seam_offset", "-5"}, "'Internal seam offset'"},
        // Fine tuning, one of each group.
        {{"continuous_route_joint_lag", "2.1"}, "'Continuous route: joint lag'"},
        {{"continuous_route_face_end_flow", "60%"}, "'Continuous route: end on a face, least flow'"},
        {{"continuous_route_ramp_step", "0.05"}, "'Continuous route: ramp piece length'"},
        {{"continuous_route_join_reach", "0.4"}, "'Continuous route: join, reach of the infill start'"},
        {{"continuous_route_crossing_descent", "9"}, "'Continuous route: crossing order, descent'"},
        {{"continuous_route_inside_aside_length", "0"}, "'Continuous route: climb inside the wall, way aside'"},
    };
    for (const auto &[setting, label] : bad) {
        INFO(setting.first << " = " << setting.second);
        const std::string error = print_error({{"continuous_route", "half_height"}}, {setting});
        INFO(error);
        CHECK(Test::contains(error, label));
        // Of an object without a route nothing is asked.
        CHECK(print_error({}, {setting}).empty());
    }
    // A value on its limit is taken.
    CHECK(print_error({{"continuous_route", "half_height"}}, {{"continuous_route_ramp_step", "0.1"},
        {"continuous_route_link_step", "0.15"}, {"continuous_route_flat_after_ramp", "0.15"}}).empty());
    // Only Half height has a ramp.
    CHECK(print_error({{"continuous_route", "half_loops"}, {"continuous_route_ramp_length", "0.5"}}).empty());
    // The fields do not take what the checks refuse.
    CHECK(print_config_def.get("continuous_route_ramp_length")->min == 1.);
    CHECK(print_config_def.get("nozzle_flat_diameter")->min > 0.);
}

TEST_CASE("On a single-extruder multi-material printer the nozzle flat follows the nozzle", "[Routes][Config]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict("nozzle_flat_diameter", "0.6,1,1");
    GCode::Routes::follow_single_nozzle(config, 0);
    CHECK(config.opt_serialize("nozzle_flat_diameter") == "0.6,1,1");
    config.set_deserialize_strict("single_extruder_multi_material", "1");
    GCode::Routes::follow_single_nozzle(config, 0);
    CHECK(config.opt_serialize("nozzle_flat_diameter") == "0.6,0.6,0.6");
    CHECK(Test::contains(print_config_def.get("nozzle_flat_diameter")->tooltip, "assumption"));
}

// The margin kept beside the flat: a printer setting of each nozzle too.

TEST_CASE("Nozzle flat margin is a printer setting of each nozzle", "[Routes][Config][Tuning]")
{
    const ConfigOptionDef *def{print_config_def.get("nozzle_flat_margin")};
    REQUIRE(def != nullptr);
    CHECK(def->type == coFloats);
    CHECK(def->mode == comExpert);
    CHECK(def->min == 0.05f);
    CHECK(def->max == 1.f);
    CHECK_FALSE(def->label.empty());
    CHECK_FALSE(def->tooltip.empty());

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    REQUIRE(config.has("nozzle_flat_margin"));
    CHECK(config.opt_float("nozzle_flat_margin", 0) == GCode::Routes::ClearanceMargin);
    CHECK(config.opt_serialize("nozzle_flat_margin") == "0.1");

    const auto contains = [](const std::vector<std::string> &options) {
        return std::find(options.begin(), options.end(), "nozzle_flat_margin") != options.end();
    };
    CHECK(contains(Preset::printer_options()));
    CHECK(contains(Preset::nozzle_options()));
    CHECK_FALSE(contains(Preset::print_options()));

    config.set_deserialize_strict("nozzle_flat_margin", "0.2");
    config.set_num_extruders(3);
    CHECK(config.opt_serialize("nozzle_flat_margin") == "0.2,0.2,0.2");

    config.set_deserialize_strict("nozzle_flat_margin", "0.2,0.05,1");
    DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
    REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(config), ForwardCompatibilitySubstitutionRule::Disable));
    CHECK(back.opt_serialize("nozzle_flat_margin") == "0.2,0.05,1");

    // An older project has no such key.
    const ConfigSubstitutions substitutions = back.load_from_ini_string(
        to_ini(DynamicPrintConfig::full_print_config(), {"nozzle_flat_margin"}),
        ForwardCompatibilitySubstitutionRule::Enable);
    CHECK(substitutions.empty());
}

TEST_CASE("Nozzle flat margin is validated", "[Routes][Config][Tuning]")
{
    REQUIRE(print_config_def.get("nozzle_flat_margin") != nullptr);
    for (const std::string value : {"0", "0.04", "1.01", "0.1,0.04"}) {
        const std::string message = validation_message("nozzle_flat_margin", value);
        INFO(value << ": " << message);
        CHECK(Test::contains(message, "--nozzle-flat-margin"));
    }
    for (const std::string value : {"0.05", "0.1", "1", "1,0.05"}) {
        const std::string message = validation_message("nozzle_flat_margin", value);
        INFO(value << ": " << message);
        CHECK(message.empty());
    }
}

TEST_CASE("Nozzle flat margin re-exports only and is written to the G-code", "[Routes][Config][Tuning]")
{
    REQUIRE(print_config_def.get("nozzle_flat_margin") != nullptr);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.)}, print, model, config);

    Test::gcode(print);
    print.apply(model, config);
    REQUIRE(print.is_step_done(psGCodeExport));

    config.set_deserialize_strict("nozzle_flat_margin", "0.2");
    print.apply(model, config);
    CHECK_FALSE(print.is_step_done(psGCodeExport));
    CHECK(print.is_step_done(psSkirtBrim));
    CHECK(print.is_step_done(posPerimeters));
    CHECK(Test::contains(Test::gcode(print), "; nozzle_flat_margin = 0.2"));
}

TEST_CASE("On a single-extruder multi-material printer the nozzle flat margin follows the nozzle",
    "[Routes][Config][Tuning]")
{
    // A key which the config does not know is ignored in silence by set_deserialize_strict().
    REQUIRE(print_config_def.get("nozzle_flat_margin") != nullptr);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict("nozzle_flat_margin", "0.3,0.1,0.1");
    GCode::Routes::follow_single_nozzle(config, 0);
    CHECK(config.opt_serialize("nozzle_flat_margin") == "0.3,0.1,0.1");
    config.set_deserialize_strict("single_extruder_multi_material", "1");
    GCode::Routes::follow_single_nozzle(config, 0);
    CHECK(config.opt_serialize("nozzle_flat_margin") == "0.3,0.3,0.3");
    // The texts which named the 0.1 mm name the setting.
    for (const char *key : {"nozzle_flat_diameter", "continuous_route"}) {
        INFO(key);
        CHECK(Test::contains(print_config_def.get(key)->tooltip, "'Nozzle flat margin'"));
    }
}

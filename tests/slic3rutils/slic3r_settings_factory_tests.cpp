#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <map>
#include <string>
#include <vector>

#include "libslic3r/PrintConfig.hpp"
#include "slic3r/GUI/ConfigManipulation.hpp"
#include "slic3r/GUI/GUI_Factories.hpp"

using namespace Slic3r;
using namespace Slic3r::GUI;

namespace {

std::vector<std::string> names_of(const SettingsFactory::Bundle &bundle)
{
    std::vector<std::string> names;
    for (const auto &[name, options] : bundle)
        names.push_back(name);
    return names;
}

} // namespace

TEST_CASE("Frequent settings: a height range has an entry for the continuous route", "[SettingsFactory]")
{
    const SettingsFactory::Bundle bundle{SettingsFactory::frequent_settings(ptFFF, true)};
    REQUIRE(bundle.count("Continuous route") == 1);
    const std::vector<std::string> &options{bundle.at("Continuous route")};
    CHECK(options == std::vector<std::string>{"continuous_route", "continuous_route_small_loops",
        "continuous_route_thin_wall_order"});

    // Settings a height range can have, and which can be shown in the list of objects.
    const t_config_option_keys of_region{PrintRegionConfig{}.keys()};
    for (const std::string &key : options) {
        INFO(key);
        CHECK(std::find(of_region.begin(), of_region.end(), key) != of_region.end());
        const ConfigOptionDef *def{print_config_def.get(key)};
        REQUIRE(def != nullptr);
        CHECK_FALSE(def->label.empty());
        CHECK(def->category == "Layers and Perimeters");
    }
    // Without one the entry would have an empty icon.
    CHECK(SettingsFactory::CATEGORY_ICON.count("Continuous route") == 1);

    SettingsFactory::Bundle others{bundle};
    others.erase("Continuous route");
    CHECK(others == SettingsFactory::frequent_settings(ptFFF, false));
}

TEST_CASE("Frequent settings: objects, parts and SLA have the entries they had", "[SettingsFactory]")
{
    CHECK(names_of(SettingsFactory::frequent_settings(ptFFF, false)) ==
        std::vector<std::string>{"Infill", "Layers and Perimeters", "Support material", "Wipe options"});
    for (const bool for_range : {false, true})
        CHECK(names_of(SettingsFactory::frequent_settings(ptSLA, for_range)) == std::vector<std::string>{"Pad and Support"});
}

TEST_CASE("Settings panel: the accelerations of the internal perimeters are greyed without a default acceleration",
          "[ConfigManipulation]")
{
    for (const bool has_default : {false, true}) {
        CAPTURE(has_default);
        DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
        config.set_deserialize_strict("default_acceleration", has_default ? "1000" : "0");
        std::map<std::string, bool> enabled;
        ConfigManipulation manipulation{nullptr,
            [&enabled](const std::string &key, const bool toggle, int) { enabled[key] = toggle; }, nullptr};
        manipulation.toggle_print_fff_options(&config);
        for (const char *key : {"external_perimeter_acceleration", "first_internal_perimeter_acceleration",
                                "second_internal_perimeter_acceleration"}) {
            INFO(key);
            REQUIRE(enabled.count(key) == 1);
            CHECK(enabled.at(key) == has_default);
        }
    }
}

// An object, a part, a modifier or a height range can choose a route the print has not, and then takes the print's
// values of the other route settings.
TEST_CASE("Settings panel: the thin wall order and the least joint flow are greyed only under spiral vase",
          "[ConfigManipulation]")
{
    for (const char *route : {"off", "half_loops", "one_crossing", "half_height", "half_height_half_loops"})
        for (const char *order : {"hole_last", "crossing"})
            for (const bool spiral_vase : {false, true}) {
                CAPTURE(route, order, spiral_vase);
                DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
                config.set_deserialize_strict({{"continuous_route", route}, {"continuous_route_thin_wall_order", order},
                    {"spiral_vase", spiral_vase ? "1" : "0"}});
                std::map<std::string, bool> enabled;
                ConfigManipulation manipulation{nullptr,
                    [&enabled](const std::string &key, const bool toggle, int) { enabled[key] = toggle; }, nullptr};
                manipulation.toggle_print_fff_options(&config);
                for (const char *key : {"continuous_route_thin_wall_order", "continuous_route_min_joint_flow"}) {
                    INFO(key);
                    REQUIRE(enabled.count(key) == 1);
                    CHECK(enabled.at(key) == !spiral_vase);
                }
            }
}

// Where the seam goes on a layer without infill is a matter of the join at the infill start. It is not greyed by the
// join of the print: an object, a part, a modifier or a height range can turn it on, and then takes this value.
TEST_CASE("Settings panel: the seam on layers without infill is greyed in spiral vase only", "[ConfigManipulation]")
{
    for (const bool join : {false, true})
        for (const bool spiral_vase : {false, true}) {
            CAPTURE(join, spiral_vase);
            DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
            config.set_deserialize_strict({{"continuous_route", "half_height"},
                {"continuous_route_join_at_infill", join ? "1" : "0"}, {"spiral_vase", spiral_vase ? "1" : "0"}});
            std::map<std::string, bool> enabled;
            ConfigManipulation manipulation{nullptr,
                [&enabled](const std::string &key, const bool toggle, int) { enabled[key] = toggle; }, nullptr};
            manipulation.toggle_print_fff_options(&config);
            REQUIRE(enabled.count("continuous_route_seam_without_infill") == 1);
            CHECK(enabled.at("continuous_route_seam_without_infill") == !spiral_vase);
        }
}

// The hole walls are no matter of the continuous route and have their effect without one. Spiral vase has no infill.
TEST_CASE("Settings panel: the hole walls are shown, and greyed in spiral vase only", "[ConfigManipulation]")
{
    for (const char *route : {"off", "half_height"})
        for (const bool spiral_vase : {false, true}) {
            CAPTURE(route, spiral_vase);
            DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
            config.set_deserialize_strict(
                {{"continuous_route", route}, {"spiral_vase", spiral_vase ? "1" : "0"}});
            std::map<std::string, bool> enabled;
            ConfigManipulation manipulation{nullptr,
                [&enabled](const std::string &key, const bool toggle, int) { enabled[key] = toggle; }, nullptr};
            manipulation.toggle_print_fff_options(&config);
            REQUIRE(enabled.count("hole_walls_order") == 1);
            CHECK(enabled.at("hole_walls_order") == !spiral_vase);
        }
}

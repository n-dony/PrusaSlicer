#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <string>
#include <vector>

#include "libslic3r/PrintConfig.hpp"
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
    CHECK(options == std::vector<std::string>{"continuous_route", "continuous_route_small_loops"});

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

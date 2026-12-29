#include <catch2/catch_test_macros.hpp>

#include <string>
#include <utility>

#include "libslic3r/PrintConfig.hpp"
#include "slic3r/GUI/OptionsGroup.hpp"

using namespace Slic3r;

// What the window shows for a percent setting is what the setting holds (audit 2026-12-29-061, FINDING-04).
TEST_CASE("Settings window: a percent setting keeps its decimals", "[OptionsGroup]")
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
    for (const auto &[value, shown] : {std::pair{3.5, "3.5"}, std::pair{0.5, "0.5"}, std::pair{2.25, "2.25"},
             std::pair{15., "15"}, std::pair{100., "100"}, std::pair{0., "0"}}) {
        config.set_key_value("continuous_route_crossing_taper", new ConfigOptionPercent{value});
        // No group is made: its members need a display.
        const boost::any field{GUI::ConfigOptionsGroup::get_config_value(config, "continuous_route_crossing_taper")};
        CHECK(boost::any_cast<wxString>(field).ToStdString() == shown);
    }
}

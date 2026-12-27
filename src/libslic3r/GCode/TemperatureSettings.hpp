#ifndef slic3r_GCode_TemperatureSettings_hpp_
#define slic3r_GCode_TemperatureSettings_hpp_

#include <array>
#include <set>
#include <string>

#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {

class Print;

namespace GCode {

// The temperature offset settings in force at one place: the 17 keys of the object settings which hold at the
// height of a layer (Layer::object_config()).
struct TemperatureSettings
{
    bool                    enabled{false};
    TemperatureOffsetLayers layers{TemperatureOffsetLayers::All};
    double                  threshold{0.};
    bool                    wait{false};
    // The offsets of the 13 roles, in the order of offset_keys.
    std::array<int, 13>     offsets{};
    static const std::array<const char *, 13> offset_keys;

    static TemperatureSettings from_config(const PrintObjectConfig &config);

    // Equal in all 17, or offsets off in both.
    bool operator==(const TemperatureSettings &other) const;
    bool operator!=(const TemperatureSettings &other) const { return !(*this == other); }

    // The offsets which act: none where offsets are off.
    std::array<int, 13> acting_offsets() const { return enabled ? offsets : std::array<int, 13>{}; }
    bool any_offset() const;
    // A continuous route waits before it starts only, and the three roles of its perimeters have different offsets.
    bool waits_between_perimeters() const;
};

// The tools whose temperature a piece of custom G-code sets. "Active" is the tool which is active where the G-code
// is inserted; the others are those which it names, or selects itself.
struct CustomTemperatures
{
    // May set: a temperature command, or a firmware macro, which may hide anything.
    bool                   may_set_active{false};
    std::set<unsigned int> may_set;
    // Surely sets the temperature in use: a temperature command which gives one.
    bool                   sets_active{false};
    std::set<unsigned int> sets;
};

// M104 and M109, G10 and M568 of RepRapFirmware, SET_HEATER_TEMPERATURE of Klipper, and firmware macros.
CustomTemperatures custom_temperatures(const std::string &gcode, GCodeFlavor flavor);

// Whether two heights of the print, of one object or of two, have different temperature settings.
bool temperature_settings_differ(const Print &print);

} // namespace GCode
} // namespace Slic3r

#endif // slic3r_GCode_TemperatureSettings_hpp_

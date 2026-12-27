#include "TemperatureSettings.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <optional>
#include <sstream>

#include "libslic3r/Print.hpp"

namespace Slic3r::GCode {

const std::array<const char *, 13> TemperatureSettings::offset_keys{
    "external_perimeter_temperature_offset", "first_internal_perimeter_temperature_offset",
    "second_internal_perimeter_temperature_offset", "perimeter_temperature_offset", "infill_temperature_offset",
    "solid_infill_temperature_offset", "top_solid_infill_temperature_offset", "support_material_temperature_offset",
    "support_material_interface_temperature_offset", "bridge_temperature_offset",
    "overhang_perimeter_temperature_offset", "gap_fill_temperature_offset", "ironing_temperature_offset"};

TemperatureSettings TemperatureSettings::from_config(const PrintObjectConfig &config)
{
    return {config.enable_temperature_offsets.value, config.temperature_offset_layers.value,
        config.temperature_change_threshold.value, config.temperature_wait_for_region_change.value,
        {config.external_perimeter_temperature_offset.value,
         config.first_internal_perimeter_temperature_offset.value,
         config.second_internal_perimeter_temperature_offset.value,
         config.perimeter_temperature_offset.value,
         config.infill_temperature_offset.value,
         config.solid_infill_temperature_offset.value,
         config.top_solid_infill_temperature_offset.value,
         config.support_material_temperature_offset.value,
         config.support_material_interface_temperature_offset.value,
         config.bridge_temperature_offset.value,
         config.overhang_perimeter_temperature_offset.value,
         config.gap_fill_temperature_offset.value,
         config.ironing_temperature_offset.value}};
}

bool TemperatureSettings::operator==(const TemperatureSettings &other) const
{
    if (!this->enabled || !other.enabled)
        return this->enabled == other.enabled;
    return this->layers == other.layers && this->threshold == other.threshold && this->wait == other.wait &&
        this->offsets == other.offsets;
}

bool TemperatureSettings::any_offset() const
{
    return std::any_of(this->offsets.begin(), this->offsets.end(), [](const int offset) { return offset != 0; });
}

bool TemperatureSettings::waits_between_perimeters() const
{
    // The first three offsets: external, first internal and second internal perimeter.
    return this->enabled && this->wait &&
        (this->offsets[0] != this->offsets[1] || this->offsets[1] != this->offsets[2]);
}

CustomTemperatures custom_temperatures(const std::string &gcode, const GCodeFlavor flavor)
{
    const bool reprap{flavor == gcfRepRapFirmware};
    const auto is_digit = [](const char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };
    const auto upper = [](const char c) { return char(std::toupper(static_cast<unsigned char>(c))); };

    CustomTemperatures result;
    std::optional<unsigned int> selected; // by a tool change within this G-code
    const auto set = [&result, &selected](const std::optional<unsigned int> named) {
        if (const std::optional<unsigned int> tool{named ? named : selected})
            result.named.insert(*tool);
        else
            result.current = true;
    };
    std::istringstream lines{gcode};
    for (std::string line; std::getline(lines, line);) {
        line.erase(std::min(line.find(';'), line.size()));
        size_t at{line.find_first_not_of(" \t\r")};
        // A line number.
        if (at != std::string::npos && upper(line[at]) == 'N' && at + 1 < line.size() && is_digit(line[at + 1]))
            at = line.find_first_not_of(" \t\r", line.find_first_of(" \t\r", at));
        if (at == std::string::npos)
            continue;
        const char letter{upper(line[at])};
        const bool code{(letter == 'G' || letter == 'M' || letter == 'T') && at + 1 < line.size() &&
                        is_digit(line[at + 1])};
        if (!code) {
            // A firmware macro or a command of Klipper, which may name its heater.
            const size_t heater{line.find("HEATER=extruder")};
            std::optional<unsigned int> named;
            if (heater != std::string::npos && heater + 15 < line.size() && is_digit(line[heater + 15]))
                named = unsigned(std::atoi(line.c_str() + heater + 15));
            set(named);
            continue;
        }
        char *end{nullptr};
        const long number{std::strtol(line.c_str() + at + 1, &end, 10)};
        if (letter == 'T') {
            selected = unsigned(number);
            continue;
        }
        if (letter == 'M' && number == 98) {
            set({}); // a macro file
            continue;
        }
        if (!(letter == 'M' && (number == 104 || number == 109 || (reprap && number == 568))) &&
            !(reprap && letter == 'G' && number == 10))
            continue;
        // RepRapFirmware names the tool of its own two commands with P.
        const char tool{letter == 'M' && (number == 104 || number == 109) ? 'T' : 'P'};
        bool temperature{false};
        std::optional<unsigned int> named;
        for (const char *c = end; *c != 0; ++c) {
            const char parameter{upper(*c)};
            if (parameter == 'S' || parameter == 'R')
                temperature = true;
            else if (parameter == tool)
                named = unsigned(std::atoi(c + 1));
        }
        if (temperature)
            set(named);
    }
    return result;
}

bool temperature_settings_differ(const Print &print)
{
    std::optional<TemperatureSettings> first;
    const auto differs = [&first](const PrintObjectConfig &config) {
        const TemperatureSettings settings{TemperatureSettings::from_config(config)};
        if (!first)
            first = settings;
        return settings != *first;
    };
    return std::any_of(print.objects().begin(), print.objects().end(), [&differs](const PrintObject *object) {
        // The object's own settings hold below it, on its raft, wherever its height ranges leave them.
        return object->any_config(differs) || (object->has_raft() && differs(object->config()));
    });
}

} // namespace Slic3r::GCode

#include "TemperatureSettings.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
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
    // These give the temperature with P, which GCodeWriter writes for them.
    const bool temperature_with_p{flavor == gcfMach3 || flavor == gcfMachinekit};
    const auto is_digit = [](const char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };

    CustomTemperatures result;
    std::optional<unsigned int> selected; // by a tool change within this G-code
    // A command which gives a temperature; `in_use` if it is the one the tool prints with, not its standby one.
    const auto set = [&result, &selected](const std::optional<unsigned int> named, const bool in_use) {
        if (const std::optional<unsigned int> tool{named ? named : selected}) {
            result.may_set.insert(*tool);
            if (in_use)
                result.sets.insert(*tool);
        } else {
            result.may_set_active = true;
            result.sets_active = result.sets_active || in_use;
        }
    };
    std::istringstream lines{gcode};
    for (std::string line; std::getline(lines, line);) {
        line.erase(std::min(line.find(';'), line.size()));
        // Commands and parameters are read in either case.
        for (char &c : line)
            c = char(std::toupper(static_cast<unsigned char>(c)));
        size_t at{line.find_first_not_of(" \t\r")};
        // A line number.
        if (at != std::string::npos && line[at] == 'N' && at + 1 < line.size() && is_digit(line[at + 1]))
            at = line.find_first_not_of(" \t\r", line.find_first_of(" \t\r", at));
        if (at == std::string::npos)
            continue;
        const char letter{line[at]};
        const bool code{(letter == 'G' || letter == 'M' || letter == 'T') && at + 1 < line.size() &&
                        is_digit(line[at + 1])};
        if (!code) {
            // A firmware macro or a command of Klipper, which may name its heater: "extruder" is that of tool 0.
            constexpr const char *heater_name{"HEATER=EXTRUDER"};
            const size_t heater{line.find(heater_name)};
            std::optional<unsigned int> named;
            if (heater != std::string::npos) {
                const size_t after{heater + std::strlen(heater_name)};
                if (after < line.size() && is_digit(line[after]))
                    named = unsigned(std::atoi(line.c_str() + after));
                else if (after >= line.size() || std::isspace(static_cast<unsigned char>(line[after])))
                    named = 0;
            }
            if (named && line.compare(at, std::strlen("SET_HEATER_TEMPERATURE"), "SET_HEATER_TEMPERATURE") == 0) {
                result.may_set.insert(*named);
                result.sets.insert(*named);
            } else {
                // Any other macro may set anything, also the temperature of the active tool.
                result.may_set_active = true;
                if (named)
                    result.may_set.insert(*named);
            }
            continue;
        }
        char *end{nullptr};
        const long number{std::strtol(line.c_str() + at + 1, &end, 10)};
        if (letter == 'T') {
            selected = unsigned(number);
            continue;
        }
        if (letter == 'M' && number == 98) {
            result.may_set_active = true; // a macro file
            continue;
        }
        const bool m104{letter == 'M' && (number == 104 || number == 109)};
        if (!m104 && !(reprap && ((letter == 'M' && number == 568) || (letter == 'G' && number == 10))))
            continue;
        // RepRapFirmware names the tool of its own two commands with P, and R is their standby temperature.
        const char tool{m104 ? 'T' : 'P'};
        bool temperature{false}, in_use{false};
        std::optional<unsigned int> named;
        for (const char *c = end; *c != 0; ++c)
            if (*c == 'S' || *c == 'R' || (m104 && temperature_with_p && *c == 'P')) {
                temperature = true;
                in_use = in_use || m104 || *c == 'S';
            } else if (*c == tool)
                named = unsigned(std::atoi(c + 1));
        if (temperature)
            set(named, in_use);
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

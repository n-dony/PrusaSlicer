#include "TemperatureSettings.hpp"

#include <algorithm>
#include <optional>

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

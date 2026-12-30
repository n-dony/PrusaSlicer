///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Selection.hpp"

#include "libslic3r/Print.hpp"

namespace Slic3r::Arachne3D {

bool selected(const PerimeterGeneratorType generator) { return generator == PerimeterGeneratorType::Arachne3D; }

bool selected(const PrintObjectConfig &config) { return selected(config.perimeter_generator.value); }

bool acts(const PrintObject &object, const PrintRegionConfig &region)
{
    return selected(object.config()) && region.arachne_3d_in_range.value;
}

bool infill_on_every_layer(const PrintObject &object, const PrintRegionConfig &region) { return acts(object, region); }

void ignore_unused_settings(const PrintObjectConfig &object, PrintRegionConfig &region)
{
    if (selected(object))
        return;
    const PrintRegionConfig &defaults{PrintRegionConfig::defaults()};
    region.arachne_3d_in_range            = defaults.arachne_3d_in_range;
    region.arachne_3d_join_layers         = defaults.arachne_3d_join_layers;
    region.arachne_3d_climb_length        = defaults.arachne_3d_climb_length;
    region.arachne_3d_neighbour_tolerance = defaults.arachne_3d_neighbour_tolerance;
    region.arachne_3d_station_spacing     = defaults.arachne_3d_station_spacing;
}

} // namespace Slic3r::Arachne3D

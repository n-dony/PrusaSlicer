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

} // namespace Slic3r::Arachne3D

///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Selection.hpp"

#include "libslic3r/Print.hpp"

namespace Slic3r::Arachne3D2 {

bool selected(const PrintPathType path) { return path == PrintPathType::Arachne3D2; }

bool selected(const PrintObjectConfig &config) { return selected(config.print_path.value); }

bool acts(const PrintObject &object, const PrintRegionConfig &region)
{
    return selected(object.config()) && region.arachne_3d2_in_range.value;
}

} // namespace Slic3r::Arachne3D2

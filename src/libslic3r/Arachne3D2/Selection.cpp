///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Selection.hpp"

#include <algorithm>

#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::Arachne3D2 {

bool selected(const PrintPathType path) { return path == PrintPathType::Arachne3D2; }

bool selected(const PrintObjectConfig &config) { return selected(config.print_path.value); }

bool acts(const PrintObject &object, const PrintRegionConfig &region)
{
    return selected(object.config()) && region.arachne_3d2_in_range.value;
}

bool leaves_walls(const LayerRegion &region, const Ordered &ordered)
{
    const auto &walls{region.perimeters().entities};
    return std::any_of(walls.begin(), walls.end(),
        [&ordered](const ExtrusionEntity *of) { return !ordered || !ordered(of); });
}

} // namespace Slic3r::Arachne3D2

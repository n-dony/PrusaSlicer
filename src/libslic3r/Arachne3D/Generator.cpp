///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Generator.hpp"

namespace Slic3r::Arachne3D {

void process_arachne_3d(
    const PerimeterGenerator::Parameters &params,
    const Surface                        &surface,
    const ExPolygons                     *lower_slices,
    const ExPolygons                     *upper_slices,
    Polygons                             &lower_slices_polygons_cache,
    ExtrusionEntityCollection            &out_loops,
    ExtrusionEntityCollection            &out_gap_fill,
    ExPolygons                           &out_fill_expolygons)
{
    PerimeterGenerator::process_arachne(params, surface, lower_slices, upper_slices, lower_slices_polygons_cache,
        out_loops, out_gap_fill, out_fill_expolygons);
}

} // namespace Slic3r::Arachne3D

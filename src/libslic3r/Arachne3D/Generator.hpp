///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D_Generator_hpp_
#define slic3r_Arachne3D_Generator_hpp_

#include "libslic3r/PerimeterGenerator.hpp"

namespace Slic3r::Arachne3D {

class LaneTable;

// The perimeters of one surface of a layer region where Arachne 3D acts. Parameters and results are those of
// PerimeterGenerator::process_arachne().
void process_arachne_3d(
    // Inputs:
    const PerimeterGenerator::Parameters &params,
    const Surface                        &surface,
    const ExPolygons                     *lower_slices,
    const ExPolygons                     *upper_slices,
    // Cache:
    Polygons                             &lower_slices_polygons_cache,
    // Output:
    ExtrusionEntityCollection            &out_loops,
    ExtrusionEntityCollection            &out_gap_fill,
    ExPolygons                           &out_fill_expolygons,
    // What lies beside what is added to it; none on the first layer of an object, which is Arachne's.
    LaneTable                            *lane_table = nullptr);

} // namespace Slic3r::Arachne3D

#endif // slic3r_Arachne3D_Generator_hpp_

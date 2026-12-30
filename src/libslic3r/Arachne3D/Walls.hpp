///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D_Walls_hpp_
#define slic3r_Arachne3D_Walls_hpp_

#include <vector>

#include "WallLines.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/PerimeterGenerator.hpp"

namespace Slic3r {
class Surface;
}

namespace Slic3r::Arachne3D {

// The walls of one surface, before they become extrusions: the lines, and what lies beside what.
struct Walls
{
    // As process_arachne() gives them to the ordering: E and H first. With one wall on top surfaces the lines of the
    // inner run follow those of the outer one.
    std::vector<Arachne::VariableWidthLines> toolpaths;
    // Parallel to toolpaths: the same lines with their pieces, and the run: 0, or 1 for the inner run.
    std::vector<Lines> raw;
    std::vector<int>   run_of_inset;
    // The pieces of all runs, and the run of each.
    std::vector<Piece> pieces;
    std::vector<int>   run_of_piece;
    ExPolygons         infill_contour;
    // Of one wall on top surfaces: the area which got one wall only.
    ExPolygons         top;
};

// The first part of PerimeterGenerator::process_arachne(), up to the ordering, with lines which know their
// neighbours. Between the lines of two runs these are found by their geometry, within
// `neighbour_tolerance` (mm) of half of both widths.
Walls walls_of_surface(const PerimeterGenerator::Parameters &params, const Surface &surface,
    const ExPolygons *lower_slices, const ExPolygons *upper_slices, double neighbour_tolerance);

} // namespace Slic3r::Arachne3D

#endif // slic3r_Arachne3D_Walls_hpp_

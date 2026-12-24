#ifndef libslic3r_SeamNearestHold_hpp_
#define libslic3r_SeamNearestHold_hpp_

#include <vector>

#include "libslic3r/GCode/SeamChoice.hpp"
#include "libslic3r/GCode/SeamPerimeters.hpp"

namespace Slic3r::Seams::NearestHold {

// Nearest seam held from layer to layer: a perimeter takes the point closest to the seam of the layer below.
// `perimeters` is ordered from the first layer up; the result has the same shape.
// max_distance: farthest a seam below may be from an outline to be followed.
// max_detour: corner snapping distance of the nearest point search.
std::vector<std::vector<SeamPerimeterChoice>> get_object_seams(
    std::vector<std::vector<Perimeters::BoundedPerimeter>> &&perimeters,
    const double max_distance,
    const double max_detour
);

} // namespace Slic3r::Seams::NearestHold

#endif // libslic3r_SeamNearestHold_hpp_

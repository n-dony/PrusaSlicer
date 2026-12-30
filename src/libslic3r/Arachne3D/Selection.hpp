///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D_Selection_hpp_
#define slic3r_Arachne3D_Selection_hpp_

#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class PrintObject;
} // namespace Slic3r

// The only place which asks whether the perimeter generator "Arachne 3D" is selected.
namespace Slic3r::Arachne3D {

bool selected(PerimeterGeneratorType generator);
// The object's own choice. A height range cannot change the generator: it has 'arachne_3d_in_range'.
bool selected(const PrintObjectConfig &config);
// Whether Arachne 3D acts in a region of `object`: selected, and not switched off there.
bool acts(const PrintObject &object, const PrintRegionConfig &region);
// Whether the infill of a region of `object` is printed on every layer, whatever 'Combine infill every' and
// 'Automatic infill combination' say: where Arachne 3D acts.
bool infill_on_every_layer(const PrintObject &object, const PrintRegionConfig &region);
// With another generator the settings which only Arachne 3D reads are put back to their defaults in the settings of a
// region: a height range or a modifier which sets one of them does not become a region of its own there.
void ignore_unused_settings(const PrintObjectConfig &object, PrintRegionConfig &region);

} // namespace Slic3r::Arachne3D

#endif // slic3r_Arachne3D_Selection_hpp_

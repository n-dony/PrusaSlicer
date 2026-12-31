///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D2_Selection_hpp_
#define slic3r_Arachne3D2_Selection_hpp_

#include <functional>

#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class ExtrusionEntity;
class LayerRegion;
class PrintObject;
} // namespace Slic3r

// The only place which asks whether the print path "Arachne3D²" is selected.
namespace Slic3r::Arachne3D2 {

bool selected(PrintPathType path);
// The object's own choice. A height range cannot change it: it has 'arachne_3d2_in_range'.
bool selected(const PrintObjectConfig &config);
// Whether Arachne3D² acts in a region of `object`: selected, and not switched off there.
bool acts(const PrintObject &object, const PrintRegionConfig &region);

// The walls and infill which the print path orders at export (Relay::orders()). Empty: none.
using Ordered = std::function<bool(const ExtrusionEntity *)>;
// Whether walls of this region on this layer are left to the normal print: the settings of its order, those of the
// continuous routes and of 'Hole walls', are read for them and for no others.
bool leaves_walls(const LayerRegion &region, const Ordered &ordered);

} // namespace Slic3r::Arachne3D2

#endif // slic3r_Arachne3D2_Selection_hpp_

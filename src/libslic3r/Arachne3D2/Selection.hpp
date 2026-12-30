///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D2_Selection_hpp_
#define slic3r_Arachne3D2_Selection_hpp_

#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class PrintObject;
} // namespace Slic3r

// The only place which asks whether the print path "Arachne3D²" is selected.
namespace Slic3r::Arachne3D2 {

bool selected(PrintPathType path);
// The object's own choice. A height range cannot change it: it has 'arachne_3d2_in_range'.
bool selected(const PrintObjectConfig &config);
// Whether Arachne3D² acts in a region of `object`: selected, and not switched off there.
bool acts(const PrintObject &object, const PrintRegionConfig &region);

} // namespace Slic3r::Arachne3D2

#endif // slic3r_Arachne3D2_Selection_hpp_

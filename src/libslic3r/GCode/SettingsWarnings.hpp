#ifndef slic3r_GCode_SettingsWarnings_hpp_
#define slic3r_GCode_SettingsWarnings_hpp_

#include <string>
#include <vector>

#include "CoolingBuffer.hpp"
#include "libslic3r/Arachne3D2/Selection.hpp"

namespace Slic3r {

class Print;

namespace GCode {

// Where a setting of the print, an object or a height range asks for something which the print does not have:
// one text per object and cause, with the number of layers and the first height. It changes no setting and no
// G-code. overruled_cooling, cut_cooling and apart_cooling: CoolingBuffer::overruled_requests(), cut_requests()
// and apart_requests() of this export. ordered: the walls which the print path Arachne3D2 orders; a setting which is
// not read for them is told of the other walls only.
std::vector<std::string> settings_warnings(const Print &print,
                                           const std::vector<CombinedCoolingRequest> &overruled_cooling,
                                           const std::vector<CombinedCoolingRequest> &cut_cooling,
                                           const std::vector<CombinedCoolingRequest> &apart_cooling,
                                           const Arachne3D2::Ordered &ordered = {});

} // namespace GCode
} // namespace Slic3r

#endif // slic3r_GCode_SettingsWarnings_hpp_

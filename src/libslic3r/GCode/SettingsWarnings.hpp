#ifndef slic3r_GCode_SettingsWarnings_hpp_
#define slic3r_GCode_SettingsWarnings_hpp_

#include <string>
#include <vector>

#include "CoolingBuffer.hpp"

namespace Slic3r {

class Print;

namespace GCode {

// Where a setting of the print, an object or a height range asks for something which the print does not have:
// one text per object and cause, with the number of layers and the first height. It changes no setting and no
// G-code. overruled_cooling, cut_cooling and apart_cooling: CoolingBuffer::overruled_requests(), cut_requests()
// and apart_requests() of this export.
std::vector<std::string> settings_warnings(const Print &print,
                                           const std::vector<CombinedCoolingRequest> &overruled_cooling,
                                           const std::vector<CombinedCoolingRequest> &cut_cooling,
                                           const std::vector<CombinedCoolingRequest> &apart_cooling);

} // namespace GCode
} // namespace Slic3r

#endif // slic3r_GCode_SettingsWarnings_hpp_

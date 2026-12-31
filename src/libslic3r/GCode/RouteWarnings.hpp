#ifndef libslic3r_RouteWarnings_hpp_
#define libslic3r_RouteWarnings_hpp_

#include <string>
#include <vector>

#include "libslic3r/Arachne3D2/Selection.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class Print;
} // namespace Slic3r

// Continuous routes: the text of the warnings, from the Report of RoutePlanner (STEP-18).
// Owner: stream G (round 2).
namespace Slic3r::GCode::Routes {

class Planner;
struct Report;

// The settings that the text of a warning depends on.
struct WarningSettings
{
    ContinuousRoute route{ContinuousRoute::HalfLoops};
    // Of the object. Where the report has the choice of the layers of which an advice speaks, that one is named.
    InternalSeamOffsetHoles holes{isohAlternate};
    bool pressure_equalizer{false};
    bool spiral_vase{false};
    // STEP-47: how a line in no path is printed (Half height).
    UnjoinedLines unjoined{UnjoinedLinesPrinted};
    // STEP-50: the object has walls of several routes, so the warning names its own.
    bool name_route{false};
    // A wall of this route has another 'longest overhang' than usual.
    bool own_overhang_length{false};
};

// The warning of one object; empty: there is nothing to say.
std::string warning_text(const std::string &object_name, const Report &report, const WarningSettings &settings);

// The warnings of all objects of `print` that have a route on, one per object and route at most. To be called
// when the export has planned the last layer: it counts the layers it slows. ordered: the walls which the print path
// Arachne3D2 orders; what a setting of theirs misses is not told.
std::vector<std::string> route_warnings(const Print &print, const Planner &planner,
    const Arachne3D2::Ordered &ordered = {});

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteWarnings_hpp_

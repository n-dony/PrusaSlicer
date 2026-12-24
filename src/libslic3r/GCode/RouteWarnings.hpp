#ifndef libslic3r_RouteWarnings_hpp_
#define libslic3r_RouteWarnings_hpp_

#include <string>
#include <vector>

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
    InternalSeamOffsetHoles holes{isohAlternate};
    bool pressure_equalizer{false};
    bool spiral_vase{false};
};

// The warning of one object; empty: there is nothing to say. A route that is not built yet says so,
// whatever the report holds.
std::string warning_text(const std::string &object_name, const Report &report, const WarningSettings &settings);

// The warnings of all objects of `print` that have a route on, one per object at most. To be called
// when the export has planned the last layer: it counts the layers it slows.
std::vector<std::string> route_warnings(const Print &print, const Planner &planner);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteWarnings_hpp_

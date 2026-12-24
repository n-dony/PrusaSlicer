#include "RouteFallback.hpp"

#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::GCode::Routes {

// The limits of the values are those of validate() in PrintConfig.cpp, which does not see the settings
// of an object.
std::vector<Reason> object_refusals(const PrintObject &object)
{
    const PrintObjectConfig &config{object.config()};
    std::vector<Reason> reasons;
    // D6. On a loop of 1 mm: also 0 for a percentage that is a number of whole turns.
    if (!(Seams::Offset::Settings::from_config(config).length_on(1.) > 0.))
        reasons.push_back(Reason::NoOffset);
    // D20: the seam depends on where the nozzle comes from.
    if (config.seam_position.value == spNearest)
        reasons.push_back(Reason::NearestSeam);
    const double overlap{config.continuous_route_overlap.value};
    const double taper{config.continuous_route_crossing_taper.value};
    const double steepness{config.continuous_route_steepness.value};
    if (!(config.continuous_route_link_length.value >= 1.) || !(overlap >= 0. && overlap <= 100.) ||
        !(config.continuous_route_ramp_length.value > 0.) || !(taper >= 0. && taper <= 100.) ||
        !(steepness >= MinSigmoidSteepness && steepness <= MaxSigmoidSteepness))
        reasons.push_back(Reason::BadValue);
    return reasons;
}

std::optional<Reason> reason_of(const WallIssue issue)
{
    switch (issue) {
    case WallIssue::SingleLoop: return std::nullopt; // D15: not reported
    case WallIssue::TwoExternalsOnly: return Reason::TwoExternalsOnly;
    case WallIssue::NotNested: return Reason::NotNested;
    case WallIssue::Overhang: return Reason::Overhang;
    case WallIssue::Height: return Reason::Combined;
    }
    return std::nullopt;
}

std::optional<Reason> wall_refusal(const Wall &, const Layer &, const PrintRegion &)
{
    return std::nullopt; // STEP-16
}

} // namespace Slic3r::GCode::Routes

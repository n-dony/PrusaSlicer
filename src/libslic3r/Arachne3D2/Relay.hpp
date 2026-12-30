///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D2_Relay_hpp_
#define slic3r_Arachne3D2_Relay_hpp_

#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"

namespace Slic3r {
class Print;
} // namespace Slic3r

// The order of the walls and infill of the objects with the print path Arachne3D², and the path of each of their layers
// (plan 2026-12-30-arachne3d2-relay-plan.md, STEP-01 Part B). Its lines are the lanes of Lanes.hpp. Where a wall has
// infill, its inner lanes are laid in two halves of a layer, one before and one after the outer line.
namespace Slic3r::Arachne3D2 {

class Relay final : public GCode::JoinedPath::Planner
{
public:
    Relay();
    ~Relay() override;
    // Before the export, after the continuous routes: reads the objects and notes what it orders. `fit`: how the export
    // turns its lines into arcs. It holds pointers into the print until the next call.
    void init(const Print &print, const GCode::Routes::Planner &routes,
        const GCode::SmoothPathCache::InterpolationParameters &fit);
    bool orders(const ExtrusionEntity *entity) const override;
    std::optional<GCode::JoinedPath::LayerPath> plan(const Layer &layer, std::size_t instance,
        const std::vector<GCode::ExtrusionOrder::SliceExtrusions> &normal) override;
    // What the export is to tell of each object, after it.
    std::vector<std::string> warnings() const;

private:
    struct State;
    std::unique_ptr<State> m_state;
};

// Tests: changes a planned path before it is checked and written.
inline std::function<void(GCode::JoinedPath::LayerPath &)> path_for_test;

} // namespace Slic3r::Arachne3D2

#endif // slic3r_Arachne3D2_Relay_hpp_

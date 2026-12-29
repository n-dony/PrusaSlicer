#ifndef slic3r_GCode_JoinedPath_PathExport_hpp_
#define slic3r_GCode_JoinedPath_PathExport_hpp_

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "libslic3r/GCode/JoinedPath/PathPlan.hpp"

namespace Slic3r::GCode::PrintOrder3D {
class Joins;
}

// The way of a planned path into the G-code (plan Arachne3D2, SH-S1). There is no second writer: the pieces become the
// extrusions of a copy, as the export holds them, and GCodeGenerator writes them as it writes all others.
namespace Slic3r::GCode::JoinedPath {

// A plan which repeats the normal order exactly.
LayerPath repeat_normal(const std::vector<ExtrusionOrder::SliceExtrusions> &normal);

// The extrusions which write the path.
std::vector<ExtrusionOrder::SliceExtrusions> to_slices(const LayerPath &path);

// The entry. Where a path is planned for this copy of the layer, it takes the place of its walls and infill, and
// `position` (on the bed) becomes its end. `normal` is what the normal print would write; `offset` places the copy.
// `joins`: 'Join layers' of Arachne 3D, the planner which this build has.
void take_plan(const Layer &layer, std::size_t instance, const Point &offset,
    std::vector<ExtrusionOrder::SliceExtrusions> &normal, std::optional<Point> &position,
    PrintOrder3D::Joins *joins = nullptr);

// Tests: makes the plan of a copy and layer in place of the planner.
using PlanForTest = std::function<std::optional<LayerPath>(
    const Layer &layer, std::size_t instance, const std::vector<ExtrusionOrder::SliceExtrusions> &normal)>;
inline PlanForTest plan_for_test;

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_PathExport_hpp_

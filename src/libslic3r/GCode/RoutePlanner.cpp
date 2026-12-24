#include "RoutePlanner.hpp"

#include "libslic3r/GCode/SeamPlacer.hpp"

namespace Slic3r::GCode::Routes {

void Planner::init(
    SpanOfConstPtrs<PrintObject> /* objects */,
    const Seams::Placer & /* seam_placer */,
    const PrintConfig & /* config */,
    const std::function<void()> & /* throw_if_canceled */
)
{
    m_reports.clear();
}

const Route *Planner::find(const ExtrusionEntity * /* entity */) const
{
    return nullptr;
}

} // namespace Slic3r::GCode::Routes

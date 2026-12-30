#ifndef slic3r_GCode_JoinedPath_PathExport_hpp_
#define slic3r_GCode_JoinedPath_PathExport_hpp_

#include <algorithm>
#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "libslic3r/GCode/JoinedPath/PathPlan.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"

// The way of a planned path into the G-code (plan Arachne3D2, SH-S1). There is no second writer: the pieces become the
// extrusions of a copy, as the export holds them, and GCodeGenerator writes them as it writes all others.
namespace Slic3r::GCode::JoinedPath {

// A plan which repeats the normal order exactly.
LayerPath repeat_normal(const std::vector<ExtrusionOrder::SliceExtrusions> &normal);

// A way of printing which orders walls and infill itself: it says what it orders, and plans the layers which hold
// some of it.
class Planner
{
public:
    virtual ~Planner() = default;
    // Whether it orders this wall line, or the walls or a fill of an island (their collection): no continuous route
    // acts on what it orders. Of the walls of an island it orders all or none, since one route is the path of several
    // of their lines.
    virtual bool orders(const ExtrusionEntity *entity) const = 0;
    // The path of one copy of a layer in place of what `normal` writes; nothing: not planned by it.
    virtual std::optional<LayerPath> plan(const Layer &layer, std::size_t instance,
        const std::vector<ExtrusionOrder::SliceExtrusions> &normal) = 0;
};

// The planners of a print.
struct Planners
{
    std::vector<Planner *> list; // in the order in which they are asked
    bool orders(const ExtrusionEntity *entity) const // any of them
    {
        return std::any_of(list.begin(), list.end(),
            [entity](const Planner *planner) { return planner->orders(entity); });
    }
};

// The continuous routes as the export asks for them: they give way line by line, and have none for what a planner
// orders.
class RoutesView
{
public:
    RoutesView(const Routes::Planner &routes, const Planners &planners) : m_routes{routes}, m_planners{planners} {}

    // Whether no route acts on this line or collection.
    bool gives_way(const ExtrusionEntity *entity) const { return m_planners.orders(entity); }

    const Routes::Route *find(const ExtrusionEntity *line) const
    {
        return gives_way(line) ? nullptr : m_routes.find(line);
    }
    const Point *held_start(const ExtrusionEntity *line) const
    {
        return gives_way(line) ? nullptr : m_routes.held_start(line);
    }
    bool takes_no_scarf(const ExtrusionEntity *line) const
    {
        return !gives_way(line) && m_routes.takes_no_scarf(line);
    }
    // An order which islands share still holds the lines of one of them which gives way: gives_way() of each line.
    const std::vector<Routes::PrintedLine> *order_of(const ExtrusionEntityCollection *island) const
    {
        return gives_way(island) ? nullptr : m_routes.order_of(island);
    }
    const std::vector<Routes::HoleVisit> *visits_of(const ExtrusionEntityCollection *island) const
    {
        return gives_way(island) ? nullptr : m_routes.visits_of(island);
    }
    const ExtrusionOrder::InfillStart *infill_start_of(const ExtrusionEntityCollection *island) const
    {
        return gives_way(island) ? nullptr : m_routes.infill_start_of(island);
    }

private:
    const Routes::Planner &m_routes;
    const Planners &m_planners;
};

// The extrusions which write the path.
std::vector<ExtrusionOrder::SliceExtrusions> to_slices(const LayerPath &path);

// The entry. Where a path is planned for this copy of the layer, it takes the place of its walls and infill, and
// `position` (on the bed) becomes its end. `normal` is what the normal print would write; `offset` places the copy.
// The first of the `planners` which gives a plan wins.
void take_plan(const Layer &layer, std::size_t instance, const Point &offset,
    std::vector<ExtrusionOrder::SliceExtrusions> &normal, std::optional<Point> &position, const Planners &planners);

// Tests: makes the plan of a copy and layer in place of the planners.
using PlanForTest = std::function<std::optional<LayerPath>(
    const Layer &layer, std::size_t instance, const std::vector<ExtrusionOrder::SliceExtrusions> &normal)>;
inline PlanForTest plan_for_test;
// Tests: a planner which the export puts before the others of the print.
inline Planner *planner_for_test{nullptr};

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_PathExport_hpp_

#ifndef libslic3r_RoutePlanner_hpp_
#define libslic3r_RoutePlanner_hpp_

#include <cstddef>
#include <functional>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::Seams {
class Placer;
}

// Continuous routes: seams, settings, reasons and the table of routes.
namespace Slic3r::GCode::Routes {

struct Route
{
    std::vector<const ExtrusionLoop *> members;
    const ExtrusionLoop *carrier;
    SmoothPath path;
    double max_mm3_per_mm, tightest_bend, steepest_section;
};

enum class Reason {
    NoOffset, NearestSeam, BadValue, TwoExternalsOnly, NotNested, Overhang, NoRoom, Corner, StrictNotMet,
    Combined, SubLayers, FuzzySkin, InfillFirst, HalfTooThin, NearbyMaterial
};

struct Report
{
    std::map<Reason, std::pair<std::size_t, double>> normal; // layers, first z
    std::size_t routed_layers{}, slowed_layers{}, lined_up_layers{};
};

class Planner
{
public:
    // Plans the routes of all objects and forgets those of an earlier call. `seam_placer` must have
    // been initialized with the same objects. The routes hold pointers to the loops of the objects.
    void init(
        SpanOfConstPtrs<PrintObject> objects,
        const Seams::Placer &seam_placer,
        const PrintConfig &config,
        const std::function<void()> &throw_if_canceled
    );
    const Route *find(const ExtrusionEntity *entity) const; // nullptr: not part of a route
    const std::map<const PrintObject *, Report> &reports() const { return m_reports; }

private:
    std::vector<Route> m_routes;
    std::unordered_map<const ExtrusionEntity *, std::size_t> m_table; // loop -> its route in m_routes
    std::map<const PrintObject *, Report> m_reports;
};

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RoutePlanner_hpp_

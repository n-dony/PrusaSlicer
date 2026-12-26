#ifndef libslic3r_RoutePlanner_hpp_
#define libslic3r_RoutePlanner_hpp_

#include <cstddef>
#include <functional>
#include <map>
#include <mutex>
#include <optional>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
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
    double max_mm3_per_mm, tightest_bend;
    // The steepest climb of the path, mm of Z per mm of path: what the speed on the ramp has to respect for
    // the Z jerk. 0: it stays at one height.
    double steepest_rise{0.};
    // [i]: what limits the speed of path[i], a link, an end bead or the ramp (STEP-35). Empty: nothing
    // limits any.
    std::vector<Limit> limits{};
};

// A wall without room for its links and joints (Reason::NoRoom): the length of its outer perimeter and the
// length at which they would have room, mm; 0: none was found.
struct NoRoomWall
{
    double length, needed;
};

// What the planner and the export counted in one object. The warnings of STEP-18 (RouteWarnings) read
// it; Planner fills it.
struct Report
{
    // Layers and first z of each reason.
    std::map<Reason, std::pair<std::size_t, double>> normal;
    std::size_t routed_layers{};
    std::size_t slowed_layers{}; // D27 and the Z jerk, counted by count_slowed() during the export
    // Layers with a route that is kept although all its joints line up (STEP-17, default protection).
    std::size_t lined_up_layers{};
    // Layers with a route that is kept although Strict is not met: Strict only warns (STEP-38).
    std::size_t strict_unmet_layers{};
    // Layers with a route of Half height on a thin wall which joins the hole's external at the outer seam
    // although the holes setting, the Rotating seam's "Seam on holes" or a seam painted on the hole asks for
    // another place (STEP-37, STEP-38).
    std::size_t hole_join_layers{};
    // D24, STEP-38: layers with a route beside which finished material stands too close for the lowered nozzle,
    // the first z of them, what it is and how close.
    std::size_t too_close_layers{};
    double too_close_z{};
    TooClose too_close;
    // On some layer it stands more than half that layer above the nozzle: only what is finished when one object
    // is printed after the other does.
    bool too_close_above_half{};
    // Of the walls without room: one on the first such layer, nothing where its plan had room and its geometry
    // had not; whether a thin wall was among them, and whether a shorter ramp would make room.
    std::optional<NoRoomWall> no_room;
    bool no_room_thin{};
    bool no_room_ramp{};
};

class Planner
{
public:
    // Plans the routes of all objects of `print` and forgets those of an earlier call. `seam_placer`
    // must have been initialized with the same objects. The routes hold pointers to the loops of the
    // objects. `config` is that of the print, or what a test changed of it.
    void init(
        const Print &print,
        const Seams::Placer &seam_placer,
        const PrintConfig &config,
        const std::function<void()> &throw_if_canceled
    );
    const Route *find(const ExtrusionEntity *entity) const; // nullptr: not part of a route
    const std::map<const PrintObject *, Report> &reports() const { return m_reports; }
    // Counts the layer of the route of `entity` in slowed_layers of its object (D27): each layer once,
    // however often it is called. Thread-safe against other calls of itself; reports() is to be read
    // when the export is done.
    void count_slowed(const ExtrusionEntity *entity) const;
    // For tests only: when set, init() calls it for each route it planned, so that a test can export a
    // path that no topology builds yet. Empty otherwise.
    inline static std::function<void(Route &)> change_route_for_test{};

private:
    std::vector<Route> m_routes;
    std::unordered_map<const ExtrusionEntity *, std::size_t> m_table; // loop -> its route in m_routes
    // Object and layer index of each route of m_routes.
    std::vector<std::pair<const PrintObject *, std::size_t>> m_route_layers;
    // What count_slowed() writes: the layers counted so far, and m_reports.
    mutable std::set<std::pair<const PrintObject *, std::size_t>> m_slowed;
    mutable std::map<const PrintObject *, Report> m_reports;
    mutable std::mutex m_mutex;
};

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RoutePlanner_hpp_

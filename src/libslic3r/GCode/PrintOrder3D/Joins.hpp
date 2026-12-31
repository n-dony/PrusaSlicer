#ifndef slic3r_GCode_PrintOrder3D_Joins_hpp_
#define slic3r_GCode_PrintOrder3D_Joins_hpp_

#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
#include "libslic3r/Point.hpp"

namespace Slic3r {
class ExtrusionEntity;
class ExtrusionLoop;
class Layer;
class Print;
class PrintObject;
} // namespace Slic3r

namespace Slic3r::GCode::Routes {
enum class CrossingUnfit;
} // namespace Slic3r::GCode::Routes

// 'Join layers' of the perimeter generator 'Arachne 3D' (plan Arachne3D2, SH-S2): which layer changes of a print are
// joined, and, for walls of one line, the paths which do it.
//
// In this build three kinds of layer change are joined, from the infill onto the wall, along a wall of one line, and
// inside a thin wall:
//  - the first wall of a layer with 'Continuous route: Half height' starts where the infill of the layer below ends and
//    climbs there by half a layer (CL-01). The routes' planner shapes it (GCode/RoutePlanner); this class says of which
//    layers it may be asked, and counts.
//  - a part of a layer which is one closed line and nothing else, above one like it, moved sideways by no more than
//    'Continuous route: largest overhang', from the second layer up: its bead goes on over the layer change (W4),
//    starts from nothing (W5) and ends fading (W5).
//  - where its method is chosen: a layer of a thin wall which starts inside it where the layer below ended (plan
//    2026-12-30-inside-climb-plan.md). The routes' planner shapes it; this class says what stops it without a path.
// All need that nothing is printed between the two. Every other layer prints as it does without this option, and every
// other change is a stop with its reason.
namespace Slic3r::GCode::PrintOrder3D {

// What is printed between the two layers of a change whose stop is OtherFirst.
enum class ComesFirst { LineApart, Copies, OtherObject, Extruders, GapFill, SubLayers, BridgePass, InfillFirst };

// A change into a layer inside its thin wall which is not made.
struct InsideStop
{
    JoinedPath::Reason why;
    double z{0.};                                   // mm, the print height of the layer
    ComesFirst first{ComesFirst::LineApart};        // of OtherFirst
    std::optional<Routes::CrossingUnfit> unfit{};   // of NoLowStart: why there is no crossing
};

// The layer changes of one object at which the option acts.
struct Count
{
    std::size_t joined{0};
    std::size_t climbed{0}; // of them from the infill onto the wall
    std::size_t inside{0};  // of them inside a thin wall
    std::map<JoinedPath::Reason, std::size_t> stops;
    bool route_set{false};    // a continuous route is set on a joined wall of one line
    bool length_differs{false}; // a change is a stop since the two layers have other climb lengths
    std::string command;        // of the layer change G-code, where it makes changes stops
    std::size_t taken{0};       // layers whose walls a planner before this one orders
    std::size_t corners{0};     // climbs from the infill which lie across a corner
    // Of the changes refused only for their climb length: the length set, from which one they are joined and from which
    // one they fill fully, mm.
    double short_length{0.}, joins_from{0.}, fills_from{0.};
    // Of the changes which the climb length set keeps from the infill or leaves no room: how many would be joined at
    // which shorter one, mm, and the steepest rise of those climbs, mm per mm.
    std::map<double, std::pair<std::size_t, double>> shorter;
    // Of the climbs from the infill which are slower than their line: the slowest of them and the speed of its line.
    double climb_speed{0.}, line_speed{0.}; // mm/s
    // The same of the climbs inside a thin wall.
    double inside_speed{0.}, inside_line_speed{0.}; // mm/s
    // Of the changes inside a thin wall those which are not made, in no order; with the method not chosen, those
    // which are OtherStart could be joined as far as is known without a path.
    std::vector<InsideStop> inside_stops;
    // The settings which the stops name: 'seam move limit' and the largest wall move, mm, and the least joint flow, %.
    double seam_limit{0.}, wall_move{0.}, joint_flow{0.};
};

// For tests only: when set and true, the export refuses the climb into this layer inside its thin wall, as it would
// after a fault of the program which left the nozzle elsewhere than planned.
inline std::function<bool(const Layer &)> refuse_inside_climb_for_test{};

class Joins final : public JoinedPath::Planner
{
public:
    // At export, once per print. `before`: the planners which are asked before this one; walls of which one of them
    // orders a line are not joined.
    void init(const Print &print, const JoinedPath::Planners &before = {});
    // Of the layer `index` of PrintObject::layers(): nothing, its first wall may climb from the infill of the layer
    // below, or start inside its thin wall where that one ends, as far as this class can say: the routes' planner says
    // the rest. Else what stops it; Reason::Other where the planner is not asked.
    std::optional<JoinedPath::Reason> climb_stop(const PrintObject &object, std::size_t index) const;
    // Whether a climb of either kind may be asked of any layer.
    bool asks_climbs() const { return !m_climbs.empty(); }
    // What the routes' planner made of those layers: call it once the routes are planned. Without it no climb counts.
    void take(const Routes::Planner &routes);
    // The export, of a climbing path: it is written at `speed` mm/s, its line at `line_speed`; or it is not written as
    // a climb after all, since the nozzle was not where the plan had it.
    void climbs_at(const Layer &layer, double speed, double line_speed);
    void not_climbed(const Layer &layer) { m_unmade.insert(&layer); }

    // Every wall and fill of a layer with a joined wall.
    bool orders(const ExtrusionEntity *entity) const override { return m_ordered.count(entity) > 0; }

    // A wall which is joined over one of its layer changes: it is not clipped at its seam, takes no scarf and no
    // continuous route.
    bool joined(const ExtrusionEntity *line) const;
    // Where such a wall starts: where the bead of the layer below ended, if it goes on from there. Nullptr: where the
    // seam settings put it. Local to the object.
    const Point *start_of(const ExtrusionEntity *line) const;

    // The path of one copy of a layer in place of what `normal` writes; nothing: printed as today.
    std::optional<JoinedPath::LayerPath> plan(const Layer &layer, std::size_t instance,
        const std::vector<ExtrusionOrder::SliceExtrusions> &normal) override;

    const std::map<const PrintObject *, Count> &counts() const { return m_counts; }
    // What the export tells, one text for each object with the option on, also where no layer change is joined: a
    // selected option which does nothing says why.
    std::vector<std::string> warnings() const;
    // What the export tells as an error, one text for each object: joins inside a thin wall which were planned and
    // are not written. All was decided before the export, so this is a fault of the program.
    std::vector<std::string> errors() const;

private:
    struct Wall
    {
        const ExtrusionLoop *line{nullptr};
        bool in{false}, out{false};
        JoinedPath::Reason why_not_in{JoinedPath::Reason::FirstOrLast};
        double length{0.};     // mm, the join length
        double piece{0.};      // mm, the longest move on the climb
        double most_speed{0.}; // mm/s on the climb
        bool keeps_temperature{true};
    };
    // Where the bead is after the last wall which was planned.
    struct Bead
    {
        const Layer *layer{nullptr};
        std::size_t instance{0};
        SmoothPath lap;
        Point end;
    };

    std::unordered_map<const Layer *, Wall> m_walls;
    std::unordered_map<const ExtrusionEntity *, const Layer *> m_lines;
    std::unordered_set<const ExtrusionEntity *> m_ordered; // orders()
    std::map<const Layer *, const PrintObject *> m_climbs; // of which a climb may be asked
    std::map<const Layer *, JoinedPath::Reason> m_inside_stops; // of changes inside a thin wall, known without a path
    std::set<const Layer *> m_inside;                           // of m_climbs, joined inside a thin wall
    // Of each of m_inside: how far its seam moved on, and the length of its lap, mm.
    std::map<const Layer *, std::pair<double, double>> m_moves;
    std::map<const PrintObject *, Count> m_counts;
    std::set<const Layer *> m_unmade; // planned as joined to the layer below, and not written so
    Bead m_bead;
    double m_resolution{0.}; // scaled
    double m_z_jerk{0.};     // mm/s of the printer, 0: none
    bool m_vase{false};      // asked for, with a spiral vase
};

} // namespace Slic3r::GCode::PrintOrder3D

#endif // slic3r_GCode_PrintOrder3D_Joins_hpp_

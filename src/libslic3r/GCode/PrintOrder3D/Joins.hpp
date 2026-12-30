#ifndef slic3r_GCode_PrintOrder3D_Joins_hpp_
#define slic3r_GCode_PrintOrder3D_Joins_hpp_

#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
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

// 'Join layers' of the perimeter generator 'Arachne 3D' (plan Arachne3D2, SH-S2): which walls of a print are joined
// over their layer changes, and the paths which do it.
//
// In this build: a part of a layer which is one closed line and nothing else, above one like it, moved sideways by no
// more than 'Continuous route: largest overhang', from the second layer up, with nothing printed between the two. Its
// bead goes on over the layer change (W4), starts from nothing (W5) and ends fading (W5). Every other layer prints as
// it does without this option, and every other change is a stop with its reason.
namespace Slic3r::GCode::PrintOrder3D {

// The layer changes of one object at which the option acts.
struct Count
{
    std::size_t joined{0};
    std::map<JoinedPath::Reason, std::size_t> stops;
    double shortest_join{0.}; // mm, the shortest join length used
    bool route_set{false};    // a continuous route is set on a joined wall
    bool length_differs{false}; // a change is a stop since the two layers have other join lengths
    std::string command;        // of the layer change G-code, where it makes changes stops
    std::size_t taken{0};       // layers whose walls a planner before this one orders
};

class Joins final : public JoinedPath::Planner
{
public:
    // At export, once per print. `before`: the planners which are asked before this one; walls of which one of them
    // orders a line are not joined.
    void init(const Print &print, const JoinedPath::Planners &before = {});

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
    std::map<const PrintObject *, Count> m_counts;
    std::set<const Layer *> m_unmade; // planned as joined to the layer below, and not written so
    Bead m_bead;
    double m_resolution{0.}; // scaled
    bool m_vase{false};      // asked for, with a spiral vase
};

} // namespace Slic3r::GCode::PrintOrder3D

#endif // slic3r_GCode_PrintOrder3D_Joins_hpp_

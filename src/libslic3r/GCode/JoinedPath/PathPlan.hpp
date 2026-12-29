#ifndef slic3r_GCode_JoinedPath_PathPlan_hpp_
#define slic3r_GCode_JoinedPath_PathPlan_hpp_

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/JoinedPath/Reasons.hpp"

// A planned path (plan Arachne3D2, SH-S1): the data of one copy of an object on one layer, in the order of printing.
// It takes the place of the walls and infill of that copy (PathExport). A plan is made in the export which writes it
// and is not kept.
namespace Slic3r::GCode::JoinedPath {

// How a piece is reached from the one before it (the first of a layer: from the layer below): a join, named by the id
// of its case in the tables ("W4"), or a stop with its reason. Never neither.
class Way
{
public:
    Way() = default;
    static Way join(std::string id) { Way way; way.m_how = std::move(id); return way; }
    static Way stop(const Reason why) { Way way; way.m_how = why; return way; }
    const std::string *join_id() const { return std::get_if<std::string>(&m_how); }
    const Reason *reason() const { return std::get_if<Reason>(&m_how); }

private:
    std::variant<Reason, std::string> m_how{Reason::AsToday};
};

// What a piece was made from: a line of the slicer or, when lines are laid again from the volume (stage 4), an area.
// In this slice always a line.
enum class Source : unsigned char { Line, Area };

enum class Kind : unsigned char { Wall, Infill, Ironing };

// Walls of a hole which are printed between two pieces of one range of infill ('Hole walls').
struct Visit
{
    std::size_t number{0};                      // within its range: neighbours with one number are one visit
    const PrintRegion *walls_region{nullptr};   // as the writer is told it for the walls
    const PrintRegion *range_region{nullptr};   // of the infill around them
    bool arrives_low{false};
    bool leaves_with_thread{false};
};

struct Piece
{
    Way way{};
    Source source{Source::Line};
    Kind kind{Kind::Wall};
    // The points with place, height fraction and flow fraction (Geometry::ArcWelder::Segment). Each element has a copy
    // of the attributes of its line: role, width, height, plastic, overhang values, pass index.
    SmoothPath path;

    // ---- What the writing needs to know about the line it was. Each was needed to write the normal print again.

    // Whose settings are applied to it: of a wall the region of its line, of infill that of its range.
    const PrintRegion *region{nullptr};
    // Pieces of one island are neighbours in the list and are written as the normal print writes an island: its bridge
    // foundation (pass 0) before anything else of the slices, with the island's settings there.
    std::size_t island{0};
    const PrintRegion *island_region{nullptr};
    // Infill and ironing: neighbours with one number are one range, with one list of ramps.
    std::size_t range{0};

    // Walls. The line itself, as an identity only: its length (speed of small perimeters), whether it is closed (the
    // wipe), its role (the move off the seam), the obstacle for travels it becomes, and the route kept for it.
    const ExtrusionEntity *line{nullptr};
    bool reversed{false};                       // the side of the move off the seam
    std::size_t wipe_offset{0};                 // of a closed line: the element at which the wipe begins
    Routes::Part part{Routes::Part::Whole};     // Half height: a half of a line

    std::optional<Visit> visit;
    // A wall with a climb over its layer change.
    std::shared_ptr<const ExtrusionOrder::JoinedWall> joined{};
    // Infill on the ramp of a hole set: what the export needs of each element.
    std::vector<ExtrusionOrder::RampElement> ramp;
};

struct LayerPath
{
    std::vector<Piece> pieces;
};

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_PathPlan_hpp_

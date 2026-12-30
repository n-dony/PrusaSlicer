#ifndef slic3r_GCode_ExtrusionOrder_hpp_
#define slic3r_GCode_ExtrusionOrder_hpp_

#include <vector>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <utility>

#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/GCode/WipeTowerIntegration.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/ShortestPath.hpp"
#include "libslic3r/GCode/ToolOrdering.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r {
class ExtrusionEntity;
class ExtrusionEntityReference;
class Print;
class PrintObject;
class PrintRegion;

namespace GCode {
class WipeTowerIntegration;
namespace Routes {
class Planner;
}  // namespace Routes
}  // namespace GCode
struct PrintInstance;
}  // namespace Slic3r

namespace Slic3r::GCode {
// Object and support extrusions of the same PrintObject at the same print_z.
// public, so that it could be accessed by free helper functions from GCode.cpp
struct ObjectLayerToPrint
{
    ObjectLayerToPrint() : object_layer(nullptr), support_layer(nullptr) {}
    const Layer *object_layer;
    const SupportLayer *support_layer;
    const Layer *layer() const { return (object_layer != nullptr) ? object_layer : support_layer; }
    const PrintObject *object() const {
        return (this->layer() != nullptr) ? this->layer()->object() : nullptr;
    }
    coordf_t print_z() const {
        return (object_layer != nullptr && support_layer != nullptr) ?
            0.5 * (object_layer->print_z + support_layer->print_z) :
            this->layer()->print_z;
    }
};

using ObjectsLayerToPrint = std::vector<GCode::ObjectLayerToPrint>;

struct InstanceToPrint
{
    InstanceToPrint(
        size_t object_layer_to_print_id, const PrintObject &print_object, size_t instance_id
    )
        : object_layer_to_print_id(object_layer_to_print_id)
        , print_object(print_object)
        , instance_id(instance_id) {}

    // Index into std::vector<ObjectLayerToPrint>, which contains Object and Support layers for the
    // current print_z, collected for a single object, or for possibly multiple objects with
    // multiple instances.
    const size_t object_layer_to_print_id;
    const PrintObject &print_object;
    // Instance idx of the copy of a print object.
    const size_t instance_id;
};
} // namespace Slic3r::GCode

namespace Slic3r::GCode::HoleWalls {
struct Export;
}

namespace Slic3r::GCode::JoinedPath {
class RoutesView;
struct Planners;
}

namespace Slic3r::GCode::ExtrusionOrder {

// Where the infill of an island is to start, as a continuous route tells it. Both points are local to the object.
struct InfillStart {
    Point chain_from; // an end point of the first line, exactly: the chain of the fills starts there
    Point at;         // where the nozzle starts; another point than chain_from only on a closed line, split there
};

// Where the infill of an island starts and ends. Both points are local to the object.
struct InfillRun {
    Point first, last;
};

// The places at which the infill of the island can start: those of its first region which has infill lines, as that
// one is printed first. Gap fill and ironing are none. `near` only serves closed lines, which start at the nearest
// place to it.
std::vector<InfillStart> infill_starts(const Layer &layer, const LayerIsland &island, const Point &near);

// The fills of the island as they are printed when told to start at `start`; nothing without infill lines.
std::optional<InfillRun> infill_run(const Layer &layer, const LayerIsland &island, const InfillStart &start);

// One line of the fills of an island, as the export prints it.
struct FillLine
{
    const ExtrusionEntity *entity;
    bool flipped;              // printed from its last point
    const LayerRegion *region; // its region on the layer
    Point from, to;            // where it is entered and left, local to the object
};

// The fills of the island in the order of the export, without ironing, for a nozzle at `near`. With `start`, the
// first run with a line of infill starts as told. infill_run() follows the same order.
std::vector<FillLine> printed_fills(const Layer &layer, const LayerIsland &island, const std::optional<Point> &near,
    const InfillStart *start = nullptr);

// What the export needs of an element of an infill item which the ramp of a hole set makes, or of a wall with a climb:
// the plastic per mm of its whole line, for automatic and volumetric speeds, and the speed it is not printed faster
// than, mm/s.
struct RampElement
{
    double line_mm3_per_mm;
    double most_speed{std::numeric_limits<double>::infinity()};
    // No temperature command before it: a thread between the infill and the walls of a hole, at whose start the head
    // would stand and wait on a wall; or a bead which goes on over a layer change. The element after it has the command.
    bool keeps_temperature{false};
};

// A wall of one line which 'Join layers' of Arachne 3D joins over a layer change (GCode/PrintOrder3D).
struct JoinedWall
{
    std::vector<RampElement> ramp; // one for each element of its path
    bool goes_on{false};           // the bead of the layer below goes on: no travel, no move of Z
    bool starts_low{false};        // the chain starts here: the nozzle is taken down to its start
    GCode::SmoothPath wipe;        // what a retraction behind it wipes along
};

struct Perimeter {
    GCode::SmoothPath smooth_path;
    bool reversed;
    const ExtrusionEntity *extrusion_entity;
    std::size_t wipe_offset;
    // Half height: a line may be printed as two halves, each a perimeter of its own here.
    Routes::Part part{Routes::Part::Whole};
    // Its region, where that is not certain to be the one of the IslandExtrusions which hold it; else nullptr.
    const PrintRegion *region{nullptr};
    // With a climb over its layer change.
    std::shared_ptr<const JoinedWall> joined{};
};

// The walls of a hole set, printed between two parts of the infill: before items[before] of its InfillRange.
struct WallVisit
{
    std::size_t before;
    const PrintRegion *region;
    std::vector<Perimeter> perimeters;
    // Half height: the nozzle is already down at the start of the first path, after the ramp of the infill line.
    bool arrives_low{false};
    // A thread leads from the end of the walls back to the infill: the head does not move off them first.
    bool leaves_with_thread{false};
};

struct InfillRange {
    std::vector<SmoothPath> items;
    const PrintRegion *region;
    std::vector<WallVisit> visits{}; // ordered by `before`
    // By the item: those of a ramp, one for each element.
    std::map<std::size_t, std::vector<RampElement>> ramps{};
};

struct IslandExtrusions {
    const PrintRegion *region;
    std::vector<Perimeter> perimeters;
    std::vector<InfillRange> infill_ranges;
    bool infill_first{false};
};

struct SliceExtrusions {
    std::vector<IslandExtrusions> common_extrusions;
    std::vector<InfillRange> ironing_extrusions;
};

struct SupportPath {
    SmoothPath path;
    bool is_interface;
};

struct NormalExtrusions {
    Point instance_offset;
    std::vector<SupportPath> support_extrusions;
    std::vector<SliceExtrusions> slices_extrusions;
};

struct OverridenExtrusions {
    Point instance_offset;
    std::vector<SliceExtrusions> slices_extrusions;
};

/**
 * Intentionally strong type representing a point in a coordinate system
 * of an instance. Introduced to avoid confusion between local and
 * global coordinate systems.
 */
struct InstancePoint {
    Point local_point;
};

using PathSmoothingResult = std::pair<GCode::SmoothPath, std::size_t>;
// `start_at`: where a closed line is to start, local to the object, whatever the seam settings say; nullptr: as they do.
using PathSmoothingFunction = std::function<PathSmoothingResult(
    const Layer *, const PrintRegion *, const ExtrusionEntityReference &, const unsigned extruder_id, std::optional<InstancePoint> &previous_position, std::optional<std::size_t> sub_pass,
    const Point *start_at
)>;

struct BrimPath {
    SmoothPath path;
    bool is_loop;
};

struct ExtruderExtrusions {
    unsigned extruder_id;
    std::vector<std::pair<std::size_t, GCode::SmoothPath>> skirt;
    std::vector<BrimPath> brim;
    std::vector<OverridenExtrusions> overriden_extrusions;
    std::vector<NormalExtrusions> normal_extrusions;
    std::optional<Point> wipe_tower_start;
};

// High-definition external perimeter loops of one region and one sub-pass (external perimeter resolution).
struct SubPassExtrusions {
    const PrintRegion *region;
    std::vector<Perimeter> perimeters;
};

static constexpr const double min_gcode_segment_length = 0.002;

// Chained loops of the lower external pass `pass` (0 .. k-2) of one object layer for one instance and one extruder.
// The seam placer and scarf apply to the sub-pass loops as for the main loop (real layer and region are passed to
// the smoothing function together with the pass index).
std::vector<SubPassExtrusions> extract_sub_pass_perimeters(
    const Print &print,
    const Layer &layer,
    const std::size_t pass,
    const LayerTools &layer_tools,
    const std::size_t instance_id,
    const unsigned extruder_id,
    const Point &offset,
    std::optional<Point> &previous_position,
    const PathSmoothingFunction &smooth_path
);

bool is_empty(const std::vector<SubPassExtrusions> &extrusions);

bool is_empty(const std::vector<SliceExtrusions> &extrusions);

std::vector<ExtruderExtrusions> get_extrusions(
    const Print &print,
    const GCode::WipeTowerIntegration *wipe_tower,
    const GCode::ObjectsLayerToPrint &layers,
    const bool is_first_layer,
    const LayerTools &layer_tools,
    const std::vector<InstanceToPrint> &instances_to_print,
    const std::map<unsigned int, std::pair<size_t, size_t>> &skirt_loops_per_extruder,
    unsigned current_extruder_id,
    const PathSmoothingFunction &smooth_path,
    bool get_brim,
    std::optional<Point> previous_position,
    const JoinedPath::RoutesView *routes = nullptr, // the continuous routes, the order of its islands
    const HoleWalls::Export *holes = nullptr,   // 'Hole walls'; nullptr: all walls are printed before the infill
    const JoinedPath::Planners *planners = nullptr // the planners; nullptr: none
);

// The first point of the extrusions.
struct FirstPoint
{
    Geometry::ArcWelder::Segment segment;
    const ExtrusionEntity *perimeter{nullptr}; // where the point is that of a perimeter
    Routes::Part part{Routes::Part::Whole};    // of that perimeter
    const JoinedWall *joined{nullptr};         // of that perimeter
};

std::optional<FirstPoint> get_first_point(const std::vector<ExtruderExtrusions> &extrusions);

const PrintInstance * get_first_instance(
    const std::vector<ExtruderExtrusions> &extrusions,
    const std::vector<InstanceToPrint> &instances_to_print
);
}

#endif // slic3r_GCode_ExtrusionOrder_hpp_

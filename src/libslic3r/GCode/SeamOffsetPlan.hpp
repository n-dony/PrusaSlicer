#ifndef libslic3r_SeamOffsetPlan_hpp_
#define libslic3r_SeamOffsetPlan_hpp_

#include <cstddef>
#include <functional>
#include <optional>
#include <unordered_map>
#include <vector>

#include <boost/variant.hpp>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPerimeters.hpp"
#include "libslic3r/GCode/SeamScarf.hpp"
#include "libslic3r/Point.hpp"

namespace Slic3r {
class PrintObject;
class PrintRegion;
} // namespace Slic3r

namespace Slic3r::Seams::Offset {

// The seam the seam position method chose for an external loop.
struct MethodSeam
{
    boost::variant<Point, Scarf::Scarf> seam;
    Vec2d place;
    bool painted;
    const Perimeters::Perimeter *perimeter;
};

// `layer` is the position in PrintObject::layers(), `sub_pass` the external sub-layer (none: the layer's
// main pass). Both are called from several threads, for different layers.
struct Callbacks
{
    // Asked for every closed external loop of a level. Nothing: the loop has no method seam.
    std::function<std::optional<MethodSeam>(
        std::size_t layer, const Bead &, const PrintRegion &, std::optional<std::size_t> sub_pass
    )>
        method_seam;
    // The seam of a loop which starts at `LoopPoint` instead of at its method seam.
    std::function<boost::variant<Point, Scarf::Scarf>(
        std::size_t layer, const Bead &, const PrintRegion &, const LoopPoint &
    )>
        finalize;
};

using SeamTable = std::unordered_map<const ExtrusionLoop *, boost::variant<Point, Scarf::Scarf>>;

// What the plan could not avoid. A layer counts once in each number; a height is the print_z of the lowest
// such layer.
struct Report
{
    // Two loops of overlapping heights start together.
    std::size_t layers_touching{};
    // A start which the plan moved is on an overhang, or on a painted blocker.
    std::size_t layers_on_overhang{};
    std::size_t layers_on_blocker{};
    // The holes menu put a hole's external at the target of its neighbour in the wall.
    std::size_t layers_hole_choice{};
    double first_touching_z{}, first_overhang_z{}, first_blocker_z{}, first_hole_choice_z{};
};

// True for a loop which has no start of its own, as one which a continuous route prints with its wall.
using Joined = std::function<bool(const ExtrusionLoop *)>;
// The report of a planned object which leaves out the starts of the joined loops. The object must be as it
// was planned.
using ReportWithout = std::function<Report(const Joined &)>;

// The settings of the layer at this position in PrintObject::layers(): a height range can set them. Called from
// several threads.
using SettingsOfLayer = std::function<Settings(std::size_t layer)>;

// The seams of every closed perimeter loop of the object which plan_level() places, external sub-layers included,
// on the layers with the offset on.
// `report` and `report_without`, when given, are overwritten. They do not change the seams.
SeamTable plan_object(
    const PrintObject &print_object,
    const SettingsOfLayer &settings_of,
    const Callbacks &callbacks,
    const std::function<void()> &throw_if_canceled,
    Report *report = nullptr,
    ReportWithout *report_without = nullptr
);

// The beads of the main pass of one layer, followed by the combined beads of the layers above which reach
// into it (on_this_layer = false). `layer_index` is the position in PrintObject::layers().
std::vector<Bead> collect_beads(const PrintObject &print_object, std::size_t layer_index, bool prefer_clockwise);

} // namespace Slic3r::Seams::Offset

#endif // libslic3r_SeamOffsetPlan_hpp_

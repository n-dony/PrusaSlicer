#ifndef libslic3r_SeamOffset_hpp_
#define libslic3r_SeamOffset_hpp_

#include <cstddef>
#include <map>
#include <utility>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r::Seams::Offset {

// The on/off test of the offset: a value not above 0 and a percentage of 100 or more are off. The latter
// is rejected by Print::validate.
inline bool is_enabled(const double value, const bool percent) { return value > 0. && !(percent && value >= 100.); }

// The internal seam offset options of one object.
struct Settings
{
    bool enabled{false};
    // mm, or percent of the loop length when `percent` is set.
    double value{0.};
    bool percent{false};
    InternalSeamOffsetHoles holes{isohAlternate};

    static Settings from_config(const PrintObjectConfig &config); // enabled = is_enabled()
    // The offset in mm on a loop of `loop_length` mm. 0 when off, see is_enabled().
    double length_on(double loop_length) const;
};

// A point on a closed chain of lines, unscaled mm. lines[line_index] holds the point.
struct LoopPoint
{
    std::size_t line_index{};
    Vec2d point{Vec2d::Zero()};
};

// True when the loop is printed against its stored point order.
bool prints_reversed(const ExtrusionLoop &loop, bool prefer_clockwise_movements);

// Projects `reference` on the closed chain `loop` (consecutive lines in stored order, unscaled mm),
// then walks `arc` mm from there in print direction. `flipped` is the result of prints_reversed().
// An arc longer than the loop wraps.
LoopPoint place_on_loop(
    const AABBTreeLines::LinesDistancer<Linef> &loop, const Vec2d &reference, double arc, bool flipped
);

// One perimeter line as the wall sees it at one level (a layer's main pass or one external sub-layer).
struct Bead
{
    // Null: open path, counted in the wall but never placed.
    const ExtrusionLoop *loop{};
    // The line, unscaled mm, in stored order. Not empty.
    AABBTreeLines::LinesDistancer<Linef> lines;

    struct Span
    {
        double width{}, z_low{}, z_high{};
        bool bridge{};
    };
    // One per path.
    std::vector<Span> spans;
    // Index into `spans` for every line.
    std::vector<std::size_t> span_of_line;

    double length{};
    bool external{}, contour_side{}, flipped{};
    std::size_t perimeter_index{}, slice_index{};
    // False: a combined bead stored on an upper layer. Counted, not placed.
    bool on_this_layer{true};
};

// The seam of an external perimeter as the seam position method chose it.
struct ExternalSeam
{
    Vec2d place;
    bool painted{};
};

struct Placement
{
    std::size_t bead{};
    LoopPoint at;
    // True: the loop keeps the method's seam, `at` is its projection on the bead.
    bool keep_method_seam{};
};

struct LevelPlan
{
    std::vector<Placement> placements;
    // "Same" or "opposite" put a hole's external at the same target as its neighbour in the wall.
    bool hole_choice_conflict{false};
    // The two beads of each such conflict: the hole's external and its neighbour.
    std::vector<std::pair<std::size_t, std::size_t>> hole_choice_pairs;
};

// The beads crossed going through the wall from `seam` on the external bead `from`, `from` first.
// Ends on the next external bead (included) or where nothing touches, which is where infill begins.
std::vector<std::size_t> walk_wall(
    const std::vector<Bead> &beads, std::size_t from, const Vec2d &seam, double z_low, double z_high
);

// Where every closed bead of this layer starts. `externals` maps bead index to the method's seam.
// An internal with no external of its slice and side gets no placement.
LevelPlan plan_level(
    const std::vector<Bead> &beads,
    const std::map<std::size_t, ExternalSeam> &externals,
    double z_low,
    double z_high,
    const Settings &settings
);

} // namespace Slic3r::Seams::Offset

#endif // libslic3r_SeamOffset_hpp_

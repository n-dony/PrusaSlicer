#ifndef libslic3r_SeamOffset_hpp_
#define libslic3r_SeamOffset_hpp_

#include <cstddef>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r::Seams::Offset {

// The on/off test of the offset. Per-object overrides are not range-checked: a value not above 0 and a
// percentage of 100 or more are off.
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

} // namespace Slic3r::Seams::Offset

#endif // libslic3r_SeamOffset_hpp_

#include "libslic3r/GCode/SeamOffset.hpp"

#include <cassert>
#include <cmath>
#include <tuple>

#include "libslic3r/GCode/SeamPlacer.hpp"

namespace Slic3r::Seams::Offset {

Settings Settings::from_config(const PrintObjectConfig &config)
{
    Settings settings;
    settings.value = config.internal_seam_offset.value;
    settings.percent = config.internal_seam_offset.percent;
    settings.holes = config.internal_seam_offset_holes.value;
    // Per-object overrides are not range-checked: a negative value means off.
    settings.enabled = settings.value > 0.;
    return settings;
}

double Settings::length_on(const double loop_length) const
{
    if (!(value > 0.))
        return 0.;
    // A percentage of 100 or more (possible in a per-object override) is reduced by whole turns,
    // which leaves the seam where the walk along the loop would put it anyway.
    return percent ? loop_length * std::fmod(value, 100.) / 100. : value;
}

bool prints_reversed(const ExtrusionLoop &loop, const bool prefer_clockwise_movements)
{
    // Same rule as in GCode::ExtrusionOrder.
    const bool is_hole{loop.is_clockwise()};
    return prefer_clockwise_movements ? !is_hole : is_hole;
}

LoopPoint place_on_loop(
    const AABBTreeLines::LinesDistancer<Linef> &loop, const Vec2d &reference, const double arc, const bool flipped
)
{
    assert(!loop.get_lines().empty());
    const auto [distance, line_index, projected]{loop.distance_from_lines_extra<false>(reference)};
    const auto [index, point]{
        point_at_arc_length(loop.get_lines(), line_index, projected, flipped ? -arc : arc)};
    return {index, point};
}

} // namespace Slic3r::Seams::Offset

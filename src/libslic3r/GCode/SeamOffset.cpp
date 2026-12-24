#include "libslic3r/GCode/SeamOffset.hpp"

#include <cassert>
#include <tuple>

#include "libslic3r/GCode/SeamPlacer.hpp"

namespace Slic3r::Seams::Offset {

Settings Settings::from_config(const PrintObjectConfig &config)
{
    Settings settings;
    settings.value = config.internal_seam_offset.value;
    settings.percent = config.internal_seam_offset.percent;
    settings.holes = config.internal_seam_offset_holes.value;
    settings.enabled = is_enabled(settings.value, settings.percent);
    return settings;
}

double Settings::length_on(const double loop_length) const
{
    if (!is_enabled(value, percent))
        return 0.;
    return percent ? loop_length * value / 100. : value;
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

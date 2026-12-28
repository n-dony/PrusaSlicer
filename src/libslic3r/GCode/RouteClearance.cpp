#include "RouteClearance.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"

namespace Slic3r::GCode::Routes {

namespace {

double cross(const Vec2d &a, const Vec2d &b)
{
    return a.x() * b.y() - a.y() * b.x();
}

// Shortest distance between two segments in the plane.
double segment_distance(const Vec2d &a, const Vec2d &b, const Vec2d &c, const Vec2d &d)
{
    // They cross each other.
    if (cross(b - a, c - a) * cross(b - a, d - a) < 0. && cross(d - c, a - c) * cross(d - c, b - c) < 0.)
        return 0.;
    // Otherwise an end of one of them is nearest.
    const Linef first{a, b};
    const Linef second{c, d};
    return std::sqrt(std::min({
        line_alg::distance_to_squared(first, c), line_alg::distance_to_squared(first, d),
        line_alg::distance_to_squared(second, a), line_alg::distance_to_squared(second, b)
    }));
}

} // namespace

std::vector<LoweredSegment> lowered_segments(const GCode::SmoothPath &path, const double print_z)
{
    std::vector<LoweredSegment> result;
    for (const GCode::SmoothPathElement &element : path)
        for (std::size_t i = 1; i < element.path.size(); ++i) {
            const Geometry::ArcWelder::Segment &from{element.path[i - 1]};
            const Geometry::ArcWelder::Segment &to{element.path[i]};
            const float lowest{std::min(from.height_fraction, to.height_fraction)};
            if (lowest < 1.f)
                result.push_back({unscaled(from.point), unscaled(to.point),
                    print_z + (lowest - 1.) * element.path_attributes.height});
        }
    return result;
}

double clearance(const double nozzle_flat_diameter, const double bead_width, const double margin)
{
    return nozzle_flat_diameter / 2. + bead_width / 2. + margin;
}

bool stays_clear(
    const std::vector<LoweredSegment> &lowered,
    const std::vector<FinishedLine> &finished,
    const double nozzle_flat_diameter,
    const double margin
)
{
    return too_close(lowered, finished, nozzle_flat_diameter, margin).materials == 0;
}

TooClose too_close(
    const std::vector<LoweredSegment> &lowered,
    const std::vector<FinishedLine> &finished,
    const double nozzle_flat_diameter,
    const double margin
)
{
    if (lowered.empty() || finished.empty())
        return {};

    // Only what stands higher than the lowest nozzle and near the route can be in its way.
    BoundingBoxf box;
    double nozzle_z{lowered.front().nozzle_z};
    for (const LoweredSegment &segment : lowered) {
        box.merge(segment.from);
        box.merge(segment.to);
        nozzle_z = std::min(nozzle_z, segment.nozzle_z);
    }
    double reach{0.};
    std::vector<const FinishedLine *> near;
    std::vector<Linef> lines;
    for (const FinishedLine &line : finished) {
        if (line.top_z <= nozzle_z + EPSILON)
            continue;
        const double needed{clearance(nozzle_flat_diameter, line.width, margin)};
        if (std::min(line.from.x(), line.to.x()) > box.max.x() + needed ||
            std::max(line.from.x(), line.to.x()) < box.min.x() - needed ||
            std::min(line.from.y(), line.to.y()) > box.max.y() + needed ||
            std::max(line.from.y(), line.to.y()) < box.min.y() - needed)
            continue;
        reach = std::max(reach, needed);
        near.push_back(&line);
        lines.emplace_back(line.from, line.to);
    }
    if (near.empty())
        return {};

    TooClose result;
    const AABBTreeLines::LinesDistancer<Linef> distancer{std::move(lines)};
    for (const LoweredSegment &segment : lowered) {
        // Every line within reach of the segment is within this radius of its middle.
        const Vec2d middle{(segment.from + segment.to) / 2.};
        const double radius{(segment.to - segment.from).norm() / 2. + reach};
        for (const std::size_t i : distancer.all_lines_in_radius(middle, radius)) {
            const FinishedLine &line{*near[i]};
            if (line.top_z <= segment.nozzle_z + EPSILON)
                continue;
            const double distance{segment_distance(segment.from, segment.to, line.from, line.to)};
            if (distance < clearance(nozzle_flat_diameter, line.width, margin))
                result.add({materials_of(line.material), distance - nozzle_flat_diameter / 2. - line.width / 2.,
                    line.top_z - segment.nozzle_z});
        }
    }
    return result;
}

} // namespace Slic3r::GCode::Routes

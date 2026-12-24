#include "libslic3r/GCode/SeamOffset.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <tuple>

#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::Seams::Offset {

namespace {

// Both in mean widths of the two beads. Touching centre lines measure 0.8 to 1.2, the nearest
// pair which does not touch 1.42.
constexpr double walk_search{3.};
constexpr double walk_touch{1.35};
// Closer than this a line lies along another one, not beside it. Combining moves an arc by its maximum
// shift, 0.2 by default.
constexpr double walk_along{.5};

const Bead::Span &span_at(const Bead &bead, const std::size_t line_index)
{
    return bead.spans[bead.span_of_line[line_index]];
}

bool overlaps(const Bead::Span &span, const double z_low, const double z_high)
{
    return span.z_low < z_high - EPSILON && span.z_high > z_low + EPSILON;
}

Eigen::AlignedBox2d box_of(const Bead &bead)
{
    Eigen::AlignedBox2d box;
    for (const Linef &line : bead.lines.get_lines())
        box.extend(line.a).extend(line.b);
    return box;
}

// Smallest distance between two lines which do not cross: it is reached at a vertex of one of them.
double distance_between(const Bead &first, const Bead &second)
{
    double distance{std::numeric_limits<double>::max()};
    for (const Linef &line : first.lines.get_lines())
        distance = std::min(distance, second.lines.distance_from_lines<false>(line.a));
    for (const Linef &line : second.lines.get_lines())
        distance = std::min(distance, first.lines.distance_from_lines<false>(line.a));
    return distance;
}

struct PlacedExternal
{
    std::size_t bead;
    Vec2d place;
    Eigen::AlignedBox2d box;
};

// The placed external in the slice and on the side of `bead` closest to it, or null.
const PlacedExternal *closest_external(
    const std::vector<Bead> &beads, const std::vector<PlacedExternal> &externals, const Bead &bead
)
{
    const Eigen::AlignedBox2d box{box_of(bead)};
    const PlacedExternal *closest{nullptr};
    double closest_distance{std::numeric_limits<double>::max()};
    for (const PlacedExternal &external : externals) {
        const Bead &candidate{beads[external.bead]};
        if (candidate.slice_index != bead.slice_index || candidate.contour_side != bead.contour_side)
            continue;
        // The boxes are never farther apart than the lines.
        if (box.exteriorDistance(external.box) >= closest_distance)
            continue;
        const double distance{distance_between(bead, candidate)};
        if (distance < closest_distance) {
            closest = &external;
            closest_distance = distance;
        }
    }
    return closest;
}

} // namespace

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

std::vector<std::size_t> walk_wall(
    const std::vector<Bead> &beads, const std::size_t from, const Vec2d &seam, const double z_low, const double z_high
)
{
    struct Candidate
    {
        double distance;
        std::size_t bead;
        Vec2d point;
        double width;
    };

    std::vector<std::size_t> walk{from};
    std::vector<bool> visited(beads.size(), false);
    visited[from] = true;

    const auto [start_distance, start_line, start]{beads[from].lines.distance_from_lines_extra<false>(seam)};
    std::size_t current{from};
    Vec2d position{start};
    double width{span_at(beads[from], start_line).width};

    std::vector<Candidate> candidates;
    while (true) {
        candidates.clear();
        for (std::size_t i{0}; i < beads.size(); ++i) {
            if (visited[i] || beads[i].slice_index != beads[from].slice_index)
                continue;
            const auto [distance, line, point]{beads[i].lines.distance_from_lines_extra<false>(position)};
            const Bead::Span &span{span_at(beads[i], line)};
            if (distance <= walk_search * (width + span.width) / 2. && overlaps(span, z_low, z_high))
                candidates.push_back({distance, i, point, span.width});
        }
        std::sort(candidates.begin(), candidates.end(), [](const Candidate &a, const Candidate &b) {
            return std::tie(a.distance, a.bead) < std::tie(b.distance, b.bead);
        });

        // Touching is measured back to the current bead: at a sharp corner the way in is longer
        // than the beads are apart, the way back is not. What lies along the current bead is the same
        // wall line, as a combined arc and the rest of this layer's: the line counts once.
        auto next{candidates.end()};
        for (auto candidate{candidates.begin()}; candidate != candidates.end(); ++candidate) {
            const double mean{(width + candidate->width) / 2.};
            const double back{beads[current].lines.distance_from_lines<false>(candidate->point)};
            if (back < walk_along * mean)
                visited[candidate->bead] = true;
            else if (next == candidates.end() && back <= walk_touch * mean)
                next = candidate;
        }
        if (next == candidates.end())
            return walk;

        walk.push_back(next->bead);
        visited[next->bead] = true;
        if (beads[next->bead].external)
            return walk;
        current = next->bead;
        position = next->point;
        width = next->width;
    }
}

LevelPlan plan_level(
    const std::vector<Bead> &beads,
    const std::map<std::size_t, ExternalSeam> &externals,
    const double z_low,
    const double z_high,
    const Settings &settings
)
{
    LevelPlan plan;
    std::vector<bool> planned(beads.size(), false);
    std::vector<PlacedExternal> placed_externals;

    // Starts `bead` at `arc` mm from `reference`. Open and upper beads are only counted.
    const auto place = [&](const std::size_t bead, const Vec2d &reference, const double arc, const bool keep) {
        planned[bead] = true;
        if (beads[bead].loop == nullptr || !beads[bead].on_this_layer)
            return;
        const LoopPoint at{place_on_loop(beads[bead].lines, reference, arc, beads[bead].flipped)};
        if (beads[bead].external)
            placed_externals.push_back({bead, at.point, box_of(beads[bead])});
        plan.placements.push_back({bead, at, keep});
    };
    // Neighbours in the wall differ: even positions at the reference, odd ones at the offset.
    const auto alternating_arc = [&](const std::size_t position, const Bead &bead) {
        return position % 2 == 1 ? settings.length_on(bead.length) : 0.;
    };

    for (const auto &[index, seam] : externals) {
        assert(beads[index].external);
        if (beads[index].contour_side)
            place(index, seam.place, 0., true);
    }

    // Through the wall from every contour external, counted from its seam.
    for (const auto &[index, seam] : externals) {
        if (!beads[index].contour_side)
            continue;
        const std::vector<std::size_t> walk{walk_wall(beads, index, seam.place, z_low, z_high)};
        for (std::size_t k{1}; k < walk.size(); ++k) {
            const Bead &bead{beads[walk[k]]};
            if (planned[walk[k]])
                continue;
            if (!bead.external) {
                place(walk[k], seam.place, alternating_arc(k, bead), false);
                continue;
            }

            // A thin wall: the walk reached the hole. A painted seam stays.
            const auto method{externals.find(walk[k])};
            if (bead.contour_side || (method != externals.end() && method->second.painted))
                continue;
            double arc{alternating_arc(k, bead)};
            if (settings.holes == isohSame)
                arc = 0.;
            else if (settings.holes == isohOpposite)
                arc = bead.length / 2.;
            place(walk[k], seam.place, arc, false);

            const Bead &neighbour{beads[walk[k - 1]]};
            if (settings.holes != isohAlternate && neighbour.loop != nullptr) {
                // Both targets in turns of their own loop.
                const double difference{
                    arc / bead.length - alternating_arc(k - 1, neighbour) / neighbour.length
                };
                if (std::abs(std::remainder(difference, 1.)) < EPSILON) {
                    plan.hole_choice_conflict = true;
                    plan.hole_choice_pairs.emplace_back(walk[k], walk[k - 1]);
                }
            }
        }
    }

    // Hole externals behind infill or painted.
    for (const auto &[index, seam] : externals)
        if (!planned[index])
            place(index, seam.place, 0., true);

    // Internals no walk reached: from their own external, by their distance to it in perimeters.
    for (std::size_t i{0}; i < beads.size(); ++i) {
        const Bead &bead{beads[i]};
        if (planned[i] || bead.external || bead.loop == nullptr || !bead.on_this_layer)
            continue;
        if (const PlacedExternal *external{closest_external(beads, placed_externals, bead)})
            place(i, external->place, alternating_arc(bead.perimeter_index, bead), false);
    }

    return plan;
}

} // namespace Slic3r::Seams::Offset

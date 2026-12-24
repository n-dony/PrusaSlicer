#include "libslic3r/GCode/SeamNearestHold.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/GCode/SeamAligned.hpp"
#include "libslic3r/GCode/SeamGeometry.hpp"
#include "libslic3r/Geometry.hpp"

namespace Slic3r::Seams::NearestHold {
namespace {

using Perimeters::Perimeter;
using Perimeters::PointType;

// The turn at a vertex is measured between points at least this far from it (mm), so that coincident
// points do not hide it. A seam this close to a vertex sits on it.
constexpr double corner_arm{0.01};
// A vertex turning less than this is on an edge or a smooth curve, not a sharp corner.
const double min_corner_turn{Slic3r::Geometry::deg2rad(10.0)};

// Gives each seam below to the outline of the same kind closest to it, at most max_distance away, so
// that two walls never follow one seam. An outline that gets several takes the closest one; an outline
// that gets none has a null entry.
std::vector<const SeamPerimeterChoice *> find_predecessors(
    const std::vector<SeamPerimeterChoice> &below,
    const std::vector<Perimeters::BoundedPerimeter> &layer,
    const double max_distance
) {
    std::vector<BoundingBoxf> boxes;
    boxes.reserve(layer.size());
    for (const Perimeters::BoundedPerimeter &bounded_perimeter : layer) {
        boxes.emplace_back(bounded_perimeter.perimeter.positions);
    }

    std::vector<const SeamPerimeterChoice *> result(layer.size(), nullptr);
    std::vector<double> result_distances(layer.size(), std::numeric_limits<double>::infinity());

    for (const SeamPerimeterChoice &seam : below) {
        // A perimeter without points has no seam, only a default choice at the origin.
        if (seam.perimeter.positions.empty()) {
            continue;
        }
        const Vec2d &position{seam.choice.position};
        std::optional<std::size_t> claimant;
        double min_distance{std::numeric_limits<double>::infinity()};
        for (std::size_t i{0}; i < layer.size(); ++i) {
            const Perimeter &perimeter{layer[i].perimeter};
            if (perimeter.is_degenerate || perimeter.is_hole != seam.perimeter.is_hole) {
                continue;
            }
            // The outline is no closer than its box: skips the projection on far outlines.
            const double box_distance{
                (boxes[i].min - position).cwiseMax(position - boxes[i].max).cwiseMax(0.0).norm()};
            if (box_distance > std::min(min_distance, max_distance) + EPSILON) {
                continue;
            }
            const double distance{
                (Perimeters::project_point_to_perimeter(position, perimeter).position - position).norm()};
            if (distance <= max_distance && distance < min_distance) {
                claimant = i;
                min_distance = distance;
            }
        }
        if (claimant && min_distance <= result_distances[*claimant]) {
            result[*claimant] = &seam;
            result_distances[*claimant] = min_distance;
        }
    }
    return result;
}

// The signed turn of the outline at each vertex.
std::vector<double> get_turns(const Perimeter &perimeter) {
    return Geometry::get_vertex_angles(perimeter.positions, corner_arm);
}

// The turn of the sharp corner the seam sits on, if it sits on one.
std::optional<double> corner_turn(const SeamPerimeterChoice &seam) {
    if (seam.perimeter.is_degenerate) {
        return std::nullopt;
    }
    for (const std::size_t index : {seam.choice.previous_index, seam.choice.next_index}) {
        if ((seam.perimeter.positions[index] - seam.choice.position).norm() < corner_arm) {
            const double turn{get_turns(seam.perimeter)[index]};
            if (std::abs(turn) > min_corner_turn) {
                return turn;
            }
            break;
        }
    }
    return std::nullopt;
}

// The unblocked sharp corner turning the same way as `turn`, at most max_detour from `projected`,
// closest to `predecessor`.
std::optional<SeamChoice> find_corner(
    const Perimeter &perimeter,
    const Vec2d &predecessor,
    const Vec2d &projected,
    const double turn,
    const double max_detour
) {
    const std::vector<double> turns{get_turns(perimeter)};
    std::optional<SeamChoice> result;
    double min_distance{std::numeric_limits<double>::infinity()};
    for (std::size_t i{0}; i < perimeter.positions.size(); ++i) {
        const Vec2d &position{perimeter.positions[i]};
        if (std::abs(turns[i]) <= min_corner_turn || (turns[i] > 0) != (turn > 0) ||
            perimeter.point_types[i] == PointType::blocker || (position - projected).norm() > max_detour) {
            continue;
        }
        const double distance{(position - predecessor).norm()};
        if (distance < min_distance) {
            result = SeamChoice{i, i, position};
            min_distance = distance;
        }
    }
    return result;
}

SeamChoice follow(const Perimeter &perimeter, const SeamPerimeterChoice &below, const double max_detour) {
    const Vec2d &predecessor{below.choice.position};
    if (Perimeters::extract_points(perimeter, PointType::enforcer).empty()) {
        // Plain projection: unlike the categorized search, an overhang does not move it.
        const SeamChoice projected{Perimeters::project_point_to_perimeter(predecessor, perimeter)};
        // A seam on a corner belongs to the corner: it moves with it when the outline grows or shrinks.
        if (const std::optional<double> turn{corner_turn(below)}) {
            if (const std::optional<SeamChoice> corner{
                    find_corner(perimeter, predecessor, projected.position, *turn, max_detour)}) {
                return *corner;
            }
        }
        if (perimeter.point_types[projected.previous_index] != PointType::blocker &&
            perimeter.point_types[projected.next_index] != PointType::blocker) {
            return projected;
        }
    }
    return choose_seam_point(perimeter, Aligned::Impl::Nearest{predecessor, max_detour});
}

SeamChoice seed(const Perimeter &perimeter, const double max_detour) {
    const Vec2d front_left{BoundingBoxf{perimeter.positions}.min};
    if (const std::optional<SeamChoice> corner{
            maybe_choose_seam_point(perimeter, NearestCorner{front_left})}) {
        return *corner;
    }
    return choose_seam_point(perimeter, Aligned::Impl::Nearest{front_left, max_detour});
}

} // namespace

std::vector<std::vector<SeamPerimeterChoice>> get_object_seams(
    std::vector<std::vector<Perimeters::BoundedPerimeter>> &&perimeters,
    const double max_distance,
    const double max_detour
) {
    std::vector<std::vector<SeamPerimeterChoice>> result;
    result.reserve(perimeters.size());

    const std::vector<SeamPerimeterChoice> no_seams;

    for (std::vector<Perimeters::BoundedPerimeter> &layer : perimeters) {
        std::vector<SeamPerimeterChoice> seams;
        seams.reserve(layer.size());
        const std::vector<SeamPerimeterChoice> &below{result.empty() ? no_seams : result.back()};
        // Before the loop: it moves the perimeters out of the layer.
        const std::vector<const SeamPerimeterChoice *> predecessors{
            find_predecessors(below, layer, max_distance)};

        for (std::size_t i{0}; i < layer.size(); ++i) {
            Perimeter &perimeter{layer[i].perimeter};
            SeamChoice choice;
            if (perimeter.is_degenerate) {
                choice = choose_degenerate_seam_point(perimeter).value_or(SeamChoice{});
            } else if (predecessors[i] != nullptr) {
                choice = follow(perimeter, *predecessors[i], max_detour);
            } else {
                choice = seed(perimeter, max_detour);
            }
            seams.emplace_back(choice, std::move(perimeter));
        }
        result.push_back(std::move(seams));
    }

    return result;
}

} // namespace Slic3r::Seams::NearestHold

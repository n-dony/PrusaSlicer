#include "libslic3r/GCode/SeamNearestHold.hpp"

#include <optional>
#include <utility>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/GCode/SeamAligned.hpp"

namespace Slic3r::Seams::NearestHold {
namespace {

using Perimeters::Perimeter;
using Perimeters::PointType;

// The seam of the layer below, on a perimeter of the same kind, closest to this outline.
std::optional<Vec2d> find_predecessor(
    const std::vector<SeamPerimeterChoice> &below, const Perimeter &perimeter, const double max_distance
) {
    std::optional<Vec2d> result;
    double min_distance{max_distance};
    for (const SeamPerimeterChoice &seam : below) {
        // A perimeter without points has no seam, only a default choice at the origin.
        if (seam.perimeter.positions.empty() || seam.perimeter.is_hole != perimeter.is_hole) {
            continue;
        }
        const Vec2d &position{seam.choice.position};
        const double distance{
            (Perimeters::project_point_to_perimeter(position, perimeter).position - position).norm()};
        if (distance <= min_distance) {
            result = position;
            min_distance = distance;
        }
    }
    return result;
}

SeamChoice follow(const Perimeter &perimeter, const Vec2d &predecessor, const double max_detour) {
    if (Perimeters::extract_points(perimeter, PointType::enforcer).empty()) {
        // Plain projection: unlike the categorized search, an overhang does not move it.
        const SeamChoice projected{Perimeters::project_point_to_perimeter(predecessor, perimeter)};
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

        for (Perimeters::BoundedPerimeter &bounded_perimeter : layer) {
            Perimeter &perimeter{bounded_perimeter.perimeter};
            SeamChoice choice;
            if (perimeter.is_degenerate) {
                choice = choose_degenerate_seam_point(perimeter).value_or(SeamChoice{});
            } else if (const std::optional<Vec2d> predecessor{
                           find_predecessor(below, perimeter, max_distance)}) {
                choice = follow(perimeter, *predecessor, max_detour);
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

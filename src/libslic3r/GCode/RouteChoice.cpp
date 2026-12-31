#include "RouteChoice.hpp"

#include <algorithm>
#include <limits>

#include "libslic3r/Arachne3D/Selection.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::GCode::Routes {

namespace {

std::vector<const LayerRegion *> regions_with_slices(const Layer &layer)
{
    std::vector<const LayerRegion *> result;
    for (const LayerRegion *region : layer.regions())
        if (!region->slices().empty())
            result.push_back(region);
    return result;
}

// The external lines of an island, closed or open. An overhang has no external role, but its index.
std::vector<const ExtrusionEntity *> external_lines(const ExtrusionEntityCollection &island)
{
    std::vector<const ExtrusionEntity *> result;
    for (const ExtrusionEntity *line : island.entities) {
        const std::vector<const ExtrusionPath *> paths{paths_of(*line)};
        if (std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath *path) {
                return path->role().is_external() || path->attributes().perimeter_index == std::uint16_t{0};
            }))
            result.push_back(line);
    }
    return result;
}

// The length of the lines inside the slices of the region, mm.
double length_in(const LayerRegion &region, const std::vector<const ExtrusionEntity *> &lines)
{
    const Polygons slices{to_polygons(region.slices().surfaces)};
    double length{0.};
    for (const ExtrusionEntity *line : lines)
        for (const ExtrusionPath *path : paths_of(*line))
            for (const Polyline &piece : intersection_pl(path->polyline, slices))
                length += unscaled(piece.length());
    return length;
}

} // namespace

WallChoice choice_from(const PrintRegionConfig &config)
{
    // 0 means that there is no limit.
    const auto limit = [](const double value) {
        return value == 0. ? std::numeric_limits<double>::infinity() : value;
    };
    // In the order of Tuning's members.
    const Tuning tuning{
        config.continuous_route_joint_lag.value,
        config.continuous_route_joint_lag_inner.value,
        config.continuous_route_joint_lag_hole.value,
        config.continuous_route_fade_lag.value,
        config.continuous_route_joint_extra_flow.value / 100.,
        config.continuous_route_last_step_lag.value,
        config.continuous_route_last_step_bead_lag.value,
        config.continuous_route_last_step_extra_flow.value / 100.,
        config.continuous_route_last_step_behind_extra_flow.value / 100.,
        config.continuous_route_face_end_flow.value / 100.,
        config.continuous_route_face_end_outside.value,
        config.continuous_route_face_end_retreat.value,
        config.continuous_route_thread_flow.value / 100.,
        config.continuous_route_ramp_step.value,
        config.continuous_route_link_step.value,
        config.continuous_route_flat_after_ramp.value,
        config.continuous_route_late_step.value,
        config.continuous_route_max_overhang_length.value,
        config.continuous_route_join_reach.value,
        config.continuous_route_join_min_gain.value,
        config.continuous_route_seam_below_reach.value,
        config.continuous_route_crossing_extra_flow.value / 100.,
        config.continuous_route_crossing_fade_lag.value,
        config.continuous_route_crossing_back_lag.value,
        config.continuous_route_crossing_descent.value,
        config.continuous_route_inside_aside.value,
        config.continuous_route_inside_aside_length.value,
        config.continuous_route_inside_wall_move.value,
    };
    WallChoice result{
        config.continuous_route.value,
        config.continuous_route_protection.value,
        config.continuous_route_link_length.value,
        config.continuous_route_overlap.value,
        config.continuous_route_ramp_length.value,
        config.continuous_route_crossing_taper.value,
        config.continuous_route_steepness.value,
        {limit(config.continuous_route_max_seam_move.value), limit(config.continuous_route_max_step_move.value)},
        config.continuous_route_max_overhang.value,
        config.continuous_route_join_at_infill.value,
        config.continuous_route_seam_without_infill.value,
        config.continuous_route_thin_wall_order.value,
        config.continuous_route_min_joint_flow.value,
        false,
        false,
        config.hole_walls_order.value,
        tuning,
        route_tuning_outside_limits(config) != nullptr,
    };
    result.inside_possible = result.route == ContinuousRoute::HalfHeight &&
        result.thin_wall_order == RouteThinWallOrder::Crossing && config.arachne_3d_in_range.value &&
        config.arachne_3d_join_layers.value;
    result.inside_climb = result.inside_possible && result.seam_without_infill == RouteSeamWithoutInfill::LayerEnd;
    return result;
}

bool chains(const PrintObject &object, const WallChoice &choice)
{
    return choice.inside_climb && Arachne3D::selected(object.config());
}

bool could_chain(const PrintObject &object, const WallChoice &choice)
{
    return choice.inside_possible && Arachne3D::selected(object.config());
}

bool any_chain(const PrintObject &object)
{
    const auto regions{object.all_regions()};
    return std::any_of(regions.begin(), regions.end(),
        [&object](const PrintRegion &region) { return chains(object, choice_from(region.config())); });
}

bool any_route(const PrintObject &object)
{
    const auto regions{object.all_regions()};
    return std::any_of(regions.begin(), regions.end(), [](const PrintRegion &region) {
        return region.config().continuous_route.value != ContinuousRoute::Off;
    });
}

bool any_half_height(const PrintObject &object)
{
    const auto regions{object.all_regions()};
    return std::any_of(regions.begin(), regions.end(),
        [](const PrintRegion &region) { return prints_half_heights(region.config().continuous_route.value); });
}

bool any_join(const PrintObject &object)
{
    const auto regions{object.all_regions()};
    return std::any_of(regions.begin(), regions.end(),
        [](const PrintRegion &region) { return region.config().continuous_route_join_at_infill.value; });
}

bool holds_seam(const WallChoice &choice)
{
    return prints_half_heights(choice.route) && choice.join_at_infill &&
        choice.seam_without_infill == RouteSeamWithoutInfill::LayerBelow;
}

bool any_held_seam(const PrintObject &object)
{
    const auto regions{object.all_regions()};
    return std::any_of(regions.begin(), regions.end(),
        [](const PrintRegion &region) { return holds_seam(choice_from(region.config())); });
}

const PrintRegion &deciding_region(
    const Layer &layer, const LayerRegion &holder, const std::vector<const ExtrusionEntity *> &lines
)
{
    const std::vector<const LayerRegion *> regions{regions_with_slices(layer)};
    if (regions.size() < 2 || lines.empty())
        return holder.region();
    // Nearly always all regions have equal values: nothing is measured then.
    const PrintRegionConfig &first{regions.front()->region().config()};
    if (std::all_of(std::next(regions.begin()), regions.end(), [&first](const LayerRegion *region) {
            const PrintRegionConfig &config{region->region().config()};
            return choice_from(config) == choice_from(first) &&
                config.continuous_route_small_loops.value == first.continuous_route_small_loops.value;
        }))
        return holder.region();

    std::vector<double> lengths;
    for (const LayerRegion *region : regions)
        lengths.push_back(length_in(*region, lines));
    const double longest{*std::max_element(lengths.begin(), lengths.end())};
    if (longest > 0.)
        for (std::size_t i = regions.size(); i-- > 0;)
            if (lengths[i] > longest - RegionLengthTie)
                return regions[i]->region();
    return holder.region();
}

WallChoice choice_of(const Layer &layer, const LayerRegion &holder, const ExtrusionEntityCollection &island)
{
    return choice_from(deciding_region(layer, holder, external_lines(island)).config());
}

std::optional<WallChoice> smaller_part_choice(
    const Layer &layer, const ExtrusionEntityCollection &island, const WallChoice &chosen
)
{
    const std::vector<const LayerRegion *> regions{regions_with_slices(layer)};
    const auto differs = [&chosen](WallChoice other) {
        // The hole walls are decided set by set (GCode/HoleWalls), not for the whole wall.
        other.hole_walls = chosen.hole_walls;
        return other != chosen && (other.route != ContinuousRoute::Off || chosen.route != ContinuousRoute::Off);
    };
    // Nothing is measured where no region differs, which is nearly always.
    if (std::none_of(regions.begin(), regions.end(), [&differs](const LayerRegion *region) {
            return differs(choice_from(region->region().config()));
        }))
        return std::nullopt;

    const std::vector<const ExtrusionEntity *> lines{external_lines(island)};
    std::optional<WallChoice> result;
    double most{RegionLengthTie};
    for (const LayerRegion *region : regions) {
        const WallChoice other{choice_from(region->region().config())};
        if (!differs(other))
            continue;
        if (const double length{length_in(*region, lines)}; length > most) {
            most = length;
            result = other;
        }
    }
    return result;
}

RouteSmallLoops small_loops_of(const Layer &layer, const LayerRegion &holder, const ExtrusionEntity &line)
{
    return deciding_region(layer, holder, {&line}).config().continuous_route_small_loops.value;
}

} // namespace Slic3r::GCode::Routes

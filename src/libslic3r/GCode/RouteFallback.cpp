#include "RouteFallback.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/Feature/FullSpectrum/VirtualExtruder.hpp"
#include "libslic3r/GCode/ExtrusionProcessor.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/I18N.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/format.hpp"

namespace Slic3r {
// Of GCode.cpp, which declares it in no header: the volumetric limits on a speed.
double cap_speed(double speed, const FullPrintConfig &config, int extruder_id, const ExtrusionAttributes &path_attr);
} // namespace Slic3r

namespace Slic3r::GCode::Routes {

namespace {

// mm: a bead this little further out than a supported one counts as supported. The centre line of an
// external on a vertical wall lies on the limit, and a slice of a mesh in single precision is not known
// much better than this. A real lean outwards, above 0.3 degrees at 0.2 mm layers, is more.
constexpr double OverhangNoise{0.001};
// mm: step of the test whether a line lies on the layer below.
constexpr double SupportSampleStep{0.2};

// The longest stretch of consecutive marked pieces of a closed line, each a length in mm and its mark.
double longest_marked_stretch(const std::vector<std::pair<double, bool>> &pieces)
{
    const auto unmarked{std::find_if(pieces.begin(), pieces.end(),
        [](const std::pair<double, bool> &piece) { return !piece.second; })};
    // Start behind an unmarked piece: no stretch goes on past the end then.
    const std::size_t start{unmarked == pieces.end() ? 0 : std::size_t(unmarked - pieces.begin())};
    double longest{0.}, stretch{0.};
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        const auto &[length, marked]{pieces[(start + i) % pieces.size()]};
        stretch = marked ? stretch + length : 0.;
        longest = std::max(longest, stretch);
    }
    return longest;
}

// Fuzzy skin on a region, a painted one or that of a modifier included. Perimeters of several regions
// can be made together and are then stored in one of them, so the lines are compared with the slices.
bool has_fuzzy_skin(const std::vector<const ExtrusionLoop *> &externals, const Layer &layer)
{
    for (const LayerRegion *layer_region : layer.regions()) {
        if (layer_region->region().config().fuzzy_skin.value == FuzzySkinType::None)
            continue;
        const Polygons slices{to_polygons(layer_region->slices().surfaces)};
        for (const ExtrusionLoop *loop : externals)
            if (!slices.empty() && !intersection_pl(loop->as_polyline(), slices).empty())
                return true;
    }
    return false;
}


// The lines of a wall with a visible face: the reference external and, in a thin wall, the hole's.
std::vector<const ExtrusionLoop *> externals_of(const Wall &wall)
{
    std::vector<const ExtrusionLoop *> externals{wall.loops.back()};
    if (wall.two_externals)
        externals.push_back(wall.loops.front());
    return externals;
}

// The lines of a wall without a visible face.
std::vector<const ExtrusionLoop *> internals_of(const Wall &wall)
{
    return {wall.loops.begin() + (wall.two_externals ? 1 : 0), wall.loops.end() - 1};
}

// The extruders which may print the perimeters of the regions with a Half height, 0-based.
std::vector<unsigned int> half_height_extruders(const Print &print, const PrintObject &object)
{
    // A tool change of the custom G-code gives a layer another one.
    const std::vector<CustomGCode::Item> &custom{print.model().custom_gcode_per_print_z().gcodes};
    const bool switches{std::any_of(custom.begin(), custom.end(),
        [](const CustomGCode::Item &item) { return item.type == CustomGCode::ToolChange; })};
    std::vector<unsigned int> extruders;
    for (const PrintRegion &region : object.all_regions()) {
        if (!prints_half_heights(choice_from(region.config()).route))
            continue;
        if (switches)
            return print.extruders();
        PrintRegionConfig of_perimeters{region.config()};
        of_perimeters.fill_density.value = 0.;
        of_perimeters.top_solid_layers.value = 0;
        of_perimeters.bottom_solid_layers.value = 0;
        PrintRegion::collect_object_printing_extruders(
            print.config(), of_perimeters, print.has_brim(), extruders, print.virtual_extruders());
    }
    return extruders;
}

// The limits of the values, which validate() in PrintConfig.cpp holds too but does not see on an object, a
// height range, a part or a modifier.
bool ramp_is_bad(const WallChoice &choice)
{
    return prints_half_heights(choice.route) && !(choice.ramp >= MinRampLength); // only they have a ramp
}
bool link_is_bad(const WallChoice &choice) { return !(choice.link >= 1.); }
bool percent_is_bad(const double value) { return !(value >= 0. && value <= 100.); }
bool steepness_is_bad(const WallChoice &choice)
{
    return !(choice.steepness >= MinSigmoidSteepness && choice.steepness <= MaxSigmoidSteepness);
}
bool move_limit_is_bad(const double value) { return !(value > 0.); } // choice_from() has made infinity of 0
bool max_overhang_is_bad(const double value) { return !(value >= MinMaxOverhangPercent && value <= 100.); }

} // namespace

std::string route_error(const Print &print, const PrintObject &object)
{
    // Spiral vase has no route.
    if (print.config().spiral_vase.value)
        return {};
    const auto invalid = [](const std::string &label, const std::string &limits) {
        return Slic3r::format(_u8L("Invalid value for '%1%': %2%."), label, limits);
    };
    bool routed{false};
    for (const PrintRegion &region : object.all_regions()) {
        const WallChoice choice{choice_from(region.config())};
        if (choice.route == ContinuousRoute::Off)
            continue;
        routed = true;
        if (link_is_bad(choice))
            return invalid(_u8L("Continuous route: link length"), _u8L("at least 1 mm"));
        if (percent_is_bad(choice.overlap_percent))
            return invalid(_u8L("Continuous route: overlap"), _u8L("0% to 100%"));
        if (percent_is_bad(choice.taper_percent))
            return invalid(_u8L("Continuous route: crossing taper"), _u8L("0% to 100%"));
        if (steepness_is_bad(choice))
            return invalid(_u8L("Continuous route: curve steepness"), _u8L("6 to 20"));
        if (ramp_is_bad(choice))
            return invalid(_u8L("Continuous route: ramp length"), _u8L("at least 1 mm"));
        if (move_limit_is_bad(choice.limits.seam))
            return invalid(_u8L("Continuous route: seam move limit"), _u8L("0 or more"));
        if (move_limit_is_bad(choice.limits.hidden))
            return invalid(_u8L("Continuous route: hidden step limit"), _u8L("0 or more"));
        if (max_overhang_is_bad(choice.max_overhang_percent))
            return invalid(_u8L("Continuous route: largest overhang"), _u8L("50% to 100%"));
        if (const std::string *key{route_tuning_outside_limits(region.config())}) {
            const ConfigOptionDef &def{*print_config_def.get(*key)};
            const std::string unit{def.type == coPercent ? "%" : ""};
            return invalid(_u8L(def.label.c_str()), Slic3r::format(_u8L("%1% to %2%"),
                Slic3r::format("%1%%2%", def.min, unit), Slic3r::format("%1%%2%", def.max, unit)));
        }
    }
    if (!routed)
        return {};
    if (object.any_config([](const PrintObjectConfig &config) { return !(config.internal_seam_offset.value >= 0.); }))
        return invalid(_u8L("Internal seam offset"), _u8L("0 or more"));
    // The flat is what keeps the lowered nozzle clear; it surrounds the opening.
    for (const unsigned int extruder : half_height_extruders(print, object)) {
        const double flat{print.config().nozzle_flat_diameter.get_at(extruder)};
        const double nozzle{print.config().nozzle_diameter.get_at(extruder)};
        if (!(flat > nozzle + EPSILON))
            return Slic3r::format(_u8L("'Nozzle flat diameter' of extruder %1% is %2% mm, not above its nozzle "
                                       "diameter of %3% mm. Half height needs the diameter of the flat at the tip of "
                                       "the nozzle, which is larger than the nozzle diameter. Measure it."),
                extruder + 1, flat, nozzle);
    }
    return {};
}

void follow_single_nozzle(DynamicPrintConfig &config, const std::size_t extruder)
{
    if (!config.opt_bool("single_extruder_multi_material"))
        return;
    for (const char *key : {"nozzle_flat_diameter", "nozzle_flat_margin"}) {
        auto *values{config.option<ConfigOptionFloats>(key)};
        if (values != nullptr && extruder < values->values.size())
            std::fill(values->values.begin(), values->values.end(), double(values->values[extruder]));
    }
}

std::vector<Reason> setting_refusals(const WallChoice &choice, const PrintRegion &holder, const PrintObjectConfig &config,
    const bool walls_combinable)
{
    std::vector<Reason> reasons;
    if (link_is_bad(choice) || percent_is_bad(choice.overlap_percent) || ramp_is_bad(choice) ||
        percent_is_bad(choice.taper_percent) || steepness_is_bad(choice) ||
        move_limit_is_bad(choice.limits.seam) || move_limit_is_bad(choice.limits.hidden) ||
        max_overhang_is_bad(choice.max_overhang_percent) || choice.tuning_outside_limits)
        reasons.push_back(Reason::BadValue);
    // Combined loops are missing on some layers and doubled on others. A group never crosses from one region
    // into another.
    const PrintRegionConfig &of_holder{holder.config()};
    if (walls_combinable && (of_holder.first_internal_perimeter_every_layers.value > 1 ||
        of_holder.second_internal_perimeter_every_layers.value > 1 ||
        of_holder.automatic_internal_perimeters_combination.value))
        reasons.push_back(Reason::Combined);
    if (config.external_perimeter_sublayers.value > 1)
        reasons.push_back(Reason::SubLayers);
    return reasons;
}

std::optional<Reason> reason_of(
    const WallIssue issue, const std::vector<const ExtrusionLoop *> &externals, const Layer &layer
)
{
    switch (issue) {
    case WallIssue::SingleLoop: return std::nullopt; // D15: not reported
    case WallIssue::TwoExternalsOnly: return Reason::TwoExternalsOnly;
    case WallIssue::NotNested: return has_fuzzy_skin(externals, layer) ? Reason::FuzzySkin : Reason::NotNested;
    case WallIssue::Overhang: return Reason::Overhang;
    case WallIssue::Height: return Reason::Combined;
    }
    return std::nullopt;
}

std::optional<Reason> wall_refusal(const Wall &wall, const Layer &layer, const WallChoice &choice)
{
    const std::vector<const ExtrusionLoop *> externals{externals_of(wall)};
    if (has_fuzzy_skin(externals, layer))
        return Reason::FuzzySkin;

    // D13.
    for (const ExtrusionLoop *loop : wall.loops)
        for (const ExtrusionPath &path : loop->paths)
            if (path.role().is_bridge())
                return Reason::Overhang;
    // STEP-13: the share of its width which an outer line may have past the layer below. 1/2, the centre line on its
    // edge, where the setting does not act: in Half loops and One crossing, and in a wall without an inner line.
    const std::vector<const ExtrusionLoop *> internals{internals_of(wall)};
    const double longest{choice.tuning.max_overhang_length};
    const double share{prints_half_heights(choice.route) && !internals.empty() ?
            choice.max_overhang_percent / 100. : .5};
    if (std::any_of(externals.begin(), externals.end(), [&](const ExtrusionLoop *loop) {
            return leaves_layer_below(*loop, layer, share - .5, longest);
        }))
        return Reason::Overhang;
    // Where an outer line hangs out by more than half, the inner lines rest fully on the layer below.
    if (share > .5 &&
        std::any_of(externals.begin(), externals.end(),
            [&](const ExtrusionLoop *loop) { return hangs_past_half(*loop, layer, longest); }) &&
        !std::all_of(internals.begin(), internals.end(),
            [&](const ExtrusionLoop *loop) { return rests_fully(*loop, layer, longest); }))
        return Reason::Overhang;
    return std::nullopt;
}

// D13: for more than `longest` mm in one stretch the centre line of a line, closed or open, is farther outside
// the layer below than `allowed` times the width of its path there; below 0: it is less far inside than that.
bool leaves_layer_below(const ExtrusionEntity &line, const Layer &layer, const double allowed, const double longest)
{
    const std::vector<const ExtrusionPath *> paths{paths_of(line)};
    if (layer.lower_layer == nullptr || paths.empty())
        return false;
    // Only the islands of the layer below that reach the line, or are near enough beside it: a plate can have
    // very many.
    float widest{0.f};
    BoundingBox box;
    double length{0.};
    for (const ExtrusionPath *path : paths) {
        widest = std::max(widest, path->width());
        box.merge(get_extents(path->polyline.points));
        length += unscaled(path->length());
    }
    box.offset(scaled<double>(std::max(allowed, 0.) * widest));
    ExPolygons near;
    for (std::size_t i = 0; i < layer.lower_layer->lslices.size(); ++i)
        if (layer.lower_layer->lslices_ex[i].bbox.overlap(box))
            near.push_back(layer.lower_layer->lslices[i]);
    if (near.empty())
        return length > longest;
    const AABBTreeLines::LinesDistancer<Linef> below{to_unscaled_linesf(near)};
    std::vector<std::pair<double, bool>> pieces;
    for (const ExtrusionPath *path : paths) {
        const double farthest{allowed * path->width() + EPSILON};
        for (const Line &segment : path->polyline.lines()) {
            const Vec2d from{unscaled(segment.a)};
            const Vec2d along{unscaled(segment.b) - from};
            const int steps{std::max(1, int(std::ceil(along.norm() / SupportSampleStep)))};
            for (int step = 0; step < steps; ++step)
                // Negative is inside.
                pieces.emplace_back(along.norm() / steps,
                    below.distance_from_lines<true>(Vec2d{from + along * ((step + .5) / steps)}) > farthest);
        }
    }
    // The end of an open line does not go on at its start.
    if (paths.front()->first_point() != paths.back()->last_point())
        pieces.emplace_back(0., false);
    return longest_marked_stretch(pieces) > longest;
}

bool hangs_past_half(const ExtrusionEntity &line, const Layer &layer, const double longest)
{
    return leaves_layer_below(line, layer, 0., longest);
}

bool rests_fully(const ExtrusionEntity &line, const Layer &layer, const double longest)
{
    return !leaves_layer_below(line, layer, -.5, longest);
}

bool outer_line_hangs_over(
    const Wall &wall, const Layer &layer, const PrintRegion &region, const double longest
)
{
    const PrintConfig &print_config{layer.object()->print()->config()};
    const int extruder{region.config().perimeter_extruder.value - 1};
    if (!region.config().enable_dynamic_overhang_speeds.value &&
        !print_config.enable_dynamic_fan_speeds.get_at(extruder))
        return false; // the paths have no overhang attributes

    FullPrintConfig config;
    config.apply(print_config, true);
    config.apply(layer.object()->config(), true);
    config.apply(region.config(), true);

    // What percentages of the overhang speeds are of. An automatic speed is not known before the export and is taken
    // at its highest.
    const auto known = [&config](const double speed) { return speed == 0. ? config.max_print_speed.value : speed; };
    const double reference{known(config.get_abs_value("external_perimeter_speed"))};

    for (const ExtrusionLoop *loop : externals_of(wall)) {
        const double own{known(loop->length() <= SMALL_PERIMETER_LENGTH ?
            config.small_perimeter_speed.get_abs_value(config.perimeter_speed) :
            config.get_abs_value("external_perimeter_speed"))};
        std::vector<std::pair<double, bool>> pieces;
        for (const ExtrusionPath &path : loop->paths) {
            bool acts{false};
            // The mere presence of the attributes means nothing: with one of the options on, every
            // perimeter above the first layer has them.
            if (path.attributes().overhang_attributes) {
                ExtrusionAttributes attributes{path.attributes()};
                const double speed{cap_speed(own, config, extruder, attributes)};
                OverhangAttributes &overhang{*attributes.overhang_attributes};
                overhang.start_distance_from_prev_layer -= float(OverhangNoise);
                overhang.end_distance_from_prev_layer -= float(OverhangNoise);
                overhang.proximity_to_curled_lines = 0.f; // of lines beside it, not of what is under it
                const ExtrusionProcessor::OverhangSpeeds result{ExtrusionProcessor::calculate_overhang_speed(
                    attributes, config, extruder, float(cap_speed(reference, config, extruder, attributes)),
                    float(speed), std::nullopt)};
                // -1: that option is off. The fan of a supported line is 0 here, and G-code takes whole
                // percents.
                acts = (result.print_speed >= 0.f &&
                           result.print_speed <= float(speed * (1. - OverhangSlowdownTolerance))) ||
                    int(result.fan_speed) > 0;
            }
            pieces.emplace_back(unscaled(path.length()), acts);
        }
        if (longest_marked_stretch(pieces) > longest)
            return true;
    }
    return false;
}

} // namespace Slic3r::GCode::Routes

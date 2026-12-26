#include "RouteFallback.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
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

// D13: a centre line lies outside the layer below for more than MaxOverhangLength in one stretch.
bool leaves_layer_below(const std::vector<const ExtrusionLoop *> &lines, const Layer &layer)
{
    if (layer.lower_layer == nullptr)
        return false;
    for (const ExtrusionLoop *loop : lines) {
        const Points points{loop->as_polyline().points};
        // Only the islands of the layer below that reach the line: a plate can have very many.
        const BoundingBox box{get_extents(points)};
        ExPolygons near;
        for (std::size_t i = 0; i < layer.lower_layer->lslices.size(); ++i)
            if (layer.lower_layer->lslices_ex[i].bbox.overlap(box))
                near.push_back(layer.lower_layer->lslices[i]);
        if (near.empty()) {
            if (unscaled(loop->length()) > MaxOverhangLength)
                return true;
            continue;
        }
        const AABBTreeLines::LinesDistancer<Linef> below{to_unscaled_linesf(near)};
        std::vector<std::pair<double, bool>> pieces;
        for (std::size_t i = 1; i < points.size(); ++i) {
            const Vec2d from{unscaled(points[i - 1])};
            const Vec2d along{unscaled(points[i]) - from};
            const int steps{std::max(1, int(std::ceil(along.norm() / SupportSampleStep)))};
            for (int step = 0; step < steps; ++step)
                // Negative is inside.
                pieces.emplace_back(along.norm() / steps,
                    below.distance_from_lines<true>(Vec2d{from + along * ((step + .5) / steps)}) > EPSILON);
        }
        if (longest_marked_stretch(pieces) > MaxOverhangLength)
            return true;
    }
    return false;
}

// The speed GCodeGenerator::speed_of_role() gives a perimeter; 0: automatic.
double speed_of(const FullPrintConfig &config, const ExtrusionRole role)
{
    if (role == ExtrusionRole::ExternalPerimeter)
        return config.get_abs_value("external_perimeter_speed");
    if (role == ExtrusionRole::FirstInternalPerimeter)
        return config.get_abs_value("first_internal_perimeter_speed");
    if (role == ExtrusionRole::SecondInternalPerimeter)
        return config.get_abs_value("second_internal_perimeter_speed");
    return config.get_abs_value("perimeter_speed");
}

// The speed of a route before the limit of its bends (D8): never below the speed it is printed at.
// An automatic speed is taken at its highest, max_print_speed; 0: there is no limit to take.
double speed_before_bends(const Wall &wall, const FullPrintConfig &config, const int extruder)
{
    double speed{std::numeric_limits<double>::max()};
    for (std::size_t i = 0; i < wall.loops.size(); ++i) {
        const ExtrusionLoop *loop{wall.loops[i]};
        // STEP-43: a line which is beside its neighbour where the path steps only is short where it is on its
        // own shape. It counts as a small perimeter only if the external is one.
        const bool at_steps_only{i + wall.all_round < wall.loops.size()};
        const bool small_perimeter{(at_steps_only ? wall.loops.back() : loop)->length() <= SMALL_PERIMETER_LENGTH};
        for (const ExtrusionPath &path : loop->paths) {
            double own{small_perimeter ? config.small_perimeter_speed.get_abs_value(config.perimeter_speed) :
                                         speed_of(config, path.role())};
            if (own == 0.)
                own = config.max_print_speed.value;
            speed = std::min(speed, cap_speed(own, config, extruder, path.attributes()));
        }
    }
    return speed;
}

// D12: dynamic overhang speed would slow a loop by OverhangSlowdownTolerance of the route's speed or
// more, or dynamic fan would raise its fan, for more than MaxOverhangLength in one stretch. A route does
// neither.
bool overhang_speed_or_fan_acts(
    const Wall &wall, const Layer &layer, const PrintRegion &region, const Wall &path
)
{
    const PrintConfig &print_config{layer.object()->print()->config()};
    const int extruder{region.config().perimeter_extruder.value - 1};
    if (!region.config().enable_dynamic_overhang_speeds.value &&
        !print_config.enable_dynamic_fan_speeds.get_at(extruder))
        return false;

    FullPrintConfig config;
    config.apply(print_config, true);
    config.apply(layer.object()->config(), true);
    config.apply(region.config(), true);

    const double speed{speed_before_bends(path, config, extruder)};
    if (!(speed > 0.))
        return true; // nothing to compare with
    // What percentages of the overhang speeds are of. An automatic one is not known before the export:
    // the route's speed, which is not above it, refuses rather too much than too little.
    double reference{config.get_abs_value("external_perimeter_speed")};
    if (reference == 0.)
        reference = speed;

    for (const ExtrusionLoop *loop : wall.loops) {
        std::vector<std::pair<double, bool>> pieces;
        for (const ExtrusionPath &path : loop->paths) {
            bool acts{false};
            // The mere presence of the attributes means nothing: with one of the options on, every
            // perimeter above the first layer has them.
            if (path.attributes().overhang_attributes) {
                ExtrusionAttributes attributes{path.attributes()};
                OverhangAttributes &overhang{*attributes.overhang_attributes};
                overhang.start_distance_from_prev_layer -= float(OverhangNoise);
                overhang.end_distance_from_prev_layer -= float(OverhangNoise);
                overhang.proximity_to_curled_lines =
                    std::max(0.f, overhang.proximity_to_curled_lines - float(OverhangNoise) / attributes.width);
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
        if (longest_marked_stretch(pieces) > MaxOverhangLength)
            return true;
    }
    return false;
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
    }
    if (!routed)
        return {};
    if (!(object.config().internal_seam_offset.value >= 0.))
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
    auto *flats{config.option<ConfigOptionFloats>("nozzle_flat_diameter")};
    if (flats != nullptr && extruder < flats->values.size())
        std::fill(flats->values.begin(), flats->values.end(), double(flats->values[extruder]));
}

std::vector<Reason> setting_refusals(const WallChoice &choice, const PrintRegion &holder, const PrintObject &object)
{
    std::vector<Reason> reasons;
    if (link_is_bad(choice) || percent_is_bad(choice.overlap_percent) || ramp_is_bad(choice) ||
        percent_is_bad(choice.taper_percent) || steepness_is_bad(choice))
        reasons.push_back(Reason::BadValue);
    // Combined loops are missing on some layers and doubled on others. A group never crosses from one region
    // into another.
    const PrintRegionConfig &of_holder{holder.config()};
    if (of_holder.first_internal_perimeter_every_layers.value > 1 ||
        of_holder.second_internal_perimeter_every_layers.value > 1 ||
        of_holder.automatic_internal_perimeters_combination.value)
        reasons.push_back(Reason::Combined);
    if (object.config().external_perimeter_sublayers.value > 1)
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

std::optional<Reason> wall_refusal(
    const Wall &wall, const Layer &layer, const PrintRegion &region, const Wall *path
)
{
    // Those with a visible face: the reference external and, in a thin wall, the hole's.
    std::vector<const ExtrusionLoop *> externals{wall.loops.back()};
    if (wall.two_externals)
        externals.push_back(wall.loops.front());

    if (has_fuzzy_skin(externals, layer))
        return Reason::FuzzySkin;

    // D13.
    for (const ExtrusionLoop *loop : wall.loops)
        for (const ExtrusionPath &path : loop->paths)
            if (path.role().is_bridge())
                return Reason::Overhang;
    if (leaves_layer_below(externals, layer))
        return Reason::Overhang;

    // D12.
    if (overhang_speed_or_fan_acts(wall, layer, region, path != nullptr ? *path : wall))
        return Reason::Overhang;
    return std::nullopt;
}

} // namespace Slic3r::GCode::Routes

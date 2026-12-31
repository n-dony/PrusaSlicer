#include "SettingsWarnings.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>

#include "libslic3r/Arachne3D/Selection.hpp"
#include "libslic3r/Arachne3D2/Selection.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/TemperatureSettings.hpp"
#include "libslic3r/Feature/FullSpectrum/VirtualExtruder.hpp"
#include "libslic3r/I18N.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/format.hpp"

namespace Slic3r::GCode {

namespace {

// A bridge which is printed in one pass: a bridge path without a pass number.
bool has_single_pass_bridge(const ExtrusionEntity &entity)
{
    const auto single = [](const ExtrusionPath &path) {
        return path.role().is_bridge() && !path.attributes().pass_index.has_value();
    };
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
        return std::any_of(collection->entities.begin(), collection->entities.end(),
            [](const ExtrusionEntity *child) { return has_single_pass_bridge(*child); });
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
        return std::any_of(loop->paths.begin(), loop->paths.end(), single);
    if (const auto *multi_path = dynamic_cast<const ExtrusionMultiPath *>(&entity))
        return std::any_of(multi_path->paths.begin(), multi_path->paths.end(), single);
    const auto *path = dynamic_cast<const ExtrusionPath *>(&entity);
    return path != nullptr && single(*path);
}

// 'Two-pass bridges' of this layer asks for two passes of a bridge which is printed in one.
bool misses_a_bridge_pass(const Layer &layer)
{
    const TwoPassBridgeScope scope{layer.object_config().two_pass_bridge_scope.value};
    if (scope == TwoPassBridgeScope::Disabled)
        return false;
    for (const LayerRegion *region : layer.regions()) {
        if (has_single_pass_bridge(region->fills()))
            return true;
        // 'Bridge infill only' asks for perimeters in one pass.
        if (!two_pass_has_perims(scope))
            continue;
        if (has_single_pass_bridge(region->perimeters()))
            return true;
        for (const ExtrusionEntityCollection &sub_pass : region->external_sub_passes())
            if (has_single_pass_bridge(sub_pass))
                return true;
    }
    return false;
}

// An external perimeter: the loop or the open line of the outermost wall.
bool has_external_perimeter(const ExtrusionEntity &entity)
{
    const auto outermost = [](const ExtrusionPaths &paths) {
        return !paths.empty() && paths.front().attributes().perimeter_index == std::optional<uint16_t>{0};
    };
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
        return std::any_of(collection->entities.begin(), collection->entities.end(),
            [](const ExtrusionEntity *child) { return has_external_perimeter(*child); });
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
        return outermost(loop->paths);
    const auto *multi_path = dynamic_cast<const ExtrusionMultiPath *>(&entity);
    return multi_path != nullptr && outermost(multi_path->paths);
}

// 'External perimeter sub-layers' of this layer asks for more passes of an external perimeter than it has.
bool misses_an_external_pass(const Layer &layer)
{
    const int asked{layer.object_config().external_perimeter_sublayers.value};
    if (asked <= 1)
        return false;
    const bool fewer{int(layer.external_resolution()) < asked};
    return std::any_of(layer.regions().begin(), layer.regions().end(), [fewer](const LayerRegion *region) {
        return region->external_sub_passes_missed() || (fewer && has_external_perimeter(region->perimeters()));
    });
}

// Whether one of these settings is a number or choice of the rotating seam.
bool sets_rotation(const std::vector<std::string> &keys)
{
    return std::any_of(keys.begin(), keys.end(),
        [](const std::string &key) { return key.rfind("seam_rotation_", 0) == 0; });
}

// The heights at which the object has one of these requests: one for each layer, however many levels it has.
std::set<double> heights_of(const PrintObject &object, const std::vector<CombinedCoolingRequest> &requests)
{
    std::set<double> heights;
    for (const CombinedCoolingRequest &request : requests)
        if (request.object == &object)
            heights.insert(request.print_z);
    return heights;
}

// The layers of the object, from `first_index` on, on which `misses` holds, and the height of the lowest.
template<class Misses> std::pair<size_t, double> count_layers(const PrintObject &object, const size_t first_index,
                                                             Misses &&misses)
{
    std::pair<size_t, double> result{0, 0.};
    for (size_t i = first_index; i < object.layers().size(); ++i)
        if (const Layer &layer{*object.layers()[i]}; misses(layer) && result.first++ == 0)
            result.second = layer.print_z;
    return result;
}

// Whether a region of the layer has walls of holes wait in Half height with a ramp shorter than the shortest allowed.
// Walls which the print path Arachne3D2 orders do not count: neither setting is read for them.
bool ramp_below_shortest(const Layer &layer, const Arachne3D2::Ordered &ordered)
{
    return std::any_of(layer.regions().begin(), layer.regions().end(), [&ordered](const LayerRegion *layerm) {
        const PrintRegionConfig &config{layerm->region().config()};
        return Arachne3D2::leaves_walls(*layerm, ordered) &&
            config.hole_walls_order.value != HoleWallsOrder::BeforeInfill &&
            config.continuous_route.value == ContinuousRoute::HalfHeight &&
            config.continuous_route_ramp_length.value < config.hole_walls_shortest_ramp.value;
    });
}

// Copies of an object with other rotations have the same text.
void add(std::vector<std::string> &result, const PrintObject &object, const std::string &text)
{
    std::string warning{object.model_object()->name + "\n" + text};
    if (std::find(result.begin(), result.end(), warning) == result.end())
        result.push_back(std::move(warning));
}

// The print heights at which one temperature warning holds: an object and a support layer at one height are one.
struct Heights
{
    std::vector<double> zs;

    void add(const Layer &layer) { zs.push_back(layer.print_z); }
    // Their number and the lowest.
    std::pair<size_t, double> counted()
    {
        std::sort(zs.begin(), zs.end());
        zs.erase(std::unique(zs.begin(), zs.end(), [](const double a, const double b) { return b - a < EPSILON; }),
                 zs.end());
        return {zs.size(), zs.empty() ? 0. : zs.front()};
    }
};

// The object and support layers which may have offsets: all but the first of each kind.
std::vector<const Layer *> offset_layers(const PrintObject &object)
{
    std::vector<const Layer *> result;
    for (const Layer *layer : object.layers())
        if (layer->id() != 0)
            result.push_back(layer);
    for (const SupportLayer *layer : object.support_layers())
        if (layer->id() != 0)
            result.push_back(layer);
    return result;
}

bool contains(const std::vector<std::string> &keys, const std::string &key)
{
    return std::find(keys.begin(), keys.end(), key) != keys.end();
}

bool sets_temperature(const std::vector<std::string> &keys)
{
    return std::any_of(keys.begin(), keys.end(),
        [](const std::string &key) { return key.find("temperature") != std::string::npos; });
}

// Whether an offset which the object or the height range of this layer sets is not used, as offsets are off.
bool sets_an_unused_offset(const Layer &layer, const std::vector<std::string> &object_keys)
{
    const TemperatureSettings settings{TemperatureSettings::from_config(layer.object_config())};
    if (settings.enabled)
        return false;
    const std::vector<std::string> &range_keys{layer.range_keys()};
    // A height range which switches the offsets itself asks nothing of those of the object.
    const bool of_object{!contains(range_keys, "enable_temperature_offsets")};
    for (size_t i = 0; i < settings.offsets.size(); ++i) {
        const std::string key{TemperatureSettings::offset_keys[i]};
        if (settings.offsets[i] != 0 && (contains(range_keys, key) || (of_object && contains(object_keys, key))))
            return true;
    }
    return false;
}

// Temperature offsets which a setting asks for and which are not sent, or not as expected (design 7.7).
void add_temperature_warnings(std::vector<std::string> &result, const Print &print)
{
    const PrintConfig &config{print.config()};
    const bool autoemit{config.autoemit_temperature_commands.value};
    const bool no_waiting_command{config.gcode_flavor.value == gcfMakerWare || config.gcode_flavor.value == gcfSailfish};
    const auto heights_text = [](const double z) { return Slic3r::format("%1$.2f", z); };

    for (const PrintObject *object : print.objects()) {
        std::vector<unsigned int> extruders{
            FullSpectrum::expand_virtual_extruders_0based(object->object_extruders(), print.virtual_extruders())};
        if (object->has_support_material())
            for (const int extruder : {object->config().support_material_extruder.value,
                                       object->config().support_material_interface_extruder.value})
                if (extruder > 0)
                    extruders.push_back(extruder - 1);
        sort_remove_duplicates(extruders);

        Heights unused, not_emitted, not_waited;
        std::map<unsigned int, Heights> uncontrolled;
        // The layers of each height range which sets a temperature setting and has offsets on, and whether an
        // offset acts on one of them.
        std::map<const PrintObjectConfig *, std::pair<Heights, bool>> ranges;
        for (const Layer *layer : offset_layers(*object)) {
            const TemperatureSettings settings{TemperatureSettings::from_config(layer->object_config())};
            if (sets_an_unused_offset(*layer, object->set_keys()))
                unused.add(*layer);
            if (!settings.enabled || !settings.any_offset())
                continue;
            if (!autoemit) {
                not_emitted.add(*layer);
                continue;
            }
            if (settings.wait && no_waiting_command)
                not_waited.add(*layer);
            for (const unsigned int extruder : extruders)
                if (config.temperature.get_at(extruder) == 0)
                    uncontrolled[extruder].add(*layer);
        }

        const auto look_at_range = [&ranges, object](const Layer &layer, const bool topmost) {
            if (!sets_temperature(layer.range_keys()))
                return;
            const TemperatureSettings settings{TemperatureSettings::from_config(layer.object_config())};
            if (!settings.enabled || !settings.any_offset())
                return;
            auto &[heights, acts] = ranges[&layer.object_config()];
            heights.add(layer);
            acts = acts || (layer.id() != 0 &&
                !(topmost && settings.layers == TemperatureOffsetLayers::SkipTopmost));
        };
        for (const Layer *layer : object->layers())
            // The levels below the top of a layer with external perimeter sub-layers are not left out.
            look_at_range(*layer, layer == object->layers().back() && layer->external_resolution() <= 1);
        for (const SupportLayer *layer : object->support_layers())
            look_at_range(*layer, false);

        if (const auto [layers, first]{unused.counted()}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("Temperature offsets: the offsets set for the object or a height "
                                                     "range have no effect on %1% layer(s), first at height %2% mm, "
                                                     "until 'Enable temperature offsets' is on there."),
                                                layers, heights_text(first)));
        if (const auto [layers, first]{not_emitted.counted()}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("Temperature offsets: no offset is sent on %1% layer(s), first at "
                                                     "height %2% mm, as 'Emit temperature commands automatically' is "
                                                     "off."),
                                                layers, heights_text(first)));
        for (auto &[extruder, heights] : uncontrolled) {
            const auto [layers, first]{heights.counted()};
            add(result, *object, Slic3r::format(_u8L("Temperature offsets: extruder %1% gets no offset on %2% layer(s), "
                                                     "first at height %3% mm, as its temperature for other layers is 0."),
                                                extruder + 1, layers, heights_text(first)));
        }
        if (const auto [layers, first]{not_waited.counted()}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("'Wait for temperature on region change': this G-code flavor has no "
                                                     "command which waits, so a temperature offset which is to be waited "
                                                     "for is not sent on %1% layer(s), first at height %2% mm, and the "
                                                     "temperature sent before stays. Switch the wait off."),
                                                layers, heights_text(first)));
        for (auto &[entry, range] : ranges) {
            if (range.second)
                continue;
            const auto [layers, first]{range.first.counted()};
            add(result, *object, Slic3r::format(_u8L("Temperature offsets: those of a height range act on no layer, as it "
                                                     "holds only the first layer or a layer which 'Skip topmost' leaves "
                                                     "out (%1% layer(s), first at height %2% mm)."),
                                                layers, heights_text(first)));
        }
    }

    // Objects printed together share the nozzle of each layer.
    if (config.complete_objects.value || !autoemit || print.objects().size() < 2)
        return;
    struct Placed
    {
        double              z;
        std::array<int, 13> offsets;
        const PrintObject  *object;
    };
    std::vector<Placed> placed;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : offset_layers(*object))
            placed.push_back({layer->print_z,
                TemperatureSettings::from_config(layer->object_config()).acting_offsets(), object});
    std::sort(placed.begin(), placed.end(), [](const Placed &a, const Placed &b) { return a.z < b.z; });

    std::map<const PrintObject *, Heights> mixed;
    auto before{placed.begin()}; // where the height printed before begins
    for (auto begin = placed.begin(); begin != placed.end();) {
        const auto end = std::find_if(begin, placed.end(),
            [z = begin->z](const Placed &other) { return other.z - z >= EPSILON; });
        for (auto one = begin; one != end; ++one) {
            const auto other_offsets = [&one](const Placed &other) {
                return other.object != one->object && other.offsets != one->offsets;
            };
            // With layers of other heights the head comes from a layer of another object below this one.
            if (std::any_of(begin, end, other_offsets) ||
                (std::none_of(before, begin, [&one](const Placed &other) { return other.object == one->object; }) &&
                 std::any_of(before, begin, other_offsets)))
                mixed[one->object].zs.push_back(one->z);
        }
        before = begin;
        begin = end;
    }
    for (const PrintObject *object : print.objects()) {
        const auto found{mixed.find(object)};
        if (found == mixed.end())
            continue;
        // Named are the objects which set a temperature setting of their own.
        const std::vector<const Layer *> layers{offset_layers(*object)};
        if (!sets_temperature(object->set_keys()) &&
            std::none_of(layers.begin(), layers.end(),
                [](const Layer *layer) { return sets_temperature(layer->range_keys()); }))
            continue;
        const auto [count, first]{found->second.counted()};
        add(result, *object, Slic3r::format(_u8L("Temperature offsets: an object printed with this one has other "
                                                 "offsets, so the nozzle changes temperature between them on %1% "
                                                 "layer(s), first at height %2% mm. With 'Wait for temperature on "
                                                 "region change' the head stands still each time."),
                                            count, heights_text(first)));
    }
}

// A setting which combines layers: whether it combines infill or walls, and whether it would in a region.
struct Combining
{
    const char *key;
    bool        infill;
    bool (*on)(const PrintRegionConfig &);
};

const Combining combining_settings[]{
    {"automatic_infill_combination", true, [](const PrintRegionConfig &config) {
         return config.automatic_infill_combination.value && config.fill_density.value > 0.;
     }},
    {"infill_every_layers", true, [](const PrintRegionConfig &config) {
         return config.infill_every_layers.value > 1 && config.fill_density.value > 0.;
     }},
    {"first_internal_perimeter_every_layers", false, [](const PrintRegionConfig &config) {
         return config.first_internal_perimeter_every_layers.value > 1 && config.perimeters.value > 0;
     }},
    {"second_internal_perimeter_every_layers", false, [](const PrintRegionConfig &config) {
         return config.second_internal_perimeter_every_layers.value > 1 && config.perimeters.value > 0;
     }},
    {"automatic_internal_perimeters_combination", false, [](const PrintRegionConfig &config) {
         return config.automatic_internal_perimeters_combination.value && config.perimeters.value > 0;
     }},
};

// Whether a region of the layer is one in which `holds`.
template<class Holds> bool any_region(const Layer &layer, Holds &&holds)
{
    return std::any_of(layer.regions().begin(), layer.regions().end(),
        [&holds](const LayerRegion *region) { return holds(*region); });
}

// Arachne 3D prints every layer: each setting which would combine layers where it acts is told, and so are a spiral
// vase and a wall it shares with a region where it does not act. The settings stay as they are.
void add_arachne_3d_warnings(std::vector<std::string> &result, const Print &print)
{
    for (const PrintObject *object : print.objects()) {
        if (!Arachne3D::selected(object->config()))
            continue;
        const auto acts = [object](const LayerRegion &region) {
            return !region.slices().empty() && Arachne3D::acts(*object, region.region().config());
        };
        // The first layer of an object is never combined: from the second on.
        for (const Combining &setting : combining_settings) {
            const auto [layers, first]{count_layers(*object, 1, [&](const Layer &layer) {
                return any_region(layer, [&](const LayerRegion &region) {
                    // Infill belongs to the region which is filled, a wall to the region which holds it.
                    return (setting.infill ? !region.slices().empty() &&
                                    Arachne3D::infill_on_every_layer(*object, region.region().config()) :
                                             region.arachne_3d_walls()) &&
                        setting.on(region.region().config());
                });
            })};
            if (layers > 0)
                add(result, *object, Slic3r::format(_u8L("Arachne 3D prints every layer: '%3%' is not applied on %1% "
                                                         "layer(s), first at height %2% mm. The setting is unchanged."),
                                                    layers, Slic3r::format("%1$.2f", first),
                                                    I18N::translate(print_config_def.get(setting.key)->label)));
        }
        const auto [shared, first_shared]{count_layers(*object, 1, [](const Layer &layer) {
            return any_region(layer, [](const LayerRegion &region) {
                return region.arachne_3d_shares_walls() && std::any_of(std::begin(combining_settings),
                    std::end(combining_settings), [&region](const Combining &setting) {
                        return !setting.infill && setting.on(region.region().config());
                    });
            });
        })};
        if (shared > 0)
            add(result, *object, Slic3r::format(_u8L("Arachne 3D: where a region with 'Arachne 3D acts here' off "
                                                     "shares a wall with one where it acts, inner walls are not "
                                                     "combined there: %1% layer(s), first at height %2% mm."),
                                                shared, Slic3r::format("%1$.2f", first_shared)));
        if (!print.config().spiral_vase)
            continue;
        const auto [vase, first_vase]{count_layers(*object, 0, [&](const Layer &layer) {
            return any_region(layer, [&](const LayerRegion &region) {
                const PrintRegionConfig &config{region.region().config()};
                // As LayerRegion::make_perimeters() decides which layers are the vase's.
                return acts(region) && layer.id() >= size_t(config.bottom_solid_layers.value) &&
                    layer.print_z >= config.bottom_solid_min_thickness - EPSILON;
            });
        })};
        if (vase > 0)
            add(result, *object, Slic3r::format(_u8L("Arachne 3D: the wall above the base is the spiral vase's, on "
                                                     "%1% layer(s), first at height %2% mm."),
                                                vase, Slic3r::format("%1$.2f", first_vase)));
    }
}

// The sentence of one reason for which walls were not combined.
std::string uncombined_reason(const CombineReport::Role &role, const CombineReport::Reason reason)
{
    // "0.40", or "0.30 to 0.40" where the lowest and the highest differ.
    const auto range = [](const double low, const double high, const char *digits) {
        const std::string from{Slic3r::format(digits, low)}, to{Slic3r::format(digits, high)};
        return from == to ? from : Slic3r::format(_u8L("%1% to %2%"), from, to);
    };
    const size_t walls{role.of(reason)};
    switch (reason) {
    case CombineReport::Reason::TooNarrow:
        return Slic3r::format(_u8L("Lines too narrow to be %1% mm tall (they need a width of %2% mm, the narrowest has "
                                   "%3% mm): %4% wall(s)."),
                              range(role.height_min, role.height_max, "%1$.2f"),
                              range(role.need_min, role.need_max, "%1$.3f"),
                              Slic3r::format("%1$.3f", role.narrowest), walls);
    case CombineReport::Reason::Moved:
        return Slic3r::format(_u8L("Moves too far between the layers (more than 'Combine perimeters: max shift' or half "
                                   "a line): %1% wall(s)."), walls);
    case CombineReport::Reason::NoWall:
        return Slic3r::format(_u8L("No such wall on another layer of the group (it ends there, or other settings apply "
                                   "there): %1% wall(s)."), walls);
    case CombineReport::Reason::Unassigned:
        return Slic3r::format(_u8L("Cannot be assigned to one wall of the other layers (walls meet or touch there, or "
                                   "are cut differently): %1% wall(s)."), walls);
    case CombineReport::Reason::CountChanges:
        return Slic3r::format(_u8L("The number of walls there changes between the layers: %1% wall(s)."), walls);
    case CombineReport::Reason::MixedKinds:
        return Slic3r::format(_u8L("Bridging parts, on this wall or on the one it would be combined with: %1% wall(s)."),
                              walls);
    case CombineReport::Reason::NoGroup:
        return Slic3r::format(_u8L("No layers to combine with (together too tall, or the layer was left over): "
                                   "%1% wall(s)."), walls);
    case CombineReport::Reason::Fragments:
        return Slic3r::format(_u8L("Left out by 'Keep wall fragments together': %1% wall(s)."), walls);
    default: // Reason::NotRecorded. The walls which Arachne 3D prints are not in the report.
        return Slic3r::format(_u8L("The selected 'Combine perimeters method' does not tell why: %1% wall(s)."), walls);
    }
}

// What the selected combining of internal perimeters did not combine: one text per object and role, with the
// reasons by their amount.
std::string uncombined_text(const CombineReport::Role &role, const std::string &role_name)
{
    const double share{role.length > 0. ? role.uncombined_length / role.length : 1.};
    // A share which is not nothing and not everything is not rounded to one of them.
    const std::string percent{share < 0.005 ? "<1" :
                              share >= 0.995 && share < 1. - 1e-6 ? ">99" :
                              std::to_string(std::lround(100. * share))};
    std::string text{Slic3r::format(_u8L("%1%: %2% %% of the length not combined over layers (%3% wall(s), on %4% "
                                         "layer(s), first at height %5% mm). Why:"),
                                    role_name, percent, role.walls, role.layers,
                                    Slic3r::format("%1$.2f", role.first_z))};
    std::vector<CombineReport::Reason> reasons;
    for (size_t i = 0; i < role.reasons.size(); ++i)
        if (role.reasons[i] > 0)
            reasons.push_back(CombineReport::Reason(i));
    std::stable_sort(reasons.begin(), reasons.end(),
        [&role](const auto a, const auto b) { return role.of(a) > role.of(b); });
    for (const CombineReport::Reason reason : reasons)
        text += " " + uncombined_reason(role, reason);
    return text;
}

// Selected combining of internal perimeters which did not happen (PrintObject::combine_report()), and the two
// choices of settings with which no perimeter is combined at all.
void add_combine_warnings(std::vector<std::string> &result, const Print &print)
{
    for (const PrintObject *object : print.objects()) {
        const std::array<CombineReport::Role, 2> &roles{object->combine_report().roles};
        if (roles[0].walls > 0)
            add(result, *object, uncombined_text(roles[0], _u8L("First internal perimeter")));
        if (roles[1].walls > 0)
            add(result, *object, uncombined_text(roles[1], _u8L("2nd and deeper perimeters")));

        // The first layer of an object is never combined: from the second on. Where Arachne 3D prints the walls, its
        // own message tells that nothing is combined; in spiral vase the message below does. With one perimeter there
        // is no inner wall, whatever the numbers are.
        if (!print.config().spiral_vase) {
            const auto [layers, first]{count_layers(*object, 1, [](const Layer &layer) {
                return any_region(layer, [](const LayerRegion &region) {
                    const PrintRegionConfig &config{region.region().config()};
                    return !region.slices().empty() && !region.arachne_3d_walls() && config.perimeters.value > 1 &&
                        config.automatic_internal_perimeters_combination.value &&
                        config.first_internal_perimeter_every_layers.value < 2 &&
                        config.second_internal_perimeter_every_layers.value < 2;
                });
            })};
            if (layers > 0)
                add(result, *object, Slic3r::format(_u8L("'Automatic internal perimeters combination' is on, but nothing is "
                                                         "combined, because 'Combine first internal perimeter every' and "
                                                         "'Combine 2nd and deeper perimeters every' are both 1 (%1% "
                                                         "layer(s), first at height %2% mm). Set one of them to 2 or more."),
                                                    layers, Slic3r::format("%1$.2f", first)));
            continue;
        }
        const auto [vase, first_vase]{count_layers(*object, 1, [](const Layer &layer) {
            return any_region(layer, [](const LayerRegion &region) {
                return !region.slices().empty() && !region.arachne_3d_walls() &&
                    std::any_of(std::begin(combining_settings), std::end(combining_settings),
                        [&region](const Combining &setting) {
                            return !setting.infill && setting.on(region.region().config());
                        });
            });
        })};
        if (vase > 0)
            add(result, *object, Slic3r::format(_u8L("Spiral vase is on: no perimeters are combined, whatever is set "
                                                     "for combining them (%1% layer(s), first at height %2% mm)."),
                                                vase, Slic3r::format("%1$.2f", first_vase)));
    }
}

// 'Tapering walls: mean width per piece' and where it does not do what is set: walls which Classic makes, the spiral
// vase's among them, a wall shared by regions which differ in it, and inner walls which 'Legacy A' combined.
void add_taper_warnings(std::vector<std::string> &result, const Print &print)
{
    const std::string name{I18N::translate(print_config_def.get("perimeter_taper_mean_width")->label)};
    for (const PrintObject *object : print.objects()) {
        // Tells `text` if `holds` for a region with walls: its number of layers and the first height.
        const auto tell = [&](const std::string &text, auto &&holds) {
            const auto [layers, first]{count_layers(*object, 0, [&holds](const Layer &layer) {
                return any_region(layer, [&](const LayerRegion &region) {
                    const PrintRegionConfig &config{region.region().config()};
                    return !region.slices().empty() && config.perimeters.value > 0 && holds(layer, region, config);
                });
            })};
            if (layers > 0)
                add(result, *object, Slic3r::format(text, name, layers, Slic3r::format("%1$.2f", first)));
        };
        if (object->config().perimeter_generator.value == PerimeterGeneratorType::Classic) {
            tell(_u8L("'%1%' has no effect on %2% layer(s), first at height %3% mm: 'Perimeter generator' is Classic, "
                      "and only walls made by Arachne or Arachne 3D have it. The setting is unchanged."),
                 [](const Layer &, const LayerRegion &, const PrintRegionConfig &config) {
                     return config.perimeter_taper_mean_width.value;
                 });
            continue;
        }
        // As LayerRegion::make_perimeters() decides which layers are the vase's.
        const auto vase = [&print](const Layer &layer, const PrintRegionConfig &config) {
            return print.config().spiral_vase && layer.id() >= size_t(config.bottom_solid_layers.value) &&
                layer.print_z >= config.bottom_solid_min_thickness - EPSILON;
        };
        tell(_u8L("'%1%' has no effect on the wall of the spiral vase, which is made as Classic makes it: %2% layer(s), "
                  "first at height %3% mm. The setting is unchanged."),
             [&vase](const Layer &layer, const LayerRegion &, const PrintRegionConfig &config) {
                 return config.perimeter_taper_mean_width.value && vase(layer, config);
             });
        // `region` holds the wall: its value is the one which was printed.
        for (const bool used : {false, true})
            tell(used ? _u8L("Regions which differ in '%1%' share a wall on %2% layer(s), first at height %3% mm. That "
                             "wall is printed with it on: the value of the region with the most infill counts for all of "
                             "it, of the first one where they have the same.") :
                        _u8L("Regions which differ in '%1%' share a wall on %2% layer(s), first at height %3% mm. That "
                             "wall is printed with it off: the value of the region with the most infill counts for all of "
                             "it, of the first one where they have the same."),
                 [&vase, used](const Layer &layer, const LayerRegion &region, const PrintRegionConfig &config) {
                     return region.taper_mean_width_mixed() && !vase(layer, config) &&
                         config.perimeter_taper_mean_width.value == used;
                 });
        tell(_u8L("'%1%' has no effect on the combined inner walls of %2% layer(s), first at height %3% mm, as the "
                  "'Combine perimeters method' 'Legacy A' combines them into lines of one width. The setting is "
                  "unchanged."),
             [&print](const Layer &, const LayerRegion &region, const PrintRegionConfig &config) {
                 constexpr uint8_t walls{LayerRegion::CombineRoleFirstInternal | LayerRegion::CombineRoleSecondInternal};
                 // In spiral vase nothing is combined, and the marks of an earlier slicing may be left.
                 return !print.config().spiral_vase && config.perimeter_taper_mean_width.value &&
                     config.combine_perimeters_method.value == cpmLegacyMask && (region.combine_top_mask() & walls) != 0;
             });
    }
}

} // namespace

std::vector<std::string> settings_warnings(const Print &print,
                                           const std::vector<CombinedCoolingRequest> &overruled_cooling,
                                           const std::vector<CombinedCoolingRequest> &cut_cooling,
                                           const std::vector<CombinedCoolingRequest> &apart_cooling,
                                           const Arachne3D2::Ordered &ordered)
{
    std::vector<std::string> result;
    for (const PrintObject *object : print.objects())
        if (const std::set<double> heights{heights_of(*object, overruled_cooling)}; !heights.empty())
            add(result, *object, Slic3r::format(_u8L("Cooling of combined layers: 'Whole group time' gives way to "
                                                     "'Top layer sets speed' on %1% layer(s), first at height %2% mm. "
                                                     "Another object, or a height range which ends inside a combined "
                                                     "group, asks for it at that height."),
                                                heights.size(), Slic3r::format("%1$.2f", *heights.begin())));
    for (const PrintObject *object : print.objects())
        if (const std::set<double> heights{heights_of(*object, cut_cooling)}; !heights.empty())
            add(result, *object, Slic3r::format(_u8L("Cooling of combined layers: the chosen setting has no effect on "
                                                     "%1% layer(s), first at height %2% mm. Another object which does "
                                                     "not combine the same layers is printed with this one, so its "
                                                     "combined layers are not cooled as one."),
                                                heights.size(), Slic3r::format("%1$.2f", *heights.begin())));
    for (const PrintObject *object : print.objects())
        if (const std::set<double> heights{heights_of(*object, apart_cooling)}; !heights.empty())
            add(result, *object, Slic3r::format(_u8L("Cooling of combined layers: the chosen setting has no effect on "
                                                     "%1% layer(s), first at height %2% mm. 'Each layer on its own' is asked "
                                                     "at the heights of their combined group, by another object or by a "
                                                     "height range which ends inside it, so each layer of the group is "
                                                     "cooled on its own."),
                                                heights.size(), Slic3r::format("%1$.2f", *heights.begin())));
    for (const PrintObject *object : print.objects())
        if (const auto [layers, first]{count_layers(*object, 0, misses_a_bridge_pass)}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("Two-pass bridges: a bridge is printed in one pass on %1% layer(s), "
                                                     "first at height %2% mm. Half the layer height is below the minimum "
                                                     "layer height there, or the bridge of this layer cannot be split."),
                                                layers, Slic3r::format("%1$.2f", first)));
    for (const PrintObject *object : print.objects())
        if (const auto [layers, first]{count_layers(*object, 0,
                [&ordered](const Layer &layer) { return ramp_below_shortest(layer, ordered); })}; layers > 0)
            add(result, *object,
                Slic3r::format(_u8L("Hole walls: 'Continuous route: ramp length' is below 'Hole walls: "
                                    "shortest ramp' on %1% layer(s), first at height %2% mm. The ramps "
                                    "down to the walls of holes are as long as the shortest ramp there."),
                               layers, Slic3r::format("%1$.2f", first)));
    // The first layer of an object is never split: from the second on.
    for (const PrintObject *object : print.objects())
        if (const auto [layers, first]{count_layers(*object, 1, misses_an_external_pass)}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("External perimeter sub-layers: the external perimeter is printed "
                                                     "in fewer passes than asked on %1% layer(s), first at height "
                                                     "%2% mm. The layer is too thin for them there, or its wall cannot "
                                                     "be split: painting, interlocking, a virtual extruder, or walls of "
                                                     "several regions made together."),
                                                layers, Slic3r::format("%1$.2f", first)));
    // Numbers of the rotating seam set on an object or a height range. Those of the print settings are not
    // asked for: every print has values there.
    for (const PrintObject *object : print.objects()) {
        if (object->config().seam_position.value == spRotating)
            continue;
        const bool on_object{sets_rotation(object->set_keys())};
        const auto asks = [on_object](const Layer &layer) { return on_object || sets_rotation(layer.range_keys()); };
        if (const auto [layers, first]{count_layers(*object, 0, asks)}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("Seam rotation: the numbers set for the object or a height range "
                                                     "have no effect on %1% layer(s), first at height %2% mm, as "
                                                     "'Seam position' is not 'Rotating'."),
                                                layers, Slic3r::format("%1$.2f", first)));
    }
    add_arachne_3d_warnings(result, print);
    add_combine_warnings(result, print);
    add_taper_warnings(result, print);
    add_temperature_warnings(result, print);
    return result;
}

} // namespace Slic3r::GCode

#include "SettingsWarnings.hpp"

#include <algorithm>
#include <set>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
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

// Copies of an object with other rotations have the same text.
void add(std::vector<std::string> &result, const PrintObject &object, const std::string &text)
{
    std::string warning{object.model_object()->name + "\n" + text};
    if (std::find(result.begin(), result.end(), warning) == result.end())
        result.push_back(std::move(warning));
}

} // namespace

std::vector<std::string> settings_warnings(const Print &print,
                                           const std::vector<CombinedCoolingRequest> &overruled_cooling,
                                           const std::vector<CombinedCoolingRequest> &cut_cooling)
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
        if (const auto [layers, first]{count_layers(*object, 0, misses_a_bridge_pass)}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("Two-pass bridges: a bridge is printed in one pass on %1% layer(s), "
                                                     "first at height %2% mm. Half the layer height is below the minimum "
                                                     "layer height there, or the bridge of this layer cannot be split."),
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
        const bool on_object{sets_rotation(object->model_object()->config.keys())};
        const auto asks = [on_object](const Layer &layer) { return on_object || sets_rotation(layer.range_keys()); };
        if (const auto [layers, first]{count_layers(*object, 0, asks)}; layers > 0)
            add(result, *object, Slic3r::format(_u8L("Seam rotation: the numbers set for the object or a height range "
                                                     "have no effect on %1% layer(s), first at height %2% mm, as "
                                                     "'Seam position' is not 'Rotating'."),
                                                layers, Slic3r::format("%1$.2f", first)));
    }
    return result;
}

} // namespace Slic3r::GCode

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

// Copies of an object with other rotations have the same text.
void add(std::vector<std::string> &result, const PrintObject &object, const std::string &text)
{
    std::string warning{object.model_object()->name + "\n" + text};
    if (std::find(result.begin(), result.end(), warning) == result.end())
        result.push_back(std::move(warning));
}

} // namespace

std::vector<std::string> settings_warnings(const Print &print,
                                           const std::vector<CombinedCoolingRequest> &overruled_cooling)
{
    std::vector<std::string> result;
    for (const PrintObject *object : print.objects()) {
        // A height may hold several requests of the object: one for each of its levels.
        std::set<double> heights;
        for (const CombinedCoolingRequest &request : overruled_cooling)
            if (request.object == object)
                heights.insert(request.print_z);
        if (!heights.empty())
            add(result, *object, Slic3r::format(_u8L("Cooling of combined layers: 'Whole group time' gives way to "
                                                     "'Top layer sets speed' on %1% layer(s), first at height %2% mm. "
                                                     "Another object, or a height range which ends inside a combined "
                                                     "group, asks for it at that height."),
                                                heights.size(), Slic3r::format("%1$.2f", *heights.begin())));
    }
    for (const PrintObject *object : print.objects()) {
        size_t layers{0};
        double first{0.};
        for (const Layer *layer : object->layers())
            if (misses_a_bridge_pass(*layer) && layers++ == 0)
                first = layer->print_z;
        if (layers == 0)
            continue;
        add(result, *object, Slic3r::format(_u8L("Two-pass bridges: a bridge is printed in one pass on %1% layer(s), "
                                                 "first at height %2% mm. Half the layer height is below the minimum "
                                                 "layer height there, or the bridge of this layer cannot be split."),
                                            layers, Slic3r::format("%1$.2f", first)));
    }
    return result;
}

} // namespace Slic3r::GCode

#include "libslic3r/GCode/SeamOffsetPlan.hpp"

#include <algorithm>
#include <map>
#include <utility>

#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::Seams::Offset {

namespace {

// The beads of one level and the region of each.
struct Level
{
    std::vector<Bead> beads;
    std::vector<const PrintRegion *> regions;
};

// One entity of an island collection as the paths which are beads see it.
struct EntityPaths
{
    const ExtrusionLoop *loop{};
    std::vector<const ExtrusionPath *> paths;
};

EntityPaths bead_paths(const ExtrusionEntity &entity)
{
    EntityPaths result;
    const auto add = [&](const ExtrusionPath &path) {
        const std::optional<uint16_t> pass_index{path.attributes().pass_index};
        // Pass 0 is the foundation copy of a two-pass bridge.
        if (path.role().is_perimeter() && path.polyline.size() > 1 && !(pass_index && *pass_index == 0))
            result.paths.push_back(&path);
    };

    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        result.loop = loop;
        for (const ExtrusionPath &path : loop->paths)
            add(path);
    } else if (const auto *multi_path{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        for (const ExtrusionPath &path : multi_path->paths)
            add(path);
    } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}) {
        add(*path);
    }
    return result;
}

bool is_closed(const Linesf &lines)
{
    for (std::size_t i{0}; i < lines.size(); ++i)
        if (!lines[i].b.isApprox(lines[(i + 1) % lines.size()].a))
            return false;
    return true;
}

// The vertical extent of the paths of the beads of one level.
struct LevelHeights
{
    double z_high;
    double layer_height;

    double bottom_of(const ExtrusionPath &path) const
    {
        // A bridge carries the nozzle diameter as its height.
        const double height{
            path.role().is_bridge() ? std::min<double>(path.height(), layer_height) : double(path.height())};
        return z_high - height;
    }
};

std::size_t slice_of(const Layer &layer, const Point &point)
{
    for (std::size_t i{0}; i < layer.lslices.size(); ++i)
        if (layer.lslices[i].contains(point))
            return i;
    return layer.lslices.size();
}

// `slice_layer` is the layer which is planned, not necessarily the one which holds the entity.
Bead make_bead(
    const EntityPaths &entity, const LevelHeights &heights, const Layer &slice_layer, const bool prefer_clockwise
)
{
    Bead bead;
    Linesf lines;
    for (const ExtrusionPath *path : entity.paths) {
        const std::size_t span{bead.spans.size()};
        bead.spans.push_back(
            {double(path->width()), heights.bottom_of(*path), heights.z_high, path->role().is_bridge()}
        );
        bead.external = bead.external || path->role().is_external_perimeter();
        const Points &points{path->polyline.points};
        for (std::size_t i{1}; i < points.size(); ++i) {
            if (points[i - 1] == points[i])
                continue;
            lines.emplace_back(unscaled(points[i - 1]), unscaled(points[i]));
            bead.span_of_line.push_back(span);
            bead.length += (lines.back().b - lines.back().a).norm();
        }
        if (const std::optional<uint16_t> index{path->attributes().perimeter_index}; index)
            bead.perimeter_index = *index;
    }
    if (lines.empty())
        return bead;

    if (entity.loop != nullptr) {
        bead.contour_side = entity.loop->is_counter_clockwise();
        // Combining can remove a part of the paths of a loop.
        if (is_closed(lines)) {
            bead.loop = entity.loop;
            bead.flipped = prints_reversed(*entity.loop, prefer_clockwise);
        }
    }
    bead.slice_index = slice_of(slice_layer, entity.paths.front()->first_point());
    bead.lines = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
    return bead;
}

// Calls `function` with every entity of the collection which is not itself a collection.
template<class Function> void for_each_entity(const ExtrusionEntityCollection &collection, const Function &function)
{
    for (const ExtrusionEntity *entity : collection.entities) {
        if (const auto *child{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
            for_each_entity(*child, function);
        else
            function(*entity);
    }
}

void append_beads(
    Level &level,
    const ExtrusionEntityCollection &collection,
    const PrintRegion &region,
    const LevelHeights &heights,
    const Layer &layer,
    const bool prefer_clockwise
)
{
    for_each_entity(collection, [&](const ExtrusionEntity &entity) {
        Bead bead{make_bead(bead_paths(entity), heights, layer, prefer_clockwise)};
        if (bead.lines.get_lines().empty())
            return;
        level.beads.push_back(std::move(bead));
        level.regions.push_back(&region);
    });
}

// Adds the beads of the layers above which reach below the top of the layer.
void append_upper_beads(
    Level &level, const PrintObject &print_object, const std::size_t layer_index, const bool prefer_clockwise
)
{
    const Layer &layer{*print_object.layers()[layer_index]};
    const double reach{layer.print_z - EPSILON};
    // No combined bead is taller than the nozzle. A layer in between without a bead reaching down, as the
    // middle layer of a combine group, does not end the search.
    const std::vector<double> &nozzles{print_object.print()->config().nozzle_diameter.values};
    const double tallest{*std::max_element(nozzles.begin(), nozzles.end())};

    for (std::size_t i{layer_index + 1}; i < print_object.layer_count(); ++i) {
        const Layer &upper{*print_object.layers()[i]};
        if (upper.print_z - tallest >= reach)
            break;
        const LevelHeights heights{upper.print_z, upper.height};

        for (const LayerRegion *layerm : upper.regions()) {
            for_each_entity(layerm->perimeters(), [&](const ExtrusionEntity &entity) {
                const EntityPaths paths{bead_paths(entity)};
                if (std::none_of(paths.paths.begin(), paths.paths.end(), [&](const ExtrusionPath *path) {
                        return heights.bottom_of(*path) < reach;
                    }))
                    return;
                Bead bead{make_bead(paths, heights, layer, prefer_clockwise)};
                if (bead.lines.get_lines().empty())
                    return;
                bead.on_this_layer = false;
                level.beads.push_back(std::move(bead));
                level.regions.push_back(&layerm->region());
            });
        }
    }
}

Level main_level(const PrintObject &print_object, const std::size_t layer_index, const bool prefer_clockwise)
{
    const Layer &layer{*print_object.layers()[layer_index]};
    Level level;
    for (const LayerRegion *layerm : layer.regions())
        append_beads(
            level, layerm->perimeters(), layerm->region(), {layer.print_z, layer.height}, layer, prefer_clockwise
        );
    append_upper_beads(level, print_object, layer_index, prefer_clockwise);
    return level;
}

double sub_pass_top(const Layer &layer, const std::size_t pass)
{
    return layer.print_z - layer.height + double(pass + 1) * layer.height / double(layer.external_resolution());
}

// The externals of one external sub-layer with the internals of the layer. Empty without such externals.
Level sub_level(const Level &main, const Layer &layer, const std::size_t pass, const bool prefer_clockwise)
{
    Level level;
    const LevelHeights heights{sub_pass_top(layer, pass), layer.height};
    for (const LayerRegion *layerm : layer.regions())
        if (pass < layerm->external_sub_passes().size())
            append_beads(
                level, layerm->external_sub_passes()[pass], layerm->region(), heights, layer, prefer_clockwise
            );
    if (level.beads.empty())
        return level;

    for (std::size_t i{0}; i < main.beads.size(); ++i)
        if (!main.beads[i].external) {
            level.beads.push_back(main.beads[i]);
            level.regions.push_back(main.regions[i]);
        }
    return level;
}

using LayerSeams = std::vector<std::pair<const ExtrusionLoop *, boost::variant<Point, Scarf::Scarf>>>;

// Appends the seams of one level.
void plan_one_level(
    LayerSeams &seams,
    const Level &level,
    const std::size_t layer_index,
    const double z_low,
    const double z_high,
    const std::optional<std::size_t> sub_pass,
    const Settings &settings,
    const Callbacks &callbacks
)
{
    std::map<std::size_t, ExternalSeam> externals;
    std::map<std::size_t, boost::variant<Point, Scarf::Scarf>> method_seams;
    for (std::size_t i{0}; i < level.beads.size(); ++i) {
        const Bead &bead{level.beads[i]};
        if (!bead.external || bead.loop == nullptr || !bead.on_this_layer)
            continue;
        if (std::optional<MethodSeam> method{
                callbacks.method_seam(layer_index, bead, *level.regions[i], sub_pass)}) {
            externals.emplace(i, ExternalSeam{method->place, method->painted});
            method_seams.emplace(i, std::move(method->seam));
        }
    }

    const LevelPlan plan{plan_level(level.beads, externals, z_low, z_high, settings)};

    for (const Placement &placement : plan.placements) {
        const Bead &bead{level.beads[placement.bead]};
        // The internals of a sub-layer are printed on the main pass.
        if (sub_pass && !bead.external)
            continue;
        seams.emplace_back(
            bead.loop,
            placement.keep_method_seam ?
                std::move(method_seams.at(placement.bead)) :
                callbacks.finalize(layer_index, bead, *level.regions[placement.bead], placement.at)
        );
    }
}

} // namespace

SeamTable plan_object(
    const PrintObject &print_object,
    const Settings &settings,
    const Callbacks &callbacks,
    const std::function<void()> &throw_if_canceled
)
{
    const bool prefer_clockwise{print_object.print()->config().prefer_clockwise_movements.value};
    std::vector<LayerSeams> seams_per_layer(print_object.layer_count());

    tbb::parallel_for(
        tbb::blocked_range<std::size_t>(0, print_object.layer_count()),
        [&](const tbb::blocked_range<std::size_t> &range) {
            for (std::size_t i{range.begin()}; i < range.end(); ++i) {
                throw_if_canceled();
                const Layer &layer{*print_object.layers()[i]};
                const Level main{main_level(print_object, i, prefer_clockwise)};
                plan_one_level(
                    seams_per_layer[i], main, i, layer.print_z - layer.height, layer.print_z, std::nullopt,
                    settings, callbacks
                );

                for (std::size_t pass{0}; pass + 1 < layer.external_resolution(); ++pass) {
                    const Level level{sub_level(main, layer, pass, prefer_clockwise)};
                    if (level.beads.empty())
                        continue;
                    const double z_high{sub_pass_top(layer, pass)};
                    plan_one_level(
                        seams_per_layer[i], level, i, z_high - layer.height / double(layer.external_resolution()),
                        z_high, pass, settings, callbacks
                    );
                }
            }
        }
    );

    SeamTable table;
    for (LayerSeams &seams : seams_per_layer)
        for (auto &[loop, seam] : seams)
            table.emplace(loop, std::move(seam));
    return table;
}

std::vector<Bead> collect_beads(
    const PrintObject &print_object, const std::size_t layer_index, const bool prefer_clockwise
)
{
    return main_level(print_object, layer_index, prefer_clockwise).beads;
}

} // namespace Slic3r::Seams::Offset

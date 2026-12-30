///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Volume.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <utility>

#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r::Arachne3D2 {

double Line::length() const { return unscale<double>(this->polyline.length()); }

double Line::spacing() const
{
    // A round thread over air has no spacing of its own; a bead has its plastic divided by its height.
    const bool round_thread{this->role.is_bridge() && std::abs(this->width - this->height) < 1e-4f};
    return round_thread ? double(Flow::bridging_flow(this->width, 0.f).spacing()) :
                          this->mm3_per_mm / double(this->height);
}

namespace {

// What is known of a line from where it was found.
struct Found
{
    int               region{-1};
    int               island{-1};
    bool              fixed_order{false};
    bool              closed{false};
    bool              multi_path{false};
    ExtrusionLoopRole loop_role{elrDefault};
    int               entity{-1};
    bool              acts{true};
};

void add_path(const ExtrusionPath &path, const Found &found, std::vector<Line> &lines)
{
    // Combining of inner walls leaves the paths it moved to a higher layer without geometry.
    if (path.polyline.size() < 2)
        return;
    Line line;
    line.polyline        = path.polyline;
    line.width           = path.width();
    line.height          = path.height();
    line.mm3_per_mm      = path.mm3_per_mm();
    line.role            = path.role();
    line.perimeter_index = path.attributes().perimeter_index;
    line.pass_index      = path.attributes().pass_index;
    line.overhang_attributes = path.attributes().overhang_attributes;
    line.maybe_self_crossing = path.attributes().maybe_self_crossing;
    line.entity          = found.entity;
    line.multi_path      = found.multi_path;
    line.loop_role       = found.loop_role;
    line.region          = found.region;
    line.island          = found.island;
    line.closed          = found.closed;
    line.fixed_order     = found.fixed_order || path.attributes().pass_index.has_value();
    line.fixed_direction = !path.can_reverse();
    line.acts            = found.acts;
    lines.emplace_back(std::move(line));
}

// The paths of a loop, multi-path or path.
std::vector<const ExtrusionPath *> paths_of(const ExtrusionEntity &entity)
{
    std::vector<const ExtrusionPath *> out;
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        for (const ExtrusionPath &path : loop->paths)
            out.push_back(&path);
    } else if (const auto *multi_path = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        for (const ExtrusionPath &path : multi_path->paths)
            out.push_back(&path);
    } else if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
        out.push_back(path);
    }
    return out;
}

// `keeps_order`: a collection which may not be sorted prescribes the turn of its lines. This holds for fills
// (monotonic lines, bridges). The order of the walls is that of the settings, not of one line. A loop, multi-path or
// path without any line (add_path()) is not listed.
void collect(const ExtrusionEntity &entity, EntityAt at, const bool keeps_order, std::vector<EntityAt> &out)
{
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
        at.fixed_order = at.fixed_order || (keeps_order && collection->no_sort);
        for (const ExtrusionEntity *child : collection->entities)
            collect(*child, at, keeps_order, out);
        return;
    }
    const std::vector<const ExtrusionPath *> paths{paths_of(entity)};
    if (std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath *path) { return path->polyline.size() >= 2; })) {
        at.entity = &entity;
        out.push_back(at);
    }
}

// The lines of one loop, multi-path or path, which gets the next number of the layer.
void add_entity(const ExtrusionEntity &entity, Found found, Layer &layer)
{
    found.entity = layer.entities;
    const size_t before{layer.lines.size()};
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        found.closed    = true;
        found.loop_role = loop->loop_role();
        for (const ExtrusionPath &path : loop->paths)
            add_path(path, found, layer.lines);
    } else if (const auto *multi_path = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        found.multi_path = true;
        for (const ExtrusionPath &path : multi_path->paths)
            add_path(path, found, layer.lines);
    } else if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
        add_path(*path, found, layer.lines);
    }
    if (layer.lines.size() > before)
        ++layer.entities;
}

// The island which holds `point`, or the nearest one; -1 where the layer has none.
int island_at(const std::vector<Island> &islands, const Point &point)
{
    int    nearest{-1};
    double nearest_distance{std::numeric_limits<double>::max()};
    for (size_t index{0}; index < islands.size(); ++index) {
        if (islands[index].outline.contains(point))
            return int(index);
        const double distance{(islands[index].outline.point_projection(point) - point).cast<double>().norm()};
        if (distance < nearest_distance) {
            nearest          = int(index);
            nearest_distance = distance;
        }
    }
    return nearest;
}

} // namespace

std::vector<EntityAt> entities_of(const Slic3r::Layer &source)
{
    std::vector<EntityAt> out;
    const size_t region_count{source.regions().size()};
    // Which island each entity of each region belongs to.
    std::vector<std::vector<int>> wall_islands(region_count), fill_islands(region_count);
    for (size_t region{0}; region < region_count; ++region) {
        wall_islands[region].assign(source.regions()[region]->perimeters().entities.size(), -1);
        fill_islands[region].assign(source.regions()[region]->fills().entities.size(), -1);
    }
    for (size_t slice{0}; slice < source.lslices_ex.size(); ++slice)
        for (const LayerIsland &island : source.lslices_ex[slice].islands) {
            for (const uint32_t index : island.perimeters)
                wall_islands[island.perimeters.region()][index] = int(slice);
            for (const LayerExtrusionRange &range : island.fills)
                for (const uint32_t index : range)
                    fill_islands[range.region()][index] = int(slice);
        }

    for (size_t region{0}; region < region_count; ++region) {
        const LayerRegion &layer_region{*source.regions()[region]};
        EntityAt           at;
        at.region = int(region);
        for (const bool fill : {false, true}) {
            const ExtrusionEntityCollection &of{fill ? layer_region.fills() : layer_region.perimeters()};
            at.fill = fill;
            for (size_t index{0}; index < of.entities.size(); ++index) {
                at.collection = dynamic_cast<const ExtrusionEntityCollection *>(of.entities[index]);
                at.island     = (fill ? fill_islands : wall_islands)[region][index];
                collect(*of.entities[index], at, fill, out);
            }
        }
        at.fill       = false;
        at.collection = nullptr;
        at.island     = -1;
        for (const ExtrusionEntityCollection &sub_pass : layer_region.external_sub_passes())
            for (const ExtrusionEntity *entity : sub_pass.entities)
                collect(*entity, at, false, out);
    }
    return out;
}

namespace {

void read_lines(const Slic3r::Layer &source, Layer &layer)
{
    for (const EntityAt &at : entities_of(source)) {
        Found found;
        found.region      = at.region;
        found.island      = at.island;
        found.fixed_order = at.fixed_order;
        found.acts        = source.regions()[at.region]->region().config().arachne_3d2_in_range.value;
        const size_t before{layer.lines.size()};
        add_entity(*at.entity, found, layer);
        // An entity which no island lists is put where its first point lies.
        if (found.island < 0 && layer.lines.size() > before) {
            const int island{island_at(layer.islands, layer.lines[before].polyline.first_point())};
            for (size_t index{before}; index < layer.lines.size(); ++index)
                layer.lines[index].island = island;
        }
    }
}

std::optional<PartKind> kind_of(const Line &line)
{
    const ExtrusionRole role{line.role};
    if (role == ExtrusionRole::Ironing)
        return std::nullopt;
    if (role.is_support())
        return role.is_support_interface() ? PartKind::SupportInterface : PartKind::Support;
    if (role.is_perimeter()) {
        const bool face{line.perimeter_index ? *line.perimeter_index == 0 : role.is_external()};
        return face ? PartKind::Face : PartKind::Wall;
    }
    if (role == ExtrusionRole::GapFill)
        return PartKind::Wall;
    if (role.is_bridge())
        return PartKind::Bridge;
    if (role == ExtrusionRole::TopSolidInfill)
        return PartKind::Top;
    if (role.is_solid_infill())
        return PartKind::Solid;
    if (role.is_sparse_infill())
        return PartKind::Sparse;
    return std::nullopt;
}

bool leaves(const Polyline &polyline, const Polygons &ground, const BoundingBox &bbox)
{
    BoundingBox around{bbox};
    around.offset(SCALED_EPSILON);
    return !diff_pl(polyline, ClipperUtils::clip_clipper_polygons_with_subject_bbox(ground, around)).empty();
}

// The slices of a layer, a hair wider: a line along the border does not leave them.
Polygons ground_of(const Slic3r::Layer *layer)
{
    return layer == nullptr ? Polygons{} : to_polygons(offset_ex(layer->lslices, float(scale_(0.001))));
}

void mark_lines(const Slic3r::Layer &source, Layer &layer)
{
    const Polygons below{ground_of(source.lower_layer)};
    const Polygons above{ground_of(source.upper_layer)};
    for (Line &line : layer.lines) {
        line.face    = line.role.is_perimeter() && kind_of(line) == PartKind::Face;
        line.bridge  = line.role.is_bridge();
        line.ironing = line.role == ExtrusionRole::Ironing;
        const BoundingBox bbox{line.polyline.bounding_box()};
        line.over_air = source.lower_layer != nullptr && leaves(line.polyline, below, bbox);
        line.top      = line.role == ExtrusionRole::TopSolidInfill || source.upper_layer == nullptr ||
            (line.role.is_perimeter() && leaves(line.polyline, above, bbox));
        if (!line.role.is_perimeter() || line.island < 0)
            continue;
        const ExPolygon &outline{layer.islands[line.island].outline};
        const Point      point{line.polyline.points[line.polyline.size() / 2]};
        const auto distance = [&point](const Polygon &ring) {
            return (ring.point_projection(point) - point).cast<double>().norm();
        };
        const double to_contour{distance(outline.contour)};
        line.hole = std::any_of(outline.holes.begin(), outline.holes.end(),
            [&](const Polygon &hole) { return distance(hole) < to_contour; });
    }
}

void make_parts(Layer &layer)
{
    // All wall paths of one loop of the slicer lie in one part, of the height of its paths without bridge role: a round
    // thread over air is as high as the nozzle, and no loop is cut at such a stretch.
    std::vector<double> wall_height(layer.entities, 0.);
    for (const Line &line : layer.lines)
        if (line.role.is_perimeter() && !line.role.is_bridge() && wall_height[line.entity] == 0.)
            wall_height[line.entity] = line.height;

    // By kind first: in that order the parts keep the ground.
    using Key = std::tuple<PartKind, int /* island */, long long /* height in nm */, bool /* acts */>;
    std::map<Key, std::vector<size_t>> groups;
    for (size_t index{0}; index < layer.lines.size(); ++index) {
        const Line                   &line{layer.lines[index]};
        const std::optional<PartKind> kind{kind_of(line)};
        if (!kind)
            continue;
        // The passes of a face or of a bridge lie on each other and make one bead of the layer's height.
        double height{line.height};
        if (*kind == PartKind::Face || *kind == PartKind::Bridge)
            height = layer.height;
        else if (line.role.is_perimeter())
            height = wall_height[line.entity] > 0. ? wall_height[line.entity] : layer.height;
        groups[{*kind, line.island, std::llround(height * 1e6), line.acts}].push_back(index);
    }

    std::map<int /* island */, ExPolygons> taken;
    for (auto &[key, lines] : groups) {
        const auto &[kind, island, height, acts]{key};
        Polygons covered;
        for (const size_t index : lines) {
            // The ground a line covers: its spacing wide, as the slicer counts a filled area.
            polygons_append(covered, offset(layer.lines[index].polyline, float(scale_(0.5 * layer.lines[index].spacing()))));
            layer.lines[index].part = int(layer.parts.size());
        }
        const ExPolygons joined{union_ex(covered)};
        ExPolygons      &ground{taken[island]};
        Part             part;
        part.kind   = kind;
        part.island = island;
        part.acts   = acts;
        part.height = double(height) * 1e-6;
        part.area   = ground.empty() ? joined : diff_ex(joined, ground);
        part.need   = area(part.area) * sqr(SCALING_FACTOR) * part.height;
        part.lines  = std::move(lines);
        append(ground, joined);
        ground = union_ex(ground);
        layer.parts.emplace_back(std::move(part));
    }
}

Layer object_layer(const PrintObject &object, const size_t index)
{
    const Slic3r::Layer &source{*object.layers()[index]};
    Layer                layer;
    layer.print_z      = source.print_z;
    layer.height       = source.height;
    layer.object_layer = int(index);
    for (const ExPolygon &outline : source.lslices)
        layer.islands.push_back({outline, {}, {}});
    read_lines(source, layer);
    mark_lines(source, layer);
    ExPolygons fill_area;
    for (const LayerRegion *region : source.regions()) {
        append(layer.fill_surfaces, region->fill_surfaces().surfaces);
        append(fill_area, region->fill_expolygons());
    }
    layer.fill_area = union_ex(fill_area);
    return layer;
}

void add_support(const SupportLayer &source, Layer &layer)
{
    std::vector<EntityAt> entities;
    for (const ExtrusionEntity *entity : source.support_fills.entities)
        collect(*entity, {}, false, entities);
    for (const EntityAt &at : entities)
        add_entity(*at.entity, Found{}, layer);
}

// The islands of the object layers next to each other which lie on one another. Which pairs: as the layers have
// them. How much: counted here, because the area of a layer's link adds the holes of the overlap instead of taking
// them away (Layer.cpp, connect_layer_slices()).
void link_islands(const PrintObject &object, Volume &volume)
{
    std::vector<int> at(object.layers().size(), -1);
    for (size_t index{0}; index < volume.layers.size(); ++index)
        if (volume.layers[index].object_layer >= 0)
            at[volume.layers[index].object_layer] = int(index);
    const auto overlap = [](const ExPolygon &upper, const ExPolygon &lower) {
        return area(intersection_ex(ExPolygons{upper}, ExPolygons{lower})) * sqr(SCALING_FACTOR);
    };
    for (size_t index{0}; index < object.layers().size(); ++index) {
        const Slic3r::Layer &source{*object.layers()[index]};
        Layer               &layer{volume.layers[at[index]]};
        for (size_t slice{0}; slice < source.lslices_ex.size() && slice < layer.islands.size(); ++slice) {
            if (index > 0)
                for (const LayerSlice::Link &link : source.lslices_ex[slice].overlaps_below)
                    layer.islands[slice].below.push_back({at[index - 1], link.slice_idx,
                        overlap(layer.islands[slice].outline, volume.layers[at[index - 1]].islands[link.slice_idx].outline)});
            if (index + 1 < object.layers().size())
                for (const LayerSlice::Link &link : source.lslices_ex[slice].overlaps_above)
                    layer.islands[slice].above.push_back({at[index + 1], link.slice_idx,
                        overlap(layer.islands[slice].outline, volume.layers[at[index + 1]].islands[link.slice_idx].outline)});
        }
    }
}

} // namespace

std::shared_ptr<const Volume> make_volume(const PrintObject &object, const std::function<void()> &throw_if_canceled)
{
    auto volume{std::make_shared<Volume>()};
    volume->layers.resize(object.layers().size());
    tbb::parallel_for(tbb::blocked_range<size_t>(0, object.layers().size()),
        [&](const tbb::blocked_range<size_t> &range) {
            for (size_t index{range.begin()}; index < range.end(); ++index) {
                throw_if_canceled();
                volume->layers[index] = object_layer(object, index);
            }
        });

    // Support layers: into the object layer at the same height, else a layer of their own.
    std::vector<Layer> supports_only;
    size_t             next{0};
    for (const SupportLayer *support : object.support_layers()) {
        throw_if_canceled();
        if (support->support_fills.empty())
            continue;
        while (next < volume->layers.size() && volume->layers[next].print_z < support->print_z - EPSILON)
            ++next;
        if (next < volume->layers.size() && std::abs(volume->layers[next].print_z - support->print_z) <= EPSILON) {
            add_support(*support, volume->layers[next]);
        } else {
            Layer layer;
            layer.print_z = support->print_z;
            layer.height  = support->height;
            add_support(*support, layer);
            supports_only.emplace_back(std::move(layer));
        }
    }
    for (Layer &layer : supports_only)
        volume->layers.emplace_back(std::move(layer));
    std::stable_sort(volume->layers.begin(), volume->layers.end(),
        [](const Layer &lower, const Layer &upper) { return lower.print_z < upper.print_z; });

    tbb::parallel_for(tbb::blocked_range<size_t>(0, volume->layers.size()),
        [&](const tbb::blocked_range<size_t> &range) {
            for (size_t index{range.begin()}; index < range.end(); ++index) {
                throw_if_canceled();
                make_parts(volume->layers[index]);
            }
        });
    link_islands(object, *volume);
    return volume;
}

} // namespace Slic3r::Arachne3D2

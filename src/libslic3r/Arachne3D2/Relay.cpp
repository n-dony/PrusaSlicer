///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Relay.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "Lanes.hpp"
#include "Selection.hpp"
#include "Volume.hpp"
#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/JoinedPath/Reasons.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteMaterial.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r::Arachne3D2 {

namespace Routes = GCode::Routes;
using GCode::SmoothPath;
using GCode::SmoothPathCache;
using GCode::ExtrusionOrder::SliceExtrusions;
using GCode::JoinedPath::Kind;
using GCode::JoinedPath::LayerPath;
using GCode::JoinedPath::name_of;
using GCode::JoinedPath::Piece;
using GCode::JoinedPath::Reason;
using GCode::JoinedPath::Way;

namespace {

const double     SeamMerge{scaled<double>(0.0015)}; // as the export splits a loop
constexpr double Touching{1000.};                  // scaled: 1 um, the step of the G-code

// The islands of a layer are its slices, as in the volume.
struct IslandInfo
{
    std::optional<Reason>    refused;      // why it is printed as the normal print has it; none: it is ordered
    std::vector<std::size_t> walls, fills; // lanes of the layer
    bool                     infill{false}; // it has infill: its walls are printed in laps
    bool                     later{false};  // infill of it is printed with a later layer (infill combination)
    bool empty() const { return walls.empty() && fills.empty(); }
    bool ordered() const { return !empty() && !refused; }
};

struct LayerInfo
{
    const PrintObject   *object{nullptr};
    const Slic3r::Layer *source{nullptr};
    std::size_t          index{0}; // into Volume::layers and Lanes::layers
    std::vector<IslandInfo> islands;
    std::vector<EntityAt>   at; // by lane: the slicer's entity it copies, and where that is
    // Of the slicer's wall entities: their lane and their island.
    std::unordered_map<const ExtrusionEntity *, std::size_t> lane_of, slice_of;
};

// What is told of one object.
struct Counts
{
    std::set<double>    layers; // print z of the ordered ones
    std::size_t         islands{0};
    std::map<Reason, std::pair<std::set<double>, std::size_t>> refused; // layers and islands
    double              kept{0.}; // mm of lanes
    std::map<std::string, std::set<double>> unread; // label of a setting, layers
    std::map<std::string, std::set<double>> unread_laps; // of the inner seams, on the layers with walls in laps
    std::map<Reason, std::set<std::tuple<double, int, int>>> full; // rows at full height: z, island, ring
    std::map<Reason, std::size_t> stops;
    std::set<double>    far; // layers on which a move between two laps retracts
    // Walls without infill of their own which are no thin walls, as their infill comes with a later layer.
    std::size_t         later_islands{0};
    std::set<double>    later_layers;
};

std::vector<const ExtrusionPath *> paths_of(const ExtrusionEntity &entity)
{
    std::vector<const ExtrusionPath *> out;
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        for (const ExtrusionPath &path : loop->paths)
            out.push_back(&path);
    } else if (const auto *multi_path{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        for (const ExtrusionPath &path : multi_path->paths)
            out.push_back(&path);
    } else {
        out.push_back(&dynamic_cast<const ExtrusionPath &>(entity));
    }
    return out;
}

double length_of(const ExtrusionEntity &entity) // mm
{
    double length{0.};
    for (const ExtrusionPath *path : paths_of(entity))
        length += unscale<double>(path->polyline.length());
    return length;
}

// The points of a loop or an open line, one after the other.
Points points_of(const ExtrusionEntity &entity)
{
    Points out;
    for (const ExtrusionPath *path : paths_of(entity))
        for (const Point &point : path->polyline.points)
            if (out.empty() || out.back() != point)
                out.push_back(point);
    return out;
}

// Whether a fill line of `entity`, on a layer at `top` mm, reaches down below `below` mm and crosses `area`. Bridges are
// round and tall without holding the infill of a lower layer.
bool reaches_down(const ExtrusionEntity &entity, const double top, const double below, const ExPolygons &area)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)})
        return std::any_of(collection->entities.begin(), collection->entities.end(),
            [&](const ExtrusionEntity *of) { return reaches_down(*of, top, below, area); });
    const ExtrusionRole role{entity.role()};
    if (!role.is_infill() || role.is_bridge())
        return false;
    const std::vector<const ExtrusionPath *> paths{paths_of(entity)};
    return std::any_of(paths.begin(), paths.end(), [&](const ExtrusionPath *path) {
        return top - path->height() < below - EPSILON && !intersection_pl(path->polyline, area).empty();
    });
}

// Whether infill of the layer `index` of `object` inside `area` is printed with a later layer (infill combination): a
// line of one, as tall as to reach down into this layer, crosses the area. `tallest`: the height of the tallest line.
bool infill_comes_later(const PrintObject &object, const std::size_t index, const ExPolygons &area, const double tallest)
{
    const double print_z{object.layers()[index]->print_z};
    for (std::size_t up{index + 1}; up < object.layers().size() && object.layers()[up]->print_z < print_z + tallest; ++up)
        for (const LayerRegion *region : object.layers()[up]->regions())
            if (reaches_down(region->fills(), object.layers()[up]->print_z, print_z, area))
                return true;
    return false;
}

// The extruder of a line, from 0, as LayerTools::extruder() chooses it.
unsigned int extruder_of(const PrintRegion &region, const bool fill, const ExtrusionRole role)
{
    const int one_based{fill && role.is_infill() ?
        (role.is_solid_infill() ? region.config().solid_infill_extruder.value : region.config().infill_extruder.value) :
        region.config().perimeter_extruder.value};
    return one_based <= 0 ? 0u : unsigned(one_based - 1);
}

double flat_of(const Print &print, const PrintRegion &region)
{
    return print.config().nozzle_flat_diameter.get_at(extruder_of(region, false, ExtrusionRole::Perimeter));
}

double margin_of(const Print &print, const PrintRegion &region)
{
    return print.config().nozzle_flat_margin.get_at(extruder_of(region, false, ExtrusionRole::Perimeter));
}

// The segments of a lane, mm, as material which stands at `top_z`.
void add_finished(std::vector<Routes::FinishedLine> &out, const ExtrusionEntity &entity, const double top_z,
    const Routes::Material material = Routes::Material::Wall)
{
    for (const ExtrusionPath *path : paths_of(entity))
        for (std::size_t i{1}; i < path->polyline.size(); ++i)
            out.push_back({unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]), path->width(),
                top_z, material});
}

// The segments of a line which is laid in the lower half of its layer.
void add_lowered(std::vector<Routes::LoweredSegment> &out, const ExtrusionEntity &entity, const double print_z)
{
    for (const ExtrusionPath *path : paths_of(entity))
        for (std::size_t i{1}; i < path->polyline.size(); ++i)
            out.push_back({unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]),
                print_z - path->height() / 2.});
}

// The point of a loop `shift` mm further along it than the place nearest to `anchor`; back where `shift` is below 0.
Point start_on(const ExtrusionLoop &loop, const Point &anchor, const double shift)
{
    Points points{points_of(loop)};
    if (points.size() < 2)
        return anchor;
    if (points.front() != points.back())
        points.push_back(points.front());
    double length{0.}, at{0.}, nearest{std::numeric_limits<double>::max()};
    for (std::size_t i{1}; i < points.size(); ++i) {
        const Vec2d  from{points[i - 1].cast<double>()};
        const Vec2d  way{points[i].cast<double>() - from};
        const double segment{way.norm()};
        const double share{segment > 0. ? std::clamp((anchor.cast<double>() - from).dot(way) / (segment * segment), 0., 1.) : 0.};
        const double distance{(from + share * way - anchor.cast<double>()).norm()};
        if (distance < nearest) {
            nearest = distance;
            at      = length + share * segment;
        }
        length += segment;
    }
    if (!(length > 0.))
        return anchor;
    double place{std::fmod(at + scaled<double>(shift), length)};
    if (place < 0.)
        place += length;
    for (std::size_t i{1}; i < points.size(); ++i) {
        const Vec2d  from{points[i - 1].cast<double>()};
        const Vec2d  way{points[i].cast<double>() - from};
        const double segment{way.norm()};
        if (place <= segment && segment > 0.)
            return (from + way * (place / segment)).cast<coord_t>();
        place -= segment;
    }
    return points.back();
}

Point first_of(const SmoothPath &path) { return path.front().path.front().point; }
Point last_of(const SmoothPath &path) { return path.back().path.back().point; }

// One wall row of an island: the outline or one hole, with the lines behind it.
struct Row
{
    int                      island{-1};
    int                      face{Lane::Outline};
    std::vector<std::size_t> faces, inner; // lanes; inner: the deepest first
    std::vector<Linef>       lines;        // of all of them, mm
    BoundingBoxf             box;
    double                   width{0.};    // mm, of the widest
};

// Whether a line of one row comes within `limit` mm of a line of the other.
bool near_each_other(const Row &a, const Row &b, const double limit)
{
    if (a.lines.empty() || b.lines.empty() || a.box.min.x() > b.box.max.x() + limit ||
        b.box.min.x() > a.box.max.x() + limit || a.box.min.y() > b.box.max.y() + limit ||
        b.box.min.y() > a.box.max.y() + limit)
        return false;
    // Without a crossing the nearest places include an end of a segment of one of them.
    const auto reaches = [limit](const std::vector<Linef> &of, const std::vector<Linef> &from) {
        const AABBTreeLines::LinesDistancer<Linef> tree{of};
        return std::any_of(from.begin(), from.end(), [&](const Linef &line) {
            return tree.distance_from_lines<false>(line.a) < limit || tree.distance_from_lines<false>(line.b) < limit;
        });
    };
    return reaches(a.lines, b.lines) || reaches(b.lines, a.lines);
}

std::size_t root_of(std::vector<std::size_t> &parents, std::size_t index)
{
    while (parents[index] != index)
        index = parents[index] = parents[parents[index]];
    return index;
}

// What a piece of the path to be written is, beside what the writer needs.
struct Note
{
    bool        copied{false}; // as the normal print has it, in an island which is not ordered
    int         island{-1};
    int         row{-1};       // of a wall; -1: none
    int         lane{-1};
    bool        lap{false};    // of a row printed in laps
    bool        apart{false};  // a pass which the writer prints before all else (two-pass bridge)
};

struct Judged
{
    bool                  laps{false};
    std::optional<Reason> why; // where the row has laps to print and prints them at full height
};

} // namespace

struct Relay::State
{
    const Print *print{nullptr};
    SmoothPathCache::InterpolationParameters fit{};
    std::map<const Slic3r::Layer *, LayerInfo> layers; // those with an ordered island
    std::unordered_set<const ExtrusionEntity *> orders;
    std::map<const PrintObject *, Counts> counts;
    std::unique_ptr<Routes::FinishedMaterial> finished; // made when a low lap is first judged

    void read(const Routes::Planner &routes, const PrintObject &object, const Volume &volume, const Lanes &lanes,
        std::size_t index);
};

void Relay::State::read(const Routes::Planner &routes, const PrintObject &object, const Volume &volume,
    const Lanes &lanes, const std::size_t index)
{
    const Arachne3D2::Layer &layer{volume.layers[index]};
    const LayerLanes        &of_layer{lanes.layers[index]};
    const Slic3r::Layer     &source{*object.layers()[layer.object_layer]};
    const double             print_z{source.print_z};

    LayerInfo info;
    info.object = &object;
    info.source = &source;
    info.index  = index;
    info.islands.resize(layer.islands.size());
    const std::vector<EntityAt> entities{entities_of(source)};
    for (std::size_t l{0}; l < of_layer.lanes.size(); ++l) {
        const Lane     &lane{of_layer.lanes[l]};
        const Line     &first{layer.lines[lane.lines.front()]};
        // Supports are no lines of the object's layer.
        const EntityAt  at{first.region < 0 ? EntityAt{} : entities.at(first.entity)};
        info.at.push_back(at);
        // What no island lists is not printed by the normal print either; ironing stays where that has it.
        if (lane.island < 0 || at.island != lane.island || lane.role == ExtrusionRole::Ironing)
            continue;
        IslandInfo &island{info.islands[lane.island]};
        if (at.fill) {
            island.fills.push_back(l);
            island.infill = island.infill || lane.role.is_infill();
        } else {
            island.walls.push_back(l);
            if (!info.lane_of.emplace(at.entity, l).second)
                throw Slic3r::SlicingError("Arachne3D\xC2\xB2: a wall of " + object.model_object()->name +
                    " is not one lane, so the walls cannot be ordered whole.");
            info.slice_of.emplace(at.entity, std::size_t(lane.island));
        }
    }

    // Where the path is switched off. A part or a modifier whose other settings are equal has no walls and no infill of
    // its own: another region holds them. So the area tells, not only the region of a line.
    ExPolygons switched_off;
    for (const LayerRegion *region : source.regions())
        if (!region->region().config().arachne_3d2_in_range.value)
            append(switched_off, to_expolygons(region->slices().surfaces));
    switched_off = offset_ex(switched_off, -scaled<float>(0.01)); // a border in common is no overlap

    // A thin wall: walls without infill (gap fill is none), on this layer and with no later one. Where selected it is
    // left to the normal print, with its continuous route, its walls of holes and the joins of its layer changes.
    const bool keep_thin{object.config().arachne_3d2_keep_thin_walls.value};
    // Where infill of this layer may be printed with a later one: combine_infill() leaves a void there, and nothing
    // else does. No line of a combination is taller than the nozzle is wide.
    ExPolygons voids;
    for (const LayerRegion *region : source.regions())
        append(voids, to_expolygons(region->fill_surfaces().filter_by_type(stInternalVoid)));
    const std::vector<double> &nozzles{print->config().nozzle_diameter.values};
    const double tallest{*std::max_element(nozzles.begin(), nozzles.end()) + EPSILON};
    for (std::size_t s{0}; s < info.islands.size(); ++s) {
        IslandInfo &island{info.islands[s]};
        if (island.empty())
            continue;
        std::set<unsigned int> extruders;
        bool off{false}, sub_passes{false}, wiped{false};
        for (const std::vector<std::size_t> *of : {&island.walls, &island.fills})
            for (const std::size_t l : *of) {
                const LayerRegion &region_layer{*source.regions()[info.at[l].region]};
                const PrintRegion &region{region_layer.region()};
                off = off || !region.config().arachne_3d2_in_range.value;
                extruders.insert(extruder_of(region, info.at[l].fill, of_layer.lanes[l].role));
                sub_passes = sub_passes || !region_layer.external_sub_passes().empty();
                wiped = wiped || (print->has_wipe_tower() && (object.config().wipe_into_objects.value ||
                    (info.at[l].fill && region.config().wipe_into_infill.value)));
            }
        off = off || (!switched_off.empty() &&
            !intersection_ex(ExPolygons{layer.islands[s].outline}, switched_off).empty());
        // A void alone is not enough: room which no infill line reaches stays without.
        if (keep_thin && !island.walls.empty() && !island.infill && !voids.empty())
            if (const ExPolygons area{intersection_ex(ExPolygons{layer.islands[s].outline}, voids)}; !area.empty())
                island.later = infill_comes_later(object, std::size_t(layer.object_layer), area, tallest);
        if (layer.object_layer == 0)
            island.refused = Reason::FirstOrLast;
        else if (off)
            island.refused = Reason::RangeBorder;
        else if (extruders.size() > 1 || sub_passes || wiped)
            island.refused = Reason::OtherFirst;
        else if (keep_thin && !island.walls.empty() && !island.infill && !island.later)
            island.refused = Reason::ThinWallLeft;
    }

    // Islands which share one order of Half height are ordered together or not at all (audit 072, note 1).
    std::map<const std::vector<Routes::PrintedLine> *, std::set<std::size_t>> shared;
    for (std::size_t s{0}; s < info.islands.size(); ++s)
        for (const std::vector<std::size_t> *of : {&info.islands[s].walls, &info.islands[s].fills})
            for (const std::size_t l : *of)
                if (const auto *order{routes.order_of(info.at[l].collection)})
                    shared[order].insert(s);
    for (bool again{true}; again;) {
        again = false;
        for (const auto &[order, islands] : shared) {
            const auto refused{std::find_if(islands.begin(), islands.end(),
                [&info](const std::size_t s) { return info.islands[s].refused.has_value(); })};
            if (refused == islands.end())
                continue;
            for (const std::size_t s : islands)
                if (!info.islands[s].refused) {
                    // An island with infill is no thin wall itself: it is told as the one beside it.
                    const Reason why{*info.islands[*refused].refused};
                    info.islands[s].refused = why == Reason::ThinWallLeft &&
                        (info.islands[s].infill || info.islands[s].later) ? Reason::BesideThinWall : why;
                    again = true;
                }
        }
    }

    // The lowered moves of an island which keeps its route were planned for the order that route has. An island beside
    // them is left in that order too (audit 072, note 2).
    for (bool again{true}; again;) {
        again = false;
        std::vector<Routes::LoweredSegment> lowered;
        std::set<const std::vector<Routes::PrintedLine> *> seen;
        for (const IslandInfo &island : info.islands)
            if (island.refused)
                for (const std::size_t l : island.walls)
                    if (const auto *order{routes.order_of(info.at[l].collection)}; order && seen.insert(order).second)
                        for (const Routes::PrintedLine &line : *order)
                            if (line.part == Routes::Part::Lower)
                                add_lowered(lowered, *line.entity, print_z);
        if (lowered.empty())
            break;
        for (IslandInfo &island : info.islands) {
            if (!island.ordered() || island.walls.empty())
                continue;
            std::vector<Routes::FinishedLine> own;
            for (const std::vector<std::size_t> *of : {&island.walls, &island.fills})
                for (const std::size_t l : *of)
                    add_finished(own, *of_layer.lanes[l].entity, print_z);
            const PrintRegion &region{source.regions()[info.at[island.walls.front()].region]->region()};
            if (Routes::too_close(lowered, own, flat_of(*print, region), margin_of(*print, region)).materials != 0) {
                island.refused = Reason::LowNear;
                again          = true;
            }
        }
    }

    // An entry of the slicer's walls or fills which is ordered is ordered whole: a line of it which is no lane of its
    // island would be printed by nothing (audit 072, note 5).
    std::unordered_set<const ExtrusionEntity *> taken;
    std::unordered_set<const ExtrusionEntityCollection *> taken_whole;
    for (const IslandInfo &island : info.islands)
        if (island.ordered())
            for (const std::vector<std::size_t> *of : {&island.walls, &island.fills})
                for (const std::size_t l : *of) {
                    taken.insert(info.at[l].entity);
                    if (info.at[l].collection != nullptr)
                        taken_whole.insert(info.at[l].collection);
                }
    for (const EntityAt &at : entities)
        if (at.collection != nullptr && taken_whole.count(at.collection) > 0 && taken.count(at.entity) == 0) {
            std::ostringstream text;
            text << "Arachne3D\xC2\xB2: of " << object.model_object()->name << " on the layer at " << std::fixed
                 << std::setprecision(2) << print_z << " mm the " << (at.fill ? "infill" : "wall")
                 << " is not wholly in the lanes of one island, so it cannot be ordered.";
            throw Slic3r::SlicingError(text.str());
        }

    // What is told, and what is ordered.
    Counts &told{counts[&object]};
    bool    any{false};
    for (const IslandInfo &island : info.islands) {
        if (island.empty())
            continue;
        if (island.refused) {
            auto &[layers_, islands]{told.refused[*island.refused]};
            layers_.insert(print_z);
            ++islands;
            continue;
        }
        any = true;
        ++told.islands;
        told.layers.insert(print_z);
        if (keep_thin && !island.walls.empty() && !island.infill && island.later) {
            ++told.later_islands;
            told.later_layers.insert(print_z);
        }
        std::set<int> regions;
        for (const std::vector<std::size_t> *of : {&island.walls, &island.fills})
            for (const std::size_t l : *of) {
                told.kept += length_of(*of_layer.lanes[l].entity);
                if (info.at[l].collection != nullptr)
                    orders.insert(info.at[l].collection);
                if (!info.at[l].fill) {
                    orders.insert(info.at[l].entity);
                    regions.insert(info.at[l].region);
                }
            }
        // The settings of the order which this one does not read (R3).
        for (const int r : regions) {
            const PrintRegion &region{source.regions()[r]->region()};
            const auto note = [&](const char *key) {
                const ConfigOption *value{region.config().option(key)};
                if (value == nullptr)
                    value = print->config().option(key);
                const ConfigOptionDef *def{print_config_def.get(key)};
                if (value != nullptr && def != nullptr && def->default_value && !(*value == *def->default_value))
                    told.unread[def->label].insert(print_z);
            };
            note("continuous_route");
            note("continuous_route_seam_without_infill");
            note("hole_walls_order");
            if (island.infill)
                for (const char *key : {"external_perimeters_first", "infill_first", "first_internal_perimeter_last",
                         "reverse_internal_perimeters", "reverse_internal_perimeters_at"})
                    note(key);
        }
    }
    if (any)
        layers.emplace(&source, std::move(info));
}

namespace {

// The path of one copy of a layer with ordered islands.
class Planning
{
public:
    Planning(const Print &print, const LayerInfo &info, const Volume &volume, const Lanes &lanes,
        const SmoothPathCache::InterpolationParameters &fit, std::unique_ptr<Routes::FinishedMaterial> &finished,
        Counts &counts, const LayerPath &normal)
        : m_print{print}, m_info{info}, m_source{*info.source}, m_layer{volume.layers[info.index]},
          m_lanes{lanes.layers[info.index]}, m_fit{fit}, m_finished{finished}, m_counts{counts}, m_normal{normal}
    {}

    std::optional<LayerPath> path();

private:
    const Lane &lane(const std::size_t l) const { return m_lanes.lanes[l]; }
    const PrintRegion &region_of(const std::size_t l) const
    {
        return m_print.get_print_region(m_source.regions()[m_info.at[l].region]->region().print_region_id());
    }
    bool apart(const std::size_t l) const
    {
        const std::optional<uint16_t> pass{m_layer.lines[lane(l).lines.front()].pass_index};
        return pass && *pass == 0;
    }

    void find_islands();
    void find_rows();
    void emit_island(int island);
    void emit_cluster(std::size_t first);
    void emit_fills(const std::vector<int> &islands);
    void emit_group(const std::vector<std::size_t> &group);
    Judged judge(const Row &row);
    void note_inner_seams(const Row &row);

    void push(Piece piece, Note note);
    void push_normal(std::size_t index, int island, int row, bool lap);
    void push_lap(std::size_t l, int island, int row, Routes::Part part, double shift, const Point &anchor);
    SmoothPath smooth_loop(const ExtrusionLoop &loop, bool reversed, const Point &start, unsigned int extruder);
    SmoothPath smooth_open(const ExtrusionEntity &entity, bool reversed);
    void clip_seam(SmoothPath &path, unsigned int extruder) const;
    void check(const LayerPath &out);
    bool clipped_away(std::size_t l);
    void name_ways();

    const Print              &m_print;
    const LayerInfo          &m_info;
    const Slic3r::Layer      &m_source;
    const Arachne3D2::Layer  &m_layer;
    const LayerLanes         &m_lanes;
    const SmoothPathCache::InterpolationParameters m_fit;
    std::unique_ptr<Routes::FinishedMaterial>     &m_finished;
    Counts                   &m_counts;
    const LayerPath          &m_normal;

    SmoothPathCache m_cache;
    LayerPath       m_out;
    std::vector<Note> m_notes;                              // one for each piece of m_out
    std::vector<Routes::FinishedLine> m_printed;            // at the full height, what is in m_out
    std::optional<Point> m_at;                              // where the last piece of m_out ends
    std::vector<int> m_island_of_piece;                     // of m_normal; -1: ironing
    std::map<int, const PrintRegion *> m_island_region;     // of those m_normal holds: the ordered ones
    std::map<int, std::size_t> m_island_number;             // of the pieces written, for the writer
    std::unordered_map<const ExtrusionEntity *, std::size_t> m_normal_wall; // the slicer's entity, its piece
    std::unordered_map<const ExtrusionEntity *, std::size_t> m_lane_of_copy;
    std::vector<Row> m_rows;
    std::vector<std::size_t> m_cluster_of, m_group_of;      // of each row
    std::set<int> m_done;                                   // islands written
    std::set<std::size_t> m_empty;                          // lanes whose path came out empty
    std::size_t m_range{0};
};

void Planning::find_islands()
{
    std::map<std::size_t, int> of_number;
    for (const Piece &piece : m_normal.pieces)
        if (piece.kind == Kind::Wall && piece.line != nullptr)
            if (const auto found{m_info.slice_of.find(piece.line)}; found != m_info.slice_of.end())
                of_number.emplace(piece.island, int(found->second));
    for (const Piece &piece : m_normal.pieces) {
        if (piece.kind == Kind::Ironing || of_number.count(piece.island) > 0 || piece.path.empty())
            continue;
        const Point point{first_of(piece.path)};
        int    island{-1};
        double nearest{std::numeric_limits<double>::max()};
        for (std::size_t s{0}; s < m_layer.islands.size(); ++s) {
            const ExPolygon &outline{m_layer.islands[s].outline};
            if (outline.contains(point)) {
                island = int(s);
                break;
            }
            const double distance{(outline.point_projection(point) - point).cast<double>().norm()};
            if (distance < nearest) {
                nearest = distance;
                island  = int(s);
            }
        }
        of_number.emplace(piece.island, island);
    }
    for (std::size_t i{0}; i < m_normal.pieces.size(); ++i) {
        const Piece &piece{m_normal.pieces[i]};
        const auto found{piece.kind == Kind::Ironing ? of_number.end() : of_number.find(piece.island)};
        const int  island{found == of_number.end() ? -1 : found->second};
        m_island_of_piece.push_back(island);
        if (island >= 0 && m_info.islands[island].ordered()) {
            m_island_region.emplace(island, piece.island_region);
            if (piece.kind == Kind::Wall && piece.line != nullptr)
                m_normal_wall.emplace(piece.line, i);
        }
    }
    for (std::size_t l{0}; l < m_lanes.lanes.size(); ++l)
        m_lane_of_copy.emplace(m_lanes.lanes[l].entity.get(), l);
}

// The wall rows of the islands which are printed in laps, and which of them are printed together.
void Planning::find_rows()
{
    for (const auto &[s, region] : m_island_region) {
        const IslandInfo &island{m_info.islands[s]};
        if (!island.infill)
            continue;
        std::map<std::pair<bool /* a hole */, int /* ring */>, Row> rows;
        for (const std::size_t l : island.walls) {
            if (apart(l))
                continue;
            const Lane &of{lane(l)};
            Row &row{rows[{of.face != Lane::Outline, of.face}]};
            row.island = s;
            row.face   = of.face;
            (of.depth == 0 ? row.faces : row.inner).push_back(l);
            row.width = std::max(row.width, of.width);
            for (const ExtrusionPath *path : paths_of(*of.entity))
                for (std::size_t i{1}; i < path->polyline.size(); ++i) {
                    row.lines.emplace_back(unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]));
                    row.box.merge(row.lines.back().a);
                    row.box.merge(row.lines.back().b);
                }
        }
        for (auto &[key, row] : rows) {
            std::stable_sort(row.inner.begin(), row.inner.end(),
                [this](const std::size_t a, const std::size_t b) { return lane(a).depth > lane(b).depth; });
            m_rows.push_back(std::move(row));
        }
    }
    // Rows whose lines come within the clearance of each other are one group: their low laps run beside each other.
    // Islands which hold rows of one group are written together.
    m_group_of.resize(m_rows.size());
    std::iota(m_group_of.begin(), m_group_of.end(), std::size_t{0});
    std::map<int, std::size_t> first_of_island;
    std::vector<std::size_t> clusters(m_rows.size());
    std::iota(clusters.begin(), clusters.end(), std::size_t{0});
    for (std::size_t a{0}; a < m_rows.size(); ++a) {
        if (const auto [found, added]{first_of_island.emplace(m_rows[a].island, a)}; !added)
            clusters[root_of(clusters, a)] = root_of(clusters, found->second);
        for (std::size_t b{a + 1}; b < m_rows.size(); ++b) {
            const PrintRegion &region{region_of(!m_rows[a].faces.empty() ? m_rows[a].faces.front() :
                                                                           m_rows[a].inner.front())};
            const double limit{Routes::clearance(flat_of(m_print, region), std::max(m_rows[a].width, m_rows[b].width),
                margin_of(m_print, region))};
            if (near_each_other(m_rows[a], m_rows[b], limit)) {
                m_group_of[root_of(m_group_of, b)] = root_of(m_group_of, a);
                clusters[root_of(clusters, b)]     = root_of(clusters, a);
            }
        }
    }
    for (std::size_t a{0}; a < m_rows.size(); ++a) {
        m_group_of[a] = root_of(m_group_of, a);
        m_cluster_of.push_back(root_of(clusters, a));
    }
}

void Planning::push(Piece piece, Note note)
{
    piece.way = note.copied ? piece.way : Way{};
    if (!piece.path.empty() && !note.apart) {
        m_at = last_of(piece.path);
        // From the slicer's own lines: the end points of a fitted arc give its chord, which lies elsewhere. What is
        // copied from the normal print belongs to an island which is not ordered; the check of the plate has it.
        if (piece.part != Routes::Part::Lower && !note.copied)
            add_finished(m_printed, *lane(note.lane).entity, m_source.print_z,
                piece.kind == Kind::Wall ? Routes::Material::Wall : Routes::Material::Infill);
    }
    m_notes.push_back(note);
    m_out.pieces.push_back(std::move(piece));
}

// A wall as the normal print has it, with its seam.
void Planning::push_normal(const std::size_t l, const int island, const int row, const bool lap)
{
    const auto found{m_normal_wall.find(m_info.at[l].entity)};
    // Where the normal print gives no path, neither does this one; check() tells a line which is missing.
    if (found == m_normal_wall.end()) {
        return;
    }
    Piece piece{m_normal.pieces[found->second]};
    piece.island        = m_island_number.at(island);
    piece.island_region = m_island_region.at(island);
    piece.range         = 0;
    piece.visit.reset();
    push(std::move(piece), {false, island, row, int(l), lap, apart(l)});
}

void Planning::clip_seam(SmoothPath &path, const unsigned int extruder) const
{
    const PrintConfig &config{m_print.config()};
    const double nozzle{config.nozzle_diameter.get_at(extruder)};
    const FloatOrPercent of_filament{config.filament_seam_gap_distance.get_at(extruder)};
    const double gap{!std::isnan(of_filament.value) ? of_filament.get_abs_value(nozzle) :
                                                      config.seam_gap_distance.get_abs_value(nozzle)};
    const double shortest{scaled<double>(GCode::ExtrusionOrder::min_gcode_segment_length)};
    if (gap > 0.) {
        GCode::clip_end(path, scaled<double>(gap), shortest);
    } else if (gap < 0.) {
        SmoothPath extension{path};
        GCode::clip_end(extension, GCode::length(path) + scaled<double>(gap), shortest);
        Slic3r::append(path, extension);
    }
}

SmoothPath Planning::smooth_loop(const ExtrusionLoop &loop, const bool reversed, const Point &start,
    const unsigned int extruder)
{
    m_cache.interpolate_add(loop, m_fit);
    SmoothPath path{m_cache.resolve_or_fit_split_with_seam(loop, reversed, m_fit.tolerance, start, SeamMerge)};
    clip_seam(path, extruder);
    return path;
}

SmoothPath Planning::smooth_open(const ExtrusionEntity &entity, const bool reversed)
{
    if (const auto *multi_path{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        m_cache.interpolate_add(*multi_path, m_fit);
        return m_cache.resolve_or_fit(*multi_path, reversed, m_fit.tolerance);
    }
    const ExtrusionPath &path{dynamic_cast<const ExtrusionPath &>(entity)};
    m_cache.interpolate_add(path, m_fit);
    return {{path.attributes(), m_cache.resolve_or_fit(path, reversed, m_fit.tolerance)}};
}

// One half of an inner line: a loop from the place beside `anchor`, `shift` mm along; an open line from its nearer end.
void Planning::push_lap(const std::size_t l, const int island, const int row, const Routes::Part part,
    const double shift, const Point &anchor)
{
    const Lane        &of{lane(l)};
    const PrintRegion &region{region_of(l)};
    bool       reversed{false};
    SmoothPath path;
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(of.entity.get())}) {
        const bool is_hole{loop->is_clockwise()};
        reversed = m_print.config().prefer_clockwise_movements.value ? !is_hole : is_hole;
        const Point start{start_on(*loop, anchor, reversed ? -shift : shift)};
        path = smooth_loop(*loop, reversed, start, extruder_of(region, false, of.role));
    } else {
        reversed = of.entity->can_reverse() &&
            (of.entity->last_point() - anchor).cast<double>().norm() <
                (of.entity->first_point() - anchor).cast<double>().norm();
        path = smooth_open(*of.entity, reversed);
    }
    if (path.empty()) {
        m_empty.insert(l);
        return;
    }
    Routes::to_half(path, part);
    Piece piece;
    piece.kind          = Kind::Wall;
    piece.path          = std::move(path);
    piece.region        = &region;
    piece.island        = m_island_number.at(island);
    piece.island_region = m_island_region.at(island);
    piece.line          = of.entity.get();
    piece.reversed      = reversed;
    piece.part          = part;
    push(std::move(piece), {false, island, row, int(l), true, false});
}

// Whether a row is printed in laps (audit 070, FINDING-03: judged before it is halved).
Judged Planning::judge(const Row &row)
{
    if (row.faces.empty() || row.inner.empty())
        return {};
    std::vector<std::size_t> all{row.faces};
    all.insert(all.end(), row.inner.begin(), row.inner.end());
    for (const std::size_t l : all)
        if (lane(l).over_air)
            return {false, Reason::OverAir};
    for (const std::size_t l : all) {
        const PrintRegion &region{region_of(l)};
        const double allowed{region.config().continuous_route_max_overhang.value / 100. - 0.5};
        if (Routes::leaves_layer_below(*lane(l).entity, m_source, allowed,
                region.config().continuous_route_max_overhang_length.value))
            return {false, Reason::OverAir};
    }
    const PrintRegion &region{region_of(row.inner.front())};
    double thinnest{m_source.height};
    for (const std::size_t l : row.inner)
        for (const ExtrusionPath *path : paths_of(*lane(l).entity))
            thinnest = std::min(thinnest, double(path->height()));
    if (!two_pass_height_allowed(m_print.config(), region.config().perimeter_extruder.value, thinnest))
        return {false, Reason::HalfTooThin};
    std::vector<Routes::LoweredSegment> lowered;
    for (const std::size_t l : row.inner)
        add_lowered(lowered, *lane(l).entity, m_source.print_z);
    const double flat{flat_of(m_print, region)}, margin{margin_of(m_print, region)};
    if (Routes::too_close(lowered, m_printed, flat, margin).materials != 0)
        return {false, Reason::LowNear};
    // Everything else of the plate which may stand there by then; the ordered islands of this layer are judged above.
    if (!m_finished)
        m_finished = std::make_unique<Routes::FinishedMaterial>(m_print);
    Routes::OwnRoute own{m_info.object, &m_source, {}, {}};
    for (const IslandInfo &island : m_info.islands)
        if (island.ordered()) {
            for (const std::size_t l : island.walls)
                own.loops.push_back(m_info.at[l].entity);
            for (const std::size_t l : island.fills)
                own.infill.push_back(m_info.at[l].collection);
        }
    if (m_finished->too_close(lowered, own, flat, margin).materials != 0)
        return {false, Reason::LowNear};
    return {true, std::nullopt};
}

// The laps start where their number puts them, beside the outer seam. So the settings which place inner seams are not
// read for a row printed in laps (audit 079, FINDING-02).
void Planning::note_inner_seams(const Row &row)
{
    const auto loop{std::find_if(row.inner.begin(), row.inner.end(), [this](const std::size_t l) {
        return dynamic_cast<const ExtrusionLoop *>(lane(l).entity.get()) != nullptr;
    })};
    if (loop == row.inner.end())
        return;
    const PrintObjectConfig &object{m_info.object->config()};
    const PrintRegionConfig &region{region_of(*loop).config()};
    const auto tell = [this](const char *key) {
        m_counts.unread_laps[print_config_def.get(key)->label].insert(m_source.print_z);
    };
    // As the seam placer: the offset, where it is on, replaces the staggering.
    if (Seams::Offset::Settings::from_config(object).enabled)
        tell("internal_seam_offset");
    else if (object.staggered_inner_seams.value)
        tell("staggered_inner_seams");
    if (region.scarf_seam_on_inner_perimeters.value &&
        (region.scarf_seam_placement.value == ScarfSeamPlacement::everywhere ||
            (region.scarf_seam_placement.value == ScarfSeamPlacement::countours && row.face == Lane::Outline)))
        tell("scarf_seam_on_inner_perimeters");
}

// The walls of one group of rows: all low laps, then what stays at full height, then the faces and all high laps.
void Planning::emit_group(const std::vector<std::size_t> &group)
{
    std::vector<std::size_t> halved, full;
    for (const std::size_t r : group) {
        const Judged judged{judge(m_rows[r])};
        (judged.laps ? halved : full).push_back(r);
        if (judged.laps)
            note_inner_seams(m_rows[r]);
        if (judged.why)
            m_counts.full[*judged.why].insert({m_source.print_z, m_rows[r].island, m_rows[r].face});
    }

    const double offset{m_info.object->config().arachne_3d2_start_offset.value};
    struct Face
    {
        std::size_t row;
        Point       start;
    };
    std::vector<Face> faces;
    // The start of the face, as the seam settings put it, is that of its row.
    for (const std::size_t r : halved) {
        const auto found{m_normal_wall.find(m_info.at[m_rows[r].faces.front()].entity)};
        const bool there{found != m_normal_wall.end() && !m_normal.pieces[found->second].path.empty()};
        faces.push_back({r, there ? first_of(m_normal.pieces[found->second].path) :
                                    lane(m_rows[r].faces.front()).entity->first_point()});
    }
    // Lap `number` of a row, counted from its face, starts that many offsets further along; a loop too short for all of
    // them spreads them evenly.
    const auto shift = [this, offset](const Row &row, const std::size_t l, const int number) {
        const double laps{double(2 * row.inner.size() + 1)};
        return number * std::min(offset, length_of(*lane(l).entity) / laps);
    };

    // The low laps, row by row and the deepest first. A line of two combined layers has higher halves, so its lower
    // half runs lower: it goes before every half which is lowered less, or the nozzle would run into that one.
    struct Low
    {
        double      drop; // mm below the layer's height
        const Face *face;
        int         lap;
    };
    std::vector<Low> lows;
    for (const Face &face : faces) {
        const Row &row{m_rows[face.row]};
        for (int i{0}; i < int(row.inner.size()); ++i) {
            double drop{0.};
            for (const ExtrusionPath *path : paths_of(*lane(row.inner[i]).entity))
                drop = std::max(drop, 0.5 * path->height());
            lows.push_back({drop, &face, i});
        }
    }
    std::stable_sort(lows.begin(), lows.end(),
        [](const Low &a, const Low &b) { return a.drop > b.drop + EPSILON; });
    // A lap's number, which says where it starts, counts from the face along the order in which the row's laps print.
    std::map<const Face *, int> printed;
    for (const Low &low : lows) {
        const Row &row{m_rows[low.face->row]};
        push_lap(row.inner[low.lap], row.island, int(low.face->row), Routes::Part::Lower,
            shift(row, row.inner[low.lap], printed[low.face]++ - int(row.inner.size())), low.face->start);
    }
    for (const std::size_t r : full) {
        const Row &row{m_rows[r]};
        for (const std::size_t l : row.inner)
            push_normal(l, row.island, int(r), false);
        for (const std::size_t l : row.faces)
            push_normal(l, row.island, int(r), false);
    }
    // The outer lines go back through the rows: each of the three rounds then starts in the row where the one before
    // ended (audit 079, FINDING-08).
    for (auto face{faces.rbegin()}; face != faces.rend(); ++face)
        for (const std::size_t l : m_rows[face->row].faces)
            push_normal(l, m_rows[face->row].island, int(face->row), true);
    for (const Face &face : faces) {
        const Row &row{m_rows[face.row]};
        const int  count{int(row.inner.size())};
        for (int i{0}; i < count; ++i) {
            const std::size_t l{row.inner[count - 1 - i]};
            push_lap(l, row.island, int(face.row), Routes::Part::Upper, shift(row, l, i + 1), face.start);
        }
    }
}

// The infill of these islands, the nearest line first; lines with a prescribed turn keep it among themselves.
void Planning::emit_fills(const std::vector<int> &islands)
{
    struct Unit
    {
        std::vector<std::size_t> lanes;
        std::size_t              next{0};
        bool                     in_turn{false};
    };
    std::vector<int> waiting{islands};
    while (!waiting.empty()) {
        // The nearest island: by the ends of its lines.
        auto chosen{waiting.begin()};
        if (m_at) {
            double nearest{std::numeric_limits<double>::max()};
            for (auto s{waiting.begin()}; s != waiting.end(); ++s)
                for (const std::size_t l : m_info.islands[*s].fills) {
                    const double distance{std::min(
                        (lane(l).entity->first_point() - *m_at).cast<double>().norm(),
                        (lane(l).entity->last_point() - *m_at).cast<double>().norm())};
                    if (distance < nearest) {
                        nearest = distance;
                        chosen  = s;
                    }
                }
        }
        const int island{*chosen};
        waiting.erase(chosen);

        std::vector<Unit> units;
        std::map<const ExtrusionEntityCollection *, std::size_t> in_turn;
        for (const std::size_t l : m_info.islands[island].fills) {
            if (apart(l) || !m_layer.lines[lane(l).lines.front()].fixed_order) {
                units.push_back({{l}, 0, false});
                continue;
            }
            const auto [found, added]{in_turn.emplace(m_info.at[l].collection, units.size())};
            if (added)
                units.push_back({{}, 0, true});
            units[found->second].lanes.push_back(l);
        }
        while (true) {
            Unit  *best{nullptr};
            bool   reversed{false};
            double nearest{std::numeric_limits<double>::max()};
            for (Unit &unit : units) {
                if (unit.next >= unit.lanes.size())
                    continue;
                const ExtrusionEntity &entity{*lane(unit.lanes[unit.next]).entity};
                const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)};
                double start{0.}, end{std::numeric_limits<double>::max()};
                if (m_at && loop != nullptr) {
                    for (const Point &point : points_of(entity))
                        end = std::min(end, (point - *m_at).cast<double>().norm());
                    start = end;
                } else if (m_at) {
                    start = (entity.first_point() - *m_at).cast<double>().norm();
                    if (!unit.in_turn && entity.can_reverse())
                        end = (entity.last_point() - *m_at).cast<double>().norm();
                }
                const double distance{std::min(start, end)};
                if (distance < nearest) {
                    nearest  = distance;
                    best     = &unit;
                    reversed = loop == nullptr && end < start;
                }
            }
            if (best == nullptr)
                break;
            const std::size_t l{best->lanes[best->next++]};
            const Lane       &of{lane(l)};
            const PrintRegion &region{region_of(l)};
            SmoothPath path;
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(of.entity.get())}) {
                path = smooth_loop(*loop, false, m_at ? *m_at : loop->first_point(),
                    extruder_of(region, true, of.role));
            } else
                path = smooth_open(*of.entity, reversed);
            if (path.empty()) {
                m_empty.insert(l);
                continue;
            }
            Piece piece;
            piece.kind          = Kind::Infill;
            piece.path          = std::move(path);
            piece.region        = &region;
            piece.island        = m_island_number.at(island);
            piece.island_region = m_island_region.at(island);
            if (m_out.pieces.empty() || m_out.pieces.back().kind != Kind::Infill ||
                m_out.pieces.back().island != piece.island || m_out.pieces.back().region != piece.region)
                ++m_range;
            piece.range = m_range;
            piece.line  = of.entity.get();
            push(std::move(piece), {false, island, -1, int(l), false, apart(l)});
        }
    }
}

// The islands which hold rows of one cluster with the row `first`: their walls, group by group, then their infill.
void Planning::emit_cluster(const std::size_t first)
{
    std::vector<int> islands;
    std::vector<std::size_t> rows;
    for (std::size_t r{0}; r < m_rows.size(); ++r)
        if (m_cluster_of[r] == m_cluster_of[first]) {
            rows.push_back(r);
            if (std::find(islands.begin(), islands.end(), m_rows[r].island) == islands.end())
                islands.push_back(m_rows[r].island);
        }
    // Walls of an island which belong to no row (a pass which lies under a bridge) stay as the normal print has them.
    for (const int s : islands)
        for (const std::size_t l : m_info.islands[s].walls)
            if (apart(l))
                push_normal(l, s, -1, false);

    // Row by row: of each island the outline's first, then each hole's, the nearest next (FINDING-01).
    std::vector<std::size_t> ordered;
    std::optional<Point> at{m_at};
    for (const int s : islands) {
        std::vector<std::size_t> waiting;
        for (const std::size_t r : rows)
            if (m_rows[r].island == s)
                waiting.push_back(r);
        const auto start_of = [this](const std::size_t r) {
            const Row &row{m_rows[r]};
            return lane(!row.faces.empty() ? row.faces.front() : row.inner.front()).entity->first_point();
        };
        while (!waiting.empty()) {
            auto next{waiting.begin()};
            if (at && m_rows[*next].face != Lane::Outline)
                next = std::min_element(waiting.begin(), waiting.end(), [&](const std::size_t a, const std::size_t b) {
                    return (start_of(a) - *at).cast<double>().squaredNorm() <
                        (start_of(b) - *at).cast<double>().squaredNorm();
                });
            at = start_of(*next);
            ordered.push_back(*next);
            waiting.erase(next);
        }
    }
    std::set<std::size_t> written;
    for (const std::size_t r : ordered) {
        if (!written.insert(m_group_of[r]).second)
            continue;
        std::vector<std::size_t> group;
        for (const std::size_t other : ordered)
            if (m_group_of[other] == m_group_of[r])
                group.push_back(other);
        emit_group(group);
    }
    emit_fills(islands);
    m_done.insert(islands.begin(), islands.end());
}

// An ordered island without laps: its walls as the normal print has them, its gap fill beside them.
void Planning::emit_island(const int island)
{
    std::vector<std::size_t> walls;
    bool fills_first{false}, told{false};
    for (std::size_t i{0}; i < m_normal.pieces.size(); ++i)
        if (m_island_of_piece[i] == island) {
            const Piece &piece{m_normal.pieces[i]};
            if (!told)
                fills_first = piece.kind == Kind::Infill;
            told = true;
            if (piece.kind == Kind::Wall && piece.line != nullptr)
                if (const auto found{m_info.lane_of.find(piece.line)}; found != m_info.lane_of.end())
                    walls.push_back(found->second);
        }
    if (fills_first)
        emit_fills({island});
    for (const std::size_t l : walls)
        push_normal(l, island, -1, false);
    if (!fills_first)
        emit_fills({island});
    m_done.insert(island);
}

// Every Way of the path: a stop with its reason; no join is made yet.
void Planning::name_ways()
{
    const Piece *previous{nullptr};
    const Note  *before{nullptr};
    for (std::size_t i{0}; i < m_out.pieces.size(); ++i) {
        Piece      &piece{m_out.pieces[i]};
        const Note &note{m_notes[i]};
        if (piece.path.empty())
            continue;
        Reason why{Reason::AsToday};
        if (!note.copied) {
            if (previous == nullptr)
                why = Reason::NoResultForJoin;
            else if (before->copied || before->island != note.island)
                why = Reason::Island;
            else if (piece.kind == Kind::Wall)
                why = previous->kind == Kind::Wall && before->row == note.row ? Reason::NoResultForJoin :
                                                                               Reason::OtherPart;
            else {
                const Lane &of{lane(note.lane)};
                why = of.role.is_sparse_infill() ? Reason::SparsePiece :
                    of.role.is_bridge()          ? Reason::Bridge :
                    of.role == ExtrusionRole::TopSolidInfill ? Reason::TopLine :
                    of.role == ExtrusionRole::GapFill        ? Reason::GapFill :
                    m_layer.lines[of.lines.front()].fixed_order ? Reason::Monotonic : Reason::SolidPiece;
            }
            piece.way = Way::stop(why);
        }
        const bool touches{previous != nullptr &&
            (last_of(previous->path) - first_of(piece.path)).cast<double>().norm() < Touching &&
            (previous->part == Routes::Part::Lower) == (piece.part == Routes::Part::Lower)};
        if (!touches)
            ++m_counts.stops[why];
        // A move between two laps of a row which is long enough to retract (R5).
        if (previous != nullptr && note.lap && before->lap && note.row == before->row &&
            unscale<double>((first_of(piece.path) - last_of(previous->path)).cast<double>().norm()) >=
                m_print.config().retract_before_travel.get_at(
                    extruder_of(*piece.region, false, ExtrusionRole::Perimeter)))
            m_counts.far.insert(m_source.print_z);
        previous = &piece;
        before   = &note;
    }
}

// Whether a wall lane is a loop which the seam gap clips to nothing. The normal print leaves such a loop out.
bool Planning::clipped_away(const std::size_t l)
{
    const auto *loop{dynamic_cast<const ExtrusionLoop *>(lane(l).entity.get())};
    return loop != nullptr && !m_info.at[l].fill &&
        smooth_loop(*loop, false, loop->first_point(), extruder_of(region_of(l), false, lane(l).role)).empty();
}

// R8: the path holds every line of each ordered island which it writes, once or as its two halves.
void Planning::check(const LayerPath &out)
{
    std::vector<std::array<int, 3>> written(m_lanes.lanes.size(), {0, 0, 0});
    for (const Piece &piece : out.pieces) {
        if (piece.line == nullptr)
            continue;
        const std::size_t part{piece.part == Routes::Part::Whole ? 0u : piece.part == Routes::Part::Lower ? 1u : 2u};
        if (const auto found{m_lane_of_copy.find(piece.line)}; found != m_lane_of_copy.end())
            ++written[found->second][part];
        else if (const auto of{m_info.lane_of.find(piece.line)}; of != m_info.lane_of.end())
            ++written[of->second][part];
    }
    for (const int s : m_done)
        for (const std::vector<std::size_t> *of : {&m_info.islands[s].walls, &m_info.islands[s].fills})
            for (const std::size_t l : *of) {
                const auto &[whole, lower, upper]{written[l]};
                if (m_empty.count(l) > 0 || (whole == 1 && lower == 0 && upper == 0) ||
                    (whole == 0 && lower == 1 && upper == 1) ||
                    (whole == 0 && lower == 0 && upper == 0 && clipped_away(l)))
                    continue;
                std::ostringstream text;
                text << "Arachne3D\xC2\xB2: the path of " << m_info.object->model_object()->name << " on the layer at "
                     << std::fixed << std::setprecision(2) << m_source.print_z
                     << " mm does not hold the lines of the slicer: a line of the "
                     << (m_info.at[l].fill ? "infill" : "wall") << " part is in it " << whole << " times whole, "
                     << lower << " times low and " << upper << " times high.";
                throw Slic3r::SlicingError(text.str());
            }
}

std::optional<LayerPath> Planning::path()
{
    find_islands();
    if (m_island_region.empty())
        return std::nullopt;
    for (const auto &[island, region] : m_island_region)
        m_island_number.emplace(island, 1000000 + std::size_t(island));
    find_rows();

    for (std::size_t i{0}; i < m_normal.pieces.size(); ++i) {
        const int island{m_island_of_piece[i]};
        if (island < 0 || !m_info.islands[island].ordered()) {
            push(m_normal.pieces[i], {true, island, -1, -1, false, false});
            continue;
        }
        if (m_done.count(island) > 0)
            continue;
        const auto row{std::find_if(m_rows.begin(), m_rows.end(),
            [island](const Row &row) { return row.island == island; })};
        if (row != m_rows.end())
            emit_cluster(std::size_t(row - m_rows.begin()));
        else
            emit_island(island);
    }
    if (path_for_test)
        path_for_test(m_out);
    check(m_out);
    if (m_notes.size() == m_out.pieces.size())
        name_ways();
    return std::move(m_out);
}

} // namespace

Relay::Relay() : m_state{std::make_unique<State>()} {}
Relay::~Relay() = default;

void Relay::init(const Print &print, const Routes::Planner &routes, const SmoothPathCache::InterpolationParameters &fit)
{
    m_state        = std::make_unique<State>();
    m_state->print = &print;
    m_state->fit   = fit;
    for (const PrintObject *object : print.objects()) {
        const Volume *volume{object->arachne_3d2_volume()};
        const Lanes  *lanes{object->arachne_3d2_lanes()};
        if (!selected(object->config()) || volume == nullptr || lanes == nullptr)
            continue;
        for (std::size_t index{0}; index < volume->layers.size(); ++index)
            if (volume->layers[index].object_layer >= 0)
                m_state->read(routes, *object, *volume, *lanes, index);
    }
}

bool Relay::orders(const ExtrusionEntity *entity) const { return m_state->orders.count(entity) > 0; }

std::optional<LayerPath> Relay::plan(const Slic3r::Layer &layer, std::size_t,
    const std::vector<SliceExtrusions> &normal)
{
    const auto found{m_state->layers.find(&layer)};
    if (found == m_state->layers.end())
        return std::nullopt;
    const LayerInfo   &info{found->second};
    const LayerPath    of_normal{GCode::JoinedPath::repeat_normal(normal)};
    return Planning{*m_state->print, info, *info.object->arachne_3d2_volume(), *info.object->arachne_3d2_lanes(),
        m_state->fit, m_state->finished, m_state->counts[info.object], of_normal}
        .path();
}

std::vector<std::string> Relay::warnings() const
{
    std::vector<std::string> out;
    if (m_state->print == nullptr)
        return out;
    for (const PrintObject *object : m_state->print->objects()) {
        const auto found{m_state->counts.find(object)};
        if (found == m_state->counts.end())
            continue;
        const Counts &told{found->second};
        const std::string &name{object->model_object()->name};
        std::ostringstream text;
        text << std::fixed << std::setprecision(2);
        if (told.islands == 0)
            text << "Arachne3D\xC2\xB2: nothing of " << name
                 << " is ordered by the print path; it is printed in the normal order.";
        else
            text << "Arachne3D\xC2\xB2: the walls and infill of " << told.layers.size() << " layers of " << name
                 << " are ordered (" << told.islands << " islands).";
        if (!told.refused.empty()) {
            text << " Printed as the normal print has them:";
            const char *between{" "};
            for (const auto &[why, of] : told.refused) {
                text << between << of.second << " islands on " << of.first.size() << " layers from "
                     << *of.first.begin() << " mm (" << name_of(why) << ")";
                between = "; ";
            }
            text << '.';
        }
        if (told.later_islands > 0)
            text << " No thin walls, so ordered: " << told.later_islands << " islands on " << told.later_layers.size()
                 << " layers whose infill is printed with a later layer (infill combination).";
        if (told.islands > 0) {
            text << " Lines: " << std::setprecision(1) << "0.0 m laid anew, " << told.kept / 1000.
                 << " m kept; 0.0 m of them are not a line of the slicer: every line lies where the normal print has "
                    "it; order, starts and heights are new."
                 << std::setprecision(2);
            std::size_t stops{0};
            for (const auto &[why, number] : told.stops)
                stops += number;
            text << " Stops: " << stops;
            const char *between{": "};
            for (const auto &[why, number] : told.stops) {
                text << between << number << " x " << name_of(why);
                between = "; ";
            }
            text << '.';
            if (!told.unread.empty()) {
                text << " Not read where this path orders:";
                between = " ";
                for (const auto &[label, layers] : told.unread) {
                    text << between << "'" << label << "' (" << layers.size() << " layers)";
                    between = ", ";
                }
                text << '.';
            }
            if (!told.unread_laps.empty()) {
                text << " Not read for walls printed in laps, whose inner lines start beside the seam of the outer "
                        "line:";
                between = " ";
                for (const auto &[label, layers] : told.unread_laps) {
                    text << between << "'" << label << "' (" << layers.size() << " layers)";
                    between = ", ";
                }
                text << '.';
            }
            if (!told.full.empty()) {
                text << " Walls printed at full height, inner lines first:";
                between = " ";
                for (const auto &[why, rows] : told.full) {
                    std::set<double> layers;
                    for (const auto &row : rows)
                        layers.insert(std::get<0>(row));
                    text << between << rows.size() << " rows on " << layers.size() << " layers from "
                         << *layers.begin() << " mm (" << name_of(why) << ")";
                    between = "; ";
                }
                text << '.';
            }
            text << " The passes of a wall are not joined yet: more stops than Half height, and there can be more retractions.";
        }
        out.push_back(text.str());
        if (!told.far.empty())
            out.push_back("Arachne3D\xC2\xB2: on " + std::to_string(told.far.size()) + " layers of " + name +
                " a move from one lap of a wall to the next reaches 'Minimum travel after retraction', so the "
                "filament is retracted there. 'Arachne3D\xC2\xB2: offset between starts' sets how far apart the laps "
                "start.");
    }
    return out;
}

} // namespace Slic3r::Arachne3D2

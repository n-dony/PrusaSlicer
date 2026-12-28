#include "ExtrusionOrder.hpp"

#include <algorithm>
#include <cassert>
#include <cinttypes>
#include <limits>
#include <unordered_set>

#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/ShortestPath.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/ExtrusionRole.hpp"
#include "libslic3r/GCode/WipeTowerIntegration.hpp"
#include "libslic3r/Geometry/ArcWelder.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::GCode::ExtrusionOrder {

bool is_overriden(const ExtrusionEntityCollection &eec, const LayerTools &layer_tools, const std::size_t instance_id) {
    return layer_tools.wiping_extrusions().get_extruder_override(&eec, instance_id) > -1;
}

int get_extruder_id(
    const ExtrusionEntityCollection &eec,
    const LayerTools &layer_tools,
    const PrintRegion &region,
    const std::size_t instance_id
) {
    if (is_overriden(eec, layer_tools, instance_id)) {
        return layer_tools.wiping_extrusions().get_extruder_override(&eec, instance_id);
    }

    const int extruder_id = layer_tools.extruder(eec, region);
    if (! layer_tools.has_extruder(extruder_id)) {
        // Extruder is not in layer_tools - we'll print it by last extruder on this layer (could
        // happen e.g. when a wiping object is taller than others - dontcare extruders are
        // eradicated from layer_tools)
        return layer_tools.extruders.back();
    }
    return extruder_id;
}

Point get_gcode_point(const InstancePoint &point, const Point &offset) {
    return point.local_point + offset;
}

InstancePoint get_instance_point(const Point &point, const Point &offset) {
    return {point - offset};
}

std::optional<Point> get_gcode_point(const std::optional<InstancePoint> &point, const Point &offset) {
    if (point) {
        return get_gcode_point(*point, offset);
    }
    return std::nullopt;
}

std::optional<InstancePoint> get_instance_point(const std::optional<Point> &point, const Point &offset) {
    if (point) {
        return get_instance_point(*point, offset);
    }
    return std::nullopt;
}

using ExtractEntityPredicate = std::function<bool(const ExtrusionEntityCollection&, const PrintRegion&)>;

ExtrusionEntitiesPtr extract_infill_extrusions(
    const PrintRegion &region,
    const ExtrusionEntityCollection &fills,
    const LayerExtrusionRanges::const_iterator& begin,
    const LayerExtrusionRanges::const_iterator& end,
    const ExtractEntityPredicate &should_pick_extrusion
) {
    ExtrusionEntitiesPtr result;
    for (auto it = begin; it != end; ++ it) {
        assert(it->region() == begin->region());
        const LayerExtrusionRange &range{*it};
        for (uint32_t fill_id : range) {
            assert(dynamic_cast<ExtrusionEntityCollection*>(fills.entities[fill_id]));

            auto *eec{static_cast<ExtrusionEntityCollection*>(fills.entities[fill_id])};
            if (eec == nullptr || eec->empty() || !should_pick_extrusion(*eec, region)) {
                continue;
            }

            if (eec->can_reverse()) {
                // Flatten the infill collection for better path planning.
                for (auto *ee : eec->entities) {
                    result.emplace_back(ee);
                }
            } else {
                result.emplace_back(eec);
            }
        }
    }
    return result;
}

// The orders of islands (Routes::Planner::order_of) which were printed already, for one instance of one layer.
using PrintedOrders = std::unordered_set<const std::vector<Routes::PrintedLine> *>;

std::vector<Perimeter> extract_perimeter_extrusions(
    const Print &print,
    const Layer &layer,
    const LayerIsland &island,
    const ExtractEntityPredicate &should_pick_extrusion,
    const unsigned extruder_id,
    const Point &offset,
    std::optional<Point> &previous_position,
    const PathSmoothingFunction &smooth_path,
    const Routes::Planner *routes,
    PrintedOrders &printed
) {
    std::vector<Perimeter> result;

    const LayerRegion &layerm = *layer.get_region(island.perimeters.region());
    const PrintRegion &region = print.get_print_region(layerm.region().print_region_id());

    const auto add = [&](const ExtrusionEntity *ee, const Routes::Part part, const PrintRegion &of_line) {
        if (auto *ep = dynamic_cast<const ExtrusionPath *>(ee); ep && ep->polyline.empty()) return; // skip voided combine_perimeters paths
        std::optional<InstancePoint> last_position{get_instance_point(previous_position, offset)};
        bool reverse_loop{false};
        if (auto loop = dynamic_cast<const ExtrusionLoop *>(ee)) {
            const bool is_hole = loop->is_clockwise();
            reverse_loop = print.config().prefer_clockwise_movements ? !is_hole : is_hole;
        }
        auto [path, wipe_offset]{smooth_path(&layer, &of_line, ExtrusionEntityReference{*ee, reverse_loop}, extruder_id, last_position, std::nullopt)};
        previous_position = get_gcode_point(last_position, offset);
        if (part != Routes::Part::Whole) {
            Routes::to_half(path, part);
        }
        if (!path.empty()) {
            result.push_back(Perimeter{std::move(path), reverse_loop, ee, wipe_offset, part, &of_line});
        }
    };
    // Half height prints the lines of an island in an order of its own, some of them in two halves. Parts which
    // nearly touch share one order, also those of other regions: it is printed with the first of them.
    const auto add_order = [&](const std::vector<Routes::PrintedLine> &order) {
        if (!printed.insert(&order).second) {
            return;
        }
        for (const Routes::PrintedLine &line : order) {
            add(line.entity, line.part,
                line.region == nullptr ? region : print.get_print_region(line.region->print_region_id()));
        }
    };

    for (uint32_t perimeter_id : island.perimeters) {
        // Extrusions inside islands are expected to be ordered already.
        // Don't reorder them.
        assert(dynamic_cast<ExtrusionEntityCollection*>(layerm.perimeters().entities[perimeter_id]));
        auto *eec = static_cast<ExtrusionEntityCollection*>(layerm.perimeters().entities[perimeter_id]);
        if (eec == nullptr || eec->empty() || !should_pick_extrusion(*eec, region)) {
            continue;
        }

        if (const std::vector<Routes::PrintedLine> *order{routes != nullptr ? routes->order_of(eec) : nullptr}) {
            add_order(*order);
        } else {
            for (const ExtrusionEntity *ee : *eec) {
                if (ee != nullptr) {
                    add(ee, Routes::Part::Whole, region);
                }
            }
        }
    }

    // An area without perimeters whose infill comes close to lowered moves: they are printed before it.
    if (routes != nullptr && island.perimeters.empty()) {
        for (const LayerExtrusionRange &range : island.fills) {
            const LayerRegion &of_fill{*layer.get_region(range.region())};
            for (const uint32_t fill_id : range) {
                const auto *fill{dynamic_cast<const ExtrusionEntityCollection *>(of_fill.fills().entities[fill_id])};
                if (fill == nullptr) {
                    continue;
                }
                if (const std::vector<Routes::PrintedLine> *order{routes->order_of(fill)};
                    order != nullptr &&
                    should_pick_extrusion(*fill, print.get_print_region(of_fill.region().print_region_id()))) {
                    add_order(*order);
                }
            }
        }
    }

    return result;
}

std::vector<ExtrusionEntityReference> sort_fill_extrusions(const ExtrusionEntitiesPtr &fills, const Point* start_near) {
    if (fills.empty()) {
        return {};
    }
    std::vector<ExtrusionEntityReference> sorted_extrusions;

    for (const ExtrusionEntityReference &fill : chain_extrusion_references(fills, start_near)) {
        if (auto *eec = dynamic_cast<const ExtrusionEntityCollection*>(&fill.extrusion_entity()); eec) {
            for (const ExtrusionEntityReference &ee : chain_extrusion_references(*eec, start_near, fill.flipped())) {
                sorted_extrusions.push_back(ee);
            }
        } else {
            sorted_extrusions.push_back(fill);
        }
    }
    return sorted_extrusions;
}

// Calls of_run(region of the layer, first and end of its ranges) for each run of equal regions of the fills of an
// island, in the order in which they are printed.
template<typename Function>
void for_each_fill_run(const Layer &layer, const LayerIsland &island, const Function &of_run) {
    for (auto it = island.fills.begin(); it != island.fills.end();) {
        // Gather range of fill ranges with the same region.
        auto it_end = it;
        for (++ it_end; it_end != island.fills.end() && it->region() == it_end->region(); ++ it_end) ;
        of_run(*layer.get_region(it->region()), it, it_end);
        it = it_end;
    }
}

// Whether this is a line of infill: gap fill and ironing are none.
bool is_infill_line(const ExtrusionEntity &entity) {
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        return !collection->empty() && is_infill_line(*collection->entities.front());
    }
    if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}; path && path->polyline.size() < 2) {
        return false;
    }
    return entity.role() != ExtrusionRole::GapFill && entity.role() != ExtrusionRole::Ironing;
}

bool has_infill_line(const ExtrusionEntitiesPtr &fills) {
    return std::any_of(fills.begin(), fills.end(), [](const ExtrusionEntity *fill) { return is_infill_line(*fill); });
}

// The fills of one run of the island which the export prints besides ironing, as it takes them to be sorted.
ExtrusionEntitiesPtr infill_of_run(
    const LayerRegion &layerm,
    const LayerExtrusionRanges::const_iterator &begin,
    const LayerExtrusionRanges::const_iterator &end
) {
    return extract_infill_extrusions(layerm.region(), layerm.fills(), begin, end,
        [](const ExtrusionEntityCollection &eec, const PrintRegion &) { return eec.role() != ExtrusionRole::Ironing; });
}

// The place of a closed line nearest to `point`: there it is split.
Point nearest_on(const ExtrusionLoop &loop, const Point &point) {
    Point nearest{loop.first_point()};
    double distance{std::numeric_limits<double>::max()};
    for (const ExtrusionPath &path : loop.paths) {
        for (std::size_t i = 1; i < path.polyline.points.size(); ++i) {
            Point on;
            const double to{line_alg::distance_to_squared(
                Line{path.polyline.points[i - 1], path.polyline.points[i]}, point, &on)};
            if (to < distance) {
                distance = to;
                nearest = on;
            }
        }
    }
    return nearest;
}

std::vector<InfillStart> infill_starts(const Layer &layer, const LayerIsland &island, const Point &near) {
    std::vector<InfillStart> result;
    bool found{false};
    for_each_fill_run(layer, island, [&](const LayerRegion &layerm, const auto &begin, const auto &end) {
        if (found) {
            return;
        }
        for (const ExtrusionEntity *fill : infill_of_run(layerm, begin, end)) {
            if (!is_infill_line(*fill)) {
                continue;
            }
            found = true;
            // A collection which keeps its order starts with its first line.
            const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(fill)};
            const ExtrusionEntity &line{collection != nullptr ? *collection->entities.front() : *fill};
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&line)}) {
                result.push_back({loop->first_point(), nearest_on(*loop, near)});
            } else {
                result.push_back({fill->first_point(), fill->first_point()});
                if (collection == nullptr && fill->can_reverse()) {
                    result.push_back({fill->last_point(), fill->last_point()});
                }
            }
        }
    });
    return result;
}

namespace {

// Calls of_line(line, started) for every line of the fills of the island in the order of the export, for a nozzle at
// `position`; the first run with a line of infill starts as `start` tells. `started`: that run or a later one.
template<typename Function>
void for_each_printed_fill(const Layer &layer, const LayerIsland &island, std::optional<Point> position,
    const InfillStart *start, const Function &of_line)
{
    bool started{false};
    for_each_fill_run(layer, island, [&](const LayerRegion &layerm, const auto &begin, const auto &end) {
        const ExtrusionEntitiesPtr fills{infill_of_run(layerm, begin, end)};
        const bool told{start != nullptr && !started && has_infill_line(fills)};
        if (told) {
            position = start->chain_from;
            started = true;
        }
        const std::optional<Point> near{position};
        bool first{true};
        for (const ExtrusionEntityReference &reference : sort_fill_extrusions(fills, near ? &*near : nullptr)) {
            // A closed line is split where it was told to start.
            if (told && first) {
                position = start->at;
            }
            first = false;
            const ExtrusionEntity &line{reference.extrusion_entity()};
            FillLine fill{&line, reference.flipped(), &layerm, {}, {}};
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&line)}) {
                fill.from = fill.to = position ? nearest_on(*loop, *position) : loop->first_point();
                position = fill.to;
            } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&line)}; !path || !path->polyline.empty()) {
                fill.from = reference.flipped() ? line.last_point() : line.first_point();
                fill.to = reference.flipped() ? line.first_point() : line.last_point();
                position = fill.to;
            } else {
                fill.from = fill.to = position.value_or(Point{0, 0});
            }
            of_line(fill, started);
        }
    });
}

} // namespace

std::vector<FillLine> printed_fills(const Layer &layer, const LayerIsland &island, const std::optional<Point> &near,
    const InfillStart *start) {
    std::vector<FillLine> result;
    for_each_printed_fill(layer, island, near, start,
        [&result](const FillLine &line, bool) { result.push_back(line); });
    return result;
}

std::optional<InfillRun> infill_run(const Layer &layer, const LayerIsland &island, const InfillStart &start) {
    std::optional<InfillRun> result;
    for_each_printed_fill(layer, island, start.chain_from, &start, [&](const FillLine &line, const bool started) {
        if (!started) {
            return;
        }
        if (!result) {
            result = InfillRun{start.at, start.at};
        }
        result->last = line.to;
    });
    return result;
}

std::vector<InfillRange> extract_infill_ranges(
    const Print &print,
    const Layer &layer,
    const LayerIsland &island,
    const Point &offset,
    std::optional<Point> &previous_position,
    const ExtractEntityPredicate &should_pick_extrusion,
    const PathSmoothingFunction &smooth_path,
    const unsigned extruder_id,
    // Where the infill is to start, as infill_starts() offers it; nullptr: where the nozzle's place leads.
    const InfillStart *start
) {
    std::vector<InfillRange> result;
    for_each_fill_run(layer, island, [&](const LayerRegion &layerm, const auto &it, const auto &it_end) {
        // PrintObjects own the PrintRegions, thus the pointer to PrintRegion would be unique to a PrintObject, they would not
        // identify the content of PrintRegion accross the whole print uniquely. Translate to a Print specific PrintRegion.
        const PrintRegion &region = print.get_print_region(layerm.region().print_region_id());

        ExtrusionEntitiesPtr extrusions{extract_infill_extrusions(
            region,
            layerm.fills(),
            it,
            it_end,
            should_pick_extrusion
        )};

        // The start which was told is that of the first run with a line of infill.
        const bool told{start != nullptr && has_infill_line(extrusions)};
        std::optional<InstancePoint> previous_instance_point{get_instance_point(previous_position, offset)};
        if (told) {
            previous_instance_point = InstancePoint{start->chain_from};
        }
        const Point* start_near{previous_instance_point ? &(previous_instance_point->local_point) : nullptr};
        const ExtrusionEntityReferences sorted_extrusions{sort_fill_extrusions(extrusions, start_near)};

        std::vector<SmoothPath> paths;
        for (const ExtrusionEntityReference &extrusion_reference : sorted_extrusions) {
            std::optional<InstancePoint> last_position{get_instance_point(previous_position, offset)};
            // A closed line is split where it was told to start.
            if (told && &extrusion_reference == &sorted_extrusions.front()) {
                last_position = InstancePoint{start->at};
            }
            auto [path, _]{smooth_path(&layer, &region, extrusion_reference, extruder_id, last_position, std::nullopt)};
            if (!path.empty()) {
                paths.push_back(std::move(path));
            }
            previous_position = get_gcode_point(last_position, offset);
        }
        if (!paths.empty()) {
            result.push_back({std::move(paths), &region});
        }
        if (told) {
            start = nullptr;
        }
    });
    return result;
}

// Returns LayerIslands ordered by the shortest distance.
std::vector<std::reference_wrapper<const LayerIsland>> get_ordered_islands(
    const LayerSlice &lslice,
    const std::optional<Point> &previous_position
) {
    std::vector<std::reference_wrapper<const LayerIsland>> islands_to_order;
    for (const LayerIsland &island : lslice.islands) {
        islands_to_order.emplace_back(island);
    }

    chain_and_reorder_layer_islands(islands_to_order, previous_position.has_value() ? std::addressof(*previous_position) : nullptr);
    return islands_to_order;
}

std::vector<IslandExtrusions> extract_island_extrusions(
    const LayerSlice &lslice,
    const Print &print,
    const Layer &layer,
    const ExtractEntityPredicate &should_pick_extrusion,
    const PathSmoothingFunction &smooth_path,
    const Point &offset,
    const unsigned extruder_id,
    std::optional<Point> &previous_position,
    const Routes::Planner *routes,
    PrintedOrders &printed
) {
    const auto should_pick_infill = [&should_pick_extrusion](const ExtrusionEntityCollection &eec, const PrintRegion &region) {
        return should_pick_extrusion(eec, region) && eec.role() != ExtrusionRole::Ironing;
    };

    std::vector<std::reference_wrapper<const LayerIsland>> ordered_islands = get_ordered_islands(lslice, previous_position);

    std::vector<IslandExtrusions> result;
    for (const LayerIsland &island : ordered_islands) {
        const LayerRegion &layerm = *layer.get_region(island.perimeters.region());
        // PrintObjects own the PrintRegions, thus the pointer to PrintRegion would be
        // unique to a PrintObject, they would not identify the content of PrintRegion
        // accross the whole print uniquely. Translate to a Print specific PrintRegion.
        const PrintRegion &region = print.get_print_region(layerm.region().print_region_id());

        result.push_back(IslandExtrusions{&region});
        IslandExtrusions &island_extrusions{result.back()};
        island_extrusions.infill_first = print.config().infill_first;

        // A continuous route which ends at the infill says where that starts.
        const InfillStart *start{nullptr};
        for (const uint32_t perimeter_id : island.perimeters) {
            if (start != nullptr || routes == nullptr) {
                break;
            }
            const auto *eec{dynamic_cast<const ExtrusionEntityCollection *>(layerm.perimeters().entities[perimeter_id])};
            start = eec != nullptr ? routes->infill_start_of(eec) : nullptr;
        }

        if (print.config().infill_first) {
            island_extrusions.infill_ranges = extract_infill_ranges(
                print, layer, island, offset, previous_position, should_pick_infill, smooth_path, extruder_id, start
            );

            island_extrusions.perimeters = extract_perimeter_extrusions(print, layer, island, should_pick_extrusion, extruder_id, offset, previous_position, smooth_path, routes, printed);
        } else {
            island_extrusions.perimeters = extract_perimeter_extrusions(print, layer, island, should_pick_extrusion, extruder_id, offset, previous_position, smooth_path, routes, printed);

            island_extrusions.infill_ranges = extract_infill_ranges(
                print, layer, island, offset, previous_position, should_pick_infill, smooth_path, extruder_id, start
            );
        }
    }
    return result;
}

std::vector<InfillRange> extract_ironing_extrusions(
    const LayerSlice &lslice,
    const Print &print,
    const Layer &layer,
    const ExtractEntityPredicate &should_pick_extrusion,
    const PathSmoothingFunction &smooth_path,
    const Point &offset,
    const unsigned extruder_id,
    std::optional<Point> &previous_position
) {
    const auto should_pick_ironing = [&should_pick_extrusion](const auto &eec, const auto &region) {
        return should_pick_extrusion(eec, region) && eec.role() == ExtrusionRole::Ironing;
    };

    std::vector<std::reference_wrapper<const LayerIsland>> ordered_islands = get_ordered_islands(lslice, previous_position);

    std::vector<InfillRange> result;
    for (const LayerIsland &island : ordered_islands) {
        const std::vector<InfillRange> ironing_ranges{extract_infill_ranges(
            print, layer, island, offset, previous_position, should_pick_ironing, smooth_path, extruder_id, nullptr
        )};
        result.insert(
            result.end(), ironing_ranges.begin(), ironing_ranges.end()
        );
    }
    return result;
}

std::vector<SliceExtrusions> get_slices_extrusions(
    const Print &print,
    const Layer &layer,
    const ExtractEntityPredicate &should_pick_extrusion,
    const PathSmoothingFunction &smooth_path,
    const Point &offset,
    const unsigned extruder_id,
    std::optional<Point> &previous_position,
    const Routes::Planner *routes
) {
    // Note: ironing.
    // FIXME move ironing into the loop above over LayerIslands?
    // First Ironing changes extrusion rate quickly, second single ironing may be done over
    // multiple perimeter regions. Ironing in a second phase is safer, but it may be less
    // efficient.

    std::vector<SliceExtrusions> result;
    PrintedOrders printed;

    for (size_t idx : layer.print_order()) {
        const LayerSlice &lslice = layer.lslices_ex[idx];
        std::vector<IslandExtrusions> island_extrusions{extract_island_extrusions(
            lslice, print, layer, should_pick_extrusion, smooth_path, offset, extruder_id, previous_position, routes,
            printed
        )};
        std::vector<InfillRange> ironing_extrusions{extract_ironing_extrusions(
            lslice, print, layer, should_pick_extrusion, smooth_path, offset, extruder_id, previous_position
        )};
        if (!island_extrusions.empty() || !ironing_extrusions.empty()) {
            result.emplace_back(
                SliceExtrusions{std::move(island_extrusions), std::move(ironing_extrusions)}
            );
        }
    }
    return result;
}

unsigned translate_support_extruder(
    const int configured_extruder,
    const LayerTools &layer_tools,
    const ConfigOptionBools &is_soluable
) {
    if (configured_extruder <= 0) {
        // Some support will be printed with "don't care" material, preferably non-soluble.
        // Is the current extruder assigned a soluble filament?
        auto it_nonsoluble = std::find_if(layer_tools.extruders.begin(), layer_tools.extruders.end(),
            [&is_soluable](unsigned int extruder_id) { return ! is_soluable.get_at(extruder_id); });
        // There should be a non-soluble extruder available.
        assert(it_nonsoluble != layer_tools.extruders.end());
        return it_nonsoluble == layer_tools.extruders.end() ? layer_tools.extruders.front() : *it_nonsoluble;
    } else {
        return configured_extruder - 1;
    }
}

std::vector<SupportPath> get_support_extrusions(
    const unsigned int extruder_id,
    const GCode::ObjectLayerToPrint &layer_to_print,
    unsigned int support_extruder,
    unsigned int interface_extruder,
    const PathSmoothingFunction &smooth_path,
    std::optional<Point> &previous_position
) {
    if (const SupportLayer &support_layer = *layer_to_print.support_layer;
        !support_layer.support_fills.entities.empty()) {
        ExtrusionRole role = support_layer.support_fills.role();
        bool has_support = role.is_mixed() || role.is_support_base();
        bool has_interface = role.is_mixed() || role.is_support_interface();

        bool extrude_support = has_support && support_extruder == extruder_id;
        bool extrude_interface = has_interface && interface_extruder == extruder_id;

        if (extrude_support || extrude_interface) {
            ExtrusionEntitiesPtr entities_cache;
            const ExtrusionEntitiesPtr &entities = extrude_support && extrude_interface ?
                support_layer.support_fills.entities :
                entities_cache;
            if (!extrude_support || !extrude_interface) {
                auto role = extrude_support ? ExtrusionRole::SupportMaterial :
                                              ExtrusionRole::SupportMaterialInterface;
                entities_cache.reserve(support_layer.support_fills.entities.size());
                for (ExtrusionEntity *ee : support_layer.support_fills.entities)
                    if (ee->role() == role)
                        entities_cache.emplace_back(ee);
            }
            std::vector<SupportPath> paths;
            for (const ExtrusionEntityReference &entity_reference : chain_extrusion_references(entities)) {
                auto collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity_reference.extrusion_entity())};
                const bool is_interface{entity_reference.extrusion_entity().role() != ExtrusionRole::SupportMaterial};
                if (collection != nullptr) {
                    for (const ExtrusionEntity * sub_entity : *collection) {
                        std::optional<InstancePoint> last_position{get_instance_point(previous_position, {0, 0})};
                        auto [path, _]{smooth_path(nullptr, nullptr, {*sub_entity, entity_reference.flipped()}, extruder_id, last_position, std::nullopt)};
                        if (!path.empty()) {
                            paths.push_back({std::move(path), is_interface});
                        }
                        previous_position = get_gcode_point(last_position, {0, 0});
                    }
                } else {
                    std::optional<InstancePoint> last_position{get_instance_point(previous_position, {0, 0})};
                    auto [path, _]{smooth_path(nullptr, nullptr, entity_reference, extruder_id, last_position, std::nullopt)};
                    if (!path.empty()) {
                        paths.push_back({std::move(path), is_interface});
                    }
                    previous_position = get_gcode_point(last_position, {0, 0});
                }
            }
            return paths;
        }
    }
    return {};
}

std::vector<OverridenExtrusions> get_overriden_extrusions(
    const Print &print,
    const GCode::ObjectsLayerToPrint &layers,
    const LayerTools &layer_tools,
    const std::vector<InstanceToPrint> &instances_to_print,
    const unsigned int extruder_id,
    const PathSmoothingFunction &smooth_path,
    std::optional<Point> &previous_position,
    const Routes::Planner *routes
) {
    std::vector<OverridenExtrusions> result;

    for (const InstanceToPrint &instance : instances_to_print) {
        if (const Layer *layer = layers[instance.object_layer_to_print_id].object_layer; layer) {
            const auto should_pick_extrusion = [&layer_tools, &instance, &extruder_id](const ExtrusionEntityCollection &entity_collection,
                                       const PrintRegion &region) {
                if (!is_overriden(entity_collection, layer_tools, instance.instance_id)) {
                    return false;
                }

                if (get_extruder_id(
                        entity_collection, layer_tools, region, instance.instance_id
                    ) != static_cast<int>(extruder_id)) {
                    return false;
                }
                return true;
            };

            const PrintObject &print_object{instance.print_object};
            const Point &offset{print_object.instances()[instance.instance_id].shift};

            std::vector<SliceExtrusions> slices_extrusions{get_slices_extrusions(
                print, *layer, should_pick_extrusion, smooth_path, offset, extruder_id, previous_position, routes
            )};
            result.push_back({offset, std::move(slices_extrusions)});
        }
    }
    return result;
}

std::vector<NormalExtrusions> get_normal_extrusions(
    const Print &print,
    const GCode::ObjectsLayerToPrint &layers,
    const LayerTools &layer_tools,
    const std::vector<InstanceToPrint> &instances_to_print,
    const unsigned int extruder_id,
    const PathSmoothingFunction &smooth_path,
    std::optional<Point> &previous_position,
    const Routes::Planner *routes
) {
    std::vector<NormalExtrusions> result;

    for (std::size_t i{0}; i < instances_to_print.size(); ++i) {
        const InstanceToPrint &instance{instances_to_print[i]};
        const PrintObject &print_object = instance.print_object;
        const Point &offset = print_object.instances()[instance.instance_id].shift;

        result.emplace_back();
        result.back().instance_offset = offset;

        if (layers[instance.object_layer_to_print_id].support_layer != nullptr) {
            result.back().support_extrusions = get_support_extrusions(
                extruder_id,
                layers[instance.object_layer_to_print_id],
                translate_support_extruder(instance.print_object.config().support_material_extruder.value, layer_tools, print.config().filament_soluble),
                translate_support_extruder(instance.print_object.config().support_material_interface_extruder.value, layer_tools, print.config().filament_soluble),
                smooth_path,
                previous_position
            );
        }

        if (const Layer *layer = layers[instance.object_layer_to_print_id].object_layer; layer) {
            const auto should_pick_extrusion{[&layer_tools, &instance, &extruder_id](const ExtrusionEntityCollection &entity_collection, const PrintRegion &region){
                if (is_overriden(entity_collection, layer_tools, instance.instance_id)) {
                    return false;
                }

                if (get_extruder_id(entity_collection, layer_tools, region, instance.instance_id) != static_cast<int>(extruder_id)) {
                    return false;
                }
                return true;
            }};

            result.back().slices_extrusions = get_slices_extrusions(
                print,
                *layer,
                should_pick_extrusion,
                smooth_path,
                offset,
                extruder_id,
                previous_position,
                routes
            );
        }
    }
    return result;
}

bool is_empty(const std::vector<SliceExtrusions> &extrusions) {
    for (const SliceExtrusions &slice_extrusions : extrusions) {
        for (const IslandExtrusions &island_extrusions : slice_extrusions.common_extrusions) {
            if (!island_extrusions.perimeters.empty() || !island_extrusions.infill_ranges.empty()) {
                return false;
            }
        }
        if (!slice_extrusions.ironing_extrusions.empty()) {
            return false;
        }
    }
    return true;
}

bool is_empty(const std::vector<SubPassExtrusions> &extrusions) {
    for (const SubPassExtrusions &e : extrusions)
        if (!e.perimeters.empty())
            return false;
    return true;
}

std::vector<SubPassExtrusions> extract_sub_pass_perimeters(
    const Print &print,
    const Layer &layer,
    const std::size_t pass,
    const LayerTools &layer_tools,
    const std::size_t instance_id,
    const unsigned extruder_id,
    const Point &offset,
    std::optional<Point> &previous_position,
    const PathSmoothingFunction &smooth_path
) {
    std::vector<SubPassExtrusions> result;
    for (const LayerRegion *layerm : layer.regions()) {
        const std::vector<ExtrusionEntityCollection> &passes = layerm->external_sub_passes();
        if (pass >= passes.size() || passes[pass].empty())
            continue;
        const ExtrusionEntityCollection &eec = passes[pass];
        const PrintRegion &region = print.get_print_region(layerm->region().print_region_id());
        if (get_extruder_id(eec, layer_tools, region, instance_id) != static_cast<int>(extruder_id))
            continue;

        result.push_back(SubPassExtrusions{&region, {}});
        std::vector<Perimeter> &perimeters = result.back().perimeters;
        const std::optional<InstancePoint> start_instance_point{get_instance_point(previous_position, offset)};
        const Point *start_near = start_instance_point ? &start_instance_point->local_point : nullptr;
        for (const ExtrusionEntityReference &reference : chain_extrusion_references(eec, start_near)) {
            const ExtrusionEntity *ee = &reference.extrusion_entity();
            if (auto *ep = dynamic_cast<const ExtrusionPath *>(ee); ep && ep->polyline.empty())
                continue;
            bool flipped{reference.flipped()};
            if (auto loop = dynamic_cast<const ExtrusionLoop *>(ee)) {
                const bool is_hole = loop->is_clockwise();
                flipped = print.config().prefer_clockwise_movements ? !is_hole : is_hole;
            }
            const ExtrusionEntityReference ref{*ee, flipped};
            std::optional<InstancePoint> last_position{get_instance_point(previous_position, offset)};
            // Real layer and region: the sub-pass loop gets the same seam as the layer's main loop (and scarf).
            auto [path, wipe_offset]{smooth_path(&layer, &region, ref, extruder_id, last_position, pass)};
            previous_position = get_gcode_point(last_position, offset);
            if (!path.empty())
                perimeters.push_back(Perimeter{std::move(path), flipped, ee, wipe_offset});
        }
    }
    return result;
}

bool is_empty(const ExtruderExtrusions &extruder_extrusions) {
    for (const OverridenExtrusions &overriden_extrusions : extruder_extrusions.overriden_extrusions) {
        if (!is_empty(overriden_extrusions.slices_extrusions)) {
            return false;
        }
    }
    for (const NormalExtrusions &normal_extrusions : extruder_extrusions.normal_extrusions) {
        if (!normal_extrusions.support_extrusions.empty()) {
            return false;
        }
        if (!is_empty(normal_extrusions.slices_extrusions)) {
            return false;
        }
    }
    return true;
}


std::vector<ExtruderExtrusions> get_extrusions(
    const Print &print,
    const GCode::WipeTowerIntegration *wipe_tower,
    const GCode::ObjectsLayerToPrint &layers,
    const bool is_first_layer,
    const LayerTools &layer_tools,
    const std::vector<InstanceToPrint> &instances_to_print,
    const std::map<unsigned int, std::pair<size_t, size_t>> &skirt_loops_per_extruder,
    unsigned current_extruder_id,
    const PathSmoothingFunction &smooth_path,
    bool get_brim,
    std::optional<Point> previous_position,
    const Routes::Planner *routes
) {
    unsigned toolchange_number{0};

    std::vector<ExtruderExtrusions> extrusions;
    for (const unsigned int extruder_id : layer_tools.extruders)
    {
        ExtruderExtrusions extruder_extrusions{extruder_id};

        if (layer_tools.has_wipe_tower && wipe_tower != nullptr) {
            const bool finish_wipe_tower{extruder_id == layer_tools.extruders.back()};
            if (finish_wipe_tower || is_toolchange_required(is_first_layer, layer_tools.extruders.back(), extruder_id, current_extruder_id)) {
                const bool ignore_sparse{print.config().wipe_tower_no_sparse_layers.value};
                if (const auto tool_change{wipe_tower->get_toolchange(toolchange_number, ignore_sparse)}) {
                    toolchange_number++;
                    previous_position = Point::new_scale(wipe_tower->transform_wt_pt(tool_change->end_pos));
                    current_extruder_id = tool_change->new_tool;
                    extruder_extrusions.wipe_tower_start = Point::new_scale(wipe_tower->transform_wt_pt(tool_change->start_pos));
                }
            }
        }


        if (auto loops_it = skirt_loops_per_extruder.find(extruder_id); loops_it != skirt_loops_per_extruder.end()) {
            const std::pair<size_t, size_t> loops = loops_it->second;
            for (std::size_t i = loops.first; i < loops.second; ++i) {
                bool reverse{false};
                if (auto loop = dynamic_cast<const ExtrusionLoop *>(print.skirt().entities[i])) {
                    const bool is_hole = loop->is_clockwise();
                    reverse = print.config().prefer_clockwise_movements ? !is_hole : is_hole;
                }
                const ExtrusionEntityReference entity{*print.skirt().entities[i], reverse};
                std::optional<InstancePoint> last_position{get_instance_point(previous_position, {0, 0})};
                auto [path, _]{smooth_path(nullptr, nullptr, entity, extruder_id, last_position, std::nullopt)};
                previous_position = get_gcode_point(last_position, {0, 0});
                extruder_extrusions.skirt.emplace_back(i, std::move(path));
            }
        }

        // Extrude brim with the extruder of the 1st region.
        if (get_brim) {
            for (const ExtrusionEntity *entity : print.brim().entities) {
                bool reverse{false};
                bool is_loop{false};
                if (auto loop = dynamic_cast<const ExtrusionLoop *>(entity)) {
                    const bool is_hole = loop->is_clockwise();
                    is_loop = true;
                    reverse = print.config().prefer_clockwise_movements ? !is_hole : is_hole;
                }
                const ExtrusionEntityReference entity_reference{*entity, reverse};

                std::optional<InstancePoint> last_position{get_instance_point(previous_position, {0, 0})};
                auto [path, _]{smooth_path(nullptr, nullptr, entity_reference, extruder_id, last_position, std::nullopt)};
                previous_position = get_gcode_point(last_position, {0, 0});
                extruder_extrusions.brim.push_back({std::move(path), is_loop});
            }
            get_brim = false;
        }

        using GCode::ExtrusionOrder::get_overriden_extrusions;
        bool is_anything_overridden = layer_tools.wiping_extrusions().is_anything_overridden();
        if (is_anything_overridden) {
            extruder_extrusions.overriden_extrusions = get_overriden_extrusions(
                print, layers, layer_tools, instances_to_print, extruder_id, smooth_path,
                previous_position, routes
            );
        }

        using GCode::ExtrusionOrder::get_normal_extrusions;
        extruder_extrusions.normal_extrusions = get_normal_extrusions(
            print, layers, layer_tools, instances_to_print, extruder_id, smooth_path,
            previous_position, routes
        );

        extrusions.push_back(std::move(extruder_extrusions));
    }
    return extrusions;
}

std::optional<FirstPoint> get_first_point(const SmoothPath &path) {
    for (const SmoothPathElement & element : path) {
        if (!element.path.empty()) {
            return FirstPoint{element.path.front()};
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<SmoothPath> &smooth_paths) {
    for (const SmoothPath &path : smooth_paths) {
        if (auto result = get_first_point(path)) {
            return result;
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<InfillRange> &infill_ranges) {
    for (const InfillRange &infill_range : infill_ranges) {
        if (auto result = get_first_point(infill_range.items)) {
            return result;
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<Perimeter> &perimeters) {
    for (const Perimeter &perimeter : perimeters) {
        if (auto result = get_first_point(perimeter.smooth_path)) {
            result->perimeter = perimeter.extrusion_entity;
            result->part = perimeter.part;
            return result;
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<IslandExtrusions> &extrusions) {
    for (const IslandExtrusions &island : extrusions) {
        if (island.infill_first) {
            if (auto result = get_first_point(island.infill_ranges)) {
                return result;
            }
            if (auto result = get_first_point(island.perimeters)) {
                return result;
            }
        } else {
            if (auto result = get_first_point(island.perimeters)) {
                return result;
            }
            if (auto result = get_first_point(island.infill_ranges)) {
                return result;
            }
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<SliceExtrusions> &extrusions) {
    for (const SliceExtrusions &slice : extrusions) {
        if (auto result = get_first_point(slice.common_extrusions)) {
            return result;
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const ExtruderExtrusions &extrusions) {
    for (const auto&[_, path] : extrusions.skirt) {
        if (auto result = get_first_point(path)) {
            return result;
        };
    }
    for (const BrimPath &brim_path : extrusions.brim) {
        if (auto result = get_first_point(brim_path.path)) {
            return result;
        };
    }
    for (const OverridenExtrusions &overriden_extrusions : extrusions.overriden_extrusions) {
        if (auto result = get_first_point(overriden_extrusions.slices_extrusions)) {
            result->segment.point += overriden_extrusions.instance_offset;
            return result;
        }
    }

    for (const NormalExtrusions &normal_extrusions : extrusions.normal_extrusions) {
        for (const SupportPath &support_path : normal_extrusions.support_extrusions) {
            if (auto result = get_first_point(support_path.path)) {
                result->segment.point += normal_extrusions.instance_offset;
                return result;
            }
        }
        if (auto result = get_first_point(normal_extrusions.slices_extrusions)) {
            result->segment.point += normal_extrusions.instance_offset;
            return result;
        }
    }

    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<ExtruderExtrusions> &extrusions) {
    if (extrusions.empty()) {
        return std::nullopt;
    }

    if (extrusions.front().wipe_tower_start) {
        return FirstPoint{{*(extrusions.front().wipe_tower_start)}};
    }

    for (const ExtruderExtrusions &extruder_extrusions : extrusions) {
        if (auto result = get_first_point(extruder_extrusions)) {
            return result;
        }
    }

    return std::nullopt;
}

const PrintInstance * get_first_instance(
    const std::vector<ExtruderExtrusions> &extrusions,
    const std::vector<InstanceToPrint> &instances_to_print
) {
    if (instances_to_print.empty()) {
        return nullptr;
    }

    for (const ExtruderExtrusions &extruder_extrusions : extrusions) {
        if (!extruder_extrusions.overriden_extrusions.empty()) {
            for (std::size_t i{0}; i < instances_to_print.size(); ++i) {
                const OverridenExtrusions &overriden_extrusions{extruder_extrusions.overriden_extrusions[i]};
                if (!is_empty(overriden_extrusions.slices_extrusions)) {
                    const InstanceToPrint &instance{instances_to_print[i]};
                    return &instance.print_object.instances()[instance.instance_id];
                }
            }
        }
        for (std::size_t i{0}; i < instances_to_print.size(); ++i) {
            const InstanceToPrint &instance{instances_to_print[i]};
            const std::vector<SupportPath> &support_extrusions{extruder_extrusions.normal_extrusions[i].support_extrusions};
            const std::vector<SliceExtrusions> &slices_extrusions{extruder_extrusions.normal_extrusions[i].slices_extrusions};

            if (!support_extrusions.empty() || !is_empty(slices_extrusions)) {
                return &instance.print_object.instances()[instance.instance_id];
            }
        }
    }
    const InstanceToPrint &instance{instances_to_print.front()};
    return &instance.print_object.instances()[instance.instance_id];
}

}

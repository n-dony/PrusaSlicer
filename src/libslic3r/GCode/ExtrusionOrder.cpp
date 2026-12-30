#include "ExtrusionOrder.hpp"

#include <algorithm>
#include <cassert>
#include <cinttypes>
#include <limits>
#include <tuple>
#include <unordered_set>

#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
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

// Smooths one wall line for a nozzle at `previous_position` and adds it to `result`. `start_at`: as in
// PathSmoothingFunction.
void add_perimeter(
    std::vector<Perimeter> &result,
    const Print &print,
    const Layer &layer,
    const ExtrusionEntity &ee,
    const Routes::Part part,
    const PrintRegion &of_line,
    const unsigned extruder_id,
    const Point &offset,
    std::optional<Point> &previous_position,
    const PathSmoothingFunction &smooth_path,
    const Point *start_at
) {
    if (auto *ep = dynamic_cast<const ExtrusionPath *>(&ee); ep && ep->polyline.empty()) return; // skip voided combine_perimeters paths
    std::optional<InstancePoint> last_position{get_instance_point(previous_position, offset)};
    bool reverse_loop{false};
    if (auto loop = dynamic_cast<const ExtrusionLoop *>(&ee)) {
        const bool is_hole = loop->is_clockwise();
        reverse_loop = print.config().prefer_clockwise_movements ? !is_hole : is_hole;
    }
    auto [path, wipe_offset]{smooth_path(&layer, &of_line, ExtrusionEntityReference{ee, reverse_loop}, extruder_id, last_position, std::nullopt, start_at)};
    previous_position = get_gcode_point(last_position, offset);
    if (part != Routes::Part::Whole) {
        Routes::to_half(path, part);
    }
    if (!path.empty()) {
        result.push_back(Perimeter{std::move(path), reverse_loop, &ee, wipe_offset, part, &of_line});
    }
}

std::vector<Perimeter> extract_perimeter_extrusions(
    const Print &print,
    const Layer &layer,
    const LayerIsland &island,
    const ExtractEntityPredicate &should_pick_extrusion,
    const unsigned extruder_id,
    const Point &offset,
    std::optional<Point> &previous_position,
    const PathSmoothingFunction &smooth_path,
    const JoinedPath::RoutesView *routes,
    PrintedOrders &printed,
    // Lines which are printed later, in the middle of the infill.
    const std::unordered_set<const ExtrusionEntity *> &left_out
) {
    std::vector<Perimeter> result;

    const LayerRegion &layerm = *layer.get_region(island.perimeters.region());
    const PrintRegion &region = print.get_print_region(layerm.region().print_region_id());

    const auto add = [&](const ExtrusionEntity *ee, const Routes::Part part, const PrintRegion &of_line) {
        if (left_out.count(ee) == 0) {
            add_perimeter(result, print, layer, *ee, part, of_line, extruder_id, offset, previous_position, smooth_path,
                nullptr);
        }
    };
    // Half height prints the lines of an island in an order of its own, some of them in two halves. Parts which
    // nearly touch share one order, also those of other regions: it is printed with the first of them.
    const auto add_order = [&](const std::vector<Routes::PrintedLine> &order) {
        if (!printed.insert(&order).second) {
            return;
        }
        for (const Routes::PrintedLine &line : order) {
            // The lines of an island which a planner orders are printed with their own island.
            if (!routes->gives_way(line.entity)) {
                add(line.entity, line.part,
                    line.region == nullptr ? region : print.get_print_region(line.region->print_region_id()));
            }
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
            auto [path, _]{smooth_path(&layer, &region, extrusion_reference, extruder_id, last_position, std::nullopt, nullptr)};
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

// A hole set of an island which waits for the infill.
struct Waiting
{
    HoleWalls::WallSet set;
    double wall_width{0.}; // the widest of its paths, mm
    HoleWalls::Stop stop{};
    std::vector<Perimeter> perimeters{}; // smoothed from the stop, in the last round
    // As the planner of the routes chose it: the lines in the order and the parts in which they are printed.
    std::vector<Routes::PrintedLine> printed{};
    // Of a set with lowered paths: its ramp, none where its line starts at the stop.
    bool lowered{false};
    std::optional<HoleWalls::Ramp> ramp{};
    HoleWalls::RampShape shape{};
};

void count(const HoleWalls::Export &holes, const Layer &layer, const HoleWalls::Outcome outcome)
{
    HoleWalls::Counted &counted{holes.report[layer.object()].of[outcome]};
    ++counted.sets;
    counted.layers.insert(layer.print_z);
}

// The hole sets of the island which may wait: those of the walls which this call prints, with all of its infill,
// where the setting of their region asks for it. An island with a route takes no part.
std::vector<Waiting> waiting_sets(
    const Print &print,
    const Layer &layer,
    const LayerIsland &island,
    const ExtractEntityPredicate &should_pick_extrusion,
    const ExtractEntityPredicate &should_pick_infill,
    const JoinedPath::RoutesView *routes,
    const HoleWalls::Export *holes
) {
    std::vector<Waiting> result;
    const bool test{static_cast<bool>(HoleWalls::stop_for_test)};
    if (print.config().spiral_vase || (!test && (holes == nullptr || !HoleWalls::any_hole_walls(*layer.object())))) {
        return result;
    }
    const LayerRegion &layerm = *layer.get_region(island.perimeters.region());
    const PrintRegion &region = print.get_print_region(layerm.region().print_region_id());

    bool has_infill{false}, all_infill{true};
    for_each_fill_run(layer, island, [&](const LayerRegion &of_fill, const auto &begin, const auto &end) {
        const PrintRegion &fill_region = print.get_print_region(of_fill.region().print_region_id());
        const ExtrusionEntitiesPtr of_run{infill_of_run(of_fill, begin, end)};
        has_infill = has_infill || !of_run.empty();
        all_infill = all_infill &&
            extract_infill_extrusions(of_fill.region(), of_fill.fills(), begin, end,
                [&](const ExtrusionEntityCollection &eec, const PrintRegion &) { return should_pick_infill(eec, fill_region); }) ==
            of_run;
    });
    if (test && (print.config().infill_first || !all_infill)) {
        return result;
    }

    for (const uint32_t perimeter_id : island.perimeters) {
        const auto *eec{dynamic_cast<const ExtrusionEntityCollection *>(layerm.perimeters().entities[perimeter_id])};
        if (eec == nullptr || eec->empty() || !should_pick_extrusion(*eec, region)) {
            continue;
        }
        if (routes != nullptr && (routes->order_of(eec) != nullptr ||
                std::any_of(eec->entities.begin(), eec->entities.end(),
                    [routes](const ExtrusionEntity *line) { return routes->find(line) != nullptr; }))) {
            return {};
        }
        double widest{0.};
        for (const ExtrusionEntity *line : eec->entities) {
            for (const ExtrusionPath *path : Routes::paths_of(*line)) {
                widest = std::max(widest, double(path->width()));
            }
        }
        for (HoleWalls::WallSet &set : HoleWalls::hole_sets(*eec, widest + HoleWalls::ApartMargin)) {
            HoleWalls::RampShape shape;
            if (!test) {
                const PrintRegion &deciding{Routes::deciding_region(layer, layerm, set.lines)};
                shape = HoleWalls::ramp_shape(deciding.config());
                if (deciding.config().hole_walls_order.value == HoleWallsOrder::BeforeInfill) {
                    continue;
                }
                if (const auto outcome{HoleWalls::cannot_wait(
                        print, layer, set, has_infill, all_infill, holes->seams, holes->may_wait)}) {
                    count(*holes, layer, *outcome);
                    continue;
                }
            }
            result.push_back({std::move(set), widest});
            result.back().shape = shape;
        }
    }
    return result;
}

// Whether the extruder of this call prints all infill of the island.
bool picks_all_infill(
    const Print &print,
    const Layer &layer,
    const LayerIsland &island,
    const ExtractEntityPredicate &should_pick_infill
) {
    bool result{true};
    for_each_fill_run(layer, island, [&](const LayerRegion &of_fill, const auto &begin, const auto &end) {
        const PrintRegion &fill_region = print.get_print_region(of_fill.region().print_region_id());
        result = result &&
            extract_infill_extrusions(of_fill.region(), of_fill.fills(), begin, end,
                [&](const ExtrusionEntityCollection &eec, const PrintRegion &) { return should_pick_infill(eec, fill_region); }) ==
            infill_of_run(of_fill, begin, end);
    });
    return result;
}

// The hole sets which the planner of the routes has waiting, of the walls of the island which this call prints.
std::vector<Waiting> planned_visits(
    const Print &print,
    const Layer &layer,
    const LayerIsland &island,
    const ExtractEntityPredicate &should_pick_extrusion,
    const JoinedPath::RoutesView *routes
) {
    std::vector<Waiting> result;
    if (routes == nullptr) {
        return result;
    }
    const LayerRegion &layerm = *layer.get_region(island.perimeters.region());
    const PrintRegion &region = print.get_print_region(layerm.region().print_region_id());
    for (const uint32_t perimeter_id : island.perimeters) {
        const auto *eec{dynamic_cast<const ExtrusionEntityCollection *>(layerm.perimeters().entities[perimeter_id])};
        const std::vector<Routes::HoleVisit> *visits{eec != nullptr ? routes->visits_of(eec) : nullptr};
        if (visits == nullptr || !should_pick_extrusion(*eec, region)) {
            continue;
        }
        for (const Routes::HoleVisit &visit : *visits) {
            Waiting waiting;
            for (const Routes::PrintedLine &line : visit.lines) {
                waiting.set.lines.push_back(line.entity);
            }
            waiting.stop = visit.stop;
            waiting.printed = visit.lines;
            waiting.lowered = visit.starts.has_value();
            waiting.ramp = visit.ramp;
            waiting.shape = visit.shape;
            result.push_back(std::move(waiting));
        }
    }
    return result;
}

// The widest line of the fills, mm.
double widest_of(const std::vector<FillLine> &fills)
{
    double result{0.};
    for (const FillLine &fill : fills) {
        for (const ExtrusionPath *path : Routes::paths_of(*fill.entity)) {
            result = std::max(result, double(path->width()));
        }
    }
    return result;
}

// Why the walls of a set, smoothed from their stop, cannot wait after all; nothing: they wait. `limit`: a travel
// this long retracts, mm.
std::optional<HoleWalls::Outcome> unfit(
    const Waiting &waiting, const Layer &layer, const double limit, const HoleWalls::Export &holes
) {
    if (waiting.perimeters.empty()) {
        return HoleWalls::Outcome::NoInfill;
    }
    for (const Perimeter &perimeter : waiting.perimeters) {
        const auto *loop{dynamic_cast<const ExtrusionLoop *>(perimeter.extrusion_entity)};
        if (loop == nullptr || !HoleWalls::is_outer_line(*loop)) {
            continue;
        }
        const std::function<bool(const Vec2d &)> blocked{holes.seams.blocked_places(&layer, *loop)};
        if (blocked && blocked(unscaled(perimeter.smooth_path.front().path.front().point))) {
            return HoleWalls::Outcome::BlockedStart;
        }
    }
    const Point &stop{waiting.stop.point};
    const Point &first{waiting.perimeters.front().smooth_path.front().path.front().point};
    const Point &last{waiting.perimeters.back().smooth_path.back().path.back().point};
    const double hop{unscaled(std::max((first - stop).cast<double>().norm(), (stop - last).cast<double>().norm()))};
    if (hop >= limit) {
        return HoleWalls::too_far(holes.report[layer.object()], hop);
    }
    return std::nullopt;
}

// The walls of a waiting set as they are printed from its stop: each line starts nearest to where the one before it
// ends, the first nearest to the stop.
std::vector<Perimeter> perimeters_of(
    const Waiting &waiting,
    const Print &print,
    const Layer &layer,
    const PrintRegion &region,
    const unsigned extruder_id,
    const Point &offset,
    const PathSmoothingFunction &smooth_path
) {
    std::vector<Perimeter> result;
    Point start_at{waiting.stop.point};
    std::optional<Point> position{get_gcode_point(InstancePoint{start_at}, offset)};
    const auto add = [&](const ExtrusionEntity &line, const Routes::Part part, const PrintRegion &of_line) {
        add_perimeter(result, print, layer, line, part, of_line, extruder_id, offset, position, smooth_path, &start_at);
        if (position) {
            start_at = get_instance_point(*position, offset).local_point;
        }
    };
    if (waiting.printed.empty()) {
        for (const ExtrusionEntity *line : waiting.set.lines) {
            add(*line, Routes::Part::Whole, region);
        }
    } else {
        for (const Routes::PrintedLine &line : waiting.printed) {
            add(*line.entity, line.part, line.region != nullptr ? *line.region : region);
        }
    }
    return result;
}

// An infill item which a ramp makes, one element for each path of the line it runs along.
struct RampItem
{
    SmoothPath path;
    std::vector<RampElement> elements;
};

Geometry::ArcWelder::Segment ramp_point(const Point &point, const double height_fraction, const double e_fraction)
{
    return {point, 0.f, Geometry::ArcWelder::Orientation::CCW, float(height_fraction), float(e_fraction)};
}

// One pass of a ramp along `line`, the paths from the start of the ramp to the stop: `moves` with sections of a line
// of section 1. `ends`: the first and the last point, exactly. `made` turns the attributes of a path into those of the
// pass, and the share of a move into its flow.
RampItem ramp_item(const ExtrusionPaths &line, const std::vector<HoleWalls::RampMove> &moves,
    const std::pair<Point, Point> &ends, const bool reversed, const double height, const double most_speed,
    const std::function<std::pair<ExtrusionAttributes, double>(const ExtrusionAttributes &)> &made)
{
    // The paths and where each ends along the line, mm.
    std::vector<double> until;
    for (const ExtrusionPath &path : line) {
        until.push_back((until.empty() ? 0. : until.back()) + unscaled(path.length()));
    }

    RampItem item;
    double along{reversed ? until.back() : 0.};
    std::size_t of{std::numeric_limits<std::size_t>::max()};
    Point before{ends.first};
    for (std::size_t i = 1; i < moves.size(); ++i) {
        const double step{(moves[i].to - moves[i - 1].to).norm()};
        const double middle{along + (reversed ? -step : step) / 2.};
        along += reversed ? -step : step;
        const std::size_t path{std::min(line.size() - 1,
            std::size_t(std::lower_bound(until.begin(), until.end(), middle) - until.begin()))};
        const Point to{i + 1 == moves.size() ? ends.second : Point::new_scale(moves[i].to.x(), moves[i].to.y())};
        const auto [attributes, share]{made(line[path].attributes())};
        if (path != of) {
            of = path;
            item.path.push_back({attributes, {ramp_point(before, 1. - moves[i - 1].below / height, 1.)}});
            item.elements.push_back({double(line[path].mm3_per_mm()), most_speed});
        }
        item.path.back().path.push_back(
            ramp_point(to, 1. - moves[i].below / height, moves[i].section * share));
        before = to;
    }
    return item;
}

// A straight thread of the line's flow, at one height.
RampItem step_item(const ExtrusionPath &line, const Point &from, const Point &to, const double height_fraction,
    const double thread)
{
    RampItem item;
    item.path.push_back({line.attributes(),
        {ramp_point(from, height_fraction, thread), ramp_point(to, height_fraction, thread)}});
    item.elements.push_back({double(line.mm3_per_mm()), std::numeric_limits<double>::infinity(), true});
    return item;
}

void add_item(InfillRange &range, RampItem &&item)
{
    if (item.path.empty()) {
        return;
    }
    range.ramps.emplace(range.items.size(), std::move(item.elements));
    range.items.push_back(std::move(item.path));
}

// As extract_infill_ranges(), for an island with waiting sets: the fills as listed, each line with a stop cut there,
// and the walls of the set between the two parts.
std::vector<InfillRange> extract_infill_with_visits(
    const Print &print,
    const Layer &layer,
    const PrintRegion &island_region,
    const ExPolygon &boundary, // of the island
    const std::vector<FillLine> &fills,
    std::vector<Waiting> &waiting,
    const Point &offset,
    std::optional<Point> &previous_position,
    const PathSmoothingFunction &smooth_path,
    const unsigned extruder_id
) {
    std::stable_sort(waiting.begin(), waiting.end(), [](const Waiting &a, const Waiting &b) {
        return std::tie(a.stop.line, a.stop.at) < std::tie(b.stop.line, b.stop.at);
    });
    std::vector<InfillRange> result;
    const LayerRegion *layerm{nullptr};
    auto next{waiting.begin()};
    for (std::size_t i = 0; i < fills.size(); ++i) {
        const FillLine &fill{fills[i]};
        if (fill.region != layerm) {
            layerm = fill.region;
            result.push_back({{}, &print.get_print_region(layerm->region().print_region_id())});
        }
        InfillRange &range{result.back()};
        const auto smooth = [&](const ExtrusionEntityReference &reference) {
            std::optional<InstancePoint> last_position{get_instance_point(previous_position, offset)};
            // A closed line is split where the list says.
            if (dynamic_cast<const ExtrusionLoop *>(&reference.extrusion_entity()) != nullptr) {
                last_position = InstancePoint{fill.from};
            }
            auto [path, _]{smooth_path(&layer, range.region, reference, extruder_id, last_position, std::nullopt, nullptr)};
            if (!path.empty()) {
                range.items.push_back(std::move(path));
            }
            previous_position = get_gcode_point(last_position, offset);
        };
        const auto *path{dynamic_cast<const ExtrusionPath *>(fill.entity)};
        const auto *several{dynamic_cast<const ExtrusionMultiPath *>(fill.entity)};
        // A part of a cut line: one path, several, or none where it is nothing but the point of the cut.
        const auto smooth_part = [&](const ExtrusionPaths &part) {
            if (part.size() == 1) {
                smooth(ExtrusionEntityReference{part.front(), false});
            } else if (!part.empty()) {
                smooth(ExtrusionEntityReference{ExtrusionMultiPath{part}, false});
            }
        };
        std::optional<ExtrusionPaths> rest; // of the line, as printed, after its last stop
        double done{0.};
        for (; next != waiting.end() && next->stop.line == i; ++next) {
            const bool cuttable{(path != nullptr || several != nullptr) && next->stop.at > done};
            const auto whole = [&] {
                return rest ? *rest : path != nullptr ? ExtrusionPaths{*path} : several->paths;
            };
            const HoleWalls::RampShape shape{next->shape};
            if (next->ramp && cuttable) {
                // A set with a ramp begins and ends with a path.
                const Point first{next->perimeters.front().smooth_path.front().path.front().point};
                const Point last{next->perimeters.back().smooth_path.back().path.back().point};
                // Half height: the line goes down to the walls, and after them back over itself and on.
                const double start{std::max(done, next->ramp->from + HoleWalls::late_ramp_for_test)};
                auto [before, from_start]{HoleWalls::cut(whole(), !rest && fill.flipped, start - done)};
                auto [middle, after]{HoleWalls::cut(from_start, false, next->stop.at - start)};
                smooth_part(before);
                Points points;
                for (const ExtrusionPath &piece : middle) {
                    points.insert(points.end(), piece.polyline.points.begin() + (points.empty() ? 0 : 1),
                        piece.polyline.points.end());
                }
                const Point from{points.front()};
                const Point stop{points.back()};
                const double height{middle.front().height()};
                const double drop{next->ramp->drop};
                const HoleWalls::RampMoves moves{HoleWalls::ramp_moves(points,
                    {0., next->ramp->length, drop}, next->stop.at - start, 1., height, shape)};
                const std::vector<double> &jerk{print.config().machine_max_jerk_z.values};
                const double most{!jerk.empty() && jerk.front() > 0. ? jerk.front() * next->ramp->length / drop :
                    std::numeric_limits<double>::infinity()};
                add_item(range, ramp_item(middle, moves.down, {from, stop}, false, height, most,
                    [](const ExtrusionAttributes &of) { return std::make_pair(of, 1.); }));
                add_item(range, step_item(middle.back(), stop, first, 1. - drop / height, shape.thread));
                // Always laid: the way back starts below the layer, and a travel to there would cross the walls.
                range.visits.push_back({range.items.size(), &island_region, std::move(next->perimeters), true, true});
                add_item(range, step_item(middle.back(), last, stop, 1., shape.thread));
                // The way back and the refill lie in the wedge of the drop, so their height is the drop.
                const double wedge{(1. + shape.refill_extra) * drop / height};
                const auto refill = [&](const ExtrusionAttributes &of) {
                    ExtrusionAttributes attributes{of};
                    attributes.height = float(drop);
                    attributes.mm3_per_mm = of.mm3_per_mm * wedge;
                    return std::make_pair(attributes, 1. / wedge);
                };
                add_item(range, ramp_item(middle, moves.back, {stop, from}, true, drop,
                    std::numeric_limits<double>::infinity(), refill));
                add_item(range, ramp_item(middle, moves.forward, {from, stop}, false, drop,
                    std::numeric_limits<double>::infinity(), refill));
                rest = std::move(after);
                done = next->stop.at;
                previous_position = get_gcode_point(InstancePoint{stop}, offset);
                continue;
            }
            if (cuttable) {
                auto [before, after]{HoleWalls::cut(whole(), !rest && fill.flipped, next->stop.at - done)};
                smooth_part(before);
                rest = std::move(after);
                done = next->stop.at;
            }
            if (next->perimeters.empty()) {
                continue;
            }
            // Walls which are not lowered, and lowered ones of a line which starts at the stop: the ways are threads
            // of plastic at the height of the layer.
            const Point stop{next->stop.point};
            const Point first{next->perimeters.front().smooth_path.front().path.front().point};
            const Point last{next->perimeters.back().smooth_path.back().path.back().point};
            const std::vector<const ExtrusionPath *> paths{Routes::paths_of(*fill.entity)};
            const ExtrusionPath &at_stop{
                rest && !rest->empty() ? rest->front() : fill.flipped ? *paths.back() : *paths.front()};
            // At the start of a line the head comes from the line before, as to any line.
            if (!next->lowered && next->stop.at > 0. && HoleWalls::thread_fits(boundary, stop, first)) {
                add_item(range, step_item(at_stop, stop, first, 1., shape.thread));
            }
            const bool thread_back{HoleWalls::thread_fits(boundary, last, stop)};
            range.visits.push_back(
                {range.items.size(), &island_region, std::move(next->perimeters), false, thread_back});
            if (thread_back) {
                add_item(range, step_item(at_stop, last, stop, 1., shape.thread));
                previous_position = get_gcode_point(InstancePoint{stop}, offset);
            }
        }
        if (rest) {
            smooth_part(*rest);
        } else {
            smooth(ExtrusionEntityReference{*fill.entity, fill.flipped});
        }
    }
    result.erase(std::remove_if(result.begin(), result.end(),
                     [](const InfillRange &range) { return range.items.empty() && range.visits.empty(); }),
        result.end());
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
    const JoinedPath::RoutesView *routes,
    const HoleWalls::Export *holes,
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

        const auto walls = [&](const std::unordered_set<const ExtrusionEntity *> &left_out) {
            return extract_perimeter_extrusions(print, layer, island, should_pick_extrusion, extruder_id, offset,
                previous_position, smooth_path, routes, printed, left_out);
        };
        // Hole walls which the planner of the routes has waiting. The others of the island are its order.
        if (std::vector<Waiting> planned{planned_visits(print, layer, island, should_pick_extrusion, routes)};
            !planned.empty()) {
            std::unordered_set<const ExtrusionEntity *> left_out;
            for (const Waiting &set : planned) {
                left_out.insert(set.set.lines.begin(), set.set.lines.end());
            }
            island_extrusions.perimeters = walls(left_out);
            const bool may_wait{holes != nullptr && holes->may_wait && !print.config().infill_first &&
                picks_all_infill(print, layer, island, should_pick_infill)};
            std::vector<FillLine> fills;
            if (may_wait) {
                fills = printed_fills(layer, island, std::nullopt, start);
            }
            std::vector<Waiting> waiting;
            for (Waiting &set : planned) {
                std::optional<HoleWalls::Outcome> outcome;
                if (!may_wait) {
                    outcome = HoleWalls::Outcome::OtherExtruder;
                } else if (set.stop.line >= fills.size()) {
                    outcome = HoleWalls::Outcome::NoInfill;
                } else {
                    set.stop.at += HoleWalls::move_stop_for_test;
                    // The planner has checked the set; it is printed as planned.
                    set.perimeters = perimeters_of(set, print, layer, region, extruder_id, offset, smooth_path);
                }
                if (!outcome) {
                    count(*holes, layer, HoleWalls::Outcome::Waits);
                    waiting.push_back(std::move(set));
                    continue;
                }
                // With the other walls, before the infill.
                std::optional<Point> position{previous_position};
                for (const Routes::PrintedLine &line : set.printed) {
                    add_perimeter(island_extrusions.perimeters, print, layer, *line.entity, line.part,
                        line.region != nullptr ? *line.region : region, extruder_id, offset, position, smooth_path,
                        nullptr);
                }
                previous_position = position;
                if (holes != nullptr) {
                    count(*holes, layer, *outcome);
                }
            }
            island_extrusions.infill_ranges = waiting.empty() ?
                extract_infill_ranges(print, layer, island, offset, previous_position, should_pick_infill, smooth_path,
                    extruder_id, start) :
                extract_infill_with_visits(print, layer, region, island.boundary, fills, waiting, offset,
                    previous_position, smooth_path, extruder_id);
            continue;
        }

        // Hole walls which may wait for the infill. None with 'Infill before perimeters'; they are counted here.
        std::vector<Waiting> waiting{
            waiting_sets(print, layer, island, should_pick_extrusion, should_pick_infill, routes, holes)};
        if (print.config().infill_first) {
            island_extrusions.infill_ranges = extract_infill_ranges(
                print, layer, island, offset, previous_position, should_pick_infill, smooth_path, extruder_id, start
            );

            island_extrusions.perimeters = walls({});
            continue;
        }

        // The other walls are printed, and the fills are listed from where the nozzle is then. A set which cannot
        // wait goes back to the walls and the round starts again, as the order of the fills can change with it.
        const std::optional<Point> before{previous_position};
        std::vector<FillLine> fills;
        while (!waiting.empty()) {
            previous_position = before;
            std::unordered_set<const ExtrusionEntity *> left_out;
            for (const Waiting &set : waiting) {
                left_out.insert(set.set.lines.begin(), set.set.lines.end());
            }
            island_extrusions.perimeters = walls(left_out);
            const std::optional<InstancePoint> nozzle{get_instance_point(previous_position, offset)};
            fills = printed_fills(layer, island,
                nozzle ? std::optional<Point>{nozzle->local_point} : std::nullopt, start);
            const double infill_width{widest_of(fills)};
            const std::size_t count_before{waiting.size()};
            waiting.erase(std::remove_if(waiting.begin(), waiting.end(), [&](Waiting &set) {
                if (HoleWalls::stop_for_test) {
                    const std::optional<HoleWalls::Stop> stop{HoleWalls::stop_for_test(fills, set.set)};
                    if (stop) {
                        set.stop = *stop;
                        set.perimeters = perimeters_of(set, print, layer, region, extruder_id, offset, smooth_path);
                    }
                    return !stop;
                }
                const HoleWalls::Arrival arrival{
                    HoleWalls::arrival_at(fills, set.set, (infill_width + set.wall_width) / 2.)};
                std::optional<HoleWalls::Outcome> outcome;
                if (!arrival.stop) {
                    outcome = HoleWalls::Outcome::NoInfill;
                } else if (const std::optional<HoleWalls::Outcome> refused{HoleWalls::refused_by(arrival.role,
                               Routes::deciding_region(layer, layerm, set.set.lines).config().hole_walls_order.value)}) {
                    outcome = refused;
                } else {
                    set.stop = *arrival.stop;
                    set.perimeters = perimeters_of(set, print, layer, region, extruder_id, offset, smooth_path);
                    outcome = unfit(set, layer, print.config().retract_before_travel.get_at(extruder_id), *holes);
                }
                if (outcome) {
                    count(*holes, layer, *outcome);
                }
                return outcome.has_value();
            }), waiting.end());
            if (waiting.size() == count_before) {
                break;
            }
        }
        if (waiting.empty()) {
            previous_position = before;
            island_extrusions.perimeters = walls({});
            island_extrusions.infill_ranges = extract_infill_ranges(
                print, layer, island, offset, previous_position, should_pick_infill, smooth_path, extruder_id, start
            );
        } else {
            if (!HoleWalls::stop_for_test) {
                for (std::size_t i = 0; i < waiting.size(); ++i) {
                    count(*holes, layer, HoleWalls::Outcome::Waits);
                }
            }
            island_extrusions.infill_ranges = extract_infill_with_visits(print, layer, region, island.boundary,
                fills, waiting, offset, previous_position, smooth_path, extruder_id);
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
    const JoinedPath::RoutesView *routes,
    const HoleWalls::Export *holes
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
            holes, printed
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
                        auto [path, _]{smooth_path(nullptr, nullptr, {*sub_entity, entity_reference.flipped()}, extruder_id, last_position, std::nullopt, nullptr)};
                        if (!path.empty()) {
                            paths.push_back({std::move(path), is_interface});
                        }
                        previous_position = get_gcode_point(last_position, {0, 0});
                    }
                } else {
                    std::optional<InstancePoint> last_position{get_instance_point(previous_position, {0, 0})};
                    auto [path, _]{smooth_path(nullptr, nullptr, entity_reference, extruder_id, last_position, std::nullopt, nullptr)};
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
    const JoinedPath::RoutesView *routes,
    const HoleWalls::Export *holes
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
                print, *layer, should_pick_extrusion, smooth_path, offset, extruder_id, previous_position, routes,
                holes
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
    const JoinedPath::RoutesView *routes,
    const HoleWalls::Export *holes,
    const JoinedPath::Planners *planners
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
                routes,
                holes
            );
            // A path planned for this copy takes the place of its walls and infill.
            if (planners != nullptr) {
                JoinedPath::take_plan(*layer, instance.instance_id, offset, result.back().slices_extrusions,
                    previous_position, *planners);
            }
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
            auto [path, wipe_offset]{smooth_path(&layer, &region, ref, extruder_id, last_position, pass, nullptr)};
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
    const JoinedPath::RoutesView *routes,
    const HoleWalls::Export *holes,
    const JoinedPath::Planners *planners
) {
    unsigned toolchange_number{0};
    // Walls printed for wiping do not wait.
    std::optional<HoleWalls::Export> wiping;
    if (holes != nullptr) {
        wiping.emplace(HoleWalls::Export{holes->seams, holes->report, false});
    }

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
                auto [path, _]{smooth_path(nullptr, nullptr, entity, extruder_id, last_position, std::nullopt, nullptr)};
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
                auto [path, _]{smooth_path(nullptr, nullptr, entity_reference, extruder_id, last_position, std::nullopt, nullptr)};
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
                previous_position, routes, wiping ? &*wiping : nullptr
            );
        }

        using GCode::ExtrusionOrder::get_normal_extrusions;
        extruder_extrusions.normal_extrusions = get_normal_extrusions(
            print, layers, layer_tools, instances_to_print, extruder_id, smooth_path,
            previous_position, routes, holes, planners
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

std::optional<FirstPoint> get_first_point(const std::vector<Perimeter> &perimeters) {
    for (const Perimeter &perimeter : perimeters) {
        if (auto result = get_first_point(perimeter.smooth_path)) {
            result->perimeter = perimeter.extrusion_entity;
            result->part = perimeter.part;
            result->joined = perimeter.joined.get();
            return result;
        }
    }
    return std::nullopt;
}

std::optional<FirstPoint> get_first_point(const std::vector<InfillRange> &infill_ranges) {
    for (const InfillRange &infill_range : infill_ranges) {
        auto visit{infill_range.visits.begin()};
        for (std::size_t i = 0; i <= infill_range.items.size(); ++i) {
            for (; visit != infill_range.visits.end() && visit->before == i; ++visit) {
                if (auto result = get_first_point(visit->perimeters)) {
                    return result;
                }
            }
            if (i < infill_range.items.size()) {
                if (auto result = get_first_point(infill_range.items[i])) {
                    return result;
                }
            }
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

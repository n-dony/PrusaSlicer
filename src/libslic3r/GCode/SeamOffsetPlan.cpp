#include "libslic3r/GCode/SeamOffsetPlan.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <utility>

#include <boost/container/static_vector.hpp>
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

// D12: start points closer than this, in mean bead widths, start together.
constexpr double start_together{1.5};

// A point where a loop can be seen to start: its seam, or an end of its scarf. With the path there.
struct Start
{
    Vec2d point;
    double width, z_low, z_high;
    bool bridge;
};

using Starts = boost::container::static_vector<Start, 2>;

Starts starts_of(const Bead &bead, const boost::variant<Point, Scarf::Scarf> &seam)
{
    Starts starts;
    const auto add = [&](const Point &point) {
        const Vec2d at{unscaled(point)};
        const auto [distance, line, projected]{bead.lines.distance_from_lines_extra<false>(at)};
        const Bead::Span &span{bead.spans[bead.span_of_line[line]]};
        starts.push_back({at, span.width, span.z_low, span.z_high, span.bridge});
    };
    if (const Point *point{boost::get<Point>(&seam)}) {
        add(*point);
    } else {
        const Scarf::Scarf &scarf{boost::get<Scarf::Scarf>(seam)};
        add(scarf.start_point);
        add(scarf.end_point);
    }
    return starts;
}

bool touch(const Starts &first, const Starts &second)
{
    for (const Start &a : first)
        for (const Start &b : second)
            if (a.z_low < b.z_high - EPSILON && a.z_high > b.z_low + EPSILON &&
                (a.point - b.point).norm() < start_together * (a.width + b.width) / 2.)
                return true;
    return false;
}

struct PlannedLoop
{
    const ExtrusionLoop *loop;
    boost::variant<Point, Scarf::Scarf> seam;
    Starts starts;
    // A start which the plan moved is on an overhang, or on a painted blocker.
    bool on_overhang{}, on_blocker{};
};

// What the levels of one layer give.
struct LayerPlan
{
    // Main pass and external sub-layers.
    std::vector<PlannedLoop> loops;
    // The combined loops of the layers above which reach into this layer. Their seams are planned there.
    std::vector<const ExtrusionLoop *> upper_loops;
    // The two loops of each place where the holes menu gives both the same target.
    std::vector<std::pair<const ExtrusionLoop *, const ExtrusionLoop *>> hole_choice_conflicts;
};

// Judges a start which the plan moved by its path and by the closest point of the perimeters of the method's
// seams. Only those know the painting.
void judge_moved_start(
    PlannedLoop &planned, const Start &start, const std::vector<const Perimeters::Perimeter *> &perimeters
)
{
    planned.on_overhang = planned.on_overhang || start.bridge;

    const Perimeters::Perimeter *closest{nullptr};
    Perimeters::PointOnPerimeter at;
    double closest_distance{std::numeric_limits<double>::max()};
    for (const Perimeters::Perimeter *perimeter : perimeters) {
        const Perimeters::PointOnPerimeter candidate{
            Perimeters::project_point_to_perimeter(start.point, *perimeter)};
        const double distance{(candidate.position - start.point).squaredNorm()};
        if (distance < closest_distance) {
            closest = perimeter;
            at = candidate;
            closest_distance = distance;
        }
    }
    if (closest == nullptr)
        return;

    // A point on an edge is on an overhang or blocked when both ends of the edge are.
    const std::vector<Perimeters::PointClassification> &classes{closest->point_classifications};
    planned.on_overhang = planned.on_overhang ||
        (classes[at.previous_index] == Perimeters::PointClassification::overhang &&
         classes[at.next_index] == Perimeters::PointClassification::overhang);
    planned.on_blocker = planned.on_blocker ||
        (closest->point_types[at.previous_index] == Perimeters::PointType::blocker &&
         closest->point_types[at.next_index] == Perimeters::PointType::blocker);
}

// Appends the seams of one level.
void plan_one_level(
    LayerPlan &layer_plan,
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
    std::vector<const Perimeters::Perimeter *> perimeters;
    for (std::size_t i{0}; i < level.beads.size(); ++i) {
        const Bead &bead{level.beads[i]};
        if (!bead.external || bead.loop == nullptr || !bead.on_this_layer)
            continue;
        if (std::optional<MethodSeam> method{
                callbacks.method_seam(layer_index, bead, *level.regions[i], sub_pass)}) {
            externals.emplace(i, ExternalSeam{method->place, method->painted});
            if (method->perimeter != nullptr && !method->perimeter->positions.empty())
                perimeters.push_back(method->perimeter);
            method_seams.emplace(i, std::move(method->seam));
        }
    }

    const LevelPlan plan{plan_level(level.beads, externals, z_low, z_high, settings)};
    for (const auto &[hole, neighbour] : plan.hole_choice_pairs)
        layer_plan.hole_choice_conflicts.emplace_back(level.beads[hole].loop, level.beads[neighbour].loop);

    for (const Placement &placement : plan.placements) {
        const Bead &bead{level.beads[placement.bead]};
        // The internals of a sub-layer are printed on the main pass.
        if (sub_pass && !bead.external)
            continue;
        boost::variant<Point, Scarf::Scarf> seam{
            placement.keep_method_seam ?
                std::move(method_seams.at(placement.bead)) :
                callbacks.finalize(layer_index, bead, *level.regions[placement.bead], placement.at)};
        PlannedLoop planned{bead.loop, std::move(seam), {}};
        planned.starts = starts_of(bead, planned.seam);
        if (!placement.keep_method_seam)
            for (const Start &start : planned.starts)
                judge_moved_start(planned, start, perimeters);
        layer_plan.loops.push_back(std::move(planned));
    }
}

using StartsByLoop = std::unordered_map<const ExtrusionLoop *, const Starts *>;

// True when two loops printed in the layer start together. Two combined loops from above are compared on
// their own layer. `starts_by_loop` holds no joined loop.
bool starts_together(const LayerPlan &layer_plan, const StartsByLoop &starts_by_loop, const Joined &joined)
{
    for (std::size_t i{0}; i < layer_plan.loops.size(); ++i) {
        if (joined(layer_plan.loops[i].loop))
            continue;
        const Starts &starts{layer_plan.loops[i].starts};
        for (std::size_t j{i + 1}; j < layer_plan.loops.size(); ++j)
            if (!joined(layer_plan.loops[j].loop) && touch(starts, layer_plan.loops[j].starts))
                return true;
        for (const ExtrusionLoop *loop : layer_plan.upper_loops) {
            // A loop without a place, or a joined one, has no known start.
            const auto upper{starts_by_loop.find(loop)};
            if (upper != starts_by_loop.end() && touch(starts, *upper->second))
                return true;
        }
    }
    return false;
}

Report make_report(
    const PrintObject &print_object,
    const std::vector<LayerPlan> &layer_plans,
    const std::function<void()> &throw_if_canceled,
    const Joined &joined
)
{
    StartsByLoop starts_by_loop;
    for (const LayerPlan &layer_plan : layer_plans)
        for (const PlannedLoop &planned : layer_plan.loops)
            if (!joined(planned.loop))
                starts_by_loop.emplace(planned.loop, &planned.starts);

    Report report;
    // Layers are visited from the bottom: the first one counted gives the height.
    const auto count = [](std::size_t &layers, double &first_z, const double z) {
        if (layers++ == 0)
            first_z = z;
    };
    for (std::size_t i{0}; i < layer_plans.size(); ++i) {
        throw_if_canceled();
        const LayerPlan &layer_plan{layer_plans[i]};
        const double z{print_object.layers()[i]->print_z};
        if (starts_together(layer_plan, starts_by_loop, joined))
            count(report.layers_touching, report.first_touching_z, z);
        const auto any_loop = [&](bool PlannedLoop::*flag) {
            return std::any_of(layer_plan.loops.begin(), layer_plan.loops.end(), [&](const PlannedLoop &planned) {
                return planned.*flag && !joined(planned.loop);
            });
        };
        if (any_loop(&PlannedLoop::on_overhang))
            count(report.layers_on_overhang, report.first_overhang_z, z);
        if (any_loop(&PlannedLoop::on_blocker))
            count(report.layers_on_blocker, report.first_blocker_z, z);
        if (std::any_of(layer_plan.hole_choice_conflicts.begin(), layer_plan.hole_choice_conflicts.end(),
                [&](const auto &pair) { return !joined(pair.first) && !joined(pair.second); }))
            count(report.layers_hole_choice, report.first_hole_choice_z, z);
    }
    return report;
}

} // namespace

SeamTable plan_object(
    const PrintObject &print_object,
    const SettingsOfLayer &settings_of,
    const Callbacks &callbacks,
    const std::function<void()> &throw_if_canceled,
    Report *report,
    ReportWithout *report_without
)
{
    const bool prefer_clockwise{print_object.print()->config().prefer_clockwise_movements.value};
    // Shared with `report_without`, which outlives this call.
    const auto plans{std::make_shared<std::vector<LayerPlan>>(print_object.layer_count())};
    std::vector<LayerPlan> &layer_plans{*plans};

    tbb::parallel_for(
        tbb::blocked_range<std::size_t>(0, print_object.layer_count()),
        [&](const tbb::blocked_range<std::size_t> &range) {
            for (std::size_t i{range.begin()}; i < range.end(); ++i) {
                throw_if_canceled();
                const Settings settings{settings_of(i)};
                if (!settings.enabled)
                    continue;
                const Layer &layer{*print_object.layers()[i]};
                const Level main{main_level(print_object, i, prefer_clockwise)};
                for (const Bead &bead : main.beads)
                    if (!bead.on_this_layer && bead.loop != nullptr)
                        layer_plans[i].upper_loops.push_back(bead.loop);
                plan_one_level(
                    layer_plans[i], main, i, layer.print_z - layer.height, layer.print_z, std::nullopt,
                    settings, callbacks
                );

                for (std::size_t pass{0}; pass + 1 < layer.external_resolution(); ++pass) {
                    const Level level{sub_level(main, layer, pass, prefer_clockwise)};
                    if (level.beads.empty())
                        continue;
                    const double z_high{sub_pass_top(layer, pass)};
                    plan_one_level(
                        layer_plans[i], level, i, z_high - layer.height / double(layer.external_resolution()),
                        z_high, pass, settings, callbacks
                    );
                }
            }
        }
    );

    if (report != nullptr)
        *report = make_report(print_object, layer_plans, throw_if_canceled, [](const ExtrusionLoop *) { return false; });
    if (report_without != nullptr)
        *report_without = [&print_object, plans, throw_if_canceled](const Joined &joined) {
            return make_report(print_object, *plans, throw_if_canceled, joined);
        };

    SeamTable table;
    for (LayerPlan &layer_plan : layer_plans)
        for (PlannedLoop &planned : layer_plan.loops)
            table.emplace(planned.loop, std::move(planned.seam));
    return table;
}

std::vector<Bead> collect_beads(
    const PrintObject &print_object, const std::size_t layer_index, const bool prefer_clockwise
)
{
    return main_level(print_object, layer_index, prefer_clockwise).beads;
}

} // namespace Slic3r::Seams::Offset

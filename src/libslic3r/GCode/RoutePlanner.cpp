#include "RoutePlanner.hpp"

#include <algorithm>
#include <iterator>
#include <optional>
#include <set>

#include <boost/variant.hpp>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// What one layer adds to the table and to the report of its object.
struct LayerResult
{
    std::vector<Route> routes;
    std::set<Reason> reasons;
    bool lined_up{}; // a route is kept although all its joints line up (STEP-17)
};

Shape shape_of(const PrintObjectConfig &config)
{
    const double link{config.continuous_route_link_length.value};
    return {link, link * config.continuous_route_overlap.value / 100., config.continuous_route_ramp_length.value,
        config.continuous_route_crossing_taper.value / 100., config.continuous_route_steepness.value};
}

// The loop as one closed line in mm, going round clockwise or not as asked.
LoopLine loop_line(const ExtrusionLoop &loop, const bool clockwise)
{
    std::vector<Vec2d> points;
    std::vector<ExtrusionAttributes> attributes;
    for (const ExtrusionPath &path : loop.paths)
        // The paths of a loop join end to end: the first point of each but the first is there already.
        for (std::size_t i = points.empty() ? 0 : 1; i < path.polyline.size(); ++i) {
            if (!points.empty())
                attributes.push_back(path.attributes());
            points.push_back(unscaled(path.polyline.points[i]));
        }
    if (loop.is_clockwise() != clockwise) {
        std::reverse(points.begin(), points.end());
        std::reverse(attributes.begin(), attributes.end());
    }
    return make_loop_line(points, attributes);
}

// Arc length on the loop of the place nearest to `point`.
double arc_of(const LoopLine &line, const Vec2d &point)
{
    Linesf lines;
    for (std::size_t i = 0; i + 1 < line.points.size(); ++i)
        lines.emplace_back(line.points[i], line.points[i + 1]);
    const AABBTreeLines::LinesDistancer<Linef> distancer{std::move(lines)};
    const auto [distance, index, nearest]{distancer.distance_from_lines_extra<false>(point)};
    return line.arc[index] + (nearest - line.points[index]).norm();
}

void plan_wall(
    const Wall &wall,
    const ExtrusionEntityCollection &island,
    const Layer &layer,
    const PrintRegion &region,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements,
    LayerResult &result
)
{
    // Stream B (STEP-16): what refuses a wall is in RouteFallback.
    if (const std::optional<Reason> reason{wall_refusal(wall, layer, region)}) {
        result.reasons.insert(*reason);
        return;
    }

    const PrintObjectConfig &config{layer.object()->config()};
    const ExtrusionLoop &external{*wall.loops.back()};
    // As GCode::ExtrusionOrder prints the external: the whole wall goes that way round.
    const bool flipped{Seams::Offset::prints_reversed(external, prefer_clockwise_movements)};
    const bool clockwise{external.is_clockwise() != flipped};

    std::vector<LoopLine> lines;
    std::vector<double> lengths;
    for (const ExtrusionLoop *loop : wall.loops) {
        lines.push_back(loop_line(*loop, clockwise));
        lengths.push_back(lines.back().arc.back());
    }
    const double length{lengths.back()};

    // The wall coordinate is 0 at the seam of the external; D19: of a scarf, at its full-height point.
    // The position of the nozzle matters only to "Nearest" without an internal seam offset, and without
    // an offset no wall comes here.
    const boost::variant<Point, Seams::Scarf::Scarf> seam{
        seam_placer.place_seam(&layer, &region, external, flipped, Point::Zero())};
    const Seams::Scarf::Scarf *scarf{boost::get<Seams::Scarf::Scarf>(&seam)};
    const double seam_arc{arc_of(lines.back(), unscaled(scarf != nullptr ? scarf->end_point : boost::get<Point>(seam)))};

    const Shape shape{shape_of(config)};
    const double offset{Seams::Offset::Settings::from_config(config).length_on(length)};
    const auto plan_of{config.continuous_route.value == ContinuousRoute::OneCrossing ? one_crossing : half_loops};
    const PlanResult planned{plan_of({lengths, offset, shape})};
    if (!planned.plan) {
        result.reasons.insert(Reason::NoRoom); // a wall has two loops or more
        return;
    }
    const std::optional<Built> built{build(lines, *planned.plan, shape, seam_arc)};
    if (!built) {
        result.reasons.insert(Reason::Corner); // D18
        return;
    }
    // STEP-24 (after round 1): the check of RouteClearance on the lowered segments goes here.

    Route route{wall.loops, nullptr, to_smooth_path(built->samples, lines, layer.height), 0.,
        built->tightest_bend};
    route.steepest_rise = built->steepest_rise * layer.height;
    const auto first{std::find_if(island.entities.begin(), island.entities.end(), [&wall](const ExtrusionEntity *entity) {
        return std::find(wall.loops.begin(), wall.loops.end(), entity) != wall.loops.end();
    })};
    route.carrier = static_cast<const ExtrusionLoop *>(*first);
    for (const GCode::SmoothPathElement &element : route.path)
        route.max_mm3_per_mm = std::max(route.max_mm3_per_mm, double(element.path_attributes.mm3_per_mm));
    result.routes.push_back(std::move(route));
}

// `refusals`: those of the object. With any of them, nothing is planned and they are counted.
LayerResult plan_layer(
    const Layer &layer,
    const std::vector<Reason> &refusals,
    const Seams::Placer &seam_placer,
    const bool prefer_clockwise_movements
)
{
    LayerResult result;
    for (const LayerRegion *layer_region : layer.regions())
        for (const ExtrusionEntity *entity : layer_region->perimeters().entities) {
            const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)};
            if (island == nullptr || island->empty())
                continue;
            if (!refusals.empty()) {
                result.reasons.insert(refusals.begin(), refusals.end());
                continue;
            }
            const WallSearch search{find_walls(*island, layer.height)};
            for (const auto &[loop, issue] : search.refused)
                if (const std::optional<Reason> reason{reason_of(issue)})
                    result.reasons.insert(*reason);
            // STEP-15 (round 2): the thin walls of find_thin_walls() are asked once per layer, outside
            // this loop.
            for (const Wall &wall : search.walls)
                // Thin walls are not routed yet.
                if (!wall.two_externals)
                    plan_wall(wall, *island, layer, layer_region->region(), seam_placer,
                        prefer_clockwise_movements, result);
        }
    return result;
}

} // namespace

void Planner::init(
    const Print &print,
    const Seams::Placer &seam_placer,
    const PrintConfig &config,
    const std::function<void()> &throw_if_canceled
)
{
    m_routes.clear();
    m_table.clear();
    m_route_layers.clear();
    m_slowed.clear();
    m_reports.clear();
    if (config.spiral_vase.value)
        return;

    // STEP-24 (after round 1): the finished lines of RouteClearance are collected from `print` here, once
    // for all objects.
    for (const PrintObject *object : print.objects()) {
        const PrintObjectConfig &object_config{object->config()};
        if (object_config.continuous_route.value == ContinuousRoute::Off)
            continue;
        const std::vector<Reason> refusals{object_refusals(*object)};
        // Half height is not switched on yet (STEP-24): its walls stay normal.
        if (refusals.empty() && object_config.continuous_route.value == ContinuousRoute::HalfHeight)
            continue;

        // D14: the first layer, which on a raft is the first one above it, is left alone.
        const auto layers{object->layers()};
        if (layers.size() < 2)
            continue;
        std::vector<LayerResult> results(layers.size());
        tbb::parallel_for(tbb::blocked_range<std::size_t>(1, layers.size()),
            [&](const tbb::blocked_range<std::size_t> &range) {
                for (std::size_t i = range.begin(); i < range.end(); ++i) {
                    throw_if_canceled();
                    results[i] = plan_layer(*layers[i], refusals, seam_placer, config.prefer_clockwise_movements.value);
                }
            });

        Report &report{m_reports[object]};
        for (std::size_t i = 1; i < results.size(); ++i) {
            for (const Reason reason : results[i].reasons)
                ++report.normal.try_emplace(reason, 0, layers[i]->print_z).first->second.first;
            if (results[i].lined_up)
                ++report.lined_up_layers;
            if (!results[i].routes.empty())
                ++report.routed_layers;
            std::move(results[i].routes.begin(), results[i].routes.end(), std::back_inserter(m_routes));
            m_route_layers.resize(m_routes.size(), {object, i});
        }
    }

    if (change_route_for_test)
        for (Route &route : m_routes)
            change_route_for_test(route);

    for (std::size_t i = 0; i < m_routes.size(); ++i)
        for (const ExtrusionLoop *member : m_routes[i].members)
            m_table.emplace(member, i);
}

const Route *Planner::find(const ExtrusionEntity *entity) const
{
    const auto found{m_table.find(entity)};
    return found == m_table.end() ? nullptr : &m_routes[found->second];
}

void Planner::count_slowed(const ExtrusionEntity *entity) const
{
    const auto found{m_table.find(entity)};
    if (found == m_table.end())
        return;
    const std::pair<const PrintObject *, std::size_t> &layer{m_route_layers[found->second]};
    const std::lock_guard<std::mutex> lock{m_mutex};
    if (m_slowed.insert(layer).second)
        ++m_reports.at(layer.first).slowed_layers;
}

} // namespace Slic3r::GCode::Routes

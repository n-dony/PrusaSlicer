// Arachne 3D, stage 0, STEP-05: the order of real slices and the stops it keeps (arachne3d_order.hpp).

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <boost/filesystem.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <initializer_list>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/SVG.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include "arachne3d_links.hpp"
#include "arachne3d_order.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace RouteTest::Order3d;
namespace Account = RouteTest::Account;
using Catch::Approx;

namespace {

// ---- From a processed print: the layers from the second on.

void add_lines(std::vector<FillLine> &to, const ExtrusionEntity &entity)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *member : collection->entities)
            add_lines(to, *member);
    } else if (!entity.as_polyline().points.empty())
        to.push_back({&entity, false, nullptr, entity.first_point(), entity.last_point()});
}

std::vector<LayerIn> layers_of(const Print &print)
{
    std::map<long long, std::vector<const Layer *>> by_z;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            by_z[std::llround(layer->print_z * 1e4)].push_back(layer);

    struct Seen
    {
        BoundingBox box;
        int id;
    };
    std::map<std::pair<const PrintObject *, std::size_t>, std::vector<Seen>> before;
    std::map<const PrintObject *, std::set<const PrintRegion *>> regions_before;
    int next_id{0};
    double previous_z{0.};
    std::vector<LayerIn> result;
    std::size_t index{0};
    for (const auto &[z, layers] : by_z) {
        LayerIn in;
        in.z = layers.front()->print_z;
        in.height = layers.front()->height;
        for (const Layer *layer : layers) {
            const PrintObject *object{layer->object()};
            std::set<const PrintRegion *> used;
            std::size_t copy{0};
            for (const PrintInstance &instance : object->instances()) {
                std::vector<Seen> now;
                const auto key{std::make_pair(object, copy++)};
                for (const LayerSlice &slice : layer->lslices_ex)
                    for (const LayerIsland &island : slice.islands) {
                        if (!island.has_extrusions())
                            continue;
                        Island out;
                        out.shift = instance.shift;
                        if (!island.perimeters.empty()) {
                            const LayerRegion &region{*layer->get_region(island.perimeters.region())};
                            used.insert(&region.region());
                            const InfillPattern top{region.region().config().top_fill_pattern.value};
                            out.monotonic_top = top == ipMonotonic || top == ipMonotonicLines;
                            for (const uint32_t id : island.perimeters) {
                                const auto &walls{*static_cast<const ExtrusionEntityCollection *>(
                                    region.perimeters().entities[id])};
                                double widest{0.};
                                for (const ExtrusionEntity *line : walls.entities)
                                    for (const ExtrusionPath *path : Routes::paths_of(*line))
                                        widest = std::max(widest, double(path->width()));
                                std::set<const ExtrusionEntity *> held;
                                for (HoleWalls::WallSet &set :
                                    HoleWalls::hole_sets(walls, widest + HoleWalls::ApartMargin)) {
                                    held.insert(set.lines.begin(), set.lines.end());
                                    out.holes.push_back(std::move(set.lines));
                                }
                                for (const ExtrusionEntity *line : walls.entities)
                                    if (line->role() == ExtrusionRole::GapFill)
                                        add_lines(out.gaps, *line);
                                    else if (held.count(line) == 0)
                                        out.walls.push_back(line);
                            }
                        }
                        // Where its sparse infill lies and how long a link may be there (STEP-05B).
                        std::set<std::size_t> filled;
                        for (const LayerExtrusionRange &range : island.fills)
                            filled.insert(range.region());
                        for (const std::size_t id : filled) {
                            const LayerRegion &region{*layer->get_region(int(id))};
                            const ExPolygons sparse{intersection_ex(
                                to_expolygons(region.fill_surfaces().filter_by_type(stInternal)), ExPolygons{island.boundary})};
                            out.sparse_area.insert(out.sparse_area.end(), sparse.begin(), sparse.end());
                            const ConfigOptionFloatOrPercent &longest{region.region().config().infill_anchor_max};
                            out.link_cap = longest.percent ?
                                longest.value * 0.01 * region.flow(frInfill).spacing() :
                                longest.value;
                        }
                        for (const FillLine &line : GCode::ExtrusionOrder::printed_fills(*layer, island, std::nullopt))
                            (line.entity->role() == ExtrusionRole::GapFill ? out.gaps : out.fills).push_back(line);
                        // The export's list of fills leaves ironing out.
                        for (const LayerExtrusionRange &range : island.fills) {
                            const LayerRegion &region{*layer->get_region(range.region())};
                            for (const uint32_t id : range) {
                                std::vector<FillLine> lines;
                                add_lines(lines, *region.fills().entities[id]);
                                for (const FillLine &line : lines)
                                    if (line.entity->role() == ExtrusionRole::Ironing)
                                        out.ironing.push_back(line);
                            }
                        }
                        // The same part as on the layer below: the one its outline overlaps most.
                        BoundingBox box{get_extents(island.boundary)};
                        box.translate(instance.shift);
                        double most{0.};
                        out.id = -1;
                        for (const Seen &seen : before[key]) {
                            if (!seen.box.overlap(box))
                                continue;
                            const double wide{double(std::min(seen.box.max.x(), box.max.x()) -
                                std::max(seen.box.min.x(), box.min.x()))};
                            const double high{double(std::min(seen.box.max.y(), box.max.y()) -
                                std::max(seen.box.min.y(), box.min.y()))};
                            const bool taken{std::any_of(now.begin(), now.end(),
                                [&seen](const Seen &other) { return other.id == seen.id; })};
                            if (!taken && wide * high > most)
                                most = wide * high, out.id = seen.id;
                        }
                        if (out.id < 0)
                            out.id = next_id++;
                        now.push_back({box, out.id});
                        in.islands.push_back(std::move(out));
                    }
                before[key] = std::move(now);
            }
            if (regions_before.count(object) != 0 && regions_before[object] != used)
                in.range_border = true;
            regions_before[object] = used;
        }
        for (const PrintObject *object : print.objects())
            for (const SupportLayer *support : object->support_layers())
                if (std::llround(support->print_z * 1e4) == z) {
                    std::vector<FillLine> lines;
                    add_lines(lines, support->support_fills);
                    for (const PrintInstance &instance : object->instances())
                        for (const FillLine &line : lines)
                            in.support.push_back({line, instance.shift});
                }
        if (print.config().skirts.value > 0 && int(index) < print.config().skirt_height.value) {
            std::vector<FillLine> lines;
            add_lines(lines, print.skirt());
            for (const FillLine &line : lines)
                in.skirt.push_back({line, Point{0, 0}});
        }
        for (const CustomGCode::Item &item : print.model().custom_gcode_per_print_z().gcodes)
            if (item.print_z > previous_z + 1e-4 && item.print_z <= in.z + 1e-4)
                in.custom_gcode = true;
        previous_z = in.z;
        if (index++ > 0)
            result.push_back(std::move(in));
    }
    return result;
}

Settings settings_of(const Print &print)
{
    Settings settings;
    const PrintRegionConfig &region{print.objects().front()->layers().front()->regions().front()->region().config()};
    settings.link = region.continuous_route_link_length.value;
    settings.ramp = region.continuous_route_ramp_length.value;
    settings.shape = HoleWalls::ramp_shape(region);
    if (!print.config().nozzle_flat_diameter.values.empty() && print.config().nozzle_flat_diameter.values.front() > 0.)
        settings.flat = print.config().nozzle_flat_diameter.values.front();
    return settings;
}

std::vector<LayerOut> order_of(const std::vector<LayerIn> &layers, const Settings &settings, const bool pairs = false)
{
    Ordering ordering{settings};
    std::vector<LayerOut> result;
    for (std::size_t l = 0; l < layers.size(); ++l)
        if (pairs && l + 1 < layers.size()) {
            for (LayerOut &block : ordering.add_pair(layers[l], layers[l + 1]))
                result.push_back(std::move(block));
            ++l;
        } else
            result.push_back(ordering.add(layers[l]));
    return result;
}

// ---- What runs below the height of its layer.

// What stands of the lines laid before item `end` of the layer: all but the lower halves and where a line goes down.
std::vector<Routes::FinishedLine> standing_before(const LayerOut &layer, const std::size_t end)
{
    std::vector<Routes::FinishedLine> result;
    for (std::size_t k = 0; k < end; ++k) {
        const Item &item{layer.items[k]};
        if (item.part == Part::Low)
            continue;
        // The end of an infill line which goes down to a hole's wall does not stand.
        const Points path{item.lowered_end > 0. ?
                RouteTest::Order3d::detail::piece(item.path, 0., std::max(0., item.length() - item.lowered_end)) :
                item.path};
        for (std::size_t i = 1; i < path.size(); ++i)
            result.push_back({unscaled(path[i - 1]), unscaled(path[i]), item.width, layer.z});
    }
    return result;
}

// Whether `path`, printed half a layer low as part of item `i`, keeps clear of what stands.
bool clear_low(const LayerOut &layer, const std::size_t i, const Points &path, const Settings &settings)
{
    std::vector<Routes::LoweredSegment> low;
    for (std::size_t k = 1; k < path.size(); ++k)
        low.push_back({unscaled(path[k - 1]), unscaled(path[k]), layer.z - layer.height / 2.});
    return low.empty() || Routes::stays_clear(low, standing_before(layer, i), settings.flat);
}

// The stretch of a face which a face join from a lower half runs low: the step onto the face, then the climb on it.
Points low_start(const Item &item, const Settings &settings)
{
    return RouteTest::Order3d::detail::piece(item.path, 0., std::min(item.length(), 2. * settings.link));
}

// The lines with a move below the layer's height within reach of something higher which was printed before them: lower
// halves, where an infill line goes down to a hole's wall, and where a face begins low.
std::size_t too_near(const LayerOut &layer, const Settings &settings)
{
    std::size_t result{0};
    for (std::size_t i = 0; i < layer.items.size(); ++i) {
        const Item &item{layer.items[i]};
        Points low;
        if (item.part == Part::Low)
            low = item.path;
        else if (item.lowered_end > 0.)
            low = RouteTest::Order3d::detail::piece(
                item.path, std::max(0., item.length() - item.lowered_end), item.length());
        else if (layer.ways[i].join == std::string{"F1"} && item.part == Part::Full)
            low = low_start(item, settings);
        result += !clear_low(layer, i, low, settings);
    }
    return result;
}

// The contour's wall comes before all infill of its island: its lines laid after infill of their island.
std::size_t late_contour(const LayerOut &layer)
{
    std::size_t result{0};
    std::set<int> filled;
    for (const Item &item : layer.items) {
        if (item.what == What::Infill)
            filled.insert(item.island);
        result += item.what == What::Wall && !item.hole && filled.count(item.island) != 0;
    }
    return result;
}

// T15: a hole's wall comes before any infill within reach of it, but the tip it is entered from. The holes beside whose
// wall infill lies before the wall is laid; the line of infill which leads there is left out.
std::size_t early_infill(const LayerIn &in, const LayerOut &out)
{
    std::size_t result{0};
    for (const Island &island : in.islands)
        for (const auto &hole : island.holes) {
            const std::set<const ExtrusionEntity *> lines{hole.begin(), hole.end()};
            std::size_t first{out.items.size()};
            for (std::size_t i = 0; i < out.items.size() && first == out.items.size(); ++i)
                if (out.items[i].what == What::Wall && out.items[i].island == island.id &&
                    lines.count(out.items[i].entity) != 0)
                    first = i;
            std::size_t leading{first};
            for (std::size_t i = first; i-- > 0 && leading == first;)
                if (out.items[i].what == What::Infill && out.items[i].island == island.id)
                    leading = i;
            std::vector<RouteTest::Order3d::detail::Wall> walls;
            for (const ExtrusionEntity *entity : hole)
                if (auto wall{RouteTest::Order3d::detail::wall_of(*entity, island.shift)}; wall.points.size() > 1)
                    walls.push_back(std::move(wall));
            bool beside{false};
            for (std::size_t i = 0; i < first && !beside; ++i) {
                const Item &item{out.items[i]};
                if (item.what != What::Infill || item.island != island.id || i == leading)
                    continue;
                const double length{item.length()};
                for (const auto &wall : walls) {
                    const double reach{(item.width + wall.width) / 2. - 0.02};
                    BoundingBox box(wall.points);
                    box.offset(scaled(reach));
                    if (!box.overlap(BoundingBox(item.path)))
                        continue;
                    for (double at = 0.; at <= length && !beside; at += 0.2)
                        beside = RouteTest::Order3d::detail::nearest(
                                     wall.points, RouteTest::Order3d::detail::point_at(item.path, at))
                                     .distance < reach;
                }
            }
            result += beside;
        }
    return result;
}

// ---- The order as a list of lines for the shared count (path_account.hpp).

// The path of the first layer ends where the order begins: the way from there is not known and counted as none.
std::vector<Account::Bead> beads_of(const std::vector<LayerOut> &order)
{
    std::vector<Account::Bead> result;
    for (std::size_t l = 0; l < order.size(); ++l) {
        // A list made by hand may leave the layer's number out.
        const int layer{order[l].layer > 0 ? order[l].layer : int(l) + 2};
        for (std::size_t i = 0; i < order[l].items.size(); ++i) {
            const Item &item{order[l].items[i]};
            const Way &way{order[l].ways[i]};
            const Vec2d from{unscaled(item.path.front())}, to{unscaled(item.path.back())};
            if (result.empty())
                result.push_back({layer - 1, 0., item.island, 0, from, from});
            result.push_back({layer, order[l].z, item.island, 0, from, to, way.join.value_or(""), way.reason,
                way.refused});
        }
    }
    return result;
}

// What the order claims against its positions: a join between ends which no path could bridge or between two parts,
// and a way whose length is not the distance between its ends.
struct Claims
{
    std::size_t apart{0}, wrong_ways{0};
};

Claims claims_of(const std::vector<LayerOut> &order, const Settings &settings)
{
    Claims result;
    const Item *last{nullptr};
    for (const LayerOut &layer : order)
        for (std::size_t i = 0; i < layer.items.size(); ++i) {
            const Item &item{layer.items[i]};
            const double gap{last != nullptr ? distance_of(last->path.back(), item.path.front()) : 0.};
            if (layer.ways[i].join)
                result.apart += last == nullptr || last->island != item.island ||
                    gap > (last->width + item.width) / 2. + settings.reach_extra;
            else
                result.wrong_ways += std::abs(gap - layer.ways[i].length) > 1e-6;
            last = &item;
        }
    return result;
}

// ---- The count, taken from the finished order alone.

// The ways between two items of the order which no join covers.
std::size_t recount(const std::vector<LayerIn> &layers, const std::vector<LayerOut> &order, const Settings &settings)
{
    std::size_t result{0};
    const Item *last{nullptr};
    double previous_height{0.};
    for (std::size_t l = 0; l < order.size(); ++l) {
        Change change;
        change.height = l > 0 && std::abs(layers[l].height - previous_height) > 1e-4;
        change.range = layers[l].range_border;
        change.custom = layers[l].custom_gcode;
        change.unequal = layers[l].height > 0.21 - 1e-4 && layers[l].height < 0.27 + 1e-4;
        previous_height = layers[l].height;
        for (std::size_t i = 0; i < order[l].items.size(); ++i) {
            const Item &item{order[l].items[i]};
            Change now{change};
            now.first = last == nullptr;
            const auto found{last != nullptr ? join_case(*last, item, i == 0, now, settings) : std::nullopt};
            // A face join from a lower half is none where the face would begin low beside something finished.
            if (!found || (*found == "F1" && last->part == Part::Low && item.part == Part::Full &&
                              !clear_low(order[l], i, low_start(item, settings), settings)))
                ++result;
            last = &item;
        }
    }
    return result;
}

struct Totals
{
    std::map<std::string, std::size_t> stops;
    std::map<std::string, std::size_t> joins; // by case
    std::map<std::string, std::size_t> wide_joins; // of these, at a wide wall
    std::size_t layers{0}, joined_changes{0}, face_joins{0}, retractions{0};
    // Joins on a wall (W1 to W3) whose line is shorter than two join lengths for each line of its row: the one form
    // which meets the bar gives every change its own stretch and does not fit there.
    std::size_t short_loops{0};
    double travel{0.}; // mm

    std::size_t all() const
    {
        std::size_t result{0};
        for (const auto &[reason, count] : stops)
            result += count;
        return result;
    }
};

// The columns of the report: all layers, those with top solid infill, the other solid ones, the rest (sparse infill
// or walls only).
std::map<std::string, Totals> totals_of(
    const std::vector<LayerOut> &order, const double retract_from, const bool layer_change, const double link,
    const double wide = Settings{}.wide)
{
    std::map<std::string, Totals> result;
    const auto column{[&order](const std::size_t l) { return order[l].top ? "top" : order[l].solid ? "solid" : "rest"; }};
    bool face_before{false}; // whether the line before is a face
    for (std::size_t l = 0; l < order.size(); ++l) {
        const LayerOut &layer{order[l]};
        for (Totals *totals : {&result["all"], &result[column(l)]}) {
            ++totals->layers;
            for (std::size_t i = 0; i < layer.ways.size(); ++i) {
                const Way &way{layer.ways[i]};
                if (!way.join)
                    continue;
                ++totals->joins[*way.join];
                const Item &before{i > 0 ? layer.items[i - 1] : layer.items[i]};
                totals->wide_joins[*way.join] += widest_at(before, layer.items[i], *way.join) > wide;
                totals->short_loops += (*way.join == "W1" || *way.join == "W2" || *way.join == "W3") &&
                    layer.items[i].loop < 2. * layer.items[i].lines * link;
                totals->joined_changes += i == 0;
                totals->face_joins += layer.items[i].face || (i > 0 ? layer.items[i - 1].face : face_before);
            }
        }
        if (!layer.items.empty())
            face_before = layer.items.back().face;
    }
    // Today's program retracts at every layer change which is not joined, if set to: so does the shared count.
    const std::vector<Account::Bead> beads{beads_of(order)};
    for (const Account::Stop &stop : Account::stops_of(beads, {retract_from, layer_change})) {
        const Account::Bead &bead{beads[stop.bead]};
        const std::size_t l{std::size_t(bead.layer - 2)};
        for (Totals *totals : {&result["all"], &result[column(l)]}) {
            ++totals->stops[name_of(*bead.why) + (bead.detail.empty() ? std::string{} : " (" + bead.detail + ")")];
            totals->travel += stop.way;
            totals->retractions += stop.retraction;
        }
    }
    return result;
}

std::string report_of(const std::map<std::string, Totals> &totals)
{
    std::ostringstream out;
    for (const std::string column : {"all", "rest", "solid", "top"}) {
        const auto found{totals.find(column)};
        if (found == totals.end())
            continue;
        const Totals &t{found->second};
        const double per{100. / double(std::max<std::size_t>(1, t.layers))};
        out << "== " << column << " layers: " << t.layers << "\n";
        out << "stops " << t.all() << " (per 100 layers " << std::lround(per * double(t.all())) << "), joined layer changes "
            << t.joined_changes << ", joins on faces " << t.face_joins << ", travel " << t.travel / 1000.
            << " m, retractions " << t.retractions << ", wall joins on loops too short for their form " << t.short_loops
            << "\n";
        for (const auto &[reason, count] : t.stops)
            out << "  stop " << reason << ": " << count << " (per 100 layers " << double(count) * per << ")\n";
        for (const auto &[id, count] : t.joins) {
            const auto wide{t.wide_joins.find(id)};
            out << "  join " << id << ": " << count;
            if (wide != t.wide_joins.end() && wide->second > 0)
                out << ", at a wide wall " << wide->second;
            out << "\n";
        }
    }
    return out.str();
}

// ---- The picture of a layer and its list, for looking at and checking by hand.

const char *colour_of(const Item &item)
{
    switch (item.what) {
    case What::Wall: return item.part == Part::Low ? "blue" : item.part == Part::High ? "darkturquoise" : "black";
    case What::Infill: return "orange";
    case What::GapFill: return "purple";
    case What::Ironing: return "brown";
    default: break;
    }
    return "gray";
}

const char *what_of(const Item &item)
{
    switch (item.what) {
    case What::Wall: return item.hole ? "hole wall" : "wall";
    case What::Infill: return "infill";
    case What::GapFill: return "gap fill";
    case What::Support: return "support";
    case What::Skirt: return "skirt";
    case What::Ironing: return "ironing";
    }
    return "?";
}

void draw(const LayerOut &layer, const std::string &file)
{
    BoundingBox box;
    for (const Item &item : layer.items)
        box.merge(BoundingBox(item.path));
    if (!box.defined)
        return;
    SVG svg(file, box, scaled(3.));
    for (const Item &item : layer.items)
        svg.draw(Polyline{item.path}, colour_of(item), scaled(item.what == What::Wall ? 0.12 : 0.06));
    Point end{};
    for (std::size_t i = 0; i < layer.items.size(); ++i) {
        const Item &item{layer.items[i]};
        const Way &way{layer.ways[i]};
        if (way.join)
            svg.draw(item.path.front(), "green", scaled(0.18));
        else {
            if (i > 0)
                svg.draw(Line{end, item.path.front()}, "red", scaled(0.08));
            svg.draw(item.path.front(), "red", scaled(0.25));
            svg.draw_text(item.path.front() + Point(scaled(0.3), scaled(0.3)), name_of(*way.reason), "red", 6);
        }
        const Point middle{item.path[item.path.size() / 2]};
        svg.draw_text(middle, std::to_string(i + 1).c_str(), "black", 7);
        end = item.path.back();
    }
}

void list(const LayerOut &layer, std::FILE *file)
{
    std::fprintf(file, "== layer at z %.3f, height %.3f, %zu lines\n", layer.z, layer.height, layer.items.size());
    for (std::size_t i = 0; i < layer.items.size(); ++i) {
        const Item &item{layer.items[i]};
        const Way &way{layer.ways[i]};
        std::fprintf(file, "%4zu %-9s inset %d %-4s %s part %d len %7.2f from %8.3f,%8.3f to %8.3f,%8.3f  %s %s%s\n",
            i + 1, what_of(item), item.inset, item.face ? "face" : "", item.inner ? "inner" : "     ", item.island,
            item.length(), unscaled(item.path.front().x()), unscaled(item.path.front().y()),
            unscaled(item.path.back().x()), unscaled(item.path.back().y()),
            item.part == Part::Low ? "low " : item.part == Part::High ? "high" : "full",
            way.join ? ("join " + *way.join).c_str() : "STOP ", way.join ? "" : name_of(*way.reason));
    }
}

// ---- Plain shapes.

struct Sliced
{
    Print print;
    Model model;
    DynamicPrintConfig config;
};

std::unique_ptr<Sliced> sliced_shape(TriangleMesh mesh, const std::map<std::string, std::string> &more = {})
{
    auto result{std::make_unique<Sliced>()};
    result->config = DynamicPrintConfig::full_print_config();
    std::map<std::string, std::string> settings{{"perimeter_generator", "arachne"}, {"perimeters", "3"},
        {"fill_density", "10%"}, {"fill_pattern", "grid"}, {"layer_height", "0.15"}, {"first_layer_height", "0.2"},
        {"top_solid_layers", "3"}, {"bottom_solid_layers", "3"}, {"skirts", "0"}, {"continuous_route", "off"},
        {"automatic_infill_combination", "0"}, {"infill_every_layers", "1"}};
    for (const auto &[key, value] : more)
        settings[key] = value;
    for (const auto &[key, value] : settings)
        result->config.set_deserialize_strict(key, value);
    Test::init_print(std::vector<TriangleMesh>{std::move(mesh)}, result->print, result->model, result->config);
    result->print.process();
    return result;
}

TriangleMesh box() { return TriangleMesh{make_cube(30., 30., 2.)}; }

TriangleMesh three_islands()
{
    TriangleMesh result{make_cube(10., 10., 2.)};
    for (const double x : {18., 36.}) {
        TriangleMesh other{make_cube(10., 10., 2.)};
        other.translate(float(x), 0.f, 0.f);
        result.merge(other);
    }
    return result;
}

struct Shape
{
    const char *name;
    TriangleMesh mesh;
};

std::vector<Shape> shapes()
{
    return {{"box", box()}, {"cylinder", TriangleMesh{make_cylinder(15., 2.)}},
        {"plate with a hole", Test::mesh(Test::TestMesh::cube_with_hole)}, {"three islands", three_islands()}};
}

} // namespace

TEST_CASE("Arachne 3D order: every line once, none laid low beside a higher one, contour first", "[Arachne3D][Order]")
{
    for (Shape &shape : shapes()) {
        DYNAMIC_SECTION(shape.name)
        {
            const auto sliced{sliced_shape(std::move(shape.mesh))};
            const std::vector<LayerIn> layers{layers_of(sliced->print)};
            const Settings settings{settings_of(sliced->print)};
            const std::vector<LayerOut> order{order_of(layers, settings)};
            REQUIRE(order.size() == layers.size());
            for (std::size_t l = 0; l < order.size(); ++l) {
                const LayerOut &layer{order[l]};
                // Every line once, or in two halves; an infill line in pieces which add up to it.
                std::map<std::pair<const ExtrusionEntity *, int>, std::vector<Part>> parts;
                std::map<std::pair<const ExtrusionEntity *, int>, double> laid;
                for (const Item &item : layer.items) {
                    if (item.what == What::Wall)
                        parts[{item.entity, item.island}].push_back(item.part);
                    if (item.what == What::Infill)
                        laid[{item.entity, item.island}] += item.length();
                }
                for (const Island &island : layers[l].islands) {
                    std::vector<const ExtrusionEntity *> walls{island.walls};
                    for (const auto &hole : island.holes)
                        walls.insert(walls.end(), hole.begin(), hole.end());
                    for (const ExtrusionEntity *wall : walls) {
                        const std::vector<Part> &found{parts[{wall, island.id}]};
                        const bool full{found == std::vector<Part>{Part::Full}};
                        const bool halves{found == std::vector<Part>{Part::Low, Part::High}};
                        INFO("layer " << l << ", " << found.size() << " parts of a wall");
                        CHECK((full || halves));
                    }
                    for (const FillLine &line : island.fills) {
                        const double length{unscaled(line.entity->as_polyline().length())};
                        CHECK(laid[{line.entity, island.id}] == Approx(length).margin(0.1));
                    }
                }
                // No line is laid low within reach of something higher.
                INFO("layer " << l);
                CHECK(too_near(layer, settings) == 0);
                const Claims claims{claims_of(order, settings)};
                CHECK(claims.apart == 0);
                CHECK(claims.wrong_ways == 0);
                // The contour's wall comes before all infill of its island.
                std::map<int, bool> filled;
                for (const Item &item : layer.items) {
                    if (item.what == What::Infill)
                        filled[item.island] = true;
                    if (item.what == What::Wall && !item.hole) {
                        INFO("layer " << l);
                        CHECK_FALSE(filled[item.island]);
                    }
                }
            }
            // The two counts agree, and no stop is without a reason.
            std::size_t told{0};
            for (const LayerOut &layer : order)
                for (const Way &way : layer.ways) {
                    CHECK(bool(way.join) != bool(way.reason));
                    told += bool(way.reason);
                    if (way.reason)
                        CHECK(*way.reason != Reason::Other);
                }
            CHECK(told == recount(layers, order, settings));
            // Two runs give the same order.
            const std::vector<LayerOut> again{order_of(layers_of(sliced->print), settings)};
            REQUIRE(again.size() == order.size());
            for (std::size_t l = 0; l < order.size(); ++l) {
                REQUIRE(again[l].items.size() == order[l].items.size());
                for (std::size_t i = 0; i < order[l].items.size(); ++i) {
                    CHECK(again[l].items[i].path == order[l].items[i].path);
                    CHECK(again[l].ways[i].join == order[l].ways[i].join);
                }
            }
        }
    }
}

TEST_CASE("Arachne 3D order: a box is one piece of infill with no stop inside the layer", "[Arachne3D][Order]")
{
    const auto sliced{sliced_shape(box())};
    const std::vector<LayerOut> order{order_of(layers_of(sliced->print), settings_of(sliced->print))};
    REQUIRE(order.size() > 8);
    std::size_t one_piece{0};
    for (std::size_t l = 0; l < order.size(); ++l) {
        std::size_t pieces{0};
        for (const Item &item : order[l].items)
            pieces += item.what == What::Infill;
        one_piece += pieces == 1;
        for (std::size_t i = 1; i < order[l].ways.size(); ++i) {
            INFO("layer " << l << ", " << pieces << " pieces, line " << i << ": "
                          << (order[l].ways[i].join ? "" : name_of(*order[l].ways[i].reason)));
            if (pieces == 1)
                CHECK(order[l].ways[i].join);
            else if (!order[l].ways[i].join) {
                // Where the slicer makes a box's infill in several pieces, the stops are between these.
                CHECK(order[l].items[i].what == What::Infill);
                CHECK(order[l].items[i - 1].what == What::Infill);
            }
        }
    }
    // Nearly every layer of the box is one piece.
    CHECK(one_piece + 2 >= order.size());
}

TEST_CASE("Arachne 3D order: of three islands each has its change joined once in three layers", "[Arachne3D][Order]")
{
    const auto sliced{sliced_shape(three_islands())};
    const std::vector<LayerOut> order{order_of(layers_of(sliced->print), settings_of(sliced->print))};
    REQUIRE(order.size() > 8);
    for (std::size_t l = 1; l + 2 < order.size(); l += 1) {
        std::set<int> joined;
        for (std::size_t k = l; k < l + 3; ++k) {
            REQUIRE_FALSE(order[k].items.empty());
            INFO("layer " << k << ": " << (order[k].ways[0].join ? "" : name_of(*order[k].ways[0].reason)));
            CHECK(order[k].ways[0].join);
            joined.insert(order[k].items[0].island);
        }
        CHECK(joined.size() == 3);
    }
}

// ---- A part made by hand for each reason.

namespace {

struct Made
{
    std::vector<std::unique_ptr<ExtrusionEntity>> owned;

    // A square wall line of half side `half` mm round `at`.
    const ExtrusionEntity *square(const Vec2d &at, const double half, const int inset,
        const ExtrusionRole role = ExtrusionRole::Perimeter, const float width = 0.45f)
    {
        const ExtrusionAttributes attributes{
            inset == 0 ? ExtrusionRole::ExternalPerimeter : role, ExtrusionFlow{0.063, width, 0.15f}, uint16_t(inset)};
        ExtrusionPath path{attributes};
        for (const Vec2d &corner : {Vec2d{-half, -half}, Vec2d{half, -half}, Vec2d{half, half}, Vec2d{-half, half},
                 Vec2d{-half, -half}})
            path.polyline.points.push_back(Point::new_scale(at.x() + corner.x(), at.y() + corner.y()));
        owned.push_back(std::make_unique<ExtrusionLoop>(path));
        return owned.back().get();
    }

    const ExtrusionEntity *polyline(const std::vector<Vec2d> &points, const ExtrusionRole role)
    {
        ExtrusionPath path{ExtrusionAttributes{role, ExtrusionFlow{0.063, 0.45f, 0.15f}}};
        for (const Vec2d &point : points)
            path.polyline.points.push_back(Point::new_scale(point.x(), point.y()));
        owned.push_back(std::make_unique<ExtrusionPath>(path));
        return owned.back().get();
    }

    FillLine line(const std::vector<Vec2d> &points, const ExtrusionRole role = ExtrusionRole::InternalInfill)
    {
        const ExtrusionEntity *entity{polyline(points, role)};
        return {entity, false, nullptr, entity->first_point(), entity->last_point()};
    }

    // A part of walls only: two squares around `at`.
    Island ring(const Vec2d &at, const int id, const double half = 8.)
    {
        Island island;
        island.id = id;
        island.walls = {square(at, half, 0), square(at, half - 0.42, 1)};
        return island;
    }

    // A part with three walls and one line of infill which zigzags from the wall across it and back.
    Island filled(const Vec2d &at, const int id, const ExtrusionRole role = ExtrusionRole::InternalInfill)
    {
        Island island;
        island.id = id;
        island.walls = {square(at, 10., 0), square(at, 9.58, 1), square(at, 9.16, 2)};
        const double x{at.x()}, y{at.y()};
        island.fills = {line({{x - 8.72, y - 6.}, {x + 8.72, y - 2.}, {x - 8.72, y + 2.}, {x + 8.72, y + 6.}}, role)};
        return island;
    }
};

LayerIn layer_of(std::vector<Island> islands, const double z, const double height = 0.15)
{
    LayerIn layer;
    layer.z = z;
    layer.height = height;
    layer.islands = std::move(islands);
    return layer;
}

std::map<Reason, std::size_t> reasons_of(const std::vector<LayerIn> &layers, const Settings &settings = {})
{
    std::map<Reason, std::size_t> result;
    const std::vector<LayerOut> order{order_of(layers, settings)};
    for (const LayerOut &layer : order)
        for (const Way &way : layer.ways)
            if (way.reason)
                ++result[*way.reason];
    std::size_t told{0};
    for (const auto &[reason, count] : result)
        told += count;
    CHECK(told == recount(layers, order, settings));
    return result;
}

} // namespace

TEST_CASE("Arachne 3D order: a part made for each reason is counted under it", "[Arachne3D][Order]")
{
    Made made;
    const auto two = [&](const Island &island) {
        return std::vector<LayerIn>{layer_of({island}, 0.35), layer_of({island}, 0.50)};
    };
    const auto named = [](const std::vector<LayerIn> &layers, const Reason reason, const Settings &settings = {}) {
        const std::map<Reason, std::size_t> found{reasons_of(layers, settings)};
        INFO(name_of(reason));
        CHECK(found.count(reason) == 1);
        CHECK(found.count(Reason::Other) == 0);
    };

    // The first way of all.
    named(two(made.ring({0., 0.}, 0)), Reason::FirstOrLast);
    // Two islands: the way between them.
    named(two(made.ring({0., 0.}, 0)), Reason::FirstOrLast);
    named({layer_of({made.ring({0., 0.}, 0), made.ring({40., 0.}, 1)}, 0.35)}, Reason::Island);
    // A wall which moved by more than half a lane.
    named({layer_of({made.ring({0., 0.}, 0)}, 0.35), layer_of({made.ring({1., 0.}, 0)}, 0.50)}, Reason::WallMoved);
    // Over air on both layers.
    {
        Island island;
        island.walls = {made.square({0., 0.}, 8., 0, ExtrusionRole::OverhangPerimeter),
            made.square({0., 0.}, 7.58, 1, ExtrusionRole::OverhangPerimeter)};
        Island bridge{island};
        bridge.walls.clear();
        for (const double half : {8., 7.58}) {
            ExtrusionPath path{ExtrusionAttributes{ExtrusionRole::OverhangPerimeter,
                ExtrusionFlow{0.063, 0.45f, 0.15f}, uint16_t(half < 8.)}};
            for (const Vec2d &corner : {Vec2d{-half, -half}, Vec2d{half, -half}, Vec2d{half, half},
                     Vec2d{-half, half}, Vec2d{-half, -half}})
                path.polyline.points.push_back(Point::new_scale(corner.x(), corner.y()));
            made.owned.push_back(std::make_unique<ExtrusionLoop>(path));
            bridge.walls.push_back(made.owned.back().get());
        }
        named(two(bridge), Reason::OverAir);
    }
    // A line beside no other, too small for a join.
    {
        Island island{made.ring({0., 0.}, 0)};
        island.walls.push_back(made.square({0., 0.}, 1., 2));
        named(two(island), Reason::LaidOnce);
    }
    // One line beside a top surface, whose infill ends away from the wall above.
    {
        Island island;
        island.walls = {made.square({0., 0.}, 10., 0)};
        island.fills = {made.line({{-3., 0.}, {3., 0.}}, ExtrusionRole::TopSolidInfill)};
        named(two(island), Reason::OneLineBesideTop);
    }
    // The infill begins away from the innermost wall.
    {
        Island island{made.filled({0., 0.}, 0)};
        island.fills = {made.line({{-3., 0.}, {3., 0.}})};
        named(two(island), Reason::NoInner);
        named(two(island), Reason::InfillAway);
    }
    // P and Q closer than one join.
    {
        Island island{made.filled({0., 0.}, 0)};
        named(two(island), Reason::PQClose, [] {
            Settings settings;
            settings.link = 60.;
            return settings;
        }());
    }
    // Pieces of infill apart: sparse, solid, top, and a top kept in order.
    for (const auto &[role, reason] : {std::pair{ExtrusionRole::InternalInfill, Reason::SparsePiece},
             std::pair{ExtrusionRole::SolidInfill, Reason::SolidPiece},
             std::pair{ExtrusionRole::TopSolidInfill, Reason::TopLine},
             std::pair{ExtrusionRole::TopSolidInfill, Reason::Monotonic}}) {
        Island island{made.filled({0., 0.}, 0, role)};
        island.fills.push_back(made.line({{-3., 7.5}, {3., 7.5}}, role));
        island.monotonic_top = reason == Reason::Monotonic;
        named(two(island), reason);
    }
    // Holes: not reached, too small, solid layer.
    const auto with_hole = [&](const Vec2d &at, const double half, const ExtrusionRole role) {
        Island island{made.filled({0., 0.}, 0, role)};
        island.holes = {{made.square(at, half, 0), made.square(at, half + 0.42, 1)}};
        return island;
    };
    // Away from all three legs of the zigzag.
    named(two(with_hole({-6., -2.}, 1.5, ExtrusionRole::InternalInfill)), Reason::HoleNotReached);
    {
        // The zigzag's second piece crosses the middle of the square.
        Settings settings;
        settings.hole_smallest = 100.;
        named(two(with_hole({0., 0.}, 3., ExtrusionRole::InternalInfill)), Reason::HoleSmall, settings);
    }
    named(two(with_hole({0., 0.}, 3., ExtrusionRole::SolidInfill)), Reason::HoleSolid);
    {
        // A line passes a hole's side without ending on it.
        Island island{made.filled({0., 0.}, 0)};
        island.holes = {{made.square({0., -0.9}, 2.5, 0)}};
        island.fills = {made.line({{-8.72, -3.6}, {8.72, -3.6}})};
        named(two(island), Reason::HoleGrazed);
    }
    {
        // The line ends on the hole's wall after 1 mm: no room for the ramp.
        Island island{made.filled({0., 0.}, 0)};
        island.holes = {{made.square({0., 0.}, 3., 0)}};
        island.fills = {made.line({{-4.7, 0.}, {-3.4, 0.}})};
        named(two(island), Reason::HoleNoRamp);
    }
    // A layer which ends at a hole: the next begins with the contour's wall.
    {
        Island ends{made.ring({0., 0.}, 0)};
        ends.holes = {{made.square({0., 0.}, 2., 0)}};
        named(two(ends), Reason::StartsAtHole);
    }
    // Support, skirt, gap fill, ironing.
    {
        LayerIn layer{layer_of({made.ring({0., 0.}, 0)}, 0.50)};
        layer.support = {{made.line({{20., 0.}, {25., 0.}}, ExtrusionRole::SupportMaterial), Point{0, 0}}};
        layer.skirt = {{made.line({{-30., 0.}, {-30., 10.}}, ExtrusionRole::Skirt), Point{0, 0}}};
        named({layer}, Reason::Support);
        named({layer}, Reason::Skirt);
        Island island{made.filled({0., 0.}, 0)};
        island.gaps = {made.line({{0., 0.}, {1., 0.}}, ExtrusionRole::GapFill)};
        named(two(island), Reason::GapFill);
        Island smoothed{made.filled({0., 0.}, 0, ExtrusionRole::TopSolidInfill)};
        smoothed.ironing = {made.line({{0., 0.}, {1., 0.}}, ExtrusionRole::Ironing)};
        named(two(smoothed), Reason::Ironing);
    }
    // Between the layers: range border, height, unequal floors, custom G-code.
    {
        const Island island{made.ring({0., 0.}, 0)};
        std::vector<LayerIn> layers{two(island)};
        layers[1].range_border = true;
        named(layers, Reason::RangeBorder);
        layers[1].range_border = false;
        layers[1].custom_gcode = true;
        named(layers, Reason::CustomGcode);
        layers[1].custom_gcode = false;
        layers[1].height = 0.2;
        named(layers, Reason::HeightChange);
        const Island filled{made.filled({0., 0.}, 0)};
        named({layer_of({filled}, 0.35, 0.24), layer_of({filled}, 0.59, 0.24)}, Reason::UnequalFloors);
    }
    // A join the bead model has thrown out, one which breaks a limit, one which is open.
    for (const Reason reason : {Reason::RuledOut, Reason::Breaks, Reason::Open}) {
        Settings settings;
        settings.refused = {{"W1", reason}, {"W2", reason}, {"W3", reason}};
        named(two(made.ring({0., 0.}, 0)), reason, settings);
    }
}

TEST_CASE("Arachne 3D order: a stop without a reason lands in 'other'", "[Arachne3D][Order]")
{
    Made made;
    const std::vector<LayerIn> layers{layer_of({made.ring({0., 0.}, 0), made.ring({40., 0.}, 1)}, 0.35)};
    Settings settings;
    settings.forget = Reason::Island;
    const std::map<Reason, std::size_t> found{reasons_of(layers, settings)};
    CHECK(found.count(Reason::Other) == 1);
}

// Audit 064, finding 01: today's G-code retracts at every layer change which is not joined, however short the way.
TEST_CASE("Arachne 3D order: a layer change without a join is a retraction", "[Arachne3D][Order]")
{
    // Lines of 10 mm in a row; each begins `gap` behind the end of the one before.
    double x{0.};
    const auto line{[&x](const double gap) {
        Item item;
        item.path = {Point(scaled(x + gap), 0), Point(scaled(x + gap + 10.), 0)};
        x += gap + 10.;
        return item;
    }};
    Way joined, short_way;
    joined.join = "W3";
    short_way.reason = Reason::Island;
    const auto order_of_two{[&](const double change) {
        x = 0.;
        std::vector<LayerOut> order(2);
        order[0].items = {line(0.), line(0.)};
        order[0].ways = {short_way, joined};
        order[1].items = {line(change), line(0.4)};
        order[1].ways = {short_way, short_way};
        order[1].ways[0].length = change;
        order[1].ways[1].length = 0.4;
        return order;
    }};
    // The two layer changes (the way into the first layer of the order is one), not the short hop inside the second.
    CHECK(totals_of(order_of_two(0.4), 1.5, true, 5.)["all"].retractions == 2);
    CHECK(totals_of(order_of_two(0.4), 1.5, false, 5.)["all"].retractions == 0);
    CHECK(totals_of(order_of_two(3.), 1.5, true, 5.)["all"].retractions == 2);
    CHECK(totals_of(order_of_two(3.), 1.5, false, 5.)["all"].retractions == 1);
}

// Audit 064, finding 03: the projects are saved with arc fitting; the nozzle is at the arc's end after it.
TEST_CASE("Arachne 3D order: today's travel follows arcs", "[Arachne3D][Order]")
{
    const boost::filesystem::path file{
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("a3d-%%%%-%%%%.gcode")};
    std::ofstream{file.string()} << ";LAYER_CHANGE\n;LAYER_CHANGE\nM83\nG1 X0 Y0 F600\n"
                                    "G3 X10 Y0 I5 J0 E1\nG1 E-.8\nG1 X10 Y10\nG1 E.8\n"
                                    "G2 X20 Y10 I5 J0 E1\nG3 X30 Y10 I5 J0\n";
    const Account::Today today{Account::today_of(file.string())};
    boost::filesystem::remove(file);
    // The travel of 10 mm from the arc's end, and half a circle of radius 5 without plastic.
    CHECK(today.travel == Approx(10. + 5. * M_PI).margin(1e-3));
    CHECK(today.retractions == 1);
}

// Audit 064, finding 05: a ramp which would begin over the wall of a hole printed before it.
TEST_CASE("Arachne 3D order: no ramp goes down over a finished hole wall", "[Arachne3D][Order]")
{
    Made made;
    // The infill ends on the wall of the hole at x 3. The hole beside the line, 0.5 mm from it, is not reached by the
    // infill and so is printed before it.
    const auto part = [&made](const double beside) {
        Island island{made.filled({0., 0.}, 0)};
        island.fills = {made.line({{-8.72, 0.}, {0.66, 0.}})};
        island.holes = {{made.square({-1., beside + 1.}, 1., 0)},
            {made.square({3., 0.}, 1.5, 0), made.square({3., 0.}, 1.92, 1)}};
        return std::vector<LayerIn>{layer_of({island}, 0.35)};
    };
    {
        const std::vector<LayerOut> order{order_of(part(2.), Settings{})};
        CHECK(too_near(order.front(), Settings{}) == 0);
        CHECK(reasons_of(part(2.)).count(Reason::HoleNoRamp) == 0);
    }
    const std::vector<LayerOut> order{order_of(part(0.5), Settings{})};
    CHECK(too_near(order.front(), Settings{}) == 0);
    CHECK(reasons_of(part(0.5)).count(Reason::HoleNoRamp) == 1);
}

// Audit 064, finding 05: the first stretch on a face runs half a layer low. Here another part's wall stands there.
TEST_CASE("Arachne 3D order: no face begins low beside another part's finished wall", "[Arachne3D][Order]")
{
    Made made;
    const auto parts = [&made](const double around) {
        return std::vector<LayerIn>{
            layer_of({made.ring({0., 0.}, 1, around), made.filled({0., 0.}, 0)}, 0.35)};
    };
    {
        const std::vector<LayerOut> order{order_of(parts(13.), Settings{})};
        CHECK(too_near(order.front(), Settings{}) == 0);
        CHECK(reasons_of(parts(13.)).count(Reason::LowNear) == 0);
    }
    // The ring's inner line runs 0.5 mm outside the face.
    const std::vector<LayerOut> order{order_of(parts(10.92), Settings{})};
    CHECK(too_near(order.front(), Settings{}) == 0);
    CHECK(reasons_of(parts(10.92)).count(Reason::LowNear) == 1);
}

// Audit 064, finding 06: what the model leaves open on the pot's wide wall is not open on narrow lines.
TEST_CASE("Arachne 3D order: a join open on a wide wall is refused there only", "[Arachne3D][Order]")
{
    Made made;
    const auto wall = [&made](const float middle) {
        Island island;
        island.walls = {made.square({0., 0.}, 10., 0), made.square({0., 0.}, 9.5, 1, ExtrusionRole::Perimeter, middle),
            made.square({0., 0.}, 9., 0)};
        return std::vector<LayerIn>{layer_of({island}, 0.35), layer_of({island}, 0.50)};
    };
    Settings settings;
    settings.refused_wide = {{"W1", Reason::Open}, {"W3", Reason::Open}, {"F1", Reason::Open}};
    CHECK(reasons_of(wall(0.45f), settings).count(Reason::Open) == 0);
    CHECK(reasons_of(wall(0.67f), settings).count(Reason::Open) == 1);

    // With infill: the face join is judged by its two lines, not by the wall.
    const auto filled = [&made](const float innermost, const float beside) {
        Island island{made.filled({0., 0.}, 0)};
        island.walls = {made.square({0., 0.}, 10., 0), made.square({0., 0.}, 9.58, 1, ExtrusionRole::Perimeter, beside),
            made.square({0., 0.}, 9.16, 2, ExtrusionRole::Perimeter, innermost)};
        return std::vector<LayerIn>{layer_of({island}, 0.35)};
    };
    Settings face;
    face.refused_wide = {{"F1", Reason::Open}};
    CHECK(reasons_of(filled(0.67f, 0.45f), face).count(Reason::Open) == 0);
    CHECK(reasons_of(filled(0.45f, 0.67f), face).count(Reason::Open) == 1);
}

// STEP-05 on a project: A3D_3MF names a copy without post_process (or a shape, with its settings in A3D_INI), A3D_OUT
// the folder for the report, the list and the pictures. A3D_GCODE: today's G-code files of the same project, separated
// by ':'. A3D_Z: heights to draw.
TEST_CASE("Arachne 3D order: a project", "[.][Arachne3D][Picture]")
{
    const char *project{std::getenv("A3D_3MF")};
    const char *out{std::getenv("A3D_OUT")};
    if (project == nullptr || out == nullptr)
        SKIP("A3D_3MF and A3D_OUT are not set");

    Sliced sliced;
    std::vector<TriangleMesh> meshes;
    const std::string name{project};
    sliced.config = DynamicPrintConfig::full_print_config();
    if (name.size() > 4 && name.substr(name.size() - 4) == ".3mf") {
        ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
        boost::optional<Semver> version;
        REQUIRE(load_3mf(project, sliced.config, context, &sliced.model, false, version));
    } else {
        // A shape with the settings of A3D_INI.
        const char *ini{std::getenv("A3D_INI")};
        REQUIRE(ini != nullptr);
        sliced.config.load_from_ini(ini, ForwardCompatibilitySubstitutionRule::Disable);
        TriangleMesh mesh;
        REQUIRE(mesh.ReadSTLFile(project));
        meshes.push_back(std::move(mesh));
    }
    if (const ConfigOptionStrings *script{sliced.config.option<ConfigOptionStrings>("post_process")})
        for (const std::string &value : script->values)
            REQUIRE(value.empty());
    for (const auto &[key, value] : std::map<std::string, std::string>{{"perimeter_generator", "arachne"},
             {"automatic_infill_combination", "0"}, {"infill_every_layers", "1"},
             {"automatic_internal_perimeters_combination", "0"}, {"first_internal_perimeter_every_layers", "1"},
             {"second_internal_perimeter_every_layers", "1"}, {"continuous_route", "off"}})
        sliced.config.set_deserialize_strict(key, value);
    Test::init_print(std::move(meshes), sliced.print, sliced.model, sliced.config);
    sliced.print.process();

    const std::vector<LayerIn> layers{layers_of(sliced.print)};
    Settings settings{settings_of(sliced.print)};
    // STEP-06: A3D_REFUSED names the joins which count as stops, "W1=ruled,F4=open,W3=breaks".
    if (const char *refused{std::getenv("A3D_REFUSED")}) {
        std::istringstream in{refused};
        std::string one;
        while (std::getline(in, one, ',')) {
            const std::size_t at{one.find('=')};
            REQUIRE(at != std::string::npos);
            const std::string why{one.substr(at + 1)};
            REQUIRE((why == "ruled" || why == "breaks" || why == "open"));
            // "W1@wide=open": at a wide wall only.
            std::string id{one.substr(0, at)};
            const std::size_t where{id.find("@wide")};
            std::map<std::string, Reason> &into{where == std::string::npos ? settings.refused : settings.refused_wide};
            id = id.substr(0, where);
            into[id] = why == "ruled" ? Reason::RuledOut : why == "breaks" ? Reason::Breaks : Reason::Open;
        }
    }
    // STEP-06: A3D_HOLE is the length of the shortest hole wall line the model finds joinable, in mm.
    if (const char *hole{std::getenv("A3D_HOLE")})
        settings.hole_smallest = std::atof(hole);
    // STEP-06: A3D_SHORT throws out the wall and face joins on loops too short for the form which meets the bar.
    settings.own_stretch = std::getenv("A3D_SHORT") != nullptr;
    // The rule of a planned retraction is simpler than the slicer's: the project must be one it covers.
    {
        const std::optional<std::string> refused{Account::rule_refused(
            {{"only_retract_when_crossing_perimeters",
                 sliced.print.config().only_retract_when_crossing_perimeters.value ? "1" : "0"},
                {"avoid_crossing_perimeters", sliced.print.config().avoid_crossing_perimeters.value ? "1" : "0"}})};
        INFO("the count does not cover " << refused.value_or(""));
        REQUIRE_FALSE(refused);
    }
    const double retract_from{sliced.print.config().retract_before_travel.values.front()};
    // Retraction at a layer change which no join covers: the filament's value is already in the print's config.
    const bool layer_change{sliced.print.config().retract_layer_change.get_at(0)};
    const std::vector<LayerOut> order{order_of(layers, settings)};

    std::size_t told{0};
    for (const LayerOut &layer : order)
        for (const Way &way : layer.ways)
            told += bool(way.reason);
    CHECK(told == recount(layers, order, settings));

    std::ostringstream text;
    text << "layers from the second on: " << order.size() << ", join length " << settings.link
         << " mm, retraction from " << retract_from << " mm of travel\n"
         << report_of(totals_of(order, retract_from, layer_change, settings.link));
    // The count is the shared one, from the positions alone; the order's own claims are held against them.
    const Claims claims{claims_of(order, settings)};
    CHECK(claims.apart == 0);
    CHECK(claims.wrong_ways == 0);
    const Account::Count counted{Account::count_of(beads_of(order), {retract_from, layer_change})};
    {
        std::stringstream list;
        Account::write_beads(list, beads_of(order));
        std::ofstream{std::string{out} + "/order.beads"} << list.str();
        const Account::Count again{Account::count_of(Account::read_beads(list), {retract_from, layer_change})};
        CHECK(again.stops == counted.stops);
        CHECK(again.retractions == counted.retractions);
        CHECK(again.travel == Approx(counted.travel));
    }
    text << "from the positions alone: stops " << counted.stops << ", retractions " << counted.retractions
         << ", travel " << counted.travel / 1000. << " m, joins out of reach " << claims.apart << "\n";
    std::size_t near{0};
    std::ostringstream where;
    for (const LayerOut &layer : order)
        if (const std::size_t count{too_near(layer, settings)}; count > 0) {
            near += count;
            where << ' ' << layer.z;
        }
    text << "lines laid low within reach of something higher: " << near;
    if (near > 0)
        text << ", at z" << where.str();
    text << '\n';
    if (const char *gcode{std::getenv("A3D_GCODE")}) {
        std::istringstream files{gcode};
        std::string file;
        while (std::getline(files, file, ':')) {
            const Account::Today today{Account::today_of(file, {retract_from, layer_change})};
            const std::size_t folder_at{file.find_last_of('/', file.find_last_of('/') - 1)};
            text << "today " << file.substr(folder_at + 1) << ": stops " << today.stops << ", retractions "
                 << today.retractions << " (" << today.by_rule << " by the rule of a planned order), travel "
                 << today.travel / 1000. << " m\n";
        }
    }
    const std::string folder{out};
    std::ofstream{folder + "/report.txt"} << text.str();
    WARN(text.str());

    // Pictures and lists of the layers asked for, else of the second, a middle one and the last.
    std::vector<std::size_t> chosen;
    if (const char *heights{std::getenv("A3D_Z")}) {
        std::istringstream in{heights};
        std::string one;
        while (std::getline(in, one, ',')) {
            const double z{std::atof(one.c_str())};
            std::size_t best{0};
            for (std::size_t l = 1; l < order.size(); ++l)
                if (std::abs(order[l].z - z) < std::abs(order[best].z - z))
                    best = l;
            chosen.push_back(best);
        }
    } else if (!order.empty())
        chosen = {0, order.size() / 2, order.size() - 1};
    std::FILE *listed{std::fopen((folder + "/layers.txt").c_str(), "w")};
    REQUIRE(listed != nullptr);
    for (const std::size_t l : chosen) {
        char file[64];
        std::snprintf(file, sizeof(file), "/layer_z%.2f.svg", order[l].z);
        draw(order[l], folder + file);
        list(order[l], listed);
    }
    std::fclose(listed);
}

// ---- STEP-05B: the columns.

namespace {

namespace Links = RouteTest::Links;
using Kept = std::vector<std::shared_ptr<const ExtrusionEntity>>;

// The layers with their own copies of the lines, so that the print may be let go.
Kept detach(std::vector<LayerIn> &layers)
{
    Kept owned;
    std::map<const ExtrusionEntity *, const ExtrusionEntity *> made;
    const auto own = [&owned, &made](const ExtrusionEntity *&entity) {
        auto [found, fresh]{made.try_emplace(entity, nullptr)};
        if (fresh) {
            owned.emplace_back(entity->clone());
            found->second = owned.back().get();
        }
        entity = found->second;
    };
    const auto own_line = [&own](FillLine &line) {
        own(line.entity);
        line.region = nullptr;
    };
    for (LayerIn &layer : layers) {
        for (Island &island : layer.islands) {
            for (const ExtrusionEntity *&wall : island.walls)
                own(wall);
            for (auto &hole : island.holes)
                for (const ExtrusionEntity *&wall : hole)
                    own(wall);
            for (std::vector<FillLine> *lines : {&island.fills, &island.gaps, &island.ironing})
                for (FillLine &line : *lines)
                    own_line(line);
        }
        for (std::vector<Shifted> *lines : {&layer.support, &layer.skirt})
            for (Shifted &shifted : *lines)
                own_line(shifted.line);
    }
    return owned;
}

Points printed_of(const FillLine &line, const Point &shift)
{
    Points result;
    for (const ExtrusionPath *path : Routes::paths_of(*line.entity))
        for (const Point &point : path->polyline.points)
            result.push_back(point + shift);
    if (line.flipped)
        std::reverse(result.begin(), result.end());
    return result;
}

bool is_sparse(const FillLine &line) { return line.entity->role() == ExtrusionRole::InternalInfill; }

struct LinkTotals
{
    std::size_t lines{0}, pieces{0}, links{0}, off_border{0}, odd{0}, too_long{0}, no_room{0}, turns{0};
    double link_mm{0.};
};

// The layers `bare`, whose sparse infill has no links, with links chosen and, where `turns`, crossings used. A link is
// no longer than the slice with links, `saved`, allows.
std::vector<LayerIn> relinked(const std::vector<LayerIn> &bare, const std::vector<LayerIn> &saved, const bool turns,
    LinkTotals &totals, Kept &owned)
{
    std::vector<LayerIn> result{bare};
    // The projects have one region: one length for all.
    double longest{0.};
    for (const LayerIn &layer : saved)
        for (const Island &island : layer.islands)
            longest = std::max(longest, island.link_cap);
    for (LayerIn &layer : result)
        for (Island &island : layer.islands) {
            std::vector<Points> lines;
            std::vector<FillLine> other;
            const FillLine *first{nullptr};
            std::size_t at{0};
            for (const FillLine &line : island.fills)
                if (is_sparse(line)) {
                    if (first == nullptr)
                        first = &line, at = other.size();
                    lines.push_back(printed_of(line, island.shift));
                } else
                    other.push_back(line);
            if (first == nullptr)
                continue;
            ExPolygons area{island.sparse_area};
            for (ExPolygon &part : area)
                part.translate(island.shift);
            Links::Chosen chosen{Links::choose(lines, area, longest)};
            totals.lines += lines.size();
            totals.links += chosen.links;
            totals.link_mm += chosen.link_mm;
            totals.off_border += chosen.off_border;
            totals.odd += chosen.odd;
            totals.too_long += chosen.too_long;
            totals.no_room += chosen.no_room;
            if (turns)
                totals.turns += Links::turn_at_crossings(chosen.pieces);
            totals.pieces += chosen.pieces.size();
            const ExtrusionAttributes attributes{Routes::paths_of(*first->entity).front()->attributes()};
            std::vector<FillLine> made;
            for (const Links::Piece &piece : chosen.pieces) {
                auto path{std::make_shared<ExtrusionPath>(attributes)};
                for (const Point &point : piece.points)
                    path->polyline.points.push_back(point - island.shift);
                made.push_back({path.get(), false, nullptr, path->first_point(), path->last_point()});
                if (piece.closed())
                    island.rounds.insert(path.get());
                owned.push_back(path);
            }
            other.insert(other.begin() + std::ptrdiff_t(at), made.begin(), made.end());
            island.fills = std::move(other);
        }
    return result;
}

// Places of the bare lines, one every millimetre, which no line of the sparse infill as generated with links runs by:
// none where every line is unchanged.
std::size_t lines_moved(
    const std::vector<LayerIn> &bare, const std::vector<LayerIn> &linked, const std::size_t every = 1)
{
    std::size_t result{0};
    for (std::size_t l = 0; l < bare.size() && l < linked.size(); l += every) {
        std::vector<Points> todays;
        for (const Island &island : linked[l].islands)
            for (const FillLine &line : island.fills)
                if (is_sparse(line))
                    todays.push_back(printed_of(line, island.shift));
        for (const Island &island : bare[l].islands)
            for (const FillLine &line : island.fills) {
                if (!is_sparse(line))
                    continue;
                const Points points{printed_of(line, island.shift)};
                const double length{Links::length_of(points)};
                for (double at = 0.5; at < length - 0.5; at += 1.) {
                    const Point point{RouteTest::Order3d::detail::point_at(points, at)};
                    result += std::none_of(todays.begin(), todays.end(),
                        [&point](const Points &one) { return Links::foot_on(one, point).distance <= 0.02; });
                }
            }
    }
    return result;
}

struct Tally
{
    Account::Count count;
    std::size_t rows_halvable{0}, rows_full{0}, rows_short{0}, near{0}, told{0}, other{0};
    std::size_t contour_late{0}, holes_late{0};
    std::map<Reason, std::pair<std::size_t, std::size_t>> by_reason; // stops, retractions
    std::map<std::string, std::size_t> joins;                        // by their case
    std::size_t short_half{0}; // of "W3 half": on loops too short for "own stretch", which the order does not ask
};

// `layers`: what the order was made from, to check the rules of the order; none: they are not checked.
Tally tally_of(const std::vector<LayerOut> &order, const Settings &settings, const Account::Rules &rules,
    const std::vector<LayerIn> *layers)
{
    Tally result;
    const std::vector<Account::Bead> beads{beads_of(order)};
    for (const Account::Stop &stop : Account::stops_of(beads, rules)) {
        ++result.count.stops;
        result.count.retractions += stop.retraction;
        result.count.travel += stop.way;
        const Reason why{beads[stop.bead].why.value_or(Reason::Other)};
        ++result.by_reason[why].first;
        result.by_reason[why].second += stop.retraction;
    }
    for (const LayerOut &layer : order) {
        for (std::size_t i = 0; i < layer.ways.size() && i < layer.items.size(); ++i)
            if (const std::optional<std::string> &join{layer.ways[i].join}) {
                ++result.joins[*join];
                const Item &to{layer.items[i]};
                if (*join == "W3 half" && to.loop < 2. * to.lines * settings.link)
                    ++result.short_half;
            }
        result.rows_halvable += layer.rows_halvable;
        result.rows_full += layer.rows_full;
        result.rows_short += layer.rows_short;
        if (layers != nullptr) {
            result.near += too_near(layer, settings);
            result.contour_late += late_contour(layer);
            result.holes_late += early_infill((*layers)[std::size_t(layer.layer - 2)], layer);
        }
    }
    return result;
}

// "W1@wide=open,F4=ruled": the joins which count as stops.
void refuse(Settings &settings, const char *text)
{
    std::istringstream in{text == nullptr ? "" : text};
    std::string one;
    while (std::getline(in, one, ',')) {
        const std::size_t at{one.find('=')};
        REQUIRE(at != std::string::npos);
        const std::string why{one.substr(at + 1)};
        REQUIRE((why == "ruled" || why == "breaks" || why == "open"));
        std::string id{one.substr(0, at)};
        const std::size_t where{id.find("@wide")};
        std::map<std::string, Reason> &into{where == std::string::npos ? settings.refused : settings.refused_wide};
        id = id.substr(0, where);
        into[id] = why == "ruled" ? Reason::RuledOut : why == "breaks" ? Reason::Breaks : Reason::Open;
    }
}

} // namespace

// A3D_3MF, A3D_OUT, A3D_COLUMNS set; A3D_REFUSED the joins thrown out ("works"), A3D_REFUSED_FAILS those and the ones
// which may fail; A3D_HOLE and A3D_SHORT as for a project.
TEST_CASE("Arachne 3D order: the columns of STEP-05B", "[.][Arachne3D][Columns]")
{
    const char *project{std::getenv("A3D_3MF")};
    const char *out{std::getenv("A3D_OUT")};
    if (project == nullptr || out == nullptr || std::getenv("A3D_COLUMNS") == nullptr)
        SKIP("A3D_3MF, A3D_OUT and A3D_COLUMNS are not set");

    Settings settings;
    Account::Rules rules;
    bool combining{false};
    // The layers of one way of slicing the project, the print let go again.
    const auto slice = [&](const bool combined, const bool bare, Kept &owned) {
        Sliced sliced;
        sliced.config = DynamicPrintConfig::full_print_config();
        ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
        boost::optional<Semver> version;
        REQUIRE(load_3mf(project, sliced.config, context, &sliced.model, false, version));
        if (const ConfigOptionStrings *script{sliced.config.option<ConfigOptionStrings>("post_process")})
            for (const std::string &value : script->values)
                REQUIRE(value.empty());
        combining = sliced.config.opt_bool("automatic_infill_combination") || sliced.config.opt_int("infill_every_layers") > 1;
        std::map<std::string, std::string> changed{{"perimeter_generator", "arachne"},
            {"automatic_internal_perimeters_combination", "0"}, {"first_internal_perimeter_every_layers", "1"},
            {"second_internal_perimeter_every_layers", "1"}, {"continuous_route", "off"}};
        if (!combined)
            changed.insert({{"automatic_infill_combination", "0"}, {"infill_every_layers", "1"}});
        if (bare)
            changed.insert({{"infill_anchor_max", "0"}, {"infill_anchor", "0"}});
        for (const auto &[key, value] : changed)
            sliced.config.set_deserialize_strict(key, value);
        std::vector<TriangleMesh> meshes;
        Test::init_print(std::move(meshes), sliced.print, sliced.model, sliced.config);
        sliced.print.process();
        std::vector<LayerIn> layers{layers_of(sliced.print)};
        owned = detach(layers);
        if (!bare && !combined) {
            settings = settings_of(sliced.print);
            rules = {sliced.print.config().retract_before_travel.values.front(),
                sliced.print.config().retract_layer_change.get_at(0) != 0};
            const std::optional<std::string> refused{Account::rule_refused(
                {{"only_retract_when_crossing_perimeters",
                     sliced.print.config().only_retract_when_crossing_perimeters.value ? "1" : "0"},
                    {"avoid_crossing_perimeters", sliced.print.config().avoid_crossing_perimeters.value ? "1" : "0"}})};
            INFO("the count does not cover " << refused.value_or(""));
            REQUIRE_FALSE(refused);
        }
        return layers;
    };

    Kept of_plain, of_bare, of_tall, of_tall_bare, made;
    const std::vector<LayerIn> plain{slice(false, false, of_plain)};
    const std::vector<LayerIn> bare{slice(false, true, of_bare)};
    std::ostringstream notes;
    notes << "places of bare lines which today's sparse infill does not run by (every 20th layer): "
          << lines_moved(bare, plain, 20) << "\n";
    LinkTotals links, turned;
    const std::vector<LayerIn> linked{relinked(bare, plain, false, links, made)};
    const std::vector<LayerIn> crossed{relinked(bare, plain, true, turned, made)};
    {
        std::size_t todays{0};
        for (const LayerIn &layer : plain)
            for (const Island &island : layer.islands) {
                std::vector<Links::Piece> pieces;
                for (const FillLine &line : island.fills)
                    if (is_sparse(line)) {
                        const Points points{printed_of(line, island.shift)};
                        pieces.push_back({points, std::vector<bool>(points.size() - 1, true)});
                    }
                todays += Links::turn_at_crossings(pieces);
            }
        notes << "turns possible on today's links: " << todays << "\n";
        std::size_t pieces{0};
        for (const LayerIn &layer : plain)
            for (const Island &island : layer.islands)
                pieces += std::count_if(island.fills.begin(), island.fills.end(), is_sparse);
        notes << "pieces of sparse infill today " << pieces << "\n";
    }
    notes << "bare lines " << turned.lines << ", links " << turned.links << " (" << turned.link_mm / 1000.
          << " m), ends off any border " << turned.off_border << ", odd " << turned.odd << ", too long " << turned.too_long
          << ", no room " << turned.no_room << "; pieces " << links.pieces << " without turns, " << turned.pieces
          << " with " << turned.turns << " turns\n";

    Settings works{settings}, fails{settings};
    for (Settings *one : {&works, &fails}) {
        if (const char *hole{std::getenv("A3D_HOLE")})
            one->hole_smallest = std::atof(hole);
        one->own_stretch = std::getenv("A3D_SHORT") != nullptr;
    }
    refuse(works, std::getenv("A3D_REFUSED"));
    refuse(fails, std::getenv("A3D_REFUSED_FAILS"));

    const std::string folder{out};
    std::ofstream columns{folder + "/columns.tsv"}, reasons{folder + "/reasons.tsv"}, joins{folder + "/joins.tsv"};
    joins << "column\twhich\tjoin\tcount\n";
    columns << "column\twhich\tstops\tretractions\ttravel_m\trows_halvable\trows_full\trows_short\tlaid_low_near"
               "\tcontour_late\tholes_late\n";
    reasons << "column\twhich\treason\tstops\tretractions\n";
    std::map<std::string, Tally> found;
    const auto column = [&](const std::string &name, const std::vector<LayerIn> &layers,
                            const std::function<void(Settings &)> &change, const bool pairs = false) {
        for (const bool failing : {false, true}) {
            Settings mine{failing ? fails : works};
            change(mine);
            const std::vector<LayerOut> order{order_of(layers, mine, pairs)};
            const Tally tally{tally_of(order, mine, rules, failing ? nullptr : &layers)};
            const char *which{failing ? "fails" : "works"};
            columns << name << '\t' << which << '\t' << tally.count.stops << '\t' << tally.count.retractions << '\t'
                    << tally.count.travel / 1000. << '\t' << tally.rows_halvable << '\t' << tally.rows_full << '\t'
                    << tally.rows_short << '\t'
                    << (failing ? std::string{"-"} : std::to_string(tally.near)) << '\t'
                    << (failing ? std::string{"-"} : std::to_string(tally.contour_late)) << '\t'
                    << (failing ? std::string{"-"} : std::to_string(tally.holes_late)) << std::endl;
            for (const auto &[why, counts] : tally.by_reason)
                reasons << name << '\t' << which << '\t' << name_of(why) << '\t' << counts.first << '\t' << counts.second
                        << std::endl;
            for (const auto &[join, count] : tally.joins)
                joins << name << '\t' << which << '\t' << join << '\t' << count << std::endl;
            joins << name << '\t' << which << "\tW3 half on a loop too short\t" << tally.short_half << std::endl;
            if (!failing)
                found[name] = tally;
        }
    };
    const auto nothing = [](Settings &) {};
    const auto last_row = [](Settings &s) { s.one_visit = true; };
    const auto kept_laps = [](Settings &s) { s.one_visit = true, s.keep_upper = true; };

    column("today", plain, nothing);
    column("1 last row", plain, last_row);
    column("1 laps kept", plain, kept_laps);
    column("2 links", linked, nothing);
    column("2+3 links, turns", crossed, nothing);
    // Each of the other fixes alone, on today's order. Branches are taken only with one visit per row.
    column("1 last row + branches", plain, [](Settings &s) { s.one_visit = true, s.branches = true; });
    column("alone: climb on a longer line", plain, [](Settings &s) { s.climb_longer = true; });
    column("alone: S3 lap entry", plain, [](Settings &s) { s.lap_entry = true; });
    column("alone: S4 two layers", plain, nothing, true);
    column("alone: S5 holes at full height", plain, [](Settings &s) { s.hole_full = true; });
    const bool kept{found["1 laps kept"].count.retractions < found["1 last row"].count.retractions};
    notes << "one visit: the infill starts " << (kept ? "from the first row, its upper laps kept" : "from the last row")
          << "\n";
    column("1+2 last row", linked, last_row);
    column("1+2 laps kept", linked, kept_laps);
    column("1+2+3 last row", crossed, last_row);
    column("1+2+3 laps kept", crossed, kept_laps);
    const bool kept_all{
        found["1+2+3 laps kept"].count.retractions < found["1+2+3 last row"].count.retractions};
    const auto best = [kept_all](Settings &s) { s.one_visit = true, s.keep_upper = kept_all; };
    const std::string all_three{kept_all ? "1+2+3 laps kept" : "1+2+3 last row"};
    notes << "with links and turns: " << all_three << "\n";
    const std::vector<std::pair<std::string, std::function<void(Settings &)>>> extras{
        {"+branches", [](Settings &s) { s.branches = true; }},
        {"+climb on a longer line", [](Settings &s) { s.climb_longer = true; }},
        {"+S3 lap entry", [](Settings &s) { s.lap_entry = true; }},
        {"+S5 holes at full height", [](Settings &s) { s.hole_full = true; }},
    };
    for (const auto &[name, set] : extras)
        column("1+2+3 " + name, crossed, [&best, &set = set](Settings &s) { best(s), set(s); });
    column("1+2+3 +S4 two layers", crossed, best, true);
    const auto everything = [&best, &extras](Settings &s) {
        best(s);
        for (const auto &[name, set] : extras)
            set(s);
    };
    column("all but S2", crossed, everything, true);
    column("all but S1 and S2", plain, everything, true);
    // Without the lap entry and the branches, for which audit 065 finds no shape which passes.
    const auto holes_too = [&best](Settings &s) { best(s), s.hole_full = true; };
    const auto holes_plain = [&](Settings &s) { kept ? kept_laps(s) : last_row(s), s.hole_full = true; };
    column("A: 1+S4+S5", plain, holes_plain, true);
    column("B: 1+S4+S5+2+3", crossed, holes_too, true);
    column("C: 1+S5", plain, holes_plain);
    column("D: 1+S5+2+3", crossed, holes_too);

    if (combining) {
        const std::vector<LayerIn> tall{slice(true, false, of_tall)};
        const std::vector<LayerIn> tall_bare{slice(true, true, of_tall_bare)};
        LinkTotals of_tall_links;
        const std::vector<LayerIn> tall_crossed{relinked(tall_bare, tall, true, of_tall_links, made)};
        column("combined, today's order", tall, nothing);
        column("S2", tall, [](Settings &s) { s.combined = true; });
        column("1+2+3 +S2", tall_crossed, [&best](Settings &s) { best(s), s.combined = true; });
        column("all with S2", tall_crossed, [&everything](Settings &s) { everything(s), s.combined = true; }, true);
        column("all with S2, without S1", tall, [&everything](Settings &s) { everything(s), s.combined = true; }, true);
    } else
        notes << "S2: the project does not combine infill\n";

    // What cannot be solved, by our own counts: in the column with everything, retractions (stops) by reason.
    const Tally &all{found["all but S2"]}, &today{found["today"]};
    const auto of = [](const Tally &tally, const std::initializer_list<Reason> which) {
        std::pair<std::size_t, std::size_t> result{0, 0};
        for (const Reason why : which)
            if (const auto it{tally.by_reason.find(why)}; it != tally.by_reason.end())
                result.first += it->second.first, result.second += it->second.second;
        return std::to_string(result.second) + " (" + std::to_string(result.first) + " stops)";
    };
    std::ostringstream limits;
    limits << "separate parts\t" << of(all, {Reason::Island}) << "\n";
    limits << "top lines in one direction\t" << of(all, {Reason::Monotonic}) << "\n";
    limits << "bridges\t" << of(all, {Reason::Bridge}) << "\n";
    limits << "infill ends without a partner\t" << turned.odd + turned.off_border << " ends\n";
    limits << "links with no room\t" << turned.no_room << " ends (too long " << turned.too_long << ")\n";
    limits << "pieces as generated, walls complete first\t"
           << of(today, {Reason::SparsePiece, Reason::SolidPiece, Reason::TopLine, Reason::Monotonic, Reason::Bridge}) << "\n";
    limits << "a lowered pass beside a finished line\t" << all.rows_full << " rows of " << all.rows_halvable
           << " at full height\n";
    limits << "support, skirt, gap fill, ironing\t"
           << of(all, {Reason::Support, Reason::Skirt, Reason::GapFill, Reason::Ironing}) << "\n";
    std::ofstream{folder + "/limits.txt"} << limits.str();
    std::ofstream{folder + "/notes.txt"} << notes.str();
    WARN(notes.str() << limits.str());
}

// ---- STEP-05B: the cases.

namespace {

// A wall of two lines, and within the nozzle's reach of it, not beside it, a pocket's wall and a rib: three rows.
Island ribbed(Made &made)
{
    Island island;
    island.id = 0;
    island.walls = {made.square({0., 0.}, 10., 0), made.square({0., 0.}, 9.58, 1),
        made.square({5.9, 0.}, 2.5, 0), made.square({5.9, 0.}, 2.92, 1),
        made.polyline({{-8., -8.82}, {-2., -8.82}}, ExtrusionRole::Perimeter),
        made.polyline({{-8., -8.40}, {-2., -8.40}}, ExtrusionRole::Perimeter)};
    island.fills = {made.line({{-9.13, -4.}, {2., -2.}, {-9.13, 0.}, {2., 2.}, {-9.13, 4.}})};
    return island;
}

// How often each row of walls is visited: the runs of its lines.
std::map<int, int> visits_of(const LayerOut &layer)
{
    std::map<int, int> result;
    int row{-1};
    for (const Item &item : layer.items) {
        if (item.what != What::Wall) {
            row = -1;
            continue;
        }
        if (item.row != row)
            ++result[item.row];
        row = item.row;
    }
    return result;
}

bool contour_first(const LayerOut &layer)
{
    std::map<int, bool> filled;
    for (const Item &item : layer.items) {
        if (item.what == What::Infill)
            filled[item.island] = true;
        if (item.what == What::Wall && !item.hole && filled[item.island])
            return false;
    }
    return true;
}

} // namespace

TEST_CASE("Arachne 3D order: one visit per wall row, none twice without a reason", "[Arachne3D][Order]")
{
    Made made;
    const std::vector<LayerIn> layers{layer_of({ribbed(made)}, 0.35), layer_of({ribbed(made)}, 0.5)};
    Settings settings;
    settings.flat = 1.;

    for (const LayerOut &layer : order_of(layers, settings)) {
        const std::map<int, int> visits{visits_of(layer)};
        CHECK(std::any_of(visits.begin(), visits.end(), [](const auto &row) { return row.second > 1; }));
    }

    settings.one_visit = true;
    for (const LayerOut &layer : order_of(layers, settings)) {
        const std::map<int, int> visits{visits_of(layer)};
        CHECK(visits.size() == 3);
        for (const auto &[row, count] : visits)
            CHECK(count == 1);
        CHECK(layer.rows_full > 0);
        CHECK(layer.rows_full < layer.rows_halvable);
        CHECK(too_near(layer, settings) == 0);
        CHECK(contour_first(layer));
    }

    settings.keep_upper = true;
    for (const LayerOut &layer : order_of(layers, settings)) {
        std::size_t twice{0};
        for (const auto &[row, count] : visits_of(layer))
            twice += count == 2;
        CHECK(twice == 1);
        std::size_t again{0};
        for (const Way &way : layer.ways)
            again += way.reason && *way.reason == Reason::RowVisitedAgain;
        CHECK(again == 1);
        CHECK(too_near(layer, settings) == 0);
        CHECK(contour_first(layer));
    }
}

TEST_CASE("Arachne 3D order: one visit lays no half beside another part's finished wall", "[Arachne3D][Order]")
{
    Made made;
    const std::vector<LayerIn> layers{layer_of({made.filled({0., 0.}, 0), made.filled({20.3, 0.}, 1)}, 0.35)};
    Settings settings;
    settings.flat = 1.;
    settings.one_visit = true;
    const std::vector<LayerOut> order{order_of(layers, settings)};
    CHECK(too_near(order.front(), settings) == 0);
    CHECK(order.front().rows_full == 1);
    CHECK(order.front().rows_halvable == 2);
}

TEST_CASE("Arachne 3D links: two closed rounds which cross become one path", "[Arachne3D][Order]")
{
    const auto piece = [](const std::vector<Vec2d> &points) {
        Links::Piece result;
        for (const Vec2d &point : points)
            result.points.push_back(Point::new_scale(point.x(), point.y()));
        result.of_line.assign(result.points.size() - 1, true);
        return result;
    };
    const auto square = [&piece](const double x, const double y) {
        return piece({{x, y}, {x + 10., y}, {x + 10., y + 10.}, {x, y + 10.}, {x, y}});
    };
    const auto length = [](const std::vector<Links::Piece> &pieces) {
        double result{0.};
        for (const Links::Piece &one : pieces)
            result += Links::length_of(one.points);
        return result;
    };
    std::vector<Links::Piece> pieces{square(0., 0.), square(5., 5.)};
    CHECK(Links::turn_at_crossings(pieces) == 1);
    REQUIRE(pieces.size() == 1);
    CHECK(pieces.front().closed());
    CHECK(length(pieces) == Approx(80.));

    pieces = {piece({{-5., 7.}, {20., 7.}}), square(0., 0.)};
    CHECK(Links::turn_at_crossings(pieces) == 1);
    REQUIRE(pieces.size() == 1);
    CHECK_FALSE(pieces.front().closed());
    CHECK(length(pieces) == Approx(65.));

    pieces = {piece({{-5., 7.}, {20., 7.}}), piece({{7., -5.}, {7., 20.}})};
    CHECK(Links::turn_at_crossings(pieces) == 0);
    CHECK(pieces.size() == 2);

    pieces = {square(0., 0.), square(20., 0.)};
    CHECK(Links::turn_at_crossings(pieces) == 0);
    CHECK(pieces.size() == 2);
}

TEST_CASE("Arachne 3D links: every line unchanged, every end with a partner or a reason", "[Arachne3D][Order]")
{
    const auto today{sliced_shape(box())};
    const auto without{sliced_shape(box(), {{"infill_anchor_max", "0"}, {"infill_anchor", "0"}})};
    const std::vector<LayerIn> linked{layers_of(today->print)}, bare{layers_of(without->print)};
    CHECK(lines_moved(bare, linked) == 0);

    Kept owned;
    LinkTotals totals;
    const std::vector<LayerIn> chosen{relinked(bare, linked, false, totals, owned)};
    REQUIRE(totals.lines > 0);
    CHECK(2 * totals.links + totals.off_border + totals.odd + totals.too_long + totals.no_room == 2 * totals.lines);
    CHECK(totals.off_border == 0);
    CHECK(totals.links > totals.lines / 2);
    // Every line is in one piece, once.
    double lines{0.}, laid{0.};
    double longest{0.};
    for (const LayerIn &layer : linked)
        for (const Island &island : layer.islands)
            longest = std::max(longest, island.link_cap);
    for (const LayerIn &layer : bare)
        for (const Island &island : layer.islands) {
            std::vector<Points> of_island;
            for (const FillLine &line : island.fills)
                if (is_sparse(line)) {
                    of_island.push_back(printed_of(line, island.shift));
                    lines += Links::length_of(of_island.back());
                }
            if (of_island.empty())
                continue;
            ExPolygons area{island.sparse_area};
            for (ExPolygon &part : area)
                part.translate(island.shift);
            for (const Links::Piece &piece : Links::choose(of_island, area, longest).pieces)
                for (std::size_t i = 0; i + 1 < piece.points.size(); ++i)
                    if (piece.of_line[i])
                        laid += Links::mm(piece.points[i], piece.points[i + 1]);
        }
    CHECK(laid == Approx(lines).margin(0.5));

    // With turns at crossings fewer pieces, nothing added.
    LinkTotals turned;
    relinked(bare, linked, true, turned, owned);
    CHECK(turned.pieces == totals.pieces - turned.turns);
}

TEST_CASE("Arachne 3D links: after turning no closed round crosses another piece", "[Arachne3D][Order]")
{
    std::vector<TriangleMesh> meshes{box(), TriangleMesh{make_cube(40., 23., 2.)}, TriangleMesh{make_cylinder(15., 2.)},
        Test::mesh(Test::TestMesh::cube_with_hole)};
    for (std::size_t shape = 0; shape < meshes.size(); ++shape) {
        const auto today{sliced_shape(meshes[shape])};
        const auto without{sliced_shape(meshes[shape], {{"infill_anchor_max", "0"}, {"infill_anchor", "0"}})};
        const std::vector<LayerIn> linked{layers_of(today->print)}, bare{layers_of(without->print)};
        double longest{0.};
        for (const LayerIn &layer : linked)
            for (const Island &island : layer.islands)
                longest = std::max(longest, island.link_cap);
        for (const LayerIn &layer : bare)
            for (const Island &island : layer.islands) {
                std::vector<Points> lines;
                for (const FillLine &line : island.fills)
                    if (is_sparse(line))
                        lines.push_back(printed_of(line, island.shift));
                if (lines.empty())
                    continue;
                ExPolygons area{island.sparse_area};
                for (ExPolygon &part : area)
                    part.translate(island.shift);
                Links::Chosen chosen{Links::choose(lines, area, longest)};
                Links::turn_at_crossings(chosen.pieces);
                std::size_t left{0};
                for (std::size_t a = 0; a < chosen.pieces.size(); ++a)
                    for (std::size_t b = 0; b < chosen.pieces.size(); ++b) {
                        const Links::Piece &round{chosen.pieces[a]}, &other{chosen.pieces[b]};
                        if (a == b || !round.closed())
                            continue;
                        Point at;
                        for (std::size_t i = 0; i + 1 < round.points.size(); ++i)
                            for (std::size_t j = 0; j + 1 < other.points.size(); ++j)
                                left += round.of_line[i] && other.of_line[j] &&
                                    Links::crossing(other.points[j], other.points[j + 1], round.points[i],
                                        round.points[i + 1], at);
                    }
                CHECK(left == 0);
            }
    }
}

TEST_CASE("Arachne 3D links: two rounds which the choice of links makes are turned into one", "[Arachne3D][Order]")
{
    // Two lines each way through a square: the short links are those along its sides, which make two rounds.
    const auto line = [](const double x0, const double y0, const double x1, const double y1) {
        return Points{Point::new_scale(x0, y0), Point::new_scale(x1, y1)};
    };
    const std::vector<Points> lines{line(8., 0., 8., 20.), line(12., 0., 12., 20.), line(0., 8., 20., 8.),
        line(0., 12., 20., 12.)};
    const ExPolygons area{ExPolygon{Polygon{{Point::new_scale(0., 0.), Point::new_scale(20., 0.),
        Point::new_scale(20., 20.), Point::new_scale(0., 20.)}}}};
    Links::Chosen chosen{Links::choose(lines, area, 12.)};
    CHECK(chosen.links == 4);
    REQUIRE(chosen.pieces.size() == 2);
    CHECK(chosen.pieces.front().closed());
    CHECK(chosen.pieces.back().closed());
    CHECK(Links::turn_at_crossings(chosen.pieces) == 1);
    REQUIRE(chosen.pieces.size() == 1);
    CHECK(Links::length_of(chosen.pieces.front().points) == Approx(4. * 20. + 4. * 4.));
}

TEST_CASE("Arachne 3D order: two layers at a time take parts apart one by one", "[Arachne3D][Order]")
{
    for (const double apart : {30., 16.4}) {
        Made made;
        std::vector<LayerIn> layers;
        for (int l = 0; l < 4; ++l)
            layers.push_back(layer_of({made.ring({0., 0.}, 0), made.ring({apart, 0.}, 1)}, 0.35 + 0.15 * l));
        Settings settings;
        settings.flat = 1.;
        std::vector<int> printed;
        std::size_t lines{0};
        for (const LayerOut &block : order_of(layers, settings, true)) {
            printed.push_back(block.layer);
            lines += block.items.size();
        }
        CHECK(lines == 16);
        if (apart > 20.)
            CHECK(printed == std::vector<int>{2, 3, 2, 3, 4, 5, 4, 5});
        else
            CHECK(printed == std::vector<int>{2, 3, 4, 5});
    }
}

TEST_CASE("Arachne 3D order: a row which branches off costs no stop where branches are taken", "[Arachne3D][Order]")
{
    Made made;
    Island island;
    island.id = 0;
    // Two small loops beside the inner line, inset 3: rows of their own, which no chain of the wall takes in.
    island.walls = {made.square({0., 0.}, 8., 0), made.square({0., 0.}, 7.58, 1),
        made.square({0., -6.2}, 1., 3), made.square({0., 6.2}, 1., 3)};
    island.fills = {made.line({{-7.13, -2.}, {-2., 0.}, {-7.13, 2.}})};
    const std::vector<LayerIn> layers{layer_of({island}, 0.35)};
    Settings settings;
    settings.flat = 1.;
    settings.one_visit = true;
    const auto counted = [&layers](const Settings &with) {
        std::pair<std::size_t, std::size_t> result{0, 0}; // joins by L14, stops
        const std::vector<LayerOut> order{order_of(layers, with)};
        for (const Way &way : order.front().ways) {
            result.first += way.join && *way.join == "L14";
            result.second += bool(way.reason);
        }
        return result;
    };
    const auto without{counted(settings)};
    CHECK(without.first == 0);
    settings.branches = true;
    const auto with{counted(settings)};
    CHECK(with.first > 0);
    CHECK(with.second < without.second);
    // The same plastic, and the long wall stays the one the branch is laid from: in, out, in as before. A row laid as a
    // branch is still counted as one which is not laid in, out, in.
    const auto laid_as = [&layers](const Settings &with) {
        const std::vector<LayerOut> order{order_of(layers, with)};
        double plastic{0.}, low{0.};
        for (const Item &item : order.front().items)
            if (item.what == What::Wall) {
                plastic += item.length() * (item.part == Part::Full ? 1. : 0.5);
                low += item.part == Part::Low ? item.length() : 0.;
            }
        return std::make_tuple(plastic, low, order.front().rows_halvable, order.front().rows_full);
    };
    const auto [plastic, low, halvable, full]{laid_as(settings)};
    settings.branches = false;
    const auto [plastic_before, low_before, halvable_before, full_before]{laid_as(settings)};
    CHECK(plastic == Approx(plastic_before).margin(0.5));
    // Without branches a loop laid first stands beside the wall, which then cannot be lowered.
    CHECK(low_before == 0.);
    CHECK(low > 50.);
    CHECK(halvable == halvable_before);
    CHECK(full < full_before);
}

TEST_CASE("Arachne 3D order: walls only end their layer on a row long enough for the climb", "[Arachne3D][Order]")
{
    Made made;
    Island island;
    island.id = 0;
    island.walls = {made.square({0., 0.}, 8., 0), made.square({0., 0.}, 7.58, 1), made.square({10., 0.}, 1., 0)};
    std::vector<LayerIn> layers;
    for (int l = 0; l < 3; ++l)
        layers.push_back(layer_of({island}, 0.35 + 0.15 * l));
    Settings settings;
    settings.flat = 1.;
    settings.climb_longer = true;
    for (const LayerOut &layer : order_of(layers, settings))
        CHECK(layer.items.back().loop > 20.);
}

TEST_CASE("Arachne 3D order: a refused hole is laid where the infill arrives when asked", "[Arachne3D][Order]")
{
    for (const Shape &shape : shapes()) {
        if (std::string{shape.name} != "plate with a hole")
            continue;
        const auto sliced{sliced_shape(TriangleMesh{shape.mesh})};
        const std::vector<LayerIn> layers{layers_of(sliced->print)};
        Settings settings{settings_of(sliced->print)};
        settings.hole_smallest = 1000.; // every hole refused
        const auto refused = [&layers](const Settings &with) {
            std::size_t result{0};
            for (const LayerOut &layer : order_of(layers, with))
                for (const Way &way : layer.ways)
                    result += way.reason && *way.reason == Reason::HoleSmall;
            return result;
        };
        CHECK(refused(settings) > 0);
        settings.hole_full = true;
        CHECK(refused(settings) == 0);
    }
}

TEST_CASE("Arachne 3D order: with the new rules the contour stays first and a hole before its infill", "[Arachne3D][Order]")
{
    for (Shape &shape : shapes()) {
        DYNAMIC_SECTION(shape.name)
        {
            const auto sliced{sliced_shape(std::move(shape.mesh))};
            const std::vector<LayerIn> layers{layers_of(sliced->print)};
            Settings settings{settings_of(sliced->print)};
            settings.one_visit = settings.branches = settings.climb_longer = settings.lap_entry = true;
            for (const bool kept : {false, true}) {
                settings.keep_upper = kept;
                const std::vector<LayerOut> order{order_of(layers, settings)};
                REQUIRE(order.size() == layers.size());
                std::size_t near{0}, contour{0}, holes{0};
                for (std::size_t l = 0; l < order.size(); ++l) {
                    near += too_near(order[l], settings);
                    contour += late_contour(order[l]);
                    holes += early_infill(layers[l], order[l]);
                }
                CHECK(near == 0);
                CHECK(contour == 0);
                CHECK(holes == 0);
            }
        }
    }
}

TEST_CASE("Arachne 3D order: a hole's wall laid after the infill beside it is seen", "[Arachne3D][Order]")
{
    Made made;
    Island island;
    island.id = 0;
    island.walls = {made.square({0., 0.}, 10., 0)};
    island.holes = {{made.square({0., 0.}, 2., 0)}};
    // A line which runs beside the hole's wall, and one which leads away from it.
    island.fills = {made.line({{-9., 2.3}, {9., 2.3}}), made.line({{-9., 8.}, {9., 8.}})};
    const std::vector<LayerIn> layers{layer_of({island}, 0.35)};
    LayerOut out;
    out.layer = 2;
    const auto lay = [&out](const ExtrusionEntity *entity, const What what, const bool hole) {
        Item item;
        item.what = what;
        item.island = 0;
        item.hole = hole;
        item.entity = entity;
        item.path = entity->as_polyline().points;
        out.items.push_back(item);
        out.ways.push_back({});
    };
    lay(island.walls.front(), What::Wall, false);
    lay(island.fills[0].entity, What::Infill, false);
    lay(island.fills[1].entity, What::Infill, false);
    lay(island.holes[0].front(), What::Wall, true);
    CHECK(early_infill(layers.front(), out) == 1);
    CHECK(late_contour(out) == 0);
    lay(island.walls.front(), What::Wall, false);
    CHECK(late_contour(out) == 1);
    std::swap(out.items[1], out.items[2]); // the line beside the hole now leads there
    CHECK(early_infill(layers.front(), out) == 0);
}

TEST_CASE("Arachne 3D order: two kinds of layer have no half line", "[Arachne3D][Order]")
{
    const auto sliced{sliced_shape(box(), {{"automatic_infill_combination", "0"}, {"infill_every_layers", "2"}})};
    const std::vector<LayerIn> layers{layers_of(sliced->print)};
    Settings settings{settings_of(sliced->print)};
    const auto lows = [&layers](const Settings &with) {
        std::size_t result{0};
        for (const LayerOut &layer : order_of(layers, with))
            for (const Item &item : layer.items)
                result += item.part == Part::Low;
        return result;
    };
    const std::size_t usual{lows(settings)};
    settings.combined = true;
    CHECK(lows(settings) < usual);
}

TEST_CASE("Arachne 3D order: two kinds of layer walk a wall with two faces from the face it ended on",
    "[Arachne3D][Order]")
{
    Made made;
    Island island;
    island.id = 0;
    island.walls = {made.square({0., 0.}, 10., 0), made.square({0., 0.}, 9.58, 1), made.square({0., 0.}, 9.16, 0)};
    std::vector<LayerIn> layers;
    for (int l = 0; l < 4; ++l)
        layers.push_back(layer_of({island}, 0.35 + 0.15 * l));
    Settings settings;
    settings.flat = 1.;
    settings.combined = true;
    // The first layer of the order starts at a corner, where the next line is further off than a step reaches.
    const std::vector<LayerOut> order{order_of(layers, settings)};
    REQUIRE(order.size() == 4);
    for (std::size_t l = 1; l < order.size(); ++l)
        for (const Way &way : order[l].ways)
            CHECK(way.join.has_value());
}

TEST_CASE("Arachne 3D order: no line begins low beside the row whose upper half led to it", "[Arachne3D][Order]")
{
    Made made;
    Island island;
    island.id = 0;
    // A wall of two lines and inside it, within reach, a line which is a row of its own (inset 3).
    island.walls = {made.square({0., 0.}, 10., 0), made.square({0., 0.}, 9.58, 1), made.square({0., 0.}, 9.16, 3)};
    island.fills = {made.line({{-8.71, -4.}, {8.71, -4.}})};
    const std::vector<LayerIn> layers{layer_of({island}, 0.35)};
    Settings settings;
    settings.flat = 1.;
    settings.one_visit = true;
    const std::vector<LayerOut> order{order_of(layers, settings)};
    CHECK(too_near(order.front(), settings) == 0);
    bool upper{false};
    for (std::size_t i = 1; i < order.front().items.size(); ++i)
        if (order.front().items[i - 1].part == Part::High && order.front().items[i].part != Part::High) {
            upper = upper || order.front().items[i].what == What::Wall;
            CHECK_FALSE(order.front().ways[i].join == std::string{"F1"});
        }
    CHECK(upper); // the case is there: an upper half, then a wall line
}

TEST_CASE("Arachne 3D order: from piece to piece along the last inner lap", "[Arachne3D][Order]")
{
    Made made;
    Island island;
    island.id = 0;
    island.walls = {made.square({0., 0.}, 8., 0), made.square({0., 0.}, 7.58, 1)};
    island.fills = {made.line({{-7.13, -4.}, {7.13, -4.}}), made.line({{-7.13, 0.}, {7.13, 0.}}),
        made.line({{-7.13, 4.}, {7.13, 4.}})};
    const std::vector<LayerIn> layers{layer_of({island}, 0.35)};
    Settings settings;
    const auto laps = [&layers](const Settings &with) {
        std::size_t result{0};
        const std::vector<LayerOut> order{order_of(layers, with)};
        for (const Way &way : order.front().ways)
            result += way.join && *way.join == "L17";
        return result;
    };
    CHECK(laps(settings) == 0);
    settings.lap_entry = true;
    CHECK(laps(settings) >= 2);
}

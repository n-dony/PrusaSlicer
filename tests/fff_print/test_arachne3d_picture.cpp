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
#include "libslic3r/SVG.hpp"
#include "libslic3r/TriangleMesh.hpp"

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

std::vector<LayerOut> order_of(const std::vector<LayerIn> &layers, const Settings &settings)
{
    Ordering ordering{settings};
    std::vector<LayerOut> result;
    for (const LayerIn &layer : layers)
        result.push_back(ordering.add(layer));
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

// ---- The order as a list of lines for the shared count (path_account.hpp).

// The path of the first layer ends where the order begins: the way from there is not known and counted as none.
std::vector<Account::Bead> beads_of(const std::vector<LayerOut> &order)
{
    std::vector<Account::Bead> result;
    for (std::size_t l = 0; l < order.size(); ++l)
        for (std::size_t i = 0; i < order[l].items.size(); ++i) {
            const Item &item{order[l].items[i]};
            const Way &way{order[l].ways[i]};
            const Vec2d from{unscaled(item.path.front())}, to{unscaled(item.path.back())};
            if (result.empty())
                result.push_back({1, 0., item.island, 0, from, from});
            result.push_back({int(l) + 2, order[l].z, item.island, 0, from, to, way.join.value_or(""), way.reason,
                way.refused});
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
        const auto on = [](const std::vector<unsigned char> &values) {
            return std::any_of(values.begin(), values.end(), [](const unsigned char value) { return value != 0; });
        };
        const std::optional<std::string> refused{Account::rule_refused(
            {{"only_retract_when_crossing_perimeters",
                 sliced.print.config().only_retract_when_crossing_perimeters.value ? "1" : "0"},
                {"avoid_crossing_perimeters", sliced.print.config().avoid_crossing_perimeters.value ? "1" : "0"},
                {"wipe", on(sliced.print.config().wipe.values) ? "1" : "0"}})};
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

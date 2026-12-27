// Continuous routes: the join at the infill start.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/Model.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
namespace Order = Slic3r::GCode::ExtrusionOrder;

namespace {

const std::vector<std::string> generators{"classic", "arachne"};

// Three perimeters and sparse infill, no route.
Items infilled(const std::string &generator, const Items &more = {})
{
    Items items{{"perimeter_generator", generator}, {"continuous_route", "off"}, {"fill_density", "20%"},
        {"solid_infill_below_area", "0"},
        {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

using Change = std::function<void(ModelObject &)>;

std::unique_ptr<Sliced> processed(
    const Items &items, TriangleMesh mesh, const Change &change = {}, const unsigned copies = 1)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config, false, copies);
    if (change) {
        change(*sliced->model.objects.front());
        sliced->print.apply(sliced->model, sliced->config);
    }
    sliced->print.process();
    return sliced;
}

TriangleMesh box(const double x = 12., const double y = 12., const double z = 2.) { return make_cube(x, y, z); }

// A square with a spur so thin that only gap fill goes into it.
TriangleMesh spurred()
{
    TriangleMesh mesh{make_cube(12., 12., 2.)};
    TriangleMesh spur{make_cube(8., 1.15, 2.)};
    spur.translate(11.99f, 5.f, 0.f);
    mesh.merge(spur);
    return mesh;
}

// A modifier over the half beyond the middle of x, with another infill.
void other_infill_on_one_half(ModelObject &object)
{
    const BoundingBoxf3 bounds{object.raw_mesh_bounding_box()};
    TriangleMesh mesh{make_cube(bounds.size().x() / 2. + 1., bounds.size().y() + 2., bounds.size().z() + 2.)};
    mesh.translate(float(bounds.center().x()), float(bounds.min.y() - 1.), float(bounds.min.z() - 1.));
    ModelVolume *volume{object.add_volume(std::move(mesh), ModelVolumeType::PARAMETER_MODIFIER)};
    volume->config.set_deserialize_strict("fill_density", "35%");
}

struct Island
{
    const Layer *layer;
    const LayerIsland *island;
    const ExtrusionEntityCollection *perimeters;
};

Island island_of(const Print &print, const std::size_t layer_index)
{
    const Layer *layer{print.objects().front()->layers()[layer_index]};
    REQUIRE(layer->lslices_ex.size() == 1);
    REQUIRE(layer->lslices_ex.front().islands.size() == 1);
    const LayerIsland &island{layer->lslices_ex.front().islands.front()};
    REQUIRE(!island.perimeters.empty());
    const LayerRegion &region{*layer->get_region(island.perimeters.region())};
    const auto *perimeters{dynamic_cast<const ExtrusionEntityCollection *>(
        region.perimeters().entities[*island.perimeters.begin()])};
    REQUIRE(perimeters != nullptr);
    return {layer, &island, perimeters};
}

// Whether the fills of the island have gap fill, and whether they have anything else.
std::pair<bool, bool> gap_fill_and_infill(const Island &of)
{
    bool gap{false}, infill{false};
    for (const LayerExtrusionRange &range : of.island->fills)
        for (const uint32_t id : range) {
            const auto *fill{static_cast<const ExtrusionEntityCollection *>(
                of.layer->get_region(range.region())->fills().entities[id])};
            for (const ExtrusionEntity *entity : fill->entities) {
                gap = gap || entity->role() == ExtrusionRole::GapFill;
                infill = infill || entity->role() != ExtrusionRole::GapFill;
            }
        }
    return {gap, infill};
}

bool is_sparse(const Island &of)
{
    for (const LayerExtrusionRange &range : of.island->fills)
        for (const uint32_t id : range)
            if (of.layer->get_region(range.region())->fills().entities[id]->role() != ExtrusionRole::InternalInfill)
                return false;
    return true;
}

std::size_t fill_regions(const Island &of)
{
    std::vector<uint32_t> regions;
    for (const LayerExtrusionRange &range : of.island->fills)
        if (std::find(regions.begin(), regions.end(), range.region()) == regions.end())
            regions.push_back(range.region());
    return regions.size();
}

Point any_point_of(const Island &of) { return of.perimeters->first_point(); }

// The G-code of the print with the infill of these islands told where to start.
std::string told(Print &print,
    const std::vector<std::pair<const ExtrusionEntityCollection *, Order::InfillStart>> &starts)
{
    struct Hook
    {
        ~Hook() { Planner::change_infill_starts_for_test = {}; }
    } reset;
    Planner::change_infill_starts_for_test = [&starts](auto &map) {
        for (const auto &[perimeters, start] : starts)
            map.insert_or_assign(perimeters, start);
    };
    return Test::gcode(print);
}

bool is_fill(const GcodeLine &line)
{
    return line.kind == MoveKind::Extrusion &&
        (line.type.find("infill") != std::string::npos || line.type == "Gap fill");
}

struct Fills
{
    Vec2d from, to; // where the first fill move of the layer starts and where the last one ends, mm
    std::vector<std::string> moves; // each by its two ends, the same for both directions, sorted
};

// The fill moves of one layer; of one of two copies the one nearer to `centre`.
std::optional<Fills> fills_of(const std::string &gcode, const int layer, const std::vector<Vec2d> &centres = {},
    const std::size_t copy = 0)
{
    const std::vector<GcodeLine> lines{parse(gcode)};
    std::optional<Fills> result;
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        if (line.layer != layer || !is_fill(line))
            continue;
        const Vec2d from{lines[i - 1].x, lines[i - 1].y}, to{line.x, line.y};
        if (centres.size() == 2 && (centres[copy] - to).norm() > (centres[1 - copy] - to).norm())
            continue;
        if (!result)
            result = Fills{from, to, {}};
        result->to = to;
        const std::string a{std::to_string(from.x()) + " " + std::to_string(from.y())},
            b{std::to_string(to.x()) + " " + std::to_string(to.y())};
        result->moves.push_back(std::min(a, b) + " " + std::max(a, b));
    }
    if (result)
        std::sort(result->moves.begin(), result->moves.end());
    return result;
}

Vec2d in_gcode(const Point &local, const PrintObject &object, const std::size_t copy = 0)
{
    return unscaled(Point{local + object.instances()[copy].shift});
}

// Every start of the island of this layer: the G-code starts there and ends where infill_run() says.
void check_every_start(Sliced &sliced, const std::size_t layer_index)
{
    const PrintObject &object{*sliced.print.objects().front()};
    const Island of{island_of(sliced.print, layer_index)};
    const std::vector<Order::InfillStart> starts{
        Order::infill_starts(*of.layer, *of.island, any_point_of(of))};
    REQUIRE(!starts.empty());
    // Not all of a long list: each export costs time.
    const std::size_t stride{std::max<std::size_t>(1, starts.size() / 12)};
    for (std::size_t i = 0; i < starts.size(); i += stride) {
        INFO("start " << i << " of " << starts.size());
        const Order::InfillStart &start{starts[i]};
        const std::optional<Order::InfillRun> run{Order::infill_run(*of.layer, *of.island, start)};
        REQUIRE(run);
        CHECK(run->first == start.at);
        const std::optional<Fills> printed{
            fills_of(told(sliced.print, {{of.perimeters, start}}), int(layer_index))};
        REQUIRE(printed);
        CHECK((printed->from - in_gcode(start.at, object)).norm() < 0.01);
        // A closed line stops short of its start by the seam gap.
        CHECK((printed->to - in_gcode(run->last, object)).norm() < 0.15);
    }
}

} // namespace

TEST_CASE("Routes join: the sparse infill starts at every place it offers", "[Routes][Join]")
{
    for (const std::string &generator : generators)
        for (const std::string pattern : {"grid", "rectilinear", "gyroid", "concentric", "stars", "honeycomb"}) {
            INFO(generator << ", " << pattern);
            const auto one{processed(infilled(generator, {{"fill_pattern", pattern}}), box())};
            REQUIRE(is_sparse(island_of(one->print, 4)));
            check_every_start(*one, 4);
            const auto two{processed(
                infilled(generator, {{"fill_pattern", pattern}}), box(), other_infill_on_one_half)};
            REQUIRE(fill_regions(island_of(two->print, 4)) == 2);
            REQUIRE(is_sparse(island_of(two->print, 4)));
            check_every_start(*two, 4);
        }
}

TEST_CASE("Routes join: solid infill starts at every place it offers", "[Routes][Join]")
{
    for (const std::string &generator : generators)
        for (const std::string pattern :
            {"rectilinear", "monotonic", "monotoniclines", "concentric", "alignedrectilinear"}) {
            INFO(generator << ", " << pattern);
            const auto sliced{processed(
                infilled(generator, {{"top_solid_layers", "1"}, {"top_fill_pattern", pattern}}), spurred())};
            const std::size_t top{sliced->print.objects().front()->layers().size() - 1};
            check_every_start(*sliced, top);
        }
}

TEST_CASE("Routes join: lines which may not be turned start at their first point only", "[Routes][Join]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto free{processed(infilled(generator, {{"fill_pattern", "rectilinear"}}), box())};
        const auto turned{processed(infilled(generator,
            {{"fill_pattern", "rectilinear"}, {"prefer_clockwise_movements", "1"}}), box())};
        const Island of{island_of(turned->print, 4)}, both{island_of(free->print, 4)};
        const std::size_t one_way{Order::infill_starts(*of.layer, *of.island, any_point_of(of)).size()};
        const std::size_t two_ways{Order::infill_starts(*both.layer, *both.island, any_point_of(both)).size()};
        REQUIRE(one_way > 0);
        CHECK(two_ways == 2 * one_way);
        check_every_start(*turned, 4);
    }
}

TEST_CASE("Routes join: a fill with a fixed order has one start and keeps its order", "[Routes][Join]")
{
    const auto sliced{processed(
        infilled("classic", {{"top_solid_layers", "1"}, {"top_fill_pattern", "monotoniclines"}}), box())};
    const std::size_t top{sliced->print.objects().front()->layers().size() - 1};
    const Island of{island_of(sliced->print, top)};
    std::size_t fills{0};
    for (const LayerExtrusionRange &range : of.island->fills)
        for (const uint32_t id : range) {
            const auto *fill{static_cast<const ExtrusionEntityCollection *>(
                of.layer->get_region(range.region())->fills().entities[id])};
            REQUIRE(!fill->can_reverse());
            REQUIRE(fill->entities.size() > 3);
            ++fills;
        }
    const std::vector<Order::InfillStart> starts{Order::infill_starts(*of.layer, *of.island, any_point_of(of))};
    REQUIRE(starts.size() == fills);
    REQUIRE(fills == 1);
    const std::string as_usual{Test::gcode(sliced->print)};
    const std::string as_told{told(sliced->print, {{of.perimeters, starts.front()}})};
    CHECK(fills_of(as_told, int(top))->moves == fills_of(as_usual, int(top))->moves);
}

TEST_CASE("Routes join: gap fill is no start of the infill", "[Routes][Join]")
{
    const auto alone{processed(infilled("classic", {{"perimeters", "1"}}), box(20., 1.15))};
    const Island thin{island_of(alone->print, 4)};
    REQUIRE(gap_fill_and_infill(thin) == std::make_pair(true, false));
    CHECK(Order::infill_starts(*thin.layer, *thin.island, any_point_of(thin)).empty());
    CHECK_FALSE(Order::infill_run(*thin.layer, *thin.island, {any_point_of(thin), any_point_of(thin)}));

    const auto beside{processed(infilled("classic", {{"perimeters", "1"}}), spurred())};
    const Island of{island_of(beside->print, 4)};
    REQUIRE(gap_fill_and_infill(of) == std::make_pair(true, true));
    const std::vector<Order::InfillStart> starts{Order::infill_starts(*of.layer, *of.island, any_point_of(of))};
    REQUIRE(!starts.empty());
    // No start lies in the spur.
    const double end_of_square{of.layer->lslices.front().contour.points.empty() ? 0. :
        unscaled<double>(get_extents(of.layer->lslices.front()).min.x()) + 12.};
    for (const Order::InfillStart &start : starts)
        CHECK(unscaled<double>(start.at.x()) < end_of_square);
    check_every_start(*beside, 4);
}

TEST_CASE("Routes join: combined infill has starts on the layers which print it", "[Routes][Join]")
{
    const auto sliced{processed(infilled("classic", {{"infill_every_layers", "2"}}), box())};
    const std::size_t layers{sliced->print.objects().front()->layers().size()};
    std::size_t with{0}, without{0};
    for (std::size_t i = 1; i < layers; ++i) {
        INFO("layer " << i);
        const Island of{island_of(sliced->print, i)};
        const bool infill{gap_fill_and_infill(of).second};
        (infill ? with : without) += 1;
        CHECK(Order::infill_starts(*of.layer, *of.island, any_point_of(of)).empty() != infill);
        if (infill)
            check_every_start(*sliced, i);
    }
    CHECK(with >= 3);
    CHECK(without >= 3);
}

TEST_CASE("Routes join: the start of the infill holds in each copy", "[Routes][Join]")
{
    const auto sliced{processed(infilled("classic", {{"fill_pattern", "gyroid"}}), box(), {}, 2)};
    const PrintObject &object{*sliced->print.objects().front()};
    REQUIRE(object.instances().size() == 2);
    const Island of{island_of(sliced->print, 4)};
    const std::vector<Order::InfillStart> starts{Order::infill_starts(*of.layer, *of.island, any_point_of(of))};
    REQUIRE(!starts.empty());
    const Order::InfillStart &start{starts.back()};
    const std::string gcode{told(sliced->print, {{of.perimeters, start}})};
    const std::vector<Vec2d> centres{centres_of(sliced->print)};
    for (std::size_t copy = 0; copy < 2; ++copy) {
        INFO("copy " << copy);
        const std::optional<Fills> printed{fills_of(gcode, 4, centres, copy)};
        REQUIRE(printed);
        CHECK((printed->from - in_gcode(start.at, object, copy)).norm() < 0.01);
    }
}

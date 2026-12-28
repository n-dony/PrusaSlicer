// Continuous routes: the join at the infill start.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include <oneapi/tbb/global_control.h>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteJoin.hpp"
#include "libslic3r/GCode/RouteWarnings.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;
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

// ---- The choice of the wall and of the infill start ----

namespace {

constexpr double Spacing{0.42}, Behind{8.}, Ahead{5.};
const double AnyMove{std::numeric_limits<double>::infinity()};

// A round line about the origin, its arc 0 at angle 0, turned as asked.
LoopLine ring(const double radius, const bool clockwise = false, const Vec2d &centre = {0., 0.})
{
    std::vector<Vec2d> points;
    const int sides{720};
    for (int i = 0; i < sides; ++i) {
        const double angle{(clockwise ? -1. : 1.) * 2. * PI * i / sides};
        points.push_back(centre + radius * Vec2d{std::cos(angle), std::sin(angle)});
    }
    points.push_back(points.front());
    const double height{0.2};
    const ExtrusionAttributes attributes{ExtrusionRole::Perimeter,
        ExtrusionFlow{height * Spacing, float(Spacing + height * (1. - PI / 4.)), float(height)}};
    return make_loop_line(points, std::vector<ExtrusionAttributes>(sides, attributes));
}

// A wall of three lines: the external of radius 10 and the innermost two spacings inside it.
JoinWall contour_wall(const double seam, const bool clockwise = false, const std::size_t index = 0)
{
    return {index, ring(10., clockwise), ring(10. - 2. * Spacing, clockwise), seam, Behind, Ahead};
}

Point scaled_at(const double radius, const double angle, const Vec2d &centre = {0., 0.})
{
    const Vec2d at{centre + radius * Vec2d{std::cos(angle), std::sin(angle)}};
    return Point{scale_(at.x()), scale_(at.y())};
}

double round_of(const double radius) { return 2. * PI * radius; }

double wrapped(double way, const double length)
{
    way = std::fmod(way, length);
    return way < 0. ? way + length : way;
}

} // namespace

TEST_CASE("Routes join: the seam goes before the infill start by ramp and link", "[Routes][Join]")
{
    const double length{contour_wall(0.).external.arc.back()};
    REQUIRE(length == Approx(round_of(10.)).margin(0.01));
    for (const bool clockwise : {false, true}) {
        INFO("clockwise " << clockwise);
        const double angle{2.};
        // Just inside the innermost line.
        const Point start{scaled_at(10. - 2. * Spacing - 0.4, angle)};
        const JoinChoice choice{choose_join({contour_wall(5., clockwise)}, {start}, AnyMove)};
        REQUIRE(choice.joins.size() == 1);
        const Join &join{choice.joins.front()};
        CHECK(join.beside);
        CHECK(join.start == 0u);
        CHECK(join.travel == 0.);
        const double on_external{wrapped((clockwise ? -angle : angle) * 10., length)};
        CHECK(join.seam == Approx(wrapped(on_external - Behind, length)).margin(0.05));
        CHECK(wrapped(5. + join.moved, length) == Approx(join.seam).margin(1e-6));
        CHECK(std::abs(join.moved) <= length / 2. + 1e-6);
    }
}

TEST_CASE("Routes join: the seam moves no further than the limit", "[Routes][Join]")
{
    // The start asks for a seam at Behind + 3 before the external's angle of the start; S is 3 mm short of it.
    const Point start{scaled_at(10. - 2. * Spacing - 0.4, 2.)};
    const double wanted{20. - Behind};
    const JoinWall wall{contour_wall(wanted - 3.)};
    const JoinChoice inside{choose_join({wall}, {start}, 3.1)};
    REQUIRE(inside.joins.size() == 1);
    CHECK(inside.joins.front().moved == Approx(3.).margin(0.05));
    const JoinChoice outside{choose_join({wall}, {start}, 2.9)};
    CHECK(outside.joins.empty());
    CHECK(outside.needed == Approx(3.).margin(0.05));
    CHECK(choose_join({wall}, {start}, AnyMove).joins.size() == 1);
    CHECK(choose_join({wall}, {}, AnyMove).joins.empty());
}

TEST_CASE("Routes join: the way of the seam is the shorter one round the loop", "[Routes][Join]")
{
    const double length{contour_wall(0.).external.arc.back()};
    // A start which asks for a seam 1 mm before the end of the loop.
    const Point start{scaled_at(10. - 2. * Spacing - 0.4, (Behind - 1.) / 10.)};
    const JoinChoice choice{choose_join({contour_wall(1.)}, {start}, AnyMove)};
    REQUIRE(choice.joins.size() == 1);
    CHECK(choice.joins.front().seam == Approx(length - 1.).margin(0.05));
    CHECK(choice.joins.front().moved == Approx(-2.).margin(0.05));
}

TEST_CASE("Routes join: a start beside a wall goes first, then the least move where no arrival is known",
    "[Routes][Join]")
{
    const Vec2d elsewhere{30., 0.};
    // A hole of three lines: its innermost line is the outer one of them.
    const double hole_length{ring(4., true, elsewhere).arc.back()};
    const Point beside_contour{scaled_at(10. - 2. * Spacing - 0.4, 0.5)};
    const Point beside_hole{scaled_at(4. + 2. * Spacing + 0.4, 0.5, elsewhere)};
    const Point far_off{scaled_at(1., 0.)};
    // The seam setting puts the hole's seam 1 mm from where its start asks for it, the contour's much further.
    const double hole_wanted{wrapped(-0.5 * 4. - Behind, hole_length)};
    const JoinWall hole{1, ring(4., true, elsewhere), ring(4. + 2. * Spacing, true, elsewhere),
        wrapped(hole_wanted + 1., hole_length), Behind, Ahead};
    const JoinWall contour{contour_wall(wrapped(5. - Behind + 9., round_of(10.)))};

    const JoinChoice both{choose_join({contour, hole}, {beside_hole, beside_contour}, AnyMove)};
    REQUIRE_FALSE(both.joins.empty());
    CHECK(both.joins.front().wall == 1);
    CHECK(both.joins.front().start == 0u);
    CHECK(both.joins.front().beside);
    CHECK(std::abs(both.joins.front().moved) == Approx(1.).margin(0.05));

    const JoinChoice only_hole{choose_join({contour, hole}, {far_off, beside_hole}, AnyMove)};
    REQUIRE_FALSE(only_hole.joins.empty());
    CHECK(only_hole.joins.front().wall == 1);
    CHECK(only_hole.joins.front().start == 1u);
    CHECK(only_hole.joins.front().beside);

    const JoinChoice none{choose_join({contour, hole}, {far_off}, AnyMove)};
    REQUIRE_FALSE(none.joins.empty());
    CHECK_FALSE(none.joins.front().beside);
}

TEST_CASE("Routes join: the start which gives the least travel to the walls is taken", "[Routes][Join]")
{
    const double length{round_of(10.)};
    const JoinWall plain{contour_wall(0.)};
    const auto start_at = [](const double arc) { return scaled_at(10. - 2. * Spacing - 0.4, arc / 10.); };
    // The path of a seam 'Behind' before a start begins 'Ahead' before that seam.
    const auto tip_for = [](const double start_arc) {
        const double angle{(start_arc - Behind - Ahead) / 10.};
        return Vec2d{(10. - 2. * Spacing) * Vec2d{std::cos(angle), std::sin(angle)}};
    };
    const Points starts{start_at(10.), start_at(25.), start_at(45.)};
    for (std::size_t wanted = 0; wanted < starts.size(); ++wanted) {
        INFO("start " << wanted);
        JoinWall wall{plain};
        wall.arrival = tip_for(wanted == 0 ? 10. : (wanted == 1 ? 25. : 45.));
        const JoinChoice choice{choose_join({wall}, starts, AnyMove)};
        REQUIRE(choice.joins.size() == 3);
        CHECK(choice.joins.front().start == wanted);
        CHECK(choice.joins.front().travel == Approx(0.).margin(0.05));
        CHECK(choice.joins[1].travel > 5.);
        CHECK(choice.joins[1].travel <= choice.joins[2].travel);
        // What is travelled before counts for the wall.
        wall.before = 2.;
        CHECK(choose_join({wall}, starts, AnyMove).joins.front().travel == Approx(2.).margin(0.05));
    }
    // With the limit the next best is taken: the seam of start 2 is 37 mm on, or 26 mm back.
    JoinWall wall{plain};
    wall.arrival = tip_for(45.);
    const JoinChoice limited{choose_join({wall}, starts, 20.)};
    REQUIRE_FALSE(limited.joins.empty());
    CHECK(limited.joins.front().start != 2u);
    CHECK(std::abs(limited.joins.front().moved) <= 20.);
    REQUIRE(length > 60.);
}

TEST_CASE("Routes join: without infill the path starts where the nozzle arrives", "[Routes][Join]")
{
    const double length{round_of(10.)};
    for (const bool clockwise : {false, true}) {
        INFO("clockwise " << clockwise);
        JoinWall wall{contour_wall(0., clockwise)};
        const double angle{2.};
        wall.arrival = Vec2d{(10. - 2. * Spacing - 0.3) * Vec2d{std::cos(angle), std::sin(angle)}};
        const JoinChoice choice{choose_join({wall}, {}, AnyMove)};
        REQUIRE(choice.joins.size() == 1);
        const Join &join{choice.joins.front()};
        CHECK_FALSE(join.start);
        CHECK(join.beside);
        CHECK(join.travel == Approx(0.3).margin(0.05));
        const double on_external{wrapped((clockwise ? -angle : angle) * 10., length)};
        CHECK(join.seam == Approx(wrapped(on_external + Ahead, length)).margin(0.05));
    }
    // The nearer of two walls.
    const Vec2d elsewhere{30., 0.};
    JoinWall near{contour_wall(0.)};
    JoinWall far{1, ring(4., true, elsewhere), ring(4. + 2. * Spacing, true, elsewhere), 0., Behind, Ahead};
    near.arrival = far.arrival = Vec2d{8., 0.};
    const JoinChoice choice{choose_join({far, near}, {}, AnyMove)};
    REQUIRE_FALSE(choice.joins.empty());
    CHECK(choice.joins.front().wall == 0);
    // Beyond the limit: nothing, and the least move.
    near.arrival = Vec2d{-9., 0.};
    const JoinChoice beyond{choose_join({near}, {}, 4.)};
    CHECK(beyond.joins.empty());
    CHECK(beyond.needed > 4.);
}

TEST_CASE("Routes join: with a short start the travel is that from the arrival to where the path may start",
    "[Routes][Join]")
{
    // A path which may start from 8 mm to 40 mm behind its seam, along a wall of 62.8 mm.
    JoinWall wall{contour_wall(0.)};
    wall.short_start = {8., 40.};
    const auto start_at = [](const double arc) { return scaled_at(10. - 2. * Spacing - 0.4, arc / 10.); };
    const auto on_line = [](const double arc, const double off) {
        const double angle{arc / 10.};
        return Vec2d{(10. - 2. * Spacing - off) * Vec2d{std::cos(angle), std::sin(angle)}};
    };
    // One infill start, so the seam is given: Behind before it.
    const double seam{30. - Behind};
    for (const auto &[arrival, travel, lands] : {std::tuple{seam + 20., 0.3, true},
             // Before the first place the path may start at, and behind the last one.
             std::tuple{seam + 4., 3.64, true}, std::tuple{seam + 42., 1.83, true},
             // Where the plain path starts anyway.
             std::tuple{seam - Ahead, 0.3, false}}) {
        INFO("arrival " << arrival);
        wall.arrival = on_line(arrival, travel == 0.3 ? 0.3 : 0.);
        const JoinChoice choice{choose_join({wall}, {start_at(30.)}, AnyMove)};
        REQUIRE(choice.joins.size() == 1);
        CHECK(choice.joins.front().lands == lands);
        CHECK(choice.joins.front().travel == Approx(travel).margin(0.3));
    }
    // Off the wall by more than the reach of an infill start too: the start is still the shorter way.
    wall.arrival = on_line(seam + 20., 2.);
    const JoinChoice off{choose_join({wall}, {start_at(30.)}, AnyMove)};
    CHECK(off.joins.front().lands);
    CHECK(off.joins.front().travel == Approx(2.).margin(0.3));
}

TEST_CASE("Routes join: equally good starts give the same one in any order", "[Routes][Join]")
{
    // Two starts which ask for a move of the same length, one forwards and one backwards.
    const double seam{20.};
    const Point ahead{scaled_at(10. - 2. * Spacing - 0.4, (seam + Behind + 2.) / 10.)};
    const Point behind_it{scaled_at(10. - 2. * Spacing - 0.4, (seam + Behind - 2.) / 10.)};
    const Points first{ahead, behind_it}, second{behind_it, ahead};
    const JoinWall a{contour_wall(seam)}, b{contour_wall(seam, false, 1)};
    const JoinChoice one{choose_join({a, b}, first, AnyMove)}, other{choose_join({b, a}, second, AnyMove)};
    REQUIRE(one.joins.size() == 4);
    REQUIRE(other.joins.size() == 4);
    CHECK(std::abs(one.joins.front().moved) == Approx(2.).margin(0.05));
    CHECK(one.joins.front().wall == 0);
    CHECK(other.joins.front().wall == 0);
    CHECK(first[*one.joins.front().start] == second[*other.joins.front().start]);
    CHECK(one.joins.front().seam == Approx(other.joins.front().seam).margin(1e-6));
}

// ---- The planner: the join moves to the infill start ----

namespace {

const std::vector<std::string> half_heights{"half_height", "half_height_half_loops"};

// Three perimeters, sparse infill and the seam at the rear, joined at the infill start or not.
Items joined(const std::string &route, const std::string &generator, const bool join, const Items &more = {})
{
    Items items{{"perimeter_generator", generator}, {"continuous_route", route}, {"fill_density", "20%"},
        {"solid_infill_below_area", "0"}, {"seam_position", "rear"}, {"retract_before_travel", "1.5"},
        {"retract_length", "0.8"}, {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"},
        {"continuous_route_join_at_infill", join ? "1" : "0"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// `items`, and the seam of walls on layers without infill where the nozzle arrives, where that is asked for.
Items with_arrival(Items items, const bool arrival = true)
{
    if (arrival)
        items.emplace_back("continuous_route_seam_without_infill", "nozzle_arrival");
    return items;
}

TriangleMesh cylinder_of(const double radius = 10., const double height = 2.) { return make_cylinder(radius, height); }

// A polygon from z 0 to `height`.
TriangleMesh prism(const std::vector<Vec2d> &outline, const double height)
{
    ExPolygon shape;
    for (const Vec2d &point : outline)
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    indexed_triangle_set its;
    for (const double z : {0., height}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A block with a narrow fin which has a wider head: some of the fin's lines are in no path.
TriangleMesh finned()
{
    return prism({{0., 0.}, {14.45, 0.}, {14.45, 8.45}, {8.22, 8.45}, {8.22, 9.35}, {9.22, 9.35}, {9.22, 11.72},
                     {5.22, 11.72}, {5.22, 9.35}, {6.22, 9.35}, {6.22, 8.45}, {0., 8.45}},
        4.);
}

// Two blocks held together by a neck of 1.8 mm.
TriangleMesh necked()
{
    return prism({{0., 0.}, {15., 0.}, {15., 9.1}, {31., 9.1}, {31., 0.}, {46., 0.}, {46., 20.}, {31., 20.},
                     {31., 10.9}, {15., 10.9}, {15., 20.}, {0., 20.}},
        4.);
}

// The way of the travel moves of each layer, mm.
std::map<int, double> travels(const std::string &gcode)
{
    std::map<int, double> result;
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.e <= 0.)
            result[line.layer] += std::hypot(line.x - before.x, line.y - before.y);
        before = line;
    }
    return result;
}

// A cone which widens upwards, from z 0 to `height`.
TriangleMesh widening(const double bottom, const double top, const double height, const int sides = 180)
{
    indexed_triangle_set its;
    for (const auto &[radius, z] : {std::pair{bottom, 0.}, std::pair{top, height}})
        for (int i = 0; i < sides; ++i)
            its.vertices.emplace_back(float(radius * std::cos(2. * M_PI * i / sides)),
                float(radius * std::sin(2. * M_PI * i / sides)), float(z));
    const int below{2 * sides}, above{2 * sides + 1};
    its.vertices.emplace_back(0.f, 0.f, 0.f);
    its.vertices.emplace_back(0.f, 0.f, float(height));
    for (int i = 0; i < sides; ++i) {
        const int j{(i + 1) % sides};
        its.indices.emplace_back(i, j, sides + j);
        its.indices.emplace_back(i, sides + j, sides + i);
        its.indices.emplace_back(below, j, i);
        its.indices.emplace_back(above, sides + i, sides + j);
    }
    return TriangleMesh{its};
}

// A round tube from z 0 to `height`: a thin wall, both sides of which show.
TriangleMesh tube(const double outer, const double inner, const double height, const int sides = 180)
{
    ExPolygon shape;
    Polygon hole;
    for (int i = 0; i < sides; ++i) {
        const double angle{2. * M_PI * i / sides};
        shape.contour.points.emplace_back(Point::new_scale(outer * std::cos(angle), outer * std::sin(angle)));
        hole.points.emplace_back(Point::new_scale(inner * std::cos(-angle), inner * std::sin(-angle)));
    }
    shape.holes.push_back(hole);
    indexed_triangle_set its;
    for (const double z : {0., height}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., height));
    its_merge(its, wall_strip(shape.holes.front(), 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A square with a square hole, the hole's side half of that of the square.
TriangleMesh framed()
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{0., 0.}, {24., 0.}, {24., 24.}, {0., 24.}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    Polygon hole;
    for (const Vec2d &point : {Vec2d{6., 6.}, {6., 18.}, {18., 18.}, {18., 6.}})
        hole.points.emplace_back(Point::new_scale(point.x(), point.y()));
    shape.holes.push_back(hole);
    indexed_triangle_set its;
    for (const double z : {0., 2.}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., 2.));
    for (const Polygon &of_hole : shape.holes)
        its_merge(its, wall_strip(of_hole, 0., 2.));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// From the last wall extrusion to the first fill extrusion which follows it.
struct Arrival
{
    Vec2d tip, from; // where the walls end and the infill starts
    bool retracted{false};
    double gap() const { return (from - tip).norm(); }
};

std::map<int, std::vector<Arrival>> arrivals(const std::string &gcode)
{
    std::map<int, std::vector<Arrival>> result;
    std::optional<Arrival> waiting;
    int layer{-1};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.layer != layer)
            waiting.reset();
        layer = line.layer;
        if (is_wall(line)) {
            waiting = Arrival{{line.x, line.y}, {}, false};
        } else if (waiting) {
            waiting->retracted = waiting->retracted || line.e < 0. || line.text.rfind("G10", 0) == 0;
            if (is_fill(line)) {
                waiting->from = {before.x, before.y};
                result[layer].push_back(*waiting);
                waiting.reset();
            }
        }
        before = line;
    }
    return result;
}

double mean_gap(const std::map<int, std::vector<Arrival>> &of)
{
    double sum{0.};
    std::size_t count{0};
    for (const auto &[layer, list] : of)
        if (layer > 0)
            for (const Arrival &arrival : list) {
                sum += arrival.gap();
                ++count;
            }
    return count == 0 ? 0. : sum / count;
}

// The wall moves of each layer.
std::map<int, std::vector<std::string>> walls_of_layers(const std::string &gcode)
{
    std::map<int, std::vector<std::string>> result;
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line))
            result[line.layer].push_back(std::to_string(line.x) + " " + std::to_string(line.y) + " " +
                std::to_string(line.z) + " " + std::to_string(line.e) + " " + line.type);
    return result;
}

// Of each layer, the way from the last extrusion of the layer below it to its first wall.
std::map<int, double> ways_in(const std::string &gcode)
{
    std::map<int, double> result;
    std::optional<Vec2d> last;
    int layer{-1};
    bool first{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.layer != layer)
            first = true;
        layer = line.layer;
        if (line.e > 0. && (is_wall(line) || is_fill(line))) {
            if (first && is_wall(line) && last)
                result[layer] = (Vec2d{before.x, before.y} - *last).norm();
            first = false;
            last = Vec2d{line.x, line.y};
        }
        before = line;
    }
    return result;
}

// The paths of the islands of a layer.
std::vector<const Route *> paths_of_layer(const Sliced &sliced, const Planner &planner, const std::size_t layer)
{
    std::vector<const Route *> result;
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const Route *route{planner.find(line)};
                        route != nullptr && std::find(result.begin(), result.end(), route) == result.end())
                        result.push_back(route);
    return result;
}

std::vector<std::string> path_points(const Route &route)
{
    std::vector<std::string> result;
    for (const GCode::SmoothPathElement &element : route.path)
        for (const Geometry::ArcWelder::Segment &segment : element.path)
            result.push_back(std::to_string(segment.point.x()) + " " + std::to_string(segment.point.y()));
    return result;
}

// The seam of the outer line moved as far as the last tip did: its way round a cylinder of this radius, mm along the
// outer line.
double moved_round(const Arrival &on, const Arrival &off, const Vec2d &centre, const double radius)
{
    const Vec2d a{on.tip - centre}, b{off.tip - centre};
    return std::abs(std::atan2(a.x() * b.y() - a.y() * b.x(), a.dot(b))) * radius;
}

// Sliced with `state` painted on the side facets whose middle, in the object, `on` takes.
std::unique_ptr<Sliced> painted_where(const Items &items, TriangleMesh mesh, const TriangleStateType state,
    const std::function<bool(const Vec2d &)> &on, const unsigned copies = 1)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    ModelObject *object{sliced->model.add_object()};
    object->name = "part.stl";
    ModelVolume *volume{object->add_volume(std::move(mesh))};
    for (unsigned copy = 0; copy < copies; ++copy)
        object->add_instance();
    TriangleSelector selector{volume->mesh()};
    const indexed_triangle_set &its{volume->mesh().its};
    std::size_t count{0};
    for (std::size_t i = 0; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        // The volume has centred its mesh.
        const Vec2d middle{(volume->get_matrix() * ((a + b + c) / 3.f).cast<double>()).head<2>()};
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f || !on(middle))
            continue;
        selector.set_facet(int(i), state);
        ++count;
    }
    REQUIRE(count > 0);
    REQUIRE(volume->seam_facets.set(selector));
    Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

// Sliced with an enforcer on the side facets whose middle lies within `around` of `seam`, in x and in y.
std::unique_ptr<Sliced> painted(const Items &items, TriangleMesh mesh, const Vec2d &seam, const Vec2d &around)
{
    return painted_where(items, std::move(mesh), TriangleStateType::ENFORCER,
        [seam, around](const Vec2d &middle) { return ((middle - seam).cwiseAbs() - around).maxCoeff() <= 0.; });
}

// Of each layer, where the lines of the outer perimeter start and end.
std::map<int, std::vector<Vec2d>> external_joints(const std::string &gcode)
{
    std::map<int, std::vector<Vec2d>> result;
    std::optional<Vec2d> on;
    int layer{-1};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        const bool external{line.e > 0. && line.layer == layer && line.type == "External perimeter" &&
            (line.x != before.x || line.y != before.y)};
        if (external && !on)
            result[line.layer].push_back({before.x, before.y});
        if (external)
            on = Vec2d{line.x, line.y};
        else if (on && (line.x != before.x || line.y != before.y || line.layer != layer)) {
            result[layer].push_back(*on);
            on.reset();
        }
        layer = line.layer;
        before = line;
    }
    return result;
}

// The same, the places of each layer in an order of their own: which path is printed first is not looked at.
std::map<int, std::vector<std::pair<double, double>>> external_places(const std::string &gcode)
{
    std::map<int, std::vector<std::pair<double, double>>> result;
    for (const auto &[layer, places] : external_joints(gcode)) {
        for (const Vec2d &place : places)
            result[layer].emplace_back(place.x(), place.y());
        std::sort(result[layer].begin(), result[layer].end());
    }
    return result;
}

bool prints_infill(const Sliced &sliced, const std::size_t layer)
{
    const Layer &of{*sliced.print.objects().front()->layers()[layer]};
    return std::any_of(of.lslices_ex.begin(), of.lslices_ex.end(), [&of](const LayerSlice &slice) {
        return std::any_of(slice.islands.begin(), slice.islands.end(), [&of](const LayerIsland &island) {
            return !Order::infill_starts(of, island, Point{0, 0}).empty();
        });
    });
}

// The routes of every layer above the first are there, each of them.
std::size_t layers_of(const Sliced &sliced) { return sliced.print.objects().front()->layers().size(); }

} // namespace

TEST_CASE("Routes join: the path ends where the infill starts", "[Routes][Join]")
{
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators)
            for (const std::string pattern : {"grid", "rectilinear"})
                for (const bool round : {false, true}) {
                    INFO(route << ", " << generator << ", " << pattern << ", " << (round ? "cylinder" : "box"));
                    const Items items{{"fill_pattern", pattern}};
                    const auto mesh = [round]() { return round ? cylinder_of() : box(20., 20.); };
                    const auto off{slice_mesh(config_with(joined(route, generator, false, items)), mesh())};
                    const auto on{slice_mesh(config_with(joined(route, generator, true, items)), mesh())};
                    const auto without{arrivals(off->gcode)}, with{arrivals(on->gcode)};
                    // There is a way to shorten.
                    REQUIRE(mean_gap(without) > 1.4);
                    const Planned planned{on->print};
                    for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
                        INFO("layer " << layer);
                        REQUIRE(paths_of_layer(*on, planned.planner, layer).size() == 1);
                        REQUIRE(with.count(int(layer)) == 1);
                        REQUIRE(with.at(int(layer)).size() == 1);
                        const Arrival &arrival{with.at(int(layer)).front()};
                        CHECK(arrival.gap() < (route == "half_height" ? 0.9 : 1.3));
                        CHECK_FALSE(arrival.retracted);
                    }
                    const Report &report{only_report(planned.planner, on->print.objects().front())};
                    CHECK(report.join_moved.layers == layers_of(*on) - 1);
                    CHECK(report.join_moved.mm > 0.);
                    CHECK(report.join_beyond.layers == 0);
                    CHECK(report.join_far.layers == 0);
                    CHECK(report.join_unfit.layers == 0);
                }
}

TEST_CASE("Routes join: without the setting or a Half height nothing moves", "[Routes][Join]")
{
    for (const std::string route : {"half_loops", "one_crossing", "off"}) {
        INFO(route);
        const auto off{slice_mesh(config_with(joined(route, "classic", false)), cylinder_of())};
        const auto on{slice_mesh(config_with(joined(route, "classic", true)), cylinder_of())};
        CHECK(body_of(on->gcode) == body_of(off->gcode));
    }
}

TEST_CASE("Routes join: each path lays the same plastic as without the join", "[Routes][Join]")
{
    for (const std::string &route : half_heights) {
        INFO(route);
        const auto off{slice_mesh(config_with(joined(route, "classic", false)), box(20., 20.))};
        const auto on{slice_mesh(config_with(joined(route, "classic", true)), box(20., 20.))};
        const Planned without{off->print}, with{on->print};
        for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
            INFO("layer " << layer);
            const auto a{paths_of_layer(*off, without.planner, layer)}, b{paths_of_layer(*on, with.planner, layer)};
            REQUIRE(a.size() == 1);
            REQUIRE(b.size() == 1);
            CHECK(volume_of(*b.front()) == Approx(volume_of(*a.front())).epsilon(0.001));
            CHECK(b.front()->members.size() == a.front()->members.size());
        }
    }
}

TEST_CASE("Routes join: the seam moves no further than the seam move limit", "[Routes][Join]")
{
    const Vec2d centre{100., 100.};
    for (const std::string &route : half_heights) {
        INFO(route);
        const Items items{{"fill_pattern", "rectilinear"}};
        const auto off{slice_mesh(config_with(joined(route, "classic", false, items)), cylinder_of())};
        const auto any{slice_mesh(config_with(joined(route, "classic", true, items)), cylinder_of())};
        const auto without{arrivals(off->gcode)};
        double farthest{0.};
        for (const auto &[layer, list] : arrivals(any->gcode))
            if (layer > 0)
                farthest = std::max(farthest, moved_round(list.front(), without.at(layer).front(), centre, 9.775));
        // Less than some layers move without a limit; on some layers there is a start within it, on others none.
        const double limit{8.};
        REQUIRE(farthest > limit + 3.);
        const Items limited{{"fill_pattern", "rectilinear"},
            {"continuous_route_max_seam_move", std::to_string(limit)}};
        const auto on{slice_mesh(config_with(joined(route, "classic", true, limited)), cylinder_of())};
        const auto with{arrivals(on->gcode)};
        std::size_t stayed{0}, went{0};
        for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
            INFO("layer " << layer << ", limit " << limit);
            const double move{moved_round(with.at(int(layer)).front(), without.at(int(layer)).front(), centre, 9.775)};
            CHECK(move < limit + 0.3);
            // The path ends where it did: the seam stayed. Where it starts may follow the nozzle all the same.
            if (move < 0.3)
                ++stayed;
            else
                ++went;
        }
        CHECK(stayed > 0);
        CHECK(went > 0);
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_beyond.layers == stayed);
        CHECK(report.join_beyond.mm > limit);
        CHECK(report.join_moved.layers == went);
        CHECK(report.join_moved.mm <= limit + 0.01);
    }
}

TEST_CASE("Routes join: a painted seam stays", "[Routes][Join]")
{
    for (const std::string &route : half_heights) {
        INFO(route);
        const auto off{painted(joined(route, "classic", false), cylinder_of(), {0., -10.}, {0.6, 0.4})};
        const auto on{painted(joined(route, "classic", true), cylinder_of(), {0., -10.}, {0.6, 0.4})};
        // The external as without the setting; of Half height the path may start where the nozzle arrives.
        const auto externals = [](const std::string &gcode) {
            std::map<int, std::vector<std::string>> result{walls_of_layers(gcode)};
            for (auto &[layer, moves] : result)
                moves.erase(std::remove_if(moves.begin(), moves.end(),
                                [](const std::string &move) { return move.find("External") == std::string::npos; }),
                    moves.end());
            return result;
        };
        CHECK(externals(on->gcode) == externals(off->gcode));
        if (route == "half_height_half_loops")
            CHECK(walls_of_layers(on->gcode) == walls_of_layers(off->gcode));
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_painted.layers == layers_of(*on) - 1);
        CHECK(report.join_moved.layers == 0);
    }
}

TEST_CASE("Routes join: the seam is not moved to where it is painted not to be", "[Routes][Join]")
{
    // A cylinder which may have its seam at the rear only: in the rear third, and in the rear half, which leaves
    // room on some layers for the join.
    const Vec2d centre{100., 100.};
    const double radius{12.};
    for (const double allowed : {M_PI / 3., M_PI / 2.}) {
        const auto blocked{[allowed](const Vec2d &middle) {
            return std::abs(std::remainder(std::atan2(middle.y(), middle.x()) - M_PI / 2., 2. * M_PI)) > allowed;
        }};
        // How far into the blocked part the farthest of the places lies, mm along the outer line.
        const auto into_blocked = [&](const std::vector<Vec2d> &places) {
            double most{0.};
            for (const Vec2d &place : places) {
                const double angle{std::atan2(place.y() - centre.y(), place.x() - centre.x())};
                most = std::max(most, radius * (std::abs(std::remainder(angle - M_PI / 2., 2. * M_PI)) - allowed));
            }
            return most;
        };
        for (const std::string &route : half_heights)
            for (const std::string &generator : generators) {
                INFO("allowed " << allowed << ", " << route << ", " << generator);
                const Items items{{"seam_position", "random"}, {"fill_pattern", "rectilinear"}};
                const auto sliced = [&](const bool join) {
                    return painted_where(joined(route, generator, join, items), cylinder_of(radius, 4.),
                        TriangleStateType::BLOCKER, blocked);
                };
                const auto off{sliced(false)}, on{sliced(true)};
                const auto without{external_joints(off->gcode)}, with{external_joints(on->gcode)};
                std::size_t moved{0}, kept{0};
                for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
                    INFO("layer " << layer);
                    REQUIRE(with.count(int(layer)) == 1);
                    REQUIRE(without.count(int(layer)) == 1);
                    // Where the seam moved, all of its joints on the outer line are out of the painted part.
                    if (with.at(int(layer)) != without.at(int(layer))) {
                        ++moved;
                        CHECK(into_blocked(with.at(int(layer))) < 0.6);
                    } else {
                        ++kept;
                    }
                }
                // The join is made where it may be, and told where it may not.
                if (allowed > 1.5)
                    CHECK(moved > 0);
                else
                    CHECK(kept > 0);
                const Planned planned{on->print};
                const Report &report{only_report(planned.planner, on->print.objects().front())};
                CHECK(report.join_moved.layers == moved);
                CHECK(report.join_blocked.layers == kept);
                CHECK(report.join_beyond.layers == 0);
                CHECK(report.join_painted.layers == 0);
            }
    }
}

TEST_CASE("Routes join: the seam is not moved for the infill where other lines are printed after the path",
    "[Routes][Join]")
{
    // Of a finned block and of two blocks on a neck some lines are in no path and are printed after it.
    const bool arrival{GENERATE(false, true)};
    INFO((arrival ? "where the nozzle arrives" : "as the seam settings say"));
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators)
            for (const bool neck : {false, true}) {
                INFO(route << ", " << generator << ", " << (neck ? "neck" : "fin"));
                const Items items{{"fill_pattern", "rectilinear"}, {"infill_every_layers", "2"}};
                const auto mesh = [neck]() { return neck ? necked() : finned(); };
                const auto off{slice_mesh(config_with(joined(route, generator, false, items)), mesh())};
                const auto on{slice_mesh(config_with(joined(route, generator, true, with_arrival(items, arrival))), mesh())};
                const auto without{external_joints(off->gcode)}, with{external_joints(on->gcode)};
                const auto way_off{travels(off->gcode)}, way_on{travels(on->gcode)};
                // The sparse infill is combined over two layers, so some layers have none.
                double sum_off{0.}, sum_on{0.};
                std::size_t with_infill{0}, moved{0};
                for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
                    INFO("layer " << layer);
                    const bool infill{prints_infill(*on, layer)};
                    with_infill += infill;
                    sum_off += way_off.at(int(layer));
                    sum_on += way_on.at(int(layer));
                    // A seam moves only without infill and where that is asked for: for the travel alone, and only
                    // where that gets shorter.
                    if (with.at(int(layer)) != without.at(int(layer))) {
                        ++moved;
                        CHECK(arrival);
                        CHECK_FALSE(infill);
                        CHECK(way_on.at(int(layer)) < way_off.at(int(layer)) - 0.5);
                    }
                }
                CHECK(sum_on <= sum_off + 1.);
                const Planned planned{on->print};
                const Report &report{only_report(planned.planner, on->print.objects().front())};
                CHECK(report.join_moved.layers == moved);
                CHECK(report.join_arrived.layers == moved);
                CHECK(with_infill >= 3);
                CHECK(with_infill < layers_of(*on) - 1);
                CHECK(report.join_apart.layers == with_infill);
            }
}

TEST_CASE("Routes join: with a hidden step limit no line is left out of a path for the join", "[Routes][Join]")
{
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const Items items{{"fill_pattern", "rectilinear"}, {"continuous_route_max_step_move", "10"}};
            const auto off{slice_mesh(config_with(joined(route, generator, false, items)), finned())};
            const auto on{slice_mesh(config_with(joined(route, generator, true, items)), finned())};
            const Planned without{off->print}, with{on->print};
            for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
                INFO("layer " << layer);
                std::size_t a{0}, b{0};
                for (const Route *path : paths_of_layer(*off, without.planner, layer))
                    a += path->members.size();
                for (const Route *path : paths_of_layer(*on, with.planner, layer))
                    b += path->members.size();
                CHECK(b >= a);
            }
        }
}

TEST_CASE("Routes join: of a part with a hole one wall ends at the infill, the other keeps its seam", "[Routes][Join]")
{
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const auto off{slice_mesh(config_with(joined(route, generator, false)), framed())};
            const auto on{slice_mesh(config_with(joined(route, generator, true)), framed())};
            const Planned without{off->print}, with{on->print};
            const auto arrived{arrivals(on->gcode)};
            for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
                INFO("layer " << layer);
                const auto a{paths_of_layer(*off, without.planner, layer)}, b{paths_of_layer(*on, with.planner, layer)};
                REQUIRE(a.size() == 2);
                REQUIRE(b.size() == 2);
                // The other may start elsewhere, by its short form, and still ends behind its seam as before.
                std::size_t same{0};
                for (const Route *route_a : a)
                    for (const Route *route_b : b)
                        same += path_points(*route_a).back() == path_points(*route_b).back();
                CHECK(same == 1);
                REQUIRE(arrived.count(int(layer)) == 1);
                CHECK(arrived.at(int(layer)).front().gap() < (route == "half_height" ? 0.9 : 1.3));
                CHECK_FALSE(arrived.at(int(layer)).front().retracted);
            }
        }
}

TEST_CASE("Routes join: with the contour painted the hole's wall takes the join", "[Routes][Join]")
{
    const auto off{painted(joined("half_height", "classic", false), framed(), {12., 0.}, {5., 0.4})};
    const auto on{painted(joined("half_height", "classic", true), framed(), {12., 0.}, {5., 0.4})};
    const auto arrived{arrivals(on->gcode)};
    const Planned planned{on->print};
    for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
        INFO("layer " << layer);
        REQUIRE(arrived.count(int(layer)) == 1);
        CHECK(arrived.at(int(layer)).front().gap() < 0.9);
    }
    const Report &report{only_report(planned.planner, on->print.objects().front())};
    CHECK(report.join_painted.layers == 0);
    CHECK(report.join_moved.layers == layers_of(*on) - 1);
    CHECK(walls_of_layers(on->gcode) != walls_of_layers(off->gcode));
}

TEST_CASE("Routes join: each of two parts of a layer ends at its own infill", "[Routes][Join]")
{
    const auto two = []() {
        TriangleMesh mesh{box(16., 16.)};
        TriangleMesh other{box(12., 20.)};
        other.translate(30.f, 0.f, 0.f);
        mesh.merge(other);
        return mesh;
    };
    const auto on{slice_mesh(config_with(joined("half_height", "classic", true)), two())};
    const auto arrived{arrivals(on->gcode)};
    for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
        INFO("layer " << layer);
        REQUIRE(arrived.count(int(layer)) == 1);
        REQUIRE(arrived.at(int(layer)).size() == 2);
        for (const Arrival &arrival : arrived.at(int(layer))) {
            CHECK(arrival.gap() < 0.9);
            CHECK_FALSE(arrival.retracted);
        }
    }
}

TEST_CASE("Routes join: a part which cannot join does not keep another from it", "[Routes][Join]")
{
    // A finned block, of which some lines follow the path, beside a plain block.
    const auto two = []() {
        TriangleMesh mesh{finned()};
        TriangleMesh other{prism({{0., 0.}, {16., 0.}, {16., 16.}, {0., 16.}}, 4.)};
        other.translate(30.f, 0.f, 0.f);
        mesh.merge(other);
        return mesh;
    };
    const Items items{{"fill_pattern", "rectilinear"}};
    const auto off{slice_mesh(config_with(joined("half_height", "classic", false, items)), two())};
    const auto on{slice_mesh(config_with(joined("half_height", "classic", true, items)), two())};
    const auto arrived{arrivals(on->gcode)};
    const Planned planned{on->print};
    const Report &report{only_report(planned.planner, on->print.objects().front())};
    CHECK(report.join_apart.layers == layers_of(*on) - 1);
    CHECK(report.join_moved.layers == layers_of(*on) - 1);
    for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
        INFO("layer " << layer);
        REQUIRE(arrived.count(int(layer)) == 1);
        // One of the two parts ends at its infill.
        CHECK(std::any_of(arrived.at(int(layer)).begin(), arrived.at(int(layer)).end(),
            [](const Arrival &arrival) { return arrival.gap() < 0.9; }));
    }
}

TEST_CASE("Routes join: each layer lays the same walls with and without the join", "[Routes][Join]")
{
    // Parts with lines after the paths, with a step limit, and with a ring of solid infill.
    const auto volumes = [](const std::string &gcode) {
        std::map<int, double> result;
        for (const GcodeLine &line : parse(gcode))
            if (is_wall(line))
                result[line.layer] += line.e;
        return result;
    };
    const Items items{{"fill_pattern", "rectilinear"}, {"continuous_route_max_step_move", "10"}};
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators)
            for (int part = 0; part < 4; ++part) {
                INFO(route << ", " << generator << ", part " << part);
                const auto mesh = [part]() {
                    return part == 0 ? finned() : part == 1 ? necked() : part == 2 ? widening(10., 14., 4.) : framed();
                };
                const auto off{slice_mesh(config_with(joined(route, generator, false, items)), mesh())};
                const auto on{slice_mesh(config_with(joined(route, generator, true, items)), mesh())};
                const auto without{volumes(off->gcode)}, with{volumes(on->gcode)};
                for (const auto &[layer, volume] : without) {
                    INFO("layer " << layer);
                    CHECK(with.at(layer) == Approx(volume).epsilon(0.005));
                }
            }
}

TEST_CASE("Routes join: what does not fit and infill which starts off the wall are counted", "[Routes][Join]")
{
    SECTION("a path which does not fit at the join") {
        // At the corners of a small triangle a link does not fit everywhere.
        const Items items{{"fill_pattern", "rectilinear"}, {"continuous_route_max_step_move", "3"}};
        const auto triangle = []() { return prism({{0., 0.}, {14., 0.}, {7., 12.}}, 2.); };
        const auto off{slice_mesh(config_with(joined("half_height", "classic", false, items)), triangle())};
        const auto on{slice_mesh(config_with(joined("half_height", "classic", true, items)), triangle())};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_unfit.layers > 0);
        // Such a layer is as without the join.
        const auto without{external_joints(off->gcode)}, with{external_joints(on->gcode)};
        std::size_t same{0};
        for (std::size_t layer = 1; layer < layers_of(*on); ++layer)
            same += with.at(int(layer)) == without.at(int(layer));
        CHECK(same >= report.join_unfit.layers);
    }
    SECTION("no infill beside the wall") {
        // Infill in the middle only, far from the wall.
        const Change middle{[](ModelObject &object) {
            const BoundingBoxf3 bounds{object.raw_mesh_bounding_box()};
            TriangleMesh mesh{make_cube(8., 8., bounds.size().z() + 2.)};
            mesh.translate(float(bounds.center().x() - 4.), float(bounds.center().y() - 4.), float(bounds.min.z() - 1.));
            ModelVolume *volume{object.add_volume(std::move(mesh), ModelVolumeType::PARAMETER_MODIFIER)};
            volume->config.set_deserialize_strict("fill_density", "30%");
        }};
        const Items items{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
        const auto on{processed(joined("half_height", "classic", true, items), box(30., 30.), middle)};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_far.layers > 0);
    }
}

TEST_CASE("Routes join: the join follows a fill with a fixed order", "[Routes][Join]")
{
    const Items items{{"top_solid_layers", "1"}, {"top_fill_pattern", "monotoniclines"}};
    const auto off{slice_mesh(config_with(joined("half_height", "classic", false, items)), box(20., 20.))};
    const auto on{slice_mesh(config_with(joined("half_height", "classic", true, items)), box(20., 20.))};
    const int top{int(layers_of(*on)) - 1};
    const auto arrived{arrivals(on->gcode)};
    REQUIRE(arrived.count(top) == 1);
    CHECK(arrived.at(top).front().gap() < 0.9);
    CHECK_FALSE(arrived.at(top).front().retracted);
    CHECK(fills_of(on->gcode, top)->moves == fills_of(off->gcode, top)->moves);
}

TEST_CASE("Routes join: a layer without infill starts near where the last layer ended", "[Routes][Join]")
{
    const bool arrival{GENERATE(false, true)};
    INFO((arrival ? "where the nozzle arrives" : "as the seam settings say"));
    const Items items{with_arrival({{"infill_every_layers", "2"}}, arrival)};
    const auto off{slice_mesh(config_with(joined("half_height", "classic", false, items)), cylinder_of())};
    const auto on{slice_mesh(config_with(joined("half_height", "classic", true, items)), cylinder_of())};
    const auto arrived{arrivals(on->gcode)};
    const auto ways{ways_in(on->gcode)}, unjoined{ways_in(off->gcode)};
    std::size_t without_infill{0}, with_infill{0};
    double saved{0.};
    // The last layer of the layers before the first one with a path ends where the export takes it.
    for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
        INFO("layer " << layer);
        if (arrived.count(int(layer)) == 0) {
            REQUIRE(ways.count(int(layer)) == 1);
            // Where its seam stays it starts as near as the short start of its path reaches.
            CHECK(ways.at(int(layer)) < (arrival ? 0.9 : 3.));
            saved += unjoined.at(int(layer)) - ways.at(int(layer));
            ++without_infill;
        } else {
            CHECK(arrived.at(int(layer)).front().gap() < 0.9);
            ++with_infill;
        }
    }
    CHECK(without_infill >= 3);
    CHECK(with_infill >= 3);
    // There was a way to shorten.
    CHECK(saved > 3. * without_infill);
}

TEST_CASE("Routes join: the setting of a height range holds in its layers only", "[Routes][Join]")
{
    const auto ranged{processed(joined("half_height", "classic", false), cylinder_of(10., 4.),
        [](ModelObject &object) {
            ModelConfig &range{object.layer_config_ranges[{1., 3.}]};
            range.set_deserialize_strict("layer_height", "0.2");
            range.set_deserialize_strict("continuous_route_join_at_infill", "1");
        })};
    ranged->gcode = Test::gcode(ranged->print);
    const auto off{slice_mesh(config_with(joined("half_height", "classic", false)), cylinder_of(10., 4.))};
    const auto walls{walls_of_layers(ranged->gcode)}, unmoved{walls_of_layers(off->gcode)};
    const auto arrived{arrivals(ranged->gcode)};
    std::size_t inside{0};
    const PrintObject &object{*ranged->print.objects().front()};
    for (std::size_t layer = 1; layer < object.layers().size(); ++layer) {
        INFO("layer " << layer);
        const double z{object.layers()[layer]->slice_z};
        if (z >= 1. && z < 3.) {
            CHECK(arrived.at(int(layer)).front().gap() < 0.9);
            ++inside;
        } else {
            CHECK(walls.at(int(layer)) == unmoved.at(int(layer)));
        }
    }
    CHECK(inside == 10);
}

// What the crossing order of a thin wall needs here: three lines of 0.45 mm and layers thin enough for them.
const Items crossing_order{
    {"layer_height", "0.15"}, {"first_layer_height", "0.2"}, {"continuous_route_thin_wall_order", "crossing"}};

// `items`, and those of the crossing order where it is asked for.
Items in_order(Items items, const bool crossing)
{
    if (crossing)
        items.insert(items.end(), crossing_order.begin(), crossing_order.end());
    return items;
}

TEST_CASE("Routes join: on a layer without infill no seam moves", "[Routes][Join][CrossingOrder]")
{
    struct Part
    {
        const char *name;
        TriangleMesh mesh;
        Items items;
        // A thin wall in the crossing order, which is of Half height, and of three lines, as Arachne lays them here.
        bool crossing{false};
    };
    const Items empty{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
    Items two_walls{empty};
    two_walls.emplace_back("perimeters", "3");
    const std::vector<Part> parts{
        {"infill every second layer", cylinder_of(10., 4.),
            {{"infill_every_layers", "2"}, {"fill_pattern", "rectilinear"}}},
        {"a thin wall", tube(15., 13.3, 4.), {}},
        {"a thin wall in the crossing order", tube(15., 13.71, 4.), crossing_order, true},
        {"two walls", tube(15., 9., 4.), two_walls},
        {"lines on their own", necked(), empty}};
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators)
            for (const Part &part : parts)
                for (const std::string seam : {"rear", "rotating"}) {
                    if (part.crossing && (route != "half_height" || generator != "arachne"))
                        continue;
                    INFO(route << ", " << generator << ", " << part.name << ", " << seam);
                    Items items{part.items};
                    items.insert(items.end(), {{"seam_position", seam}, {"seam_rotation_count", "8"},
                                                  {"seam_rotation_hole_offset", "opposite"}});
                    const auto off{slice_mesh(config_with(joined(route, generator, false, items)), part.mesh)};
                    const auto on{slice_mesh(config_with(joined(route, generator, true, items)), part.mesh)};
                    const auto without{external_places(off->gcode)}, with{external_places(on->gcode)};
                    const auto way_off{travels(off->gcode)}, way_on{travels(on->gcode)};
                    std::size_t bare{0};
                    double sum_off{0.}, sum_on{0.};
                    for (std::size_t layer = 1; layer < layers_of(*on); ++layer) {
                        INFO("layer " << layer);
                        sum_off += way_off.at(int(layer));
                        sum_on += way_on.at(int(layer));
                        if (prints_infill(*on, layer))
                            continue;
                        CHECK(with.at(int(layer)) == without.at(int(layer)));
                        ++bare;
                    }
                    CHECK(bare >= 3);
                    // The travel of the whole part: a layer without infill alone may be reached from further off, as
                    // the infill below it ends elsewhere.
                    CHECK(sum_on <= sum_off + 1.);
                    const Planned planned{on->print};
                    const Report &report{only_report(planned.planner, on->print.objects().front())};
                    CHECK(report.join_moved.layers <= layers_of(*on) - 1 - bare);
                    CHECK(report.join_unfit.layers == 0);
                    CHECK(report.join_apart.layers <= layers_of(*on) - 1 - bare);
                    CHECK(report.crossing_layers == (part.crossing ? report.routed_layers : 0));
                }
}

TEST_CASE("Routes join: a thin wall without infill has nothing to warn of the join", "[Routes][Join][CrossingOrder]")
{
    const bool crossing{GENERATE(false, true)};
    INFO((crossing ? "crossing" : "hole last"));
    const auto mesh = [crossing]() { return tube(15., crossing ? 13.71 : 13.3, 4.); };
    const auto items = [crossing](const bool join, Items more = {}) {
        return joined("half_height", crossing ? "arachne" : "classic", join, in_order(std::move(more), crossing));
    };
    // `in_new_order`: the wall is printed in the crossing order where that is asked for.
    const auto nothing_changes = [crossing](const Sliced &off, const Sliced &on, const bool in_new_order = true) {
        CHECK(body_of(on.gcode) == body_of(off.gcode));
        const Planned planned{on.print};
        const Report &report{only_report(planned.planner, on.print.objects().front())};
        CHECK(report.join_moved.layers == 0);
        CHECK(report.join_painted.layers == 0);
        CHECK(report.join_blocked.layers == 0);
        CHECK(report.join_beyond.layers == 0);
        CHECK(report.routed_layers > 0);
        CHECK(report.crossing_layers == (crossing && in_new_order ? report.routed_layers : 0));
    };
    SECTION("painted on the hole's side") {
        const auto in_front{[](const Vec2d &middle) {
            return middle.norm() < 14.4 && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) + M_PI / 2., 2. * M_PI)) < 0.2;
        }};
        const auto off{painted_where(items(false), mesh(), TriangleStateType::ENFORCER, in_front)};
        const auto on{painted_where(items(true), mesh(), TriangleStateType::ENFORCER, in_front)};
        nothing_changes(*off, *on);
    }
    SECTION("blocked on the hole's side but at the rear") {
        const auto blocked{[](const Vec2d &middle) {
            return middle.norm() < 14.4 && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) - M_PI / 2., 2. * M_PI)) > 1.2;
        }};
        const auto off{painted_where(items(false), mesh(), TriangleStateType::BLOCKER, blocked)};
        const auto on{painted_where(items(true), mesh(), TriangleStateType::BLOCKER, blocked)};
        // The joint of the crossing order reaches further behind the seam than the rear is free: the hole stays last.
        nothing_changes(*off, *on, false);
    }
    SECTION("the move limit") {
        const Items limited{{"continuous_route_max_seam_move", "4"}};
        const auto off{slice_mesh(config_with(items(false, limited)), mesh())};
        const auto on{slice_mesh(config_with(items(true, limited)), mesh())};
        nothing_changes(*off, *on);
    }
}

TEST_CASE("Routes join: where the nozzle arrives, a thin wall starts there", "[Routes][Join][CrossingOrder]")
{
    // In the crossing order, which is of Half height and of three lines, as Arachne lays them here, too.
    const bool crossing{GENERATE(false, true)};
    const auto mesh = [crossing]() { return tube(15., crossing ? 13.71 : 13.3, 4.); };
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators)
            for (const std::string seam : {"rear", "rotating"}) {
                if (crossing && (route != "half_height" || generator != "arachne"))
                    continue;
                INFO((crossing ? "crossing, " : "hole last, ") << route << ", " << generator << ", " << seam);
                const Items items{in_order({{"seam_position", seam}}, crossing)};
                const auto off{slice_mesh(config_with(joined(route, generator, false, items)), mesh())};
                const auto on{slice_mesh(config_with(joined(route, generator, true, with_arrival(items))), mesh())};
                const Planned without{off->print}, with{on->print};
                const auto way_off{ways_in(off->gcode)}, way_on{ways_in(on->gcode)};
                double saved{0.};
                for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
                    INFO("layer " << layer);
                    REQUIRE(paths_of_layer(*on, with.planner, layer).size() == 1);
                    CHECK(paths_of_layer(*on, with.planner, layer).front()->members.size() ==
                        paths_of_layer(*off, without.planner, layer).front()->members.size());
                    // From the last plastic of the layer below: its path ends off the face by 2.5 mm without any,
                    // and the next one starts where the nozzle is then, or less than JoinGain further off where the
                    // seam is left, as moving it would not have saved that much.
                    CHECK(way_on.at(int(layer)) < FaceEndRetreat + JoinGain + 0.4);
                    saved += way_off.at(int(layer)) - way_on.at(int(layer));
                }
                // There was a way to shorten.
                CHECK(saved > 3. * (layers_of(*on) - 2));
                const Report &report{only_report(with.planner, on->print.objects().front())};
                CHECK(report.join_moved.layers > 0);
                CHECK(report.join_arrived.layers == report.join_moved.layers);
                CHECK(report.join_arrived.mm > 0.);
                CHECK(report.join_apart.layers == 0);
                // The order of the wall stays the one asked for.
                CHECK(report.crossing_layers == (crossing ? report.routed_layers : 0));
            }
}

TEST_CASE("Routes join: where the nozzle arrives, a thin wall keeps a painted seam, blockers and the move limit",
    "[Routes][Join][CrossingOrder]")
{
    const bool crossing{GENERATE(false, true)};
    INFO((crossing ? "crossing" : "hole last"));
    const Vec2d centre{100., 100.};
    const auto mesh = [crossing]() { return tube(15., crossing ? 13.71 : 13.3, 4.); };
    const auto items = [crossing](const bool join, Items more = {}) {
        return joined("half_height", crossing ? "arachne" : "classic", join,
            with_arrival(in_order(std::move(more), crossing), join));
    };
    // The angle of a place round the tube.
    const auto angle = [&centre](const Vec2d &of) { return std::atan2(of.y() - centre.y(), of.x() - centre.x()); };
    SECTION("painted on the hole's side") {
        const auto in_front{[](const Vec2d &middle) {
            return middle.norm() < 14.4 && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) + M_PI / 2., 2. * M_PI)) < 0.2;
        }};
        const auto off{painted_where(items(false), mesh(), TriangleStateType::ENFORCER, in_front)};
        const auto on{painted_where(items(true), mesh(), TriangleStateType::ENFORCER, in_front)};
        CHECK(external_joints(on->gcode) == external_joints(off->gcode));
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_painted.layers > 0);
        CHECK(report.join_arrived.layers == 0);
    }
    SECTION("blocked on the hole's side but at the rear") {
        const auto blocked{[](const Vec2d &middle) {
            return middle.norm() < 14.4 && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) - M_PI / 2., 2. * M_PI)) > 1.2;
        }};
        const auto on{painted_where(items(true), mesh(), TriangleStateType::BLOCKER, blocked)};
        const auto off{painted_where(items(false), mesh(), TriangleStateType::BLOCKER, blocked)};
        const auto with{external_joints(on->gcode)}, without{external_joints(off->gcode)};
        for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
            INFO("layer " << layer);
            if (with.at(int(layer)) != without.at(int(layer)))
                for (const Vec2d &place : with.at(int(layer)))
                    CHECK(std::abs(std::remainder(angle(place) - M_PI / 2., 2. * M_PI)) < 1.2 + 0.6 / 15.);
        }
        const Planned planned{on->print};
        CHECK(only_report(planned.planner, on->print.objects().front()).join_blocked.layers > 0);
    }
    SECTION("the move limit") {
        const Items limited{{"continuous_route_max_seam_move", "4"}};
        const auto on{slice_mesh(config_with(items(true, limited)), mesh())};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_moved.mm <= 4.01);
        CHECK(report.join_beyond.layers > 0);
        CHECK(report.join_beyond.mm > 4.);
    }
}

TEST_CASE("Routes join: where the nozzle arrives, the crossing order keeps its joint off the paint",
    "[Routes][Join][CrossingOrder]")
{
    // A blocker on the hole's face, 40 degrees above the positive x axis: clear of the joint with the seam at the
    // rear, not of all others. The arrival goes round the tube from layer to layer, and some joints would cross it
    // with their far end only, past where the path of the order with the hole last ends.
    const auto spot{[](const Vec2d &middle) {
        return middle.norm() < 14.4 && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) - 2. * M_PI / 9., 2. * M_PI)) < 0.2;
    }};
    const Items items{with_arrival(in_order({{"seam_position", "rear"}}, true))};
    const auto on{painted_where(joined("half_height", "arachne", true, items), tube(15., 13.71, 4.),
        TriangleStateType::BLOCKER, spot)};
    const Planned planned{on->print};
    const Report &report{only_report(planned.planner, on->print.objects().front())};
    // No layer gives up the order for the join.
    CHECK(report.hole_last.empty());
    CHECK(report.crossing_layers == report.routed_layers);
    CHECK(report.join_blocked.layers > 0);
    CHECK(report.join_arrived.layers > 0);
    for (const auto &[layer, places] : external_joints(on->gcode)) {
        INFO("layer " << layer);
        for (const Vec2d &place : places)
            CHECK(std::abs(std::remainder(std::atan2(place.y() - 100., place.x() - 100.) - 2. * M_PI / 9., 2. * M_PI)) >
                0.2 - 0.6 / 15.);
    }
}

TEST_CASE("Routes join: where the nozzle arrives, a seam is moved only where the way through the island gets shorter",
    "[Routes][Join]")
{
    // No infill, lines on their own before and after the path.
    for (const std::string &generator : generators)
        for (const std::string seam : {"rotating", "aligned", "nearest"}) {
            INFO(generator << " " << seam);
            const Items items{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"},
                {"seam_position", seam}, {"seam_rotation_count", "8"}, {"seam_rotation_hole_offset", "opposite"}};
            const auto off{slice_mesh(config_with(joined("half_height", generator, false, items)), necked())};
            const auto on{slice_mesh(config_with(joined("half_height", generator, true, with_arrival(items))), necked())};
            const auto without{travels(off->gcode)}, with{travels(on->gcode)};
            double saved{0.};
            for (std::size_t layer = 2; layer < layers_of(*on); ++layer)
                saved += without.at(int(layer)) - with.at(int(layer));
            CHECK(saved > -1.);
            if (seam == "rotating")
                CHECK(saved > 0.);
        }
}

TEST_CASE("Routes join: where the nozzle arrives, the least travel saved decides whether a seam is moved",
    "[Routes][Join][Tuning]")
{
    const Items items{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
    const auto mesh = []() { return tube(15., 13.3, 4.); };
    const auto as_set{slice_mesh(config_with(joined("half_height", "classic", true, items)), mesh())};
    const auto before{external_places(as_set->gcode)};
    const auto moved = [&](const std::string &gain) {
        Items asked{with_arrival(items)};
        asked.emplace_back("continuous_route_join_min_gain", gain);
        const auto arrived{slice_mesh(config_with(joined("half_height", "classic", true, asked)), mesh())};
        const auto after{external_places(arrived->gcode)};
        std::size_t count{0};
        for (const auto &[layer, places] : before)
            count += after.at(layer) != places;
        return count;
    };
    CHECK(moved("0") >= 15);
    // No move on this tube saves 50 mm.
    CHECK(moved("50") == 0);
}

TEST_CASE("Routes join: where the nozzle arrives holds in the layers and objects which ask for it", "[Routes][Join]")
{
    const Items items{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
    const auto mesh = []() { return tube(15., 13.3, 4.); };
    const auto plain{slice_mesh(config_with(joined("half_height", "classic", true, items)), mesh())};
    const auto unmoved{walls_of_layers(plain->gcode)};
    const auto places{external_places(plain->gcode)};
    const auto asked = [&](const auto &change) {
        auto result{processed(joined("half_height", "classic", true, items), mesh(), change)};
        result->gcode = Test::gcode(result->print);
        return result;
    };
    SECTION("a height range") {
        const auto ranged{asked([](ModelObject &object) {
            ModelConfig &range{object.layer_config_ranges[{1., 3.}]};
            range.set_deserialize_strict("layer_height", "0.2");
            range.set_deserialize_strict("continuous_route_seam_without_infill", "nozzle_arrival");
        })};
        const auto walls{walls_of_layers(ranged->gcode)};
        const auto with{external_places(ranged->gcode)};
        const PrintObject &object{*ranged->print.objects().front()};
        std::size_t inside{0}, moved{0};
        for (std::size_t layer = 1; layer < object.layers().size(); ++layer) {
            INFO("layer " << layer);
            const double z{object.layers()[layer]->slice_z};
            if (z >= 1. && z < 3.) {
                ++inside;
                moved += with.at(int(layer)) != places.at(int(layer));
            } else {
                CHECK(walls.at(int(layer)) == unmoved.at(int(layer)));
            }
        }
        CHECK(inside == 10);
        CHECK(moved >= 8);
    }
    SECTION("an object") {
        const auto one{asked([](ModelObject &object) {
            object.config.set_deserialize_strict("continuous_route_seam_without_infill", "nozzle_arrival");
        })};
        const auto with{external_places(one->gcode)};
        std::size_t moved{0};
        for (std::size_t layer = 1; layer < layers_of(*one); ++layer)
            moved += with.at(int(layer)) != places.at(int(layer));
        CHECK(moved >= layers_of(*one) - 3);
    }
}

TEST_CASE("Routes join: without the join, where the nozzle arrives does nothing", "[Routes][Join]")
{
    const Items items{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
    for (const std::string &route : half_heights) {
        INFO(route);
        const auto off{slice_mesh(config_with(joined(route, "classic", false, items)), tube(15., 13.3, 4.))};
        const auto asked{slice_mesh(config_with(joined(route, "classic", false, with_arrival(items))), tube(15., 13.3, 4.))};
        CHECK(body_of(asked->gcode) == body_of(off->gcode));
    }
}

namespace {

// Each reason for which a warning says that the arrival is not known, with its count of layers.
using Told = std::map<std::string, std::size_t>;

Told unknown_arrivals(const Sliced &sliced)
{
    const Planned planned{sliced.print};
    const std::string before{"it is not known where the nozzle comes from, because "};
    Told result;
    for (const std::string &text : route_warnings(sliced.print, planned.planner)) {
        std::istringstream lines{text};
        for (std::string line; std::getline(lines, line);)
            if (const auto at{line.find(before)}; at != std::string::npos) {
                INFO(line);
                REQUIRE(line.rfind("On ", 0) == 0);
                result[line.substr(at + before.size())] += std::stoul(line.substr(3));
            }
    }
    return result;
}

const std::string above_the_first{
    "what is printed just before ends at no known place, as above the first layer of a part."};

} // namespace

TEST_CASE("Routes join: where the arrival is not known, a warning says on how many layers and why", "[Routes][Join]")
{
    // A thin wall, without infill on every layer.
    const auto mesh = []() { return tube(15., 13.3, 4.); };
    const auto asked = [](const Items &more = {}) {
        return with_arrival(joined("half_height", "classic", true, more));
    };
    const std::size_t above{19}; // the layers above the first one
    SECTION("one part: above its first layer only") {
        const auto one{processed(asked(), mesh())};
        REQUIRE(layers_of(*one) == above + 1);
        CHECK(unknown_arrivals(*one) == Told{{above_the_first, 1}});
    }
    SECTION("as the seam settings say: nothing to tell") {
        CHECK(unknown_arrivals(*processed(joined("half_height", "classic", true), mesh(), {}, 2)).empty());
    }
    SECTION("infill on every layer: nothing to tell") {
        CHECK(unknown_arrivals(*processed(asked(), box(20., 20.), {}, 2)).empty());
    }
    SECTION("two copies") {
        CHECK(unknown_arrivals(*processed(asked(), mesh(), {}, 2)) ==
            Told{{"several objects or copies are printed at once.", above}});
    }
    SECTION("two copies printed one after the other") {
        CHECK(unknown_arrivals(*processed(asked({{"complete_objects", "1"}}), mesh(), {}, 2)) ==
            Told{{above_the_first, 1}});
    }
    SECTION("a wipe tower") {
        const Items two{{"nozzle_diameter", "0.4,0.4"}, {"filament_diameter", "1.75,1.75"},
            {"extruder_offset", "0x0,0x0"}, {"temperature", "200,200"}, {"first_layer_temperature", "200,200"},
            {"wipe_tower", "1"}};
        CHECK(unknown_arrivals(*processed(asked(two), mesh())) ==
            Told{{"the print has several extruders or a wipe tower.", above}});
    }
    SECTION("a skirt") {
        CHECK(unknown_arrivals(*processed(asked({{"skirts", "1"}, {"skirt_height", "100"}}), mesh())) ==
            Told{{"a skirt or draft shield is printed first.", above}});
    }
    SECTION("support") {
        TriangleMesh part{mesh()};
        TriangleMesh aloft{box(5., 5., 1.)};
        aloft.translate(30.f, 0.f, 3.f);
        part.merge(aloft);
        const Told told{unknown_arrivals(*processed(asked({{"support_material", "1"}}), std::move(part)))};
        REQUIRE(told.count("support is printed first.") == 1);
        CHECK(told.at("support is printed first.") >= 5);
    }
    SECTION("a pause") {
        const auto paused{processed(asked(), mesh(), [](ModelObject &object) {
            object.get_model()->custom_gcode_per_print_z().gcodes.push_back({1., CustomGCode::PausePrint, 1, "", ""});
        })};
        CHECK(unknown_arrivals(*paused) == Told{{above_the_first, 1},
            {"a color change, a pause or other custom G-code comes first.", 1}});
    }
    SECTION("ironing") {
        // A block with a smaller one on it: the step is ironed, and the layer above it has no infill.
        TriangleMesh part{box(20., 20., 1.)};
        TriangleMesh upper{box(10., 10., 2.)};
        upper.translate(5.f, 5.f, 1.f);
        part.merge(upper);
        const Told told{unknown_arrivals(
            *processed(asked({{"ironing", "1"}, {"top_solid_layers", "3"}, {"fill_density", "0%"}}), std::move(part)))};
        REQUIRE(told.count("ironing is printed first.") == 1);
        CHECK(told.at("ironing is printed first.") == 1);
    }
    SECTION("several areas of walls on a layer") {
        // A modifier with fewer perimeters over one half up to 1 mm: two areas there, and the layer above them.
        const auto halved{processed(asked({{"fill_density", "0%"}}), box(20., 20.), [](ModelObject &object) {
            const BoundingBoxf3 bounds{object.raw_mesh_bounding_box()};
            TriangleMesh half{make_cube(11., 22., 2.)};
            half.translate(float(bounds.center().x()), float(bounds.min.y() - 1.), float(bounds.min.z() - 1.));
            object.add_volume(std::move(half), ModelVolumeType::PARAMETER_MODIFIER)
                ->config.set_deserialize_strict("perimeters", "2");
        })};
        CHECK(unknown_arrivals(*halved) == Told{{"the walls there are in several areas, as with a modifier or where "
                                                 "walls come very close.", 5}});
    }
}

TEST_CASE("Routes join: where the nozzle arrives, no painted seam is told where it would not have moved",
    "[Routes][Join]")
{
    const Items empty{{"fill_density", "0%"}};
    SECTION("the arrival is not known") {
        const auto in_front{[](const Vec2d &middle) {
            return middle.norm() < 14.4 && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) + M_PI / 2., 2. * M_PI)) < 0.2;
        }};
        const auto two{painted_where(with_arrival(joined("half_height", "classic", true)), tube(15., 13.3, 4.),
            TriangleStateType::ENFORCER, in_front, 2)};
        const Planned planned{two->print};
        CHECK(only_report(planned.planner, two->print.objects().front()).join_painted.layers == 0);
        CHECK(unknown_arrivals(*two) == Told{{"several objects or copies are printed at once.", 19}});
    }
    SECTION("the path starts where the nozzle is, by its short start") {
        const auto on{painted(with_arrival(joined("half_height", "classic", true, empty)), cylinder_of(), {0., -10.},
            {0.6, 0.4})};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_painted.layers == 0);
        CHECK(report.join_moved.layers == 0);
    }
}

TEST_CASE("Routes join: where the nozzle arrives, a lone wall keeps its seam where no travel is saved",
    "[Routes][Join]")
{
    // Three perimeters round a cylinder and nothing else: the short start of the path takes it to the nozzle.
    const Items empty{{"fill_density", "0%"}, {"seam_rotation_count", "8"}};
    const auto sliced = [&empty](const std::string &generator, const std::string &seam, const bool arrival) {
        Items items{empty};
        items.emplace_back("seam_position", seam);
        return slice_mesh(config_with(with_arrival(joined("half_height", generator, true, items), arrival)),
            cylinder_of());
    };
    for (const std::string &generator : generators)
        for (const std::string seam : {"rear", "aligned", "rotating", "nearest"}) {
            INFO(generator << ", " << seam);
            const auto off{sliced(generator, seam, false)}, on{sliced(generator, seam, true)};
            const auto ways{ways_in(off->gcode)};
            for (std::size_t layer = 2; layer < layers_of(*off); ++layer) {
                INFO("layer " << layer);
                REQUIRE(ways.at(int(layer)) < 0.5); // there is nothing to save
            }
            CHECK(walls_of_layers(on->gcode) == walls_of_layers(off->gcode));
            const Planned planned{on->print};
            const Report &report{only_report(planned.planner, on->print.objects().front())};
            CHECK(report.join_moved.layers == 0);
        }
    // With 'random' the nozzle is some way off on some layers: there the seam moves, and there only.
    for (const std::string &generator : generators) {
        INFO(generator << ", random");
        const auto on{sliced(generator, "random", true)};
        const auto ways{ways_in(on->gcode)};
        for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
            INFO("layer " << layer);
            CHECK(ways.at(int(layer)) < 0.9);
        }
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_arrived.layers > 0);
        CHECK(report.join_arrived.layers < layers_of(*on) - 2);
    }
}

TEST_CASE("Routes join: of several walls the first starts at the nozzle and the last ends at the infill",
    "[Routes][Join]")
{
    // A tube: the walls of its two sides, with infill between them.
    const auto mesh = []() { return tube(15., 9., 4.); };
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            if (route == "half_height_half_loops")
                continue; // it has no short start
            INFO(route << ", " << generator);
            const Items items{{"perimeters", "3"}, {"fill_pattern", "rectilinear"}};
            const auto off{slice_mesh(config_with(joined(route, generator, false, items)), mesh())};
            const auto on{slice_mesh(config_with(joined(route, generator, true, items)), mesh())};
            const Planned without{off->print}, with{on->print};
            const auto way_off{ways_in(off->gcode)}, way_on{ways_in(on->gcode)};
            const auto externals_off{external_joints(off->gcode)}, externals_on{external_joints(on->gcode)};
            double saved{0.};
            for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
                INFO("layer " << layer);
                REQUIRE(paths_of_layer(*on, with.planner, layer).size() == 2);
                for (std::size_t i = 0; i < 2; ++i)
                    CHECK(paths_of_layer(*on, with.planner, layer)[i]->members.size() ==
                        paths_of_layer(*off, without.planner, layer)[i]->members.size());
                // The infill of the layer below ends between the walls. A short form of a path cannot start all
                // round, so the nearer end of where it may is some way off on some layers.
                CHECK(way_on.at(int(layer)) < 7.);
                saved += way_off.at(int(layer)) - way_on.at(int(layer));
                // The seam of the first wall stays.
                CHECK(std::any_of(externals_on.at(int(layer)).begin(), externals_on.at(int(layer)).end(),
                    [&](const Vec2d &place) {
                        return std::any_of(externals_off.at(int(layer)).begin(), externals_off.at(int(layer)).end(),
                            [&](const Vec2d &other) { return (other - place).norm() < 0.1; });
                    }));
            }
            CHECK(saved > 3. * (layers_of(*on) - 2));
        }
}

TEST_CASE("Routes join: a path after lines on their own starts where they end", "[Routes][Join]")
{
    // A part whose neck has lines on their own, the lower halves of which are printed before the path.
    for (const std::string &generator : generators) {
        INFO(generator);
        // With the holes opposite those lines end away from where the path's own seam is.
        const Items items{{"fill_pattern", "rectilinear"}, {"seam_position", "rotating"}, {"seam_rotation_count", "8"},
            {"seam_rotation_hole_offset", "opposite"}};
        const auto off{slice_mesh(config_with(joined("half_height", generator, false, items)), necked())};
        const auto on{slice_mesh(config_with(joined("half_height", generator, true, items)), necked())};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        CHECK(report.join_short >= layers_of(*on) - 2);
        const auto without{travels(off->gcode)}, with{travels(on->gcode)};
        double saved{0.};
        for (std::size_t layer = 2; layer < layers_of(*on); ++layer)
            saved += without.at(int(layer)) - with.at(int(layer));
        CHECK(saved > 5. * (layers_of(*on) - 2));
    }
}

TEST_CASE("Routes join: the next part of a layer is started where the one before ended", "[Routes][Join]")
{
    const auto mesh = []() {
        TriangleMesh result{box(10., 10.)};
        TriangleMesh other{box(10., 10.)};
        other.translate(14.f, 0.f, 0.f);
        result.merge(other);
        return result;
    };
    const Items items{{"perimeters", "3"}, {"fill_pattern", "rectilinear"}};
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto on{slice_mesh(config_with(joined("half_height", generator, true, items)), mesh())};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        // Both parts of all layers above the second.
        CHECK(report.join_short >= 2 * (layers_of(*on) - 2) - 1);
    }
}

TEST_CASE("Routes join: the walls start where the last layer ended", "[Routes][Join]")
{
    // Infill which turns from layer to layer ends at many places round the wall.
    const bool arrival{GENERATE(false, true)};
    INFO((arrival ? "where the nozzle arrives" : "as the seam settings say"));
    for (const std::string &generator : generators)
        for (const std::string pattern : {"rectilinear", "grid"})
            for (const bool round : {false, true})
                for (const std::string every : {"1", "2"}) {
                    INFO(generator << ", " << pattern << ", " << (round ? "cylinder" : "box") << ", infill every "
                                   << every);
                    const Items items{
                        with_arrival({{"fill_pattern", pattern}, {"infill_every_layers", every}}, arrival)};
                    const auto on{slice_mesh(config_with(joined("half_height", generator, true, items)),
                        round ? cylinder_of() : box(20., 20.))};
                    const auto ways{ways_in(on->gcode)};
                    const auto arrived{arrivals(on->gcode)};
                    for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
                        INFO("layer " << layer);
                        REQUIRE(ways.count(int(layer)) == 1);
                        // The infill still starts where the walls end.
                        if (arrived.count(int(layer)) != 0) {
                            CHECK(ways.at(int(layer)) < 0.9);
                            CHECK(arrived.at(int(layer)).front().gap() < 0.9);
                        } else {
                            // Where the seam stays: as near as the short start of the path reaches.
                            CHECK(ways.at(int(layer)) < (arrival ? 0.9 : 5.));
                        }
                    }
                    const Planned planned{on->print};
                    const Report &report{only_report(planned.planner, on->print.objects().front())};
                    CHECK(report.join_short > 0);
                }
}

TEST_CASE("Routes join: the walls start near the nozzle also where the infill ends some way off",
    "[Routes][Join]")
{
    // A widening cone has a ring of solid infill between the wall and the sparse infill.
    for (const std::string &generator : generators) {
        INFO(generator);
        const Items items{{"fill_pattern", "rectilinear"}, {"bottom_solid_layers", "3"}};
        const auto on{slice_mesh(config_with(joined("half_height", generator, true, items)), widening(10., 14., 4.))};
        const auto ways{ways_in(on->gcode)};
        std::size_t far{0};
        for (std::size_t layer = 2; layer < layers_of(*on); ++layer) {
            INFO("layer " << layer);
            REQUIRE(ways.count(int(layer)) == 1);
            far += ways.at(int(layer)) >= 2.;
        }
        // Further off only where the nozzle arrives at a place of the innermost line at which no path can start.
        const Planned planned{on->print};
        CHECK(far <= only_report(planned.planner, on->print.objects().front()).join_clamped);
        CHECK(far <= 2);
    }
}

TEST_CASE("Routes join: without one known way from the layer below the walls start as planned", "[Routes][Join]")
{
    const auto short_starts = [](const Sliced &sliced) {
        const Planned planned{sliced.print};
        return only_report(planned.planner, sliced.print.objects().front()).join_short;
    };
    const Items turning{{"fill_pattern", "rectilinear"}};
    const auto with = [&turning](Items more, const std::string &route = "half_height") {
        Items items{turning};
        items.insert(items.end(), more.begin(), more.end());
        return config_with(joined(route, "classic", true, items));
    };
    SECTION("two perimeters") { CHECK(short_starts(*slice_mesh(with({{"perimeters", "2"}}), box(20., 20.))) == 0); }
    SECTION("half loops") {
        CHECK(short_starts(*slice_mesh(with({}, "half_height_half_loops"), box(20., 20.))) == 0);
    }
    SECTION("a skirt") {
        const auto sliced{slice_mesh(with({{"skirts", "1"}, {"skirt_height", "100"}}), box(20., 20.))};
        CHECK(short_starts(*sliced) == 0);
    }
    SECTION("two copies") {
        CHECK(short_starts(*processed(joined("half_height", "classic", true, turning), box(20., 20.), {}, 2)) == 0);
    }
    SECTION("two copies printed one after the other") {
        Items items{turning};
        items.emplace_back("complete_objects", "1");
        CHECK(short_starts(*processed(joined("half_height", "classic", true, items), box(8., 8.), {}, 2)) > 0);
    }
    SECTION("one") { CHECK(short_starts(*slice_mesh(with({}), box(20., 20.))) > 0); }
}

TEST_CASE("Routes join: one thread and many give the same G-code", "[Routes][Join]")
{
    const Items items{{"fill_pattern", "rectilinear"}, {"infill_every_layers", "2"}};
    const DynamicPrintConfig config{config_with(joined("half_height", "arachne", true, items))};
    const auto many{slice_mesh(config, cylinder_of(10., 4.))};
    const tbb::global_control one{tbb::global_control::max_allowed_parallelism, 1};
    const auto single{slice_mesh(config, cylinder_of(10., 4.))};
    CHECK(body_of(single->gcode) == body_of(many->gcode));
}


TEST_CASE("Routes join: a wall which has no path at all is not told as one which does not fit at the join",
    "[Routes][Join]")
{
    for (const std::string &route : half_heights) {
        INFO(route);
        // Too short round for the links, with or without the join.
        const auto on{processed(joined(route, "classic", true), cylinder_of(3.))};
        const Planned planned{on->print};
        const Report &report{only_report(planned.planner, on->print.objects().front())};
        REQUIRE(report.normal.count(Reason::NoRoom) == 1);
        CHECK(report.routed_layers == 0);
        CHECK(report.join_unfit.layers == 0);
    }
}

// The crossing order looks at the paint from a link before the outer seam to the end of its joint, some 25 mm behind
// it, on both faces; the seam stays where it is.
TEST_CASE("Routes crossing: a painted place behind the seam keeps the hole last", "[Routes][CrossingOrder]")
{
    const double outer{11.29}, hole{10.};
    const auto mesh = [&]() { return tube(outer, hole, 2.); };
    const auto items = [](const bool crossing) {
        return joined("half_height", "arachne", false, {{"layer_height", "0.15"}, {"first_layer_height", "0.2"},
            {"seam_position", "rear"}, {"continuous_route_thin_wall_order", crossing ? "crossing" : "hole_last"}});
    };
    // A blocker on one face, `behind` mm of the outer face behind the rear seam, in print direction: anticlockwise.
    const auto blocked = [&](const bool on_hole, const double behind) {
        return [on_hole, behind, outer, hole](const Vec2d &middle) {
            const double angle{std::atan2(middle.y(), middle.x())};
            return (middle.norm() < (outer + hole) / 2.) == on_hole &&
                std::abs(std::remainder(angle - M_PI / 2. - behind / outer, 2. * M_PI)) < 0.1;
        };
    };
    for (const bool on_hole : {false, true}) {
        INFO((on_hole ? "on the hole's face" : "on the outer face"));
        const auto near_{painted_where(items(true), mesh(), TriangleStateType::BLOCKER, blocked(on_hole, 15.))};
        const auto last{painted_where(items(false), mesh(), TriangleStateType::BLOCKER, blocked(on_hole, 15.))};
        CHECK(body_of(near_->gcode) == body_of(last->gcode));
        const Planned planned{near_->print};
        const Report &report{only_report(planned.planner, near_->print.objects().front())};
        CHECK(report.crossing_layers == 0);
        REQUIRE(report.hole_last.count(CrossingUnfit::Blocked) == 1);
        CHECK(report.hole_last.at(CrossingUnfit::Blocked).layers == report.routed_layers);

        const auto far_{painted_where(items(true), mesh(), TriangleStateType::BLOCKER, blocked(on_hole, 40.))};
        const Planned there{far_->print};
        const Report &clear{only_report(there.planner, far_->print.objects().front())};
        CHECK(clear.hole_last.empty());
        CHECK(clear.crossing_layers == clear.routed_layers);
    }
}

// The joint ends x1 mm of the internal behind the seam. That is further on the outer line, which is longer on a round
// wall: paint which touches only that last piece is seen, paint behind the joint is not.
TEST_CASE("Routes crossing: paint on the last mm of the joint keeps the hole last", "[Routes][CrossingOrder]")
{
    // A small hole, where the two lengths differ most.
    const double outer{6.79}, hole{5.5};
    const auto mesh = [&]() { return tube(outer, hole, 2., 720); };
    const Items items{joined("half_height", "arachne", false, {{"layer_height", "0.15"}, {"first_layer_height", "0.2"},
        {"continuous_route_thin_wall_order", "crossing"}})};

    // The three lines of the wall as sliced, the hole's first: their length and what they are.
    const auto plain{slice_mesh(config_with(items), mesh())};
    std::vector<std::pair<double, ExtrusionAttributes>> lines;
    for (const LayerRegion *region : plain->print.objects().front()->layers().back()->regions())
        for (const ExtrusionEntity *entity : region->perimeters().flatten().entities)
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)})
                lines.emplace_back(unscaled<double>(loop->length()), loop->paths.front().attributes());
    REQUIRE(lines.size() == 3);
    std::sort(lines.begin(), lines.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
    const auto spacing = [&lines](const std::size_t line) {
        return double(Flow::rounded_rectangle_extrusion_spacing(lines[line].second.width, lines[line].second.height));
    };
    const std::optional<CrossingSpan> span{crossing_span(
        {lines[2].second.mm3_per_mm, lines[1].second.mm3_per_mm, lines[0].second.mm3_per_mm, spacing(2), spacing(1),
            spacing(0), lines[2].second.width, 0.15, 1.},
        Shape{5., 3.75, 3., 0., 12.}, 0.15)};
    REQUIRE(span.has_value());
    // The end of the joint, mm of the outer line behind the seam.
    const double end{span->x1 * lines[2].first / lines[1].first};
    REQUIRE(end - span->x1 > 1.5);

    // A blocker on the outer face from `from` to `to` mm of the outer line behind the rear seam, anticlockwise.
    const double radius{lines[2].first / (2. * M_PI)};
    const auto blocked = [&](const double from, const double to) {
        return [from, to, radius, outer, hole](const Vec2d &middle) {
            const double behind{std::atan2(middle.y(), middle.x()) - M_PI / 2.};
            return middle.norm() > (outer + hole) / 2. &&
                std::abs(std::remainder(behind - (from + to) / 2. / radius, 2. * M_PI)) < (to - from) / 2. / radius;
        };
    };
    const auto on_end{painted_where(items, mesh(), TriangleStateType::BLOCKER, blocked(end - 1., end))};
    const Planned planned{on_end->print};
    const Report &report{only_report(planned.planner, on_end->print.objects().front())};
    CHECK(report.crossing_layers == 0);
    REQUIRE(report.hole_last.count(CrossingUnfit::Blocked) == 1);
    CHECK(report.hole_last.at(CrossingUnfit::Blocked).layers == report.routed_layers);

    const auto behind_end{painted_where(items, mesh(), TriangleStateType::BLOCKER, blocked(end + 0.6, end + 1.6))};
    const Planned there{behind_end->print};
    const Report &free{only_report(there.planner, behind_end->print.objects().front())};
    CHECK(free.hole_last.empty());
    CHECK(free.crossing_layers == free.routed_layers);
}

TEST_CASE("Routes crossing: painted seams stay, and a hole seam elsewhere is counted", "[Routes][CrossingOrder]")
{
    const double outer{11.29}, hole{10.};
    const auto items{joined("half_height", "arachne", false, {{"layer_height", "0.15"}, {"first_layer_height", "0.2"},
        {"seam_position", "rear"}, {"continuous_route_thin_wall_order", "crossing"}})};
    const auto at = [&](const bool on_hole, const double angle) {
        return [on_hole, angle, outer, hole](const Vec2d &middle) {
            return (middle.norm() < (outer + hole) / 2.) == on_hole &&
                std::abs(std::remainder(std::atan2(middle.y(), middle.x()) - angle, 2. * M_PI)) < 0.1;
        };
    };
    SECTION("on the outer face") {
        const auto sliced{painted_where(items, tube(outer, hole, 2.), TriangleStateType::ENFORCER, at(false, M_PI))};
        const Planned planned{sliced->print};
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        CHECK(report.crossing_layers == report.routed_layers);
        // The outer line's joints are at the painted place, the leftmost.
        const auto joints{external_joints(sliced->gcode)};
        const Vec2d centre{100., 100.};
        REQUIRE(joints.size() > 5);
        for (const auto &[layer, places] : joints)
            for (const Vec2d &place : places)
                // The hole's line is an external perimeter too.
                if (layer > 0 && (place - centre).norm() > (outer + hole) / 2.) {
                    INFO("layer " << layer);
                    const Vec2d way{place - centre};
                    CHECK(std::abs(std::remainder(std::atan2(way.y(), way.x()) - M_PI, 2. * M_PI)) < 9. / outer);
                }
    }
    SECTION("on the hole's face, away from the outer seam") {
        const auto sliced{painted_where(items, tube(outer, hole, 2.), TriangleStateType::ENFORCER, at(true, -M_PI / 2.))};
        const Planned planned{sliced->print};
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        CHECK(report.crossing_layers == report.routed_layers);
        CHECK(report.crossing_hole_join.layers == report.routed_layers);
        CHECK(report.crossing_hole_join.mm > 25.);
        CHECK(report.crossing_hole_join.mm < 27.);
        CHECK(report.hole_join_layers == 0);
    }
}

TEST_CASE("Routes join: how far off a start of the infill is beside the wall is a value", "[Routes][Join][Tuning]")
{
    // The seam of the setting is at 5 mm. A start 0.1 mm inside the innermost line asks for 6 mm of move, one 1.5 mm
    // inside for 1 mm.
    const Point near{scaled_at(10. - 2. * Spacing - 0.1, (5. + 6. + Behind) / 10.)};
    const Point far{scaled_at(10. - 2. * Spacing - 1.5, (5. + 1. + Behind) / 10.)};
    const auto chosen = [&](const double reach) {
        JoinWall wall{contour_wall(5.)};
        wall.reach = reach;
        const JoinChoice choice{choose_join({wall}, {near, far}, AnyMove)};
        REQUIRE(choice.joins.size() == 2);
        return choice.joins.front();
    };
    CHECK(chosen(JoinReach).start == std::optional<std::size_t>{0});
    CHECK(chosen(0.5).start == std::optional<std::size_t>{0});
    CHECK(chosen(0.5).beside);
    // Both are beside the wall now: the smaller move.
    CHECK(chosen(5.).start == std::optional<std::size_t>{1});
    CHECK(chosen(5.).beside);
}

// 'Hole walls': the walls of a hole are printed when the infill arrives there.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;
namespace HoleWalls = Slic3r::GCode::HoleWalls;
namespace Order = Slic3r::GCode::ExtrusionOrder;

namespace {

const std::vector<std::string> generators{"classic", "arachne"};

struct Hole
{
    Vec2d centre;
    double radius;
};

// A rectangle from (0, 0) with round holes, from z 0 to `height`.
TriangleMesh plate(const double x, const double y, const std::vector<Hole> &holes, const double height = 2.,
    const int sides = 96)
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{0., 0.}, {x, 0.}, {x, y}, {0., y}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    for (const Hole &hole : holes) {
        Polygon of;
        for (int i = 0; i < sides; ++i) {
            const double angle{-2. * M_PI * i / sides};
            of.points.emplace_back(Point::new_scale(hole.centre.x() + hole.radius * std::cos(angle),
                hole.centre.y() + hole.radius * std::sin(angle)));
        }
        shape.holes.push_back(of);
    }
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
    for (const Polygon &of : shape.holes)
        its_merge(its, wall_strip(of, 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A square of 30 mm with one hole of radius 4 mm a little off its middle.
TriangleMesh holed() { return plate(30., 30., {{{13., 16.}, 4.}}); }

// Three perimeters and sparse infill, no route.
Items infilled(const std::string &generator, const std::string &pattern = "grid", const Items &more = {})
{
    Items items{{"perimeter_generator", generator}, {"continuous_route", "off"}, {"fill_density", "10%"},
        {"fill_pattern", pattern}, {"solid_infill_below_area", "0"}, {"infill_extrusion_width", "0.45"},
        {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

std::unique_ptr<Sliced> processed(const Items &items, TriangleMesh mesh)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    sliced->print.process();
    return sliced;
}

struct Island
{
    const Layer *layer;
    const LayerIsland *island;
    const ExtrusionEntityCollection *perimeters;
};

// The only island of a layer and its only collection of perimeters.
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

std::vector<Linef> centre_lines(const HoleWalls::WallSet &set)
{
    std::vector<Linef> result;
    for (const ExtrusionEntity *line : set.lines)
        for (const ExtrusionPath *path : paths_of(*line))
            for (std::size_t i = 1; i < path->polyline.points.size(); ++i)
                result.emplace_back(unscaled(path->polyline.points[i - 1]), unscaled(path->polyline.points[i]));
    return result;
}

double distance_to(const std::vector<Linef> &lines, const Vec2d &point)
{
    double result{std::numeric_limits<double>::max()};
    for (const Linef &line : lines) {
        const Vec2d along{line.b - line.a};
        const double t{along.squaredNorm() > 0. ?
            std::clamp((point - line.a).dot(along) / along.squaredNorm(), 0., 1.) : 0.};
        result = std::min(result, (point - line.a - t * along).norm());
    }
    return result;
}

// The points of a fill as it is printed, mm.
std::vector<Vec2d> printed_points(const Order::FillLine &fill)
{
    std::vector<Vec2d> result;
    for (const ExtrusionPath *path : paths_of(*fill.entity))
        for (const Point &point : path->polyline.points)
            result.emplace_back(unscaled(point));
    if (fill.flipped)
        std::reverse(result.begin(), result.end());
    return result;
}

// The least distance to `walls` of the first `length` mm of a fill (all of it: infinity).
double nearest_until(const Order::FillLine &fill, const std::vector<Linef> &walls,
    const double length = std::numeric_limits<double>::infinity())
{
    const std::vector<Vec2d> points{printed_points(fill)};
    double result{std::numeric_limits<double>::max()}, way{0.};
    for (std::size_t i = 1; i < points.size() && way <= length; ++i) {
        const double step{(points[i] - points[i - 1]).norm()};
        const double of{std::min(step, length - way)};
        const int samples{std::max(1, int(std::ceil(of / 0.02)))};
        for (int k = 0; k <= samples; ++k)
            result = std::min(result,
                distance_to(walls, points[i - 1] + (points[i] - points[i - 1]) * (step > 0. ? of * k / samples / step : 0.)));
        way += step;
    }
    return result;
}

} // namespace

TEST_CASE("Hole walls: the stop is where the infill first comes within reach of the hole", "[HoleWalls]")
{
    const double reach{0.45};
    for (const std::string &generator : generators)
        for (const std::string pattern : {"grid", "rectilinear", "gyroid", "honeycomb", "cubic", "stars",
                 "hilbertcurve", "concentric"}) {
            CAPTURE(generator, pattern);
            const auto sliced{processed(infilled(generator, pattern), holed())};
            std::size_t cuts{0}, stops{0};
            const std::size_t layers{sliced->print.objects().front()->layers().size()};
            for (std::size_t index = 1; index < layers; ++index) {
                CAPTURE(index);
                const Island of{island_of(sliced->print, index)};
                const std::vector<HoleWalls::WallSet> sets{HoleWalls::hole_sets(*of.perimeters, 0.62)};
                REQUIRE(sets.size() == 1);
                REQUIRE(sets.front().lines.size() == 3);
                const std::vector<Linef> walls{centre_lines(sets.front())};
                const std::vector<Order::FillLine> fills{
                    Order::printed_fills(*of.layer, *of.island, Point::new_scale(0., 0.))};
                REQUIRE(!fills.empty());
                const HoleWalls::Arrival arrival{HoleWalls::arrival_at(fills, sets.front(), reach)};
                REQUIRE(arrival.stop);
                ++stops;
                const HoleWalls::Stop &stop{*arrival.stop};
                REQUIRE(stop.line < fills.size());
                CHECK(arrival.role == ExtrusionRole::InternalInfill);
                for (std::size_t i = 0; i < stop.line; ++i)
                    CHECK(nearest_until(fills[i], walls) > reach - 0.01);
                if (stop.at > 0.) {
                    // All before it is further away, and it is at the reach of the innermost line.
                    ++cuts;
                    CHECK(stop.at >= HoleWalls::StartSnap);
                    CHECK(nearest_until(fills[stop.line], walls, stop.at) > reach - 0.01);
                    CHECK(distance_to(walls, unscaled(stop.point)) == Approx(reach).margin(0.01));
                } else {
                    // It is within reach at its start; a path further on would be cut there.
                    const bool whole{dynamic_cast<const ExtrusionPath *>(fills[stop.line].entity) == nullptr ||
                        fills[stop.line].entity->role() == ExtrusionRole::GapFill};
                    CHECK(nearest_until(fills[stop.line], walls, whole ?
                        std::numeric_limits<double>::infinity() : HoleWalls::StartSnap) <= reach + 0.01);
                }
            }
            CHECK(stops > 0);
            // Concentric rings take the set before them. Honeycomb and stars start their lines beside the walls.
            if (pattern != "concentric" && pattern != "honeycomb" && pattern != "stars")
                CHECK(cuts > 0);
        }
}

TEST_CASE("Hole walls: no stop where no infill comes near the hole", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto sliced{processed(
            infilled(generator, "lightning", {{"top_solid_layers", "3"}}), plate(40., 40., {{{9., 9.}, 3.}}, 6.))};
        std::size_t filled{0};
        for (std::size_t index = 1; index < sliced->print.objects().front()->layers().size(); ++index) {
            CAPTURE(index);
            const Island of{island_of(sliced->print, index)};
            const std::vector<HoleWalls::WallSet> sets{HoleWalls::hole_sets(*of.perimeters, 0.62)};
            REQUIRE(sets.size() == 1);
            const std::vector<Order::FillLine> fills{
                Order::printed_fills(*of.layer, *of.island, Point::new_scale(0., 0.))};
            const std::vector<Linef> walls{centre_lines(sets.front())};
            double nearest{std::numeric_limits<double>::infinity()};
            for (const Order::FillLine &fill : fills)
                nearest = std::min(nearest, nearest_until(fill, walls));
            const HoleWalls::Arrival arrival{HoleWalls::arrival_at(fills, sets.front(), 0.45)};
            if (nearest <= 0.44)
                CHECK(arrival.stop);
            if (nearest > 0.46)
                CHECK_FALSE(arrival.stop);
            filled += !fills.empty();
        }
        CHECK(filled > 0);
        // Infill which stays away from the hole brings no stop.
        const Island of{island_of(sliced->print, 3)};
        const std::vector<HoleWalls::WallSet> sets{HoleWalls::hole_sets(*of.perimeters, 0.62)};
        REQUIRE(sets.size() == 1);
        ExtrusionPath far{ExtrusionAttributes{ExtrusionRole::InternalInfill, ExtrusionFlow{0.1, 0.45f, 0.2f}}};
        far.polyline = Polyline{Point::new_scale(20., 20.), Point::new_scale(35., 35.)};
        const HoleWalls::Arrival arrival{HoleWalls::arrival_at(
            {{&far, false, nullptr, far.first_point(), far.last_point()}}, sets.front(), 0.45)};
        CHECK_FALSE(arrival.stop);
    }
}

TEST_CASE("Hole walls: a line which grazes the hole stops where it enters the reach", "[HoleWalls]")
{
    const auto sliced{processed(infilled("classic"), holed())};
    const Island of{island_of(sliced->print, 3)};
    const std::vector<HoleWalls::WallSet> sets{HoleWalls::hole_sets(*of.perimeters, 0.62)};
    REQUIRE(sets.size() == 1);
    const std::vector<Linef> walls{centre_lines(sets.front())};
    // The top of the innermost line, the furthest from the hole's middle.
    double top{-std::numeric_limits<double>::max()};
    for (const Linef &line : walls)
        top = std::max(top, line.a.y());
    ExtrusionPath path{ExtrusionAttributes{ExtrusionRole::InternalInfill, ExtrusionFlow{0.1, 0.45f, 0.2f}}};
    const Point centre{sets.front().lines.front()->first_point()};
    const double x{unscaled(centre).x()};
    path.polyline = Polyline{Point::new_scale(x - 12., top + 0.3), Point::new_scale(x + 12., top + 0.3)};
    for (const bool flipped : {false, true}) {
        CAPTURE(flipped);
        const std::vector<Order::FillLine> fills{{&path, flipped, nullptr,
            flipped ? path.last_point() : path.first_point(), flipped ? path.first_point() : path.last_point()}};
        const HoleWalls::Arrival arrival{HoleWalls::arrival_at(fills, sets.front(), 0.45)};
        REQUIRE(arrival.stop);
        CHECK(arrival.stop->line == 0);
        CHECK(arrival.stop->at > 1.);
        CHECK(distance_to(walls, unscaled(arrival.stop->point)) == Approx(0.45).margin(0.005));
        CHECK(nearest_until(fills.front(), walls, arrival.stop->at) > 0.445);
        CHECK(unscaled((arrival.stop->point - (flipped ? path.last_point() : path.first_point())).cast<double>().norm()) ==
            Approx(arrival.stop->at).margin(0.001));
    }
}

TEST_CASE("Hole walls: which walls are a hole set", "[HoleWalls]")
{
    const auto sets_of = [](const std::string &generator, TriangleMesh mesh) {
        const auto sliced{processed(infilled(generator), std::move(mesh))};
        const Island of{island_of(sliced->print, 3)};
        std::vector<std::size_t> sizes;
        for (const HoleWalls::WallSet &set : HoleWalls::hole_sets(*of.perimeters, 0.62))
            sizes.push_back(set.lines.size());
        return sizes;
    };
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        // One hole, two apart from each other.
        CHECK(sets_of(generator, holed()) == std::vector<std::size_t>{3});
        CHECK(sets_of(generator, plate(30., 20., {{{8., 10.}, 3.}, {{21., 10.}, 3.}})) ==
            std::vector<std::size_t>{3, 3});
        // A hole 0.5 mm from the edge: its walls meet the contour's.
        CHECK(sets_of(generator, plate(30., 20., {{{3.5, 10.}, 3.}})).empty());
        // Two holes whose walls meet: one set.
        const std::vector<std::size_t> shared{sets_of(generator, plate(30., 20., {{{10., 10.}, 3.}, {{18., 10.}, 3.}}))};
        REQUIRE(shared.size() == 1);
        CHECK(shared.front() >= 4);
        // A thin ring: both sides show.
        CHECK(sets_of(generator, plate(14., 14., {{{7., 7.}, 6.2}})).empty());
    }
}

TEST_CASE("Hole walls: a path is cut into two which print as it did", "[HoleWalls]")
{
    ExtrusionPath path{ExtrusionAttributes{ExtrusionRole::InternalInfill, ExtrusionFlow{0.12, 0.45f, 0.3f}}};
    path.polyline = Polyline{Point::new_scale(0., 0.), Point::new_scale(3., 0.), Point::new_scale(3., 4.),
        Point::new_scale(8., 4.)};
    for (const bool flipped : {false, true})
        for (const double at : {0.7, 3., 4.5, 11.3}) {
            CAPTURE(flipped, at);
            const auto [first, second]{HoleWalls::cut(path, flipped, at)};
            CHECK(unscaled(first.length()) == Approx(at).margin(1e-5));
            CHECK(unscaled(first.length() + second.length()) == Approx(12.).margin(1e-5));
            CHECK(first.first_point() == (flipped ? path.last_point() : path.first_point()));
            CHECK(first.last_point() == second.first_point());
            CHECK(second.last_point() == (flipped ? path.first_point() : path.last_point()));
            for (const ExtrusionPath *part : {&first, &second}) {
                CHECK(part->role() == path.role());
                CHECK(part->width() == path.width());
                CHECK(part->height() == path.height());
                CHECK(part->mm3_per_mm() == path.mm3_per_mm());
                CHECK(part->polyline.size() >= 2);
            }
        }
}

TEST_CASE("Hole walls: the printed fills are in the order of the G-code", "[HoleWalls]")
{
    for (const std::string pattern : {"grid", "gyroid", "concentric", "monotonic"}) {
        CAPTURE(pattern);
        const Items items{infilled("arachne", pattern == "monotonic" ? "grid" : pattern,
            pattern == "monotonic" ? Items{{"fill_density", "100%"}, {"fill_pattern", "monotonic"}} : Items{})};
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_with(items);
        Test::init_print({holed()}, sliced->print, sliced->model, sliced->config);
        sliced->gcode = Test::gcode(sliced->print);
        const Vec2d shift{unscaled(sliced->print.objects().front()->instances().front().shift)};
        const std::vector<GcodeLine> lines{parse(sliced->gcode)};
        for (const std::size_t index : {std::size_t{2}, std::size_t{5}}) {
            CAPTURE(index);
            const Island of{island_of(sliced->print, index)};
            // The points of the infill of the layer, in the order printed, and where the nozzle is before it.
            std::vector<Vec2d> points;
            Vec2d before{0., 0.}, from{0., 0.};
            for (const GcodeLine &line : lines) {
                if (line.layer == int(index) && line.kind == MoveKind::Extrusion && line.type == "Internal infill" ||
                    line.layer == int(index) && line.kind == MoveKind::Extrusion && line.type == "Solid infill") {
                    if (points.empty())
                        before = from;
                    if (points.empty() || (points.back() - from).norm() > 0.002)
                        points.push_back(from);
                    points.emplace_back(line.x, line.y);
                }
                if (line.kind == MoveKind::Extrusion || line.kind == MoveKind::Travel)
                    from = {line.x, line.y};
            }
            REQUIRE(!points.empty());
            // The nozzle's place after the walls: before the travel to the infill.
            Vec2d wall_end{0., 0.};
            for (const GcodeLine &line : lines)
                if (line.layer == int(index) && is_wall(line))
                    wall_end = {line.x, line.y};
            const std::vector<Order::FillLine> fills{Order::printed_fills(
                *of.layer, *of.island, Point::new_scale(wall_end.x() - shift.x(), wall_end.y() - shift.y()))};
            // Each line starts and ends in the G-code after the lines before it, the way it is printed.
            std::size_t next{0}, found{0};
            const auto follows = [&points, &next](const Vec2d &point) {
                while (next < points.size() && (points[next] - point).norm() > 0.01)
                    ++next;
                return next < points.size();
            };
            for (const Order::FillLine &fill : fills) {
                const std::vector<Vec2d> of_fill{printed_points(fill)};
                if (of_fill.size() < 2 || fill.entity->role() == ExtrusionRole::GapFill ||
                    dynamic_cast<const ExtrusionLoop *>(fill.entity) != nullptr)
                    continue;
                CHECK((unscaled(fill.from) + shift - (of_fill.front() + shift)).norm() < 0.01);
                CHECK(follows(of_fill.front() + shift));
                CHECK(follows(of_fill.back() + shift));
                ++found;
            }
            if (pattern != "concentric")
                CHECK(found > 0);
        }
    }
}

// ---- Walls in the middle of the infill ----

namespace {

struct Hook
{
    explicit Hook(decltype(HoleWalls::stop_for_test) of) { HoleWalls::stop_for_test = std::move(of); }
    ~Hook() { HoleWalls::stop_for_test = nullptr; }
};

std::optional<HoleWalls::Stop> at_arrival(const std::vector<Order::FillLine> &fills, const HoleWalls::WallSet &set)
{
    return HoleWalls::arrival_at(fills, set, 0.45).stop;
}

// A square with one hole whose walls are not slowed as small perimeters.
TriangleMesh wide_holed() { return plate(30., 30., {{{15., 14.}, 7.}}); }

// Every role with its own speed, acceleration and temperature, and a retraction which a hop does not reach.
Items telling(const std::string &generator, const Items &more = {})
{
    Items items{infilled(generator, "grid", {{"infill_speed", "60"}, {"infill_acceleration", "900"},
        {"infill_temperature_offset", "7"}, {"retract_length", "1"}, {"retract_before_travel", "1.5"}})};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

std::string gcode_of(const Items &items, TriangleMesh mesh, const unsigned copies = 1)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config, false, copies);
    return Test::gcode(sliced->print);
}

// Walls printed between two pieces of infill of one layer.
struct Visit
{
    int layer;
    std::size_t first, last; // line numbers: the last infill extrusion before, the first after
    Vec2d paused, resumed;
    std::size_t retractions{0};
    std::map<std::string, double> filament; // of the walls, by type
};

bool is_infill(const GcodeLine &line)
{
    return line.kind == MoveKind::Extrusion && line.type == "Internal infill";
}

std::vector<Visit> visits_in(const std::vector<GcodeLine> &lines)
{
    std::vector<Visit> result;
    std::optional<std::size_t> infill, wall;
    for (std::size_t i = 1; i < lines.size(); ++i) {
        // A new layer, or the next copy (with gcode_label_objects).
        if (lines[i].layer != lines[i - 1].layer || lines[i].text.rfind("; stop printing object", 0) == 0) {
            infill.reset();
            wall.reset();
        }
        if (is_wall(lines[i]) && infill)
            wall = i;
        if (!is_infill(lines[i]))
            continue;
        if (infill && wall) {
            Visit visit{lines[i].layer, *infill, i, {lines[*infill].x, lines[*infill].y},
                {lines[i - 1].x, lines[i - 1].y}};
            for (std::size_t k = *infill + 1; k < i; ++k) {
                visit.retractions += lines[k].kind == MoveKind::Retraction;
                if (is_wall(lines[k]))
                    visit.filament[lines[k].type] += lines[k].e;
            }
            result.push_back(std::move(visit));
        }
        infill = i;
        wall.reset();
    }
    return result;
}

// Filament by layer of the walls and of the infill, mm.
std::map<std::pair<int, bool>, double> filament_of(const std::vector<GcodeLine> &lines)
{
    std::map<std::pair<int, bool>, double> result;
    for (const GcodeLine &line : lines)
        if (line.kind == MoveKind::Extrusion)
            result[{line.layer, is_wall(line)}] += line.e;
    return result;
}

void check_same_filament(const std::string &gcode, const std::string &reference)
{
    const auto of{filament_of(parse(gcode))}, expected{filament_of(parse(reference))};
    REQUIRE(of.size() == expected.size());
    for (const auto &[at, filament] : expected) {
        CAPTURE(at.first, at.second);
        REQUIRE(of.count(at) == 1);
        CHECK(of.at(at) == Approx(filament).epsilon(0.001));
    }
}

// G2 and G3 as straight moves: parse() knows only those, and a test of retractions needs no more.
std::string straightened(std::string gcode)
{
    for (const std::string arc : {"\nG2 ", "\nG3 "})
        for (std::size_t at = gcode.find(arc); at != std::string::npos; at = gcode.find(arc, at + 1))
            gcode[at + 2] = '1';
    return gcode;
}

} // namespace

TEST_CASE("Hole walls: the walls of a hole are printed between two parts of an infill line", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const std::string plain{gcode_of(telling(generator), wide_holed())};
        const Hook hook{at_arrival};
        const std::string gcode{gcode_of(telling(generator), wide_holed())};
        const std::vector<GcodeLine> lines{parse(gcode)};
        const std::vector<Visit> visits{visits_in(lines)};
        CHECK(visits_in(parse(plain)).empty());
        // One hole, one visit on each layer: the hook takes solid infill as well.
        CHECK(visits.size() == 10);
        for (const Visit &visit : visits) {
            CAPTURE(visit.layer, visit.paused.x(), visit.paused.y(), visit.resumed.x(), visit.resumed.y());
            CHECK((visit.paused - visit.resumed).norm() < 0.01);
            CHECK(visit.retractions == 0);
            REQUIRE(visit.filament.size() == 3);
            CHECK(visit.filament.count("External perimeter") == 1);
        }
        check_same_filament(gcode, plain);

        // Each extrusion with the speed, the acceleration and the temperature of its role.
        const std::map<std::string, std::array<double, 3>> of_role{
            {"Internal infill", {3600., 900., 207.}}, {"External perimeter", {1800., 800., 190.}},
            {"First internal perimeter", {2100., 1200., 205.}}, {"Second internal perimeter", {2400., 1500., 210.}}};
        std::size_t checked{0};
        for (const GcodeLine &line : lines) {
            if (line.layer < 1 || line.kind != MoveKind::Extrusion || of_role.count(line.type) == 0)
                continue;
            CAPTURE(line.layer, line.type, line.text);
            const std::array<double, 3> &expected{of_role.at(line.type)};
            CHECK(line.f == Approx(expected[0]));
            CHECK(line.acceleration == Approx(expected[1]));
            CHECK(line.temperature == Approx(expected[2]));
            ++checked;
        }
        CHECK(checked > 100);
    }
}

TEST_CASE("Hole walls: copies, and walls before the first line of the infill", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        {
            const Items labelled{telling(generator, {{"gcode_label_objects", "octoprint"}})};
            const std::string plain{gcode_of(labelled, wide_holed(), 2)};
            CHECK(visits_in(parse(plain)).empty());
            const Hook hook{at_arrival};
            const std::string gcode{gcode_of(labelled, wide_holed(), 2)};
            const std::vector<Visit> visits{visits_in(parse(gcode))};
            CHECK(visits.size() == 20);
            for (const Visit &visit : visits) {
                CAPTURE(visit.layer);
                CHECK((visit.paused - visit.resumed).norm() < 0.01);
                CHECK(visit.retractions == 0);
            }
            check_same_filament(gcode, plain);
        }
        const std::string plain{gcode_of(telling(generator), wide_holed())};
        const Hook hook{[](const std::vector<Order::FillLine> &fills, const HoleWalls::WallSet &) {
            return std::optional<HoleWalls::Stop>{HoleWalls::Stop{0, 0., fills.front().from}};
        }};
        const std::string gcode{gcode_of(telling(generator), wide_holed())};
        check_same_filament(gcode, plain);
        CHECK(visits_in(parse(gcode)).empty());
        // The hole's walls are the last thing before the infill.
        std::map<int, std::string> before_infill, last;
        for (const GcodeLine &line : parse(gcode))
            if (line.kind == MoveKind::Extrusion) {
                if (is_infill(line) && before_infill.count(line.layer) == 0)
                    before_infill[line.layer] = last[line.layer];
                last[line.layer] = line.type;
            }
        CHECK(before_infill.size() == 10);
        for (const auto &[layer, type] : before_infill) {
            CAPTURE(layer);
            CHECK(type == "External perimeter");
        }
    }
}

TEST_CASE("Hole walls: the first point of an island with nothing but hole walls before its infill", "[HoleWalls]")
{
    const auto path_at = [](const double x) {
        GCode::SmoothPath path{GCode::SmoothPathElement{
            ExtrusionAttributes{ExtrusionRole::Perimeter, ExtrusionFlow{0.1, 0.45f, 0.2f}}, {}}};
        path.front().path.push_back({Point::new_scale(x, 0.)});
        path.front().path.push_back({Point::new_scale(x + 1., 0.)});
        return path;
    };
    Order::InfillRange range{{path_at(5.)}, nullptr};
    range.visits.push_back({0, nullptr, {Order::Perimeter{path_at(2.), false, nullptr, 0}}});
    Order::ExtruderExtrusions extrusions{0};
    extrusions.normal_extrusions.push_back({Point{0, 0}, {}, {{{{nullptr, {}, {range}, false}}, {}}}});
    const std::optional<Order::FirstPoint> first{Order::get_first_point(std::vector{extrusions})};
    REQUIRE(first);
    CHECK(first->segment.point == Point::new_scale(2., 0.));
    CHECK_FALSE(Order::is_empty(extrusions.normal_extrusions.front().slices_extrusions));
}

TEST_CASE("Hole walls: no retraction in the hops with the options which change travels", "[HoleWalls]")
{
    const std::vector<Items> options{
        {{"avoid_crossing_perimeters", "1"}},
        {{"max_volumetric_extrusion_rate_slope_positive", "5"}, {"max_volumetric_extrusion_rate_slope_negative", "5"}},
        {{"arc_fitting", "emit_center"}},
        {{"wipe", "1"}},
    };
    for (const std::string &generator : generators)
        for (const Items &more : options) {
            CAPTURE(generator, more.front().first);
            const Hook hook{at_arrival};
            std::string gcode;
            REQUIRE_NOTHROW(gcode = gcode_of(telling(generator, more), wide_holed()));
            const std::vector<Visit> visits{visits_in(parse(straightened(gcode)))};
            CHECK(visits.size() == 10);
            for (const Visit &visit : visits) {
                CAPTURE(visit.layer);
                CHECK(visit.retractions == 0);
                CHECK((visit.paused - visit.resumed).norm() < 0.01);
            }
        }
}

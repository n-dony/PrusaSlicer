// 'Hole walls': the walls of a hole are printed when the infill arrives there.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <tbb/global_control.h>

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
#include "libslic3r/TriangleSelector.hpp"
#include "route_bead.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using RouteTest::Parts::Hole;
using RouteTest::Parts::holed;
using RouteTest::Parts::plate;
using Catch::Approx;
namespace HoleWalls = Slic3r::GCode::HoleWalls;
namespace Order = Slic3r::GCode::ExtrusionOrder;

namespace {

const std::vector<std::string> generators{"classic", "arachne"};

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

// Solid infill comes as lines of several paths.
TEST_CASE("Hole walls: a line of several paths is cut into two which print as it did", "[HoleWalls]")
{
    ExtrusionPath one{ExtrusionAttributes{ExtrusionRole::SolidInfill, ExtrusionFlow{0.12, 0.45f, 0.3f}}};
    one.polyline = Polyline{Point::new_scale(0., 0.), Point::new_scale(3., 0.), Point::new_scale(3., 4.)};
    ExtrusionPath two{ExtrusionAttributes{ExtrusionRole::SolidInfill, ExtrusionFlow{0.10, 0.40f, 0.3f}}};
    two.polyline = Polyline{Point::new_scale(3., 4.), Point::new_scale(8., 4.)};
    const ExtrusionPaths paths{one, two};
    for (const bool flipped : {false, true})
        for (const double at : {0.7, 3., 4.5, 5., 7., 11.3}) {
            CAPTURE(flipped, at);
            const auto [first, second]{HoleWalls::cut(paths, flipped, at)};
            REQUIRE(!first.empty());
            REQUIRE(!second.empty());
            double before{0.}, after{0.}, plastic{0.};
            for (const ExtrusionPath &part : first) {
                before += unscaled(part.length());
                plastic += unscaled(part.length()) * part.mm3_per_mm();
                CHECK(part.polyline.size() >= 2);
            }
            for (const ExtrusionPath &part : second) {
                after += unscaled(part.length());
                plastic += unscaled(part.length()) * part.mm3_per_mm();
                CHECK(part.polyline.size() >= 2);
            }
            CHECK(before == Approx(at).margin(1e-5));
            CHECK(before + after == Approx(12.).margin(1e-5));
            CHECK(plastic == Approx(7. * 0.12 + 5. * 0.10).margin(1e-5));
            CHECK(first.front().first_point() == (flipped ? two.last_point() : one.first_point()));
            CHECK(first.back().last_point() == second.front().first_point());
            CHECK(second.back().last_point() == (flipped ? one.first_point() : two.last_point()));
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
    Vec2d starts_at, ends_at; // where the walls start and end
    Vec2d next_at;            // where the first extrusion after them which is no wall starts
    std::size_t retractions{0}, retractions_after{0}; // all of the visit, and those after its walls
    std::map<std::string, double> filament; // of the walls, by type
};

bool is_infill(const GcodeLine &line)
{
    // Sparse and internal solid infill; top surfaces and bridges are no infill the walls of a hole could wait for.
    return line.kind == MoveKind::Extrusion && (line.type == "Internal infill" || line.type == "Solid infill");
}

double length_of(const std::vector<GcodeLine> &lines, const std::size_t i)
{
    return std::hypot(lines[i].x - lines[i - 1].x, lines[i].y - lines[i - 1].y);
}

// A move of a thread: about 1 % of the flow of a line.
bool is_thread(const std::vector<GcodeLine> &lines, const std::size_t i)
{
    return lines[i].e < 0.004 * length_of(lines, i);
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
        // A thread to the walls or back is a part of the way, not of the infill.
        if (!is_infill(lines[i]) || is_thread(lines, i))
            continue;
        if (infill && wall) {
            Visit visit{lines[i].layer, *infill, i, {lines[*infill].x, lines[*infill].y},
                {lines[i - 1].x, lines[i - 1].y}, {}, {}, {lines[i - 1].x, lines[i - 1].y}};
            bool started{false}, left{false};
            std::size_t retracted{0};
            for (std::size_t k = *infill + 1; k < i; ++k) {
                visit.retractions += lines[k].kind == MoveKind::Retraction;
                retracted += lines[k].kind == MoveKind::Retraction;
                if (lines[k].kind != MoveKind::Extrusion)
                    continue;
                if (!is_wall(lines[k])) {
                    if (started && !left) {
                        visit.next_at = {lines[k - 1].x, lines[k - 1].y};
                        visit.retractions_after = retracted;
                        left = true;
                    }
                    continue;
                }
                left = false;
                retracted = 0;
                if (!started)
                    visit.starts_at = {lines[k - 1].x, lines[k - 1].y};
                started = true;
                visit.ends_at = {lines[k].x, lines[k].y};
                visit.filament[lines[k].type] += lines[k].e;
            }
            if (!left)
                visit.retractions_after = retracted;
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
        for (std::size_t i = 1; i < lines.size(); ++i) {
            const GcodeLine &line{lines[i]};
            if (line.layer < 1 || line.kind != MoveKind::Extrusion || of_role.count(line.type) == 0)
                continue;
            CAPTURE(line.layer, line.type, line.text);
            const std::array<double, 3> &expected{of_role.at(line.type)};
            CHECK(line.f == Approx(expected[0]));
            CHECK(line.acceleration == Approx(expected[1]));
            // The thread from the walls back to the infill keeps the temperature of the walls.
            CHECK((line.temperature == Approx(expected[2]) || is_thread(lines, i)));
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

// ---- Without a continuous route ----

namespace {

const std::string waiting{"at_sparse_infill"};

// Without a route; a retraction which a hop does not reach.
Items route_off(const std::string &generator, const std::string &setting, const Items &more = {},
    const std::string &pattern = "grid")
{
    Items items{infilled(generator, pattern,
        {{"retract_length", "1"}, {"retract_before_travel", "1.5"}, {"hole_walls_order", setting}})};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// Sliced after `change` was applied to the object and its only part.
std::unique_ptr<Sliced> changed(const Items &items, TriangleMesh mesh,
    const std::function<void(ModelObject &, ModelVolume &)> &change)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    ModelObject *object{sliced->model.add_object()};
    object->name = "part.stl";
    ModelVolume *volume{object->add_volume(std::move(mesh))};
    object->add_instance();
    change(*object, *volume);
    Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

std::unique_ptr<Sliced> plain_slice(const Items &items, TriangleMesh mesh)
{
    return changed(items, std::move(mesh), [](ModelObject &, ModelVolume &) {});
}

// Paints the side facets whose middle, in the coordinates of the mesh, `on` takes.
void paint(ModelVolume &volume, const TriangleStateType state, const std::function<bool(const Vec2d &)> &on)
{
    TriangleSelector selector{volume.mesh()};
    const indexed_triangle_set &its{volume.mesh().its};
    std::size_t count{0};
    for (std::size_t i = 0; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        // The volume has centred its mesh.
        const Vec2d middle{(volume.get_matrix() * ((a + b + c) / 3.f).cast<double>()).head<2>()};
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f || !on(middle))
            continue;
        selector.set_facet(int(i), state);
        ++count;
    }
    REQUIRE(count > 0);
    REQUIRE(volume.seam_facets.set(selector));
}

std::string hole_warnings(const Print &print)
{
    std::string result;
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.message.find("Hole walls") != std::string::npos)
            result += warning.message + "\n";
    return result;
}

bool says(const std::string &text, const std::string &part) { return text.find(part) != std::string::npos; }

// The sets of the print which the planner counted with this outcome.
std::size_t counted(const Sliced &sliced, const HoleWalls::Outcome outcome)
{
    const Planned planned{sliced.print};
    std::size_t result{0};
    for (const auto &[object, counts] : planned.planner.hole_walls_report())
        if (const auto found{counts.of.find(outcome)}; found != counts.of.end())
            result += found->second.sets;
    return result;
}

// The G-code without its first line and the settings at its end.
std::string body(const std::string &gcode)
{
    const std::size_t from{gcode.find('\n')};
    return gcode.substr(from, gcode.find("; prusaslicer_config = begin") - from);
}

struct Retracted
{
    std::size_t all{0}, wall_to_wall{0};
};

Retracted retracted_in(const std::vector<GcodeLine> &lines)
{
    Retracted result;
    const GcodeLine *last{nullptr};
    bool retracted{false};
    for (const GcodeLine &line : lines) {
        retracted = retracted || line.kind == MoveKind::Retraction;
        if (line.kind != MoveKind::Extrusion)
            continue;
        if (retracted && last != nullptr) {
            ++result.all;
            result.wall_to_wall += is_wall(*last) && is_wall(line);
        }
        retracted = false;
        last = &line;
    }
    return result;
}

// Where infill is entered from walls without a retraction, with the layer: behind the walls of a hole which waited,
// whether the infill goes on there or starts there.
std::vector<std::pair<int, Vec2d>> hops_in(const std::vector<GcodeLine> &lines)
{
    std::vector<std::pair<int, Vec2d>> result;
    int wall_layer{-1};
    for (std::size_t i = 1; i < lines.size(); ++i) {
        if (lines[i].kind == MoveKind::Retraction)
            wall_layer = -1;
        if (lines[i].kind != MoveKind::Extrusion)
            continue;
        if (is_infill(lines[i]) && wall_layer == lines[i].layer)
            result.push_back({lines[i].layer, {lines[i - 1].x, lines[i - 1].y}});
        wall_layer = is_wall(lines[i]) ? lines[i].layer : -1;
    }
    return result;
}

// Where the middle of the mesh plate is in the G-code, from the outer walls of a layer.
Vec2d middle_of(const std::vector<GcodeLine> &lines, const int layer)
{
    BoundingBoxf box;
    for (const GcodeLine &line : lines)
        if (line.layer == layer && line.kind == MoveKind::Extrusion && line.type == "External perimeter")
            box.merge(Vec2d{line.x, line.y});
    return box.center();
}

// The wall extrusions of a layer around a point of the mesh, in order.
std::vector<std::string> walls_near(const std::vector<GcodeLine> &lines, const int layer, const Vec2d &centre,
    const double radius)
{
    std::vector<std::string> result;
    for (const GcodeLine &line : lines)
        if (line.layer == layer && is_wall(line) && (Vec2d{line.x, line.y} - centre).norm() < radius)
            result.push_back(std::to_string(line.x) + " " + std::to_string(line.y) + " " + line.type);
    return result;
}

// The lines of one layer.
std::vector<std::string> layer_text(const std::vector<GcodeLine> &lines, const int layer)
{
    std::vector<std::string> result;
    for (const GcodeLine &line : lines)
        if (line.layer == layer && (line.kind == MoveKind::Extrusion))
            result.push_back(line.text);
    return result;
}

std::vector<Hole> nine_holes()
{
    std::vector<Hole> result;
    for (const double x : {12., 30., 48.})
        for (const double y : {12., 30., 48.})
            result.push_back({{x, y}, 3.});
    return result;
}

TriangleMesh two_holes() { return plate(40., 30., {{{12., 15.}, 4.}, {{28., 15.}, 4.}}); }

} // namespace

TEST_CASE("Hole walls: without a route a retraction goes for each hole and layer", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const std::string pattern : {"grid", "gyroid", "rectilinear"})
            for (const std::string perimeters : {"2", "3"}) {
                for (const bool nine : {false, true}) {
                    CAPTURE(generator, pattern, perimeters, nine);
                    const TriangleMesh mesh{nine ? plate(60., 60., nine_holes()) : holed()};
                    const std::size_t sets{(nine ? 9u : 1u) * 10u};
                    const Items more{{"perimeters", perimeters}};
                    const auto before{plain_slice(route_off(generator, "before_infill", more, pattern), mesh)};
                    const auto after{plain_slice(route_off(generator, waiting, more, pattern), mesh)};
                    const Retracted was{retracted_in(parse(before->gcode))}, is{retracted_in(parse(after->gcode))};
                    CAPTURE(was.all, was.wall_to_wall, is.all, is.wall_to_wall);
                    // Each set saves at least one; more where its loops were printed between the contour's.
                    CHECK(is.wall_to_wall + sets <= was.wall_to_wall);
                    CHECK(double(was.all) - double(is.all) >= 0.9 * sets);
                    check_same_filament(after->gcode, before->gcode);
                    CHECK(says(hole_warnings(after->print), "the seam of holes is where the infill arrives"));
                    CHECK(says(hole_warnings(after->print), "On 10 layer(s), first at height 0.2 mm"));
                    CHECK_FALSE(says(hole_warnings(after->print), "before the infill"));
                    CHECK(hole_warnings(before->print).empty());
                }
            }
}

TEST_CASE("Hole walls: a painted seam holds and only that hole is printed before the infill", "[HoleWalls]")
{
    const Vec2d painted_at{32., 15.}, other{12., 15.};
    for (const std::string &generator : generators)
        for (const std::string seam : {"aligned", "nearest"}) {
            CAPTURE(generator, seam);
            const auto on_painted = [&](ModelObject &, ModelVolume &volume) {
                paint(volume, TriangleStateType::ENFORCER,
                    [&](const Vec2d &point) { return (point - painted_at).norm() < 1.; });
            };
            const Items more{{"seam_position", seam}};
            const auto before{changed(route_off(generator, "before_infill", more), two_holes(), on_painted)};
            const auto after{changed(route_off(generator, waiting, more), two_holes(), on_painted)};
            const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
            const Vec2d shift{middle_of(was, 1) - Vec2d{20., 15.}};
            // With Nearest the first infill line starts beside the hole, so its walls come before it.
            const std::vector<std::pair<int, Vec2d>> hops{hops_in(is)};
            CHECK(hops_in(was).empty());
            CHECK(hops.size() == 10);
            for (const auto &[layer, at] : hops) {
                CAPTURE(layer, at.x(), at.y());
                CHECK((at - (other + shift)).norm() < 7.);
            }
            for (int layer = 0; layer < 10; ++layer) {
                CAPTURE(layer);
                const std::vector<std::string> expected{walls_near(was, layer, painted_at - Vec2d{4., 0.} + shift, 5.7)};
                CHECK(expected.size() > 100);
                if (seam == "aligned")
                    CHECK(walls_near(is, layer, painted_at - Vec2d{4., 0.} + shift, 5.7) == expected);
            }
            CHECK(says(hole_warnings(after->print), "because of a painted seam"));
        }
}

TEST_CASE("Hole walls: a hole painted as no place for a seam all round is printed before the infill", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const std::string seam : {"aligned", "nearest"}) {
            CAPTURE(generator, seam);
            const auto blocked = [](ModelObject &, ModelVolume &volume) {
                paint(volume, TriangleStateType::BLOCKER,
                    [](const Vec2d &point) { return (point - Vec2d{13., 16.}).norm() < 4.5; });
            };
            const Items more{{"seam_position", seam}};
            const auto before{changed(route_off(generator, "before_infill", more), holed(), blocked)};
            const auto after{changed(route_off(generator, waiting, more), holed(), blocked)};
            CHECK(body(after->gcode) == body(before->gcode));
            CHECK(says(hole_warnings(after->print), "painted as no place for a seam"));
        }
}

TEST_CASE("Hole walls: where no sparse infill comes first the G-code is as before", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        // No infill at all, and only solid infill.
        for (const Items &more : {Items{{"fill_density", "0"}},
                 Items{{"top_solid_layers", "10"}, {"bottom_solid_layers", "10"}}}) {
            CAPTURE(more.front().first);
            const auto before{plain_slice(route_off(generator, "before_infill", more, "rectilinear"), holed())};
            const auto after{plain_slice(route_off(generator, waiting, more, "rectilinear"), holed())};
            CHECK(body(after->gcode) == body(before->gcode));
            CHECK_FALSE(says(hole_warnings(after->print), "before the infill"));
        }
        // Solid layers below and above sparse ones: those are as they were.
        const Items more{{"top_solid_layers", "2"}, {"bottom_solid_layers", "2"}};
        const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
        const auto after{plain_slice(route_off(generator, waiting, more), holed())};
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
        // Layer 7 has solid infill under the top layers, which comes first there.
        for (const int layer : {0, 1, 7, 8, 9}) {
            CAPTURE(layer);
            CHECK(layer_text(is, layer) == layer_text(was, layer));
        }
        CHECK(visits_in(is).size() == 5);
        // Infill combined into every second layer.
        const Items combined{{"infill_every_layers", "2"}};
        const auto was_combined{plain_slice(route_off(generator, "before_infill", combined), holed())};
        const auto is_combined{plain_slice(route_off(generator, waiting, combined), holed())};
        std::size_t without{0};
        const std::vector<GcodeLine> one{parse(was_combined->gcode)}, two{parse(is_combined->gcode)};
        for (int layer = 1; layer < 10; ++layer) {
            CAPTURE(layer);
            if (std::none_of(one.begin(), one.end(),
                    [layer](const GcodeLine &line) { return line.layer == layer && is_infill(line); })) {
                ++without;
                CHECK(layer_text(two, layer) == layer_text(one, layer));
            }
        }
        CHECK(without > 2);
        check_same_filament(is_combined->gcode, was_combined->gcode);
    }
}

TEST_CASE("Hole walls: hops longer than the travel which retracts", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const Items five{{"perimeters", "5"}};
        const auto before{plain_slice(route_off(generator, "before_infill", five), holed())};
        const auto after{plain_slice(route_off(generator, waiting, five), holed())};
        CHECK(body(after->gcode) == body(before->gcode));
        const std::string warning{hole_warnings(after->print)};
        CAPTURE(warning);
        CHECK(says(warning, "further from where the infill arrives than 'Minimum travel after retraction'"));
        const std::size_t at{warning.find(" mm would be enough")};
        REQUIRE(at != std::string::npos);
        const double needed{std::stod(warning.substr(warning.rfind(' ', at - 1) + 1))};
        CHECK(needed > 1.5);
        CHECK(needed < 3.);
        const Items longer{{"perimeters", "5"}, {"retract_before_travel", "3"}};
        const auto wide{plain_slice(route_off(generator, waiting, longer), holed())};
        CHECK(visits_in(parse(wide->gcode)).size() == 10);
    }
}

TEST_CASE("Hole walls: the other print orders and more extruders", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        {
            const Items more{{"external_perimeters_first", "1"}};
            const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
            const auto after{plain_slice(route_off(generator, waiting, more), holed())};
            const std::vector<Visit> visits{visits_in(parse(after->gcode))};
            CHECK(visits.size() == 10);
            for (const Visit &visit : visits) {
                CHECK(visit.retractions == 0);
                CHECK((visit.paused - visit.resumed).norm() < 0.01);
            }
            check_same_filament(after->gcode, before->gcode);
        }
        {
            const Items more{{"infill_first", "1"}};
            const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
            const auto after{plain_slice(route_off(generator, waiting, more), holed())};
            CHECK(body(after->gcode) == body(before->gcode));
            CHECK(says(hole_warnings(after->print), "'Infill before perimeters' is on"));
        }
        {
            const Items more{{"nozzle_diameter", "0.4,0.4"}, {"infill_extruder", "2"}};
            const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
            const auto after{plain_slice(route_off(generator, waiting, more), holed())};
            CHECK(body(after->gcode) == body(before->gcode));
            CHECK(says(hole_warnings(after->print), "another extruder"));
        }
        {
            // With wipe into infill this print needs no tool change: one extruder prints walls and infill.
            const Items more{{"nozzle_diameter", "0.4,0.4"}, {"infill_extruder", "2"}, {"wipe_into_infill", "1"},
                {"wipe_tower", "1"}};
            const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
            const auto after{plain_slice(route_off(generator, waiting, more), holed())};
            const std::vector<Visit> visits{visits_in(parse(after->gcode))};
            CHECK(visits.size() > 5);
            for (const Visit &visit : visits) {
                CHECK(visit.retractions == 0);
                CHECK((visit.paused - visit.resumed).norm() < 0.01);
            }
            check_same_filament(after->gcode, before->gcode);
        }
    }
}

TEST_CASE("Hole walls: a height range or a modifier alone changes its own layers or holes", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(route_off(generator, "before_infill"), holed())};
        const auto ranged{changed(route_off(generator, "before_infill"), holed(), [](ModelObject &object, ModelVolume &) {
            ModelConfig &range{object.layer_config_ranges[{0.6, 1.2}]};
            range.set_deserialize_strict("layer_height", "0.2");
            range.set_deserialize_strict("hole_walls_order", waiting);
        })};
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(ranged->gcode)};
        const std::vector<Visit> visits{visits_in(is)};
        CHECK(visits.size() == 3);
        for (const Visit &visit : visits) {
            CHECK(visit.layer >= 3);
            CHECK(visit.layer <= 5);
        }
        for (const int layer : {0, 1, 2, 6, 7, 8, 9}) {
            CAPTURE(layer);
            CHECK(layer_text(is, layer) == layer_text(was, layer));
        }

        const auto modified{changed(route_off(generator, "before_infill"), two_holes(),
            [](ModelObject &object, ModelVolume &) {
                TriangleMesh mesh{make_cube(12., 12., 4.)};
                mesh.translate(6.f, 9.f, -1.f);
                ModelVolume *volume{object.add_volume(std::move(mesh), ModelVolumeType::PARAMETER_MODIFIER)};
                volume->config.set_deserialize_strict("hole_walls_order", waiting);
            })};
        const std::vector<GcodeLine> lines{parse(modified->gcode)};
        const Vec2d shift{middle_of(lines, 1) - Vec2d{20., 15.}};
        const std::vector<Visit> of_modifier{visits_in(lines)};
        CHECK(of_modifier.size() == 10);
        for (const Visit &visit : of_modifier) {
            CAPTURE(visit.layer, visit.paused.x(), visit.paused.y());
            CHECK((visit.paused - (Vec2d{12., 15.} + shift)).norm() < 7.);
        }
    }
}

// ---- Half height ----

namespace {

Items half_height(const std::string &generator, const std::string &setting, const bool join, const Items &more = {},
    const std::string &pattern = "grid")
{
    Items items{route_off(generator, setting, {{"continuous_route", "half_height"},
        {"continuous_route_join_at_infill", join ? "1" : "0"}}, pattern)};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

double segment_gap(const Vec2d &a, const Vec2d &b, const Vec2d &c, const Vec2d &d)
{
    const auto side = [](const Vec2d &from, const Vec2d &to, const Vec2d &point) {
        return (to - from).x() * (point - from).y() - (to - from).y() * (point - from).x();
    };
    if (side(a, b, c) * side(a, b, d) < 0. && side(c, d, a) * side(c, d, b) < 0.)
        return 0.;
    const auto to = [](const Vec2d &point, const Vec2d &from, const Vec2d &end) {
        const Vec2d along{end - from};
        const double t{along.squaredNorm() > 0. ?
            std::clamp((point - from).dot(along) / along.squaredNorm(), 0., 1.) : 0.};
        return (point - from - t * along).norm();
    };
    return std::min({to(a, c, d), to(b, c, d), to(c, a, b), to(d, a, b)});
}

// Extrusions below the height of their layer which come closer than `clearance` to an earlier extrusion of that
// layer at full height: of infill, and of walls. Nothing of the planner is used.
struct TooNear
{
    std::size_t infill{0}, walls{0};
};

TooNear too_near(const std::vector<GcodeLine> &lines, const double clearance)
{
    TooNear result;
    std::vector<std::pair<Vec2d, Vec2d>> infill, walls;
    int layer{-1};
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        if (line.layer != layer) {
            infill.clear();
            walls.clear();
            layer = line.layer;
        }
        if (layer < 0 || line.kind != MoveKind::Extrusion)
            continue;
        const std::pair<Vec2d, Vec2d> segment{{lines[i - 1].x, lines[i - 1].y}, {line.x, line.y}};
        if (line.z > 0.2 * (layer + 1) - 0.01) {
            (is_wall(line) ? walls : infill).push_back(segment);
            continue;
        }
        const auto near = [&](const std::pair<Vec2d, Vec2d> &other) {
            return segment_gap(segment.first, segment.second, other.first, other.second) < clearance - 0.01;
        };
        result.infill += std::any_of(infill.begin(), infill.end(), near);
        result.walls += std::any_of(walls.begin(), walls.end(), near);
    }
    return result;
}

double clearance_of(const Sliced &sliced)
{
    return sliced.config.opt<ConfigOptionFloats>("nozzle_flat_diameter")->values.front() / 2. + 0.45 / 2. +
        sliced.config.opt<ConfigOptionFloats>("nozzle_flat_margin")->values.front();
}

// The test layers are 0.2 mm high.
double top_of(const int layer) { return 0.2 * (layer + 1); }

bool lowered_move(const GcodeLine &line) { return line.layer > 0 && line.z < top_of(line.layer) - 0.001; }


// The moves alone, so that the line before a move is where it starts from and what came before it.
std::vector<GcodeLine> moves_in(const std::vector<GcodeLine> &lines)
{
    std::vector<GcodeLine> result;
    std::copy_if(lines.begin(), lines.end(), std::back_inserter(result), [](const GcodeLine &line) {
        return line.kind == MoveKind::Extrusion || line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction;
    });
    return result;
}

// Lowered moves which come closer than `clearance` to an earlier extrusion of their layer which stands higher than
// the nozzle. Of an infill line its own last stretch does not count: up to 1 mm before the ramp, and for the step to the
// walls the last 1 mm of the ramp; more where the clearance reaches further back than that.
struct Above
{
    std::size_t infill{0}, walls{0};
};

Above above_nozzle(const std::vector<GcodeLine> &gcode, const double clearance)
{
    const std::vector<GcodeLine> lines{moves_in(gcode)};
    struct Laid
    {
        Vec2d a, b;
        double top;
        bool wall;
        std::size_t line;
    };
    Above result;
    std::vector<Laid> laid;
    int layer{-1};
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const GcodeLine &line{lines[i]};
        if (line.layer != layer) {
            laid.clear();
            layer = line.layer;
        }
        if (layer < 0 || line.kind != MoveKind::Extrusion)
            continue;
        const Laid move{{lines[i - 1].x, lines[i - 1].y}, {line.x, line.y}, std::max(lines[i - 1].z, line.z),
            is_wall(line), i};
        const double nozzle{std::min(lines[i - 1].z, line.z)};
        if (nozzle < top_of(layer) - 0.001) {
            // Own stretch of an infill line: back along the unbroken moves before this one.
            std::size_t first_own{i};
            if (!move.wall) {
                double way{0.};
                const bool thread{is_thread(lines, i)};
                // For the step: over the level stretch first, which is no higher than the nozzle.
                std::size_t k{i - 1};
                while (k > 1 && lines[k].kind == MoveKind::Extrusion && !is_wall(lines[k])) {
                    const bool low{lines[k - 1].z < top_of(layer) - 0.001};
                    if (thread) {
                        if (std::abs(lines[k - 1].z - line.z) > 0.001)
                            way += length_of(lines, k);
                    } else if (!low) {
                        way += length_of(lines, k);
                    }
                    first_own = k;
                    if (way > std::max(1.15, clearance + 0.15))
                        break;
                    --k;
                }
            }
            bool near_infill{false}, near_wall{false};
            for (const Laid &other : laid) {
                if (other.top <= nozzle + 0.001 || (!move.wall && !other.wall && other.line >= first_own))
                    continue;
                if (segment_gap(move.a, move.b, other.a, other.b) < clearance - 0.01)
                    (other.wall ? near_wall : near_infill) = true;
            }
            result.infill += near_infill;
            result.walls += near_wall;
        }
        laid.push_back(move);
    }
    return result;
}

// Each path of the walls lays the plastic it lays without the setting: within 0.1 %, and the reserve which a short
// start lays where the other has a narrowed bead, about 0.01 mm3 whatever the length of the path.
void check_same_paths(const Sliced &before, const Sliced &after)
{
    const Planned without{before.print}, with{after.print};
    const auto volumes = [](const Sliced &sliced, const Planner &planner, const std::size_t layer) {
        std::map<const ExtrusionEntity *, const Route *> routes;
        std::vector<double> result;
        std::set<const Route *> seen;
        for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                    for (const ExtrusionEntity *line : island->entities)
                        if (const Route *route{planner.find(line)}; route != nullptr && seen.insert(route).second)
                            result.push_back(volume_of(*route));
        return result;
    };
    for (std::size_t layer = 1; layer < before.print.objects().front()->layers().size(); ++layer) {
        CAPTURE(layer);
        const std::vector<double> was{volumes(before, without.planner, layer)}, is{volumes(after, with.planner, layer)};
        REQUIRE(was.size() == is.size());
        for (std::size_t i = 0; i < was.size(); ++i) {
            CAPTURE(i, was[i], is[i]);
            CHECK(std::abs(is[i] - was[i]) <= 0.001 * was[i] + 0.012);
        }
    }
}

// Visits of the walls on the layers above the first, checked: the infill goes on a hop without retraction from
// where the walls end. Where they pause a line, it goes on at the same point, and the way to the walls is such a
// hop too; where they stand between two lines, that way is the travel which was there before.
std::size_t check_visits(const std::vector<GcodeLine> &lines)
{
    std::size_t count{0};
    for (const Visit &visit : visits_in(lines)) {
        CAPTURE(visit.layer, visit.paused.x(), visit.paused.y(), visit.starts_at.x(), visit.starts_at.y(),
            visit.ends_at.x(), visit.ends_at.y());
        CHECK((visit.ends_at - visit.next_at).norm() < 1.5);
        CHECK(visit.retractions_after == 0);
        if ((visit.paused - visit.resumed).norm() < 0.01) {
            CHECK((visit.starts_at - visit.paused).norm() < 1.5);
            CHECK(visit.retractions == 0);
        }
        count += visit.layer > 0;
    }
    return count;
}

} // namespace

TEST_CASE("Hole walls: in Half height the path of a hole is printed between two parts of the infill", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const bool join : {false, true})
            for (const std::string pattern : {"grid", "gyroid"}) {
                CAPTURE(generator, join, pattern);
                const auto before{plain_slice(half_height(generator, "before_infill", join, {}, pattern), holed())};
                const auto after{plain_slice(half_height(generator, waiting, join, {}, pattern), holed())};
                const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
                CAPTURE(hole_warnings(after->print));
                CHECK(check_visits(is) == 9);
                CHECK(visits_in(was).empty());
                check_same_filament(after->gcode, before->gcode);
                const Retracted old{retracted_in(was)}, now{retracted_in(is)};
                CAPTURE(old.all, now.all, old.wall_to_wall, now.wall_to_wall);
                CHECK(now.all + 9 <= old.all);
                check_same_paths(*before, *after);
                // No lowered nozzle beside infill which is there, and beside walls no more than before.
                const double clearance{clearance_of(*after)};
                // The nozzle is lowered on the infill line itself: the heights say what is below it. A ramp which
                // is laid too close to the hole is in the test of the ramp.
                CHECK(above_nozzle(is, clearance).infill == 0);
                CHECK(above_nozzle(is, clearance).walls <= above_nozzle(was, clearance).walls);
            }
}

TEST_CASE("Hole walls: in Half height, holes in a row and close to each other", "[HoleWalls]")
{
    const std::vector<std::pair<std::string, TriangleMesh>> shapes{
        {"row", plate(58., 20., {{{8., 10.}, 3.}, {{22., 10.}, 3.}, {{36., 10.}, 3.}, {{50., 10.}, 3.}})},
        {"close", plate(34., 30., {{{12., 15.}, 3.}, {{20.8, 15.}, 3.}})},
    };
    for (const std::string &generator : generators)
        for (const auto &[name, mesh] : shapes) {
            CAPTURE(generator, name);
            const Items more{{"fill_pattern", "rectilinear"}};
            const auto before{plain_slice(half_height(generator, "before_infill", true, more), mesh)};
            const auto after{plain_slice(half_height(generator, waiting, true, more), mesh)};
            const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
            CAPTURE(hole_warnings(after->print));
            check_same_filament(after->gcode, before->gcode);
            const double clearance{clearance_of(*after)};
            CHECK(too_near(is, clearance).infill == 0);
            CHECK(too_near(is, clearance).walls <= too_near(was, clearance).walls);
            // Where a stop is at the start of an infill line, the walls stand in the travel between two lines;
            // the infill goes on a hop from where they end either way.
            std::size_t visits{0};
            for (const Visit &visit : visits_in(is)) {
                CAPTURE(visit.layer, visit.next_at.x(), visit.next_at.y(), visit.ends_at.x(), visit.ends_at.y());
                CHECK((visit.ends_at - visit.next_at).norm() < 1.5);
                CHECK(visit.retractions_after == 0);
                visits += visit.layer > 0;
            }
            // With Arachne the two close holes are one set, whose path ends beside the other hole.
            CHECK((visits > 0 || says(hole_warnings(after->print), "further from where the infill arrives than")));
            CHECK(retracted_in(is).all <= retracted_in(was).all);
            if (name == "row")
                CHECK(retracted_in(is).all + 9 <= retracted_in(was).all);
        }
}

TEST_CASE("Hole walls: in Half height, walls without a path to the stop are printed before the infill", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        // Two perimeters, and the other order of Half height.
        const std::vector<std::pair<std::string, std::pair<Items, TriangleMesh>>> cases{
            {"two perimeters", {{{"perimeters", "2"}}, holed()}},
            {"half loops too", {{{"continuous_route", "half_height_half_loops"}}, holed()}},
        };
        for (const auto &[name, of] : cases) {
            CAPTURE(generator, name);
            const auto before{plain_slice(half_height(generator, "before_infill", true, of.first), of.second)};
            const auto after{plain_slice(half_height(generator, waiting, true, of.first), of.second)};
            CAPTURE(hole_warnings(after->print));
            // The first layer is not in halves: its walls wait as without a route.
            const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
            for (int layer = 1; layer < 10; ++layer) {
                CAPTURE(layer);
                CHECK(layer_text(is, layer) == layer_text(was, layer));
            }
            CHECK(says(hole_warnings(after->print), "their path cannot start and end at the infill"));
        }
    }
}

TEST_CASE("Hole walls: in Half height, a hole too small for a path waits with its walls whole", "[HoleWalls]")
{
    const TriangleMesh mesh{plate(30., 30., {{{13., 16.}, 0.6}})};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(half_height(generator, "before_infill", true), mesh)};
        const auto after{plain_slice(half_height(generator, waiting, true), mesh)};
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
        CAPTURE(hole_warnings(after->print));
        CHECK(check_visits(is) == 9);
        check_same_filament(after->gcode, before->gcode);
        CHECK(retracted_in(is).all + 9 <= retracted_in(was).all);
        CHECK(too_near(is, clearance_of(*after)).infill == 0);
    }
}

TEST_CASE("Hole walls: in Half height painted seams and the seam move limit hold", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        {
            const auto painted_hole = [](ModelObject &, ModelVolume &volume) {
                paint(volume, TriangleStateType::ENFORCER,
                    [](const Vec2d &point) { return (point - Vec2d{17., 16.}).norm() < 1.; });
            };
            const auto before{changed(half_height(generator, "before_infill", true), holed(), painted_hole)};
            const auto after{changed(half_height(generator, waiting, true), holed(), painted_hole)};
            const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
            const Vec2d hole{middle_of(was, 1) + Vec2d{-2., 1.}};
            for (int layer = 1; layer < 10; ++layer) {
                CAPTURE(layer);
                CHECK(walls_near(is, layer, hole, 5.7) == walls_near(was, layer, hole, 5.7));
            }
            CHECK(says(hole_warnings(after->print), "because of a painted seam"));
        }
        {
            // With a limit of 5 mm no seam moves further than that: the far end of a path moves with its seam, on a
            // line which is longer than the outer one, on which the way is measured.
            const Items limited{{"continuous_route_max_seam_move", "5"}};
            const auto before{plain_slice(half_height(generator, "before_infill", false, limited), holed())};
            const auto after{plain_slice(half_height(generator, waiting, false, limited), holed())};
            const Planned without{before->print}, with{after->print};
            const auto ends_of_hole = [](const Sliced &sliced, const Planner &planner, const std::size_t layer) {
                std::vector<Vec2d> result;
                for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
                    for (const ExtrusionEntity *entity : region->perimeters().entities)
                        if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                            for (const ExtrusionEntity *line : island->entities)
                                if (const Route *route{planner.find(line)}; route != nullptr && route->carrier == line) {
                                    // The hole's path is the short one.
                                    const auto *loop{dynamic_cast<const ExtrusionLoop *>(route->members.back())};
                                    if (loop != nullptr && unscaled(loop->length()) < 40.)
                                        result.push_back(unscaled(route->path.back().path.back().point));
                                }
                return result;
            };
            for (std::size_t layer = 1; layer < 10; ++layer) {
                CAPTURE(layer);
                const std::vector<Vec2d> was{ends_of_hole(*before, without.planner, layer)},
                    is{ends_of_hole(*after, with.planner, layer)};
                REQUIRE(was.size() == 1);
                REQUIRE(is.size() == 1);
                CHECK((is.front() - was.front()).norm() <= 5. * 1.25 + 0.2);
            }
        }
        {
            const Items limited{{"continuous_route_max_seam_move", "0.1"}};
            const auto after{plain_slice(half_height(generator, waiting, false, limited), holed())};
            CAPTURE(hole_warnings(after->print));
            CHECK(check_visits(parse(after->gcode)) < 9);
            CHECK(says(hole_warnings(after->print), "seam move limit"));
        }
    }
}

TEST_CASE("Hole walls: in Half height the contour still joins the infill, and keeps its seams without the join",
    "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        {
            const auto after{plain_slice(half_height(generator, waiting, true), holed())};
            const std::vector<GcodeLine> is{parse(after->gcode)};
            // The first infill of a layer is reached from the walls without a retraction.
            std::size_t joined{0};
            int layer{-1};
            bool retracted{false};
            for (const GcodeLine &line : is) {
                retracted = retracted || line.kind == MoveKind::Retraction;
                if (line.kind != MoveKind::Extrusion)
                    continue;
                if (is_infill(line) && line.layer != layer) {
                    layer = line.layer;
                    joined += !retracted && layer > 0;
                }
                retracted = false;
            }
            CHECK(joined >= 8);
        }
        const auto before{plain_slice(half_height(generator, "before_infill", false), holed())};
        const auto after{plain_slice(half_height(generator, waiting, false), holed())};
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
        const Vec2d hole{middle_of(was, 1) + Vec2d{-2., 1.}};
        const auto contour = [&hole](const std::vector<GcodeLine> &lines, const int layer) {
            std::vector<std::string> result;
            for (const GcodeLine &line : lines)
                if (line.layer == layer && line.kind == MoveKind::Extrusion && is_wall(line) &&
                    (Vec2d{line.x, line.y} - hole).norm() > 6.)
                    result.push_back(line.text);
            return result;
        };
        for (int layer = 0; layer < 10; ++layer) {
            CAPTURE(layer);
            CHECK(contour(is, layer) == contour(was, layer));
        }
    }
}

TEST_CASE("Hole walls: in Half height, layers without a waiting set stay as they were", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const bool join : {false, true}) {
            CAPTURE(generator, join);
            const auto ranged = [](ModelObject &object, ModelVolume &) {
                ModelConfig &range{object.layer_config_ranges[{0.6, 1.2}]};
                range.set_deserialize_strict("layer_height", "0.2");
                range.set_deserialize_strict("hole_walls_order", waiting);
            };
            const auto before{changed(half_height(generator, "before_infill", join), holed(),
                [](ModelObject &, ModelVolume &) {})};
            const auto after{changed(half_height(generator, "before_infill", join), holed(), ranged)};
            const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
            CHECK(check_visits(is) == 3);
            for (const int layer : {0, 1, 2, 6, 7, 8, 9}) {
                CAPTURE(layer);
                CHECK(layer_text(is, layer) == layer_text(was, layer));
            }
        }
}

TEST_CASE("Hole walls: in Half height one thread and many give the same G-code", "[HoleWalls]")
{
    const auto of_one_and_many = [](const std::string &generator) {
        const std::string many{body(plain_slice(half_height(generator, waiting, true),
            plate(60., 60., nine_holes()))->gcode)};
        const tbb::global_control one{tbb::global_control::max_allowed_parallelism, 1};
        const std::string single{body(plain_slice(half_height(generator, waiting, true),
            plate(60., 60., nine_holes()))->gcode)};
        CHECK(many == single);
    };
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        of_one_and_many(generator);
    }
}

namespace {

// A route mode other than plain Half height, with the offset its joints need.
Items other_route(const std::string &generator, const std::string &mode, const std::string &setting,
    const Items &more = {})
{
    Items items{route_off(generator, setting, {{"continuous_route", mode}, {"internal_seam_offset", "50%"}})};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// The least and the most plastic per mm of each path of the walls of a layer: the joints and the flow in them are
// those of the path without the setting.
void check_same_flows(const Sliced &before, const Sliced &after)
{
    const Planned without{before.print}, with{after.print};
    const auto flows = [](const Sliced &sliced, const Planner &planner, const std::size_t layer) {
        std::vector<std::pair<double, double>> result;
        std::set<const Route *> seen;
        for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                    for (const ExtrusionEntity *line : island->entities)
                        if (const Route *route{planner.find(line)}; route != nullptr && seen.insert(route).second) {
                            std::pair<double, double> of{std::numeric_limits<double>::infinity(), 0.};
                            for (const GCode::SmoothPathElement &element : route->path) {
                                of.first = std::min(of.first, double(element.path_attributes.mm3_per_mm));
                                of.second = std::max(of.second, double(element.path_attributes.mm3_per_mm));
                            }
                            result.push_back(of);
                        }
        return result;
    };
    for (std::size_t layer = 1; layer < before.print.objects().front()->layers().size(); ++layer) {
        CAPTURE(layer);
        const auto was{flows(before, without.planner, layer)}, is{flows(after, with.planner, layer)};
        REQUIRE(was.size() == is.size());
        REQUIRE(!was.empty());
        for (std::size_t i = 0; i < was.size(); ++i) {
            CAPTURE(i, was[i].first, is[i].first, was[i].second, is[i].second);
            CHECK(is[i].first == Approx(was[i].first).epsilon(0.02));
            CHECK(is[i].second == Approx(was[i].second).epsilon(0.02));
        }
    }
}

// Whether the walls of a hole have a path at all.
bool hole_routed(const Sliced &sliced, const std::size_t layer_index)
{
    const Planned planned{sliced.print};
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer_index]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                        loop != nullptr && loop->is_clockwise() && planned.planner.find(line) != nullptr)
                        return true;
    return false;
}

} // namespace

TEST_CASE("Hole walls: with Half loops and One crossing the path of a hole waits for the infill", "[HoleWalls]")
{
    // One crossing starts and ends a link apart: with links of 1.2 mm both travels are short.
    const std::vector<std::pair<std::string, Items>> modes{
        {"half_loops", {}}, {"one_crossing", {{"continuous_route_link_length", "1.2"}}}};
    for (const std::string &generator : generators)
        for (const auto &[mode, its] : modes)
            for (const std::string protection : {"no_opening", "strict"}) {
                CAPTURE(generator, mode, protection);
                Items more{{"continuous_route_protection", protection}};
                more.insert(more.end(), its.begin(), its.end());
                const auto before{plain_slice(other_route(generator, mode, "before_infill", more), holed())};
                const auto after{plain_slice(other_route(generator, mode, waiting, more), holed())};
                REQUIRE(hole_routed(*before, 1));
                const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
                CAPTURE(hole_warnings(after->print));
                CHECK(check_visits(is) == 9);
                CHECK(visits_in(was).empty());
                check_same_filament(after->gcode, before->gcode);
                const Retracted old{retracted_in(was)}, now{retracted_in(is)};
                CAPTURE(old.all, now.all);
                CHECK(now.all + 9 <= old.all);
                check_same_paths(*before, *after);
                check_same_flows(*before, *after);
            }
}

TEST_CASE("Hole walls: with One crossing and long links the hole is printed before the infill and told", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(other_route(generator, "one_crossing", "before_infill"), holed())};
        const auto after{plain_slice(other_route(generator, "one_crossing", waiting), holed())};
        REQUIRE(hole_routed(*before, 1));
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
        CAPTURE(hole_warnings(after->print));
        for (int layer = 1; layer < 10; ++layer) {
            CAPTURE(layer);
            CHECK(layer_text(is, layer) == layer_text(was, layer));
        }
        // Both travels are about half a link: the length told is that, not the length of a link.
        CHECK(says(hole_warnings(after->print), "printed before the infill"));
        CHECK(says(hole_warnings(after->print), "2.9 mm would be enough"));
    }
}

TEST_CASE("Hole walls: with Half height + half loops the hole is printed before the infill and told", "[HoleWalls]")
{
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(other_route(generator, "half_height_half_loops", "before_infill"), holed())};
        const auto after{plain_slice(other_route(generator, "half_height_half_loops", waiting), holed())};
        REQUIRE(hole_routed(*before, 1));
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
        CAPTURE(hole_warnings(after->print));
        // The first layer is not in halves: its walls wait as without a route.
        for (int layer = 1; layer < 10; ++layer) {
            CAPTURE(layer);
            CHECK(layer_text(is, layer) == layer_text(was, layer));
        }
        CHECK(says(hole_warnings(after->print), "printed before the infill"));
    }
}

namespace {

// The end points of the infill of a layer, in the order printed.
std::vector<Vec2d> infill_ends(const std::vector<GcodeLine> &lines, const int layer)
{
    std::vector<Vec2d> result;
    for (std::size_t i = 1; i < lines.size(); ++i)
        if (lines[i].layer == layer && lines[i].kind == MoveKind::Extrusion && is_infill(lines[i]) &&
            !is_thread(lines, i))
            result.emplace_back(lines[i].x, lines[i].y);
    return result;
}

// Every layer solid, with one layer of bottom and of top surface.
Items all_solid(const std::string &top_pattern)
{
    return {{"solid_infill_every_layers", "1"}, {"top_solid_layers", "1"}, {"bottom_solid_layers", "1"},
        {"top_fill_pattern", top_pattern}};
}

} // namespace

TEST_CASE("Hole walls: which infill may be paused for the walls of a hole", "[HoleWalls]")
{
    using HoleWalls::Outcome;
    const std::vector<std::pair<ExtrusionRole, std::pair<std::optional<Outcome>, std::optional<Outcome>>>> roles{
        // role, {when sparse infill arrives, when any infill arrives}
        {ExtrusionRole::InternalInfill, {std::nullopt, std::nullopt}},
        {ExtrusionRole::GapFill, {std::nullopt, std::nullopt}},
        {ExtrusionRole::SolidInfill, {Outcome::SolidFirst, std::nullopt}},
        {ExtrusionRole::InfillOverBridge, {Outcome::SolidFirst, std::nullopt}},
        {ExtrusionRole::TopSolidInfill, {Outcome::VisibleFirst, Outcome::VisibleFirst}},
        {ExtrusionRole::Ironing, {Outcome::VisibleFirst, Outcome::VisibleFirst}},
        {ExtrusionRole::BridgeInfill, {Outcome::VisibleFirst, Outcome::VisibleFirst}},
    };
    for (std::size_t i = 0; i < roles.size(); ++i) {
        CAPTURE(i);
        CHECK(HoleWalls::refused_by(roles[i].first, HoleWallsOrder::AtSparseInfill) == roles[i].second.first);
        CHECK(HoleWalls::refused_by(roles[i].first, HoleWallsOrder::AtInfill) == roles[i].second.second);
    }
}

TEST_CASE("Hole walls: with 'any infill' the walls of a hole wait for solid infill too", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const std::string pattern : {"monotonic", "rectilinear"}) {
            CAPTURE(generator, pattern);
            const Items more{all_solid(pattern)};
            const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
            const auto sparse{plain_slice(route_off(generator, waiting, more), holed())};
            const auto any{plain_slice(route_off(generator, "at_infill", more), holed())};
            CHECK(body(sparse->gcode) == body(before->gcode));
            const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(any->gcode)};
            CAPTURE(hole_warnings(any->print));
            CHECK(check_visits(is) == 8);
            check_same_filament(any->gcode, before->gcode);
            CHECK(retracted_in(is).all + 8 <= retracted_in(was).all);
            // The top surface is visible: it is as it was.
            CHECK(layer_text(is, 9) == layer_text(was, 9));
            // The solid lines keep their order; a line with a stop is printed in two parts.
            for (int layer = 1; layer < 9; ++layer) {
                CAPTURE(layer);
                const std::vector<Vec2d> old{infill_ends(was, layer)}, now{infill_ends(is, layer)};
                REQUIRE(!old.empty());
                std::size_t found{0};
                for (const Vec2d &point : now)
                    if (found < old.size() && (point - old[found]).norm() < 0.002)
                        ++found;
                CHECK(found == old.size());
                CHECK(now.size() <= old.size() + 1);
            }
        }
}

TEST_CASE("Hole walls: with 'any infill' the walls of a hole come before the ring of concentric solid infill",
    "[HoleWalls]")
{
    const Items more{{"bottom_solid_layers", "1"}, {"bottom_fill_pattern", "concentric"}};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(route_off(generator, "before_infill", more), holed())};
        const auto sparse{plain_slice(route_off(generator, waiting, more), holed())};
        const auto any{plain_slice(route_off(generator, "at_infill", more), holed())};
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(any->gcode)};
        CHECK(layer_text(parse(sparse->gcode), 0) == layer_text(was, 0));
        const std::vector<Visit> visits{visits_in(is)};
        CHECK(std::any_of(visits.begin(), visits.end(), [](const Visit &visit) { return visit.layer == 0; }));
        check_same_filament(any->gcode, before->gcode);
    }
}

TEST_CASE("Hole walls: a bridge which arrives first is as before", "[HoleWalls]")
{
    // A slab with a hole on a frame and on a block around the hole, with air between the two.
    TriangleMesh mesh{plate(30., 30., {{{15., 15.}, 12.}}, 1.)};
    TriangleMesh block{plate(11., 11., {{{5.5, 5.5}, 4.}}, 1.)};
    block.translate(9.5f, 9.5f, 0.f);
    TriangleMesh slab{plate(30., 30., {{{15., 15.}, 4.}}, 1.)};
    slab.translate(0.f, 0.f, 1.f);
    mesh.merge(block);
    mesh.merge(slab);
    // No sparse infill: the bridge is all the infill of its layer, so it is what comes to the hole.
    const Items more{{"bottom_solid_layers", "1"}, {"fill_density", "0"}};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(route_off(generator, "before_infill", more), mesh)};
        const auto any{plain_slice(route_off(generator, "at_infill", more), mesh)};
        const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(any->gcode)};
        CAPTURE(hole_warnings(any->print));
        // The layer on the air has bridge infill up to the walls of the hole, and no wall of it bridges.
        const Vec2d hole{middle_of(was, 5)};
        double gap{std::numeric_limits<double>::infinity()};
        for (std::size_t i = 1; i < was.size(); ++i) {
            if (was[i].layer != 5 || was[i].kind != MoveKind::Extrusion || was[i].type != "Bridge infill")
                continue;
            for (std::size_t k = 1; k < was.size(); ++k)
                if (was[k].layer == 5 && was[k].kind == MoveKind::Extrusion && is_wall(was[k]) &&
                    (Vec2d{was[k].x, was[k].y} - hole).norm() < 5.7)
                    gap = std::min(gap, segment_gap({was[i - 1].x, was[i - 1].y}, {was[i].x, was[i].y},
                                            {was[k - 1].x, was[k - 1].y}, {was[k].x, was[k].y}));
        }
        CHECK(gap < 0.45);
        CHECK_FALSE(says(hole_warnings(any->print), "a wall there bridges"));
        CHECK(layer_text(is, 5) == layer_text(was, 5));
    }
}

TEST_CASE("Hole walls: in Half height with 'any infill' on solid layers there is no room for a ramp",
    "[HoleWalls]")
{
    // Solid infill lies 0.41 mm apart and the lowered nozzle needs 0.8 mm: beside a line which is printed already
    // the infill line cannot go down.
    for (const std::string &generator : generators)
        for (const bool join : {false, true})
            for (const std::string pattern : {"monotonic", "rectilinear"}) {
                CAPTURE(generator, join, pattern);
                const Items more{all_solid(pattern)};
                const auto before{plain_slice(half_height(generator, "before_infill", join, more), holed())};
                const auto sparse{plain_slice(half_height(generator, waiting, join, more), holed())};
                const auto any{plain_slice(half_height(generator, "at_infill", join, more), holed())};
                CHECK(body(sparse->gcode) == body(before->gcode));
                const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(any->gcode)};
                CAPTURE(hole_warnings(any->print));
                CHECK(check_visits(is) == 0);
                CHECK(counted(*any, HoleWalls::Outcome::TooClose) >= 8);
                CHECK(says(hole_warnings(any->print), "there is no room to go down to them"));
                check_same_filament(any->gcode, before->gcode);
                CHECK(retracted_in(is).all <= retracted_in(was).all);
                CHECK(above_nozzle(is, clearance_of(*any)).infill == 0);
                CHECK(layer_text(is, 9) == layer_text(was, 9));
            }
}

TEST_CASE("Hole walls: nothing is told where no hole set exists", "[HoleWalls]")
{
    const TriangleMesh square{plate(30., 30., {})};
    for (const std::string &generator : generators)
        for (const std::string setting : {"at_sparse_infill", "at_infill"}) {
            CAPTURE(generator, setting);
            CHECK(hole_warnings(plain_slice(route_off(generator, setting), square)->print).empty());
            CHECK(hole_warnings(plain_slice(half_height(generator, setting, true), square)->print).empty());
        }
}

TEST_CASE("Hole walls: a wall around a hole which bridges is told", "[HoleWalls]")
{
    // A slab whose hole is narrower than that of what is below it: the first layer of the slab hangs over.
    TriangleMesh mesh{plate(30., 30., {{{15., 15.}, 6.}}, 1.)};
    TriangleMesh slab{plate(30., 30., {{{15., 15.}, 4.}}, 1.)};
    slab.translate(0.f, 0.f, 1.f);
    mesh.merge(slab);
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto sliced{plain_slice(route_off(generator, waiting), mesh)};
        CAPTURE(hole_warnings(sliced->print));
        CHECK(says(hole_warnings(sliced->print), "a wall there bridges or is printed in two passes"));
    }
}

TEST_CASE("Hole walls: in Half height, parts which nearly touch are told as too close", "[HoleWalls]")
{
    TriangleMesh mesh{holed()};
    TriangleMesh beside{holed()};
    beside.translate(30.2f, 0.f, 0.f);
    mesh.merge(beside);
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto sliced{plain_slice(half_height(generator, waiting, true), mesh)};
        CAPTURE(hole_warnings(sliced->print));
        CHECK(says(hole_warnings(sliced->print), "there is no room to go down to them"));
    }
}

// Fourteen walls: the path through them ends 6 mm from where it starts. No setting of the travel which retracts is a
// remedy for that.
TEST_CASE("Hole walls: no travel length is advised which nobody would set", "[HoleWalls]")
{
    const TriangleMesh mesh{plate(60., 60., {{{30., 30.}, 4.}})};
    const Items thick{{"perimeters", "14"}};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto before{plain_slice(route_off(generator, "before_infill", thick), mesh)};
        const auto after{plain_slice(route_off(generator, waiting, thick), mesh)};
        const std::string warning{hole_warnings(after->print)};
        CAPTURE(warning);
        CHECK(body(after->gcode) == body(before->gcode));
        CHECK_FALSE(says(warning, "would be enough"));
        CHECK(says(warning, "too far from where the infill arrives"));
        CHECK_FALSE(says(warning, "path"));
    }
}

// The ramp plan, STEP-01: the ramp and its refill as moves.
namespace {

// mm2, the plastic per mm of a line of this width and height.
double line_section(const double width, const double height) { return height * (width - height * (1. - PI / 4.)); }

double plastic_of(const std::vector<HoleWalls::RampMove> &moves)
{
    double result{0.};
    for (std::size_t i = 1; i < moves.size(); ++i)
        result += moves[i].section * (moves[i].to - moves[i - 1].to).norm();
    return result;
}

double longest_of(const std::vector<HoleWalls::RampMove> &moves)
{
    double result{0.};
    for (std::size_t i = 1; i < moves.size(); ++i)
        result = std::max(result, (moves[i].to - moves[i - 1].to).norm());
    return result;
}

Points scaled_line(const std::vector<Vec2d> &points)
{
    Points result;
    for (const Vec2d &point : points)
        result.push_back(Point::new_scale(point.x(), point.y()));
    return result;
}

// A straight line of infill along x with a ramp to `at`, as the moves of the bead models.
struct RampedLine
{
    std::vector<BeadMove> moves;
    BeadWall wall;
};

struct RampCase
{
    double layer, height, length, level; // mm: of the walls, of the line, of the ramp, of the level stretch
};

RampedLine ramped_line(const RampCase &of, const HoleWalls::RampShape &shape,
    const std::function<void(HoleWalls::RampMoves &)> &changed = {})
{
    const double section{line_section(0.45, of.height)}, at{10.};
    const HoleWalls::Ramp ramp{at - of.length - shape.lead - of.level, of.length, of.layer / 2.};
    HoleWalls::RampMoves moves{HoleWalls::ramp_moves(scaled_line({{0., 0.}, {15., 0.}}), ramp, at, section, of.height, shape)};
    if (changed)
        changed(moves);
    RampedLine result{{}, {{{0., section / of.height}}, of.height, ramp.from - 0.5, at + 0.5}};
    const double top{of.height};
    result.moves.push_back({0., 0., top, ramp.from, 0., top, section});
    for (const std::vector<HoleWalls::RampMove> *pass : {&moves.down, &moves.back, &moves.forward})
        for (std::size_t i = 1; i < pass->size(); ++i) {
            const HoleWalls::RampMove &a{(*pass)[i - 1]}, &b{(*pass)[i]};
            result.moves.push_back({a.to.x(), a.to.y(), top - a.below, b.to.x(), b.to.y(), top - b.below, b.section});
        }
    result.moves.push_back({at, 0., top, 15., 0., top, section});
    return result;
}

// The lowest share of the line, below the drop and in the wedge over it.
double share_filled(const RampedLine &line, const RampCase &of, const bool plan)
{
    const bead_detail::Grid grid{plan ? bead_detail::plan_grid(line.moves, line.wall) :
                                        bead_detail::older_grid(line.moves, line.wall)};
    const double drop{of.layer / 2.};
    return std::min(band_fill(grid, line.wall, line.wall.lines.front(), 0., of.height - drop),
        band_fill(grid, line.wall, line.wall.lines.front(), of.height - drop, of.height));
}

} // namespace

TEST_CASE("Hole walls: the ramp goes down to the stop, back with a thread and forward up to it", "[HoleWalls]")
{
    const HoleWalls::RampShape shape;
    const double section{line_section(0.45, 0.3)}, at{7.}, drop{0.075};
    const HoleWalls::Ramp ramp{at - 3. - 0.15 - 0.4, 3., drop};
    const HoleWalls::RampMoves moves{
        HoleWalls::ramp_moves(scaled_line({{0., 0.}, {10., 0.}}), ramp, at, section, 0.3, shape)};
    REQUIRE(moves.down.size() > 2);
    REQUIRE(moves.back.size() > 2);
    REQUIRE(moves.forward.size() > 2);
    CHECK(moves.down.front().to.x() == Approx(ramp.from));
    CHECK(moves.down.front().below == 0.);
    CHECK(moves.down.front().section == 0.);
    CHECK(moves.down.back().to.x() == Approx(at));
    CHECK(moves.down.back().below == Approx(drop));
    CHECK(moves.back.front().to.x() == Approx(at));
    CHECK(moves.back.back().to.x() == Approx(ramp.from));
    CHECK(moves.forward.front().to.x() == Approx(ramp.from));
    CHECK(moves.forward.back().to.x() == Approx(at));
    for (const HoleWalls::RampMove &move : moves.back)
        CHECK(move.below == 0.);
    for (const HoleWalls::RampMove &move : moves.forward)
        CHECK(move.below == 0.);
    for (std::size_t i = 1; i < moves.back.size(); ++i)
        CHECK(moves.back[i].section == Approx(0.01 * section));
    // The flow falls ahead of the height.
    CHECK(moves.down[1].section < section);
    CHECK(moves.down[1].below == 0.);
}

TEST_CASE("Hole walls: the ramp and its refill lay the plastic of the line and the reserve", "[HoleWalls]")
{
    const HoleWalls::RampShape shape;
    const double section{line_section(0.45, 0.3)}, at{9.}, drop{0.075};
    for (const double length : {1.5, 3.})
        for (const double level : {0.4, 1.4}) {
            INFO(length << " mm, " << level);
            const HoleWalls::Ramp ramp{at - length - 0.15 - level, length, drop};
            const HoleWalls::RampMoves moves{
                HoleWalls::ramp_moves(scaled_line({{0., 0.}, {10., 0.}}), ramp, at, section, 0.3, shape)};
            const double whole{at - ramp.from};
            const double wedge{section / 0.3 * drop * (whole - length / 2.)};
            CHECK(std::abs(plastic_of(moves.down) + plastic_of(moves.back) + plastic_of(moves.forward) -
                      section * whole - 0.04 * wedge) < 0.002);
        }
}

TEST_CASE("Hole walls: a ramp keeps the points of its line in pieces of at most 0.2 mm", "[HoleWalls]")
{
    const HoleWalls::RampShape shape;
    const double section{line_section(0.45, 0.3)};
    // A corner 2 mm before the stop.
    const HoleWalls::Ramp ramp{7. - 3.55, 3., 0.075};
    const HoleWalls::RampMoves moves{
        HoleWalls::ramp_moves(scaled_line({{0., 0.}, {5., 0.}, {5., 5.}}), ramp, 7., section, 0.3, shape)};
    for (const std::vector<HoleWalls::RampMove> *pass : {&moves.down, &moves.back, &moves.forward}) {
        REQUIRE(pass->size() > 2);
        CHECK(longest_of(*pass) <= 0.2 + 1e-6);
        CHECK(std::any_of(pass->begin(), pass->end(),
            [](const HoleWalls::RampMove &move) { return (move.to - Vec2d{5., 0.}).norm() < 1e-6; }));
    }
    CHECK((moves.down.back().to - Vec2d{5., 2.}).norm() < 1e-6);
}

TEST_CASE("Hole walls: both bead models fill the ramped line in both bands", "[HoleWalls]")
{
    const HoleWalls::RampShape shape;
    const std::vector<std::pair<double, double>> heights{{0.15, 0.30}, {0.15, 0.15}, {0.20, 0.20}, {0.20, 0.40}};
    for (const auto &[layer, height] : heights)
        for (const double length : {1.5, 3.})
            for (const double level : {0.4, 0.75, 1.4}) {
                const RampCase of{layer, height, length, level};
                const RampedLine line{ramped_line(of, shape)};
                INFO(layer << "/" << height << " mm, ramp " << length << " mm, level " << level);
                CHECK(share_filled(line, of, true) >= 0.99);
                CHECK(share_filled(line, of, false) >= 0.99);
            }
}

TEST_CASE("Hole walls: the bead model sees a refill in the wrong order and one without its reserve", "[HoleWalls]")
{
    const HoleWalls::RampShape shape;
    const RampCase of{0.15, 0.30, 3., 0.75};
    // The plastic of the pass forward laid on the way back, and a thread forward.
    const RampedLine turned{ramped_line(of, shape, [](HoleWalls::RampMoves &moves) {
        REQUIRE(moves.back.size() == moves.forward.size());
        const double thread{moves.back.back().section};
        for (std::size_t i = 1; i < moves.back.size(); ++i)
            moves.back[i].section = moves.forward[moves.forward.size() - i].section;
        for (std::size_t i = 1; i < moves.forward.size(); ++i)
            moves.forward[i].section = thread;
    })};
    CHECK(share_filled(turned, of, true) < 0.80);
    const RampCase short_ramp{0.15, 0.30, 1.5, 0.75};
    HoleWalls::RampShape without;
    without.refill_extra = 0.;
    CHECK(share_filled(ramped_line(short_ramp, without), short_ramp, true) < 0.99);
}

// The ramp plan, STEP-02: the stop beside the hole and the room for the ramp.
namespace {

// A line of infill or a wall, 0.45 mm wide.
ExtrusionPath path_through(const std::vector<Vec2d> &points, const ExtrusionRole role = ExtrusionRole::InternalInfill)
{
    ExtrusionPath result{ExtrusionAttributes{role, ExtrusionFlow{0.05, 0.45f, 0.15f}}};
    result.polyline = Polyline{scaled_line(points)};
    return result;
}

// The stop beside `wall` of a line which comes to it, mm along it and there.
std::pair<double, Vec2d> stop_beside(const ExtrusionPath &wall, const ExtrusionPath &line)
{
    const HoleWalls::WallSet set{{&wall}};
    const std::vector<Order::FillLine> fills{{&line, false, nullptr, line.first_point(), line.last_point()}};
    const HoleWalls::Arrival arrival{HoleWalls::arrival_at(fills, set, 0.825)};
    REQUIRE(arrival.stop);
    const std::optional<HoleWalls::Stop> stop{HoleWalls::nearest_after(fills, set, *arrival.stop)};
    REQUIRE(stop);
    CHECK(stop->line == 0);
    return {stop->at, unscaled(stop->point)};
}

// The ramp to `at` on a straight line along x from 0, the nozzle within clearance of the hole from `at` - 0.75 on,
// beside these lines of finished material.
std::optional<HoleWalls::Ramp> ramp_beside(const std::vector<std::pair<Vec2d, Vec2d>> &finished, const double at,
    const double earliest = 0.)
{
    std::vector<FinishedLine> lines;
    for (const auto &[from, to] : finished)
        lines.push_back({from, to, 0.45, 0.3});
    return HoleWalls::ramp_at(scaled_line({{0., 0.}, {20., 0.}}), at - 0.75, at, 0.3, 0.075, 3., earliest,
        [&lines](const std::vector<LoweredSegment> &segments, double) {
            return stays_clear(segments, lines, 1.);
        },
        HoleWalls::RampShape{});
}

std::vector<std::pair<Vec2d, Vec2d>> crossing_at(const double x) { return {{{x, -2.}, {x, 2.}}}; }

} // namespace

TEST_CASE("Hole walls: the stop is where the infill comes no closer to the hole", "[HoleWalls]")
{
    const ExtrusionPath straight{path_through({{10., -10.}, {10., 10.}}, ExtrusionRole::Perimeter)};
    // Straight at the wall, then along it.
    const auto [turning, corner]{stop_beside(straight, path_through({{0., 0.}, {9.64, 0.}, {9.64, 5.}}))};
    CHECK(turning == Approx(9.64).margin(0.01));
    // At 45 and 20 degrees to the wall, ending beside it.
    for (const double angle : {45., 20.}) {
        CAPTURE(angle);
        const Vec2d way{std::sin(angle * M_PI / 180.), std::cos(angle * M_PI / 180.)}, end{9.64, 0.};
        const auto [at, there]{stop_beside(straight, path_through({end - 7. * way, end}))};
        CHECK(at == Approx(7.).margin(0.02));
    }
    // Past a round hole, 0.6 mm from its wall at the nearest.
    std::vector<Vec2d> round;
    for (int i = 0; i <= 360; ++i)
        round.emplace_back(3. * std::cos(-2. * M_PI * i / 360.), 3. * std::sin(-2. * M_PI * i / 360.));
    const auto [passing, there]{stop_beside(path_through(round, ExtrusionRole::Perimeter),
        path_through({{-10., 3.6}, {10., 3.6}}))};
    CHECK(std::abs(there.x()) < 0.05);
    CHECK(passing == Approx(10.).margin(0.05));
    // A line which is at its stop from its start stays there.
    const ExtrusionPath beside{path_through({{9.4, 0.}, {9.4, 5.}})};
    const std::vector<Order::FillLine> fills{{&beside, false, nullptr, beside.first_point(), beside.last_point()}};
    const std::optional<HoleWalls::Stop> at_start{
        HoleWalls::nearest_after(fills, {{&straight}}, {0, 0., beside.first_point()})};
    REQUIRE(at_start);
    CHECK(at_start->at == 0.);
}

TEST_CASE("Hole walls: the ramp takes the room there is before the hole", "[HoleWalls]")
{
    const double at{15.};
    // Nothing in the way: the wanted length, ending before the line is within clearance of the hole.
    const std::optional<HoleWalls::Ramp> free{ramp_beside({}, at)};
    REQUIRE(free);
    CHECK(free->length == Approx(3.));
    CHECK(free->from + free->length + 0.15 == Approx(at - 0.8));
    CHECK(free->drop == 0.075);
    const std::optional<HoleWalls::Ramp> far{ramp_beside(crossing_at(at - 6.), at)};
    REQUIRE(far);
    CHECK(far->length == Approx(3.));
    const std::optional<HoleWalls::Ramp> nearer{ramp_beside(crossing_at(at - 3.5), at)};
    REQUIRE(nearer);
    CHECK(nearer->length == Approx(1.8));
    CHECK(nearer->from + 0.15 >= at - 3.5 + 0.825);
    CHECK_FALSE(ramp_beside(crossing_at(at - 2.), at));
    // Within clearance of the stretch on which only the flow falls, at full height.
    const std::optional<HoleWalls::Ramp> lead{ramp_beside(crossing_at(at - 4.7), at)};
    REQUIRE(lead);
    CHECK(lead->length == Approx(3.));
    // A wall beside the ramp.
    CHECK_FALSE(ramp_beside({{{0., 0.7}, {20., 0.7}}}, at));
    // The line starts 2 mm before the stop.
    CHECK_FALSE(ramp_beside({}, 2.));
    // A second hole on the same line: not before the first stop.
    const std::optional<HoleWalls::Ramp> second{ramp_beside({}, 13., 10.)};
    REQUIRE(second);
    CHECK(second->from >= 10.);
    CHECK(second->length == Approx(2.));
}

TEST_CASE("Hole walls: on a straight arrival the ramp ends more than the clearance from the hole", "[HoleWalls]")
{
    const ExtrusionPath wall{path_through({{10., -10.}, {10., 10.}}, ExtrusionRole::Perimeter)};
    const ExtrusionPath line{path_through({{0., 0.}, {9.64, 0.}})};
    const std::vector<Order::FillLine> fills{{&line, false, nullptr, line.first_point(), line.last_point()}};
    const HoleWalls::Arrival arrival{HoleWalls::arrival_at(fills, {{&wall}}, 0.825)};
    REQUIRE(arrival.stop);
    const std::optional<HoleWalls::Stop> stop{HoleWalls::nearest_after(fills, {{&wall}}, *arrival.stop)};
    REQUIRE(stop);
    const std::optional<HoleWalls::Ramp> ramp{HoleWalls::ramp_at(line.polyline.points, arrival.stop->at, stop->at, 0.3,
        0.075, 3., 0., [](const std::vector<LoweredSegment> &, double) { return true; },
        HoleWalls::RampShape{})};
    REQUIRE(ramp);
    CHECK(10. - (ramp->from + 0.15 + ramp->length) >= 0.825 + 0.04);
}

// The numbers of the ramp are settings.
TEST_CASE("Hole walls: the numbers of the ramp are Expert settings with the model's defaults", "[HoleWalls]")
{
    const HoleWalls::RampShape shape{HoleWalls::ramp_shape(FullPrintConfig::defaults())};
    const HoleWalls::RampShape model;
    CHECK(shape.shortest == Approx(model.shortest));
    CHECK(shape.lead == Approx(model.lead));
    CHECK(shape.refill_extra == Approx(model.refill_extra));
    CHECK(shape.margin == Approx(model.margin));
    CHECK(shape.level == Approx(model.level));
    CHECK(shape.piece == Approx(model.piece));
    CHECK(shape.thread == Approx(model.thread));
    // Each with a value which cannot be used.
    const Items refused{{"hole_walls_shortest_ramp", "0.5"}, {"hole_walls_ramp_lead", "-0.1"},
        {"hole_walls_refill_extra", "11"}, {"hole_walls_ramp_margin", "2"}, {"hole_walls_shortest_level", "-1"},
        {"hole_walls_ramp_piece", "0.01"}, {"hole_walls_thread_flow", "0"}};
    for (const auto &[key, value] : refused) {
        CAPTURE(key);
        const ConfigOptionDef *def{print_config_def.get(key)};
        REQUIRE(def != nullptr);
        CHECK(def->mode == comExpert);
        CHECK(def->label.rfind("Hole walls: ", 0) == 0);
        CHECK_FALSE(def->tooltip.empty());
        DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
        REQUIRE(config.validate() == "");
        config.set_deserialize_strict(key, value);
        CHECK(config.validate() == "Value out of range: " + key);
    }
}

TEST_CASE("Hole walls: a ramp length below the shortest ramp is told", "[HoleWalls]")
{
    const std::string told{"'Continuous route: ramp length' is below 'Hole walls: shortest ramp'"};
    const Items shorter{{"continuous_route_ramp_length", "1.2"}};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto below{plain_slice(half_height(generator, waiting, true, shorter), holed())};
        CHECK(says(hole_warnings(below->print), told));
        const auto enough{plain_slice(
            half_height(generator, waiting, true, {{"continuous_route_ramp_length", "1.5"}}), holed())};
        CHECK_FALSE(says(hole_warnings(enough->print), told));
        const auto off{plain_slice(half_height(generator, "before_infill", true, shorter), holed())};
        CHECK_FALSE(says(hole_warnings(off->print), told));
    }
}

// The ramp plan, STEP-03: each waiting set of a Half height has its ramp.
namespace {

// The waiting sets of one island of one layer, with the fills their stops count along.
struct PlannedSets
{
    std::size_t layer;
    const LayerIsland *island;
    const std::vector<HoleVisit> *visits;
    std::vector<Order::FillLine> fills;
};

std::vector<PlannedSets> planned_sets(const Sliced &sliced, const Planned &planned)
{
    std::vector<PlannedSets> result;
    const auto layers{sliced.print.objects().front()->layers()};
    for (std::size_t index = 1; index < layers.size(); ++index)
        for (const LayerSlice &slice : layers[index]->lslices_ex)
            for (const LayerIsland &island : slice.islands)
                for (const uint32_t id : island.perimeters) {
                    const auto *perimeters{dynamic_cast<const ExtrusionEntityCollection *>(
                        layers[index]->get_region(island.perimeters.region())->perimeters().entities[id])};
                    if (const std::vector<HoleVisit> *visits{planned.planner.visits_of(perimeters)})
                        result.push_back({index, &island, visits, Order::printed_fills(*layers[index], island, std::nullopt,
                            planned.planner.infill_start_of(perimeters))});
                }
    return result;
}

// The waiting sets keep the rules of their ramps. Returns the number of ramps. `ends_within`: mm, how far from its
// stop a path may end; with the default margin of the nozzle.
std::size_t check_ramps(const Sliced &sliced, const double ends_within = 0.6)
{
    const Planned planned{sliced.print};
    std::size_t ramps{0};
    for (const PlannedSets &of : planned_sets(sliced, planned)) {
        CAPTURE(of.layer);
        for (const HoleVisit &visit : *of.visits) {
            const Route *front{planned.planner.find(visit.lines.front().entity)};
            const Route *back{planned.planner.find(visit.lines.back().entity)};
            if (front == nullptr || !prints_half_heights(front->mode))
                continue;
            REQUIRE(back != nullptr);
            REQUIRE(visit.starts);
            REQUIRE(visit.ends);
            const float first{front->path.front().path.front().height_fraction};
            CHECK(first < 1.f);
            CHECK(back->path.back().path.back().height_fraction == 1.f);
            const Vec2d stop{unscaled(visit.stop.point)};
            CAPTURE(visit.stop.line, visit.stop.at, (*visit.starts - stop).norm(), (*visit.ends - stop).norm());
            // The path starts at the point of the walls which is closest to the stop.
            double nearest{std::numeric_limits<double>::infinity()};
            for (const Slic3r::GCode::Routes::PrintedLine &line : visit.lines)
                for (const ExtrusionPath *path : Slic3r::GCode::Routes::paths_of(*line.entity))
                    for (std::size_t n = 1; n < path->polyline.points.size(); ++n)
                        nearest = std::min(nearest, segment_gap(stop, stop, unscaled(path->polyline.points[n - 1]),
                            unscaled(path->polyline.points[n])));
            CAPTURE(nearest);
            CHECK((*visit.starts - stop).norm() < nearest + 0.11);
            CHECK((*visit.ends - stop).norm() < ends_within);
            if (visit.stop.at == 0.) {
                CHECK_FALSE(visit.ramp);
                continue;
            }
            REQUIRE(visit.ramp);
            ++ramps;
            CHECK(visit.ramp->length >= 1.5 - 1e-6);
            CHECK(visit.ramp->length <= 3. + 1e-6);
            CHECK(visit.ramp->from >= 0.);
            // It ends and the nozzle runs level for 0.4 mm before the stop.
            CHECK(visit.ramp->from + 0.15 + visit.ramp->length <= visit.stop.at - 0.4 + 1e-6);
            CHECK(visit.ramp->drop == Approx((1. - first) * front->path.front().path_attributes.height));
            // Not before an earlier stop on the line.
            for (const HoleVisit &other : *of.visits)
                if (other.stop.line == visit.stop.line && other.stop.at < visit.stop.at)
                    CHECK(visit.ramp->from >= other.stop.at - 1e-6);
        }
    }
    return ramps;
}


} // namespace

TEST_CASE("Hole walls: in Half height each waiting set has a ramp or starts with its line", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const bool join : {false, true})
            for (const std::string pattern : {"grid", "gyroid"}) {
                CAPTURE(generator, join, pattern);
                const auto holed_sliced{plain_slice(half_height(generator, waiting, join, {}, pattern), holed())};
                CAPTURE(hole_warnings(holed_sliced->print));
                CHECK(check_ramps(*holed_sliced) > 0);
                const auto two_sliced{plain_slice(half_height(generator, waiting, join, {}, pattern), two_holes())};
                CAPTURE(hole_warnings(two_sliced->print));
                CHECK(check_ramps(*two_sliced) > 0);
            }
}

TEST_CASE("Hole walls: in Half height a hole without room for a ramp is printed before the infill", "[HoleWalls]")
{
    // A square hardly wider than the walls of its hole and its contour: the infill lines are too short.
    const TriangleMesh mesh{plate(14., 14., {{{7., 7.}, 4.}})};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto after{plain_slice(half_height(generator, waiting, true), mesh)};
        CAPTURE(hole_warnings(after->print));
        CHECK(counted(*after, HoleWalls::Outcome::TooClose) > 0);
        CHECK(says(hole_warnings(after->print), "there is no room to go down to them"));
        check_ramps(*after);
    }
}

// The centre lines of the walls and fills of all islands of a layer but `own`, mm.
std::vector<Linef> other_islands(const Layer &layer, const LayerIsland &own)
{
    std::vector<Linef> result;
    const auto add = [&result](const std::vector<Vec2d> &points) {
        for (std::size_t i = 1; i < points.size(); ++i)
            result.emplace_back(points[i - 1], points[i]);
    };
    for (const LayerSlice &slice : layer.lslices_ex)
        for (const LayerIsland &island : slice.islands) {
            if (&island == &own)
                continue;
            for (const uint32_t id : island.perimeters)
                for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection *>(
                         layer.get_region(island.perimeters.region())->perimeters().entities[id])->entities)
                    for (const ExtrusionPath *path : paths_of(*line)) {
                        std::vector<Vec2d> points;
                        for (const Point &point : path->polyline.points)
                            points.push_back(unscaled(point));
                        add(points);
                    }
            for (const Order::FillLine &fill : Order::printed_fills(layer, island, std::nullopt))
                add(printed_points(fill));
        }
    return result;
}

TEST_CASE("Hole walls: in Half height no ramp runs beside another part", "[HoleWalls]")
{
    TriangleMesh mesh{plate(30., 30., {{{22., 15.}, 4.}})};
    TriangleMesh beside{plate(10., 30., {})};
    beside.translate(30.1f, 0.f, 0.f);
    mesh.merge(beside);
    for (const std::string &generator : generators)
        for (const bool strip : {false, true}) {
            CAPTURE(generator, strip);
            // A second part 0.1 mm beside: with two perimeters and a brim, or with no walls on a strip of the first
            // part beside it.
            Items more{{"fill_angle", "90"}};
            if (!strip)
                more.insert(more.end(), {{"perimeters", "2"}, {"brim_width", "3"}});
            const auto after{changed(half_height(generator, waiting, true, more), mesh,
                [strip](ModelObject &object, ModelVolume &) {
                    if (!strip)
                        return;
                    TriangleMesh part{make_cube(1.05, 30., 2.)};
                    part.translate(29.f, 0.f, 0.f);
                    ModelVolume *modifier{object.add_volume(std::move(part), ModelVolumeType::PARAMETER_MODIFIER)};
                    modifier->config.set_key_value("perimeters", new ConfigOptionInt(0));
                })};
            const Planned planned{after->print};
            const PrintObject &object{*after->print.objects().front()};
            std::size_t ramps{0};
            for (const PlannedSets &of : planned_sets(*after, planned)) {
                CAPTURE(of.layer);
                const std::vector<Linef> others{other_islands(*object.layers()[of.layer], *of.island)};
                for (const HoleVisit &visit : *of.visits) {
                    if (!visit.ramp)
                        continue;
                    ++ramps;
                    Points printed;
                    for (const Vec2d &point : printed_points(of.fills[visit.stop.line]))
                        printed.push_back(Point::new_scale(point.x(), point.y()));
                    const HoleWalls::RampMoves moves{HoleWalls::ramp_moves(printed, *visit.ramp, visit.stop.at, 0.1,
                        0.2, visit.shape)};
                    for (const HoleWalls::RampMove &move : moves.down)
                        if (move.below > 0.001) {
                            CAPTURE(move.to.x(), move.to.y(), move.below);
                            CHECK(distance_to(others, move.to) >= 0.825 - 0.01);
                        }
                }
            }
            CHECK(ramps + counted(*after, HoleWalls::Outcome::TooClose) > 0);
        }
}

// The ramp plan, STEP-04: the G-code of the ramp.
namespace {

// The visits of walls which the infill ramps down to, each with the moves around it: from the last travel before the
// walls to the first after them.
struct Ramped
{
    int layer;
    std::size_t walls_from, walls_to; // the first and the last move of the walls
    std::size_t from, to;             // the unbroken extrusion around them
};

std::vector<Ramped> ramped_visits(const std::vector<GcodeLine> &lines)
{
    const auto broken = [&lines](const std::size_t i) {
        return lines[i].kind == MoveKind::Travel || lines[i].kind == MoveKind::Retraction;
    };
    std::vector<Ramped> result;
    for (std::size_t i = 1; i < lines.size(); ++i) {
        // The first move of walls which starts low, after a low move of infill.
        if (!(is_wall(lines[i]) && lowered_move(lines[i]) && lines[i - 1].kind == MoveKind::Extrusion &&
                !is_wall(lines[i - 1]) && lines[i - 1].layer == lines[i].layer))
            continue;
        Ramped of{lines[i].layer, i, i, i, i};
        while (of.walls_to + 1 < lines.size() && !(lines[of.walls_to + 1].kind == MoveKind::Extrusion &&
                   !is_wall(lines[of.walls_to + 1])))
            ++of.walls_to;
        while (!is_wall(lines[of.walls_to]) || lines[of.walls_to].kind != MoveKind::Extrusion)
            --of.walls_to;
        while (of.from > 1 && !broken(of.from - 1) && lines[of.from - 1].layer == of.layer)
            --of.from;
        of.to = of.walls_to;
        while (of.to + 1 < lines.size() && !broken(of.to + 1) && lines[of.to + 1].layer == of.layer)
            ++of.to;
        result.push_back(of);
    }
    return result;
}

double extruded_between(const std::vector<GcodeLine> &lines, const std::size_t from, const std::size_t to)
{
    double result{0.};
    for (std::size_t i = std::max<std::size_t>(from, 1); i <= to; ++i)
        if (lines[i].kind == MoveKind::Extrusion)
            result += length_of(lines, i);
    return result;
}

// Each visit with a ramp: the infill goes down, the walls start low, and the nozzle returns over the line at the
// height of the layer and fills it, all without a travel. Returns their number.
std::size_t check_ramped(const std::vector<GcodeLine> &gcode, const double drop = 0.1)
{
    const std::vector<GcodeLine> lines{moves_in(gcode)};
    std::size_t count{0};
    for (const Ramped &of : ramped_visits(lines)) {
        CAPTURE(of.layer, lines[of.walls_from].x, lines[of.walls_from].y);
        const double top{top_of(of.layer)};
        CHECK(lines[of.walls_from].z == Approx(top - drop).margin(0.002));
        CHECK(lines[of.walls_to].z == Approx(top).margin(0.002));
        // The ramp: at least 1.5 mm, down from the height of the layer to the drop, only falling.
        std::size_t start{of.walls_from - 1};
        while (start > of.from && lines[start].z < top - 0.001)
            --start;
        CHECK(lines[start].z == Approx(top).margin(0.002));
        for (std::size_t i = start + 1; i < of.walls_from; ++i)
            CHECK(lines[i].z <= lines[i - 1].z + 0.002);
        CHECK(extruded_between(lines, start + 1, of.walls_from - 1) > 1.5);
        // Back over the ramp and forward again, at the height of the layer.
        CHECK(extruded_between(lines, of.walls_to + 1, of.to) > 3.8);
        for (std::size_t i = of.walls_to + 1; i <= of.to; ++i)
            CHECK(lines[i].z == Approx(top).margin(0.002));
        ++count;
    }
    return count;
}

// Where the ramp of a visit begins and ends on the infill line, as moves: R and the stop T beside the hole.
struct Ends
{
    std::size_t r, t, refilled; // the last moves at full height before the ramp and before the step; the end of the refill
};

Ends ends_of(const std::vector<GcodeLine> &lines, const Ramped &of)
{
    Ends result{of.walls_from - 1, of.walls_from - 1, of.to};
    while (result.r > of.from && lines[result.r].z < top_of(of.layer) - 0.001)
        --result.r;
    while (result.t > result.r && is_thread(lines, result.t))
        --result.t;
    const auto at = [&lines](const std::size_t i, const std::size_t other) {
        return std::hypot(lines[i].x - lines[other].x, lines[i].y - lines[other].y) < 0.005;
    };
    bool back{false};
    for (std::size_t i = of.walls_to + 1; i <= of.to; ++i) {
        back = back || at(i, result.r);
        if (back && at(i, result.t)) {
            result.refilled = i;
            break;
        }
    }
    return result;
}

struct LateRamp
{
    explicit LateRamp(const double mm) { HoleWalls::late_ramp_for_test = mm; }
    ~LateRamp() { HoleWalls::late_ramp_for_test = 0.; }
};

} // namespace

TEST_CASE("Hole walls: in Half height the infill ramps down to the hole and is refilled, without a travel",
    "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const bool join : {false, true})
            for (const std::string pattern : {"grid", "gyroid"}) {
                CAPTURE(generator, join, pattern);
                const auto before{plain_slice(half_height(generator, "before_infill", join, {}, pattern), holed())};
                const auto after{plain_slice(half_height(generator, waiting, join, {}, pattern), holed())};
                const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
                CAPTURE(hole_warnings(after->print));
                CHECK(check_ramped(is) > 0);
                check_visits(is);
                check_same_filament(after->gcode, before->gcode);
                CHECK(retracted_in(is).all <= retracted_in(was).all);
                const double clearance{clearance_of(*after)};
                const Above now{above_nozzle(is, clearance)}, old{above_nozzle(was, clearance)};
                CHECK(now.infill == 0);
                CHECK(now.walls <= old.walls);
                // A ramp which ends closer to the hole, without being checked, is seen.
                const LateRamp late{0.5};
                const auto wrong{plain_slice(half_height(generator, waiting, join, {}, pattern), holed())};
                const Above seen{above_nozzle(parse(wrong->gcode), clearance)};
                CHECK(seen.infill + seen.walls > now.infill + now.walls);
            }
}

// The space kept beside the lowered nozzle is the printer's 'Nozzle flat margin'.
TEST_CASE("Hole walls: in Half height the ramp and the steps keep the nozzle flat margin", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const std::string margin : {"0.5", "1"}) {
            std::size_t ramps{0};
            for (const bool join : {false, true})
                for (const std::string pattern : {"grid", "gyroid"}) {
                    CAPTURE(generator, margin, join, pattern);
                    const Items wider{{"nozzle_flat_margin", margin}};
                    const auto before{plain_slice(half_height(generator, "before_infill", join, wider, pattern), holed())};
                    const auto after{plain_slice(half_height(generator, waiting, join, wider, pattern), holed())};
                    const std::vector<GcodeLine> was{parse(before->gcode)}, is{parse(after->gcode)};
                    CAPTURE(hole_warnings(after->print));
                    const double clearance{clearance_of(*after)};
                    // A step between the line and the walls is at most the clearance and 0.5 mm long.
                    ramps += check_ramps(*after, clearance + 0.5);
                    CHECK(above_nozzle(is, clearance).infill == 0);
                    CHECK(above_nozzle(is, clearance).walls <= above_nozzle(was, clearance).walls);
                }
            // Holes still wait: the line's own stretch behind a ramp is no reason to refuse it.
            CAPTURE(generator, margin);
            CHECK(ramps > 0);
        }
}

TEST_CASE("Hole walls: the ramp of the infill keeps the Z jerk and the speeds of its line", "[HoleWalls]")
{
    for (const std::string length : {"1.5", "3"}) {
        CAPTURE(length);
        const Items more{{"machine_max_jerk_z", "0.4"}, {"continuous_route_ramp_length", length},
            {"infill_speed", "60"}};
        const auto after{plain_slice(half_height("arachne", waiting, true, more), holed())};
        const std::vector<GcodeLine> lines{moves_in(parse(after->gcode))};
        std::size_t limited{0}, ramps{0};
        for (const Ramped &of : ramped_visits(lines)) {
            ++ramps;
            for (std::size_t i = of.from; i < of.walls_from; ++i) {
                const double fall{lines[i - 1].z - lines[i].z};
                if (fall < 1e-4 || length_of(lines, i) < 1e-3)
                    continue;
                // mm/s up and down; the G-code has three decimals of Z.
                CHECK(lines[i].f / 60. * (fall - 0.001) / length_of(lines, i) <= 0.4);
                limited += lines[i].f < 3600. - 1.;
            }
            for (std::size_t i = of.walls_to + 1; i <= of.to; ++i)
                if (lines[i].kind == MoveKind::Extrusion)
                    CHECK(lines[i].f <= 3600. + 1.);
        }
        CHECK(ramps > 0);
        CHECK(limited > 0);
    }
    // Automatic speed and a volumetric limit: the way back is not faster than the line.
    const Items automatic{{"infill_speed", "0"}, {"max_volumetric_speed", "4"},
        {"max_volumetric_extrusion_rate_slope_positive", "0"}};
    const auto after{plain_slice(half_height("arachne", waiting, true, automatic), holed())};
    const std::vector<GcodeLine> lines{moves_in(parse(after->gcode))};
    std::size_t ramps{0};
    for (const Ramped &of : ramped_visits(lines)) {
        ++ramps;
        double line{0.};
        for (std::size_t i = of.from; i < of.walls_from; ++i)
            if (lines[i].kind == MoveKind::Extrusion && !is_thread(lines, i))
                line = std::max(line, lines[i].f);
        for (std::size_t i = of.walls_to + 1; i <= of.to; ++i)
            if (lines[i].kind == MoveKind::Extrusion)
                CHECK(lines[i].f <= line + 1.);
    }
    CHECK(ramps > 0);
}

TEST_CASE("Hole walls: both bead models fill the ramped line as the G-code lays it", "[HoleWalls]")
{
    const auto after{plain_slice(half_height("arachne", waiting, true, {}, "rectilinear"), holed())};
    const std::vector<GcodeLine> lines{moves_in(parse(after->gcode))};
    const double filament{M_PI * 1.75 * 1.75 / 4.};
    std::size_t read{0};
    for (const Ramped &of : ramped_visits(lines)) {
        const Ends ends{ends_of(lines, of)};
        const Vec2d r{lines[ends.r].x, lines[ends.r].y}, t{lines[ends.t].x, lines[ends.t].y};
        const Vec2d way{(t - r).normalized()};
        const Vec2d aside{-way.y(), way.x()};
        const double reached{(t - r).norm()};
        const auto local = [&](const std::size_t i) {
            const Vec2d point{lines[i].x, lines[i].y};
            return Vec2d{way.dot(point - r), aside.dot(point - r)};
        };
        // The line arrives straight, from 5 mm before the ramp on.
        std::size_t before{ends.r};
        bool straight{reached > 1.5};
        while (before > of.from && local(before).x() > -5.) {
            --before;
            straight = straight && std::abs(local(before).y()) < 0.01;
        }
        const double bottom{top_of(of.layer) - 0.2};
        std::vector<BeadMove> moves;
        const auto add = [&](const std::size_t i) {
            const Vec2d a{local(i - 1)}, b{local(i)};
            const double length{(b - a).norm()};
            if (lines[i].kind != MoveKind::Extrusion || is_wall(lines[i]) || length < 1e-4)
                return;
            moves.push_back({a.x(), a.y(), lines[i - 1].z - bottom, b.x(), b.y(), lines[i].z - bottom,
                lines[i].e * filament / length});
        };
        for (std::size_t i = before + 1; i < of.walls_from; ++i) {
            straight = straight && (i > ends.t || std::abs(local(i).y()) < 0.01);
            add(i);
        }
        for (std::size_t i = of.walls_to + 1; i <= ends.refilled; ++i)
            add(i);
        // A line whose start is close to the ramp has the round end of its bead in the window.
        if (!straight || moves.empty() || local(before).x() > -1.)
            continue;
        const double section{0.2 * (0.45 - 0.2 * (1. - PI / 4.))};
        const BeadWall wall{{{0., section / 0.2}}, 0.2, -0.5, reached - 0.3};
        for (const bool plan : {true, false}) {
            CAPTURE(of.layer, plan, reached);
            const bead_detail::Grid grid{plan ? bead_detail::plan_grid(moves, wall) :
                                                bead_detail::older_grid(moves, wall)};
            CHECK(band_fill(grid, wall, wall.lines.front(), 0., 0.1) >= 0.99);
            CHECK(band_fill(grid, wall, wall.lines.front(), 0.1, 0.2) >= 0.99);
        }
        if (++read == 3)
            break;
    }
    CHECK(read > 0);
}

TEST_CASE("Hole walls: the ramp stays free of arcs, and copies, wiping and the pressure equalizer keep it",
    "[HoleWalls]")
{
    const std::vector<std::pair<std::string, Items>> options{
        {"arcs", {{"arc_fitting", "emit_center"}}},
        {"wipe", {{"wipe", "1"}}},
        {"equalizer",
            {{"max_volumetric_extrusion_rate_slope_positive", "5"}, {"max_volumetric_extrusion_rate_slope_negative", "5"}}},
    };
    for (const auto &[name, more] : options) {
        CAPTURE(name);
        const auto after{plain_slice(half_height("arachne", waiting, true, more, "gyroid"), holed())};
        // The moves with their arcs straightened, and beside each the line as the slicer wrote it: parse() does not
        // count an arc as a move.
        const std::vector<GcodeLine> written{parse(after->gcode)}, straight{parse(straightened(after->gcode))};
        REQUIRE(written.size() == straight.size());
        std::vector<GcodeLine> lines, raw;
        for (std::size_t i = 0; i < straight.size(); ++i)
            if (straight[i].kind == MoveKind::Extrusion || straight[i].kind == MoveKind::Travel ||
                straight[i].kind == MoveKind::Retraction) {
                lines.push_back(straight[i]);
                raw.push_back(written[i]);
            }
        if (name == "arcs")
            CHECK((after->gcode.find("\nG2 ") != std::string::npos || after->gcode.find("\nG3 ") != std::string::npos));
        CHECK(check_ramped(lines) > 0);
        // No arc from the start of the ramp to the walls, nor on the way back and forward.
        for (const Ramped &of : ramped_visits(lines)) {
            const Ends ends{ends_of(lines, of)};
            for (std::size_t i = ends.r + 1; i <= ends.refilled; ++i)
                if (i < of.walls_from || i > of.walls_to) {
                    CHECK(raw[i].text.rfind("G2 ", 0) != 0);
                    CHECK(raw[i].text.rfind("G3 ", 0) != 0);
                }
        }
    }
    const Items two{half_height("arachne", waiting, true)};
    const std::vector<GcodeLine> copies{parse(gcode_of(two, holed(), 2))}, one{parse(gcode_of(two, holed()))};
    CHECK(check_ramped(copies) == 2 * check_ramped(one));
}

TEST_CASE("Hole walls: role temperatures at the ramp", "[HoleWalls]")
{
    // The walls have no offset, the infill has: the temperature changes between the ramp and the walls.
    for (const bool wait : {false, true}) {
        CAPTURE(wait);
        const Items more{{"infill_temperature_offset", "7"}, {"temperature_wait_for_region_change", wait ? "1" : "0"}};
        const auto after{plain_slice(half_height("arachne", waiting, true, more), holed())};
        const std::vector<GcodeLine> lines{parse(after->gcode)};
        std::size_t ramps{0};
        for (std::size_t i = 1; i + 2 < lines.size(); ++i) {
            if (!(lines[i].kind == MoveKind::Temperature && lines[i].layer > 0))
                continue;
            // Between a low infill move and the low walls after it.
            std::size_t before{i}, next{i};
            while (before > 1 && lines[before].kind != MoveKind::Extrusion)
                --before;
            while (next + 1 < lines.size() && lines[next].kind != MoveKind::Extrusion)
                ++next;
            if (!(lowered_move(lines[before]) && !is_wall(lines[before]) && is_wall(lines[next]) && lowered_move(lines[next])))
                continue;
            ++ramps;
            std::size_t moves{0};
            for (std::size_t k = before + 1; k < next; ++k)
                if (lines[k].kind == MoveKind::Travel) {
                    ++moves;
                    // Straight up and down on the same spot.
                    CHECK(lines[k].x == Approx(lines[before].x).margin(0.002));
                    CHECK(lines[k].y == Approx(lines[before].y).margin(0.002));
                }
            CHECK((moves > 0) == wait);
        }
        CHECK(ramps > 0);
    }
}

TEST_CASE("Hole walls: each of the numbers of the ramp takes its lowest and its highest value", "[HoleWalls]")
{
    // As the page writes them and as they stand in a project.
    const std::vector<std::array<std::string, 3>> limits{{"hole_walls_shortest_ramp", "1", "10"},
        {"hole_walls_ramp_lead", "0", "1"}, {"hole_walls_refill_extra", "0", "10"},
        {"hole_walls_ramp_margin", "0", "1"}, {"hole_walls_shortest_level", "0", "5"},
        {"hole_walls_ramp_piece", "0.05", "1"}, {"hole_walls_thread_flow", "0.5", "5"}};
    for (const auto &[key, lowest, highest] : limits)
        for (const std::string &value : {lowest, highest}) {
            CAPTURE(key, value);
            DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
            config.set_deserialize_strict(key, value);
            CHECK(config.validate() == "");
        }
}

namespace {

// The commands which wait while the head stands where the walls ended, and those which wait at all.
std::pair<std::size_t, std::size_t> waits_after_walls(const std::string &gcode)
{
    std::size_t on_walls{0}, all{0};
    bool at_wall{false};
    const std::vector<GcodeLine> lines{parse(gcode)};
    for (const GcodeLine &line : lines) {
        if (line.layer < 1)
            continue;
        if (line.kind == MoveKind::Extrusion || line.kind == MoveKind::Travel)
            at_wall = is_wall(line);
        else if (line.text.rfind("M109", 0) == 0) {
            ++all;
            on_walls += at_wall;
        }
    }
    return {on_walls, all};
}

} // namespace

TEST_CASE("Hole walls: no wait for a temperature where the walls of a hole end", "[HoleWalls]")
{
    // The infill has its own temperature, so that there is one to wait for between the walls and the infill.
    const Items more{{"infill_temperature_offset", "7"}, {"temperature_wait_for_region_change", "1"}};
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        const auto halves{plain_slice(half_height(generator, waiting, true, more), holed())};
        const auto flat{plain_slice(route_off(generator, waiting, more), holed())};
        for (const auto *sliced : {halves.get(), flat.get()}) {
            const auto [on_walls, all]{waits_after_walls(sliced->gcode)};
            CHECK(all > 0);
            CHECK(on_walls == 0);
        }
    }
}

namespace {

// The ways from the infill to the walls of a hole and back, checked: each is a thread of plastic of the line's
// height, without a travel and without a retraction. Only where the next infill line starts beside the hole, the way
// to the walls is the travel between two lines. Returns the visits whose way to the walls is a thread.
std::size_t check_threads(const std::string &gcode)
{
    const std::vector<GcodeLine> lines{moves_in(parse(gcode))};
    const auto at = [&lines](const std::size_t i) { return Vec2d{lines[i].x, lines[i].y}; };
    std::size_t result{0};
    for (const Visit &visit : visits_in(lines)) {
        CAPTURE(visit.layer, visit.starts_at.x(), visit.starts_at.y(), visit.ends_at.x(), visit.ends_at.y());
        std::size_t first{visit.first + 1};
        while (first < visit.last && !is_wall(lines[first]))
            ++first;
        std::size_t last{visit.last};
        while (last > first && !is_wall(lines[last]))
            --last;
        REQUIRE(last > first);
        // Back: a thread to where the infill goes on.
        const std::size_t out{last + 1};
        CHECK(lines[out].kind == MoveKind::Extrusion);
        CHECK(is_thread(lines, out));
        CHECK(lines[out].z == Approx(lines[last].z).margin(0.001));
        const Vec2d goes_on{at(out)};
        // There: a thread from where the line stopped, or the travel from the line before, which may be long enough
        // to retract as any travel.
        std::size_t before{first - 1};
        bool travelled{false}, retracted{false};
        while (lines[before].kind != MoveKind::Extrusion) {
            travelled = travelled || lines[before].kind == MoveKind::Travel;
            retracted = retracted || lines[before].kind == MoveKind::Retraction;
            --before;
        }
        if (travelled) {
            CHECK((at(before) - goes_on).norm() > 0.01);
            continue;
        }
        CHECK_FALSE(retracted);
        CHECK(is_thread(lines, before));
        CHECK((at(before - 1) - goes_on).norm() < 0.01);
        ++result;
    }
    return result;
}

} // namespace

TEST_CASE("Hole walls: walls which are not lowered are reached and left with a thread", "[HoleWalls]")
{
    for (const std::string &generator : generators)
        for (const std::string pattern : {"grid", "rectilinear", "gyroid"}) {
            CAPTURE(generator, pattern);
            for (const bool two : {false, true}) {
                CAPTURE(two);
                const TriangleMesh mesh{two ? two_holes() : holed()};
                const auto before{plain_slice(route_off(generator, "before_infill", {}, pattern), mesh)};
                const auto after{plain_slice(route_off(generator, waiting, {}, pattern), mesh)};
                CAPTURE(hole_warnings(after->print));
                CHECK(check_threads(after->gcode) > 0);
                check_same_filament(after->gcode, before->gcode);
                CHECK(retracted_in(parse(after->gcode)).all <= retracted_in(parse(before->gcode)).all);
            }
            // Half height: the lowered ones, after their ramp, and the first layer, which is not in halves.
            const auto halves{plain_slice(half_height(generator, waiting, true, {}, pattern), holed())};
            CHECK(check_threads(halves->gcode) > 0);
        }
}

TEST_CASE("Hole walls: the flow of the thread holds with the route off", "[HoleWalls]")
{
    // The filament per mm of the thread from the walls of the first hole back to the infill.
    const auto flow = [](const std::string &generator, const std::string &share) {
        const auto sliced{plain_slice(route_off(generator, waiting, {{"hole_walls_thread_flow", share}}), holed())};
        const std::vector<GcodeLine> lines{moves_in(parse(sliced->gcode))};
        const std::vector<Visit> visits{visits_in(lines)};
        REQUIRE(!visits.empty());
        std::size_t last{visits.front().last};
        while (last > visits.front().first && !is_wall(lines[last]))
            --last;
        return lines[last + 1].e / length_of(lines, last + 1);
    };
    for (const std::string &generator : generators) {
        CAPTURE(generator);
        CHECK(flow(generator, "5") == Approx(5. * flow(generator, "1")).epsilon(0.1));
    }
}

TEST_CASE("Hole walls: a thread stays inside the island", "[HoleWalls]")
{
    ExPolygon shape;
    shape.contour.points = {Point::new_scale(0., 0.), Point::new_scale(10., 0.), Point::new_scale(10., 10.),
        Point::new_scale(0., 10.)};
    Polygon hole;
    hole.points = {Point::new_scale(4., 4.), Point::new_scale(4., 6.), Point::new_scale(6., 6.), Point::new_scale(6., 4.)};
    shape.holes.push_back(hole);
    CHECK(HoleWalls::thread_fits(shape, Point::new_scale(2., 5.), Point::new_scale(3.5, 5.)));
    CHECK(HoleWalls::thread_fits(shape, Point::new_scale(2., 3.5), Point::new_scale(8., 3.5)));
    CHECK_FALSE(HoleWalls::thread_fits(shape, Point::new_scale(3., 5.), Point::new_scale(7., 5.)));
    CHECK_FALSE(HoleWalls::thread_fits(shape, Point::new_scale(3., 3.), Point::new_scale(12., 3.)));
}

// 'Same as the layer below' acts on areas without infill, a hole set waits only where infill arrives: no wall is
// claimed by both, and holding seams takes nothing from the walls which wait.
TEST_CASE("Hole walls: held seams and waiting hole walls never claim one wall", "[HoleWalls][SeamBelow]")
{
    // The outer lines which each layer is to hold, as the planner hands them over.
    struct Handed
    {
        std::map<std::size_t, std::set<const ExtrusionEntity *>> of;
        Handed()
        {
            Planner::change_held_for_test = [this](const PrintObject &, const std::size_t layer, HeldSeams &held) {
                for (const auto &[line, seam] : held)
                    of[layer].insert(line);
            };
        }
        ~Handed() { Planner::change_held_for_test = {}; }
    };
    TriangleMesh two{holed()};
    TriangleMesh other{holed()};
    other.translate(34.f, 0.f, 0.f);
    two.merge(other);
    const Items no_tops{{"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
    for (const std::string &generator : generators)
        for (const bool beside : {false, true}) {
            CAPTURE(generator, beside);
            const auto slice_with = [&](const std::string &choice) {
                Items more{no_tops};
                more.emplace_back("continuous_route_seam_without_infill", choice);
                // Infill every second layer; or two plates, of which the right one has none.
                if (!beside)
                    more.emplace_back("infill_every_layers", "2");
                return changed(half_height(generator, waiting, true, more), beside ? two : holed(),
                    [beside](ModelObject &object, ModelVolume &) {
                        if (!beside)
                            return;
                        const BoundingBoxf3 bounds{object.raw_mesh_bounding_box()};
                        TriangleMesh over{make_cube(32., 34., 4.)};
                        over.translate(float(bounds.center().x()), float(bounds.min.y() - 2.), float(bounds.min.z() - 1.));
                        ModelVolume *modifier{object.add_volume(std::move(over), ModelVolumeType::PARAMETER_MODIFIER)};
                        modifier->config.set_deserialize_strict("fill_density", "0%");
                    });
            };
            const auto set{slice_with("seam_settings")};
            const auto sliced{slice_with("layer_below")};
            CAPTURE(hole_warnings(sliced->print));
            Handed handed;
            const Planned planned{sliced->print};
            const PrintObject &object{*sliced->print.objects().front()};

            std::size_t waiting_lines{0}, held_lines{0}, layers_with_both{0};
            for (const auto &[layer, lines] : handed.of)
                held_lines += lines.size();
            for (const PlannedSets &of : planned_sets(*sliced, planned)) {
                CAPTURE(of.layer);
                layers_with_both += handed.of.count(of.layer) != 0;
                for (const HoleVisit &visit : *of.visits)
                    for (const Slic3r::GCode::Routes::PrintedLine &line : visit.lines) {
                        ++waiting_lines;
                        CHECK(handed.of[of.layer].count(line.entity) == 0);
                        CHECK(planned.planner.held_start(line.entity) == nullptr);
                    }
            }
            CHECK(waiting_lines > 0);
            CHECK(held_lines > 0);
            if (beside)
                CHECK(layers_with_both > 0);

            // The same holes wait as without holding, and between the infill line and their walls nothing moves
            // without plastic.
            const std::vector<GcodeLine> was{parse(set->gcode)}, is{parse(sliced->gcode)};
            const std::size_t ramps{check_ramps(*sliced)};
            CHECK(ramps > 0);
            CHECK(ramps == check_ramps(*set));
            CHECK(check_ramped(is) == check_ramped(was));
            CHECK(check_ramped(is) == ramps);
            CHECK(check_visits(is) == check_visits(was));
        }
}

// The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md, STEP-02b): which changes the planner
// joins, where each layer of a chain starts, and what stops one. Routes and counts are read, not G-code. The method is
// chosen by its test hook.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <oneapi/tbb/global_control.h>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/GCode/PrintOrder3D/Joins.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/Model.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using namespace RouteTest::Parts;
using Catch::Approx;
using Stop = Slic3r::GCode::JoinedPath::Reason;
using Joins = Slic3r::GCode::PrintOrder3D::Joins;

namespace {

// The method chosen, for the walls whose settings `on` takes, as long as this lives.
struct Method
{
    explicit Method(std::function<bool(const PrintRegionConfig &)> on = [](const PrintRegionConfig &) { return true; })
    {
        choose_inside_climb_for_test = std::move(on);
    }
    ~Method() { choose_inside_climb_for_test = {}; }
};

// A thin wall of three lines as the owner's pot has it: E and H 0.48, M about 0.6, layers of 0.2.
constexpr double Outer{15.}, Thick{1.45};

Items thin(const Items &more = {})
{
    Items items{{"perimeter_generator", "arachne_3d"}, {"continuous_route", "half_height"},
        {"continuous_route_thin_wall_order", "crossing"}, {"external_perimeter_extrusion_width", "0.48"},
        {"enable_temperature_offsets", "0"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

TriangleMesh ring(const double height = 3., const double outer = Outer)
{
    return tube(outer, outer - Thick, height);
}

// The same, shifted by `by` and up by `up`.
TriangleMesh moved(TriangleMesh mesh, const Vec2d &by, const double up = 0.)
{
    mesh.translate(float(by.x()), float(by.y()), float(up));
    return mesh;
}

TriangleMesh together(std::initializer_list<TriangleMesh> parts)
{
    indexed_triangle_set its;
    for (const TriangleMesh &part : parts)
        its_merge(its, part.its);
    return TriangleMesh{its};
}

std::string named(const std::optional<Stop> &stop)
{
    return stop ? Slic3r::GCode::JoinedPath::name_of(*stop) : "joined";
}

// A prepared print and what the export would plan of it, with 'Join layers' as the export asks it.
struct Chained
{
    std::unique_ptr<Sliced> sliced;
    Seams::Placer placer;
    Planner planner;
    Joins joins;

    const Print &print() const { return sliced->print; }
    const PrintObject &object() const { return *print().objects().front(); }
    std::size_t layers() const { return object().layers().size(); }
    const Layer &layer(const std::size_t i) const { return *object().layers()[i]; }
    const Route *route(const std::size_t i) const { return route_of(print(), planner, i); }
    const ClimbOutcome *outcome(const std::size_t i) const { return planner.climb_of(layer(i)); }
    std::optional<Stop> stop(const std::size_t i) const
    {
        const ClimbOutcome *of{outcome(i)};
        return of == nullptr ? std::nullopt : of->stop;
    }
    bool joined(const std::size_t i) const
    {
        const ClimbOutcome *of{outcome(i)};
        return of != nullptr && !of->stop;
    }
    const GCode::PrintOrder3D::Count &count() const { return joins.counts().at(&object()); }
};

std::unique_ptr<Chained> planned(std::unique_ptr<Sliced> sliced,
    const Slic3r::GCode::JoinedPath::Planners &before = {})
{
    auto result{std::make_unique<Chained>()};
    result->sliced = std::move(sliced);
    const Print &print{result->sliced->print};
    result->placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
    result->joins.init(print, before);
    result->planner.init(print, result->placer, print.config(), []() {},
        [&joins = result->joins](const PrintObject &object, const std::size_t index) {
            return joins.climb_stop(object, index);
        });
    result->joins.take(result->planner);
    return result;
}

std::unique_ptr<Chained> planned(const Items &items, TriangleMesh mesh, const Change &change = {},
    const unsigned copies = 1)
{
    return planned(processed(items, std::move(mesh), change, copies));
}

Vec2d first_of(const GCode::SmoothPath &path) { return unscaled(path.front().path.front().point); }
Vec2d last_of(const GCode::SmoothPath &path) { return unscaled(path.back().path.back().point); }

// The two paths lay the same, point for point.
bool same_path(const GCode::SmoothPath &a, const GCode::SmoothPath &b)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const auto &x{a[i]}, &y{b[i]};
        if (!(x.path_attributes.role == y.path_attributes.role) ||
            x.path_attributes.mm3_per_mm != y.path_attributes.mm3_per_mm || x.path.size() != y.path.size())
            return false;
        for (std::size_t k = 0; k < x.path.size(); ++k)
            if (x.path[k].point != y.path[k].point || x.path[k].e_fraction != y.path[k].e_fraction ||
                x.path[k].height_fraction != y.path[k].height_fraction)
                return false;
    }
    return true;
}

// The loops of the thin wall of a layer, the hole's first.
std::vector<const ExtrusionLoop *> wall_of(const Chained &of, const std::size_t i)
{
    const WallSearch search{find_thin_walls(of.object(), i, of.placer)};
    REQUIRE(search.walls.size() == 1);
    return search.walls.front().loops;
}

LoopLine line_of(const ExtrusionLoop &loop, const bool clockwise)
{
    std::vector<Vec2d> points;
    std::vector<ExtrusionAttributes> attributes;
    for (const ExtrusionPath &path : loop.paths)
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

// Where RESULTS-01 puts the seam of layer i on the end of the layer below.
Vec2d wanted_seam(const Chained &of, const std::size_t i)
{
    const Route *below{of.route(i - 1)};
    REQUIRE(below != nullptr);
    REQUIRE(below->end_inside);
    std::vector<LoopLine> lines;
    for (const ExtrusionLoop *loop : wall_of(of, i))
        lines.push_back(line_of(*loop, below->end_inside->clockwise));
    Shape shape{5., 2.5, 5., 0.5, 12.};
    shape.tuning = choice_from(of.layer(i).regions().front()->region().config()).tuning;
    const std::optional<Vec2d> place{inside_seam(*below->end_inside, lines, shape)};
    REQUIRE(place);
    return *place;
}

// Layer i starts where layer i - 1 ends, and has its seam at its place.
void check_joined(const Chained &of, const std::size_t i)
{
    INFO("layer " << i);
    REQUIRE(of.outcome(i) != nullptr);
    INFO((of.stop(i) ? Slic3r::GCode::JoinedPath::name_of(*of.stop(i)) : "joined"));
    CHECK(of.joined(i));
    CHECK(of.outcome(i)->inside);
    const Route *route{of.route(i)}, *below{of.route(i - 1)};
    REQUIRE(route != nullptr);
    REQUIRE(below != nullptr);
    CHECK(route->climbs);
    CHECK(route->climbs_after == PrintedLast::Wall);
    CHECK(route->steepest_climb > 0.);
    REQUIRE(below->end_inside);
    REQUIRE_FALSE(below->tail.empty());
    // The layer below ends at its B, where this one begins; its tail goes on from there to P.
    CHECK((last_of(below->path) - below->end_inside->b).norm() < 0.01);
    CHECK((first_of(route->path) - below->end_inside->b).norm() < 0.01);
    CHECK((first_of(below->tail) - below->end_inside->b).norm() < 0.01);
    CHECK((last_of(below->tail) - below->end_inside->p).norm() < 0.01);
    REQUIRE(route->seam);
    CHECK((*route->seam - wanted_seam(of, i)).norm() <= HoldSame);
}

// The path of layer i is the one it has without the method, and its start is not moved.
void check_today(const Chained &of, const Chained &today, const std::size_t i)
{
    INFO("layer " << i);
    const Route *route{of.route(i)}, *as_today{today.route(i)};
    REQUIRE((route != nullptr) == (as_today != nullptr));
    if (route == nullptr)
        return;
    CHECK_FALSE(route->climbs);
    REQUIRE(route->seam.has_value() == as_today->seam.has_value());
    if (route->seam)
        CHECK((*route->seam - *as_today->seam).norm() < 1e-6);
    // The end may have gone to the layer above: what is left begins as today's does.
    if (route->tail.empty()) {
        CHECK(same_path(route->path, as_today->path));
    } else {
        CHECK(first_of(route->path) == first_of(as_today->path));
        CHECK(last_of(route->tail) == last_of(as_today->path));
    }
}

// Every change above the first is joined but those in `stops`; a stopped layer has today's path.
void check_chain(const Chained &of, const Chained &today, const std::map<std::size_t, Stop> &stops)
{
    for (std::size_t i = 1; i < of.layers(); ++i) {
        INFO("layer " << i);
        const auto stop{stops.find(i)};
        if (stop == stops.end()) {
            check_joined(of, i);
            continue;
        }
        REQUIRE(of.stop(i).has_value());
        CHECK(named(*of.stop(i)) == named(stop->second));
        check_today(of, today, i);
    }
}

// The same print planned without the method.
std::unique_ptr<Chained> without(const Items &items, const TriangleMesh &mesh, const Change &change = {},
    const unsigned copies = 1)
{
    const std::function<bool(const PrintRegionConfig &)> method{choose_inside_climb_for_test};
    choose_inside_climb_for_test = {};
    auto result{planned(items, mesh, change, copies)};
    choose_inside_climb_for_test = method;
    return result;
}

} // namespace

TEST_CASE("Inside chain: each layer of a thin wall starts where the one below ended", "[Routes][InsideChain]")
{
    const Method method;
    for (const std::string join : {"0", "1"}) {
        INFO("join where the infill starts " << join);
        const Items items{thin({{"continuous_route_join_at_infill", join}})};
        const auto chain{planned(items, ring())};
        const auto today{without(items, ring())};
        REQUIRE(chain->layers() == 15);
        // The wall the bead model reads.
        const std::vector<const ExtrusionLoop *> wall{wall_of(*chain, 5)};
        REQUIRE(wall.size() == 3);
        INFO("widths " << wall[0]->paths.front().width() << " " << wall[1]->paths.front().width() << " "
                       << wall[2]->paths.front().width());
        check_chain(*chain, *today, {{1, Stop::FirstOrLast}});
        CHECK(chain->count().joined == chain->layers() - 2);
        CHECK(chain->count().inside == chain->layers() - 2);
        CHECK(chain->count().climbed == 0);
        CHECK(chain->count().stops.at(Stop::FirstOrLast) == 1);
        // Not told as held seams.
        const Report &report{only_report(chain->planner, &chain->object())};
        CHECK_FALSE(report.held.mm > 0.);
        CHECK(report.hold_failed.empty());
    }
}

TEST_CASE("Inside chain: a start which cannot be joined is not moved", "[Routes][InsideChain]")
{
    const Method method;
    SECTION("the seam move limit allows no move") {
        const Items items{thin({{"continuous_route_max_seam_move", "0.01"}})};
        const auto chain{planned(items, ring())};
        const auto today{without(items, ring())};
        std::map<std::size_t, Stop> stops{{1, Stop::FirstOrLast}};
        for (std::size_t i = 2; i < chain->layers(); ++i)
            stops[i] = Stop::SeamLimit;
        check_chain(*chain, *today, stops);
        CHECK(chain->count().joined == 0);
    }
    SECTION("the method off") {
        choose_inside_climb_for_test = {};
        const auto chain{planned(thin(), ring())};
        for (std::size_t i = 1; i < chain->layers(); ++i) {
            CHECK_FALSE(chain->joined(i));
            CHECK(chain->outcome(i) == nullptr);
            CHECK(chain->route(i)->tail.empty());
        }
        CHECK(chain->count().stops.at(Stop::NoInfillBelow) == chain->layers() - 1);
    }
}

TEST_CASE("Inside chain: the stops known without a path", "[Routes][InsideChain]")
{
    const Method method;
    const auto first{std::pair{std::size_t{1}, Stop::FirstOrLast}};

    SECTION("the topmost layer has no crossing") {
        const Items items{thin({{"top_one_perimeter_type", "topmost"}})};
        const auto chain{planned(items, ring())};
        const std::size_t top{chain->layers() - 1};
        CHECK(named(chain->stop(top)) == named(Stop::NoLowStart));
        CHECK(chain->outcome(top)->unfit == CrossingUnfit::NotOneInternal);
        check_joined(*chain, top - 1);
        CHECK(chain->route(top - 1)->tail.empty());
    }
    SECTION("two parts on a layer") {
        const TriangleMesh two{together({ring(), moved(ring(), {40., 0.})})};
        const auto chain{planned(thin(), two)};
        CHECK(chain->count().joined == 0);
        CHECK(chain->count().stops.at(Stop::OtherPart) == chain->layers() - 2);
        for (std::size_t i = 2; i < chain->layers(); ++i)
            CHECK(named(chain->stop(i)) == named(Stop::OtherPart));
    }
    SECTION("two copies printed layer by layer") {
        const auto chain{planned(thin(), ring(), {}, 2)};
        CHECK(chain->count().joined == 0);
        CHECK(chain->count().stops.at(Stop::OtherFirst) == chain->layers() - 2);
    }
    SECTION("another planner orders a line") {
        struct OneLayer : Slic3r::GCode::JoinedPath::Planner
        {
            const ExtrusionEntity *line{nullptr};
            bool orders(const ExtrusionEntity *entity) const override { return entity == line; }
            std::optional<Slic3r::GCode::JoinedPath::LayerPath> plan(const Layer &, std::size_t,
                const std::vector<Slic3r::GCode::ExtrusionOrder::SliceExtrusions> &) override
            {
                return std::nullopt;
            }
        } taking;
        auto sliced{processed(thin(), ring())};
        const Layer &fifth{*sliced->print.objects().front()->layers()[5]};
        const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(
            fifth.regions().front()->perimeters().entities.front())};
        taking.line = island->entities.front();
        const auto chain{planned(std::move(sliced), Slic3r::GCode::JoinedPath::Planners{{&taking}})};
        CHECK(named(chain->stop(5)) == named(Stop::OrderRule));
        CHECK(named(chain->stop(6)) == named(Stop::OrderRule));
        check_joined(*chain, 4);
        check_joined(*chain, 7);
    }
    SECTION("a skirt") {
        const Items items{thin({{"skirts", "1"}, {"skirt_height", "4"}})};
        const auto chain{planned(items, ring())};
        const auto today{without(items, ring())};
        check_chain(*chain, *today, {first, {2, Stop::Skirt}, {3, Stop::Skirt}});
    }
    SECTION("ironing") {
        const Items items{thin({{"ironing", "1"}, {"ironing_type", "top"}, {"top_solid_layers", "1"}})};
        const TriangleMesh lidded{together({ring(2.), moved(make_cylinder(Outer, 0.2), {0., 0.}, 2.)})};
        const auto chain{planned(items, lidded)};
        const std::size_t lid{chain->layers() - 1};
        CHECK(named(chain->stop(lid)) == named(Stop::Ironing));
    }
    SECTION("support inside the wall") {
        const Items items{thin({{"support_material", "1"}, {"support_material_auto", "1"},
            {"dont_support_bridges", "0"}})};
        const TriangleMesh lidded{together({ring(2.), moved(make_cylinder(Outer, 0.4), {0., 0.}, 2.)})};
        const auto chain{planned(items, lidded)};
        std::size_t stopped{0}, joined{0};
        for (std::size_t i = 2; i + 2 < chain->layers(); ++i) {
            INFO("layer " << i);
            // Support printed between the two layers: its layers have heights of their own.
            const auto &support{chain->object().support_layers()};
            const bool between{std::any_of(support.begin(), support.end(), [&](const SupportLayer *layer) {
                return layer->print_z > chain->layer(i - 1).print_z + EPSILON &&
                    layer->print_z < chain->layer(i).print_z + EPSILON;
            })};
            ++(between ? stopped : joined);
            CHECK(named(chain->stop(i)) == (between ? named(Stop::Support) : "joined"));
            CHECK(chain->joined(i) != between);
        }
        CHECK(stopped > 0);
        CHECK(joined > 0);
    }
    SECTION("a pause between two layers") {
        const Change pause{[](ModelObject &object) {
            object.get_model()->custom_gcode_per_print_z().gcodes.push_back(
                {1.2, CustomGCode::PausePrint, 1, "", ""});
        }};
        const auto chain{planned(thin(), ring(), pause)};
        const auto today{without(thin(), ring(), pause)};
        check_chain(*chain, *today, {first, {5, Stop::CustomGcode}});
    }
    SECTION("layer change G-code which waits") {
        const Items items{thin({{"layer_gcode", "M400"}})};
        const auto chain{planned(items, ring())};
        CHECK(chain->count().joined == 0);
        for (std::size_t i = 2; i < chain->layers(); ++i)
            CHECK(named(chain->stop(i)) == named(Stop::CustomGcode));
    }
    SECTION("a temperature which is waited for") {
        const Items items{thin({{"enable_temperature_offsets", "1"}, {"temperature_offset_layers", "skip_topmost"},
            {"temperature_wait_for_region_change", "1"}, {"first_internal_perimeter_temperature_offset", "5"},
            {"second_internal_perimeter_temperature_offset", "5"}, {"perimeter_temperature_offset", "5"}})};
        const auto chain{planned(items, ring())};
        const auto today{without(items, ring())};
        check_chain(*chain, *today, {first, {chain->layers() - 1, Stop::TemperatureWait}});
    }
    SECTION("the wall moves sideways") {
        const TriangleMesh stepped{
            together({ring(1.6), moved(tube(Outer + 0.15, Outer - Thick + 0.15, 1.4), {0., 0.}, 1.6)})};
        const auto chain{planned(thin(), stepped)};
        const auto today{without(thin(), stepped)};
        check_chain(*chain, *today, {first, {8, Stop::WallMoved}});
    }
    SECTION("the method is not chosen on both layers") {
        const Method outside{[](const PrintRegionConfig &region) { return region.perimeter_speed.value != 44.; }};
        const Change ranged{[](ModelObject &object) {
            ModelConfig &config{object.layer_config_ranges[{1.0, 2.0}]};
            config.set_deserialize_strict("layer_height", "0.2");
            config.set_deserialize_strict("perimeter_speed", "44");
        }};
        const auto chain{planned(thin(), ring(), ranged)};
        CHECK(named(chain->stop(5)) == named(Stop::RangeBorder));
        check_joined(*chain, 4);
        for (std::size_t i = 6; i < 10; ++i)
            CHECK_FALSE(chain->joined(i));
        CHECK(named(chain->stop(10)) == named(Stop::RangeBorder));
        check_joined(*chain, 11);
    }
}

TEST_CASE("Inside chain: paint and the seam move limit stop a change", "[Routes][InsideChain]")
{
    const Method method;
    SECTION("a painted seam on the outer face") {
        const Items items{thin()};
        auto sliced{painted_where(items, ring(), TriangleStateType::ENFORCER,
            [](const Vec2d &middle) { return middle.x() > Outer - 0.5 && std::abs(middle.y()) < 0.6; })};
        const auto chain{planned(std::move(sliced))};
        for (std::size_t i = 2; i < chain->layers(); ++i) {
            CHECK(named(chain->stop(i)) == named(Stop::PaintedSeam));
            CHECK_FALSE(chain->route(i)->climbs);
            CHECK(chain->route(i - 1)->tail.empty());
        }
    }
    SECTION("a place painted as no seam") {
        const Items items{thin({{"seam_position", "rear"}})};
        // Ahead of where the second change of a chain from the rear would start, within its crossing's joints only.
        const auto blocker = [](const Vec2d &middle) {
            return middle.x() > 12. && middle.y() < -2. && middle.y() > -6.;
        };
        auto sliced{painted_where(items, ring(), TriangleStateType::BLOCKER, blocker)};
        const auto chain{planned(std::move(sliced))};
        choose_inside_climb_for_test = {};
        const auto today{planned(painted_where(items, ring(), TriangleStateType::BLOCKER, blocker))};
        std::size_t painted{0}, joined{0};
        for (std::size_t i = 2; i < chain->layers(); ++i) {
            INFO("layer " << i);
            if (chain->joined(i)) {
                ++joined;
                REQUIRE(chain->route(i)->seam);
                const Vec2d seam{*chain->route(i)->seam};
                CHECK_FALSE((seam.x() > 12.5 && seam.y() < -2.5 && seam.y() > -5.5));
            } else {
                ++painted;
                CHECK(named(chain->stop(i)) == named(Stop::PaintedSeam));
                CHECK(chain->route(i - 1)->tail.empty());
                check_today(*chain, *today, i);
            }
        }
        CHECK(painted > 0);
        CHECK(joined > 0);
    }
    SECTION("the seam move limit") {
        const Items items{thin({{"continuous_route_max_seam_move", "45"}})};
        const auto chain{planned(items, ring(6.))};
        const auto today{without(items, ring(6.))};
        std::size_t stopped{0}, joined{0};
        for (std::size_t i = 2; i < chain->layers(); ++i) {
            INFO("layer " << i);
            if (chain->joined(i)) {
                ++joined;
                check_joined(*chain, i);
            } else {
                ++stopped;
                CHECK(named(chain->stop(i)) == named(Stop::SeamLimit));
                check_today(*chain, *today, i);
                // The layer below is whole where the chain breaks.
                CHECK(chain->route(i - 1)->tail.empty());
            }
        }
        CHECK(stopped > 0);
        CHECK(joined > stopped);
    }
}

TEST_CASE("Inside chain: the stops found on the path", "[Routes][InsideChain]")
{
    const Method method;
    const auto all_stopped = [](const Chained &chain, const Stop why) {
        CHECK(chain.count().joined == 0);
        for (std::size_t i = 2; i < chain.layers(); ++i) {
            INFO("layer " << i);
            CHECK(named(chain.stop(i)) == named(why));
            REQUIRE(chain.route(i - 1) != nullptr);
            CHECK(chain.route(i - 1)->tail.empty());
        }
    };
    SECTION("lines wider than the bead model has read") {
        const Items items{thin({{"external_perimeter_extrusion_width", "0.52"}})};
        const TriangleMesh wide{tube(Outer, Outer - 1.5, 3.)};
        const auto chain{planned(items, wide)};
        const auto today{without(items, wide)};
        all_stopped(*chain, Stop::NoResultForJoin);
        for (std::size_t i = 1; i < chain->layers(); ++i)
            check_today(*chain, *today, i);
    }
    SECTION("a lap too short for the joints") {
        const auto chain{planned(thin(), ring(2., 5.5))};
        all_stopped(*chain, Stop::ShortLoop);
    }
    SECTION("less plastic than the minimum joint flow") {
        const Items items{thin({{"continuous_route_min_joint_flow", "150%"}})};
        const auto chain{planned(items, ring())};
        const auto today{without(items, ring())};
        all_stopped(*chain, Stop::ThinFlow);
        for (std::size_t i = 1; i < chain->layers(); ++i)
            check_today(*chain, *today, i);
    }
    SECTION("over air") {
        auto sliced{processed(thin(), ring())};
        const Layer &fifth{*sliced->print.objects().front()->layers()[5]};
        const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(
            fifth.regions().front()->perimeters().entities.front())};
        for (const ExtrusionEntity *line : island->entities)
            if (auto *loop{dynamic_cast<ExtrusionLoop *>(const_cast<ExtrusionEntity *>(line))};
                loop != nullptr && !loop->role().is_external_perimeter())
                for (ExtrusionPath &path : loop->paths) {
                    ExtrusionAttributes attributes{path.attributes()};
                    attributes.role = ExtrusionRole::OverhangPerimeter;
                    path = ExtrusionPath{path.polyline, attributes};
                }
        const auto chain{planned(std::move(sliced))};
        CHECK(named(chain->stop(5)) == named(Stop::OverAir));
    }
}

TEST_CASE("Inside chain: a start which would lie on a corner is not moved", "[Routes][InsideChain]")
{
    const Method method;
    const TriangleMesh edged{tube(Outer, Outer - Thick, 4., 12)};
    const auto chain{planned(thin(), edged)};
    const auto today{without(thin(), edged)};
    for (std::size_t i = 2; i < chain->layers(); ++i) {
        INFO("layer " << i);
        CHECK(named(chain->stop(i)) == named(Stop::NoLowStart));
        CHECK(chain->outcome(i)->unfit == CrossingUnfit::Corner);
        check_today(*chain, *today, i);
        CHECK(chain->route(i - 1)->tail.empty());
    }
}

TEST_CASE("Inside chain: a leaning wall with facets is joined at its place", "[Routes][InsideChain]")
{
    const Method method;
    // 0.03 mm a layer, as the owner's pot leans, on 24 sides.
    TriangleMesh leaning{ring(4.)};
    {
        indexed_triangle_set its{tube(Outer, Outer - Thick, 4., 24).its};
        for (stl_vertex &vertex : its.vertices) {
            const float radius{vertex.head<2>().norm()};
            vertex.head<2>() *= (radius + 0.15f * vertex.z()) / radius;
        }
        leaning = TriangleMesh{its};
    }
    const auto chain{planned(thin(), leaning)};
    const auto today{without(thin(), leaning)};
    check_chain(*chain, *today, {{1, Stop::FirstOrLast}});
}

TEST_CASE("Inside chain: the seam settings place only where a chain begins", "[Routes][InsideChain]")
{
    const Method method;
    std::map<std::string, std::vector<double>> ways;
    for (const std::string seam : {"nearest", "aligned", "rear", "rotating"}) {
        INFO(seam);
        const Items items{thin({{"seam_position", seam}})};
        const auto chain{planned(items, ring())};
        const auto today{without(items, ring())};
        REQUIRE(chain->route(1)->seam);
        REQUIRE(today->route(1)->seam);
        CHECK((*chain->route(1)->seam - *today->route(1)->seam).norm() < 1e-6);
        const double radius{chain->route(1)->seam->norm()};
        for (std::size_t i = 2; i < chain->layers(); ++i) {
            check_joined(*chain, i);
            const Vec2d a{*chain->route(i - 1)->seam}, b{*chain->route(i)->seam};
            ways[seam].push_back(radius * std::abs(std::remainder(
                std::atan2(b.y(), b.x()) - std::atan2(a.y(), a.x()), 2. * PI)));
        }
    }
    for (const auto &[seam, way] : ways) {
        INFO(seam);
        REQUIRE(way.size() == ways.at("aligned").size());
        for (std::size_t i = 0; i < way.size(); ++i)
            CHECK(way[i] == Approx(ways.at("aligned")[i]).margin(1.));
    }
}

TEST_CASE("Inside chain: one thread and four give the same routes", "[Routes][InsideChain]")
{
    const Method method;
    const auto one = [&]() {
        const tbb::global_control threads{tbb::global_control::max_allowed_parallelism, 1};
        return planned(thin(), ring());
    }();
    const auto four = [&]() {
        const tbb::global_control threads{tbb::global_control::max_allowed_parallelism, 4};
        return planned(thin(), ring());
    }();
    for (std::size_t i = 1; i < one->layers(); ++i) {
        INFO("layer " << i);
        CHECK(same_path(one->route(i)->path, four->route(i)->path));
        CHECK(same_path(one->route(i)->tail, four->route(i)->tail));
        CHECK(one->stop(i) == four->stop(i));
    }
}

// Audit 078, finding 16.
TEST_CASE("Inside chain: an object with held seams and chains", "[Routes][InsideChain]")
{
    const Method method{[](const PrintRegionConfig &region) { return region.perimeter_speed.value != 44.; }};
    // Layers 6 to 10 are outside the method: the range's settings hold there.
    const auto ranged = [](const std::string &without_infill) {
        return [without_infill](ModelObject &object) {
            ModelConfig &config{object.layer_config_ranges[{1.2, 2.2}]};
            config.set_deserialize_strict("layer_height", "0.2");
            config.set_deserialize_strict("perimeter_speed", "44");
            config.set_deserialize_strict("continuous_route_seam_without_infill", without_infill);
        };
    };
    SECTION("a held layer above a chain takes the chain's last seam") {
        const Items items{thin({{"continuous_route_join_at_infill", "1"}})};
        const auto chain{planned(items, ring(), ranged("layer_below"))};
        REQUIRE(chain->joined(5));
        for (std::size_t i = 6; i < 10; ++i) {
            INFO("layer " << i);
            CHECK_FALSE(chain->joined(i));
            REQUIRE(chain->route(i)->seam);
            CHECK((*chain->route(i)->seam - *chain->route(5)->seam).norm() <= HoldWarnDistance);
        }
        // The chain below is not held: it begins at the seam of the setting and moves on.
        CHECK((*chain->route(5)->seam - *chain->route(1)->seam).norm() > 5.);
    }
    SECTION("the layer above a chain knows where the nozzle is") {
        const Items items{thin({{"continuous_route_join_at_infill", "1"}})};
        const auto chain{planned(items, ring(), ranged("nozzle_arrival"))};
        REQUIRE(chain->joined(5));
        const Route *top{chain->route(5)}, *above{chain->route(6)};
        REQUIRE(above != nullptr);
        CHECK((first_of(above->path) - last_of(top->path)).norm() < 2.);
    }
}

// The five places which read HeldSeam::only_joined, each by itself, in a print without the method.
TEST_CASE("Inside chain: a seam held only for a change is put at its place or nowhere", "[Routes][InsideChain]")
{
    const Items items{thin({{"continuous_route_join_at_infill", "1"}, {"seam_position", "rear"}})};
    struct Hook
    {
        explicit Hook(std::function<void(const PrintObject &, std::size_t, HeldSeams &)> hook)
        {
            Planner::change_held_for_test = std::move(hook);
        }
        ~Hook() { Planner::change_held_for_test = {}; }
    };
    const auto external_of = [](const PrintObject &object, const std::size_t i) {
        for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection *>(
                 object.layers()[i]->regions().front()->perimeters().entities.front())->entities)
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                loop != nullptr && loop->role().is_external_perimeter() && loop->is_counter_clockwise())
                return loop;
        return static_cast<const ExtrusionLoop *>(nullptr);
    };
    const auto held_at = [&external_of](const std::vector<Vec2d> &tries, const bool only_joined) {
        return [&external_of, tries, only_joined](const PrintObject &object, const std::size_t i, HeldSeams &held) {
            if (i != 5)
                return;
            HeldSeam &of{held[external_of(object, i)]};
            of.place = tries.front();
            of.tries = tries;
            of.only_joined = only_joined;
        };
    };
    const auto today{planned(items, ring())};
    const Vec2d set{*today->route(5)->seam};
    const Vec2d elsewhere{-set};

    // Where the crossing order fits, the seam is put there, and it is not told as held.
    {
        const Hook hook{held_at({elsewhere}, true)};
        const auto at{planned(items, ring())};
        CHECK((*at->route(5)->seam - elsewhere).norm() < HoldSame);
        CHECK(only_report(at->planner, &at->object()).held.layers == 0);
    }
    {
        const Hook hook{held_at({elsewhere}, false)};
        const auto at{planned(items, ring())};
        CHECK(only_report(at->planner, &at->object()).held.layers == 1);
    }
    // With the hole's line painted as no place for a seam there, the path at that place keeps the hole last: no
    // crossing, and it is refused. Not tried beside it, and not told as failed.
    const auto blocker = [&elsewhere](const Vec2d &middle) { return (middle - elsewhere).norm() < 3.; };
    const auto blocked_print = [&]() { return painted_where(items, ring(), TriangleStateType::BLOCKER, blocker); };
    const auto blocked_today{planned(blocked_print())};
    {
        const Hook hook{held_at({elsewhere, set}, true)};
        const auto at{planned(blocked_print())};
        CHECK(same_path(at->route(5)->path, blocked_today->route(5)->path));
        const Report &report{only_report(at->planner, &at->object())};
        CHECK(report.hold_failed.empty());
        CHECK(report.held.layers == 0);
    }
    // A wall which has no path keeps its own start: it is not started at the place. One so small that it has none,
    // in an object which holds seams and has the method on other layers: there the hook reaches such a wall.
    const Method method{[](const PrintRegionConfig &region) { return region.perimeter_speed.value == 44.; }};
    const Change ranged{[](ModelObject &object) {
        ModelConfig &config{object.layer_config_ranges[{2.0, 2.4}]};
        config.set_deserialize_strict("layer_height", "0.2");
        config.set_deserialize_strict("perimeter_speed", "44");
    }};
    Items holding{items};
    holding.emplace_back("continuous_route_seam_without_infill", "layer_below");
    for (const bool only_joined : {false, true}) {
        INFO("only joined " << only_joined);
        const Hook hook{held_at({Vec2d{0., -3.}}, only_joined)};
        const auto at{planned(holding, ring(3., 3.), ranged)};
        REQUIRE(at->route(5) == nullptr);
        CHECK((at->planner.held_start(external_of(at->object(), 5)) != nullptr) == !only_joined);
    }
}

// A project of the owner, not part of the repository: INSIDE_3MF names a copy without post_process. Its time to plan
// and to export, and what becomes of its layer changes, without the method and with it.
TEST_CASE("Inside chain: time and stops on a project", "[.][InsideTiming]")
{
    const char *path{std::getenv("INSIDE_3MF")};
    if (path == nullptr)
        SKIP("INSIDE_3MF is not set");
    using Clock = std::chrono::steady_clock;
    const auto seconds = [](const Clock::time_point from) {
        return std::chrono::duration<double>(Clock::now() - from).count();
    };

    for (const bool chosen : {false, true}) {
        std::optional<Method> method;
        if (chosen)
            method.emplace();
        auto sliced{std::make_unique<Sliced>()};
        ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
        boost::optional<Semver> version;
        REQUIRE(load_3mf(path, sliced->config, context, &sliced->model, false, version));
        for (const std::string &script : sliced->config.option<ConfigOptionStrings>("post_process", true)->values)
            REQUIRE(script.empty());
        Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
        const Clock::time_point processing{Clock::now()};
        sliced->print.process();
        const double processed_in{seconds(processing)};
        const Clock::time_point planning{Clock::now()};
        const auto of{planned(std::move(sliced))};
        std::cout << "method " << chosen << ": process " << processed_in << " s, plan " << seconds(planning) << " s\n";
        for (const auto &[object, count] : of->joins.counts()) {
            std::cout << "  " << object->model_object()->name << ": " << object->layers().size() << " layers, joined "
                      << count.joined << ", from the infill " << count.climbed << ", inside " << count.inside << "\n";
            for (const auto &[why, number] : count.stops)
                std::cout << "    " << Slic3r::GCode::JoinedPath::name_of(why) << " x" << number << "\n";
            std::optional<std::string> last;
            for (std::size_t i = 1; i < object->layers().size(); ++i) {
                const Layer &layer{*object->layers()[i]};
                const ClimbOutcome *outcome{of->planner.climb_of(layer)};
                const std::string what{outcome == nullptr ? "-" :
                        named(outcome->stop) + (outcome->inside ? " (inside)" : "") +
                        (outcome->unfit ? " unfit " + std::to_string(int(*outcome->unfit)) : "")};
                if (what != last) {
                    std::cout << "    from z " << layer.print_z << ": " << what << "\n";
                    last = what;
                }
            }
        }
        const Clock::time_point exporting{Clock::now()};
        const std::string gcode{Test::gcode(of->sliced->print)};
        std::cout << "  export " << seconds(exporting) << " s, " << gcode.size() << " bytes\n";
    }
}

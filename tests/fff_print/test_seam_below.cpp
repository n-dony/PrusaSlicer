// Continuous routes: the seam on layers without infill is the same as on the layer below.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <boost/algorithm/string/predicate.hpp>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <oneapi/tbb/global_control.h>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/SeamBelow.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using namespace RouteTest::Parts;
using Catch::Approx;

namespace {

constexpr double Width{0.45};
const double Unlimited{std::numeric_limits<double>::infinity()};

using MmPoints = std::vector<Vec2d>;

MmPoints circle(const double radius, const bool clockwise = false, const Vec2d &centre = Vec2d::Zero(),
    const int segments = 360)
{
    MmPoints points;
    for (int i = 0; i < segments; ++i) {
        const double angle{(clockwise ? -2. : 2.) * PI * i / segments};
        points.emplace_back(centre + radius * Vec2d{std::cos(angle), std::sin(angle)});
    }
    return points;
}

MmPoints rectangle(const double x0, const double y0, const double x1, const double y1)
{
    return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
}

// The outer lines of one layer. Copies share the loops, to which `lines` point.
struct Walls
{
    std::vector<std::shared_ptr<ExtrusionLoop>> loops;
    std::vector<OuterLine> lines;

    Walls &add(MmPoints points, const bool hole = false)
    {
        points.push_back(points.front());
        Polyline polyline;
        for (const Vec2d &point : points)
            polyline.points.emplace_back(Point::new_scale(point.x(), point.y()));
        loops.push_back(std::make_shared<ExtrusionLoop>(ExtrusionPath{std::move(polyline),
            ExtrusionAttributes{ExtrusionRole::ExternalPerimeter, ExtrusionFlow{0.08, float(Width), 0.2f}}}));
        lines.push_back({loops.back().get(), hole, Width});
        return *this;
    }
};

std::vector<Held> held(const Walls &above, const Walls &below, const std::vector<std::optional<Vec2d>> &seams)
{
    return held_places(above.lines, below.lines, overlapping(above.lines, below.lines), seams);
}

bool near(const std::optional<Vec2d> &place, const Vec2d &to, const double margin = 0.01)
{
    return place && (*place - to).norm() <= margin;
}

Vec2d on_circle(const double radius, const double angle, const Vec2d &centre = Vec2d::Zero())
{
    return centre + radius * Vec2d{std::cos(angle), std::sin(angle)};
}

// A square of 25 mm side from the origin, anticlockwise: its length is 100 mm and arc 0 is at the origin.
LoopLine square_line()
{
    const MmPoints points{{0., 0.}, {25., 0.}, {25., 25.}, {0., 25.}, {0., 0.}};
    return make_loop_line(points,
        std::vector<ExtrusionAttributes>(4,
            ExtrusionAttributes{ExtrusionRole::ExternalPerimeter, ExtrusionFlow{0.08, float(Width), 0.2f}}));
}

void check_arcs(const HeldTries &tries, const std::vector<double> &arcs)
{
    REQUIRE(tries.arcs.size() == arcs.size());
    for (std::size_t i = 0; i < arcs.size(); ++i) {
        INFO("try " << i);
        CHECK(tries.arcs[i] == Approx(arcs[i]).margin(1e-9));
    }
    CHECK_FALSE(tries.blocked);
}

} // namespace

TEST_CASE("Seam below: a wall on itself keeps the place", "[Routes][SeamBelow]")
{
    const Walls below{Walls{}.add(circle(10.))};
    const Vec2d seam{on_circle(10., 1.)};
    const std::vector<Held> same{held(Walls{}.add(circle(10.)), below, {seam})};
    REQUIRE(same.size() == 1);
    CHECK(near(same.front().place, seam));
    CHECK_FALSE(same.front().unknown);

    const std::vector<Held> shifted{held(Walls{}.add(circle(10., false, {0.3, 0.})), below, {seam})};
    REQUIRE(shifted.size() == 1);
    CHECK(near(shifted.front().place, seam, 0.3));
}

TEST_CASE("Seam below: up a cone the seam goes straight", "[Routes][SeamBelow]")
{
    Vec2d seam{on_circle(10., 1.)};
    for (int layer = 1; layer <= 100; ++layer) {
        INFO("layer " << layer);
        const std::vector<Held> up{held(Walls{}.add(circle(10. + 0.1 * layer)),
            Walls{}.add(circle(10. + 0.1 * (layer - 1))), {seam})};
        REQUIRE(up.front().place);
        seam = *up.front().place;
    }
    CHECK(seam.norm() == Approx(20.).margin(0.01));
    CHECK(std::abs(std::remainder(std::atan2(seam.y(), seam.x()) - 1., 2. * PI)) < PI / 180.);
}

TEST_CASE("Seam below: a contour never takes the seam of a hole", "[Routes][SeamBelow]")
{
    // A thin ring: the two lines are one line width apart.
    const Walls ring{Walls{}.add(circle(10.)).add(circle(9.55, true), true)};
    const std::vector<std::optional<Vec2d>> seams{on_circle(10., 1.), on_circle(9.55, -2.)};
    const std::vector<Held> up{held(ring, ring, seams)};
    CHECK(near(up[0].place, *seams[0]));
    CHECK(near(up[1].place, *seams[1]));

    // Only the other kind below: no wall below.
    const std::vector<Held> alone{held(Walls{}.add(circle(10.)), Walls{}.add(circle(9.55, true), true), {seams[1]})};
    CHECK_FALSE(alone.front().place);
    CHECK_FALSE(alone.front().unknown);

    // Two holes beside each other keep their own.
    const Walls holes{Walls{}.add(circle(2., true, {-2.3, 0.}), true).add(circle(2., true, {2.3, 0.}), true)};
    const std::vector<std::optional<Vec2d>> of_holes{on_circle(2., 0., {-2.3, 0.}), on_circle(2., PI, {2.3, 0.})};
    const std::vector<Held> beside{held(holes, holes, of_holes)};
    CHECK(near(beside[0].place, *of_holes[0]));
    CHECK(near(beside[1].place, *of_holes[1]));
}

TEST_CASE("Seam below: an island in a hole takes the island below", "[Routes][SeamBelow]")
{
    // The lines of the ring around it are within reach of the island.
    const Walls below{Walls{}.add(circle(8.)).add(circle(7., true), true).add(circle(5.))};
    // The island is listed first above, the larger part first below.
    const Walls above{Walls{}.add(circle(5.)).add(circle(8.))};
    const std::vector<std::optional<Vec2d>> seams{on_circle(8., 0.), on_circle(7., 1.), on_circle(5., 2.)};
    const std::vector<Held> up{held(above, below, seams)};
    CHECK(near(up[0].place, *seams[2]));
    CHECK(near(up[1].place, *seams[0]));

    // An island which begins here takes nothing from the ring.
    const Walls ring{Walls{}.add(circle(8.)).add(circle(7., true), true)};
    const std::vector<Held> begun{held(above, ring, {seams[0], seams[1]})};
    CHECK_FALSE(begun[0].place);
    CHECK_FALSE(begun[0].unknown);
    CHECK(near(begun[1].place, *seams[0]));
}

TEST_CASE("Seam below: of two parts which merge the larger one decides, a split part keeps it on one side",
    "[Routes][SeamBelow]")
{
    const Walls parts{Walls{}.add(rectangle(-10., -10., 10., 10.)).add(rectangle(12., -4., 20., 4.))};
    const Walls one{
        Walls{}.add({{-10., -10.}, {10., -10.}, {10., -4.}, {20., -4.}, {20., 4.}, {10., 4.}, {10., 10.}, {-10., 10.}})};
    for (const std::vector<std::optional<Vec2d>> &seams :
        {std::vector<std::optional<Vec2d>>{Vec2d{-10., 0.}, Vec2d{20., 0.}},
            std::vector<std::optional<Vec2d>>{Vec2d{-10., 5.}, Vec2d{16., -4.}}}) {
        const std::vector<Held> merged{held(one, parts, seams)};
        CHECK(near(merged.front().place, *seams.front()));
    }

    const Walls whole{Walls{}.add(rectangle(-10., -3., 10., 3.))};
    const Walls halves{Walls{}.add(rectangle(-10., -3., -1., 3.)).add(rectangle(1., -3., 10., 3.))};
    const std::vector<Held> split{held(halves, whole, {Vec2d{-10., 0.}})};
    CHECK(near(split[0].place, Vec2d{-10., 0.}));
    CHECK_FALSE(split[1].place);
    CHECK_FALSE(split[1].unknown);
}

TEST_CASE("Seam below: a new wall far from the seam below takes nothing", "[Routes][SeamBelow]")
{
    // A small tower on a wide base: the seam of the base is 20 mm from it.
    const std::vector<Held> up{held(Walls{}.add(circle(5.)), Walls{}.add(circle(25.)), {Vec2d{25., 0.}})};
    CHECK_FALSE(up.front().place);
    CHECK_FALSE(up.front().unknown);
    // Just within reach.
    const std::vector<Held> close{held(Walls{}.add(circle(25. - HoldReach + 0.01)), Walls{}.add(circle(25.)),
        {Vec2d{25., 0.}})};
    CHECK(close.front().place);
    // Each line above has its own reach: a region can set another one.
    Walls narrow{Walls{}.add(circle(23.))};
    CHECK(held(narrow, Walls{}.add(circle(25.)), {Vec2d{25., 0.}}).front().place);
    narrow.lines.front().reach = 1.;
    CHECK_FALSE(held(narrow, Walls{}.add(circle(25.)), {Vec2d{25., 0.}}).front().place);
}

TEST_CASE("Seam below: a wall below whose seam is not known is told", "[Routes][SeamBelow]")
{
    const Walls two{Walls{}.add(circle(3., false, {-6., 0.})).add(circle(3., false, {6., 0.}))};
    const std::vector<Held> up{held(two, two, {std::nullopt, Vec2d{9., 0.}})};
    CHECK(up[0].unknown);
    CHECK_FALSE(up[0].place);
    CHECK_FALSE(up[1].unknown);
    CHECK(near(up[1].place, Vec2d{9., 0.}));
}

TEST_CASE("Seam below: the order of the lines does not matter", "[Routes][SeamBelow]")
{
    const MmPoints a{circle(20.)}, b{circle(5.)}, c{circle(2., false, {28., 0.})};
    const Walls below{Walls{}.add(a).add(b).add(c)}, turned{Walls{}.add(c).add(b).add(a)};
    const std::vector<std::optional<Vec2d>> seams{on_circle(20., 0.), on_circle(5., 1.), on_circle(2., 2., {28., 0.})};
    const std::vector<Held> up{held(below, below, seams)};
    const std::vector<Held> other{held(turned, turned, {seams[2], seams[1], seams[0]})};
    const std::vector<Held> mixed{held(turned, below, seams)};
    for (std::size_t i = 0; i < 3; ++i) {
        INFO("line " << i);
        CHECK(near(up[i].place, *seams[i]));
        CHECK(near(other[2 - i].place, *seams[i]));
        CHECK(near(mixed[2 - i].place, *seams[i]));
    }
}

TEST_CASE("Seam below: the places of a line which are tried", "[Routes][SeamBelow]")
{
    const LoopLine line{square_line()};
    const auto nowhere = [](double) { return false; };
    SECTION("a free line") { check_arcs(held_tries(line, 10., 0., Unlimited, 5., nowhere), {10., 15., 5.}); }
    SECTION("the place itself is forbidden") {
        const auto there = [](const double at) { return std::abs(std::remainder(at - 10., 100.)) <= 1.2; };
        check_arcs(held_tries(line, 10., 0., Unlimited, 5., there), {12., 17., 7.});
    }
    SECTION("every place is forbidden") {
        const HeldTries tries{held_tries(line, 10., 0., Unlimited, 5., [](double) { return true; })};
        CHECK(tries.arcs.empty());
        CHECK(tries.blocked);
    }
    SECTION("the limit refuses all") {
        const HeldTries tries{held_tries(line, 40., 0., 10., 5., nowhere)};
        CHECK(tries.arcs.empty());
        CHECK_FALSE(tries.blocked);
        CHECK(tries.needed == Approx(35.));
    }
    SECTION("the limit allows one side only") { check_arcs(held_tries(line, 9., 0., 10., 5., nowhere), {9., 4.}); }
    SECTION("the limit counts the shorter way round") {
        check_arcs(held_tries(line, 98., 2., 10., 5., nowhere), {98., 3., 93.});
    }
    SECTION("no limit") {
        check_arcs(held_tries(line, 60., 0., Unlimited, 5., nowhere), {60., 65., 55.});
    }
}

// ---- A path at a held place ----

namespace {

const std::vector<std::string> generators{"classic", "arachne"};
const std::vector<std::string> half_heights{"half_height", "half_height_half_loops"};

// The join on, the seam at the rear and no infill anywhere.
Items bare(const std::string &route, const std::string &generator, const Items &more = {})
{
    Items items{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};
    items.insert(items.end(), more.begin(), more.end());
    return joined(route, generator, true, items);
}

// The point of the loop nearest to the place far out from its middle at `angle`.
Vec2d at_angle(const ExtrusionLoop &loop, const double angle)
{
    const Polygon polygon{loop.polygon()};
    const Vec2d far{unscaled(get_extents(polygon).center()) + 1000. * Vec2d{std::cos(angle), std::sin(angle)}};
    return unscaled(polygon.point_projection(Point::new_scale(far.x(), far.y())));
}

// Holds the seams which `places` gives for the outer lines of each layer, while it lives.
struct Holding
{
    using Places = std::function<std::optional<HeldSeam>(const ExtrusionLoop &, std::size_t layer)>;
    explicit Holding(Places places)
    {
        Planner::change_held_for_test = [places](const PrintObject &object, const std::size_t layer, HeldSeams &held) {
            for (const LayerRegion *region : object.layers()[layer]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                        for (const ExtrusionEntity *line : island->entities)
                            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                                loop != nullptr && GCode::HoleWalls::is_outer_line(*loop))
                                if (const std::optional<HeldSeam> seam{places(*loop, layer)})
                                    held[loop] = *seam;
        };
    }
    ~Holding() { Planner::change_held_for_test = {}; }
};

HeldSeam held_at(const Vec2d &place) { return {place, {place}}; }

// Each path of `after` lays the plastic of that of `before`, within 0.25 %.
void check_same_plastic(const Sliced &before, const Planner &without, const Sliced &after, const Planner &with)
{
    REQUIRE(layers_of(before) == layers_of(after));
    for (std::size_t layer = 1; layer < layers_of(after); ++layer) {
        INFO("layer " << layer);
        const std::vector<const Route *> was{paths_of_layer(before, without, layer)},
            is{paths_of_layer(after, with, layer)};
        REQUIRE(was.size() == is.size());
        for (std::size_t i = 0; i < was.size(); ++i)
            // A link or the ramp takes a little more or less plastic where the line bends: with another seam place,
            // about 0.02 mm3.
            CHECK(volume_of(*is[i]) == Approx(volume_of(*was[i])).epsilon(0.0025));
    }
}

// The lines of the one island of a layer in the order in which they are printed, by their place in the island.
std::vector<std::size_t> printed_order(const Sliced &sliced, const Planner &planner, const std::size_t layer)
{
    std::vector<std::size_t> result;
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                if (const std::vector<PrintedLine> *order{planner.order_of(island)})
                    for (const PrintedLine &line : *order)
                        result.push_back(std::size_t(
                            std::find(island->entities.begin(), island->entities.end(), line.entity) -
                            island->entities.begin()));
    return result;
}

// Two blocks side by side, 2 mm apart.
TriangleMesh two_blocks()
{
    TriangleMesh mesh{make_cube(12., 12., 2.)};
    TriangleMesh other{make_cube(12., 12., 2.)};
    other.translate(14.f, 0.f, 0.f);
    mesh.merge(other);
    return mesh;
}

// A modifier over the right block: no infill there.
void right_block_without_infill(ModelObject &object)
{
    const BoundingBoxf3 bounds{object.raw_mesh_bounding_box()};
    TriangleMesh mesh{make_cube(12.2, 14., 4.)};
    mesh.translate(float(bounds.center().x()), float(bounds.min.y() - 1.), float(bounds.min.z() - 1.));
    ModelVolume *volume{object.add_volume(std::move(mesh), ModelVolumeType::PARAMETER_MODIFIER)};
    volume->config.set_deserialize_strict("fill_density", "0%");
}

bool is_right(const ExtrusionLoop &loop) { return get_extents(loop.polygon()).center().x() > 0; }

const Items crossing_order{{"layer_height", "0.15"}, {"first_layer_height", "0.2"},
    {"continuous_route_thin_wall_order", "crossing"}};

} // namespace

TEST_CASE("Seam below: a path is planned with its seam at the held place", "[Routes][SeamBelow]")
{
    // A tube with two walls, each of its own.
    const auto angle = [](const ExtrusionLoop &loop) { return loop.is_clockwise() ? 2. : -1.; };
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const auto free{slice_mesh(config_with(bare(route, generator)), tube(15., 9., 2.))};
            const Planned without{free->print};
            const Holding holding{[&](const ExtrusionLoop &loop, std::size_t) {
                return std::optional<HeldSeam>{held_at(at_angle(loop, angle(loop)))};
            }};
            const auto held{slice_mesh(config_with(bare(route, generator)), tube(15., 9., 2.))};
            const Planned with{held->print};
            const Vec2d shift{unscaled(held->print.objects().front()->instances().front().shift)};
            const auto joints{external_joints(held->gcode)};
            for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
                INFO("layer " << layer);
                const std::vector<const Route *> paths{paths_of_layer(*held, with.planner, layer)};
                REQUIRE(paths.size() == 2);
                for (const Route *path : paths) {
                    REQUIRE(path->seam);
                    const Vec2d place{at_angle(*path->members.back(), angle(*path->members.back()))};
                    CHECK((*path->seam - place).norm() < 0.05);
                    double nearest{1e9};
                    for (const Vec2d &joint : joints.at(int(layer)))
                        nearest = std::min(nearest, (joint - shift - place).norm());
                    // The outer line of the path begins and ends half a link from the seam.
                    CHECK(nearest < 3.);
                }
            }
            const Report &report{only_report(with.planner, held->print.objects().front())};
            CHECK(report.held.layers == layers_of(*held) - 1);
            // Counted from where the seam setting puts it, which is at the rear.
            CHECK(report.held.mm > 20.);
            CHECK(report.held_off < 0.05);
            CHECK(report.hold_failed.empty());
            CHECK(report.join_moved.layers == 0);
            check_same_plastic(*free, without.planner, *held, with.planner);
        }
}

TEST_CASE("Seam below: two walls of one island are held and keep their order", "[Routes][SeamBelow]")
{
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const auto free{slice_mesh(config_with(bare(route, generator)), framed())};
            const Planned without{free->print};
            const Holding holding{[](const ExtrusionLoop &loop, std::size_t) {
                return std::optional<HeldSeam>{held_at(at_angle(loop, loop.is_clockwise() ? 0.4 : -0.4))};
            }};
            const auto held{slice_mesh(config_with(bare(route, generator)), framed())};
            const Planned with{held->print};
            for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
                INFO("layer " << layer);
                const std::vector<const Route *> paths{paths_of_layer(*held, with.planner, layer)};
                REQUIRE(paths.size() == 2);
                for (const Route *path : paths) {
                    REQUIRE(path->seam);
                    CHECK((*path->seam -
                              at_angle(*path->members.back(), path->members.back()->is_clockwise() ? 0.4 : -0.4))
                              .norm() < 0.05);
                }
                CHECK(printed_order(*held, with.planner, layer) == printed_order(*free, without.planner, layer));
            }
            check_same_plastic(*free, without.planner, *held, with.planner);
        }
}

TEST_CASE("Seam below: beside a held wall an island with infill still joins it", "[Routes][SeamBelow]")
{
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const Items items{joined(route, generator, true, {{"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}})};
            const Holding holding{[](const ExtrusionLoop &loop, std::size_t) {
                return is_right(loop) ? std::optional<HeldSeam>{held_at(at_angle(loop, -0.5 * PI))} : std::nullopt;
            }};
            const auto held{processed(items, two_blocks(), right_block_without_infill)};
            held->gcode = Test::gcode(held->print);
            const Planned with{held->print};
            const auto arrived{arrivals(held->gcode)};
            for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
                INFO("layer " << layer);
                const std::vector<const Route *> paths{paths_of_layer(*held, with.planner, layer)};
                REQUIRE(paths.size() == 2);
                for (const Route *path : paths)
                    if (is_right(*path->members.back())) {
                        REQUIRE(path->seam);
                        CHECK((*path->seam - at_angle(*path->members.back(), -0.5 * PI)).norm() < 0.05);
                    }
                // The walls of the block with infill end where its infill starts.
                REQUIRE(arrived.count(int(layer)) == 1);
                CHECK(arrived.at(int(layer)).back().gap() < 0.9);
            }
            const Report &report{only_report(with.planner, held->print.objects().front())};
            CHECK(report.held.layers == layers_of(*held) - 1);
            CHECK(report.join_moved.layers > 0);
        }
}

TEST_CASE("Seam below: a held wall in one order with an island with infill leaves its join alone",
    "[Routes][SeamBelow]")
{
    // A thin ring without infill 0.15 mm around a thick one: their lines are printed in one order.
    TriangleMesh rings{tube(11.7, 10., 2.)};
    rings.merge(tube(9.85, 5., 2.));
    const auto outer_ring = [](const ExtrusionLoop &loop) {
        return !loop.is_clockwise() && get_extents(loop.polygon()).size().x() > scaled<coord_t>(20.);
    };
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const Items items{joined(route, generator, true, {{"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}})};
            const auto free{slice_mesh(config_with(items), rings)};
            const Planned without{free->print};
            const Holding holding{[&](const ExtrusionLoop &loop, std::size_t) {
                return outer_ring(loop) ? std::optional<HeldSeam>{held_at(at_angle(loop, -0.5 * PI))} : std::nullopt;
            }};
            const auto held{slice_mesh(config_with(items), rings)};
            const Planned with{held->print};
            const std::size_t middle{layers_of(*held) / 2};
            std::vector<const std::vector<PrintedLine> *> orders;
            for (const LayerRegion *region : held->print.objects().front()->layers()[middle]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    orders.push_back(with.planner.order_of(static_cast<const ExtrusionEntityCollection *>(entity)));
            REQUIRE(orders.size() == 2);
            REQUIRE(orders[0] != nullptr);
            REQUIRE(orders[0] == orders[1]);
            const Report &report{only_report(with.planner, held->print.objects().front())},
                &free_report{only_report(without.planner, free->print.objects().front())};
            CHECK(report.held.layers == layers_of(*held) - 1);
            CHECK(report.join_moved.layers == free_report.join_moved.layers);
            CHECK(report.join_apart.layers == free_report.join_apart.layers);
            const auto arrived{arrivals(held->gcode)}, was{arrivals(free->gcode)};
            for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
                INFO("layer " << layer);
                REQUIRE(arrived.count(int(layer)) == 1);
                CHECK(arrived.at(int(layer)).back().gap() ==
                    Approx(was.at(int(layer)).back().gap()).margin(0.01));
                // With half loops the walls of the thick ring still end where its infill starts.
                if (route == "half_height_half_loops")
                    CHECK(arrived.at(int(layer)).back().gap() < 0.9);
            }
        }
}

TEST_CASE("Seam below: a held place where no path fits gives the next one, or the setting place",
    "[Routes][SeamBelow]")
{
    // Painted as no place for a seam in front.
    const auto in_front{[](const Vec2d &middle) {
        return middle.y() < 0. && std::abs(std::remainder(std::atan2(middle.y(), middle.x()) + PI / 2., 2. * PI)) < 0.3;
    }};
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators)
            for (const bool other_place : {true, false}) {
                INFO(route << ", " << generator << (other_place ? ", another place" : ", none"));
                const auto free{painted_where(
                    bare(route, generator), tube(15., 9., 2.), TriangleStateType::BLOCKER, in_front)};
                const Planned without{free->print};
                const Holding holding{[other_place](const ExtrusionLoop &loop, std::size_t) {
                    if (loop.is_clockwise())
                        return std::optional<HeldSeam>{};
                    HeldSeam seam{held_at(at_angle(loop, -0.5 * PI))};
                    if (other_place)
                        seam.tries.push_back(at_angle(loop, 0.));
                    return std::optional<HeldSeam>{seam};
                }};
                const auto held{painted_where(
                    bare(route, generator), tube(15., 9., 2.), TriangleStateType::BLOCKER, in_front)};
                const Planned with{held->print};
                const Report &report{only_report(with.planner, held->print.objects().front())};
                for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
                    INFO("layer " << layer);
                    const std::vector<const Route *> paths{paths_of_layer(*held, with.planner, layer)},
                        was{paths_of_layer(*free, without.planner, layer)};
                    REQUIRE(paths.size() == 2);
                    REQUIRE(was.size() == 2);
                    for (std::size_t i = 0; i < paths.size(); ++i) {
                        if (paths[i]->members.back()->is_clockwise())
                            continue;
                        const Vec2d expected{other_place ? at_angle(*paths[i]->members.back(), 0.) : *was[i]->seam};
                        CHECK((*paths[i]->seam - expected).norm() < 0.05);
                    }
                }
                if (other_place) {
                    // Held, but not where the layer below has it, and told.
                    REQUIRE(report.hold_failed.count(HoldFailure::BlockedThere) == 1);
                    CHECK(report.hold_failed.at(HoldFailure::BlockedThere).layers == layers_of(*held) - 1);
                    CHECK(report.held.layers == layers_of(*held) - 1);
                    CHECK(report.held_off > 10.);
                } else {
                    CHECK(report.held.layers == 0);
                    REQUIRE(report.hold_failed.count(HoldFailure::Unfit) == 1);
                    CHECK(report.hold_failed.at(HoldFailure::Unfit).layers == layers_of(*held) - 1);
                }
                check_same_plastic(*free, without.planner, *held, with.planner);
            }
}

TEST_CASE("Seam below: a held place at a sharp corner", "[Routes][SeamBelow]")
{
    // The corner of the square in front to the left, and a link length from it either way.
    const auto places = [](const ExtrusionLoop &loop) {
        const Vec2d corner{at_angle(loop, -0.75 * PI)};
        return std::vector<Vec2d>{corner, corner + Vec2d{5., 0.}, corner + Vec2d{0., 5.}};
    };
    for (const std::string &route : half_heights)
        for (const std::string &generator : generators) {
            INFO(route << ", " << generator);
            const auto free{slice_mesh(config_with(bare(route, generator)), make_cube(12., 12., 2.))};
            const Planned without{free->print};
            const Holding holding{[&](const ExtrusionLoop &loop, std::size_t) {
                return std::optional<HeldSeam>{HeldSeam{places(loop).front(), places(loop)}};
            }};
            const auto held{slice_mesh(config_with(bare(route, generator)), make_cube(12., 12., 2.))};
            const Planned with{held->print};
            const Report &report{only_report(with.planner, held->print.objects().front())};
            for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
                INFO("layer " << layer);
                const std::vector<const Route *> paths{paths_of_layer(*held, with.planner, layer)},
                    was{paths_of_layer(*free, without.planner, layer)};
                REQUIRE(paths.size() == 1);
                REQUIRE(was.size() == 1);
                const std::vector<Vec2d> tries{places(*paths.front()->members.back())};
                const bool at_a_try{std::any_of(tries.begin(), tries.end(),
                    [&](const Vec2d &place) { return (*paths.front()->seam - place).norm() < 0.05; })};
                if (!at_a_try) {
                    CHECK((*paths.front()->seam - *was.front()->seam).norm() < 0.05);
                    CHECK(report.hold_failed.count(HoldFailure::Unfit) == 1);
                }
                CHECK(paths.front()->members.size() == was.front()->members.size());
            }
            check_same_plastic(*free, without.planner, *held, with.planner);
        }
}

TEST_CASE("Seam below: a thin wall in the crossing order stays in it at a held place",
    "[Routes][SeamBelow][CrossingOrder]")
{
    const Items items{bare("half_height", "arachne", crossing_order)};
    const auto free{slice_mesh(config_with(items), tube(15., 13.71, 4.))};
    const Planned without{free->print};
    const Holding holding{[](const ExtrusionLoop &loop, const std::size_t layer) {
        return loop.is_clockwise() ? std::optional<HeldSeam>{} :
                                     std::optional<HeldSeam>{held_at(at_angle(loop, 0.7 * double(layer)))};
    }};
    const auto held{slice_mesh(config_with(items), tube(15., 13.71, 4.))};
    const Planned with{held->print};
    const Report &report{only_report(with.planner, held->print.objects().front())};
    CHECK(report.crossing_layers == report.routed_layers);
    CHECK(report.hole_last.empty());
    CHECK(report.held.layers == layers_of(*held) - 1);
    for (std::size_t layer = 1; layer < layers_of(*held); ++layer) {
        INFO("layer " << layer);
        const std::vector<const Route *> paths{paths_of_layer(*held, with.planner, layer)};
        REQUIRE(paths.size() == 1);
        CHECK((*paths.front()->seam - at_angle(*paths.front()->members.back(), 0.7 * double(layer))).norm() < 0.05);
    }
    check_same_plastic(*free, without.planner, *held, with.planner);
}

// ---- From layer to layer ----

namespace {

struct SeamAt
{
    bool hole;
    Vec2d at; // local to the object
};

// Where the paths of one layer of an object have their seams.
std::vector<SeamAt> seams_on(
    const Sliced &sliced, const Planner &planner, const std::size_t layer, const std::size_t object = 0)
{
    std::vector<SeamAt> result;
    for (const LayerRegion *region : sliced.print.objects()[object]->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const Route *route{planner.find(line)};
                        route != nullptr && route->members.back() == line && route->seam)
                        result.push_back({route->members.back()->is_clockwise(), *route->seam});
    return result;
}

// How far `seam` is from the nearest one of its kind among `below`, mm.
double from_below(const SeamAt &seam, const std::vector<SeamAt> &below)
{
    double result{1000.};
    for (const SeamAt &other : below)
        if (other.hole == seam.hole)
            result = std::min(result, (other.at - seam.at).norm());
    return result;
}

// The farthest seam of a layer from the layer below.
double step_of(const Sliced &sliced, const Planner &planner, const std::size_t layer, const std::size_t object = 0)
{
    const std::vector<SeamAt> seams{seams_on(sliced, planner, layer, object)};
    REQUIRE(!seams.empty());
    const std::vector<SeamAt> below{seams_on(sliced, planner, layer - 1, object)};
    double result{0.};
    for (const SeamAt &seam : seams)
        result = std::max(result, from_below(seam, below));
    return result;
}

void check_same_seams(const std::vector<SeamAt> &was, const std::vector<SeamAt> &is, const double within = 0.01)
{
    REQUIRE(was.size() == is.size());
    for (const SeamAt &seam : is)
        CHECK(from_below(seam, was) <= within);
}

const Items rotating{{"seam_position", "rotating"}, {"seam_rotation_count", "8"}};
const Items no_infill{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}};

// The join on, a rotating seam and the given choice for the seam on layers without infill.
Items layered(const std::string &generator, const Items &more = {}, const std::string &choice = "layer_below",
    const std::string &route = "half_height")
{
    Items items{rotating};
    items.emplace_back("continuous_route_seam_without_infill", choice);
    items.insert(items.end(), more.begin(), more.end());
    return joined(route, generator, true, items);
}

Items plus(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// Slabs one on another, each from the z of the one before to its own, as one mesh.
TriangleMesh slabs(const std::vector<std::pair<Vec3d, Vec3d>> &corners)
{
    TriangleMesh result;
    for (const auto &[low, high] : corners) {
        const Vec3d size{high - low};
        TriangleMesh slab{make_cube(size.x(), size.y(), size.z())};
        slab.translate(low.cast<float>());
        result.merge(slab);
    }
    return result;
}

} // namespace

TEST_CASE("Seam below: above the infill the seam goes straight up", "[Routes][SeamBelow][Layers]")
{
    for (const std::string &generator : generators)
        for (const std::string &choice : {std::string{"layer_below"}, std::string{"seam_settings"}}) {
            INFO(generator << ", " << choice);
            const auto sliced{slice_mesh(config_with(layered(generator,
                {{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "3"}}, choice)),
                make_cube(12., 12., 3.))};
            const Planned planned{sliced->print};
            double worst{0.};
            for (std::size_t layer = 3; layer < layers_of(*sliced); ++layer) {
                INFO("layer " << layer);
                REQUIRE(!prints_infill(*sliced, layer));
                worst = std::max(worst, step_of(*sliced, planned.planner, layer));
            }
            if (choice == "layer_below") {
                CHECK(worst < 0.5);
                CHECK(only_report(planned.planner, sliced->print.objects().front()).held.layers ==
                    layers_of(*sliced) - 3);
            } else {
                CHECK(worst > 2.);
            }
        }
}

TEST_CASE("Seam below: between combined infill every layer has the seam of the layer below",
    "[Routes][SeamBelow][Layers]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto sliced{slice_mesh(config_with(layered(generator,
            {{"infill_every_layers", "2"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "1"}})),
            make_cube(12., 12., 3.))};
        const Planned planned{sliced->print};
        std::size_t bare_layers{0};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            if (prints_infill(*sliced, layer))
                continue;
            INFO("layer " << layer);
            ++bare_layers;
            CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
        }
        CHECK(bare_layers > 4);
    }
}

TEST_CASE("Seam below: objects, copies, a skirt, support and a wipe tower change no seam",
    "[Routes][SeamBelow][Layers]")
{
    // A square with a ledge which needs support.
    const TriangleMesh mesh{slabs({{{0., 0., 0.}, {12., 12., 3.}}, {{12., 4., 2.}, {16., 8., 2.6}}})};
    const Items base{layered("arachne", {{"fill_density", "0%"}, {"top_solid_layers", "0"},
        {"bottom_solid_layers", "1"}, {"skirts", "0"}})};
    const auto one{slice_mesh(config_with(base), mesh)};
    const Planned of_one{one->print};
    const std::size_t layers{layers_of(*one)};
    const auto check = [&](const Sliced &sliced, const std::size_t object) {
        const Planned planned{sliced.print};
        REQUIRE(sliced.print.objects()[object]->layers().size() == layers);
        for (std::size_t layer = 1; layer < layers; ++layer) {
            INFO("layer " << layer);
            check_same_seams(seams_on(*one, of_one.planner, layer), seams_on(sliced, planned.planner, layer, object));
        }
    };
    const auto two = [](const Items &items, const TriangleMesh &of, const bool second_extruder) {
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_with(items);
        Test::init_print({of, of}, sliced->print, sliced->model, sliced->config);
        if (second_extruder) {
            sliced->model.objects.back()->config.set("extruder", 2);
            sliced->print.apply(sliced->model, sliced->config);
        }
        sliced->gcode = Test::gcode(sliced->print);
        return sliced;
    };
    {
        INFO("skirt");
        check(*slice_mesh(config_with(plus(base, {{"skirts", "2"}, {"skirt_height", "4"}})), mesh), 0);
    }
    {
        INFO("support");
        const auto sliced{slice_mesh(config_with(plus(base, {{"support_material", "1"}})), mesh)};
        REQUIRE(sliced->gcode.find(";TYPE:Support material") != std::string::npos);
        check(*sliced, 0);
    }
    {
        INFO("wipe tower");
        const auto sliced{two(plus(base, {{"nozzle_diameter", "0.4,0.4"}, {"extruder_offset", "0x0,0x0"},
                                     {"filament_diameter", "1.75,1.75"}, {"temperature", "200,200"},
                                     {"first_layer_temperature", "200,200"}, {"wipe_tower", "1"},
                                     {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}}),
            mesh, true)};
        REQUIRE(sliced->gcode.find(";TYPE:Wipe tower") != std::string::npos);
        check(*sliced, 0);
        check(*sliced, 1);
    }
    {
        INFO("two objects");
        const auto sliced{two(base, mesh, false)};
        check(*sliced, 0);
        check(*sliced, 1);
    }
    {
        INFO("three copies");
        check(*slice_mesh(config_with(base), mesh, 3), 0);
    }
}

TEST_CASE("Seam below: on a tilted tube the seam goes up the slope", "[Routes][SeamBelow][Layers]")
{
    for (const std::string &generator : generators)
        for (const double degrees : {15., 30.}) {
            INFO(generator << ", " << degrees << " degrees");
            TriangleMesh mesh{tube(12., 8., 3.)};
            Transform3d shear{Transform3d::Identity()};
            shear(0, 2) = std::tan(degrees * PI / 180.);
            mesh.transform(shear);
            const auto sliced{slice_mesh(config_with(layered(generator, no_infill)), mesh)};
            const Planned planned{sliced->print};
            for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
                INFO("layer " << layer);
                CHECK(seams_on(*sliced, planned.planner, layer).size() == 2);
                CHECK(step_of(*sliced, planned.planner, layer) <
                    0.2 * std::tan(degrees * PI / 180.) + 0.3);
            }
        }
}

TEST_CASE("Seam below: contours and holes hold their own", "[Routes][SeamBelow][Layers]")
{
    for (const std::string &generator : generators)
        for (const std::string &route : half_heights) {
            INFO(generator << ", " << route);
            const auto sliced{slice_mesh(
                config_with(layered(generator, no_infill, "layer_below", route)), framed())};
            const Planned planned{sliced->print};
            for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
                INFO("layer " << layer);
                const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)};
                CHECK(std::any_of(seams.begin(), seams.end(), [](const SeamAt &seam) { return seam.hole; }));
                CHECK(std::any_of(seams.begin(), seams.end(), [](const SeamAt &seam) { return !seam.hole; }));
                CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
            }
        }
}

TEST_CASE("Seam below: parts which merge, which split and which begin higher up", "[Routes][SeamBelow][Layers]")
{
    const std::size_t first_above{10}; // the layer above z 2
    {
        INFO("merge");
        // A gap so narrow that what is laid over it is no overhang.
        const TriangleMesh mesh{slabs({{{0., 0., 0.}, {6., 8., 2.}}, {{6.15, 0., 0.}, {13., 8., 2.}},
            {{0., 0., 2.}, {13., 8., 4.}}})};
        const auto sliced{slice_mesh(config_with(layered("arachne", no_infill)), mesh)};
        const Planned planned{sliced->print};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)};
            REQUIRE(seams.size() == (layer < first_above ? 2 : 1));
            CHECK(step_of(*sliced, planned.planner, layer) < (layer == first_above ? 1.5 : 0.5));
        }
    }
    {
        INFO("split");
        const TriangleMesh mesh{slabs({{{0., 0., 0.}, {13., 8., 2.}}, {{0., 0., 2.}, {6., 8., 4.}},
            {{7., 0., 2.}, {13., 8., 4.}}})};
        const auto sliced{slice_mesh(config_with(layered("arachne", no_infill)), mesh)};
        const Planned planned{sliced->print};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)};
            REQUIRE(seams.size() == (layer < first_above ? 1 : 2));
            if (layer != first_above) {
                CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
                continue;
            }
            const std::vector<SeamAt> below{seams_on(*sliced, planned.planner, layer - 1)};
            CHECK(std::min(from_below(seams[0], below), from_below(seams[1], below)) < 1.5);
        }
    }
    {
        INFO("a hole which opens at z 2");
        TriangleMesh mesh{make_cylinder(15., 2.)};
        TriangleMesh above{tube(15., 9., 2.)};
        above.translate(0.f, 0.f, 2.f);
        mesh.merge(above);
        const auto sliced{slice_mesh(config_with(layered("arachne", no_infill)), mesh)};
        const auto set{slice_mesh(config_with(layered("arachne", no_infill, "seam_settings")), mesh)};
        const Planned planned{sliced->print}, of_set{set->print};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)};
            REQUIRE(seams.size() == (layer < first_above ? 1 : 2));
            if (layer != first_above) {
                CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
                continue;
            }
            // The new wall starts where the seam settings put it, the other one holds.
            const std::vector<SeamAt> as_set{seams_on(*set, of_set.planner, layer)},
                below{seams_on(*sliced, planned.planner, layer - 1)};
            for (const SeamAt &seam : seams)
                CHECK((seam.hole ? from_below(seam, as_set) < 0.05 : from_below(seam, below) < 0.5));
        }
    }
}

TEST_CASE("Seam below: a height range holds from the layer below it", "[Routes][SeamBelow][Layers]")
{
    const auto ranged = [](const std::string &object, const std::string &range) {
        return processed(layered("arachne", no_infill, object), make_cube(12., 12., 4.), [&range](ModelObject &of) {
            ModelConfig &config{of.layer_config_ranges[{1., 3.}]};
            config.set_deserialize_strict("layer_height", "0.2");
            config.set_deserialize_strict("continuous_route_seam_without_infill", range);
        });
    };
    const auto set{slice_mesh(config_with(layered("arachne", no_infill, "seam_settings")), make_cube(12., 12., 4.))};
    const Planned of_set{set->print};
    const std::size_t first{5}, after{15};
    {
        INFO("the range holds");
        const auto sliced{ranged("seam_settings", "layer_below")};
        sliced->gcode = Test::gcode(sliced->print);
        const Planned planned{sliced->print};
        for (std::size_t layer = 1; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            if (layer >= first && layer < after)
                CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
            else
                check_same_seams(seams_on(*set, of_set.planner, layer), seams_on(*sliced, planned.planner, layer));
        }
    }
    {
        INFO("the range follows the settings");
        const auto sliced{ranged("layer_below", "seam_settings")};
        sliced->gcode = Test::gcode(sliced->print);
        const Planned planned{sliced->print};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            if (layer >= first && layer < after)
                check_same_seams(seams_on(*set, of_set.planner, layer), seams_on(*sliced, planned.planner, layer));
            else
                CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
        }
    }
}

TEST_CASE("Seam below: without infill on the first layer its seam is held", "[Routes][SeamBelow][Layers]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto sliced{slice_mesh(config_with(layered(generator, no_infill)), make_cube(12., 12., 1.))};
        const Planned planned{sliced->print};
        const Vec2d shift{unscaled(sliced->print.objects().front()->instances().front().shift)};
        const std::vector<Vec2d> first{external_joints(sliced->gcode).at(0)};
        const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, 1)};
        REQUIRE(seams.size() == 1);
        double nearest{1000.};
        for (const Vec2d &joint : first)
            nearest = std::min(nearest, (joint - shift - seams.front().at).norm());
        CHECK(nearest < 0.5);
    }
}

TEST_CASE("Seam below: the reach says how near a wall must pass to the seam below", "[Routes][SeamBelow][Layers]")
{
    // A cylinder of radius 10 and on it one of radius 8: above the step the wall passes 2 mm from the seam below.
    TriangleMesh mesh{make_cylinder(10., 1.)};
    TriangleMesh top{make_cylinder(8., 1.)};
    top.translate(0.f, 0.f, 1.f);
    mesh.merge(top);
    const Items layers{plus(no_infill, {{"layer_height", "0.2"}, {"first_layer_height", "0.2"}})};
    constexpr std::size_t above{5};
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto seams_above = [&](const std::string &choice, const Items &more, std::vector<SeamAt> *below = nullptr) {
            const auto sliced{slice_mesh(config_with(layered(generator, plus(layers, more), choice)), mesh)};
            const Planned planned{sliced->print};
            REQUIRE(sliced->print.objects().front()->layers()[above]->print_z == Approx(1.2));
            if (below != nullptr)
                *below = seams_on(*sliced, planned.planner, above - 1);
            return seams_on(*sliced, planned.planner, above);
        };
        const std::vector<SeamAt> set{seams_above("seam_settings", {})};
        std::vector<SeamAt> below;
        // Within the 5 mm of the default: the seam of the layer below, straight in from it.
        const std::vector<SeamAt> held{seams_above("layer_below", {}, &below)};
        REQUIRE(held.size() == 1);
        REQUIRE(set.size() == 1);
        CHECK(from_below(held.front(), below) == Approx(2.).margin(0.3));
        CHECK((held.front().at - set.front().at).norm() > 3.);
        // Beyond a reach of 1 mm it is a new wall: the seam settings place its seam.
        check_same_seams(set, seams_above("layer_below", {{"continuous_route_seam_below_reach", "1"}}));
    }
}

TEST_CASE("Seam below: paint and the seam move limit hold", "[Routes][SeamBelow][Layers]")
{
    // Three slabs, so that the middle one can be painted by itself.
    const TriangleMesh mesh{slabs({{{0., 0., 0.}, {12., 12., 1.}}, {{0., 0., 1.}, {12., 12., 2.}},
        {{0., 0., 2.}, {12., 12., 3.}}})};
    const std::size_t first{5}, after{10};
    const Items items{layered("arachne", no_infill)};
    {
        INFO("painted on the left from z 1 to 2");
        // At the rear: the painted place is the same on every painted layer.
        const auto sliced{painted_in(plus(items, {{"seam_position", "rear"}}), mesh, TriangleStateType::ENFORCER,
            [](const Vec3d &middle) { return middle.x() < 0.1 && middle.z() > 1. && middle.z() < 2.; })};
        const Planned planned{sliced->print};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)};
            REQUIRE(seams.size() == 1);
            if (layer >= first && layer < after)
                CHECK(seams.front().at.x() < -5.5);
            if (layer != first)
                CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
        }
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        REQUIRE(report.hold_failed.count(HoldFailure::Painted) == 1);
        CHECK(report.hold_failed.at(HoldFailure::Painted).layers == 1);
    }
    {
        INFO("painted as no place for a seam all round from z 1 to 2");
        const auto set{painted_in(layered("arachne", no_infill, "seam_settings"), mesh, TriangleStateType::BLOCKER,
            [](const Vec3d &middle) { return middle.z() > 1. && middle.z() < 2.; })};
        const auto sliced{painted_in(items, mesh, TriangleStateType::BLOCKER,
            [](const Vec3d &middle) { return middle.z() > 1. && middle.z() < 2.; })};
        const Planned planned{sliced->print}, of_set{set->print};
        for (std::size_t layer = first; layer < after; ++layer) {
            INFO("layer " << layer);
            check_same_seams(seams_on(*set, of_set.planner, layer), seams_on(*sliced, planned.planner, layer));
        }
        for (std::size_t layer = after + 1; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            CHECK(step_of(*sliced, planned.planner, layer) < 0.5);
        }
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        REQUIRE(report.hold_failed.count(HoldFailure::Blocked) == 1);
        CHECK(report.hold_failed.at(HoldFailure::Blocked).layers == after - first);
    }
    {
        INFO("painted as no place for a seam at the held place from z 1 to 2");
        const Items rear{plus(items, {{"seam_position", "rear"}})};
        const auto sliced{painted_in(rear, tube(15., 9., 2.), TriangleStateType::BLOCKER, [](const Vec3d &middle) {
            return middle.head<2>().norm() > 12. && middle.z() > 1. && middle.z() < 2. &&
                std::abs(std::atan2(middle.y(), middle.x()) - PI / 2.) < 0.4;
        })};
        const Planned planned{sliced->print};
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        REQUIRE(report.hold_failed.count(HoldFailure::BlockedThere) == 1);
        CHECK(report.hold_failed.at(HoldFailure::BlockedThere).layers == 1);
        CHECK(report.hold_failed.count(HoldFailure::Blocked) == 0);
    }
    {
        INFO("seam move limit");
        const Items limited{plus(items, {{"continuous_route_max_seam_move", "10"}})};
        const auto sliced{slice_mesh(config_with(limited), mesh)};
        const auto set{slice_mesh(
            config_with(plus(layered("arachne", no_infill, "seam_settings"), {{"continuous_route_max_seam_move", "10"}})),
            mesh)};
        const Planned planned{sliced->print}, of_set{set->print};
        for (std::size_t layer = 1; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)},
                as_set{seams_on(*set, of_set.planner, layer)};
            REQUIRE(seams.size() == 1);
            REQUIRE(as_set.size() == 1);
            CHECK((seams.front().at - as_set.front().at).norm() < 10.05);
        }
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        REQUIRE(report.hold_failed.count(HoldFailure::Limit) == 1);
        CHECK(report.hold_failed.at(HoldFailure::Limit).mm > 10.);
        CHECK(report.held.mm < 10.05);
    }
}

TEST_CASE("Seam below: wrong estimates are put right, together or one after another", "[Routes][SeamBelow][Layers]")
{
    // A thick tube, and a thin wall beside it, which slant.
    TriangleMesh mesh{tube(12., 8., 3.)};
    mesh.merge(tube(16., 14.71, 3.));
    Transform3d shear{Transform3d::Identity()};
    shear(0, 2) = 0.3;
    mesh.transform(shear);
    for (const std::string &generator : generators) {
        INFO(generator);
        const DynamicPrintConfig config{config_with(layered(generator, no_infill))};
        const auto right{slice_mesh(config, mesh)};
        const Planned of_right{right->print};
        for (const int rounds : {Planner::held_rounds, 0}) {
            INFO(rounds << " rounds together");
            const int kept{Planner::held_rounds};
            Planner::held_rounds = rounds;
            // Every estimate is somewhere else on its line.
            Planner::change_held_for_test = [](const PrintObject &, const std::size_t layer, HeldSeams &held) {
                for (auto &[loop, seam] : held) {
                    const Vec2d wrong{at_angle(*loop, 1.7 * double(layer))};
                    seam = {wrong, {wrong}};
                }
            };
            const auto sliced{slice_mesh(config, mesh)};
            const Planned planned{sliced->print};
            Planner::change_held_for_test = {};
            Planner::held_rounds = kept;
            std::size_t paths{0};
            for (std::size_t layer = 1; layer < layers_of(*sliced); ++layer) {
                INFO("layer " << layer);
                const std::vector<SeamAt> seams{seams_on(*sliced, planned.planner, layer)};
                paths += seams.size();
                check_same_seams(seams_on(*right, of_right.planner, layer), seams, 0.05);
            }
            CHECK(paths >= 2 * (layers_of(*sliced) - 1));
        }
    }
}

TEST_CASE("Seam below: one thread and many give the same G-code", "[Routes][SeamBelow][Layers]")
{
    TriangleMesh mesh{tube(12., 8., 3.)};
    Transform3d shear{Transform3d::Identity()};
    shear(0, 2) = 0.3;
    mesh.transform(shear);
    const DynamicPrintConfig config{config_with(layered("arachne", {{"infill_every_layers", "3"}}))};
    const auto many{slice_mesh(config, mesh)};
    const tbb::global_control one{tbb::global_control::max_allowed_parallelism, 1};
    const auto single{slice_mesh(config, mesh)};
    CHECK(body_of(single->gcode) == body_of(many->gcode));
}

// ---- Walls without a path ----

namespace {

// The one outer line of the only island of a layer.
const ExtrusionLoop &outer_of(const Sliced &sliced, const std::size_t layer)
{
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                        loop != nullptr && GCode::HoleWalls::is_outer_line(*loop))
                        return *loop;
    throw std::logic_error("no outer line");
}

// Where the outer perimeters of a layer start and end, local to the object.
std::vector<Vec2d> printed_ends(const Sliced &sliced, const std::size_t layer)
{
    const Vec2d shift{unscaled(sliced.print.objects().front()->instances().front().shift)};
    std::vector<Vec2d> result{external_joints(sliced.gcode).at(int(layer))};
    for (Vec2d &point : result)
        point -= shift;
    return result;
}

double nearest_of(const std::vector<Vec2d> &points, const Vec2d &to)
{
    double result{1000.};
    for (const Vec2d &point : points)
        result = std::min(result, (point - to).norm());
    return result;
}

// Where the nozzle is as each run of perimeter lines of a layer begins, overhang perimeters included.
std::vector<Vec2d> perimeter_starts(const Sliced &sliced, const std::size_t layer, const bool inner = false)
{
    const Vec2d shift{unscaled(sliced.print.objects().front()->instances().front().shift)};
    std::vector<Vec2d> result;
    GcodeLine before;
    bool inside{false};
    for (const GcodeLine &line : parse(sliced.gcode)) {
        const bool wanted{line.type == "External perimeter" || line.type == "Overhang perimeter" ||
            (inner && boost::algorithm::ends_with(line.type, "nternal perimeter"))};
        const bool perimeter{line.e > 0. && wanted &&
            (line.x != before.x || line.y != before.y)};
        if (perimeter && !inside && line.layer == int(layer))
            result.push_back(Vec2d{before.x, before.y} - shift);
        if (perimeter || line.x != before.x || line.y != before.y)
            inside = perimeter;
        before = line;
    }
    return result;
}

std::vector<Vec2d> perimeter_starts_of(const Sliced &sliced, const std::size_t layer)
{
    return perimeter_starts(sliced, layer, true);
}

// Sliced with links too long for any path between z 1 and 1.2.
std::unique_ptr<Sliced> without_path_at_1mm(const Items &items, TriangleMesh mesh, const unsigned copies = 1)
{
    auto sliced{processed(items, std::move(mesh), [](ModelObject &object) {
        ModelConfig &range{object.layer_config_ranges[{1.0, 1.2}]};
        range.set_deserialize_strict("layer_height", "0.2");
        range.set_deserialize_strict("continuous_route_link_length", "60");
    }, copies)};
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

constexpr std::size_t Pathless{5}; // the layer at z 1 to 1.2

} // namespace

TEST_CASE("Seam below: a wall without a path holds, and the layer above holds it", "[Routes][SeamBelow][NoPath]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto sliced{without_path_at_1mm(layered(generator, no_infill), make_cube(12., 12., 2.))};
        const Planned planned{sliced->print};
        REQUIRE(seams_on(*sliced, planned.planner, Pathless).empty());
        const std::vector<SeamAt> below{seams_on(*sliced, planned.planner, Pathless - 1)},
            above{seams_on(*sliced, planned.planner, Pathless + 1)};
        REQUIRE(below.size() == 1);
        REQUIRE(above.size() == 1);
        const Point *start{planned.planner.held_start(&outer_of(*sliced, Pathless))};
        REQUIRE(start != nullptr);
        CHECK((unscaled(*start) - below.front().at).norm() < 0.5);
        CHECK(nearest_of(printed_ends(*sliced, Pathless), unscaled(*start)) < 0.1);
        CHECK((above.front().at - unscaled(*start)).norm() < 0.5);
        // The held line counts.
        CHECK(only_report(planned.planner, sliced->print.objects().front()).held.layers ==
            layers_of(*sliced) - 1);
    }
}

TEST_CASE("Seam below: a wall refused for its overhang and one which gave up its path hold",
    "[Routes][SeamBelow][NoPath]")
{
    {
        INFO("overhang");
        const TriangleMesh mesh{slabs({{{0., 0., 0.}, {12., 12., 1.}}, {{0., 0., 1.}, {14.5, 12., 2.}}})};
        const auto sliced{slice_mesh(config_with(layered("arachne", no_infill)), mesh)};
        const Planned planned{sliced->print};
        REQUIRE(seams_on(*sliced, planned.planner, Pathless).empty());
        const std::vector<SeamAt> below{seams_on(*sliced, planned.planner, Pathless - 1)};
        REQUIRE(below.size() == 1);
        const Point *start{planned.planner.held_start(&outer_of(*sliced, Pathless))};
        REQUIRE(start != nullptr);
        // As near as the wider outline lets it.
        CHECK((unscaled(*start) - below.front().at).norm() < 2.6);
        CHECK(nearest_of(perimeter_starts(*sliced, Pathless), unscaled(*start)) < 0.1);
    }
    {
        INFO("gave up its path");
        // Two rings 0.15 mm apart: only one of them can have a path.
        TriangleMesh rings{tube(11.7, 10., 2.)};
        rings.merge(tube(9.85, 8.15, 2.));
        const auto sliced{slice_mesh(config_with(layered("arachne", no_infill)), rings)};
        const Planned planned{sliced->print};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            INFO("layer " << layer);
            REQUIRE(seams_on(*sliced, planned.planner, layer).size() == 1);
            std::size_t held{0};
            for (const LayerRegion *region : sliced->print.objects().front()->layers()[layer]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                        for (const ExtrusionEntity *line : island->entities)
                            if (const Point *start{planned.planner.held_start(line)};
                                start != nullptr && GCode::HoleWalls::is_outer_line(*line)) {
                                ++held;
                                CHECK(nearest_of(printed_ends(*sliced, layer), unscaled(*start)) < 0.1);
                            }
            CHECK(held >= 1);
        }
    }
}

TEST_CASE("Seam below: with the nearest seam and scarf seams a wall without a path holds without a scarf",
    "[Routes][SeamBelow][NoPath]")
{
    const Items items{plus(layered("arachne", no_infill),
        {{"seam_position", "nearest"}, {"scarf_seam_placement", "contours"}, {"scarf_seam_start_height", "0"},
            {"scarf_seam_only_on_smooth", "0"}})};
    const auto sliced{without_path_at_1mm(items, make_cube(12., 12., 2.))};
    const Planned planned{sliced->print};
    REQUIRE(seams_on(*sliced, planned.planner, Pathless).empty());
    const Point *start{planned.planner.held_start(&outer_of(*sliced, Pathless))};
    REQUIRE(start != nullptr);
    CHECK(nearest_of(printed_ends(*sliced, Pathless), unscaled(*start)) < 0.1);
    // No scarf: the outer perimeter of that layer stays at one height.
    std::set<double> heights;
    for (const GcodeLine &line : parse(sliced->gcode))
        if (line.layer == int(Pathless) && line.type == "External perimeter" && line.e > 0.)
            heights.insert(line.z);
    CHECK(heights.size() == 1);
}

TEST_CASE("Seam below: a held wall without a path keeps its seam gap, on every copy", "[Routes][SeamBelow][NoPath]")
{
    const auto sliced{
        without_path_at_1mm(plus(layered("arachne", no_infill), {{"filament_seam_gap_distance", "1"}}),
            make_cube(12., 12., 2.), 2)};
    const Planned planned{sliced->print};
    const Point *start{planned.planner.held_start(&outer_of(*sliced, Pathless))};
    REQUIRE(start != nullptr);
    std::vector<Vec2d> ends{external_joints(sliced->gcode).at(int(Pathless))};
    REQUIRE(ends.size() == 4);
    for (const PrintInstance &instance : sliced->print.objects().front()->instances()) {
        const Vec2d place{unscaled(Point{*start + instance.shift})};
        CHECK(nearest_of(ends, place) < 0.1);
    }
    // Start and end a seam gap apart.
    CHECK((ends[1] - ends[0]).norm() == Approx(1.).margin(0.2));
}

namespace {

// The inner lines of a layer which are loops.
std::vector<const ExtrusionLoop *> inner_of(const Sliced &sliced, const std::size_t layer)
{
    std::vector<const ExtrusionLoop *> result;
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                        loop != nullptr && !GCode::HoleWalls::is_outer_line(*loop))
                        result.push_back(loop);
    return result;
}

double distance_beside(const ExtrusionLoop &loop, const Point &from, const Point &to)
{
    const Polygon polygon{loop.polygon()};
    Point nearest{polygon.points.front()};
    for (std::size_t i = 0; i < polygon.points.size(); ++i) {
        Point on;
        Line{polygon.points[i], polygon.points[(i + 1) % polygon.points.size()]}.distance_to_squared(from, &on);
        if ((on - from).cast<double>().norm() < (nearest - from).cast<double>().norm())
            nearest = on;
    }
    return unscaled((to - nearest).cast<double>().norm());
}

} // namespace

TEST_CASE("Seam below: the inner lines of a held wall without a path start beside it, offset as set",
    "[Routes][SeamBelow][NoPath]")
{
    const std::vector<std::pair<std::string, Items>> cases{
        {"no offset", {{"internal_seam_offset", "0"}}},
        {"staggered", {{"internal_seam_offset", "0"}, {"staggered_inner_seams", "1"}}},
        {"internal seam offset", {{"internal_seam_offset", "2"}}}};
    for (const auto &[name, items] : cases) {
        INFO(name);
        const auto sliced{without_path_at_1mm(plus(layered("arachne", no_infill), items), make_cube(12., 12., 2.))};
        const Planned planned{sliced->print};
        const Point *outer{planned.planner.held_start(&outer_of(*sliced, Pathless))};
        REQUIRE(outer != nullptr);
        const std::vector<const ExtrusionLoop *> inner{inner_of(*sliced, Pathless)};
        REQUIRE(inner.size() == 2);
        for (const ExtrusionLoop *line : inner) {
            const unsigned depth{line->paths.front().attributes().perimeter_index.value_or(0)};
            INFO("depth " << depth);
            const Point *start{planned.planner.held_start(line)};
            REQUIRE(start != nullptr);
            CHECK(nearest_of(perimeter_starts_of(*sliced, Pathless), unscaled(*start)) < 0.1);
            const double off{distance_beside(*line, *outer, *start)};
            if (name == "no offset")
                CHECK(off < 0.05);
            else if (name == "staggered")
                CHECK((off > 0.2 && off < 1.5));
            else if (depth == 1)
                CHECK(off == Approx(2.).margin(0.6));
            else
                CHECK(off < 0.3);
        }
    }
}

// ---- With 'Hole walls' ----

namespace {

// Infill every second layer, at whose holes the walls wait for it.
Items waiting_every_second(const std::string &choice)
{
    return layered("arachne",
        {{"hole_walls_order", "at_sparse_infill"}, {"fill_density", "10%"}, {"fill_pattern", "grid"},
            {"infill_every_layers", "2"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"},
            {"infill_extrusion_width", "0.45"}},
        choice);
}

// The hole sets which the plan has wait.
std::size_t waiting_of(const Planner &planner, const PrintObject *object)
{
    std::size_t result{0};
    for (const Layer *layer : object->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                    if (const std::vector<HoleVisit> *visits{planner.visits_of(island)})
                        result += visits->size();
    return result;
}

// The sets which the plan says cannot wait.
std::size_t refused_of(const Planner &planner, const PrintObject *object)
{
    std::size_t result{0};
    if (const auto found{planner.hole_walls_report().find(object)}; found != planner.hole_walls_report().end())
        for (const auto &[outcome, counted] : found->second.of)
            result += counted.sets;
    return result;
}

// Whether the fills of a layer have something: the layers in between have no infill.
bool has_fills(const Sliced &sliced, const std::size_t layer)
{
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
        if (!region->fills().empty())
            return true;
    return false;
}

} // namespace

TEST_CASE("Seam below: a hole which waited for the infill holds its seam on the layer above", "[Routes][SeamBelow][Holes]")
{
    const auto was{slice_mesh(config_with(waiting_every_second("seam_settings")), holed())};
    const Planned before{was->print};
    const std::size_t waited{waiting_of(before.planner, was->print.objects().front())};
    REQUIRE(waited >= 3);
    const std::size_t refused{refused_of(before.planner, was->print.objects().front())};
    for (const int rounds : {Planner::held_rounds, 0}) {
        INFO(rounds << " rounds together");
        const int kept{Planner::held_rounds};
        Planner::held_rounds = rounds;
        // Every estimate is somewhere else on its line, so that layers are finished twice.
        Planner::change_held_for_test = [](const PrintObject &, const std::size_t layer, HeldSeams &held) {
            for (auto &[loop, seam] : held) {
                const Vec2d wrong{at_angle(*loop, 1.7 * double(layer))};
                seam = {wrong, {wrong}};
            }
        };
        const auto sliced{slice_mesh(config_with(waiting_every_second("layer_below")), holed())};
        const Planned planned{sliced->print};
        Planner::change_held_for_test = {};
        Planner::held_rounds = kept;
        const PrintObject *object{sliced->print.objects().front()};
        // The same sets wait, and each is counted once.
        CHECK(waiting_of(planned.planner, object) == waited);
        CHECK(refused_of(planned.planner, object) == refused);
        std::size_t checked{0};
        for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
            if (has_fills(*sliced, layer))
                continue;
            INFO("layer " << layer);
            const std::vector<SeamAt> below{seams_on(*sliced, planned.planner, layer - 1)},
                here{seams_on(*sliced, planned.planner, layer)};
            REQUIRE(here.size() == 2);
            for (const SeamAt &seam : here)
                CHECK(from_below(seam, below) < 0.5);
            ++checked;
        }
        CHECK(checked >= 3);
    }
}

TEST_CASE("Seam below: beside an island whose holes wait, one without infill holds", "[Routes][SeamBelow][Holes]")
{
    TriangleMesh mesh{holed()};
    TriangleMesh other{holed()};
    other.translate(34.f, 0.f, 0.f);
    mesh.merge(other);
    const Items items{layered("arachne",
        {{"hole_walls_order", "at_sparse_infill"}, {"fill_density", "10%"}, {"fill_pattern", "grid"},
            {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}, {"infill_extrusion_width", "0.45"}})};
    const auto sliced{processed(items, mesh, [](ModelObject &object) {
        const BoundingBoxf3 bounds{object.raw_mesh_bounding_box()};
        TriangleMesh over{make_cube(32., 34., 4.)};
        over.translate(float(bounds.center().x()), float(bounds.min.y() - 2.), float(bounds.min.z() - 1.));
        ModelVolume *volume{object.add_volume(std::move(over), ModelVolumeType::PARAMETER_MODIFIER)};
        volume->config.set_deserialize_strict("fill_density", "0%");
    })};
    const Planned planned{sliced->print};
    CHECK(waiting_of(planned.planner, sliced->print.objects().front()) >= 5);
    for (std::size_t layer = 2; layer < layers_of(*sliced); ++layer) {
        INFO("layer " << layer);
        std::vector<SeamAt> below{seams_on(*sliced, planned.planner, layer - 1)};
        std::size_t held{0};
        for (const SeamAt &seam : seams_on(*sliced, planned.planner, layer))
            if (seam.at.x() > 0.) {
                CHECK(from_below(seam, below) < 0.5);
                ++held;
            }
        CHECK(held == 2);
    }
}


TEST_CASE("Seam below: a slice tells that the seam settings are not followed, with infill on every layer nothing",
    "[Routes][SeamBelow][Holes]")
{
    // Exports a print once: a second export of the same one would block.
    const auto warnings_of = [](Print &print) {
        Test::gcode(print);
        std::string result;
        for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
            if (warning.current)
                result += warning.message;
        return result;
    };
    const auto without{processed(layered("arachne", no_infill), make_cube(12., 12., 2.))};
    const std::string told{warnings_of(without->print)};
    INFO(told);
    CHECK(told.find("is 'Same as the layer below', and the seam is up to") != std::string::npos);
    const auto filled{processed(layered("arachne"), make_cube(12., 12., 2.))};
    const std::string nothing{warnings_of(filled->print)};
    INFO(nothing);
    CHECK(nothing.find("Same as the layer below") == std::string::npos);
    CHECK(nothing.find("a seam is not the same as on the layer below") == std::string::npos);
}

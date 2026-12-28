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
#include <string>
#include <utility>
#include <vector>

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
                    CHECK(report.hold_failed.empty());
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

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
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/SeamBelow.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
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

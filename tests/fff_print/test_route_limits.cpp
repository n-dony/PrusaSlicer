// Continuous routes: how far a step of a path and the seam may move.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RouteSteps.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

constexpr double Unlimited{std::numeric_limits<double>::infinity()};
constexpr double LayerHeight{0.15}, Width{0.45};
const Shape Links{5., 3.75, 3., 0., 12.};

double spacing() { return Flow::rounded_rectangle_extrusion_spacing(float(Width), float(LayerHeight)); }

LoopLine loop_of(std::vector<Vec2d> points, const bool external)
{
    const ExtrusionAttributes attributes{external ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
        ExtrusionFlow{LayerHeight * spacing(), float(Width), float(LayerHeight)}};
    points.push_back(points.front());
    return make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1, attributes));
}

// Where a line leaves the one outside it: over `from` to `to` in x it lies `depth` mm further in.
struct Dent
{
    double from, to, depth;
};

// A wall of a plate of 100 x 40 mm, its lower side at y = 0 with x from -50 to 50, counter-clockwise from the lower
// left corner: an arc of the external there is x + 50. Innermost line first. `dents`: of each line on the lower
// side, the external first.
std::vector<LoopLine> plate(const std::vector<std::vector<Dent>> &dents, const bool hole_line = false)
{
    std::vector<LoopLine> loops;
    for (std::size_t i = dents.size(); i-- > 0;) {
        const double in{double(i) * spacing()};
        std::vector<Vec2d> points{{-50. + in, in}};
        for (const Dent &dent : dents[i])
            for (const Vec2d &point : {Vec2d{dent.from, in}, Vec2d{dent.from, in + dent.depth},
                     Vec2d{dent.to, in + dent.depth}, Vec2d{dent.to, in}})
                points.push_back(point);
        points.insert(points.end(), {{50. - in, in}, {50. - in, 40. - in}, {-50. + in, 40. - in}});
        loops.push_back(loop_of(points, i == 0 || (hole_line && i + 1 == dents.size())));
    }
    return loops;
}

double at_x(const double x) { return x + 50.; }

// A square of 20 mm with a fin of 0.5 mm standing `height` mm out of its upper side at x = 0, and the line inside it
// which does not follow the fin.
std::vector<LoopLine> fin_loops(const double height)
{
    return {
        loop_of({{-9.6, -9.6}, {9.6, -9.6}, {9.6, 9.6}, {-9.6, 9.6}}, false),
        loop_of({{-10., -10.}, {10., -10.}, {10., 10.}, {0.25, 10.}, {0.25, 10. + height}, {-0.25, 10. + height},
                    {-0.25, 10.}, {-10., 10.}}, true),
    };
}
// The arc of the middle of the top of the fin.
double fin_top(const double height) { return 20. + 20. + 9.75 + height + 0.25; }

struct Asked
{
    std::size_t all_round{1};
    bool seam_painted{false}, thin{false};
    std::optional<double> hole_painted{};
};

// half_height_steps() with `limits`. `beyond` is what it says of them.
std::optional<HalfHeightSteps> steps_with(const std::vector<LoopLine> &loops, const double seam, const MoveLimits &limits,
    Beyond &beyond, const Asked &asked = {}, bool *painted = nullptr)
{
    bool of_seam{false};
    beyond = {99., 99.}; // of an earlier search
    const std::optional<HalfHeightSteps> steps{half_height_steps(loops, asked.all_round, Links, seam, asked.seam_painted,
        asked.thin, asked.hole_painted, {}, of_seam, limits, &beyond)};
    if (painted != nullptr)
        *painted = of_seam;
    return steps;
}

void check_nothing_beyond(const Beyond &beyond)
{
    CHECK(beyond.seam == 0.);
    CHECK(beyond.hidden == 0.);
}

bool same(const HalfHeightSteps &a, const HalfHeightSteps &b)
{
    return a.seam == b.seam && a.lines.size() == b.lines.size() && a.lengths == b.lengths && a.lower == b.lower &&
        a.upper == b.upper && a.hole == b.hole && a.moved.inner == b.moved.inner && a.moved.seam == b.moved.seam &&
        a.moved.hole == b.moved.hole;
}

Built built_from(const HalfHeightSteps &steps, const bool thin)
{
    Request request{steps.lengths, 0., Links};
    if (thin)
        request.thin = ThinWall{};
    const PlanResult planned{half_height(request)};
    REQUIRE(planned.plan.has_value());
    Plan plan{*planned.plan};
    steps.put_on(plan, thin);
    const std::optional<Built> built{build(steps.lines, plan, Links, steps.seam, nullptr, steps.lengths)};
    REQUIRE(built.has_value());
    return *built;
}

// Read from the path alone: the x of the middle of each change between two lines, in print order, with the outer one
// of the two counted from the external: 1 is the line beside it. Not those of the external.
std::vector<std::pair<std::size_t, double>> inner_steps(const Built &built, const std::size_t loops)
{
    std::vector<std::pair<std::size_t, double>> result;
    for (std::size_t i = 1; i < built.samples.size();) {
        const auto between{built.samples[i].between};
        if (!between) {
            ++i;
            continue;
        }
        const double from{built.samples[i - 1].point.x()};
        while (i < built.samples.size() && built.samples[i].between == between)
            ++i;
        const std::size_t outer{std::max(between->first, between->second)};
        if (outer + 1 < loops)
            result.emplace_back(loops - 1 - outer, (from + built.samples[i - 1].point.x()) / 2.);
    }
    return result;
}

// The arc of the external at which the lap on it starts, read from the path alone.
double start_of_outer_lap(const Built &built, const LoopLine &external, const std::size_t loop)
{
    const auto first{std::find_if(built.samples.begin(), built.samples.end(),
        [loop](const Sample &sample) { return sample.loop == loop && !sample.between; })};
    REQUIRE(first != built.samples.begin());
    REQUIRE(first != built.samples.end());
    const Vec2d point{std::prev(first)->point};
    double nearest{1e9}, arc{0.};
    for (std::size_t i = 0; i + 1 < external.points.size(); ++i) {
        const Vec2d along{external.points[i + 1] - external.points[i]};
        const double u{std::clamp((point - external.points[i]).dot(along) / along.squaredNorm(), 0., 1.)};
        if (const double distance{(external.points[i] + along * u - point).norm()}; distance < nearest) {
            nearest = distance;
            arc = external.arc[i] + along.norm() * u;
        }
    }
    return arc;
}

double apart(const double a, const double b, const double lap)
{
    const double way{std::abs(std::fmod(a - b, lap))};
    return std::min(way, lap - way);
}

// The farthest any change between inner lines is, in the built path, from where it is on lines with nothing in the way.
double farthest_inner_step(const HalfHeightSteps &steps, const double seam, const std::size_t all_round)
{
    Beyond beyond;
    const std::vector<LoopLine> plain{plate(std::vector<std::vector<Dent>>(steps.lines.size()))};
    const std::optional<HalfHeightSteps> normal{steps_with(plain, seam, {}, beyond, {all_round})};
    REQUIRE(normal.has_value());
    REQUIRE(normal->moved.inner == 0.);
    REQUIRE(normal->moved.seam == 0.);
    const auto places{inner_steps(built_from(steps, false), steps.lines.size())};
    const auto expected{inner_steps(built_from(*normal, false), steps.lines.size())};
    REQUIRE(places.size() == expected.size());
    REQUIRE(places.size() == 2 * (steps.lines.size() - 2));
    double farthest{0.};
    for (std::size_t i = 0; i < places.size(); ++i) {
        REQUIRE(places[i].first == expected[i].first);
        farthest = std::max(farthest, std::abs(places[i].second - expected[i].second));
    }
    return farthest;
}

} // namespace

TEST_CASE("Routes limits: there is none by default", "[Routes][Limits]")
{
    CHECK(MoveLimits{}.seam == Unlimited);
    CHECK(MoveLimits{}.hidden == Unlimited);
}

TEST_CASE("Routes limits: a seam moves no further than its limit", "[Routes][Limits]")
{
    const std::vector<LoopLine> loops{fin_loops(5.)};
    const double seam{fin_top(5.)}, lap{loops.back().arc.back()};
    Beyond beyond;
    const std::optional<HalfHeightSteps> free{steps_with(loops, seam, {}, beyond)};
    REQUIRE(free.has_value());
    check_nothing_beyond(beyond);
    const double way{free->moved.seam};
    REQUIRE(way > 5.);
    CHECK(apart(start_of_outer_lap(built_from(*free, false), loops.back(), 1), seam, lap) == Approx(way).margin(0.05));

    // The limit of the other kind says nothing here.
    for (const MoveLimits &limits : {MoveLimits{way + 0.1}, MoveLimits{way + 0.1, 0.01}, MoveLimits{Unlimited, 0.01}}) {
        const std::optional<HalfHeightSteps> steps{steps_with(loops, seam, limits, beyond)};
        REQUIRE(steps.has_value());
        CHECK(same(*steps, *free));
        check_nothing_beyond(beyond);
    }
    CHECK_FALSE(steps_with(loops, seam, {way - 0.1}, beyond).has_value());
    CHECK(beyond.seam == way);
    CHECK(beyond.hidden == 0.);
}

TEST_CASE("Routes limits: a place just inside the limit is taken", "[Routes][Limits]")
{
    // The search stops up to StepRefine past the first place which fits, which can be past the limit.
    std::size_t past{0};
    for (int i = 0; i < 12; ++i) {
        const std::vector<LoopLine> loops{fin_loops(5.)};
        const double seam{fin_top(5.) - 0.011 * i};
        INFO("seam " << seam);
        Beyond beyond;
        const std::optional<HalfHeightSteps> free{steps_with(loops, seam, {}, beyond)};
        REQUIRE(free.has_value());
        // The first place which fits, by itself.
        StepFinder finder{loops, 1, Links};
        const double sign{free->seam > seam ? 1. : -1.};
        double first{free->moved.seam};
        while (first > free->moved.seam - StepSearch) {
            finder.turn(0, seam + sign * (first - 0.001));
            const StepFinder::External fits{finder.external_fits(seam + sign * (first - 0.001), 0.)};
            if (!fits.onto || !fits.off)
                break;
            first -= 0.001;
        }
        const double limit{first + 0.02};
        past += free->moved.seam > limit;
        const std::optional<HalfHeightSteps> steps{steps_with(loops, seam, {limit}, beyond)};
        REQUIRE(steps.has_value());
        CHECK(steps->moved.seam <= limit + 1e-9);
        CHECK(std::abs(steps->seam - seam) <= limit + 1e-9);
        check_nothing_beyond(beyond);
    }
    CHECK(past > 0); // what the test is about
}

TEST_CASE("Routes limits: an inner line whose step is past the limit is left out, the others stay", "[Routes][Limits]")
{
    // Four lines; the two innermost ones leave the others around the seam, the innermost one over a longer way.
    const std::vector<LoopLine> loops{plate({{}, {}, {{-6., 6., 3.}}, {{-12., 12., 7.}}})};
    const double seam{at_x(0.)};
    Beyond beyond;
    const std::optional<HalfHeightSteps> free{steps_with(loops, seam, {}, beyond, {2})};
    REQUIRE(free.has_value());
    REQUIRE(free->lines.size() == 4);
    check_nothing_beyond(beyond);
    // About 6 mm each, 12 mm for the innermost one in all.
    REQUIRE(-free->lower[1] > 5.);
    REQUIRE(-free->lower[1] < 9.);
    REQUIRE(-free->lower[2] > 4.);
    REQUIRE(-free->lower[2] < 9.);
    const double whole{free->moved.inner};
    REQUIRE(whole > 10.5);
    CHECK(farthest_inner_step(*free, seam, 2) == Approx(whole).margin(0.15));

    const std::optional<HalfHeightSteps> inside{steps_with(loops, seam, {Unlimited, whole + 0.1}, beyond, {2})};
    REQUIRE(inside.has_value());
    CHECK(same(*inside, *free));
    check_nothing_beyond(beyond);

    // Each of the two moves by less than 10 mm from the one outside it: the whole way counts.
    const std::optional<HalfHeightSteps> limited{steps_with(loops, seam, {0.01, 10.}, beyond, {2})};
    REQUIRE(limited.has_value());
    REQUIRE(limited->lines.size() == 3);
    CHECK(limited->seam == seam);
    CHECK(limited->lower == std::vector<double>{free->lower[0], free->lower[1]});
    CHECK(limited->upper == std::vector<double>{free->upper[0], free->upper[1]});
    CHECK(beyond.hidden == whole);
    CHECK(beyond.seam == 0.);
    CHECK(farthest_inner_step(*limited, seam, 2) <= 10.);

    // Below the way of the outer one of the two: both are left out.
    const std::optional<HalfHeightSteps> none{steps_with(loops, seam, {Unlimited, 2.}, beyond, {2})};
    REQUIRE(none.has_value());
    CHECK(none->lines.size() == 2);
    CHECK(beyond.hidden == Approx(-free->lower[1]).margin(1e-9));
}

TEST_CASE("Routes limits: a late step off the outer line past the hidden limit moves the seam instead", "[Routes][Limits]")
{
    const std::vector<LoopLine> loops{fin_loops(1.)};
    // On the upper side, 3 mm before the fin: the step off would start on it.
    const double seam{20. + 20. + 10. - 3.};
    Beyond beyond;
    bool painted{false};
    const std::optional<HalfHeightSteps> late{steps_with(loops, seam, {}, beyond)};
    REQUIRE(late.has_value());
    REQUIRE(late->upper[0] > 1.);
    REQUIRE(late->moved.seam == 0.);
    const double way{late->upper[0]};

    const std::optional<HalfHeightSteps> moved{steps_with(loops, seam, {Unlimited, way / 2.}, beyond)};
    REQUIRE(moved.has_value());
    CHECK(moved->upper[0] == 0.);
    CHECK(moved->moved.seam > 0.);
    check_nothing_beyond(beyond); // it has its path

    // Counted once, as what stopped it in the end.
    CHECK_FALSE(steps_with(loops, seam, {moved->moved.seam / 2., way / 2.}, beyond).has_value());
    CHECK(beyond.seam == moved->moved.seam);
    CHECK(beyond.hidden == 0.);

    // A painted seam does not move: it is the limit which stops the path, and not the paint.
    CHECK_FALSE(steps_with(loops, seam, {Unlimited, way / 2.}, beyond, {1, true}, &painted).has_value());
    CHECK(beyond.hidden == way);
    CHECK(beyond.seam == 0.);
    CHECK_FALSE(painted);
    CHECK(steps_with(loops, seam, {Unlimited, way + 0.1}, beyond, {1, true}, &painted).has_value());
}

TEST_CASE("Routes limits: the step onto the second outer line of a thin wall has the limit of the seam", "[Routes][Limits]")
{
    // The hole's line leaves the others behind the seam.
    const std::vector<LoopLine> loops{plate({{}, {}, {{0., 16., 3.}}}, true)};
    const double seam{at_x(0.)};
    Beyond beyond;
    const std::optional<HalfHeightSteps> free{steps_with(loops, seam, {}, beyond, {3, false, true})};
    REQUIRE(free.has_value());
    REQUIRE(free->hole > 8.);
    const std::optional<HalfHeightSteps> inside{
        steps_with(loops, seam, {free->hole + 0.1, 0.01}, beyond, {3, false, true})};
    REQUIRE(inside.has_value());
    CHECK(same(*inside, *free));
    check_nothing_beyond(beyond);
    CHECK_FALSE(steps_with(loops, seam, {5.}, beyond, {3, false, true}).has_value());
    CHECK(beyond.seam == free->hole);
    CHECK(beyond.hidden == 0.);

    // A painted seam which fits is where its owner wants it; one which does not fit there helps nothing.
    const Asked at_paint{3, false, true, -20.};
    const std::optional<HalfHeightSteps> painted{steps_with(loops, seam, {5.}, beyond, at_paint)};
    REQUIRE(painted.has_value());
    CHECK(painted->hole > 100.); // on, round the wall
    check_nothing_beyond(beyond);
    CHECK_FALSE(steps_with(loops, seam, {5.}, beyond, {3, false, true, 8.}).has_value());
    CHECK(beyond.seam == free->hole);

    // Two inner lines, the step between them moved: the step onto the hole's line follows it by as much.
    const std::vector<LoopLine> carried{plate({{}, {}, {{-1., 12., 3.}}, {{-1., 10., 6.}}}, true)};
    const std::optional<HalfHeightSteps> follows{steps_with(carried, seam, {}, beyond, {4, false, true})};
    REQUIRE(follows.has_value());
    REQUIRE(follows->hole < 0.5);
    REQUIRE(follows->upper[1] > 6.);
    CHECK_FALSE(steps_with(carried, seam, {5.}, beyond, {4, false, true}).has_value());
    CHECK(beyond.seam == Approx(follows->upper[1] + follows->hole).margin(1e-9));
    // And a hidden step past its limit leaves such a wall without a path.
    CHECK_FALSE(steps_with(carried, seam, {Unlimited, 5.}, beyond, {4, false, true}).has_value());
    CHECK(beyond.hidden == follows->upper[1]);
    CHECK(beyond.seam == 0.);
}

namespace {

using PlanOf = PlanResult (*)(const Request &);
struct Mode
{
    const char *name;
    PlanOf plan;
    bool together;
};
constexpr Mode Modes[]{{"half loops", half_loops, false}, {"one crossing", one_crossing, true},
    {"half height + half loops", half_height_half_loops, false}};

// A path of move_steps() and what it says.
struct MovedPath
{
    std::optional<Built> built;
    Moved moved;
    Beyond beyond{99., 99.};
    double seam;
    Request request;
};

MovedPath moved_path(const Mode &mode, const std::vector<LoopLine> &loops, const double seam, const double offset,
    const MoveLimits &limits)
{
    Request request{{}, offset, Links};
    for (const LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    const PlanResult planned{mode.plan(request)};
    REQUIRE(planned.plan.has_value());
    MovedPath result;
    result.seam = seam;
    result.request = request;
    Plan plan;
    bool painted{false};
    Refusal refusal{Refusal::None};
    result.built = move_steps(loops, mode.plan, mode.together, result.request, result.seam, false, plan, result.moved,
        painted, refusal, limits, &result.beyond);
    return result;
}

// Three perimeters around an equilateral triangle of 40 mm, whose corners take no step.
std::vector<LoopLine> triangle_loops()
{
    const double s{spacing()}, side{40.}, high{std::sqrt(3.) / 2. * side};
    std::vector<LoopLine> loops;
    for (int i = 2; i >= 0; --i) {
        const double d{i * s};
        loops.push_back(loop_of(
            {{std::sqrt(3.) * d, d}, {side - std::sqrt(3.) * d, d}, {side / 2., high - 2. * d}}, i == 0));
    }
    return loops;
}

bool same(const Built &a, const Built &b)
{
    return a.samples.size() == b.samples.size() &&
        std::equal(a.samples.begin(), a.samples.end(), b.samples.begin(), [](const Sample &one, const Sample &other) {
            return one.point == other.point && one.section == other.section && one.z == other.z;
        });
}

} // namespace

TEST_CASE("Routes limits: the modes which read the offset move nothing further than its limit", "[Routes][Limits]")
{
    const std::vector<LoopLine> loops{triangle_loops()};
    for (const Mode &mode : Modes) {
        INFO(mode.name);
        // The offset on a corner, then the seam on one.
        for (const bool of_seam : {false, true}) {
            INFO((of_seam ? "seam" : "crossing"));
            const double seam{of_seam ? 42.5 : 20.}, offset{of_seam ? 60. : 20.};
            const MovedPath free{moved_path(mode, loops, seam, offset, {})};
            REQUIRE(free.built.has_value());
            check_nothing_beyond(free.beyond);
            const double way{of_seam ? free.moved.seam : free.moved.inner};
            REQUIRE(way > 0.5);
            REQUIRE((of_seam ? free.moved.inner : free.moved.seam) == 0.);
            const auto limited = [&](const double limit, const double other) {
                return moved_path(mode, loops, seam, offset,
                    of_seam ? MoveLimits{limit, other} : MoveLimits{other, limit});
            };
            const MovedPath inside{limited(way + 0.1, 0.01)};
            REQUIRE(inside.built.has_value());
            CHECK(same(*inside.built, *free.built));
            CHECK(inside.seam == free.seam);
            check_nothing_beyond(inside.beyond);

            const MovedPath refused{limited(way - 0.1, Unlimited)};
            CHECK_FALSE(refused.built.has_value());
            CHECK((of_seam ? refused.beyond.seam : refused.beyond.hidden) == Approx(way).margin(1e-9));
            CHECK((of_seam ? refused.beyond.hidden : refused.beyond.seam) == 0.);
        }
    }
}

TEST_CASE("Routes limits: a crossing carried along by the one outside it counts its whole way", "[Routes][Limits]")
{
    // Half height + half loops. The outer crossing, at x = 0, has to move by about 6 mm; the inner one, which is
    // reckoned from it, by another 6.
    const Mode &mode{Modes[2]};
    const double seam{at_x(-35.)}, offset{35.};
    const std::vector<LoopLine> loops{plate({{}, {}, {{-20., 3.5, 3.}}, {{-25., 14.6, 8.}}})};
    const MovedPath free{moved_path(mode, loops, seam, offset, {})};
    REQUIRE(free.built.has_value());
    REQUIRE(free.request.moves.size() == 4);
    const double outer{free.request.moves[1]}, inner{free.request.moves[0]};
    REQUIRE(outer > 5.);
    REQUIRE(outer < 8.);
    REQUIRE(inner > 4.);
    REQUIRE(inner < 8.);
    REQUIRE(outer + inner > 10.5);

    const MovedPath inside{moved_path(mode, loops, seam, offset, {Unlimited, outer + inner + 0.1})};
    REQUIRE(inside.built.has_value());
    CHECK(same(*inside.built, *free.built));
    const MovedPath refused{moved_path(mode, loops, seam, offset, {Unlimited, 10.})};
    CHECK_FALSE(refused.built.has_value());
    CHECK(refused.beyond.hidden == Approx(outer + inner).margin(1e-9));
    CHECK(refused.beyond.seam == 0.);
}

TEST_CASE("Routes limits: a crossing past its limit one way is moved back the other way", "[Routes][Limits]")
{
    // As above, but the innermost line is beside the next one again further back: the nearest way of the inner
    // crossing ends about 11 mm past its place, the other one about 9 mm before it.
    const Mode &mode{Modes[2]};
    const double seam{at_x(-45.)}, offset{45.};
    const std::vector<LoopLine> loops{plate({{}, {}, {{-30., 3.5, 3.}}, {{-30., -0.5, 3.}, {-0.5, 13.1, 8.}}})};
    const MovedPath free{moved_path(mode, loops, seam, offset, {})};
    REQUIRE(free.built.has_value());
    const double outer{free.request.moves[1]}, inner{free.request.moves[0]};
    REQUIRE(outer > 5.);
    REQUIRE(inner > 3.);
    const double limit{outer + inner - 0.5};
    const MovedPath back{moved_path(mode, loops, seam, offset, {Unlimited, limit})};
    REQUIRE(back.built.has_value());
    CHECK(back.request.moves[1] == outer);
    CHECK(back.request.moves[0] < 0.);
    CHECK(std::abs(back.request.moves[0] + outer) <= limit + 1e-9);
    check_nothing_beyond(back.beyond);
}

// ---- Which lines a wall takes ----

namespace {

ExtrusionLoop to_loop(const LoopLine &line, const std::uint16_t index)
{
    Polyline polyline;
    for (const Vec2d &point : line.points)
        polyline.points.emplace_back(Point::new_scale(point.x(), point.y()));
    const ExtrusionRole role{index == 0 ? ExtrusionRole::ExternalPerimeter :
            index == 1 ? ExtrusionRole::FirstInternalPerimeter : ExtrusionRole::SecondInternalPerimeter};
    return ExtrusionLoop{ExtrusionPath{std::move(polyline),
        ExtrusionAttributes{role, ExtrusionFlow{LayerHeight * spacing(), float(Width), float(LayerHeight)}, index}}};
}

// The line of a circle of this radius from one angle to the other, degrees, closed by its chord.
LoopLine arc_line(const double radius, const double from, const double to)
{
    std::vector<Vec2d> points;
    const int segments{int(std::ceil((to - from) / 2.))};
    const bool whole{to - from >= 360.};
    for (int i = 0; i <= segments - (whole ? 1 : 0); ++i) {
        const double angle{(from + (to - from) * i / segments) * PI / 180.};
        points.emplace_back(radius * Vec2d{std::cos(angle), std::sin(angle)});
    }
    return loop_of(points, false);
}

// The walls after the second pass, every external printed counter-clockwise. `seams`: by the radius of its external.
struct Searched
{
    WallSearch search;
    std::vector<std::vector<const ExtrusionLoop *>> walls;
};
Searched walls_with(const ExtrusionEntityCollection &island, const std::function<Vec2d(double)> &seam_at,
    const MoveLimits &limits)
{
    Searched result{find_walls(island, LayerHeight), {}};
    extend_at_seam(result.search, island, LayerHeight, [&](const ExtrusionLoop &external) {
        return SeamStart{seam_at(unscaled(external.first_point()).norm()), false, false};
    }, Links.link, Links.ramp, {}, limits);
    for (const Wall &wall : result.search.walls)
        result.walls.push_back(wall.loops);
    return result;
}

const ExtrusionLoop *line_of(const ExtrusionEntityCollection &island, const std::size_t i)
{
    return static_cast<const ExtrusionLoop *>(island.entities[i]);
}

Vec2d on_circle(const double radius, const double degrees)
{
    return radius * Vec2d{std::cos(degrees * PI / 180.), std::sin(degrees * PI / 180.)};
}

using WallLoops = std::vector<std::vector<const ExtrusionLoop *>>;

} // namespace

TEST_CASE("Routes limits: a line past the limit of one wall goes to another one", "[Routes][Limits][Walls]")
{
    // A contour and a hole with a line between them on one side only. Both seams have to move to it: that of the
    // contour, which comes first, by about 16 mm, that of the hole by 2.
    ExtrusionEntityCollection island;
    island.append(to_loop(arc_line(10., 0., 360.), 0));
    ExtrusionLoop hole{to_loop(arc_line(9.2, 0., 360.), 0)};
    hole.reverse_loop();
    island.append(hole);
    island.append(to_loop(arc_line(9.6, 60., 200.), 1));
    const auto seam_at = [](const double radius) { return on_circle(radius, radius > 9.6 ? 0. : 80.); };
    REQUIRE(find_walls(island, LayerHeight).walls.empty());

    const Searched free{walls_with(island, seam_at, {})};
    CHECK(free.walls == WallLoops{{line_of(island, 2), line_of(island, 0)}});
    CHECK(free.search.out_of_reach.empty());

    const Searched limited{walls_with(island, seam_at, {8.})};
    CHECK(limited.walls == WallLoops{{line_of(island, 2), line_of(island, 1)}});
    CHECK(limited.search.out_of_reach.empty());

    // Out of the reach of both: as if the line were not there, and it is noted.
    const Searched none{walls_with(island, seam_at, {0.5})};
    CHECK(none.walls.empty());
    CHECK(none.search.refused.size() == 2);
    REQUIRE_FALSE(none.search.out_of_reach.empty());
    for (const OutOfReach &note : none.search.out_of_reach) {
        CHECK(note.line == line_of(island, 2));
        CHECK(note.beyond.hidden == 0.);
        CHECK(note.beyond.seam > 0.5);
    }
}

TEST_CASE("Routes limits: of two lines the one within the limit in both halves is taken", "[Routes][Limits][Walls]")
{
    // Two second internals. The steps onto the first are 1.5 mm and 39 mm away, those onto the other 21 and 24 mm.
    ExtrusionEntityCollection island;
    island.append(to_loop(arc_line(10., 0., 360.), 0));
    island.append(to_loop(arc_line(9.6, 0., 360.), 1));
    island.append(to_loop(arc_line(9.2, 20., 130.), 2));
    island.append(to_loop(arc_line(9.2, 140., 220.), 2));
    const auto seam_at = [](const double radius) { return on_circle(radius, 0.); };
    const auto wall_with = [&island](const std::size_t line) {
        return WallLoops{{line_of(island, line), line_of(island, 1), line_of(island, 0)}};
    };

    const Searched free{walls_with(island, seam_at, {})};
    CHECK(free.walls == wall_with(2));
    // The limit of the seam says nothing here.
    CHECK(walls_with(island, seam_at, {0.1}).walls == wall_with(2));
    const Searched limited{walls_with(island, seam_at, {Unlimited, 30.})};
    CHECK(limited.walls == wall_with(3));
    CHECK(limited.search.out_of_reach.empty());

    // Neither: the wall goes on without, and one note says how far the nearer one is.
    const Searched none{walls_with(island, seam_at, {Unlimited, 5.})};
    CHECK(none.walls == WallLoops{{line_of(island, 1), line_of(island, 0)}});
    REQUIRE(none.search.out_of_reach.size() == 1);
    const OutOfReach &note{none.search.out_of_reach.front()};
    CHECK(note.line == line_of(island, 3));
    CHECK(note.external == line_of(island, 0));
    CHECK(note.beyond.seam == 0.);
    CHECK(note.beyond.hidden > 20.);
    CHECK(note.beyond.hidden < 28.);
}

TEST_CASE("Routes limits: a line past the limit by less than the error of the estimate is left to the exact search",
          "[Routes][Limits][Walls]")
{
    // The first internal is beside the external from x = 5 on.
    const std::vector<LoopLine> loops{plate({{}, {{-20., 5., 3.}}})};
    ExtrusionEntityCollection island;
    island.append(to_loop(loops[1], 0));
    island.append(to_loop(loops[0], 1));
    const auto seam_at = [](double) { return Vec2d{0., 0.}; };
    Beyond beyond;
    const std::optional<HalfHeightSteps> exact{steps_with(loops, at_x(0.), {}, beyond)};
    REQUIRE(exact.has_value());
    const Searched none{walls_with(island, seam_at, {0.5})};
    REQUIRE(none.walls.empty());
    REQUIRE(none.search.out_of_reach.size() == 1);
    const double estimate{none.search.out_of_reach.front().beyond.seam};
    REQUIRE(estimate > 5.);

    const double limit{estimate - 0.3};
    REQUIRE(exact->moved.seam < limit);
    CHECK(walls_with(island, seam_at, {limit}).walls.size() == 1);
    CHECK(steps_with(loops, at_x(0.), {limit}, beyond).has_value());
    CHECK(walls_with(island, seam_at, {estimate - StepZoneSample - 0.1}).walls.empty());
}

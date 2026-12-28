// Continuous routes: how far a step of a path and the seam may move.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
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
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/libslic3r.h"
#include "route_fixtures.hpp"
#include "test_data.hpp"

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
    CHECK(beyond.at_paint == 0.);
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

    // A painted seam does not move: it is the limit which stops the path, and not the paint. It is told on its own,
    // as the wall has no path.
    CHECK_FALSE(steps_with(loops, seam, {Unlimited, way / 2.}, beyond, {1, true}, &painted).has_value());
    CHECK(beyond.at_paint == way);
    CHECK(beyond.hidden == 0.);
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

TEST_CASE("Routes limits: on a thin wall the hole's seam counts what the outer seam carries it along", "[Routes][Limits]")
{
    const double seam{at_x(0.)};
    Beyond beyond;
    const Asked thin{3, false, true};
    const std::vector<LoopLine> plain{plate({{}, {}, {}}, true)};
    const std::optional<HalfHeightSteps> normal{steps_with(plain, seam, {}, beyond, thin)};
    REQUIRE(normal.has_value());
    const Built usual{built_from(*normal, true)};
    // Read from the path alone: how far the step onto the hole's line is from its place.
    const auto hole_way = [&usual](const HalfHeightSteps &steps) {
        const auto join{inner_steps(built_from(steps, true), 3)}, at{inner_steps(usual, 3)};
        REQUIRE(join.size() == 1);
        REQUIRE(at.size() == 1);
        return join.front().second - at.front().second;
    };

    // The line between leaves the outer one around the seam: the seam moves forwards. The hole's line leaves it
    // where the step onto it is then.
    const std::vector<LoopLine> both{plate({{}, {{-12., 4., 3.}}, {{8., 18., 3.}}}, true)};
    const std::optional<HalfHeightSteps> free{steps_with(both, seam, {}, beyond, thin)};
    REQUIRE(free.has_value());
    check_nothing_beyond(beyond);
    const double seam_way{start_of_outer_lap(built_from(*free, true), both.back(), 2) -
        start_of_outer_lap(usual, plain.back(), 2)};
    const double whole{hole_way(*free)};
    REQUIRE(seam_way > 5.);
    REQUIRE(free->moved.hole > 5.);
    // The dents make the lines a little longer than the plain ones, and so their steps.
    CHECK(whole == Approx(free->moved.seam + free->moved.hole).margin(0.2));

    // Each of the two is inside this limit, their sum is not.
    const double each{std::max(free->moved.seam, free->moved.hole) + 0.1};
    REQUIRE(whole > each + 2.);
    CHECK_FALSE(steps_with(both, seam, {each}, beyond, thin).has_value());
    CHECK(beyond.seam == Approx(whole).margin(0.2));
    CHECK(beyond.hidden == 0.);
    // The way which is told is enough.
    const std::optional<HalfHeightSteps> enough{steps_with(both, seam, {beyond.seam}, beyond, thin)};
    REQUIRE(enough.has_value());
    CHECK(same(*enough, *free));

    // The outer line has a fin of 5 mm behind the seam, which the line beside it does not follow: 10 mm of a way
    // along the outer line which are no way for the hole. The seam moves backwards, over the fin, and is not taken
    // off the hole's step: the hole's seam would end past the limit.
    const std::vector<LoopLine> back{plate({{{-4.5, -4., -5.}}, {{0., 20., 3.}}, {{-8., 30., 6.}}}, true)};
    const double behind_fin{seam + 10.};
    const std::optional<HalfHeightSteps> taken{steps_with(back, behind_fin, {}, beyond, thin)};
    REQUIRE(taken.has_value());
    REQUIRE(taken->seam < behind_fin - 10.);
    std::size_t found{0};
    for (const double limit : {taken->moved.seam + 0.1, taken->moved.seam + 3., taken->hole}) {
        INFO("limit " << limit);
        const std::optional<HalfHeightSteps> inside{steps_with(back, behind_fin, {limit}, beyond, thin)};
        if (!inside) {
            CHECK(beyond.seam == taken->hole);
            continue;
        }
        ++found;
        CHECK(inside->moved.seam <= limit);
        CHECK(std::abs(hole_way(*inside)) <= limit);
    }
    CHECK(found > 0);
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

// ---- In a print ----

namespace {

using namespace RouteTest;

// prism() and rubbing_moves() are those of test_route_halves.cpp.
// Upright bodies over an outline.
TriangleMesh prism(const ExPolygon &shape, const double height)
{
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
    for (const Polygon &hole : shape.holes)
        its_merge(its, wall_strip(hole, 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

TriangleMesh prism(const std::initializer_list<Vec2d> &outline, const double height = 1.)
{
    ExPolygon shape;
    for (const Vec2d &point : outline)
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    return prism(shape, height);
}

// The lowered extrusions of a print which pass something of their layer that already stands higher than they do,
// closer than the radius of the flat of the nozzle (1 mm across) and half the width of that bead. Only what
// earlier unbroken extrusions laid counts: a path climbs its own ramp. `counts`: whether what starts there counts.
std::size_t rubbing_moves(
    const std::string &gcode, const std::function<bool(const Vec2d &)> &counts = [](const Vec2d &) { return true; })
{
    struct Bead
    {
        Linef line;
        double top, half_width;
        std::size_t run;
    };
    std::vector<Bead> laid; // on this layer
    double layer_z{0.}, width{0.};
    std::size_t run{0}, result{0};
    bool open{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.text.rfind(";Z:", 0) == 0) {
            layer_z = std::stod(line.text.substr(3));
            laid.clear();
        } else if (line.text.rfind(";WIDTH:", 0) == 0) {
            width = std::stod(line.text.substr(7));
        }
        if (line.kind == MoveKind::Extrusion) {
            if (!open)
                ++run;
            open = true;
            const Vec2d from{before.x, before.y}, to{line.x, line.y};
            const double low{std::min(before.z, line.z)};
            if (low < layer_z - 0.001) {
                const int samples{std::max(1, int(std::ceil((to - from).norm() / 0.2)))};
                bool rubs{false};
                for (int i = 0; i <= samples && !rubs; ++i) {
                    const Vec2d point{from + (to - from) * (double(i) / samples)};
                    rubs = std::any_of(laid.begin(), laid.end(), [&](const Bead &bead) {
                        const double reach{.5 + bead.half_width - 0.001};
                        return bead.run != run && bead.top > low + 0.001 &&
                            line_alg::distance_to_squared(bead.line, point) < reach * reach;
                    });
                }
                result += rubs;
            }
            if (counts(from))
                laid.push_back({{from, to}, std::max(before.z, line.z), width / 2., run});
        } else if (line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction) {
            open = false;
        }
        before = line;
    }
    return result;
}


const std::vector<std::string> Generators{"classic", "arachne"};

// 1 mm high, the seam at the rear, relative E so that layers can be compared.
std::unique_ptr<Sliced> printed(
    const std::string &generator, const std::string &route, const TriangleMesh &mesh, const Items &more = {})
{
    Items items{{"perimeter_generator", generator}, {"continuous_route", route}, {"seam_position", "rear"},
        {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}, {"gcode_resolution", "0"}};
    items.insert(items.end(), more.begin(), more.end());
    return slice_mesh(config_with(items), mesh);
}

std::string mm(const double value) { return std::to_string(value); }

const PrintObject &object_of(const Sliced &sliced) { return *sliced.print.objects().front(); }

std::size_t layers_of(const Sliced &sliced) { return object_of(sliced).layers().size() - 1; } // of a route

Report report_of(const Sliced &sliced)
{
    const Planned planned{sliced.print};
    return only_report(planned.planner, &object_of(sliced));
}

// A square with a fin on its rear side, on whose top the seam is. The first internal does not go into the fin.
TriangleMesh fin_body()
{
    return prism({{-10., -10.}, {10., -10.}, {10., 10.}, {0.45, 10.}, {0.45, 15.}, {0., 15.05}, {-0.45, 15.},
        {-0.45, 10.}, {-10., 10.}});
}

// The seam is in a notch, on a corner where no joint fits.
TriangleMesh notch_body()
{
    return prism({{-10., -10.}, {10., -10.}, {10., 10.}, {0.6, 10.}, {0., 8.}, {-0.6, 10.}, {-10., 10.}});
}

// The seam is on a small bump, between whose corners no step fits.
TriangleMesh bump_body()
{
    return prism({{-10., -10.}, {10., -10.}, {10., 10.}, {0.8, 10.}, {0.8, 11.5}, {0., 11.55}, {-0.8, 11.5},
        {-0.8, 10.}, {-10., 10.}});
}

// A round body with the seam at the rear and a tab half a lap from there, at the offset.
TriangleMesh tab_body()
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{-1.4, -11.9}, Vec2d{-1.4, -14.}, Vec2d{1.4, -14.}, Vec2d{1.4, -11.9}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    for (int angle = -81; angle <= 261; angle += 3)
        shape.contour.points.emplace_back(
            Point::new_scale(12. * std::cos(angle * PI / 180.), 12. * std::sin(angle * PI / 180.)));
    return prism(shape, 1.);
}

// A bar at the rear with the seam in it, which goes on into a square at one end. The second internal is in the
// square only.
TriangleMesh neck_body()
{
    return prism({{8., -20.}, {28., -20.}, {28., 0.6}, {8., 1.}, {0.2, 1.}, {0., 1.02}, {-0.2, 1.}, {-8., 1.},
        {-8., -0.8}, {8., -0.8}});
}

// A thin ring whose hole has a small dent 8 mm to either side of the seam, where the step onto its line would be.
TriangleMesh dented_ring()
{
    ExPolygon shape;
    Polygon hole;
    for (int angle = 0; angle < 360; ++angle) {
        const Vec2d along{std::cos(angle * PI / 180.), std::sin(angle * PI / 180.)};
        const double off{std::abs(angle - 90.) * PI / 180. * 12.};
        const double radius{off >= 8. && off <= 9. ? 10.1 : 10.3};
        if (angle % 2 == 0)
            shape.contour.points.emplace_back(Point::new_scale(12. * along.x(), 12. * along.y()));
        hole.points.emplace_back(Point::new_scale(radius * along.x(), radius * along.y()));
    }
    hole.make_clockwise();
    shape.holes = {hole};
    return prism(shape, 1.);
}

// The lines of a layer with one island, in mm of the object.
std::vector<const ExtrusionLoop *> loops_of(const Sliced &sliced, const std::size_t layer, const bool external)
{
    std::vector<const ExtrusionLoop *> result;
    for (const LayerRegion *region : object_of(sliced).layers()[layer]->regions())
        for (const ExtrusionEntity *island : region->perimeters().entities)
            for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection &>(*island).entities)
                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                    loop != nullptr && loop->paths.front().role().is_external() == external)
                    result.push_back(loop);
    return result;
}

struct OnLoop
{
    double distance, arc;
};
OnLoop on_loop(const ExtrusionLoop &loop, const Vec2d &point)
{
    const Points points{loop.as_polyline().points};
    OnLoop result{1e9, 0.};
    double arc{0.};
    for (std::size_t i = 1; i < points.size(); ++i) {
        const Vec2d from{unscaled(points[i - 1])}, along{unscaled(points[i]) - from};
        const double u{std::clamp((point - from).dot(along) / along.squaredNorm(), 0., 1.)};
        if (const double distance{(from + along * u - point).norm()}; distance < result.distance)
            result = {distance, arc + u * along.norm()};
        arc += along.norm();
    }
    return result;
}

// Where the G-code of a layer starts on this line: the first extrusion which runs along it, as an arc of it. After a
// change of perimeter that is up to about 1 mm early, as the S-curve comes in flat.
double start_on(const Sliced &sliced, const std::size_t layer, const ExtrusionLoop &loop)
{
    const Vec2d shift{unscaled(object_of(sliced).instances().front().shift)};
    GcodeLine before;
    for (const GcodeLine &line : parse(sliced.gcode)) {
        if (line.layer == int(layer) && is_wall(line)) {
            const OnLoop from{on_loop(loop, Vec2d{before.x, before.y} - shift)};
            const OnLoop to{on_loop(loop, Vec2d{line.x, line.y} - shift)};
            if (from.distance < 0.02 && to.distance < 0.02)
                return from.arc;
        }
        before = line;
    }
    FAIL("nothing runs along this line");
    return 0.;
}

// How far the G-code of a layer starts on its external from where it does with the route off.
double seam_way(const Sliced &sliced, const Sliced &off, const std::size_t layer)
{
    const ExtrusionLoop &external{*loops_of(off, layer, true).front()};
    return apart(start_on(sliced, layer, external), start_on(off, layer, external), unscaled(external.length()));
}

// The farthest way, along the outer one of the two lines, from the seam to a change between the innermost line of the
// path and the next one, read from the G-code. Without anything in its way it is within a link and the ramp.
double inner_way(const Sliced &sliced, const Sliced &off, const std::size_t layer, const Route &route)
{
    const Vec2d shift{unscaled(object_of(sliced).instances().front().shift)};
    const ExtrusionLoop &inner{*route.members.front()}, &outer{*route.members[1]};
    const ExtrusionLoop &external{*loops_of(off, layer, true).front()};
    // The seam, on the line which is stepped onto.
    double arc{start_on(off, layer, external)};
    const Points points{external.as_polyline().points};
    Vec2d seam{unscaled(points.front())};
    for (std::size_t i = 1; i < points.size(); ++i) {
        const Vec2d along{unscaled(points[i]) - unscaled(points[i - 1])};
        if (arc <= along.norm()) {
            seam = unscaled(points[i - 1]) + along.normalized() * arc;
            break;
        }
        arc -= along.norm();
    }
    const double at_seam{on_loop(outer, seam).arc}, lap{unscaled(outer.length())};
    // Where the path leaves one of the two lines and is on the other one next.
    double farthest{0.};
    int on{-1};
    Vec2d last{Vec2d::Zero()};
    for (const GcodeLine &line : parse(sliced.gcode)) {
        if (line.layer != int(layer) || !is_wall(line))
            continue;
        const Vec2d point{Vec2d{line.x, line.y} - shift};
        const int now{on_loop(inner, point).distance < 0.02 ? 0 : on_loop(outer, point).distance < 0.02 ? 1 : -1};
        if (now < 0)
            continue;
        if (on >= 0 && now != on)
            farthest = std::max(farthest, apart(on_loop(outer, (last + point) / 2.).arc, at_seam, lap));
        on = now;
        last = point;
    }
    return farthest;
}

std::map<int, double> plastic_by_layer(const std::string &gcode)
{
    std::map<int, double> result;
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line))
            result[line.layer] += line.e;
    return result;
}

// Every line once in all, and no lowered nozzle beside what is finished.
void check_printed(const Sliced &sliced, const Sliced &off)
{
    CHECK(rubbing_moves(sliced.gcode) == 0);
    const std::map<int, double> of{plastic_by_layer(sliced.gcode)}, expected{plastic_by_layer(off.gcode)};
    REQUIRE(of.size() == expected.size());
    for (const auto &[layer, plastic] : expected) {
        INFO("layer " << layer);
        // The links of Half loops and One crossing leave up to 1.6 % out at the notch, with or without a limit.
        CHECK(of.at(layer) == Approx(plastic).epsilon(0.02));
    }
}

// `estimated`: the wall was not claimed at all, so that the way is that of extend_at_seam(), which is up to 1.5 mm
// too long, never too short.
void check_counted(const Report::MovedSteps &steps, const std::size_t layers, const double z, const double way,
    const bool estimated)
{
    CHECK(steps.layers == layers);
    CHECK(steps.z == Approx(z));
    CHECK(steps.mm > way - 0.01);
    CHECK(steps.mm < way + (estimated ? 1.5 : 0.01));
}

void check_none(const Report::MovedSteps &steps) { CHECK(steps.layers == 0); }

} // namespace

TEST_CASE("Routes limits: a wall whose seam would move too far has no path", "[Routes][Limits][Gcode]")
{
    for (const std::string &generator : Generators)
        for (const std::string route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"})
            {
                // Only Half height takes the line which does not go into the fin.
                const bool fin{route == "half_height"};
                INFO(generator << ", " << route);
                const TriangleMesh mesh{
                    fin ? fin_body() : route == "half_height_half_loops" ? bump_body() : notch_body()};
                const auto off{printed(generator, "off", mesh)};
                const auto free{printed(generator, route, mesh)};
                const Report without{report_of(*free)};
                const std::size_t layers{layers_of(*free)};
                REQUIRE(without.moved_seam.layers == layers);
                const double needed{without.moved_seam.mm};
                REQUIRE(needed > (fin ? 5. : 0.9));
                check_none(without.beyond_seam);
                check_none(without.beyond_hidden);
                CHECK(seam_way(*free, *off, 1) > needed / 2.);
                CHECK(seam_way(*free, *off, 1) < needed + 1.5); // a link comes in flat
                check_printed(*free, *off);

                const double limit{fin ? 5. : needed / 2.};
                const auto limited{printed(generator, route, mesh, {{"continuous_route_max_seam_move", mm(limit)}})};
                const Report report{report_of(*limited)};
                CHECK(report.routed_layers == 0);
                check_none(report.moved_seam);
                check_counted(report.beyond_seam, layers, 0.4, needed, fin);
                check_none(report.beyond_hidden);
                check_printed(*limited, *off);
                for (std::size_t layer = 1; layer <= layers; ++layer)
                    CHECK(seam_way(*limited, *off, layer) < 0.05);
                // As without a place for any other reason.
                if (route == "half_loops" || route == "one_crossing")
                    CHECK(wall_moves(parse(limited->gcode)) == wall_moves(parse(off->gcode)));

                // Above every move, and that of the other steps: nothing changes.
                for (const Items &items : {Items{{"continuous_route_max_seam_move", mm(needed + 1.)}},
                         Items{{"continuous_route_max_seam_move", "0"}, {"continuous_route_max_step_move", "500"}}})
                    CHECK(body_of(printed(generator, route, mesh, items)->gcode) == body_of(free->gcode));
            }
}

TEST_CASE("Routes limits: a crossing which would move too far leaves its wall without a path", "[Routes][Limits][Gcode]")
{
    for (const std::string &generator : Generators)
        for (const std::string route : {"half_loops", "one_crossing", "half_height_half_loops"}) {
            INFO(generator << ", " << route);
            const auto off{printed(generator, "off", tab_body())};
            const auto free{printed(generator, route, tab_body())};
            const Report without{report_of(*free)};
            const std::size_t layers{layers_of(*free)};
            REQUIRE(without.moved_inner.layers == layers);
            REQUIRE(without.moved_seam.layers == 0);
            const double needed{without.moved_inner.mm};
            REQUIRE(needed > 1.);

            const auto limited{
                printed(generator, route, tab_body(), {{"continuous_route_max_step_move", mm(needed / 2.)}})};
            const Report report{report_of(*limited)};
            CHECK(report.routed_layers == 0);
            check_none(report.moved_inner);
            // Of the first layer the lines are a little different.
            CHECK(report.beyond_hidden.layers == layers);
            CHECK(report.beyond_hidden.mm == Approx(needed).margin(0.6));
            check_none(report.beyond_seam);
            check_printed(*limited, *off);
            if (route != "half_height_half_loops")
                CHECK(wall_moves(parse(limited->gcode)) == wall_moves(parse(off->gcode)));

            for (const Items &items : {Items{{"continuous_route_max_step_move", mm(needed + 1.)}},
                     Items{{"continuous_route_max_seam_move", "0.1"}}})
                CHECK(body_of(printed(generator, route, tab_body(), items)->gcode) == body_of(free->gcode));
        }
}

TEST_CASE("Routes limits: in Half height only the line whose step would move too far leaves the path",
          "[Routes][Limits][Gcode]")
{
    for (const std::string &generator : Generators) {
        INFO(generator);
        const auto off{printed(generator, "off", neck_body())};
        const auto free{printed(generator, "half_height", neck_body())};
        const Planned planned{free->print};
        const Report without{only_report(planned.planner, &object_of(*free))};
        const std::size_t layers{layers_of(*free)};
        REQUIRE(without.moved_inner.layers == layers);
        REQUIRE(without.moved_seam.layers == 0);
        const double needed{without.moved_inner.mm};
        REQUIRE(needed > 5.);
        for (std::size_t layer = 1; layer <= layers; ++layer) {
            const Route *route{route_of(free->print, planned.planner, layer)};
            REQUIRE(route != nullptr);
            REQUIRE(route->members.size() == 3);
            CHECK(inner_way(*free, *off, layer, *route) > 5.);
        }

        const auto limited{printed(generator, "half_height", neck_body(), {{"continuous_route_max_step_move", "4"}})};
        const Planned with_limit{limited->print};
        const Report report{only_report(with_limit.planner, &object_of(*limited))};
        CHECK(report.routed_layers == layers);
        check_none(report.moved_inner);
        CHECK(report.beyond_hidden.layers == layers);
        CHECK(report.beyond_hidden.z == Approx(0.4));
        CHECK(report.beyond_hidden.mm > 4.);
        CHECK(report.beyond_hidden.mm < needed + 1.5); // an estimate
        check_none(report.beyond_seam);
        CHECK(report.separate_layers == layers);
        check_printed(*limited, *off);
        for (std::size_t layer = 1; layer <= layers; ++layer) {
            const Route *route{route_of(limited->print, with_limit.planner, layer)};
            REQUIRE(route != nullptr);
            CHECK(route->members.size() == 2);
            CHECK(seam_way(*limited, *off, layer) == Approx(seam_way(*free, *off, layer)).margin(0.1));
        }

        for (const Items &items : {Items{{"continuous_route_max_step_move", mm(needed + 1.)}},
                 Items{{"continuous_route_max_seam_move", "0.1"}}})
            CHECK(body_of(printed(generator, "half_height", neck_body(), items)->gcode) == body_of(free->gcode));
    }
}

TEST_CASE("Routes limits: a thin wall past its limit is counted and taken from one side", "[Routes][Limits][Gcode]")
{
    constexpr double limit{1.};
    const Items same{{"seam_rotation_hole_offset", "same"}};
    Items items{same};
    items.emplace_back("continuous_route_max_seam_move", mm(limit));
    const auto externals_in = [](const Route &route) {
        return std::count_if(route.members.begin(), route.members.end(),
            [](const ExtrusionLoop *loop) { return loop->paths.front().role().is_external(); });
    };
    for (const std::string &generator : Generators) {
        INFO(generator);
        const auto off{printed(generator, "off", dented_ring(), same)};
        const auto free{printed(generator, "half_height", dented_ring(), same)};
        const auto limited{printed(generator, "half_height", dented_ring(), items)};
        const Planned of_free{free->print}, of_limited{limited->print};
        std::size_t stopped{0};
        for (std::size_t layer = 1; layer <= layers_of(*free); ++layer) {
            INFO("layer " << layer);
            const Route *before{route_of(free->print, of_free.planner, layer)};
            const Route *route{route_of(limited->print, of_limited.planner, layer)};
            REQUIRE(before != nullptr);
            REQUIRE(externals_in(*before) == 2);
            if (before->moved.hole <= limit)
                continue;
            ++stopped;
            REQUIRE(route != nullptr);
            CHECK(externals_in(*route) == 1);
            CHECK(route->members.back()->paths.front().role().is_external());
        }
        REQUIRE(stopped > 0);
        const Report without{only_report(of_free.planner, &object_of(*free))};
        const Report report{only_report(of_limited.planner, &object_of(*limited))};
        CHECK(report.beyond_seam.layers == stopped);
        CHECK(report.beyond_seam.mm == Approx(without.moved_hole.mm).margin(0.01));
        CHECK(report.other_side_layers == stopped);
        CHECK(report.moved_hole.mm <= limit);
        check_printed(*limited, *off);
    }
}

// STEP-13: the two callers in plan_layer() which ask a wall with two outer lines. Both lines hang out here, by 63 %
// where they do, and the wall has no path as a thin wall.
TEST_CASE("Routes limits: a wall of two outer lines which hang out is taken from one side", "[Routes][Limits][Gcode]")
{
    // The dented ring, leaning: the contour hangs out on one side, the hole on the other.
    TriangleMesh mesh{dented_ring()};
    Transform3d lean{Transform3d::Identity()};
    lean(0, 2) = std::tan(55. * PI / 180.);
    mesh.transform(lean);
    const Items same{{"seam_rotation_hole_offset", "same"}};
    Items items{same};
    items.emplace_back("continuous_route_max_seam_move", mm(1.));
    Items before{items};
    before.emplace_back("continuous_route_max_overhang", "50%");
    const auto externals_in = [](const Route &route) {
        return std::count_if(route.members.begin(), route.members.end(),
            [](const ExtrusionLoop *loop) { return loop->paths.front().role().is_external(); });
    };
    for (const std::string &generator : Generators) {
        INFO(generator);
        const auto off{printed(generator, "off", mesh, same)};
        const auto free{printed(generator, "half_height", mesh, same)};
        const auto limited{printed(generator, "half_height", mesh, items)};
        const Planned of_free{free->print}, of_limited{limited->print};
        const Vec2d shift{unscaled(object_of(*off).instances().front().shift)};
        std::size_t stopped{0};
        for (std::size_t layer = 1; layer <= layers_of(*free); ++layer) {
            INFO("layer " << layer);
            const Layer &of_object{*object_of(*off).layers()[layer]};
            const AABBTreeLines::LinesDistancer<Linef> below{to_unscaled_linesf(of_object.lower_layer->lslices)};
            const std::vector<const ExtrusionLoop *> outer{loops_of(*off, layer, true)};
            REQUIRE(outer.size() == 2);
            for (const ExtrusionLoop *loop : outer) {
                double farthest{-1e9};
                for (const Point &point : loop->as_polyline().points)
                    farthest = std::max(farthest, double(below.distance_from_lines<true>(unscaled(point))));
                REQUIRE(farthest > 0.03);
                REQUIRE(farthest < 0.1125);
            }
            const Route *thin{route_of(free->print, of_free.planner, layer)};
            REQUIRE(thin != nullptr);
            REQUIRE(externals_in(*thin) == 2);
            if (thin->moved.hole <= 1.)
                continue;
            ++stopped;
            const Route *route{route_of(limited->print, of_limited.planner, layer)};
            REQUIRE(route != nullptr);
            CHECK(externals_in(*route) == 1);
            CHECK(route->members.back()->paths.front().role().is_external());
            // The other outer line comes last on the layer.
            const ExtrusionLoop &hole{outer.front()->is_clockwise() ? *outer.front() : *outer.back()};
            REQUIRE(hole.is_clockwise());
            Vec2d last{Vec2d::Zero()};
            for (const GcodeLine &line : parse(limited->gcode))
                if (line.layer == int(layer) && is_wall(line))
                    last = Vec2d{line.x, line.y} - shift;
            CHECK(on_loop(hole, last).distance < 0.02);
        }
        REQUIRE(stopped > 0);
        const Report report{only_report(of_limited.planner, &object_of(*limited))};
        CHECK(report.other_side_layers == stopped);
        CHECK(report.normal.count(Reason::Overhang) == 0);
        check_printed(*limited, *off);

        // At 50 % the wall is kept as it is.
        const auto kept{printed(generator, "half_height", mesh, before)};
        const Planned of_kept{kept->print};
        for (std::size_t layer = 1; layer <= layers_of(*kept); ++layer)
            CHECK(route_of(kept->print, of_kept.planner, layer) == nullptr);
        CHECK(only_report(of_kept.planner, &object_of(*kept)).normal.count(Reason::Overhang) == 1);
    }
}

TEST_CASE("Routes limits: a height range with a limit changes its layers only", "[Routes][Limits][Gcode]")
{
    const auto printed_with = [](const Items &of_range) {
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_with({{"perimeter_generator", "classic"}, {"continuous_route", "half_height"},
            {"seam_position", "rear"}, {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}});
        Test::init_print({fin_body()}, sliced->print, sliced->model, sliced->config);
        ModelConfig &range{sliced->model.objects.front()->layer_config_ranges[{0.6, 0.8}]};
        range.set_deserialize_strict("layer_height", "0.2");
        for (const auto &[key, value] : of_range)
            range.set_deserialize_strict(key, value);
        sliced->print.apply(sliced->model, sliced->config);
        sliced->gcode = Test::gcode(sliced->print);
        return sliced;
    };
    const auto free{printed_with({})}, limited{printed_with({{"continuous_route_max_seam_move", "5"}})};
    const Planned planned{limited->print};
    REQUIRE(layers_of(*limited) == 4);
    const auto of_layer = [](const Sliced &sliced, const int layer) {
        std::vector<GcodeLine> lines{parse(sliced.gcode)};
        lines.erase(std::remove_if(lines.begin(), lines.end(),
            [layer](const GcodeLine &line) { return line.layer != layer; }), lines.end());
        return wall_moves(lines);
    };
    for (int layer = 1; layer <= 4; ++layer) {
        INFO("layer " << layer);
        const bool in_range{layer == 3};
        CHECK((route_of(limited->print, planned.planner, layer) == nullptr) == in_range);
        CHECK((of_layer(*limited, layer) == of_layer(*free, layer)) == !in_range);
    }
    check_counted(only_report(planned.planner, &object_of(*limited)).beyond_seam, 1, 0.8,
        report_of(*free).moved_seam.mm, true);
}

TEST_CASE("Routes limits: a late step past the hidden limit behind a painted seam is told on its own",
    "[Routes][Limits][Gcode]")
{
    // A fin of 1 mm on the rear side, 3 mm behind a seam painted on a strip of facets of its own.
    const TriangleMesh mesh{prism({{-10., -10.}, {10., -10.}, {10., 10.}, {3.2, 10.}, {2.8, 10.}, {0.45, 10.},
        {0.45, 11.}, {0., 11.05}, {-0.45, 11.}, {-0.45, 10.}, {-10., 10.}})};
    for (const std::string &generator : Generators) {
        INFO(generator);
        const auto report_with = [&](const Items &more) {
            Model model;
            ModelObject *object{model.add_object()};
            object->name = "fin.stl";
            ModelVolume *volume{object->add_volume(TriangleMesh{mesh})};
            object->add_instance();
            TriangleSelector selector{volume->mesh()};
            const indexed_triangle_set &its{volume->mesh().its};
            for (std::size_t i = 0; i < its.indices.size(); ++i) {
                const Vec3f middle{(its.vertices[its.indices[i][0]] + its.vertices[its.indices[i][1]] +
                                       its.vertices[its.indices[i][2]]) / 3.f};
                // The mesh of a volume is centred: y from -10.525.
                const Vec3d at{middle.cast<double>() + volume->get_offset()};
                if (std::abs(at.x() - 3.) < 0.19 && std::abs(at.y() - 10.) < 0.01)
                    selector.set_facet(int(i), TriangleStateType::ENFORCER);
            }
            REQUIRE(volume->seam_facets.set(selector));
            Items items{{"perimeter_generator", generator}, {"continuous_route", "half_height"},
                {"seam_position", "aligned"}};
            items.insert(items.end(), more.begin(), more.end());
            Print print;
            Test::init_print(std::vector<TriangleMesh>{}, print, model, config_with(items));
            print.process();
            const Planned planned{print};
            return std::pair{only_report(planned.planner, print.objects().front()),
                print.objects().front()->layers().size() - 1};
        };

        const auto [free, layers]{report_with({})};
        CHECK(free.routed_layers == layers);
        check_none(free.moved_seam);
        check_none(free.beyond_at_paint);
        REQUIRE(free.moved_inner.layers == layers);
        const double needed{free.moved_inner.mm};
        REQUIRE(needed > 1.);

        const auto [report, again]{report_with({{"continuous_route_max_step_move", mm(needed / 2.)}})};
        CHECK(report.routed_layers == 0);
        CHECK(report.painted_layers == 0);
        check_none(report.beyond_seam);
        check_none(report.beyond_hidden);
        check_counted(report.beyond_at_paint, again, 0.4, needed, true);
    }
}

// The join at the infill start moves a seam before the steps are searched.
TEST_CASE("Routes limits: the seam limit holds for the whole way from where the seam setting puts it",
    "[Routes][Limits][Join]")
{
    // As "a seam moves no further than its limit", from a seam which has gone 1 mm before.
    const std::vector<LoopLine> loops{fin_loops(5.)};
    const double seam{fin_top(5.)};
    Beyond beyond;
    const std::optional<HalfHeightSteps> free{steps_with(loops, seam, {}, beyond)};
    REQUIRE(free.has_value());
    const double way{free->moved.seam};
    REQUIRE(way > 5.);
    const double forwards{free->seam > seam ? 1. : -1.};
    const auto from = [&](const double gone, const double limit) {
        bool painted{false};
        return half_height_steps(loops, 1, Links, seam, false, false, std::nullopt, {}, painted, {limit}, &beyond, gone);
    };

    // Gone the other way: a move which by itself is past the limit is within it.
    const std::optional<HalfHeightSteps> back{from(-forwards, way - 0.5)};
    REQUIRE(back.has_value());
    CHECK(back->moved.seam == Approx(way).margin(0.05));
    CHECK(std::abs(-forwards + back->seam - seam) <= way - 0.5 + 1e-9);
    // Gone this way: the same move is past it, and another place must be within it for the whole way.
    const std::optional<HalfHeightSteps> on{from(forwards, way + 0.5)};
    if (on)
        CHECK(std::abs(forwards + on->seam - seam) <= way + 0.5 + 1e-9);
    else
        CHECK(beyond.seam == Approx(way + 1.).margin(0.05));
    // No place within it: what would be needed is the whole way.
    CHECK_FALSE(from(forwards, way - 1.5).has_value());
    CHECK(beyond.seam == Approx(way + 1.).margin(0.05));

    // The modes which read the offset.
    const std::vector<LoopLine> triangle{triangle_loops()};
    for (const Mode &mode : Modes) {
        INFO(mode.name);
        // The seam on a corner.
        const double at{42.5}, offset{60.};
        const MovedPath unlimited{moved_path(mode, triangle, at, offset, {})};
        REQUIRE(unlimited.built.has_value());
        const double moved_by{unlimited.moved.seam};
        REQUIRE(moved_by > 1.5);
        const double sign{unlimited.seam > at ? 1. : -1.};
        const auto moved_from = [&](const double gone, const double limit) {
            Request request{{}, offset, Links};
            for (const LoopLine &loop : triangle)
                request.lengths.push_back(loop.arc.back());
            MovedPath result;
            result.seam = at;
            Plan plan;
            bool painted{false};
            Refusal refusal{Refusal::None};
            result.built = move_steps(triangle, mode.plan, mode.together, request, result.seam, false, plan,
                result.moved, painted, refusal, {limit}, &result.beyond, gone);
            return result;
        };
        const MovedPath back_of{moved_from(-sign, moved_by - 0.5)};
        REQUIRE(back_of.built.has_value());
        CHECK(back_of.moved.seam == Approx(moved_by).margin(0.05));
        const MovedPath refused{moved_from(sign, moved_by - 1.5)};
        CHECK_FALSE(refused.built.has_value());
        CHECK(refused.beyond.seam == Approx(moved_by + 1.).margin(0.05));
    }
}

TEST_CASE("Routes limits: how long a step off the outer line waits is a value", "[Routes][Limits][Tuning]")
{
    const std::vector<LoopLine> loops{fin_loops(1.)};
    const auto steps = [&loops](const double seam, const double late_step) {
        Shape shape{Links};
        shape.tuning.late_step = late_step;
        bool painted{false};
        const std::optional<HalfHeightSteps> found{
            half_height_steps(loops, 1, shape, seam, false, false, {}, {}, painted, {})};
        REQUIRE(found.has_value());
        return *found;
    };

    // 3 mm before the fin the step off waits for less than one link length.
    const double seam{20. + 20. + 10. - 3.};
    const HalfHeightSteps usual{steps(seam, LateStepLinks)};
    REQUIRE(usual.moved.seam == 0.);
    const double way{usual.upper[0]};
    REQUIRE(way > 1.);
    // 0: it does not wait, the seam moves.
    CHECK(steps(seam, 0.).moved.seam > 0.);
    CHECK(steps(seam, 0.).upper[0] == 0.);
    CHECK(steps(seam, 0.9 * way / Links.link).moved.seam > 0.);
    CHECK(steps(seam, 1.1 * way / Links.link).upper[0] == way);

    // Further before it, it would wait longer than one link length: the seam moves, unless it may wait longer.
    const double earlier{seam - 3.};
    CHECK(steps(earlier, LateStepLinks).moved.seam > 0.);
    const HalfHeightSteps waits{steps(earlier, 2.)};
    CHECK(waits.moved.seam == 0.);
    CHECK(waits.upper[0] > Links.link);
}

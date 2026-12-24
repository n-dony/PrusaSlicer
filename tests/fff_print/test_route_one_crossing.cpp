// Continuous routes: One crossing.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/libslic3r.h"

#include "route_fixtures.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using namespace RouteTest;
using Catch::Approx;

namespace {

constexpr double Length{157.};
// Of request(): all its loops are as long as the external, so these are also mm of the external.
constexpr double Overlap{3.75};
constexpr double LinkLength{5.};

double wrapped(const double t, const double length = Length)
{
    const double rest{std::fmod(t, length)};
    return rest < 0. ? rest + length : rest;
}

// Between two places on the external.
double distance(const double a, const double b)
{
    const double way{wrapped(a - b)};
    return std::min(way, Length - way);
}

// All loops as long as the external.
Request request(const std::size_t loops)
{
    return {std::vector<double>(loops, Length), Length / 2., {LinkLength, Overlap, 3., 0., 12.}};
}

bool is_same(const Plan &a, const Plan &b)
{
    if (a.start != b.start || a.end != b.end || a.first_loop != b.first_loop || a.end_ramps != b.end_ramps ||
        a.links.size() != b.links.size())
        return false;
    for (std::size_t i = 0; i < a.links.size(); ++i)
        if (a.links[i].at != b.links[i].at || a.links[i].from != b.links[i].from || a.links[i].to != b.links[i].to ||
            a.links[i].kind != b.links[i].kind)
            return false;
    return true;
}

constexpr double LayerHeight{0.15};
constexpr double Width{0.45};

double bead_spacing()
{
    return Flow::rounded_rectangle_extrusion_spacing(float(Width), float(LayerHeight));
}

double bead_section() { return LayerHeight * bead_spacing(); }

LoopLine loop_of(std::vector<Vec2d> points)
{
    points.push_back(points.front());
    const ExtrusionAttributes attributes{
        ExtrusionRole::Perimeter, ExtrusionFlow{bead_section(), float(Width), float(LayerHeight)}};
    return make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1, attributes));
}

LoopLine circle(const double radius, const bool clockwise)
{
    constexpr int count{1440};
    std::vector<Vec2d> points;
    for (int i = 0; i < count; ++i) {
        const double angle{(clockwise ? -2. : 2.) * PI * i / count};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return loop_of(std::move(points));
}

// Counter-clockwise, its arc 0 at the corner (half, -half).
LoopLine square(const double half)
{
    return loop_of({{half, -half}, {half, half}, {-half, half}, {-half, -half}});
}

struct Wall3
{
    std::vector<LoopLine> loops; // innermost first
    std::vector<double> lengths;
    Plan plan;
    Shape shape;
    Built built;
};

Wall3 built_wall(std::vector<LoopLine> loops, const double offset_fraction, const double overlap, const double seam_arc)
{
    Wall3 wall{std::move(loops), {}, {}, {LinkLength, overlap, 3., 0., 12.}, {}};
    for (const LoopLine &loop : wall.loops)
        wall.lengths.push_back(loop.arc.back());
    const PlanResult planned{
        one_crossing({wall.lengths, offset_fraction * wall.lengths.back(), wall.shape})};
    REQUIRE(planned.plan.has_value());
    wall.plan = *planned.plan;
    const std::optional<Built> built{build(wall.loops, wall.plan, wall.shape, seam_arc)};
    REQUIRE(built.has_value());
    wall.built = *built;
    return wall;
}

// A bead across the wall: its middle and its share of a full bead.
struct Pass
{
    double radius, flow;
};

// The passes of the path at wall coordinate t, whole laps apart. `radius` of a point is its place across
// the wall.
std::vector<Pass> passes_at(
    const Wall3 &wall, const double t, const std::function<double(const Vec2d &)> &radius)
{
    const double length{wall.lengths.back()};
    const std::vector<Sample> &samples{wall.built.samples};
    std::vector<Pass> passes;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &a{samples[i - 1]}, &b{samples[i]};
        const double at{a.t + wrapped(t - a.t, length)};
        if (at < b.t) {
            const double u{(at - a.t) / (b.t - a.t)};
            passes.push_back({radius(a.point) + (radius(b.point) - radius(a.point)) * u, b.section / bead_section()});
        }
    }
    std::sort(passes.begin(), passes.end(), [](const Pass &a, const Pass &b) { return a.radius < b.radius; });
    return passes;
}

// Across the wall, at the place of the two end ramps, the beads of all passes lie side by side and fill
// the loops from `low` to `high` (the outer faces of the two outermost internals), neither over each
// other nor apart. Taken at the middle of each segment of the start ramp, where its flow holds.
void check_ramps_fill(
    const Wall3 &wall, const std::function<double(const Vec2d &)> &radius, const double low, const double high,
    const double tolerance)
{
    const double length{wall.lengths.back()};
    const double half{on_external(LinkLength, length, wall.lengths[wall.lengths.size() - 3],
        wall.lengths[wall.lengths.size() - 2]) / 2.};
    const std::size_t loops{wall.lengths.size()};
    std::size_t places{0};
    for (std::size_t i = 1; wall.built.samples[i].t <= wall.plan.start + half + 1e-9; ++i) {
        // Just off the middle: a vertex of the other ramp can lie exactly there.
        const double t{(wall.built.samples[i - 1].t + wall.built.samples[i].t) / 2. + 1e-6};
        const std::vector<Pass> passes{passes_at(wall, t, radius)};
        INFO("t " << t);
        // The external is there as well: it is not between low and high.
        std::vector<Pass> inner;
        std::copy_if(passes.begin(), passes.end(), std::back_inserter(inner), [&](const Pass &pass) {
            return pass.radius > low - tolerance && pass.radius < high + tolerance;
        });
        REQUIRE(inner.size() == loops);
        double face{low};
        for (const Pass &pass : inner) {
            CHECK(std::abs(pass.radius - pass.flow * bead_spacing() / 2. - face) <= tolerance);
            face = pass.radius + pass.flow * bead_spacing() / 2.;
        }
        CHECK(std::abs(face - high) <= tolerance);
        ++places;
    }
    CHECK(places > 20);
}

double volume_of(const std::vector<Sample> &samples)
{
    double volume{0.};
    for (std::size_t i = 1; i < samples.size(); ++i)
        volume += (samples[i].point - samples[i - 1].point).norm() * samples[i].section;
    return volume;
}

} // namespace

TEST_CASE("one_crossing joins the external once and the other loops by parallel links at the offset",
    "[Routes][OneCrossing]")
{
    for (const double offset : {0.5 * Length, 0.25 * Length, 0.1 * Length, 40., 0.75 * Length})
        for (std::size_t loops = 3; loops <= 8; ++loops) {
            INFO("loops " << loops << ", offset " << offset);
            Request asked{request(loops)};
            asked.offset = offset;
            const PlanResult result{one_crossing(asked)};
            CHECK(result.refusal == Refusal::None);
            REQUIRE(result.plan.has_value());
            const Plan &plan{*result.plan};

            std::string why;
            const bool valid{is_valid(plan, asked, &why)};
            INFO(why);
            CHECK(valid);
            // From the loop beside the external, at the offset, to the innermost one, at the offset.
            CHECK(plan.first_loop == loops - 2);
            CHECK(plan.end_ramps);
            CHECK(distance(plan.start, offset) < 1e-9);
            CHECK(distance(plan.end, offset) < 1e-9);
            CHECK(plan.end - plan.start == Approx(double(loops) * Length));

            // One joint pair, centred on 0, then one link per pair of internals, all at the offset and
            // a lap apart.
            REQUIRE(plan.links.size() == loops);
            CHECK(plan.links[0].kind == LinkKind::Joint);
            CHECK(plan.links[0].from == loops - 2);
            CHECK(plan.links[0].to == loops - 1);
            CHECK(plan.links[1].kind == LinkKind::Joint);
            CHECK(plan.links[1].from == loops - 1);
            CHECK(plan.links[1].to == loops - 2);
            CHECK(plan.links[1].at - plan.links[0].at == Approx(Length + Overlap));
            CHECK(distance(plan.links[0].at + Overlap / 2., 0.) < 1e-9);
            for (std::size_t i = 2; i < loops; ++i) {
                INFO("link " << i);
                CHECK(plan.links[i].kind == LinkKind::Plain);
                CHECK(plan.links[i].from == loops - i);
                CHECK(plan.links[i].to == loops - i - 1);
                CHECK(distance(plan.links[i].at, offset) < 1e-9);
                if (i > 2)
                    CHECK(plan.links[i].at - plan.links[i - 1].at == Approx(Length));
            }
            CHECK(plan.links.back().to == 0);

            // Both protection rules: neither at the seam nor at the offset is every pair of neighbours
            // joined, or every loop.
            for (const double place : {0., offset}) {
                INFO("place " << place);
                std::set<std::size_t> pairs, joined;
                for (const Link &link : plan.links)
                    if (distance(link.kind == LinkKind::Joint ? 0. : link.at, place) < 1e-9) {
                        pairs.insert(std::min(link.from, link.to));
                        joined.insert({link.from, link.to});
                    }
                CHECK_FALSE(pairs.empty());
                CHECK(pairs.size() < loops - 1);
                CHECK(joined.size() < loops);
            }
        }
}

TEST_CASE("one_crossing with two loops is Half loops", "[Routes][OneCrossing]")
{
    for (const double offset : {0.5 * Length, 0.1 * Length, 3., 0.}) {
        INFO("offset " << offset);
        Request asked{request(2)};
        asked.offset = offset;
        const PlanResult one{one_crossing(asked)}, half{half_loops(asked)};
        CHECK(one.refusal == half.refusal);
        REQUIRE(one.plan.has_value() == half.plan.has_value());
        if (one.plan) {
            CHECK(is_same(*one.plan, *half.plan));
            CHECK_FALSE(one.plan->end_ramps);
        }
    }
    CHECK(one_crossing(request(1)).refusal == Refusal::TooFewLoops);
}

TEST_CASE("one_crossing refuses what does not fit and moves nothing", "[Routes][OneCrossing]")
{
    // Between the seam and the offset: half the overlap, half the external link and half the one beside it.
    const double needed{Overlap / 2. + LinkLength};
    for (std::size_t loops = 3; loops <= 8; ++loops) {
        INFO("loops " << loops);
        Request asked{request(loops)};
        for (const double offset : {0., 3., Length - 3., needed - 0.001, Length - needed + 0.001}) {
            INFO("offset " << offset);
            asked.offset = offset;
            CHECK(one_crossing(asked).refusal == Refusal::NoRoom);
        }
        for (const double offset : {needed + 0.001, Length - needed - 0.001}) {
            INFO("offset " << offset);
            asked.offset = offset;
            const PlanResult result{one_crossing(asked)};
            REQUIRE(result.plan.has_value());
            CHECK(is_valid(*result.plan, asked));
            CHECK(distance(result.plan->start, offset) < 1e-9);
        }
    }

    Request long_link{request(4)};
    long_link.shape.link = 0.6 * Length;
    CHECK(one_crossing(long_link).refusal == Refusal::NoRoom);

    // Loops of different lengths: each link measured between its own two loops.
    const std::vector<double> lengths{2. * PI * 4.2, 2. * PI * 4.6, 2. * PI * 5.};
    const double length{lengths.back()};
    const double room{on_external(Overlap, length, length, lengths[1]) / 2. +
        on_external(LinkLength, length, length, lengths[1]) / 2. +
        on_external(LinkLength, length, lengths[1], lengths[0]) / 2.};
    Request small{lengths, room + 0.001, {LinkLength, Overlap, 3., 0., 12.}};
    CHECK(one_crossing(small).plan.has_value());
    small.offset = room - 0.001;
    CHECK(one_crossing(small).refusal == Refusal::NoRoom);
}

TEST_CASE("One crossing: the end ramps fill what the links leave free", "[Routes][OneCrossing]")
{
    const double s{bead_spacing()};
    const auto round = [](const Vec2d &point) { return point.norm(); };
    for (const std::size_t count : {3, 4}) {
        for (const bool hole : {false, true}) {
            INFO("loops " << count << (hole ? ", a hole" : ", a contour"));
            // Innermost in the wall first: round a hole the external has the smallest radius.
            std::vector<LoopLine> loops;
            for (std::size_t i = 0; i < count; ++i)
                loops.push_back(circle(25. + (hole ? 1. : -1.) * double(count - 1 - i) * s, hole));
            const Wall3 wall{built_wall(std::move(loops), 0.5, 3.75, 0.)};

            const double inner{25. + (hole ? 1. : -1.) * double(count - 1) * s};
            const double beside{25. + (hole ? s : -s)};
            const double low{std::min(inner, beside) - s / 2.}, high{std::max(inner, beside) + s / 2.};
            // A ramp and the link beside it merge their short pieces at different points, and the flow is
            // constant along a piece: up to 0.015 mm between them.
            check_ramps_fill(wall, round, low, high, count == 3 ? 0.015 : 0.02);

            // The path starts half a spacing from the loop beside the external, towards it, and ends
            // half a spacing inside the innermost one: the side its link leaves free.
            const std::vector<Sample> &samples{wall.built.samples};
            CHECK(samples.front().point.norm() == Approx(beside + (hole ? -s / 2. : s / 2.)).margin(0.002));
            CHECK(samples.back().point.norm() == Approx(inner + (hole ? s / 2. : -s / 2.)).margin(0.002));
            CHECK(samples.front().loop == count - 2);
            CHECK(samples.back().loop == 0);
            CHECK(samples[1].section < 0.01 * bead_section());
            CHECK(samples.back().section < 0.01 * bead_section());
        }
    }
}

TEST_CASE("One crossing: an end ramp on a corner of the model is mitred and does not turn back",
    "[Routes][OneCrossing]")
{
    const double s{bead_spacing()};
    // The seam in the middle of a side; the offset at the corner that follows, or just short of or
    // beyond it.
    for (const std::size_t count : {3, 4}) {
        for (const double offset : {19., 20., 21.}) {
            INFO("loops " << count << ", offset " << offset << " mm");
            std::vector<LoopLine> loops;
            for (std::size_t i = 0; i < count; ++i)
                loops.push_back(square(20. - double(count - 1 - i) * s));
            const Wall3 wall{built_wall(std::move(loops), offset / 160., 3.75, 20.)};
            const std::vector<Sample> &samples{wall.built.samples};
            // Nowhere a turn of more than the right angle of the model and the little a link adds.
            double sharpest{0.};
            for (std::size_t i = 2; i < samples.size(); ++i) {
                const Vec2d before{samples[i - 1].point - samples[i - 2].point};
                const Vec2d after{samples[i].point - samples[i - 1].point};
                sharpest = std::max(sharpest, std::abs(std::atan2(cross2(before, after), before.dot(after))));
            }
            CHECK(sharpest < 100. * PI / 180.);
            // Each end of the path is half a spacing to the side of its loop, on a straight side or in
            // the mitre of the corner: the same distance from both sides.
            const auto across = [](const Vec2d &point) { return std::max(std::abs(point.x()), std::abs(point.y())); };
            CHECK(across(samples.front().point) == Approx(20. - s + s / 2.).margin(0.002));
            CHECK(across(samples.back().point) == Approx(20. - double(count - 1) * s - s / 2.).margin(0.002));
            double own{0.};
            for (const double length : wall.lengths)
                own += length * bead_section();
            CHECK(volume_of(samples) == Approx(own).epsilon(0.01));
        }
    }
}

TEST_CASE("One crossing: the path holds the volume of its loops", "[Routes][OneCrossing]")
{
    const double s{bead_spacing()};
    for (const std::size_t count : {3, 4, 5}) {
        INFO("loops " << count);
        std::vector<LoopLine> loops;
        for (std::size_t i = 0; i < count; ++i)
            loops.push_back(circle(25. - double(count - 1 - i) * s, false));
        const Wall3 wall{built_wall(loops, 0.5, 0., 0.)};
        double own{0.};
        for (const double length : wall.lengths)
            own += length * bead_section();
        CHECK(volume_of(wall.built.samples) == Approx(own).epsilon(0.005));

        // With an overlap the joint holds a little more or less than one bead: as much as in Half
        // loops, whose external joint is the same.
        const Wall3 overlapped{built_wall(loops, 0.5, 3.75, 0.)};
        const PlanResult half{half_loops({wall.lengths, 0.5 * wall.lengths.back(), overlapped.shape})};
        REQUIRE(half.plan.has_value());
        const std::optional<Built> built{build(loops, *half.plan, overlapped.shape, 0.)};
        REQUIRE(built.has_value());
        CHECK(std::abs(volume_of(overlapped.built.samples) - volume_of(built->samples)) <= 0.002 * own);
    }
}

TEST_CASE("One crossing: end ramps without a link beside them build nothing", "[Routes][OneCrossing]")
{
    const double s{bead_spacing()};
    const std::vector<LoopLine> loops{circle(25. - 2. * s, false), circle(25. - s, false), circle(25., false)};
    const Wall3 wall{built_wall(loops, 0.5, 3.75, 0.)};
    Plan moved{wall.plan};
    moved.start -= 10.;
    CHECK_FALSE(build(wall.loops, moved, wall.shape, 0.).has_value());
    moved = wall.plan;
    moved.end += 10.;
    CHECK_FALSE(build(wall.loops, moved, wall.shape, 0.).has_value());
}

TEST_CASE("One crossing G-code: a wall is one unbroken extrusion", "[Routes][OneCrossing]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        for (const int perimeters : {3, 4}) {
            INFO(generator << ", " << perimeters << " perimeters");
            const DynamicPrintConfig config{config_with({
                {"continuous_route", "one_crossing"},
                {"perimeter_generator", generator},
                {"perimeters", std::to_string(perimeters)},
            })};
            const auto sliced{slice(config)};
            const Planned planned{sliced->print};
            const std::vector<GcodeLine> lines{parse(sliced->gcode)};
            const std::vector<Vec2d> centres{centres_of(sliced->print)};
            const std::size_t layers{sliced->print.objects().front()->layers().size()};
            for (std::size_t layer = 1; layer < layers; ++layer) {
                INFO("layer " << layer);
                const Route *route{route_of(sliced->print, planned.planner, layer)};
                REQUIRE(route != nullptr);
                CHECK(route->members.size() == std::size_t(perimeters));
                const WallRange range{wall_ranges(lines, int(layer), centres).front()};
                REQUIRE_FALSE(range.empty);
                const Breaks breaks{breaks_in(lines, range)};
                CHECK(breaks.travels == 0);
                CHECK(breaks.retractions == 0);
                CHECK(breaks.accelerations == 0);
                CHECK(breaks.temperatures == 0);
                CHECK(breaks.speed_changes == 0);
                CHECK(lines[range.first].f == Approx(30. * 60.));
                CHECK(lines[range.first].acceleration == 800.);
                CHECK(lines[range.first].temperature == 190.);
                CHECK(extruded_volume(lines, range, sliced->config) ==
                      Approx(RouteTest::volume_of(*route)).epsilon(0.005));
                // The path starts and ends at two places, both printed as planned.
                const Vec2d end{unscaled(route->path.back().path.back().point) + centres.front()};
                CHECK((Vec2d{lines[range.last].x, lines[range.last].y} - end).norm() < 0.01);
                const Vec2d start{unscaled(route->path.front().path.front().point) + centres.front()};
                CHECK((end - start).norm() > 0.5);
            }
        }
    }
}

TEST_CASE("One crossing G-code: with two perimeters it is that of Half loops", "[Routes][OneCrossing]")
{
    const auto one{slice(config_with({{"continuous_route", "one_crossing"}, {"perimeters", "2"}}))};
    const auto half{slice(config_with({{"continuous_route", "half_loops"}, {"perimeters", "2"}}))};
    const auto off{slice(config_with({{"continuous_route", "off"}, {"perimeters", "2"}}))};
    CHECK(body_of(one->gcode) == body_of(half->gcode));
    CHECK(body_of(one->gcode) != body_of(off->gcode));
}

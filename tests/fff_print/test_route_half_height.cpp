// Continuous routes: Half height.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteSteps.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RoutePickup.hpp"
#include "libslic3r/GCode/RouteProtection.hpp"
#include "libslic3r/libslic3r.h"
#include "route_crossings.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

constexpr double LayerHeight{0.15};
constexpr double Width{0.45};
constexpr double Radius{25.};

double spacing()
{
    return Flow::rounded_rectangle_extrusion_spacing(float(Width), float(LayerHeight));
}

double bead_area() { return float(LayerHeight) * float(spacing()); }

Shape shape_with(const double ramp) { return {5., 3.75, ramp, 0., 12.}; }

// The flow rule at joints (RouteDefaults) as a route of this shape applies it, for lines spacing() apart: the share
// of extra plastic, and the mm by which the fade over the ramp runs late.
bool ruled(const Shape &shape) { return shape.joint_flow && shape.link >= JointRuleMinLink; }
double reserve(const Shape &shape) { return ruled(shape) ? JointReserve : 0.; }
double fade_lag(const Shape &shape) { return ruled(shape) ? JointFadeLag * spacing() : 0.; }

// What ramp and fade lay together x mm from the start of the ramp, in beads.
double ramp_and_fade(const Shape &shape, const double x)
{
    return (1. + reserve(shape)) * (1. + std::min(x, fade_lag(shape)) / (2. * shape.ramp));
}

// The same route without the flow rule: what its geometry alone does.
Shape without_rule(Shape shape)
{
    shape.joint_flow = false;
    return shape;
}

// The E of the path of a route, as mm3.
double volume_of(const Built &built, const std::vector<LoopLine> &loops)
{
    double volume{0.};
    for (const GCode::SmoothPathElement &element : to_smooth_path(built.samples, loops, LayerHeight))
        for (std::size_t i = 1; i < element.path.size(); ++i)
            volume += unscaled((element.path[i].point - element.path[i - 1].point).cast<double>().norm()) *
                element.path_attributes.mm3_per_mm * element.path[i].e_fraction;
    return volume;
}

// The flow rule adds half of fade_lag of bead, by the late fade, and its reserve on the joint moves (the links, the end
// beads, the ramp, its fade and the lap over the low link), and nothing else: no lap, no second bead.
bool rule_adds_its_own(const Built &built, const Built &plain, const std::vector<LoopLine> &loops, const Plan &plan,
    const Shape &shape)
{
    const double added{volume_of(built, loops) - volume_of(plain, loops)};
    const double late{fade_lag(shape) / 2. * bead_area()};
    const double joint_moves{plan.links.size() * (shape.link + 1.) + 4. * shape.ramp + 2. * shape.link};
    // 0.002 mm3: the paths of the links differ in length by a little.
    return added >= late - 0.002 &&
        added <= (1. + reserve(shape)) * late + reserve(shape) * joint_moves * bead_area() + 0.002;
}

ExtrusionAttributes attributes(const ExtrusionRole role)
{
    return {role, ExtrusionFlow{bead_area(), float(Width), float(LayerHeight)}};
}

// A loop with the given corners (not repeated at the end).
LoopLine loop_of(std::vector<Vec2d> points, const ExtrusionRole role)
{
    points.push_back(points.front());
    return make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1, attributes(role)));
}

LoopLine circle(const double radius, const ExtrusionRole role, const bool clockwise)
{
    constexpr int count{1440};
    std::vector<Vec2d> points;
    for (int i = 0; i < count; ++i) {
        const double angle{(clockwise ? -2. : 2.) * PI * i / count};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return loop_of(std::move(points), role);
}

// Innermost first, the external last. Clockwise: the wall of a hole, whose external is the smallest.
std::vector<LoopLine> circles(const std::size_t count, const double radius = Radius, const bool hole = false)
{
    std::vector<LoopLine> loops;
    for (std::size_t i = 0; i < count; ++i) {
        const double from_external{double(count - 1 - i) * spacing()};
        loops.push_back(circle(radius + (hole ? from_external : -from_external),
            i + 1 == count ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter, hole));
    }
    return loops;
}

// A square of side 30 with sharp corners, moved inwards by `inset`, counter-clockwise from its lower left.
LoopLine square(const double inset, const ExtrusionRole role)
{
    const double low{-15. + inset}, high{15. - inset};
    return loop_of({{low, low}, {high, low}, {high, high}, {low, high}}, role);
}

std::vector<LoopLine> squares(const std::size_t count)
{
    std::vector<LoopLine> loops;
    for (std::size_t i = 0; i < count; ++i)
        loops.push_back(square(double(count - 1 - i) * spacing(),
            i + 1 == count ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
    return loops;
}

Request request_of(const std::vector<LoopLine> &loops, const double ramp = 3., const double offset_fraction = 0.5)
{
    std::vector<double> lengths;
    for (const LoopLine &loop : loops)
        lengths.push_back(loop.arc.back());
    return {lengths, offset_fraction * lengths.back(), shape_with(ramp)};
}

using Planning = PlanResult (*)(const Request &);

// The two orders of Half height.
struct Order
{
    const char *name;
    Planning plan;
};
constexpr Order Orders[]{{"half height", half_height}, {"half height + half loops", half_height_half_loops}};

Plan plan_of(const Request &request, const Planning planning = half_height_half_loops)
{
    const PlanResult result{planning(request)};
    CHECK(result.refusal == Refusal::None);
    REQUIRE(result.plan.has_value());
    return *result.plan;
}

double span_of(const Request &request, const std::size_t a, const std::size_t b)
{
    return on_external(request.shape.link, request.lengths.back(), request.lengths[a], request.lengths[b]);
}

// From 0 to below the length.
double wrapped(const double t, const double length)
{
    const double rest{std::fmod(t, length)};
    return rest < 0. ? rest + length : rest;
}

double apart(const double a, const double b, const double length)
{
    const double way{wrapped(a - b, length)};
    return std::min(way, length - way);
}

// The two protection rules of STEP-17, restated here on a fine grid of the wall coordinate, so that the
// plan is checked before and independently of RouteProtection: a loop or a pair is joined over the whole
// length of a link, the external joint from the start of its first link to the end of its second.
struct Joined
{
    bool all_loops; // somewhere every loop has a link, a start or an end: "Strict" fails
    bool all_pairs; // somewhere all pairs are joined on one level: "No lined-up opening" fails
};

Joined joined(const Plan &plan, const Request &request)
{
    const std::size_t loops{request.lengths.size()};
    const double length{request.lengths.back()};
    struct Stretch
    {
        double from, to;
        std::size_t a, b;
        bool every_level;
        Level level;
    };
    std::vector<Stretch> stretches;
    Level level{plan.first_level};
    std::size_t loop{plan.first_loop};
    double onto{0.};
    bool on_external_loop{false};
    for (const Link &link : plan.links) {
        const double half{span_of(request, link.from, link.to) / 2.};
        if (link.kind == LinkKind::Joint) {
            if (!on_external_loop)
                onto = link.at - half;
            else // a lap on the external does not count
                stretches.push_back({onto, std::max(onto + 2. * half, link.at - length + half), link.from, link.to,
                    true, level});
            on_external_loop = !on_external_loop;
        } else {
            stretches.push_back({link.at - half, link.at + half, link.from, link.to, false, link.level_after});
        }
        level = link.level_after;
        loop = link.to;
    }
    stretches.push_back({plan.start, plan.start + 0.02, plan.first_loop, plan.first_loop, false, plan.first_level});
    stretches.push_back({plan.end, plan.end + 0.02, loop, loop, false, level});

    Joined result{false, false};
    for (double at = 0.; at < length; at += 0.01) {
        std::set<std::size_t> touched;
        std::set<std::size_t> lower, upper; // pairs, by their inner loop
        for (const Stretch &stretch : stretches) {
            if (wrapped(at - stretch.from, length) > stretch.to - stretch.from)
                continue;
            touched.insert(stretch.a);
            touched.insert(stretch.b);
            if (stretch.a == stretch.b)
                continue;
            if (stretch.every_level || stretch.level == Level::Lower)
                lower.insert(std::min(stretch.a, stretch.b));
            if (stretch.every_level || stretch.level == Level::Upper)
                upper.insert(std::min(stretch.a, stretch.b));
        }
        result.all_loops = result.all_loops || touched.size() == loops;
        result.all_pairs = result.all_pairs || lower.size() == loops - 1 || upper.size() == loops - 1;
    }
    return result;
}

// A square of side 30 with corners of radius 3, moved inwards by one spacing per loop. It starts in the
// middle of the bottom edge and is counter-clockwise.
std::vector<LoopLine> rounded_squares(const std::size_t count)
{
    constexpr double half{15.}, corner{3.};
    std::vector<LoopLine> loops;
    for (std::size_t loop = 0; loop < count; ++loop) {
        const double inset{double(count - 1 - loop) * spacing()};
        const Vec2d centres[]{{half - corner, -half + corner}, {half - corner, half - corner},
                              {-half + corner, half - corner}, {-half + corner, -half + corner}};
        std::vector<Vec2d> points{{0., -half + inset}};
        for (int side = 0; side < 4; ++side)
            for (int i = 0; i <= 16; ++i) {
                const double angle{PI / 2. * (side - 1 + i / 16.)};
                points.emplace_back(centres[side] + (corner - inset) * Vec2d{std::cos(angle), std::sin(angle)});
            }
        loops.push_back(loop_of(std::move(points),
            loop + 1 == count ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
    }
    return loops;
}

// The segments of a built path: each from the sample before to the one it belongs to.
struct Segment
{
    Vec2d from, to, middle;
    double length, flow; // flow: share of a full bead
    double z_from, z_to, height;
};

std::vector<Segment> segments_of(const Built &built)
{
    std::vector<Segment> result;
    for (std::size_t i = 1; i < built.samples.size(); ++i) {
        const Sample &from{built.samples[i - 1]};
        const Sample &to{built.samples[i]};
        result.push_back({from.point, to.point, (from.point + to.point) / 2., (to.point - from.point).norm(),
            to.section / bead_area(), from.z, to.z, to.height});
    }
    return result;
}

// The segments of the ramp: full height elements which climb.
std::vector<std::size_t> ramp_of(const std::vector<Segment> &segments)
{
    std::vector<std::size_t> result;
    for (std::size_t i = 0; i < segments.size(); ++i)
        if (segments[i].height == 1. && segments[i].z_from < 1. - 1e-9)
            result.push_back(i);
    return result;
}

// Both passes over the ramp: every ramp segment has a segment of the fade at the same place, and the two
// add up to ramp_and_fade().
void check_ramp_sum(const std::vector<Segment> &segments, const Shape &shape)
{
    const std::vector<std::size_t> ramp{ramp_of(segments)};
    REQUIRE_FALSE(ramp.empty());
    double worst_sum{0.}, worst_place{0.}, along{0.};
    for (const std::size_t i : ramp) {
        const double x{along + segments[i].length / 2.};
        along += segments[i].length;
        double nearest{std::numeric_limits<double>::max()}, flow{0.};
        for (std::size_t k = ramp.back() + 1; k < segments.size(); ++k)
            if (segments[k].height == 1. && (segments[k].middle - segments[i].middle).norm() < nearest) {
                nearest = (segments[k].middle - segments[i].middle).norm();
                flow = segments[k].flow;
            }
        worst_place = std::max(worst_place, nearest);
        worst_sum = std::max(worst_sum, std::abs(segments[i].flow + flow - ramp_and_fade(shape, x)));
    }
    INFO("largest distance " << worst_place << " mm, largest error " << worst_sum << " of a bead");
    CHECK(worst_place <= 0.01);
    CHECK(worst_sum <= 0.005);
}

void check_heights_never_decrease(const Built &built)
{
    double lowest{0.};
    for (const Sample &sample : built.samples) {
        CHECK(sample.z >= lowest - 1e-9);
        lowest = sample.z;
        CHECK(sample.z >= 0.5);
        CHECK(sample.z <= 1.);
        // Half or full, but on the one link onto the hole's external (STEP-38).
        CHECK((sample.height == 0.5 || sample.height == 1. || sample.across));
    }
}

} // namespace

TEST_CASE("half_height_half_loops lays every internal once in each half and the external once", "[Routes][HalfHeight]")
{
    for (const double fraction : {0.5, 0.35, 0.6})
        for (std::size_t loops = 2; loops <= 8; ++loops) {
            INFO("loops " << loops << ", offset " << fraction);
            const Request request{request_of(circles(loops), 3., fraction)};
            const Plan plan{plan_of(request)};
            const double length{request.lengths.back()};
            const double offset{fraction * length};
            const std::size_t beside{loops - 2};

            std::string why;
            const bool valid{is_valid(plan, request, &why)};
            INFO(why);
            CHECK(valid);
            CHECK(plan.end_ramps);
            CHECK(plan.first_level == Level::Lower);
            CHECK(plan.first_loop == beside);

            std::vector<const Link *> joints;
            std::vector<std::vector<double>> lower(beside), upper(beside); // [i]: between loops i and i + 1
            Level level{Level::Lower};
            for (const Link &link : plan.links) {
                if (link.kind == LinkKind::Joint) {
                    joints.push_back(&link);
                } else {
                    CHECK(link.kind == LinkKind::Crossing);
                    CHECK(link.level_after == level);
                    (level == Level::Lower ? lower : upper)[std::min(link.from, link.to)].push_back(link.at);
                }
                level = link.level_after;
            }
            CHECK(level == Level::Upper);

            // Onto the external on the lower half, off it on the upper one. The link onto it ends at 0;
            // the lap and the ramp lie between the two.
            const double onto{span_of(request, beside, loops - 1)};
            REQUIRE(joints.size() == 2);
            CHECK(joints[0]->from == beside);
            CHECK(joints[0]->to == loops - 1);
            CHECK(joints[0]->level_after == Level::Full);
            CHECK(joints[1]->from == loops - 1);
            CHECK(joints[1]->to == beside);
            CHECK(joints[1]->level_after == Level::Upper);
            CHECK(apart(joints[0]->at + onto / 2., 0., length) < 1e-9);
            CHECK(joints[1]->at - joints[0]->at == Approx(length + 3. + onto));
            // The path starts and ends in the middle of the link onto and off the external.
            CHECK(plan.start == Approx(-onto / 2.));
            CHECK(joints[0]->at - plan.start == Approx(double(loops - 1) * length));
            CHECK(plan.end - joints[1]->at == Approx(double(loops - 1) * length));

            // Each crossing is passed twice in each half, on the way in and out, at one place: the one
            // beside the external at the offset, each further one inwards 0.1 mm after the one before.
            double expected{offset};
            for (std::size_t pair = beside; pair-- > 0;) {
                INFO("pair " << pair);
                if (pair + 1 < beside)
                    expected += (span_of(request, pair + 1, pair + 2) + span_of(request, pair, pair + 1)) / 2. + 0.1;
                for (const std::vector<double> *places : {&lower[pair], &upper[pair]}) {
                    REQUIRE(places->size() == 2);
                    CHECK(apart((*places)[0], expected, length) < 1e-9);
                    CHECK(apart((*places)[1], expected, length) < 1e-9);
                }
            }
        }
}

TEST_CASE("is_valid sees a Half height external which misses its ramp", "[Routes][HalfHeight]")
{
    const Request request{request_of(circles(3))};
    Plan plan{plan_of(request)};
    for (Link &link : plan.links)
        if (link.kind == LinkKind::Joint && link.level_after == Level::Upper)
            link.at -= 3.;
    CHECK_FALSE(is_valid(plan, request));
}

TEST_CASE("half_height_half_loops holds both protection rules from three loops on", "[Routes][HalfHeight]")
{
    for (const double fraction : {0.5, 0.35, 0.6})
        for (std::size_t loops = 3; loops <= 8; ++loops) {
            INFO("loops " << loops << ", offset " << fraction);
            const Request request{request_of(circles(loops), 3., fraction)};
            const Joined result{joined(plan_of(request), request)};
            CHECK_FALSE(result.all_loops);
            CHECK_FALSE(result.all_pairs);
        }
    // With two loops there is only the joint: every place where it is touches both.
    const Request two{request_of(circles(2))};
    const Joined result{joined(plan_of(two), two)};
    CHECK(result.all_loops);
    CHECK(result.all_pairs);
}

TEST_CASE("A hand made b2 plan joins every loop at the external seam", "[Routes][HalfHeight]")
{
    // Variant b2 of the prototype: the upper half goes inwards by parallel links just after the link off
    // the external, a lap later.
    const Request request{request_of(circles(3))};
    Plan plan{plan_of(request)};
    const auto off{std::find_if(plan.links.begin(), plan.links.end(), [](const Link &link) {
        return link.kind == LinkKind::Joint && link.level_after == Level::Upper;
    })};
    REQUIRE(off != plan.links.end());
    const double at{off->at};
    const double length{request.lengths.back()};
    plan.links.erase(std::next(off), plan.links.end());
    plan.links.push_back({at + length, 1, 0, LinkKind::Plain, Level::Upper});
    plan.end = at + 2. * length;

    std::string why;
    const bool valid{is_valid(plan, request, &why)};
    INFO(why);
    CHECK(valid);
    CHECK(joined(plan, request).all_pairs);
}

TEST_CASE("half_height_half_loops refuses what does not fit and moves nothing", "[Routes][HalfHeight]")
{
    CHECK(half_height_half_loops(request_of(circles(1))).refusal == Refusal::TooFewLoops);

    // Two links and the ramp have to fit into half a lap.
    const double half_lap{PI * Radius};
    for (const std::size_t loops : {2u, 4u}) {
        INFO("loops " << loops);
        const Request too_long{request_of(circles(loops), half_lap - 2. * 5. + 0.01, 0.6)};
        CHECK(half_height_half_loops(too_long).refusal == Refusal::NoRoom);
    }
    CHECK(half_height_half_loops(request_of(circles(2), half_lap - 2. * 5. - 0.01)).plan.has_value());
    CHECK(half_height_half_loops(request_of(circles(3, 5.), 6.)).refusal == Refusal::NoRoom);

    // The first crossing needs the ramp, the link off the external and half of its own link after 0, and
    // half of it and the link onto the external before 0.
    Request request{request_of(circles(3))};
    const double onto{span_of(request, 1, 2)};
    const double half{span_of(request, 0, 1) / 2.};
    const double length{request.lengths.back()};
    request.offset = 3. + onto + half + 0.001;
    CHECK(half_height_half_loops(request).plan.has_value());
    request.offset = 3. + onto + half - 0.001;
    CHECK(half_height_half_loops(request).refusal == Refusal::NoRoom);
    request.offset = length - onto - half - 0.001;
    CHECK(half_height_half_loops(request).plan.has_value());
    request.offset = length - onto - half + 0.001;
    CHECK(half_height_half_loops(request).refusal == Refusal::NoRoom);

    // Six crossings from the offset at 90 % of the lap run into the link onto the external.
    CHECK(half_height_half_loops(request_of(circles(8), 3., 0.9)).refusal == Refusal::NoRoom);
    // Two loops have no crossing: any offset does.
    CHECK(half_height_half_loops(request_of(circles(2), 3., 0.02)).plan.has_value());
}

TEST_CASE("Half height needs half a layer at or above the minimum layer height", "[Routes][HalfHeight]")
{
    PrintConfig config;
    config.min_layer_height.values = {0.07, 0.04};
    CHECK_FALSE(half_height_refusal(config, 1, 0.15).has_value());
    CHECK(half_height_refusal(config, 1, 0.10) == std::optional<Reason>{Reason::HalfTooThin});
    CHECK_FALSE(half_height_refusal(config, 2, 0.10).has_value());
    // 0 is the default of 0.07.
    config.min_layer_height.values = {0.};
    CHECK_FALSE(half_height_refusal(config, 1, 0.15).has_value());
    CHECK(half_height_refusal(config, 1, 0.10) == std::optional<Reason>{Reason::HalfTooThin});
}

TEST_CASE("A Half height path climbs on a ramp of the asked length", "[Routes][HalfHeight]")
{
    for (const Order &order : Orders)
    for (const double ramp : {2., 3., 5., 15.})
        for (const bool hole : {false, true}) {
            INFO(order.name << ", ramp " << ramp << (hole ? ", hole" : ", contour"));
            const std::vector<LoopLine> loops{circles(3, Radius, hole)};
            const Plan plan{plan_of(request_of(loops, ramp), order.plan)};
            const double seam{0.3 * loops.back().arc.back()};
            const std::optional<Built> built{build(loops, plan, shape_with(ramp), seam)};
            REQUIRE(built.has_value());
            check_heights_never_decrease(*built);
            CHECK(built->samples.front().z == 0.5);
            CHECK(built->samples.back().z == 1.);

            const std::vector<Segment> segments{segments_of(*built)};
            const std::vector<std::size_t> climb{ramp_of(segments)};
            REQUIRE_FALSE(climb.empty());

            // One stretch, which starts at the seam of the external and is straight.
            const double angle{(hole ? -0.3 : 0.3) * 2. * PI};
            const Vec2d start{Radius * Vec2d{std::cos(angle), std::sin(angle)}};
            CHECK((segments[climb.front()].from - start).norm() < 0.01);
            double length{0.};
            for (std::size_t i = 0; i < climb.size(); ++i) {
                const Segment &segment{segments[climb[i]]};
                CHECK(climb[i] == climb.front() + i);
                const double middle{(length + segment.length / 2.) / ramp};
                length += segment.length;
                CHECK(segment.z_from == Approx(0.5 + 0.5 * (length - segment.length) / ramp).margin(2e-4));
                CHECK(segment.z_to == Approx(0.5 + 0.5 * length / ramp).margin(2e-4));
                // Flow of a segment: that of the straight ramp at its middle, and the reserve.
                CHECK(segment.flow == Approx((1. + reserve(shape_with(ramp))) * (1. + middle) / 2.).margin(2e-3));
            }
            CHECK(length == Approx(ramp).margin(2e-3));
            CHECK(built->steepest_rise == Approx(0.5 / ramp).epsilon(0.01));

            // Short segments of even length (STEP-38); the first flat one after the ramp is at least 1.05 mm.
            CHECK(climb.size() == std::size_t(std::ceil(ramp / RampStep - 1e-9)));
            for (const std::size_t i : climb) {
                CHECK(segments[i].length >= MinLinkStep);
                CHECK(segments[i].length <= RampStep + 1e-3);
            }
            CHECK(segments[climb.back() + 1].length >= MinRampBlock - 1e-3);

            check_ramp_sum(segments, shape_with(ramp));
        }
}

// Audit 029, finding 2: the corner took the place of the end of the ramp, a hair below the layer, and the level
// piece behind it was printed at the speed of the ramp.
TEST_CASE("A Half height path is level behind a ramp which ends at a corner", "[Routes][HalfHeight]")
{
    for (const Order &order : Orders)
        for (const double past : {0.0002, 0.0008, 0.0014}) {
            INFO(order.name << ", " << past << " mm past the corner");
            const std::vector<LoopLine> loops{squares(3)};
            const std::optional<Built> built{
                build(loops, plan_of(request_of(loops), order.plan), shape_with(3.), 27. + past)};
            REQUIRE(built.has_value());
            check_heights_never_decrease(*built);
            std::vector<Limit> limits;
            const GCode::SmoothPath path{to_smooth_path(built->samples, loops, LayerHeight, &limits)};
            double climbing{0.};
            for (std::size_t i = 0; i < path.size(); ++i)
                if (limits[i].climbs)
                    for (std::size_t k = 1; k < path[i].path.size(); ++k)
                        climbing += unscaled((path[i].path[k].point - path[i].path[k - 1].point).cast<double>().norm());
            CHECK(climbing == Approx(3.).margin(0.01));
        }
}

TEST_CASE("A Half height path writes its half beads as elements of half the height", "[Routes][HalfHeight]")
{
    for (const Order &order : Orders) {
        INFO(order.name);
        const std::vector<LoopLine> loops{circles(3)};
        const std::optional<Built> built{build(loops, plan_of(request_of(loops), order.plan), shape_with(3.), 0.)};
        REQUIRE(built.has_value());
        const GCode::SmoothPath path{to_smooth_path(built->samples, loops, LayerHeight)};

        int levels{0}; // the changes of the element height
        double previous{0.5};
        for (const GCode::SmoothPathElement &element : path) {
            const bool half{element.path_attributes.height < 0.1f};
            CHECK(element.path_attributes.height == Approx(half ? LayerHeight / 2. : LayerHeight));
            CHECK(element.path_attributes.mm3_per_mm == Approx((half ? 0.5 : 1.) * bead_area()));
            levels += (half ? 0.5 : 1.) != previous ? 1 : 0;
            previous = half ? 0.5 : 1.;
            for (std::size_t i = 0; i < element.path.size(); ++i) {
                const float fraction{element.path[i].height_fraction};
                // The nozzle is at (height_fraction - 1) * element height from the top of the layer.
                const double z{LayerHeight + (double(fraction) - 1.) * element.path_attributes.height};
                CHECK(z >= LayerHeight / 2. - 1e-6);
                CHECK(z <= LayerHeight + 1e-6);
                if (i == 0)
                    continue;
                CHECK(element.path[i].e_fraction <= float(1.001 * (1. + JointLastStepReserve)));
                CHECK(element.path[i].e_fraction >= float(MinFlowFraction));
            }
        }
        // Lower halves, then the external at full height, then upper halves.
        CHECK(levels == 2);
        CHECK(path.front().path.front().height_fraction == Approx(0.f).margin(1e-6));
        CHECK(path.back().path.back().height_fraction == Approx(1.f));
        // Without the flow rule as much plastic as three whole loops, within a part in 1000, and the rule's on top.
        double expected{0.};
        for (const LoopLine &loop : loops)
            expected += loop.arc.back() * bead_area();
        const Plan plan{plan_of(request_of(loops), order.plan)};
        const std::optional<Built> plain{build(loops, plan, without_rule(shape_with(3.)), 0.)};
        REQUIRE(plain.has_value());
        CHECK(volume_of(*plain, loops) == Approx(expected).epsilon(0.001));
        CHECK(rule_adds_its_own(*built, *plain, loops, plan, shape_with(3.)));
    }
}

TEST_CASE("A Half height path keeps the corners of a square wall", "[Routes][HalfHeight]")
{
    for (const Order &order : Orders) {
        INFO(order.name);
        const std::vector<LoopLine> loops{squares(3)};
        // The seam in the middle of a side, and 1 mm and 0.3 mm before and behind a corner.
        for (const double seam : {15., 29., 29.7, 30.3, 31.}) {
            INFO("seam " << seam);
            const std::optional<Built> built{build(loops, plan_of(request_of(loops), order.plan), shape_with(3.), seam)};
            REQUIRE(built.has_value());
            check_heights_never_decrease(*built);
            const std::vector<Segment> segments{segments_of(*built)};
            const std::vector<std::size_t> climb{ramp_of(segments)};
            REQUIRE_FALSE(climb.empty());
            const Vec2d start{seam <= 30. ? Vec2d{-15. + seam, -15.} : Vec2d{15., -15. + seam - 30.}};
            CHECK((segments[climb.front()].from - start).norm() < 0.01);
            // Nothing of the ramp cuts across a corner of the external.
            for (const std::size_t i : climb) {
                const Segment &segment{segments[i]};
                CHECK(std::max(std::abs(segment.middle.x()), std::abs(segment.middle.y())) == Approx(15.).margin(0.02));
            }
            check_ramp_sum(segments, shape_with(3.));
            // A corner does not make the climb look steeper: the speed is lowered for it (STEP-24).
            CHECK(built->steepest_rise == Approx(0.5 / 3.).epsilon(0.02));
        }
    }
}

TEST_CASE("A Half height fade is cut where its ramp is, wherever the seam lies", "[Routes][HalfHeight]")
{
    for (const Order &order : Orders) {
        INFO(order.name);
        // Sharp corners right beside the end of the ramp or of the fade, rounded ones where the shape needs
        // vertices between the 1 mm cuts, and a small ring.
        const struct
        {
            const char *name;
            std::vector<LoopLine> loops;
            double ramp;
        } walls[]{{"square", squares(3), 3.}, {"rounded square", rounded_squares(3), 5.}, {"ring", circles(3, 6.), 5.}};
        for (const auto &wall : walls) {
            const Plan plan{plan_of(request_of(wall.loops, wall.ramp), order.plan)};
            const double length{wall.loops.back().arc.back()};
            double worst_sum{0.}, worst_place{0.};
            for (int i = 0; i * 0.137 < length; ++i) {
                const std::optional<Built> built{build(wall.loops, plan, shape_with(wall.ramp), i * 0.137)};
                REQUIRE(built.has_value());
                const std::vector<Segment> segments{segments_of(*built)};
                const std::vector<std::size_t> climb{ramp_of(segments)};
                REQUIRE_FALSE(climb.empty());
                double along{0.};
                for (const std::size_t up : climb) {
                    const double x{along + segments[up].length / 2.};
                    along += segments[up].length;
                    double nearest{std::numeric_limits<double>::max()}, flow{0.};
                    for (std::size_t k = climb.back() + 1; k < segments.size(); ++k)
                        if (segments[k].height == 1. && (segments[k].middle - segments[up].middle).norm() < nearest) {
                            nearest = (segments[k].middle - segments[up].middle).norm();
                            flow = segments[k].flow;
                        }
                    worst_place = std::max(worst_place, nearest);
                    worst_sum = std::max(worst_sum,
                        std::abs(segments[up].flow + flow - ramp_and_fade(shape_with(wall.ramp), x)));
                }
            }
            INFO(wall.name << ": largest distance " << worst_place << " mm, largest error " << worst_sum << " of a bead");
            CHECK(worst_place <= 0.01);
            CHECK(worst_sum <= 0.005);
        }
    }
}

namespace {

// A thin wall: the innermost loop is the external of the hole.
std::vector<LoopLine> thin_circles(const std::size_t count)
{
    std::vector<LoopLine> loops{circles(count)};
    loops.front() = circle(Radius - double(count - 1) * spacing(), ExtrusionRole::ExternalPerimeter, false);
    return loops;
}

Request thin_request_of(const std::vector<LoopLine> &loops, const HoleSeam holes, const double offset_fraction = 0.5)
{
    Request request{request_of(loops, 3., offset_fraction)};
    request.thin = ThinWall{holes};
    return request;
}

} // namespace

TEST_CASE("half_height_half_loops goes onto the hole's external of a thin wall on the way through the upper half",
    "[Routes][HalfHeight]")
{
    struct Case
    {
        std::size_t internals;
        HoleSeam holes;
        double offset;
        bool fits;
    };
    const std::vector<Case> cases{
        // One internal: the joints alternate, 0 and the offset.
        {1, HoleSeam::Alternate, 0.5, true},
        {1, HoleSeam::Alternate, 0.25, true},
        {1, HoleSeam::Opposite, 0.25, true},
        // Both joints at one place of the one internal.
        {1, HoleSeam::SameAsOuter, 0.5, false},
        // Two internals: the hole's joint and the contour's are on different internals.
        {2, HoleSeam::Alternate, 0.5, true},
        {2, HoleSeam::SameAsOuter, 0.5, true},
        {2, HoleSeam::Opposite, 0.25, true},
        // The crossing of the internals is there.
        {2, HoleSeam::Opposite, 0.5, false},
        // Three internals: the hole's joint takes no overlap, so it has room here beside the second crossing.
        {3, HoleSeam::Alternate, 0.5, true},
        {3, HoleSeam::Opposite, 0.46, false},
        {3, HoleSeam::SameAsOuter, 0.5, true},
        {3, HoleSeam::Opposite, 0.25, true},
    };
    for (const Case &asked : cases) {
        INFO("internals " << asked.internals << ", holes " << int(asked.holes) << ", offset " << asked.offset);
        const std::size_t loops{asked.internals + 2};
        const Request request{thin_request_of(thin_circles(loops), asked.holes, asked.offset)};
        const PlanResult result{half_height_half_loops(request)};
        if (!asked.fits) {
            CHECK(result.refusal == Refusal::NoRoom);
            continue;
        }
        CHECK(result.refusal == Refusal::None);
        REQUIRE(result.plan.has_value());
        const Plan &plan{*result.plan};
        std::string why;
        const bool valid{is_valid(plan, request, &why)};
        INFO(why);
        CHECK(valid);

        const double length{request.lengths.back()};
        // The joints in order: onto the contour's external, off it, onto the hole's, off it.
        std::vector<const Link *> joints;
        for (const Link &link : plan.links)
            if (link.kind == LinkKind::Joint)
                joints.push_back(&link);
        REQUIRE(joints.size() == 4);
        const std::size_t beside{loops - 2}, external{loops - 1};
        const auto is = [](const Link &link, const std::size_t from, const std::size_t to, const Level level) {
            return link.from == from && link.to == to && link.level_after == level;
        };
        CHECK(is(*joints[0], beside, external, Level::Full));
        CHECK(is(*joints[1], external, beside, Level::Upper));
        CHECK(is(*joints[2], 1, 0, Level::Full));
        CHECK(is(*joints[3], 0, 1, Level::Upper));
        // One lap apart, whatever the overlap: the two links of the hole's joint cross.
        CHECK(joints[3]->at - joints[2]->at == Approx(length));
        CHECK(apart(joints[2]->at, hole_joint_place(request), length) < 1e-9);
        // All lower halves come before the first full height, the upper ones after the contour's external.
        for (const Link &link : plan.links)
            if (link.kind == LinkKind::Crossing)
                CHECK(((link.level_after == Level::Lower && link.at < joints[0]->at) ||
                       (link.level_after == Level::Upper && link.at > joints[1]->at)));
        // The path starts and ends on the internal beside the contour, never on an external.
        CHECK(plan.first_loop == beside);
        CHECK(plan.links.back().to == beside);

        const Joined touched{joined(plan, request)};
        CHECK_FALSE(touched.all_pairs);
        if (asked.internals == 1)
            CHECK_FALSE(touched.all_loops);
    }
}

TEST_CASE("A Half height path of a thin wall prints both externals at full height", "[Routes][HalfHeight]")
{
    for (const double overlap : {3.75, 0.})
        for (const std::size_t count : {3u, 4u}) {
            INFO("overlap " << overlap << ", loops " << count);
            const std::vector<LoopLine> loops{thin_circles(count)};
            Request request{thin_request_of(loops, HoleSeam::Alternate, count == 3 ? 0.5 : 0.4)};
            request.shape.overlap = overlap;
            const std::optional<Built> built{build(loops, plan_of(request), request.shape, 0.)};
            REQUIRE(built.has_value());
            check_heights_never_decrease(*built);
            CHECK(built->samples.front().z == 0.5);
            CHECK(built->samples.back().z == 1.);

            // Nothing below full height once the hole's external is being printed.
            const auto on_hole{std::find_if(built->samples.begin(), built->samples.end(),
                [](const Sample &sample) { return sample.loop == 0; })};
            REQUIRE(on_hole != built->samples.end());
            double on_full{0.};
            for (auto sample{on_hole}; sample != built->samples.end(); ++sample) {
                CHECK(sample->z == 1.);
                if (sample->loop == 0) {
                    CHECK(sample->height == 1.);
                    on_full += (sample->point - std::prev(sample)->point).norm();
                }
            }
            // One lap, whatever the overlap: the follow of the loop and half of each link.
            CHECK(on_full == Approx(loops.front().arc.back()).margin(0.5));

            const GCode::SmoothPath path{to_smooth_path(built->samples, loops, LayerHeight)};
            double volume{0.};
            for (const GCode::SmoothPathElement &element : path)
                for (std::size_t i = 1; i < element.path.size(); ++i) {
                    CHECK(element.path[i].e_fraction <= float(1.001 * (1. + JointLastStepReserve)));
                    volume += unscaled((element.path[i].point - element.path[i - 1].point).cast<double>().norm()) *
                        element.path_attributes.mm3_per_mm * element.path[i].e_fraction;
                }
            double expected{0.};
            for (const LoopLine &loop : loops)
                expected += loop.arc.back() * bead_area();
            CHECK(volume == Approx(expected).epsilon(0.003));
        }
}

namespace {

// The wall of a hole around this convex polygon, counter-clockwise: three loops, the external first in
// space and last in the list, all clockwise.
std::vector<LoopLine> hole_around(const std::vector<Vec2d> &corners)
{
    std::vector<LoopLine> loops;
    const std::size_t count{corners.size()};
    for (std::size_t loop = 0; loop < 3; ++loop) {
        const double out{double(2 - loop) * spacing()};
        std::vector<Vec2d> points;
        for (std::size_t i = 0; i < count; ++i) {
            const Vec2d in{(corners[i] - corners[(i + count - 1) % count]).normalized()};
            const Vec2d next{(corners[(i + 1) % count] - corners[i]).normalized()};
            const Vec2d a{in.y(), -in.x()}, b{next.y(), -next.x()};
            points.push_back(corners[i] + (a + b) / (1. + a.dot(b)) * out);
        }
        std::reverse(points.begin(), points.end());
        loops.push_back(loop_of(points, loop == 2 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
    }
    return loops;
}

std::vector<Vec2d> regular(const double radius, const int count)
{
    std::vector<Vec2d> corners;
    for (int i = 0; i < count; ++i)
        corners.emplace_back(radius * std::cos(2. * PI * i / count), radius * std::sin(2. * PI * i / count));
    return corners;
}

} // namespace

TEST_CASE("A Half height path fits a round hole wherever the seam lies", "[Routes][HalfHeight]")
{
    for (const Order &order : Orders) {
        INFO(order.name);
        // On a hole the partner point jumps at each vertex, so a link cannot end at every place to 0.001 mm.
        const struct
        {
            double radius; // of the polygon the three loops go round
            int facets;
            double link;
        } holes[]{{9., 48, 5.}, {9., 180, 5.}, {15., 48, 5.}, {15., 180, 5.},
            // Three perimeters round a hole of 6 mm as sliced, and other small ones, with short links.
            {3.22, 32, 3.}, {3., 48, 3.}, {6., 32, 3.}, {6., 360, 3.}, {9., 90, 3.}, {15., 360, 3.}};
        for (const auto &hole : holes) {
            const std::vector<LoopLine> loops{hole_around(regular(hole.radius, hole.facets))};
            Request request{request_of(loops)};
            request.shape.link = hole.link;
            request.shape.overlap = 0.75 * hole.link;
            const Plan plan{plan_of(request, order.plan)};
            const LoopLine &external{loops.back()};
            std::size_t refused{0}, empty{0};
            double farthest{0.}, worst_sum{0.}, worst_place{0.};
            for (int i = 0; i * 0.0731 < external.arc.back(); ++i) {
                const std::optional<Built> built{build(loops, plan, request.shape, i * 0.0731)};
                if (!built) {
                    ++refused;
                    continue;
                }
                // No move is so short and thin that its E is that of the move before (5 decimals of 1.75 mm
                // filament).
                for (const GCode::SmoothPathElement &element : to_smooth_path(built->samples, loops, LayerHeight))
                    for (std::size_t k = 1; k < element.path.size(); ++k)
                        empty += unscaled((element.path[k].point - element.path[k - 1].point).cast<double>().norm()) *
                            element.path_attributes.mm3_per_mm * element.path[k].e_fraction < 3e-5;
                // The ramp still starts at the seam.
                const std::vector<Segment> segments{segments_of(*built)};
                const std::vector<std::size_t> climb{ramp_of(segments)};
                REQUIRE_FALSE(climb.empty());
                const std::size_t next{std::size_t(
                    std::upper_bound(external.arc.begin(), external.arc.end(), i * 0.0731) - external.arc.begin())};
                const Vec2d seam{external.points[next - 1] +
                    (external.points[next] - external.points[next - 1]).normalized() *
                        (i * 0.0731 - external.arc[next - 1])};
                farthest = std::max(farthest, (segments[climb.front()].from - seam).norm());
                // And it and its fade still complete each other.
                double along{0.};
                for (const std::size_t up : climb) {
                    const double x{along + segments[up].length / 2.};
                    along += segments[up].length;
                    double nearest{std::numeric_limits<double>::max()}, flow{0.};
                    for (std::size_t k = climb.back() + 1; k < segments.size(); ++k)
                        if (segments[k].height == 1. && (segments[k].middle - segments[up].middle).norm() < nearest) {
                            nearest = (segments[k].middle - segments[up].middle).norm();
                            flow = segments[k].flow;
                        }
                    worst_place = std::max(worst_place, nearest);
                    worst_sum =
                        std::max(worst_sum, std::abs(segments[up].flow + flow - ramp_and_fade(request.shape, x)));
                }
            }
            INFO("radius " << hole.radius << ", " << hole.facets << " facets, link " << hole.link);
            CHECK(refused == 0);
            CHECK(empty == 0);
            CHECK(farthest < 0.05);
            CHECK(worst_place <= 0.03);
            CHECK(worst_sum <= 0.005);
        }
    }
}

TEST_CASE("A Half height path still refuses the corners of a hole", "[Routes][HalfHeight]")
{
    // Where a corner of the external is along a link, the link has to end at the seam as before: these are
    // the numbers of seam places, 0.0731 mm apart, that were refused before a near miss was allowed.
    const struct
    {
        const char *name;
        std::vector<Vec2d> corners;
        std::size_t refused;
    } holes[]{
        {"square", {{-15., -15.}, {15., -15.}, {15., 15.}, {-15., 15.}}, 18},
        {"hexagon", regular(12., 6), 12},
        {"octagon", regular(12., 8), 15},
    };
    for (const auto &hole : holes) {
        const std::vector<LoopLine> loops{hole_around(hole.corners)};
        const Request request{request_of(loops)};
        const Plan plan{plan_of(request)};
        std::size_t refused{0};
        for (int i = 0; i * 0.0731 < loops.back().arc.back(); ++i)
            refused += !build(loops, plan, request.shape, i * 0.0731).has_value();
        INFO(hole.name);
        CHECK(refused == hole.refused);
    }
}

// STEP-32: Half height in the owner's order, whole walls.

namespace {

// The loops in the order the path takes them.
std::vector<std::size_t> visits_of(const Plan &plan)
{
    std::vector<std::size_t> result{plan.first_loop};
    for (const Link &link : plan.links) {
        CHECK(link.from == result.back());
        result.push_back(link.to);
    }
    return result;
}

bool same_plan(const Plan &a, const Plan &b)
{
    return a.start == b.start && a.end == b.end && a.first_loop == b.first_loop && a.first_level == b.first_level &&
        a.end_ramps == b.end_ramps &&
        std::equal(a.links.begin(), a.links.end(), b.links.begin(), b.links.end(), [](const Link &x, const Link &y) {
            return x.at == y.at && x.from == y.from && x.to == y.to && x.kind == y.kind &&
                x.level_after == y.level_after;
        });
}

} // namespace

TEST_CASE("The two links of the hole's joint cross, each with the bead of the wall it is on", "[Routes][HalfHeight]")
{
    // The owner's pot: a wide internal between two externals, layer 0.15.
    const double internal_area{LayerHeight * Flow::rounded_rectangle_extrusion_spacing(0.65f, float(LayerHeight))};
    std::vector<LoopLine> loops{thin_circles(3)};
    for (ExtrusionAttributes &attributes : loops[1].attributes)
        attributes = {ExtrusionRole::Perimeter, ExtrusionFlow{internal_area, 0.65f, float(LayerHeight)}};
    double expected_volume{0.};
    for (const LoopLine &loop : loops)
        expected_volume += loop.arc.back() * loop.attributes.front().mm3_per_mm;

    for (const Order &order : {Orders[1]}) { // half_height() has one link onto the hole (STEP-37)
        INFO(order.name);
        Request request{thin_request_of(loops, HoleSeam::Alternate)};
        request.shape.overlap = 0.;
        const std::optional<Built> reference{build(loops, plan_of(request, order.plan), request.shape, 0.)};
        REQUIRE(reference.has_value());
        for (const double overlap : {0.1, 3.75})
            for (const double taper : {0., 1.}) {
                INFO("overlap " << overlap << ", taper " << taper);
                request.shape.overlap = overlap;
                request.shape.taper = taper;
                const Plan plan{plan_of(request, order.plan)};
                const std::optional<Built> built{build(loops, plan, request.shape, 0.)};
                REQUIRE(built.has_value());
                // Neither the overlap nor the taper is read.
                REQUIRE(built->samples.size() == reference->samples.size());
                std::size_t differ{0};
                for (std::size_t i = 0; i < built->samples.size(); ++i) {
                    const Sample &a{built->samples[i]}, &b{reference->samples[i]};
                    differ += (a.point - b.point).norm() > 1e-9 || std::abs(a.section - b.section) > 1e-12 ||
                        a.z != b.z || a.height != b.height || a.loop != b.loop;
                }
                CHECK(differ == 0);

                // Onto the hole's external and off it: one lap apart, so in the same stretch of wall.
                std::vector<const Link *> hole;
                for (const Link &link : plan.links)
                    if (link.kind == LinkKind::Joint && std::max(link.from, link.to) == 1)
                        hole.push_back(&link);
                REQUIRE(hole.size() == 2);
                CHECK(hole[1]->at - hole[0]->at == Approx(request.lengths.back()));

                const double span{span_of(request, 0, 1)};
                for (const Link *link : hole) {
                    std::size_t from_source{0}, to_target{0};
                    for (std::size_t i = 1; i < built->samples.size(); ++i) {
                        const Sample &sample{built->samples[i]};
                        const double t{(sample.t + built->samples[i - 1].t) / 2.};
                        const double u{(t - link->at) / span + 0.5};
                        if (u <= 0. || u >= 1. || sample.t <= built->samples[i - 1].t)
                            continue;
                        // Up to the middle the bead of the wall it leaves, after it that of the wall it goes to.
                        const std::size_t wall{u < 0.5 ? link->from : link->to};
                        const double height{wall == 0 ? 1. : 0.5};
                        INFO("u " << u << " from loop " << link->from << " to " << link->to);
                        CHECK(sample.loop == wall);
                        CHECK(sample.height == height);
                        CHECK(sample.section == Approx(height * loops[wall].attributes.front().mm3_per_mm));
                        CHECK(sample.z == 1.);
                        ++(u < 0.5 ? from_source : to_target);
                    }
                    CHECK(from_source > 5);
                    CHECK(to_target > 5);
                }
                CHECK(volume_of(*built, loops) == Approx(expected_volume).epsilon(0.003));
            }
    }
}

TEST_CASE("half_height lays every internal whole, innermost first and innermost last", "[Routes][HalfHeight]")
{
    for (std::size_t loops = 2; loops <= 8; ++loops) {
        INFO("loops " << loops);
        Request request{request_of(circles(loops))};
        const Plan plan{plan_of(request, half_height)};
        const double length{request.lengths.back()};
        const std::size_t external{loops - 1};

        std::string why;
        const bool valid{is_valid(plan, request, &why)};
        INFO(why);
        CHECK(valid);
        CHECK(plan.end_ramps);
        CHECK(plan.first_level == Level::Lower);
        CHECK(plan.first_loop == 0);

        // Out from the innermost loop to the external and back.
        std::vector<std::size_t> expected;
        for (std::size_t loop = 0; loop <= external; ++loop)
            expected.push_back(loop);
        for (std::size_t loop = external; loop-- > 0;)
            expected.push_back(loop);
        CHECK(visits_of(plan) == expected);

        const double onto{span_of(request, external - 1, external)};
        CHECK(plan.start == Approx(-onto / 2.));
        REQUIRE(plan.links.size() == 2 * external);
        const double off{-onto / 2. + double(external) * length + length + 3. + onto};
        for (std::size_t i = 1; i <= external; ++i) {
            INFO("link " << i);
            const Link &lower{plan.links[i - 1]};
            const Link &upper{plan.links[external + i - 1]};
            // The links of the lower half: each a lap after the one before, the last one onto the external.
            CHECK(lower.at == Approx(-onto / 2. + double(i) * length));
            CHECK(lower.kind == (i == external ? LinkKind::Joint : LinkKind::Plain));
            CHECK(lower.level_after == (i == external ? Level::Full : Level::Lower));
            // Those of the upper half: off the external after its ramp, then each a lap after the one before.
            CHECK(upper.at == Approx(off + double(i - 1) * length));
            CHECK(upper.kind == (i == 1 ? LinkKind::Joint : LinkKind::Plain));
            CHECK(upper.level_after == Level::Upper);
        }
        CHECK(plan.end == Approx(off + double(external) * length));

        // The offset is not read.
        for (const double offset : {1., 0.02 * length, 0.9 * length}) {
            INFO("offset " << offset);
            request.offset = offset;
            CHECK(same_plan(plan_of(request, half_height), plan));
        }
    }
}

TEST_CASE("half_height refuses what does not fit, whatever the offset", "[Routes][HalfHeight]")
{
    CHECK(half_height(request_of(circles(1))).refusal == Refusal::TooFewLoops);
    const double half_lap{PI * Radius};
    for (const std::size_t loops : {2u, 4u}) {
        INFO("loops " << loops);
        CHECK(half_height(request_of(circles(loops), half_lap - 2. * 5. + 0.01)).refusal == Refusal::NoRoom);
        CHECK(half_height(request_of(circles(loops), half_lap - 2. * 5. - 0.01)).plan.has_value());
    }
    // No crossing has to fit between the links onto and off the external.
    CHECK(half_height(request_of(circles(8), 3., 0.9)).plan.has_value());
    CHECK(half_height(request_of(circles(3), 3., 0.02)).plan.has_value());
}

TEST_CASE("A Half height path of whole walls is built wherever the one with half loops is", "[Routes][HalfHeight]")
{
    const struct
    {
        const char *name;
        std::vector<LoopLine> loops;
        double link;
    } walls[]{{"2 rings", circles(2, 6.), 5.}, {"3 rings", circles(3, 6.), 5.}, {"4 rings", circles(4, 6.), 5.},
        {"5 rings", circles(5, 8.), 5.}, {"3 rings round a hole", circles(3, 6., true), 5.},
        {"4 rings round a hole", circles(4, 6., true), 5.}, {"3 squares", squares(3), 5.}, {"4 squares", squares(4), 5.},
        {"a small hole", hole_around(regular(3.22, 32)), 3.},
        {"a square hole", hole_around({{-15., -15.}, {15., -15.}, {15., 15.}, {-15., 15.}}), 5.}};
    for (const auto &wall : walls) {
        Request request{request_of(wall.loops)};
        request.shape.link = wall.link;
        request.shape.overlap = 0.75 * wall.link;
        const Plan whole{plan_of(request, half_height)};
        const Plan halves{plan_of(request, half_height_half_loops)};
        double expected{0.};
        for (const LoopLine &loop : wall.loops)
            expected += loop.arc.back() * bead_area();
        std::size_t refused_alone{0}, down{0}, rule_off{0};
        double volume{0.};
        for (int i = 0; i * 0.137 < wall.loops.back().arc.back(); ++i) {
            const std::optional<Built> built{build(wall.loops, whole, request.shape, i * 0.137)};
            if (!built) {
                refused_alone += build(wall.loops, halves, request.shape, i * 0.137).has_value();
                continue;
            }
            double lowest{0.5};
            for (const Sample &sample : built->samples) {
                down += sample.z < lowest - 1e-9 || sample.z > 1. + 1e-9;
                lowest = sample.z;
            }
            // The plastic of the geometry, and on top of it that of the flow rule.
            const std::optional<Built> plain{build(wall.loops, whole, without_rule(request.shape), i * 0.137)};
            REQUIRE(plain.has_value());
            volume = std::max(volume, std::abs(volume_of(*plain, wall.loops) / expected - 1.));
            rule_off += !rule_adds_its_own(*built, *plain, wall.loops, whole, request.shape);
        }
        INFO(wall.name << ": largest error of the plastic " << 100. * volume << " %");
        CHECK(refused_alone == 0);
        CHECK(down == 0);
        CHECK(volume <= 0.003);
        CHECK(rule_off == 0);
    }
}

TEST_CASE("half_height of whole walls lines its joints up on a wall with infill", "[Routes][HalfHeight]")
{
    for (std::size_t loops = 2; loops <= 5; ++loops) {
        INFO("loops " << loops);
        const Request request{request_of(circles(loops))};
        const Plan plan{plan_of(request, half_height)};
        // All links of the lower half are at one place: no opening is kept from it, and Strict refuses it.
        const Joined result{joined(plan, request)};
        CHECK(result.all_loops);
        CHECK(result.all_pairs);
        CHECK(most_joined_loops(plan, request) >= loops);
        CHECK(most_joined_pairs(plan, request) + 1 >= loops);
        // Also where no half loop would be.
        CHECK(plan.links.size() == 2 * (loops - 1));
    }
}

// STEP-37: on a thin wall the hole's line is printed last, in one pass of full height.

TEST_CASE("half_height prints the hole's line of a thin wall last, whatever the holes setting",
    "[Routes][HalfHeight]")
{
    for (std::size_t internals = 1; internals <= 4; ++internals) {
        INFO("internals " << internals);
        const std::size_t loops{internals + 2};
        Request request{thin_request_of(thin_circles(loops), HoleSeam::SameAsOuter)};
        const Plan plan{plan_of(request, half_height)};
        std::string why;
        const bool valid{is_valid(plan, request, &why)};
        INFO(why);
        CHECK(valid);

        const double length{request.lengths.back()};
        const std::size_t external{loops - 1};
        // The order of a thick wall on the internals and the contour's external, then the hole's external.
        std::vector<std::size_t> expected;
        for (std::size_t loop = 1; loop <= external; ++loop)
            expected.push_back(loop);
        for (std::size_t loop = external; loop-- > 0;)
            expected.push_back(loop);
        CHECK(visits_of(plan) == expected);
        REQUIRE(plan.links.size() == 2 * internals + 1);

        // One link onto the hole's external and none back: one lap on it, and the path ends there.
        const Link &onto_hole{plan.links.back()};
        CHECK(onto_hole.from == 1);
        CHECK(onto_hole.to == 0);
        CHECK(onto_hole.kind == LinkKind::Joint);
        CHECK(onto_hole.level_after == Level::Full);
        CHECK(plan.end - onto_hole.at == Approx(length));
        // Beside the other joins: at the place of the links of the upper half.
        CHECK(apart(onto_hole.at, plan.links[internals].at, length) < 1e-9);
        for (const Link &link : plan.links)
            CHECK(link.kind != LinkKind::Crossing);

        // Neither the holes setting nor a painted seam nor the offset moves anything.
        for (const HoleSeam holes : {HoleSeam::Alternate, HoleSeam::SameAsOuter, HoleSeam::Opposite})
            for (const double fraction : {0., 0.25, 0.5}) {
                INFO("holes " << int(holes) << ", offset " << fraction);
                request = thin_request_of(thin_circles(loops), holes, fraction);
                CHECK(same_plan(plan_of(request, half_height), plan));
                request.thin->painted = length / 3.;
                CHECK(same_plan(plan_of(request, half_height), plan));
            }
    }
}

TEST_CASE("half_height says when the holes setting asks for another place than the seam", "[Routes][HalfHeight]")
{
    const auto elsewhere = [](const std::size_t loops, const HoleSeam holes, const double fraction,
                              const std::optional<double> painted = {}) {
        Request request{thin_request_of(thin_circles(loops), holes, fraction)};
        request.thin->painted = painted;
        return hole_join_asked_elsewhere(request);
    };
    CHECK_FALSE(elsewhere(3, HoleSeam::SameAsOuter, 0.5));
    CHECK(elsewhere(3, HoleSeam::Opposite, 0.));
    // Alternate: at the offset behind an odd number of internals, at the seam behind an even one.
    CHECK(elsewhere(3, HoleSeam::Alternate, 0.5));
    CHECK_FALSE(elsewhere(3, HoleSeam::Alternate, 0.));
    CHECK_FALSE(elsewhere(4, HoleSeam::Alternate, 0.5));
    CHECK(elsewhere(5, HoleSeam::Alternate, 0.25));
    // A seam painted on the hole wins over the setting: far from the seam, or at it.
    const double length{request_of(thin_circles(3)).lengths.back()};
    CHECK(elsewhere(3, HoleSeam::SameAsOuter, 0.5, length / 3.));
    CHECK_FALSE(elsewhere(3, HoleSeam::Opposite, 0.5, 2.));
    CHECK_FALSE(elsewhere(3, HoleSeam::Opposite, 0.5, -2.));
    // A wall with infill has no thin wall's join.
    CHECK_FALSE(hole_join_asked_elsewhere(request_of(circles(3))));
}

namespace {

// How often the path of a wall of circles round (0, 0) crosses itself at one height of the nozzle.
std::size_t crossings_of(const Built &built)
{
    std::vector<std::pair<Vec2d, double>> path;
    for (const Sample &sample : built.samples)
        path.emplace_back(sample.point, sample.z);
    return RouteTest::crossings_at_one_height(path);
}

} // namespace

TEST_CASE("A half_height path of a thin wall goes onto the hole's line once and ends on it", "[Routes][HalfHeight]")
{
    // The owner's pot: a wide internal between two externals, layer 0.15. And two internals of one width.
    const double internal_area{LayerHeight * Flow::rounded_rectangle_extrusion_spacing(0.65f, float(LayerHeight))};
    std::vector<LoopLine> pot{thin_circles(3)};
    for (ExtrusionAttributes &attributes : pot[1].attributes)
        attributes = {ExtrusionRole::Perimeter, ExtrusionFlow{internal_area, 0.65f, float(LayerHeight)}};

    for (const std::vector<LoopLine> &loops : {pot, thin_circles(4)}) {
        INFO("loops " << loops.size());
        // As saved: no offset, holes Alternate.
        const Request request{thin_request_of(loops, HoleSeam::Alternate, 0.)};
        const Plan plan{plan_of(request, half_height)};
        const std::optional<Built> built{build(loops, plan, request.shape, 0.)};
        REQUIRE(built.has_value());
        check_heights_never_decrease(*built);
        CHECK(built->samples.front().z == 0.5);

        // The hole's line: once, whole, at full height, last.
        const auto on_hole{std::find_if(built->samples.begin(), built->samples.end(),
            [](const Sample &sample) { return sample.loop == 0; })};
        REQUIRE(on_hole != built->samples.end());
        // On the link onto it the height is still on its way from half to full (STEP-38).
        CHECK(std::all_of(on_hole, built->samples.end(),
            [](const Sample &sample) { return sample.loop == 0 && sample.z == 1. && sample.height > 0.7; }));
        CHECK(built->samples.back().height == 1.);
        double swept{0.};
        for (auto sample{std::next(on_hole)}; sample < built->samples.end(); ++sample)
            swept += (sample->point - std::prev(sample)->point).norm();
        // A lap, half of the link onto it, and half of the narrowed bead behind the lap, which stops where the narrowing
        // bead would have 1 % of a line left, 0.65 mm short of its full length (audits 2026-12-27-049 and -051).
        CHECK(swept == Approx(loops.front().arc.back() + request.shape.link / 2. - 0.65).margin(0.3));

        // It ends with the narrowed bead, beside the lap, towards the hole's face (the smaller circle), but no more
        // than 0.1 mm from the middle of the line.
        const double radius{loops.front().points.front().norm()};
        CHECK(built->samples.back().point.norm() == Approx(radius - 0.1).margin(0.02));
        CHECK(built->samples.back().section >= 0.05 * loops.front().attributes.front().mm3_per_mm);
        CHECK(built->samples.back().section < 0.2 * loops.front().attributes.front().mm3_per_mm);
        // The narrowed bead is that of the hole's line, not the half bead of an internal: as high as the line,
        // and in all half of its full bead over its length, which is what the start of the lap leaves of it.
        double narrowed{0.}, narrowed_length{0.};
        for (std::size_t i = 1; i < built->samples.size(); ++i) {
            const Sample &sample{built->samples[i]};
            if ((sample.t + built->samples[i - 1].t) / 2. <= plan.end - span_of(request, 0, 1) / 2.)
                continue;
            const double step{(sample.point - built->samples[i - 1].point).norm()};
            narrowed += step * sample.section;
            narrowed_length += step;
            CHECK(sample.height == 1.);
        }
        CHECK(narrowed_length > 2.);
        CHECK(narrowed ==
            Approx(0.5 * request.shape.link * loops.front().attributes.front().mm3_per_mm).epsilon(0.05));

        // One link onto it: the plastic goes from the half bead of the internal to the full one of the hole,
        // half a bead high on the internal's side of the middle and full beyond it.
        const double half_bead{0.5 * loops[1].attributes.front().mm3_per_mm};
        const double full_bead{loops[0].attributes.front().mm3_per_mm};
        const double span{span_of(request, 0, 1)};
        const double at{plan.links.back().at};
        double previous{half_bead};
        // And its written width from that of the one wall to that of the other, with the height which gives
        // both (STEP-38).
        const double layer{loops[0].attributes.front().height};
        const auto written = [](const double section, const double height) {
            return section / height + height * (1. - PI / 4.);
        };
        // With the reserve of the flow rule in the width, not in the height: between the two ends it is
        // 1.02 times the width without it, less 2 % of the rounding of the height there.
        const double more{1. + reserve(request.shape)};
        const double plain_narrow{written(half_bead, 0.5 * layer)}, plain_wide{written(full_bead, layer)};
        const double rounding{reserve(request.shape) * layer * (1. - PI / 4.)};
        const double narrowest{more * std::min(plain_narrow, plain_wide) - rounding};
        const double widest{more * std::max(plain_narrow, plain_wide) - 0.5 * rounding};
        double previous_height{0.5};
        std::size_t on_link{0};
        for (std::size_t i = 1; i < built->samples.size(); ++i) {
            const Sample &sample{built->samples[i]};
            const double u{((sample.t + built->samples[i - 1].t) / 2. - at) / span + 0.5};
            if (u <= 0. || u >= 1.)
                continue;
            ++on_link;
            INFO("u " << u);
            CHECK(sample.z == 1.);
            CHECK(sample.loop == (u < 0.5 ? 1u : 0u));
            CHECK(sample.height >= previous_height - 1e-9);
            CHECK(sample.height <= 1. + 1e-9);
            previous_height = sample.height;
            CHECK(written(sample.section, sample.height * layer) >= narrowest - 1e-9);
            CHECK(written(sample.section, sample.height * layer) <= widest + 1e-9);
            CHECK((sample.section - previous) * (full_bead - half_bead) >= -1e-9);
            previous = sample.section;
        }
        CHECK(on_link > 20);
        CHECK(previous == Approx(more * full_bead).epsilon(0.01));

        CHECK(crossings_of(*built) == 0);
        double expected{0.};
        for (const LoopLine &loop : loops)
            expected += loop.arc.back() * loop.attributes.front().mm3_per_mm;
        CHECK(volume_of(*built, loops) == Approx(expected).epsilon(0.003));

        // The check sees the links of the other order, which cross: the hole's two, and with two internals the
        // crossing of each half.
        const Request offset{thin_request_of(loops, HoleSeam::Alternate, loops.size() == 3 ? 0.5 : 0.4)};
        const std::optional<Built> halves{
            build(loops, plan_of(offset, half_height_half_loops), offset.shape, 0.)};
        REQUIRE(halves.has_value());
        CHECK(crossings_of(*halves) == (loops.size() == 3 ? 1 : 3));
    }
}

TEST_CASE("The two orders of Half height are one with two loops", "[Routes][HalfHeight]")
{
    for (const double fraction : {0.02, 0.35, 0.5}) {
        INFO("offset " << fraction);
        const Request two{request_of(circles(2), 3., fraction)};
        CHECK(same_plan(plan_of(two, half_height), plan_of(two, half_height_half_loops)));
    }
}

TEST_CASE("A link which takes half a short loop or more adds no lap on it", "[Routes][HalfHeight]")
{
    // Twelve squares filled to the centre. On sharp corners half a link can take half of the innermost loop
    // or more, and the shortest way round it is then not the way the link went.
    const struct
    {
        const char *name;
        Planning plan;
        double link, innermost;
        double excess; // most mm of full bead beyond the loops; One crossing is normally short of them
        bool too_short; // for some places of the seam
    } cases[]{{"half height", half_height, 3., 1.35, 1., false}, {"half height", half_height, 3., 1.425, 1., false},
        {"one crossing", one_crossing, 3., 1.35, -1., false}, {"half height", half_height, 5., 3.25, 1., true}};
    for (const auto &wall : cases) {
        std::vector<LoopLine> loops;
        for (std::size_t i = 0; i < 12; ++i)
            loops.push_back(square(15. - wall.innermost / 8. - double(i) * spacing(),
                i == 11 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
        Request request{request_of(loops)};
        request.shape.link = wall.link;
        request.shape.overlap = 0.75 * wall.link;
        const Plan plan{plan_of(request, wall.plan)};
        double expected{0.};
        for (const LoopLine &loop : loops)
            expected += loop.arc.back() * bead_area();
        std::size_t refused{0};
        for (int i = 0; i < 16; ++i) {
            INFO(wall.name << ", link " << wall.link << ", innermost " << wall.innermost << ", seam " << i << "/16");
            Refusal refusal{Refusal::None};
            const std::optional<Built> built{
                build(loops, plan, request.shape, i / 16. * loops.back().arc.back(), &refusal)};
            if (built) {
                const std::optional<Built> plain{
                    build(loops, plan, without_rule(request.shape), i / 16. * loops.back().arc.back())};
                REQUIRE(plain.has_value());
                CHECK((volume_of(*plain, loops) - expected) / bead_area() <= wall.excess);
                if (wall.plan == half_height)
                    CHECK(rule_adds_its_own(*built, *plain, loops, plan, request.shape));
            } else {
                CHECK(refusal == Refusal::NoRoom);
                ++refused;
            }
        }
        CHECK((refused > 0) == wall.too_short);
        CHECK(refused < 16);
    }
}

namespace {

// STEP-43: an external of 290 mm and internals of 150 and 34 mm, which lie beside it over its lower side only
// near the seam at x = 0, the arc 10 of the external.
std::vector<LoopLine> diverging()
{
    const double s{spacing()};
    const double width{20. - 2. * s}, height{75. - width};
    return {
        loop_of({{-6.5, 2. * s}, {9.5, 2. * s}, {9.5, 4. * s}, {-6.5, 4. * s}}, ExtrusionRole::Perimeter),
        loop_of({{-10. + s, s}, {10. - s, s}, {10. - s, s + height}, {-10. + s, s + height}},
            ExtrusionRole::Perimeter),
        loop_of({{-10., 0.}, {10., 0.}, {10., 125.}, {-10., 125.}}, ExtrusionRole::ExternalPerimeter),
    };
}

// The plastic of the two inner lines of diverging(), y = spacing and 2 spacings, in each half, in stretches of
// 1 mm from x = -5 to 8 where the links lie: as shares of a half bead, the smallest and the largest.
std::pair<double, double> half_beads_beside_the_seam(const std::vector<Segment> &segments)
{
    const double s{spacing()};
    constexpr double from{-5.}, to{8.};
    std::vector<double> plastic(4 * std::size_t(to - from), 0.); // bin, line, half
    for (const Segment &segment : segments) {
        const double y{segment.middle.y()};
        if (y < 1e-9 || y > 3. * s)
            continue;
        const bool upper{segment.z_to > 0.5};
        // What the first line (y = s) gets of it, and the second: by the side way. The link which leaves the
        // external in the upper half grows on its way in: all of it is the internal's.
        double first{0.}, second{0.};
        if (y >= 2. * s)
            second = 1.;
        else if (y > s)
            second = (y - s) / s, first = 1. - second;
        else
            first = upper ? 1. : y / s;
        const double low{std::min(segment.from.x(), segment.to.x())};
        const double high{std::max(segment.from.x(), segment.to.x())};
        for (std::size_t bin = 0; bin < std::size_t(to - from); ++bin) {
            const double overlap{std::min(high, from + bin + 1.) - std::max(low, from + bin)};
            if (overlap <= 0.)
                continue;
            plastic[4 * bin + (upper ? 1 : 0)] += first * segment.flow * overlap;
            plastic[4 * bin + 2 + (upper ? 1 : 0)] += second * segment.flow * overlap;
        }
    }
    const auto [least, most]{std::minmax_element(plastic.begin(), plastic.end())};
    return {*least / 0.5, *most / 0.5};
}

} // namespace

TEST_CASE("A Half height path keeps the plastic per mm where loops are beside each other at the seam only",
          "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{diverging()};
    constexpr double seam{10.};
    const LinkLengths at_seam{link_lengths(loops, 1, seam, 5., 3.)};
    CHECK(at_seam.fitting == 3);
    REQUIRE(at_seam.lengths.size() == 3);
    for (const double length : at_seam.lengths)
        CHECK(length == Approx(290.).epsilon(0.01));

    // The plastic is put to a line by where the nozzle is, which with the flow rule is not where its plastic lies.
    Request request{request_of(loops)};
    request.shape = without_rule(request.shape);
    request.lengths = at_seam.lengths;
    const Plan plan{plan_of(request, half_height)};
    const std::optional<Built> built{build(loops, plan, request.shape, seam, nullptr, at_seam.lengths)};
    REQUIRE(built.has_value());

    const std::vector<Segment> segments{segments_of(*built)};
    double volume{0.};
    for (const Segment &segment : segments) {
        volume += segment.flow * segment.length;
        // Unbroken: what is long runs along a side of one of the loops.
        if (segment.length > 0.5)
            CHECK(std::any_of(loops.begin(), loops.end(), [&segment](const LoopLine &loop) {
                return std::any_of(loop.points.begin(), loop.points.end() - 1, [&](const Vec2d &point) {
                    const Vec2d &next{*(&point + 1)};
                    return std::abs(cross2(Vec2d{next - point}.normalized(), Vec2d{segment.middle - point})) < 0.01;
                });
            }));
    }
    CHECK(volume == Approx(loops[0].arc.back() + loops[1].arc.back() + loops[2].arc.back()).epsilon(0.003));
    const auto [least, most]{half_beads_beside_the_seam(segments)};
    CHECK(least > 0.98);
    CHECK(most < 1.02);

    // With the lengths of the whole loops the links of one half are not centred on each other.
    const Request whole{request_of(loops)};
    const std::optional<Built> skewed{build(loops, plan_of(whole, half_height), whole.shape, seam)};
    REQUIRE(skewed.has_value());
    const auto [skewed_least, skewed_most]{half_beads_beside_the_seam(segments_of(*skewed))};
    CHECK((skewed_least < 0.98 || skewed_most > 1.02));
}

TEST_CASE("A loop which passes the seam against the winding of the external is turned", "[Routes][HalfHeight]")
{
    const double s{spacing()};
    // The wall of a hole, whose external goes clockwise; the loop below it does not go round the hole, and so
    // runs against it when it goes clockwise too.
    std::vector<LoopLine> loops{
        loop_of({{-10., -s - 20.}, {-10., -s}, {10., -s}, {10., -s - 20.}}, ExtrusionRole::Perimeter),
        loop_of({{-10., 0.}, {-10., 10.}, {10., 10.}, {10., 0.}}, ExtrusionRole::ExternalPerimeter),
    };
    constexpr double seam{50.}; // at x = 0 of the lower side
    const std::vector<LoopLine> as_wound{loops};
    run_as_outer(loops, 1, seam);
    CHECK(loops[1].points == as_wound[1].points);
    CHECK(loops[0].points != as_wound[0].points);
    CHECK(loops[0].arc.back() == Approx(as_wound[0].arc.back()));

    const Request request{request_of(loops)};
    const Plan plan{plan_of(request, half_height)};
    CHECK_FALSE(build(as_wound, plan, request.shape, seam).has_value());
    const std::optional<Built> built{build(loops, plan, request.shape, seam)};
    REQUIRE(built.has_value());
    std::size_t along{0};
    for (const Segment &segment : segments_of(*built))
        if (std::abs(segment.middle.x()) < 9. && segment.middle.y() > -2. * s && segment.middle.y() < 0.5) {
            ++along;
            CHECK(segment.to.x() <= segment.from.x() + 1e-9); // on, never back
        }
    CHECK(along > 20);
}

TEST_CASE("Loops which follow all the way round are built as before", "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{circles(3)};
    std::vector<LoopLine> turned{loops};
    run_as_outer(turned, loops.size(), 7.);
    const LinkLengths lengths{link_lengths(loops, loops.size(), 7., 5., 3.)};
    const Request request{request_of(loops)};
    CHECK(lengths.lengths == request.lengths);
    CHECK(lengths.fitting == 3);
    for (std::size_t i = 0; i < loops.size(); ++i)
        CHECK(turned[i].points == loops[i].points);

    const Plan plan{plan_of(request, half_height)};
    const std::optional<Built> before{build(loops, plan, request.shape, 7.)};
    const std::optional<Built> after{build(turned, plan, request.shape, 7., nullptr, lengths.lengths)};
    REQUIRE(before.has_value());
    REQUIRE(after.has_value());
    REQUIRE(before->samples.size() == after->samples.size());
    for (std::size_t i = 0; i < before->samples.size(); ++i) {
        CHECK(before->samples[i].point == after->samples[i].point);
        CHECK(before->samples[i].section == after->samples[i].section);
        CHECK(before->samples[i].t == after->samples[i].t);
    }
}

namespace {

// STEP-46. The plastic of the internal lines of a wall of circles, in stretches of 1 mm of angle and in each half,
// as shares of what all of them together should have there: the smallest and the largest. The external is left
// out of the links onto and off it by the side way of each of their pieces.
std::pair<double, double> half_beads_all_round(const std::vector<Segment> &segments, const std::size_t loops)
{
    const double s{spacing()};
    const double external{Radius}, beside{Radius - s};
    double radii{0.};
    for (std::size_t i = 0; i + 1 < loops; ++i)
        radii += Radius - double(loops - 1 - i) * s;
    const int bins{int(std::floor(2. * PI * external))};
    std::vector<double> plastic(2 * std::size_t(bins), 0.);
    for (const Segment &segment : segments) {
        const double r{segment.middle.norm()};
        if (segment.height > 0.75 || r > external + 1e-6) // the external's ramp, lap and fade
            continue;
        const bool upper{segment.z_to > 0.5};
        double flow{segment.flow};
        if (r > beside + 1e-6 && !upper) // the link onto the external lays its lower half too
            flow -= 0.5 * (r - beside) / s;
        if (r >= external - 1e-6)
            continue;
        const double from{std::atan2(segment.from.y(), segment.from.x())};
        double way{std::atan2(segment.to.y(), segment.to.x()) - from};
        way += way < -PI ? 2. * PI : way > PI ? -2. * PI : 0.;
        const double radius{std::max(r, Radius - double(loops - 1) * s)};
        const int parts{std::max(1, int(std::ceil(std::abs(way) * radius / 0.002)))};
        for (int i = 0; i < parts; ++i) {
            double angle{from + way * (i + 0.5) / parts};
            angle += angle < 0. ? 2. * PI : 0.;
            const std::size_t bin{std::min(std::size_t(angle / (2. * PI) * bins), std::size_t(bins - 1))};
            plastic[2 * bin + (upper ? 1 : 0)] += flow * std::abs(way) * radius / parts;
        }
    }
    const double expected{0.5 * radii * 2. * PI / bins};
    const auto [least, most]{std::minmax_element(plastic.begin(), plastic.end())};
    return {*least / expected, *most / expected};
}

// The plan of half_height() with every inner step slid by `slide` mm from that outside it: backwards in the lower
// half, forwards in the upper one.
Plan slid(const Request &request, const double slide)
{
    Plan plan{plan_of(request, half_height)};
    for (Link &link : plan.links)
        if (link.kind == LinkKind::Plain)
            link.slide = link.level_after == Level::Lower ? -slide : slide;
    return plan;
}

} // namespace

TEST_CASE("Half height: steps which slide share the plastic of the stretch passed twice", "[Routes][HalfHeight]")
{
    for (const std::size_t count : {3u, 4u}) {
        const std::vector<LoopLine> loops{circles(count)};
        const Request request{request_of(loops)};
        const double lap{loops.front().arc.back()};
        for (const double slide : {0., 1., 4., 6., 12., 0.7 * lap}) {
            INFO(count << " loops, slide " << slide);
            const Plan plan{slid(request, slide)};
            const std::optional<Built> built{build(loops, plan, request.shape, 0.)};
            const std::optional<Built> plain{build(loops, plan, without_rule(request.shape), 0.)};
            REQUIRE(built.has_value());
            REQUIRE(plain.has_value());
            CHECK(rule_adds_its_own(*built, *plain, loops, plan, request.shape));
            // What the sliding shares out, without the rule's extra plastic.
            const std::vector<Segment> segments{segments_of(*plain)};
            const auto [least, most]{half_beads_all_round(segments, count)};
            CHECK(least > 0.98);
            CHECK(most < 1.02);
            for (const Segment &segment : segments) {
                const double from{std::atan2(segment.from.y(), segment.from.x())};
                double way{std::atan2(segment.to.y(), segment.to.x()) - from};
                way += way < -PI ? 2. * PI : way > PI ? -2. * PI : 0.;
                CHECK(way > -1e-9); // on, never back
                CHECK(segment.z_to >= segment.z_from - 1e-12);
                CHECK(segment.flow > 0.);
            }
        }
    }
}

// Review 032, finding 4: the pass which lays next to nothing has MinFlowFraction but for the rounding of the merged
// pieces. A small loop is joined wherever it is when that pass lays nothing at all.
TEST_CASE("Half height: a small loop is joined where the line beside it is passed twice", "[Routes][HalfHeight][Pickup]")
{
    const std::vector<LoopLine> loops{squares(3)};
    const Request request{request_of(loops)};
    const double side{15. - spacing()}; // of the middle line, the one between two moved steps
    std::size_t above{0}, beside_empty{0};
    for (const double slide : {12., 20., 28., 36., 40., 47., 55.}) {
        const std::optional<Built> built{build(loops, slid(request, slide), request.shape, 15.)};
        REQUIRE(built.has_value());
        std::vector<Sample> nothing{built->samples};
        std::vector<std::pair<Vec2d, Vec2d>> empty;
        for (std::size_t i = 1; i < nothing.size(); ++i) {
            Sample &sample{nothing[i]};
            const double least{MinFlowFraction * bead_area() * sample.height};
            if (sample.loop != 1 || std::abs(sample.section / least - 1.) > 1e-9)
                continue;
            above += sample.section > least;
            sample.section = 0.;
            empty.emplace_back(nothing[i - 1].point, sample.point);
        }
        for (double x = -13.; x <= 13.; x += 0.05)
            for (const double turn : {0., 0.5 * PI, PI, 1.5 * PI}) {
                const Eigen::Rotation2Dd rotated{turn};
                const Vec2d there{rotated * Vec2d{x, -side}};
                if (std::none_of(empty.begin(), empty.end(), [&there](const std::pair<Vec2d, Vec2d> &piece) {
                        const Vec2d way{piece.second - piece.first};
                        const double at{std::clamp((there - piece.first).dot(way) / way.squaredNorm(), 0., 1.)};
                        return (piece.first + way * at - there).norm() < 1e-3;
                    }))
                    continue;
                std::vector<Vec2d> corners;
                const double near{-side + spacing()}, far{-side + 2. * spacing()};
                for (const Vec2d &corner : {Vec2d{x - 1., near}, Vec2d{x + 1., near}, Vec2d{x + 1., far}, Vec2d{x - 1., far}})
                    corners.push_back(rotated * corner);
                const LoopLine small{loop_of(corners, ExtrusionRole::Perimeter)};
                const auto joined = [&](std::vector<Sample> samples) {
                    std::vector<LoopLine> lines{loops};
                    return pick_up(samples, lines, small, {1}, PickupShape::UTurn).joined;
                };
                if (!joined(nothing))
                    continue;
                ++beside_empty;
                INFO("slide " << slide << ", " << x << " on side " << turn);
                CHECK(joined(built->samples));
            }
    }
    CHECK(above > 0); // rounded up: what the test is about
    CHECK(beside_empty > 50);
}

namespace {

// A square of 20 mm, counter-clockwise from its lower left corner, with a fin of 0.5 mm standing `height` mm out of
// its upper side at x = 0, and the line 0.4 mm inside it which does not follow the fin.
std::vector<LoopLine> fin_loops(const double height)
{
    return {
        loop_of({{-9.6, -9.6}, {9.6, -9.6}, {9.6, 9.6}, {-9.6, 9.6}}, ExtrusionRole::Perimeter),
        loop_of({{-10., -10.}, {10., -10.}, {10., 10.}, {0.25, 10.}, {0.25, 10. + height}, {-0.25, 10. + height},
                    {-0.25, 10.}, {-10., 10.}}, ExtrusionRole::ExternalPerimeter),
    };
}

// The nearest way either side from `seam`, in steps of 0.05 mm, at which both steps of the external fit.
double nearest_fitting_seam(const std::vector<LoopLine> &loops, const Shape &shape, const double seam)
{
    StepFinder finder{loops, 1, shape};
    for (int i = 0; i < 2000; ++i)
        for (const double way : {0.05 * i, -0.05 * i}) {
            finder.turn(0, seam + way);
            const StepFinder::External fits{finder.external_fits(seam + way, 0.)};
            if (fits.onto && fits.off)
                return way;
        }
    return 1e9;
}

} // namespace

TEST_CASE("Half height: a seam on a fin moves to the nearest place which fits, a painted one stays",
          "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{fin_loops(5.)};
    const Shape shape{shape_with(3.)};
    // The seam at the top of the fin.
    const double seam{20. + 20. + 9.75 + 5. + 0.25};
    bool painted{false};
    const std::optional<HalfHeightSteps> steps{
        half_height_steps(loops, 1, shape, seam, false, false, std::nullopt, {}, painted)};
    REQUIRE(steps.has_value());
    CHECK_FALSE(painted);
    CHECK(steps->lines.size() == 2);
    CHECK(steps->moved.seam > 0.);
    CHECK(steps->moved.seam == Approx(std::abs(nearest_fitting_seam(loops, shape, seam))).margin(0.1));
    CHECK(std::abs(std::abs(steps->seam - seam) - steps->moved.seam) < 1e-9);

    CHECK_FALSE(half_height_steps(loops, 1, shape, seam, true, false, std::nullopt, {}, painted).has_value());
    CHECK(painted);
}

TEST_CASE("Half height: where only the step off the external fails, the path steps off later", "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{fin_loops(1.)};
    const Shape shape{shape_with(3.)};
    // On the upper side, 3 mm before the fin: the step off would start on it.
    const double seam{20. + 20. + 10. - 3.};
    bool painted{false};
    for (const bool fixed : {false, true}) {
        const std::optional<HalfHeightSteps> steps{
            half_height_steps(loops, 1, shape, seam, fixed, false, std::nullopt, {}, painted)};
        REQUIRE(steps.has_value());
        CHECK_FALSE(painted);
        CHECK(steps->seam == seam);
        CHECK(steps->moved.seam == 0.);
        CHECK(steps->upper[0] > 0.);
        CHECK(steps->upper[0] <= shape.link);
        CHECK(steps->moved.inner == steps->upper[0]);

        Request request{request_of(steps->lines)};
        request.lengths = steps->lengths;
        Plan plan{plan_of(request, half_height)};
        steps->put_on(plan, false);
        const std::optional<Built> built{build(steps->lines, plan, shape, steps->seam, nullptr, steps->lengths)};
        REQUIRE(built.has_value());
        // Behind the fade it goes on over the finished external with next to no plastic.
        double thin{0.}, volume{0.};
        for (const Segment &segment : segments_of(*built)) {
            volume += segment.flow * segment.length;
            if (segment.height > 0.75 && segment.flow == Approx(MinFlowFraction))
                thin += segment.length;
        }
        CHECK(thin == Approx(steps->upper[0]).margin(0.1));
        CHECK(volume == Approx(loops[0].arc.back() + loops[1].arc.back()).epsilon(0.005));
    }
}

namespace {

// A wall of perimeters around an equilateral triangle of 40 mm, its corners of 60 degrees.
std::vector<LoopLine> triangle_loops(const int count = 3)
{
    const double s{spacing()}, side{40.}, high{std::sqrt(3.) / 2. * side};
    std::vector<LoopLine> loops;
    for (int i = count - 1; i >= 0; --i) {
        const double d{i * s};
        loops.push_back(loop_of({{std::sqrt(3.) * d, d}, {side - std::sqrt(3.) * d, d}, {side / 2., high - 2. * d}},
            i == 0 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
    }
    return loops;
}

} // namespace

TEST_CASE("A crossing which does not fit at the offset moves to where it does", "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{triangle_loops()};
    const Shape shape{shape_with(3.)};
    // The seam in the middle of the lower side, and the offset on the corner behind it.
    constexpr double seam{20.}, corner{20.};
    using PlanOf = PlanResult (*)(const Request &);
    for (const auto &[name, plan_of_mode] : {std::pair<const char *, PlanOf>{"half loops", half_loops},
             {"one crossing", one_crossing}, {"half height + half loops", half_height_half_loops}}) {
        INFO(name);
        const bool together{plan_of_mode == one_crossing};
        const auto volume = [&](const Built &built) {
            double sum{0.};
            for (const Segment &segment : segments_of(built))
                sum += segment.flow * segment.length;
            return sum;
        };
        Request fits{request_of(loops)};
        fits.shape = shape;
        fits.offset = 40.;
        const std::optional<Built> as_planned{build(loops, *plan_of_mode(fits).plan, shape, seam)};
        REQUIRE(as_planned.has_value());

        Request request{fits};
        request.offset = corner;
        Refusal refusal{Refusal::None};
        REQUIRE_FALSE(build(loops, *plan_of_mode(request).plan, shape, seam, &refusal).has_value());
        REQUIRE(refusal != Refusal::NoRoom);

        double at{seam};
        Plan plan;
        Moved moved;
        bool painted{false};
        const std::optional<Built> built{
            move_steps(loops, plan_of_mode, together, request, at, false, plan, moved, painted, refusal)};
        REQUIRE(built.has_value());
        CHECK(at == seam);
        CHECK(moved.seam == 0.);
        CHECK(moved.inner > 0.);
        CHECK(moved.inner < 6.);
        if (together) {
            // All parallel links at once, by the value in the request.
            CHECK(std::abs(request.offset - corner) == Approx(moved.inner));
            CHECK(std::all_of(request.moves.begin(), request.moves.end(), [](const double way) { return way == 0.; }));
        } else {
            CHECK(request.offset == corner);
            CHECK(std::count_if(request.moves.begin(), request.moves.end(), [](const double way) { return way != 0.; }) == 1);
        }
        CHECK(volume(*built) == Approx(volume(*as_planned)).epsilon(0.005));
    }
}

// Each crossing is reckoned from the one outside it, so only the outermost is to take the move of the seam back.
TEST_CASE("Half height + half loops: a moved seam leaves every crossing at its place", "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{triangle_loops(4)};
    const Shape shape{shape_with(3.)};
    // A corner in the middle of the link onto the external, and the crossings on the side behind it.
    constexpr double seam{42.5};
    Request request{request_of(loops)};
    request.shape = shape;
    request.offset = 20.;
    const Plan planned{*half_height_half_loops(request).plan};
    Refusal refusal{Refusal::None};
    REQUIRE_FALSE(build(loops, planned, shape, seam, &refusal).has_value());
    REQUIRE(refusal != Refusal::NoRoom);

    double at{seam};
    Plan plan;
    Moved moved;
    bool painted{false};
    REQUIRE(move_steps(loops, half_height_half_loops, false, request, at, false, plan, moved, painted, refusal)
        .has_value());
    CHECK(at != seam);
    CHECK(moved.seam > 0.);

    // Where the crossings are on the wall, one by one in print order.
    const auto places = [&loops](const Plan &of, const double its_seam) {
        const double length{loops.back().arc.back()};
        std::vector<std::pair<std::size_t, double>> result;
        for (const Link &link : of.links)
            if (link.kind == LinkKind::Crossing)
                result.emplace_back(std::min(link.from, link.to), std::fmod(its_seam + link.at + 4. * length, length));
        return result;
    };
    const auto before{places(planned, seam)}, after{places(plan, at)};
    REQUIRE(before.size() == 8);
    REQUIRE(after.size() == before.size());
    for (std::size_t i = 0; i < before.size(); ++i) {
        INFO("crossing " << i << " between loops " << before[i].first << " and " << before[i].first + 1);
        CHECK(after[i].first == before[i].first);
        CHECK(after[i].second == Approx(before[i].second).margin(1e-6));
    }
}

// ---- STEP-06: the short start of the join at the infill start ----

namespace {

// The plastic of each internal line of a wall of circles by place: the lines 1, 2, ... inwards from the external, in
// stretches of 0.4 mm of angle, mm3 put to a line by where the nozzle is. Those of both halves together.
std::vector<std::vector<double>> plastic_by_place(const Built &built, const std::size_t loops)
{
    const double s{spacing()};
    const int bins{int(std::floor(2. * PI * Radius / 0.4))};
    std::vector<std::vector<double>> result(loops - 1, std::vector<double>(bins, 0.));
    for (const Segment &segment : segments_of(built)) {
        const double from{std::atan2(segment.from.y(), segment.from.x())};
        double way{std::atan2(segment.to.y(), segment.to.x()) - from};
        way += way < -PI ? 2. * PI : way > PI ? -2. * PI : 0.;
        const int parts{std::max(1, int(std::ceil(segment.length / 0.002)))};
        for (int i = 0; i < parts; ++i) {
            const Vec2d at{segment.from + (segment.to - segment.from) * (i + 0.5) / parts};
            // What lies beyond the innermost line is its own.
            const double depth{std::min((Radius - at.norm()) / s, double(loops - 1))};
            if (depth < 0.5) // the external and what is half way to it
                continue;
            const std::size_t near{std::size_t(depth)};
            const double share{depth - double(near)};
            double angle{from + way * (i + 0.5) / parts};
            angle = wrapped(angle, 2. * PI);
            const std::size_t bin{std::min(std::size_t(angle / (2. * PI) * bins), std::size_t(bins - 1))};
            const double volume{segment.flow * bead_area() * segment.length / parts};
            for (const auto &[line, of] : {std::pair{near, 1. - share}, std::pair{near + 1, share}})
                if (line >= 1 && line < loops)
                    result[line - 1][bin] += of * volume;
        }
    }
    return result;
}

// The most a stretch of the wall has more or less plastic on its internal lines in one path than in the other, as a
// share of what there is in the other, one bead of the innermost line at least. By all of them together: a link which
// goes from a half bead to a full one lies between two of them.
double plastic_apart(const Built &a, const Built &b, const std::size_t loops)
{
    const auto first{plastic_by_place(a, loops)}, second{plastic_by_place(b, loops)};
    const double s{spacing()};
    const double bead{bead_area() * (Radius - double(loops - 1) * s) * 2. * PI / first.front().size()};
    double most{0.};
    for (std::size_t bin = 0; bin < first.front().size(); ++bin) {
        double of_first{0.}, of_second{0.};
        for (std::size_t line = 0; line < first.size(); ++line) {
            of_first += first[line][bin];
            of_second += second[line][bin];
        }
        most = std::max(most, std::abs(of_first - of_second) / std::max(of_second, bead));
    }
    return most;
}

// The place on the innermost line of a wall coordinate of circles().
Vec2d on_innermost(const std::vector<LoopLine> &loops, const double t, const bool hole)
{
    const double angle{(hole ? -1. : 1.) * t / Radius};
    const double radius{Radius + (hole ? 1. : -1.) * double(loops.size() - 1) * spacing()};
    return {radius * std::cos(angle), radius * std::sin(angle)};
}

// The short start, checked against the plain path of the same plan.
void check_short_start(const std::vector<LoopLine> &loops, const Request &plain, const double lands,
    const double expected, const Plan &plain_plan, const Plan &plan, const bool hole)
{
    Request request{plain};
    const std::size_t count{loops.size()};
    const std::optional<Built> built{build(loops, plan, request.shape, 0.)};
    const std::optional<Built> without{build(loops, plain_plan, request.shape, 0.)};
    const std::optional<Built> built_bare{build(loops, plan, without_rule(request.shape), 0.)};
    const std::optional<Built> bare{build(loops, plain_plan, without_rule(request.shape), 0.)};
    REQUIRE(built.has_value());
    REQUIRE(without.has_value());
    REQUIRE(built_bare.has_value());
    REQUIRE(bare.has_value());
    INFO("lands " << lands << ", expected " << expected);
    CHECK((built->samples.front().point - on_innermost(loops, expected, hole)).norm() < 0.05);
    CHECK((built->samples.back().point - without->samples.back().point).norm() < 0.01);
    CHECK(built->samples.front().section < 0.05 * bead_area());
    // The same plastic at every place of every inner line, and in all.
    CHECK(plastic_apart(*built_bare, *bare, count) < 0.01);
    CHECK(volume_of(*built_bare, loops) == Approx(volume_of(*bare, loops)).epsilon(0.001));
    CHECK(volume_of(*built, loops) == Approx(volume_of(*without, loops)).epsilon(0.001));

    // Never down again after the climb.
    bool top{false};
    for (const Sample &sample : built->samples) {
        top = top || sample.z == 1.;
        if (top)
            CHECK(sample.z == 1.);
    }
    // The lower half of the innermost line lies from the start to the first link, and nowhere else.
    const double innermost{Radius - double(count - 1) * spacing()};
    const double first_link{wrapped(plain_plan.links.front().at, 2. * PI * Radius)};
    const double reach{wrapped(first_link - expected, 2. * PI * Radius) + request.shape.link};
    // Where only the upper half lies, it has the full height and a full bead.
    double slid_on{0.};
    for (const Link &link : plain_plan.links)
        if (link.kind == LinkKind::Plain && link.level_after == Level::Upper)
            slid_on += link.slide * request.lengths.back() / request.lengths[std::max(link.from, link.to)];
    const double tip{wrapped(plain_plan.end + span_of(request, 0, 1) / 2. + slid_on, 2. * PI * Radius)};
    const double only_upper{wrapped(expected - tip, 2. * PI * Radius)};
    for (const Segment &segment : segments_of(*built_bare)) {
        const double r{segment.middle.norm()};
        if (std::abs(r - innermost) > 0.02 || segment.length < 1e-3)
            continue;
        const double t{wrapped((hole ? -1. : 1.) * std::atan2(segment.middle.y(), segment.middle.x()) * Radius,
            2. * PI * Radius)};
        if (segment.z_to < 1.) {
            CHECK(wrapped(t - expected, 2. * PI * Radius) <= reach + 0.3);
        } else if (wrapped(t - tip, 2. * PI * Radius) > 0.2 &&
            wrapped(t - tip, 2. * PI * Radius) < only_upper - 0.2) {
            CHECK(segment.height == Approx(1.).margin(1e-9));
            CHECK(segment.flow == Approx(1.).margin(0.001));
        }
    }
    // The plastic changes smoothly along the innermost line.
    const std::vector<Segment> segments{segments_of(*built_bare)};
    for (std::size_t i = 1; i + 1 < segments.size(); ++i)
        if (std::abs(segments[i].middle.norm() - innermost) < 0.02 &&
            std::abs(segments[i - 1].middle.norm() - innermost) < 0.02 && segments[i].z_to == 1. &&
            segments[i - 1].z_to == 1. && segments[i].length > 1e-3 && segments[i - 1].length > 1e-3 &&
            wrapped(std::atan2(segments[i].middle.y(), segments[i].middle.x()) * (hole ? -Radius : Radius) - tip,
                2. * PI * Radius) > 0.5)
            CHECK(std::abs(segments[i].flow - segments[i - 1].flow) < 0.1);
}

} // namespace

TEST_CASE("Half height: a short start begins where it lands and ends where the plain path ends",
    "[Routes][HalfHeight][Join]")
{
    for (const std::size_t count : {3u, 4u})
        for (const bool hole : {false, true}) {
            INFO(count << " loops, hole " << hole);
            const std::vector<LoopLine> loops{circles(count, Radius, hole)};
            Request request{request_of(loops)};
            const Plan plain{plan_of(request, half_height)};
            const std::optional<Landing> room{landing_of(plain, request)};
            REQUIRE(room.has_value());
            const double length{request.lengths.back()};
            // From the last tip, a ramp and a link behind the seam, to two links before the seam.
            CHECK(wrapped(room->from, length) == Approx(request.shape.ramp +
                (span_of(request, count - 1, count - 2) + span_of(request, 0, 1)) / 2.).margin(0.05));
            CHECK(wrapped(room->to, length) == Approx(length - 2. * span_of(request, 0, 1)).margin(2.2));
            const double forbidden{wrapped(room->from - room->to, length)};
            // At the last tip, a little behind it, in the middle, at the last place, and in the forbidden stretch
            // near each end.
            const std::vector<std::pair<double, double>> places{{room->from, room->from},
                {room->from - 1., room->from}, {(room->from + room->to) / 2., (room->from + room->to) / 2.},
                {room->to, room->to}, {room->to + 1., room->to}, {room->from - 0.3 * forbidden, room->from}};
            for (const auto &[lands, expected] : places) {
                request.lands = lands;
                const Plan plan{plan_of(request, half_height)};
                CHECK(plan.lands);
                CHECK(plan.links.size() == plain.links.size());
                CHECK(plan.end == plain.end);
                std::string why;
                CHECK(is_valid(plan, request, &why));
                INFO(why);
                check_short_start(loops, request, lands, expected, plain, plan, hole);
            }
        }
}

TEST_CASE("Half height: a short start holds with slid steps", "[Routes][HalfHeight][Join]")
{
    for (const std::size_t count : {3u, 4u}) {
        const std::vector<LoopLine> loops{circles(count)};
        Request request{request_of(loops)};
        for (const double slide : {1., 6., 12.}) {
            INFO(count << " loops, slide " << slide);
            const Plan plain{slid(request, slide)};
            const std::optional<Landing> room{landing_of(plain, request)};
            REQUIRE(room.has_value());
            // Slid steps follow from the step onto or off the external, each by its slide: of 3 loops the one
            // upper step from the step off it.
            if (count == 3)
                CHECK(wrapped(room->from, request.lengths.back()) == Approx(wrapped(plain.links[2].at +
                    slide * request.lengths.back() / request.lengths[1] + span_of(request, 0, 1) / 2.,
                    request.lengths.back())));
            for (const double lands : {room->from, (room->from + room->to) / 2., room->to}) {
                request.lands = lands;
                Plan plan{plain};
                land(plan, request);
                REQUIRE(plan.lands);
                check_short_start(loops, request, lands, lands, plain, plan, false);
            }
            request.lands.reset();
        }
    }
}

// The places of a plan are those of the outer line. On a wall with fins it is far longer than the inner lines, and a
// start which the outer line puts in front of the end may lie behind it on the first loop: the lower half then lies
// where the path ends (audit 2026-12-29-061, FINDING-02). Here the start is put there directly.
TEST_CASE("Half height: a short start lays no second bead where the path ends over its lower half",
    "[Routes][HalfHeight][Join]")
{
    for (const std::size_t count : {3u, 4u}) {
        const std::vector<LoopLine> loops{circles(count)};
        Request request{request_of(loops)};
        const Plan plain{plan_of(request, half_height)};
        const std::optional<Landing> room{landing_of(plain, request)};
        REQUIRE(room.has_value());
        request.lands = room->from;
        Plan plan{plan_of(request, half_height)};
        REQUIRE(plan.lands);
        const double length{request.lengths.back()};
        // From the first link to the last one, onto the first loop again.
        const double shift{wrapped(plan.links.back().at - plan.links.front().at, length)};
        REQUIRE(shift > 4.);
        // The start as far before the first link: the path ends just behind its start, ends far behind it, and starts
        // beside its own first link.
        for (const double before : {length - shift + 1., length - shift / 2., length - 1.}) {
            INFO(count << " loops, start " << before << " mm before the first link, lap " << length);
            plan.start = plan.links.front().at - before;
            const std::optional<Built> built{build(loops, plan, request.shape, 0.)};
            const std::optional<Built> without{build(loops, plain, request.shape, 0.)};
            const std::optional<Built> built_bare{build(loops, plan, without_rule(request.shape), 0.)};
            const std::optional<Built> bare{build(loops, plain, without_rule(request.shape), 0.)};
            REQUIRE(built.has_value());
            REQUIRE(without.has_value());
            REQUIRE(built_bare.has_value());
            REQUIRE(bare.has_value());
            CHECK(plastic_apart(*built_bare, *bare, count) < 0.01);
            CHECK(volume_of(*built_bare, loops) == Approx(volume_of(*bare, loops)).epsilon(0.001));
            CHECK(volume_of(*built, loops) == Approx(volume_of(*without, loops)).epsilon(0.001));
        }
    }
}

namespace {

// The lines of a square of side 40 with a narrow hook on its upper side, innermost first: the hook holds the external
// and the outer internal line, not the innermost one, and it runs along the side it stands on.
std::vector<LoopLine> finned_lines()
{
    Polygon outline;
    for (const Vec2d &corner : {Vec2d{-20., -20.}, Vec2d{20., -20.}, Vec2d{20., 20.}, Vec2d{-9.1, 20.},
             Vec2d{-9.1, 22.2}, Vec2d{2., 22.2}, Vec2d{2., 24.}, Vec2d{-10.9, 24.}, Vec2d{-10.9, 20.},
             Vec2d{-20., 20.}})
        outline.points.emplace_back(Point::new_scale(corner.x(), corner.y()));
    std::vector<LoopLine> loops;
    for (int inwards = 2; inwards >= 0; --inwards) {
        const Polygons inset{offset(outline, -scaled<float>(Width / 2. + inwards * spacing()), ClipperLib::jtMiter)};
        REQUIRE(inset.size() == 1);
        std::vector<Vec2d> points;
        for (const Point &point : inset.front().points)
            points.push_back(unscaled(point));
        loops.push_back(loop_of(std::move(points),
            inwards == 0 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
    }
    return loops;
}

// mm of the loop which no bead of one half passes within three quarters of a line spacing: of the lower and of the
// upper half. A full bead is one of both.
std::pair<double, double> missed(const Built &built, const LoopLine &loop)
{
    Linesf lower, upper;
    for (const Segment &segment : segments_of(built)) {
        if (segment.length < 1e-6)
            continue;
        const bool full{segment.height > 0.75};
        if (full || segment.z_to < 1. - 1e-9)
            lower.emplace_back(segment.from, segment.to);
        if (full || segment.z_to > 1. - 1e-9)
            upper.emplace_back(segment.from, segment.to);
    }
    const AABBTreeLines::LinesDistancer<Linef> below{lower}, above{upper};
    std::pair<double, double> result{0., 0.};
    constexpr double Step{0.1};
    for (std::size_t i = 0; i + 1 < loop.points.size(); ++i) {
        const double length{(loop.points[i + 1] - loop.points[i]).norm()};
        for (double at = Step / 2.; at < length; at += Step) {
            const Vec2d point{loop.points[i] + (loop.points[i + 1] - loop.points[i]) * (at / length)};
            if (below.distance_from_lines<false>(point) > 0.75 * spacing())
                result.first += Step;
            if (above.distance_from_lines<false>(point) > 0.75 * spacing())
                result.second += Step;
        }
    }
    return result;
}

} // namespace

// A link followed along one of its loops can find its other end far from where the plan has it on the other loop:
// beside a hook only one of the two lines goes into. The other line's lap then stops where the link begins,
// and a stretch of it has one half bead only (audit 2026-12-29-061, FINDING-03).
TEST_CASE("Half height: both halves of a line cover the same places, also where its lines part",
    "[Routes][HalfHeight]")
{
    const std::vector<LoopLine> loops{finned_lines()};
    Request request{request_of(loops)};
    std::size_t built_paths{0};
    for (double seam = 0.; seam < loops.back().arc.back(); seam += 0.25) {
        const LinkLengths lengths{link_lengths(loops, loops.size(), seam, request.shape.link, request.shape.ramp)};
        if (lengths.fitting < loops.size())
            continue;
        request.lengths = lengths.lengths;
        const PlanResult planned{half_height(request)};
        REQUIRE(planned.plan.has_value());
        const std::optional<Built> built{
            build(loops, *planned.plan, request.shape, seam, nullptr, request.lengths)};
        if (!built)
            continue; // a link does not fit there: its step is moved
        ++built_paths;
        for (std::size_t loop = 0; loop + 1 < loops.size(); ++loop) {
            INFO("seam " << seam << ", loop " << loop);
            const auto [lower, upper]{missed(*built, loops[loop])};
            CHECK(lower < 1.);
            CHECK(upper < 1.);
        }
    }
    CHECK(built_paths > 200);
}

TEST_CASE("Half height: walls without a short form keep the plain start", "[Routes][HalfHeight][Join]")
{
    const std::vector<LoopLine> two{circles(2)};
    Request request{request_of(two)};
    const Plan plain{plan_of(request, half_height)};
    request.lands = 40.;
    CHECK_FALSE(landing_of(plain, request).has_value());
    const Plan plan{plan_of(request, half_height)};
    CHECK_FALSE(plan.lands);
    CHECK(plan.start == plain.start);

    const std::vector<LoopLine> three{circles(3)};
    Request thin{request_of(three)};
    thin.thin = ThinWall{};
    const Plan thin_plain{plan_of(thin, half_height)};
    thin.lands = 40.;
    CHECK_FALSE(plan_of(thin, half_height).lands);
    CHECK(plan_of(thin, half_height).start == thin_plain.start);

    Request crossed{request_of(three)};
    crossed.lands = 40.;
    CHECK_FALSE(plan_of(crossed).lands);
}




TEST_CASE("Half height: a short start builds wherever it lands on a wall with corners", "[Routes][HalfHeight][Join]")
{
    for (const std::size_t count : {3u, 4u})
        for (const bool rounded : {false, true}) {
            const std::vector<LoopLine> loops{rounded ? rounded_squares(count) : squares(count)};
            Request request{request_of(loops)};
            const Plan plain{plan_of(request, half_height)};
            const std::optional<Landing> room{landing_of(plain, request)};
            REQUIRE(room.has_value());
            const std::optional<Built> without{build(loops, plain, request.shape, 0.)};
            REQUIRE(without.has_value());
            const double volume{volume_of(*without, loops)};
            std::vector<double> failed;
            double most_apart{0.};
            for (double lands = room->from; lands <= room->to; lands += 0.37) {
                request.lands = lands;
                const Plan plan{plan_of(request, half_height)};
                const std::optional<Built> built{build(loops, plan, request.shape, 0.)};
                if (!built)
                    failed.push_back(lands);
                else
                    most_apart = std::max(most_apart, std::abs(volume_of(*built, loops) - volume) / volume);
            }
            INFO(count << " loops, rounded " << rounded << ", from " << room->from << " to " << room->to << ", first failed "
                       << (failed.empty() ? -1. : failed.front()));
            CHECK(failed.empty());
            CHECK(most_apart < 0.002);
        }
}

// ---- The crossing order of a thin wall of three lines (plan 2026-12-27-thin-wall-crossing-order) ----

namespace {

// The lines of a thin wall with these spacings, the outer one, the internal and the hole's, on a nozzle of this flat.
// The walls of the plan's bead models are given by their spacings.
CrossingWall crossing_wall(const double external, const double internal, const double hole,
    const double flat = NozzleFlatDiameter)
{
    return {LayerHeight * external, LayerHeight * internal, LayerHeight * hole, external, internal, hole,
        external + LayerHeight * (1. - PI / 4.), LayerHeight, flat};
}

// DESIGN-02: whether every place of a step off the hole's line which starts at x keeps the least flow.
bool keeps_the_flow(const CrossingWall &wall, const CrossingSpan &span, const Shape &shape, const double min_flow,
    const double x)
{
    const double length{shape.link + 1.23};
    for (double s = x; s <= x + length + 1e-9; s += 0.01) {
        const double fade{wall.hole_section / 2. * std::clamp(1. - (s - span.fade_lag - span.d1) / shape.ramp, 0., 1.)};
        if (fade + wall.internal_section / 2. * sigmoid((s - x) / length, shape.steepness) <
            min_flow * wall.hole_section)
            return false;
    }
    return true;
}

// A round thin wall whose hole's line is this long, counter-clockwise: hole's line, internal, outer line.
std::vector<LoopLine> thin_ring(const double hole_length)
{
    const double radius{hole_length / (2. * PI)};
    return {circle(radius, ExtrusionRole::ExternalPerimeter, false),
        circle(radius + spacing(), ExtrusionRole::Perimeter, false),
        circle(radius + 2. * spacing(), ExtrusionRole::ExternalPerimeter, false)};
}

} // namespace

TEST_CASE("Crossing order: where the parts of the joint lie on the reference walls", "[Routes][HalfHeight][CrossingOrder]")
{
    const Shape shape{shape_with(3.)};
    for (const auto &[internal, x1] : {std::pair{0.64, 25.6}, std::pair{0.42, 25.4}}) {
        INFO("internal " << internal);
        const CrossingWall wall{crossing_wall(0.42, internal, 0.42)};
        const std::optional<CrossingSpan> span{crossing_span(wall, shape, 0.15)};
        REQUIRE(span.has_value());
        CHECK(std::abs(span->x1 - x1) <= 0.1);
        CHECK(span->thread == Approx(0.155));
        CHECK(span->fade_lag == Approx(0.83 * wall.external_spacing));
        CHECK(span->xs >= span->fade_lag);
        CHECK(span->xs < span->d0);
        CHECK(span->d0 < span->d1);
        CHECK(span->d1 < span->h1);
        CHECK(span->x0 < span->h1 + 1.);
        CHECK(span->x1 == Approx(span->x0 + shape.link + 1.23));
        CHECK(keeps_the_flow(wall, *span, shape, 0.15 * (1. - 1e-3), span->x0));
        CHECK_FALSE(keeps_the_flow(wall, *span, shape, 0.15, span->x0 + 0.1));
    }
}

TEST_CASE("Crossing order: a larger least flow gives a shorter joint", "[Routes][HalfHeight][CrossingOrder]")
{
    const Shape shape{shape_with(3.)};
    double last{1e9};
    for (const auto &[flow, x1] : {std::pair{0.10, 26.2}, std::pair{0.15, 25.6}, std::pair{0.20, 25.0}, std::pair{0.25, 24.4}}) {
        INFO("least flow " << flow);
        const std::optional<CrossingSpan> span{crossing_span(crossing_wall(0.42, 0.64, 0.42), shape, flow)};
        REQUIRE(span.has_value());
        CHECK(std::abs(span->x1 - x1) <= 0.1);
        CHECK(span->x1 < last);
        last = span->x1;
    }
}

TEST_CASE("Crossing order: what a wall is refused for before it is laid", "[Routes][HalfHeight][CrossingOrder]")
{
    const Shape shape{shape_with(3.)};
    // Three lines 0.45 mm wide fit at 0.15 mm layers, with 0.01 mm to spare, and not at 0.2 mm.
    for (const auto &[layer, fits] : {std::pair{0.15, true}, std::pair{0.2, false}}) {
        INFO("layer " << layer);
        const double wide{0.45};
        const double apart{Flow::rounded_rectangle_extrusion_spacing(float(wide), float(layer))};
        CHECK(crossing_span({layer * apart, layer * apart, layer * apart, apart, apart, apart, wide, layer,
            NozzleFlatDiameter}, shape, 0.15).has_value() == fits);
    }

    // A flat of 1.6 mm may not go down beside the outer line of .42 lines.
    CHECK_FALSE(crossing_span(crossing_wall(0.42, 0.42, 0.42, 1.6), shape, 0.15).has_value());
    CHECK(crossing_span(crossing_wall(0.42, 0.42, 0.42), shape, 0.15).has_value());

    const std::optional<CrossingSpan> span{
        crossing_span(crossing_wall(spacing(), spacing(), spacing()), shape, 0.15)};
    REQUIRE(span.has_value());
    const auto planned = [&span](const std::vector<LoopLine> &loops, const double link = 5.) {
        Request request{thin_request_of(loops, HoleSeam::Alternate)};
        request.shape.link = link;
        return half_height_crossing(request, *span);
    };
    const CrossingPlan short_hole{planned(thin_ring(30.))};
    CHECK_FALSE(short_hole.plan.has_value());
    CHECK(short_hole.unfit == CrossingUnfit::ShortHole);
    const CrossingPlan long_enough{planned(thin_ring(40.))};
    CHECK(long_enough.plan.has_value());
    CHECK_FALSE(long_enough.unfit.has_value());
    CHECK(planned(thin_circles(4)).unfit == CrossingUnfit::NotOneInternal);
    CHECK(planned(thin_ring(60.), 2.5).unfit == CrossingUnfit::ShortLink);
}

TEST_CASE("Crossing order: the internal, the outer line, the hole's line and the internal again",
    "[Routes][HalfHeight][CrossingOrder]")
{
    const std::vector<LoopLine> loops{thin_circles(3)};
    const Request request{thin_request_of(loops, HoleSeam::Alternate)};
    const std::optional<CrossingSpan> span{
        crossing_span(crossing_wall(spacing(), spacing(), spacing()), request.shape, 0.15)};
    REQUIRE(span.has_value());
    const CrossingPlan result{half_height_crossing(request, *span)};
    REQUIRE(result.plan.has_value());
    const Plan &plan{*result.plan};
    REQUIRE(plan.crossing.has_value());
    CHECK(plan.first_loop == 1);
    CHECK(plan.first_level == Level::Lower);
    CHECK(plan.end_ramps);
    REQUIRE(plan.links.size() == 3);
    const auto is_link = [&plan](const std::size_t i, const std::size_t from, const std::size_t to, const Level after) {
        return plan.links[i].from == from && plan.links[i].to == to && plan.links[i].level_after == after;
    };
    CHECK(is_link(0, 1, 2, Level::Full));
    CHECK(is_link(1, 2, 0, Level::Full));
    CHECK(is_link(2, 0, 1, Level::Upper));
    // Up to the outer line's second passage the plan is that of the order with the hole last.
    const PlanResult today{half_height(request)};
    REQUIRE(today.plan.has_value());
    CHECK(plan.start == today.plan->start);
    CHECK(plan.links.front().at == today.plan->links.front().at);

    std::string why;
    const bool valid{is_valid(plan, request, &why)};
    INFO(why);
    CHECK(valid);
    Plan missing{plan};
    missing.links[1].to = 1;
    missing.links[1].level_after = Level::Upper;
    missing.links.pop_back();
    CHECK_FALSE(is_valid(missing, request));
    Plan twice{plan};
    twice.links.back().at += request.lengths.back();
    twice.end += request.lengths.back();
    CHECK_FALSE(is_valid(twice, request));

    // The link from the outer line to the hole's passes over the internal: at it all three loops and both pairs.
    CHECK(most_joined_loops(plan, request) == 3);
    CHECK(most_joined_pairs(plan, request) == 2);
}

// ---- What the shape of a wall refuses the crossing order for (DESIGN-05) ----

namespace {

// A square of this half side with corners of this radius (0: sharp), counter-clockwise from the middle of its lower
// side, with a vertex at each of `at` along that side.
std::vector<Vec2d> rounded_square(const double half, const double radius, const std::vector<double> &at = {})
{
    std::vector<Vec2d> points{{0., -half}};
    for (const double x : at)
        if (x > 0. && x < half - radius)
            points.emplace_back(x, -half);
    const std::array<Vec2d, 4> centres{Vec2d{half - radius, -half + radius}, Vec2d{half - radius, half - radius},
        Vec2d{-half + radius, half - radius}, Vec2d{-half + radius, -half + radius}};
    const int count{std::max(1, int(std::ceil(radius * PI / 2. / 0.25)))};
    for (std::size_t corner = 0; corner < 4; ++corner)
        if (radius > 0.)
            for (int i = 0; i <= count; ++i) {
                const double angle{PI / 2. * (double(corner) - 1. + double(i) / count)};
                points.push_back(centres[corner] + radius * Vec2d{std::cos(angle), std::sin(angle)});
            }
        else
            points.push_back(centres[corner]);
    for (const double x : at)
        if (x < 0. && x > -half + radius)
            points.emplace_back(x, -half);
    points.push_back(points.front());
    return points;
}

// A thin wall round a square hole whose edge has corners of this radius, its outer line's side this long: the hole's
// line, the internal and the outer line, spacing() apart.
std::vector<LoopLine> thin_square(const double side, const double edge_radius = 0.)
{
    std::vector<LoopLine> loops;
    for (std::size_t line = 0; line < 3; ++line) {
        const double radius{edge_radius > 0. ? edge_radius + (double(line) + 0.5) * spacing() : 0.};
        const std::vector<Vec2d> points{rounded_square(side / 2. - double(2 - line) * spacing(), radius)};
        loops.push_back(make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1,
            attributes(line == 1 ? ExtrusionRole::Perimeter : ExtrusionRole::ExternalPerimeter))));
    }
    return loops;
}

// Why the wall with the seam `x` mm from the middle of its lower side does not take the crossing order.
struct Judged
{
    std::optional<CrossingUnfit> unfit;
    std::optional<Built> built;
};

Judged judged(const std::vector<LoopLine> &loops, const double x, const bool hangs = false)
{
    Request request{thin_request_of(loops, HoleSeam::Alternate)};
    const std::optional<CrossingSpan> span{crossing_span(crossing_wall(spacing(), spacing(), spacing()), request.shape, 0.15)};
    REQUIRE(span.has_value());
    const CrossingPlan planned{half_height_crossing(request, *span)};
    if (!planned.plan)
        return {planned.unfit, std::nullopt};
    const double seam{x >= 0. ? x : loops.back().arc.back() + x};
    if (const std::optional<CrossingUnfit> unfit{crossing_unfit(loops, *span, request.shape, seam, hangs)})
        return {unfit, std::nullopt};
    std::optional<Built> built{build(loops, *planned.plan, request.shape, seam)};
    REQUIRE(built.has_value());
    return {crossing_unfit(loops, *span, request.shape, seam, hangs, &*built), std::move(built)};
}

} // namespace

// A round thin wall of 10 mm radius whose outer line is a polygon of this many sides, its corners on the circle where
// that line belongs: in their middles the sides come nearer the hole's line, as a slicer's polylines do.
std::vector<LoopLine> ring_with_sides_outside(const int sides)
{
    std::vector<LoopLine> loops{thin_ring(2. * PI * 10.)};
    const double radius{10. + 2. * spacing()};
    std::vector<Vec2d> points;
    for (int i = 0; i <= sides; ++i) {
        const double angle{2. * PI * (i % sides) / sides};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    loops.back() = make_loop_line(points, std::vector<ExtrusionAttributes>(std::size_t(sides),
        attributes(ExtrusionRole::ExternalPerimeter)));
    return loops;
}

// How near the outer line a lowered move of the path comes after its full part, and how far inside the hole's circle.
std::pair<double, double> lowered_behind(const std::vector<LoopLine> &loops, const Built &built)
{
    const std::vector<Vec2d> &outer{loops.back().points};
    double nearest{1e9}, inside{0.};
    bool full{false};
    for (const Sample &sample : built.samples) {
        if (sample.z > 1. - 1e-9) {
            full = true;
        } else if (full) {
            for (std::size_t i = 1; i < outer.size(); ++i) {
                const Vec2d along{outer[i] - outer[i - 1]};
                const double u{std::clamp((sample.point - outer[i - 1]).dot(along) / along.squaredNorm(), 0., 1.)};
                nearest = std::min(nearest, (sample.point - outer[i - 1] - u * along).norm());
            }
            inside = std::max(inside, 10. - sample.point.norm());
        }
    }
    return {nearest, inside};
}

TEST_CASE("Crossing order: lowered moves keep their clearance to an outer line of long sides",
    "[Routes][HalfHeight][CrossingOrder]")
{
    const double wanted{clearance(NozzleFlatDiameter, Width) - CrossingClearanceTolerance};
    // 50 sides: their middles lie 0.021 mm inside the circle, 0.006 mm nearer than the clearance allows. The path
    // goes that much further into the wall there.
    const std::vector<LoopLine> loops{ring_with_sides_outside(50)};
    const Judged fits{judged(loops, 0.)};
    CHECK_FALSE(fits.unfit.has_value());
    REQUIRE(fits.built.has_value());
    const auto [nearest, inside]{lowered_behind(loops, *fits.built)};
    CHECK(nearest >= wanted);
    CHECK(inside > 0.001);
    CHECK(inside <= CrossingNudge + 1e-6);
    // 28 sides: 0.068 mm, which is more than a path goes out of its way.
    CHECK(judged(ring_with_sides_outside(28), 0.).unfit == CrossingUnfit::TooLow);
}

TEST_CASE("Crossing order: corners, short holes and lines apart keep the hole last", "[Routes][HalfHeight][CrossingOrder]")
{
    // A square of 60 mm: a seam 6 mm behind a corner leaves all the room, one 15 mm before a corner does not.
    CHECK_FALSE(judged(thin_square(60.), -30. + 6.).unfit.has_value());
    CHECK(judged(thin_square(60.), 30. - 15.).unfit == CrossingUnfit::Corner);
    CHECK(judged(thin_square(20.), 0.).unfit == CrossingUnfit::Corner);
    // Rounded corners of the hole's edge: a sharp one of 1 mm, a bend of 8 mm.
    CHECK(judged(thin_square(60., 1.), 10.).unfit == CrossingUnfit::Corner);
    const Judged bend{judged(thin_square(60., 8.), 10.)};
    CHECK_FALSE(bend.unfit.has_value());
    REQUIRE(bend.built.has_value());
    // No partner jumps back: along the internal the path only goes on.
    {
        const std::vector<LoopLine> loops{thin_square(60., 8.)};
        const std::vector<Vec2d> &internal{loops[1].points};
        const double lap{loops[1].arc.back()};
        const auto arc_of = [&](const Vec2d &point) {
            double nearest{1e18}, arc{0.};
            for (std::size_t i = 1; i < internal.size(); ++i) {
                const Vec2d along{internal[i] - internal[i - 1]};
                const double u{std::clamp((point - internal[i - 1]).dot(along) / along.squaredNorm(), 0., 1.)};
                if (const double distance{(point - internal[i - 1] - u * along).norm()}; distance < nearest) {
                    nearest = distance;
                    arc = loops[1].arc[i - 1] + u * along.norm();
                }
            }
            return arc;
        };
        double worst{0.};
        for (std::size_t i = 1; i < bend.built->samples.size(); ++i) {
            double step{arc_of(bend.built->samples[i].point) - arc_of(bend.built->samples[i - 1].point)};
            step -= lap * std::round(step / lap);
            worst = std::min(worst, step);
        }
        CHECK(worst > -0.01);
    }

    // A hole of 4 mm radius is too short.
    CHECK(judged(thin_ring(2. * PI * (4. + spacing() / 2.)), 0.).unfit == CrossingUnfit::ShortHole);

    // A hole's line 1 mm further from the internal than lines lie.
    std::vector<LoopLine> apart{thin_square(60.)};
    const std::vector<Vec2d> moved{rounded_square(30. - 2. * spacing() - 1., 0.)};
    apart.front() = make_loop_line(moved, std::vector<ExtrusionAttributes>(moved.size() - 1,
        attributes(ExtrusionRole::ExternalPerimeter)));
    CHECK(judged(apart, -20.).unfit == CrossingUnfit::NoPath);

    // A part of the outer line twice as wide, where the first piece goes down beside it.
    std::vector<LoopLine> wide{thin_square(60.)};
    const std::vector<Vec2d> outer{rounded_square(30., 0., {-12., 0.})};
    std::vector<ExtrusionAttributes> along(outer.size() - 1, attributes(ExtrusionRole::ExternalPerimeter));
    for (std::size_t i = 1; i < outer.size(); ++i)
        if (std::abs(outer[i].y() + 30.) < 1e-9 && std::abs(outer[i - 1].y() + 30.) < 1e-9) {
            const double middle{(outer[i].x() + outer[i - 1].x()) / 2.};
            if (middle > -12. && middle < 0.)
                along[i - 1] = {ExtrusionRole::ExternalPerimeter,
                    ExtrusionFlow{float(LayerHeight) * 0.867f, 0.9f, float(LayerHeight)}};
        }
    wide.back() = make_loop_line(outer, along);
    CHECK(judged(wide, -20.).unfit == CrossingUnfit::TooLow);

    // The caller says the hole's line or the internal hangs out.
    CHECK(judged(thin_square(60.), -20., true).unfit == CrossingUnfit::HangsOut);
}

TEST_CASE("Crossing order: the values of its joint change it", "[Routes][HalfHeight][CrossingOrder][Tuning]")
{
    const std::vector<LoopLine> loops{thin_square(60.)};
    const double seam{loops.back().arc.back() - 20.};
    // The joint with these values; the path keeps clear of what is finished.
    const auto laid = [&](const Tuning &tuning) {
        Request request{thin_request_of(loops, HoleSeam::Alternate)};
        request.shape.tuning = tuning;
        const std::optional<CrossingSpan> span{
            crossing_span(crossing_wall(spacing(), spacing(), spacing()), request.shape, 0.15)};
        REQUIRE(span.has_value());
        const CrossingPlan planned{half_height_crossing(request, *span)};
        REQUIRE(planned.plan.has_value());
        std::optional<Built> built{build(loops, *planned.plan, request.shape, seam)};
        REQUIRE(built.has_value());
        CHECK_FALSE(crossing_unfit(loops, *span, request.shape, seam, false, &*built).has_value());
        return std::pair{*span, std::move(*built)};
    };
    const auto differ = [](const Built &a, const Built &b) {
        if (a.samples.size() != b.samples.size())
            return true;
        for (std::size_t i = 0; i < a.samples.size(); ++i)
            if (a.samples[i].point != b.samples[i].point || a.samples[i].section != b.samples[i].section ||
                a.samples[i].z != b.samples[i].z)
                return true;
        return false;
    };

    const auto usual{laid(Tuning{})};
    struct Value
    {
        const char *name;
        double Tuning::*value;
        double low, high; // the ends of its range
    };
    for (const Value &value : {Value{"crossing_extra", &Tuning::crossing_extra, 0., 0.2},
             Value{"crossing_fade_lag", &Tuning::crossing_fade_lag, 0., 2.},
             Value{"crossing_back_lag", &Tuning::crossing_back_lag, 0., 2.},
             Value{"crossing_descent", &Tuning::crossing_descent, CrossingDescent, 20.}}) {
        for (const double at : {value.low, value.high}) {
            INFO(value.name << " " << at);
            Tuning tuning;
            tuning.*value.value = at;
            CHECK(differ(laid(tuning).second, usual.second) == (at != Tuning{}.*value.value));
        }
    }

    // The descent is as long as asked, at 0.15 mm layers and a flat of 1 mm, and needs a longer wall.
    Tuning longer;
    longer.crossing_descent = 20.;
    const auto with{laid(longer)};
    CHECK(usual.first.d1 - usual.first.d0 == Approx(CrossingDescent));
    CHECK(with.first.d1 - with.first.d0 == Approx(20.));
    const auto planned = [](const double descent) {
        const std::vector<LoopLine> ring{thin_ring(40.)};
        Request request{thin_request_of(ring, HoleSeam::Alternate)};
        request.shape.tuning.crossing_descent = descent;
        const std::optional<CrossingSpan> span{
            crossing_span(crossing_wall(spacing(), spacing(), spacing()), request.shape, 0.15)};
        REQUIRE(span.has_value());
        return half_height_crossing(request, *span);
    };
    CHECK(planned(CrossingDescent).plan.has_value());
    CHECK(planned(20.).unfit == CrossingUnfit::ShortHole);
}

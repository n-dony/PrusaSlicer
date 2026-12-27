// Continuous routes: the plastic at the joints of Half height, line by line, in two bead models (audit
// 2026-12-27-044). The total of a wall is right whether the plastic is in its place or not, so only the fill of each
// line says anything.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/libslic3r.h"
#include "route_bead.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using namespace RouteTest;
using Catch::Approx;

namespace {

constexpr double LayerHeight{0.15};
// The wall is a square whose external centre line has this half side: its lower side, in whose middle the seam lies,
// is straight for 30 mm either way.
constexpr double HalfSide{30.};

struct WallOf
{
    const char *name;
    std::vector<double> spacings; // of the lines, from the outer one inwards
    bool thin;                    // the innermost line is the external of a hole
};
const WallOf Pot{"pot", {0.42, 0.64, 0.42}, true}; // the owner's pot: outer line, internal, hole
const WallOf Thick2{"thick 2", {0.42, 0.42}, false};
const WallOf Thick3{"thick 3", {0.42, 0.42, 0.42}, false};
const WallOf Thick5{"thick 5", {0.42, 0.42, 0.42, 0.42, 0.42}, false};
const WallOf Thin4{"thin 4", {0.42, 0.42, 0.42, 0.42}, true};

struct Joint
{
    double link{5.}, ramp{3.}, steepness{12.};
};

struct Sliced
{
    std::vector<LoopLine> loops; // innermost first
    BeadWall wall;               // the lines from the outer face inwards
    Plan plan;
    Built built;
};

// The Half height route of the wall, or nothing if it cannot be planned or built.
std::optional<Sliced> slice(const WallOf &wall_of, const Joint &joint)
{
    BeadWall wall{{}, LayerHeight, 0., 0.};
    std::vector<LoopLine> loops(wall_of.spacings.size());
    double inset{0.};
    for (std::size_t i = 0; i < wall_of.spacings.size(); ++i) {
        const double spacing{wall_of.spacings[i]};
        inset += i == 0 ? 0. : (wall_of.spacings[i - 1] + spacing) / 2.;
        const double half{HalfSide - inset};
        const ExtrusionAttributes attributes{i == 0 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{LayerHeight * spacing, float(spacing + LayerHeight * (1. - PI / 4.)), float(LayerHeight)}};
        // Counter-clockwise from the middle of the lower side.
        const std::vector<Vec2d> square{
            {0., -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}, {0., -half}};
        loops[wall_of.spacings.size() - 1 - i] =
            make_loop_line(square, std::vector<ExtrusionAttributes>(square.size() - 1, attributes));
        wall.lines.push_back({-HalfSide + inset, spacing});
    }
    // All of the joint and 3.5 mm of wall beside it, and 9 mm each side of the seam at least.
    wall.from = std::min(-9., -(joint.link + 3.5));
    wall.to = std::max(9., joint.ramp + joint.link + 3.5);

    Request request{{}, 0., {joint.link, 0.75, joint.ramp, 0., joint.steepness}};
    for (const LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    request.offset = request.lengths.back() / 2.;
    if (wall_of.thin)
        request.thin = ThinWall{};
    const PlanResult planned{half_height(request)};
    if (!planned.plan)
        return std::nullopt;
    std::optional<Built> built{build(loops, *planned.plan, request.shape, 0.)};
    if (!built)
        return std::nullopt;
    return Sliced{std::move(loops), std::move(wall), *planned.plan, std::move(*built)};
}

struct Readings
{
    BeadReading plan, older;
};

std::optional<Readings> read(const WallOf &wall_of, const Joint &joint)
{
    const std::optional<Sliced> sliced{slice(wall_of, joint)};
    if (!sliced)
        return std::nullopt;
    const std::vector<Sample> &samples{sliced->built.samples};
    std::vector<BeadMove> moves;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &from{samples[i - 1]}, &to{samples[i]};
        moves.push_back({from.point.x(), from.point.y(), from.z * LayerHeight, to.point.x(), to.point.y(),
            to.z * LayerHeight, to.section});
    }
    return Readings{plan_model(moves, sliced->wall), older_model(moves, sliced->wall)};
}

struct Case
{
    WallOf wall;
    Joint joint;
};

std::vector<std::optional<Readings>> read_all(const std::vector<Case> &cases)
{
    std::vector<std::optional<Readings>> readings(cases.size());
    tbb::parallel_for(std::size_t(0), cases.size(),
        [&](const std::size_t i) { readings[i] = read(cases[i].wall, cases[i].joint); });
    return readings;
}

std::string name_of(const Case &tested)
{
    char name[128];
    std::snprintf(name, sizeof(name), "%s, link %g, ramp %g, steepness %g", tested.wall.name, tested.joint.link,
        tested.joint.ramp, tested.joint.steepness);
    return name;
}

// What the rule leaves below 99 % (in brackets: without it). Both halves of a line unless said.
double least(const Case &tested, const std::size_t line, const bool upper)
{
    const std::string wall{tested.wall.name};
    // The inner line of a wall of two, upper half: 97.6 to 98.2 % (93.6 to 95.0).
    if (wall == Thick2.name && line == 1 && upper)
        return 0.975;
    // The innermost line of a wall of five with a short or a steep link: 98.2 % (96.3).
    if (wall == Thick5.name && line == 4 && (tested.joint.link == 3. || tested.joint.steepness == 20.))
        return 0.981;
    // The outer line just behind a ramp of 1 mm: 98.9 % (91.7).
    if (line == 0 && tested.joint.ramp == 1.)
        return 0.988;
    return 0.99;
}

} // namespace

TEST_CASE("Joint flow: every line of a straight wall is filled at the joints", "[Routes][JointFlow]")
{
    std::vector<Case> cases;
    for (const WallOf &wall : {Pot, Thick2, Thick3, Thick5, Thin4})
        for (const Joint &joint : {Joint{}, Joint{3.}, Joint{8.}, Joint{5., 1.}, Joint{5., 5.}, Joint{5., 3., 6.},
                 Joint{5., 3., 20.}})
            cases.push_back({wall, joint});
    const std::vector<std::optional<Readings>> readings{read_all(cases)};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        INFO(name_of(cases[i]));
        REQUIRE(readings[i].has_value());
        for (const bool plan : {true, false}) {
            INFO((plan ? "plan model" : "older model"));
            const BeadReading &reading{plan ? readings[i]->plan : readings[i]->older};
            REQUIRE(reading.fill.size() == cases[i].wall.spacings.size());
            for (std::size_t line = 0; line < reading.fill.size(); ++line) {
                INFO("line " << line << " from the outer one");
                CHECK(reading.fill[line].lower >= least(cases[i], line, false));
                CHECK(reading.fill[line].upper >= least(cases[i], line, true));
            }
        }
    }
}

TEST_CASE("Joint flow: the faces of the pot wall stay even", "[Routes][JointFlow]")
{
    const std::optional<Readings> readings{read(Pot, Joint{})};
    REQUIRE(readings.has_value());
    for (const bool plan : {true, false}) {
        INFO((plan ? "plan model" : "older model"));
        const BeadReading &reading{plan ? readings->plan : readings->older};
        for (const BeadReading::Face &face : {reading.low, reading.high}) {
            CHECK(face.bump <= 0.06);
            CHECK(face.dent <= 0.01);
        }
    }
}

TEST_CASE("Joint flow: with links below 3 mm every line and face is as before the rule", "[Routes][JointFlow]")
{
    // Read from the path of d100534fbb, before the rule, by the same models: per line from the outer one the fill of
    // the lower and the upper half, then bump and dent of the outer face and of the inner one.
    struct Before
    {
        Case tested;
        std::vector<double> plan, older;
    };
    const std::vector<Before> before{
        {{Pot, {1}},
            {0.9717, 0.9715, 0.9893, 0.8726, 0.9998, 0.9998, 0.0800, 0.0075, 0.2200, 0.0002},
            {0.9989, 0.9899, 0.9951, 0.9750, 1.0000, 1.0000, 0.2142, 0.0075, 0.3133, -0.0000}},
        {{Pot, {2}},
            {0.9677, 0.9662, 0.9818, 0.8690, 0.9998, 0.9998, 0.0585, 0.0075, 0.1450, 0.0002},
            {1.0000, 0.9899, 0.9992, 0.9874, 1.0000, 1.0000, 0.0600, 0.0075, 0.1425, -0.0000}},
        {{Pot, {2.9}},
            {0.9680, 0.9668, 0.9785, 0.8884, 0.9999, 0.9999, 0.0450, 0.0075, 0.1064, 0.0001},
            {0.9995, 0.9899, 0.9979, 0.9927, 1.0000, 1.0000, 0.0358, 0.0075, 0.0992, -0.0000}},
        {{Thick2, {1}},
            {0.9713, 0.9703, 0.9881, 0.8775, 0.0550, 0.0076, 0.0825, 0.0215},
            {0.9990, 0.9899, 0.9908, 0.9804, 0.0825, 0.0075, 0.0667, 0.0083}},
        {{Thick2, {2}},
            {0.9672, 0.9661, 0.9733, 0.9068, 0.0375, 0.0075, 0.0465, 0.0155},
            {1.0000, 0.9899, 0.9974, 0.9863, 0.0300, 0.0075, 0.0267, 0.0033}},
        {{Thick2, {2.9}},
            {0.9676, 0.9666, 0.9703, 0.9339, 0.0275, 0.0076, 0.0300, 0.0100},
            {0.9972, 0.9899, 0.9975, 0.9907, 0.0217, 0.0075, 0.0192, 0.0033}},
        {{Thick5, {1}},
            {0.9724, 0.9713, 1.0000, 0.9086, 1.0000, 0.9997, 1.0000, 0.9994, 0.9703, 0.9703, 0.0804, 0.0076, 0.1600,
             0.0125},
            {1.0000, 0.9899, 1.0000, 0.9769, 1.0000, 1.0000, 1.0000, 1.0000, 0.9941, 0.9885, 0.2325, 0.0075, 0.2383,
             0.0083}},
        {{Thick5, {2}},
            {0.9672, 0.9661, 1.0000, 0.9153, 1.0000, 0.9994, 1.0000, 0.9993, 0.9648, 0.9632, 0.0550, 0.0075, 0.1016,
             0.0150},
            {1.0000, 0.9899, 1.0000, 0.9872, 1.0000, 1.0000, 1.0000, 1.0000, 0.9996, 0.9972, 0.1217, 0.0075, 0.1175,
             0.0025}},
        {{Thick5, {2.9}},
            {0.9689, 0.9680, 1.0000, 0.9404, 0.9981, 0.9967, 0.9998, 0.9982, 0.9684, 0.9630, 0.0400, 0.0076, 0.0725,
             0.0150},
            {1.0000, 0.9899, 1.0000, 0.9931, 1.0000, 1.0000, 1.0000, 1.0000, 0.9977, 0.9957, 0.0567, 0.0075, 0.0792,
             0.0025}},
        {{Thin4, {1}},
            {0.9713, 0.9703, 1.0000, 0.9085, 0.9933, 0.9933, 0.9913, 0.9912, 0.0672, 0.0076, 0.1892, 0.0026},
            {0.9998, 0.9899, 1.0000, 0.9769, 0.9935, 0.9874, 1.0000, 1.0000, 0.2192, 0.0075, 0.2550, 0.0000}},
        {{Thin4, {2}},
            {0.9672, 0.9661, 1.0000, 0.9153, 0.9806, 0.9805, 0.9816, 0.9800, 0.0459, 0.0075, 0.1222, 0.0075},
            {1.0000, 0.9899, 1.0000, 0.9872, 0.9989, 0.9967, 1.0000, 1.0000, 0.0592, 0.0075, 0.1100, 0.0000}},
        {{Thin4, {2.9}},
            {0.9689, 0.9680, 1.0000, 0.9404, 0.9768, 0.9768, 0.9837, 0.9807, 0.0350, 0.0076, 0.0885, 0.0050},
            {0.9993, 0.9899, 1.0000, 0.9931, 0.9965, 0.9936, 1.0000, 1.0000, 0.0342, 0.0075, 0.0733, 0.0000}},
        {{Pot, {2., 1.}},
            {0.9205, 0.9199, 0.9844, 0.8679, 0.9998, 0.9998, 0.0585, 0.0211, 0.1445, 0.0002},
            {1.0000, 0.9704, 0.9992, 0.9874, 1.0000, 1.0000, 0.0600, 0.0233, 0.1425, -0.0000}},
    };
    std::vector<Case> cases;
    for (const Before &row : before)
        cases.push_back(row.tested);
    REQUIRE(!cases.empty());
    const std::vector<std::optional<Readings>> readings{read_all(cases)};
    for (std::size_t i = 0; i < before.size(); ++i) {
        INFO(name_of(cases[i]));
        REQUIRE(readings[i].has_value());
        for (const bool plan : {true, false}) {
            INFO((plan ? "plan model" : "older model"));
            const BeadReading &reading{plan ? readings[i]->plan : readings[i]->older};
            const std::vector<double> &was{plan ? before[i].plan : before[i].older};
            const std::size_t lines{reading.fill.size()};
            REQUIRE(was.size() == 2 * lines + 4);
            for (std::size_t line = 0; line < lines; ++line) {
                INFO("line " << line << " from the outer one");
                CHECK(reading.fill[line].lower >= was[2 * line] - 0.001);
                CHECK(reading.fill[line].upper >= was[2 * line + 1] - 0.001);
            }
            CHECK(reading.low.bump <= was[2 * lines] + 0.001);
            CHECK(reading.low.dent <= was[2 * lines + 1] + 0.001);
            CHECK(reading.high.bump <= was[2 * lines + 2] + 0.001);
            CHECK(reading.high.dent <= was[2 * lines + 3] + 0.001);
        }
    }
}

TEST_CASE("Joint flow: a link goes across later than its plastic, and its tightest bend says so",
    "[Routes][JointFlow]")
{
    // A wall of three lines has a link between its two internals in each half.
    for (const double link : {2., 3., 5.}) {
        INFO("link " << link);
        const Joint joint{link};
        const std::optional<Sliced> sliced{slice(Thick3, joint)};
        REQUIRE(sliced.has_value());
        constexpr double Spacing{0.42};
        // Half a spacing of wall behind its plastic at the middle, if the link is 3 mm or longer.
        const double lag{link < 3. ? 0. : std::min(0.2, 0.5 * Spacing / link)};
        const auto across = [&](const double u) {
            return sigmoid(u - 4. * lag * u * (1. - u), joint.steepness);
        };
        std::size_t measured{0};
        for (const Link &planned : sliced->plan.links) {
            if (planned.kind != LinkKind::Plain)
                continue;
            const LoopLine &from{sliced->loops[planned.from]}, &to{sliced->loops[planned.to]};
            const double length{sliced->loops.back().arc.back()};
            const double span{on_external(link, length, from.arc.back(), to.arc.back())};
            const double low{from.points.front().y()}, high{to.points.front().y()};
            for (const Sample &sample : sliced->built.samples) {
                if (!sample.between || *sample.between != std::pair{planned.from, planned.to} ||
                    std::abs(sample.t - planned.at) > span / 2. + 1e-6)
                    continue;
                const double u{(sample.t - planned.at) / span + 0.5};
                CHECK(sample.point.y() == Approx(low + (high - low) * across(u)).margin(1e-5));
                ++measured;
            }
        }
        CHECK(measured > 15);

        // The smallest radius of the curve y = spacing * across(x / link).
        double tightest{std::numeric_limits<double>::infinity()};
        constexpr double Step{1e-4}; // of u
        for (double u = Step; u < 1. - Step; u += Step) {
            const double slope{Spacing * (across(u + Step) - across(u - Step)) / (2. * Step * link)};
            const double bend{Spacing * (across(u + Step) - 2. * across(u) + across(u - Step)) /
                (Step * link * Step * link)};
            tightest = std::min(tightest, std::pow(1. + slope * slope, 1.5) / std::abs(bend));
        }
        CHECK(sliced->built.tightest_bend == Approx(tightest).epsilon(0.005));
    }
}

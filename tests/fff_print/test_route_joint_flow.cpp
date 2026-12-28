// Continuous routes: the plastic at the joints of Half height and at One crossing's parallel links, line by line,
// in two bead models (audits 2026-12-27-044 and -047). The total of a wall is right whether the plastic is in its
// place or not, so only the fill of each line says anything.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/RouteWarnings.hpp"
#include "libslic3r/libslic3r.h"
#include "route_bead.hpp"
#include "route_crossings.hpp"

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
// Thin walls of three lines, on which the end of the hole's line leaves the least behind (audit 2026-12-27-051).
const WallOf Thin3{"thin 3", {0.42, 0.42, 0.42}, true};
const WallOf ThinMid{"thin .42/.45/.42", {0.42, 0.45, 0.42}, true};
const WallOf ThinBroad{"thin 3x.64", {0.64, 0.64, 0.64}, true};
// Wider lines inside the outer one.
const WallOf Wide45{"2 .42/.45", {0.42, 0.45}, false};
const WallOf Wide64{"2 .42/.64", {0.42, 0.64}, false};
const WallOf Wide3{"3 .42/.64", {0.42, 0.64, 0.64}, false};
const WallOf Broad2{"2x.64", {0.64, 0.64}, false};

enum class Mode { HalfHeight, HalfLoops, OneCrossing };

struct Joint
{
    double link{5.}, ramp{3.}, steepness{12.};
    Mode mode{Mode::HalfHeight};
    bool flow{true}; // with the rule
};

struct Sliced
{
    std::vector<LoopLine> loops; // innermost first
    BeadWall wall;               // the lines from the outer face inwards
    Plan plan;
    Built built;
};

// Where the path of a short start begins: mm along the lower side from the seam, or an end of where it may.
enum class Lands { Before, First, Last };

// The wall of a square: its loops, innermost first, and its lines for the bead models.
std::pair<std::vector<LoopLine>, BeadWall> square_wall(const WallOf &wall_of, const double layer = LayerHeight)
{
    BeadWall wall{{}, layer, 0., 0.};
    std::vector<LoopLine> loops(wall_of.spacings.size());
    double inset{0.};
    for (std::size_t i = 0; i < wall_of.spacings.size(); ++i) {
        const double spacing{wall_of.spacings[i]};
        inset += i == 0 ? 0. : (wall_of.spacings[i - 1] + spacing) / 2.;
        const double half{HalfSide - inset};
        // The outer face, and in a thin wall the face of the hole.
        const bool face{i == 0 || (wall_of.thin && i + 1 == wall_of.spacings.size())};
        const ExtrusionAttributes attributes{face ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{layer * spacing, float(spacing + layer * (1. - PI / 4.)), float(layer)}};
        // Counter-clockwise from the middle of the lower side.
        const std::vector<Vec2d> square{
            {0., -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}, {0., -half}};
        loops[wall_of.spacings.size() - 1 - i] =
            make_loop_line(square, std::vector<ExtrusionAttributes>(square.size() - 1, attributes));
        wall.lines.push_back({-HalfSide + inset, spacing});
    }
    return {std::move(loops), std::move(wall)};
}

// The moves of a path for the bead models.
std::vector<BeadMove> moves_of(const std::vector<Sample> &samples, const double layer = LayerHeight)
{
    std::vector<BeadMove> moves;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &from{samples[i - 1]}, &to{samples[i]};
        moves.push_back({from.point.x(), from.point.y(), from.z * layer, to.point.x(), to.point.y(),
            to.z * layer, to.section});
    }
    return moves;
}

// The route of the wall, or nothing if it cannot be planned or built.
std::optional<Sliced> slice(const WallOf &wall_of, const Joint &joint, const std::optional<Lands> lands = {},
    const std::optional<std::pair<double, double>> read_over = {})
{
    auto [loops, wall]{square_wall(wall_of)};
    Request request{{}, 0., {joint.link, 0.75, joint.ramp, 0., joint.steepness, joint.flow}};
    for (const LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    if (joint.mode == Mode::OneCrossing) {
        // The parallel links 15 mm from the seam, clear of the links onto and off the external; only they are read.
        request.offset = 15.;
        wall.from = request.offset - joint.link / 2. - 2.;
        wall.to = request.offset + joint.link / 2. + 2.;
    } else {
        // The parallel links, and the crossings, opposite the seam. All of the joint and 3.5 mm of wall beside it is
        // read, and 9 mm each side of the seam at least.
        request.offset = request.lengths.back() / 2.;
        wall.from = std::min(-9., -(joint.link + 3.5));
        wall.to = std::max(9., joint.ramp + joint.link + 3.5);
    }
    if (wall_of.thin)
        request.thin = ThinWall{};
    PlanResult planned{joint.mode == Mode::OneCrossing ? one_crossing(request) :
            joint.mode == Mode::HalfLoops                    ? half_height_half_loops(request) :
                                                               half_height(request)};
    if (!planned.plan)
        return std::nullopt;
    if (lands) {
        const std::optional<Landing> room{landing_of(*planned.plan, request)};
        if (!room)
            return std::nullopt;
        const double length{request.lengths.back()};
        request.lands = *lands == Lands::Before ? length - 15. : *lands == Lands::First ? room->from : room->to;
        planned = half_height(request);
        if (!planned.plan || !planned.plan->lands)
            return std::nullopt;
        // Read the start too.
        const double at{std::remainder(*request.lands, length)};
        wall.from = std::min(wall.from, at - 4.);
        wall.to = std::max(wall.to, at + joint.link + 6.);
    }
    if (read_over)
        std::tie(wall.from, wall.to) = *read_over;
    std::optional<Built> built{build(loops, *planned.plan, request.shape, 0.)};
    if (!built)
        return std::nullopt;
    return Sliced{std::move(loops), std::move(wall), *planned.plan, std::move(*built)};
}

struct Readings
{
    BeadReading plan, older;
};

std::optional<Readings> read(const WallOf &wall_of, const Joint &joint, const std::optional<Lands> lands = {},
    const std::optional<std::pair<double, double>> read_over = {})
{
    const std::optional<Sliced> sliced{slice(wall_of, joint, lands, read_over)};
    if (!sliced)
        return std::nullopt;
    const std::vector<BeadMove> moves{moves_of(sliced->built.samples)};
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
    std::snprintf(name, sizeof(name), "%s%s%s, link %g, ramp %g, steepness %g", tested.wall.name,
        tested.joint.mode == Mode::HalfLoops ? " with half loops" :
            tested.joint.mode == Mode::OneCrossing ? " with one crossing" : "",
        tested.joint.flow ? "" : ", without the rule", tested.joint.link, tested.joint.ramp, tested.joint.steepness);
    return name;
}

} // namespace

TEST_CASE("Joint flow: every line of a straight wall is filled at the joints", "[Routes][JointFlow]")
{
    std::vector<Case> cases;
    for (const Joint &joint : {Joint{}, Joint{3.}, Joint{4.}, Joint{8.}, Joint{5., 1.}, Joint{5., 5.},
             Joint{5., 3., 6.}, Joint{5., 3., 20.}}) {
        for (const WallOf &wall :
             {Pot, Thick2, Wide45, Wide64, Wide3, Broad2, Thick3, Thick5, Thin4, Thin3, ThinMid, ThinBroad})
            cases.push_back({wall, joint});
        Joint half_loops{joint};
        half_loops.mode = Mode::HalfLoops;
        cases.push_back({Pot, half_loops});
    }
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
                // One case is short: the flow rule leaves the inner line of the widest thin wall, at the least steepness,
                // with 98.85 %, within the reading error (audit 2026-12-27-051, FINDING-05).
                const bool short_of{std::string_view{cases[i].wall.name} == ThinBroad.name &&
                    cases[i].joint.steepness == 6. && line == 1};
                CHECK(reading.fill[line].lower >= (short_of ? 0.988 : 0.99));
                CHECK(reading.fill[line].upper >= (short_of ? 0.988 : 0.99));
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
            CHECK(face.bump <= 0.06 + 1e-9);
            CHECK(face.dent <= 0.01);
        }
    }
}

TEST_CASE("Joint flow: every line is filled where a short start begins", "[Routes][JointFlow][Join]")
{
    // The lines of the pot wall as three loops, the walls of 3 and of 5.
    const WallOf wide{"wide middle", {0.42, 0.64, 0.42}, false};
    for (const WallOf &wall : {wide, Thick3, Thick5})
        for (const Joint &joint :
            {Joint{}, Joint{3.}, Joint{4.}, Joint{8.}, Joint{5., 1.}, Joint{5., 5.}, Joint{5., 3., 20.}})
            for (const Lands lands : {Lands::Before, Lands::First, Lands::Last}) {
                const Case tested{wall, joint};
                INFO(name_of(tested) << ", lands " << int(lands));
                const std::optional<Sliced> sliced{slice(wall, joint, lands)};
                REQUIRE(sliced.has_value());
                // Both over the same stretch of wall.
                const std::pair<double, double> over{sliced->wall.from, sliced->wall.to};
                const std::optional<Readings> readings{read(wall, joint, lands)};
                REQUIRE(readings.has_value());
                const std::optional<Readings> plain{read(wall, joint, {}, over)};
                REQUIRE(plain.has_value());
                for (const bool plan : {true, false}) {
                    INFO((plan ? "plan model" : "older model"));
                    const BeadReading &reading{plan ? readings->plan : readings->older};
                    const BeadReading &without{plan ? plain->plan : plain->older};
                    for (std::size_t line = 0; line < reading.fill.size(); ++line) {
                        INFO("line " << line << " from the outer one, plain " << without.fill[line].lower << " / "
                                     << without.fill[line].upper);
                        // No less full than the plain form, or full.
                        CHECK(reading.fill[line].lower >=
                            std::min(0.99, without.fill[line].lower - 0.001));
                        CHECK(reading.fill[line].upper >=
                            std::min(0.99, without.fill[line].upper - 0.001));
                    }
                    // The outer face is as even as with the plain form. The inner one, against the infill, has up to
                    // 0.12 mm of bump where the last link lays a full bead, with links of 3 mm (plain: 0.1).
                    CHECK(reading.low.bump <= std::max(0.06, without.low.bump + 0.002));
                    CHECK(reading.high.bump <= 0.125);
                    for (const auto &[face, other] : {std::pair{reading.low, without.low},
                             std::pair{reading.high, without.high}})
                        CHECK(face.dent <= std::max(0.01, other.dent + 0.002));
                }
            }
}

TEST_CASE("Joint flow: with links below 3 mm the path is that without the rule", "[Routes][JointFlow]")
{
    for (const WallOf &wall : {Pot, Thick2, Thick5, Thin4})
        for (const double link : {1., 2., 2.9}) {
            Joint without{link};
            without.flow = false;
            INFO(name_of({wall, without}));
            const std::optional<Sliced> with_rule{slice(wall, {link})}, plain{slice(wall, without)};
            REQUIRE(with_rule.has_value());
            REQUIRE(plain.has_value());
            REQUIRE(with_rule->built.samples.size() == plain->built.samples.size());
            std::size_t different{0};
            for (std::size_t i = 0; i < plain->built.samples.size(); ++i) {
                const Sample &one{with_rule->built.samples[i]}, &other{plain->built.samples[i]};
                different += one.point != other.point || one.section != other.section || one.z != other.z ||
                    one.height != other.height;
            }
            CHECK(different == 0);
        }
}

namespace {

// Distance from the centre line of the outer line of the wall, inwards. Away from the corners of the square.
double inset_of(const Vec2d &point) { return HalfSide - std::max(std::abs(point.x()), std::abs(point.y())); }

// The inset of the centre line of loop `loop` of a sliced wall.
double line_inset(const Sliced &sliced, const std::size_t loop) { return inset_of(sliced.loops[loop].points.front()); }

double mm3_of(const Sliced &sliced, const std::size_t loop) { return sliced.loops[loop].attributes.front().mm3_per_mm; }

// The plan has this step off the reference external.
bool is_step_off(const Link &link, const Sliced &sliced)
{
    return link.kind == LinkKind::Joint && link.from + 1 == sliced.loops.size() && link.level_after == Level::Upper;
}

// Whether the path ends on the line onto which it steps off the external.
bool ends_beside_the_outer_line(const Sliced &sliced)
{
    for (const Link &link : sliced.plan.links)
        if (is_step_off(link, sliced))
            return sliced.plan.links.back().to == link.to;
    return false;
}

double external_length(const Sliced &sliced) { return sliced.loops.back().arc.back(); }

double span_of(const Sliced &sliced, const Link &link, const double length)
{
    return on_external(length, external_length(sliced), sliced.loops[link.from].arc.back(),
        sliced.loops[link.to].arc.back());
}

// The link whose place the start bead or the end bead shares: it leaves the loop of the first, or goes onto that of the
// second.
const Link *shares_place(const Sliced &sliced, const Mode mode, const bool start)
{
    const std::size_t loop{start ? sliced.plan.first_loop : sliced.plan.links.back().to};
    const double place{start ? sliced.plan.start : sliced.plan.end};
    for (const Link &link : sliced.plan.links)
        if ((link.kind == LinkKind::Plain || (link.kind == LinkKind::Joint && mode != Mode::OneCrossing)) &&
            (start ? link.from : link.to) == loop &&
            std::abs(std::remainder(link.at - place, external_length(sliced))) < 1e-6)
            return &link;
    return nullptr;
}

} // namespace

TEST_CASE("Joint flow: each link and end bead goes across later than its plastic by its own length of path",
    "[Routes][JointFlow]")
{
    const std::vector<std::pair<WallOf, Mode>> walls{{Pot, Mode::HalfHeight}, {Thick2, Mode::HalfHeight},
        {Wide64, Mode::HalfHeight}, {Thick3, Mode::HalfHeight}, {Pot, Mode::HalfLoops}, {Thick3, Mode::HalfLoops},
        {Thick3, Mode::OneCrossing}};
    for (const auto &[wall, mode] : walls)
        for (const double link : {2., 3., 5.}) {
            const Case tested{wall, {link, 3., 12., mode}};
            INFO(name_of(tested));
            const std::optional<Sliced> sliced{slice(wall, tested.joint)};
            REQUIRE(sliced.has_value());
            const bool rule{link >= 3.};
            const bool last_step{mode != Mode::OneCrossing && ends_beside_the_outer_line(*sliced)};
            const std::size_t external{sliced->loops.size() - 1};
            // What goes across later, in line spacings, and the share of the link by which at most.
            const auto lag_of = [&](const double spacings, const double spacing) {
                return rule ? std::min(0.2, spacings * spacing / link) : 0.;
            };
            const auto across = [&](const double u, const double lag) {
                return sigmoid(u - 4. * lag * u * (1. - u), tested.joint.steepness);
            };
            // The line spacing between two loops.
            const auto pitch = [&](const std::size_t one, const std::size_t two) {
                return std::abs(line_inset(*sliced, one) - line_inset(*sliced, two));
            };

            std::size_t measured{0};
            for (const Link &planned : sliced->plan.links) {
                const bool thin_hole{mode != Mode::OneCrossing && wall.thin && planned.kind == LinkKind::Joint &&
                    std::min(planned.from, planned.to) == 0};
                // The two links of a hole which cross, and the crossings, do not lag; no more do One crossing's
                // links onto and off the external.
                const bool crossed{planned.kind == LinkKind::Crossing || (thin_hole && mode == Mode::HalfLoops) ||
                    (planned.kind == LinkKind::Joint && mode == Mode::OneCrossing)};
                const double spacings{crossed           ? 0. :
                    planned.kind == LinkKind::Plain     ? 0.4 :
                    thin_hole                           ? 0.25 :
                    is_step_off(planned, *sliced) && last_step ? 0.4 :
                                                          0.5};
                const double span{span_of(*sliced, planned, link)};
                const double lag{lag_of(spacings, pitch(planned.from, planned.to))};
                const double from{line_inset(*sliced, planned.from)}, to{line_inset(*sliced, planned.to)};
                INFO("link " << planned.from << " to " << planned.to << " at " << planned.at);
                for (const Sample &sample : sliced->built.samples) {
                    if (!sample.between || *sample.between != std::pair{planned.from, planned.to} ||
                        std::abs(sample.t - planned.at) > span / 2. + 1e-6)
                        continue;
                    const double u{(sample.t - planned.at) / span + 0.5};
                    CHECK(inset_of(sample.point) == Approx(from + (to - from) * across(u, lag)).margin(1e-5));
                    ++measured;
                }
            }
            CHECK(measured > 15);

            // The end beads: the start one goes across as its link's plastic, the end one later.
            const std::size_t first{sliced->plan.first_loop}, last{sliced->plan.links.back().to};
            for (const bool start : {true, false}) {
                const std::size_t loop{start ? first : last};
                const double place{start ? sliced->plan.start : sliced->plan.end};
                const Link *const shared{shares_place(*sliced, mode, start)};
                REQUIRE(shared != nullptr);
                const double span{span_of(*sliced, *shared, link)};
                const double spacing{sliced->wall.lines[external - loop].width};
                const double lag{start ? 0. : lag_of(last_step ? 1. : 0.5, pitch(shared->from, shared->to))};
                // The tightest radius of the curve y = spacing / 2 * across(x / span), which the bead's samples carry.
                double radius{std::numeric_limits<double>::infinity()};
                constexpr double Step{1e-4}; // of u
                for (double u = Step; u < 1. - Step; u += Step) {
                    const double slope{spacing / 2. * (across(u + Step, lag) - across(u - Step, lag)) / (2. * Step * link)};
                    const double bend{spacing / 2. * (across(u + Step, lag) - 2. * across(u, lag) + across(u - Step, lag)) /
                        (Step * link * Step * link)};
                    radius = std::min(radius, std::pow(1. + slope * slope, 1.5) / std::abs(bend));
                }
                std::size_t beads{0};
                for (std::size_t i = 0; i < sliced->built.samples.size(); ++i) {
                    const Sample &sample{sliced->built.samples[i]};
                    const bool in_bead{start ? sample.t <= place + span / 2. - 1e-6 :
                                               sample.t > place - span / 2. + 1e-6};
                    if (sample.between || sample.loop != loop || !in_bead)
                        continue;
                    const double u{(sample.t - place) / span + 0.5};
                    const double missing{start ? 1. - across(u, lag) : across(u, lag)};
                    INFO((start ? "start" : "end") << " bead at u " << u);
                    // On the face of a hole the end bead stays near the middle of its line.
                    const bool on_face{!start && wall.thin && mode == Mode::HalfHeight};
                    CHECK(std::abs(inset_of(sample.point) - line_inset(*sliced, loop)) ==
                        Approx(on_face ? std::min(0.1, missing / 2. * spacing) : missing / 2. * spacing).margin(1e-5));
                    // A bend radius is taken along the loop of the bead, whose length the span stands for.
                    CHECK(sample.bend == Approx(radius).epsilon(0.1));
                    ++beads;
                }
                CHECK(beads > 5);
            }

            if (mode == Mode::HalfHeight && wall.spacings.size() == 3 && !wall.thin) {
                // The smallest radius of the curve y = spacing * across(x / link) of the links between internals.
                const double lag{lag_of(0.4, 0.42)};
                double tightest{std::numeric_limits<double>::infinity()};
                constexpr double Step{1e-4}; // of u
                for (double u = Step; u < 1. - Step; u += Step) {
                    const double slope{0.42 * (across(u + Step, lag) - across(u - Step, lag)) / (2. * Step * link)};
                    const double bend{0.42 * (across(u + Step, lag) - 2. * across(u, lag) + across(u - Step, lag)) /
                        (Step * link * Step * link)};
                    tightest = std::min(tightest, std::pow(1. + slope * slope, 1.5) / std::abs(bend));
                }
                // The links onto and off the external lag more and are tighter.
                CHECK(sliced->built.tightest_bend <= tightest * 1.005);
            }
        }
}

TEST_CASE("Joint flow: the extra plastic lies behind the ramp, over the start bead and on the step off",
    "[Routes][JointFlow]")
{
    // The default joint, a short link, a steep one and a short ramp.
    std::vector<Case> cases;
    for (const Joint &joint : {Joint{}, Joint{3.}, Joint{5., 3., 20.}, Joint{5., 1.}})
        for (const WallOf &wall : {Pot, Thick2, Wide64, Thick3, Thick5})
            cases.push_back({wall, joint});
    Joint half_loops{3.};
    half_loops.mode = Mode::HalfLoops;
    cases.push_back({Pot, half_loops});
    cases.push_back({Thick3, half_loops});
    for (const Case &tested : cases) {
        const WallOf &wall{tested.wall};
        INFO(name_of(tested));
        const std::optional<Sliced> sliced{slice(wall, tested.joint)};
        REQUIRE(sliced.has_value());
        const bool last_step{ends_beside_the_outer_line(*sliced)};
        CHECK(last_step == (wall.spacings.size() == 2 || tested.joint.mode == Mode::HalfLoops));
        const bool short_link{tested.joint.link * 12. / tested.joint.steepness < 4.5};
        const std::size_t external{sliced->loops.size() - 1}, first{sliced->plan.first_loop};
        const std::vector<Sample> &samples{sliced->built.samples};
        const double length{external_length(*sliced)};

        // Behind the ramp, on the flat of the external: 3 % over as much as the step off is long where the path ends
        // beside it and the link is short or steep, else 2 % over 1.05 mm where the ramp is short, else none.
        const bool long_stretch{last_step && short_link};
        const double extra{long_stretch ? 0.03 : tested.joint.ramp < 3. ? 0.02 : 0.};
        const double over{long_stretch ? tested.joint.link : 1.05};
        std::size_t ramp_end{0};
        for (std::size_t i = 1; i < samples.size() && ramp_end == 0; ++i)
            if (samples[i].loop == external && samples[i - 1].loop == external && samples[i - 1].z < 0.999 &&
                samples[i].z > 0.999999 && !samples[i].between)
                ramp_end = i;
        REQUIRE(ramp_end > 0);
        double done{0.};
        std::size_t with{0}, without{0};
        for (std::size_t i = ramp_end + 1; i < samples.size() && done < over + 1.; ++i) {
            const double from{done};
            done += (samples[i].point - samples[i - 1].point).norm();
            if (done <= over + 1e-6) {
                CHECK(samples[i].section == Approx((1. + extra) * mm3_of(*sliced, external)).epsilon(1e-5));
                ++with;
            } else if (from >= over - 1e-6) {
                CHECK(samples[i].section == Approx(mm3_of(*sliced, external)).epsilon(1e-5));
                ++without;
            }
        }
        CHECK(with > 0);
        CHECK(without > 0);

        // The upper half over the start bead: 2 % over the length of the start bead, with a short or steep link. The
        // start lies on the lower side of the square, where the wall coordinate is x, so the pass is read there, by the
        // two ends of each segment.
        const Link *const beside_start{shares_place(*sliced, tested.joint.mode, true)};
        REQUIRE(beside_start != nullptr);
        const double half{span_of(*sliced, *beside_start, tested.joint.link) / 2.};
        const double from{sliced->plan.start - half}, to{sliced->plan.start + half};
        const double side{HalfSide - line_inset(*sliced, first)};
        std::size_t over_start{0}, beside_it{0};
        for (std::size_t i = 1; i < samples.size(); ++i) {
            const Sample &sample{samples[i]};
            const Vec2d &start{samples[i - 1].point}, &end{sample.point};
            // Not the end bead, which in a wall of two lines is on this loop too.
            if (sample.between || sample.loop != first || sample.height > 0.5 || sample.z < 0.999 ||
                sample.t > sliced->plan.end - tested.joint.link / 2. + 1e-6 || std::abs(start.y() + side) > 1e-5 ||
                std::abs(end.y() + side) > 1e-5 || (end - start).norm() < 1e-4)
                continue;
            const double low{std::min(start.x(), end.x())}, high{std::max(start.x(), end.x())};
            INFO("segment from x " << start.x() << " to " << end.x());
            if (short_link && low >= from - 1e-4 && high <= to + 1e-4) {
                CHECK(sample.section == Approx(1.02 * 0.5 * mm3_of(*sliced, first)).epsilon(1e-5));
                ++over_start;
            } else if (!short_link || low >= to - 1e-4 || high <= from + 1e-4) {
                // Without the extra, nothing cuts the straight side at the start bead.
                CHECK(sample.section == Approx(0.5 * mm3_of(*sliced, first)).epsilon(1e-5));
                ++beside_it;
            }
        }
        CHECK((over_start > 0) == short_link);
        CHECK(beside_it > 0);

        // Where the step off the external arrives, the fade over the ramp is done: 2 % more than a half bead, or 5 % in a
        // wall of two lines.
        for (const Link &link : sliced->plan.links) {
            if (!is_step_off(link, *sliced))
                continue;
            const Sample *arrives{nullptr};
            for (const Sample &sample : samples)
                if (sample.between && *sample.between == std::pair{link.from, link.to})
                    arrives = &sample;
            REQUIRE(arrives != nullptr);
            CHECK(arrives->section ==
                Approx((wall.spacings.size() == 2 ? 1.05 : 1.02) * 0.5 * mm3_of(*sliced, link.to)).epsilon(5e-3));
        }
    }
}

TEST_CASE("Joint flow: the step off lays what the late fade has not, but not behind a slid step",
    "[Routes][JointFlow]")
{
    for (const WallOf &wall : {Thick2, Thick3})
        for (const double slide : {0., 1.}) {
            INFO(wall.name << ", slid by " << slide);
            std::optional<Sliced> sliced{slice(wall, {})};
            REQUIRE(sliced.has_value());
            Plan plan{sliced->plan};
            const Link *off{nullptr};
            for (Link &link : plan.links)
                if (is_step_off(link, *sliced)) {
                    link.slide = slide;
                    off = &link;
                }
            REQUIRE(off != nullptr);
            const Shape shape{5., 0.75, 3., 0., 12.};
            const std::optional<Built> built{build(sliced->loops, plan, shape, 0.)};
            REQUIRE(built.has_value());
            // Where the step off starts, it has next to nothing of its own line yet: what it lays there is what is left
            // of the fade, which ends 0.8 spacings of the external late, over a ramp of 3 mm, half a bead high at its
            // start. That is a wedge of 1.02 * late * late / (4 * ramp) mm of the external's bead.
            double done{0.}, laid{0.};
            for (std::size_t i = 1; i < built->samples.size() && done < 0.6; ++i) {
                const Sample &sample{built->samples[i]};
                if (!sample.between || *sample.between != std::pair{off->from, off->to})
                    continue;
                const double length{(sample.point - built->samples[i - 1].point).norm()};
                done += length;
                laid += sample.section * length;
            }
            constexpr double Late{0.8 * 0.42};
            const double left{1.02 * Late * Late / (4. * 3.) * mm3_of(*sliced, sliced->loops.size() - 1)};
            if (slide > 0.)
                CHECK(laid < 0.3 * left);
            else
                CHECK(laid == Approx(left).epsilon(0.3));
        }
}

TEST_CASE("Joint flow: One crossing's parallel links leave each line as full as the rule can make it",
    "[Routes][JointFlow]")
{
    // The parallel links lead off the line on which the start bead lies, and onto the one of the end bead. What is
    // measured here, from the outer line inwards, per line the plan model and the older one; without the rule the
    // line beside the external is at 0.887 to 0.944 in the plan model.
    struct Floor
    {
        Case tested;
        std::vector<double> plan, older;
    };
    const std::vector<Floor> floors{
        {{Thick3, {3., 3., 12., Mode::OneCrossing}}, {0.999, 0.935, 0.998}, {0.999, 0.986, 0.999}},
        {{Thick3, {5., 3., 12., Mode::OneCrossing}}, {0.999, 0.956, 0.998}, {0.999, 0.991, 0.999}},
        {{Thick5, {3., 3., 12., Mode::OneCrossing}}, {0.999, 0.935, 0.998, 0.998, 0.998},
            {0.999, 0.986, 0.999, 0.999, 0.999}},
        {{Thick5, {5., 3., 12., Mode::OneCrossing}}, {0.999, 0.956, 0.998, 0.998, 0.998},
            {0.999, 0.991, 0.999, 0.999, 0.999}},
        {{Wide3, {3., 3., 12., Mode::OneCrossing}}, {0.999, 0.910, 0.998}, {0.999, 0.995, 0.996}},
        {{Wide3, {5., 3., 12., Mode::OneCrossing}}, {0.999, 0.937, 0.998}, {0.999, 0.992, 0.999}},
    };
    std::vector<Case> cases;
    for (const Floor &floor : floors)
        cases.push_back(floor.tested);
    REQUIRE(!cases.empty());
    const std::vector<std::optional<Readings>> readings{read_all(cases)};
    for (std::size_t i = 0; i < floors.size(); ++i) {
        INFO(name_of(cases[i]));
        REQUIRE(readings[i].has_value());
        for (const bool plan : {true, false}) {
            INFO((plan ? "plan model" : "older model"));
            const BeadReading &reading{plan ? readings[i]->plan : readings[i]->older};
            const std::vector<double> &floor{plan ? floors[i].plan : floors[i].older};
            REQUIRE(reading.fill.size() == floor.size());
            for (std::size_t line = 0; line < floor.size(); ++line) {
                INFO("line " << line << " from the outer one");
                CHECK(std::min(reading.fill[line].lower, reading.fill[line].upper) >= floor[line]);
            }
        }
    }
}

// Audit 2026-12-27-049: the end of a path on a face. No part of the flow rule: it holds with any link.
TEST_CASE("Half height: only an end bead on a face stops short of a thread and is left inwards",
    "[Routes][HalfHeight]")
{
    const std::vector<std::pair<WallOf, Mode>> walls{{Pot, Mode::HalfHeight}, {Thin3, Mode::HalfHeight},
        {ThinBroad, Mode::HalfHeight}, {Thin4, Mode::HalfHeight}, {Thick2, Mode::HalfHeight},
        {Thick3, Mode::HalfHeight}, {Pot, Mode::HalfLoops}, {Thick3, Mode::OneCrossing}, {Thin4, Mode::OneCrossing}};
    for (const auto &[wall, mode] : walls)
        for (const double link : {2., 5.}) {
            const Case tested{wall, {link, 3., 12., mode}};
            INFO(name_of(tested));
            const std::optional<Sliced> sliced{slice(wall, tested.joint)};
            REQUIRE(sliced.has_value());
            // Only Half height ends on a face: on the external of the hole of a thin wall.
            const bool face{wall.thin && mode == Mode::HalfHeight};
            const std::size_t loop{sliced->plan.links.back().to};
            CHECK((face ? loop == 0 : sliced->built.retreat.empty()));
            const Link *const shared{shares_place(*sliced, mode, false)};
            REQUIRE(shared != nullptr);
            const double span{span_of(*sliced, *shared, link)};
            const double spacing{sliced->wall.lines[sliced->loops.size() - 1 - loop].width};
            std::vector<const Sample *> bead;
            for (const Sample &sample : sliced->built.samples)
                if (!sample.between && sample.loop == loop && sample.t > sliced->plan.end - span / 2. + 1e-6)
                    bead.push_back(&sample);
            REQUIRE(bead.size() > 3);
            const double aside{std::abs(inset_of(bead.back()->point) - line_inset(*sliced, loop))};
            const double share{bead.back()->section / mm3_of(*sliced, loop)};
            if (!face) {
                CHECK(aside > 0.45 * spacing);
                CHECK(share < 0.03);
                continue;
            }
            // It goes on to where the narrowing bead would have 1 % of a line left, but lays 5 % at least (and the
            // flow rule's reserve on that).
            CHECK(share == Approx(0.05).epsilon(0.03));
            if (link == 5.)
                CHECK(bead.back()->t - sliced->plan.end > 0.33 * span);
            CHECK(aside == Approx(0.1).margin(1e-6));
            for (const Sample *sample : bead) {
                CHECK(sample->section >= 0.0499 * mm3_of(*sliced, loop));
                CHECK(std::abs(inset_of(sample->point) - line_inset(*sliced, loop)) <= 0.1 + 1e-6);
            }
            // 2.5 mm along the wall, onto the middle of the line inside.
            REQUIRE(!sliced->built.retreat.empty());
            Vec2d at{bead.back()->point};
            double way{0.};
            for (const Vec2d &point : sliced->built.retreat) {
                way += (point - at).norm();
                at = point;
            }
            CHECK(way == Approx(2.5).margin(0.2));
            CHECK(inset_of(at) == Approx(line_inset(*sliced, 1)).margin(1e-3));
            // The way across begins and ends gently, so that the head need not brake at the last of the plastic.
            std::vector<Vec2d> path{bead[bead.size() - 2]->point, bead.back()->point};
            path.insert(path.end(), sliced->built.retreat.begin(), sliced->built.retreat.end());
            for (std::size_t i = 2; i < path.size(); ++i) {
                const Vec2d before{path[i - 1] - path[i - 2]}, after{path[i] - path[i - 1]};
                const double turn{std::atan2(before.x() * after.y() - before.y() * after.x(), before.dot(after))};
                CHECK(std::abs(turn) * 180. / PI < 9.);
            }
        }

    // The same where the hole's line hangs over all round and is written as an overhang.
    std::optional<Sliced> hanging{slice(Pot, {})};
    REQUIRE(hanging.has_value());
    for (ExtrusionAttributes &attributes : hanging->loops.front().attributes)
        attributes.role = ExtrusionRole::OverhangPerimeter;
    const std::optional<Built> built{build(hanging->loops, hanging->plan, {5., 0.75, 3., 0., 12.}, 0.)};
    REQUIRE(built.has_value());
    CHECK(!built->retreat.empty());
}

// ---- The crossing order of a thin wall of three lines (docs/superpowers/plans/2026-12-27-thin-wall-crossing-order) ----

namespace {

const WallOf Wide55{"thin .45/.55/.45", {0.45, 0.55, 0.45}, true};
const std::vector<WallOf> CrossingWalls{Pot, Thin3, ThinMid, ThinBroad, Wide55};

// mm of the seam behind the lower left corner of the square, and the x of the seam: on the lower side x = SeamX + s.
constexpr double SeamBehindCorner{10.};
constexpr double SeamX{SeamBehindCorner - HalfSide};

struct Crossing
{
    Sliced sliced;
    Request request;
    CrossingSpan span;
    double seam; // arc on the outer line
    // Sections (mm2) and spacings (mm) of the hole's line, the internal and the outer line.
    double section[3], spacing[3];
    double min_flow;

    // y of a point of the lower side, from the middle of the internal, positive towards the hole.
    double across(const Vec2d &point) const { return point.y() - (sliced.wall.lines[1].centre); }
};

// A thin wall of the square in the crossing order, as build() lays it from the plan of half_height_crossing().
std::optional<Crossing> crossing_slice(const WallOf &wall_of, const Joint &joint, const double min_flow = 0.15,
    const double layer = LayerHeight)
{
    auto [loops, wall]{square_wall(wall_of, layer)};
    Request request{{}, 0., {joint.link, 0.75, joint.ramp, 0., joint.steepness, joint.flow}};
    for (const LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    request.thin = ThinWall{};
    CrossingWall crossing{};
    Crossing result{{}, request, {}, 0., {}, {}, min_flow};
    for (std::size_t i = 0; i < 3; ++i) {
        const ExtrusionAttributes &attributes{loops[i].attributes.front()};
        result.section[i] = attributes.mm3_per_mm;
        result.spacing[i] = Flow::rounded_rectangle_extrusion_spacing(attributes.width, attributes.height);
    }
    crossing = {result.section[2], result.section[1], result.section[0], result.spacing[2], result.spacing[1],
        result.spacing[0], loops[2].attributes.front().width, layer, NozzleFlatDiameter};
    const std::optional<CrossingSpan> span{crossing_span(crossing, request.shape, min_flow)};
    if (!span)
        return std::nullopt;
    const CrossingPlan planned{half_height_crossing(request, *span)};
    if (!planned.plan)
        return std::nullopt;
    // The outer line starts in the middle of its lower side and goes towards +x.
    result.seam = loops.back().arc.back() + SeamX;
    std::optional<Built> built{build(loops, *planned.plan, request.shape, result.seam)};
    if (!built)
        return std::nullopt;
    wall.from = SeamX - 8.;
    wall.to = SeamX + span->x1 + 5.;
    result.sliced = Sliced{std::move(loops), std::move(wall), *planned.plan, std::move(*built)};
    result.span = *span;
    return result;
}

// The first piece of the internal, from the outer line over to the hole's, is in the path: what every test below is about.
bool has_first_piece(const Built &built)
{
    return std::any_of(built.samples.begin(), built.samples.end(), [](const Sample &sample) {
        return sample.between && *sample.between == std::pair<std::size_t, std::size_t>{2, 0};
    });
}

struct CrossingCase
{
    WallOf wall;
    Joint joint;
    double min_flow{0.15};
    double layer{LayerHeight};
};

struct CrossingReading
{
    std::optional<Readings> readings;
    bool first_piece{false};
};

std::vector<CrossingReading> read_crossings(const std::vector<CrossingCase> &cases)
{
    std::vector<CrossingReading> result(cases.size());
    tbb::parallel_for(std::size_t(0), cases.size(), [&](const std::size_t i) {
        const std::optional<Crossing> crossing{
            crossing_slice(cases[i].wall, cases[i].joint, cases[i].min_flow, cases[i].layer)};
        if (!crossing)
            return;
        result[i].first_piece = has_first_piece(crossing->sliced.built);
        const std::vector<BeadMove> moves{moves_of(crossing->sliced.built.samples, cases[i].layer)};
        result[i].readings = Readings{plan_model(moves, crossing->sliced.wall), older_model(moves, crossing->sliced.wall)};
    });
    return result;
}

std::string crossing_name(const CrossingCase &tested)
{
    char name[160];
    std::snprintf(name, sizeof(name), "%s, link %g, ramp %g, steepness %g, joint flow %g, layer %g", tested.wall.name,
        tested.joint.link, tested.joint.ramp, tested.joint.steepness, tested.min_flow, tested.layer);
    return name;
}

// The lowest fill of any line, half layer and model, and where it is.
std::string lowest_fill(const Readings &readings, double &lowest)
{
    lowest = 1.;
    std::string where;
    for (const bool plan : {true, false}) {
        const BeadReading &reading{plan ? readings.plan : readings.older};
        for (std::size_t line = 0; line < reading.fill.size(); ++line)
            for (const bool upper : {false, true}) {
                const double fill{upper ? reading.fill[line].upper : reading.fill[line].lower};
                if (fill < lowest) {
                    lowest = fill;
                    where = std::string{plan ? "plan" : "older"} + " model, line " +
                        std::string{line == 0 ? "E" : line == 1 ? "I" : "H"} + (upper ? " upper" : " lower");
                }
            }
    }
    return where;
}

std::string percent(const double share)
{
    char text[16];
    std::snprintf(text, sizeof(text), "%.2f %%", 100. * share);
    return text;
}

} // namespace

TEST_CASE("Crossing order: every line of a straight wall is filled at the joint", "[Routes][JointFlow][CrossingOrder]")
{
    std::vector<CrossingCase> cases;
    for (const WallOf &wall : CrossingWalls)
        cases.push_back({wall, {}});
    const std::vector<CrossingReading> readings{read_crossings(cases)};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        INFO(crossing_name(cases[i]));
        REQUIRE(readings[i].readings.has_value());
        REQUIRE(readings[i].first_piece);
        double lowest{0.};
        const std::string where{lowest_fill(*readings[i].readings, lowest)};
        WARN(cases[i].wall.name << ": lowest fill " << percent(lowest) << " (" << where << ")");
        for (const bool plan : {true, false}) {
            INFO((plan ? "plan model" : "older model"));
            const BeadReading &reading{plan ? readings[i].readings->plan : readings[i].readings->older};
            REQUIRE(reading.fill.size() == 3);
            for (std::size_t line = 0; line < reading.fill.size(); ++line) {
                INFO("line " << line << " from the outer one");
                CHECK(reading.fill[line].lower >= 0.99);
                CHECK(reading.fill[line].upper >= 0.99);
            }
        }
    }
}

TEST_CASE("Crossing order: the faces stay even", "[Routes][JointFlow][CrossingOrder]")
{
    std::vector<CrossingCase> cases;
    for (const WallOf &wall : CrossingWalls)
        cases.push_back({wall, {}});
    const std::vector<CrossingReading> readings{read_crossings(cases)};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        INFO(crossing_name(cases[i]));
        REQUIRE(readings[i].readings.has_value());
        REQUIRE(readings[i].first_piece);
        const double bump{std::string_view{cases[i].wall.name} == ThinBroad.name ? 0.07 : 0.04};
        for (const bool plan : {true, false}) {
            INFO((plan ? "plan model" : "older model"));
            const BeadReading &reading{plan ? readings[i].readings->plan : readings[i].readings->older};
            WARN(cases[i].wall.name << ", " << (plan ? "plan" : "older") << ": outer face bump " << reading.low.bump
                                    << ", dent " << reading.low.dent << "; hole face bump " << reading.high.bump
                                    << ", dent " << reading.high.dent);
            for (const BeadReading::Face &face : {reading.low, reading.high}) {
                CHECK(face.bump <= bump + 1e-9);
                CHECK(face.dent <= 0.01);
            }
        }
    }
}

namespace {

// A segment of a path in the wall's own coordinates: s mm along the internal from the seam, y mm from its middle
// towards the hole.
struct Step
{
    double s0, s1, y0, y1, z0, z1;
    double per_wall; // mm2 per mm of s
    double section;  // mm2, of the piece itself
    std::optional<std::pair<std::size_t, std::size_t>> between;
};

// What a segment lays on each line, in mm2 per mm of s.
struct Laid
{
    double from, to; // s
    double on_e, on_i, on_h;
};

// The lines of a wall from the outer one inwards: the DESIGN-03 numbers a reading needs.
struct WallLines
{
    double a_e, a_i, a_h; // mm2
    double s_e, s_i, s_h; // mm
    CrossingSpan span;
};

// What a bead of section q at y and height z lays on the hole's strip, of what it lays at all (DESIGN-03): it spreads
// evenly to both sides, on the internal's strip into the upper half, on the hole's into the layer.
double share_on_hole(const WallLines &lines, const double q, const double y, const double z)
{
    const double c{lines.s_i / 2.};
    const auto on = [&](const double w) {
        return std::pair{std::max(0., std::min(y + w, c) - std::max(y - w, -c)) * std::max(0., z - 0.5) * LayerHeight,
            std::max(0., std::min(y + w, c + lines.s_h) - std::max(y - w, c)) * z * LayerHeight};
    };
    double low{0.}, high{1.2};
    for (int i = 0; i < 40; ++i) {
        const double w{(low + high) / 2.};
        const auto [on_i, on_h]{on(w)};
        (on_i + on_h < q ? low : high) = w;
    }
    const auto [on_i, on_h]{on(high)};
    return on_i + on_h > 0. ? on_h / (on_i + on_h) : 0.;
}

// What the segments of a path lay on the lines (DESIGN-04: the outer line's fade on it, the thread on the internal
// until it starts down, the rest of the first piece as a spreading bead says).
std::vector<Laid> laid_of(const std::vector<Step> &steps, const WallLines &lines)
{
    const double reserve{1. + CrossingReserve};
    std::vector<Laid> result;
    for (const Step &step : steps) {
        const double s{(step.s0 + step.s1) / 2.}, y{(step.y0 + step.y1) / 2.};
        Laid laid{std::min(step.s0, step.s1), std::max(step.s0, step.s1), 0., 0., 0.};
        if (step.between && *step.between == std::pair<std::size_t, std::size_t>{2, 0}) {
            if (s < lines.span.d0)
                // The fade of the second passage is the outer line's, the rest is the thread.
                laid.on_e = std::min(step.per_wall,
                    reserve * lines.a_e / 2. * std::clamp(1. - (s - lines.span.fade_lag) / 3., 0., 1.));
            const double rest{step.per_wall - laid.on_e};
            laid.on_h = rest;
            if (s < lines.span.d1) {
                // Over the whole segment: the share sets in where the bead first reaches the hole's strip.
                constexpr int Parts{10};
                double share{0.};
                for (int part = 0; part < Parts; ++part) {
                    const double u{(part + 0.5) / Parts};
                    share += share_on_hole(lines, rest / reserve, step.y0 + u * (step.y1 - step.y0),
                        step.z0 + u * (step.z1 - step.z0)) / Parts;
                }
                laid.on_h = rest * share;
            }
            laid.on_i = rest - laid.on_h;
        } else if (y < -lines.s_i / 2.)
            laid.on_e = step.per_wall;
        else if (y > lines.s_i / 2.)
            laid.on_h = step.per_wall;
        else
            laid.on_i = step.per_wall;
        result.push_back(laid);
    }
    return result;
}

// The segments of the lower side of the square, where the seam of the crossing tests lies.
std::vector<Step> steps_of(const Crossing &crossing)
{
    std::vector<Step> steps;
    const std::vector<Sample> &samples{crossing.sliced.built.samples};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &from{samples[i - 1]}, &to{samples[i]};
        const double y0{crossing.across(from.point)}, y1{crossing.across(to.point)};
        const double dx{to.point.x() - from.point.x()};
        if (std::abs(y0) > 1.5 || std::abs(y1) > 1.5 || std::abs(dx) < 1e-6)
            continue;
        steps.push_back({from.point.x() - SeamX, to.point.x() - SeamX, y0, y1, from.z, to.z,
            to.section * (to.point - from.point).norm() / std::abs(dx), to.section, to.between});
    }
    return steps;
}

WallLines lines_of(const Crossing &crossing)
{
    return {crossing.section[2], crossing.section[1], crossing.section[0], crossing.spacing[2], crossing.spacing[1],
        crossing.spacing[0], crossing.span};
}

} // namespace

TEST_CASE("Crossing order: the outer and the hole's line get all their plastic and no thin piece",
    "[Routes][JointFlow][CrossingOrder]")
{
    for (const WallOf &wall : CrossingWalls) {
        INFO(wall.name);
        const std::optional<Crossing> crossing{crossing_slice(wall, {})};
        REQUIRE(crossing.has_value());
        REQUIRE(has_first_piece(crossing->sliced.built));
        const CrossingSpan &span{crossing->span};
        const WallLines lines{lines_of(*crossing)};
        const std::vector<Step> steps{steps_of(*crossing)};

        // No piece on a face is thinner than the thread.
        std::size_t on_faces{0};
        for (const Step &step : steps) {
            const double s{(step.s0 + step.s1) / 2.}, y{(step.y0 + step.y1) / 2.};
            if (s > -5. && s < span.x1 + 5. && std::abs(y) > lines.s_i / 2. + 0.01) {
                INFO("s " << s << ", y " << y);
                CHECK(step.section >= (crossing->min_flow - 0.001) * lines.a_h);
                ++on_faces;
            }
        }
        REQUIRE(on_faces > 100);

        // Per mm of wall, over the length of one piece of a step.
        constexpr double Window{LinkStep};
        const std::vector<Laid> laid{laid_of(steps, lines)};
        double worst_e{1e9}, worst_h{1e9}, at_e{0.}, at_h{0.};
        for (double s = 0.; s < span.x1 + 5.; s += 0.02) {
            double on_e{0.}, on_h{0.};
            for (const Laid &segment : laid) {
                const double overlap{std::min(segment.to, s + Window) - std::max(segment.from, s)};
                if (overlap > 0.) {
                    on_e += segment.on_e * overlap / Window;
                    on_h += segment.on_h * overlap / Window;
                }
            }
            if (on_e / lines.a_e < worst_e)
                std::tie(worst_e, at_e) = std::pair{on_e / lines.a_e, s};
            if (on_h / lines.a_h < worst_h)
                std::tie(worst_h, at_h) = std::pair{on_h / lines.a_h, s};
        }
        INFO("outer line " << worst_e << " at s " << at_e << ", hole's line " << worst_h << " at s " << at_h);
        CHECK(worst_e >= 1. - 0.001);
        CHECK(worst_h >= 1. - 0.001);

        // The split between the internal and the hole's line above is DESIGN-03's own rule, as the path's flows are:
        // it checks sums, not where the plastic is. Where the rule splits, from where the first piece leaves the outer
        // line to where it is on the hole's line, the bead models say that, here over any 0.1 mm of wall.
        const std::vector<BeadMove> moves{moves_of(crossing->sliced.built.samples)};
        BeadWall short_pieces{crossing->sliced.wall};
        short_pieces.from = SeamX + span.xs;
        short_pieces.to = SeamX + span.d1;
        short_pieces.fill_window = 0.1;
        for (const bool plan : {true, false}) {
            const BeadReading reading{plan ? plan_model(moves, short_pieces) : older_model(moves, short_pieces)};
            const BeadReading::Line &hole{reading.fill.back()};
            WARN(wall.name << ", " << (plan ? "plan" : "older") << " model: the hole's line over any 0.1 mm, lower "
                           << percent(hole.lower) << ", upper " << percent(hole.upper));
            INFO((plan ? "plan model" : "older model"));
            CHECK(hole.lower >= 0.99);
            CHECK(hole.upper >= 0.99);
        }
    }
}

TEST_CASE("Crossing order: the nozzle goes below the top only far enough from the outer line",
    "[Routes][JointFlow][CrossingOrder]")
{
    for (const WallOf &wall : CrossingWalls) {
        INFO(wall.name);
        const std::optional<Crossing> crossing{crossing_slice(wall, {})};
        REQUIRE(crossing.has_value());
        const Built &built{crossing->sliced.built};
        // The outer line's centre.
        const std::vector<Vec2d> &outer{crossing->sliced.loops[2].points};
        const double width{crossing->sliced.loops[2].attributes.front().width};
        const auto distance = [&outer](const Vec2d &point) {
            double nearest{1e9};
            for (std::size_t i = 1; i < outer.size(); ++i) {
                const Vec2d along{outer[i] - outer[i - 1]};
                const double u{std::clamp((point - outer[i - 1]).dot(along) / along.squaredNorm(), 0., 1.)};
                nearest = std::min(nearest, (outer[i - 1] + u * along - point).norm());
            }
            return nearest;
        };
        // After the outer line: the samples behind the top of its ramp.
        const auto top{std::find_if(built.samples.begin(), built.samples.end(),
            [](const Sample &sample) { return sample.z > 1. - 1e-9; })};
        REQUIRE(top != built.samples.end());
        double first_low{-1.}, nearest{1e9};
        std::size_t low{0};
        for (auto sample{top}; sample != built.samples.end(); ++sample)
            if (sample->z < 1. - 1e-9) {
                if (first_low < 0.)
                    first_low = sample->point.x() - SeamX;
                nearest = std::min(nearest, distance(sample->point));
                ++low;
            }
        REQUIRE(low > 10);
        CHECK(nearest >= clearance(NozzleFlatDiameter, width) - 0.005);
        CHECK(first_low >= crossing->span.d0 - 1e-6);
    }
}

TEST_CASE("Crossing order: the internal, the outer line, the hole's line and the internal, both ends inside",
    "[Routes][JointFlow][CrossingOrder]")
{
    for (const WallOf &wall : CrossingWalls) {
        INFO(wall.name);
        const std::optional<Crossing> crossing{crossing_slice(wall, {})};
        REQUIRE(crossing.has_value());
        const std::vector<Sample> &samples{crossing->sliced.built.samples};
        std::vector<std::size_t> visits;
        for (std::size_t i = 1; i < samples.size(); ++i)
            if (visits.empty() || visits.back() != samples[i].loop)
                visits.push_back(samples[i].loop);
        CHECK(visits == std::vector<std::size_t>{1, 2, 0, 1});
        // Start and end lie on or beside the internal, inside its strip.
        const double half{crossing->spacing[1] / 2.};
        for (const Vec2d &point : {samples.front().point, samples.back().point}) {
            CHECK(std::abs(crossing->across(point)) <= half + 1e-6);
            CHECK(std::abs(point.x() - SeamX) < crossing->span.x1 + 1.);
        }
        CHECK(samples[1].loop == 1);
        CHECK(samples.back().loop == 1);
        CHECK(crossing->sliced.built.retreat.empty());
    }
}

TEST_CASE("Crossing order: the path never turns back", "[Routes][JointFlow][CrossingOrder]")
{
    for (const WallOf &wall : CrossingWalls) {
        INFO(wall.name);
        const std::optional<Crossing> crossing{crossing_slice(wall, {})};
        REQUIRE(crossing.has_value());
        REQUIRE(has_first_piece(crossing->sliced.built));
        const std::vector<Sample> &samples{crossing->sliced.built.samples};
        const auto at_corner = [](const Vec2d &point) {
            return std::abs(std::abs(point.x()) - HalfSide) < 2. && std::abs(std::abs(point.y()) - HalfSide) < 2.;
        };
        std::size_t back{0}, turns{0};
        for (std::size_t i = 1; i < samples.size(); ++i) {
            const Vec2d step{samples[i].point - samples[i - 1].point};
            if (step.norm() < 1e-6 || at_corner(samples[i].point))
                continue;
            // Counter-clockwise round the middle.
            back += cross2(samples[i - 1].point, step) < -1e-9;
            if (i + 1 < samples.size()) {
                const Vec2d next{samples[i + 1].point - samples[i].point};
                if (next.norm() > 1e-6)
                    turns += std::abs(std::atan2(cross2(step, next), step.dot(next))) > CornerAngle;
            }
        }
        CHECK(back == 0);
        CHECK(turns == 0);
    }
}

TEST_CASE("Crossing order: one crossing at one height, inside the internal's strip",
    "[Routes][JointFlow][CrossingOrder]")
{
    for (const WallOf &wall : CrossingWalls) {
        INFO(wall.name);
        const std::optional<Crossing> crossing{crossing_slice(wall, {})};
        REQUIRE(crossing.has_value());
        REQUIRE(has_first_piece(crossing->sliced.built));
        const std::vector<Sample> &samples{crossing->sliced.built.samples};
        std::vector<std::pair<Vec2d, double>> path;
        for (const Sample &sample : samples)
            path.emplace_back(sample.point, sample.z);
        CHECK(crossings_at_one_height(path, 0.03, square_radius) == 1);
        // Where it is: segments of the lower side which cross at one height.
        std::vector<std::size_t> side;
        for (std::size_t i = 1; i < samples.size(); ++i)
            if (std::abs(crossing->across(samples[i].point)) < 1.5 && std::abs(crossing->across(samples[i - 1].point)) < 1.5)
                side.push_back(i);
        std::vector<Vec2d> found;
        for (std::size_t a = 0; a < side.size(); ++a)
            for (std::size_t b = a + 1; b < side.size(); ++b) {
                const std::size_t i{side[a]}, j{side[b]};
                if (j <= i + 1)
                    continue;
                const Vec2d p{samples[i - 1].point}, r{samples[i].point - p};
                const Vec2d q{samples[j - 1].point}, t{samples[j].point - q};
                const double denominator{cross2(r, t)};
                if (std::abs(denominator) < 1e-12)
                    continue;
                const double u{cross2(q - p, t) / denominator}, v{cross2(q - p, r) / denominator};
                if (u <= 1e-6 || u >= 1. - 1e-6 || v <= 1e-6 || v >= 1. - 1e-6)
                    continue;
                const double z_i{samples[i - 1].z + u * (samples[i].z - samples[i - 1].z)};
                const double z_j{samples[j - 1].z + v * (samples[j].z - samples[j - 1].z)};
                if (std::abs(z_i - z_j) < 1e-3)
                    found.push_back(p + u * r);
            }
        REQUIRE(found.size() == 1);
        CHECK(std::abs(crossing->across(found.front())) < crossing->spacing[1] / 2.);
        const double s{found.front().x() - SeamX};
        CHECK(s > crossing->span.xs);
        CHECK(s < crossing->span.d0);
    }
}

// Every line filled to 99 %, but for the cases of `short_of_99`, by name, which have 98 %: so no case under 99 %
// passes unnoticed.
void check_fill(const std::vector<CrossingCase> &cases, const std::vector<std::string> &short_of_99)
{
    const std::vector<CrossingReading> readings{read_crossings(cases)};
    std::size_t named{0};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const std::string name{crossing_name(cases[i])};
        INFO(name);
        REQUIRE(readings[i].readings.has_value());
        REQUIRE(readings[i].first_piece);
        double lowest{0.};
        const std::string where{lowest_fill(*readings[i].readings, lowest)};
        double outer_bump{0.}, hole_bump{0.}, dent{0.};
        for (const BeadReading *reading : {&readings[i].readings->plan, &readings[i].readings->older}) {
            outer_bump = std::max(outer_bump, reading->low.bump);
            hole_bump = std::max(hole_bump, reading->high.bump);
            dent = std::max({dent, reading->low.dent, reading->high.dent});
        }
        WARN(name << ": lowest fill " << percent(lowest) << " (" << where << "), bumps " << outer_bump << " and "
                  << hole_bump << ", dent " << dent);
        const bool known{std::find(short_of_99.begin(), short_of_99.end(), name) != short_of_99.end()};
        named += known;
        CHECK(lowest >= (known ? 0.98 : 0.99));
    }
    CHECK(named == short_of_99.size());
}

TEST_CASE("Crossing order: other settings keep the lines filled to 98 %", "[Routes][JointFlow][CrossingOrder]")
{
    std::vector<CrossingCase> cases;
    for (const WallOf &wall : CrossingWalls) {
        for (const Joint &joint : {Joint{4.}, Joint{6.}, Joint{5., 2.}, Joint{5., 5.}, Joint{5., 3., 6.}})
            cases.push_back({wall, joint});
        cases.push_back({wall, {}, 0.10});
    }
    check_fill(cases, // under 99 %: 98.92, 98.99, 98.68 and 98.67 %
        {
            "thin 3, link 5, ramp 2, steepness 12, joint flow 0.15, layer 0.15",
            "thin 3x.64, link 6, ramp 3, steepness 12, joint flow 0.15, layer 0.15",
            "thin 3x.64, link 5, ramp 2, steepness 12, joint flow 0.15, layer 0.15",
            "thin 3x.64, link 5, ramp 3, steepness 6, joint flow 0.15, layer 0.15",
        });
}

TEST_CASE("Crossing order: a least flow of 20 % keeps the lines filled to 98 %", "[Routes][JointFlow][CrossingOrder]")
{
    std::vector<CrossingCase> cases;
    for (const WallOf &wall : CrossingWalls)
        cases.push_back({wall, {}, 0.20});
    check_fill(cases, {"thin 3x.64, link 5, ramp 3, steepness 12, joint flow 0.2, layer 0.15"}); // 98.7 %
}

// The setting allows 25 %, and the lines are then not all filled to 98 %: above 15 % it is warned of, and these are the
// lowest fills measured, so that a change of them is seen.
TEST_CASE("Crossing order: a least flow of 25 % fills less, and is warned of", "[Routes][JointFlow][CrossingOrder]")
{
    std::vector<CrossingCase> cases;
    for (const WallOf &wall : CrossingWalls)
        cases.push_back({wall, {}, 0.25});
    const std::vector<CrossingReading> readings{read_crossings(cases)};
    // In the order of CrossingWalls.
    const std::vector<double> measured{0.9772, 0.9872, 0.9880, 0.9701, 0.9888};
    REQUIRE(measured.size() == cases.size());
    for (std::size_t i = 0; i < cases.size(); ++i) {
        INFO(crossing_name(cases[i]));
        REQUIRE(readings[i].readings.has_value());
        double lowest{0.};
        const std::string where{lowest_fill(*readings[i].readings, lowest)};
        WARN(crossing_name(cases[i]) << ": lowest fill " << percent(lowest) << " (" << where << ")");
        CHECK(lowest == Approx(measured[i]).margin(0.001));
    }
    Slic3r::GCode::Routes::Report report;
    report.routed_layers = 9;
    report.crossing_layers = 9;
    report.joint_flow = 25.;
    const std::string text{Slic3r::GCode::Routes::warning_text("part", report,
        {Slic3r::ContinuousRoute::HalfHeight, Slic3r::isohAlternate, false})};
    CHECK(text.find("less than 99 %") != std::string::npos);
}

TEST_CASE("Crossing order: every line is filled at the joint with 0.2 mm layers", "[Routes][JointFlow][CrossingOrder]")
{
    std::vector<CrossingCase> cases;
    for (const WallOf &wall : CrossingWalls)
        cases.push_back({wall, {}, 0.15, 0.2});
    const std::vector<CrossingReading> readings{read_crossings(cases)};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        INFO(crossing_name(cases[i]));
        REQUIRE(readings[i].readings.has_value());
        REQUIRE(readings[i].first_piece);
        double lowest{0.};
        const std::string where{lowest_fill(*readings[i].readings, lowest)};
        WARN(cases[i].wall.name << ", 0.2 mm layers: lowest fill " << percent(lowest) << " (" << where << ")");
        CHECK(lowest >= 0.99);
        const double bump{std::string_view{cases[i].wall.name} == ThinBroad.name ? 0.07 : 0.04};
        for (const bool plan : {true, false}) {
            INFO((plan ? "plan model" : "older model"));
            const BeadReading &reading{plan ? readings[i].readings->plan : readings[i].readings->older};
            WARN(cases[i].wall.name << ", 0.2 mm layers, " << (plan ? "plan" : "older") << ": outer face bump "
                                    << reading.low.bump << ", dent " << reading.low.dent << "; hole face bump "
                                    << reading.high.bump << ", dent " << reading.high.dent);
            for (const BeadReading::Face &face : {reading.low, reading.high}) {
                CHECK(face.bump <= bump + 1e-9);
                CHECK(face.dent <= 0.01);
            }
        }
    }
}

// ---- Bent walls in the crossing order (DESIGN-04) ----

namespace {

// The edge of a hole, counter-clockwise: at u, 0 to 1, its point and its normal out of the hole.
using Outline = std::function<std::pair<Vec2d, Vec2d>(double)>;

Outline round_hole(const double radius)
{
    return [radius](const double u) {
        const Vec2d normal{std::cos(2. * PI * u), std::sin(2. * PI * u)};
        return std::pair<Vec2d, Vec2d>{radius * normal, normal};
    };
}

Outline oval_hole(const double a, const double b)
{
    return [a, b](const double u) {
        const double angle{2. * PI * u};
        const Vec2d point{a * std::cos(angle), b * std::sin(angle)};
        return std::pair<Vec2d, Vec2d>{point, Vec2d{b * std::cos(angle), a * std::sin(angle)}.normalized()};
    };
}

Vec2d point_at(const LoopLine &line, const double arc)
{
    const std::size_t next{std::clamp<std::size_t>(
        std::upper_bound(line.arc.begin(), line.arc.end(), arc) - line.arc.begin(), 1, line.arc.size() - 1)};
    const double share{(arc - line.arc[next - 1]) / (line.arc[next] - line.arc[next - 1])};
    return line.points[next - 1] + share * (line.points[next] - line.points[next - 1]);
}

// The bent wall as its path is laid, and unrolled along the internal into the coordinates of the bead models.
struct Bent
{
    std::vector<LoopLine> loops; // the hole's line first
    WallLines lines;
    Built built;
    std::vector<Step> steps;
    BeadWall wall;
    std::vector<BeadMove> moves;
    std::optional<CrossingUnfit> unfit;
};

// `facet`: mm, the length of the sides of the internal's line, as a sliced circle has them; 0: 1440 round the wall.
std::optional<Bent> bent_slice(const WallOf &wall_of, const Outline &edge, const double facet = 0.)
{
    const double s_e{wall_of.spacings[0]}, s_i{wall_of.spacings[1]}, s_h{wall_of.spacings[2]};
    const std::array<double, 3> spacing{s_h, s_i, s_e};
    const std::array<double, 3> out{s_h / 2., s_h + s_i / 2., s_h + s_i + s_e / 2.};
    Bent result;
    Request request{{}, 0., {5., 0.75, 3., 0., 12., true}};
    for (std::size_t line = 0; line < 3; ++line) {
        const ExtrusionAttributes attributes{line == 1 ? ExtrusionRole::Perimeter : ExtrusionRole::ExternalPerimeter,
            ExtrusionFlow{LayerHeight * spacing[line], float(spacing[line] + LayerHeight * (1. - PI / 4.)),
                float(LayerHeight)}};
        double round_internal{0.};
        for (int i = 0; i < 1440; ++i) {
            const auto [from, from_normal]{edge(i / 1440.)};
            const auto [to, to_normal]{edge((i + 1) % 1440 / 1440.)};
            round_internal += (to + out[1] * to_normal - from - out[1] * from_normal).norm();
        }
        const int Points{facet > 0. ? int(std::lround(round_internal / facet)) : 1440};
        // Offsets of the edge's polygon with mitred corners, as a slice has them: the sides of two lines are their
        // spacings apart, however coarse the polygon.
        const auto corner = [&edge, Points](const int i) { return edge(double((i + Points) % Points) / Points).first; };
        const auto outwards = [&corner](const int side) {
            const Vec2d along{corner(side + 1) - corner(side)};
            return Vec2d{along.y(), -along.x()}.normalized();
        };
        std::vector<Vec2d> points;
        for (int i = 0; i <= Points; ++i) {
            const Vec2d before{outwards(i - 1)}, after{outwards(i)};
            points.push_back(corner(i) + out[line] * (before + after) / (1. + before.dot(after)));
        }
        result.loops.push_back(make_loop_line(points, std::vector<ExtrusionAttributes>(Points, attributes)));
        request.lengths.push_back(result.loops.back().arc.back());
    }
    request.thin = ThinWall{};
    const std::optional<CrossingSpan> span{crossing_span({LayerHeight * s_e, LayerHeight * s_i, LayerHeight * s_h,
        s_e, s_i, s_h, result.loops[2].attributes.front().width, LayerHeight, NozzleFlatDiameter}, request.shape, 0.15)};
    if (!span)
        return std::nullopt;
    const CrossingPlan planned{half_height_crossing(request, *span)};
    if (!planned.plan)
        return std::nullopt;
    const double seam{0.3 * request.lengths.back()};
    std::optional<Built> built{build(result.loops, *planned.plan, request.shape, seam)};
    if (!built)
        return std::nullopt;
    result.unfit = crossing_unfit(result.loops, *span, request.shape, seam, false, &*built);
    result.built = std::move(*built);
    result.lines = {LayerHeight * s_e, LayerHeight * s_i, LayerHeight * s_h, s_e, s_i, s_h, *span};

    // A point in the wall's coordinates: mm along the internal, mm from it towards the hole, and the length of a line
    // there per mm of the internal. The lines are taken as offsets of the internal with mitred corners, which they are
    // on a ring however coarse; so the reading has no steps at the corners.
    const LoopLine &internal{result.loops[1]};
    const std::size_t count{internal.attributes.size()};
    std::vector<Vec2d> normals, mitres; // towards the hole, of each side and of each corner
    for (std::size_t i = 0; i < count; ++i) {
        const Vec2d along{internal.points[i + 1] - internal.points[i]};
        normals.push_back(Vec2d{-along.y(), along.x()}.normalized());
    }
    for (std::size_t i = 0; i < count; ++i) {
        const Vec2d &before{normals[(i + count - 1) % count]}, &after{normals[i]};
        mitres.push_back((before + after) / (1. + before.dot(after)));
    }
    const auto unrolled = [&](const Vec2d &point) {
        std::array<double, 3> at{0., 1e18, 1.};
        for (std::size_t i = 0; i < count; ++i) {
            const Vec2d a{internal.points[i]};
            const double y{normals[i].dot(point - a)};
            if (std::abs(y) >= std::abs(at[1]))
                continue;
            const Vec2d from{a + y * mitres[i]}, beside{internal.points[i + 1] + y * mitres[(i + 1) % count] - from};
            const double u{(point - from).dot(beside) / beside.squaredNorm()};
            if (u >= -1e-6 && u <= 1. + 1e-6) {
                const double length{internal.arc[i + 1] - internal.arc[i]};
                at = {internal.arc[i] + u * length, y, beside.norm() / length};
            }
        }
        return at;
    };
    const double lap{internal.arc.back()};
    const double seam_at{unrolled(point_at(result.loops[2], seam))[0]};

    std::vector<std::array<double, 3>> places;
    for (const Sample &sample : result.built.samples)
        places.push_back(unrolled(sample.point));
    result.wall = {{{-(s_e + s_i) / 2., s_e}, {0., s_i}, {(s_i + s_h) / 2., s_h}}, LayerHeight, -8., span->x1 + 5.};
    for (std::size_t i = 1; i < result.built.samples.size(); ++i) {
        const Sample &from{result.built.samples[i - 1]}, &to{result.built.samples[i]};
        // s from 8.5 mm before the seam, over one lap.
        const double s0{std::fmod(places[i - 1][0] - seam_at + 8.5 + 2. * lap, lap) - 8.5};
        double along{places[i][0] - places[i - 1][0]};
        along -= lap * std::round(along / lap);
        const double s1{s0 + along};
        const double y0{places[i - 1][1]}, y1{places[i][1]};
        if (std::abs(y0) > 1.5 || std::abs(y1) > 1.5)
            continue;
        const double unrolled_length{Vec2d{s1 - s0, y1 - y0}.norm()};
        if (unrolled_length < 1e-6)
            continue;
        // The plastic per mm of the internal: a line off it towards the hole is shorter at a corner.
        const double amount{to.section * (to.point - from.point).norm() /
            ((places[i - 1][2] + places[i][2]) / 2.)};
        // The wall is a ring: what is laid on it shows one lap earlier and later too. The bead models need the moves
        // some mm past what is read.
        for (const double turn_back : {-lap, 0., lap})
            if (std::max(s0, s1) + turn_back > result.wall.from - 5. && std::min(s0, s1) + turn_back < result.wall.to + 5.)
                result.moves.push_back({s0 + turn_back, y0, from.z * LayerHeight, s1 + turn_back, y1, to.z * LayerHeight,
                    amount / unrolled_length});
        if (std::abs(s1 - s0) > 1e-6)
            result.steps.push_back(
                {s0, s1, y0, y1, from.z, to.z, amount / std::abs(s1 - s0), to.section, to.between});
    }
    return result;
}

// What each line gets over the joint, as a share of its own plastic.
std::array<double, 3> share_of_line(const std::vector<Step> &steps, const WallLines &lines)
{
    std::array<double, 3> sum{0., 0., 0.};
    for (const Laid &segment : laid_of(steps, lines)) {
        const double length{segment.to - segment.from};
        const double overlap{std::min(segment.to, lines.span.x1) - std::max(segment.from, 0.)};
        if (overlap <= 0. || length <= 0.)
            continue;
        sum[0] += segment.on_e * overlap;
        sum[1] += segment.on_i * overlap;
        sum[2] += segment.on_h * overlap;
    }
    return {sum[0] / (lines.a_e * lines.span.x1), sum[1] / (lines.a_i * lines.span.x1),
        sum[2] / (lines.a_h * lines.span.x1)};
}

} // namespace

TEST_CASE("Crossing order: the lines of round and oval walls get their own plastic",
    "[Routes][JointFlow][CrossingOrder]")
{
    struct BentCase
    {
        std::string name;
        WallOf wall;
        Outline edge;
        double facet{0.};
    };
    std::vector<BentCase> cases;
    for (const WallOf &wall : {Pot, Thin3}) {
        for (const double radius : {6., 10., 30.})
            cases.push_back({std::string{wall.name} + ", hole of radius " + std::to_string(int(radius)), wall,
                round_hole(radius)});
        cases.push_back({std::string{wall.name} + ", oval hole 14 x 8", wall, oval_hole(14., 8.)});
        for (const double radius : {6., 30.})
            for (const double facet : {0.5, 1.})
                cases.push_back({std::string{wall.name} + ", hole of radius " + std::to_string(int(radius)) +
                        (facet < 1. ? ", sides of 0.5 mm" : ", sides of 1 mm"),
                    wall, round_hole(radius), facet});
    }
    std::vector<std::optional<Bent>> bent(cases.size());
    std::vector<std::optional<Readings>> readings(cases.size());
    tbb::parallel_for(std::size_t(0), cases.size(), [&](const std::size_t i) {
        bent[i] = bent_slice(cases[i].wall, cases[i].edge, cases[i].facet);
        if (bent[i])
            readings[i] = Readings{plan_model(bent[i]->moves, bent[i]->wall), older_model(bent[i]->moves, bent[i]->wall)};
    });
    // The straight walls of the same widths.
    const std::vector<CrossingReading> straight{read_crossings({{Pot, {}}, {Thin3, {}}})};

    for (std::size_t i = 0; i < cases.size(); ++i) {
        INFO(cases[i].name);
        REQUIRE(bent[i].has_value());
        CHECK_FALSE(bent[i]->unfit.has_value());
        const std::array<double, 3> shares{share_of_line(bent[i]->steps, bent[i]->lines)};
        double lowest{0.}, straight_lowest{0.};
        const std::string where{lowest_fill(*readings[i], lowest)};
        lowest_fill(*straight[std::string_view{cases[i].wall.name} == Pot.name ? 0 : 1].readings, straight_lowest);
        WARN(cases[i].name << ": outer, internal and hole's line get " << percent(shares[0]) << ", "
                           << percent(shares[1]) << ", " << percent(shares[2]) << "; lowest fill " << percent(lowest)
                           << " (" << where << "), straight " << percent(straight_lowest));
        for (std::size_t line = 0; line < shares.size(); ++line) {
            INFO("line " << line << " from the outer one");
            CHECK(shares[line] >= 1. - 0.015);
            CHECK(shares[line] <= 1. + CrossingReserve + 0.015);
        }
        CHECK(lowest >= 0.985);
        CHECK(lowest >= straight_lowest - 0.005);
    }
}

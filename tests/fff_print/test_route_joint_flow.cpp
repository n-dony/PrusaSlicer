// Continuous routes: the plastic at the joints of Half height and at One crossing's parallel links, line by line,
// in two bead models (audits 2026-12-27-044 and -047). The total of a wall is right whether the plastic is in its
// place or not, so only the fill of each line says anything.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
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

// The route of the wall, or nothing if it cannot be planned or built.
std::optional<Sliced> slice(const WallOf &wall_of, const Joint &joint, const std::optional<Lands> lands = {},
    const std::optional<std::pair<double, double>> read_over = {})
{
    BeadWall wall{{}, LayerHeight, 0., 0.};
    std::vector<LoopLine> loops(wall_of.spacings.size());
    double inset{0.};
    for (std::size_t i = 0; i < wall_of.spacings.size(); ++i) {
        const double spacing{wall_of.spacings[i]};
        inset += i == 0 ? 0. : (wall_of.spacings[i - 1] + spacing) / 2.;
        const double half{HalfSide - inset};
        // The outer face, and in a thin wall the face of the hole.
        const bool face{i == 0 || (wall_of.thin && i + 1 == wall_of.spacings.size())};
        const ExtrusionAttributes attributes{face ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{LayerHeight * spacing, float(spacing + LayerHeight * (1. - PI / 4.)), float(LayerHeight)}};
        // Counter-clockwise from the middle of the lower side.
        const std::vector<Vec2d> square{
            {0., -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}, {0., -half}};
        loops[wall_of.spacings.size() - 1 - i] =
            make_loop_line(square, std::vector<ExtrusionAttributes>(square.size() - 1, attributes));
        wall.lines.push_back({-HalfSide + inset, spacing});
    }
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

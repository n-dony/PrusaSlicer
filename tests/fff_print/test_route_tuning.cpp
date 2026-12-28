// Continuous routes: the fine tuning values (plan 2026-12-28-route-values-as-settings).

#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;

namespace {

constexpr double LayerHeight{0.15}, Spacing{0.42};

// A square wall of `lines` perimeters of one spacing, its outer centre line 60 mm a side, innermost first. The seam,
// wall coordinate 0, is in the middle of the lower side. `thin`: the innermost line is the external of a hole.
std::vector<LoopLine> square_wall(const std::size_t lines, const bool thin)
{
    std::vector<LoopLine> loops(lines);
    for (std::size_t i = 0; i < lines; ++i) {
        const double half{30. - double(i) * Spacing};
        const bool face{i == 0 || (thin && i + 1 == lines)};
        const ExtrusionAttributes attributes{face ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{LayerHeight * Spacing, float(Spacing + LayerHeight * (1. - PI / 4.)), float(LayerHeight)}};
        const std::vector<Vec2d> points{
            {0., -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}, {0., -half}};
        loops[lines - 1 - i] = make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1, attributes));
    }
    return loops;
}

struct TestWall
{
    std::size_t lines;
    bool thin{false}, half_loops{false};
};

// The path of the wall in Half height, or with half loops.
Built built_of(const TestWall &wall, const Shape &shape)
{
    const std::vector<LoopLine> loops{square_wall(wall.lines, wall.thin)};
    Request request{{}, 0., shape};
    for (const LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    request.offset = request.lengths.back() / 2.;
    if (wall.thin)
        request.thin = ThinWall{};
    const PlanResult planned{wall.half_loops ? half_height_half_loops(request) : half_height(request)};
    REQUIRE(planned.plan.has_value());
    const std::optional<Built> built{build(loops, *planned.plan, shape, 0.)};
    REQUIRE(built.has_value());
    return *built;
}

bool same(const Built &a, const Built &b)
{
    if (a.samples.size() != b.samples.size() || a.retreat.size() != b.retreat.size() ||
        a.tightest_bend != b.tightest_bend)
        return false;
    for (std::size_t i = 0; i < a.samples.size(); ++i) {
        const Sample &x{a.samples[i]}, &y{b.samples[i]};
        if (x.point != y.point || x.t != y.t || x.section != y.section || x.z != y.z || x.loop != y.loop ||
            x.segment != y.segment || x.height != y.height || x.bend != y.bend || x.across != y.across)
            return false;
    }
    for (std::size_t i = 0; i < a.retreat.size(); ++i)
        if (a.retreat[i] != b.retreat[i])
            return false;
    return true;
}

Shape shape_with(const Tuning &tuning, const double link = 5., const double ramp = 3.)
{
    return {link, 0.75 * link, ramp, 0., 12., true, tuning};
}

} // namespace

TEST_CASE("The default tuning is today's numbers", "[Routes][Tuning]")
{
    const Tuning values;
    CHECK(values.joint_lag == JointPlaceLag);
    CHECK(values.joint_lag_inner == JointParallelLag);
    CHECK(values.joint_lag_hole == JointHoleLag);
    CHECK(values.fade_lag == JointFadeLag);
    CHECK(values.joint_extra == JointReserve);
    CHECK(values.joint_extra == JointBehindRampReserve);
    CHECK(values.joint_extra == JointOverStartReserve);
    CHECK(values.last_step_lag == JointLastStepLag);
    CHECK(values.last_step_bead_lag == JointLastStepBeadLag);
    CHECK(values.last_step_extra == JointLastStepReserve);
    CHECK(values.last_step_behind_extra == JointLastStepBehindReserve);
    CHECK(values.face_end_flow == FaceEndFlow);
    CHECK(values.face_end_outside == FaceEndOutside);
    CHECK(values.face_end_retreat == FaceEndRetreat);
    CHECK(values.thread_flow == MinFlowFraction);
    CHECK(values.thread_flow == FaceEndStop);
    CHECK(values.ramp_step == RampStep);
    CHECK(values.link_step == LinkStep);
    CHECK(values.flat_after_ramp == MinRampBlock);
    CHECK(values.late_step == LateStepLinks);
    CHECK(values.max_overhang_length == MaxOverhangLength);
    CHECK(values.join_reach == JoinReach);
    CHECK(values.join_min_gain == JoinGain);
    CHECK(values.crossing_extra == CrossingReserve);
    CHECK(values.crossing_fade_lag == CrossingFadeLag);
    CHECK(values.crossing_back_lag == CrossingBackLag);
    CHECK(values.crossing_descent == CrossingDescent);
    CHECK(Tuning{} == values);
    // The percent settings are read as percent / 100, which is to give the very same double.
    CHECK(DefaultJointExtraFlowPercent / 100. == JointReserve);
    CHECK(DefaultLastStepExtraFlowPercent / 100. == JointLastStepReserve);
    CHECK(DefaultLastStepBehindExtraFlowPercent / 100. == JointLastStepBehindReserve);
    CHECK(DefaultFaceEndFlowPercent / 100. == FaceEndFlow);
    CHECK(DefaultThreadFlowPercent / 100. == MinFlowFraction);
    CHECK(DefaultThreadFlowPercent / 100. == FaceEndStop);
    CHECK(DefaultCrossingExtraFlowPercent / 100. == CrossingReserve);
}

TEST_CASE("A joint value changes the path", "[Routes][Tuning]")
{
    struct Acts
    {
        const char *name;
        double Tuning::*value;
        double other;
        TestWall wall;
        double link;
    };
    const TestWall two{2}, three{3}, thin{3, true};
    for (const Acts &acts : {Acts{"joint_lag", &Tuning::joint_lag, 1.2, two, 5.},
             Acts{"joint_lag_inner", &Tuning::joint_lag_inner, 1.2, three, 5.},
             Acts{"joint_lag_hole", &Tuning::joint_lag_hole, 1.2, thin, 5.},
             Acts{"fade_lag", &Tuning::fade_lag, 1.6, two, 5.},
             Acts{"joint_extra", &Tuning::joint_extra, 0.1, three, 5.},
             Acts{"last_step_lag", &Tuning::last_step_lag, 1.2, two, 5.},
             Acts{"last_step_bead_lag", &Tuning::last_step_bead_lag, 0.2, two, 5.},
             Acts{"last_step_extra", &Tuning::last_step_extra, 0.15, two, 5.},
             Acts{"last_step_behind_extra", &Tuning::last_step_behind_extra, 0.15, two, 4.}}) {
        INFO(acts.name);
        Tuning other;
        other.*acts.value = acts.other;
        CHECK_FALSE(same(built_of(acts.wall, shape_with(Tuning{}, acts.link)),
            built_of(acts.wall, shape_with(other, acts.link))));
    }

    // With no lag and no extra plastic the joints are those of a path without the flow rule.
    Tuning none;
    none.joint_lag = none.joint_lag_inner = none.joint_lag_hole = none.fade_lag = none.joint_extra = 0.;
    none.last_step_lag = none.last_step_bead_lag = none.last_step_extra = none.last_step_behind_extra = 0.;
    for (const TestWall &wall : {two, three, thin, TestWall{3, false, true}})
        for (const double link : {4., 5.}) {
            INFO("lines " << wall.lines << (wall.thin ? ", thin" : "") << (wall.half_loops ? ", half loops" : "")
                          << ", link " << link);
            Shape without{shape_with(Tuning{}, link)};
            without.joint_flow = false;
            CHECK(same(built_of(wall, shape_with(none, link)), built_of(wall, without)));
            CHECK_FALSE(same(built_of(wall, shape_with(Tuning{}, link)), built_of(wall, without)));
        }
}

TEST_CASE("A default tuning changes nothing", "[Routes][Tuning]")
{
    for (const TestWall &wall : {TestWall{2}, TestWall{3}, TestWall{3, true}, TestWall{3, false, true}}) {
        INFO("lines " << wall.lines << (wall.thin ? ", thin" : "") << (wall.half_loops ? ", half loops" : ""));
        const Shape five{5., 3.75, 3., 0., 12.};
        CHECK(same(built_of(wall, shape_with(Tuning{})), built_of(wall, five)));
    }
}

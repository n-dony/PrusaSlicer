// Continuous routes: the fine tuning values (plan 2026-12-28-route-values-as-settings).

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include "route_fixtures.hpp"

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

// ---- The thread, the pieces, the ramp and the end on a face

TEST_CASE("A thread, piece, ramp or face end value changes the path", "[Routes][Tuning]")
{
    struct Acts
    {
        const char *name;
        double Tuning::*value;
        double other;
        TestWall wall;
    };
    const TestWall two{2}, three{3}, thin{3, true};
    for (const Acts &acts : {Acts{"face_end_flow", &Tuning::face_end_flow, 0.3, thin},
             Acts{"face_end_outside", &Tuning::face_end_outside, 0.2, thin},
             Acts{"face_end_retreat", &Tuning::face_end_retreat, 4., thin},
             Acts{"thread_flow", &Tuning::thread_flow, 0.08, thin},
             Acts{"ramp_step", &Tuning::ramp_step, 0.1, two},
             Acts{"link_step", &Tuning::link_step, 0.4, three},
             Acts{"flat_after_ramp", &Tuning::flat_after_ramp, 2., two}}) {
        INFO(acts.name);
        Tuning other;
        other.*acts.value = acts.other;
        CHECK_FALSE(same(built_of(acts.wall, shape_with(Tuning{})), built_of(acts.wall, shape_with(other))));
    }
}

TEST_CASE("The pieces on the ramp and in the links are as long as their values", "[Routes][Tuning]")
{
    // The lengths of the moves which climb, and of those of a link, and the first flat one behind the last climb.
    struct Pieces
    {
        double longest_ramp{0.}, longest_link{0.}, shortest_link{1e9}, flat_behind{0.};
        std::size_t links{0};
    };
    const auto pieces = [](const Built &built) {
        Pieces result;
        bool climbed{false};
        for (std::size_t i = 1; i < built.samples.size(); ++i) {
            const Sample &from{built.samples[i - 1]}, &to{built.samples[i]};
            const double length{(to.point - from.point).norm()};
            if (to.z > from.z + 1e-9) {
                result.longest_ramp = std::max(result.longest_ramp, length);
                climbed = true;
            } else if (climbed && result.flat_behind == 0.) {
                result.flat_behind = length;
            }
            if (to.between) {
                result.longest_link = std::max(result.longest_link, length);
                result.shortest_link = std::min(result.shortest_link, length);
                ++result.links;
            }
        }
        return result;
    };
    const TestWall three{3};
    const Pieces usual{pieces(built_of(three, shape_with(Tuning{})))};
    CHECK(usual.longest_ramp <= RampStep + 1e-9);
    CHECK(usual.flat_behind >= MinRampBlock - 1e-3);

    Tuning fine;
    fine.ramp_step = 0.1;
    fine.link_step = MinLinkStep;
    fine.flat_after_ramp = 3.;
    const Pieces finer{pieces(built_of(three, shape_with(fine)))};
    CHECK(finer.longest_ramp <= 0.1 + 1e-9);
    CHECK(finer.flat_behind >= 3. - 1e-3);
    CHECK(finer.shortest_link >= MinLinkStep - 1e-9);
    // The value is what the moves of a link are: more of them, not merged in pairs again.
    CHECK(finer.longest_link < 2. * MinLinkStep);
    CHECK(double(finer.links) > 1.2 * double(usual.links));

    Tuning coarse;
    coarse.link_step = 1.;
    const Pieces coarser{pieces(built_of(three, shape_with(coarse)))};
    CHECK(coarser.longest_link > 0.9);
    CHECK(coarser.longest_link <= 1. * (LinkStep + MinLinkStep) / LinkStep + 1e-3); // as today, scaled
}

TEST_CASE("On a finely faceted wall the moves of a link are as long as their value too", "[Routes][Tuning]")
{
    // Round lines of 720 sides: the vertices lie 0.04 mm apart and cut a link far shorter than any value.
    std::vector<LoopLine> loops;
    for (int k = 2; k >= 0; --k) {
        const double radius{5. - k * Spacing};
        std::vector<Vec2d> points;
        for (int i = 0; i <= 720; ++i)
            points.push_back(radius * Vec2d{std::sin(2. * PI * i / 720), -std::cos(2. * PI * i / 720)});
        points.back() = points.front();
        const ExtrusionAttributes attributes{k == 0 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{LayerHeight * Spacing, float(Spacing + LayerHeight * (1. - PI / 4.)), float(LayerHeight)}};
        loops.push_back(make_loop_line(points, std::vector<ExtrusionAttributes>(720, attributes)));
    }
    // The mean length of the moves of its links.
    const auto in_links = [&loops](const double link_step) {
        Tuning tuning;
        tuning.link_step = link_step;
        Request request{{loops[0].arc.back(), loops[1].arc.back(), loops[2].arc.back()}, 0., shape_with(tuning, 5., 1.)};
        const PlanResult planned{half_height(request)};
        REQUIRE(planned.plan.has_value());
        const std::optional<Built> built{build(loops, *planned.plan, request.shape, 0.)};
        REQUIRE(built.has_value());
        double sum{0.};
        std::size_t count{0};
        for (std::size_t i = 1; i < built->samples.size(); ++i)
            if (built->samples[i].between && built->samples[i - 1].between) {
                sum += (built->samples[i].point - built->samples[i - 1].point).norm();
                ++count;
            }
        REQUIRE(count > 0);
        return sum / double(count);
    };
    const double usual{in_links(LinkStep)};
    CHECK(usual < 0.25);
    CHECK(in_links(0.5) > 0.35);
    CHECK(in_links(1.) > 0.7);
}

TEST_CASE("The thread is the least plastic of a move inside a route", "[Routes][Tuning]")
{
    const std::vector<LoopLine> loops{square_wall(3, true)};
    Tuning thick;
    thick.thread_flow = 0.05;
    const Built built{built_of({3, true}, shape_with(thick))};
    const double least{[&loops](const GCode::SmoothPath &path) {
        double result{1e9};
        for (const GCode::SmoothPathElement &element : path)
            for (std::size_t i = 1; i < element.path.size(); ++i)
                result = std::min(result, double(element.path[i].e_fraction));
        return result;
    }(to_smooth_path(built.samples, loops, LayerHeight, nullptr, thick.thread_flow))};
    CHECK(least == Catch::Approx(0.05).margin(1e-6));

    // A step off which is late goes on over the finished outer line with the thread.
    const std::vector<LoopLine> two{square_wall(2, false)};
    Request request{{two[0].arc.back(), two[1].arc.back()}, 0., shape_with(thick)};
    PlanResult planned{half_height(request)};
    REQUIRE(planned.plan.has_value());
    for (Link &link : planned.plan->links)
        if (link.kind == LinkKind::Joint && link.level_after == Level::Upper)
            link.slide = 3.;
    const std::optional<Built> late{build(two, *planned.plan, request.shape, 0.)};
    REQUIRE(late.has_value());
    const double full{LayerHeight * Spacing};
    std::size_t threads{0};
    for (const Sample &sample : late->samples)
        if (sample.loop == 1 && !sample.between && sample.z == 1.)
            threads += std::abs(sample.section - thick.thread_flow * full) < 1e-9;
    CHECK(threads > 0);

    // The least thread still has plastic in the G-code, which has 5 decimals of 1.75 mm filament.
    Tuning thin;
    thin.thread_flow = 0.005;
    const Built finest{built_of({3, true}, shape_with(thin))};
    for (const GCode::SmoothPathElement &element :
         to_smooth_path(finest.samples, loops, LayerHeight, nullptr, thin.thread_flow))
        for (std::size_t i = 1; i < element.path.size(); ++i) {
            const double length{unscaled((element.path[i].point - element.path[i - 1].point).cast<double>().norm())};
            const double filament{
                length * element.path_attributes.mm3_per_mm * element.path[i].e_fraction / (PI * 1.75 * 1.75 / 4.)};
            CHECK(filament >= 0.000005);
        }
}

TEST_CASE("A long flat move behind the ramp does not pass the place where the path comes round", "[Routes][Tuning]")
{
    // A pin with two round lines, 6.6 mm round. The least link and ramp leave less than 5 mm of flat before the
    // path comes round to the link it came in by.
    std::vector<LoopLine> loops;
    for (const double radius : {1.05 - Spacing, 1.05}) {
        std::vector<Vec2d> points;
        for (int i = 0; i <= 90; ++i)
            points.push_back(radius * Vec2d{std::sin(2. * PI * i / 90), -std::cos(2. * PI * i / 90)});
        points.back() = points.front();
        const ExtrusionAttributes attributes{radius == 1.05 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{LayerHeight * Spacing, float(Spacing + LayerHeight * (1. - PI / 4.)), float(LayerHeight)}};
        loops.push_back(make_loop_line(points, std::vector<ExtrusionAttributes>(90, attributes)));
    }
    for (const double flat : {MinRampBlock, 5.}) {
        INFO("flat " << flat);
        Tuning tuning;
        tuning.flat_after_ramp = flat;
        Request request{{loops[0].arc.back(), loops[1].arc.back()}, 0., shape_with(tuning, 1., 1.)};
        const PlanResult planned{half_height(request)};
        REQUIRE(planned.plan.has_value());
        const std::optional<Built> built{build(loops, *planned.plan, request.shape, 0.)};
        REQUIRE(built.has_value());
        // Every move goes on round the pin.
        for (std::size_t i = 1; i < built->samples.size(); ++i) {
            const Vec2d from{built->samples[i - 1].point}, to{built->samples[i].point};
            INFO("move " << i << " from " << from.transpose() << " to " << to.transpose());
            CHECK(cross2(from, to) > -1e-6);
        }
    }
}

// ---- From the setting to the G-code ----

namespace {

using RouteTest::config_with;
using RouteTest::Items;

// A round wall round a hole.
TriangleMesh round_wall(const double outer, const double inner, const double height)
{
    ExPolygon shape;
    Polygon hole;
    for (int i = 0; i < 180; ++i) {
        const double angle{2. * M_PI * i / 180};
        shape.contour.points.emplace_back(Point::new_scale(outer * std::cos(angle), outer * std::sin(angle)));
        hole.points.emplace_back(Point::new_scale(inner * std::cos(-angle), inner * std::sin(-angle)));
    }
    shape.holes = {hole};
    indexed_triangle_set its;
    const int points{360};
    for (const double z : {0., height})
        for (const Polygon &ring : {shape.contour, shape.holes.front()})
            for (const Point &point : ring.points)
                its.vertices.emplace_back(float(unscaled<double>(point.x())), float(unscaled<double>(point.y())), float(z));
    const auto quad = [&its](const int a, const int b, const int c, const int d) {
        its.indices.emplace_back(a, b, c);
        its.indices.emplace_back(a, c, d);
    };
    for (int i = 0; i < 180; ++i) {
        const int j{(i + 1) % 180};
        // The hole runs clockwise: its point k is at the angle of the outer point k, mirrored.
        const int in_i{180 + (180 - i) % 180}, in_j{180 + (180 - j) % 180};
        quad(i, j, points + j, points + i);                    // outer side
        quad(in_j, in_i, points + in_i, points + in_j);        // side of the hole
        quad(points + i, points + j, points + in_j, points + in_i); // top
        quad(j, i, in_i, in_j);                                // bottom
    }
    return TriangleMesh{std::move(its)};
}

// Without the config block, which names the value of every key.
std::string sliced_body(const Items &items, const TriangleMesh &mesh)
{
    return RouteTest::body_of(RouteTest::slice_mesh(config_with(items), mesh)->gcode);
}

// The wall moves of the G-code of a cylinder with a modifier over everything beyond x = `from`.
std::vector<std::string> modified_walls(const Items &items, const double from, const Items &of_modifier)
{
    RouteTest::Sliced sliced;
    sliced.config = config_with(items);
    Test::init_print({make_cylinder(10., 2.)}, sliced.print, sliced.model, sliced.config);
    ModelObject &object{*sliced.model.objects.front()};
    const BoundingBoxf3 box{object.raw_mesh_bounding_box()};
    const double start{box.center().x() + from};
    TriangleMesh half{make_cube(box.max.x() - start + 1., box.size().y() + 2., box.size().z() + 2.)};
    half.translate(float(start), float(box.min.y() - 1.), float(box.min.z() - 1.));
    ModelVolume *volume{object.add_volume(std::move(half), ModelVolumeType::PARAMETER_MODIFIER)};
    for (const auto &[key, value] : of_modifier)
        volume->config.set_deserialize_strict(key, value);
    sliced.print.apply(sliced.model, sliced.config);
    std::vector<std::string> moves;
    for (const RouteTest::GcodeLine &line : RouteTest::parse(Test::gcode(sliced.print)))
        if (RouteTest::is_wall(line))
            moves.push_back(std::to_string(line.x) + " " + std::to_string(line.y) + " " + std::to_string(line.z) + " " +
                std::to_string(line.e));
    return moves;
}

} // namespace

TEST_CASE("A fine tuning setting reaches the G-code", "[Routes][Tuning][Gcode]")
{
    const Items half_height{{"continuous_route", "half_height"}};
    const Items thin{{"continuous_route", "half_height"}, {"layer_height", "0.15"}, {"first_layer_height", "0.2"},
        {"perimeter_generator", "arachne"}, {"seam_position", "rear"}, {"internal_seam_offset", "0"}};
    Items crossing{thin};
    crossing.emplace_back("continuous_route_thin_wall_order", "crossing");
    const Items bare{{"continuous_route", "half_height"}, {"perimeter_generator", "classic"}, {"seam_position", "rear"},
        {"continuous_route_join_at_infill", "1"}, {"continuous_route_seam_without_infill", "nozzle_arrival"}};

    struct Case
    {
        std::string group;
        Items items;
        TriangleMesh mesh;
        std::string key, changed, as_default;
    };
    const std::vector<Case> cases{
        {"joint", half_height, make_cylinder(10., 2.), "continuous_route_joint_lag", "1", "0.5"},
        {"face end", thin, round_wall(11.29, 10., 2.), "continuous_route_face_end_retreat", "5", "2.5"},
        {"pieces", half_height, make_cylinder(10., 2.), "continuous_route_ramp_step", "0.6", "0.2"},
        {"steps and join", bare, round_wall(15., 13.3, 2.), "continuous_route_join_min_gain", "50", "1"},
        {"crossing", crossing, round_wall(11.29, 10., 2.), "continuous_route_crossing_extra_flow", "10%", "3.5%"},
    };
    for (const Case &c : cases) {
        INFO(c.group << ": " << c.key);
        Items changed{c.items}, as_default{c.items};
        changed.emplace_back(c.key, c.changed);
        as_default.emplace_back(c.key, c.as_default);
        const std::string plain{sliced_body(c.items, c.mesh)};
        CHECK(sliced_body(as_default, c.mesh) == plain);
        CHECK(sliced_body(changed, c.mesh) != plain);
    }
}

TEST_CASE("The nozzle flat margin reaches the planner", "[Routes][Tuning][Gcode]")
{
    const Items crossing{{"continuous_route", "half_height"}, {"layer_height", "0.15"}, {"first_layer_height", "0.2"},
        {"perimeter_generator", "arachne"}, {"seam_position", "rear"}, {"internal_seam_offset", "0"},
        {"continuous_route_thin_wall_order", "crossing"}};
    // The layers in the crossing order, of those with a route.
    const auto layers_with = [&](const std::string &margin) {
        Items items{crossing};
        items.emplace_back("nozzle_flat_margin", margin);
        const auto sliced{RouteTest::slice_mesh(config_with(items), round_wall(11.29, 10., 2.))};
        const RouteTest::Planned planned{sliced->print};
        const auto &report{RouteTest::only_report(planned.planner, sliced->print.objects().front())};
        return std::pair<std::size_t, std::size_t>{report.crossing_layers, report.routed_layers};
    };
    const auto [crossed, routed]{layers_with("0.1")};
    CHECK(routed > 0);
    CHECK(crossed == routed);
    // With 1 mm the nozzle does not get down beside the hole's line.
    CHECK(layers_with("1").first == 0);
}

TEST_CASE("A fine tuning setting of a modifier holds where the modifier decides for the wall",
          "[Routes][Tuning][Gcode]")
{
    const Items items{{"continuous_route", "half_height"}};
    const Items more{{"continuous_route_joint_extra_flow", "20%"}};
    // A modifier may cut the lines at its border, whatever it sets: the reference is one which changes nothing
    // to speak of, but has a region of its own.
    const Items same{{"continuous_route_joint_extra_flow", "2.0001%"}};
    // Beyond x = 10 cos(0.7 pi) lie seven tenths of the wall, beyond x = 10 cos(0.3 pi) three tenths.
    const double larger{10. * std::cos(0.7 * M_PI)}, smaller{10. * std::cos(0.3 * M_PI)};
    REQUIRE_FALSE(modified_walls(items, larger, same).empty());
    CHECK(modified_walls(items, larger, more) != modified_walls(items, larger, same));
    CHECK(modified_walls(items, smaller, more) == modified_walls(items, smaller, same));
}

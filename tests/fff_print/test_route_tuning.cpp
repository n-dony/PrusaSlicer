// Continuous routes: the fine tuning values (plan 2026-12-28-route-values-as-settings).

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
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
    CHECK(values.seam_below_reach == HoldReach);
    CHECK(values.crossing_extra == CrossingReserve);
    CHECK(values.crossing_fade_lag == CrossingFadeLag);
    CHECK(values.crossing_back_lag == CrossingBackLag);
    CHECK(values.crossing_descent == CrossingDescent);
    CHECK(values.inside_aside == InsideAside);
    CHECK(values.inside_aside_length == InsideAsideLength);
    CHECK(values.inside_wall_move == InsideWallMove);
    CHECK(values.inside_aside == 0.06);
    CHECK(values.inside_aside_length == 1.);
    CHECK(values.inside_wall_move == 0.05);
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

// A cylinder of radius 10 and on it one of radius 8.
TriangleMesh stepped_cylinder()
{
    TriangleMesh mesh{make_cylinder(10., 0.6)};
    TriangleMesh top{make_cylinder(8., 0.6)};
    top.translate(0.f, 0.f, 0.6f);
    mesh.merge(top);
    return mesh;
}

// The join on, no infill, a rotating seam, and the seam of the layer below held.
const Items held_without_infill{{"fill_density", "0%"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"},
    {"seam_position", "rotating"}, {"seam_rotation_count", "8"}, {"continuous_route_join_at_infill", "1"},
    {"continuous_route_seam_without_infill", "layer_below"}};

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

    Items held{held_without_infill};
    held.emplace_back("continuous_route", "half_height");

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
        {"seam below", held, stepped_cylinder(), "continuous_route_seam_below_reach", "1", "5"},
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

// ---- Both ends of every range (STEP-07) ----

namespace {

struct SweepPart
{
    std::string name;
    TriangleMesh mesh;
    Items items;
};

// One of the test meshes with its middle on the origin and its height brought to `height` mm.
TriangleMesh part_mesh(const Test::TestMesh which, const double height)
{
    TriangleMesh mesh{Test::mesh(which)};
    const BoundingBoxf3 box{mesh.bounding_box()};
    mesh.translate(float(-box.center().x()), float(-box.center().y()), float(-box.min.z()));
    mesh.scale(Vec3f(1.f, 1.f, float(height / box.size().z())));
    return mesh;
}

TriangleMesh upright(const std::vector<Vec2d> &outline, const double height)
{
    ExPolygon shape;
    for (const Vec2d &point : outline)
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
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
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A square of 20 mm, its most rearward point on the upper side with a notch 4 mm further on: the step off the outer
// line does not fit at the seam.
TriangleMesh notched_square()
{
    return upright({{-10., -10.}, {10., -10.}, {10., 10.}, {3., 10.03}, {-1., 10.}, {-1.6, 8.}, {-2.2, 10.},
        {-10., 10.}}, 1.2);
}

// A plate with a fin on its long side, in whose head the classic generator puts a small loop (the fin_shape of
// test_route_choice.cpp).
TriangleMesh finned_plate()
{
    return upright({{-7.225, -8.225}, {7.225, -8.225}, {7.225, 0.225}, {1., 0.225}, {1., 1.125}, {2., 1.125},
        {2., 3.5}, {-2., 3.5}, {-2., 1.125}, {-1., 1.125}, {-1., 0.225}, {-7.225, 0.225}}, 1.2);
}

// A cylinder of 20 mm leaning by 60 degrees: on one side its outer line hangs out too far for a few mm.
TriangleMesh leaning_cylinder()
{
    indexed_triangle_set its{make_cylinder(10., 2.).its};
    for (stl_vertex &vertex : its.vertices)
        vertex.x() += vertex.z() * float(std::tan(60. * PI / 180.));
    return TriangleMesh{its};
}

std::vector<SweepPart> sweep_parts()
{
    const Items thin{{"layer_height", "0.15"}, {"perimeter_generator", "arachne"}, {"seam_position", "rear"},
        {"internal_seam_offset", "0"}};
    return {
        {"tube", round_wall(10., 7., 1.2), {}},
        {"thin wall with a hole", round_wall(11.29, 10., 1.2), thin},
        {"small loops", finned_plate(), {{"continuous_route_small_loops", "crossing"}}},
        {"two perimeters", make_cylinder(10., 1.2), {{"perimeters", "2"}}},
        {"overhang", part_mesh(Test::TestMesh::overhang, 2.), {}},
        // Its support stands 0.8 mm off the walls: clear of the nozzle at the default margin, not at a wide one.
        {"supported overhang", part_mesh(Test::TestMesh::overhang, 2.),
            {{"support_material", "1"}, {"support_material_xy_spacing", "0.8"}}},
        {"join without infill", round_wall(15., 13.3, 1.2),
            {{"perimeter_generator", "classic"}, {"seam_position", "rear"}, {"continuous_route_join_at_infill", "1"},
                {"continuous_route_seam_without_infill", "nozzle_arrival"}}},
        {"join at infill", make_cylinder(10., 1.2),
            {{"fill_density", "20%"}, {"solid_infill_below_area", "0"}, {"seam_position", "rear"},
                {"continuous_route_join_at_infill", "1"}}},
        {"join, infill off the wall", make_cylinder(10., 1.2),
            {{"fill_density", "20%"}, {"solid_infill_below_area", "0"}, {"top_solid_layers", "0"},
                {"fill_pattern", "archimedeanchords"}, {"infill_overlap", "-0.4"}, {"seam_position", "rear"},
                {"continuous_route_join_at_infill", "1"}}},
        {"held over a step", stepped_cylinder(), held_without_infill},
        {"join, spiral infill", make_cylinder(10., 1.2),
            {{"fill_density", "20%"}, {"solid_infill_below_area", "0"}, {"top_solid_layers", "0"},
                {"fill_pattern", "archimedeanchords"}, {"seam_position", "rear"},
                {"continuous_route_join_at_infill", "1"}}},
        {"short links", make_cylinder(10., 1.2), {{"perimeters", "2"}, {"continuous_route_link_length", "4"}}},
        {"notched square", notched_square(), {{"seam_position", "rear"}}},
        {"leaning cylinder", leaning_cylinder(), {{"perimeters", "2"}}},
    };
}

const std::map<std::string, Items> sweep_routes{
    {"half_loops", {{"continuous_route", "half_loops"}}},
    {"one_crossing", {{"continuous_route", "one_crossing"}}},
    {"half_height", {{"continuous_route", "half_height"}}},
    {"half_height_half_loops", {{"continuous_route", "half_height_half_loops"}}},
    {"crossing order", {{"continuous_route", "half_height"}, {"continuous_route_thin_wall_order", "crossing"}}},
};

// What a sliced part shows.
struct Facts
{
    // Moves of the G-code: without plastic where an E is written, taking plastic back, not a number, below the lower
    // half of their layer. Moves of the paths of the routes which go against their wall.
    std::size_t no_e{}, negative{}, not_a_number{}, below{}, backwards{};
    // Layers: with a route, with a wall printed normally or a thin wall with the hole last, with material too close.
    std::size_t routed{}, refused{}, too_close{};
    // Small loops which a path takes along.
    std::size_t joined{};
    std::string body;
};

// The moves of the path of a route which go against the way of its walls.
std::size_t moves_backwards(const Route &route)
{
    using Segments = std::vector<std::pair<Vec2d, Vec2d>>;
    const auto add = [](Segments &segments, const ExtrusionLoop &loop) {
        Polygon polygon{loop.polygon()};
        polygon.make_counter_clockwise();
        for (std::size_t i = 0; i < polygon.points.size(); ++i)
            segments.emplace_back(
                unscaled(polygon.points[i]), unscaled(polygon.points[(i + 1) % polygon.points.size()]));
    };
    Segments walls, small;
    for (const ExtrusionLoop *member : route.members)
        add(walls, *member);
    for (const ExtrusionLoop *loop : route.joined)
        add(small, *loop);

    std::vector<Vec2d> points;
    for (const GCode::SmoothPathElement &element : route.path)
        for (const Geometry::ArcWelder::Segment &segment : element.path)
            points.emplace_back(unscaled(segment.point));

    const auto distance = [](const Vec2d &at, const std::pair<Vec2d, Vec2d> &segment) {
        const Vec2d side{segment.second - segment.first};
        const double u{side.squaredNorm() > 0. ?
                std::clamp((at - segment.first).dot(side) / side.squaredNorm(), 0., 1.) : 0.};
        return (segment.first + u * side - at).norm();
    };
    std::vector<double> cosines;
    double forwards{0.}, backwards{0.};
    for (std::size_t i = 1; i < points.size(); ++i) {
        const Vec2d along{points[i] - points[i - 1]};
        if (along.norm() < 0.05)
            continue;
        const Vec2d middle{(points[i - 1] + points[i]) / 2.};
        double cosine{0.}, nearest{1e9};
        for (const auto &segment : walls)
            if (const double d{distance(middle, segment)}; d < nearest) {
                nearest = d;
                cosine = along.normalized().dot((segment.second - segment.first).normalized());
            }
        // Beside two lines closer than a bead, or on a small loop, which runs either way, the nearest says nothing.
        for (const auto *segments : {&walls, &small})
            for (const auto &segment : *segments) {
                if (cosine >= 0.)
                    break;
                double with_it{along.normalized().dot((segment.second - segment.first).normalized())};
                if (segments == &small)
                    with_it = std::abs(with_it);
                if (with_it > 0.9 && distance(middle, segment) < 0.6)
                    cosine = with_it;
            }
        (cosine > 0. ? forwards : backwards) += along.norm();
        cosines.push_back(cosine);
    }
    const double sense{forwards >= backwards ? 1. : -1.};
    return std::size_t(std::count_if(
        cosines.begin(), cosines.end(), [sense](const double c) { return sense * c < -0.5; }));
}

Facts facts_of(const Items &items, const TriangleMesh &mesh)
{
    Items all{{"arc_fitting", "disabled"}, {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"},
        {"min_layer_height", "0.05"}};
    all.insert(all.end(), items.begin(), items.end());
    const auto sliced{RouteTest::slice_mesh(config_with(all), mesh)};
    const Print &print{sliced->print};
    const PrintObject &object{*print.objects().front()};
    Facts facts;
    facts.body = RouteTest::body_of(sliced->gcode);

    std::istringstream stream{facts.body};
    for (std::string text; std::getline(stream, text);) {
        if (text.rfind("G1 ", 0) != 0 && text.rfind("G0 ", 0) != 0)
            continue;
        const std::string move{text.substr(0, text.find(';'))};
        facts.not_a_number += move.find("nan") != std::string::npos || move.find("inf") != std::string::npos;
        const std::size_t e{move.find(" E")};
        if (e != std::string::npos && (move.find(" X") != std::string::npos || move.find(" Y") != std::string::npos)) {
            const double amount{std::stod(move.substr(e + 2))};
            facts.no_e += amount == 0.;
            facts.negative += amount < 0.;
        }
    }
    for (const RouteTest::GcodeLine &line : RouteTest::parse(sliced->gcode))
        if (line.layer >= 0 && line.kind == RouteTest::MoveKind::Extrusion && RouteTest::is_wall(line)) {
            const Layer &layer{*object.layers()[line.layer]};
            facts.below += line.z < layer.print_z - layer.height / 2. - 1e-3;
        }

    const RouteTest::Planned planned{print};
    for (const Layer *layer : object.layers()) {
        std::set<const Route *> routes;
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *island : region->perimeters().entities)
                if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(island)})
                    for (const ExtrusionEntity *entity : collection->entities)
                        if (const Route *route{planned.planner.find(entity)})
                            routes.insert(route);
        for (const Route *route : routes)
            facts.backwards += moves_backwards(*route);
    }
    const auto &report{RouteTest::only_report(planned.planner, &object)};
    facts.routed = report.routed_layers;
    facts.too_close = report.too_close_layers;
    facts.joined = report.joined_loops;
    for (const auto &[reason, of] : report.normal)
        facts.refused += of.first;
    for (const auto &[cause, of] : report.hole_last)
        facts.refused += of.layers;
    return facts;
}

// Nothing is worse than at the defaults.
void check_no_worse(const Facts &changed, const Facts &plain)
{
    CHECK(changed.no_e <= plain.no_e);
    CHECK(changed.negative <= plain.negative);
    CHECK(changed.not_a_number == 0);
    CHECK(changed.below <= plain.below);
    CHECK(changed.backwards <= plain.backwards);
    // No route of the defaults is dropped without a counted reason.
    CHECK((changed.routed >= plain.routed || changed.refused > plain.refused));
}

Items joined_items(std::initializer_list<const Items *> all)
{
    Items result;
    for (const Items *items : all)
        result.insert(result.end(), items->begin(), items->end());
    return result;
}

} // namespace

TEST_CASE("Every fine tuning key gives a valid print at both ends of its range", "[Routes][Tuning][Sweep]")
{
    const std::vector<SweepPart> parts{sweep_parts()};
    const auto part = [&parts](const std::string &name) -> const SweepPart & {
        return *std::find_if(parts.begin(), parts.end(), [&name](const SweepPart &p) { return p.name == name; });
    };
    std::map<std::pair<std::string, std::string>, Facts> at_defaults;
    const auto defaults_of = [&](const std::string &route, const std::string &name) -> const Facts & {
        const auto found{at_defaults.find({route, name})};
        if (found != at_defaults.end())
            return found->second;
        const SweepPart &of{part(name)};
        return at_defaults.emplace(std::pair{route, name},
            facts_of(joined_items({&of.items, &sweep_routes.at(route)}), of.mesh)).first->second;
    };

    using Names = std::vector<std::string>;
    const Names all{"half_loops", "one_crossing", "half_height", "half_height_half_loops", "crossing order"};
    const Names linked{"one_crossing", "half_height", "half_height_half_loops", "crossing order"};
    const Names halves{"half_height", "half_height_half_loops", "crossing order"};
    const Names half_height{"half_height", "half_height_half_loops"};
    const Names crossing{"crossing order"};

    struct Swept
    {
        std::string key, least, most;
        Names routes, parts;
    };
    const Names tube_thin{"tube", "thin wall with a hole"};
    const std::vector<Swept> swept{
        {"joint_lag", "0", "2", linked, {"tube", "thin wall with a hole", "two perimeters"}},
        {"joint_lag_inner", "0", "2", linked, {"tube", "two perimeters"}},
        {"joint_lag_hole", "0", "2", linked, tube_thin},
        {"fade_lag", "0", "2", halves, tube_thin},
        {"joint_extra_flow", "0%", "20%", linked, tube_thin},
        {"last_step_lag", "0", "2", half_height, {"two perimeters", "tube"}},
        {"last_step_bead_lag", "0", "2", half_height, {"two perimeters", "tube"}},
        {"last_step_extra_flow", "0%", "20%", half_height, {"two perimeters", "tube"}},
        {"last_step_behind_extra_flow", "0%", "20%", half_height, {"two perimeters", "tube", "short links"}},
        {"face_end_flow", "0.5%", "50%", half_height, {"thin wall with a hole"}},
        {"face_end_outside", "0", "0.3", half_height, {"thin wall with a hole"}},
        {"face_end_retreat", "0.5", "10", half_height, {"thin wall with a hole"}},
        {"thread_flow", "0.5%", "10%", all, {"thin wall with a hole", "small loops"}},
        {"ramp_step", "0.1", "1", halves, tube_thin},
        {"link_step", "0.15", "1", all, tube_thin},
        {"flat_after_ramp", "0.15", "5", halves, tube_thin},
        {"late_step", "0", "5", half_height, {"tube", "notched square"}},
        {"max_overhang_length", "0", "20", all, {"overhang", "leaning cylinder"}},
        {"join_reach", "0.5", "5", half_height, {"join at infill", "join, infill off the wall", "join, spiral infill"}},
        {"join_min_gain", "0", "50", half_height, {"join without infill"}},
        {"seam_below_reach", "0.5", "50", half_height, {"held over a step"}},
        {"crossing_extra_flow", "0%", "20%", crossing, {"thin wall with a hole"}},
        {"crossing_fade_lag", "0", "2", crossing, {"thin wall with a hole"}},
        {"crossing_back_lag", "0", "2", crossing, {"thin wall with a hole"}},
        {"crossing_descent", "10.7", "50", crossing, {"thin wall with a hole"}},
    };
    // The three numbers of the climb inside a thin wall act with that method only: their ends are tried in
    // test_inside_export.cpp.
    constexpr std::size_t SweptElsewhere{3};
    REQUIRE(swept.size() + SweptElsewhere == route_tuning_keys().size());

    for (const Swept &s : swept) {
        const std::string key{"continuous_route_" + s.key};
        std::string acts;
        // The three fixtures of the matrix of the routes, and those on which this key is to be seen.
        Names of_key{"tube", "thin wall with a hole", "small loops"};
        for (const std::string &name : s.parts)
            if (std::find(of_key.begin(), of_key.end(), name) == of_key.end())
                of_key.push_back(name);
        for (const std::string &route : s.routes)
            for (const std::string &name : of_key) {
                const Facts &plain{defaults_of(route, name)};
                for (const std::string &value : {s.least, s.most}) {
                    INFO(key << " = " << value << ", " << route << ", " << name);
                    const SweepPart &of{part(name)};
                    const Items changed_key{{key, value}};
                    const Facts changed{
                        facts_of(joined_items({&of.items, &sweep_routes.at(route), &changed_key}), of.mesh)};
                    check_no_worse(changed, plain);
                    CHECK(changed.too_close <= plain.too_close);
                    if (changed.body != plain.body && acts.find(name + ", " + route) == std::string::npos)
                        acts += " [" + name + ", " + route + "]";
                }
            }
        INFO(key);
        CHECK_FALSE(acts.empty());
        std::printf("%s acts on:%s\n", key.c_str(), acts.c_str());
    }

    // No fixture stands idle: a route takes walls of each, and takes the small loops along.
    for (const SweepPart &of : parts) {
        INFO(of.name);
        CHECK(defaults_of("half_height", of.name).routed > 0);
    }
    CHECK(defaults_of("half_height", "small loops").joined > 0);

    // The thinnest thread in the shortest pieces and thin layers: no move rounds to no plastic.
    for (const std::string layers : {"0.1", "0.07"})
        for (const std::string &route : all)
            for (const std::string name : {"tube", "thin wall with a hole", "small loops"}) {
                INFO("the finest thread, layers of " << layers << ", " << route << ", " << name);
                const SweepPart &of{part(name)};
                const Items thin{{"layer_height", layers}};
                const Items finest{{"layer_height", layers}, {"continuous_route_thread_flow", "0.5%"},
                    {"continuous_route_link_step", "0.15"}, {"continuous_route_ramp_step", "0.1"}};
                const Facts plain{facts_of(joined_items({&of.items, &sweep_routes.at(route), &thin}), of.mesh)};
                const Facts changed{facts_of(joined_items({&of.items, &sweep_routes.at(route), &finest}), of.mesh)};
                check_no_worse(changed, plain);
            }

    // The margin: more of it finds more that is too close.
    for (const std::string &route : all)
        for (const SweepPart &of : parts) {
            const Facts &plain{defaults_of(route, of.name)};
            std::size_t too_close_before{0};
            for (const std::string value : {"0.05", "0.1", "0.5", "1"}) {
                INFO("nozzle_flat_margin = " << value << ", " << route << ", " << of.name);
                const Items margin{{"nozzle_flat_margin", value}};
                const Facts changed{facts_of(joined_items({&of.items, &sweep_routes.at(route), &margin}), of.mesh)};
                check_no_worse(changed, plain);
                CHECK(changed.too_close >= too_close_before);
                too_close_before = changed.too_close;
            }
            if (of.name == "supported overhang" && route == "half_height") {
                INFO("the count does rise with the margin");
                CHECK(too_close_before > plain.too_close);
            }
        }
}

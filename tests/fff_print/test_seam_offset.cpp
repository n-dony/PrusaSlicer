// Internal seam offset: settings, placement of a point on a loop and plan of one level. Pure geometry.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

#include "libslic3r/GCode/SeamOffset.hpp"

using namespace Slic3r;
using namespace Slic3r::Seams::Offset;
using Catch::Approx;

namespace {

using Distancer = AABBTreeLines::LinesDistancer<Linef>;

Linesf closed_chain(const std::vector<Vec2d> &points)
{
    Linesf lines;
    for (std::size_t i = 0; i < points.size(); ++i)
        lines.emplace_back(points[i], points[(i + 1) % points.size()]);
    return lines;
}

// 10 x 10 mm, counter-clockwise, starting at the origin. Lines: bottom, right, top, left.
std::vector<Vec2d> square_ccw() { return {{0., 0.}, {10., 0.}, {10., 10.}, {0., 10.}}; }

std::vector<Vec2d> circle_ccw(const double radius, const int segments)
{
    std::vector<Vec2d> points;
    for (int i = 0; i < segments; ++i) {
        const double angle{2. * PI * i / segments};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return points;
}

std::vector<Vec2d> reversed(std::vector<Vec2d> points)
{
    std::reverse(points.begin(), points.end());
    return points;
}

double length_of(const Linesf &lines)
{
    double length{0.};
    for (const Linef &line : lines)
        length += (line.b - line.a).norm();
    return length;
}

void check_point(const Vec2d &actual, const Vec2d &expected)
{
    INFO("actual (" << actual.x() << ", " << actual.y() << "), expected (" << expected.x() << ", " << expected.y() << ")");
    CHECK((actual - expected).norm() < 1e-6);
}

// The reported line must hold the reported point.
void check_on_line(const Distancer &loop, const LoopPoint &at)
{
    REQUIRE(at.line_index < loop.get_lines().size());
    const Linef &line{loop.get_line(at.line_index)};
    const Vec2d direction{line.b - line.a};
    const double t{std::clamp((at.point - line.a).dot(direction) / direction.squaredNorm(), 0., 1.)};
    INFO("line " << at.line_index << ", point (" << at.point.x() << ", " << at.point.y() << ")");
    CHECK((line.a + t * direction - at.point).norm() < 1e-6);
}

Settings offset_of(const double value, const bool percent)
{
    return Settings{value > 0., value, percent, isohAlternate};
}

ExtrusionLoop square_loop(const bool clockwise)
{
    Points points{
        Point::new_scale(0., 0.), Point::new_scale(10., 0.), Point::new_scale(10., 10.), Point::new_scale(0., 10.),
        Point::new_scale(0., 0.)
    };
    if (clockwise)
        std::reverse(points.begin(), points.end());
    return ExtrusionLoop{ExtrusionPath{
        Polyline{std::move(points)},
        ExtrusionAttributes{ExtrusionRole::Perimeter, ExtrusionFlow{0.1, 0.45f, 0.2f}}
    }};
}

} // namespace

TEST_CASE("Seam offset: settings from the object config", "[SeamOffset]")
{
    PrintObjectConfig config;
    config.internal_seam_offset_holes.value = isohOpposite;

    config.internal_seam_offset.value = 2.5;
    config.internal_seam_offset.percent = false;
    const Settings mm{Settings::from_config(config)};
    CHECK(mm.enabled);
    CHECK(mm.value == 2.5);
    CHECK_FALSE(mm.percent);
    CHECK(mm.holes == isohOpposite);
    CHECK(mm.length_on(40.) == Approx(2.5));

    config.internal_seam_offset.value = 25.;
    config.internal_seam_offset.percent = true;
    const Settings percent{Settings::from_config(config)};
    CHECK(percent.enabled);
    CHECK(percent.percent);
    CHECK(percent.length_on(40.) == Approx(10.));
    CHECK(percent.length_on(80.) == Approx(20.));
}

// Per-object overrides are not range-checked, so values outside the valid range reach the slicer.
TEST_CASE("Seam offset: out of range values are handled", "[SeamOffset]")
{
    PrintObjectConfig config;

    for (const auto &[value, percent] : std::vector<std::pair<double, bool>>{{0., false}, {0., true}, {-1., false}, {-1., true}}) {
        config.internal_seam_offset.value = value;
        config.internal_seam_offset.percent = percent;
        const Settings settings{Settings::from_config(config)};
        INFO("value " << value << ", percent " << percent);
        CHECK_FALSE(settings.enabled);
        CHECK(settings.length_on(40.) == 0.);
    }

    // A percentage of 100 or more is off, like a negative value.
    for (const double value : {100., 150., 325.}) {
        config.internal_seam_offset.value = value;
        config.internal_seam_offset.percent = true;
        const Settings settings{Settings::from_config(config)};
        INFO("value " << value << " %");
        CHECK_FALSE(settings.enabled);
        CHECK(settings.length_on(40.) == 0.);
    }
    CHECK(offset_of(99., true).length_on(40.) == Approx(39.6));

    // A length in mm is not limited; the walk along the loop wraps it.
    for (const double value : {100., 150.}) {
        config.internal_seam_offset.value = value;
        config.internal_seam_offset.percent = false;
        const Settings settings{Settings::from_config(config)};
        INFO("value " << value << " mm");
        CHECK(settings.enabled);
        CHECK(settings.length_on(40.) == Approx(value));
    }
}

TEST_CASE("Seam offset: arc 0 is the projection of the reference", "[SeamOffset]")
{
    const Distancer square{closed_chain(square_ccw())};
    for (const bool flipped : {false, true}) {
        INFO("flipped " << flipped);
        const LoopPoint at{place_on_loop(square, {4., -3.}, 0., flipped)};
        check_point(at.point, {4., 0.});
        CHECK(at.line_index == 0);
        const LoopPoint inside{place_on_loop(square, {9., 6.}, 0., flipped)};
        check_point(inside.point, {10., 6.});
        CHECK(inside.line_index == 1);
    }
}

TEST_CASE("Seam offset: half of the loop is the opposite point", "[SeamOffset]")
{
    const Linesf square_lines{closed_chain(square_ccw())};
    const Distancer square{square_lines};
    const Linesf circle_lines{closed_chain(circle_ccw(10., 360))};
    const Distancer circle{circle_lines};
    const double square_half{offset_of(50., true).length_on(length_of(square_lines))};
    const double circle_half{offset_of(50., true).length_on(length_of(circle_lines))};

    for (const bool flipped : {false, true}) {
        INFO("flipped " << flipped);
        const LoopPoint on_square{place_on_loop(square, {3., 0.}, square_half, flipped)};
        check_point(on_square.point, {7., 10.});
        CHECK(on_square.line_index == 2);
        check_on_line(square, on_square);

        const LoopPoint on_circle{place_on_loop(circle, {10., 0.}, circle_half, flipped)};
        check_point(on_circle.point, {-10., 0.});
        check_on_line(circle, on_circle);
    }
}

TEST_CASE("Seam offset: the offset follows the print direction, not the stored order", "[SeamOffset]")
{
    const Linesf ccw_lines{closed_chain(square_ccw())};
    const Distancer ccw{ccw_lines};
    const Distancer cw{closed_chain(reversed(square_ccw()))};
    const double quarter{offset_of(25., true).length_on(length_of(ccw_lines))};

    // Counter-clockwise printing on both: the clockwise stored loop is printed reversed.
    const LoopPoint stored_ccw{place_on_loop(ccw, {3., -1.}, quarter, false)};
    const LoopPoint stored_cw{place_on_loop(cw, {3., -1.}, quarter, true)};
    check_point(stored_ccw.point, {10., 3.});
    check_point(stored_cw.point, {10., 3.});
    check_on_line(ccw, stored_ccw);
    check_on_line(cw, stored_cw);

    // And clockwise printing goes the other way round.
    check_point(place_on_loop(ccw, {3., -1.}, quarter, true).point, {0., 7.});
    check_point(place_on_loop(cw, {3., -1.}, quarter, false).point, {0., 7.});

    const Linesf circle_lines{closed_chain(circle_ccw(10., 360))};
    const Distancer circle{circle_lines};
    const Distancer circle_reversed{closed_chain(reversed(circle_ccw(10., 360)))};
    const double circle_quarter{offset_of(25., true).length_on(length_of(circle_lines))};
    check_point(place_on_loop(circle, {10., 0.}, circle_quarter, false).point, {0., 10.});
    check_point(place_on_loop(circle_reversed, {10., 0.}, circle_quarter, true).point, {0., 10.});
}

TEST_CASE("Seam offset: millimetres and percent agree", "[SeamOffset]")
{
    const Linesf lines{closed_chain(square_ccw())};
    const Distancer square{lines};
    const double length{length_of(lines)};
    for (const bool flipped : {false, true}) {
        INFO("flipped " << flipped);
        const LoopPoint mm{place_on_loop(square, {3., 0.}, offset_of(14., false).length_on(length), flipped)};
        const LoopPoint percent{place_on_loop(square, {3., 0.}, offset_of(35., true).length_on(length), flipped)};
        check_point(mm.point, flipped ? Vec2d{1., 10.} : Vec2d{10., 7.});
        check_point(percent.point, mm.point);
        CHECK(percent.line_index == mm.line_index);
    }
}

TEST_CASE("Seam offset: an arc longer than the loop wraps", "[SeamOffset]")
{
    const Distancer square{closed_chain(square_ccw())};

    const LoopPoint forward{place_on_loop(square, {3., 0.}, 3. * 40. + 12., false)};
    check_point(forward.point, {10., 5.});
    CHECK(forward.line_index == 1);

    const LoopPoint backward{place_on_loop(square, {3., 0.}, 3. * 40. + 12., true)};
    check_point(backward.point, {0., 9.});
    CHECK(backward.line_index == 3);

    check_point(place_on_loop(square, {3., 0.}, 40., false).point, {3., 0.});
}

TEST_CASE("Seam offset: reference at a corner", "[SeamOffset]")
{
    const Distancer square{closed_chain(square_ccw())};

    // Outside the corner (10, 10): both adjacent lines hold the projection.
    const LoopPoint corner{place_on_loop(square, {12., 12.}, 0., false)};
    check_point(corner.point, {10., 10.});
    check_on_line(square, corner);

    const LoopPoint forward{place_on_loop(square, {12., 12.}, 4., false)};
    check_point(forward.point, {6., 10.});
    CHECK(forward.line_index == 2);

    const LoopPoint backward{place_on_loop(square, {12., 12.}, 4., true)};
    check_point(backward.point, {10., 6.});
    CHECK(backward.line_index == 1);

    // The first stored vertex, where the chain closes.
    check_point(place_on_loop(square, {-1., -1.}, 4., false).point, {4., 0.});
    check_point(place_on_loop(square, {-1., -1.}, 4., true).point, {0., 4.});
}

TEST_CASE("Seam offset: loops printed against their stored order", "[SeamOffset]")
{
    const ExtrusionLoop contour{square_loop(false)};
    const ExtrusionLoop hole{square_loop(true)};
    REQUIRE(contour.is_counter_clockwise());
    REQUIRE(hole.is_clockwise());

    CHECK_FALSE(prints_reversed(contour, false));
    CHECK(prints_reversed(hole, false));
    CHECK(prints_reversed(contour, true));
    CHECK_FALSE(prints_reversed(hole, true));
}

namespace {

// Spacing of neighbouring beads in the synthetic walls, and their width.
constexpr double bead_width{0.45};
constexpr double bead_spacing{0.42};

struct BeadSpec
{
    bool external{false};
    bool contour_side{true};
    std::size_t perimeter_index{0};
};

// A bead of one path covering the layer 0 to 0.2 mm. `points` are in stored order.
Bead make_bead(const std::vector<Vec2d> &points, const BeadSpec &spec, const bool closed = true)
{
    static const ExtrusionLoop loop;
    Linesf lines{closed_chain(points)};
    if (!closed)
        lines.pop_back();

    Bead bead;
    bead.loop = closed ? &loop : nullptr;
    bead.length = length_of(lines);
    bead.span_of_line.assign(lines.size(), 0);
    bead.lines = Distancer{std::move(lines)};
    bead.spans = {{bead_width, 0., 0.2, false}};
    bead.external = spec.external;
    bead.contour_side = spec.contour_side;
    bead.perimeter_index = spec.perimeter_index;
    // Counter-clockwise printing: the hole side is stored clockwise and printed reversed.
    bead.flipped = !spec.contour_side;
    return bead;
}

// A circle stored as its wall side is stored, starting at angle 0.
Bead circle_bead(const double radius, const BeadSpec &spec, const Vec2d &center = Vec2d::Zero(), const bool closed = true)
{
    std::vector<Vec2d> points{circle_ccw(radius, 720)};
    if (!spec.contour_side)
        std::reverse(points.begin() + 1, points.end());
    for (Vec2d &point : points)
        point += center;
    return make_bead(points, spec, closed);
}

BeadSpec contour_external() { return {true, true, 0}; }
BeadSpec hole_external() { return {true, false, 0}; }
BeadSpec contour_internal(const std::size_t index) { return {false, true, index}; }
BeadSpec hole_internal(const std::size_t index) { return {false, false, index}; }

// The point of a circle at `turns` of a full counter-clockwise turn.
Vec2d on_circle(const double radius, const double turns, const Vec2d &center = Vec2d::Zero())
{
    return center + radius * Vec2d{std::cos(2. * PI * turns), std::sin(2. * PI * turns)};
}

// Turns between 0 and 1.
double turns_of(const Vec2d &point, const Vec2d &center = Vec2d::Zero())
{
    const Vec2d v{point - center};
    const double turns{std::atan2(v.y(), v.x()) / (2. * PI)};
    return turns < 0. ? turns + 1. : turns;
}

void check_turns(const Vec2d &point, const double expected, const Vec2d &center = Vec2d::Zero())
{
    const double actual{turns_of(point, center)};
    INFO("point at " << actual << " turns, expected " << expected);
    CHECK(std::abs(std::remainder(actual - expected, 1.)) < 1e-3);
}

constexpr double outer_radius{20.};

// A ring wall with no infill: contour external, `internals` internal beads, hole external.
// The internals nearer the hole belong to the hole side.
std::vector<Bead> thin_wall(const std::size_t internals)
{
    std::vector<Bead> beads{circle_bead(outer_radius, contour_external())};
    for (std::size_t i{1}; i <= internals; ++i) {
        const BeadSpec spec{
            i <= (internals + 1) / 2 ? contour_internal(i) : hole_internal(internals + 1 - i)
        };
        beads.push_back(circle_bead(outer_radius - i * bead_spacing, spec));
    }
    beads.push_back(circle_bead(outer_radius - (internals + 1) * bead_spacing, hole_external()));
    return beads;
}

Settings settings_of(const double value, const bool percent, const InternalSeamOffsetHoles holes = isohAlternate)
{
    return Settings{true, value, percent, holes};
}

const Placement *placement_of(const LevelPlan &plan, const std::size_t bead)
{
    const Placement *found{nullptr};
    for (const Placement &placement : plan.placements)
        if (placement.bead == bead) {
            CHECK(found == nullptr); // one start per loop
            found = &placement;
        }
    return found;
}

const Placement &require_placement(const LevelPlan &plan, const std::size_t bead)
{
    INFO("bead " << bead);
    const Placement *placement{placement_of(plan, bead)};
    REQUIRE(placement != nullptr);
    return *placement;
}

LevelPlan plan_layer(const std::vector<Bead> &beads, const std::map<std::size_t, ExternalSeam> &externals, const Settings &settings)
{
    return plan_level(beads, externals, 0., 0.2, settings);
}

std::vector<std::size_t> walk_layer(const std::vector<Bead> &beads, const Vec2d &seam)
{
    return walk_wall(beads, 0, seam, 0., 0.2);
}

using Walk = std::vector<std::size_t>;

} // namespace

TEST_CASE("Seam offset: the walk crosses a thin wall", "[SeamOffset][Level]")
{
    for (std::size_t internals{0}; internals <= 4; ++internals) {
        INFO("internals " << internals);
        Walk expected(internals + 2);
        std::iota(expected.begin(), expected.end(), std::size_t{0});
        CHECK(walk_layer(thin_wall(internals), {outer_radius, 0.}) == expected);
    }
}

TEST_CASE("Seam offset: the walk ends on an external, at infill, and stays in its slice and level", "[SeamOffset][Level]")
{
    const Vec2d seam{outer_radius, 0.};

    // A bead touching the hole external from behind is not part of this wall.
    std::vector<Bead> beyond{thin_wall(0)};
    beyond.push_back(circle_bead(outer_radius - 2. * bead_spacing, hole_internal(1)));
    CHECK(walk_layer(beyond, seam) == Walk{0, 1});

    // Infill behind the internal.
    const std::vector<Bead> infill{
        circle_bead(outer_radius, contour_external()), circle_bead(outer_radius - bead_spacing, contour_internal(1)),
        circle_bead(outer_radius - 5., hole_external())
    };
    CHECK(walk_layer(infill, seam) == Walk{0, 1});

    std::vector<Bead> other_slice{thin_wall(1)};
    other_slice[1].slice_index = 1;
    CHECK(walk_layer(other_slice, seam) == Walk{0});

    // A bead which only touches the level from above is not in the wall.
    std::vector<Bead> other_level{thin_wall(1)};
    other_level[1].spans = {{bead_width, 0.2, 0.4, false}};
    CHECK(walk_layer(other_level, seam) == Walk{0});
}

TEST_CASE("Seam offset: the walk counts a partly combined wall line once", "[SeamOffset][Level]")
{
    // Arc coverage leaves this layer's own half of a line and adds the combined half of an upper layer,
    // moved by part of a width. A closed internal and the hole lie behind them.
    const double first{outer_radius - bead_spacing};
    const std::vector<Vec2d> upper{circle_ccw(first + 0.09, 720)};
    const std::vector<Vec2d> own{circle_ccw(first, 720)};
    std::vector<Vec2d> own_half(own.begin() + 360, own.end());
    own_half.push_back(own.front());
    std::vector<Bead> beads{
        circle_bead(outer_radius, contour_external()),
        make_bead(own_half, contour_internal(1), false),
        make_bead({upper.begin(), upper.begin() + 361}, contour_internal(1), false),
        circle_bead(outer_radius - 2. * bead_spacing, contour_internal(2)),
        circle_bead(outer_radius - 3. * bead_spacing, hole_external()),
    };
    beads[2].on_this_layer = false;
    beads[2].spans = {{bead_width, 0., 0.4, false}};

    // On the combined half, on the own half and at the joint.
    for (const double turns : {0.01, -0.01, 0.002, 0.}) {
        INFO("seam at " << turns << " turns");
        const Vec2d seam{on_circle(outer_radius, turns)};
        const Walk walk{walk_layer(beads, seam)};
        REQUIRE(walk.size() == 4);
        CHECK((walk[1] == 1 || walk[1] == 2));
        CHECK(walk[2] == 3);
        CHECK(walk[3] == 4);

        const LevelPlan plan{plan_layer(beads, {{0, {seam, false}}}, settings_of(50., true))};
        check_turns(require_placement(plan, 3).at.point, turns);
        check_turns(require_placement(plan, 4).at.point, turns + 0.5);
    }
}

TEST_CASE("Seam offset: targets through a thin wall", "[SeamOffset][Level]")
{
    const Vec2d seam{outer_radius, 0.};
    for (std::size_t internals{0}; internals <= 4; ++internals) {
        const std::vector<Bead> beads{thin_wall(internals)};
        const std::size_t hole{internals + 1};
        for (const InternalSeamOffsetHoles holes : {isohAlternate, isohSame, isohOpposite}) {
            for (const auto &[value, percent] : std::vector<std::pair<double, bool>>{{50., true}, {25., true}, {5., false}}) {
                INFO("internals " << internals << ", holes " << holes << ", offset " << value << (percent ? " %" : " mm"));
                const Settings settings{settings_of(value, percent, holes)};
                const LevelPlan plan{plan_layer(beads, {{0, {seam, false}}, {hole, {on_circle(outer_radius, 0.3), false}}}, settings)};
                REQUIRE(plan.placements.size() == beads.size());

                const Placement &contour{require_placement(plan, 0)};
                CHECK(contour.keep_method_seam);
                check_turns(contour.at.point, 0.);

                // Offset of the loop being placed, in turns.
                const auto offset_turns = [&](const std::size_t k) {
                    return percent ? value / 100. : value / beads[k].length;
                };
                const auto expected_turns = [&](const std::size_t k) {
                    if (k == hole && holes == isohSame)
                        return 0.;
                    if (k == hole && holes == isohOpposite)
                        return 0.5;
                    return k % 2 == 1 ? offset_turns(k) : 0.;
                };
                for (std::size_t k{1}; k <= hole; ++k) {
                    INFO("position " << k);
                    const Placement &placement{require_placement(plan, k)};
                    CHECK_FALSE(placement.keep_method_seam);
                    check_turns(placement.at.point, expected_turns(k));
                    check_on_line(beads[k].lines, placement.at);
                    if (holes == isohAlternate)
                        CHECK(std::abs(std::remainder(
                            turns_of(placement.at.point) - turns_of(require_placement(plan, k - 1).at.point), 1.
                        )) > 0.02);
                }

                const bool conflict{
                    (holes == isohSame && internals % 2 == 0)
                    || (holes == isohOpposite && internals % 2 == 1 && percent && value == 50.)
                };
                CHECK(plan.hole_choice_conflict == conflict);
            }
        }
    }
}

TEST_CASE("Seam offset: the offset follows the print direction through the wall", "[SeamOffset][Level]")
{
    // Clockwise printing: every bead of the wall the other way round.
    std::vector<Bead> beads{thin_wall(1)};
    for (Bead &bead : beads)
        bead.flipped = !bead.flipped;
    const LevelPlan plan{plan_layer(beads, {{0, {{outer_radius, 0.}, false}}}, settings_of(25., true))};
    check_turns(require_placement(plan, 1).at.point, 0.75);
    check_turns(require_placement(plan, 2).at.point, 0.);
}

TEST_CASE("Seam offset: infill splits the wall into two groups", "[SeamOffset][Level]")
{
    const std::vector<Bead> beads{
        circle_bead(20., contour_external()),
        circle_bead(20. - bead_spacing, contour_internal(1)),
        circle_bead(20. - 2. * bead_spacing, contour_internal(2)),
        circle_bead(15. + 2. * bead_spacing, hole_internal(2)),
        circle_bead(15. + bead_spacing, hole_internal(1)),
        circle_bead(15., hole_external()),
    };
    CHECK(walk_layer(beads, {20., 0.}) == Walk{0, 1, 2});

    for (const InternalSeamOffsetHoles holes : {isohAlternate, isohSame, isohOpposite}) {
        INFO("holes " << holes);
        const LevelPlan plan{plan_layer(
            beads, {{0, {{20., 0.}, false}}, {5, {on_circle(15., 0.25), false}}}, settings_of(25., true, holes)
        )};
        REQUIRE(plan.placements.size() == beads.size());
        CHECK_FALSE(plan.hole_choice_conflict);
        CHECK(require_placement(plan, 0).keep_method_seam);
        CHECK(require_placement(plan, 5).keep_method_seam);
        check_turns(require_placement(plan, 0).at.point, 0.);
        check_turns(require_placement(plan, 1).at.point, 0.25);
        check_turns(require_placement(plan, 2).at.point, 0.);
        check_turns(require_placement(plan, 3).at.point, 0.25);
        check_turns(require_placement(plan, 4).at.point, 0.5);
        check_turns(require_placement(plan, 5).at.point, 0.25);
    }
}

TEST_CASE("Seam offset: on an uneven ring the case follows the side of the seam", "[SeamOffset][Level]")
{
    // The hole is moved towards angle 0: the two externals touch there and are far apart opposite.
    const Vec2d center{2. - bead_spacing, 0.};
    const std::vector<Bead> beads{
        circle_bead(20., contour_external()), circle_bead(18., hole_external(), center)
    };
    const ExternalSeam hole_seam{on_circle(18., 0.25, center), false};

    const LevelPlan thin{plan_layer(beads, {{0, {{20., 0.}, false}}, {1, hole_seam}}, settings_of(50., true))};
    CHECK_FALSE(require_placement(thin, 1).keep_method_seam);
    check_turns(require_placement(thin, 1).at.point, 0.5, center);

    const LevelPlan thick{plan_layer(beads, {{0, {{-20., 0.}, false}}, {1, hole_seam}}, settings_of(50., true))};
    CHECK(require_placement(thick, 1).keep_method_seam);
    check_turns(require_placement(thick, 1).at.point, 0.25, center);
}

TEST_CASE("Seam offset: a corner seam on a square wall", "[SeamOffset][Level]")
{
    // Spacing equal to the width: the way in from a corner is longer than the beads are apart.
    const auto square = [](const double inset, const BeadSpec &spec) {
        std::vector<Vec2d> points{{inset, inset}, {20. - inset, inset}, {20. - inset, 20. - inset}, {inset, 20. - inset}};
        if (!spec.contour_side)
            std::reverse(points.begin() + 1, points.end());
        return make_bead(points, spec);
    };
    const std::vector<Bead> beads{
        square(0., contour_external()), square(bead_width, contour_internal(1)), square(2. * bead_width, hole_external())
    };
    CHECK(walk_layer(beads, {0., 0.}) == Walk{0, 1, 2});

    const LevelPlan plan{plan_layer(beads, {{0, {{0., 0.}, false}}}, settings_of(50., true))};
    check_point(require_placement(plan, 1).at.point, {20. - bead_width, 20. - bead_width});
    check_point(require_placement(plan, 2).at.point, {2. * bead_width, 2. * bead_width});
}

TEST_CASE("Seam offset: a combined bead stored on an upper layer is counted, not placed", "[SeamOffset][Level]")
{
    const std::map<std::size_t, ExternalSeam> externals{{0, {{outer_radius, 0.}, false}}};
    for (const InternalSeamOffsetHoles holes : {isohAlternate, isohSame, isohOpposite}) {
        INFO("holes " << holes);
        const Settings settings{settings_of(50., true, holes)};
        const std::vector<Bead> present{thin_wall(1)};
        std::vector<Bead> upper{thin_wall(1)};
        upper[1].on_this_layer = false;
        upper[1].spans = {{bead_width, 0., 0.4, false}};

        CHECK(walk_layer(upper, {outer_radius, 0.}) == Walk{0, 1, 2});
        const LevelPlan with_present{plan_layer(present, externals, settings)};
        const LevelPlan with_upper{plan_layer(upper, externals, settings)};
        CHECK(placement_of(with_upper, 1) == nullptr);
        REQUIRE(with_upper.placements.size() == 2);
        check_point(require_placement(with_upper, 2).at.point, require_placement(with_present, 2).at.point);
        CHECK(with_upper.hole_choice_conflict == with_present.hole_choice_conflict);
        check_turns(require_placement(with_upper, 2).at.point, holes == isohOpposite ? 0.5 : 0.);
    }
}

TEST_CASE("Seam offset: an open bead is counted", "[SeamOffset][Level]")
{
    std::vector<Bead> beads{thin_wall(1)};
    beads[1] = circle_bead(outer_radius - bead_spacing, contour_internal(1), Vec2d::Zero(), false);
    REQUIRE(beads[1].loop == nullptr);

    const LevelPlan plan{plan_layer(beads, {{0, {{outer_radius, 0.}, false}}}, settings_of(50., true))};
    CHECK(placement_of(plan, 1) == nullptr);
    REQUIRE(plan.placements.size() == 2);
    // Position 2 in the wall: at the projection, not offset as without the open bead.
    check_turns(require_placement(plan, 2).at.point, 0.);
}

TEST_CASE("Seam offset: of two holes only the one behind the seam joins", "[SeamOffset][Level]")
{
    const auto rectangle = [](const double x0, const double y0, const double x1, const double y1, const BeadSpec &spec) {
        std::vector<Vec2d> points{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
        if (!spec.contour_side)
            std::reverse(points.begin() + 1, points.end());
        return make_bead(points, spec);
    };
    const std::vector<Bead> beads{
        rectangle(0., 0., 20., 10., contour_external()),
        rectangle(bead_spacing, bead_spacing, 9., 10. - bead_spacing, hole_external()),
        rectangle(11., bead_spacing, 20. - bead_spacing, 10. - bead_spacing, hole_external()),
    };
    CHECK(walk_layer(beads, {4., 0.}) == Walk{0, 1});

    const LevelPlan plan{plan_layer(
        beads, {{0, {{4., 0.}, false}}, {1, {{9., 5.}, false}}, {2, {{15., 10. - bead_spacing}, false}}},
        settings_of(2., false)
    )};
    REQUIRE(plan.placements.size() == 3);
    CHECK_FALSE(require_placement(plan, 1).keep_method_seam);
    check_point(require_placement(plan, 1).at.point, {6., bead_spacing});
    CHECK(require_placement(plan, 2).keep_method_seam);
    check_point(require_placement(plan, 2).at.point, {15., 10. - bead_spacing});
}

TEST_CASE("Seam offset: a painted hole keeps its seam", "[SeamOffset][Level]")
{
    const Vec2d center{Vec2d::Zero()};
    const std::vector<Bead> beads{thin_wall(1)};
    for (const InternalSeamOffsetHoles holes : {isohAlternate, isohSame, isohOpposite}) {
        INFO("holes " << holes);
        const LevelPlan plan{plan_layer(
            beads, {{0, {{outer_radius, 0.}, false}}, {2, {on_circle(outer_radius - 2. * bead_spacing, 0.3), true}}},
            settings_of(50., true, holes)
        )};
        CHECK_FALSE(plan.hole_choice_conflict);
        CHECK(require_placement(plan, 2).keep_method_seam);
        check_turns(require_placement(plan, 2).at.point, 0.3, center);
        // The internal is still counted from the contour's seam.
        check_turns(require_placement(plan, 1).at.point, 0.5);
    }
}

TEST_CASE("Seam offset: an internal outside the walks follows the closest external of its side", "[SeamOffset][Level]")
{
    const Vec2d left{-8., 0.}, right{8., 0.};
    const std::vector<Bead> beads{
        circle_bead(20., contour_external()),
        circle_bead(3., hole_external(), left),
        circle_bead(3., hole_external(), right),
        circle_bead(3. + bead_spacing, hole_internal(1), left),
        circle_bead(3. + bead_spacing, hole_internal(1), right),
    };
    const LevelPlan plan{plan_layer(
        beads,
        {{0, {{20., 0.}, false}}, {1, {on_circle(3., 0.125, left), false}}, {2, {on_circle(3., 0.75, right), false}}},
        settings_of(25., true)
    )};
    REQUIRE(plan.placements.size() == beads.size());
    check_turns(require_placement(plan, 3).at.point, 0.375, left);
    check_turns(require_placement(plan, 4).at.point, 0., right);
}

TEST_CASE("Seam offset: the reference of an internal is the final place of the external", "[SeamOffset][Level]")
{
    // The hole external is moved by the walk; a hole side internal away from the walk follows it.
    std::vector<Bead> beads{thin_wall(0)};
    beads.push_back(circle_bead(15., hole_internal(1)));
    const LevelPlan plan{plan_layer(
        beads, {{0, {{outer_radius, 0.}, false}}, {1, {on_circle(outer_radius - bead_spacing, 0.3), false}}},
        settings_of(25., true)
    )};
    check_turns(require_placement(plan, 1).at.point, 0.25);
    check_turns(require_placement(plan, 2).at.point, 0.5);
}

// As on layer 19 of the pot: pairs of first and second internals with no external perimeter of their own.
TEST_CASE("Seam offset: internals with no external of their own", "[SeamOffset][Level]")
{
    const Vec2d peg{-10., 0.};
    const std::map<std::size_t, ExternalSeam> externals{{0, {{40., 0.}, false}}};
    std::vector<Bead> beads{
        circle_bead(40., contour_external()),
        circle_bead(3.7, contour_internal(1), peg),
        circle_bead(3.7 - bead_spacing, contour_internal(2), peg),
    };
    CHECK(walk_layer(beads, {40., 0.}) == Walk{0});

    // Same slice and side: measured from the far external, by the perimeter index.
    const LevelPlan far{plan_layer(beads, externals, settings_of(25., true))};
    REQUIRE(far.placements.size() == 3);
    check_turns(require_placement(far, 1).at.point, 0.25, peg);
    check_turns(require_placement(far, 2).at.point, 0., peg);

    // No external of their side, or none in their slice: left out of the plan.
    std::vector<Bead> hole_side{beads};
    hole_side[1].contour_side = hole_side[2].contour_side = false;
    CHECK(plan_layer(hole_side, externals, settings_of(25., true)).placements.size() == 1);

    std::vector<Bead> other_slice{beads};
    other_slice[1].slice_index = other_slice[2].slice_index = 1;
    CHECK(plan_layer(other_slice, externals, settings_of(25., true)).placements.size() == 1);
}

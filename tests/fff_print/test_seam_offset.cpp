// Internal seam offset: settings and placement of a point on a loop. Pure geometry.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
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

// Continuous routes: points, flow and height.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/JoinedPath/JoinShape.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

constexpr double LayerHeight{0.15};
constexpr double Width{0.45};
const Shape DefaultShape{5., 0.75, 3., 0., 12.};

double spacing(const double width)
{
    return Flow::rounded_rectangle_extrusion_spacing(float(width), float(LayerHeight));
}

ExtrusionAttributes attributes(const double width, const ExtrusionRole role = ExtrusionRole::Perimeter)
{
    return {role, ExtrusionFlow{LayerHeight * spacing(width), float(width), float(LayerHeight)}};
}

// A loop with the given corners (not repeated at the end) and one width all round.
LoopLine loop_of(std::vector<Vec2d> points, const double width = Width)
{
    points.push_back(points.front());
    return make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1, attributes(width)));
}

LoopLine circle(const double radius, const double width = Width, const int count = 720)
{
    std::vector<Vec2d> points;
    for (int i = 0; i < count; ++i) {
        const double angle{2. * PI * i / count};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return loop_of(std::move(points), width);
}

// Innermost first, as the loops of a wall are.
std::vector<LoopLine> circles(const std::size_t count, const double radius)
{
    std::vector<LoopLine> loops;
    for (std::size_t i = 0; i < count; ++i)
        loops.push_back(circle(radius - double(count - 1 - i) * spacing(Width)));
    return loops;
}

// A square of side 30 with rounded corners, moved inwards by `inset`. It starts in the middle of the
// bottom edge and is counter-clockwise.
std::vector<Vec2d> rounded_square(const double inset)
{
    constexpr double half{15.}, corner{3.};
    constexpr int count{16};
    const double radius{corner - inset};
    const Vec2d centres[]{{half - corner, -half + corner}, {half - corner, half - corner},
                          {-half + corner, half - corner}, {-half + corner, -half + corner}};
    std::vector<Vec2d> points{{0., -half + inset}};
    for (int side = 0; side < 4; ++side)
        for (int i = 0; i <= count; ++i) {
            const double angle{PI / 2. * (side - 1 + double(i) / count)};
            points.emplace_back(centres[side] + radius * Vec2d{std::cos(angle), std::sin(angle)});
        }
    return points;
}

std::vector<LoopLine> rounded_squares()
{
    const double s{spacing(Width)};
    return {loop_of(rounded_square(2. * s)), loop_of(rounded_square(s)), loop_of(rounded_square(0.))};
}

// An L of 40 x 40 with arms of 20, moved inwards by `inset` with mitred corners, counter-clockwise from
// the middle of the bottom edge. The corner at (20, 20) turns the other way.
std::vector<Vec2d> l_shape(const double inset)
{
    const double d{inset};
    return {{20., d}, {40. - d, d}, {40. - d, 20. - d}, {20. - d, 20. - d}, {20. - d, 40. - d}, {d, 40. - d}, {d, d}};
}

std::vector<LoopLine> l_shapes()
{
    const double s{spacing(Width)};
    return {loop_of(l_shape(2. * s)), loop_of(l_shape(s)), loop_of(l_shape(0.))};
}

// The L as Arachne makes it: the corner that turns the other way is rounded round the outline's vertex,
// half a width outside the external, in four steps or more, none much longer than 0.4 mm: 22.5 degrees
// on the external, 8 degrees at a radius of 2.7 mm.
std::vector<Vec2d> arachne_l(const double inset)
{
    const double half{Width / 2.};
    std::vector<Vec2d> points{l_shape(inset)};
    std::vector<Vec2d> corner;
    const int steps{std::max(4, int(std::ceil((half + inset) * PI / 2. / 0.4)))};
    for (int i = 0; i <= steps; ++i) {
        const double angle{PI / 2. * i / steps};
        corner.push_back(Vec2d{20. + half, 20. + half} - (half + inset) * Vec2d{std::sin(angle), std::cos(angle)});
    }
    points.erase(points.begin() + 3);
    points.insert(points.begin() + 3, corner.begin(), corner.end());
    return points;
}

std::vector<LoopLine> loops_of(std::vector<Vec2d> (*shape)(double), const std::size_t count)
{
    std::vector<LoopLine> loops;
    for (std::size_t i = count; i > 0; --i)
        loops.push_back(loop_of(shape(double(i - 1) * spacing(Width))));
    return loops;
}

double length_of(const std::vector<Vec2d> &points, const std::size_t to)
{
    double length{0.};
    for (std::size_t i = 1; i <= to; ++i)
        length += (points[i] - points[i - 1]).norm();
    return length;
}

double closed_length(std::vector<Vec2d> points)
{
    points.push_back(points.front());
    return length_of(points, points.size() - 1);
}

Plan laps(const std::size_t loops, const double length)
{
    Plan plan{0., double(loops) * length, 0, Level::Full, {}};
    for (std::size_t i = 1; i < loops; ++i)
        plan.links.push_back({double(i) * length, i - 1, i, LinkKind::Plain});
    return plan;
}

double longest_step(const std::vector<Sample> &samples)
{
    double longest{0.};
    for (std::size_t i = 1; i < samples.size(); ++i)
        longest = std::max(longest, (samples[i].point - samples[i - 1].point).norm());
    return longest;
}

double shortest_step(const std::vector<Sample> &samples)
{
    double shortest{1e9};
    for (std::size_t i = 1; i < samples.size(); ++i)
        shortest = std::min(shortest, (samples[i].point - samples[i - 1].point).norm());
    return shortest;
}

// Within 2.7 mm of the centre of a link of laps(), in the wall coordinate.
bool in_link(const Sample &sample, const std::size_t loops, const double length)
{
    const double lap{std::round(sample.t / length)};
    return lap >= 1. && lap < double(loops) && std::abs(sample.t - lap * length) < 2.7;
}

// Shortest segment that has an end in a link.
double shortest_link_step(const std::vector<Sample> &samples, const std::size_t loops, const double length)
{
    double shortest{1e9};
    for (std::size_t i = 1; i < samples.size(); ++i)
        if (in_link(samples[i - 1], loops, length) || in_link(samples[i], loops, length))
            shortest = std::min(shortest, (samples[i].point - samples[i - 1].point).norm());
    return shortest;
}

bool t_never_decreases(const std::vector<Sample> &samples)
{
    for (std::size_t i = 1; i < samples.size(); ++i)
        if (samples[i].t < samples[i - 1].t)
            return false;
    return true;
}

} // namespace

TEST_CASE("The sigmoid starts at 0, is half way at 0.5 and ends at 1", "[Routes][Geometry]")
{
    CHECK(sigmoid(0., 12.) == Approx(0.).margin(1e-12));
    CHECK(sigmoid(0.5, 12.) == Approx(0.5));
    CHECK(sigmoid(1., 12.) == Approx(1.));
    CHECK(sigmoid(-1., 12.) == Approx(0.).margin(1e-12));
    CHECK(sigmoid(2., 12.) == Approx(1.));
    // The value of the prototype (route-a/ringlib.sigmoid) at a quarter.
    CHECK(sigmoid(0.25, 12.) == Approx((1. / (1. + std::exp(3.)) - 1. / (1. + std::exp(6.))) /
                                       (1. / (1. + std::exp(-6.)) - 1. / (1. + std::exp(6.)))));
}

TEST_CASE("make_loop_line measures the loop and drops segments of no length", "[Routes][Geometry]")
{
    const std::vector<Vec2d> points{{0., 0.}, {3., 0.}, {3., 0.}, {3., 4.}, {0., 0.}};
    std::vector<ExtrusionAttributes> widths;
    for (const double width : {0.4, 0.41, 0.42, 0.43})
        widths.push_back(attributes(width));
    const LoopLine line{make_loop_line(points, widths)};
    REQUIRE(line.points.size() == 4);
    REQUIRE(line.attributes.size() == 3);
    REQUIRE(line.arc.size() == 4);
    CHECK(line.attributes[1].width == Approx(0.42));
    CHECK(line.arc[1] == Approx(3.));
    CHECK(line.arc.back() == Approx(12.));
}

TEST_CASE("Plain laps round concentric circles keep the circles and the volume", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{circles(3, 25.)};
    const double length{loops.back().arc.empty() ? 0. : loops.back().arc.back()};
    const Plan plan{laps(3, length)};
    const std::optional<Built> built{build(loops, plan, DefaultShape, 0.)};
    REQUIRE(built.has_value());
    const std::vector<Sample> &samples{built->samples};
    REQUIRE(samples.size() > 100);

    // Unbroken, from the innermost loop at the seam to the external at the seam, always forwards.
    const double s{spacing(Width)};
    CHECK((samples.front().point - Vec2d{25. - 2. * s, 0.}).norm() < 1e-6);
    CHECK((samples.back().point - Vec2d{25., 0.}).norm() < 1e-6);
    CHECK(samples.front().loop == 0);
    CHECK(samples.back().loop == 2);
    CHECK(longest_step(samples) < 0.4); // a step and a short piece merged into it, on a slant
    CHECK(shortest_step(samples) >= 0.002);
    CHECK(t_never_decreases(samples));
    CHECK(samples.front().t == Approx(0.).margin(1e-9));
    CHECK(samples.back().t == Approx(3. * length));

    // Outside the links the radius is that of the loop. A link of 5 mm is at most 2.7 mm of the external
    // on each side of its centre.
    double worst_radius{0.};
    double volume{0.};
    std::size_t outside[3]{};
    bool right_loop{true};
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const Sample &sample{samples[i]};
        CHECK(sample.z == 1.);
        if (i > 0)
            volume += sample.section * (sample.point - samples[i - 1].point).norm();
        const double turns{sample.t / length};
        if (std::abs(sample.t - std::round(turns) * length) < 2.7 && std::round(turns) >= 1. && std::round(turns) <= 2.)
            continue;
        const std::size_t loop{std::min<std::size_t>(2, std::size_t(turns))};
        right_loop = right_loop && sample.loop == loop;
        worst_radius = std::max(worst_radius, std::abs(sample.point.norm() - (25. - double(2 - loop) * s)));
        ++outside[loop];
    }
    CHECK(right_loop);
    CHECK(worst_radius < 1e-3);
    CHECK(outside[0] > 600);
    CHECK(outside[1] > 600);
    CHECK(outside[2] > 600);
    const double own_volume{(loops[0].arc.back() + loops[1].arc.back() + loops[2].arc.back()) * LayerHeight * s};
    CHECK(volume == Approx(own_volume).epsilon(0.01));
}

TEST_CASE("The tightest bend of a link is the prototype's", "[Routes][Geometry]")
{
    // Prototype: route-a/ringlib.Wall.tightest_bend with --radius 25 --loops 3 --link-length 5 gives
    // 3.808 mm (loops 1-2) and 3.817 mm (loops 2-3); with --link-length 8, 7.716 mm.
    const std::vector<LoopLine> loops{circles(3, 25.)};
    const double length{loops.back().arc.empty() ? 0. : loops.back().arc.back()};
    const std::optional<Built> built{build(loops, laps(3, length), DefaultShape, 0.)};
    REQUIRE(built.has_value());
    CHECK(built->tightest_bend == Approx(3.808).epsilon(0.05));

    Shape longer{DefaultShape};
    longer.link = 8.;
    const std::optional<Built> gentle{build(loops, laps(3, length), longer, 0.)};
    REQUIRE(gentle.has_value());
    CHECK(gentle->tightest_bend == Approx(7.716).epsilon(0.05));
}

TEST_CASE("A rounded corner of the model in a link is no bend of the route", "[Routes][Geometry]")
{
    // With 7 loops the innermost rounding has a radius of 2.7 mm and is as smooth as a fillet.
    for (const std::size_t count : {std::size_t(3), std::size_t(5), std::size_t(7)}) {
        INFO(count << " loops");
        const std::vector<LoopLine> loops{loops_of(arachne_l, count)};
        const std::vector<Vec2d> external{arachne_l(0.)};
        const Plan plan{laps(count, closed_length(external))};
        // The seam on a straight side, and in the middle of the rounded corner.
        const std::optional<Built> straight{build(loops, plan, DefaultShape, 0.)};
        const std::optional<Built> rounded{build(loops, plan, DefaultShape, length_of(external, 5))};
        REQUIRE(straight.has_value());
        REQUIRE(rounded.has_value());
        CHECK(rounded->tightest_bend >= 0.9 * straight->tightest_bend);
    }
}

TEST_CASE("A smooth curve of 6 mm radius still counts in the bends", "[Routes][Geometry]")
{
    const std::vector<LoopLine> wide{circles(3, 25.)};
    const std::vector<LoopLine> tight{circles(3, 6.)};
    const std::optional<Built> gentle{build(wide, laps(3, wide.back().arc.back()), DefaultShape, 0.)};
    const std::optional<Built> curved{build(tight, laps(3, tight.back().arc.back()), DefaultShape, 0.)};
    REQUIRE(gentle.has_value());
    REQUIRE(curved.has_value());
    CHECK(curved->tightest_bend < 0.8 * gentle->tightest_bend);
}

TEST_CASE("No segment in or next to a link is short enough to be bent by G-code rounding", "[Routes][Geometry]")
{
    // The seam is moved in small steps, so that the points of the links fall everywhere between the
    // vertices of the loops.
    const std::vector<LoopLine> round{circles(3, 25.)};
    const std::vector<LoopLine> angled{l_shapes()};
    double shortest{1e9};
    double worst_volume{0.};
    for (int i = 0; i < 200; ++i) {
        const double seam{0.0137 * i};
        for (const std::vector<LoopLine> *loops : {&round, &angled}) {
            const double length{loops->back().arc.back()};
            const std::optional<Built> built{build(*loops, laps(3, length), DefaultShape, seam)};
            REQUIRE(built.has_value());
            shortest = std::min(shortest, shortest_link_step(built->samples, 3, length));
            if (loops == &round) {
                double volume{0.};
                for (std::size_t k = 1; k < built->samples.size(); ++k)
                    volume += built->samples[k].section * (built->samples[k].point - built->samples[k - 1].point).norm();
                const double own{((*loops)[0].arc.back() + (*loops)[1].arc.back() + (*loops)[2].arc.back()) *
                    LayerHeight * spacing(Width)};
                worst_volume = std::max(worst_volume, std::abs(volume / own - 1.));
            }
        }
    }
    CHECK(shortest >= MinLinkStep);
    CHECK(worst_volume < 0.01);
}

TEST_CASE("No piece in or next to a link makes newer MK4 firmware brake hard", "[Routes][Geometry]")
{
    // The 25 mm ring as PrusaSlicer slices it: facets of about 1 mm. Firmware 6.5.1 and later limits the
    // speed at a bend by the length of the next piece when that is under 1 mm, to about
    // sqrt(piece * acceleration / turn).
    constexpr double acceleration{1500.};
    std::vector<LoopLine> loops;
    for (std::size_t i = 0; i < 3; ++i)
        loops.push_back(circle(25. - double(2 - i) * spacing(Width), Width, 157));
    const double length{loops.back().arc.back()};
    double shortest{1e9}, slowest{1e9};
    for (int i = 0; i < 200; ++i) {
        const std::optional<Built> built{build(loops, laps(3, length), DefaultShape, 0.0137 * i)};
        REQUIRE(built.has_value());
        shortest = std::min(shortest, shortest_link_step(built->samples, 3, length));
        for (std::size_t k = 2; k < built->samples.size(); ++k) {
            const Vec2d before{built->samples[k - 1].point - built->samples[k - 2].point};
            const Vec2d after{built->samples[k].point - built->samples[k - 1].point};
            const double turn{std::abs(std::atan2(cross2(before, after), before.dot(after)))};
            if (in_link(built->samples[k - 1], 3, length) && turn > 0. && after.norm() < 1.)
                slowest = std::min(slowest, std::sqrt(after.norm() * acceleration / turn));
        }
    }
    INFO("shortest piece " << shortest << " mm, lowest speed " << slowest << " mm/s");
    CHECK(shortest >= 0.15);
    CHECK(slowest >= 55.);
}

TEST_CASE("A corner of the model next to a link is kept", "[Routes][Geometry]")
{
    // Two loops of the L, the link beginning or ending within a few hundredths of the corner at (40, 0).
    const std::vector<LoopLine> loops{loops_of(l_shape, 2)};
    const double length{closed_length(l_shape(0.))};
    const Vec2d inner{l_shape(spacing(Width))[1]};
    const Vec2d outer{l_shape(0.)[1]};
    for (const double side : {-1., 1.})
        for (int i = -30; i <= 30; ++i) {
            const double seam{20. - side * (2.55 + 0.005 * i)};
            INFO("seam at " << seam);
            const std::optional<Built> built{build(loops, laps(2, length), DefaultShape, seam)};
            REQUIRE(built.has_value());
            double to_inner{1e9}, to_outer{1e9};
            for (const Sample &sample : built->samples) {
                to_inner = std::min(to_inner, (sample.point - inner).norm());
                to_outer = std::min(to_outer, (sample.point - outer).norm());
            }
            CHECK(std::min(to_inner, to_outer) < 0.05);
        }
}

TEST_CASE("Loops of two widths keep their width and flow", "[Routes][Geometry]")
{
    const double inner{0.5}, outer{0.4};
    const double radius{25. - (spacing(inner) + spacing(outer)) / 2.};
    const std::vector<LoopLine> loops{circle(radius, inner), circle(25., outer)};
    const double length{loops.back().arc.empty() ? 0. : loops.back().arc.back()};
    const std::optional<Built> built{build(loops, laps(2, length), DefaultShape, 0.)};
    REQUIRE(built.has_value());

    const GCode::SmoothPath path{to_smooth_path(built->samples, loops, LayerHeight)};
    REQUIRE(path.size() == 2);
    CHECK(path[0].path_attributes.width == Approx(inner));
    CHECK(path[1].path_attributes.width == Approx(outer));
    CHECK(path[0].path_attributes.mm3_per_mm == Approx(LayerHeight * spacing(inner)));
    CHECK(path[1].path_attributes.mm3_per_mm == Approx(LayerHeight * spacing(outer)));
    // The first quarter of each element is far from the link: full flow. In the link the flow goes from
    // one bead to the other.
    CHECK(path[0].path[path[0].path.size() / 4].e_fraction == Approx(1.f));
    CHECK(path[1].path[path[1].path.size() / 2].e_fraction == Approx(1.f));
    float lowest{2.f}, highest{0.f};
    for (const GCode::SmoothPathElement &element : path)
        for (const Geometry::ArcWelder::Segment &segment : element.path) {
            lowest = std::min(lowest, segment.e_fraction);
            highest = std::max(highest, segment.e_fraction);
        }
    CHECK(lowest >= float(spacing(outer) / spacing(inner)) - 1e-4f);
    CHECK(highest <= float(spacing(inner) / spacing(outer)) + 1e-4f);
}

TEST_CASE("A rounded square with the seam on a corner builds", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{rounded_squares()};
    const std::vector<Vec2d> external{rounded_square(0.)};
    // The middle of the first corner: 8 of its 16 segments.
    const double seam{length_of(external, 9)};
    const std::optional<Built> built{build(loops, laps(3, closed_length(external)), DefaultShape, seam)};
    REQUIRE(built.has_value());
    CHECK((built->samples.back().point - external[9]).norm() < 1e-6);
    CHECK(longest_step(built->samples) < 25.);
    CHECK(shortest_step(built->samples) >= 0.002);
    CHECK(t_never_decreases(built->samples));
    CHECK(built->tightest_bend > 1.);
    CHECK(built->tightest_bend < 5.);
}

TEST_CASE("An L keeps all its vertices outside links", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{l_shapes()};
    const std::optional<Built> built{build(loops, laps(3, closed_length(l_shape(0.))), DefaultShape, 0.)};
    REQUIRE(built.has_value());

    const double s{spacing(Width)};
    std::size_t checked{0};
    double farthest{0.};
    for (std::size_t loop = 0; loop < 3; ++loop)
        for (const Vec2d &vertex : l_shape(double(2 - loop) * s)) {
            if ((vertex - Vec2d{20., 0.}).norm() < 5.)
                continue;
            double nearest{1e9};
            for (const Sample &sample : built->samples)
                if (sample.loop == loop)
                    nearest = std::min(nearest, (sample.point - vertex).norm());
            farthest = std::max(farthest, nearest);
            ++checked;
        }
    CHECK(checked == 18);
    CHECK(farthest < 1e-6);
}

TEST_CASE("A link at a corner that turns the other way follows the inner loop", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{l_shapes()};
    const std::vector<Vec2d> external{l_shape(0.)};
    const double seam{length_of(external, 3)}; // the corner at (20, 20)
    const std::optional<Built> built{build(loops, laps(3, closed_length(external)), DefaultShape, seam)};
    REQUIRE(built.has_value());
    CHECK(t_never_decreases(built->samples));
    // No jump across the corner: the steps there stay those of a link.
    const auto near_corner = [](const Sample &sample) { return (sample.point - Vec2d{20., 20.}).norm() < 2.; };
    double longest_near_corner{0.};
    for (std::size_t i = 1; i < built->samples.size(); ++i)
        if (near_corner(built->samples[i - 1]) && near_corner(built->samples[i]))
            longest_near_corner =
                std::max(longest_near_corner, (built->samples[i].point - built->samples[i - 1].point).norm());
    CHECK(longest_near_corner > 0.);
    CHECK(longest_near_corner < 0.5);
}

TEST_CASE("The partner point does not jump across a blunt corner that turns the other way", "[Routes][Geometry]")
{
    // At (20, 20) the outline turns 45 degrees the other way. A counter-clockwise polygon, moved inwards
    // with mitred corners.
    const std::vector<Vec2d> outline{{0., 0.}, {40., 0.}, {40., 20.}, {20., 20.}, {5., 35.}, {0., 35.}};
    const auto inset = [&outline](const double d) {
        std::vector<Vec2d> points;
        for (std::size_t i = 0; i < outline.size(); ++i) {
            const Vec2d in{(outline[i] - outline[(i + outline.size() - 1) % outline.size()]).normalized()};
            const Vec2d out{(outline[(i + 1) % outline.size()] - outline[i]).normalized()};
            const Vec2d n1{-in.y(), in.x()}, n2{-out.y(), out.x()};
            points.emplace_back(outline[i] + d * (n1 + n2) / (1. + n1.dot(n2)));
        }
        return points;
    };
    const std::vector<LoopLine> loops{loop_of(inset(spacing(Width))), loop_of(inset(0.))};
    // The corner is early in the link, where the path is still close to the inner loop.
    const double seam{length_of(outline, 3) + 1.};
    const std::optional<Built> built{build(loops, laps(2, closed_length(outline)), DefaultShape, seam)};
    REQUIRE(built.has_value());
    // Within the link, which is one lap from the start.
    const double length{closed_length(outline)};
    double longest_in_link{0.};
    for (std::size_t i = 1; i < built->samples.size(); ++i)
        if (std::abs(built->samples[i - 1].t - length) < 2.4 && std::abs(built->samples[i].t - length) < 2.4)
            longest_in_link =
                std::max(longest_in_link, (built->samples[i].point - built->samples[i - 1].point).norm());
    CHECK(longest_in_link > 0.);
    CHECK(longest_in_link < 0.3);
}

TEST_CASE("A link on a sharp point where neither loop can be followed is refused", "[Routes][Geometry]")
{
    // A wedge of 30 degrees with its point at the origin, and the same moved inwards.
    const double half{PI / 12.};
    const auto wedge = [half](const double inset) {
        const double tip{inset / std::sin(half)};
        const double far{30. - inset};
        return std::vector<Vec2d>{{tip, 0.}, {far, -(far - tip) * std::tan(half)}, {far, (far - tip) * std::tan(half)}};
    };
    const std::vector<LoopLine> loops{loop_of(wedge(spacing(Width))), loop_of(wedge(0.))};
    const double length{closed_length(wedge(0.))};

    CHECK_FALSE(build(loops, laps(2, length), DefaultShape, 0.).has_value());
    // The same wall with the seam in the middle of the short side is fine.
    const double middle{length_of(wedge(0.), 1) + (wedge(0.)[2] - wedge(0.)[1]).norm() / 2.};
    CHECK(build(loops, laps(2, length), DefaultShape, middle).has_value());
}

TEST_CASE("Loops too far apart or a link without room build nothing", "[Routes][Geometry]")
{
    const std::vector<LoopLine> apart{circle(24.), circle(25.)};
    CHECK_FALSE(build(apart, laps(2, 2. * PI * 25.), DefaultShape, 0.).has_value());

    // Two links on the same pass, closer than one link.
    const std::vector<LoopLine> loops{circles(3, 25.)};
    const double length{2. * PI * 25.};
    const Plan crowded{0., length, 0, Level::Full,
        {{10., 0, 1, LinkKind::Plain}, {12., 1, 2, LinkKind::Plain}}};
    CHECK_FALSE(build(loops, crowded, DefaultShape, 0.).has_value());
}

TEST_CASE("A clockwise print direction gives the mirrored path", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{l_shapes()};
    std::vector<LoopLine> mirrored;
    for (const double inset : {2. * spacing(Width), spacing(Width), 0.}) {
        std::vector<Vec2d> points{l_shape(inset)};
        for (Vec2d &point : points)
            point.x() = -point.x();
        mirrored.push_back(loop_of(std::move(points)));
    }
    const Plan plan{laps(3, closed_length(l_shape(0.)))};
    const std::optional<Built> built{build(loops, plan, DefaultShape, 0.)};
    const std::optional<Built> built_mirrored{build(mirrored, plan, DefaultShape, 0.)};
    REQUIRE(built.has_value());
    REQUIRE(built_mirrored.has_value());
    REQUIRE(built->samples.size() == built_mirrored->samples.size());
    double worst{0.};
    for (std::size_t i = 0; i < built->samples.size(); ++i) {
        const Vec2d &point{built->samples[i].point};
        worst = std::max(worst, (Vec2d{-point.x(), point.y()} - built_mirrored->samples[i].point).norm());
    }
    CHECK(worst < 1e-6);
    CHECK(built_mirrored->tightest_bend == Approx(built->tightest_bend));
}

TEST_CASE("The path carries height and flow per point and starts each element where the last ended",
          "[Routes][Geometry]")
{
    ExtrusionAttributes inner{attributes(0.45, ExtrusionRole::Perimeter)};
    ExtrusionAttributes outer{attributes(0.4, ExtrusionRole::ExternalPerimeter)};
    outer.overhang_attributes = OverhangAttributes{0.f, 0.f, 0.f};
    LoopLine first, second;
    first.attributes = {inner, inner};
    second.attributes = {outer};
    const std::vector<LoopLine> loops{first, second};
    const std::vector<Sample> samples{
        {{0., 0.}, 0., inner.mm3_per_mm, 1., 0, 0},
        {{1., 0.}, 1., inner.mm3_per_mm, 1., 0, 0},
        {{2., 0.}, 2., inner.mm3_per_mm / 2., 0.75, 0, 1},
        {{3., 0.}, 3., 0., 0.75, 1, 0},
    };
    const GCode::SmoothPath path{to_smooth_path(samples, loops, LayerHeight)};

    REQUIRE(path.size() == 2);
    REQUIRE(path[0].path.size() == 3);
    REQUIRE(path[1].path.size() == 2);
    CHECK(path[0].path_attributes.role == ExtrusionRole::Perimeter);
    CHECK(path[1].path_attributes.role == ExtrusionRole::ExternalPerimeter);
    CHECK_FALSE(path[0].path_attributes.overhang_attributes.has_value());
    CHECK(path[1].path_attributes.overhang_attributes == outer.overhang_attributes);

    CHECK(path[0].path[0].point == Point::new_scale(0., 0.));
    CHECK(path[1].path[0].point == path[0].path.back().point);
    CHECK(path[1].path[1].point == Point::new_scale(3., 0.));

    CHECK(path[0].path[1].height_fraction == 1.f);
    CHECK(path[0].path[1].e_fraction == Approx(1.f));
    CHECK(path[0].path[2].height_fraction == Approx(0.75f));
    CHECK(path[0].path[2].e_fraction == Approx(0.5f));
    // The repeated point is at the height the nozzle has there.
    CHECK(path[1].path[0].height_fraction == Approx(0.75f));
    CHECK(path[1].path[1].height_fraction == Approx(0.75f));
    // Never 0: every move stays an extrusion.
    CHECK(path[1].path[1].e_fraction == Approx(float(MinFlowFraction)));
}

TEST_CASE("An element of the path ends where the overhang of its loop changes", "[Routes][Geometry]")
{
    const auto hanging = [](const float distance) {
        ExtrusionAttributes result{attributes(0.4, ExtrusionRole::ExternalPerimeter)};
        result.overhang_attributes = OverhangAttributes{distance, distance, 0.f};
        return result;
    };
    LoopLine loop;
    loop.attributes = {hanging(0.f), hanging(0.f), hanging(0.2f), hanging(0.1f)};
    const double full{loop.attributes.front().mm3_per_mm};
    std::vector<Sample> samples{{{0., 0.}, 0., full, 1., 0, 0}};
    for (std::size_t i = 0; i < 4; ++i)
        samples.push_back({{i + 1., 0.}, i + 1., full, 1., 0, i});
    // The last one stands for pieces of the loop of which one hangs over more than its own.
    samples.back().overhang = OverhangAttributes{0.3f, 0.3f, 0.f};
    std::vector<Limit> limits;
    const GCode::SmoothPath path{to_smooth_path(samples, {loop}, LayerHeight, &limits)};
    REQUIRE(path.size() == 3);
    REQUIRE(limits.size() == 3);
    CHECK(path[0].path.size() == 3);
    CHECK(path[0].path_attributes.overhang_attributes->start_distance_from_prev_layer == 0.f);
    CHECK(path[1].path_attributes.overhang_attributes->start_distance_from_prev_layer == 0.2f);
    CHECK(path[2].path_attributes.overhang_attributes->start_distance_from_prev_layer == 0.3f);
}

namespace {

// The link of JointShape on the external, where all loops are as long as the external.
constexpr double Half{2.5};   // of the link
constexpr double Shift{3.75}; // the overlap
// The default link and overlap of the settings, 5 mm and 75 %.
const Shape JointShape{5., Shift, 3., 0., 12.};

std::vector<double> lengths_of(const std::vector<LoopLine> &loops)
{
    std::vector<double> lengths;
    for (const LoopLine &loop : loops)
        lengths.push_back(loop.arc.back());
    return lengths;
}

Plan half_loops_plan(const std::vector<LoopLine> &loops, const Shape &shape)
{
    const std::vector<double> lengths{lengths_of(loops)};
    const PlanResult result{half_loops({lengths, lengths.back() / 2., shape})};
    REQUIRE(result.plan.has_value());
    return *result.plan;
}

std::vector<const Link *> joints_of(const Plan &plan)
{
    std::vector<const Link *> joints;
    for (const Link &link : plan.links)
        if (link.kind == LinkKind::Joint)
            joints.push_back(&link);
    REQUIRE(joints.size() == 2);
    return joints;
}

double volume_of(const std::vector<Sample> &samples)
{
    double volume{0.};
    for (std::size_t i = 1; i < samples.size(); ++i)
        volume += samples[i].section * (samples[i].point - samples[i - 1].point).norm();
    return volume;
}

double own_volume(const std::vector<LoopLine> &loops)
{
    double volume{0.};
    for (const LoopLine &loop : loops)
        volume += loop.arc.back() * LayerHeight * spacing(Width);
    return volume;
}

// Arc on the loop of the place nearest to `point`.
double arc_beside(const LoopLine &loop, const Vec2d &point)
{
    double nearest{1e9}, arc{0.};
    for (std::size_t i = 0; i + 1 < loop.points.size(); ++i) {
        const Vec2d along{loop.points[i + 1] - loop.points[i]};
        const double u{std::clamp((point - loop.points[i]).dot(along) / along.squaredNorm(), 0., 1.)};
        const double apart{(loop.points[i] + u * along - point).norm()};
        if (apart < nearest) {
            nearest = apart;
            arc = loop.arc[i] + u * along.norm();
        }
    }
    return arc;
}

// The middle of a segment is on the loop itself.
bool is_on(const LoopLine &loop, const Vec2d &point)
{
    for (std::size_t i = 0; i + 1 < loop.points.size(); ++i) {
        const Vec2d along{loop.points[i + 1] - loop.points[i]};
        const double u{std::clamp((point - loop.points[i]).dot(along) / along.squaredNorm(), 0., 1.)};
        if ((loop.points[i] + u * along - point).norm() < 1e-6)
            return true;
    }
    return false;
}

// The link and the overlap of a joint in mm of the external of a wall.
struct JointZone
{
    double half, shift;
};

JointZone zone_of(const std::vector<LoopLine> &loops, const Shape &shape)
{
    const std::vector<double> lengths{lengths_of(loops)};
    const double external{lengths.back()}, beside{lengths[lengths.size() - 2]};
    return {on_external(shape.link, external, beside, external) / 2.,
            on_external(shape.overlap, external, beside, external)};
}

// One segment of a pass through the external joint: its place in mm of the external from the centre of the
// entry link, its flow as a fraction of a full bead, and its length.
struct JointSegment
{
    double x, flow, length;
    bool early, on_external;
};

// The segments of both passes through the joint of a half loops route with its seam at `seam`.
std::vector<JointSegment> joint_segments(
    const std::vector<LoopLine> &loops, const Plan &plan, const std::vector<Sample> &samples, const double seam
)
{
    const LoopLine &external{loops.back()};
    const double length{external.arc.back()};
    const JointZone zone{zone_of(loops, JointShape)};
    const std::vector<const Link *> joints{joints_of(plan)};
    std::vector<JointSegment> segments;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const double t{(samples[i - 1].t + samples[i].t) / 2.};
        const Vec2d middle{(samples[i - 1].point + samples[i].point) / 2.};
        // From the centre of the entry link to the far end of the fade, and one lap later.
        const bool early{t > joints[0]->at - zone.half && t < joints[0]->at + zone.shift + zone.half};
        const bool late{t > joints[1]->at - zone.shift - zone.half && t < joints[1]->at + zone.half};
        if (!early && !late)
            continue;
        double from_centre{arc_beside(external, middle) - seam};
        from_centre -= std::round(from_centre / length) * length;
        const double x{from_centre + zone.shift / 2.};
        if (x < -zone.half || x > zone.shift + zone.half)
            continue;
        segments.push_back({x, samples[i].section / (LayerHeight * spacing(Width)),
            (samples[i].point - samples[i - 1].point).norm(), early, is_on(external, middle)});
    }
    return segments;
}

// What the segments of one link carry, against the taper at the middle of each: the largest difference and
// the lowest flow, as fractions of a full bead. The loops are circles of one width.
std::pair<double, double> link_dip(const std::vector<Sample> &samples, const Link &link, const double span,
    const Shape &shape)
{
    double worst{0.}, lowest{2.};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const double u{0.5 + ((samples[i - 1].t + samples[i].t) / 2. - link.at) / span};
        if (u < 0. || u > 1.)
            continue;
        const double flow{samples[i].section / (LayerHeight * spacing(Width))};
        worst = std::max(worst, std::abs(flow - crossing_flow(u, shape)));
        lowest = std::min(lowest, flow);
    }
    return {worst, lowest};
}

// The link between the loops of `link` in the wall coordinate.
double span_of(const std::vector<LoopLine> &loops, const Link &link, const Shape &shape)
{
    const std::vector<double> lengths{lengths_of(loops)};
    return on_external(shape.link, lengths.back(), lengths[link.from], lengths[link.to]);
}

// A sharp square of side 30, moved inwards by `inset`, counter-clockwise from the middle of the bottom edge.
std::vector<Vec2d> square(const double inset)
{
    const double half{15. - inset};
    return {{0., -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}};
}

} // namespace

TEST_CASE("joint_flows gives the flows of the prototype", "[Routes][Geometry]")
{
    // route-a/ringlib.joint_flows with half 2.5, shift 3.75 and k 12: x, early pass, late pass.
    const double table[][3]{{-2.5, 1., 1.}, {-1.0, 0.91890, 0.95945}, {0., 0.5, 0.75}, {0.9, 0.13739, 0.86261},
        {1.9, 0.52072, 0.47928}, {2.8, 0.95724, 0.11215}, {3.75, 1., 0.5}, {5.0, 1., 0.95482}, {6.25, 1., 1.}};
    for (const auto &[x, early, late] : table) {
        INFO("x " << x);
        const std::pair<double, double> flows{joint_flows(x, Half, Shift, 12.)};
        CHECK(flows.first == Approx(early).margin(1e-5));
        CHECK(flows.second == Approx(late).margin(1e-5));
    }
    // Both passes are full at the two ends and beyond them.
    for (const double x : {-20., -Half, Shift + Half, 40.}) {
        INFO("x " << x);
        CHECK(joint_flows(x, Half, Shift, 12.).first == Approx(1.));
        CHECK(joint_flows(x, Half, Shift, 12.).second == Approx(1.));
    }
}

TEST_CASE("crossing_flow dips each pass by the taper", "[Routes][Geometry]")
{
    Shape shape{JointShape};
    for (const double u : {0., 0.3, 0.5, 1.}) {
        shape.taper = 0.;
        CHECK(crossing_flow(u, shape) == Approx(1.));
    }
    shape.taper = 1.;
    CHECK(crossing_flow(0., shape) == Approx(1.));
    CHECK(crossing_flow(0.5, shape) == Approx(0.5));
    CHECK(crossing_flow(1., shape) == Approx(1.));
    shape.taper = 0.5;
    CHECK(crossing_flow(0.5, shape) == Approx(0.75));
}

TEST_CASE("Half loops on circles start and end on the same point and keep the volume", "[Routes][Geometry]")
{
    for (const std::size_t count : {std::size_t(2), std::size_t(3), std::size_t(4)}) {
        INFO(count << " loops");
        const std::vector<LoopLine> loops{circles(count, 25.)};
        Shape shape{JointShape};
        const std::optional<Built> built{build(loops, half_loops_plan(loops, shape), shape, 0.)};
        REQUIRE(built.has_value());
        CHECK((built->samples.front().point - built->samples.back().point).norm() < 1e-6);
        CHECK(t_never_decreases(built->samples));

        // Without overlap and taper every loop gets its own plastic.
        shape.overlap = 0.;
        const std::optional<Built> plain{build(loops, half_loops_plan(loops, shape), shape, 0.)};
        REQUIRE(plain.has_value());
        CHECK(volume_of(plain->samples) == Approx(own_volume(loops)).epsilon(0.01));
    }
}

TEST_CASE("The crossing taper: two crossing passes add up to one bead", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{circles(4, 25.)};
    Shape shape{JointShape};
    shape.taper = 1.;
    const Plan plan{half_loops_plan(loops, shape)};
    const std::optional<Built> built{build(loops, plan, shape, 0.)};
    REQUIRE(built.has_value());

    std::size_t crossings{0};
    for (const Link &link : plan.links) {
        if (link.kind != LinkKind::Crossing)
            continue;
        ++crossings;
        // Half a bead in the middle of the link, where the two passes are on the same place.
        const auto [worst, lowest]{link_dip(built->samples, link, span_of(loops, link, shape), shape)};
        CHECK(worst < 0.02);
        CHECK(lowest >= 0.5 - 1e-9);
        CHECK(lowest < 0.6);
    }
    CHECK(crossings == 4);
}

TEST_CASE("Without an overlap the external joint is a crossing and the taper applies", "[Routes][Geometry]")
{
    const std::vector<LoopLine> loops{circles(4, 25.)};
    for (const double taper : {0., 1.}) {
        INFO("taper " << taper);
        Shape shape{JointShape};
        shape.overlap = 0.;
        shape.taper = taper;
        const Plan plan{half_loops_plan(loops, shape)};
        const std::optional<Built> built{build(loops, plan, shape, 0.)};
        REQUIRE(built.has_value());
        bool finite{true};
        for (const Sample &sample : built->samples)
            finite = finite && std::isfinite(sample.section) && sample.section > 0.;
        CHECK(finite);
        for (const Link *link : joints_of(plan)) {
            const auto [worst, lowest]{link_dip(built->samples, *link, span_of(loops, *link, shape), shape)};
            CHECK(worst < 0.02);
            CHECK(lowest >= 1. - taper / 2. - 1e-9);
            CHECK(lowest < 1.01 - 0.4 * taper);
        }
    }
}

TEST_CASE("Both passes of the external joint complete each other", "[Routes][Geometry]")
{
    struct Case
    {
        const char *name;
        std::vector<LoopLine> loops;
        double seam;
        bool straight; // the whole joint lies on a straight side
    };
    std::vector<LoopLine> squares{loops_of(square, 3)};
    // The seam in the middle of a side, and 1 mm before the first corner of a rounded square, which then
    // lies within the joint.
    const std::vector<Case> cases{
        {"square, middle of a side", squares, 0., true},
        {"square, near a corner", squares, 14., false},
        {"rounded square, middle of a side", rounded_squares(), 0., true},
        {"rounded square, near a corner", rounded_squares(), 11., false},
    };
    for (const Case &tested : cases) {
        INFO(tested.name);
        const Plan plan{half_loops_plan(tested.loops, JointShape)};
        const std::optional<Built> built{build(tested.loops, plan, JointShape, tested.seam)};
        REQUIRE(built.has_value());
        const std::vector<JointSegment> segments{
            joint_segments(tested.loops, plan, built->samples, tested.seam)};

        const JointZone zone{zone_of(tested.loops, JointShape)};
        double longest{0.}, worst{0.};
        std::size_t measured{0};
        double lowest_x[2]{1e9, 1e9}, highest_x[2]{-1e9, -1e9};
        for (const JointSegment &segment : segments) {
            longest = std::max(longest, segment.length);
            const int pass{segment.early ? 0 : 1};
            lowest_x[pass] = std::min(lowest_x[pass], segment.x);
            highest_x[pass] = std::max(highest_x[pass], segment.x);
            // Beside a corner the place of a point between two loops is not certain: there only what
            // runs on the external is measured.
            if (!tested.straight && !segment.on_external)
                continue;
            const std::pair<double, double> flows{joint_flows(segment.x, zone.half, zone.shift, JointShape.steepness)};
            const double expected{std::max(segment.early ? flows.first : flows.second, MinFlowFraction)};
            worst = std::max(worst, std::abs(segment.flow - expected));
            ++measured;
        }
        CHECK(measured > 30);
        CHECK(worst < 0.03);
        CHECK(longest <= LinkStep + MinLinkStep + 0.001); // the chord of a merged piece
        // Each pass runs through the whole joint.
        for (const int pass : {0, 1}) {
            INFO("pass " << pass);
            CHECK(lowest_x[pass] < -zone.half + 2. * LinkStep);
            CHECK(highest_x[pass] > zone.shift + zone.half - 2. * LinkStep);
        }
    }
}

// ---- The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md, STEP-02a) ----

namespace {

namespace Joined = Slic3r::GCode::JoinedPath;

// A thin wall of three lines: E the outer face, M the middle line, H the hole's face.
struct Thin
{
    std::string name;
    double radius;  // mm of E's middle line: of a circle, or half the side of a square
    int facets{0};  // of the circle; 0: a square
    double link{5.};
    double outer{0.48}, middle{0.61}, hole{0.48}, layer{0.2};

    double spacing_of(const double width) const { return width - layer * (1. - PI / 4.); }
};

const Thin Pot{"circle 45", 45., 280};
const Thin Small{"circle 10", 10., 200};  // E is 6 % longer than M
const Thin Fine{"short pieces", 45., 1440}; // 0.2 mm each
const Thin Square{"square", 60.};

// Innermost first. `lean`: the whole wall stands this much further in, towards the hole.
std::vector<LoopLine> thin_loops(const Thin &wall, const double lean = 0.)
{
    const double e{wall.spacing_of(wall.outer)}, m{wall.spacing_of(wall.middle)}, h{wall.spacing_of(wall.hole)};
    const double in[]{(e + m) / 2. + (m + h) / 2., (e + m) / 2., 0.};
    const double widths[]{wall.hole, wall.middle, wall.outer};
    std::vector<LoopLine> loops;
    for (std::size_t i = 0; i < 3; ++i) {
        const double r{wall.radius - in[i] - lean};
        std::vector<Vec2d> points;
        if (wall.facets > 0) {
            for (int k = 0; k < wall.facets; ++k) {
                const double turn{2. * PI * k / wall.facets};
                points.emplace_back(r * std::sin(turn), -r * std::cos(turn));
            }
        } else {
            points = {{0., -r}, {r, -r}, {r, r}, {-r, r}, {-r, -r}};
        }
        points.push_back(points.front());
        const ExtrusionAttributes attributes{
            i == 1 ? ExtrusionRole::Perimeter : ExtrusionRole::ExternalPerimeter,
            ExtrusionFlow{wall.layer * wall.spacing_of(widths[i]), float(widths[i]), float(wall.layer)}};
        loops.push_back(make_loop_line(points, std::vector<ExtrusionAttributes>(points.size() - 1, attributes)));
    }
    return loops;
}

// The place of a loop nearest to a point, as mm along it, and the point at such a place.
double arc_of(const LoopLine &loop, const Vec2d &point)
{
    double best{std::numeric_limits<double>::infinity()}, arc{0.};
    for (std::size_t i = 0; i + 1 < loop.points.size(); ++i) {
        const Vec2d way{loop.points[i + 1] - loop.points[i]};
        const double u{std::clamp((point - loop.points[i]).dot(way) / way.squaredNorm(), 0., 1.)};
        if (const double away{(loop.points[i] + way * u - point).norm()}; away < best) {
            best = away;
            arc = loop.arc[i] + u * way.norm();
        }
    }
    return arc;
}

Vec2d at_arc(const LoopLine &loop, const double s)
{
    const double at{s - std::floor(s / loop.arc.back()) * loop.arc.back()};
    std::size_t i{0};
    while (i + 2 < loop.arc.size() && loop.arc[i + 1] < at)
        ++i;
    const double u{(at - loop.arc[i]) / (loop.arc[i + 1] - loop.arc[i])};
    return loop.points[i] + (loop.points[i + 1] - loop.points[i]) * u;
}

// The shorter way round a loop from one place to another.
double way(const LoopLine &loop, const double from, const double to)
{
    const double length{loop.arc.back()};
    return to - from - length * std::round((to - from) / length);
}

// mm towards the hole beside the line, which goes round counter-clockwise.
double beside(const LoopLine &loop, const Vec2d &point)
{
    const double s{arc_of(loop, point)};
    const Vec2d direction{(at_arc(loop, s + 0.01) - at_arc(loop, s - 0.01)).normalized()};
    return cross2(direction, Vec2d{point - at_arc(loop, s)});
}

// One layer of the wall in the order 'crossing', its seam at `seam` mm of E.
struct WallLayer
{
    std::vector<LoopLine> loops;
    Shape shape;
    CrossingSpan span;
    Built built;
    double seam;
};

WallLayer thin_layer(const Thin &wall, std::vector<LoopLine> loops, const double seam)
{
    Request request{{}, 0.,
        {wall.link, wall.link * DefaultOverlapPercent / 100., DefaultRampLength, 0., DefaultSigmoidSteepness}};
    for (const LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    request.thin = ThinWall{};
    const double e{wall.spacing_of(wall.outer)}, m{wall.spacing_of(wall.middle)}, h{wall.spacing_of(wall.hole)};
    const std::optional<CrossingSpan> span{crossing_span(
        {wall.layer * e, wall.layer * m, wall.layer * h, e, m, h, wall.outer, wall.layer, NozzleFlatDiameter},
        request.shape, DefaultJointFlowPercent / 100.)};
    REQUIRE(span);
    const CrossingPlan planned{half_height_crossing(request, *span)};
    REQUIRE(planned.plan);
    std::optional<Built> built{build(loops, *planned.plan, request.shape, seam)};
    REQUIRE(built);
    return {std::move(loops), request.shape, *span, std::move(*built), seam};
}

// Two layers of which the second starts where the first ends, `lean` further in, and the path of the change.
struct Change
{
    WallLayer lower, upper;
    InsideEnd end;
    Built cut, joined;
};

Change change_of(const Thin &wall, const double lean = 0.)
{
    WallLayer lower{thin_layer(wall, thin_loops(wall), 3.)};
    const std::optional<InsideEnd> end{inside_end(lower.built, lower.loops, wall.layer)};
    REQUIRE(end);
    std::vector<LoopLine> loops{thin_loops(wall, lean)};
    const std::optional<Vec2d> seam{inside_seam(*end, loops, lower.shape)};
    REQUIRE(seam);
    const double arc{arc_of(loops.back(), *seam)};
    WallLayer upper{thin_layer(wall, std::move(loops), arc)};
    std::optional<Built> cut{join_inside(lower.built, lower.loops, lower.shape, nullptr, true)};
    std::optional<Built> joined{join_inside(upper.built, upper.loops, upper.shape, &*end, false)};
    REQUIRE(cut);
    REQUIRE(joined);
    return {std::move(lower), std::move(upper), *end, std::move(*cut), std::move(*joined)};
}

// The first sample which differs from that of `expected` in any field; the number of samples if none does.
std::size_t first_difference(const std::vector<Sample> &samples, const std::vector<Sample> &expected)
{
    for (std::size_t i = 0; i < std::min(samples.size(), expected.size()); ++i) {
        const Sample &a{samples[i]}, &b{expected[i]};
        const bool overhang{a.overhang == b.overhang};
        if (!(a.point == b.point && a.t == b.t && a.section == b.section && a.z == b.z && a.loop == b.loop &&
                a.segment == b.segment && a.height == b.height && a.bend == b.bend && a.across == b.across &&
                a.pickup == b.pickup && overhang && a.between == b.between && a.climb == b.climb))
            return i;
    }
    return std::min(samples.size(), expected.size());
}

double plastic(const std::vector<Sample> &samples, const std::size_t from, const std::size_t to)
{
    double sum{0.};
    for (std::size_t i = from + 1; i <= to; ++i)
        sum += samples[i].section * (samples[i].point - samples[i - 1].point).norm();
    return sum;
}

double plastic(const std::vector<Sample> &samples) { return plastic(samples, 0, samples.size() - 1); }

} // namespace

TEST_CASE("The pieces of a path of the crossing order add up to it", "[Routes][Geometry][Inside]")
{
    for (const Thin &wall : {Pot, Small, Fine, Square}) {
        INFO(wall.name);
        const WallLayer layer{thin_layer(wall, thin_loops(wall), 3.)};
        const Built &built{layer.built};
        REQUIRE(built.start_to);
        REQUIRE(built.head_to);
        REQUIRE(built.end_from);
        CHECK(*built.start_to > 0);
        CHECK(*built.start_to < *built.head_to);
        CHECK(*built.head_to < *built.end_from);
        CHECK(*built.end_from + 1 < built.samples.size());

        // Today's head, body and end: today's samples, all of them, in all fields.
        const std::optional<Built> whole{join_inside(built, layer.loops, layer.shape, nullptr, false)};
        REQUIRE(whole);
        CHECK(whole->samples.size() == built.samples.size());
        CHECK(first_difference(whole->samples, built.samples) == built.samples.size());
        CHECK(whole->head_to == built.head_to);
        CHECK(whole->end_from == built.end_from);
        CHECK(whole->steepest_rise == built.steepest_rise);
        CHECK(whole->steepest_climb == built.steepest_climb);
        CHECK(whole->tightest_bend == built.tightest_bend);
        const std::optional<Built> cut{join_inside(built, layer.loops, layer.shape, nullptr, true)};
        REQUIRE(cut);
        CHECK(cut->samples.size() == *built.end_from + 1);
        CHECK(first_difference(cut->samples, built.samples) == cut->samples.size());

        // B lies at x0 on M: the outer line's second passage begins beside the seam, on M, and the end lies two laps on.
        const LoopLine &middle{layer.loops[1]};
        const double second{arc_of(middle, at_arc(layer.loops[2], layer.seam))};
        const Vec2d b{built.samples[*built.end_from].point};
        CHECK(std::abs(way(middle, second + layer.span.x0, arc_of(middle, b))) < 0.01);
        CHECK(std::abs(beside(middle, b)) < 0.002);

        // P': half the end's length behind the middle of the start, which lies half a link before the seam.
        const double onto{on_external(wall.link, layer.loops[2].arc.back(), middle.arc.back(), layer.loops[2].arc.back())};
        const double centre{arc_of(middle, at_arc(layer.loops[2], layer.seam - onto / 2.))};
        const double behind{(layer.span.x1 - layer.span.x0) / 2.};
        CHECK(way(middle, centre, arc_of(middle, built.samples[*built.head_to].point)) > behind - 0.05);
        CHECK(way(middle, centre, arc_of(middle, built.samples[*built.head_to - 1].point)) < behind + 0.05);
    }
}

TEST_CASE("A climbing head starts where the layer below is cut and comes over to its own line",
    "[Routes][Geometry][Inside]")
{
    for (const Thin &wall : {Pot, Square}) {
        for (const double lean : {0., 0.03, -0.03, 0.1, -0.1}) {
            INFO(wall.name << ", lean " << lean);
            const Change change{change_of(wall, lean)};
            const std::vector<Sample> &samples{change.joined.samples};
            REQUIRE(change.joined.head_to);
            const std::size_t head_to{*change.joined.head_to};
            CHECK((samples.front().point - change.cut.samples.back().point).norm() == 0.);
            CHECK(samples.front().z == 0.);
            // The body and the end are today's.
            const Built &today{change.upper.built};
            const std::size_t rest{samples.size() - head_to};
            REQUIRE(today.samples.size() > rest);
            const std::vector<Sample> behind(samples.begin() + head_to + 1, samples.end());
            const std::vector<Sample> expected(today.samples.end() - (rest - 1), today.samples.end());
            CHECK(first_difference(behind, expected) == expected.size());
            CHECK((samples[head_to].point - today.samples[today.samples.size() - rest].point).norm() == 0.);

            const LoopLine &middle{change.upper.loops[1]};
            const double from{arc_of(middle, change.end.b)};
            const auto x_of = [&](const Vec2d &point) { return way(middle, from, arc_of(middle, point)); };
            const double s{x_of(today.samples.front().point)}, t{x_of(today.samples[*today.start_to].point)};
            const double p{x_of(change.end.p)};
            CHECK(s > 0.);
            CHECK(t < p);
            const double half{0.5 * change.upper.loops[1].attributes.front().mm3_per_mm};
            double least{1e9}, most{0.}, previous_x{0.}, previous_beside{beside(middle, samples.front().point)};
            CHECK(previous_beside == Approx(-lean).margin(0.002));
            double previous_aside{0.};
            for (std::size_t i = 1; i <= head_to; ++i) {
                const Sample &sample{samples[i]};
                const double x{previous_x + way(middle, arc_of(middle, samples[i - 1].point), arc_of(middle, sample.point))};
                INFO("sample " << i << " at x " << x);
                CHECK(sample.section > 0.);
                CHECK(sample.z >= samples[i - 1].z - 1e-12);
                CHECK(sample.z <= 0.5 + 1e-12);
                CHECK(sample.height == 0.5);
                CHECK(sample.t >= samples[i - 1].t);
                if (x <= p + 0.01) {
                    least = std::min(least, sample.section / half);
                    most = std::max(most, sample.section / half);
                }
                // Over from the layer below's line by its share of the way, then on its own with the bead's place
                // beside it.
                const double side{beside(middle, sample.point)};
                const double aside{Joined::inside_at(x, s, t, p, change.upper.shape.steepness,
                    change.upper.shape.tuning.inside_aside, change.upper.shape.tuning.inside_aside_length).aside};
                CHECK(std::abs(side - previous_beside) <=
                    std::abs(lean) * std::max(0., std::min(x, s) - previous_x) / s + std::abs(aside - previous_aside) +
                        0.002);
                if (x > s + 0.01)
                    CHECK(side == Approx(aside).margin(0.002));
                previous_x = x;
                previous_beside = side;
                previous_aside = aside;
            }
            // One steady bead: the narrowing end and the start which widens.
            CHECK(least > 0.85);
            CHECK(most < 1.15);
            CHECK(samples[head_to].z == 0.5);
        }
    }
}

TEST_CASE("The four forms of a path have a limit per element, the climb's on the climb alone",
    "[Routes][Geometry][Inside]")
{
    const Change change{change_of(Pot, 0.03)};
    const std::optional<Built> middle{
        join_inside(change.upper.built, change.upper.loops, change.upper.shape, &change.end, true)};
    REQUIRE(middle);
    // A climbing head is not made of a climbing head.
    CHECK_FALSE(join_inside(change.joined, change.upper.loops, change.upper.shape, &change.end, false));
    // Its end can be cut later.
    const std::optional<Built> later{join_inside(change.joined, change.upper.loops, change.upper.shape, nullptr, true)};
    REQUIRE(later);
    CHECK(later->samples.size() == middle->samples.size());
    CHECK(first_difference(later->samples, middle->samples) == middle->samples.size());

    struct Form
    {
        const char *name;
        const Built *built;
        bool climbs;
    };
    for (const Form &form : {Form{"today", &change.upper.built, false}, Form{"cut", &change.cut, false},
             Form{"climbing", &change.joined, true}, Form{"climbing and cut", &*middle, true}}) {
        INFO(form.name);
        std::vector<Limit> limits;
        const std::vector<LoopLine> &loops{form.built == &change.cut ? change.lower.loops : change.upper.loops};
        const auto path{to_smooth_path(form.built->samples, loops, Pot.layer, &limits)};
        REQUIRE(limits.size() == path.size());
        double climbed{0.};
        std::size_t climbing{0}, first{path.size()}, last{0};
        for (std::size_t i = 0; i < path.size(); ++i) {
            if (!limits[i].climb)
                continue;
            ++climbing;
            first = std::min(first, i);
            last = i;
            CHECK(limits[i].climbs);
            for (std::size_t k = 1; k < path[i].path.size(); ++k) {
                CHECK(path[i].path[k].height_fraction >= path[i].path[k - 1].height_fraction);
                climbed += unscaled<double>((path[i].path[k].point - path[i].path[k - 1].point).cast<double>().norm());
            }
        }
        if (!form.climbs) {
            CHECK(climbing == 0);
            CHECK(form.built->steepest_climb == 0.);
            continue;
        }
        REQUIRE(climbing > 0);
        CHECK(climbing == last - first + 1);
        CHECK(climbed == Approx(Pot.link).margin(0.45));
        // From the top of the layer below (a layer under the top of this one) to half a layer above it: the fractions
        // of a bead of half the layer are -1 and 0 there.
        CHECK(path[first].path.front().height_fraction == Approx(-1.).margin(1e-6));
        CHECK(path[last].path.back().height_fraction == Approx(0.).margin(1e-6));
        for (std::size_t i = 0; i < first; ++i)
            for (const auto &segment : path[i].path)
                CHECK(segment.height_fraction == Approx(-1.).margin(1e-6));
        // Half a layer over 5 mm on the S-curve of steepness 12, whose steepest part is 3 times its mean.
        CHECK(form.built->steepest_climb == Approx(0.5 * 3.0148 / Pot.link).margin(0.01));
        CHECK(form.built->steepest_rise == change.upper.built.steepest_rise);
    }
}

TEST_CASE("The seam of the next layer puts its start on the end of the one below", "[Routes][Geometry][Inside]")
{
    std::size_t built_at_link[]{0, 0, 0};
    for (const Thin &of : {Pot, Small, Square}) {
        const WallLayer lower{thin_layer(of, thin_loops(of), 3.)};
        const std::optional<InsideEnd> end{inside_end(lower.built, lower.loops, of.layer)};
        REQUIRE(end);
        const double links[]{3., 5., 10.};
        for (std::size_t k = 0; k < 3; ++k) {
            Thin wall{of};
            wall.link = links[k];
            INFO(wall.name << ", link " << wall.link);
            const std::vector<LoopLine> loops{thin_loops(wall)};
            const LoopLine &e{loops[2]}, &m{loops[1]};
            Shape shape{lower.shape};
            shape.link = wall.link;
            const std::optional<Vec2d> found{inside_seam(*end, loops, shape)};
            REQUIRE(found);
            const Vec2d seam{*found};
            CHECK((at_arc(e, arc_of(e, seam)) - seam).norm() < 1e-9);

            // The middle of the end below, on M: where the middle of the start has to lie.
            const double b{arc_of(m, end->b)};
            const double length{way(m, b, arc_of(m, end->p))};
            const Vec2d middle{at_arc(m, b + length / 2.)};
            // The link onto E is as long on the line half way between E and M, and ends half of it behind its middle:
            // on a side of the square that is as much of E, round a circle more by the ratio of the two.
            const double of_e{wall.facets > 0 ? e.arc.back() / ((e.arc.back() + m.arc.back()) / 2.) : 1.};
            CHECK(way(e, arc_of(e, middle), arc_of(e, seam)) == Approx(wall.link / 2. * of_e).margin(0.005));

            // Where the slicer builds it: the link onto E ends at the seam, and the start's middle is there.
            Request request{{}, 0.,
                {wall.link, wall.link * DefaultOverlapPercent / 100., DefaultRampLength, 0., DefaultSigmoidSteepness}};
            for (const LoopLine &loop : loops)
                request.lengths.push_back(loop.arc.back());
            request.thin = ThinWall{};
            const double s_e{wall.spacing_of(wall.outer)}, s_m{wall.spacing_of(wall.middle)},
                s_h{wall.spacing_of(wall.hole)};
            const std::optional<CrossingSpan> span{crossing_span(
                {wall.layer * s_e, wall.layer * s_m, wall.layer * s_h, s_e, s_m, s_h, wall.outer, wall.layer,
                    NozzleFlatDiameter},
                shape, DefaultJointFlowPercent / 100.)};
            if (!span)
                continue;
            const CrossingPlan planned{half_height_crossing(request, *span)};
            if (!planned.plan)
                continue;
            const std::optional<Built> built{build(loops, *planned.plan, shape, arc_of(e, seam))};
            if (!built)
                continue;
            ++built_at_link[k];
            double nearest{1e9};
            for (const Sample &sample : built->samples)
                if (sample.loop == 2)
                    nearest = std::min(nearest, (sample.point - seam).norm());
            CHECK(nearest < 0.01);
            REQUIRE(built->start_to);
            const double s{way(m, b, arc_of(m, built->samples.front().point))};
            const double t{way(m, b, arc_of(m, built->samples[*built->start_to].point))};
            CHECK((s + t) / 2. == Approx(length / 2.).margin(0.005));
        }
    }
    // On how many of the three walls the path was built and checked, by link length.
    CHECK(built_at_link[0] == 3);
    CHECK(built_at_link[1] == 3);
    CHECK(built_at_link[2] > 0);
}

TEST_CASE("The cut layer and the joined one have the plastic of both today", "[Routes][Geometry][Inside]")
{
    for (const Thin &wall : {Pot, Small, Square}) {
        for (const double lean : {0., 0.1, -0.1}) {
            INFO(wall.name << ", lean " << lean);
            const Change change{change_of(wall, lean)};
            const Built &lower{change.lower.built}, &upper{change.upper.built};
            const double today{plastic(lower.samples) + plastic(upper.samples)};
            const double made{plastic(change.cut.samples) + plastic(change.joined.samples)};
            CHECK(made == Approx(today).epsilon(0.001));
            // Of the joint alone: the end below and the head up to where the body goes on. The start bead comes in
            // from the side today and lies straight on M here, with its plastic per mm of wall.
            const double joint_today{plastic(lower.samples, *lower.end_from, lower.samples.size() - 1) +
                plastic(upper.samples, 0, upper.samples.size() - (change.joined.samples.size() - *change.joined.head_to))};
            CHECK(plastic(change.joined.samples, 0, *change.joined.head_to) ==
                Approx(joint_today).epsilon(0.005));
        }
    }
}

TEST_CASE("A layer is not joined where its path does not take it", "[Routes][Geometry][Inside]")
{
    const Change change{change_of(Pot)};
    const WallLayer &upper{change.upper};

    // Another seam: its start does not lie on the end below.
    const WallLayer elsewhere{thin_layer(Pot, thin_loops(Pot), 40.)};
    CHECK_FALSE(join_inside(elsewhere.built, elsewhere.loops, elsewhere.shape, &change.end, false));
    // The two run in different directions.
    InsideEnd other{change.end};
    other.clockwise = !other.clockwise;
    CHECK_FALSE(join_inside(upper.built, upper.loops, upper.shape, &other, false));
    // A path without the places to cut it.
    Built plain{upper.built};
    plain.end_from.reset();
    CHECK_FALSE(join_inside(plain, upper.loops, upper.shape, nullptr, true));
    CHECK_FALSE(inside_end(plain, upper.loops, Pot.layer));
    // What is cut has no end to hand up.
    CHECK_FALSE(inside_end(change.cut, change.lower.loops, Pot.layer));
    CHECK_FALSE(join_inside(change.cut, change.lower.loops, change.lower.shape, nullptr, true));
}

TEST_CASE("The climb inside a thin wall says nothing outside what the model has read", "[Routes][Geometry][Inside]")
{
    using Joined::ClimbVerdict;
    const auto verdict = [](const double h, const double e, const double m, const double hole, const double link,
                             const double k) { return Joined::inside_climb_model(h, e, m, hole, link, k); };
    // W1 to W4 of RESULTS-01.
    CHECK(verdict(0.2, 0.48, 0.61, 0.48, 5., 12.) == ClimbVerdict::Joins);
    CHECK(verdict(0.15, 0.45, 0.65, 0.45, 5., 12.) == ClimbVerdict::Joins);
    CHECK(verdict(0.2, 0.45, 0.67, 0.45, 5., 12.) == ClimbVerdict::Joins);
    // The ends of RESULTS-01's range rows.
    for (const double h : {0.14, 0.30})
        CHECK(verdict(h, 0.48, 0.61, 0.48, 5., 12.) == ClimbVerdict::Joins);
    for (const double m : {0.55, 0.70})
        CHECK(verdict(0.2, 0.48, m, 0.48, 5., 12.) == ClimbVerdict::Joins);
    CHECK(verdict(0.2, 0.42, 0.61, 0.50, 3., 20.) == ClimbVerdict::Joins);
    // One value out of range at a time.
    for (const double h : {0.13, 0.31})
        CHECK(verdict(h, 0.48, 0.61, 0.48, 5., 12.) == ClimbVerdict::NoResult);
    for (const double m : {0.54, 0.71})
        CHECK(verdict(0.2, 0.48, m, 0.48, 5., 12.) == ClimbVerdict::NoResult);
    for (const double face : {0.41, 0.51}) {
        CHECK(verdict(0.2, face, 0.61, 0.48, 5., 12.) == ClimbVerdict::NoResult);
        CHECK(verdict(0.2, 0.48, 0.61, face, 5., 12.) == ClimbVerdict::NoResult);
    }
    for (const double link : {2.9, 5.1})
        CHECK(verdict(0.2, 0.48, 0.61, 0.48, link, 12.) == ClimbVerdict::NoResult);
    for (const double k : {11.9, 20.1})
        CHECK(verdict(0.2, 0.48, 0.61, 0.48, 5., k) == ClimbVerdict::NoResult);
}

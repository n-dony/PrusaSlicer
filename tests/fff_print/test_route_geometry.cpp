// Continuous routes: points, flow and height.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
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

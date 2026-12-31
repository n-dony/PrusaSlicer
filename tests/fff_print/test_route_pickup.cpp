// Continuous routes: a small loop picked up from the line beside it (STEP-52, STEP-53).

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RoutePickup.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

constexpr double LayerHeight{0.15};
constexpr double Width{0.45};
constexpr PickupShape Shapes[]{PickupShape::UTurn, PickupShape::Crossing, PickupShape::CrossingHalf};

double spacing(const double width)
{
    return Flow::rounded_rectangle_extrusion_spacing(float(width), float(LayerHeight));
}

ExtrusionAttributes attributes(const double width, const ExtrusionRole role = ExtrusionRole::Perimeter)
{
    return {role, ExtrusionFlow{LayerHeight * spacing(width), float(width), float(LayerHeight)}};
}

// A vertex and the width of the segment which ends there.
struct WPoint
{
    double x, y, width{Width};
};

// A closed loop through the points, which are not repeated at the end.
LoopLine loop_of(const std::vector<WPoint> &points, const ExtrusionRole role = ExtrusionRole::Perimeter)
{
    std::vector<Vec2d> vertices;
    std::vector<ExtrusionAttributes> segments;
    for (std::size_t i = 0; i < points.size(); ++i) {
        vertices.emplace_back(points[i].x, points[i].y);
        segments.push_back(attributes(points[(i + 1) % points.size()].width, role));
    }
    vertices.push_back(vertices.front());
    return make_loop_line(vertices, segments);
}

// The loop the other way round, from the same point.
LoopLine reversed(const LoopLine &line)
{
    std::vector<Vec2d> points{line.points.rbegin(), line.points.rend()};
    std::vector<ExtrusionAttributes> segments{line.attributes.rbegin(), line.attributes.rend()};
    return make_loop_line(points, segments);
}

// Once round line `line` from its start at `level`, with all its vertices, added to the path.
void lap(std::vector<Sample> &samples, const std::vector<LoopLine> &lines, const std::size_t line, const Level level)
{
    const LoopLine &loop{lines[line]};
    const double height{level == Level::Full ? 1. : 0.5};
    const double z{level == Level::Lower ? 0.5 : 1.};
    const Sample start{
        loop.points.front(), 0., loop.attributes.front().mm3_per_mm * height, z, line, 0, height};
    if (samples.empty())
        samples.push_back(start);
    else if ((samples.back().point - start.point).norm() > 1e-9) { // a step from the line before
        Sample step{start};
        step.t = samples.back().t + (samples.back().point - start.point).norm();
        step.bend = 4.;
        samples.push_back(step);
    }
    for (std::size_t i = 0; i < loop.attributes.size(); ++i) {
        const double t{samples.back().t + (loop.points[i + 1] - loop.points[i]).norm()};
        samples.push_back({loop.points[i + 1], t, loop.attributes[i].mm3_per_mm * height, z, line, i, height});
    }
}

std::vector<Sample> halves_of(const std::vector<LoopLine> &lines, const std::size_t line = 0)
{
    std::vector<Sample> samples;
    lap(samples, lines, line, Level::Lower);
    lap(samples, lines, line, Level::Upper);
    return samples;
}

// Changes what of the path on the level `z` lies on the side y = 0 between x = low and x = high.
void change(
    std::vector<Sample> &samples, const double z, const double low, const double high,
    const std::function<void(Sample &)> &apply
)
{
    std::vector<Sample> result{samples.front()};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &from{samples[i - 1]};
        const Sample &to{samples[i]};
        if (to.z != z || std::abs(from.point.y()) > 1e-9 || std::abs(to.point.y()) > 1e-9) {
            result.push_back(to);
            continue;
        }
        std::vector<double> cuts{1.};
        for (const double x : {low, high}) {
            const double u{(x - from.point.x()) / (to.point.x() - from.point.x())};
            if (u > 0. && u < 1.)
                cuts.push_back(u);
        }
        std::sort(cuts.begin(), cuts.end());
        double before{0.};
        for (const double u : cuts) {
            Sample piece{to};
            piece.point = from.point + (to.point - from.point) * u;
            piece.t = from.t + (to.t - from.t) * u;
            const double middle{from.point.x() + (to.point.x() - from.point.x()) * (before + u) / 2.};
            if (middle > low && middle < high)
                apply(piece);
            result.push_back(piece);
            before = u;
        }
    }
    samples = result;
}

// Marks it as a step.
void block(std::vector<Sample> &samples, const double z, const double low, const double high)
{
    change(samples, z, low, high, [](Sample &sample) { sample.bend = 4.; });
}

// One pick-up of a path: the samples of its first step, of the loop and of its second step.
struct Cut
{
    Vec2d from;       // where the path leaves the host
    std::size_t at{}; // the first sample of the pick-up
    std::vector<Sample> first{}, loop{}, second{};
    Vec2d a() const { return first.back().point; } // the end of the first step, on the small loop
    Vec2d b() const { return loop.back().point; }  // the start of the second one
    Vec2d to() const { return second.back().point; }
};

std::vector<Cut> cuts_of(const std::vector<Sample> &samples)
{
    std::vector<Cut> cuts;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        if (!samples[i].pickup)
            continue;
        if (!samples[i - 1].pickup)
            cuts.push_back({samples[i - 1].point, i});
        Cut &cut{cuts.back()};
        const bool step{std::isfinite(samples[i].bend)};
        (!step ? cut.loop : cut.loop.empty() ? cut.first : cut.second).push_back(samples[i]);
    }
    for (const Cut &cut : cuts) {
        REQUIRE(!cut.first.empty());
        REQUIRE(!cut.loop.empty());
        REQUIRE(!cut.second.empty());
    }
    return cuts;
}

double distance_to(const Vec2d &a, const Vec2d &b, const Vec2d &point)
{
    const Vec2d along{b - a};
    const double u{std::clamp((point - a).dot(along) / along.squaredNorm(), 0., 1.)};
    return (a + along * u - point).norm();
}

double distance_to(const LoopLine &line, const Vec2d &point)
{
    double nearest{std::numeric_limits<double>::infinity()};
    for (std::size_t i = 0; i + 1 < line.points.size(); ++i)
        nearest = std::min(nearest, distance_to(line.points[i], line.points[i + 1], point));
    return nearest;
}

// Section x length of the path.
double plastic(const std::vector<Sample> &samples)
{
    double sum{0.};
    for (std::size_t i = 1; i < samples.size(); ++i)
        sum += (samples[i].point - samples[i - 1].point).norm() * samples[i].section;
    return sum;
}

double plastic(const LoopLine &line)
{
    double sum{0.};
    for (std::size_t i = 0; i < line.attributes.size(); ++i)
        sum += (line.arc[i + 1] - line.arc[i]) * line.attributes[i].mm3_per_mm;
    return sum;
}

bool t_never_falls(const std::vector<Sample> &samples)
{
    for (std::size_t i = 1; i < samples.size(); ++i)
        if (samples[i].t < samples[i - 1].t)
            return false;
    return true;
}

bool same_path(const std::vector<Sample> &a, const std::vector<Sample> &b, const double tolerance = 0.)
{
    return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(), [tolerance](const Sample &x, const Sample &y) {
        return (x.point - y.point).norm() <= tolerance && std::abs(x.section - y.section) <= tolerance &&
            x.loop == y.loop && x.z == y.z && x.bend == y.bend;
    });
}

// The host and the pick-up of two passes: one below the other.
void check_same_xy(const std::vector<Cut> &cuts)
{
    REQUIRE(cuts.size() == 2);
    const auto points = [](const Cut &cut) {
        std::vector<Vec2d> result{cut.from};
        for (const auto *part : {&cut.first, &cut.loop, &cut.second})
            for (const Sample &sample : *part)
                result.push_back(sample.point);
        return result;
    };
    const std::vector<Vec2d> lower{points(cuts[0])}, upper{points(cuts[1])};
    REQUIRE(lower.size() == upper.size());
    for (std::size_t i = 0; i < lower.size(); ++i)
        CHECK((lower[i] - upper[i]).norm() < 1e-6);
}

// The path has no jump: what is not a step runs along the host or along the small loop, and the steps begin and
// end on them.
void check_on_lines(const std::vector<Sample> &samples, const LoopLine &host, const LoopLine &small)
{
    for (std::size_t i = 1; i < samples.size(); ++i) {
        if (std::isfinite(samples[i].bend))
            continue;
        const Vec2d middle{(samples[i - 1].point + samples[i].point) / 2.};
        CHECK(distance_to(samples[i].pickup ? small : host, middle) < 0.001);
    }
    for (const Cut &cut : cuts_of(samples)) {
        CHECK(distance_to(host, cut.from) < 0.001);
        CHECK(distance_to(small, cut.a()) < 0.001);
        CHECK(distance_to(small, cut.b()) < 0.001);
        CHECK(distance_to(host, cut.to()) < 0.001);
    }
}

// The plastic after a pick-up against that of the path and of the small loop printed on its own: never more,
// and less by at most `lacks` spacings of line per pass. `loops`: how many small loops were picked up.
void check_plastic(
    const double before, const std::vector<Sample> &after, const LoopLine &small, const double mean_spacing,
    const double lacks, const double loops = 1.
)
{
    const double missing{before + plastic(small) * loops - plastic(after)};
    CHECK(missing >= -1e-6);
    CHECK(missing <= lacks * mean_spacing * mean_spacing * LayerHeight * loops + 1e-6);
}

// What a pick-up may lack where the lines are one spacing apart (STEP-52, STEP-53).
double lacks_at_one_spacing(const PickupShape shape) { return shape == PickupShape::UTurn ? 0. : 0.2; }

// The fin of the hand made test print (fin_shape.py of routes-baseline/uturn-test, the rocket fin at Z 102.5, in
// the local frame of that script): the first internal of its wall and the small loop in the fin head.
std::vector<WPoint> local(const std::vector<WPoint> &points)
{
    std::vector<WPoint> result;
    for (const WPoint &point : points)
        result.push_back({std::round((point.x - 131.975) * 1000.) / 1000.,
            std::round((point.y - 125.17) * 1000.) / 1000., point.width});
    return result;
}

LoopLine fin_first_internal()
{
    const std::vector<WPoint> stem_and_head{local({
        {132.258, 123.960, 0.598}, {132.259, 124.325, 0.624}, {132.259, 124.691, 0.649}, {132.302, 124.826, 0.677},
        {132.345, 124.961, 0.704}, {132.294, 125.087, 0.704}, {132.276, 125.222, 0.704}, {132.271, 125.324, 0.671},
        {132.265, 125.425, 0.637}, {132.258, 126.312, 0.603}, {132.315, 126.419, 0.598}, {132.372, 126.527, 0.549},
        {132.428, 126.634, 0.499}, {132.534, 126.755, 0.450}, {132.640, 126.821, 0.489}, {132.746, 126.887, 0.528},
        {132.853, 126.953, 0.567}, {132.959, 127.019, 0.606}, {133.254, 127.019, 0.606}, {133.254, 127.593, 0.606},
        {133.140, 127.590, 0.606}, {133.026, 127.592, 0.606}, {132.912, 127.600, 0.606}, {132.799, 127.613, 0.606},
        {132.639, 127.632, 0.567}, {132.479, 127.652, 0.528}, {132.319, 127.671, 0.489}, {131.387, 127.671, 0.450},
        {131.332, 127.651, 0.491}, {131.276, 127.630, 0.532}, {131.220, 127.610, 0.573}, {131.164, 127.589, 0.614},
        {130.696, 127.593, 0.614}, {130.696, 127.019, 0.606}, {131.089, 127.014, 0.610}, {131.109, 126.987, 0.610},
        {131.130, 126.959, 0.570}, {131.151, 126.932, 0.530}, {131.172, 126.905, 0.490}, {131.490, 126.694, 0.450},
        {131.558, 126.565, 0.499}, {131.625, 126.437, 0.549}, {131.692, 126.309, 0.598}, {131.684, 125.727, 0.636},
        {131.675, 125.145, 0.675}, {131.596, 124.977, 0.705}, {131.650, 124.862, 0.705}, {131.674, 124.738, 0.705},
        {131.683, 124.654, 0.670}, {131.691, 124.571, 0.635}, {131.692, 123.960, 0.600},
    })};
    std::vector<WPoint> root{local({
        {131.692, 123.960, 0.600}, {131.617, 123.825, 0.598}, {131.543, 123.690, 0.549}, {131.468, 123.555, 0.499},
        {131.143, 123.354, 0.450}, {130.578, 123.303, 0.450}, {130.270, 123.327, 0.450}, {129.994, 123.493, 0.450},
        {129.842, 123.765, 0.450}, {129.826, 123.882, 0.450}, {129.906, 124.407, 0.450}, {130.050, 124.721, 0.450},
        {129.904, 124.727, 0.450}, {129.759, 124.738, 0.450}, {129.614, 124.754, 0.450}, {129.470, 124.776, 0.450},
        {129.327, 124.803, 0.450}, {129.189, 124.826, 0.450}, {129.051, 124.845, 0.450},
    })};
    root.erase(std::remove_if(root.begin(), root.end(), [](const WPoint &point) { return point.x < -2.40; }),
        root.end());

    // The closed wall of 14 x 8 round it, one spacing inside its external, with the fin in its top side.
    const double inset{spacing(Width)}, radius{3. - inset};
    const double half{7.}, cx{4.}, low{-5.}, high{-3.};
    std::vector<WPoint> points{{-half + inset, -4.}, {-half + inset, low}};
    const auto corner = [&points, radius](const double x, const double y, const double from) {
        for (int i = 1; i <= 8; ++i) {
            const double angle{from + PI / 2. * i / 8};
            points.push_back({x + radius * std::cos(angle), y + radius * std::sin(angle)});
        }
    };
    corner(-cx, low, PI);
    points.push_back({cx, -8. + inset});
    corner(cx, low, 1.5 * PI);
    points.push_back({half - inset, high});
    corner(cx, high, 0.);
    points.push_back({3.4, -inset});
    for (std::size_t i = root.size(); i-- > 0;) // mirrored and reversed: a width stays with its segment
        points.push_back({-root[i].x, root[i].y, root[std::min(i + 1, root.size() - 1)].width});
    points.insert(points.end(), stem_and_head.begin() + 1, stem_and_head.end());
    points.insert(points.end(), root.begin() + 1, root.end());
    points.push_back({-3.4, -inset});
    points.push_back({-cx, -inset});
    corner(-cx, high, 0.5 * PI);
    return loop_of(points);
}

LoopLine fin_small_loop()
{
    return loop_of(local({
        {131.975, 126.570, 0.432}, {132.135, 126.941, 0.432}, {132.249, 127.039, 0.432}, {132.371, 127.125, 0.432},
        {132.501, 127.200, 0.432}, {132.637, 127.262, 0.432}, {131.387, 127.258, 0.432}, {131.816, 126.941, 0.432},
        {131.952, 126.625, 0.432},
    }));
}

// The mean spacing of the two at the head of the fin.
const double FinSpacing{(spacing(0.45) + spacing(0.432)) / 2.};
const Vec2d FinTip{0., 1.4}, FinRight{0.662, 2.092}, FinLeft{-0.588, 2.088};

std::size_t index_of(const std::vector<Sample> &samples, const Vec2d &point)
{
    const auto found{std::find_if(samples.begin(), samples.end(),
        [&point](const Sample &sample) { return (sample.point - point).norm() < 0.001; })};
    REQUIRE(found != samples.end());
    return std::size_t(found - samples.begin());
}

void check_near(const Vec2d &point, const double x, const double y)
{
    INFO("point " << point.x() << " " << point.y() << ", wanted " << x << " " << y);
    CHECK((point - Vec2d{x, y}).norm() < 0.03);
}

// A wall line of constant width, counter-clockwise, with its top side on y = 0 from x = 10 to x = -10.
LoopLine long_host() { return loop_of({{-10., -6.}, {10., -6.}, {10., 0.}, {-10., 0.}}); }

// A small rectangle of `length` x `depth` beside that side, counter-clockwise: below it (side -1) its facing
// side runs the way of the host, above it (side 1) against it. `apart`: in spacings.
LoopLine small_rectangle(
    const double length, const double depth = 0.8, const double side = -1., const double x = 0.,
    const double apart = 1.
)
{
    const double near{side * apart * spacing(Width)}, far{side * (apart * spacing(Width) + depth)};
    const double low{std::min(near, far)}, high{std::max(near, far)};
    return loop_of({{x - length / 2., low}, {x + length / 2., low}, {x + length / 2., high}, {x - length / 2., high}});
}

using Widths = std::function<double(double)>; // mm, by x

// A wall line as long_host(), with these widths along its top side.
LoopLine host_of(const Widths &width)
{
    std::vector<WPoint> points{{-10., -6.}, {10., -6.}, {10., 0.}};
    for (int i = 40; i >= -40; --i)
        points.push_back({i * 0.1, 0., width(i * 0.1 + 0.05)});
    points.push_back({-10., 0.});
    return loop_of(points);
}

// A small loop below it: its facing side `apart` mean spacings from the host everywhere.
LoopLine small_of(const Widths &host, const Widths &width, const double apart = 1.)
{
    std::vector<WPoint> points{{-1.2, -1.8}, {1.2, -1.8}};
    for (int i = 12; i >= -12; --i) {
        const double x{i * 0.1};
        points.push_back({x, -apart * (spacing(host(x)) + spacing(width(x))) / 2., width(x + 0.05)});
    }
    return loop_of(points);
}

Widths constant(const double width)
{
    return [width](double) { return width; };
}

// Widths of Arachne, 0.39 to 0.68.
Widths wave(const double phase)
{
    return [phase](const double x) { return 0.535 + 0.145 * std::sin(2. * x + phase); };
}

LoopLine wavy_host() { return host_of(wave(0.)); }
LoopLine wavy_small() { return small_of(wave(0.), wave(1.5)); }

// The loops of a square wall of 30 x 30, innermost first.
std::vector<LoopLine> squares()
{
    std::vector<LoopLine> loops;
    for (int i = 2; i >= 0; --i) {
        const double half{15. - i * spacing(Width)};
        loops.push_back(loop_of({{-half, -half}, {half, -half}, {half, half}, {-half, half}},
            i == 0 ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter));
    }
    return loops;
}

// A small loop below the long host whose facing side is a zigzag at `angle` degrees to it.
LoopLine zigzag(const double angle)
{
    const double swing{0.2 * std::tan(angle * PI / 180.) / 2.};
    std::vector<WPoint> points{{-1., -1.2}, {1., -1.2}};
    for (int i = 0; i <= 10; ++i)
        points.push_back({1. - 0.2 * i, -spacing(Width) + (i % 2 == 0 ? -swing : swing)});
    return loop_of(points);
}

// A piece of a path as its plastic lies: a strip of its width with square ends.
struct Strip
{
    Vec2d from, to;
    double width; // mm
    double fill;  // of the height of its level
    double arc;   // mm along its path, at `from`
};

// The strips of the path on the level `z`. A bead is as wide as its section over its height. On the spot two
// crossed steps share (closer than half a spacing to the other one) a step may have a share of its bead only,
// STEP-53: there it is as wide as the whole bead and fills that share of the height. It is never wider than the
// step is next to the spot, so that a step which lays more than its share fills more than that.
std::vector<Strip> strips_of(const std::vector<Sample> &samples, const double z, const PickupShape shape)
{
    const std::vector<Cut> cuts{cuts_of(samples)};
    const auto width_of = [&](const std::size_t i) {
        return samples[i].section / (samples[i].height * LayerHeight);
    };
    // Whether the segment ending at sample i of a step of `cut` is on the shared spot.
    const auto shared = [&](const std::size_t i, const Cut &cut, const bool second) {
        const Vec2d from{second ? cut.from : cut.b()}, to{second ? cut.a() : cut.to()}; // the other step
        const Vec2d middle{(samples[i - 1].point + samples[i].point) / 2.};
        return std::abs(cross2(Vec2d{(to - from).normalized()}, Vec2d{middle - from})) <
            (cut.from - cut.to()).norm() / 2.;
    };
    const auto bead_of = [&](const std::size_t i) {
        for (const Cut &cut : cuts) {
            const std::size_t loop{cut.at + cut.first.size()}, after{loop + cut.loop.size()};
            const std::size_t end{after + cut.second.size()};
            if (i < cut.at || i >= end || (i >= loop && i < after))
                continue;
            const bool second{i >= after};
            const double share{shape == PickupShape::CrossingHalf  ? 0.5 :
                               shape == PickupShape::Crossing && second ? double(MinFlowFraction) : 1.};
            if (share == 1. || !shared(i, cut, second))
                break;
            double sum{0.};
            int found{0};
            for (std::size_t j = i; j-- > (second ? after : cut.at);)
                if (!shared(j, cut, second)) {
                    sum += width_of(j);
                    ++found;
                    break;
                }
            for (std::size_t j = i + 1; j < (second ? end : loop); ++j)
                if (!shared(j, cut, second)) {
                    sum += width_of(j);
                    ++found;
                    break;
                }
            // A step which is one segment has no other bead than its own.
            return found > 0 ? std::min(sum / found, width_of(i) / share) : width_of(i);
        }
        return width_of(i);
    };
    std::vector<Strip> strips;
    double arc{0.};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &sample{samples[i]};
        const double length{(sample.point - samples[i - 1].point).norm()};
        if (sample.z == z && length > 0.) {
            const double width{bead_of(i)};
            strips.push_back({samples[i - 1].point, sample.point, width, width_of(i) / width, arc});
        }
        arc += length;
    }
    return strips;
}

// A loop printed on its own, at the height of the layer: it fills both levels.
std::vector<Strip> strips_of(const LoopLine &line)
{
    std::vector<Strip> strips;
    for (std::size_t i = 0; i < line.attributes.size(); ++i)
        strips.push_back({line.points[i], line.points[i + 1],
            line.attributes[i].mm3_per_mm / line.attributes[i].height, 1., line.arc[i]});
    return strips;
}

// The layers of plastic of one path at a point. Where a path covers it again within `spacing` of its own
// length, at a corner, that counts once, as in spot_check.py of the hand made test print. `round`: the length
// of a closed path.
double layers_at(const std::vector<Strip> &path, const Vec2d &point, const double spacing, const double round = 0.)
{
    struct Covering
    {
        double begin, end, fill;
    };
    std::vector<Covering> coverings;
    for (const Strip &strip : path) {
        const Vec2d along{strip.to - strip.from};
        const double length{along.norm()};
        const double at{(point - strip.from).dot(along) / length};
        if (at < 0. || at > length || std::abs(cross2(along, Vec2d{point - strip.from})) / length > strip.width / 2.)
            continue;
        if (!coverings.empty() && strip.arc - coverings.back().end < spacing) {
            coverings.back().end = strip.arc + length;
            coverings.back().fill = std::max(coverings.back().fill, strip.fill);
        } else
            coverings.push_back({strip.arc, strip.arc + length, strip.fill});
    }
    if (round > 0. && coverings.size() > 1 && coverings.front().begin + round - coverings.back().end < spacing) {
        coverings.front().fill = std::max(coverings.front().fill, coverings.back().fill);
        coverings.pop_back();
    }
    double layers{0.};
    for (const Covering &covering : coverings)
        layers += covering.fill;
    return layers;
}

// The mean layers on every spot of 0.4 mm, the bore of the nozzle, whose centre is on a grid of 0.02 mm over
// the window from `low` to `high`.
std::vector<double> spots(
    const Vec2d &low, const Vec2d &high, const std::function<double(const Vec2d &)> &layers
)
{
    constexpr double pixel{0.01};
    constexpr int radius{20}, step{2}; // pixels
    const int columns{int((high.x() - low.x()) / pixel) + 2 * radius + 1};
    const int rows{int((high.y() - low.y()) / pixel) + 2 * radius + 1};
    std::vector<double> raster;
    raster.reserve(std::size_t(columns) * std::size_t(rows));
    for (int row = 0; row < rows; ++row)
        for (int column = 0; column < columns; ++column)
            // Half a pixel off the corners, which lie on round numbers.
            raster.push_back(layers(low + Vec2d{column - radius + 0.37, row - radius + 0.41} * pixel));
    std::vector<double> result;
    for (int row = radius; row < rows - radius; row += step)
        for (int column = radius; column < columns - radius; column += step) {
            double sum{0.};
            int count{0};
            for (int y = -radius; y <= radius; ++y)
                for (int x = -radius; x <= radius; ++x)
                    if (x * x + y * y <= radius * radius) {
                        sum += raster[std::size_t(row + y) * std::size_t(columns) + std::size_t(column + x)];
                        ++count;
                    }
            result.push_back(sum / count);
        }
    return result;
}

} // namespace

TEST_CASE("A U-turn takes the small loop of the fin where the hand made print has it", "[Routes][Pickup]")
{
    std::vector<LoopLine> lines{fin_first_internal()};
    std::vector<Sample> samples{halves_of(lines)};
    const double before{plastic(samples)};
    const LoopLine small{fin_small_loop()};

    const PickupResult result{pick_up(samples, lines, small, {0}, PickupShape::UTurn)};
    CHECK(result.failure == PickupFailure::None);
    REQUIRE(result.joined);
    REQUIRE(lines.size() == 2);
    CHECK(lines.back().points == small.points);

    const std::vector<Cut> cuts{cuts_of(samples)};
    check_same_xy(cuts);
    for (const Cut &cut : cuts) {
        check_near(cut.from, 0.204, 2.501);
        check_near(cut.a(), 0.204, 2.091);
        check_near(cut.b(), -0.205, 2.089);
        check_near(cut.to(), -0.205, 2.501);
        // Right side down, tip, left side up.
        CHECK(index_of(cut.loop, FinRight) < index_of(cut.loop, FinTip));
        CHECK(index_of(cut.loop, FinTip) < index_of(cut.loop, FinLeft));
        // Two steps of one spacing with a full bead each.
        REQUIRE(cut.first.size() == 1);
        REQUIRE(cut.second.size() == 1);
        CHECK((cut.a() - cut.from).norm() == Approx(FinSpacing).margin(0.01));
        for (const Sample &step : {cut.first.front(), cut.second.front()}) {
            CHECK(step.section == Approx(LayerHeight * FinSpacing * step.height).epsilon(0.02));
            CHECK(step.bend == Approx(FinSpacing / 2.).margin(0.005));
        }
    }
    check_plastic(before, samples, small, FinSpacing, lacks_at_one_spacing(PickupShape::UTurn));
    check_on_lines(samples, lines[0], small);
    CHECK(t_never_falls(samples));
}

TEST_CASE("A crossing takes the small loop of the fin in the print direction of the host", "[Routes][Pickup]")
{
    for (const PickupShape shape : {PickupShape::Crossing, PickupShape::CrossingHalf}) {
        std::vector<LoopLine> lines{fin_first_internal()};
        std::vector<Sample> samples{halves_of(lines)};
        const double before{plastic(samples)};
        const LoopLine small{fin_small_loop()};
        REQUIRE(pick_up(samples, lines, small, {0}, shape).joined);

        const std::vector<Cut> cuts{cuts_of(samples)};
        check_same_xy(cuts);
        for (const Cut &cut : cuts) {
            check_near(cut.from, 0.204, 2.501);
            check_near(cut.a(), -0.205, 2.089);
            check_near(cut.b(), 0.204, 2.091);
            check_near(cut.to(), -0.205, 2.501);
            // Left side down, tip, right side up.
            CHECK(index_of(cut.loop, FinLeft) < index_of(cut.loop, FinTip));
            CHECK(index_of(cut.loop, FinTip) < index_of(cut.loop, FinRight));
            for (const auto *step : {&cut.first, &cut.second})
                for (const Sample &sample : *step)
                    CHECK(sample.bend == Approx(FinSpacing / 2.).margin(0.005));
        }
        // The crossed steps have the bead of the small loop, which is narrower than the line: a little more than
        // on lines of one width.
        check_plastic(before, samples, small, FinSpacing, 0.21);
        check_on_lines(samples, lines[0], small);
        CHECK(t_never_falls(samples));
    }
}

TEST_CASE("Where the two steps of a crossing cross, one bead lies in all", "[Routes][Pickup]")
{
    for (const PickupShape shape : {PickupShape::Crossing, PickupShape::CrossingHalf}) {
        INFO("half feed " << (shape == PickupShape::CrossingHalf));
        std::vector<LoopLine> lines{fin_first_internal()};
        std::vector<Sample> samples{halves_of(lines)};
        REQUIRE(pick_up(samples, lines, fin_small_loop(), {0}, shape).joined);
        const std::vector<Cut> cuts{cuts_of(samples)};
        REQUIRE(cuts.size() == 2);

        // A bead at the height of the layer: that of the small loop, which is narrower than the line. Crossed
        // steps have no more.
        const double full{LayerHeight * spacing(0.432)};
        double at_crossing{0.};
        for (const Cut &cut : cuts) {
            // Where the two steps cross.
            const Vec2d one{cut.a() - cut.from}, two{cut.to() - cut.b()};
            const Vec2d crossing{cut.from + one * (cross2(Vec2d{cut.b() - cut.from}, two) / cross2(one, two))};

            struct Step
            {
                Vec2d start;
                const std::vector<Sample> *samples;
                Vec2d other_start, other_end;
                bool gives_way; // lays less on the shared spot
                double share;   // of its bead there
            };
            const bool half{shape == PickupShape::CrossingHalf};
            for (const Step &step : {
                     Step{cut.from, &cut.first, cut.b(), cut.to(), half, half ? 0.5 : 1.},
                     Step{cut.b(), &cut.second, cut.from, cut.a(), true, half ? 0.5 : MinFlowFraction}}) {
                const double bead{full * step.samples->front().height};
                Vec2d from{step.start};
                double reduced{0.}, there{-1.};
                for (const Sample &sample : *step.samples) {
                    const bool less{sample.section < 0.9 * bead};
                    if (distance_to(from, sample.point, crossing) < 0.001)
                        there = sample.section;
                    if (less) {
                        reduced += (sample.point - from).norm();
                        // The ends of what gives way: half a spacing from the centre line of the other step.
                        const Vec2d along{(step.other_end - step.other_start).normalized()};
                        for (const Vec2d &end : {from, sample.point})
                            CHECK(std::abs(cross2(along, Vec2d{end - step.other_start})) ==
                                Approx(FinSpacing / 2.).margin(0.005));
                    } else
                        CHECK(sample.section == Approx(bead).epsilon(0.02));
                    from = sample.point;
                }
                CHECK(there == Approx(step.share * bead).epsilon(0.02));
                at_crossing += there;
                if (step.gives_way) {
                    CHECK(reduced > 0.38);
                    CHECK(reduced < 0.44);
                } else
                    CHECK(reduced == 0.);
            }
        }
        CHECK(at_crossing / full > 0.98);
        CHECK(at_crossing / full < 1.03);
    }
}

TEST_CASE("A pick-up keeps the two passes, the path and the plastic", "[Routes][Pickup]")
{
    struct Wall
    {
        const char *name;
        LoopLine host, small;
        double mean; // spacing
        bool wavy;
    };
    const Wall walls[]{
        {"classic", long_host(), small_rectangle(2.), spacing(Width), false},
        {"classic, facing side against the host", long_host(), small_rectangle(2., 0.8, 1.), spacing(Width), false},
        {"Arachne", wavy_host(), wavy_small(), spacing(0.535), true},
    };
    for (const Wall &wall : walls)
        for (const PickupShape shape : Shapes) {
            INFO(wall.name << ", shape " << int(shape));
            std::vector<LoopLine> lines{wall.host};
            std::vector<Sample> samples{halves_of(lines)};
            const double before{plastic(samples)};
            REQUIRE(pick_up(samples, lines, wall.small, {0}, shape).joined);
            REQUIRE(lines.size() == 2);

            const std::vector<Cut> cuts{cuts_of(samples)};
            check_same_xy(cuts);
            check_on_lines(samples, wall.host, wall.small);
            CHECK(t_never_falls(samples));
            // The pick-up is one spacing of the lines there long. On the wavy wall the loop slopes and its two ends
            // are at different distances from the host, and crossed steps take the narrowest line beside them.
            check_plastic(before, samples, wall.small, (cuts[0].from - cuts[0].to()).norm(),
                !wall.wavy ? lacks_at_one_spacing(shape) : shape == PickupShape::UTurn ? 0.3 : 0.85);
            for (std::size_t pass = 0; pass < cuts.size(); ++pass) {
                const Cut &cut{cuts[pass]};
                const double height{0.5}, z{pass == 0 ? 0.5 : 1.};
                Vec2d from{cut.a()};
                double loop_length{0.};
                for (const Sample &sample : cut.loop) {
                    CHECK(sample.section ==
                        Approx(lines[1].attributes[sample.segment].mm3_per_mm * height).epsilon(1e-9));
                    CHECK(sample.height == height);
                    loop_length += (sample.point - from).norm();
                    from = sample.point;
                }
                // The long way round.
                CHECK(loop_length > wall.small.arc.back() - 2. * wall.mean);
                CHECK(loop_length < wall.small.arc.back() - wall.mean / 2.);
                for (const auto *part : {&cut.first, &cut.loop, &cut.second})
                    for (const Sample &sample : *part) {
                        CHECK(sample.loop == 1);
                        CHECK(sample.pickup);
                        CHECK(sample.z == z);
                        CHECK(sample.height == height);
                        CHECK(sample.t == cut.first.front().t);
                    }
                // Along its facing side the loop keeps the print direction of the host with a crossing, not
                // with a U-turn.
                const bool with_host{(cut.to() - cut.from).dot(cut.loop.front().point - cut.a()) > 0.};
                CHECK(with_host == (shape != PickupShape::UTurn));
            }
        }
}

TEST_CASE("The winding of the small loop does not change the pick-up", "[Routes][Pickup]")
{
    const std::pair<LoopLine, LoopLine> walls[]{ // host, small loop
        {fin_first_internal(), fin_small_loop()},
        {long_host(), small_rectangle(2.)},
        {wavy_host(), wavy_small()},
    };
    for (const auto &[host, small] : walls)
        for (const PickupShape shape : Shapes) {
            std::vector<LoopLine> lines{host}, other_lines{host};
            std::vector<Sample> samples{halves_of(lines)}, other{samples};
            REQUIRE(pick_up(samples, lines, small, {0}, shape).joined);
            REQUIRE(pick_up(other, other_lines, reversed(small), {0}, shape).joined);
            CHECK(same_path(samples, other, 1e-6));
        }
}

TEST_CASE("A step at the middle of the stretch moves the pick-up along it", "[Routes][Pickup]")
{
    for (const PickupShape shape : Shapes) {
        std::vector<LoopLine> lines{long_host()};
        std::vector<Sample> samples{halves_of(lines)};
        block(samples, 0.5, -0.1, 0.1);
        REQUIRE(pick_up(samples, lines, small_rectangle(2.), {0}, shape).joined);
        const std::vector<Cut> cuts{cuts_of(samples)};
        check_same_xy(cuts); // the upper pass moves with the lower one
        // The host runs to the left. 0.1 mm stays between the pick-up and the step.
        for (const Cut &cut : cuts)
            CHECK((cut.to().x() >= 0.2 - 1e-9 || cut.from.x() <= -0.2 + 1e-9));
        check_on_lines(samples, long_host(), small_rectangle(2.));
    }
}

TEST_CASE("A step along the whole stretch keeps the pick-up off", "[Routes][Pickup]")
{
    for (const std::vector<double> &blocked : {std::vector<double>{0.5, 1.}, {0.5}, {1.}}) // the passes
        for (const PickupShape shape : Shapes) {
            INFO("blocked at z " << blocked.front() << ", " << blocked.size() << " passes, shape " << int(shape));
            std::vector<LoopLine> lines{long_host()};
            std::vector<Sample> samples{halves_of(lines)};
            for (const double z : blocked)
                block(samples, z, -1.5, 1.5);
            const std::vector<Sample> as_it_was{samples};
            const PickupResult result{pick_up(samples, lines, small_rectangle(2.), {0}, shape)};
            CHECK_FALSE(result.joined);
            CHECK(result.failure == PickupFailure::StepInTheWay);
            CHECK(same_path(samples, as_it_was));
            CHECK(lines.size() == 1);
        }
}

// Plan 2026-12-30-inside-climb-plan.md, STEP-02b: the ends of the pieces of a path which a layer change cuts and joins.
TEST_CASE("A pick-up keeps the marks of the path with their samples, and takes none", "[Routes][Pickup]")
{
    for (const PickupShape shape : Shapes) {
        INFO("shape " << int(shape));
        std::vector<LoopLine> lines{long_host()};
        std::vector<Sample> samples{halves_of(lines)};
        // One mark before the place of the pick-up in both passes, one between the passes and the last sample.
        std::size_t early{1}, middle{4}, last{samples.size() - 1};
        const std::vector<Sample> before{samples};
        const std::size_t early_was{early}, middle_was{middle}, last_was{last};
        REQUIRE(pick_up(samples, lines, small_rectangle(2.), {0}, shape, {}, 0., {&early, &middle, &last}).joined);
        REQUIRE(samples.size() > before.size());
        for (const auto &[mark, was] : {std::pair{early, early_was}, {middle, middle_was}, {last, last_was}}) {
            REQUIRE(mark < samples.size());
            CHECK((samples[mark].point - before[was].point).norm() < 1e-9);
            CHECK(samples[mark].z == before[was].z);
        }
        CHECK(last == samples.size() - 1);
        CHECK(last > last_was);
    }
    // A mark in the middle of the only stretch of the lower pass: the pick-up moves off it, the mark stays.
    std::vector<LoopLine> lines{long_host()};
    std::vector<Sample> samples{halves_of(lines)};
    change(samples, 0.5, -0.05, 0.05, [](Sample &) {});
    const auto at{std::find_if(samples.begin(), samples.end(),
        [](const Sample &sample) { return sample.z == 0.5 && (sample.point - Vec2d{0.05, 0.}).norm() < 1e-9; })};
    REQUIRE(at != samples.end());
    std::size_t mark{std::size_t(at - samples.begin())};
    REQUIRE(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn, {}, 0., {&mark}).joined);
    REQUIRE(mark < samples.size());
    CHECK((samples[mark].point - Vec2d{0.05, 0.}).norm() < 1e-9);
    CHECK_FALSE(samples[mark].pickup);
}

TEST_CASE("Every pass of the host has the pick-up, or none", "[Routes][Pickup]")
{
    std::vector<LoopLine> lines{long_host()};
    std::vector<Sample> samples;
    SECTION("one pass at full height")
    {
        lap(samples, lines, 0, Level::Full);
        const double before{plastic(samples)};
        REQUIRE(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).joined);
        const std::vector<Cut> cuts{cuts_of(samples)};
        REQUIRE(cuts.size() == 1);
        CHECK(cuts[0].loop.front().height == 1.);
        CHECK(cuts[0].loop.front().z == 1.);
        check_plastic(before, samples, small_rectangle(2.), spacing(Width), 0.);
    }
    SECTION("a lower pass without an upper one")
    {
        lap(samples, lines, 0, Level::Lower);
        CHECK(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).failure ==
            PickupFailure::StepInTheWay);
    }
    SECTION("a stretch passed twice in one half")
    {
        lap(samples, lines, 0, Level::Lower);
        lap(samples, lines, 0, Level::Lower);
        lap(samples, lines, 0, Level::Upper);
        CHECK(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).failure ==
            PickupFailure::StepInTheWay);
    }
    SECTION("a host which is not in the path")
    {
        lines.push_back(long_host());
        lap(samples, lines, 1, Level::Full);
        CHECK(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).failure ==
            PickupFailure::StepInTheWay);
    }
}

TEST_CASE("A small loop without a straight piece or without a host beside it is not picked up", "[Routes][Pickup]")
{
    for (const PickupShape shape : Shapes) {
        std::vector<LoopLine> lines{long_host()};
        std::vector<Sample> samples{halves_of(lines)};
        const std::vector<Sample> as_it_was{samples};

        PickupResult result{pick_up(samples, lines, small_rectangle(0.5, 0.5), {0}, shape)};
        CHECK_FALSE(result.joined);
        CHECK(result.failure == PickupFailure::NoStraightPiece);
        CHECK(same_path(samples, as_it_was));
        CHECK(lines.size() == 1);

        // Beside an external only: the internal of the wall is far away, and an external is no host, also when
        // it is given as one.
        std::vector<LoopLine> wall{loop_of({{-10., 4.}, {10., 4.}, {10., 10.}, {-10., 10.}}),
            loop_of({{-10., -6.}, {10., -6.}, {10., 0.}, {-10., 0.}}, ExtrusionRole::ExternalPerimeter)};
        std::vector<Sample> path{halves_of(wall, 1)};
        lap(path, wall, 0, Level::Full);
        const std::vector<Sample> path_as_it_was{path};
        for (const std::vector<std::size_t> &hosts :
             {std::vector<std::size_t>{0}, std::vector<std::size_t>{1}, std::vector<std::size_t>{}}) {
            result = pick_up(path, wall, small_rectangle(2.), hosts, shape);
            CHECK_FALSE(result.joined);
            CHECK(result.failure == PickupFailure::NoLineBeside);
        }
        CHECK(same_path(path, path_as_it_was));
        CHECK(wall.size() == 2);
    }
}

TEST_CASE("Two small loops on one host are both picked up, apart", "[Routes][Pickup]")
{
    for (const PickupShape shape : Shapes) {
        INFO("shape " << int(shape));
        std::vector<LoopLine> lines{long_host()};
        std::vector<Sample> samples{halves_of(lines)};
        const double before{plastic(samples)};
        const LoopLine below{small_rectangle(3., 0.8, -1.)}, above{small_rectangle(3., 0.8, 1.)};
        REQUIRE(pick_up(samples, lines, below, {0}, shape).joined);
        REQUIRE(pick_up(samples, lines, above, {0}, shape).joined);
        REQUIRE(lines.size() == 3);

        const std::vector<Cut> cuts{cuts_of(samples)};
        REQUIRE(cuts.size() == 4);
        // Each pass of the host has both; the host runs to the left.
        for (const std::size_t pass : {std::size_t{0}, std::size_t{2}}) {
            const Cut &first{cuts[pass].from.x() > cuts[pass + 1].from.x() ? cuts[pass] : cuts[pass + 1]};
            const Cut &second{cuts[pass].from.x() > cuts[pass + 1].from.x() ? cuts[pass + 1] : cuts[pass]};
            CHECK(first.to().x() - second.from.x() >= 0.5 - 1e-9);
            CHECK(cuts[pass].loop.front().loop != cuts[pass + 1].loop.front().loop);
        }
        check_plastic(before, samples, below, spacing(Width), lacks_at_one_spacing(shape), 2.);
        CHECK(t_never_falls(samples));
    }
}

TEST_CASE("A small loop is picked up from the path of every mode", "[Routes][Pickup]")
{
    const std::vector<LoopLine> wall{squares()};
    std::vector<double> lengths;
    for (const LoopLine &loop : wall)
        lengths.push_back(loop.arc.back());
    const Request request{lengths, 0.5 * lengths.back(), {5., 3.75, 3., 0., 12.}};
    // Inside the innermost loop, below its top side, which the links and ramps of no plan reach in its middle.
    const double top{15. - 3. * spacing(Width)};
    const LoopLine small{loop_of({{-1., top - 0.8}, {1., top - 0.8}, {1., top}, {-1., top}})};

    struct Mode
    {
        const char *name;
        PlanResult (*plan)(const Request &);
        std::size_t passes;
    };
    for (const Mode &mode : {Mode{"half loops", half_loops, 1}, Mode{"one crossing", one_crossing, 1},
             Mode{"half height", half_height, 2}, Mode{"half height + half loops", half_height_half_loops, 2}})
        for (const PickupShape shape : Shapes) {
            INFO(mode.name << ", shape " << int(shape));
            const PlanResult planned{mode.plan(request)};
            REQUIRE(planned.plan.has_value());
            std::optional<Built> built{build(wall, *planned.plan, request.shape, 0.)};
            REQUIRE(built.has_value());
            std::vector<LoopLine> lines{wall};
            std::vector<Sample> samples{built->samples};
            const double before{plastic(samples)};
            REQUIRE(pick_up(samples, lines, small, {0, 1}, shape).joined);

            const std::vector<Cut> cuts{cuts_of(samples)};
            REQUIRE(cuts.size() == mode.passes);
            if (mode.passes == 2) {
                check_same_xy(cuts);
                CHECK(cuts[0].loop.front().z == 0.5);
                CHECK(cuts[1].loop.front().z == 1.);
                CHECK(cuts[1].loop.front().height == 0.5);
                // The lower half of the loop before the external, the upper one after it.
                std::vector<std::size_t> external;
                for (std::size_t i = 0; i < samples.size(); ++i)
                    if (samples[i].loop == 2 && samples[i].height == 1.)
                        external.push_back(i);
                REQUIRE(!external.empty());
                CHECK(cuts[0].at < external.front());
                CHECK(cuts[1].at > external.back());
            } else
                CHECK(cuts[0].loop.front().height == 1.);
            CHECK(t_never_falls(samples));
            check_plastic(before, samples, small, spacing(Width), lacks_at_one_spacing(shape));

            std::vector<Limit> limits;
            const GCode::SmoothPath path{to_smooth_path(samples, lines, LayerHeight, &limits)};
            REQUIRE(path.size() == limits.size());
            std::size_t slow{0};
            for (std::size_t i = 0; i < path.size(); ++i) {
                CHECK(path[i].path.size() >= 2);
                slow += std::abs(limits[i].bend - spacing(Width) / 2.) < 0.005 ? 1 : 0;
            }
            CHECK(slow == 2 * mode.passes); // the two steps of each pass
        }
}

TEST_CASE("A U-turn lays no more than one bead, and what a pick-up lacks depends on the distance", "[Routes][Pickup]")
{
    // STEP-52, STEP-53. r: how far apart the lines are, in spacings. A U-turn lacks 2 (1 - r) spacings of line
    // per pass, nothing from one spacing on. A crossing lacks 2 - 2 sqrt(1 + r^2) + (1 + r^2) / (2 r), with a
    // pause less MinFlowFraction of the last part; from about 1.1 on it lays a little more.
    const double s{spacing(Width)};
    for (const double r : {0.81, 0.91, 1., 1.24})
        for (const PickupShape shape : Shapes) {
            INFO("r " << r << ", shape " << int(shape));
            std::vector<LoopLine> lines{long_host()};
            std::vector<Sample> samples{halves_of(lines)};
            const double before{plastic(samples)};
            const LoopLine small{small_rectangle(2., 0.8, -1., 0., r)};
            REQUIRE(pick_up(samples, lines, small, {0}, shape).joined);

            const double shared{(1. + r * r) / (2. * r)};
            const double lacks{shape == PickupShape::UTurn ? 2. * std::max(0., 1. - r) :
                2. - 2. * std::sqrt(1. + r * r) +
                    shared * (shape == PickupShape::Crossing ? 1. - MinFlowFraction : 1.)};
            CHECK((before + plastic(small) - plastic(samples)) / (s * s * LayerHeight) ==
                Approx(lacks).margin(0.002));
            for (const Cut &cut : cuts_of(samples))
                for (const auto *step : {&cut.first, &cut.second})
                    for (const Sample &sample : *step)
                        CHECK(sample.section <= LayerHeight * s * sample.height * (1. + 1e-6));
        }
}

// STEP-46: between two moved steps the path passes a line twice in one half. Outside the fade one pass lays the
// plastic of both and the other next to nothing.
TEST_CASE("A pick-up is made in the pass which lays the plastic", "[Routes][Pickup]")
{
    const LoopLine host{long_host()};
    const LoopLine small{small_rectangle(2.)};
    for (const PickupShape shape : {PickupShape::UTurn, PickupShape::Crossing, PickupShape::CrossingHalf})
        for (const double level : {0.5, 1.})
            for (const bool faint_first : {false, true})
                for (const double share : {0., 0.01, 0.02, 0.5}) {
                    INFO("shape " << int(shape) << ", level " << level << ", share " << share
                                  << (faint_first ? " first" : " second"));
                    std::vector<LoopLine> lines{host};
                    std::vector<Sample> samples;
                    // Each level twice or once; the share of a pass is that of the plastic of its level.
                    for (const Level half : {Level::Lower, Level::Upper}) {
                        const bool twice{(half == Level::Lower ? 0.5 : 1.) == level};
                        for (const bool second : {false, true}) {
                            if (second && !twice)
                                continue;
                            const std::size_t from{samples.size()};
                            lap(samples, lines, 0, half);
                            if (twice)
                                for (std::size_t i = from; i < samples.size(); ++i)
                                    samples[i].section *= second == faint_first ? 1. - share : share;
                        }
                    }
                    const std::vector<Sample> before{samples};
                    const PickupResult result{pick_up(samples, lines, small, {0}, shape)};
                    if (share > 0.01) {
                        CHECK_FALSE(result.joined);
                        CHECK(result.failure == PickupFailure::StepInTheWay);
                        CHECK(same_path(samples, before));
                        continue;
                    }
                    if (share > 0.) { // 1 % less than its own bead: not a clean pass
                        CHECK_FALSE(result.joined);
                        continue;
                    }
                    REQUIRE(result.joined);
                    const std::vector<Cut> cuts{cuts_of(samples)};
                    check_same_xy(cuts);
                    for (const Cut &cut : cuts)
                        CHECK(cut.loop.front().section > 0.4 * small.attributes.front().mm3_per_mm);
                    check_plastic(plastic(before), samples, small, spacing(Width), lacks_at_one_spacing(shape));
                }
}

TEST_CASE("No spot of a pick-up gets more than one layer of plastic", "[Routes][Pickup]")
{
    struct Wall
    {
        const char *name;
        LoopLine host, small;
    };
    const Widths narrows{[](const double x) { return std::clamp(0.535 - 0.2 * x, 0.39, 0.68); }};
    const Wall walls[]{
        {"fin", fin_first_internal(), fin_small_loop()},
        {"0.81 apart", long_host(), small_rectangle(2., 0.8, -1., 0., 0.81)},
        {"0.91 apart", long_host(), small_rectangle(2., 0.8, -1., 0., 0.91)},
        {"1 apart", long_host(), small_rectangle(2.)},
        {"1.24 apart", long_host(), small_rectangle(2., 0.8, -1., 0., 1.24)},
        {"Arachne", wavy_host(), wavy_small()},
        {"Arachne, other phase", host_of(wave(PI / 3.)), small_of(wave(PI / 3.), wave(PI / 3. + 1.5))},
        {"host narrows", host_of(narrows), small_of(narrows, constant(Width), 1.24)},
        {"0.68 beside 0.39", host_of(constant(0.68)), small_of(constant(0.68), constant(0.39))},
        {"0.39 beside 0.68", host_of(constant(0.39)), small_of(constant(0.39), constant(0.68))},
        {"0.39 beside 0.68, close", host_of(constant(0.39)), small_of(constant(0.39), constant(0.68), 0.81)},
    };
    for (const Wall &wall : walls)
        for (const PickupShape shape : Shapes) {
            INFO(wall.name << ", shape " << int(shape));
            std::vector<LoopLine> lines{wall.host};
            std::vector<Sample> samples{halves_of(lines)};
            const std::vector<Sample> uncut{samples};
            REQUIRE(pick_up(samples, lines, wall.small, {0}, shape).joined);
            const std::vector<Cut> cuts{cuts_of(samples)};
            REQUIRE(cuts.size() == 2);
            for (std::size_t pass = 0; pass < 2; ++pass) {
                const Cut &cut{cuts[pass]};
                const double z{pass == 0 ? 0.5 : 1.};
                const double s{(cut.from - cut.to()).norm()};
                const std::vector<Strip> after{strips_of(samples, z, shape)};
                const std::vector<Strip> host{strips_of(uncut, z, shape)};
                const std::vector<Strip> small{strips_of(wall.small)};
                // The two steps alone.
                std::vector<Strip> steps;
                for (const Strip &strip : after)
                    for (const auto *step : {&cut.first, &cut.second})
                        for (const Sample &sample : *step)
                            if ((strip.to - sample.point).norm() < 1e-9)
                                steps.push_back(strip);
                REQUIRE(steps.size() >= 2);

                const Vec2d margin{0.3, 0.3};
                const Vec2d low{cut.from.cwiseMin(cut.to()).cwiseMin(cut.a()).cwiseMin(cut.b()) - margin};
                const Vec2d high{cut.from.cwiseMax(cut.to()).cwiseMax(cut.a()).cwiseMax(cut.b()) + margin};
                const std::vector<double> now{spots(
                    low, high, [&](const Vec2d &point) { return layers_at(after, point, s); })};
                const std::vector<double> alone{spots(
                    low, high, [&](const Vec2d &point) { return layers_at(steps, point, s); })};
                const std::vector<double> before{spots(low, high, [&](const Vec2d &point) {
                    return layers_at(host, point, s) + layers_at(small, point, s, wall.small.arc.back());
                })};
                REQUIRE(now.size() == before.size());
                // Nowhere more than one layer, or than the uncut lines themselves lay where they overlap.
                double added{0.};
                for (std::size_t i = 0; i < now.size(); ++i)
                    added = std::max(added, now[i] - std::max(1., before[i]));
                // 0.043 is what the corners of crossed steps give between straight lines of 0.45 mm. It grows with
                // the width: about 0.1 at 0.68 mm, where these walls do not go.
                CHECK(added < (shape == PickupShape::UTurn ? 0.01 : 0.05));
                CHECK(*std::max_element(alone.begin(), alone.end()) < 1.05);
            }
        }
}

TEST_CASE("The lines of a pick-up are 0.8 to 1.25 spacings apart and parallel within 20 degrees", "[Routes][Pickup]")
{
    const auto result_of = [](const LoopLine &small) {
        std::vector<LoopLine> lines{long_host()};
        std::vector<Sample> samples{halves_of(lines)};
        return pick_up(samples, lines, small, {0}, PickupShape::UTurn).failure;
    };
    CHECK(result_of(small_rectangle(2., 0.8, -1., 0., 0.79)) == PickupFailure::NoLineBeside);
    CHECK(result_of(small_rectangle(2., 0.8, -1., 0., 0.81)) == PickupFailure::None);
    CHECK(result_of(small_rectangle(2., 0.8, -1., 0., 1.24)) == PickupFailure::None);
    CHECK(result_of(small_rectangle(2., 0.8, -1., 0., 1.26)) == PickupFailure::NoLineBeside);
    CHECK(result_of(zigzag(19.)) == PickupFailure::None);
    CHECK(result_of(zigzag(21.)) == PickupFailure::NoLineBeside);
}

TEST_CASE("The longest stretch first, then the host further in, then the smaller place", "[Routes][Pickup]")
{
    const double s{spacing(Width)};
    // Host 0 above the small loop, host 1 below it.
    std::vector<LoopLine> lines{loop_of({{-10., s}, {10., s}, {10., 6.}, {-10., 6.}}),
        loop_of({{-10., -6.}, {10., -6.}, {10., -1. - s}, {-10., -1. - s}})};
    std::vector<Sample> samples;
    for (const Level level : {Level::Lower, Level::Upper})
        for (const std::size_t line : {std::size_t{0}, std::size_t{1}})
            lap(samples, lines, line, level);
    const auto side_of = [&](const LoopLine &small, const std::vector<std::size_t> &hosts) {
        std::vector<LoopLine> used{lines};
        std::vector<Sample> path{samples};
        REQUIRE(pick_up(path, used, small, hosts, PickupShape::UTurn).joined);
        return cuts_of(path).front().from.y() > 0. ? 0 : 1;
    };
    // The top side is twice as long as the bottom one.
    const LoopLine top_long{loop_of({{-0.6, -1.}, {0.6, -1.}, {1.2, 0.}, {-1.2, 0.}})};
    CHECK(side_of(top_long, {0, 1}) == 0);
    CHECK(side_of(top_long, {1, 0}) == 0);
    // Both sides alike: the host named first, which is further from the external.
    const LoopLine alike{loop_of({{-1., -1.}, {1., -1.}, {1., 0.}, {-1., 0.}})};
    CHECK(side_of(alike, {0, 1}) == 0);
    CHECK(side_of(alike, {1, 0}) == 1);

    // One host and two straight pieces alike, with a notch between them: the one which comes first round the
    // small loop, here the right one.
    std::vector<LoopLine> one{long_host()};
    std::vector<Sample> path{halves_of(one)};
    const LoopLine notched{loop_of({{-1.5, -s - 0.8}, {1.5, -s - 0.8}, {1.5, -s}, {0.5, -s}, {0.5, -s - 0.4},
        {-0.5, -s - 0.4}, {-0.5, -s}, {-1.5, -s}})};
    REQUIRE(pick_up(path, one, notched, {0}, PickupShape::UTurn).joined);
    CHECK(cuts_of(path).front().from.x() == Approx(1. + s / 2.).margin(0.05));
}

TEST_CASE("Another bead, height or line near a pick-up moves it or keeps it off", "[Routes][Pickup]")
{
    struct Change
    {
        const char *name;
        std::function<void(Sample &)> apply;
    };
    const Change changes[]{
        {"more plastic", [](Sample &sample) { sample.section *= 1.002; }},
        {"less plastic", [](Sample &sample) { sample.section *= 0.998; }},
        {"on a ramp", [](Sample &sample) { sample.z = 0.75; }},
        {"another height", [](Sample &sample) { sample.height = 0.4; sample.section *= 0.8; }},
        {"another line", [](Sample &sample) { sample.loop = 1; }},
    };
    const std::vector<LoopLine> wall{long_host(), long_host()};
    for (const Change &other : changes)
        for (const double z : {0.5, 1.}) {
            INFO(other.name << " on the pass at " << z);
            // Beside the middle: the pick-up slides, 0.1 mm clear of it.
            std::vector<LoopLine> lines{wall};
            std::vector<Sample> samples{halves_of(lines)};
            change(samples, z, 0.25, 0.35, other.apply);
            REQUIRE(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).joined);
            for (const Cut &cut : cuts_of(samples))
                CHECK((cut.from.x() <= 0.15 + 1e-9 || cut.to().x() >= 0.45 - 1e-9));
            // Along the whole stretch.
            lines = wall;
            samples = halves_of(lines);
            change(samples, z, -1.5, 1.5, other.apply);
            const std::vector<Sample> as_it_was{samples};
            CHECK(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).failure ==
                PickupFailure::StepInTheWay);
            CHECK(same_path(samples, as_it_was));
        }
    // Within 0.1 % the bead is that of the line: the pick-up stays in the middle.
    std::vector<LoopLine> lines{wall};
    std::vector<Sample> samples{halves_of(lines)};
    change(samples, 0.5, -1.5, 1.5, [](Sample &sample) { sample.section *= 1.0005; });
    REQUIRE(pick_up(samples, lines, small_rectangle(2.), {0}, PickupShape::UTurn).joined);
    CHECK(cuts_of(samples).front().from.x() == Approx(spacing(Width) / 2.).margin(0.03));
}

TEST_CASE("An outer perimeter is never picked up", "[Routes][Pickup]")
{
    // The outer perimeter of a small hole lies one spacing from an internal line: a face which would be opened.
    const auto external = [](LoopLine line, const std::size_t from, const std::size_t to) {
        for (std::size_t i = from; i < to; ++i)
            line.attributes[i].role = ExtrusionRole::ExternalPerimeter;
        return line;
    };
    const LoopLine hole{small_rectangle(2.)};
    for (const PickupShape shape : Shapes)
        for (const LoopLine &small : {external(hole, 0, 4), external(hole, 2, 3), external(hole, 0, 1)}) {
            std::vector<LoopLine> lines{long_host()};
            std::vector<Sample> samples{halves_of(lines)};
            const std::vector<Sample> as_it_was{samples};
            const PickupResult result{pick_up(samples, lines, small, {0}, shape)};
            CHECK_FALSE(result.joined);
            CHECK(result.failure == PickupFailure::ExternalLoop);
            CHECK(same_path(samples, as_it_was));
            CHECK(lines.size() == 1);
        }
    // Nor is a line with an external piece a host.
    std::vector<LoopLine> lines{external(long_host(), 1, 2)};
    std::vector<Sample> samples{halves_of(lines)};
    CHECK(pick_up(samples, lines, hole, {0}, PickupShape::UTurn).failure == PickupFailure::NoLineBeside);
}

TEST_CASE("A crossed step carries no more than the lines leave at its place", "[Routes][Pickup]")
{
    const Widths narrow{constant(0.39)}, wide{constant(0.68)};
    for (const PickupShape shape : Shapes)
        for (const bool wide_host : {true, false}) {
            INFO("shape " << int(shape) << ", wide host " << wide_host);
            std::vector<LoopLine> lines{host_of(wide_host ? wide : narrow)};
            std::vector<Sample> samples{halves_of(lines)};
            const double before{plastic(samples)};
            const LoopLine small{small_of(wide_host ? wide : narrow, wide_host ? narrow : wide)};
            REQUIRE(pick_up(samples, lines, small, {0}, shape).joined);
            double most{0.};
            for (const Cut &cut : cuts_of(samples))
                for (const auto *step : {&cut.first, &cut.second})
                    for (const Sample &sample : *step)
                        most = std::max(most, sample.section / sample.height / LayerHeight);
            if (shape == PickupShape::UTurn) {
                // Its steps are side by side and share what the two pieces had: the mean bead.
                CHECK(most == Approx((spacing(0.68) + spacing(0.39)) / 2.).epsilon(0.001));
                CHECK(before + plastic(small) - plastic(samples) == Approx(0.).margin(1e-6));
            } else {
                // Crossed steps pass both lines: the narrower one.
                CHECK(most == Approx(spacing(0.39)));
            }
        }
    // The host narrows along the pick-up: the steps narrow with it, and where the lines are alike nothing changes.
    const Widths narrows{[](const double x) { return x > 0. ? Width : 0.39; }};
    std::vector<LoopLine> lines{host_of(narrows)};
    std::vector<Sample> samples{halves_of(lines)};
    REQUIRE(pick_up(samples, lines, small_of(narrows, constant(Width)), {0}, PickupShape::Crossing).joined);
    for (const Cut &cut : cuts_of(samples))
        for (const auto *step : {&cut.first, &cut.second}) {
            Vec2d from{step == &cut.first ? cut.from : cut.b()};
            for (const Sample &sample : *step) {
                const double section{sample.section / sample.height / LayerHeight};
                const double x{(from.x() + sample.point.x()) / 2.};
                if (x < 0.)
                    CHECK(section <= spacing(0.39) * (1. + 1e-6));
                if (x > spacing(Width) && section > spacing(Width) * MinFlowFraction * 2.)
                    CHECK(section == Approx(spacing(Width)));
                from = sample.point;
            }
        }
}

TEST_CASE("No small loop is picked up where the path closes its host", "[Routes][Pickup][CrossingOrder]")
{
    std::vector<LoopLine> lines{fin_first_internal()};
    std::vector<Sample> samples{halves_of(lines)};
    const std::vector<Sample> before{samples};
    const LoopLine small{fin_small_loop()};

    // As the joint of the crossing order closes a stretch: here all round the fin.
    const PickupResult refused{pick_up(samples, lines, small, {0}, PickupShape::UTurn,
        [](const Vec2d &point) { return (point - Vec2d{0., 2.5}).norm() < 1.5; })};
    CHECK_FALSE(refused.joined);
    CHECK(refused.failure == PickupFailure::StepInTheWay);
    CHECK(lines.size() == 1);
    CHECK(same_path(samples, before));

    // Closed far from the fin: taken as without.
    std::vector<LoopLine> others{fin_first_internal()};
    std::vector<Sample> path{halves_of(others)};
    CHECK(pick_up(path, others, small, {0}, PickupShape::UTurn,
        [](const Vec2d &point) { return (point - Vec2d{30., 30.}).norm() < 1.; }).joined);
}

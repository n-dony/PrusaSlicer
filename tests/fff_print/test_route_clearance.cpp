// Continuous routes: clearance of lowered moves.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <cmath>
#include <vector>

#include "libslic3r/GCode/RouteClearance.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

// Layer of 0.2 mm printed at z 0.4; its lower half is printed with the nozzle at 0.3.
constexpr double print_z{0.4};
constexpr double low_z{0.3};
constexpr double flat{1.};

// A ring of radius `radius` as `count` segments.
std::vector<std::pair<Vec2d, Vec2d>> ring(const double radius, const int count = 180)
{
    const auto point = [&](const int i) {
        const double angle{2. * PI * (i % count) / count};
        return Vec2d{radius * std::cos(angle), radius * std::sin(angle)};
    };
    std::vector<std::pair<Vec2d, Vec2d>> segments;
    for (int i = 0; i < count; ++i)
        segments.emplace_back(point(i), point(i + 1));
    return segments;
}

std::vector<LoweredSegment> lowered_ring(const double radius)
{
    std::vector<LoweredSegment> lowered;
    for (const auto &[from, to] : ring(radius))
        lowered.push_back({from, to, low_z});
    return lowered;
}

std::vector<FinishedLine> finished_ring(const double radius, const double width, const double top_z)
{
    std::vector<FinishedLine> finished;
    for (const auto &[from, to] : ring(radius))
        finished.push_back({from, to, width, top_z});
    return finished;
}

// A finished line along y = `distance` beside a lowered straight line along y = 0.
bool clear_beside(const double distance, const double width, const double top_z, const double diameter = flat)
{
    return stays_clear({{{0., 0.}, {30., 0.}, low_z}}, {{{0., distance}, {30., distance}, width, top_z}}, diameter);
}

} // namespace

TEST_CASE("Routes clearance: flat radius, half a bead and the margin", "[Routes][Clearance]")
{
    // D24: with 0.45 mm beads, 0.83 mm.
    CHECK(clearance(1., 0.45) == Approx(0.825));
    CHECK(clearance(0.6, 0.45) == Approx(0.625));
    CHECK(clearance(1., 1.) == Approx(1.1));

    CHECK_FALSE(clear_beside(0.82, 0.45, print_z));
    CHECK(clear_beside(0.83, 0.45, print_z));
    // A wider bead and a wider flat reach further.
    CHECK_FALSE(clear_beside(0.83, 0.5, print_z));
    CHECK_FALSE(clear_beside(0.83, 0.45, print_z, 1.2));
    CHECK(clear_beside(0.63, 0.45, print_z, 0.6));
}

TEST_CASE("Routes clearance: only material higher than the nozzle counts", "[Routes][Clearance]")
{
    // The layer below, and material exactly at the height of the nozzle.
    CHECK(clear_beside(0.1, 0.45, 0.2));
    CHECK(clear_beside(0.1, 0.45, low_z));
    CHECK(clear_beside(0.1, 0.45, double(float(print_z) - 0.1f)));
    CHECK_FALSE(clear_beside(0.1, 0.45, low_z + 0.01));
    // A brim of the first layer under a route of the second one, and a brim that stands higher.
    CHECK(clear_beside(0.5, 0.45, 0.2));
    CHECK_FALSE(clear_beside(0.5, 0.45, 0.35));
    // A wipe tower far above.
    CHECK_FALSE(clear_beside(0.7, 0.5, 5.));
}

TEST_CASE("Routes clearance: what stands beside a lowered ring", "[Routes][Clearance]")
{
    const std::vector<LoweredSegment> route{lowered_ring(10.)};
    const auto clear = [&route](const double radius, const double width, const double top_z) {
        return stays_clear(route, finished_ring(radius, width, top_z), flat);
    };
    CHECK(stays_clear(route, {}, flat));
    CHECK(stays_clear({}, finished_ring(10., 0.45, print_z), flat));
    // Another ring or another instance 0.8 mm away, on both sides, and 3 mm away.
    CHECK_FALSE(clear(10.8, 0.45, print_z));
    CHECK_FALSE(clear(9.2, 0.45, print_z));
    CHECK(clear(13., 0.45, print_z));
    CHECK(clear(7., 0.45, print_z));
    // Support touching it, a skirt 0.5 mm away, gap fill beside it.
    CHECK_FALSE(clear(10.45, 0.4, print_z));
    CHECK_FALSE(clear(10.5, 0.45, print_z));
    CHECK_FALSE(clear(9.4, 0.2, print_z));
    CHECK(clear(9.2, 0.2, print_z));
    // Infill crossing it.
    CHECK_FALSE(stays_clear(route, {{{-20., 0.}, {20., 0.}, 0.45, print_z}}, flat));
}

TEST_CASE("Routes clearance: the distance is that between the segments", "[Routes][Clearance]")
{
    // One long lowered segment, a short finished line near its far end: its middle is far away.
    const std::vector<LoweredSegment> straight{{{0., 0.}, {40., 0.}, low_z}};
    CHECK_FALSE(stays_clear(straight, {{{39., 0.5}, {39.2, 0.5}, 0.45, print_z}}, flat));
    CHECK_FALSE(stays_clear(straight, {{{40.5, 0.5}, {41., 0.5}, 0.45, print_z}}, flat));
    CHECK(stays_clear(straight, {{{40.7, 0.5}, {41., 0.5}, 0.45, print_z}}, flat));
    CHECK(stays_clear(straight, {{{39., 0.9}, {39.2, 0.9}, 0.45, print_z}}, flat));
    // A finished line that only ends near the middle of it.
    CHECK_FALSE(stays_clear(straight, {{{20., 5.}, {20., 0.8}, 0.45, print_z}}, flat));
    // A line of no length.
    CHECK_FALSE(stays_clear(straight, {{{20., 0.5}, {20., 0.5}, 0.45, print_z}}, flat));
}

TEST_CASE("Routes clearance: the lowered segments of a path", "[Routes][Clearance]")
{
    const auto point = [](const double x, const float height_fraction) {
        return Geometry::ArcWelder::Segment{Point::new_scale(x, 0.), 0.f, Geometry::ArcWelder::Orientation::CCW,
            height_fraction, 1.f};
    };
    ExtrusionAttributes half{ExtrusionRole::Perimeter, Flow{0.45f, 0.1f, 0.4f}};
    ExtrusionAttributes full{ExtrusionRole::Perimeter, Flow{0.45f, 0.2f, 0.4f}};
    // Lower half, ramp, upper half.
    const GCode::SmoothPath path{
        {half, {point(0., 0.f), point(1., 0.f)}},
        {full, {point(1., 0.5f), point(2., 0.75f), point(3., 1.f)}},
        {half, {point(3., 1.f), point(4., 1.f)}},
    };
    const std::vector<LoweredSegment> lowered{lowered_segments(path, print_z)};
    REQUIRE(lowered.size() == 3);
    const std::vector<double> nozzle_z{0.3, 0.3, 0.35};
    for (std::size_t i = 0; i < lowered.size(); ++i) {
        INFO("segment " << i);
        CHECK(lowered[i].from.x() == Approx(double(i)));
        CHECK(lowered[i].to.x() == Approx(double(i + 1)));
        CHECK(lowered[i].nozzle_z == Approx(nozzle_z[i]));
    }
    // A scarf goes up from below: its segments count like a ramp.
    CHECK(lowered_segments({{full, {point(0., 0.f), point(1., 1.f)}}}, print_z).size() == 1);
    CHECK(lowered_segments({{full, {point(0., 1.f), point(1., 1.f)}}}, print_z).empty());
}

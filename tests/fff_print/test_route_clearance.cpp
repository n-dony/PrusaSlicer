// Continuous routes: clearance of lowered moves.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <vector>

#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteMaterial.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "test_data.hpp"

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

TEST_CASE("Routes clearance: the margin is that of the nozzle", "[Routes][Clearance][Tuning]")
{
    CHECK(clearance(1., 0.45, 0.2) == Approx(0.5 + 0.225 + 0.2));
    CHECK(clearance(1., 0.45) == Approx(clearance(1., 0.45, 0.1)));
    // A finished line which is clear at 0.1 mm is too close at 0.3 mm.
    const std::vector<LoweredSegment> lowered{{{0., 0.}, {30., 0.}, low_z}};
    const std::vector<FinishedLine> finished{{{0., 0.83}, {30., 0.83}, 0.45, print_z}};
    CHECK(stays_clear(lowered, finished, flat));
    CHECK(stays_clear(lowered, finished, flat, 0.1));
    CHECK_FALSE(stays_clear(lowered, finished, flat, 0.3));
    CHECK(too_close(lowered, finished, flat, 0.3).materials != 0);
    CHECK(too_close(lowered, finished, flat, 0.1).materials == 0);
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

// STEP-38: what the warning tells of the smallest gap, the distance of the centre lines less half the flat and
// half the bead; negative: they overlap. It is told of what is too close only.
TEST_CASE("Routes clearance: the smallest gap between the flat and what is too close", "[Routes][Clearance]")
{
    const std::vector<LoweredSegment> route{{{0., 0.}, {30., 0.}, low_z}};
    const auto beside = [](const double distance, const double width, const Material material) {
        return FinishedLine{{0., distance}, {30., distance}, width, print_z, material};
    };
    CHECK(too_close(route, {beside(0.8, 0.45, Material::Wall)}, flat).gap == Approx(0.075));
    CHECK(too_close(route, {beside(0.5, 0.45, Material::Wall)}, flat).gap == Approx(-0.225));
    // The smallest of all, whichever is looked at first.
    for (const std::vector<FinishedLine> &finished :
        {std::vector<FinishedLine>{beside(0.8, 0.45, Material::Wall), beside(-0.6, 0.4, Material::Wall)},
            std::vector<FinishedLine>{beside(-0.6, 0.4, Material::Support), beside(0.8, 0.45, Material::Wall)}}) {
        const TooClose found{too_close(route, finished, flat)};
        CHECK(found.gap == Approx(-0.1));
    }
    // How far the highest of them stands above the nozzle which is too close to it.
    CHECK(too_close(route, {beside(0.8, 0.45, Material::Wall)}, flat).above == Approx(print_z - low_z));
    FinishedLine tall{beside(-0.6, 0.4, Material::OtherObject)};
    tall.top_z = 5.;
    CHECK(too_close(route, {tall, beside(0.8, 0.45, Material::Wall)}, flat).above == Approx(5. - low_z));
    const TooClose far{too_close(route, {beside(0.9, 0.45, Material::Wall)}, flat)};
    CHECK(far.materials == 0);
    CHECK(far.gap == std::numeric_limits<double>::infinity());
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

// The finished material of a print.

namespace {

struct Processed
{
    Print print;
    Model model;
    DynamicPrintConfig config;
};

std::unique_ptr<Processed> process(
    const std::vector<std::pair<std::string, std::string>> &items, std::vector<TriangleMesh> meshes
)
{
    auto result{std::make_unique<Processed>()};
    result->config = DynamicPrintConfig::full_print_config_with({{"layer_height", "0.2"},
        {"first_layer_height", "0.2"}, {"nozzle_diameter", "0.4"}, {"skirts", "0"}, {"fill_density", "0"},
        {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}, {"perimeters", "2"}});
    for (const auto &[key, value] : items)
        result->config.set_deserialize_strict(key, value);
    Test::init_print(std::move(meshes), result->print, result->model, result->config);
    result->print.process();
    return result;
}

// The lines near the whole plate while a route of nothing is printed on this layer of the first object.
std::vector<FinishedLine> lines_at(const Print &print, const std::size_t layer, const double nozzle_z)
{
    const PrintObject *object{print.objects().front()};
    const BoundingBoxf everywhere{Vec2d{-1000., -1000.}, Vec2d{1000., 1000.}};
    const std::optional<std::vector<FinishedLine>> lines{FinishedMaterial{print}.lines_near(
        {object, object->layers()[layer], {}, {}}, 0, everywhere, nozzle_z, 1.)};
    REQUIRE(lines.has_value());
    return *lines;
}

double highest(const std::vector<FinishedLine> &lines)
{
    double top{0.};
    for (const FinishedLine &line : lines)
        top = std::max(top, line.top_z);
    return top;
}

std::size_t lower_than(const std::vector<FinishedLine> &lines, const double top)
{
    return std::count_if(lines.begin(), lines.end(), [top](const FinishedLine &l) { return l.top_z < top; });
}

} // namespace

TEST_CASE("Routes material: brim and skirt are there up to their height", "[Routes][Clearance]")
{
    const auto without{process({}, {make_cube(20., 20., 2.)})};
    // Nothing of the object stands above its own layer minus half a layer, but the layer itself.
    const std::size_t own{lines_at(without->print, 3, 0.7).size()};
    CHECK(own > 0);

    const auto brim{process({{"brim_width", "3"}}, {make_cube(20., 20., 2.)})};
    REQUIRE_FALSE(brim->print.brim().empty());
    // Below the first layer's height the brim is in the way, above it not.
    CHECK(lower_than(lines_at(brim->print, 0, 0.1), 0.21) > lines_at(without->print, 0, 0.1).size());
    CHECK(lines_at(brim->print, 3, 0.7).size() == own);

    const auto skirt{process({{"skirts", "1"}, {"skirt_height", "3"}}, {make_cube(20., 20., 2.)})};
    REQUIRE_FALSE(skirt->print.skirt().empty());
    // Three layers high, 0.6 mm.
    CHECK(lines_at(skirt->print, 2, 0.5).size() > lines_at(without->print, 2, 0.5).size());
    CHECK(lines_at(skirt->print, 3, 0.7).size() == own);
}

TEST_CASE("Routes material: objects printed one after the other stand complete", "[Routes][Clearance]")
{
    for (const bool sequential : {false, true}) {
        INFO("sequential " << sequential);
        const auto sliced{process({{"complete_objects", sequential ? "1" : "0"}},
            {make_cube(20., 20., 2.), make_cube(20., 20., 5.)})};
        const std::vector<FinishedLine> lines{lines_at(sliced->print, 1, 0.3)};
        REQUIRE_FALSE(lines.empty());
        CHECK(highest(lines) == Approx(sequential ? 5. : 0.4));
    }
}

TEST_CASE("Routes material: what belongs to the route is left out on its own layer only", "[Routes][Clearance]")
{
    const auto sliced{process({}, {make_cube(20., 20., 2.)})};
    const PrintObject *object{sliced->print.objects().front()};
    const Layer *layer{object->layers()[3]};
    OwnRoute own{object, layer, {}, {}};
    for (const ExtrusionEntity *island : layer->regions().front()->perimeters().entities)
        for (const ExtrusionEntity *loop : static_cast<const ExtrusionEntityCollection *>(island)->entities)
            own.loops.push_back(loop);
    const BoundingBoxf everywhere{Vec2d{-1000., -1000.}, Vec2d{1000., 1000.}};
    const FinishedMaterial material{sliced->print};
    CHECK(material.lines_near(own, 0, everywhere, 0.7, 1.)->empty());
    // Seen from half a layer higher up, the same loops of the layer above are finished material.
    CHECK_FALSE(material.lines_near(own, 0, everywhere, 0.5, 1.)->empty());
    // A straight bead along an axis, as every side of a cube is, is seen from beside it too.
    const std::vector<FinishedLine> all{lines_at(sliced->print, 3, 0.7)};
    REQUIRE_FALSE(all.empty());
    for (const FinishedLine &line : all) {
        const Vec2d middle{(line.from + line.to) / 2.};
        const BoundingBoxf beside{middle - Vec2d{.01, .01}, middle + Vec2d{.01, .01}};
        CHECK_FALSE(material.lines_near({object, layer, {}, {}}, 0, beside, 0.7, 1.)->empty());
    }
    CHECK_FALSE(material.two_pass_bridge_at(layer->print_z));
}

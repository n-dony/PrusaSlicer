// Internal seam offset with combined perimeters and external sub-layers, checked on the G-code.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace SeamOffsetTest;

namespace {

constexpr double tolerance{0.1};
constexpr double ring_radius{15.};
// A first layer of 0.2 mm, then 12 layers of 0.1 mm (groups of 2 or 3) or 6 of 0.2 mm (groups of 2).
constexpr double ring_height{1.4};
// One internal perimeter between the two externals.
constexpr double thin_wall{1.3};
// Three perimeters on each side and nothing between the sides.
constexpr double thick_wall{6.};
// The centre of the object of apply_print().
const Vec2d centre{100., 100.};

enum class Seam { RotatingGroup, RotatingLoop, Aligned, Rear, Nearest };

const std::vector<Seam> all_seams{Seam::RotatingGroup, Seam::RotatingLoop, Seam::Aligned, Seam::Rear, Seam::Nearest};

std::string name_of(const Seam seam)
{
    switch (seam) {
    case Seam::RotatingGroup: return "rotating per group";
    case Seam::RotatingLoop: return "rotating per loop, 2 positions";
    case Seam::Aligned: return "aligned";
    case Seam::Rear: return "rear";
    case Seam::Nearest: return "nearest";
    }
    return {};
}

struct Case
{
    double wall;
    int first_every, second_every;
    std::string method;
    Seam seam;
    bool sub_layers{false};

    std::string name() const
    {
        return "wall " + std::to_string(wall) + ", first every " + std::to_string(first_every) + ", second every " +
            std::to_string(second_every) + ", " + method + ", " + name_of(seam) + (sub_layers ? ", sub-layers" : "");
    }
};

DynamicPrintConfig case_config(const Case &test, const std::string &offset)
{
    DynamicPrintConfig config{gcode_config({
        {"internal_seam_offset", offset},
        {"first_internal_perimeter_every_layers", std::to_string(test.first_every)},
        {"second_internal_perimeter_every_layers", std::to_string(test.second_every)},
        {"combine_perimeters_method", test.method},
    })};
    if (test.sub_layers)
        config.set_deserialize_strict({{"external_perimeter_sublayers", "2"}});
    else
        config.set_deserialize_strict({{"layer_height", "0.1"}});
    switch (test.seam) {
    case Seam::RotatingGroup:
        config.set_deserialize_strict({{"seam_position", "rotating"}, {"seam_rotation_sublayers", "group"}});
        break;
    case Seam::RotatingLoop:
        config.set_deserialize_strict(
            {{"seam_position", "rotating"}, {"seam_rotation_sublayers", "loop"}, {"seam_rotation_count", "2"}}
        );
        break;
    case Seam::Aligned: config.set_deserialize_strict({{"seam_position", "aligned"}}); break;
    case Seam::Rear: config.set_deserialize_strict({{"seam_position", "rear"}}); break;
    case Seam::Nearest: config.set_deserialize_strict({{"seam_position", "nearest"}}); break;
    }
    return config;
}

struct Slice
{
    std::vector<ReadLoop> loops;
    // The warning of the seam offset, empty without one.
    std::string warning;

    // The layer count of the "still touch" line.
    std::size_t warned_layers() const
    {
        const std::string before{"Seams still touch on "};
        const std::size_t at{warning.find(before)};
        return at == std::string::npos ? 0 : std::stoul(warning.substr(at + before.size()));
    }
};

Slice slice_with_warning(const DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    const auto sliced{apply_print(config, {Object{add_volumes}})};
    Slice result;
    result.loops = read_loops(Test::gcode(sliced->print));
    for (const PrintStateBase::Warning &warning : sliced->print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && warning.message.find("seam offset") != std::string::npos)
            result.warning += warning.message;
    return result;
}

// The end comes back to the start, but for the seam gap.
bool closed(const ReadLoop &loop) { return (loop.points.front() - loop.points.back()).norm() < 0.2; }

// D12 from the G-code: the layers on which two loops of overlapping heights start closer than 1.5 mean
// widths. A layer also sees the loops of upper layers which reach below its top. Open paths are not counted.
std::set<int> touching_layers(const std::vector<ReadLoop> &loops)
{
    std::map<int, double> top;
    for (const ReadLoop &loop : loops)
        top[loop.layer] = std::max(top[loop.layer], loop.level());

    const auto bottom = [](const ReadLoop &loop) { return loop.level() - loop.height; };
    std::set<int> result;
    for (const ReadLoop &own : loops)
        for (const ReadLoop &other : loops) {
            const bool seen{
                other.layer == own.layer || (other.layer > own.layer && bottom(other) < top[own.layer] - 1e-3)
            };
            if (&own == &other || !seen || !closed(own) || !closed(other) || bottom(own) > other.level() - 1e-3 ||
                bottom(other) > own.level() - 1e-3)
                continue;
            if ((own.points.front() - other.points.front()).norm() < 1.5 * (own.width + other.width) / 2.)
                result.insert(own.layer);
        }
    return result;
}

double radius_of(const ReadLoop &loop)
{
    double sum{0.};
    for (const Vec2d &point : loop.points)
        sum += (point - centre).norm();
    return sum / double(loop.points.size());
}

bool on_contour_side(const ReadLoop &loop, const double wall) { return radius_of(loop) > ring_radius - wall / 2.; }

// The external of the side on the layer printed at `level`, or at the top of the layer without one.
const ReadLoop *external_of(
    const std::vector<ReadLoop> &level_loops, const bool contour_side, const double wall, const double level = 0.
)
{
    const ReadLoop *result{nullptr};
    for (const ReadLoop &loop : level_loops) {
        if (!loop.external() || on_contour_side(loop, wall) != contour_side)
            continue;
        if (level > 0. && std::abs(loop.level() - level) > 1e-3)
            continue;
        if (result == nullptr || loop.level() > result->level())
            result = &loop;
    }
    return result;
}

// How many perimeters in from the external: the roles say it on a thick ring, and a thin one has one.
std::size_t position_of(const ReadLoop &loop)
{
    if (loop.role == "First internal perimeter")
        return 1;
    REQUIRE(loop.role == "Second internal perimeter");
    return 2;
}

void check_start(const ReadLoop &loop, const ReadLoop &reference, const double fraction)
{
    const double length{closed_length(loop.points)};
    const double ahead{offset_ahead(loop.points, reference.points.front())};
    INFO("layer " << loop.layer << ", " << loop.role << " of radius " << radius_of(loop) << ", height "
                  << loop.height << ": " << ahead << " of " << length << ", expected " << fraction * length);
    CHECK(arc_error(ahead, fraction * length, length) < tolerance);
}

int layer_count(const std::vector<ReadLoop> &loops) { return loops.empty() ? 0 : loops.back().layer + 1; }

// Every internal starts at 0 or 50 % from the external of its own layer. In a thin wall the reference is the
// contour's external, for the hole's external too: it is two perimeters further, so at the same place.
void check_offsets(const std::vector<ReadLoop> &loops, const double wall)
{
    const bool thin{wall < 2.};
    for (int layer{0}; layer < layer_count(loops); ++layer) {
        const std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
        for (const ReadLoop &loop : level) {
            const bool contour{on_contour_side(loop, wall)};
            if (!loop.external()) {
                const ReadLoop *reference{external_of(level, thin || contour, wall)};
                REQUIRE(reference != nullptr);
                check_start(loop, *reference, position_of(loop) % 2 == 1 ? 0.5 : 0.);
            } else if (thin && !contour) {
                const ReadLoop *reference{external_of(level, true, wall, loop.level())};
                REQUIRE(reference != nullptr);
                check_start(loop, *reference, 0.);
            }
        }
    }
}

// The number of internal loops higher than a layer, above the first one.
std::size_t combined_count(const std::vector<ReadLoop> &loops, const std::string &role, const double height)
{
    return std::count_if(loops.begin(), loops.end(), [&](const ReadLoop &loop) {
        return loop.layer > 0 && loop.role == role && std::abs(loop.height - height) < 1e-3;
    });
}

// The hole's external of a thick wall follows the seam method alone: it holds still where the contour's does.
// Groups of `every` layers start at layer 1. `whole_object`: one place on all layers above the first.
void check_hole_holds(const std::vector<ReadLoop> &loops, const int every, const bool whole_object)
{
    const ReadLoop *held{nullptr};
    std::vector<ReadLoop> previous;
    for (int layer{1}; layer < layer_count(loops); ++layer) {
        const std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
        const ReadLoop *hole{external_of(level, false, thick_wall)};
        REQUIRE(hole != nullptr);
        if (held == nullptr || (!whole_object && (layer - 1) % every == 0)) {
            previous = level;
            held = external_of(previous, false, thick_wall);
            continue;
        }
        INFO("layer " << layer << ", hole external");
        CHECK((hole->points.front() - held->points.front()).norm() < tolerance);
    }
}

void run_case(const Case &test)
{
    INFO(test.name());
    Slice sliced{slice_with_warning(case_config(test, "50%"), ring(test.wall, ring_radius, ring_height))};
    // With sub-layers every level has a layer change of its own: count object layers of 0.2 mm instead.
    if (test.sub_layers)
        for (ReadLoop &loop : sliced.loops)
            loop.layer = int(std::ceil(loop.level() / 0.2 - 1e-3)) - 1;
    const std::vector<ReadLoop> &loops{sliced.loops};
    const bool thin{test.wall < 2.};
    const int layers{test.sub_layers ? 7 : 13};
    REQUIRE(layer_count(loops) == layers);

    // The case is worth nothing if nothing was combined.
    const double height{test.sub_layers ? 0.2 : 0.1};
    const std::size_t sides{thin ? 1u : 2u};
    if (test.first_every > 1)
        REQUIRE(combined_count(loops, "First internal perimeter", test.first_every * height)
                == sides * (layers - 1) / test.first_every);
    if (test.second_every > 1 && !thin)
        REQUIRE(combined_count(loops, "Second internal perimeter", test.second_every * height)
                == sides * (layers - 1) / test.second_every);
    if (test.sub_layers) {
        const auto lower = [&loops](const ReadLoop &loop) {
            return loop.external() && std::abs(loop.height - 0.1) < 1e-3;
        };
        // Two externals in two passes on every layer above the first.
        REQUIRE(std::count_if(loops.begin(), loops.end(), lower) == 4 * (layers - 1));
    }

    REQUIRE(std::all_of(loops.begin(), loops.end(), closed));
    check_offsets(loops, test.wall);

    const std::set<int> touching{touching_layers(loops)};
    std::string touching_list;
    for (const int layer : touching)
        touching_list += " " + std::to_string(layer);
    INFO("touching layers:" << touching_list << "\nwarning: " << sliced.warning);
    CHECK(sliced.warned_layers() == touching.size());

    // The groups of 3 and of 2 do not line up, so "per group" moves the external inside a group of 3.
    const bool groups_line_up{test.second_every == 1 || test.first_every % test.second_every == 0 || thin};
    if (test.seam == Seam::RotatingLoop && test.first_every > 1)
        CHECK(!touching.empty());
    else if (test.seam == Seam::Rear || test.seam == Seam::Nearest ||
             (test.seam == Seam::RotatingGroup && groups_line_up))
        CHECK(touching.empty());

    if (!thin && test.seam != Seam::RotatingLoop && (test.seam != Seam::RotatingGroup || groups_line_up))
        check_hole_holds(loops, test.first_every, test.seam == Seam::Rear || test.seam == Seam::Nearest);
}

const std::vector<std::string> whole_loop_methods{
    "legacy_mask", "legacy_mask_v2", "legacy_mask_v3", "loop_strict", "loop_tolerant"
};

} // namespace

TEST_CASE("Seam offset: combined loops with every method", "[SeamOffset][Combined]")
{
    for (const double wall : {thin_wall, thick_wall})
        for (const std::string &method : whole_loop_methods)
            for (const Seam seam : all_seams)
                run_case({wall, 2, 2, method, seam});
}

TEST_CASE("Seam offset: combined loops of every group size", "[SeamOffset][Combined]")
{
    // First and second internal every N layers. {2, 2} is in the test of the methods.
    const std::vector<std::pair<int, int>> sizes{{2, 1}, {3, 1}, {3, 2}};
    for (const double wall : {thin_wall, thick_wall})
        for (const auto &[first_every, second_every] : sizes)
            for (const Seam seam : all_seams)
                run_case({wall, first_every, second_every, "loop_tolerant", seam});
}

TEST_CASE("Seam offset: combined loops with external sub-layers", "[SeamOffset][Combined]")
{
    for (const double wall : {thin_wall, thick_wall})
        for (const int second_every : {1, 2})
            for (const Seam seam : all_seams)
                run_case({wall, 2, second_every, "loop_tolerant", seam, true});
}

// ---- Arc coverage

namespace {

// A thin ring whose +X half leans outwards, by up to 0.2 mm per layer of 0.1 mm: only the other arcs combine.
AddVolumes leaning_ring()
{
    return [](ModelObject &object) {
        const auto lean = [](const double radius, const double height, const float z_shift) {
            indexed_triangle_set its{make_cylinder(radius, height).its};
            for (Vec3f &vertex : its.vertices) {
                vertex.z() += z_shift;
                vertex.x() += 2.f * std::max(0.f, vertex.x()) / float(radius) * vertex.z();
            }
            return TriangleMesh{std::move(its)};
        };
        object.add_volume(lean(ring_radius, ring_height, 0.f));
        object.add_volume(lean(ring_radius - thin_wall, ring_height + 2., -1.f), ModelVolumeType::NEGATIVE_VOLUME);
    };
}

double path_length(const std::vector<Vec2d> &points)
{
    double length{0.};
    for (std::size_t i{1}; i < points.size(); ++i)
        length += (points[i] - points[i - 1]).norm();
    return length;
}

// The same ends, in either order, and the same length.
bool same_piece(const ReadLoop &a, const ReadLoop &b)
{
    const auto near = [](const Vec2d &p, const Vec2d &q) { return (p - q).norm() < 0.01; };
    return a.layer == b.layer && std::abs(a.height - b.height) < 1e-3 &&
        std::abs(path_length(a.points) - path_length(b.points)) < 0.05 &&
        ((near(a.points.front(), b.points.front()) && near(a.points.back(), b.points.back())) ||
         (near(a.points.front(), b.points.back()) && near(a.points.back(), b.points.front())));
}

} // namespace

TEST_CASE("Seam offset: arc coverage keeps open pieces and offsets closed loops", "[SeamOffset][Combined]")
{
    for (const int every : {2, 3}) {
        for (const Seam seam : all_seams) {
            const Case test{thin_wall, every, 1, "arc_coverage", seam};
            INFO(test.name());
            const std::vector<ReadLoop> plain{read_loops(slice(case_config(test, "0"), leaning_ring()))};
            std::vector<ReadLoop> loops;
            REQUIRE_NOTHROW(loops = read_loops(slice(case_config(test, "50%"), leaning_ring())));
            REQUIRE(layer_count(loops) == 13);
            std::vector<ReadLoop> open, plain_open;
            std::copy_if(loops.begin(), loops.end(), std::back_inserter(open), [](const ReadLoop &l) { return !closed(l); });
            std::copy_if(plain.begin(), plain.end(), std::back_inserter(plain_open), [](const ReadLoop &l) { return !closed(l); });
            // Only combining leaves open pieces of this ring.
            REQUIRE(!open.empty());
            REQUIRE(open.size() == plain_open.size());
            for (const ReadLoop &piece : open) {
                INFO("open piece of layer " << piece.layer << " from " << piece.points.front().x() << ", "
                                            << piece.points.front().y() << ", length " << path_length(piece.points));
                CHECK(std::count_if(plain_open.begin(), plain_open.end(), [&piece](const ReadLoop &other) {
                          return same_piece(piece, other);
                      }) == 1);
            }

            std::size_t internals{0}, holes{0};
            for (int layer{0}; layer < 13; ++layer) {
                const std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
                const ReadLoop *contour{nullptr};
                for (const ReadLoop &loop : level)
                    if (loop.external() && (contour == nullptr || closed_length(loop.points) > closed_length(contour->points)))
                        contour = &loop;
                REQUIRE(contour != nullptr);
                for (const ReadLoop &loop : level) {
                    if (&loop == contour || !closed(loop))
                        continue;
                    // The one internal starts at the offset, the hole's external at the contour's place.
                    check_start(loop, *contour, loop.external() ? 0. : 0.5);
                    ++(loop.external() ? holes : internals);
                }
            }
            CHECK(holes == 13);
            CHECK(internals > 0);
        }
    }
}

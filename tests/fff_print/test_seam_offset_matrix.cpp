// Internal seam offset: a matrix of walls and seam methods, checked on the G-code.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "libslic3r/TriangleSelector.hpp"

#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace SeamOffsetTest;

namespace {

constexpr double tolerance{0.1};
constexpr double radius{15.};
constexpr double height{1.};
constexpr double cone_height{2.4};
// The wall of the cone-shaped hole: thick at the bottom, so that nothing overhangs.
constexpr double cone_bottom_wall{4.};
constexpr double cone_top_wall{.9};
// The eccentric ring: a hole of this radius, shifted towards +X.
constexpr double eccentric_hole_radius{11.};
// The centre of the object of apply_print().
const Vec2d centre{100., 100.};

// ---- The written list
//
// Each pair of values of two factors is in at least one row, which "the case list covers every pair" verifies.
// 45 rows are the least possible: 9 walls and 5 methods.

enum class Wall { R09, R13, R17, R21, R25, R60, Eccentric, Cone, L };
enum class Gen { Arachne, Classic };
enum class Method { Aligned, Rear, Nearest, Random, Rotating };
enum class Holes { Alternate, Same, Opposite };
enum class Value { Half, Quarter, TenMm };
// external_perimeters_first and first_internal_perimeter_last.
enum class Order { Default, ExternalFirst, FirstInternalLast, Both };

struct Case
{
    Wall wall;
    Gen generator;
    Method method;
    Holes holes;
    Value value;
    Order order;
};

const std::vector<Case> cases{
    {Wall::R09, Gen::Arachne, Method::Rear, Holes::Opposite, Value::TenMm, Order::FirstInternalLast},
    {Wall::R09, Gen::Arachne, Method::Nearest, Holes::Alternate, Value::Quarter, Order::Default},
    {Wall::R09, Gen::Arachne, Method::Random, Holes::Alternate, Value::Half, Order::Both},
    {Wall::R09, Gen::Arachne, Method::Rotating, Holes::Alternate, Value::Half, Order::Default},
    {Wall::R09, Gen::Classic, Method::Aligned, Holes::Same, Value::Half, Order::ExternalFirst},
    {Wall::R13, Gen::Arachne, Method::Aligned, Holes::Same, Value::Quarter, Order::Both},
    {Wall::R13, Gen::Arachne, Method::Rear, Holes::Opposite, Value::TenMm, Order::Default},
    {Wall::R13, Gen::Arachne, Method::Nearest, Holes::Alternate, Value::Half, Order::Default},
    {Wall::R13, Gen::Arachne, Method::Random, Holes::Alternate, Value::Half, Order::ExternalFirst},
    {Wall::R13, Gen::Classic, Method::Rotating, Holes::Alternate, Value::Half, Order::FirstInternalLast},
    {Wall::R17, Gen::Arachne, Method::Aligned, Holes::Opposite, Value::Half, Order::FirstInternalLast},
    {Wall::R17, Gen::Arachne, Method::Rear, Holes::Same, Value::TenMm, Order::Default},
    {Wall::R17, Gen::Arachne, Method::Nearest, Holes::Alternate, Value::Half, Order::Both},
    {Wall::R17, Gen::Arachne, Method::Rotating, Holes::Alternate, Value::Half, Order::Default},
    {Wall::R17, Gen::Classic, Method::Random, Holes::Alternate, Value::Quarter, Order::ExternalFirst},
    {Wall::R21, Gen::Arachne, Method::Aligned, Holes::Alternate, Value::Half, Order::FirstInternalLast},
    {Wall::R21, Gen::Arachne, Method::Rear, Holes::Alternate, Value::Half, Order::Default},
    {Wall::R21, Gen::Arachne, Method::Nearest, Holes::Alternate, Value::Half, Order::Both},
    {Wall::R21, Gen::Arachne, Method::Rotating, Holes::Same, Value::TenMm, Order::ExternalFirst},
    {Wall::R21, Gen::Classic, Method::Random, Holes::Opposite, Value::Quarter, Order::Default},
    {Wall::R25, Gen::Arachne, Method::Aligned, Holes::Alternate, Value::Half, Order::FirstInternalLast},
    {Wall::R25, Gen::Arachne, Method::Rear, Holes::Opposite, Value::Quarter, Order::ExternalFirst},
    {Wall::R25, Gen::Arachne, Method::Nearest, Holes::Alternate, Value::Half, Order::Default},
    {Wall::R25, Gen::Arachne, Method::Rotating, Holes::Same, Value::TenMm, Order::Default},
    {Wall::R25, Gen::Classic, Method::Random, Holes::Alternate, Value::Half, Order::Both},
    {Wall::R60, Gen::Arachne, Method::Aligned, Holes::Alternate, Value::TenMm, Order::Default},
    {Wall::R60, Gen::Arachne, Method::Rear, Holes::Opposite, Value::Quarter, Order::FirstInternalLast},
    {Wall::R60, Gen::Arachne, Method::Random, Holes::Alternate, Value::Half, Order::Both},
    {Wall::R60, Gen::Arachne, Method::Rotating, Holes::Alternate, Value::Half, Order::Default},
    {Wall::R60, Gen::Classic, Method::Nearest, Holes::Same, Value::Half, Order::ExternalFirst},
    {Wall::Eccentric, Gen::Arachne, Method::Aligned, Holes::Alternate, Value::Half, Order::Default},
    {Wall::Eccentric, Gen::Arachne, Method::Rear, Holes::Alternate, Value::Half, Order::Default},
    {Wall::Eccentric, Gen::Arachne, Method::Nearest, Holes::Alternate, Value::Half, Order::ExternalFirst},
    {Wall::Eccentric, Gen::Arachne, Method::Random, Holes::Same, Value::TenMm, Order::FirstInternalLast},
    {Wall::Eccentric, Gen::Classic, Method::Rotating, Holes::Opposite, Value::Quarter, Order::Both},
    {Wall::Cone, Gen::Arachne, Method::Aligned, Holes::Alternate, Value::Half, Order::FirstInternalLast},
    {Wall::Cone, Gen::Arachne, Method::Rear, Holes::Same, Value::Half, Order::Default},
    {Wall::Cone, Gen::Arachne, Method::Random, Holes::Alternate, Value::Quarter, Order::ExternalFirst},
    {Wall::Cone, Gen::Arachne, Method::Rotating, Holes::Alternate, Value::Half, Order::Default},
    {Wall::Cone, Gen::Classic, Method::Nearest, Holes::Opposite, Value::TenMm, Order::Both},
    {Wall::L, Gen::Arachne, Method::Aligned, Holes::Alternate, Value::Half, Order::Default},
    {Wall::L, Gen::Arachne, Method::Nearest, Holes::Same, Value::Quarter, Order::FirstInternalLast},
    {Wall::L, Gen::Arachne, Method::Random, Holes::Opposite, Value::Half, Order::Default},
    {Wall::L, Gen::Arachne, Method::Rotating, Holes::Alternate, Value::Half, Order::ExternalFirst},
    {Wall::L, Gen::Classic, Method::Rear, Holes::Alternate, Value::TenMm, Order::Both},
};

const char *name_of(const Wall wall)
{
    const char *names[]{"ring 0.9", "ring 1.3", "ring 1.7", "ring 2.1", "ring 2.5", "ring 6", "eccentric ring",
                        "cone-shaped hole", "L"};
    return names[int(wall)];
}
const char *name_of(const Gen generator) { return generator == Gen::Arachne ? "arachne" : "classic"; }
const char *name_of(const Method method)
{
    const char *names[]{"aligned", "rear", "nearest", "random", "rotating"};
    return names[int(method)];
}
const char *name_of(const Holes holes)
{
    const char *names[]{"alternate", "same", "opposite"};
    return names[int(holes)];
}
const char *name_of(const Value value)
{
    const char *names[]{"50%", "25%", "10"};
    return names[int(value)];
}
const char *name_of(const Order order)
{
    const char *names[]{"default order", "external first", "first internal last", "external first + first internal last"};
    return names[int(order)];
}

std::string name_of(const Case &test)
{
    return std::string{name_of(test.wall)} + ", " + name_of(test.generator) + ", " + name_of(test.method) + ", " +
        name_of(test.holes) + ", " + name_of(test.value) + ", " + name_of(test.order);
}

bool is_plain_ring(const Wall wall) { return wall <= Wall::R60; }

// The wall of a plain ring.
double ring_wall(const Wall wall)
{
    const double walls[]{.9, 1.3, 1.7, 2.1, 2.5, 6.};
    return walls[int(wall)];
}

// ---- Models

AddVolumes eccentric_ring(const double thinnest_wall)
{
    return [=](ModelObject &object) {
        object.add_volume(make_cylinder(radius, height));
        TriangleMesh hole{make_cylinder(eccentric_hole_radius, height + 2.)};
        hole.translate(float(radius - eccentric_hole_radius - thinnest_wall), 0.f, -1.f);
        object.add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
    };
}

double cone_wall_at(const double z) { return cone_bottom_wall + (cone_top_wall - cone_bottom_wall) * z / cone_height; }

AddVolumes cone_shaped_hole()
{
    return [](ModelObject &object) {
        object.add_volume(make_cylinder(radius, cone_height));
        indexed_triangle_set its{make_cylinder(1., cone_height + 2.).its};
        for (Vec3f &vertex : its.vertices) {
            vertex.z() -= 1.f;
            const float scale{float(radius - cone_wall_at(vertex.z()))};
            vertex.x() *= scale;
            vertex.y() *= scale;
        }
        object.add_volume(TriangleMesh{std::move(its)}, ModelVolumeType::NEGATIVE_VOLUME);
    };
}

constexpr double eccentric_thinnest{1.7};

AddVolumes model_of(const Wall wall)
{
    switch (wall) {
    case Wall::Eccentric: return eccentric_ring(eccentric_thinnest);
    case Wall::Cone: return cone_shaped_hole();
    case Wall::L: return l_shape(height);
    default: return ring(ring_wall(wall), radius, height);
    }
}

Vec2d box_centre(const std::vector<Vec2d> &points)
{
    Vec2d low{points.front()}, high{points.front()};
    for (const Vec2d &point : points) {
        low = low.cwiseMin(point);
        high = high.cwiseMax(point);
    }
    return (low + high) / 2.;
}

// Tells the loops of the contour's side of a wall from those of the hole's side.
using ContourSide = std::function<bool(const ReadLoop &)>;

// A small loop beside the axis, as the classic generator leaves in a wall. It is a contour of its own.
bool island(const ReadLoop &loop, const Vec2d &axis) { return (box_centre(loop.points) - axis).norm() > 5.; }

// Concentric circles around `axis`: the contour's side is outside the middle of the wall.
ContourSide around(const Vec2d &axis, const std::function<double(const ReadLoop &)> &wall)
{
    return [=](const ReadLoop &loop) {
        return island(loop, axis) || (loop.points.front() - axis).norm() > radius - wall(loop) / 2.;
    };
}

ContourSide eccentric_side(const double thinnest_wall)
{
    return [=](const ReadLoop &loop) {
        const Vec2d hole{centre + Vec2d{radius - eccentric_hole_radius - thinnest_wall, 0.}};
        const Vec2d own{box_centre(loop.points)};
        return island(loop, centre) || (own - centre).norm() < (own - hole).norm();
    };
}

ContourSide side_of(const Wall wall)
{
    switch (wall) {
    case Wall::Eccentric: return eccentric_side(eccentric_thinnest);
    case Wall::Cone:
        return around(centre, [](const ReadLoop &loop) { return cone_wall_at(loop.level() - loop.height / 2.); });
    case Wall::L: return [](const ReadLoop &) { return true; };
    default: return around(centre, [wall](const ReadLoop &) { return ring_wall(wall); });
    }
}

// ---- Slicing

DynamicPrintConfig case_config(const Case &test, const Order order)
{
    DynamicPrintConfig config{gcode_config({
        {"perimeter_generator", name_of(test.generator)},
        {"seam_position", name_of(test.method)},
        {"internal_seam_offset", name_of(test.value)},
        {"internal_seam_offset_holes", name_of(test.holes)},
    })};
    config.set_deserialize_strict({
        {"external_perimeters_first", order == Order::ExternalFirst || order == Order::Both ? "1" : "0"},
        {"first_internal_perimeter_last", order == Order::FirstInternalLast || order == Order::Both ? "1" : "0"},
    });
    return config;
}

// The end comes back to the start, but for the seam gap. Open paths are not placed.
bool closed(const ReadLoop &loop) { return (loop.points.front() - loop.points.back()).norm() < 0.2; }

// The width of the extrusion which leaves `from` on a layer.
double width_at(const std::string &gcode, const int layer, const Vec2d &from)
{
    std::istringstream in{gcode};
    std::string line;
    Vec2d position{0., 0.};
    double width{0.};
    int at_layer{-1};
    while (std::getline(in, line)) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            ++at_layer;
        else if (line.rfind(";WIDTH:", 0) == 0)
            width = std::stod(line.substr(7));
        if (line.rfind("G1 ", 0) != 0)
            continue;
        const std::string move{line.substr(0, line.find(';'))};
        const std::size_t x{move.find(" X")}, y{move.find(" Y")};
        if (x == std::string::npos && y == std::string::npos)
            continue;
        if (at_layer == layer && move.find(" E") != std::string::npos && (position - from).norm() < 1e-3)
            return width;
        if (x != std::string::npos)
            position.x() = std::stod(move.substr(x + 2));
        if (y != std::string::npos)
            position.y() = std::stod(move.substr(y + 2));
    }
    FAIL("no extrusion from the point");
    return 0.;
}

// An open path which ends where a closed loop starts is followed by it without a travel, and read_loops()
// joins the two: the loop is split off, so that its start is seen.
std::vector<ReadLoop> split_joined(const std::vector<ReadLoop> &loops, const std::string &gcode)
{
    std::vector<ReadLoop> result;
    for (const ReadLoop &loop : loops) {
        std::size_t start{0};
        if (!closed(loop)) {
            double length{0.};
            for (std::size_t i{1}; i + 3 < loop.points.size() && start == 0; ++i) {
                length += (loop.points[i] - loop.points[i - 1]).norm();
                if (length > .2 && (loop.points[i] - loop.points.back()).norm() < .1)
                    start = i;
            }
        }
        if (start == 0) {
            result.push_back(loop);
            continue;
        }
        ReadLoop open{loop}, ring{loop};
        open.points.erase(open.points.begin() + start + 1, open.points.end());
        open.z.erase(open.z.begin() + start + 1, open.z.end());
        ring.points.erase(ring.points.begin(), ring.points.begin() + start);
        ring.z.erase(ring.z.begin(), ring.z.begin() + start);
        ring.width = width_at(gcode, ring.layer, ring.points.front());
        result.push_back(std::move(open));
        result.push_back(std::move(ring));
    }
    return result;
}

struct Slice
{
    std::vector<ReadLoop> loops;
    // The seam offset warnings, one per object which has something to report.
    std::vector<std::string> warnings;

    std::string warning() const
    {
        std::string all;
        for (const std::string &warning : warnings)
            all += warning + "\n";
        return all;
    }
};

Slice slice_print(Print &print)
{
    Slice result;
    const std::string gcode{Test::gcode(print)};
    result.loops = split_joined(read_loops(gcode), gcode);
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && warning.message.find("seam offset") != std::string::npos)
            result.warnings.push_back(warning.message);
    return result;
}

Slice slice_model(const DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    const auto sliced{apply_print(config, {Object{add_volumes}})};
    return slice_print(sliced->print);
}

// The layer count of a line of the warning, 0 without the line.
std::size_t warned_layers(const std::string &warning, const std::string &before)
{
    const std::size_t at{warning.find(before)};
    return at == std::string::npos ? 0 : std::stoul(warning.substr(at + before.size()));
}

std::size_t warned_touching(const std::string &warning) { return warned_layers(warning, "Seams still touch on "); }

// ---- What the G-code shows

// D12: the layers on which two closed loops start closer than 1.5 mean widths. Nothing is combined here,
// so only the loops of one layer have overlapping heights.
std::size_t touching_layers(const std::vector<ReadLoop> &loops)
{
    std::set<int> result;
    for (std::size_t i{0}; i < loops.size(); ++i)
        for (std::size_t j{i + 1}; j < loops.size() && loops[j].layer == loops[i].layer; ++j)
            if (closed(loops[i]) && closed(loops[j]) &&
                (loops[i].points.front() - loops[j].points.front()).norm() <
                    1.5 * (loops[i].width + loops[j].width) / 2.)
                result.insert(loops[i].layer);
    return result.size();
}

// The point of the loop, closing segment included, closest to `from`.
Vec2d closest_point(const std::vector<Vec2d> &points, const Vec2d &from)
{
    Vec2d result{points.front()};
    for (std::size_t i{0}; i < points.size(); ++i) {
        const Vec2d edge{points[(i + 1) % points.size()] - points[i]};
        const double t{
            edge.squaredNorm() > 0. ? std::clamp((from - points[i]).dot(edge) / edge.squaredNorm(), 0., 1.) : 0.
        };
        const Vec2d candidate{points[i] + t * edge};
        if ((candidate - from).squaredNorm() < (result - from).squaredNorm())
            result = candidate;
    }
    return result;
}

// The loops crossed going through the wall from the start of the loop `from`, that one first. D13: the next
// one is the nearest within 3 mean widths whose way back is at most 1.35 mean widths. What lies closer than
// half a width along the current one is the same wall line and counts once. Ends on an external.
std::vector<std::size_t> through_wall(const std::vector<ReadLoop> &level, const std::size_t from)
{
    std::vector<std::size_t> chain{from};
    std::set<std::size_t> visited{from};
    Vec2d position{level[from].points.front()};
    while (true) {
        const ReadLoop &current{level[chain.back()]};
        std::vector<std::tuple<double, std::size_t, Vec2d>> near;
        for (std::size_t i{0}; i < level.size(); ++i) {
            if (visited.count(i) > 0)
                continue;
            const Vec2d point{closest_point(level[i].points, position)};
            if ((point - position).norm() <= 3. * (current.width + level[i].width) / 2.)
                near.emplace_back((point - position).norm(), i, point);
        }
        std::sort(near.begin(), near.end(), [](const auto &a, const auto &b) {
            return std::get<0>(a) < std::get<0>(b);
        });
        auto next{near.end()};
        for (auto candidate{near.begin()}; candidate != near.end(); ++candidate) {
            const auto &[distance, i, point]{*candidate};
            const double mean{(current.width + level[i].width) / 2.};
            const double back{(closest_point(current.points, point) - point).norm()};
            if (back < .5 * mean)
                visited.insert(i);
            else if (next == near.end() && back <= 1.35 * mean)
                next = candidate;
        }
        if (next == near.end())
            return chain;
        chain.push_back(std::get<1>(*next));
        visited.insert(chain.back());
        position = std::get<2>(*next);
        if (level[chain.back()].external())
            return chain;
    }
}

struct Checked
{
    std::size_t internals{0};
    // Layers on which the walk from the contour's seam did and did not reach a hole's external.
    std::size_t through_to_hole{0}, not_through{0};
    // Loops in the walk on each layer.
    std::set<std::size_t> chain_sizes;
};

// Checks the start of every closed internal, and of the hole's external of a wall which the walk goes through.
// Loops at an odd position start at the offset from the external, the others at its place.
Checked check_starts(
    const std::vector<ReadLoop> &loops, const ContourSide &contour_side, const Value value, const Holes holes
)
{
    const auto offset_of = [value](const double length) {
        return value == Value::TenMm ? 10. : (value == Value::Half ? .5 : .25) * length;
    };
    Checked result;
    REQUIRE(!loops.empty());
    for (int layer{0}; layer <= loops.back().layer; ++layer) {
        const std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
        const ReadLoop *contour{nullptr}, *hole{nullptr};
        for (const ReadLoop &loop : level)
            if (loop.external() && closed(loop))
                (contour_side(loop) ? contour : hole) = &loop;
        INFO("layer " << layer);
        REQUIRE(contour != nullptr);
        const std::vector<std::size_t> chain{through_wall(level, contour - level.data())};
        result.chain_sizes.insert(chain.size());
        ++(level[chain.back()].external() && chain.size() > 1 ? result.through_to_hole : result.not_through);

        for (std::size_t i{0}; i < level.size(); ++i) {
            const ReadLoop &loop{level[i]};
            const std::size_t position{std::size_t(std::find(chain.begin(), chain.end(), i) - chain.begin())};
            const bool in_chain{position < chain.size()};
            if (&loop == contour || !closed(loop) || (loop.external() && !in_chain))
                continue;

            const double length{closed_length(loop.points)};
            const ReadLoop *reference{contour};
            std::size_t count{position};
            if (!in_chain) {
                REQUIRE((loop.role == "First internal perimeter" || loop.role == "Second internal perimeter"));
                reference = contour_side(loop) ? contour : hole;
                count = loop.role == "First internal perimeter" ? 1 : 2;
                REQUIRE(reference != nullptr);
            }
            double expected{count % 2 == 1 ? offset_of(length) : 0.};
            if (loop.external() && holes == Holes::Same)
                expected = 0.;
            else if (loop.external() && holes == Holes::Opposite)
                expected = length / 2.;

            const double ahead{offset_ahead(loop.points, reference->points.front())};
            INFO(loop.role << (in_chain ? ", in the walk at " : ", outside the walk at ") << count << ": " << ahead
                           << " of " << length << ", expected " << expected);
            CHECK(arc_error(ahead, expected, length) < tolerance);
            result.internals += !loop.external();
        }
    }
    return result;
}

std::vector<ReadLoop> contour_externals(const std::vector<ReadLoop> &loops, const ContourSide &contour_side)
{
    std::vector<ReadLoop> result;
    std::copy_if(loops.begin(), loops.end(), std::back_inserter(result), [&](const ReadLoop &loop) {
        return loop.external() && contour_side(loop);
    });
    return result;
}

// The same loops of every layer start at the same points, whatever the order in which they are printed.
void check_same_starts(const std::vector<ReadLoop> &first, const std::vector<ReadLoop> &second)
{
    REQUIRE(first.size() == second.size());
    std::vector<bool> used(second.size(), false);
    for (const ReadLoop &loop : first) {
        std::size_t match{second.size()};
        double closest{std::numeric_limits<double>::max()};
        for (std::size_t i{0}; i < second.size(); ++i) {
            if (used[i] || second[i].layer != loop.layer || second[i].role != loop.role)
                continue;
            // The same line, told by its place and length, not by its start.
            const double difference{
                (box_centre(second[i].points) - box_centre(loop.points)).norm() +
                std::abs(closed_length(second[i].points) - closed_length(loop.points))
            };
            if (difference < closest) {
                closest = difference;
                match = i;
            }
        }
        INFO("layer " << loop.layer << ", " << loop.role << " of length " << closed_length(loop.points));
        REQUIRE(match < second.size());
        used[match] = true;
        CHECK((loop.points.front() - second[match].points.front()).norm() < 0.01);
    }
}

double angle_from(const Vec2d &start, const double degrees)
{
    const Vec2d direction{start - centre};
    return std::abs(std::remainder(std::atan2(direction.y(), direction.x()) * 180. / M_PI - degrees, 360.));
}

} // namespace

TEST_CASE("Seam offset matrix: the case list covers every pair", "[SeamOffset][Matrix]")
{
    const std::size_t sizes[]{9, 2, 5, 3, 3, 4};
    std::set<std::tuple<std::size_t, int, std::size_t, int>> pairs;
    for (const Case &test : cases) {
        const int values[]{int(test.wall), int(test.generator), int(test.method),
                           int(test.holes), int(test.value), int(test.order)};
        for (std::size_t i{0}; i < 6; ++i)
            for (std::size_t j{i + 1}; j < 6; ++j)
                pairs.emplace(i, values[i], j, values[j]);
    }
    std::size_t expected{0};
    for (std::size_t i{0}; i < 6; ++i)
        for (std::size_t j{i + 1}; j < 6; ++j)
            expected += sizes[i] * sizes[j];
    CHECK(pairs.size() == expected);
}

TEST_CASE("Seam offset matrix: walls and methods", "[SeamOffset][Matrix]")
{
    // So that the comparison of the contact counts is not only between zeros.
    std::size_t cases_with_contacts{0};
    for (const Case &test : cases) {
        INFO(name_of(test));
        Slice sliced;
        REQUIRE_NOTHROW(sliced = slice_model(case_config(test, test.order), model_of(test.wall)));
        const int layers{test.wall == Wall::Cone ? 12 : 5};
        REQUIRE(!sliced.loops.empty());
        REQUIRE(sliced.loops.back().layer + 1 == layers);

        const Checked checked{check_starts(sliced.loops, side_of(test.wall), test.value, test.holes)};
        const std::string warning{sliced.warning()};
        INFO("warning: " << warning);
        const std::size_t touching{touching_layers(sliced.loops)};
        CHECK(warned_touching(warning) == touching);
        cases_with_contacts += touching > 0;
        CHECK(warning.find("overhang") == std::string::npos);
        CHECK(warning.find("blocker") == std::string::npos);
        if (test.holes == Holes::Alternate)
            CHECK(warning.find("holes setting") == std::string::npos);

        // The case is worth nothing if the model did not give the wall it stands for.
        // The classic generator puts gap fill, not a perimeter, into the ring of 1.3.
        if (test.wall >= Wall::R17 || (test.wall == Wall::R13 && test.generator == Gen::Arachne))
            CHECK(checked.internals > 0);
        if (test.wall == Wall::R60 || test.wall == Wall::L)
            CHECK(checked.through_to_hole == 0);
        if (test.wall == Wall::Cone) {
            CHECK(checked.through_to_hole > 0);
            CHECK(checked.not_through > 0);
        }
        // Arachne makes a thin ring of N = 0 to 4 internals, crossed from side to side.
        if (test.generator == Gen::Arachne && test.wall <= Wall::R25) {
            CHECK(checked.chain_sizes == std::set<std::size_t>{std::size_t(test.wall) + 2});
            CHECK(checked.not_through == 0);
        }
        if (is_plain_ring(test.wall) && test.holes == Holes::Alternate)
            CHECK(touching == 0);

        if (test.order == Order::Default)
            continue;
        if (test.method != Method::Random) {
            const Slice reordered{slice_model(case_config(test, Order::Default), model_of(test.wall))};
            check_same_starts(sliced.loops, reordered.loops);
        } else {
            // Upstream's random places depend on the print order, with the offset off too. So: the offset
            // leaves the contour's externals of this order where they are, and check_starts() above has tied
            // the other loops to them.
            DynamicPrintConfig config{case_config(test, test.order)};
            config.set_deserialize_strict({{"internal_seam_offset", "0"}});
            const Slice off{slice_model(config, model_of(test.wall))};
            check_same_starts(
                contour_externals(sliced.loops, side_of(test.wall)), contour_externals(off.loops, side_of(test.wall))
            );
        }
    }
    CHECK(cases_with_contacts > 0);
}

// Audit C, FINDING-01: internals of facing walls can start at the same place where the wall is thin away from
// the contour's seam. Placement is as planned; what is checked is that the warning tells what the G-code does.
TEST_CASE("Seam offset matrix: eccentric ring with the seam on the thick side", "[SeamOffset][Matrix]")
{
    for (const Gen generator : {Gen::Arachne, Gen::Classic}) {
        for (const double thinnest_wall : {1.7, 1.3}) {
            DynamicPrintConfig config{gcode_config({
                {"perimeter_generator", name_of(generator)},
                {"seam_position", "rotating"},
                {"seam_rotation_count", "1"},
                {"seam_rotation_start", "180"},
                {"internal_seam_offset", "50%"},
            })};
            INFO(name_of(generator) << ", thinnest wall " << thinnest_wall);
            Slice sliced;
            REQUIRE_NOTHROW(sliced = slice_model(config, eccentric_ring(thinnest_wall)));
            const ContourSide contour_side{eccentric_side(thinnest_wall)};
            for (const ReadLoop &loop : sliced.loops)
                if (loop.external() && contour_side(loop))
                    CHECK(angle_from(loop.points.front(), 180.) < 1.);
            const Checked checked{check_starts(sliced.loops, contour_side, Value::Half, Holes::Alternate)};
            CHECK(checked.internals > 0);
            const std::string warning{sliced.warning()};
            INFO("warning: " << warning);
            CHECK(warned_touching(warning) == touching_layers(sliced.loops));
        }
    }
}

namespace {

// The loops left or right of x = 100, moved by -shift.
std::vector<ReadLoop> loops_of_side(const std::vector<ReadLoop> &loops, const bool left, const double shift)
{
    std::vector<ReadLoop> result;
    for (const ReadLoop &loop : loops)
        if ((loop.points.front().x() < 100.) == left) {
            result.push_back(loop);
            for (Vec2d &point : result.back().points)
                point.x() -= shift;
        }
    return result;
}

} // namespace

TEST_CASE("Seam offset matrix: two instances", "[SeamOffset][Matrix]")
{
    for (const Method method : {Method::Aligned, Method::Nearest, Method::Random, Method::Rotating}) {
        INFO(name_of(method));
        const DynamicPrintConfig config{gcode_config({
            {"seam_position", name_of(method)},
            {"internal_seam_offset", "25%"},
        })};
        const auto sliced_print{apply_print(config, {Object{ring(1.7, radius, height), {60., 100.}}})};
        sliced_print->model.objects.front()->add_instance()->set_offset(Vec3d(140., 100., 0.));
        sliced_print->print.apply(sliced_print->model, config);
        Slice sliced;
        REQUIRE_NOTHROW(sliced = slice_print(sliced_print->print));

        const std::vector<ReadLoop> left{loops_of_side(sliced.loops, true, -40.)};
        const std::vector<ReadLoop> right{loops_of_side(sliced.loops, false, 40.)};
        // Four loops on each of five layers, both now around (100, 100).
        REQUIRE(left.size() == 20);
        REQUIRE(right.size() == 20);
        check_starts(left, side_of(Wall::R17), Value::Quarter, Holes::Alternate);
        check_starts(right, side_of(Wall::R17), Value::Quarter, Holes::Alternate);
        check_same_starts(left, right);
        CHECK(touching_layers(left) == 0);
        CHECK(touching_layers(right) == 0);
        CHECK(sliced.warnings.empty());
    }
}

TEST_CASE("Seam offset matrix: two objects with different settings", "[SeamOffset][Matrix]")
{
    for (const Gen generator : {Gen::Arachne, Gen::Classic}) {
        INFO(name_of(generator));
        const DynamicPrintConfig config{gcode_config({{"perimeter_generator", name_of(generator)}})};
        Object first{ring(1.7, radius, height), {60., 100.}};
        first.overrides = {
            {"seam_position", "aligned"}, {"internal_seam_offset", "25%"}, {"internal_seam_offset_holes", "same"}};
        Object second{ring(1.3, radius, height), {140., 100.}};
        second.overrides = {{"seam_position", "rotating"}, {"internal_seam_offset", "10"}};
        const auto sliced_print{apply_print(config, {first, second})};
        sliced_print->model.objects[0]->name = "first.stl";
        sliced_print->model.objects[1]->name = "second.stl";
        sliced_print->print.apply(sliced_print->model, config);
        Slice sliced;
        REQUIRE_NOTHROW(sliced = slice_print(sliced_print->print));

        const std::vector<ReadLoop> left{loops_of_side(sliced.loops, true, -40.)};
        const std::vector<ReadLoop> right{loops_of_side(sliced.loops, false, 40.)};
        check_starts(left, side_of(Wall::R17), Value::Quarter, Holes::Same);
        check_starts(right, side_of(Wall::R13), Value::TenMm, Holes::Alternate);

        std::string first_warning, second_warning;
        for (const std::string &warning : sliced.warnings)
            (warning.find("first.stl") != std::string::npos ? first_warning : second_warning) += warning;
        INFO("first: " << first_warning << "\nsecond: " << second_warning);
        CHECK(warned_touching(first_warning) == touching_layers(left));
        CHECK(warned_touching(second_warning) == touching_layers(right));
        // "Same" puts the hole's external on the first internal of a wall with two internals.
        CHECK(warned_layers(first_warning, "at the same place on ") == 5);
        CHECK(second_warning.empty());
    }
}

// ---- Painting

namespace {

struct Paint
{
    TriangleStateType state;
    // The side facets of the cylinder of this radius, within `half_width` degrees of `degrees`.
    double radius, degrees, half_width;
};

void paint(ModelVolume &volume, const std::vector<Paint> &paints)
{
    TriangleSelector selector{volume.mesh()};
    const indexed_triangle_set &its{volume.mesh().its};
    for (const Paint &item : paints) {
        std::size_t painted{0};
        for (std::size_t i{0}; i < its.indices.size(); ++i) {
            const Vec3f &a{its.vertices[its.indices[i][0]]};
            const Vec3f &b{its.vertices[its.indices[i][1]]};
            const Vec3f &c{its.vertices[its.indices[i][2]]};
            // Not the top and the bottom.
            if (std::abs((b - a).cross(c - a).normalized().z()) > .5f)
                continue;
            const Vec2d middle{((a + b + c) / 3.f).head<2>().cast<double>()};
            const double angle{std::atan2(middle.y(), middle.x()) * 180. / M_PI};
            if (std::abs(middle.norm() - item.radius) > .5 ||
                std::abs(std::remainder(angle - item.degrees, 360.)) > item.half_width)
                continue;
            selector.set_facet(int(i), item.state);
            ++painted;
        }
        REQUIRE(painted > 0);
    }
    REQUIRE(volume.seam_facets.set(selector));
}

AddVolumes painted_cylinder(const std::vector<Paint> &paints)
{
    return [=](ModelObject &object) {
        ModelVolume *volume{object.add_volume(make_cylinder(radius, height))};
        if (!paints.empty())
            paint(*volume, paints);
    };
}

// A tube as one mesh, so that the surface of the hole can be painted.
indexed_triangle_set tube(const double wall)
{
    constexpr int sides{180};
    indexed_triangle_set its;
    for (int i{0}; i < sides; ++i) {
        const double angle{2. * M_PI * i / sides};
        for (const double r : {radius, radius - wall})
            for (const double z : {0., height})
                its.vertices.emplace_back(float(r * std::cos(angle)), float(r * std::sin(angle)), float(z));
    }
    for (int i{0}; i < sides; ++i) {
        // Outer bottom and top, inner bottom and top, of this side and the next.
        const int a{4 * i}, b{4 * ((i + 1) % sides)};
        const auto quad = [&its](const int p, const int q, const int r, const int s) {
            its.indices.emplace_back(p, q, r);
            its.indices.emplace_back(p, r, s);
        };
        quad(a, b, b + 1, a + 1);
        quad(a + 2, a + 3, b + 3, b + 2);
        quad(a + 1, b + 1, b + 3, a + 3);
        quad(a, a + 2, b + 2, b);
    }
    return its;
}

AddVolumes painted_tube(const double wall, const std::vector<Paint> &paints)
{
    return [=](ModelObject &object) {
        ModelVolume *volume{object.add_volume(TriangleMesh{tube(wall)})};
        paint(*volume, paints);
    };
}

DynamicPrintConfig painting_config(const Method method)
{
    return gcode_config({{"seam_position", name_of(method)}, {"internal_seam_offset", "50%"}});
}

} // namespace

TEST_CASE("Seam offset matrix: internals follow a painted enforcer", "[SeamOffset][Matrix]")
{
    const AddVolumes model{painted_cylinder({{TriangleStateType::ENFORCER, radius, 0., 4.}})};
    for (const Method method : {Method::Aligned, Method::Rear, Method::Nearest, Method::Random}) {
        INFO(name_of(method));
        const Slice sliced{slice_model(painting_config(method), model)};
        std::size_t externals{0};
        for (const ReadLoop &loop : sliced.loops)
            if (loop.external()) {
                CHECK(angle_from(loop.points.front(), 0.) < 6.);
                ++externals;
            }
        CHECK(externals == 5);
        const Checked checked{
            check_starts(sliced.loops, [](const ReadLoop &) { return true; }, Value::Half, Holes::Alternate)};
        CHECK(checked.internals == 10);
        CHECK(touching_layers(sliced.loops) == 0);
        CHECK(sliced.warnings.empty());
    }
}

TEST_CASE("Seam offset matrix: a moved start on a painted blocker is kept and warned about",
    "[SeamOffset][Matrix]")
{
    const Paint enforcer{TriangleStateType::ENFORCER, radius, 0., 4.};
    for (const Method method : {Method::Aligned, Method::Nearest}) {
        INFO(name_of(method));
        const Slice plain{slice_model(painting_config(method), painted_cylinder({enforcer}))};
        const Slice blocked{slice_model(
            painting_config(method),
            painted_cylinder({enforcer, {TriangleStateType::BLOCKER, radius, 180., 20.}})
        )};
        CHECK(plain.warnings.empty());
        check_same_starts(blocked.loops, plain.loops);
        const std::string warning{blocked.warning()};
        INFO("warning: " << warning);
        CHECK(warning.find("A moved seam is on a painted seam blocker on 5 layer(s), first at height 0.2 mm.")
              != std::string::npos);
        CHECK(warned_touching(warning) == 0);
        CHECK(touching_layers(blocked.loops) == 0);
    }
}

// D8: the hole's external keeps a painted seam, also where the wall says otherwise.
TEST_CASE("Seam offset matrix: a painted hole of a thin wall keeps its seam", "[SeamOffset][Matrix]")
{
    constexpr double wall{1.3};
    const Paint contour_enforcer{TriangleStateType::ENFORCER, radius, 0., 1.5};
    const ContourSide contour_side{around(centre, [](const ReadLoop &) { return wall; })};
    for (const Method method : {Method::Aligned, Method::Rear, Method::Nearest}) {
        INFO(name_of(method));
        // Where the one internal starts, half a loop from the contour's seam: paint the hole there.
        const Slice plain{slice_model(painting_config(method), painted_tube(wall, {contour_enforcer}))};
        const auto internal{std::find_if(plain.loops.begin(), plain.loops.end(), [](const ReadLoop &loop) {
            return !loop.external();
        })};
        REQUIRE(internal != plain.loops.end());
        CHECK(plain.warnings.empty());
        const Vec2d facing{internal->points.front() - centre};
        const double degrees{std::atan2(facing.y(), facing.x()) * 180. / M_PI};

        const Slice sliced{slice_model(
            painting_config(method),
            painted_tube(wall, {contour_enforcer, {TriangleStateType::ENFORCER, radius - wall, degrees, 1.5}})
        )};
        std::size_t holes{0};
        for (const ReadLoop &loop : sliced.loops) {
            const bool hole{loop.external() && !contour_side(loop)};
            // The hole's external at the painted place, the contour's external and the internal where they were.
            const double expected{hole || !loop.external() ? degrees : 0.};
            CHECK(angle_from(loop.points.front(), expected) < 3.);
            holes += hole;
        }
        CHECK(holes == 5);
        const std::string warning{sliced.warning()};
        INFO("warning: " << warning);
        CHECK(touching_layers(sliced.loops) == 5);
        CHECK(warned_touching(warning) == 5);
    }
}

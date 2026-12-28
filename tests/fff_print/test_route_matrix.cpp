// Continuous routes: matrix of shapes and settings (STEP-29).
//
// Each case of the written list below is sliced twice, with its route and with the menu Off, and read
// back from the G-code:
//  - every loop is either in a route or printed move for move as with Off;
//  - the filament of the wall extrusions of each layer is what its planned routes ask for;
//  - each route is one extrusion, slowed only on its links and its ramp, going one way round, within the
//    height of its layer;
//  - every link crosses at a place the plan allows: the joint of an external at 0 (or at the place the
//    holes menu names), a crossing at 0 or at the owner's offset; protection is checked on those places;
//  - the layer counts of the warning are those found in the G-code.
// The first 65 cases cover each pair of values of the eight dimensions (shape, generator, route,
// protection, offset, link length, perimeters, holes menu) at least once. A case with offset 0 routes only
// walls on which nothing is put at the offset (STEP-38), so it only counts for the pairs that name the
// offset. The last 5 are thin walls that must be routed on every layer.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <numeric>
#include <regex>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "route_fixtures.hpp"
#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
namespace RT = RouteTest;
namespace SO = SeamOffsetTest;

namespace {

// ---- The written list

enum Shape_ {
    Cube, LShape, Cylinder, Ring09, Ring17, Ring3, Ring6, Eccentric, TwoHoles, ConeHole, Overhang, Bridge, Gt2Teeth
};
enum Generator { Classic, Arachne };
enum Menu { HalfLoops, OneCrossing, HalfHeight, HalfHeightHalfLoops };
enum Protection { Keep, Strict };
enum Offset { Half, Quarter, Mm10, None };
enum Holes { Alternate, Same, Opposite };

struct Case
{
    Shape_ shape;
    Generator generator;
    Menu route;
    Protection protection;
    Offset offset;
    int link, perimeters;
    Holes holes;
};

constexpr std::array<const char *, 13> shape_names{"cube", "L", "cylinder", "0.9 mm ring", "1.7 mm ring",
    "3 mm ring", "6 mm ring", "eccentric ring", "plate with two holes", "cone hole", "overhang", "bridge",
    "gt2 teeth"};
constexpr std::array<const char *, 2> generator_names{"classic", "arachne"};
constexpr std::array<const char *, 4> route_names{
    "half_loops", "one_crossing", "half_height", "half_height_half_loops"};
constexpr std::array<const char *, 2> protection_names{"no_opening", "strict"};
constexpr std::array<const char *, 4> offset_names{"50%", "25%", "10", "0"};
constexpr std::array<const char *, 3> holes_names{"alternate", "same", "opposite"};

// shape, generator, route, protection, offset, link length in mm, perimeters, holes menu
const std::vector<Case> cases{
    {Cube, Arachne, HalfHeightHalfLoops, Strict, Quarter, 3, 2, Same},
    {Cube, Classic, HalfHeightHalfLoops, Strict, Half, 10, 5, Same},
    {Cube, Arachne, HalfLoops, Keep, None, 3, 2, Same},
    {Cube, Classic, HalfLoops, Strict, Half, 5, 3, Alternate},
    {Cube, Classic, OneCrossing, Keep, Mm10, 10, 4, Opposite},
    {LShape, Arachne, HalfHeightHalfLoops, Keep, None, 10, 5, Same},
    {LShape, Classic, HalfHeightHalfLoops, Keep, Quarter, 10, 2, Opposite},
    {LShape, Arachne, HalfLoops, Strict, Half, 3, 3, Alternate},
    {LShape, Arachne, HalfLoops, Keep, Mm10, 5, 4, Alternate},
    {LShape, Classic, OneCrossing, Strict, Mm10, 5, 5, Same},
    {Cylinder, Classic, HalfHeightHalfLoops, Strict, Mm10, 5, 4, Same},
    {Cylinder, Arachne, HalfLoops, Keep, Quarter, 3, 3, Alternate},
    {Cylinder, Classic, HalfLoops, Keep, None, 5, 3, Opposite},
    {Cylinder, Arachne, OneCrossing, Keep, Half, 10, 2, Opposite},
    {Cylinder, Classic, OneCrossing, Strict, Mm10, 3, 5, Opposite},
    {Ring09, Classic, HalfHeightHalfLoops, Strict, Half, 5, 5, Alternate},
    {Ring09, Arachne, HalfLoops, Strict, Quarter, 3, 2, Same},
    {Ring09, Classic, HalfLoops, Strict, Mm10, 3, 3, Same},
    {Ring09, Classic, HalfLoops, Strict, None, 3, 2, Same},
    {Ring09, Arachne, OneCrossing, Keep, Quarter, 10, 4, Opposite},
    {Ring17, Arachne, HalfHeightHalfLoops, Keep, Quarter, 10, 5, Opposite},
    {Ring17, Classic, HalfHeightHalfLoops, Strict, Quarter, 10, 2, Opposite},
    {Ring17, Classic, HalfHeightHalfLoops, Strict, None, 5, 5, Same},
    {Ring17, Arachne, HalfLoops, Strict, Mm10, 3, 3, Same},
    {Ring17, Classic, OneCrossing, Keep, Half, 5, 4, Alternate},
    {Ring3, Arachne, HalfHeightHalfLoops, Strict, Mm10, 3, 2, Alternate},
    {Ring3, Classic, HalfHeightHalfLoops, Keep, Quarter, 3, 5, Alternate},
    {Ring3, Arachne, HalfLoops, Strict, Mm10, 10, 4, Same},
    {Ring3, Classic, HalfLoops, Keep, None, 10, 2, Opposite},
    {Ring3, Classic, OneCrossing, Keep, Half, 5, 3, Opposite},
    {Ring6, Arachne, HalfHeightHalfLoops, Strict, Mm10, 3, 4, Alternate},
    {Ring6, Classic, HalfHeightHalfLoops, Keep, None, 5, 5, Same},
    {Ring6, Classic, HalfHeightHalfLoops, Keep, Mm10, 3, 5, Opposite},
    {Ring6, Classic, HalfLoops, Keep, Quarter, 5, 2, Opposite},
    {Ring6, Classic, OneCrossing, Keep, Half, 10, 3, Same},
    {Eccentric, Arachne, HalfHeightHalfLoops, Keep, Half, 3, 5, Same},
    {Eccentric, Classic, HalfHeightHalfLoops, Strict, Quarter, 3, 4, Alternate},
    {Eccentric, Classic, HalfLoops, Strict, None, 3, 3, Opposite},
    {Eccentric, Classic, HalfLoops, Keep, Quarter, 5, 3, Opposite},
    {Eccentric, Arachne, OneCrossing, Strict, Mm10, 10, 2, Alternate},
    {TwoHoles, Arachne, HalfHeightHalfLoops, Keep, Mm10, 3, 3, Opposite},
    {TwoHoles, Classic, HalfLoops, Strict, Quarter, 10, 4, Alternate},
    {TwoHoles, Classic, HalfLoops, Keep, None, 5, 4, Same},
    {TwoHoles, Classic, HalfLoops, Keep, Mm10, 10, 5, Opposite},
    {TwoHoles, Classic, OneCrossing, Strict, Half, 5, 2, Same},
    {ConeHole, Arachne, HalfHeightHalfLoops, Strict, Half, 10, 5, Opposite},
    {ConeHole, Arachne, HalfLoops, Strict, Mm10, 3, 2, Alternate},
    {ConeHole, Arachne, OneCrossing, Keep, Half, 3, 4, Alternate},
    {ConeHole, Classic, OneCrossing, Keep, Quarter, 5, 3, Same},
    {ConeHole, Classic, OneCrossing, Keep, None, 5, 2, Alternate},
    {Overhang, Arachne, HalfHeightHalfLoops, Strict, None, 5, 2, Same},
    {Overhang, Classic, HalfHeightHalfLoops, Keep, Mm10, 10, 3, Opposite},
    {Overhang, Classic, HalfHeightHalfLoops, Strict, Mm10, 10, 2, Alternate},
    {Overhang, Arachne, HalfLoops, Strict, Quarter, 5, 5, Same},
    {Overhang, Classic, OneCrossing, Keep, Half, 3, 4, Alternate},
    {Bridge, Arachne, HalfHeightHalfLoops, Strict, Mm10, 10, 2, Same},
    {Bridge, Arachne, HalfHeightHalfLoops, Keep, Half, 5, 3, Same},
    {Bridge, Arachne, HalfLoops, Strict, Quarter, 5, 4, Opposite},
    {Bridge, Arachne, OneCrossing, Strict, None, 5, 2, Same},
    {Bridge, Classic, OneCrossing, Keep, Half, 3, 5, Alternate},
    {Gt2Teeth, Arachne, HalfHeightHalfLoops, Strict, Quarter, 3, 4, Opposite},
    {Gt2Teeth, Classic, HalfHeightHalfLoops, Keep, Quarter, 10, 3, Same},
    {Gt2Teeth, Classic, HalfLoops, Keep, Half, 5, 2, Opposite},
    {Gt2Teeth, Arachne, OneCrossing, Strict, Mm10, 3, 5, Alternate},
    {Gt2Teeth, Classic, OneCrossing, Strict, None, 3, 4, Alternate},
    // The same rows for Half height with whole walls.
    {Cube, Arachne, HalfHeight, Strict, Quarter, 3, 2, Same},
    {Cube, Classic, HalfHeight, Strict, Half, 10, 5, Same},
    {LShape, Arachne, HalfHeight, Keep, None, 10, 5, Same},
    {LShape, Classic, HalfHeight, Keep, Quarter, 10, 2, Opposite},
    {Cylinder, Classic, HalfHeight, Strict, Mm10, 5, 4, Same},
    {Ring09, Classic, HalfHeight, Strict, Half, 5, 5, Alternate},
    {Ring17, Arachne, HalfHeight, Keep, Quarter, 10, 5, Opposite},
    {Ring17, Classic, HalfHeight, Strict, Quarter, 10, 2, Opposite},
    {Ring17, Classic, HalfHeight, Strict, None, 5, 5, Same},
    {Ring3, Arachne, HalfHeight, Strict, Mm10, 3, 2, Alternate},
    {Ring3, Classic, HalfHeight, Keep, Quarter, 3, 5, Alternate},
    {Ring6, Arachne, HalfHeight, Strict, Mm10, 3, 4, Alternate},
    {Ring6, Classic, HalfHeight, Keep, None, 5, 5, Same},
    {Ring6, Classic, HalfHeight, Keep, Mm10, 3, 5, Opposite},
    {Eccentric, Arachne, HalfHeight, Keep, Half, 3, 5, Same},
    {Eccentric, Classic, HalfHeight, Strict, Quarter, 3, 4, Alternate},
    {TwoHoles, Arachne, HalfHeight, Keep, Mm10, 3, 3, Opposite},
    {ConeHole, Arachne, HalfHeight, Strict, Half, 10, 5, Opposite},
    {Overhang, Arachne, HalfHeight, Strict, None, 5, 2, Same},
    {Overhang, Classic, HalfHeight, Keep, Mm10, 10, 3, Opposite},
    {Overhang, Classic, HalfHeight, Strict, Mm10, 10, 2, Alternate},
    {Bridge, Arachne, HalfHeight, Strict, Mm10, 10, 2, Same},
    {Bridge, Arachne, HalfHeight, Keep, Half, 5, 3, Same},
    {Gt2Teeth, Arachne, HalfHeight, Strict, Quarter, 3, 4, Opposite},
    {Gt2Teeth, Classic, HalfHeight, Keep, Quarter, 10, 3, Same},
    // Added by hand: the pairwise part routes few thin walls. All layers of these are routed.
    {Ring17, Classic, HalfLoops, Keep, Quarter, 5, 3, Opposite},
    {Ring17, Arachne, HalfLoops, Keep, Half, 3, 3, Same},
    {Ring17, Arachne, OneCrossing, Keep, Quarter, 3, 4, Opposite},
    {Ring17, Classic, OneCrossing, Keep, Quarter, 3, 4, Same},
    {Ring17, Classic, OneCrossing, Strict, Quarter, 3, 2, Opposite},
};
constexpr std::size_t first_thin_case{90};

std::string name_of(const Case &c)
{
    return std::string(shape_names[c.shape]) + ", " + generator_names[c.generator] + ", " + route_names[c.route] +
        ", " + protection_names[c.protection] + ", offset " + offset_names[c.offset] + ", link " +
        std::to_string(c.link) + ", " + std::to_string(c.perimeters) + " perimeters, holes " + holes_names[c.holes];
}

// ---- Shapes

// A closed cone frustum round the Z axis.
TriangleMesh frustum(const double r0, const double z0, const double r1, const double z1)
{
    constexpr int n{180};
    indexed_triangle_set its;
    for (const auto &[radius, z] : {std::pair{r0, z0}, std::pair{r1, z1}})
        for (int i = 0; i < n; ++i)
            its.vertices.emplace_back(
                float(radius * std::cos(2. * PI * i / n)), float(radius * std::sin(2. * PI * i / n)), float(z));
    its.vertices.emplace_back(0.f, 0.f, float(z0));
    its.vertices.emplace_back(0.f, 0.f, float(z1));
    for (int i = 0; i < n; ++i) {
        const int next{(i + 1) % n};
        its.indices.emplace_back(i, next, n + next);
        its.indices.emplace_back(i, n + next, n + i);
        its.indices.emplace_back(2 * n, next, i);
        its.indices.emplace_back(2 * n + 1, n + i, n + next);
    }
    return TriangleMesh{its};
}

// A test mesh with its middle on the origin and its height brought to `height` mm, to keep the layers few.
SO::AddVolumes test_mesh(const Test::TestMesh which, const double height)
{
    TriangleMesh mesh{Test::mesh(which)};
    const BoundingBoxf3 box{mesh.bounding_box()};
    mesh.translate(float(-box.center().x()), float(-box.center().y()), float(-box.min.z()));
    mesh.scale(Vec3f(1.f, 1.f, float(height / box.size().z())));
    return [mesh](ModelObject &object) { object.add_volume(TriangleMesh{mesh}); };
}

// `eccentricity`: where the hole of the eccentric ring is off centre to.
SO::AddVolumes shape_of(const Shape_ shape, const Vec2f &eccentricity = {0.f, 0.8f})
{
    constexpr double height{1.2}, radius{10.};
    switch (shape) {
    case Cube:
        return [](ModelObject &object) { object.add_volume(make_cube(20., 20., height)); };
    case LShape: return SO::l_shape(height);
    case Cylinder: return SO::cylinder(radius, height);
    case Ring09: return SO::ring(0.9, radius, height);
    case Ring17: return SO::ring(1.7, radius, height);
    case Ring3: return SO::ring(3., radius, height);
    case Ring6: return SO::ring(6., radius, height);
    case Eccentric: // 1.6 mm thick on one side, 3.2 mm on the other
        return [eccentricity](ModelObject &object) {
            object.add_volume(make_cylinder(radius, height));
            TriangleMesh hole{make_cylinder(7.6, height + 2.)};
            hole.translate(eccentricity.x(), eccentricity.y(), -1.f);
            object.add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
        };
    case TwoHoles:
        return [](ModelObject &object) {
            TriangleMesh plate{make_cube(30., 16., height)};
            plate.translate(-15.f, -8.f, 0.f);
            object.add_volume(std::move(plate));
            for (const float x : {-7.f, 7.f}) {
                TriangleMesh hole{make_cylinder(3., height + 2.)};
                hole.translate(x, 0.f, -1.f);
                object.add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
            }
        };
    case ConeHole: // the hole widens upwards: the wall goes from 3 mm to 1 mm
        return [](ModelObject &object) {
            constexpr double top{2.4}, over{0.4};
            object.add_volume(make_cylinder(radius, top));
            object.add_volume(
                frustum(7. - 2. * over / top, -over, 9. + 2. * over / top, top + over),
                ModelVolumeType::NEGATIVE_VOLUME);
        };
    case Overhang: return test_mesh(Test::TestMesh::overhang, 2.);
    case Bridge: return test_mesh(Test::TestMesh::bridge, 2.);
    case Gt2Teeth: return test_mesh(Test::TestMesh::gt2_teeth, height);
    }
    return {};
}

// ---- Slicing

DynamicPrintConfig config_of(const Case &c, const bool off)
{
    // One speed for every perimeter: a move of a route below it was slowed for a bend or for the ramp.
    return RT::config_with({
        {"continuous_route", off ? "off" : route_names[c.route]},
        {"continuous_route_protection", protection_names[c.protection]},
        {"internal_seam_offset", offset_names[c.offset]},
        {"internal_seam_offset_holes", holes_names[c.holes]},
        {"continuous_route_link_length", std::to_string(c.link)},
        {"perimeters", std::to_string(c.perimeters)},
        {"perimeter_generator", generator_names[c.generator]},
        {"seam_position", "rear"},
        {"arc_fitting", "disabled"},
        {"min_layer_height", "0.07"},
        {"use_relative_e_distances", "1"},
        {"layer_gcode", "G92 E0"},
        {"external_perimeter_speed", "60"},
        {"first_internal_perimeter_speed", "60"},
        {"second_internal_perimeter_speed", "60"},
        {"perimeter_speed", "60"},
        {"small_perimeter_speed", "60"},
    });
}
constexpr double AskedFeedrate{3600.}; // mm/min

// The perimeter entities of one layer: loops and open lines.
std::vector<const ExtrusionEntity *> entities_of(const Layer &layer)
{
    std::vector<const ExtrusionEntity *> result;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *island : region->perimeters().entities)
            if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(island)})
                for (const ExtrusionEntity *entity : collection->entities)
                    result.push_back(entity);
    return result;
}

std::vector<Vec2d> points_of(const ExtrusionEntity &entity)
{
    std::vector<Vec2d> points;
    for (const Point &point : entity.as_polyline().points)
        if (points.empty() || (unscaled(point) - points.back()).norm() > 1e-6)
            points.push_back(unscaled(point));
    return points;
}

double width_of(const ExtrusionEntity &entity)
{
    const auto &loop{dynamic_cast<const ExtrusionLoop &>(entity)};
    return loop.paths.front().width();
}

// A polyline with the nearest point and its arc length.
struct Line2
{
    std::vector<Vec2d> points;
    std::vector<double> arc{0.};
    AABBTreeLines::LinesDistancer<Linef> distancer;

    explicit Line2(std::vector<Vec2d> in) : points(std::move(in))
    {
        std::vector<Linef> lines;
        for (std::size_t i = 1; i < points.size(); ++i) {
            lines.emplace_back(points[i - 1], points[i]);
            arc.push_back(arc.back() + (points[i] - points[i - 1]).norm());
        }
        distancer = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
    }
    double length() const { return arc.back(); }

    struct Near
    {
        double distance, arc;
        Vec2d point, direction;
    };
    Vec2d at_arc(const double wanted) const
    {
        const std::size_t i{std::clamp<std::size_t>(
            std::upper_bound(arc.begin(), arc.end(), wanted) - arc.begin(), 1, points.size() - 1)};
        return points[i - 1] + (points[i] - points[i - 1]) * ((wanted - arc[i - 1]) / (arc[i] - arc[i - 1]));
    }
    Near near(const Vec2d &at) const
    {
        const auto [distance, i, point]{distancer.distance_from_lines_extra<false>(at)};
        return {distance, arc[i] + (point - points[i]).norm(), point, (points[i + 1] - points[i]).normalized()};
    }
};

// One extruding move of a wall in the G-code, in the coordinates of the object.
struct Move
{
    std::size_t line;
    Vec2d from, to;
    std::string place; // the two ends in the G-code and the type
    double e;          // mm of filament
};

std::vector<std::vector<Move>> wall_moves_of(
    const std::vector<RT::GcodeLine> &lines, const Vec2d &centre, const std::size_t layers
)
{
    std::vector<std::vector<Move>> result(layers);
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const RT::GcodeLine &line{lines[i]}, &before{lines[i - 1]};
        if (line.layer < 0 || !RT::is_wall(line))
            continue;
        REQUIRE(std::size_t(line.layer) < layers);
        char place[160];
        std::snprintf(place, sizeof(place), "%.3f %.3f %.3f %.3f %s", before.x, before.y, line.x, line.y,
            line.type.c_str());
        result[line.layer].push_back(
            {i, Vec2d{before.x, before.y} - centre, Vec2d{line.x, line.y} - centre, place, line.e});
    }
    return result;
}

double volume_of_moves(
    const std::vector<RT::GcodeLine> &lines, const std::vector<Move> &moves, const DynamicPrintConfig &config
)
{
    double volume{0.};
    for (const Move &move : moves)
        volume += RT::extruded_volume(lines, {move.line, move.line, false}, config);
    return volume;
}

// Moves with no travel, retraction or other extrusion between them.
std::vector<std::vector<Move>> stretches_of(const std::vector<RT::GcodeLine> &lines, const std::vector<Move> &moves)
{
    std::vector<std::vector<Move>> result;
    for (const Move &move : moves) {
        bool joined{!result.empty()};
        if (joined)
            for (std::size_t i = result.back().back().line + 1; i < move.line && joined; ++i)
                joined = lines[i].kind != RT::MoveKind::Travel && lines[i].kind != RT::MoveKind::Retraction &&
                    lines[i].kind != RT::MoveKind::Extrusion;
        if (!joined)
            result.emplace_back();
        result.back().push_back(move);
    }
    return result;
}

double wrapped(const double t, const double lap) // to -lap/2 .. lap/2
{
    return std::remainder(t, lap);
}

// ---- One route of one layer

struct Seen
{
    std::size_t layers{}, routed_layers{}, normal_layers{}, slowed_layers{};
    bool unmet_here{}; // a route of the layer at hand does not meet Strict
};

struct Crossing
{
    std::size_t inner; // between loops inner and inner + 1
    double at;         // wall coordinate of its middle, -lap/2 .. lap/2
    bool lower;
    Vec2d point;
};

// A stretch of the reference external where a link or a joint covers loops `a` and `b`.
struct Cover
{
    double from, length;
    std::size_t a, b;
    bool joint, lower;
};

bool covers(const Cover &cover, const double at, const double lap)
{
    double way{std::fmod(at - cover.from, lap)};
    way += way < 0. ? lap : 0.;
    return cover.length > 0. ? way < cover.length : std::min(way, lap - way) < 1e-6;
}

// The most loops joined at one place, and the most pairs joined at one place on one level.
std::pair<std::size_t, std::size_t> most_joined(const std::vector<Cover> &all, const double lap, const bool halves)
{
    std::vector<double> edges, places;
    for (const Cover &cover : all) {
        edges.push_back(std::fmod(cover.from + 2. * lap, lap));
        edges.push_back(std::fmod(cover.from + cover.length + 2. * lap, lap));
        if (cover.length == 0.)
            places.push_back(edges.back());
    }
    std::sort(edges.begin(), edges.end());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const double next{i + 1 < edges.size() ? edges[i + 1] : edges.front() + lap};
        if (next - edges[i] > 1e-6)
            places.push_back((edges[i] + next) / 2.);
    }
    std::size_t loops{0}, pairs{0};
    for (const double at : places) {
        std::set<std::size_t> here;
        for (const Cover &cover : all)
            if (covers(cover, at, lap))
                here.insert({cover.a, cover.b});
        loops = std::max(loops, here.size());
        for (const bool lower : {false, true}) {
            if (lower && !halves)
                continue;
            std::set<std::size_t> joined;
            for (const Cover &cover : all)
                if (cover.a != cover.b && (cover.joint || !halves || cover.lower == lower) && covers(cover, at, lap))
                    joined.insert(std::min(cover.a, cover.b));
            pairs = std::max(pairs, joined.size());
        }
    }
    return {loops, pairs};
}

// The way each loop of a wall is to run: that of the lines beside it, from the reference external, the last one,
// outwards. Between the lines of a contour and of a hole there are crescents, whose winding says nothing of it: the
// side beside the hole's line runs with that line, against its own winding.
std::vector<Line2> running_loops(const std::vector<Line2> &loops)
{
    std::vector<Line2> result;
    for (const Line2 &loop : loops)
        result.emplace_back(loop.points);
    std::vector<std::size_t> done{loops.size() - 1};
    std::vector<std::size_t> open(loops.size() - 1);
    std::iota(open.begin(), open.end(), std::size_t{0});
    while (!open.empty()) {
        // Of the loops left, the one of which the most lies beside those done.
        std::size_t next{0};
        double longest{-1.}, agreement{0.};
        for (std::size_t o = 0; o < open.size(); ++o) {
            const std::vector<Vec2d> &points{result[open[o]].points};
            double length{0.}, sum{0.};
            for (std::size_t i = 1; i < points.size(); ++i) {
                const Vec2d side{points[i] - points[i - 1]};
                const Vec2d middle{(points[i] + points[i - 1]) / 2.};
                double distance{0.6};
                Vec2d direction{Vec2d::Zero()};
                for (const std::size_t beside : done)
                    if (const Line2::Near near{result[beside].near(middle)}; near.distance < distance) {
                        distance = near.distance;
                        direction = near.direction;
                    }
                if (distance < 0.6) {
                    length += side.norm();
                    sum += side.dot(direction);
                }
            }
            if (length > longest) {
                next = o;
                longest = length;
                agreement = sum;
            }
        }
        if (agreement < 0.) {
            std::vector<Vec2d> turned{result[open[next]].points};
            std::reverse(turned.begin(), turned.end());
            result[open[next]] = Line2{std::move(turned)};
        }
        done.push_back(open[next]);
        open.erase(open.begin() + next);
    }
    return result;
}

// Checks one stretch of G-code against the route it prints. Returns true if all its joints line up.
bool check_route(
    const Case &c,
    const Route &route,
    const std::vector<RT::GcodeLine> &lines,
    const std::vector<Move> &stretch,
    const std::vector<Move> &off_moves, // of this layer
    const double top,
    const double layer_height,
    const DynamicPrintConfig &config,
    const PrintObjectConfig &object_config,
    Seen &seen
)
{
    const std::size_t count{route.members.size()};
    const bool thin{route.members.front()->paths.front().role().is_external_perimeter()};
    INFO("route of " << count << " loops, thin " << thin);

    // One extrusion, slowed only on its links and its ramp.
    const RT::Breaks breaks{RT::breaks_in(lines, {stretch.front().line, stretch.back().line, false})};
    CHECK(breaks.travels == 0);
    CHECK(breaks.retractions == 0);
    CHECK(breaks.waits == 0);
    std::vector<std::pair<Vec2d, double>> speeds;
    for (const Move &move : stretch)
        speeds.emplace_back(move.to, lines[move.line].f);
    CHECK(RT::slowed_off_limits(speeds, route) == 0);

    // Within the height of its layer.
    const bool halves{c.route == HalfHeight || c.route == HalfHeightHalfLoops};
    const double lowest_allowed{halves ? top - layer_height / 2. : top};
    double lowest{1e9}, highest{-1e9};
    for (const Move &move : stretch)
        for (const double z : {lines[move.line - 1].z, lines[move.line].z}) {
            lowest = std::min(lowest, z);
            highest = std::max(highest, z);
        }
    CHECK(lowest >= lowest_allowed - 1e-3);
    CHECK(highest <= top + 1e-3);
    CHECK(highest >= top - 1e-3);

    CHECK(volume_of_moves(lines, stretch, config) > 0.);
    CHECK(std::abs(volume_of_moves(lines, stretch, config) - RT::volume_of(route)) <= 0.005 * RT::volume_of(route));

    // Every loop of the wall, all going round counter-clockwise.
    std::vector<Line2> loops;
    for (const ExtrusionLoop *member : route.members) {
        std::vector<Vec2d> points{points_of(*member)};
        if (member->is_clockwise())
            std::reverse(points.begin(), points.end());
        loops.emplace_back(std::move(points));
    }
    const auto nearest_loop = [&loops](const Vec2d &at) {
        std::size_t result{0};
        double distance{1e9};
        for (std::size_t i = 0; i < loops.size(); ++i)
            if (const double d{loops[i].near(at).distance}; d < distance) {
                distance = d;
                result = i;
            }
        return result;
    };

    // Always advancing: no move goes against the line beside it.
    const std::vector<Line2> running{running_loops(loops)};
    double with{1.}, against{-1.};
    Vec2d with_at{Vec2d::Zero()}, against_at{Vec2d::Zero()};
    double forwards{0.}, backwards{0.};
    for (const Move &move : stretch) {
        const Vec2d along{move.to - move.from};
        if (along.norm() < 0.05)
            continue;
        const Vec2d middle{(move.from + move.to) / 2.};
        double cosine{along.normalized().dot(running[nearest_loop(middle)].near(middle).direction)};
        // A thin sliver loop (STEP-46 joins them) has its two sides closer than a bead: the nearest one says
        // nothing. A move which goes with some line this close goes forwards.
        for (const Line2 &loop : running)
            for (std::size_t i = 1; i < loop.points.size() && cosine < 0.; ++i) {
                const Vec2d side{loop.points[i] - loop.points[i - 1]};
                const double u{std::clamp((middle - loop.points[i - 1]).dot(side) / side.squaredNorm(), 0., 1.)};
                const double with_it{along.normalized().dot(side.normalized())};
                if (with_it > 0.9 && (loop.points[i - 1] + u * side - middle).norm() < 0.6)
                    cosine = with_it;
            }
        (cosine > 0. ? forwards : backwards) += along.norm();
        if (cosine < with) {
            with = cosine;
            with_at = middle;
        }
        if (cosine > against) {
            against = cosine;
            against_at = middle;
        }
    }
    const double sense{forwards > backwards ? 1. : -1.};
    {
        const double worst{sense > 0 ? with : -against};
        const Vec2d at{sense > 0 ? with_at : against_at};
        INFO("worst cosine to the loop " << worst << " at " << at.x() << " " << at.y());
        CHECK(worst > -0.5);
    }

    // The path in points at most 0.05 mm apart, in print order.
    std::vector<std::pair<Vec2d, double>> path; // point, z
    for (const Move &move : stretch) {
        const int steps{std::max(1, int(std::ceil((move.to - move.from).norm() / 0.05)))};
        for (int step = 0; step < steps; ++step)
            path.emplace_back(move.from + (move.to - move.from) * (double(step) / steps), lines[move.line].z);
    }
    path.emplace_back(stretch.back().to, lines[stretch.back().line].z);

    // The wall coordinate: 0 where the wall printed with Off starts its reference external.
    const Line2 &reference{loops.back()};
    const double lap{reference.length()};
    bool seam_found{false};
    double seam{0.};
    for (const Move &move : off_moves)
        if (const Vec2d middle{(move.from + move.to) / 2.}; reference.near(middle).distance < 0.02) {
            seam = reference.near(move.from).arc;
            seam_found = true;
            break;
        }
    REQUIRE(seam_found);
    const auto coordinate = [&](const Vec2d &point, const std::size_t loop) {
        Vec2d at{point};
        for (std::size_t i = loop + 1; i + 1 < loops.size(); ++i)
            at = loops[i].near(at).point;
        return wrapped(sense * (reference.near(at).arc - seam), lap);
    };

    // Where the path passes from one loop to another: half way, between the last time it runs on the one
    // and the first time it runs on the other. The narrowed beads at the two ends of a route may lie half way
    // between two loops without running on the other one.
    std::vector<Crossing> crossings;
    const auto loop_under = [&](const Vec2d &point) -> std::size_t {
        const std::size_t result{nearest_loop(point)};
        return loops[result].near(point).distance < 0.05 ? result : count;
    };
    std::size_t on{count}, first_loop{count}, left{0};
    for (std::size_t i = 0; i < path.size(); ++i) {
        const std::size_t now{loop_under(path[i].first)};
        if (now == count)
            continue;
        if (on != count && now != on) {
            std::size_t half{left};
            while (half < i && loops[on].near(path[half].first).distance < loops[now].near(path[half].first).distance)
                ++half;
            const auto &[point, z]{path[half]};
            INFO("from loop " << on << " to loop " << now << " at " << point.x() << " " << point.y());
            CHECK((now == on + 1 || on == now + 1));
            const std::size_t inner{std::min(on, now)};
            crossings.push_back({inner, coordinate(point, inner), z < top - 0.01, point});
        }
        first_loop = first_loop == count ? now : first_loop;
        on = now;
        left = i;
    }
    REQUIRE(on < count);

    // How far, along loop `loop`, a point is from the place `at` of the wall coordinate, which is carried
    // inwards loop by loop with the nearest point: at a corner a whole stretch of the external is one place
    // of an inner loop.
    const auto off_place = [&](const Vec2d &point, const double at, const std::size_t loop) {
        double arc{std::fmod(seam + sense * at, lap)};
        arc += arc < 0. ? lap : 0.;
        Vec2d expected{reference.at_arc(arc)};
        for (std::size_t i = loops.size() - 1; i-- > loop;)
            expected = loops[i].near(expected).point;
        return std::abs(wrapped(loops[loop].near(point).arc - loops[loop].near(expected).arc, loops[loop].length()));
    };

    // Where each may be.
    const Seams::Offset::Settings settings{Seams::Offset::Settings::from_config(object_config)};
    const double offset{settings.length_on(lap)};
    const double link{double(c.link)};
    const double overlap{link * DefaultOverlapPercent / 100.};
    const auto on_reference = [&](const double distance, const std::size_t a, const std::size_t b) {
        return on_external(distance, lap, loops[a].length(), loops[b].length());
    };
    const std::size_t external{count - 1};
    const double hole_place{c.holes == Same ? 0. : c.holes == Opposite ? lap / 2. : count % 2 == 1 ? offset : 0.};
    const bool one{c.route == OneCrossing && count > (thin ? 3u : 2u)};
    const auto allowed = [&](const std::size_t inner) -> std::vector<double> {
        const bool hole_joint{thin && inner == 0};
        // Half height (STEP-37): one link onto the hole's external, where the links of the upper half are,
        // whatever the holes setting.
        if (hole_joint && c.route == HalfHeight)
            return {DefaultRampLength + on_reference(link, external, external - 1) / 2.};
        if (inner + 1 == external || hole_joint) {
            const double centre{hole_joint ? hole_place : 0.};
            const std::size_t a{hole_joint ? 0 : external}, b{hole_joint ? 1 : external - 1};
            if (halves && !hole_joint) {
                const double onto{on_reference(link, a, b)};
                return {centre - onto / 2., centre + DefaultRampLength + onto / 2.};
            }
            // In Half height + half loops the two links of the hole's joint cross, without an overlap.
            const double shift{halves && hole_joint ? 0. : on_reference(overlap, a, b)};
            return {centre - shift / 2., centre + shift / 2.};
        }
        if (c.route == HalfLoops || (c.route == OneCrossing && !one))
            return {0., offset};
        if (c.route == OneCrossing)
            return {offset};
        // Half height: whole laps, so the links of the lower half are just before the seam and those of the upper
        // half just after the ramp.
        if (c.route == HalfHeight) {
            const double onto{on_reference(link, external, external - 1)};
            return {-onto / 2., DefaultRampLength + onto / 2.};
        }
        // Half height + half loops (LIMITS 14): the first crossing at the offset, the next ones one link length apart.
        double at{offset};
        for (std::size_t i = external - 2; i > inner; --i)
            at += (on_reference(link, i, i + 1) + on_reference(link, i - 1, i)) / 2. + CrossingGap;
        return {at};
    };

    std::vector<std::size_t> per_pair(count - 1, 0);
    std::vector<Cover> all;
    std::map<std::size_t, std::vector<double>> joints; // of each external pair, in print order
    for (const Crossing &crossing : crossings) {
        ++per_pair[crossing.inner];
        double error{1e9}, place{0.};
        for (const double expected : allowed(crossing.inner)) {
            const double e{std::min(off_place(crossing.point, expected, crossing.inner),
                off_place(crossing.point, expected, crossing.inner + 1))};
            if (e < error) {
                error = e;
                place = expected;
            }
        }
        {
            INFO("link between loops " << crossing.inner << " and " << crossing.inner + 1 << " at " << crossing.at
                 << " mm of " << lap << ", offset " << offset << ", " << error << " mm from its place " << place);
            // STEP-46: a step which was moved is where it fits.
            if (route.moved.inner == 0. && route.moved.seam == 0. && route.moved.hole == 0.)
                CHECK(error <= 0.5);
        }
        const bool joint{crossing.inner + 1 == external || (thin && crossing.inner == 0)};
        if (joint)
            joints[crossing.inner].push_back(place);
        else {
            const double span{on_reference(link, crossing.inner, crossing.inner + 1)};
            all.push_back({place - span / 2., span, crossing.inner, crossing.inner + 1, false, crossing.lower});
        }
    }

    // Every loop is taken: the joints twice, the other pairs as often as the route asks.
    for (std::size_t inner = 0; inner + 1 < count; ++inner) {
        const bool joint{inner + 1 == external || (thin && inner == 0)};
        const bool hole_once{thin && inner == 0 && c.route == HalfHeight};
        const std::size_t expected{
            hole_once ? 1u : joint ? 2u : c.route == HalfHeightHalfLoops ? 4u : one ? 1u : 2u};
        INFO("links between loops " << inner << " and " << inner + 1);
        CHECK(per_pair[inner] == expected);
    }

    // Protection, on the places of the links.
    for (const auto &[inner, at] : joints) {
        // Half height goes onto the hole's external once: that link counts on every level.
        if (at.size() == 1 && thin && inner == 0 && c.route == HalfHeight) {
            const double span{on_reference(link, 0, 1)};
            all.push_back({at[0] - span / 2., span, 0, 1, true, false});
        }
        if (at.size() != 2)
            continue;
        const std::size_t a{inner}, b{inner + 1};
        const bool hole_joint{thin && inner == 0};
        const double span{on_reference(link, a, b)};
        double between{std::fmod(at[1] - at[0], lap)};
        between += between < 0. ? lap : 0.;
        all.push_back({at[0] - span / 2., between + span, hole_joint ? 0 : external - 1,
            hole_joint ? 1 : external, true, false});
    }
    const std::size_t last_loop{on};
    for (const auto &[end, loop] : {std::pair{path.front().first, first_loop}, std::pair{path.back().first, last_loop}})
        all.push_back({coordinate(end, loop), 0., loop, loop, false, halves && loop < external});
    const auto [most_loops, most_pairs]{most_joined(all, lap, halves)};
    // A route which does not meet Strict is kept and warned about (STEP-38).
    seen.unmet_here = seen.unmet_here || (c.protection == Strict && most_loops >= count);
    return most_pairs + 1 >= count;
}

// ---- The warning

struct Warned
{
    std::vector<std::pair<std::size_t, double>> normal; // one per reason: layers, first height
    std::vector<std::string> reasons;
    std::size_t lined_up{0}, slowed{0}, strict_unmet{0};
};

Warned warned_of(const Print &print)
{
    Warned result;
    const std::regex counted{"on (\\d+) layer\\(s\\)(?:, first at height ([0-9.]+) mm)?"};
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings) {
        if (!warning.current || warning.message.find("Continuous route") == std::string::npos)
            continue;
        std::istringstream stream{warning.message};
        for (std::string line; std::getline(stream, line);) {
            std::smatch match;
            // What stands too close leaves the route where it is.
            if (!std::regex_search(line, match, counted) ||
                line.find("too close for the lowered nozzle") != std::string::npos)
                continue;
            const std::size_t layers{std::stoul(match[1])};
            if (match[2].matched) {
                result.normal.emplace_back(layers, std::stod(match[2]));
                result.reasons.push_back(line.substr(0, line.find('.', size_t(match.position()))));
            } else if (line.find("'Strict' joint protection is not met") != std::string::npos) {
                result.strict_unmet += layers;
            } else if (line.find("line up") != std::string::npos) {
                result.lined_up += layers;
            } else if (line.find("route is slowed at its links") != std::string::npos) {
                result.slowed += layers;
            }
        }
    }
    return result;
}

// ---- One case

Seen check_case(const Case &c, const Vec2f &eccentricity = {0.f, 0.8f})
{
    Seen seen;
    const DynamicPrintConfig config{config_of(c, false)};
    const std::vector<SO::Object> objects{SO::Object{shape_of(c.shape, eccentricity)}};
    const auto sliced{SO::apply_print(config, objects)};
    const auto plain{SO::apply_print(config_of(c, true), objects)};
    const std::string gcode{Test::gcode(sliced->print)};
    const std::string off_gcode{Test::gcode(plain->print)};
    const std::vector<RT::GcodeLine> lines{RT::parse(gcode)}, off_lines{RT::parse(off_gcode)};

    const Print &print{sliced->print};
    const PrintObject &object{*print.objects().front()};
    const std::size_t layers{object.layers().size()};
    REQUIRE(layers >= 5);
    seen.layers = layers;
    const Vec2d centre{unscaled(object.instances().front().shift)};
    const std::vector<std::vector<Move>> moves{wall_moves_of(lines, centre, layers)};
    const std::vector<std::vector<Move>> off_moves{wall_moves_of(off_lines, centre, layers)};
    const RT::Planned planned{print};

    // With no offset only walls on which nothing would be put at it are routed. Half height needs none.
    const bool no_offset{c.offset == None && c.route != HalfHeight};

    std::vector<std::size_t> normal; // layers with a wall of two loops or more printed normally
    std::size_t lined_up{0}, strict_unmet{0};
    for (std::size_t layer = 0; layer < layers; ++layer) {
        INFO("layer " << layer << " at " << object.layers()[layer]->print_z);
        const std::vector<const ExtrusionEntity *> entities{entities_of(*object.layers()[layer])};
        std::vector<Line2> shapes;
        std::set<const Route *> routes;
        for (const ExtrusionEntity *entity : entities) {
            shapes.emplace_back(points_of(*entity));
            if (const Route *route{planned.planner.find(entity)})
                routes.insert(route);
        }
        if (layer == 0)
            CHECK(routes.empty());
        if (no_offset)
            for (const Route *route : routes) {
                // At most two loops, or a thin wall with one internal whose hole's joint is not at the offset.
                const bool thin{route->members.front()->paths.front().role().is_external_perimeter()};
                CHECK(route->members.size() <= (thin ? 3u : 2u));
                CHECK_FALSE((thin && route->members.size() == 3 && c.holes == Alternate));
            }

        // Every loop outside a route is printed move for move as with Off, or (Half height, STEP-41) each of its
        // moves twice with half the plastic.
        std::multimap<std::string, double> outside; // place -> mm of filament
        for (const Move &move : off_moves[layer]) {
            const Vec2d middle{(move.from + move.to) / 2.};
            std::size_t owner{0};
            double distance{1e9};
            for (std::size_t i = 0; i < shapes.size(); ++i)
                if (const double d{shapes[i].near(middle).distance}; d < distance) {
                    distance = d;
                    owner = i;
                }
            REQUIRE(distance < 0.05);
            if (planned.planner.find(entities[owner]) == nullptr) {
                if (planned.planner.in_halves(entities[owner])) {
                    outside.emplace(move.place, move.e / 2.);
                    outside.emplace(move.place, move.e / 2.);
                } else {
                    outside.emplace(move.place, move.e);
                }
            }
        }
        std::vector<Move> others;
        for (const Move &move : moves[layer]) {
            auto [found, end]{outside.equal_range(move.place)};
            // Half of a move, rounded on its own, may differ in the last digit.
            while (found != end && std::abs(found->second - move.e) > 2e-5)
                ++found;
            if (found != end)
                outside.erase(found);
            else
                others.push_back(move);
        }
        {
            INFO("first missing move: " << (outside.empty() ? std::string{} : outside.begin()->first));
            CHECK(outside.empty());
        }

        // What is left is one stretch per route.
        const std::vector<std::vector<Move>> stretches{stretches_of(lines, others)};
        CHECK(stretches.size() == routes.size());
        double planned_volume{0.};
        for (const Route *route : routes)
            planned_volume += RT::volume_of(*route);
        CHECK(std::abs(volume_of_moves(lines, others, config) - planned_volume) <= 0.005 * planned_volume);

        bool slowed{false}, lined{false};
        seen.unmet_here = false;
        std::set<const Route *> printed;
        for (const std::vector<Move> &stretch : stretches) {
            // By all its moves: two walls which both have a route can be closer than their loops.
            const Route *nearest{nullptr};
            double distance{1e9};
            for (const Route *route : routes) {
                double sum{0.};
                for (const Move &move : stretch) {
                    double closest{1e9};
                    for (std::size_t i = 0; i < entities.size(); ++i)
                        if (planned.planner.find(entities[i]) == route)
                            closest = std::min(closest, shapes[i].near((move.from + move.to) / 2.).distance);
                    sum += closest;
                }
                if (sum < distance) {
                    distance = sum;
                    nearest = route;
                }
            }
            REQUIRE(nearest != nullptr);
            CHECK(printed.insert(nearest).second);
            lined = check_route(c, *nearest, lines, stretch, off_moves[layer], object.layers()[layer]->print_z,
                        object.layers()[layer]->height, config, object.config(), seen) ||
                lined;
            for (const Move &move : stretch) {
                slowed = slowed || lines[move.line].f < AskedFeedrate - 0.5;
                REQUIRE(lines[move.line].f <= AskedFeedrate + 0.5);
            }
        }
        seen.routed_layers += !routes.empty();
        seen.slowed_layers += slowed;
        lined_up += lined && c.protection == Keep;
        strict_unmet += seen.unmet_here;

        // A loop printed normally with another loop beside it is a wall that has to be warned about.
        bool wall_left{false};
        for (std::size_t i = 0; i < entities.size() && layer > 0; ++i) {
            if (planned.planner.find(entities[i]) != nullptr || dynamic_cast<const ExtrusionLoop *>(entities[i]) == nullptr)
                continue;
            for (std::size_t k = 0; k < entities.size() && !wall_left; ++k)
                if (k != i && dynamic_cast<const ExtrusionLoop *>(entities[k]) != nullptr)
                    for (double arc{0.}; arc < shapes[i].length() && !wall_left; arc += 0.25) {
                        // STEP-04: neighbours are at most this far apart, in widths.
                        const double width{(width_of(*entities[i]) + width_of(*entities[k])) / 2.};
                        wall_left = shapes[k].near(shapes[i].at_arc(arc)).distance <= NeighbourMaxDistance * width;
                    }
        }
        // STEP-41: in Half height every inner line in no path is printed on its own, and warned about.
        for (std::size_t i = 0; i < entities.size() && layer > 0 && c.route == HalfHeight; ++i)
            wall_left = wall_left || (planned.planner.find(entities[i]) == nullptr &&
                !entities[i]->role().is_external());
        // Two loops with gap fill between them are one wall as well, though they are further apart than that.
        for (const LayerRegion *region : object.layers()[layer]->regions()) {
            const ExtrusionEntityCollection fills{region->fills().flatten()};
            for (const ExtrusionEntity *fill : fills.entities) {
                if (wall_left || layer == 0 || fill->role() != ExtrusionRole::GapFill)
                    continue;
                const Line2 gap{points_of(*fill)};
                for (double arc{0.}; arc < gap.length() && !wall_left; arc += 0.25) {
                    std::size_t beside{0};
                    for (std::size_t i = 0; i < entities.size(); ++i)
                        beside += planned.planner.find(entities[i]) == nullptr &&
                            dynamic_cast<const ExtrusionLoop *>(entities[i]) != nullptr &&
                            shapes[i].near(gap.at_arc(arc)).distance <= NeighbourMaxDistance * width_of(*entities[i]);
                    wall_left = beside >= 2;
                }
            }
        }
        if (wall_left)
            normal.push_back(layer);
    }
    seen.normal_layers = normal.size();

    // The counts of the warning.
    const Warned warned{warned_of(print)};
    std::size_t largest{0}, sum{0};
    double first{1e9};
    std::string text;
    for (std::size_t i = 0; i < warned.normal.size(); ++i) {
        largest = std::max(largest, warned.normal[i].first);
        sum += warned.normal[i].first;
        first = std::min(first, warned.normal[i].second);
        text += "\n  " + warned.reasons[i];
    }
    INFO("warned reasons:" << text);
    INFO("layers with a wall printed normally: " << normal.size());
    CHECK(largest <= normal.size());
    CHECK(normal.size() <= sum);
    if (!normal.empty() && !warned.normal.empty())
        CHECK(std::abs(first - object.layers()[normal.front()]->print_z) < 1e-3);
    CHECK(warned.slowed == seen.slowed_layers);
    CHECK(warned.lined_up == lined_up);
    CHECK(warned.strict_unmet == strict_unmet);
    return seen;
}

} // namespace

TEST_CASE("Routes matrix: the list covers every pair of values", "[Routes][Matrix]")
{
    constexpr std::array<int, 8> sizes{13, 2, 4, 2, 4, 3, 4, 3};
    constexpr std::size_t offset{4};
    const auto values = [](const Case &c) {
        return std::array<int, 8>{c.shape, c.generator, c.route, c.protection, c.offset,
            c.link == 3 ? 0 : c.link == 5 ? 1 : 2, c.perimeters - 2, c.holes};
    };
    for (std::size_t i = 0; i < sizes.size(); ++i)
        for (std::size_t k = i + 1; k < sizes.size(); ++k) {
            std::set<std::pair<int, int>> covered;
            for (const Case &c : cases)
                if (c.offset != None || i == offset || k == offset)
                    covered.emplace(values(c)[i], values(c)[k]);
            INFO("dimensions " << i << " and " << k);
            CHECK(covered.size() == std::size_t(sizes[i] * sizes[k]));
        }
}

TEST_CASE("Routes matrix: shapes and settings, read from the G-code", "[Routes][Matrix]")
{
    std::size_t routed_cases{0};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const Case &c{cases[i]};
        INFO("case " << i << ": " << name_of(c));
        Seen seen;
        CHECK_NOTHROW(seen = check_case(c));
        routed_cases += seen.routed_layers > 0;
        if (i >= first_thin_case) {
            CHECK(seen.routed_layers == seen.layers - 1);
            CHECK(seen.normal_layers == 0);
        }
    }
    // Little is routed in a case with offset 0; the list must not have become one where nothing is.
    CHECK(routed_cases >= 25);
}

// Between the lines of the contour and those of the hole an eccentric ring has crescents. Such a loop runs the way
// of the lines beside it, which is not the way of its own winding.
TEST_CASE("Routes matrix: a crescent runs the way of the lines beside it", "[Routes][Matrix]")
{
    const Case &c{cases[80]};
    REQUIRE(c.shape == Eccentric);
    for (const double turn : {30., 60., 150.}) {
        INFO("hole off centre towards " << turn << " degrees");
        const Vec2f towards{float(std::cos(turn * PI / 180.)), float(std::sin(turn * PI / 180.))};
        const Seen seen{check_case(c, 0.8f * towards)};
        CHECK(seen.routed_layers > 0);
    }
}

// The wall of a round hole is the same all the way round, so where its seam is cannot decide whether it
// takes a route. The matrix shows it: a plate with two equal holes, Arachne, Half height and 3 mm links has
// one of them printed normally on some of its layers, which are all alike.
TEST_CASE("Routes matrix: a round hole takes Half height wherever its seam is", "[Routes][Matrix]")
{
    // Three perimeters round a hole of 6 mm, as sliced: 33 points a loop. The external is the smallest.
    std::vector<LoopLine> loops;
    std::vector<double> lengths;
    for (const double radius : {4.03, 3.625, 3.22}) {
        std::vector<Vec2d> points;
        for (int i = 0; i <= 32; ++i)
            points.emplace_back(radius * std::cos(2. * PI * (i % 32) / 32.), radius * std::sin(2. * PI * (i % 32) / 32.));
        const std::vector<ExtrusionAttributes> attributes(
            points.size() - 1, ExtrusionAttributes{ExtrusionRole::Perimeter, ExtrusionFlow{0.08, 0.45f, 0.2f}});
        loops.push_back(make_loop_line(points, attributes));
        lengths.push_back(loops.back().arc.back());
    }
    const Shape shape{3., 2.25, DefaultRampLength, 0., DefaultSigmoidSteepness};
    const PlanResult planned{half_height(Request{lengths, lengths.back() / 2., shape})};
    REQUIRE(planned.plan);
    std::size_t refused{0}, total{0};
    for (double seam{0.}; seam < lengths.back(); seam += 0.05, ++total)
        refused += !build(loops, *planned.plan, shape, seam);
    INFO("seam positions refused: " << refused << " of " << total);
    CHECK(refused == 0);
}

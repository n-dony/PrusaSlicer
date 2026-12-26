// Continuous routes: which loops form a wall, and where the seam of an external is painted.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <boost/variant.hpp>

#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/SeamOffsetPlan.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

constexpr double LayerHeight{0.2};
constexpr float Width{0.45f};

using MmPoints = std::vector<Vec2d>;

// ---- Synthetic loops ----

ExtrusionPath make_path(const MmPoints &points, const ExtrusionRole role, const float width = Width,
                        const float height = float(LayerHeight))
{
    Polyline polyline;
    for (const Vec2d &point : points)
        polyline.points.emplace_back(Point::new_scale(point.x(), point.y()));
    return ExtrusionPath{std::move(polyline), ExtrusionAttributes{role, ExtrusionFlow{0.08, width, height}}};
}

// A loop through `points`; the closing point is added.
ExtrusionLoop make_loop(MmPoints points, const ExtrusionRole role, const float width = Width,
                        const float height = float(LayerHeight))
{
    points.push_back(points.front());
    return ExtrusionLoop{make_path(points, role, width, height)};
}

MmPoints circle(const double radius, const bool clockwise = false, const Vec2d &center = Vec2d::Zero(),
                const int segments = 180)
{
    MmPoints points;
    for (int i = 0; i < segments; ++i) {
        const double angle{(clockwise ? -2. : 2.) * PI * i / segments};
        points.emplace_back(center + radius * Vec2d{std::cos(angle), std::sin(angle)});
    }
    return points;
}

MmPoints square(const double half)
{
    return {{-half, -half}, {half, -half}, {half, half}, {-half, half}};
}

const ExtrusionLoop *loop_at(const ExtrusionEntityCollection &collection, const std::size_t index)
{
    return dynamic_cast<const ExtrusionLoop *>(collection.entities.at(index));
}

using Loops = std::vector<const ExtrusionLoop *>;

std::size_t count_issue(const WallSearch &search, const WallIssue issue)
{
    return std::count_if(search.refused.begin(), search.refused.end(),
                         [issue](const auto &refused) { return refused.second == issue; });
}

// ---- Processed prints ----

// A prism of `height` mm over `shape`, standing on z = base.
indexed_triangle_set prism(const ExPolygon &shape, const double height, const double base = 0.)
{
    indexed_triangle_set its;
    const auto add_triangles = [&its](const std::vector<Vec3d> &vertices) {
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    };
    add_triangles(triangulate_expolygon_3d(shape, base + height, NORMALS_UP));
    add_triangles(triangulate_expolygon_3d(shape, base, NORMALS_DOWN));
    its_merge(its, wall_strip(shape.contour, base, base + height));
    for (const Polygon &hole : shape.holes)
        its_merge(its, wall_strip(hole, base, base + height));
    its_merge_vertices(its);
    return its;
}

Polygon polygon(const MmPoints &points)
{
    Polygon result;
    for (const Vec2d &point : points)
        result.points.emplace_back(Point::new_scale(point.x(), point.y()));
    return result;
}

TriangleMesh ring(const double outer_radius, const double inner_radius, const Vec2d &inner_center = Vec2d::Zero())
{
    ExPolygon shape;
    shape.contour = polygon(circle(outer_radius, false, Vec2d::Zero(), 360));
    shape.holes = {polygon(circle(inner_radius, true, inner_center, 360))};
    return TriangleMesh{prism(shape, 1.)};
}

using Items = std::vector<std::pair<std::string, std::string>>;

DynamicPrintConfig config_of(const std::string &generator, const int perimeters, const std::string &layer_height,
                             const Items &items = {})
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config_with({
        {"perimeter_generator", generator},
        {"perimeters", std::to_string(perimeters)},
        {"layer_height", layer_height},
        {"first_layer_height", layer_height},
        {"nozzle_diameter", "0.4"},
        {"perimeter_extrusion_width", "0.45"},
        {"external_perimeter_extrusion_width", "0.45"},
        {"first_layer_extrusion_width", "0.45"},
        {"top_one_perimeter_type", "none"},
        {"fill_density", "0"},
        {"skirts", "0"},
        {"overhangs", "1"},
    })};
    for (const auto &[key, value] : items)
        config.set_deserialize_strict(key, value);
    return config;
}

std::unique_ptr<Print> processed(const TriangleMesh &mesh, const std::string &generator, const int perimeters,
                                 const std::string &layer_height = "0.2", const Items &items = {})
{
    auto print{std::make_unique<Print>()};
    Test::init_and_process_print({mesh}, *print, config_of(generator, perimeters, layer_height, items));
    return print;
}

struct Island
{
    const Layer *layer;
    const ExtrusionEntityCollection *collection;
    WallSearch search;
};

std::vector<Island> islands(const Print &print)
{
    std::vector<Island> result;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                    result.push_back({layer, collection, find_walls(*collection, layer->height)});
    return result;
}

Loops loops_of(const ExtrusionEntityCollection &collection)
{
    Loops result;
    for (const ExtrusionEntity *entity : collection.entities)
        if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)})
            result.push_back(loop);
    return result;
}

double half_width_of(const ExtrusionLoop &loop)
{
    return unscaled(double(get_extents(loop.polygon()).size().x())) / 2.;
}

// Independent check of two loops of a wall: everywhere within the limits of STEP-04.
bool follow_all_round(const ExtrusionLoop &from, const ExtrusionLoop &to)
{
    const Polygon target{to.polygon()};
    const double to_width{to.paths.front().width()};
    for (const ExtrusionPath &path : from.paths) {
        const double mean_width{(path.width() + to_width) / 2.};
        for (const Line &line : path.polyline.lines()) {
            const int steps{std::max(1, int(std::ceil(unscaled(line.length()) / 0.3)))};
            for (int i = 0; i <= steps; ++i) {
                const Point point{(line.a.cast<double>() + (line.b - line.a).cast<double>() * (double(i) / steps)).cast<coord_t>()};
                double distance{std::numeric_limits<double>::max()};
                for (const Line &other : target.lines())
                    distance = std::min(distance, unscaled(other.distance_to(point)));
                // The loose limits: corners allow 1.5, and widths are those of the first path.
                if (distance < 0.4 * mean_width || distance > 1.6 * mean_width)
                    return false;
            }
        }
    }
    return true;
}

bool neighbours_all_round(const Wall &wall)
{
    for (std::size_t i = 0; i + 1 < wall.loops.size(); ++i)
        if (!follow_all_round(*wall.loops[i], *wall.loops[i + 1]) ||
            !follow_all_round(*wall.loops[i + 1], *wall.loops[i]))
            return false;
    return true;
}

// ---- Thin walls and painted seams ----

// The seam placer as the export of this print initializes it.
struct Placed
{
    Seams::Placer placer;

    explicit Placed(const Print &print)
    {
        placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
    }
};

const PrintRegion &region_of(const Layer &layer, const ExtrusionEntity *loop)
{
    for (const LayerRegion *layerm : layer.regions())
        for (const ExtrusionEntity *entity : layerm->perimeters().entities)
            if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *member : collection->entities)
                    if (member == loop)
                        return layerm->region();
    FAIL("a loop of no region");
    return layer.regions().front()->region();
}

Vec2d place_of(const boost::variant<Point, Seams::Scarf::Scarf> &seam)
{
    const Point *point{boost::get<Point>(&seam)};
    return unscaled(point != nullptr ? *point : boost::get<Seams::Scarf::Scarf>(seam).end_point);
}

// The chains of the seam offset's wall walk that go from a contour's external to a hole's external,
// each in the order of Wall::loops: the hole's external first.
std::vector<Loops> walk_chains(const PrintObject &object, const std::size_t layer_index, const Seams::Placer &placer)
{
    const Layer &layer{*object.layers()[layer_index]};
    const std::vector<Seams::Offset::Bead> beads{Seams::Offset::collect_beads(
        object, layer_index, object.print()->config().prefer_clockwise_movements.value)};

    std::vector<Loops> chains;
    for (std::size_t i = 0; i < beads.size(); ++i) {
        const Seams::Offset::Bead &bead{beads[i]};
        if (!bead.external || !bead.contour_side || bead.loop == nullptr || !bead.on_this_layer)
            continue;
        const Vec2d seam{place_of(placer.place_seam(
            &layer, &region_of(layer, bead.loop), *bead.loop, bead.flipped, Point::Zero()))};
        const std::vector<std::size_t> walk{
            Seams::Offset::walk_wall(beads, i, seam, layer.print_z - layer.height, layer.print_z)};
        if (walk.size() < 2 || !beads[walk.back()].external || beads[walk.back()].contour_side)
            continue;
        Loops chain;
        for (auto bead_index{walk.rbegin()}; bead_index != walk.rend(); ++bead_index)
            chain.push_back(beads[*bead_index].loop);
        chains.push_back(std::move(chain));
    }
    return chains;
}

struct ThinLayer
{
    WallSearch search;
    std::vector<Loops> chains;
};

// What find_thin_walls() gives on every layer, checked against the walk: each wall is one of its chains
// with every member, and each chain is either a wall or refused with its contour's external.
std::vector<ThinLayer> checked_thin_walls(const Print &print)
{
    const Placed placed{print};
    std::vector<ThinLayer> result;
    const PrintObject &object{*print.objects().front()};
    for (std::size_t i = 0; i < object.layer_count(); ++i) {
        INFO("layer " << i);
        ThinLayer layer{find_thin_walls(object, i, placed.placer), walk_chains(object, i, placed.placer)};
        for (const Wall &wall : layer.search.walls) {
            CHECK(wall.two_externals);
            CHECK(std::count(layer.chains.begin(), layer.chains.end(), wall.loops) == 1);
        }
        CHECK(layer.search.walls.size() + layer.search.refused.size() == layer.chains.size());
        for (const auto &[loop, issue] : layer.search.refused)
            CHECK(std::count_if(layer.chains.begin(), layer.chains.end(), [loop = loop](const Loops &chain) {
                return chain.back() == loop;
            }) == 1);
        // The loops of each refused chain are named, so that no other search takes them.
        REQUIRE(layer.search.refused_chains.size() == layer.search.refused.size());
        for (std::size_t k = 0; k < layer.search.refused.size(); ++k) {
            Loops chain{layer.search.refused_chains[k]};
            CHECK(chain.back() == layer.search.refused[k].first);
            CHECK(std::count_if(layer.chains.begin(), layer.chains.end(), [&chain](Loops of_walk) {
                of_walk.erase(std::remove(of_walk.begin(), of_walk.end(), nullptr), of_walk.end());
                return of_walk == chain;
            }) == 1);
        }
        result.push_back(std::move(layer));
    }
    return result;
}

std::vector<std::size_t> sizes_of(const WallSearch &search)
{
    std::vector<std::size_t> sizes;
    for (const Wall &wall : search.walls)
        sizes.push_back(wall.loops.size());
    return sizes;
}

std::vector<WallIssue> issues_of(const WallSearch &search)
{
    std::vector<WallIssue> issues;
    for (const auto &[loop, issue] : search.refused)
        issues.push_back(issue);
    return issues;
}

// The side facets at this radius, within 5 degrees of 90 degrees.
void paint(ModelVolume &volume, const double radius, const TriangleStateType state)
{
    TriangleSelector selector{volume.mesh()};
    const indexed_triangle_set &its{volume.mesh().its};
    std::size_t painted{0};
    for (std::size_t i{0}; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        // Not the top and the bottom.
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f)
            continue;
        const Vec2d middle{((a + b + c) / 3.f).head<2>().cast<double>()};
        const double angle{std::atan2(middle.y(), middle.x()) * 180. / PI};
        if (std::abs(middle.norm() - radius) > .5 || std::abs(angle - 90.) > 5.)
            continue;
        selector.set_facet(int(i), state);
        ++painted;
    }
    REQUIRE(painted > 0);
    REQUIRE(volume.seam_facets.set(selector));
}

struct Painted
{
    double radius;
    TriangleStateType state;
};

std::unique_ptr<Print> painted_ring(const double inner_radius, const std::vector<Painted> &paints,
                                    const std::string &generator, const Items &items)
{
    Model model;
    ModelObject *object{model.add_object()};
    object->name = "ring.stl";
    ModelVolume *volume{object->add_volume(ring(10., inner_radius))};
    object->add_instance();
    for (const Painted &item : paints)
        paint(*volume, item.radius, item.state);

    auto print{std::make_unique<Print>()};
    Test::init_print(std::vector<TriangleMesh>{}, *print, model, config_of(generator, 3, "0.2", items));
    print->process();
    return print;
}

// The seams of the two externals of every layer of a ring, as painted_seam() and place_seam() give them.
struct ExternalSeams
{
    std::optional<Point> contour_painted, hole_painted;
    Vec2d contour_place, hole_place;
};

std::vector<ExternalSeams> external_seams(const Print &print)
{
    const Placed placed{print};
    std::vector<ExternalSeams> result;
    for (const Layer *layer : print.objects().front()->layers()) {
        ExternalSeams seams;
        std::size_t externals{0};
        for (const LayerRegion *layerm : layer->regions())
            for (const ExtrusionEntity *entity : layerm->perimeters().entities)
                for (const ExtrusionEntity *member : dynamic_cast<const ExtrusionEntityCollection &>(*entity).entities) {
                    const auto *loop{dynamic_cast<const ExtrusionLoop *>(member)};
                    if (loop == nullptr || !loop->role().is_external_perimeter())
                        continue;
                    ++externals;
                    const bool hole{loop->is_clockwise()};
                    const bool flipped{Seams::Offset::prints_reversed(*loop, false)};
                    (hole ? seams.hole_painted : seams.contour_painted) =
                        placed.placer.painted_seam(layer, &layerm->region(), *loop, flipped);
                    (hole ? seams.hole_place : seams.contour_place) = place_of(
                        placed.placer.place_seam(layer, &layerm->region(), *loop, flipped, Point::Zero()));
                }
        REQUIRE(externals == 2);
        result.push_back(seams);
    }
    return result;
}

double degrees_of(const Point &point) { return std::atan2(double(point.y()), double(point.x())) * 180. / PI; }

} // namespace

TEST_CASE("Routes walls: three loops, innermost first, the external last", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(make_loop(circle(9.6), ExtrusionRole::FirstInternalPerimeter));
    island.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));
    island.append(make_loop(circle(9.2), ExtrusionRole::SecondInternalPerimeter));

    const WallSearch search{find_walls(island, LayerHeight)};
    REQUIRE(search.walls.size() == 1);
    CHECK(search.walls[0].loops == Loops{loop_at(island, 2), loop_at(island, 0), loop_at(island, 1)});
    CHECK_FALSE(search.walls[0].two_externals);
    CHECK(search.refused.empty());
}

TEST_CASE("Routes walls: a lone external is refused", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));

    const WallSearch alone{find_walls(island, LayerHeight)};
    CHECK(alone.walls.empty());
    REQUIRE(alone.refused.size() == 1);
    CHECK(alone.refused[0].first == loop_at(island, 0));
    CHECK(alone.refused[0].second == WallIssue::SingleLoop);

    // An internal beside it for only part of the way: not one loop by choice.
    island.append(make_loop(circle(9.3, false, {0.3, 0.}), ExtrusionRole::Perimeter));
    const WallSearch part{find_walls(island, LayerHeight)};
    CHECK(part.walls.empty());
    REQUIRE(part.refused.size() == 1);
    CHECK(part.refused[0].first == loop_at(island, 0));
    CHECK(part.refused[0].second == WallIssue::NotNested);
}

TEST_CASE("Routes walls: the distance limits between neighbours", "[Routes][Walls]")
{
    const auto walls_at = [](const double distance) {
        ExtrusionEntityCollection island;
        island.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));
        island.append(make_loop(circle(10. - distance), ExtrusionRole::Perimeter));
        return find_walls(island, LayerHeight).walls.size();
    };
    CHECK(walls_at(0.20) == 0); // below 0.5 x width
    CHECK(walls_at(0.24) == 1);
    CHECK(walls_at(0.59) == 1); // below 1.35 x width
    CHECK(walls_at(0.63) == 0);
    CHECK(walls_at(0.66) == 0); // the corner limit does not apply to a smooth loop
}

TEST_CASE("Routes walls: the corner limit", "[Routes][Walls]")
{
    // Spacing of 0.45 mm beads in 0.07 mm layers: at a square corner the loops are 0.615 mm apart,
    // 1.37 x width.
    ExtrusionEntityCollection squares;
    squares.append(make_loop(square(10.), ExtrusionRole::ExternalPerimeter));
    squares.append(make_loop(square(10. - 0.435), ExtrusionRole::Perimeter));
    CHECK(find_walls(squares, LayerHeight).walls.size() == 1);

    // Straight sides do not get the corner limit.
    ExtrusionEntityCollection apart;
    apart.append(make_loop(square(10.), ExtrusionRole::ExternalPerimeter));
    apart.append(make_loop(square(10. - 0.63), ExtrusionRole::Perimeter));
    CHECK(find_walls(apart, LayerHeight).walls.empty());

    // A 60 degree corner: 2 spacings apart, the two loops cannot be followed together.
    const auto triangle = [](const double inradius) {
        const double r{2. * inradius};
        return MmPoints{{0., r}, {-r * std::sqrt(3.) / 2., -r / 2.}, {r * std::sqrt(3.) / 2., -r / 2.}};
    };
    ExtrusionEntityCollection sharp;
    sharp.append(make_loop(triangle(8.), ExtrusionRole::ExternalPerimeter));
    sharp.append(make_loop(triangle(8. - 0.41), ExtrusionRole::Perimeter));
    const WallSearch search{find_walls(sharp, LayerHeight)};
    CHECK(search.walls.empty());
    CHECK(count_issue(search, WallIssue::NotNested) == 1);
}

TEST_CASE("Routes walls: the mean width decides, for loops of different widths", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0.6f));
    island.append(make_loop(circle(9.45), ExtrusionRole::Perimeter, 0.3f));
    // 0.55 mm: within 1.35 x 0.45, above 1.35 x 0.3.
    CHECK(find_walls(island, LayerHeight).walls.size() == 1);
}

TEST_CASE("Routes walls: an inner loop that splits in two ends the wall before it", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));
    island.append(make_loop(circle(9.6), ExtrusionRole::FirstInternalPerimeter));
    island.append(make_loop(circle(2., false, {-7.2, 0.}), ExtrusionRole::SecondInternalPerimeter));
    island.append(make_loop(circle(2., false, {7.2, 0.}), ExtrusionRole::SecondInternalPerimeter));

    const WallSearch search{find_walls(island, LayerHeight)};
    REQUIRE(search.walls.size() == 1);
    CHECK(search.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});
    CHECK(search.refused.empty());
}

// As make_loop(), of the given perimeter (0 the external).
ExtrusionLoop indexed_loop(MmPoints points, const ExtrusionRole role, const uint16_t index)
{
    points.push_back(points.front());
    Polyline polyline;
    for (const Vec2d &point : points)
        polyline.points.emplace_back(Point::new_scale(point.x(), point.y()));
    return ExtrusionLoop{ExtrusionPath{std::move(polyline),
        ExtrusionAttributes{role, ExtrusionFlow{0.08, Width, float(LayerHeight)}, index}}};
}

// Part of a circle, from one angle to the other in degrees; a loop through it closes with the chord.
MmPoints arc(const double radius, const double from, const double to)
{
    MmPoints points;
    const int segments{std::max(2, int(std::ceil((to - from) / 2.)))};
    for (int i = 0; i <= segments; ++i) {
        const double angle{(from + (to - from) * i / segments) * PI / 180.};
        points.emplace_back(radius * Vec2d{std::cos(angle), std::sin(angle)});
    }
    return points;
}

// The walls of `island` after the second pass, with the seam of every external at `seam`, printed
// counterclockwise, links of 5 mm and a ramp of 3 mm.
WallSearch walls_at_seam(const ExtrusionEntityCollection &island, const Vec2d &seam, const bool painted = false)
{
    WallSearch search{find_walls(island, LayerHeight)};
    extend_at_seam(search, island, LayerHeight,
        [&](const ExtrusionLoop &) { return SeamStart{seam, false, painted}; }, 5., 3.);
    return search;
}

TEST_CASE("Routes walls at the seam: a split second internal beside the seam is joined", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(indexed_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0));
    island.append(indexed_loop(circle(9.6), ExtrusionRole::FirstInternalPerimeter, 1));
    island.append(indexed_loop(arc(9.2, -60., 60.), ExtrusionRole::SecondInternalPerimeter, 2));
    island.append(indexed_loop(arc(9.2, 120., 240.), ExtrusionRole::SecondInternalPerimeter, 2));

    const WallSearch beside{walls_at_seam(island, {10., 0.})};
    REQUIRE(beside.walls.size() == 1);
    CHECK(beside.walls[0].loops == Loops{loop_at(island, 2), loop_at(island, 1), loop_at(island, 0)});
    CHECK(beside.walls[0].all_round == 2);
    CHECK(beside.walls[0].inner_left_out == false);

    // The other one, where the seam is beside it.
    const WallSearch other{walls_at_seam(island, {-10., 0.})};
    REQUIRE(other.walls.size() == 1);
    CHECK(other.walls[0].loops == Loops{loop_at(island, 3), loop_at(island, 1), loop_at(island, 0)});

    // The seam where there is no second internal: its steps move to where one of the two is (STEP-46).
    const WallSearch neck{walls_at_seam(island, {0., 10.})};
    REQUIRE(neck.walls.size() == 1);
    REQUIRE(neck.walls[0].loops.size() == 3);
    CHECK((neck.walls[0].loops.front() == loop_at(island, 2) || neck.walls[0].loops.front() == loop_at(island, 3)));
    CHECK(neck.walls[0].all_round == 2);
}

TEST_CASE("Routes walls at the seam: a first internal across the base of a fin", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(indexed_loop({{-10., -10.}, {10., -10.}, {10., 10.}, {0.25, 10.}, {0.25, 15.}, {-0.25, 15.},
        {-0.25, 10.}, {-10., 10.}}, ExtrusionRole::ExternalPerimeter, 0));
    island.append(indexed_loop(square(9.6), ExtrusionRole::FirstInternalPerimeter, 1));
    REQUIRE(find_walls(island, LayerHeight).walls.empty());

    const WallSearch away{walls_at_seam(island, {0., -10.})};
    REQUIRE(away.walls.size() == 1);
    CHECK(away.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});
    CHECK(away.walls[0].all_round == 1);
    CHECK(away.refused.empty());
    CHECK(away.refused_chains.empty());

    // With the seam on the fin the seam has to move (STEP-46), which a painted one does not.
    const WallSearch on_fin{walls_at_seam(island, {0., 15.})};
    REQUIRE(on_fin.walls.size() == 1);
    CHECK(on_fin.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});

    const WallSearch painted{walls_at_seam(island, {0., 15.}, true)};
    CHECK(painted.walls.empty());
    CHECK(count_issue(painted, WallIssue::NotNested) == 1);
}

TEST_CASE("Routes walls at the seam: only the next perimeter, beside both links", "[Routes][Walls]")
{
    const Vec2d seam{10., 0.};
    SECTION("a line of the other side of the wall, of the same index, is not taken") {
        ExtrusionEntityCollection island;
        island.append(indexed_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0));
        island.append(indexed_loop(circle(9.6), ExtrusionRole::FirstInternalPerimeter, 1));
        island.append(indexed_loop(arc(9.2, -60., 60.), ExtrusionRole::FirstInternalPerimeter, 1));
        const WallSearch search{walls_at_seam(island, seam)};
        REQUIRE(search.walls.size() == 1);
        CHECK(search.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});
    }
    SECTION("beside the external at the first link and not at the second") {
        ExtrusionEntityCollection island;
        island.append(indexed_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0));
        island.append(indexed_loop(arc(9.6, -45., 7.), ExtrusionRole::FirstInternalPerimeter, 1));
        CHECK(walls_at_seam(island, seam).walls.empty());
    }
    SECTION("beside it at both") {
        ExtrusionEntityCollection island;
        island.append(indexed_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0));
        island.append(indexed_loop(arc(9.6, -45., 60.), ExtrusionRole::FirstInternalPerimeter, 1));
        const WallSearch search{walls_at_seam(island, seam)};
        REQUIRE(search.walls.size() == 1);
        CHECK(search.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});
    }
    SECTION("a line with a bridge is not taken") {
        ExtrusionEntityCollection island;
        island.append(indexed_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0));
        island.append(indexed_loop(arc(9.6, -45., 60.), ExtrusionRole::OverhangPerimeter, 1));
        CHECK(walls_at_seam(island, seam).walls.empty());
    }
    SECTION("a first internal beside two externals goes to the contour") {
        ExtrusionEntityCollection island;
        island.append(indexed_loop(circle(9.2, true), ExtrusionRole::ExternalPerimeter, 0));
        island.append(indexed_loop(circle(10.), ExtrusionRole::ExternalPerimeter, 0));
        island.append(indexed_loop(arc(9.6, -60., 60.), ExtrusionRole::FirstInternalPerimeter, 1));
        const WallSearch search{walls_at_seam(island, seam)};
        REQUIRE(search.walls.size() == 1);
        CHECK(search.walls[0].loops == Loops{loop_at(island, 2), loop_at(island, 1)});
    }
}

TEST_CASE("Routes walls: a hole wall, from the hole outwards", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(make_loop(circle(5., true), ExtrusionRole::ExternalPerimeter));
    island.append(make_loop(circle(5.4, true), ExtrusionRole::Perimeter));

    const WallSearch search{find_walls(island, LayerHeight)};
    REQUIRE(search.walls.size() == 1);
    CHECK(search.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});
    CHECK_FALSE(search.walls[0].two_externals);
}

TEST_CASE("Routes walls: two externals", "[Routes][Walls]")
{
    // The hole first: the contour's external is the reference all the same.
    ExtrusionEntityCollection with_internal;
    with_internal.append(make_loop(circle(9.2, true), ExtrusionRole::ExternalPerimeter));
    with_internal.append(make_loop(circle(9.6), ExtrusionRole::Perimeter));
    with_internal.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));

    const WallSearch thin{find_walls(with_internal, LayerHeight)};
    REQUIRE(thin.walls.size() == 1);
    CHECK(thin.walls[0].two_externals);
    CHECK(thin.walls[0].loops == Loops{loop_at(with_internal, 0), loop_at(with_internal, 1), loop_at(with_internal, 2)});
    CHECK(thin.refused.empty());

    ExtrusionEntityCollection bare;
    bare.append(make_loop(circle(9.6, true), ExtrusionRole::ExternalPerimeter));
    bare.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));
    const WallSearch two{find_walls(bare, LayerHeight)};
    CHECK(two.walls.empty());
    REQUIRE(two.refused.size() == 1);
    CHECK(two.refused[0].first == loop_at(bare, 1));
    CHECK(two.refused[0].second == WallIssue::TwoExternalsOnly);
}

TEST_CASE("Routes walls: gap fill between two single externals, for the warning", "[Routes][Walls]")
{
    const ExtrusionLoop contour{make_loop(circle(10.), ExtrusionRole::ExternalPerimeter)};
    const ExtrusionLoop hole{make_loop(circle(9.15, true), ExtrusionRole::ExternalPerimeter)};
    const Loops both{&contour, &hole};
    const auto closed = [](MmPoints points) {
        points.push_back(points.front());
        return points;
    };
    const auto gap_fill_at = [&closed](const double radius) {
        return make_path(closed(circle(radius)), ExtrusionRole::GapFill);
    };

    const ExtrusionPath between{gap_fill_at(9.575)};
    CHECK(gap_fill_between(both, {&between}));
    // As fills hold it: in a collection.
    ExtrusionEntityCollection collection;
    collection.append(between);
    CHECK(gap_fill_between(both, {&collection}));

    // One external, no gap fill, and another role between the two.
    CHECK_FALSE(gap_fill_between({&contour}, {&between}));
    CHECK_FALSE(gap_fill_between(both, {}));
    const ExtrusionPath infill{make_path(closed(circle(9.575)), ExtrusionRole::SolidInfill)};
    CHECK_FALSE(gap_fill_between(both, {&infill}));
    // Gap fill beside one external only, on either side.
    for (const double radius : {10.4, 8.75}) {
        const ExtrusionPath beside{gap_fill_at(radius)};
        CHECK_FALSE(gap_fill_between(both, {&beside}));
    }
}

TEST_CASE("Routes walls: open lines, other roles and collections of them are left alone", "[Routes][Walls]")
{
    ExtrusionEntityCollection island;
    island.append(make_loop(circle(10.), ExtrusionRole::ExternalPerimeter));
    island.append(make_loop(circle(9.6), ExtrusionRole::Perimeter));
    MmPoints open{circle(9.2)};
    open.push_back(open.front());
    island.append(ExtrusionMultiPath{make_path(open, ExtrusionRole::Perimeter)});
    island.append(make_path(open, ExtrusionRole::Perimeter));
    island.append(make_loop(circle(9.2), ExtrusionRole::GapFill));

    const WallSearch search{find_walls(island, LayerHeight)};
    REQUIRE(search.walls.size() == 1);
    CHECK(search.walls[0].loops == Loops{loop_at(island, 1), loop_at(island, 0)});
    CHECK(search.refused.empty());
}

TEST_CASE("Routes walls: bridge, two-pass and foreign-height loops refuse their wall", "[Routes][Walls]")
{
    // The same three loops, with loop `odd` replaced.
    const auto search_with = [](const std::size_t odd, const ExtrusionLoop &replacement) {
        ExtrusionEntityCollection island;
        const std::vector<ExtrusionLoop> loops{
            make_loop(circle(10.), ExtrusionRole::ExternalPerimeter),
            make_loop(circle(9.6), ExtrusionRole::FirstInternalPerimeter),
            make_loop(circle(9.2), ExtrusionRole::SecondInternalPerimeter)};
        for (std::size_t i = 0; i < loops.size(); ++i)
            island.append(i == odd ? replacement : loops[i]);
        const WallSearch search{find_walls(island, LayerHeight)};
        std::vector<WallIssue> issues;
        for (const auto &[loop, issue] : search.refused)
            issues.push_back(issue);
        return std::make_pair(search.walls.size(), issues);
    };
    const std::vector<double> radius{10., 9.6, 9.2};
    const std::vector<ExtrusionRole> role{
        ExtrusionRole::ExternalPerimeter, ExtrusionRole::FirstInternalPerimeter, ExtrusionRole::SecondInternalPerimeter};

    for (std::size_t odd = 0; odd < 3; ++odd) {
        INFO("loop " << odd);
        // A bridging path anywhere in the loop: half the circle.
        MmPoints points{circle(radius[odd])};
        points.push_back(points.front());
        const MmPoints first_half(points.begin(), points.begin() + points.size() / 2 + 1);
        const MmPoints second_half(points.begin() + points.size() / 2, points.end());
        const ExtrusionLoop bridged{ExtrusionPaths{
            make_path(first_half, role[odd]), make_path(second_half, role[odd] | ExtrusionRoleModifier::Bridge)}};
        const auto bridge{search_with(odd, bridged)};
        CHECK(bridge.first == 0);
        CHECK(bridge.second == std::vector<WallIssue>{WallIssue::Overhang});

        ExtrusionLoop two_pass{make_loop(circle(radius[odd]), role[odd])};
        ExtrusionAttributes attributes{two_pass.paths.front().attributes()};
        attributes.pass_index = uint16_t(1);
        two_pass.paths.front().set_attributes(attributes);
        const auto pass{search_with(odd, two_pass)};
        CHECK(pass.first == 0);
        CHECK(pass.second == std::vector<WallIssue>{WallIssue::Overhang});

        const auto combined{search_with(odd, make_loop(circle(radius[odd]), role[odd], Width, 0.4f))};
        CHECK(combined.first == 0);
        CHECK(combined.second == std::vector<WallIssue>{WallIssue::Height});
    }
}

TEST_CASE("Routes walls: cylinder with 1 to 5 perimeters, both generators", "[Routes][Walls]")
{
    const TriangleMesh cylinder{make_cylinder(10., 1.)};
    for (int perimeters = 1; perimeters <= 5; ++perimeters) {
        // Radius of each loop, innermost first, per generator and layer.
        std::vector<std::vector<std::vector<double>>> radii(2);
        for (std::size_t generator = 0; generator < 2; ++generator) {
            INFO("perimeters " << perimeters << ", " << (generator == 0 ? "classic" : "arachne"));
            const auto print{processed(cylinder, generator == 0 ? "classic" : "arachne", perimeters)};
            const std::vector<Island> found{islands(*print)};
            REQUIRE(found.size() == 5);
            for (const Island &island : found) {
                if (perimeters == 1) {
                    CHECK(island.search.walls.empty());
                    CHECK(count_issue(island.search, WallIssue::SingleLoop) == 1);
                    continue;
                }
                CHECK(island.search.refused.empty());
                REQUIRE(island.search.walls.size() == 1);
                const Wall &wall{island.search.walls[0]};
                CHECK_FALSE(wall.two_externals);
                REQUIRE(wall.loops.size() == std::size_t(perimeters));
                CHECK(wall.loops.back()->role().is_external_perimeter());
                std::vector<double> layer;
                for (const ExtrusionLoop *loop : wall.loops)
                    layer.push_back(half_width_of(*loop));
                CHECK(std::is_sorted(layer.begin(), layer.end()));
                radii[generator].push_back(layer);
            }
        }
        INFO("perimeters " << perimeters);
        REQUIRE(radii[0].size() == radii[1].size());
        for (std::size_t layer = 0; layer < radii[0].size(); ++layer)
            for (std::size_t loop = 0; loop < radii[0][layer].size(); ++loop)
                CHECK(radii[0][layer][loop] == Approx(radii[1][layer][loop]).margin(0.1));
    }
}

TEST_CASE("Routes walls: the square corners of a cube, both generators", "[Routes][Walls]")
{
    // 0.07 mm layers: the widest spacing, so the loops are farthest apart at the corners.
    const TriangleMesh cube{make_cube(20., 20., 0.35)};
    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(cube, generator, 4, "0.07")};
        const std::vector<Island> found{islands(*print)};
        REQUIRE(found.size() == 5);
        for (const Island &island : found) {
            CHECK(island.search.refused.empty());
            REQUIRE(island.search.walls.size() == 1);
            CHECK(island.search.walls[0].loops.size() == 4);
        }
    }
}

TEST_CASE("Routes walls: 6 mm ring gives two walls, both generators", "[Routes][Walls]")
{
    const TriangleMesh mesh{ring(15., 9.)};
    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(mesh, generator, 3)};
        const std::vector<Island> found{islands(*print)};
        REQUIRE(found.size() == 5);
        for (const Island &island : found) {
            CHECK(island.search.refused.empty());
            REQUIRE(island.search.walls.size() == 2);
            const Wall &contour{island.search.walls[0]};
            const Wall &hole{island.search.walls[1]};
            REQUIRE(contour.loops.size() == 3);
            REQUIRE(hole.loops.size() == 3);
            CHECK_FALSE(contour.two_externals);
            CHECK_FALSE(hole.two_externals);
            CHECK(contour.loops.back()->is_counter_clockwise());
            CHECK(hole.loops.back()->is_clockwise());
            CHECK(half_width_of(*contour.loops.back()) == Approx(15. - 0.225).margin(0.03));
            CHECK(half_width_of(*hole.loops.back()) == Approx(9. + 0.225).margin(0.03));
            CHECK(half_width_of(*contour.loops[0]) < half_width_of(*contour.loops[1]));
            CHECK(half_width_of(*hole.loops[0]) > half_width_of(*hole.loops[1]));
        }
    }
}

TEST_CASE("Routes walls: thin rings, classic and Arachne", "[Routes][Walls]")
{
    struct Expected
    {
        double thickness;
        const char *generator;
        std::size_t loops;                // closed loops in the island
        std::vector<std::size_t> walls;   // loops of each wall
        bool two_externals;
        std::vector<WallIssue> refused;
    };
    const std::vector<Expected> expected{
        {0.9, "classic", 2, {}, false, {WallIssue::TwoExternalsOnly}},
        {0.9, "arachne", 2, {}, false, {WallIssue::TwoExternalsOnly}},
        // Gap fill between the two externals: each stands alone.
        {1.3, "classic", 2, {}, false, {WallIssue::SingleLoop, WallIssue::SingleLoop}},
        {1.3, "arachne", 3, {3}, true, {}},
        {1.7, "classic", 4, {4}, true, {}},
        {1.7, "arachne", 4, {4}, true, {}},
        // Gap fill between the two internals, 0.84 mm apart: two ordinary walls.
        {2.1, "classic", 4, {2, 2}, false, {}},
        {2.1, "arachne", 5, {5}, true, {}},
        {2.5, "classic", 6, {6}, true, {}},
        {2.5, "arachne", 6, {6}, true, {}},
    };
    for (const Expected &ring_case : expected) {
        INFO("thickness " << ring_case.thickness << ", " << ring_case.generator);
        const TriangleMesh mesh{ring(10., 10. - ring_case.thickness)};
        const auto print{processed(mesh, ring_case.generator, 3)};
        const std::vector<Island> found{islands(*print)};
        REQUIRE(found.size() == 5);
        for (const Island &island : found) {
            CHECK(loops_of(*island.collection).size() == ring_case.loops);
            std::vector<WallIssue> refused;
            for (const auto &[loop, issue] : island.search.refused)
                refused.push_back(issue);
            CHECK(refused == ring_case.refused);
            std::vector<std::size_t> walls;
            for (const Wall &wall : island.search.walls) {
                walls.push_back(wall.loops.size());
                CHECK(wall.two_externals == ring_case.two_externals);
                CHECK(neighbours_all_round(wall));
                if (ring_case.two_externals) {
                    CHECK(wall.loops.front()->is_clockwise());
                    CHECK(wall.loops.back()->is_counter_clockwise());
                }
            }
            CHECK(walls == ring_case.walls);
        }
    }
}

TEST_CASE("Routes walls: eccentric ring, no loop that follows only part of the way", "[Routes][Walls]")
{
    // 1.3 to 3.7 mm thick.
    const TriangleMesh mesh{ring(10., 7.5, {1.2, 0.})};
    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(mesh, generator, 3)};
        for (const Island &island : islands(*print))
            for (const Wall &wall : island.search.walls)
                CHECK(neighbours_all_round(wall));
    }

    // Classic: the externals follow the faces, the internals are crescents on the thick side.
    const auto print{processed(mesh, "classic", 3)};
    for (const Island &island : islands(*print)) {
        CHECK(island.search.walls.empty());
        CHECK(count_issue(island.search, WallIssue::NotNested) >= 1);
    }
}

TEST_CASE("Routes walls: the wall stops before a loop that splits in a narrow neck", "[Routes][Walls]")
{
    // Two 10 mm squares joined by a neck of 2.1 mm: the third loop does not pass it.
    ExPolygon shape;
    shape.contour = polygon({{-13., -5.}, {-3., -5.}, {-3., -1.05}, {3., -1.05}, {3., -5.}, {13., -5.},
                             {13., 5.}, {3., 5.}, {3., 1.05}, {-3., 1.05}, {-3., 5.}, {-13., 5.}});
    const TriangleMesh mesh{prism(shape, 1.)};

    const auto print{processed(mesh, "classic", 3)};
    for (const Island &island : islands(*print)) {
        CHECK(loops_of(*island.collection).size() == 4);
        REQUIRE(island.search.walls.size() == 1);
        CHECK(island.search.walls[0].loops.size() == 2);
        CHECK(neighbours_all_round(island.search.walls[0]));
        CHECK(island.search.refused.empty());
    }

    const auto arachne{processed(mesh, "arachne", 3)};
    for (const Island &island : islands(*arachne))
        for (const Wall &wall : island.search.walls)
            CHECK(neighbours_all_round(wall));
}

TEST_CASE("Routes walls: two holes give three walls", "[Routes][Walls]")
{
    ExPolygon shape;
    shape.contour = polygon({{-20., -10.}, {20., -10.}, {20., 10.}, {-20., 10.}});
    shape.holes = {polygon(circle(3., true, {-8., 0.})), polygon(circle(3., true, {8., 0.}))};
    const TriangleMesh mesh{prism(shape, 1.)};

    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(mesh, generator, 3)};
        for (const Island &island : islands(*print)) {
            CHECK(island.search.refused.empty());
            REQUIRE(island.search.walls.size() == 3);
            std::size_t holes{0};
            for (const Wall &wall : island.search.walls) {
                CHECK(wall.loops.size() == 3);
                CHECK_FALSE(wall.two_externals);
                CHECK(neighbours_all_round(wall));
                holes += wall.loops.back()->is_clockwise() ? 1 : 0;
            }
            CHECK(holes == 2);
        }
    }
}

TEST_CASE("Routes walls: open Arachne lines are not part of a wall", "[Routes][Walls]")
{
    // A 2.1 mm bar: two loops and an open line in the middle.
    ExPolygon shape;
    shape.contour = polygon({{-10., -1.05}, {10., -1.05}, {10., 1.05}, {-10., 1.05}});
    const auto print{processed(TriangleMesh{prism(shape, 1.)}, "arachne", 3)};
    for (const Island &island : islands(*print)) {
        const Loops loops{loops_of(*island.collection)};
        REQUIRE(island.collection->entities.size() > loops.size());
        REQUIRE(island.search.walls.size() == 1);
        CHECK(island.search.walls[0].loops.size() == loops.size());
        CHECK(island.search.refused.empty());
    }
}

TEST_CASE("Routes walls: bridge loops of a print are refused", "[Routes][Walls]")
{
    // A 5 mm radius stem with an 8 mm radius head: the first layer of the head hangs in the air.
    TriangleMesh mesh{make_cylinder(5., 1.)};
    TriangleMesh head{make_cylinder(8., 1.)};
    head.translate(0.f, 0.f, 1.f);
    mesh.merge(head);

    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(mesh, generator, 3)};
        std::size_t overhanging{0};
        for (const Island &island : islands(*print)) {
            const Loops loops{loops_of(*island.collection)};
            const bool bridged{std::any_of(loops.begin(), loops.end(), [](const ExtrusionLoop *loop) {
                return std::any_of(loop->paths.begin(), loop->paths.end(),
                                   [](const ExtrusionPath &path) { return path.role().is_bridge(); });
            })};
            if (bridged) {
                ++overhanging;
                CHECK(island.search.walls.empty());
                CHECK(count_issue(island.search, WallIssue::Overhang) == 1);
            } else {
                CHECK(island.search.walls.size() == 1);
            }
        }
        CHECK(overhanging == 1);
    }
}

TEST_CASE("Routes thin walls: the chains of the thin rings, classic and Arachne", "[Routes][Walls]")
{
    struct Expected
    {
        double thickness;
        const char *generator;
        std::vector<std::size_t> walls; // loops of each wall
        std::vector<WallIssue> refused;
    };
    const std::vector<Expected> expected{
        {0.9, "classic", {}, {WallIssue::TwoExternalsOnly}},
        {0.9, "arachne", {}, {WallIssue::TwoExternalsOnly}},
        // Gap fill between the externals, 1.97 widths apart: the walk does not reach the hole.
        {1.3, "classic", {}, {}},
        {1.3, "arachne", {3}, {}},
        {1.7, "classic", {4}, {}},
        {1.7, "arachne", {4}, {}},
        // Gap fill between the two internals: two ordinary walls.
        {2.1, "classic", {}, {}},
        {2.1, "arachne", {5}, {}},
        {2.5, "classic", {6}, {}},
        {2.5, "arachne", {6}, {}},
        // Infill begins before the hole is reached.
        {6., "classic", {}, {}},
        {6., "arachne", {}, {}},
    };
    for (const Expected &ring_case : expected) {
        INFO("thickness " << ring_case.thickness << ", " << ring_case.generator);
        const auto print{processed(ring(10., 10. - ring_case.thickness), ring_case.generator, 3)};
        const std::vector<ThinLayer> layers{checked_thin_walls(*print)};
        REQUIRE(layers.size() == 5);
        for (const ThinLayer &layer : layers) {
            CHECK(sizes_of(layer.search) == ring_case.walls);
            CHECK(issues_of(layer.search) == ring_case.refused);
            for (const Wall &wall : layer.search.walls) {
                CHECK(neighbours_all_round(wall));
                CHECK(wall.loops.front()->is_clockwise());
                CHECK(wall.loops.back()->is_counter_clockwise());
                CHECK(wall.loops.front()->role().is_external_perimeter());
                CHECK(wall.loops.back()->role().is_external_perimeter());
                CHECK(std::none_of(wall.loops.begin() + 1, wall.loops.end() - 1, [](const ExtrusionLoop *loop) {
                    return loop->role().is_external_perimeter();
                }));
            }
        }
    }
}

TEST_CASE("Routes thin walls: the chain is that of the walk from every seam position", "[Routes][Walls]")
{
    for (const Items &items : std::initializer_list<Items>{
             {{"seam_position", "aligned"}},
             {{"seam_position", "rear"}},
             {{"seam_position", "random"}},
             {{"seam_position", "rotating"}},
             {{"seam_position", "nearest"}},
             {{"seam_position", "aligned"}, {"internal_seam_offset", "50%"}},
             {{"seam_position", "rear"}, {"internal_seam_offset", "50%"}, {"scarf_seam_placement", "everywhere"}},
             {{"prefer_clockwise_movements", "1"}}}) {
        for (const char *generator : {"classic", "arachne"}) {
            INFO(generator << ", " << items.front().second << ", " << items.size() << " settings");
            const auto print{processed(ring(10., 8.3), generator, 3, "0.2", items)};
            for (const ThinLayer &layer : checked_thin_walls(*print))
                CHECK(sizes_of(layer.search) == std::vector<std::size_t>{4});
        }
    }
}

TEST_CASE("Routes thin walls: a chain that does not follow all the way round is refused", "[Routes][Walls]")
{
    // 1.7 mm thick at the rear, where the seam is, and 4.3 mm at the front: at the seam the walk
    // reaches the hole, elsewhere the loops of the two sides are apart.
    const TriangleMesh mesh{ring(10., 7., {0., 1.3})};
    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(mesh, generator, 3, "0.2", {{"seam_position", "rear"}})};
        for (const ThinLayer &layer : checked_thin_walls(*print)) {
            CHECK(layer.search.walls.empty());
            CHECK(issues_of(layer.search) == std::vector<WallIssue>{WallIssue::NotNested});
        }
    }
}

TEST_CASE("Routes thin walls: combined perimeters refuse the chain", "[Routes][Walls]")
{
    const auto print{processed(ring(10., 8.3), "classic", 3, "0.2", {{"first_internal_perimeter_every_layers", "2"}})};
    const std::vector<ThinLayer> layers{checked_thin_walls(*print)};
    REQUIRE(layers.size() == 5);
    // The first layer is not combined.
    CHECK(sizes_of(layers[0].search) == std::vector<std::size_t>{4});
    // Internals printed on the layer above, then internals of double height.
    for (const std::size_t i : {1, 2}) {
        INFO("layer " << i);
        CHECK(layers[i].search.walls.empty());
        CHECK(issues_of(layers[i].search) == std::vector<WallIssue>{WallIssue::Height});
    }
}

TEST_CASE("Routes thin walls: an overhanging chain is refused", "[Routes][Walls]")
{
    // A 1.7 mm tube in the air over a 5 mm radius cylinder.
    TriangleMesh mesh{make_cylinder(5., 1.)};
    TriangleMesh head{ring(10., 8.3)};
    head.translate(0.f, 0.f, 1.f);
    mesh.merge(head);
    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto print{processed(mesh, generator, 3)};
        const std::vector<ThinLayer> layers{checked_thin_walls(*print)};
        REQUIRE(layers.size() == 10);
        CHECK(layers[5].search.walls.empty());
        CHECK(issues_of(layers[5].search) == std::vector<WallIssue>{WallIssue::Overhang});
        for (std::size_t i = 6; i < layers.size(); ++i)
            CHECK(sizes_of(layers[i].search) == std::vector<std::size_t>{4});
    }
}

TEST_CASE("Routes painted seam: the hole of a thin wall", "[Routes][Walls]")
{
    // Three loops with 1.3 mm: place_seam() then gives the hole the seam of the contour.
    for (const double inner_radius : {8.7, 8.3}) {
        for (const Items &items : std::initializer_list<Items>{
                 {{"seam_position", "aligned"}},
                 {{"seam_position", "aligned"}, {"internal_seam_offset", "50%"}},
                 {{"seam_position", "rear"}, {"internal_seam_offset", "50%"}, {"scarf_seam_placement", "everywhere"}},
                 {{"seam_position", "nearest"}, {"internal_seam_offset", "50%"}},
                 {{"seam_position", "rotating"}, {"internal_seam_offset", "50%"}}}) {
            INFO("inner radius " << inner_radius << ", " << items.front().second << ", " << items.size() << " settings");
            const auto print{painted_ring(
                inner_radius, {{inner_radius, TriangleStateType::ENFORCER}}, "arachne", items)};
            const bool planned{items.size() > 1};
            for (const ExternalSeams &seams : external_seams(*print)) {
                CHECK_FALSE(seams.contour_painted.has_value());
                REQUIRE(seams.hole_painted.has_value());
                CHECK(degrees_of(*seams.hole_painted) == Approx(90.).margin(6.));
                CHECK(unscaled(*seams.hole_painted).norm() == Approx(inner_radius + 0.22).margin(0.05));
                // With the offset on, the painted place is the one the hole's external is printed from.
                if (planned)
                    CHECK((unscaled(*seams.hole_painted) - seams.hole_place).norm() < 0.001);
            }
        }
    }
}

TEST_CASE("Routes painted seam: nothing where the loop is not painted", "[Routes][Walls]")
{
    const Items offset{{"internal_seam_offset", "50%"}};
    for (const char *generator : {"classic", "arachne"}) {
        INFO(generator);
        for (const std::vector<Painted> &paints : std::initializer_list<std::vector<Painted>>{
                 {}, {{8.3, TriangleStateType::BLOCKER}, {10., TriangleStateType::BLOCKER}}}) {
            INFO(paints.size() << " painted surfaces");
            const auto print{painted_ring(8.3, paints, generator, offset)};
            for (const ExternalSeams &seams : external_seams(*print)) {
                CHECK_FALSE(seams.contour_painted.has_value());
                CHECK_FALSE(seams.hole_painted.has_value());
            }
        }
        // The contour painted: it has a painted seam, the hole has none.
        const auto print{painted_ring(8.3, {{10., TriangleStateType::ENFORCER}}, generator, offset)};
        for (const ExternalSeams &seams : external_seams(*print)) {
            CHECK_FALSE(seams.hole_painted.has_value());
            REQUIRE(seams.contour_painted.has_value());
            CHECK(degrees_of(*seams.contour_painted) == Approx(90.).margin(6.));
            CHECK((unscaled(*seams.contour_painted) - seams.contour_place).norm() < 0.001);
        }
    }

    // Nearest without the offset is chosen during the export, from the nozzle position.
    const auto print{painted_ring(8.3, {{8.3, TriangleStateType::ENFORCER}}, "classic", {{"seam_position", "nearest"}})};
    for (const ExternalSeams &seams : external_seams(*print))
        CHECK_FALSE(seams.hole_painted.has_value());
}

// The pot of the owner, not part of the repository: ROUTES_POT_3MF names a copy without post_process.
TEST_CASE("Routes thin walls: the chains of the pot", "[.][Routes][WallsPot]")
{
    const char *path{std::getenv("ROUTES_POT_3MF")};
    if (path == nullptr)
        SKIP("ROUTES_POT_3MF is not set");

    for (const char *generator : {"arachne", "classic"}) {
        for (const bool combining : {false, true}) {
            DynamicPrintConfig config;
            Model model;
            ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
            boost::optional<Semver> version;
            REQUIRE(load_3mf(path, config, context, &model, false, version));
            for (const std::string &script : config.option<ConfigOptionStrings>("post_process", true)->values)
                REQUIRE(script.empty());
            config.set_deserialize_strict("perimeter_generator", generator);
            config.set_deserialize_strict("continuous_route", "half_loops");
            config.set_deserialize_strict("internal_seam_offset", "50%");
            if (!combining) {
                config.set_deserialize_strict("first_internal_perimeter_every_layers", "1");
                config.set_deserialize_strict("second_internal_perimeter_every_layers", "1");
                config.set_deserialize_strict("automatic_internal_perimeters_combination", "0");
            }
            Print print;
            Test::init_print(std::vector<TriangleMesh>{}, print, model, config);
            print.process();

            std::size_t thin_layers{0};
            std::map<std::vector<std::size_t>, std::size_t> walls;
            std::map<std::vector<int>, std::size_t> refused;
            const std::vector<ThinLayer> layers{checked_thin_walls(print)};
            for (const ThinLayer &layer : layers) {
                thin_layers += !layer.search.walls.empty();
                for (const Wall &wall : layer.search.walls) {
                    CHECK(neighbours_all_round(wall));
                    ++walls[{wall.loops.size()}];
                }
                for (const WallIssue issue : issues_of(layer.search))
                    ++refused[{int(issue)}];
            }
            std::string summary{std::string(generator) + (combining ? ", as saved: " : ", combining off: ") +
                std::to_string(thin_layers) + " of " + std::to_string(layers.size()) + " layers with a thin wall;"};
            for (const auto &[loops, count] : walls)
                summary += " " + std::to_string(count) + " walls of " + std::to_string(loops.front()) + " loops;";
            for (const auto &[issue, count] : refused)
                summary += " " + std::to_string(count) + " refused with issue " + std::to_string(issue.front()) + ";";
            WARN(summary);
        }
    }
}

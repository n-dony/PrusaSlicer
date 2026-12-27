// Continuous routes, Half height: the lines which no path takes, printed in halves around the paths (STEP-39).

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/GCode.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/RouteWarnings.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;

namespace {

TriangleMesh prism(const ExPolygon &shape, const double height)
{
    indexed_triangle_set its;
    for (const double z : {0., height}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., height));
    for (const Polygon &hole : shape.holes)
        its_merge(its, wall_strip(hole, 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

TriangleMesh prism(const std::initializer_list<Vec2d> &outline, const double height = 1.)
{
    ExPolygon shape;
    for (const Vec2d &point : outline)
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    return prism(shape, height);
}

// Two 20 mm squares joined by a narrow neck: the third loop and further ones do not pass it.
TriangleMesh neck()
{
    return prism({{-23., -10.}, {-3., -10.}, {-3., -1.05}, {3., -1.05}, {3., -10.}, {23., -10.}, {23., 10.},
        {3., 10.}, {3., 1.05}, {-3., 1.05}, {-3., 10.}, {-23., 10.}});
}

TriangleMesh square() { return prism({{0., 0.}, {20., 0.}, {20., 20.}, {0., 20.}}); }

TriangleMesh ring_of(const double outer_radius, const double inner_radius)
{
    const auto circle = [](const double radius, const bool clockwise) {
        Polygon result;
        for (int i = 0; i < 180; ++i) {
            const double angle{(clockwise ? -2. : 2.) * PI * i / 180};
            result.points.emplace_back(Point::new_scale(radius * std::cos(angle), radius * std::sin(angle)));
        }
        return result;
    };
    ExPolygon shape;
    shape.contour = circle(outer_radius, false);
    shape.holes = {circle(inner_radius, true)};
    return prism(shape, 1.);
}

// A ring of 20 mm radius whose inner side waves, so that the wall is `base` +- `amplitude` mm thick. Arachne
// splits its inner lines into many open pieces which join end to end.
TriangleMesh wavy_ring(const double base, const double amplitude, const int waves)
{
    ExPolygon shape;
    shape.holes.emplace_back();
    constexpr int count{480};
    for (int i = 0; i < count; ++i) {
        const double angle{2. * PI * i / count};
        const double inner{20. - base - amplitude * std::sin(waves * angle)};
        shape.contour.points.emplace_back(Point::new_scale(20. * std::cos(angle), 20. * std::sin(angle)));
        shape.holes.front().points.emplace_back(Point::new_scale(inner * std::cos(-angle),
            inner * std::sin(-angle)));
    }
    // The hole goes round clockwise: the angle above runs backwards, and its radius with it.
    return prism(shape, 1.);
}

DynamicPrintConfig half_height(const Items &more = {})
{
    DynamicPrintConfig config{config_with({{"continuous_route", "half_height"}, {"perimeter_generator", "classic"}})};
    for (const auto &[key, value] : more)
        config.set_deserialize_strict(key, value);
    return config;
}

// One unbroken extrusion of walls.
struct Run
{
    int layer;
    std::string type;   // of its first move
    double height;      // of the ";HEIGHT:" tag at its first move
    double low, high;   // mm, z of the nozzle against that of the layer
    double e{0.}, length{0.};
    double fastest{0.}; // mm/min

    bool lowered() const { return high < -0.001; }
    bool full() const { return low > -0.001; }
};

std::vector<Run> runs_of(const std::string &gcode)
{
    std::vector<Run> runs;
    double layer_z{0.}, height{0.};
    bool open{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.text.rfind(";Z:", 0) == 0)
            layer_z = std::stod(line.text.substr(3));
        else if (line.text.rfind(";HEIGHT:", 0) == 0)
            height = std::stod(line.text.substr(8));
        if (is_wall(line)) {
            if (!open)
                runs.push_back({line.layer, line.type, height, before.z - layer_z, before.z - layer_z});
            open = true;
            runs.back().low = std::min(runs.back().low, line.z - layer_z);
            runs.back().high = std::max(runs.back().high, line.z - layer_z);
            runs.back().e += line.e;
            runs.back().fastest = std::max(runs.back().fastest, line.f);
            runs.back().length += std::hypot(line.x - before.x, line.y - before.y);
        } else if (line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction ||
                   line.kind == MoveKind::Extrusion) {
            open = false;
        }
        before = line;
    }
    return runs;
}

std::map<int, std::vector<Run>> by_layer(const std::vector<Run> &runs)
{
    std::map<int, std::vector<Run>> result;
    for (const Run &run : runs)
        result[run.layer].push_back(run);
    return result;
}

// STEP-39: the lower halves first, then what is not wholly below the layer, the paths, then everything at the
// height of the layer. Returns the number of paths.
std::size_t check_nothing_high_before_low(const std::vector<Run> &layer)
{
    int stage{0}; // 0: lower halves, 1: paths, 2: lines at the layer's height
    std::size_t paths{0};
    for (const Run &run : layer) {
        const int of_run{run.lowered() ? 0 : run.full() ? 2 : 1};
        INFO(run.type << " of " << run.length << " mm from " << run.low << " to " << run.high);
        CHECK(of_run >= stage);
        stage = std::max(stage, of_run);
        paths += of_run == 1;
    }
    return paths;
}

// Filament of the runs of one type on one layer; `height`: only those of this height.
double filament(const std::vector<Run> &layer, const std::string &type, const double height = 0.)
{
    double result{0.};
    for (const Run &run : layer)
        if (run.type == type && (height == 0. || std::abs(run.height - height) < 0.001))
            result += run.e;
    return result;
}

// Every move which extrudes nothing and moves in XY stays at or above its layer once the head is there.
void check_no_low_travel(const std::string &gcode)
{
    double layer_z{0.};
    bool arrived{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.text.rfind(";Z:", 0) == 0) {
            layer_z = std::stod(line.text.substr(3));
            arrived = false;
        }
        if (arrived && line.kind != MoveKind::Extrusion && std::hypot(line.x - before.x, line.y - before.y) > 0.0005) {
            INFO("layer " << line.layer << " at " << layer_z << ": " << line.text << " from z " << before.z);
            REQUIRE(line.z > layer_z - 0.001);
            REQUIRE(before.z > layer_z - 0.001);
        }
        arrived = arrived || (layer_z > 0. && line.z > layer_z - 0.001);
        before = line;
    }
}

const ExtrusionEntityCollection &island_of(const Print &print, const std::size_t layer)
{
    for (const LayerRegion *region : print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                return *island;
    throw std::runtime_error{"no island"};
}

int index_of(const ExtrusionEntity &entity)
{
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)})
        return int(loop->paths.front().attributes().perimeter_index.value_or(99));
    if (const auto *multi{dynamic_cast<const ExtrusionMultiPath *>(&entity)})
        return int(multi->paths.front().attributes().perimeter_index.value_or(99));
    return int(dynamic_cast<const ExtrusionPath &>(entity).attributes().perimeter_index.value_or(99));
}

// The switch of STEP-47 set for the time of a test.
struct Printed
{
    explicit Printed(const UnjoinedLines how) { Planner::unjoined_lines = how; }
    ~Printed() { Planner::unjoined_lines = UnjoinedLinesPrinted; }
};

// Sliced with an enforcer on the side facets whose middle lies within `around` of `seam`, in x and in y.
std::unique_ptr<Sliced> painted(const DynamicPrintConfig &config, TriangleMesh mesh, const Vec2d &seam,
    const Vec2d &around)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    ModelObject *object{sliced->model.add_object()};
    object->name = "part.stl";
    ModelVolume *volume{object->add_volume(std::move(mesh))};
    object->add_instance();
    TriangleSelector selector{volume->mesh()};
    const indexed_triangle_set &its{volume->mesh().its};
    std::size_t count{0};
    for (std::size_t i = 0; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        // The volume has centred its mesh.
        const Vec2d middle{(volume->get_matrix() * ((a + b + c) / 3.f).cast<double>()).head<2>()};
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f ||
            ((middle - seam).cwiseAbs() - around).maxCoeff() > 0.)
            continue;
        selector.set_facet(int(i), TriangleStateType::ENFORCER);
        ++count;
    }
    REQUIRE(count > 0);
    REQUIRE(volume->seam_facets.set(selector));
    Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

// The neck of the tests above with its narrow part raised to the rear and made longer, its straight sides cut
// where seams are painted: two squares of `side` mm, the neck 20 mm long. Neither the first nor the second
// internal passes into the neck: they are one loop in each square and, for the first, one in the neck.
TriangleMesh raised_neck(const double side = 20.)
{
    const double left{-10. - side}, right{10. + side}, back{0.}, front{-side};
    return prism({{left, front}, {left + 5.1, front}, {left + 5.5, front}, {-10., front}, {-10., -1.1}, {10., -1.1},
        {10., front}, {right, front}, {right, back}, {10., back}, {10., 1.}, {0.2, 1.}, {-0.2, 1.}, {-10., 1.},
        {-10., back}, {left, back}});
}

// A square of 20 mm with a fin of 0.9 mm at its back, the front side cut in the middle.
TriangleMesh fin_square()
{
    return prism({{-10., -10.}, {-0.2, -10.}, {0.2, -10.}, {10., -10.}, {10., 10.}, {0.45, 10.}, {0.45, 15.},
        {-0.45, 15.}, {-0.45, 10.}, {-10., 10.}});
}

// STEP-44: each line of each island is printed once in all, in a path, whole or in two halves, and the walls
// take the plastic of a normal print.
void check_all_printed(const Sliced &sliced, const Sliced &off)
{
    const Planned planned{sliced.print};
    auto layers{by_layer(runs_of(sliced.gcode))};
    auto control{by_layer(runs_of(off.gcode))};
    REQUIRE(layers.size() == control.size());
    for (const auto &[layer, runs] : layers) {
        if (layer == 0)
            continue;
        INFO("layer " << layer);
        double total{0.}, normal{0.};
        for (const Run &run : runs)
            total += run.e;
        for (const Run &run : control.at(layer))
            normal += run.e;
        CHECK(total == Approx(normal).epsilon(0.005));
        for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities) {
                const auto &island{dynamic_cast<const ExtrusionEntityCollection &>(*entity)};
                const std::vector<PrintedLine> *order{planned.planner.order_of(&island)};
                if (order == nullptr)
                    continue;
                for (const ExtrusionEntity *line : island.entities) {
                    std::vector<Part> parts;
                    for (const PrintedLine &printed : *order)
                        if (printed.entity == line)
                            parts.push_back(printed.part);
                    const Route *route{planned.planner.find(line)};
                    if (route == nullptr)
                        CHECK((parts == std::vector<Part>{Part::Whole} ||
                               parts == std::vector<Part>{Part::Lower, Part::Upper}));
                    else
                        CHECK(parts.size() == (line == route->carrier ? 1 : 0));
                }
            }
    }
}

std::size_t halved_lines(const Planned &planned, const Print &print, const std::size_t layer)
{
    const ExtrusionEntityCollection &island{island_of(print, layer)};
    return std::count_if(island.entities.begin(), island.entities.end(),
        [&planned](const ExtrusionEntity *line) { return planned.planner.in_halves(line); });
}

// The lowered extrusions of a print which pass something of their layer that already stands higher than they do,
// closer than the radius of the flat of the nozzle (1 mm across) and half the width of that bead. Only what
// earlier unbroken extrusions laid counts: a path climbs its own ramp. `counts`: whether what starts there counts.
std::size_t rubbing_moves(
    const std::string &gcode, const std::function<bool(const Vec2d &)> &counts = [](const Vec2d &) { return true; })
{
    struct Bead
    {
        Linef line;
        double top, half_width;
        std::size_t run;
    };
    std::vector<Bead> laid; // on this layer
    double layer_z{0.}, width{0.};
    std::size_t run{0}, result{0};
    bool open{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.text.rfind(";Z:", 0) == 0) {
            layer_z = std::stod(line.text.substr(3));
            laid.clear();
        } else if (line.text.rfind(";WIDTH:", 0) == 0) {
            width = std::stod(line.text.substr(7));
        }
        if (line.kind == MoveKind::Extrusion) {
            if (!open)
                ++run;
            open = true;
            const Vec2d from{before.x, before.y}, to{line.x, line.y};
            const double low{std::min(before.z, line.z)};
            if (low < layer_z - 0.001) {
                const int samples{std::max(1, int(std::ceil((to - from).norm() / 0.2)))};
                bool rubs{false};
                for (int i = 0; i <= samples && !rubs; ++i) {
                    const Vec2d point{from + (to - from) * (double(i) / samples)};
                    rubs = std::any_of(laid.begin(), laid.end(), [&](const Bead &bead) {
                        const double reach{.5 + bead.half_width - 0.001};
                        return bead.run != run && bead.top > low + 0.001 &&
                            line_alg::distance_to_squared(bead.line, point) < reach * reach;
                    });
                }
                result += rubs;
            }
            if (counts(from))
                laid.push_back({{from, to}, std::max(before.z, line.z), width / 2., run});
        } else if (line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction) {
            open = false;
        }
        before = line;
    }
    return result;
}

// A ring whose hole is moved `shift` mm to the rear: thinnest there, thickest at the front.
TriangleMesh eccentric(const double outer_radius, const double inner_radius, const double shift)
{
    ExPolygon shape;
    shape.holes.emplace_back();
    for (int i = 0; i < 180; ++i) {
        const double angle{2. * PI * i / 180};
        shape.contour.points.emplace_back(
            Point::new_scale(outer_radius * std::cos(angle), outer_radius * std::sin(angle)));
        shape.holes.front().points.emplace_back(
            Point::new_scale(inner_radius * std::cos(-angle), shift + inner_radius * std::sin(-angle)));
    }
    return prism(shape, 1.);
}

// Two rings around one middle, as parts of their own: each layer has two islands.
TriangleMesh two_rings(const double outer, const double outer_hole, const double inner, const double inner_hole)
{
    TriangleMesh result{ring_of(outer, outer_hole)};
    result.merge(ring_of(inner, inner_hole));
    return result;
}

// A plate with two round holes far apart: three walls, none near another.
TriangleMesh two_holes()
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{0., 0.}, Vec2d{60., 0.}, Vec2d{60., 30.}, Vec2d{0., 30.}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    for (const double x : {15., 45.}) {
        Polygon hole;
        for (int i = 0; i < 90; ++i)
            hole.points.emplace_back(
                Point::new_scale(x + 5. * std::cos(-2. * PI * i / 90), 15. + 5. * std::sin(-2. * PI * i / 90)));
        shape.holes.emplace_back(std::move(hole));
    }
    return prism(shape, 1.);
}

// The paths of one layer, each once.
std::vector<const Route *> paths_on(const Print &print, const Planner &planner, const std::size_t layer)
{
    std::vector<const Route *> result;
    for (const LayerRegion *region : print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection &>(*entity).entities)
                if (const Route *route{planner.find(line)}; route != nullptr && route->carrier == line)
                    result.push_back(route);
    return result;
}

double length_of(const Route &route)
{
    double result{0.};
    for (const ExtrusionLoop *loop : route.members)
        result += unscaled(loop->length());
    return result;
}

} // namespace

TEST_CASE("Routes halves: of two walls which touch one is printed as separate lines", "[Routes][Halves]")
{
    struct Case
    {
        double outer, inner, shift;
        const char *generator;
        std::size_t loops; // of each of the two walls
    };
    // Each side of these rings is a wall of its own with a path, and the two touch where the ring is thinnest.
    for (const Case &asked : {Case{15., 11.4, 1., "arachne", 3}, Case{10., 7., 1.3, "classic", 2}}) {
        INFO("inner " << asked.inner << ", " << asked.generator);
        const Items items{{"seam_position", "rear"}, {"perimeter_generator", asked.generator}};
        const auto sliced{slice_mesh(half_height(items), eccentric(asked.outer, asked.inner, asked.shift))};
        const auto off{slice_mesh(half_height({{"seam_position", "rear"}, {"perimeter_generator", asked.generator},
            {"continuous_route", "off"}}), eccentric(asked.outer, asked.inner, asked.shift))};

        CHECK(rubbing_moves(sliced->gcode) == 0);
        check_all_printed(*sliced, *off);
        check_no_low_travel(sliced->gcode);
        for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode)))
            if (layer > 0)
                check_nothing_high_before_low(runs);

        const Planned planned{sliced->print};
        const std::size_t layers{sliced->print.objects().front()->layers().size()};
        for (std::size_t layer = 1; layer < layers; ++layer) {
            INFO("layer " << layer);
            const std::vector<const Route *> paths{paths_on(sliced->print, planned.planner, layer)};
            REQUIRE(paths.size() == 1);
            CHECK(paths.front()->members.size() >= asked.loops);
            // The longer path stays.
            double lines{0.};
            for (const ExtrusionEntity *line : island_of(sliced->print, layer).entities)
                lines += unscaled(line->length());
            CHECK(length_of(*paths.front()) > lines / 2.);
            // An inner perimeter of the other wall is in two halves if the path lies beside it (STEP-47), else whole.
            const std::vector<const ExtrusionEntity *> path{
                paths.front()->members.begin(), paths.front()->members.end()};
            for (const ExtrusionEntity *line : island_of(sliced->print, layer).entities)
                if (std::find(path.begin(), path.end(), line) == path.end() && !is_outer_line(*line))
                    CHECK(planned.planner.in_halves(line) == !lines_beside({line}, path, 0.2).empty());
            CHECK(halved_lines(planned, sliced->print, layer) >= 1);
        }
        const Report &report{planned.planner.reports().begin()->second.begin()->second};
        CHECK(report.touching_layers == layers - 1);
        // Gap fill, which is printed afterwards, is warned about as before.
        CHECK((report.too_close.materials & materials_of(Material::Wall)) == 0);
    }
}

TEST_CASE("Routes halves: walls of two parts of a layer which nearly touch are printed in one order",
          "[Routes][Halves]")
{
    struct Case
    {
        const char *what;
        double outer, outer_hole, inner, inner_hole;
        bool given_up; // one of two paths
    };
    // 0.15 mm between the parts. A ring of 1.7 mm is a thin wall with a path, one of 0.86 mm is two outer
    // perimeters, which have none.
    for (const Case &asked : {Case{"two paths", 11.7, 10., 9.85, 8.15, true},
             Case{"a path outside", 11.7, 10., 9.85, 8.99, false},
             Case{"a path inside", 10.86, 10., 9.85, 8.15, false}}) {
        INFO(asked.what);
        const TriangleMesh mesh{two_rings(asked.outer, asked.outer_hole, asked.inner, asked.inner_hole)};
        const auto sliced{slice_mesh(half_height({{"seam_position", "rear"}}), mesh)};
        const auto off{slice_mesh(half_height({{"seam_position", "rear"}, {"continuous_route", "off"}}), mesh)};

        CHECK(rubbing_moves(sliced->gcode) == 0);
        check_all_printed(*sliced, *off);
        check_no_low_travel(sliced->gcode);

        const Planned planned{sliced->print};
        const std::size_t layers{sliced->print.objects().front()->layers().size()};
        for (std::size_t layer = 1; layer < layers; ++layer) {
            INFO("layer " << layer);
            CHECK(paths_on(sliced->print, planned.planner, layer).size() == 1);
            // STEP-47 holds for the wall which gives up its path too: between its inner perimeter and the path of the
            // other wall is its own outer one, so nothing is laid against it and it is printed once.
            for (const LayerRegion *region : sliced->print.objects().front()->layers()[layer]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection &>(*entity).entities)
                        CHECK_FALSE(planned.planner.in_halves(line));
        }
        const Report &report{planned.planner.reports().begin()->second.begin()->second};
        CHECK(report.touching_layers == (asked.given_up ? layers - 1 : 0));
        CHECK(report.too_close_layers == 0);
    }
}

TEST_CASE("Routes halves: lines which are beside each other where the path steps are in it", "[Routes][Halves]")
{
    const DynamicPrintConfig config{half_height()};
    const DynamicPrintConfig off{half_height({{"continuous_route", "off"}})};
    // The seam on the left square, away from the neck: the second internal of that square is in the path.
    const Vec2d on_square{-24.7, -20.};
    const auto square_seam{painted(config, raised_neck(), on_square, {0.25, 0.1})};
    const Planned planned{square_seam->print};
    for (std::size_t layer = 1; layer < square_seam->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const Route *route{route_of(square_seam->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        CHECK(route->members.size() == 3); // with the first and second internal of that square
        // Of the three lines outside the path those which have one of it beside them (STEP-47).
        CHECK(halved_lines(planned, square_seam->print, layer) == 2);
    }
    check_all_printed(*square_seam, *painted(off, raised_neck(), on_square, {0.25, 0.1}));
    for (const auto &[layer, runs] : by_layer(runs_of(square_seam->gcode)))
        if (layer > 0)
            CHECK(check_nothing_high_before_low(runs) == 1);
    check_no_low_travel(square_seam->gcode);

    // The seam in the neck, which has a first internal of its own and no second one.
    const Vec2d in_neck{0., 1.};
    const auto neck_seam{painted(config, raised_neck(), in_neck, {0.15, 0.1})};
    const Planned of_neck{neck_seam->print};
    for (std::size_t layer = 1; layer < neck_seam->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const Route *route{route_of(neck_seam->print, of_neck.planner, layer)};
        REQUIRE(route != nullptr);
        CHECK(route->members.size() == 2);
        CHECK(halved_lines(of_neck, neck_seam->print, layer) == 2);
    }
    check_all_printed(*neck_seam, *painted(off, raised_neck(), in_neck, {0.15, 0.1}));
}

TEST_CASE("Routes halves: a fin which the first internal cuts across leaves the path alone", "[Routes][Halves]")
{
    const DynamicPrintConfig config{half_height()};
    const auto sliced{painted(config, fin_square(), {0., -10.}, {0.15, 0.1})};
    const Planned planned{sliced->print};
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        const Route *route{route_of(sliced->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        CHECK(route->members.size() == 3);
        CHECK(halved_lines(planned, sliced->print, layer) == 0);
    }
    check_all_printed(*sliced,
        *painted(half_height({{"continuous_route", "off"}}), fin_square(), {0., -10.}, {0.15, 0.1}));
}

TEST_CASE("Routes halves: the two sides of a wall which is thin at the seam are walls of their own",
          "[Routes][Halves]")
{
    struct Case
    {
        double outer, inner, shift;
        const char *generator;
        bool moved; // the seam
    };
    // The last is so thin at the seam that no internal runs along either side there: the seam of the outer
    // perimeter moves to where one does (STEP-46).
    for (const Case &asked : {Case{15., 11.4, 1., "arachne", false}, Case{10., 7., 1.3, "classic", false},
             Case{10., 8.3, 0.2, "classic", true}}) {
        INFO("inner " << asked.inner << ", shift " << asked.shift << ", " << asked.generator);
        ExPolygon shape;
        for (int i = 0; i < 180; ++i) {
            const double angle{2. * PI * i / 180};
            shape.contour.points.emplace_back(
                Point::new_scale(asked.outer * std::cos(angle), asked.outer * std::sin(angle)));
        }
        shape.holes.emplace_back();
        for (int i = 0; i < 180; ++i) {
            const double angle{-2. * PI * i / 180};
            shape.holes.front().points.emplace_back(Point::new_scale(
                asked.inner * std::cos(angle), asked.shift + asked.inner * std::sin(angle)));
        }
        const Items items{{"seam_position", "rear"}, {"perimeter_generator", asked.generator}};
        const auto sliced{slice_mesh(half_height(items), prism(shape, 1.))};
        const auto off{slice_mesh(
            half_height({{"seam_position", "rear"}, {"perimeter_generator", asked.generator},
                {"continuous_route", "off"}}),
            prism(shape, 1.))};
        check_all_printed(*sliced, *off);
        const Planned planned{sliced->print};
        for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
            if (layer == 0)
                continue;
            INFO("layer " << layer);
            check_nothing_high_before_low(runs);
            CHECK(route_of(sliced->print, planned.planner, layer) != nullptr);
        }
        CHECK((only_report(planned.planner, planned.planner.reports().begin()->first).moved_seam.layers > 0) == asked.moved);
        check_no_low_travel(sliced->gcode);
    }
}

TEST_CASE("Routes halves: a short loop which is joined does not slow the path", "[Routes][Halves]")
{
    const Items items{{"continuous_route_link_length", "4"}, {"continuous_route_ramp_length", "1.5"},
        {"small_perimeter_speed", "10"}};
    const auto sliced{painted(half_height(items), raised_neck(12.), {-16.7, -12.}, {0.25, 0.1})};
    const Planned planned{sliced->print};
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        const Route *route{route_of(sliced->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        REQUIRE(route->members.size() == 3);
        CHECK(route->members.front()->length() < scaled(2. * PI * 6.5)); // below the limit of small perimeters
    }
    std::size_t paths{0};
    for (const Run &run : runs_of(sliced->gcode))
        if (run.layer > 0 && !run.lowered() && !run.full()) {
            ++paths;
            CHECK(run.fastest == Approx(2100.)); // that of the first internal, not of small ones
        }
    CHECK(paths == sliced->print.objects().front()->layers().size() - 1);
}

// With a speed of 0 the slicer reckons it from the section of the line, and the volumetric limits lower one that is
// set. A half is not to run faster for either.
TEST_CASE("Routes halves: with automatic speed or a volumetric limit a half runs at the speed of the whole line",
          "[Routes][Halves]")
{
    const bool limited{GENERATE(false, true)};
    INFO((limited ? "volumetric limit" : "automatic speed"));
    // About 0.09 mm2: the limit is near 45 mm/s, the speed set is 80.
    const Items limit{{"seam_position", "rear"}, {"perimeter_speed", "80"}, {"small_perimeter_speed", "80"},
        {"external_perimeter_speed", "80"}, {"first_internal_perimeter_speed", "80"},
        {"second_internal_perimeter_speed", "80"}, {"max_volumetric_speed", "4"}};
    const Items automatic{limited ? limit : Items{{"seam_position", "rear"}, {"perimeter_speed", "0"}, {"small_perimeter_speed", "0"},
        {"external_perimeter_speed", "0"}, {"first_internal_perimeter_speed", "0"},
        {"second_internal_perimeter_speed", "0"}, {"max_print_speed", "80"}, {"max_volumetric_speed", "0"}}};
    Items off_items{automatic};
    off_items.emplace_back("continuous_route", "off");
    const auto sliced{slice_mesh(half_height(automatic), neck())};
    const auto off{slice_mesh(half_height(off_items), neck())};
    auto layers{by_layer(runs_of(sliced->gcode))};
    auto control{by_layer(runs_of(off->gcode))};
    const std::string split{"Second internal perimeter"};
    for (int layer = 1; layer < 5; ++layer) {
        INFO("layer " << layer);
        double whole{0.};
        for (const Run &run : control.at(layer))
            if (run.type == split)
                whole = std::max(whole, run.fastest);
        if (limited)
            REQUIRE((whole > 30. * 60. && whole < 60. * 60.));
        else
            REQUIRE(whole == Approx(80. * 60.));
        std::size_t halves{0};
        for (const Run &run : layers.at(layer)) {
            INFO(run.type << " of " << run.length << " mm from " << run.low << " to " << run.high);
            CHECK(run.fastest <= 80. * 60. + 1.);
            if (run.type == split && (run.lowered() || run.full())) {
                ++halves;
                CHECK(run.fastest == Approx(whole));
            }
        }
        CHECK(halves == 2);
    }
}

// The seam at the rear, on a square: there the link of the outer two perimeters fits.
TEST_CASE("Routes halves: the neck's split perimeters are printed in halves around the path", "[Routes][Halves]")
{
    const auto sliced{slice_mesh(half_height({{"seam_position", "rear"}}), neck())};
    const auto off{slice_mesh(half_height({{"seam_position", "rear"}, {"continuous_route", "off"}}), neck())};
    auto layers{by_layer(runs_of(sliced->gcode))};
    auto control{by_layer(runs_of(off->gcode))};
    REQUIRE(layers.size() == 5);
    for (int layer = 1; layer < 5; ++layer) {
        INFO("layer " << layer);
        const std::vector<Run> &runs{layers.at(layer)};
        CHECK(check_nothing_high_before_low(runs) == 1);
        const std::string split{"Second internal perimeter"};
        const double whole{filament(control.at(layer), split)};
        REQUIRE(whole > 0.);
        // Of the two loops one is in the path. The other is there once at half a height below and once at
        // the height of the layer.
        std::size_t lower{0}, upper{0};
        double of_lower{0.}, of_upper{0.};
        for (const Run &run : runs)
            if (run.type == split && (run.lowered() || run.full())) {
                CHECK(run.height == Approx(0.1));
                CHECK(run.low == Approx(run.high).margin(0.001));
                if (run.lowered()) {
                    ++lower;
                    of_lower += run.e;
                    CHECK(run.low == Approx(-0.1).margin(0.001));
                } else {
                    ++upper;
                    of_upper += run.e;
                }
            }
        CHECK(lower == 1);
        CHECK(upper == 1);
        CHECK(of_lower == Approx(whole / 4.).epsilon(0.02));
        CHECK(of_upper == Approx(of_lower).epsilon(0.005));
    }
    check_all_printed(*sliced, *off);
    check_no_low_travel(sliced->gcode);
}

// The switch at AllOnce: a line in no path is printed once, at the full height, after all lowered moves of its
// island.
TEST_CASE("Routes halves: with every unjoined line once, it is printed after the path", "[Routes][Halves]")
{
    const Printed once{UnjoinedLines::AllOnce};
    const Items rear{{"seam_position", "rear"}};
    const auto sliced{slice_mesh(half_height(rear), neck())};
    const auto off{slice_mesh(half_height({{"seam_position", "rear"}, {"continuous_route", "off"}}), neck())};
    const Planned planned{sliced->print};
    auto control{by_layer(runs_of(off->gcode))};
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
        if (layer == 0)
            continue;
        INFO("layer " << layer);
        CHECK(check_nothing_high_before_low(runs) == 1);
        const std::string split{"Second internal perimeter"};
        std::size_t lines{0};
        for (const Run &run : runs)
            if (run.type == split && (run.lowered() || run.full())) {
                ++lines;
                CHECK(run.full());
                CHECK(run.height == Approx(0.2));
            }
        CHECK(lines == 1);
        for (const ExtrusionEntity *entity : island_of(sliced->print, layer).entities)
            CHECK_FALSE(planned.planner.in_halves(entity));
        CHECK(only_report(planned.planner, sliced->print.objects().front()).separate_layers == 4);
    }
    check_no_low_travel(sliced->gcode);

    // Without a path, the island is printed as it is.
    const auto small{slice(half_height(), 2.)};
    const auto small_off{slice(half_height({{"continuous_route", "off"}}), 2.)};
    const Planned other{small->print};
    for (std::size_t layer = 1; layer < small->print.objects().front()->layers().size(); ++layer)
        CHECK(other.planner.order_of(&island_of(small->print, layer)) == nullptr);
    CHECK(wall_moves(parse(small->gcode)) == wall_moves(parse(small_off->gcode)));
}

TEST_CASE("Routes halves: lines which join end to end are printed without lifting between them",
          "[Routes][Halves]")
{
    const auto sliced{slice_mesh(half_height({{"perimeter_generator", "arachne"}}), wavy_ring(2., 0.5, 8))};
    double layer_z{0.};
    GcodeLine before;
    std::optional<Vec2d> low_end; // of the last extrusion below the layer, while nothing moved in XY since
    bool lifted{false};
    std::size_t lower_moves{0}, relifts{0};
    for (const GcodeLine &line : parse(sliced->gcode)) {
        if (line.text.rfind(";Z:", 0) == 0)
            layer_z = std::stod(line.text.substr(3));
        const bool moves_xy{std::hypot(line.x - before.x, line.y - before.y) > 0.0005};
        if (is_wall(line) && before.z < layer_z - 0.001 && line.z < layer_z - 0.001) {
            ++lower_moves;
            relifts += lifted && low_end && (*low_end - Vec2d{before.x, before.y}).norm() < 0.0005;
            low_end = Vec2d{line.x, line.y};
            lifted = false;
        } else if (line.kind != MoveKind::Extrusion && moves_xy) {
            low_end.reset();
        } else if (line.z > before.z + 0.001) {
            lifted = true;
        }
        before = line;
    }
    CHECK(lower_moves > 1000);
    CHECK(relifts == 0);
    check_no_low_travel(sliced->gcode);
}

TEST_CASE("Routes halves: the order of an island", "[Routes][Halves]")
{
    const auto sliced{slice_mesh(half_height({{"perimeters", "4"}, {"seam_position", "rear"}}), neck())};
    const Planned planned{sliced->print};
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const ExtrusionEntityCollection &island{island_of(sliced->print, layer)};
        const std::vector<PrintedLine> *order{planned.planner.order_of(&island)};
        REQUIRE(order != nullptr);
        // The lower halves, the innermost first; the path; what is printed once; the upper halves, the outermost
        // first. Every line of the island is there once, whole or in two halves, but for the loops which the path
        // holds.
        std::map<const ExtrusionEntity *, std::vector<Part>> parts;
        std::vector<int> lower, upper, once;
        std::size_t paths{0};
        for (const PrintedLine &line : *order) {
            parts[line.entity].push_back(line.part);
            if (line.part == Part::Lower) {
                CHECK((paths == 0 && upper.empty()));
                lower.push_back(index_of(*line.entity));
            } else if (line.part == Part::Upper) {
                upper.push_back(index_of(*line.entity));
            } else {
                if (planned.planner.find(line.entity) != nullptr)
                    ++paths;
                else
                    once.push_back(index_of(*line.entity));
                CHECK(upper.empty());
            }
        }
        CHECK(paths == 1);
        // Of the other square the second internal is beside the first, which is in the path; its third is not.
        CHECK(lower == std::vector<int>{2});
        CHECK(upper == std::vector<int>{2});
        CHECK(once == std::vector<int>{3});
        const Route *route{route_of(sliced->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        for (const ExtrusionEntity *entity : island.entities) {
            const bool member{planned.planner.find(entity) != nullptr};
            if (planned.planner.in_halves(entity)) {
                CHECK_FALSE(member);
                CHECK(parts[entity] == std::vector<Part>{Part::Lower, Part::Upper});
            } else if (member) {
                CHECK(parts[entity].size() == (entity == route->carrier ? 1 : 0));
            } else {
                CHECK(parts[entity] == std::vector<Part>{Part::Whole});
            }
        }
    }
}

TEST_CASE("Routes halves: the head never travels below the layer", "[Routes][Halves]")
{
    for (const bool retract : {false, true})
        for (const bool wait : {false, true})
            for (const bool ramping : {false, true}) {
                INFO("retract " << retract << ", temperature wait " << wait << ", ramping lift " << ramping);
                const Items items{
                    {"seam_position", "rear"},
                    {"retract_length", retract ? "0.8" : "0"},
                    {"retract_before_travel", "0"},
                    {"retract_lift", "0.2"},
                    {"travel_ramping_lift", ramping ? "1" : "0"},
                    {"travel_max_lift", "0.4"},
                    {"wipe", retract ? "1" : "0"},
                    {"temperature_wait_for_region_change", wait ? "1" : "0"},
                };
                // Two copies: each layer has a first island, whose first line is a lower half, and a later one.
                const auto sliced{slice_mesh(half_height(items), neck(), 2)};
                check_no_low_travel(sliced->gcode);
                for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
                    if (layer == 0)
                        continue;
                    INFO("layer " << layer);
                    std::size_t lowered{0};
                    for (const Run &run : runs)
                        lowered += run.lowered();
                    CHECK(lowered == 2);
                }
                if (wait)
                    CHECK(sliced->gcode.find("M109") != std::string::npos);
            }
}

TEST_CASE("Routes halves: a wall without room for a path is printed in halves around its outer perimeter",
          "[Routes][Halves]")
{
    const Printed halves{UnjoinedLines::AllInHalves};
    const auto sliced{slice(half_height(), 2.)};
    const auto off{slice(half_height({{"continuous_route", "off"}}), 2.)};
    const Planned planned{sliced->print};
    CHECK(route_of(sliced->print, planned.planner, 1) == nullptr);
    auto control{by_layer(runs_of(off->gcode))};
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
        if (layer == 0)
            continue;
        INFO("layer " << layer);
        CHECK(check_nothing_high_before_low(runs) == 0);
        REQUIRE(runs.size() == 5);
        const std::vector<std::string> types{"Second internal perimeter", "First internal perimeter",
            "External perimeter", "First internal perimeter", "Second internal perimeter"};
        for (std::size_t i = 0; i < runs.size(); ++i) {
            CHECK(runs[i].type == types[i]);
            CHECK(runs[i].lowered() == (i < 2));
            CHECK(runs[i].height == Approx(i == 2 ? 0.2 : 0.1));
        }
        for (const std::string &type : types)
            CHECK(filament(runs, type) == Approx(filament(control.at(layer), type)).epsilon(0.005));
    }
}

// A square with a round bulb on a neck: the second internal of the bulb is a closed loop of 1 mm with no room
// inside it.
TriangleMesh bulb()
{
    constexpr double radius{1.2}, neck{0.9};
    const double centre{11. + radius}, opening{std::asin(neck / radius)};
    ExPolygon shape;
    const auto add = [&shape](const double x, const double y) {
        shape.contour.points.emplace_back(Point::new_scale(x, y));
    };
    add(-10., -10.);
    add(10., -10.);
    add(10., -neck);
    for (int i = 0; i <= 90; ++i) {
        const double angle{PI + opening + (2. * PI - 2. * opening) * i / 90};
        add(centre + radius * std::cos(angle), radius * std::sin(angle));
    }
    add(10., neck);
    add(10., 10.);
    add(-10., 10.);
    return prism(shape, 1.);
}

// STEP-47: such a loop is a filler. It is printed once, at the full height, after all lowered moves, though path
// lines lie beside it.
TEST_CASE("Routes halves: a loop with no room inside is printed once after the path", "[Routes][Halves]")
{
    const Items rear{{"seam_position", "rear"}};
    const auto sliced{slice_mesh(half_height(rear), bulb())};
    const auto off{slice_mesh(half_height({{"seam_position", "rear"}, {"continuous_route", "off"}}), bulb())};
    const Planned planned{sliced->print};
    check_all_printed(*sliced, *off);
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const ExtrusionEntityCollection &island{island_of(sliced->print, layer)};
        const std::vector<PrintedLine> *order{planned.planner.order_of(&island)};
        REQUIRE(order != nullptr);
        std::size_t fillers{0};
        for (const ExtrusionEntity *line : island.entities) {
            if (planned.planner.find(line) != nullptr || line->length() > scaled(3.))
                continue;
            ++fillers;
            CHECK_FALSE(planned.planner.in_halves(line));
            // Behind the paths, as infill is.
            CHECK(order->back().entity == line);
            CHECK(order->back().part == Part::Whole);
        }
        CHECK(fillers == 1);
    }
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
        if (layer == 0)
            continue;
        INFO("layer " << layer);
        check_nothing_high_before_low(runs);
        const Run &last{runs.back()};
        CHECK(last.type == "Second internal perimeter");
        CHECK(last.full());
        CHECK(last.height == Approx(0.2));
        CHECK(last.length < 1.5);
    }
    check_no_low_travel(sliced->gcode);
}

// STEP-47: with nothing of a path beside them, the lines of a wall without a path are printed as in a normal print.
TEST_CASE("Routes halves: a wall without a path and none beside it is printed as usual", "[Routes][Halves]")
{
    const auto sliced{slice(half_height(), 2.)};
    const auto off{slice(half_height({{"continuous_route", "off"}}), 2.)};
    const Planned planned{sliced->print};
    CHECK(route_of(sliced->print, planned.planner, 1) == nullptr);
    CHECK(planned.planner.order_of(&island_of(sliced->print, 1)) == nullptr);
    auto control{by_layer(runs_of(off->gcode))};
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
        INFO("layer " << layer);
        REQUIRE(runs.size() == control.at(layer).size());
        for (std::size_t i = 0; i < runs.size(); ++i) {
            CHECK(runs[i].type == control.at(layer)[i].type);
            CHECK(runs[i].full());
            CHECK(runs[i].e == Approx(control.at(layer)[i].e));
        }
    }
}

// The aligned seam of the neck is at a corner where no link fits. Painted there it stays, and the outer perimeter
// is printed on its own.
TEST_CASE("Routes halves: a wall whose link does not fit at a painted seam is printed in halves", "[Routes][Halves]")
{
    const Printed halves{UnjoinedLines::AllInHalves};
    const TriangleMesh cut{prism({{-23., -10.}, {-3., -10.}, {-3., -1.05}, {3., -1.05}, {3., -1.45}, {3., -10.},
        {23., -10.}, {23., 10.}, {3., 10.}, {3., 1.05}, {-3., 1.05}, {-3., 10.}, {-23., 10.}})};
    const auto sliced{painted(half_height(), cut, {3., -1.25}, {0.1, 0.2})};
    const Planned planned{sliced->print};
    CHECK(route_of(sliced->print, planned.planner, 1) == nullptr);
    const Report &report{only_report(planned.planner, planned.planner.reports().begin()->first)};
    CHECK(report.painted_layers == sliced->print.objects().front()->layers().size() - 1);
    CHECK(report.moved_seam.layers == 0);
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
        if (layer == 0)
            continue;
        INFO("layer " << layer);
        CHECK(check_nothing_high_before_low(runs) == 0);
        // Three internal loops in halves around the external.
        REQUIRE(runs.size() == 7);
        for (std::size_t i = 0; i < runs.size(); ++i) {
            CHECK(runs[i].lowered() == (i < 3));
            CHECK((runs[i].type == "External perimeter") == (i == 3));
        }
    }
}

TEST_CASE("Routes halves: a seam at a corner where no link fits moves off it", "[Routes][Halves]")
{
    const auto sliced{slice_mesh(half_height(), neck())};
    const Planned planned{sliced->print};
    const Report &report{only_report(planned.planner, planned.planner.reports().begin()->first)};
    CHECK(report.moved_seam.layers == sliced->print.objects().front()->layers().size() - 1);
    CHECK(report.moved_seam.z == Approx(0.4));
    CHECK(report.moved_seam.mm > 0.);
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        const Route *route{route_of(sliced->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        CHECK(route->members.size() > 1);
    }
    check_all_printed(*sliced, *slice_mesh(half_height({{"continuous_route", "off"}}), neck()));
    check_no_low_travel(sliced->gcode);
}

// STEP-47: the lines around a tiny hole are beside no path. They are printed once, at the full height, after all
// lowered moves of the island, the internals before the hole's external.
TEST_CASE("Routes halves: a line which no path needs is printed once after the lowered moves", "[Routes][Halves]")
{
    ExPolygon shape;
    for (const Vec2d &corner : {Vec2d{-15., -15.}, Vec2d{15., -15.}, Vec2d{15., 15.}, Vec2d{-15., 15.}})
        shape.contour.points.emplace_back(Point::new_scale(corner.x(), corner.y()));
    shape.holes.emplace_back();
    for (int i = 0; i < 90; ++i) {
        const double angle{-2. * PI * i / 90};
        shape.holes.front().points.emplace_back(Point::new_scale(std::cos(angle), std::sin(angle)));
    }
    const Items rear{{"seam_position", "rear"}};
    const auto sliced{slice_mesh(half_height(rear), prism(shape, 1.))};
    const auto off{slice_mesh(half_height({{"seam_position", "rear"}, {"continuous_route", "off"}}), prism(shape, 1.))};
    const Planned planned{sliced->print};
    check_all_printed(*sliced, *off);
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode))) {
        if (layer == 0)
            continue;
        INFO("layer " << layer);
        check_nothing_high_before_low(runs);
        REQUIRE(route_of(sliced->print, planned.planner, layer) != nullptr);
        CHECK(halved_lines(planned, sliced->print, layer) == 0);
        // The last three lines are those of the hole: whole, from the inside of the wall to its face.
        REQUIRE(runs.size() > 3);
        const std::vector<std::string> types{"Second internal perimeter", "First internal perimeter",
            "External perimeter"};
        for (std::size_t i = 0; i < 3; ++i) {
            const Run &run{runs[runs.size() - 3 + i]};
            CHECK(run.type == types[i]);
            CHECK(run.full());
            CHECK(run.height == Approx(0.2));
        }
    }
    check_no_low_travel(sliced->gcode);
}

TEST_CASE("Routes halves: a thin wall without a path keeps the hole's line for the end", "[Routes][Halves]")
{
    const Printed halves{UnjoinedLines::AllInHalves};
    const auto sliced{slice_mesh(half_height({{"perimeter_generator", "arachne"}}), ring_of(3., 1.7))};
    const Planned planned{sliced->print};
    CHECK(route_of(sliced->print, planned.planner, 1) == nullptr);
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const ExtrusionEntityCollection &island{island_of(sliced->print, layer)};
        const std::vector<PrintedLine> *order{planned.planner.order_of(&island)};
        REQUIRE(order != nullptr);
        REQUIRE(order->size() == 4);
        CHECK((*order)[0].part == Part::Lower);
        CHECK((*order)[1].part == Part::Whole);
        CHECK((*order)[2].part == Part::Upper);
        CHECK((*order)[3].part == Part::Whole);
        // The contour's external first, the hole's last.
        const auto *first{dynamic_cast<const ExtrusionLoop *>((*order)[1].entity)};
        const auto *last{dynamic_cast<const ExtrusionLoop *>((*order)[3].entity)};
        REQUIRE(first != nullptr);
        REQUIRE(last != nullptr);
        CHECK(first->paths.front().role().is_external());
        CHECK(last->paths.front().role().is_external());
        CHECK(first->length() > last->length());
    }
}

TEST_CASE("Routes halves: a line in halves takes no scarf seam", "[Routes][Halves]")
{
    // The neck with the seam on a square: its other second internal is in no path and printed in halves.
    const Items plain{{"seam_position", "rear"}};
    const Items scarf{{"seam_position", "rear"}, {"scarf_seam_placement", "everywhere"},
        {"scarf_seam_only_on_smooth", "0"}, {"scarf_seam_on_inner_perimeters", "1"}, {"scarf_seam_length", "5"}};
    Items scarf_off{scarf};
    scarf_off.emplace_back("continuous_route", "off");
    const auto sliced{slice_mesh(half_height(scarf), neck())};
    const auto without_scarf{slice_mesh(half_height(plain), neck())};
    const auto off{slice_mesh(half_height(scarf_off), neck())};
    const Planned planned{sliced->print};

    const std::string split{"Second internal perimeter"};
    auto layers{by_layer(runs_of(sliced->gcode))};
    auto unscarfed{by_layer(runs_of(without_scarf->gcode))};
    auto normal{by_layer(runs_of(off->gcode))};
    // The halves of the second internal of a layer.
    const auto halves = [&split](const std::vector<Run> &runs) {
        std::vector<Run> result;
        std::copy_if(runs.begin(), runs.end(), std::back_inserter(result),
            [&split](const Run &run) { return run.type == split && (run.lowered() || run.full()); });
        return result;
    };
    for (int layer = 1; layer < 5; ++layer) {
        INFO("layer " << layer);
        REQUIRE(halved_lines(planned, sliced->print, layer) > 0);
        // Without the route there is a scarf on these lines: the nozzle climbs while it extrudes.
        CHECK(std::any_of(normal.at(layer).begin(), normal.at(layer).end(),
            [&split](const Run &run) { return run.type == split && run.high - run.low > 0.05; }));
        const std::vector<Run> of_halves{halves(layers.at(layer))}, expected{halves(unscarfed.at(layer))};
        REQUIRE(of_halves.size() == 2);
        REQUIRE(expected.size() == 2);
        // Neither the climb, the thinning nor the overlap of a scarf.
        for (std::size_t i = 0; i < of_halves.size(); ++i) {
            CHECK(of_halves[i].low == Approx(of_halves[i].high).margin(0.001));
            CHECK(of_halves[i].length == Approx(expected[i].length).margin(0.2));
            CHECK(of_halves[i].e == Approx(expected[i].e).epsilon(0.005));
        }
    }
}

// Review 031, finding 2.
TEST_CASE("Routes halves: the paths of a part keep the part's own order", "[Routes][Halves]")
{
    const auto sliced{slice_mesh(half_height({{"seam_position", "rear"}}), two_holes())};
    const Planned planned{sliced->print};
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const ExtrusionEntityCollection &island{island_of(sliced->print, layer)};
        std::vector<const ExtrusionEntity *> expected, printed;
        for (const ExtrusionEntity *line : island.entities)
            if (const Route *route{planned.planner.find(line)}; route != nullptr && route->carrier == line)
                expected.push_back(line);
        REQUIRE(expected.size() == 3);
        const std::vector<PrintedLine> *order{planned.planner.order_of(&island)};
        REQUIRE(order != nullptr);
        for (const PrintedLine &item : *order)
            if (planned.planner.find(item.entity) != nullptr)
                printed.push_back(item.entity);
        CHECK(printed == expected);
    }
}

// Review 031, finding 3: the outer line of the wall which gave up its path is printed beside the finished path
// of the other, so it has no scarf, which would start below the layer.
TEST_CASE("Routes halves: the outer line of a wall which gave up its path takes no scarf seam", "[Routes][Halves]")
{
    const Items plain{{"seam_position", "rear"}};
    const Items scarf{{"seam_position", "rear"}, {"scarf_seam_placement", "everywhere"},
        {"scarf_seam_only_on_smooth", "0"}, {"scarf_seam_on_inner_perimeters", "0"}, {"scarf_seam_length", "5"}};
    Items scarf_off{scarf};
    scarf_off.emplace_back("continuous_route", "off");
    const auto sliced{slice_mesh(half_height(scarf), eccentric(10., 7., 1.3))};
    const auto without_scarf{slice_mesh(half_height(plain), eccentric(10., 7., 1.3))};
    const auto off{slice_mesh(half_height(scarf_off), eccentric(10., 7., 1.3))};
    const Planned planned{sliced->print};
    REQUIRE(planned.planner.reports().begin()->second.begin()->second.touching_layers > 0);

    // The outer lines printed on their own at the height of the layer.
    const auto outer = [](const std::vector<Run> &runs) {
        std::vector<Run> result;
        std::copy_if(runs.begin(), runs.end(), std::back_inserter(result),
            [](const Run &run) { return run.type == "External perimeter" && run.full(); });
        return result;
    };
    auto layers{by_layer(runs_of(sliced->gcode))};
    auto unscarfed{by_layer(runs_of(without_scarf->gcode))};
    auto normal{by_layer(runs_of(off->gcode))};
    for (int layer = 1; layer < 5; ++layer) {
        INFO("layer " << layer);
        // Without the route there is a scarf on an outer line: the nozzle climbs while it extrudes.
        CHECK(std::any_of(normal.at(layer).begin(), normal.at(layer).end(),
            [](const Run &run) { return run.type == "External perimeter" && run.high - run.low > 0.05; }));
        const std::vector<Run> found{outer(layers.at(layer))}, expected{outer(unscarfed.at(layer))};
        REQUIRE(expected.size() == 1);
        REQUIRE(found.size() == 1);
        CHECK(found.front().length == Approx(expected.front().length).margin(0.2));
        CHECK(found.front().e == Approx(expected.front().e).epsilon(0.005));
    }
    CHECK(rubbing_moves(sliced->gcode) == 0);
}

TEST_CASE("Routes halves: what has no lowered move, or a whole wall in its path, keeps the island's order",
          "[Routes][Halves]")
{
    for (const std::string route : {"off", "half_loops", "one_crossing"}) {
        INFO(route);
        const auto sliced{slice_mesh(half_height({{"continuous_route", route}}), neck())};
        const Planned planned{sliced->print};
        for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
            const ExtrusionEntityCollection &island{island_of(sliced->print, layer)};
            CHECK(planned.planner.order_of(&island) == nullptr);
            for (const ExtrusionEntity *entity : island.entities)
                CHECK_FALSE(planned.planner.in_halves(entity));
        }
    }
    for (const TriangleMesh &mesh : {make_cylinder(10., 1.), square(), ring_of(10., 8.3)}) {
        const auto sliced{slice_mesh(half_height({{"perimeter_generator", "classic"}}), mesh)};
        const Planned planned{sliced->print};
        for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer)
            for (const ExtrusionEntity *entity : island_of(sliced->print, layer).entities)
                CHECK_FALSE(planned.planner.in_halves(entity));
    }
}

// ---- The order on its own ----

namespace {

ExtrusionLoop loop_of(const ExtrusionRole role, const uint16_t index, const double radius)
{
    Points points;
    for (int i = 0; i <= 36; ++i)
        points.emplace_back(Point::new_scale(radius * std::cos(PI * i / 18), radius * std::sin(PI * i / 18)));
    points.back() = points.front();
    ExtrusionPath path{ExtrusionAttributes{role, ExtrusionFlow{0.08, 0.45f, 0.2f}, index}};
    path.polyline.points = std::move(points);
    return ExtrusionLoop{std::move(path)};
}

} // namespace

TEST_CASE("Routes halves: what is not halved waits for all lowered moves", "[Routes][Halves]")
{
    ExtrusionEntityCollection island;
    island.append(loop_of(ExtrusionRole::SecondInternalPerimeter, 3, 6.));  // 0: halved
    island.append(loop_of(ExtrusionRole::SecondInternalPerimeter, 2, 7.));  // 1: of a wall printed as it is
    island.append(loop_of(ExtrusionRole::FirstInternalPerimeter, 1, 8.));   // 2: in a path
    island.append(loop_of(ExtrusionRole::ExternalPerimeter, 0, 9.));        // 3: in that path
    island.append(loop_of(ExtrusionRole::ExternalPerimeter, 0, 3.));        // 4: an external on its own
    island.append(loop_of(ExtrusionRole::FirstInternalPerimeter, 1, 2.));   // 5: halved
    island.append(loop_of(ExtrusionRole::ExternalPerimeter, 0, 1.));        // 6: the last one
    island.append(loop_of(ExtrusionRole::ExternalPerimeter, 0, 10.));       // 7: of a wall printed as it is
    const auto at = [&island](const std::size_t i) { return static_cast<const ExtrusionEntity *>(island.entities[i]); };

    const std::vector<PrintedLine> order{
        order_of_lines(island.entities, {at(2)}, {at(2), at(3)}, {at(0), at(5)}, {}, {at(1), at(7)}, {at(6)})};
    const std::vector<std::pair<std::size_t, Part>> expected{{0, Part::Lower}, {5, Part::Lower}, {2, Part::Whole},
        {4, Part::Whole}, {5, Part::Upper}, {0, Part::Upper}, {1, Part::Whole}, {7, Part::Whole},
        {6, Part::Whole}};
    REQUIRE(order.size() == expected.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
        INFO("place " << i);
        CHECK(order[i].entity == at(expected[i].first));
        CHECK(order[i].part == expected[i].second);
    }
    // A line which is printed once waits for the lowered moves, with the other externals in the island's order.
    const std::vector<PrintedLine> mixed{
        order_of_lines(island.entities, {at(2)}, {at(2), at(3)}, {at(0)}, {at(5)}, {at(1), at(7)}, {at(6)})};
    const std::vector<std::pair<std::size_t, Part>> of_mixed{{0, Part::Lower}, {2, Part::Whole}, {4, Part::Whole},
        {5, Part::Whole}, {0, Part::Upper}, {1, Part::Whole}, {7, Part::Whole}, {6, Part::Whole}};
    REQUIRE(mixed.size() == of_mixed.size());
    for (std::size_t i = 0; i < mixed.size(); ++i) {
        INFO("place " << i);
        CHECK(mixed[i].entity == at(of_mixed[i].first));
        CHECK(mixed[i].part == of_mixed[i].second);
    }
    // Neither a path nor a half: the island's order.
    CHECK(order_of_lines(island.entities, {}, {}, {}, {at(0)}, {at(1)}, {at(6)}).empty());
}

TEST_CASE("Routes halves: of paths which are too close as little length as possible gives up", "[Routes][Halves]")
{
    // beside[a][b]: path b printed after path a runs beside it.
    const auto pairs = [](const std::size_t count, const std::vector<std::pair<std::size_t, std::size_t>> &both,
                           const std::vector<std::pair<std::size_t, std::size_t>> &one_way = {}) {
        std::vector<std::vector<bool>> beside(count, std::vector<bool>(count, false));
        for (const auto &[a, b] : both)
            beside[a][b] = beside[b][a] = true;
        for (const auto &[a, b] : one_way)
            beside[a][b] = true;
        return beside;
    };
    using Paths = std::vector<std::size_t>;

    const PathChoice apart{choose_paths({10., 20.}, pairs(2, {}))};
    CHECK(apart.given_up.empty());
    CHECK(apart.order == Paths{0, 1});

    CHECK(choose_paths({10., 20.}, pairs(2, {{0, 1}})).given_up == Paths{0});
    CHECK(choose_paths({20., 10.}, pairs(2, {{0, 1}})).given_up == Paths{1});
    // Of equals the later one.
    CHECK(choose_paths({10., 10.}, pairs(2, {{0, 1}})).given_up == Paths{1});
    // Review 031, finding 4: lengths within 1 % count as equal, and the higher rank gives up, whichever of the two
    // is a little longer on this layer.
    CHECK(choose_paths({100., 100.5}, pairs(2, {{0, 1}})).given_up == Paths{1});
    CHECK(choose_paths({100., 100.5}, pairs(2, {{0, 1}}), {1, 0}).given_up == Paths{0});
    CHECK(choose_paths({100.5, 100.}, pairs(2, {{0, 1}}), {1, 0}).given_up == Paths{0});
    CHECK(choose_paths({100., 102.}, pairs(2, {{0, 1}}), {0, 1}).given_up == Paths{0});
    // Not one path more for the sake of a rank.
    CHECK(choose_paths({0.5, 100., 200.}, pairs(3, {{0, 1}, {1, 2}})).given_up == Paths{1});

    // The middle one of three is close to both others.
    CHECK(choose_paths({8., 10., 8.}, pairs(3, {{0, 1}, {1, 2}})).given_up == Paths{1});
    CHECK(choose_paths({8., 20., 8.}, pairs(3, {{0, 1}, {1, 2}})).given_up == Paths{0, 2});

    // Beside each other only when printed in one order: the other order keeps both.
    const PathChoice turned{choose_paths({10., 20.}, pairs(2, {}, {{0, 1}}))};
    CHECK(turned.given_up.empty());
    CHECK(turned.order == Paths{1, 0});
    // Three in a circle: no order.
    CHECK(choose_paths({12., 11., 13.}, pairs(3, {}, {{0, 1}, {1, 2}, {2, 0}})).given_up == Paths{1});

    // Two groups which have nothing to do with each other.
    const PathChoice two{choose_paths({10., 20., 30., 25.}, pairs(4, {{0, 2}, {1, 3}}))};
    CHECK(two.given_up == Paths{0, 1});
    CHECK(two.order == Paths{2, 3});

    // More than are tried in every way: a chain of them still keeps no two neighbours.
    std::vector<std::pair<std::size_t, std::size_t>> chain;
    for (std::size_t i = 0; i + 1 < 20; ++i)
        chain.emplace_back(i, i + 1);
    const PathChoice many{choose_paths(std::vector<double>(20, 10.), pairs(20, chain))};
    CHECK(many.order.size() + many.given_up.size() == 20);
    CHECK(many.given_up.size() <= 13);
    for (std::size_t i = 0; i + 1 < many.order.size(); ++i)
        CHECK(many.order[i + 1] > many.order[i] + 1);
}

TEST_CASE("Routes halves: a half is half the plastic and half the height", "[Routes][Halves]")
{
    const ExtrusionLoop loop{loop_of(ExtrusionRole::FirstInternalPerimeter, 1, 5.)};
    const double whole{loop.paths.front().mm3_per_mm()};
    for (const Part part : {Part::Lower, Part::Upper}) {
        GCode::SmoothPath path{{loop.paths.front().attributes(), {{{0, 0}}, {{scaled(1.), 0}}}}};
        to_half(path, part);
        const ExtrusionAttributes &half{path.front().path_attributes};
        CHECK(half.mm3_per_mm == Approx(whole / 2.));
        CHECK(half.height == Approx(0.1));
        CHECK(half.mm3_per_mm == Approx(half.height * (half.width - half.height * (1. - 0.25 * PI))));
        CHECK(half.role == ExtrusionRole::FirstInternalPerimeter);
        for (const Geometry::ArcWelder::Segment &segment : path.front().path)
            CHECK(segment.height_fraction == (part == Part::Lower ? 0.f : 1.f));
    }
}

// STEP-46: the seam is in a neck which has no second internal. The steps between the internals move out of it into
// one of the squares, back in the lower half and on in the upper one; the seam stays.
TEST_CASE("Routes halves: steps between inner lines move out of a neck", "[Routes][Halves]")
{
    const double half{0.9};
    const TriangleMesh shape{prism({{-23., -10.}, {-8., -10.}, {-8., -half}, {8., -half}, {8., -10.}, {23., -10.},
        {23., 10.}, {8., 10.}, {8., half}, {0.2, half}, {-0.2, half}, {-8., half}, {-8., 10.}, {-23., 10.}})};
    const auto sliced{painted(half_height(), shape, {0., half}, {0.15, 0.1})};
    const Planned planned{sliced->print};
    const Report &report{only_report(planned.planner, planned.planner.reports().begin()->first)};
    const std::size_t layers{sliced->print.objects().front()->layers().size() - 1};
    CHECK(report.moved_inner.layers == layers);
    CHECK(report.moved_seam.layers == 0);
    CHECK(report.moved_inner.mm > 3.); // at least to the end of the neck
    for (std::size_t layer = 1; layer <= layers; ++layer) {
        INFO("layer " << layer);
        const Route *route{route_of(sliced->print, planned.planner, layer)};
        REQUIRE(route != nullptr);
        CHECK(route->members.size() == 3);
        CHECK(route->moved.seam == 0.);
    }
    check_all_printed(*sliced, *painted(half_height({{"continuous_route", "off"}}), shape, {0., half}, {0.15, 0.1}));
    check_no_low_travel(sliced->gcode);
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode)))
        if (layer > 0)
            check_nothing_high_before_low(runs);
}

// ---- Review 031, finding 1: areas of one object with different perimeter settings ----

namespace {

// `mesh` with a modifier over everything beyond x = `from`, measured from its middle.
std::unique_ptr<Sliced> with_modifier(const DynamicPrintConfig &config, TriangleMesh mesh, const double from,
    const Items &items)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    ModelObject &object{*sliced->model.objects.front()};
    const BoundingBoxf3 box{object.raw_mesh_bounding_box()};
    const double start{box.center().x() + from};
    TriangleMesh modifier{make_cube(box.max.x() - start + 1., box.size().y() + 2., box.size().z() + 2.)};
    modifier.translate(float(start), float(box.min.y() - 1.), float(box.min.z() - 1.));
    ModelVolume *volume{object.add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER)};
    for (const auto &[key, value] : items)
        volume->config.set_deserialize_strict(key, value);
    sliced->print.apply(sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

// Its rear peak is in the middle: a border there goes through the seams of both sides.
TriangleMesh house() { return prism({{-10., -10.}, {10., -10.}, {10., 6.}, {0., 10.}, {-10., 6.}}); }

// The layers with a path which is lowered.
std::size_t lowered_layers(const Sliced &sliced)
{
    std::set<int> result;
    for (const Run &run : runs_of(sliced.gcode))
        if (run.layer > 0 && run.low < -0.001 && run.high > -0.001)
            result.insert(run.layer);
    return result.size();
}

} // namespace

TEST_CASE("Routes halves: areas with other perimeter settings which touch are not rubbed", "[Routes][Halves][Areas]")
{
    // Each has walls of its own, which touch all along the border.
    const std::vector<Items> areas{
        {{"perimeters", "2"}}, {{"perimeters", "5"}}, {{"perimeter_speed", "20"}},
        {{"perimeters", "2"}, {"continuous_route", "off"}},
        {{"perimeters", "2"}, {"continuous_route", "half_loops"}},
        {{"perimeters", "2"}, {"continuous_route", "half_height_half_loops"}},
        {{"perimeters", "0"}}};
    for (const std::string generator : {"classic", "arachne"})
        for (const std::string seam : {"rear", "aligned", "nearest"})
            for (const Items &area : areas) {
                INFO(generator << ", seam " << seam << ", " << area.front().first << " " << area.front().second << ", "
                               << area.back().second);
                const Items items{{"perimeter_generator", generator}, {"seam_position", seam}, {"fill_density", "30%"}};
                Items items_off{items}, area_off{area};
                items_off.emplace_back("continuous_route", "off");
                // The openings of Half loops take a little plastic on their own.
                if (area.back().second != "half_loops")
                    area_off.emplace_back("continuous_route", "off");
                const auto sliced{with_modifier(half_height(items), house(), 0., area)};
                const auto off{with_modifier(half_height(items_off), house(), 0., area_off)};
                CHECK(rubbing_moves(sliced->gcode) == 0);
                check_all_printed(*sliced, *off);
                CHECK(lowered_layers(*sliced) == sliced->print.objects().front()->layers().size() - 1);
            }
}

// The speed of a line is that of its own area, also where two areas share one order.
TEST_CASE("Routes halves: lines in a shared order keep the settings of their area", "[Routes][Halves][Areas]")
{
    const auto sliced{with_modifier(half_height({{"seam_position", "rear"}}), house(), 0.,
        {{"continuous_route", "off"}, {"external_perimeter_speed", "17"}, {"first_internal_perimeter_speed", "18"},
            {"second_internal_perimeter_speed", "19"}})};
    const Planned planned{sliced->print};
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer) {
        INFO("layer " << layer);
        const std::vector<PrintedLine> *shared{nullptr};
        for (const LayerRegion *region : sliced->print.objects().front()->layers()[layer]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities) {
                const auto *order{planned.planner.order_of(dynamic_cast<const ExtrusionEntityCollection *>(entity))};
                REQUIRE(order != nullptr);
                CHECK((shared == nullptr || shared == order));
                shared = order;
            }
    }
    std::set<int> speeds;
    for (const auto &[layer, runs] : by_layer(runs_of(sliced->gcode)))
        for (const Run &run : runs)
            if (layer > 0)
                speeds.insert(int(std::lround(run.fastest / 60.)));
    // Beside it, a path has the speeds of its own lines, up to 40 mm/s for the second internal.
    CHECK(speeds == std::set<int>{17, 18, 19, 40});
}

TEST_CASE("Routes halves: beside an area of another extruder nothing is lowered", "[Routes][Halves][Areas]")
{
    DynamicPrintConfig config{half_height({{"seam_position", "rear"}})};
    config.set_num_extruders(2);
    for (const char *key : {"nozzle_diameter", "filament_diameter", "temperature", "first_layer_temperature",
             "nozzle_flat_diameter"}) {
        const std::string one{config.opt_serialize(key)};
        config.set_deserialize_strict(key, one.substr(0, one.find(',')) + "," + one.substr(0, one.find(',')));
    }
    // The border is at the seam, in the middle of the rear: the ramp of a path is beside it.
    const Items second{{"perimeter_extruder", "2"}, {"infill_extruder", "2"}, {"solid_infill_extruder", "2"}};
    const auto sliced{with_modifier(config, house(), 0., second)};
    CHECK(rubbing_moves(sliced->gcode) == 0);
    const Planned planned{sliced->print};
    const Report &report{only_report(planned.planner, planned.planner.reports().begin()->first)};
    CHECK(report.too_close_layers == 0);
    CHECK(report.other_extruder_layers == sliced->print.objects().front()->layers().size() - 1);
    CHECK(Test::contains(warning_text("A", report, {ContinuousRoute::HalfHeight}),
        "an area which another extruder prints comes too close to the lowered nozzle"));
}

// The outer line of a wall which never had a path starts no scarf beside the finished path of another wall.
TEST_CASE("Routes halves: no scarf starts low beside the finished path of another wall", "[Routes][Halves][Areas]")
{
    const Items scarf{{"seam_position", "rear"}, {"scarf_seam_placement", "everywhere"},
        {"scarf_seam_only_on_smooth", "0"}, {"scarf_seam_on_inner_perimeters", "0"}, {"scarf_seam_length", "5"}};
    Items scarf_off{scarf};
    scarf_off.emplace_back("continuous_route", "off");
    const auto climbs = [](const std::vector<Run> &runs) {
        return std::count_if(runs.begin(), runs.end(), [](const Run &run) {
            return run.type == "External perimeter" && run.high - run.low > 0.05;
        });
    };
    // A wall of two outer lines inside a wall with a path: the parts nearly touch.
    const TriangleMesh rings{two_rings(11.7, 10., 9.85, 8.99)};
    const auto sliced{slice_mesh(half_height(scarf), rings)};
    const auto off{slice_mesh(half_height(scarf_off), rings)};
    const Planned planned{sliced->print};
    const auto normal{by_layer(runs_of(off->gcode))};
    for (int layer = 1; layer < 5; ++layer) {
        INFO("layer " << layer);
        CHECK(climbs(normal.at(layer)) > 0);
        std::size_t beside{0};
        for (const LayerRegion *region : sliced->print.objects().front()->layers()[layer]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection &>(*entity).entities)
                    if (std::abs(unscaled(line->length()) - 2. * PI * 9.625) < 0.5) {
                        ++beside;
                        CHECK(planned.planner.find(line) == nullptr);
                        CHECK(planned.planner.takes_no_scarf(line));
                    }
        CHECK(beside == 1);
    }
    CHECK(rubbing_moves(sliced->gcode) == 0);

    // An area of one outer line, without a route, beside the walls of the other.
    const auto areas{with_modifier(half_height(scarf), house(), 0.,
        {{"perimeters", "1"}, {"continuous_route", "off"}})};
    CHECK(lowered_layers(*areas) == 4);
    CHECK(rubbing_moves(areas->gcode) == 0);
}

// ---- Review 032 ----

namespace {

const Items scarf_everywhere{{"scarf_seam_placement", "everywhere"}, {"scarf_seam_only_on_smooth", "0"},
    {"scarf_seam_on_inner_perimeters", "0"}, {"scarf_seam_length", "5"}};

Items with(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// A closed inner line of 2 mm along y and the spacing of the lines across, its middle at `x` on the x axis.
ExtrusionLoop small_loop_at(const double x, const double across, const ExtrusionPath &like)
{
    ExtrusionPath path{like};
    path.polyline.points.clear();
    for (const Vec2d &corner : {Vec2d{-1., -1.}, Vec2d{1., -1.}, Vec2d{1., 1.}, Vec2d{-1., 1.}, Vec2d{-1., -1.}})
        path.polyline.points.emplace_back(Point::new_scale(x + corner.x() * across / 2., corner.y()));
    return ExtrusionLoop{path};
}

} // namespace

// Finding 1: with the Nearest seam a line in no path starts where the nozzle comes from, which the plan cannot know.
TEST_CASE("Routes halves: no scarf of the nearest seam starts low beside a finished path", "[Routes][Halves][Areas]")
{
    const auto config{
        half_height(with(scarf_everywhere, {{"seam_position", "nearest"}, {"internal_seam_offset", "0"}}))};
    std::size_t scarfs{0};
    for (int angle = 0; angle < 360; angle += 30) {
        INFO("contact at " << angle << " degrees");
        // A wall of two outer lines, which comes close to the wall with the path at one side only.
        const auto parts = [angle](const double radius, const double shift) {
            TriangleMesh small{ring_of(radius, radius - 0.86)};
            small.translate(float(shift * std::cos(angle * PI / 180.)), float(shift * std::sin(angle * PI / 180.)), 0.f);
            TriangleMesh result{ring_of(11.7, 10.)};
            result.merge(small);
            return result;
        };
        const auto close{slice_mesh(config, parts(9., 0.85))};
        CHECK(lowered_layers(*close) == 4);
        // Beside its own second line a scarf starts low in any print: only the wall with the path counts.
        CHECK(rubbing_moves(close->gcode, [](const Vec2d &from) { return (from - Vec2d{100., 100.}).norm() > 9.95; }) == 0);
        // Far from the path it keeps its scarf.
        for (const Run &run : runs_of(slice_mesh(config, parts(6., 2.))->gcode))
            scarfs += run.layer > 0 && run.type == "External perimeter" && run.high - run.low > 0.15;
    }
    CHECK(scarfs > 0);
}

namespace {

// A print which is sliced, but not exported: the lines of its layers can be changed before that.
std::unique_ptr<Sliced> only_processed(const DynamicPrintConfig &config, TriangleMesh mesh)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    sliced->print.set_status_silent();
    sliced->print.process();
    return sliced;
}

} // namespace

// Finding 2: each of the loops is beside one path only, but they are beside each other.
TEST_CASE("Routes halves: two small loops beside each other are not joined to two paths", "[Routes][Halves][Join]")
{
    for (const std::string how : {"u_turn", "crossing", "crossing_half"})
        for (const bool apart : {false, true}) {
            INFO(how << (apart ? ", apart" : ", beside each other"));
            const auto sliced{only_processed(
                half_height({{"continuous_route_small_loops", how}, {"gap_fill_enabled", "0"}, {"seam_position", "rear"}}),
                ring_of(20., 15.867))};
            // The slicer makes no such lines: they are put between the third line of each wall.
            std::vector<std::pair<const ExtrusionEntity *, const ExtrusionEntity *>> loops;
            const auto layers{sliced->print.objects().front()->layers()};
            for (std::size_t i = 1; i < layers.size(); ++i) {
                auto &island{const_cast<ExtrusionEntityCollection &>(island_of(sliced->print, i))};
                double outer{0.}, inner{100.};
                const ExtrusionPath *like{nullptr};
                for (const ExtrusionEntity *line : island.entities)
                    if (const double radius{unscaled(line->length()) / 2. / PI}; index_of(*line) == 2) {
                        like = &dynamic_cast<const ExtrusionLoop &>(*line).paths.front();
                        (radius > 18. ? outer : inner) = radius;
                    }
                REQUIRE(like != nullptr);
                REQUIRE(outer - inner == Approx(2.05).margin(0.1));
                const double step{(outer - inner) / 5.};
                island.append(small_loop_at(outer - 1.5 * step, step, *like));
                const ExtrusionEntity *first{island.entities.back()};
                island.append(small_loop_at((apart ? -1. : 1.) * (inner + 1.5 * step), step, *like));
                loops.emplace_back(first, island.entities.back());
            }
            const Planned planned{sliced->print};
            for (std::size_t i = 1; i < layers.size(); ++i) {
                INFO("layer " << i);
                CHECK(paths_on(sliced->print, planned.planner, i).size() == 2);
                const auto &[first, second]{loops[i - 1]};
                CHECK((planned.planner.find(first) != nullptr) + (planned.planner.find(second) != nullptr) ==
                    (apart ? 2 : 1));
            }
            const Report &report{only_report(planned.planner, sliced->print.objects().front())};
            CHECK(report.joined_loops == (layers.size() - 1) * (apart ? 2 : 1));
            CHECK(report.unjoined.count(LoopIssue::NotBeside) == (apart ? 0 : 1));
            CHECK(rubbing_moves(Test::gcode(sliced->print)) == 0);
        }
}

// A joined loop runs at its own speed; the overhang speed slows it there and does not keep it out.
TEST_CASE("Routes halves: dynamic overhang speed does not keep a small loop out of the path", "[Routes][Halves][Join]")
{
    for (const bool overhangs : {false, true}) {
        INFO((overhangs ? "overhang" : "supported"));
        // The overhang speed is below that of a small perimeter.
        const auto sliced{only_processed(half_height({{"continuous_route_small_loops", "u_turn"}, {"gap_fill_enabled", "0"},
            {"seam_position", "rear"}, {"small_perimeter_speed", "10"}, {"enable_dynamic_overhang_speeds", "1"},
            {"overhang_speed_0", "5"}, {"overhang_speed_1", "5"}, {"overhang_speed_2", "5"},
            {"overhang_speed_3", "5"}}), ring_of(20., 15.867))};
        auto &island{const_cast<ExtrusionEntityCollection &>(island_of(sliced->print, 2))};
        double outer{0.};
        const ExtrusionPath *like{nullptr};
        for (const ExtrusionEntity *line : island.entities)
            if (const double radius{unscaled(line->length()) / 2. / PI}; index_of(*line) == 2 && radius > outer) {
                outer = radius;
                like = &dynamic_cast<const ExtrusionLoop &>(*line).paths.front();
            }
        REQUIRE(like != nullptr);
        ExtrusionLoop loop{small_loop_at(outer - 0.615, 0.41, *like)};
        const float distance{overhangs ? 0.3f : 0.f};
        ExtrusionAttributes attributes{like->attributes()};
        attributes.overhang_attributes = OverhangAttributes{distance, distance, 0.f};
        const Polyline line{loop.paths.front().polyline};
        loop.paths = {ExtrusionPath{line, attributes}};
        island.append(loop);
        const Planned planned{sliced->print};
        CHECK(planned.planner.find(island.entities.back()) != nullptr);
        const Report &report{only_report(planned.planner, sliced->print.objects().front())};
        CHECK(report.unjoined.count(LoopIssue::Overhang) == 0);
        // Only the small loop has the overhang speed, else that of a small perimeter; the path goes on at its own.
        std::set<double> speeds;
        double z{0.};
        GCodeReader reader;
        reader.parse_buffer(Test::gcode(sliced->print), [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
            z = line.new_Z(self);
            if (line.extruding(self) && line.dist_XY(self) > 0. && z > 0.41 && z < 0.61)
                speeds.insert(std::round(line.new_F(self) / 60.));
        });
        CHECK((speeds.count(5.) != 0) == overhangs);
        CHECK((speeds.count(10.) != 0) == !overhangs);
        CHECK(*speeds.rbegin() > 20.);
    }
}

// Finding 5: the outer line of a wall which gave up its path is finished before the lines of other walls.
TEST_CASE("Routes halves: no scarf starts low beside a wall which gave up its path", "[Routes][Halves][Areas]")
{
    // The wall of the hole gives up, as it touches the other one. In the hole is a wall of two outer lines, near the
    // outer line of the first, but not near its lines in halves.
    TriangleMesh mesh{eccentric(15., 11.4, 1.)};
    TriangleMesh ring{ring_of(11.25, 10.39)};
    ring.translate(0.f, 1.f, 0.f);
    mesh.merge(ring);
    const auto sliced{slice_mesh(
        half_height(with(scarf_everywhere, {{"seam_position", "rear"}, {"perimeter_generator", "arachne"}})), mesh)};
    const Planned planned{sliced->print};
    const auto layers{sliced->print.objects().front()->layers()};
    CHECK(only_report(planned.planner, sliced->print.objects().front()).touching_layers == layers.size() - 1);
    for (std::size_t layer = 1; layer < layers.size(); ++layer) {
        INFO("layer " << layer);
        std::size_t beside{0};
        for (const LayerRegion *region : layers[layer]->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection &>(*entity).entities)
                    if (std::abs(unscaled(line->length()) - 2. * PI * 11.025) < 0.5) {
                        ++beside;
                        CHECK(planned.planner.find(line) == nullptr);
                        CHECK(planned.planner.takes_no_scarf(line));
                    }
        CHECK(beside == 1);
    }
    CHECK(rubbing_moves(sliced->gcode, [](const Vec2d &from) { return (from - Vec2d{100., 101.}).norm() > 11.4; }) == 0);
}

namespace {

// Two squares joined by a neck of 2.1 mm, which the third loop does not pass, the right one shallower: the rear seam
// is on the left one. From 1 mm of height on the right one is `wider` on its right. In the last layer below that
// step a slot of `size` mm lies `slot` mm from the least corner of the part.
std::unique_ptr<Sliced> neck_over_a_slot(const DynamicPrintConfig &config, const double wider, const Vec2d &slot,
    const Vec2d &size)
{
    const auto half = [](const double right) {
        return prism({{-23., -10.}, {-3., -10.}, {-3., -1.05}, {3., -1.05}, {3., -10.}, {right, -10.}, {right, 8.},
            {3., 8.}, {3., 1.05}, {-3., 1.05}, {-3., 10.}, {-23., 10.}});
    };
    TriangleMesh mesh{half(23.)};
    TriangleMesh upper{half(23. + wider)};
    upper.translate(0.f, 0.f, 1.f);
    mesh.merge(upper);

    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print({mesh}, sliced->print, sliced->model, sliced->config);
    ModelObject &object{*sliced->model.objects.front()};
    const Vec3d least{object.raw_mesh_bounding_box().min};
    TriangleMesh cut{make_cube(size.x(), size.y(), 0.2)};
    cut.translate(float(least.x() + slot.x()), float(least.y() + slot.y()), float(least.z() + 0.8));
    object.add_volume(std::move(cut), ModelVolumeType::NEGATIVE_VOLUME);
    sliced->print.apply(sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

// mm of a line of which the centre is farther than `allowed` times its width outside the layer below; below 0: less
// far inside than that.
double off_the_layer_below(const Layer &layer, const ExtrusionEntity &line, const double allowed)
{
    const AABBTreeLines::LinesDistancer<Linef> below{to_unscaled_linesf(layer.lower_layer->lslices)};
    double result{0.};
    for (const ExtrusionPath *path : paths_of(line))
        for (const Line &segment : path->polyline.lines()) {
            const Vec2d from{unscaled(segment.a)}, along{unscaled(segment.b) - from};
            const int steps{std::max(1, int(std::ceil(along.norm() / 0.2)))};
            for (int step = 0; step < steps; ++step)
                if (below.distance_from_lines<true>(Vec2d{from + along * ((step + .5) / steps)}) >
                    allowed * path->width())
                    result += along.norm() / steps;
        }
    return result;
}

// mm of the extrusions of one layer which run along this line: below the height of the layer, and at it.
std::pair<double, double> printed_along(const Sliced &sliced, const int layer, const ExtrusionEntity &line)
{
    const Vec2d shift{unscaled(sliced.print.objects().front()->instances().front().shift)};
    Linesf of_line;
    for (const ExtrusionPath *path : paths_of(line))
        for (const Line &segment : path->polyline.lines())
            of_line.emplace_back(unscaled(segment.a) + shift, unscaled(segment.b) + shift);
    const AABBTreeLines::LinesDistancer<Linef> distancer{std::move(of_line)};

    std::pair<double, double> result{0., 0.};
    double layer_z{0.};
    GcodeLine before;
    for (const GcodeLine &move : parse(sliced.gcode)) {
        if (move.text.rfind(";Z:", 0) == 0)
            layer_z = std::stod(move.text.substr(3));
        if (move.layer == layer && move.kind == MoveKind::Extrusion) {
            const Vec2d from{before.x, before.y}, along{Vec2d{move.x, move.y} - from};
            const int steps{std::max(1, int(std::ceil(along.norm() / 0.05)))};
            for (int step = 0; step < steps; ++step) {
                const double at{(step + .5) / steps};
                if (std::abs(distancer.distance_from_lines<false>(Vec2d{from + along * at})) < 0.1)
                    (before.z + (move.z - before.z) * at < layer_z - 0.001 ? result.first : result.second) +=
                        along.norm() / steps;
            }
        }
        before = move;
    }
    return result;
}

} // namespace

// STEP-13. Where an outer line hangs out by more than half the inner lines of its wall must rest fully on the layer
// below. One which does not and is in no path is not laid in halves, its lower half over air.
TEST_CASE("Routes halves: beside a hanging outer line no inner line is laid low over air", "[Routes][Halves]")
{
    constexpr int layer{5}; // the first above the step
    struct Case
    {
        const char *what;
        Vec2d slot, size;
    };
    for (const Case &asked : {
             // The third loop beside the seam: the path would take it, and leaves it out as it does not rest.
             Case{"left out of the path", {0.88, 3.}, {0.4, 6.}},
             // The third loop of the other square: no path is asked about it.
             Case{"never asked", {31., 0.88}, {6., 0.4}}})
        for (const std::string generator : {"classic", "arachne"})
            for (const std::string route : {"half_height", "half_height_half_loops"}) {
                INFO(asked.what << ", " << generator << ", " << route);
                const DynamicPrintConfig config{half_height(
                    {{"continuous_route", route}, {"perimeter_generator", generator}, {"seam_position", "rear"}})};
                // The third loops of a slice over the slot and of one which rests.
                const auto third_loops = [](const Sliced &sliced) {
                    std::pair<std::vector<const ExtrusionEntity *>, std::vector<const ExtrusionEntity *>> result;
                    const Layer &of_object{*sliced.print.objects().front()->layers()[layer]};
                    for (const ExtrusionEntity *line : island_of(sliced.print, layer).entities)
                        if (index_of(*line) == 2)
                            (off_the_layer_below(of_object, *line, -.5) > 1. ? result.first : result.second)
                                .push_back(line);
                    return result;
                };
                const auto hangs = [](const Sliced &sliced) {
                    const Layer &of_object{*sliced.print.objects().front()->layers()[layer]};
                    const auto &lines{island_of(sliced.print, layer).entities};
                    return std::any_of(lines.begin(), lines.end(), [&of_object](const ExtrusionEntity *line) {
                        return index_of(*line) == 0 && off_the_layer_below(of_object, *line, 0.) > 1.;
                    });
                };

                const auto sliced{neck_over_a_slot(config, 0.29, asked.slot, asked.size)};
                REQUIRE(hangs(*sliced));
                const auto [over, resting]{third_loops(*sliced)};
                REQUIRE(over.size() == 1);
                REQUIRE_FALSE(resting.empty()); // Arachne has a second piece in the neck
                const Planned planned{sliced->print};
                REQUIRE(route_of(sliced->print, planned.planner, layer) != nullptr);
                CHECK(planned.planner.find(over.front()) == nullptr);
                CHECK_FALSE(planned.planner.in_halves(over.front()));
                const auto [low, full]{printed_along(*sliced, layer, *over.front())};
                CHECK(low < 0.2); // Arachne's piece along the neck ends on it
                CHECK(full == Approx(unscaled(over.front()->length())).epsilon(0.02));
                // Those which rest are printed as before: in the path, or in halves beside it.
                for (const ExtrusionEntity *line : resting)
                    CHECK((planned.planner.find(line) != nullptr || planned.planner.in_halves(line)));
                CHECK(rubbing_moves(sliced->gcode) == 0);

                // Where no outer line hangs out nothing of this changes.
                const auto level{neck_over_a_slot(config, 0., asked.slot, asked.size)};
                REQUIRE_FALSE(hangs(*level));
                const auto [over_level, resting_level]{third_loops(*level)};
                REQUIRE(over_level.size() == 1);
                const Planned as_before{level->print};
                CHECK((as_before.planner.find(over_level.front()) != nullptr ||
                       as_before.planner.in_halves(over_level.front())));
            }
}

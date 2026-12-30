// Combining of internal perimeters: what was selected and did not combine is recorded and told.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "libslic3r/GCode/SettingsWarnings.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using Catch::Approx;

namespace {

using Items  = std::vector<std::pair<std::string, std::string>>;
using Reason = CombineReport::Reason;

// The ring whose wall gets two narrow middle lines at 0.2 mm and one wide middle line at 0.15 mm, as the pot's: at
// 0.2 mm the two are 0.36 to 0.37 mm wide.
constexpr double kWall = 1.50;

// A round wall `wall` mm thick with an outer radius of 15 + `grow` mm, from z0 to z1.
TriangleMesh ring(const double z0, const double z1, const double grow = 0., const double wall = kWall)
{
    constexpr int      N = 180;
    std::vector<Vec3f> v;
    std::vector<Vec3i> f;
    const double       r_out = 15. + grow, r_in = r_out - wall;
    // Per angle: outer bottom, outer top, inner bottom, inner top.
    for (int i = 0; i < N; ++i) {
        const double a = 2. * PI * i / N;
        for (const double r : {r_out, r_in})
            for (const double z : {z0, z1})
                v.emplace_back(float(r * std::cos(a)), float(r * std::sin(a)), float(z));
    }
    for (int i = 0; i < N; ++i) {
        const int a = 4 * i, b = 4 * ((i + 1) % N);
        // outer and inner side, top and bottom face
        f.emplace_back(a, b, b + 1);
        f.emplace_back(a, b + 1, a + 1);
        f.emplace_back(a + 2, b + 3, b + 2);
        f.emplace_back(a + 2, a + 3, b + 3);
        f.emplace_back(a + 1, b + 1, b + 3);
        f.emplace_back(a + 1, b + 3, a + 3);
        f.emplace_back(a, b + 2, b);
        f.emplace_back(a, a + 2, b + 2);
    }
    return TriangleMesh(std::move(v), std::move(f));
}

// Loft of a convex polygon at z = 0 shrunk towards its centre by `top_scale` at `height`, and two of them as a plus
// sign of thin arms, as in the "atomic fragments" case of test_perimeters.cpp.
TriangleMesh polygon_loft(const std::vector<Vec2f> &poly, const float top_scale, const float height)
{
    const int n = int(poly.size());
    Vec2f     c(0.f, 0.f);
    for (const Vec2f &p : poly)
        c += p / float(n);
    std::vector<Vec3f> v;
    for (const Vec2f &p : poly)
        v.emplace_back(p.x(), p.y(), 0.f);
    for (const Vec2f &p : poly) {
        const Vec2f q = c + (p - c) * top_scale;
        v.emplace_back(q.x(), q.y(), height);
    }
    std::vector<Vec3i> f;
    for (int i = 1; i + 1 < n; ++i) {
        f.emplace_back(0, i + 1, i);
        f.emplace_back(n, n + i, n + i + 1);
    }
    for (int i = 0; i < n; ++i) {
        const int a = i, b = (i + 1) % n;
        f.emplace_back(a, b, b + n);
        f.emplace_back(a, b + n, a + n);
    }
    return TriangleMesh(std::move(v), std::move(f));
}

TriangleMesh plus_sign(const float len, const float w, const float top_scale, const float h)
{
    TriangleMesh a = polygon_loft({Vec2f(-len, -w), Vec2f(len, -w), Vec2f(len, w), Vec2f(-len, w)}, top_scale, h);
    TriangleMesh b = polygon_loft({Vec2f(-w, -len), Vec2f(w, -len), Vec2f(w, len), Vec2f(-w, len)}, top_scale, h);
    a.merge(b);
    return a;
}

// A prism of `shape` (mm after unscaling) from z0 to z1.
TriangleMesh prism(const ExPolygon &shape, const double z0, const double z1)
{
    indexed_triangle_set its = wall_strip(shape.contour, z0, z1);
    for (const Polygon &hole : shape.holes)
        its_merge(its, wall_strip(hole, z0, z1));
    for (const auto &[z, flip] : {std::pair<double, bool>{z0, NORMALS_DOWN}, std::pair<double, bool>{z1, NORMALS_UP}}) {
        const std::vector<Vec3d> triangles = triangulate_expolygon_3d(shape, z, flip);
        for (size_t i = 0; i + 2 < triangles.size(); i += 3) {
            const int first = int(its.vertices.size());
            for (size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(triangles[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge_vertices(its);
    return TriangleMesh(std::move(its));
}

// A rectangle, counterclockwise.
Polygon rectangle(const double x0, const double y0, const double x1, const double y1)
{
    return Polygon{Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1)};
}

// A rectangle with rectangular holes.
ExPolygon plate(Polygon contour, Polygons holes)
{
    for (Polygon &hole : holes)
        hole.make_clockwise();
    ExPolygon result;
    result.contour = std::move(contour);
    result.holes   = std::move(holes);
    return result;
}

// A square frame of 30 mm with a wall of 1.45 mm: its four middle lines end on the loops of its corners.
TriangleMesh short_frame(const double height)
{
    return prism(plate(rectangle(-15., -15., 15., 15.), {rectangle(-13.55, -13.55, 13.55, 13.55)}), 0., height);
}

// The frame with its right side `move` further out in the upper half.
TriangleMesh frame_with_moved_side(const double move, const double height)
{
    TriangleMesh mesh = short_frame(height / 2.);
    mesh.merge(prism(plate(rectangle(-15., -15., 15. + move, 15.), {rectangle(-13.55, -13.55, 13.55 + move, 13.55)}),
                     height / 2., height));
    return mesh;
}

// Arachne walls, the first internal perimeter combined every 2 layers, the second not.
DynamicPrintConfig config(const double lh, const Items &items = {})
{
    DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config_with({
        {"skirts", 0},
        {"perimeters", 3},
        {"layer_height", lh},
        {"first_layer_height", lh},
        {"perimeter_extrusion_width", 0.45},
        {"external_perimeter_extrusion_width", 0.45},
        {"perimeter_generator", "arachne"},
        {"first_internal_perimeter_every_layers", 2},
        {"second_internal_perimeter_every_layers", 1},
        {"combine_perimeters_method", "loop_tolerant"},
        {"fill_density", "5%"},
        {"cooling", "0"},
        {"first_layer_speed", "100%"}
    });
    for (const auto &[key, value] : items)
        cfg.set_deserialize_strict(key, value);
    return cfg;
}

struct Sliced
{
    Model model;
    Print print;

    const CombineReport::Role &first() const { return print.objects().front()->combine_report().roles[0]; }
    const CombineReport::Role &second() const { return print.objects().front()->combine_report().roles[1]; }
    size_t layer_count() const { return print.objects().front()->layers().size(); }
    std::vector<std::string> warnings() const { return GCode::settings_warnings(print, {}, {}, {}); }
};

std::unique_ptr<Sliced> slice(const TriangleMesh &mesh, const DynamicPrintConfig &cfg, const bool record = true)
{
    auto sliced = std::make_unique<Sliced>();
    Test::init_print(std::vector<TriangleMesh>{mesh}, sliced->print, sliced->model, cfg);
    sliced->print.get_object(0)->set_combine_reasons_recorded(record);
    sliced->print.set_status_silent();
    sliced->print.process();
    return sliced;
}

bool has(const std::string &text, const std::string &part) { return text.find(part) != std::string::npos; }

// The warnings which contain `part`.
std::vector<std::string> with(const std::vector<std::string> &warnings, const std::string &part)
{
    std::vector<std::string> result;
    std::copy_if(warnings.begin(), warnings.end(), std::back_inserter(result),
                 [&part](const std::string &warning) { return has(warning, part); });
    return result;
}

// Height, width and role of every path of every wall of a layer, and its length.
std::vector<std::tuple<size_t, double, double, double, bool>> walls_of(const Print &print)
{
    std::vector<std::tuple<size_t, double, double, double, bool>> result;
    const auto &layers = print.objects().front()->layers();
    for (size_t i = 0; i < layers.size(); ++i)
        for (const LayerRegion *region : layers[i]->regions()) {
            const ExtrusionEntityCollection flat = region->perimeters().flatten();
            for (const ExtrusionEntity *entity : flat.entities) {
                const ExtrusionPaths *paths = nullptr;
                if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    paths = &loop->paths;
                else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(entity))
                    paths = &multi->paths;
                if (paths != nullptr)
                    for (const ExtrusionPath &path : *paths)
                        result.emplace_back(i, path.height(), path.width(), path.length(),
                                            path.role().is_first_internal_perimeter());
            }
        }
    return result;
}

// The first internal lines of one layer, and how many of them can be `height` tall.
std::pair<size_t, size_t> first_internal_lines(const Sliced &sliced, const size_t layer_idx, const double height)
{
    std::pair<size_t, size_t> result{0, 0};
    for (const auto &[layer, h, width, length, first] : walls_of(sliced.print))
        if (layer == layer_idx && first) {
            ++result.first;
            const double spacing = width - h * (1. - 0.25 * PI);
            result.second += height <= 0.95 * 4. * spacing / PI;
        }
    return result;
}

// The number of lines of the ring: its walls are loops of one path each where their width is constant.
size_t first_internal_walls(const Sliced &sliced, const size_t layer_idx)
{
    size_t walls = 0;
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer_idx]->regions()) {
        const ExtrusionEntityCollection flat = region->perimeters().flatten();
        for (const ExtrusionEntity *entity : flat.entities)
            walls += entity->role().is_first_internal_perimeter();
    }
    return walls;
}

} // namespace

TEST_CASE("Combine report: the ring has two narrow middle lines at 0.2 mm and one wide one at 0.15 mm",
          "[Perimeters][CombineReport]")
{
    const Items off{{"first_internal_perimeter_every_layers", "1"}};
    const auto  thick = slice(ring(0., 2.), config(0.2, off));
    CHECK(first_internal_walls(*thick, 3) == 2);
    CHECK(first_internal_lines(*thick, 3, 0.4).second == 0);
    const auto thin = slice(ring(0., 1.95), config(0.15, off));
    CHECK(first_internal_walls(*thin, 3) == 1);
    const auto [paths, fitting]{first_internal_lines(*thin, 3, 0.3)};
    CHECK(paths > 0);
    CHECK(fitting == paths);
}

TEST_CASE("Combine report: lines too narrow for the combined height", "[Perimeters][CombineReport]")
{
    // 31 layers: the first one, and 15 groups of two.
    const auto s = slice(ring(0., 6.2), config(0.2));
    REQUIRE(s->layer_count() == 31);
    const CombineReport::Role &role = s->first();
    CHECK(role.walls == 60);
    CHECK(role.layers == 30);
    CHECK(role.first_z == Approx(0.4));
    CHECK(role.of(Reason::TooNarrow) == 60);
    CHECK(role.of(Reason::NotRecorded) == 0);
    CHECK(role.length > 0.);
    CHECK(role.uncombined_length == Approx(role.length));
    CHECK(role.height_min == Approx(0.4));
    CHECK(role.height_max == Approx(0.4));
    // 0.4 * pi / (0.95 * 4) + 0.2 * (1 - pi / 4)
    CHECK(role.need_min == Approx(0.3736).margin(0.0001));
    CHECK(role.need_max == Approx(0.3736).margin(0.0001));
    CHECK(role.narrowest > 0.32);
    CHECK(role.narrowest < role.need_min);
    CHECK(s->second().walls == 0);

    const std::vector<std::string> warnings = with(s->warnings(), "not combined");
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "First internal perimeter: 100 % of the length not combined over layers (60 wall(s), "
                                "on 30 layer(s), first at height 0.40 mm). Why: Lines too narrow to be 0.40 mm tall "
                                "(they need a width of 0.374 mm, the narrowest has 0.3"));
    CHECK(has(warnings.front(), "mm): 60 wall(s)."));
}

TEST_CASE("Combine report: all combined gives no warning", "[Perimeters][CombineReport]")
{
    // 41 layers at 0.15 mm: the first one, and 20 groups of two.
    const auto s = slice(ring(0., 6.15), config(0.15));
    REQUIRE(s->layer_count() == 41);
    CHECK(s->first().windows_combined == 20);
    CHECK(s->first().length > 0.);
    CHECK(s->first().walls == 0);
    CHECK(s->first().uncombined_length == 0.);
    CHECK(with(s->warnings(), "combin").empty());
}

TEST_CASE("Combine report: nothing selected, nothing told", "[Perimeters][CombineReport]")
{
    const auto s = slice(ring(0., 6.2), config(0.2, {{"first_internal_perimeter_every_layers", "1"}}));
    CHECK(s->first().walls == 0);
    CHECK(s->first().length == 0.);
    CHECK(with(s->warnings(), "combin").empty());
}

TEST_CASE("Combine report: automatic combination without a number of layers", "[Perimeters][CombineReport]")
{
    const auto s = slice(ring(0., 6.2), config(0.2, {{"first_internal_perimeter_every_layers", "1"},
                                                     {"automatic_internal_perimeters_combination", "1"}}));
    CHECK(s->first().walls == 0);
    const std::vector<std::string> warnings = with(s->warnings(), "nothing is combined");
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "'Automatic internal perimeters combination'"));
    CHECK(has(warnings.front(), "'Combine first internal perimeter every'"));
    CHECK(has(warnings.front(), "'Combine 2nd and deeper perimeters every'"));
    CHECK(has(warnings.front(), "30 layer(s), first at height 0.40 mm"));
}

TEST_CASE("Combine report: spiral vase combines nothing and keeps no earlier report", "[Perimeters][CombineReport]")
{
    DynamicPrintConfig cfg = config(0.2);
    auto               s   = slice(ring(0., 6.2), cfg);
    REQUIRE(s->first().walls == 60);
    CHECK(with(s->warnings(), "spiral vase").empty());

    cfg.set_deserialize_strict("spiral_vase", "1");
    s->print.apply(s->model, cfg);
    s->print.process();
    CHECK(s->first().walls == 0);
    CHECK(s->first().length == 0.);
    CHECK(with(s->warnings(), "not combined over layers").empty());
    const std::vector<std::string> warnings = with(s->warnings(), "no perimeters are combined");
    REQUIRE(warnings.size() == 1);
    CHECK(has(warnings.front(), "Spiral vase"));
}

TEST_CASE("Combine report: a group taller than the nozzle", "[Perimeters][CombineReport]")
{
    // 0.25 mm layers: two of them are taller than the 0.4 mm nozzle, so no group has two.
    const auto s = slice(ring(0., 6.25), config(0.25));
    REQUIRE(s->layer_count() == 25);
    const size_t lines = first_internal_walls(*s, 3);
    REQUIRE(lines > 0);
    CHECK(s->first().layers == 24);
    CHECK(s->first().walls == 24 * lines);
    CHECK(s->first().of(Reason::NoGroup) == s->first().walls);
    CHECK(s->first().first_z == Approx(0.5));
    REQUIRE(with(s->warnings(), "not combined").size() == 1);
    CHECK(has(with(s->warnings(), "not combined").front(), "too tall"));
}

TEST_CASE("Combine report: automatic combination records why a layer is left alone", "[Perimeters][CombineReport]")
{
    const auto s = slice(ring(0., 6.2), config(0.2, {{"automatic_internal_perimeters_combination", "1"}}));
    CHECK(s->first().walls == 60);
    // The layer above the first has no layer below to make a group with.
    CHECK(s->first().of(Reason::NoGroup) == 2);
    CHECK(s->first().of(Reason::TooNarrow) == 58);
    const std::vector<std::string> warnings = with(s->warnings(), "not combined");
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    // The reasons come by their amount.
    CHECK(warnings.front().find("too narrow") < warnings.front().find("left over"));
    CHECK(has(warnings.front(), "left over): 2 wall(s)."));
}

TEST_CASE("Combine report: automatic combination, a group and then a layer whose wall steps aside",
          "[Perimeters][CombineReport]")
{
    // 0.15 mm, six layers: the first, two groups of two, and a last layer whose wall is 0.3 mm further out. Its
    // reason is found with the layer below it, which is the top of a group.
    TriangleMesh mesh = ring(0., 0.75);
    mesh.merge(ring(0.75, 0.9, 0.3));
    const Items automatic{{"automatic_internal_perimeters_combination", "1"}};
    const auto  s = slice(mesh, config(0.15, automatic));
    REQUIRE(s->layer_count() == 6);
    CHECK(s->first().windows_combined == 2);
    CHECK(s->first().walls == 1);
    CHECK(s->first().layers == 1);
    CHECK(s->first().first_z == Approx(0.9));
    CHECK(s->first().of(Reason::Moved) == 1);
    const std::vector<std::string> warnings = with(s->warnings(), "not combined");
    REQUIRE(warnings.size() == 1);
    CHECK(has(warnings.front(), "Moves too far between the layers (more than 'Combine perimeters: max shift' or half a "
                                "line): 1 wall(s)."));

    // Recording changes neither the walls nor the counters of the matching.
    const auto off = slice(mesh, config(0.15, automatic), false);
    CHECK(walls_of(off->print) == walls_of(s->print));
    CHECK(off->first().sub_loops == s->first().sub_loops);
    CHECK(off->first().matched_loops == s->first().matched_loops);
    CHECK(off->first().windows == s->first().windows);
    CHECK(off->first().windows_combined == s->first().windows_combined);
    CHECK(off->first().loops_combined == s->first().loops_combined);
    CHECK(off->first().walls == s->first().walls);
    CHECK(off->first().of(Reason::NotRecorded) == 1);
}

TEST_CASE("Combine report: a layer whose wall is somewhere else", "[Perimeters][CombineReport]")
{
    // 0.15 mm, six layers: the last one is a thin frame on a solid plate, far from the plate's own walls.
    TriangleMesh mesh = prism(plate(rectangle(-20., -10., 20., 10.), {}), 0., 0.75);
    mesh.merge(prism(plate(rectangle(-12., -6., 12., 6.), {rectangle(-10.55, -4.55, 10.55, 4.55)}), 0.75, 0.9));
    const auto s = slice(mesh, config(0.15, {{"automatic_internal_perimeters_combination", "1"}}));
    REQUIRE(s->layer_count() == 6);
    CHECK(s->first().of(Reason::NoWall) > 0);
    CHECK(s->first().of(Reason::Moved) == 0);
    CHECK(s->first().of(Reason::MixedKinds) == 0);
    const std::vector<std::string> warnings = with(s->warnings(), "not combined");
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "No such wall on another layer of the group (it ends there, or other settings apply "
                                "there): "));
}

TEST_CASE("Combine report: a second hole which begins inside a group", "[Perimeters][CombineReport]")
{
    const Polygon contour = rectangle(-20., -10., 20., 10.);
    const Polygon left    = rectangle(-13., -3., -7., 3.);
    const Polygon right   = rectangle(7., -3., 13., 3.);
    // 0.2 mm: the groups are the layers 0.2 to 0.6 mm and 0.6 to 1.0 mm, and one layer is left over. The second hole
    // begins at 0.8 mm: its own wall has nothing below, and the wall of the first hole, which did not change, is
    // refused with it because the two layers have not the same number of hole walls.
    TriangleMesh mesh = prism(plate(contour, {left}), 0., 0.8);
    mesh.merge(prism(plate(contour, {left, right}), 0.8, 1.2));
    const auto s = slice(mesh, config(0.2));
    REQUIRE(s->layer_count() == 6);
    CHECK(s->first().of(Reason::CountChanges) == 2);
    CHECK(s->first().of(Reason::NoWall) == 1);
    CHECK(s->first().of(Reason::Moved) == 0);
    CHECK(s->first().of(Reason::Unassigned) == 0);
    const std::vector<std::string> warnings = with(s->warnings(), "not combined");
    REQUIRE(warnings.size() == 1);
    CHECK(has(warnings.front(), "The number of walls there changes between the layers: 2 wall(s)."));
}

// The walls of a frame left uncombined on layers which do have a group. The one layer left over at the top of an even
// number of layers is not among them.
size_t refused(const CombineReport::Role &role) { return role.walls - role.of(Reason::NoGroup); }

TEST_CASE("Combine report: a short frame, whose walls meet, is combined as a long one is",
          "[Perimeters][CombineReport][CombineMatch]")
{
    // The same walls on every layer. A middle line ends on the loop of a corner, so that its end is as near to that
    // loop as to the same line of the other layer.
    const std::string method = GENERATE("loop_tolerant", "loop_strict");
    const std::string shift  = GENERATE("20%", "0");
    CAPTURE(method, shift);
    const auto s = slice(short_frame(6.), config(0.2, {{"combine_perimeters_method", method},
                                                       {"combine_perimeters_max_shift", shift}}));
    REQUIRE(s->layer_count() == 30);
    CHECK(s->first().windows_combined == 14);
    CHECK(refused(s->first()) == 0);
    CHECK(with(s->warnings(), "walls meet").empty());
}

TEST_CASE("Combine report: walls which meet are combined when they have moved a little",
          "[Perimeters][CombineReport][CombineMatch]")
{
    // The upper half of the frame is 0.04 mm further along x and y, which is within the max shift. Walls which share the
    // point where they meet are equally near to it.
    TriangleMesh mesh = short_frame(3.);
    mesh.merge(prism(plate(rectangle(-14.96, -14.96, 15.04, 15.04), {rectangle(-13.51, -13.51, 13.59, 13.59)}), 3., 6.));
    const auto s = slice(mesh, config(0.2));
    REQUIRE(s->layer_count() == 30);
    CHECK(s->first().windows_combined == 14);
    CHECK(refused(s->first()) == 0);
}

TEST_CASE("Combine report: walls which meet and are turned a little are not all assigned",
          "[Perimeters][CombineReport][CombineMatch]")
{
    // The upper half of the frame is turned by 0.1 degree: at some corners a sample is then strictly nearer to another
    // wall than to its own of the other layer, and that one counts as before.
    TriangleMesh mesh  = short_frame(3.);
    TriangleMesh upper = prism(plate(rectangle(-15., -15., 15., 15.), {rectangle(-13.55, -13.55, 13.55, 13.55)}), 3., 6.);
    upper.rotate_z(0.00175f);
    mesh.merge(upper);
    const auto s = slice(mesh, config(0.2));
    REQUIRE(s->layer_count() == 30);
    CHECK(s->first().of(Reason::Unassigned) > 0);
    CHECK(s->first().of(Reason::Moved) == 0);
    CHECK(s->first().of(Reason::NoWall) == 0);
    const std::vector<std::string> warnings = with(s->warnings(), "not combined");
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "walls meet or touch there"));
}

TEST_CASE("Combine report: one wall over two walls in line is not matched", "[Perimeters][CombineReport][CombineMatch]")
{
    // Below, a long and a short thin wall in line; above, one wall over both. The samples of the upper wall over the
    // short one are nearer to that one: more than 2 % of them, so the pair of the long walls is refused by itself, not
    // only because the two layers have not the same number of walls.
    TriangleMesh mesh = prism(plate(rectangle(-30., 0., 30., 1.45), {}), 0., 0.8);
    mesh.merge(prism(plate(rectangle(30.3, 0., 33., 1.45), {}), 0., 0.8));
    mesh.merge(prism(plate(rectangle(-30., 0., 33., 1.45), {}), 0.8, 1.2));
    const auto s = slice(mesh, config(0.2));
    REQUIRE(s->layer_count() == 6);
    CHECK(s->first().windows_combined == 1);
    CHECK(s->first().of(Reason::CountChanges) == 0);
    CHECK(refused(s->first()) == 3);
}

TEST_CASE("Combine report: the advice for the automatic combination only where it can help",
          "[Perimeters][CombineReport]")
{
    const Items automatic{{"first_internal_perimeter_every_layers", "1"},
                          {"automatic_internal_perimeters_combination", "1"}};
    // Spiral vase combines nothing, whatever the numbers are: its own message alone.
    Items vase = automatic;
    vase.emplace_back("spiral_vase", "1");
    const auto s = slice(ring(0., 2.), config(0.2, vase));
    CHECK(with(s->warnings(), "nothing is combined").empty());
    CHECK(with(s->warnings(), "no perimeters are combined").size() == 1);
    // One perimeter: there is no inner wall to combine.
    Items one = automatic;
    one.emplace_back("perimeters", "1");
    CHECK(with(slice(ring(0., 2.), config(0.2, one))->warnings(), "nothing is combined").empty());
}

TEST_CASE("Combine report: lines which 'Keep wall fragments together' leaves out", "[Perimeters][CombineReport]")
{
    size_t dropped = 0;
    // On a plus sign which is the same on every layer all fragments match; on the frame one side has moved.
    const std::vector<TriangleMesh> meshes{plus_sign(15.f, 1.1f, 1.f, 8.f), plus_sign(15.f, 1.1f, 0.85f, 8.f),
                                           plus_sign(15.f, 0.8f, 0.85f, 8.f), frame_with_moved_side(0.3, 8.)};
    for (size_t i = 0; i < meshes.size(); ++i) {
        CAPTURE(i);
        const TriangleMesh &mesh = meshes[i];
        const Items        items{{"second_internal_perimeter_every_layers", "2"}};
        Items              atomic = items;
        atomic.emplace_back("combine_perimeters_atomic_fragments", "1");
        const auto off = slice(mesh, config(0.1, items));
        const auto on  = slice(mesh, config(0.1, atomic));
        for (size_t role = 0; role < 2; ++role) {
            const CombineReport::Role &without = off->print.objects().front()->combine_report().roles[role];
            const CombineReport::Role &kept    = on->print.objects().front()->combine_report().roles[role];
            CHECK(without.of(Reason::Fragments) == 0);
            CHECK(without.of(Reason::NotRecorded) == 0);
            CHECK(kept.of(Reason::NotRecorded) == 0);
            dropped += kept.of(Reason::Fragments);
        }
        if (on->first().of(Reason::Fragments) + on->second().of(Reason::Fragments) > 0)
            CHECK_FALSE(with(on->warnings(), "Left out by 'Keep wall fragments together': ").empty());
    }
    CHECK(dropped > 0);
}

TEST_CASE("Combine report: a method which does not record reasons", "[Perimeters][CombineReport]")
{
    for (const char *method : {"legacy_mask_v2", "legacy_mask_v3", "legacy_mask", "arc_coverage"}) {
        CAPTURE(method);
        const auto s = slice(ring(0., 6.2), config(0.2, {{"combine_perimeters_method", method}}));
        const CombineReport::Role &role = s->first();
        const std::vector<std::string> warnings = with(s->warnings(), "not combined");
        // Every method counts what it did not combine, whether it combines these lines or not.
        CHECK(role.of(Reason::NotRecorded) == role.walls);
        CHECK(warnings.size() == (role.walls > 0 ? 1 : 0));
        if (role.walls > 0)
            CHECK(has(warnings.front(), "does not tell why: "));
        if (std::string(method) == "legacy_mask_v2" || std::string(method) == "arc_coverage") {
            CHECK(role.walls == 60);
            CHECK(role.layers == 30);
        }
    }
}

TEST_CASE("Combine report: walls which Arachne 3D prints are told by its message alone", "[Perimeters][CombineReport]")
{
    for (const Items &combining : {Items{}, Items{{"first_internal_perimeter_every_layers", "1"},
                                                  {"automatic_internal_perimeters_combination", "1"}}}) {
        Items items{{"perimeter_generator", "arachne_3d"}};
        items.insert(items.end(), combining.begin(), combining.end());
        const auto s = slice(ring(0., 6.2), config(0.2, items));
        CHECK(s->first().walls == 0);
        CHECK(s->first().length == 0.);
        CHECK(with(s->warnings(), "not combined over layers").empty());
        CHECK(with(s->warnings(), "nothing is combined").empty());
        CHECK(with(s->warnings(), "Arachne 3D prints every layer").size() == 1);
    }
}

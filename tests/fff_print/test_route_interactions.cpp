// Continuous routes: routes with the other features.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <boost/variant.hpp>

#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "route_fixtures.hpp"
#include "route_joint.hpp"
#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using namespace SeamOffsetTest;

namespace {

// Rear seams, 50 % offset, no solid layers: every layer of a part is the same three perimeters.
DynamicPrintConfig route_config(std::initializer_list<ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config{gcode_config({
        {"seam_position", "rear"},
        {"top_solid_layers", "0"},
        {"bottom_solid_layers", "0"},
        {"top_one_perimeter_type", "none"},
        {"internal_seam_offset", "50%"},
        {"continuous_route", "half_loops"},
    })};
    config.set_deserialize_strict(items);
    return config;
}

// A tube of outer radius 15 mm whose hole is off centre by 1 mm towards +Y: the wall is 2.6 mm thick
// at the rear, where the two sides touch, and 4.6 mm at the front.
AddVolumes eccentric_ring()
{
    return [](ModelObject &object) {
        object.add_volume(make_cylinder(15., 1.));
        TriangleMesh hole{make_cylinder(11.4, 3.)};
        hole.translate(0.f, 1.f, -1.f);
        object.add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
    };
}

struct External
{
    const Layer *layer;
    const PrintRegion *region;
    const ExtrusionLoop *loop;
};

// The external loop of the hole, or of the contour, of one layer.
External external_of(const Print &print, const std::size_t layer_index, const bool hole)
{
    const Layer *layer{print.objects().front()->layers()[layer_index]};
    for (const LayerRegion *region : layer->regions())
        for (const ExtrusionEntity *island : region->perimeters().entities)
            for (const ExtrusionEntity *entity : dynamic_cast<const ExtrusionEntityCollection &>(*island).entities)
                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)};
                    loop != nullptr && loop->paths.front().role().is_external_perimeter() &&
                    loop->is_clockwise() == hole)
                    return {layer, &region->region(), loop};
    FAIL("no such external");
    return {};
}

Seams::Placer placer_of(const Print &print)
{
    Seams::Placer placer;
    placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
    return placer;
}

Vec2d seam_of(const Seams::Placer &placer, const External &external)
{
    const bool flipped{Seams::Offset::prints_reversed(*external.loop, false)};
    const boost::variant<Point, Seams::Scarf::Scarf> seam{
        placer.place_seam(external.layer, external.region, *external.loop, flipped, Point::Zero())};
    const Point *point{boost::get<Point>(&seam)};
    REQUIRE(point != nullptr);
    return unscaled(*point);
}

// Slices and returns the seam offset warnings of the G-code export.
std::vector<std::string> offset_warnings(Print &print)
{
    Test::gcode(print);
    std::vector<std::string> result;
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && warning.message.find("The internal seam offset was kept as set.") != std::string::npos)
            result.push_back(warning.message);
    return result;
}

std::vector<std::string> offset_warnings(const DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    return offset_warnings(apply_print(config, {Object{add_volumes}})->print);
}

bool has(const std::string &message, const std::string &part) { return message.find(part) != std::string::npos; }

} // namespace

TEST_CASE("Routes with the seam offset: a route joins its external at the planned seam", "[Routes][SeamOffset]")
{
    // The wall is thin at the seam of the contour: the seam plan walks through to the hole and puts its
    // external at the offset. As a route the two sides are separate walls.
    const auto planned{apply_print(route_config({}), {Object{eccentric_ring()}})};
    planned->print.process();
    const auto plain{apply_print(route_config({{"internal_seam_offset", "0"}}), {Object{eccentric_ring()}})};
    plain->print.process();

    const Seams::Placer placer{placer_of(planned->print)};
    const Seams::Placer plain_placer{placer_of(plain->print)};
    Planner planner;
    planner.init(planned->print, placer, planned->print.config(), []() {});

    for (std::size_t layer = 1; layer < planned->print.objects().front()->layers().size(); ++layer) {
        for (const bool hole : {false, true}) {
            INFO("layer " << layer << ", hole " << hole);
            const External external{external_of(planned->print, layer, hole)};
            const Route *route{planner.find(external.loop)};
            REQUIRE(route != nullptr);
            REQUIRE(route->members.size() == 3);
            const Vec2d seam{seam_of(placer, external)};
            const Vec2d method_seam{seam_of(plain_placer, external_of(plain->print, layer, hole))};
            const Vec2d joint{RouteTest::joint_of(*route).centre};
            INFO("joint " << joint.transpose() << ", seam " << seam.transpose() << ", method "
                          << method_seam.transpose());
            CHECK((joint - seam).norm() < 0.2);
            // The contour keeps the seam of the method, the hole's external is moved half way round.
            if (hole)
                CHECK((seam - method_seam).norm() > 20.);
            else
                CHECK((seam - method_seam).norm() < 0.05);
        }
    }
}

TEST_CASE("Routes with the seam offset: the warning does not count the loops a route joins", "[Routes][SeamOffset]")
{
    // 5 layers, all of them too close without a route. The first layer keeps its normal loops.
    const auto off{offset_warnings(route_config({{"perimeters", "2"}, {"internal_seam_offset", "0.2"}, {"continuous_route", "off"}}),
        cylinder())};
    REQUIRE(off.size() == 1);
    CHECK(has(off.front(), "Seams still touch on 5 layer(s), first at height 0.2 mm."));

    const auto routed{offset_warnings(route_config({{"perimeters", "2"}, {"internal_seam_offset", "0.2"}}), cylinder())};
    REQUIRE(routed.size() == 1);
    INFO(routed.front());
    CHECK(has(routed.front(), "Seams still touch on 1 layer(s), first at height 0.2 mm."));
}

TEST_CASE("Routes with the seam offset: the holes menu line does not count joined loops", "[Routes][SeamOffset]")
{
    const auto off{offset_warnings(
        route_config({{"internal_seam_offset_holes", "same"}, {"continuous_route", "off"}}), eccentric_ring())};
    REQUIRE(off.size() == 1);
    CHECK(has(off.front(), "starts neighbouring perimeters at the same place on 5 layer(s)"));

    const auto routed{offset_warnings(route_config({{"internal_seam_offset_holes", "same"}}), eccentric_ring())};
    REQUIRE(routed.size() == 1);
    INFO(routed.front());
    CHECK(has(routed.front(), "starts neighbouring perimeters at the same place on 1 layer(s)"));
    CHECK(has(routed.front(), "Seams still touch on 1 layer(s)"));
}

TEST_CASE("Routes with the seam offset: the loops of walls without a route are still counted", "[Routes][SeamOffset]")
{
    // A thin wall whose links of 40 mm have no room: it is printed normally, and "same" joins its loops.
    const auto thin{offset_warnings(
        route_config({{"internal_seam_offset_holes", "same"}, {"continuous_route_link_length", "40"}}), ring(1.7))};
    REQUIRE(thin.size() == 1);
    INFO(thin.front());
    CHECK(has(thin.front(), "Seams still touch on 5 layer(s)"));

    // Of two cylinders, one without a route.
    Object normal{cylinder(), {140., 100.}};
    normal.overrides = {{"continuous_route", "off"}};
    const DynamicPrintConfig config{route_config({{"perimeters", "2"}, {"internal_seam_offset", "0.2"}})};
    const auto sliced{apply_print(config, {Object{cylinder(), {60., 100.}}, normal})};
    sliced->model.objects[0]->name = "routed.stl";
    sliced->model.objects[1]->name = "normal.stl";
    sliced->print.apply(sliced->model, config);
    const auto mixed{offset_warnings(sliced->print)};
    REQUIRE(mixed.size() == 2);
    for (const std::string &message : mixed) {
        INFO(message);
        CHECK((has(message, "routed.stl") || has(message, "normal.stl")));
        CHECK(has(message, has(message, "routed.stl") ? "Seams still touch on 1 layer(s)" :
                                                        "Seams still touch on 5 layer(s)"));
    }
}

// ---- STEP-28: the fork's features and the speed changes, asserted from the G-code.

namespace {

namespace RT = RouteTest;
using Catch::Approx;
using Items = RT::Items;

// The routes that are built. A new one needs one line here.
struct RouteUnderTest
{
    const char *name;    // value of "continuous_route"
    bool thin_walls;     // takes the 1.7 mm ring
    bool lowered{false}; // has levels half a layer down
    bool lines_up{false}; // on a wall with infill all its joints are at one place, which is warned about
};
const std::vector<RouteUnderTest> built_routes{
    {"half_loops", true},
    {"one_crossing", true},
    {"half_height", true, true, true},
    {"half_height_half_loops", true, true},
};

// A tube: outer radius, wall and height in mm.
TriangleMesh tube(const double outer, const double wall, const double height)
{
    ExPolygon shape;
    for (int i = 0; i < 180; ++i) {
        const double at{2. * PI * i / 180.};
        shape.contour.points.emplace_back(Point::new_scale(outer * std::cos(at), outer * std::sin(at)));
    }
    Polygon hole;
    for (int i = 179; i >= 0; --i) {
        const double at{2. * PI * i / 180.};
        hole.points.emplace_back(Point::new_scale((outer - wall) * std::cos(at), (outer - wall) * std::sin(at)));
    }
    shape.holes = {hole};
    indexed_triangle_set its;
    const auto add_triangles = [&its](const std::vector<Vec3d> &vertices) {
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    };
    add_triangles(triangulate_expolygon_3d(shape, height, NORMALS_UP));
    add_triangles(triangulate_expolygon_3d(shape, 0., NORMALS_DOWN));
    its_merge(its, wall_strip(shape.contour, 0., height));
    its_merge(its, wall_strip(shape.holes.front(), 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A round wall of 10 mm radius at the bottom that grows outwards by `angle` degrees from the vertical:
// solid, or `wall` mm thick.
TriangleMesh cone(const double angle, const double wall = 0.)
{
    constexpr double bottom{10.}, height{2.};
    const double top{bottom + height * std::tan(angle * PI / 180.)};
    constexpr int n{180};
    indexed_triangle_set its;
    const auto circle = [&its](const double radius, const double z) {
        for (int i = 0; i < n; ++i)
            its.vertices.emplace_back(
                float(radius * std::cos(2. * PI * i / n)), float(radius * std::sin(2. * PI * i / n)), float(z));
    };
    // Quads between two circles, facing outwards when `from` is below `to` on the outside.
    const auto band = [&its](const int from, const int to) {
        for (int i = 0; i < n; ++i) {
            const int next{(i + 1) % n};
            its.indices.emplace_back(from + i, from + next, to + next);
            its.indices.emplace_back(from + i, to + next, to + i);
        }
    };
    circle(bottom, 0.);
    circle(top, height);
    band(0, n);
    if (wall > 0.) {
        circle(bottom - wall, 0.);
        circle(top - wall, height);
        band(3 * n, 2 * n); // inside, facing the axis
        band(2 * n, 0);     // bottom
        band(n, 3 * n);     // top
    } else {
        its.vertices.emplace_back(0.f, 0.f, 0.f);
        its.vertices.emplace_back(0.f, 0.f, float(height));
        for (int i = 0; i < n; ++i) {
            const int next{(i + 1) % n};
            its.indices.emplace_back(2 * n, next, i);
            its.indices.emplace_back(2 * n + 1, n + i, n + next);
        }
    }
    return TriangleMesh{its};
}

AddVolumes mesh_volume(const TriangleMesh &mesh)
{
    return [mesh](ModelObject &object) { object.add_volume(TriangleMesh{mesh}); };
}

// A stem of 10 mm radius and 2 mm height (layers 0 to 9) below a disk of 13 mm radius.
AddVolumes mushroom()
{
    return [](ModelObject &object) {
        object.add_volume(make_cylinder(10., 2.));
        TriangleMesh disk{make_cylinder(13., 1.)};
        disk.translate(0.f, 0.f, 2.f);
        object.add_volume(std::move(disk));
    };
}

struct Part
{
    const char *name;
    bool thin;
    TriangleMesh mesh;
};
const std::vector<Part> &parts()
{
    static const std::vector<Part> result{
        {"cylinder", false, make_cylinder(10., 1.6)},
        {"1.7 mm ring", true, tube(10., 1.7, 1.6)},
    };
    return result;
}

// One route on one part with one generator. The walls of the 1.7 ring are routed with both (STEP-15).
struct Case
{
    const RouteUnderTest *route;
    const Part *part;
    std::string generator;
    std::string name() const { return std::string(route->name) + ", " + part->name + ", " + generator; }
};
std::vector<Case> cases()
{
    std::vector<Case> result;
    for (const RouteUnderTest &route : built_routes)
        for (const Part &part : parts())
            if (!part.thin || route.thin_walls)
                for (const char *generator : {"classic", "arachne"})
                    result.push_back({&route, &part, generator});
    return result;
}

DynamicPrintConfig config_of(const std::string &route, const std::string &generator, const Items &more = {})
{
    Items items{
        {"continuous_route", route},
        {"perimeter_generator", generator},
        {"use_relative_e_distances", "1"},
        {"layer_gcode", "G92 E0"},
    };
    items.insert(items.end(), more.begin(), more.end());
    return RT::config_with(items);
}
DynamicPrintConfig config_of(const Case &c, const Items &more = {}) { return config_of(c.route->name, c.generator, more); }
DynamicPrintConfig off_of(const Case &c, const Items &more = {}) { return config_of("off", c.generator, more); }

// Wall extrusions without a travel or a retraction between them.
struct Run
{
    std::size_t first, last; // line numbers
    int tool;
};

struct Output
{
    std::unique_ptr<SeamOffsetTest::Sliced> sliced;
    DynamicPrintConfig config;
    std::string gcode;
    std::vector<RT::GcodeLine> lines;
    std::vector<double> z;      // of each layer, by the layer counter of the G-code
    std::vector<Vec2d> centres; // of every instance of every object
    std::map<std::pair<int, int>, std::vector<Run>> walls; // (layer, instance)

    mutable std::shared_ptr<RT::Planned> plan; // made when first asked for

    int layers() const { return int(z.size()); }
    int first_wall_layer() const { return walls.empty() ? -1 : walls.begin()->first.first; }
    bool has(const std::string &part) const { return gcode.find(part) != std::string::npos; }
};

Output run_slicer(const DynamicPrintConfig &config, const std::vector<Object> &objects)
{
    Output out;
    out.config = config;
    out.sliced = apply_print(config, objects);
    out.gcode = Test::gcode(out.sliced->print);
    out.lines = RT::parse(out.gcode);
    for (const PrintObject *object : out.sliced->print.objects())
        for (const PrintInstance &instance : object->instances())
            out.centres.push_back(unscaled(instance.shift));

    int tool{0};
    std::vector<Run> *open{nullptr};
    for (std::size_t i = 0; i < out.lines.size(); ++i) {
        const RT::GcodeLine &line{out.lines[i]};
        if (line.text.rfind(";Z:", 0) == 0 && line.layer >= 0) {
            out.z.resize(line.layer + 1, 0.);
            out.z[line.layer] = std::stod(line.text.substr(3));
        }
        if (line.text.size() >= 2 && line.text[0] == 'T' && std::isdigit(static_cast<unsigned char>(line.text[1])))
            tool = std::stoi(line.text.substr(1));
        if (RT::is_wall(line) && line.layer >= 0) {
            if (open != nullptr) {
                open->back().last = i;
                continue;
            }
            const Vec2d point{line.x, line.y};
            const auto nearest{std::min_element(out.centres.begin(), out.centres.end(),
                [&point](const Vec2d &a, const Vec2d &b) { return (a - point).norm() < (b - point).norm(); })};
            open = &out.walls[{line.layer, int(nearest - out.centres.begin())}];
            open->push_back({i, i, tool});
        } else if (line.kind == RT::MoveKind::Travel || line.kind == RT::MoveKind::Retraction ||
                   line.kind == RT::MoveKind::Extrusion) {
            open = nullptr;
        }
    }
    return out;
}

Output run_slicer(const DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    return run_slicer(config, std::vector<Object>{Object{add_volumes}});
}

Output run_slicer(const DynamicPrintConfig &config, const Part &part) { return run_slicer(config, mesh_volume(part.mesh)); }

// The wall extrusions of the layers that `take` names: position, filament and role of every move.
std::vector<std::string> moves_of(const Output &out, const std::function<bool(int)> &take)
{
    std::vector<std::string> moves;
    for (const RT::GcodeLine &line : out.lines)
        if (line.layer >= 0 && RT::is_wall(line) && take(line.layer))
            moves.push_back(std::to_string(line.layer) + " " + std::to_string(line.x) + " " +
                std::to_string(line.y) + " " + std::to_string(line.e) + " " + line.type);
    return moves;
}

std::size_t runs_on(const Output &out, const int layer, const int instance = 0)
{
    const auto found{out.walls.find({layer, instance})};
    return found == out.walls.end() ? 0 : found->second.size();
}

double filament_volume(const Output &out, const int layer, const int instance = 0)
{
    double volume{0.};
    const auto found{out.walls.find({layer, instance})};
    if (found != out.walls.end())
        for (const Run &run : found->second)
            volume += RT::extruded_volume(out.lines, {run.first, run.last, false}, out.config);
    return volume;
}

// The route which prints the wall of this instance (of all objects, in order) on the layer at `z`.
const Route *route_at(const Output &out, const double z, int instance)
{
    if (!out.plan)
        out.plan = std::make_shared<RT::Planned>(out.sliced->print);
    for (const PrintObject *object : out.sliced->print.objects()) {
        if (instance >= int(object->instances().size())) {
            instance -= int(object->instances().size());
            continue;
        }
        for (const Layer *layer : object->layers())
            if (std::abs(layer->print_z - z) < 1e-4)
                for (const LayerRegion *region : layer->regions())
                    for (const ExtrusionEntity *entity : region->perimeters().entities)
                        if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                            for (const ExtrusionEntity *loop : island->entities)
                                if (const Route *route{out.plan->planner.find(loop)})
                                    return route;
        break;
    }
    return nullptr;
}

// The wall of this instance on this layer is one route: one unbroken extrusion, no stop inside, within the
// height of its layer and, if `steady`, each line slowed only on the links and the ramp.
void check_route(const Output &out, const int layer, const RouteUnderTest &route, const int instance = 0,
                 const bool steady = true)
{
    INFO("layer " << layer << " at " << out.z[layer] << ", instance " << instance);
    CHECK(runs_on(out, layer, instance) == 1);
    if (runs_on(out, layer, instance) != 1)
        return;
    const Run &run{out.walls.at({layer, instance}).front()};
    const RT::Breaks breaks{RT::breaks_in(out.lines, {run.first, run.last, false})};
    CHECK(breaks.waits == 0);
    const double top{out.z[layer]};
    if (steady) {
        const Route *planned{route_at(out, top, instance)};
        REQUIRE(planned != nullptr);
        std::vector<std::pair<Vec2d, double>> moves;
        for (std::size_t i = run.first; i <= run.last; ++i)
            if (out.lines[i].kind == RT::MoveKind::Extrusion)
                moves.emplace_back(Vec2d{out.lines[i].x, out.lines[i].y} - out.centres[instance], out.lines[i].f);
        CHECK(RT::slowed_off_limits(moves, *planned) == 0);
    }
    const double half{route.lowered ? 0.1 : 0.};
    double lowest{1e9}, highest{-1e9};
    for (std::size_t i = run.first; i <= run.last; ++i) {
        lowest = std::min(lowest, out.lines[i].z);
        highest = std::max(highest, out.lines[i].z);
    }
    CHECK(highest == Approx(top).margin(1e-3));
    CHECK(lowest >= top - half - 1e-3);
}

// Every wall above the first layer that has one is a route.
void check_routes(const Output &out, const RouteUnderTest &route, const bool steady = true)
{
    REQUIRE(out.layers() > 2);
    for (int layer = out.first_wall_layer() + 1; layer < out.layers(); ++layer)
        for (int instance = 0; instance < int(out.centres.size()); ++instance)
            check_route(out, layer, route, instance, steady);
}

// mm3 the planned route of a layer of the first object asks for.
double planned_volume(const RT::Planned &planned, const Output &out, const std::size_t layer)
{
    const Route *route{RT::route_of(out.sliced->print, planned.planner, layer)};
    REQUIRE(route != nullptr);
    return RT::volume_of(*route);
}

std::vector<std::string> route_warnings_of(const Output &out)
{
    std::vector<std::string> result;
    for (const PrintStateBase::Warning &warning :
         out.sliced->print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && warning.message.find("Continuous route") != std::string::npos)
            result.push_back(warning.message);
    return result;
}

double wrapped(const double angle) { return std::remainder(angle, 2. * PI); }

// ---- Where a route and a normal wall join the external of the contour

bool on_contour(const Output &out, const RT::GcodeLine &line, const bool thin)
{
    // Ring of radius 10 and 1.7 mm: the external centre lines are at 9.8 and 8.5 mm.
    return RT::is_wall(line) && line.type == "External perimeter" &&
        (!thin || (Vec2d{line.x, line.y} - out.centres.front()).norm() > 9.15);
}

double angle_of(const Output &out, const RT::GcodeLine &line)
{
    const Vec2d point{Vec2d{line.x, line.y} - out.centres.front()};
    return std::atan2(point.y(), point.x());
}

// The angle of the middle of the overlap of the route of one layer, as route_joint.hpp measures it.
double joint_angle(const Output &out, const int layer, const bool thin)
{
    REQUIRE(runs_on(out, layer) == 1);
    const Run &run{out.walls.at({layer, 0}).front()};
    std::size_t first{0}, last{0};
    for (std::size_t i = run.first; i <= run.last; ++i)
        if (on_contour(out, out.lines[i], thin)) {
            first = first == 0 ? i : first;
            last = i;
        }
    REQUIRE(first > 0);
    const double in{angle_of(out, out.lines[first - 1])};
    const double way{wrapped(angle_of(out, out.lines[last]) - in)};
    // A lap and the overlap of 3.75 mm on this external: the measure is that of one joint.
    CHECK(std::abs(way) * 9.8 > 2.5);
    CHECK(std::abs(way) * 9.8 < 5.5);
    return in + way / 2.;
}

// A lowered route joins its external where its ramp starts: at the lower level, on the external loop.
// From there it climbs to the height of the layer within the ramp length and then goes a full lap.
double ramp_start_angle(const Output &out, const int layer, const bool thin)
{
    REQUIRE(runs_on(out, layer) == 1);
    const Run &run{out.walls.at({layer, 0}).front()};
    const auto point = [&out](const std::size_t i) { return Vec2d{out.lines[i].x, out.lines[i].y}; };
    std::size_t first{0};
    for (std::size_t i = run.first; i <= run.last && first == 0; ++i)
        if (on_contour(out, out.lines[i], thin) && out.lines[i].z > out.lines[i - 1].z + 1e-4)
            first = i;
    REQUIRE(first > 0);
    const double top{out.z[layer]};
    CHECK(out.lines[first - 1].z == Approx(top - 0.1).margin(1e-3));
    CHECK((point(first - 1) - out.centres.front()).norm() == Approx(9.775).margin(0.05));

    double climbed{0.}, lapped{0.};
    std::size_t i{first};
    // Width tags and speeds stand between the moves; they carry the place of the move before them.
    const auto no_move = [&out](const std::size_t at) { return out.lines[at].kind == RT::MoveKind::Other; };
    for (; i <= run.last && out.lines[i - 1].z < top - 1e-4; ++i) {
        CHECK(out.lines[i].z >= out.lines[i - 1].z);
        climbed += (point(i) - point(i - 1)).norm();
    }
    CHECK(climbed == Approx(out.config.opt_float("continuous_route_ramp_length")).margin(0.15));
    for (; i <= run.last && (no_move(i) || on_contour(out, out.lines[i], thin)); ++i) {
        CHECK(out.lines[i].z == Approx(top).margin(1e-3));
        lapped += (point(i) - point(i - 1)).norm();
    }
    CHECK(lapped > 2. * PI * 9.775 - 0.5);
    return angle_of(out, out.lines[first - 1]);
}

// Where a normal wall starts its external at the full height of the layer: the seam of the method, of a
// scarf its full-height point.
double method_angle(const Output &out, const int layer, const bool thin, bool *scarfed = nullptr)
{
    for (std::size_t i = 1; i < out.lines.size(); ++i) {
        const RT::GcodeLine &line{out.lines[i]};
        if (line.layer != layer || !on_contour(out, line, thin))
            continue;
        const RT::GcodeLine &before{out.lines[i - 1]};
        if (before.z > out.z[layer] - 5e-4)
            return angle_of(out, before);
        if (scarfed != nullptr)
            *scarfed = true;
        if (line.z > out.z[layer] - 5e-4)
            return angle_of(out, line);
    }
    FAIL("no external on layer " << layer);
    return 0.;
}

// The side facets at this radius, within 5 degrees of 90 degrees.
void paint_seam(ModelVolume &volume, const double radius)
{
    TriangleSelector selector{volume.mesh()};
    const indexed_triangle_set &its{volume.mesh().its};
    std::size_t painted{0};
    for (std::size_t i{0}; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f)
            continue;
        const Vec3f middle{(a + b + c) / 3.f};
        const double at{std::atan2(middle.y(), middle.x()) * 180. / PI};
        if (std::abs(middle.head<2>().norm() - radius) > .5 || std::abs(at - 90.) > 5.)
            continue;
        selector.set_facet(int(i), TriangleStateType::ENFORCER);
        ++painted;
    }
    REQUIRE(painted > 0);
    REQUIRE(volume.seam_facets.set(selector));
}

// Read from the G-code with the numbers of D24, not with the slicer's own clearance check: the flat of the
// nozzle is 1 mm, the margin 0.1 mm, centre to centre.
struct Bead
{
    Vec2d from, to;
    double z, width;
    std::size_t line;
    bool support;
};

std::vector<Bead> beads_of(const Output &out)
{
    std::vector<Bead> beads;
    double width{0.};
    for (std::size_t i = 1; i < out.lines.size(); ++i) {
        const RT::GcodeLine &line{out.lines[i]};
        if (line.text.rfind(";WIDTH:", 0) == 0)
            width = std::stod(line.text.substr(7));
        if (line.kind == RT::MoveKind::Extrusion && line.layer >= 0)
            beads.push_back({{out.lines[i - 1].x, out.lines[i - 1].y}, {line.x, line.y}, line.z, width, i,
                             line.type.find("Support") != std::string::npos});
    }
    return beads;
}

bool within_clearance(const Vec2d &point, const Bead &bead)
{
    return distance_to_segment(point, bead.from, bead.to) < 0.5 + bead.width / 2. + 0.1 - 0.01;
}

// Support at the height of this layer, higher than a lowered nozzle would be, beside one of its walls.
bool support_beside(const Output &off, const int layer)
{
    const double top{off.z[layer]};
    std::vector<Bead> support;
    for (const Bead &bead : beads_of(off))
        if (bead.support && bead.z > top - 0.1 + 1e-3 && bead.z < top + 1e-3)
            support.push_back(bead);
    for (const RT::GcodeLine &line : off.lines)
        if (line.layer == layer && RT::is_wall(line))
            for (const Bead &bead : support)
                if (within_clearance({line.x, line.y}, bead))
                    return true;
    return false;
}

// The moves of routes below the height of their layer that pass too close to something printed before
// their wall that stands higher than the nozzle, and how far the highest of that stands above it, mm.
struct CloseMoves
{
    std::size_t moves{0};
    double height{0.};
};

CloseMoves lowered_moves_too_close(const Output &out)
{
    const std::vector<Bead> beads{beads_of(out)};
    std::size_t lowered{0};
    CloseMoves close;
    for (const auto &[key, runs] : out.walls) {
        if (runs.size() != 1)
            continue;
        const Run &run{runs.front()};
        const double top{out.z[key.first]};
        std::vector<const Bead *> higher;
        for (const Bead &bead : beads)
            if (bead.line < run.first && bead.z > top - 0.1 + 1e-3)
                higher.push_back(&bead);
        for (std::size_t i = run.first; i <= run.last; ++i) {
            const double nozzle{std::min(out.lines[i - 1].z, out.lines[i].z)};
            if (out.lines[i].kind != RT::MoveKind::Extrusion || nozzle > top - 1e-3)
                continue;
            ++lowered;
            const Vec2d from{out.lines[i - 1].x, out.lines[i - 1].y}, to{out.lines[i].x, out.lines[i].y};
            const int steps{std::max(1, int(std::ceil((to - from).norm() / 0.2)))};
            bool hit{false};
            for (int step = 0; step <= steps; ++step)
                for (const Bead *bead : higher)
                    if (bead->z > nozzle + 1e-3 && (!hit || bead->z - nozzle > close.height) &&
                        within_clearance(from + (to - from) * (double(step) / steps), *bead)) {
                        hit = true;
                        close.height = std::max(close.height, bead->z - nozzle);
                    }
            close.moves += hit;
        }
    }
    CHECK(lowered > 0);
    return close;
}

bool warns_too_close(const Output &out)
{
    for (const std::string &warning : route_warnings_of(out))
        if (warning.find("too close for the lowered nozzle") != std::string::npos)
            return true;
    return false;
}

} // namespace

TEST_CASE("Routes interactions: each built route takes the cylinder and the 1.7 mm ring", "[Routes][Interactions]")
{
    for (const Case &c : cases()) {
        INFO(c.name());
        const Output out{run_slicer(config_of(c), *c.part)};
        const Output off{run_slicer(off_of(c), *c.part)};
        check_routes(out, *c.route);
        const RT::Planned planned{out.sliced->print};
        for (int layer = 1; layer < out.layers(); ++layer) {
            INFO("layer " << layer);
            CHECK(filament_volume(out, layer) == Approx(planned_volume(planned, out, layer)).epsilon(0.005));
        }
        // The first layer keeps its normal loops.
        const auto first = [](const int layer) { return layer == 0; };
        CHECK(runs_on(out, 0) > 1);
        CHECK(moves_of(out, first) == moves_of(off, first));
    }
}

TEST_CASE("Routes interactions: a route is slowed only at its links and ramp after the cooling slowdown", "[Routes][Interactions]")
{
    for (const Case &c : cases()) {
        for (const std::string logic : {"uniform_cooling", "consistent_surface", "proportional"}) {
            for (const std::string combine : {"group_time", "top_layer_ceiling"}) {
                // With infill combined over two layers the cooling works on groups of layers.
                for (const bool combined : {false, true}) {
                    INFO(c.name() << ", " << logic << ", " << combine << ", combined infill " << combined);
                    const Output out{run_slicer(config_of(c, {
                        {"cooling", "1"},
                        {"slowdown_below_layer_time", "60"},
                        {"fan_below_layer_time", "60"},
                        {"min_print_speed", "5"},
                        {"cooling_slowdown_logic", logic},
                        {"cooling_combine_logic", combine},
                        {"fill_density", combined ? "20%" : "0%"},
                        {"infill_every_layers", combined ? "2" : "1"},
                    }), *c.part)};
                    check_routes(out, *c.route);
                    for (int layer = 1; layer < out.layers(); ++layer)
                        if (runs_on(out, layer) == 1) {
                            INFO("layer " << layer);
                            const Run &run{out.walls.at({layer, 0}).front()};
                            std::map<std::string, double> fastest;
                            for (std::size_t i = run.first; i <= run.last; ++i)
                                if (RT::is_wall(out.lines[i])) {
                                    CHECK(out.lines[i].f >= 5. * 60. - 0.5);
                                    double &f{fastest[out.lines[i].type]};
                                    f = std::max(f, out.lines[i].f);
                                }
                            // The logics which slow the second internal line first may leave the two outer lines.
                            if (const auto second{fastest.find("Second internal perimeter")}; second != fastest.end()) {
                                CHECK(second->second < 30. * 60.);
                                CHECK(fastest.at("First internal perimeter") <= 35. * 60. + 0.5);
                                CHECK(fastest.at("External perimeter") <= 30. * 60. + 0.5);
                            } else
                                CHECK(fastest.begin()->second < 30. * 60.);
                        }
                    CHECK_FALSE(out.has(";_"));
                    if (combined && !c.part->thin)
                        CHECK(out.has(";HEIGHT:0.4"));
                }
            }
        }
    }
}

TEST_CASE("Routes interactions: each line of a route has its temperature, without a wait", "[Routes][Interactions]")
{
    for (const Case &c : cases()) {
        for (const bool wait : {false, true}) {
            for (const std::string layers : {"all", "skip_topmost"}) {
                INFO(c.name() << ", wait " << wait << ", " << layers);
                const Output out{run_slicer(config_of(c, {
                    {"temperature_wait_for_region_change", wait ? "1" : "0"},
                    {"temperature_offset_layers", layers},
                    {"fill_density", "20%"},
                    {"infill_temperature_offset", "8"},
                }), *c.part)};
                check_routes(out, *c.route);
                for (int layer = 1; layer < out.layers(); ++layer)
                    if (runs_on(out, layer) == 1) {
                        INFO("layer " << layer);
                        const bool skipped{layers == "skip_topmost" && layer + 1 == out.layers()};
                        std::map<std::string, std::set<double>> temperatures;
                        const Run &run{out.walls.at({layer, 0}).front()};
                        for (std::size_t i = run.first; i <= run.last; ++i)
                            if (RT::is_wall(out.lines[i]))
                                temperatures[out.lines[i].type].insert(out.lines[i].temperature);
                        CHECK(temperatures.at("External perimeter") == std::set<double>{skipped ? 200. : 190.});
                        if (const auto first{temperatures.find("First internal perimeter")}; first != temperatures.end())
                            CHECK(*first->second.rbegin() == (skipped ? 200. : 205.));
                        if (const auto second{temperatures.find("Second internal perimeter")}; second != temperatures.end())
                            CHECK(*second->second.rbegin() == (skipped ? 200. : 210.));
                    }
                // The setting acts: infill changes the temperature between the walls.
                if (!c.part->thin)
                    CHECK(out.has(wait ? "M109 S208" : "M104 S208"));
                std::string warnings;
                for (const std::string &warning : route_warnings_of(out))
                    warnings += warning;
                CHECK(has(warnings, "Wait for temperature on region change") == wait);
            }
        }
    }
}

TEST_CASE("Routes interactions: the pressure equalizer", "[Routes][Interactions]")
{
    // With the Z jerk of the default limits, 0.2 mm/s, the ramp of a lowered route slows it, which has a
    // warning of its own. 2 mm/s allows the ramp 60 mm/s.
    const Items base{{"machine_max_jerk_z", "2"}};
    const Items equalizer{
        {"machine_max_jerk_z", "2"},
        {"max_volumetric_extrusion_rate_slope_positive", "1.8"},
        {"max_volumetric_extrusion_rate_slope_negative", "1.8"},
    };
    for (const Case &c : cases()) {
        INFO(c.name());
        const Output out{run_slicer(config_of(c, equalizer), *c.part)};
        const Output without{run_slicer(config_of(c, base), *c.part)};
        check_routes(out, *c.route, false);
        CHECK(RT::body_of(out.gcode) != RT::body_of(without.gcode));
        CHECK_FALSE(out.has(";_"));
        const RT::Planned planned{out.sliced->print};
        for (int layer = 1; layer < out.layers(); ++layer) {
            INFO("layer " << layer);
            CHECK(filament_volume(out, layer) == Approx(planned_volume(planned, out, layer)).epsilon(0.005));
        }
        const std::vector<std::string> warnings{route_warnings_of(out)};
        REQUIRE(warnings.size() == 1);
        CHECK(warnings.front().find("speed is no longer steady") != std::string::npos);
        const std::vector<std::string> otherwise{route_warnings_of(without)};
        if (c.route->lines_up) {
            REQUIRE(otherwise.size() == 1);
            CHECK(otherwise.front().find("all its joints line up") != std::string::npos);
            CHECK(otherwise.front().find("speed is") == std::string::npos);
        } else {
            CHECK(otherwise.empty());
        }
    }
}

TEST_CASE("Routes interactions: arc fitting leaves a route in straight lines", "[Routes][Interactions]")
{
    for (const Case &c : cases()) {
        INFO(c.name());
        const Items arcs{{"arc_fitting", "emit_center"}};
        const Output out{run_slicer(config_of(c, arcs), *c.part)};
        const Output straight{run_slicer(config_of(c), *c.part)};
        check_routes(out, *c.route);
        std::size_t first_layer_arcs{0}, route_arcs{0};
        for (const RT::GcodeLine &line : out.lines)
            if (line.text.rfind("G2 ", 0) == 0 || line.text.rfind("G3 ", 0) == 0)
                ++(line.layer == 0 ? first_layer_arcs : route_arcs);
        CHECK(first_layer_arcs > 0);
        CHECK(route_arcs == 0);
        const auto above = [](const int layer) { return layer > 0; };
        CHECK(moves_of(out, above) == moves_of(straight, above));
        const RT::Planned planned{out.sliced->print};
        for (int layer = 1; layer < out.layers(); ++layer) {
            INFO("layer " << layer);
            CHECK(filament_volume(out, layer) == Approx(planned_volume(planned, out, layer)).epsilon(0.005));
        }
    }
}

namespace {

const Items dynamic_overhang{
    {"enable_dynamic_overhang_speeds", "1"},
    {"enable_dynamic_fan_speeds", "1"},
    {"overhang_fan_speed_0", "100"},
    {"overhang_fan_speed_1", "100"},
    {"overhang_fan_speed_2", "80"},
    {"overhang_fan_speed_3", "60"},
};

} // namespace

TEST_CASE("Routes interactions: dynamic overhang speed and fan", "[Routes][Interactions]")
{
    for (const Case &c : cases()) {
        INFO(c.name());
        if (!c.part->thin) {
            const Output out{run_slicer(config_of(c, dynamic_overhang), *c.part)};
            check_routes(out, *c.route);
            for (const auto &[key, runs] : out.walls)
                if (key.first > 0 && runs.size() == 1)
                    for (std::size_t i = runs.front().first; i <= runs.front().last; ++i)
                        CHECK(out.lines[i].text.rfind("M106", 0) != 0);
        }

        // A 45 degree cone, solid or 1.7 mm thick, is routed with and without the options.
        const AddVolumes overhanging{mesh_volume(cone(45., c.part->thin ? 1.7 : 0.))};
        check_routes(run_slicer(config_of(c), overhanging), *c.route);
        check_routes(run_slicer(config_of(c, dynamic_overhang), overhanging), *c.route, false);
    }
}

namespace {

// A round solid which leans by `angle` degrees towards +X: its wall hangs over on one side only.
AddVolumes leaning(const double angle)
{
    TriangleMesh mesh{make_cylinder(10., 2.)};
    Transform3d shear{Transform3d::Identity()};
    shear(0, 2) = std::tan(angle * PI / 180.);
    mesh.transform(shear);
    return mesh_volume(mesh);
}

// A piece of an extrusion of an external line at the height of its layer, and the fan in effect there.
struct ExternalPiece
{
    Vec2d a, b;
    double speed, fan; // mm/s, %; -1: no fan command yet
    bool flat;         // Z does not change
};
std::map<int, std::vector<ExternalPiece>> external_pieces(const Output &out)
{
    std::map<int, std::vector<ExternalPiece>> result;
    double fan{0.};
    for (std::size_t i = 1; i < out.lines.size(); ++i) {
        const RT::GcodeLine &line{out.lines[i]};
        const RT::GcodeLine &from{out.lines[i - 1]};
        if (line.text.rfind("M106 S", 0) == 0)
            fan = std::stod(line.text.substr(6)) / 2.55;
        else if (line.text.rfind("M107", 0) == 0)
            fan = 0.;
        if (line.kind == RT::MoveKind::Extrusion && line.type == "External perimeter" && line.layer > 0 &&
            std::abs(line.z - out.z[line.layer]) < 1e-3)
            result[line.layer].push_back({{from.x, from.y}, {line.x, line.y}, line.f / 60., fan,
                std::abs(from.z - line.z) < 1e-6});
    }
    return result;
}

// Of the external line of `off`, which has the speed and the fan of the settings, the mm which hang over, and how
// many of them the route prints at the same speed and fan, or faster, or with less fan.
struct Compared
{
    double overhang{0.}, same_speed{0.}, faster{0.}, same_fan{0.}, less_fan{0.}, missing{0.};
};
Compared compare_overhangs(const Output &routed, const Output &off, const double route_speed)
{
    Compared result;
    const auto pieces{external_pieces(routed)};
    for (const auto &[layer, normal] : external_pieces(off))
        for (const ExternalPiece &piece : normal) {
            const double length{(piece.b - piece.a).norm()};
            if (piece.speed > 0.9 * route_speed)
                continue;
            result.overhang += length;
            const Vec2d middle{(piece.a + piece.b) / 2.};
            // The external line of the route there; on its narrowed end and its ramp it passes twice.
            double speed{0.}, fan{100.};
            bool found{false};
            for (const ExternalPiece &of_route : pieces.at(layer)) {
                const Vec2d way{of_route.b - of_route.a};
                const double u{way.squaredNorm() > 0. ?
                    std::clamp((middle - of_route.a).dot(way) / way.squaredNorm(), 0., 1.) : 0.};
                if ((of_route.a + way * u - middle).norm() > 0.01)
                    continue;
                found = true;
                speed = std::max(speed, of_route.speed);
                fan = std::min(fan, of_route.fan);
            }
            if (!found) {
                result.missing += length;
                continue;
            }
            const double expected{std::min(piece.speed, route_speed)};
            result.same_speed += std::abs(speed - expected) < 0.05 ? length : 0.;
            result.faster += speed > expected + 0.05 ? length : 0.;
            result.same_fan += std::abs(fan - piece.fan) < 1. ? length : 0.;
            // The fan falls only in steps of more than 3 %.
            result.less_fan += fan < piece.fan - 4. ? length : 0.;
        }
    return result;
}

} // namespace

TEST_CASE("Routes interactions: overhanging stretches of a route have the speed and fan of a normal print",
          "[Routes][Interactions]")
{
    const Items options{{"enable_dynamic_overhang_speeds", "1"}, {"overhang_speed_0", "6"}, {"overhang_speed_1", "9"},
        {"overhang_speed_2", "12"}, {"overhang_speed_3", "50%"}, {"enable_dynamic_fan_speeds", "1"},
        {"overhang_fan_speed_0", "100"}, {"overhang_fan_speed_1", "90"}, {"overhang_fan_speed_2", "80"},
        {"overhang_fan_speed_3", "60"}};
    for (const Case &c : cases()) {
        if (c.part->thin)
            continue;
        INFO(c.name());
        const AddVolumes solid{leaning(35.)};
        const Output off{run_slicer(off_of(c, options), solid)};
        const Output out{run_slicer(config_of(c, options), solid)};
        check_routes(out, *c.route, false);
        const Compared compared{compare_overhangs(out, off, 30.)};
        INFO("mm overhanging " << compared.overhang << ", same speed " << compared.same_speed << ", faster "
             << compared.faster << ", same fan " << compared.same_fan << ", less fan " << compared.less_fan
             << ", not found " << compared.missing);
        CHECK(compared.overhang > 100.);
        // The rest is on the links, where the path is not on the line or is slowed for another reason.
        CHECK(compared.same_speed > 0.9 * compared.overhang);
        CHECK(compared.same_fan > 0.9 * compared.overhang);
        CHECK(compared.faster < 0.01 * compared.overhang);
        CHECK(compared.less_fan < 0.01 * compared.overhang);
        // Nowhere is the external line above its speed; where nothing hangs over it has that.
        double highest{0.};
        for (const auto &[key, runs] : out.walls)
            if (key.first > 0)
                for (const Run &run : runs)
                    for (std::size_t i = run.first; i <= run.last; ++i)
                        if (RT::is_wall(out.lines[i]) && out.lines[i].type == "External perimeter")
                            highest = std::max(highest, out.lines[i].f / 60.);
        CHECK(highest == Approx(30.).margin(0.01));
        CHECK_FALSE(out.has(";_"));

        // Where the outer line is laid before its inner neighbour, that is said.
        std::string warnings;
        for (const std::string &warning : route_warnings_of(out))
            warnings += warning;
        INFO(warnings);
        CHECK(has(warnings, "hangs over") == !c.route->lowered);
        CHECK_FALSE(has(warnings, "printed normally"));
        const auto upright{run_slicer(config_of(c, options), *c.part)};
        for (const std::string &warning : route_warnings_of(upright))
            CHECK_FALSE(has(warning, "hangs over"));
    }
}

TEST_CASE("Routes interactions: overhang attributes do not move or thin a route", "[Routes][Interactions]")
{
    // The same places and plastic with a speed of overhangs which slows nothing, and with one which does.
    for (const Case &c : cases()) {
        INFO(c.name());
        const AddVolumes overhanging{mesh_volume(cone(45., c.part->thin ? 1.7 : 0.))};
        const auto with_speed = [&](const std::string &speed) {
            const Output out{run_slicer(config_of(c, {{"enable_dynamic_overhang_speeds", "1"},
                {"overhang_speed_0", speed}, {"overhang_speed_1", speed}, {"overhang_speed_2", speed},
                {"overhang_speed_3", speed}}), overhanging)};
            return moves_of(out, [](const int layer) { return layer > 0; });
        };
        CHECK(with_speed("10") == with_speed("200"));
    }
}

namespace {

// STEP-13: the outer line of these walls hangs out further than that of any route before.
TEST_CASE("Routes interactions: a route whose outer line hangs out by more than half has the speed and fan of a "
          "normal print", "[Routes][Interactions]")
{
    const Items options{{"enable_dynamic_overhang_speeds", "1"}, {"overhang_speed_0", "6"}, {"overhang_speed_1", "9"},
        {"overhang_speed_2", "12"}, {"overhang_speed_3", "50%"}, {"enable_dynamic_fan_speeds", "1"},
        {"overhang_fan_speed_0", "100"}, {"overhang_fan_speed_1", "90"}, {"overhang_fan_speed_2", "80"},
        {"overhang_fan_speed_3", "60"}};
    // 63 % of the outer line over air.
    const AddVolumes solid{mesh_volume(cone(55.))};
    for (const RouteUnderTest &route : built_routes) {
        if (!route.lowered)
            continue;
        for (const std::string generator : {"classic", "arachne"}) {
            INFO(route.name << ", " << generator);
            const Output off{run_slicer(config_of("off", generator, options), solid)};
            const Output out{run_slicer(config_of(route.name, generator, options), solid)};
            check_routes(out, route, false);
            const Compared compared{compare_overhangs(out, off, 30.)};
            INFO("mm overhanging " << compared.overhang << ", same speed " << compared.same_speed << ", faster "
                 << compared.faster << ", same fan " << compared.same_fan << ", less fan " << compared.less_fan
                 << ", not found " << compared.missing);
            CHECK(compared.overhang > 400.);
            CHECK(compared.same_speed > 0.9 * compared.overhang);
            CHECK(compared.same_fan > 0.9 * compared.overhang);
            CHECK(compared.faster < 0.01 * compared.overhang);
            CHECK(compared.less_fan < 0.01 * compared.overhang);

            // The lower halves of the inner lines are there before the outer line.
            for (int layer = 1; layer < out.layers(); ++layer) {
                INFO("layer " << layer);
                std::size_t last_lower{0}, first_outer{out.lines.size()};
                for (std::size_t i = 1; i < out.lines.size(); ++i) {
                    const RT::GcodeLine &line{out.lines[i]};
                    if (line.layer != layer || !RT::is_wall(line) || std::abs(line.z - out.lines[i - 1].z) > 1e-6)
                        continue;
                    if (std::abs(line.z - (out.z[layer] - 0.1)) < 1e-3)
                        last_lower = i;
                    else if (line.type == "External perimeter" && std::abs(line.z - out.z[layer]) < 1e-3)
                        first_outer = std::min(first_outer, i);
                }
                REQUIRE(last_lower > 0);
                REQUIRE(first_outer < out.lines.size());
                CHECK(last_lower < first_outer);
            }
        }
    }
}

// Nothing hangs over in a tube. A 1.7 mm wall is one route, a 6 mm wall two: its contour and its hole.
void check_tubes_routed(const Items &items)
{
    for (const RouteUnderTest &route : built_routes) {
        for (const double wall : {1.7, 6.}) {
            if (wall < 2. && !route.thin_walls)
                continue;
            for (const char *generator : {"classic", "arachne"}) {
                INFO(route.name << ", " << generator << ", wall " << wall);
                const Output out{run_slicer(
                    config_of(route.name, generator, items), SeamOffsetTest::ring(wall, 15., 1.6))};
                const std::size_t walls{wall < 2. ? 1u : 2u};
                std::string warnings; // why a wall is printed normally
                for (const std::string &warning : route_warnings_of(out))
                    warnings += warning;
                INFO(warnings);
                for (int layer = 1; layer < out.layers(); ++layer) {
                    INFO("layer " << layer);
                    CHECK(runs_on(out, layer) == walls);
                }
            }
        }
    }
}

} // namespace

TEST_CASE("Routes interactions: dynamic overhang speed leaves a vertical hole routed", "[Routes][Interactions]")
{
    check_tubes_routed({{"enable_dynamic_overhang_speeds", "1"}});
}

TEST_CASE("Routes interactions: dynamic fan speed leaves a vertical hole routed", "[Routes][Interactions]")
{
    Items fan{dynamic_overhang};
    fan.erase(fan.begin()); // the speed option
    check_tubes_routed(fan);
}

TEST_CASE("Routes interactions: an offset of 0 changes nothing and is warned about", "[Routes][Interactions]")
{
    for (const Case &c : cases()) {
        if (std::string(c.route->name) == "half_height")
            continue; // needs no offset, see "Routes planner: Half height needs no internal seam offset"
        INFO(c.name());
        const Items zero{{"internal_seam_offset", "0"}};
        const Output out{run_slicer(config_of(c, zero), *c.part)};
        const Output off{run_slicer(off_of(c, zero), *c.part)};
        CHECK(RT::body_of(out.gcode) == RT::body_of(off.gcode));
        const std::vector<std::string> warnings{route_warnings_of(out)};
        REQUIRE(warnings.size() == 1);
        CHECK(warnings.front().find("The internal seam offset is 0 on") != std::string::npos);
        CHECK(route_warnings_of(off).empty());
    }
}

TEST_CASE("Routes interactions: the external joint is where the seam method puts it", "[Routes][Interactions]")
{
    struct Method
    {
        const char *name;
        Items items;
        bool painted{false}, scarf{false}, moves{false}; // moves: the seam differs between layers
    };
    const auto rotating = [](const char *define_by, const char *order, const char *holes) {
        return Items{{"seam_position", "rotating"}, {"seam_rotation_define_by", define_by},
                     {"seam_rotation_count", "5"}, {"seam_rotation_step", "37"},
                     {"seam_rotation_order", order}, {"seam_rotation_hole_offset", holes}};
    };
    const std::vector<Method> methods{
        {"aligned", {{"seam_position", "aligned"}}},
        {"rear", {{"seam_position", "rear"}}},
        {"random", {{"seam_position", "random"}}, false, false, true},
        {"nearest", {{"seam_position", "nearest"}}},
        {"rotating, count, spread", rotating("count", "spread", "opposite"), false, false, true},
        {"rotating, count, sequential", rotating("count", "sequential", "same"), false, false, true},
        {"rotating, degrees, spread", rotating("degrees", "spread", "same"), false, false, true},
        {"rotating, degrees, sequential", rotating("degrees", "sequential", "opposite"), false, false, true},
        {"painted", {{"seam_position", "aligned"}}, true},
        {"scarf on contours", {{"seam_position", "rear"}, {"scarf_seam_placement", "contours"}}, false, true},
        {"scarf everywhere", {{"seam_position", "aligned"}, {"scarf_seam_placement", "everywhere"}}, false, true},
    };
    for (const Case &c : cases()) {
        for (const Method &method : methods) {
            INFO(c.name() << ", " << method.name);
            const AddVolumes add = [&c, &method](ModelObject &object) {
                ModelVolume *volume{object.add_volume(TriangleMesh{c.part->mesh})};
                if (method.painted)
                    paint_seam(*volume, 10.);
            };
            const Output out{run_slicer(config_of(c, method.items), add)};
            const Output off{run_slicer(off_of(c, method.items), add)};
            check_routes(out, *c.route);
            bool scarfed{false}, moved{false};
            std::optional<double> first;
            for (int layer = 1; layer < out.layers(); ++layer) {
                if (runs_on(out, layer) != 1)
                    continue;
                const double joint{c.route->lowered ? ramp_start_angle(out, layer, c.part->thin) :
                                                      joint_angle(out, layer, c.part->thin)};
                const double seam{method_angle(off, layer, c.part->thin, &scarfed)};
                INFO("layer " << layer << ": joint at " << joint * 180. / PI << " deg, method at "
                              << seam * 180. / PI << " deg");
                CHECK(std::abs(wrapped(joint - seam)) * 9.8 < 0.3);
                if (method.painted)
                    CHECK(std::abs(wrapped(joint - PI / 2.)) * 180. / PI < 8.);
                if (!first)
                    first = seam;
                moved = moved || std::abs(wrapped(seam - *first)) > 0.3;
            }
            CHECK(scarfed == method.scarf);
            if (method.moves)
                CHECK(moved);
        }
    }
}

TEST_CASE("Routes interactions: support, brim, raft and skirt", "[Routes][Interactions]")
{
    struct Extra
    {
        const char *name;
        Items items;
        const char *type; // what shows that the feature is there
    };
    const std::vector<Extra> extras{
        {"skirt", {{"skirts", "1"}, {"skirt_distance", "2"}, {"skirt_height", "3"}}, ";TYPE:Skirt/Brim"},
        {"brim", {{"brim_width", "5"}}, ";TYPE:Skirt/Brim"},
        {"raft", {{"raft_layers", "3"}}, ";TYPE:Support material"},
    };
    for (const Case &c : cases()) {
        for (const Extra &extra : extras) {
            INFO(c.name() << ", " << extra.name);
            const Output out{run_slicer(config_of(c, extra.items), *c.part)};
            CHECK(out.has(extra.type));
            REQUIRE(out.first_wall_layer() == (std::string(extra.name) == "raft" ? 3 : 0));
            CHECK(runs_on(out, out.first_wall_layer()) > 1);
            check_routes(out, *c.route);
        }
    }
    // Support under the disk of a mushroom touches the walls of its stem. No route that stays at full
    // height minds it; a lowered one is kept where support stands higher than its nozzle, and warns (STEP-38).
    // The first layer of the disk hangs over and is normal.
    for (const RouteUnderTest &route : built_routes) {
        for (const char *generator : {"classic", "arachne"}) {
            for (const char *raft : {"0", "2"}) {
                INFO(route.name << ", " << generator << ", raft layers " << raft);
                const Items items{{"support_material", "1"}, {"support_material_auto", "1"}, {"raft_layers", raft}};
                const Output out{run_slicer(config_of(route.name, generator, items), mushroom())};
                const Output off{run_slicer(config_of("off", generator, items), mushroom())};
                CHECK(out.has(";TYPE:Support material"));
                std::vector<int> wall_layers;
                for (const auto &[key, runs] : out.walls)
                    wall_layers.push_back(key.first);
                REQUIRE(wall_layers.size() == 15);
                std::size_t beside{0}, clear{0};
                for (std::size_t i = 0; i < wall_layers.size(); ++i) {
                    const int layer{wall_layers[i]};
                    INFO("object layer " << i);
                    if (i == 0 || i == 10) {
                        const auto only = [layer](const int at) { return at == layer; };
                        CHECK(runs_on(out, layer) > 1);
                        if (i == 10)
                            CHECK(moves_of(out, only) == moves_of(off, only));
                    } else {
                        ++(route.lowered && support_beside(off, layer) ? beside : clear);
                        check_route(out, layer, route);
                    }
                }
                if (route.lowered) {
                    CHECK(beside > 0);
                    CHECK(clear > 0);
                    CHECK(warns_too_close(out));
                    const CloseMoves close{lowered_moves_too_close(out)};
                    CHECK(close.moves > 0);
                    // Half of the 0.2 mm layer, which is what the warning promises.
                    CHECK(close.height <= 0.1 + 1e-3);
                }
            }
        }
    }
}

TEST_CASE("Routes interactions: a lowered route beside a close skirt is kept and warned about",
    "[Routes][Interactions]")
{
    // A skirt of 3 layers, 0.2 mm from the cylinder: it stands higher than the lowered nozzle on layers 1
    // and 2 only.
    for (const Case &c : cases()) {
        if (!c.route->lowered || c.part->thin)
            continue;
        INFO(c.name());
        const Output out{run_slicer(
            config_of(c, {{"skirts", "1"}, {"skirt_distance", "0.2"}, {"skirt_height", "3"}}), *c.part)};
        CHECK(out.has(";TYPE:Skirt/Brim"));
        for (int layer = 1; layer < out.layers(); ++layer) {
            INFO("layer " << layer);
            check_route(out, layer, *c.route);
        }
        CHECK(warns_too_close(out));
        const CloseMoves close{lowered_moves_too_close(out)};
        CHECK(close.moves > 0);
        CHECK(close.height <= 0.1 + 1e-3);
    }
}

TEST_CASE("Routes interactions: every wall once with instances, two extruders, wipe into object and in turn",
          "[Routes][Interactions]")
{
    const Items two_extruders{
        {"nozzle_diameter", "0.4,0.4"},
        {"extruder_offset", "0x0,0x0"},
        {"filament_diameter", "1.75,1.75"},
        {"temperature", "200,200"},
        {"first_layer_temperature", "200,200"},
    };
    const auto with = [](Items items, const Items &more) {
        items.insert(items.end(), more.begin(), more.end());
        return items;
    };
    for (const Case &c : cases()) {
        // Every wall of every instance on every layer above the first: one route with the planned plastic.
        // The instance `normal` is printed as with Off, in `off`.
        const auto check_once = [&c](const Output &out, const std::size_t instances, const int normal = -1,
                                    const Output *off = nullptr) {
            REQUIRE(out.centres.size() == instances);
            REQUIRE(out.walls.size() == instances * 8);
            const RT::Planned planned{out.sliced->print};
            // In turn the layers of the objects follow each other: count the wall layers of each instance.
            std::vector<int> seen(instances, 0);
            for (const auto &[key, runs] : out.walls) {
                const auto &[layer, instance]{key};
                const int object_layer{seen[instance]++};
                if (object_layer == 0)
                    continue;
                INFO("layer " << layer << ", instance " << instance);
                if (instance == normal) {
                    CHECK(runs_on(out, layer, instance) > 1);
                    CHECK(runs_on(out, layer, instance) == runs_on(*off, layer, instance));
                    CHECK(filament_volume(out, layer, instance) ==
                          Approx(filament_volume(*off, layer, instance)).epsilon(0.005));
                    continue;
                }
                check_route(out, layer, *c.route, instance);
                CHECK(filament_volume(out, layer, instance) ==
                      Approx(planned_volume(planned, out, object_layer)).epsilon(0.005));
            }
        };
        const AddVolumes mesh{mesh_volume(c.part->mesh)};
        {
            INFO(c.name() << ", three instances");
            const AddVolumes three = [&c](ModelObject &object) {
                object.add_volume(TriangleMesh{c.part->mesh});
                object.add_instance()->set_offset(Vec3d(60., 100., 0.));
                object.add_instance()->set_offset(Vec3d(140., 100., 0.));
            };
            check_once(run_slicer(config_of(c), three), 3);
        }
        for (const bool tower : {false, true}) {
            INFO(c.name() << ", two extruders, wipe tower " << tower);
            Object second{mesh, {140., 100.}};
            second.overrides = {{"extruder", "2"}};
            const Items wipe{{"wipe_tower", tower ? "1" : "0"}, {"single_extruder_multi_material", tower ? "1" : "0"}};
            const Output out{run_slicer(config_of(c, with(two_extruders, wipe)), {Object{mesh, {60., 100.}}, second})};
            CHECK(out.has("\nT1"));
            check_once(out, 2);
        }
        {
            INFO(c.name() << ", wipe into object");
            Object second{mesh, {140., 100.}};
            second.overrides = {{"extruder", "2"}};
            Object purged{mesh, {100., 140.}};
            purged.overrides = {{"wipe_into_objects", "1"}, {"extruder", "1"}};
            const Items wipe{{"wipe_tower", "1"}, {"single_extruder_multi_material", "1"}};
            const std::vector<Object> objects{Object{mesh, {60., 100.}}, second, purged};
            const Output out{run_slicer(config_of(c, with(two_extruders, wipe)), objects)};
            std::size_t purged_instance{0};
            for (std::size_t i = 0; i < out.centres.size(); ++i)
                if ((out.centres[i] - Vec2d{100., 140.}).norm() < 1.)
                    purged_instance = i;
            if (c.route->lowered) {
                // What is purged into an object may stand beside the lowered nozzle: that object is normal.
                const Output off{run_slicer(off_of(c, with(two_extruders, wipe)), objects)};
                check_once(out, 3, int(purged_instance), &off);
                std::size_t told{0};
                for (const std::string &warning : route_warnings_of(out))
                    told += warning.find("Infill can be printed before the perimeters") != std::string::npos &&
                        warning.find("wiping into the infill or the object") != std::string::npos;
                CHECK(told == 1);
            } else {
                check_once(out, 3);
            }
            // The purged object was printed with the other tool on some layer: purging did happen.
            std::size_t with_other_tool{0};
            for (const auto &[key, runs] : out.walls)
                if (key.second == int(purged_instance) && runs.front().tool == 1)
                    ++with_other_tool;
            CHECK(with_other_tool > 0);
        }
        {
            INFO(c.name() << ", one object after the other");
            const Output out{run_slicer(config_of(c, {{"complete_objects", "1"}}),
                {Object{mesh, {50., 100.}}, Object{mesh, {150., 100.}}})};
            REQUIRE(out.layers() == 16);
            check_once(out, 2);
        }
    }
}

TEST_CASE("Routes interactions: two-pass bridge layers are printed normally", "[Routes][Interactions]")
{
    // The first layer of the disk of a mushroom is layer 10: its wall hangs over, its ring is bridged.
    for (const RouteUnderTest &route : built_routes) {
        for (const char *generator : {"classic", "arachne"}) {
            for (const std::string scope : {"disabled", "bridge_infill_only", "bridge_infill_and_perims",
                     "crosshatch_infill_only", "crosshatch_infill_and_perims"}) {
                INFO(route.name << ", " << generator << ", " << scope);
                const Items items{{"two_pass_bridge_scope", scope}, {"bottom_solid_layers", "1"}};
                const Output out{run_slicer(config_of(route.name, generator, items), mushroom())};
                const Output off{run_slicer(config_of("off", generator, items), mushroom())};
                CHECK(out.has("bridge pass Z") == (scope != "disabled"));
                REQUIRE(out.layers() == 15);
                const auto bridge = [](const int layer) { return layer == 10; };
                CHECK(moves_of(out, bridge) == moves_of(off, bridge));
                for (int layer = 1; layer < out.layers(); ++layer)
                    if (layer != 10)
                        check_route(out, layer, route);
            }
        }
    }
}

TEST_CASE("Routes interactions: infill combining leaves a route as it is", "[Routes][Interactions]")
{
    const std::vector<Items> combinings{
        {{"infill_every_layers", "2"}},
        {{"automatic_infill_combination", "1"}},
    };
    for (const Case &c : cases()) {
        for (const Items &combining : combinings) {
            INFO(c.name() << ", " << combining.front().first);
            Items items{{"fill_density", "20%"}};
            const Output plain{run_slicer(config_of(c, items), *c.part)};
            items.insert(items.end(), combining.begin(), combining.end());
            const Output out{run_slicer(config_of(c, items), *c.part)};
            check_routes(out, *c.route);
            const auto all = [](int) { return true; };
            CHECK(moves_of(out, all) == moves_of(plain, all));
            if (!c.part->thin)
                CHECK(out.has(";HEIGHT:0.4"));
        }
    }
}

TEST_CASE("Routes interactions: combined perimeters, sub-layers and spiral vase are as with Off",
          "[Routes][Interactions]")
{
    struct Feature
    {
        const char *name;
        Items base, feature;
        bool arachne_only{false};
    };
    const std::vector<Feature> features{
        {"perimeters combined every 2 layers", {},
         {{"first_internal_perimeter_every_layers", "2"}, {"second_internal_perimeter_every_layers", "2"}}},
        {"automatic perimeter combining", {{"layer_height", "0.1"}},
         {{"automatic_internal_perimeters_combination", "1"}, {"first_internal_perimeter_every_layers", "2"},
          {"second_internal_perimeter_every_layers", "2"}}},
        {"external sub-layers", {}, {{"external_perimeter_sublayers", "2"}}, true},
        {"spiral vase", {{"perimeters", "1"}}, {{"spiral_vase", "1"}}},
    };
    for (const Case &c : cases()) {
        for (const Feature &feature : features) {
            if (feature.arachne_only && c.generator != "arachne")
                continue;
            INFO(c.name() << ", " << feature.name);
            Items items{feature.base};
            items.insert(items.end(), feature.feature.begin(), feature.feature.end());
            const Output out{run_slicer(config_of(c, items), *c.part)};
            const Output off{run_slicer(off_of(c, items), *c.part)};
            CHECK(RT::body_of(out.gcode) == RT::body_of(off.gcode));
            // The feature acts.
            CHECK(RT::body_of(off.gcode) != RT::body_of(run_slicer(off_of(c, feature.base), *c.part).gcode));
        }
    }
}

TEST_CASE("Routes interactions: a wall with fuzzy skin is printed normally", "[Routes][Interactions]")
{
    // The points of fuzzy skin differ between two slices of one process: walls are compared by their
    // count and plastic.
    for (const Case &c : cases()) {
        for (const std::string fuzzy : {"external", "all"}) {
            INFO(c.name() << ", " << fuzzy);
            const Items items{{"fuzzy_skin", fuzzy}};
            const Output out{run_slicer(config_of(c, items), *c.part)};
            const Output off{run_slicer(off_of(c, items), *c.part)};
            REQUIRE(out.layers() == off.layers());
            for (int layer = 0; layer < out.layers(); ++layer) {
                INFO("layer " << layer);
                CHECK(runs_on(out, layer) == runs_on(off, layer));
                CHECK(runs_on(out, layer) > 1);
                CHECK(filament_volume(out, layer) == Approx(filament_volume(off, layer)).epsilon(0.02));
            }
        }
    }
}

TEST_CASE("Routes interactions: the warning names fuzzy skin as the reason", "[Routes][Interactions]")
{
    // 0.3 mm is the default thickness.
    for (const Case &c : cases()) {
        for (const std::string thickness : {"0.05", "0.3"}) {
            for (const std::string fuzzy : {"external", "all"}) {
                INFO(c.name() << ", " << fuzzy << ", " << thickness << " mm");
                const Output out{run_slicer(
                    config_of(c, {{"fuzzy_skin", fuzzy}, {"fuzzy_skin_thickness", thickness}}), *c.part)};
                const std::vector<std::string> warnings{route_warnings_of(out)};
                REQUIRE_FALSE(warnings.empty());
                INFO(warnings.front());
                CHECK(warnings.front().find("Fuzzy skin") != std::string::npos);
            }
        }
    }
}

TEST_CASE("Routes interactions: the print order of the loops has no effect inside a route", "[Routes][Interactions]")
{
    const std::vector<Items> orders{
        {{"first_internal_perimeter_last", "1"}},
        {{"external_perimeters_first", "1"}},
        {{"reverse_internal_perimeters", "1"}, {"reverse_internal_perimeters_at", "2"}},
        {{"reverse_internal_perimeters", "1"}, {"reverse_internal_perimeters_at", "3"}},
        {{"first_internal_perimeter_last", "1"}, {"external_perimeters_first", "1"},
         {"reverse_internal_perimeters", "1"}},
    };
    const auto above = [](const int layer) { return layer > 0; };
    const auto first = [](const int layer) { return layer == 0; };
    // A cylinder of 5 perimeters, so that there is an order to change, and the thin ring.
    for (const Case &c : cases()) {
        const Items base{{"perimeters", c.part->thin ? "3" : "5"}};
        const Output plain{run_slicer(config_of(c, base), *c.part)};
        const Output off_plain{run_slicer(off_of(c, base), *c.part)};
        bool acts{false};
        for (const Items &order : orders) {
            Items items{base};
            items.insert(items.end(), order.begin(), order.end());
            std::string name;
            for (const auto &[key, value] : order)
                name += " " + key + "=" + value;
            INFO(c.name() << "," << name);
            const Output out{run_slicer(config_of(c, items), *c.part)};
            const Output off{run_slicer(off_of(c, items), *c.part)};
            check_routes(out, *c.route);
            CHECK(moves_of(out, above) == moves_of(plain, above));
            CHECK(moves_of(out, first) == moves_of(off, first));
            acts = acts || moves_of(off, above) != moves_of(off_plain, above);
        }
        INFO(c.name());
        CHECK(acts);
    }
}

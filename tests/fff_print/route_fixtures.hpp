#ifndef route_fixtures_hpp_
#define route_fixtures_hpp_

// Continuous routes: what the tests of routes in the G-code share.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "test_data.hpp"

namespace RouteTest {

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;

using Items = std::vector<std::pair<std::string, std::string>>;

// A cylinder wall of three perimeters and nothing else, each role with its own speed, acceleration
// and temperature. No cooling slowdown.
inline DynamicPrintConfig config_with(const Items &items)
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config_with({
        {"perimeters", "3"},
        {"layer_height", "0.2"},
        {"first_layer_height", "0.2"},
        {"nozzle_diameter", "0.4"},
        {"perimeter_extrusion_width", "0.45"},
        {"external_perimeter_extrusion_width", "0.45"},
        {"first_layer_extrusion_width", "0.45"},
        {"top_one_perimeter_type", "none"},
        {"top_solid_layers", "0"},
        {"bottom_solid_layers", "0"},
        {"fill_density", "0"},
        {"skirts", "0"},
        {"overhangs", "1"},
        {"seam_position", "aligned"},
        {"continuous_route", "half_loops"},
        {"internal_seam_offset", "50%"},
        {"cooling", "0"},
        {"external_perimeter_speed", "30"},
        {"first_internal_perimeter_speed", "35"},
        {"second_internal_perimeter_speed", "40"},
        {"perimeter_speed", "45"},
        {"default_acceleration", "1000"},
        {"external_perimeter_acceleration", "800"},
        {"first_internal_perimeter_acceleration", "1200"},
        {"second_internal_perimeter_acceleration", "1500"},
        {"perimeter_acceleration", "1700"},
        {"temperature", "200"},
        {"first_layer_temperature", "200"},
        {"enable_temperature_offsets", "1"},
        {"external_perimeter_temperature_offset", "-10"},
        {"first_internal_perimeter_temperature_offset", "5"},
        {"second_internal_perimeter_temperature_offset", "10"},
        {"gcode_comments", "1"},
    })};
    // full_print_config() holds lists of enums as ConfigOptionEnums<T>, which reads any name as the first value. The
    // slicer itself has ConfigOptionEnumsGeneric there.
    for (const std::string &key : config.keys())
        if (config.option(key)->type() == coEnums)
            config.set_key_value(key, print_config_def.get(key)->create_default_option());
    for (const auto &[key, value] : items)
        config.set_deserialize_strict(key, value);
    return config;
}

// A processed print and its G-code.
struct Sliced
{
    Print print;
    Model model;
    DynamicPrintConfig config;
    std::string gcode;
};

inline std::unique_ptr<Sliced> slice_mesh(
    const DynamicPrintConfig &config, TriangleMesh mesh, const unsigned instances = 1)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config;
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config, false, instances);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

inline std::unique_ptr<Sliced> slice(
    const DynamicPrintConfig &config, const double radius = 10., const unsigned instances = 1)
{
    return slice_mesh(config, make_cylinder(radius, 2.), instances);
}

// The routes as the export of this print plans them.
struct Planned
{
    Seams::Placer placer;
    Planner planner;

    explicit Planned(const Print &print)
    {
        placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
        planner.init(print, placer, print.config(), []() {});
    }
};

// The route of the only island of a layer, or nullptr.
inline const Route *route_of(const Print &print, const Planner &planner, const std::size_t layer_index)
{
    const Layer &layer{*print.objects().front()->layers()[layer_index]};
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *loop : island->entities)
                    if (const Route *route{planner.find(loop)})
                        return route;
    return nullptr;
}

// mm3 the path of a route asks for.
inline double volume_of(const Route &route)
{
    double volume{0.};
    for (const GCode::SmoothPathElement &element : route.path)
        for (std::size_t i = 1; i < element.path.size(); ++i)
            volume += unscaled((element.path[i].point - element.path[i - 1].point).cast<double>().norm()) *
                element.path_attributes.mm3_per_mm * element.path[i].e_fraction;
    return volume;
}

enum class MoveKind { Extrusion, Travel, Retraction, Acceleration, Temperature, Other };

// One line of G-code with the state after it.
struct GcodeLine
{
    MoveKind kind{MoveKind::Other};
    std::string text;
    std::string type;        // of the last ";TYPE:"
    int layer{-1};           // counted from the ";LAYER_CHANGE" lines, 0 = first layer
    double x{}, y{}, z{};    // mm
    double e{};              // mm of filament this line moves
    double f{};              // mm/min in effect
    double acceleration{};   // M204 in effect, 0: none yet
    double temperature{};    // M104/M109 in effect, 0: none yet
};

inline std::vector<GcodeLine> parse(const std::string &gcode)
{
    std::vector<GcodeLine> lines;
    GcodeLine state;
    double e_position{0.};
    bool relative{false};
    std::istringstream stream{gcode};
    for (std::string text; std::getline(stream, text);) {
        if (text.rfind("; prusaslicer_config = begin", 0) == 0)
            break;
        state.text = text;
        state.kind = MoveKind::Other;
        state.e = 0.;
        if (text == ";LAYER_CHANGE")
            ++state.layer;
        else if (text.rfind(";TYPE:", 0) == 0)
            state.type = text.substr(6);
        std::istringstream words{text.substr(0, text.find(';'))};
        std::string command;
        words >> command;
        bool moves_xy{false}, moves_z{false}, has_e{false};
        double s{0.}, e{0.};
        for (std::string word; words >> word;) {
            const double value{std::stod(word.substr(1))};
            switch (word.front()) {
            case 'X': state.x = value; moves_xy = true; break;
            case 'Y': state.y = value; moves_xy = true; break;
            case 'Z': state.z = value; moves_z = true; break;
            case 'E': e = value; has_e = true; break;
            case 'F': state.f = value; break;
            case 'S':
            case 'P': s = value; break;
            default: break;
            }
        }
        if (command == "M82") {
            relative = false;
        } else if (command == "M83") {
            relative = true;
        } else if (command == "G92") {
            if (has_e)
                e_position = e;
        } else if (command == "M204") {
            state.kind = MoveKind::Acceleration;
            state.acceleration = s;
        } else if (command == "M104" || command == "M109") {
            state.kind = MoveKind::Temperature;
            state.temperature = s;
        } else if (command == "G10" || command == "G11") {
            state.kind = MoveKind::Retraction;
        } else if (command == "G0" || command == "G1") {
            if (has_e) {
                state.e = relative ? e : e - e_position;
                e_position = relative ? e_position + e : e;
            }
            if (moves_xy && state.e > 0.)
                state.kind = MoveKind::Extrusion;
            else if (moves_xy || moves_z)
                state.kind = MoveKind::Travel;
            else if (has_e)
                state.kind = MoveKind::Retraction;
        }
        lines.push_back(state);
    }
    return lines;
}

inline bool is_wall(const GcodeLine &line)
{
    return line.kind == MoveKind::Extrusion && line.type.find("erimeter") != std::string::npos;
}

// The stretch of the G-code from the first to the last wall extrusion of one instance on one layer.
struct WallRange
{
    std::size_t first, last; // line numbers
    bool empty{true};
};

// One range per centre, the instance a wall extrusion belongs to being the nearest one.
inline std::vector<WallRange> wall_ranges(
    const std::vector<GcodeLine> &lines, const int layer, const std::vector<Vec2d> &centres)
{
    std::vector<WallRange> ranges(centres.size(), WallRange{0, 0, true});
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (lines[i].layer != layer || !is_wall(lines[i]))
            continue;
        const Vec2d point{lines[i].x, lines[i].y};
        const std::size_t instance{std::size_t(std::min_element(centres.begin(), centres.end(),
            [&point](const Vec2d &a, const Vec2d &b) { return (a - point).norm() < (b - point).norm(); }) -
            centres.begin())};
        WallRange &range{ranges[instance]};
        if (range.empty)
            range = {i, i, false};
        range.last = i;
    }
    return ranges;
}

// G-code position of the middle of each instance.
inline std::vector<Vec2d> centres_of(const Print &print)
{
    std::vector<Vec2d> centres;
    for (const PrintInstance &instance : print.objects().front()->instances())
        centres.push_back(unscaled(instance.shift));
    return centres;
}

// What must not happen inside one unbroken extrusion.
struct Breaks
{
    std::size_t travels{0}, retractions{0}, waits{0}, speed_changes{0};
};

inline Breaks breaks_in(const std::vector<GcodeLine> &lines, const WallRange &range)
{
    Breaks breaks;
    for (std::size_t i = range.first; i <= range.last; ++i) {
        const GcodeLine &line{lines[i]};
        breaks.travels += line.kind == MoveKind::Travel;
        breaks.retractions += line.kind == MoveKind::Retraction;
        // M204 and M104 do not stop the head.
        breaks.waits += line.text.rfind("M109", 0) == 0 || line.text.rfind("G4", 0) == 0 ||
            line.text.rfind("M400", 0) == 0;
        breaks.speed_changes += std::abs(line.f - lines[range.first].f) > 0.01;
    }
    return breaks;
}

// mm3 extruded in a range.
inline double extruded_volume(const std::vector<GcodeLine> &lines, const WallRange &range, const DynamicPrintConfig &config)
{
    const double diameter{config.option<ConfigOptionFloats>("filament_diameter")->get_at(0)};
    double filament{0.};
    for (std::size_t i = range.first; i <= range.last; ++i)
        filament += lines[i].e;
    return filament * PI * diameter * diameter / 4.;
}

// The wall extrusions of a whole print: positions and filament.
inline std::vector<std::string> wall_moves(const std::vector<GcodeLine> &lines)
{
    std::vector<std::string> moves;
    for (const GcodeLine &line : lines)
        if (is_wall(line))
            moves.push_back(std::to_string(line.layer) + " " + std::to_string(line.x) + " " +
                std::to_string(line.y) + " " + std::to_string(line.e) + " " + line.type);
    return moves;
}

// The G-code without its date and without the settings at its end.
inline std::string body_of(const std::string &gcode)
{
    const std::size_t begin{gcode.find('\n') + 1};
    return gcode.substr(begin, gcode.find("; prusaslicer_config = begin") - begin);
}

// STEP-35: each line of a route runs at one speed and is slowed only on the links and the ramp. `moves`: the end (in
// the object) and the F of each extrusion of one wall, in print order. Returns how many of them end off the path of
// `route`, or are not at the highest F of their line although their part of the path is on no link and does not
// climb.
inline std::size_t slowed_off_limits(const std::vector<std::pair<Vec2d, double>> &moves, const Route &route)
{
    // The points of the path: whether the segment ending there may be slowed, and its line.
    struct At { Vec2d first; bool second; std::size_t loop; };
    std::vector<At> path;
    for (std::size_t i = 0; i < route.path.size(); ++i) {
        const bool limited{!route.limits.empty() &&
            (route.limits[i].bend < std::numeric_limits<double>::infinity() || route.limits[i].climbs)};
        for (std::size_t j = i == 0 ? 0 : 1; j < route.path[i].path.size(); ++j)
            path.push_back({unscaled(route.path[i].path[j].point), limited,
                route.limits.empty() ? 0 : route.limits[i].loop});
    }
    std::map<std::size_t, std::vector<double>> speeds; // of each line where nothing limits it
    std::size_t wrong{0}, next{1};
    for (const auto &[point, f] : moves) {
        std::size_t at{next};
        while (at < path.size() && (path[at].first - point).norm() > 0.0015)
            ++at;
        if (at == path.size()) {
            ++wrong;
            continue;
        }
        // Several points of the path may have become one move: it may be slow if one of them may.
        bool limited{false};
        for (std::size_t k = next; k <= at; ++k)
            limited = limited || path[k].second || path[k].loop != path[at].loop;
        if (!limited)
            speeds[path[at].loop].push_back(f);
        next = at + 1;
    }
    for (const auto &[loop, of] : speeds) {
        const double top{*std::max_element(of.begin(), of.end())};
        wrong += std::count_if(of.begin(), of.end(), [top](const double f) { return f < top - 0.01; });
    }
    return wrong;
}

// The one report of an object whose walls all take the same route.
inline const Report &only_report(const Planner &planner, const PrintObject *object)
{
    const Reports &reports{planner.reports().at(object)};
    if (reports.size() != 1)
        throw std::logic_error("not one report");
    return reports.begin()->second;
}

// Parts, and ways to look at their seams, which the tests of the join and of the seam of the layer below share.
// Apart, as other tests have shapes of the same names.
namespace Parts {

namespace Order = Slic3r::GCode::ExtrusionOrder;

using Change = std::function<void(ModelObject &)>;

inline std::unique_ptr<Sliced> processed(
    const Items &items, TriangleMesh mesh, const Change &change = {}, const unsigned copies = 1)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config, false, copies);
    if (change) {
        change(*sliced->model.objects.front());
        sliced->print.apply(sliced->model, sliced->config);
    }
    sliced->print.process();
    return sliced;
}

// Three perimeters, sparse infill and the seam at the rear, joined at the infill start or not.
inline Items joined(const std::string &route, const std::string &generator, const bool join, const Items &more = {})
{
    Items items{{"perimeter_generator", generator}, {"continuous_route", route}, {"fill_density", "20%"},
        {"solid_infill_below_area", "0"}, {"seam_position", "rear"}, {"retract_before_travel", "1.5"},
        {"retract_length", "0.8"}, {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"},
        {"continuous_route_join_at_infill", join ? "1" : "0"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// A polygon from z 0 to `height`.
inline TriangleMesh prism(const std::vector<Vec2d> &outline, const double height)
{
    ExPolygon shape;
    for (const Vec2d &point : outline)
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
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
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A block with a narrow fin which has a wider head: some of the fin's lines are in no path.
inline TriangleMesh finned()
{
    return prism({{0., 0.}, {14.45, 0.}, {14.45, 8.45}, {8.22, 8.45}, {8.22, 9.35}, {9.22, 9.35}, {9.22, 11.72},
                     {5.22, 11.72}, {5.22, 9.35}, {6.22, 9.35}, {6.22, 8.45}, {0., 8.45}},
        4.);
}

// Two blocks held together by a neck of 1.8 mm.
inline TriangleMesh necked()
{
    return prism({{0., 0.}, {15., 0.}, {15., 9.1}, {31., 9.1}, {31., 0.}, {46., 0.}, {46., 20.}, {31., 20.},
                     {31., 10.9}, {15., 10.9}, {15., 20.}, {0., 20.}},
        4.);
}

// The way of the travel moves of each layer, mm.
inline std::map<int, double> travels(const std::string &gcode)
{
    std::map<int, double> result;
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.e <= 0.)
            result[line.layer] += std::hypot(line.x - before.x, line.y - before.y);
        before = line;
    }
    return result;
}

// A cone which widens upwards, from z 0 to `height`.
inline TriangleMesh widening(const double bottom, const double top, const double height, const int sides = 180)
{
    indexed_triangle_set its;
    for (const auto &[radius, z] : {std::pair{bottom, 0.}, std::pair{top, height}})
        for (int i = 0; i < sides; ++i)
            its.vertices.emplace_back(float(radius * std::cos(2. * M_PI * i / sides)),
                float(radius * std::sin(2. * M_PI * i / sides)), float(z));
    const int below{2 * sides}, above{2 * sides + 1};
    its.vertices.emplace_back(0.f, 0.f, 0.f);
    its.vertices.emplace_back(0.f, 0.f, float(height));
    for (int i = 0; i < sides; ++i) {
        const int j{(i + 1) % sides};
        its.indices.emplace_back(i, j, sides + j);
        its.indices.emplace_back(i, sides + j, sides + i);
        its.indices.emplace_back(below, j, i);
        its.indices.emplace_back(above, sides + i, sides + j);
    }
    return TriangleMesh{its};
}

// A round tube from z 0 to `height`: a thin wall, both sides of which show.
inline TriangleMesh tube(const double outer, const double inner, const double height, const int sides = 180)
{
    ExPolygon shape;
    Polygon hole;
    for (int i = 0; i < sides; ++i) {
        const double angle{2. * M_PI * i / sides};
        shape.contour.points.emplace_back(Point::new_scale(outer * std::cos(angle), outer * std::sin(angle)));
        hole.points.emplace_back(Point::new_scale(inner * std::cos(-angle), inner * std::sin(-angle)));
    }
    shape.holes.push_back(hole);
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
    its_merge(its, wall_strip(shape.holes.front(), 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

struct Hole
{
    Vec2d centre;
    double radius;
};

// A rectangle from (0, 0) with round holes, from z 0 to `height`.
inline TriangleMesh plate(const double x, const double y, const std::vector<Hole> &holes, const double height = 2.,
    const int sides = 96)
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{0., 0.}, {x, 0.}, {x, y}, {0., y}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    for (const Hole &hole : holes) {
        Polygon of;
        for (int i = 0; i < sides; ++i) {
            const double angle{-2. * M_PI * i / sides};
            of.points.emplace_back(Point::new_scale(hole.centre.x() + hole.radius * std::cos(angle),
                hole.centre.y() + hole.radius * std::sin(angle)));
        }
        shape.holes.push_back(of);
    }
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
    for (const Polygon &of : shape.holes)
        its_merge(its, wall_strip(of, 0., height));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// A square of 30 mm with one hole of radius 4 mm a little off its middle.
inline TriangleMesh holed() { return plate(30., 30., {{{13., 16.}, 4.}}); }

// A square with a square hole, the hole's side half of that of the square.
inline TriangleMesh framed()
{
    ExPolygon shape;
    for (const Vec2d &point : {Vec2d{0., 0.}, {24., 0.}, {24., 24.}, {0., 24.}})
        shape.contour.points.emplace_back(Point::new_scale(point.x(), point.y()));
    Polygon hole;
    for (const Vec2d &point : {Vec2d{6., 6.}, {6., 18.}, {18., 18.}, {18., 6.}})
        hole.points.emplace_back(Point::new_scale(point.x(), point.y()));
    shape.holes.push_back(hole);
    indexed_triangle_set its;
    for (const double z : {0., 2.}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., 2.));
    for (const Polygon &of_hole : shape.holes)
        its_merge(its, wall_strip(of_hole, 0., 2.));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// The wall moves of each layer.
inline std::map<int, std::vector<std::string>> walls_of_layers(const std::string &gcode)
{
    std::map<int, std::vector<std::string>> result;
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line))
            result[line.layer].push_back(std::to_string(line.x) + " " + std::to_string(line.y) + " " +
                std::to_string(line.z) + " " + std::to_string(line.e) + " " + line.type);
    return result;
}

// The paths of the islands of a layer.
inline std::vector<const Route *> paths_of_layer(const Sliced &sliced, const Planner &planner, const std::size_t layer)
{
    std::vector<const Route *> result;
    for (const LayerRegion *region : sliced.print.objects().front()->layers()[layer]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const Route *route{planner.find(line)};
                        route != nullptr && std::find(result.begin(), result.end(), route) == result.end())
                        result.push_back(route);
    return result;
}

// Sliced with `state` painted on the side facets whose middle, in the object, `on` takes.
inline std::unique_ptr<Sliced> painted_in(const Items &items, TriangleMesh mesh, const TriangleStateType state,
    const std::function<bool(const Vec3d &)> &on, const unsigned copies = 1)
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    ModelObject *object{sliced->model.add_object()};
    object->name = "part.stl";
    ModelVolume *volume{object->add_volume(std::move(mesh))};
    for (unsigned copy = 0; copy < copies; ++copy)
        object->add_instance();
    TriangleSelector selector{volume->mesh()};
    const indexed_triangle_set &its{volume->mesh().its};
    std::size_t count{0};
    for (std::size_t i = 0; i < its.indices.size(); ++i) {
        const Vec3f &a{its.vertices[its.indices[i][0]]};
        const Vec3f &b{its.vertices[its.indices[i][1]]};
        const Vec3f &c{its.vertices[its.indices[i][2]]};
        // The volume has centred its mesh.
        const Vec3d middle{volume->get_matrix() * ((a + b + c) / 3.f).cast<double>()};
        if (std::abs((b - a).cross(c - a).normalized().z()) > .5f || !on(middle))
            continue;
        selector.set_facet(int(i), state);
        ++count;
    }
    REQUIRE(count > 0);
    REQUIRE(volume->seam_facets.set(selector));
    Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

inline std::unique_ptr<Sliced> painted_where(const Items &items, TriangleMesh mesh, const TriangleStateType state,
    const std::function<bool(const Vec2d &)> &on, const unsigned copies = 1)
{
    return painted_in(
        items, std::move(mesh), state, [&on](const Vec3d &middle) { return on(middle.head<2>()); }, copies);
}

// Sliced with an enforcer on the side facets whose middle lies within `around` of `seam`, in x and in y.
inline std::unique_ptr<Sliced> painted(const Items &items, TriangleMesh mesh, const Vec2d &seam, const Vec2d &around)
{
    return painted_where(items, std::move(mesh), TriangleStateType::ENFORCER,
        [seam, around](const Vec2d &middle) { return ((middle - seam).cwiseAbs() - around).maxCoeff() <= 0.; });
}

// Of each layer, where the lines of the outer perimeter start and end.
inline std::map<int, std::vector<Vec2d>> external_joints(const std::string &gcode)
{
    std::map<int, std::vector<Vec2d>> result;
    std::optional<Vec2d> on;
    int layer{-1};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        const bool external{line.e > 0. && line.layer == layer && line.type == "External perimeter" &&
            (line.x != before.x || line.y != before.y)};
        if (external && !on)
            result[line.layer].push_back({before.x, before.y});
        if (external)
            on = Vec2d{line.x, line.y};
        else if (on && (line.x != before.x || line.y != before.y || line.layer != layer)) {
            result[layer].push_back(*on);
            on.reset();
        }
        layer = line.layer;
        before = line;
    }
    return result;
}

// The same, the places of each layer in an order of their own: which path is printed first is not looked at.
inline std::map<int, std::vector<std::pair<double, double>>> external_places(const std::string &gcode)
{
    std::map<int, std::vector<std::pair<double, double>>> result;
    for (const auto &[layer, places] : external_joints(gcode)) {
        for (const Vec2d &place : places)
            result[layer].emplace_back(place.x(), place.y());
        std::sort(result[layer].begin(), result[layer].end());
    }
    return result;
}

inline bool prints_infill(const Sliced &sliced, const std::size_t layer)
{
    const Layer &of{*sliced.print.objects().front()->layers()[layer]};
    return std::any_of(of.lslices_ex.begin(), of.lslices_ex.end(), [&of](const LayerSlice &slice) {
        return std::any_of(slice.islands.begin(), slice.islands.end(), [&of](const LayerIsland &island) {
            return !Order::infill_starts(of, island, Point{0, 0}).empty();
        });
    });
}

// The routes of every layer above the first are there, each of them.
inline std::size_t layers_of(const Sliced &sliced) { return sliced.print.objects().front()->layers().size(); }

inline bool is_fill(const GcodeLine &line)
{
    return line.kind == MoveKind::Extrusion &&
        (line.type.find("infill") != std::string::npos || line.type == "Gap fill");
}

// From the last wall extrusion to the first fill extrusion which follows it.
struct Arrival
{
    Vec2d tip, from; // where the walls end and the infill starts
    bool retracted{false};
    double gap() const { return (from - tip).norm(); }
};

inline std::map<int, std::vector<Arrival>> arrivals(const std::string &gcode)
{
    std::map<int, std::vector<Arrival>> result;
    std::optional<Arrival> waiting;
    int layer{-1};
    GcodeLine before;
    for (const GcodeLine &line : parse(gcode)) {
        if (line.layer != layer)
            waiting.reset();
        layer = line.layer;
        if (is_wall(line)) {
            waiting = Arrival{{line.x, line.y}, {}, false};
        } else if (waiting) {
            waiting->retracted = waiting->retracted || line.e < 0. || line.text.rfind("G10", 0) == 0;
            if (is_fill(line)) {
                waiting->from = {before.x, before.y};
                result[layer].push_back(*waiting);
                waiting.reset();
            }
        }
        before = line;
    }
    return result;
}

} // namespace Parts

} // namespace RouteTest

#endif // route_fixtures_hpp_

#ifndef seam_offset_fixtures_hpp_
#define seam_offset_fixtures_hpp_

// Meshes, slicing and a G-code loop reader shared by the internal seam offset tests.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <initializer_list>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include "test_data.hpp"

namespace SeamOffsetTest {

using Slic3r::Vec2d;

// ---- Meshes: the volumes of one object, standing on the bed with their axis or corner at the origin.

using AddVolumes = std::function<void(Slic3r::ModelObject &)>;

inline AddVolumes cylinder(const double radius = 15., const double height = 1.)
{
    return [=](Slic3r::ModelObject &object) { object.add_volume(Slic3r::make_cylinder(radius, height)); };
}

// A tube: a cylinder with a negative volume inside. 180 faces each, so that the facets of both sides match.
inline AddVolumes ring(const double wall, const double radius = 15., const double height = 1.)
{
    return [=](Slic3r::ModelObject &object) {
        object.add_volume(Slic3r::make_cylinder(radius, height));
        Slic3r::TriangleMesh hole{Slic3r::make_cylinder(radius - wall, height + 2.)};
        hole.translate(0.f, 0.f, -1.f);
        object.add_volume(std::move(hole), Slic3r::ModelVolumeType::NEGATIVE_VOLUME);
    };
}

// An L: 30 x 30 mm with arms 10 mm wide.
inline AddVolumes l_shape(const double height = 2.)
{
    return [=](Slic3r::ModelObject &object) {
        object.add_volume(Slic3r::make_cube(30., 10., height));
        Slic3r::TriangleMesh arm{Slic3r::make_cube(10., 20., height)};
        arm.translate(0.f, 10.f, 0.f);
        object.add_volume(std::move(arm));
    };
}

// ---- Slicing

// 3 Arachne perimeters of one width on every layer, no infill, 0.2 mm layers.
inline Slic3r::DynamicPrintConfig gcode_config(
    std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> items
)
{
    Slic3r::DynamicPrintConfig config{Slic3r::DynamicPrintConfig::full_print_config()};
    config.set_deserialize_strict({
        {"perimeter_generator", "arachne"},
        {"perimeters", "3"},
        {"fill_density", "0"},
        {"skirts", "0"},
        {"cooling", "0"},
        {"arc_fitting", "disabled"},
        {"use_relative_e_distances", "1"},
        {"layer_gcode", "G92 E0\n"},
        {"layer_height", "0.2"},
        {"first_layer_height", "0.2"},
        {"min_layer_height", "0.07"},
        {"nozzle_diameter", "0.4"},
        {"perimeter_extrusion_width", "0.45"},
        {"external_perimeter_extrusion_width", "0.45"},
        {"first_layer_extrusion_width", "0.45"},
    });
    config.set_deserialize_strict(items);
    return config;
}

struct Object
{
    AddVolumes add_volumes;
    Vec2d position{100., 100.};
    // Per-object config values.
    std::vector<std::pair<std::string, std::string>> overrides{};
};

struct Sliced
{
    Slic3r::Model model;
    Slic3r::Print print;
};

// Applies the objects to a Print, which is not processed yet.
inline std::unique_ptr<Sliced> apply_print(
    const Slic3r::DynamicPrintConfig &config, const std::vector<Object> &objects
)
{
    auto sliced{std::make_unique<Sliced>()};
    for (const Object &item : objects) {
        Slic3r::ModelObject *object{sliced->model.add_object()};
        object->name = "object.stl";
        item.add_volumes(*object);
        for (const auto &[key, value] : item.overrides)
            object->config.set_deserialize_strict(key, value);
        object->add_instance()->set_offset(Slic3r::Vec3d(item.position.x(), item.position.y(), 0.));
        object->ensure_on_bed();
        sliced->print.auto_assign_extruders(object);
    }
    sliced->print.apply(sliced->model, config);
    REQUIRE(sliced->print.validate().empty());
    sliced->print.set_status_silent();
    return sliced;
}

inline std::string slice(const Slic3r::DynamicPrintConfig &config, const std::vector<Object> &objects)
{
    return Slic3r::Test::gcode(apply_print(config, objects)->print);
}

inline std::string slice(const Slic3r::DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    return slice(config, std::vector<Object>{Object{add_volumes}});
}

// The G-code without its time stamp and config block.
inline std::string body(const std::string &gcode)
{
    const std::size_t first{gcode.find('\n')};
    const std::size_t end{gcode.find("; prusaslicer_config = begin")};
    return gcode.substr(first, end == std::string::npos ? end : end - first);
}

// ---- Loop reader

// A perimeter extrusion run without travel: one loop, or one open path.
struct ReadLoop
{
    int layer{};
    // Role, width and height of the first move.
    std::string role;
    double width{}, height{};
    // In print order, the start first.
    std::vector<Vec2d> points;
    // Nozzle height at every point.
    std::vector<double> z;

    bool external() const { return role == "External perimeter"; }
    // The height of the level which the loop belongs to.
    double level() const { return *std::max_element(z.begin(), z.end()); }
    // The first point printed at the full height: the start, but for a scarf.
    std::size_t full_height() const
    {
        const double top{level()};
        return std::find_if(z.begin(), z.end(), [top](const double v) { return v > top - 5e-4; }) - z.begin();
    }
    // The closed loop from the point where it reaches the full height.
    std::vector<Vec2d> body() const { return {points.begin() + full_height(), points.end()}; }
};

// Perimeter loops in print order. `layer` counts the ;LAYER_CHANGE lines from 0.
inline std::vector<ReadLoop> read_loops(const std::string &gcode)
{
    std::vector<ReadLoop> loops;
    std::istringstream in{gcode};
    std::string line, role;
    Vec2d position{0., 0.};
    double z{0.}, width{0.}, height{0.};
    int layer{-1};
    bool running{false};
    while (std::getline(in, line)) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0) {
            ++layer;
            running = false;
        } else if (line.rfind(";TYPE:", 0) == 0) {
            role = line.substr(6);
            running = running && role.find("erimeter") != std::string::npos;
        } else if (line.rfind(";WIDTH:", 0) == 0) {
            width = std::stod(line.substr(7));
        } else if (line.rfind(";HEIGHT:", 0) == 0) {
            height = std::stod(line.substr(8));
        }
        if (line.rfind("G1 ", 0) != 0 && line.rfind("G0 ", 0) != 0)
            continue;
        const std::string move{line.substr(0, line.find(';'))};
        const auto coord = [&move](const char axis, double &out) {
            const std::size_t at{move.find(std::string{" "} + axis)};
            if (at == std::string::npos)
                return false;
            out = std::stod(move.substr(at + 2));
            return true;
        };
        Vec2d next{position};
        double next_z{z}, e{0.};
        const bool has_x{coord('X', next.x())};
        const bool has_y{coord('Y', next.y())};
        const bool has_z{coord('Z', next_z)};
        coord('E', e);
        const bool extrudes{(has_x || has_y) && e > 0. && layer >= 0 && role.find("erimeter") != std::string::npos};
        if (extrudes) {
            if (!running) {
                loops.push_back({layer, role, width, height, {position}, {z}});
                running = true;
            }
            loops.back().points.push_back(next);
            loops.back().z.push_back(next_z);
        } else if (has_x || has_y || has_z) {
            running = false;
        }
        position = next;
        z = next_z;
    }
    // Drop wipe and unretract leftovers.
    loops.erase(
        std::remove_if(loops.begin(), loops.end(), [](const ReadLoop &loop) { return loop.points.size() < 3; }),
        loops.end()
    );
    return loops;
}

inline std::vector<ReadLoop> loops_of_layer(const std::vector<ReadLoop> &loops, const int layer)
{
    std::vector<ReadLoop> result;
    std::copy_if(loops.begin(), loops.end(), std::back_inserter(result), [layer](const ReadLoop &loop) {
        return loop.layer == layer;
    });
    return result;
}

// ---- Geometry of closed loops, the closing segment included

inline double closed_length(const std::vector<Vec2d> &points)
{
    double length{0.};
    for (std::size_t i{0}; i < points.size(); ++i)
        length += (points[(i + 1) % points.size()] - points[i]).norm();
    return length;
}

// Arc from the first point, in print order, to the point of the loop closest to `reference`.
inline double arc_of(const std::vector<Vec2d> &points, const Vec2d &reference)
{
    double length{0.}, arc{0.}, closest{std::numeric_limits<double>::max()};
    for (std::size_t i{0}; i < points.size(); ++i) {
        const Vec2d edge{points[(i + 1) % points.size()] - points[i]};
        const double t{
            edge.squaredNorm() > 0. ? std::clamp((reference - points[i]).dot(edge) / edge.squaredNorm(), 0., 1.) : 0.
        };
        const double distance{(points[i] + t * edge - reference).norm()};
        if (distance < closest) {
            closest = distance;
            arc = length + t * edge.norm();
        }
        length += edge.norm();
    }
    return arc;
}

// How far the start of the loop lies beyond `reference` in print direction.
inline double offset_ahead(const std::vector<Vec2d> &points, const Vec2d &reference)
{
    return closed_length(points) - arc_of(points, reference);
}

// The distance along a loop of `length` between two arcs which should be equal.
inline double arc_error(const double arc, const double expected, const double length)
{
    return std::abs(std::remainder(arc - expected, length));
}

// Positive for a counter-clockwise loop.
inline double signed_area(const std::vector<Vec2d> &points)
{
    double area{0.};
    for (std::size_t i{0}; i < points.size(); ++i) {
        const Vec2d &a{points[i]};
        const Vec2d &b{points[(i + 1) % points.size()]};
        area += a.x() * b.y() - b.x() * a.y();
    }
    return area / 2.;
}

} // namespace SeamOffsetTest

#endif // seam_offset_fixtures_hpp_

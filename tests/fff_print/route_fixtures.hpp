#ifndef route_fixtures_hpp_
#define route_fixtures_hpp_

// Continuous routes: what the tests of routes in the G-code share.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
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

} // namespace RouteTest

#endif // route_fixtures_hpp_

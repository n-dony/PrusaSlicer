// Internal seam offset: speed, acceleration and flow at the starts, checked on the G-code.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace SeamOffsetTest;

namespace {

constexpr double external_width{.42};
constexpr double internal_width{.5};
constexpr double filament_area{M_PI * 1.75 * 1.75 / 4.};

// Feedrate in mm/min and acceleration of each kind of perimeter, all different. There is no fourth kind: every
// internal of depth 2 or more is a second internal. So perimeter_speed (50 mm/s) and perimeter_acceleration
// (1100) are set apart from these, and no loop may show them.
struct Settings
{
    double speed, acceleration, width;
};

const std::map<std::string, Settings> settings{
    {"External perimeter", {1200., 500., external_width}},
    {"First internal perimeter", {1800., 700., internal_width}},
    {"Second internal perimeter", {2400., 900., internal_width}},
};

DynamicPrintConfig starts_config(const std::string &offset)
{
    return gcode_config({
        {"internal_seam_offset", offset},
        {"perimeters", "4"},
        {"top_one_perimeter_type", "none"},
        {"gcode_flavor", "marlin2"},
        {"machine_limits_usage", "ignore"},
        {"enable_dynamic_overhang_speeds", "0"},
        {"filament_diameter", "1.75"},
        {"extrusion_multiplier", "1"},
        {"external_perimeter_extrusion_width", "0.42"},
        {"perimeter_extrusion_width", "0.5"},
        {"first_layer_extrusion_width", "0"},
        {"external_perimeter_speed", "20"},
        {"first_internal_perimeter_speed", "30"},
        {"second_internal_perimeter_speed", "40"},
        {"perimeter_speed", "50"},
        {"small_perimeter_speed", "100%"},
        {"first_layer_speed", "100%"},
        {"default_acceleration", "1300"},
        {"first_layer_acceleration", "0"},
        {"external_perimeter_acceleration", "500"},
        {"first_internal_perimeter_acceleration", "700"},
        {"second_internal_perimeter_acceleration", "900"},
        {"perimeter_acceleration", "1100"},
    });
}

double length_of(const ReadLoop &loop, const std::size_t move)
{
    return (loop.points[move + 1] - loop.points[move]).norm();
}

// Extrusion per mm of a rounded bead.
double e_per_mm(const double width, const double height)
{
    return height * (width - height * (1. - M_PI / 4.)) / filament_area;
}

double total_e_per_mm(const ReadLoop &loop)
{
    double e{0.}, length{0.};
    for (std::size_t i{0}; i < loop.moves.size(); ++i) {
        e += loop.moves[i].e;
        length += length_of(loop, i);
    }
    return e / length;
}

// From the first move to the last, the speed, acceleration and flow are those of the loop's own perimeter.
void check_own_settings(const ReadLoop &loop)
{
    REQUIRE(settings.count(loop.role) == 1);
    const Settings &own{settings.at(loop.role)};
    INFO("layer " << loop.layer << ", " << loop.role << ", starting with F" << loop.moves.front().speed << ", M204 P"
                  << loop.moves.front().acceleration << ", " << loop.moves.front().e << " mm of filament over "
                  << length_of(loop, 0) << " mm");
    CHECK(loop.moves.front().speed == own.speed);
    CHECK(loop.moves.front().acceleration == own.acceleration);
    std::size_t wrong_speed{0}, wrong_acceleration{0}, wrong_flow{0};
    for (std::size_t i{0}; i < loop.moves.size(); ++i) {
        const Move &move{loop.moves[i]};
        const double expected{e_per_mm(move.width, move.height)};
        wrong_speed += move.speed != own.speed;
        wrong_acceleration += move.acceleration != own.acceleration;
        // 1 %, and the rounding of the coordinates and of E for the short moves.
        wrong_flow += std::abs(move.e - expected * length_of(loop, i)) >
            expected * (.01 * length_of(loop, i) + .0015) + 1e-5;
    }
    CHECK(wrong_speed == 0);
    CHECK(wrong_acceleration == 0);
    CHECK(wrong_flow == 0);
}

// The same loops in the same order, with the same speed, acceleration and flow.
void check_same_settings(const std::vector<ReadLoop> &off, const std::vector<ReadLoop> &on)
{
    REQUIRE(off.size() == on.size());
    for (std::size_t i{0}; i < off.size(); ++i) {
        INFO("loop " << i << ", layer " << off[i].layer << ", " << off[i].role);
        REQUIRE(on[i].layer == off[i].layer);
        REQUIRE(on[i].role == off[i].role);
        // The same line, not only the same role.
        CHECK(std::abs(closed_length(on[i].points) - closed_length(off[i].points)) < .2);
        CHECK(on[i].moves.front().speed == off[i].moves.front().speed);
        CHECK(on[i].moves.front().acceleration == off[i].moves.front().acceleration);
        CHECK(std::abs(total_e_per_mm(on[i]) / total_e_per_mm(off[i]) - 1.) < .005);
    }
}

std::size_t moved_starts(const std::vector<ReadLoop> &off, const std::vector<ReadLoop> &on)
{
    std::size_t result{0};
    for (std::size_t i{0}; i < std::min(off.size(), on.size()); ++i)
        result += (off[i].points.front() - on[i].points.front()).norm() > 1.;
    return result;
}

// Seconds per layer at the commanded feedrates, acceleration ignored.
std::vector<double> layer_times(const std::string &gcode)
{
    std::istringstream in{body(gcode)};
    std::string line;
    std::vector<double> times;
    double x{0.}, y{0.}, z{0.}, speed{0.};
    while (std::getline(in, line)) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            times.push_back(0.);
        if (line.rfind("G1 ", 0) != 0 && line.rfind("G0 ", 0) != 0)
            continue;
        const std::string move{line.substr(0, line.find(';'))};
        const auto coord = [&move](const char axis, const double otherwise) {
            const std::size_t at{move.find(std::string{" "} + axis)};
            return at == std::string::npos ? otherwise : std::stod(move.substr(at + 2));
        };
        const double next_x{coord('X', x)}, next_y{coord('Y', y)}, next_z{coord('Z', z)};
        speed = coord('F', speed);
        double distance{std::hypot(std::hypot(next_x - x, next_y - y), next_z - z)};
        if (distance == 0.)
            distance = std::abs(coord('E', 0.));
        if (!times.empty() && speed > 0.)
            times.back() += distance / speed * 60.;
        x = next_x;
        y = next_y;
        z = next_z;
    }
    return times;
}

struct StartsModel
{
    const char *name;
    AddVolumes add_volumes;
    // Walls with 4 perimeters on every layer, 0 where Arachne shares out a thin wall.
    std::size_t walls;
};

const std::vector<StartsModel> models{
    {"cylinder", cylinder(), 1},
    {"ring 6", ring(6.), 2},
    {"ring 1.7", ring(1.7), 0},
};

} // namespace

TEST_CASE("Seam offset starts: the loop reader sees a start reached without travel", "[SeamOffset][Starts]")
{
    // An open path from (10, -5) which ends where a square loop starts, both printed in one run.
    const std::string joined{
        ";LAYER_CHANGE\n;TYPE:Perimeter\n;WIDTH:0.5\n;HEIGHT:0.2\n"
        "G1 X10 Y-5 F7200\n"
        "G1 F3000\nG1 X10 Y-2.5 E0.1\nG1 X10 Y0 E0.1\n"
        ";TYPE:External perimeter\n;WIDTH:0.42\n"
        "G1 F1200\nG1 X20 Y0 E0.3\nG1 X20 Y10 E0.3\nG1 X10 Y10 E0.3\nG1 X10 Y0.06 E0.3\n"
    };
    const std::vector<ReadLoop> loops{read_loops(joined)};
    REQUIRE(loops.size() == 2);
    CHECK(loops[0].role == "Perimeter");
    CHECK(loops[0].points.size() == 3);
    CHECK(loops[1].role == "External perimeter");
    CHECK(loops[1].width == 0.42);
    CHECK((loops[1].points.front() - Vec2d{10., 0.}).norm() < 1e-9);
    CHECK(loops[1].points.size() == 5);

    // A scarf loop passes its full height point twice, and is still one loop.
    const std::string scarf{
        ";LAYER_CHANGE\n;TYPE:External perimeter\n;WIDTH:0.42\n;HEIGHT:0.2\n"
        "G1 X0 Y0 F7200\nG1 Z0.2\n"
        "G1 F1200\nG1 X2 Y0 Z0.4 E0.03\n"
        "G1 X10 Y0 E0.3\nG1 X10 Y10 E0.3\nG1 X0 Y10 E0.3\nG1 X0 Y0 E0.3\nG1 X2 Y0 E0.03\n"
    };
    CHECK(read_loops(scarf).size() == 1);
}

TEST_CASE("Seam offset starts: speed, acceleration and flow belong to the starting perimeter",
    "[SeamOffset][Starts]")
{
    for (const StartsModel &model : models) {
        std::size_t moved{0};
        for (const std::string generator : {"arachne", "classic"}) {
            for (const std::string method : {"aligned", "nearest"}) {
                for (const int order : {0, 1, 2, 3}) {
                    INFO(model.name << ", " << generator << ", " << method << (order & 1 ? ", external first" : "")
                                    << (order & 2 ? ", first internal last" : ""));
                    std::vector<std::vector<ReadLoop>> loops;
                    for (const std::string offset : {"0", "50%"}) {
                        INFO("offset " << offset);
                        DynamicPrintConfig config{starts_config(offset)};
                        config.set_deserialize_strict({
                            {"perimeter_generator", generator},
                            {"seam_position", method},
                            {"external_perimeters_first", order & 1 ? "1" : "0"},
                            {"first_internal_perimeter_last", order & 2 ? "1" : "0"},
                            // A wipe before the travel to the next start, in half of the cases.
                            {"wipe", order & 1 ? "1" : "0"},
                        });
                        loops.push_back(read_loops(slice(config, model.add_volumes)));
                        for (const ReadLoop &loop : loops.back()) {
                            check_own_settings(loop);
                            // Away from thin walls the width is the configured one of the role.
                            if (model.walls > 0)
                                CHECK(std::abs(loop.width - settings.at(loop.role).width) < 1e-3);
                        }
                        if (model.walls > 0)
                            for (int layer{0}; layer < 5; ++layer) {
                                std::map<std::string, std::size_t> roles;
                                for (const ReadLoop &loop : loops.back())
                                    if (loop.layer == layer)
                                        ++roles[loop.role];
                                std::string found;
                                for (const auto &[role, count] : roles)
                                    found += " " + std::to_string(count) + " x " + role + ";";
                                INFO("layer " << layer << ":" << found);
                                REQUIRE(roles.size() == settings.size());
                                for (const auto &[role, count] : roles)
                                    CHECK(count == (role == "Second internal perimeter" ? 2 : 1) * model.walls);
                            }
                        else
                            REQUIRE(loops.back().size() >= 15);
                    }
                    check_same_settings(loops[0], loops[1]);
                    moved += moved_starts(loops[0], loops[1]);
                }
            }
        }
        // Otherwise the comparison says nothing.
        INFO(model.name);
        CHECK(moved > 0);
    }
}

TEST_CASE("Seam offset starts: combined perimeters keep their own speed, acceleration and flow",
    "[SeamOffset][Starts]")
{
    std::vector<std::vector<ReadLoop>> loops;
    for (const std::string offset : {"0", "50%"}) {
        INFO("offset " << offset);
        DynamicPrintConfig config{starts_config(offset)};
        config.set_deserialize_strict({
            {"layer_height", "0.1"},
            {"first_layer_height", "0.1"},
            {"first_internal_perimeter_every_layers", "2"},
            {"second_internal_perimeter_every_layers", "3"},
        });
        loops.push_back(read_loops(slice(config, cylinder(15., 1.2))));
        std::map<std::string, double> highest;
        for (const ReadLoop &loop : loops.back()) {
            check_own_settings(loop);
            highest[loop.role] = std::max(highest[loop.role], loop.height);
        }
        // The thick beads are there.
        CHECK(std::abs(highest["External perimeter"] - .1) < 1e-3);
        CHECK(std::abs(highest["First internal perimeter"] - .2) < 1e-3);
        CHECK(std::abs(highest["Second internal perimeter"] - .3) < 1e-3);
    }
    check_same_settings(loops[0], loops[1]);
    CHECK(moved_starts(loops[0], loops[1]) > 0);
}

// Other seams mean other travels, so the layer times cannot be equal (FEASIBILITY point 6): they are printed.
TEST_CASE("Seam offset starts: slicing with cooling, layer times", "[SeamOffset][Starts]")
{
    for (const StartsModel &model : models) {
        std::vector<std::vector<double>> times;
        for (const std::string offset : {"0", "50%"}) {
            DynamicPrintConfig config{starts_config(offset)};
            config.set_deserialize_strict({
                {"cooling", "1"},
                {"fan_below_layer_time", "60"},
                // Above the time of a layer at full speed, so that the slowdown acts.
                {"slowdown_below_layer_time", "30"},
                {"min_print_speed", "5"},
            });
            std::string gcode;
            REQUIRE_NOTHROW(gcode = slice(config, model.add_volumes));
            times.push_back(layer_times(gcode));
            REQUIRE(!read_loops(gcode).empty());
        }
        REQUIRE(times[0].size() == times[1].size());
        std::ostringstream report;
        report.precision(3);
        report << std::fixed << model.name << ", layer times in s, offset 0 -> 50 % (difference):";
        for (std::size_t i{0}; i < times[0].size(); ++i)
            report << "\n  layer " << i << ": " << times[0][i] << " -> " << times[1][i] << " ("
                   << times[1][i] - times[0][i] << ")";
        WARN(report.str());
    }
}

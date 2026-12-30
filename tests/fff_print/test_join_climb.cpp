// 'Join layers' of Arachne 3D (plan of the order, CL-01): the first wall of a Half height climbs from the end of the
// infill of the layer below. The G-code is read back move by move.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/GCode/JoinedPath/JoinShape.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;
namespace Joined = Slic3r::GCode::JoinedPath;

namespace {

// One move of the G-code, or a change of E alone.
struct Move
{
    int layer{-1};          // by the layer tags
    double x0, y0, z0, x, y, z;
    double e{0.};           // relative
    double length{0.};      // mm in XY
    double f{0.};           // mm/min in force
    std::string type;       // of the last ;TYPE:

    bool moves_xy() const { return length > 1e-6; }
    bool extrudes() const { return e > 0. && moves_xy(); }
    bool retracts() const { return e < 0.; }
};

std::vector<Move> moves_of(const std::string &gcode)
{
    std::vector<Move> result;
    std::istringstream stream{gcode.substr(0, gcode.find("; prusaslicer_config = begin"))};
    double x{0.}, y{0.}, z{0.}, f{0.};
    int layer{-1};
    std::string line, type;
    bool relative{false};
    while (std::getline(stream, line)) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            ++layer;
        if (line.rfind(";TYPE:", 0) == 0)
            type = line.substr(6);
        relative = relative || line.rfind("M83", 0) == 0;
        std::istringstream words{line.substr(0, line.find(';'))};
        std::string word;
        words >> word;
        if (word != "G0" && word != "G1" && word != "G2" && word != "G3")
            continue;
        Move move;
        move.layer = layer;
        move.x0 = x, move.y0 = y, move.z0 = z;
        move.type = type;
        const bool arc{word == "G2" || word == "G3"};
        const bool counter{word == "G3"};
        double i{0.}, j{0.};
        while (words >> word) {
            const double value{std::stod(word.substr(1))};
            switch (word[0]) {
            case 'X': x = value; break;
            case 'Y': y = value; break;
            case 'Z': z = value; break;
            case 'E': move.e = value; break;
            case 'F': f = value; break;
            case 'I': i = value; break;
            case 'J': j = value; break;
            default: break;
            }
        }
        move.x = x, move.y = y, move.z = z, move.f = f;
        move.length = std::hypot(move.x - move.x0, move.y - move.y0);
        if (arc) {
            const double cx{move.x0 + i}, cy{move.y0 + j};
            const double from{std::atan2(move.y0 - cy, move.x0 - cx)}, to{std::atan2(move.y - cy, move.x - cx)};
            double angle{counter ? to - from : from - to};
            while (angle <= 1e-9)
                angle += 2. * M_PI;
            move.length = angle * std::hypot(i, j);
        }
        result.push_back(move);
    }
    REQUIRE(relative);
    return result;
}

// Three walls in Half height round a part which is filled.
Items climb_items(const Items &more = {})
{
    Items items{{"perimeters", "3"}, {"perimeter_generator", "arachne_3d"}, {"continuous_route", "half_height"},
        {"layer_height", "0.15"}, {"first_layer_height", "0.2"}, {"enable_temperature_offsets", "0"},
        {"fill_density", "20%"}, {"bottom_solid_layers", "2"}, {"use_relative_e_distances", "1"},
        {"layer_gcode", "G92 E0"}, {"arc_fitting", "emit_center"}, {"retract_length", "0.8"},
        {"retract_before_travel", "1.5"}, {"retract_layer_change", "0"}, {"gcode_resolution", "0.008"},
        {"seam_position", "aligned"}, {"external_perimeter_speed", "30"}, {"machine_max_jerk_z", "2"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

TriangleMesh drum(const double radius = 10., const double height = 2.) { return make_cylinder(radius, height); }

struct Printed
{
    std::vector<Move> moves;
    std::string gcode;
    std::string report; // the 'Join layers' warning
    std::size_t layers{0};
};

Printed printed(const Items &items, std::vector<TriangleMesh> meshes = {drum()}, const unsigned copies = 1,
    const std::function<void(Model &, DynamicPrintConfig &)> &change = {})
{
    Print print;
    Model model;
    DynamicPrintConfig config{config_with(items)};
    Test::init_print(std::move(meshes), print, model, config, false, copies);
    if (change) {
        change(model, config);
        print.apply(model, config);
    }
    print.process();
    Printed result;
    result.gcode = Test::gcode(print);
    result.moves = moves_of(result.gcode);
    result.layers = print.objects().front()->layers().size();
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.message.find("'Join layers'") != std::string::npos)
            result.report = warning.message;
    return result;
}

bool says(const Printed &of, const std::string &part) { return of.report.find(part) != std::string::npos; }

std::string joined_of(const Printed &of, const std::size_t joined)
{
    return std::to_string(joined) + " of " + std::to_string(of.layers - 1) + " layer changes";
}

// What the G-code does at the change into a layer: from the last extrusion below to the first one on it, and then for
// as long as the height rises.
struct Change
{
    bool retracted{false};
    double travel{0.};           // mm without plastic
    double below{0.}, travel_z{0.}; // the height of the last extrusion below; the highest of the travel
    double start_z{0.}, end_z{0.};  // of the climb: where the first move starts, where the height stops rising
    double length{0.};           // mm of the climb
    bool falls{false};           // a move of the climb goes down
};

std::vector<Change> changes_of(const Printed &of)
{
    std::vector<Change> result;
    for (std::size_t layer = 1; layer < of.layers; ++layer) {
        std::size_t first{0};
        while (first < of.moves.size() && !(of.moves[first].layer == int(layer) && of.moves[first].extrudes()))
            ++first;
        REQUIRE(first < of.moves.size());
        std::size_t last{first};
        while (last > 0 && !of.moves[last - 1].extrudes())
            --last;
        REQUIRE(last > 0);
        Change change;
        change.below = of.moves[last - 1].z;
        change.travel_z = change.below;
        for (std::size_t i = last; i < first; ++i) {
            change.retracted = change.retracted || of.moves[i].retracts();
            change.travel += of.moves[i].length;
            change.travel_z = std::max(change.travel_z, of.moves[i].z);
        }
        change.start_z = of.moves[first].z0;
        change.end_z = of.moves[first].z0;
        // Its end is where the height is up by half a layer. The curve is flat at both ends: pieces there may show no
        // rise in three decimals.
        double walked{0.};
        for (std::size_t i = first; i < of.moves.size() && of.moves[i].extrudes(); ++i) {
            if (of.moves[i].z < change.end_z - 1e-9) {
                change.falls = true;
                break;
            }
            walked += of.moves[i].length;
            if (of.moves[i].z > change.end_z + 1e-9) {
                change.length = walked;
                change.end_z = of.moves[i].z;
            }
            if (change.end_z >= change.below + 0.075 - 5e-4)
                break;
        }
        result.push_back(change);
    }
    return result;
}

double filament_of_walls(const Printed &of)
{
    double sum{0.};
    for (const Move &move : of.moves)
        if (move.layer > 0 && move.e > 0. && move.moves_xy() && move.type.find("erimeter") != std::string::npos)
            sum += move.e;
    return sum;
}

std::set<double> face_speeds(const Printed &of)
{
    std::set<double> speeds;
    for (const Move &move : of.moves)
        if (move.layer > 0 && move.extrudes() && move.type == "External perimeter")
            speeds.insert(move.f);
    return speeds;
}

std::size_t climbs_in(const Printed &of)
{
    const std::vector<Change> changes{changes_of(of)};
    return std::count_if(changes.begin(), changes.end(),
        [](const Change &change) { return change.length > 0. && !change.retracted; });
}

// The climbs counted in the G-code are those the report tells. A layer change may be a stop on this part where the
// infill happens to end far from where the wall may start, so that not every one of them is asked for.
std::size_t told_climbs(const Printed &of)
{
    const std::size_t climbs{climbs_in(of)};
    CHECK(says(of, joined_of(of, climbs)));
    CHECK(says(of, std::to_string(climbs) + " of them from the infill onto the wall"));
    CHECK(2 * climbs >= of.layers - 1);
    return climbs;
}

} // namespace

TEST_CASE("Join layers: the first wall of a Half height climbs from the infill", "[Arachne3D][Joins][Climb]")
{
    const char *at_infill{GENERATE("0", "1")};
    CAPTURE(at_infill);
    const Printed with{printed(climb_items({{"continuous_route_join_at_infill", at_infill}}))};
    INFO(with.report);
    told_climbs(with);

    const std::vector<Change> changes{changes_of(with)};
    for (std::size_t i = 0; i < changes.size(); ++i) {
        const Change &change{changes[i]};
        if (change.length == 0.)
            continue;
        CAPTURE(i + 1, change.travel, change.below, change.start_z, change.end_z, change.length);
        // No retraction, no lift, the way to the start at the height of the layer below and short.
        CHECK_FALSE(change.retracted);
        CHECK(change.travel < 1.5);
        CHECK(change.travel_z == Approx(change.below).margin(1e-3));
        // It starts at the top of the layer below and climbs by half a layer over the climb length.
        CHECK(change.start_z == Approx(change.below).margin(1e-3));
        CHECK(change.end_z == Approx(change.below + 0.075).margin(2e-3));
        CHECK(change.length > 8.);
        CHECK(change.length < 10.5);
        CHECK_FALSE(change.falls);
    }
}

TEST_CASE("Join layers: the climb changes neither the walls nor their speeds on the face", "[Arachne3D][Joins][Climb]")
{
    const char *length{GENERATE("10", "1.5")};
    CAPTURE(length);
    // Lines of 0.42 mm: up to that width the bead model joins from 1.5 mm on.
    const Items narrow{{"perimeter_extrusion_width", "0.42"}, {"external_perimeter_extrusion_width", "0.42"}};
    Items with_items{climb_items(narrow)}, without_items{climb_items(narrow)};
    with_items.emplace_back("arachne_3d_climb_length", length);
    without_items.emplace_back("arachne_3d_join_layers", "0");
    const Printed with{printed(with_items)};
    const Printed without{printed(without_items)};
    INFO(with.report);
    told_climbs(with);
    CHECK(face_speeds(with) == face_speeds(without));
    // The lower and the upper pass together lay what they lay without the climb, but for its reserve: 2 % over the
    // climb of a half bead, about 0.15 % of the walls at 10 mm on this part.
    const double today{filament_of_walls(without)};
    CHECK(filament_of_walls(with) > today * (1. - 0.001));
    CHECK(filament_of_walls(with) < today * (1. + 0.001 + 0.02 * std::stod(length) / (3. * 2. * M_PI * 9.)));
}

TEST_CASE("Join layers: a seam at the end of the infill climbs too", "[Arachne3D][Joins][Climb]")
{
    const Printed with{printed(climb_items({{"seam_position", "nearest"}}))};
    INFO(with.report);
    told_climbs(with);
}

TEST_CASE("Join layers: a climb shorter than the bead model joins is not made, and told", "[Arachne3D][Joins][Climb]")
{
    const Printed with{printed(climb_items({{"arachne_3d_climb_length", "1"},
        {"perimeter_extrusion_width", "0.42"}, {"external_perimeter_extrusion_width", "0.42"}}))};
    INFO(with.report);
    CHECK(climbs_in(with) == 0);
    CHECK(says(with, joined_of(with, 0)));
    const std::string reason{" x the climb length is too short"};
    const std::size_t at{with.report.find(reason)};
    REQUIRE(at != std::string::npos);
    const std::size_t from{with.report.rfind(' ', at - 1) + 1};
    const std::string number{with.report.substr(from, at - from)};
    CHECK(std::stoul(number) + 3 >= with.layers);
    CHECK(says(with, "At a climb length of 1 mm the bead model rules this join out: " + number +
        " more could be joined from 1.5 mm on, 2.5 mm fills fully."));
}

TEST_CASE("Join layers: every way the nozzle's place can be unknown has a reason", "[Arachne3D][Joins][Climb]")
{
    using Unknown = Slic3r::GCode::Routes::ArrivalUnknown;
    using Joined::Reason;
    const std::vector<std::pair<Unknown, Reason>> all{{Unknown::Objects, Reason::OtherFirst},
        {Unknown::Extruders, Reason::OtherFirst}, {Unknown::Support, Reason::Support},
        {Unknown::Skirt, Reason::Skirt}, {Unknown::Ironing, Reason::Ironing},
        {Unknown::CustomGcode, Reason::CustomGcode}, {Unknown::Areas, Reason::OtherPart},
        {Unknown::Before, Reason::OtherFirst}};
    CHECK(all.size() == std::size_t(Unknown::Before) + 1);
    for (const auto &[unknown, reason] : all) {
        CAPTURE(int(unknown));
        CHECK(Slic3r::GCode::Routes::join_reason(unknown) == reason);
    }
}

TEST_CASE("Join layers: each stop of a climb is told", "[Arachne3D][Joins][Climb]")
{
    struct Case
    {
        const char *name;
        Items items;
        double radius;
        const char *told;
    };
    const std::vector<Case> cases{
        {"the infill ends too far", {{"retract_before_travel", "0.05"}}, 10.,
            "x the infill ends too far from where the wall starts"},
        {"no room on a small loop", {{"arachne_3d_climb_length", "30"}}, 6., "x the wall is too short for the climb"},
        {"a layer height outside", {{"layer_height", "0.35"}}, 10., "x outside what the bead model has judged"},
        {"a width outside", {{"perimeter_extrusion_width", "0.75"}}, 10., "x outside what the bead model has judged"},
        {"a length outside", {{"arachne_3d_climb_length", "40"}}, 10., "x outside what the bead model has judged"},
        {"no Half height", {{"continuous_route", "off"}}, 10., "x no wall with a lower pass to climb onto"},
        {"two walls only", {{"perimeters", "1"}}, 10., "x no wall with a lower pass to climb onto"},
        {"no infill", {{"fill_density", "0"}, {"bottom_solid_layers", "0"}, {"top_solid_layers", "0"}}, 10.,
            "x no infill below to climb from"},
        {"infill first", {{"infill_first", "1"}}, 10., "x something else comes first"},
        {"a skirt", {{"skirts", "1"}, {"skirt_height", "100"}}, 10., "x the skirt is printed in between"},
        {"a wait in the layer change", {{"layer_gcode", "G92 E0\nM109 S205"}}, 10.,
            "x a temperature which is waited for"},
    };
    for (const Case &one : cases) {
        const Printed of{printed(climb_items(one.items), {drum(one.radius)})};
        INFO(one.name << ": " << of.report);
        CHECK(says(of, one.told));
        CHECK(climbs_in(of) == 0);
    }
}

TEST_CASE("Join layers: two copies, a colour change and a height range stop the climbs", "[Arachne3D][Joins][Climb]")
{
    SECTION("two copies") {
        const Printed of{printed(climb_items(), {drum()}, 2)};
        INFO(of.report);
        CHECK(says(of, "x something else comes first"));
        CHECK(climbs_in(of) == 0);
    }
    SECTION("two parts of one object") {
        TriangleMesh both{drum(5.)};
        TriangleMesh other{drum(5.)};
        other.translate(20.f, 0.f, 0.f);
        both.merge(other);
        const Printed of{printed(climb_items(), {both})};
        INFO(of.report);
        // The last bead below is on the part which was printed last, the first one above on the other one.
        CHECK(says(of, "x the infill ends too far from where the wall starts"));
    }
    SECTION("a colour change") {
        const Printed of{printed(climb_items(), {drum()}, 1, [](Model &model, DynamicPrintConfig &) {
            model.custom_gcode_per_print_z().gcodes.push_back({0.95, CustomGCode::ColorChange, 1, "#FF0000", ""});
        })};
        INFO(of.report);
        CHECK(says(of, "1 x a colour change, pause or custom G-code comes first"));
        CHECK(says(of, joined_of(of, climbs_in(of))));
    }
    SECTION("a height range without the option") {
        const Printed of{printed(climb_items(), {drum()}, 1, [](Model &model, DynamicPrintConfig &) {
            ModelConfig range;
            range.set_deserialize_strict("layer_height", "0.15");
            range.set_deserialize_strict("arachne_3d_join_layers", "0");
            model.objects.front()->layer_config_ranges[{0.8, 1.2}] = range;
        })};
        INFO(of.report);
        CHECK(says(of, "x a height range or modifier changes the settings there"));
        CHECK(climbs_in(of) > 0);
        CHECK(climbs_in(of) < of.layers - 1);
    }
}

TEST_CASE("Join layers: support and ironing printed in between stop the climbs", "[Arachne3D][Joins][Climb]")
{
    SECTION("support") {
        // A bar beside the drum which hangs in the air at 1 mm, on support.
        TriangleMesh both{drum()};
        TriangleMesh bar{make_cube(6., 6., 0.5)};
        bar.translate(16.f, -3.f, 1.f);
        both.merge(bar);
        const Printed of{printed(climb_items({{"support_material", "1"}}), {both})};
        INFO(of.report);
        CHECK(says(of, "x support is printed in between"));
    }
    SECTION("ironing") {
        // A step: the top of the wider part is ironed.
        TriangleMesh step{drum(10., 1.)};
        step.merge(drum(7., 2.));
        const Printed of{printed(climb_items({{"ironing", "1"}, {"ironing_type", "top"}, {"top_solid_layers", "3"}}),
            {step})};
        INFO(of.report);
        CHECK(says(of, "x ironing is printed in between"));
        CHECK(climbs_in(of) > 0);
    }
}

TEST_CASE("Join layers: absolute E climbs as relative E does", "[Arachne3D][Joins][Climb]")
{
    const Printed relative{printed(climb_items())};
    Items items{climb_items()};
    items.emplace_back("use_relative_e_distances", "0");
    items.emplace_back("layer_gcode", "");
    Print print;
    Model model;
    DynamicPrintConfig config{config_with(items)};
    Test::init_print({drum()}, print, model, config);
    print.process();
    const std::string gcode{Test::gcode(print)};
    CHECK(gcode.find("to the start of the climb") != std::string::npos);
    std::string report;
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        report += warning.message;
    CHECK(report.find(joined_of(relative, climbs_in(relative))) != std::string::npos);
}

TEST_CASE("Join layers: a layer with a climb still has its route, whole", "[Arachne3D][Joins][Climb]")
{
    const Printed with{printed(climb_items())};
    const Printed without{printed(climb_items({{"arachne_3d_join_layers", "0"}}))};
    // Every layer lays the plastic of its walls, but for the climb's reserve.
    const auto plastic = [](const Printed &of) {
        std::map<int, double> sums;
        for (const Move &move : of.moves)
            if (move.layer > 0 && move.e > 0. && move.moves_xy() && move.type.find("erimeter") != std::string::npos)
                sums[move.layer] += move.e;
        return sums;
    };
    const std::map<int, double> climbed{plastic(with)}, plain{plastic(without)};
    REQUIRE(climbed.size() == plain.size());
    for (const auto &[layer, e] : plain) {
        INFO("layer " << layer);
        CHECK(climbed.at(layer) == Approx(e).epsilon(0.005));
    }
}

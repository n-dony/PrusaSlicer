// 'Join layers' of Arachne 3D (plan Arachne3D2, SH-S2): a wall of one closed line runs as one bead over its layer
// changes. The G-code is read back move by move.

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "arachne3d_joins.hpp"
#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/GCode/PrintOrder3D/Joins.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;

namespace {

// One move of the G-code, or a change of E alone.
struct Move
{
    int layer{-1};          // by the layer tags
    double x0, y0, z0, x, y, z;
    double e{0.};           // relative
    double length{0.};      // mm in XY
    double f{0.};           // mm/min in force
    bool arc{false};
    std::string type;       // of the last ;TYPE:
    std::size_t line{0};

    bool moves_xy() const { return length > 1e-6; }
    bool extrudes() const { return e > 0. && (moves_xy() || std::abs(z - z0) > 1e-6); }
    bool retracts() const { return e < 0.; }
    bool travels() const { return e <= 0. && moves_xy(); }
    bool moves_z_only() const { return !moves_xy() && e <= 0. && std::abs(z - z0) > 1e-6; }
};

struct Read
{
    std::vector<Move> moves;
    std::vector<std::string> lines;
};

Read read(const std::string &gcode)
{
    Read result;
    std::istringstream stream{gcode.substr(0, gcode.find("; prusaslicer_config = begin"))};
    double x{0.}, y{0.}, z{0.}, f{0.};
    int layer{-1};
    std::string line, type;
    bool relative{false};
    while (std::getline(stream, line)) {
        result.lines.push_back(line);
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            ++layer;
        if (line.rfind(";TYPE:", 0) == 0)
            type = line.substr(6);
        if (line.rfind("M83", 0) == 0)
            relative = true;
        const std::string code{line.substr(0, line.find(';'))};
        std::istringstream words{code};
        std::string word;
        words >> word;
        if (word != "G0" && word != "G1" && word != "G2" && word != "G3")
            continue;
        Move move;
        move.layer = layer;
        move.x0 = x, move.y0 = y, move.z0 = z;
        move.type = type;
        move.line = result.lines.size() - 1;
        move.arc = word == "G2" || word == "G3";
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
        if (move.arc) {
            const double cx{move.x0 + i}, cy{move.y0 + j};
            const double from{std::atan2(move.y0 - cy, move.x0 - cx)}, to{std::atan2(move.y - cy, move.x - cx)};
            double angle{line[1] == '3' ? to - from : from - to};
            while (angle <= 1e-9)
                angle += 2. * M_PI;
            move.length = angle * std::hypot(i, j);
        }
        result.moves.push_back(move);
    }
    REQUIRE(relative);
    return result;
}

// A wall of one line: perimeters alone, one of them.
Items ring_items(const Items &more = {})
{
    Items items{{"perimeters", "1"}, {"perimeter_generator", "arachne_3d"}, {"continuous_route", "off"},
        {"layer_height", "0.15"}, {"first_layer_height", "0.2"}, {"enable_temperature_offsets", "0"},
        {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}, {"arc_fitting", "emit_center"},
        {"retract_length", "0.8"}, {"retract_layer_change", "1"}, {"arachne_3d_climb_length", "5"},
        {"gcode_resolution", "0.008"}, {"seam_position", "rear"}, {"external_perimeter_speed", "30"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// 20 mm across, one closed line per layer.
TriangleMesh ring(const double height = 3.) { return make_cylinder(10., height); }

struct Sliced2
{
    Read read;
    std::string gcode;
    std::vector<std::string> warnings;
};

Sliced2 sliced(const Items &items, std::vector<TriangleMesh> meshes, const unsigned copies = 1,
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
    Sliced2 result;
    result.gcode = Test::gcode(print);
    result.read = read(result.gcode);
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        result.warnings.push_back(warning.message);
    return result;
}

std::string joined_warning(const Sliced2 &sliced)
{
    for (const std::string &warning : sliced.warnings)
        if (warning.find("'Join layers'") != std::string::npos)
            return warning;
    return {};
}

// The places in the list of moves at which the bead is broken between the first extrusion of the layer `from` and the
// last one of the print: retractions, travels and moves of Z alone.
std::vector<std::string> breaks(const Read &read, const int from)
{
    std::size_t first{read.moves.size()}, last{0};
    for (std::size_t i = 0; i < read.moves.size(); ++i)
        if (read.moves[i].extrudes() && read.moves[i].layer >= from) {
            first = std::min(first, i);
            last = i;
        }
    REQUIRE(first < last);
    std::vector<std::string> result;
    for (std::size_t i = first; i <= last; ++i) {
        const Move &move{read.moves[i]};
        if (move.retracts() || move.travels() || move.moves_z_only())
            result.push_back("layer " + std::to_string(move.layer) + ": " + read.lines[move.line]);
    }
    return result;
}

// The layers of a joined print at which a chain starts: those reached after a retraction.
std::vector<int> chain_starts(const Read &read)
{
    std::vector<int> result;
    int layer{0};
    bool retracted{false};
    for (const Move &move : read.moves) {
        retracted = retracted || move.retracts();
        if (!move.extrudes())
            continue;
        if (move.layer > layer && retracted)
            result.push_back(move.layer);
        layer = move.layer;
        retracted = false;
    }
    return result;
}

// How often the height falls within the bead from the layer `from` on.
std::size_t falls(const Read &read, const int from)
{
    double z{0.};
    std::size_t result{0};
    for (const Move &move : read.moves)
        if (move.extrudes() && move.layer >= from) {
            result += move.z < z - 1e-4;
            z = move.z;
        }
    return result;
}

// The height of a layer of the print: the highest Z of its extrusions.
std::map<int, double> heights(const Read &read)
{
    std::map<int, double> result;
    for (const Move &move : read.moves)
        if (move.extrudes())
            result[move.layer] = std::max(result[move.layer], move.z);
    return result;
}

// Filament by layer. A climb at full flow holds the plastic of two layers: its bead is as much of this layer's as it
// has risen into it, and the rest, down to where the climb below left off, belongs to the layer below. `starts`: the
// layers whose first move starts a chain, with no plastic below.
std::map<int, double> plastic(const Read &read, const std::vector<int> &starts)
{
    const std::map<int, double> height{heights(read)};
    // Filament per mm of the flat line of each layer: the middle one of its moves at the height of the layer.
    std::map<int, std::vector<double>> flat;
    for (const Move &move : read.moves)
        if (move.extrudes() && move.length > 0.3 && std::abs(move.z - height.at(move.layer)) < 1e-4 &&
            std::abs(move.z - move.z0) < 1e-4)
            flat[move.layer].push_back(move.e / move.length);
    for (auto &[layer, of] : flat)
        std::sort(of.begin(), of.end());
    std::map<int, double> result;
    for (const Move &move : read.moves) {
        if (!move.extrudes())
            continue;
        const double z{height.at(move.layer)};
        const bool climbs{move.z < z - 1e-4 || move.z0 < z - 1e-4};
        const bool start{std::find(starts.begin(), starts.end(), move.layer) != starts.end()};
        if (climbs && !start && height.count(move.layer - 1) > 0) {
            const double below{height.at(move.layer - 1)};
            const double up{std::clamp(((move.z0 + move.z) / 2. - below) / (z - below), 0., 1.)};
            const std::vector<double> &of{flat.at(move.layer)};
            const double own{of[of.size() / 2] * up * move.length};
            result[move.layer] += own;
            result[move.layer - 1] += move.e - own;
        } else
            result[move.layer] += move.e;
    }
    return result;
}

double total(const std::map<int, double> &by_layer)
{
    double result{0.};
    for (const auto &[layer, e] : by_layer)
        result += e;
    return result;
}

std::size_t count_of(const std::string &text, const std::string &of)
{
    std::size_t result{0};
    for (std::size_t at = text.find(of); at != std::string::npos; at = text.find(of, at + 1))
        ++result;
    return result;
}

} // namespace

TEST_CASE("Join layers: a ring of one line runs as one bead from the second layer to the top", "[JoinedPath]")
{
    const Sliced2 joined{sliced(ring_items(), {ring()})};
    const Sliced2 today{sliced(ring_items({{"arachne_3d_join_layers", "0"}}), {ring()})};
    const std::map<int, double> height{heights(joined.read)};
    const int layers{int(height.size())};
    REQUIRE(layers > 15);

    CHECK(breaks(joined.read, 1) == std::vector<std::string>{});
    CHECK(falls(joined.read, 1) == 0);
    // As it is today the bead breaks at every layer.
    CHECK(breaks(today.read, 1).size() >= std::size_t(layers - 2));
    INFO(joined_warning(joined));
    CHECK(joined_warning(joined).find(std::to_string(layers - 2) + " of " + std::to_string(layers - 1) +
        " layer changes") != std::string::npos);

    const std::map<int, double> with{plastic(joined.read, {1})}, without{plastic(today.read, {})};
    CHECK(total(with) == Approx(total(without)).epsilon(0.005));
    for (int layer = 1; layer < layers; ++layer) {
        INFO("layer " << layer);
        CHECK(with.at(layer) == Approx(without.at(layer)).epsilon(0.005));
    }

    // Each layer climbs its own height over the join length, in straight moves of at most 0.2 mm, and no arc is on it.
    for (int layer = 1; layer < layers; ++layer) {
        INFO("layer " << layer);
        double along{0.}, longest{0.}, z{height.at(layer - 1)};
        bool arc{false};
        for (const Move &move : joined.read.moves) {
            if (!move.extrudes() || move.layer != layer)
                continue;
            // The written coordinates are rounded: where the climb ends is known to a few hundredths.
            if (along < 5. - 0.05) {
                arc = arc || move.arc;
                longest = std::max(longest, move.length);
                CHECK(move.z >= z - 1e-4);
                CHECK(move.z <= height.at(layer - 1) + 0.15 * std::min(1., (along + move.length) / 5.) + 2e-3);
                z = move.z;
            } else if (along > 5. + 0.05)
                CHECK(move.z == Approx(height.at(layer)).margin(1e-4));
            along += move.length;
        }
        CHECK_FALSE(arc);
        CHECK(longest <= 0.2 + 2e-3);
    }
    // Arcs elsewhere: the profile fits them.
    CHECK(count_of(joined.gcode, "\nG3 ") + count_of(joined.gcode, "\nG2 ") > std::size_t(layers));
}

TEST_CASE("Join layers: the climb is as slow as the Z axis needs", "[JoinedPath]")
{
    // 2 mm/s of Z jerk, 0.15 mm on 5 mm: 66.7 mm/s at most.
    const Sliced2 result{sliced(ring_items({{"external_perimeter_speed", "120"}, {"perimeter_speed", "120"},
        {"machine_max_jerk_z", "2"}, {"max_volumetric_speed", "0"}, {"filament_max_volumetric_speed", "0"}}), {ring()})};
    std::size_t climbing{0};
    double fastest_climb{0.}, fastest_flat{0.};
    for (const Move &move : result.read.moves)
        if (move.extrudes() && move.layer >= 2) {
            if (std::abs(move.z - move.z0) > 1e-4) {
                ++climbing;
                fastest_climb = std::max(fastest_climb, move.f);
            } else
                fastest_flat = std::max(fastest_flat, move.f);
        }
    CHECK(climbing > 100);
    CHECK(fastest_climb <= 60. * 2. * 5. / 0.15 + 1.);
    CHECK(fastest_flat == Approx(7200.).margin(1.));
}

TEST_CASE("Join layers: the climb keeps within the filament's volumetric speed", "[JoinedPath]")
{
    // A climb into a thinner layer starts with the plastic of the thicker one below.
    const auto thinner = [](Model &model, DynamicPrintConfig &) {
        ModelConfig range;
        range.set_deserialize_strict("layer_height", "0.1");
        model.objects.front()->layer_config_ranges[{1., 2.}] = range;
    };
    // The speed as set, and the automatic one. The Z jerk is not to slow the climb.
    for (const std::string speed : {"200", "0"}) {
        INFO("speed " << speed);
        const Sliced2 result{sliced(ring_items({{"layer_height", "0.3"}, {"external_perimeter_speed", speed},
            {"perimeter_speed", speed}, {"max_volumetric_speed", speed == "0" ? "3" : "0"},
            {"filament_max_volumetric_speed", "3"}, {"machine_max_jerk_z", "100"}}), {ring()}, 1, thinner)};
        CHECK(breaks(result.read, 1) == std::vector<std::string>{});
        double fastest{0.};
        for (const Move &move : result.read.moves)
            // Below that length the rounding of E and of the coordinates shows.
            if (move.extrudes() && move.length > 0.1)
                fastest = std::max(fastest, move.e * M_PI * 1.75 * 1.75 / 4. / (move.length / (move.f / 60.)));
        CHECK(fastest > 2.9);
        CHECK(fastest <= 3. * 1.02);
    }
}

TEST_CASE("Join layers: the shape written out is W4 of the bead model", "[JoinedPath]")
{
    namespace A3d = RouteTest::A3d;
    const Sliced2 result{sliced(ring_items({{"arc_fitting", "disabled"}}), {ring()})};
    const std::map<int, double> height{heights(result.read)};
    const double filament{M_PI * 1.75 * 1.75 / 4.};
    constexpr double R{5.}, h{0.15};

    // The bead around the climb into the layer `layer`: what is written from 4.5 mm before its start to 8 mm behind.
    struct Sample { double s0, s1, z0, z1, volume; };
    const auto around = [&](const int layer) {
        std::vector<Sample> samples;
        double along{0.}, start{-1.};
        for (const Move &move : result.read.moves) {
            if (!move.extrudes() || move.layer < layer - 1 || move.layer > layer)
                continue;
            if (move.layer == layer && start < 0.)
                start = along;
            samples.push_back({along, along + move.length, move.z0, move.z, move.e * filament});
            along += move.length;
        }
        std::vector<Sample> near;
        for (Sample sample : samples) {
            sample.s0 -= start, sample.s1 -= start;
            if (sample.s1 > -4.5 && sample.s0 < R + 3.)
                near.push_back(sample);
        }
        return near;
    };

    const A3d::Wall wall{"1x.42", {0.4177}, false};
    A3d::Join join;
    join.id = "W4";
    join.kind = A3d::Kind::OneLine;
    join.wall = wall;
    join.order = {0};
    join.link = R;
    join.layer = h;
    A3d::Built built{A3d::build(join)};
    // The passes of the model's case give way to those which were written.
    built.passes.clear();
    constexpr int lower{6};
    for (const int layer : {lower + 1, lower + 2}) {
        Bead3d::Pass pass{{}, h};
        for (const Sample &sample : around(layer)) {
            const double per_mm{sample.volume / (sample.s1 - sample.s0)};
            // The model's floor of layer n is at 0: the climb into the layer `lower + 1` starts at h.
            const auto z = [&](const double of) { return of - height.at(lower) + h; };
            pass.nodes.push_back({sample.s0, 0., z(sample.z0), per_mm});
            pass.nodes.push_back({sample.s1, 0., z(sample.z1), per_mm});
        }
        REQUIRE(pass.nodes.size() > 40);
        built.passes.push_back(std::move(pass));
    }
    const A3d::Verdict verdict{A3d::judge(join, built)};
    INFO(A3d::Verdict::head() << " = " << verdict.row());
    // W4 as recorded: 1.0000 with its error.
    CHECK(verdict.plan.value == Approx(1.).margin(std::max(verdict.e, 0.005)));
    CHECK(verdict.plan.value >= A3d::Bar + verdict.e);
}

TEST_CASE("Join layers: layers of two heights", "[JoinedPath]")
{
    const auto two_heights = [](Model &model, DynamicPrintConfig &) {
        ModelConfig range;
        range.set_deserialize_strict("layer_height", "0.25");
        model.objects.front()->layer_config_ranges[{1., 2.}] = range;
    };
    const Sliced2 joined{sliced(ring_items(), {ring()}, 1, two_heights)};
    const Sliced2 today{sliced(ring_items({{"arachne_3d_join_layers", "0"}}), {ring()}, 1, two_heights)};
    const std::map<int, double> height{heights(joined.read)};
    REQUIRE(height.size() > 10);
    CHECK(breaks(joined.read, 1) == std::vector<std::string>{});
    CHECK(falls(joined.read, 1) == 0);
    const std::map<int, double> with{plastic(joined.read, {1})}, without{plastic(today.read, {})};
    for (const auto &[layer, e] : without) {
        INFO("layer " << layer);
        CHECK(with.at(layer) == Approx(e).epsilon(0.005));
    }
}

TEST_CASE("Join layers: where the climb length changes with a height range, the change is not joined", "[JoinedPath]")
{
    // A climb fills what the climb below left: over 8 mm above a climb of 5 mm, up to twice the plastic fits.
    const auto longer = [](Model &model, DynamicPrintConfig &) {
        ModelConfig range;
        range.set_deserialize_strict("layer_height", "0.15");
        range.set_deserialize_strict("arachne_3d_climb_length", "8");
        model.objects.front()->layer_config_ranges[{1., 2.}] = range;
    };
    const Sliced2 joined{sliced(ring_items(), {ring()}, 1, longer)};
    const Sliced2 today{sliced(ring_items({{"arachne_3d_join_layers", "0"}}), {ring()}, 1, longer)};
    const std::vector<int> starts{chain_starts(joined.read)};
    // The chain below the range, the one in it and the one above.
    CHECK(starts.size() == 3);
    const std::map<int, double> with{plastic(joined.read, starts)}, without{plastic(today.read, {})};
    for (const auto &[layer, e] : without) {
        INFO("layer " << layer);
        CHECK(with.at(layer) == Approx(e).epsilon(0.005));
    }
    const std::string warning{joined_warning(joined)};
    INFO(warning);
    CHECK(warning.find("2 x a height range or modifier changes the settings there") != std::string::npos);
    CHECK(warning.find("'Arachne 3D: climb length' changes") != std::string::npos);
}

TEST_CASE("Join layers: a ring on a base is joined from its first layer which is a wall only", "[JoinedPath]")
{
    const Sliced2 joined{sliced(ring_items({{"bottom_solid_layers", "4"}}), {ring()})};
    // Layers 0 to 3 are the base: the chain starts with layer 4.
    CHECK(breaks(joined.read, 4) == std::vector<std::string>{});
    CHECK(breaks(joined.read, 3).size() > 0);
    INFO(joined_warning(joined));
    CHECK(joined_warning(joined).find("a wall of one line needs one like it on both layers") != std::string::npos);
    CHECK(joined_warning(joined).find("no wall with a lower pass to climb onto") != std::string::npos);
}

TEST_CASE("Join layers: a pause ends the bead, which starts again", "[JoinedPath]")
{
    const Sliced2 paused{sliced(ring_items({{"pause_print_gcode", "M601"}}), {ring()}, 1,
        [](Model &model, DynamicPrintConfig &) {
            model.custom_gcode_per_print_z().gcodes.push_back({1.4, CustomGCode::PausePrint, 1, "", ""});
        })};
    std::vector<std::size_t> pauses;
    for (std::size_t i = 0; i < paused.read.lines.size(); ++i)
        if (paused.read.lines[i].rfind("M601", 0) == 0)
            pauses.push_back(i);
    REQUIRE(pauses.size() == 1);
    int at{-1};
    for (const Move &move : paused.read.moves)
        if (at < 0 && move.line > pauses.front() && move.extrudes())
            at = move.layer;
    REQUIRE(at > 2);
    CHECK(breaks(paused.read, at) == std::vector<std::string>{});
    CHECK(breaks(paused.read, at - 1).size() > 0);
    CHECK(joined_warning(paused).find("colour change, pause") != std::string::npos);
}

TEST_CASE("Join layers: two copies side by side are not joined, one after the other both are", "[JoinedPath]")
{
    const Sliced2 beside{sliced(ring_items(), {ring()}, 2)};
    const Sliced2 beside_off{sliced(ring_items({{"arachne_3d_join_layers", "0"}}), {ring()}, 2)};
    const auto moves_of = [](const Sliced2 &of) {
        std::vector<std::string> result;
        for (const Move &move : of.read.moves)
            result.push_back(of.read.lines[move.line]);
        return result;
    };
    CHECK(moves_of(beside) == moves_of(beside_off));
    CHECK(joined_warning(beside).find("something else comes first") != std::string::npos);

    const Sliced2 after{sliced(ring_items({{"complete_objects", "1"}, {"extruder_clearance_radius", "20"},
        {"extruder_clearance_height", "20"}}), {ring()}, 2)};
    // One break between the two objects and none inside either.
    int layers{0};
    for (const Move &move : after.read.moves)
        layers = std::max(layers, move.layer + 1);
    const std::size_t each{std::size_t(layers / 2)};
    std::size_t retractions{0};
    for (const Move &move : after.read.moves)
        retractions += move.retracts() && move.layer >= 0;
    // The first layer of each, the chain's start, the way to the second object and the end.
    CHECK(retractions < 8);
    CHECK(joined_warning(after).find(std::to_string(each - 2) + " of " + std::to_string(each - 1)) != std::string::npos);
}

TEST_CASE("Join layers: a skirt three layers high and support beside the ring are stops", "[JoinedPath]")
{
    const Sliced2 skirted{sliced(ring_items({{"skirts", "1"}, {"skirt_height", "3"}}), {ring()})};
    CHECK(breaks(skirted.read, 3) == std::vector<std::string>{});
    CHECK(breaks(skirted.read, 2).size() > 0);
    CHECK(count_of(skirted.gcode, ";TYPE:Skirt") == 3);
    CHECK(joined_warning(skirted).find("something else comes first") != std::string::npos);

    // A bar beside the ring which hangs in the air at 1.5 mm: support below it, then a second part.
    TriangleMesh bar{make_cube(6., 6., 0.5)};
    bar.translate(14.f, -3.f, 1.5f);
    TriangleMesh both{ring()};
    both.merge(bar);
    const Sliced2 supported{sliced(ring_items({{"support_material", "1"}, {"raft_layers", "0"}}), {both})};
    CHECK(supported.gcode.find(";TYPE:Support material") != std::string::npos);
    const std::string warning{joined_warning(supported)};
    INFO(warning);
    CHECK(warning.find("something else comes first") != std::string::npos);
    CHECK(warning.find("the layer has several separate parts") != std::string::npos);
    // Above the bar the ring is alone again, and joined.
    const std::map<int, double> height{heights(supported.read)};
    int from{0};
    for (const auto &[layer, z] : height)
        if (z < 2.3)
            from = layer + 1;
    CHECK(breaks(supported.read, from) == std::vector<std::string>{});
}

TEST_CASE("Join layers: a continuous route gives way on joined walls, and this is told", "[JoinedPath]")
{
    const Sliced2 routed{sliced(ring_items({{"continuous_route", "half_height"}}), {ring()})};
    CHECK(breaks(routed.read, 1) == std::vector<std::string>{});
    CHECK(joined_warning(routed).find("'Continuous route' does not act") != std::string::npos);
    // The climb of a wall of one line meets the bar in the bead model at every length of the setting.
    for (const char *length : {"0.5", "30"}) {
        CAPTURE(length);
        const Sliced2 joined{sliced(ring_items({{"arachne_3d_climb_length", length}}), {ring()})};
        CHECK(breaks(joined.read, 1) == std::vector<std::string>{});
    }
}

TEST_CASE("Join layers: a wall of one line outside the judged layer heights and widths is not joined", "[JoinedPath]")
{
    const Items outside{GENERATE(Items{{"layer_height", "0.35"}},
        Items{{"external_perimeter_extrusion_width", "0.75"}, {"perimeter_extrusion_width", "0.75"}})};
    CAPTURE(outside.front().first);
    const Sliced2 not_joined{sliced(ring_items(outside), {ring()})};
    INFO(joined_warning(not_joined));
    CHECK(breaks(not_joined.read, 1).size() > 0);
    CHECK(joined_warning(not_joined).find("x outside what the bead model has judged") != std::string::npos);
    CHECK(joined_warning(not_joined).find("layers of 0.1 to 0.3 mm and lines 0.34 to 0.68 mm wide. Outside") !=
        std::string::npos);
}

TEST_CASE("Join layers: a temperature which is waited for is not waited for inside the bead", "[JoinedPath]")
{
    // The top layer keeps its temperature: the change into it lowers the offset of the outer wall.
    const Items offsets{{"enable_temperature_offsets", "1"}, {"temperature_offset_layers", "skip_topmost"},
        {"external_perimeter_temperature_offset", "-10"}, {"temperature_change_threshold", "0"}};
    Items waits{offsets};
    waits.emplace_back("temperature_wait_for_region_change", "1");
    const Sliced2 waited{sliced(ring_items(waits), {ring()})};
    const int top{int(heights(waited.read).rbegin()->first)};
    CHECK(breaks(waited.read, 1).size() > 0);
    CHECK(breaks(waited.read, top) == std::vector<std::string>{});
    CHECK(joined_warning(waited).find("a temperature which is waited for") != std::string::npos);

    Items flies{offsets};
    flies.emplace_back("temperature_wait_for_region_change", "0");
    const Sliced2 unwaited{sliced(ring_items(flies), {ring()})};
    CHECK(breaks(unwaited.read, 1) == std::vector<std::string>{});
    // No command which waits between the first extrusion and the last.
    std::size_t first{0}, last{0};
    for (const Move &move : unwaited.read.moves)
        if (move.extrudes() && move.layer >= 1) {
            first = first == 0 ? move.line : first;
            last = move.line;
        }
    for (std::size_t i = first; i <= last; ++i)
        CHECK(unwaited.read.lines[i].rfind("M109", 0) != 0);
}

TEST_CASE("Join layers: custom G-code which moves the head is a stop", "[JoinedPath]")
{
    const Sliced2 moved{sliced(ring_items({{"layer_gcode", "G92 E0\nG1 X1 Y1 F6000"}}), {ring()})};
    const Sliced2 moved_off{sliced(ring_items({{"layer_gcode", "G92 E0\nG1 X1 Y1 F6000"},
        {"arachne_3d_join_layers", "0"}}), {ring()})};
    CHECK(breaks(moved.read, 1).size() == breaks(moved_off.read, 1).size());
    CHECK(joined_warning(moved).find("custom G-code") != std::string::npos);
}

TEST_CASE("Join layers: a wait or a pause in the layer G-code is a stop", "[JoinedPath]")
{
    const auto moves_of = [](const Sliced2 &of) {
        std::vector<std::string> result;
        for (const Move &move : of.read.moves)
            result.push_back(of.read.lines[move.line]);
        return result;
    };
    const Sliced2 today{sliced(ring_items({{"arachne_3d_join_layers", "0"}}), {ring()})};
    struct Case { std::string key, gcode, reason, command; };
    const std::string waited{"a temperature which is waited for"}, stopped{"pause or custom G-code"};
    for (const Case &one : std::vector<Case>{
             {"layer_gcode", "G92 E0\nM109 S200", waited, "M109"},
             {"before_layer_gcode", "M190 S60", waited, "M190"},
             {"layer_gcode", "G92 E0\nm191 S40", waited, "M191"},
             {"layer_gcode", "G92 E0\nTEMPERATURE_WAIT SENSOR=extruder MINIMUM=200", waited, "TEMPERATURE_WAIT"},
             {"layer_gcode", "G92 E0\nG4 P500", stopped, "G4"},
             {"layer_gcode", "G92 E0\n{if layer_num==10}M600{endif}", stopped, "M600"},
             {"before_layer_gcode", "M601", stopped, "M601"},
             {"layer_gcode", "G92 E0\nM0", stopped, "M0"},
             {"layer_gcode", "G92 E0\nM1 go on", stopped, "M1"},
             {"layer_gcode", "G92 E0\nM25", stopped, "M25"},
             {"layer_gcode", "G92 E0\nM400", stopped, "M400"},
             {"layer_gcode", "G92 E0\n  T0", stopped, "T0"},
             {"layer_gcode", "G92 E0\nPAUSE", stopped, "PAUSE"},
             {"layer_gcode", "G92 E0\n{(layer_num == 10) ? \"M600\" : \"\"}", stopped, "M600"},
             {"layer_gcode", "G92 E0\n{if layer_num == 10 then \"M600\" endif}", stopped, "M600"},
             {"layer_gcode", "G92 E0\nT{initial_tool}", stopped, "T"},
         }) {
        INFO(one.gcode);
        const Sliced2 result{sliced(ring_items({{one.key, one.gcode}}), {ring()})};
        const Sliced2 off{sliced(ring_items({{one.key, one.gcode}, {"arachne_3d_join_layers", "0"}}), {ring()})};
        CHECK(moves_of(result) == moves_of(off));
        const std::string warning{joined_warning(result)};
        INFO(warning);
        CHECK(warning.find(" 0 of ") != std::string::npos);
        CHECK(warning.find(one.reason) != std::string::npos);
        CHECK(warning.find("G-code of the printer settings has " + one.command + ",") != std::string::npos);
    }
    // Commands which neither wait nor move the head stay inside the bead. A comment is no command, and what stands
    // behind a value in braces is in the middle of its line: the T of M104 is no tool change.
    const Sliced2 plain{sliced(ring_items({{"layer_gcode",
        "G92 E0\nM201 X{1000} Y{1000}\nM74 W[extruded_weight_total]\nM204 S800\nM104 S{200} T{initial_tool}\n"
        "M106 S128\nM117 T1 M600\n; M600\n{if layer_num > 5}M106 S{100 + 28} T0{endif}"}}), {ring()})};
    INFO(joined_warning(plain));
    CHECK(breaks(plain.read, 1) == std::vector<std::string>{});
    // The layer change G-code of Prusa's own profile for the MK4S.
    const std::string x{"{interpolate_table(extruded_weight_total, (0,4000), (1400,2500), (20000,2500))}"};
    const Sliced2 stock{sliced(ring_items({
        {"before_layer_gcode", ";BEFORE_LAYER_CHANGE\nG92 E0.0\n;[layer_z]\nM201 X" + x + " Y" + x + "\n"},
        {"layer_gcode", ";AFTER_LAYER_CHANGE\n;[layer_z]\n{if ! spiral_vase}M74 W[extruded_weight_total]{endif}\n"}}),
        {ring()})};
    INFO(joined_warning(stock));
    CHECK(breaks(stock.read, 1) == std::vector<std::string>{});
    CHECK(count_of(stock.gcode, "M74 W") > 10);
    CHECK(breaks(today.read, 1) != std::vector<std::string>{});
}

TEST_CASE("Join layers: the wait of a nozzle which goes back from an offset is not inside the bead", "[JoinedPath]")
{
    // A range without offsets and without waiting: the nozzle which goes into it is still waited for, as below.
    const auto without = [](Model &model, DynamicPrintConfig &) {
        ModelConfig range;
        range.set_deserialize_strict("layer_height", "0.15");
        range.set_deserialize_strict("enable_temperature_offsets", "0");
        range.set_deserialize_strict("temperature_wait_for_region_change", "0");
        model.objects.front()->layer_config_ranges[{1., 2.}] = range;
    };
    const Sliced2 result{sliced(ring_items({{"enable_temperature_offsets", "1"}, {"temperature_offset_layers", "all"},
        {"external_perimeter_temperature_offset", "-10"}, {"temperature_change_threshold", "0"},
        {"temperature_wait_for_region_change", "1"}}), {ring()}, 1, without)};
    // Every command which waits comes after a retraction, not after a line of the bead.
    bool retracted{true};
    std::size_t next{0}, waits{0};
    for (const Move &move : result.read.moves) {
        for (; next < move.line; ++next)
            if (result.read.lines[next].rfind("M109", 0) == 0 && move.layer >= 2) {
                ++waits;
                INFO("layer " << move.layer << ": " << result.read.lines[next]);
                CHECK(retracted);
            }
        if (move.retracts())
            retracted = true;
        else if (move.extrudes())
            retracted = false;
    }
    CHECK(waits > 0);
}

TEST_CASE("Join layers: a join which was planned and is not written is not counted as made", "[JoinedPath]")
{
    namespace Order = Slic3r::GCode::ExtrusionOrder;
    Print print;
    Model model;
    DynamicPrintConfig config{config_with(ring_items())};
    Test::init_print({ring()}, print, model, config);
    print.process();
    const PrintObject &object{*print.objects().front()};
    Slic3r::GCode::PrintOrder3D::Joins joins;
    joins.init(print);
    const std::size_t planned{joins.counts().at(&object).joined};
    REQUIRE(planned > 10);
    // At export something else than its one line comes for a layer, for two copies of it: nothing is planned.
    CHECK_FALSE(joins.plan(*object.layers()[5], 0, {}));
    CHECK_FALSE(joins.plan(*object.layers()[5], 1, {}));
    // The line of the layer above comes as it should, but no bead comes up to it.
    const Layer &above{*object.layers()[object.layer_count() - 1]};
    const ExtrusionEntity *entity{above.regions().front()->perimeters().entities.front()};
    while (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
        entity = collection->entities.front();
    const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)};
    REQUIRE(loop != nullptr);
    Slic3r::GCode::SmoothPath smooth;
    for (const ExtrusionPath &path : loop->paths) {
        smooth.push_back({path.attributes(), {}});
        for (const Point &point : path.polyline.points)
            smooth.back().path.push_back({point});
    }
    std::vector<Order::SliceExtrusions> normal(1);
    normal.front().common_extrusions.push_back({&above.regions().front()->region()});
    normal.front().common_extrusions.front().perimeters.push_back({smooth, false, loop, 0});
    CHECK_FALSE(joins.plan(above, 0, normal));

    const std::vector<std::string> warnings{joins.warnings()};
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(warnings.front().find(" " + std::to_string(planned - 2) + " of " + std::to_string(planned + 1) +
        " layer changes") != std::string::npos);
    CHECK(warnings.front().find("2 x planned and not made") != std::string::npos);
    CHECK(warnings.front().find("planned and not made") != std::string::npos);
}

TEST_CASE("Join layers: walls of several lines are not joined, and this is told", "[JoinedPath]")
{
    const Sliced2 walls{sliced(ring_items({{"perimeters", "3"}}), {ring()})};
    const int layers{int(heights(walls.read).size())};
    const std::string warning{joined_warning(walls)};
    INFO(warning);
    CHECK(warning.find(" 0 of " + std::to_string(layers - 1) + " layer changes") != std::string::npos);
    CHECK(warning.find(std::to_string(layers - 1) + " x no wall with a lower pass to climb onto") != std::string::npos);
    CHECK(warning.find("What this build can join") != std::string::npos);
    // Switched off, nothing is told.
    CHECK(joined_warning(sliced(ring_items({{"perimeters", "3"}, {"arachne_3d_join_layers", "0"}}), {ring()}))
              .empty());
}

TEST_CASE("Join layers: the pressure equalizer keeps the bead whole", "[JoinedPath]")
{
    const Sliced2 result{sliced(ring_items({{"max_volumetric_extrusion_rate_slope_positive", "1.8"},
        {"max_volumetric_extrusion_rate_slope_negative", "1.8"}}), {ring()})};
    CHECK(breaks(result.read, 1) == std::vector<std::string>{});
    CHECK(falls(result.read, 1) == 0);
}

TEST_CASE("Join layers: off, and not selected, the print is that of Arachne", "[JoinedPath]")
{
    const auto body = [](const std::string &gcode) {
        const std::size_t from{gcode.find('\n') + 1};
        return gcode.substr(from, gcode.find("; prusaslicer_config = begin") - from);
    };
    for (const std::string route : {"off", "half_height"}) {
        INFO(route);
        const Sliced2 arachne{sliced(ring_items({{"perimeter_generator", "arachne"}, {"continuous_route", route}}),
            {ring()})};
        const Sliced2 off{sliced(ring_items({{"arachne_3d_join_layers", "0"}, {"continuous_route", route}}), {ring()})};
        CHECK(body(arachne.gcode) == body(off.gcode));
        CHECK(joined_warning(off).empty());
        CHECK(joined_warning(arachne).empty());
    }
}

// ---- The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md, STEP-02d): what the export tells

namespace {

// A thin wall of three lines without infill, as the owner's pot has it, with the entry of the method selected.
Items thin_items(const Items &more = {})
{
    Items items{{"perimeters", "3"}, {"perimeter_generator", "arachne_3d"}, {"continuous_route", "half_height"},
        {"continuous_route_thin_wall_order", "crossing"}, {"external_perimeter_extrusion_width", "0.48"},
        {"continuous_route_seam_without_infill", "layer_end"}, {"enable_temperature_offsets", "0"},
        {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}, {"retract_length", "0.8"},
        {"retract_layer_change", "1"}, {"gcode_resolution", "0.008"}, {"seam_position", "rear"},
        {"machine_max_jerk_z", "2"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// 15 layers of 0.2 mm, the change into the second of them from the first layer: 13 of 14 changes can be joined.
TriangleMesh thin_tube(const double outer = 15., const double thick = 1.45, const int sides = 180)
{
    return RouteTest::Parts::tube(outer, outer - thick, 3., sides);
}

const std::string Entry{"\"Where the layer below ends, and go on without a stop\""};

// The text is in the report, once.
void check_told(const std::string &report, const std::string &text)
{
    INFO(text);
    CHECK(count_of(report, text) == 1);
}

bool tells(const std::string &report, const std::string &text) { return report.find(text) != std::string::npos; }

// The number behind `before`.
double number_after(const std::string &report, const std::string &before)
{
    const std::size_t at{report.find(before)};
    REQUIRE(at != std::string::npos);
    return std::stod(report.substr(at + before.size()));
}

// How far the climb of each layer of the thin tube starts beyond that of the layer below, round its middle, mm on the
// outer line: the middle one of them.
double climb_moves_on(const Read &read)
{
    Vec2d low{1e9, 1e9}, high{-1e9, -1e9};
    std::map<int, Vec2d> start;
    for (const Move &move : read.moves) {
        if (move.layer < 0 || !move.extrudes())
            continue;
        low = low.cwiseMin(Vec2d{move.x, move.y});
        high = high.cwiseMax(Vec2d{move.x, move.y});
        if (move.z > move.z0 + 1e-6)
            start.try_emplace(move.layer, move.x0, move.y0);
    }
    const Vec2d middle{(low + high) / 2.};
    std::vector<double> on;
    std::optional<double> before;
    for (const auto &[layer, at] : start) {
        const double angle{std::atan2(at.y() - middle.y(), at.x() - middle.x())};
        if (before)
            on.push_back(14.76 * std::abs(std::remainder(angle - *before, 2. * PI)));
        before = angle;
    }
    REQUIRE(on.size() > 5);
    std::sort(on.begin(), on.end());
    return on[on.size() / 2];
}

} // namespace

TEST_CASE("Join layers: a thin wall joined inside is told with its chain and how the seam winds",
    "[JoinedPath][Inside]")
{
    const Sliced2 joined{sliced(thin_items(), {thin_tube()})};
    const std::string report{joined_warning(joined)};
    INFO(report);
    check_told(report, "13 of 14 layer changes of ");
    check_told(report, " are joined: 13 inside the wall, in 1 chain from height 0.4 mm.");
    // What the report says, in the G-code: from the chain's start on the bead goes on to the top.
    CHECK(breaks(joined.read, 1) == std::vector<std::string>{});
    // The seam goes on by about the same each layer, and one turn takes a lap of the outer line.
    check_told(report, " The seam winds round the part, about ");
    const double on{number_after(report, " The seam winds round the part, about ")};
    CHECK(on == Approx(climb_moves_on(joined.read)).margin(0.7));
    CHECK(number_after(report, " mm per layer, one turn in ") * on == Approx(2. * PI * 14.76).margin(on));
    // Nothing of walls of one line or of the climb length, which this join does not use.
    CHECK_FALSE(tells(report, "one line"));
    CHECK_FALSE(tells(report, "climb length"));
    CHECK_FALSE(tells(report, "The bead starts"));
    CHECK_FALSE(tells(report, "Stops: 1 x the first layers stay as they are. On"));
    CHECK_FALSE(tells(report, Entry));
    for (const std::string &warning : joined.warnings)
        CHECK_FALSE(tells(warning, "seam settings are not followed"));

    // Where the Z jerk slows the climb, it is told of the climb inside the wall.
    const Sliced2 fast{sliced(thin_items({{"external_perimeter_speed", "100"}, {"first_internal_perimeter_speed", "100"},
        {"max_volumetric_speed", "0"}, {"filament_max_volumetric_speed", "0"}}), {thin_tube()})};
    const std::string slowed{joined_warning(fast)};
    INFO(slowed);
    check_told(slowed, " The climb inside the wall is written at 32 mm/s where its line runs at 100 mm/s: the Z "
                       "jerk limit allows no more.");
    CHECK_FALSE(tells(slowed, "climb length"));
}

TEST_CASE("Join layers: with the entry not selected the print is as without, and the report names it",
    "[JoinedPath][Inside]")
{
    const auto body = [](const Sliced2 &of) {
        const std::size_t from{of.gcode.find('\n') + 1};
        return of.gcode.substr(from, of.gcode.find("; prusaslicer_config = begin") - from);
    };
    const Items kept = GENERATE(Items{{"continuous_route_seam_without_infill", "seam_settings"}},
        Items{{"continuous_route_seam_without_infill", "layer_below"}, {"continuous_route_join_at_infill", "1"}});
    CAPTURE(kept.front().second);
    Items items{thin_items(kept)}, joins_off{items};
    joins_off.emplace_back("arachne_3d_join_layers", "0");
    const Sliced2 not_selected{sliced(items, {thin_tube()})}, off{sliced(joins_off, {thin_tube()})};
    CHECK(body(not_selected) == body(off));
    const std::string report{joined_warning(not_selected)};
    INFO(report);
    check_told(report, "0 of 14 layer changes of ");
    check_told(report, " 13 x the next layer starts elsewhere");
    // The last words: other sentences speak of "these changes" of the stops.
    const std::string last{" Up to 13 more could go on inside the wall: select " + Entry +
                           " in 'Continuous route: seam on layers without infill'."};
    check_told(report, last);
    CHECK(report.rfind(last) + last.size() == report.size());
    CHECK_FALSE(tells(report, "not covered"));
    CHECK_FALSE(tells(report, "The seam winds"));
    // Walls which are not in the crossing order stay with their reason.
    Items hole_last{items};
    hole_last.emplace_back("continuous_route_thin_wall_order", "hole_last");
    const std::string other{joined_warning(sliced(hole_last, {thin_tube()}))};
    INFO(other);
    check_told(other, " x no infill below to climb from");
    check_told(other, " Without infill below, only a thin wall of three lines in the thin wall order 'Hole part way "
                      "(crossing)' is joined, inside the wall, with 'Seam on layers without infill' at 'Where the "
                      "layer below ends, and go on without a stop'.");
    CHECK_FALSE(tells(other, "Up to "));
}

TEST_CASE("Join layers: the limits which stay inside a thin wall are told in plain words", "[JoinedPath][Inside]")
{
    TriangleMesh two{thin_tube()};
    {
        TriangleMesh second{thin_tube()};
        second.translate(40.f, 0.f, 0.f);
        two.merge(second);
    }
    const std::string one_after_another{
        " Printed one after another ('Complete individual objects') they can be joined."};

    std::string report{joined_warning(sliced(thin_items(), {two}))};
    INFO(report);
    check_told(report, " On 13 layers, from height 0.6 mm, there is more than one part. There the print goes from "
                       "part to part, so the layers are not joined and the seams stay where the seam settings put "
                       "them. This build joins only layers with one part.");

    report = joined_warning(sliced(thin_items(), {thin_tube()}, 2));
    INFO(report);
    check_told(report, " On 13 layers, from height 0.6 mm, more than one copy is printed layer by layer." +
                           one_after_another);

    const Sliced2 objects{sliced(thin_items(), {thin_tube(), thin_tube(8.)})};
    report = joined_warning(objects);
    INFO(report);
    check_told(report, " On 13 layers, from height 0.6 mm, another object is printed at the same height." +
                           one_after_another);
    CHECK_FALSE(tells(report, "copy"));

    report = joined_warning(sliced(thin_items({{"continuous_route_max_seam_move", "0.01"}}), {thin_tube()}));
    INFO(report);
    check_told(report, " On 13 layers, from height 0.6 mm, 'Continuous route: seam move limit' (0.01 mm) keeps the "
                       "seam from moving on.");

    // With all heights.
    report = joined_warning(sliced(thin_items({{"continuous_route_min_joint_flow", "150%"}}), {thin_tube()}));
    INFO(report);
    check_told(report, " On 13 layers, at heights 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2, 2.2, 2.4, 2.6, 2.8 and 3 mm, "
                       "the climb would need less than 'Continuous route: minimum joint flow' (150 %).");

    report = joined_warning(sliced(thin_items(), {thin_tube(15., 1.45, 12)}));
    INFO(report);
    check_told(report, ", there is no crossing: a corner of the model lies on the joint.");

    report = joined_warning(sliced(thin_items(), {thin_tube(15., 1.9)}));
    INFO(report);
    check_told(report, ", there is no crossing: the wall is not of three lines, one inner perimeter between the two "
                       "outer ones, as with two middle lines or none.");

    report = joined_warning(sliced(thin_items({{"external_perimeter_extrusion_width", "0.52"}}), {thin_tube(15., 1.5)}));
    INFO(report);
    check_told(report, " the wall is outside what the bead model has judged for a climb inside it: layers of 0.14 "
                       "to 0.3 mm, an inner perimeter of 0.55 to 0.7 mm, outer perimeters of 0.42 to 0.5 mm, a link "
                       "length of 3 to 5 mm and a curve steepness of 12 to 20.");
    CHECK_FALSE(tells(report, "a climb from the infill"));
}

TEST_CASE("Join layers: a painted seam which stops a change is told", "[JoinedPath][Inside]")
{
    // Sliced and exported by painted_where() already: a second export of a print with warnings is not to be asked.
    const auto painted{RouteTest::Parts::painted_where(thin_items(), thin_tube(), TriangleStateType::ENFORCER,
        [](const Vec2d &middle) { return middle.x() > 14.5 && std::abs(middle.y()) < 0.6; })};
    std::string report;
    for (const auto &warning : painted->print.step_state_with_warnings(psGCodeExport).warnings)
        if (tells(warning.message, "'Join layers'"))
            report = warning.message;
    INFO(report);
    check_told(report, " On 13 layers, from height 0.6 mm, the painted seam is kept there.");
}

TEST_CASE("Join layers: a wall which steps sideways is stopped at the largest wall move set", "[JoinedPath][Inside]")
{
    TriangleMesh stepped{RouteTest::Parts::tube(15., 13.55, 1.6)};
    {
        TriangleMesh upper{RouteTest::Parts::tube(15.15, 13.7, 1.4)};
        upper.translate(0.f, 0.f, 1.6f);
        stepped.merge(upper);
    }
    const std::string report{joined_warning(sliced(thin_items(), {stepped}))};
    INFO(report);
    check_told(report, "12 of 14 layer changes of ");
    check_told(report, " are joined: 12 inside the wall, in 2 chains, the first from height 0.4 mm.");
    check_told(report, " On 1 layer, at height 1.8 mm, the inner perimeter lies 0.05 mm or more beside that of the "
                       "layer below ('Continuous route: climb inside the wall, largest wall move'), or the two run "
                       "different ways.");
    const std::string wider{
        joined_warning(sliced(thin_items({{"continuous_route_inside_wall_move", "0.3"}}), {stepped}))};
    INFO(wider);
    check_told(wider, "13 of 14 layer changes of ");
    CHECK_FALSE(tells(wider, "largest wall move"));
}

TEST_CASE("Join layers: with climbs from the infill and inside the wall each is named", "[JoinedPath][Inside]")
{
    // The thin wall on a disc 1 mm high, which has infill.
    TriangleMesh cup{make_cylinder(15., 1.)};
    TriangleMesh wall{thin_tube()};
    wall.translate(0.f, 0.f, 1.f);
    cup.merge(wall);
    const std::string report{joined_warning(sliced(thin_items({{"fill_density", "20%"}, {"bottom_solid_layers", "2"},
        {"continuous_route_join_at_infill", "1"}, {"external_perimeter_speed", "100"}, {"perimeter_speed", "100"},
        {"first_internal_perimeter_speed", "100"}, {"second_internal_perimeter_speed", "100"},
        {"max_volumetric_speed", "0"}, {"filament_max_volumetric_speed", "0"}}), {cup}))};
    INFO(report);
    check_told(report, " from the infill onto the wall, ");
    check_told(report, " inside the wall, in 1 chain from height ");
    check_told(report, " The climb from the infill is written at ");
    check_told(report, " The climb inside the wall is written at ");
}

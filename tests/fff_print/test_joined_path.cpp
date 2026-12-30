// A planned path (plan Arachne3D2, SH-S1 and SH-S2): the entry at which it takes the place of a copy's walls and
// infill adds and loses nothing.

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using RouteTest::Parts::plate;
using RouteTest::Parts::tube;
namespace JoinedPath = Slic3r::GCode::JoinedPath;
namespace Order = Slic3r::GCode::ExtrusionOrder;

namespace {

// Without line 1 (the date) and everything from the config block on, as body() of golden.sh.
std::string body(const std::string &gcode)
{
    const std::size_t from{gcode.find('\n') + 1};
    const std::size_t to{gcode.find("; prusaslicer_config = begin")};
    REQUIRE(to != std::string::npos);
    return gcode.substr(from, to - from);
}

// The first line at which two files differ, with its number; empty where they are equal.
std::string first_difference(const std::string &expected, const std::string &got)
{
    if (expected == got)
        return {};
    std::size_t from{0}, line{1};
    while (from < expected.size() && from < got.size() && expected[from] == got[from])
        if (expected[from++] == '\n')
            ++line;
    const auto line_at = [from](const std::string &text) {
        const std::size_t begin{from == 0 ? std::string::npos : text.rfind('\n', from - 1)};
        const std::size_t start{begin == std::string::npos ? 0 : begin + 1};
        return text.substr(start, text.find('\n', start) - start);
    };
    return "line " + std::to_string(line) + ": \"" + line_at(expected) + "\" became \"" + line_at(got) + "\"";
}

struct Hook
{
    explicit Hook(JoinedPath::PlanForTest plan) { JoinedPath::plan_for_test = std::move(plan); }
    ~Hook() { JoinedPath::plan_for_test = nullptr; }
};

// What a plan which repeats the normal order held.
struct Held
{
    std::size_t plans{0}, pieces{0}, walls{0}, infill{0}, ironing{0}, visits{0}, ramps{0}, foundations{0}, routed{0};

    void add(const JoinedPath::LayerPath &path)
    {
        ++plans;
        for (const JoinedPath::Piece &piece : path.pieces) {
            ++pieces;
            walls += piece.kind == JoinedPath::Kind::Wall;
            infill += piece.kind == JoinedPath::Kind::Infill;
            ironing += piece.kind == JoinedPath::Kind::Ironing;
            visits += piece.visit.has_value();
            ramps += !piece.ramp.empty();
            routed += piece.part != GCode::Routes::Part::Whole;
            foundations += !piece.path.empty() && piece.path.front().path_attributes.pass_index == 0;
        }
    }
};

struct Compared
{
    std::string normal, planned;
    Held held;
};

// The G-code of a print, and that of the same print made again with a plan of every copy and layer which repeats the
// normal order, changed by `change`. Made twice: a print whose export is done cannot be exported again with warnings.
Compared compared(const std::function<void(Print &, Model &)> &make,
    const std::function<void(JoinedPath::LayerPath &)> &change = {})
{
    Compared result;
    {
        Print print;
        Model model;
        make(print, model);
        print.process();
        result.normal = body(Test::gcode(print));
    }
    Print print;
    Model model;
    make(print, model);
    print.process();
    const Hook hook{[&](const Layer &, std::size_t, const std::vector<Order::SliceExtrusions> &normal) {
        JoinedPath::LayerPath path{JoinedPath::repeat_normal(normal)};
        result.held.add(path);
        if (change)
            change(path);
        return std::optional<JoinedPath::LayerPath>{std::move(path)};
    }};
    result.planned = body(Test::gcode(print));
    return result;
}

Compared compared(const Items &items, const std::vector<TriangleMesh> &meshes, const unsigned copies = 1,
    const std::function<void(JoinedPath::LayerPath &)> &change = {})
{
    return compared([&](Print &print, Model &model) {
        Test::init_print(std::vector<TriangleMesh>{meshes}, print, model, config_with(items), false, copies);
    }, change);
}

// Infill, top and bottom, no route.
Items filled(const Items &more = {})
{
    Items items{{"continuous_route", "off"}, {"fill_density", "15%"}, {"top_solid_layers", "2"},
        {"bottom_solid_layers", "2"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

TriangleMesh box() { return make_cube(12., 12., 2.); }

} // namespace

TEST_CASE("Joined path: a plan which repeats the normal order writes the normal print", "[JoinedPath]")
{
    SECTION("box") {
        const Compared result{compared(filled(), {box()})};
        CHECK(result.held.walls > 0);
        CHECK(result.held.infill > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("two copies, arcs, wipe") {
        const Compared result{compared(filled({{"arc_fitting", "emit_center"}, {"wipe", "1"}, {"retract_length", "1"}}),
            {make_cylinder(8., 2.)}, 2)};
        CHECK(result.held.pieces > 0);
        CHECK(result.normal.find("G3 ") != std::string::npos);
        CHECK(result.normal.find(";WIPE_START") != std::string::npos);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("holes, the walls of a hole at the infill") {
        const Compared result{compared(filled({{"fill_pattern", "grid"}, {"solid_infill_below_area", "0"},
            {"hole_walls_order", "at_infill"}, {"retract_length", "1"}, {"use_relative_e_distances", "1"},
            {"layer_gcode", "G92 E0"}}), {plate(30., 30., {{{9., 9.}, 4.}, {{21., 19.}, 3.}})})};
        CHECK(result.held.visits > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("holes, lowered walls of a hole and their ramps") {
        const Compared result{compared(filled({{"continuous_route", "half_height"},
            {"continuous_route_join_at_infill", "1"}, {"fill_pattern", "grid"}, {"solid_infill_below_area", "0"},
            {"hole_walls_order", "at_infill"}, {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}}),
            {plate(30., 30., {{{13., 16.}, 4.}})})};
        CHECK(result.held.visits > 0);
        CHECK(result.held.ramps > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("overhang with dynamic overhang speeds") {
        const Compared result{compared(filled({{"enable_dynamic_overhang_speeds", "1"}, {"cooling", "1"},
            {"enable_dynamic_fan_speeds", "1"}}), {Test::mesh(Test::TestMesh::overhang)})};
        CHECK(result.held.walls > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("bridge in two passes, infill and walls") {
        const Compared result{compared(filled({{"two_pass_bridge_scope", "bridge_infill_and_perims"}}),
            {Test::mesh(Test::TestMesh::bridge)})};
        CHECK(result.held.foundations > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("supports") {
        const Compared result{compared(filled({{"support_material", "1"}}),
            {Test::mesh(Test::TestMesh::overhang)})};
        CHECK(result.held.walls > 0);
        CHECK(result.normal.find(";TYPE:Support material") != std::string::npos);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("every speed and fan role, ironing, infill first") {
        const Compared result{compared(filled({{"infill_first", "1"}, {"ironing", "1"}, {"gap_fill_enabled", "1"},
            {"cooling", "1"}, {"slowdown_below_layer_time", "20"}, {"fan_always_on", "1"},
            {"small_perimeter_speed", "12"}, {"external_perimeter_speed", "31"}, {"perimeter_speed", "46"},
            {"infill_speed", "71"}, {"solid_infill_speed", "62"}, {"top_solid_infill_speed", "33"},
            {"gap_fill_speed", "21"}, {"ironing_speed", "17"}, {"max_volumetric_speed", "9"},
            {"seam_position", "nearest"}}), {plate(20., 14., {{{5., 7.}, 1.2}})})};
        CHECK(result.held.ironing > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
    SECTION("lines of a route, printed as halves") {
        const Compared result{compared({{"continuous_route", "half_height"}}, {tube(10., 7., 2.)})};
        CHECK(result.held.walls > 0);
        CHECK(first_difference(result.normal, result.planned) == "");
    }
}

TEST_CASE("Joined path: a changed plan changes the print", "[JoinedPath]")
{
    bool changed{false};
    const Compared result{compared(filled(), {box()}, 1, [&changed](JoinedPath::LayerPath &path) {
        if (!changed && !path.pieces.empty()) {
            path.pieces.front().path.front().path_attributes.mm3_per_mm *= 1.01;
            changed = true;
        }
    })};
    REQUIRE(changed);
    CHECK(first_difference(result.normal, result.planned) != "");
}

// The owner's projects: SLIC3R_OWNER_INPUTS names the folder with the copies which clean_3mf.py made (no script in
// them). pot_v2 as saved, the rocket with its route off.
TEST_CASE("Joined path: the normal print of the owner's projects", "[.][JoinedPathOwner]")
{
    const char *inputs{std::getenv("SLIC3R_OWNER_INPUTS")};
    if (inputs == nullptr)
        SKIP("SLIC3R_OWNER_INPUTS is not set");
    const auto [name, route_off]{GENERATE(std::pair{"pot_v2", false}, std::pair{"rocket", true})};
    DynamicPrintConfig config;
    Model model;
    ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::EnableSilent};
    boost::optional<Semver> version;
    REQUIRE(load_3mf((std::string{inputs} + "/" + name + ".3mf").c_str(), config, context, &model, false, version));
    REQUIRE(config.opt_serialize("post_process").empty());
    if (route_off)
        config.set_deserialize_strict("continuous_route", "off");
    const Compared result{compared([&](Print &print, Model &made) {
        made = model;
        Test::init_print(std::vector<TriangleMesh>{}, print, made, config);
    })};
    INFO(name << ": " << result.held.pieces << " pieces in " << result.held.plans << " plans, " << result.held.walls
              << " walls, " << result.held.infill << " of infill, " << result.held.visits << " of them walls between, "
              << result.held.foundations << " foundations");
    WARN(name << ": " << result.normal.size() << " characters compared, " << result.held.pieces << " pieces");
    CHECK(result.held.pieces > 0);
    CHECK(first_difference(result.normal, result.planned) == "");
}

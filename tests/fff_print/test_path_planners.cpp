// The planners of a print (plan Arachne3D2 relay, STEP-01 part A): a continuous route gives way on what a planner
// orders, line by line, and 'Join layers' of Arachne 3D leaves those walls alone. The planner here is one of the test,
// which writes its layers as the normal print does.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
#include "libslic3r/GCode/PrintOrder3D/Joins.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using RouteTest::Parts::plate;
using RouteTest::Parts::tube;
namespace JoinedPath = Slic3r::GCode::JoinedPath;
namespace Order = Slic3r::GCode::ExtrusionOrder;

namespace {

// Orders what it is told to, and plans each layer which holds some of it.
struct Taker final : JoinedPath::Planner
{
    std::unordered_set<const ExtrusionEntity *> taken;
    std::set<const Layer *> layers; // which hold something taken
    std::function<void(JoinedPath::Piece &)> change;
    std::size_t plans{0};

    void take(const Layer &layer, const ExtrusionEntity &entity)
    {
        taken.insert(&entity);
        layers.insert(&layer);
        if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)})
            for (const ExtrusionEntity *one : collection->entities)
                take(layer, *one);
    }

    bool orders(const ExtrusionEntity *entity) const override { return taken.count(entity) > 0; }

    std::optional<JoinedPath::LayerPath> plan(const Layer &layer, std::size_t,
        const std::vector<Order::SliceExtrusions> &normal) override
    {
        if (layers.count(&layer) == 0)
            return std::nullopt;
        ++plans;
        JoinedPath::LayerPath path{JoinedPath::repeat_normal(normal)};
        if (change)
            for (JoinedPath::Piece &piece : path.pieces)
                change(piece);
        return path;
    }
};

// Takes the walls and the fills of the islands which `picked` names, by the layer's number and their collection.
using Picked = std::function<bool(std::size_t, const ExtrusionEntity &)>;
void take(Taker &taker, const Print &print, const Picked &picked)
{
    const auto layers{print.objects().front()->layers()};
    for (std::size_t index = 0; index < layers.size(); ++index)
        for (const LayerRegion *region : layers[index]->regions())
            for (const ExtrusionEntityCollection *of : {&region->perimeters(), &region->fills()})
                for (const ExtrusionEntity *entity : of->entities)
                    if (picked(index, *entity))
                        taker.take(*layers[index], *entity);
}

struct Out
{
    std::string gcode;
    std::vector<std::string> warnings;
    std::size_t layers{0}, plans{0};
};

using Choose = std::function<void(Taker &, const Print &)>;
// Changes of the model before it is sliced.
using Change = std::function<void(ModelObject &)>;

void make(Print &print, Model &model, const Items &items, const TriangleMesh &mesh, const Change &change)
{
    DynamicPrintConfig config{config_with(items)};
    Test::init_print({mesh}, print, model, config);
    if (change) {
        change(*model.objects.front());
        print.apply(model, config);
    }
    print.process();
}

// The print of `mesh`; with `choose`, with a planner of the test before the others.
Out print_of(const Items &items, const TriangleMesh &mesh, const Choose &choose = {}, const Change &change = {})
{
    Print print;
    Model model;
    make(print, model, items, mesh, change);
    Taker taker;
    if (choose)
        choose(taker, print);
    struct Hook
    {
        ~Hook() { JoinedPath::planner_for_test = nullptr; }
    } hook;
    JoinedPath::planner_for_test = choose ? &taker : nullptr;
    Out out;
    out.gcode = Test::gcode(print);
    out.layers = print.objects().front()->layers().size();
    out.plans = taker.plans;
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        out.warnings.push_back(warning.message);
    return out;
}

const Choose everything{[](Taker &taker, const Print &print) {
    take(taker, print, [](std::size_t, const ExtrusionEntity &) { return true; });
}};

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

// Each wall extrusion whose ";TYPE:" holds `type`: layer, place, height, filament and speed.
std::vector<std::string> moves_of(const std::string &gcode, const std::string &type,
    const std::function<bool(const GcodeLine &)> &where = {})
{
    std::vector<std::string> result;
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line) && line.type.find(type) != std::string::npos && (!where || where(line))) {
            char text[160];
            std::snprintf(text, sizeof(text), "%d %.3f %.3f %.3f %.5f %.0f", line.layer, line.x, line.y, line.z,
                line.e, line.f);
            result.emplace_back(text);
        }
    return result;
}

std::vector<std::string> sorted(std::vector<std::string> moves)
{
    std::sort(moves.begin(), moves.end());
    return moves;
}

std::vector<std::string> offset_warnings(const Out &out)
{
    std::vector<std::string> result;
    for (const std::string &warning : out.warnings)
        if (warning.find("The internal seam offset was kept") != std::string::npos)
            result.push_back(warning);
    return result;
}

// Two cubes of 10 mm and 2 mm height side by side, `gap` mm apart: in the object the first lies left of 0.
TriangleMesh pair_of_cubes(const float gap)
{
    TriangleMesh result{make_cube(10., 10., 2.)};
    TriangleMesh second{make_cube(10., 10., 2.)};
    second.translate(10.f + gap, 0.f, 0.f);
    result.merge(second);
    return result;
}

// Whether an island collection is that of the left cube.
bool left_of(const ExtrusionEntity &entity) { return entity.first_point().x() < 0; }

// The X in the G-code halfway between the two cubes.
double middle_of(const std::string &gcode)
{
    double least{1e9}, most{-1e9};
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line)) {
            least = std::min(least, line.x);
            most = std::max(most, line.x);
        }
    return (least + most) / 2.;
}

// The text of the G-code from the first to the last wall extrusion of one cube on each layer.
std::vector<std::string> block_of(const std::string &gcode, const bool left)
{
    const std::vector<GcodeLine> lines{parse(gcode)};
    const double middle{middle_of(gcode)};
    std::map<int, std::pair<std::size_t, std::size_t>> ranges;
    for (std::size_t i = 0; i < lines.size(); ++i)
        if (is_wall(lines[i]) && (lines[i].x < middle) == left) {
            const auto [at, added]{ranges.emplace(lines[i].layer, std::make_pair(i, i))};
            at->second.second = i;
        }
    std::vector<std::string> result;
    for (const auto &[layer, range] : ranges)
        for (std::size_t i = range.first; i <= range.second; ++i) {
            // Nothing of the other cube inside the block.
            CHECK((!is_wall(lines[i]) || (lines[i].x < middle) == left));
            result.push_back(lines[i].text);
        }
    return result;
}

const Items Relative{{"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}};

Items with(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// What the planner of the routes has for a print, by the question the export asks.
struct Asked
{
    std::size_t routes{0}, orders{0}, visits{0}, infill_starts{0}, held{0}, no_scarf{0};
};

Asked asked(const Items &items, const TriangleMesh &mesh, const Change &change = {})
{
    Print print;
    Model model;
    make(print, model, items, mesh, change);
    const Planned planned{print};
    Asked result;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities) {
                const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)};
                REQUIRE(island != nullptr);
                result.orders += planned.planner.order_of(island) != nullptr;
                result.visits += planned.planner.visits_of(island) != nullptr;
                result.infill_starts += planned.planner.infill_start_of(island) != nullptr;
                for (const ExtrusionEntity *line : island->entities) {
                    result.routes += planned.planner.find(line) != nullptr;
                    result.held += planned.planner.held_start(line) != nullptr;
                    result.no_scarf += planned.planner.takes_no_scarf(line);
                }
            }
    return result;
}

// A wall of one line for 'Join layers'.
Items ring_items(const bool join)
{
    return {{"perimeters", "1"}, {"perimeter_generator", "arachne_3d"}, {"continuous_route", "off"},
        {"layer_height", "0.15"}, {"first_layer_height", "0.2"}, {"enable_temperature_offsets", "0"},
        {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}, {"continuous_route_link_length", "5"},
        {"seam_position", "rear"}, {"arachne_3d_join_layers", join ? "1" : "0"}};
}

std::string join_warning(const Out &out)
{
    for (const std::string &warning : out.warnings)
        if (warning.find("'Join layers'") != std::string::npos)
            return warning;
    return {};
}

// The layers on which the nozzle changes its height while it extrudes.
std::set<int> climbing_layers(const std::string &gcode)
{
    std::set<int> result;
    double z{0.};
    for (const GcodeLine &line : parse(gcode)) {
        if (line.kind == MoveKind::Extrusion && std::abs(line.z - z) > 1e-4)
            result.insert(line.layer);
        z = line.z;
    }
    return result;
}

} // namespace

TEST_CASE("Planners: a box which a planner orders has no route on it", "[JoinedPath][Planners]")
{
    // A seam offset too small to keep the seams apart: the export tells it of walls which are not in a route.
    const Items half{with(Relative, {{"continuous_route", "half_height"}, {"internal_seam_offset", "0.2"}})};
    const Items off{with(half, {{"continuous_route", "off"}})};
    const TriangleMesh box{make_cube(12., 12., 2.)};
    const Out today{print_of(half, box)}, plain{print_of(off, box)}, ordered{print_of(half, box, everything)};

    REQUIRE(moves_of(today.gcode, "External perimeter") != moves_of(plain.gcode, "External perimeter"));
    CHECK(ordered.plans == ordered.layers);
    // The face is there once, point for point that of the route off.
    CHECK(moves_of(ordered.gcode, "External perimeter") == moves_of(plain.gcode, "External perimeter"));
    // No line with a height or a speed of a route.
    CHECK(moves_of(ordered.gcode, "erimeter") == moves_of(plain.gcode, "erimeter"));
    // The first point of each layer is travelled to at the layer's height.
    {
        std::map<int, double> height, first;
        for (const GcodeLine &line : parse(ordered.gcode)) {
            if (line.kind == MoveKind::Extrusion)
                height[line.layer] = std::max(height[line.layer], line.z);
            if (line.kind == MoveKind::Travel && line.text.find(" X") != std::string::npos)
                first.emplace(line.layer, line.z);
        }
        for (int layer = 1; layer < int(ordered.layers); ++layer) {
            INFO("layer " << layer);
            CHECK(std::abs(first.at(layer) - height.at(layer)) < 1e-4);
        }
    }
    CHECK(first_difference(body_of(plain.gcode), body_of(ordered.gcode)) == "");

    REQUIRE_FALSE(offset_warnings(plain).empty());
    REQUIRE(offset_warnings(today) != offset_warnings(plain));
    CHECK(offset_warnings(ordered) == offset_warnings(plain));
    // Nothing is told of a route which is not printed: the warnings are those of the route off (audit 072, note 4).
    CHECK(ordered.warnings == plain.warnings);
}

TEST_CASE("Planners: every question to the routes is answered with none for what a planner orders",
    "[JoinedPath][Planners]")
{
    const auto same_as_route_off = [](const Items &half, const TriangleMesh &mesh, const Change &change = {}) {
        const Items off{with(half, {{"continuous_route", "off"}})};
        const Out today{print_of(half, mesh, {}, change)}, plain{print_of(off, mesh, {}, change)},
            ordered{print_of(half, mesh, everything, change)};
        REQUIRE(body_of(today.gcode) != body_of(plain.gcode));
        CHECK(first_difference(body_of(plain.gcode), body_of(ordered.gcode)) == "");
    };

    SECTION("walls of a hole at the infill, the infill where a route ends") {
        const Items items{with(Relative, {{"continuous_route", "half_height"}, {"continuous_route_join_at_infill", "1"},
            {"fill_density", "15%"}, {"fill_pattern", "grid"}, {"top_solid_layers", "2"}, {"bottom_solid_layers", "2"},
            {"solid_infill_below_area", "0"}, {"hole_walls_order", "at_infill"}})};
        const TriangleMesh mesh{plate(30., 30., {{{13., 16.}, 4.}})};
        const Asked of{asked(items, mesh)};
        REQUIRE(of.routes > 0);
        REQUIRE(of.orders > 0);
        REQUIRE(of.visits > 0);
        REQUIRE(of.infill_starts > 0);
        same_as_route_off(items, mesh);
    }
    SECTION("held seams") {
        const Items items{with(Relative, {{"continuous_route", "half_height"}, {"continuous_route_join_at_infill", "1"},
            {"continuous_route_seam_without_infill", "layer_below"}, {"seam_position", "rotating"},
            {"seam_rotation_count", "8"}})};
        const TriangleMesh mesh{make_cube(12., 12., 2.)};
        // No path on the layer at z 1 to 1.2: its wall holds the seam of the layer below.
        const Change pathless{[](ModelObject &object) {
            ModelConfig &range{object.layer_config_ranges[{1.0, 1.2}]};
            range.set_deserialize_strict("layer_height", "0.2");
            range.set_deserialize_strict("continuous_route_link_length", "60");
        }};
        const Asked of{asked(items, mesh, pathless)};
        REQUIRE(of.held > 0);
        same_as_route_off(items, mesh, pathless);
    }
    SECTION("lines which take no scarf") {
        const Items items{with(Relative, {{"continuous_route", "half_height"}, {"seam_position", "rear"},
            {"scarf_seam_placement", "everywhere"}, {"scarf_seam_only_on_smooth", "0"},
            {"scarf_seam_on_inner_perimeters", "1"}})};
        const TriangleMesh mesh{tube(10., 7., 2.)};
        REQUIRE(asked(items, mesh).no_scarf > 0);
        same_as_route_off(items, mesh);
    }
}

TEST_CASE("Planners: of two islands the one which is not ordered keeps its route", "[JoinedPath][Planners]")
{
    const Items half{with(Relative, {{"continuous_route", "half_height"}})};
    const Items off{with(half, {{"continuous_route", "off"}})};
    const TriangleMesh both{pair_of_cubes(20.f)};
    const Choose left{[](Taker &taker, const Print &print) {
        take(taker, print, [](std::size_t, const ExtrusionEntity &entity) { return left_of(entity); });
    }};
    const Out today{print_of(half, both)}, plain{print_of(off, both)}, ordered{print_of(half, both, left)};

    REQUIRE(block_of(today.gcode, false) != block_of(plain.gcode, false));
    CHECK(block_of(ordered.gcode, false) == block_of(today.gcode, false));
    const auto of_left = [middle = middle_of(plain.gcode)](const GcodeLine &line) { return line.x < middle; };
    CHECK(moves_of(ordered.gcode, "erimeter", of_left) == moves_of(plain.gcode, "erimeter", of_left));
}

TEST_CASE("Planners: of two islands in one order of Half height, the ordered one is printed once",
    "[JoinedPath][Planners]")
{
    const Items half{with(Relative, {{"continuous_route", "half_height"}})};
    const Items off{with(half, {{"continuous_route", "off"}})};
    const TriangleMesh both{pair_of_cubes(0.3f)};
    // The two share one order.
    {
        Print print;
        Model model;
        DynamicPrintConfig config{config_with(half)};
        Test::init_print({both}, print, model, config);
        print.process();
        const Planned planned{print};
        const Layer &layer{*print.objects().front()->layers()[3]};
        std::set<const std::vector<PrintedLine> *> orders;
        std::size_t islands{0};
        for (const LayerRegion *region : layer.regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities) {
                ++islands;
                orders.insert(planned.planner.order_of(dynamic_cast<const ExtrusionEntityCollection *>(entity)));
            }
        REQUIRE(islands == 2);
        REQUIRE(orders.size() == 1);
        REQUIRE(*orders.begin() != nullptr);
    }
    const Out today{print_of(half, both)}, plain{print_of(off, both)};
    const double middle{middle_of(plain.gcode)};
    // The left one has a route today; the right one gives its path up beside it.
    const auto of_left_cube = [middle](const GcodeLine &line) { return line.x < middle; };
    REQUIRE(moves_of(today.gcode, "erimeter", of_left_cube) != moves_of(plain.gcode, "erimeter", of_left_cube));
    for (const bool left : {true, false}) {
        INFO((left ? "the left one ordered" : "the right one ordered"));
        const Out ordered{print_of(half, both, [left](Taker &taker, const Print &print) {
            take(taker, print, [left](std::size_t, const ExtrusionEntity &entity) { return left_of(entity) == left; });
        })};
        const auto of_it = [middle, left](const GcodeLine &line) { return (line.x < middle) == left; };
        const auto of_the_other = [middle, left](const GcodeLine &line) { return (line.x < middle) != left; };
        CHECK(sorted(moves_of(ordered.gcode, "erimeter", of_it)) == sorted(moves_of(plain.gcode, "erimeter", of_it)));
        CHECK(moves_of(ordered.gcode, "erimeter", of_the_other) == moves_of(today.gcode, "erimeter", of_the_other));
    }
}

TEST_CASE("Planners: 'Join layers' leaves a wall which a planner before it orders", "[JoinedPath][Planners]")
{
    const TriangleMesh ring{make_cylinder(10., 3.)};
    const std::string told{"'Join layers' does not act where the print path Arachne3D\xC2\xB2 orders the walls ("};
    // The planner's path shows: half as much plastic again.
    const auto more = [](Taker &taker) {
        taker.change = [](JoinedPath::Piece &piece) {
            for (auto &element : piece.path)
                element.path_attributes.mm3_per_mm *= 1.5;
        };
    };

    SECTION("all layers") {
        const Choose all{[&more](Taker &taker, const Print &print) {
            take(taker, print, [](std::size_t, const ExtrusionEntity &) { return true; });
            more(taker);
        }};
        const Out on{print_of(ring_items(true), ring, all)}, off{print_of(ring_items(false), ring, all)};
        const Out bare{print_of(ring_items(false), ring)};
        CHECK(on.plans == on.layers);
        CHECK(moves_of(on.gcode, "erimeter") != moves_of(bare.gcode, "erimeter"));
        CHECK(first_difference(body_of(off.gcode), body_of(on.gcode)) == "");
        CHECK(climbing_layers(on.gcode).empty());
        const std::string warning{join_warning(on)};
        INFO(warning);
        CHECK(warning.find(" 0 of " + std::to_string(on.layers - 1) + " layer changes") != std::string::npos);
        CHECK(warning.find(told + std::to_string(on.layers) + " layers).") != std::string::npos);
        CHECK(warning.find("This build joins only") == std::string::npos);
        CHECK(join_warning(off).empty());
    }
    SECTION("from the eleventh layer up") {
        const Choose upper{[&more](Taker &taker, const Print &print) {
            take(taker, print, [](const std::size_t layer, const ExtrusionEntity &) { return layer >= 10; });
            more(taker);
        }};
        const Out on{print_of(ring_items(true), ring, upper)};
        CHECK(on.plans == on.layers - 10);
        const std::set<int> climbs{climbing_layers(on.gcode)};
        REQUIRE_FALSE(climbs.empty());
        CHECK(*climbs.rbegin() < 10);
        const std::string warning{join_warning(on)};
        INFO(warning);
        CHECK(warning.find(" 8 of " + std::to_string(on.layers - 1) + " layer changes") != std::string::npos);
        CHECK(warning.find(told + std::to_string(on.layers - 10) + " layers).") != std::string::npos);
    }
}

TEST_CASE("Planners: 'Join layers' orders the layers it joins", "[JoinedPath][Planners]")
{
    Print print;
    Model model;
    DynamicPrintConfig config{config_with(ring_items(true))};
    Test::init_print({make_cylinder(10., 3.)}, print, model, config);
    print.process();
    Slic3r::GCode::PrintOrder3D::Joins joins;
    joins.init(print);
    const JoinedPath::Planners planners{{&joins}};
    const auto layers{print.objects().front()->layers()};
    for (std::size_t index = 0; index < layers.size(); ++index) {
        INFO("layer " << index);
        for (const ExtrusionEntity *island : layers[index]->regions().front()->perimeters().entities) {
            const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(island)};
            REQUIRE(collection != nullptr);
            // The first layer is printed as it is.
            CHECK(planners.orders(island) == (index > 0));
            for (const ExtrusionEntity *line : collection->entities)
                CHECK(planners.orders(line) == (index > 0));
        }
    }
}

TEST_CASE("Planners: there is a reason for half a layer which is too thin", "[JoinedPath][Planners]")
{
    const std::optional<JoinedPath::Reason> reason{JoinedPath::reason_of("HalfTooThin")};
    REQUIRE(reason);
    CHECK(std::string{JoinedPath::name_of(*reason)} == "walls: half a layer is thinner than the lowest layer");
}

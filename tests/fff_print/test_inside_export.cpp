// The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md, STEP-02c) in the G-code, read back move
// by move.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/PrintOrder3D/Joins.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using namespace RouteTest::Parts;
using Catch::Approx;
using Joins = Slic3r::GCode::PrintOrder3D::Joins;

namespace {

// The export refuses the climb into these layers as long as this lives.
struct Refused
{
    explicit Refused(std::function<bool(const Layer &)> which)
    {
        Slic3r::GCode::PrintOrder3D::refuse_inside_climb_for_test = std::move(which);
    }
    ~Refused() { Slic3r::GCode::PrintOrder3D::refuse_inside_climb_for_test = {}; }
};

// The thin wall of three lines of the chain tests, with all that a layer change of a normal print does: retraction
// with wipe and lift at every one of them, the layer G-code and the Z jerk of the owner's printer.
Items thin(const Items &more = {})
{
    Items items{{"perimeter_generator", "arachne_3d"}, {"continuous_route", "half_height"},
        {"continuous_route_thin_wall_order", "crossing"}, {"external_perimeter_extrusion_width", "0.48"},
        {"enable_temperature_offsets", "0"}, {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"},
        {"retract_length", "0.8"}, {"retract_before_travel", "1.5"}, {"retract_layer_change", "1"}, {"wipe", "1"},
        {"retract_lift", "0.2"}, {"machine_max_jerk_z", "2"}, {"gcode_resolution", "0.008"},
        {"continuous_route_seam_without_infill", "layer_end"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// The same without the method.
Items off(Items items)
{
    items.emplace_back("continuous_route_seam_without_infill", "seam_settings");
    return items;
}

constexpr double Outer{15.}, Thick{1.45};
constexpr double Height{0.2};
constexpr std::size_t Layers{15}; // of ring(): layer 0 and 1 begin, 13 changes are joined

TriangleMesh ring() { return tube(Outer, Outer - Thick, 3.); }

// A G0 to G3 of the G-code, with what was in force.
struct Move
{
    int layer{-1}; // counted from the ";LAYER_CHANGE" lines
    double x0{}, y0{}, z0{}, x{}, y{}, z{};
    double e{}; // mm of filament this move adds
    double f{}, fan{};
    std::string type, text;

    double length() const { return std::hypot(x - x0, y - y0); }
    bool moves_xy() const { return length() > 1e-6; }
    bool extrudes() const { return e > 0. && moves_xy(); }
    bool retracts() const { return e < 0.; }
    // A move of the head without plastic.
    bool travels() const { return !(e > 0.) && (moves_xy() || std::abs(z - z0) > 1e-6); }
    Vec2d from() const { return {x0, y0}; }
    Vec2d to() const { return {x, y}; }
};

std::vector<Move> moves_of(const std::string &gcode)
{
    std::vector<Move> result;
    std::istringstream stream{gcode.substr(0, gcode.find("; prusaslicer_config = begin"))};
    Move state;
    double e_position{0.};
    bool relative{false};
    for (std::string line; std::getline(stream, line);) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            ++state.layer;
        if (line.rfind(";TYPE:", 0) == 0)
            state.type = line.substr(6);
        std::istringstream words{line.substr(0, line.find(';'))};
        std::string command;
        words >> command;
        const bool move{command == "G0" || command == "G1" || command == "G2" || command == "G3"};
        state.x0 = state.x, state.y0 = state.y, state.z0 = state.z, state.e = 0.;
        bool has_e{false};
        double e{0.}, s{0.};
        for (std::string word; words >> word;) {
            const double value{std::stod(word.substr(1))};
            if (word[0] == 'X' && move)
                state.x = value;
            else if (word[0] == 'Y' && move)
                state.y = value;
            else if (word[0] == 'Z' && move)
                state.z = value;
            else if (word[0] == 'F' && move)
                state.f = value;
            else if (word[0] == 'E')
                e = value, has_e = true;
            else if (word[0] == 'S')
                s = value;
        }
        if (command == "M82" || command == "M83")
            relative = command == "M83";
        else if (command == "G92" && has_e)
            e_position = e;
        else if (command == "M106" || command == "M107")
            state.fan = command == "M106" ? s : 0.;
        if (!move)
            continue;
        if (has_e) {
            state.e = relative ? e : e - e_position;
            e_position = relative ? e_position + e : e;
        }
        state.text = line;
        result.push_back(state);
    }
    return result;
}

struct Printed
{
    std::unique_ptr<Sliced> sliced;
    std::vector<Move> moves;
    std::string report; // the 'Join layers' warning
    std::vector<std::string> faults; // the warnings of the highest level

    const Print &print() const { return sliced->print; }
    double print_z(const std::size_t layer) const
    {
        return print().objects().front()->layers()[layer]->print_z;
    }
    // The extrusions of one layer, in order.
    std::vector<Move> of_layer(const std::size_t layer) const
    {
        std::vector<Move> result;
        for (const Move &move : moves)
            if (move.layer == int(layer) && move.extrudes())
                result.push_back(move);
        return result;
    }
    // Where in `moves` the first extrusion of a layer is.
    std::size_t first_of(const std::size_t layer) const
    {
        for (std::size_t i = 0; i < moves.size(); ++i)
            if (moves[i].layer == int(layer) && moves[i].extrudes())
                return i;
        FAIL("a layer without plastic: " << layer);
        return 0;
    }
};

std::unique_ptr<Printed> printed(const Items &items, const unsigned copies = 1)
{
    auto result{std::make_unique<Printed>()};
    result->sliced = processed(items, ring(), {}, copies);
    result->sliced->gcode = Test::gcode(result->sliced->print);
    result->moves = moves_of(result->sliced->gcode);
    for (const auto &warning : result->sliced->print.step_state_with_warnings(psGCodeExport).warnings) {
        if (warning.message.find("'Join layers'") == std::string::npos)
            continue;
        if (warning.level == PrintStateBase::WarningLevel::CRITICAL)
            result->faults.push_back(warning.message);
        else
            result->report = warning.message;
    }
    return result;
}

std::unique_ptr<Printed> without(const Items &items, const unsigned copies = 1)
{
    return printed(off(items), copies);
}

// The routes as the export of this print plans them, with 'Join layers'.
struct Chain
{
    const Print &print;
    Seams::Placer placer;
    Planner planner;
    Joins joins;

    explicit Chain(const Print &print) : print{print}
    {
        placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
        joins.init(print, {});
        planner.init(print, placer, print.config(), []() {}, [this](const PrintObject &object, const std::size_t i) {
            return joins.climb_stop(object, i);
        });
    }
    const Route &route(const std::size_t layer) const
    {
        const Route *found{route_of(print, planner, layer)};
        REQUIRE(found != nullptr);
        return *found;
    }
    // A point of the object where the G-code has it.
    Vec2d in_gcode(const Vec2d &point, const std::size_t copy = 0) const
    {
        const Vec2d offset{print.config().extruder_offset.get_at(0)};
        return point + unscaled(print.objects().front()->instances()[copy].shift) - offset;
    }
};

// The change into a layer is made in one climbing move: from the last plastic of the layer below to the seam, at
// `seam` if given, nothing but plastic, going on where that ended, up by half a layer and never down.
struct Climbed
{
    double length{0.};          // mm from the start to where the nozzle is half a layer up
    std::vector<double> speeds; // mm/s of the moves which rise
};

Climbed check_joined_change(const Printed &of, const std::size_t layer, const double below)
{
    INFO("layer " << layer);
    const std::size_t first{of.first_of(layer)};
    std::size_t last{first - 1};
    while (!of.moves[last].extrudes())
        --last;
    for (std::size_t i = last + 1; i < first; ++i) {
        INFO(of.moves[i].text);
        CHECK_FALSE(of.moves[i].retracts());
        CHECK_FALSE(of.moves[i].travels());
    }
    CHECK((of.moves[first].from() - of.moves[last].to()).norm() < 2e-3);
    CHECK(of.moves[first].z0 == Approx(below).margin(1e-3));

    Climbed result;
    std::size_t i{first};
    for (; i < of.moves.size() && of.moves[i].z < below + Height / 2. - 5e-4; ++i) {
        const Move &move{of.moves[i]};
        INFO(move.text);
        REQUIRE_FALSE(move.retracts());
        if (!move.moves_xy()) {
            CHECK_FALSE(move.travels());
            continue;
        }
        REQUIRE(move.extrudes());
        CHECK(move.z >= move.z0 - 1e-9);
        result.length += move.length();
        if (move.z > move.z0 + 1e-9)
            result.speeds.push_back(move.f / 60.);
    }
    REQUIRE(i < of.moves.size());
    CHECK(of.moves[i].z == Approx(below + Height / 2.).margin(1e-3));
    result.length += of.moves[i].length();
    result.speeds.push_back(of.moves[i].f / 60.);
    return result;
}

double plastic_of(const Printed &of)
{
    double sum{0.};
    for (const Move &move : of.moves)
        if (move.extrudes())
            sum += move.e;
    return sum;
}

// A move as far as two prints can be compared: where it starts, what is written and what is in force.
std::string key_of(const Move &move)
{
    std::ostringstream key;
    key << move.x0 << ' ' << move.y0 << ' ' << move.z0 << ' ' << move.f << ' ' << move.fan << ' ' << move.type << ' '
        << move.text;
    return key.str();
}

// The longest stretch which two lists of moves have in common: where it starts in each, and its count.
struct Common
{
    std::size_t a{0}, b{0}, count{0};
};

Common longest_common(const std::vector<Move> &a, const std::vector<Move> &b)
{
    std::vector<std::string> keys;
    for (const Move &move : b)
        keys.push_back(key_of(move));
    Common result;
    std::vector<std::size_t> run(b.size() + 1, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        const std::string key{key_of(a[i])};
        for (std::size_t j = b.size(); j > 0; --j) {
            run[j] = key == keys[j - 1] ? run[j - 1] + 1 : 0;
            if (run[j] > result.count)
                result = {i + 1 - run[j], j - run[j], run[j]};
        }
    }
    return result;
}

} // namespace

TEST_CASE("Inside export: a joined change is one climbing move", "[Routes][InsideExport]")
{
    const auto joined{printed(thin())};
    const auto today{without(thin())};
    const Chain chain{joined->print()};
    INFO(joined->report);
    CHECK(joined->report.find("13 of 14 layer changes") != std::string::npos);
    CHECK(joined->faults.empty());
    for (std::size_t layer = 2; layer < Layers; ++layer) {
        const Climbed climbed{check_joined_change(*joined, layer, joined->print_z(layer - 1))};
        // From B to the seam: 0.6 mm and the link.
        CHECK(climbed.length > 4.5);
        CHECK(climbed.length < 6.5);
        for (const double speed : climbed.speeds) {
            CHECK(speed == Approx(2. / chain.route(layer).steepest_climb).margin(0.02));
            CHECK(speed == Approx(33.).margin(1.));
        }
        // It starts where the path of the layer below was cut, and passes the seam of this one.
        const Vec2d start{chain.in_gcode(unscaled(chain.route(layer).path.front().path.front().point))};
        CHECK((joined->moves[joined->first_of(layer)].from() - start).norm() < 2e-3);
        CHECK((joined->moves[joined->first_of(layer)].from() -
            chain.in_gcode(chain.route(layer - 1).end_inside->b)).norm() < 2e-3);
    }
    // The faces run as in a print without the method.
    const auto face_speeds = [](const Printed &of) {
        std::set<double> speeds;
        for (const Move &move : of.moves)
            if (move.layer > 1 && move.extrudes() && move.type == "External perimeter")
                speeds.insert(move.f);
        return speeds;
    };
    CHECK(face_speeds(*joined) == face_speeds(*today));
    // Nothing of the plastic is lost or added.
    CHECK(plastic_of(*joined) == Approx(plastic_of(*today)).epsilon(0.001));
}

TEST_CASE("Inside export: relative and absolute E, arcs, offset, ramped lift, labels", "[Routes][InsideExport]")
{
    const char *relative{GENERATE("1", "0")};
    const char *arcs{GENERATE("emit_center", "disabled")};
    const char *offset{GENERATE("0x0", "2x1.5")};
    CAPTURE(relative, arcs, offset);
    Items items{thin({{"use_relative_e_distances", relative}, {"arc_fitting", arcs}, {"extruder_offset", offset},
        {"travel_ramping_lift", "1"}, {"travel_max_lift", "0.4"}, {"travel_slope", "3"},
        {"avoid_crossing_perimeters", "1"}, {"gcode_label_objects", "firmware"}})};
    if (relative == std::string{"0"})
        items.emplace_back("layer_gcode", "");
    const auto joined{printed(items)};
    INFO(joined->report);
    CHECK(joined->faults.empty());
    for (std::size_t layer = 2; layer < Layers; ++layer)
        check_joined_change(*joined, layer, joined->print_z(layer - 1));
    CHECK(plastic_of(*joined) == Approx(plastic_of(*without(items))).epsilon(0.001));
}

// The pressure equalizer splits and slows lines: it must neither lift nor break the climbing one.
TEST_CASE("Inside export: the pressure equalizer leaves the climb whole", "[Routes][InsideExport]")
{
    const auto joined{printed(thin({{"max_volumetric_extrusion_rate_slope_positive", "2"},
        {"max_volumetric_extrusion_rate_slope_negative", "2"}}))};
    INFO(joined->report);
    CHECK(joined->faults.empty());
    for (std::size_t layer = 2; layer < Layers; ++layer)
        check_joined_change(*joined, layer, joined->print_z(layer - 1));
}

TEST_CASE("Inside export: where every change is refused the G-code is that without the method", "[Routes][InsideExport]")
{
    const Items refusal = GENERATE(Items{{"continuous_route_max_seam_move", "0.01"}},
        Items{{"continuous_route_min_joint_flow", "150%"}}, Items{{"layer_gcode", "G92 E0\nM400"}});
    CAPTURE(refusal.front().first);
    const auto refused{printed(thin(refusal))};
    const auto today{without(thin(refusal))};
    INFO(refused->report);
    CHECK(refused->report.find("0 of 14 layer changes") != std::string::npos);
    CHECK(refused->faults.empty());
    CHECK(body_of(refused->sliced->gcode) == body_of(today->sliced->gcode));
}

// The chain's seams fed into the way of the print without the method: there each layer has its whole path at the same
// seam. Both prints have the same faces, M high, fan and speeds but for the heads and the ends on the middle line.
TEST_CASE("Inside export: outside the climb the print is that of the same seams", "[Routes][InsideExport]")
{
    // Fixed fan and no slowing for short layers: a joined layer takes less time.
    const Items items{thin({{"fan_always_on", "1"}, {"min_fan_speed", "35"}, {"max_fan_speed", "35"}})};
    std::unique_ptr<Printed> joined;
    std::vector<Vec2d> seams(Layers, Vec2d::Zero());
    {
            joined = printed(items);
        const Chain chain{joined->print()};
        for (std::size_t layer = 2; layer < Layers; ++layer) {
            REQUIRE(chain.route(layer).seam);
            seams[layer] = *chain.route(layer).seam;
        }
    }
    struct Hook
    {
        explicit Hook(const std::vector<Vec2d> &seams)
        {
            Planner::change_held_for_test = [&seams](const PrintObject &object, const std::size_t i, HeldSeams &held) {
                if (i < 2)
                    return;
                for (const ExtrusionEntity *line : dynamic_cast<const ExtrusionEntityCollection *>(
                         object.layers()[i]->regions().front()->perimeters().entities.front())->entities)
                    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                        loop != nullptr && loop->role().is_external_perimeter() && loop->is_counter_clockwise()) {
                        HeldSeam &of{held[loop]};
                        of.place = seams[i];
                        of.tries = {seams[i]};
                        of.only_joined = true;
                    }
            };
        }
        ~Hook() { Planner::change_held_for_test = {}; }
    };
    const Hook hook{seams};
    const auto held{without(items)};
    const Chain chain{held->print()};
    for (std::size_t layer = 2; layer < Layers; ++layer) {
        REQUIRE(chain.route(layer).seam);
        CHECK((*chain.route(layer).seam - seams[layer]).norm() <= HoldSame);
    }

    for (std::size_t layer = 1; layer < Layers; ++layer) {
        INFO("layer " << layer);
        const std::vector<Move> a{joined->of_layer(layer)}, b{held->of_layer(layer)};
        const Common common{longest_common(a, b)};
        // What is not in the common stretch: the head in front of it and the end behind it, both short and on M.
        const auto outside = [&common](const std::vector<Move> &moves, const std::size_t from) {
            double head{0.}, tail{0.};
            for (std::size_t i = 0; i < moves.size(); ++i) {
                if (i >= from && i < from + common.count)
                    continue;
                INFO(moves[i].text);
                CHECK(moves[i].type != "External perimeter");
                (i < from ? head : tail) += moves[i].length();
            }
            return std::pair{head, tail};
        };
        const auto [head_joined, tail_joined]{outside(a, common.a)};
        const auto [head_held, tail_held]{outside(b, common.b)};
        CHECK(head_joined < 7.);
        CHECK(head_held < 7.);
        CHECK(tail_held < 7.);
        // The end of a layer is left to the climb above, but on the topmost one.
        if (layer + 1 < Layers)
            CHECK(tail_joined == Approx(0.).margin(1e-9));
        else
            CHECK(tail_joined == Approx(tail_held).margin(1e-6));
        // The common stretch is the whole lap: three lines of the wall.
        CHECK(common.count > 100);
    }
}

TEST_CASE("Inside export: a climb which cannot be made leaves no line out and is told", "[Routes][InsideExport]")
{
    constexpr std::size_t At{6};
    const auto made{printed(thin())};
    CHECK(made->faults.empty());

    const Refused refused{[](const Layer &layer) { return layer.id() == At; }};
    const auto forced{printed(thin())};
    const Chain chain{forced->print()};
    INFO(forced->report);
    REQUIRE(forced->faults.size() == 1);
    CHECK(forced->faults.front().find("a fault of the program. 1 planned joins") != std::string::npos);
    CHECK(forced->report.find("12 of 14 layer changes") != std::string::npos);

    // Every line of the print with the climb is there, at the same place.
    for (std::size_t layer = 0; layer < Layers; ++layer) {
        INFO("layer " << layer);
        std::multiset<std::string> lines;
        const auto at = [](const Move &move) {
            std::ostringstream key;
            key << move.x0 << ' ' << move.y0 << ' ' << move.x << ' ' << move.y << ' ' << move.z;
            return key.str();
        };
        for (const Move &move : forced->of_layer(layer))
            lines.insert(at(move));
        std::size_t lost{0};
        for (const Move &move : made->of_layer(layer)) {
            const auto found{lines.find(at(move))};
            if (found == lines.end())
                ++lost;
            else
                lines.erase(found);
        }
        CHECK(lost == 0);
        // Only the layer below the refused climb has more: its end.
        CHECK(lines.empty() == (layer != At - 1));
    }
    // The end of the layer below goes on to P, on that layer and before the change is told.
    const std::vector<Move> below{forced->of_layer(At - 1)};
    CHECK((below.back().to() - chain.in_gcode(chain.route(At - 1).end_inside->p)).norm() < 2e-3);
    CHECK(below.back().z == Approx(forced->print_z(At - 1)).margin(1e-3));
    // Then today's change: pulled back, up, over to the start of the next path, and down there.
    const std::size_t first{forced->first_of(At)};
    bool retracted{false};
    for (std::size_t i = first - 1; !forced->moves[i].extrudes(); --i)
        retracted = retracted || forced->moves[i].retracts();
    CHECK(retracted);
    CHECK((forced->moves[first].from() -
        chain.in_gcode(unscaled(chain.route(At).path.front().path.front().point))).norm() < 2e-3);
    CHECK(forced->moves[first].z0 == Approx(forced->print_z(At - 1)).margin(1e-3));
    // The other changes are joined as before.
    for (std::size_t layer = 2; layer < Layers; ++layer)
        if (layer != At)
            check_joined_change(*forced, layer, forced->print_z(layer - 1));
}

TEST_CASE("Inside export: objects printed one after the other have their own chains", "[Routes][InsideExport]")
{
    const auto of{printed(thin({{"complete_objects", "1"}}), 2)};
    INFO(of->report);
    CHECK(of->faults.empty());
    REQUIRE(of->print().objects().front()->instances().size() == 2);
    REQUIRE(of->moves.back().layer == int(2 * Layers) - 1);
    const Chain chain{of->print()};
    // Which of the two copies is first.
    const Vec2d start{of->moves[of->first_of(0)].from()};
    const std::size_t one{(start - chain.in_gcode(Vec2d::Zero(), 0)).norm() <
        (start - chain.in_gcode(Vec2d::Zero(), 1)).norm() ? std::size_t{0} : std::size_t{1}};
    for (std::size_t layer = 1; layer < 2 * Layers; ++layer) {
        INFO("layer " << layer);
        const std::size_t own{layer % Layers}, copy{layer < Layers ? one : 1 - one};
        if (own >= 2) {
            check_joined_change(*of, layer, of->print_z(own - 1));
            CHECK((of->moves[of->first_of(layer)].from() -
                chain.in_gcode(chain.route(own - 1).end_inside->b, copy)).norm() < 2e-3);
        } else {
            const std::size_t first{of->first_of(layer)};
            bool retracted{false};
            for (std::size_t i = first - 1; !of->moves[i].extrudes(); --i)
                retracted = retracted || of->moves[i].retracts();
            CHECK(retracted);
        }
    }
}

TEST_CASE("Inside export: two copies printed layer by layer are not joined", "[Routes][InsideExport]")
{
    const auto of{printed(thin(), 2)};
    const auto today{without(thin(), 2)};
    INFO(of->report);
    CHECK(of->faults.empty());
    CHECK(of->report.find("0 of 14 layer changes") != std::string::npos);
    CHECK(body_of(of->sliced->gcode) == body_of(today->sliced->gcode));
}

// The numbers of the climb are Expert settings (STEP-02d). Their defaults are the values it was built with; here the
// ends of the two which shape it are tried, the third in test_joined_layers.cpp.
TEST_CASE("Inside export: the numbers of the climb are settings", "[Routes][InsideExport]")
{
    const auto unset{printed(thin())};
    const auto set{printed(thin({{"continuous_route_inside_aside", "0.06"},
        {"continuous_route_inside_aside_length", "1"}, {"continuous_route_inside_wall_move", "0.05"}}))};
    CHECK(body_of(unset->sliced->gcode) == body_of(set->sliced->gcode));

    // How near the climbing bead comes to the middle of the ring: of each joined layer the moves from its start to
    // where it has climbed its half layer.
    const auto nearest = [](const Printed &of) {
        const Chain chain{of.print()};
        const Vec2d middle{chain.in_gcode(Vec2d::Zero())};
        double result{std::numeric_limits<double>::max()};
        for (std::size_t layer = 2; layer < Layers; ++layer) {
            const double top{of.print_z(layer - 1) + Height / 2.};
            for (std::size_t i = of.first_of(layer); i < of.moves.size() && of.moves[i].z0 < top - 1e-3; ++i)
                if (of.moves[i].extrudes())
                    result = std::min(result, (of.moves[i].to() - middle).norm());
        }
        return result;
    };
    const std::vector<std::pair<std::string, std::string>> ends{{"continuous_route_inside_aside", "0"},
        {"continuous_route_inside_aside", "0.2"}, {"continuous_route_inside_aside_length", "0.1"},
        {"continuous_route_inside_aside_length", "3"}};
    std::map<std::string, double> radius;
    for (const auto &[key, value] : ends) {
        INFO(key << " = " << value);
        const auto of{printed(thin({{key, value}}))};
        INFO(of->report);
        CHECK(of->faults.empty());
        CHECK(of->report.find("13 of 14 layer changes") != std::string::npos);
        CHECK(body_of(of->sliced->gcode) != body_of(unset->sliced->gcode));
        for (std::size_t layer = 2; layer < Layers; ++layer)
            check_joined_change(*of, layer, of->print_z(layer - 1));
        CHECK(plastic_of(*of) == Approx(plastic_of(*unset)).epsilon(0.001));
        if (key == "continuous_route_inside_aside")
            radius[value] = nearest(*of);
    }
    // Towards the hole by what is set.
    CHECK(radius.at("0") - radius.at("0.2") == Approx(0.2).margin(0.02));
}

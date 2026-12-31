// Continuous routes: warnings.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <initializer_list>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/GCode/RouteWarnings.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;

namespace {

bool has(const std::string &message, const std::string &part) { return message.find(part) != std::string::npos; }

std::size_t lines_of(const std::string &message) { return std::count(message.begin(), message.end(), '\n') + 1; }

// The text for a report with one reason, on 3 layers from 0.4 mm on.
std::string text_of(const Reason reason, const WarningSettings &settings = {})
{
    Report report;
    report.normal[reason] = {3, 0.4};
    report.routed_layers = 9;
    return warning_text("part", report, settings);
}

// The same for a thin wall without room.
std::string thin_no_room(const WarningSettings &settings)
{
    Report report;
    report.normal[Reason::NoRoom] = {3, 0.4};
    report.routed_layers = 9;
    report.no_room_thin = true;
    return warning_text("part", report, settings);
}

const std::string some_walls{"Continuous route: some walls are printed normally."};
const std::string all_walls{"Continuous route: all walls are printed normally."};

WarningSettings settings_of(const ContinuousRoute route) { return {route, isohAlternate, false}; }

} // namespace

TEST_CASE("Routes warnings: a report with nothing to say gives no warning", "[Routes][Warnings]")
{
    Report report;
    CHECK(warning_text("part", report, {}).empty());
    report.routed_layers = 9;
    CHECK(warning_text("part", report, {}).empty());
}

TEST_CASE("Routes warnings: each reason has its line with layers, first height and what to change",
          "[Routes][Warnings]")
{
    const std::vector<std::pair<Reason, std::vector<std::string>>> expected{
        {Reason::NoOffset, {"is 0", "Set 'Internal seam offset' above 0."}},
        {Reason::BadValue, {"outside its limits", "Curve steepness: 6 to 20."}},
        {Reason::TwoExternalsOnly, {"two external perimeters", "internal perimeter between them"}},
        {Reason::NotNested, {"all the way round"}},
        {Reason::Overhang, {"bridge", "outside the layer below"}},
        {Reason::NoRoom, {"no room", "'Continuous route: link length'"}},
        {Reason::Corner, {"corner", "'Continuous route: link length'"}},
        {Reason::Combined, {"combined over layers", "'Combine first internal perimeter every'",
                            "'Combine 2nd and deeper perimeters every'",
                            "'Automatic internal perimeters combination'"}},
        {Reason::SubLayers, {"sub-layers", "Set 'External perimeter sub-layers' to 1."}},
        {Reason::FuzzySkin, {"Fuzzy skin"}},
        {Reason::InfillFirst, {"Infill", "'Infill before perimeters'"}},
        {Reason::HalfTooThin, {"minimum layer height", "thicker layer"}},
        {Reason::TwoPassBridge, {"two-pass bridge", "Turn off 'Two-pass bridges'"}},
        {Reason::OuterOnly, {"Only the outer perimeters are in the route"}},
    };
    // A new reason needs a line here and a text in RouteWarnings.
    REQUIRE(expected.size() == std::size_t(Reason::OuterOnly) + 1);
    for (const auto &[reason, parts] : expected) {
        const std::string text{text_of(reason)};
        INFO("reason " << int(reason) << ": " << text);
        CHECK(has(text, "Object name: part"));
        CHECK(has(text, some_walls));
        CHECK(has(text, " on 3 layer(s), first at height 0.4 mm."));
        CHECK(has(text, "A route is printed on 9 layer(s)."));
        CHECK(lines_of(text) == 4);
        for (const std::string &part : parts)
            CHECK(has(text, part));
    }
}

TEST_CASE("Routes warnings: how much is routed, and no 'some walls' without a route", "[Routes][Warnings]")
{
    Report report;
    report.normal[Reason::Corner] = {5, 1.2};
    std::string text{warning_text("part", report, {})};
    INFO(text);
    CHECK(has(text, all_walls));
    CHECK_FALSE(has(text, some_walls));
    CHECK_FALSE(has(text, "A route is printed"));
    CHECK(lines_of(text) == 3);

    report.routed_layers = 9;
    text = warning_text("part", report, {});
    INFO(text);
    CHECK(has(text, some_walls));
    CHECK_FALSE(has(text, all_walls));
    CHECK(has(text, "A route is printed on 9 layer(s)."));
    CHECK(lines_of(text) == 4);
}

TEST_CASE("Routes warnings: an overhanging wall of which the outer line comes first", "[Routes][Warnings]")
{
    Report report;
    report.routed_layers = 9;
    report.overhang_layers = 4;
    report.overhang_z = 0.6;
    const std::string text{warning_text("part", report, settings_of(ContinuousRoute::OneCrossing))};
    INFO(text);
    CHECK(has(text, "Continuous route: please note."));
    CHECK(has(text, "On 4 layer(s), first at height 0.6 mm, the wall hangs over"));
    CHECK(has(text, "The route is kept."));
    CHECK(lines_of(text) == 4);
}

TEST_CASE("Routes warnings: the overhang line of a Half height names the largest overhang", "[Routes][Warnings]")
{
    for (const ContinuousRoute route : {ContinuousRoute::HalfHeight, ContinuousRoute::HalfHeightHalfLoops}) {
        const std::string text{text_of(Reason::Overhang, settings_of(route))};
        INFO(text);
        CHECK(has(text, "bridge"));
        CHECK(has(text, "hangs out further than 'Continuous route: largest overhang' allows"));
        CHECK(has(text, "an inner one does not rest on the layer below"));
        CHECK(has(text, " on 3 layer(s), first at height 0.4 mm."));
    }
    // The other two keep the rule of before.
    for (const ContinuousRoute route : {ContinuousRoute::HalfLoops, ContinuousRoute::OneCrossing}) {
        const std::string text{text_of(Reason::Overhang, settings_of(route))};
        INFO(text);
        CHECK(has(text, "outside the layer below for more than 1 mm"));
        CHECK_FALSE(has(text, "largest overhang"));
    }
}

TEST_CASE("Routes warnings: several reasons give one line each", "[Routes][Warnings]")
{
    Report report;
    report.normal[Reason::Overhang] = {3, 0.4};
    report.normal[Reason::Corner] = {5, 1.2};
    const std::string text{warning_text("part", report, {})};
    INFO(text);
    CHECK(lines_of(text) == 4);
    CHECK(has(text, all_walls));
    CHECK(has(text, "on 3 layer(s), first at height 0.4 mm."));
    CHECK(has(text, "on 5 layer(s), first at height 1.2 mm."));
}

TEST_CASE("Routes warnings: routes kept, slowed and under the pressure equalizer", "[Routes][Warnings]")
{
    Report report;
    report.routed_layers = 9;

    report.lined_up_layers = 2;
    std::string text{warning_text("part", report, {})};
    INFO(text);
    CHECK(lines_of(text) == 4);
    CHECK(has(text, "A route is printed on 9 layer(s)."));
    CHECK(has(text, "line up"));
    CHECK(has(text, "kept"));
    CHECK(has(text, "on 2 layer(s)."));
    CHECK(has(text, "'Internal seam offset'"));
    // No wall is printed normally: the warning does not say so.
    CHECK_FALSE(has(text, "printed normally"));

    report.lined_up_layers = 0;
    report.slowed_layers = 4;
    text = warning_text("part", report, {});
    INFO(text);
    CHECK(lines_of(text) == 4);
    CHECK(has(text, "route is slowed at its links or on its ramp on 4 layer(s)."));
    CHECK_FALSE(has(text, "flow change"));

    report.slowed_layers = 0;
    CHECK(warning_text("part", report, {}).empty());
    WarningSettings equalizer;
    equalizer.pressure_equalizer = true;
    text = warning_text("part", report, equalizer);
    INFO(text);
    CHECK(lines_of(text) == 4);
    CHECK(has(text, "the speed is no longer steady inside the route"));
    CHECK(has(text, "on 9 layer(s)."));
    // Without a route there is no speed to keep steady.
    report.routed_layers = 0;
    CHECK(warning_text("part", report, equalizer).empty());
}

TEST_CASE("Routes warnings: all lines together", "[Routes][Warnings]")
{
    Report report;
    report.normal[Reason::Corner] = {5, 1.2};
    report.routed_layers = 9;
    report.lined_up_layers = 2;
    report.slowed_layers = 4;
    WarningSettings settings;
    settings.pressure_equalizer = true;
    const std::string text{warning_text("part", report, settings)};
    INFO(text);
    CHECK(lines_of(text) == 7);
    CHECK(has(text, some_walls));

    // The line about the nozzle is the only protection: it comes first, under the header.
    report.too_close_layers = 3;
    report.too_close_z = 0.4;
    report.too_close.materials = materials_of(Material::Support);
    const std::string close{warning_text("part", report, settings)};
    INFO(close);
    CHECK(lines_of(close) == 8);
    CHECK(has(close, some_walls + "\nThe route is kept although finished material is too close for the lowered nozzle"));
}

// STEP-46: in Half height + half loops the lines of a wall whose link fits nowhere are printed as separate ones,
// those of a wall without room as usual.
TEST_CASE("Routes warnings: with half loops in Half height a corner does not mean printed normally",
          "[Routes][Warnings]")
{
    const WarningSettings settings{settings_of(ContinuousRoute::HalfHeightHalfLoops)};
    const std::string corner{text_of(Reason::Corner, settings)};
    INFO(corner);
    CHECK_FALSE(has(corner, "printed normally"));
    CHECK(has(corner, "has no unbroken path"));
    CHECK(has(text_of(Reason::NoRoom, settings), some_walls));
}

// The way is rounded up: with what it says as the limit, the step may be moved.
TEST_CASE("Routes warnings: what is past the limits of a move is told with the way it needs", "[Routes][Warnings]")
{
    const std::string seam{"On 3 layer(s), first at height 0.4 mm, the seam would have to move by up to 10.3 mm, more "
                           "than 'Continuous route: seam move limit' allows. These walls have no unbroken path."};
    const std::string hidden{"On 2 layer(s), first at height 1.2 mm, a change between inner perimeters would have to "
                             "move by up to 32.0 mm, more than 'Continuous route: hidden step limit' allows. "};
    for (const auto &[route, own] : {std::pair{ContinuousRoute::HalfHeight, true},
             std::pair{ContinuousRoute::HalfHeightHalfLoops, true}, std::pair{ContinuousRoute::HalfLoops, false},
             std::pair{ContinuousRoute::OneCrossing, false}}) {
        INFO(int(route));
        const WarningSettings settings{settings_of(route)};
        Report report;
        report.routed_layers = 9;
        report.other_side_layers = 1;
        const std::string before{warning_text("part", report, settings)};
        CHECK_FALSE(has(before, "limit"));

        report.beyond_seam = {3, 0.4, 10.21};
        const std::string of_seam{warning_text("part", report, settings)};
        INFO(of_seam);
        CHECK(has(of_seam, "\n" + seam));
        CHECK_FALSE(has(of_seam, "hidden step limit"));
        // The lines which were there stay as they were.
        CHECK(lines_of(of_seam) == lines_of(before) + 1);
        CHECK(has(of_seam, before));

        report.beyond_seam = {};
        report.beyond_hidden = {2, 1.2, 32.};
        const std::string of_hidden{warning_text("part", report, settings)};
        INFO(of_hidden);
        CHECK(has(of_hidden, "\n" + hidden +
            (own ? "These lines are printed on their own." : "These walls are printed as usual.")));
        CHECK_FALSE(has(of_hidden, "seam move limit"));
        CHECK(lines_of(of_hidden) == lines_of(before) + 1);

        // At a painted seam it is the step off the outer line, and the wall has no path.
        report.beyond_hidden = {};
        report.beyond_at_paint = {2, 1.2, 3.01};
        const std::string of_paint{warning_text("part", report, settings)};
        INFO(of_paint);
        CHECK(has(of_paint, "\nOn 2 layer(s), first at height 1.2 mm, the change off the outer perimeter behind the "
            "painted seam would have to move by up to 3.1 mm, more than 'Continuous route: hidden step limit' allows. "
            "These walls have no unbroken path."));
        CHECK_FALSE(has(of_paint, "inner perimeters would"));
        CHECK(lines_of(of_paint) == lines_of(before) + 1);
    }
}

TEST_CASE("Routes warnings: a path given up beside another one is told", "[Routes][Warnings]")
{
    Report report;
    report.routed_layers = 9;
    report.touching_layers = 3;
    report.touching_z = 0.4;
    const std::string text{warning_text("part", report, settings_of(ContinuousRoute::HalfHeight))};
    INFO(text);
    CHECK(has(text, "Two walls come so close on 3 layer(s), first at height 0.4 mm"));
    CHECK(has(text, "One of the two has no path there"));
    CHECK(has(text, "in two halves"));
    CHECK_FALSE(has(text, "printed normally"));
    CHECK(lines_of(text) == 4);
}

// STEP-38: the facts for the user to judge, and no advice on what was not printed normally.
TEST_CASE("Routes warnings: what is too close is told with its smallest gap", "[Routes][Warnings]")
{
    Report report;
    report.routed_layers = 9;
    report.too_close_layers = 3;
    report.too_close_z = 0.4;
    report.too_close.materials = materials_of(Material::Support) | materials_of(Material::GapFill);
    const auto text_with = [&report](const double gap) {
        report.too_close.gap = gap;
        return warning_text("part", report, settings_of(ContinuousRoute::HalfHeight));
    };
    const std::string near{text_with(0.052)};
    INFO(near);
    CHECK(has(near, "too close for the lowered nozzle on 3 layer(s), first at height 0.4 mm: gap fill, support. "
                    "The smallest gap between the nozzle flat and it is 0.05 mm. The nozzle may brush it by at most "
                    "half a layer. The gap is reckoned from 'Nozzle flat diameter'."));
    CHECK_FALSE(has(near, "printed normally"));
    CHECK(has(text_with(-0.2), "The nozzle flat overlaps it by 0.20 mm at the closest place."));
    // Higher than half a layer, as a finished object is: the height is told instead.
    report.too_close_above_half = true;
    report.too_close.above = 1.7;
    const std::string high{text_with(0.052)};
    INFO(high);
    CHECK(has(high, "is 0.05 mm. It stands up to 1.70 mm higher than the nozzle. The gap is reckoned from 'Nozzle "
                    "flat diameter'."));
    CHECK_FALSE(has(high, "half a layer"));
    report.too_close_above_half = false;
    // What cannot be checked has no gap.
    report.too_close.materials = materials_of(Material::Unknown);
    const std::string unknown{text_with(std::numeric_limits<double>::infinity())};
    INFO(unknown);
    CHECK(has(unknown, "something that cannot be checked"));
    CHECK_FALSE(has(unknown, "inf"));
    CHECK_FALSE(has(unknown, "overlaps"));
    CHECK_FALSE(has(unknown, "smallest gap"));
}

TEST_CASE("Routes warnings: no room names the holes setting when it is Same as outer", "[Routes][Warnings]")
{
    CHECK_FALSE(has(thin_no_room({}), "use Alternate or Opposite"));
    const std::string text{thin_no_room({ContinuousRoute::HalfLoops, isohSame, false})};
    INFO(text);
    CHECK(has(text, "use Alternate or Opposite for 'Internal seam offset: holes'"));
    // Where no thin wall was without room, nothing is said of one.
    CHECK_FALSE(has(text_of(Reason::NoRoom, {ContinuousRoute::HalfLoops, isohSame, false}), "thin wall"));
}

TEST_CASE("Routes warnings: no room with One crossing names the holes setting for thin walls", "[Routes][Warnings]")
{
    CHECK_FALSE(has(thin_no_room({}), "One crossing"));
    const std::string text{thin_no_room(settings_of(ContinuousRoute::OneCrossing))};
    INFO(text);
    CHECK(has(text, "'Same as outer' for 'Internal seam offset: holes'"));
    CHECK(lines_of(text) == 4);
}

TEST_CASE("Routes warnings: no room with half loops in Half height names the holes setting for thin walls",
          "[Routes][Warnings]")
{
    const std::string text{thin_no_room(settings_of(ContinuousRoute::HalfHeightHalfLoops))};
    INFO(text);
    CHECK(has(text, "'Same as outer' for 'Internal seam offset: holes'"));
}

TEST_CASE("Routes warnings: spiral vase prints all walls normally", "[Routes][Warnings]")
{
    WarningSettings settings;
    settings.spiral_vase = true;
    const std::string text{warning_text("part", {}, settings)};
    INFO(text);
    CHECK(has(text, "Object name: part"));
    CHECK(has(text, "Spiral vase"));
    CHECK(has(text, "All walls are printed normally."));
    CHECK(lines_of(text) == 2);
}

TEST_CASE("Routes warnings: every route of the menu is built", "[Routes][Warnings]")
{
    for (const ContinuousRoute route :
         {ContinuousRoute::HalfLoops, ContinuousRoute::OneCrossing, ContinuousRoute::HalfHeight,
          ContinuousRoute::HalfHeightHalfLoops}) {
        CHECK(warning_text("part", {}, settings_of(route)).empty());
    }
    CHECK(warning_text("part", {}, settings_of(ContinuousRoute::Off)).empty());
    for (const std::string key : {"continuous_route", "continuous_route_ramp_length", "nozzle_flat_diameter"}) {
        const ConfigOptionDef *def{print_config_def.get(key)};
        REQUIRE(def != nullptr);
        INFO(key << ": " << def->tooltip);
        CHECK_FALSE(has(def->tooltip, "not built"));
        for (const std::string &label : def->enum_def ? def->enum_def->labels() : std::vector<std::string>{})
            CHECK_FALSE(has(label, "not built"));
    }
}

// Whole walls have their joints beside the outer seam, wherever the offset is: no text may send the user
// to the offset to move them. The other order needs one above 0, or it routes nothing, so the advice to
// take it says so.
TEST_CASE("Routes warnings: Half height says that its joints line up at the outer seam", "[Routes][Warnings]")
{
    const auto names_offset = [](const std::string &text) {
        return has(text, "'Internal seam offset'") || has(text, "at the offset") || has(text, "offset may");
    };
    Report report;
    report.routed_layers = 9;
    report.lined_up_layers = 9;
    const std::string lined{warning_text("part", report, settings_of(ContinuousRoute::HalfHeight))};
    INFO(lined);
    CHECK(has(lined, "This is expected: Half height changes perimeter at the outer seam, on thin walls too."));
    const std::string no_offset{"Half height needs no 'Internal seam offset'. Set it above 0 only if you switch to "
                                "'Half height + half loops'."};
    CHECK(has(lined, "'Half height + half loops' separates the joints from 3 perimeters on. " + no_offset));
    CHECK_FALSE(has(lined, "It needs"));
    // A thin wall in the crossing order changes lines behind the seam as well, and the text says so.
    const std::string behind{"A thin wall in the crossing order also changes perimeter behind the outer seam."};
    CHECK_FALSE(has(lined, behind));
    Report crossed{report};
    crossed.crossing_layers = 9;
    CHECK(has(warning_text("part", crossed, settings_of(ContinuousRoute::HalfHeight)), no_offset + " " + behind));

    // Half height keeps the route under Strict.
    Report unmet;
    unmet.routed_layers = 9;
    unmet.strict_unmet_layers = 9;
    const std::string strict{warning_text("part", unmet, settings_of(ContinuousRoute::HalfHeight))};
    INFO(strict);
    CHECK(has(strict, "Continuous route: please note."));
    CHECK(has(strict, "The route is kept although 'Strict' joint protection is not met on 9 layer(s)."));
    CHECK(has(strict, "Half height changes perimeter at the outer seam and cannot meet Strict"));
    CHECK(has(strict, "'Half height + half loops' meets it from 3 perimeters on. " + no_offset));
    CHECK_FALSE(has(strict, "It needs"));
    CHECK_FALSE(has(strict, "printed normally"));

    const std::string no_room{text_of(Reason::NoRoom, settings_of(ContinuousRoute::HalfHeight))};
    INFO(no_room);
    CHECK(has(no_room, "'Continuous route: link length'"));
    // Half height places no join by the holes setting (STEP-37): there is nothing to say about it.
    CHECK_FALSE(has(no_room, "thin wall"));
    CHECK_FALSE(has(no_room, "Internal seam offset: holes"));
    CHECK_FALSE(names_offset(no_room));

    // It says where the hole of a thin wall is joined when the holes setting asks for another place.
    Report joined;
    joined.routed_layers = 9;
    joined.hole_join_layers = 7;
    const std::string hole{warning_text("part", joined, settings_of(ContinuousRoute::HalfHeight))};
    INFO(hole);
    CHECK(has(hole, "Continuous route: please note."));
    CHECK(has(hole, "On 7 layer(s) the hole's join is at the outer seam, beside the other joins, not where "
                    "'Internal seam offset: holes', the Rotating seam's 'Seam on holes' or a seam painted on the "
                    "hole asks for it."));
    CHECK_FALSE(has(hole, "printed normally"));
    CHECK(lines_of(hole) == 4);

    // With half loops the joints are apart from 3 perimeters on, by the offset.
    const std::string half_loops{warning_text("part", report, settings_of(ContinuousRoute::HalfHeightHalfLoops))};
    INFO(half_loops);
    CHECK(has(half_loops, "Another 'Internal seam offset' may separate them"));
}

// The warnings of the G-code export.

namespace {

// All speeds 40 mm/s, at an acceleration at which no bend of a route lowers them.
const Items steady{
    {"external_perimeter_speed", "40"},
    {"first_internal_perimeter_speed", "40"},
    {"second_internal_perimeter_speed", "40"},
    {"perimeter_speed", "40"},
    {"external_perimeter_acceleration", "1500"},
};

const Items fast{
    {"external_perimeter_speed", "100"},
    {"first_internal_perimeter_speed", "100"},
    {"second_internal_perimeter_speed", "100"},
    {"perimeter_speed", "100"},
    {"external_perimeter_acceleration", "1500"},
};

Items with(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

// Cylinders of 2 mm height and 10 mm radius named "first", "second", each with its own settings.
std::unique_ptr<Sliced> cylinders(const Items &items, const std::vector<Items> &objects = {Items{}})
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    std::vector<TriangleMesh> meshes;
    for (std::size_t i = 0; i < objects.size(); ++i)
        meshes.push_back(make_cylinder(10., 2.));
    Test::init_print(std::move(meshes), sliced->print, sliced->model, sliced->config);
    for (std::size_t i = 0; i < objects.size(); ++i) {
        sliced->model.objects[i]->name = i == 0 ? "first" : "second";
        for (const auto &[key, value] : objects[i])
            sliced->model.objects[i]->config.set_deserialize_strict(key, value);
    }
    sliced->print.apply(sliced->model, sliced->config);
    return sliced;
}

// Exports and returns the warnings about continuous routes.
std::vector<std::string> export_warnings(Print &print)
{
    Test::gcode(print);
    std::vector<std::string> result;
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && (has(warning.message, "Continuous route:") || has(warning.message, "continuous route"))) {
            CHECK(warning.level == PrintStateBase::WarningLevel::NON_CRITICAL);
            result.push_back(warning.message);
        }
    return result;
}

std::size_t layers_above_first(const Print &print) { return print.objects().front()->layers().size() - 1; }

std::string on_layers(const Print &print)
{
    return "on " + std::to_string(layers_above_first(print)) + " layer(s), first at height 0.4 mm.";
}

} // namespace

TEST_CASE("Routes warnings: none for a plain cylinder or with the menu Off", "[Routes][Warnings][Gcode]")
{
    CHECK(export_warnings(cylinders(steady)->print).empty());
    CHECK(export_warnings(cylinders(with(fast, {{"continuous_route", "off"}}))->print).empty());
    CHECK(export_warnings(cylinders(with(steady,
        {{"continuous_route", "off"}, {"internal_seam_offset", "0"}}))->print).empty());
}

TEST_CASE("Routes warnings: offset 0 and combining name their option", "[Routes][Warnings][Gcode]")
{
    const std::vector<std::pair<Items, std::string>> cases{
        {{{"internal_seam_offset", "0"}}, "Set 'Internal seam offset' above 0."},
        {{{"first_internal_perimeter_every_layers", "2"}, {"second_internal_perimeter_every_layers", "2"}},
         "'Combine first internal perimeter every'"},
    };
    for (const auto &[items, part] : cases) {
        const auto sliced{cylinders(with(steady, items))};
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(has(warnings.front(), "Object name: first"));
        CHECK(has(warnings.front(), all_walls));
        CHECK(has(warnings.front(), part));
        CHECK(has(warnings.front(), on_layers(sliced->print)));
        CHECK(lines_of(warnings.front()) == 3);
    }
}

TEST_CASE("Routes warnings: of two objects only the bad one is named", "[Routes][Warnings][Gcode]")
{
    const auto sliced{cylinders(steady, {Items{}, Items{{"internal_seam_offset", "0"}}})};
    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "Object name: second"));
    CHECK_FALSE(has(warnings.front(), "first\n"));
}

TEST_CASE("Routes warnings: the speed line comes after the last layer", "[Routes][Warnings][Gcode]")
{
    for (const bool sequential : {false, true}) {
        INFO("sequential " << sequential);
        const auto sliced{cylinders(with(fast, {{"complete_objects", sequential ? "1" : "0"}}))};
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(has(warnings.front(), "slowed at its links or on its ramp on " +
            std::to_string(layers_above_first(sliced->print)) + " layer(s)."));
        CHECK(has(warnings.front(), "A route is printed on " +
            std::to_string(layers_above_first(sliced->print)) + " layer(s)."));
        CHECK(lines_of(warnings.front()) == 4);
    }
}

TEST_CASE("Routes warnings: the pressure equalizer", "[Routes][Warnings][Gcode]")
{
    for (const std::string key : {"max_volumetric_extrusion_rate_slope_positive",
                                  "max_volumetric_extrusion_rate_slope_negative"}) {
        INFO(key);
        const auto sliced{cylinders(with(steady, {{key, "1.8"}, {"use_relative_e_distances", "1"},
            {"layer_gcode", "G92 E0"}}))};
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(has(warnings.front(), "the speed is no longer steady inside the route"));
        CHECK(has(warnings.front(), "on " + std::to_string(layers_above_first(sliced->print)) + " layer(s)."));
        CHECK(lines_of(warnings.front()) == 4);
    }
}

TEST_CASE("Routes warnings: spiral vase is reported once per object", "[Routes][Warnings][Gcode]")
{
    const auto sliced{cylinders(with(steady,
        {{"spiral_vase", "1"}, {"perimeters", "1"}, {"use_relative_e_distances", "0"}}))};
    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "Spiral vase"));
}

TEST_CASE("Routes warnings: fuzzy skin is named, not what follows from it", "[Routes][Warnings][Gcode]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        INFO(generator);
        const auto sliced{cylinders(with(steady, {{"fuzzy_skin", "external"}, {"perimeter_generator", generator}}))};
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(has(warnings.front(), "Fuzzy skin"));
        CHECK_FALSE(has(warnings.front(), "all the way round"));
    }
}

namespace {

// A ring of 1 mm height between two circles around (0, 0).
TriangleMesh small_ring(const double outer_radius, const double inner_radius)
{
    const auto circle = [](const double radius, const bool clockwise) {
        Polygon result;
        for (int i = 0; i < 90; ++i) {
            const double angle{(clockwise ? -2. : 2.) * PI * i / 90};
            result.points.emplace_back(Point::new_scale(radius * std::cos(angle), radius * std::sin(angle)));
        }
        return result;
    };
    ExPolygon shape;
    shape.contour = circle(outer_radius, false);
    shape.holes = {circle(inner_radius, true)};
    indexed_triangle_set its;
    const auto add_triangles = [&its](const std::vector<Vec3d> &vertices) {
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    };
    add_triangles(triangulate_expolygon_3d(shape, 1., NORMALS_UP));
    add_triangles(triangulate_expolygon_3d(shape, 0., NORMALS_DOWN));
    its_merge(its, wall_strip(shape.contour, 0., 1.));
    its_merge(its, wall_strip(shape.holes.front(), 0., 1.));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

} // namespace

// STEP-38: what the lines about Strict and about the hole's join say.
TEST_CASE("Routes warnings: Strict that is not met says what meets it, in each mode", "[Routes][Warnings]")
{
    Report unmet;
    unmet.routed_layers = 9;
    unmet.strict_unmet_layers = 9;
    for (const ContinuousRoute route :
         {ContinuousRoute::HalfLoops, ContinuousRoute::OneCrossing, ContinuousRoute::HalfHeightHalfLoops}) {
        const std::string text{warning_text("part", unmet, settings_of(route))};
        INFO(text);
        CHECK(has(text, "The route is kept although 'Strict' joint protection is not met on 9 layer(s)."));
        CHECK_FALSE(has(text, "cannot meet Strict"));
        CHECK(has(text, "from 3 perimeters on"));
        CHECK(has(text, "odd number of perimeters") == (route == ContinuousRoute::HalfLoops));
    }
    Report joined;
    joined.routed_layers = 9;
    joined.hole_join_layers = 7;
    const std::string hole{warning_text("part", joined, settings_of(ContinuousRoute::HalfHeight))};
    INFO(hole);
    CHECK(has(hole, "'Seam on holes'"));
}

// STEP-38: no room says how long the wall has to be, names the ramp of Half height where a shorter one helps,
// and speaks of thin walls only where a thin wall was refused.
TEST_CASE("Routes warnings: no room says what length is needed", "[Routes][Warnings][Gcode]")
{
    // A cylinder whose outer perimeter is this long, mm.
    const auto of_length = [](const double length, const Items &items) {
        return slice_mesh(config_with(items), make_cylinder(length / (2. * PI) + 0.225, 1.));
    };
    const auto warning_of = [](const Sliced &sliced) {
        const Planned planned{sliced.print};
        std::string result;
        for (const std::string &warning : route_warnings(sliced.print, planned.planner))
            result += warning + "\n";
        return result;
    };
    for (const std::string route : {"half_height", "half_height_half_loops"}) {
        INFO(route);
        const Items items{{"continuous_route", route}, {"seam_position", "rear"}};
        const std::string warning{warning_of(*of_length(20., items))};
        INFO(warning);
        CHECK(has(warning, "There is no room for the links and joints"));
        CHECK(has(warning, "'Continuous route: ramp length'"));
        CHECK_FALSE(has(warning, "thin wall"));
        const std::size_t at{warning.find("needs about ")};
        REQUIRE(at != std::string::npos);
        CHECK(has(warning, "The outer perimeter there is 20"));
        const double needed{std::stod(warning.substr(at + 12))};
        CHECK(needed > 22.);
        CHECK(needed < 40.);
        CHECK_FALSE(has(warning_of(*of_length(needed + 0.4, items)), "There is no room"));
        CHECK(has(warning_of(*of_length(needed - 1., items)), "There is no room"));
        // At the shortest ramp there is nothing to gain by it.
        Items short_ramp{items};
        short_ramp.emplace_back("continuous_route_ramp_length", "1");
        const std::string other{warning_of(*of_length(18., short_ramp))};
        INFO(other);
        CHECK(has(other, "There is no room"));
        CHECK_FALSE(has(other, "ramp length' may help"));
    }
    const Items crossing{{"continuous_route", "one_crossing"}, {"perimeter_generator", "arachne"}};
    const std::string plain{warning_of(*of_length(10., crossing))};
    INFO(plain);
    CHECK(has(plain, "There is no room"));
    CHECK_FALSE(has(plain, "thin wall"));
    const auto thin{slice_mesh(config_with(crossing), small_ring(2.2, 0.9))};
    const std::string on_thin{warning_of(*thin)};
    INFO(on_thin);
    CHECK(has(on_thin, "There is no room"));
    CHECK(has(on_thin, "On a thin wall"));
}

TEST_CASE("Routes warnings: 'Same as outer' of a height range is named where Strict is not met",
          "[Routes][Warnings][Gcode]")
{
    const std::string advice{"On a thin wall, 'Same as outer' for 'Internal seam offset: holes'"};
    for (const bool ranged : {false, true}) {
        CAPTURE(ranged);
        const auto sliced{cylinders(with(steady, {{"perimeters", "2"}, {"continuous_route_protection", "strict"}}))};
        if (ranged) {
            ModelConfig &range{sliced->model.objects.front()->layer_config_ranges[{0.4, 1.6}]};
            range.set_deserialize_strict("layer_height", "0.2");
            range.set_deserialize_strict("internal_seam_offset_holes", "same");
            sliced->print.apply(sliced->model, sliced->config);
        }
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(has(warnings.front(), "'Strict' joint protection is not met"));
        CHECK(has(warnings.front(), advice) == ranged);
    }
}

TEST_CASE("Routes warnings: the holes setting of the layers at fault is the one named", "[Routes][Warnings]")
{
    // A height range can set it: the report has it for the layers of which an advice speaks.
    Report report;
    report.normal[Reason::NoRoom] = {3, 0.4};
    report.routed_layers = 9;
    report.strict_unmet_layers = 2;
    report.no_room_thin = true;
    report.no_room_holes = isohSame;
    report.strict_holes = isohSame;
    const std::string same{warning_text("part", report, {ContinuousRoute::HalfLoops, isohAlternate, false})};
    INFO(same);
    CHECK(has(same, "use Alternate or Opposite for 'Internal seam offset: holes'"));
    CHECK(has(same, "On a thin wall, 'Same as outer' for"));

    report.no_room_holes = isohAlternate;
    report.strict_holes = isohAlternate;
    const std::string other{warning_text("part", report, {ContinuousRoute::HalfLoops, isohSame, false})};
    INFO(other);
    CHECK_FALSE(has(other, "use Alternate or Opposite for"));
    CHECK_FALSE(has(other, "On a thin wall, 'Same as outer' for"));
}

// The join at the infill start: nothing where the walls join, which is what was asked for; else why not.
TEST_CASE("Routes warnings: what kept walls from joining the infill is told", "[Routes][Warnings][Join]")
{
    const WarningSettings settings{settings_of(ContinuousRoute::HalfHeight)};
    Report report;
    report.routed_layers = 9;
    report.join_moved = {9, 0.4, 30.};
    report.join_short = 5;
    report.join_clamped = 1;
    CHECK(warning_text("part", report, settings).empty());

    const auto check = [&](const Report &of, const std::string &line) {
        const std::string text{warning_text("part", of, settings)};
        INFO(text);
        CHECK(has(text, "Continuous route: please note."));
        CHECK(has(text, "\n" + line));
        CHECK(lines_of(text) == 4);
    };
    Report limit{report};
    limit.join_beyond = {3, 0.4, 10.21};
    check(limit,
        "On 3 layer(s), first at height 0.4 mm, the walls do not join where the infill starts: the seam "
        "would have to move by up to 10.3 mm, more than 'Continuous "
        "route: seam move limit' allows. It stays where the seam setting puts it.");
    // Where a wall asks for its seam where the nozzle arrives, what kept walls from joining holds there too.
    Report asked{report};
    asked.join_arrival = true;
    Report asked_limit{asked};
    asked_limit.join_beyond = {3, 0.4, 10.21};
    check(asked_limit,
        "On 3 layer(s), first at height 0.4 mm, the walls do not join where the infill starts, or where the nozzle "
        "arrives on a layer without infill: the seam would have to move by up to 10.3 mm, more than 'Continuous "
        "route: seam move limit' allows. It stays where the seam setting puts it.");
    Report asked_painted{asked};
    asked_painted.join_painted = {2, 1.2};
    check(asked_painted,
        "On 2 layer(s), first at height 1.2 mm, the walls do not join where the infill starts, or where the nozzle "
        "arrives on a layer without infill: the seam stays where it was painted.");
    Report asked_blocked{asked};
    asked_blocked.join_blocked = {2, 1.2};
    check(asked_blocked,
        "On 2 layer(s), first at height 1.2 mm, the walls do not join where the infill starts, or where the nozzle "
        "arrives on a layer without infill: every place which would is painted as no place for a seam. The seam "
        "stays where the seam setting puts it.");
    // And where seams were moved on such layers, that is told: the seam settings are not followed there.
    Report arrived{asked};
    arrived.join_arrived = {3, 0.4, 10.21};
    check(arrived,
        "On 3 layer(s) without infill, first at height 0.4 mm, the seam settings are not followed: 'Continuous "
        "route: seam on layers without infill' is 'Where the nozzle arrives', and the seam is up to 10.3 mm from where "
        "they put it.");
    Report unfit{report};
    unfit.join_unfit = {2, 1.2};
    check(unfit,
        "On 2 layer(s), first at height 1.2 mm, the path does not fit where the walls are to join the infill. The "
        "seam stays where the seam setting puts it.");
    Report painted{report};
    painted.join_painted = {2, 1.2};
    check(painted,
        "On 2 layer(s), first at height 1.2 mm, the walls do not join where the infill starts: the seam "
        "stays where it was painted.");
    Report blocked{report};
    blocked.join_blocked = {2, 1.2};
    check(blocked,
        "On 2 layer(s), first at height 1.2 mm, the walls do not join where the infill starts: every "
        "place which would is painted as no place for a seam. The seam "
        "stays where the seam setting puts it.");
    Report far{report};
    far.join_far = {4, 0.6};
    check(far, "On 4 layer(s), first at height 0.6 mm, no infill starts beside a wall: the nozzle travels to it.");
    Report apart{report};
    apart.join_apart = {4, 0.6};
    check(apart,
        "On 4 layer(s), first at height 0.6 mm, the walls do not join the infill: other lines are printed after "
        "their paths. The seam stays where the seam setting puts it.");
}

TEST_CASE("Routes warnings: the seam held from the layer below, and what keeps it from being held, is told",
    "[Routes][Warnings][SeamBelow]")
{
    const WarningSettings settings{settings_of(ContinuousRoute::HalfHeight)};
    Report report;
    report.routed_layers = 9;
    CHECK(warning_text("part", report, settings).empty());
    // Held where the seam setting puts it: it is followed.
    report.held = {4, 0.4, 0.};
    CHECK(warning_text("part", report, settings).empty());
    report.held = {};

    const auto check = [&](const Report &of, const std::string &line) {
        const std::string text{warning_text("part", of, settings)};
        INFO(text);
        CHECK(has(text, "Continuous route: please note."));
        CHECK(has(text, "\n" + line));
        CHECK(lines_of(text) == 4);
    };
    Report held{report};
    held.held = {3, 0.4, 10.21};
    check(held,
        "On 3 layer(s) without infill, first at height 0.4 mm, the seam settings are not followed: 'Continuous "
        "route: seam on layers without infill' is 'Same as the layer below', and the seam is up to 10.3 mm from "
        "where they put it.");

    const std::string start{"On 2 layer(s) without infill, first at height 1.2 mm, a seam is not the same as on the "
                            "layer below, because "};
    const std::vector<std::pair<HoldFailure, std::string>> causes{
        {HoldFailure::Painted, "it was painted elsewhere."},
        {HoldFailure::Blocked, "the whole perimeter is painted as no place for a seam."},
        {HoldFailure::BlockedThere, "that place is painted as no place for a seam."},
        {HoldFailure::Limit,
            "it would be 10.3 mm from where the seam settings put it, more than 'Continuous route: seam move limit' "
            "allows."},
        {HoldFailure::Unfit, "no unbroken path fits there."},
        {HoldFailure::Unknown, "the place on the layer below is not known."},
    };
    // A new cause needs a line here and a sentence in RouteWarnings.
    REQUIRE(causes.size() == std::size_t(HoldFailure::Unknown) + 1);
    for (const auto &[cause, because] : causes) {
        Report failed{report};
        failed.hold_failed[cause] = {2, 1.2, cause == HoldFailure::Limit ? 10.21 : 0.};
        check(failed, start + because);
    }
}

TEST_CASE("Routes warnings: each cause which keeps the arrival unknown has its sentence",
    "[Routes][Warnings][Join]")
{
    const std::vector<std::pair<ArrivalUnknown, std::string>> expected{
        {ArrivalUnknown::Objects, "several objects or copies are printed at once."},
        {ArrivalUnknown::Extruders, "the print has several extruders or a wipe tower."},
        {ArrivalUnknown::Support, "support is printed first."},
        {ArrivalUnknown::Skirt, "a skirt or draft shield is printed first."},
        {ArrivalUnknown::Ironing, "ironing is printed first."},
        {ArrivalUnknown::CustomGcode, "a color change, a pause or other custom G-code comes first."},
        {ArrivalUnknown::Areas, "the walls there are in several areas, as with a modifier or where walls come very close."},
        {ArrivalUnknown::Before, "what is printed just before ends at no known place, as above the first layer of a part."},
    };
    // A new cause needs a line here and a text in RouteWarnings.
    REQUIRE(expected.size() == std::size_t(ArrivalUnknown::Before) + 1);
    for (const auto &[cause, because] : expected) {
        Report report;
        report.routed_layers = 9;
        report.join_arrival = true;
        report.join_unknown[cause] = {3, 0.4};
        const std::string text{warning_text("part", report, settings_of(ContinuousRoute::HalfHeight))};
        INFO("cause " << int(cause) << ": " << text);
        CHECK(has(text, "Continuous route: please note."));
        CHECK(has(text, "\nOn 3 layer(s) without infill, first at height 0.4 mm, the seam stays where the seam settings "
                        "put it, although 'Continuous route: seam on layers without infill' is 'Where the nozzle "
                        "arrives': it is not known where the nozzle comes from, because " + because));
        CHECK(lines_of(text) == 4);
    }
}

TEST_CASE("Routes warnings: each cause which keeps the hole last in a thin wall has its sentence once",
    "[Routes][Warnings][CrossingOrder]")
{
    const std::vector<std::pair<CrossingUnfit, std::vector<std::string>>> expected{
        {CrossingUnfit::NotOneInternal, {"three lines"}},
        {CrossingUnfit::ShortLink, {"'Continuous route: link length'", "3 mm"}},
        {CrossingUnfit::ShortHole, {"too short", "about 33 mm", "ramp length"}},
        {CrossingUnfit::NoPlace, {"to go down", "Wider lines", "'Nozzle flat diameter'"}},
        {CrossingUnfit::Corner, {"a corner of the model"}},
        {CrossingUnfit::HangsOut, {"hangs out"}},
        {CrossingUnfit::Blocked, {"painted as no place for a seam"}},
        {CrossingUnfit::TooLow, {"too near to the outer line"}},
        {CrossingUnfit::NoPath, {"side by side"}},
    };
    // A new cause needs a line here and a sentence in RouteWarnings.
    REQUIRE(expected.size() == std::size_t(CrossingUnfit::NoPath) + 1);
    for (const auto &[cause, parts] : expected) {
        Report report;
        report.routed_layers = 9;
        report.hole_last[cause] = {3, 0.4};
        report.crossing_needs = 32.4;
        const std::string text{warning_text("part", report, settings_of(ContinuousRoute::HalfHeight))};
        INFO("cause " << int(cause) << ": " << text);
        CHECK(has(text, "Continuous route: please note."));
        CHECK(has(text, "On 3 layer(s), first at height 0.4 mm, thin walls are printed with the hole last"));
        CHECK(lines_of(text) == 4);
        for (const std::string &part : parts)
            CHECK(has(text, part));
    }
    // With 'Hole last' nothing of it is reported, and nothing is said.
    Report report;
    report.routed_layers = 9;
    CHECK(warning_text("part", report, settings_of(ContinuousRoute::HalfHeight)).empty());
}

TEST_CASE("Routes warnings: what the crossing order of a thin wall changes is told", "[Routes][Warnings][CrossingOrder]")
{
    const WarningSettings settings{settings_of(ContinuousRoute::HalfHeight)};
    Report report;
    report.routed_layers = 9;
    report.crossing_layers = 9;
    report.joint_flow = 15.;
    CHECK(warning_text("part", report, settings).empty());

    SECTION("the hole's join at the seam, further behind it than with the hole last")
    {
        report.crossing_hole_join = {9, 0.35, 25.4};
        const std::string text{warning_text("part", report, settings)};
        INFO(text);
        CHECK(has(text, "On 9 layer(s) the hole's join of the crossing order lies up to 26 mm behind the outer seam"));
        CHECK_FALSE(has(text, "at the outer seam, beside the other joins"));
    }
    SECTION("changes of the order from layer to layer")
    {
        report.order_changes = 4;
        const std::string text{warning_text("part", report, settings)};
        INFO(text);
        CHECK(has(text, "4 time(s)"));
    }
    SECTION("a least joint flow above 15 %")
    {
        for (const double flow : {20., 25.}) {
            report.joint_flow = flow;
            const std::string text{warning_text("part", report, settings)};
            INFO(text);
            CHECK(has(text, "above 15 %"));
            CHECK(has(text, "less than 99 %"));
        }
        // Not without a wall in the order which reads it.
        report.crossing_layers = 0;
        CHECK(warning_text("part", report, settings).empty());
    }
}

TEST_CASE("Routes warnings: the overhang line names the setting of the longest overhang once it is another",
    "[Routes][Warnings][Tuning]")
{
    WarningSettings settings{settings_of(ContinuousRoute::OneCrossing)};
    settings.own_overhang_length = true;
    const std::string text{text_of(Reason::Overhang, settings)};
    INFO(text);
    CHECK(has(text, "outside the layer below for more than 'Continuous route: longest overhang' allows"));
    CHECK_FALSE(has(text, "1 mm,"));
}

// The selector's entry 'Where the layer below ends' (plan 2026-12-30-inside-climb-plan.md, STEP-02d): where something
// it needs is not set, that is named, so that the selected entry never does nothing without saying so.
TEST_CASE("Routes warnings: what the selected layer change inside a thin wall needs and misses is named once",
    "[Routes][Warnings][Inside]")
{
    const std::string start{"Continuous route: 'Seam on layers without infill' is 'Where the layer below ends, and go "
                            "on without a stop', but it needs what is not set here: "};
    const std::string generator{"the perimeter generator 'Arachne 3D'"}, here{"'Arachne 3D acts here'"},
        joins{"'Arachne 3D: join layers'"}, route{"'Continuous route' at 'Half height'"},
        order{"'Continuous route: thin wall order' at 'Hole part way (crossing)'"};
    const Items chosen{{"perimeter_generator", "arachne_3d"}, {"continuous_route", "half_height"},
        {"continuous_route_thin_wall_order", "crossing"}, {"continuous_route_seam_without_infill", "layer_end"}};

    // The sentences of the export which name what is missing.
    const auto told = [&start](const Items &items) {
        const auto sliced{Parts::processed(items, make_cylinder(10., 1.))};
        Test::gcode(sliced->print);
        std::vector<std::string> result;
        for (const auto &warning : sliced->print.step_state_with_warnings(psGCodeExport).warnings)
            if (has(warning.message, start))
                result.push_back(warning.message.substr(warning.message.find(start) + start.size()));
        return result;
    };
    const auto rest{std::string{". There nothing goes on inside a wall, and the seams stay where the seam settings "
                                "put them."}};
    CHECK(told(chosen).empty());

    const std::vector<std::pair<Items, std::string>> cases{
        {{{"perimeter_generator", "arachne"}}, generator},
        {{{"perimeter_generator", "classic"}}, generator},
        {{{"arachne_3d_in_range", "0"}}, here},
        {{{"arachne_3d_join_layers", "0"}}, joins},
        {{{"continuous_route", "half_height_half_loops"}}, route},
        {{{"continuous_route", "off"}}, route},
        {{{"continuous_route_thin_wall_order", "hole_last"}}, order},
        {{{"arachne_3d_join_layers", "0"}, {"continuous_route", "one_crossing"},
             {"continuous_route_thin_wall_order", "hole_last"}},
            joins + ", " + route + ", " + order},
    };
    for (const auto &[changes, missing] : cases) {
        Items items{chosen};
        items.insert(items.end(), changes.begin(), changes.end());
        INFO(changes.front().first << " = " << changes.front().second);
        const std::vector<std::string> sentences{told(items)};
        REQUIRE(sentences.size() == 1);
        CHECK(sentences.front() == missing + rest);
        // Not selected, nothing is said of it.
        items.emplace_back("continuous_route_seam_without_infill", "seam_settings");
        CHECK(told(items).empty());
    }
}

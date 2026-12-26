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
        {Reason::Overhang, {"overhang or a bridge", "dynamic overhang speed or fan"}},
        {Reason::NoRoom, {"no room", "'Continuous route: link length'"}},
        {Reason::Corner, {"corner", "'Continuous route: link length'"}},
        {Reason::StrictNotMet, {"'Strict'", "'No lined-up opening'"}},
        {Reason::Combined, {"combined over layers", "'Combine first internal perimeter every'",
                            "'Combine 2nd and deeper perimeters every'",
                            "'Automatic internal perimeters combination'"}},
        {Reason::SubLayers, {"sub-layers", "Set 'External perimeter sub-layers' to 1."}},
        {Reason::FuzzySkin, {"Fuzzy skin"}},
        {Reason::InfillFirst, {"Infill", "'Infill before perimeters'"}},
        {Reason::HalfTooThin, {"minimum layer height", "thicker layer"}},
        {Reason::NearbyMaterial, {"too close", "wipe tower"}},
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
}

TEST_CASE("Routes warnings: no room names the holes setting when it is Same as outer", "[Routes][Warnings]")
{
    CHECK_FALSE(has(text_of(Reason::NoRoom), "use Alternate or Opposite"));
    const std::string text{text_of(Reason::NoRoom, {ContinuousRoute::HalfLoops, isohSame, false})};
    INFO(text);
    CHECK(has(text, "use Alternate or Opposite for 'Internal seam offset: holes'"));
}

TEST_CASE("Routes warnings: no room with One crossing names the holes setting for thin walls", "[Routes][Warnings]")
{
    CHECK_FALSE(has(text_of(Reason::NoRoom), "One crossing"));
    const std::string text{text_of(Reason::NoRoom, settings_of(ContinuousRoute::OneCrossing))};
    INFO(text);
    CHECK(has(text, "'Same as outer' for 'Internal seam offset: holes'"));
    CHECK(lines_of(text) == 4);
}

TEST_CASE("Routes warnings: no room with half loops in Half height names the holes setting for thin walls",
          "[Routes][Warnings]")
{
    const std::string text{text_of(Reason::NoRoom, settings_of(ContinuousRoute::HalfHeightHalfLoops))};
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

TEST_CASE("Routes warnings: what meets Strict", "[Routes][Warnings]")
{
    const std::string half_loops{text_of(Reason::StrictNotMet)};
    INFO(half_loops);
    CHECK(has(half_loops, "odd number of perimeters"));
    CHECK(has(half_loops, "One crossing meets Strict"));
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
    CHECK(has(lined, "'Half height + half loops' separates the joints from 3 perimeters on. It needs 'Internal "
                     "seam offset' above 0."));

    // Half height keeps the route under Strict.
    Report unmet;
    unmet.routed_layers = 9;
    unmet.strict_unmet_layers = 9;
    const std::string strict{warning_text("part", unmet, settings_of(ContinuousRoute::HalfHeight))};
    INFO(strict);
    CHECK(has(strict, "Continuous route: please note."));
    CHECK(has(strict, "The route is kept although 'Strict' joint protection is not met on 9 layer(s)."));
    CHECK(has(strict, "Half height changes perimeter at the outer seam and cannot meet Strict"));
    CHECK(has(strict, "'Half height + half loops' meets it from 3 perimeters on. It needs 'Internal seam offset' "
                      "above 0."));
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
                    "'Internal seam offset: holes' or a seam painted on the hole asks for it."));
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

// Arachne 3D, stage 1: the third perimeter generator (docs: plan 2026-12-29-arachne-3d-plan.md, STEP-07 to
// STEP-13). In this stage it makes the walls of Arachne and keeps beside them which line lies beside which.

#include <algorithm>
#include <cstddef>
#include <iomanip>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <boost/filesystem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <tbb/global_control.h>

#include "arachne3d_fixtures.hpp"
#include "libslic3r/Arachne3D/Selection.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/GCode/RouteFallback.hpp"
#include "route_fixtures.hpp"

using namespace Slic3r;
using namespace Arachne3DTest;
using Catch::Matchers::WithinAbs;

namespace {

const Items arachne{{"perimeter_generator", "arachne"}};
const Items arachne_3d{{"perimeter_generator", "arachne_3d"}};
const Items classic{{"perimeter_generator", "classic"}};

const Items plain{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "4"}, {"skirts", "0"}};

// A wall of 1.3 mm: Arachne fills it with lines of its own widths, Classic with loops and gap fill.
TriangleMesh ring() { return RouteTest::Parts::tube(10., 8.7, 1.2); }

// A box of 20 x 20 mm and `height`.
TriangleMesh box(const double height = 1.2) { return make_cube(20., 20., height); }

// The box of two parts side by side, the second of which has `items`.
void split_in_two_parts(ModelObject &object, const Items &items)
{
    TriangleMesh half{make_cube(10., 20., 1.2)};
    half.translate(10.f, 0.f, 0.f);
    ModelVolume *volume{object.add_volume(std::move(half))};
    for (const auto &[key, value] : items)
        volume->config.set_deserialize_strict(key, value);
}

// A modifier over the right half of a box of 20 x 20 mm.
void add_modifier(ModelObject &object, const Items &items)
{
    TriangleMesh mesh{make_cube(10., 22., 3.)};
    mesh.translate(10.f, -1.f, -1.f);
    ModelVolume *volume{object.add_volume(std::move(mesh), ModelVolumeType::PARAMETER_MODIFIER)};
    for (const auto &[key, value] : items)
        volume->config.set_deserialize_strict(key, value);
}

void set_range(ModelObject &object, const double from, const double to, const Items &items)
{
    ModelConfig &range{object.layer_config_ranges[{from, to}]};
    range.set_deserialize_strict("layer_height", "0.2");
    for (const auto &[key, value] : items)
        range.set_deserialize_strict(key, value);
}

std::size_t regions_with_slices(const Layer &layer)
{
    return std::count_if(layer.regions().begin(), layer.regions().end(),
        [](const LayerRegion *region) { return !region->slices().empty(); });
}

} // namespace

TEST_CASE("Arachne 3D: a ring has the lines of Arachne, not those of Classic", "[Arachne3D]")
{
    const auto made = [](const Items &generator, TriangleMesh mesh) {
        return walls_of(processed(with(plain, generator), std::move(mesh))->print);
    };
    const std::vector<std::string> of_arachne{made(arachne, ring())};
    const std::vector<std::string> of_classic{made(classic, ring())};
    const std::vector<std::string> of_3d{made(arachne_3d, ring())};
    REQUIRE(of_arachne.size() == 6);
    // Without this the test would prove nothing: the two generators differ on this ring.
    REQUIRE(of_arachne != of_classic);
    CHECK(of_3d == of_arachne);
    CHECK(of_3d != of_classic);

    CHECK(made(arachne_3d, box()) == made(arachne, box()));
}

TEST_CASE("Arachne 3D: the G-code of a print with a route is that of Arachne", "[Arachne3D]")
{
    const Items items{with(plain, {{"continuous_route", "half_height"}, {"fill_density", "15%"}, {"perimeters", "2"}})};
    for (const bool ringed : {true, false}) {
        CAPTURE(ringed);
        const auto was{placed(with(items, arachne), ringed ? ring() : box())};
        const auto is{placed(with(items, arachne_3d), ringed ? ring() : box())};
        CHECK(body_of_gcode(Test::gcode(is->print)) == body_of_gcode(Test::gcode(was->print)));
    }
}

TEST_CASE("Arachne 3D: the range option per object, height range, part and modifier", "[Arachne3D]")
{
    const Items items{with(plain, arachne_3d)};
    const auto on = [](const LayerRegion &region) {
        return Arachne3D::acts(*region.layer()->object(), region.region().config());
    };

    SECTION("on by default") {
        const auto sliced{processed(items, box())};
        for (const Layer *layer : sliced->object().layers())
            for (const LayerRegion *region : layer->regions()) {
                CHECK(region->region().config().arachne_3d_in_range.value);
                CHECK(on(*region));
            }
    }
    SECTION("not with another generator") {
        const auto sliced{processed(with(plain, arachne), box())};
        for (const Layer *layer : sliced->object().layers())
            for (const LayerRegion *region : layer->regions())
                CHECK_FALSE(on(*region));
    }
    SECTION("per object") {
        const auto sliced{processed(items, box(), [](ModelObject &object) {
            object.config.set_deserialize_strict("arachne_3d_in_range", "0");
        })};
        for (const Layer *layer : sliced->object().layers())
            for (const LayerRegion *region : layer->regions())
                CHECK_FALSE(on(*region));
    }
    SECTION("per height range") {
        const auto sliced{processed(items, box(), [](ModelObject &object) {
            set_range(object, 0.4, 0.8, {{"arachne_3d_in_range", "0"}});
        })};
        std::size_t off{0};
        for (const Layer *layer : sliced->object().layers())
            for (const LayerRegion *region : layer->regions())
                if (!region->slices().empty()) {
                    CAPTURE(layer->slice_z);
                    const bool inside{layer->slice_z > 0.4 && layer->slice_z < 0.8};
                    CHECK(on(*region) != inside);
                    off += inside;
                }
        CHECK(off == 2);
    }
    SECTION("per part") {
        const auto sliced{processed(items, make_cube(10., 20., 1.2),
            [](ModelObject &object) { split_in_two_parts(object, {{"arachne_3d_in_range", "0"}}); })};
        for (const Layer *layer : sliced->object().layers()) {
            std::vector<std::pair<coord_t, bool>> parts;
            for (const LayerRegion *region : layer->regions())
                if (!region->slices().empty())
                    parts.emplace_back(get_extents(to_expolygons(region->slices().surfaces)).center().x(), on(*region));
            std::sort(parts.begin(), parts.end());
            REQUIRE(parts.size() == 2);
            CHECK(parts.front().second);
            CHECK_FALSE(parts.back().second);
        }
    }
    SECTION("per modifier") {
        const auto sliced{processed(items, box(),
            [](ModelObject &object) { add_modifier(object, {{"arachne_3d_in_range", "0"}}); })};
        for (const Layer *layer : sliced->object().layers()) {
            REQUIRE(regions_with_slices(*layer) == 2);
            CHECK(std::count_if(layer->regions().begin(), layer->regions().end(), [&on](const LayerRegion *region) {
                return !region->slices().empty() && on(*region);
            }) == 1);
        }
    }
}

TEST_CASE("Arachne 3D: a modifier with the option off adds no line and cuts no wall", "[Arachne3D]")
{
    const Change modifier{[](ModelObject &object) { add_modifier(object, {{"arachne_3d_in_range", "0"}}); }};
    const auto   with_modifier{processed(with(plain, arachne_3d), box(), modifier)};
    const auto   without{processed(with(plain, arachne_3d), box())};
    REQUIRE(with_modifier->object().layers().size() == without->object().layers().size());
    for (std::size_t i = 0; i < without->object().layers().size(); ++i) {
        CAPTURE(i);
        const Layer &is{*with_modifier->object().layers()[i]};
        const Layer &was{*without->object().layers()[i]};
        CHECK(wall_paths(is).size() == wall_paths(was).size());
        CHECK_THAT(wall_length(is), WithinAbs(wall_length(was), 1e-3));
    }
    // And with the same regions Arachne makes the very same lines: the option itself changes none. With Arachne the
    // option makes no region, so the fill angle, which changes no wall and no area, makes the same one there.
    const Change split{[](ModelObject &object) {
        add_modifier(object, {{"arachne_3d_in_range", "0"}, {"fill_angle", "0"}});
    }};
    const auto of_arachne{processed(with(plain, arachne), box(), split)};
    REQUIRE(of_arachne->object().num_printing_regions() == with_modifier->object().num_printing_regions());
    CHECK(walls_of(with_modifier->print) == walls_of(of_arachne->print));
}

TEST_CASE("Arachne 3D: external perimeter sub-layers are refused, and the text names Arachne 3D", "[Arachne3D]")
{
    const std::string classic_text{"External perimeter sub-layers greater than 1 requires the Arachne perimeter generator."};
    const auto        refusal = [](const Items &items, const Change &change = {}) {
        return placed(with(plain, items), box(), change)->print.validate();
    };
    const Items sublayers{{"external_perimeter_sublayers", "2"}};
    const Change in_range{[](ModelObject &object) {
        set_range(object, 0.4, 0.8, {{"external_perimeter_sublayers", "2"}});
    }};

    CHECK(refusal(with(arachne_3d, sublayers)).find("Arachne 3D") != std::string::npos);
    CHECK(refusal(arachne_3d, in_range).find("Arachne 3D") != std::string::npos);
    CHECK(refusal(with(classic, sublayers)) == classic_text);
    CHECK(refusal(classic, in_range) == classic_text);
    CHECK(refusal(with(arachne, sublayers)).empty());
    CHECK(refusal(arachne_3d).empty());
}

TEST_CASE("Arachne 3D: in a spiral vase the wall is the vase's own, as with Arachne", "[Arachne3D]")
{
    const Items vase{with(plain, {{"spiral_vase", "1"}, {"perimeters", "1"}, {"top_solid_layers", "0"},
        {"fill_density", "0"}, {"bottom_solid_layers", "3"}})};
    const auto  made = [&vase](const Items &generator) {
        return walls_of(processed(with(vase, generator), make_cylinder(10., 2.))->print);
    };
    const std::vector<std::string> of_arachne{made(arachne)};
    REQUIRE(of_arachne.size() == 10);
    CHECK(made(arachne_3d) == of_arachne);
    // The vase's wall is the one of Classic, above the base.
    CHECK(made(classic).back() == of_arachne.back());
}

TEST_CASE("Arachne 3D: the choice and the range option survive saving a project", "[Arachne3D]")
{
    DynamicPrintConfig config{config_of(with(arachne_3d, {{"arachne_3d_in_range", "0"}}))};
    Model              model;
    ModelObject       *object{model.add_object()};
    object->name = "part.stl";
    object->add_volume(box());
    object->add_instance();
    object->config.set_deserialize_strict("arachne_3d_in_range", "0");
    set_range(*object, 0.4, 0.8, {{"arachne_3d_in_range", "1"}});
    add_modifier(*object, {{"arachne_3d_in_range", "1"}});

    const boost::filesystem::path file{
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("a3d-%%%%-%%%%.3mf")};
    REQUIRE(store_3mf(file.string().c_str(), &model, &config, false));
    DynamicPrintConfig        loaded_config;
    Model                     loaded;
    ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
    boost::optional<Semver>   version;
    const bool                ok{load_3mf(file.string().c_str(), loaded_config, context, &loaded, false, version)};
    boost::filesystem::remove(file);
    REQUIRE(ok);

    CHECK(loaded_config.opt_serialize("perimeter_generator") == "arachne_3d");
    CHECK(loaded_config.opt_serialize("arachne_3d_in_range") == "0");
    REQUIRE(loaded.objects.size() == 1);
    const ModelObject &back{*loaded.objects.front()};
    CHECK(back.config.opt_serialize("arachne_3d_in_range") == "0");
    REQUIRE(back.layer_config_ranges.size() == 1);
    CHECK(back.layer_config_ranges.begin()->second.opt_serialize("arachne_3d_in_range") == "1");
    REQUIRE(back.volumes.size() == 2);
    CHECK(back.volumes[1]->config.opt_serialize("arachne_3d_in_range") == "1");
}

TEST_CASE("Arachne 3D: a change after slicing gives what a fresh slice gives", "[Arachne3D]")
{
    SECTION("the range option") {
        auto sliced{processed(with(plain, arachne_3d), box())};
        sliced->config.set_deserialize_strict("arachne_3d_in_range", "0");
        sliced->print.apply(sliced->model, sliced->config);
        const PrintObject &object{sliced->object()};
        // The walls again, not the slices.
        CHECK(object.is_step_done(posSlice));
        CHECK_FALSE(object.is_step_done(posPerimeters));
        CHECK_FALSE(object.is_step_done(posPrepareInfill));
        sliced->print.process();
        const auto fresh{processed(with(plain, with(arachne_3d, {{"arachne_3d_in_range", "0"}})), box())};
        CHECK(walls_of(sliced->print) == walls_of(fresh->print));
        for (const Layer *layer : sliced->object().layers())
            for (const LayerRegion *region : layer->regions())
                CHECK_FALSE(Arachne3D::acts(sliced->object(), region->region().config()));
    }
    SECTION("the generator, there and back") {
        auto sliced{processed(with(plain, arachne), ring())};
        const std::vector<std::string> before{walls_of(sliced->print)};
        for (const char *generator : {"arachne_3d", "arachne"}) {
            sliced->config.set_deserialize_strict("perimeter_generator", generator);
            sliced->print.apply(sliced->model, sliced->config);
            sliced->print.process();
            CHECK(walls_of(sliced->print) == before);
        }
    }
}


TEST_CASE("Arachne 3D: with another generator its settings make no region of their own", "[Arachne3D]")
{
    // A height range or a modifier becomes a region of its own for every region setting it changes, and combined infill
    // ends at its border. With Arachne or Classic the settings of Arachne 3D do nothing and must not make one.
    const Items items{with(plain, {{"fill_density", "20%"}, {"infill_every_layers", "3"}})};
    const auto  ranged = [](const Items &in_range) {
        return Change{[in_range](ModelObject &object) { set_range(object, 1.4, 2.4, in_range); }};
    };
    const auto modified = [](const Items &in_modifier) {
        return Change{[in_modifier](ModelObject &object) { add_modifier(object, in_modifier); }};
    };
    const auto regions = [](const Sliced &sliced) { return sliced.object().num_printing_regions(); };
    const auto text = [](Sliced &sliced) { return body_of_gcode(Test::gcode(sliced.print)); };

    SECTION("a height range and a modifier") {
        const std::vector<std::pair<const char *, std::function<Change(const Items &)>>> places{
            {"height range", ranged}, {"modifier", modified}};
        const std::vector<Items> settings{{{"arachne_3d_in_range", "0"}}, {{"arachne_3d_join_layers", "0"}},
            {{"arachne_3d_neighbour_tolerance", "0.2"}}, {{"arachne_3d_station_spacing", "1"}}};
        for (const Items &generator : {arachne, classic})
            for (const auto &[place, with_settings] : places) {
                const auto without{processed(with(items, generator), box(4.), with_settings({}))};
                const std::string expected{text(*without)};
                for (const Items &setting : settings) {
                    CAPTURE(generator.front().second, place, setting.front().first);
                    const auto sliced{processed(with(items, generator), box(4.), with_settings(setting))};
                    CHECK(regions(*sliced) == 1);
                    CHECK(text(*sliced) == expected);
                }
            }
    }
    SECTION("the generator of the object counts, not that of the print") {
        const auto sliced{processed(with(items, arachne), box(4.), [&ranged](ModelObject &object) {
            object.config.set_deserialize_strict("perimeter_generator", "arachne_3d");
            ranged({{"arachne_3d_in_range", "0"}})(object);
        })};
        CHECK(regions(*sliced) == 2);
    }
    SECTION("there and back on a sliced print") {
        const Change range{ranged({{"arachne_3d_in_range", "0"}})};
        auto         sliced{processed(with(items, arachne_3d), box(4.), range)};
        REQUIRE(regions(*sliced) == 2);
        for (const char *generator : {"arachne", "arachne_3d"}) {
            CAPTURE(generator);
            sliced->config.set_deserialize_strict("perimeter_generator", generator);
            sliced->print.apply(sliced->model, sliced->config);
            sliced->print.process();
            const auto fresh{processed(with(items, {{"perimeter_generator", generator}}), box(4.), range)};
            CHECK(regions(*sliced) == regions(*fresh));
            CHECK(text(*sliced) == text(*fresh));
        }
    }
}

// STEP-08: the infill of Arachne on every layer, and inner walls on every layer.

namespace {

// Each of the settings which combine, alone, and what has to be on beside it so that it combines something.
const std::vector<std::pair<const char *, Items>> combining{
    {"automatic_infill_combination", {{"automatic_infill_combination", "1"}}},
    {"infill_every_layers", {{"infill_every_layers", "3"}}},
    {"first_internal_perimeter_every_layers", {{"first_internal_perimeter_every_layers", "2"}}},
    {"second_internal_perimeter_every_layers", {{"second_internal_perimeter_every_layers", "2"}}},
    {"automatic_internal_perimeters_combination",
        {{"automatic_internal_perimeters_combination", "1"}, {"second_internal_perimeter_every_layers", "3"}}},
};

const Items filled{{"layer_height", "0.15"}, {"first_layer_height", "0.2"}, {"perimeters", "4"}, {"skirts", "0"},
    {"fill_density", "20%"}};

// Walls or infill moved up: what was not printed on its own layer.
struct Moved
{
    std::size_t walls{0};
    std::size_t infill{0};
};

Moved moved_up(const Print &print)
{
    Moved moved;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            moved.walls += region->perimeters_moved_to_upper_layer();
            moved.infill += region->infill_moved_to_upper_layer();
            if (!region->perimeters_moved_to_upper_layer() && !region->infill_moved_to_upper_layer())
                CHECK(region->combine_sub_mask() == 0);
        }
    return moved;
}

} // namespace

TEST_CASE("Arachne 3D: no infill and no inner wall is combined, and the settings stay", "[Arachne3D]")
{
    const auto expected{processed(with(filled, arachne), box(3.))};
    for (const auto &[key, items] : combining) {
        CAPTURE(key);
        // The setting does something with Arachne, else this would prove nothing.
        const auto combined{processed(with(with(filled, arachne), items), box(3.))};
        const Moved by_arachne{moved_up(combined->print)};
        REQUIRE(by_arachne.walls + by_arachne.infill > 0);

        const auto made{processed(with(with(filled, arachne_3d), items), box(3.))};
        CHECK(walls_of(made->print) == walls_of(expected->print));
        CHECK(fills_of(made->print) == fills_of(expected->print));
        const Moved moved{moved_up(made->print)};
        CHECK(moved.walls == 0);
        CHECK(moved.infill == 0);
        for (const auto &[item, value] : items) {
            CHECK(made->object().printing_region(0).config().opt_serialize(item) == value);
            CHECK(made->config.opt_serialize(item) == value);
        }
    }
}

TEST_CASE("Arachne 3D: in a height range with the option off, walls and infill are combined as with Arachne",
          "[Arachne3D]")
{
    const Items keys{{"infill_every_layers", "3"}, {"second_internal_perimeter_every_layers", "2"}};
    const Change off{[](ModelObject &object) { set_range(object, 2., 4., {{"arachne_3d_in_range", "0"}}); }};
    const Change keys_there{[&keys](ModelObject &object) { set_range(object, 2., 4., keys); }};
    const auto made{processed(with(with(filled, arachne_3d), keys), box(6.), off)};
    const auto expected{processed(with(filled, arachne), box(6.), keys_there)};
    CHECK(fills_of(made->print) == fills_of(expected->print));

    const auto       layers{made->object().layers()};
    std::size_t      walls{0}, infill{0};
    const auto inside = [](const Layer &layer) { return layer.slice_z > 2. && layer.slice_z < 4.; };
    for (std::size_t i = 0; i < layers.size(); ++i)
        for (const LayerRegion *region : layers[i]->regions()) {
            if (!region->perimeters_moved_to_upper_layer() && !region->infill_moved_to_upper_layer())
                continue;
            CAPTURE(i, layers[i]->slice_z);
            // A sub-layer of a group, and the layer above it in its group: both inside the range.
            CHECK(inside(*layers[i]));
            REQUIRE(i + 1 < layers.size());
            CHECK(inside(*layers[i + 1]));
            walls += region->perimeters_moved_to_upper_layer();
            infill += region->infill_moved_to_upper_layer();
        }
    CHECK(walls > 0);
    CHECK(infill > 0);
}

TEST_CASE("Arachne 3D: a modifier with the option off combines its infill, not the wall it shares", "[Arachne3D]")
{
    const Items keys{{"infill_every_layers", "3"}, {"second_internal_perimeter_every_layers", "2"}};
    const auto  made{processed(with(with(filled, arachne_3d), keys), box(3.),
        [](ModelObject &object) { add_modifier(object, {{"arachne_3d_in_range", "0"}}); })};
    const Moved moved{moved_up(made->print)};
    CHECK(moved.walls == 0);
    CHECK(moved.infill > 0);
    for (const Layer *layer : made->object().layers())
        for (const LayerRegion *region : layer->regions()) {
            if (region->infill_moved_to_upper_layer())
                CHECK_FALSE(Arachne3D::acts(made->object(), region->region().config()));
            // The region which holds the shared wall knows that a part of it is Arachne 3D's.
            CHECK(region->arachne_3d_walls() == !region->perimeters().empty());
        }
}

TEST_CASE("Arachne 3D: concentric infill is that of Arachne", "[Arachne3D]")
{
    const Items concentric{{"fill_pattern", "concentric"}, {"top_fill_pattern", "concentric"},
        {"bottom_fill_pattern", "concentric"}};
    const Items items{with(filled, concentric)};
    // A box: it has sparse, bottom and top infill, all concentric.
    const auto made{processed(with(items, arachne_3d), box(3.))};
    const auto expected{processed(with(items, arachne), box(3.))};
    CHECK(walls_of(made->print) == walls_of(expected->print));
    CHECK(fills_of(made->print) == fills_of(expected->print));
}

TEST_CASE("Arachne 3D: solid infill every so many layers still acts", "[Arachne3D]")
{
    const Items every{{"solid_infill_every_layers", "4"}};
    const auto  made{processed(with(with(filled, arachne_3d), every), box(3.))};
    const auto  expected{processed(with(with(filled, arachne), every), box(3.))};
    CHECK(fills_of(made->print) == fills_of(expected->print));
    CHECK(fills_of(made->print) != fills_of(processed(with(filled, arachne_3d), box(3.))->print));
}

TEST_CASE("Arachne 3D: no combining flag is left over after a change", "[Arachne3D]")
{
    const Items keys{{"infill_every_layers", "3"}, {"second_internal_perimeter_every_layers", "2"}};
    auto        sliced{processed(with(with(filled, arachne), keys), box(3.))};
    const std::vector<std::string> combined_walls{walls_of(sliced->print)}, combined_fills{fills_of(sliced->print)};
    REQUIRE(moved_up(sliced->print).walls > 0);
    REQUIRE(moved_up(sliced->print).infill > 0);
    const auto set = [&sliced](const char *key, const char *value) {
        sliced->config.set_deserialize_strict(key, value);
        sliced->print.apply(sliced->model, sliced->config);
        sliced->print.process();
    };
    set("perimeter_generator", "arachne_3d");
    CHECK(moved_up(sliced->print).walls == 0);
    CHECK(moved_up(sliced->print).infill == 0);
    // The walls are made again, the slices stay: the flags of the layers have to be reset.
    set("arachne_3d_in_range", "0");
    CHECK(walls_of(sliced->print) == combined_walls);
    CHECK(fills_of(sliced->print) == combined_fills);
    set("arachne_3d_in_range", "1");
    CHECK(moved_up(sliced->print).walls == 0);
    CHECK(moved_up(sliced->print).infill == 0);
    set("perimeter_generator", "arachne");
    CHECK(walls_of(sliced->print) == combined_walls);
    CHECK(fills_of(sliced->print) == combined_fills);
}


// STEP-09: a route acts on the walls of Arachne 3D as on those of Arachne, and what is not applied is told.

namespace {

const Items routed{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "2"}, {"skirts", "0"},
    {"fill_density", "15%"}};

const std::vector<Items> wall_combining{
    {{"second_internal_perimeter_every_layers", "2"}},
    {{"automatic_internal_perimeters_combination", "1"}, {"first_internal_perimeter_every_layers", "3"}},
};

std::vector<std::string> warnings_of(Print &print)
{
    std::vector<std::string> out;
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        out.push_back(warning.message);
    return out;
}

std::size_t count_of(const std::vector<std::string> &warnings, const std::string &part)
{
    return std::count_if(warnings.begin(), warnings.end(),
        [&part](const std::string &warning) { return warning.find(part) != std::string::npos; });
}

// The body of the G-code of a ring with two walls and infill.
std::pair<std::string, std::vector<std::string>> exported(const Items &items, const Change &change = {})
{
    const auto        sliced{placed(items, RouteTest::Parts::tube(10., 6., 2.), change)};
    const std::string gcode{Test::gcode(sliced->print)};
    return {body_of_gcode(gcode), warnings_of(sliced->print)};
}

const std::string refused_text{"Perimeters are combined over layers"};
const std::string not_applied{"Arachne 3D prints every layer"};

} // namespace

TEST_CASE("Arachne 3D: a route acts though the combining of inner walls is set", "[Arachne3D]")
{
    for (const char *route : {"half_loops", "one_crossing", "half_height", "half_height_half_loops"}) {
        const Items items{with(routed, {{"continuous_route", route}})};
        const auto  was{exported(with(items, arachne))};
        REQUIRE(count_of(was.second, refused_text) == 0);
        for (const Items &keys : wall_combining) {
            CAPTURE(route, keys.front().first);
            const auto is{exported(with(with(items, arachne_3d), keys))};
            CHECK(is.first == was.first);
            CHECK(count_of(is.second, refused_text) == 0);
            // Arachne itself does combine, and the route refuses those walls, as before.
            const auto combined{exported(with(with(items, arachne), keys))};
            CHECK(combined.first != was.first);
            CHECK(count_of(combined.second, refused_text) == 1);
            CHECK(count_of(combined.second, not_applied) == 0);
        }
    }
}

TEST_CASE("Arachne 3D: where the range option is off the route is refused for combined walls as before",
          "[Arachne3D]")
{
    const Items items{with(with(routed, arachne_3d),
        {{"continuous_route", "half_height"}, {"second_internal_perimeter_every_layers", "2"}})};
    const auto off{exported(items, [](ModelObject &object) { set_range(object, 0.6, 1.4, {{"arachne_3d_in_range", "0"}}); })};
    // The layers of the range: 0.6 to 1.4 mm in steps of 0.2 mm.
    REQUIRE(count_of(off.second, refused_text) == 1);
    CHECK(count_of(off.second, "on 4 layer(s), first at height 0.8 mm") == 1);
}

TEST_CASE("Arachne 3D: two objects with a route, one of them of Arachne 3D", "[Arachne3D]")
{
    const Items items{with(routed, {{"continuous_route", "half_height"}, {"second_internal_perimeter_every_layers", "2"},
        {"perimeter_generator", "arachne"}})};
    const auto plate = [&items](const Items &second) {
        auto sliced{std::make_unique<Arachne3DTest::Sliced>()};
        sliced->config = config_of(items);
        Test::init_print(std::vector<TriangleMesh>{RouteTest::Parts::tube(10., 6., 2.), RouteTest::Parts::tube(10., 6., 2.)},
            sliced->print, sliced->model, sliced->config);
        for (const auto &[key, value] : second)
            sliced->model.objects.back()->config.set_deserialize_strict(key, value);
        sliced->print.apply(sliced->model, sliced->config);
        return body_of_gcode(Test::gcode(sliced->print));
    };
    CHECK(plate({{"perimeter_generator", "arachne_3d"}}) == plate({{"second_internal_perimeter_every_layers", "1"}}));
}

TEST_CASE("Arachne 3D: every setting which is not applied is told, and only then", "[Arachne3D]")
{
    // 'Join layers', on by default, tells for its own where it joins nothing (test_joined_layers.cpp).
    const Items items{with(filled, {{"continuous_route", "off"}, {"arachne_3d_join_layers", "0"}})};
    const auto  warnings = [&items](const Items &more, const Change &change = {}) {
        const auto sliced{placed(with(items, more), box(3.), change)};
        Test::gcode(sliced->print);
        return warnings_of(sliced->print);
    };
    const std::vector<std::pair<std::string, Items>> labelled{
        {"'Automatic infill combination'", {{"automatic_infill_combination", "1"}}},
        {"'Combine infill every'", {{"infill_every_layers", "3"}}},
        {"'Combine first internal perimeter every'", {{"first_internal_perimeter_every_layers", "2"}}},
        {"'Combine 2nd and deeper perimeters every'", {{"second_internal_perimeter_every_layers", "2"}}},
        {"'Automatic internal perimeters combination'", {{"automatic_internal_perimeters_combination", "1"}}},
    };
    CHECK(count_of(warnings(arachne_3d), "Arachne 3D") == 0);
    for (const auto &[label, keys] : labelled) {
        CAPTURE(label);
        const std::vector<std::string> told{warnings(with(arachne_3d, keys))};
        CHECK(count_of(told, not_applied) == 1);
        CHECK(count_of(told, label) == 1);
        CHECK(count_of(told, "The setting is unchanged") == 1);
        CHECK(count_of(warnings(with(arachne, keys)), "Arachne 3D") == 0);
        CHECK(count_of(warnings(with(arachne_3d, with(keys, {{"arachne_3d_in_range", "0"}}))), "Arachne 3D") == 0);
    }
    // One line for each cause, with the layers and the first height.
    const std::vector<std::string> told{warnings(with(arachne_3d, {{"infill_every_layers", "2"}}))};
    CHECK(count_of(told, "on 19 layer(s), first at height 0.35 mm") == 1);
    // Sparse infill of no density is not combined anyway.
    CHECK(count_of(warnings(with(arachne_3d, {{"infill_every_layers", "2"}, {"fill_density", "0"}})), "Arachne 3D") == 0);

    // A modifier with the option off which shares a wall.
    const Change      modifier{[](ModelObject &object) { add_modifier(object, {{"arachne_3d_in_range", "0"}}); }};
    const std::string shared{"inner walls are not combined there"};
    CHECK(count_of(warnings(with(arachne_3d, {{"second_internal_perimeter_every_layers", "2"}}), modifier), shared) == 1);
    CHECK(count_of(warnings(arachne_3d, modifier), shared) == 0);
    CHECK(count_of(warnings(with(arachne_3d, {{"infill_every_layers", "2"}}), modifier), shared) == 0);
    CHECK(count_of(warnings(with(arachne, {{"second_internal_perimeter_every_layers", "2"}}), modifier), shared) == 0);
}

TEST_CASE("Arachne 3D: a spiral vase is told whose wall it is", "[Arachne3D]")
{
    const Items vase{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"skirts", "0"}, {"spiral_vase", "1"},
        {"perimeters", "1"}, {"top_solid_layers", "0"}, {"fill_density", "0"}, {"bottom_solid_layers", "3"}};
    const auto warnings = [&vase](const Items &generator) {
        const auto sliced{placed(with(vase, generator), make_cylinder(10., 2.))};
        Test::gcode(sliced->print);
        return warnings_of(sliced->print);
    };
    CHECK(count_of(warnings(arachne_3d), "the wall above the base is the spiral vase's") == 1);
    CHECK(count_of(warnings(arachne_3d), "on 7 layer(s), first at height 0.80 mm") == 1);
    CHECK(count_of(warnings(arachne), "Arachne 3D") == 0);
}

// STEP-12: Arachne 3D makes its perimeters itself; parts and modifiers with walls of their own keep Arachne's lines.

TEST_CASE("Arachne 3D: with parts and modifiers of their own walls, the walls are those of Arachne", "[Arachne3D]")
{
    const Items walls{{"perimeters", "2"}, {"external_perimeters_first", "1"}};
    const std::vector<std::pair<std::string, Change>> changes{
        {"two parts", [&walls](ModelObject &object) { split_in_two_parts(object, walls); }},
        {"a modifier", [&walls](ModelObject &object) { add_modifier(object, walls); }},
    };
    for (const auto &[name, change] : changes) {
        CAPTURE(name);
        const auto made{processed(with(plain, arachne_3d), box(), change)};
        const auto expected{processed(with(plain, arachne), box(), change)};
        CHECK(walls_of(made->print) == walls_of(expected->print));
        CHECK(fills_of(made->print) == fills_of(expected->print));
    }
}


// STEP-13: the table beside the walls, which the next stages read.

namespace {

// The number of stations of the lanes, which of them are one-sided and how far apart two stations are at most.
struct TableCheck
{
    std::size_t lanes{0}, stations{0}, one_sided{0}, with_neighbour{0};
    double      widest_gap{0.};
};

TableCheck check(const Arachne3D::LaneTable &table, TableCheck sum = {})
{
    const std::vector<Arachne3D::Lane> &lanes{table.lanes()};
    for (std::size_t number = 0; number < lanes.size(); ++number) {
        const Arachne3D::Lane &lane{lanes[number]};
        ++sum.lanes;
        sum.stations += lane.stations.size();
        for (std::size_t s = 0; s < lane.stations.size(); ++s) {
            const Arachne3D::Station &station{lane.stations[s]};
            for (const Arachne3D::Beside *beside : {&station.left, &station.right})
                if (*beside) {
                    ++sum.with_neighbour;
                    const Arachne3D::Station &other{lanes.at(beside->lane).stations.at(beside->station)};
                    sum.one_sided += other.left.lane != number && other.right.lane != number;
                }
            const bool last{s + 1 == lane.stations.size()};
            if (!last || lane.closed)
                sum.widest_gap = std::max(sum.widest_gap,
                    unscale<double>((lane.stations[last ? 0 : s + 1].position - station.position).cast<double>().norm()));
        }
    }
    return sum;
}

std::vector<const LayerRegion *> regions_of(const Sliced &sliced, const std::size_t layer)
{
    const LayerRegionPtrs &regions{sliced.object().layers()[layer]->regions()};
    return {regions.begin(), regions.end()};
}

// Stations of the lanes of one layer which `is`.
template<class Is> std::size_t count_stations(const Sliced &sliced, const std::size_t layer, const Is &is)
{
    std::size_t count{0};
    for (const LayerRegion *region : regions_of(sliced, layer))
        for (const Arachne3D::Lane &lane : region->lane_table().lanes())
            count += std::count_if(lane.stations.begin(), lane.stations.end(), is);
    return count;
}

std::string table_text(const Print &print)
{
    std::ostringstream out;
    out << std::setprecision(17);
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            out << "region\n";
            for (const Arachne3D::Lane &lane : region->lane_table().lanes()) {
                out << "lane " << lane.perimeter_index << ' ' << lane.run << ' ' << lane.closed << ' ' << lane.odd << '\n';
                for (const Arachne3D::Station &s : lane.stations)
                    out << s.position.x() << ' ' << s.position.y() << ' ' << s.width << ' ' << s.left.lane << ' '
                        << s.left.station << ' ' << s.right.lane << ' ' << s.right.station << ' ' << s.face
                        << s.past_below << ' ' << s.dead_end << s.single_middle << s.beside_infill << s.beside_top << '\n';
            }
        }
    return out.str();
}

const Items table_items{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "3"}, {"skirts", "0"},
    {"fill_density", "15%"}, {"perimeter_generator", "arachne_3d"}};

TriangleMesh stepped_cone()
{
    TriangleMesh mesh{make_cylinder(10., 1.)};
    TriangleMesh upper{make_cylinder(5., 1.)};
    upper.translate(0.f, 0.f, 1.f);
    mesh.merge(upper);
    return mesh;
}

// A column of 10 x 10 mm with a plate which hangs out past it by `ledge` mm from a height of 1 mm on.
TriangleMesh ledge(const double by)
{
    TriangleMesh mesh{make_cube(10., 10., 1.)};
    TriangleMesh plate{make_cube(10. + by, 10., 1.)};
    plate.translate(0.f, 0.f, 1.f);
    mesh.merge(plate);
    return mesh;
}

} // namespace

TEST_CASE("Arachne 3D table: stations, neighbours and lengths", "[Arachne3D]")
{
    for (const char *spacing : {"0", "1.0"}) {
        std::vector<std::pair<std::string, TriangleMesh>> shapes;
        shapes.emplace_back("ring", ring());
        shapes.emplace_back("box", box());
        shapes.emplace_back("thick ring", RouteTest::Parts::tube(10., 6., 1.2));
        shapes.emplace_back("stepped cone", stepped_cone());
        // With overhang speeds the overhang step builds the walls anew, split where they leave the layer below.
        shapes.emplace_back("ledge", ledge(0.3));
        for (auto &[name, mesh] : shapes) {
            CAPTURE(name, spacing);
            const Items items{with(table_items, {{"arachne_3d_station_spacing", spacing},
                {"enable_dynamic_overhang_speeds", name == "ledge" ? "1" : "0"}})};
            const auto sliced{processed_with_tables(items, std::move(mesh))};
            const double asked{std::string{spacing} == "0" ? 0.4 : 1.0};
            TableCheck   sum;
            std::size_t  entities{0};
            for (std::size_t i = 1; i < sliced->object().layers().size(); ++i)
                for (const LayerRegion *region : regions_of(*sliced, i)) {
                    const Arachne3D::LaneTable &table{region->lane_table()};
                    sum = check(table, sum);
                    std::vector<char> found(table.lanes().size(), 0);
                    std::vector<const ExtrusionEntity *> walls;
                    for (const ExtrusionEntity *island : region->perimeters().entities)
                        for (const ExtrusionEntity *wall : static_cast<const ExtrusionEntityCollection *>(island)->entities)
                            walls.push_back(wall);
                    for (const ExtrusionEntity *wall : walls) {
                        ++entities;
                        const std::optional<std::size_t> lane{table.find(*wall)};
                        CAPTURE(i);
                        REQUIRE(lane);
                        found[*lane] = 1;
                        CHECK_THAT(unscale<double>(table.lanes()[*lane].length()),
                            Catch::Matchers::WithinRel(unscale<double>(wall->length()), 0.001));
                    }
                    CHECK(std::count(found.begin(), found.end(), 0) == 0);
                }
            CHECK(entities > 0);
            CHECK(sum.one_sided == 0);
            CHECK(sum.with_neighbour > sum.stations / 2);
            CHECK(sum.widest_gap <= asked + 1e-3);
            CHECK(sum.widest_gap > 0.5 * asked);
        }
    }
}

TEST_CASE("Arachne 3D table: a slice which did not ask for it keeps none", "[Arachne3D]")
{
    // Nothing in a slice reads the table yet, and it costs memory with the length of all walls.
    const auto sliced{processed(table_items, box())};
    for (const Layer *layer : sliced->object().layers())
        for (const LayerRegion *region : layer->regions())
            CHECK(region->lane_table().empty());
    // Asking for it changes nothing which is printed.
    const auto asked{processed_with_tables(table_items, box())};
    CHECK_FALSE(regions_of(*asked, 1).front()->lane_table().empty());
    CHECK(walls_of(asked->print) == walls_of(sliced->print));
    CHECK(body_of_gcode(Test::gcode(asked->print)) == body_of_gcode(Test::gcode(sliced->print)));
}

TEST_CASE("Arachne 3D table: the first layer and regions where it does not act have none", "[Arachne3D]")
{
    const auto sliced{processed_with_tables(table_items, box())};
    for (const LayerRegion *region : regions_of(*sliced, 0))
        CHECK(region->lane_table().empty());
    CHECK_FALSE(regions_of(*sliced, 1).front()->lane_table().empty());
    const auto off{processed_with_tables(with(table_items, {{"arachne_3d_in_range", "0"}}), box())};
    const auto arachne_print{processed_with_tables(with(table_items, {{"perimeter_generator", "arachne"}}), box())};
    for (const auto *print : {off.get(), arachne_print.get()})
        for (std::size_t i = 0; i < print->object().layers().size(); ++i)
            for (const LayerRegion *region : regions_of(*print, i))
                CHECK(region->lane_table().empty());
}

TEST_CASE("Arachne 3D table: marks", "[Arachne3D]")
{
    SECTION("a ring of 1.3 mm: two faces and one line between them") {
        const auto sliced{processed_with_tables(table_items, ring())};
        const LayerRegion &region{*regions_of(*sliced, 2).front()};
        std::size_t faces{0}, middles{0};
        for (const Arachne3D::Lane &lane : region.lane_table().lanes()) {
            CHECK(lane.closed);
            faces += lane.perimeter_index == 0;
            middles += lane.odd;
        }
        CHECK(faces == 2);
        CHECK(middles == 1);
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.over_air(50.) || s.dead_end; }) == 0);
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.beside_infill; }) == 0);
    }
    SECTION("a box: its innermost lines lie beside the infill, E does not") {
        const auto sliced{processed_with_tables(table_items, box())};
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.beside_infill; }) > 0);
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.face && s.beside_infill; }) == 0);
    }
    SECTION("a wedge ends in dead ends and a middle line") {
        const auto sliced{processed_with_tables(table_items, RouteTest::Parts::prism({{0., 0.}, {20., 0.9}, {0., 1.8}}, 1.2))};
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.dead_end; }) > 0);
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.single_middle; }) > 0);
    }
    SECTION("a ledge is over air as far as continuous_route_max_overhang says") {
        // The first layer of the plate: its outer line's centre lies half its width in from the edge of the plate,
        // that is `by` - 0.21 mm past the column.
        const auto over_air = [](const double by, const double limit) {
            const auto sliced{processed_with_tables(table_items, ledge(by))};
            return count_stations(*sliced, 5,
                [limit](const Arachne3D::Station &s) { return s.over_air(limit) && s.face; });
        };
        // The line is 0.45 mm wide: at 75 % it may lie 0.11 mm past, at 50 % not at all, at 100 % 0.22 mm.
        CHECK(over_air(0.15, 50.) == 0);
        CHECK(over_air(0.28, 50.) > 0);
        CHECK(over_air(0.28, 75.) == 0);
        CHECK(over_air(0.38, 75.) > 0);
        CHECK(over_air(0.38, 100.) == 0);
        CHECK(over_air(0.50, 100.) > 0);
    }
    SECTION("over air means what the route's checks mean") {
        // hangs_past_half() and rests_fully() are the route's rule at 50 % and at 0 %.
        std::size_t walls{0}, past_half{0}, not_fully{0};
        for (const double by : {0.1, 0.15, 0.28, 0.5}) {
            const auto sliced{processed_with_tables(table_items, ledge(by))};
            for (std::size_t i = 1; i < sliced->object().layers().size(); ++i) {
                const Layer &layer{*sliced->object().layers()[i]};
                for (const LayerRegion *region : layer.regions())
                    for (const ExtrusionEntity *island : region->perimeters().entities)
                        for (const ExtrusionEntity *wall : static_cast<const ExtrusionEntityCollection *>(island)->entities) {
                            const auto lane{region->lane_table().find(*wall)};
                            CAPTURE(by, i);
                            REQUIRE(lane);
                            const auto &stations{region->lane_table().lanes()[*lane].stations};
                            const auto  any = [&stations](const double limit) {
                                return std::any_of(stations.begin(), stations.end(),
                                    [limit](const Arachne3D::Station &s) { return s.over_air(limit); });
                            };
                            CHECK(any(50.) == GCode::Routes::hangs_past_half(*wall, layer, 0.));
                            CHECK(any(0.) != GCode::Routes::rests_fully(*wall, layer, 0.));
                            ++walls;
                            past_half += any(50.);
                            not_fully += any(0.);
                        }
            }
        }
        CHECK(past_half > 0);
        CHECK(not_fully > past_half);
        CHECK(walls > not_fully);
    }
    SECTION("beside a top surface") {
        const auto sliced{processed_with_tables(with(table_items, {{"top_one_perimeter_type", "top"}}), stepped_cone())};
        CHECK(count_stations(*sliced, 4, [](const Arachne3D::Station &s) { return s.beside_top; }) > 0);
        CHECK(count_stations(*sliced, 2, [](const Arachne3D::Station &s) { return s.beside_top; }) == 0);
    }
}

TEST_CASE("Arachne 3D table: the same with one thread and with many, and new after a change", "[Arachne3D]")
{
    const Items items{with(table_items, {{"top_one_perimeter_type", "top"}})};
    const auto  text = [&items](const int threads) {
        tbb::global_control control(tbb::global_control::max_allowed_parallelism, threads);
        return table_text(processed_with_tables(items, stepped_cone())->print);
    };
    const std::string one{text(1)};
    REQUIRE(one.size() > 1000);
    CHECK(text(8) == one);

    auto sliced{processed_with_tables(items, box())};
    const std::string before{table_text(sliced->print)};
    const std::string walls{[&sliced] { std::string all; for (const auto &l : walls_of(sliced->print)) all += l; return all; }()};
    const auto set = [&sliced](const char *key, const char *value) {
        sliced->config.set_deserialize_strict(key, value);
        sliced->print.apply(sliced->model, sliced->config);
        sliced->print.process();
    };
    const std::string gcode{body_of_gcode(Test::gcode(sliced->print))};
    REQUIRE(gcode.size() > 1000);
    // Only the table changes with the spacing.
    set("arachne_3d_station_spacing", "1.0");
    CHECK(table_text(sliced->print) != before);
    std::string now;
    for (const auto &l : walls_of(sliced->print))
        now += l;
    CHECK(now == walls);
    CHECK(body_of_gcode(Test::gcode(sliced->print)) == gcode);
    set("arachne_3d_station_spacing", "0");
    CHECK(table_text(sliced->print) == before);
    // No old table stays.
    set("arachne_3d_in_range", "0");
    for (const Layer *layer : sliced->object().layers())
        for (const LayerRegion *region : layer->regions())
            CHECK(region->lane_table().empty());
}

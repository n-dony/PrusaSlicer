// Settings per height range: the object settings which a height range may override
// (design 2026-12-27-settings-per-range).

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <boost/algorithm/string/case_conv.hpp>
#include <boost/filesystem.hpp>

#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/TemperatureSettings.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "route_fixtures.hpp"
#include "test_data.hpp"

using namespace Slic3r;

namespace {

using Items = std::vector<std::pair<std::string, std::string>>;

struct Sliced
{
    Print              print;
    Model              model;
    DynamicPrintConfig config;

    ModelObject       &object() { return *model.objects.front(); }
    const PrintObject &print_object() const { return *print.objects().front(); }
    Print::ApplyStatus apply() { return print.apply(model, config); }
};

std::unique_ptr<Sliced> place(TriangleMesh mesh, const Items &items = {})
{
    auto sliced = std::make_unique<Sliced>();
    sliced->config = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : items)
        sliced->config.set_deserialize_strict(key, value);
    Test::init_print(std::vector<TriangleMesh>{std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    return sliced;
}

// A height range as the GUI makes it (with its layer height) and `items`.
void set_range(Sliced &sliced, const double from, const double to, const Items &items)
{
    ModelConfig &range{sliced.object().layer_config_ranges[{from, to}]};
    range.set_deserialize_strict("layer_height", sliced.config.opt_serialize("layer_height"));
    for (const auto &[key, value] : items)
        range.set_deserialize_strict(key, value);
}

// The object settings which the fork added. A height range offers each of them.
const std::vector<std::string> fork_object_keys{
    "staggered_inner_seams_mode", "internal_seam_offset", "internal_seam_offset_holes",
    "seam_rotation_define_by", "seam_rotation_count", "seam_rotation_step", "seam_rotation_start",
    "seam_rotation_order", "seam_rotation_drift", "seam_rotation_hole_offset", "seam_rotation_sublayers",
    "two_pass_bridge_scope", "external_perimeter_sublayers", "combined_layers_cooling",
    "enable_temperature_offsets", "temperature_offset_layers", "temperature_change_threshold",
    "temperature_wait_for_region_change", "external_perimeter_temperature_offset",
    "first_internal_perimeter_temperature_offset", "second_internal_perimeter_temperature_offset",
    "perimeter_temperature_offset", "infill_temperature_offset", "solid_infill_temperature_offset",
    "top_solid_infill_temperature_offset", "support_material_temperature_offset",
    "support_material_interface_temperature_offset", "bridge_temperature_offset",
    "overhang_perimeter_temperature_offset", "gap_fill_temperature_offset", "ironing_temperature_offset"};

bool contains(const std::vector<std::string> &keys, const std::string &key)
{
    return std::find(keys.begin(), keys.end(), key) != keys.end();
}

} // namespace

TEST_CASE("Range settings: every listed key is an object setting and no fork setting is forgotten",
          "[RangeSettings]")
{
    const std::vector<std::string> &listed{height_range_object_keys()};
    const PrintObjectConfig object_config;
    for (const std::string &key : listed) {
        INFO(key);
        CHECK(object_config.has(key));
        // The menus of an object and a height range sort their settings by this.
        CHECK_FALSE(print_config_def.get(key)->category.empty());
    }
    for (const std::string &key : fork_object_keys) {
        INFO(key);
        CHECK(contains(listed, key));
    }
}

TEST_CASE("Range settings: what the menus of an object, a height range and a part offer", "[RangeSettings]")
{
    const std::vector<std::string> object{fff_settings_keys(SettingsTarget::Object)};
    const std::vector<std::string> range{fff_settings_keys(SettingsTarget::Range)};
    const std::vector<std::string> part{fff_settings_keys(SettingsTarget::Part)};

    for (const std::string &key : PrintRegionConfig{}.keys()) {
        INFO(key);
        CHECK(contains(object, key));
        CHECK(contains(range, key));
        CHECK(contains(part, key));
    }
    for (const std::string &key : PrintObjectConfig{}.keys()) {
        INFO(key);
        CHECK(contains(object, key));
        CHECK(contains(range, key) == contains(height_range_object_keys(), key));
        CHECK_FALSE(contains(part, key));
    }
}

TEST_CASE("Range settings: the entry of a height, and of a layer", "[RangeSettings]")
{
    // A wide slab on a narrow leg, so that supports stand under it up to 10 mm, on a raft.
    TriangleMesh mesh{make_cube(6., 20., 10.)};
    TriangleMesh slab{make_cube(30., 20., 2.)};
    slab.translate(0.f, 0.f, 10.f);
    mesh.merge(slab);
    auto sliced = place(std::move(mesh), {{"raft_layers", "2"}, {"support_material", "1"}});
    // Overlapping ranges and a gap: [0, 2) object, [2, 4) first range, [4, 5) second range, [5, 7) object,
    // [7, 8) third range, then the object. 'brim_width' is an object setting which no range may override.
    set_range(*sliced, 2., 4., {{"brim_width", "7"}});
    set_range(*sliced, 3., 5., {{"brim_width", "8"}});
    set_range(*sliced, 7., 8., {{"brim_width", "9"}});
    sliced->apply();
    sliced->print.process();

    const PrintObject &object{sliced->print_object()};
    const auto entry = [&object](const double z) { return &object.config_at(z); };

    // A height on a border belongs to the range which begins there.
    CHECK(entry(1.999) == entry(0.));
    CHECK(entry(2.) == entry(3.999));
    CHECK(entry(2.) != entry(1.999));
    CHECK(entry(4.) == entry(4.999));
    CHECK(entry(4.) != entry(3.999));
    CHECK(entry(7.) != entry(6.999));
    CHECK(entry(8.) == entry(100.));
    CHECK(entry(8.) != entry(7.999));
    // Below the object, where the raft is: the object's own settings.
    CHECK(entry(-0.1) == &object.config());

    for (const Layer *layer : object.layers()) {
        INFO(layer->slice_z);
        CHECK(&layer->object_config() == entry(float(layer->slice_z)));
        CHECK(layer->object_config().diff(object.config()).empty());
        CHECK(layer->object_config().brim_width.value == 0.);
    }

    // The export holds a support layer as a layer. Its slice_z is not set.
    size_t raft_layers{0};
    size_t in_first_range{0};
    for (const SupportLayer *support : object.support_layers()) {
        const Layer &layer{*support};
        const double middle{layer.print_z - 0.5 * layer.height - object.slicing_parameters().object_print_z_min};
        INFO(middle);
        if (middle < 0.) {
            ++raft_layers;
            CHECK(&layer.object_config() == &object.config());
        } else {
            CHECK(&layer.object_config() == entry(float(middle)));
            if (middle > 2. && middle < 4.) {
                ++in_first_range;
                CHECK(&layer.object_config() == entry(3.));
            }
        }
    }
    CHECK(raft_layers > 0);
    CHECK(in_first_range > 0);

    // A changed value of a setting which no range may override changes nothing.
    set_range(*sliced, 7., 8., {{"brim_width", "4"}});
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_UNCHANGED);
}

TEST_CASE("Range settings: copies of an object with other rotations have their entries", "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 10., 4.));
    ModelInstance *second{sliced->object().add_instance(*sliced->object().instances.front())};
    second->set_offset(second->get_offset() + Vec3d(40., 0., 0.));
    second->set_rotation(Z, 0.5);
    set_range(*sliced, 1., 2., {});
    sliced->apply();

    REQUIRE(sliced->print.objects().size() == 2);
    for (const PrintObject *object : sliced->print.objects()) {
        CHECK(&object->config_at(1.5) != &object->config_at(0.5));
        CHECK(&object->config_at(1.5) != &object->config());
    }
}

TEST_CASE("Range settings: a check gives a range the values it corrected, not the object's", "[RangeSettings]")
{
    DynamicPrintConfig print{DynamicPrintConfig::full_print_config()};
    DynamicPrintConfig object;
    object.set_deserialize_strict("internal_seam_offset", "20%");
    object.set_deserialize_strict("perimeters", "4");
    ModelConfig range;
    range.set_deserialize_strict("fill_density", "100%");
    range.set_deserialize_strict("fill_pattern", "gyroid");

    // What the range has without settings of its own, and what is in force after the check.
    DynamicPrintConfig inherited{print};
    inherited.apply(object);
    DynamicPrintConfig checked{inherited};
    checked.apply(range.get());
    checked.set_deserialize_strict("fill_pattern", "rectilinear");
    checked.set_deserialize_strict("top_solid_layers", "9");

    CHECK(keep_corrected_options(range, checked, inherited));
    CHECK(range.has("top_solid_layers"));
    CHECK_FALSE(range.has("internal_seam_offset"));
    CHECK_FALSE(range.has("perimeters"));
    CHECK(range.keys().size() == 3);
    // Nothing more to add.
    CHECK_FALSE(keep_corrected_options(range, checked, inherited));
}

TEST_CASE("Range settings: the entries follow the settings of the object and of the print", "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 20., 4.));
    set_range(*sliced, 1., 2., {});
    sliced->apply();
    sliced->print.process();

    sliced->object().config.set_deserialize_strict("two_pass_bridge_scope", "bridge_infill_only");
    sliced->apply();
    for (const double z : {0.5, 1.5, 3.})
        CHECK(sliced->print_object().config_at(z).two_pass_bridge_scope.value ==
              TwoPassBridgeScope::BridgeInfillOnly);

    sliced->config.set_deserialize_strict("seam_rotation_count", "7");
    sliced->apply();
    for (const double z : {0.5, 1.5, 3.})
        CHECK(sliced->print_object().config_at(z).seam_rotation_count.value == 7);
}

namespace {

// Two legs with two rungs, each rung a bridge over 20 mm: one at 4 mm, one at 11 mm.
TriangleMesh two_bridges()
{
    TriangleMesh mesh{make_cube(5., 10., 14.)};
    TriangleMesh leg{make_cube(5., 10., 14.)};
    leg.translate(25.f, 0.f, 0.f);
    mesh.merge(leg);
    for (const float z : {4.f, 11.f}) {
        TriangleMesh rung{make_cube(20., 10., 1.)};
        rung.translate(5.f, 0.f, z);
        mesh.merge(rung);
    }
    return mesh;
}

const Items bridge_print{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"fill_density", "0"},
    {"perimeters", "2"}, {"skirts", "0"}};

// Bridge paths of a layer: {printed in two passes, printed in one}.
struct Bridges
{
    size_t two_pass{0};
    size_t single{0};
};

void count_bridges(const ExtrusionEntity &entity, Bridges &out)
{
    const auto count = [&out](const ExtrusionPath &path) {
        if (path.role().is_bridge())
            ++(path.attributes().pass_index.has_value() ? out.two_pass : out.single);
    };
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
        for (const ExtrusionEntity *child : collection->entities)
            count_bridges(*child, out);
    } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        for (const ExtrusionPath &path : loop->paths)
            count(path);
    } else if (const auto *multi_path = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        for (const ExtrusionPath &path : multi_path->paths)
            count(path);
    } else if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
        count(*path);
    }
}

// The bridge paths of the layers with a print height in [from, to): infill and perimeters.
std::pair<Bridges, Bridges> bridges(const PrintObject &object, const double from, const double to)
{
    std::pair<Bridges, Bridges> out;
    for (const Layer *layer : object.layers()) {
        if (layer->print_z < from || layer->print_z >= to)
            continue;
        for (const LayerRegion *region : layer->regions()) {
            count_bridges(region->fills(), out.first);
            count_bridges(region->perimeters(), out.second);
        }
    }
    return out;
}

// The G-code without the date and without the settings at its end.
std::string moves_of(const std::string &gcode)
{
    const size_t begin{gcode.find('\n')};
    const size_t end{gcode.find("; prusaslicer_config = begin")};
    REQUIRE(begin != std::string::npos);
    REQUIRE(end != std::string::npos);
    return gcode.substr(begin, end - begin);
}

// Those of the last export, without those which tell the walls left uncombined (test_combine_report.cpp): a layer
// left over at the top of these cubes is one of them.
std::vector<std::string> warnings_of(Print &print)
{
    std::vector<std::string> out;
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.message.find(" % of the length not combined over layers (") == std::string::npos)
            out.push_back(warning.message);
    return out;
}

std::vector<std::string> export_warnings(Print &print)
{
    Test::gcode(print);
    return warnings_of(print);
}

} // namespace

TEST_CASE("Range settings: two-pass bridges in a height range only", "[RangeSettings]")
{
    const std::string generator = GENERATE("arachne", "classic");
    CAPTURE(generator);
    Items items{bridge_print};
    items.emplace_back("perimeter_generator", generator);
    auto sliced = place(two_bridges(), items);
    set_range(*sliced, 3., 8., {{"two_pass_bridge_scope", "bridge_infill_and_perims"}});
    sliced->apply();
    sliced->print.process();

    const auto [fills_inside, walls_inside] = bridges(sliced->print_object(), 3., 8.);
    CHECK(fills_inside.two_pass > 0);
    CHECK(fills_inside.single == 0);
    CHECK(walls_inside.two_pass > 0);
    CHECK(walls_inside.single == 0);
    const auto [fills_above, walls_above] = bridges(sliced->print_object(), 8., 14.);
    CHECK(fills_above.single > 0);
    CHECK(fills_above.two_pass == 0);
    CHECK(walls_above.two_pass == 0);
}

TEST_CASE("Range settings: a height range switches two-pass bridges off", "[RangeSettings]")
{
    Items items{bridge_print};
    items.emplace_back("two_pass_bridge_scope", "bridge_infill_only");
    auto sliced = place(two_bridges(), items);
    set_range(*sliced, 3., 8., {{"two_pass_bridge_scope", "disabled"}});
    sliced->apply();
    sliced->print.process();

    const Bridges inside{bridges(sliced->print_object(), 3., 8.).first};
    CHECK(inside.single > 0);
    CHECK(inside.two_pass == 0);
    const Bridges above{bridges(sliced->print_object(), 8., 14.).first};
    CHECK(above.two_pass > 0);
    CHECK(above.single == 0);
}

TEST_CASE("Range settings: a changed two-pass value of a height range slices its object again", "[RangeSettings]")
{
    auto sliced = place(two_bridges(), bridge_print);
    set_range(*sliced, 3., 8., {{"two_pass_bridge_scope", "bridge_infill_only"}});
    sliced->apply();
    sliced->print.process();

    const auto redone = [&sliced]() {
        const PrintObject &object{sliced->print_object()};
        CHECK(object.is_step_done(posSlice));
        CHECK_FALSE(object.is_step_done(posPerimeters));
        CHECK_FALSE(object.is_step_done(posInfill));
        sliced->print.process();
    };
    ModelConfig &range{sliced->object().layer_config_ranges[{3., 8.}]};

    range.set_deserialize_strict("two_pass_bridge_scope", "crosshatch_infill_only");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    redone();

    range.set_deserialize_strict("two_pass_bridge_scope", "crosshatch_infill_only");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_UNCHANGED);
    CHECK(sliced->print_object().is_step_done(posInfill));

    // Removed from the range: the object's value is back.
    range.erase("two_pass_bridge_scope");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    CHECK(sliced->print_object().config_at(5.).two_pass_bridge_scope.value == TwoPassBridgeScope::Disabled);
    redone();

    // Added to a range which did not have it.
    range.set_deserialize_strict("two_pass_bridge_scope", "bridge_infill_only");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    redone();

    // The object changes under the range: nothing changes inside it.
    sliced->object().config.set_deserialize_strict("two_pass_bridge_scope", "bridge_infill_only");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    CHECK(sliced->print_object().config_at(5.).two_pass_bridge_scope.value == TwoPassBridgeScope::BridgeInfillOnly);
}

TEST_CASE("Range settings: a height range with the inherited values changes no G-code", "[RangeSettings]")
{
    Items items{bridge_print};
    items.emplace_back("two_pass_bridge_scope", "bridge_infill_and_perims");
    auto plain = place(two_bridges(), items);
    auto ranged = place(two_bridges(), items);
    set_range(*ranged, 3., 8., {{"two_pass_bridge_scope", "bridge_infill_and_perims"}});
    ranged->apply();

    CHECK(moves_of(Test::gcode(plain->print)) == moves_of(Test::gcode(ranged->print)));
}

TEST_CASE("Range settings: a bridge printed in one pass where two were asked for is warned about", "[RangeSettings]")
{
    // Half of 0.1 mm is below the minimum layer height of 0.07 mm.
    Items items{bridge_print};
    items.emplace_back("layer_height", "0.1");

    SECTION("asked by a height range") {
        auto sliced = place(two_bridges(), items);
        set_range(*sliced, 3., 8., {{"two_pass_bridge_scope", "bridge_infill_only"}});
        sliced->apply();
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(Test::contains(warnings.front(), "Two-pass bridges"));
        CHECK(Test::contains(warnings.front(), sliced->object().name + "\n"));
        // The bridge of the rung, and the first solid layer over its hollow middle.
        CHECK(Test::contains(warnings.front(), "on 2 layer(s), first at height 4.10 mm"));
        // Nothing was switched off.
        CHECK(sliced->print_object().config_at(5.).two_pass_bridge_scope.value ==
              TwoPassBridgeScope::BridgeInfillOnly);
    }
    SECTION("asked by the print settings") {
        items.emplace_back("two_pass_bridge_scope", "bridge_infill_only");
        auto sliced = place(two_bridges(), items);
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        // Both rungs, and the top of the legs.
        CHECK(Test::contains(warnings.front(), "on 5 layer(s), first at height 4.10 mm"));
    }
    SECTION("nobody asked") {
        auto sliced = place(two_bridges(), items);
        CHECK(export_warnings(sliced->print).empty());
    }
}

TEST_CASE("Range settings: no two-pass warning where the asked passes are printed", "[RangeSettings]")
{
    // 'Bridge infill only' asks for perimeters in one pass.
    const std::string scope = GENERATE("bridge_infill_only", "bridge_infill_and_perims");
    CAPTURE(scope);
    auto sliced = place(two_bridges(), bridge_print);
    set_range(*sliced, 3., 8., {{"two_pass_bridge_scope", scope}});
    sliced->apply();
    CHECK(export_warnings(sliced->print).empty());
}

TEST_CASE("Range settings: values of height ranges are saved in a project", "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 20., 4.));
    set_range(*sliced, 1., 2., {{"two_pass_bridge_scope", "crosshatch_infill_only"},
                                {"combined_layers_cooling", "top_layer_ceiling"}});

    const boost::filesystem::path file{
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("ranges-%%%%-%%%%.3mf")};
    REQUIRE(store_3mf(file.string().c_str(), &sliced->model, &sliced->config, false));
    DynamicPrintConfig loaded_config;
    Model loaded;
    ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
    boost::optional<Semver> version;
    const bool ok{load_3mf(file.string().c_str(), loaded_config, context, &loaded, false, version)};
    boost::filesystem::remove(file);
    REQUIRE(ok);

    REQUIRE(loaded.objects.size() == 1);
    const t_layer_config_ranges &ranges{loaded.objects.front()->layer_config_ranges};
    REQUIRE(ranges.size() == 1);
    REQUIRE(ranges.begin()->second.has("two_pass_bridge_scope"));
    CHECK(ranges.begin()->second.opt_serialize("two_pass_bridge_scope") == "crosshatch_infill_only");
    REQUIRE(ranges.begin()->second.has("combined_layers_cooling"));
    CHECK(ranges.begin()->second.opt_serialize("combined_layers_cooling") == "top_layer_ceiling");
}

namespace {

// Internal perimeters and infill combined over two layers, short layers which the cooling slows down.
const Items combine_print{{"perimeters", "4"}, {"layer_height", "0.15"}, {"first_layer_height", "0.2"},
    {"first_internal_perimeter_every_layers", "2"}, {"second_internal_perimeter_every_layers", "2"},
    {"infill_every_layers", "2"}, {"slowdown_below_layer_time", "40"}, {"fan_below_layer_time", "60"},
    {"skirts", "0"}};

// The filament says "Top layer sets speed". Given as a number: the test harness holds this filament setting as
// ConfigOptionEnums<T>, which reads numbers only and turns a name into "Whole group time".
const Items filament_top{{"cooling_combine_logic", std::to_string(int(CoolingCombineLogicType::TopLayerCeiling))}};

Items with(const Items &base, const Items &more)
{
    Items out{base};
    out.insert(out.end(), more.begin(), more.end());
    return out;
}

// The G-code of each print height, without the statistics at its end.
std::map<double, std::string> layers_of(const std::string &gcode)
{
    std::map<double, std::string> layers;
    std::istringstream in{gcode};
    double z{0.};
    for (std::string line; std::getline(in, line) && line.rfind("; objects_info", 0) != 0 &&
         line.rfind("; prusaslicer_config = begin", 0) != 0;) {
        if (line.rfind(";Z:", 0) == 0)
            z = std::stod(line.substr(3));
        if (z > 0.)
            layers[z] += line + "\n";
    }
    return layers;
}

// The layers from 'from' to 'to' are those of 'expected', and not those of 'other'.
void check_layers(const std::map<double, std::string> &layers, const std::map<double, std::string> &expected,
                  const std::map<double, std::string> &other, const double from, const double to)
{
    size_t count{0};
    size_t differing{0};
    for (const auto &[z, text] : layers)
        if (z > from && z < to) {
            INFO(z);
            ++count;
            CHECK(text == expected.at(z));
            differing += text != other.at(z);
        }
    CHECK(count > 3);
    CHECK(differing > 0);
}

std::map<double, std::string> sliced_layers(const Items &items)
{
    auto sliced = place(make_cube(20., 20., 6.), items);
    return layers_of(Test::gcode(sliced->print));
}

} // namespace

TEST_CASE("Range settings: cooling of combined layers in a height range", "[RangeSettings]")
{
    // 'other' is a stage between the generator and the cooling buffer, or external perimeter sub-layers.
    const std::string other = GENERATE("none", "pressure equalizer", "sub-layers");
    CAPTURE(other);
    Items print{combine_print};
    if (other == "pressure equalizer")
        print = with(print, {{"max_volumetric_extrusion_rate_slope_positive", "3"},
                             {"max_volumetric_extrusion_rate_slope_negative", "3"}});
    if (other == "sub-layers")
        print = with(print, {{"external_perimeter_sublayers", "2"}});

    const auto group{sliced_layers(print)};
    const auto top{sliced_layers(with(print, filament_top))};

    SECTION("asked by the range") {
        auto sliced = place(make_cube(20., 20., 6.), print);
        set_range(*sliced, 1.5, 4.5, {{"combined_layers_cooling", "top_layer_ceiling"}});
        sliced->apply();
        const auto ranged{layers_of(Test::gcode(sliced->print))};
        check_layers(ranged, top, group, 2., 4.);
        check_layers(ranged, group, top, 0.2, 1.);
        check_layers(ranged, group, top, 5., 6.);
    }
    SECTION("the range overrides the filament") {
        auto sliced = place(make_cube(20., 20., 6.), with(print, filament_top));
        set_range(*sliced, 1.5, 4.5, {{"combined_layers_cooling", "group_time"}});
        sliced->apply();
        const auto ranged{layers_of(Test::gcode(sliced->print))};
        check_layers(ranged, group, top, 2., 4.);
        check_layers(ranged, top, group, 0.2, 1.);
    }
    SECTION("asked by the object, and by the print") {
        auto object = place(make_cube(20., 20., 6.), print);
        object->object().config.set_deserialize_strict("combined_layers_cooling", "top_layer_ceiling");
        object->apply();
        check_layers(layers_of(Test::gcode(object->print)), top, group, 0.2, 6.);
        check_layers(sliced_layers(with(print, {{"combined_layers_cooling", "top_layer_ceiling"}})), top, group,
                     0.2, 6.);
    }
}

TEST_CASE("Range settings: a range with the inherited cooling changes no G-code", "[RangeSettings]")
{
    const std::string filament = GENERATE("group_time", "top_layer_ceiling");
    CAPTURE(filament);
    const Items print{filament == "group_time" ? combine_print : with(combine_print, filament_top)};
    auto plain = place(make_cube(20., 20., 6.), print);
    const std::string expected{moves_of(Test::gcode(plain->print))};

    for (const std::string &value : {std::string{"filament"}, filament}) {
        CAPTURE(value);
        auto ranged = place(make_cube(20., 20., 6.), print);
        set_range(*ranged, 1.5, 4.5, {{"combined_layers_cooling", value}});
        ranged->apply();
        CHECK(moves_of(Test::gcode(ranged->print)) == expected);
    }
}

TEST_CASE("Range settings: a changed cooling value of a height range exports again", "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 20., 6.), combine_print);
    set_range(*sliced, 1.5, 4.5, {{"combined_layers_cooling", "group_time"}});
    sliced->apply();
    Test::gcode(sliced->print);
    REQUIRE(sliced->print.is_step_done(psGCodeExport));

    sliced->object().layer_config_ranges[{1.5, 4.5}].set_deserialize_strict("combined_layers_cooling",
                                                                           "top_layer_ceiling");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    CHECK_FALSE(sliced->print.is_step_done(psGCodeExport));
    CHECK(sliced->print_object().is_step_done(posSlice));
    CHECK(sliced->print_object().is_step_done(posPerimeters));
    CHECK(sliced->print_object().is_step_done(posInfill));
}

TEST_CASE("Range settings: two objects which ask for different cooling of combined layers", "[RangeSettings]")
{
    const std::string sequential = GENERATE("0", "1");
    CAPTURE(sequential);
    Items print{with(combine_print, {{"complete_objects", sequential}})};
    auto sliced = std::make_unique<Sliced>();
    sliced->config = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : print)
        sliced->config.set_deserialize_strict(key, value);
    Test::init_print(std::vector<TriangleMesh>{make_cube(20., 20., 3.), make_cube(20., 20., 3.)}, sliced->print,
                     sliced->model, sliced->config);
    ModelObject &first{*sliced->model.objects[0]};
    ModelObject &second{*sliced->model.objects[1]};
    first.name  = "asks for the top layer";
    second.name = "asks for the group";
    first.config.set_deserialize_strict("combined_layers_cooling", "top_layer_ceiling");
    second.config.set_deserialize_strict("combined_layers_cooling", "group_time");
    sliced->apply();

    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    if (sequential == "1") {
        // Each object prints alone.
        CHECK(warnings.empty());
    } else {
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "asks for the group\n"));
        CHECK(Test::contains(warnings.front(), "Cooling of combined layers"));
    }
}

TEST_CASE("Range settings: a combined group across a range border", "[RangeSettings]")
{
    const Items print{with(combine_print, {{"combined_layers_cooling", "top_layer_ceiling"}})};

    SECTION("one layer asks for the group time among layers which ask for the top layer") {
        auto sliced = place(make_cube(20., 20., 6.), print);
        // Only the layer from 1.55 to 1.7 mm.
        set_range(*sliced, 1.55, 1.7, {{"combined_layers_cooling", "group_time"}});
        sliced->apply();
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "on 1 layer(s), first at height 1.70 mm"));
    }
    SECTION("all layers ask for the same") {
        auto sliced = place(make_cube(20., 20., 6.), print);
        set_range(*sliced, 0., 6., {{"combined_layers_cooling", "group_time"}});
        sliced->apply();
        CHECK(export_warnings(sliced->print).empty());
    }
}

TEST_CASE("Range settings: the menu groups of an object and a height range", "[RangeSettings]")
{
    // Two spellings of a group name make two groups.
    std::map<std::string, std::set<std::string>> spellings;
    for (const std::string &key : fff_settings_keys(SettingsTarget::Object)) {
        const std::string &category{print_config_def.get(key)->category};
        if (!category.empty())
            spellings[boost::algorithm::to_lower_copy(category)].insert(category);
    }
    for (const auto &[name, written] : spellings) {
        INFO(name);
        CHECK(written.size() == 1);
    }

    // The accelerations of the internal perimeters are offered, each under a name of its own.
    for (const std::string which : {"first", "second"}) {
        CAPTURE(which);
        const ConfigOptionDef &acceleration{*print_config_def.get(which + "_internal_perimeter_acceleration")};
        const ConfigOptionDef &speed{*print_config_def.get(which + "_internal_perimeter_speed")};
        const auto shown = [](const ConfigOptionDef &def) { return def.full_label.empty() ? def.label : def.full_label; };
        CHECK(acceleration.category == "Speed");
        CHECK(speed.category == "Speed");
        CHECK(shown(acceleration) != shown(speed));
    }
}

TEST_CASE("Range settings: a setting added to a height range starts with the object's value", "[RangeSettings]")
{
    DynamicPrintConfig print{DynamicPrintConfig::full_print_config()};
    print.set_deserialize_strict("perimeters", "3");
    ModelConfig object;
    object.set_deserialize_strict("perimeters", "5");

    CHECK(range_start_value("perimeters", object, print)->getInt() == 5);
    // The object has none of its own: the print's.
    CHECK(range_start_value("top_solid_layers", object, print)->getInt() == print.opt_int("top_solid_layers"));
}

namespace {

// Relative E: what is extruded inside a height range would else change every E value above it.
const Items sublayer_print{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "3"},
    {"perimeter_generator", "arachne"}, {"skirts", "0"}, {"cooling", "0"}, {"use_relative_e_distances", "1"}};

// Every layer prints its external perimeter in the number of passes `expected` gives for its middle.
void check_passes(const PrintObject &object, const std::function<unsigned(double)> &expected)
{
    for (const Layer *layer : object.layers()) {
        if (layer == object.layers().front())
            continue;
        INFO(layer->slice_z);
        const unsigned passes{expected(layer->slice_z)};
        CHECK(layer->external_resolution() == passes);
        for (const LayerRegion *region : layer->regions())
            CHECK(region->external_sub_passes().size() == (passes > 1 ? passes - 1 : 0));
    }
}

std::map<double, std::string> sublayer_layers(const Items &items)
{
    auto sliced = place(make_cube(20., 20., 6.), items);
    return layers_of(Test::gcode(sliced->print));
}

// The layers with a print height in (from, to] are those of `expected`.
void check_same_layers(const std::map<double, std::string> &layers, const std::map<double, std::string> &expected,
                       const double from, const double to)
{
    size_t count{0};
    for (const auto &[z, text] : layers)
        if (z > from + 1e-3 && z < to + 1e-3) {
            INFO(z);
            ++count;
            const auto other{expected.find(z)};
            REQUIRE(other != expected.end());
            CHECK(text == other->second);
        }
    CHECK(count > 3);
}

} // namespace

TEST_CASE("Range settings: external perimeter sub-layers in a height range only", "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 20., 6.), sublayer_print);
    set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", "2"}});
    sliced->apply();
    const auto ranged{layers_of(Test::gcode(sliced->print))};
    check_passes(sliced->print_object(), [](const double z) { return z > 2. && z < 4. ? 2u : 1u; });

    // Outside the range as without it, inside as with sub-layers everywhere. The layer at a border starts where
    // the layer below ended, which differs.
    const auto plain{sublayer_layers(sublayer_print)};
    const auto all{sublayer_layers(with(sublayer_print, {{"external_perimeter_sublayers", "2"}}))};
    check_same_layers(ranged, plain, 0., 2.);
    check_same_layers(ranged, plain, 4.2, 6.);
    check_same_layers(ranged, all, 2.2, 4.);
}

TEST_CASE("Range settings: a height range switches external perimeter sub-layers off", "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 20., 6.), with(sublayer_print, {{"external_perimeter_sublayers", "2"}}));
    set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", "1"}});
    sliced->apply();
    sliced->print.process();
    check_passes(sliced->print_object(), [](const double z) { return z > 2. && z < 4. ? 1u : 2u; });
}

TEST_CASE("Range settings: a height range with the inherited sub-layers changes no G-code", "[RangeSettings]")
{
    const Items print{with(sublayer_print, {{"external_perimeter_sublayers", "2"}})};
    auto plain = place(make_cube(20., 20., 6.), print);
    auto ranged = place(make_cube(20., 20., 6.), print);
    set_range(*ranged, 2., 4., {{"external_perimeter_sublayers", "2"}});
    ranged->apply();
    CHECK(moves_of(Test::gcode(plain->print)) == moves_of(Test::gcode(ranged->print)));
}

TEST_CASE("Range settings: a changed number of sub-layers of a height range slices its object again",
          "[RangeSettings]")
{
    auto sliced = place(make_cube(20., 20., 6.), sublayer_print);
    set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", "1"}});
    sliced->apply();
    sliced->print.process();
    ModelConfig &range{sliced->object().layer_config_ranges[{2., 4.}]};
    const auto redone = [&sliced]() {
        CHECK_FALSE(sliced->print_object().is_step_done(posSlice));
        sliced->print.process();
    };

    range.set_deserialize_strict("external_perimeter_sublayers", "2");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    redone();
    check_passes(sliced->print_object(), [](const double z) { return z > 2. && z < 4. ? 2u : 1u; });

    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_UNCHANGED);

    range.erase("external_perimeter_sublayers");
    CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
    redone();
    check_passes(sliced->print_object(), [](const double) { return 1u; });
}

TEST_CASE("Range settings: sub-layers of a height range follow the minimum layer height and the perimeter extruder",
          "[RangeSettings]")
{
    const std::string key = GENERATE("min_layer_height", "perimeter_extruder");
    const bool asked = GENERATE(false, true);
    CAPTURE(key, asked);
    auto sliced = place(make_cube(20., 20., 6.), with(sublayer_print, {{"nozzle_diameter", "0.4,0.4"}}));
    set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", asked ? "2" : "1"}});
    sliced->apply();
    sliced->print.process();

    sliced->config.set_deserialize_strict(key, key == "min_layer_height" ? "0.15,0.15" : "2");
    sliced->apply();
    // The number of passes depends on it; without sub-layers the slices stay.
    CHECK(sliced->print_object().is_step_done(posSlice) == !asked);
}

TEST_CASE("Range settings: sub-layers asked by a height range are refused as those of the print", "[RangeSettings]")
{
    const std::string cause = GENERATE("classic", "spiral vase", "two extruders", "above the object", "none");
    CAPTURE(cause);
    Items items{sublayer_print};
    if (cause == "classic" || cause == "above the object")
        items.emplace_back("perimeter_generator", "classic");
    if (cause == "spiral vase")
        items = with(items, {{"spiral_vase", "1"}, {"perimeters", "1"}, {"top_solid_layers", "0"},
                             {"fill_density", "0"}});
    if (cause == "two extruders")
        items = with(items, {{"nozzle_diameter", "0.4,0.4"}, {"infill_extruder", "2"}});
    auto sliced = place(make_cube(20., 20., 6.), items);
    if (cause == "above the object")
        set_range(*sliced, 6., 9., {{"external_perimeter_sublayers", "2"}});
    else
        set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", "2"}});
    sliced->apply();
    const std::string error{sliced->print.validate()};
    INFO(error);
    if (cause == "none" || cause == "above the object")
        CHECK(error.empty());
    else
        CHECK(Test::contains(error, "External perimeter sub-layers"));
}

TEST_CASE("Range settings: an external perimeter printed in fewer passes than asked is warned about",
          "[RangeSettings]")
{
    SECTION("the layers are too thin, asked by a height range") {
        // Half of 0.1 mm is below the minimum layer height of 0.07 mm.
        auto sliced = place(make_cube(20., 20., 6.), with(sublayer_print, {{"layer_height", "0.1"}}));
        set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", "2"}});
        sliced->apply();
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(Test::contains(warnings.front(), "External perimeter sub-layers"));
        CHECK(Test::contains(warnings.front(), sliced->object().name + "\n"));
        CHECK(Test::contains(warnings.front(), "on 20 layer(s), first at height 2.10 mm"));
        // Nothing was switched off.
        CHECK(sliced->print_object().config_at(3.).external_perimeter_sublayers.value == 2);
    }
    SECTION("fewer passes than asked, the layers being thick enough for some") {
        auto sliced = place(make_cube(20., 20., 6.), with(sublayer_print, {{"external_perimeter_sublayers", "3"}}));
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        // Every layer above the first: the first is never split.
        CHECK(Test::contains(warnings.front(), "on 29 layer(s), first at height 0.40 mm"));
    }
    SECTION("walls of regions which share them") {
        auto sliced = place(make_cube(20., 20., 6.), sublayer_print);
        set_range(*sliced, 2., 4., {{"external_perimeter_sublayers", "2"}});
        // Half of the cube with fuzzy skin: its walls are made together with those of the other half.
        ModelVolume *modifier{sliced->object().add_volume(TriangleMesh{make_cube(10., 20., 6.)})};
        modifier->set_type(ModelVolumeType::PARAMETER_MODIFIER);
        modifier->translate(Vec3d{-5., 0., 0.});
        modifier->config.set_deserialize_strict("fuzzy_skin", "external");
        sliced->apply();
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(Test::contains(warnings.front(), "External perimeter sub-layers"));
        CHECK(Test::contains(warnings.front(), "on 10 layer(s), first at height 2.20 mm"));
    }
    SECTION("asked and printed") {
        auto sliced = place(make_cube(20., 20., 6.), with(sublayer_print, {{"external_perimeter_sublayers", "2"}}));
        CHECK(export_warnings(sliced->print).empty());
    }
    SECTION("asked for no external perimeter") {
        auto sliced = place(make_cube(20., 20., 6.), with(sublayer_print,
            {{"external_perimeter_sublayers", "3"}, {"perimeters", "0"}, {"top_solid_layers", "0"},
             {"bottom_solid_layers", "0"}}));
        CHECK(export_warnings(sliced->print).empty());
    }
}

namespace {

// A cylinder of 10 mm radius, 40 layers. Relative E and no cooling: a layer then depends on its own lines only.
const Items seam_print{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "3"},
    {"fill_density", "0"}, {"top_solid_layers", "0"}, {"skirts", "0"}, {"cooling", "0"},
    {"use_relative_e_distances", "1"}};

std::unique_ptr<Sliced> place_seamed(const Items &items)
{
    return place(make_cylinder(10., 8.), with(seam_print, items));
}

std::map<double, std::string> seamed_layers(const Items &items)
{
    auto sliced = place_seamed(items);
    return layers_of(Test::gcode(sliced->print));
}

// The layers with a print height in (from, to] which are not those of `other`.
size_t differing_layers(const std::map<double, std::string> &layers, const std::map<double, std::string> &other,
                        const double from, const double to)
{
    size_t count{0};
    for (const auto &[z, text] : layers)
        if (z > from + 1e-3 && z < to + 1e-3) {
            const auto found{other.find(z)};
            count += found == other.end() || found->second != text;
        }
    return count;
}

// A print with `print` items and `range` items from 3 to 5 mm: inside the range the layers are those of a print
// with the range's values everywhere, outside those of the print without the range. The layer at a border starts
// where the layer below ended, which differs. `position` decides what can be compared: a seam chosen from the
// nozzle position depends on all layers before.
void check_seam_range(const std::string &position, const Items &print, const Items &range)
{
    const Items outside_items{with(print, {{"seam_position", position}})};
    const Items inside_items{with(outside_items, range)};

    auto sliced = place_seamed(outside_items);
    set_range(*sliced, 3., 5., range);
    sliced->apply();
    const auto ranged{layers_of(Test::gcode(sliced->print))};
    const auto outside{seamed_layers(outside_items)};
    const auto inside{seamed_layers(inside_items)};

    REQUIRE(differing_layers(inside, outside, 3.4, 5.) > 0);
    check_same_layers(ranged, outside, 0.2, 3.);
    CHECK(differing_layers(ranged, outside, 3.4, 5.) > 0);
    // With 'Nearest' the seam is held from layer to layer where the offset is on, else it follows the nozzle:
    // only the former does not depend on the layers below.
    const bool held{position != "nearest" ||
        std::any_of(range.begin(), range.end(), [](const auto &item) {
            return item.first == "internal_seam_offset" && item.second != "0";
        })};
    if (held)
        check_same_layers(ranged, inside, 3.4, 5.);
    if (position != "nearest")
        check_same_layers(ranged, outside, 5.4, 8.);
}

} // namespace

TEST_CASE("Range settings: the internal seam offset in a height range only", "[RangeSettings][Seams]")
{
    const std::string position = GENERATE("aligned", "rear", "random", "rotating", "nearest");
    CAPTURE(position);
    check_seam_range(position, {{"internal_seam_offset", "0"}}, {{"internal_seam_offset", "20%"}});
}

TEST_CASE("Range settings: the internal seam offset off in a height range only", "[RangeSettings][Seams]")
{
    const std::string position = GENERATE("aligned", "rear", "random", "rotating", "nearest");
    CAPTURE(position);
    check_seam_range(position, {{"internal_seam_offset", "20%"}}, {{"internal_seam_offset", "0"}});
}

TEST_CASE("Range settings: the staggered inner seams mode of a height range", "[RangeSettings][Seams]")
{
    const std::string position = GENERATE("aligned", "rear", "nearest");
    CAPTURE(position);
    check_seam_range(position, {{"staggered_inner_seams", "1"}, {"staggered_inner_seams_mode", "depth"}},
                     {{"staggered_inner_seams_mode", "half_loop"}});
}

TEST_CASE("Range settings: the rotating seam numbers of a height range", "[RangeSettings][Seams]")
{
    const std::string what = GENERATE("count", "start", "order", "degrees", "drift", "scarf");
    CAPTURE(what);
    Items print;
    Items range;
    if (what == "count")
        range = {{"seam_rotation_count", "3"}};
    else if (what == "start")
        range = {{"seam_rotation_start", "45"}};
    else if (what == "order")
        range = {{"seam_rotation_order", "sequential"}};
    else if (what == "degrees")
        range = {{"seam_rotation_define_by", "degrees"}, {"seam_rotation_step", "50"}};
    else if (what == "drift")
        range = {{"seam_rotation_drift", "7"}};
    else {
        // A scarf longer than half the smallest seam gap is left out: with 2 positions there is room, with 12
        // there is none.
        print = {{"scarf_seam_placement", "everywhere"}, {"scarf_seam_only_on_smooth", "0"},
                 {"scarf_seam_length", "5"}, {"seam_rotation_count", "2"}};
        range = {{"seam_rotation_count", "12"}};
    }
    check_seam_range("rotating", print, range);
}

TEST_CASE("Range settings: the holes choice of the internal seam offset in a height range", "[RangeSettings][Seams]")
{
    const std::string position = GENERATE("aligned", "rotating");
    CAPTURE(position);
    // A tube with a thin wall: the holes choice places the seam of the hole's external perimeter.
    const auto tube = [](const Items &items) {
        auto sliced = std::make_unique<Sliced>();
        sliced->config = DynamicPrintConfig::full_print_config();
        for (const auto &[key, value] : items)
            sliced->config.set_deserialize_strict(key, value);
        TriangleMesh mesh{make_cylinder(10., 8.)};
        indexed_triangle_set hole{make_cylinder(8.3, 8.).its};
        for (stl_triangle_vertex_indices &face : hole.indices)
            std::swap(face[0], face[1]);
        its_merge(mesh.its, hole);
        Test::init_print(std::vector<TriangleMesh>{mesh}, sliced->print, sliced->model, sliced->config);
        return sliced;
    };
    const Items outside_items{with(seam_print, {{"seam_position", position}, {"internal_seam_offset", "20%"},
                                                {"internal_seam_offset_holes", "alternate"}})};
    const Items inside_items{with(outside_items, {{"internal_seam_offset_holes", "opposite"}})};
    auto ranged = tube(outside_items);
    set_range(*ranged, 3., 5., {{"internal_seam_offset_holes", "opposite"}});
    ranged->apply();
    const auto layers{layers_of(Test::gcode(ranged->print))};
    const auto outside{layers_of(Test::gcode(tube(outside_items)->print))};
    const auto inside{layers_of(Test::gcode(tube(inside_items)->print))};
    REQUIRE(differing_layers(inside, outside, 3.4, 5.) > 0);
    check_same_layers(layers, outside, 0.2, 3.);
    check_same_layers(layers, inside, 3.4, 5.);
    check_same_layers(layers, outside, 5.4, 8.);
}

TEST_CASE("Range settings: external sub-passes of the rotating seam in a height range", "[RangeSettings][Seams]")
{
    // One seam position per loop or per combine group of the sub-layers, in the range only.
    const Items items{{"seam_position", "rotating"}, {"external_perimeter_sublayers", "2"},
                      {"seam_rotation_sublayers", "group"}};
    auto sliced = place_seamed(items);
    set_range(*sliced, 3., 5., {{"seam_rotation_sublayers", "loop"}});
    sliced->apply();
    const auto ranged{layers_of(Test::gcode(sliced->print))};
    const auto group{seamed_layers(items)};
    const auto loop{seamed_layers(with(items, {{"seam_rotation_sublayers", "loop"}}))};
    REQUIRE(differing_layers(loop, group, 3.4, 5.) > 0);
    check_same_layers(ranged, group, 0.2, 3.);
    CHECK(differing_layers(ranged, group, 3.4, 5.) > 0);
    // In 'Loop' mode every external pass counts, so the range shifts the count of all layers above it: unlike
    // those below, they are not as without the range.
    CHECK(differing_layers(ranged, group, 5.4, 8.) > 0);
}

TEST_CASE("Range settings: a height range with the inherited seam values changes no G-code",
          "[RangeSettings][Seams]")
{
    const std::string position = GENERATE("aligned", "rotating", "nearest");
    CAPTURE(position);
    const Items seams{{"internal_seam_offset", "20%"}, {"internal_seam_offset_holes", "same"},
        {"staggered_inner_seams_mode", "half_loop"}, {"seam_rotation_count", "5"}, {"seam_rotation_drift", "3"},
        {"seam_rotation_define_by", "count"}, {"seam_rotation_step", "50"}, {"seam_rotation_start", "10"},
        {"seam_rotation_order", "sequential"}, {"seam_rotation_hole_offset", "same"},
        {"seam_rotation_sublayers", "loop"}};
    const Items print{with(seams, {{"seam_position", position}, {"staggered_inner_seams", "1"}})};
    auto plain = place_seamed(print);
    auto ranged = place_seamed(print);
    set_range(*ranged, 3., 5., seams);
    ranged->apply();
    CHECK(moves_of(Test::gcode(plain->print)) == moves_of(Test::gcode(ranged->print)));
}

TEST_CASE("Range settings: a changed seam value of a height range exports again", "[RangeSettings][Seams]")
{
    auto sliced = place_seamed({{"seam_position", "rotating"}});
    set_range(*sliced, 3., 5., {});
    sliced->apply();
    const auto exports_again = [&sliced]() {
        CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
        CHECK_FALSE(sliced->print.is_step_done(psGCodeExport));
        CHECK(sliced->print_object().is_step_done(posSlice));
        CHECK(sliced->print_object().is_step_done(posPerimeters));
        CHECK(sliced->print_object().is_step_done(posInfill));
        Test::gcode(sliced->print);
    };
    Test::gcode(sliced->print);
    ModelConfig &range{sliced->object().layer_config_ranges[{3., 5.}]};

    for (const auto &[key, value] : Items{{"internal_seam_offset", "20%"}, {"internal_seam_offset_holes", "same"},
             {"staggered_inner_seams_mode", "half_loop"}, {"seam_rotation_count", "7"}}) {
        CAPTURE(key);
        range.set_deserialize_strict(key, value);
        exports_again();
        CHECK(sliced->apply() == PrintBase::APPLY_STATUS_UNCHANGED);
        range.erase(key);
        exports_again();
    }
    // A value equal to the inherited one changes no G-code, but the warnings ask what a range sets.
    range.set_deserialize_strict("seam_rotation_count", "4");
    exports_again();
}

TEST_CASE("Range settings: an internal seam offset of 100% or more of a height range is refused",
          "[RangeSettings][Seams]")
{
    for (const std::string value : {"99%", "100%", "150%"}) {
        CAPTURE(value);
        auto sliced = place_seamed({});
        set_range(*sliced, 3., 5., {{"internal_seam_offset", value}});
        sliced->apply();
        const std::string error{sliced->print.validate()};
        INFO(error);
        CHECK(Test::contains(error, "Internal seam offset") == (value != "99%"));
    }
}

TEST_CASE("Range settings: rotating seam numbers without the Rotating seam are warned about",
          "[RangeSettings][Seams]")
{
    const std::string where = GENERATE("range", "object", "print", "rotating");
    CAPTURE(where);
    auto sliced = place_seamed({{"seam_position", where == "rotating" ? "rotating" : "aligned"},
                                {"seam_rotation_count", where == "print" ? "7" : "4"}});
    set_range(*sliced, 3., 5., {});
    if (where == "range" || where == "rotating")
        sliced->object().layer_config_ranges[{3., 5.}].set_deserialize_strict("seam_rotation_count", "7");
    if (where == "object")
        sliced->object().config.set_deserialize_strict("seam_rotation_drift", "5");
    sliced->apply();
    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    if (where == "print" || where == "rotating") {
        CHECK(warnings.empty());
        return;
    }
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(Test::contains(warnings.front(), sliced->object().name + "\n"));
    CHECK(Test::contains(warnings.front(), "Rotating"));
    CHECK(Test::contains(warnings.front(), where == "range" ? "on 10 layer(s), first at height 3.20 mm" :
                                                              "on 40 layer(s), first at height 0.20 mm"));
}

namespace {

// Two cubes of 3 mm: the print settings and, for each, its own.
std::unique_ptr<Sliced> place_two(const Items &print, const Items &first, const Items &second)
{
    auto sliced = std::make_unique<Sliced>();
    sliced->config = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : print)
        sliced->config.set_deserialize_strict(key, value);
    Test::init_print(std::vector<TriangleMesh>{make_cube(20., 20., 3.), make_cube(20., 20., 3.)}, sliced->print,
                     sliced->model, sliced->config);
    for (size_t i = 0; i < 2; ++i) {
        ModelObject &object{*sliced->model.objects[i]};
        object.name = i == 0 ? "first" : "second";
        for (const auto &[key, value] : i == 0 ? first : second)
            object.config.set_deserialize_strict(key, value);
    }
    sliced->apply();
    return sliced;
}

// An object which combines nothing, whatever the print says.
const Items uncombined{{"first_internal_perimeter_every_layers", "1"},
    {"second_internal_perimeter_every_layers", "1"}, {"infill_every_layers", "1"}};

} // namespace

// Review 045, finding 01: the buffer is flushed at each layer beside an object which does not combine.
TEST_CASE("Range settings: a chosen cooling without effect beside an object which does not combine",
          "[RangeSettings]")
{
    const std::string choice = GENERATE("top_layer_ceiling", "group_time", "filament");
    const std::string sequential = GENERATE("0", "1");
    CAPTURE(choice, sequential);
    auto sliced = place_two(with(combine_print, {{"complete_objects", sequential}}),
                            {{"combined_layers_cooling", choice}}, uncombined);
    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    // Each object prints alone in sequential mode, and nothing is asked with the filament's choice.
    if (choice == "filament" || sequential == "1") {
        CHECK(warnings.empty());
        return;
    }
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(Test::contains(warnings.front(), "first\n"));
    CHECK(Test::contains(warnings.front(), "Cooling of combined layers"));
    CHECK(Test::contains(warnings.front(), "has no effect on 9 layer(s), first at height 0.35 mm"));
}

TEST_CASE("Range settings: a chosen cooling of one combined object is not warned about", "[RangeSettings]")
{
    // Internal perimeters over two layers, infill over three: the groups end at different layers.
    const std::string infill = GENERATE("2", "3");
    CAPTURE(infill);
    auto sliced = place(make_cube(20., 20., 6.), with(combine_print, {{"infill_every_layers", infill},
        {"combined_layers_cooling", "top_layer_ceiling"}}));
    CHECK(export_warnings(sliced->print).empty());
}

// Review 045, finding 02: the filament's value is nobody's choice of an object or range.
TEST_CASE("Range settings: no cooling warning where nobody chose the group time", "[RangeSettings]")
{
    SECTION("a range which asks for the top layer, its border inside a combined group") {
        auto sliced = place(make_cube(20., 20., 6.), combine_print);
        set_range(*sliced, 1.55, 1.7, {{"combined_layers_cooling", "top_layer_ceiling"}});
        sliced->apply();
        CHECK(export_warnings(sliced->print).empty());
    }
    SECTION("an object which asks for the top layer beside one which inherits") {
        auto sliced = place_two(combine_print, {{"combined_layers_cooling", "top_layer_ceiling"}}, {});
        CHECK(export_warnings(sliced->print).empty());
    }
    SECTION("the filament asks for the top layer and a range for the group time") {
        auto sliced = place(make_cube(20., 20., 6.), with(combine_print, filament_top));
        set_range(*sliced, 1.55, 1.7, {{"combined_layers_cooling", "group_time"}});
        sliced->apply();
        const std::vector<std::string> warnings{export_warnings(sliced->print)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "'Whole group time' gives way"));
    }
}

// Review 045, finding 03: the requests pass through the spiral vase stage. A vase print combines no perimeters.
// Its sparse infill is combined where an object sets an infill, which the checks of the print settings do not see.
TEST_CASE("Range settings: the cooling of combined layers passes through the spiral vase stage", "[RangeSettings]")
{
    const std::string sequential = GENERATE("0", "1");
    CAPTURE(sequential);
    // The layers are short: with the usual minimum speed both choices would end there.
    const Items print{with(combine_print, {{"spiral_vase", "1"}, {"perimeters", "1"}, {"top_solid_layers", "0"},
        {"fill_density", "0"}, {"min_print_speed", "1"}, {"complete_objects", sequential}})};
    const auto layers = [&print](const Items &more, const std::string &on_object) {
        auto sliced = place(make_cube(20., 20., 3.), with(print, more));
        sliced->object().config.set_deserialize_strict("fill_density", "20%");
        if (!on_object.empty())
            sliced->object().config.set_deserialize_strict("combined_layers_cooling", on_object);
        sliced->apply();
        return layers_of(Test::gcode(sliced->print));
    };
    const auto group{layers({}, "")};
    const auto top{layers(filament_top, "")};
    check_layers(layers({}, "top_layer_ceiling"), top, group, 0.2, 3.);
}

// Review 045, finding 04: at a range border, and between two objects, the cooling is that of the top layer.
TEST_CASE("Range settings: where two cooling choices meet the layers are cooled as for the top layer",
          "[RangeSettings]")
{
    SECTION("a combined group across a range border") {
        const Items print{with(combine_print, {{"combined_layers_cooling", "top_layer_ceiling"}})};
        auto sliced = place(make_cube(20., 20., 6.), print);
        set_range(*sliced, 1.55, 1.7, {{"combined_layers_cooling", "group_time"}});
        sliced->apply();
        const auto ranged{layers_of(Test::gcode(sliced->print))};
        const auto top{sliced_layers(print)};
        check_layers(ranged, top, sliced_layers(combine_print), 0.2, 6.);
        CHECK(ranged.size() == top.size());
    }
    SECTION("two objects") {
        const auto layers = [](const std::string &first, const std::string &second) {
            auto sliced = place_two(combine_print, {{"combined_layers_cooling", first}},
                                    {{"combined_layers_cooling", second}});
            return layers_of(Test::gcode(sliced->print));
        };
        const auto top{layers("top_layer_ceiling", "top_layer_ceiling")};
        check_layers(layers("top_layer_ceiling", "group_time"), top, layers("group_time", "group_time"), 0.2, 3.);
    }
}

// ---- Cooling of combined layers 'Each layer on its own': no grouping, every layer on its own ----

namespace {

// combine_print with a minimum print speed low enough for one layer alone to reach the minimum layer time.
const Items alone_print{with(combine_print, {{"min_print_speed", "1"}})};

// The seconds which the moves of each print height take at their feedrates: what the cooling buffer lengthens
// to the minimum layer time.
std::map<double, double> seconds_of_layers(const std::string &gcode)
{
    std::map<double, double> seconds;
    double                   z{0.};
    GCodeReader              parser;
    parser.parse_buffer(gcode, [&](GCodeReader &reader, const GCodeReader::GCodeLine &line) {
        if (line.raw().rfind(";Z:", 0) == 0)
            z = std::stod(line.raw().substr(3));
        if (z == 0. || !(line.cmd_is("G0") || line.cmd_is("G1")))
            return;
        double length{std::sqrt(sqr(double(line.dist_X(reader))) + sqr(double(line.dist_Y(reader))) +
                                sqr(double(line.dist_Z(reader))))};
        if (length == 0.)
            length = std::abs(line.dist_E(reader));
        if (const double feedrate{line.new_F(reader)}; feedrate > 0.)
            seconds[z] += length / feedrate * 60.;
    });
    return seconds;
}

// The layers above the first and between 'from' and 'to' which take less than the minimum layer time of 40 s.
size_t short_layers(const std::map<double, double> &seconds, const double from = 0.2, const double to = 100.)
{
    return std::count_if(seconds.begin(), seconds.end(), [from, to](const auto &layer) {
        return layer.first > from + EPSILON && layer.first < to - EPSILON && layer.second < 39.;
    });
}

const std::string each_layer_of_filament{std::to_string(int(CoolingCombineLogicType::EachLayer))};

} // namespace

TEST_CASE("Range settings: the choices of the cooling of combined layers", "[RangeSettings]")
{
    DynamicPrintConfig config;
    for (const std::string name : {"group_time", "top_layer_ceiling", "each_layer"}) {
        config.set_deserialize_strict("cooling_combine_logic", name);
        CHECK(config.opt_serialize("cooling_combine_logic") == name);
    }
    for (const std::string name : {"filament", "group_time", "top_layer_ceiling", "each_layer"}) {
        config.set_deserialize_strict("combined_layers_cooling", name);
        CHECK(config.opt_serialize("combined_layers_cooling") == name);
    }
    // The defaults of before: a project which says nothing behaves as it did.
    CHECK(FullPrintConfig::defaults().option("cooling_combine_logic")->getInts() ==
          std::vector<int>{int(CoolingCombineLogicType::GroupTime)});
    CHECK(FullPrintConfig::defaults().combined_layers_cooling.value == CombinedLayersCooling::Filament);
    // The existing choices keep their places, the new one comes after them.
    CHECK(print_config_def.get("cooling_combine_logic")->enum_def->labels() ==
          std::vector<std::string>{"Whole group time", "Top layer sets speed", "Each layer on its own"});
    CHECK(print_config_def.get("combined_layers_cooling")->enum_def->labels() ==
          std::vector<std::string>{"As in the filament settings", "Whole group time", "Top layer sets speed",
                                   "Each layer on its own"});
}

TEST_CASE("Range settings: with 'Each layer on its own' every combined layer has its minimum time", "[RangeSettings]")
{
    // Whichever feature combines them.
    const std::string combined = GENERATE("perimeters", "infill", "both");
    const std::string asked    = GENERATE("filament", "print", "object", "range");
    CAPTURE(combined, asked);
    Items print{alone_print};
    if (combined == "perimeters")
        print = with(print, {{"infill_every_layers", "1"}});
    if (combined == "infill")
        print = with(print, {{"first_internal_perimeter_every_layers", "1"},
                             {"second_internal_perimeter_every_layers", "1"}});

    // Grouped, the layers held back for the group are shorter than the minimum.
    auto grouped = place(make_cube(20., 20., 6.), print);
    REQUIRE(short_layers(seconds_of_layers(Test::gcode(grouped->print))) > 10);

    Items each{print};
    if (asked == "filament")
        each = with(each, {{"cooling_combine_logic", each_layer_of_filament}});
    if (asked == "print")
        each = with(each, {{"combined_layers_cooling", "each_layer"}});
    // The object and the range override a filament which groups.
    auto sliced = place(make_cube(20., 20., 6.), with(each, asked == "object" || asked == "range" ? filament_top : Items{}));
    if (asked == "object")
        sliced->object().config.set_deserialize_strict("combined_layers_cooling", "each_layer");
    if (asked == "range")
        set_range(*sliced, 0., 6., {{"combined_layers_cooling", "each_layer"}});
    sliced->apply();
    const std::map<double, double> seconds{seconds_of_layers(Test::gcode(sliced->print))};
    CHECK(seconds.size() > 30);
    CHECK(short_layers(seconds) == 0);
}

TEST_CASE("Range settings: a height range with 'Each layer on its own' ungroups the combined groups it touches",
          "[RangeSettings]")
{
    // Combined groups are (0.35, 0.5), (0.65, 0.8), ... The range starts at the layer of 1.7 mm, the top of the
    // group of 1.55 mm, and ends after the layer of 4.55 mm, which the layer of 4.7 mm takes its walls from.
    const std::string grouping = GENERATE("filament", "group_time", "top_layer_ceiling");
    CAPTURE(grouping);
    const Items print{with(alone_print, {{"combined_layers_cooling", grouping}})};
    auto plain = place(make_cube(20., 20., 6.), print);
    const std::string plain_gcode{Test::gcode(plain->print)};

    auto sliced = place(make_cube(20., 20., 6.), print);
    set_range(*sliced, 1.6, 4.5, {{"combined_layers_cooling", "each_layer"}});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<std::string> warnings{warnings_of(sliced->print)};

    const std::map<double, double> seconds{seconds_of_layers(gcode)};
    // The range and the two layers outside it which belong to a group reaching into it.
    CHECK(short_layers(seconds, 1.4, 4.85) == 0);
    CHECK(short_layers(seconds_of_layers(plain_gcode), 1.4, 4.85) > 5);
    // Below, the groups are as before. The layer of 1.4 mm ends with the fan of the next one.
    const auto layers{layers_of(gcode)};
    const auto plain_layers{layers_of(plain_gcode)};
    size_t below{0};
    for (const auto &[z, text] : layers)
        if (z < 1.3) {
            INFO(z);
            ++below;
            CHECK(text == plain_layers.at(z));
        }
    CHECK(below > 5);
    CHECK(short_layers(seconds, 0.2, 1.5) > 0);

    // A grouping chosen on the print, an object or a range has no effect on the two layers outside the range.
    if (grouping == "filament") {
        CHECK(warnings.empty());
    } else {
        REQUIRE(warnings.size() == 1);
        INFO(warnings.front());
        CHECK(Test::contains(warnings.front(), "Cooling of combined layers"));
        CHECK(Test::contains(warnings.front(), "has no effect on 2 layer(s), first at height 1.55 mm"));
        CHECK(Test::contains(warnings.front(), "'Each layer on its own'"));
    }
}

TEST_CASE("Range settings: an object with 'Each layer on its own' beside an object with combined layers", "[RangeSettings]")
{
    const std::string sequential = GENERATE("0", "1");
    const std::string other      = GENERATE("group_time", "filament");
    // 0.2 mm: the first object has a layer inside each group of the second without sharing its heights.
    const std::string height     = GENERATE("0.15", "0.2");
    CAPTURE(sequential, other, height);
    const Items print{with(alone_print, {{"complete_objects", sequential}})};
    auto sliced = place_two(print, {{"combined_layers_cooling", "each_layer"}, {"layer_height", height}},
                            {{"combined_layers_cooling", other}});
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<std::string> warnings{warnings_of(sliced->print)};

    if (sequential == "1") {
        // Each object prints alone.
        CHECK(warnings.empty());
        return;
    }
    CHECK(short_layers(seconds_of_layers(gcode)) == 0);
    if (other == "filament") {
        CHECK(warnings.empty());
        return;
    }
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(Test::contains(warnings.front(), "second\n"));
    CHECK(Test::contains(warnings.front(), "has no effect on 18 layer(s), first at height 0.35 mm"));
    CHECK(Test::contains(warnings.front(), "'Each layer on its own'"));
}

// ---- Temperature offsets per object and height range (design section 7) ----

namespace {

// Relative E: an extrusion is a move with a positive E. Print temperature 200, first layer 210.
const Items temp_print{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"temperature", "200"},
    {"first_layer_temperature", "210"}, {"perimeters", "3"}, {"top_solid_layers", "2"},
    {"bottom_solid_layers", "2"}, {"fill_density", "15%"}, {"skirts", "0"}, {"use_relative_e_distances", "1"},
    {"gcode_label_objects", "octoprint"}};

// The offset key of each role of the G-code.
const std::vector<std::pair<std::string, std::string>> offset_keys_of_roles{
    {"External perimeter", "external_perimeter_temperature_offset"},
    {"First internal perimeter", "first_internal_perimeter_temperature_offset"},
    {"Second internal perimeter", "second_internal_perimeter_temperature_offset"},
    {"Perimeter", "perimeter_temperature_offset"}, {"Internal infill", "infill_temperature_offset"},
    {"Solid infill", "solid_infill_temperature_offset"},
    {"Top solid infill", "top_solid_infill_temperature_offset"},
    {"Support material", "support_material_temperature_offset"},
    {"Support material interface", "support_material_interface_temperature_offset"},
    {"Bridge infill", "bridge_temperature_offset"},
    {"Overhang perimeter", "overhang_perimeter_temperature_offset"}, {"Gap fill", "gap_fill_temperature_offset"},
    {"Ironing", "ironing_temperature_offset"}};

// An offset for every role.
const std::map<std::string, int> role_offsets{{"External perimeter", -10}, {"First internal perimeter", 5},
    {"Second internal perimeter", 10}, {"Perimeter", 3}, {"Internal infill", 8}, {"Solid infill", -3},
    {"Top solid infill", 2}, {"Support material", 4}, {"Support material interface", -4}, {"Bridge infill", -8},
    {"Overhang perimeter", -6}, {"Gap fill", 6}, {"Ironing", -7}};

Items offsets_of(const std::map<std::string, int> &offsets)
{
    Items items;
    for (const auto &[role, key] : offset_keys_of_roles)
        if (const auto found{offsets.find(role)}; found != offsets.end())
            items.emplace_back(key, std::to_string(found->second));
    return items;
}

const Items all_offsets{offsets_of(role_offsets)};

Items every_offset(const int value)
{
    Items items;
    for (const auto &[role, key] : offset_keys_of_roles)
        items.emplace_back(key, std::to_string(value));
    return items;
}

// The offset of a role; the skirt and what has no offset of its own have none.
int offset_of(const std::map<std::string, int> &offsets, const std::string &role)
{
    const auto found{offsets.find(role)};
    return found == offsets.end() ? 0 : found->second;
}

// The G-code from one layer change to the next. The first chunk is what stands before the first layer.
struct Chunk
{
    double z{0.};
    std::vector<std::string> lines;
};

std::vector<Chunk> chunks_of(const std::string &gcode)
{
    std::vector<Chunk> out(1);
    std::istringstream in{gcode};
    for (std::string line; std::getline(in, line) && line.rfind("; objects_info", 0) != 0 &&
         line.rfind("; prusaslicer_config = begin", 0) != 0;) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            out.emplace_back();
        if (line.rfind(";Z:", 0) == 0)
            out.back().z = std::stod(line.substr(3));
        out.back().lines.push_back(line);
    }
    return out;
}

bool is_temperature_line(const std::string &line)
{
    return line.rfind("M104", 0) == 0 || line.rfind("M109", 0) == 0;
}

// A command without its comment.
std::string command_of(const std::string &line) { return line.substr(0, line.find(" ;")); }

std::vector<std::string> temperature_commands(const Chunk &chunk)
{
    std::vector<std::string> out;
    for (const std::string &line : chunk.lines)
        if (is_temperature_line(line))
            out.push_back(command_of(line));
    return out;
}

// The commands of each layer, in order.
using Commands = std::vector<std::pair<double, std::vector<std::string>>>;

Commands commands_of(const std::string &gcode)
{
    Commands out;
    for (const Chunk &chunk : chunks_of(gcode))
        out.emplace_back(chunk.z, temperature_commands(chunk));
    return out;
}

// The commands of the layers whose print height is z.
std::vector<std::string> commands_at(const std::string &gcode, const double z)
{
    std::vector<std::string> out;
    for (const Chunk &chunk : chunks_of(gcode))
        if (std::abs(chunk.z - z) < 1e-3)
            for (const std::string &command : temperature_commands(chunk))
                out.push_back(command);
    return out;
}

struct Extruded
{
    size_t      chunk;
    double      z;
    std::string role;
    std::string object;
    int         tool;
    int         temperature;
};

// The value after a letter of a command; -1 without it.
double value_of(const std::string &line, const std::string &letter)
{
    const size_t found{line.find(" " + letter)};
    return found == std::string::npos ? -1. : std::stod(line.substr(found + 2));
}

// single_nozzle: every tool number is the same nozzle.
std::vector<Extruded> extrusions_of(const std::string &gcode, const bool single_nozzle = false)
{
    std::vector<Extruded> out;
    std::map<int, int> temperatures;
    int tool{0};
    std::string role, object;
    const std::vector<Chunk> chunks{chunks_of(gcode)};
    for (size_t i = 0; i < chunks.size(); ++i)
        for (const std::string &line : chunks[i].lines) {
            if (is_temperature_line(line)) {
                const std::string command{command_of(line)};
                const double named{value_of(command, "T")};
                temperatures[single_nozzle ? 0 : named < 0. ? tool : int(named)] = int(value_of(command, "S"));
            } else if (line.size() > 1 && line[0] == 'T' && std::isdigit(static_cast<unsigned char>(line[1])))
                tool = std::stoi(line.substr(1));
            else if (line.rfind(";TYPE:", 0) == 0)
                role = line.substr(6);
            else if (line.rfind("; printing object ", 0) == 0)
                object = line.substr(18);
            else if (line.rfind("; stop printing object ", 0) == 0)
                object.clear();
            else if (line.rfind("G1 ", 0) == 0) {
                const std::string move{command_of(line)};
                if ((move.find(" X") != std::string::npos || move.find(" Y") != std::string::npos) &&
                    move.find(" E") != std::string::npos && move.find(" E-") == std::string::npos)
                    out.push_back({i, chunks[i].z, role, object, tool, temperatures[single_nozzle ? 0 : tool]});
            }
        }
    return out;
}

// The temperatures of the extrusions which `wanted` picks.
std::set<int> temperatures_where(const std::vector<Extruded> &extrusions,
                                 const std::function<bool(const Extruded &)> &wanted)
{
    std::set<int> out;
    for (const Extruded &extruded : extrusions)
        if (wanted(extruded))
            out.insert(extruded.temperature);
    return out;
}

// Every extrusion of the layers with a print height in (from, to] is at the base temperature plus the offset
// of its role.
void check_offsets(const std::vector<Extruded> &extrusions, const double from, const double to,
                   const std::map<std::string, int> &offsets, const int base = 200)
{
    std::map<std::string, std::set<int>> found;
    for (const Extruded &extruded : extrusions)
        if (extruded.z > from + 1e-3 && extruded.z < to + 1e-3)
            found[extruded.role].insert(extruded.temperature);
    CHECK(found.size() > 2);
    for (const auto &[role, temperatures] : found) {
        CAPTURE(role, from, to);
        CHECK(temperatures == std::set<int>{base + offset_of(offsets, role)});
    }
}

std::unique_ptr<Sliced> place_cube(const Items &items, const double height = 6.)
{
    return place(make_cube(20., 20., height), with(temp_print, items));
}

std::string gcode_of(const Items &items, const double height = 6.)
{
    return Test::gcode(place_cube(items, height)->print);
}

std::string gcode_with_range(const Items &print, const double from, const double to, const Items &range,
                             const double height = 6.)
{
    auto sliced = place_cube(print, height);
    set_range(*sliced, from, to, range);
    sliced->apply();
    return Test::gcode(sliced->print);
}

const Items offsets_on{{"enable_temperature_offsets", "1"}};

} // namespace

TEST_CASE("Range temperature: every key is one of an object and a height range", "[RangeSettings][Temperature]")
{
    Items keys{{"enable_temperature_offsets", "1"}, {"temperature_offset_layers", "skip_topmost"},
        {"temperature_change_threshold", "4"}, {"temperature_wait_for_region_change", "1"}};
    keys = with(keys, every_offset(-5));
    REQUIRE(keys.size() == 17);
    const PrintObjectConfig object_config;
    for (const auto &[key, value] : keys) {
        INFO(key);
        CHECK(object_config.has(key));
        CHECK(contains(height_range_object_keys(), key));
        CHECK_FALSE(PrintConfig{}.has(key));
    }
}

// Design 7.8, test 1.
TEST_CASE("Range temperature: the inherited values change no G-code", "[RangeSettings][Temperature]")
{
    const std::string enabled = GENERATE("0", "1");
    CAPTURE(enabled);
    const Items print{with(all_offsets, {{"enable_temperature_offsets", enabled}, {"layer_gcode", ";LAYER_GCODE"}})};
    const std::string expected{moves_of(gcode_of(print))};
    CHECK(moves_of(gcode_with_range(print, 2., 4., with(all_offsets, {{"enable_temperature_offsets", enabled}}))) ==
          expected);
    auto object = place_cube(print);
    for (const auto &[key, value] : with(all_offsets, {{"enable_temperature_offsets", enabled}}))
        object->object().config.set_deserialize_strict(key, value);
    object->apply();
    CHECK(moves_of(Test::gcode(object->print)) == expected);
}

// Design 7.8, test 2.
TEST_CASE("Range temperature: offsets on in a height range only", "[RangeSettings][Temperature]")
{
    const Items print{with(all_offsets, {{"layer_gcode", ";LAYER_GCODE"}})};
    const std::string plain{gcode_of(print)};
    const std::string ranged{gcode_with_range(print, 2., 4., offsets_on)};

    const std::vector<Extruded> extrusions{extrusions_of(ranged)};
    check_offsets(extrusions, 2., 4., role_offsets);
    check_offsets(extrusions, 0.2, 2., {});
    check_offsets(extrusions, 4., 6., {});

    // Below the range and from the second layer above it: the same commands as without it.
    const Commands with_range{commands_of(ranged)};
    const Commands without{commands_of(plain)};
    REQUIRE(with_range.size() == without.size());
    for (size_t i = 0; i < with_range.size(); ++i) {
        const double z{with_range[i].first};
        CAPTURE(z);
        if (z < 2.0 + 1e-3 || z > 4.2 + 1e-3)
            CHECK(with_range[i].second == without[i].second);
    }
    // On the first layer above: one return, before the layer G-code.
    CHECK(commands_at(ranged, 4.2) == std::vector<std::string>{"M104 S200"});
    bool found{false};
    for (const Chunk &chunk : chunks_of(ranged))
        if (std::abs(chunk.z - 4.2) < 1e-3)
            for (const std::string &line : chunk.lines) {
                if (line == ";LAYER_GCODE")
                    break;
                found = found || command_of(line) == "M104 S200";
            }
    CHECK(found);
}

// Design 7.8, test 3.
TEST_CASE("Range temperature: offsets off in a height range", "[RangeSettings][Temperature]")
{
    const Items print{with(with(all_offsets, offsets_on), {{"layer_gcode", ";LAYER_GCODE"}})};
    const std::string ranged{gcode_with_range(print, 2., 4., {{"enable_temperature_offsets", "0"}})};

    const std::vector<Extruded> extrusions{extrusions_of(ranged)};
    check_offsets(extrusions, 0.2, 2., role_offsets);
    check_offsets(extrusions, 2., 4., {});
    check_offsets(extrusions, 4., 6., role_offsets);
    for (const Chunk &chunk : chunks_of(ranged))
        if (chunk.z > 2.0 + 1e-3 && chunk.z < 4.0 + 1e-3) {
            CAPTURE(chunk.z);
            CHECK(temperature_commands(chunk) == (std::abs(chunk.z - 2.2) < 1e-3 ?
                std::vector<std::string>{"M104 S200"} : std::vector<std::string>{}));
        }
}

// Design 7.8, test 4, and the rule of 7.2 B.
TEST_CASE("Range temperature: a border sends the exact temperature despite the threshold",
          "[RangeSettings][Temperature]")
{
    const Items three{with(every_offset(-3), {{"temperature_change_threshold", "5"}})};

    SECTION("into offsets and back to none") {
        const std::string ranged{gcode_with_range({}, 2., 4., with(three, offsets_on))};
        CHECK(commands_at(ranged, 2.2) == std::vector<std::string>{"M104 S197"});
        CHECK(commands_at(ranged, 4.2) == std::vector<std::string>{"M104 S200"});
    }
    SECTION("between two height ranges which both have offsets on") {
        auto sliced = place_cube({});
        set_range(*sliced, 2., 4., with(three, offsets_on));
        set_range(*sliced, 4., 5., with(with(every_offset(0), offsets_on), {{"temperature_change_threshold", "5"}}));
        sliced->apply();
        const std::string ranged{Test::gcode(sliced->print)};
        CHECK(commands_at(ranged, 2.2) == std::vector<std::string>{"M104 S197"});
        CHECK(commands_at(ranged, 4.2) == std::vector<std::string>{"M104 S200"});
    }
    SECTION("to offsets with a larger threshold") {
        const std::string ranged{gcode_with_range(with(every_offset(0), {{"enable_temperature_offsets", "1"},
            {"temperature_change_threshold", "5"}}), 2., 4., with(every_offset(-3),
            {{"temperature_change_threshold", "1"}}))};
        CHECK(commands_at(ranged, 2.2) == std::vector<std::string>{"M104 S197"});
        CHECK(commands_at(ranged, 4.2) == std::vector<std::string>{"M104 S200"});
    }
}

// Design 7.8, test 5.
TEST_CASE("Range temperature: the wait of the range holds when it is left", "[RangeSettings][Temperature]")
{
    const std::string wait = GENERATE("0", "1");
    CAPTURE(wait);
    const std::string ranged{gcode_with_range(all_offsets, 2., 4.,
        {{"enable_temperature_offsets", "1"}, {"temperature_wait_for_region_change", wait}})};
    const std::vector<std::string> above{commands_at(ranged, 4.2)};
    if (wait == "1")
        CHECK(above == std::vector<std::string>{"M104 S200", "M109 S200"});
    else
        CHECK(above == std::vector<std::string>{"M104 S200"});
    for (const Chunk &chunk : chunks_of(ranged))
        if (chunk.z > 0.2 + 1e-3)
            for (const std::string &command : temperature_commands(chunk)) {
                CAPTURE(chunk.z, command);
                if (wait == "0")
                    CHECK(command.rfind("M104", 0) == 0);
                else if (chunk.z > 2.0 + 1e-3 && chunk.z < 4.0 + 1e-3)
                    CHECK(command.rfind("M109", 0) == 0);
            }
    check_offsets(extrusions_of(ranged), 4., 6., {});
    size_t inside{0};
    for (const Chunk &chunk : chunks_of(ranged))
        if (chunk.z > 2.0 + 1e-3 && chunk.z < 4.0 + 1e-3)
            inside += temperature_commands(chunk).size();
    CHECK(inside >= 10);
}

// Design 7.8, test 6.
TEST_CASE("Range temperature: custom G-code above a height range keeps its temperature",
          "[RangeSettings][Temperature]")
{
    auto sliced = place_cube(with(all_offsets, {{"layer_gcode", ";LAYER_GCODE"}}));
    set_range(*sliced, 2., 4., offsets_on);
    sliced->model.custom_gcode_per_print_z().gcodes.push_back({4.2, CustomGCode::Custom, 1, "", "M104 S230"});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};

    CHECK(commands_at(gcode, 4.2) == std::vector<std::string>{"M104 S200", "M104 S230"});
    const std::set<int> above{temperatures_where(extrusions_of(gcode), [](const Extruded &e) { return e.z > 4.1; })};
    CHECK(above == std::set<int>{230});
}

// Design 7.8, test 7.
TEST_CASE("Range temperature: a parked nozzle returns at the first layer above the range",
          "[RangeSettings][Temperature]")
{
    const std::string ooze = GENERATE("0", "1");
    CAPTURE(ooze);
    const Items print{with(all_offsets, {{"nozzle_diameter", "0.4,0.4"}, {"temperature", "200,230"},
        {"first_layer_temperature", "210,235"}, {"ooze_prevention", ooze}, {"standby_temperature_delta", "-30"}})};
    const auto ranged = [&print](const Items &more) {
        auto sliced = place_cube(print);
        // The second nozzle prints the sparse infill of both ranges, the offsets are in the lower one only.
        set_range(*sliced, 2., 4., with(Items{{"infill_extruder", "2"}}, more));
        set_range(*sliced, 4.6, 5.6, {{"infill_extruder", "2"}});
        sliced->apply();
        return Test::gcode(sliced->print);
    };
    const std::string plain{ranged({})};
    const std::string offset{ranged(offsets_on)};
    const std::vector<Extruded> extrusions{extrusions_of(offset)};
    REQUIRE(temperatures_where(extrusions, [](const Extruded &e) { return e.tool == 1 && e.z < 4.1; }) ==
            std::set<int>{238});
    CHECK(temperatures_where(extrusions, [](const Extruded &e) { return e.tool == 0 && e.z > 4.1; }) ==
          std::set<int>{200});
    CHECK(temperatures_where(extrusions, [](const Extruded &e) { return e.tool == 1 && e.z > 4.1; }) ==
          std::set<int>{230});

    if (ooze == "0") {
        const std::vector<std::string> above{commands_at(offset, 4.2)};
        CHECK(std::find(above.begin(), above.end(), "M104 S230 T1") != above.end());
    }
    // Outside the range, the same commands as without it, except for returns on the first layer above.
    const Commands a{commands_of(plain)};
    const Commands b{commands_of(offset)};
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        const double z{a[i].first};
        CAPTURE(z);
        if (z > 2. + 1e-3 && z < 4. + 1e-3)
            continue;
        if (std::abs(z - 4.2) > 1e-3) {
            CHECK(b[i].second == a[i].second);
            continue;
        }
        std::vector<std::string> rest{b[i].second};
        for (const std::string &command : a[i].second)
            if (const auto found{std::find(rest.begin(), rest.end(), command)}; found != rest.end())
                rest.erase(found);
        for (const std::string &command : rest)
            CHECK((command == "M104 S200 T0" || command == "M104 S230 T1"));
    }
}

// Design 7.8, test 8.
TEST_CASE("Range temperature: the wipe tower above a height range is printed at the base temperature",
          "[RangeSettings][Temperature]")
{
    const std::string single_nozzle = GENERATE("0", "1");
    CAPTURE(single_nozzle);
    const Items print{with(all_offsets, {{"nozzle_diameter", "0.4,0.4"}, {"temperature", "200,200"},
        {"first_layer_temperature", "210,210"}, {"single_extruder_multi_material", single_nozzle},
        {"wipe_tower", "1"}, {"infill_extruder", "2"}, {"support_material_extruder", "0"},
        {"support_material_interface_extruder", "0"}})};
    const std::string ranged{gcode_with_range(print, 2., 4., offsets_on)};
    const std::vector<Extruded> extrusions{extrusions_of(ranged, single_nozzle == "1")};
    const auto tower = [](const Extruded &e) { return e.role == "Wipe tower" && std::abs(e.z - 4.2) < 1e-3; };
    CHECK(temperatures_where(extrusions, tower) == std::set<int>{200});
    CHECK(temperatures_where(extrusions, [](const Extruded &e) {
        return e.role != "Wipe tower" && e.z > 4.1;
    }) == std::set<int>{200});
}

namespace {

// Two cubes, named "first" and "second", with their own settings.
std::unique_ptr<Sliced> place_two_cubes(const Items &print, const Items &first, const Items &second,
                                        const double first_height, const double second_height)
{
    auto sliced = std::make_unique<Sliced>();
    sliced->config = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : with(temp_print, print))
        sliced->config.set_deserialize_strict(key, value);
    Test::init_print(std::vector<TriangleMesh>{make_cube(20., 20., first_height), make_cube(20., 20., second_height)},
                     sliced->print, sliced->model, sliced->config);
    for (size_t i = 0; i < 2; ++i) {
        ModelObject &object{*sliced->model.objects[i]};
        object.name = i == 0 ? "first" : "second";
        for (const auto &[key, value] : i == 0 ? first : second)
            object.config.set_deserialize_strict(key, value);
    }
    sliced->apply();
    return sliced;
}

bool of_object(const Extruded &extruded, const std::string &name)
{
    return extruded.object.find(name) != std::string::npos;
}

size_t count_containing(const std::vector<std::string> &warnings, const std::string &text)
{
    return std::count_if(warnings.begin(), warnings.end(),
        [&text](const std::string &warning) { return Test::contains(warning, text); });
}

} // namespace

// Design 7.8, test 9.
TEST_CASE("Range temperature: two objects with different offsets on one layer", "[RangeSettings][Temperature]")
{
    SECTION("one on, one off") {
        auto sliced = place_two_cubes(all_offsets, offsets_on, {}, 4., 4.);
        const std::string gcode{Test::gcode(sliced->print)};
        const std::vector<Extruded> extrusions{extrusions_of(gcode)};
        for (const Extruded &extruded : extrusions) {
            if (extruded.z < 0.3)
                continue;
            CAPTURE(extruded.z, extruded.role, extruded.object);
            CHECK(extruded.temperature ==
                  200 + (of_object(extruded, "first") ? offset_of(role_offsets, extruded.role) : 0));
        }
        std::vector<std::string> warnings;
        for (const auto &warning : sliced->print.step_state_with_warnings(psGCodeExport).warnings)
            warnings.push_back(warning.message);
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "first\n"));
        CHECK(Test::contains(warnings.front(), "changes temperature"));
        CHECK(Test::contains(warnings.front(), "on 19 layer(s), first at height 0.40 mm"));
    }
    SECTION("each object leaves out its own top layer") {
        const Items print{with(every_offset(-10), {{"enable_temperature_offsets", "1"},
            {"temperature_offset_layers", "skip_topmost"}})};
        auto sliced = place_two_cubes(print, {}, {{"external_perimeter_temperature_offset", "-5"}}, 4., 3.);
        const std::vector<Extruded> extrusions{extrusions_of(Test::gcode(sliced->print))};
        const auto external = [&extrusions](const std::string &name, const double z) {
            return temperatures_where(extrusions, [&](const Extruded &e) {
                return of_object(e, name) && e.role == "External perimeter" && std::abs(e.z - z) < 1e-3;
            });
        };
        CHECK(external("first", 3.0) == std::set<int>{190});
        CHECK(external("first", 3.8) == std::set<int>{190});
        CHECK(external("first", 4.0) == std::set<int>{200});
        CHECK(external("second", 2.8) == std::set<int>{195});
        CHECK(external("second", 3.0) == std::set<int>{200});
    }
    SECTION("printed one after the other: no warning") {
        auto sliced = place_two_cubes(with(all_offsets, {{"complete_objects", "1"}}), offsets_on, {}, 4., 4.);
        CHECK(export_warnings(sliced->print).empty());
    }
}

// Design 7.8, test 10.
TEST_CASE("Range temperature: supports take the settings of their own layer", "[RangeSettings][Temperature]")
{
    // A wide slab on a narrow leg: supports stand under it up to 10 mm. Thick support layers, so that some
    // end where an object layer ends but have another middle.
    TriangleMesh mesh{make_cube(6., 20., 10.)};
    TriangleMesh slab{make_cube(30., 20., 2.)};
    slab.translate(0.f, 0.f, 10.f);
    mesh.merge(slab);
    const Items print{with(temp_print, {{"layer_height", "0.15"}, {"support_material", "1"},
        {"support_material_extruder", "0"}, {"support_material_interface_extruder", "0"},
        {"support_material_with_sheath", "0"}})};
    auto sliced = place(mesh, print);
    sliced->print.process();

    // A print height with an object layer and a support layer whose middles differ.
    double border{0.}, height{0.};
    const PrintObject &object{sliced->print_object()};
    for (const Layer *layer : object.layers())
        for (const SupportLayer *support : object.support_layers()) {
            const double middle{support->print_z - 0.5 * support->height};
            if (height == 0. && layer->print_z > 2. && std::abs(layer->print_z - support->print_z) < 1e-3 &&
                middle < layer->slice_z - 0.03 && !support->support_fills.empty()) {
                border = 0.5 * (middle + layer->slice_z);
                height = layer->print_z;
            }
        }
    REQUIRE(height > 0.);
    CAPTURE(border, height);
    // Below the border: the supports at this height, not the object.
    set_range(*sliced, 0., border, with(Items{{"enable_temperature_offsets", "1"}},
        offsets_of({{"Support material", 4}, {"Support material interface", 4}, {"External perimeter", -10},
                    {"First internal perimeter", -10}, {"Perimeter", -10}, {"Solid infill", -10},
                    {"Internal infill", -10}})));
    sliced->apply();
    const std::vector<Extruded> extrusions{extrusions_of(Test::gcode(sliced->print))};
    const auto at = [&extrusions, height](const bool support) {
        return temperatures_where(extrusions, [&](const Extruded &e) {
            return std::abs(e.z - height) < 1e-3 && (e.role.rfind("Support", 0) == 0) == support;
        });
    };
    CHECK(at(true) == std::set<int>{204});
    CHECK(at(false) == std::set<int>{200});
}

TEST_CASE("Range temperature: a raft takes the offsets of the object", "[RangeSettings][Temperature]")
{
    auto sliced = place_cube(with(offsets_of({{"Support material", 4}, {"Support material interface", -4}}),
                                  {{"raft_layers", "4"}}), 3.);
    sliced->object().config.set_deserialize_strict("enable_temperature_offsets", "1");
    sliced->apply();
    const std::vector<Extruded> extrusions{extrusions_of(Test::gcode(sliced->print))};
    const auto raft = [&extrusions](const size_t chunk, const std::string &role) {
        return temperatures_where(extrusions, [&](const Extruded &e) { return e.chunk == chunk && e.role == role; });
    };
    // The first raft layer has none.
    CHECK(temperatures_where(extrusions, [](const Extruded &e) { return e.chunk == 1; }) == std::set<int>{210});
    CHECK(raft(2, "Support material") == std::set<int>{204});
    CHECK(raft(4, "Support material interface") == std::set<int>{196});
}

// Design 7.8, test 11.
TEST_CASE("Range temperature: objects printed one after the other", "[RangeSettings][Temperature]")
{
    SECTION("a height range which reaches the top of the first object") {
        auto sliced = place_two_cubes(with(all_offsets, {{"complete_objects", "1"}}), {}, {}, 3., 3.);
        set_range(*sliced, 1., 3., offsets_on);
        sliced->apply();
        const std::string gcode{Test::gcode(sliced->print)};
        // The first layer of the second object: its chunk has the height of a first layer again.
        const std::vector<Chunk> chunks{chunks_of(gcode)};
        size_t second{0};
        for (size_t i = 2; i < chunks.size(); ++i)
            if (std::abs(chunks[i].z - 0.2) < 1e-3)
                second = i;
        REQUIRE(second > 1);
        CHECK(temperature_commands(chunks[second]) == std::vector<std::string>{});
        const std::vector<Extruded> extrusions{extrusions_of(gcode)};
        CHECK(temperatures_where(extrusions, [second](const Extruded &e) { return e.chunk == second; }) ==
              std::set<int>{210});
        CHECK(temperatures_where(extrusions, [second](const Extruded &e) { return e.chunk > second; }) ==
              std::set<int>{200});
    }
    SECTION("a nozzle which the G-code between the objects does not reach") {
        const Items print{with(all_offsets, {{"complete_objects", "1"}, {"nozzle_diameter", "0.4,0.4"},
            {"temperature", "200,200"}, {"first_layer_temperature", "210,210"},
            {"between_objects_gcode", "M104 S150 T0 ; between"}})};
        auto sliced = place_two_cubes(print, {}, {}, 3., 3.);
        set_range(*sliced, 1., 3., with(offsets_on, {{"infill_extruder", "2"}}));
        sliced->apply();
        const std::string gcode{Test::gcode(sliced->print)};
        const std::vector<Chunk> chunks{chunks_of(gcode)};
        size_t second{0};
        for (size_t i = 2; i < chunks.size(); ++i)
            if (std::abs(chunks[i].z - 0.2) < 1e-3)
                second = i;
        REQUIRE(second > 1);
        CHECK(temperature_commands(chunks[second]) == std::vector<std::string>{"M104 S210 T1"});
    }
}

// Design 7.8, test 12.
TEST_CASE("Range temperature: a height range from the bottom leaves the first layer", "[RangeSettings][Temperature]")
{
    const std::vector<Extruded> extrusions{extrusions_of(gcode_with_range(all_offsets, 0., 2., offsets_on))};
    CHECK(temperatures_where(extrusions, [](const Extruded &e) { return e.z < 0.3; }) == std::set<int>{210});
    check_offsets(extrusions, 0.2, 2., role_offsets);
    check_offsets(extrusions, 2., 6., {});
}

// Design 7.8, test 13.
TEST_CASE("Range temperature: one return with external perimeter sub-layers", "[RangeSettings][Temperature]")
{
    const std::string gcode{gcode_with_range(with(all_offsets, {{"external_perimeter_sublayers", "2"}}), 2., 4.,
                                             offsets_on)};
    CHECK(commands_at(gcode, 4.1) == std::vector<std::string>{"M104 S200"});
    CHECK(commands_at(gcode, 4.2) == std::vector<std::string>{});
    check_offsets(extrusions_of(gcode), 4., 6., {});
}

// Design 7.8, test 14.
TEST_CASE("Range temperature: continuous routes in a height range", "[RangeSettings][Temperature][Routes]")
{
    const std::string route = GENERATE("half_loops", "one_crossing", "half_height", "half_height_half_loops");
    const std::string wait = GENERATE("0", "1");
    CAPTURE(route, wait);
    auto sliced = std::make_unique<Sliced>();
    sliced->config = RouteTest::config_with({{"continuous_route", route}, {"enable_temperature_offsets", "0"},
        {"first_layer_temperature", "210"}, {"use_relative_e_distances", "1"}});
    Test::init_print(std::vector<TriangleMesh>{make_cylinder(10., 6.)}, sliced->print, sliced->model,
                     sliced->config);
    set_range(*sliced, 2., 4., {{"enable_temperature_offsets", "1"}, {"temperature_wait_for_region_change", wait}});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<Extruded> extrusions{extrusions_of(gcode)};
    const std::map<std::string, std::set<int>> allowed{{"External perimeter", {190}},
        {"First internal perimeter", {190, 205}}, {"Second internal perimeter", {190, 205, 210}}};
    std::map<std::string, std::set<int>> found;
    for (const Extruded &extruded : extrusions) {
        if (extruded.z < 0.3)
            continue;
        CAPTURE(extruded.z, extruded.role, extruded.temperature);
        if (extruded.z > 2.0 + 1e-3 && extruded.z < 4.0 + 1e-3) {
            REQUIRE(allowed.count(extruded.role) == 1);
            CHECK(allowed.at(extruded.role).count(extruded.temperature) == 1);
            found[extruded.role].insert(extruded.temperature);
        } else
            CHECK(extruded.temperature == 200);
    }
    CHECK(found["External perimeter"] == std::set<int>{190});
    CHECK(found["First internal perimeter"].count(205) == 1);
    CHECK(found["Second internal perimeter"].count(210) == 1);

    const std::vector<RouteTest::GcodeLine> lines{RouteTest::parse(gcode)};
    const std::vector<Vec2d> centres{RouteTest::centres_of(sliced->print)};
    for (std::size_t layer = 1; layer < sliced->print.objects().front()->layers().size(); ++layer)
        for (const RouteTest::WallRange &range : RouteTest::wall_ranges(lines, int(layer), centres))
            CHECK(RouteTest::breaks_in(lines, range).waits == 0);

    // The warning of the wait counts the layers of the range only.
    std::string warnings;
    for (const auto &warning : sliced->print.step_state_with_warnings(psGCodeExport).warnings)
        warnings += warning.message + "\n";
    CAPTURE(warnings);
    CHECK(Test::contains(warnings, "'Wait for temperature on region change' is on") == (wait == "1"));
    if (wait == "1")
        CHECK(Test::contains(warnings, "not where it changes perimeter, as the head would stand on the wall "
                                       "(10 layer(s))."));
}

TEST_CASE("Range temperature: a flavor without a waiting command returns without one",
          "[RangeSettings][Temperature][Routes]")
{
    auto sliced = std::make_unique<Sliced>();
    sliced->config = RouteTest::config_with({{"enable_temperature_offsets", "0"}, {"gcode_flavor", "sailfish"},
        {"first_layer_temperature", "210"}});
    Test::init_print(std::vector<TriangleMesh>{make_cylinder(10., 6.)}, sliced->print, sliced->model,
                     sliced->config);
    set_range(*sliced, 2., 4., {{"enable_temperature_offsets", "1"}, {"temperature_wait_for_region_change", "1"}});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<std::string> above{commands_at(gcode, 4.2)};
    REQUIRE(above.size() == 1);
    CHECK(above.front().rfind("M104 S200", 0) == 0);
    for (const Chunk &chunk : chunks_of(gcode))
        if (chunk.z > 0.2 + 1e-3)
            for (const std::string &command : temperature_commands(chunk))
                CHECK(command.rfind("M109", 0) != 0);
}

// Design 7.8, test 15.
TEST_CASE("Range temperature: a height range up to the top sends no return", "[RangeSettings][Temperature]")
{
    const std::string ranged{gcode_with_range(all_offsets, 4., 6., offsets_on)};
    const std::string everywhere{gcode_of(with(all_offsets, offsets_on))};
    CHECK(commands_at(ranged, 6.0) == commands_at(everywhere, 6.0));
    const std::vector<Extruded> extrusions{extrusions_of(ranged)};
    check_offsets(extrusions, 4., 6., role_offsets);
}

// Design 7.8, test 16: each row of 7.7.
TEST_CASE("Range temperature: warnings where offsets cannot act as asked", "[RangeSettings][Temperature]")
{
    const Items offset{{"external_perimeter_temperature_offset", "-5"}};
    const auto warnings_of = [](Sliced &sliced) {
        sliced.apply();
        return export_warnings(sliced.print);
    };
    SECTION("an offset set on a height range where offsets are off") {
        auto sliced = place_cube({});
        set_range(*sliced, 2., 4., offset);
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), sliced->object().name + "\n"));
        CHECK(Test::contains(warnings.front(), "'Enable temperature offsets'"));
        CHECK(Test::contains(warnings.front(), "on 10 layer(s), first at height 2.20 mm"));
    }
    SECTION("an offset set on the object where offsets are off") {
        auto sliced = place_cube({});
        sliced->object().config.set_deserialize_strict("external_perimeter_temperature_offset", "-5");
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "'Enable temperature offsets'"));
        CHECK(Test::contains(warnings.front(), "on 29 layer(s), first at height 0.40 mm"));
    }
    SECTION("an offset of the object which a height range switches off") {
        auto sliced = place_cube(offsets_on);
        sliced->object().config.set_deserialize_strict("external_perimeter_temperature_offset", "-5");
        set_range(*sliced, 2., 4., {{"enable_temperature_offsets", "0"}});
        CHECK(warnings_of(*sliced).empty());
    }
    SECTION("offsets left in the print settings") {
        auto sliced = place_cube(offset);
        CHECK(warnings_of(*sliced).empty());
    }
    SECTION("an offset of 0 on a height range") {
        auto sliced = place_cube({});
        set_range(*sliced, 2., 4., {{"external_perimeter_temperature_offset", "0"}});
        CHECK(warnings_of(*sliced).empty());
    }
    SECTION("temperature commands are not emitted automatically") {
        auto sliced = place_cube(with(with(offset, offsets_on), {{"autoemit_temperature_commands", "0"}}));
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "'Emit temperature commands automatically'"));
        CHECK(Test::contains(warnings.front(), "on 29 layer(s), first at height 0.40 mm"));
    }
    SECTION("an extruder without temperature control") {
        auto sliced = place_cube(with(with(offset, offsets_on), {{"temperature", "0"}}));
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "extruder 1"));
        CHECK(Test::contains(warnings.front(), "on 29 layer(s), first at height 0.40 mm"));
    }
    SECTION("a flavor without a waiting command") {
        auto sliced = place_cube(with(with(offset, offsets_on),
            {{"temperature_wait_for_region_change", "1"}, {"gcode_flavor", "sailfish"}}));
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "'Wait for temperature on region change'"));
        CHECK(Test::contains(warnings.front(), "on 29 layer(s), first at height 0.40 mm"));
    }
    SECTION("a height range which holds the first layer only") {
        auto sliced = place_cube(offset);
        set_range(*sliced, 0., 0.2, offsets_on);
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "act on no layer"));
        CHECK(Test::contains(warnings.front(), "1 layer(s), first at height 0.20 mm"));
    }
    SECTION("a height range which holds the topmost layer only, which is left out") {
        auto sliced = place_cube(with(offset, {{"temperature_offset_layers", "skip_topmost"}}));
        set_range(*sliced, 5.8, 7., offsets_on);
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        REQUIRE(warnings.size() == 1);
        CHECK(Test::contains(warnings.front(), "act on no layer"));
        CHECK(Test::contains(warnings.front(), "1 layer(s), first at height 6.00 mm"));
    }
    SECTION("a height range where the offsets act") {
        auto sliced = place_cube(offset);
        set_range(*sliced, 2., 4., offsets_on);
        CHECK(warnings_of(*sliced).empty());
    }
    SECTION("two objects with different offsets") {
        auto sliced = place_two_cubes({{"enable_temperature_offsets", "1"}}, offset,
            {{"external_perimeter_temperature_offset", "-8"}}, 4., 4.);
        const std::vector<std::string> warnings{warnings_of(*sliced)};
        CHECK(warnings.size() == 2);
        CHECK(count_containing(warnings, "changes temperature") == 2);
    }
    SECTION("two objects with equal offsets") {
        auto sliced = place_two_cubes({{"enable_temperature_offsets", "1"}}, offset, offset, 4., 4.);
        CHECK(warnings_of(*sliced).empty());
    }
}

// Design 7.8, test 17.
TEST_CASE("Range temperature: a changed value of a height range only exports again", "[RangeSettings][Temperature]")
{
    auto sliced = place_cube({}, 3.);
    set_range(*sliced, 1., 2., {});
    sliced->apply();
    Test::gcode(sliced->print);
    ModelConfig &range{sliced->object().layer_config_ranges[{1., 2.}]};
    const auto exports_again = [&sliced]() {
        CHECK(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
        CHECK_FALSE(sliced->print.is_step_done(psGCodeExport));
        CHECK(sliced->print.is_step_done(psSkirtBrim));
        CHECK(sliced->print.is_step_done(psWipeTower));
        CHECK(sliced->print_object().is_step_done(posSlice));
        CHECK(sliced->print_object().is_step_done(posPerimeters));
        CHECK(sliced->print_object().is_step_done(posInfill));
        CHECK(sliced->print_object().is_step_done(posSupportMaterial));
        Test::gcode(sliced->print);
    };
    Items changes{{"enable_temperature_offsets", "1"}, {"temperature_offset_layers", "skip_topmost"},
        {"temperature_change_threshold", "4"}, {"temperature_wait_for_region_change", "1"}};
    changes = with(changes, every_offset(-5));
    REQUIRE(changes.size() == 17);
    for (const auto &[key, value] : changes) {
        CAPTURE(key);
        range.set_deserialize_strict(key, value);
        exports_again();
        CHECK(sliced->apply() == PrintBase::APPLY_STATUS_UNCHANGED);
        range.erase(key);
        exports_again();
    }
}

// ---- Review 046 ----

// Finding 01: which settings an object sets itself is not a value, but the warnings ask for it.
TEST_CASE("Range settings: an object setting added or removed with the inherited value exports again",
          "[RangeSettings][Seams][Temperature]")
{
    const std::string key = GENERATE("seam_rotation_count", "external_perimeter_temperature_offset");
    CAPTURE(key);
    const std::string value{key == "seam_rotation_count" ? "4" : "-5"};
    auto sliced = place_cube({{"seam_position", "aligned"}, {"seam_rotation_count", "4"},
                              {"external_perimeter_temperature_offset", "-5"}});
    CHECK(export_warnings(sliced->print).empty());
    const auto exports_again = [&sliced](const size_t warnings) {
        // Not to be exported again where nothing was invalidated.
        REQUIRE(sliced->apply() == PrintBase::APPLY_STATUS_INVALIDATED);
        CHECK_FALSE(sliced->print.is_step_done(psGCodeExport));
        CHECK(sliced->print.is_step_done(psSkirtBrim));
        CHECK(sliced->print_object().is_step_done(posSlice));
        CHECK(sliced->print_object().is_step_done(posPerimeters));
        CHECK(sliced->print_object().is_step_done(posInfill));
        CHECK(export_warnings(sliced->print).size() == warnings);
        CHECK(sliced->apply() == PrintBase::APPLY_STATUS_UNCHANGED);
    };
    sliced->object().config.set_deserialize_strict(key, value);
    exports_again(1);
    sliced->object().config.erase(key);
    exports_again(0);
}

// Finding 02: with Z shrinkage compensation the layers reach above the height of the model.
TEST_CASE("Range settings: a height range in the height which shrinkage compensation adds is checked",
          "[RangeSettings]")
{
    const std::string shrinkage = GENERATE("0", "2");
    CAPTURE(shrinkage);
    const Items items{with(sublayer_print, {{"filament_shrinkage_compensation_z", shrinkage + "%"}})};

    SECTION("a refusal") {
        auto sliced = place(make_cube(20., 20., 6.), with(items, {{"perimeter_generator", "classic"}}));
        set_range(*sliced, 6., 9., {{"external_perimeter_sublayers", "2"}});
        sliced->apply();
        const std::string error{sliced->print.validate()};
        INFO(error);
        CHECK(Test::contains(error, "External perimeter sub-layers") == (shrinkage == "2"));
    }
    SECTION("a changed minimum layer height slices again") {
        auto sliced = place(make_cube(20., 20., 6.), items);
        set_range(*sliced, 6., 9., {{"external_perimeter_sublayers", "2"}});
        sliced->apply();
        // apply() takes the compensation from the extruders of the objects it has: the ones which the new range
        // made get it with the next call.
        sliced->apply();
        sliced->print.process();
        REQUIRE((sliced->print_object().layers().back()->slice_z > 6.) == (shrinkage == "2"));
        sliced->config.set_deserialize_strict("min_layer_height", "0.15");
        sliced->apply();
        CHECK(sliced->print_object().is_step_done(posSlice) == (shrinkage == "0"));
    }
}

// ---- Review 048 ----

namespace {

// Whether a layer has a command which switches a heater off. The end G-code of the tests sets no temperature.
bool sends_zero(const std::string &gcode)
{
    for (const Chunk &chunk : chunks_of(gcode))
        for (const std::string &command : temperature_commands(chunk))
            if (value_of(command, "S") == 0.)
                return true;
    return false;
}

// The chunk of the first layer of the second object of a sequential print: its first layer again.
size_t second_first_layer(const std::vector<Chunk> &chunks)
{
    size_t found{0};
    for (size_t i = 2; i < chunks.size(); ++i)
        if (std::abs(chunks[i].z - 0.2) < 1e-3)
            found = i;
    return found;
}

// The index of the first line of the chunk which `wanted` picks; the number of lines without one.
size_t line_of(const Chunk &chunk, const std::function<bool(const std::string &)> &wanted)
{
    return size_t(std::find_if(chunk.lines.begin(), chunk.lines.end(), wanted) - chunk.lines.begin());
}

bool is_extrusion_line(const std::string &line)
{
    const std::string move{command_of(line)};
    return line.rfind("G1 ", 0) == 0 &&
        (move.find(" X") != std::string::npos || move.find(" Y") != std::string::npos) &&
        move.find(" E") != std::string::npos && move.find(" E-") == std::string::npos;
}

Chunk chunk_at(const std::string &gcode, const double z)
{
    for (const Chunk &chunk : chunks_of(gcode))
        if (std::abs(chunk.z - z) < 1e-3)
            return chunk;
    return {};
}

const Items waited_range{{"enable_temperature_offsets", "1"}, {"temperature_wait_for_region_change", "1"}};

const Items two_filaments{{"nozzle_diameter", "0.4,0.4"}, {"single_extruder_multi_material", "1"},
    {"single_extruder_multi_material_priming", "0"}, {"support_material_extruder", "0"},
    {"support_material_interface_extruder", "0"}};

} // namespace

// Finding 01.
TEST_CASE("Range temperature: the return never switches a heater off", "[RangeSettings][Temperature]")
{
    SECTION("first layer temperature 0, objects one after the other") {
        auto sliced = place_two_cubes(with(all_offsets, {{"complete_objects", "1"}, {"first_layer_temperature", "0"},
            {"end_gcode", ";END"}}), {}, {}, 3., 3.);
        set_range(*sliced, 1., 3., offsets_on);
        sliced->apply();
        const std::string gcode{Test::gcode(sliced->print)};
        CHECK_FALSE(sends_zero(gcode));
        const std::vector<Chunk> chunks{chunks_of(gcode)};
        const size_t second{second_first_layer(chunks)};
        REQUIRE(second > 1);
        // The temperature of the other layers takes its place.
        CHECK(temperature_commands(chunks[second]) == std::vector<std::string>{"M104 S200"});
    }
    SECTION("single nozzle, a filament without a temperature is in it") {
        const std::string without = GENERATE("both temperatures", "other layers");
        CAPTURE(without);
        const Items print{with(with(all_offsets, two_filaments), {{"temperature", "200,0"},
            {"first_layer_temperature", without == "both temperatures" ? "210,0" : "210,230"}, {"wipe_tower", "1"},
            {"infill_extruder", "2"}, {"end_gcode", ";END"}})};
        // The first layer above the range begins with the second filament.
        const std::string gcode{gcode_with_range(print, 2., 4.2, offsets_on)};
        const std::vector<Extruded> extrusions{extrusions_of(gcode, true)};
        const auto first_above{std::find_if(extrusions.begin(), extrusions.end(),
                                            [](const Extruded &e) { return e.z > 4.3; })};
        REQUIRE(first_above != extrusions.end());
        REQUIRE(first_above->tool == 1);
        CHECK_FALSE(sends_zero(gcode));
        for (const Chunk &chunk : chunks_of(gcode))
            for (const std::string &command : temperature_commands(chunk)) {
                CAPTURE(chunk.z, command);
                CHECK(value_of(command, "S") != 230.);
            }
        // The return comes once the filament with a temperature is loaded.
        CHECK(temperatures_where(extrusions, [](const Extruded &e) {
            return e.tool == 0 && e.role != "Wipe tower" && e.z > 4.3;
        }) == std::set<int>{200});
    }
}

// Finding 02.
TEST_CASE("Range temperature: the wait for a return does not override a temperature of custom G-code",
          "[RangeSettings][Temperature]")
{
    const std::string how = GENERATE("custom", "layer", "macro", "colour change");
    CAPTURE(how);
    const std::string at_height{"{if layer_z > 4.1 and layer_z < 4.3}"};
    Items print{all_offsets};
    if (how == "layer")
        print.emplace_back("layer_gcode", at_height + "M104 S230{endif}");
    if (how == "macro")
        print.emplace_back("layer_gcode", at_height + "SET_HEATER_TEMPERATURE HEATER=extruder TARGET=230{endif}");
    if (how == "colour change")
        print.emplace_back("color_change_gcode", "M600\nM104 S230");
    auto sliced = place_cube(print);
    set_range(*sliced, 2., 4., waited_range);
    if (how == "custom")
        sliced->model.custom_gcode_per_print_z().gcodes.push_back({4.2, CustomGCode::Custom, 1, "", "M104 S230"});
    if (how == "colour change")
        sliced->model.custom_gcode_per_print_z().gcodes.push_back(
            {4.2, CustomGCode::ColorChange, 1, "#FF0000", ""});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};

    const Chunk above{chunk_at(gcode, 4.2)};
    std::vector<std::string> expected{"M104 S200", "M109 S200"};
    if (how != "macro")
        expected.emplace_back("M104 S230");
    CHECK(temperature_commands(above) == expected);
    const size_t wait{line_of(above, [](const std::string &line) { return command_of(line) == "M109 S200"; })};
    REQUIRE(wait < above.lines.size());
    if (how == "macro")
        CHECK(wait < line_of(above, [](const std::string &line) { return line.rfind("SET_HEATER", 0) == 0; }));
    else
        CHECK(temperatures_where(extrusions_of(gcode), [](const Extruded &e) { return e.z > 4.1; }) ==
              std::set<int>{230});
}

TEST_CASE("Range temperature: custom G-code without a temperature leaves the wait at the first extrusion",
          "[RangeSettings][Temperature]")
{
    const std::string how = GENERATE("layer", "colour change");
    CAPTURE(how);
    Items print{all_offsets};
    // G10 is a retraction here, and a comment sets nothing.
    if (how == "layer")
        print.emplace_back("layer_gcode", "G92 E0 ; LAYER_GCODE\nG10 S1\nG11\nM117 M109 S1\n;M104 S230");
    auto sliced = place_cube(print);
    set_range(*sliced, 2., 4., waited_range);
    if (how == "colour change")
        sliced->model.custom_gcode_per_print_z().gcodes.push_back(
            {4.2, CustomGCode::ColorChange, 1, "#FF0000", ""});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};

    const Chunk above{chunk_at(gcode, 4.2)};
    CHECK(temperature_commands(above) == std::vector<std::string>{"M104 S200", "M109 S200"});
    const size_t wait{line_of(above, [](const std::string &line) { return command_of(line) == "M109 S200"; })};
    const size_t first{line_of(above, is_extrusion_line)};
    const size_t before{line_of(above, [&how](const std::string &line) {
        return how == "layer" ? line == "G92 E0 ; LAYER_GCODE" : command_of(line) == "M600";
    })};
    REQUIRE(first < above.lines.size());
    REQUIRE(before < above.lines.size());
    CHECK(wait < first);
    // The layer G-code stands before the wait; the colour change is written with the first extrusion, after it.
    if (how == "layer")
        CHECK(before < wait);
    CHECK(temperatures_where(extrusions_of(gcode), [](const Extruded &e) { return e.z > 4.1; }) ==
          std::set<int>{200});
}

TEST_CASE("Range temperature: custom G-code for a parked nozzle takes the wait which is due for it",
          "[RangeSettings][Temperature]")
{
    auto sliced = place_cube(with(all_offsets, {{"nozzle_diameter", "0.4,0.4"}, {"temperature", "200,230"},
        {"first_layer_temperature", "210,235"}}));
    set_range(*sliced, 2., 4., with(waited_range, {{"infill_extruder", "2"}}));
    set_range(*sliced, 4.6, 5.6, {{"infill_extruder", "2"}});
    sliced->model.custom_gcode_per_print_z().gcodes.push_back({4.4, CustomGCode::Custom, 1, "", "M104 S240 T1"});
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};

    for (const Chunk &chunk : chunks_of(gcode))
        if (chunk.z > 4.5)
            for (const std::string &command : temperature_commands(chunk)) {
                CAPTURE(chunk.z, command);
                CHECK(value_of(command, "T") != 1.);
            }
    CHECK(temperatures_where(extrusions_of(gcode), [](const Extruded &e) { return e.tool == 1 && e.z > 4.5; }) ==
          std::set<int>{240});
}

// Finding 04.
TEST_CASE("Range temperature: an offset outside its limits is refused", "[RangeSettings][Temperature]")
{
    const std::string where = GENERATE("range", "object", "print");
    CAPTURE(where);
    for (const std::string value : {"-500", "-51", "-50", "50", "51", "500"}) {
        CAPTURE(value);
        const Items offset{{"gap_fill_temperature_offset", value}};
        auto sliced = place_cube(where == "print" ? with(offset, offsets_on) : Items{});
        if (where == "object") {
            sliced->object().config.set_deserialize_strict("gap_fill_temperature_offset", value);
            sliced->object().config.set_deserialize_strict("enable_temperature_offsets", "1");
        }
        if (where == "range")
            set_range(*sliced, 2., 4., with(offset, offsets_on));
        sliced->apply();
        const std::string error{sliced->print.validate()};
        INFO(error);
        CHECK(Test::contains(error, "temperature offset") == (value != "-50" && value != "50"));
    }
    // An offset which is not in force is not sent, and refused by no one.
    auto sliced = place_cube({{"gap_fill_temperature_offset", "500"}});
    CHECK(sliced->print.validate().empty());
}

// Finding 05.
TEST_CASE("Range temperature: a single nozzle without a wipe tower", "[RangeSettings][Temperature]")
{
    const std::string wait = GENERATE("0", "1");
    const std::string filament_gcode = GENERATE("", "M104 S240");
    CAPTURE(wait, filament_gcode);
    // Two objects, each of its own filament: the first with offsets, the second without.
    auto sliced = place_two_cubes(with(with(all_offsets, two_filaments), {{"temperature", "200,220"},
        {"first_layer_temperature", "210,230"}, {"wipe_tower", "0"},
        {"start_filament_gcode", "\"; first\";\"" + (filament_gcode.empty() ? std::string("; second") : filament_gcode) +
            "\""}}), with(offsets_on, {{"temperature_wait_for_region_change", wait}}),
        {{"perimeter_extruder", "2"}, {"infill_extruder", "2"}, {"solid_infill_extruder", "2"}}, 4., 4.);
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<Extruded> extrusions{extrusions_of(gcode, true)};
    std::vector<std::string> commands;
    for (const Chunk &chunk : chunks_of(gcode))
        if (chunk.z > 0.3)
            for (const std::string &command : temperature_commands(chunk))
                commands.push_back(command);
    // Nothing is sent twice: the tool change leaves the nozzle at the base of its filament.
    CHECK(std::adjacent_find(commands.begin(), commands.end()) == commands.end());
    for (const Extruded &extruded : extrusions) {
        if (extruded.z < 0.5)
            continue;
        CAPTURE(extruded.z, extruded.role, extruded.object, extruded.tool);
        if (of_object(extruded, "first"))
            CHECK(extruded.temperature == 200 + offset_of(role_offsets, extruded.role));
        else
            CHECK(extruded.temperature == (filament_gcode.empty() ? 220 : 240));
    }
    CHECK((std::find(commands.begin(), commands.end(), "M109 S220") != commands.end()) == (wait == "1"));
}

TEST_CASE("Range temperature: a single nozzle with a wipe tower and two filament temperatures",
          "[RangeSettings][Temperature]")
{
    const Items print{with(with(all_offsets, two_filaments), {{"temperature", "200,220"},
        {"first_layer_temperature", "210,230"}, {"wipe_tower", "1"}, {"infill_extruder", "2"}})};
    const std::vector<Extruded> extrusions{extrusions_of(gcode_with_range(print, 2., 4., waited_range), true)};
    size_t checked{0};
    for (const Extruded &extruded : extrusions) {
        if (extruded.z < 0.3)
            continue;
        CAPTURE(extruded.z, extruded.role, extruded.tool);
        const int base{extruded.tool == 0 ? 200 : 220};
        const bool in_range{extruded.z > 2.0 + 1e-3 && extruded.z < 4.0 + 1e-3};
        if (extruded.role != "Wipe tower") {
            ++checked;
            CHECK(extruded.temperature == base + (in_range ? offset_of(role_offsets, extruded.role) : 0));
        } else if (!in_range && extruded.z > 4.1) {
            CHECK((extruded.temperature == 200 || extruded.temperature == 220));
        }
    }
    CHECK(checked > 1000);
}

TEST_CASE("Range temperature: skirt, brim and spiral vase with offsets of a height range",
          "[RangeSettings][Temperature]")
{
    SECTION("skirt and brim") {
        const std::string gcode{gcode_with_range(with(all_offsets, {{"skirts", "2"}, {"skirt_height", "30"},
            {"brim_width", "5"}}), 2., 4., waited_range)};
        const std::vector<Extruded> extrusions{extrusions_of(gcode)};
        const auto skirt_at = [&extrusions](const double from, const double to) {
            return temperatures_where(extrusions, [&](const Extruded &e) {
                return e.role == "Skirt/Brim" && e.z > from && e.z < to;
            });
        };
        CHECK(skirt_at(0., 0.3) == std::set<int>{210});
        CHECK(skirt_at(0.3, 7.) == std::set<int>{200});
        check_offsets(extrusions, 2., 4., role_offsets);
    }
    SECTION("spiral vase") {
        const std::vector<Extruded> extrusions{extrusions_of(gcode_with_range(with(all_offsets, {{"spiral_vase", "1"},
            {"perimeters", "1"}, {"top_solid_layers", "0"}, {"fill_density", "0"}}), 2., 4., offsets_on))};
        const auto external = [&extrusions](const double from, const double to) {
            return temperatures_where(extrusions, [&](const Extruded &e) {
                return e.role == "External perimeter" && e.z > from && e.z < to;
            });
        };
        CHECK(external(0.5, 1.9) == std::set<int>{200});
        CHECK(external(2.3, 3.9) == std::set<int>{190});
        CHECK(external(4.3, 7.) == std::set<int>{200});
    }
}

// Finding 03.
TEST_CASE("Range temperature: objects with layers at different heights are warned about",
          "[RangeSettings][Temperature]")
{
    auto sliced = place_two_cubes(offsets_on, {{"external_perimeter_temperature_offset", "-5"}},
        {{"external_perimeter_temperature_offset", "-8"}, {"layer_height", "0.14"}}, 4., 4.);
    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    REQUIRE(warnings.size() == 2);
    const auto first{std::find_if(warnings.begin(), warnings.end(),
        [](const std::string &warning) { return Test::contains(warning, "first\n"); })};
    REQUIRE(first != warnings.end());
    // Every layer of the first object but its first one follows one of the second.
    CHECK(Test::contains(*first, "on 19 layer(s), first at height 0.40 mm"));
}

// Finding 06.
TEST_CASE("Range temperature: a first layer is not printed at an offset left on another nozzle",
          "[RangeSettings][Temperature]")
{
    auto sliced = place_two_cubes(with(with(all_offsets, offsets_on), {{"complete_objects", "1"},
        {"nozzle_diameter", "0.4,0.4"}, {"temperature", "200,200"}, {"first_layer_temperature", "210,210"},
        {"between_objects_gcode", "M104 S210 T0 ; between"}}), {{"infill_extruder", "2"}},
        {{"solid_infill_extruder", "2"}, {"external_perimeter_temperature_offset", "-5"}}, 3., 3.);
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<Chunk> chunks{chunks_of(gcode)};
    const size_t second{second_first_layer(chunks)};
    REQUIRE(second > 1);
    const std::vector<Extruded> extrusions{extrusions_of(gcode)};
    // The second nozzle was left at the offset of its infill, and prints on the first layer of the next object.
    REQUIRE(temperatures_where(extrusions, [second](const Extruded &e) {
        return e.tool == 1 && e.chunk < second && e.role == "Internal infill";
    }) == std::set<int>{208});
    CHECK(temperatures_where(extrusions, [second](const Extruded &e) { return e.tool == 1 && e.chunk == second; }) ==
          std::set<int>{210});
}

TEST_CASE("Range temperature: the lowest support layer above the bed is no first layer",
          "[RangeSettings][Temperature]")
{
    // A cube with offsets, and a slab on a leg on a wider slab: the supports of the second stand on its lower slab.
    TriangleMesh table{make_cube(50., 40., 1.)};
    TriangleMesh leg{make_cube(6., 20., 6.)};
    leg.translate(10.f, 10.f, 1.f);
    TriangleMesh top{make_cube(30., 20., 1.)};
    top.translate(10.f, 10.f, 7.f);
    table.merge(leg);
    table.merge(top);
    auto sliced = std::make_unique<Sliced>();
    sliced->config = DynamicPrintConfig::full_print_config();
    for (const auto &[key, value] : with(temp_print, with(all_offsets, {{"support_material_extruder", "0"},
             {"support_material_interface_extruder", "0"}, {"support_material_buildplate_only", "0"}})))
        sliced->config.set_deserialize_strict(key, value);
    Test::init_print(std::vector<TriangleMesh>{make_cube(20., 20., 8.), table}, sliced->print, sliced->model,
                     sliced->config);
    sliced->model.objects[0]->name = "first";
    sliced->model.objects[0]->config.set_deserialize_strict("enable_temperature_offsets", "1");
    sliced->model.objects[1]->name = "second";
    sliced->model.objects[1]->config.set_deserialize_strict("support_material", "1");
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};

    const PrintObject &object{*sliced->print.objects()[1]};
    REQUIRE_FALSE(object.support_layers().empty());
    const SupportLayer &lowest{*object.support_layers().front()};
    REQUIRE(lowest.id() == 0);
    REQUIRE(lowest.print_z > 1.);
    const std::vector<Extruded> extrusions{extrusions_of(gcode)};
    const auto at_lowest = [&lowest](const Extruded &e) { return std::abs(e.z - lowest.print_z) < 1e-3; };
    // On that height the first object is printed before the support.
    const auto cube{std::find_if(extrusions.begin(), extrusions.end(),
        [&](const Extruded &e) { return at_lowest(e) && of_object(e, "first"); })};
    const auto support{std::find_if(extrusions.begin(), extrusions.end(),
        [&](const Extruded &e) { return at_lowest(e) && of_object(e, "second") && e.role.rfind("Support", 0) == 0; })};
    REQUIRE(cube != extrusions.end());
    REQUIRE(support != extrusions.end());
    REQUIRE(cube < support);
    CHECK(temperatures_where(extrusions, [&](const Extruded &e) {
        return at_lowest(e) && of_object(e, "second");
    }) == std::set<int>{200});
}

TEST_CASE("Range temperature: the warning of a flavor without a waiting command says what stays",
          "[RangeSettings][Temperature]")
{
    auto sliced = place_cube(with(offsets_on, {{"external_perimeter_temperature_offset", "-5"},
        {"temperature_wait_for_region_change", "1"}, {"gcode_flavor", "makerware"}}));
    const std::vector<std::string> warnings{export_warnings(sliced->print)};
    REQUIRE(warnings.size() == 1);
    CHECK(Test::contains(warnings.front(), "the temperature sent before stays"));
}

TEST_CASE("Range temperature: which nozzles custom G-code may set", "[RangeSettings][Temperature]")
{
    struct Case
    {
        GCodeFlavor            flavor;
        std::string            gcode;
        // Which tools' temperature it may set, and which it surely sets; -1 is the active tool.
        std::set<int>          may;
        std::set<int>          sets;
    };
    const Case example = GENERATE(values<Case>({
        {gcfMarlinFirmware, "", {}, {}},
        {gcfMarlinFirmware, "M104 S200", {-1}, {-1}},
        {gcfMarlinFirmware, "m109 r200", {-1}, {-1}},
        {gcfMarlinFirmware, "M104 T1 S200", {1}, {1}},
        {gcfMarlinFirmware, "N10 M104 S200*5", {-1}, {-1}},
        {gcfMarlinFirmware, "T1\nM104 S200", {1}, {1}},
        {gcfMarlinFirmware, "M104 S200 ; T1", {-1}, {-1}},
        {gcfMarlinFirmware, "M104\nM104 P230\nM117 M104 S200\n;M109 S200\nM140 S60\nG92 E0\nG10 S1", {}, {}},
        // A macro may set anything, so it surely sets nothing, also after a tool command.
        {gcfMarlinFirmware, "T1\nCLEAN_NOZZLE", {-1}, {}},
        {gcfKlipper, "PRINT_STATS", {-1}, {}},
        {gcfKlipper, "SET_HEATER_TEMPERATURE HEATER=extruder TARGET=200", {0}, {0}},
        {gcfKlipper, "T1\nSET_HEATER_TEMPERATURE HEATER=extruder TARGET=170", {0}, {0}},
        {gcfKlipper, "set_heater_temperature heater=extruder1 target=200", {1}, {1}},
        {gcfKlipper, "PREHEAT HEATER=extruder1", {-1, 1}, {}},
        {gcfKlipper, "SET_HEATER_TEMPERATURE HEATER=heater_bed TARGET=60", {-1}, {}},
        {gcfRepRapFirmware, "G10 P1 S200", {1}, {1}},
        {gcfRepRapFirmware, "M568 P2 S200 R150", {2}, {2}},
        // Only the standby temperature of the tool.
        {gcfRepRapFirmware, "M568 P2 R150", {2}, {}},
        {gcfRepRapFirmware, "G10 P1 R150", {1}, {}},
        {gcfRepRapFirmware, "G10\nG10 P1 X5 Y0\nM568 P1 A2", {}, {}},
        {gcfRepRapFirmware, "M104 S200 T1", {1}, {1}},
        {gcfRepRapFirmware, "M109 S200 T1", {1}, {1}},
        {gcfRepRapFirmware, "M98 P\"heat.g\"", {-1}, {}},
        {gcfMach3, "M104 P230", {-1}, {-1}},
        {gcfMachinekit, "m109 p230 t1", {1}, {1}},
    }));
    CAPTURE(int(example.flavor), example.gcode);
    const GCode::CustomTemperatures custom{GCode::custom_temperatures(example.gcode, example.flavor)};
    const auto tools = [](const bool active, const std::set<unsigned int> &named) {
        std::set<int> out(named.begin(), named.end());
        if (active)
            out.insert(-1);
        return out;
    };
    CHECK(tools(custom.may_set_active, custom.may_set) == example.may);
    CHECK(tools(custom.sets_active, custom.sets) == example.sets);
}

// ---- Review 050 ----

namespace {

const Items two_nozzles{{"nozzle_diameter", "0.4,0.4"}, {"temperature", "200,230"},
    {"first_layer_temperature", "210,235"}, {"wipe_tower", "0"}};

// The height of the first layer above `z` on which tool 1 extrudes.
double first_of_tool_1_above(const std::vector<Extruded> &extrusions, const double z)
{
    for (const Extruded &extruded : extrusions)
        if (extruded.tool == 1 && extruded.z > z)
            return extruded.z;
    return 0.;
}

} // namespace

// Finding 01.
TEST_CASE("Range temperature: a macro in the tool change G-code takes no wait", "[RangeSettings][Temperature]")
{
    auto sliced = place_cube(with(with(all_offsets, two_nozzles), {{"infill_extruder", "2"},
        {"toolchange_gcode", "T{next_extruder}\nCLEAN_NOZZLE"}}));
    set_range(*sliced, 2., 4., waited_range);
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};
    const double z{first_of_tool_1_above(extrusions_of(gcode), 4.1)};
    REQUIRE(z > 0.);
    const Chunk above{chunk_at(gcode, z)};
    CAPTURE(z);
    // The wait of the second nozzle, at its first extrusion after it was picked up.
    const size_t picked{line_of(above, [](const std::string &line) { return line == "T1"; })};
    const size_t wait{line_of(above, [](const std::string &line) { return command_of(line) == "M109 S230"; })};
    REQUIRE(picked < above.lines.size());
    CHECK(wait < above.lines.size());
    CHECK(picked < wait);
}

TEST_CASE("Range temperature: a macro in the tool change G-code takes no return", "[RangeSettings][Temperature]")
{
    auto sliced = place_two_cubes(with(with(all_offsets, two_nozzles), {{"infill_extruder", "2"},
        {"toolchange_gcode", "T{next_extruder}\nCLEAN_NOZZLE"}}), {}, offsets_on, 4., 4.);
    const std::vector<Extruded> extrusions{extrusions_of(Test::gcode(sliced->print))};
    CHECK(temperatures_where(extrusions, [](const Extruded &e) {
        return of_object(e, "first") && e.tool == 1 && e.z > 0.5;
    }) == std::set<int>{230});
}

// Finding 02.
TEST_CASE("Range temperature: a nozzle which the tool change G-code cools down is not heated by the return",
          "[RangeSettings][Temperature]")
{
    const Items standby{{"toolchange_gcode",
        "{if previous_extruder >= 0}M104 T{previous_extruder} S170 ; standby{endif}\nT{next_extruder}"}};
    SECTION("it is not used again") {
        auto sliced = place_cube(with(with(all_offsets, two_nozzles), standby));
        set_range(*sliced, 2., 4., with(waited_range, {{"infill_extruder", "2"}}));
        sliced->apply();
        const std::string gcode{Test::gcode(sliced->print)};
        for (const Chunk &chunk : chunks_of(gcode))
            if (chunk.z > 4.1)
                for (const std::string &command : temperature_commands(chunk))
                    if (value_of(command, "T") == 1.) {
                        CAPTURE(chunk.z, command);
                        CHECK(value_of(command, "S") == 170.);
                    }
    }
    SECTION("it comes back without a temperature of its own") {
        auto sliced = place_cube(with(with(all_offsets, two_nozzles), with(standby, {{"infill_extruder", "2"}})));
        set_range(*sliced, 2., 4., waited_range);
        sliced->apply();
        const std::vector<Extruded> extrusions{extrusions_of(Test::gcode(sliced->print))};
        const double z{first_of_tool_1_above(extrusions, 4.1)};
        REQUIRE(z > 0.);
        CHECK(temperatures_where(extrusions, [z](const Extruded &e) {
            return e.tool == 1 && std::abs(e.z - z) < 1e-3;
        }) == std::set<int>{230});
    }
}

// Finding 03.
TEST_CASE("Range temperature: between objects a command for another nozzle leaves the first one due",
          "[RangeSettings][Temperature]")
{
    auto sliced = place_two_cubes(with(all_offsets, {{"complete_objects", "1"}, {"nozzle_diameter", "0.4,0.4"},
        {"temperature", "210,210"}, {"first_layer_temperature", "210,210"},
        {"between_objects_gcode", "M104 S210 T1 ; between"}}), offsets_on, {}, 3., 3.);
    const std::string gcode{Test::gcode(sliced->print)};
    const std::vector<Extruded> extrusions{extrusions_of(gcode)};
    REQUIRE(temperatures_where(extrusions, [](const Extruded &e) { return of_object(e, "first"); }).size() > 1);
    CHECK(temperatures_where(extrusions, [](const Extruded &e) { return of_object(e, "second"); }) ==
          std::set<int>{210});
}

// Finding 04.
TEST_CASE("Range temperature: a command for another filament sets the only nozzle", "[RangeSettings][Temperature]")
{
    const Items print{with(with(all_offsets, two_filaments), {{"temperature", "200,200"},
        {"first_layer_temperature", "210,210"}, {"wipe_tower", "0"},
        {"layer_gcode", "{if layer_z > 4.1 and layer_z < 4.3}M104 S230 T1{endif}"}})};
    auto sliced = place_cube(print);
    set_range(*sliced, 2., 4., waited_range);
    sliced->apply();
    const std::string gcode{Test::gcode(sliced->print)};
    const Chunk above{chunk_at(gcode, 4.2)};
    const size_t wait{line_of(above, [](const std::string &line) { return command_of(line).rfind("M109 S200", 0) == 0; })};
    const size_t custom{line_of(above, [](const std::string &line) { return command_of(line) == "M104 S230 T1"; })};
    REQUIRE(custom < above.lines.size());
    CHECK(wait < custom);
    CHECK(temperatures_where(extrusions_of(gcode, true), [](const Extruded &e) { return e.z > 4.1; }) ==
          std::set<int>{230});
}

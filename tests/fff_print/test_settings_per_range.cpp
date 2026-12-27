// Settings per height range: the object settings which a height range may override
// (design 2026-12-27-settings-per-range).

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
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

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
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
    "two_pass_bridge_scope", "external_perimeter_sublayers", "combined_layers_cooling"};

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

std::vector<std::string> export_warnings(Print &print)
{
    Test::gcode(print);
    std::vector<std::string> out;
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        out.push_back(warning.message);
    return out;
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

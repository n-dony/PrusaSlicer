// Settings per height range: the object settings which a height range may override
// (design 2026-12-27-settings-per-range).

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/Layer.hpp"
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

// The object settings which the fork added. Each must be on the list of the settings of a height range, or still
// waiting for the step which makes every reader of it ask the layer.
const std::vector<std::string> fork_object_keys{
    "staggered_inner_seams_mode", "internal_seam_offset", "internal_seam_offset_holes",
    "seam_rotation_define_by", "seam_rotation_count", "seam_rotation_step", "seam_rotation_start",
    "seam_rotation_order", "seam_rotation_drift", "seam_rotation_hole_offset", "seam_rotation_sublayers",
    "two_pass_bridge_scope", "external_perimeter_sublayers"};

const std::set<std::string> pending_keys{
    "staggered_inner_seams_mode", "internal_seam_offset", "internal_seam_offset_holes",
    "seam_rotation_define_by", "seam_rotation_count", "seam_rotation_step", "seam_rotation_start",
    "seam_rotation_order", "seam_rotation_drift", "seam_rotation_hole_offset", "seam_rotation_sublayers",
    "two_pass_bridge_scope", "external_perimeter_sublayers"};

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
        CHECK(pending_keys.count(key) == 0);
    }
    for (const std::string &key : fork_object_keys) {
        INFO(key);
        CHECK((contains(listed, key) || pending_keys.count(key) == 1));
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

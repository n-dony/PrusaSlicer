// Internal seam offset: option registration, validation and invalidation.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <string>
#include <vector>

#include <boost/filesystem.hpp>

#include "libslic3r/Model.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include "test_data.hpp"

using namespace Slic3r;

namespace {

const std::vector<std::string> seam_offset_keys = {"internal_seam_offset", "internal_seam_offset_holes"};

std::string to_ini(const DynamicPrintConfig &cfg, const std::vector<std::string> &skip = {})
{
    std::string ini;
    for (const std::string &key : cfg.keys())
        if (std::find(skip.begin(), skip.end(), key) == skip.end())
            ini += key + " = " + cfg.opt_serialize(key) + "\n";
    return ini;
}

std::string validation_message(const std::string &offset)
{
    DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
    cfg.set_deserialize_strict("internal_seam_offset", offset);
    FullPrintConfig full;
    full.apply(cfg, true);
    return validate(full);
}

} // namespace

TEST_CASE("Seam offset option defaults", "[SeamOffset][Config]")
{
    const DynamicPrintConfig def = DynamicPrintConfig::full_print_config();
    REQUIRE(def.has("internal_seam_offset"));
    REQUIRE(def.has("internal_seam_offset_holes"));
    CHECK(def.opt_serialize("internal_seam_offset") == "0");
    CHECK(def.opt_serialize("internal_seam_offset_holes") == "alternate");
    CHECK(def.opt_enum<InternalSeamOffsetHoles>("internal_seam_offset_holes") == isohAlternate);
}

TEST_CASE("Seam offset config ini round trip", "[SeamOffset][Config]")
{
    for (const std::string &key : seam_offset_keys) {
        INFO(key);
        REQUIRE(print_config_def.get(key) != nullptr);
    }
    for (const char *offset : {"50%", "12.5", "0"})
        for (const char *holes : {"alternate", "same", "opposite"}) {
            INFO(offset << " " << holes);
            const DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config_with({
                {"internal_seam_offset", offset},
                {"internal_seam_offset_holes", holes},
            });

            DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
            REQUIRE_NOTHROW(back.load_from_ini_string(to_ini(cfg), ForwardCompatibilitySubstitutionRule::Disable));
            CHECK(back.opt_serialize("internal_seam_offset") == offset);
            CHECK(back.opt_serialize("internal_seam_offset_holes") == holes);

            const boost::filesystem::path file = boost::filesystem::temp_directory_path() /
                                                 boost::filesystem::unique_path("seam-offset-%%%%-%%%%.ini");
            cfg.save(file.string());
            DynamicPrintConfig loaded = DynamicPrintConfig::full_print_config();
            REQUIRE_NOTHROW(loaded.load(file.string(), ForwardCompatibilitySubstitutionRule::Disable));
            boost::filesystem::remove(file);
            CHECK(loaded.opt_serialize("internal_seam_offset") == offset);
            CHECK(loaded.opt_serialize("internal_seam_offset_holes") == holes);
        }
}

TEST_CASE("Seam offset keys are print options", "[SeamOffset][Config]")
{
    const std::vector<std::string> &options = Preset::print_options();
    for (const std::string &key : seam_offset_keys) {
        INFO(key);
        CHECK(std::find(options.begin(), options.end(), key) != options.end());
    }
}

TEST_CASE("Seam offset keys appear in the G-code footer", "[SeamOffset][Config]")
{
    for (const std::string &key : seam_offset_keys) {
        INFO(key);
        REQUIRE(print_config_def.get(key) != nullptr);
    }
    const std::string gcode = Test::slice({make_cylinder(10., 1.)}, DynamicPrintConfig::full_print_config_with({
        {"internal_seam_offset", "50%"},
        {"internal_seam_offset_holes", "same"},
    }));
    CHECK(Test::contains(gcode, "; internal_seam_offset = 50%"));
    CHECK(Test::contains(gcode, "; internal_seam_offset_holes = same"));
}

TEST_CASE("Seam offset values are validated", "[SeamOffset][Config]")
{
    REQUIRE(print_config_def.get("internal_seam_offset") != nullptr);
    for (const char *bad : {"-1", "-1%", "100%", "150%"}) {
        const std::string message = validation_message(bad);
        INFO(bad << ": " << message);
        CHECK(Test::contains(message, "--internal-seam-offset"));
    }
    // 100 and above is a valid length in mm.
    for (const char *good : {"0", "0%", "30", "99%", "150"}) {
        const std::string message = validation_message(good);
        INFO(good << ": " << message);
        CHECK(message.empty());
    }
}

// The GUI and per-object values do not pass through validate(), Print::validate has to reject them.
TEST_CASE("Seam offset percentage of 100 or more is rejected for each object", "[SeamOffset][Config]")
{
    // Print::validate message for two cubes; an empty override keeps the global value.
    const auto message = [](const std::string &global, const std::string &first, const std::string &second) {
        const DynamicPrintConfig config = DynamicPrintConfig::full_print_config_with({{"internal_seam_offset", global}});
        Print print;
        Model model;
        Test::init_print({make_cube(10., 10., 1.), make_cube(10., 10., 1.)}, print, model, config);
        if (!first.empty())
            model.objects[0]->config.set_deserialize_strict("internal_seam_offset", first);
        if (!second.empty())
            model.objects[1]->config.set_deserialize_strict("internal_seam_offset", second);
        print.apply(model, config);
        return print.validate();
    };

    // {global, first object, second object}
    const std::vector<std::array<const char *, 3>> rejected = {
        {"100%", "", ""},
        {"150%", "", ""},
        {"50%", "", "100%"},
        {"0", "150%", ""},
        {"100%", "50%", ""},
    };
    for (const auto &[global, first, second] : rejected) {
        const std::string result = message(global, first, second);
        INFO(global << " / " << first << " / " << second << ": " << result);
        CHECK(Test::contains(result, "percentage must be below 100%"));
    }
    // 100 and above is a valid length in mm. A global value which no object uses does not matter.
    const std::vector<std::array<const char *, 3>> accepted = {
        {"0", "", ""},
        {"99%", "", ""},
        {"150", "", ""},
        {"50%", "150", "0"},
        {"100%", "50%", "10"},
    };
    for (const auto &[global, first, second] : accepted) {
        const std::string result = message(global, first, second);
        INFO(global << " / " << first << " / " << second << ": " << result);
        CHECK(result.empty());
    }
}

TEST_CASE("Seam offset keys invalidate the G-code export only", "[SeamOffset][Config]")
{
    for (const std::string &key : seam_offset_keys) {
        INFO(key);
        REQUIRE(print_config_def.get(key) != nullptr);
    }
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.)}, print, model, config);

    const std::vector<std::pair<std::string, std::string>> changes = {
        {"internal_seam_offset", "50%"},
        {"internal_seam_offset_holes", "same"},
    };
    for (const auto &[key, value] : changes) {
        INFO(key);
        Test::gcode(print);
        // Control: the same config again invalidates nothing.
        print.apply(model, config);
        REQUIRE(print.is_step_done(psGCodeExport));
        REQUIRE(print.is_step_done(posPerimeters));

        config.set_deserialize_strict(key, value);
        print.apply(model, config);
        CHECK_FALSE(print.is_step_done(psGCodeExport));
        CHECK(print.is_step_done(posPerimeters));
    }
}

TEST_CASE("Seam offset per-object override", "[SeamOffset][Config]")
{
    for (const std::string &key : seam_offset_keys) {
        INFO(key);
        REQUIRE(print_config_def.get(key) != nullptr);
    }
    const DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 1.), make_cube(10., 10., 1.)}, print, model, config);
    REQUIRE(model.objects.size() == 2);
    model.objects[1]->config.set_deserialize_strict("internal_seam_offset", "25%");
    model.objects[1]->config.set_deserialize_strict("internal_seam_offset_holes", "opposite");
    print.apply(model, config);

    REQUIRE(print.objects().size() == 2);
    std::size_t overridden_count = 0;
    for (const PrintObject *object : print.objects()) {
        const bool overridden = object->model_object()->config.has("internal_seam_offset");
        overridden_count += overridden;
        const ConfigOption *offset = object->config().option("internal_seam_offset");
        const ConfigOption *holes = object->config().option("internal_seam_offset_holes");
        REQUIRE(offset != nullptr);
        REQUIRE(holes != nullptr);
        CHECK(offset->serialize() == (overridden ? "25%" : "0"));
        CHECK(holes->getInt() == int(overridden ? isohOpposite : isohAlternate));
    }
    CHECK(overridden_count == 1);
}

TEST_CASE("Seam offset is not substituted into old projects", "[SeamOffset][Config]")
{
    const DynamicPrintConfig old_project = DynamicPrintConfig::full_print_config_with({
        {"staggered_inner_seams", 1},
        {"staggered_inner_seams_mode", "half_loop"},
        {"seam_rotation_hole_offset", "same"},
    });

    DynamicPrintConfig back = DynamicPrintConfig::full_print_config();
    const ConfigSubstitutions substitutions = back.load_from_ini_string(
        to_ini(old_project, seam_offset_keys), ForwardCompatibilitySubstitutionRule::Enable);
    CHECK(substitutions.empty());
    CHECK(back.opt_bool("staggered_inner_seams"));
    CHECK(back.opt_serialize("staggered_inner_seams_mode") == "half_loop");
    CHECK(back.opt_serialize("seam_rotation_hole_offset") == "same");
    REQUIRE(back.has("internal_seam_offset"));
    REQUIRE(back.has("internal_seam_offset_holes"));
    CHECK(back.opt_serialize("internal_seam_offset") == "0");
    CHECK(back.opt_serialize("internal_seam_offset_holes") == "alternate");
}

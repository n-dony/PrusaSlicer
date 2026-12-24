// Internal seam offset: the warning about what the offset could not avoid.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <string>
#include <vector>

#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace SeamOffsetTest;

namespace {

// Slices and returns the seam offset warnings of the G-code export.
std::vector<std::string> offset_warnings(Print &print)
{
    Test::gcode(print);
    std::vector<std::string> result;
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && warning.message.find("seam offset") != std::string::npos) {
            CHECK(warning.level == PrintStateBase::WarningLevel::NON_CRITICAL);
            result.push_back(warning.message);
        }
    return result;
}

std::vector<std::string> offset_warnings(const DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    return offset_warnings(apply_print(config, {Object{add_volumes}})->print);
}

bool has(const std::string &message, const std::string &part) { return message.find(part) != std::string::npos; }

} // namespace

TEST_CASE("Seam offset: no warning without contacts", "[SeamOffset][Warning]")
{
    CHECK(offset_warnings(gcode_config({}), cylinder()).empty());
    CHECK(offset_warnings(gcode_config({{"internal_seam_offset", "0"}}), ring(1.7)).empty());
    CHECK(offset_warnings(gcode_config({{"internal_seam_offset", "50%"}}), cylinder()).empty());
}

TEST_CASE("Seam offset: a small offset warns with the layer count and the first height", "[SeamOffset][Warning]")
{
    // 10 layers of 0.2 mm, all of them too close.
    const std::vector<std::string> warnings{
        offset_warnings(gcode_config({{"internal_seam_offset", "0.2"}}), cylinder(15., 2.))
    };
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "Object name: object.stl\n"));
    CHECK(has(warnings.front(), "The internal seam offset was kept as set."));
    CHECK(has(warnings.front(), "Seams still touch on 10 layer(s), first at height 0.2 mm."));
    CHECK_FALSE(has(warnings.front(), "overhang"));
    CHECK_FALSE(has(warnings.front(), "blocker"));
    CHECK_FALSE(has(warnings.front(), "holes"));
}

TEST_CASE("Seam offset: only the object with contacts is warned about", "[SeamOffset][Warning]")
{
    const DynamicPrintConfig config{gcode_config({{"internal_seam_offset", "50%"}})};
    Object bad{cylinder(), {140., 100.}};
    bad.overrides = {{"internal_seam_offset", "0.2"}};
    const auto sliced{apply_print(config, {Object{cylinder(), {60., 100.}}, bad})};
    sliced->model.objects[0]->name = "good.stl";
    sliced->model.objects[1]->name = "bad.stl";
    sliced->print.apply(sliced->model, config);

    const std::vector<std::string> warnings{offset_warnings(sliced->print)};
    REQUIRE(warnings.size() == 1);
    INFO(warnings.front());
    CHECK(has(warnings.front(), "Object name: bad.stl\n"));
    CHECK_FALSE(has(warnings.front(), "good.stl"));
    CHECK(has(warnings.front(), "Seams still touch on 5 layer(s)"));
}

TEST_CASE("Seam offset: the warning names Alternate when the holes menu causes contacts", "[SeamOffset][Warning]")
{
    // Contour external, two internals, hole external.
    const auto warnings_of = [](const std::string &holes) {
        return offset_warnings(
            gcode_config({{"internal_seam_offset", "50%"}, {"internal_seam_offset_holes", holes}}), ring(1.7)
        );
    };
    CHECK(warnings_of("alternate").empty());

    const std::vector<std::string> same{warnings_of("same")};
    REQUIRE(same.size() == 1);
    INFO(same.front());
    CHECK(has(same.front(), "Seams still touch on 5 layer(s), first at height 0.2 mm."));
    CHECK(has(
        same.front(),
        "The holes setting starts neighbouring perimeters at the same place on 5 layer(s), first at height 0.2 mm.\n"
        "'Internal seam offset: holes': Alternate avoids this."
    ));
}

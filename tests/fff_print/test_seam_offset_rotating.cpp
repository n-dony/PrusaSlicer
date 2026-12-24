// Internal seam offset with the rotating seam: the offset's holes menu decides the hole angle.

#include <catch2/catch_test_macros.hpp>

#include <string>

#include "libslic3r/GCode/SeamRotating.hpp"
#include "libslic3r/PrintConfig.hpp"

using namespace Slic3r;
using Slic3r::Seams::Rotating::Params;

TEST_CASE("Seam offset: holes menu replaces the rotating hole offset", "[SeamOffset][Rotating]")
{
    // "20%" covers an offset given as a percentage; 100 % and more is off.
    for (const std::string offset : {"0", "0.5", "20%", "100%", "150%"}) {
        for (const std::string old_option : {"same", "opposite"}) {
            for (const std::string menu : {"alternate", "same", "opposite"}) {
                INFO("offset " << offset << ", seam_rotation_hole_offset " << old_option
                               << ", internal_seam_offset_holes " << menu);
                DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
                config.set_deserialize_strict("internal_seam_offset", offset);
                config.set_deserialize_strict("seam_rotation_hole_offset", old_option);
                config.set_deserialize_strict("internal_seam_offset_holes", menu);

                // With the offset on only the menu counts (alternate and same turn by the same angle);
                // with the offset off the menu has no effect.
                const bool off{offset == "0" || offset == "100%" || offset == "150%"};
                const bool expected{off ? old_option == "opposite" : menu == "opposite"};
                CHECK(Params::from_config(config).hole_opposite == expected);
            }
        }
    }
}

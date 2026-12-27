// Seams of thin rings: one contour, one hole and at most one loop between them.

#include <catch2/catch_test_macros.hpp>

#include "seam_offset_fixtures.hpp"

using namespace SeamOffsetTest;

namespace {

// The loops of one layer of a ring of three loops, the longest first: the outer wall, the loop between, the hole.
std::vector<ReadLoop> ring_layer(const std::vector<ReadLoop> &loops, const int layer)
{
    std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
    std::sort(level.begin(), level.end(), [](const ReadLoop &a, const ReadLoop &b) {
        return closed_length(a.body()) > closed_length(b.body());
    });
    return level;
}

} // namespace

TEST_CASE("Fork: every wall of a thin ring starts next to the seam of its outer wall", "[Seams]")
{
    // Random seams: the outer wall and the hole have their seams at places of their own, so it shows
    // whose seam the loop between them follows. Upstream gives all of them the seam of the outer wall.
    const std::vector<ReadLoop> loops{read_loops(slice(
        gcode_config({{"seam_position", "random"}}), ring(1.3, 8., 4.)
    ))};
    for (int layer{1}; layer < 20; ++layer) {
        const std::vector<ReadLoop> level{ring_layer(loops, layer)};
        REQUIRE(level.size() == 3);
        REQUIRE(level.front().external());
        const Vec2d seam{level.front().points.front()};
        for (std::size_t k{1}; k < level.size(); ++k) {
            INFO("layer " << layer << ", loop " << k << ": " << (level[k].points.front() - seam).norm() << " mm");
            CHECK((level[k].points.front() - seam).norm() < 1.5);
        }
    }
}

TEST_CASE("Fork: which wall of a thin ring takes a scarf is decided by the wall itself", "[Seams][Scarf]")
{
    // "Contours": the walls of the outer contour take a scarf and the hole does not, although the seam of the
    // outer wall places the seams of all of them.
    for (const bool inner : {false, true}) {
        const std::vector<ReadLoop> loops{read_loops(slice(
            gcode_config({
                {"scarf_seam_placement", "contours"},
                {"scarf_seam_only_on_smooth", "0"},
                {"scarf_seam_length", "10"},
                {"scarf_seam_start_height", "0"},
                {"scarf_seam_on_inner_perimeters", inner ? "1" : "0"},
            }),
            ring(1.3, 8., 1.)
        ))};
        for (int layer{1}; layer < 5; ++layer) {
            // A ramp makes a loop longer, but by less than the walls differ.
            std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
            REQUIRE(level.size() == 3);
            std::sort(level.begin(), level.end(), [](const ReadLoop &a, const ReadLoop &b) {
                return signed_area(a.body()) > signed_area(b.body());
            });
            const bool outer_wall{level[0].full_height() > 0};
            const bool loop_between{level[1].full_height() > 0};
            const bool hole{level[2].full_height() > 0};
            INFO((inner ? "inner scarf" : "no inner scarf") << ", layer " << layer);
            CHECK(outer_wall);
            CHECK(loop_between == inner);
            CHECK_FALSE(hole);
        }
    }
}

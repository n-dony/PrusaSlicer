// Continuous routes: the two protection rules.

#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <vector>

#include "libslic3r/GCode/RouteProtection.hpp"

using namespace Slic3r::GCode::Routes;

namespace {

constexpr double Length{157.};
const Shape LinkShape{5., 3.75, 3., 0., 12.};

// All loops as long as the external, so link and overlap have the same length everywhere.
Request request(const std::size_t loops, const double offset = Length / 2.)
{
    return {std::vector<double>(loops, Length), offset, LinkShape};
}

Request thin_request(const std::size_t internals, const double offset = Length / 2.,
                     const HoleSeam holes = HoleSeam::Alternate)
{
    Request asked{request(internals + 2, offset)};
    asked.thin = ThinWall{holes};
    return asked;
}

bool default_holds(const Plan &plan, const Request &asked)
{
    return most_joined_pairs(plan, asked) < asked.lengths.size() - 1;
}

bool strict_holds(const Plan &plan, const Request &asked)
{
    return most_joined_loops(plan, asked) < asked.lengths.size();
}

// 50 %, 25 % and 10 % of the external.
const std::vector<double> Offsets{Length / 2., Length / 4., Length / 10.};

} // namespace

TEST_CASE("Routes protection: half loops on thick walls", "[Routes][Protection]")
{
    for (const double offset : Offsets)
        for (std::size_t loops = 2; loops <= 8; ++loops) {
            INFO("loops " << loops << ", offset " << offset);
            const Request asked{request(loops, offset)};
            const PlanResult result{half_loops(asked)};
            REQUIRE(result.plan.has_value());
            // Two loops: any change of loop touches both. Else the default holds, and Strict only with
            // an odd count: with an even one every loop has a joint at the external seam.
            CHECK(default_holds(*result.plan, asked) == (loops > 2));
            CHECK(strict_holds(*result.plan, asked) == (loops > 2 && loops % 2 == 1));
        }
}

TEST_CASE("Routes protection: half loops on thin walls", "[Routes][Protection]")
{
    for (const double offset : Offsets)
        for (std::size_t internals = 1; internals <= 6; ++internals) {
            INFO("internals " << internals << ", offset " << offset);
            const Request asked{thin_request(internals, offset)};
            const PlanResult result{half_loops(asked)};
            REQUIRE(result.plan.has_value());
            CHECK(default_holds(*result.plan, asked));
            // An even number of internals puts both external joints at 0, and every loop has one there.
            CHECK(strict_holds(*result.plan, asked) == (internals % 2 == 1));
            CHECK(most_joined_loops(*result.plan, asked) <= internals + 2);
        }
    // The pot's wall: one internal, the joints at 0 and the offset.
    const Request pot{thin_request(1)};
    const PlanResult result{half_loops(pot)};
    REQUIRE(result.plan.has_value());
    CHECK(most_joined_loops(*result.plan, pot) == 2);
    CHECK(most_joined_pairs(*result.plan, pot) == 1);
}

TEST_CASE("Routes protection: links at one place of the wall", "[Routes][Protection]")
{
    const auto two_links = [](const double second_at) {
        return Plan{50., 50. + 3. * Length, 0, Level::Full,
            {{Length, 0, 1, LinkKind::Plain}, {Length + second_at, 1, 2, LinkKind::Plain}}};
    };
    const Request asked{request(3)};
    // All links at one place.
    const Plan lined_up{two_links(Length)};
    CHECK(most_joined_pairs(lined_up, asked) == 2);
    CHECK(most_joined_loops(lined_up, asked) == 3);
    // 5 mm links: 4 mm apart they still overlap, 6 mm apart they do not.
    CHECK(most_joined_pairs(two_links(Length + 4.), asked) == 2);
    CHECK(most_joined_pairs(two_links(Length - 4.), asked) == 2);
    CHECK(most_joined_pairs(two_links(Length + 6.), asked) == 1);
    CHECK(most_joined_loops(two_links(Length + 6.), asked) == 2);
    CHECK(most_joined_pairs(two_links(Length - 6.), asked) == 1);
}

TEST_CASE("Routes protection: a joint covers both its links and the overlap between them", "[Routes][Protection]")
{
    // Onto the external centred on -1.875 and off it on +1.875: the joint covers -4.375 to +4.375.
    const auto joint_and_link = [](const double place) {
        return Plan{20., 20. + 3. * Length, 0, Level::Full,
            {{Length + place, 0, 1, LinkKind::Plain}, {2. * Length - 1.875, 1, 2, LinkKind::Joint},
             {3. * Length + 1.875, 2, 1, LinkKind::Joint}}};
    };
    const Request asked{request(3)};
    for (const double side : {-1., 1.}) {
        CHECK(most_joined_pairs(joint_and_link(side * 6.8), asked) == 2);
        CHECK(most_joined_pairs(joint_and_link(side * 6.95), asked) == 1);
    }
}

TEST_CASE("Routes protection: the loop the path starts on counts for Strict", "[Routes][Protection]")
{
    // The path starts on loop 0 where the joint of loops 1 and 2 is.
    Plan plan{0., 3. * Length, 0, Level::Full,
        {{Length / 2., 0, 1, LinkKind::Plain}, {2. * Length, 1, 2, LinkKind::Plain}}};
    const Request asked{request(3)};
    CHECK(most_joined_loops(plan, asked) == 3);
    CHECK(most_joined_pairs(plan, asked) == 1);
}

TEST_CASE("Routes protection: pairs are counted on each level alone", "[Routes][Protection]")
{
    // Loops 0 and 1 are joined at 50 in the lower half, loops 1 and 2 at 50 in the upper one.
    const auto halves = [](const Level second) {
        return Plan{0., 3. * Length, 0, Level::Lower,
            {{50., 0, 1, LinkKind::Crossing, second}, {Length + 50., 1, 2, LinkKind::Crossing, second}}};
    };
    const Request asked{request(3)};
    CHECK(most_joined_pairs(halves(Level::Upper), asked) == 1);
    CHECK(most_joined_pairs(halves(Level::Lower), asked) == 2);
    CHECK(most_joined_loops(halves(Level::Upper), asked) == 3);
}

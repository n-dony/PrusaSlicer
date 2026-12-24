// Continuous routes: which loop, where and in which order.

#include <catch2/catch_test_macros.hpp>

#include <string>
#include <vector>

#include "libslic3r/GCode/RouteTopology.hpp"

using namespace Slic3r::GCode::Routes;

namespace {

constexpr double Length{157.};

// All loops as long as the external.
Request request(const std::size_t loops)
{
    return {std::vector<double>(loops, Length), Length / 2., {5., 0.75, 3., 0., 12.}};
}

Plan three_loops()
{
    return {0., 3. * Length, 0, Level::Full,
        {{Length, 0, 1, LinkKind::Plain}, {2. * Length, 1, 2, LinkKind::Plain}}};
}

} // namespace

TEST_CASE("plain_laps makes one lap per loop from the innermost outwards", "[Routes][Topology]")
{
    for (std::size_t loops = 2; loops <= 8; ++loops) {
        INFO("loops " << loops);
        const PlanResult result{plain_laps(request(loops))};
        CHECK(result.refusal == Refusal::None);
        REQUIRE(result.plan.has_value());
        const Plan &plan{*result.plan};

        CHECK(plan.start == 0.);
        CHECK(plan.end == double(loops) * Length);
        CHECK(plan.first_loop == 0);
        CHECK_FALSE(plan.end_ramps);
        REQUIRE(plan.links.size() == loops - 1);
        bool links_as_expected{true};
        for (std::size_t i = 0; i < plan.links.size(); ++i) {
            const Link &link{plan.links[i]};
            links_as_expected = links_as_expected && link.at == double(i + 1) * Length && link.from == i &&
                link.to == i + 1 && link.kind == LinkKind::Plain && link.level_after == Level::Full;
        }
        CHECK(links_as_expected);

        std::string why;
        const bool valid{is_valid(plan, request(loops), &why)};
        INFO(why);
        CHECK(valid);
    }
}

TEST_CASE("plain_laps refuses one loop and a link as long as the loop", "[Routes][Topology]")
{
    const PlanResult one{plain_laps(request(1))};
    CHECK(one.refusal == Refusal::TooFewLoops);
    CHECK_FALSE(one.plan.has_value());

    Request crowded{request(3)};
    crowded.shape.link = Length;
    const PlanResult no_room{plain_laps(crowded)};
    CHECK(no_room.refusal == Refusal::NoRoom);
    CHECK_FALSE(no_room.plan.has_value());
}

TEST_CASE("is_valid rejects a plan with a loop left out", "[Routes][Topology]")
{
    REQUIRE(is_valid(three_loops(), request(3)));

    Plan plan{three_loops()};
    plan.links.pop_back();
    plan.end = 2. * Length;
    std::string why;
    CHECK_FALSE(is_valid(plan, request(3), &why));
    CHECK_FALSE(why.empty());
}

TEST_CASE("is_valid rejects a loop printed twice or not for a whole lap", "[Routes][Topology]")
{
    REQUIRE(is_valid(three_loops(), request(3)));

    Plan twice{three_loops()};
    twice.links.push_back({3. * Length, 2, 1, LinkKind::Plain});
    twice.end = 4. * Length;
    CHECK_FALSE(is_valid(twice, request(3)));

    Plan uneven{three_loops()};
    uneven.links.front().at = 1.5 * Length;
    CHECK_FALSE(is_valid(uneven, request(3)));
}

TEST_CASE("is_valid rejects a plan that goes backwards or jumps", "[Routes][Topology]")
{
    REQUIRE(is_valid(three_loops(), request(3)));

    // The coverage of every loop still adds up to one lap: only the order is wrong.
    Plan backwards{0., 3. * Length, 0, Level::Full,
        {{2. * Length, 0, 1, LinkKind::Plain}, {Length, 1, 0, LinkKind::Plain},
         {Length, 0, 1, LinkKind::Plain}, {2. * Length, 1, 2, LinkKind::Plain}}};
    CHECK_FALSE(is_valid(backwards, request(3)));

    Plan skips_a_loop{three_loops()};
    skips_a_loop.links.front().to = 2;
    CHECK_FALSE(is_valid(skips_a_loop, request(3)));

    Plan wrong_source{three_loops()};
    wrong_source.links.back().from = 0;
    CHECK_FALSE(is_valid(wrong_source, request(3)));

    Plan ends_elsewhere{three_loops()};
    ends_elsewhere.end += 1.;
    CHECK_FALSE(is_valid(ends_elsewhere, request(3)));

    Plan ends_before_start{three_loops()};
    ends_before_start.end = -Length;
    CHECK_FALSE(is_valid(ends_before_start, request(3)));
}

TEST_CASE("is_valid counts each level on its own", "[Routes][Topology]")
{
    // Internal lower half, external full height, internal upper half.
    Plan plan{0., 3. * Length, 0, Level::Lower,
        {{Length, 0, 1, LinkKind::Joint, Level::Full}, {2. * Length, 1, 0, LinkKind::Joint, Level::Upper}}};
    std::string why;
    const bool valid{is_valid(plan, request(2), &why)};
    INFO(why);
    CHECK(valid);

    plan.links.back().level_after = Level::Lower; // the lower half twice, no upper half
    CHECK_FALSE(is_valid(plan, request(2)));
}

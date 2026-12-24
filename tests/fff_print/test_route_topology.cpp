// Continuous routes: which loop, where and in which order.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <vector>

#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r::GCode::Routes;
using Catch::Approx;

namespace {

constexpr double Length{157.};
// Of request(): all its loops are as long as the external, so these are also mm of the external.
constexpr double Overlap{3.75};

double wrapped(const double t)
{
    const double rest{std::fmod(t, Length)};
    return rest < 0. ? rest + Length : rest;
}

// Between two places on the external.
double distance(const double a, const double b)
{
    const double way{wrapped(a - b)};
    return std::min(way, Length - way);
}

// All loops as long as the external.
Request request(const std::size_t loops)
{
    return {std::vector<double>(loops, Length), Length / 2., {5., Overlap, 3., 0., 12.}};
}

Plan three_loops()
{
    return {0., 3. * Length, 0, Level::Full,
        {{Length, 0, 1, LinkKind::Plain}, {2. * Length, 1, 2, LinkKind::Plain}}};
}

} // namespace

TEST_CASE("half_loops joins the external once and crosses every internal pair twice", "[Routes][Topology]")
{
    for (const double offset : {0.5 * Length, 0.25 * Length, 0.1 * Length, 40., 0.75 * Length})
        for (std::size_t loops = 2; loops <= 8; ++loops) {
            INFO("loops " << loops << ", offset " << offset);
            Request asked{request(loops)};
            asked.offset = offset;
            const PlanResult result{half_loops(asked)};
            CHECK(result.refusal == Refusal::None);
            REQUIRE(result.plan.has_value());
            const Plan &plan{*result.plan};

            std::string why;
            const bool valid{is_valid(plan, asked, &why)};
            INFO(why);
            CHECK(valid);
            CHECK(plan.first_loop == 0);
            CHECK_FALSE(plan.end_ramps);
            CHECK(plan.end - plan.start == Approx(double(loops) * Length));

            std::vector<const Link *> joints;
            std::vector<std::vector<double>> crossings(loops - 1); // [i]: places between loops i and i + 1
            bool full_height{true};
            for (const Link &link : plan.links) {
                full_height = full_height && link.level_after == Level::Full;
                if (link.kind == LinkKind::Joint)
                    joints.push_back(&link);
                else {
                    CHECK(link.kind == LinkKind::Crossing);
                    crossings[std::min(link.from, link.to)].push_back(wrapped(link.at));
                }
            }
            CHECK(full_height);

            // One joint pair: onto the external and off it one lap and the overlap later, centred on 0.
            REQUIRE(joints.size() == 2);
            CHECK(joints[0]->from == loops - 2);
            CHECK(joints[0]->to == loops - 1);
            CHECK(joints[1]->from == loops - 1);
            CHECK(joints[1]->to == loops - 2);
            CHECK(joints[1]->at - joints[0]->at == Approx(Length + Overlap));
            CHECK(distance(joints[0]->at + Overlap / 2., 0.) < 1e-9);
            CHECK(crossings.back().empty());

            // Every internal pair crosses twice at one place. Next to the external it is the owner's
            // offset, further in 0 and the offset in turn: never moved.
            for (std::size_t pair = 0; pair + 2 < loops; ++pair) {
                INFO("pair " << pair);
                REQUIRE(crossings[pair].size() == 2);
                const double expected{(loops - 3 - pair) % 2 == 0 ? offset : 0.};
                CHECK(distance(crossings[pair][0], expected) < 1e-9);
                CHECK(distance(crossings[pair][1], expected) < 1e-9);
            }
        }
}

TEST_CASE("half_loops starts in the middle of the largest stretch free of joints", "[Routes][Topology]")
{
    const auto start_of = [](const std::size_t loops, const double offset) {
        Request asked{request(loops)};
        asked.offset = offset;
        const PlanResult result{half_loops(asked)};
        REQUIRE(result.plan.has_value());
        return wrapped(result.plan->start);
    };
    CHECK(start_of(2, Length / 2.) == Approx(Length / 2.));
    CHECK(start_of(3, Length / 2.) == Approx(Length / 4.));
    CHECK(start_of(4, Length / 4.) == Approx((Length / 4. + Length) / 2.));
    CHECK(start_of(5, 0.75 * Length) == Approx(0.375 * Length));
}

TEST_CASE("half_loops refuses what does not fit and moves nothing", "[Routes][Topology]")
{
    // 3 mm: the crossing next to the external would meet the joint. With 2 loops there is none.
    for (std::size_t loops = 2; loops <= 8; ++loops) {
        INFO("loops " << loops);
        Request close{request(loops)};
        close.offset = 3.;
        const PlanResult result{half_loops(close)};
        CHECK(result.plan.has_value() == (loops == 2));
        CHECK(result.refusal == (loops == 2 ? Refusal::None : Refusal::NoRoom));
        // The same distance before the seam.
        close.offset = Length - 3.;
        CHECK(half_loops(close).plan.has_value() == (loops == 2));
    }

    // The crossing next to the external needs half the overlap and half of both links.
    const double needed{Overlap / 2. + 5.};
    Request exact{request(3)};
    exact.offset = needed + 0.001;
    CHECK(half_loops(exact).plan.has_value());
    exact.offset = needed - 0.001;
    CHECK(half_loops(exact).refusal == Refusal::NoRoom);
    exact.offset = Length - needed - 0.001;
    CHECK(half_loops(exact).plan.has_value());
    exact.offset = Length - needed + 0.001;
    CHECK(half_loops(exact).refusal == Refusal::NoRoom);

    Request long_link{request(2)};
    long_link.shape.link = Length;
    long_link.shape.overlap = 0.75 * Length;
    CHECK(half_loops(long_link).refusal == Refusal::NoRoom);

    CHECK(half_loops(request(1)).refusal == Refusal::TooFewLoops);
}

TEST_CASE("half_loops measures overlap and room between the two loops of a link", "[Routes][Topology]")
{
    // Three loops whose external has 5 mm radius, as a contour and as a hole. Link and overlap are
    // measured on the middle line, so the overlap of 3.75 mm is longer on a contour of this size and
    // shorter around a hole.
    constexpr double spacing{0.41};
    for (const double side : {-1., 1.}) {
        INFO("side " << side);
        const auto length = [](const double radius) { return 2. * PI * radius; };
        const Request asked{{length(5. + side * 2. * spacing), length(5. + side * spacing), length(5.)},
                            length(5.) / 2., {5., 3.75, 3., 0., 12.}};
        const double overlap{3.75 * 5. / (5. + side * spacing / 2.)};
        CHECK(overlap == Approx(side < 0. ? 3.91 : 3.61).margin(0.01));

        const PlanResult result{half_loops(asked)};
        REQUIRE(result.plan.has_value());
        std::vector<double> joints;
        for (const Link &link : result.plan->links)
            if (link.kind == LinkKind::Joint)
                joints.push_back(link.at);
        REQUIRE(joints.size() == 2);
        CHECK(joints[1] - joints[0] == Approx(length(5.) + overlap));
        std::string why;
        const bool valid{is_valid(*result.plan, asked, &why)};
        INFO(why);
        CHECK(valid);
    }
}

TEST_CASE("is_valid asks an external joint for the overlap of the request", "[Routes][Topology]")
{
    const PlanResult result{half_loops(request(3))};
    REQUIRE(result.plan.has_value());

    Request wider{request(3)};
    wider.shape.overlap = 2. * Overlap;
    CHECK_FALSE(is_valid(*result.plan, wider));

    Request none{request(3)};
    none.shape.overlap = 0.;
    CHECK_FALSE(is_valid(*result.plan, none));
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

namespace {

// A thin wall with all loops as long as the external.
Request thin_request(const std::size_t internals, const double offset, const HoleSeam holes,
                     const std::optional<double> painted = std::nullopt)
{
    Request asked{request(internals + 2)};
    asked.offset = offset;
    asked.thin = ThinWall{holes, painted};
    return asked;
}

// The wall coordinates of the two links onto and off the external `loop`.
std::vector<double> joint_of(const Plan &plan, const std::size_t loop)
{
    std::vector<double> at;
    for (const Link &link : plan.links)
        if (link.kind == LinkKind::Joint && (link.from == loop || link.to == loop))
            at.push_back(link.at);
    return at;
}

} // namespace

TEST_CASE("half_loops on a thin wall: both externals joined, no joint moved", "[Routes][Topology]")
{
    for (const double offset : {0.5 * Length, 0.25 * Length, 0.1 * Length, 40., 0.75 * Length})
        for (const HoleSeam holes : {HoleSeam::Alternate, HoleSeam::SameAsOuter, HoleSeam::Opposite})
            for (std::size_t internals = 1; internals <= 4; ++internals) {
                INFO("internals " << internals << ", offset " << offset << ", holes " << int(holes));
                const Request asked{thin_request(internals, offset, holes)};
                const std::size_t loops{internals + 2};
                // D28: the joints alternate, so the hole's is where the crossing of its pair would be.
                const double place{holes == HoleSeam::Alternate ? (internals % 2 == 1 ? offset : 0.) :
                                   holes == HoleSeam::SameAsOuter ? 0. : Length / 2.};
                CHECK(distance(hole_joint_place(asked), place) < 1e-9);

                // What else is on the loop beside the hole: the other external's joint with one internal,
                // else the crossing to the next internal.
                const double other{internals == 1 ? 0. : (internals % 2 == 0 ? offset : 0.)};
                const bool fits{distance(place, other) > 1.};
                const PlanResult result{half_loops(asked)};
                CHECK(result.plan.has_value() == fits);
                CHECK(result.refusal == (fits ? Refusal::None : Refusal::NoRoom));
                if (!result.plan)
                    continue;
                const Plan &plan{*result.plan};

                std::string why;
                const bool valid{is_valid(plan, asked, &why)};
                INFO(why);
                CHECK(valid);
                CHECK(plan.first_loop >= 1);
                CHECK(plan.first_loop <= internals);
                CHECK(plan.end - plan.start == Approx(double(loops) * Length));

                const std::vector<double> contour{joint_of(plan, loops - 1)};
                const std::vector<double> hole{joint_of(plan, 0)};
                REQUIRE(contour.size() == 2);
                REQUIRE(hole.size() == 2);
                CHECK(contour[1] - contour[0] == Approx(Length + Overlap));
                CHECK(hole[1] - hole[0] == Approx(Length + Overlap));
                CHECK(distance(contour[0] + Overlap / 2., 0.) < 1e-9);
                CHECK(distance(hole[0] + Overlap / 2., place) < 1e-9);

                // Every internal pair crosses twice: next to the contour's external at the offset,
                // further in at 0 and the offset in turn.
                for (std::size_t pair = 1; pair + 2 < loops; ++pair) {
                    INFO("pair " << pair);
                    std::vector<double> at;
                    for (const Link &link : plan.links)
                        if (link.kind == LinkKind::Crossing && std::min(link.from, link.to) == pair)
                            at.push_back(link.at);
                    REQUIRE(at.size() == 2);
                    const double expected{(loops - 3 - pair) % 2 == 0 ? offset : 0.};
                    CHECK(distance(at[0], expected) < 1e-9);
                    CHECK(distance(at[1], expected) < 1e-9);
                }
            }
}

TEST_CASE("half_loops on a thin wall with one internal", "[Routes][Topology]")
{
    for (const HoleSeam holes : {HoleSeam::Alternate, HoleSeam::Opposite}) {
        INFO("holes " << int(holes));
        const PlanResult result{half_loops(thin_request(1, Length / 2., holes))};
        REQUIRE(result.plan.has_value());
        CHECK(result.plan->first_loop == 1);
        const double start{wrapped(result.plan->start)};
        CHECK((start == Approx(Length / 4.) || start == Approx(3. * Length / 4.)));
        REQUIRE(joint_of(*result.plan, 0).size() == 2);
        REQUIRE(joint_of(*result.plan, 2).size() == 2);
        CHECK(distance(joint_of(*result.plan, 2)[0] + Overlap / 2., 0.) < 1e-9);
        CHECK(distance(joint_of(*result.plan, 0)[0] + Overlap / 2., Length / 2.) < 1e-9);
    }
    // Both joints would lie on the internal at the same place.
    CHECK(half_loops(thin_request(1, Length / 2., HoleSeam::SameAsOuter)).refusal == Refusal::NoRoom);
    // No internal at all.
    CHECK(half_loops(thin_request(0, Length / 2., HoleSeam::Alternate)).refusal == Refusal::TooFewLoops);
}

TEST_CASE("half_loops on a thin wall: a painted hole seam wins over the menu", "[Routes][Topology]")
{
    for (const HoleSeam holes : {HoleSeam::Alternate, HoleSeam::SameAsOuter, HoleSeam::Opposite})
        for (const double painted : {20., 60., Length - 30., Length + 40.}) {
            INFO("holes " << int(holes) << ", painted " << painted);
            for (std::size_t internals = 1; internals <= 3; ++internals) {
                const Request asked{thin_request(internals, Length / 2., holes, painted)};
                CHECK(hole_joint_place(asked) == Approx(wrapped(painted)));
                const PlanResult result{half_loops(asked)};
                REQUIRE(result.plan.has_value());
                REQUIRE(joint_of(*result.plan, 0).size() == 2);
                CHECK(distance(joint_of(*result.plan, 0)[0] + Overlap / 2., painted) < 1e-9);
                std::string why;
                const bool valid{is_valid(*result.plan, asked, &why)};
                INFO(why);
                CHECK(valid);
            }
        }
    // Too close to the other external's joint on the one internal: nothing is moved.
    CHECK(half_loops(thin_request(1, Length / 2., HoleSeam::Alternate, 3.)).refusal == Refusal::NoRoom);
    CHECK(half_loops(thin_request(1, Length / 2., HoleSeam::Alternate, Length - 3.)).refusal == Refusal::NoRoom);
}

TEST_CASE("half_loops never gives a plan which covers a loop twice", "[Routes][Topology]")
{
    // Offsets up to the whole length, also just short of it, where the crossing falls inside a joint.
    for (double offset = 0.25; offset < Length; offset += 0.25)
        for (std::size_t internals = 0; internals <= 4; ++internals) {
            for (const bool thin : {false, true}) {
                Request asked{thin ? thin_request(internals, offset, HoleSeam::Alternate) : request(internals + 2)};
                asked.offset = offset;
                const PlanResult result{half_loops(asked)};
                if (result.plan) {
                    INFO("internals " << internals << ", offset " << offset << ", thin " << thin);
                    std::string why;
                    const bool valid{is_valid(*result.plan, asked, &why)};
                    INFO(why);
                    REQUIRE(valid);
                }
            }
        }
}

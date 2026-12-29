// Arachne 3D, stage 0, STEP-02: the bead model of bead_model_3d.hpp. Its controls must be able to fail: each of the
// three of the plan is a case in which a wrong model reads "full".
//
// Two requirements of the plan are not met. Their checks keep the plan's numbers and are tagged [!shouldfail]: the
// circle of the unbroken line, and the disagreement d with the existing models. The model is therefore not frozen and
// gives no verdict on a join.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "bead_model_3d.hpp"
#include "route_bead.hpp"

using namespace RouteTest::Bead3d;
using Catch::Approx;

namespace {

constexpr double H{0.15};  // mm, layer height
constexpr double W{0.42};  // mm, spacing of a 0.45 line, on whole columns
constexpr double Pi{3.14159265358979323846};

struct At
{
    double n, z, section;
};

// A pass along the wall from `from` to `to`, mm, with a node every 0.05 mm.
Pass pass_of(const Frame &frame, const double from, const double to, const std::function<At(double)> &at,
    const double layer = H)
{
    Pass pass{{}, layer};
    const int count{std::max(1, int(std::ceil(std::abs(to - from) / 0.05)))};
    for (int i = 0; i <= count; ++i) {
        const double s{from + (to - from) * i / count};
        const At here{at(s)};
        const RouteTest::Bead3d::Place point{frame.to_plan(s, here.n)};
        pass.nodes.push_back({point.x, point.y, here.z, here.section});
    }
    return pass;
}

Pass level_line(const Frame &frame, const double n, const double width, const double from, const double to,
    const double z = H, const double layer = H)
{
    return pass_of(frame, from, to, [=](double) { return At{n, z, width * layer}; }, layer);
}

double ramp(const double s, const double length) { return std::clamp(s / length, 0., 1.); }

// W4: one line which climbs at the same place in every layer. The layer below the floor is full. The first climb
// brings only its upper wedge (the start of the second layer), so that layers 0..H and H..2H can be read.
std::vector<Pass> climbs(const Frame &frame, const double length)
{
    const double full{W * H};
    std::vector<Pass> passes;
    passes.push_back(pass_of(frame, 0., length + 3., [=](const double s) {
        return At{0., H * ramp(s, length), full * ramp(s, length)};
    }));
    for (const int layer : {1, 2})
        passes.push_back(pass_of(frame, -3., length + 3., [=](const double s) {
            return At{0., H * layer + H * ramp(s, length), full};
        }));
    return passes;
}

Model model_of(const std::vector<Pass> &passes, const Reading &reading, const Region &region, const Frame &frame = {},
    const Printer &printer = {}, const double align = -W / 2.)
{
    Model model{printer, frame, region, 0., align};
    for (const Pass &pass : passes)
        model.lay(pass, reading);
    return model;
}

std::array<Model, 4> four(const std::function<Model(const Reading &)> &make)
{
    std::array<std::optional<Model>, 4> made;
    tbb::parallel_for(0, 4, [&](const int i) { made[i].emplace(make(FourReadings[i])); });
    return {std::move(*made[0]), std::move(*made[1]), std::move(*made[2]), std::move(*made[3])};
}

} // namespace

TEST_CASE("Bead 3D: put in is what is found and what finds no room", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    // An unbroken line; a climb; far too much plastic on a narrow model, which has to overflow.
    const std::vector<std::pair<std::vector<Pass>, Region>> cases{
        {{level_line(straight, 0., W, -3., 8.)}, {-4., 9., -1.2, 1.2}},
        {climbs(straight, 5.), {-4., 9., -1.2, 1.2}},
        {{pass_of(straight, 0., 3., [](double) { return At{0., H, 30. * W * H}; })}, {-2., 5., -0.7, 0.7}}};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const std::array<Model, 4> models{four([&](const Reading &reading) {
            return model_of(cases[i].first, reading, cases[i].second);
        })};
        for (std::size_t r = 0; r < models.size(); ++r) {
            INFO("case " << i << ", " << name_of(FourReadings[r]));
            double over{0.};
            for (const Overflow &left : models[r].overflow())
                over += left.volume;
            REQUIRE(models[r].put_in() > 0.);
            CHECK(std::abs(models[r].put_in() - models[r].found() - over) <= 0.001 * models[r].put_in());
            if (i == 2)
                CHECK(over > 0.2 * models[r].put_in());
            else
                CHECK(over == 0.);
        }
    }
}

namespace {

// An unbroken line in the four readings: the lowest fill of the layer and of its halves.
std::array<double, 4> unbroken(const Frame &frame)
{
    const std::array<Model, 4> models{four([&](const Reading &reading) {
        return model_of({level_line(frame, 0., W, -3., 8.)}, reading, {-3.5, 8.5, -1.2, 1.2}, frame);
    })};
    std::array<double, 4> lowest;
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        lowest[r] = std::min({models[r].fill({0., W}, 0., H, 0., 5.), models[r].fill({0., W}, 0., H / 2., 0., 5.),
            models[r].fill({0., W}, H / 2., H, 0., 5.)});
        CHECK(models[r].sink() <= 0.001);
        CHECK_FALSE(models[r].older_marked());
        // The faces lie half a spacing beside the path.
        for (const int side : {-1, 1})
            for (const double edge : models[r].edge(H / 2., side, 1., 4.))
                CHECK(edge == Approx(side * W / 2.).margin(0.02));
    }
    return lowest;
}

} // namespace

TEST_CASE("Bead 3D: an unbroken line is full along x and at 45 degrees", "[Arachne3D][Bead3D]")
{
    const std::array<double, 4> along{unbroken(Frame{})}, slant{unbroken(Frame{Pi / 4., 0.})};
    for (std::size_t r = 0; r < 4; ++r) {
        INFO(name_of(FourReadings[r]));
        CHECK(along[r] >= 0.998);
        CHECK(slant[r] >= 0.998);
        CHECK(std::abs(along[r] - slant[r]) <= 0.005);
    }
}

// NOT MET with the plan's columns of 0.01 mm: 0.9960 in the plan readings, 0.9908 in the older ones (halves of the
// layer), and so up to 0.0092 from the straight line. It is the size of the columns: with 0.0025 mm the same circle
// reads 0.9984 or more.
TEST_CASE("Bead 3D: an unbroken line is full on a circle of 10 mm radius", "[Arachne3D][Bead3D][!shouldfail]")
{
    const std::array<double, 4> along{unbroken(Frame{})}, bent{unbroken(Frame{0., 10.})};
    for (std::size_t r = 0; r < 4; ++r) {
        INFO(name_of(FourReadings[r]));
        CHECK(bent[r] >= 0.998);
        CHECK(std::abs(along[r] - bent[r]) <= 0.005);
    }
}

namespace {

// One line which climbs a layer within `length` mm, on the climbs of the layers below as they stand: full up to the
// climb's own height. Two layers of it are laid.
Model climb_over_climb(const Reading &reading, const double length = 5.)
{
    const Frame straight;
    Model model{Printer{}, straight, {-4., 9., -1.2, 1.2}, 0., -W / 2.};
    model.prefill([=](const double s, const double n) {
        return std::pair{0., std::abs(n) < W / 2. ? H * ramp(s, length) : 0.};
    });
    for (const int layer : {1, 2})
        model.lay(pass_of(straight, -3., 8.,
                      [=](const double s) { return At{0., H * layer + H * ramp(s, length), W * H}; }),
            reading);
    return model;
}

// The lowest half layer of the two layers from 0.
double lowest_of(const Model &model)
{
    double lowest{1e9};
    for (int level = 0; level < 4; ++level)
        lowest = std::min(lowest, model.fill({0., W}, level * H / 2., (level + 1) * H / 2., -1.5, 6.5));
    return lowest;
}

} // namespace

TEST_CASE("Bead 3D: a climb over an equal climb is full", "[Arachne3D][Bead3D]")
{
    const std::array<Model, 4> models{four([](const Reading &reading) { return climb_over_climb(reading); })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        CHECK(lowest_of(models[r]) >= 0.998);
        CHECK(models[r].sink() <= 0.001);
    }
    // The control which shows that this case can fail: filled up to the nozzle's height of the moment, not up to the
    // height of the path at each place, plastic is missing although none is.
    for (const Depth depth : {Depth::Kind, Depth::Strict})
        CHECK(lowest_of(climb_over_climb({depth, Ahead::Plan, true})) < 0.995);
}

// Recorded, not judged here (case W5 of STEP-03): the first climb of all, laid on a flat floor with its flow from
// nothing, followed by the same two layers. In the plan readings its bead comes out narrow where the room under it
// grows, and with no depth below the path (strict) what it leaves out stays empty.
TEST_CASE("Bead 3D: a first climb with its flow from nothing, recorded", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    const std::array<Model, 4> models{four([&](const Reading &reading) {
        return model_of(climbs(straight, 5.), reading, {-4., 9., -1.2, 1.2});
    })};
    const std::array<double, 4> recorded{0.9762, 1., 0.9260, 1.};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        CHECK(lowest_of(models[r]) == Approx(recorded[r]).margin(0.001));
    }
}

TEST_CASE("Bead 3D: control 1, plastic of one layer under a nozzle one and a half layers high", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    const std::array<Model, 4> models{four([&](const Reading &reading) {
        return model_of({pass_of(straight, -3., 8., [](double) { return At{0., 1.5 * H, W * H}; })}, reading,
            {-3.5, 8.5, -1.2, 1.2});
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        const double fill{models[r].fill({0., W}, 0., 1.5 * H, 0., 5.)};
        CHECK(fill < 0.75);
        CHECK(fill > 0.55); // two thirds: nothing is lost
    }
}

TEST_CASE("Bead 3D: control 2, a slot which the plastic fits only if it runs down", "[Arachne3D][Bead3D]")
{
    // A slot 0.21 mm wide and 0.225 mm deep, a finished line on one side, open on the other, and exactly its plastic.
    const Frame straight;
    constexpr double Width{0.21}, Depth_{0.225};
    const std::array<Model, 4> models{four([&](const Reading &reading) {
        Model model{Printer{}, straight, {-3.5, 8.5, -1.2, 1.2}, 0., -Width / 2.};
        model.prefill([](double, const double n) {
            return std::pair{0., n > Width / 2. && n < 0.6 ? Depth_ : 0.};
        });
        model.lay(pass_of(straight, -3., 8., [](double) { return At{0., Depth_, Width * Depth_}; }), reading);
        return model;
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        const bool kind{FourReadings[r].depth == Depth::Kind};
        if (kind) {
            CHECK(models[r].fill({0., Width}, 0., Depth_, 0., 5.) >= 0.99);
            const Gap gap{models[r].narrowest(0., 5.)};
            CHECK(gap.width == Approx(Width).margin(0.03));
            CHECK(gap.depth == Approx(Depth_).margin(0.005));
            CHECK(gap.length == Approx(5.).margin(0.1));
        } else {
            // The lower half of the layer, in the middle of the slot.
            CHECK(models[r].fill({0., Width / 3.}, 0., H / 2., 0., 5.) <= 0.75);
        }
    }
}

TEST_CASE("Bead 3D: control 3, a path which slides off the wedge it has to fill", "[Arachne3D][Bead3D]")
{
    // A wedge open over the whole width of a line, a finished line on one side of it, nothing on the other. The pass
    // brings exactly the plastic of the wedge and slides one line towards the open side.
    const Frame straight;
    constexpr double Long{5.};
    const std::array<Model, 4> models{four([&](const Reading &reading) {
        Model model{Printer{}, straight, {-3.5, 8.5, -1.2, 1.5}, 0., -W / 2.};
        model.prefill([](const double s, const double n) {
            if (n < -W / 2.)
                return std::pair{0., H};
            return std::pair{0., n < W / 2. ? H * (1. - ramp(s, Long)) : 0.};
        });
        model.lay(pass_of(straight, 0., Long,
                      [](const double s) { return At{W * ramp(s, Long), H, W * H * ramp(s, Long)}; }),
            reading);
        return model;
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        if (FourReadings[r].depth == Depth::Kind)
            CHECK(models[r].fill({0., W}, 0., H, 1., Long) < 0.9);
    }
}

TEST_CASE("Bead 3D: a slot under a finished bead stays empty", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    const std::array<Model, 4> models{four([&](const Reading &reading) {
        Model model{Printer{}, straight, {-3.5, 8.5, -1.2, 1.2}, 0., -W / 2.};
        // A bead lies over an empty slot: nothing from 0 to H, plastic from H to 1.5 H.
        model.slab([](double, const double n) {
            return std::abs(n) < W / 2. ? std::pair{H, 1.5 * H} : std::pair{0., 0.};
        });
        model.lay(pass_of(straight, -3., 8., [](double) { return At{0., 2. * H, W * H / 2.}; }), reading);
        return model;
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(FourReadings[r]));
        CHECK(models[r].fill({0., W}, 0., H, 0., 5.) == Approx(0.).margin(1e-6));
        CHECK(models[r].fill({0., W}, H, 2. * H, 0., 5.) >= 0.99);
    }
}

TEST_CASE("Bead 3D: the nozzle which goes into plastic beside it is seen", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    // A line at full height, then beside it a pass which goes down to half the layer: its flat lies over the first.
    for (const Ahead ahead : {Ahead::Plan, Ahead::Older}) {
        const Model model{model_of({level_line(straight, 0., W, -3., 8.),
                                       pass_of(straight, -3., 8.,
                                           [](double) { return At{W, H / 2., W * H / 2.}; })},
            {Depth::Kind, ahead}, {-3.5, 8.5, -1.2, 1.5})};
        CHECK(model.sink() == Approx(H / 2.).margin(0.002));
    }
    // A pass which climbs is not in its own way, one which goes down is.
    const Model up{model_of(climbs(straight, 5.), FourReadings[0], {-4., 9., -1.2, 1.2})};
    CHECK(up.sink() <= 0.001);
    const Model down{model_of({pass_of(straight, -3., 8.,
                                 [](const double s) { return At{0., H - H / 2. * ramp(s, 1.), W * H / 2.}; })},
        FourReadings[0], {-4., 9., -1.2, 1.2})};
    CHECK(down.sink() > 0.02);
}

// Arachne3D2 (2026-12-29-arachne3d2-design.md) needs the same model: one smoke case for each of its own needs.
TEST_CASE("Bead 3D: lines of other widths, a turn, an infill line along a wall and a window of 1 mm",
    "[Arachne3D][Bead3D]")
{
    const Frame straight;
    // Five lines from 0.34 to 0.9 mm side by side, each full.
    const std::array<double, 5> widths{0.34, 0.9, 0.42, 0.64, 0.5};
    std::vector<Pass> passes;
    std::vector<Lane> lanes;
    double edge{-W / 2.};
    for (const double width : widths) {
        lanes.push_back({edge + width / 2., width});
        passes.push_back(level_line(straight, edge + width / 2., width, -3., 8.));
        edge += width;
    }
    for (const Depth depth : {Depth::Kind, Depth::Strict}) {
        const Model model{model_of(passes, {depth, Ahead::Plan}, {-3.5, 8.5, -1.2, 4.})};
        for (const Lane &lane : lanes) {
            INFO("lane of " << lane.width << " mm");
            CHECK(model.fill(lane, 0., H, 0., 5.) >= 0.99);
            CHECK(model.fill(lane, 0., H, 0., 5., 1.) >= model.fill(lane, 0., H, 0., 5., 0.25) - 1e-9);
        }
    }
    // A line which turns back beside itself: no older reading at the turn.
    Pass turn{{}, H};
    for (int i = 0; i <= 100; ++i)
        turn.nodes.push_back({-3. + 8. * i / 100., 0., H, W * H});
    for (int i = 1; i <= 20; ++i) {
        const double angle{-Pi / 2. + Pi * i / 20.};
        turn.nodes.push_back({5. + W / 2. * std::cos(angle), W / 2. + W / 2. * std::sin(angle), H, W * H});
    }
    for (int i = 1; i <= 100; ++i)
        turn.nodes.push_back({5. - 8. * i / 100., W, H, W * H});
    for (const Ahead ahead : {Ahead::Plan, Ahead::Older}) {
        const Model model{model_of({turn}, {Depth::Kind, ahead}, {-3.5, 6.5, -1.2, 1.6})};
        CHECK(model.older_marked() == (ahead == Ahead::Older));
        CHECK(model.fill({0., W}, 0., H, 0., 3.) >= 0.99);
        CHECK(model.fill({W, W}, 0., H, 0., 3.) >= 0.99);
    }
    // An infill line which comes to a wall at 45 degrees and runs on along it.
    Pass joined{{}, H};
    for (int i = 0; i <= 100; ++i)
        joined.nodes.push_back({-3. + 3. * i / 100., W + 3. - 3. * i / 100., H, W * H});
    for (int i = 1; i <= 100; ++i)
        joined.nodes.push_back({5. * i / 100., W, H, W * H});
    const Model model{model_of({level_line(straight, 0., W, -3., 8.), joined}, FourReadings[0],
        {-3.5, 6.5, -1.2, 4.})};
    CHECK(model.fill({W, W}, 0., H, 1., 4.) >= 0.99);
    CHECK(model.fill({0., W}, 0., H, 1., 4.) >= 0.99);
}

// The known cases which set d, the disagreement of the models: the walls of test_route_joint_flow.cpp at links of 3
// and 5 mm and the ramp of the hole walls, in the kind readings against the existing models of route_bead.hpp.
namespace {

namespace Routes = Slic3r::GCode::Routes;
namespace HoleWalls = Slic3r::GCode::HoleWalls;

struct Known
{
    std::string name;
    std::vector<RouteTest::BeadMove> moves;
    RouteTest::BeadWall wall;
    // The heights which are read, of each line.
    std::array<std::pair<double, double>, 2> bands;
};

// The walls of test_route_joint_flow.cpp, lines from the outer face inwards; `thin`: the innermost is a hole's.
struct WallOf
{
    const char *name;
    std::vector<double> spacings;
    bool thin;
};

std::optional<Known> route_case(const WallOf &wall_of, const double link, const bool half_loops)
{
    using namespace Slic3r;
    constexpr double HalfSide{30.};
    RouteTest::BeadWall wall{{}, H, 0., 0.};
    std::vector<Routes::LoopLine> loops(wall_of.spacings.size());
    double inset{0.};
    for (std::size_t i = 0; i < wall_of.spacings.size(); ++i) {
        const double spacing{wall_of.spacings[i]};
        inset += i == 0 ? 0. : (wall_of.spacings[i - 1] + spacing) / 2.;
        const double half{HalfSide - inset};
        const bool face{i == 0 || (wall_of.thin && i + 1 == wall_of.spacings.size())};
        const ExtrusionAttributes attributes{face ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter,
            ExtrusionFlow{H * spacing, float(spacing + H * (1. - Pi / 4.)), float(H)}};
        const std::vector<Vec2d> square{
            {0., -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}, {0., -half}};
        loops[wall_of.spacings.size() - 1 - i] = Routes::make_loop_line(
            square, std::vector<ExtrusionAttributes>(square.size() - 1, attributes));
        wall.lines.push_back({-HalfSide + inset, spacing});
    }
    Routes::Request request{{}, 0., {link, 0.75, 3., 0., 12., true}};
    for (const Routes::LoopLine &loop : loops)
        request.lengths.push_back(loop.arc.back());
    request.offset = request.lengths.back() / 2.;
    wall.from = std::min(-9., -(link + 3.5));
    wall.to = std::max(9., 3. + link + 3.5);
    if (wall_of.thin)
        request.thin = Routes::ThinWall{};
    const Routes::PlanResult planned{
        half_loops ? Routes::half_height_half_loops(request) : Routes::half_height(request)};
    if (!planned.plan)
        return std::nullopt;
    const std::optional<Routes::Built> built{Routes::build(loops, *planned.plan, request.shape, 0.)};
    if (!built)
        return std::nullopt;
    Known known{std::string{wall_of.name} + (half_loops ? " half loops" : "") + ", link " + std::to_string(int(link)),
        {}, wall, {std::pair{0., H / 2.}, std::pair{H / 2., H}}};
    for (std::size_t i = 1; i < built->samples.size(); ++i) {
        const Routes::Sample &from{built->samples[i - 1]}, &to{built->samples[i]};
        known.moves.push_back({from.point.x(), from.point.y(), from.z * H, to.point.x(), to.point.y(), to.z * H,
            to.section});
    }
    return known;
}

double line_section(const double width, const double height) { return height * (width - height * (1. - Pi / 4.)); }

// The ramped infill line of test_hole_walls.cpp. `layer`: of the walls, `height`: of the line.
Known ramp_case(const double layer, const double height, const double length, const double level)
{
    using namespace Slic3r;
    const HoleWalls::RampShape shape;
    const double section{line_section(0.45, height)}, at{10.};
    const HoleWalls::Ramp ramp{at - length - shape.lead - level, length, layer / 2.};
    const HoleWalls::RampMoves moves{HoleWalls::ramp_moves(
        {Slic3r::Point::new_scale(0., 0.), Slic3r::Point::new_scale(15., 0.)}, ramp, at, section, height, shape)};
    const double drop{layer / 2.};
    Known known{"ramp " + std::to_string(layer) + "/" + std::to_string(height) + ", " + std::to_string(length) + "/" +
            std::to_string(level),
        {}, {{{0., section / height}}, height, ramp.from - 0.5, at + 0.5},
        {std::pair{0., height - drop}, std::pair{height - drop, height}}};
    known.moves.push_back({0., 0., height, ramp.from, 0., height, section});
    for (const std::vector<HoleWalls::RampMove> *pass : {&moves.down, &moves.back, &moves.forward})
        for (std::size_t i = 1; i < pass->size(); ++i) {
            const HoleWalls::RampMove &a{(*pass)[i - 1]}, &b{(*pass)[i]};
            known.moves.push_back(
                {a.to.x(), a.to.y(), height - a.below, b.to.x(), b.to.y(), height - b.below, b.section});
        }
    known.moves.push_back({at, 0., height, 15., 0., height, section});
    return known;
}

std::vector<Known> known_cases()
{
    const std::vector<WallOf> walls{{"pot", {0.42, 0.64, 0.42}, true}, {"thick 2", {0.42, 0.42}, false},
        {"2 .42/.45", {0.42, 0.45}, false}, {"2 .42/.64", {0.42, 0.64}, false}, {"3 .42/.64", {0.42, 0.64, 0.64}, false},
        {"2x.64", {0.64, 0.64}, false}, {"thick 3", {0.42, 0.42, 0.42}, false},
        {"thick 5", {0.42, 0.42, 0.42, 0.42, 0.42}, false}, {"thin 4", {0.42, 0.42, 0.42, 0.42}, true},
        {"thin 3", {0.42, 0.42, 0.42}, true}, {"thin .42/.45/.42", {0.42, 0.45, 0.42}, true},
        {"thin 3x.64", {0.64, 0.64, 0.64}, true}};
    std::vector<Known> result;
    for (const double link : {3., 5.}) {
        for (const WallOf &wall : walls)
            if (std::optional<Known> known{route_case(wall, link, false)})
                result.push_back(std::move(*known));
        if (std::optional<Known> known{route_case(walls.front(), link, true)})
            result.push_back(std::move(*known));
    }
    for (const auto &[layer, height] :
        std::vector<std::pair<double, double>>{{0.15, 0.30}, {0.15, 0.15}, {0.20, 0.20}, {0.20, 0.40}})
        for (const double length : {1.5, 3.})
            for (const double level : {0.4, 0.75, 1.4})
                result.push_back(ramp_case(layer, height, length, level));
    return result;
}

// The moves as passes: a new one where the path jumps or turns back.
std::vector<Pass> passes_of(const Known &known, const double margin)
{
    std::vector<Pass> passes;
    const RouteTest::BeadMove *last{nullptr};
    const double low{known.wall.lines.front().centre}, high{known.wall.lines.back().centre};
    for (const RouteTest::BeadMove &move : known.moves) {
        const double length{std::hypot(move.x1 - move.x0, move.y1 - move.y0)};
        if (length <= 0. || std::max(move.x0, move.x1) < known.wall.from - margin ||
            std::min(move.x0, move.x1) > known.wall.to + margin || std::max(move.y0, move.y1) < low - 2. ||
            std::min(move.y0, move.y1) > high + 2.)
            continue;
        bool follows{last != nullptr && std::abs(last->x1 - move.x0) < 1e-6 && std::abs(last->y1 - move.y0) < 1e-6 &&
            std::abs(last->z1 - move.z0) < 1e-6};
        if (follows)
            follows = (last->x1 - last->x0) * (move.x1 - move.x0) + (last->y1 - last->y0) * (move.y1 - move.y0) >= 0.;
        if (!follows)
            passes.push_back({{{move.x0, move.y0, move.z0, move.section}}, known.wall.layer});
        else
            passes.back().nodes.push_back({move.x0, move.y0, move.z0, move.section}); // the section changes here
        passes.back().nodes.push_back({move.x1, move.y1, move.z1, move.section});
        last = &move;
    }
    return passes;
}

// Of the new model in the kind readings: per line and band, for plan and older.
std::vector<double> new_fills(const Known &known, const double column)
{
    constexpr double Margin{3.5};
    const double low{known.wall.lines.front().centre - known.wall.lines.front().width / 2.};
    const double high{known.wall.lines.back().centre + known.wall.lines.back().width / 2.};
    const std::vector<Pass> passes{passes_of(known, Margin)};
    std::vector<double> result;
    for (const Ahead ahead : {Ahead::Plan, Ahead::Older}) {
        Printer printer;
        printer.column = column;
        const Model model{model_of(passes, {Depth::Kind, ahead},
            {known.wall.from - Margin, known.wall.to + Margin, low - 0.9, high + 0.9}, {}, printer, low)};
        for (const RouteTest::BeadLine &line : known.wall.lines)
            for (const auto &[from_z, to_z] : known.bands)
                result.push_back(model.fill({line.centre, line.width}, from_z, to_z, known.wall.from, known.wall.to));
    }
    return result;
}

std::vector<double> existing_fills(const Known &known)
{
    std::vector<double> result;
    for (const bool plan : {true, false}) {
        const RouteTest::bead_detail::Grid grid{plan ?
                RouteTest::bead_detail::plan_grid(known.moves, known.wall) :
                RouteTest::bead_detail::older_grid(known.moves, known.wall)};
        for (const RouteTest::BeadLine &line : known.wall.lines)
            for (const auto &[from_z, to_z] : known.bands)
                result.push_back(RouteTest::band_fill(grid, known.wall, line, from_z, to_z));
    }
    return result;
}

} // namespace

// NOT MET: at most 0.005 is asked, 0.0615 is found (and 0.0169 when the columns are halved). The causes, measured once
// with this model on columns of 0.0025 mm and the existing ones on half their cells and steps (which changes them by at
// most 0.0043):
// - Older reading, walls 0.062, ramps 0.019. The plan's older reading gives a column to the piece of the pass nearest to
//   it, so beside a path which slants (a link, up to about 30 degrees) the slices lie across the path. The existing
//   older model cuts the wall itself, across x. With the slices cut across the wall the new model differs by 0.012.
// - Plan reading, walls 0.0069: the plan's own change of rule (up to the height of the path at each place, not of the
//   nozzle at that moment); with the old rule 0.0030. Ramps 0.0056, and 0.0051 with the old rule.
TEST_CASE("Bead 3D: the disagreement with the existing models over the known cases", "[Arachne3D][Bead3D][!shouldfail]")
{
    const std::vector<Known> cases{known_cases()};
    REQUIRE(cases.size() >= 40);
    struct Result
    {
        std::vector<double> fine, existing, halved;
    };
    std::vector<Result> results(cases.size());
    tbb::parallel_for(std::size_t(0), cases.size(), [&](const std::size_t i) {
        results[i] = {new_fills(cases[i], 0.01), existing_fills(cases[i]), new_fills(cases[i], 0.005)};
    });
    double apart{0.}, halving{0.};
    std::string at_apart, at_halving;
    const char *out{std::getenv("A3D_OUT")};
    std::FILE *table{out ? std::fopen((std::string{out} + "/known-cases.tsv").c_str(), "w") : nullptr};
    if (table)
        std::fprintf(table, "case\tmodel\tline\tband\tnew\texisting\tcells halved\n");
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const std::size_t half{results[i].fine.size() / 2};
        for (std::size_t k = 0; k < results[i].fine.size(); ++k) {
            const double fine{results[i].fine[k]};
            // A share over 1 is plastic of a neighbour, or of a line combined over two layers; full is full.
            const double difference{std::abs(std::min(fine, 1.) - std::min(results[i].existing[k], 1.))};
            const double change{std::abs(std::min(fine, 1.) - std::min(results[i].halved[k], 1.))};
            const std::string where{cases[i].name + (k < half ? ", plan" : ", older") + ", line " +
                std::to_string(k % half / 2) + " band " + std::to_string(k % 2)};
            if (difference > apart)
                apart = difference, at_apart = where;
            if (change > halving)
                halving = change, at_halving = where;
            if (table)
                std::fprintf(table, "%s\t%s\t%zu\t%zu\t%.4f\t%.4f\t%.4f\n", cases[i].name.c_str(),
                    k < half ? "plan" : "older", k % half / 2, k % 2, fine, results[i].existing[k], results[i].halved[k]);
        }
    }
    if (table) {
        std::fprintf(table, "# largest against the existing models\t%.4f\t%s\n# largest when halved\t%.4f\t%s\n",
            apart, at_apart.c_str(), halving, at_halving.c_str());
        std::fclose(table);
    }
    INFO("against the existing models " << apart << " at " << at_apart);
    INFO("cells halved " << halving << " at " << at_halving);
    CHECK(apart <= 0.005);
    CHECK(halving <= 0.005);
}

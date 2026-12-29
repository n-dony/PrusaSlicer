// Arachne 3D, stage 0, STEP-02 (plan rev 4): the bead model of bead_model_3d.hpp. Its controls must be able to fail:
// each of the three of the plan is a case in which a wrong model reads "full", and the resolution tests show that the
// model can tell a line of 99 % from its neighbours, on a plain line and on the links and ramps of today.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <oneapi/tbb/parallel_for.h>
#include <oneapi/tbb/task_arena.h>

#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "bead_model_3d.hpp"
#include "route_bead.hpp"
#include "route_bead_half.hpp"

using namespace RouteTest::Bead3d;
using Catch::Approx;

namespace {

constexpr double H{0.15};  // mm, layer height
constexpr double W{0.42};  // mm, spacing of a 0.45 line, on whole columns
constexpr double Pi{3.14159265358979323846};
// A model of a long wall holds about 1 GB with columns of 0.0025 mm and 3 GB, up to 6, with 0.00125: not more of them at
// once than this.
constexpr int AtOnce{12};

void side_by_side(const std::size_t count, const std::function<void(std::size_t)> &run)
{
    tbb::task_arena arena{AtOnce};
    arena.execute([&] { tbb::parallel_for(std::size_t(0), count, run); });
}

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
    const double z = H, const double layer = H, const double flow = 1.)
{
    return pass_of(frame, from, to, [=](double) { return At{n, z, flow * width * layer}; }, layer);
}

double ramp(const double s, const double length) { return std::clamp(s / length, 0., 1.); }

// The first climb of all: one line which climbs at the same place in every layer, the first of them on a flat floor
// with its flow from nothing (only its upper wedge, the start of the second layer), then two whole layers.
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

std::vector<std::optional<Model>> each_reading(const std::function<Model(const Reading &)> &make)
{
    std::vector<std::optional<Model>> made(Readings.size());
    side_by_side(Readings.size(), [&](const std::size_t i) { made[i].emplace(make(Readings[i])); });
    return made;
}

const std::array<std::pair<const char *, Frame>, 5> LineFrames{{{"along x", {}}, {"at 30 degrees", {Pi / 6., 0.}},
    {"at 45 degrees", {Pi / 4., 0.}}, {"circle of 10 mm", {0., 10.}}, {"circle of 3 mm", {0., 3.}}}};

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
        const auto models{each_reading([&](const Reading &reading) {
            return model_of(cases[i].first, reading, cases[i].second);
        })};
        for (std::size_t r = 0; r < models.size(); ++r) {
            INFO("case " << i << ", " << name_of(Readings[r]));
            double over{0.};
            for (const Overflow &left : models[r]->overflow())
                over += left.volume;
            REQUIRE(models[r]->put_in() > 0.);
            CHECK(std::abs(models[r]->put_in() - models[r]->found() - over) <= 0.001 * models[r]->put_in());
            if (i == 2)
                CHECK(over > 0.2 * models[r]->put_in());
            else
                CHECK(over == 0.);
        }
    }
}

// An unbroken line at full flow and with 0.5, 1 and 2 % too little plastic, whole and in each half layer. In plan it has
// to stand clear of the bar at the largest error of calculation; in older only of 0.97, that reading's one use.
TEST_CASE("Bead 3D: an unbroken line is full, and a little less plastic is seen as such", "[Arachne3D][Bead3D]")
{
    const std::array<double, 4> missing{0., 0.005, 0.01, 0.02};
    const std::array<std::pair<double, double>, 3> bands{{{0., H}, {0., H / 2.}, {H / 2., H}}};
    // By reading and band, the value of each frame at full flow.
    std::array<std::array<std::vector<double>, 3>, 3> full;
    std::array<double, 2> worst{0., 0.}; // of too little plastic read wrong: plan, older
    for (const auto &[name, frame] : LineFrames) {
        for (const double less : missing) {
            const auto models{each_reading([&, frame = frame](const Reading &reading) {
                return model_of({level_line(frame, 0., W, -3., 8., H, H, 1. - less)}, reading, {-3.5, 8.5, -1.2, 1.2},
                    frame);
            })};
            for (std::size_t r = 0; r < models.size(); ++r) {
                const Model &model{*models[r]};
                const bool older{Readings[r].ahead == Ahead::Older};
                INFO(name << ", " << name_of(Readings[r]) << ", " << 100. * less << " % less");
                for (std::size_t b = 0; b < bands.size(); ++b) {
                    INFO("from " << bands[b].first << " to " << bands[b].second);
                    const double fill{model.fill({0., W}, bands[b].first, bands[b].second, 0., 5.)};
                    if (less == 0.) {
                        CHECK(fill >= (older ? 0.98 : 0.998));
                        full[r][b].push_back(fill);
                    } else {
                        // The plan asks this of the judge. The older reading keeps its check of the whole layer; its
                        // half layers read up to 0.0035 wrong and are only recorded.
                        if (!older || b == 0)
                            CHECK(std::abs(fill - (1. - less)) <= 0.003);
                        worst[older] = std::max(worst[older], std::abs(fill - (1. - less)));
                    }
                }
                if (less == 0.) {
                    CHECK(model.sink() <= 0.001);
                    CHECK_FALSE(model.older_marked());
                    // The faces lie half a spacing beside the path.
                    for (const int side : {-1, 1})
                        for (const double edge : model.edge(H / 2., side, 1., 4.))
                            CHECK(edge == Approx(side * W / 2.).margin(0.02));
                }
            }
        }
    }
    std::array<double, 2> lowest{1., 1.};
    double apart{0.};
    for (std::size_t r = 0; r < full.size(); ++r)
        for (std::size_t b = 0; b < bands.size(); ++b) {
            INFO(name_of(Readings[r]) << ", band " << b);
            const bool older{Readings[r].ahead == Ahead::Older};
            const auto [low, high]{std::minmax_element(full[r][b].begin(), full[r][b].end())};
            lowest[older] = std::min(lowest[older], *low);
            if (!older) {
                CHECK(*high - *low <= 0.002);
                apart = std::max(apart, *high - *low);
            }
        }
    WARN("unbroken line: plan lowest " << lowest[0] << ", frames apart " << apart << ", older lowest " << lowest[1]
                                       << "; too little plastic read wrong by at most " << worst[0] << " in plan and "
                                       << worst[1] << " in older");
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
    const auto models{each_reading([](const Reading &reading) { return climb_over_climb(reading); })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(Readings[r]));
        CHECK(lowest_of(*models[r]) >= 0.998);
        CHECK(models[r]->sink() <= 0.001);
    }
    // The control which shows that this case can fail: filled up to the nozzle's height of the moment, not up to the
    // height of the path at each place, plastic is missing although none is.
    for (const Depth depth : {Depth::Kind, Depth::Strict})
        CHECK(lowest_of(climb_over_climb({depth, Ahead::Plan, true})) < 0.995);
}

// Recorded, not judged here (case W5 of STEP-03): the first climb of all, laid on a flat floor with its flow from
// nothing, followed by the same two layers.
TEST_CASE("Bead 3D: a first climb with its flow from nothing, recorded", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    const auto models{each_reading([&](const Reading &reading) {
        return model_of(climbs(straight, 5.), reading, {-4., 9., -1.2, 1.2});
    })};
    const std::array<double, 3> recorded{0.9851, 0.9346, 1.0000};
    std::string values;
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(Readings[r]));
        values += std::string{" "} + name_of(Readings[r]) + " " + std::to_string(lowest_of(*models[r]));
        CHECK(lowest_of(*models[r]) == Approx(recorded[r]).margin(0.001));
    }
    WARN("first climb:" << values);
}

TEST_CASE("Bead 3D: control 1, plastic of one layer under a nozzle one and a half layers high", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    const auto models{each_reading([&](const Reading &reading) {
        return model_of({pass_of(straight, -3., 8., [](double) { return At{0., 1.5 * H, W * H}; })}, reading,
            {-3.5, 8.5, -1.2, 1.2});
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(Readings[r]));
        const double fill{models[r]->fill({0., W}, 0., 1.5 * H, 0., 5.)};
        CHECK(fill < 0.75);
        CHECK(fill > 0.55); // two thirds: nothing is lost
    }
}

TEST_CASE("Bead 3D: control 2, a slot which the plastic fits only if it runs down", "[Arachne3D][Bead3D]")
{
    // A slot 0.21 mm wide and 0.225 mm deep, a finished line on one side, open on the other, and exactly its plastic.
    const Frame straight;
    constexpr double Width{0.21}, Depth_{0.225};
    const auto models{each_reading([&](const Reading &reading) {
        Model model{Printer{}, straight, {-3.5, 8.5, -1.2, 1.2}, 0., -Width / 2.};
        model.prefill([](double, const double n) {
            return std::pair{0., n > Width / 2. && n < 0.6 ? Depth_ : 0.};
        });
        model.lay(pass_of(straight, -3., 8., [](double) { return At{0., Depth_, Width * Depth_}; }), reading);
        return model;
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(Readings[r]));
        if (Readings[r].depth == Depth::Kind) {
            CHECK(models[r]->fill({0., Width}, 0., Depth_, 0., 5.) >= 0.995);
            const Gap gap{models[r]->narrowest(0., 5.)};
            CHECK(gap.width == Approx(Width).margin(0.03));
            CHECK(gap.depth == Approx(Depth_).margin(0.005));
            CHECK(gap.length == Approx(5.).margin(0.1));
        } else {
            // The lower half of the layer, in the middle of the slot.
            CHECK(models[r]->fill({0., Width / 3.}, 0., H / 2., 0., 5.) <= 0.75);
        }
    }
}

TEST_CASE("Bead 3D: control 3, a path which slides off the wedge it has to fill", "[Arachne3D][Bead3D]")
{
    // A wedge open over the whole width of a line, a finished line on one side of it, nothing on the other. The pass
    // brings exactly the plastic of the wedge and slides one line towards the open side.
    const Frame straight;
    constexpr double Long{5.};
    const auto models{each_reading([&](const Reading &reading) {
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
        INFO(name_of(Readings[r]));
        if (Readings[r].depth == Depth::Kind)
            CHECK(models[r]->fill({0., W}, 0., H, 1., Long) < 0.9);
    }
}

TEST_CASE("Bead 3D: a slot under a finished bead stays empty", "[Arachne3D][Bead3D]")
{
    const Frame straight;
    const auto models{each_reading([&](const Reading &reading) {
        Model model{Printer{}, straight, {-3.5, 8.5, -1.2, 1.2}, 0., -W / 2.};
        // A bead lies over an empty slot: nothing from 0 to H, plastic from H to 1.5 H.
        model.slab([](double, const double n) {
            return std::abs(n) < W / 2. ? std::pair{H, 1.5 * H} : std::pair{0., 0.};
        });
        model.lay(pass_of(straight, -3., 8., [](double) { return At{0., 2. * H, W * H / 2.}; }), reading);
        return model;
    })};
    for (std::size_t r = 0; r < models.size(); ++r) {
        INFO(name_of(Readings[r]));
        CHECK(models[r]->fill({0., W}, 0., H, 0., 5.) == Approx(0.).margin(1e-6));
        CHECK(models[r]->fill({0., W}, H, 2. * H, 0., 5.) >= 0.99);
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
    const Model up{model_of(climbs(straight, 5.), Readings[0], {-4., 9., -1.2, 1.2})};
    CHECK(up.sink() <= 0.001);
    const Model down{model_of({pass_of(straight, -3., 8.,
                                 [](const double s) { return At{0., H - H / 2. * ramp(s, 1.), W * H / 2.}; })},
        Readings[0], {-4., 9., -1.2, 1.2})};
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
    for (const Reading &reading : {Readings[0], Readings[2]}) {
        const Model model{model_of({turn}, reading, {-3.5, 6.5, -1.2, 1.6})};
        CHECK(model.older_marked() == (reading.ahead == Ahead::Older));
        CHECK(model.fill({0., W}, 0., H, 0., 3.) >= 0.99);
        CHECK(model.fill({W, W}, 0., H, 0., 3.) >= 0.99);
    }
    // An infill line which comes to a wall at 45 degrees and runs on along it.
    Pass joined{{}, H};
    for (int i = 0; i <= 100; ++i)
        joined.nodes.push_back({-3. + 3. * i / 100., W + 3. - 3. * i / 100., H, W * H});
    for (int i = 1; i <= 100; ++i)
        joined.nodes.push_back({5. * i / 100., W, H, W * H});
    const Model model{model_of({level_line(straight, 0., W, -3., 8.), joined}, Readings[0],
        {-3.5, 6.5, -1.2, 4.})};
    CHECK(model.fill({W, W}, 0., H, 1., 4.) >= 0.99);
    CHECK(model.fill({0., W}, 0., H, 1., 4.) >= 0.99);
}

// The known cases: the walls of test_route_joint_flow.cpp at links of 3 and 5 mm and the ramp of the hole walls. They
// are the kind of links and ramps the slicer makes today, and the existing model of route_bead.hpp has read them.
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
    char name[64];
    std::snprintf(name, sizeof(name), "ramp %.2f/%.2f, %.1f/%.2f", layer, height, length, level);
    Known known{name, {}, {{{0., section / height}}, height, ramp.from - 0.5, at + 0.5},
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

// Per line and band the fill of the new model in one reading, with `flow` times the plastic. A value over 1 is plastic
// of a neighbour, or of a line combined over two layers: full is full.
std::vector<double> new_fills(const Known &known, const Reading &reading, const double column, const double flow = 1.)
{
    constexpr double Margin{3.5};
    const double low{known.wall.lines.front().centre - known.wall.lines.front().width / 2.};
    const double high{known.wall.lines.back().centre + known.wall.lines.back().width / 2.};
    Printer printer;
    printer.column = column;
    std::vector<Pass> passes{passes_of(known, Margin)};
    for (Pass &pass : passes)
        for (Node &node : pass.nodes)
            node.section *= flow;
    const Model model{model_of(passes, reading, {known.wall.from - Margin, known.wall.to + Margin, low - 0.9, high + 0.9},
        {}, printer, low)};
    std::vector<double> result;
    for (const RouteTest::BeadLine &line : known.wall.lines)
        for (const auto &[from_z, to_z] : known.bands)
            result.push_back(
                std::min(1., model.fill({line.centre, line.width}, from_z, to_z, known.wall.from, known.wall.to)));
    return result;
}

// The same lines and bands in the existing plan model.
std::vector<double> existing_fills(const Known &known)
{
    const RouteTest::bead_detail::Grid grid{RouteTest::bead_detail::plan_grid(known.moves, known.wall)};
    std::vector<double> result;
    for (const RouteTest::BeadLine &line : known.wall.lines)
        for (const auto &[from_z, to_z] : known.bands)
            result.push_back(std::min(1., RouteTest::band_fill(grid, known.wall, line, from_z, to_z)));
    return result;
}

// The existing plan model with cells and section steps of half the size.
std::vector<double> existing_fills_half_cells(const Known &known)
{
    std::vector<RouteTestHalf::BeadMove> moves;
    for (const RouteTest::BeadMove &m : known.moves)
        moves.push_back({m.x0, m.y0, m.z0, m.x1, m.y1, m.z1, m.section});
    RouteTestHalf::BeadWall wall{{}, known.wall.layer, known.wall.from, known.wall.to};
    for (const RouteTest::BeadLine &line : known.wall.lines)
        wall.lines.push_back({line.centre, line.width});
    const RouteTestHalf::bead_detail::Grid grid{RouteTestHalf::bead_detail::plan_grid(moves, wall)};
    std::vector<double> result;
    for (const RouteTestHalf::BeadLine &line : wall.lines)
        for (const auto &[from_z, to_z] : known.bands)
            result.push_back(std::min(1., RouteTestHalf::band_fill(grid, wall, line, from_z, to_z)));
    return result;
}

std::string text_of(const std::filesystem::path &file)
{
    std::ifstream in{file, std::ios::binary};
    return {std::istreambuf_iterator<char>{in}, std::istreambuf_iterator<char>{}};
}

bool is_ramp(const Known &known) { return known.name.rfind("ramp", 0) == 0; }

} // namespace

// route_bead_half.hpp is route_bead.hpp with half the cells, for the replay: nothing else may differ.
TEST_CASE("Bead 3D: the copy of the existing model with half cells has not drifted", "[Arachne3D][Bead3D]")
{
    const std::filesystem::path here{std::filesystem::path{__FILE__}.parent_path()};
    std::string original{text_of(here / "route_bead.hpp")};
    const std::string copy{text_of(here / "route_bead_half.hpp")};
    REQUIRE(original.size() > 1000);
    const std::vector<std::pair<std::string, std::string>> changes{
        {"#ifndef route_bead_hpp_\n#define route_bead_hpp_", "#ifndef route_bead_half_hpp_\n#define route_bead_half_hpp_"},
        {"namespace RouteTest {", "namespace RouteTestHalf {"},
        {"Cell{0.0025};       // mm", "Cell{0.00125};      // mm"}, {"SectionStep{0.02};", "SectionStep{0.01};"},
        {"} // namespace RouteTest\n", "} // namespace RouteTestHalf\n"},
        {"#endif // route_bead_hpp_", "#endif // route_bead_half_hpp_"}};
    for (const auto &[from, to] : changes) {
        INFO(from);
        const std::size_t at{original.find(from)};
        REQUIRE(at != std::string::npos);
        original.replace(at, from.size(), to);
    }
    CHECK(original == copy);
}

// Missing plastic has to show at joins too, not only on a plain line: else 1 % could not be told.
TEST_CASE("Bead 3D: 2 % too little plastic shows on every known case", "[Arachne3D][Bead3D]")
{
    const std::vector<Known> cases{known_cases()};
    REQUIRE(cases.size() == 50);
    std::vector<std::array<std::vector<double>, 2>> fills(cases.size());
    side_by_side(cases.size(), [&](const std::size_t i) {
        for (const bool less : {false, true})
            fills[i][less] = new_fills(cases[i], Readings[0], Printer{}.column, less ? 0.98 : 1.);
    });
    int count{0};
    double least{1.}, most{0.};
    for (std::size_t i = 0; i < cases.size(); ++i)
        for (std::size_t k = 0; k < fills[i][0].size(); ++k, ++count) {
            INFO(cases[i].name << ", line " << k / 2 << " band " << k % 2);
            const double fall{fills[i][0][k] - fills[i][1][k]};
            CHECK(fall >= 0.01);
            least = std::min(least, fall), most = std::max(most, fall);
        }
    CHECK(count == 200);
    WARN("2 % less: " << count << " values fall by " << least << " to " << most);
}

// The known cases in plan: none may be ruled out or open (PROOF). e of a value is what it changes when the columns are
// halved from 0.005 mm, at least 0.003; the model judges it only up to 0.005.
TEST_CASE("Bead 3D: no known case is thrown out by the plan reading", "[Arachne3D][Bead3D]")
{
    const std::vector<Known> cases{known_cases()};
    std::vector<std::array<std::vector<double>, 2>> fills(cases.size());
    std::vector<std::vector<double>> existing(cases.size());
    side_by_side(cases.size(), [&](const std::size_t i) {
        fills[i][0] = new_fills(cases[i], Readings[0], 0.005);
        fills[i][1] = new_fills(cases[i], Readings[0], Printer{}.column);
        existing[i] = existing_fills(cases[i]);
    });
    const char *out{std::getenv("A3D_OUT")};
    std::FILE *table{out ? std::fopen((std::string{out} + "/known-cases.tsv").c_str(), "w") : nullptr};
    if (table)
        std::fprintf(table, "case\tline\tband\tplan 0.005\tplan 0.0025\tplan_model\n");
    // Walls and ramps apart.
    std::array<double, 2> lowest{1., 1.}, largest_e{0., 0.}, from_existing{0., 0.};
    std::array<int, 3> results{0, 0, 0}; // by case: meets, at the bar, below
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const std::size_t ramp{is_ramp(cases[i])};
        double p{1.}, p_coarse{1.};
        for (std::size_t k = 0; k < fills[i][1].size(); ++k) {
            INFO(cases[i].name << ", line " << k / 2 << " band " << k % 2);
            const double change{std::abs(fills[i][0][k] - fills[i][1][k])};
            CHECK(change <= 0.005);
            CHECK(fills[i][1][k] >= 0.99 - std::max(0.003, change));
            largest_e[ramp] = std::max(largest_e[ramp], change);
            from_existing[ramp] = std::max(from_existing[ramp], std::abs(fills[i][1][k] - existing[i][k]));
            p = std::min(p, fills[i][1][k]), p_coarse = std::min(p_coarse, fills[i][0][k]);
            if (table)
                std::fprintf(table, "%s\t%zu\t%zu\t%.4f\t%.4f\t%.4f\n", cases[i].name.c_str(), k / 2, k % 2,
                    fills[i][0][k], fills[i][1][k], existing[i][k]);
        }
        const double e{std::max(0.003, std::abs(p - p_coarse))};
        lowest[ramp] = std::min(lowest[ramp], p);
        ++results[p >= 0.99 + e ? 0 : p >= 0.99 - e ? 1 : 2];
    }
    if (table)
        std::fclose(table);
    for (const std::size_t ramp : {0, 1})
        WARN((ramp ? "ramps" : "walls") << ": lowest " << lowest[ramp] << ", largest change on halving " << largest_e[ramp]
                                        << ", new rule against plan_model " << from_existing[ramp]);
    WARN("known cases: " << results[0] << " meet the bar, " << results[1] << " at the bar, " << results[2] << " below");
}

// The replay: with the rule of the existing model (up to the nozzle's height of the moment) the plan reading gives its
// values, both with cells of 0.00125 mm. It checks the program, not the plastic. By hand, before freezing and after every
// change of the model: with 12 models at once it needs about 40 GB.
TEST_CASE("Bead 3D: the existing plan model is replayed over the known cases", "[.][Arachne3D][Replay]")
{
    constexpr double Fine{0.00125};
    const std::vector<Known> cases{known_cases()};
    std::vector<std::array<std::vector<double>, 3>> fills(cases.size()); // old rule, existing, new rule
    side_by_side(cases.size(), [&](const std::size_t i) {
        fills[i][0] = new_fills(cases[i], {Depth::Kind, Ahead::Plan, true}, Fine);
        fills[i][1] = existing_fills_half_cells(cases[i]);
        fills[i][2] = new_fills(cases[i], Readings[0], Fine);
    });
    std::array<std::array<double, 2>, 2> largest{};
    int count{0}, over{0};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const std::size_t ramp{is_ramp(cases[i])};
        for (std::size_t k = 0; k < fills[i][1].size(); ++k, ++count) {
            INFO(cases[i].name << ", line " << k / 2 << " band " << k % 2);
            const double apart{std::abs(fills[i][0][k] - fills[i][1][k])};
            CHECK(apart <= 0.005);
            over += apart > 0.005;
            largest[ramp][0] = std::max(largest[ramp][0], apart);
            largest[ramp][1] = std::max(largest[ramp][1], std::abs(fills[i][2][k] - fills[i][1][k]));
        }
    }
    CHECK(count == 200);
    for (const std::size_t ramp : {0, 1})
        WARN((ramp ? "ramps" : "walls") << ": replay " << largest[ramp][0] << ", new rule " << largest[ramp][1]);
    WARN("replay: " << over << " of " << count << " values over 0.005");
}

// The error of calculation of the plan reading over the known cases, for the header of the model: run by hand, after
// every change of the model. It needs the memory of the replay.
TEST_CASE("Bead 3D: the error of calculation over the known cases", "[.][Arachne3D][Residual]")
{
    const std::vector<Known> cases{known_cases()};
    const std::array<double, 3> columns{0.005, 0.0025, 0.00125};
    std::vector<std::array<std::vector<double>, 3>> fills(cases.size());
    side_by_side(cases.size(), [&](const std::size_t i) {
        for (std::size_t c = 0; c < columns.size(); ++c)
            fills[i][c] = new_fills(cases[i], Readings[0], columns[c]);
    });
    std::array<std::array<double, 2>, 2> largest{};
    for (std::size_t i = 0; i < cases.size(); ++i)
        for (std::size_t k = 0; k < fills[i][0].size(); ++k)
            for (const std::size_t c : {0, 1})
                largest[is_ramp(cases[i])][c] = std::max(largest[is_ramp(cases[i])][c],
                    std::abs(fills[i][c][k] - fills[i][c + 1][k]));
    for (const std::size_t ramp : {0, 1})
        WARN((ramp ? "ramps" : "walls") << ": 0.005 to 0.0025 " << largest[ramp][0] << ", 0.0025 to 0.00125 "
                                        << largest[ramp][1]);
}

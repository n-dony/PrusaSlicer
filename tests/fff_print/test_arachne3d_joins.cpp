// Arachne 3D, stage 0, STEP-03 and STEP-04: the joins of arachne3d_joins.hpp in the bead model.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <oneapi/tbb/parallel_for.h>
#include <oneapi/tbb/task_arena.h>

#include "arachne3d_joins.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"

using namespace RouteTest::A3d;
using Catch::Approx;

namespace {

const Wall OneWall{"1x.42", {0.42}, false};
const Wall Two{"2x.42", {0.42, 0.42}, false};
const Wall Three{"3x.42", {0.42, 0.42, 0.42}, false};
const Wall Pot{"pot", {0.42, 0.64, 0.42}, true};

// The lines from the innermost to E, the order in which the climb of W1 finds E; and the other way round.
std::vector<std::size_t> inwards(const Wall &wall)
{
    std::vector<std::size_t> order;
    for (std::size_t i = 0; i < wall.widths.size(); ++i)
        order.push_back(i);
    return order;
}
std::vector<std::size_t> outwards(const Wall &wall)
{
    std::vector<std::size_t> order{inwards(wall)};
    std::reverse(order.begin(), order.end());
    return order;
}

void side_by_side(const std::size_t count, const std::function<void(std::size_t)> &run)
{
    // A case holds up to 2 GB of columns.
    tbb::task_arena arena{8};
    arena.execute([&] { tbb::parallel_for(std::size_t(0), count, run); });
}

// Every way STEP-03 lists for a join of W1, W2 or W3: the layouts, straight slopes and lags, the join lengths, the
// second part of the half-line slope, the steps in two half layers.
std::vector<Join> all_ways()
{
    std::vector<Join> result;
    for (const Wall *wall : {&Two, &Three, &Pot})
        for (const std::string id : {"W1", "W2", "W3"}) {
            const std::vector<std::size_t> order{id == "W2" ? inwards(*wall) : outwards(*wall)};
            const Kind kind{id == "W3" ? Kind::Steps : Kind::Climb};
            for (const Form form : {Straight, Lagged, Today}) {
                const auto add = [&](const Layout layout, const double link, const bool halves, const bool sloped,
                                     const double part, const double tail) {
                    Join join{id, kind, *wall, order};
                    join.layout = layout, join.form = form, join.link = link, join.halves = halves;
                    join.sloped = sloped, join.part = part, join.tail = tail;
                    result.push_back(join);
                };
                for (const double link : {5., 7.5, 10.}) {
                    add(Layout::Same, link, false, false, 0.5, 2.);
                    add(Layout::StepsApart, link, false, false, 0.5, 2.);
                }
                if (id == "W1") {
                    add(Layout::Held, 5., false, false, 0.5, 2.);
                    add(Layout::Apart, 5., false, false, 0.5, 2.);
                }
                for (const double part : {0.4, 0.5, 0.6})
                    for (const double tail : {0.25, 0.5, 1., 2., 3.}) {
                        add(Layout::HalfLine, 5., false, false, part, tail);
                        add(Layout::HalfLine, 7.5, false, false, part, tail);
                        add(Layout::StepsApart, 5., false, true, part, tail);
                    }
                if (wall->name == "pot") {
                    add(Layout::Same, 5., true, false, 0.5, 2.);
                    add(Layout::StepsApart, 5., true, false, 0.5, 2.);
                    for (const double tail : {1., 2., 3.})
                        add(Layout::HalfLine, 5., true, false, 0.5, tail);
                }
            }
        }
    return result;
}

Join join_of(const std::string &id, const Kind kind, const Wall &wall, const std::vector<std::size_t> &order,
    const Layout layout, const Form form, const double part = 0.5, const double tail = 2.)
{
    Join join{id, kind, wall, order};
    join.layout = layout, join.form = form, join.part = part, join.tail = tail;
    return join;
}

// The second part of the half-line slope which the exploration found: {part, tail, form}. The first of a wall reads
// highest, the second is the fastest which still reads near the bar.
struct Half
{
    double part, tail;
    Form form;
};
std::vector<Half> halves_of(const std::string &id, const std::string &wall)
{
    if (wall == "pot")
        return id == "W3" ? std::vector<Half>{{0.5, 0.25, Today}, {0.5, 0.5, Lagged}} :
                            std::vector<Half>{{0.5, 0.25, Lagged}, {0.6, 1., Lagged}};
    if (wall == "3x.42")
        return id == "W3" ? std::vector<Half>{{0.4, 0.5, Today}, {0.5, 3., Today}} :
                            std::vector<Half>{{0.4, 0.25, Today}, {0.5, 1., Lagged}};
    return id == "W3" ? std::vector<Half>{{0.5, 0.25, Lagged}, {0.5, 3., Today}} :
                        std::vector<Half>{{0.5, 0.25, Lagged}, {0.5, 1., Lagged}};
}

// The core set of STEP-03: layer 0.15, straight walls, link 5 mm, and for the own-stretch layout the longer links of
// layout 4 as well.
std::vector<Join> core_joins()
{
    std::vector<Join> result;
    const auto own_stretches = [&result](const std::string &id, const Kind kind, const Wall &wall,
                                   const std::vector<std::size_t> &order) {
        for (const Form form : {Lagged, Today})
            result.push_back(join_of(id, kind, wall, order, Layout::StepsApart, form));
        for (const double link : {7.5, 10.}) {
            Join join{join_of(id, kind, wall, order, Layout::StepsApart, Lagged)};
            join.link = link;
            result.push_back(join);
        }
    };
    for (const Form form : {Straight, Lagged, Today})
        result.push_back(join_of("W4", Kind::OneLine, OneWall, {0}, Layout::Same, form));
    for (const Wall *wall : {&Three, &Pot, &Two}) {
        for (const auto &[id, order] :
            {std::pair{std::string{"W1"}, outwards(*wall)}, std::pair{std::string{"W2"}, inwards(*wall)}}) {
            std::vector<Layout> layouts{Layout::Same};
            if (id == "W1")
                layouts = {Layout::Same, Layout::Held, Layout::Apart};
            for (const Layout layout : layouts)
                for (const Form form : {Straight, Lagged})
                    result.push_back(join_of(id, Kind::Climb, *wall, order, layout, form));
            for (const Half &half : halves_of(id, wall->name))
                result.push_back(join_of(id, Kind::Climb, *wall, order, Layout::HalfLine, half.form, half.part,
                    half.tail));
            own_stretches(id, Kind::Climb, *wall, order);
        }
        for (const auto &order : {outwards(*wall), inwards(*wall)}) {
            for (const Form form : {Straight, Lagged})
                result.push_back(join_of("W3", Kind::Steps, *wall, order, Layout::Same, form));
            for (const Half &half : halves_of("W3", wall->name))
                result.push_back(
                    join_of("W3", Kind::Steps, *wall, order, Layout::HalfLine, half.form, half.part, half.tail));
            own_stretches("W3", Kind::Steps, *wall, order);
        }
    }
    // Layout 6 on the pot's wide line: the steps in two half layers.
    for (const Layout layout : {Layout::HalfLine, Layout::StepsApart}) {
        Join join{join_of("W1", Kind::Climb, Pot, outwards(Pot), layout, Today, 0.5, 1.)};
        join.halves = true;
        result.push_back(join);
    }
    // The first start of the second layer and the last end, on E and on I2.
    const auto ends = [&](const std::string &id, const Kind kind, const std::vector<std::size_t> &order) {
        for (const Form form : {Straight, Lagged})
            result.push_back(join_of(id, kind, Three, order, Layout::Same, form));
        for (const double tail : {0.25, 1.})
            result.push_back(join_of(id, kind, Three, order, Layout::HalfLine, Lagged, 0.5, tail));
        for (const Form form : {Lagged, Today})
            result.push_back(join_of(id, kind, Three, order, Layout::StepsApart, form));
    };
    ends("W5 first start", Kind::FirstStart, {0, 1});
    ends("W5 first start", Kind::FirstStart, {2, 1});
    ends("W5 last end", Kind::LastEnd, {1, 0});
    ends("W5 last end", Kind::LastEnd, {1, 2});
    // A stretch passed twice.
    for (const Form form : {Straight, Lagged, Today}) {
        result.push_back(join_of("W6 handover", Kind::Handover, Two, {0, 1}, Layout::Same, form));
        result.push_back(join_of("W6 half and half", Kind::HalfAndHalf, Two, {0, 1}, Layout::Same, form));
    }
    return result;
}

// Whether a join and what is read around it fit on a circle of this radius without the passes meeting themselves.
bool fits(const Join &join, const double radius)
{
    Join straight{join};
    straight.radius = 0.;
    const Built built{build(straight)};
    return built.stretch + built.tail + 9. < 2. * 3.14159265358979323846 * radius;
}

// The wide set: links of 3, 7.5 and 10 mm, layers of 0.20 and 0.24 mm, a circle of 10 mm radius. Of the core cases
// those are taken which read best or are the plan's plain layout.
std::vector<Join> wide_joins()
{
    std::vector<Join> result;
    for (const Join &join : core_joins()) {
        const bool own{join.layout == Layout::StepsApart && !join.halves};
        const bool ten{own && join.link == 10.};
        if (!ten && join.link != 5.)
            continue;
        if (!(own || (join.layout == Layout::HalfLine && !join.halves) ||
                (join.layout == Layout::Same && join.form.letter() == 'a') || join.kind == Kind::Handover ||
                join.kind == Kind::HalfAndHalf))
            continue;
        std::vector<Join> variants;
        const auto variant = [&](const double link, const double layer, const double radius) {
            Join wide{join};
            wide.link = link, wide.layer = layer, wide.radius = radius;
            variants.push_back(wide);
        };
        if (!ten) {
            variant(3., 0.15, 0.);
            // The own-stretch layout has its links of 7.5 and 10 mm in the core set.
            if (!own)
                variant(7.5, 0.15, 0.);
            if (join.layout == Layout::Same && join.kind != Kind::Handover && join.kind != Kind::HalfAndHalf)
                variant(10., 0.15, 0.);
        }
        variant(join.link, 0.20, 0.);
        variant(join.link, 0.24, 0.);
        if (fits(join, 10.))
            variant(join.link, 0.15, 10.);
        result.insert(result.end(), variants.begin(), variants.end());
    }
    return result;
}

std::vector<Verdict> judged(const std::vector<Join> &joins, const std::string &pictures = {})
{
    std::vector<Verdict> result(joins.size());
    side_by_side(joins.size(), [&](const std::size_t i) {
        const Built built{build(joins[i])};
        for (const Built::Read &read : built.reads)
            if (std::abs(sum_of(joins[i], built, read) - 1.) > 0.002)
                throw std::logic_error("the passes of " + joins[i].key() + " do not bring what its lines need");
        result[i] = judge(joins[i], built);
        if (!pictures.empty()) {
            std::string name{joins[i].key()};
            for (char &c : name)
                if (c == ' ' || c == ',' || c == '/')
                    c = '_';
            draw(joins[i], built, pictures + "/" + name + ".svg");
        }
    });
    return result;
}

// What a case gave when it was recorded: its result and its fill in kind plan. A change of the model or of a case
// shows here.
struct Recorded
{
    const char *key;
    Result result;
    double p;
};

void check_recorded(const std::vector<std::string> &keys, const std::vector<Verdict> &verdicts,
    const std::vector<Recorded> &recorded)
{
    std::map<std::string, Recorded> known;
    for (const Recorded &record : recorded)
        known.emplace(record.key, record);
    CHECK(known.size() == keys.size());
    for (std::size_t i = 0; i < keys.size(); ++i) {
        const Verdict &verdict{verdicts[i]};
        INFO(keys[i] << ": " << Verdict::head() << " = " << verdict.row());
        const auto found{known.find(keys[i])};
        CHECK(found != known.end());
        if (found == known.end())
            continue;
        CHECK(std::string{name_of(verdict.result)} == name_of(found->second.result));
        CHECK(verdict.plan.value == Approx(found->second.p).margin(0.0015));
        // A case which met the bar holds the limits, each said outright.
        if (found->second.result == Result::Meets) {
            CHECK(verdict.plan.value >= Bar + verdict.e);
            CHECK(verdict.dent <= FaceLimit);
            CHECK(verdict.bump <= FaceLimit);
            CHECK(verdict.sink <= SinkLimit);
            CHECK(verdict.layer_off <= LayerLimit);
            CHECK(verdict.line_off <= LineLimit);
            CHECK(verdict.excess <= ExcessLimit + 1e-6);
            CHECK(verdict.overflow <= OverflowLimit);
            CHECK(verdict.face_overflow <= 1e-6);
        }
    }
}

std::vector<std::string> keys_of(const std::vector<Join> &joins)
{
    std::vector<std::string> result;
    for (const Join &join : joins)
        result.push_back(join.key());
    return result;
}

// BEGIN recorded walls
const std::vector<Recorded> RecordedWalls{
    {"W4 1x.42 0, layout 1, R 5a", Result::Meets, 1.0000},
    {"W4 1x.42 0, layout 1, R 5b", Result::Meets, 1.0000},
    {"W4 1x.42 0, layout 1, R 5c", Result::Meets, 1.0000},
    {"W1 3x.42 210, layout 1, R 5a", Result::RuledOut, 0.6714},
    {"W1 3x.42 210, layout 1, R 5b", Result::RuledOut, 0.7158},
    {"W1 3x.42 210, layout 2, R 5a", Result::RuledOut, 0.5503},
    {"W1 3x.42 210, layout 2, R 5b", Result::RuledOut, 0.6027},
    {"W1 3x.42 210, layout 3, R 5a", Result::RuledOut, 0.6357},
    {"W1 3x.42 210, layout 3, R 5b", Result::RuledOut, 0.6957},
    {"W1 3x.42 210, layout 5, R 5c, part 0.4 tail 0.25", Result::Breaks, 1.0000},
    {"W1 3x.42 210, layout 5, R 5b, part 0.5 tail 1", Result::Breaks, 0.9968},
    {"W1 3x.42 210, layout 7, R 5b", Result::Meets, 0.9980},
    {"W1 3x.42 210, layout 7, R 5c", Result::Meets, 0.9998},
    {"W2 3x.42 012, layout 1, R 5a", Result::RuledOut, 0.6715},
    {"W2 3x.42 012, layout 1, R 5b", Result::RuledOut, 0.7231},
    {"W2 3x.42 012, layout 5, R 5c, part 0.4 tail 0.25", Result::Breaks, 0.9989},
    {"W2 3x.42 012, layout 5, R 5b, part 0.5 tail 1", Result::Breaks, 0.9933},
    {"W2 3x.42 012, layout 7, R 5b", Result::Meets, 0.9971},
    {"W2 3x.42 012, layout 7, R 5c", Result::Meets, 0.9998},
    {"W3 3x.42 210, layout 1, R 5a", Result::RuledOut, 0.6490},
    {"W3 3x.42 210, layout 1, R 5b", Result::RuledOut, 0.6971},
    {"W3 3x.42 210, layout 5, R 5c, part 0.4 tail 0.5", Result::Breaks, 0.9994},
    {"W3 3x.42 210, layout 5, R 5c, part 0.5 tail 3", Result::Breaks, 0.9945},
    {"W3 3x.42 210, layout 7, R 5b", Result::Meets, 0.9999},
    {"W3 3x.42 210, layout 7, R 5c", Result::Meets, 1.0000},
    {"W3 3x.42 012, layout 1, R 5a", Result::RuledOut, 0.6491},
    {"W3 3x.42 012, layout 1, R 5b", Result::RuledOut, 0.7059},
    {"W3 3x.42 012, layout 5, R 5c, part 0.4 tail 0.5", Result::Breaks, 0.9993},
    {"W3 3x.42 012, layout 5, R 5c, part 0.5 tail 3", Result::Meets, 0.9964},
    {"W3 3x.42 012, layout 7, R 5b", Result::Meets, 0.9999},
    {"W3 3x.42 012, layout 7, R 5c", Result::Meets, 1.0000},
    {"W1 pot 210, layout 1, R 5a", Result::RuledOut, 0.6399},
    {"W1 pot 210, layout 1, R 5b", Result::RuledOut, 0.7250},
    {"W1 pot 210, layout 2, R 5a", Result::RuledOut, 0.5493},
    {"W1 pot 210, layout 2, R 5b", Result::RuledOut, 0.5963},
    {"W1 pot 210, layout 3, R 5a", Result::RuledOut, 0.6042},
    {"W1 pot 210, layout 3, R 5b", Result::RuledOut, 0.6931},
    {"W1 pot 210, layout 5, R 5b, part 0.5 tail 0.25", Result::Breaks, 0.9968},
    {"W1 pot 210, layout 5, R 5b, part 0.6 tail 1", Result::Breaks, 0.9892},
    {"W1 pot 210, layout 7, R 5b", Result::Open, 0.9815},
    {"W1 pot 210, layout 7, R 5c", Result::Breaks, 0.9829},
    {"W2 pot 012, layout 1, R 5a", Result::RuledOut, 0.6404},
    {"W2 pot 012, layout 1, R 5b", Result::RuledOut, 0.7252},
    {"W2 pot 012, layout 5, R 5b, part 0.5 tail 0.25", Result::Breaks, 0.9960},
    {"W2 pot 012, layout 5, R 5b, part 0.6 tail 1", Result::Breaks, 0.9891},
    {"W2 pot 012, layout 7, R 5b", Result::Open, 0.9815},
    {"W2 pot 012, layout 7, R 5c", Result::Breaks, 0.9828},
    {"W3 pot 210, layout 1, R 5a", Result::RuledOut, 0.6170},
    {"W3 pot 210, layout 1, R 5b", Result::RuledOut, 0.7030},
    {"W3 pot 210, layout 5, R 5c, part 0.5 tail 0.25", Result::Breaks, 0.9995},
    {"W3 pot 210, layout 5, R 5b, part 0.5 tail 0.5", Result::Breaks, 0.9956},
    {"W3 pot 210, layout 7, R 5b", Result::Open, 0.9818},
    {"W3 pot 210, layout 7, R 5c", Result::Open, 0.9832},
    {"W3 pot 012, layout 1, R 5a", Result::RuledOut, 0.6170},
    {"W3 pot 012, layout 1, R 5b", Result::RuledOut, 0.7030},
    {"W3 pot 012, layout 5, R 5c, part 0.5 tail 0.25", Result::Breaks, 0.9995},
    {"W3 pot 012, layout 5, R 5b, part 0.5 tail 0.5", Result::Breaks, 0.9956},
    {"W3 pot 012, layout 7, R 5b", Result::Open, 0.9818},
    {"W3 pot 012, layout 7, R 5c", Result::Open, 0.9832},
    {"W1 2x.42 10, layout 1, R 5a", Result::RuledOut, 0.6439},
    {"W1 2x.42 10, layout 1, R 5b", Result::RuledOut, 0.7043},
    {"W1 2x.42 10, layout 2, R 5a", Result::RuledOut, 0.6490},
    {"W1 2x.42 10, layout 2, R 5b", Result::RuledOut, 0.7059},
    {"W1 2x.42 10, layout 3, R 5a", Result::RuledOut, 0.6357},
    {"W1 2x.42 10, layout 3, R 5b", Result::RuledOut, 0.6957},
    {"W1 2x.42 10, layout 5, R 5b, part 0.5 tail 0.25", Result::Breaks, 0.9983},
    {"W1 2x.42 10, layout 5, R 5b, part 0.5 tail 1", Result::Breaks, 0.9927},
    {"W1 2x.42 10, layout 7, R 5b", Result::Meets, 0.9976},
    {"W1 2x.42 10, layout 7, R 5c", Result::Meets, 0.9998},
    {"W2 2x.42 01, layout 1, R 5a", Result::RuledOut, 0.6439},
    {"W2 2x.42 01, layout 1, R 5b", Result::RuledOut, 0.7044},
    {"W2 2x.42 01, layout 5, R 5b, part 0.5 tail 0.25", Result::Breaks, 0.9977},
    {"W2 2x.42 01, layout 5, R 5b, part 0.5 tail 1", Result::Breaks, 0.9932},
    {"W2 2x.42 01, layout 7, R 5b", Result::Meets, 0.9968},
    {"W2 2x.42 01, layout 7, R 5c", Result::Meets, 0.9998},
    {"W3 2x.42 10, layout 1, R 5a", Result::RuledOut, 0.6490},
    {"W3 2x.42 10, layout 1, R 5b", Result::RuledOut, 0.7059},
    {"W3 2x.42 10, layout 5, R 5b, part 0.5 tail 0.25", Result::Breaks, 0.9989},
    {"W3 2x.42 10, layout 5, R 5c, part 0.5 tail 3", Result::Meets, 0.9964},
    {"W3 2x.42 10, layout 7, R 5b", Result::Meets, 1.0000},
    {"W3 2x.42 10, layout 7, R 5c", Result::Meets, 0.9995},
    {"W3 2x.42 01, layout 1, R 5a", Result::RuledOut, 0.6491},
    {"W3 2x.42 01, layout 1, R 5b", Result::RuledOut, 0.7059},
    {"W3 2x.42 01, layout 5, R 5b, part 0.5 tail 0.25", Result::Meets, 0.9989},
    {"W3 2x.42 01, layout 5, R 5c, part 0.5 tail 3", Result::Meets, 0.9964},
    {"W3 2x.42 01, layout 7, R 5b", Result::Meets, 1.0000},
    {"W3 2x.42 01, layout 7, R 5c", Result::Meets, 0.9995},
    {"W1 pot 210, layout 6+5, R 5c, part 0.5 tail 1", Result::RuledOut, 0.9051},
    {"W1 pot 210, layout 6+7, R 5c", Result::RuledOut, 0.6625},
    {"W5 first start 3x.42 01, layout 1, R 5a", Result::RuledOut, 0.6356},
    {"W5 first start 3x.42 01, layout 1, R 5b", Result::RuledOut, 0.6957},
    {"W5 first start 3x.42 01, layout 5, R 5b, part 0.5 tail 0.25", Result::AtBar, 0.9928},
    {"W5 first start 3x.42 01, layout 5, R 5b, part 0.5 tail 1", Result::AtBar, 0.9914},
    {"W5 first start 3x.42 01, layout 7, R 5b", Result::Meets, 0.9977},
    {"W5 first start 3x.42 01, layout 7, R 5c", Result::Meets, 0.9995},
    {"W5 first start 3x.42 21, layout 1, R 5a", Result::RuledOut, 0.6356},
    {"W5 first start 3x.42 21, layout 1, R 5b", Result::RuledOut, 0.6872},
    {"W5 first start 3x.42 21, layout 5, R 5b, part 0.5 tail 0.25", Result::AtBar, 0.9898},
    {"W5 first start 3x.42 21, layout 5, R 5b, part 0.5 tail 1", Result::AtBar, 0.9902},
    {"W5 first start 3x.42 21, layout 7, R 5b", Result::Meets, 0.9969},
    {"W5 first start 3x.42 21, layout 7, R 5c", Result::Meets, 0.9995},
    {"W5 last end 3x.42 10, layout 1, R 5a", Result::RuledOut, 0.6490},
    {"W5 last end 3x.42 10, layout 1, R 5b", Result::RuledOut, 0.7059},
    {"W5 last end 3x.42 10, layout 5, R 5b, part 0.5 tail 0.25", Result::Breaks, 0.9984},
    {"W5 last end 3x.42 10, layout 5, R 5b, part 0.5 tail 1", Result::Breaks, 0.9881},
    {"W5 last end 3x.42 10, layout 7, R 5b", Result::Meets, 1.0000},
    {"W5 last end 3x.42 10, layout 7, R 5c", Result::Meets, 0.9995},
    {"W5 last end 3x.42 12, layout 1, R 5a", Result::RuledOut, 0.6491},
    {"W5 last end 3x.42 12, layout 1, R 5b", Result::RuledOut, 0.6971},
    {"W5 last end 3x.42 12, layout 5, R 5b, part 0.5 tail 0.25", Result::Meets, 0.9986},
    {"W5 last end 3x.42 12, layout 5, R 5b, part 0.5 tail 1", Result::AtBar, 0.9884},
    {"W5 last end 3x.42 12, layout 7, R 5b", Result::Meets, 1.0000},
    {"W5 last end 3x.42 12, layout 7, R 5c", Result::Meets, 0.9995},
    {"W6 handover 2x.42 01, layout 1, R 5a", Result::Open, 0.9643},
    {"W6 half and half 2x.42 01, layout 1, R 5a", Result::RuledOut, 0.8745},
    {"W6 handover 2x.42 01, layout 1, R 5b", Result::AtBar, 0.9881},
    {"W6 half and half 2x.42 01, layout 1, R 5b", Result::Breaks, 0.9995},
    {"W6 handover 2x.42 01, layout 1, R 5c", Result::AtBar, 0.9881},
    {"W6 half and half 2x.42 01, layout 1, R 5c", Result::Breaks, 0.9995},
};
// END recorded walls

void write_table(const std::vector<Join> &joins, const std::vector<Verdict> &verdicts, const std::string &file)
{
    std::FILE *table{std::fopen(file.c_str(), "w")};
    REQUIRE(table != nullptr);
    std::fprintf(table, "case\t%s\n", Verdict::head());
    for (std::size_t i = 0; i < joins.size(); ++i)
        std::fprintf(table, "%s\t%s\n", joins[i].key().c_str(), verdicts[i].row().c_str());
    std::fclose(table);
}

} // namespace

TEST_CASE("Arachne 3D joins: the walls, core set", "[Arachne3D][Joins]")
{
    // The join length saved in the projects; the longer ones of the core set are run with the tables.
    std::vector<Join> joins;
    for (const Join &join : core_joins())
        if (join.link == 5.)
            joins.push_back(join);
    const std::vector<Verdict> verdicts{judged(joins)};
    check_recorded(keys_of(joins), verdicts, RecordedWalls);

    // The gate of STEP-06: none of W1 to W4 is thrown out on any wall by every layout.
    std::map<std::string, bool> left;
    for (std::size_t i = 0; i < joins.size(); ++i) {
        const std::string &id{joins[i].id};
        if (id == "W1" || id == "W2" || id == "W3" || id == "W4")
            left[id + " " + joins[i].wall.name] |= verdicts[i].result == Result::Meets ||
                verdicts[i].result == Result::AtBar || verdicts[i].result == Result::Open;
    }
    CHECK(left.size() == 10);
    for (const auto &[join, found] : left) {
        INFO(join);
        CHECK(found);
    }
}

// The tables of STEP-03 and STEP-04, with a picture of each case, into A3D_OUT. Run by hand.
TEST_CASE("Arachne 3D joins: the table of the walls", "[.][Arachne3D][Table]")
{
    const char *out{std::getenv("A3D_OUT")};
    REQUIRE(out != nullptr);
    const std::string folder{out};
    const std::vector<Join> core{core_joins()};
    write_table(core, judged(core, folder + "/pictures"), folder + "/walls-core.tsv");
}

TEST_CASE("Arachne 3D joins: the wide table of the walls", "[.][Arachne3D][Wide]")
{
    const char *out{std::getenv("A3D_OUT")};
    REQUIRE(out != nullptr);
    const std::vector<Join> wide{wide_joins()};
    write_table(wide, judged(wide), std::string{out} + "/walls-wide.tsv");
}

namespace {
// Every way at columns of 0.005 mm, best first per case: which of them are worth a full judgement. Run by hand.
TEST_CASE("Arachne 3D joins: every way at coarse columns", "[.][Arachne3D][Explore]")
{
    const std::vector<Join> joins{all_ways()};
    std::vector<std::pair<double, std::string>> found(joins.size());
    std::vector<double> sums(joins.size(), 0.), speeds(joins.size(), 0.);
    side_by_side(joins.size(), [&](const std::size_t i) {
        const Built built{build(joins[i])};
        for (const Built::Read &read : built.reads)
            sums[i] = std::max(sums[i], std::abs(sum_of(joins[i], built, read) - 1.));
        const Lowest lowest{lowest_of(joins[i], built, model_of(built, Readings[0], 0.005))};
        found[i] = {lowest.value, lowest.text()};
        double speed{turning_speed(built)};
        if (built.climb_slope > 0.)
            speed = std::min(speed, JerkZ / built.climb_slope);
        speeds[i] = speed;
    });
    const char *out{std::getenv("A3D_OUT")};
    std::FILE *table{out ? std::fopen((std::string{out} + "/explore.tsv").c_str(), "w") : nullptr};
    REQUIRE(table != nullptr);
    for (std::size_t i = 0; i < joins.size(); ++i)
        std::fprintf(table, "%s\t%s\t%zu\t%.4f\t%s\t%.4f\t%.0f\n", joins[i].id.c_str(), joins[i].wall.name.c_str(),
            joins[i].order.front(), found[i].first, joins[i].key().c_str(), sums[i], speeds[i]);
    std::fclose(table);
    WARN("cases: " << joins.size() << ", largest sum error " << *std::max_element(sums.begin(), sums.end()));
}

} // namespace

// ---- STEP-04: the joins with infill.

namespace {

struct InfillCase
{
    Join join;
    Infill kind;
    double angle{90.}, hole{0.};

    std::string key() const
    {
        std::string result{join.key()};
        char text[64];
        if (angle != 90.) {
            std::snprintf(text, sizeof(text), ", line at %g deg", angle);
            result += text;
        }
        if (hole > 0.) {
            std::snprintf(text, sizeof(text), ", hole %g", hole);
            result += text;
        }
        return result;
    }
};

InfillCase infill_case(const std::string &id, const Infill kind, const Wall &wall, const std::vector<std::size_t> &order,
    const Form form, const double d, const bool half_line = false, const double tail = 0.25, const double layer = 0.15)
{
    Join join{id, Kind::Steps, wall, order};
    join.layout = half_line ? Layout::HalfLine : Layout::Same;
    join.form = form, join.link = d, join.layer = layer, join.part = 0.5, join.tail = tail;
    return {join, kind};
}

const Wall PotFace{"pot E/I1", {0.42, 0.64}, false};

// The core set of STEP-04: layer 0.15, straight walls.
std::vector<InfillCase> infill_core()
{
    std::vector<InfillCase> result;
    // F1 and F2: the face join and the crossing, on E and I1.
    for (const Wall *wall : {&Two, &PotFace})
        for (const double d : {1.5, 2.5, 3.75}) {
            for (const Form form : {Straight, Lagged, Today}) {
                result.push_back(infill_case("F1", Infill::OnLowOffHigh, *wall, {1, 0}, form, d));
                result.push_back(infill_case("F2", Infill::Crossing, *wall, {1, 0}, form, d));
            }
            for (const double tail : {0.25, 1.}) {
                result.push_back(infill_case("F1", Infill::OnLowOffHigh, *wall, {1, 0}, Lagged, d, true, tail));
                result.push_back(infill_case("F2", Infill::Crossing, *wall, {1, 0}, Lagged, d, true, tail));
            }
            for (const Form form : {Lagged, Today}) {
                InfillCase apart{infill_case("F1", Infill::OnLowOffHigh, *wall, {1, 0}, form, d)};
                apart.join.layout = Layout::StepsApart;
                result.push_back(apart);
            }
        }
    // Before F1 is given up: longer stretches.
    for (const Wall *wall : {&Two, &PotFace})
        for (const Form form : {Lagged, Today}) {
            InfillCase apart{infill_case("F1", Infill::OnLowOffHigh, *wall, {1, 0}, form, 5.)};
            apart.join.layout = Layout::StepsApart;
            result.push_back(apart);
        }
    // F3: I2's lower floor from P to Q only.
    for (const Wall *wall : {&Three, &Pot})
        for (const double d : {2.5, 5.})
            for (const Form form : {Straight, Lagged, Today})
                result.push_back(infill_case("F3", Infill::LowFromPToQ, *wall, {2, 1, 0}, form, d));
    // F4: from the end of an infill line up onto I2's lower floor.
    for (const Wall *wall : {&Three, &Pot})
        for (const double d : {2.5, 5.})
            for (const Form form : {Straight, Lagged, Today})
                // 10 and 170 degrees: an infill line which ends in its anchor, with or against the way of the lap.
                for (const double angle : {90., 45., 10., 170.}) {
                    InfillCase whole{infill_case("F4 (i)", Infill::ClimbWhole, *wall, {2}, form, d)};
                    InfillCase thinned{infill_case("F4 (ii)", Infill::ClimbThinned, *wall, {2}, form, d)};
                    whole.angle = thinned.angle = angle;
                    result.push_back(whole);
                    result.push_back(thinned);
                }
    // F6: F1 on a hole, with shorter joins.
    for (const double hole : {3., 4., 6.})
        for (const double d : {0.75, 1., 1.5, 2.5, 3.75}) {
            InfillCase straight{infill_case("F6", Infill::OnLowOffHigh, Two, {1, 0}, Lagged, d)};
            InfillCase half{infill_case("F6", Infill::OnLowOffHigh, Two, {1, 0}, Lagged, d, true, 0.25)};
            straight.hole = half.hole = hole;
            if (d < 3.) {
                result.push_back(straight);
                result.push_back(half);
            }
            // Four stretches and the lead-ins of 4 mm have to be shorter than one turn of the hole.
            if (4. * d + 4. < 3.14159265358979323846 * (hole + 0.42) - 0.1) {
                InfillCase apart{infill_case("F6", Infill::OnLowOffHigh, Two, {1, 0}, Today, d)};
                apart.join.layout = Layout::StepsApart, apart.hole = hole;
                result.push_back(apart);
            }
        }
    // F7: a hole's wall at full height on arrival, with solid lines beside it.
    for (const Wall *wall : {&Two, &PotFace})
        result.push_back(infill_case("F7", Infill::SolidAtHole, *wall, {1, 0}, Straight, 1.));
    // F8: one perimeter, from the infill a whole layer up onto the face.
    for (const double d : {2.5, 5.})
        for (const Form form : {Straight, Lagged, Today})
            for (const double angle : {90., 45.}) {
                InfillCase one{infill_case("F8", Infill::ClimbOnePerimeter, OneWall, {0}, form, d)};
                one.angle = angle;
                result.push_back(one);
            }
    return result;
}

// The wide set: the other join lengths and layers, for the shortest join per layer height.
std::vector<InfillCase> infill_wide()
{
    std::vector<InfillCase> result;
    for (const double layer : {0.15, 0.20, 0.24})
        for (const double d : {0.75, 1., 1.5, 2.5, 3.75, 5.})
            for (const Form form : {Lagged, Today}) {
                result.push_back(infill_case("F1", Infill::OnLowOffHigh, Two, {1, 0}, form, d, false, 0.25, layer));
                result.push_back(infill_case("F1", Infill::OnLowOffHigh, Two, {1, 0}, form, d, true, 0.25, layer));
                result.push_back(infill_case("F4 (i)", Infill::ClimbWhole, Three, {2}, form, d, false, 0.25, layer));
                result.push_back(
                    infill_case("F8", Infill::ClimbOnePerimeter, OneWall, {0}, form, d, false, 0.25, layer));
                InfillCase apart{infill_case("F1", Infill::OnLowOffHigh, Two, {1, 0}, form, d, false, 0.25, layer)};
                apart.join.layout = Layout::StepsApart;
                result.push_back(apart);
                result.push_back(
                    infill_case("F3", Infill::LowFromPToQ, Three, {2, 1, 0}, form, d, false, 0.25, layer));
            }
    return result;
}

std::vector<Verdict> judged_infill(const std::vector<InfillCase> &cases, const std::string &pictures = {})
{
    std::vector<Verdict> result(cases.size());
    side_by_side(cases.size(), [&](const std::size_t i) {
        const InfillCase &made{cases[i]};
        const Built built{build_infill(made.join, made.kind, made.angle, made.hole)};
        for (const Built::Read &read : built.reads)
            if (std::abs(sum_of(made.join, built, read) - 1.) > 0.002)
                throw std::logic_error("the passes of " + made.key() + " do not bring what its lines need");
        result[i] = judge(made.join, built);
        if (!pictures.empty()) {
            std::string name{made.key()};
            for (char &c : name)
                if (c == ' ' || c == ',' || c == '/')
                    c = '_';
            draw(made.join, built, pictures + "/" + name + ".svg");
        }
    });
    return result;
}

// The in, out, in order also steps between two lines on the upper half floor, at the path's way back to Q: a case of
// STEP-03's kind at half the layer, which the list of F cases does not hold.
std::vector<Join> half_steps()
{
    std::vector<Join> result;
    for (const Wall *wall : {&Three, &Pot})
        for (const std::vector<std::size_t> &order : {std::vector<std::size_t>{1, 2}, std::vector<std::size_t>{2, 1}})
            for (const Form form : {Straight, Lagged, Today}) {
                Join join{"W3 half", Kind::Steps, *wall, order};
                join.layer = 0.075, join.form = form;
                result.push_back(join);
                join.layout = Layout::HalfLine, join.tail = 0.25, join.part = 0.5;
                result.push_back(join);
                join.layout = Layout::StepsApart;
                result.push_back(join);
            }
    return result;
}

std::vector<std::string> keys_of(const std::vector<InfillCase> &cases)
{
    std::vector<std::string> result;
    for (const InfillCase &made : cases)
        result.push_back(made.key());
    return result;
}

} // namespace

// BEGIN recorded infill
const std::vector<Recorded> RecordedInfill{
    {"F1 2x.42 10, layout 1, R 1.5a", Result::RuledOut, 0.7902},
    {"F2 2x.42 10, layout 1, R 1.5a", Result::RuledOut, 0.7324},
    {"F1 2x.42 10, layout 1, R 1.5b", Result::RuledOut, 0.8740},
    {"F2 2x.42 10, layout 1, R 1.5b", Result::RuledOut, 0.7620},
    {"F1 2x.42 10, layout 1, R 1.5c", Result::RuledOut, 0.9430},
    {"F2 2x.42 10, layout 1, R 1.5c", Result::RuledOut, 0.7925},
    {"F1 2x.42 10, layout 5, R 1.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9820},
    {"F2 2x.42 10, layout 5, R 1.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9405},
    {"F1 2x.42 10, layout 5, R 1.5b, part 0.5 tail 1", Result::RuledOut, 0.9346},
    {"F2 2x.42 10, layout 5, R 1.5b, part 0.5 tail 1", Result::RuledOut, 0.8360},
    {"F1 2x.42 10, layout 7, R 1.5b", Result::RuledOut, 0.9500},
    {"F1 2x.42 10, layout 7, R 1.5c", Result::RuledOut, 0.9472},
    {"F1 2x.42 10, layout 1, R 2.5a", Result::RuledOut, 0.8011},
    {"F2 2x.42 10, layout 1, R 2.5a", Result::RuledOut, 0.7383},
    {"F1 2x.42 10, layout 1, R 2.5b", Result::RuledOut, 0.8604},
    {"F2 2x.42 10, layout 1, R 2.5b", Result::RuledOut, 0.7600},
    {"F1 2x.42 10, layout 1, R 2.5c", Result::RuledOut, 0.9078},
    {"F2 2x.42 10, layout 1, R 2.5c", Result::RuledOut, 0.7662},
    {"F1 2x.42 10, layout 5, R 2.5b, part 0.5 tail 0.25", Result::Breaks, 0.9897},
    {"F2 2x.42 10, layout 5, R 2.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9424},
    {"F1 2x.42 10, layout 5, R 2.5b, part 0.5 tail 1", Result::RuledOut, 0.9610},
    {"F2 2x.42 10, layout 5, R 2.5b, part 0.5 tail 1", Result::RuledOut, 0.8402},
    {"F1 2x.42 10, layout 7, R 2.5b", Result::RuledOut, 0.9820},
    {"F1 2x.42 10, layout 7, R 2.5c", Result::RuledOut, 0.9790},
    {"F1 2x.42 10, layout 1, R 3.75a", Result::RuledOut, 0.8094},
    {"F2 2x.42 10, layout 1, R 3.75a", Result::RuledOut, 0.7414},
    {"F1 2x.42 10, layout 1, R 3.75b", Result::RuledOut, 0.8549},
    {"F2 2x.42 10, layout 1, R 3.75b", Result::RuledOut, 0.7597},
    {"F1 2x.42 10, layout 1, R 3.75c", Result::RuledOut, 0.8832},
    {"F2 2x.42 10, layout 1, R 3.75c", Result::RuledOut, 0.7609},
    {"F1 2x.42 10, layout 5, R 3.75b, part 0.5 tail 0.25", Result::Breaks, 0.9949},
    {"F2 2x.42 10, layout 5, R 3.75b, part 0.5 tail 0.25", Result::RuledOut, 0.9464},
    {"F1 2x.42 10, layout 5, R 3.75b, part 0.5 tail 1", Result::RuledOut, 0.9781},
    {"F2 2x.42 10, layout 5, R 3.75b, part 0.5 tail 1", Result::RuledOut, 0.8415},
    {"F1 2x.42 10, layout 7, R 3.75b", Result::Meets, 0.9995},
    {"F1 2x.42 10, layout 7, R 3.75c", Result::AtBar, 0.9923},
    {"F1 pot E/I1 10, layout 1, R 1.5a", Result::RuledOut, 0.7640},
    {"F2 pot E/I1 10, layout 1, R 1.5a", Result::RuledOut, 0.7435},
    {"F1 pot E/I1 10, layout 1, R 1.5b", Result::RuledOut, 0.8805},
    {"F2 pot E/I1 10, layout 1, R 1.5b", Result::RuledOut, 0.7805},
    {"F1 pot E/I1 10, layout 1, R 1.5c", Result::RuledOut, 0.9018},
    {"F2 pot E/I1 10, layout 1, R 1.5c", Result::RuledOut, 0.8253},
    {"F1 pot E/I1 10, layout 5, R 1.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9841},
    {"F2 pot E/I1 10, layout 5, R 1.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9583},
    {"F1 pot E/I1 10, layout 5, R 1.5b, part 0.5 tail 1", Result::RuledOut, 0.8783},
    {"F2 pot E/I1 10, layout 5, R 1.5b, part 0.5 tail 1", Result::RuledOut, 0.8387},
    {"F1 pot E/I1 10, layout 7, R 1.5b", Result::RuledOut, 0.8910},
    {"F1 pot E/I1 10, layout 7, R 1.5c", Result::RuledOut, 0.8699},
    {"F1 pot E/I1 10, layout 1, R 2.5a", Result::RuledOut, 0.7759},
    {"F2 pot E/I1 10, layout 1, R 2.5a", Result::RuledOut, 0.7517},
    {"F1 pot E/I1 10, layout 1, R 2.5b", Result::RuledOut, 0.8598},
    {"F2 pot E/I1 10, layout 1, R 2.5b", Result::RuledOut, 0.7793},
    {"F1 pot E/I1 10, layout 1, R 2.5c", Result::RuledOut, 0.9217},
    {"F2 pot E/I1 10, layout 1, R 2.5c", Result::RuledOut, 0.7844},
    {"F1 pot E/I1 10, layout 5, R 2.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9541},
    {"F2 pot E/I1 10, layout 5, R 2.5b, part 0.5 tail 0.25", Result::RuledOut, 0.9240},
    {"F1 pot E/I1 10, layout 5, R 2.5b, part 0.5 tail 1", Result::RuledOut, 0.8934},
    {"F2 pot E/I1 10, layout 5, R 2.5b, part 0.5 tail 1", Result::RuledOut, 0.8389},
    {"F1 pot E/I1 10, layout 7, R 2.5b", Result::RuledOut, 0.9321},
    {"F1 pot E/I1 10, layout 7, R 2.5c", Result::RuledOut, 0.9307},
    {"F1 pot E/I1 10, layout 1, R 3.75a", Result::RuledOut, 0.7898},
    {"F2 pot E/I1 10, layout 1, R 3.75a", Result::RuledOut, 0.7561},
    {"F1 pot E/I1 10, layout 1, R 3.75b", Result::RuledOut, 0.8534},
    {"F2 pot E/I1 10, layout 1, R 3.75b", Result::RuledOut, 0.7804},
    {"F1 pot E/I1 10, layout 1, R 3.75c", Result::RuledOut, 0.8900},
    {"F2 pot E/I1 10, layout 1, R 3.75c", Result::RuledOut, 0.7781},
    {"F1 pot E/I1 10, layout 5, R 3.75b, part 0.5 tail 0.25", Result::RuledOut, 0.9220},
    {"F2 pot E/I1 10, layout 5, R 3.75b, part 0.5 tail 0.25", Result::RuledOut, 0.9033},
    {"F1 pot E/I1 10, layout 5, R 3.75b, part 0.5 tail 1", Result::RuledOut, 0.8942},
    {"F2 pot E/I1 10, layout 5, R 3.75b, part 0.5 tail 1", Result::RuledOut, 0.8390},
    {"F1 pot E/I1 10, layout 7, R 3.75b", Result::RuledOut, 0.9581},
    {"F1 pot E/I1 10, layout 7, R 3.75c", Result::RuledOut, 0.9684},
    {"F1 2x.42 10, layout 7, R 5b", Result::Meets, 0.9998},
    {"F1 2x.42 10, layout 7, R 5c", Result::Meets, 1.0000},
    {"F1 pot E/I1 10, layout 7, R 5b", Result::Open, 0.9725},
    {"F1 pot E/I1 10, layout 7, R 5c", Result::Open, 0.9812},
    {"F3 3x.42 210, layout 1, R 2.5a", Result::Open, 0.9575},
    {"F3 3x.42 210, layout 1, R 2.5b", Result::Meets, 0.9996},
    {"F3 3x.42 210, layout 1, R 2.5c", Result::Meets, 1.0000},
    {"F3 3x.42 210, layout 1, R 5a", Result::Open, 0.9765},
    {"F3 3x.42 210, layout 1, R 5b", Result::Meets, 1.0000},
    {"F3 3x.42 210, layout 1, R 5c", Result::Meets, 0.9996},
    {"F3 pot 210, layout 1, R 2.5a", Result::RuledOut, 0.9387},
    {"F3 pot 210, layout 1, R 2.5b", Result::Meets, 0.9947},
    {"F3 pot 210, layout 1, R 2.5c", Result::AtBar, 0.9922},
    {"F3 pot 210, layout 1, R 5a", Result::Open, 0.9646},
    {"F3 pot 210, layout 1, R 5b", Result::Meets, 1.0000},
    {"F3 pot 210, layout 1, R 5c", Result::Meets, 0.9997},
    {"F4 (i) 3x.42 2, layout 1, R 2.5a", Result::AtBar, 0.9881},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5a", Result::RuledOut, 0.9060},
    {"F4 (i) 3x.42 2, layout 1, R 2.5a, line at 45 deg", Result::AtBar, 0.9881},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5a, line at 45 deg", Result::RuledOut, 0.9685},
    {"F4 (i) 3x.42 2, layout 1, R 2.5a, line at 10 deg", Result::AtBar, 0.9881},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5a, line at 10 deg", Result::RuledOut, 0.7946},
    {"F4 (i) 3x.42 2, layout 1, R 2.5a, line at 170 deg", Result::AtBar, 0.9881},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5a, line at 170 deg", Result::RuledOut, 0.7947},
    {"F4 (i) 3x.42 2, layout 1, R 2.5b", Result::Meets, 0.9952},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5b", Result::RuledOut, 0.9061},
    {"F4 (i) 3x.42 2, layout 1, R 2.5b, line at 45 deg", Result::Meets, 0.9953},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5b, line at 45 deg", Result::RuledOut, 0.9685},
    {"F4 (i) 3x.42 2, layout 1, R 2.5b, line at 10 deg", Result::Meets, 0.9952},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5b, line at 10 deg", Result::RuledOut, 0.7946},
    {"F4 (i) 3x.42 2, layout 1, R 2.5b, line at 170 deg", Result::Meets, 0.9952},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5b, line at 170 deg", Result::RuledOut, 0.7947},
    {"F4 (i) 3x.42 2, layout 1, R 2.5c", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5c", Result::RuledOut, 0.9075},
    {"F4 (i) 3x.42 2, layout 1, R 2.5c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5c, line at 45 deg", Result::RuledOut, 0.9690},
    {"F4 (i) 3x.42 2, layout 1, R 2.5c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5c, line at 10 deg", Result::RuledOut, 0.7946},
    {"F4 (i) 3x.42 2, layout 1, R 2.5c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 2.5c, line at 170 deg", Result::RuledOut, 0.7947},
    {"F4 (i) 3x.42 2, layout 1, R 5a", Result::Meets, 0.9937},
    {"F4 (ii) 3x.42 2, layout 1, R 5a", Result::RuledOut, 0.9063},
    {"F4 (i) 3x.42 2, layout 1, R 5a, line at 45 deg", Result::Meets, 0.9937},
    {"F4 (ii) 3x.42 2, layout 1, R 5a, line at 45 deg", Result::RuledOut, 0.9687},
    {"F4 (i) 3x.42 2, layout 1, R 5a, line at 10 deg", Result::Meets, 0.9940},
    {"F4 (ii) 3x.42 2, layout 1, R 5a, line at 10 deg", Result::RuledOut, 0.7946},
    {"F4 (i) 3x.42 2, layout 1, R 5a, line at 170 deg", Result::Meets, 0.9940},
    {"F4 (ii) 3x.42 2, layout 1, R 5a, line at 170 deg", Result::RuledOut, 0.7947},
    {"F4 (i) 3x.42 2, layout 1, R 5b", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5b", Result::RuledOut, 0.9064},
    {"F4 (i) 3x.42 2, layout 1, R 5b, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5b, line at 45 deg", Result::RuledOut, 0.9687},
    {"F4 (i) 3x.42 2, layout 1, R 5b, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5b, line at 10 deg", Result::RuledOut, 0.7946},
    {"F4 (i) 3x.42 2, layout 1, R 5b, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5b, line at 170 deg", Result::RuledOut, 0.7947},
    {"F4 (i) 3x.42 2, layout 1, R 5c", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5c", Result::RuledOut, 0.9075},
    {"F4 (i) 3x.42 2, layout 1, R 5c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5c, line at 45 deg", Result::RuledOut, 0.9690},
    {"F4 (i) 3x.42 2, layout 1, R 5c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5c, line at 10 deg", Result::RuledOut, 0.7946},
    {"F4 (i) 3x.42 2, layout 1, R 5c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (ii) 3x.42 2, layout 1, R 5c, line at 170 deg", Result::RuledOut, 0.7947},
    {"F4 (i) pot 2, layout 1, R 2.5a", Result::AtBar, 0.9881},
    {"F4 (ii) pot 2, layout 1, R 2.5a", Result::RuledOut, 0.9068},
    {"F4 (i) pot 2, layout 1, R 2.5a, line at 45 deg", Result::AtBar, 0.9881},
    {"F4 (ii) pot 2, layout 1, R 2.5a, line at 45 deg", Result::RuledOut, 0.9669},
    {"F4 (i) pot 2, layout 1, R 2.5a, line at 10 deg", Result::AtBar, 0.9881},
    {"F4 (ii) pot 2, layout 1, R 2.5a, line at 10 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 2.5a, line at 170 deg", Result::AtBar, 0.9881},
    {"F4 (ii) pot 2, layout 1, R 2.5a, line at 170 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 2.5b", Result::Meets, 0.9952},
    {"F4 (ii) pot 2, layout 1, R 2.5b", Result::RuledOut, 0.9070},
    {"F4 (i) pot 2, layout 1, R 2.5b, line at 45 deg", Result::Meets, 0.9953},
    {"F4 (ii) pot 2, layout 1, R 2.5b, line at 45 deg", Result::RuledOut, 0.9669},
    {"F4 (i) pot 2, layout 1, R 2.5b, line at 10 deg", Result::Meets, 0.9952},
    {"F4 (ii) pot 2, layout 1, R 2.5b, line at 10 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 2.5b, line at 170 deg", Result::Meets, 0.9952},
    {"F4 (ii) pot 2, layout 1, R 2.5b, line at 170 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 2.5c", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 2.5c", Result::RuledOut, 0.9082},
    {"F4 (i) pot 2, layout 1, R 2.5c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 2.5c, line at 45 deg", Result::RuledOut, 0.9673},
    {"F4 (i) pot 2, layout 1, R 2.5c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 2.5c, line at 10 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 2.5c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 2.5c, line at 170 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 5a", Result::Meets, 0.9937},
    {"F4 (ii) pot 2, layout 1, R 5a", Result::RuledOut, 0.9070},
    {"F4 (i) pot 2, layout 1, R 5a, line at 45 deg", Result::Meets, 0.9937},
    {"F4 (ii) pot 2, layout 1, R 5a, line at 45 deg", Result::RuledOut, 0.9670},
    {"F4 (i) pot 2, layout 1, R 5a, line at 10 deg", Result::Meets, 0.9940},
    {"F4 (ii) pot 2, layout 1, R 5a, line at 10 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 5a, line at 170 deg", Result::Meets, 0.9940},
    {"F4 (ii) pot 2, layout 1, R 5a, line at 170 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 5b", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5b", Result::RuledOut, 0.9073},
    {"F4 (i) pot 2, layout 1, R 5b, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5b, line at 45 deg", Result::RuledOut, 0.9670},
    {"F4 (i) pot 2, layout 1, R 5b, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5b, line at 10 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 5b, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5b, line at 170 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 5c", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5c", Result::RuledOut, 0.9083},
    {"F4 (i) pot 2, layout 1, R 5c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5c, line at 45 deg", Result::RuledOut, 0.9673},
    {"F4 (i) pot 2, layout 1, R 5c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5c, line at 10 deg", Result::RuledOut, 0.7949},
    {"F4 (i) pot 2, layout 1, R 5c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (ii) pot 2, layout 1, R 5c, line at 170 deg", Result::RuledOut, 0.7949},
    {"F6 2x.42 10, layout 1, R 0.75b, hole 3", Result::RuledOut, 0.9060},
    {"F6 2x.42 10, layout 5, R 0.75b, part 0.5 tail 0.25, hole 3", Result::RuledOut, 0.9589},
    {"F6 2x.42 10, layout 7, R 0.75c, hole 3", Result::RuledOut, 0.8985},
    {"F6 2x.42 10, layout 1, R 1b, hole 3", Result::RuledOut, 0.9039},
    {"F6 2x.42 10, layout 5, R 1b, part 0.5 tail 0.25, hole 3", Result::RuledOut, 0.9590},
    {"F6 2x.42 10, layout 7, R 1c, hole 3", Result::RuledOut, 0.9358},
    {"F6 2x.42 10, layout 1, R 1.5b, hole 3", Result::RuledOut, 0.8854},
    {"F6 2x.42 10, layout 5, R 1.5b, part 0.5 tail 0.25, hole 3", Result::RuledOut, 0.9676},
    {"F6 2x.42 10, layout 7, R 1.5c, hole 3", Result::RuledOut, 0.9685},
    {"F6 2x.42 10, layout 1, R 2.5b, hole 3", Result::RuledOut, 0.8699},
    {"F6 2x.42 10, layout 5, R 2.5b, part 0.5 tail 0.25, hole 3", Result::RuledOut, 0.9808},
    {"F6 2x.42 10, layout 1, R 0.75b, hole 4", Result::RuledOut, 0.9037},
    {"F6 2x.42 10, layout 5, R 0.75b, part 0.5 tail 0.25, hole 4", Result::RuledOut, 0.9609},
    {"F6 2x.42 10, layout 7, R 0.75c, hole 4", Result::RuledOut, 0.8885},
    {"F6 2x.42 10, layout 1, R 1b, hole 4", Result::RuledOut, 0.9006},
    {"F6 2x.42 10, layout 5, R 1b, part 0.5 tail 0.25, hole 4", Result::RuledOut, 0.9624},
    {"F6 2x.42 10, layout 7, R 1c, hole 4", Result::RuledOut, 0.9290},
    {"F6 2x.42 10, layout 1, R 1.5b, hole 4", Result::RuledOut, 0.8828},
    {"F6 2x.42 10, layout 5, R 1.5b, part 0.5 tail 0.25, hole 4", Result::RuledOut, 0.9701},
    {"F6 2x.42 10, layout 7, R 1.5c, hole 4", Result::RuledOut, 0.9671},
    {"F6 2x.42 10, layout 1, R 2.5b, hole 4", Result::RuledOut, 0.8675},
    {"F6 2x.42 10, layout 5, R 2.5b, part 0.5 tail 0.25, hole 4", Result::RuledOut, 0.9816},
    {"F6 2x.42 10, layout 1, R 0.75b, hole 6", Result::RuledOut, 0.8996},
    {"F6 2x.42 10, layout 5, R 0.75b, part 0.5 tail 0.25, hole 6", Result::RuledOut, 0.9665},
    {"F6 2x.42 10, layout 7, R 0.75c, hole 6", Result::RuledOut, 0.8790},
    {"F6 2x.42 10, layout 1, R 1b, hole 6", Result::RuledOut, 0.8981},
    {"F6 2x.42 10, layout 5, R 1b, part 0.5 tail 0.25, hole 6", Result::RuledOut, 0.9667},
    {"F6 2x.42 10, layout 7, R 1c, hole 6", Result::RuledOut, 0.9184},
    {"F6 2x.42 10, layout 1, R 1.5b, hole 6", Result::RuledOut, 0.8798},
    {"F6 2x.42 10, layout 5, R 1.5b, part 0.5 tail 0.25, hole 6", Result::RuledOut, 0.9731},
    {"F6 2x.42 10, layout 7, R 1.5c, hole 6", Result::RuledOut, 0.9643},
    {"F6 2x.42 10, layout 1, R 2.5b, hole 6", Result::RuledOut, 0.8649},
    {"F6 2x.42 10, layout 5, R 2.5b, part 0.5 tail 0.25, hole 6", Result::RuledOut, 0.9837},
    {"F6 2x.42 10, layout 7, R 2.5c, hole 6", Result::RuledOut, 0.9827},
    {"F6 2x.42 10, layout 7, R 3.75c, hole 6", Result::Meets, 0.9946},
    {"F7 2x.42 10, layout 1, R 1a", Result::Breaks, 1.0000},
    {"F7 pot E/I1 10, layout 1, R 1a", Result::Breaks, 1.0000},
    {"F8 1x.42 0, layout 1, R 2.5a", Result::RuledOut, 0.9679},
    {"F8 1x.42 0, layout 1, R 2.5a, line at 45 deg", Result::RuledOut, 0.9680},
    {"F8 1x.42 0, layout 1, R 2.5b", Result::RuledOut, 0.9795},
    {"F8 1x.42 0, layout 1, R 2.5b, line at 45 deg", Result::RuledOut, 0.9795},
    {"F8 1x.42 0, layout 1, R 2.5c", Result::RuledOut, 0.9672},
    {"F8 1x.42 0, layout 1, R 2.5c, line at 45 deg", Result::RuledOut, 0.9704},
    {"F8 1x.42 0, layout 1, R 5a", Result::RuledOut, 0.9830},
    {"F8 1x.42 0, layout 1, R 5a, line at 45 deg", Result::RuledOut, 0.9829},
    {"F8 1x.42 0, layout 1, R 5b", Result::Meets, 0.9952},
    {"F8 1x.42 0, layout 1, R 5b, line at 45 deg", Result::Meets, 0.9962},
    {"F8 1x.42 0, layout 1, R 5c", Result::Meets, 1.0000},
    {"F8 1x.42 0, layout 1, R 5c, line at 45 deg", Result::Meets, 1.0000},
    {"W3 half 3x.42 12, layout 1, R 5a, h 0.075", Result::RuledOut, 0.6491},
    {"W3 half 3x.42 12, layout 5, R 5a, part 0.5 tail 0.25, h 0.075", Result::RuledOut, 0.9817},
    {"W3 half 3x.42 12, layout 7, R 5a, h 0.075", Result::Open, 0.9775},
    {"W3 half 3x.42 12, layout 1, R 5b, h 0.075", Result::RuledOut, 0.6971},
    {"W3 half 3x.42 12, layout 5, R 5b, part 0.5 tail 0.25, h 0.075", Result::Meets, 0.9988},
    {"W3 half 3x.42 12, layout 7, R 5b, h 0.075", Result::Meets, 1.0000},
    {"W3 half 3x.42 12, layout 1, R 5c, h 0.075", Result::RuledOut, 0.7528},
    {"W3 half 3x.42 12, layout 5, R 5c, part 0.5 tail 0.25, h 0.075", Result::Meets, 0.9947},
    {"W3 half 3x.42 12, layout 7, R 5c, h 0.075", Result::Meets, 0.9995},
    {"W3 half 3x.42 21, layout 1, R 5a, h 0.075", Result::RuledOut, 0.6490},
    {"W3 half 3x.42 21, layout 5, R 5a, part 0.5 tail 0.25, h 0.075", Result::RuledOut, 0.9816},
    {"W3 half 3x.42 21, layout 7, R 5a, h 0.075", Result::Open, 0.9775},
    {"W3 half 3x.42 21, layout 1, R 5b, h 0.075", Result::RuledOut, 0.6971},
    {"W3 half 3x.42 21, layout 5, R 5b, part 0.5 tail 0.25, h 0.075", Result::Meets, 0.9988},
    {"W3 half 3x.42 21, layout 7, R 5b, h 0.075", Result::Meets, 1.0000},
    {"W3 half 3x.42 21, layout 1, R 5c, h 0.075", Result::RuledOut, 0.7528},
    {"W3 half 3x.42 21, layout 5, R 5c, part 0.5 tail 0.25, h 0.075", Result::Meets, 0.9946},
    {"W3 half 3x.42 21, layout 7, R 5c, h 0.075", Result::Meets, 0.9995},
    {"W3 half pot 12, layout 1, R 5a, h 0.075", Result::RuledOut, 0.6675},
    {"W3 half pot 12, layout 5, R 5a, part 0.5 tail 0.25, h 0.075", Result::RuledOut, 0.9424},
    {"W3 half pot 12, layout 7, R 5a, h 0.075", Result::AtBar, 0.9928},
    {"W3 half pot 12, layout 1, R 5b, h 0.075", Result::RuledOut, 0.7235},
    {"W3 half pot 12, layout 5, R 5b, part 0.5 tail 0.25, h 0.075", Result::RuledOut, 0.9698},
    {"W3 half pot 12, layout 7, R 5b, h 0.075", Result::Meets, 0.9998},
    {"W3 half pot 12, layout 1, R 5c, h 0.075", Result::RuledOut, 0.8206},
    {"W3 half pot 12, layout 5, R 5c, part 0.5 tail 0.25, h 0.075", Result::RuledOut, 0.9809},
    {"W3 half pot 12, layout 7, R 5c, h 0.075", Result::Meets, 0.9997},
    {"W3 half pot 21, layout 1, R 5a, h 0.075", Result::RuledOut, 0.6170},
    {"W3 half pot 21, layout 5, R 5a, part 0.5 tail 0.25, h 0.075", Result::AtBar, 0.9881},
    {"W3 half pot 21, layout 7, R 5a, h 0.075", Result::Open, 0.9447},
    {"W3 half pot 21, layout 1, R 5b, h 0.075", Result::RuledOut, 0.7030},
    {"W3 half pot 21, layout 5, R 5b, part 0.5 tail 0.25, h 0.075", Result::Breaks, 0.9949},
    {"W3 half pot 21, layout 7, R 5b, h 0.075", Result::Open, 0.9713},
    {"W3 half pot 21, layout 1, R 5c, h 0.075", Result::RuledOut, 0.7794},
    {"W3 half pot 21, layout 5, R 5c, part 0.5 tail 0.25, h 0.075", Result::Breaks, 0.9951},
    {"W3 half pot 21, layout 7, R 5c, h 0.075", Result::Meets, 1.0000},
};
// END recorded infill

TEST_CASE("Arachne 3D joins: with infill, core set", "[Arachne3D][Joins]")
{
    const std::vector<InfillCase> cases{infill_core()};
    std::vector<std::string> keys{keys_of(cases)};
    std::vector<Verdict> verdicts{judged_infill(cases)};
    const std::vector<Join> steps{half_steps()};
    const std::vector<Verdict> of_steps{judged(steps)};
    for (const std::string &key : keys_of(steps))
        keys.push_back(key);
    verdicts.insert(verdicts.end(), of_steps.begin(), of_steps.end());
    check_recorded(keys, verdicts, RecordedInfill);

    // The gate of STEP-06: neither the face join on low, off high nor the climb from the infill is thrown out on any
    // wall by every case.
    std::map<std::string, bool> left;
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const std::string &id{cases[i].join.id};
        if (id == "F1" || id == "F4 (i)")
            left[id + " " + cases[i].join.wall.name] |= verdicts[i].result == Result::Meets ||
                verdicts[i].result == Result::AtBar || verdicts[i].result == Result::Open;
    }
    CHECK(left.size() == 4);
    for (const auto &[join, found] : left) {
        INFO(join);
        CHECK(found);
    }
}

// Audit 064, finding 07: the lower pass of I2 runs from P to Q only. Behind P its lower floor stays empty, and the upper
// lap, which comes last, lays the whole height there.
TEST_CASE("Arachne 3D joins: the climb from the infill is the join the order counts", "[Arachne3D][Joins]")
{
    const InfillCase made{infill_case("F4 (i)", Infill::ClimbWhole, Three, {2}, Lagged, 5.)};
    const Built built{build_infill(made.join, made.kind, made.angle)};
    double behind{0.}; // mm3 meant for I2 of layer n+1 over the millimetre behind P
    for (const Built::Amount &amount : built.amounts)
        if (amount.line == 2 && amount.layer == 1 && (amount.from + amount.to) / 2. > -1.5 &&
            (amount.from + amount.to) / 2. < -0.5)
            behind += amount.volume;
    CHECK(behind == Approx(Three.widths[2] * built.layer * 1.).epsilon(0.02));
    REQUIRE(built.reads.size() == 1);
    CHECK(built.reads.front().halves == 3);
    // An infill line ends in its anchor, almost along the wall: the core set has it from both sides.
    std::set<double> angles;
    for (const InfillCase &other : infill_core())
        if (other.join.id == "F4 (i)")
            angles.insert(other.angle);
    CHECK(angles.count(10.) == 1);
    CHECK(angles.count(170.) == 1);
}

namespace {

// A wall of one line, read over 3 mm, and beside it, clear of it, a line across the wall which brings `share` of its
// plastic. Both passes start 3 mm before what is read.
Built line_across(const double share)
{
    constexpr double H{0.15}, W{0.42};
    Built built;
    built.layer = H;
    built.align = -W / 2.;
    built.region = {-5., 3.5, -1., 8.5};
    built.line_extra.assign(1, 0.);
    built.passes.push_back({{{-4.5, 0., H, W * H}, {3., 0., H, W * H}}, H});
    built.passes.push_back({{{0., 8., H, share * W * H}, {0., 0.7, H, share * W * H}}, H});
    built.uncounted.insert(2);
    built.reads = {{0, 0, -1.5, 1.5}};
    built.across = {{{0., 5.}, {0., 2.}, W, 0.}};
    return built;
}

} // namespace

TEST_CASE("Arachne 3D joins: a line across the wall is read like a line along it", "[Arachne3D][Joins]")
{
    const Join join{"across", Kind::Steps, OneWall, {0}};

    // 2 % short: below the bar, and the older reading, which is of this line too, saves it.
    const Verdict little{judge(join, line_across(0.98))};
    CHECK(little.plan.line == 99);
    CHECK(little.older == Approx(0.98).margin(0.005));
    CHECK(little.strict == Approx(0.98).margin(0.005));
    CHECK(std::string{name_of(little.result)} == name_of(Result::Open));

    // 10 % short: ruled out, whole though the line along the wall is.
    const Verdict much{judge(join, line_across(0.90))};
    CHECK(much.older == Approx(0.90).margin(0.005));
    CHECK(std::string{name_of(much.result)} == name_of(Result::RuledOut));

    // The same with no line along the wall which could be read.
    Built alone{line_across(0.90)};
    alone.reads.clear();
    const Verdict only{judge(join, alone)};
    CHECK(only.older == Approx(0.90).margin(0.005));
    CHECK(std::string{name_of(only.result)} == name_of(Result::RuledOut));

    // A case of the core set whose line across reads differently with coarse and fine columns: the finer reading which
    // then settles it has to be of that line too.
    InfillCase thinned{infill_case("F4 (ii)", Infill::ClimbThinned, Three, {2}, Straight, 2.5)};
    thinned.angle = 45.;
    const Verdict climb{judge(thinned.join, build_infill(thinned.join, thinned.kind, thinned.angle))};
    INFO(Verdict::head() << " = " << climb.row());
    CHECK(climb.plan.line == 99);
    CHECK(climb.e <= ErrorLimit);
    CHECK(std::string{name_of(climb.result)} != name_of(Result::NotJudged));
}

namespace {

// The climb from the infill at the lengths, layers, widths and curve steepness the product has a result for: from the
// case 10 mm, 0.15 mm layer, lines of 0.42, steepness 12, one value at a time (plan of the order, CL-01).
std::vector<InfillCase> climb_ranges()
{
    std::vector<InfillCase> result;
    const auto climb = [&result](const Wall &wall, const double d, const double angle, const double layer = 0.15,
                           const double steepness = Today.steepness) {
        Form form{Today};
        form.steepness = steepness;
        InfillCase made{infill_case("F4 (i)", Infill::ClimbWhole, wall, {2}, form, d, false, 0.25, layer)};
        made.angle = angle;
        result.push_back(made);
    };
    // Every length from the shortest the setting allows: below what bound the climb is ruled out.
    for (const Wall *wall : {&Three, &Pot})
        for (const double d : {0.5, 0.75, 1., 1.5, 3.75})
            climb(*wall, d, 90.);
    climb(Three, 7.5, 90.);
    for (const Wall *wall : {&Three, &Pot})
        for (const double d : {10., 30.})
            for (const double angle : {90., 45., 10., 170.})
                climb(*wall, d, angle);
    for (const double layer : {0.10, 0.30})
        climb(Three, 10., 90., layer);
    for (const double innermost : {0.34, 0.68}) {
        static const Wall narrow{"3x.42 I2 .34", {0.42, 0.42, 0.34}, false};
        static const Wall wide{"3x.42 I2 .68", {0.42, 0.42, 0.68}, false};
        climb(innermost < 0.42 ? narrow : wide, 10., 90.);
    }
    for (const double steepness : {6., 20.})
        climb(Three, 10., 90., 0.15, steepness);
    // The shortest length with a result, at each end of the other ranges: a value which holds at 10 mm alone would say
    // nothing about the shortest climb.
    for (const double layer : {0.10, 0.24, 0.30})
        climb(Three, 1.5, 90., layer);
    for (const double innermost : {0.34, 0.68}) {
        static const Wall narrow{"3x.42 I2 .34", {0.42, 0.42, 0.34}, false};
        static const Wall wide{"3x.42 I2 .68", {0.42, 0.42, 0.68}, false};
        climb(innermost < 0.42 ? narrow : wide, 1.5, 90.);
    }
    for (const double steepness : {6., 20.})
        climb(Three, 1.5, 90., 0.15, steepness);
    // A wider innermost line asks for a longer climb.
    static const Wall broader{"3x.42 I2 .52", {0.42, 0.42, 0.52}, false};
    static const Wall broadest{"3x.42 I2 .68", {0.42, 0.42, 0.68}, false};
    for (const double d : {1.5, 2.5})
        climb(broader, d, 90.);
    for (const double d : {2.5, 3.75, 5.})
        climb(broadest, d, 90.);
    return result;
}

} // namespace

// BEGIN recorded climbs
const std::vector<Recorded> RecordedClimbs{
    {"F4 (i) 3x.42 2, layout 1, R 0.5c", Result::RuledOut, 0.9694},
    {"F4 (i) 3x.42 2, layout 1, R 0.75c", Result::RuledOut, 0.9749},
    {"F4 (i) 3x.42 2, layout 1, R 1c", Result::RuledOut, 0.9782},
    {"F4 (i) 3x.42 2, layout 1, R 1.5c", Result::AtBar, 0.9886},
    {"F4 (i) 3x.42 2, layout 1, R 3.75c", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 0.5c", Result::RuledOut, 0.9694},
    {"F4 (i) pot 2, layout 1, R 0.75c", Result::RuledOut, 0.9749},
    {"F4 (i) pot 2, layout 1, R 1c", Result::RuledOut, 0.9782},
    {"F4 (i) pot 2, layout 1, R 1.5c", Result::AtBar, 0.9886},
    {"F4 (i) pot 2, layout 1, R 3.75c", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 7.5c", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 30c", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 30c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 30c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 30c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 10c", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 10c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 10c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 10c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 30c", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 30c, line at 45 deg", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 30c, line at 10 deg", Result::Meets, 1.0000},
    {"F4 (i) pot 2, layout 1, R 30c, line at 170 deg", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, h 0.1", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, h 0.3", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 I2 .34 2, layout 1, R 10c", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 I2 .68 2, layout 1, R 10c", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, steepness 6", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 10c, steepness 20", Result::Meets, 1.0000},
    {"F4 (i) 3x.42 2, layout 1, R 1.5c, h 0.1", Result::AtBar, 0.9886},
    {"F4 (i) 3x.42 2, layout 1, R 1.5c, h 0.24", Result::AtBar, 0.9886},
    {"F4 (i) 3x.42 2, layout 1, R 1.5c, h 0.3", Result::AtBar, 0.9886},
    {"F4 (i) 3x.42 I2 .34 2, layout 1, R 1.5c", Result::Meets, 0.9963},
    {"F4 (i) 3x.42 I2 .68 2, layout 1, R 1.5c", Result::RuledOut, 0.9779},
    {"F4 (i) 3x.42 2, layout 1, R 1.5c, steepness 6", Result::AtBar, 0.9881},
    {"F4 (i) 3x.42 2, layout 1, R 1.5c, steepness 20", Result::AtBar, 0.9881},
    {"F4 (i) 3x.42 I2 .52 2, layout 1, R 1.5c", Result::RuledOut, 0.9817},
    {"F4 (i) 3x.42 I2 .52 2, layout 1, R 2.5c", Result::Meets, 0.9976},
    {"F4 (i) 3x.42 I2 .68 2, layout 1, R 2.5c", Result::AtBar, 0.9914},
    {"F4 (i) 3x.42 I2 .68 2, layout 1, R 3.75c", Result::Meets, 0.9999},
    {"F4 (i) 3x.42 I2 .68 2, layout 1, R 5c", Result::Meets, 1.0000},
};
// END recorded climbs

TEST_CASE("Arachne 3D joins: the climb from the infill over its ranges", "[Arachne3D][Joins][Climb]")
{
    const std::vector<InfillCase> cases{climb_ranges()};
    std::vector<std::string> keys{keys_of(cases)};
    std::vector<Verdict> verdicts{judged_infill(cases)};
    check_recorded(keys, verdicts, RecordedClimbs);

    // The one-line wall climbs over the same setting, as the product lays it (climb_over()): a straight slope without
    // extra plastic. Every case is to meet the bar: the lengths at the usual layer and width, and the ends of the
    // length at the ends of both, together as well.
    static const Wall thin{"1x.34", {0.34}, false}, broad{"1x.68", {0.68}, false};
    std::vector<Join> walls;
    const auto wall = [&walls](const Wall &of, const double layer, const double length) {
        Join join{join_of("W4", Kind::OneLine, of, {0}, Layout::Same, Straight)};
        join.link = length, join.layer = layer;
        walls.push_back(join);
    };
    for (const double length : {0.5, 1., 1.5, 2., 3., 10., 15., 20., 30.})
        wall(OneWall, 0.15, length);
    for (const Wall *of : {&thin, &broad})
        for (const double layer : {0.10, 0.30})
            for (const double length : {0.5, 3., 30.})
                wall(*of, layer, length);
    const std::vector<std::string> of_walls{keys_of(walls)};
    std::vector<Recorded> all_meet;
    for (const std::string &key : of_walls)
        all_meet.push_back({key.c_str(), Result::Meets, 1.});
    check_recorded(of_walls, judged(walls), all_meet);
}

void write_infill(const std::vector<std::string> &keys, const std::vector<Verdict> &verdicts, const std::string &file)
{
    std::FILE *out{std::fopen(file.c_str(), "w")};
    REQUIRE(out != nullptr);
    std::fprintf(out, "case\t%s\n", Verdict::head());
    for (std::size_t i = 0; i < keys.size(); ++i)
        std::fprintf(out, "%s\t%s\n", keys[i].c_str(), verdicts[i].row().c_str());
    std::fclose(out);
}

TEST_CASE("Arachne 3D joins: the table of the joins with infill", "[.][Arachne3D][Table]")
{
    const char *out{std::getenv("A3D_OUT")};
    REQUIRE(out != nullptr);
    const std::string folder{out};
    const std::vector<InfillCase> cases{infill_core()};
    write_infill(keys_of(cases), judged_infill(cases, folder + "/pictures"), folder + "/infill-core.tsv");
    const std::vector<Join> steps{half_steps()};
    write_infill(keys_of(steps), judged(steps), folder + "/infill-halfsteps.tsv");
}

TEST_CASE("Arachne 3D joins: the wide table of the joins with infill", "[.][Arachne3D][Wide]")
{
    const char *out{std::getenv("A3D_OUT")};
    REQUIRE(out != nullptr);
    const std::vector<InfillCase> cases{infill_wide()};
    write_infill(keys_of(cases), judged_infill(cases), std::string{out} + "/infill-wide.tsv");
}

// ---- CL-01: the climb which the product lays, in the model.

namespace {

namespace Rt = Slic3r::GCode::Routes;

// Along the first `d` mm of the climb of a route on a square wall of three lines: per piece the way from the start at
// which it ends, with the share of a half bead it lays; and the height of the nozzle there, in layers.
struct ProductClimb
{
    std::vector<std::pair<double, double>> lower, upper, height;
};

double at_way(const std::vector<std::pair<double, double>> &pieces, const double s)
{
    for (const auto &[end, value] : pieces)
        if (s <= end + 1e-9)
            return value;
    return pieces.back().second;
}

double height_at(const std::vector<std::pair<double, double>> &points, const double s)
{
    for (std::size_t i = 1; i < points.size(); ++i)
        if (s <= points[i].first) {
            const auto &[a, low]{points[i - 1]};
            const auto &[b, high]{points[i]};
            return b > a ? low + (high - low) * (s - a) / (b - a) : high;
        }
    return points.back().second;
}

ProductClimb product_climb(const double d)
{
    using Slic3r::Vec2d;
    const float width{0.42f}, layer{0.15f};
    const Slic3r::ExtrusionFlow flow{double(width) * double(layer), width, layer};
    const auto square = [&](const double inset, const Slic3r::ExtrusionRole role) {
        const double low{inset}, high{100. - inset};
        std::vector<Vec2d> points{{low, low}, {high, low}, {high, high}, {low, high}, {low, low}};
        return Rt::make_loop_line(points,
            std::vector<Slic3r::ExtrusionAttributes>(points.size() - 1, Slic3r::ExtrusionAttributes{role, flow}));
    };
    const std::vector<Rt::LoopLine> loops{square(0.84, Slic3r::ExtrusionRole::Perimeter),
        square(0.42, Slic3r::ExtrusionRole::Perimeter), square(0., Slic3r::ExtrusionRole::ExternalPerimeter)};
    std::vector<double> lengths;
    for (const Rt::LoopLine &loop : loops)
        lengths.push_back(loop.arc.back());
    Rt::Request request{lengths, 0.5 * lengths.back(), Rt::Shape{2., 1.68, 3., 0., 12.}};
    request.climb = Rt::Climbing{d, request.shape.steepness, Routes::JointReserve};
    // The wall coordinate 0 is at `seam` mm of the outer line, on the first side, so that no link is at a corner; the
    // climb is on the second side.
    constexpr double seam{50.};
    request.lands = 70.;
    const Rt::PlanResult planned{Rt::half_height(request)};
    REQUIRE(planned.plan.has_value());
    REQUIRE(planned.plan->lands);
    INFO("climb " << d);
    const std::optional<Rt::Built> built{Rt::build(loops, *planned.plan, request.shape, seam, nullptr, lengths)};
    REQUIRE(built.has_value());
    const auto &samples{built->samples};
    const double half{0.5 * flow.mm3_per_mm};

    ProductClimb result;
    const Vec2d start{samples.front().point};
    REQUIRE(samples.front().climb);
    result.height.push_back({0., samples.front().z});
    double way{0.};
    std::size_t end{1};
    for (; end < samples.size() && samples[end].climb; ++end) {
        way += (samples[end].point - samples[end - 1].point).norm();
        result.lower.push_back({way, samples[end].section / half});
        result.height.push_back({way, samples[end].z});
    }
    REQUIRE(way == Approx(d).margin(0.02));
    const Vec2d along{(samples[end - 1].point - start).normalized()};
    // The upper pass over the same stretch, on the same line.
    for (std::size_t i = end; i < samples.size(); ++i) {
        const Vec2d to{samples[i].point - start};
        const double s{to.dot(along)};
        if (samples[i].z == 1. && samples[i].loop == 0 && std::abs(to.x() * along.y() - to.y() * along.x()) < 0.01 &&
            s > 0. && s < d + 0.3)
            result.upper.push_back({s, samples[i].section / half});
    }
    REQUIRE_FALSE(result.upper.empty());
    std::sort(result.upper.begin(), result.upper.end());
    return result;
}

} // namespace

TEST_CASE("Arachne 3D joins: the climb of the routes is the one the model judges", "[Arachne3D][Joins][Climb]")
{
    std::vector<InfillCase> cases;
    for (const double d : {1.5, 2.5, 5., 10., 30.}) {
        InfillCase made{infill_case("F4 (i)", Infill::ClimbWhole, Three, {2}, Today, d)};
        cases.push_back(made);
    }
    std::vector<Verdict> verdicts(cases.size());
    for (std::size_t c = 0; c < cases.size(); ++c) {
        const InfillCase &made{cases[c]};
        const double d{made.join.link}, h{made.join.layer}, line{made.join.wall.widths[2] * h / 2.};
        const ProductClimb product{product_climb(d)};
        Built built{build_infill(made.join, made.kind, made.angle, made.hole)};
        // The wall's pass of the climb, behind the 20 pieces of its slide, and the last pass, the upper lap of the
        // line.
        std::size_t climbing{40};
        for (Pass &pass : built.passes) {
            const bool climb_pass{&pass == &built.passes[1]}, upper_pass{&pass == &built.passes.back()};
            if (!climb_pass && !upper_pass)
                continue;
            for (std::size_t i = climb_pass ? climbing : 0; i + 1 < pass.nodes.size(); i += 2) {
                Node &a{pass.nodes[i]}, &b{pass.nodes[i + 1]};
                const double s{(a.x + b.x) / 2.};
                if (s <= 0. || s >= d)
                    continue;
                a.section = b.section = at_way(climb_pass ? product.lower : product.upper, s) * line;
                if (climb_pass) {
                    // Layer heights of the product count from the top of the layer below.
                    a.z = h + h * height_at(product.height, a.x);
                    b.z = h + h * height_at(product.height, b.x);
                }
            }
        }
        verdicts[c] = judge(made.join, built);
    }
    // As the model's own cases: at the bar at 1.5 mm, met from 2.5 mm on.
    for (std::size_t c = 0; c < cases.size(); ++c) {
        INFO(cases[c].key() << ": " << verdicts[c].plan.value);
        CHECK(verdicts[c].result == (cases[c].join.link < 2. ? Result::AtBar : Result::Meets));
    }
}

// ---- The inside climb (plan 2026-12-30-inside-climb-plan.md, STEP-01): a thin wall in the order 'crossing' as
// today, and with its layer change made in one move inside the wall.

namespace {

const ThinThree InsideW1{"W1", 0.48, 0.61, 0.48, 0.2};       // the owner's test file
const ThinThree InsideW2{"W2", 0.45, 0.65, 0.45, 0.15};
const ThinThree InsideW3{"W3", 0.45, 0.67, 0.45, 0.2};
const ThinThree InsideW4{"W4", 0.48, 0.61, 0.48, 0.2, 45.}; // W1 round, with the facets of the pot

Join inside_join(const ThinThree &wall)
{
    Join join{wall.name, Kind::Steps, wall.wall(), {2, 1, 0}};
    join.form = Today, join.link = wall.link, join.layer = wall.layer, join.radius = wall.radius;
    return join;
}

// What the windows of a path read, the worst of all.
struct InsideRead
{
    // Of each line, layer and half: the lowest fill and the middle of the 1 mm of s in which it is.
    std::array<std::array<std::array<double, 2>, 2>, 3> low{};
    double lowest{1e9}, at{0.};
    std::string where;
    double dent{0.}, bump{0.}, sink{0.}, overflow{0.}, face_overflow{0.}, layer_off{0.}, line_off{0.}, excess{0.};
    double strict{1e9}, e{0.}, speed{1e9};
    std::array<double, 3> extra{}; // mm of each line beyond need in one layer
    // Where a face reaches furthest out: mm of s, and which face.
    double bump_read{0.}, bump_at{0.};
    std::string bump_where;
    std::set<std::string> broken;
    bool judged{true};

    InsideRead()
    {
        for (auto &line : low)
            for (auto &layer : line)
                layer.fill(1e9);
    }

    std::string table() const
    {
        std::string result;
        static const char *lines[]{"E", "M", "H"};
        for (std::size_t line = 0; line < 3; ++line)
            for (std::size_t layer = 0; layer < 2; ++layer)
                for (std::size_t half = 0; half < 2; ++half) {
                    char text[64];
                    std::snprintf(text, sizeof(text), "%s %s %s %.4f, ", lines[line], layer == 0 ? "n" : "n+1",
                        half == 0 ? "low" : "up", low[line][layer][half]);
                    result += text;
                }
        return result;
    }

    std::string row() const
    {
        char text[512];
        std::snprintf(text, sizeof(text),
            "lowest %.4f (%s, at s %.2f), strict %.4f, e %.4f, dent %.3f, bump %.3f, sink %.3f, overflow %.4f, on faces "
            "%.6f, layer %.4f, line %.4f, excess %.4f, %.0f mm/s, extra mm of E %.2f, M %.2f, H %.2f",
            lowest, where.c_str(), at, strict, e, dent, bump, sink, overflow, face_overflow, layer_off, line_off,
            excess, speed, extra[0], extra[1], extra[2]);
        std::string result{text};
        std::snprintf(text, sizeof(text), "; bump most on %s at s %.2f", bump_where.c_str(), bump_at);
        result += text;
        for (const std::string &limit : broken)
            result += "; " + limit;
        if (!judged)
            result += "; not judged";
        return result;
    }
};

// Reads `path` from `from` to `to` mm of s in windows of at most 10 mm, each judged, and takes the worst. `more`: what
// else is to be read of a window in kind plan.
InsideRead inside_read(const ThinThree &wall, const std::vector<InsideMove> &path, const double lap_s,
    const double from, const double to, const std::function<void(InsideWindow &)> &change = {},
    const std::function<void(const InsideWindow &, const Model &)> &more = {}, const double aside = 0.)
{
    constexpr double Longest{10.}, Overlap{0.3};
    const int count{std::max(1, int(std::ceil((to - from) / Longest - 1e-9)))};
    const double part{(to - from) / count};
    const Join join{inside_join(wall)};
    const std::vector<double> extra{line_extra_of(path)};
    std::vector<InsideRead> found(std::size_t(count), InsideRead{});
    std::mutex guard;
    // A round wall's windows one after the other: they take the more memory.
    tbb::task_arena arena{wall.radius > 0. ? 1 : 2};
    arena.execute([&] {
        tbb::parallel_for(0, count, [&](const int i) {
            InsideWindow window{inside_window(wall, path, lap_s, from + i * part,
                std::min(to, from + (i + 1) * part + Overlap), aside)};
            if (change)
                change(window);
            Built &built{window.built};
            built.line_extra = extra;
            InsideRead &result{found[std::size_t(i)]};
            const auto seen = [&](const Model &model) {
                const double length{built.stretch};
                for (const Built::Read &read : built.reads) {
                    const Lane lane{join.wall.n(read.line) + read.aside, join.wall.widths[read.line]};
                    for (const std::size_t half : {0u, 1u}) {
                        const double z{wall.layer * read.layer + half * wall.layer / 2.};
                        const double top{z + wall.layer / 2.};
                        const double value{model.fill(lane, z, top, -built.origin, length - built.origin)};
                        result.low[read.line][std::size_t(read.layer)][half] = value;
                        if (value >= result.lowest)
                            continue;
                        result.lowest = value;
                        result.where = std::string{read.line == 0 ? "E" : read.line == 1 ? "M" : "H"} + " layer " +
                            (read.layer == 0 ? "n" : "n+1") + (half == 0 ? " low" : " up");
                        // Where: the first of the pieces of 1 mm which holds it.
                        for (double at = 0.; at < length - 0.3; at += 1.) {
                            const double past{std::min(length, at + 1.3)};
                            if (model.fill(lane, z, top, at - built.origin, past - built.origin) < value + 1e-9) {
                                result.at = window.from + (at + past) / 2.;
                                break;
                            }
                        }
                    }
                }
                for (const Built::Face &face : built.faces) {
                    const double expected{
                        join.wall.n(face.line) + face.aside + face.side * join.wall.widths[face.line] / 2.};
                    for (const double z : {wall.layer * face.layer + wall.layer / 4.,
                             wall.layer * face.layer + 3. * wall.layer / 4.}) {
                        const std::vector<double> edge{
                            model.edge(z, face.side, face.from - built.origin, face.to - built.origin)};
                        for (std::size_t i = 0; i < edge.size(); ++i) {
                            const double out{face.side * (edge[i] - expected)};
                            if (out > result.bump_read) {
                                result.bump_read = out;
                                result.bump_at = window.from + 0.01 * double(i);
                                result.bump_where = std::string{face.line == 0 ? "E" : "H"} + " layer " +
                                    (face.layer == 0 ? "n" : "n+1");
                            }
                        }
                    }
                }
                if (more) {
                    const std::lock_guard<std::mutex> lock{guard};
                    more(window, model);
                }
            };
            const Verdict verdict{judge(join, built, seen)};
            result.dent = verdict.dent, result.bump = verdict.bump, result.sink = verdict.sink;
            result.overflow = verdict.overflow, result.face_overflow = verdict.face_overflow;
            result.layer_off = verdict.layer_off, result.line_off = verdict.line_off, result.excess = verdict.excess;
            result.strict = verdict.strict, result.e = verdict.e, result.speed = verdict.speed;
            result.broken.insert(verdict.broken.begin(), verdict.broken.end());
            result.judged = verdict.result != Result::NotJudged;
        });
    });
    InsideRead result;
    for (std::size_t line = 0; line < 3; ++line)
        result.extra[line] = extra[line] / (wall.spacing(line) * wall.layer);
    for (const InsideRead &part_read : found) {
        for (std::size_t line = 0; line < 3; ++line)
            for (std::size_t layer = 0; layer < 2; ++layer)
                for (std::size_t half = 0; half < 2; ++half)
                    result.low[line][layer][half] =
                        std::min(result.low[line][layer][half], part_read.low[line][layer][half]);
        if (part_read.lowest < result.lowest)
            result.lowest = part_read.lowest, result.where = part_read.where, result.at = part_read.at;
        result.dent = std::max(result.dent, part_read.dent), result.bump = std::max(result.bump, part_read.bump);
        result.sink = std::max(result.sink, part_read.sink);
        result.overflow = std::max(result.overflow, part_read.overflow);
        result.face_overflow = std::max(result.face_overflow, part_read.face_overflow);
        result.layer_off = std::max(result.layer_off, part_read.layer_off);
        result.line_off = std::max(result.line_off, part_read.line_off);
        result.excess = std::max(result.excess, part_read.excess);
        result.strict = std::min(result.strict, part_read.strict), result.e = std::max(result.e, part_read.e);
        result.speed = std::min(result.speed, part_read.speed);
        if (part_read.bump_read > result.bump_read)
            result.bump_read = part_read.bump_read, result.bump_at = part_read.bump_at,
            result.bump_where = part_read.bump_where;
        result.broken.insert(part_read.broken.begin(), part_read.broken.end());
        result.judged = result.judged && part_read.judged;
    }
    return result;
}

// Today: layer n ends at P, a travel, and layer n+1 starts `gap` mm of s ahead, its seam one link further on.
struct TodayPrint
{
    InsideLayer below, above;
    std::vector<InsideMove> moves;
    double b, p, s, t; // B and P of layer n, S and T of layer n+1, in s
};

TodayPrint today_print(const ThinThree &wall, const double gap)
{
    TodayPrint result;
    result.below = end_on_first_lap(product_layer(wall, 0., 0));
    result.b = split_at(result.below.moves, result.below.b_t).second.front().s0;
    result.p = result.below.moves.back().s1;
    result.s = result.p + gap / result.below.mm_of_m(wall);
    result.t = result.s + result.below.onto * result.below.lap_s / result.below.lap_t;
    result.above = product_layer(wall, result.t, 1);
    result.moves = result.below.moves;
    result.moves.insert(result.moves.end(), result.above.moves.begin(), result.above.moves.end());
    return result;
}

} // namespace

namespace {

// The extruder `by` mm of path late: each pass gets at a place the plastic meant for the place `by` mm before it.
void late_extruder(Built &built, const double by)
{
    for (Pass &pass : built.passes) {
        struct Piece
        {
            Node a, b;
            double from, length;
        };
        std::vector<Piece> pieces;
        std::vector<double> at{0.}, sum{0.}; // mm along the pass, mm3 up to there
        for (std::size_t i = 1; i < pass.nodes.size(); ++i) {
            const Node &a{pass.nodes[i - 1]}, &b{pass.nodes[i]};
            const double length{std::hypot(b.x - a.x, b.y - a.y)};
            if (length <= 1e-9)
                continue;
            pieces.push_back({a, b, at.back(), length});
            at.push_back(at.back() + length);
            sum.push_back(sum.back() + length * (a.section + b.section) / 2.);
        }
        const auto brought = [&at, &sum](const double s) {
            if (s <= 0.)
                return 0.;
            const auto next{std::upper_bound(at.begin(), at.end(), s)};
            if (next == at.end())
                return sum.back();
            const std::size_t i{std::size_t(next - at.begin())};
            return sum[i - 1] + (sum[i] - sum[i - 1]) * (s - at[i - 1]) / (at[i] - at[i - 1]);
        };
        Pass shifted{{}, pass.layer};
        for (const Piece &piece : pieces) {
            const int count{std::max(1, int(std::ceil(piece.length / 0.02 - 1e-9)))};
            for (int k = 0; k < count; ++k) {
                const double u{double(k) / count}, v{double(k + 1) / count};
                const double run{piece.length / count};
                const double section{
                    (brought(piece.from + v * piece.length - by) - brought(piece.from + u * piece.length - by)) / run};
                const auto node = [&](const double f) {
                    return Node{piece.a.x + f * (piece.b.x - piece.a.x), piece.a.y + f * (piece.b.y - piece.a.y),
                        piece.a.z + f * (piece.b.z - piece.a.z), section};
                };
                shifted.nodes.push_back(node(u));
                shifted.nodes.push_back(node(v));
            }
        }
        pass = std::move(shifted);
    }
}

// What a layer change in one move reads.
struct InsideCase
{
    InsidePrint print;
    InsideRead read;
    // Layer n's M high from B to P, apart; and the plastic pass 1 puts above layer n's H there, as a share of what H of
    // layer n+1 needs on that stretch.
    double end_of_m{1e9}, above_h{0.};
    std::array<double, 2> thickness{1e9, 1e9}; // of passes 1 and 2 on their steady stretch; 1e9: there is none

    bool thick_enough() const
    {
        for (const double value : thickness)
            if (value < 1e8 && value + EPSILON < InsideThinnest)
                return false;
        return true;
    }
    bool shares_add_up() const { return print.share_low >= 0.995 && print.share_high <= 1.005; }
    bool passes() const
    {
        return read.lowest >= Bar && read.broken.empty() && read.judged && thick_enough() && shares_add_up();
    }
    std::string row() const
    {
        char text[512];
        std::snprintf(text, sizeof(text),
            "end of M high %.4f, above H %.4f, thickness %.4f/%.4f, shares %.4f..%.4f, thin %.2f mm, climb %.0f mm/s, ",
            end_of_m, above_h, thickness[0], thickness[1], print.share_low, print.share_high, print.thin,
            JerkZ / print.rise);
        return std::string{passes() ? "PASS " : "FAIL "} + read.row() + " | " + text;
    }
};

// `middle`: only 10 mm of the steady stretch are read, from 10 mm behind P on. `late`: mm of path.
InsideCase read_inside(const ThinThree &wall, const InsideClimb &climb, const bool middle = false,
    const double late = 0.)
{
    InsideCase result;
    result.print = build_inside(wall, climb);
    const InsidePrint &print{result.print};
    const Wall lines{wall.wall()};
    const double from{middle ? print.p + 10. : print.b - 5.}, to{middle ? print.p + 20. : print.t + 5.};
    const bool films{climb.form == ClimbForm::Films};
    const auto change = [late](InsideWindow &window) {
        if (late > 0.)
            late_extruder(window.built, late);
    };
    // The thickness of passes 1 and 2 where they are steady, over the 0.05 mm in the middle of their strips: what the
    // model laid there above layer n.
    const auto more = [&](const InsideWindow &window, const Model &model) {
        const double low{std::max(window.from, print.p2 + 0.3)}, high{std::min(window.to, print.s - 0.3)};
        if (high - low < 0.5)
            return;
        const Built &built{window.built};
        for (const int tag : {1, 2}) {
            const double n{lines.n(1) + climb.aside + (films ? 0. : (tag == 1 ? 1. : -1.) * lines.widths[1] / 4.)};
            const double s_from{low - window.from - built.origin}, s_to{high - window.from - built.origin};
            const double mm{wall.radius > 0. ? (wall.radius - n) / wall.radius : 1.};
            const double volume{model.within(
                [&](const double s, const double at) {
                    const bool here{s >= s_from && s < s_to && std::abs(at - n) <= 0.025};
                    return here ? std::pair{wall.layer, 3. * wall.layer} : std::pair{0., 0.};
                },
                [&window, tag](const int pass) { return (window.tags[std::size_t(pass - 1)] & (1u << tag)) != 0; })};
            double &thickness{result.thickness[std::size_t(tag - 1)]};
            thickness = std::min(thickness, volume / ((high - low) * mm * 0.05));
        }
    };
    result.read = inside_read(wall, print.moves, print.lap_s, from, to, change, more,
        climb.low_only ? 0. : climb.aside);
    if (middle)
        return result;

    // Layer n's end apart.
    InsideWindow window{inside_window(wall, print.moves, print.lap_s, print.b - 1., print.p + 1.)};
    change(window);
    const Built &built{window.built};
    const Model model{model_of(built, Readings[0], Printer{}.column)};
    const double s_from{print.b - window.from - built.origin}, s_to{print.p - window.from - built.origin};
    result.end_of_m = model.fill({lines.n(1), lines.widths[1]}, wall.layer / 2., wall.layer, s_from, s_to);
    const double n_h{lines.n(2)}, width{lines.widths[2]};
    const double above{model.within(
        [&](const double s, const double at) {
            return s >= s_from && s < s_to && std::abs(at - n_h) <= width / 2. ?
                std::pair{wall.layer, 3. * wall.layer} :
                std::pair{0., 0.};
        },
        [&window](const int pass) { return (window.tags[std::size_t(pass - 1)] & (1u << 1)) != 0; })};
    const double mm{wall.radius > 0. ? (wall.radius - n_h) / wall.radius : 1.};
    result.above_h = above / (wall.layer * width * (print.p - print.b) * mm);
    return result;
}

} // namespace

namespace {

std::string broken_of(const std::set<std::string> &broken)
{
    std::string result;
    for (const std::string &limit : broken)
        result += (result.empty() ? "" : " ") + limit;
    return result;
}

// Today's print, both layers' joints: from B - 5 of layer n to the end of layer n+1's.
InsideRead read_today(const ThinThree &wall, const std::function<void(InsideWindow &)> &change = {},
    const double gap = 8.7)
{
    const TodayPrint today{today_print(wall, gap)};
    return inside_read(wall, today.moves, today.below.lap_s, today.b - 5., today.t + today.p + 5., change);
}

// Today's print with layer n+1 `aside` mm beside its place, towards the hole; `low_only`: M's low half alone.
InsideRead read_today_beside(const ThinThree &wall, const double aside, const bool low_only)
{
    const TodayPrint today{today_print(wall, 8.7)};
    const double n_m{wall.wall().n(1)}, lap{today.above.lap_t};
    std::vector<InsideMove> moves{today.below.moves};
    for (InsideMove move : today.above.moves) {
        const bool low{move.line == 1 && std::max(move.z0, move.z1) <= 1.5 * wall.layer + 1e-6};
        const bool link{move.t0 >= lap - today.above.onto - 1e-6 && move.t1 <= lap + 1e-6};
        // On the link onto E the low half goes back to its place as it leaves M.
        const auto shift = [&](const double n) {
            if (!low_only)
                return n + aside;
            if (link)
                return n + aside * std::clamp(n / n_m, 0., 1.);
            return low ? n + aside : n;
        };
        move.n0 = shift(move.n0), move.n1 = shift(move.n1);
        moves.push_back(move);
    }
    return inside_read(wall, moves, today.below.lap_s, today.b - 5., today.t + today.p + 5., {}, {},
        low_only ? 0. : aside);
}

void report(const std::string &name, const std::string &row, const InsideRead &read)
{
    if (std::getenv("A3D_PRINT") != nullptr)
        WARN(name << "\n" << read.table() << "\n" << row);
}

// The cut across the wall at the place s, as read over 0.3 mm: how much of each cell is filled, into `file` (SVG).
void draw_cut(const ThinThree &wall, const std::vector<InsideMove> &path, const double lap_s, const double s,
    const std::string &file)
{
    const InsideWindow window{inside_window(wall, path, lap_s, s - 1.5, s + 1.5)};
    const Model model{model_of(window.built, Readings[0], Printer{}.column)};
    const Wall lines{wall.wall()};
    const double h{wall.layer}, at{1.5 - window.built.origin};
    const double n_from{-lines.widths[0] / 2.}, n_to{lines.n(2) + lines.widths[2] / 2.};
    constexpr double PerN{500.}, PerZ{1000.}, Cell{0.01};
    const double dz{h / 10.}, z_from{0.5 * h}, z_to{2. * h};
    const int columns{int(std::ceil((n_to - n_from) / Cell))}, rows{int(std::lround((z_to - z_from) / dz))};
    const double dn{(n_to - n_from) / columns};
    const auto x = [&](const double n) { return (n - n_from) * PerN + 10.; };
    const auto y = [&](const double z) { return (z_to - z) * PerZ + 40.; };
    std::FILE *out{std::fopen(file.c_str(), "w")};
    REQUIRE(out != nullptr);
    std::fprintf(out, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%.0f\" height=\"%.0f\">\n", x(n_to) + 10.,
        y(z_from) + 30.);
    std::fprintf(out, "<rect width=\"100%%\" height=\"100%%\" fill=\"white\"/>\n");
    std::fprintf(out, "<text x=\"10\" y=\"16\" font-size=\"13\">%s at s %.2f: E left, H right, z up. Blue: full; red: "
                      "0.9 full or less</text>\n",
        wall.name.c_str(), s);
    for (int row = 0; row < rows; ++row)
        for (int column = 0; column < columns; ++column) {
            const double n{n_from + column * dn}, z{z_from + row * dz};
            const double share{model.volume(n, n + dn, z, z + dz, at - 0.15, at + 0.15) / (dn * dz * 0.3)};
            const double red{std::clamp((1. - share) / 0.1, 0., 1.)};
            std::fprintf(out, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"rgb(%d,0,%d)\"/>\n",
                x(n), y(z + dz), dn * PerN + 0.3, dz * PerZ + 0.3, int(255. * red), int(255. * (1. - red)));
        }
    static const char *names[]{"E", "M", "H"};
    for (std::size_t line = 0; line < 3; ++line) {
        std::fprintf(out,
            "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"none\" stroke=\"white\"/>\n",
            x(lines.n(line) - lines.widths[line] / 2.), y(z_to), lines.widths[line] * PerN, (z_to - z_from) * PerZ);
        std::fprintf(out, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"13\">%s</text>\n", x(lines.n(line)), y(z_from) + 18.,
            names[line]);
    }
    for (const double z : {h, 1.5 * h})
        std::fprintf(out,
            "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#ccc\" stroke-dasharray=\"4\"/>\n",
            x(n_from), y(z), x(n_to), y(z));
    std::fprintf(out, "</svg>\n");
    std::fclose(out);
}

} // namespace

// Today's print of the owner's walls, the order 'crossing' with its own end and start. The fill is at the bar on every
// wall. Two of judge()'s limits are broken by today's print itself: the hole's line has 0.67 to 0.78 mm of extra plastic
// in a layer against 0.5 ('line'), and on W1 and W4 the hole's face of layer n stands 0.031 and 0.032 mm out at B
// against 0.03 ('bump').
TEST_CASE("Arachne 3D joins: a thin wall's crossing order as today", "[Arachne3D][Joins][Inside]")
{
    struct Recorded
    {
        ThinThree wall;
        double lowest;
        std::string broken;
    };
    for (const Recorded &recorded : std::vector<Recorded>{
             {InsideW1, 0.9979, "bump line"},
             {InsideW2, 0.9960, "line"},
             {InsideW3, 0.9956, "line"},
             {InsideW4, 0.9953, "bump line"},
         }) {
        const InsideRead read{read_today(recorded.wall)};
        report(recorded.wall.name + " today", read.row(), read);
        INFO(recorded.wall.name << " today\n" << read.table() << "\n" << read.row());
        CHECK(read.judged);
        CHECK(read.lowest == Approx(recorded.lowest).margin(0.0015));
        CHECK(read.lowest >= Bar);
        CHECK(broken_of(read.broken) == recorded.broken);
    }
}

// Plan rev 2, out since rev 3 ('strips' and gaps above 0), kept as read; run with A3D_WIDE set.
// The layer change in one move, form A: pass 1 goes from M's middle straight onto its strip. It does not pass by the
// plan's line: on W2 at a gap of 0 the fill is 0.988 (the model's own error there 0.0036), and the limits today's print
// breaks stay broken, by as much.
TEST_CASE("Arachne 3D joins: the layer change inside a thin wall", "[.][Arachne3D][Inside][Wide]")
{
    if (std::getenv("A3D_WIDE") == nullptr)
        return;
    struct Recorded
    {
        ThinThree wall;
        double gap, lowest; // gap 30: the steady middle alone is read
        std::string broken;
    };
    for (const Recorded &recorded : std::vector<Recorded>{
             {InsideW1, 0., 0.9941, "bump line"}, {InsideW1, 8.7, 0.9972, "bump line"}, {InsideW1, 30., 0.9984, "line"},
             {InsideW2, 0., 0.9880, "line"}, {InsideW2, 8.7, 0.9946, "line"}, {InsideW2, 30., 0.9978, "line"},
             {InsideW3, 0., 0.9902, "line"}, {InsideW3, 8.7, 0.9947, "line"}, {InsideW3, 30., 0.9980, "line"},
             {InsideW4, 0., 0.9913, "bump line"}, {InsideW4, 8.7, 0.9915, "bump line"}, {InsideW4, 30., 0.9953, "line"},
         }) {
        const bool middle{recorded.gap > 20.};
        const InsideCase made{read_inside(recorded.wall, {ClimbForm::A, recorded.gap}, middle)};
        const std::string name{recorded.wall.name + " A, gap " + std::to_string(recorded.gap)};
        report(name, made.row(), made.read);
        INFO(name << "\n" << made.read.table() << "\n" << made.row());
        CHECK(made.read.judged);
        CHECK(made.read.lowest == Approx(recorded.lowest).margin(0.0015));
        CHECK(broken_of(made.read.broken) == recorded.broken);
        CHECK(made.thick_enough());
        CHECK(made.shares_add_up());
        // Below 0.07 mm over layer n: 3.55 mm of the climb at a layer of 0.2, 4.45 mm at 0.15.
        CHECK(made.print.thin == Approx(recorded.wall.layer < 0.18 ? 4.45 : 3.55).margin(0.1));
        CHECK(JerkZ / made.print.rise == Approx(recorded.wall.layer < 0.18 ? 55. : 41.).margin(1.));
        if (!middle)
            CHECK(made.end_of_m >= Bar);
    }
}

// Plan rev 2 as well: what the model and the two checks refuse: form B, the two films of plan rev 0, and 5 % too little
// plastic.
TEST_CASE("Arachne 3D joins: what is refused of the climb inside a thin wall", "[.][Arachne3D][Inside][Wide]")
{
    if (std::getenv("A3D_WIDE") == nullptr)
        return;
    {
        const InsideCase made{read_inside(InsideW1, {ClimbForm::B, 8.7})};
        report("W1 B, gap 8.7", made.row(), made.read);
        INFO(made.read.table() << "\n" << made.row());
        CHECK(made.read.lowest == Approx(0.8805).margin(0.0015));
        CHECK(made.read.lowest < Bar);
    }
    {
        const InsideCase made{read_inside(InsideW1, {ClimbForm::Films, 8.7})};
        report("W1 films, gap 8.7", made.row(), made.read);
        INFO(made.read.table() << "\n" << made.row());
        // Each a quarter of the layer: 0.05 mm, under the least of 0.07.
        CHECK(made.thickness[0] == Approx(0.05).margin(0.002));
        CHECK(made.thickness[1] == Approx(0.05).margin(0.002));
        CHECK_FALSE(made.thick_enough());
        CHECK(made.read.lowest < Bar);
    }
    {
        const InsideCase made{read_inside(InsideW1, {ClimbForm::A, 8.7, 0.95})};
        report("W1 A, gap 8.7, 5 % less", made.row(), made.read);
        INFO(made.read.table() << "\n" << made.row());
        CHECK(made.read.lowest < Bar);
    }
}

// The range on W1 with form A, one value at a time, at gaps of 0 and 8.7, and the late extruder; run with A3D_WIDE set.
// Form A is at the bar at both gaps with E and H .42 and .50, M .55, layers of .14 and .30. Below it: M .70 at a gap
// of 0, K 10 and k 6 at 8.7 (today's print is at the bar there), and a sideways move of 0.1 mm, where today's print
// reads as low or lower: the model lets a bead which overhangs fall. K 3 and k 20, once recorded here as without a path,
// have one (product_layer()); form A was not read at them.
TEST_CASE("Arachne 3D joins: the climb inside a thin wall over its range", "[.][Arachne3D][Inside][Wide]")
{
    if (std::getenv("A3D_WIDE") == nullptr)
        return;
    struct Range
    {
        std::string name;
        std::array<double, 2> lowest; // at gaps 0 and 8.7; NoPath: the slicer builds no path
        std::array<std::string, 2> broken;
        std::function<void(ThinThree &, InsideClimb &)> set;
    };
    constexpr double NoPath{-1.};
    const std::vector<Range> range{
        {"E and H .42", {0.9908, 0.9964}, {"line", "line"},
            [](ThinThree &w, InsideClimb &) { w.outer = w.hole = 0.42; }},
        {"E and H .50", {0.9941, 0.9971}, {"bump line", "bump line"},
            [](ThinThree &w, InsideClimb &) { w.outer = w.hole = 0.50; }},
        {"M .55", {0.9946, 0.9977}, {"bump line", "bump line"}, [](ThinThree &w, InsideClimb &) { w.middle = 0.55; }},
        {"M .70", {0.9876, 0.9949}, {"bump line", "bump line"}, [](ThinThree &w, InsideClimb &) { w.middle = 0.70; }},
        {"h .14", {0.9915, 0.9958}, {"bump line", "bump line"}, [](ThinThree &w, InsideClimb &) { w.layer = 0.14; }},
        {"h .30", {0.9923, 0.9967}, {"line", "line"}, [](ThinThree &w, InsideClimb &) { w.layer = 0.30; }},
        {"K 10", {0.9979, 0.9820}, {"line", "line"}, [](ThinThree &w, InsideClimb &) { w.link = 10.; }},
        {"k 6", {0.9969, 0.9805}, {"bump line", "bump line"}, [](ThinThree &w, InsideClimb &) { w.steepness = 6.; }},
        {"wall beside +0.1", {0.8465, 0.8476}, {"bump dent layer line", "bump dent layer line"},
            [](ThinThree &, InsideClimb &c) { c.aside = 0.1; }},
        {"wall beside -0.1", {0.8465, 0.8465}, {"bump dent layer line", "bump dent layer line"},
            [](ThinThree &, InsideClimb &c) { c.aside = -0.1; }},
        {"M low beside +0.1", {0.9152, 0.9153}, {"bump layer line", "bump layer line"},
            [](ThinThree &, InsideClimb &c) { c.aside = 0.1, c.low_only = true; }},
        {"M low beside -0.1", {0.9021, 0.9041}, {"bump layer line", "bump layer line"},
            [](ThinThree &, InsideClimb &c) { c.aside = -0.1, c.low_only = true; }},
    };
    const char *only{std::getenv("A3D_ONLY")};
    for (const Range &one : range) {
        if (only != nullptr && std::string{only}.find("|" + one.name + "|") == std::string::npos)
            continue;
        for (const std::size_t i : {0u, 1u}) {
            ThinThree wall{InsideW1};
            InsideClimb climb{ClimbForm::A, i == 0 ? 0. : 8.7};
            one.set(wall, climb);
            const std::string name{one.name + ", gap " + std::to_string(climb.gap)};
            INFO(name);
            std::optional<InsideCase> made;
            try {
                made = read_inside(wall, climb);
            } catch (const std::logic_error &error) {
                if (std::getenv("A3D_PRINT") != nullptr)
                    WARN(name << "\n" << error.what());
                CHECK(one.lowest[i] == NoPath);
                continue;
            }
            report(name, made->row(), made->read);
            INFO(made->read.table() << "\n" << made->row());
            CHECK(made->read.judged);
            CHECK(made->read.lowest == Approx(one.lowest[i]).margin(0.0015));
            CHECK(broken_of(made->read.broken) == one.broken[i]);
        }
    }
    // Today's print with the same values where the climb reads below the bar, at a gap of 8.7.
    struct Beside
    {
        std::string name;
        double lowest;
        std::function<void(ThinThree &)> set;
        double aside;
        bool low_only;
    };
    for (const Beside &one : std::vector<Beside>{
             {"M .70", 0.9949, [](ThinThree &w) { w.middle = 0.70; }, 0., false},
             {"K 10", 0.9979, [](ThinThree &w) { w.link = 10.; }, 0., false},
             {"k 6", 0.9979, [](ThinThree &w) { w.steepness = 6.; }, 0., false},
             {"wall beside +0.1", 0.8472, [](ThinThree &) {}, 0.1, false},
             {"wall beside -0.1", 0.8461, [](ThinThree &) {}, -0.1, false},
             {"M low beside +0.1", 0.8956, [](ThinThree &) {}, 0.1, true},
             {"M low beside -0.1", 0.8843, [](ThinThree &) {}, -0.1, true},
         }) {
        ThinThree wall{InsideW1};
        one.set(wall);
        const InsideRead read{read_today_beside(wall, one.aside, one.low_only)};
        report("today, " + one.name, read.row(), read);
        INFO("today, " << one.name << "\n" << read.table() << "\n" << read.row());
        CHECK(read.lowest == Approx(one.lowest).margin(0.0015));
    }
    // The extruder 0.25 mm of path late: reported beside today's, no pass or fail.
    const auto late = [](InsideWindow &window) { late_extruder(window.built, 0.25); };
    const InsideRead before{read_today(InsideW1, late, 30.)};
    report("today, late", before.row(), before);
    CHECK(before.lowest == Approx(0.9763).margin(0.0015));
    const InsideCase made{read_inside(InsideW1, {ClimbForm::A, 30.}, false, 0.25)};
    report("A, late", made.row(), made.read);
    CHECK(made.read.lowest == Approx(0.9754).margin(0.0015));
}

namespace {

// Plan rev 3: each layer starts where the one below ended. The fill per mm of wall, from B - 2 on.
constexpr int Millimetres{15};

struct PerMm
{
    InsideRead read;
    std::array<double, Millimetres> mm{}; // the lowest over any 0.3 mm of all lines and half layers; 1e9: not read

    std::string row() const
    {
        std::string result{"per mm from B - 2:"};
        for (const double value : mm) {
            char text[16];
            std::snprintf(text, sizeof(text), " %.3f", value);
            result += value < 1e8 ? text : " -";
        }
        return result + "\n" + read.row();
    }
};

// From B - 5 to T + 5.
PerMm read_per_mm(const ThinThree &wall, const std::vector<InsideMove> &moves, const double lap_s, const double b,
    const double t)
{
    PerMm result;
    result.mm.fill(1e9);
    const Wall lines{wall.wall()};
    const auto more = [&](const InsideWindow &window, const Model &model) {
        const Built &built{window.built};
        for (int i = 0; i < Millimetres; ++i) {
            const double from{std::max(b - 2. + i - 0.15, window.from)};
            const double to{std::min(b - 1. + i + 0.15, window.to)};
            if (to - from < 0.3)
                continue;
            for (const Built::Read &read : built.reads) {
                const Lane lane{lines.n(read.line) + read.aside, lines.widths[read.line]};
                for (const std::size_t half : {0u, 1u}) {
                    const double z{wall.layer * read.layer + half * wall.layer / 2.};
                    double &lowest{result.mm[std::size_t(i)]};
                    lowest = std::min(lowest, model.fill(lane, z, z + wall.layer / 2.,
                                                  from - window.from - built.origin, to - window.from - built.origin));
                }
            }
        }
    };
    result.read = inside_read(wall, moves, lap_s, b - 5., t + 5., {}, more);
    return result;
}

} // namespace

// Plan rev 3, gap 0: today's print with the start where the last layer ended (the start bead behind the end) against
// form O (the start bead on the end, on M's middle, the two passes one low half; on W1 also half a line towards E and
// back) and form G (the start behind the end, M's low half shared).
// THE FILLS RECORDED HERE BELOW .99 ARE THE READING'S, NOT THE PRINT'S: a window of inside_read() starts inside the
// joint. See "the reading of the layer change placed three ways": with one window over the joint, today's print and
// form O read .994 or more on W1 to W4. G has not been read so. They are kept here as what this windowing reads.
// With A3D_OUT set, the cut through the lowest place of O on M's middle is drawn there; with A3D_OVER set, form O is
// read alone.
TEST_CASE("Arachne 3D joins: the start moved onto the end inside a thin wall", "[Arachne3D][Joins][Inside]")
{
    struct Read
    {
        double lowest;      // fill over 0.3 mm; 0: not recorded
        const char *broken; // the limits of judge()
    };
    struct Recorded
    {
        ThinThree wall;
        Read today, over, shared; // forms O and G
    };
    double worst{1e9}, worst_at{0.};
    ThinThree worst_wall{InsideW1};
    InsidePrint worst_print;
    const bool over_alone{std::getenv("A3D_OVER") != nullptr};
    for (const Recorded &recorded : std::vector<Recorded>{
             {InsideW1, {0.9898, "bump line"}, {0.9941, "bump line"}, {0.9770, "bump line"}},
             {InsideW2, {0.9879, "line"}, {0.9840, "bump line"}, {0.9743, "line"}},
             {InsideW3, {0.9880, "line"}, {0.9867, "bump line"}, {0.9756, "line"}},
             {InsideW4, {0.9900, "bump line"}, {0.9893, "bump line"}, {0.9728, "bump line"}},
         }) {
        const ThinThree &wall{recorded.wall};
        const auto check = [&](const std::string &name, const PerMm &made, const Read &read) {
            report(wall.name + " " + name, made.row(), made.read);
            INFO(wall.name << " " << name << "\n" << made.read.table() << "\n" << made.row());
            CHECK(made.read.judged);
            if (read.lowest != 0.) {
                CHECK(broken_of(made.read.broken) == read.broken);
                CHECK(made.read.lowest == Approx(read.lowest).margin(0.0015));
            }
        };
        const auto text_of = [](const char *name, const InsidePrint &print) {
            char text[256];
            std::snprintf(text, sizeof(text), "%s: flow %.3f..%.3f, shares %.4f..%.4f, thin %.2f mm, climb %.1f mm/s",
                name, print.flow_low, print.flow_high, print.share_low, print.share_high, print.thin,
                JerkZ / print.rise);
            return std::string{text};
        };
        if (!over_alone) {
            const TodayPrint today{today_print(wall, 0.)};
            check("today, gap 0", read_per_mm(wall, today.moves, today.below.lap_s, today.b, today.t), recorded.today);
        }

        const InsidePrint over{build_over(wall, false)};
        const PerMm made{read_per_mm(wall, over.moves, over.lap_s, over.b, over.t)};
        check(text_of("O staying", over), made, recorded.over);
        if (made.read.lowest < worst)
            worst = made.read.lowest, worst_at = made.read.at, worst_wall = wall, worst_print = over;
        CHECK(over.share_low >= 0.995);
        CHECK(over.share_high <= 1.005);
        // The halves of layer n+1 are steady at half the layer, 0.075 mm at the least.
        CHECK(wall.layer / 2. + EPSILON >= InsideThinnest);
        CHECK(over.thin == Approx(wall.layer < 0.18 ? 4.2 : 3.5).margin(0.15));
        CHECK(JerkZ / over.rise == Approx(wall.layer < 0.18 ? 44. : 33.).margin(1.));

        if (over_alone)
            continue;
        // The other place across, on W1 alone: it leaves M's place a fifth short.
        if (wall.name == InsideW1.name) {
            const InsidePrint aside{build_over(wall, true)};
            const PerMm other{read_per_mm(wall, aside.moves, aside.lap_s, aside.b, aside.t)};
            report(wall.name + " " + text_of("O towards E", aside), other.row(), other.read);
            CHECK(other.read.lowest < 0.85);
        }

        const InsidePrint shared{build_inside(wall, {ClimbForm::G, 0.})};
        check(text_of("G", shared), read_per_mm(wall, shared.moves, shared.lap_s, shared.b, shared.t),
            recorded.shared);
        CHECK(shared.share_low >= 0.995);
        CHECK(shared.share_high <= 1.005);
    }
    if (over_alone)
        return;
    // 5 % less plastic in the passes of the climb, their extra plastic left out, fails.
    const InsidePrint less{build_over(InsideW1, false, 0.95)};
    const PerMm made{read_per_mm(InsideW1, less.moves, less.lap_s, less.b, less.t)};
    report("W1 O staying, 5 % less", made.row(), made.read);
    INFO(made.row());
    CHECK(made.read.lowest < 0.95);
    // Halves of exactly the least thickness pass the check of rev 2, as two_pass_height_allowed() compares.
    InsideCase exact;
    exact.thickness = {InsideThinnest, InsideThinnest - EPSILON / 2.};
    CHECK(exact.thick_enough());
    exact.thickness[1] = InsideThinnest - 2. * EPSILON;
    CHECK_FALSE(exact.thick_enough());
    if (const char *out{std::getenv("A3D_OUT")}; out != nullptr)
        draw_cut(worst_wall, worst_print.moves, worst_print.lap_s, worst_at, std::string{out} + "/inside-lowest.svg");
}

// Form O's bump on the E face of layer n, on W1 from B - 1 to B + 8, with one quantity moved at a time. Run with
// A3D_WIDE and A3D_PRINT set. Read so: .0325 as it is, and the same with 3 % less plastic in pass 1, with the start
// 0.5 mm earlier or later and with the link per mm of wall (the place of the bump moves with the start). Only the bead's
// place across moved it: 0.05 mm towards H gives .0300 (and the largest of all faces .0313).
TEST_CASE("Arachne 3D joins: what moves the bump of form O", "[.][Arachne3D][Inside][Wide]")
{
    if (std::getenv("A3D_WIDE") == nullptr)
        return;
    const ThinThree &wall{InsideW1};
    const Wall lines{wall.wall()};
    const std::vector<std::pair<const char *, OverProbe>> probes{
        {"as it is", {}},
        {"bead 0.05 mm towards H", {0.05}},
        {"3 % less plastic in pass 1", {0., 0.97}},
        {"start 0.5 mm later", {0., 1., 0.5}},
        {"start 0.5 mm earlier", {0., 1., -0.5}},
        {"link of pass 2 per mm of wall", {0., 1., 0., true}},
    };
    for (const auto &[name, probe] : probes) {
        const InsidePrint print{build_over(wall, false, 1., probe)};
        double face{0.}, face_at{0.}; // the E face of layer n: how far out, and mm after B
        const auto more = [&](const InsideWindow &window, const Model &model) {
            const Built &built{window.built};
            const double expected{lines.n(0) - lines.widths[0] / 2.};
            for (const double z : {wall.layer / 4., 3. * wall.layer / 4.}) {
                const std::vector<double> edge{
                    model.edge(z, -1, -built.origin, window.to - window.from - built.origin)};
                for (std::size_t i = 0; i < edge.size(); ++i)
                    if (const double out{expected - edge[i]}; out > face)
                        face = out, face_at = window.from + 0.01 * double(i) - print.b;
            }
        };
        const InsideRead read{inside_read(wall, print.moves, print.lap_s, print.b - 1., print.b + 8., {}, more)};
        char text[256];
        std::snprintf(text, sizeof(text), "probe W1, %s: E face of layer n %.4f at B%+.2f, lowest %.4f, any face %.4f",
            name, face, face_at, read.lowest, read.bump_read);
        WARN(text);
        CHECK(read.judged);
    }
}

// ---- Where the windows of the reading lie ----

namespace {

// A plain wall, no join: E and H whole layers, M in two halves, both layers, each line one bead over -30 to 80 mm of s.
std::vector<InsideMove> plain_wall(const ThinThree &wall)
{
    const Wall lines{wall.wall()};
    const double h{wall.layer};
    const double step{wall.radius > 0. ? 2. * PI * wall.radius / PotFacets : 110.};
    std::vector<InsideMove> moves;
    for (const int layer : {0, 1})
        for (const auto &[line, top, part] : std::vector<std::array<double, 3>>{
                 {0., 1., 1.}, {1., .5, .5}, {1., 1., .5}, {2., 1., 1.}}) {
            const std::size_t at{std::size_t(line)};
            const double n{lines.n(at)}, z{h * (layer + top)};
            for (int k = int(std::floor(-30. / step)); k * step < 80.; ++k) {
                const double a{wall.radius > 0. ? k * step : -30.}, c{a + step};
                InsideMove move{a, c, faceted(wall, a, n), faceted(wall, c, n), z, z};
                move.meant[std::size_t(layer)] = move.brought[std::size_t(layer)] =
                    part * h * lines.widths[at] * step * (wall.radius > 0. ? 1. - n / wall.radius : 1.);
                move.line = at;
                moves.push_back(move);
                if (wall.radius <= 0.)
                    break;
            }
        }
    return moves;
}

struct Placed
{
    double lowest{1e9}, at{0.};   // fill over 0.3 mm of any line and half layer; s of it
    std::array<double, 4> bump{}; // how far a face reaches out: E of layer n, of n+1, H of n, of n+1
};

// What lies from `from` to `to` mm of s, laid in windows of at most `longest` mm, the first beginning at `first`. The
// windows' places follow from these numbers alone.
Placed read_placed(const ThinThree &wall, const std::vector<InsideMove> &path, const double lap_s, const double first,
    const double from, const double to, const double longest = 10., const double column = Printer{}.column)
{
    const int count{std::max(1, int(std::ceil((to - first) / longest - 1e-9)))};
    const double part{(to - first) / count};
    const Join join{inside_join(wall)};
    std::vector<Placed> found(static_cast<std::size_t>(count));
    tbb::task_arena arena{wall.radius > 0. ? 1 : 2};
    arena.execute([&] {
        tbb::parallel_for(0, count, [&](const int i) {
            const double start{first + i * part}, end{std::min(to, first + (i + 1) * part + 0.3)};
            if (std::min(end, to) - std::max(start, from) < 0.3)
                return;
            const InsideWindow window{inside_window(wall, path, lap_s, start, end)};
            const Built &built{window.built};
            const Model model{model_of(built, Readings[0], column)};
            const double low{std::max(start, from) - start - built.origin};
            const double high{std::min(end, to) - start - built.origin};
            Placed &result{found[std::size_t(i)]};
            for (const Built::Read &read : built.reads) {
                const Lane lane{join.wall.n(read.line), join.wall.widths[read.line]};
                for (const std::size_t half : {0u, 1u}) {
                    const double z{wall.layer * read.layer + half * wall.layer / 2.};
                    const double value{model.fill(lane, z, z + wall.layer / 2., low, high)};
                    if (value >= result.lowest)
                        continue;
                    result.lowest = value;
                    for (double at = low; at < high - 0.3; at += 1.)
                        if (model.fill(lane, z, z + wall.layer / 2., at, std::min(high, at + 1.3)) < value + 1e-9) {
                            result.at = start + built.origin + (at + std::min(high, at + 1.3)) / 2.;
                            break;
                        }
                }
            }
            for (const Built::Face &face : built.faces) {
                const double expected{join.wall.n(face.line) + face.side * join.wall.widths[face.line] / 2.};
                double &bump{result.bump[(face.line == 0 ? 0u : 2u) + std::size_t(face.layer)]};
                for (const double z : {wall.layer * face.layer + wall.layer / 4.,
                         wall.layer * face.layer + 3. * wall.layer / 4.})
                    for (const double edge : model.edge(z, face.side, low, high))
                        if (const double out{face.side * (edge - expected)}; out > bump)
                            bump = out;
            }
        });
    });
    Placed result;
    for (const Placed &one : found) {
        if (one.lowest < result.lowest)
            result.lowest = one.lowest, result.at = one.at;
        for (std::size_t i = 0; i < 4; ++i)
            result.bump[i] = std::max(result.bump[i], one.bump[i]);
    }
    return result;
}

// The low half of M of layer n+1 from S to T over what it needs, the least and the most, per mm: the start bead as
// `start` lays it, and what the second visit brings, as build_over() counts it.
std::array<double, 2> today_share(const ThinThree &wall, const TodayPrint &today)
{
    const InsideLayer &above{today.above};
    const auto [start, rest]{split_at(above.moves, 0.)};
    const double half{wall.layer * wall.wall().widths[1] / 2.}, mm_m{today.below.mm_of_m(wall)};
    std::array<double, 2> result{1e9, 0.};
    for (double a = today.s; a < today.t - 1e-6; a += 1.) {
        const double c{std::min(today.t, a + 1.)};
        double low{0.};
        const auto add = [&](const InsideMove &move, const double plastic) {
            const double laps{std::round(((move.s0 + move.s1) / 2. - (today.s + today.t) / 2.) / above.lap_s)};
            const double from{std::min(move.s0, move.s1) - laps * above.lap_s};
            const double to{std::max(move.s0, move.s1) - laps * above.lap_s};
            if (to - from > 1e-12)
                low += plastic * std::max(0., std::min(to, c) - std::max(from, a)) / (to - from);
        };
        for (const InsideMove &move : start)
            add(move, move.meant[1]);
        for (const InsideMove &move : rest) {
            // The second visit alone.
            if (move.t0 < above.lap_t / 2. || move.t1 > above.lap_t + 1e-6)
                continue;
            const double u{((move.t0 + move.t1) / 2. - (above.lap_t - above.onto)) / above.onto};
            add(move, u <= 0. ? move.meant[1] :
                                (1. - Routes::sigmoid(u, wall.steepness)) * half * mm_m * (move.s1 - move.s0));
        }
        const double share{low / (half * mm_m * (c - a))};
        result = {std::min(result[0], share), std::max(result[1], share)};
    }
    return result;
}

} // namespace

// Today's print, form O and form O with its bead 0.06 mm towards H, each read from B - 5 to T + 5 with the windows
// placed three ways: as inside_read() places them, the whole joint in one window, and beginning 2.5 mm earlier. The
// control, a plain wall with no join, is read so as well and must be full. Run with A3D_WIDE and A3D_PRINT set.
// Read so: the same print differs by up to .017 between placements, only the placement of inside_read() reads any below
// .99, and finer columns (0.00125, placed so) keep those lows. The control is full on the straight walls (.9978 or
// more); on the ring of W4 it reads .9946 to .9964, so its six checks FAIL. Why a window's start is felt some mm on is
// not known.
TEST_CASE("Arachne 3D joins: the reading of the layer change placed three ways", "[.][Arachne3D][Inside][Wide]")
{
    if (std::getenv("A3D_WIDE") == nullptr)
        return;
    struct Placement
    {
        const char *name;
        double earlier, longest;
    };
    const std::array<Placement, 3> placements{
        Placement{"as before", 0., 10.}, Placement{"one window", 0., 100.}, Placement{"2.5 mm earlier", 2.5, 10.}};
    for (const ThinThree &wall : {InsideW1, InsideW2, InsideW3, InsideW4}) {
        const TodayPrint today{today_print(wall, 0.)};
        const InsidePrint over{build_over(wall, false)};
        const InsidePrint moved{build_over(wall, false, 1., {0.06})};
        const std::vector<InsideMove> plain{plain_wall(wall)};
        struct Read
        {
            const char *name;
            const std::vector<InsideMove> &moves;
            double lap_s, b, t;
            std::array<double, 2> share;
        };
        const std::array<double, 2> full{1., 1.};
        for (const Read &read : {
                 Read{"control of today's places", plain, 1e9, today.b, today.t, full},
                 Read{"control of O's places", plain, 1e9, over.b, over.t, full},
                 Read{"today", today.moves, today.below.lap_s, today.b, today.t, today_share(wall, today)},
                 Read{"O", over.moves, over.lap_s, over.b, over.t, {over.share_low, over.share_high}},
                 Read{"O moved 0.06", moved.moves, moved.lap_s, moved.b, moved.t,
                     {moved.share_low, moved.share_high}},
             }) {
            const bool control{read.lap_s == 1e9};
            for (const Placement &placement : placements) {
                const double from{read.b - 5.}, to{read.t + 5.};
                const Placed placed{read_placed(wall, read.moves, read.lap_s, from - placement.earlier, from, to,
                    placement.longest)};
                char text[320];
                std::snprintf(text, sizeof(text),
                    "PLACED|%s|%s|%s|lowest %.4f|at B%+.2f|bump En %.4f En1 %.4f Hn %.4f Hn1 %.4f|sum %.4f %.4f|",
                    wall.name.c_str(), read.name, placement.name, placed.lowest, placed.at - read.b, placed.bump[0],
                    placed.bump[1], placed.bump[2], placed.bump[3], read.share[0], read.share[1]);
                WARN(text);
                INFO(text);
                if (control)
                    CHECK(placed.lowest >= 1. - 0.003);
            }
        }
    }
    // The lows again with columns half as wide, placed as before: W1 and W2.
    for (const ThinThree &wall : {InsideW1, InsideW2}) {
        const TodayPrint today{today_print(wall, 0.)};
        const InsidePrint over{build_over(wall, false)};
        for (const bool joined : {false, true}) {
            const double b{joined ? over.b : today.b}, t{joined ? over.t : today.t};
            const Placed placed{read_placed(wall, joined ? over.moves : today.moves,
                joined ? over.lap_s : today.below.lap_s, b - 5., b - 5., t + 5., 10., 0.00125)};
            char text[200];
            std::snprintf(text, sizeof(text), "FINER|%s|%s|lowest %.4f|at B%+.2f|", wall.name.c_str(),
                joined ? "O" : "today", placed.lowest, placed.at - b);
            WARN(text);
        }
    }
}

// ---- STEP-02a: the product's own points ----

// The path the slicer makes of a layer change (Routes::inside_end(), inside_seam() and join_inside()), read as
// placed.log read form O with M moved 0.06 mm (RESULTS-01): one window over the whole joint, from B - 5 to T + 5.
TEST_CASE("Arachne 3D joins: the product's climb inside a thin wall reads as RESULTS-01", "[Arachne3D][Joins][Inside]")
{
    struct Recorded
    {
        ThinThree wall;
        double lowest;
        std::array<double, 4> bump; // E of layer n, of n+1, H of n, of n+1
    };
    for (const Recorded &recorded : std::vector<Recorded>{
             {InsideW1, 0.9979, {0.0275, 0.0275, 0.0313, 0.0163}},
             {InsideW2, 0.9978, {0.0300, 0.0300, 0.0291, 0.0141}},
             {InsideW3, 0.9977, {0.0275, 0.0275, 0.0288, 0.0163}},
             {InsideW4, 0.9940, {0.0293, 0.0293, 0.0319, 0.0171}},
         }) {
        const ThinThree &wall{recorded.wall};
        INFO(wall.name);
        const InsidePlanned planned{inside_planned(wall)};
        const std::optional<Routes::Built> below{Routes::build(planned.loops, planned.plan, planned.shape, 0.)};
        REQUIRE(below);
        const std::optional<Routes::InsideEnd> end{Routes::inside_end(*below, planned.loops, wall.layer)};
        REQUIRE(end);
        const std::optional<Slic3r::Vec2d> found{Routes::inside_seam(*end, planned.loops, planned.shape)};
        REQUIRE(found);
        const Slic3r::Vec2d seam{*found};
        // Mm along E of the seam, and the same in s, which on a circle goes round with the angle.
        const std::vector<Slic3r::Vec2d> &e{planned.loops.back().points};
        double seam_arc{0.}, away{1e9};
        for (std::size_t i = 0; i + 1 < e.size(); ++i) {
            const Slic3r::Vec2d along{e[i + 1] - e[i]};
            const double u{std::clamp((seam - e[i]).dot(along) / along.squaredNorm(), 0., 1.)};
            if (const double distance{(e[i] + along * u - seam).norm()}; distance < away)
                away = distance, seam_arc = planned.loops.back().arc[i] + u * along.norm();
        }
        const std::optional<Routes::Built> above{
            Routes::build(planned.loops, planned.plan, planned.shape, seam_arc)};
        REQUIRE(above);
        const std::optional<Routes::Built> cut{
            Routes::join_inside(*below, planned.loops, planned.shape, nullptr, true)};
        const std::optional<Routes::Built> joined{
            Routes::join_inside(*above, planned.loops, planned.shape, &*end, false)};
        REQUIRE(cut);
        REQUIRE(joined);

        InsideLayer lower{inside_layer(wall, planned, 0.)};
        lower.moves = moves_of(wall, below->samples, below->samples, lower, 0);
        const double b_far{split_at(lower.moves, lower.b_t).second.front().s0};
        const double back{lower.lap_s * std::floor(b_far / lower.lap_s + 0.5)};
        const double b{b_far - back};
        std::vector<InsideMove> moves{moves_of(wall, cut->samples, cut->samples, lower, 0)};
        for (InsideMove &move : moves)
            move.s0 -= back, move.s1 -= back;
        double t{wall.radius > 0. ? wall.radius * std::atan2(seam.x(), -seam.y()) : seam.x()};
        t += lower.lap_s * std::round((b - t) / lower.lap_s);
        const std::vector<InsideMove> upper{
            moves_of(wall, joined->samples, joined->samples, inside_layer(wall, planned, t), 1)};
        moves.insert(moves.end(), upper.begin(), upper.end());

        const Placed placed{read_placed(wall, moves, lower.lap_s, b - 5., b - 5., t + 5., 100.)};
        char text[256];
        std::snprintf(text, sizeof(text),
            "PRODUCT|%s|lowest %.4f|at B%+.2f|bump En %.4f En1 %.4f Hn %.4f Hn1 %.4f|T - B %.3f|", wall.name.c_str(),
            placed.lowest, placed.at - b, placed.bump[0], placed.bump[1], placed.bump[2], placed.bump[3], t - b);
        if (std::getenv("A3D_PRINT") != nullptr)
            WARN(text);
        INFO(text);
        CHECK(placed.lowest >= Bar);
        CHECK(placed.lowest == Approx(recorded.lowest).margin(ErrorFloor));
        for (std::size_t i = 0; i < 4; ++i)
            CHECK(placed.bump[i] == Approx(recorded.bump[i]).margin(0.002));
    }
}

// ---- STEP-01's range rows, on W1 ----

namespace {

// The low half of M of layer n+1 `aside` mm beside its place, towards the hole, the link onto E taking it back as it
// leaves M. In form O it is in the one bead with layer n's end, which goes with it.
std::vector<InsideMove> low_moved(const ThinThree &wall, std::vector<InsideMove> moves, const InsideLayer &above,
    const double aside)
{
    const double n_m{wall.wall().n(1)}, lap{above.lap_t};
    for (InsideMove &move : moves) {
        const bool bead{move.tag == 1};
        if (!bead && !(move.brought[1] > 0.))
            continue;
        const bool link{!bead && move.t0 >= lap - above.onto - 1e-6 && move.t1 <= lap + 1e-6};
        const bool low{bead || (move.line == 1 && std::max(move.z0, move.z1) <= 1.5 * wall.layer + 1e-6)};
        const auto shift = [&](const double n) {
            if (link)
                return n + aside * std::clamp(n / n_m, 0., 1.);
            return low ? n + aside : n;
        };
        move.n0 = shift(move.n0), move.n1 = shift(move.n1);
    }
    return moves;
}

struct RangeSide
{
    Placed placed;
    std::array<double, 2> sum{1., 1.}; // the two passes over one low half; form O alone
    std::string none;                  // why there is no path
    double largest() const { return *std::max_element(placed.bump.begin(), placed.bump.end()); }
    const char *face() const
    {
        static const char *names[]{"En", "En1", "Hn", "Hn1"};
        return names[std::max_element(placed.bump.begin(), placed.bump.end()) - placed.bump.begin()];
    }
};

struct RangeRow
{
    std::string name;
    ThinThree wall;
    double low_aside{0.};
    RangeSide over{}, today{};
    std::string samples{}; // of the path as laid and of the one without extra plastic

    // No bar is moved: 0.99 and 0.030 mm. A face over it where today's print reads as much is today's.
    std::string verdict() const
    {
        if (!over.none.empty())
            return "no path";
        std::string result;
        if (over.placed.lowest < Bar)
            result += " fill";
        for (std::size_t i = 0; i < 4; ++i)
            if (over.placed.bump[i] > FaceLimit + 1e-6 &&
                (!today.none.empty() || over.placed.bump[i] > today.placed.bump[i] + 5e-4)) {
                result += " bump";
                break;
            }
        return result.empty() ? "pass" : "fail:" + result;
    }
};

void read_row(RangeRow &row)
{
    const ThinThree &wall{row.wall};
    try {
        const InsidePlanned planned{inside_planned(wall)};
        Routes::Refusal refusal{Routes::Refusal::None};
        const std::optional<Routes::Built> built{
            Routes::build(planned.loops, planned.plan, planned.shape, 0., &refusal)};
        Routes::Shape bare{planned.shape};
        bare.tuning.joint_extra = bare.tuning.last_step_extra = bare.tuning.last_step_behind_extra =
            bare.tuning.crossing_extra = 0.;
        const std::optional<Routes::Built> meant{Routes::build(planned.loops, planned.plan, bare, 0.)};
        row.samples = (built ? std::to_string(built->samples.size()) : "none, refusal " + std::to_string(int(refusal))) +
            "/" + (meant ? std::to_string(meant->samples.size()) : std::string{"none"});
    } catch (const std::logic_error &error) {
        row.samples = error.what();
    }
    try {
        const InsidePrint print{build_over(wall, false, 1., {0.06})};
        const InsidePlanned planned{inside_planned(wall)};
        const InsideLayer above{inside_layer(wall, planned, print.t)};
        const std::vector<InsideMove> moves{
            row.low_aside != 0. ? low_moved(wall, print.moves, above, row.low_aside) : print.moves};
        row.over.sum = {print.share_low, print.share_high};
        row.over.placed = read_placed(wall, moves, print.lap_s, print.b - 5., print.b - 5., print.t + 5., 100.);
    } catch (const std::logic_error &error) {
        row.over.none = error.what();
    }
    try {
        const TodayPrint today{today_print(wall, 0.)};
        const std::vector<InsideMove> moves{
            row.low_aside != 0. ? low_moved(wall, today.moves, today.above, row.low_aside) : today.moves};
        row.today.placed =
            read_placed(wall, moves, today.below.lap_s, today.b - 5., today.b - 5., today.t + 5., 100.);
    } catch (const std::logic_error &error) {
        row.today.none = error.what();
    }
}

} // namespace

// STEP-01's range rows: form O with M moved 0.06 mm, and today's print beside it, both read with one window over the
// joint, one value of W1 changed at a time. Run with A3D_WIDE and A3D_PRINT set. Read so, InsideRange may hold layers
// .14 to .30, M .55 to .70, E and H .42 to .50, K 3 to 5 and k 12 to 20: K 10 and k 6 are short of fill where today's
// print is not. M's low half 0.1 mm and 0.05 mm beside its place fails, as today's print does: InsideRange::FailingMove
// is 0.05. No two values were changed at once.
TEST_CASE("Arachne 3D joins: the range of the climb inside a thin wall on W1", "[.][Arachne3D][Inside][Range]")
{
    if (std::getenv("A3D_WIDE") == nullptr)
        return;
    const auto with = [](const char *name, const std::function<void(ThinThree &)> &set) {
        ThinThree wall{InsideW1};
        set(wall);
        return RangeRow{name, wall};
    };
    std::vector<RangeRow> rows{
        with("W1 as it is", [](ThinThree &) {}),
        with("E and H .42", [](ThinThree &wall) { wall.outer = wall.hole = 0.42; }),
        with("E and H .50", [](ThinThree &wall) { wall.outer = wall.hole = 0.50; }),
        with("M .55", [](ThinThree &wall) { wall.middle = 0.55; }),
        with("M .565", [](ThinThree &wall) { wall.middle = 0.565; }),
        with("M .60", [](ThinThree &wall) { wall.middle = 0.60; }),
        with("M .70", [](ThinThree &wall) { wall.middle = 0.70; }),
        with("layer .14", [](ThinThree &wall) { wall.layer = 0.14; }),
        with("layer .30", [](ThinThree &wall) { wall.layer = 0.30; }),
        with("K 3", [](ThinThree &wall) { wall.link = 3.; }),
        with("K 10", [](ThinThree &wall) { wall.link = 10.; }),
        with("k 6", [](ThinThree &wall) { wall.steepness = 6.; }),
        with("k 20", [](ThinThree &wall) { wall.steepness = 20.; }),
        RangeRow{"M low +0.1", InsideW1, 0.1},
        RangeRow{"M low -0.1", InsideW1, -0.1},
        RangeRow{"M low +0.05", InsideW1, 0.05},
        RangeRow{"M low -0.05", InsideW1, -0.05},
    };
    tbb::task_arena arena{2};
    arena.execute([&] { tbb::parallel_for(std::size_t{0}, rows.size(), [&](const std::size_t i) { read_row(rows[i]); }); });
    struct Recorded
    {
        const char *verdict;
        double over, today; // the lowest fill
    };
    const std::vector<Recorded> recorded{{"pass", 0.9979, 0.9972}, {"pass", 0.9975, 0.9962}, {"pass", 0.9980, 0.9973},
        {"pass", 0.9979, 0.9972}, {"pass", 0.9979, 0.9972}, {"pass", 0.9979, 0.9972}, {"pass", 0.9979, 0.9951},
        {"pass", 0.9994, 0.9958}, {"pass", 0.9968, 0.9951}, {"pass", 0.9979, 0.9972}, {"fail: fill", 0.9687, 0.9972},
        {"fail: fill", 0.9562, 0.9972}, {"pass", 0.9979, 0.9972}, {"fail: fill bump", 0.9043, 0.9175},
        {"fail: fill bump", 0.9183, 0.8998}, {"fail: fill", 0.9524, 0.9594}, {"fail: fill bump", 0.9577, 0.9519}};
    REQUIRE(recorded.size() == rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const RangeRow &row{rows[i]};
        INFO(row.name);
        CHECK(row.verdict() == recorded[i].verdict);
        CHECK(row.over.placed.lowest == Approx(recorded[i].over).margin(0.0015));
        CHECK(row.today.placed.lowest == Approx(recorded[i].today).margin(0.0015));
        char text[512];
        std::snprintf(text, sizeof(text),
            "RANGE|%s|%s|O %.4f bump %.4f %s|today %.4f bump %.4f %s|sum %.4f %.4f|samples %s|%s|%s|", row.name.c_str(),
            row.verdict().c_str(), row.over.placed.lowest, row.over.largest(), row.over.face(), row.today.placed.lowest,
            row.today.largest(), row.today.face(), row.over.sum[0], row.over.sum[1], row.samples.c_str(),
            row.over.none.c_str(), row.today.none.c_str());
        WARN(text);
    }
}

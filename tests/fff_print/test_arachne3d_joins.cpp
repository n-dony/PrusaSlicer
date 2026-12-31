// Arachne 3D, stage 0, STEP-03 and STEP-04: the joins of arachne3d_joins.hpp in the bead model.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <map>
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

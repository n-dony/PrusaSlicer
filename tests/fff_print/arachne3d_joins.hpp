#ifndef arachne3d_joins_hpp_
#define arachne3d_joins_hpp_

// Arachne 3D, stage 0, STEP-03 and STEP-04: the passes of a join, from the lines of a wall, the join length and the
// layer, and what the plan's limits and results (PROOF) say about it. The model is bead_model_3d.hpp.
//
// Words. E: the contour's outer line (a face), I1 the line beside it, I2 the innermost. `s` runs along the wall from the
// start of the join, `n` across it from E's middle inwards. Layer n is 0 to h, layer n+1 is h to 2h; all below 0 is
// full. A stretch is R mm of wall on which the path changes something.
//
// HOW A JOIN IS BUILT. The path walks its wall in an order of lines. It steps from a line to the next on a stretch: the
// step carries (1 - f) of the plastic of the line it leaves and f of that of the line it steps onto, f running from 0 to
// 1. The climb carries one whole line from one layer's height to the next, (1 - f) of its plastic for the layer below
// the nozzle and f for the layer above. A line is full on the stretch when it has had both shares. What the climb from
// the layer below left there (the wedge) is there before. A line is read only where the case completes it. Away from the
// stretch each line is laid by the laps.
//
// Form a: f and the place of the nozzle run straight along the stretch. Form b: the same with the lags and the reserve
// of the joint flow rule. Form c: the S-curve of today's links, with those lags and that reserve.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <mutex>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "bead_model_3d.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/libslic3r.h"

namespace RouteTest::A3d {

using namespace RouteTest::Bead3d;
namespace Routes = Slic3r::GCode::Routes;

// The plan's limits (PROOF and STEP-03).
constexpr double Bar{0.99};           // of every line in every half layer over any 0.3 mm
constexpr double OlderSaves{0.97};    // the older reading from here on saves a join from being thrown out
constexpr double FaceLimit{0.03};     // mm, dent and bump against an unbroken line
constexpr double SinkLimit{0.015};    // mm
constexpr double LayerLimit{0.01};    // of the plastic of a layer
constexpr double LineLimit{0.005};    // of a line's plastic over a lap
constexpr double ExcessLimit{0.02};   // of the plastic of the stretch beyond need
constexpr double OverflowLimit{0.02}; // of the need of the stretch
constexpr double Lap{100.};           // mm
constexpr double JerkZ{2.};           // mm/s, machine_max_jerk_z of the profile
constexpr double JerkXY{8.};          // mm/s, machine_max_jerk_x and y of the profile
constexpr double Corner{0.2};         // mm, turns closer than this count as one for the speed
constexpr double ErrorFloor{0.003};   // e is at least this
constexpr double ErrorLimit{0.005};

// Lines of a wall from the face E inwards, by their spacing.
struct Wall
{
    std::string name;
    std::vector<double> widths;
    bool inner_face{false}; // the innermost line is a hole's outer line

    double n(const std::size_t i) const
    {
        double result{0.};
        for (std::size_t k = 1; k <= i; ++k)
            result += (widths[k - 1] + widths[k]) / 2.;
        return result;
    }
};

struct Form
{
    bool lags{false}, s_curve{false};
    double steepness{Routes::DefaultSigmoidSteepness}; // of the S-curve
    char letter() const { return s_curve ? 'c' : lags ? 'b' : 'a'; }
    // The steepest part of the curve against its average: 3.0148 at a steepness of 12.
    double slope() const
    {
        const double half{1. / (1. + std::exp(steepness / 2.))};
        return s_curve ? steepness / 4. / (1. - 2. * half) : 1.;
    }
};
constexpr Form Straight{false, false}, Lagged{true, false}, Today{true, true};

enum class Kind {
    Climb,       // W1, W2: the climb of a whole layer with its steps
    Steps,       // W3: the steps at full height alone
    OneLine,     // W4: a climb over a climb, one perimeter
    FirstStart,  // W5: the start of the second layer, its flow from nothing
    LastEnd,     // W5: the end of the last layer, its flow to nothing
    Handover,    // W6: a stretch passed twice, one pass fading as the other grows
    HalfAndHalf, // W6: the same, side by side at half width
};

// The plan's layouts. 1: on one stretch, straight slopes (4 is 1 with a longer R). 2: the leaving pass held on the
// climb's line. 3: places apart. 5: the half-line slope. StepsApart: every step on its own stretch, its flow from
// nothing (part of 5: "each on its own stretch"). Layout 6 is 1 or 5 with the steps in two half layers.
enum class Layout { Same = 1, Held = 2, Apart = 3, HalfLine = 5, StepsApart = 7 };

struct Join
{
    std::string id;
    Kind kind{Kind::Climb};
    Wall wall;
    // The lines in the order the path takes them in layer n; the climb is on the last.
    std::vector<std::size_t> order;
    Layout layout{Layout::Same};
    Form form{};
    double link{5.};     // mm, R
    double layer{0.15};  // mm, h
    double radius{0.};   // mm of a circular wall; 0: straight
    double part{0.5};    // layout 5: the share of a line the place moves on the stretch
    double tail{2.};     // layout 5: mm after the stretch for the rest of the move
    bool halves{false};  // layout 6: each step in two passes of half a layer
    bool sloped{false};  // layout 5 together with another layout
    bool half_line() const { return sloped || layout == Layout::HalfLine; }

    std::string key() const
    {
        std::string result{id + " " + wall.name + " "};
        for (const std::size_t line : order)
            result += std::to_string(line);
        char text[96];
        std::snprintf(text, sizeof(text), ", layout %s%d, R %g%c", halves ? "6+" : "", int(layout), link, form.letter());
        result += text;
        if (half_line()) {
            std::snprintf(text, sizeof(text), "%s, part %g tail %g", sloped ? "+5" : "", part, tail);
            result += text;
        }
        if (layer != 0.15) {
            std::snprintf(text, sizeof(text), ", h %g", layer);
            result += text;
        }
        if (radius > 0.) {
            std::snprintf(text, sizeof(text), ", circle %g", radius);
            result += text;
        }
        if (form.steepness != Routes::DefaultSigmoidSteepness) {
            std::snprintf(text, sizeof(text), ", steepness %g", form.steepness);
            result += text;
        }
        return result;
    }
};

// The passes of a case and what is read of it.
struct Built
{
    struct Read
    {
        std::size_t line;
        int layer; // 0: n, 1: n+1
        double from, to;
        int halves{3}; // 1: the lower floor only, 2: the upper one, 3: both
        double aside{0.}; // mm by which the line lies beside its place in this layer
    };
    // A line which does not run along the wall, read along itself: from `a` to `b` in plan, over a whole layer.
    struct Across
    {
        Place a, b;
        double width, from_z; // mm
    };
    struct Face
    {
        std::size_t line;
        int side, layer;
        double from, to;
        double aside{0.};
    };
    struct Amount
    {
        double from, to; // mm of wall
        std::size_t line;
        int layer;
        double volume; // mm3, without the reserve
        double brought; // mm3, with it
    };
    std::vector<Pass> passes;
    // Plastic there before: {from, to} in z at {s, n}.
    std::function<std::pair<double, double>(double, double)> before;
    std::vector<Read> reads;
    std::vector<Across> across;
    std::vector<Face> faces;
    // A hole's wall: its lines go outwards, n is turned over before it is laid and read.
    bool mirror{false};
    std::vector<Amount> amounts;
    double stretch{0.};      // mm of wall the join takes, from s = 0
    double tail{0.};         // mm behind it in which places still move
    // mm of wall which the model has at its own s = 0: on a circle the case is laid round its middle, for the model
    // tells a place there by its angle.
    double origin{0.};
    // Passes, by their number from 1, which are no part of the wall: infill.
    std::set<int> uncounted;
    double layer{0.15};      // mm
    Frame frame;
    Region region{};
    double align{0.};        // of the model's columns
    double stretch_meant{0.}, stretch_brought{0.};
    std::vector<double> line_extra; // mm3 per line beyond need
    double climb_slope{0.};  // the steepest mm of z per mm of wall
};

namespace detail {

inline double share(const double u) { return std::clamp(u, 0., 1.); }

// sigmoid() of RouteGeometry.cpp: the logistic curve scaled to run from 0 to 1.
inline double sigmoid(const double u, const double steepness)
{
    const auto logistic = [steepness](const double v) { return 1. / (1. + std::exp(-steepness * (v - 0.5))); };
    return (logistic(u) - logistic(0.)) / (logistic(1.) - logistic(0.));
}

inline double curve(const Form &form, const double u)
{
    return form.s_curve ? sigmoid(share(u), form.steepness) : share(u);
}

// lag_share() and behind() of RouteGeometry.cpp: the u the place has reached when the plastic has reached u.
inline double behind(const double u, const double place_lag, const double spacing, const double link)
{
    const double lag{std::min(Routes::JointMaxPlaceLag, place_lag * spacing / link)};
    const double v{share(u)};
    return v - 4. * lag * v * (1. - v);
}

// A path at one place of the wall: its n and nozzle height, its plastic per mm of wall, how much of that is meant for
// layer n and for layer n+1, and whose it is (the share of the second line).
struct Run
{
    double n, z, amount, low, high;
    std::size_t line_a, line_b;
    double share_b;
};

class Builder
{
public:
    Builder(const Join &join, Built &built) : join{join}, built{built}
    {
        built.line_extra.assign(join.wall.widths.size(), 0.);
    }

    const Join &join;
    Built &built;

    double R() const { return join.link; }
    double h() const { return join.layer; }
    double full(const std::size_t line) const { return join.wall.widths[line] * join.layer; }
    double f(const double s, const double start) const { return curve(join.form, (s - start) / join.link); }

    // Where a pass changes something: {from, to}, mm of wall. With the joint flow rule it brings the reserve there.
    using Changes = std::vector<std::pair<double, double>>;

    // A pass through the runs `at` from `from` to `to`, mm of wall. `scale`: of its plastic. `height`: its own h.
    // n of the wall as laid: turned over for a hole.
    double laid(const double n) const { return built.mirror ? -n : n; }

    void pass(const double from, const double to, const std::function<Run(double)> &at, const Changes &changes,
        const double scale = 1., const double height = 0.)
    {
        const double reserve{join.form.lags ? 1. + Routes::JointReserve : 1.};
        const auto reserve_at = [&](const double s) {
            for (const auto &[first, second] : changes)
                if (s > first && s < second)
                    return reserve;
            return 1.;
        };
        const double step{0.02};
        const int count{std::max(1, int(std::ceil((to - from) / step - 1e-9)))};
        Pass result{{}, height > 0. ? height : join.layer};
        const Frame &frame{built.frame};
        const auto radius_at = [&](const double n) {
            return frame.radius > 0. ? (frame.radius - laid(n)) / frame.radius : 1.;
        };
        const auto on_stretch = [&](const double s) { return s > -1e-9 && s < built.stretch + 1e-9; };
        // On a circle a line needs plastic along its own length, not along that of the path which brings it.
        const auto bend_of = [&](const Run &run) {
            return (1. - run.share_b) * radius_at(join.wall.n(run.line_a)) +
                run.share_b * radius_at(join.wall.n(run.line_b));
        };
        for (int i = 0; i < count; ++i) {
            const double s0{from + (to - from) * i / count}, s1{from + (to - from) * (i + 1) / count};
            const Run run0{at(s0)}, run1{at(s1)}, middle{at((s0 + s1) / 2.)};
            const Place a{frame.to_plan(s0 - built.origin, laid(run0.n))},
                b{frame.to_plan(s1 - built.origin, laid(run1.n))};
            const double length{std::hypot(b.x - a.x, b.y - a.y)};
            const double amount{scale * middle.amount * bend_of(middle) * reserve_at((s0 + s1) / 2.) * (s1 - s0)};
            result.nodes.push_back({a.x, a.y, run0.z, amount / length});
            result.nodes.push_back({b.x, b.y, run1.z, amount / length});
        }
        // The amounts, by the middle of each step.
        for (int i = 0; i < count; ++i) {
            const double s{from + (to - from) * (i + 0.5) / count}, ds{(to - from) / count};
            const Run run{at(s)};
            const double factor{reserve_at(s)};
            const double length{scale * ds};
            const double of_a{(1. - run.share_b) * radius_at(join.wall.n(run.line_a))};
            const double of_b{run.share_b * radius_at(join.wall.n(run.line_b))};
            for (const auto &[layer, volume] : {std::pair{0, run.low * length}, std::pair{1, run.high * length}}) {
                if (volume == 0.)
                    continue;
                if (of_a > 0.)
                    built.amounts.push_back(
                        {s - ds / 2., s + ds / 2., run.line_a, layer, volume * of_a, volume * of_a * factor});
                if (of_b > 0.)
                    built.amounts.push_back(
                        {s - ds / 2., s + ds / 2., run.line_b, layer, volume * of_b, volume * of_b * factor});
            }
            if (on_stretch(s)) {
                const double amount{run.amount * length};
                built.stretch_meant += amount * bend_of(run), built.stretch_brought += amount * bend_of(run) * factor;
                built.line_extra[run.line_a] += amount * of_a * (factor - 1.);
                built.line_extra[run.line_b] += amount * of_b * (factor - 1.);
            }
        }
        built.passes.push_back(std::move(result));
    }

    // A pass which makes a step: in one, or in two passes of half a layer.
    void step_pass(const double from, const double to, const std::function<Run(double)> &at, const Changes &changes)
    {
        if (!join.halves) {
            pass(from, to, at, changes);
            return;
        }
        pass(from, to, [&](const double s) {
            Run run{at(s)};
            run.z -= join.layer / 2.;
            return run;
        }, changes, 0.5, join.layer / 2.);
        pass(from, to, at, changes, 0.5, join.layer / 2.);
    }

    // How far the place of a step from a to b has gone, 0 on a, 1 on b. `hold`: the place stays on a until there.
    double place(const std::size_t a, const std::size_t b, const double start, const double s, const double hold) const
    {
        double u{share((s - start) / join.link)};
        u = share((u - hold) / (1. - hold));
        if (join.form.lags) {
            // Onto a face and off it the lag of the joint, between internals that of parallel links.
            const auto face = [&](const std::size_t line) {
                return line == 0 || (join.wall.inner_face && line + 1 == join.wall.widths.size());
            };
            const double lag{face(a) || face(b) ? Routes::JointPlaceLag : Routes::JointParallelLag};
            u = behind(u, lag, std::abs(join.wall.n(b) - join.wall.n(a)), join.link * (1. - hold));
        }
        double result{curve(join.form, u)};
        if (join.half_line()) {
            const double after{s - start - join.link};
            result = after <= 0. ? join.part * result : join.part + (1. - join.part) * share(after / join.tail);
        }
        return result;
    }

    // The run of a step from line a to line b in the layer `layer` (0 or 1), on the stretch which starts at `start`.
    Run step(const std::size_t a, const std::size_t b, const int layer, const double start, const double s,
        const double hold = 0.) const
    {
        const double moved{f(s, start)};
        const double n_a{join.wall.n(a)}, n_b{join.wall.n(b)};
        const double amount{(1. - moved) * full(a) + moved * full(b)};
        return {n_a + (n_b - n_a) * place(a, b, start, s, hold), join.layer * (layer + 1), amount,
            layer == 0 ? amount : 0., layer == 1 ? amount : 0., a, b, moved * full(b) / amount};
    }

    Run level(const std::size_t line, const int layer, const double amount_share = 1.) const
    {
        const double amount{amount_share * full(line)};
        return {join.wall.n(line), join.layer * (layer + 1), amount, layer == 0 ? amount : 0.,
            layer == 1 ? amount : 0., line, line, 0.};
    }

    // The climb on `line` from the height of layer n to that of layer n+1.
    Run climb(const std::size_t line, const double start, const double s) const
    {
        const double moved{f(s, start)};
        return {join.wall.n(line), join.layer * (1. + moved), full(line), (1. - moved) * full(line),
            moved * full(line), line, line, 0.};
    }

    // What the climb from the layer below left on `line`: full up to its share of the layer.
    std::function<std::pair<double, double>(double, double)> wedge(const std::size_t line) const
    {
        const double n{join.wall.n(line)}, width{join.wall.widths[line]}, height{join.layer}, length{join.link};
        const Form form{join.form};
        return [=](const double s, const double at) {
            return std::pair{0., std::abs(at - n) < width / 2. ? height * curve(form, s / length) : 0.};
        };
    }
};

} // namespace detail

inline Built build(const Join &join)
{
    using namespace detail;
    const std::size_t lines{join.wall.widths.size()};
    const double R{join.link}, h{join.layer};
    const std::vector<std::size_t> &order{join.order};
    const std::size_t first{order.front()}, last{order.back()}, count{order.size()};
    Built built;
    built.layer = h;
    built.frame = Frame{0., join.radius};
    // The stretches the join takes.
    built.stretch = join.layout == Layout::Apart ? 2. * R :
        join.layout == Layout::StepsApart         ? (join.kind == Kind::Climb ? 2. : 1.) * double(count) * R :
                                                    R;
    const double L{built.stretch};
    const double tail{join.half_line() ? join.tail : 0.};
    built.tail = tail;
    // The passes start 3 mm before what is read: the first millimetres of a wide line read up to 1.6 % short of its width
    // in this model, a transient of its start.
    const double from{-1.5}, to{L + tail + 1.5}, begin{-4.5}, end{L + tail + 3.};
    built.region = {begin - 0.5, end + 0.5, -join.wall.widths.front() / 2. - 0.9,
        join.wall.n(lines - 1) + join.wall.widths.back() / 2. + 0.9};
    built.align = -join.wall.widths.front() / 2.;
    if (built.frame.radius > 0.)
        built.origin = (begin + end) / 2.;
    Builder builder{join, built};

    const auto face = [&](const std::size_t line, const int layer, const double s_from, const double s_to) {
        if (line == 0)
            built.faces.push_back({line, -1, layer, s_from, s_to});
        else if (join.wall.inner_face && line + 1 == lines)
            built.faces.push_back({line, 1, layer, s_from, s_to});
    };
    const auto read = [&](const std::size_t line, const int layer, const double s_from, const double s_to) {
        built.reads.push_back({line, layer, s_from, s_to});
        face(line, layer, s_from, s_to);
    };

    switch (join.kind) {
    case Kind::OneLine: {
        built.before = builder.wedge(first);
        for (const int layer : {0, 1})
            builder.pass(begin, end, [&, layer](const double s) {
                const double moved{builder.f(s, 0.)};
                const double amount{builder.full(first)};
                return Run{join.wall.n(first), h * (layer + 1. + moved), amount,
                    layer == 0 ? (1. - moved) * amount : 0., layer == 0 ? moved * amount : (1. - moved) * amount, first,
                    first, 0.};
            }, {{0., R}});
        read(first, 0, from, to);
        read(first, 1, from, to);
        built.climb_slope = join.form.s_curve ? h / R * 3.0148 : h / R;
        break;
    }
    case Kind::Steps: {
        built.before = builder.wedge(first);
        if (join.layout == Layout::StepsApart) {
            // Step k on [(k + 1) R, (k + 2) R]. Before it the pass closes its own line on the stretch before and lays
            // nothing where the line is full already.
            for (std::size_t k = 0; k + 1 < count; ++k) {
                const std::size_t a{order[k]}, b{order[k + 1]};
                const double open{double(k) * R}, at{double(k + 1) * R};
                builder.step_pass(begin, end, [&, a, b, open, at](const double s) {
                    if (s < open)
                        return builder.level(a, 0);
                    if (s < open + R)
                        return builder.level(a, 0, 1. - builder.f(s, open));
                    if (s < at)
                        return builder.level(a, 0, 0.);
                    Run run{builder.step(a, b, 0, at, s)};
                    const double amount{builder.f(s, at) * builder.full(b)};
                    return Run{run.n, run.z, amount, amount, 0., b, b, 0.};
                }, {{open, open + R}, {at, at + R}});
            }
            for (std::size_t k = 0; k + 1 < count; ++k)
                read(order[k], 0, from, to);
            read(last, 0, double(count) * R, to);
            break;
        }
        for (std::size_t i = 0; i + 1 < count; ++i)
            builder.step_pass(begin, end, [&, i](const double s) {
                return builder.step(order[i], order[i + 1], 0, 0., s);
            }, {{0., R}});
        for (std::size_t i = 0; i + 1 < count; ++i)
            read(order[i], 0, from, to);
        // The line the path ends on is complete behind the stretch.
        read(last, 0, R, to);
        break;
    }
    case Kind::Climb: {
        built.before = builder.wedge(first);
        built.climb_slope = join.form.s_curve ? h / R * 3.0148 : h / R;
        if (join.layout == Layout::StepsApart) {
            // Every change on its own stretch, its flow from nothing: the pass closes its line where it began it, and
            // only then begins the next.
            const auto change = [&](const std::size_t a, const std::size_t b, const int layer, const double open) {
                builder.step_pass(begin, end, [&, a, b, layer, open](const double s) {
                    const double at{open + R};
                    if (s < open)
                        return builder.level(a, layer);
                    if (s < at)
                        return builder.level(a, layer, 1. - builder.f(s, open));
                    const Run run{builder.step(a, b, layer, at, s)};
                    const double amount{builder.f(s, at) * builder.full(b)};
                    return Run{run.n, run.z, amount, layer == 0 ? amount : 0., layer == 1 ? amount : 0., b, b, 0.};
                }, {{open, open + 2. * R}});
            };
            for (std::size_t k = 0; k + 1 < count; ++k)
                change(order[k], order[k + 1], 0, double(k) * R);
            const double open{double(count - 1) * R};
            builder.pass(begin, end, [&, open](const double s) {
                if (s < open)
                    return builder.level(last, 0);
                if (s < open + R)
                    return builder.level(last, 0, 1. - builder.f(s, open));
                const double moved{builder.f(s, open + R)};
                const double amount{moved * builder.full(last)};
                return Run{join.wall.n(last), h * (1. + moved), amount, 0., amount, last, last, 0.};
            }, {{open, open + 2. * R}});
            for (std::size_t j = 0; j + 1 < count; ++j)
                change(order[count - 1 - j], order[count - 2 - j], 1, double(count + j) * R);
            for (const std::size_t line : order)
                read(line, 0, from, to);
            for (std::size_t i = 1; i < count; ++i)
                read(order[i], 1, from, to);
            read(first, 1, L, to);
            break;
        }
        for (std::size_t i = 0; i + 1 < count; ++i)
            builder.step_pass(begin, end, [&, i](const double s) {
                return builder.step(order[i], order[i + 1], 0, 0., s);
            }, {{0., R}});
        if (join.layout != Layout::Apart) {
            builder.pass(begin, end, [&](const double s) { return builder.climb(last, 0., s); }, {{0., R}});
            const double hold{join.layout == Layout::Held ? 0.75 : 0.};
            for (std::size_t i = count; i-- > 1;) {
                // The first step off the climb's line is the one which is held.
                const double held{i + 1 == count ? hold : 0.};
                builder.step_pass(begin, end, [&, i, held](const double s) {
                    return builder.step(order[i], order[i - 1], 1, 0., s, held);
                }, {{0., R}});
            }
        } else {
            // The end of the lap on the first stretch, then the climb on the second from nothing.
            builder.pass(begin, end, [&](const double s) {
                if (s < 0.)
                    return builder.level(last, 0);
                if (s < R)
                    return builder.level(last, 0, 1. - builder.f(s, 0.));
                const double moved{builder.f(s, R)};
                const double amount{moved * builder.full(last)};
                return Run{join.wall.n(last), h * (1. + moved), amount, 0., amount, last, last, 0.};
            }, {{0., 2. * R}});
            // A lap: over the first stretch at the new height, and off the line on the second.
            for (std::size_t i = count; i-- > 1;)
                builder.step_pass(begin, end, [&, i](const double s) {
                    return builder.step(order[i], order[i - 1], 1, R, s);
                }, {{R, 2. * R}});
        }
        for (const std::size_t line : order)
            read(line, 0, from, to);
        for (std::size_t i = 1; i < count; ++i)
            read(order[i], 1, from, to);
        read(first, 1, L, to);
        break;
    }
    case Kind::FirstStart: {
        // The second layer begins on the first line of the order and goes on to the next.
        builder.pass(0., end, [&](const double s) {
            const double moved{builder.f(s, 0.)};
            const double amount{moved * builder.full(first)};
            return Run{join.wall.n(first), h * moved, amount, amount, 0., first, first, 0.};
        }, {{0., R}});
        if (join.layout == Layout::StepsApart) {
            // The pass closes the first line where it began, and steps to the next one stretch later.
            builder.step_pass(begin, end, [&](const double s) {
                if (s < 0.)
                    return builder.level(first, 0);
                if (s < R)
                    return builder.level(first, 0, 1. - builder.f(s, 0.));
                const Run run{builder.step(first, order[1], 0, R, s)};
                const double amount{builder.f(s, R) * builder.full(order[1])};
                return Run{run.n, run.z, amount, amount, 0., order[1], order[1], 0.};
            }, {{0., 2. * R}});
        } else
            builder.step_pass(begin, end, [&](const double s) { return builder.step(first, order[1], 0, 0., s); },
                {{0., R}});
        read(first, 0, from, to);
        read(order[1], 0, L, to);
        built.climb_slope = join.form.s_curve ? h / R * 3.0148 : h / R;
        break;
    }
    case Kind::LastEnd: {
        // The last layer: the path comes onto its last line and ends there. The line it came from had its other share
        // from the climb before.
        built.before = builder.wedge(first);
        if (join.layout == Layout::StepsApart) {
            builder.step_pass(begin, end, [&](const double s) {
                if (s < 0.)
                    return builder.level(first, 0);
                if (s < R)
                    return builder.level(first, 0, 1. - builder.f(s, 0.));
                const Run run{builder.step(first, last, 0, R, s)};
                const double amount{builder.f(s, R) * builder.full(last)};
                return Run{run.n, run.z, amount, amount, 0., last, last, 0.};
            }, {{0., 2. * R}});
        } else
            builder.step_pass(begin, end, [&](const double s) { return builder.step(first, last, 0, 0., s); },
                {{0., R}});
        builder.pass(begin, L, [&](const double s) { return builder.level(last, 0, 1. - builder.f(s, L - R)); },
            {{L - R, L}});
        read(first, 0, from, to);
        read(last, 0, from, to);
        break;
    }
    case Kind::Handover:
    case Kind::HalfAndHalf: {
        // The line beside E lies there; E is passed twice on the stretch.
        builder.pass(begin, end, [&](const double) { return builder.level(1, 0); }, {});
        if (join.kind == Kind::Handover) {
            builder.pass(begin, R, [&](const double s) { return builder.level(0, 0, 1. - builder.f(s, 0.)); }, {{0., R}});
            builder.pass(0., end, [&](const double s) { return builder.level(0, 0, builder.f(s, 0.)); }, {{0., R}});
        } else {
            // Each pass at half width beside the other on the stretch. They change over on 0.3 mm at its ends, and what
            // the one gives up the other takes: together one line everywhere.
            constexpr double Change{0.3};
            const double width{join.wall.widths[0]};
            const auto second = [R](const double s) {
                return s < R - Change / 2. ? 0.5 * share((s + Change / 2.) / Change) :
                                             0.5 + 0.5 * share((s - (R - Change / 2.)) / Change);
            };
            const auto half = [&](const double part, const double side) {
                Run run{builder.level(0, 0, part)};
                run.n += side * (1. - part) * width / 2.;
                return run;
            };
            builder.pass(begin, R + Change / 2., [&](const double s) { return half(1. - second(s), -1.); }, {{0., R}});
            builder.pass(-Change / 2., end, [&](const double s) { return half(second(s), 1.); }, {{0., R}});
        }
        read(0, 0, from, to);
        read(1, 0, from, to);
        break;
    }
    }
    return built;
}

// The plastic meant for what a read reads, by the passes and by what was there, against its need: 1 is right.
inline double sum_of(const Join &join, const Built &built, const Built::Read &read)
{
    const double width{join.wall.widths[read.line]}, n{join.wall.n(read.line)}, h{built.layer};
    const double bend{
        built.frame.radius > 0. ? (built.frame.radius - (built.mirror ? -n : n)) / built.frame.radius : 1.};
    double meant{0.};
    for (const Built::Amount &amount : built.amounts)
        if (amount.line == read.line && amount.layer == read.layer)
            meant += amount.volume *
                std::max(0., std::min(amount.to, read.to) - std::max(amount.from, read.from)) / (amount.to - amount.from);
    if (built.before) {
        constexpr double Step{0.01};
        for (double s = read.from + Step / 2.; s < read.to; s += Step) {
            const auto [lo, hi]{built.before(s, n)};
            meant += std::max(0., std::min(hi, h * (read.layer + 1)) - std::max(lo, h * read.layer)) * width * Step * bend;
        }
    }
    return meant / (width * h * (read.halves == 3 ? 1. : 0.5) * (read.to - read.from) * bend);
}

inline Model model_of(const Built &built, const Reading &reading, const double column)
{
    Printer printer;
    printer.column = column;
    const Region region{built.region.s_from - built.origin, built.region.s_to - built.origin, built.region.n_from,
        built.region.n_to};
    Model model{printer, built.frame, region, 0., built.align};
    if (built.before)
        model.prefill([&built](const double s, const double n) {
            return built.before(s + built.origin, built.mirror ? -n : n);
        });
    for (const Pass &pass : built.passes)
        model.lay(pass, reading);
    return model;
}

// The lowest share of a line which runs across the wall, read along itself in a model turned with it. `marked`: set
// where that model found a turn too sharp for the older reading, left as it is else.
inline double across_fill(const Built &built, const Built::Across &line, const Reading &reading, const double column,
    bool *marked = nullptr)
{
    const double angle{std::atan2(line.b.y - line.a.y, line.b.x - line.a.x)};
    const Frame turned{angle, 0.};
    const Place from{turned.to_wall(line.a)}, to{turned.to_wall(line.b)};
    Printer printer;
    printer.column = column;
    Model model{printer, turned, {from.x - 1., to.x + 1., from.y - 1., from.y + 1.}, 0., from.y - line.width / 2.};
    if (built.before)
        model.prefill([&](const double s, const double n) {
            const Place at{built.frame.to_wall(turned.to_plan(s, n))};
            return built.before(at.x + built.origin, built.mirror ? -at.y : at.y);
        });
    for (const Pass &pass : built.passes)
        model.lay(pass, reading);
    if (marked != nullptr && model.older_marked())
        *marked = true;
    const Lane lane{from.y, line.width};
    const double h{built.layer};
    return std::min(model.fill(lane, line.from_z, line.from_z + h / 2., from.x, to.x),
        model.fill(lane, line.from_z + h / 2., line.from_z + h, from.x, to.x));
}

struct Lowest
{
    double value{1e9};
    std::size_t line{0};
    int layer{0}, half{0};

    std::string text() const
    {
        if (line == 99)
            return "the line across the wall";
        return "line " + std::to_string(line) + " layer " + (layer == 0 ? "n" : "n+1") + (half == 0 ? " low" : " up");
    }
};

// The lowest fill over all reads and both half layers of each, over any 0.3 mm.
inline Lowest lowest_of(const Join &join, const Built &built, const Model &model)
{
    Lowest result;
    const double h{built.layer};
    for (const Built::Read &read : built.reads) {
        const double n{join.wall.n(read.line) + read.aside};
        const Lane lane{built.mirror ? -n : n, join.wall.widths[read.line]};
        for (const int half : {0, 1}) {
            if ((read.halves & (1 << half)) == 0)
                continue;
            const double from_z{h * read.layer + half * h / 2.};
            const double value{
                model.fill(lane, from_z, from_z + h / 2., read.from - built.origin, read.to - built.origin)};
            if (value < result.value)
                result = {value, read.line, read.layer, half};
        }
    }
    return result;
}

enum class Result { RuledOut, Breaks, Open, AtBar, Meets, NotJudged };
inline const char *name_of(const Result result)
{
    switch (result) {
    case Result::RuledOut: return "ruled out";
    case Result::Breaks: return "breaks a limit";
    case Result::Open: return "open";
    case Result::AtBar: return "at the bar";
    case Result::Meets: return "meets the bar";
    case Result::NotJudged: return "not judged";
    }
    return "";
}

// mm/s: the highest speed at which no turn of a pass changes the velocity by more than the XY jerk.
inline double turning_speed(const Built &built)
{
    double worst{0.};
    for (const Pass &pass : built.passes) {
        struct Piece
        {
            double at, ux, uy;
        };
        std::vector<Piece> pieces;
        double along{0.};
        for (std::size_t i = 1; i < pass.nodes.size(); ++i) {
            const Node &a{pass.nodes[i - 1]}, &b{pass.nodes[i]};
            const double length{std::hypot(b.x - a.x, b.y - a.y)};
            if (length <= 1e-9)
                continue;
            // On a circle the turning of the wall itself is not a join's doing.
            const Place from{built.frame.to_wall({a.x, a.y})}, to{built.frame.to_wall({b.x, b.y})};
            const double wall{to.x - from.x}, across{to.y - from.y};
            const double both{std::hypot(wall, across)};
            pieces.push_back({along, wall / both, across / both});
            along += length;
        }
        for (std::size_t i = 0, j = 0; i < pieces.size(); ++i) {
            while (j + 1 < pieces.size() && pieces[j + 1].at <= pieces[i].at + Corner)
                ++j;
            worst = std::max(worst, std::hypot(pieces[j].ux - pieces[i].ux, pieces[j].uy - pieces[i].uy));
        }
    }
    return worst > 0. ? JerkXY / worst : std::numeric_limits<double>::infinity();
}

struct Verdict
{
    Lowest plan;
    double across{1.}; // the lowest line which runs across the wall
    double e{0.}, strict{0.};
    double older{std::numeric_limits<double>::quiet_NaN()}; // read only for a case below the bar in plan
    double dent{0.}, bump{0.}, sink{0.}, overflow{0.}, face_overflow{0.}, layer_off{0.}, line_off{0.}, excess{0.};
    double speed{0.}; // mm/s, the highest the Z axis and the turns of the path allow
    Gap gap;
    std::vector<std::string> broken;
    Result result{Result::NotJudged};

    std::string row() const
    {
        char text[512];
        std::snprintf(text, sizeof(text),
            "%.4f\t%.4f\t%s\t%.4f\t%s\t%.3f\t%.3f\t%.3f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.0f\t%.2f/%.3f/%.2f\t%s", plan.value,
            e, plan.text().c_str(), strict, std::isnan(older) ? "-" : std::to_string(older).substr(0, 6).c_str(), dent,
            bump, sink, overflow, face_overflow, layer_off, line_off, excess, speed, gap.width, gap.depth, gap.length,
            name_of(result));
        std::string result_text{text};
        for (const std::string &limit : broken)
            result_text += "; " + limit;
        return result_text;
    }
    static const char *head()
    {
        return "kind plan\te\tlowest\tstrict\tolder\tdent\tbump\tsink\toverflow\tface overflow\tlayer off\tline off\t"
               "excess\tmm/s\tgap w/d/l\tresult";
    }
};

// Everything PROOF and STEP-03 ask of a case.
// mm of its own section which a pass of this section and height lacks at its start and leaves beyond its end: the
// model lays ahead of the nozzle. Measured on a straight pass on a flat floor.
inline double lead_of(const double section, const double height)
{
    static std::mutex guard;
    static std::map<std::pair<long long, long long>, double> known;
    const std::pair<long long, long long> key{std::llround(section * 1e7), std::llround(height * 1e7)};
    const std::lock_guard<std::mutex> lock{guard};
    if (const auto found{known.find(key)}; found != known.end())
        return found->second;
    Printer printer;
    Model model{printer, Frame{0., 0.}, {-2., 6., -1.5, 1.5}, 0.};
    model.lay({{{0., 0., height, section}, {5., 0., height, section}}, height}, Readings[0]);
    const double found{model.within(
        [height](const double s, double) { return s < 3. ? std::pair{0., height} : std::pair{0., 0.}; },
        [](int) { return true; })};
    return known[key] = (3. * section - found) / section;
}

inline Verdict judge(const Join &join, const Built &built, const std::function<void(const Model &)> &seen = {})
{
    Verdict verdict;
    const double h{built.layer}, L{built.stretch};
    double coarse{lowest_of(join, built, model_of(built, Readings[0], 0.005)).value};
    const Model model{model_of(built, Readings[0], Printer{}.column)};
    if (seen)
        seen(model);
    verdict.plan = lowest_of(join, built, model);
    // Every reading is of the lines along the wall and of those across it.
    std::vector<double> across; // each line across in kind plan
    for (const Built::Across &line : built.across) {
        const double value{across_fill(built, line, Readings[0], Printer{}.column)};
        across.push_back(value);
        coarse = std::min(coarse, across_fill(built, line, Readings[0], 0.005));
        verdict.across = std::min(verdict.across, value);
        if (value < verdict.plan.value)
            verdict.plan = {value, 99, 0, 0};
    }
    verdict.e = std::max(ErrorFloor, std::abs(verdict.plan.value - coarse));
    bool judged{true};
    if (verdict.e > ErrorLimit) {
        double finer{lowest_of(join, built, model_of(built, Readings[0], 0.00125)).value};
        for (const Built::Across &line : built.across)
            finer = std::min(finer, across_fill(built, line, Readings[0], 0.00125));
        verdict.e = std::max(ErrorFloor, std::abs(verdict.plan.value - finer));
        judged = verdict.e <= ErrorLimit;
    }
    verdict.strict = lowest_of(join, built, model_of(built, Readings[1], Printer{}.column)).value;
    for (const Built::Across &line : built.across)
        verdict.strict = std::min(verdict.strict, across_fill(built, line, Readings[1], Printer{}.column));
    const bool below{verdict.plan.value < Bar - verdict.e};
    bool saved{false};
    if (below) {
        // Of the lines across, those below the bar in plan: one which is at it needs no saving.
        double lowest{1e9};
        bool marked{false};
        if (!built.reads.empty()) {
            const Model older{model_of(built, Readings[2], Printer{}.column)};
            lowest = lowest_of(join, built, older).value;
            marked = older.older_marked();
        }
        for (std::size_t i = 0; i < built.across.size(); ++i)
            if (across[i] < Bar - verdict.e)
                lowest = std::min(lowest,
                    across_fill(built, built.across[i], Readings[2], Printer{}.column, &marked));
        verdict.older = lowest;
        // Where a pass turns too sharply there is no older reading, and then it saves nothing.
        saved = !marked && verdict.older >= OlderSaves;
    }

    for (const Built::Face &face : built.faces) {
        const double width{join.wall.widths[face.line]};
        const int side{built.mirror ? -face.side : face.side};
        const double expected{(built.mirror ? -1. : 1.) * (join.wall.n(face.line) + face.aside) + side * width / 2.};
        for (const double z : {h * face.layer + h / 4., h * face.layer + 3. * h / 4.})
            for (const double edge : model.edge(z, side, face.from - built.origin, face.to - built.origin)) {
                const double out{std::isnan(edge) ? -1. : side * (edge - expected)};
                verdict.dent = std::max(verdict.dent, -out);
                verdict.bump = std::max(verdict.bump, out);
            }
    }
    verdict.sink = model.sink();
    double on_stretch{0.};
    for (const Overflow &left : model.overflow()) {
        if (left.s + built.origin > -1e-9 && left.s + built.origin < L + 1e-9)
            on_stretch += left.volume;
        for (const Built::Face &face : built.faces)
            if (std::abs((built.mirror ? -left.n : left.n) - join.wall.n(face.line)) <= join.wall.widths[face.line] / 2.) {
                verdict.face_overflow += left.volume;
                break;
            }
    }
    verdict.overflow = built.stretch_meant > 0. ? on_stretch / built.stretch_meant : 0.;
    // The layer's account, over all of the model, which loses no plastic: what is in a layer's space against what its
    // lines need of it from the passes. One thing is the model's own: it lays a pass's plastic a little ahead of its
    // nozzle, so where a pass goes up into the next layer, what it brought just before is laid where the layer below is
    // already filling, and lands above. That much is put back. The reserve has no room of its own where all is full:
    // it may be over, and no more.
    double reserve{0.};
    std::array<double, 2> need{}, stretch{};
    for (const Built::Amount &amount : built.amounts) {
        need[std::size_t(amount.layer)] += amount.volume;
        reserve += amount.brought - amount.volume;
        stretch[std::size_t(amount.layer)] += amount.volume *
            std::max(0., std::min(amount.to, L + built.tail) - std::max(amount.from, 0.)) / (amount.to - amount.from);
    }
    const auto layer_at = [h](const Node &node) { return node.z <= h + 1e-6 ? 0 : node.z <= 2. * h + 1e-6 ? 1 : 2; };
    std::array<double, 3> carried{};
    for (std::size_t i = 0; i < built.passes.size(); ++i) {
        const Pass &pass{built.passes[i]};
        if (built.uncounted.count(int(i) + 1) != 0)
            continue;
        for (std::size_t k = 1; k < pass.nodes.size(); ++k) {
            const Node &below{pass.nodes[k - 1]}, &above{pass.nodes[k]};
            if (layer_at(above) != layer_at(below) + 1 || below.section <= 0.)
                continue;
            const double volume{below.section * lead_of(below.section, pass.layer)};
            carried[std::size_t(layer_at(below))] += volume;
            carried[std::size_t(layer_at(above))] -= volume;
        }
    }
    for (const int layer : {0, 1}) {
        if (stretch[std::size_t(layer)] <= 0.)
            continue;
        const double found{carried[std::size_t(layer)] +
            model.within([&](double, double) { return std::pair{h * layer, h * (layer + 1)}; },
                [&](const int pass) { return built.uncounted.count(pass) == 0; })};
        const double over{found - need[std::size_t(layer)] - reserve}, under{need[std::size_t(layer)] - found};
        verdict.layer_off = std::max({verdict.layer_off, over / stretch[std::size_t(layer)],
            under / stretch[std::size_t(layer)]});
    }
    for (std::size_t line = 0; line < built.line_extra.size(); ++line)
        verdict.line_off = std::max(verdict.line_off, std::abs(built.line_extra[line]) / (join.wall.widths[line] * h * Lap));
    verdict.excess = built.stretch_meant > 0. ? built.stretch_brought / built.stretch_meant - 1. : 0.;
    verdict.speed = turning_speed(built);
    if (built.climb_slope > 0.)
        verdict.speed = std::min(verdict.speed, JerkZ / built.climb_slope);
    verdict.gap = model.narrowest(-built.origin, L - built.origin);

    const auto limit = [&verdict](const bool broken, const char *name) {
        if (broken)
            verdict.broken.push_back(name);
    };
    limit(verdict.dent > FaceLimit, "dent");
    limit(verdict.bump > FaceLimit, "bump");
    limit(verdict.sink > SinkLimit, "sink");
    limit(verdict.layer_off > LayerLimit, "layer");
    limit(verdict.line_off > LineLimit, "line");
    limit(verdict.excess > ExcessLimit + 1e-6, "excess");
    limit(verdict.overflow > OverflowLimit, "overflow");
    limit(verdict.face_overflow > 1e-6, "overflow on a face");

    if (!judged)
        verdict.result = Result::NotJudged;
    else if (below && !saved)
        verdict.result = Result::RuledOut;
    else if (!verdict.broken.empty())
        verdict.result = Result::Breaks;
    else if (below)
        verdict.result = Result::Open;
    else if (verdict.plan.value < Bar + verdict.e)
        verdict.result = Result::AtBar;
    else
        verdict.result = Result::Meets;
    return verdict;
}

// STEP-04: joins of a part with infill. The layer is read in its two floors; d is `join.link`, and r = d. A line here
// is read where the case completes it; the steps of the neighbouring lines which belong to other joins are taken as
// done: the floor they leave open is there as a wedge, the plastic they add later is a fade.
enum class Infill { OnLowOffHigh, Crossing, LowFromPToQ, ClimbWhole, ClimbThinned, ClimbOnePerimeter, SolidAtHole };

inline Built build_infill(const Join &join, const Infill kind, const double angle = 90., const double hole = 0.)
{
    using namespace detail;
    const Wall &wall{join.wall};
    const double d{join.link}, h{join.layer};
    const bool half_line{join.half_line()};
    Built built;
    built.layer = h;
    if (hole > 0.) {
        built.frame = Frame{0., hole / 2. + wall.widths.front() / 2.};
        built.mirror = true;
    }
    Builder builder{join, built};
    const auto half = [&](const std::size_t line) { return wall.widths[line] * h / 2.; };
    const auto f = [&](const double u) { return curve(join.form, u); };
    const auto run = [](const double n, const double z, const double amount) {
        return Run{n, z, amount, amount, 0., 0, 0, 0.};
    };
    // Whose the plastic of a run is.
    const auto of = [&](Run result, const std::size_t a, const std::size_t b, const double of_b) {
        result.line_a = a, result.line_b = b;
        result.share_b = result.amount > 0. ? of_b / result.amount : 0.;
        return result;
    };
    // The place of a move from line a to line b which starts at `at` and takes `length`: 0 on a, 1 on b. With the
    // half-line slope it moves `part` of the way on the stretch and the rest behind it.
    const auto place = [&](const std::size_t a, const std::size_t b, const double at, const double length,
                           const double s) {
        double u{share((s - at) / length)};
        if (join.form.lags) {
            const double lag{a == 0 || b == 0 ? Routes::JointPlaceLag : Routes::JointParallelLag};
            u = behind(u, lag, std::abs(wall.n(b) - wall.n(a)), length);
        }
        double result{f(u)};
        if (half_line) {
            const double after{s - at - length};
            result = after <= 0. ? join.part * result : join.part + (1. - join.part) * share(after / join.tail);
        }
        return wall.n(a) + (wall.n(b) - wall.n(a)) * result;
    };
    const auto strip_wedge = [&](const std::size_t line, const double length) {
        const double n{wall.n(line)}, width{wall.widths[line]};
        const Form form{join.form};
        return std::function<std::pair<double, double>(double, double)>{[=](const double s, const double at) {
            return std::pair{0., std::abs(at - n) < width / 2. ? h / 2. * curve(form, s / length) : 0.};
        }};
    };
    const auto face = [&](const std::size_t line, const int side, const double from, const double to) {
        built.faces.push_back({line, side, 0, from, to});
    };
    const auto region = [&](const double s_to, const std::size_t lines) {
        built.region = {-5., s_to + 0.5, -wall.widths.front() / 2. - 0.9, wall.n(lines - 1) + wall.widths.back() / 2. + 0.9};
        if (built.mirror)
            built.region = {-5., s_to + 0.5, -built.region.n_to, -built.region.n_from};
        built.align = -wall.widths.front() / 2.;
    };
    const double begin{hole > 0. ? -2. : -4.5}, from{hole > 0. ? -0.5 : -1.5};
    const double after{hole > 0. ? 1. : 3.}, read_after{hole > 0. ? 0.5 : 1.5};
    const double tail{half_line ? join.tail : 0.};
    built.tail = tail;
    // Round a hole the wall closes on itself: what is modelled has to be shorter than one turn, and is laid round its
    // middle, for the model tells a place there by its angle.
    const auto one_turn = [&](const double s_to) {
        if (built.frame.radius <= 0.)
            return;
        built.origin = (begin + s_to) / 2.;
        built.region.s_from = begin - 0.5;
        if (s_to + 0.5 - built.region.s_from >= 2. * 3.14159265358979323846 * built.frame.radius - 0.1)
            throw std::logic_error("the join does not fit round this hole");
    };

    switch (kind) {
    case Infill::OnLowOffHigh: {
        if (join.layout == Layout::StepsApart) {
            // Every change on its own stretch of d: I1's lower floor closes, the path goes over to the face with a flow
            // from nothing, climbs there, and a lap later the face's lap closes before the path goes over to I1's upper
            // floor, again from nothing.
            const double L{4. * d};
            built.stretch = L;
            const double end{L + tail + after}, to{L + tail + read_after};
            region(end, 2);
            one_turn(end);
            built.before = strip_wedge(1, d);
            builder.pass(begin, end, [&](const double s) {
                if (s < d) {
                    const double amount{(1. - f(s / d)) * half(1)};
                    return of(run(wall.n(1), h / 2., amount), 1, 1, amount);
                }
                if (s < 2. * d) {
                    const double amount{f((s - d) / d) * half(0)};
                    return of(run(place(1, 0, d, d, s), h / 2., amount), 0, 0, amount);
                }
                const double u{f((s - 2. * d) / d)};
                const double amount{half(0) * (1. + u)};
                return of(run(wall.n(0), h / 2. * (1. + u), amount), 0, 0, amount);
            }, {{0., 3. * d}});
            builder.pass(begin, end, [&](const double s) {
                const double v{f((s - d) / d)}, u{f((s - 2. * d) / d)};
                if (s < 2. * d) {
                    const double amount{(2. - v) * half(0)};
                    return of(run(wall.n(0), h, amount), 0, 0, amount);
                }
                if (s < 3. * d) {
                    const double amount{(1. - u) * half(0)};
                    return of(run(wall.n(0), h, amount), 0, 0, amount);
                }
                const double amount{f((s - 3. * d) / d) * half(1)};
                return of(run(place(0, 1, 3. * d, d, s), h, amount), 1, 1, amount);
            }, {{d, L}});
            builder.pass(begin, L, [&](const double s) {
                const double amount{(1. - f((s - 3. * d) / d)) * half(1)};
                return of(run(wall.n(1), h, amount), 1, 1, amount);
            }, {{3. * d, L}});
            built.reads = {{0, 0, from, to}, {1, 0, from, to}};
            face(0, -1, from, to);
            break;
        }
        const double r{d}, L{d + r};
        built.stretch = L;
        const double end{L + tail + after}, to{L + tail + read_after};
        region(end, 2);
        one_turn(end);
        built.before = strip_wedge(1, d);
        // Pass 1: from I1's lower floor onto the face line, then up one floor on it.
        builder.pass(begin, end, [&](const double s) {
            const double v{f(s / d)}, u{f((s - d) / r)};
            const double n{place(1, 0, 0., d, s)};
            if (s < d)
                return of(run(n, h / 2., (1. - v) * half(1) + v * half(0)), 1, 0, v * half(0));
            const double amount{half(0) * (1. + u)};
            return of(run(n, h / 2. * (1. + u), amount), 0, 0, amount);
        }, {{0., L}});
        // Pass 2: straight on the face line at the top, then off it onto I1's upper floor.
        builder.pass(begin, end, [&](const double s) {
            const double v{f(s / d)}, u{f((s - d) / r)};
            if (s < d) {
                const double amount{(2. - v) * half(0)};
                return of(run(wall.n(0), h, amount), 0, 0, amount);
            }
            return of(run(place(0, 1, d, r, s), h, (1. - u) * half(0) + u * half(1)), 0, 1, u * half(1));
        }, {{0., L}});
        // I1's upper floor: laid before the path gets to it, closing as pass 2 comes.
        builder.pass(begin, L, [&](const double s) {
            const double amount{(1. - f((s - d) / r)) * half(1)};
            return of(run(wall.n(1), h, amount), 1, 1, amount);
        }, {{d, L}});
        built.reads = {{0, 0, from, to}, {1, 0, from, to}};
        face(0, -1, from, to);
        break;
    }
    case Infill::Crossing: {
        const double L{2. * d};
        built.stretch = L;
        const double end{L + tail + after}, to{L + tail + read_after};
        region(end, 2);
        built.before = strip_wedge(1, L);
        builder.pass(begin, end, [&](const double s) {
            const double v{f(s / L)};
            return of(run(place(1, 0, 0., L, s), h / 2. * (1. + v), (1. - v) * half(1) + v * 2. * half(0)), 1, 0,
                v * 2. * half(0));
        }, {{0., L}});
        builder.pass(begin, end, [&](const double s) {
            const double v{f(s / L)};
            return of(run(place(0, 1, 0., L, s), h, (1. - v) * 2. * half(0) + v * half(1)), 0, 1, v * half(1));
        }, {{0., L}});
        builder.pass(begin, L, [&](const double s) {
            const double amount{(1. - f(s / L)) * half(1)};
            return of(run(wall.n(1), h, amount), 1, 1, amount);
        }, {{0., L}});
        built.reads = {{0, 0, from, to}, {1, 0, from, to}};
        face(0, -1, from, to);
        break;
    }
    case Infill::LowFromPToQ: {
        built.stretch = d;
        const double end{d + tail + after}, to{d + tail + read_after};
        region(end, 3);
        // I2's lower floor ends at Q and the path goes over to I1's.
        builder.pass(begin, end, [&](const double s) {
            const double v{f(s / d)};
            return of(run(place(2, 1, 0., d, s), h / 2., (1. - v) * half(2) + v * half(1)), 2, 1, v * half(1));
        }, {{0., d}});
        builder.pass(begin, d, [&](const double s) {
            const double amount{(1. - f(s / d)) * half(1)};
            return of(run(wall.n(1), h / 2., amount), 1, 1, amount);
        }, {{0., d}});
        builder.pass(begin, end, [&](const double) { return of(run(wall.n(0), h, 2. * half(0)), 0, 0, 2. * half(0)); }, {});
        builder.pass(begin, end, [&](const double) { return of(run(wall.n(1), h, half(1)), 1, 1, half(1)); }, {});
        // I2's upper lap lays the whole height where the lower floor is empty.
        builder.pass(begin, end, [&](const double s) {
            const double amount{half(2) * (1. + f(s / d))};
            return of(run(wall.n(2), h, amount), 2, 2, amount);
        }, {{0., d}});
        built.reads = {{0, 0, from, to}, {1, 0, from, to}, {2, 0, from, to}};
        face(0, -1, from, to);
        break;
    }
    case Infill::ClimbWhole:
    case Infill::ClimbThinned:
    case Infill::ClimbOnePerimeter: {
        const bool one{kind == Infill::ClimbOnePerimeter};
        const std::size_t line{one ? 0u : 2u};
        const double n_line{wall.n(line)}, edge{n_line + wall.widths[line] / 2.};
        // The climb: one floor onto I2, or a whole layer onto the face of a wall of one line.
        const double rise{one ? h : h / 2.}, section{one ? wall.widths[line] * h : half(line)};
        built.stretch = d;
        const double end{d + 3.}, to{d + 1.5};
        region(end, line + 1);
        built.region.n_to = edge + 3.5;
        built.region.s_from = -5.;
        const double width{0.42}; // the infill line's spacing
        // The layer below is the walls; its infill is the one line.
        built.before = [edge, first = -wall.widths.front() / 2., h](const double, const double n) {
            return std::pair{0., n > first && n < edge ? h : 0.};
        };
        const double turn{angle * 3.14159265358979323846 / 180.};
        // The model lays a pass's plastic a little ahead of its nozzle: the nozzle stops that much before the wall, so
        // that the infill line's plastic ends at the wall's edge and takes none of the wall's space.
        const double short_of{lead_of(width * h, h)};
        // A line which runs almost along the wall ends in its anchor, its bead against the wall; the others' plastic ends
        // at the wall's edge.
        const bool along{angle < 30. || angle > 150.};
        const Place stop{-short_of * std::cos(turn), along ? edge + width / 2. : edge + short_of * std::sin(turn)};
        const Place start{along ? Place{stop.x - 3. * std::cos(turn), stop.y + 3. * std::sin(turn)} :
                                  Place{-3. * std::cos(turn), edge + 3. * std::sin(turn)}};
        // Thinned: the flow of the infill falls from whole, as far before the edge as the nozzle slides on beyond it, to
        // nothing where the nozzle stops: the same plastic, half of it on the line it goes to.
        const double slide{stop.y - n_line};
        const bool thinned{kind == Infill::ClimbThinned};
        const auto falls = [&](const double left) { // mm to the end of the slide
            return thinned ? share(left / (2. * slide)) : 1.;
        };
        {
            Pass pass{{}, h};
            constexpr int Steps{300};
            for (int i = 0; i < Steps; ++i) {
                const double a{double(i) / Steps}, b{double(i + 1) / Steps};
                const double left{3. * (1. - (a + b) / 2.) + slide};
                const double amount{falls(left) * width * h};
                pass.nodes.push_back({start.x + a * (stop.x - start.x), start.y + a * (stop.y - start.y), h, amount});
                pass.nodes.push_back({start.x + b * (stop.x - start.x), start.y + b * (stop.y - start.y), h, amount});
            }
            built.passes.push_back(pass);
            built.uncounted.insert(int(built.passes.size()));
        }
        // Onto the wall's line and up, its flow from nothing.
        {
            Pass pass{{}, h};
            constexpr int Slide{20};
            for (int i = 0; i < Slide; ++i) {
                const double a{double(i) / Slide}, b{double(i + 1) / Slide};
                const double amount{thinned ? falls(slide * (1. - (a + b) / 2.)) * width * h : 0.};
                pass.nodes.push_back({stop.x * (1. - a), stop.y - a * slide, h, amount});
                pass.nodes.push_back({stop.x * (1. - b), stop.y - b * slide, h, amount});
            }
            constexpr double Step{0.02};
            const double reserve{join.form.lags ? 1. + Routes::JointReserve : 1.};
            const int count{int(std::ceil((d + 3.) / Step))};
            for (int i = 0; i < count; ++i) {
                const double a{(d + 3.) * i / count}, b{(d + 3.) * (i + 1) / count}, s{(a + b) / 2.};
                const double amount{f(s / d) * section * (s < d ? reserve : 1.)};
                pass.nodes.push_back({a, n_line, h + rise * f(a / d), amount});
                pass.nodes.push_back({b, n_line, h + rise * f(b / d), amount});
                built.amounts.push_back({a, b, line, 1, f(s / d) * section * (b - a), amount * (b - a)});
            }
            built.passes.push_back(pass);
        }
        const auto upper = [&](const std::size_t which, const double z, const double amount) {
            return Run{wall.n(which), z, amount, 0., amount, which, which, 0.};
        };
        if (one) {
            // The end of the lap: it fades where the start grew.
            builder.pass(begin, d, [&](const double s) {
                return upper(line, h + rise, (1. - f(s / d)) * section);
            }, {{0., d}});
            built.faces.push_back({line, -1, 1, from, to});
        } else {
            // As the order has it: the lower pass of I2 runs from P to Q only, so its lower floor stays empty behind P.
            // Then I1's lower lap, the face, I1's upper lap, and last I2's upper lap, which lays the whole height where
            // the lower floor is empty.
            builder.pass(begin, end, [&](const double) { return upper(1, h + h / 2., half(1)); }, {});
            builder.pass(begin, end, [&](const double) { return upper(0, 2. * h, 2. * half(0)); }, {});
            builder.pass(begin, end, [&](const double) { return upper(1, 2. * h, half(1)); }, {});
            builder.pass(begin, end, [&](const double s) {
                return upper(line, 2. * h, half(line) * (2. - f(s / d)));
            }, {{0., d}});
        }
        built.reads = {{line, 1, from, to, 3}};
        // The infill line over its last 2 mm.
        const double back{2. / 3.};
        // A line left whole is today's line; only the thinned one is read along itself.
        const Place ends{0., along ? stop.y : edge};
        if (thinned)
            built.across = {{{ends.x + back * (start.x - ends.x), ends.y + back * (start.y - ends.y)}, ends, width, 0.}};
        built.climb_slope = rise / d * join.form.slope();
        break;
    }
    case Infill::SolidAtHole: {
        // A hole's wall at full height when the solid infill arrives: lines 0.42 mm apart across it, those before it
        // laid before, the others after.
        built.stretch = 0.;
        region(3., 2);
        built.region.n_to = wall.n(1) + wall.widths[1] / 2. + 3.5;
        const double width{0.42}, edge{wall.n(1) + wall.widths[1] / 2.};
        const double short_of{lead_of(width * h, h)};
        const auto solid = [&](const int k) {
            const double s{width * k};
            Pass pass{{}, h};
            // Towards the wall the nozzle stops short, away from it it starts early: the plastic ends at the edge.
            const double near{k % 2 == 0 ? edge + short_of : edge - short_of}, far{edge + 3.};
            pass.nodes.push_back({s, k % 2 == 0 ? far : near, h, width * h});
            pass.nodes.push_back({s, k % 2 == 0 ? near : far, h, width * h});
            built.passes.push_back(pass);
            built.uncounted.insert(int(built.passes.size()));
        };
        for (int k = -6; k < 0; ++k)
            solid(k);
        for (const std::size_t line : {std::size_t{1}, std::size_t{0}})
            builder.pass(-3., 3., [&, line](const double) {
                return of(run(wall.n(line), h, wall.widths[line] * h), line, line, wall.widths[line] * h);
            }, {});
        for (int k = 0; k <= 6; ++k)
            solid(k);
        built.reads = {{0, 0, -1.5, 1.5}, {1, 0, -1.5, 1.5}};
        face(0, -1, -1.5, 1.5);
        for (const int k : {-2, -1, 0, 1, 2})
            built.across.push_back({{width * k, edge + 2.}, {width * k, edge}, width, 0.});
        break;
    }
    }
    return built;
}

// The passes of a case seen from above, n stretched five times, each pass in its own colour, its height as the width of
// its line and its plastic per mm written at every millimetre.
inline void draw(const Join &join, const Built &built, const std::string &file)
{
    std::FILE *out{std::fopen(file.c_str(), "w")};
    if (out == nullptr)
        return;
    constexpr double Scale{60.}, Across{5.};
    const double s_from{built.region.s_from}, s_to{built.region.s_to};
    const double n_from{built.region.n_from}, n_to{built.region.n_to};
    const double width{(s_to - s_from) * Scale}, height{(n_to - n_from) * Scale * Across};
    const auto x = [&](const double s) { return (s - s_from) * Scale; };
    const auto y = [&](const double n) { return (n - n_from) * Scale * Across + 30.; };
    static const char *colours[]{"#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#8c564b", "#e377c2"};
    std::fprintf(out, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%.0f\" height=\"%.0f\">\n", width, height + 40. + 16. * built.passes.size());
    std::fprintf(out, "<rect width=\"100%%\" height=\"100%%\" fill=\"white\"/>\n");
    std::fprintf(out, "<text x=\"4\" y=\"18\" font-size=\"14\">%s</text>\n", join.key().c_str());
    for (std::size_t line = 0; line < join.wall.widths.size(); ++line)
        std::fprintf(out, "<rect x=\"0\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"none\" stroke=\"#bbb\"/>\n",
            y(join.wall.n(line) - join.wall.widths[line] / 2.), width, join.wall.widths[line] * Scale * Across);
    for (const double s : {0., built.stretch})
        std::fprintf(out, "<line x1=\"%.1f\" y1=\"30\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#888\" stroke-dasharray=\"4\"/>\n",
            x(s), x(s), height + 30.);
    for (std::size_t p = 0; p < built.passes.size(); ++p) {
        const Pass &pass{built.passes[p]};
        const char *colour{colours[p % 8]};
        for (std::size_t i = 1; i < pass.nodes.size(); ++i) {
            const Node &a{pass.nodes[i - 1]}, &b{pass.nodes[i]};
            const Place from{built.frame.to_wall({a.x, a.y})}, to{built.frame.to_wall({b.x, b.y})};
            // Thick where much plastic, dashed where none.
            const double thick{1. + 5. * b.section / (join.wall.widths[0] * built.layer)};
            std::fprintf(out, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"%s\" stroke-width=\"%.1f\"%s/>\n",
                x(from.x + built.origin), y(from.y), x(to.x + built.origin), y(to.y), colour, thick,
                b.section < 1e-9 ? " stroke-dasharray=\"2,4\"" : "");
        }
        std::fprintf(out, "<text x=\"4\" y=\"%.1f\" font-size=\"12\" fill=\"%s\">pass %zu: z at s=-1, R/2, R+1: ", height + 44. + 16. * p, colour, p + 1);
        for (const double s : {-1., built.stretch / 2., built.stretch + 1.}) {
            double best{1e9}, z{0.}, section{0.};
            for (const Node &node : pass.nodes) {
                const double d{std::abs(built.frame.to_wall({node.x, node.y}).x + built.origin - s)};
                if (d < best)
                    best = d, z = node.z, section = node.section;
            }
            std::fprintf(out, "%.3f (%.0f%%)  ", z, 100. * section / (join.wall.widths[0] * built.layer));
        }
        std::fprintf(out, "</text>\n");
    }
    std::fprintf(out, "</svg>\n");
    std::fclose(out);
}

// ---- The inside climb of a thin wall (plan 2026-12-30-inside-climb-plan.md, STEP-01) ----
//
// A wall of three lines, E the outer face, M the middle line, H the hole face, in Half height in the order 'crossing'.
// Its path is the slicer's own (crossing_span(), half_height_crossing() and build()), of two layers, n and n+1. The
// seam of layer n is at s = 0, that of layer n+1 behind it; layer n is z 0 to h, layer n+1 h to 2h. A path is cut into
// windows of wall for the bead model, which loses nothing by it: a window's passes start 3.2 mm before what is read.

// mm, half the side of the squares the straight wall is taken from. The three are of one size, moved by the lines'
// distances: their lower sides are straight all along what is read, and a place is the same mm along all three.
constexpr double InsideHalfSide{200.};
// Facets of a circle of the pot's wall: 1.2857 degrees each in its G-code.
constexpr int PotFacets{280};

struct ThinThree
{
    std::string name;
    double outer, middle, hole; // mm, the widths as written in the G-code: E, M, H
    double layer{0.2};          // mm
    double radius{0.};          // mm of E's middle line, with the facets of the pot's G-code; 0: straight
    double link{Routes::DefaultLinkLength};
    double steepness{Routes::DefaultSigmoidSteepness};

    double width(const std::size_t line) const { return line == 0 ? outer : line == 1 ? middle : hole; }
    double spacing(const std::size_t line) const { return this->width(line) - layer * (1. - PI / 4.); }
    // The lines of the bead model, E first.
    Wall wall() const { return {name, {this->spacing(0), this->spacing(1), this->spacing(2)}, true}; }
};

// The radius of a corner of a line of facets whose mean radius is `radius`.
inline double corner_radius(const double radius) { return radius * (1. + PI * PI / (3. * PotFacets * PotFacets)); }

// The n at the place s of the line whose mean n is `n`: a circle is drawn with facets.
inline double faceted(const ThinThree &wall, const double s, const double n)
{
    if (wall.radius <= 0.)
        return n;
    const double facet{2. * PI / PotFacets}, turn{s / wall.radius};
    const double within{turn - facet * std::floor(turn / facet)};
    return wall.radius - corner_radius(wall.radius - n) * std::cos(facet / 2.) / std::cos(within - facet / 2.);
}

// A piece of a path in the wall's coordinates: s mm along E (on over the laps), n mm from the middle of E towards the
// hole, z mm over the floor.
struct InsideMove
{
    double s0, s1, n0, n1, z0, z1;
    double t0{0.}, t1{0.};            // the slicer's wall coordinate
    std::array<double, 2> meant{};    // mm3 of layer n and of layer n+1, without the extra plastic
    std::array<double, 2> brought{};  // with it
    double low_m{0.};                 // of meant[1], by passes 1 and 2 of a join: that of M's lower half
    std::size_t line{1};              // 0: E, 1: M, 2: H
    int tag{0};                       // 1, 2: passes 1 and 2 of a join
};

struct InsideLayer
{
    std::vector<InsideMove> moves; // in print order
    Slic3r::GCode::Routes::CrossingSpan span;
    double seam{0.};  // s of the slicer's wall coordinate 0: where the link onto E ends
    double onto{0.};  // the link onto E, in the wall coordinate
    double lap_t{0.}; // one lap in the wall coordinate
    double lap_s{0.}; // one lap in s
    double b_t{0.};   // the wall coordinate of B, where M high begins to narrow
    double s_of(const double t) const { return seam + t * lap_s / lap_t; }
    double mm_of_m(const ThinThree &wall) const // mm of M per mm of s
    {
        return wall.radius > 0. ? (wall.radius - wall.wall().n(1)) / wall.radius : 1.;
    }
};

// The part of a move between two shares of its way.
inline InsideMove part_of(const InsideMove &move, const double from, const double to)
{
    const auto at = [](const double a, const double b, const double f) { return a + (b - a) * f; };
    InsideMove result{move};
    result.s0 = at(move.s0, move.s1, from), result.s1 = at(move.s0, move.s1, to);
    result.n0 = at(move.n0, move.n1, from), result.n1 = at(move.n0, move.n1, to);
    result.z0 = at(move.z0, move.z1, from), result.z1 = at(move.z0, move.z1, to);
    result.t0 = at(move.t0, move.t1, from), result.t1 = at(move.t0, move.t1, to);
    for (std::size_t layer = 0; layer < 2; ++layer)
        result.meant[layer] *= to - from, result.brought[layer] *= to - from;
    result.low_m *= to - from;
    return result;
}

// Before and from the wall coordinate `t`.
inline std::pair<std::vector<InsideMove>, std::vector<InsideMove>> split_at(const std::vector<InsideMove> &moves,
    const double t)
{
    std::pair<std::vector<InsideMove>, std::vector<InsideMove>> result;
    for (const InsideMove &move : moves) {
        if (move.t1 <= t + 1e-9)
            result.first.push_back(move);
        else if (move.t0 >= t - 1e-9)
            result.second.push_back(move);
        else {
            const double share{(t - move.t0) / (move.t1 - move.t0)};
            result.first.push_back(part_of(move, 0., share));
            result.second.push_back(part_of(move, share, 1.));
        }
    }
    return result;
}

// Before the first place s of the path and from it on; the path goes forwards there.
inline std::pair<std::vector<InsideMove>, std::vector<InsideMove>> split_at_s(const std::vector<InsideMove> &moves,
    const double s)
{
    std::pair<std::vector<InsideMove>, std::vector<InsideMove>> result;
    std::size_t i{0};
    for (; i < moves.size() && moves[i].s1 <= s + 1e-9; ++i)
        result.first.push_back(moves[i]);
    if (i < moves.size() && moves[i].s0 < s - 1e-9) {
        const double share{(s - moves[i].s0) / (moves[i].s1 - moves[i].s0)};
        result.first.push_back(part_of(moves[i], 0., share));
        result.second.push_back(part_of(moves[i], share, 1.));
        ++i;
    }
    result.second.insert(result.second.end(), moves.begin() + std::ptrdiff_t(i), moves.end());
    return result;
}

inline std::vector<Slic3r::GCode::Routes::LoopLine> loops_of(const ThinThree &wall)
{
    using Slic3r::Vec2d;
    const Wall lines{wall.wall()};
    std::vector<Routes::LoopLine> loops(3); // innermost first
    for (std::size_t i = 0; i < 3; ++i) {
        const Slic3r::ExtrusionAttributes attributes{
            i == 1 ? Slic3r::ExtrusionRole::Perimeter : Slic3r::ExtrusionRole::ExternalPerimeter,
            Slic3r::ExtrusionFlow{wall.layer * wall.spacing(i), float(wall.width(i)), float(wall.layer)}};
        std::vector<Vec2d> points;
        if (wall.radius > 0.) {
            const double r{corner_radius(wall.radius - lines.n(i))};
            for (int k = 0; k <= PotFacets; ++k) {
                const double turn{2. * PI * (k % PotFacets) / PotFacets};
                points.push_back({r * std::sin(turn), -r * std::cos(turn)});
            }
        } else {
            const double half{InsideHalfSide}, low{lines.n(i) - InsideHalfSide};
            points = {{0., low}, {half, low}, {half, low + 2. * half}, {-half, low + 2. * half}, {-half, low},
                {0., low}};
        }
        loops[2 - i] = Routes::make_loop_line(points,
            std::vector<Slic3r::ExtrusionAttributes>(points.size() - 1, attributes));
    }
    return loops;
}

// The slicer's plan of the wall in the order 'crossing' and what it is made from.
struct InsidePlanned
{
    std::vector<Slic3r::GCode::Routes::LoopLine> loops; // innermost first
    Slic3r::GCode::Routes::Shape shape;
    Slic3r::GCode::Routes::Plan plan;
    Slic3r::GCode::Routes::CrossingSpan span;
    std::vector<double> lengths;
};

inline InsidePlanned inside_planned(const ThinThree &wall)
{
    InsidePlanned result;
    result.loops = loops_of(wall);
    Routes::Request request{{}, 0.,
        {wall.link, wall.link * Routes::DefaultOverlapPercent / 100., Routes::DefaultRampLength, 0., wall.steepness}};
    for (const Routes::LoopLine &loop : result.loops)
        request.lengths.push_back(loop.arc.back());
    request.thin = Routes::ThinWall{};
    const auto section = [&](const std::size_t line) { return wall.layer * wall.spacing(line); };
    const std::optional<Routes::CrossingSpan> span{Routes::crossing_span(
        {section(0), section(1), section(2), wall.spacing(0), wall.spacing(1), wall.spacing(2), wall.outer, wall.layer,
            Routes::NozzleFlatDiameter},
        request.shape, Routes::DefaultJointFlowPercent / 100.)};
    if (!span)
        throw std::logic_error("no crossing span");
    const Routes::CrossingPlan planned{Routes::half_height_crossing(request, *span)};
    if (!planned.plan)
        throw std::logic_error("no crossing plan");
    result.shape = request.shape;
    result.plan = *planned.plan;
    result.span = *span;
    result.lengths = request.lengths;
    return result;
}

// What is known of a layer whose seam, the slicer's wall coordinate 0, is at `seam` mm of s.
inline InsideLayer inside_layer(const ThinThree &wall, const InsidePlanned &planned, const double seam)
{
    InsideLayer result;
    result.span = planned.span;
    result.seam = seam;
    result.lap_t = planned.lengths.back();
    result.lap_s = wall.radius > 0. ? 2. * PI * wall.radius : result.lap_t;
    result.onto = Routes::on_external(wall.link, result.lap_t, planned.lengths[1], planned.lengths[2]);
    result.b_t = planned.plan.crossing->place +
        Routes::on_external(2. * planned.lengths[1] + planned.span.x0, result.lap_t, planned.lengths[1],
            planned.lengths[1]);
    return result;
}

// The samples of a path in the wall's coordinates, what lies off the modelled side left out. `meant`: the same path
// without any extra plastic.
inline std::vector<InsideMove> moves_of(const ThinThree &wall, const std::vector<Routes::Sample> &samples,
    const std::vector<Routes::Sample> &meant, const InsideLayer &of, const int layer)
{
    using Slic3r::Vec2d;
    // {s on the first lap, n}, or nothing off the side of the wall which is modelled: of a square, its lower one. The
    // path gives a long straight stretch as one piece, from corner to corner.
    const auto on_wall = [&](const Vec2d &point) -> std::optional<std::pair<double, double>> {
        const std::pair<double, double> at{wall.radius > 0. ?
                std::pair{wall.radius * std::atan2(point.x(), -point.y()), wall.radius - point.norm()} :
                std::pair{point.x(), point.y() + InsideHalfSide}};
        if (at.second < -2. || at.second > 4.)
            return std::nullopt;
        return at;
    };
    std::vector<InsideMove> moves;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Routes::Sample &from{samples[i - 1]}, &to{samples[i]};
        if ((to.point - meant[i].point).norm() > 1e-9)
            throw std::logic_error("the path without extra plastic is another one");
        const auto a{on_wall(from.point)}, b{on_wall(to.point)};
        if (!a || !b)
            continue;
        // On the lap on which the wall coordinate says the path is.
        const auto unrolled = [&](const double s, const double t) {
            return s + of.lap_s * std::round((of.s_of(t) - s) / of.lap_s);
        };
        InsideMove move{unrolled(a->first, from.t), unrolled(b->first, to.t), a->second, b->second,
            (layer + from.z) * wall.layer, (layer + to.z) * wall.layer, from.t, to.t};
        const double length{(to.point - from.point).norm()};
        move.meant[std::size_t(layer)] = meant[i].section * length;
        move.brought[std::size_t(layer)] = to.section * length;
        move.line = 2 - to.loop;
        moves.push_back(move);
    }
    return moves;
}

// The path without extra plastic, sample for sample of `built`, where the two paths are not sample for sample the same:
// each sample gets the plastic which `meant` lays over its segment.
inline std::vector<Routes::Sample> meant_along(const std::vector<Routes::Sample> &built,
    const std::vector<Routes::Sample> &meant)
{
    using Slic3r::Vec2d;
    std::vector<double> at{0.}, volume{0.}; // mm along `meant` and mm3 up to there
    for (std::size_t i = 1; i < meant.size(); ++i) {
        const double length{(meant[i].point - meant[i - 1].point).norm()};
        at.push_back(at.back() + length);
        volume.push_back(volume.back() + meant[i].section * length);
    }
    const auto volume_at = [&](const double s) {
        const std::size_t j{std::size_t(std::clamp<std::ptrdiff_t>(
            std::upper_bound(at.begin(), at.end(), s) - at.begin(), 1, std::ptrdiff_t(at.size()) - 1))};
        const double u{at[j] > at[j - 1] ? std::clamp((s - at[j - 1]) / (at[j] - at[j - 1]), 0., 1.) : 1.};
        return volume[j - 1] + u * (volume[j] - volume[j - 1]);
    };
    std::vector<Routes::Sample> result{built};
    std::size_t near{1};
    double before{0.}; // mm along `meant` of the sample before
    for (std::size_t i = 1; i < built.size(); ++i) {
        const Vec2d &point{built[i].point};
        const double length{(point - built[i - 1].point).norm()};
        double best{1e9}, found{before};
        for (std::size_t j = near; j < meant.size() && at[j - 1] <= before + 2. * length + 0.5; ++j) {
            const Vec2d way{meant[j].point - meant[j - 1].point};
            const double u{way.squaredNorm() > 0. ?
                    std::clamp((point - meant[j - 1].point).dot(way) / way.squaredNorm(), 0., 1.) :
                    0.};
            if (const double distance{(meant[j - 1].point + way * u - point).norm()}; distance < best - 1e-9)
                best = distance, found = at[j - 1] + u * way.norm(), near = j;
        }
        if (best > 0.01)
            throw std::logic_error("the path without extra plastic is another one");
        found = std::max(found, before);
        result[i].section = length > 0. ? (volume_at(found) - volume_at(before)) / length : 0.;
        before = found;
    }
    return result;
}

// The slicer's path of one layer of the wall, its seam at `seam` mm of s. Built twice: as the slicer lays it and
// without any extra plastic, which moves nothing but may merge short pieces otherwise.
inline InsideLayer product_layer(const ThinThree &wall, const double seam, const int layer)
{
    const InsidePlanned planned{inside_planned(wall)};
    InsideLayer result{inside_layer(wall, planned, seam)};
    const double seam_arc{seam * result.lap_t / result.lap_s};

    Routes::Refusal refusal{Routes::Refusal::None};
    std::size_t failed_link{0};
    const std::optional<Routes::Built> built{
        Routes::build(planned.loops, planned.plan, planned.shape, seam_arc, &refusal, {}, &failed_link)};
    Routes::Shape bare{planned.shape};
    bare.tuning.joint_extra = bare.tuning.last_step_extra = bare.tuning.last_step_behind_extra =
        bare.tuning.crossing_extra = 0.;
    const std::optional<Routes::Built> meant{Routes::build(planned.loops, planned.plan, bare, seam_arc)};
    if (!built || !meant)
        throw std::logic_error("the path cannot be built, refusal " + std::to_string(int(refusal)) + ", link " +
            std::to_string(failed_link));
    bool same{built->samples.size() == meant->samples.size()};
    for (std::size_t i = 0; same && i < built->samples.size(); ++i)
        same = (built->samples[i].point - meant->samples[i].point).norm() <= 1e-9;
    result.moves = moves_of(wall, built->samples, same ? meant->samples : meant_along(built->samples, meant->samples),
        result, layer);
    return result;
}

// The path with its layer's end, B, on the first lap: a layer goes round some laps before it ends, and on a closed wall
// a place is the same a lap on.
inline InsideLayer end_on_first_lap(InsideLayer layer)
{
    const double b{split_at(layer.moves, layer.b_t).second.front().s0};
    const double back{layer.lap_s * std::floor(b / layer.lap_s + 0.5)};
    for (InsideMove &move : layer.moves)
        move.s0 -= back, move.s1 -= back;
    return layer;
}

// A window of a path for the bead model, from `from` to `to` mm of s: what of it lies there and 3.2 mm beside it, in
// print order, a new pass wherever the path comes back. The read parts are s = 0 to to - from of the Built.
struct InsideWindow
{
    Built built;
    std::vector<unsigned> tags; // of each pass, a bit for each tag it holds
    double from{0.}, to{0.};
};

// `aside`: mm by which the lines of layer n+1 are read beside their places.
inline InsideWindow inside_window(const ThinThree &wall, const std::vector<InsideMove> &path, const double lap_s,
    const double from, const double to, const double aside = 0.)
{
    constexpr double Before{3.2};
    const Wall lines{wall.wall()};
    const double length{to - from}, h{wall.layer};
    InsideWindow window;
    window.from = from, window.to = to;
    Built &built{window.built};
    built.layer = h;
    built.frame = Frame{0., wall.radius};
    built.origin = wall.radius > 0. ? length / 2. : 0.;
    built.stretch = length;
    built.align = -lines.widths[0] / 2.;
    built.region = {-4.5, length + 4.5, -lines.widths[0] / 2. - 0.9, lines.n(2) + lines.widths[2] / 2. + 0.9};
    built.line_extra.assign(3, 0.);
    for (std::size_t line = 0; line < 3; ++line)
        for (const int layer : {0, 1}) {
            built.reads.push_back({line, layer, 0., length, 3, layer == 1 ? aside : 0.});
            if (line != 1)
                built.faces.push_back({line, line == 0 ? -1 : 1, layer, 0., length, layer == 1 ? aside : 0.});
        }

    const Frame &frame{built.frame};
    std::optional<std::array<double, 3>> last; // {s, n, z} where the last pass ends
    for (const InsideMove &raw : path) {
        InsideMove move{raw};
        const double laps{std::round(((move.s0 + move.s1) / 2. - (from + to) / 2.) / lap_s)};
        move.s0 -= laps * lap_s, move.s1 -= laps * lap_s;
        const double low{from - Before}, high{to + Before};
        double first{0.}, second{1.};
        if (std::abs(move.s1 - move.s0) > 1e-9) {
            const double a{(low - move.s0) / (move.s1 - move.s0)}, b{(high - move.s0) / (move.s1 - move.s0)};
            first = std::max(first, std::min(a, b)), second = std::min(second, std::max(a, b));
        } else if (move.s0 < low || move.s0 > high)
            continue;
        if (second - first <= 1e-9)
            continue;
        if (first > 0. || second < 1.)
            move = part_of(move, first, second);
        const bool goes_on{last && std::abs((*last)[0] - move.s0) <= 2e-3 && std::abs((*last)[1] - move.n0) <= 2e-3 &&
            std::abs((*last)[2] - move.z0) <= 1e-4};
        Place a{frame.to_plan(move.s0 - from - built.origin, move.n0)};
        const Place b{frame.to_plan(move.s1 - from - built.origin, move.n1)};
        // What goes on starts exactly where it was: a step of a thousandth across would be a turn.
        if (goes_on)
            a = {built.passes.back().nodes.back().x, built.passes.back().nodes.back().y};
        const double run{std::hypot(b.x - a.x, b.y - a.y)};
        if (run <= 1e-9)
            continue;
        const double volume{move.brought[0] + move.brought[1]};
        if (!goes_on) {
            built.passes.push_back({{}, h});
            window.tags.push_back(0);
        }
        Pass &pass{built.passes.back()};
        pass.nodes.push_back({a.x, a.y, move.z0, volume / run});
        pass.nodes.push_back({b.x, b.y, move.z1, volume / run});
        window.tags.back() |= 1u << move.tag;
        last = std::array<double, 3>{move.s1, move.n1, move.z1};

        const double begin{std::min(move.s0, move.s1) - from};
        const double end{std::max(std::max(move.s0, move.s1) - from, begin + 1e-6)};
        const double inside{std::max(0., std::min(end, length) - std::max(begin, 0.)) / (end - begin)};
        for (const int layer : {0, 1}) {
            if (move.brought[std::size_t(layer)] == 0.)
                continue;
            built.amounts.push_back({begin, end, move.line, layer, move.meant[std::size_t(layer)],
                move.brought[std::size_t(layer)]});
            built.stretch_meant += inside * move.meant[std::size_t(layer)];
            built.stretch_brought += inside * move.brought[std::size_t(layer)];
        }
    }
    return window;
}

// The extra plastic of each line over one layer, the larger of the two, mm3.
inline std::vector<double> line_extra_of(const std::vector<InsideMove> &path)
{
    std::array<std::array<double, 2>, 3> extra{};
    for (const InsideMove &move : path)
        for (std::size_t layer = 0; layer < 2; ++layer)
            extra[move.line][layer] += move.brought[layer] - move.meant[layer];
    std::vector<double> result;
    for (const std::array<double, 2> &line : extra)
        result.push_back(std::max(line[0], line[1]));
    return result;
}

// ---- The layer change in one move (plan rev 2; rev 3 keeps form G of it, and form O further down) ----
//
// B: the end of layer n's M high begins to narrow. P: where it ends today. S: the first plastic of layer n+1 today, the
// gap behind P. T: its seam, where the link onto E ends. Layer n stops at B; pass 1, the climb, goes on from there with
// the plastic of layer n's end and half of the low half of M, and pass 2, the low lap coming by one lap later, brings
// the rest and takes the link onto E. A: pass 1 goes from the middle of M straight onto its strip on H's side. B: it
// ends layer n as today, towards E, and goes across behind P. Films: the two passes one over the other, as plan rev 0
// had them, which the thickness check must refuse. G, of rev 3, at a gap of 0 alone: the two shares of the films, the
// climb going on to half a layer behind the end.
enum class ClimbForm { A, B, Films, G };

inline const char *name_of(const ClimbForm form)
{
    return form == ClimbForm::A ? "A" : form == ClimbForm::B ? "B" : form == ClimbForm::G ? "G" : "films";
}

struct InsideClimb
{
    ClimbForm form{ClimbForm::B};
    double gap{8.7};    // mm of s from P to S
    double plastic{1.}; // of passes 1 and 2; other than 1 their extra plastic is left out
    double aside{0.};   // mm by which layer n+1 lies beside layer n, towards the hole
    bool low_only{false}; // M's low half of layer n+1 alone lies so far beside its place
};

struct InsidePrint
{
    std::vector<InsideMove> moves; // in print order
    double b{0.}, p{0.}, s{0.}, t{0.}, lap_s{0.};
    double p2{0.};       // form B: where the way across behind P ends; else P
    double thin{0.};     // mm of s on which the climb is less than 0.07 mm over layer n
    double rise{0.};     // the steepest mm of z per mm of s of the climb
    // Per mm from B to T: the low half of M which passes 1 and 2 bring over what it needs, the least and the most.
    double share_low{1e9}, share_high{0.};
    // Form O: the plastic of the one bead from B to P, in half lines of M, the least and the most.
    double flow_low{1e9}, flow_high{0.};
};

// The thinnest a steady stretch may be, mm: 'min_layer_height' as the owner has it saved.
constexpr double InsideThinnest{0.07};

// The way across of the end of the crossing order runs behind its plastic, with its own constants: u the plastic has
// reached, result the u the place has reached.
inline double inside_behind(const ThinThree &wall, const double u, const double way = 0.)
{
    return detail::behind(u, Routes::CrossingBackLag, (wall.spacing(1) + wall.spacing(2)) / 2.,
        way > 0. ? way : wall.link + Routes::CrossingBackExtra);
}

inline InsidePrint build_inside(const ThinThree &wall, const InsideClimb &climb)
{
    const Wall lines{wall.wall()};
    const double h{wall.layer}, n_m{lines.n(1)}, width_m{lines.widths[1]};
    const double half{h * width_m / 2.}; // mm2 of M's low half per mm of M
    const auto rounded = [&](const double u) { return Routes::sigmoid(u, wall.steepness); };

    // Today's parts, from the slicer.
    const InsideLayer below{end_on_first_lap(product_layer(wall, 0., 0))};
    const auto [kept, tail]{split_at(below.moves, below.b_t)};
    if (tail.empty())
        throw std::logic_error("layer n has no end");
    for (const InsideMove &move : tail)
        if (move.line != 1)
            throw std::logic_error("layer n's end is not on M");
    const double mm_m{below.mm_of_m(wall)};
    InsidePrint result;
    result.lap_s = below.lap_s;
    result.b = tail.front().s0;
    result.p = tail.back().s1;
    result.s = result.p + climb.gap / mm_m;
    const double onto_s{below.onto * below.lap_s / below.lap_t};
    result.t = result.s + onto_s;
    const InsideLayer above{product_layer(wall, result.t, 1)};
    const auto [start_bead, rest]{split_at(above.moves, 0.)};
    if (std::abs(rest.front().s0 - result.t) > 0.02)
        throw std::logic_error("layer n+1 does not start at its seam");
    const auto [first_lap, later]{split_at_s(rest, result.b + above.lap_s)};
    const auto [replaced, ramp_on]{split_at(later, above.lap_t)};
    const auto [lap_piece, link]{split_at(replaced, above.lap_t - above.onto)};

    // The amount of layer n's end up to s, without and with its extra plastic.
    const auto end_of = [&tail = tail](const double s) {
        std::array<double, 2> amount{};
        for (const InsideMove &move : tail) {
            const double share{move.s1 - move.s0 > 1e-9 ? std::clamp((s - move.s0) / (move.s1 - move.s0), 0., 1.) :
                                                           s >= move.s1 ? 1. : 0.};
            amount[0] += share * move.meant[0], amount[1] += share * move.brought[0];
        }
        return amount;
    };

    const double b{result.b}, p{result.p}, s0{result.s}, t{result.t}, across{p - b};
    result.p2 = climb.form == ClimbForm::B ? p + (wall.link + Routes::CrossingBackExtra) / mm_m : p;
    if (result.p2 > s0 + 1e-9)
        throw std::logic_error("the gap is too short for this form");
    const bool films{climb.form == ClimbForm::Films}, behind{climb.form == ClimbForm::G};
    const bool middle_line{films || behind}; // neither pass leaves M's middle
    // The climb's height over layer n's top and its place beside M's middle, towards the hole.
    const auto height_1 = [&](const double s) {
        const double top{middle_line ? 0.25 : 0.5};
        if (s <= p)
            return top * rounded((s - b) / across);
        return behind && s > s0 ? 0.25 + 0.25 * rounded((s - s0) / onto_s) : top;
    };
    const auto place_1 = [&](const double s) {
        if (middle_line)
            return 0.;
        const double strip{width_m / 4.};
        if (s > s0)
            return strip * (1. - rounded((s - s0) / onto_s));
        if (climb.form == ClimbForm::A)
            return s <= p ? strip * rounded(inside_behind(wall, (s - b) / across)) : strip;
        if (s <= p)
            return -width_m / 2. * rounded(inside_behind(wall, (s - b) / across));
        if (s <= result.p2)
            return -width_m / 2. + (width_m / 2. + strip) * rounded(inside_behind(wall, (s - p) / (result.p2 - p)));
        return strip;
    };
    // Its plastic, in shares of M's low half, that of layer n's end aside.
    const auto share_1 = [&](const double s) {
        return s <= p ? 0.5 * rounded((s - b) / across) : s <= s0 ? 0.5 : 0.5 + 0.5 * rounded((s - s0) / onto_s);
    };
    const auto place_2 = [&](const double s) {
        return middle_line ? 0. : -width_m / 4. * (s <= p ? rounded(inside_behind(wall, (s - b) / across)) : 1.);
    };
    const auto share_2 = [&](const double s) { return s <= p ? 1. - 0.5 * rounded((s - b) / across) : 0.5; };

    // Pieces of 0.02 mm between the places at which something changes.
    const auto pieces = [](const std::vector<double> &places) {
        std::vector<std::pair<double, double>> found;
        for (std::size_t i = 1; i < places.size(); ++i) {
            const int count{int(std::ceil((places[i] - places[i - 1]) / 0.02 - 1e-9))};
            for (int k = 0; k < count; ++k)
                found.push_back({places[i - 1] + (places[i] - places[i - 1]) * k / count,
                    places[i - 1] + (places[i] - places[i - 1]) * (k + 1) / count});
        }
        return found;
    };
    // The places move while the pass goes across: there it has the extra plastic of a link.
    const auto reserve = [&](const bool moves) { return climb.plastic == 1. && moves ? Routes::JointReserve : 0.; };
    const auto laid = [&](const double a, const double c, const double n_a, const double n_c, const double z_a,
                          const double z_c, const int tag) {
        InsideMove move{a, c, n_a, n_c, z_a, z_c};
        move.line = 1;
        move.tag = tag;
        return move;
    };

    std::vector<InsideMove> moves{kept};
    std::vector<double> places_1{b, p};
    if (climb.form == ClimbForm::B)
        places_1.push_back(result.p2);
    if (s0 > places_1.back() + 1e-9)
        places_1.push_back(s0);
    places_1.push_back(t);
    for (const auto &[a, c] : pieces(places_1)) {
        const double middle{(a + c) / 2.};
        // Over to where M of layer n+1 lies as the climb rises.
        const auto beside = [&](const double s) { return climb.aside * (s <= p ? rounded((s - b) / across) : 1.); };
        InsideMove move{laid(a, c, faceted(wall, a, n_m + place_1(a) + beside(a)),
            faceted(wall, c, n_m + place_1(c) + beside(c)), h + h * height_1(a), h + h * height_1(c), 1)};
        const double own{share_1(middle) * half * mm_m * (c - a)};
        move.meant[1] = own;
        move.low_m = own;
        move.brought[1] = climb.plastic * own *
            (1. + reserve(!films && (middle < result.p2 || middle > s0)));
        if (middle < p) {
            const auto from{end_of(a)}, to{end_of(c)};
            move.meant[0] = to[0] - from[0];
            move.brought[0] = climb.plastic == 1. ? to[1] - from[1] : climb.plastic * move.meant[0];
        }
        moves.push_back(move);
    }
    // Today's low lap, moved aside with its layer. 'low_only': M's low lap alone, the rest of the layer in its place.
    const auto moved = [&climb](InsideMove move, const bool low_lap) {
        if (low_lap || !climb.low_only)
            move.n0 += climb.aside, move.n1 += climb.aside;
        return move;
    };
    for (const InsideMove &move : first_lap)
        moves.push_back(moved(move, move.line == 1));
    // Today's second lap from B to S, the whole of M's low half, is what pass 2 takes the place of.
    double replaced_lap{0.};
    for (const InsideMove &move : lap_piece)
        replaced_lap += move.meant[1];
    if (std::abs(replaced_lap / (half * mm_m * (s0 - b)) - 1.) > 0.02)
        throw std::logic_error("the second lap is cut at the wrong place");
    std::vector<double> places_2{b, p};
    if (s0 > p + 1e-9)
        places_2.push_back(s0);
    for (const auto &[a, c] : pieces(places_2)) {
        const double middle{(a + c) / 2.};
        // It goes on from the low lap, which lies where M of layer n+1 does.
        const double from{a + above.lap_s}, to{c + above.lap_s};
        InsideMove move{laid(from, to, faceted(wall, from, n_m + place_2(a) + climb.aside),
            faceted(wall, to, n_m + place_2(c) + climb.aside), h + h / 2., h + h / 2., 2)};
        const double own{share_2(middle) * half * mm_m * (c - a)};
        move.meant[1] = own;
        move.low_m = own;
        move.brought[1] = climb.plastic * own * (1. + reserve(!middle_line && middle < p));
        moves.push_back(move);
    }
    // The link onto E from S to T: today's, from the strip instead of the middle, and half of M's share.
    for (const InsideMove &today : link) {
        InsideMove move{today};
        const double u{((today.t0 + today.t1) / 2. - (above.lap_t - above.onto)) / above.onto};
        const double left{1. - rounded(u)}; // of M's low half which today's link lays
        const double run{std::hypot(today.s1 - today.s0, today.n1 - today.n0)};
        const double meant_e{std::max(0., today.meant[1] - left * half * run)};
        const double own{0.5 * left * half * mm_m * std::abs(today.s1 - today.s0)};
        // Today's way to E, begun a quarter of M beside its middle.
        const auto place = [&](const double n) {
            const double done{std::clamp((n_m - n) / n_m, 0., 1.)};
            return n + (climb.aside - (middle_line ? 0. : width_m / 4.)) * (1. - done) +
                (climb.low_only ? 0. : climb.aside * done);
        };
        move.n0 = place(today.n0), move.n1 = place(today.n1);
        move.meant[1] = meant_e + own;
        move.low_m = own;
        move.brought[1] = climb.plastic == 1. && today.meant[1] > 0. ?
            move.meant[1] * today.brought[1] / today.meant[1] :
            climb.plastic * move.meant[1];
        move.tag = 2;
        moves.push_back(move);
    }
    for (const InsideMove &move : ramp_on)
        moves.push_back(moved(move, false));
    result.moves = std::move(moves);

    // The climb's own account: what is thinner than the least, its steepest rise, and the two shares of M.
    for (const auto &[a, c] : pieces(places_1)) {
        const double z_a{h * height_1(a)}, z_c{h * height_1(c)};
        if ((z_a + z_c) / 2. + EPSILON < InsideThinnest)
            result.thin += (c - a) * mm_m;
        result.rise = std::max(result.rise, (z_c - z_a) / ((c - a) * mm_m));
    }
    for (double a = b; a < t - 1e-6; a += 1.) {
        const double c{std::min(t, a + 1.)};
        double low{0.};
        for (const InsideMove &move : result.moves) {
            if (move.tag == 0 || move.low_m == 0.)
                continue;
            const double laps{std::floor(((move.s0 + move.s1) / 2. - b) / above.lap_s + 1e-9)};
            const double from{std::min(move.s0, move.s1) - laps * above.lap_s};
            const double to{std::max(move.s0, move.s1) - laps * above.lap_s};
            if (to - from > 1e-12)
                low += move.low_m * std::max(0., std::min(to, c) - std::max(from, a)) / (to - from);
        }
        const double share{low / (half * mm_m * (c - a))};
        result.share_low = std::min(result.share_low, share);
        result.share_high = std::max(result.share_high, share);
    }
    return result;
}

// ---- Form O of plan rev 3, "over the end" ----
//
// The next layer starts where the one below ends: its start bead lies on the end, Plan::start in the middle of B to P,
// and the two are one bead which climbs half a layer over S to T. All plastic is today's: the end of layer n, the start
// bead of layer n+1 and, from T to P, its low lap; one lap later the link from M onto E, untouched.

// The plastic of layer `layer` which `moves`, going forwards along s, have laid before s: {meant, brought}.
inline std::array<double, 2> laid_before(const std::vector<InsideMove> &moves, const std::size_t layer, const double s)
{
    std::array<double, 2> result{};
    for (const InsideMove &move : moves) {
        const double share{move.s1 - move.s0 > 1e-9 ? std::clamp((s - move.s0) / (move.s1 - move.s0), 0., 1.) :
                                                       s >= move.s1 ? 1. : 0.};
        result[0] += share * move.meant[layer], result[1] += share * move.brought[layer];
    }
    return result;
}

// A move's mm of M over the mm of its way: the slicer's plastic is per mm of that way, which goes across, and on a round
// wall runs on its own radius.
inline double along_wall(const InsideMove &move, const ThinThree &wall, const double mm_m)
{
    const double radius{wall.radius > 0. ? 1. - (move.n0 + move.n1) / 2. / wall.radius : 1.};
    const double way{std::hypot((move.s1 - move.s0) * radius, move.n1 - move.n0)};
    return way > 0. ? std::abs(move.s1 - move.s0) * mm_m / way : 1.;
}

// One quantity of form O moved, to find what controls its bump.
struct OverProbe
{
    double towards_h{0.};      // mm the bead lies beside M's middle towards the hole, from 1 mm after B to 1 mm before P
    double bead{1.};           // factor on the plastic of pass 1
    double late{0.};           // mm of M by which the start lies behind its place on the end
    bool link_straight{false}; // the link of pass 2 lays its plastic per mm of wall, not of its slanted way
};

// `towards_e`: the bead goes half a line towards E and back instead of staying on M's middle. `plastic`: of both passes
// of the climb; other than 1 their extra plastic is left out. The start bead is the slicer's, which comes in from the
// side; here it lies straight on M, so it has its plastic per mm of wall: then the two passes are one low half.
inline InsidePrint build_over(const ThinThree &wall, const bool towards_e, const double plastic = 1.,
    const OverProbe &probe = {})
{
    const Wall lines{wall.wall()};
    const double h{wall.layer}, n_m{lines.n(1)}, width_m{lines.widths[1]};
    const double half{h * width_m / 2.};
    const auto rounded = [&](const double u) { return Routes::sigmoid(u, wall.steepness); };

    const InsideLayer below{end_on_first_lap(product_layer(wall, 0., 0))};
    const auto [kept, tail]{split_at(below.moves, below.b_t)};
    const double mm_m{below.mm_of_m(wall)};
    InsidePrint result;
    result.lap_s = below.lap_s;
    result.b = tail.front().s0;
    result.p = tail.back().s1;
    const double onto_s{below.onto * below.lap_s / below.lap_t};
    const double b{result.b}, p{result.p}, middle_of_end{(b + p) / 2.};
    const double t{middle_of_end + probe.late / mm_m + onto_s / 2.}, s0{t - onto_s};
    result.s = s0, result.t = t, result.p2 = p;
    const InsideLayer above{product_layer(wall, t, 1)};
    const auto [start, rest]{split_at(above.moves, 0.)};
    if (std::abs(rest.front().s0 - t) > 0.02 || s0 < b || t > p)
        throw std::logic_error("the start bead does not lie on the end");
    const auto [on_end, on]{split_at_s(rest, p)};
    for (const std::vector<InsideMove> *merged : {&tail, &start, &on_end})
        for (const InsideMove &move : *merged)
            if (move.line != 1)
                throw std::logic_error("the one bead is not on M");

    std::vector<InsideMove> straight{start};
    for (InsideMove &move : straight) {
        const double share{along_wall(move, wall, mm_m)};
        move.meant[1] *= share, move.brought[1] *= share;
    }

    const auto height = [&](const double s) { return 0.5 * rounded((s - s0) / onto_s); };
    const auto beside = [&](const double s) {
        const double u{std::clamp(std::min(s - b, p - s) * mm_m, 0., 1.)};
        return probe.towards_h * u * u * (3. - 2. * u);
    };
    // Half a line towards E at the middle of the end and back, the place behind the plastic as at the end today.
    const auto place = [&](const double s) {
        if (!towards_e)
            return 0.;
        const double half_way{(p - b) / 2.}, length{half_way * mm_m};
        const double way{s <= middle_of_end ?
                rounded(inside_behind(wall, (s - b) / half_way, length)) :
                1. - rounded(inside_behind(wall, (s - middle_of_end) / half_way, length))};
        return -width_m / 2. * way;
    };
    std::vector<InsideMove> moves{kept};
    const std::vector<double> places{b, s0, middle_of_end, t, p};
    for (std::size_t i = 1; i < places.size(); ++i) {
        const int count{int(std::ceil((places[i] - places[i - 1]) / 0.02 - 1e-9))};
        for (int k = 0; k < count; ++k) {
            const double a{places[i - 1] + (places[i] - places[i - 1]) * k / count};
            const double c{places[i - 1] + (places[i] - places[i - 1]) * (k + 1) / count};
            InsideMove move{a, c, faceted(wall, a, n_m + place(a) + beside(a)),
                faceted(wall, c, n_m + place(c) + beside(c)),
                h + h * height(a), h + h * height(c)};
            move.tag = 1;
            const auto end_from{laid_before(tail, 0, a)}, end_to{laid_before(tail, 0, c)};
            const auto start_from{laid_before(straight, 1, a)}, start_to{laid_before(straight, 1, c)};
            const auto lap_from{laid_before(on_end, 1, a)}, lap_to{laid_before(on_end, 1, c)};
            move.meant = {end_to[0] - end_from[0], start_to[0] - start_from[0] + lap_to[0] - lap_from[0]};
            move.brought = {end_to[1] - end_from[1], start_to[1] - start_from[1] + lap_to[1] - lap_from[1]};
            if (plastic != 1.)
                move.brought = {plastic * move.meant[0], plastic * move.meant[1]};
            move.brought = {probe.bead * move.brought[0], probe.bead * move.brought[1]};
            move.low_m = move.meant[1];
            const double flow{(move.meant[0] + move.meant[1]) / (half * mm_m * (c - a))};
            result.flow_low = std::min(result.flow_low, flow);
            result.flow_high = std::max(result.flow_high, flow);
            if (h * (height(a) + height(c)) / 2. + EPSILON < InsideThinnest)
                result.thin += (c - a) * mm_m;
            result.rise = std::max(result.rise, h * (height(c) - height(a)) / ((c - a) * mm_m));
            moves.push_back(move);
        }
    }
    // The second visit from B to T: today's low lap and link, which bring what of M's low half the bead does not.
    for (InsideMove move : on) {
        const double from{move.s0 - above.lap_s}, to{move.s1 - above.lap_s};
        if (to > b + 1e-9 && from < t - 1e-9 && move.t1 <= above.lap_t + 1e-6) {
            move.tag = 2;
            const double u{((move.t0 + move.t1) / 2. - (above.lap_t - above.onto)) / above.onto};
            move.low_m = u <= 0. ? move.meant[1] : (1. - rounded(u)) * half * mm_m * (move.s1 - move.s0);
            if (plastic != 1.)
                move.brought = {plastic * move.meant[0], plastic * move.meant[1]};
            if (probe.link_straight && u > 0.) {
                const double share{along_wall(move, wall, mm_m)};
                move.meant[1] *= share, move.brought[1] *= share;
            }
        }
        moves.push_back(move);
    }
    result.moves = std::move(moves);

    for (double a = b; a < t - 1e-6; a += 1.) {
        const double c{std::min(t, a + 1.)};
        double low{0.};
        for (const InsideMove &move : result.moves) {
            if (move.tag == 0 || move.low_m == 0.)
                continue;
            const double laps{std::round(((move.s0 + move.s1) / 2. - (b + t) / 2.) / above.lap_s)};
            const double from{std::min(move.s0, move.s1) - laps * above.lap_s};
            const double to{std::max(move.s0, move.s1) - laps * above.lap_s};
            if (to - from > 1e-12)
                low += move.low_m * std::max(0., std::min(to, c) - std::max(from, a)) / (to - from);
        }
        const double share{low / (half * mm_m * (c - a))};
        result.share_low = std::min(result.share_low, share);
        result.share_high = std::max(result.share_high, share);
    }
    return result;
}

} // namespace RouteTest::A3d

#endif // arachne3d_joins_hpp_

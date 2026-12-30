#ifndef arachne3d_link_cases_hpp_
#define arachne3d_link_cases_hpp_

// New join cases, step SH-02 of docs/superpowers/plans/2026-12-29-arachne3d2-plan.md: the links of a path which walks
// finished lines, beside the joins of arachne3d_joins.hpp. Shared by Arachne 3D and Arachne3D2. The builder's types, the
// judgement and every limit are those of arachne3d_joins.hpp (judge()), the bead model is bead_model_3d.hpp.
//
//   L1  there and back: an inner lane is left, the face lapped, the lane taken up again
//         a  blunt, the nozzle moves over without plastic       b  blunt, the flow held on across
//         c  out on one stretch, back on another                d  crossing on one stretch
//   L2  one step one way between two closed laps, without plastic or with the flow held on
//   L3  L2 off a lane which begins with a climb's wedge
//   L4  spiral link of 3, 4 and 5 lanes
//   L5  turn of solid lanes at the wall
//   L6  infill link beside the innermost lane, and the place where three ways meet
//   L7  infill link along the border of two infills, no wall there
//   L8  a corner of 90 degrees inside a join
//   L9  from the end of an infill line up onto a lane of the next layer, at full height
//   L10 the tall inner bead          L11 the hop over finished lanes          L12 up and inward
//   L13 a turn where two infill lines cross
//   L14 a branch: an inner lane left and taken up again (blunt_case, no face in the step)
//   L15 a step between two infill lines which touch (blunt_case, no face)
//
// Coordinates, as there: `s` mm along the wall (x), `n` mm across (y). Layer n is 0 to h, layer n+1 h to 2h, all below 0
// is full. Lines are 0.42 apart (the pot's wide line 0.64), so that they fall on whole columns. What a link changes (its
// "stretch") runs from s = 0.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "arachne3d_joins.hpp"

namespace RouteTest::A3d::Links {

constexpr double H{0.15};     // mm, layer
constexpr double W{0.42};     // mm, spacing of a 0.45 line
constexpr double Full{W * H}; // mm3 per mm of such a line
constexpr double Half{W / 2.};
constexpr double Turn{3.14159265358979323846};
// Today's gap at the end of a loop: seam_gap_distance = 15 % of the 0.4 nozzle, as the owner's parts are saved.
constexpr double SeamGap{0.06};
// Today's overlap of infill and perimeter: infill_overlap = 15 %, about that share of one spacing.
constexpr double InfillOverlap{0.15 * W};

struct Case
{
    std::string id;   // L0 (a control), L1a ... L15, C (a climb), E14 (other widths)
    std::string name; // wall, form, length
    Join join;
    Built built;
    std::string key() const { return id + " " + name; }
};

// ------------------------------------------------------------------------------------------------------------------------
// Passes

using Of = std::function<double(double)>;

inline Of constant(const double value)
{
    return [value](double) { return value; };
}

inline double ramp(const double s, const double from, const double length)
{
    return std::clamp((s - from) / length, 0., 1.);
}

// A straight piece in plan at one height, its plastic per mm of its own length.
inline void straight(Pass &pass, const Place &a, const Place &b, const double z, const double section_a,
    const double section_b)
{
    pass.nodes.push_back({a.x, a.y, z, section_a});
    pass.nodes.push_back({b.x, b.y, z, section_b});
}
inline void straight(Pass &pass, const Place &a, const Place &b, const double z = H, const double section = Full)
{
    straight(pass, a, b, z, section, section);
}

// A piece along the wall from s_from to s_to: its n, its height and its plastic per mm of wall. `backwards`: laid from
// s_to to s_from.
inline void run(Pass &pass, const double s_from, const double s_to, const Of &n, const Of &z, const Of &per_mm,
    const bool backwards = false)
{
    constexpr double Step{0.02};
    const int count{std::max(1, int(std::ceil((s_to - s_from) / Step - 1e-9)))};
    Pass piece{{}, pass.layer};
    for (int i = 0; i < count; ++i) {
        const double s0{s_from + (s_to - s_from) * i / count}, s1{s_from + (s_to - s_from) * (i + 1) / count};
        const double amount{per_mm((s0 + s1) / 2.) * (s1 - s0)};
        const double length{std::hypot(s1 - s0, n(s1) - n(s0))};
        piece.nodes.push_back({s0, n(s0), z(s0), amount / length});
        piece.nodes.push_back({s1, n(s1), z(s1), amount / length});
    }
    if (backwards)
        std::reverse(piece.nodes.begin(), piece.nodes.end());
    pass.nodes.insert(pass.nodes.end(), piece.nodes.begin(), piece.nodes.end());
}

// ------------------------------------------------------------------------------------------------------------------------
// A case and its accounts

// Lines across the wall from line 0 at n = 0, of these spacings.
inline Case make(const std::string &id, const std::string &name, const std::vector<double> &widths, const double stretch,
    const bool inner_face = false)
{
    Case result;
    result.id = id, result.name = name;
    result.join.id = id, result.join.wall = Wall{name, widths, inner_face};
    result.built.layer = H;
    result.built.stretch = stretch;
    result.built.line_extra.assign(widths.size(), 0.);
    result.built.align = -widths.front() / 2.;
    return result;
}

// What the passes of a line need of a layer over [from, to] of wall, for the account of the layer. `reserve`: what the
// joint flow rule brings on top.
inline void need(Case &c, const std::size_t line, const int layer, const double from, const double to,
    const double volume, const double reserve = 0.)
{
    c.built.amounts.push_back({from, to, line, layer, volume, volume + reserve});
}

inline void read(Case &c, const std::size_t line, const int layer, const double from, const double to)
{
    c.built.reads.push_back({line, layer, from, to});
}

// A line which is read along itself, from a to b, over the layer which starts at `from_z`.
inline void read_across(Case &c, const Place &a, const Place &b, const double width, const double from_z = 0.)
{
    c.built.across.push_back({a, b, width, from_z});
}

// The outer edge of line `line`, on its side of low n.
inline void face(Case &c, const std::size_t line, const int layer, const double from, const double to,
    const int side = -1)
{
    c.built.faces.push_back({line, side, layer, from, to});
}

// The plastic the passes of the wall bring between s0 and s1, mm3.
inline double brought(const Built &built, const double s0, const double s1)
{
    double result{0.};
    for (std::size_t p = 0; p < built.passes.size(); ++p) {
        if (built.uncounted.count(int(p) + 1) != 0)
            continue;
        const Pass &pass{built.passes[p]};
        for (std::size_t i = 1; i < pass.nodes.size(); ++i) {
            const Node &a{pass.nodes[i - 1]}, &b{pass.nodes[i]};
            const double length{std::hypot(b.x - a.x, b.y - a.y)};
            if (length <= 1e-9)
                continue;
            const double low{std::min(a.x, b.x)}, high{std::max(a.x, b.x)};
            const double share{high - low < 1e-9 ? (low >= s0 - 1e-9 && low <= s1 + 1e-9 ? 1. : 0.) :
                                                   std::max(0., std::min(high, s1) - std::max(low, s0)) / (high - low)};
            result += share * length * (a.section + b.section) / 2.;
        }
    }
    return result;
}

// The model's region: all the passes, and 0.9 mm beside their lines.
inline void finish(Case &c)
{
    double s0{1e9}, s1{-1e9}, n0{1e9}, n1{-1e9};
    for (const Pass &pass : c.built.passes)
        for (const Node &node : pass.nodes) {
            s0 = std::min(s0, node.x), s1 = std::max(s1, node.x);
            n0 = std::min(n0, node.y), n1 = std::max(n1, node.y);
        }
    double widest{0.};
    for (const double width : c.join.wall.widths)
        widest = std::max(widest, width);
    // The passes are placed in the model's own coordinates, `origin` short of the stretch's.
    c.built.region = {s0 - 0.5 + c.built.origin, s1 + 0.5 + c.built.origin, n0 - widest / 2. - 0.9,
        n1 + widest / 2. + 0.9};
}

// ------------------------------------------------------------------------------------------------------------------------
// A wall with one combined lane (L10): the faces of layer n are there before, the lane's space below is empty, and the
// lane's plastic belongs half to each layer.
constexpr std::size_t NoTall{std::size_t(-1)};

inline void stacked_floor(Case &c, const std::size_t tall)
{
    std::vector<double> at, width;
    for (std::size_t line = 0; line < c.join.wall.widths.size(); ++line)
        if (line != tall)
            at.push_back(c.join.wall.n(line)), width.push_back(c.join.wall.widths[line]);
    c.built.before = [at, width](const double, const double n) {
        for (std::size_t i = 0; i < at.size(); ++i)
            if (std::abs(n - at[i]) < width[i] / 2.)
                return std::pair{0., H};
        return std::pair{0., 0.};
    };
}

inline void stacked_need(Case &c, const std::size_t line, const std::size_t tall, const double from, const double to,
    const double volume, const double reserve = 0.)
{
    if (tall == NoTall)
        need(c, line, 0, from, to, volume, reserve);
    else if (line == tall)
        for (const int layer : {0, 1})
            need(c, line, layer, from, to, volume / 2., reserve / 2.);
    else
        need(c, line, 1, from, to, volume, reserve);
}

inline void stacked_read(Case &c, const std::size_t line, const std::size_t tall, const double from, const double to)
{
    if (tall == NoTall)
        read(c, line, 0, from, to);
    else {
        if (line == tall)
            read(c, line, 0, from, to);
        read(c, line, 1, from, to);
    }
}

// ------------------------------------------------------------------------------------------------------------------------
// L1 and L2. A lap is here its start (laid long before its end) and its end, both to 3 mm from the joint.

struct Blunt
{
    bool wet{false};      // the flow is held on across the sideways move; else no plastic on it
    double gap{0.};       // mm the lap stops short of its own start (> 0) or runs on past it (< 0)
    double reserve{0.};   // share of extra plastic on the 1 mm around the joint (the joint flow reserve)
    bool face_back{false}; // L1: the face is lapped against the direction of the inner lane
};

// `walk`: the lines in the order printed, each step of it blunt at one place. Lines of the wall which are not walked are
// laid whole before. `there_and_back`: the first line of the walk is left for the second and taken up again (L1); else
// every step goes one way (L2, L11). Line 0 is a face, and with `inner_face` the last one is too.
// `late` mm (> 0): the line which is left was begun `late` mm ahead of the joint, and is left that much before its end:
// the face finds it laid everywhere else; after the return the missing piece is laid up to its own start.
// `tall`: that line is combined, 2 h high, laid in layer n+1 between faces of h (L10): the faces of layer n are there
// before, its own space below is empty, and all passes are at 2 h.

inline Case blunt_case(const std::string &id, const std::string &name, const std::vector<double> &widths,
    const std::vector<std::size_t> &walk, const Blunt &form, const bool there_and_back, const bool inner_face = false,
    const double late = 0., const std::size_t tall = NoTall, const double resume = 0.)
{
    constexpr double Joint{0.5}, E{3.};
    Case c{make(id, name, widths, 1., inner_face)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const bool stacked{tall != NoTall};
    const double z{stacked ? 2. * H : H};
    const int top{stacked ? 1 : 0};
    const auto section = [&](const std::size_t line) { return wall.widths[line] * (line == tall ? 2. * H : H); };
    const auto height = [&](const std::size_t line) { return line == tall ? 2. * H : H; };
    const auto flow = [&](const std::size_t line) {
        const double full{section(line)};
        return [=](const double s) { return (s > 0. && s < 1. ? 1. + form.reserve : 1.) * full; };
    };
    const auto mirrored = [&](const std::size_t line) { return form.face_back && line == walk[1]; };
    const double back{late > 0. ? Joint + late : 0.}; // where the left line was begun
    const double reach{late > 0. ? back + E : Joint + E}; // how far behind the joint the case has the wall
    // The lap of the other line passes all of the left line's missing piece before the path returns.
    // Where a line is taken up: `resume` mm further on for the one which is left and returned to (L14).
    const auto start_at = [&](const std::size_t line) { return Joint + (line == walk[0] ? resume : 0.); };
    const auto start_of = [&](Pass &pass, const std::size_t line) {
        if (mirrored(line))
            run(pass, Joint - E, Joint, constant(wall.n(line)), constant(z), flow(line), true);
        else
            run(pass, start_at(line), late > 0. && line == walk[1] ? reach : Joint + E, constant(wall.n(line)),
                constant(z), flow(line));
    };
    const auto end_of = [&](Pass &pass, const std::size_t line) {
        if (mirrored(line))
            run(pass, Joint + form.gap, Joint + E, constant(wall.n(line)), constant(z), flow(line), true);
        else
            run(pass, Joint - E, Joint - form.gap, constant(wall.n(line)), constant(z), flow(line));
    };
    // The end of line a, the move and the start of line b. `until` > 0: line b is laid only up to there.
    const auto change = [&](const std::size_t a, const std::size_t b, const double until = 0.) {
        Pass pass{{}, height(a)};
        end_of(pass, a);
        if (form.wet) {
            const double at{mirrored(a) ? Joint + form.gap : Joint - form.gap};
            pass.layer = std::max(height(a), height(b));
            const double onto{there_and_back && until == 0. ? start_at(b) : Joint};
            straight(pass, {at, wall.n(a)}, {onto, wall.n(b)}, z, section(a), section(b));
            built.line_extra[b] += std::hypot(at - onto, wall.n(b) - wall.n(a)) * (section(a) + section(b)) / 2.;
        } else {
            built.passes.push_back(std::move(pass));
            pass = Pass{{}, height(b)};
        }
        if (until > 0.)
            run(pass, Joint, until - form.gap, constant(wall.n(b)), constant(z), flow(b));
        else
            start_of(pass, b);
        built.passes.push_back(std::move(pass));
    };
    if (stacked)
        stacked_floor(c, tall);
    std::vector<bool> walked(widths.size(), false);
    for (const std::size_t line : walk)
        walked[line] = true;
    for (std::size_t line = 0; line < widths.size(); ++line)
        if (!walked[line]) {
            Pass pass{{}, height(line)};
            straight(pass, {Joint - E, wall.n(line)}, {reach, wall.n(line)}, z, section(line));
            built.passes.push_back(std::move(pass));
        }
    if (late > 0.) {
        Pass pass{{}, height(walk[0])};
        run(pass, back, back + E, constant(wall.n(walk[0])), constant(z), flow(walk[0]));
        built.passes.push_back(std::move(pass));
    }
    if (there_and_back) {
        change(walk[0], walk[1]);
        change(walk[1], walk[0], back);
    } else {
        Pass pass{{}, height(walk.front())};
        start_of(pass, walk.front());
        built.passes.push_back(std::move(pass));
        for (std::size_t i = 0; i + 1 < walk.size(); ++i)
            change(walk[i], walk[i + 1]);
        Pass last{{}, height(walk.back())};
        end_of(last, walk.back());
        built.passes.push_back(std::move(last));
    }
    double meant{0.};
    for (std::size_t line = 0; line < widths.size(); ++line) {
        const double on{section(line) * built.stretch};
        const int low{line == tall ? 0 : top};
        for (int layer = low; layer <= top; ++layer) {
            const double part{line == tall ? 0.5 : 1.};
            if (walked[line]) {
                need(c, line, layer, Joint - E, 0., part * section(line) * (E - Joint));
                need(c, line, layer, 0., 1., part * on, part * form.reserve * on);
                need(c, line, layer, 1., reach, part * section(line) * (reach - 1.));
            } else
                need(c, line, layer, Joint - E, reach, part * section(line) * (reach - Joint + E));
            read(c, line, layer, Joint - 1.5, (late > 0. ? back : Joint) + 1.5);
        }
        meant += on;
    }
    face(c, 0, top, Joint - 1.5, (late > 0. ? back : Joint) + 1.5);
    if (inner_face)
        face(c, widths.size() - 1, top, Joint - 1.5, (late > 0. ? back : Joint) + 1.5, 1);
    built.stretch_meant = meant;
    built.stretch_brought = brought(built, 0., 1.);
    finish(c);
    return c;
}

// The plastic and the place of a change from line a to line b on R mm from `at`, as a step of arachne3d_joins.hpp takes
// them: with the lags of the joint flow rule, the lag of the joint where one of the two is a face.
inline double place_of(const Wall &wall, const Form &form, const std::size_t a, const std::size_t b, const double at,
    const double R, const double s)
{
    double u{detail::share((s - at) / R)};
    if (form.lags) {
        const auto is_face = [&](const std::size_t line) {
            return line == 0 || (wall.inner_face && line + 1 == wall.widths.size());
        };
        const double lag{is_face(a) || is_face(b) ? Routes::JointPlaceLag : Routes::JointParallelLag};
        u = detail::behind(u, lag, std::abs(wall.n(b) - wall.n(a)), R);
    }
    return wall.n(a) + (wall.n(b) - wall.n(a)) * detail::curve(form, u);
}

// L1 c: out on one stretch, back on another, each change on its own stretch (the only kind of step which met the bar in
// stage 0 of Arachne 3D). Line `a` is left, line `b` lapped; line 0 is the face, a third line is laid before.
//   out   line a fades out on [0, R], the path goes over to line b on [R, 2R], its flow from nothing
//   back  line b closes over its own start, fading on [R, 2R], the path goes over to line a on [2R, 3R]
//   last  line a's lap comes round: it fills [0, R], lays [R, 2R], which neither step did, and closes over its own start
//         on [2R, 3R]
inline Case apart_case(const std::string &name, const std::vector<double> &widths, const double R, const Form &form,
    const bool inner_face = false, const std::size_t a = 1, const std::size_t b = 0, const bool piece_before = false,
    const std::size_t tall = NoTall)
{
    Case c{make("L1c", name, widths, 3. * R, inner_face)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const bool stacked{tall != NoTall};
    const double z{stacked ? 2. * H : H};
    const int top{stacked ? 1 : 0};
    const auto section_of = [&](const std::size_t line) { return widths[line] * (line == tall ? 2. * H : H); };
    const double begin{-4.5}, end{3. * R + 3.}, one{section_of(a)}, outer{section_of(b)};
    const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
    const auto f = [&](const double s, const double at) { return detail::curve(form, (s - at) / R); };
    const auto on = [=](const double s) { return s > 0. && s < 3. * R ? reserve : 1.; };
    const Of level{constant(z)};
    const double n_face{wall.n(b)}, n_in{wall.n(a)};
    if (stacked)
        stacked_floor(c, tall);
    if (widths.size() > 2) {
        Pass pass{{}, H};
        straight(pass, {begin, wall.n(2)}, {end, wall.n(2)}, z, section_of(2));
        built.passes.push_back(std::move(pass));
        stacked_need(c, 2, tall, begin, end, section_of(2) * (end - begin));
    }
    Pass out{{}, H};
    run(out, begin, 0., constant(n_in), level, constant(one));
    run(out, 0., R, constant(n_in), level, [&](const double s) { return on(s) * (1. - f(s, 0.)) * one; });
    run(out, R, 2. * R, [&](const double s) { return place_of(wall, form, a, b, R, R, s); }, level,
        [&](const double s) { return on(s) * f(s, R) * outer; });
    run(out, 2. * R, end, constant(n_face), level, [&](const double s) { return on(s) * outer; });
    built.passes.push_back(std::move(out));
    Pass back{{}, H};
    run(back, begin, R, constant(n_face), level, [&](const double s) { return on(s) * outer; });
    run(back, R, 2. * R, constant(n_face), level, [&](const double s) { return on(s) * (1. - f(s, R)) * outer; });
    run(back, 2. * R, 3. * R, [&](const double s) { return place_of(wall, form, b, a, 2. * R, R, s); }, level,
        [&](const double s) { return on(s) * f(s, 2. * R) * one; });
    run(back, 3. * R, end, constant(n_in), level, constant(one));
    built.passes.push_back(std::move(back));
    Pass last{{}, H};
    run(last, 0., R, constant(n_in), level, [&](const double s) { return on(s) * f(s, 0.) * one; });
    run(last, R, 2. * R, constant(n_in), level, [&](const double s) { return on(s) * one; });
    run(last, 2. * R, 3. * R, constant(n_in), level, [&](const double s) { return on(s) * (1. - f(s, 2. * R)) * one; });
    // The piece of line a which neither step lays: after them (a later visit of the place) or laid before them.
    if (piece_before)
        built.passes.insert(built.passes.end() - 2, std::move(last));
    else
        built.passes.push_back(std::move(last));
    for (const std::size_t line : {a, b}) {
        const double section{section_of(line)};
        stacked_need(c, line, tall, begin, 0., -section * begin);
        stacked_need(c, line, tall, 0., 3. * R, section * 3. * R, (reserve - 1.) * section * 3. * R);
        stacked_need(c, line, tall, 3. * R, end, section * (end - 3. * R));
    }
    for (std::size_t line = 0; line < widths.size(); ++line) {
        stacked_read(c, line, tall, -1.5, 3. * R + 1.5);
        built.stretch_meant += section_of(line) * 3. * R;
    }
    face(c, 0, top, -1.5, 3. * R + 1.5);
    built.stretch_brought = brought(built, 0., 3. * R);
    finish(c);
    return c;
}

// L1 d: out and back on one stretch, the two passes crossing, each bringing the share the other leaves.
inline Case crossing_case(const std::string &name, const std::vector<double> &widths, const double R, const Form &form,
    const bool inner_face = false, const std::size_t a = 1, const std::size_t b = 0, const bool late = false,
    const std::size_t tall = NoTall)
{
    Case c{make("L1d", name, widths, R, inner_face)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const bool stacked{tall != NoTall};
    const double z{stacked ? 2. * H : H};
    const int top{stacked ? 1 : 0};
    const auto section_of = [&](const std::size_t line) { return widths[line] * (line == tall ? 2. * H : H); };
    const double begin{-4.5}, end{R + 3.};
    const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
    const auto f = [&](const double s) { return detail::curve(form, s / R); };
    const Of level{constant(z)};
    if (stacked)
        stacked_floor(c, tall);
    if (widths.size() > 2) {
        Pass pass{{}, H};
        straight(pass, {begin, wall.n(2)}, {end, wall.n(2)}, z, section_of(2));
        built.passes.push_back(std::move(pass));
        stacked_need(c, 2, tall, begin, end, section_of(2) * (end - begin));
    }
    if (late) { // The left line, laid from R on before anything else.
        Pass pass{{}, H};
        run(pass, R, end, constant(wall.n(a)), level, constant(section_of(a)));
        built.passes.push_back(std::move(pass));
    }
    const auto step = [&](const std::size_t of, const std::size_t onto, const bool to_end) {
        const double from{section_of(of)}, to{section_of(onto)};
        Pass pass{{}, H};
        run(pass, begin, 0., constant(wall.n(of)), level, constant(from));
        run(pass, 0., R, [&](const double s) { return place_of(wall, form, of, onto, 0., R, s); }, level,
            [&](const double s) { return reserve * ((1. - f(s)) * from + f(s) * to); });
        if (to_end)
            run(pass, R, end, constant(wall.n(onto)), level, constant(to));
        built.passes.push_back(std::move(pass));
    };
    step(a, b, true);
    step(b, a, !late);
    for (const std::size_t line : {a, b}) {
        const double section{section_of(line)};
        stacked_need(c, line, tall, begin, 0., -section * begin);
        stacked_need(c, line, tall, 0., R, section * R, (reserve - 1.) * section * R);
        stacked_need(c, line, tall, R, end, section * (end - R));
    }
    for (std::size_t line = 0; line < widths.size(); ++line) {
        stacked_read(c, line, tall, -1.5, R + 1.5);
        built.stretch_meant += section_of(line) * R;
    }
    face(c, 0, top, -1.5, R + 1.5);
    built.stretch_brought = brought(built, 0., R);
    finish(c);
    return c;
}

// L1 c, late, the excursion as a leaf: the left lap is whole before it is left (its end closes over its own start as a
// scarf), one change takes the path onto the face on its own stretch, the face closes, and the way back carries no
// plastic. Nothing of the left line has to be laid after the face.
inline Case leaf_case(const std::string &name, const std::vector<double> &widths, const double R, const Form &form,
    const bool inner_face = false, const std::size_t a = 1, const std::size_t b = 0, const std::size_t tall = NoTall)
{
    Case c{make("L1c", name, widths, 3. * R, inner_face)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const bool stacked{tall != NoTall};
    const double z{stacked ? 2. * H : H};
    const int top{stacked ? 1 : 0};
    const auto section_of = [&](const std::size_t line) { return widths[line] * (line == tall ? 2. * H : H); };
    const double begin{-4.5}, end{3. * R + 3.}, one{section_of(a)}, outer{section_of(b)};
    const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
    const auto f = [&](const double s, const double at) { return detail::curve(form, (s - at) / R); };
    const auto on = [=](const double s) { return s > 0. && s < 2. * R ? reserve : 1.; };
    const Of level{constant(z)};
    if (stacked)
        stacked_floor(c, tall);
    if (widths.size() > 2) {
        Pass pass{{}, H};
        straight(pass, {begin, wall.n(2)}, {end, wall.n(2)}, z, section_of(2));
        built.passes.push_back(std::move(pass));
        stacked_need(c, 2, tall, begin, end, section_of(2) * (end - begin));
    }
    Pass first{{}, H};
    run(first, 0., R, constant(wall.n(a)), level, [&](const double s) { return on(s) * f(s, 0.) * one; });
    run(first, R, end, constant(wall.n(a)), level, constant(one));
    built.passes.push_back(std::move(first));
    Pass out{{}, H};
    run(out, begin, 0., constant(wall.n(a)), level, constant(one));
    run(out, 0., R, constant(wall.n(a)), level, [&](const double s) { return on(s) * (1. - f(s, 0.)) * one; });
    run(out, R, 2. * R, [&](const double s) { return place_of(wall, form, a, b, R, R, s); }, level,
        [&](const double s) { return on(s) * f(s, R) * outer; });
    run(out, 2. * R, end, constant(wall.n(b)), level, constant(outer));
    built.passes.push_back(std::move(out));
    Pass back{{}, H};
    run(back, begin, R, constant(wall.n(b)), level, constant(outer));
    run(back, R, 2. * R, constant(wall.n(b)), level, [&](const double s) { return on(s) * (1. - f(s, R)) * outer; });
    run(back, 2. * R, 3. * R, [&](const double s) { return place_of(wall, form, b, a, 2. * R, R, s); }, level,
        constant(0.));
    built.passes.push_back(std::move(back));
    for (const std::size_t line : {a, b}) {
        const double section{section_of(line)};
        stacked_need(c, line, tall, begin, 0., -section * begin);
        stacked_need(c, line, tall, 0., 2. * R, section * 2. * R, (reserve - 1.) * section * 2. * R);
        stacked_need(c, line, tall, 2. * R, end, section * (end - 2. * R));
    }
    for (std::size_t line = 0; line < widths.size(); ++line) {
        stacked_read(c, line, tall, -1.5, 3. * R + 1.5);
        built.stretch_meant += section_of(line) * 3. * R;
    }
    face(c, 0, top, -1.5, 3. * R + 1.5);
    built.stretch_brought = brought(built, 0., 3. * R);
    finish(c);
    return c;
}

// Controls, no link: every lane with no end at all, or closed over its own start by a scarf of R mm (today's scarf
// seam, both lanes at one place). Two loop ends with a gap, today's other seam, are L2 without plastic.
inline Case control_case(const std::string &name, const std::vector<double> &widths, const double R, const Form &form,
    const bool scarf, const bool inner_face = false)
{
    Case c{make("L0", name, widths, R, inner_face)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const double begin{-4.5}, end{R + 3.};
    const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
    const auto f = [&](const double s) { return detail::curve(form, s / R); };
    for (std::size_t line = 0; line < widths.size(); ++line) {
        const double section{widths[line] * H}, n{wall.n(line)};
        if (scarf) {
            const auto on = [=](const double s) { return s > 0. && s < R ? reserve : 1.; };
            Pass first{{}, H};
            run(first, 0., R, constant(n), constant(H), [&](const double s) { return on(s) * f(s) * section; });
            run(first, R, end, constant(n), constant(H), constant(section));
            built.passes.push_back(std::move(first));
            Pass last{{}, H};
            run(last, begin, 0., constant(n), constant(H), constant(section));
            run(last, 0., R, constant(n), constant(H), [&](const double s) { return on(s) * (1. - f(s)) * section; });
            built.passes.push_back(std::move(last));
        } else {
            Pass pass{{}, H};
            straight(pass, {begin, n}, {end, n}, H, section);
            built.passes.push_back(std::move(pass));
        }
        need(c, line, 0, begin, 0., -section * begin);
        need(c, line, 0, 0., R, section * R, scarf ? (reserve - 1.) * section * R : 0.);
        need(c, line, 0, R, end, section * (end - R));
        read(c, line, 0, -1.5, R + 1.5);
        built.stretch_meant += section * R;
    }
    face(c, 0, 0, -1.5, R + 1.5);
    built.stretch_brought = brought(built, 0., R);
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L3: the lane which is left began with a climb's wedge on [0, R]: below the climb the lane holds the share f already.
// Its lap comes round and is left
//   a  where the wedge begins (the lap stops at s = 0)
//   b  where the wedge ends, the lap running on at full flow
//   c  where the wedge ends, the flow falling as the wedge rises: then nothing is left but the blunt step
enum class Wedge { StopBefore, RunOver, Close };

inline Case wedge_case(const std::string &name, const std::size_t from_line, const Wedge how, const bool wet,
    const double R)
{
    Case c{make("L3", name, {W, W}, R)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const std::size_t a{from_line}, b{1 - from_line};
    const double begin{-4.5}, end{R + 3.}, n_a{wall.n(a)}, n_b{wall.n(b)};
    const auto f = [R](const double s) { return ramp(s, 0., R); };
    // The wedge, and the lap beyond it.
    built.before = [=](const double s, const double n) {
        return std::pair{0., std::abs(n - n_a) < Half ? H * f(s) : 0.};
    };
    const double at{how == Wedge::StopBefore ? 0. : R};
    Pass pass{{}, H};
    run(pass, begin, 0., constant(n_a), constant(H), constant(Full));
    if (how != Wedge::StopBefore)
        run(pass, 0., R, constant(n_a), constant(H),
            [&](const double s) { return (how == Wedge::Close ? 1. - f(s) : 1.) * Full; });
    if (wet)
        straight(pass, {at, n_a}, {at, n_b});
    else {
        built.passes.push_back(std::move(pass));
        pass = Pass{{}, H};
    }
    run(pass, at, end, constant(n_b), constant(H), constant(Full));
    built.passes.push_back(std::move(pass));
    Pass last{{}, H};
    run(last, begin, at, constant(n_b), constant(H), constant(Full));
    built.passes.push_back(std::move(last));
    // What a needs of the passes: all but what the wedge has.
    need(c, a, 0, begin, 0., -Full * begin);
    need(c, a, 0, 0., R, Full * R / 2.);
    need(c, b, 0, begin, 0., -Full * begin);
    need(c, b, 0, 0., R, Full * R);
    need(c, b, 0, R, end, Full * (end - R));
    for (const std::size_t line : {std::size_t{0}, std::size_t{1}})
        read(c, line, 0, -1.5, R + 1.5);
    face(c, 0, 0, -1.5, R + 1.5);
    built.stretch_meant = Full * R * 1.5;
    built.stretch_brought = brought(built, 0., R);
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L4: n lanes behind the face. On a stretch of L mm every lap goes over to the next lane, n - 1 beads fill the n lanes
// (spacing n W / (n - 1), the widths of spec 9.1), lane n ends blunt where the stretch begins and lane 1 begins blunt
// where it ends. `m`: the length over which the beads change width and place and the ending and beginning lane fade, so
// that the lanes are tiled at every s; m near 0 is the blunt form. Line 0 is the face, at n = 0, laid after.
enum class FaceThere { None, Before, After };

inline Case spiral_case(const std::string &name, const int lanes, const double L, const double m,
    const FaceThere face_there)
{
    constexpr double E{3.};
    Case c{make("L4", name, std::vector<double>(std::size_t(lanes) + 1, W), L)};
    Built &built{c.built};
    const double wide{lanes * W / (lanes - 1)};
    const Of level{constant(H)};
    const auto in = [=](const double s) { return ramp(s, -m / 2., m); };
    const auto out = [=](const double s) { return ramp(s, L - m / 2., m); };
    const auto width_of = [=](const double s) {
        return s < L / 2. ? W + in(s) * W / (lanes - 1) : wide - out(s) * W / (lanes - 1);
    };
    // Bead j (0 .. lanes - 2) comes from lane j + 1 and goes to lane j + 2.
    const auto centre_of = [=](const int j, const double s) {
        const double offset{s < L / 2. ? 0. : out(s) * W};
        return Half + offset + (j + 0.5) * width_of(s);
    };
    Pass face_pass{{}, H};
    straight(face_pass, {-E, 0.}, {L + E, 0.});
    if (face_there == FaceThere::Before)
        built.passes.push_back(face_pass);
    { // Lane 1 begins.
        Pass pass{{}, H};
        run(pass, L - m / 2., L + E, [=](const double s) { return Half + out(s) * Half; }, level,
            [=](const double s) { return out(s) * Full; });
        built.passes.push_back(std::move(pass));
    }
    for (int k = 1; k < lanes; ++k) { // The end of lane k, over to lane k + 1, and its start.
        Pass pass{{}, H};
        run(pass, -E, -m / 2., constant(k * W), level, constant(Full));
        run(pass, -m / 2., L + m / 2., [=](const double s) { return centre_of(k - 1, s); }, level,
            [=](const double s) { return width_of(s) * H; });
        run(pass, L + m / 2., L + E, constant((k + 1) * W), level, constant(Full));
        built.passes.push_back(std::move(pass));
    }
    { // Lane n ends.
        Pass pass{{}, H};
        run(pass, -E, -m / 2., constant(lanes * W), level, constant(Full));
        run(pass, -m / 2., m / 2., [=](const double s) { return lanes * W + in(s) * Half; }, level,
            [=](const double s) { return (1. - in(s)) * Full; });
        built.passes.push_back(std::move(pass));
    }
    if (face_there == FaceThere::After)
        built.passes.push_back(face_pass);

    for (int k = face_there == FaceThere::None ? 1 : 0; k <= lanes; ++k) {
        need(c, std::size_t(k), 0, -E, L + E, Full * (L + 2. * E));
        read(c, std::size_t(k), 0, -1.5, L + 1.5);
    }
    if (face_there != FaceThere::None)
        face(c, 0, 0, -1.5, L + 1.5);
    // The wide beads themselves, where they have their width.
    for (int j = 0; j + 1 < lanes; ++j) {
        const double n{Half + (j + 0.5) * wide};
        read_across(c, {m / 2., n}, {L - m / 2., n}, wide);
    }
    built.stretch_meant = lanes * Full * L;
    built.stretch_brought = lanes * Full * L;
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L5, L6, L7. Lines at `angle` degrees to the wall come to the wall's inner edge (n = 0.21 with the wall at n = 0) and
// go along it on the link's centre line, one spacing inside the wall's centre, less `overlap`.

enum class WallThere { Before, After, None };

struct Lines
{
    double angle{90.};  // degrees between a line and the wall
    double overlap{0.}; // mm the link lies into the wall
    double height{H};   // of the lines and links: H, or 2 H for infill combined over two layers
    WallThere wall{WallThere::Before};
};

namespace detail_links {

constexpr double Edge{Half};

// The direction towards the wall, and along the line away from a place on the link.
inline Place away(const double angle, const double length)
{
    const double a{angle * Turn / 180.};
    return {-length * std::cos(a), length * std::sin(a)};
}
inline Place plus(const Place &a, const Place &b) { return {a.x + b.x, a.y + b.y}; }
// Where the link meets a line which would meet it at x without overlap.
inline Place on_link(const double x, const Lines &lines)
{
    const double a{lines.angle * Turn / 180.};
    return {x + (lines.angle == 90. ? 0. : lines.overlap / std::tan(a)), Edge + Half - lines.overlap};
}

inline double length_of(const Pass &pass)
{
    double result{0.};
    for (std::size_t i = 1; i < pass.nodes.size(); ++i)
        result += std::hypot(pass.nodes[i].x - pass.nodes[i - 1].x, pass.nodes[i].y - pass.nodes[i - 1].y);
    return result;
}

// The wall's passes and the reads of a case with lines. The combined height lies on a layer below of its own: the wall of
// layer n-1 there, and layer n then runs from H to 2 H.
struct Walls
{
    double z, from, to; // of the wall pass of the lines' top layer
    bool present, combined;
};

inline Walls walls_of(Case &c, const Lines &lines, const double from, const double to)
{
    const bool combined{lines.height > H * 1.5};
    if (combined && lines.wall != WallThere::None)
        c.built.before = [](const double, const double n) {
            return std::pair{0., std::abs(n) < Half ? H : 0.};
        };
    return {combined ? 2. * H : H, from, to, lines.wall != WallThere::None, combined};
}

inline void lay_wall(Case &c, const Walls &walls)
{
    Pass pass{{}, H};
    straight(pass, {walls.from, 0.}, {walls.to, 0.}, walls.z);
    c.built.passes.push_back(std::move(pass));
}

// A line read along itself, over its own height, which is two readings for the combined one.
inline void read_line(Case &c, const Lines &lines, const Place &a, const Place &b)
{
    read_across(c, a, b, W, 0.);
    if (lines.height > H * 1.5)
        read_across(c, a, b, W, H);
}

} // namespace detail_links

// L5: the turns of solid lanes, W apart. A line comes in at the angle, goes W / sin(angle) along the wall and goes back.
// `rounded` (90 degrees only): the two lines stop half a spacing above the link and a half circle joins them; it carries
// the plastic of the square turn it replaces.
inline Case turn_case(const std::string &name, const Lines &lines, const bool rounded = false)
{
    using namespace detail_links;
    const double angle{lines.angle * Turn / 180.}, step{W / std::sin(angle)};
    const double rise{lines.angle >= 30. ? 3. : 1.2}; // of the lines over the link
    const double length{rise / std::sin(angle)};
    Case c{make("L5", name, {W}, step + W)};
    Built &built{c.built};
    const double section{W * H};
    // Near corners x_j = (j - 3) step, j = 0 .. 6; the turns 0-1, 2-3 and 4-5 are at the wall.
    const auto near_x = [&](const int j) { return (j - 3) * step; };
    const auto far_of = [&](const int j) { return plus({near_x(j), Edge + Half}, away(lines.angle, length)); };
    const Walls walls{walls_of(c, lines, near_x(0) - 3., near_x(6) + 3.)};
    const auto zigzag_of = [&](const Lines &as, const bool round) {
        Pass zigzag{{}, H};
        for (int j = 0; j < 7; ++j) {
            const bool down{j % 2 == 0};
            const Place corner{on_link(near_x(j), as)};
            const Place near{round && j < 6 ? plus(corner, {0., Half}) : corner};
            if (down)
                straight(zigzag, far_of(j), near, H, section);
            else
                straight(zigzag, near, far_of(j), H, section);
            if (j == 6)
                break;
            if (!down)
                straight(zigzag, far_of(j), far_of(j + 1), H, section);
            else if (round) {
                constexpr int Steps{40};
                const double arc{section * (2. * W) / (Turn * Half)};
                for (int k = 0; k < Steps; ++k) {
                    const double a{Turn + Turn * k / Steps}, b{Turn + Turn * (k + 1) / Steps};
                    straight(zigzag, {near.x + Half + Half * std::cos(a), near.y + Half * std::sin(a)},
                        {near.x + Half + Half * std::cos(b), near.y + Half * std::sin(b)}, H, arc);
                }
            } else
                straight(zigzag, corner, on_link(near_x(j + 1), as), H, section);
        }
        return zigzag;
    };
    if (walls.present && lines.wall == WallThere::Before)
        lay_wall(c, walls);
    built.passes.push_back(zigzag_of(lines, rounded));
    if (walls.present && lines.wall == WallThere::After)
        lay_wall(c, walls);

    // The account: the lines as laid without overlap, a mitred stroke as long as its centre line.
    const double stroke{7. * length + 6. * step};
    // Booked as a line of its own (1), beside the wall (0).
    need(c, 1, 0, far_of(0).x - W, far_of(6).x + W, stroke * section);
    if (walls.present) {
        need(c, 0, 0, walls.from, walls.to, Full * (walls.to - walls.from));
        read(c, 0, 0, near_x(1) - 1., near_x(4) + 1.);
    }
    // The lines beside the middle turn, to the wall's edge where they stand square and to the link where they slant,
    // and the row of the turns itself.
    for (const int j : {1, 2, 3, 4}) {
        const Place to{lines.angle == 90. ? Place{near_x(j), Edge} : on_link(near_x(j), lines)};
        read_line(c, lines, plus({near_x(j), Edge + Half}, away(lines.angle, std::min(2., length))), to);
    }
    if (lines.angle == 90.)
        read_line(c, lines, {near_x(2) - Half, Edge + Half}, {near_x(3) + Half, Edge + Half});
    else
        read_line(c, lines, {near_x(2), Edge + Half}, {near_x(3), Edge + Half});

    // The stretch: the middle turn. judge() takes it from s = 0.
    const double from{near_x(2) - Half}, to{near_x(3) + Half};
    Built plain;
    Lines as{lines};
    as.overlap = 0.;
    plain.passes.push_back(zigzag_of(as, false));
    if (walls.present) {
        Pass pass{{}, H};
        straight(pass, {walls.from, 0.}, {walls.to, 0.}, walls.z);
        plain.passes.push_back(pass);
    }
    built.stretch = to - from;
    built.stretch_meant = brought(plain, from, to);
    built.stretch_brought = brought(built, from, to);
    built.origin = -from;
    for (auto &amount : built.amounts)
        amount.from -= from, amount.to -= from;
    for (auto &r : built.reads)
        r.from -= from, r.to -= from;
    finish(c);
    return c;
}

// L6 and L7: one link of `gap` mm between the ends of two parallel lines, nothing laid beside them (sparse infill). With
// `branch` the path also goes from the first corner onto the wall's lane, laps it and comes back (three ways meet): with
// the flow held on across the two moves or without. `other`: two lines of the infill beyond the border end at the link
// from below, one opposite the first corner (no part of the account: they are another infill's).
enum class Branch { None, Dry, Wet };

inline Case link_case(const std::string &id, const std::string &name, const Lines &lines, const double gap = 2.5,
    const Branch branch = Branch::None, const bool other = false)
{
    using namespace detail_links;
    const double angle{lines.angle * Turn / 180.};
    const double rise{lines.angle >= 30. ? 3. : 1.2};
    const double length{rise / std::sin(angle)};
    Case c{make(id, name, {W}, gap + W)};
    Built &built{c.built};
    const bool combined{lines.height > H * 1.5};
    const Place near_a{on_link(0., lines)}, near_b{on_link(gap, lines)};
    const Place far_a{plus({0., Edge + Half}, away(lines.angle, length))},
        far_b{plus({gap, Edge + Half}, away(lines.angle, length))};
    const Walls walls{walls_of(c, lines, -3., gap + 3.)};
    const double section{W * lines.height}, z{walls.z}, layer{lines.height};
    if (walls.present && lines.wall == WallThere::Before && branch == Branch::None)
        lay_wall(c, walls);
    Pass path{{}, layer};
    double moved{0.};
    straight(path, far_a, near_a, z, section);
    if (branch != Branch::None) {
        // Onto the wall's lane beside the corner, its lap (start now, end later), and back to the corner.
        const Place on{near_a.x, 0.};
        if (branch == Branch::Wet) {
            straight(path, near_a, on, z, section);
            moved += near_a.y * section;
        } else {
            built.passes.push_back(path);
            path = Pass{{}, layer};
        }
        straight(path, on, {walls.to, 0.}, z, section);
        built.passes.push_back(path);
        path = Pass{{}, layer};
        straight(path, {walls.from, 0.}, on, z, section);
        if (branch == Branch::Wet) {
            straight(path, on, near_a, z, section);
            moved += near_a.y * section;
        } else {
            built.passes.push_back(path);
            path = Pass{{}, layer};
        }
    }
    straight(path, near_a, near_b, z, section);
    straight(path, near_b, far_b, z, section);
    built.passes.push_back(std::move(path));
    if (walls.present && lines.wall == WallThere::After && branch == Branch::None)
        lay_wall(c, walls);
    if (other) {
        const double short_of{lead_of(section, layer)};
        for (const double x : {0., gap / 2.}) {
            Pass pass{{}, layer};
            straight(pass, {x, Edge - 3.}, {x, Edge - short_of}, z, section);
            built.passes.push_back(std::move(pass));
            built.uncounted.insert(int(built.passes.size()));
        }
    }

    // The account: the mitred stroke without overlap, the wall, and nothing for the moves.
    const double stroke{2. * length + gap};
    const int top{combined ? 1 : 0};
    for (int layer_of = 0; layer_of <= top; ++layer_of)
        need(c, 1, layer_of, far_a.x - W, far_b.x + W, stroke * section / (top + 1));
    if (walls.present) {
        need(c, 0, top, walls.from, walls.to, Full * (walls.to - walls.from));
        read(c, 0, top, -1.5, gap + 1.5);
    }
    built.line_extra[0] = moved;
    const auto toward = [&](const Place &corner) {
        return plus({corner.x + (Edge + Half - corner.y) / std::tan(angle), Edge + Half},
            away(lines.angle, std::min(2., length)));
    };
    if (lines.angle == 90.) {
        read_line(c, lines, {0., Edge + 2.5}, {0., Edge});
        read_line(c, lines, {gap, Edge + 2.5}, {gap, Edge});
        read_line(c, lines, {-Half, Edge + Half}, {gap + Half, Edge + Half});
    } else {
        read_line(c, lines, toward(near_a), near_a);
        read_line(c, lines, toward(near_b), near_b);
        read_line(c, lines, {0., Edge + Half}, {gap, Edge + Half});
    }
    if (other)
        for (const double x : {0., gap / 2.})
            read_line(c, lines, {x, Edge - 2.}, {x, Edge});

    // The stretch: the link with half a line at each end.
    const double from{-Half}, to{gap + Half};
    built.stretch = to - from;
    built.stretch_brought = brought(built, from, to);
    if (branch == Branch::None && lines.overlap == 0.)
        built.stretch_meant = built.stretch_brought;
    else {
        Lines plain{lines};
        plain.overlap = 0.;
        built.stretch_meant = link_case(id, name, plain, gap).built.stretch_brought;
    }
    built.origin = -from;
    for (auto &amount : built.amounts)
        amount.from -= from, amount.to -= from;
    for (auto &r : built.reads)
        r.from -= from, r.to -= from;
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L13: two lines of infill cross at the same height, and the path turns from one into the other there; a round later it
// comes back the same way. `angle`: between the lines. `turn`: degrees the path turns by, angle or 180 - angle; 0: both
// lines run straight through, as today. Lines only, so every reading is along a line.
inline Case crossing_turn_case(const std::string &name, const double angle, const double turn, const double height)
{
    using namespace detail_links;
    Case c{make("L13", name, {W}, 1.)};
    Built &built{c.built};
    const bool combined{height > H * 1.5};
    const double section{W * height}, a{angle * Turn / 180.};
    const Place centre{0., 0.}, a0{-3., 0.}, a1{3., 0.}, b0{-3. * std::cos(a), -3. * std::sin(a)},
        b1{3. * std::cos(a), 3. * std::sin(a)};
    const auto pass_of = [&](const Place &from, const Place &over, const Place &to) {
        Pass pass{{}, height};
        straight(pass, from, over, height, section);
        straight(pass, over, to, height, section);
        return pass;
    };
    Built plain;
    plain.passes = {pass_of(a0, centre, a1), pass_of(b0, centre, b1)};
    if (turn == 0.)
        built.passes = plain.passes;
    else if (std::abs(turn - angle) < 1e-9)
        built.passes = {pass_of(a0, centre, b1), pass_of(b0, centre, a1)};
    else
        built.passes = {pass_of(a0, centre, b0), pass_of(b1, centre, a1)};
    // The account: both lines at full length, as today's print brings them.
    const int top{combined ? 1 : 0};
    for (int layer = 0; layer <= top; ++layer)
        need(c, 0, layer, -3., 3., 12. * section / (top + 1));
    const Lines lines{angle, 0., height, WallThere::None};
    read_line(c, lines, {-1.5, 0.}, {1.5, 0.});
    read_line(c, lines, {-1.5 * std::cos(a), -1.5 * std::sin(a)}, {1.5 * std::cos(a), 1.5 * std::sin(a)});
    // The stretch: the crossing and half a line around it.
    constexpr double From{-0.5}, To{0.5};
    built.stretch = To - From;
    built.stretch_meant = brought(plain, From, To);
    built.stretch_brought = brought(built, From, To);
    built.origin = -From;
    for (auto &amount : built.amounts)
        amount.from -= From, amount.to -= From;
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L8: a straight case bent by 90 degrees at s = `at`, towards rising n. A line at n turns at s = at - n, as a mitre: its
// centre line, and with it what it needs, is 2 n shorter than that of a line at n = 0. Only what lies within 3 mm before
// and 3.5 mm behind the corner is kept, and read along both legs, each to the far side of the corner.
// `straight_case` is a case of one layer's stack along x.
constexpr double Before{3.}, Behind{3.5};

// The part of a pass between s = lo and s = hi, with a node wherever it crosses the two mitre lines of its own n.
inline std::vector<Pass> around(const Pass &pass, const double lo, const double hi, const double at)
{
    std::vector<Pass> result;
    Pass piece{{}, pass.layer};
    const auto close = [&]() {
        if (piece.nodes.size() > 1)
            result.push_back(piece);
        piece.nodes.clear();
    };
    const auto between = [](const Node &a, const Node &b, const double u) {
        return Node{a.x + u * (b.x - a.x), a.y + u * (b.y - a.y), a.z + u * (b.z - a.z),
            a.section + u * (b.section - a.section)};
    };
    for (std::size_t i = 1; i < pass.nodes.size(); ++i) {
        const Node &a{pass.nodes[i - 1]}, &b{pass.nodes[i]};
        double u0{0.}, u1{1.};
        const double dx{b.x - a.x}, dy{b.y - a.y};
        if (std::abs(dx) < 1e-12) {
            if (a.x < lo || a.x > hi) {
                close();
                continue;
            }
        } else {
            const double first{(lo - a.x) / dx}, second{(hi - a.x) / dx};
            u0 = std::max(u0, std::min(first, second)), u1 = std::min(u1, std::max(first, second));
            if (u1 <= u0) {
                close();
                continue;
            }
        }
        std::vector<double> cuts{u0, u1};
        for (const double side : {-1., 1.}) {
            const double slope{dx - side * dy};
            if (std::abs(slope) > 1e-12) {
                const double u{(at + side * a.y - a.x) / slope};
                if (u > u0 && u < u1)
                    cuts.push_back(u);
            }
        }
        std::sort(cuts.begin(), cuts.end());
        if (u0 > 1e-9)
            close();
        for (const double u : cuts)
            piece.nodes.push_back(between(a, b, u));
        if (u1 < 1. - 1e-9)
            close();
    }
    close();
    return result;
}

inline Case bent(const Case &straight_case, const double at, const std::string &name)
{
    Case c{straight_case};
    c.id = "L8", c.name = name;
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const double lo{at - Before}, hi{at + Behind};
    const auto turned = [at](const double s, const double n) {
        if (s <= at - n)
            return Place{s, n};
        if (s >= at + n)
            return Place{at - n, s - at};
        return Place{at - n, n};
    };
    std::vector<Pass> passes;
    std::set<int> uncounted;
    for (std::size_t p = 0; p < built.passes.size(); ++p)
        for (Pass &pass : around(built.passes[p], lo, hi, at)) {
            for (Node &node : pass.nodes) {
                const Place place{turned(node.x, node.y)};
                node.x = place.x, node.y = place.y;
            }
            passes.push_back(std::move(pass));
            if (straight_case.built.uncounted.count(int(p) + 1) != 0)
                uncounted.insert(int(passes.size()));
        }
    built.passes = passes, built.uncounted = uncounted;
    if (built.before) {
        const auto before{built.before};
        built.before = [=](const double x, const double y) {
            return x + y <= at ? before(x, y) : before(y + at, at - x);
        };
    }
    // What is kept of an amount, less what the mitre takes of [at - n, at + n] from a line at n.
    std::vector<Built::Amount> amounts;
    for (const Built::Amount &amount : built.amounts) {
        const double from{std::max(amount.from, lo)}, to{std::min(amount.to, hi)};
        if (to <= from)
            continue;
        const double n{wall.n(amount.line)};
        const double cut{std::max(0., std::min(to, at + n) - std::max(from, at - n))};
        const double share{(to - from - cut) / (amount.to - amount.from)};
        amounts.push_back({from, to, amount.line, amount.layer, amount.volume * share, amount.brought * share});
    }
    built.amounts = amounts;
    for (const Built::Read &r : built.reads) {
        const double n{wall.n(r.line)}, width{wall.widths[r.line]};
        const double from{std::max(r.from, lo + 0.7)}, to{std::min(r.to, hi - 0.7)};
        const double from_z{built.layer * r.layer};
        if (from >= at - n || to <= at + n)
            continue;
        read_across(c, {from, n}, {at - n + width / 2., n}, width, from_z);
        read_across(c, {at - n, n - width / 2.}, {at - n, to - at}, width, from_z);
    }
    built.reads.clear();
    built.faces.clear();
    built.stretch = std::min(built.stretch, hi);
    finish(c);
    return c;
}

// Lines of a wall with no join at all, to be bent: what the corner itself reads.
inline Case unbroken_case(const std::size_t lanes)
{
    Case c{make("L8", "no join", std::vector<double>(lanes, W), 5.)};
    for (std::size_t line = 0; line < lanes; ++line) {
        Pass pass{{}, H};
        straight(pass, {-4.5, c.join.wall.n(line)}, {9., c.join.wall.n(line)});
        c.built.passes.push_back(std::move(pass));
        need(c, line, 0, -4.5, 9., Full * 13.5);
        read(c, line, 0, -1.5, 6.5);
    }
    c.built.stretch_meant = c.built.stretch_brought = lanes * Full * 5.;
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L9: from the end of an infill line of layer n up onto a lane of layer n+1, a whole layer on R mm, its flow from
// nothing; the lap closes over it. Three lines, the climb onto the innermost, which the wall of layer n lies under whole.
// `thinned`: the infill line's flow falls while the nozzle slides over the lane.
inline Case up_onto_case(const std::string &name, const double R, const double angle, const bool thinned,
    const Form &form)
{
    Case c{make("L9", name, {W, W, W}, R)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const std::size_t line{2};
    const double n_line{wall.n(line)}, edge{n_line + Half};
    const double begin{-4.5}, end{R + 3.};
    const auto f = [&](const double u) { return detail::curve(form, u); };
    built.before = [edge](const double, const double n) { return std::pair{0., n > -Half && n < edge ? H : 0.}; };
    const double turn{angle * Turn / 180.};
    // The nozzle stops short of the wall by what the model lays ahead of it.
    // A line which runs almost along the wall ends in its anchor, its bead against the wall; the others' plastic ends
    // at the wall's edge.
    const bool along{angle < 30.};
    const double short_of{lead_of(Full, H)};
    const Place stop{-short_of * std::cos(turn), along ? edge + Half : edge + short_of * std::sin(turn)};
    const Place start{along ? Place{stop.x - 3. * std::cos(turn), stop.y + 3. * std::sin(turn)} :
                              Place{-3. * std::cos(turn), edge + 3. * std::sin(turn)}};
    const double slide{stop.y - n_line};
    const auto falls = [&](const double left) { // mm to the end of the slide
        return thinned ? detail::share(left / (2. * slide)) : 1.;
    };
    {
        Pass pass{{}, H};
        constexpr int Steps{300};
        for (int i = 0; i < Steps; ++i) {
            const double a{double(i) / Steps}, b{double(i + 1) / Steps};
            const double amount{falls(3. * (1. - (a + b) / 2.) + slide) * Full};
            pass.nodes.push_back({start.x + a * (stop.x - start.x), start.y + a * (stop.y - start.y), H, amount});
            pass.nodes.push_back({start.x + b * (stop.x - start.x), start.y + b * (stop.y - start.y), H, amount});
        }
        built.passes.push_back(pass);
        built.uncounted.insert(int(built.passes.size()));
    }
    { // Onto the lane, along it and up.
        Pass pass{{}, H};
        constexpr int Slide{20};
        for (int i = 0; i < Slide; ++i) {
            const double a{double(i) / Slide}, b{double(i + 1) / Slide};
            const double amount{thinned ? falls(slide * (1. - (a + b) / 2.)) * Full : 0.};
            pass.nodes.push_back({stop.x * (1. - a), stop.y - a * slide, H, amount});
            pass.nodes.push_back({stop.x * (1. - b), stop.y - b * slide, H, amount});
        }
        const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
        run(pass, 0., end, constant(n_line), [&](const double s) { return H + H * f(s / R); },
            [&](const double s) { return f(s / R) * Full * (s < R ? reserve : 1.); });
        built.passes.push_back(pass);
        for (double s = 0.; s < end - 1e-9; s += 0.1) {
            const double to{std::min(end, s + 0.1)}, share{f((s + to) / 2. / R)};
            need(c, line, 1, s, to, share * Full * (to - s), (reserve - 1.) * (s < R ? share * Full * (to - s) : 0.));
        }
    }
    { // The end of the lap.
        Pass pass{{}, H};
        const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
        run(pass, begin, R, constant(n_line), constant(2. * H),
            [&](const double s) { return (1. - f(s / R)) * Full * (s > 0. ? reserve : 1.); });
        built.passes.push_back(pass);
        for (double s = begin; s < R - 1e-9; s += 0.1) {
            const double to{std::min(R, s + 0.1)}, volume{(1. - f((s + to) / 2. / R)) * Full * (to - s)};
            need(c, line, 1, s, to, volume, (reserve - 1.) * (s > -0.05 ? volume : 0.));
        }
    }
    read(c, line, 1, -1.5, R + 1.5);
    if (thinned) {
        const Place ends{0., along ? stop.y : edge};
        const double back{2. / 3.};
        read_across(c, {ends.x + back * (start.x - ends.x), ends.y + back * (start.y - ends.y)}, ends, W);
    }
    built.climb_slope = form.s_curve ? H / R * 3.0148 : H / R;
    built.stretch_meant = Full * R;
    built.stretch_brought = Full * R * (form.lags ? 1. + Routes::JointReserve : 1.);
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// The climb of stage 0c: one bead up one layer over R mm, on a face or with lanes on both sides of it. Under it the lane
// of layer n is whole (its flow rises from nothing) or holds the wedge of the climb below (W4, its flow is whole). The
// lap closes over it. The neighbours of layer n are there; those of layer n+1 are laid before, after or not at all.
enum class Below { Whole, Wedge };
enum class Beside { None, Before, After };

// `tall` > 0: the lane beside a climb on a face is combined, 2 h high and `tall` wide, laid in layer n+1 (L10).
inline Case climb_case(const std::string &name, const double R, const Form &form, const bool inside, const Below below,
    const Beside beside, const double tall = 0.)
{
    Case c{make(tall > 0. ? "L10" : "C", name,
        tall > 0. ? std::vector<double>{W, tall} : std::vector<double>(inside ? 3 : 2, W), R)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const std::size_t line{inside ? 1u : 0u};
    const double n_line{wall.n(line)}, begin{-4.5}, end{R + 3.};
    const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
    const auto f = [&](const double s) { return detail::curve(form, s / R); };
    const std::size_t lanes{wall.widths.size()};
    std::vector<double> at;
    for (std::size_t i = 0; i < lanes; ++i)
        at.push_back(wall.n(i));
    const bool wedge{below == Below::Wedge};
    const std::vector<double> width{wall.widths};
    built.before = [=](const double s, const double n) {
        for (std::size_t i = 0; i < lanes; ++i)
            if (std::abs(n - at[i]) < width[i] / 2.)
                return std::pair{0.,
                    i == line && wedge ? H * detail::curve(form, s / R) : (i == 1 && tall > 0. ? 0. : H)};
        return std::pair{0., 0.};
    };
    const auto sides = [&]() {
        for (std::size_t i = 0; i < lanes; ++i)
            if (i != line) {
                const double section{width[i] * (tall > 0. ? 2. * H : H)};
                Pass pass{{}, tall > 0. ? 2. * H : H};
                straight(pass, {begin, at[i]}, {end, at[i]}, 2. * H, section);
                built.passes.push_back(std::move(pass));
                for (int layer = tall > 0. ? 0 : 1; layer <= 1; ++layer) {
                    need(c, i, layer, begin, end, section * (end - begin) / (tall > 0. ? 2. : 1.));
                    read(c, i, layer, -1.5, R + 1.5);
                }
            }
    };
    if (beside == Beside::Before)
        sides();
    { // Up. Over a climb the pass runs in along its own lap of layer n, as in W4; behind the joint the lane is empty
      // until it comes. Over a whole lane it starts at the joint with its flow from nothing.
        const double start{wedge ? begin : 0.};
        Pass pass{{}, H};
        run(pass, start, end, constant(n_line), [&](const double s) { return H + H * f(s); },
            [&](const double s) { return (wedge ? 1. : f(s)) * Full * (s > 0. && s < R ? reserve : 1.); });
        built.passes.push_back(std::move(pass));
        for (double s = start; s < end - 1e-9; s += 0.1) {
            const double to{std::min(end, s + 0.1)}, share{f((s + to) / 2.)}, length{to - s};
            const double extra{s > -0.05 && s < R - 0.05 ? reserve - 1. : 0.};
            need(c, line, 1, s, to, share * Full * length, extra * (wedge ? 1. : share) * Full * length);
            if (wedge && s < R)
                need(c, line, 0, s, to, (1. - share) * Full * length);
        }
    }
    { // The end of the lap.
        Pass pass{{}, H};
        run(pass, begin, R, constant(n_line), constant(2. * H),
            [&](const double s) { return (1. - f(s)) * Full * (s > 0. ? reserve : 1.); });
        built.passes.push_back(std::move(pass));
        for (double s = begin; s < R - 1e-9; s += 0.1) {
            const double to{std::min(R, s + 0.1)}, volume{(1. - f((s + to) / 2.)) * Full * (to - s)};
            need(c, line, 1, s, to, volume, (s > -0.05 ? reserve - 1. : 0.) * volume);
        }
    }
    if (beside == Beside::After)
        sides();
    read(c, line, 1, -1.5, R + 1.5);
    if (wedge)
        read(c, line, 0, -0.5, R + 0.5);
    if (!inside) {
        face(c, line, 1, -1.5, R + 1.5);
        if (wedge)
            face(c, line, 0, -0.5, R + 0.5);
    }
    built.climb_slope = form.s_curve ? H / R * 3.0148 : H / R;
    double beside_sections{0.};
    for (std::size_t i = 0; i < lanes; ++i)
        if (i != line && beside != Beside::None)
            beside_sections += width[i] * (tall > 0. ? 2. * H : H);
    built.stretch_meant = ((wedge ? 1.5 : 1.) * Full + beside_sections) * R;
    built.stretch_brought = brought(built, 0., R);
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// L12: up and inward, from the face of layer n onto the inner lane of layer n+1. The inner lane of layer n is there
// (inner before face); the face of layer n+1 is laid after.
//   Across     the face's lap closes over its start as the path goes over and up on the same stretch, the flow held: it
//              carries (1 - g) for the face below and g for the lane above
//   Closed     the face closes on its own stretch first, then the path goes over and up with a flow from nothing
//   Then       the face closes, the path goes inward without plastic at the old height, then climbs on the lane
enum class Inward { Across, Closed, Then };

inline Case up_inward_case(const std::string &name, const double inner, const double R, const Form &form,
    const Inward how)
{
    const double stretches{how == Inward::Across ? 1. : how == Inward::Closed ? 2. : 3.};
    Case c{make("L12", name, {W, inner}, stretches * R)};
    Built &built{c.built};
    const Wall &wall{c.join.wall};
    const double n_in{wall.n(1)}, one{inner * H};
    const double begin{-4.5}, L{stretches * R}, end{L + 3.};
    const double reserve{form.lags ? 1. + Routes::JointReserve : 1.};
    const auto g = [&](const double s, const double at) { return detail::curve(form, (s - at) / R); };
    const auto on = [=](const double s) { return s > 0. && s < L ? reserve : 1.; };
    built.before = [=](const double, const double n) { return std::pair{0., std::abs(n - n_in) < inner / 2. ? H : 0.}; };
    { // The face's start: its flow from nothing over [0, R].
        Pass pass{{}, H};
        run(pass, 0., R, constant(0.), constant(H), [&](const double s) { return on(s) * g(s, 0.) * Full; });
        run(pass, R, end, constant(0.), constant(H), constant(Full));
        built.passes.push_back(std::move(pass));
    }
    const double up{(stretches - 1.) * R}; // where the lane above begins
    {
        Pass pass{{}, H};
        run(pass, begin, 0., constant(0.), constant(H), constant(Full));
        if (how == Inward::Across) {
            run(pass, 0., R, [&](const double s) { return place_of(wall, form, 0, 1, 0., R, s); },
                [&](const double s) { return H + H * g(s, 0.); },
                [&](const double s) { return on(s) * ((1. - g(s, 0.)) * Full + g(s, 0.) * one); });
        } else {
            run(pass, 0., R, constant(0.), constant(H), [&](const double s) { return on(s) * (1. - g(s, 0.)) * Full; });
            if (how == Inward::Closed)
                run(pass, R, 2. * R, [&](const double s) { return place_of(wall, form, 0, 1, R, R, s); },
                    [&](const double s) { return H + H * g(s, R); },
                    [&](const double s) { return on(s) * g(s, R) * one; });
            else {
                run(pass, R, 2. * R, [&](const double s) { return place_of(wall, form, 0, 1, R, R, s); }, constant(H),
                    constant(0.));
                run(pass, 2. * R, 3. * R, constant(n_in), [&](const double s) { return H + H * g(s, 2. * R); },
                    [&](const double s) { return on(s) * g(s, 2. * R) * one; });
            }
        }
        run(pass, L, end, constant(n_in), constant(2. * H), constant(one));
        built.passes.push_back(std::move(pass));
    }
    { // The end of the inner lane's lap above, closing over the climb.
        Pass pass{{}, H};
        run(pass, begin, up, constant(n_in), constant(2. * H), constant(one));
        run(pass, up, L, constant(n_in), constant(2. * H),
            [&](const double s) { return on(s) * (1. - g(s, up)) * one; });
        built.passes.push_back(std::move(pass));
    }
    { // The face above, whole.
        Pass pass{{}, H};
        straight(pass, {begin, 0.}, {end, 0.}, 2. * H, Full);
        built.passes.push_back(std::move(pass));
    }
    need(c, 0, 0, begin, 0., Full * -begin);
    need(c, 0, 0, 0., L, Full * L);
    need(c, 0, 0, L, end, Full * (end - L));
    need(c, 0, 1, begin, end, Full * (end - begin));
    need(c, 1, 1, begin, 0., one * -begin);
    need(c, 1, 1, 0., L, one * L);
    need(c, 1, 1, L, end, one * (end - L));
    read(c, 0, 0, -1.5, L + 1.5);
    read(c, 0, 1, -1.5, L + 1.5);
    read(c, 1, 1, -1.5, L + 1.5);
    face(c, 0, 0, -1.5, L + 1.5);
    face(c, 0, 1, -1.5, L + 1.5);
    built.climb_slope = form.s_curve ? H / R * 3.0148 : H / R;
    built.stretch_meant = (2. * Full + one) * L;
    built.stretch_brought = brought(built, 0., L);
    finish(c);
    return c;
}

// ------------------------------------------------------------------------------------------------------------------------
// The same case with every width k times as wide, its lengths along the wall kept: for the straight cases, whose lines
// all run along the wall or cross it. A piece straight across grows with the width in length and in section.
inline Case widened(const Case &of, const double k, const std::string &name)
{
    Case c{of};
    c.name = name;
    Built &built{c.built};
    for (double &width : c.join.wall.widths)
        width *= k;
    bool across_moves{false};
    for (Pass &pass : built.passes) {
        std::vector<Node> nodes;
        for (std::size_t i = 1; i < pass.nodes.size(); ++i) {
            Node a{pass.nodes[i - 1]}, b{pass.nodes[i]};
            const double before{std::hypot(b.x - a.x, b.y - a.y)};
            a.y *= k, b.y *= k;
            const double after{std::hypot(b.x - a.x, b.y - a.y)};
            const bool across{std::abs(b.x - a.x) < 1e-9};
            const double factor{across || after <= 0. ? k : k * before / after};
            across_moves = across_moves || (across && after > 0. && a.section + b.section > 0.);
            a.section *= factor, b.section *= factor;
            nodes.push_back(a), nodes.push_back(b);
        }
        pass.nodes = nodes;
    }
    if (built.before) {
        const auto before{built.before};
        built.before = [=](const double s, const double n) { return before(s, n / k); };
    }
    for (auto &amount : built.amounts)
        amount.volume *= k, amount.brought *= k;
    for (double &extra : built.line_extra)
        extra *= across_moves ? k * k : k;
    for (auto &line : built.across)
        line.a.y *= k, line.b.y *= k, line.width *= k;
    built.align = -c.join.wall.widths.front() / 2.;
    const bool measured{std::abs(of.built.stretch_brought - brought(of.built, 0., of.built.stretch)) < 1e-9};
    built.stretch_meant *= k;
    built.stretch_brought = measured ? brought(built, 0., built.stretch) : k * built.stretch_brought;
    finish(c);
    return c;
}

} // namespace RouteTest::A3d::Links

#endif // arachne3d_link_cases_hpp_

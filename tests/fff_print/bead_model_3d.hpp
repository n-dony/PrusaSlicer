#ifndef bead_model_3d_hpp_
#define bead_model_3d_hpp_

// Arachne 3D, stage 0: where the plastic of several passes lands, in three dimensions.
// Plan docs/superpowers/plans/2026-12-29-arachne-3d-plan.md rev 3, STEP-02.
//
// Unlike route_bead.hpp, which keeps one height per place, a column here keeps every stretch of its height which is
// filled: a void stays a void and is read as one.
//
// THE RULE
// - Cells: columns of 0.0025 x 0.0025 mm over at least three layers. The layer below (all under the floor) is full. A
//   column is kept as the list of its filled stretches, each with the number of the pass which filled it, so nothing is
//   rounded in height. A void stays a void.
// - Input: passes in order. A pass is a line of points with the nozzle height and the plastic (mm3 per mm) at each, in
//   any direction in plan, and its own layer height h. A path which comes to the same place twice is two passes.
// - The plastic of each 0.01 mm of a pass (plan) or 0.0025 mm (older) is placed so:
//   * Which columns: those whose centre lies within the radius of the nozzle flat, nearest first, measured in plan
//     from the nozzle's axis. Depth does not count for the order.
//   * Up to where: the height T of the path at the point of the pass nearest to that column, not the nozzle's height at
//     that moment. So a climbing pass has a sloped top and nothing is stacked on finished plastic behind the nozzle.
//   * From where: F = the top of the highest filled stretch of the column below T. A cell under plastic is never
//     reached: closed from above stays closed.
//   * Depth, the two answers. Kind: from F up; plastic runs down as deep as the column is free. Strict: from the higher
//     of F and T - h up; plastic goes no lower than one layer height below the nozzle's path, and what lies under that
//     stays a void for good.
//   * A column takes all the plastic it has room for before the next one gets any.
//   * The free side: nothing holds the plastic there. The bead ends where the plastic is used up. The edge is a result
//     of this rule.
//   * Left over: plastic which finds no room under the flat is counted as overflow with its place. Nothing is dropped.
// - Two answers to "does plastic go ahead of the nozzle".
//   Plan: all columns of the rule.
//   Older: nothing goes ahead. Cut in two ways:
//     across the path: a column belongs to the piece of the pass nearest to it. The main cut: it works for any path.
//     across the wall: a column belongs to the piece at the same x. Only on a straight wall along x.
//   A column which lies beside several pieces takes at each at most the share of its room which lies beside that piece
//   or one before it. A pass which turns by more than 60 degrees within the flat has no older reading there (and, cut
//   across the wall, neither has one which turns back in x): it is read in plan there and marked, and its older
//   readings count as missing the bar.
// Together with kind and strict: four readings, six where both cuts exist.
// - Readers: along the wall a column belongs to where its centre is. Across it, on a straight wall along x or y, a
//   column which the border of a lane cuts counts with its share; beside a slant or bent wall it counts where its
//   centre is.
//
// Older may keep a join from passing. It rules one out only together with plan (PROOF).
//
// LIMITS OF THE MODEL (plan, PROOF). It can show that an amount is wrong at a place (a void because a pass brings too
// little, too early or too late; plastic with no room), that a place is closed from above before it is filled, and that
// the nozzle goes into plastic already laid. It cannot show whether plastic runs down into the slot beside a climbing
// bead (it is told both answers), where the free edge of a face ends up (a bad value counts against a join, a good one
// is no evidence for it), nor melt flow, lag of pressure advance, sagging, or plastic pushed aside after it was laid.
// The existing bead models have the same limits and the joint flow values come from them: nothing here rests on a
// print. Plan reading: it judges to about half a percent. Older reading: not where the path goes sideways, where the
// two cuts differ by several percent.
//
// NOT FROZEN (2026-12-29). Two checks of test_bead_model_3d.cpp fail: the replay of the existing plan model, on 3 of the
// 24 ramps (up to 0.006, limit 0.005), and the unbroken line in the older reading across the path on circles of 10 and
// 3 mm radius (0.997 to 0.998 in the upper half of the layer, limit 0.998).
// Error of calculation measured over the known cases, columns of 0.005 against 0.0025 and 0.0025 against 0.00125,
// largest value: plan 0.0049 and 0.0020, older across the path 0.0119 and 0.0166, older across the wall 0.0052 and
// 0.0034.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"

namespace RouteTest::Bead3d {

// All sizes of the printer and of the model.
struct Printer
{
    double flat_diameter{Slic3r::GCode::Routes::NozzleFlatDiameter}; // mm
    double column{0.0025};                                           // mm, the side of a column
    double piece{0.01};                                              // mm of a pass placed at once, plan
    double older_piece{0.0025};                                      // mm, older
};

struct Place
{
    double x, y;
};

struct Node
{
    double x, y;    // mm, in plan
    double z;       // mm, the nozzle over the model's zero
    double section; // mm3 per mm here
};

struct Pass
{
    std::vector<Node> nodes;
    double layer; // mm, the layer height h of this pass
};

enum class Depth { Kind, Strict };
enum class Ahead { Plan, Older };
enum class Cut { Path, Wall }; // of the older reading
struct Reading
{
    Depth depth;
    Ahead ahead;
    // For the tests' control and the replay of the existing model only: fill up to the nozzle's height of the moment
    // instead of the path's at each place.
    bool height_of_moment{false};
    Cut cut{Cut::Path};
};
constexpr std::array<Reading, 4> FourReadings{Reading{Depth::Kind, Ahead::Plan}, Reading{Depth::Kind, Ahead::Older},
    Reading{Depth::Strict, Ahead::Plan}, Reading{Depth::Strict, Ahead::Older}};
// Those of a straight wall along x: the four and the older ones cut across the wall.
constexpr std::array<Reading, 6> SixReadings{FourReadings[0], FourReadings[1], FourReadings[2], FourReadings[3],
    Reading{Depth::Kind, Ahead::Older, false, Cut::Wall}, Reading{Depth::Strict, Ahead::Older, false, Cut::Wall}};
inline const char *name_of(const Reading &reading)
{
    const bool kind{reading.depth == Depth::Kind};
    if (reading.ahead == Ahead::Plan)
        return kind ? "kind plan" : "strict plan";
    if (reading.cut == Cut::Path)
        return kind ? "kind older/path" : "strict older/path";
    return kind ? "kind older/wall" : "strict older/wall";
}

// Where a place of a wall is: `s` mm along it, `n` mm across. A straight wall which runs at `angle` to x through the
// origin, or, with a radius, a circular one whose line n = 0 has that radius and which turns to the side of rising n.
struct Frame
{
    double angle{0.};  // radians
    double radius{0.}; // mm; 0: straight

    Place to_plan(const double s, const double n) const
    {
        if (radius > 0.) {
            const double turn{s / radius};
            return {(radius - n) * std::sin(turn), radius - (radius - n) * std::cos(turn)};
        }
        return {s * std::cos(angle) - n * std::sin(angle), s * std::sin(angle) + n * std::cos(angle)};
    }
    // Returns {s, n}.
    Place to_wall(const Place &at) const
    {
        if (radius > 0.) {
            const double dx{at.x}, dy{at.y - radius};
            return {radius * std::atan2(dx, -dy), radius - std::hypot(dx, dy)};
        }
        return {at.x * std::cos(angle) + at.y * std::sin(angle), -at.x * std::sin(angle) + at.y * std::cos(angle)};
    }
    bool along_x() const { return radius <= 0. && std::abs(angle) < 1e-12; }
};

// What is modelled, in the wall's frame, mm.
struct Region
{
    double s_from, s_to, n_from, n_to;
};

// The strip of a wall a line owns: `width` is its spacing.
struct Lane
{
    double centre, width; // mm across the wall
};

struct Overflow
{
    double s, n;   // mm, the place of the nozzle
    double volume; // mm3
};

// The narrowest gap a pass had to fill: deeper than a layer. A number for the report, no verdict.
struct Gap
{
    double width{0.}, depth{0.}, length{0.}; // mm; all 0: none
};

class Model
{
public:
    // `floor`: all below is full. `align`: an n at which, on a straight wall along x, a column has its border: the
    // lines of the wall then fall on whole columns.
    Model(const Printer &printer, const Frame &frame, const Region &region, const double floor, const double align = 0.) :
        printer{printer}, frame{frame}, floor{floor}
    {
        const double c{printer.column};
        double x_low{1e9}, x_high{-1e9}, y_low{1e9}, y_high{-1e9};
        for (int i = 0; i <= 200; ++i) {
            const double s{region.s_from + (region.s_to - region.s_from) * i / 200.};
            for (const double n : {region.n_from, region.n_to}) {
                const Place at{frame.to_plan(s, n)};
                x_low = std::min(x_low, at.x), x_high = std::max(x_high, at.x);
                y_low = std::min(y_low, at.y), y_high = std::max(y_high, at.y);
            }
        }
        x0 = std::floor(x_low / c + 1e-6) * c;
        y0 = align - std::ceil((align - y_low) / c - 1e-6) * c;
        nx = std::size_t(std::ceil((x_high - x0) / c - 1e-6));
        ny = std::size_t(std::ceil((y_high - y0) / c - 1e-6));
        const std::size_t count{nx * ny};
        top.assign(count, float(floor));
        first.assign(count, None);
        stamp.assign(count, 0);
        away.resize(count), along.resize(count), height.resize(count), half.resize(count), base.resize(count);
        at_s.resize(count), at_n.resize(count);
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i) {
                const Place at{frame.to_wall({x0 + (double(i) + 0.5) * c, y0 + (double(j) + 0.5) * c})};
                at_s[j * nx + i] = float(at.x), at_n[j * nx + i] = float(at.y);
            }
        blocks_x = (nx + Block - 1) / Block;
        highest.assign(blocks_x * ((ny + Block - 1) / Block), float(floor));
        disk = disk_of(printer.flat_diameter / 2., c);
    }

    double column() const { return printer.column; }

    // Plastic which was there before the passes: from `lo` to `hi` wherever `where` gives hi > lo.
    void prefill(const std::function<std::pair<double, double>(double s, double n)> &where)
    {
        for (std::size_t cell = 0; cell < top.size(); ++cell) {
            const auto [lo, hi]{where(at_s[cell], at_n[cell])};
            const float from{std::max(float(lo), top[cell])};
            if (float(hi) <= from)
                continue;
            add(cell, from, float(hi), 0);
            raise(cell, float(hi));
        }
    }

    // A stretch of plastic which was there before the passes and need not reach down to what is under it: {lo, hi}.
    void slab(const std::function<std::pair<double, double>(double s, double n)> &where) { prefill(where); }

    void lay(const Pass &pass, const Reading &reading)
    {
        if (reading.ahead == Ahead::Older && reading.cut == Cut::Wall && !frame.along_x())
            throw std::logic_error("the older reading across the wall needs a straight wall along x");
        layers.push_back(pass.layer);
        const std::uint16_t number{std::uint16_t(layers.size())};
        const std::vector<Segment> segments{segments_of(pass)};
        if (segments.empty())
            return;
        const double length{segments.back().from + segments.back().length};
        stamp_columns(segments, number);

        const bool older{reading.ahead == Ahead::Older};
        const double wanted{older ? printer.older_piece : printer.piece};
        const std::size_t count{std::size_t(std::max(1., std::ceil(length / wanted - 1e-6)))};
        const double piece{length / double(count)};
        std::vector<Piece> pieces(count);
        std::size_t i{0};
        const auto node_at = [&segments, &i](const double s) {
            while (i + 1 < segments.size() && s > segments[i].from + segments[i].length)
                ++i;
            while (i > 0 && s < segments[i].from)
                --i;
            const Segment &segment{segments[i]};
            const double u{std::clamp((s - segment.from) / segment.length, 0., 1.)};
            return Node{segment.a.x + u * (segment.b.x - segment.a.x), segment.a.y + u * (segment.b.y - segment.a.y),
                segment.a.z + u * (segment.b.z - segment.a.z),
                segment.a.section + u * (segment.b.section - segment.a.section)};
        };
        const bool wall_cut{older && reading.cut == Cut::Wall};
        const double forward{segments.back().b.x >= segments.front().a.x ? 1. : -1.};
        for (std::size_t k = 0; k < count; ++k) {
            const Node from{node_at(double(k) * piece)};
            const Node here{node_at((double(k) + 0.5) * piece)};
            const std::size_t segment{i};
            const Node to{node_at(double(k + 1) * piece)};
            bool turned{older && turns(segments, segment)};
            // Cut across the wall a pass has to go on along x.
            if (wall_cut)
                turned = turned || (to.x - from.x) * forward <= 1e-9;
            pieces[k] = {here.x, here.y, here.z, here.section * piece, (double(k) + 0.5) * piece,
                std::min(from.x * forward, to.x * forward), std::max(from.x * forward, to.x * forward), turned};
        }

        std::vector<std::uint32_t> starts;
        std::vector<Beside> beside;
        if (older)
            wall_cut ? columns_across_wall(pieces, forward, starts, beside) :
                       columns_across_path(pieces, piece, starts, beside);

        const double radius{printer.flat_diameter / 2.};
        for (std::size_t k = 0; k < count; ++k) {
            const Piece &here{pieces[k]};
            if (k % sink_every(piece) == 0 || k + 1 == count)
                look_for_sink(here, number);
            double volume{here.volume};
            plastic_in += volume;
            if (older && !here.turned) {
                for (std::uint32_t b = starts[k]; b < starts[k + 1] && volume > Nothing; ++b) {
                    const std::size_t cell{beside[b].cell};
                    // The share of the column which lies beside this piece or one before it.
                    double reached{1.};
                    if (k + 1 < count)
                        reached = wall_cut ?
                            (here.u_to - (forward * column_x(cell) - printer.column / 2.)) / printer.column :
                            (double(k + 1) * piece - (along[cell] - half[cell])) / (2. * half[cell]);
                    deposit(cell, reading, here, number, pass.layer, volume, std::clamp(reached, 0., 1.));
                }
            } else {
                marked = marked || here.turned;
                const long qx{std::lround((here.x - x0) / printer.column * Quarters)};
                const long qy{std::lround((here.y - y0) / printer.column * Quarters)};
                const long ib{long(std::floor(double(qx) / Quarters))}, jb{long(std::floor(double(qy) / Quarters))};
                for (const Offset &offset :
                    (*disk)[std::size_t((qy - jb * Quarters) * Quarters + (qx - ib * Quarters))]) {
                    if (volume <= Nothing)
                        break;
                    const long ci{ib + offset.i}, cj{jb + offset.j};
                    if (ci < 0 || cj < 0 || ci >= long(nx) || cj >= long(ny))
                        continue;
                    const std::size_t cell{std::size_t(cj) * nx + std::size_t(ci)};
                    if (stamp[cell] == number && away[cell] <= radius + printer.column)
                        deposit(cell, reading, here, number, pass.layer, volume, 1.);
                }
            }
            if (volume > Nothing) {
                const Place at{frame.to_wall({here.x, here.y})};
                left_over.push_back({at.x, at.y, volume});
            }
        }
    }

    // The lowest share of the lane's strip between two heights which is filled over any `window` mm of wall between
    // `s_from` and `s_to`.
    double fill(const Lane &lane, const double from_z, const double to_z, const double s_from, const double s_to,
        const double window = 0.3) const
    {
        const Bins bins{strip(lane.centre - lane.width / 2., lane.centre + lane.width / 2., from_z, to_z, s_from, s_to)};
        const std::size_t count{std::max<std::size_t>(1, std::size_t(std::lround(window / printer.column)))};
        double volume{0.}, area{0.}, lowest{1e9};
        for (std::size_t i = 0; i < bins.volume.size(); ++i) {
            volume += bins.volume[i], area += bins.area[i];
            if (i >= count)
                volume -= bins.volume[i - count], area -= bins.area[i - count];
            if (i + 1 >= count && area > 0.)
                lowest = std::min(lowest, volume / area);
        }
        return lowest;
    }

    // mm3 between two heights in a band across the wall and a stretch along it.
    double volume(const double n_from, const double n_to, const double from_z, const double to_z, const double s_from,
        const double s_to) const
    {
        const Bins bins{strip(n_from, n_to, from_z, to_z, s_from, s_to)};
        double result{0.};
        for (const double value : bins.volume)
            result += value;
        return result;
    }

    // mm3 which the passes `of` (by their number, from 1 in the order laid) put between the two surfaces `band` gives,
    // anywhere in the model.
    double within(const std::function<std::pair<double, double>(double s, double n)> &band,
        const std::function<bool(int pass)> &of) const
    {
        double result{0.};
        for (std::size_t cell = 0; cell < top.size(); ++cell) {
            if (first[cell] == None)
                continue;
            std::pair<double, double> range{};
            bool known{false};
            for (std::int32_t k = first[cell]; k != None; k = stretches[std::size_t(k)].next) {
                const Stretch &stretch{stretches[std::size_t(k)]};
                if (stretch.pass == 0 || !of(stretch.pass))
                    continue;
                if (!known)
                    range = band(at_s[cell], at_n[cell]), known = true;
                result += std::max(0., std::min(range.second, double(stretch.hi)) -
                    std::max(range.first, double(stretch.lo)));
            }
        }
        return result * printer.column * printer.column;
    }

    // Per 0.01 mm of wall: how far the plastic reaches across it at the height `z`, towards the low n (`side` -1) or
    // the high n (+1). Not a number where the wall is empty there.
    std::vector<double> edge(const double z, const int side, const double s_from, const double s_to) const
    {
        const double step{0.01};
        std::vector<double> result(std::size_t(std::lround((s_to - s_from) / step)),
            std::numeric_limits<double>::quiet_NaN());
        for (std::size_t cell = 0; cell < top.size(); ++cell) {
            const long bin{long(std::floor((at_s[cell] - s_from) / step))};
            if (bin < 0 || bin >= long(result.size()) || filled(cell, z - 1e-5, z + 1e-5) <= 0.)
                continue;
            const double reach{at_n[cell] + side * footprint(at_s[cell])};
            double &known{result[std::size_t(bin)]};
            if (std::isnan(known) || side * (reach - known) > 0.)
                known = reach;
        }
        return result;
    }

    // mm: the deepest the flat was under the top of plastic which was there.
    double sink() const { return worst_sink; }
    const std::vector<Overflow> &overflow() const { return left_over; }
    double put_in() const { return plastic_in; } // mm3
    double found() const { return plastic_found; }
    bool older_marked() const { return marked; }

    // The narrowest run across the wall of columns into which one pass pushed more than its layer height, between
    // `s_from` and `s_to`. Runs below 0.03 mm are not counted.
    Gap narrowest(const double s_from, const double s_to) const
    {
        constexpr double Step{0.02}, Least{0.03};
        struct Deep
        {
            std::uint16_t pass;
            std::int32_t bin;
            float n, depth;
        };
        std::vector<Deep> deep;
        for (std::size_t cell = 0; cell < top.size(); ++cell) {
            if (at_s[cell] < s_from || at_s[cell] >= s_to)
                continue;
            for (std::int32_t k = first[cell]; k != None; k = stretches[std::size_t(k)].next) {
                const Stretch &stretch{stretches[std::size_t(k)]};
                if (stretch.pass > 0 && stretch.hi - stretch.lo > layers[stretch.pass - 1] + 0.01)
                    deep.push_back({stretch.pass, std::int32_t((at_s[cell] - s_from) / Step), at_n[cell],
                        stretch.hi - stretch.lo});
            }
        }
        std::sort(deep.begin(), deep.end(), [](const Deep &a, const Deep &b) {
            return std::tie(a.pass, a.bin, a.n) < std::tie(b.pass, b.bin, b.n);
        });
        Gap result;
        std::uint16_t best{0};
        const double apart{2.5 * printer.column};
        std::vector<std::pair<std::uint16_t, std::int32_t>> bins;
        for (std::size_t i = 0; i < deep.size();) {
            std::size_t j{i + 1};
            double depth{deep[i].depth};
            while (j < deep.size() && deep[j].pass == deep[i].pass && deep[j].bin == deep[i].bin &&
                deep[j].n - deep[j - 1].n <= apart)
                depth = std::max<double>(depth, deep[j++].depth);
            const double width{deep[j - 1].n - deep[i].n + printer.column};
            if (width >= Least) {
                bins.push_back({deep[i].pass, deep[i].bin});
                if (best == 0 || width < result.width)
                    result.width = width, result.depth = depth, best = deep[i].pass;
            }
            i = j;
        }
        bins.erase(std::unique(bins.begin(), bins.end()), bins.end());
        for (const auto &[pass, bin] : bins)
            result.length += pass == best ? Step : 0.;
        return result;
    }

private:
    static constexpr int Quarters{4}, Block{64};
    static constexpr double Nothing{1e-12}; // mm3
    static constexpr float Unknown{-1e9f};
    static constexpr std::int32_t None{-1};

    // A filled stretch of a column; `next`: the one below it.
    struct Stretch
    {
        float lo, hi;
        std::int32_t next;
        std::uint16_t pass; // 0: there before
    };
    struct Offset
    {
        std::int16_t i, j;
    };
    struct Segment
    {
        Node a, b;
        double from, length; // mm along the pass
        double ux, uy;
    };
    struct Piece
    {
        double x, y, z, volume, s;
        double u_from, u_to; // its stretch of x, mirrored for a pass towards low x
        bool turned;
    };
    // A column which a piece may fill in the older reading.
    struct Beside
    {
        float distance;
        std::uint32_t cell;
    };
    struct Bins
    {
        std::vector<double> volume, area;
    };

    using Disk = std::array<std::vector<Offset>, Quarters * Quarters>;

    // The columns under the flat, nearest first, for a nozzle on each quarter of a column.
    static std::shared_ptr<const Disk> disk_of(const double radius, const double c)
    {
        static std::mutex mutex;
        static std::map<std::pair<double, double>, std::shared_ptr<const Disk>> made;
        const std::lock_guard<std::mutex> lock{mutex};
        std::shared_ptr<const Disk> &result{made[{radius, c}]};
        if (result)
            return result;
        const auto disk{std::make_shared<Disk>()};
        const int reach{int(radius / c) + 2};
        for (int ry = 0; ry < Quarters; ++ry)
            for (int rx = 0; rx < Quarters; ++rx) {
                std::vector<std::pair<float, Offset>> found;
                for (int dj = -reach; dj <= reach; ++dj)
                    for (int di = -reach; di <= reach; ++di) {
                        const double d{std::hypot((di + 0.5) * c - rx * c / Quarters,
                            (dj + 0.5) * c - ry * c / Quarters)};
                        if (d <= radius + 1e-9)
                            found.push_back({float(d), {std::int16_t(di), std::int16_t(dj)}});
                    }
                std::stable_sort(found.begin(), found.end(),
                    [](const auto &a, const auto &b) { return a.first < b.first; });
                std::vector<Offset> &offsets{(*disk)[std::size_t(ry * Quarters + rx)]};
                offsets.reserve(found.size());
                for (const auto &[d, offset] : found)
                    offsets.push_back(offset);
            }
        result = disk;
        return result;
    }

    static std::vector<Segment> segments_of(const Pass &pass)
    {
        std::vector<Segment> segments;
        double from{0.};
        for (std::size_t k = 1; k < pass.nodes.size(); ++k) {
            const Node &a{pass.nodes[k - 1]}, &b{pass.nodes[k]};
            const double length{std::hypot(b.x - a.x, b.y - a.y)};
            if (length <= 1e-9)
                continue;
            segments.push_back({a, b, from, length, (b.x - a.x) / length, (b.y - a.y) / length});
            from += length;
        }
        return segments;
    }

    // Whether the pass turns by more than 60 degrees within the flat of the segment `i`.
    bool turns(const std::vector<Segment> &segments, const std::size_t i) const
    {
        const double radius{printer.flat_diameter / 2.};
        const Segment &here{segments[i]};
        const auto other = [&](const Segment &segment) { return here.ux * segment.ux + here.uy * segment.uy < 0.5; };
        for (std::size_t j = i + 1;
             j < segments.size() && segments[j].from < here.from + here.length + radius; ++j)
            if (other(segments[j]))
                return true;
        for (std::size_t j = i; j-- > 0 && segments[j].from + segments[j].length > here.from - radius;)
            if (other(segments[j]))
                return true;
        return false;
    }

    // Of every column near the pass: the point of the pass nearest to it.
    void stamp_columns(const std::vector<Segment> &segments, const std::uint16_t number)
    {
        const double c{printer.column}, reach{printer.flat_diameter / 2. + c};
        band.clear();
        for (const Segment &segment : segments) {
            const Node &a{segment.a}, &b{segment.b};
            const long j_from{std::max(0L, long(std::floor((std::min(a.y, b.y) - reach - y0) / c)))};
            const long j_to{std::min(long(ny) - 1, long(std::floor((std::max(a.y, b.y) + reach - y0) / c)))};
            const long i_from{std::max(0L, long(std::floor((std::min(a.x, b.x) - reach - x0) / c)))};
            const long i_to{std::min(long(nx) - 1, long(std::floor((std::max(a.x, b.x) + reach - x0) / c)))};
            const float footprint{float(c / 2. * (std::abs(segment.ux) + std::abs(segment.uy)))};
            const double dz{(b.z - a.z) / segment.length};
            for (long j = j_from; j <= j_to; ++j)
                for (long i = i_from; i <= i_to; ++i) {
                    const double px{x0 + (double(i) + 0.5) * c - a.x}, py{y0 + (double(j) + 0.5) * c - a.y};
                    const double t{std::clamp(px * segment.ux + py * segment.uy, 0., segment.length)};
                    const double dx{px - t * segment.ux}, dy{py - t * segment.uy};
                    const float d{float(std::sqrt(dx * dx + dy * dy))};
                    const std::size_t cell{std::size_t(j) * nx + std::size_t(i)};
                    if (d > reach || (stamp[cell] == number && d >= away[cell]))
                        continue;
                    if (stamp[cell] != number) {
                        stamp[cell] = number;
                        band.push_back(std::uint32_t(cell));
                        base[cell] = Unknown;
                    }
                    away[cell] = d;
                    along[cell] = float(segment.from + t);
                    height[cell] = float(a.z + dz * t);
                    half[cell] = footprint;
                }
        }
    }

    double column_x(const std::size_t cell) const { return x0 + (double(cell % nx) + 0.5) * printer.column; }

    // Sorts the columns of the pieces: `starts[k]` to `starts[k + 1]` are those of piece k, nearest first.
    // `of` calls its argument with (piece, distance, cell) for every column of every piece.
    template<class Columns>
    void sorted_columns(const std::size_t pieces, const Columns &of, std::vector<std::uint32_t> &starts,
        std::vector<Beside> &beside) const
    {
        starts.assign(pieces + 1, 0);
        of([&starts](const std::size_t k, float, std::uint32_t) { ++starts[k + 1]; });
        for (std::size_t k = 1; k <= pieces; ++k)
            starts[k] += starts[k - 1];
        beside.resize(starts.back());
        std::vector<std::uint32_t> next(starts.begin(), starts.end() - 1);
        of([&](const std::size_t k, const float distance, const std::uint32_t cell) {
            beside[next[k]++] = {distance, cell};
        });
        for (std::size_t k = 0; k < pieces; ++k)
            std::sort(beside.begin() + starts[k], beside.begin() + starts[k + 1],
                [](const Beside &a, const Beside &b) {
                    return std::tie(a.distance, a.cell) < std::tie(b.distance, b.cell);
                });
    }

    // Older across the path: of every piece the columns of which some lies beside it.
    void columns_across_path(const std::vector<Piece> &pieces, const double piece, std::vector<std::uint32_t> &starts,
        std::vector<Beside> &beside) const
    {
        const double c{printer.column}, radius{printer.flat_diameter / 2.};
        const long last{long(pieces.size()) - 1};
        sorted_columns(pieces.size(), [&](const auto &take) {
            for (const std::uint32_t cell : band) {
                const double x{column_x(cell)}, y{y0 + (double(cell / nx) + 0.5) * c};
                const long from{std::clamp(long(std::floor((along[cell] - half[cell]) / piece + 1e-4)), 0L, last)};
                const long to{std::clamp(long(std::ceil((along[cell] + half[cell]) / piece - 1e-4)) - 1, from, last)};
                for (long k = from; k <= to; ++k) {
                    const double dx{x - pieces[std::size_t(k)].x}, dy{y - pieces[std::size_t(k)].y};
                    const double d{std::sqrt(dx * dx + dy * dy)};
                    if (d <= radius)
                        take(std::size_t(k), float(d), cell);
                }
            }
        }, starts, beside);
    }

    // Older across the wall: of every piece the columns of which some has its x.
    void columns_across_wall(const std::vector<Piece> &pieces, const double forward, std::vector<std::uint32_t> &starts,
        std::vector<Beside> &beside) const
    {
        const double c{printer.column}, radius{printer.flat_diameter / 2.};
        sorted_columns(pieces.size(), [&](const auto &take) {
            for (const std::uint32_t cell : band) {
                const double u{forward * column_x(cell)}, y{y0 + (double(cell / nx) + 0.5) * c};
                // The first piece which reaches into the column.
                std::size_t k{std::size_t(std::partition_point(pieces.begin(), pieces.end(),
                                  [&](const Piece &piece) { return piece.u_to <= u - c / 2. + 1e-4 * c; }) -
                    pieces.begin())};
                for (; k < pieces.size() && pieces[k].u_from < u + c / 2. - 1e-4 * c; ++k) {
                    const double d{std::abs(y - pieces[k].y)};
                    if (d <= radius)
                        take(k, float(d), cell);
                }
            }
        }, starts, beside);
    }

    static std::size_t sink_every(const double piece) { return std::size_t(std::max(1L, std::lround(0.05 / piece))); }

    void add(const std::size_t cell, const float lo, const float hi, const std::uint16_t pass)
    {
        if (first[cell] != None) {
            Stretch &below{stretches[std::size_t(first[cell])]};
            if (below.pass == pass && below.hi == lo) {
                below.hi = hi;
                return;
            }
        }
        stretches.push_back({lo, hi, first[cell], pass});
        first[cell] = std::int32_t(stretches.size() - 1);
    }

    void raise(const std::size_t cell, const float to)
    {
        top[cell] = std::max(top[cell], to);
        float &block{highest[(cell / nx) / Block * blocks_x + (cell % nx) / Block]};
        block = std::max(block, to);
    }

    // Gives the column what it has room for of `volume`. `reached`: the share of its room which may be filled by now
    // (older reading of a column which lies beside several pieces), 1 else.
    void deposit(const std::size_t cell, const Reading &reading, const Piece &piece, const std::uint16_t number,
        const double layer, double &volume, const double reached)
    {
        float to{reading.height_of_moment ? float(piece.z) : height[cell]};
        float from{top[cell]};
        if (reading.depth == Depth::Strict)
            from = std::max(from, float(to - layer));
        if (reached < 1.) {
            if (base[cell] == Unknown)
                base[cell] = from;
            to = float(base[cell] + reached * std::max(0.f, to - base[cell]));
        }
        if (to - from <= 1e-6f)
            return;
        const double area{printer.column * printer.column};
        const double room{double(to) - double(from)};
        const bool all{volume < room * area};
        const float end{all ? float(from + volume / area) : to};
        const double taken{all ? volume : room * area};
        add(cell, from, end, number);
        raise(cell, end);
        volume -= taken;
        plastic_found += taken;
    }

    // The flat against the plastic under it. What this pass laid ahead of the nozzle does not count.
    void look_for_sink(const Piece &here, const std::uint16_t number)
    {
        constexpr double Seen{0.001}; // mm, below this nothing is looked for
        const double c{printer.column}, radius{printer.flat_diameter / 2.};
        worst_sink = std::max(worst_sink, floor - here.z > Seen ? floor - here.z : 0.);
        const float over{float(here.z + Seen)};
        const long i_from{std::max(0L, long(std::floor((here.x - radius - x0) / c)))};
        const long i_to{std::min(long(nx) - 1, long(std::floor((here.x + radius - x0) / c)))};
        const long j_from{std::max(0L, long(std::floor((here.y - radius - y0) / c)))};
        const long j_to{std::min(long(ny) - 1, long(std::floor((here.y + radius - y0) / c)))};
        for (long bj = j_from / Block; bj <= j_to / Block; ++bj)
            for (long bi = i_from / Block; bi <= i_to / Block; ++bi) {
                if (highest[std::size_t(bj) * blocks_x + std::size_t(bi)] <= over ||
                    highest[std::size_t(bj) * blocks_x + std::size_t(bi)] - here.z <= worst_sink)
                    continue;
                for (long j = std::max(j_from, bj * Block); j <= std::min(j_to, bj * Block + Block - 1); ++j)
                    for (long i = std::max(i_from, bi * Block); i <= std::min(i_to, bi * Block + Block - 1); ++i) {
                        const std::size_t cell{std::size_t(j) * nx + std::size_t(i)};
                        if (top[cell] <= over || top[cell] - here.z <= worst_sink ||
                            std::hypot(x0 + (double(i) + 0.5) * c - here.x, y0 + (double(j) + 0.5) * c - here.y) >
                                radius)
                            continue;
                        const bool ahead{stamp[cell] == number && along[cell] > here.s + c};
                        for (std::int32_t k = first[cell]; k != None; k = stretches[std::size_t(k)].next)
                            if (!(ahead && stretches[std::size_t(k)].pass == number)) {
                                worst_sink = std::max(worst_sink, stretches[std::size_t(k)].hi - here.z);
                                break;
                            }
                    }
            }
    }

    // mm of the column filled between two heights.
    double filled(const std::size_t cell, const double from_z, const double to_z) const
    {
        double result{std::max(0., std::min(to_z, floor) - from_z)};
        for (std::int32_t k = first[cell]; k != None; k = stretches[std::size_t(k)].next) {
            const Stretch &stretch{stretches[std::size_t(k)]};
            result += std::max(0., std::min(to_z, double(stretch.hi)) - std::max(from_z, double(stretch.lo)));
        }
        return result;
    }

    bool along_columns() const
    {
        return frame.radius <= 0. && std::abs(std::sin(2. * frame.angle)) < 1e-9;
    }

    // Half of what a column covers along the wall or across it, at `s`.
    double footprint(const double s) const
    {
        const double turn{frame.radius > 0. ? s / frame.radius : frame.angle};
        return printer.column / 2. * (std::abs(std::cos(turn)) + std::abs(std::sin(turn)));
    }

    // Per column width of wall from `s_from`: the plastic in the band and what would fill it. Along the wall a column
    // belongs to where its centre is; across it, one which the border of the band cuts counts with its share.
    Bins strip(const double n_from, const double n_to, const double from_z, const double to_z, const double s_from,
        const double s_to) const
    {
        const double c{printer.column};
        const long count{std::lround((s_to - s_from) / c)};
        Bins bins{std::vector<double>(std::size_t(count), 0.), std::vector<double>(std::size_t(count), 0.)};
        const bool shares{along_columns()};
        for (std::size_t cell = 0; cell < top.size(); ++cell) {
            const double n{at_n[cell]};
            if (n < n_from - c / 2. || n > n_to + c / 2.)
                continue;
            const long bin{long(std::floor((at_s[cell] - s_from) / c + 1e-3))};
            if (bin < 0 || bin >= count)
                continue;
            // On a wall along the columns a lane may cut a column, which then counts with its share. Beside a slant
            // or bent wall the columns are samples: each is where its centre is, as for the rule.
            const double share{shares ?
                    std::clamp((std::min(n + c / 2., n_to) - std::max(n - c / 2., n_from)) / c, 0., 1.) :
                    n < n_from - 1e-5 || n > n_to + 1e-5 ? 0. :
                    n < n_from + 1e-5 || n > n_to - 1e-5 ? 0.5 : 1.};
            if (share <= 1e-4)
                continue;
            bins.volume[std::size_t(bin)] += filled(cell, from_z, to_z) * share * c * c;
            bins.area[std::size_t(bin)] += (to_z - from_z) * share * c * c;
        }
        return bins;
    }

    Printer printer;
    Frame frame;
    double floor;
    double x0, y0;
    std::size_t nx, ny, blocks_x;
    std::vector<float> top, highest;
    std::vector<std::int32_t> first; // of each column its highest stretch
    std::vector<Stretch> stretches;
    std::vector<float> at_s, at_n;
    // Of the pass which is laid.
    std::vector<std::uint16_t> stamp;
    std::vector<float> away, along, height, half, base;
    std::vector<std::uint32_t> band;
    std::shared_ptr<const Disk> disk;
    std::vector<double> layers; // of each pass
    std::vector<Overflow> left_over;
    double worst_sink{0.}, plastic_in{0.}, plastic_found{0.};
    bool marked{false};
};

} // namespace RouteTest::Bead3d

#endif // bead_model_3d_hpp_

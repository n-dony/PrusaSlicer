#ifndef arachne3d_order_hpp_
#define arachne3d_order_hpp_

// Arachne 3D, stage 0, STEP-05: the order of finished layers and the stops it keeps. A test tool: neighbours are told
// by distance. Stages 2 and 3 are written new in src/; this stays as their independent count. It makes no G-code.
//
// THE RULES (plan STEP-05, spec sections 8 and 9). From the second layer on. A part with infill: in, out, in - the
// lower halves from the innermost line outwards, the face at full height, the upper halves inwards - then the infill,
// then the climb onto the innermost line of the layer above. A part of walls only, and a wall over air: all lines at
// full height, outwards ('out') or from the face inwards ('in'), 'in' where the path arrives on the face. The contour's
// wall first, a hole's wall when the infill arrives on it. Islands in turn. Support and skirt inside the layer, after
// walls, at a stop which is there anyway; gap fill and ironing behind their island.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionRole.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/HoleWalls.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteOrder.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"

namespace RouteTest::Order3d {

using namespace Slic3r;
namespace HoleWalls = Slic3r::GCode::HoleWalls;
namespace Routes = Slic3r::GCode::Routes;
using FillLine = Slic3r::GCode::ExtrusionOrder::FillLine;

enum class Reason {
    // walls
    OneLineBesideTop, LaidOnce, OverAir, WallMoved, NoInner, PQClose, StartsAtHole,
    // holes
    HoleNotReached, HoleGrazed, HoleSmall, HoleNoRamp, HoleSolid,
    // infill
    SparsePiece, SolidPiece, TopLine, Monotonic, InfillAway,
    // layer
    Island, Support, Skirt, Brim, Ironing, GapFill, RangeBorder, HeightChange, UnequalFloors, FirstOrLast, CustomGcode,
    // join
    RuledOut, Breaks, Open,
    // a lowered move
    LowNear,
    Other
};

inline const char *name_of(const Reason reason)
{
    switch (reason) {
    case Reason::OneLineBesideTop: return "walls: one line beside a top surface";
    case Reason::LaidOnce: return "walls: line laid once";
    case Reason::OverAir: return "walls: over air";
    case Reason::WallMoved: return "walls: wall moved";
    case Reason::NoInner: return "walls: no unbroken I2 from P to Q";
    case Reason::PQClose: return "walls: P and Q closer than one join";
    case Reason::StartsAtHole: return "walls: layer starts at a hole";
    case Reason::HoleNotReached: return "holes: not reached";
    case Reason::HoleGrazed: return "holes: passed too near";
    case Reason::HoleSmall: return "holes: too small";
    case Reason::HoleNoRamp: return "holes: no room for the ramp";
    case Reason::HoleSolid: return "holes: solid layer";
    case Reason::SparsePiece: return "infill: sparse piece";
    case Reason::SolidPiece: return "infill: bottom or inner solid piece";
    case Reason::TopLine: return "infill: line of a top layer";
    case Reason::Monotonic: return "infill: start fixed by a monotonic pattern";
    case Reason::InfillAway: return "infill: ends away from the wall above";
    case Reason::Island: return "layer: island";
    case Reason::Support: return "layer: support";
    case Reason::Skirt: return "layer: skirt";
    case Reason::Brim: return "layer: brim";
    case Reason::Ironing: return "layer: ironing";
    case Reason::GapFill: return "layer: gap fill";
    case Reason::RangeBorder: return "layer: range border";
    case Reason::HeightChange: return "layer: layer height changes";
    case Reason::UnequalFloors: return "layer: two unequal floors";
    case Reason::FirstOrLast: return "layer: first or last layer";
    case Reason::CustomGcode: return "layer: colour change, pause or custom G-code";
    case Reason::RuledOut: return "join: ruled out";
    case Reason::Breaks: return "join: breaks a limit";
    case Reason::Open: return "join: open";
    case Reason::LowNear: return "walls: a lowered start beside something finished";
    case Reason::Other: break;
    }
    return "other";
}

// ---- What the order works on, from a print (extraction) or made by hand (tests).

struct Island
{
    int id{0};     // the same for the same part on neighbouring layers
    Point shift{}; // of its copy
    std::vector<const ExtrusionEntity *> walls;              // of the contour and whatever shares lines with it
    std::vector<std::vector<const ExtrusionEntity *>> holes; // the walls of holes which share none with it
    std::vector<FillLine> fills;                             // lines of infill as the export would print them
    std::vector<FillLine> gaps, ironing;
    bool monotonic_top{false}; // the top infill keeps its order
};

// A line outside the islands, with the shift of its copy.
struct Shifted
{
    FillLine line;
    Point shift{};
};

struct LayerIn
{
    double z{0.}, height{0.};
    std::vector<Island> islands;
    std::vector<Shifted> support, skirt;
    bool range_border{false}, custom_gcode{false};
};

struct Settings
{
    double link{5.};           // mm, the join length
    double reach_extra{0.05};  // mm, beside half of both widths: neighbours
    double hole_smallest{10.}; // mm, the innermost line of a hole which can be joined
    double flat{0.4};          // mm, nozzle_flat_diameter
    double ramp{3.};           // mm, the wanted length of a hole wall's ramp
    HoleWalls::RampShape shape{};
    // Cases which give no join, with why.
    std::map<std::string, Reason> refused;
    // Cases which give no join at a wide wall only (audit 064, finding 06): the wall joins W1 to W3 by the widest line
    // of the wall, every other case by the two lines it joins.
    std::map<std::string, Reason> refused_wide;
    double wide{0.56}; // mm, midway between the widest lines of the two walls of the tables, 0.45 and 0.67
    // STEP-06: the only forms of the wall and face joins which meet the bar give every change its own stretch: two join
    // lengths for each line of the row on a wall, four for the face join. On shorter loops every form is thrown out.
    bool own_stretch{false};
    // For tests: a way which would get this reason gets none.
    std::optional<Reason> forget;
};

// ---- The finished order.

enum class What { Wall, Infill, GapFill, Support, Skirt, Ironing };
enum class Part { Full, Low, High };

struct Item
{
    What what{What::Wall};
    int island{-1};
    Points path; // as printed, in the print's coordinates
    double width{0.45};
    bool face{false}, hole{false}, small{false}, over_air{false};
    int inset{0};
    int lines{1}; // of its wall
    Part part{Part::Full};
    bool inner{false}; // the innermost line of its wall
    ExtrusionRole role{ExtrusionRole::None};
    const ExtrusionEntity *entity{nullptr};
    double lowered_end{0.}; // mm at its end on which an infill line runs below the layer's height, down to a hole's wall
    double loop{0.};        // mm, of a wall's whole line
    double widest{0.45};    // mm, the widest line of its wall

    double length() const
    {
        double result{0.};
        for (std::size_t i = 1; i < path.size(); ++i)
            result += (path[i] - path[i - 1]).cast<double>().norm();
        return unscaled(result);
    }
};

struct Way
{
    std::optional<std::string> join; // the case
    std::optional<Reason> reason;
    std::string refused; // the case which was not allowed to join here; for a line laid once, why none covers it
    double length{0.};   // mm of travel where there is no join
};

struct LayerOut
{
    double z{0.}, height{0.};
    std::vector<Item> items;
    std::vector<Way> ways; // ways[i] leads to items[i]
    bool top{false}, solid{false};
};

// What a way between two layers depends on, beside the two ends.
struct Change
{
    bool first{false}, height{false}, range{false}, custom{false}, unequal{false};
};

inline double distance_of(const Point &a, const Point &b) { return unscaled((a - b).cast<double>().norm()); }

inline bool is_top(const ExtrusionRole role) { return role == ExtrusionRole::TopSolidInfill; }
inline bool is_solid(const ExtrusionRole role) { return role.is_solid_infill(); }

// The widths a join is judged by: of a climb or a step of a wall the wall's widest line, else the two lines joined.
inline double widest_at(const Item &a, const Item &b, const std::string &id)
{
    const bool wall_join{id == "W1" || id == "W2" || id == "W3"};
    return wall_join ? std::max(a.widest, b.widest) : std::max(a.width, b.width);
}

// The case by which the path goes from the end of `a` to the start of `b`, or none. `up`: b is on the layer above a.
// This is the whole of what a join needs; the order and the count afterwards both ask here.
inline std::optional<std::string> join_case(
    const Item &a, const Item &b, const bool up, const Change &change, const Settings &settings)
{
    const auto allowed = [&a, &b, &settings](const std::string &id) -> std::optional<std::string> {
        if (settings.refused.count(id) != 0)
            return std::nullopt;
        if (settings.refused_wide.count(id) != 0 && widest_at(a, b, id) > settings.wide)
            return std::nullopt;
        const bool wall_join{id == "W1" || id == "W2" || id == "W3"};
        if (settings.own_stretch && (wall_join || id == "F1") &&
            b.loop < (wall_join ? 2. * b.lines : 4.) * settings.link)
            return std::nullopt;
        return id;
    };
    if (a.path.empty() || b.path.empty() || a.island != b.island)
        return std::nullopt;
    for (const Item *item : {&a, &b})
        if (item->what != What::Wall && item->what != What::Infill)
            return std::nullopt;
    const double gap{distance_of(a.path.back(), b.path.front())};
    const double reach{(a.width + b.width) / 2. + settings.reach_extra};
    // A loop too small for a join can be the last of its wall only.
    if (a.what == What::Wall && a.small)
        return std::nullopt;
    if (!up) {
        if (change.unequal && (a.part != Part::Full || b.part != Part::Full))
            return std::nullopt;
        if (gap > reach)
            return std::nullopt;
        // Between two lines of infill, and from a wall onto the infill beside it: no case models these.
        if (a.what == What::Infill && b.what == What::Infill)
            return std::string{"infill"};
        if (a.what == What::Infill)
            return b.hole ? allowed("F5") : std::nullopt;
        if (b.what == What::Infill)
            return a.hole ? allowed("F5") : std::optional<std::string>{"to-infill"};
        if (a.hole != b.hole)
            return std::nullopt;
        // The lower lap of the innermost line runs from P to Q only and has to hold a join.
        if (a.part == Part::Low && a.inner && a.length() < settings.link)
            return std::nullopt;
        if (a.part != b.part)
            return allowed("F1");
        // Between two lines on one half floor: from I2 as F3 has it, else a step at half height.
        if (a.part == Part::Low && a.inner)
            return allowed("F3");
        if (a.part != Part::Full)
            return allowed("W3 half");
        return allowed("W3");
    }
    if (change.first || change.height || change.range || change.custom)
        return std::nullopt;
    if (a.over_air && b.over_air)
        return std::nullopt;
    if (change.unequal && b.part != Part::Full)
        return std::nullopt;
    if (b.what != What::Wall)
        return std::nullopt;
    if (a.what == What::Infill) {
        if (gap > reach)
            return std::nullopt;
        if (b.part == Part::Low && b.inner)
            return allowed("F4");
        return b.face && b.lines == 1 ? allowed("F8") : std::nullopt;
    }
    // The climb goes on along the same line, which may have moved by half a lane.
    if (gap > a.width / 2.)
        return std::nullopt;
    if (a.part != Part::Full || b.part != Part::Full)
        return std::nullopt;
    if (a.lines == 1 && b.lines == 1)
        return allowed("W4");
    if (a.face && b.face)
        return allowed("W1");
    return a.inner && b.inner ? allowed("W2") : std::nullopt;
}

namespace detail {

// A line of a wall as the order reads it.
struct Wall
{
    const ExtrusionEntity *entity{nullptr};
    Points points; // closed: the first again at the end
    bool closed{false}, face{false};
    double width{0.45}, length{0.}, over_air{0.};
    int inset{0};
};

inline Wall wall_of(const ExtrusionEntity &entity, const Point &shift)
{
    Wall wall;
    wall.entity = &entity;
    double length{0.}, width{0.}, over{0.};
    bool first{true};
    for (const ExtrusionPath *path : Routes::paths_of(entity)) {
        const double own{unscaled(path->polyline.length())};
        length += own, width += own * path->width();
        if (path->role().is_bridge())
            over += own;
        if (first) {
            wall.inset = path->attributes().perimeter_index.value_or(path->role().is_external_perimeter() ? 0 : 1);
            wall.face = path->role().is_external_perimeter();
            first = false;
        }
        for (const Point &point : path->polyline.points)
            if (wall.points.empty() || wall.points.back() != point + shift)
                wall.points.push_back(point + shift);
    }
    wall.length = length;
    wall.width = length > 0. ? width / length : 0.45;
    wall.over_air = length > 0. ? over / length : 0.;
    wall.closed = wall.points.size() > 2 && distance_of(wall.points.front(), wall.points.back()) < 0.05;
    return wall;
}

struct Near
{
    double distance{std::numeric_limits<double>::infinity()}, at{0.}; // mm, mm along the line
    Point point{};
};

// The place of a polyline nearest to `from`.
inline Near nearest(const Points &points, const Point &from)
{
    Near result;
    double along{0.};
    for (std::size_t i = 1; i < points.size(); ++i) {
        const Vec2d a{points[i - 1].cast<double>()}, b{points[i].cast<double>()}, p{from.cast<double>()};
        const Vec2d d{b - a};
        const double squared{d.squaredNorm()};
        const double u{squared > 0. ? std::clamp((p - a).dot(d) / squared, 0., 1.) : 0.};
        const Vec2d foot{a + u * d};
        const double distance{unscaled((p - foot).norm())};
        if (distance < result.distance)
            result = {distance, along + u * unscaled(std::sqrt(squared)), Point(coord_t(std::llround(foot.x())),
                                                                              coord_t(std::llround(foot.y())))};
        along += unscaled(std::sqrt(squared));
    }
    if (points.size() == 1)
        result = {distance_of(points.front(), from), 0., points.front()};
    return result;
}

// The point `at` mm along a polyline.
inline Point point_at(const Points &points, double at)
{
    for (std::size_t i = 1; i < points.size(); ++i) {
        const double length{distance_of(points[i - 1], points[i])};
        if (at <= length || i + 1 == points.size()) {
            const double u{length > 0. ? std::clamp(at / length, 0., 1.) : 0.};
            return points[i - 1] + ((points[i] - points[i - 1]).cast<double>() * u).cast<coord_t>();
        }
        at -= length;
    }
    return points.empty() ? Point{0, 0} : points.front();
}

// The piece of a polyline from `from` to `to` mm along it.
inline Points piece(const Points &points, const double from, const double to)
{
    Points result{point_at(points, from)};
    double along{0.};
    for (std::size_t i = 1; i < points.size(); ++i) {
        along += distance_of(points[i - 1], points[i]);
        if (along > from && along < to)
            result.push_back(points[i]);
    }
    result.push_back(point_at(points, to));
    return result;
}

// One lap of a closed line from the place nearest to `from`; an open line from its nearer end.
inline Points lap(const Wall &wall, const Point &from)
{
    if (!wall.closed) {
        Points result{wall.points};
        if (distance_of(result.back(), from) < distance_of(result.front(), from))
            std::reverse(result.begin(), result.end());
        return result;
    }
    const double at{nearest(wall.points, from).at};
    Points result{piece(wall.points, at, wall.length + 1.)};
    const Points head{piece(wall.points, 0., at)};
    result.insert(result.end(), head.begin() + 1, head.end());
    return result;
}

// Whether two lines lie beside each other somewhere.
inline bool neighbours(const Wall &a, const Wall &b, const double extra)
{
    const double reach{(a.width + b.width) / 2. + extra};
    BoundingBox of_a(a.points), of_b(b.points);
    of_b.offset(scaled(reach));
    if (!of_a.overlap(of_b))
        return false;
    const double length{a.length};
    for (double at = 0.; at <= length; at += 1.)
        if (nearest(b.points, point_at(a.points, at)).distance <= reach)
            return true;
    return false;
}

// The lines of a wall as one path through them, from one end of their row to the other (from the innermost towards the
// face where there is one face), broken where no unvisited line lies beside the last one.
inline std::vector<std::vector<std::size_t>> chains(
    const std::vector<Wall> &walls, const Point &from, const double extra)
{
    std::vector<std::vector<bool>> beside(walls.size(), std::vector<bool>(walls.size(), false));
    for (std::size_t i = 0; i < walls.size(); ++i)
        for (std::size_t j = i + 1; j < walls.size(); ++j)
            beside[i][j] = beside[j][i] = std::abs(walls[i].inset - walls[j].inset) <= 1 &&
                (neighbours(walls[i], walls[j], extra) || neighbours(walls[j], walls[i], extra));
    std::vector<bool> used(walls.size(), false);
    std::vector<std::vector<std::size_t>> result;
    const auto free_neighbours = [&](const std::size_t line) {
        std::size_t count{0};
        for (std::size_t i = 0; i < walls.size(); ++i)
            count += !used[i] && beside[line][i];
        return count;
    };
    for (std::size_t done = 0; done < walls.size();) {
        // A new chain starts at an end of a row where there is one: of the ends the innermost, of these the one nearest
        // to where the path is. A wall with two faces has a face at each end and is walked from the nearer one.
        std::size_t start{walls.size()};
        bool at_end{false};
        for (std::size_t i = 0; i < walls.size(); ++i) {
            if (used[i])
                continue;
            const bool end{free_neighbours(i) <= 1};
            if (start == walls.size() || (end && !at_end) ||
                (end == at_end &&
                    (walls[i].inset > walls[start].inset ||
                        (walls[i].inset == walls[start].inset &&
                            nearest(walls[i].points, from).distance < nearest(walls[start].points, from).distance))))
                start = i, at_end = end;
        }
        result.push_back({});
        for (std::size_t at = start; at != walls.size();) {
            used[at] = true, ++done;
            result.back().push_back(at);
            // On along the row: the neighbour with the fewest ways further, so that none is left behind.
            std::size_t next{walls.size()};
            for (std::size_t i = 0; i < walls.size(); ++i)
                if (!used[i] && beside[at][i] &&
                    (next == walls.size() || free_neighbours(i) < free_neighbours(next) ||
                        (free_neighbours(i) == free_neighbours(next) && walls[i].inset < walls[next].inset)))
                    next = i;
            at = next;
        }
    }
    return result;
}

// Whether a nozzle lowered on one line cannot pass the other where that stands higher.
inline bool within_nozzle(const Wall &a, const Wall &b, const double flat)
{
    BoundingBox of_a(a.points), of_b(b.points);
    of_b.offset(scaled(Routes::clearance(flat, b.width)));
    if (!of_a.overlap(of_b))
        return false;
    std::vector<Routes::LoweredSegment> lowered;
    for (std::size_t i = 1; i < a.points.size(); ++i)
        lowered.push_back({unscaled(a.points[i - 1]), unscaled(a.points[i]), 0.});
    std::vector<Routes::FinishedLine> standing;
    for (std::size_t i = 1; i < b.points.size(); ++i)
        standing.push_back({unscaled(b.points[i - 1]), unscaled(b.points[i]), b.width, 1.});
    return !Routes::stays_clear(lowered, standing, flat);
}

// The rows gathered into groups which have to be laid together: all lower halves of a group before anything of it
// stands higher.
inline std::vector<std::vector<std::vector<std::size_t>>> groups(
    const std::vector<Wall> &walls, const std::vector<std::vector<std::size_t>> &rows, const double flat)
{
    std::vector<std::size_t> of(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i)
        of[i] = i;
    for (std::size_t i = 0; i < rows.size(); ++i)
        for (std::size_t j = i + 1; j < rows.size(); ++j) {
            if (of[i] == of[j])
                continue;
            bool near{false};
            for (const std::size_t a : rows[i])
                for (const std::size_t b : rows[j])
                    near = near || within_nozzle(walls[a], walls[b], flat) || within_nozzle(walls[b], walls[a], flat);
            if (near) {
                const std::size_t from{of[j]}, to{of[i]};
                for (std::size_t &group : of)
                    if (group == from)
                        group = to;
            }
        }
    std::vector<std::vector<std::vector<std::size_t>>> result;
    std::vector<std::size_t> named;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const std::size_t found(std::find(named.begin(), named.end(), of[i]) - named.begin());
        if (found == named.size()) {
            named.push_back(of[i]);
            result.push_back({});
        }
        result[found].push_back(rows[i]);
    }
    return result;
}

// The distance from a place to the nearest of the lines named, and that point.
inline Near nearest_of(const std::vector<Wall> &walls, const std::vector<std::size_t> &lines, const Point &from)
{
    Near result;
    for (const std::size_t line : lines)
        if (const Near near{nearest(walls[line].points, from)}; near.distance < result.distance)
            result = near;
    return result;
}

// Puts rows into the order in which each is the nearest to where the one before is, from `from` on.
inline void by_nearest(const std::vector<Wall> &walls, std::vector<std::vector<std::size_t>> &rows,
    const std::size_t first, Point from)
{
    for (std::size_t i = first; i < rows.size(); ++i) {
        std::size_t best{i};
        for (std::size_t j = i + 1; j < rows.size(); ++j)
            if (nearest_of(walls, rows[j], from).distance < nearest_of(walls, rows[best], from).distance)
                best = j;
        std::swap(rows[i], rows[best]);
        from = nearest_of(walls, rows[i], from).point;
    }
}

// The lines of infill as printed, one after the other from the first end named, each next the one which ends nearest.
struct Run
{
    std::vector<std::pair<std::size_t, bool>> order; // line, from its other end
    std::size_t breaks{0};
    double end_to_wall{std::numeric_limits<double>::infinity()};
};

inline Run run_from(const std::vector<Points> &lines, const std::vector<double> &widths, const std::size_t first,
    const bool reversed, const double extra)
{
    Run run;
    std::vector<bool> used(lines.size(), false);
    std::size_t at{first};
    bool turned{reversed};
    for (std::size_t n = 0; n < lines.size(); ++n) {
        used[at] = true;
        run.order.push_back({at, turned});
        const Point end{turned ? lines[at].front() : lines[at].back()};
        double best{std::numeric_limits<double>::infinity()};
        std::size_t next{lines.size()};
        bool other{false};
        for (std::size_t i = 0; i < lines.size(); ++i) {
            if (used[i])
                continue;
            const double front{(lines[i].front() - end).cast<double>().squaredNorm()};
            const double back{(lines[i].back() - end).cast<double>().squaredNorm()};
            if (front < best)
                best = front, next = i, other = false;
            if (back < best)
                best = back, next = i, other = true;
        }
        if (next == lines.size())
            break;
        if (unscaled(std::sqrt(best)) > (widths[at] + widths[next]) / 2. + extra)
            ++run.breaks;
        at = next, turned = other;
    }
    return run;
}

// What stands of the lines laid: all but the lower halves and where an infill line goes down to a hole's wall.
inline std::vector<Routes::FinishedLine> standing_of(const std::vector<Item> &items, const double z)
{
    std::vector<Routes::FinishedLine> result;
    for (const Item &item : items) {
        if (item.part == Part::Low)
            continue;
        const Points path{
            item.lowered_end > 0. ? piece(item.path, 0., std::max(0., item.length() - item.lowered_end)) : item.path};
        for (std::size_t i = 1; i < path.size(); ++i)
            result.push_back({unscaled(path[i - 1]), unscaled(path[i]), item.width, z});
    }
    return result;
}

// A face join from a lower half: the path steps onto the face and climbs there, so the face begins low over two join
// lengths (the case of F1). Whether nothing finished stands within the nozzle's reach there.
inline bool face_begins_clear(const LayerOut &out, const Item &face, const Settings &settings)
{
    const Points start{piece(face.path, 0., std::min(face.length(), 2. * settings.link))};
    std::vector<Routes::LoweredSegment> low;
    for (std::size_t i = 1; i < start.size(); ++i)
        low.push_back({unscaled(start[i - 1]), unscaled(start[i]), out.z - out.height / 2.});
    return Routes::stays_clear(low, standing_of(out.items, out.z), settings.flat);
}

} // namespace detail

// The order of the layers given, which follow each other: the first of them is the second layer of the print.
class Ordering
{
public:
    explicit Ordering(const Settings &settings) : settings{settings} {}

    LayerOut add(const LayerIn &layer);

private:
    using Wall = detail::Wall;

    // Puts an item behind the last: by a join where one reaches it, else with `why`.
    void put(LayerOut &out, Item item, const Reason why);
    // `group`: the rows of lines which a lowered nozzle cannot pass one by one. `q` is taken by value: it may be the
    // end of the last line, which changes while the group is laid.
    void walls(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
        const std::vector<std::vector<std::size_t>> &group, Point q, bool infill, bool over_air, bool hole, Reason why);
    void island_of(LayerOut &out, const LayerIn &layer, const Island &island);
    void outside(LayerOut &out, const LayerIn &layer);
    Item item_of(const Island &island, const Wall &wall, Points path, Part part, bool inner, int lines, bool hole) const;
    Item fill_item(const Island &island, const FillLine &line, const bool flipped) const;

    const Settings &settings;
    std::optional<Item> last;
    bool up{true};
    Change change{};
    double previous_height{0.};
    std::vector<int> turn; // of the islands on the layer before
    bool started{false};
};

inline void Ordering::put(LayerOut &out, Item item, const Reason why)
{
    Way way;
    Change now{change};
    now.first = !last;
    if (last)
        way.join = join_case(*last, item, up, now, settings);
    // The one join which lays a wall's line low from its start: it may not go by another part's finished wall.
    const bool face_near{way.join && *way.join == "F1" && last->part == Part::Low && item.part == Part::Full &&
        !detail::face_begins_clear(out, item, settings)};
    if (face_near)
        way.join.reset();
    if (!way.join) {
        way.length = last && !last->path.empty() && !item.path.empty() ?
            distance_of(last->path.back(), item.path.front()) :
            0.;
        Settings any{settings};
        any.refused.clear();
        any.refused_wide.clear();
        any.own_stretch = false;
        Reason reason{why};
        // What is never part of the path keeps the way behind it too.
        if (last)
            switch (last->what) {
            case What::Support: reason = Reason::Support; break;
            case What::Skirt: reason = Reason::Skirt; break;
            case What::GapFill: reason = Reason::GapFill; break;
            case What::Ironing: reason = Reason::Ironing; break;
            default: break;
            }
        if (face_near) {
            reason = Reason::LowNear;
            way.refused = "F1";
        } else if (const auto refused{last ? join_case(*last, item, up, now, any) : std::nullopt}) {
            if (const auto named{settings.refused.find(*refused)}; named != settings.refused.end()) {
                reason = named->second;
                way.refused = *refused;
            } else if (const auto wide{settings.refused_wide.find(*refused)};
                       wide != settings.refused_wide.end() && widest_at(*last, item, *refused) > settings.wide) {
                reason = wide->second;
                way.refused = *refused + ", wide wall";
            } else {
                reason = Reason::RuledOut;
                way.refused = *refused + ", loop too short for the form which meets the bar";
            }
        } else if (!last)
            reason = Reason::FirstOrLast;
        else if (up && now.custom)
            reason = Reason::CustomGcode;
        else if (up && now.range)
            reason = Reason::RangeBorder;
        else if (up && now.height)
            reason = Reason::HeightChange;
        else if (last->island != item.island && last->island >= 0 && item.island >= 0)
            reason = Reason::Island;
        else if (up && last->over_air && item.over_air)
            reason = Reason::OverAir;
        else if (now.unequal && item.part != Part::Full)
            reason = Reason::UnequalFloors;
        // Why a line laid once is not joined: its loop, or where it lies.
        if (reason == Reason::LaidOnce && way.refused.empty() && last && !last->path.empty() && !item.path.empty())
            way.refused = last->small ? "from a loop too short for a join" :
                distance_of(last->path.back(), item.path.front()) > (last->width + item.width) / 2. + settings.reach_extra ?
                                        "out of reach" :
                                        "no case covers it";
        if (settings.forget && *settings.forget == reason)
            reason = Reason::Other;
        way.reason = reason;
    }
    up = false;
    last = item;
    out.ways.push_back(std::move(way));
    out.items.push_back(std::move(item));
}

inline Item Ordering::item_of(const Island &island, const Wall &wall, Points path, const Part part, const bool inner,
    const int lines, const bool hole) const
{
    Item item;
    item.what = What::Wall;
    item.island = island.id;
    item.path = std::move(path);
    item.width = wall.width;
    item.face = wall.face;
    item.hole = hole;
    item.small = wall.closed && wall.length < 2. * settings.link;
    item.over_air = wall.over_air > 0.5;
    item.inset = wall.inset;
    item.lines = lines;
    item.part = part;
    item.inner = inner;
    item.entity = wall.entity;
    item.loop = wall.length;
    return item;
}

inline Item Ordering::fill_item(const Island &island, const FillLine &line, const bool flipped) const
{
    Item item;
    item.what = What::Infill;
    item.island = island.id;
    Points points;
    double width{0.45};
    const auto paths{Routes::paths_of(*line.entity)};
    for (const ExtrusionPath *path : paths) {
        for (const Point &point : path->polyline.points)
            points.push_back(point + island.shift);
        width = path->width();
    }
    if (flipped)
        std::reverse(points.begin(), points.end());
    item.path = std::move(points);
    item.width = width;
    item.role = line.entity->role();
    item.entity = line.entity;
    return item;
}

// The lines of one group, its rows running from the innermost line to the face. `q`: where the infill starts.
inline void Ordering::walls(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
    const std::vector<std::vector<std::size_t>> &group, const Point q, const bool infill, const bool over_air,
    const bool hole, const Reason why)
{
    struct Laid
    {
        std::size_t line;
        int count;      // of its row
        bool innermost; // of its row
        double widest;  // of its row, mm
    };
    const auto widest_of = [&lines](const std::vector<std::size_t> &row) {
        double result{0.};
        for (const std::size_t line : row)
            result = std::max(result, lines[line].width);
        return result;
    };
    std::vector<std::vector<std::size_t>> rows{group};
    detail::by_nearest(lines, rows, 1, detail::nearest_of(lines, rows.front(), q).point);
    std::vector<Laid> lower, faces;
    std::size_t lines_of_group{0};
    for (const std::vector<std::size_t> &row : rows)
        for (std::size_t i = 0; i < row.size(); ++i, ++lines_of_group)
            (lines[row[i]].face ? faces : lower).push_back({row[i], int(row.size()), i == 0, widest_of(row)});

    // A hole's wall is entered where the infill arrives on it, the contour's where the path is.
    const auto at = [this, &q]() { return last && !last->path.empty() ? last->path.back() : q; };
    // The reason of the first way into the wall is the caller's; between its own lines it is the line laid once.
    Reason reason{why};
    const auto add = [&](const Laid &laid, Points path, const Part part) {
        Item item{item_of(island, lines[laid.line], std::move(path), part, laid.innermost, laid.count, hole)};
        item.widest = laid.widest;
        put(out, std::move(item), reason);
        reason = Reason::LaidOnce;
    };
    if (infill && !over_air && lines_of_group > 1 && !lower.empty()) {
        // In, out, in: the lower halves of all lines which are no face, then the faces, then the upper halves, so that
        // no lowered pass goes by what stands higher. The first line's lower lap runs from P, where the path arrives,
        // to Q.
        const Wall &inner{lines[lower.front().line]};
        const Point here{!hole && last && !last->path.empty() ? last->path.back() : q};
        detail::Near p{detail::nearest(inner.points, here)};
        const detail::Near stop{detail::nearest(inner.points, q)};
        // After a travel the path is free to choose P: the nearest place of the line, one join length or more from Q.
        const bool arrives{last && p.distance <= inner.width + settings.reach_extra};
        if (!hole && !arrives && inner.closed && inner.length > 2. * settings.link) {
            const double ahead{std::fmod(stop.at - p.at + inner.length, inner.length)};
            if (std::min(ahead, inner.length - ahead) < settings.link) {
                const double before{std::fmod(stop.at - settings.link + inner.length, inner.length)};
                const double after{std::fmod(stop.at + settings.link, inner.length)};
                const Point from{last && !last->path.empty() ? last->path.back() : q};
                p.at = distance_of(detail::point_at(inner.points, before), from) <=
                        distance_of(detail::point_at(inner.points, after), from) ?
                    before :
                    after;
            }
        }
        Points low;
        if ((hole || !last) && inner.closed)
            low = detail::lap(inner, here); // a whole lap: at a hole, and where nothing is printed before
        else if (inner.closed) {
            // From P to Q the shorter way round.
            const double ahead{std::fmod(stop.at - p.at + inner.length, inner.length)};
            Points doubled{inner.points};
            doubled.insert(doubled.end(), inner.points.begin() + 1, inner.points.end());
            if (ahead <= inner.length - ahead)
                low = detail::piece(doubled, p.at, p.at + ahead);
            else {
                low = detail::piece(doubled, stop.at, stop.at + inner.length - ahead);
                std::reverse(low.begin(), low.end());
            }
        } else {
            low = detail::piece(inner.points, std::min(p.at, stop.at), std::max(p.at, stop.at));
            if (p.at > stop.at)
                std::reverse(low.begin(), low.end());
        }
        add(lower.front(), std::move(low), Part::Low);
        // Where the lap is too short for a join the count says so at the next way.
        if (out.items.back().length() < settings.link)
            reason = Reason::PQClose;
        for (std::size_t i = 1; i < lower.size(); ++i)
            add(lower[i], detail::lap(lines[lower[i].line], at()), Part::Low);
        for (const Laid &face : faces)
            add(face, detail::lap(lines[face.line], at()), Part::Full);
        for (std::size_t i = lower.size(); i-- > 1;)
            add(lower[i], detail::lap(lines[lower[i].line], at()), Part::High);
        // The last lap ends at Q: it starts there.
        add(lower.front(), detail::lap(inner, q), Part::High);
        return;
    }
    // All lines at full height: from the face inwards where the path arrives on it, else outwards.
    detail::by_nearest(lines, rows, 0, at());
    for (const std::vector<std::size_t> &row : rows) {
        const Wall &outer{lines[row.back()]};
        const bool in{!over_air && detail::nearest(outer.points, at()).distance <= outer.width / 2. + 0.01};
        for (std::size_t i = 0; i < row.size(); ++i) {
            const std::size_t k{in ? row.size() - 1 - i : i};
            add({row[k], int(row.size()), k == 0, widest_of(row)}, detail::lap(lines[row[k]], at()), Part::Full);
        }
    }
}

inline void Ordering::island_of(LayerOut &out, const LayerIn &layer, const Island &island)
{
    std::vector<Wall> contour;
    for (const ExtrusionEntity *entity : island.walls)
        if (Wall wall{detail::wall_of(*entity, island.shift)}; wall.points.size() > 1)
            contour.push_back(std::move(wall));

    // The lines of infill in the frame of the print.
    std::vector<Points> fill_points;
    std::vector<double> fill_widths;
    std::vector<const FillLine *> fill_lines;
    bool top{false}, solid{false}, sparse{false};
    for (const FillLine &line : island.fills) {
        const Item item{fill_item(island, line, line.flipped)};
        if (item.path.size() < 2)
            continue;
        fill_points.push_back(item.path);
        fill_widths.push_back(item.width);
        fill_lines.push_back(&line);
        top = top || is_top(item.role);
        solid = solid || is_solid(item.role);
        sparse = sparse || !is_solid(item.role);
    }
    out.top = out.top || top;
    out.solid = out.solid || solid;
    const bool infill{!fill_points.empty()};
    const Point here{last && !last->path.empty() ? last->path.back() :
            !contour.empty()                     ? contour.front().points.front() :
                                                   Point{0, 0}};
    // The walls of holes. A hole whose wall a lowered nozzle cannot pass beside the contour's is one wall group with it
    // (spec section 2); two such holes are one.
    std::vector<std::vector<Wall>> sets;
    for (const auto &hole : island.holes) {
        sets.push_back({});
        for (const ExtrusionEntity *entity : hole)
            if (Wall wall{detail::wall_of(*entity, island.shift)}; wall.points.size() > 1)
                sets.back().push_back(std::move(wall));
    }
    const auto near = [this](const std::vector<Wall> &a, const std::vector<Wall> &b) {
        for (const Wall &of_a : a)
            for (const Wall &of_b : b)
                if (detail::within_nozzle(of_a, of_b, settings.flat) || detail::within_nozzle(of_b, of_a, settings.flat))
                    return true;
        return false;
    };
    for (bool moved{true}; moved;) {
        moved = false;
        for (std::vector<Wall> &set : sets)
            if (!set.empty() && near(set, contour)) {
                contour.insert(contour.end(), set.begin(), set.end());
                set.clear();
                moved = true;
            }
    }
    for (std::size_t i = 0; i < sets.size(); ++i)
        for (std::size_t j = i + 1; j < sets.size(); ++j)
            if (!sets[i].empty() && !sets[j].empty() && near(sets[i], sets[j])) {
                sets[i].insert(sets[i].end(), sets[j].begin(), sets[j].end());
                sets[j].clear();
                j = i; // the set has grown: look again
            }

    bool over_air{false};
    for (const Wall &wall : contour)
        over_air = over_air || wall.over_air > 0.5;
    const std::vector<std::vector<std::size_t>> chains{detail::chains(contour, here, settings.reach_extra)};

    // Where the infill starts and in which order it runs: from an end beside the innermost line, with the fewest
    // breaks, ending beside that line where the pieces allow it.
    detail::Run run;
    if (infill) {
        const Wall *inner{chains.empty() ? nullptr : &contour[chains.front().front()]};
        const bool fixed{island.monotonic_top && top};
        if (fixed) {
            for (std::size_t i = 0; i < fill_points.size(); ++i) {
                run.order.push_back({i, false});
                if (i > 0 &&
                    distance_of(fill_points[i - 1].back(), fill_points[i].front()) >
                        (fill_widths[i - 1] + fill_widths[i]) / 2. + settings.reach_extra)
                    ++run.breaks;
            }
        } else {
            // The ends to start from: those beside the innermost line, spread over them; else the nearest to here.
            std::vector<std::pair<std::size_t, bool>> starts;
            for (std::size_t i = 0; i < fill_points.size() && inner != nullptr; ++i)
                for (const bool turned : {false, true}) {
                    const Point &end{turned ? fill_points[i].back() : fill_points[i].front()};
                    if (detail::nearest(inner->points, end).distance <=
                        (inner->width + fill_widths[i]) / 2. + settings.reach_extra)
                        starts.push_back({i, turned});
                }
            if (starts.empty()) {
                std::pair<std::size_t, bool> best{0, false};
                double distance{std::numeric_limits<double>::infinity()};
                for (std::size_t i = 0; i < fill_points.size(); ++i)
                    for (const bool turned : {false, true}) {
                        const double own{distance_of(turned ? fill_points[i].back() : fill_points[i].front(), here)};
                        if (own < distance)
                            distance = own, best = {i, turned};
                    }
                starts.push_back(best);
            }
            constexpr std::size_t Tried{12};
            const std::size_t step{std::max<std::size_t>(1, starts.size() / Tried)};
            double best_score{std::numeric_limits<double>::infinity()};
            for (std::size_t i = 0; i < starts.size(); i += step) {
                detail::Run tried{detail::run_from(
                    fill_points, fill_widths, starts[i].first, starts[i].second, settings.reach_extra)};
                const auto [line, turned]{tried.order.back()};
                const Point end{turned ? fill_points[line].front() : fill_points[line].back()};
                tried.end_to_wall = inner != nullptr ? detail::nearest(inner->points, end).distance : 0.;
                const auto [first, back]{tried.order.front()};
                const Point start{back ? fill_points[first].back() : fill_points[first].front()};
                double p_to_q{inner != nullptr ?
                        std::abs(detail::nearest(inner->points, start).at - detail::nearest(inner->points, here).at) :
                        0.};
                if (inner != nullptr && inner->closed)
                    p_to_q = std::min(p_to_q, inner->length - p_to_q);
                // Breaks first, then an end beside the wall, then room for a join between P and Q.
                const double score{double(tried.breaks) * 1e6 +
                    (inner != nullptr && tried.end_to_wall > inner->width + settings.reach_extra ? 1e3 : 0.) +
                    (p_to_q < settings.link ? 1. : 0.)};
                if (score < best_score)
                    best_score = score, run = std::move(tried);
            }
        }
    }
    Point q{here};
    if (!run.order.empty()) {
        const auto [line, turned]{run.order.front()};
        q = turned ? fill_points[line].back() : fill_points[line].front();
    }

    // Why a way into this island's first wall has no join, where nothing of the layer itself tells.
    const bool one_beside_top{contour.size() == 1 && top};
    const Reason into{!last || !up             ? Reason::LaidOnce :
            over_air                           ? Reason::OverAir :
            one_beside_top                     ? Reason::OneLineBesideTop :
            last->what == What::Infill         ? Reason::InfillAway :
            last->hole                         ? Reason::StartsAtHole :
                                                 Reason::WallMoved};
    auto together{detail::groups(contour, chains, settings.flat)};
    // The groups by nearest; the one with the line the infill starts beside comes last.
    std::vector<std::vector<std::vector<std::size_t>>> ordered;
    Point from{here};
    std::vector<bool> taken(together.size(), false);
    for (std::size_t n = infill ? 1 : 0; n < together.size(); ++n) {
        std::size_t best{together.size()};
        double distance{std::numeric_limits<double>::infinity()};
        Point point{from};
        for (std::size_t i = infill ? 1 : 0; i < together.size(); ++i)
            for (const std::vector<std::size_t> &row : together[i])
                if (const detail::Near near{detail::nearest_of(contour, row, from)};
                    !taken[i] && near.distance < distance)
                    best = i, distance = near.distance, point = near.point;
        taken[best] = true, from = point;
        ordered.push_back(together[best]);
    }
    if (infill && !together.empty())
        ordered.push_back(together.front());
    for (std::size_t i = 0; i < ordered.size(); ++i)
        walls(out, island, contour, ordered[i], q, infill, over_air, false, i == 0 ? into : Reason::LaidOnce);

    // The walls of holes: where the infill arrives on them, else before the infill with a travel.
    struct Visit
    {
        std::size_t set;
        std::size_t line; // of the run
        double at;        // mm along it
        double lowered;   // mm before it, where the line goes down
    };
    std::vector<FillLine> printed;
    for (const auto &[line, turned] : run.order) {
        FillLine fill{*fill_lines[line]};
        fill.flipped = fill_lines[line]->flipped != turned;
        const Item item{fill_item(island, fill, fill.flipped)};
        fill.from = item.path.front() - island.shift;
        fill.to = item.path.back() - island.shift;
        printed.push_back(fill);
    }
    const auto hole_walls = [&](const std::size_t set, const Point from, const Reason why) {
        const auto found{detail::groups(sets[set], detail::chains(sets[set], from, settings.reach_extra), settings.flat)};
        for (std::size_t i = 0; i < found.size(); ++i)
            walls(out, island, sets[set], found[i], from, infill, false, true, i == 0 ? why : Reason::LaidOnce);
    };
    struct Candidate
    {
        std::size_t set, line;
        double entry, at; // mm along the line: where it comes within reach, and the stop
    };
    std::vector<Candidate> candidates;
    std::vector<std::pair<std::size_t, Reason>> before;
    for (std::size_t s = 0; s < sets.size(); ++s) {
        if (sets[s].empty())
            continue;
        if (!infill) {
            before.push_back({s, Reason::HoleNotReached});
            continue;
        }
        if (solid && !sparse) {
            before.push_back({s, Reason::HoleSolid});
            continue;
        }
        double wall_width{0.}, shortest{std::numeric_limits<double>::infinity()};
        HoleWalls::WallSet set;
        for (const Wall &wall : sets[s]) {
            wall_width = std::max(wall_width, wall.width);
            shortest = std::min(shortest, wall.length);
            set.lines.push_back(wall.entity);
        }
        const double reach{(fill_widths.front() + wall_width) / 2.};
        const HoleWalls::Arrival arrival{HoleWalls::arrival_at(printed, set, reach)};
        if (!arrival.stop) {
            before.push_back({s, Reason::HoleNotReached});
            continue;
        }
        if (shortest < settings.hole_smallest) {
            before.push_back({s, Reason::HoleSmall});
            continue;
        }
        const std::size_t line{arrival.stop->line};
        const Item arriving{fill_item(island, printed[line], printed[line].flipped)};
        const auto beside{HoleWalls::nearest_after(printed, set, *arrival.stop)};
        const double at{beside ? beside->at : arrival.stop->at};
        // A line which only grazes the hole goes straight by. One which hits it ends there or turns (spec 8.4).
        const double whole{arriving.length()};
        bool hits{at < HoleWalls::StartSnap || at > whole - HoleWalls::StartSnap};
        if (!hits) {
            const auto direction = [&arriving, whole](const double from, const double to) {
                return (detail::point_at(arriving.path, std::clamp(to, 0., whole)) -
                    detail::point_at(arriving.path, std::clamp(from, 0., whole)))
                    .cast<double>()
                    .normalized();
            };
            hits = direction(at - 1.5, at - 0.5).dot(direction(at + 0.5, at + 1.5)) < std::cos(M_PI / 6.);
        }
        if (!hits) {
            before.push_back({s, Reason::HoleGrazed});
            continue;
        }
        candidates.push_back({s, line, arrival.stop->at, at});
    }
    std::sort(candidates.begin(), candidates.end(), [](const Candidate &a, const Candidate &b) {
        return a.line != b.line ? a.line < b.line : a.at < b.at;
    });

    // The ramp and the lowered passes of a hole have to stay clear of all that stands when its walls are reached: what
    // the layer has so far, of this and of other parts, the walls of the holes printed before the infill, the lines of
    // infill before the arriving one, the walls of the holes reached before, and the arriving line up to the ramp. A
    // hole which cannot be so reached is printed before the infill, and then stands for all others: look again.
    const auto add_standing = [&layer](std::vector<Routes::FinishedLine> &to, const Points &points, const double width) {
        for (std::size_t i = 1; i < points.size(); ++i)
            to.push_back({unscaled(points[i - 1]), unscaled(points[i]), width, layer.z});
    };
    const auto add_walls = [&sets, &add_standing](std::vector<Routes::FinishedLine> &to, const std::size_t set) {
        for (const Wall &wall : sets[set])
            add_standing(to, wall.points, wall.width);
    };
    std::vector<Visit> visits;
    for (bool again{true}; again;) {
        again = false;
        visits.clear();
        std::vector<Routes::FinishedLine> standing{detail::standing_of(out.items, layer.z)};
        for (const auto &[set, why] : before)
            add_walls(standing, set);
        std::size_t infilled{0};
        for (std::size_t c = 0; c < candidates.size() && !again; ++c) {
            const auto [s, line, entry, at]{candidates[c]};
            const auto refuse = [&before, &candidates, &again, c, s = s](const Reason why) {
                before.push_back({s, why});
                candidates.erase(candidates.begin() + std::ptrdiff_t(c));
                again = true;
            };
            for (; infilled < line; ++infilled)
                add_standing(standing, fill_item(island, printed[infilled], printed[infilled].flipped).path,
                    fill_widths[run.order[infilled].first]);
            const Item arriving{fill_item(island, printed[line], printed[line].flipped)};
            Points local{arriving.path};
            for (Point &point : local)
                point -= island.shift;
            const bool at_start{at < HoleWalls::StartSnap};
            std::optional<HoleWalls::Ramp> ramp;
            if (!at_start) {
                ramp = HoleWalls::ramp_at(local, entry, at, layer.z, layer.height / 2., settings.ramp, 0.,
                    [&](const std::vector<Routes::LoweredSegment> &pieces, const double from) {
                        std::vector<Routes::FinishedLine> all{standing};
                        add_standing(all, detail::piece(arriving.path, 0., std::max(0., from - 1.)), arriving.width);
                        std::vector<Routes::LoweredSegment> moved{pieces};
                        for (Routes::LoweredSegment &piece : moved) {
                            piece.from += unscaled(island.shift);
                            piece.to += unscaled(island.shift);
                        }
                        return Routes::stays_clear(moved, all, settings.flat);
                    },
                    settings.shape);
                if (!ramp) {
                    refuse(Reason::HoleNoRamp);
                    continue;
                }
            }
            if (sets[s].size() > 1) {
                std::vector<Routes::LoweredSegment> lanes;
                for (const Wall &wall : sets[s])
                    if (!wall.face)
                        for (std::size_t i = 1; i < wall.points.size(); ++i)
                            lanes.push_back({unscaled(wall.points[i - 1]), unscaled(wall.points[i]),
                                layer.z - layer.height / 2.});
                std::vector<Routes::FinishedLine> all{standing};
                if (ramp)
                    add_standing(all, detail::piece(arriving.path, 0., std::max(0., ramp->from)), arriving.width);
                if (!Routes::stays_clear(lanes, all, settings.flat)) {
                    refuse(Reason::HoleGrazed);
                    continue;
                }
            }
            // The nozzle is below the layer's height from where the flow has begun to fall by `lead`.
            visits.push_back({s, line, at_start ? 0. : at, ramp ? at - ramp->from - settings.shape.lead : 0.});
            add_walls(standing, s);
        }
    }
    const Reason last_before{before.empty() ? Reason::Other : before.back().second};
    for (std::size_t n = 0; n < before.size(); ++n) {
        const Point at{last && !last->path.empty() ? last->path.back() : q};
        const auto distance = [&sets, &before, &at](const std::size_t i) {
            double result{std::numeric_limits<double>::infinity()};
            for (const Wall &wall : sets[before[i].first])
                result = std::min(result, detail::nearest(wall.points, at).distance);
            return result;
        };
        std::size_t best{n};
        for (std::size_t i = n + 1; i < before.size(); ++i)
            if (distance(i) < distance(best))
                best = i;
        std::swap(before[n], before[best]);
        hole_walls(before[n].first, at, before[n].second);
    }
    // The infill, with the walls of holes where it arrives on them.
    const auto infill_reason = [&](const Item &item) {
        return island.monotonic_top && is_top(item.role) ? Reason::Monotonic :
            is_top(item.role)                            ? Reason::TopLine :
            is_solid(item.role)                          ? Reason::SolidPiece :
                                                           Reason::SparsePiece;
    };
    std::size_t next_visit{0};
    for (std::size_t line = 0; line < printed.size(); ++line) {
        const Item whole{fill_item(island, printed[line], printed[line].flipped)};
        double from{0.};
        Reason why{line == 0 && !before.empty() ? last_before : infill_reason(whole)};
        if (line == 0 && before.empty() && !chains.empty())
            why = one_beside_top ? Reason::OneLineBesideTop : Reason::NoInner;
        while (next_visit < visits.size() && visits[next_visit].line == line) {
            const Visit &visit{visits[next_visit++]};
            if (visit.at - from > 0.) {
                Item part{whole};
                part.path = detail::piece(whole.path, from, visit.at);
                part.lowered_end = visit.lowered;
                put(out, std::move(part), why);
            }
            // Before a line: the way to its start is the one it has anyway.
            hole_walls(visit.set, detail::point_at(whole.path, visit.at), visit.at > 0. ? Reason::HoleNoRamp : why);
            from = visit.at;
            why = Reason::HoleNoRamp;
        }
        if (whole.length() - from > 0.) {
            Item part{whole};
            if (from > 0.)
                part.path = detail::piece(whole.path, from, whole.length());
            put(out, std::move(part), why);
        }
    }

    for (const auto &[lines, what, why] : {std::tuple{&island.gaps, What::GapFill, Reason::GapFill},
             std::tuple{&island.ironing, What::Ironing, Reason::Ironing}})
        for (const FillLine &line : *lines) {
            Item item{fill_item(island, line, line.flipped)};
            item.what = what;
            put(out, std::move(item), why);
        }
}

inline LayerOut Ordering::add(const LayerIn &layer)
{
    LayerOut out;
    out.z = layer.z, out.height = layer.height;
    up = true;
    change.height = started && std::abs(layer.height - previous_height) > 1e-4;
    change.range = layer.range_border;
    change.custom = layer.custom_gcode;
    change.unequal = layer.height > 0.21 - 1e-4 && layer.height < 0.27 + 1e-4;
    previous_height = layer.height;
    started = true;

    // The islands in turn: the one which ended the layer before first, then the others in their order, round.
    std::vector<const Island *> islands;
    for (const int id : turn)
        for (const Island &island : layer.islands)
            if (island.id == id)
                islands.push_back(&island);
    if (islands.size() > 1)
        std::rotate(islands.begin(), islands.end() - 1, islands.end());
    for (const Island &island : layer.islands)
        if (std::find(islands.begin(), islands.end(), &island) == islands.end())
            islands.push_back(&island);
    turn.clear();
    for (const Island *island : islands) {
        turn.push_back(island->id);
        island_of(out, layer, *island);
    }
    outside(out, layer);
    return out;
}

// Skirt and support, which are never part of the path: inside the layer, after walls, at the first stop which is there
// already, so that the layer change stays joined (D5). Without one, between the walls and the infill of the last island.
inline void Ordering::outside(LayerOut &out, const LayerIn &layer)
{
    std::vector<Item> items;
    for (const auto &[lines, what] :
        {std::pair{&layer.skirt, What::Skirt}, std::pair{&layer.support, What::Support}})
        for (const Shifted &shifted : *lines) {
            Island none;
            none.id = -1;
            none.shift = shifted.shift;
            Item item{fill_item(none, shifted.line, shifted.line.flipped)};
            item.what = what;
            item.island = -1;
            items.push_back(std::move(item));
        }
    if (items.empty())
        return;
    const auto reason_of = [](const Item &item) { return item.what == What::Skirt ? Reason::Skirt : Reason::Support; };
    if (out.items.empty()) {
        for (Item &item : items) {
            const Reason why{reason_of(item)};
            put(out, std::move(item), why);
        }
        return;
    }

    std::size_t at{out.items.size()};
    for (std::size_t i = 1; i < out.items.size() && at == out.items.size(); ++i)
        if (!out.ways[i].join)
            at = i;
    if (at == out.items.size())
        for (std::size_t i = out.items.size(); i-- > 1;)
            if (out.items[i].what == What::Infill && out.items[i - 1].what == What::Wall) {
                at = i;
                break;
            }

    // The ways to the lines put in and from the last of them on.
    const auto stop = [this](const Item &from, const Item &to, const Reason why) {
        Way way;
        way.length = distance_of(from.path.back(), to.path.front());
        way.reason = settings.forget && *settings.forget == why ? Reason::Other : why;
        return way;
    };
    std::vector<Way> ways;
    const Item *before{&out.items[at - 1]};
    for (const Item &item : items) {
        const bool from_outside{before->what == What::Support || before->what == What::Skirt};
        ways.push_back(stop(*before, item, reason_of(from_outside ? *before : item)));
        before = &item;
    }
    if (at < out.items.size())
        out.ways[at] = stop(*before, out.items[at], reason_of(*before));
    else
        last = items.back();
    out.ways.insert(out.ways.begin() + std::ptrdiff_t(at), ways.begin(), ways.end());
    out.items.insert(out.items.begin() + std::ptrdiff_t(at), items.begin(), items.end());
}

} // namespace RouteTest::Order3d

#endif // arachne3d_order_hpp_

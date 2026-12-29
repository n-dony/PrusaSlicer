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
#include <memory>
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

#include "path_account.hpp"

namespace RouteTest::Order3d {

using namespace Slic3r;
namespace HoleWalls = Slic3r::GCode::HoleWalls;
namespace Routes = Slic3r::GCode::Routes;
using FillLine = Slic3r::GCode::ExtrusionOrder::FillLine;

// The reasons and their names are one list for both features (path_account.hpp).
using RouteTest::Account::Reason;
using RouteTest::Account::name_of;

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
    // STEP-05B, for links chosen again: where the sparse infill lies, and how long a link may be.
    ExPolygons sparse_area{};
    double link_cap{0.};       // mm, infill_anchor_max
    // The closed rounds of infill which links chosen again made: entered anywhere.
    std::set<const ExtrusionEntity *> rounds;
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

    // STEP-05B. All off: the order of STEP-05.
    bool one_visit{false};    // one visit per wall row
    bool keep_upper{false};   // with it: the first row keeps its upper laps for the end, the infill starts there
    bool climb_longer{false}; // a part of walls only ends its layer on a row long enough for the climb
    bool branches{false};     // L14 taken as joining: a row which touches an inner line already laid costs no stop
    bool lap_entry{false};    // S3: from one piece of infill to the next along the last inner lap, both beside it
    bool combined{false};     // S2: two kinds of layer where nothing solid lies below: walls only out, with tall infill in
    bool hole_full{false};    // S5: a hole refused is laid at full height where the infill arrives on it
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
    int row{-1};            // of walls: the lines of one row which one path takes one after the other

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
    int layer{0};          // counted from 1, the first layer of the print
    // Rows which in, out, in would halve; of these those which one visit per row lays at full height, and of those the
    // ones whose lines are all too short for a join, the others standing near something finished.
    std::size_t rows_halvable{0}, rows_full{0}, rows_short{0};
    std::vector<std::shared_ptr<const ExtrusionEntity>> owned; // lines the order had to make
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
        // The face join is on low, off high: from an upper half the path steps onto no line laid in full or low.
        if (a.part != b.part)
            return a.part == Part::High ? std::nullopt : allowed("F1");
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

inline bool is_round(const Points &points) { return points.size() > 3 && points.front() == points.back(); }

// A round begun at the place nearest to `entry`.
inline Points begun_at(const Points &points, const Point &entry)
{
    const Near near{nearest(points, entry)};
    double length{0.};
    for (std::size_t i = 1; i < points.size(); ++i)
        length += distance_of(points[i - 1], points[i]);
    Points result{piece(points, near.at, length)};
    const Points head{piece(points, 0., near.at)};
    result.insert(result.end(), head.begin() + 1, head.end());
    result.back() = result.front();
    return result;
}

// The lines of infill as printed, one after the other from the first end named, each next the one which ends nearest.
// A round (`round`) is entered where it is nearest and left there.
struct Run
{
    std::vector<std::pair<std::size_t, bool>> order; // line, from its other end
    std::vector<Point> entry;                        // of a round, else not used
    std::size_t breaks{0};
    double end_to_wall{std::numeric_limits<double>::infinity()};
};

inline Run run_from(const std::vector<Points> &lines, const std::vector<double> &widths,
    const std::vector<bool> &round, const std::size_t first, const bool reversed, const double extra,
    const Point &first_entry = Point{0, 0})
{
    Run run;
    std::vector<bool> used(lines.size(), false);
    std::size_t at{first};
    bool turned{reversed};
    Point entry{first_entry};
    for (std::size_t n = 0; n < lines.size(); ++n) {
        used[at] = true;
        run.order.push_back({at, turned});
        run.entry.push_back(entry);
        const Point end{round[at] ? entry : turned ? lines[at].front() : lines[at].back()};
        double best{std::numeric_limits<double>::infinity()};
        std::size_t next{lines.size()};
        bool other{false};
        Point where{end};
        for (std::size_t i = 0; i < lines.size(); ++i) {
            if (used[i])
                continue;
            if (round[i]) {
                const Near near{nearest(lines[i], end)};
                const double squared{(near.point - end).cast<double>().squaredNorm()};
                if (squared < best)
                    best = squared, next = i, other = false, where = near.point;
                continue;
            }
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
        at = next, turned = other, entry = where;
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
    // Two layers as one (S4): each group of parts which stand near each other is printed on the lower layer and at once
    // on the upper one. The blocks in the order of printing.
    std::vector<LayerOut> add_pair(const LayerIn &low, const LayerIn &high);

private:
    using Wall = detail::Wall;

    // Puts an item behind the last: by a join where one reaches it, else with `why`.
    void put(LayerOut &out, Item item, const Reason why);
    // A line of a row, as the order takes it.
    struct Laid
    {
        std::size_t line;
        int count;      // of its row
        bool innermost; // of its row
        double widest;  // of its row, mm
        int row;
    };
    std::vector<Laid> laid_of(const std::vector<Wall> &lines, const std::vector<std::size_t> &row);
    void lay(LayerOut &out, const Island &island, const std::vector<Wall> &lines, const Laid &laid, Points path, Part part,
        bool hole, Reason &reason);
    // In, out, in over `lower` and `faces`; without its upper laps where `kept`.
    void halves(LayerOut &out, const Island &island, const std::vector<Wall> &lines, const std::vector<Laid> &lower,
        const std::vector<Laid> &faces, const Point &q, bool hole, Reason &reason, bool keep);
    void upper(LayerOut &out, const Island &island, const std::vector<Wall> &lines, const std::vector<Laid> &lower,
        const Point &q, bool hole, Reason &reason);
    // Every row once at full height, in the order given: outwards (face last), inwards, or from the face inwards where
    // the path arrives on it.
    enum class Direction { AsArrived, Outwards, Inwards };
    void full_rows(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
        const std::vector<std::vector<std::size_t>> &rows, const Point &q, bool over_air, bool hole, Reason why, Direction way);
    // One visit per row, the rows in the order given.
    void walls_by_row(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
        std::vector<std::vector<std::size_t>> rows, Point q, bool over_air, bool hole, Reason why);
    // `group`: the rows of lines which a lowered nozzle cannot pass one by one. `q` is taken by value: it may be the
    // end of the last line, which changes while the group is laid.
    void walls(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
        const std::vector<std::vector<std::size_t>> &group, Point q, bool infill, bool over_air, bool hole, Reason why);
    void island_of(LayerOut &out, const LayerIn &layer, const Island &island);
    std::vector<const Island *> in_turn(const LayerIn &layer) const;
    void outside(LayerOut &out, const LayerIn &layer);
    Item item_of(const Island &island, const Wall &wall, Points path, Part part, bool inner, int lines, bool hole) const;
    // Whether both places lie beside one and the same inner line already laid (S3).
    bool on_one_lap(const LayerOut &out, int island, const Point &a, const Point &b) const;
    Item fill_item(const Island &island, const FillLine &line, const bool flipped) const;

    const Settings &settings;
    std::optional<Item> last;
    bool up{true};
    Change change{};
    double previous_height{0.};
    std::vector<int> turn; // of the islands on the layer before
    bool started{false};
    int rows{0};                      // numbered
    // L14: rows laid as detours from a line of another, by that line; a join which holds whatever join_case says.
    std::map<std::size_t, std::vector<std::vector<std::size_t>>> detours;
    std::optional<std::string> forced;
    int layers{1};                    // so far, the first one counted
    std::map<int, bool> solid_before; // by island: whether the layer before had solid or top infill
};

inline void Ordering::put(LayerOut &out, Item item, const Reason why)
{
    Way way;
    Change now{change};
    now.first = !last;
    if (forced) {
        way.join = *forced;
        forced.reset();
        up = false;
        last = item;
        out.ways.push_back(std::move(way));
        out.items.push_back(std::move(item));
        return;
    }
    if (last)
        way.join = join_case(*last, item, up, now, settings);
    // The one join which lays a wall's line low from its start: it may not go by another part's finished wall.
    const bool face_near{way.join && *way.join == "F1" && last->part == Part::Low && item.part == Part::Full &&
        !detail::face_begins_clear(out, item, settings)};
    if (face_near)
        way.join.reset();
    if (!way.join && last && !up && last->island == item.island && settings.lap_entry && item.what == What::Infill &&
        (last->what == What::Infill || last->what == What::Wall) &&
        on_one_lap(out, item.island, last->path.back(), item.path.front()))
        way.join = "L17";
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

inline void Ordering::full_rows(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
    const std::vector<std::vector<std::size_t>> &rows_given, const Point &q, const bool over_air, const bool hole,
    const Reason why, const Direction way)
{
    const auto at = [this, &q]() { return last && !last->path.empty() ? last->path.back() : q; };
    Reason reason{why};
    for (const std::vector<std::size_t> &row : rows_given) {
        const std::vector<Laid> laid{laid_of(lines, row)};
        // A wall with a face at each end has no 'out' and no 'in': it is walked from the face the path is on.
        const bool two_faces{row.size() > 1 && lines[row.front()].face && lines[row.back()].face};
        if (way == Direction::AsArrived || two_faces) {
            const Wall &outer{lines[row.back()]};
            const bool in{!over_air && detail::nearest(outer.points, at()).distance <= outer.width / 2. + 0.01};
            for (std::size_t i = 0; i < laid.size(); ++i) {
                const Laid &next{laid[in ? laid.size() - 1 - i : i]};
                lay(out, island, lines, next, detail::lap(lines[next.line], at()), Part::Full, hole, reason);
            }
            continue;
        }
        const bool inwards{way == Direction::Inwards};
        for (const bool face : {inwards, !inwards})
            for (std::size_t i = 0; i < laid.size(); ++i) {
                const Laid &next{laid[inwards ? laid.size() - 1 - i : i]};
                if (lines[next.line].face == face)
                    lay(out, island, lines, next, detail::lap(lines[next.line], at()), Part::Full, hole, reason);
            }
    }
}

inline bool Ordering::on_one_lap(const LayerOut &out, const int island, const Point &a, const Point &b) const
{
    for (const Item &other : out.items) {
        if (other.what != What::Wall || other.island != island || other.face || !other.inner)
            continue;
        const double reach{(other.width + 0.45) / 2. + settings.reach_extra};
        if (detail::nearest(other.path, a).distance <= reach && detail::nearest(other.path, b).distance <= reach)
            return true;
    }
    return false;
}

inline std::vector<Ordering::Laid> Ordering::laid_of(
    const std::vector<Wall> &lines, const std::vector<std::size_t> &row)
{
    double widest{0.};
    for (const std::size_t line : row)
        widest = std::max(widest, lines[line].width);
    const int id{rows++};
    std::vector<Laid> result;
    for (std::size_t i = 0; i < row.size(); ++i)
        result.push_back({row[i], int(row.size()), i == 0, widest, id});
    return result;
}

inline void Ordering::lay(LayerOut &out, const Island &island, const std::vector<Wall> &lines, const Laid &laid,
    Points path, const Part part, const bool hole, Reason &reason)
{
    const auto put_piece = [&](Points points) {
        Item item{item_of(island, lines[laid.line], std::move(points), part, laid.innermost, laid.count, hole)};
        item.widest = laid.widest;
        item.row = laid.row;
        put(out, std::move(item), reason);
        // The reason of the first way into the wall is the caller's; between its own lines it is the line laid once.
        reason = Reason::LaidOnce;
    };
    // L14: the last lap of a line is left where a branch lies, the branch laid, and the lap taken up again.
    const auto found{part == Part::Low ? detours.end() : detours.find(laid.line)};
    if (found == detours.end()) {
        put_piece(std::move(path));
        return;
    }
    const std::vector<std::vector<std::size_t>> branches{std::move(found->second)};
    detours.erase(found);
    double total{0.};
    for (std::size_t i = 1; i < path.size(); ++i)
        total += distance_of(path[i - 1], path[i]);
    std::vector<std::pair<double, std::size_t>> leaves;
    for (std::size_t b = 0; b < branches.size(); ++b) {
        detail::Near nearest;
        for (const std::size_t line : branches[b])
            for (const Point &point : lines[line].points)
                if (const detail::Near near{detail::nearest(path, point)}; near.distance < nearest.distance)
                    nearest = near;
        leaves.push_back({nearest.at, b});
    }
    std::sort(leaves.begin(), leaves.end());
    double from{0.};
    // Back from a branch the lap goes on; a hop of less than a line and a half is part of the join.
    bool back{false};
    const auto go_on = [&](const double to) {
        if (to - from <= 0.05)
            return;
        Points points{detail::piece(path, from, to)};
        if (back && last && distance_of(last->path.back(), points.front()) <= 1.)
            forced = "L14";
        put_piece(std::move(points));
        back = false;
    };
    for (const auto &[at, b] : leaves) {
        go_on(at);
        from = at;
        const std::vector<Laid> branch{laid_of(lines, branches[b])};
        forced = "L14";
        Reason within{Reason::LaidOnce};
        for (const bool face : {false, true})
            for (const Laid &one : branch)
                if (lines[one.line].face == face)
                    lay(out, island, lines, one, detail::lap(lines[one.line], last->path.back()), Part::Full, hole, within);
        back = true;
    }
    go_on(total);
}

inline void Ordering::upper(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
    const std::vector<Laid> &lower, const Point &q, const bool hole, Reason &reason)
{
    const auto at = [this, &q]() { return last && !last->path.empty() ? last->path.back() : q; };
    for (std::size_t i = lower.size(); i-- > 1;)
        lay(out, island, lines, lower[i], detail::lap(lines[lower[i].line], at()), Part::High, hole, reason);
    // The last lap ends at Q: it starts there.
    lay(out, island, lines, lower.front(), detail::lap(lines[lower.front().line], q), Part::High, hole, reason);
}

// In, out, in: the lower halves of all lines which are no face, then the faces, then the upper halves, so that no
// lowered pass goes by what stands higher. The first line's lower lap runs from P, where the path arrives, to Q.
inline void Ordering::halves(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
    const std::vector<Laid> &lower, const std::vector<Laid> &faces, const Point &q, const bool hole, Reason &reason,
    const bool keep)
{
    const auto at = [this, &q]() { return last && !last->path.empty() ? last->path.back() : q; };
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
    lay(out, island, lines, lower.front(), std::move(low), Part::Low, hole, reason);
    // Where the lap is too short for a join the count says so at the next way.
    if (out.items.back().length() < settings.link)
        reason = Reason::PQClose;
    for (std::size_t i = 1; i < lower.size(); ++i)
        lay(out, island, lines, lower[i], detail::lap(lines[lower[i].line], at()), Part::Low, hole, reason);
    for (const Laid &face : faces)
        lay(out, island, lines, face, detail::lap(lines[face.line], at()), Part::Full, hole, reason);
    if (!keep)
        upper(out, island, lines, lower, q, hole, reason);
}

// The lines of one group, its rows running from the innermost line to the face. `q`: where the infill starts.
inline void Ordering::walls(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
    const std::vector<std::vector<std::size_t>> &group, const Point q, const bool infill, const bool over_air,
    const bool hole, const Reason why)
{
    std::vector<std::vector<std::size_t>> sorted{group};
    detail::by_nearest(lines, sorted, 1, detail::nearest_of(lines, sorted.front(), q).point);
    std::vector<Laid> lower, faces;
    std::size_t lines_of_group{0};
    for (const std::vector<std::size_t> &row : sorted)
        for (const Laid &laid : laid_of(lines, row)) {
            (lines[laid.line].face ? faces : lower).push_back(laid);
            ++lines_of_group;
        }

    // A hole's wall is entered where the infill arrives on it, the contour's where the path is.
    const auto at = [this, &q]() { return last && !last->path.empty() ? last->path.back() : q; };
    Reason reason{why};
    if (infill && !over_air && lines_of_group > 1 && !lower.empty()) {
        for (const std::vector<std::size_t> &row : sorted)
            out.rows_halvable += std::any_of(
                row.begin(), row.end(), [&lines](const std::size_t line) { return !lines[line].face; });
        halves(out, island, lines, lower, faces, q, hole, reason, false);
        return;
    }
    // All lines at full height: from the face inwards where the path arrives on it, else outwards.
    detail::by_nearest(lines, sorted, 0, at());
    for (const std::vector<std::size_t> &row : sorted) {
        const Wall &outer{lines[row.back()]};
        const bool in{!over_air && detail::nearest(outer.points, at()).distance <= outer.width / 2. + 0.01};
        const std::vector<Laid> laid{laid_of(lines, row)};
        for (std::size_t i = 0; i < laid.size(); ++i) {
            const Laid &next{laid[in ? laid.size() - 1 - i : i]};
            lay(out, island, lines, next, detail::lap(lines[next.line], at()), Part::Full, hole, reason);
        }
    }
}

// One row is finished before the next is begun. A row which a lowered nozzle can pass is laid in, out, in; one within
// reach of what is finished at full height, its inner lines first and its face last. Lines too short for a join are laid
// once at full height.
inline void Ordering::walls_by_row(LayerOut &out, const Island &island, const std::vector<Wall> &lines,
    std::vector<std::vector<std::size_t>> sorted, const Point q, const bool over_air, const bool hole, const Reason why)
{
    const auto at = [this, &q]() { return last && !last->path.empty() ? last->path.back() : q; };
    std::size_t lines_of_wall{0};
    for (const std::vector<std::size_t> &row : sorted)
        lines_of_wall += row.size();
    std::vector<Routes::FinishedLine> standing{detail::standing_of(out.items, out.z)};
    std::size_t stands{out.items.size()};
    std::vector<Laid> kept;
    Reason reason{why};

    // L14: a row which touches an inner line of a longer one and comes back to where it began is laid from that line.
    // The shorter rows are looked at first: the branch is the smaller of the two, never the main wall.
    detours.clear();
    std::vector<bool> branch(sorted.size(), false), host(sorted.size(), false);
    std::vector<std::pair<double, std::size_t>> by_length;
    for (std::size_t r = 0; r < sorted.size(); ++r) {
        double length{0.};
        for (const std::size_t line : sorted[r])
            length += lines[line].length;
        by_length.push_back({length, r});
    }
    std::sort(by_length.begin(), by_length.end());
    for (std::size_t k = 0; settings.branches && k < by_length.size(); ++k) {
        const std::size_t r{by_length[k].second};
        // The last row is where the infill starts.
        const bool returns{sorted[r].size() > 1 || lines[sorted[r].front()].closed};
        if (r + 1 == sorted.size() || !returns || host[r] || (settings.keep_upper && r == 0))
            continue;
        for (std::size_t n = 0; n < sorted.size() && !branch[r]; ++n) {
            const std::size_t h{sorted.size() - 1 - n}; // the last row first: the infill starts from it
            const auto at{std::find_if(by_length.begin(), by_length.end(),
                [h](const std::pair<double, std::size_t> &one) { return one.second == h; })};
            if (h == r || branch[h] || at->first < by_length[k].first)
                continue;
            for (const std::size_t line : sorted[h]) {
                if (lines[line].face || branch[r])
                    continue;
                for (const std::size_t own : sorted[r])
                    if (!branch[r] && (detail::neighbours(lines[own], lines[line], settings.reach_extra) ||
                                          detail::neighbours(lines[line], lines[own], settings.reach_extra))) {
                        detours[line].push_back(sorted[r]);
                        branch[r] = true, host[h] = true;
                    }
            }
        }
    }

    for (std::size_t r = 0; r < sorted.size(); ++r) {
        if (branch[r]) {
            // Laid at full height where its host lays it.
            bool inner_lines{false}, long_enough{false};
            for (const std::size_t line : sorted[r]) {
                inner_lines = inner_lines || !lines[line].face;
                long_enough = long_enough || (!lines[line].face && lines[line].length >= 2. * settings.link);
            }
            if (!over_air && lines_of_wall > 1 && inner_lines) {
                ++out.rows_halvable;
                ++out.rows_full;
                out.rows_short += !long_enough;
            }
            continue;
        }
        const std::vector<Laid> laid{laid_of(lines, sorted[r])};
        std::vector<Laid> lower, full;
        bool inner_lines{false};
        for (const Laid &one : laid) {
            const Wall &wall{lines[one.line]};
            inner_lines = inner_lines || !wall.face;
            if (!wall.face && wall.length >= 2. * settings.link)
                lower.push_back(one);
        }
        for (const bool face : {false, true})
            for (const Laid &one : laid)
                if (lines[one.line].face == face && (face || lines[one.line].length < 2. * settings.link))
                    full.push_back(one);
        const bool halvable{!over_air && lines_of_wall > 1 && inner_lines};
        bool low{halvable && !lower.empty()};
        out.rows_short += halvable && lower.empty();
        if (low) {
            if (out.items.size() > stands) {
                const std::vector<Item> added(out.items.begin() + std::ptrdiff_t(stands), out.items.end());
                const std::vector<Routes::FinishedLine> more{detail::standing_of(added, out.z)};
                standing.insert(standing.end(), more.begin(), more.end());
                stands = out.items.size();
            }
            std::vector<Routes::LoweredSegment> lowered;
            for (const Laid &one : lower) {
                const Points &points{lines[one.line].points};
                for (std::size_t i = 1; i < points.size(); ++i)
                    lowered.push_back({unscaled(points[i - 1]), unscaled(points[i]), out.z - out.height / 2.});
            }
            low = Routes::stays_clear(lowered, standing, settings.flat);
        }
        if (halvable) {
            ++out.rows_halvable;
            out.rows_full += !low;
        }
        if (low) {
            // The upper laps end towards the next row, the last row's where the infill starts.
            Point end{q};
            std::size_t follows{r + 1};
            while (follows < sorted.size() && branch[follows])
                ++follows;
            if (follows < sorted.size()) {
                const Wall &inner{lines[lower.front().line]};
                const Point next{detail::nearest_of(lines, sorted[follows], detail::nearest(inner.points, at()).point).point};
                end = detail::nearest(inner.points, next).point;
            }
            const bool keep{settings.keep_upper && r == 0 && sorted.size() > 1 && !hole};
            halves(out, island, lines, lower, full, end, hole, reason, keep);
            if (keep)
                kept = lower;
        } else if (halvable) {
            // Inner lines first, face last.
            for (const bool face : {false, true})
                for (const Laid &one : laid)
                    if (lines[one.line].face == face)
                        lay(out, island, lines, one, detail::lap(lines[one.line], at()), Part::Full, hole, reason);
        } else {
            const Wall &outer{lines[sorted[r].back()]};
            const bool in{!over_air && detail::nearest(outer.points, at()).distance <= outer.width / 2. + 0.01};
            for (std::size_t i = 0; i < laid.size(); ++i) {
                const Laid &next{laid[in ? laid.size() - 1 - i : i]};
                lay(out, island, lines, next, detail::lap(lines[next.line], at()), Part::Full, hole, reason);
            }
        }
    }
    if (!kept.empty()) {
        reason = Reason::RowVisitedAgain;
        upper(out, island, lines, kept, q, hole, reason);
    }
    detours.clear();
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
    std::vector<FillLine> fill_lines;
    std::vector<bool> round;
    bool top{false}, solid{false}, sparse{false}, tall{false};
    for (const FillLine &line : island.fills) {
        const Item item{fill_item(island, line, line.flipped)};
        if (item.path.size() < 2)
            continue;
        fill_points.push_back(item.path);
        fill_widths.push_back(item.width);
        fill_lines.push_back(line);
        round.push_back(island.rounds.count(line.entity) != 0 && detail::is_round(item.path));
        top = top || is_top(item.role);
        solid = solid || is_solid(item.role);
        sparse = sparse || !is_solid(item.role);
        for (const ExtrusionPath *path : Routes::paths_of(*line.entity))
            tall = tall || (path->role() == ExtrusionRole::InternalInfill && path->height() > layer.height + 0.01);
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

    // S2: on a layer with nothing solid in it or below, walls alone go out, and with tall infill in.
    enum class Kind { Usual, WallsOut, WallsIn };
    Kind kind{Kind::Usual};
    if (settings.combined && !over_air && !solid && !solid_before[island.id])
        kind = !infill ? Kind::WallsOut : tall ? Kind::WallsIn : Kind::Usual;
    solid_before[island.id] = solid;

    // One visit per row: the rows from where the path is, the infill started beside the last of them, or with the
    // first row's upper laps kept, beside the first.
    const bool by_row{settings.one_visit && infill && kind == Kind::Usual};
    std::vector<std::vector<std::size_t>> rows_sorted{chains};
    if (by_row || (kind != Kind::Usual) || (settings.climb_longer && !infill))
        detail::by_nearest(contour, rows_sorted, 0, here);
    const auto beside_infill = [&](const std::size_t line) {
        for (std::size_t i = 0; i < fill_points.size(); ++i) {
            const double reach{(contour[line].width + fill_widths[i]) / 2. + settings.reach_extra};
            for (const Point &end : {fill_points[i].front(), fill_points[i].back()})
                if (detail::nearest(contour[line].points, end).distance <= reach)
                    return true;
        }
        return false;
    };
    const Wall *start_wall{chains.empty() ? nullptr : &contour[chains.front().front()]};
    if (by_row && !rows_sorted.empty()) {
        // Any line of a row: a row may begin with the wall of a pocket, away from the infill.
        if (!settings.keep_upper)
            for (std::size_t r = rows_sorted.size(); r-- > 0;)
                if (std::any_of(rows_sorted[r].begin(), rows_sorted[r].end(), beside_infill)) {
                    std::rotate(rows_sorted.begin() + std::ptrdiff_t(r), rows_sorted.begin() + std::ptrdiff_t(r) + 1,
                        rows_sorted.end());
                    break;
                }
        const std::vector<std::size_t> &row{settings.keep_upper ? rows_sorted.front() : rows_sorted.back()};
        const auto found{std::find_if(row.begin(), row.end(), beside_infill)};
        start_wall = &contour[found != row.end() ? *found : row.front()];
    }
    // A part of walls only ends its layer, and begins the next, on a row long enough for the climb.
    if (settings.climb_longer && !infill && rows_sorted.size() > 1) {
        const auto long_enough = [&](const std::vector<std::size_t> &row) {
            return contour[row.back()].length >= 2. * double(row.size()) * settings.link;
        };
        if (!long_enough(rows_sorted.back()))
            for (std::size_t r = rows_sorted.size() - 1; r-- > 0;)
                if (long_enough(rows_sorted[r])) {
                    std::rotate(rows_sorted.begin() + std::ptrdiff_t(r), rows_sorted.begin() + std::ptrdiff_t(r) + 1,
                        rows_sorted.end());
                    break;
                }
    }

    // Where the infill starts and in which order it runs: from an end beside the innermost line, with the fewest
    // breaks, ending beside that line where the pieces allow it.
    detail::Run run;
    if (infill) {
        const Wall *inner{start_wall};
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
            // The ends to start from: those beside the innermost line, spread over them; else the nearest to here. A
            // round may be entered anywhere.
            struct From
            {
                std::size_t line;
                bool turned;
                Point entry;
            };
            std::vector<From> starts;
            for (std::size_t i = 0; i < fill_points.size() && inner != nullptr; ++i) {
                const double reach{(inner->width + fill_widths[i]) / 2. + settings.reach_extra};
                if (round[i]) {
                    From best{i, false, fill_points[i].front()};
                    double distance{std::numeric_limits<double>::infinity()};
                    for (const Point &point : fill_points[i])
                        if (const double own{detail::nearest(inner->points, point).distance}; own < distance)
                            distance = own, best.entry = point;
                    if (distance <= reach)
                        starts.push_back(best);
                    continue;
                }
                for (const bool turned : {false, true}) {
                    const Point &end{turned ? fill_points[i].back() : fill_points[i].front()};
                    if (detail::nearest(inner->points, end).distance <= reach)
                        starts.push_back({i, turned, end});
                }
            }
            if (starts.empty()) {
                From best{0, false, fill_points[0].front()};
                double distance{std::numeric_limits<double>::infinity()};
                for (std::size_t i = 0; i < fill_points.size(); ++i) {
                    if (round[i]) {
                        const detail::Near near{detail::nearest(fill_points[i], here)};
                        if (near.distance < distance)
                            distance = near.distance, best = {i, false, near.point};
                        continue;
                    }
                    for (const bool turned : {false, true}) {
                        const Point &end{turned ? fill_points[i].back() : fill_points[i].front()};
                        if (const double own{distance_of(end, here)}; own < distance)
                            distance = own, best = {i, turned, end};
                    }
                }
                starts.push_back(best);
            }
            constexpr std::size_t Tried{12};
            const std::size_t step{std::max<std::size_t>(1, starts.size() / Tried)};
            double best_score{std::numeric_limits<double>::infinity()};
            for (std::size_t i = 0; i < starts.size(); i += step) {
                detail::Run tried{detail::run_from(fill_points, fill_widths, round, starts[i].line, starts[i].turned,
                    settings.reach_extra, starts[i].entry)};
                const auto [line, turned]{tried.order.back()};
                const Point end{round[line] ? tried.entry.back() :
                        turned              ? fill_points[line].front() :
                                              fill_points[line].back()};
                tried.end_to_wall = inner != nullptr ? detail::nearest(inner->points, end).distance : 0.;
                const auto [first, back]{tried.order.front()};
                const Point start{round[first] ? tried.entry.front() :
                        back                   ? fill_points[first].back() :
                                                 fill_points[first].front()};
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
    // Each round is begun where it is entered: a line of its own for the order.
    for (std::size_t n = 0; n < run.order.size() && n < run.entry.size(); ++n) {
        const std::size_t line{run.order[n].first};
        if (!round[line])
            continue;
        fill_points[line] = detail::begun_at(fill_points[line], run.entry[n]);
        const std::vector<const ExtrusionPath *> paths{Routes::paths_of(*fill_lines[line].entity)};
        auto made{std::make_shared<ExtrusionPath>(paths.front()->attributes())};
        for (const Point &point : fill_points[line])
            made->polyline.points.push_back(point - island.shift);
        fill_lines[line] = {made.get(), false, nullptr, made->first_point(), made->last_point()};
        out.owned.push_back(made);
        run.order[n].second = false;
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
    if (by_row)
        walls_by_row(out, island, contour, rows_sorted, q, over_air, false, into);
    else if (kind != Kind::Usual)
        full_rows(out, island, contour, rows_sorted, q, over_air, false, into,
            kind == Kind::WallsOut ? Direction::Outwards : Direction::Inwards);
    else if (settings.climb_longer && !infill)
        full_rows(out, island, contour, rows_sorted, q, over_air, false, into, Direction::AsArrived);
    auto together{by_row || kind != Kind::Usual || (settings.climb_longer && !infill) ?
            std::vector<std::vector<std::vector<std::size_t>>>{} :
            detail::groups(contour, chains, settings.flat)};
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
        bool full;        // S5: laid at full height
    };
    std::vector<FillLine> printed;
    for (const auto &[line, turned] : run.order) {
        FillLine fill{fill_lines[line]};
        fill.flipped = fill_lines[line].flipped != turned;
        const Item item{fill_item(island, fill, fill.flipped)};
        fill.from = item.path.front() - island.shift;
        fill.to = item.path.back() - island.shift;
        printed.push_back(fill);
    }
    const auto hole_walls = [&](const std::size_t set, const Point from, const Reason why, const bool full = false) {
        const auto rows_of_set{detail::chains(sets[set], from, settings.reach_extra)};
        if (full) {
            full_rows(out, island, sets[set], rows_of_set, from, false, true, why, Direction::Outwards);
            return;
        }
        if (settings.one_visit && infill && kind == Kind::Usual) {
            std::vector<std::vector<std::size_t>> in_turn{rows_of_set};
            detail::by_nearest(sets[set], in_turn, 0, from);
            walls_by_row(out, island, sets[set], in_turn, from, false, true, why);
            return;
        }
        const auto found{detail::groups(sets[set], rows_of_set, settings.flat)};
        for (std::size_t i = 0; i < found.size(); ++i)
            walls(out, island, sets[set], found[i], from, infill, false, true, i == 0 ? why : Reason::LaidOnce);
    };
    struct Candidate
    {
        std::size_t set, line;
        double entry, at; // mm along the line: where it comes within reach, and the stop
        bool full;        // S5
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
        // S5: what would be refused is laid at full height where the infill arrives on it.
        bool full{false};
        if (solid && !sparse) {
            if (!settings.hole_full) {
                before.push_back({s, Reason::HoleSolid});
                continue;
            }
            full = true;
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
            if (!settings.hole_full) {
                before.push_back({s, Reason::HoleSmall});
                continue;
            }
            full = true;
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
            if (!settings.hole_full) {
                before.push_back({s, Reason::HoleGrazed});
                continue;
            }
            full = true;
        }
        candidates.push_back({s, line, arrival.stop->at, at, full});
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
            const auto [s, line, entry, at, full]{candidates[c]};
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
            if (full) {
                visits.push_back({s, line, at_start ? 0. : at, 0., true});
                add_walls(standing, s);
                continue;
            }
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
                    if (settings.hole_full) {
                        visits.push_back({s, line, at, 0., true});
                        add_walls(standing, s);
                        continue;
                    }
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
                    if (settings.hole_full) {
                        visits.push_back({s, line, at_start ? 0. : at, 0., true});
                        add_walls(standing, s);
                        continue;
                    }
                    refuse(Reason::HoleGrazed);
                    continue;
                }
            }
            // The nozzle is below the layer's height from where the flow has begun to fall by `lead`.
            visits.push_back({s, line, at_start ? 0. : at, ramp ? at - ramp->from - settings.shape.lead : 0., false});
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
        return item.role.is_bridge()                     ? Reason::Bridge :
            island.monotonic_top && is_top(item.role)    ? Reason::Monotonic :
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
            hole_walls(visit.set, detail::point_at(whole.path, visit.at), visit.at > 0. ? Reason::HoleNoRamp : why,
                visit.full);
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
    out.layer = ++layers;
    up = true;
    change.height = started && std::abs(layer.height - previous_height) > 1e-4;
    change.range = layer.range_border;
    change.custom = layer.custom_gcode;
    change.unequal = layer.height > 0.21 - 1e-4 && layer.height < 0.27 + 1e-4;
    previous_height = layer.height;
    started = true;

    const std::vector<const Island *> islands{in_turn(layer)};
    turn.clear();
    for (const Island *island : islands) {
        turn.push_back(island->id);
        island_of(out, layer, *island);
    }
    outside(out, layer);
    return out;
}

// The islands in turn: the one which ended the layer before first, then the others in their order, round.
inline std::vector<const Island *> Ordering::in_turn(const LayerIn &layer) const
{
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
    return islands;
}

// S4. Parts stand near each other where the nozzle of 45 degrees cannot print one a layer ahead of the other: lines of
// theirs closer than the flat's clearance plus the layer's height (the study, FACT-07).
inline std::vector<LayerOut> Ordering::add_pair(const LayerIn &low, const LayerIn &high)
{
    std::map<int, std::vector<detail::Wall>> walls_of;
    std::vector<int> ids;
    for (const LayerIn *layer : {&low, &high})
        for (const Island &island : layer->islands) {
            if (walls_of.count(island.id) == 0)
                ids.push_back(island.id);
            std::vector<detail::Wall> &walls{walls_of[island.id]};
            for (const ExtrusionEntity *entity : island.walls)
                if (detail::Wall wall{detail::wall_of(*entity, island.shift)}; wall.points.size() > 1)
                    walls.push_back(std::move(wall));
        }
    const double apart{Routes::clearance(settings.flat, 0.45) + std::max(low.height, high.height)};
    const auto near = [&walls_of, apart](const int a, const int b) {
        for (const detail::Wall &of_a : walls_of[a])
            for (const detail::Wall &of_b : walls_of[b]) {
                BoundingBox box(of_a.points);
                box.offset(scaled(apart));
                if (!box.overlap(BoundingBox(of_b.points)))
                    continue;
                for (double at = 0.; at <= of_a.length; at += 0.5)
                    if (detail::nearest(of_b.points, detail::point_at(of_a.points, at)).distance <= apart)
                        return true;
            }
        return false;
    };
    std::map<int, int> group;
    for (const int id : ids)
        group[id] = id;
    for (std::size_t i = 0; i < ids.size(); ++i)
        for (std::size_t j = i + 1; j < ids.size(); ++j)
            if (group[ids[i]] != group[ids[j]] && near(ids[i], ids[j])) {
                const int from{group[ids[j]]}, to{group[ids[i]]};
                for (auto &[id, own] : group)
                    if (own == from)
                        own = to;
            }

    const auto change_of = [this](const LayerIn &layer) {
        Change next;
        next.height = started && std::abs(layer.height - previous_height) > 1e-4;
        next.range = layer.range_border;
        next.custom = layer.custom_gcode;
        next.unequal = layer.height > 0.21 - 1e-4 && layer.height < 0.27 + 1e-4;
        previous_height = layer.height;
        started = true;
        return next;
    };
    const Change of_low{change_of(low)}, of_high{change_of(high)};
    const std::vector<const Island *> of_first{in_turn(low)}, of_second{in_turn(high)};
    std::vector<int> order_of_groups;
    const auto note = [&order_of_groups, &group](const int id) {
        if (std::find(order_of_groups.begin(), order_of_groups.end(), group[id]) == order_of_groups.end())
            order_of_groups.push_back(group[id]);
    };
    for (const Island *island : of_first)
        note(island->id);
    for (const Island &island : high.islands)
        note(island.id);

    const int low_layer{++layers}, high_layer{++layers};
    std::vector<LayerOut> blocks;
    bool first_low{true}, first_high{true};
    turn.clear();
    for (const int which : order_of_groups)
        for (const bool upper_layer : {false, true}) {
            const LayerIn &layer{upper_layer ? high : low};
            std::vector<const Island *> islands;
            for (const Island *island : upper_layer ? of_second : of_first)
                if (group[island->id] == which)
                    islands.push_back(island);
            if (islands.empty())
                continue;
            LayerOut out;
            out.z = layer.z, out.height = layer.height;
            out.layer = upper_layer ? high_layer : low_layer;
            // A climb is possible where the block before lies on the layer below.
            up = blocks.empty() ? true : blocks.back().layer == out.layer - 1;
            change = upper_layer ? of_high : of_low;
            for (const Island *island : islands)
                island_of(out, layer, *island);
            bool &first{upper_layer ? first_high : first_low};
            if (first)
                outside(out, layer);
            first = false;
            if (upper_layer)
                for (const Island *island : islands)
                    turn.push_back(island->id);
            blocks.push_back(std::move(out));
        }
    return blocks;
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

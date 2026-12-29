#ifndef arachne3d_links_hpp_
#define arachne3d_links_hpp_

// Arachne 3D, stage 0, STEP-05B: the links between the lines of sparse infill chosen again, every line where it was
// (S1), and turns where two of them cross (L13). A test tool: it counts, it makes no G-code.
//
// A line has two ends on the border of its area. A link runs along the border from an end to the next one. It may be no
// longer than the project's infill_anchor_max and may not lie on a line: more than 0.6 mm of it, away from its own two
// ends, within a quarter millimetre of a line's centre (the walk of Arachne3D²). Of all such choices the one with the
// most links is taken, of these the shortest. Where two lines cross, the path may turn from one into the other and come
// back the same way later: a closed round goes into whatever crosses it.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"

namespace RouteTest::Links {

using namespace Slic3r;

// A path of infill. of_line[i] tells whether the segment from points[i] to points[i + 1] belongs to a line.
struct Piece
{
    Points points;
    std::vector<bool> of_line;
    bool closed() const { return points.size() > 2 && points.front() == points.back(); }
};

struct Chosen
{
    std::vector<Piece> pieces;
    std::size_t links{0};
    double link_mm{0.};
    // Ends left without a partner: no border beside them; an odd number on their border; every way to a neighbour is
    // too long, or would lie on a line.
    std::size_t off_border{0}, odd{0}, too_long{0}, no_room{0};
};

inline double mm(const Point &a, const Point &b) { return unscaled((a - b).cast<double>().norm()); }

inline double length_of(const Points &points)
{
    double result{0.};
    for (std::size_t i = 1; i < points.size(); ++i)
        result += mm(points[i - 1], points[i]);
    return result;
}

struct Foot
{
    double distance{std::numeric_limits<double>::infinity()}; // mm
    std::size_t segment{0};
    double along{0.}; // mm along the polyline
    Point point{};
};

inline Foot foot_on(const Points &points, const Point &from)
{
    Foot result;
    double along{0.};
    for (std::size_t i = 1; i < points.size(); ++i) {
        const Vec2d a{points[i - 1].cast<double>()}, b{points[i].cast<double>()}, p{from.cast<double>()};
        const Vec2d d{b - a};
        const double squared{d.squaredNorm()};
        const double u{squared > 0. ? std::clamp((p - a).dot(d) / squared, 0., 1.) : 0.};
        const Vec2d foot{a + u * d};
        const double distance{unscaled((p - foot).norm())};
        const double length{unscaled(std::sqrt(squared))};
        if (distance < result.distance)
            result = {distance, i - 1, along + u * length,
                Point(coord_t(std::llround(foot.x())), coord_t(std::llround(foot.y())))};
        along += length;
    }
    return result;
}

// The way round a closed polyline from `from` to `to` mm along it, forwards.
inline Points arc_of(const Points &loop, const double from, const double to)
{
    const double total{length_of(loop)};
    const double span{std::fmod(to - from + 2. * total, total)};
    const auto at = [&loop](double along) {
        for (std::size_t i = 1; i < loop.size(); ++i) {
            const double length{mm(loop[i - 1], loop[i])};
            if (along <= length || i + 1 == loop.size()) {
                const double u{length > 0. ? std::clamp(along / length, 0., 1.) : 0.};
                return Point(loop[i - 1] + ((loop[i] - loop[i - 1]).cast<double>() * u).cast<coord_t>());
            }
            along -= length;
        }
        return loop.front();
    };
    Points result{at(from)};
    // The corners passed, in order.
    std::vector<std::pair<double, Point>> corners;
    double along{0.};
    for (std::size_t i = 1; i < loop.size(); ++i) {
        along += mm(loop[i - 1], loop[i]);
        const double ahead{std::fmod(along - from + 2. * total, total)};
        if (ahead > 1e-6 && ahead < span - 1e-6)
            corners.push_back({ahead, loop[i]});
    }
    std::sort(corners.begin(), corners.end(),
        [](const auto &a, const auto &b) { return a.first < b.first; });
    for (const auto &[ahead, corner] : corners)
        result.push_back(corner);
    result.push_back(at(std::fmod(from + span, total)));
    return result;
}

// Whether the boxes of two segments, the second widened by `by`, meet.
inline bool boxes_meet(const Point &a, const Point &b, const Point &c, const Point &d, const coord_t by)
{
    return std::max(a.x(), b.x()) + by >= std::min(c.x(), d.x()) && std::min(a.x(), b.x()) - by <= std::max(c.x(), d.x()) &&
        std::max(a.y(), b.y()) + by >= std::min(c.y(), d.y()) && std::min(a.y(), b.y()) - by <= std::max(c.y(), d.y());
}

// Whether a link along `course` would lie on a line.
inline bool lies_on_line(const Points &course, const std::vector<Points> &lines)
{
    // Only the segments which come near the course at all.
    Point low{course.front()}, high{course.front()};
    for (const Point &point : course) {
        low = Point(std::min(low.x(), point.x()), std::min(low.y(), point.y()));
        high = Point(std::max(high.x(), point.x()), std::max(high.y(), point.y()));
    }
    std::vector<Points> near;
    for (const Points &line : lines)
        for (std::size_t i = 1; i < line.size(); ++i)
            if (boxes_meet(line[i - 1], line[i], low, high, coord_t(scale_(0.3))))
                near.push_back({line[i - 1], line[i]});
    const double total{length_of(course)};
    double along{0.}, on{0.};
    for (std::size_t i = 1; i < course.size(); ++i) {
        const double length{mm(course[i - 1], course[i])};
        const int parts{std::max(1, int(std::ceil(length / 0.1)))};
        for (int k = 0; k < parts; ++k) {
            const double middle{along + length * (k + 0.5) / parts};
            if (middle <= 0.6 || middle >= total - 0.6)
                continue;
            const Point point{course[i - 1] +
                ((course[i] - course[i - 1]).cast<double>() * ((k + 0.5) / parts)).cast<coord_t>()};
            for (const Points &line : near)
                if (boxes_meet(line.front(), line.back(), point, point, coord_t(scale_(0.3))) &&
                    foot_on(line, point).distance <= 0.25) {
                    on += length / parts;
                    break;
                }
        }
        along += length;
    }
    return on > 0.6;
}

// The border of the area on which the ends of the lines lie: the area shrunk by what the ends are inside of it.
inline std::vector<Points> border_of(const ExPolygons &area, const std::vector<Points> &lines)
{
    std::vector<Points> outline;
    for (const ExPolygon &part : area) {
        Points contour{part.contour.points};
        contour.push_back(contour.front());
        outline.push_back(std::move(contour));
        for (const Polygon &hole : part.holes) {
            Points points{hole.points};
            points.push_back(points.front());
            outline.push_back(std::move(points));
        }
    }
    std::vector<double> inside;
    for (const Points &line : lines)
        for (const Point &end : {line.front(), line.back()}) {
            double nearest{std::numeric_limits<double>::infinity()};
            for (const Points &loop : outline)
                nearest = std::min(nearest, foot_on(loop, end).distance);
            if (nearest < 1.)
                inside.push_back(nearest);
        }
    if (inside.empty())
        return outline;
    std::nth_element(inside.begin(), inside.begin() + inside.size() / 2, inside.end());
    const double by{inside[inside.size() / 2]};
    if (by < 0.01)
        return outline;
    std::vector<Points> result;
    for (const ExPolygon &part : offset_ex(area, -float(scale_(by)))) {
        Points contour{part.contour.points};
        contour.push_back(contour.front());
        result.push_back(std::move(contour));
        for (const Polygon &hole : part.holes) {
            Points points{hole.points};
            points.push_back(points.front());
            result.push_back(std::move(points));
        }
    }
    return result;
}

// Of the gaps between the ports of one loop (gap g from port g to port g + 1, the last one back to the first where
// `round`), the most which share no port, of these the shortest together. A gap which does not fit has no length.
inline std::vector<std::size_t> best_links(const std::vector<std::pair<bool, double>> &gaps, const bool round)
{
    const auto better = [](const std::pair<std::size_t, double> &a, const std::pair<std::size_t, double> &b) {
        return a.first != b.first ? a.first > b.first : a.second < b.second;
    };
    // On a row of gaps: of neighbours not both.
    const auto row = [&gaps, &better](const std::size_t from, const std::size_t to) {
        const std::size_t n{to > from ? to - from : 0};
        std::vector<std::pair<std::size_t, double>> best(n + 2, {0, 0.});
        std::vector<bool> taken(n, false);
        for (std::size_t i = n; i-- > 0;) {
            best[i] = best[i + 1];
            if (gaps[from + i].first) {
                const std::pair<std::size_t, double> with{best[i + 2].first + 1, best[i + 2].second + gaps[from + i].second};
                if (better(with, best[i]))
                    best[i] = with, taken[i] = true;
            }
        }
        std::vector<std::size_t> chosen;
        for (std::size_t i = 0; i < n;)
            if (taken[i])
                chosen.push_back(from + i), i += 2;
            else
                ++i;
        return std::make_pair(best[0], chosen);
    };
    const std::size_t n{gaps.size()};
    if (!round || n < 3) {
        if (round && n == 2) // two ports: the two ways round, one of them
            return gaps[0].first && (!gaps[1].first || gaps[0].second <= gaps[1].second) ? std::vector<std::size_t>{0} :
                gaps[1].first                                                            ? std::vector<std::size_t>{1} :
                                                                                           std::vector<std::size_t>{};
        return row(0, n).second;
    }
    auto without{row(0, n - 1)};
    if (gaps[n - 1].first) {
        auto with{row(1, n - 2)};
        with.first.first += 1, with.first.second += gaps[n - 1].second;
        if (better(with.first, without.first)) {
            with.second.push_back(n - 1);
            return with.second;
        }
    }
    return without.second;
}

// The lines of one area, each a polyline as generated without any link, and the area they were made in.
inline Chosen choose(const std::vector<Points> &lines, const ExPolygons &area, const double longest)
{
    Chosen result;
    const std::vector<Points> border{border_of(area, lines)};
    struct Port
    {
        std::size_t line, end; // end 0: the front
        double along;
    };
    std::vector<std::vector<Port>> ports(border.size());
    std::vector<std::pair<std::size_t, Points>> partner(2 * lines.size(), {std::numeric_limits<std::size_t>::max(), {}});
    for (std::size_t l = 0; l < lines.size(); ++l)
        for (std::size_t e = 0; e < 2; ++e) {
            const Point &end{e == 0 ? lines[l].front() : lines[l].back()};
            std::size_t loop{border.size()};
            Foot nearest;
            for (std::size_t b = 0; b < border.size(); ++b)
                if (const Foot foot{foot_on(border[b], end)}; foot.distance < nearest.distance)
                    nearest = foot, loop = b;
            if (loop == border.size() || nearest.distance > 0.3)
                ++result.off_border;
            else
                ports[loop].push_back({l, e, nearest.along});
        }
    for (std::size_t b = 0; b < border.size(); ++b) {
        std::vector<Port> &on{ports[b]};
        if (on.empty())
            continue;
        std::sort(on.begin(), on.end(), [](const Port &a, const Port &c) { return a.along < c.along; });
        const std::size_t m{on.size()};
        const double total{length_of(border[b])};
        std::vector<std::pair<bool, double>> gaps;
        std::vector<Points> courses;
        std::vector<int> why; // 0 fits, 1 too long, 2 on a line
        for (std::size_t g = 0; m > 1 && g < m; ++g) {
            const Port &from{on[g]}, &to{on[(g + 1) % m]};
            const double length{std::fmod(to.along - from.along + total, total)};
            courses.push_back(arc_of(border[b], from.along, to.along));
            const bool itself{from.line == to.line};
            const int fault{length > longest ? 1 : itself ? 0 : lies_on_line(courses.back(), lines) ? 2 : 0};
            why.push_back(fault);
            gaps.push_back({fault == 0, length});
        }
        std::vector<bool> linked(m, false);
        for (const std::size_t g : best_links(gaps, true)) {
            const std::size_t i{g}, j{(g + 1) % m};
            linked[i] = linked[j] = true;
            const std::size_t a{2 * on[i].line + on[i].end}, c{2 * on[j].line + on[j].end};
            Points back{courses[g]};
            std::reverse(back.begin(), back.end());
            partner[a] = {c, courses[g]};
            partner[c] = {a, std::move(back)};
            ++result.links;
            result.link_mm += gaps[g].second;
        }
        std::size_t left{0};
        for (std::size_t i = 0; i < m; ++i) {
            if (linked[i])
                continue;
            ++left;
            // One end of an odd number stays over whatever is done; else the gaps beside it tell why.
            if (m % 2 == 1 && left == 1)
                ++result.odd;
            else if (m < 2)
                ++result.odd;
            else if (why[i] == 2 || why[(i + m - 1) % m] == 2)
                ++result.no_room;
            else if (why[i] == 1 || why[(i + m - 1) % m] == 1)
                ++result.too_long;
            else
                ++result.odd;
        }
    }
    // Follow lines and links: first from the ends without a partner, then the closed rounds.
    std::vector<bool> used(lines.size(), false);
    const auto follow = [&](const std::size_t first) {
        Piece piece;
        std::size_t port{first};
        while (true) {
            const std::size_t l{port / 2};
            if (used[l])
                break;
            used[l] = true;
            Points points{lines[l]};
            if (port % 2 == 1)
                std::reverse(points.begin(), points.end());
            for (const Point &point : points) {
                if (piece.points.empty())
                    piece.points.push_back(point);
                else if (piece.points.back() != point) {
                    piece.points.push_back(point);
                    piece.of_line.push_back(true);
                }
            }
            const std::size_t other{port ^ 1};
            const std::size_t next{partner[other].first};
            if (next == std::numeric_limits<std::size_t>::max())
                break;
            const Points &link{partner[other].second};
            const Point &to{next % 2 == 0 ? lines[next / 2].front() : lines[next / 2].back()};
            Points course{link};
            course.push_back(to);
            for (const Point &point : course)
                if (piece.points.back() != point) {
                    piece.points.push_back(point);
                    piece.of_line.push_back(false);
                }
            port = next;
        }
        result.pieces.push_back(std::move(piece));
    };
    for (std::size_t port = 0; port < 2 * lines.size(); ++port)
        if (!used[port / 2] && partner[port].first == std::numeric_limits<std::size_t>::max())
            follow(port);
    for (std::size_t l = 0; l < lines.size(); ++l)
        if (!used[l]) {
            follow(2 * l);
            Piece &round{result.pieces.back()};
            if (round.points.front() != round.points.back())
                round.points.back() = round.points.front();
        }
    return result;
}

// Where two segments cross inside both, at 30 degrees or more and away from their ends.
inline bool crossing(const Point &a, const Point &b, const Point &c, const Point &d, Point &at)
{
    const Vec2d p{a.cast<double>()}, r{(b - a).cast<double>()}, q{c.cast<double>()}, s{(d - c).cast<double>()};
    const double across{r.x() * s.y() - r.y() * s.x()};
    if (std::abs(across) < 0.5 * r.norm() * s.norm())
        return false;
    const double t{((q - p).x() * s.y() - (q - p).y() * s.x()) / across};
    const double u{((q - p).x() * r.y() - (q - p).y() * r.x()) / across};
    const double of_r{scale_(0.5) / r.norm()}, of_s{scale_(0.5) / s.norm()};
    if (t < of_r || t > 1. - of_r || u < of_s || u > 1. - of_s)
        return false;
    const Vec2d x{p + t * r};
    at = Point(coord_t(std::llround(x.x())), coord_t(std::llround(x.y())));
    return true;
}

// The closed `round` put into `into` at a place where both cross, if there is one.
inline bool splice(Piece &into, const Piece &round)
{
    Point low{round.points.front()}, high{round.points.front()};
    for (const Point &point : round.points) {
        low = Point(std::min(low.x(), point.x()), std::min(low.y(), point.y()));
        high = Point(std::max(high.x(), point.x()), std::max(high.y(), point.y()));
    }
    for (std::size_t i = 0; i + 1 < into.points.size(); ++i) {
        if (!into.of_line[i] || !boxes_meet(into.points[i], into.points[i + 1], low, high, 0))
            continue;
        for (std::size_t j = 0; j + 1 < round.points.size(); ++j) {
            Point at;
            if (!round.of_line[j] ||
                !boxes_meet(into.points[i], into.points[i + 1], round.points[j], round.points[j + 1], 0) ||
                !crossing(into.points[i], into.points[i + 1], round.points[j], round.points[j + 1], at))
                continue;
            Piece result;
            result.points.assign(into.points.begin(), into.points.begin() + std::ptrdiff_t(i) + 1);
            result.of_line.assign(into.of_line.begin(), into.of_line.begin() + std::ptrdiff_t(i));
            const auto add = [&result](const Point &point, const bool line) {
                result.points.push_back(point);
                result.of_line.push_back(line);
            };
            add(at, true);
            // Round from the crossing and back to it.
            const std::size_t n{round.points.size() - 1};
            add(round.points[j + 1], true);
            for (std::size_t k = 1; k < n; ++k) {
                const std::size_t from{(j + k) % n};
                add(round.points[from + 1], round.of_line[from]);
            }
            add(at, true);
            add(into.points[i + 1], true);
            for (std::size_t k = i + 1; k + 1 < into.points.size(); ++k)
                add(into.points[k + 1], into.of_line[k]);
            into = std::move(result);
            return true;
        }
    }
    return false;
}

// Turns where lines cross: every closed round goes into a piece which crosses it, open pieces first. How many turns.
inline std::size_t turn_at_crossings(std::vector<Piece> &pieces)
{
    std::size_t turns{0};
    for (bool again{true}; again;) {
        again = false;
        for (std::size_t r = 0; r < pieces.size() && !again; ++r) {
            if (!pieces[r].closed())
                continue;
            for (const bool open : {true, false}) {
                for (std::size_t i = 0; i < pieces.size() && !again; ++i) {
                    if (i == r || pieces[i].closed() == open)
                        continue;
                    if (splice(pieces[i], pieces[r])) {
                        pieces.erase(pieces.begin() + std::ptrdiff_t(r));
                        ++turns;
                        again = true;
                    }
                }
                if (again)
                    break;
            }
        }
    }
    return turns;
}

} // namespace RouteTest::Links

#endif // arachne3d_links_hpp_

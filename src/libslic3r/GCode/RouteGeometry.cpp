#include "RouteGeometry.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/JoinedPath/JoinShape.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

// Height of the nozzle and of the element, as shares of the layer height (Sample::z and Sample::height).
struct Bead
{
    double z, height;
};

// What a rounded bead is wider than its section over its height, per mm of height.
constexpr double BeadRounding{1. - PI / 4.};

// The width written for a bead: that of the rounded rectangle of its section (mm2) and height.
double width_of_bead(const double section, const double height) { return section / height + height * BeadRounding; }

// Its height, from its section and its width.
double height_of_bead(const double section, const double width)
{
    return (width - std::sqrt(std::max(0., width * width - 4. * BeadRounding * section))) / (2. * BeadRounding);
}

Bead bead_of(const Level level)
{
    switch (level) {
    case Level::Lower: return {0.5, 0.5};
    case Level::Upper: return {1., 0.5};
    case Level::Full: break;
    }
    return {1., 1.};
}

// Points per link at which the curvature of the path is taken.
constexpr int BendPoints{200};
// mm: two places on a loop closer than this are the same.
constexpr double ArcTolerance{1e-6};
// mm: a joint link of Half height ends on its external this close to its place.
constexpr double AnchorTolerance{1e-3};
// Shares of the layer height: a segment that rises by more is on the ramp.
constexpr double ClimbTolerance{1e-9};
// An end ramp at a corner of the model goes on only with points this many times further forwards than
// sideways (14 degrees off the loop at most).
constexpr double CornerForward{4.};

// A loop prepared for the builder. Places on it are arc lengths in mm, taken modulo its length.
class Ring
{
public:
    // `external`: the reference external of the wall, if this is another loop of it.
    explicit Ring(const LoopLine &line, const Ring *external = nullptr) : m_line{&line}
    {
        Linesf lines;
        for (std::size_t i = 0; i + 1 < line.points.size(); ++i)
            lines.emplace_back(line.points[i], line.points[i + 1]);
        m_lines = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
        this->measure_heading(external);
    }

    double length() const { return m_line->arc.back(); }

    double wrap(const double s) const
    {
        const double wrapped{std::fmod(s, this->length())};
        return wrapped < 0. ? wrapped + this->length() : wrapped;
    }

    // The signed way from a to b, the shorter one round the loop.
    double shortest(const double a, const double b) const
    {
        const double way{this->wrap(b - a)};
        return way > this->length() / 2. ? way - this->length() : way;
    }

    // The segment that ends at s or has s inside.
    std::size_t segment(const double s) const
    {
        const double at{this->wrap(s)};
        if (at <= ArcTolerance)
            return m_line->attributes.size() - 1;
        const auto end{std::lower_bound(m_line->arc.begin(), m_line->arc.end(), at - ArcTolerance)};
        const std::size_t next{std::size_t(std::max<std::ptrdiff_t>(1, end - m_line->arc.begin()))};
        return std::min(next, m_line->attributes.size()) - 1;
    }

    const ExtrusionAttributes &attributes(const double s) const { return m_line->attributes[this->segment(s)]; }

    Vec2d point(const double s) const
    {
        const std::size_t i{this->segment(s)};
        double along{this->wrap(s) - m_line->arc[i]};
        if (along < -ArcTolerance) // s is the start of the loop, seen as the end of the last segment
            along += this->length();
        const Vec2d a{m_line->points[i]};
        const Vec2d b{m_line->points[i + 1]};
        return a + (b - a) * (along / (m_line->arc[i + 1] - m_line->arc[i]));
    }

    Vec2d direction(const double s) const
    {
        const std::size_t i{this->segment(s)};
        return (m_line->points[i + 1] - m_line->points[i]).normalized();
    }

    double nearest(const Vec2d &point) const
    {
        const auto [distance, line, nearest]{m_lines.distance_from_lines_extra<false>(point)};
        return this->wrap(m_line->arc[line] + (nearest - m_line->points[line]).norm());
    }

    // Distance to the next vertex from s, forwards (direction 1) or backwards (-1).
    double to_vertex(const double s, const int direction) const
    {
        const std::vector<double> &arc{m_line->arc};
        double at{this->wrap(s)};
        if (direction > 0) {
            const auto next{std::upper_bound(arc.begin(), arc.end(), at + ArcTolerance)};
            return (next == arc.end() ? this->length() + arc[1] : *next) - at;
        }
        if (at <= ArcTolerance)
            at += this->length();
        const auto next{std::lower_bound(arc.begin(), arc.end(), at - ArcTolerance)};
        return at - *std::prev(next);
    }

    // s is at a vertex where the loop turns by more than CornerAngle.
    bool at_sharp_vertex(const double s) const
    {
        const double at{this->wrap(s)};
        if (at <= ArcTolerance || at >= this->length() - ArcTolerance)
            return m_sharp.front();
        const std::size_t next{this->segment(at) + 1};
        return std::abs(m_line->arc[next] - at) <= 2. * ArcTolerance && m_sharp[next % m_sharp.size()];
    }

    // The place beside arc s, `distance` mm to the left of the loop (negative: to the right), on the loop
    // offset by that distance with mitred corners. `corner`: it is the mitre of a corner of the loop.
    struct Beside
    {
        Vec2d point;
        bool corner;
    };
    Beside beside(const double s, const double distance) const
    {
        const std::size_t count{m_line->attributes.size()};
        const std::size_t i{this->segment(s)};
        const double length{m_line->arc[i + 1] - m_line->arc[i]};
        double along{this->wrap(s) - m_line->arc[i]};
        if (along < -ArcTolerance) // as in point()
            along += this->length();
        const auto left = [this](const std::size_t segment) {
            const Vec2d direction{(m_line->points[segment + 1] - m_line->points[segment]).normalized()};
            return Vec2d{-direction.y(), direction.x()};
        };
        // Where the offset of this segment begins and ends, in mm along the segment: past its ends on
        // the outer side of a turn, short of them on the inner one.
        const double low{distance * std::tan(m_turns[i] / 2.)};
        const double high{length - distance * std::tan(m_turns[(i + 1) % count] / 2.)};
        std::size_t vertex;
        if (along <= std::max(low, ArcTolerance))
            vertex = i;
        else if (along >= std::min(high, length - ArcTolerance))
            vertex = (i + 1) % count;
        else
            return {m_line->points[i] + (m_line->points[i + 1] - m_line->points[i]) * (along / length) +
                        left(i) * distance, false};
        const Vec2d in{left(vertex == 0 ? count - 1 : vertex - 1)};
        const Vec2d out{left(vertex)};
        const double spread{1. + in.dot(out)};
        const Vec2d mitre{spread > 0.1 ? Vec2d{(in + out) / spread} : left(i)}; // else: the loop turns back
        return {m_line->points[vertex] + mitre * distance, m_sharp[vertex]};
    }

    // A vertex of a corner lies within `distance` of s.
    bool has_corner_within(const double s, const double distance) const
    {
        for (std::size_t i = 0; i < m_corner.size(); ++i)
            if (m_corner[i] && std::abs(this->shortest(s, m_line->arc[i])) <= distance)
                return true;
        return false;
    }

    // Signed curvature of the model here, positive where the loop turns left. Corners are not counted.
    double curvature(const double s) const
    {
        return (this->heading(s + CurvatureWindow) - this->heading(s - CurvatureWindow)) / (2. * CurvatureWindow);
    }

private:
    // The heading of the loop without its corners, as knots of a piecewise linear function of the arc:
    // constant along a segment, turning within CurvatureWindow of its ends.
    void measure_heading(const Ring *external)
    {
        const std::vector<Vec2d> &points{m_line->points};
        const std::size_t count{m_line->attributes.size()};
        std::vector<double> &turns{m_turns};
        for (std::size_t i = 0; i < count; ++i) {
            const Vec2d direction{points[i + 1] - points[i]};
            const Vec2d incoming{points[i == 0 ? count : i] - points[i == 0 ? count - 1 : i - 1]};
            turns.push_back(std::atan2(cross2(incoming, direction), incoming.dot(direction)));
            m_sharp.push_back(std::abs(turns.back()) > CornerAngle);
        }
        m_corner = this->corners(turns);
        if (external != nullptr)
            for (std::size_t i = 0; i < count; ++i)
                m_corner[i] = m_corner[i] || external->is_beside_corner(points[i]);
        double heading{0.};
        for (std::size_t i = 0; i < count; ++i) {
            const double smooth{m_corner[i] ? 0. : turns[i]};
            if (i == 0)
                m_turn = smooth; // the closing vertex, which is passed at the end of the lap
            else {
                heading += smooth;
                m_turn += smooth;
            }
            const double inset{std::min((m_line->arc[i + 1] - m_line->arc[i]) / 2., CurvatureWindow)};
            m_knots.emplace_back(m_line->arc[i] + inset, heading);
            if (m_line->arc[i + 1] - inset > m_knots.back().first + ArcTolerance)
                m_knots.emplace_back(m_line->arc[i + 1] - inset, heading);
        }
    }

    // The place of this loop nearest to `point` is within CornerReach of a vertex of a corner.
    bool is_beside_corner(const Vec2d &point) const
    {
        const double at{this->nearest(point)};
        const std::size_t i{this->segment(at)};
        const double to_end{std::abs(this->shortest(at, m_line->arc[i + 1]))};
        const double to_start{std::abs(this->shortest(at, m_line->arc[i]))};
        return (m_corner[i] && to_start <= CornerReach) || (m_corner[(i + 1) % m_corner.size()] && to_end <= CornerReach);
    }

    // The vertices of the corners: wherever the loop turns by more than CornerAngle within CornerLength,
    // those that turn that way. A sharp corner is one vertex, a rounded one several.
    std::vector<bool> corners(const std::vector<double> &turns) const
    {
        const std::size_t count{turns.size()};
        std::vector<bool> corner(count, false);
        for (std::size_t first = 0; first < count; ++first) {
            double total{0.};
            std::size_t left{0}, right{0}; // vertices from `first` on that are part of such a turn
            for (std::size_t k = 0; k < count; ++k) {
                const std::size_t i{(first + k) % count};
                if (this->wrap(m_line->arc[i] - m_line->arc[first]) > CornerLength)
                    break;
                total += turns[i];
                if (total > CornerAngle)
                    left = k + 1;
                else if (total < -CornerAngle)
                    right = k + 1;
            }
            for (std::size_t k = 0; k < std::max(left, right); ++k) {
                const std::size_t i{(first + k) % count};
                if ((k < left && turns[i] > 0.) || (k < right && turns[i] < 0.))
                    corner[i] = true;
            }
        }
        return corner;
    }

    double heading(const double s) const
    {
        const double lap{std::floor(s / this->length())};
        const double at{s - lap * this->length()};
        const auto after{std::upper_bound(m_knots.begin(), m_knots.end(), at,
            [](const double value, const std::pair<double, double> &knot) { return value < knot.first; })};
        const std::pair<double, double> a{after == m_knots.begin() ?
            std::pair<double, double>{m_knots.back().first - this->length(), m_knots.back().second - m_turn} :
            *std::prev(after)};
        const std::pair<double, double> b{after == m_knots.end() ?
            std::pair<double, double>{m_knots.front().first + this->length(), m_knots.front().second + m_turn} :
            *after};
        const double u{b.first > a.first ? (at - a.first) / (b.first - a.first) : 0.};
        return a.second + (b.second - a.second) * u + lap * m_turn;
    }

    const LoopLine *m_line;
    AABBTreeLines::LinesDistancer<Linef> m_lines;
    std::vector<double> m_turns;                    // [i]: at points[i], positive to the left
    std::vector<bool> m_sharp;                      // [i]: at points[i]
    std::vector<bool> m_corner;                     // [i]: points[i] is part of a corner
    std::vector<std::pair<double, double>> m_knots; // arc, heading
    double m_turn{0.};                              // of a whole lap, without corners
};

double spacing(const ExtrusionAttributes &attributes)
{
    return Flow::rounded_rectangle_extrusion_spacing(attributes.width, attributes.height);
}

// The rule for the flow at joints (RouteDefaults), as a route with links of this length applies it. All 0: without it.
struct JointRule
{
    // Spacings by which the place lags: of the link onto the external, of the step off it, of the end bead, of a link
    // between internals and of the link onto a hole's external. fade_lag: of the fade over the ramp.
    double place_lag{0.}, step_lag{0.}, end_lag{0.}, parallel_lag{0.}, hole_lag{0.}, fade_lag{0.};
    // Extra plastic as shares: on joint moves, on the step off the external, and over the start bead.
    double reserve{0.}, step_reserve{0.}, over_start{0.};
    // On the flat of the external behind the ramp: the share, and the mm from the end of the ramp.
    double behind{0.}, behind_length{0.};
};

// `last_step`: the path ends on the line onto which it steps off the external. `lines`: of the wall.
JointRule joint_rule(const Shape &shape, const bool last_step, const std::size_t lines)
{
    if (shape.link < JointRuleMinLink)
        return {};
    // Short or steep: the lines are changed over on little path.
    const bool short_transition{
        shape.link * DefaultSigmoidSteepness / shape.steepness < JointShortTransition};
    const Tuning &values{shape.tuning};
    JointRule rule{values.joint_lag, last_step ? values.last_step_lag : values.joint_lag,
        last_step ? values.last_step_bead_lag : values.joint_lag, values.joint_lag_inner, values.joint_lag_hole,
        values.fade_lag, values.joint_extra, last_step && lines == 2 ? values.last_step_extra : values.joint_extra,
        short_transition ? values.joint_extra : 0.};
    if (last_step && short_transition) {
        rule.behind = values.last_step_behind_extra;
        rule.behind_length = shape.link;
    } else if (shape.ramp < JointShortRamp) {
        rule.behind = values.joint_extra;
        rule.behind_length = values.flat_after_ramp;
    }
    return rule;
}

// The share of a link by which its path is behind its plastic at the middle, `place_lag` spacings of path, for lines
// this far apart. 0 at a `place_lag` of 0.
double lag_share(const double place_lag, const double spacing, const double link)
{
    return std::min(JointMaxPlaceLag, place_lag * spacing / link);
}

// The u of the S-curve which the path of a link has reached at u, 0 to 1: nothing behind at the ends, `lag` behind at
// the middle. Its derivatives are 1 - 4 lag (1 - 2 u) and 8 lag.
double behind(const double u, const double lag) { return u - 4. * lag * u * (1. - u); }

// One place of a link: a point on the loop that is walked along, and the nearest point on the other one.
struct Station
{
    double walk;    // arc on the walked loop, not wrapped
    double partner; // arc on the other loop
    Vec2d point;
    Vec2d partner_point;
    double spacing; // mean of the two beads here
    double middle;  // mm along the middle line, 0 at the start of the link
};

Station station(const Ring &walk, const Ring &other, const double s)
{
    const Vec2d point{walk.point(s)};
    const double partner{other.nearest(point)};
    return {s, partner, point, other.point(partner),
        (spacing(walk.attributes(s)) + spacing(other.attributes(partner))) / 2., 0.};
}

// The stations from the centre of a link to half a link length on the middle line, forwards or backwards.
// The centre is not included.
std::optional<std::vector<Station>> half_link(
    const Ring &walk, const Ring &other, const Station &centre, const double half, const int direction,
    const double link_step
)
{
    std::vector<Station> stations;
    Station previous{centre};
    double covered{0.};
    while (true) {
        const double step{std::min(link_step, walk.to_vertex(previous.walk, direction))};
        Station next{station(walk, other, previous.walk + direction * step)};
        const Vec2d moved{(next.point + next.partner_point) - (previous.point + previous.partner_point)};
        const double advance{moved.norm() / 2.}; // of the middle line
        const bool last{covered + advance >= half};
        if (last)
            next = station(walk, other, previous.walk + direction * step * (half - covered) / advance);
        covered = last ? half : covered + advance;
        next.middle = half + direction * covered;
        stations.push_back(next);
        if (last)
            return stations;
        if (std::abs(next.walk - centre.walk) > walk.length() / 2.)
            return std::nullopt;
        previous = next;
    }
}

// A link followed along one of its two loops.
struct Trace
{
    std::vector<Station> stations; // in print direction
    bool walks_from;               // the walked loop is the one the link leaves
    std::size_t middle{0};         // the station at the centre of the link
};

std::optional<Trace> trace(
    const Ring &walk, const Ring &other, const double centre, const double link, const bool walks_from,
    const double link_step
)
{
    Station middle{station(walk, other, centre)};
    middle.middle = link / 2.;
    std::optional<std::vector<Station>> before{half_link(walk, other, middle, link / 2., -1, link_step)};
    const std::optional<std::vector<Station>> after{half_link(walk, other, middle, link / 2., 1, link_step)};
    if (!before || !after)
        return std::nullopt;

    Trace result{std::move(*before), walks_from};
    std::reverse(result.stations.begin(), result.stations.end());
    result.middle = result.stations.size();
    result.stations.push_back(middle);
    result.stations.insert(result.stations.end(), after->begin(), after->end());

    for (std::size_t i = 0; i < result.stations.size(); ++i) {
        const Station &at{result.stations[i]};
        const double apart{(at.point - at.partner_point).norm()};
        if (apart < MinLinkSpacing * at.spacing || apart > MaxLinkSpacing * at.spacing)
            return std::nullopt;
        if (i > 0) {
            const Station &previous{result.stations[i - 1]};
            const double advance{other.shortest(previous.partner, at.partner)};
            const double jump{MaxPartnerJump * at.spacing};
            if (advance < -jump || advance > MaxPartnerRate * (at.walk - previous.walk) + jump)
                return std::nullopt;
        }
    }
    return result;
}

// Where a station of a trace lies on the loop its link leaves and on the one it goes to.
struct Sides
{
    Vec2d from, to; // points
    double from_arc, to_arc;
};

Sides sides(const Trace &way, const Station &at)
{
    return way.walks_from ? Sides{at.point, at.partner_point, at.walk, at.partner} :
                            Sides{at.partner_point, at.point, at.partner, at.walk};
}

// Whether the link reaches, on the loop it does not follow, the place arc `wanted` where the plan has it: the
// partner of its centre is within half a link of it. Followed along the inner loop, the partner is the nearest point
// of the outer one, and beside a feature only one of the two loops goes into that is far from the plan's place. The
// laps of the outer loop would then stop short of the link, or pass the stretch between twice.
bool meets_plan(const Trace &way, const Ring &other, const double wanted, const double link)
{
    return std::abs(other.shortest(way.stations[way.middle].partner, wanted)) <= link / 2.;
}

// The way along the loop its link leaves (`leaves`) or goes to, between arc `centre` there and an end of
// the link: from `centre` to the end (`after`), else from the start to `centre`. Half a link can cover
// more than half of a short loop, where shortest() alone takes the other way round: the stations say
// which way it is.
double half_way(const Ring &ring, const Trace &way, const bool leaves, const double centre, const bool after)
{
    const auto arc = [&way, leaves](const std::size_t i) {
        const Sides at{sides(way, way.stations[i])};
        return leaves ? at.from_arc : at.to_arc;
    };
    const std::size_t first{after ? way.middle : 0};
    const std::size_t last{after ? way.stations.size() - 1 : way.middle};
    double about{after ? ring.shortest(centre, arc(way.middle)) : ring.shortest(arc(way.middle), centre)};
    for (std::size_t i = first; i < last; ++i)
        about += ring.shortest(arc(i), arc(i + 1));
    const double near{after ? ring.shortest(centre, arc(last)) : ring.shortest(arc(first), centre)};
    return near + ring.length() * std::round((about - near) / ring.length());
}

// The link which ends (`ends`) or starts on `external`, one of its two loops, at arc `wanted` of it.
std::optional<Trace> anchored(
    const Ring &walk, const Ring &other, const Ring &external, const double wanted, const double link,
    const bool walks_from, const bool ends, const double link_step
)
{
    const double anchor{&walk == &external ? wanted : walk.nearest(external.point(wanted))};
    // The centre: half a link back from the end, or on from the start.
    const std::optional<std::vector<Station>> half{
        half_link(walk, other, station(walk, other, anchor), link / 2., ends ? -1 : 1, link_step)};
    if (!half)
        return std::nullopt;
    double centre{half->back().walk};
    std::optional<Trace> nearest;
    double nearest_miss{std::numeric_limits<double>::infinity()};
    for (int i = 0; i < 8; ++i) {
        std::optional<Trace> way{trace(walk, other, centre, link, walks_from, link_step)};
        if (!way)
            return std::nullopt;
        const Sides end{sides(*way, ends ? way->stations.back() : way->stations.front())};
        const double missing{external.shortest(ends ? end.to_arc : end.from_arc, wanted)};
        if (std::abs(missing) <= AnchorTolerance)
            return way;
        // Of a link that starts there only a late one: an early one would cut the fade over the ramp short.
        if (std::abs(missing) < nearest_miss && (ends || missing < 0.)) {
            nearest = std::move(way);
            nearest_miss = std::abs(missing);
        }
        centre += missing;
    }
    // Where a link ends is no continuous function of its centre: on the wall of a hole the partner point
    // jumps by spacing x turn when it passes a vertex, and then no centre ends the link at `wanted`. Half of
    // the largest such jump at a vertex that is no corner is taken as there. With a corner of the
    // external along the link nothing is allowed.
    if (nearest) {
        const double spacing{(ends ? nearest->stations.back() : nearest->stations.front()).spacing};
        if (nearest_miss <= spacing * CornerAngle / 2. && !external.has_corner_within(wanted, link + spacing))
            return nearest;
    }
    return std::nullopt;
}

// Smallest radius of curvature of a path which moves sideways beside a loop along the sigmoid of a link,
// as ringlib.tightest_bend of the prototype: the curvature of the loop and that of the move. The path runs
// `walked` mm along the loop from arc `start`. At one of its ends it is on the loop and at the other
// `distance` mm beside it: at the far end if it `grows`. `side` is 1 if that is left of the loop, -1 if
// right. The path is `lag` behind the sigmoid (behind()).
double bend_radius(const Ring &ring, const double start, const double walked, const double distance,
    const double side, const bool grows, const double length, const double steepness, const double lag)
{
    // The sideways move is spread over the link length, which is measured on the middle line. A walked
    // loop that cuts inside a corner is shorter, and would make the bend look tighter than it is.
    const double span{std::max(walked, length)};

    const auto logistic = [steepness](const double u) { return 1. / (1. + std::exp(-steepness * (u - 0.5))); };
    const double range{logistic(1.) - logistic(0.)};
    double highest{0.};
    for (int i = 1; i < BendPoints; ++i) {
        const double u{double(i) / BendPoints};
        // The path is at the sigmoid of w: its derivatives by the chain rule.
        const double w{behind(u, lag)};
        const double rate{1. - 4. * lag * (1. - 2. * u)};
        const double g{logistic(w)};
        const double value{sigmoid(w, steepness)};
        const double by_w{steepness * g * (1. - g) / range};
        const double slope{by_w * rate / span};
        const double bend{(steepness * steepness * g * (1. - g) * (1. - 2. * g) / range * rate * rate +
                              by_w * 8. * lag) /
                          (span * span)};
        // Offset from the loop and its two derivatives along that loop. The curvature of the loop counts
        // towards the side of the offset.
        const double offset{distance * (grows ? value : 1. - value)};
        const double first{(grows ? distance : -distance) * slope};
        const double second{(grows ? distance : -distance) * bend};
        const double base{side * ring.curvature(start + u * walked)};
        const double stretch{1. - base * offset};
        const double curvature{std::abs(stretch * (base * stretch + second) + 2. * base * first * first) /
                               std::pow(stretch * stretch + first * first, 1.5)};
        highest = std::max(highest, curvature);
    }
    return highest > 0. ? 1. / highest : std::numeric_limits<double>::infinity();
}

// Tightest bend of the path of a link: from the walked loop to the other one, or the other way round.
double tightest_bend(const Trace &link, const Ring &walk, const double length, const double steepness,
    const double place_lag)
{
    const double start{link.stations.front().walk};
    double distance{0.}, pitch{0.};
    for (const Station &at : link.stations) {
        distance += (at.point - at.partner_point).norm();
        pitch += at.spacing;
    }
    distance /= double(link.stations.size());
    pitch /= double(link.stations.size());
    // On which side of the walked loop the other one lies.
    const Station &centre{link.stations[link.stations.size() / 2]};
    const double side{cross2(walk.direction(centre.walk), Vec2d{centre.partner_point - centre.point}) >= 0. ? 1. : -1.};
    return bend_radius(walk, start, link.stations.back().walk - start, distance, side, link.walks_from, length,
        steepness, lag_share(place_lag, pitch, length));
}

// The external joint of a route with an overlap: onto the external and off it again one lap and the
// overlap later. Both passes measure their place in mm of that external from the centre of the joint, so
// that each fades where the other one takes over.
struct Joint
{
    const Ring *external;
    double centre;  // arc on the external
    double half;    // of the link
    double shift;   // the overlap
    double between; // wall coordinate half way from one pass to the other
    double steepness;

    // Arcs of the external this close to the centre are faded.
    double reach() const { return shift / 2. + half; }

    // Share of a full bead of a pass at arc s of the external.
    double flow(const double s, const bool early) const
    {
        const auto [first, second]{
            joint_flows(external->shortest(centre, s) + shift / 2., half, shift, steepness)};
        return early ? first : second;
    }
};

// What the merging of short segments needs to know of a sample: whether it belongs to a link, and what
// holds it in its place. A corner is a sharp vertex of the walked loop, or an end of the path.
enum class Keep { No, LinkEnd, Corner };
struct Mark
{
    bool link;
    Keep keep;
    // The places at which a path of the crossing order can be cut (Built), as bits: CutStartEnd and CutEnd. A sample
    // which is merged away hands them on.
    unsigned cuts{0};
};
constexpr unsigned CutStartEnd{1}, CutEnd{2};

// The samples of a path as they are built, each with its mark.
struct Points
{
    std::vector<Sample> samples;
    std::vector<Mark> marks;

    void add(Sample sample, const Mark mark)
    {
        if (!samples.empty()) {
            if ((sample.point - samples.back().point).norm() < ExtrusionOrder::min_gcode_segment_length) {
                marks.back().link = marks.back().link || mark.link;
                marks.back().keep = std::max(marks.back().keep, mark.keep);
                marks.back().cuts |= mark.cuts;
                return;
            }
            sample.t = std::max(sample.t, samples.back().t);
        }
        samples.push_back(sample);
        marks.push_back(mark);
    }
};

using Overhang = std::optional<OverhangAttributes>;

// The one of two overhangs which slows and fans more, for a segment which stands for both.
Overhang most_of(const Overhang &a, const Overhang &b)
{
    if (!a || !b)
        return a ? a : b;
    return OverhangAttributes{
        std::max(a->start_distance_from_prev_layer, b->start_distance_from_prev_layer),
        std::max(a->end_distance_from_prev_layer, b->end_distance_from_prev_layer),
        std::max(a->proximity_to_curled_lines, b->proximity_to_curled_lines)};
}

Overhang overhang_of(const Sample &sample, const std::vector<LoopLine> &loops)
{
    return sample.overhang ? sample.overhang : loops[sample.loop].attributes[sample.segment].overhang_attributes;
}

// What merge_short() collects of a segment. Its bend is that of its longest part: a sliver of a link merged
// into the straight side behind it must not slow that side, and the other way round.
struct Span
{
    double length{0.}, volume{0.};
    double longest{0.}, bend{std::numeric_limits<double>::infinity()};
    Overhang overhang{};
    std::optional<std::pair<std::size_t, std::size_t>> between{};

    void add(const Span &other)
    {
        length += other.length;
        volume += other.volume;
        overhang = most_of(overhang, other.overhang);
        if (other.longest > longest) {
            longest = other.longest;
            bend = other.bend;
            between = other.between;
        }
    }
};

// Merges the segments shorter than MinLinkStep in or next to a link with a neighbour, so that the
// rounding of G-code cannot bend them into a kink. Of the two ends the one held less goes, two corners
// both stay. The last point of an element of one height is held like a corner: a segment never takes the
// height of another element. What is merged keeps its volume and takes the speed and fan of its most
// overhanging piece. Where moves of a link longer than usual are asked for (`link_step`), those inside a link are
// merged further, in the ratio of MinLinkStep to LinkStep: the vertices of a finely faceted wall would else cut a
// link short whatever the value.
// `kept`: set to the mark of each sample which is left.
std::vector<Sample> merge_short(
    const Points &points, const std::vector<LoopLine> &loops, const double link_step, std::vector<Mark> &kept
)
{
    const double in_link{MinLinkStep * std::max(1., link_step / LinkStep)};
    std::vector<Sample> samples{points.samples.front()};
    std::vector<Mark> marks{points.marks.front()};
    std::vector<Span> pieces{{}}; // the segment ending there
    Span span;                    // the segment being made
    for (std::size_t i = 1; i < points.samples.size(); ++i) {
        const Sample &sample{points.samples[i]};
        Mark mark{points.marks[i]};
        if (i + 1 < points.samples.size() && points.samples[i + 1].height != sample.height)
            mark.keep = Keep::Corner;
        const double step{(sample.point - points.samples[i - 1].point).norm()};
        span.add({step, step * sample.section, step, sample.bend, overhang_of(sample, loops), sample.between});
        bool dropped{false};
        const double shortest{sample.between && samples.back().between ? in_link : MinLinkStep};
        while ((marks.back().link || mark.link) && (sample.point - samples.back().point).norm() < shortest) {
            if (mark.keep != Keep::Corner && mark.keep <= marks.back().keep) {
                dropped = true;
                break;
            }
            if (marks.back().keep == Keep::Corner)
                break;
            span.add(pieces.back());
            mark.cuts |= marks.back().cuts;
            samples.pop_back();
            marks.pop_back();
            pieces.pop_back();
        }
        if (dropped) {
            marks.back().cuts |= mark.cuts;
            continue;
        }
        samples.push_back(sample);
        samples.back().section = span.volume / span.length;
        samples.back().bend = span.bend;
        samples.back().overhang = span.overhang;
        samples.back().between = span.between;
        marks.push_back(mark);
        pieces.push_back(span);
        span = {};
    }
    kept = std::move(marks);
    return samples;
}

// A piece of the way along a loop: where it ends and whether the flow changes inside the fade of a joint.
struct Piece
{
    double end;
    bool faded;
};

struct Doubled;
std::vector<Piece> pieces_of(const Doubled &doubled, const double from_x, const double done, const double step);

// A stretch of a loop, from arc `from` on for `length` mm, which is laid with more plastic: `extra` as a share.
struct Stretch
{
    double from, length, extra;
    bool holds(const Ring &ring, const double arc) const { return ring.wrap(arc - from) < length; }
};

// The pieces cut at the two ends of a stretch as well. `from`: the arc at which the follow() starts.
std::vector<Piece> cut_at(
    const std::vector<Piece> &pieces, const Ring &ring, const Stretch &stretch, const double from, const double done
)
{
    std::vector<Piece> result;
    double previous{done};
    for (const Piece &piece : pieces) {
        std::vector<double> cuts{piece.end};
        for (const double edge : {stretch.from, stretch.from + stretch.length}) {
            const double cut{previous + ring.wrap(edge - (from + previous))};
            if (cut > previous + ArcTolerance && cut < piece.end - ArcTolerance)
                cuts.push_back(cut);
        }
        std::sort(cuts.begin(), cuts.end());
        for (const double cut : cuts)
            result.push_back({cut, piece.faded});
        previous = piece.end;
    }
    return result;
}

// The step from `done` to `done + step` of a follow() that starts at arc `from`, cut at the two ends of
// the fade and, inside it, into pieces of at most link_step. A long straight side would else hold one
// flow value over the whole of it.
std::vector<Piece> pieces_of(
    const Ring &ring, const Joint *joint, const double from, const double done, const double step,
    const double link_step
)
{
    if (joint == nullptr)
        return {{done + step, false}};
    std::vector<double> cuts{done + step};
    for (const double edge : {joint->centre - joint->reach(), joint->centre + joint->reach()})
        for (double cut = ring.wrap(edge - from); cut < done + step - ArcTolerance; cut += ring.length())
            if (cut > done + ArcTolerance)
                cuts.push_back(cut);
    std::sort(cuts.begin(), cuts.end());

    std::vector<Piece> pieces;
    double at{done};
    for (const double cut : cuts) {
        const bool faded{std::abs(ring.shortest(joint->centre, from + (at + cut) / 2.)) < joint->reach()};
        const int count{faded ? std::max(1, int(std::ceil((cut - at) / link_step - ArcTolerance))) : 1};
        for (int i = 1; i <= count; ++i)
            pieces.push_back({at + (cut - at) * i / count, faded});
        at = cut;
    }
    return pieces;
}

// STEP-46: a loop of which a stretch is passed twice in one half, between two steps with different slides. A
// place x is mm along the loop from the centre of the step onto it, as far as the path has come.
struct Doubled
{
    double length; // of the loop
    double twice;  // mm passed twice: what the step off it lies behind a lap
    double over;   // mm, the length over which the plastic goes from one pass to the other
    double steepness;
    double thread{MinFlowFraction}, link_step{LinkStep}; // Tuning

    // Where the pass which arrives begins to take over, and the lap later where the one which leaves has done so.
    double from() const { return (twice - over) / 2.; }

    // Share of the half bead at x: the two passes over one place add up to one.
    double share(const double x) const
    {
        const auto taken = [this](const double at) { return sigmoid((at - from()) / over, steepness); };
        return taken(x) - taken(x - length);
    }
};

// The loop from `from` over `distance` mm, with all its vertices. The wall coordinate goes from t0 to t1.
// `joint`: the loop is its external, between its two links. `bead`: that of the level of the path.
// `doubled`: a stretch of the loop is passed twice, and `from` is at `from_x` of it.
void follow(
    Points &points,
    const Ring &ring,
    const std::size_t loop,
    const double from,
    const double distance,
    const double t0,
    const double t1,
    const Joint *joint,
    const Bead bead,
    const double link_step,
    const Doubled *doubled = nullptr,
    const double from_x = 0.,
    const Stretch *more = nullptr
)
{
    const auto add = [&](const double done, const double inside, const bool faded) {
        const std::size_t segment{ring.segment(from + inside)};
        const auto at = [&](const double way) { return distance > 0. ? t0 + (t1 - t0) * way / distance : t1; };
        double share{doubled != nullptr ? std::max(doubled->thread, doubled->share(from_x + inside)) :
            joint == nullptr ? 1. : joint->flow(from + inside, at(inside) < joint->between)};
        if (more != nullptr && more->holds(ring, from + inside))
            share *= 1. + more->extra;
        points.add({ring.point(from + done), at(done), share * bead.height * ring.attributes(from + inside).mm3_per_mm,
                       bead.z, loop, segment, bead.height},
            {faded, ring.at_sharp_vertex(from + done) ? Keep::Corner : Keep::No});
    };
    if (points.samples.empty()) {
        // The first point of the path: no segment ends here, it takes the values of the one that starts.
        add(0., std::min(distance, ring.to_vertex(from, 1)) / 2., false);
    }
    double done{0.};
    while (done < distance - ArcTolerance) {
        const double step{std::min(ring.to_vertex(from + done, 1), distance - done)};
        double previous{done};
        std::vector<Piece> pieces{doubled != nullptr ? pieces_of(*doubled, from_x, done, step) :
                                                       pieces_of(ring, joint, from, done, step, link_step)};
        if (more != nullptr)
            pieces = cut_at(pieces, ring, *more, from, done);
        for (const Piece &piece : pieces) {
            add(piece.end, (previous + piece.end) / 2., piece.faded);
            previous = piece.end;
        }
        done += step;
    }
}

// The step from `done` to `done + step` of a follow() on a doubled loop: where the plastic goes over, pieces of
// at most its link_step, at the same places of the loop on both passes.
std::vector<Piece> pieces_of(const Doubled &doubled, const double from_x, const double done, const double step)
{
    const double begin{from_x + done}, end{from_x + done + step};
    std::vector<double> cuts{end};
    for (const double lap : {0., doubled.length}) {
        const int count{std::max(1, int(std::ceil(doubled.over / doubled.link_step - ArcTolerance)))};
        for (int i = 0; i <= count; ++i) {
            const double cut{lap + doubled.from() + std::min(doubled.over, i * doubled.link_step)};
            if (cut > begin + ArcTolerance && cut < end - ArcTolerance)
                cuts.push_back(cut);
        }
    }
    std::sort(cuts.begin(), cuts.end());

    std::vector<Piece> pieces;
    double at{begin};
    for (const double cut : cuts) {
        const double middle{(at + cut) / 2.};
        const bool faded{std::abs(middle - doubled.twice / 2.) < doubled.over / 2. ||
            std::abs(middle - doubled.length - doubled.twice / 2.) < doubled.over / 2.};
        pieces.push_back({cut - from_x, faded});
        at = cut;
    }
    return pieces;
}

// STEP-06: the first loop around the start of a short path. Places are x mm along the loop from the start. The lower
// half begins there and ends with the link which leaves the loop, up to a lap later. Which places of the loop it lies
// on follows from this way alone: the plan's places are those of the outer line, which on a wall with fins is far
// longer than the inner ones, so the path may end where the lower half lies as well as where it does not.
struct ShortStart
{
    double at;   // arc of the start on the first loop
    double lap;  // the length of that loop
    double link; // over which the flow rises
    double steepness, reserve;
    // The extra of the lower link which leaves the first loop, and of the upper half over it (JointOverStartReserve):
    // where a short start begins that link is what the start bead is elsewhere. 0 unless the link is short or steep.
    double over_link;
    // Way from the start and u (0 to 1 along the link) of the lower link which leaves the first loop. The way goes past
    // a lap where the link leaves over the start.
    std::vector<std::pair<double, double>> leaving{};
    double link_step{LinkStep}; // Tuning
    // The start rises in height too, from the top of the layer below (Request::climb), on the climb's curve. `link` and
    // `reserve` are then the climb's length and its extra plastic.
    std::optional<Climbing> climb{};

    // How far the start has risen x mm from it, 0 to 1.
    double risen(const double x) const
    {
        return climb ? JoinedPath::climb_at(x, link, climb->steepness, 0.).height : sigmoid(x / link, steepness);
    }

    // Of the lower half, as a share of its half bead: rising from the start.
    double rise(const double x) const { return (1. + reserve) * risen(x); }

    bool leaves_at(const double way) const
    {
        return !leaving.empty() && way >= leaving.front().first && way <= leaving.back().first;
    }

    // Of the half bead of the lower half, what it lays on the loop `way` mm from the start, its extra plastic aside.
    double lower(const double way) const
    {
        if (way < link)
            return risen(way);
        if (leaving.empty() || way < leaving.front().first)
            return 1.;
        if (way > leaving.back().first)
            return 0.;
        const auto after{std::lower_bound(leaving.begin(), leaving.end(), way,
            [](const std::pair<double, double> &knot, const double value) { return knot.first < value; })};
        const std::pair<double, double> &b{*after};
        const std::pair<double, double> &a{after == leaving.begin() ? b : *std::prev(after)};
        const double u{b.first > a.first ? a.second + (b.second - a.second) * (way - a.first) / (b.first - a.first) :
                                          b.second};
        return 1. - sigmoid(u, steepness);
    }

    // At x, in half beads: what the lower half has not laid there. Two where nothing lies.
    double left(const double x) const { return 2. - lower(x) - (leaving.empty() ? 0. : lower(x + lap)); }

    // Of the upper half on its last lap, in half beads.
    double rest(const double x) const
    {
        const double extra{x < link ? reserve : leaves_at(x) || leaves_at(x + lap) ? over_link : 0.};
        return (1. + extra) * left(x);
    }
};

// The loop from `from` over `distance` mm, as follow(), where the flow of a short start holds: the rise of the lower
// half, or with `upper` what the last lap of the upper half fills. `x0`: the x of `from`, below a lap. The wall
// coordinate goes from t0 to t1.
void follow_short(
    Points &points,
    const Ring &ring,
    const std::size_t loop,
    const double from,
    const double distance,
    const double t0,
    const double t1,
    const ShortStart &start,
    const bool upper,
    const double x0
)
{
    // Where the flow changes, as ways from `from`: the same places of the loop on both passes. Between two of these
    // one value holds, so that the pieces between close vertices can be merged.
    std::vector<double> cuts{0., distance};
    for (const double lap : {-ring.length(), 0., ring.length(), 2. * ring.length()}) {
        const auto cut = [&](const double x) {
            if (const double at{lap + x - x0}; at > ArcTolerance && at < distance - ArcTolerance)
                cuts.push_back(at);
        };
        const int count{std::max(1, int(std::ceil(start.link / start.link_step - ArcTolerance)))};
        for (int i = 0; i <= count; ++i)
            cut(start.link * i / count);
        if (upper)
            for (const std::pair<double, double> &knot : start.leaving)
                cut(knot.first);
    }
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end(),
                   [](const double a, const double b) { return b - a < ArcTolerance; }),
        cuts.end());

    const double z{bead_of(upper ? Level::Upper : Level::Lower).z};
    const double half{bead_of(upper ? Level::Upper : Level::Lower).height};
    const bool climbing{start.climb && !upper};
    // The sample which ends at way `to`, inside the stretch between the cuts `i` - 1 and `i`. `inside`: a way on the
    // piece which ends there. The flow of the start holds from cut to cut, what the line is does not: that stretch is
    // the whole rest of the lap, along which the width of the line can change.
    const auto add = [&](const double to, const std::size_t i, const bool at_cut, const double inside) {
        const double x{ring.wrap(x0 + (cuts[i - 1] + cuts[i]) / 2.)};
        const double value{upper ? start.rest(x) : start.rise(x)};
        const std::size_t segment{ring.segment(from + inside)};
        const bool changes{value != 1. && value != 2.};
        const double height{upper ? std::min(1., half * value) : half};
        Sample sample{ring.point(from + to), distance > 0. ? t0 + (t1 - t0) * to / distance : t1,
            value * half * ring.attributes(from + inside).mm3_per_mm, z, loop, segment, height};
        // A climb rises as its plastic does; the height at the end of the piece.
        if (climbing) {
            sample.z = z * start.risen(x0 + to);
            sample.climb = true;
        }
        points.add(std::move(sample), {changes, ring.at_sharp_vertex(from + to) || at_cut ? Keep::Corner : Keep::No});
    };
    if (points.samples.empty()) {
        // The first point of the path: no segment ends here, it takes the values of the one that starts.
        add(0., 1, true, std::min(cuts[1], ring.to_vertex(from, 1)) / 2.);
    }
    double done{0.};
    for (std::size_t i = 1; i < cuts.size(); ++i)
        while (done < cuts[i] - ArcTolerance) {
            const double to{std::min(cuts[i], done + ring.to_vertex(from + done, 1))};
            add(to, i, to >= cuts[i] - ArcTolerance, (done + to) / 2.);
            done = to;
        }
}

// Where the points of a ramp or of its fade lie, from its start (vertices() of the prototype): even segments
// of at most ramp_step.
std::vector<double> ramp_cuts(const double length, const double ramp_step)
{
    const int count{std::max(1, int(std::ceil(length / ramp_step - ArcTolerance)))};
    std::vector<double> cuts;
    for (int i = 0; i <= count; ++i)
        cuts.push_back(length * i / count);
    return cuts;
}

// Marks the points between `first` and `last` without which the line would move by RampVertexTolerance or
// more.
void keep_shape(const std::vector<Vec2d> &points, const std::size_t first, const std::size_t last, std::vector<bool> &keep)
{
    const Linef chord{points[first], points[last]};
    double farthest{RampVertexTolerance * RampVertexTolerance};
    std::size_t at{first};
    for (std::size_t i = first + 1; i < last; ++i)
        if (const double distance{line_alg::distance_to_squared(chord, points[i])}; distance >= farthest) {
            farthest = distance;
            at = i;
        }
    if (at == first)
        return;
    keep[at] = true;
    keep_shape(points, first, at, keep);
    keep_shape(points, at, last, keep);
}

// The pass of a Half height route over its external, from the end of the link onto it: the ramp, the lap
// at full height, the second visit to where that link came in, and the fade over the ramp. A place x is mm
// along the external from `from`.
struct Scarf
{
    const Ring *external;
    double from;   // arc on the external: where the link onto it ends and the ramp starts
    double ramp;   // mm
    double length; // of the pass: to where the link off the external starts
    // x and u (0 to 1 along the link) of the link onto the external, a lap after it came in: x goes up to
    // the length of the loop.
    std::vector<std::pair<double, double>> over;
    double steepness;
    bool late{false}; // STEP-46: the pass goes on behind its fade, over the finished external
    // Of the joint flow rule: the mm by which the fade runs late, and the extra plastic on the ramp, on the fade and
    // where the lap passes over the low link.
    double fade_lag{0.}, reserve{0.};
    // And the flat from the ramp to behind_to with this much more.
    double behind_to{0.}, behind{0.};
    // Of the crossing order of a thin wall: the extra plastic from the low link on. Without it that of the ramp.
    std::optional<double> lap_reserve{};
    Tuning tuning{}; // thread flow, piece lengths, the flat behind the ramp

    double z(const double x) const { return std::min(1., 0.5 + 0.5 * x / ramp); }

    // Share of a full bead at x.
    double flow(const double x) const
    {
        const double lap{external->length()};
        const double on_lap{lap_reserve.value_or(reserve)};
        if (x < ramp)
            return (1. + reserve) * (1. + x / ramp) / 2.;
        if (late && x >= lap + ramp)
            return tuning.thread_flow;
        // What the ramp left open, fade_lag mm later than it was left; the two are cut at the same places.
        if (x >= lap)
            return (1. + on_lap) * std::clamp(1. - (x - lap - fade_lag) / ramp, 0., 1.) / 2.;
        if (x <= over.front().first)
            return x < behind_to ? 1. + behind : 1.;
        const auto after{std::lower_bound(over.begin(), over.end(), x,
            [](const std::pair<double, double> &knot, const double value) { return knot.first < value; })};
        const std::pair<double, double> &b{after == over.end() ? over.back() : *after};
        const std::pair<double, double> &a{after == over.begin() ? b : *std::prev(after)};
        const double u{b.first > a.first ? a.second + (b.second - a.second) * (x - a.first) / (b.first - a.first) :
                                          b.second};
        // The link laid this share of the lower half here.
        return (1. + on_lap) * (1. - sigmoid(u, steepness) / 2.);
    }
};

// The vertices of the loop between two places of a scarf. One right beside either of them would take that
// place away, and with it a cut of the ramp or of the fade: only a corner stays there.
std::vector<double> vertices_between(const Scarf &scarf, const double begin, const double end)
{
    const Ring &ring{*scarf.external};
    std::vector<double> between;
    for (double x = begin + ring.to_vertex(scarf.from + begin, 1); x < end - ArcTolerance;
         x += ring.to_vertex(scarf.from + x, 1))
        if (ring.at_sharp_vertex(scarf.from + x) || (x > begin + MinLinkStep && x < end - MinLinkStep))
            between.push_back(x);
    return between;
}

// Those of the vertices between two places of the ramp which its shape needs.
std::vector<double> needed_on_ramp(
    const Scarf &scarf, const double begin, const double end, const std::vector<double> &between
)
{
    const Ring &ring{*scarf.external};
    std::vector<Vec2d> line{ring.point(scarf.from + begin)};
    for (const double x : between)
        line.push_back(ring.point(scarf.from + x));
    line.push_back(ring.point(scarf.from + end));

    std::vector<bool> keep(line.size(), false);
    std::size_t last{0};
    for (std::size_t k = 1; k + 1 < line.size(); ++k)
        if (ring.at_sharp_vertex(scarf.from + between[k - 1])) {
            keep[k] = true;
            keep_shape(line, last, k, keep);
            last = k;
        }
    keep_shape(line, last, line.size() - 1, keep);

    std::vector<double> needed;
    for (std::size_t k = 1; k + 1 < line.size(); ++k)
        if (keep[k])
            needed.push_back(between[k - 1]);
    return needed;
}

// The most the loop hangs over between two places of a scarf, whose vertices may be left out.
Overhang overhang_between(const Scarf &scarf, const double begin, const double end)
{
    const Ring &ring{*scarf.external};
    Overhang most;
    for (double x = begin; x < end - ArcTolerance;) {
        const double next{std::min(end, x + ring.to_vertex(scarf.from + x, 1))};
        most = most_of(most, ring.attributes(scarf.from + (x + next) / 2.).overhang_attributes);
        x = next;
    }
    return most;
}

// The points of a scarf; the one at x = 0 is there already. The wall coordinate goes from t0 to t1.
void follow_scarf(Points &points, const Scarf &scarf, const std::size_t loop, const double t0, const double t1)
{
    const Ring &ring{*scarf.external};
    const double lap{ring.length()};
    const double over_from{scarf.over.front().first};
    // As long as asked, but not past where the path comes round to the link it came in by: a short lap leaves less,
    // and the move takes what there is, at least MinRampBlock as ever.
    const double flat_from{
        scarf.ramp + std::min(scarf.tuning.flat_after_ramp, std::max(MinRampBlock, over_from - scarf.ramp))};

    // The ramp and the first flat segment after it: a vertex of the loop only where the shape needs it.
    std::vector<double> places{ramp_cuts(scarf.ramp, scarf.tuning.ramp_step)};
    places.push_back(flat_from);
    std::vector<double> all{0.};
    for (std::size_t i = 1; i < places.size(); ++i) {
        const std::vector<double> needed{needed_on_ramp(
            scarf, places[i - 1], places[i], vertices_between(scarf, places[i - 1], places[i]))};
        all.insert(all.end(), needed.begin(), needed.end());
        all.push_back(places[i]);
    }
    const std::vector<double> ramp_part{all};

    // The lap, and short steps where the flow changes on the second visit to the link.
    std::vector<double> fixed;
    if (scarf.behind > 0. && scarf.behind_to > flat_from + MinLinkStep && scarf.behind_to < over_from - MinLinkStep)
        fixed.push_back(scarf.behind_to);
    for (double x = over_from; x < lap - MinLinkStep; x += scarf.tuning.link_step)
        fixed.push_back(x);
    fixed.push_back(lap);
    for (const double place : fixed) {
        const std::vector<double> between{vertices_between(scarf, all.back(), place)};
        all.insert(all.end(), between.begin(), between.end());
        all.push_back(place);
    }

    // The fade has the places of the ramp, one lap later: then the two add up to the same everywhere.
    for (const double x : ramp_part)
        if (x > 0. && x <= scarf.ramp + ArcTolerance && lap + x < scarf.length - ArcTolerance)
            all.push_back(lap + x);
    // The pass ends where the link off the external starts, which the near miss of anchored() can put a
    // sliver after the end of the fade. That sliver is left to the link to merge: its E would round to 0.
    if (scarf.late) {
        const std::vector<double> between{vertices_between(scarf, all.back(), scarf.length)};
        all.insert(all.end(), between.begin(), between.end());
    }
    if (all.back() < lap + scarf.ramp - ArcTolerance || scarf.length - all.back() >= MinLinkStep)
        all.push_back(scarf.length);

    for (std::size_t i = 1; i < all.size(); ++i) {
        const double x{all[i]};
        const double middle{(all[i - 1] + x) / 2.};
        // The places of the ramp and of the fade stay: merged away on one of the two, they would no longer
        // add up.
        const bool cut{x <= scarf.ramp + ArcTolerance || x >= lap - ArcTolerance};
        const Keep keep{cut || ring.at_sharp_vertex(scarf.from + x) ? Keep::Corner :
            std::binary_search(fixed.begin(), fixed.end(), x)     ? Keep::LinkEnd :
                                                                    Keep::No};
        points.add({ring.point(scarf.from + x), t0 + (t1 - t0) * x / scarf.length,
                       scarf.flow(middle) * ring.attributes(scarf.from + middle).mm3_per_mm, scarf.z(x), loop,
                       ring.segment(scarf.from + middle), 1., std::numeric_limits<double>::infinity(), {}, false,
                       overhang_between(scarf, all[i - 1], x)},
            {x <= flat_from || x >= over_from, keep});
        // A corner within the shortest segment before this place has taken it, with its height too: the piece
        // behind the ramp would else climb the last micron and be as slow as the ramp.
        points.samples.back().z = scarf.z(x);
    }
}

enum class End { Start, Finish };

// The narrowed bead at an end of a path with end ramps (route C of the prototype). `way` is the trace of
// the plan's link whose place the ramp shares. The start ramp lies on the loop that link leaves, the end
// ramp on the one it goes to. The bead widens from nothing (start) or narrows to nothing (end) along the
// sigmoid of the link, on the side of its loop that faces away from the other one, where the pass of
// the link leaves room for it: half of what is missing to a full bead beside the loop, mitred at the
// corners of the model. `centre` is the wall coordinate of the middle of the ramp, `bead` that of the
// level it is on. The bead curves like a link, half as far to the side: its samples have the tightest bend
// of that curve (STEP-35), which is returned. `off`: of an end bead which lies on a face. It never becomes a thread and
// stays near the middle of its loop, and `off` gets the way from its end onto the other loop (RouteDefaults,
// FaceEndFlow). `under`: of the end of a short path (STEP-06), `bead` being a full one: the end bead has what the lower
// half has not laid at its place.
double ramp(
    Points &points, const Trace &way, const End end, const Ring &ring, const std::size_t loop,
    const Ring &walked, const double centre, const double span, const Shape &shape, const Bead bead,
    const JointRule &rule, std::vector<Vec2d> *off, const ShortStart *under = nullptr
)
{
    const Sides middle{sides(way, way.stations[way.stations.size() / 2])};
    const Vec2d other{end == End::Start ? middle.to - middle.from : middle.from - middle.to};
    // Left of the loop if the other one lies to its right.
    const double away{
        cross2(ring.direction(end == End::Start ? middle.from_arc : middle.to_arc), other) > 0. ? -1. : 1.};

    // The way of the bead along its loop, and how far from the loop its narrow tip lies.
    const auto arc_of = [&way, end](const Station &step) {
        const Sides at{sides(way, step)};
        return end == End::Start ? at.from_arc : at.to_arc;
    };
    const double begin{arc_of(way.stations.front())};
    double run{0.}, distance{0.}, previous{begin}, pitch{0.};
    for (const Station &step : way.stations) {
        const double arc{arc_of(step)};
        run += ring.shortest(previous, arc);
        previous = arc;
        distance += spacing(ring.attributes(arc)) / 2.;
        pitch += step.spacing;
    }
    distance /= double(way.stations.size());
    pitch /= double(way.stations.size());
    // The end bead lies beside a laid one, as its link does, and goes across as late. Beside the start one there is
    // nothing yet.
    const double place_lag{end == End::Finish ? rule.end_lag : 0.};
    const double bend{bend_radius(ring, begin, run, distance, away, end == End::Finish, shape.link, shape.steepness,
        lag_share(place_lag, pitch, shape.link))};

    double u_before{0.}, arc_before{begin};
    bool after_corner{false}; // the last point is the mitre of a corner
    // Of the last point: its place on the loop and how far it is from it.
    double end_arc{0.}, end_aside{0.};
    for (std::size_t i = 0; i < way.stations.size(); ++i) {
        const Station &step{way.stations[i]};
        const double arc{arc_of(step)};
        const double u{step.middle / shape.link};
        const double place{
            sigmoid(behind(u, lag_share(place_lag, step.spacing, shape.link)), shape.steepness)};
        const double across{sigmoid((u_before + u) / 2., shape.steepness)};
        u_before = u;
        const double middle{arc_before + ring.shortest(arc_before, arc) / 2.};
        arc_before = arc;
        if (off != nullptr && 1. - across < shape.tuning.thread_flow)
            break;
        const ExtrusionAttributes &attributes{ring.attributes(arc)};
        const double missing{end == End::Start ? 1. - place : place};
        double aside{missing / 2. * spacing(attributes)};
        if (off != nullptr)
            aside = std::min(aside, shape.tuning.face_end_outside);
        const Ring::Beside beside{ring.beside(arc, away * aside)};
        // Inside a corner the mitre moves back as the distance grows, and the loop stands still while the
        // ramp goes on. So at a corner and next after it, only a point that goes mostly forwards along the
        // loop is taken, and the path does not turn back.
        if ((beside.corner || after_corner) && !points.samples.empty()) {
            const Vec2d direction{ring.direction(arc)};
            const Vec2d way_on{beside.point - points.samples.back().point};
            if (way_on.dot(direction) < CornerForward * std::abs(cross2(direction, way_on)))
                continue;
        }
        after_corner = beside.corner;
        const double profile{end == End::Start ? across : 1. - across};
        const double share{(1. + rule.reserve) * (off != nullptr ? std::max(profile, shape.tuning.face_end_flow) : profile)};
        const Keep keep{walked.at_sharp_vertex(step.walk) ? Keep::Corner :
            i == 0 || i + 1 == way.stations.size() ? Keep::LinkEnd : Keep::No};
        const double height{under == nullptr ? bead.height :
                                              bead.height * under->left(ring.wrap(middle - under->at)) / 2.};
        points.add({beside.point, centre + (u - 0.5) * span, share * height * attributes.mm3_per_mm, bead.z,
            loop, ring.segment(arc), height, bend}, {true, keep});
        end_arc = arc;
        end_aside = aside;
    }
    if (off != nullptr) {
        // The other loop lies the other way, a line spacing from this one. Across begins and ends gently: a turn at once
        // makes the printer brake over the last of the plastic (audit 2026-12-27-051, FINDING-06).
        constexpr int Pieces{10};
        for (int i = 1; i <= Pieces; ++i) {
            const double done{double(i) / Pieces};
            const double across{done * done * (3. - 2. * done)};
            off->push_back(ring.beside(end_arc + done * shape.tuning.face_end_retreat,
                away * (end_aside * (1. - across) - pitch * across)).point);
        }
    }
    return bend;
}

// The link of the plan that an end ramp shares its place with: a link between internals, off the first
// loop at the place of the start, or onto the last loop at the place of the end. In Half height, the link
// onto the external and the one off it.
std::optional<std::size_t> ramp_link(const Plan &plan, const End end, const double length)
{
    const std::size_t loop{
        end == End::Start || plan.links.empty() ? plan.first_loop : plan.links.back().to};
    const double place{end == End::Start ? plan.start : plan.end};
    for (std::size_t i = 0; i < plan.links.size(); ++i) {
        const Link &link{plan.links[i]};
        const bool shares{link.kind == LinkKind::Plain ||
            (link.kind == LinkKind::Joint && plan.first_level != Level::Full)};
        if (shares && (end == End::Start ? link.from : link.to) == loop &&
            std::abs(std::remainder(link.at - place, length)) <= ArcTolerance)
            return i;
    }
    return std::nullopt;
}

bool is_usable(const std::vector<LoopLine> &loops)
{
    return !loops.empty() && std::all_of(loops.begin(), loops.end(), [](const LoopLine &loop) {
        return loop.points.size() >= 4 && loop.attributes.size() + 1 == loop.points.size() &&
            loop.arc.size() == loop.points.size();
    });
}

// A joint of Half height onto or off the hole's external of a thin wall, loop 0; the others are those of
// the reference external.
bool is_hole_joint(const Link &link, const std::size_t loops)
{
    return link.kind == LinkKind::Joint && loops >= 3 && std::max(link.from, link.to) == 1;
}

// STEP-46. The centre of each link of a plan of Half height on its outer loop: that of the external joint is
// where the plan has it, the step off it `slide` mm later; every other one is that of the step beside it nearer
// the external, taken to its own outer loop by the nearest point and moved on by its slide.
std::vector<double> step_centres(const std::vector<Ring> &rings, const Plan &plan, const double reference_t0)
{
    const Ring &external{rings.back()};
    const auto outer = [&plan](const std::size_t i) { return std::max(plan.links[i].from, plan.links[i].to); };
    std::vector<double> centres(plan.links.size(), 0.);
    std::size_t onto{plan.links.size()}, off{plan.links.size()};
    for (std::size_t i = 0; i < plan.links.size(); ++i)
        if (plan.links[i].kind == LinkKind::Joint && !is_hole_joint(plan.links[i], rings.size())) {
            (plan.links[i].level_after == Level::Full ? onto : off) = i;
            centres[i] = external.wrap(reference_t0 + plan.links[i].at + plan.links[i].slide);
        }
    assert(onto < off && off < plan.links.size());
    const auto from_step = [&](const std::size_t i, const std::size_t of) {
        const Ring &ring{rings[outer(i)]};
        return ring.wrap(ring.nearest(rings[outer(of)].point(centres[of])) + plan.links[i].slide);
    };
    for (std::size_t i = onto; i-- > 0;)
        centres[i] = from_step(i, i + 1);
    for (std::size_t i = off + 1; i < plan.links.size(); ++i)
        centres[i] = from_step(i, i - 1);
    return centres;
}

// All at full height, or Half height: links between internals (crossings or parallel ones) on the lower
// level, one joint onto the external, at full height, one off it, links on the upper level, and narrowed
// beads at both ends. In a thin wall the upper level also goes onto the hole's external, at full height,
// and off it again or ends there.
bool is_buildable(const Plan &plan, const std::size_t loops)
{
    // The crossing order of a thin wall (follow_crossing()): its own links, from the internal to the outer line, across
    // to the hole's and back.
    if (plan.crossing)
        return loops == 3 && plan.first_loop == 1 && plan.first_level == Level::Lower && plan.end_ramps && !plan.lands &&
            plan.links.size() == 3 && plan.links[0].from == 1 && plan.links[0].to == 2 && plan.links[1].from == 2 &&
            plan.links[1].to == 0 && plan.links[2].from == 0 && plan.links[2].to == 1;
    const bool halves{plan.first_level != Level::Full};
    if (plan.first_loop >= loops || (halves && (plan.first_level != Level::Lower || !plan.end_ramps)))
        return false;
    // A short start is that of the lower half of the whole innermost loop.
    if (plan.lands && (!halves || plan.links.empty() || plan.links.front().kind != LinkKind::Plain))
        return false;
    std::size_t loop{plan.first_loop};
    double at{plan.start};
    Level level{plan.first_level};
    for (const Link &link : plan.links) {
        if (link.from != loop || link.to >= loops || (link.to != loop + 1 && link.to + 1 != loop) || link.at < at)
            return false;
        if (halves && link.kind == LinkKind::Joint) {
            const bool hole{is_hole_joint(link, loops)};
            const bool onto{level == (hole ? Level::Upper : Level::Lower) && link.level_after == Level::Full &&
                link.to == (hole ? 0 : loops - 1)};
            const bool off{level == Level::Full && link.level_after == Level::Upper &&
                link.from == (hole ? 0 : loops - 1)};
            if (!onto && !off)
                return false;
        } else if (link.level_after != level || (halves && level == Level::Full)) {
            return false;
        }
        loop = link.to;
        at = link.at;
        level = link.level_after;
    }
    const bool on_hole{loops >= 3 && loop == 0 && level == Level::Full};
    return plan.end >= at && (!halves || level == Level::Upper || on_hole);
}

// The lowered moves of the crossing order behind the outer line's ramp keep the clearance to that line, as
// crossing_unfit() checks. The first of them is just that far by design, and the lines of a slice are polylines, which
// may lie nearer than the perimeters do: a move which is short is taken further from the outer line, CrossingNudge at
// the most. Where that does not do, it stays and the check refuses the wall.
void keep_clear(std::vector<Sample> &samples, const Ring &outer, const double flat, const double margin)
{
    // mm: beyond the check's limit, for the rounding.
    constexpr double Beyond{1e-6};
    bool full{false};
    for (Sample &sample : samples) {
        if (sample.z > 1. - ClimbTolerance) {
            full = true;
            continue;
        }
        if (!full)
            continue;
        const Vec2d planned{sample.point};
        // At a corner of the line another of its sides may be the nearest one after a step.
        for (int step = 0; step < 4; ++step) {
            const double arc{outer.nearest(sample.point)};
            const Vec2d away{sample.point - outer.point(arc)};
            const double short_of{
                clearance(flat, outer.attributes(arc).width, margin) - CrossingClearanceTolerance - away.norm()};
            if (short_of <= 0. || !(away.norm() > 0.))
                break;
            sample.point += away.normalized() * (short_of + Beyond);
        }
        if ((sample.point - planned).norm() > CrossingNudge)
            sample.point = planned;
    }
}

// The crossing order of a thin wall (CrossingSpan): the places of its three lines beside each other (DESIGN-04).
// s: mm along the internal from where the outer line's second passage begins. Lines: 0 the hole's, 1 the internal,
// 2 the outer one. Beside stations every LinkStep along the internal are the nearest places of the other two,
// searched forwards only, so that none jumps back.
class Partners
{
public:
    // `outer_arc`: the place of s = 0 on the outer line.
    Partners(const std::vector<Ring> &rings, const double outer_arc) : m_rings{rings}
    {
        m_start[2] = outer_arc;
        m_start[1] = rings[1].nearest(rings[2].point(outer_arc));
        m_start[0] = rings[0].nearest(rings[1].point(m_start[1]));
        const int count{std::max(1, int(std::ceil(this->lap() / LinkStep - ArcTolerance)))};
        m_step = this->lap() / count;
        for (const std::size_t line : {std::size_t{0}, std::size_t{2}}) {
            const Ring &ring{rings[line]};
            std::vector<double> &ways{m_ways[line]};
            ways.assign(count + 1, 0.);
            for (int i = 1; i < count; ++i) {
                const Vec2d station{rings[1].point(m_start[1] + i * m_step)};
                const double on{ring.wrap(ring.nearest(station) - m_start[line] - ways[i - 1])};
                ways[i] = std::min(ring.length(), ways[i - 1] + (on > ring.length() / 2. ? 0. : on));
            }
            ways[count] = ring.length();
        }
    }

    // One lap of the wall, in s.
    double lap() const { return m_rings[1].length(); }

    // mm of line `line` from its place at s = 0 to its place at s.
    double way(const std::size_t line, const double s) const
    {
        if (line == 1)
            return s;
        const std::vector<double> &ways{m_ways[line]};
        const double laps{std::floor(s / this->lap())};
        const double at{(s - laps * this->lap()) / m_step};
        const std::size_t i{std::min(std::size_t(at), ways.size() - 2)};
        return laps * m_rings[line].length() + ways[i] + (at - double(i)) * (ways[i + 1] - ways[i]);
    }

    // The inverse: s at the place `way` mm along line `line` from its place at s = 0.
    double along(const std::size_t line, const double way) const
    {
        if (line == 1)
            return way;
        const std::vector<double> &ways{m_ways[line]};
        const double laps{std::floor(way / m_rings[line].length())};
        const double rest{way - laps * m_rings[line].length()};
        const std::size_t next{std::clamp<std::size_t>(
            std::lower_bound(ways.begin(), ways.end(), rest) - ways.begin(), 1, ways.size() - 1)};
        const double span{ways[next] - ways[next - 1]};
        const double share{span > 0. ? (rest - ways[next - 1]) / span : 0.};
        return laps * this->lap() + (double(next - 1) + share) * m_step;
    }

    double arc_at(const std::size_t line, const double way) const { return m_start[line] + way; }
    double arc(const std::size_t line, const double s) const { return this->arc_at(line, this->way(line, s)); }

private:
    const std::vector<Ring> &m_rings;
    std::array<double, 3> m_start{};
    std::array<std::vector<double>, 3> m_ways; // of the hole's and the outer line, at each station
    double m_step{0.};
};

// The plastic of a piece of a step from s = `begin` to `end`: of each line, what is meant for it per mm, times the mm
// of that line.
template<typename Shares>
double plastic_on_lines(const Partners &partners, const double begin, const double end, const Shares &shares)
{
    // mm: the step of the sum.
    constexpr double Step{0.02};
    const int count{std::max(1, int(std::ceil((end - begin) / Step - ArcTolerance)))};
    const double step{(end - begin) / count};
    double sum{0.};
    for (int i = 0; i < count; ++i) {
        const double from{begin + i * step};
        const std::array<double, 3> meant{shares(from + step / 2.)};
        for (std::size_t line = 0; line < meant.size(); ++line)
            sum += meant[line] * (partners.way(line, from + step) - partners.way(line, from));
    }
    return sum;
}

// The ends of the pieces of a stretch from `begin` to `end`: at those of `first`, at those of `others` which leave
// them MinLinkStep of room, and between two of these in even pieces of at most `step`.
std::vector<double> piece_ends(const double begin, const double end, const std::vector<double> &first,
    const std::vector<double> &others, const double step)
{
    std::vector<double> cuts{begin, end};
    for (const std::vector<double> *wanted : {&first, &others})
        for (const double cut : *wanted)
            if (cut > begin && cut < end &&
                std::all_of(cuts.begin(), cuts.end(), [cut](const double kept) { return std::abs(kept - cut) >= MinLinkStep; }))
                cuts.push_back(cut);
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> ends;
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        const double from{cuts[i - 1]}, to{cuts[i]};
        const int count{std::max(1, int(std::ceil((to - from) / step - ArcTolerance)))};
        for (int k = 1; k < count; ++k)
            ends.push_back(from + (to - from) * k / count);
        ends.push_back(to);
    }
    return ends;
}

// `ends` of pieces with those of `fine`, ascending, in their place: from the first of these to the last they alone,
// however short (piece_ends() keeps MinLinkStep).
std::vector<double> with_fine(std::vector<double> ends, const std::vector<double> &fine)
{
    if (fine.empty())
        return ends;
    constexpr double margin{CrossingFineStep / 2.};
    ends.erase(std::remove_if(ends.begin(), ends.end(), [&fine](const double end) {
        return end > fine.front() - margin && end < fine.back() + margin;
    }), ends.end());
    ends.insert(std::upper_bound(ends.begin(), ends.end(), fine.front()), fine.begin(), fine.end());
    return ends;
}

// The integral of `value` from `begin` to `end`.
template<typename Value> double integral(const double begin, const double end, const Value &value)
{
    // mm: the step of the sum.
    constexpr double Step{0.02};
    const int count{std::max(1, int(std::ceil((end - begin) / Step - ArcTolerance)))};
    const double step{(end - begin) / count};
    double sum{0.};
    for (int i = 0; i < count; ++i)
        sum += value(begin + (i + 0.5) * step) * step;
    return sum;
}

// The crossing order of a thin wall from the end of the link onto the outer line on (DESIGN-01): that line's ramp, lap
// and second passage, the first piece of the internal across to the hole's line, that line's ramp and lap, the step off
// it and the internal's upper half, where the path ends. `from`: arc on the outer line where the link onto it ended, at
// wall coordinate `t`. `over`: as Scarf::over. Returns the tightest bend of its steps.
double follow_crossing(Points &points, const std::vector<Ring> &rings, const Plan &plan, const Shape &shape,
    const JointRule &rule, const std::vector<std::pair<double, double>> &over, const double from, const double t,
    const std::optional<Stretch> &over_start)
{
    const CrossingSpan &span{*plan.crossing};
    const Partners partners{rings, from};
    const double lap{partners.lap()};
    const Ring &hole{rings[0]}, &internal{rings[1]}, &outer{rings[2]};
    const double ramp{shape.ramp}, steepness{shape.steepness};
    const double k1{shape.link + CrossingStepExtra}, k3{span.x1 - span.x0};
    const double e{span.fade_lag};
    const double least{span.thread - CrossingThreadMargin};
    const double reserve{1. + shape.tuning.crossing_extra};
    const auto wall = [&](const double s) {
        return span.place + on_external(s, outer.length(), internal.length(), internal.length());
    };

    // The lines at s: their attributes, plastic and spacing, and the places across the wall, from the internal's middle
    // towards the hole.
    const auto attributes = [&](const std::size_t line, const double s) -> const ExtrusionAttributes & {
        return rings[line].attributes(partners.arc(line, s));
    };
    const auto section = [&](const std::size_t line, const double s) { return attributes(line, s).mm3_per_mm; };
    const auto spacing_at = [&](const std::size_t line, const double s) { return spacing(attributes(line, s)); };
    const auto outer_y = [&](const double s) { return -(spacing_at(2, s) + spacing_at(1, s)) / 2.; };
    const auto hole_y = [&](const double s) { return (spacing_at(1, s) + spacing_at(0, s)) / 2.; };
    // Where the first piece starts down: far enough from the outer line.
    const auto low_y = [&](const double s) {
        const double gap{clearance(span.flat, attributes(2, s).width, span.margin) - spacing_at(2, s) / 2.};
        return std::min(gap - spacing_at(1, s) / 2., hole_y(s));
    };
    const auto across = [&](const double s, const double y) {
        const Vec2d middle{internal.point(partners.arc(1, s))};
        if (y == 0.)
            return middle;
        const std::size_t line{y > 0. ? std::size_t{0} : std::size_t{2}};
        const Vec2d partner{rings[line].point(partners.arc(line, s))};
        return Vec2d{middle + (partner - middle) * (y / (y > 0. ? hole_y(s) : outer_y(s)))};
    };
    // What of the outer line's second passage is left to lay at s, of the hole's fade over its own start, and the
    // thread of the first piece.
    // In mm of the outer line, as the scarf lays its fade.
    const auto outer_fade = [&](const double s) {
        return section(2, s) / 2. * std::clamp(1. - (partners.way(2, s) - e) / ramp, 0., 1.);
    };
    const auto hole_fade = [&](const double s) {
        return section(0, s) / 2. * std::clamp(1. - (s - e - span.d1) / ramp, 0., 1.);
    };
    const auto thread = [&](const double s) {
        return span.thread * section(0, s) * std::clamp((s - span.xs) / CrossingThreadGrow, 0., 1.);
    };
    // The hole's ramp.
    const auto hole_height = [&](const double s) { return 0.5 + 0.5 * std::clamp((s - span.d1) / ramp, 0., 1.); };

    // The first piece of the internal, up to where it is on the hole's line: its place, its plastic per mm of wall and
    // its nozzle.
    struct First
    {
        double y, internal, hole, outer, z;
    };
    const auto first = [&](const double s) {
        if (s <= span.d0) {
            const double y0{outer_y(s)};
            const double y{y0 + (low_y(s) - y0) * sigmoid((s - span.xs) / k1, CrossingStepSteepness)};
            // Never less than the least flow while the nozzle is on the outer line.
            return First{y, thread(s), 0., std::max(outer_fade(s), least * section(0, s) - thread(s)), 1.};
        }
        const double u{std::clamp((s - span.d0) / (span.d1 - span.d0), 0., 1.)};
        const double down{sigmoid(u, CrossingDescentSteepness)};
        const double y0{low_y(s)};
        return First{y0 + (hole_y(s) - y0) * down, thread(s) * (1. - down), section(0, s) / 2. * down, 0., 1. - u / 2.};
    };

    // What the first piece and the hole's ramp lay on the internal's strip and on the hole's (DESIGN-03): a bead spreads
    // evenly to both sides until the room there holds it; on the internal's strip the upper half is free, on the hole's
    // the layer, on the outer line's nothing.
    constexpr double TableStep{0.05};
    const auto spread_at = [&](const double s) {
        if (s >= span.d1)
            return std::pair{0., double(section(0, s)) * hole_height(s)};
        const First at{first(s)};
        const double amount{at.internal + at.hole};
        const double height{attributes(1, s).height};
        const double half{spacing_at(1, s) / 2.};
        const auto on = [&](const double width) {
            return std::pair{
                std::max(0., std::min(at.y + width, half) - std::max(at.y - width, -half)) *
                    std::max(0., at.z - 0.5) * height,
                std::max(0., std::min(at.y + width, half + spacing_at(0, s)) - std::max(at.y - width, half)) * at.z *
                    height};
        };
        double low{0.}, high{1.2};
        for (int i = 0; i < 40; ++i) {
            const double middle{(low + high) / 2.};
            const auto [on_internal, on_hole]{on(middle)};
            (on_internal + on_hole < amount ? low : high) = middle;
        }
        return on(high);
    };
    std::vector<std::pair<double, double>> table; // on the internal and on the hole, from xs on
    for (double s = span.xs; s < span.h1 + TableStep; s += TableStep)
        table.push_back(spread_at(std::min(s, span.h1)));
    const auto spread = [&](const double s) {
        const double place{(s - span.xs) / TableStep};
        if (place <= 0. || s > span.h1)
            return std::pair{0., 0.};
        const std::size_t i{std::min(std::size_t(place), table.size() - 2)};
        const double share{std::min(1., place - double(i))};
        return std::pair{table[i].first + share * (table[i + 1].first - table[i].first),
            table[i].second + share * (table[i + 1].second - table[i].second)};
    };

    // Lays the pieces which end at `ends`, from `begin` on; `state` gives the sample at the end of a piece of the
    // middle `middle`, `plastic` the mm3 of a piece.
    const auto lay = [&](const double begin, const std::vector<double> &ends, const std::vector<double> &corners,
                         const bool link, const auto &state, const auto &plastic) {
        double at{begin};
        for (const double end : ends) {
            Sample sample{state(end, (at + end) / 2.)};
            const double length{(sample.point - points.samples.back().point).norm()};
            if (length > ArcTolerance) {
                sample.section = plastic(at, end) / length;
                const bool corner{std::any_of(corners.begin(), corners.end(),
                    [end](const double cut) { return std::abs(cut - end) < ArcTolerance; })};
                points.add(sample, {link, corner ? Keep::Corner : Keep::No});
                at = end;
            }
        }
    };
    double tightest{std::numeric_limits<double>::infinity()};
    // The bend of a step of `length` mm along `line` from s, `distance` mm beside it, towards `towards`; it `grows` if
    // the path leaves the line.
    const auto bend_of = [&](const std::size_t line, const double s, const double length, const double distance,
                             const Vec2d &towards, const bool grows, const double steep, const double lag) {
        const Ring &ring{rings[line]};
        const double arc{partners.arc(line, s)};
        const double side{cross2(ring.direction(arc), Vec2d{towards - ring.point(arc)}) >= 0. ? 1. : -1.};
        const double bend{bend_radius(ring, arc, length, distance, side, grows, length, steep, lag)};
        tightest = std::min(tightest, bend);
        return bend;
    };
    const auto sample_on = [&](const std::size_t line, const double arc, const Vec2d &point, const double s,
                               const double z, const double height, const double bend,
                               const std::optional<std::pair<std::size_t, std::size_t>> between) {
        return Sample{point, wall(s), 0., z, line, rings[line].segment(arc), height, bend, {}, false, {}, between};
    };

    // The outer line: its ramp, lap and second passage up to where the first piece leaves it.
    const Scarf scarf{&outer, from, ramp, outer.length() + partners.way(2, span.xs), over, steepness, false, e,
        rule.reserve, ramp + rule.behind_length, rule.behind, shape.tuning.crossing_extra, shape.tuning};
    follow_scarf(points, scarf, 2, t, wall(span.xs));

    // Where the bead of the first piece crosses onto the hole's strip, its share there changes within some tenths of
    // a mm. A piece has one flow: a long one lays there the plastic of one place at another, and the later laps over
    // it leave out what is not there.
    std::vector<double> crossing_cuts; // s, ascending; empty: the share changes slowly everywhere
    {
        const auto share = [&table](const std::size_t i) {
            const auto [on_internal, on_hole]{table[i]};
            return on_internal + on_hole > 0. ? on_hole / (on_internal + on_hole) : 0.;
        };
        std::optional<std::pair<double, double>> steep;
        for (std::size_t i = 1; i < table.size() && span.xs + i * TableStep < span.d0; ++i)
            if (std::abs(share(i) - share(i - 1)) > CrossingShareSlope * TableStep) {
                if (!steep)
                    steep = std::pair{span.xs + (i - 1) * TableStep, 0.};
                steep->second = span.xs + i * TableStep;
            }
        if (steep) {
            crossing_cuts = piece_ends(steep->first, steep->second, {}, {}, CrossingFineStep);
            crossing_cuts.insert(crossing_cuts.begin(), steep->first);
        }
    }

    // The places, in s, where the pieces of the first piece and of the hole's ramp end. The later passes over these
    // stretches are cut there too: then what each leaves out of a piece is what was laid there.
    const double on_outer{e + ramp}; // where the outer line's fade is over
    const std::vector<double> first_ends{with_fine(piece_ends(span.xs, span.d1,
        {span.xs + CrossingThreadGrow, on_outer, span.d0}, {}, shape.tuning.link_step), crossing_cuts)};
    const std::vector<double> ramp_ends{piece_ends(span.d1, span.h1, {}, {}, shape.tuning.link_step)};

    // The first piece of the internal.
    const double onto{bend_of(2, span.xs, k1, low_y(span.xs) - outer_y(span.xs), across(span.xs, 0.), true,
        CrossingStepSteepness, 0.)};
    const double down{bend_of(0, span.d0, span.d1 - span.d0, hole_y(span.d0) - low_y(span.d0), across(span.d0, 0.), false,
        CrossingDescentSteepness, 0.)};
    std::vector<double> first_corners{crossing_cuts};
    first_corners.insert(first_corners.end(), {span.d0, span.d1});
    lay(span.xs, first_ends, first_corners, true,
        [&](const double s, const double middle) {
            const std::size_t line{middle < (span.xs + span.d1) / 2. ? std::size_t{2} : std::size_t{0}};
            const First at{first(s)};
            return sample_on(line, partners.arc(line, middle), across(s, at.y), s, at.z, middle < on_outer ? 1. : 0.5,
                middle < span.d0 ? onto : down, std::pair<std::size_t, std::size_t>{2, 0});
        },
        [&](const double a, const double b) {
            return plastic_on_lines(partners, a, b, [&](const double s) {
                const First at{first(s)};
                return std::array<double, 3>{reserve * at.hole, reserve * at.internal, reserve * at.outer};
            });
        });

    // The vertices of a line between two ways along it, as ways; `corners`: those at which it turns.
    const auto vertices = [&](const std::size_t line, const double begin, const double end, std::vector<double> &sharp) {
        const Ring &ring{rings[line]};
        std::vector<double> ways;
        for (double way = begin + ring.to_vertex(partners.arc_at(line, begin), 1); way < end - ArcTolerance;
             way += ring.to_vertex(partners.arc_at(line, way), 1))
            (ring.at_sharp_vertex(partners.arc_at(line, way)) ? sharp : ways).push_back(way);
        return ways;
    };

    // The hole's line: its ramp, and its lap over its own start.
    {
        const double begin{partners.way(0, span.d1)}, end{hole.length() + partners.way(0, span.x0)};
        const auto way_of = [&](const double s) { return partners.way(0, s); };
        const auto again = [&](const double s) { return hole.length() + partners.way(0, s); };
        std::vector<double> first_cuts{way_of(span.h1), again(span.xs), again(span.d1),
            again(std::min(span.x0, span.d1 + e)), again(std::min(span.x0, span.d1 + e + ramp))};
        std::vector<double> corners{first_cuts};
        for (const std::vector<double> *stations : {&first_ends, &ramp_ends})
            for (const double s : *stations)
                first_cuts.push_back(again(s));
        std::vector<double> sharp;
        std::vector<double> others{vertices(0, begin, end, sharp)};
        first_cuts.insert(first_cuts.end(), sharp.begin(), sharp.end());
        corners.insert(corners.end(), sharp.begin(), sharp.end());
        // Short pieces on the ramp, and on to the step off.
        for (const double s : ramp_ends)
            others.push_back(way_of(s));
        for (double way = again(span.h1) + shape.tuning.link_step; way < end; way += shape.tuning.link_step)
            others.push_back(way);
        corners.push_back(end);
        std::vector<double> fine;
        for (const double s : crossing_cuts)
            fine.push_back(again(s));
        lay(begin,
            with_fine(piece_ends(begin, end, first_cuts, others, std::numeric_limits<double>::infinity()), fine),
            corners, false,
            [&](const double way, const double middle) {
                const double s{partners.along(0, way)}, inside{partners.along(0, middle)};
                const double z{hole_height(s)};
                const double arc{partners.arc_at(0, way)};
                return sample_on(0, partners.arc_at(0, middle), hole.point(arc), s, z,
                    inside < span.h1 ? hole_height(inside) : 1., std::numeric_limits<double>::infinity(), {});
            },
            [&](const double a, const double b) {
                return integral(a, b, [&](const double way) {
                    const double s{partners.along(0, way)};
                    const double again_at{s - lap};
                    const double full{section(0, s)};
                    const double amount{again_at > span.d1 ? hole_fade(again_at) :
                        again_at > span.xs              ? full - spread(again_at).second :
                                                           full * hole_height(s)};
                    return amount * (s < span.h1 || again_at > span.xs ? reserve : 1.);
                });
            });
    }

    // The step off the hole's line onto the internal: the hole's fade narrows, the internal's half bead arrives.
    const double back_lag{lag_share(shape.tuning.crossing_back_lag, hole_y(span.x0), k3)};
    const double half{span.x0 + k3 / 2.};
    const std::vector<double> back_ends{piece_ends(span.x0, span.x1, {half}, ramp_ends, shape.tuning.link_step)};
    {
        const double bend{bend_of(0, span.x0, k3, hole_y(span.x0), across(span.x0, 0.), true, steepness, back_lag)};
        lay(span.x0, back_ends, {span.x1}, true,
            [&](const double s, const double middle) {
                const double u{(s - span.x0) / k3};
                const std::size_t line{middle < half ? std::size_t{0} : std::size_t{1}};
                const double y{hole_y(s) * (1. - sigmoid(behind(std::min(1., u), back_lag), steepness))};
                return sample_on(line, partners.arc(line, middle), across(s, y), lap + s, 1., middle < half ? 1. : 0.5,
                    bend, std::pair<std::size_t, std::size_t>{0, 1});
            },
            [&](const double a, const double b) {
                return plastic_on_lines(partners, a, b, [&](const double s) {
                    return std::array<double, 3>{reserve * hole_fade(s),
                        reserve * section(1, s) / 2. * sigmoid((s - span.x0) / k3, steepness), 0.};
                });
            });
    }

    // The internal's upper half: a lap, over the thread.
    {
        const double begin{partners.way(1, span.x1)}, end{internal.length() + partners.way(1, span.x0)};
        const auto again = [&](const double s) { return internal.length() + partners.way(1, s); };
        std::vector<double> first_cuts{again(0.), again(span.xs), again(span.d1)};
        for (const double s : first_ends)
            first_cuts.push_back(again(s));
        std::vector<double> sharp;
        std::vector<double> others{vertices(1, begin, end, sharp)};
        first_cuts.insert(first_cuts.end(), sharp.begin(), sharp.end());
        if (over_start) {
            // Where the lap passes the start bead.
            const double start{internal.shortest(partners.arc(1, 0.), over_start->from)};
            for (const double cut : {again(start), again(start + over_start->length)})
                first_cuts.push_back(cut);
        }
        std::vector<double> corners{sharp};
        corners.push_back(end);
        std::vector<double> fine;
        for (const double s : crossing_cuts)
            fine.push_back(again(s));
        lay(begin,
            with_fine(piece_ends(begin, end, first_cuts, others, std::numeric_limits<double>::infinity()), fine),
            corners, false,
            [&](const double way, const double middle) {
                const double arc{partners.arc_at(1, way)};
                return sample_on(1, partners.arc_at(1, middle), internal.point(arc), lap + partners.along(1, way), 1., 0.5,
                    std::numeric_limits<double>::infinity(), {});
            },
            [&](const double a, const double b) {
                return integral(a, b, [&](const double way) {
                    const double s{partners.along(1, way)};
                    const double again_at{s - lap};
                    double amount{section(1, s) / 2. - spread(again_at).first};
                    if (again_at > 0.)
                        amount *= reserve;
                    if (over_start && over_start->holds(internal, partners.arc_at(1, way)))
                        amount *= 1. + over_start->extra;
                    return amount;
                });
            });
    }

    // Its end narrows to nothing beside its own start, inside the wall. It starts at B, where the path can be cut.
    points.marks.back().cuts |= CutEnd;
    {
        const double bend{bend_of(1, span.x0, k3, spacing_at(1, span.x0) / 2., across(span.x0, outer_y(span.x0)), true,
            steepness, back_lag)};
        lay(span.x0, back_ends, {span.x1}, true,
            [&](const double s, const double middle) {
                const double u{(s - span.x0) / k3};
                const double y{-spacing_at(1, s) / 2. * sigmoid(behind(std::min(1., u), back_lag), steepness)};
                return sample_on(1, partners.arc(1, middle), across(s, y), 2. * lap + s, 1., 0.5, bend, {});
            },
            [&](const double a, const double b) {
                return integral(a, b, [&](const double s) {
                    const double full{section(1, s)};
                    return reserve *
                        std::max(shape.tuning.thread_flow * full, full / 2. * (1. - sigmoid((s - span.x0) / k3, steepness)));
                });
            });
    }
    return tightest;
}

// The places at which a path of the crossing order can be cut (Built), read off its finished samples. `middle`: the
// internal; `onto`: the link onto the outer line, whose middle is that of the start.
void mark_cuts(Built &built, const std::vector<Mark> &marks, const Ring &middle, const Trace &onto,
    const CrossingSpan &span)
{
    for (std::size_t i = 0; i < marks.size(); ++i) {
        if ((marks[i].cuts & CutStartEnd) != 0)
            built.start_to = i;
        if ((marks[i].cuts & CutEnd) != 0)
            built.end_from = i;
    }
    // P': as far behind the middle of the start as the end of a layer below lies, on which it starts.
    const double centre{sides(onto, onto.stations[onto.middle]).from_arc};
    const double behind{(span.x1 - span.x0) / 2. - JoinedPath::Inside::StartPlace};
    double arc{middle.nearest(built.samples.front().point)};
    double way{middle.shortest(centre, arc)};
    for (std::size_t i = 1; i < built.samples.size() && !built.head_to; ++i) {
        const double next{middle.nearest(built.samples[i].point)};
        way += middle.shortest(arc, next);
        arc = next;
        if (way >= behind - ArcTolerance)
            built.head_to = i;
    }
}

// The steepest rises of a path, in layer heights per mm of it.
void measure_rises(Built &built)
{
    built.steepest_rise = built.steepest_climb = 0.;
    for (std::size_t i = 1; i < built.samples.size(); ++i) {
        const double run{(built.samples[i].point - built.samples[i - 1].point).norm()};
        double &steepest{built.samples[i].climb ? built.steepest_climb : built.steepest_rise};
        if (run > 0.)
            steepest = std::max(steepest, (built.samples[i].z - built.samples[i - 1].z) / run);
    }
}

bool is_clockwise(const LoopLine &loop)
{
    double area{0.}; // twice, positive counter-clockwise
    for (std::size_t i = 0; i + 1 < loop.points.size(); ++i)
        area += cross2(loop.points[i], loop.points[i + 1]);
    return area < 0.;
}

// The y at x of the line through `curve`, whose x do not fall; held beyond its ends.
using Curve = std::vector<std::pair<double, double>>;
double at_x(const Curve &curve, const double x)
{
    const auto after{std::upper_bound(curve.begin(), curve.end(), x,
        [](const double value, const std::pair<double, double> &knot) { return value < knot.first; })};
    if (after == curve.begin())
        return curve.front().second;
    if (after == curve.end())
        return curve.back().second;
    const std::pair<double, double> &a{*std::prev(after)}, &b{*after};
    return a.second + (b.second - a.second) * (x - a.first) / (b.first - a.first);
}

// The head of a layer which starts on the end of the one below (join_inside()), and the sample of the layer's path at
// which it ends.
struct Head
{
    std::vector<Sample> samples;
    std::size_t to;
};

std::optional<Head> climbing_head(
    const Built &built, const std::vector<LoopLine> &loops, const Shape &shape, const InsideEnd &below
)
{
    const std::vector<Sample> &today{built.samples};
    // Small loops which the path takes along (RoutePickup) stand behind the three lines of the wall.
    if (!built.start_to || loops.size() < 3 || below.tail.size() < 2 || is_clockwise(loops[1]) != below.clockwise)
        return std::nullopt;
    const Ring hole{loops[0]}, own{loops[1]}, under{below.middle};
    // Places are x mm of this layer's M behind B.
    const double b{own.nearest(below.b)};
    const double p{own.shortest(b, own.nearest(below.p))};

    // Of the path's own head: its plastic and its wall coordinate along x. The plastic is per mm of M: the start bead,
    // which comes in from the side today, lies straight on M here.
    Curve mine, wall;
    double arc{own.nearest(today.front().point)}, x{own.shortest(b, arc)}, volume{0.};
    const double start{x};
    double start_end{x};
    mine.emplace_back(x, volume);
    wall.emplace_back(x, today.front().t);
    std::size_t to{0};
    for (std::size_t i = 1; i < today.size() && to == 0; ++i) {
        const double next{own.nearest(today[i].point)};
        const double on{std::max(0., own.shortest(arc, next))};
        arc = next;
        x += on;
        volume += today[i].section * on;
        mine.emplace_back(x, volume);
        wall.emplace_back(x, today[i].t);
        if (i == *built.start_to)
            start_end = x;
        if (i >= *built.head_to && x >= p - ArcTolerance)
            to = i;
    }
    // The start lies on the end, its middle where RESULTS-01 has it.
    if (to == 0 || !(start > 0. && start_end > start && start_end < p) ||
        std::abs((start + start_end) / 2. - p / 2. - JoinedPath::Inside::StartPlace) > HoldSame)
        return std::nullopt;
    const double end{x};

    // The plastic of the end below, along x of this layer's M.
    Curve tail{{0., 0.}};
    {
        double tail_arc{b}, at{0.}, sum{0.};
        for (std::size_t k = 1; k < below.tail.size(); ++k) {
            const double next{own.nearest(below.tail[k].point)};
            at += std::max(0., own.shortest(tail_arc, next));
            tail_arc = next;
            sum += below.tail[k].section * (below.tail[k].point - below.tail[k - 1].point).norm();
            tail.emplace_back(std::min(at, end), sum);
        }
    }

    // Where the moves end: at the vertices of M and where something changes; behind P, on today's lap, at the vertices.
    std::vector<double> vertices;
    for (double at = own.to_vertex(b, 1); at < end - ArcTolerance; at += own.to_vertex(b + at, 1))
        vertices.push_back(at);
    const double fine{end - p < MinLinkStep ? end : p};
    std::vector<double> first{start, start_end};
    first.insert(first.end(), vertices.begin(), vertices.end());
    const double aside_over{shape.tuning.inside_aside_length};
    std::vector<double> others{aside_over, p - aside_over};
    for (const Curve *curve : {&tail, &mine})
        for (const std::pair<double, double> &knot : *curve)
            others.push_back(knot.first);
    std::vector<double> ends{piece_ends(0., fine, first, others, shape.tuning.link_step)};
    if (fine < end) {
        const std::vector<double> rest{
            piece_ends(fine, end, vertices, {}, std::numeric_limits<double>::infinity())};
        ends.insert(ends.end(), rest.begin(), rest.end());
    }

    const auto shape_at = [&](const double at) {
        return JoinedPath::inside_at(
            at, start, start_end, p, shape.steepness, shape.tuning.inside_aside, aside_over);
    };
    const auto place = [&](const double at) {
        const JoinedPath::InsideAt of{shape_at(at)};
        const Vec2d on{own.point(b + at)};
        const double side{cross2(own.direction(b + at), Vec2d{hole.point(hole.nearest(on)) - on}) >= 0. ? 1. : -1.};
        Vec2d point{own.beside(b + at, side * of.aside).point};
        if (of.own < 1.) // over from the M of the layer below
            point += (under.point(under.nearest(on)) - on) * (1. - of.own);
        return point;
    };
    const auto coordinate = [&](const double at) { // the slicer's wall coordinate
        return std::min(today[to].t, at < start ? today.front().t - (start - at) : at_x(wall, at));
    };
    const Bead bead{bead_of(Level::Lower)};

    Head head{{}, to};
    Vec2d previous{below.b};
    double at{0.};
    for (const double next : ends) {
        const bool last{next >= end - ArcTolerance};
        const Vec2d point{last ? today[to].point : place(next)};
        const double length{(point - previous).norm()};
        if (!last && !(length > ExtrusionOrder::min_gcode_segment_length))
            continue;
        const double plastic{at_x(tail, next) - at_x(tail, at) + at_x(mine, next) - at_x(mine, at)};
        Sample sample{today[to]};
        if (!last) {
            sample = Sample{point, coordinate(next), 0., shape_at(next).rise, 1, own.segment(b + (at + next) / 2.),
                bead.height};
            for (double from = at; from < next - ArcTolerance;) {
                const double step{std::min(next, from + own.to_vertex(b + from, 1))};
                sample.overhang =
                    most_of(sample.overhang, own.attributes(b + (from + step) / 2.).overhang_attributes);
                from = step;
            }
        }
        sample.section = plastic / std::max(length, ExtrusionOrder::min_gcode_segment_length);
        sample.climb = next > start + ArcTolerance && at < start_end - ArcTolerance;
        head.samples.push_back(sample);
        previous = point;
        at = next;
    }
    if (head.samples.empty())
        return std::nullopt;
    // The first point is the last one of the layer below: no segment ends here.
    Sample opening{head.samples.front()};
    opening.point = below.b;
    opening.t = coordinate(0.);
    opening.z = 0.;
    opening.climb = false;
    head.samples.insert(head.samples.begin(), opening);
    return head;
}

// The loops of a wall prepared for the builder, each but the reference external with the corners beside those of it.
std::vector<Ring> rings_of(const std::vector<LoopLine> &loops)
{
    const Ring external{loops.back()};
    std::vector<Ring> rings;
    rings.reserve(loops.size());
    for (std::size_t i = 0; i + 1 < loops.size(); ++i)
        rings.emplace_back(loops[i], &external);
    rings.push_back(external);
    return rings;
}

} // namespace

LoopLine make_loop_line(const std::vector<Vec2d> &points, const std::vector<ExtrusionAttributes> &attributes)
{
    LoopLine line;
    if (points.empty() || attributes.size() + 1 != points.size())
        return line;
    line.points.push_back(points.front());
    line.arc.push_back(0.);
    for (std::size_t i = 1; i < points.size(); ++i) {
        const double length{(points[i] - line.points.back()).norm()};
        if (length <= ArcTolerance)
            continue;
        line.points.push_back(points[i]);
        line.arc.push_back(line.arc.back() + length);
        line.attributes.push_back(attributes[i - 1]);
    }
    return line;
}

double sigmoid(const double u, const double steepness)
{
    const auto logistic = [steepness](const double v) { return 1. / (1. + std::exp(-steepness * (v - 0.5))); };
    const double low{logistic(0.)};
    return (logistic(std::clamp(u, 0., 1.)) - low) / (logistic(1.) - low);
}

std::pair<double, double> joint_flows(const double x, const double half, const double shift, const double steepness)
{
    // Where the two passes are, in loop pitches: 0 = the loop beside the external, 1 = the external.
    const double early_at{sigmoid((x + half) / (2. * half), steepness)};
    const double late_at{1. - sigmoid((x - shift + half) / (2. * half), steepness)};
    // Where the two coincide, the early pass leaves the shared part of the bead to the late one.
    const double shared{std::max(0., 1. - std::abs(early_at - late_at))};
    const double early{1. - shared * (1. - sigmoid(x / shift, steepness))};
    // The late pass, one lap later, fills what the early bead left of its place.
    const double filled{
        std::min(early_at + early / 2., late_at + 0.5) - std::max(early_at - early / 2., late_at - 0.5)};
    return {early, 1. - std::max(0., filled)};
}

double crossing_flow(const double u, const Shape &shape)
{
    const double across{sigmoid(u, shape.steepness)};
    return 1. - shape.taper * (1. - std::abs(2. * across - 1.)) / 2.;
}

// A loop the other way round.
void turn_round(LoopLine &line)
{
    std::reverse(line.points.begin(), line.points.end());
    std::reverse(line.attributes.begin(), line.attributes.end());
    line = make_loop_line(line.points, line.attributes);
}

void run_as_outer(std::vector<LoopLine> &loops, const std::size_t all_round, const double reference_t0)
{
    if (loops.size() <= all_round || !is_usable(loops))
        return;
    // The direction over this far on each side of a place, mm: at a vertex one segment tells little.
    constexpr double Half{0.5};
    const auto way = [](const Ring &ring, const double s) { return Vec2d{ring.point(s + Half) - ring.point(s - Half)}; };
    double s{reference_t0};
    for (std::size_t i = loops.size() - 1; i-- > 0;) {
        const Ring outer{loops[i + 1]};
        const Vec2d place{outer.point(s)};
        const Vec2d direction{way(outer, s)};
        const Ring ring{loops[i]};
        s = ring.nearest(place);
        if (i + all_round < loops.size() && way(ring, s).dot(direction) < 0.) {
            turn_round(loops[i]);
            s = Ring{loops[i]}.nearest(place);
        }
    }
}

LinkLengths link_lengths(
    const std::vector<LoopLine> &loops, const std::size_t all_round, const double reference_t0, const double link,
    const double ramp
)
{
    LinkLengths result{{}, loops.size()};
    for (const LoopLine &loop : loops)
        result.lengths.push_back(loop.arc.back());
    if (loops.size() <= all_round || !is_usable(loops))
        return result;
    const double external{result.lengths.back()};
    double from{reference_t0 - link}, to{reference_t0 + ramp + link};
    for (std::size_t i = loops.size() - 1; i-- > 0;) {
        const Ring outer{loops[i + 1]}, ring{loops[i]};
        from = ring.nearest(outer.point(from));
        to = ring.nearest(outer.point(to));
        if (i + all_round >= loops.size())
            continue;
        const double share{ring.wrap(to - from) / (ramp + 2. * link)};
        result.lengths[i] = share * external;
        if (!(share >= 0.5 && share <= 1.5))
            result.fitting = std::min(result.fitting, loops.size() - 1 - i);
    }
    return result;
}

struct StepFinder::Data
{
    std::vector<LoopLine> lines; // the rings point into them
    std::vector<Ring> rings;
    std::size_t all_round;
    Shape shape;

    bool own_direction(const std::size_t i) const { return i + all_round < lines.size(); }

    // The way on loop i beside the external over [seam - link, seam + ramp + link], over that way.
    double share_at_seam(const double seam) const
    {
        const Ring &external{rings.back()};
        const Ring &beside{rings[rings.size() - 2]};
        const double way{shape.ramp + 2. * shape.link};
        const double from{beside.nearest(external.point(seam - shape.link))};
        const double to{beside.nearest(external.point(seam + shape.ramp + shape.link))};
        return beside.wrap(to - from) / way;
    }
};

StepFinder::StepFinder(std::vector<LoopLine> loops, const std::size_t all_round, const Shape &shape)
    : m_data{new Data{std::move(loops), {}, all_round, shape}}
{
    std::vector<Ring> &rings{m_data->rings};
    const std::vector<LoopLine> &lines{m_data->lines};
    const Ring external{lines.back()};
    rings.reserve(lines.size());
    for (std::size_t i = 0; i + 1 < lines.size(); ++i)
        rings.emplace_back(lines[i], &external);
    rings.push_back(external);
}

StepFinder::~StepFinder() = default;

const std::vector<LoopLine> &StepFinder::loops() const { return m_data->lines; }

double StepFinder::length(const std::size_t loop) const { return m_data->rings[loop].length(); }

double StepFinder::place(const std::size_t to, const std::size_t from, double s) const
{
    for (std::size_t outer = from; outer > to; --outer)
        s = m_data->rings[outer - 1].nearest(m_data->rings[outer].point(s));
    return m_data->rings[to].wrap(s);
}

void StepFinder::turn(const std::size_t i, const double centre)
{
    if (!m_data->own_direction(i))
        return;
    const Ring &outer{m_data->rings[i + 1]};
    Ring &ring{m_data->rings[i]};
    constexpr double Half{0.5}; // as run_as_outer()
    const Vec2d direction{outer.point(centre + Half) - outer.point(centre - Half)};
    const double s{ring.nearest(outer.point(centre))};
    if (Vec2d{ring.point(s + Half) - ring.point(s - Half)}.dot(direction) < 0.) {
        turn_round(m_data->lines[i]);
        const Ring external{m_data->lines.back()};
        ring = Ring{m_data->lines[i], &external};
    }
}

double StepFinder::share(const std::size_t i, const double centre) const
{
    const Ring &outer{m_data->rings[i + 1]};
    const Ring &ring{m_data->rings[i]};
    const double link{m_data->shape.link};
    const double from{ring.nearest(outer.point(centre - link))};
    const double to{ring.nearest(outer.point(centre + link))};
    return ring.wrap(to - from) / (2. * link);
}

bool StepFinder::fits(const std::size_t i, const double centre) const
{
    const Ring &outer{m_data->rings[i + 1]};
    const Ring &ring{m_data->rings[i]};
    const Vec2d point{outer.point(centre)};
    const double inner{ring.nearest(point)};
    // The distance first: it is cheap.
    const double apart{(ring.point(inner) - point).norm()};
    const double wanted{(spacing(outer.attributes(centre)) + spacing(ring.attributes(inner))) / 2.};
    if (apart < MinLinkSpacing * wanted || apart > MaxLinkSpacing * wanted)
        return false;
    if (m_data->own_direction(i)) {
        const double share{this->share(i, centre)};
        if (!(share >= 0.5 && share <= 1.5))
            return false;
    }
    if (trace(outer, ring, centre, m_data->shape.link, true, m_data->shape.tuning.link_step))
        return true;
    const std::optional<Trace> way{
        trace(ring, outer, inner, m_data->shape.link, false, m_data->shape.tuning.link_step)};
    return way && meets_plan(*way, outer, centre, m_data->shape.link);
}

double StepFinder::external_span(const double seam) const
{
    const std::size_t beside{m_data->rings.size() - 2};
    const double external{m_data->rings.back().length()};
    const double length{m_data->own_direction(beside) ? m_data->share_at_seam(seam) * external :
                                                        m_data->rings[beside].length()};
    return on_external(m_data->shape.link, external, length, external);
}

StepFinder::External StepFinder::external_fits(const double seam, const double late) const
{
    const std::size_t top{m_data->rings.size() - 1}, beside{top - 1};
    const Ring &external{m_data->rings[top]};
    const double link{m_data->shape.link}, ramp{m_data->shape.ramp}, link_step{m_data->shape.tuning.link_step};
    if (m_data->own_direction(beside)) {
        const double share{m_data->share_at_seam(seam)};
        if (!(share >= 0.5 && share <= 1.5))
            return {false, false};
    }
    const double onto{this->external_span(seam)};
    // Both links of the joint follow the same loop, the external first.
    std::optional<std::size_t> walked, onto_only;
    for (const std::size_t walk : {top, beside}) {
        const std::size_t other{walk == top ? beside : top};
        const auto fits_at = [&](const double t, const bool walks_from) {
            const std::optional<Trace> way{
                trace(m_data->rings[walk], m_data->rings[other], this->place(walk, t), link, walks_from, link_step)};
            return way && meets_plan(*way, m_data->rings[other], this->place(other, t), link);
        };
        if (!fits_at(seam - onto / 2., walk == beside))
            continue;
        if (!onto_only)
            onto_only = walk;
        if (fits_at(seam + ramp + onto / 2. + late, walk == top)) {
            walked = walk;
            break;
        }
    }
    if (!walked && !onto_only)
        return {false, false};
    const std::size_t walk{walked ? *walked : *onto_only};
    const Ring &partner{m_data->rings[walk == top ? beside : top]};
    const std::optional<Trace> on{
        anchored(m_data->rings[walk], partner, external, external.wrap(seam), link, walk == beside, true, link_step)};
    if (!on)
        return {false, false};
    if (!walked)
        return {true, false};
    const double from{sides(*on, on->stations.back()).to_arc};
    return {true, anchored(m_data->rings[walk], partner, external, external.wrap(from + ramp + late), link,
                      walk == top, false, link_step)
                      .has_value()};
}

std::optional<CrossingUnfit> crossing_unfit(const std::vector<LoopLine> &loops, const CrossingSpan &span,
    const Shape &shape, const double reference_t0, const bool hangs, const Built *built)
{
    if (!is_usable(loops) || loops.size() != 3)
        return CrossingUnfit::NotOneInternal;
    const std::vector<Ring> rings{rings_of(loops)};
    const Partners partners{rings, rings[2].wrap(reference_t0)};
    const auto attributes = [&](const std::size_t line, const double s) -> const ExtrusionAttributes & {
        return rings[line].attributes(partners.arc(line, s));
    };
    const double from{-shape.link}, to{span.x1 + 1.};

    // The nozzle goes down only far enough from the outer line (lines of varying width).
    for (double s = span.xs; s < span.d0; s += LinkStep) {
        const double internal{spacing(attributes(1, s))};
        const double gap{clearance(span.flat, attributes(2, s).width, span.margin) - spacing(attributes(2, s)) / 2.};
        if (gap - internal / 2. > (internal + spacing(attributes(0, s))) / 2.)
            return CrossingUnfit::NoPlace;
    }
    // The lines lie beside each other all over the joint.
    for (double s = from; s < to; s += LinkStep)
        for (const std::size_t line : {std::size_t{0}, std::size_t{2}}) {
            const double apart{(rings[line].point(partners.arc(line, s)) - rings[1].point(partners.arc(1, s))).norm()};
            const double wanted{(spacing(attributes(line, s)) + spacing(attributes(1, s))) / 2.};
            if (apart < MinLinkSpacing * wanted || apart > MaxLinkSpacing * wanted)
                return CrossingUnfit::NoPath;
        }
    // No corner of the model on them; one at the seam itself the order with the hole last has to take too.
    for (const auto &[begin, end] : {std::pair{from, -CornerReach}, std::pair{CornerReach, to}})
        for (std::size_t line = 0; line < rings.size(); ++line) {
            const double way{partners.way(line, end) - partners.way(line, begin)};
            if (rings[line].has_corner_within(partners.arc(line, begin) + way / 2., way / 2.))
                return CrossingUnfit::Corner;
        }
    if (hangs)
        return CrossingUnfit::HangsOut;

    // Behind the outer line's ramp every lowered move keeps the clearance to that line.
    if (built != nullptr) {
        const Ring &outer{rings[2]};
        bool full{false};
        for (const Sample &sample : built->samples) {
            if (sample.z > 1. - ClimbTolerance) {
                full = true;
            } else if (full) {
                const double arc{outer.nearest(sample.point)};
                if ((outer.point(arc) - sample.point).norm() <
                    clearance(span.flat, outer.attributes(arc).width, span.margin) - CrossingClearanceTolerance)
                    return CrossingUnfit::TooLow;
            }
        }
    }
    return std::nullopt;
}

std::optional<Built> build(
    const std::vector<LoopLine> &loops, const Plan &plan, const Shape &shape, const double reference_t0,
    Refusal *refusal, const std::vector<double> &lengths, std::size_t *failed_link
)
{
    if (!is_usable(loops) || !is_buildable(plan, loops.size()) || !(shape.link > 0.))
        return std::nullopt;
    std::vector<Ring> rings{rings_of(loops)};
    const double length{rings.back().length()};
    const bool halves{plan.first_level != Level::Full};
    // Whether the path ends on the line onto which it steps off the external.
    const auto step_off{std::find_if(plan.links.begin(), plan.links.end(), [&loops](const Link &link) {
        return link.kind == LinkKind::Joint && !is_hole_joint(link, loops.size()) && link.level_after == Level::Upper;
    })};
    const bool last_step{halves && step_off != plan.links.end() && plan.links.back().to == step_off->to};
    const JointRule rule{shape.joint_flow ? joint_rule(shape, last_step, loops.size()) : JointRule{}};
    // Half height, of the fade over the ramp: the mm it runs late, and how far it has come where the path leaves
    // the external.
    double fade_lag{0.};
    // The length of a link of this distance, in the wall coordinate.
    const auto span_between = [&](const double distance, const Link &link) {
        const auto of_loop = [&](const std::size_t loop) {
            return lengths.empty() ? rings[loop].length() : lengths[loop];
        };
        return on_external(distance, length, of_loop(link.from), of_loop(link.to));
    };

    // The place on a loop of a wall coordinate: from the reference external inwards, loop by loop.
    const auto place = [&rings, reference_t0](const std::size_t loop, const double t) {
        double s{rings.back().wrap(reference_t0 + t)};
        for (std::size_t outer = rings.size() - 1; outer > loop; --outer)
            s = rings[outer - 1].nearest(rings[outer].point(s));
        return s;
    };

    // STEP-46: where a step has slid, its centre follows from that of the step beside it nearer the external.
    const bool slid{std::any_of(plan.links.begin(), plan.links.end(),
        [](const Link &link) { return link.slide != 0.; })};
    const std::vector<double> centres{slid ? step_centres(rings, plan, reference_t0) : std::vector<double>{}};
    // The centre of link `index` on one of its loops, or the place of `at` where nothing has slid.
    const auto centre_of = [&](const std::size_t loop, const std::size_t index, const double at) {
        if (!slid)
            return place(loop, at);
        const std::size_t outer{std::max(plan.links[index].from, plan.links[index].to)};
        return loop == outer ? centres[index] : rings[loop].nearest(rings[outer].point(centres[index]));
    };
    // [half][loop]: what is passed twice on it, and the centre of the step onto it there.
    std::array<std::vector<std::optional<Doubled>>, 2> doubled;
    std::array<std::vector<double>, 2> onto_at;
    for (std::size_t half = 0; half < 2; ++half) {
        doubled[half].resize(rings.size());
        onto_at[half].resize(rings.size(), 0.);
    }
    if (slid)
        for (std::size_t i = 0; i < plan.links.size(); ++i) {
            const Link &link{plan.links[i]};
            const bool plain{link.kind == LinkKind::Plain};
            if (plain || (link.kind == LinkKind::Joint && !is_hole_joint(link, loops.size()) &&
                             link.level_after == Level::Upper)) {
                const std::size_t half{link.level_after == Level::Upper ? 1u : 0u};
                onto_at[half][link.to] = centre_of(link.to, i, link.at);
            }
            if (link.slide == 0. || !(plain || is_hole_joint(link, loops.size())))
                continue;
            // A lower half passes twice the loop its step leads onto, an upper one the loop it leaves.
            const bool lower{link.level_after == Level::Lower};
            const std::size_t loop{lower ? link.to : link.from};
            const double twice{std::abs(link.slide)};
            doubled[lower ? 0 : 1][loop] = Doubled{
                rings[loop].length(), twice, std::max(shape.link, twice - shape.link), shape.steepness,
                shape.tuning.thread_flow, shape.tuning.link_step};
        }
    const auto half_of = [](const Level level) { return level == Level::Upper ? std::size_t{1} : std::size_t{0}; };

    // Each link followed along one of its two loops, the outer one first. The two links of a joint follow
    // the same one: only then do they have the same shape and complete each other.
    const auto along = [&](const std::size_t index, const std::size_t walked) {
        const Link &link{plan.links[index]};
        const std::size_t other{walked == link.from ? link.to : link.from};
        std::optional<Trace> way{trace(rings[walked], rings[other], centre_of(walked, index, link.at), shape.link,
            walked == link.from, shape.tuning.link_step)};
        if (way && !meets_plan(*way, rings[other], centre_of(other, index, link.at), shape.link))
            way.reset();
        return way;
    };
    std::vector<Trace> ways;
    std::vector<std::size_t> walks;
    // Half height: where on the reference external the link onto it did end, which is where the ramp starts.
    std::optional<double> ramp_from;
    for (const Link &link : plan.links) {
        // The crossing order: only the link onto the outer line, the rest is follow_crossing()'s.
        if (plan.crossing && !ways.empty())
            break;
        const auto same_joint = [&link](const Link &other) {
            return link.kind == LinkKind::Joint && other.kind == LinkKind::Joint &&
                std::minmax(link.from, link.to) == std::minmax(other.from, other.to);
        };
        const std::size_t before{ways.size()};
        const std::size_t index{std::size_t(&link - plan.links.data())};
        const auto failed = [failed_link, index]() {
            if (failed_link != nullptr)
                *failed_link = index;
            return std::nullopt;
        };
        for (const std::size_t walked : {std::max(link.from, link.to), std::min(link.from, link.to)}) {
            std::optional<Trace> way{along(index, walked)};
            if (way && std::all_of(plan.links.begin(), plan.links.end(), [&](const Link &other) {
                    return !same_joint(other) || along(std::size_t(&other - plan.links.data()), walked).has_value();
                })) {
                ways.push_back(std::move(*way));
                walks.push_back(walked);
                break;
            }
        }
        if (ways.size() == before)
            return failed();
        // Half height: the link onto the external ends at its place in the plan, which is the seam, and
        // the link off it starts a lap and the ramp later. The ramp, its fade and the end ramps of the
        // path only complete each other if they do; if that cannot be, the wall is not routed.
        if (halves && link.kind == LinkKind::Joint && !is_hole_joint(link, loops.size())) {
            const bool onto{link.level_after == Level::Full};
            const double half{span_between(shape.link, link) / 2.};
            // The link off it starts a lap and the ramp after the one onto it did end.
            const double wanted{rings.back().wrap(!onto && ramp_from ? *ramp_from + shape.ramp + link.slide :
                                                                       reference_t0 + link.at + (onto ? half : -half))};
            const std::size_t walked{walks.back()};
            std::optional<Trace> way{anchored(rings[walked], rings[walked == link.from ? link.to : link.from],
                rings.back(), wanted, shape.link, walked == link.from, onto,
                shape.tuning.link_step)};
            if (!way)
                return failed();
            ways.back() = std::move(*way);
            if (onto)
                ramp_from = sides(ways.back(), ways.back().stations.back()).to_arc;
        }
    }

    // [i]: the joint onto loop i and off it, if it has an overlap to fade. Half height has none: on the
    // reference external the ramp takes the place of the overlap, and the hole's external has one link or
    // two which cross.
    std::vector<std::optional<Joint>> joints(rings.size());
    for (auto entry{plan.links.begin()}; !halves && shape.overlap > 0. && entry != plan.links.end(); ++entry) {
        // The first link of a joint leads onto the external.
        if (entry->kind != LinkKind::Joint || joints[entry->to] || joints[entry->from])
            continue;
        const auto exit{std::find_if(std::next(entry), plan.links.end(), [&entry](const Link &link) {
            return link.kind == LinkKind::Joint && link.from == entry->to && link.to == entry->from;
        })};
        if (exit == plan.links.end())
            return std::nullopt;
        const Ring &joined{rings[entry->to]};
        const double beside{rings[entry->from].length()};
        joints[entry->to] = Joint{&joined, place(entry->to, entry->at + (exit->at - entry->at - length) / 2.),
            on_external(shape.link, joined.length(), beside, joined.length()) / 2.,
            on_external(shape.overlap, joined.length(), beside, joined.length()), (entry->at + exit->at) / 2.,
            shape.steepness};
    }

    // The links beside which the two end ramps lie.
    std::optional<std::size_t> starts_beside, ends_beside;
    if (plan.end_ramps) {
        // STEP-06: a short start has no narrowed bead.
        if (!plan.lands) {
            starts_beside = ramp_link(plan, End::Start, length);
            if (!starts_beside)
                return std::nullopt;
        }
        if (!plan.crossing) {
            ends_beside = ramp_link(plan, End::Finish, length);
            if (!ends_beside)
                return std::nullopt;
        }
    }

    Built built{{}, std::numeric_limits<double>::infinity()};
    Points points;

    // Where the path is: on `loop` at arc `from`, which belongs to the event at wall coordinate `at`
    // whose place on the loop is `centre`. `t` is the wall coordinate at `from`.
    std::size_t loop{plan.first_loop};
    double at{plan.start};
    double centre{plan.links.empty() ? place(loop, at) : centre_of(loop, 0, at)};
    double from{centre};
    double ahead{0.}; // the way on the loop from `centre` to `from`
    double t{plan.start};
    Level level{plan.first_level};
    // STEP-06.
    std::optional<ShortStart> short_start;
    if (plan.lands)
        from = centre = place(loop, at);
    // Half height: where the link onto the external came in, as Scarf::over.
    std::vector<std::pair<double, double>> over;

    // What the upper half passes over the start bead: it has more plastic (RouteDefaults).
    std::optional<Stretch> over_start;
    if (halves && rule.over_start > 0. && starts_beside) {
        const double half{span_between(shape.link, plan.links[*starts_beside]) / 2.};
        const Ring &ring{rings[plan.first_loop]};
        const double begin{place(plan.first_loop, plan.start - half)};
        over_start = Stretch{begin, ring.wrap(place(plan.first_loop, plan.start + half) - begin), rule.over_start};
    }

    // Follow the loop up to arc `to`, `behind` mm before the centre `next_centre` of the event at `next_at`.
    const auto follow_to = [&](const double next_at, const double next_centre, const double to, const double behind,
                               const double next_t, const bool fills = false) {
        const Ring &ring{rings[loop]};
        // STEP-46: what this half passes twice of the loop.
        const std::optional<Doubled> &twice{doubled[half_of(level)][loop]};
        // Between the two centres lies the way round the loop that is closest to the share of the lap the
        // plan asks for, and what the step off it has slid from the one onto it.
        const double way{ring.wrap(next_centre - centre)};
        // STEP-06: a short start lies less than a lap before its first link.
        const double laps{plan.lands && at == plan.start ? 0. :
            std::round(((next_at - at) * ring.length() / length + (twice ? twice->twice : 0.) - way) / ring.length())};
        const double between{way + laps * ring.length()};
        const double distance{between - ahead - behind};
        // What the events at both ends take of the loop lies over each other: the loop is too short.
        if (distance < -ArcTolerance) {
            if (refusal != nullptr)
                *refusal = Refusal::NoRoom;
            return false;
        }
        if (fills) {
            follow_short(points, ring, loop, from, std::max(0., distance), t, next_t, *short_start, true,
                ring.wrap(from - short_start->at));
            return true;
        }
        // The path is on an external only between the two links of its joint.
        follow(points, ring, loop, from, std::max(0., distance), t, next_t, joints[loop] ? &*joints[loop] : nullptr,
            bead_of(level), shape.tuning.link_step, twice ? &*twice : nullptr,
            twice ? ring.shortest(onto_at[half_of(level)][loop], from) : 0.,
            over_start && level == Level::Upper && loop == plan.first_loop ? &*over_start : nullptr);
        return true;
    };

    // The ramp at one end, beside the link `index`; returns its length in the wall coordinate.
    const auto add_ramp = [&](const std::size_t index, const End end) {
        const Link &link{plan.links[index]};
        const std::size_t on{end == End::Start ? link.from : link.to};
        // The end of the path lies on a face where its loop is an outer perimeter, or the hole of a thin wall, also
        // one which hangs over all round and is written as an overhang: today Half height's last line in a thin wall.
        const bool face{end == End::Finish &&
            ((halves && on == 0 && is_hole_joint(link, loops.size())) ||
                std::any_of(loops[on].attributes.begin(), loops[on].attributes.end(),
                    [](const ExtrusionAttributes &attributes) { return attributes.role.is_external(); }))};
        const double span{span_between(shape.link, link)};
        // Half height ends on the upper level, or on a thin wall's hole at full height (half_height()).
        // STEP-06: the last tip of a short path has the full height where nothing lies under it (ramp()).
        const Bead bead{bead_of(!halves || (plan.lands && end == End::Finish) ? Level::Full :
            end == End::Start ? Level::Lower : plan.links.back().level_after)};
        const double bend{ramp(points, ways[index], end, rings[on], on, rings[walks[index]],
            end == End::Start ? plan.start : plan.end, span, shape, bead, rule, face ? &built.retreat : nullptr,
            plan.lands && end == End::Finish ? &*short_start : nullptr)};
        built.tightest_bend = std::min(built.tightest_bend, bend);
        return span;
    };

    if (plan.lands) {
        // STEP-06: along the first loop from the start, the flow rising over one link length, or over the climb
        // (Request::climb), which has its own extra plastic.
        const std::optional<Climbing> &climb{plan.climb};
        const double over{climb ? climb->length : shape.link};
        const double rise{on_external(over, length, lengths.empty() ? rings[loop].length() : lengths[loop],
            lengths.empty() ? rings[loop].length() : lengths[loop])};
        short_start = ShortStart{from, rings[loop].length(), over, shape.steepness,
            climb ? climb->extra : rule.reserve, rule.over_start, {}, shape.tuning.link_step, climb};
        follow_short(points, rings[loop], loop, from, over, t, t + rise, *short_start, false, 0.);
        from = rings[loop].wrap(from + over);
        ahead = over;
        t += rise;
    }

    if (starts_beside) {
        const double span{add_ramp(*starts_beside, End::Start)};
        points.marks.back().cuts |= CutStartEnd;
        const Trace &way{ways[*starts_beside]};
        from = rings[loop].wrap(sides(way, way.stations.back()).from_arc);
        ahead = half_way(rings[loop], way, true, centre, true);
        t = plan.start + span / 2.;
    }

    for (std::size_t index = 0; index < plan.links.size(); ++index) {
        if (plan.crossing && index > 0) {
            if (over.empty())
                return std::nullopt;
            built.tightest_bend = std::min(built.tightest_bend,
                follow_crossing(points, rings, plan, shape, rule, over, from, t, over_start));
            break;
        }
        const Link &link{plan.links[index]};
        const Trace &way{ways[index]};
        const std::size_t walked{walks[index]};

        const Ring &source{rings[link.from]};
        const Ring &target{rings[link.to]};
        const auto on_source = [&way](const Station &at) { return sides(way, at).from_arc; };
        const auto on_target = [&way](const Station &at) { return sides(way, at).to_arc; };

        // Length of the link in the wall coordinate.
        const double span{span_between(shape.link, link)};
        const double exit{source.wrap(on_source(way.stations.front()))};
        if (halves && level == Level::Full && loop + 1 == loops.size()) {
            // The external of Half height: one lap and the ramp from where the link onto it ended.
            fade_lag = rule.fade_lag * spacing(source.attributes(from));
            const Scarf scarf{&source, from, shape.ramp, length + source.shortest(from, exit), over, shape.steepness,
                link.slide > 0., fade_lag, rule.reserve, shape.ramp + rule.behind_length, rule.behind, {}, shape.tuning};
            if (over.empty() || scarf.length < length)
                return std::nullopt;
            follow_scarf(points, scarf, loop, t, link.at - span / 2.);
        } else {
            const double next{centre_of(link.from, index, link.at)};
            if (!follow_to(link.at, next, exit, half_way(source, way, true, next, false), link.at - span / 2.))
                return std::nullopt;
        }
        // The level of the link itself: that of the internal it leaves or goes to.
        const Level on{link.level_after == Level::Full ? level : link.level_after};
        // Half height, onto or off the hole's external: the link is at the height of the layer all along, and
        // its bead is as high as that of the wall it is on: half a bead on the internal, a full one on the
        // external. half_height_half_loops() has two such links, which cross; half_height() has one, onto the
        // external, where the path ends.
        const bool hole{halves && is_hole_joint(link, loops.size())};
        const bool hole_crossed{hole && plan.links.back().level_after == Level::Upper};
        const Bead bead{bead_of(hole ? Level::Full : on)};
        const bool leaves_external{
            halves && link.kind == LinkKind::Joint && !hole && on == Level::Upper};

        // A link of a joint with an overlap, and its pass. Any other joint or crossing dips by the taper.
        const Joint *joint{nullptr};
        bool early{false};
        if (link.kind == LinkKind::Joint) {
            early = joints[link.to].has_value();
            const std::optional<Joint> &joined{joints[early ? link.to : link.from]};
            joint = joined ? &*joined : nullptr;
        }
        const bool crosses{link.kind == LinkKind::Crossing ||
            (link.kind == LinkKind::Joint && !halves && !(shape.overlap > 0.))};
        const bool walks_external{walked == (early ? link.to : link.from)};
        // The joint flow rule acts on a link beside a laid bead, not where two links cross.
        const bool beside_bead{link.kind == LinkKind::Plain ||
            (halves && link.kind == LinkKind::Joint && !hole_crossed)};
        // STEP-06: the lower link which leaves a short start, and the upper one onto the loop under which that start
        // has left a stretch empty.
        const bool lone{plan.lands && index == 0};
        const bool fills{plan.lands && link.kind == LinkKind::Plain && link.level_after == Level::Upper &&
            link.to == plan.first_loop};
        const double place_lag{!beside_bead ? 0. :
            leaves_external              ? rule.step_lag :
            link.kind == LinkKind::Plain ? rule.parallel_lag * (lone ? LoneLinkLag : 1.) :
            hole                         ? rule.hole_lag :
                                           rule.place_lag};
        const double bend{tightest_bend(way, rings[walked], shape.link, shape.steepness, place_lag)};

        // STEP-46: where the link leaves a loop, or comes onto one, of which its half passes a stretch twice.
        const std::optional<Doubled> &leaves{doubled[half_of(on)][link.from]};
        const std::optional<Doubled> &arrives{doubled[half_of(on)][link.to]};
        const double off_centre{leaves ? centre_of(link.from, index, link.at) : 0.};
        const double on_centre{arrives ? onto_at[half_of(on)][link.to] : 0.};
        const auto x_left = [&](const Station &of) {
            return leaves->length + leaves->twice + source.shortest(off_centre, on_source(of));
        };
        const auto x_reached = [&](const Station &of) { return target.shortest(on_centre, on_target(of)); };

        double u_before{0.};
        for (std::size_t i = 0; i < way.stations.size(); ++i) {
            const Station &step{way.stations[i]};
            const Station &previous{way.stations[i == 0 ? 0 : i - 1]};
            const double u{step.middle / shape.link};
            const double weight{
                sigmoid(behind(u, lag_share(place_lag, step.spacing, shape.link)), shape.steepness)};
            const auto [start, end, from_arc, to_arc]{sides(way, step)};
            // The full flow goes from the bead of one loop to that of the other.
            const double middle{(u_before + u) / 2.};
            const double share{sigmoid(middle, shape.steepness)};
            const bool left{middle >= 0.5};
            // What the pass lays of the bead of the loop it leaves, and of that of the loop it goes to.
            const double of_source{leaves ? leaves->share((x_left(previous) + x_left(step)) / 2.) : 1. - share};
            const double of_target{arrives ? arrives->share((x_reached(previous) + x_reached(step)) / 2.) : share};
            double section{
                of_source * source.attributes(on_source(step)).mm3_per_mm +
                of_target * target.attributes(on_target(step)).mm3_per_mm};
            double height{bead.height};
            std::optional<double> across;
            if (hole) {
                height = bead_of((left ? link.to : link.from) == 0 ? Level::Full : Level::Upper).height;
                if (hole_crossed)
                    // No mixing and no thinning: the two links cross, and what one of them lacks on a wall
                    // the other has.
                    section = left ? target.attributes(on_target(step)).mm3_per_mm :
                                     source.attributes(on_source(step)).mm3_per_mm;
                else {
                    // The plastic goes from the half bead of the internal to the full one of the hole as on
                    // the other links, whatever the height of the element (STEP-37), and the written width
                    // from that of the one to that of the other (STEP-38).
                    const ExtrusionAttributes &from_wall{source.attributes(on_source(step))};
                    const ExtrusionAttributes &to_wall{target.attributes(on_target(step))};
                    const double half{bead_of(Level::Upper).height};
                    section = (of_source * half * from_wall.mm3_per_mm + of_target * to_wall.mm3_per_mm) / height;
                    across = (1. - share) * width_of_bead(half * from_wall.mm3_per_mm, half * from_wall.height) +
                        share * width_of_bead(to_wall.mm3_per_mm, to_wall.height);
                }
            } else if (joint != nullptr) {
                const auto beside = [walks_external](const Station &at) { return walks_external ? at.walk : at.partner; };
                const double before{beside(way.stations[i == 0 ? 0 : i - 1])};
                section *= joint->flow(before + joint->external->shortest(before, beside(step)) / 2., early);
            } else if (crosses) {
                section *= crossing_flow(middle, shape);
            } else if (leaves_external) {
                // The external is printed in full where the link leaves it: the bead grows on its way in.
                section = of_target * target.attributes(on_target(step)).mm3_per_mm;
                // What the late fade over the ramp has still to lay. Behind a step off which has slid the path
                // goes on over the finished external, and it is left out.
                // This step off starts where the ramp ends: x is mm of the external from the start of the ramp.
                if (fade_lag > 0. && !(link.slide > 0.)) {
                    const double way_on{source.shortest(on_source(previous), on_source(step))};
                    const double x{shape.ramp + std::abs(source.shortest(exit, on_source(previous) + way_on / 2.))};
                    section += std::clamp(1. - (x - fade_lag) / shape.ramp, 0., 1.) / 2. *
                        source.attributes(on_source(step)).mm3_per_mm / height;
                }
            }
            if (leaves || arrives)
                section = std::max(section, shape.tuning.thread_flow * target.attributes(on_target(step)).mm3_per_mm);
            if (fills) {
                // STEP-06: onto the loop of the short start this link lays what the lower half has not: a full bead
                // where nothing lies under its end, its plastic, height and width going over from the half bead as on
                // the link onto a hole's line. `height` is set from the written width.
                const ExtrusionAttributes &from_wall{source.attributes(on_source(step))};
                const ExtrusionAttributes &to_wall{target.attributes(on_target(step))};
                const double half{bead.height};
                const double before{on_target(previous)};
                const double x{target.wrap(before + target.shortest(before, on_target(step)) / 2. - short_start->at)};
                const double there{short_start->left(x) * half};
                section = of_source * half * from_wall.mm3_per_mm + of_target * there * to_wall.mm3_per_mm;
                height = 1.;
                across = (1. - share) * width_of_bead(half * from_wall.mm3_per_mm, half * from_wall.height) +
                    share * width_of_bead(there * to_wall.mm3_per_mm, there * to_wall.height);
            }
            if (lone) {
                std::vector<std::pair<double, double>> &leaving{short_start->leaving};
                const double way{leaving.empty() ?
                        source.wrap(on_source(step) - short_start->at) :
                        leaving.back().first + source.shortest(short_start->at + leaving.back().first, on_source(step))};
                leaving.emplace_back(way, u);
            }
            if (beside_bead) {
                const double extra{leaves_external ? rule.step_reserve :
                                                     rule.reserve + (lone ? short_start->over_link : 0.)};
                // Where the height follows from the section and the written width (STEP-38), the extra plastic
                // goes into the width: the bead gets wider, not higher.
                if (across) {
                    const double laid{section * height};
                    *across += extra * laid / height_of_bead(laid, *across);
                }
                section *= 1. + extra;
            }
            const Keep keep{rings[walked].at_sharp_vertex(step.walk) ? Keep::Corner :
                i == 0 || i + 1 == way.stations.size() ? Keep::LinkEnd : Keep::No};
            points.add({start + (end - start) * weight, link.at + (u - 0.5) * span, section * height, bead.z,
                left ? link.to : link.from, left ? target.segment(on_target(step)) : source.segment(on_source(step)),
                height, bend, across, false, {}, std::pair{link.from, link.to}}, {true, keep});
            u_before = u;
        }
        built.tightest_bend = std::min(built.tightest_bend, bend);

        loop = link.to;
        at = link.at;
        centre = centre_of(loop, index, at);
        from = target.wrap(on_target(way.stations.back()));
        ahead = half_way(target, way, false, centre, true);
        t = link.at + span / 2.;
        level = link.level_after;

        if (halves && link.kind == LinkKind::Joint && !hole && level == Level::Full) {
            over.clear();
            double x{0.};
            for (const Station &step : way.stations) {
                x = std::max(x, length + target.shortest(from, on_target(step)));
                over.emplace_back(x, step.middle / shape.link);
            }
        }
    }

    // The crossing order has its end with it.
    if (!plan.crossing) {
        const double last{plan.links.empty() ? place(loop, plan.end) :
                                               centre_of(loop, plan.links.size() - 1, plan.end)};
        // The path ends on the loop at the place of the end, or where its end ramp starts there.
        double to{last}, behind{0.}, to_t{plan.end};
        if (ends_beside) {
            const Link &link{plan.links[*ends_beside]};
            const Trace &way{ways[*ends_beside]};
            to = rings[loop].wrap(sides(way, way.stations.front()).to_arc);
            behind = half_way(rings[loop], way, false, last, false);
            to_t -= span_between(shape.link, link) / 2.;
        }
        if (!follow_to(plan.end, last, to, behind, to_t, plan.lands))
            return std::nullopt;
        if (ends_beside)
            add_ramp(*ends_beside, End::Finish);
    }
    if (points.samples.size() < 2)
        return std::nullopt;
    points.marks.front().keep = points.marks.back().keep = Keep::Corner;
    std::vector<Mark> marks;
    built.samples = merge_short(points, loops, shape.tuning.link_step, marks);
    if (plan.crossing)
        keep_clear(built.samples, rings.back(), plan.crossing->flat, plan.crossing->margin);
    // After the merging, which gives a segment the mean section of its pieces.
    for (Sample &sample : built.samples)
        if (sample.across)
            sample.height = height_of_bead(sample.section, *sample.across) /
                loops[sample.loop].attributes[sample.segment].height;
    measure_rises(built);
    if (plan.crossing)
        mark_cuts(built, marks, rings[1], ways.front(), *plan.crossing);
    return built;
}

SmoothPath to_smooth_path(
    const std::vector<Sample> &samples, const std::vector<LoopLine> &loops, const double layer_height,
    std::vector<Limit> *limits, const double thread_flow
)
{
    SmoothPath path;
    if (limits != nullptr)
        limits->clear();
    std::size_t loop{0};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &sample{samples[i]};
        ExtrusionAttributes attributes{loops[sample.loop].attributes[sample.segment]};
        // A half bead of Half height.
        attributes.height *= float(sample.height);
        attributes.mm3_per_mm *= sample.height;
        attributes.overhang_attributes = overhang_of(sample, loops);
        // The nozzle is at (height_fraction - 1) * element height from the top of the layer.
        const auto height_fraction = [&](const double z) {
            return float(1. - (1. - z) * layer_height / attributes.height);
        };
        const Sample &previous{samples[i - 1]};
        const Limit limit{sample.bend, sample.z > previous.z + ClimbTolerance, sample.pickup, sample.loop,
            sample.between, sample.climb};
        if (path.empty() || sample.loop != loop || attributes.width != path.back().path_attributes.width ||
            attributes.height != path.back().path_attributes.height ||
            !(attributes.overhang_attributes == path.back().path_attributes.overhang_attributes) ||
            (limits != nullptr && !(limit == limits->back()))) {
            path.push_back({attributes, {}});
            if (limits != nullptr)
                limits->push_back(limit);
            path.back().path.push_back({Point{scaled<coord_t>(previous.point)}, 0.f,
                Geometry::ArcWelder::Orientation::CCW, height_fraction(previous.z), 1.f});
            loop = sample.loop;
        }
        const double flow{std::max(sample.section / path.back().path_attributes.mm3_per_mm, thread_flow)};
        path.back().path.push_back({Point{scaled<coord_t>(sample.point)}, 0.f, Geometry::ArcWelder::Orientation::CCW,
            height_fraction(sample.z), float(flow)});
    }
    return path;
}

std::optional<InsideEnd> inside_end(const Built &built, const std::vector<LoopLine> &loops, const double layer_height)
{
    if (!built.end_from || *built.end_from + 1 >= built.samples.size() || loops.size() < 3)
        return std::nullopt;
    const Ring middle{loops[1]};
    const Vec2d b{built.samples[*built.end_from].point}, p{built.samples.back().point};
    return InsideEnd{b, p, middle.nearest(b), middle.nearest(p),
        {built.samples.begin() + *built.end_from, built.samples.end()}, loops[1], layer_height, is_clockwise(loops[1])};
}

std::optional<Vec2d> inside_seam(const InsideEnd &below, const std::vector<LoopLine> &loops, const Shape &shape)
{
    const Ring under{below.middle}, middle{loops[1]}, outer{loops[2]};
    // The middle of the start on the M below, and beside it on M and on E above.
    const double length{under.wrap(below.p_arc - below.b_arc)};
    const Vec2d start{under.point(below.b_arc + length / 2. + JoinedPath::Inside::StartPlace)};
    const double centre{outer.nearest(middle.point(middle.nearest(start)))};
    // The link onto E ends half of it on, measured on the line between the two, as build() anchors it. on_external()
    // has the ratio of the whole loops, which along the side of a square is 0.4 % off.
    const std::optional<std::vector<Station>> half{
        half_link(outer, middle, station(outer, middle, centre), shape.link / 2., 1, shape.tuning.link_step)};
    if (!half)
        return std::nullopt;
    return outer.point(half->back().walk);
}

std::optional<Built> join_inside(const Built &built, const std::vector<LoopLine> &loops, const Shape &shape,
    const InsideEnd *below, const bool cut)
{
    const std::vector<Sample> &today{built.samples};
    if (!built.head_to || !built.end_from || *built.end_from < *built.head_to || *built.end_from >= today.size() ||
        (cut && *built.end_from + 1 == today.size()))
        return std::nullopt;
    std::size_t head_to{*built.head_to}; // of today's samples
    Built result{built};
    if (below != nullptr) {
        std::optional<Head> head{climbing_head(built, loops, shape, *below)};
        if (!head || head->to > *built.end_from)
            return std::nullopt;
        head_to = head->to;
        result.samples = std::move(head->samples);
        result.start_to.reset(); // the start bead is in the one bead: no second climbing head
    } else {
        result.samples.assign(today.begin(), today.begin() + head_to + 1);
    }
    result.head_to = result.samples.size() - 1;
    result.end_from = *result.head_to + (*built.end_from - head_to);
    const std::size_t last{cut ? *built.end_from : today.size() - 1};
    result.samples.insert(result.samples.end(), today.begin() + head_to + 1, today.begin() + last + 1);
    if (cut)
        result.retreat.clear();
    measure_rises(result);
    return result;
}

} // namespace Slic3r::GCode::Routes

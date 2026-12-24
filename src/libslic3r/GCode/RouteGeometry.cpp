#include "RouteGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

// mm: step of the points in links and joints.
constexpr double LinkStep{0.2};
// D18, times the mean spacing: the two loops of a link stay this far apart.
constexpr double MinLinkSpacing{0.5};
constexpr double MaxLinkSpacing{1.5};
// D18, "the partner point moves continuously": between two points of a link it advances along its loop by
// at most this many times the step, plus this many spacings, and goes back by no more than the latter.
constexpr double MaxPartnerRate{1.5};
constexpr double MaxPartnerJump{0.25};
// Radians: a turn above this at one vertex is a corner of the model and is no bend of the route (the
// angle RouteWalls uses).
constexpr double CornerAngle{PI / 6.};
// mm: the curvature of a loop is its turn over this distance on each side.
constexpr double CurvatureWindow{0.5};
// Points per link at which the curvature of the path is taken.
constexpr int BendPoints{200};
// mm: two places on a loop closer than this are the same.
constexpr double ArcTolerance{1e-6};

// A loop prepared for the builder. Places on it are arc lengths in mm, taken modulo its length.
class Ring
{
public:
    explicit Ring(const LoopLine &line) : m_line{&line}
    {
        Linesf lines;
        for (std::size_t i = 0; i + 1 < line.points.size(); ++i)
            lines.emplace_back(line.points[i], line.points[i + 1]);
        m_lines = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
        this->measure_heading();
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

    // Signed curvature of the model here, positive where the loop turns left. Corners are not counted.
    double curvature(const double s) const
    {
        return (this->heading(s + CurvatureWindow) - this->heading(s - CurvatureWindow)) / (2. * CurvatureWindow);
    }

private:
    // The heading of the loop without its corners, as knots of a piecewise linear function of the arc:
    // constant along a segment, turning within CurvatureWindow of its ends.
    void measure_heading()
    {
        const std::vector<Vec2d> &points{m_line->points};
        const std::size_t count{m_line->attributes.size()};
        double heading{0.};
        for (std::size_t i = 0; i < count; ++i) {
            const Vec2d direction{points[i + 1] - points[i]};
            const Vec2d incoming{points[i == 0 ? count : i] - points[i == 0 ? count - 1 : i - 1]};
            const double turn{std::atan2(cross2(incoming, direction), incoming.dot(direction))};
            const double smooth{std::abs(turn) > CornerAngle ? 0. : turn};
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
    std::vector<std::pair<double, double>> m_knots; // arc, heading
    double m_turn{0.};                              // of a whole lap, without corners
};

double spacing(const ExtrusionAttributes &attributes)
{
    return Flow::rounded_rectangle_extrusion_spacing(attributes.width, attributes.height);
}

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
    const Ring &walk, const Ring &other, const Station &centre, const double half, const int direction
)
{
    std::vector<Station> stations;
    Station previous{centre};
    double covered{0.};
    while (true) {
        const double step{std::min(LinkStep, walk.to_vertex(previous.walk, direction))};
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
};

std::optional<Trace> trace(
    const Ring &walk, const Ring &other, const double centre, const double link, const bool walks_from
)
{
    Station middle{station(walk, other, centre)};
    middle.middle = link / 2.;
    std::optional<std::vector<Station>> before{half_link(walk, other, middle, link / 2., -1)};
    const std::optional<std::vector<Station>> after{half_link(walk, other, middle, link / 2., 1)};
    if (!before || !after)
        return std::nullopt;

    Trace result{std::move(*before), walks_from};
    std::reverse(result.stations.begin(), result.stations.end());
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

// Smallest radius of curvature of the path of a link, as ringlib.tightest_bend of the prototype: the
// curvature of the walked loop, and the sideways sigmoid from it to the other one.
double tightest_bend(const Trace &link, const Ring &walk, const double steepness)
{
    const double start{link.stations.front().walk};
    const double span{link.stations.back().walk - start};
    double distance{0.};
    for (const Station &at : link.stations)
        distance += (at.point - at.partner_point).norm();
    distance /= double(link.stations.size());

    // On which side of the walked loop the other one lies: the curvature counts towards it.
    const Station &centre{link.stations[link.stations.size() / 2]};
    const double side{cross2(walk.direction(centre.walk), Vec2d{centre.partner_point - centre.point}) >= 0. ? 1. : -1.};

    const auto logistic = [steepness](const double u) { return 1. / (1. + std::exp(-steepness * (u - 0.5))); };
    const double range{logistic(1.) - logistic(0.)};
    double highest{0.};
    for (int i = 1; i < BendPoints; ++i) {
        const double u{double(i) / BendPoints};
        const double g{logistic(u)};
        const double value{sigmoid(u, steepness)};
        const double slope{steepness * g * (1. - g) / range / span};
        const double bend{steepness * steepness * g * (1. - g) * (1. - 2. * g) / range / (span * span)};
        // Offset from the walked loop and its two derivatives along that loop.
        const double offset{distance * (link.walks_from ? value : 1. - value)};
        const double first{(link.walks_from ? distance : -distance) * slope};
        const double second{(link.walks_from ? distance : -distance) * bend};
        const double base{side * walk.curvature(start + u * span)};
        const double stretch{1. - base * offset};
        const double curvature{std::abs(stretch * (base * stretch + second) + 2. * base * first * first) /
                               std::pow(stretch * stretch + first * first, 1.5)};
        highest = std::max(highest, curvature);
    }
    return highest > 0. ? 1. / highest : std::numeric_limits<double>::infinity();
}

// Largest change of the mean section between two adjacent windows of FlowChangeWindow, per mm, as
// route_profile.py of the tools measures it.
double steepest_section(const std::vector<Sample> &samples)
{
    std::vector<double> arc{0.};
    std::vector<double> volume{0.};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const double length{(samples[i].point - samples[i - 1].point).norm()};
        arc.push_back(arc.back() + length);
        volume.push_back(volume.back() + length * samples[i].section);
    }
    const auto volume_at = [&arc, &volume](const double s) {
        const std::size_t after(std::upper_bound(arc.begin(), arc.end(), s) - arc.begin());
        const std::size_t i{std::clamp<std::size_t>(after, 1, arc.size() - 1)};
        return volume[i - 1] + (volume[i] - volume[i - 1]) * (s - arc[i - 1]) / (arc[i] - arc[i - 1]);
    };
    const double window{FlowChangeWindow};
    double highest{0.};
    for (const double corner : arc) // the second difference is linear between these places
        for (const double s : {corner - window, corner, corner + window})
            if (s >= window && s <= arc.back() - window) {
                const double second{volume_at(s + window) - 2. * volume_at(s) + volume_at(s - window)};
                highest = std::max(highest, std::abs(second) / (window * window));
            }
    return highest;
}

void add_sample(std::vector<Sample> &samples, Sample sample)
{
    if (!samples.empty()) {
        if ((sample.point - samples.back().point).norm() < ExtrusionOrder::min_gcode_segment_length)
            return;
        sample.t = std::max(sample.t, samples.back().t);
    }
    samples.push_back(sample);
}

// The loop from `from` over `distance` mm, with all its vertices. The wall coordinate goes from t0 to t1.
void follow(
    std::vector<Sample> &samples,
    const Ring &ring,
    const std::size_t loop,
    const double from,
    const double distance,
    const double t0,
    const double t1
)
{
    const auto add = [&](const double done, const double inside) {
        const std::size_t segment{ring.segment(from + inside)};
        const double t{distance > 0. ? t0 + (t1 - t0) * done / distance : t1};
        add_sample(samples, {ring.point(from + done), t, ring.attributes(from + inside).mm3_per_mm, 1., loop, segment});
    };
    if (samples.empty()) {
        // The first point of the path: no segment ends here, it takes the values of the one that starts.
        add(0., std::min(distance, ring.to_vertex(from, 1)) / 2.);
    }
    double done{0.};
    while (done < distance - ArcTolerance) {
        const double step{std::min(ring.to_vertex(from + done, 1), distance - done)};
        add(done + step, done + step / 2.);
        done += step;
    }
}

bool is_usable(const std::vector<LoopLine> &loops)
{
    return !loops.empty() && std::all_of(loops.begin(), loops.end(), [](const LoopLine &loop) {
        return loop.points.size() >= 4 && loop.attributes.size() + 1 == loop.points.size() &&
            loop.arc.size() == loop.points.size();
    });
}

bool is_buildable(const Plan &plan, const std::size_t loops)
{
    if (plan.end_ramps || plan.first_level != Level::Full || plan.first_loop >= loops)
        return false;
    std::size_t loop{plan.first_loop};
    double at{plan.start};
    for (const Link &link : plan.links) {
        if (link.level_after != Level::Full || link.from != loop || link.to >= loops ||
            (link.to != loop + 1 && link.to + 1 != loop) || link.at < at)
            return false;
        loop = link.to;
        at = link.at;
    }
    return plan.end >= at;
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

std::optional<Built> build(
    const std::vector<LoopLine> &loops, const Plan &plan, const Shape &shape, const double reference_t0
)
{
    if (!is_usable(loops) || !is_buildable(plan, loops.size()) || !(shape.link > 0.))
        return std::nullopt;
    const std::vector<Ring> rings(loops.begin(), loops.end());
    const double length{rings.back().length()};

    // The place on a loop of a wall coordinate: from the reference external inwards, loop by loop.
    const auto place = [&rings, reference_t0](const std::size_t loop, const double t) {
        double s{rings.back().wrap(reference_t0 + t)};
        for (std::size_t outer = rings.size() - 1; outer > loop; --outer)
            s = rings[outer - 1].nearest(rings[outer].point(s));
        return s;
    };

    Built built{{}, std::numeric_limits<double>::infinity(), 0.};

    // Where the path is: on `loop` at arc `from`, which belongs to the event at wall coordinate `at`
    // whose place on the loop is `centre`. `t` is the wall coordinate at `from`.
    std::size_t loop{plan.first_loop};
    double at{plan.start};
    double centre{place(loop, at)};
    double from{centre};
    double t{plan.start};

    // Follow the loop up to arc `to`, next to the event at `next_at` placed at `next_centre`.
    const auto follow_to = [&](const double next_at, const double next_centre, const double to, const double next_t) {
        const Ring &ring{rings[loop]};
        // Between the two centres lies the way round the loop that is closest to the share of the lap the
        // plan asks for.
        const double way{ring.wrap(next_centre - centre)};
        const double laps{std::round(((next_at - at) * ring.length() / length - way) / ring.length())};
        const double between{way + laps * ring.length()};
        const double distance{between - ring.shortest(centre, from) - ring.shortest(to, next_centre)};
        if (distance < -ArcTolerance)
            return false;
        follow(built.samples, ring, loop, from, std::max(0., distance), t, next_t);
        return true;
    };

    for (const Link &link : plan.links) {
        // The outer loop is walked first, the inner one if that fails.
        const std::size_t outer{std::max(link.from, link.to)};
        const std::size_t inner{std::min(link.from, link.to)};
        std::size_t walked{outer};
        std::optional<Trace> way{
            trace(rings[outer], rings[inner], place(outer, link.at), shape.link, outer == link.from)};
        if (!way) {
            walked = inner;
            way = trace(rings[inner], rings[outer], place(inner, link.at), shape.link, inner == link.from);
        }
        if (!way)
            return std::nullopt;

        const Ring &source{rings[link.from]};
        const Ring &target{rings[link.to]};
        const auto on_source = [&way](const Station &at) { return way->walks_from ? at.walk : at.partner; };
        const auto on_target = [&way](const Station &at) { return way->walks_from ? at.partner : at.walk; };

        // Length of the link in the wall coordinate.
        const double span{shape.link * length / ((source.length() + target.length()) / 2.)};
        const double exit{source.wrap(on_source(way->stations.front()))};
        if (!follow_to(link.at, place(link.from, link.at), exit, link.at - span / 2.))
            return std::nullopt;

        double u_before{0.};
        for (const Station &step : way->stations) {
            const double u{step.middle / shape.link};
            const double weight{sigmoid(u, shape.steepness)};
            const Vec2d start{way->walks_from ? step.point : step.partner_point};
            const Vec2d end{way->walks_from ? step.partner_point : step.point};
            // Plain link: full flow, going from the bead of one loop to that of the other.
            const double middle{(u_before + u) / 2.};
            const double share{sigmoid(middle, shape.steepness)};
            const double section{(1. - share) * source.attributes(on_source(step)).mm3_per_mm +
                                 share * target.attributes(on_target(step)).mm3_per_mm};
            const bool left{middle >= 0.5};
            add_sample(built.samples, {start + (end - start) * weight, link.at + (u - 0.5) * span, section, 1.,
                left ? link.to : link.from, left ? target.segment(on_target(step)) : source.segment(on_source(step))});
            u_before = u;
        }
        built.tightest_bend = std::min(built.tightest_bend, tightest_bend(*way, rings[walked], shape.steepness));

        loop = link.to;
        at = link.at;
        centre = place(loop, at);
        from = target.wrap(on_target(way->stations.back()));
        t = link.at + span / 2.;
    }

    const double last{place(loop, plan.end)};
    if (!follow_to(plan.end, last, last, plan.end) || built.samples.size() < 2)
        return std::nullopt;
    built.steepest_section = steepest_section(built.samples);
    return built;
}

SmoothPath to_smooth_path(
    const std::vector<Sample> &samples, const std::vector<LoopLine> &loops, const double layer_height
)
{
    SmoothPath path;
    std::size_t loop{0};
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &sample{samples[i]};
        ExtrusionAttributes attributes{loops[sample.loop].attributes[sample.segment]};
        // The nozzle is at (height_fraction - 1) * element height from the top of the layer.
        const auto height_fraction = [&](const double z) {
            return float(1. - (1. - z) * layer_height / attributes.height);
        };
        if (path.empty() || sample.loop != loop || attributes.width != path.back().path_attributes.width ||
            attributes.height != path.back().path_attributes.height) {
            attributes.overhang_attributes.reset();
            const Sample &previous{samples[i - 1]};
            path.push_back({attributes, {}});
            path.back().path.push_back({Point{scaled<coord_t>(previous.point)}, 0.f,
                Geometry::ArcWelder::Orientation::CCW, height_fraction(previous.z), 1.f});
            loop = sample.loop;
        }
        const double flow{std::max(sample.section / path.back().path_attributes.mm3_per_mm, MinFlowFraction)};
        path.back().path.push_back({Point{scaled<coord_t>(sample.point)}, 0.f, Geometry::ArcWelder::Orientation::CCW,
            height_fraction(sample.z), float(flow)});
    }
    return path;
}

} // namespace Slic3r::GCode::Routes

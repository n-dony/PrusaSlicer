#include "RoutePickup.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <tuple>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/GCode/ExtrusionOrder.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

// mm: rounding of arcs and lengths.
constexpr double Tolerance{1e-6};
// mm: a segment of the path this close to the centre of a pick-up passes it. build() drops points which are
// closer than min_gcode_segment_length, so a pass may be that far off its line.
constexpr double HitDistance{0.005};
// mm of path: two hits closer than this are one pass, at a vertex.
constexpr double SamePass{0.05};

// A loop with what finds places on it. A place is its arc length in mm, taken modulo the length.
class Track
{
public:
    explicit Track(const LoopLine &line) : m_line{&line}
    {
        Linesf lines;
        for (std::size_t i = 0; i + 1 < line.points.size(); ++i)
            lines.emplace_back(line.points[i], line.points[i + 1]);
        m_lines = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
    }

    const LoopLine &line() const { return *m_line; }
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

    // The segment which has s inside or starts there.
    std::size_t segment(const double s) const
    {
        const auto after{std::upper_bound(m_line->arc.begin(), m_line->arc.end(), this->wrap(s))};
        const std::ptrdiff_t last{std::ptrdiff_t(m_line->attributes.size()) - 1};
        return std::size_t(std::clamp<std::ptrdiff_t>(after - m_line->arc.begin() - 1, 0, last));
    }

    Vec2d point(const double s) const
    {
        const std::size_t i{this->segment(s)};
        const double u{(this->wrap(s) - m_line->arc[i]) / (m_line->arc[i + 1] - m_line->arc[i])};
        return m_line->points[i] + (m_line->points[i + 1] - m_line->points[i]) * u;
    }

    double nearest(const Vec2d &point) const
    {
        const auto [distance, line, nearest]{m_lines.distance_from_lines_extra<false>(point)};
        return this->wrap(m_line->arc[line] + (nearest - m_line->points[line]).norm());
    }

    double mm3_per_mm(const double s) const { return m_line->attributes[this->segment(s)].mm3_per_mm; }

    // The least mm3_per_mm of the segments of the piece of `length` mm from s on.
    double least_mm3_per_mm(const double s, const double length) const
    {
        std::size_t i{this->segment(s)};
        double covered{m_line->arc[i + 1] - this->wrap(s)};
        double least{m_line->attributes[i].mm3_per_mm};
        while (covered < length) {
            i = (i + 1) % m_line->attributes.size();
            covered += m_line->arc[i + 1] - m_line->arc[i];
            least = std::min(least, m_line->attributes[i].mm3_per_mm);
        }
        return least;
    }

    // The width a bead takes: its section over its height.
    double spacing(const double s) const
    {
        const ExtrusionAttributes &attributes{m_line->attributes[this->segment(s)]};
        return attributes.mm3_per_mm / attributes.height;
    }

    // The direction of the piece of `over` mm around s.
    Vec2d direction_over(const double s, const double over) const
    {
        return (this->point(s + over / 2.) - this->point(s - over / 2.)).normalized();
    }

    // The directions of the segments which touch s: two at a vertex.
    std::pair<Vec2d, Vec2d> directions(const double s) const
    {
        const auto direction = [this](const std::size_t i) {
            return Vec2d{(m_line->points[i + 1] - m_line->points[i]).normalized()};
        };
        return {direction(this->segment(s - Tolerance)), direction(this->segment(s + Tolerance))};
    }

private:
    const LoopLine *m_line;
    AABBTreeLines::LinesDistancer<Linef> m_lines;
};

// The place of the host beside the small loop at its arc m; nothing if the two do not run beside each other
// there. The direction of the host is that of the piece of one spacing which a pick-up would take out of it: a
// single short segment of Arachne can be several degrees off.
std::optional<double> beside_at(const Track &host, const Track &small, const double m)
{
    const Vec2d point{small.point(m)};
    const double c{host.nearest(point)};
    const double s{(host.spacing(c) + small.spacing(m)) / 2.};
    const double distance{(host.point(c) - point).norm()};
    if (distance < PickupMinDistance * s || distance > PickupMaxDistance * s)
        return std::nullopt;
    const Vec2d along{host.direction_over(c, s)};
    const auto [before, after]{small.directions(m)};
    if (std::max(std::abs(along.dot(before)), std::abs(along.dot(after))) < std::cos(PickupAngle))
        return std::nullopt;
    return c;
}

// A stretch of the small loop beside a host, long enough for a pick-up.
struct Stretch
{
    std::size_t host; // its place in `hosts`
    double middle;    // arc on the small loop
    double length;    // mm
    double along;     // 1: at the middle the small loop runs the way of the host, -1: against it
};

// Adds the stretches beside a host. `beside`: set if any place of the small loop is beside it.
void add_stretches(
    std::vector<Stretch> &stretches, const Track &host, const Track &small, const std::size_t index, bool &beside
)
{
    const std::size_t count{std::max<std::size_t>(1, std::size_t(std::ceil(small.length() / PickupWalkStep)))};
    const double step{small.length() / double(count)};
    std::vector<std::optional<double>> places(count);
    for (std::size_t i = 0; i < count; ++i)
        places[i] = beside_at(host, small, double(i) * step);
    // Step i goes on where the one before it was: also along the host, which may wrap round the small loop and
    // be beside it again at another place of its own.
    const auto goes_on = [&](const std::size_t i) {
        const std::optional<double> &before{places[(i + count - 1) % count]};
        return places[i] && before && std::abs(host.shortest(*before, *places[i])) <= host.spacing(*places[i]);
    };

    const auto add = [&](const std::size_t first, const double length) {
        const double middle{small.wrap(double(first) * step + length / 2.)};
        const double c{host.nearest(small.point(middle))};
        const double s{(host.spacing(c) + small.spacing(middle)) / 2.};
        if (length < s + 2. * PickupMargin - Tolerance)
            return;
        const auto [before, after]{small.directions(middle)};
        const double along{host.direction_over(c, s).dot(before + after) >= 0. ? 1. : -1.};
        stretches.push_back({index, middle, length, along});
    };
    bool begins{false};
    for (std::size_t first = 0; first < count; ++first) {
        if (!places[first])
            continue;
        beside = true;
        if (goes_on(first))
            continue;
        begins = true;
        std::size_t run{1};
        while (run < count && goes_on((first + run) % count))
            ++run;
        add(first, double(run - 1) * step);
    }
    if (!begins && places.front()) // all round
        add(0, small.length());
}

// A pick-up at one place of a host.
struct Place
{
    double spacing; // mean of the two lines there
    double at;      // the arc of the host at the centre
    Vec2d centre;   // on the host
    Vec2d p1, p2;   // half a spacing before and after it, in its print direction
    double q1, q2;  // the arcs of the small loop nearest to them
    double short_way; // on the small loop from q1 to q2
    double along;   // as Stretch::along
};

std::optional<Place> place_at(const Track &host, const Track &small, const double along, const double m)
{
    const double c{host.nearest(small.point(m))};
    const double s{(host.spacing(c) + small.spacing(m)) / 2.};
    const Vec2d p1{host.point(c - s / 2.)}, p2{host.point(c + s / 2.)};
    const double q1{small.nearest(p1)}, q2{small.nearest(p2)};
    const double short_way{small.wrap(along * (q2 - q1))};
    // Where the two run beside each other, this is about one spacing.
    if (short_way < s / 2. || short_way > 1.5 * s)
        return std::nullopt;
    return Place{s, c, host.point(c), p1, p2, q1, q2, short_way, along};
}

std::vector<double> path_arcs(const std::vector<Sample> &samples)
{
    std::vector<double> arcs(samples.size(), 0.);
    for (std::size_t i = 1; i < samples.size(); ++i)
        arcs[i] = arcs[i - 1] + (samples[i].point - samples[i - 1].point).norm();
    return arcs;
}

// One time the path goes along the host past the centre of a pick-up.
struct Pass
{
    double at;          // mm along the path, of the centre
    std::size_t sample; // the segment ending there has it
};

std::vector<Pass> passes_of(
    const std::vector<Sample> &samples, const std::vector<double> &arcs, const std::size_t host, const Vec2d &centre
)
{
    std::vector<Pass> passes;
    double off{0.}; // how far the last pass is off the centre
    for (std::size_t i = 1; i < samples.size(); ++i) {
        if (samples[i].loop != host || samples[i].pickup)
            continue;
        const Vec2d from{samples[i - 1].point};
        const Vec2d way{samples[i].point - from};
        if (!(way.squaredNorm() > 0.))
            continue;
        const double u{std::clamp((centre - from).dot(way) / way.squaredNorm(), 0., 1.)};
        const double distance{(from + way * u - centre).norm()};
        if (distance > HitDistance)
            continue;
        const double at{arcs[i - 1] + u * way.norm()};
        if (passes.empty() || at - passes.back().at > SamePass) {
            passes.push_back({at, i});
            off = distance;
        } else if (distance < off) { // at a vertex: the segment which has the centre
            passes.back() = {at, i};
            off = distance;
        }
    }
    return passes;
}

// STEP-46: between two moved steps the path passes a line twice in one half. Outside the fade one pass has the
// plastic of both and the other next to nothing: that one runs over the place of the pick-up as it is. Its section
// was merged from pieces, so it can be a rounding above the least one.
void leave_out_empty(
    std::vector<Pass> &passes, const std::vector<Sample> &samples, const Track &host, const double thread_flow
)
{
    passes.erase(std::remove_if(passes.begin(), passes.end(), [&](const Pass &pass) {
        const Sample &sample{samples[pass.sample]};
        const double own{host.line().attributes[sample.segment].mm3_per_mm * sample.height};
        return sample.section <= thread_flow * own * (1. + PickupSectionTolerance);
    }), passes.end());
}

// One pass at the height of the layer, or one below and one on top of it.
bool is_whole(const std::vector<Sample> &samples, const std::vector<Pass> &passes)
{
    if (passes.size() == 1)
        return samples[passes[0].sample].z == 1. && samples[passes[0].sample].height == 1.;
    if (passes.size() != 2)
        return false;
    const Sample &lower{samples[passes[0].sample]};
    const Sample &upper{samples[passes[1].sample]};
    return lower.z == 0.5 && lower.height == 0.5 && upper.z == 1. && upper.height == 0.5;
}

// Whether the pass can take a pick-up: nothing but the host with its own bead there, and no other pick-up near.
bool is_clean(
    const std::vector<Sample> &samples, const std::vector<double> &arcs, const Pass &pass, const Place &place,
    const Track &host, const std::size_t number
)
{
    const double begin{pass.at - place.spacing / 2.}, end{pass.at + place.spacing / 2.};
    if (begin - PickupMargin < 0. || end + PickupMargin > arcs.back())
        return false;
    const Sample &there{samples[pass.sample]};
    // In the print direction of the host.
    if ((there.point - samples[pass.sample - 1].point).dot(place.p2 - place.p1) <= 0.)
        return false;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const Sample &sample{samples[i]};
        if (arcs[i] <= begin - PickupGap || arcs[i - 1] >= end + PickupGap)
            continue;
        if (sample.pickup)
            return false;
        if (arcs[i] <= begin - PickupMargin || arcs[i - 1] >= end + PickupMargin)
            continue;
        if (sample.loop != number || !std::isinf(sample.bend) || sample.z != there.z || sample.height != there.height)
            return false;
        const double own{host.line().attributes[sample.segment].mm3_per_mm * sample.height};
        if (std::abs(sample.section - own) > PickupSectionTolerance * own)
            return false;
    }
    return true;
}

// A piece of the way round the small loop, cut at its vertices.
struct Piece
{
    Vec2d end;
    double length;
    std::size_t segment;
};

// `way` mm of the small loop from arc `from`, forwards (direction 1) or backwards (-1).
std::vector<Piece> pieces(const Track &small, const double from, const double direction, const double way)
{
    std::vector<double> ends{way};
    for (std::size_t i = 0; i + 1 < small.line().arc.size(); ++i) {
        const double ahead{small.wrap(direction * (small.line().arc[i] - from))};
        if (ahead > Tolerance && ahead < way - Tolerance)
            ends.push_back(ahead);
    }
    std::sort(ends.begin(), ends.end());

    std::vector<Piece> result;
    double done{0.};
    for (const double end : ends) {
        result.push_back({small.point(from + direction * end), end - done,
            small.segment(from + direction * (done + end) / 2.)});
        done = end;
    }
    return result;
}

// The part of the segment a-b which is closer than `reach` to the line through c and d, as shares of a-b.
std::pair<double, double> near_line(
    const Vec2d &a, const Vec2d &b, const Vec2d &c, const Vec2d &d, const double reach
)
{
    const Vec2d along{(d - c).normalized()};
    const double from{cross2(along, Vec2d{a - c})}, to{cross2(along, Vec2d{b - c})};
    if (std::abs(to - from) < Tolerance)
        return std::abs(from) < reach ? std::pair{0., 1.} : std::pair{0., 0.};
    const double one{(-reach - from) / (to - from)}, other{(reach - from) / (to - from)};
    return {std::clamp(std::min(one, other), 0., 1.), std::clamp(std::max(one, other), 0., 1.)};
}

// Puts the pick-up into one pass.
void cut(
    std::vector<Sample> &samples, const std::vector<double> &arcs, const Pass &pass, const Place &place,
    const Track &small, const std::size_t number, const PickupShape shape, const Track &beside,
    const double thread_flow, const std::vector<std::size_t *> &marks
)
{
    const double begin{pass.at - place.spacing / 2.}, end{pass.at + place.spacing / 2.};
    // The segments which the pick-up begins and ends in.
    const std::size_t first{std::size_t(std::upper_bound(arcs.begin(), arcs.end(), begin) - arcs.begin())};
    const std::size_t last{std::size_t(std::upper_bound(arcs.begin(), arcs.end(), end) - arcs.begin())};
    const Sample before{samples[first - 1]};
    const Sample host{samples[first]};
    const double height{host.height};

    // The plastic of the two pieces which the steps replace.
    double of_host{0.};
    for (std::size_t i = first; i <= last; ++i)
        of_host += std::max(0., std::min(arcs[i], end) - std::max(arcs[i - 1], begin)) * samples[i].section;
    double of_small{0.};
    for (const Piece &piece : pieces(small, place.q1, place.along, place.short_way))
        of_small += piece.length * small.line().attributes[piece.segment].mm3_per_mm * height;

    // A U-turn goes to the place beside the start and runs the loop against the host. A crossing goes to the
    // place beside the end and runs it the way of the host.
    const bool turns{shape == PickupShape::UTurn};
    const double out{turns ? place.q1 : place.q2}, back{turns ? place.q2 : place.q1};
    const Vec2d a{small.point(out)}, b{small.point(back)};
    // A full bead is the mean of the two lines: the steps of a crossing have it, where both lines leave the room.
    // Those of a U-turn share the plastic of the two pieces they replace, but neither has more than a full bead, so
    // that no spot gets more than one layer. Lines closer than a spacing then lack a little.
    const double bead{(of_host / place.spacing + of_small / place.short_way) / 2.};
    const double shared{(of_host + of_small) / ((a - place.p1).norm() + (place.p2 - b).norm())};
    const double section{turns ? std::min(bead, shared) : bead};

    Sample start{host};
    start.point = place.p1;
    start.t = before.t + (host.t - before.t) * (begin - arcs[first - 1]) / (arcs[first] - arcs[first - 1]);
    std::vector<Sample> detour;
    if ((start.point - before.point).norm() >= ExtrusionOrder::min_gcode_segment_length)
        detour.push_back(start);

    const auto add = [&](const Vec2d &point, const double of_segment, const std::size_t segment, const double bend) {
        const Vec2d &previous{detour.empty() ? before.point : detour.back().point};
        if ((point - previous).norm() < ExtrusionOrder::min_gcode_segment_length)
            return;
        Sample sample{host};
        sample.point = point;
        sample.t = start.t;
        sample.section = of_segment;
        sample.loop = number;
        sample.segment = segment;
        sample.bend = bend;
        sample.across.reset();
        sample.overhang.reset();
        sample.between.reset();
        if (!std::isinf(bend)) // a step
            sample.between = std::pair{host.loop, number};
        sample.pickup = true;
        detour.push_back(sample);
    };
    // The position of a point along the pick-up: 0 at p1, 1 at p2.
    const auto position = [&](const Vec2d &point) {
        const Vec2d axis{place.p2 - place.p1};
        return (point - place.p1).dot(axis) / axis.squaredNorm();
    };
    // What the lines leave to a crossed step between the positions `low` and `high`: the bead of the narrowest
    // piece of either line within PickupReach of them. A crossed step passes the ends of both lines, so a wider
    // one would lie on top of a narrow one.
    const auto room = [&](const double low, const double high) {
        const double length{high - low + 2. * PickupReach};
        // The positions count from p1 along the host, and from q1 the way `along` on the small loop.
        const double host_from{place.at + (low - PickupReach - 0.5) * place.spacing};
        const double small_from{
            place.q1 + (place.along > 0. ? low - PickupReach : -(high + PickupReach)) * place.short_way};
        return height * std::min(beside.least_mm3_per_mm(host_from, length * place.spacing),
                                 small.least_mm3_per_mm(small_from, length * place.short_way));
    };
    // The piece of a step from `from` to `to`, with `share` of its section. A crossed one is cut into short pieces,
    // so that each has the room of its place.
    const auto add_piece = [&](const Vec2d &from, const Vec2d &to, const double share, const std::size_t segment,
                               const double bend) {
        if (turns) {
            add(to, share * section, segment, bend);
            return;
        }
        // More than one piece: each is longer than the shortest one `add` takes.
        const int count{std::max(1, int(std::ceil((to - from).norm() / PickupWalkStep)))};
        double last{0.};
        for (int i = 0; i < count; ++i) {
            const Vec2d begins{from + (to - from) * (double(i) / count)};
            const Vec2d ends{from + (to - from) * (double(i + 1) / count)};
            const double one{position(begins)}, other{position(ends)};
            const double value{share * std::min(section, room(std::min(one, other), std::max(one, other)))};
            if (i > 0 && std::abs(value - last) < Tolerance * value)
                detour.back().point = ends; // the same bead: one segment
            else
                add(ends, value, segment, bend);
            last = value;
        }
    };
    // A step which has `share` of its section where it is closer than half a spacing to the other step.
    const auto add_step = [&](const Vec2d &from, const Vec2d &to, const double arc, const Vec2d &other_from,
                              const Vec2d &other_to, const double share) {
        const std::size_t segment{small.segment(arc)};
        const double bend{place.spacing / 2.};
        if (share == 1.) {
            add_piece(from, to, 1., segment, bend);
            return;
        }
        const auto [low, high]{near_line(from, to, other_from, other_to, place.spacing / 2.)};
        const Vec2d shared_from{from + (to - from) * low}, shared_to{from + (to - from) * high};
        add_piece(from, shared_from, 1., segment, bend);
        add_piece(shared_from, shared_to, share, segment, bend);
        add_piece(shared_to, to, 1., segment, bend);
    };

    add_step(place.p1, a, out, b, place.p2, shape == PickupShape::CrossingHalf ? 0.5 : 1.);
    for (const Piece &piece : pieces(small, out, turns ? -place.along : place.along, small.length() - place.short_way))
        add(piece.end, small.line().attributes[piece.segment].mm3_per_mm * height, piece.segment,
            std::numeric_limits<double>::infinity());
    add_step(b, place.p2, back, place.p1, a,
        turns ? 1. : shape == PickupShape::CrossingHalf ? 0.5 : thread_flow);

    // The rest of the host follows from p2 on.
    std::size_t rest{last};
    if ((samples[last].point - place.p2).norm() < ExtrusionOrder::min_gcode_segment_length) {
        detour.back().point = samples[last].point;
        ++rest;
    }
    samples.erase(samples.begin() + first, samples.begin() + rest);
    samples.insert(samples.begin() + first, detour.begin(), detour.end());
    for (std::size_t *mark : marks)
        if (*mark >= rest)
            *mark = *mark - (rest - first) + detour.size();
}

// Any piece of an outer perimeter, which is a face of the print: a path never leaves it or cuts into it.
bool has_external(const LoopLine &line)
{
    return std::any_of(line.attributes.begin(), line.attributes.end(),
        [](const ExtrusionAttributes &attributes) { return attributes.role.is_external(); });
}

} // namespace

PickupResult pick_up(
    std::vector<Sample> &samples, std::vector<LoopLine> &lines, const LoopLine &small,
    const std::vector<std::size_t> &hosts, const PickupShape shape,
    const std::function<bool(const Vec2d &)> &closed, const double thread_flow,
    const std::vector<std::size_t *> &marks
)
{
    if (small.attributes.empty())
        return {false, PickupFailure::NoStraightPiece};
    if (has_external(small))
        return {false, PickupFailure::ExternalLoop};
    const Track loop{small};
    std::vector<std::optional<Track>> tracks(hosts.size());
    std::vector<Stretch> stretches;
    bool beside{false};
    for (std::size_t i = 0; i < hosts.size(); ++i) {
        const LoopLine &host{lines[hosts[i]]};
        if (host.attributes.empty() || has_external(host))
            continue;
        tracks[i].emplace(host);
        add_stretches(stretches, *tracks[i], loop, i, beside);
    }
    if (stretches.empty())
        return {false, beside ? PickupFailure::NoStraightPiece : PickupFailure::NoLineBeside};
    // The longest first, then the one of the host further from the external, then the one nearer the start of the
    // small loop.
    std::stable_sort(stretches.begin(), stretches.end(), [](const Stretch &a, const Stretch &b) {
        return std::make_tuple(-std::llround(a.length * 10.), a.host, a.middle) <
            std::make_tuple(-std::llround(b.length * 10.), b.host, b.middle);
    });

    const std::vector<double> arcs{path_arcs(samples)};
    for (const Stretch &stretch : stretches) {
        const Track &host{*tracks[stretch.host]};
        const std::size_t number{hosts[stretch.host]};
        // The middle of the stretch, then further and further to both sides.
        for (int i = 0; i * PickupSlide <= stretch.length / 2.; ++i)
            for (const double side : {1., -1.}) {
                if (i == 0 && side < 0.)
                    continue;
                const double slide{i * PickupSlide};
                const std::optional<Place> place{place_at(
                    host, loop, stretch.along, loop.wrap(stretch.middle + side * stretch.along * slide))};
                if (!place || slide + place->spacing / 2. + PickupMargin > stretch.length / 2. + Tolerance)
                    continue;
                if (closed && (closed(place->p1) || closed(place->centre) || closed(place->p2)))
                    continue;
                std::vector<Pass> passes{passes_of(samples, arcs, number, place->centre)};
                leave_out_empty(passes, samples, host, thread_flow);
                // No mark of the path may go with the pieces which the steps replace.
                if (std::any_of(passes.begin(), passes.end(), [&](const Pass &pass) {
                        const auto first{std::upper_bound(arcs.begin(), arcs.end(), pass.at - place->spacing / 2.)};
                        const auto last{std::upper_bound(arcs.begin(), arcs.end(), pass.at + place->spacing / 2.)};
                        return std::any_of(marks.begin(), marks.end(), [&](const std::size_t *mark) {
                            return *mark + 1 >= std::size_t(first - arcs.begin()) &&
                                *mark <= std::size_t(last - arcs.begin());
                        });
                    }))
                    continue;
                if (!is_whole(samples, passes) ||
                    !std::all_of(passes.begin(), passes.end(), [&](const Pass &pass) {
                        return is_clean(samples, arcs, pass, *place, host, number);
                    }))
                    continue;
                // The last pass first: what is put in does not move the others.
                for (auto pass{passes.rbegin()}; pass != passes.rend(); ++pass)
                    cut(samples, arcs, *pass, *place, loop, lines.size(), shape, host, thread_flow, marks);
                lines.push_back(small); // moves the lines the tracks of the hosts look at
                return {true, PickupFailure::None};
            }
    }
    return {false, PickupFailure::StepInTheWay};
}

} // namespace Slic3r::GCode::Routes

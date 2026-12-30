///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "LaneTable.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <map>

#include "Walls.hpp"
#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/Line.hpp"

namespace Slic3r::Arachne3D {
namespace {

// The place of the segment nearest to the point, 0 to 1.
double place_on(const Point &from, const Point &to, const Point &point)
{
    const Vec2d  along{(to - from).cast<double>()};
    const double length2{along.squaredNorm()};
    return length2 > 0. ? std::clamp((point - from).cast<double>().dot(along) / length2, 0., 1.) : 0.;
}

Point between(const Point &from, const Point &to, const double place)
{
    return (from.cast<double>() * (1. - place) + to.cast<double>() * place).cast<coord_t>();
}

double apart(const Point &a, const Point &b) { return (a - b).cast<double>().norm(); }

// Returns the number of the first station of each segment of the lane, and last the number behind them.
std::vector<std::size_t> add_stations(Lane &lane, const double spacing)
{
    std::vector<std::size_t> first;
    first.reserve(lane.points.size());
    std::size_t count{lane.closed ? std::size_t(0) : std::size_t(1)};
    for (std::size_t i = 0; i + 1 < lane.points.size(); ++i)
        count += std::max(1, int(std::ceil(apart(lane.points[i], lane.points[i + 1]) / spacing)));
    lane.stations.reserve(count);
    double along{0.};
    for (std::size_t i = 0; i + 1 < lane.points.size(); ++i) {
        first.push_back(lane.stations.size());
        const Point  &from{lane.points[i]}, &to{lane.points[i + 1]};
        const double  length{apart(from, to)};
        const int     parts{std::max(1, int(std::ceil(length / spacing)))};
        for (int part = 0; part < parts; ++part) {
            const double place{double(part) / parts};
            Station      station;
            station.position = between(from, to, place);
            station.width    = coord_t(lane.widths[i] * (1. - place) + lane.widths[i + 1] * place);
            station.along    = float(along + length * place);
            lane.stations.push_back(station);
        }
        along += length;
    }
    first.push_back(lane.stations.size());
    // A closed lane ends where it began.
    if (!lane.closed && !lane.points.empty()) {
        Station station;
        station.position = lane.points.back();
        station.width    = lane.widths.back();
        station.along    = float(along);
        lane.stations.push_back(station);
    }
    return first;
}

Vec2d direction_at(const Lane &lane, const std::size_t station)
{
    const std::size_t count{lane.stations.size()};
    const std::size_t before{station > 0 ? station - 1 : (lane.closed ? count - 1 : station)};
    const std::size_t after{station + 1 < count ? station + 1 : (lane.closed ? 0 : station)};
    return (lane.stations[after].position - lane.stations[before].position).cast<double>();
}

bool is_left(const Lane &lane, const std::size_t station, const Point &of)
{
    const Vec2d direction{direction_at(lane, station)};
    const Vec2d towards{(of - lane.stations[station].position).cast<double>()};
    return direction.x() * towards.y() - direction.y() * towards.x() > 0.;
}

// What is searched while the table is filled. A line as it is printed and the line it was simplified from are not the
// same length, on a long one they differ by millimetres: a place is found in either by where it is, never by how far
// along it is. The trees take doubles, see link_by_geometry() in Skeleton.cpp.
struct LaneSearch
{
    AABBTreeLines::LinesDistancer<Linef> printed; // the segments of the lane
    std::vector<std::size_t>             first;   // see add_stations()
    AABBTreeLines::LinesDistancer<Linef> raw;     // the stretches of the unsimplified line which have a piece
    std::vector<std::size_t>             piece;   // of each of them

    LaneSearch(const Lane &lane, const Line &line, std::vector<std::size_t> first_stations) : first(std::move(first_stations))
    {
        std::vector<Linef> segments;
        segments.reserve(lane.points.size());
        for (std::size_t i = 0; i + 1 < lane.points.size(); ++i)
            segments.emplace_back(lane.points[i].cast<double>(), lane.points[i + 1].cast<double>());
        printed = AABBTreeLines::LinesDistancer<Linef>{std::move(segments)};

        std::vector<Linef> stretches;
        stretches.reserve(line.size());
        for (std::size_t k = 0; k + 1 < line.size(); ++k)
            if (line[k].after != Junction::no_piece) {
                stretches.emplace_back(line[k].p.cast<double>(), line[k + 1].p.cast<double>());
                piece.push_back(line[k].after);
            }
        raw = AABBTreeLines::LinesDistancer<Linef>{std::move(stretches)};
    }

    // The station of the lane at the place of it which is nearest to the point.
    std::uint32_t station_at(const Lane &lane, const Point &point) const
    {
        const auto [distance, segment, foot] = printed.distance_from_lines_extra<false>(point.cast<double>());
        const Linef  &line{printed.get_line(segment)};
        const double  length{(line.b - line.a).norm()};
        const double  place{length > 0. ? (foot - line.a).norm() / length : 0.};
        const std::size_t index{first[segment] + std::size_t(std::lround(place * double(first[segment + 1] - first[segment])))};
        // Behind the last station of a closed lane comes its first one.
        return std::uint32_t(index < lane.stations.size() ? index : (lane.closed ? 0 : lane.stations.size() - 1));
    }
};

} // namespace

double Lane::length() const
{
    double length{0.};
    for (std::size_t i = 0; i + 1 < points.size(); ++i)
        length += apart(points[i], points[i + 1]);
    return length;
}

// The outlines of the layer below, ready to be asked how far a point lies past them.
struct LaneTable::Below
{
    const ExPolygons                                    *of;
    std::optional<AABBTreeLines::LinesDistancer<Linef>>  outlines; // none if there is no outline

    explicit Below(const ExPolygons &slices) : of(&slices)
    {
        std::vector<Linef> lines{to_unscaled_linesf(slices)};
        if (!lines.empty())
            outlines.emplace(std::move(lines));
    }
};

void LaneTable::add(const Walls &walls, const Settings &settings)
{
    const std::size_t first{m_lanes.size()};
    const double      spacing{scaled<double>(std::max(settings.spacing, 0.05))};

    std::vector<std::uint32_t> lane_of_piece(walls.pieces.size(), Beside::none);
    std::vector<LaneSearch>  search; // of the lanes added here
    for (std::size_t inset = 0; inset < walls.toolpaths.size(); ++inset)
        for (std::size_t i = 0; i < walls.toolpaths[inset].size(); ++i) {
            const Arachne::ExtrusionLine &line{walls.toolpaths[inset][i]};
            const Line                   &raw{walls.raw[inset][i]};
            if (line.junctions.size() < 2)
                continue;
            Lane lane;
            lane.perimeter_index = line.inset_idx;
            lane.run             = walls.run_of_inset[inset];
            lane.closed          = line.is_closed;
            lane.odd             = line.is_odd;
            lane.points.reserve(line.junctions.size());
            lane.widths.reserve(line.junctions.size());
            for (const Arachne::ExtrusionJunction &junction : line.junctions) {
                lane.points.push_back(junction.p);
                lane.widths.push_back(junction.w);
            }
            std::vector<std::size_t> first_stations{add_stations(lane, spacing)};
            for (std::size_t k = 0; k + 1 < raw.size(); ++k)
                if (raw[k].after != Junction::no_piece)
                    lane_of_piece[raw[k].after] = std::uint32_t(m_lanes.size());
            search.emplace_back(lane, raw, std::move(first_stations));
            m_lanes.push_back(std::move(lane));
        }

    if (settings.lower_slices != nullptr && (!m_below || m_below->of != settings.lower_slices))
        m_below = std::make_shared<const Below>(*settings.lower_slices);

    std::vector<BoundingBox> top_boxes;
    top_boxes.reserve(walls.top.size());
    for (const ExPolygon &top : walls.top)
        top_boxes.push_back(get_extents(top));

    for (std::size_t number = first; number < m_lanes.size(); ++number) {
        Lane             &lane{m_lanes[number]};
        const LaneSearch &own{search[number - first]};
        for (std::size_t s = 0; s < lane.stations.size(); ++s) {
            Station &station{lane.stations[s]};
            station.face          = lane.perimeter_index == 0;
            station.single_middle = lane.odd;
            station.dead_end      = !lane.closed && (s == 0 || s + 1 == lane.stations.size());
            // The measure of RouteFallback's leaves_layer_below(), station by station: negative is inside.
            if (settings.lower_slices != nullptr)
                station.past_below = !m_below->outlines ? std::numeric_limits<float>::max() :
                    float((m_below->outlines->distance_from_lines<true>(unscaled<double>(station.position)) - EPSILON) /
                        std::max(unscale<double>(station.width), EPSILON));
            if (!walls.top.empty()) {
                const Vec2d direction{direction_at(lane, s).normalized()};
                const Point aside{(Vec2d{-direction.y(), direction.x()} * (station.width / 2. + scaled<double>(0.01))).cast<coord_t>()};
                for (const Point &beside : {Point{station.position + aside}, Point{station.position - aside}})
                    for (std::size_t i = 0; i < walls.top.size() && !station.beside_top; ++i)
                        station.beside_top = top_boxes[i].contains(beside) && walls.top[i].contains(beside);
            }

            // The pieces of the unsimplified line at this station: where two meet, it has the neighbours of both.
            if (own.piece.empty())
                continue;
            const Vec2d at{station.position.cast<double>()};
            const auto [off, stretch, foot] = own.raw.distance_from_lines_extra<false>(at);
            for (const std::size_t one : own.raw.all_lines_in_radius(at, off + scaled<double>(0.02))) {
                const Piece &piece{walls.pieces[own.piece[one]]};
                const double t{place_on(piece.from, piece.to, station.position)};
                for (const std::vector<Neighbour> *side : {&piece.outward, &piece.inward})
                    for (const Neighbour &neighbour : *side) {
                        if (t < neighbour.begin - 0.01 || t > neighbour.end + 0.01)
                            continue;
                        const Piece &other{walls.pieces[neighbour.piece]};
                        if (other.is_contour()) {
                            station.beside_infill = true;
                            continue;
                        }
                        const std::size_t lane_there{lane_of_piece[neighbour.piece]};
                        if (lane_there == Beside::none)
                            continue;
                        const Point there{between(other.from, other.to, place_on(other.from, other.to, station.position))};
                        const Lane &its{m_lanes[lane_there]};
                        const std::uint32_t index{search[lane_there - first].station_at(its, there)};
                        if (lane_there == number && index == s)
                            continue;
                        const Beside beside{std::uint32_t(lane_there), index,
                            coord_t(apart(station.position, its.stations[index].position))};
                        Beside &slot{is_left(lane, s, there) ? station.left : station.right};
                        if (!slot || beside.distance < slot.distance)
                            slot = beside;
                    }
            }
        }
    }

    // Mutual at every station: give the other one the way back where its side is free, and drop what is one-sided.
    const auto lists = [this](const Beside &of, const std::size_t lane) {
        const Station &station{m_lanes[of.lane].stations[of.station]};
        return station.left.lane == lane || station.right.lane == lane;
    };
    for (std::size_t number = first; number < m_lanes.size(); ++number)
        for (std::size_t s = 0; s < m_lanes[number].stations.size(); ++s)
            for (const Beside beside : {m_lanes[number].stations[s].left, m_lanes[number].stations[s].right}) {
                if (!beside || lists(beside, number))
                    continue;
                const Point &here{m_lanes[number].stations[s].position};
                Lane        &its{m_lanes[beside.lane]};
                Station     &there{its.stations[beside.station]};
                Beside      &slot{is_left(its, beside.station, here) ? there.left : there.right};
                if (!slot)
                    slot = {std::uint32_t(number), std::uint32_t(s), beside.distance};
            }
    for (bool changed = true; changed;) {
        changed = false;
        for (std::size_t number = first; number < m_lanes.size(); ++number)
            for (Station &station : m_lanes[number].stations)
                for (Beside *side : {&station.left, &station.right})
                    if (*side && !lists(*side, number)) {
                        *side   = {};
                        changed = true;
                    }
    }
}

std::optional<std::size_t> LaneTable::find(const ExtrusionEntity &entity) const
{
    std::vector<const ExtrusionPath *> paths;
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
        paths.push_back(path);
    else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity))
        for (const ExtrusionPath &path : multi->paths)
            paths.push_back(&path);
    else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
        for (const ExtrusionPath &path : loop->paths)
            paths.push_back(&path);

    // Doubles: see link_by_geometry() in Skeleton.cpp.
    std::vector<Linef>       segments;
    std::vector<std::size_t> lane_of;
    for (std::size_t number = 0; number < m_lanes.size(); ++number)
        for (std::size_t i = 0; i + 1 < m_lanes[number].points.size(); ++i) {
            segments.emplace_back(m_lanes[number].points[i].cast<double>(), m_lanes[number].points[i + 1].cast<double>());
            lane_of.push_back(number);
        }
    if (segments.empty())
        return std::nullopt;
    const AABBTreeLines::LinesDistancer<Linef> distancer{std::move(segments)};

    std::map<std::size_t, double> votes;
    double                        length{0.};
    for (const ExtrusionPath *path : paths)
        for (const ::Slic3r::Line &segment : path->polyline.lines()) {
            const double here{segment.length()};
            length += here;
            const auto [distance, index, place] = distancer.distance_from_lines_extra<false>(segment.midpoint().cast<double>());
            const Lane &lane{m_lanes[lane_of[index]]};
            const bool same_wall{!path->attributes().perimeter_index ||
                *path->attributes().perimeter_index == lane.perimeter_index};
            if (same_wall && distance <= scaled<double>(0.5 * path->width()))
                votes[lane_of[index]] += here;
        }
    const auto most{std::max_element(votes.begin(), votes.end(),
        [](const auto &a, const auto &b) { return a.second < b.second; })};
    if (most == votes.end() || most->second < 0.5 * length)
        return std::nullopt;
    return most->first;
}

} // namespace Slic3r::Arachne3D

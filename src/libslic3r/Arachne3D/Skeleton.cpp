///|/ Copyright (c) 2020 Ultimaker B.V.
///|/ CuraEngine is released under the terms of the AGPLv3 or higher.
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Skeleton.hpp"

#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <limits>
#include <optional>

#include <ankerl/unordered_dense.h>
#include <boost/log/trivial.hpp>

#include "libslic3r/Arachne/SkeletalTrapezoidationEdge.hpp"
#include "libslic3r/Arachne/SkeletalTrapezoidationJoint.hpp"
#include "libslic3r/Geometry/VoronoiUtils.hpp"
#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Line.hpp"

// What is marked "Copy of" is taken from Arachne/SkeletalTrapezoidation.cpp as of commit 082003274b, with the pieces
// added. Arachne itself is not edited. The test "Arachne 3D skeleton: the lines are Arachne's" notices when the two
// drift apart: then carry the change over, do not change the test.

namespace Slic3r::Arachne3D {

using Arachne::ExtrusionJunction;
using Arachne::LineJunctions;
using Arachne::VariableWidthLines;

namespace {

// SkeletalTrapezoidation::central_filter_dist, which the base class keeps to itself.
constexpr coord_t central_filter_distance = scaled<coord_t>(0.02);

// The stretch of the piece from `from` to `to` on which the points `a` and `b` are beside it, 0 to 1.
std::pair<double, double> stretch(const Point &from, const Point &to, const Point &a, const Point &b)
{
    const Vec2d  along{(to - from).cast<double>()};
    const double length2{along.squaredNorm()};
    if (length2 <= 0.)
        return {0., 1.};
    const double at_a{std::clamp((a - from).cast<double>().dot(along) / length2, 0., 1.)};
    const double at_b{std::clamp((b - from).cast<double>().dot(along) / length2, 0., 1.)};
    return {std::min(at_a, at_b), std::max(at_a, at_b)};
}

// The edge of the skeleton along which a quad lies: the one which is no rib. A quad at a corner of the outline has
// a rib on one side only, so it is not always the second edge of the quad.
const Arachne::STHalfEdge *skeleton_edge(const Arachne::STHalfEdge *quad_start)
{
    for (const Arachne::STHalfEdge *edge{quad_start}; edge != nullptr; edge = edge->next)
        if (edge->data.type == Arachne::SkeletalTrapezoidationEdge::EdgeType::NORMAL)
            return edge;
    return nullptr;
}

// What counts as running side by side: at most 5 degrees between two pieces.
const double parallel_cos{std::cos(5. * M_PI / 180.)};

// Where the walls of the two sides of the skeleton meet, the infill area between them has no width: its two outlines
// of width 0 lie on each other, and the walls on their outer sides touch.
void link_across_contour(std::vector<Piece> &pieces, const coord_t tolerance)
{
    for (std::size_t i = 0; i < pieces.size(); ++i)
        if (pieces[i].is_contour())
            for (const Neighbour &other : pieces[i].inward)
                if (other.piece > i && pieces[other.piece].is_contour() &&
                    Line(pieces[other.piece].from, pieces[other.piece].to).distance_to((pieces[i].from + pieces[i].to) / 2) <=
                        double(tolerance))
                    for (const Neighbour &one : pieces[i].outward)
                        for (const Neighbour &two : pieces[other.piece].outward)
                            if (!pieces[one.piece].is_contour() && !pieces[two.piece].is_contour())
                                link(pieces, one.piece, &Piece::inward, two.piece, &Piece::inward);
}

// The skeleton says which piece follows which across its own edges. At the end of a narrow part the two sides lie
// along two edges of it, which go into two corners, and it says nothing: there, two pieces which run side by side,
// half of both widths apart within `tolerance` and with no line between them, are linked by where they are.
void link_by_geometry(std::vector<Piece> &pieces, const coord_t tolerance)
{
    std::vector<Line>        lines;
    // What the tree searches. It takes doubles: the boxes of a tree of int32 coordinates overflow in a squared
    // distance, and every search then visits every line.
    std::vector<Linef>       searched;
    std::vector<std::size_t> piece_of;
    coord_t                  widest{0};
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        const Piece &piece{pieces[i]};
        if (piece.is_contour() || piece.no_quad || piece.from == piece.to)
            continue;
        lines.emplace_back(piece.from, piece.to);
        searched.emplace_back(piece.from.cast<double>(), piece.to.cast<double>());
        piece_of.push_back(i);
        widest = std::max({widest, piece.from_width, piece.to_width});
    }
    const AABBTreeLines::LinesDistancer<Linef> tree{std::move(searched)};

    // Whether another line runs between the points `a` and `b`.
    const auto crossed = [&lines, &tree](const Point &a, const Point &b, const std::size_t one, const std::size_t two) {
        const Line between{a, b};
        for (const std::size_t k : tree.all_lines_in_radius(a.cast<double>(), between.length() + SCALED_EPSILON)) {
            Point at;
            if (k != one && k != two && lines[k].intersection(between, &at) &&
                (at - a).cast<double>().norm() > scaled<double>(0.02) && (at - b).cast<double>().norm() > scaled<double>(0.02))
                return true;
        }
        return false;
    };

    for (std::size_t one = 0; one < lines.size(); ++one) {
        const std::size_t i{piece_of[one]};
        const Point       middle{(lines[one].a + lines[one].b) / 2};
        const Vec2d       along{(lines[one].b - lines[one].a).cast<double>().normalized()};
        const double      width{0.5 * (pieces[i].from_width + pieces[i].to_width)};
        for (const std::size_t two : tree.all_lines_in_radius(middle.cast<double>(), double(std::max(coord_t(width), widest) + tolerance))) {
            const std::size_t j{piece_of[two]};
            const Vec2d       other{(lines[two].b - lines[two].a).cast<double>()};
            if (j == i || std::abs(along.dot(other.normalized())) < parallel_cos)
                continue;
            const double at{(middle - lines[two].a).cast<double>().dot(other) / other.squaredNorm()};
            if (at <= 0.1 || at >= 0.9)
                continue;
            const Point  nearest{lines[two].a + (at * other).cast<coord_t>()};
            const double apart{(nearest - middle).cast<double>().norm()};
            const double half{0.5 * (width + pieces[j].from_width * (1. - at) + pieces[j].to_width * at)};
            if (std::abs(apart - half) > double(tolerance) || crossed(middle, nearest, one, two))
                continue;
            // A line of a lower number is towards the outline of this piece.
            link(pieces, i, pieces[j].inset < pieces[i].inset ? &Piece::outward : &Piece::inward, j,
                pieces[i].inset < pieces[j].inset ? &Piece::outward : &Piece::inward);
        }
    }
}

void add_neighbour(std::vector<Neighbour> &side, const std::size_t piece, const std::pair<double, double> &on)
{
    if (std::none_of(side.begin(), side.end(), [piece](const Neighbour &other) { return other.piece == piece; }))
        side.push_back({piece, on.first, on.second});
}

} // namespace

void link(std::vector<Piece> &pieces, const std::size_t a, std::vector<Neighbour> Piece::*a_side, const std::size_t b,
    std::vector<Neighbour> Piece::*b_side)
{
    if (a == b)
        return;
    Piece &one{pieces[a]};
    Piece &other{pieces[b]};
    add_neighbour(one.*a_side, b, stretch(one.from, one.to, other.from, other.to));
    add_neighbour(other.*b_side, a, stretch(other.from, other.to, one.from, one.to));
}

Skeleton::Skeleton(const Polygons &polys, const Arachne::BeadingStrategy &beading_strategy,
    const double transitioning_angle, const coord_t discretization_step_size, const coord_t transition_filter_dist,
    const coord_t allowed_filter_deviation, const coord_t beading_propagation_transition_dist)
    : SkeletalTrapezoidation(polys, beading_strategy, transitioning_angle, discretization_step_size,
          transition_filter_dist, allowed_filter_deviation, beading_propagation_transition_dist)
    , m_beading_strategy(beading_strategy)
{
}

// Copy of SkeletalTrapezoidation::generateToolpaths(), without the debug output.
SkeletonLines Skeleton::generate_lines(const coord_t neighbour_tolerance, const bool filter_outermost_central_edges)
{
    m_lines               = {};
    p_generated_toolpaths = &m_lines.toolpaths;

    updateIsCentral();
    filterCentral(central_filter_distance);
    if (filter_outermost_central_edges)
        filterOuterCentral();
    updateBeadCount();
    filterNoncentralRegions();
    generateTransitioningRibs();
    generateExtraRibs();
    generate_segments();
    link_across_contour(m_lines.pieces, neighbour_tolerance);
    link_by_geometry(m_lines.pieces, neighbour_tolerance);

    return std::move(m_lines);
}

// Copy of SkeletalTrapezoidation::generateSegments(), without the debug output.
void Skeleton::generate_segments()
{
    std::vector<edge_t *> upward_quad_mids;
    for (edge_t &edge : graph.edges)
        if (edge.prev && edge.next && edge.isUpward())
            upward_quad_mids.emplace_back(&edge);

    std::sort(upward_quad_mids.begin(), upward_quad_mids.end(), [](edge_t *a, edge_t *b) {
        if (a->to->data.distance_to_boundary == b->to->data.distance_to_boundary) {
            // Ordering between two 'upward' edges of the same distance is important when one of the edges is flat and
            // connected to the other
            if (a->from->data.distance_to_boundary == a->to->data.distance_to_boundary &&
                b->from->data.distance_to_boundary == b->to->data.distance_to_boundary) {
                coord_t max = std::numeric_limits<coord_t>::max();
                coord_t a_dist_from_up = std::min(a->distToGoUp().value_or(max), a->twin->distToGoUp().value_or(max)) -
                    (a->to->p - a->from->p).cast<int64_t>().norm();
                coord_t b_dist_from_up = std::min(b->distToGoUp().value_or(max), b->twin->distToGoUp().value_or(max)) -
                    (b->to->p - b->from->p).cast<int64_t>().norm();
                return a_dist_from_up < b_dist_from_up;
            } else if (a->from->data.distance_to_boundary == a->to->data.distance_to_boundary) {
                return true; // Edge a might be 'above' edge b
            } else if (b->from->data.distance_to_boundary == b->to->data.distance_to_boundary) {
                return false; // Edge b might be 'above' edge a
            } else {
                // Ordering is not important
            }
        }
        return a->to->data.distance_to_boundary > b->to->data.distance_to_boundary;
    });

    ptr_vector_t<BeadingPropagation> node_beadings;
    for (node_t &node : graph.nodes) {
        if (node.data.bead_count <= 0)
            continue;
        if (node.data.transition_ratio == 0) {
            node_beadings.emplace_back(new BeadingPropagation(
                m_beading_strategy.compute(node.data.distance_to_boundary * 2, node.data.bead_count)));
            node.data.setBeading(node_beadings.back());
            assert(node_beadings.back()->beading.total_thickness == node.data.distance_to_boundary * 2);
            if (node_beadings.back()->beading.total_thickness != node.data.distance_to_boundary * 2)
                BOOST_LOG_TRIVIAL(warning)
                    << "If transitioning to an endpoint (ratio 0), the node should be exactly in the middle.";
        } else {
            Beading low_count_beading =
                m_beading_strategy.compute(node.data.distance_to_boundary * 2, node.data.bead_count);
            Beading high_count_beading =
                m_beading_strategy.compute(node.data.distance_to_boundary * 2, node.data.bead_count + 1);
            Beading merged = interpolate(low_count_beading, 1.0 - node.data.transition_ratio, high_count_beading);
            node_beadings.emplace_back(new BeadingPropagation(merged));
            node.data.setBeading(node_beadings.back());
            assert(merged.total_thickness == node.data.distance_to_boundary * 2);
            if (merged.total_thickness != node.data.distance_to_boundary * 2)
                BOOST_LOG_TRIVIAL(warning) << "If merging two beads, the new bead must be exactly in the middle.";
        }
    }

    propagateBeadingsUpward(upward_quad_mids, node_beadings);
    propagateBeadingsDownward(upward_quad_mids, node_beadings);

    ptr_vector_t<LineJunctions> edge_junctions; // junctions ordered high R to low R
    generateJunctions(node_beadings, edge_junctions);

    connect_junctions(edge_junctions);

    generateLocalMaximaSingleBeads();

    // The small rings have no quad.
    m_lines.pieces_of.resize(m_lines.toolpaths.size());
    for (std::size_t inset = 0; inset < m_lines.toolpaths.size(); ++inset)
        for (std::size_t line = m_lines.pieces_of[inset].size(); line < m_lines.toolpaths[inset].size(); ++line) {
            const std::vector<ExtrusionJunction> &junctions{m_lines.toolpaths[inset][line].junctions};
            std::vector<std::size_t>              stretches;
            for (std::size_t i = 0; i + 1 < junctions.size(); ++i) {
                stretches.push_back(add_piece(junctions[i], junctions[i + 1], true));
                m_lines.pieces.back().no_quad = true;
            }
            m_lines.pieces_of[inset].push_back(std::move(stretches));
        }
}

std::size_t Skeleton::add_piece(const ExtrusionJunction &from, const ExtrusionJunction &to, const bool is_odd)
{
    Piece piece;
    piece.from       = from.p;
    piece.to         = to.p;
    piece.from_width = from.w;
    piece.to_width   = to.w;
    piece.inset      = from.perimeter_index;
    piece.odd        = is_odd;
    m_lines.pieces.push_back(std::move(piece));
    return m_lines.pieces.size() - 1;
}

// Copy of SkeletalTrapezoidation::addToolpathSegment(), which also notes the piece of each stretch.
bool Skeleton::add_segment(const ExtrusionJunction &from, const ExtrusionJunction &to, const std::size_t piece,
    const bool is_odd, bool force_new_path, const bool from_is_3way, const bool to_is_3way)
{
    if (from == to)
        return false;

    std::vector<VariableWidthLines> &generated_toolpaths = m_lines.toolpaths;

    size_t inset_idx = from.perimeter_index;
    if (inset_idx >= generated_toolpaths.size())
        generated_toolpaths.resize(inset_idx + 1);
    if (inset_idx >= m_lines.pieces_of.size())
        m_lines.pieces_of.resize(inset_idx + 1);
    std::vector<std::vector<std::size_t>> &pieces_of{m_lines.pieces_of[inset_idx]};
    assert((generated_toolpaths[inset_idx].empty() || !generated_toolpaths[inset_idx].back().junctions.empty()) &&
        "empty extrusion lines should never have been generated");
    if (generated_toolpaths[inset_idx].empty() || generated_toolpaths[inset_idx].back().is_odd != is_odd ||
        generated_toolpaths[inset_idx].back().junctions.back().perimeter_index != inset_idx) {
        force_new_path = true;
    }
    if (!force_new_path &&
        shorter_then(generated_toolpaths[inset_idx].back().junctions.back().p - from.p, scaled<coord_t>(0.010)) &&
        std::abs(generated_toolpaths[inset_idx].back().junctions.back().w - from.w) < scaled<coord_t>(0.010) &&
        !from_is_3way // force new path at 3way intersection
    ) {
        generated_toolpaths[inset_idx].back().junctions.push_back(to);
        pieces_of.back().push_back(piece);
    } else if (!force_new_path &&
        shorter_then(generated_toolpaths[inset_idx].back().junctions.back().p - to.p, scaled<coord_t>(0.010)) &&
        std::abs(generated_toolpaths[inset_idx].back().junctions.back().w - to.w) < scaled<coord_t>(0.010) &&
        !to_is_3way // force new path at 3way intersection
    ) {
        if (!is_odd)
            BOOST_LOG_TRIVIAL(error) << "Reversing even wall line causes it to be printed CCW instead of CW!";
        generated_toolpaths[inset_idx].back().junctions.push_back(from);
        pieces_of.back().push_back(piece);
    } else {
        generated_toolpaths[inset_idx].emplace_back(inset_idx, is_odd);
        generated_toolpaths[inset_idx].back().junctions.push_back(from);
        generated_toolpaths[inset_idx].back().junctions.push_back(to);
        pieces_of.push_back({piece});
    }
    return true;
}

// Copy of SkeletalTrapezoidation::connectJunctions(), which also links the pieces.
void Skeleton::connect_junctions(ptr_vector_t<LineJunctions> &edge_junctions)
{
    using EdgeSet = ankerl::unordered_dense::set<edge_t *>;

    EdgeSet unprocessed_quad_starts(graph.edges.size() * 5 / 2);
    for (edge_t &edge : graph.edges)
        if (!edge.prev)
            unprocessed_quad_starts.emplace(&edge);

    EdgeSet passed_odd_edges;
    // The middle line made along a skeleton edge, and the innermost piece of the quad on one side of it.
    ankerl::unordered_dense::map<const edge_t *, std::size_t> middle_along;
    std::vector<std::pair<const edge_t *, std::size_t>>       innermost_along;

    while (!unprocessed_quad_starts.empty()) {
        edge_t *poly_domain_start = *unprocessed_quad_starts.begin();
        edge_t *quad_start        = poly_domain_start;
        bool    new_domain_start  = true;
        do {
            edge_t *quad_end = quad_start;
            while (quad_end->next)
                quad_end = quad_end->next;

            edge_t *edge_to_peak = getQuadMaxRedgeTo(quad_start);
            // walk down on both sides and connect junctions
            edge_t *edge_from_peak = edge_to_peak->next;
            assert(edge_from_peak);

            unprocessed_quad_starts.erase(quad_start);

            if (!edge_to_peak->data.hasExtrusionJunctions()) {
                edge_junctions.emplace_back(std::make_shared<LineJunctions>());
                edge_to_peak->data.setExtrusionJunctions(edge_junctions.back());
            }
            // The junctions on the edge(s) from the start of the quad to the node with highest R
            LineJunctions from_junctions = *edge_to_peak->data.getExtrusionJunctions();
            if (!edge_from_peak->twin->data.hasExtrusionJunctions()) {
                edge_junctions.emplace_back(std::make_shared<LineJunctions>());
                edge_from_peak->twin->data.setExtrusionJunctions(edge_junctions.back());
            }
            // The junctions on the edge(s) from the end of the quad to the node with highest R
            LineJunctions to_junctions = *edge_from_peak->twin->data.getExtrusionJunctions();
            if (edge_to_peak->prev) {
                LineJunctions from_prev_junctions = *edge_to_peak->prev->data.getExtrusionJunctions();
                while (!from_junctions.empty() && !from_prev_junctions.empty() &&
                       from_junctions.back().perimeter_index <= from_prev_junctions.front().perimeter_index)
                    from_junctions.pop_back();
                from_junctions.reserve(from_junctions.size() + from_prev_junctions.size());
                from_junctions.insert(from_junctions.end(), from_prev_junctions.begin(), from_prev_junctions.end());
                assert(!edge_to_peak->prev->prev);
                if (edge_to_peak->prev->prev)
                    BOOST_LOG_TRIVIAL(warning) << "The edge we're about to connect is already connected.";
            }
            if (edge_from_peak->next) {
                LineJunctions to_next_junctions = *edge_from_peak->next->twin->data.getExtrusionJunctions();
                while (!to_junctions.empty() && !to_next_junctions.empty() &&
                       to_junctions.back().perimeter_index <= to_next_junctions.front().perimeter_index)
                    to_junctions.pop_back();
                to_junctions.reserve(to_junctions.size() + to_next_junctions.size());
                to_junctions.insert(to_junctions.end(), to_next_junctions.begin(), to_next_junctions.end());
                assert(!edge_from_peak->next->next);
                if (edge_from_peak->next->next)
                    BOOST_LOG_TRIVIAL(warning) << "The edge we're about to connect is already connected!";
            }
            // at transitions one end has more beads
            assert(std::abs(int(from_junctions.size()) - int(to_junctions.size())) <= 1);
            if (std::abs(int(from_junctions.size()) - int(to_junctions.size())) > 1)
                BOOST_LOG_TRIVIAL(warning) << "Can't create a transition when connecting two perimeters where the "
                    "number of beads differs too much! " << from_junctions.size() << " vs. " << to_junctions.size();

            // The piece before, towards the outline, in this quad. After the loop: its innermost piece.
            std::optional<std::size_t> before;
            // Whether the middle of this quad is a single middle line, which then lies beside the innermost piece.
            bool                       has_middle{false};
            size_t segment_count = std::min(from_junctions.size(), to_junctions.size());
            for (size_t junction_rev_idx = 0; junction_rev_idx < segment_count; junction_rev_idx++) {
                ExtrusionJunction &from = from_junctions[from_junctions.size() - 1 - junction_rev_idx];
                ExtrusionJunction &to   = to_junctions[to_junctions.size() - 1 - junction_rev_idx];
                assert(from.perimeter_index == to.perimeter_index);
                if (from.perimeter_index != to.perimeter_index)
                    BOOST_LOG_TRIVIAL(warning) << "Connecting two perimeters with different indices! Perimeter "
                        << from.perimeter_index << " and " << to.perimeter_index;
                const bool from_is_odd =
                    quad_start->to->data.bead_count > 0 && quad_start->to->data.bead_count % 2 == 1 // single bead
                    && quad_start->to->data.transition_ratio == 0 // We're not in a transition
                    && junction_rev_idx == segment_count - 1 // Is single bead segment
                    && shorter_then(from.p - quad_start->to->p, scaled<coord_t>(0.005));
                const bool to_is_odd =
                    quad_end->from->data.bead_count > 0 && quad_end->from->data.bead_count % 2 == 1 // single bead
                    && quad_end->from->data.transition_ratio == 0 // We're not in a transition
                    && junction_rev_idx == segment_count - 1 // Is single bead segment
                    && shorter_then(to.p - quad_end->from->p, scaled<coord_t>(0.005));
                const bool is_odd_segment = from_is_odd && to_is_odd;
                if (is_odd_segment &&
                    passed_odd_edges.count(quad_start->next->twin) > 0) { // Only generate toolpath for odd segments once
                    // The middle line was made by the twin quad: it is beside this quad's piece too.
                    if (const auto made{middle_along.find(quad_start->next->twin)};
                        made != middle_along.end() && before)
                        link(m_lines.pieces, *before, &Piece::inward, made->second, &Piece::inward);
                    before.reset();
                    has_middle = true;
                    continue; // Prevent duplication of single bead segments
                }
                bool from_is_3way = from_is_odd && quad_start->to->isMultiIntersection();
                bool to_is_3way   = to_is_odd && quad_end->from->isMultiIntersection();
                passed_odd_edges.emplace(quad_start->next);

                std::optional<std::size_t> piece;
                if (!(from == to)) {
                    piece = add_piece(from, to, is_odd_segment);
                    add_segment(from, to, *piece, is_odd_segment, new_domain_start, from_is_3way, to_is_3way);
                    m_lines.pieces.back().transition = from_junctions.size() != to_junctions.size() ||
                        quad_start->to->data.transition_ratio != 0 || quad_end->from->data.transition_ratio != 0;
                    if (before)
                        link(m_lines.pieces, *before, &Piece::inward, *piece, &Piece::outward);
                    if (is_odd_segment) {
                        middle_along.emplace(quad_start->next, *piece);
                        has_middle = true;
                    }
                    before = piece;
                }
                // A pair of junctions at one point makes no piece: a line begins or ends there, at the end of a
                // transition. The piece before it stays the innermost one.
            }
            if (!has_middle && before)
                if (const edge_t *along{skeleton_edge(quad_start)}; along != nullptr)
                    innermost_along.emplace_back(along, *before);
            new_domain_start = false;
        } while (quad_start = quad_start->getNextUnconnected(), quad_start != poly_domain_start);
    }

    // The innermost pieces of the two quads of one skeleton edge lie side by side across it.
    ankerl::unordered_dense::map<const edge_t *, std::size_t> innermost;
    for (const auto &[edge, piece] : innermost_along)
        innermost.emplace(edge, piece);
    for (const auto &[edge, piece] : innermost_along)
        if (const auto across{innermost.find(edge->twin)}; across != innermost.end() && piece < across->second)
            link(m_lines.pieces, piece, &Piece::inward, across->second, &Piece::inward);

}

} // namespace Slic3r::Arachne3D

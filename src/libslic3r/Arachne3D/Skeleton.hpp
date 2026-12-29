///|/ Copyright (c) 2020 Ultimaker B.V.
///|/ CuraEngine is released under the terms of the AGPLv3 or higher.
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D_Skeleton_hpp_
#define slic3r_Arachne3D_Skeleton_hpp_

#include <cstddef>
#include <memory>
#include <vector>

#include "libslic3r/Arachne/SkeletalTrapezoidation.hpp"

namespace Slic3r::Arachne3D {

// A line beside a piece: the number of its piece, and the stretch of this piece, from its first end (0) to its
// second (1), on which the other one lies beside it.
struct Neighbour
{
    std::size_t piece{0};
    double      begin{0.};
    double      end{1.};
};

// One piece of a line: what joins two junctions on the two ribs of a quad of the skeleton. The pieces of one quad are
// side by side, piece k of it between k - 1 and k + 1.
struct Piece
{
    Point       from;
    Point       to;
    coord_t     from_width{0};
    coord_t     to_width{0};
    std::size_t inset{0};
    bool        odd{false};     // the single middle line of its place
    bool        no_quad{false}; // of the small rings at the local maxima: no neighbour is known
    // In a quad in which the number of lines changes: widths and places are between two beadings there.
    bool        transition{false};
    // Of width 0: where the walls end and the infill area begins. No line is printed there.
    bool        is_contour() const { return from_width == 0 && to_width == 0; }
    // The pieces beside this one: towards the outline of its own quad, and away from it. A middle line has an outline
    // on both sides: its 'inward' is the other one.
    std::vector<Neighbour> outward;
    std::vector<Neighbour> inward;
};

// The lines of Arachne, and the piece of every stretch between two of their junctions.
struct SkeletonLines
{
    // As SkeletalTrapezoidation::generateToolpaths() gives them.
    std::vector<Arachne::VariableWidthLines> toolpaths;
    // [inset][line][stretch]: the piece of the stretch from junction `stretch` to the next one.
    std::vector<std::vector<std::vector<std::size_t>>> pieces_of;
    std::vector<Piece> pieces;
};

// Arachne's skeleton, which remembers which piece of a line lies beside which.
class Skeleton : public Arachne::SkeletalTrapezoidation
{
public:
    // The parameters of SkeletalTrapezoidation.
    Skeleton(const Polygons &polys, const Arachne::BeadingStrategy &beading_strategy, double transitioning_angle,
        coord_t discretization_step_size, coord_t transition_filter_dist, coord_t allowed_filter_deviation,
        coord_t beading_propagation_transition_dist);

    // generateToolpaths() of the base class, with the pieces. Call it once, and not together with the other.
    // `neighbour_tolerance`: see link_by_geometry() in the source.
    SkeletonLines generate_lines(coord_t neighbour_tolerance, bool filter_outermost_central_edges = false);

private:
    // The base class names these, but keeps the names to itself.
    using edge_t             = Arachne::STHalfEdge;
    using node_t             = Arachne::STHalfEdgeNode;
    using Beading            = Arachne::BeadingStrategy::Beading;
    using BeadingPropagation = Arachne::SkeletalTrapezoidationJoint::BeadingPropagation;
    template<typename T> using ptr_vector_t = std::vector<std::shared_ptr<T>>;

    void generate_segments();
    void connect_junctions(ptr_vector_t<Arachne::LineJunctions> &edge_junctions);
    // addToolpathSegment() of the base class. Returns false if it added nothing.
    bool add_segment(const Arachne::ExtrusionJunction &from, const Arachne::ExtrusionJunction &to, std::size_t piece,
        bool is_odd, bool force_new_path, bool from_is_3way, bool to_is_3way);
    std::size_t add_piece(const Arachne::ExtrusionJunction &from, const Arachne::ExtrusionJunction &to, bool is_odd);

    const Arachne::BeadingStrategy &m_beading_strategy;
    SkeletonLines                   m_lines;
};

// Two pieces which lie side by side: each gets the other as a neighbour, over the stretch on which it lies beside it.
// `a_side` and `b_side`: the lists of the two which take them.
void link(std::vector<Piece> &pieces, std::size_t a, std::vector<Neighbour> Piece::*a_side, std::size_t b,
    std::vector<Neighbour> Piece::*b_side);

} // namespace Slic3r::Arachne3D

#endif // slic3r_Arachne3D_Skeleton_hpp_

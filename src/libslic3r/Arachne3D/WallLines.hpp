///|/ Copyright (c) 2020 Ultimaker B.V.
///|/ CuraEngine is released under the terms of the AGPLv3 or higher.
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D_WallLines_hpp_
#define slic3r_Arachne3D_WallLines_hpp_

#include <cstddef>
#include <cstdint>
#include <iterator>
#include <vector>

#include "Skeleton.hpp"
#include "libslic3r/Arachne/utils/ExtrusionJunction.hpp"
#include "libslic3r/Arachne/utils/ExtrusionLine.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r::Arachne3D {

// A junction which knows the pieces of the stretches before and after it in its line.
struct Junction : Arachne::ExtrusionJunction
{
    static constexpr std::size_t no_piece = std::size_t(-1);

    Junction(const Arachne::ExtrusionJunction &junction, const std::size_t before, const std::size_t after)
        : Arachne::ExtrusionJunction(junction), before(before), after(after)
    {
    }

    std::size_t before{no_piece};
    std::size_t after{no_piece};
};

// Arachne::ExtrusionLine with such junctions, as far as the stitching asks for it. Reversing keeps each stretch's
// piece with it.
struct Line
{
    std::size_t           inset_idx{0};
    bool                  is_odd{false};
    bool                  is_closed{false};
    std::vector<Junction> junctions;

    using iterator               = std::vector<Junction>::iterator;
    using const_iterator         = std::vector<Junction>::const_iterator;
    using const_reverse_iterator = std::vector<Junction>::const_reverse_iterator;

    std::size_t            size() const { return junctions.size(); }
    bool                   empty() const { return junctions.empty(); }
    const_iterator         begin() const { return junctions.begin(); }
    const_iterator         end() const { return junctions.end(); }
    iterator               begin() { return junctions.begin(); }
    iterator               end() { return junctions.end(); }
    const_reverse_iterator rbegin() const { return junctions.rbegin(); }
    const_reverse_iterator rend() const { return junctions.rend(); }
    const Junction        &front() const { return junctions.front(); }
    const Junction        &back() const { return junctions.back(); }
    Junction              &front() { return junctions.front(); }
    Junction              &back() { return junctions.back(); }
    const Junction        &operator[](const std::size_t index) const { return junctions[index]; }
    Junction              &operator[](const std::size_t index) { return junctions[index]; }

    // Append at the end, `pos`: the only place the stitching inserts at.
    void insert(const_iterator pos, const_iterator first, const_iterator last);
    void insert(const_iterator pos, const_reverse_iterator first, const_reverse_iterator last);
    void reverse();
    int64_t polylineLength() const;

    // The line without the pieces.
    Arachne::ExtrusionLine plain() const;

private:
    // The stretch which joins what was there with what was appended from `at` on has the piece of the latter.
    void joined_at(std::size_t at);
};

using Lines = std::vector<Line>;

// The finished walls of an outline: the lines of WallToolPaths::getToolPaths(), and what lies beside what.
struct WallLines
{
    // As WallToolPaths::getToolPaths() gives them.
    std::vector<Arachne::VariableWidthLines> toolpaths;
    // [inset][line]: the same lines before they were simplified, each stretch with its piece. Parallel to toolpaths.
    std::vector<Lines> raw;
    // The pieces and their neighbours. A neighbour is a piece of one of the raw lines, or one of width 0: there the
    // infill area begins.
    std::vector<Piece> pieces;
    // As WallToolPaths::getInnerContour().
    Polygons inner_contour;
};

// WallToolPaths::generate(), with the same parameters, keeping the pieces.
WallLines wall_lines(const Polygons &outline, coord_t bead_width_0, coord_t bead_width_x, std::size_t inset_count,
    coord_t wall_0_inset, coordf_t layer_height, const PrintObjectConfig &print_object_config,
    const PrintConfig &print_config, coord_t neighbour_tolerance);

} // namespace Slic3r::Arachne3D

#endif // slic3r_Arachne3D_WallLines_hpp_

///|/ Copyright (c) 2020 Ultimaker B.V.
///|/ CuraEngine is released under the terms of the AGPLv3 or higher.
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "WallLines.hpp"

#include <algorithm>
#include <cassert>
#include <limits>

#include "libslic3r/Arachne/BeadingStrategy/BeadingStrategyFactory.hpp"
#include "libslic3r/Arachne/WallToolPaths.hpp"
#include "libslic3r/Arachne/utils/PolylineStitcher.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Geometry.hpp"

// What is marked "Copy of" is taken from Arachne/WallToolPaths.cpp as of commit 082003274b, for lines which carry
// their pieces. Arachne itself is not edited. The test "Arachne 3D wall lines: the lines are those of WallToolPaths"
// notices when the two drift apart: then carry the change over, do not change the test.

// Free functions of WallToolPaths.cpp, which no header declares.
namespace Slic3r::Arachne {
void simplify(Polygons &thiss, const int64_t smallest_line_segment, const int64_t allowed_error_distance);
void fixSelfIntersections(const coord_t epsilon, Polygons &thiss);
void removeDegenerateVerts(Polygons &thiss);
void removeColinearEdges(Polygons &thiss, const double max_deviation_angle);
void removeSmallAreas(Polygons &thiss, const double min_area_size, const bool remove_holes);

// As for Arachne's own lines: only the middle lines may be turned round, and only lines of a kind are joined.
template<> bool PolylineStitcher<Arachne3D::Lines, Arachne3D::Line, Arachne3D::Junction>::canReverse(
    const PathsPointIndex<Arachne3D::Lines> &ppi)
{
    return (*ppi.polygons)[ppi.poly_idx].is_odd;
}
template<> bool PolylineStitcher<Arachne3D::Lines, Arachne3D::Line, Arachne3D::Junction>::canConnect(
    const Arachne3D::Line &a, const Arachne3D::Line &b)
{
    return a.is_odd == b.is_odd;
}
template<> bool PolylineStitcher<Arachne3D::Lines, Arachne3D::Line, Arachne3D::Junction>::isOdd(const Arachne3D::Line &line)
{
    return line.is_odd;
}
} // namespace Slic3r::Arachne

namespace Slic3r::Arachne3D {

void Line::insert(const const_iterator /* pos */, const const_iterator first, const const_iterator last)
{
    const std::size_t at{junctions.size()};
    junctions.insert(junctions.end(), first, last);
    joined_at(at);
}

void Line::insert(const const_iterator /* pos */, const const_reverse_iterator first, const const_reverse_iterator last)
{
    const std::size_t at{junctions.size()};
    junctions.insert(junctions.end(), first, last);
    for (std::size_t i = at; i < junctions.size(); ++i)
        std::swap(junctions[i].before, junctions[i].after);
    joined_at(at);
}

void Line::joined_at(const std::size_t at)
{
    // Where the two lines' junctions were one, the appended part begins with its second junction, whose stretch is
    // real. Else it begins with its first, and the stretch to it is new: of no piece.
    if (at > 0 && at < junctions.size())
        junctions[at - 1].after = junctions[at].before;
}

void Line::reverse()
{
    std::reverse(junctions.begin(), junctions.end());
    for (Junction &junction : junctions)
        std::swap(junction.before, junction.after);
}

// Copy of Arachne::ExtrusionLine::getLength().
int64_t Line::polylineLength() const
{
    if (junctions.empty())
        return 0;

    int64_t len  = 0;
    Point   prev = junctions.front().p;
    for (const Junction &next : junctions) {
        len += (next.p - prev).cast<int64_t>().norm();
        prev = next.p;
    }
    if (is_closed)
        len += (junctions.front().p - junctions.back().p).cast<int64_t>().norm();

    return len;
}

Arachne::ExtrusionLine Line::plain() const
{
    Arachne::ExtrusionLine line(inset_idx, is_odd, is_closed);
    line.junctions.reserve(junctions.size());
    for (const Junction &junction : junctions)
        line.junctions.push_back(junction);
    return line;
}

namespace {

Lines lines_with_junctions(const std::vector<Arachne::VariableWidthLines> &toolpaths,
    const std::vector<std::vector<std::vector<std::size_t>>> &pieces_of, const std::size_t inset)
{
    Lines lines;
    lines.reserve(toolpaths[inset].size());
    for (std::size_t i = 0; i < toolpaths[inset].size(); ++i) {
        const Arachne::ExtrusionLine   &from{toolpaths[inset][i]};
        const std::vector<std::size_t> &pieces{pieces_of[inset][i]};
        Line                            line;
        line.inset_idx = from.inset_idx;
        line.is_odd    = from.is_odd;
        line.is_closed = from.is_closed;
        line.junctions.reserve(from.junctions.size());
        for (std::size_t k = 0; k < from.junctions.size(); ++k)
            line.junctions.emplace_back(from.junctions[k], k > 0 ? pieces[k - 1] : Junction::no_piece,
                k + 1 < from.junctions.size() ? pieces[k] : Junction::no_piece);
        lines.push_back(std::move(line));
    }
    return lines;
}

// Copy of WallToolPaths::stitchToolPaths().
void stitch_lines(std::vector<Lines> &toolpaths, const coord_t bead_width_x)
{
    // In 0-width contours, junctions can cause up to 1-line-width gaps. Don't stitch more than 1 line width.
    const coord_t stitch_distance = bead_width_x - 1;

    for (std::size_t wall_idx = 0; wall_idx < toolpaths.size(); wall_idx++) {
        Lines &wall_lines = toolpaths[wall_idx];

        Lines stitched_polylines;
        Lines closed_polygons;
        Arachne::PolylineStitcher<Lines, Line, Junction>::stitch(wall_lines, stitched_polylines, closed_polygons, stitch_distance);
        wall_lines = stitched_polylines; // replace input toolpaths with stitched polylines

        for (Line &wall_polygon : closed_polygons) {
            if (wall_polygon.junctions.empty())
                continue;

            // PolylineStitcher, in some cases, produced closed extrusion (polygons),
            // but the endpoints differ by a small distance. So we reconnect them.
            if (wall_polygon.junctions.front().p != wall_polygon.junctions.back().p &&
                (wall_polygon.junctions.back().p - wall_polygon.junctions.front().p).cast<double>().norm() < stitch_distance) {
                Junction closing{wall_polygon.junctions.front()};
                closing.before = Junction::no_piece;
                closing.after  = Junction::no_piece;
                wall_polygon.junctions.push_back(closing);
            }
            wall_polygon.is_closed = true;
            wall_lines.push_back(std::move(wall_polygon)); // add stitched polygons to result
        }
    }
}

// Copy of shorterThan() of WallToolPaths.cpp.
bool shorter_than(const Line &shape, const coord_t check_length)
{
    const Junction *p0     = &shape.back();
    int64_t         length = 0;
    for (const Junction &p1 : shape) {
        length += (p0->p - p1.p).cast<int64_t>().norm();
        if (length >= check_length)
            return false;
        p0 = &p1;
    }
    return true;
}

// Copy of WallToolPaths::removeSmallLines().
void remove_small_lines(std::vector<Lines> &toolpaths)
{
    for (Lines &inset : toolpaths) {
        for (std::size_t line_idx = 0; line_idx < inset.size(); line_idx++) {
            Line   &line      = inset[line_idx];
            coord_t min_width = std::numeric_limits<coord_t>::max();
            for (const Junction &j : line)
                min_width = std::min(min_width, j.w);
            if (line.is_odd && !line.is_closed && shorter_than(line, min_width / 2)) { // remove line
                line = std::move(inset.back());
                inset.erase(--inset.end());
                line_idx--; // reconsider the current position
            }
        }
    }
}

// Copy of WallToolPaths::separateOutInnerContour().
Polygons separate_out_inner_contour(std::vector<Lines> &toolpaths)
{
    std::vector<Lines> actual_toolpaths;
    actual_toolpaths.reserve(toolpaths.size());
    Polygons inner_contour;
    for (const Lines &inset : toolpaths) {
        if (inset.empty())
            continue;
        bool is_contour = false;
        for (const Line &line : inset) {
            for (const Junction &j : line) {
                if (j.w == 0)
                    is_contour = true;
                else
                    is_contour = false;
                break;
            }
        }

        if (is_contour) {
            for (const Line &line : inset) {
                if (line.is_odd)
                    continue;            // odd lines don't contribute to the contour
                else if (line.is_closed) // sometimes an very small even polygonal wall is not stitched into a polygon
                    inner_contour.emplace_back(line.plain().toPolygon());
            }
        } else {
            actual_toolpaths.emplace_back(inset);
        }
    }
    if (!actual_toolpaths.empty())
        toolpaths = std::move(actual_toolpaths); // Filtered out the 0-width paths.
    else
        toolpaths.clear();

    // The even-odd rule makes outlines positive and holes negative, however the walls run round.
    return union_(inner_contour, ClipperLib::PolyFillType::pftEvenOdd);
}

// Neighbours of lines which were removed are removed: only pieces of a line which is kept, and those of width 0,
// stay in the lists.
void drop_dead_neighbours(WallLines &result)
{
    std::vector<char> kept(result.pieces.size(), 0);
    for (const Lines &inset : result.raw)
        for (const Line &line : inset)
            for (const Junction &junction : line.junctions)
                if (junction.after != Junction::no_piece)
                    kept[junction.after] = 1;
    for (std::size_t i = 0; i < result.pieces.size(); ++i)
        for (std::vector<Neighbour> *side : {&result.pieces[i].outward, &result.pieces[i].inward})
            side->erase(std::remove_if(side->begin(), side->end(),
                            [&](const Neighbour &neighbour) {
                                return !result.pieces[neighbour.piece].is_contour() &&
                                    (!kept[neighbour.piece] || !(kept[i] || result.pieces[i].is_contour()));
                            }),
                side->end());
}

} // namespace

// Copy of WallToolPaths::WallToolPaths() and WallToolPaths::generate().
WallLines wall_lines(const Polygons &outline, const coord_t bead_width_0, const coord_t bead_width_x,
    const std::size_t inset_count, const coord_t wall_0_inset, const coordf_t layer_height,
    const PrintObjectConfig &print_object_config, const PrintConfig &print_config, const coord_t neighbour_tolerance)
{
    WallLines result;
    // Without walls the infill area is the outline, as WallToolPaths::getInnerContour() says.
    if (inset_count < 1) {
        result.inner_contour = outline;
        return result;
    }

    const bool    print_thin_walls                 = Arachne::fill_outline_gaps;
    coord_t       min_feature_size                 = scaled<coord_t>(print_object_config.min_feature_size.value);
    coord_t       min_bead_width                   = scaled<coord_t>(print_object_config.min_bead_width.value);
    const double  small_area_length                = static_cast<double>(bead_width_0) / 2.;
    coord_t       wall_transition_filter_deviation = scaled<coord_t>(print_object_config.wall_transition_filter_deviation.value);
    coord_t       wall_transition_length           = scaled<coord_t>(print_object_config.wall_transition_length.value);

    assert(!print_config.nozzle_diameter.empty());
    const float min_nozzle_diameter =
        float(*std::min_element(print_config.nozzle_diameter.values.begin(), print_config.nozzle_diameter.values.end()));
    if (const auto &opt = print_object_config.min_feature_size; opt.percent)
        min_feature_size = scaled<coord_t>(opt.value * 0.01 * min_nozzle_diameter);
    if (const auto &opt = print_object_config.min_bead_width; opt.percent)
        min_bead_width = scaled<coord_t>(opt.value * 0.01 * min_nozzle_diameter);
    if (const auto &opt = print_object_config.wall_transition_filter_deviation; opt.percent)
        wall_transition_filter_deviation = scaled<coord_t>(opt.value * 0.01 * min_nozzle_diameter);
    if (const auto &opt = print_object_config.wall_transition_length; opt.percent)
        wall_transition_length = scaled<coord_t>(opt.value * 0.01 * min_nozzle_diameter);

    const coord_t     smallest_segment         = Arachne::meshfix_maximum_resolution;
    const coord_t     allowed_distance         = Arachne::meshfix_maximum_deviation;
    const coord_t     epsilon_offset           = (allowed_distance / 2) - 1;
    const double      transitioning_angle      = Geometry::deg2rad(print_object_config.wall_transition_angle.value);
    constexpr coord_t discretization_step_size = scaled<coord_t>(0.8);

    // Simplify outline for boost::voronoi consumption. Absolutely no self intersections or near-self intersections allowed.
    Polygons prepared_outline = offset(offset(offset(outline, -epsilon_offset), epsilon_offset * 2), -epsilon_offset);
    Arachne::simplify(prepared_outline, smallest_segment, allowed_distance);
    Arachne::fixSelfIntersections(epsilon_offset, prepared_outline);
    Arachne::removeDegenerateVerts(prepared_outline);
    Arachne::removeColinearEdges(prepared_outline, 0.005);
    // Removing collinear edges may introduce self intersections, so we need to fix them again
    Arachne::fixSelfIntersections(epsilon_offset, prepared_outline);
    Arachne::removeDegenerateVerts(prepared_outline);
    Arachne::removeSmallAreas(prepared_outline, small_area_length * small_area_length, false);
    prepared_outline = union_(prepared_outline);

    if (area(prepared_outline) <= 0)
        return result;

    const float external_perimeter_extrusion_width =
        Flow::rounded_rectangle_extrusion_width_from_spacing(unscale<float>(bead_width_0), float(layer_height));
    const float perimeter_extrusion_width =
        Flow::rounded_rectangle_extrusion_width_from_spacing(unscale<float>(bead_width_x), float(layer_height));

    // For an uneven nr. of lines: When to split the middle wall into two.
    const double wall_split_middle_threshold =
        std::clamp(2. * unscaled<double>(min_bead_width) / external_perimeter_extrusion_width - 1., 0.01, 0.99);
    // For an even nr. of lines: When to add a new middle in between the innermost two walls.
    const double wall_add_middle_threshold =
        std::clamp(unscaled<double>(min_bead_width) / perimeter_extrusion_width, 0.01, 0.99);

    const int    wall_distribution_count = print_object_config.wall_distribution_count.value;
    const size_t max_bead_count =
        (inset_count < std::numeric_limits<coord_t>::max() / 2) ? 2 * inset_count : std::numeric_limits<coord_t>::max();
    const auto beading_strat = Arachne::BeadingStrategyFactory::makeStrategy(bead_width_0, bead_width_x,
        wall_transition_length, transitioning_angle, print_thin_walls, min_bead_width, min_feature_size,
        wall_split_middle_threshold, wall_add_middle_threshold, max_bead_count, wall_0_inset, wall_distribution_count);
    const coord_t transition_filter_dist   = scaled<coord_t>(100.f);
    const coord_t allowed_filter_deviation = wall_transition_filter_deviation;
    Skeleton      wall_maker(prepared_outline, *beading_strat, beading_strat->getTransitioningAngle(),
             discretization_step_size, transition_filter_dist, allowed_filter_deviation, wall_transition_length);
    SkeletonLines skeleton_lines{wall_maker.generate_lines(neighbour_tolerance)};
    result.pieces = std::move(skeleton_lines.pieces);

    std::vector<Lines> lines;
    lines.reserve(skeleton_lines.toolpaths.size());
    for (std::size_t inset = 0; inset < skeleton_lines.toolpaths.size(); ++inset)
        lines.push_back(lines_with_junctions(skeleton_lines.toolpaths, skeleton_lines.pieces_of, inset));

    stitch_lines(lines, bead_width_x);

    remove_small_lines(lines);

    result.inner_contour = separate_out_inner_contour(lines);

    // Copy of WallToolPaths::simplifyToolPaths(), on the lines without their pieces.
    result.toolpaths.reserve(lines.size());
    for (const Lines &inset : lines) {
        Arachne::VariableWidthLines &simplified{result.toolpaths.emplace_back()};
        simplified.reserve(inset.size());
        for (const Line &line : inset) {
            const int64_t maximum_resolution               = Arachne::meshfix_maximum_resolution;
            const int64_t maximum_deviation                = Arachne::meshfix_maximum_deviation;
            const int64_t maximum_extrusion_area_deviation = Arachne::meshfix_maximum_extrusion_area_deviation;
            simplified.push_back(line.plain());
            simplified.back().simplify(maximum_resolution * maximum_resolution, maximum_deviation * maximum_deviation,
                maximum_extrusion_area_deviation);
        }
    }

    // WallToolPaths::removeEmptyToolPaths(), on both.
    std::size_t kept{0};
    for (std::size_t inset = 0; inset < lines.size(); ++inset) {
        if (result.toolpaths[inset].empty())
            continue;
        if (kept != inset) {
            result.toolpaths[kept] = std::move(result.toolpaths[inset]);
            lines[kept]            = std::move(lines[inset]);
        }
        ++kept;
    }
    result.toolpaths.resize(kept);
    lines.resize(kept);
    result.raw = std::move(lines);

    drop_dead_neighbours(result);
    return result;
}

} // namespace Slic3r::Arachne3D

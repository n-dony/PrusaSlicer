///|/ Copyright (c) Prusa Research 2016 - 2023 Vojtěch Bubník @bubnikv, Pavel Mikuš @Godrak, Lukáš Hejl @hejllukas, Lukáš Matěna @lukasmatena
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Walls.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <map>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r::Arachne3D {
namespace {

// Append the lines of a run behind those there are: their pieces get new numbers, their walls count `shift` more.
void append_run(Walls &walls, WallLines &&run, const std::size_t shift, const int number)
{
    const std::size_t offset{walls.pieces.size()};
    for (Piece &piece : run.pieces) {
        piece.inset += shift;
        for (std::vector<Neighbour> *side : {&piece.outward, &piece.inward})
            for (Neighbour &neighbour : *side)
                neighbour.piece += offset;
        walls.pieces.push_back(std::move(piece));
        walls.run_of_piece.push_back(number);
    }
    for (std::size_t inset = 0; inset < run.toolpaths.size(); ++inset) {
        for (Arachne::ExtrusionLine &line : run.toolpaths[inset])
            line.inset_idx += shift;
        for (Line &line : run.raw[inset]) {
            line.inset_idx += shift;
            for (Junction &junction : line.junctions) {
                if (junction.before != Junction::no_piece)
                    junction.before += offset;
                if (junction.after != Junction::no_piece)
                    junction.after += offset;
            }
        }
        walls.toolpaths.push_back(std::move(run.toolpaths[inset]));
        walls.raw.push_back(std::move(run.raw[inset]));
        walls.run_of_inset.push_back(number);
    }
}

double length_of(const Piece &piece) { return (piece.to - piece.from).cast<double>().norm(); }

double width_at(const Piece &piece, const double along)
{
    return double(piece.from_width) * (1. - along) + double(piece.to_width) * along;
}

Point point_at(const Piece &piece, const double along)
{
    return (piece.from.cast<double>() * (1. - along) + piece.to.cast<double>() * along).cast<coord_t>();
}

double along_of(const Piece &piece, const Point &point)
{
    const Vec2d  along{(piece.to - piece.from).cast<double>()};
    const double length2{along.squaredNorm()};
    return length2 > 0. ? std::clamp((point - piece.from).cast<double>().dot(along) / length2, 0., 1.) : 0.;
}

// Pieces and their segments, to find the nearest one of them.
struct Nearest
{
    std::vector<std::size_t>             numbers;
    // Doubles: see link_by_geometry() in Skeleton.cpp.
    AABBTreeLines::LinesDistancer<Linef> distancer;

    Nearest(const std::vector<Piece> &pieces, std::vector<std::size_t> of) : numbers(std::move(of))
    {
        std::vector<Linef> lines;
        lines.reserve(numbers.size());
        for (const std::size_t number : numbers)
            lines.emplace_back(pieces[number].from.cast<double>(), pieces[number].to.cast<double>());
        distancer = AABBTreeLines::LinesDistancer<Linef>{std::move(lines)};
    }

    // The nearest of them to the point: its number, the distance and the place on it.
    std::tuple<std::size_t, double, Point> nearest(const Point &point) const
    {
        const auto [distance, index, place] = distancer.distance_from_lines_extra<false>(point.cast<double>());
        return {numbers[index], distance, place.cast<coord_t>()};
    }
};

// Cut the covered stretches out of the neighbours of width 0 of `number`: there a line was found instead of the
// infill area.
void uncover_contour(std::vector<Piece> &pieces, const std::size_t number,
    std::vector<std::pair<double, double>> covered)
{
    std::sort(covered.begin(), covered.end());
    std::vector<Neighbour> kept;
    std::vector<std::size_t> gone;
    for (const Neighbour &neighbour : pieces[number].inward) {
        if (!pieces[neighbour.piece].is_contour()) {
            kept.push_back(neighbour);
            continue;
        }
        double at{neighbour.begin};
        bool   left{false};
        for (const auto &[begin, end] : covered) {
            if (end <= at || begin >= neighbour.end)
                continue;
            if (begin - at > 0.02) {
                kept.push_back({neighbour.piece, at, begin});
                left = true;
            }
            at = std::max(at, end);
        }
        if (neighbour.end - at > 0.02) {
            kept.push_back({neighbour.piece, at, neighbour.end});
            left = true;
        }
        if (!left)
            gone.push_back(neighbour.piece);
    }
    pieces[number].inward = std::move(kept);
    for (const std::size_t contour : gone)
        for (std::vector<Neighbour> *side : {&pieces[contour].outward, &pieces[contour].inward})
            side->erase(std::remove_if(side->begin(), side->end(),
                            [number](const Neighbour &neighbour) { return neighbour.piece == number; }),
                side->end());
}

// Between the last line of the outer run and the first of the inner one: a piece has another one beside it where the
// nearest point across is half of both widths away, seen from either of the two, and no top surface lies between.
void link_runs(Walls &walls, const double tolerance)
{
    std::vector<char> used(walls.pieces.size(), 0);
    std::size_t       last_of_outer{0}, first_of_inner{std::size_t(-1)};
    for (const Lines &inset : walls.raw)
        for (const Line &line : inset)
            for (const Junction &junction : line.junctions)
                if (junction.after != Junction::no_piece) {
                    used[junction.after] = 1;
                    const Piece &piece{walls.pieces[junction.after]};
                    if (walls.run_of_piece[junction.after] == 0)
                        last_of_outer = std::max(last_of_outer, piece.inset);
                    else
                        first_of_inner = std::min(first_of_inner, piece.inset);
                }

    std::vector<std::size_t> outer, inner;
    for (std::size_t i = 0; i < walls.pieces.size(); ++i) {
        const Piece &piece{walls.pieces[i]};
        if (!used[i] || piece.is_contour() || piece.from == piece.to)
            continue;
        if (walls.run_of_piece[i] == 0 && piece.inset == last_of_outer)
            outer.push_back(i);
        else if (walls.run_of_piece[i] == 1 && piece.inset == first_of_inner)
            inner.push_back(i);
    }
    if (outer.empty() || inner.empty())
        return;

    const Nearest outer_beside{walls.pieces, outer}, inner_beside{walls.pieces, inner};
    const double reach{scaled<double>(tolerance)};
    const double step{scaled<double>(0.1)};

    for (const std::size_t a : outer) {
        const Piece &piece{walls.pieces[a]};
        const int    samples{std::max(3, int(std::ceil(length_of(piece) / step)))};
        // For each piece of the inner run: the stretches of the two which are beside each other.
        struct Stretches
        {
            std::vector<std::pair<double, double>> here;
            double there_begin{1.}, there_end{0.};
        };
        std::map<std::size_t, Stretches> found;
        for (int k = 0; k < samples; ++k) {
            const double begin{double(k) / samples}, end{double(k + 1) / samples};
            const double along{0.5 * (begin + end)};
            const Point  point{point_at(piece, along)};
            const auto [b, distance, place] = inner_beside.nearest(point);
            const Piece &other{walls.pieces[b]};
            const double there{along_of(other, place)};
            if (std::abs(distance - 0.5 * (width_at(piece, along) + width_at(other, there))) > reach)
                continue;
            const auto [back, back_distance, back_place] = outer_beside.nearest(place);
            if ((back_place - point).cast<double>().norm() > std::max(reach, length_of(piece) / samples))
                continue;
            const Point between{(point + place) / 2};
            if (std::any_of(walls.top.begin(), walls.top.end(),
                    [&between](const ExPolygon &top) { return top.contains(between); }))
                continue;
            Stretches &stretches{found[b]};
            if (!stretches.here.empty() && stretches.here.back().second >= begin - EPSILON)
                stretches.here.back().second = end;
            else
                stretches.here.emplace_back(begin, end);
            const double half{length_of(other) > 0. ? 0.5 * length_of(piece) / samples / length_of(other) : 0.5};
            stretches.there_begin = std::min(stretches.there_begin, std::max(0., there - half));
            stretches.there_end   = std::max(stretches.there_end, std::min(1., there + half));
        }
        std::vector<std::pair<double, double>> covered;
        for (const auto &[b, stretches] : found) {
            for (const auto &[begin, end] : stretches.here) {
                walls.pieces[a].inward.push_back({b, begin, end});
                covered.emplace_back(begin, end);
            }
            walls.pieces[b].outward.push_back({a, stretches.there_begin, stretches.there_end});
        }
        if (!covered.empty())
            uncover_contour(walls.pieces, a, std::move(covered));
    }
}

} // namespace

Walls walls_of_surface(const PerimeterGenerator::Parameters &params, const Surface &surface,
    const ExPolygons *lower_slices, const ExPolygons *upper_slices, const double neighbour_tolerance)
{
    Walls walls;

    // Copy of the first part of PerimeterGenerator::process_arachne(), with wall_lines() for WallToolPaths.
    const coord_t perimeter_width        = params.perimeter_flow.scaled_width();
    const coord_t perimeter_spacing      = params.perimeter_flow.scaled_spacing();
    const coord_t ext_perimeter_width    = params.ext_perimeter_flow.scaled_width();
    const coord_t ext_perimeter_spacing  = params.ext_perimeter_flow.scaled_spacing();

    int loop_number = params.config.perimeters + surface.extra_perimeters - 1; // 0-indexed loops
    if (loop_number > 0 && ((params.config.top_one_perimeter_type == TopOnePerimeterType::TopmostOnly && upper_slices == nullptr) || (params.config.only_one_perimeter_first_layer && params.layer_id == 0)))
        loop_number = 0;

    const int inner_loop_number = (params.config.top_one_perimeter_type == TopOnePerimeterType::TopSurfaces && upper_slices != nullptr) ? loop_number - 1 : -1;

    if (params.config.top_one_perimeter_type == TopOnePerimeterType::TopSurfaces)
        loop_number = 0;

    const ExPolygons last = offset_ex(surface.expolygon.simplify_p(params.scaled_resolution), - float(ext_perimeter_width / 2. - ext_perimeter_spacing / 2.));
    const Polygons   last_p = to_polygons(last);

    const auto lines = [&params, perimeter_spacing, neighbour_tolerance](const Polygons &outline,
                           const coord_t first_spacing, const int insets) {
        return wall_lines(outline, first_spacing, perimeter_spacing, std::size_t(std::max(insets, 0)), 0,
            params.layer_height, params.object_config, params.print_config, scaled<coord_t>(neighbour_tolerance));
    };

    WallLines first{lines(last_p, ext_perimeter_spacing, loop_number + 1)};
    walls.infill_contour = union_ex(first.inner_contour);

    if (inner_loop_number < 0) {
        append_run(walls, std::move(first), 0, 0);
        return walls;
    }

    assert(upper_slices != nullptr);

    BoundingBox infill_contour_bbox = get_extents(walls.infill_contour);
    infill_contour_bbox.offset(SCALED_EPSILON);

    const Polygons upper_slices_clipped = ClipperUtils::clip_clipper_polygons_with_subject_bbox(*upper_slices, infill_contour_bbox);
    ExPolygons     top_expolygons       = diff_ex(walls.infill_contour, upper_slices_clipped);

    if (top_expolygons.empty()) {
        // No top surface: one run with all the walls, so one skeleton holds all lines.
        WallLines all{lines(last_p, ext_perimeter_spacing, inner_loop_number + 2)};
        walls.infill_contour = union_ex(all.inner_contour);
        append_run(walls, std::move(all), 0, 0);
        return walls;
    }

    if (lower_slices != nullptr) {
        const float      bridge_offset          = float(std::max<coord_t>(ext_perimeter_spacing, perimeter_width));
        const Polygons   lower_slices_clipped   = ClipperUtils::clip_clipper_polygons_with_subject_bbox(*lower_slices, infill_contour_bbox);
        const ExPolygons current_slices_bridges = offset_ex(diff_ex(top_expolygons, lower_slices_clipped), bridge_offset);

        // Remove bridges from top surface polygons.
        top_expolygons = diff_ex(top_expolygons, current_slices_bridges);
    }

    // Filter out areas that are too thin and expand top surface polygons a bit to hide the wall line.
    const float top_surface_min_width = std::max<float>(float(ext_perimeter_spacing) / 4.f + scaled<float>(0.00001), float(perimeter_width) / 4.f);
    top_expolygons = offset2_ex(top_expolygons, -top_surface_min_width, top_surface_min_width + float(perimeter_width));

    const ExPolygons not_top_expolygons = diff_ex(walls.infill_contour, top_expolygons);
    top_expolygons                      = intersection_ex(top_expolygons, walls.infill_contour);

    append_run(walls, std::move(first), 0, 0);

    const Polygons not_top_polygons = to_polygons(not_top_expolygons);
    WallLines      inner{lines(not_top_polygons, perimeter_spacing, inner_loop_number + 1)};
    const Polygons inner_contour{inner.inner_contour};
    // The walls of the inner run count from where those of the outer one end.
    append_run(walls, std::move(inner), walls.toolpaths.empty() ? 0 : 1, 1);

    walls.top            = top_expolygons;
    walls.infill_contour = union_ex(top_expolygons, inner_contour);
    link_runs(walls, neighbour_tolerance);
    return walls;
}

} // namespace Slic3r::Arachne3D

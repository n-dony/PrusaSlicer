///|/ Copyright (c) Prusa Research 2016 - 2023 Vojtěch Bubník @bubnikv, Pavel Mikuš @Godrak, Lukáš Hejl @hejllukas, Lukáš Matěna @lukasmatena
///|/ Copyright (c) SuperSlicer 2023 Remi Durand @supermerill
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Generator.hpp"

#include <ankerl/unordered_dense.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <tuple>
#include <vector>

#include "LaneTable.hpp"
#include "Walls.hpp"
#include "libslic3r/Arachne/PerimeterOrder.hpp"
#include "libslic3r/Arachne/utils/ExtrusionJunction.hpp"
#include "libslic3r/Arachne/utils/ExtrusionLine.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Feature/FuzzySkin/FuzzySkin.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/ShortestPath.hpp"
#include "libslic3r/Surface.hpp"
#include "clipper/clipper_z.hpp"
#include "libslic3r/libslic3r.h"

// What is marked "Copy of" is taken from PerimeterGenerator.cpp as of commit 082003274b: that file is not edited. The
// tests "Arachne 3D perimeters: those of Arachne" notice when the two drift apart: then carry the change over, do not
// change the tests.

namespace Slic3r {

// Of PerimeterGenerator.cpp, which no header declares.
std::tuple<std::vector<ExtrusionPaths>, Polygons> generate_extra_perimeters_over_overhangs(ExPolygons infill_area,
    const Polygons &lower_slices_polygons, int perimeter_count, const Flow &overhang_flow, double scaled_resolution,
    const PrintObjectConfig &object_config, const PrintConfig &print_config);

namespace Arachne3D {
namespace {

// Copy of clip_extrusion().
ClipperLib_Z::Paths clip_extrusion(const ClipperLib_Z::Path &subject, const ClipperLib_Z::Paths &clip, ClipperLib_Z::ClipType clipType)
{
    ClipperLib_Z::Clipper clipper;
    clipper.ZFillFunction([](const ClipperLib_Z::IntPoint &e1bot, const ClipperLib_Z::IntPoint &e1top, const ClipperLib_Z::IntPoint &e2bot,
                             const ClipperLib_Z::IntPoint &e2top, ClipperLib_Z::IntPoint &pt) {
        // The clipping contour may be simplified by clipping it with a bounding box of "subject" path.
        // The clipping function used may produce self intersections outside of the "subject" bounding box. Such self intersections are 
        // harmless to the result of the clipping operation,
        // Both ends of each edge belong to the same source: Either they are from subject or from clipping path.
        assert(e1bot.z() >= 0 && e1top.z() >= 0);
        assert(e2bot.z() >= 0 && e2top.z() >= 0);
        assert((e1bot.z() == 0) == (e1top.z() == 0));
        assert((e2bot.z() == 0) == (e2top.z() == 0));

        // Start & end points of the clipped polyline (extrusion path with a non-zero width).
        ClipperLib_Z::IntPoint start = e1bot;
        ClipperLib_Z::IntPoint end   = e1top;
        if (start.z() <= 0 && end.z() <= 0) {
            start = e2bot;
            end   = e2top;
        }

        if (start.z() <= 0 && end.z() <= 0) {
            // Self intersection on the source contour.
            assert(start.z() == 0 && end.z() == 0);
            pt.z() = 0;
        } else {
            // Interpolate extrusion line width.
            assert(start.z() > 0 && end.z() > 0);

            double length_sqr = (end - start).cast<double>().squaredNorm();
            double dist_sqr   = (pt - start).cast<double>().squaredNorm();
            double t          = std::sqrt(dist_sqr / length_sqr);

            pt.z() = start.z() + coord_t((end.z() - start.z()) * t);
        }
    });

    clipper.AddPath(subject, ClipperLib_Z::ptSubject, false);
    clipper.AddPaths(clip, ClipperLib_Z::ptClip, true);

    ClipperLib_Z::Paths    clipped_paths;
    {
        ClipperLib_Z::PolyTree clipped_polytree;
        clipper.Execute(clipType, clipped_polytree, ClipperLib_Z::pftNonZero, ClipperLib_Z::pftNonZero);
        ClipperLib_Z::PolyTreeToPaths(std::move(clipped_polytree), clipped_paths);
    }

    // Clipped path could contain vertices from the clip with a Z coordinate equal to zero.
    // For those vertices, we must assign value based on the subject.
    // This happens only in sporadic cases.
    for (ClipperLib_Z::Path &path : clipped_paths)
        for (ClipperLib_Z::IntPoint &c_pt : path)
            if (c_pt.z() == 0) {
                // Now we must find the corresponding line on with this point is located and compute line width (Z coordinate).
                if (subject.size() <= 2)
                    continue;

                const Point pt(c_pt.x(), c_pt.y());
                Point       projected_pt_min;
                auto        it_min       = subject.begin();
                auto        dist_sqr_min = std::numeric_limits<double>::max();
                Point       prev(subject.front().x(), subject.front().y());
                for (auto it = std::next(subject.begin()); it != subject.end(); ++it) {
                    Point curr(it->x(), it->y());
                    Point projected_pt;
                    if (double dist_sqr = line_alg::distance_to_squared(::Slic3r::Line(prev, curr), pt, &projected_pt); dist_sqr < dist_sqr_min) {
                        dist_sqr_min     = dist_sqr;
                        projected_pt_min = projected_pt;
                        it_min           = std::prev(it);
                    }
                    prev = curr;
                }

                assert(dist_sqr_min <= SCALED_EPSILON);
                assert(std::next(it_min) != subject.end());

                const Point  pt_a(it_min->x(), it_min->y());
                const Point  pt_b(std::next(it_min)->x(), std::next(it_min)->y());
                const double line_len = (pt_b - pt_a).cast<double>().norm();
                const double dist     = (projected_pt_min - pt_a).cast<double>().norm();
                c_pt.z()              = coord_t(double(it_min->z()) + (dist / line_len) * double(std::next(it_min)->z() - it_min->z()));
            }

    assert([&clipped_paths = std::as_const(clipped_paths)]() -> bool {
        for (const ClipperLib_Z::Path &path : clipped_paths)
            for (const ClipperLib_Z::IntPoint &pt : path)
                if (pt.z() <= 0)
                    return false;
        return true;
    }());

    return clipped_paths;
}

// Copy of traverse_extrusions().
ExtrusionEntityCollection traverse_extrusions(const PerimeterGenerator::Parameters &params, const Polygons &lower_slices_polygons_cache, Arachne::PerimeterOrder::PerimeterExtrusions &pg_extrusions)
{
    using namespace Slic3r::Feature::FuzzySkin;

    ExtrusionEntityCollection extrusion_coll;
    for (Arachne::PerimeterOrder::PerimeterExtrusion &pg_extrusion : pg_extrusions) {
        Arachne::ExtrusionLine extrusion = pg_extrusion.extrusion;
        if (extrusion.empty())
            continue;

        const bool    is_external = extrusion.inset_idx == 0;
        ExtrusionRole role_normal = is_external ? ExtrusionRole::ExternalPerimeter : ExtrusionRole::Perimeter;
        if (extrusion.inset_idx == 1)
            role_normal = ExtrusionRole::FirstInternalPerimeter;
        else if (extrusion.inset_idx >= 2)
            role_normal = ExtrusionRole::SecondInternalPerimeter;
        ExtrusionRole role_overhang = role_normal | ExtrusionRoleModifier::Bridge;

        // Apply fuzzy skin if it is enabled for at least some part of the ExtrusionLine.
        extrusion = apply_fuzzy_skin(extrusion, params.config, params.perimeter_regions, params.layer_id, pg_extrusion.extrusion.inset_idx, !pg_extrusion.extrusion.is_closed || pg_extrusion.is_contour());

        ExtrusionPaths paths;
        // detect overhanging/bridging perimeters
        if (params.config.overhangs && params.layer_id > params.object_config.raft_layers
            && ! ((params.object_config.support_material || params.object_config.support_material_enforce_layers > 0) &&
                 params.object_config.support_material_contact_distance.value == 0)) {

            ClipperLib_Z::Path extrusion_path;
            extrusion_path.reserve(extrusion.size());
            BoundingBox extrusion_path_bbox;
            for (const Arachne::ExtrusionJunction &ej : extrusion.junctions) {
                extrusion_path.emplace_back(ej.p.x(), ej.p.y(), ej.w);
                extrusion_path_bbox.merge(Point{ej.p.x(), ej.p.y()});
            }

            ClipperLib_Z::Paths lower_slices_paths;
            lower_slices_paths.reserve(lower_slices_polygons_cache.size());
            {
                Points clipped;
                extrusion_path_bbox.offset(SCALED_EPSILON);
                for (const Polygon &poly : lower_slices_polygons_cache) {
                    clipped.clear();
                    ClipperUtils::clip_clipper_polygon_with_subject_bbox(poly.points, extrusion_path_bbox, clipped);
                    if (! clipped.empty()) {
                        lower_slices_paths.emplace_back();
                        ClipperLib_Z::Path &out = lower_slices_paths.back();
                        out.reserve(clipped.size());
                        for (const Point &pt : clipped)
                            out.emplace_back(pt.x(), pt.y(), 0);
                    }
                }
            }

            // get non-overhang paths by intersecting this loop with the grown lower slices
            extrusion_paths_append(paths, clip_extrusion(extrusion_path, lower_slices_paths, ClipperLib_Z::ctIntersection), role_normal,
                                   params.perimeter_flow_at_depth(extrusion.inset_idx), extrusion.inset_idx, params.config.perimeter_taper_mean_width);

            // get overhang paths by checking what parts of this loop fall
            // outside the grown lower slices (thus where the distance between
            // the loop centerline and original lower slices is >= half nozzle diameter
            extrusion_paths_append(paths, clip_extrusion(extrusion_path, lower_slices_paths, ClipperLib_Z::ctDifference), role_overhang,
                                   params.overhang_flow, extrusion.inset_idx, params.config.perimeter_taper_mean_width);

            // Reapply the nearest point search for starting point.
            // We allow polyline reversal because Clipper may have randomly reversed polylines during clipping.
            // Arachne sometimes creates extrusion with zero-length (just two same endpoints);
            if (!paths.empty()) {
                Point start_point = paths.front().first_point();
                if (!extrusion.is_closed) {
                    // Especially for open extrusion, we need to select a starting point that is at the start
                    // or the end of the extrusions to make one continuous line. Also, we prefer a non-overhang
                    // starting point.
                    struct PointInfo
                    {
                        size_t occurrence  = 0;
                        bool   is_overhang = false;
                    };
                    ankerl::unordered_dense::map<Point, PointInfo, PointHash> point_occurrence;
                    for (const ExtrusionPath &path : paths) {
                        ++point_occurrence[path.polyline.first_point()].occurrence;
                        ++point_occurrence[path.polyline.last_point()].occurrence;
                        if (path.role().is_bridge()) {
                            point_occurrence[path.polyline.first_point()].is_overhang = true;
                            point_occurrence[path.polyline.last_point()].is_overhang  = true;
                        }
                    }

                    // Prefer non-overhang point as a starting point.
                    for (const std::pair<Point, PointInfo> &pt : point_occurrence)
                        if (pt.second.occurrence == 1) {
                            start_point = pt.first;
                            if (!pt.second.is_overhang) {
                                start_point = pt.first;
                                break;
                            }
                        }
                }

                chain_and_reorder_extrusion_paths(paths, &start_point);
            }
        } else {
            extrusion_paths_append(paths, extrusion, role_normal, params.perimeter_flow_at_depth(extrusion.inset_idx), extrusion.inset_idx, params.config.perimeter_taper_mean_width);
        }

        // Append paths to collection.
        if (!paths.empty()) {
            if (extrusion.is_closed) {
                ExtrusionLoop extrusion_loop(std::move(paths));
                // Restore the orientation of the extrusion loop.
                if (pg_extrusion.is_contour() == extrusion_loop.is_clockwise())
                    extrusion_loop.reverse_loop();

                for (auto it = std::next(extrusion_loop.paths.begin()); it != extrusion_loop.paths.end(); ++it) {
                    assert(it->polyline.points.size() >= 2);
                    assert(std::prev(it)->polyline.last_point() == it->polyline.first_point());
                }
                assert(extrusion_loop.paths.front().first_point() == extrusion_loop.paths.back().last_point());

                extrusion_coll.append(std::move(extrusion_loop));
            } else {
                // Because we are processing one ExtrusionLine all ExtrusionPaths should form one connected path.
                // But there is possibility that due to numerical issue there is poss
                assert([&paths = std::as_const(paths)]() -> bool {
                    for (auto it = std::next(paths.begin()); it != paths.end(); ++it)
                        if (std::prev(it)->polyline.last_point() != it->polyline.first_point())
                            return false;
                    return true;
                }());
                ExtrusionMultiPath multi_path;
                multi_path.paths.emplace_back(std::move(paths.front()));

                for (auto it_path = std::next(paths.begin()); it_path != paths.end(); ++it_path) {
                    if (multi_path.paths.back().last_point() != it_path->first_point()) {
                        extrusion_coll.append(ExtrusionMultiPath(std::move(multi_path)));
                        multi_path = ExtrusionMultiPath();
                    }
                    multi_path.paths.emplace_back(std::move(*it_path));
                }

                extrusion_coll.append(ExtrusionMultiPath(std::move(multi_path)));
            }
        }
    }

    return extrusion_coll;
}

} // namespace

void process_arachne_3d(const PerimeterGenerator::Parameters &params, const Surface &surface,
    const ExPolygons *lower_slices, const ExPolygons *upper_slices, Polygons &lower_slices_polygons_cache,
    ExtrusionEntityCollection &out_loops, ExtrusionEntityCollection &out_gap_fill, ExPolygons &out_fill_expolygons,
    LaneTable *lane_table)
{
    // The first layer of an object is printed as Arachne prints it (spec 9.7).
    if (params.layer_id <= params.object_config.raft_layers) {
        PerimeterGenerator::process_arachne(params, surface, lower_slices, upper_slices, lower_slices_polygons_cache,
            out_loops, out_gap_fill, out_fill_expolygons);
        return;
    }

    // The steps of PerimeterGenerator::process_arachne(), with the lines of wall_lines().
    const coord_t perimeter_spacing      = params.perimeter_flow.scaled_spacing();
    const coord_t ext_perimeter_spacing  = params.ext_perimeter_flow.scaled_spacing();
    const coord_t ext_perimeter_spacing2 = scaled<coord_t>(0.5f * (params.ext_perimeter_flow.spacing() + params.perimeter_flow.spacing()));
    const coord_t solid_infill_spacing   = params.solid_infill_flow.scaled_spacing();

    // prepare grown lower layer slices for overhang detection
    if (params.config.overhangs && lower_slices != nullptr && lower_slices_polygons_cache.empty()) {
        // We consider overhang any part where the entire nozzle diameter is not supported by the
        // lower layer, so we take lower slices and offset them by half the nozzle diameter used
        // in the current layer
        double nozzle_diameter = params.print_config.nozzle_diameter.get_at(params.config.perimeter_extruder-1);
        lower_slices_polygons_cache = offset(*lower_slices, float(scale_(+nozzle_diameter/2)));
    }

    Walls walls = walls_of_surface(params, surface, lower_slices, upper_slices, params.config.arachne_3d_neighbour_tolerance.value);
    if (lane_table != nullptr) {
        const double spacing = params.config.arachne_3d_station_spacing.value;
        lane_table->add(walls, {spacing > 0. ? spacing :
            params.print_config.nozzle_diameter.get_at(params.config.perimeter_extruder.value - 1), lower_slices});
    }
    Arachne::Perimeters &perimeters     = walls.toolpaths;
    ExPolygons          &infill_contour = walls.infill_contour;
    const int            loop_number    = int(perimeters.size()) - 1;

    Arachne::PerimeterOrder::PerimeterExtrusions ordered_extrusions = Arachne::PerimeterOrder::ordered_perimeter_extrusions(
        perimeters, params.config.external_perimeters_first, params.config.first_internal_perimeter_last,
        params.config.reverse_internal_perimeters, params.config.reverse_internal_perimeters_at);

    ExtrusionEntityCollection extrusion_coll = traverse_extrusions(params, lower_slices_polygons_cache, ordered_extrusions);
    // Copy of the rest of process_arachne().
    // Two-pass bridge: duplicate bridge perimeter paths for Arachne mode.
    // Same logic as classic mode (lines 1596-1672), extended to handle ExtrusionMultiPath (open extrusions).
    if (params.two_pass_perimeters && two_pass_has_perims(params.object_config.two_pass_bridge_scope.value) &&
        two_pass_height_allowed(params.print_config, params.config.perimeter_extruder.value, params.layer_height)) {
        const coord_t anchor_len = scale_(params.config.bridge_anchor_length.value);
        std::vector<ExtrusionPath> pre_pass_paths;
        for (ExtrusionEntity *entity : extrusion_coll.entities) {
            ExtrusionPaths *paths_ptr = nullptr;
            bool is_open = false;
            if (auto *lp = dynamic_cast<ExtrusionLoop *>(entity)) {
                paths_ptr = &lp->paths;
                is_open = false;
            } else if (auto *mp = dynamic_cast<ExtrusionMultiPath *>(entity)) {
                paths_ptr = &mp->paths;
                is_open = true;
            }
            if (!paths_ptr)
                continue;
            ExtrusionPaths &lpaths = *paths_ptr;
            const size_t n = lpaths.size();
            for (size_t i = 0; i < n; ++i) {
                ExtrusionPath &path = lpaths[i];
                if (!path.role().is_bridge())
                    continue;
                ExtrusionPath copy(path);
                ExtrusionAttributes attrs = path.attributes();
                attrs.pass_index = uint16_t(1);
                attrs.mm3_per_mm *= 0.5;
                attrs.height     = float(params.layer_height) * 0.5f;
                path.set_attributes(attrs);
                ExtrusionAttributes copy_attrs = copy.attributes();
                copy_attrs.pass_index  = uint16_t(0);
                copy_attrs.mm3_per_mm  = attrs.mm3_per_mm;
                copy_attrs.height      = attrs.height;
                copy.set_attributes(copy_attrs);
                if (anchor_len > 0) {
                    // Prefix anchor: tail of the preceding non-bridge path.
                    // For open paths (ExtrusionMultiPath), clamp at boundary instead of wrapping.
                    // The borrowed segments are clipped from the source paths: the anchor zone is
                    // deposited only by the two half-flow passes (0.5x + 0.5x = 1x nominal),
                    // never again by the owning perimeter path.
                    Points anchor_prefix;
                    const bool has_prev = !is_open || i > 0;
                    if (has_prev) {
                        const size_t prev_i = (i == 0) ? n - 1 : i - 1;
                        ExtrusionPath &prev_path = lpaths[prev_i];
                        if (!prev_path.role().is_bridge() && prev_path.polyline.points.size() >= 2) {
                            Polyline prev_poly = prev_path.polyline;
                            const double prev_len = prev_poly.length();
                            const double borrowed_prev = std::min(double(anchor_len), prev_len);
                            if (borrowed_prev > 0.) {
                                if (prev_len > double(anchor_len))
                                    prev_poly.clip_start(prev_len - double(anchor_len));
                                anchor_prefix = std::move(prev_poly.points);
                                // Remove the borrowed tail from the source path.
                                prev_path.polyline.clip_end(borrowed_prev);
                            }
                        }
                    }
                    // Suffix anchor: head of the following non-bridge path.
                    Points anchor_suffix;
                    const bool has_next = !is_open || i + 1 < n;
                    if (has_next) {
                        const size_t next_i = is_open ? i + 1 : (i + 1) % n;
                        ExtrusionPath &next_path = lpaths[next_i];
                        if (!next_path.role().is_bridge() && next_path.polyline.points.size() >= 2) {
                            Polyline next_poly = next_path.polyline;
                            const double next_len = next_poly.length();
                            const double borrowed_next = std::min(double(anchor_len), next_len);
                            if (borrowed_next > 0.) {
                                if (next_len > double(anchor_len))
                                    next_poly.clip_end(next_len - double(anchor_len));
                                anchor_suffix = std::move(next_poly.points);
                                // Remove the borrowed head from the source path.
                                next_path.polyline.clip_start(borrowed_next);
                            }
                        }
                    }
                    // Assemble: prefix + bridge copy + suffix
                    Points assembled;
                    assembled.reserve(anchor_prefix.size() + copy.polyline.points.size() + anchor_suffix.size());
                    assembled.insert(assembled.end(), anchor_prefix.begin(), anchor_prefix.end());
                    assembled.insert(assembled.end(), copy.polyline.points.begin(), copy.polyline.points.end());
                    assembled.insert(assembled.end(), anchor_suffix.begin(), anchor_suffix.end());
                    copy.polyline.points = std::move(assembled);
                    // Apply same anchor to the final pass.
                    if (!anchor_prefix.empty() || !anchor_suffix.empty()) {
                        Points path_assembled;
                        path_assembled.reserve(anchor_prefix.size() + path.polyline.points.size() + anchor_suffix.size());
                        path_assembled.insert(path_assembled.end(), anchor_prefix.begin(), anchor_prefix.end());
                        path_assembled.insert(path_assembled.end(), path.polyline.points.begin(), path.polyline.points.end());
                        path_assembled.insert(path_assembled.end(), anchor_suffix.begin(), anchor_suffix.end());
                        path.polyline.points = std::move(path_assembled);
                    }
                }
                if (copy.polyline.size() < 2)
                    continue;
                pre_pass_paths.push_back(std::move(copy));
            }
            // Remove source paths fully consumed by anchor borrows.
            if (anchor_len > 0)
                lpaths.erase(std::remove_if(lpaths.begin(), lpaths.end(),
                    [](const ExtrusionPath &p) { return p.polyline.points.size() < 2; }),
                    lpaths.end());
        }
        extrusion_coll.append(std::move(pre_pass_paths));
    }
    if (!extrusion_coll.empty())
        out_loops.append(extrusion_coll);

    const coord_t spacing = (perimeters.size() == 1) ? ext_perimeter_spacing2 : perimeter_spacing;
    if (offset_ex(infill_contour, -float(spacing / 2.)).empty())
        infill_contour.clear(); // Infill region is too small, so let's filter it out.

    // create one more offset to be used as boundary for fill
    // we offset by half the perimeter spacing (to get to the actual infill boundary)
    // and then we offset back and forth by half the infill spacing to only consider the
    // non-collapsing regions
    coord_t inset =
        (loop_number < 0) ? 0 :
        (loop_number == 0) ?
                            // one loop
            ext_perimeter_spacing:
            // two or more loops?
            perimeter_spacing;

    inset = coord_t(scale_(params.config.get_abs_value("infill_overlap", unscale<double>(inset))));
    Polygons pp;
    for (ExPolygon &ex : infill_contour)
        ex.simplify_p(params.scaled_resolution, &pp);
    // collapse too narrow infill areas
    const auto    min_perimeter_infill_spacing = coord_t(solid_infill_spacing * (1. - INSET_OVERLAP_TOLERANCE));
    // append infill areas to fill_surfaces
    ExPolygons infill_areas =
        offset2_ex(
            union_ex(pp),
            float(- min_perimeter_infill_spacing / 2.),
            float(inset + min_perimeter_infill_spacing / 2.));

    if (lower_slices != nullptr && params.config.overhangs && params.config.extra_perimeters_on_overhangs &&
        params.config.perimeters > 0 && params.layer_id > params.object_config.raft_layers) {
        // Generate extra perimeters on overhang areas, and cut them to these parts only, to save print time and material
        auto [extra_perimeters, filled_area] = generate_extra_perimeters_over_overhangs(infill_areas,
                                                                                        lower_slices_polygons_cache,
                                                                                        loop_number + 1,
                                                                                        params.overhang_flow, params.scaled_resolution,
                                                                                        params.object_config, params.print_config);
        if (!extra_perimeters.empty()) {
            ExtrusionEntityCollection &this_islands_perimeters = static_cast<ExtrusionEntityCollection&>(*out_loops.entities.back());
            ExtrusionEntitiesPtr       old_entities;
            old_entities.swap(this_islands_perimeters.entities);
            for (ExtrusionPaths &paths : extra_perimeters) 
                this_islands_perimeters.append(std::move(paths));
            append(this_islands_perimeters.entities, old_entities);
            infill_areas = diff_ex(infill_areas, filled_area);
        }
    }
    
    append(out_fill_expolygons, std::move(infill_areas));
}

} // namespace Arachne3D
} // namespace Slic3r

///|/ Copyright (c) Prusa Research 2016 - 2023 Lukáš Hejl @hejllukas, Pavel Mikuš @Godrak, Lukáš Matěna @lukasmatena, Vojtěch Bubník @bubnikv, Enrico Turri @enricoturri1966, Oleksandra Iushchenko @YuSanka, David Kocík @kocikdav, Roman Beránek @zavorka
///|/ Copyright (c) 2021 Justin Schuh @jschuh
///|/ Copyright (c) 2021 Ilya @xorza
///|/ Copyright (c) 2016 Joseph Lenox @lordofhyphens
///|/ Copyright (c) Slic3r 2014 - 2016 Alessandro Ranellucci @alranel
///|/ Copyright (c) 2015 Maksim Derbasov @ntfshard
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/concurrent_vector.h>
#include <oneapi/tbb/parallel_for.h>
#include <boost/log/trivial.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <array>
#include <initializer_list>
#include <memory>
#include <cassert>
#include <cfloat>
#include <chrono>
#include <cstdlib>

#include "AABBTreeLines.hpp"
#include "Arachne3D2/Lanes.hpp"
#include "Arachne3D2/Selection.hpp"
#include "Arachne3D2/Volume.hpp"
#include "ExPolygon.hpp"
#include "Flow.hpp"
#include "libslic3r/GCode/ExtrusionProcessor.hpp"
#include "Line.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "Print.hpp"
#include "BoundingBox.hpp"
#include "Geometry.hpp"
#include "I18N.hpp"
#include "Layer.hpp"
#include "PrintBase.hpp"
#include "PrintConfig.hpp"
#include "Support/SupportMaterial.hpp"
#include "Support/TreeSupport.hpp"
#include "Surface.hpp"
#include "Slicing.hpp"
#include "SurfaceCollection.hpp"
#include "Tesselate.hpp"
#include "TriangleMeshSlicer.hpp"
#include "Utils.hpp"
#include "libslic3r/Fill/FillAdaptive.hpp"
#include "libslic3r/Fill/FillLightning.hpp"
#include "SupportSpotsGenerator.hpp"
#include "libslic3r.h"
#include "admesh/stl.h"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/MultiMaterialSegmentation.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "tcbspan/span.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/InfillAboveBridges.hpp"
#include "libslic3r/Arachne3D/Selection.hpp"
#include "Feature/FullSpectrum/VirtualExtruder.hpp"

using Slic3r::FullSpectrum::VirtualExtruders;

using namespace std::literals;

// #define PRINT_OBJECT_TIMING

#ifdef PRINT_OBJECT_TIMING
    // time limit for one ClipperLib operation (union / diff / offset), in ms
    #define PRINT_OBJECT_TIME_LIMIT_DEFAULT 50
    #include <boost/current_function.hpp>

    #include "Timer.hpp"

    #define PRINT_OBJECT_TIME_LIMIT_SECONDS(limit) Timing::TimeLimitAlarm time_limit_alarm(uint64_t(limit) * 1000000000l, BOOST_CURRENT_FUNCTION)
    #define PRINT_OBJECT_TIME_LIMIT_MILLIS(limit) Timing::TimeLimitAlarm time_limit_alarm(uint64_t(limit) * 1000000l, BOOST_CURRENT_FUNCTION)
#else
    #define PRINT_OBJECT_TIME_LIMIT_SECONDS(limit) do {} while(false)
    #define PRINT_OBJECT_TIME_LIMIT_MILLIS(limit) do {} while(false)
#endif // PRINT_OBJECT_TIMING

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
#define SLIC3R_DEBUG
#endif

// #define SLIC3R_DEBUG

// Make assert active if SLIC3R_DEBUG
#ifdef SLIC3R_DEBUG
    #undef NDEBUG
    #define DEBUG
    #define _DEBUG
    #include "SVG.hpp"

    #undef assert 
    #include <cassert>
#endif

namespace Slic3r {

// Constructor is called from the main thread, therefore all Model / ModelObject / ModelIntance data are valid.
PrintObject::PrintObject(Print* print, ModelObject* model_object, const Transform3d& trafo, PrintInstances&& instances) :
    PrintObjectBaseWithState(print, model_object),
    m_trafo(trafo)
{
    // Compute centering offet to be applied to our meshes so that we work with smaller coordinates
    // requiring less bits to represent Clipper coordinates.

	// Snug bounding box of a rotated and scaled object by the 1st instantion, without the instance translation applied.
	// All the instances share the transformation matrix with the exception of translation in XY and rotation by Z,
	// therefore a bounding box from 1st instance of a ModelObject is good enough for calculating the object center,
	// snug height and an approximate bounding box in XY.
    BoundingBoxf3  bbox        = model_object->raw_bounding_box();
    Vec3d 		   bbox_center = bbox.center();
	// We may need to rotate the bbox / bbox_center from the original instance to the current instance.
    double z_diff = Geometry::rotation_diff_z(model_object->instances.front()->get_matrix(), instances.front().model_instance->get_matrix());
    if (std::abs(z_diff) > EPSILON) {
		auto z_rot  = Eigen::AngleAxisd(z_diff, Vec3d::UnitZ());
		bbox 		= bbox.transformed(Transform3d(z_rot));
		bbox_center = (z_rot * bbox_center).eval();
	}

    // Center of the transformed mesh (without translation).
    m_center_offset = Point::new_scale(bbox_center.x(), bbox_center.y());
    // Size of the transformed mesh. This bounding may not be snug in XY plane, but it is snug in Z.
    m_size = (bbox.size() * (1. / SCALING_FACTOR)).cast<coord_t>();
    m_size.z() = coord_t(model_object->max_z() * (1. / SCALING_FACTOR));

    this->set_instances(std::move(instances));
}

PrintBase::ApplyStatus PrintObject::set_instances(PrintInstances &&instances)
{
    for (PrintInstance &i : instances)
    	// Add the center offset, which will be subtracted from the mesh when slicing.
    	i.shift += m_center_offset;
    // Invalidate and set copies.
    PrintBase::ApplyStatus status = PrintBase::APPLY_STATUS_UNCHANGED;
    bool equal_length = instances.size() == m_instances.size();
    bool equal = equal_length && std::equal(instances.begin(), instances.end(), m_instances.begin(), 
    	[](const PrintInstance& lhs, const PrintInstance& rhs) { return lhs.model_instance == rhs.model_instance && lhs.shift == rhs.shift; });
    if (! equal) {
        status = PrintBase::APPLY_STATUS_CHANGED;
        if (m_print->invalidate_steps({ psSkirtBrim, psGCodeExport }) ||
            (! equal_length && m_print->invalidate_step(psWipeTower)))
            status = PrintBase::APPLY_STATUS_INVALIDATED;
        m_instances = std::move(instances);
	    for (PrintInstance &i : m_instances)
	    	i.print_object = this;
    }
    return status;
}

std::vector<std::reference_wrapper<const PrintRegion>> PrintObject::all_regions() const
{
    std::vector<std::reference_wrapper<const PrintRegion>> out;
    out.reserve(m_shared_regions->all_regions.size());
    for (const std::unique_ptr<Slic3r::PrintRegion> &region : m_shared_regions->all_regions)
        out.emplace_back(*region.get());
    return out;
}

// 1) Merges typed region slices into stInternal type.
// 2) Increases an "extra perimeters" counter at region slices where needed.
// 3) Generates perimeters, gap fills and fill regions (fill regions of type stInternal).
void PrintObject::make_perimeters()
{
    // prerequisites
    this->slice();

    if (! this->set_started(posPerimeters))
        return;

    m_print->set_status(20, _u8L("Generating perimeters"));
    BOOST_LOG_TRIVIAL(info) << "Generating perimeters..." << log_memory_info();
    
    // Revert the typed slices into untyped slices.
    if (m_typed_slices) {
        for (Layer *layer : m_layers) {
            layer->clear_fills();
            layer->restore_untyped_slices();
            m_print->throw_if_canceled();
        }
        m_typed_slices = false;
    }
    
    // compare each layer to the one below, and mark those slices needing
    // one additional inner perimeter, like the top of domed objects-
    
    // this algorithm makes sure that at least one perimeter is overlapping
    // but we don't generate any extra perimeter if fill density is zero, as they would be floating
    // inside the object - infill_only_where_needed should be the method of choice for printing
    // hollow objects
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        const PrintRegion &region = this->printing_region(region_id);
        if (! region.config().extra_perimeters || region.config().perimeters == 0 || region.config().fill_density == 0 || this->layer_count() < 2)
            continue;

        BOOST_LOG_TRIVIAL(debug) << "Generating extra perimeters for region " << region_id << " in parallel - start";
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, m_layers.size() - 1),
            [this, &region, region_id](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    LayerRegion &layerm                     = *m_layers[layer_idx]->get_region(region_id);
                    const LayerRegion &upper_layerm         = *m_layers[layer_idx+1]->get_region(region_id);
                    const Polygons upper_layerm_polygons    = to_polygons(upper_layerm.slices().surfaces);
                    // Filter upper layer polygons in intersection_ppl by their bounding boxes?
                    // my $upper_layerm_poly_bboxes= [ map $_->bounding_box, @{$upper_layerm_polygons} ];
                    const double total_loop_length      = total_length(upper_layerm_polygons);
                    const coord_t perimeter_spacing     = layerm.flow(frPerimeter).scaled_spacing();
                    const Flow ext_perimeter_flow       = layerm.flow(frExternalPerimeter);
                    const coord_t ext_perimeter_width   = ext_perimeter_flow.scaled_width();
                    const coord_t ext_perimeter_spacing = ext_perimeter_flow.scaled_spacing();

                    // slice is not const because slice.extra_perimeters is being incremented.
                    for (Surface &slice : layerm.m_slices.surfaces) {
                        for (;;) {
                            // compute the total thickness of perimeters
                            const coord_t perimeters_thickness = ext_perimeter_width/2 + ext_perimeter_spacing/2
                                + (region.config().perimeters-1 + slice.extra_perimeters) * perimeter_spacing;
                            // define a critical area where we don't want the upper slice to fall into
                            // (it should either lay over our perimeters or outside this area)
                            const coord_t critical_area_depth = coord_t(perimeter_spacing * 1.5);
                            const Polygons critical_area = diff(
                                offset(slice.expolygon, float(- perimeters_thickness)),
                                offset(slice.expolygon, float(- perimeters_thickness - critical_area_depth))
                            );
                            // check whether a portion of the upper slices falls inside the critical area
                            const Polylines intersection = intersection_pl(to_polylines(upper_layerm_polygons), critical_area);
                            // only add an additional loop if at least 30% of the slice loop would benefit from it
                            if (total_length(intersection) <=  total_loop_length*0.3)
                                break;
                            /*
                            if (0) {
                                require "Slic3r/SVG.pm";
                                Slic3r::SVG::output(
                                    "extra.svg",
                                    no_arrows   => 1,
                                    expolygons  => union_ex($critical_area),
                                    polylines   => [ map $_->split_at_first_point, map $_->p, @{$upper_layerm->slices} ],
                                );
                            }
                            */
                            ++ slice.extra_perimeters;
                        }
                        #ifdef DEBUG
                            if (slice.extra_perimeters > 0)
                                printf("  adding %d more perimeter(s) at layer %zu\n", slice.extra_perimeters, layer_idx);
                        #endif
                    }
                }
            });
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Generating extra perimeters for region " << region_id << " in parallel - end";
    }

    BOOST_LOG_TRIVIAL(debug) << "Generating perimeters in parallel - start";
    external_resolution_stats_reset(this);
    const auto perimeter_stage_start = std::chrono::steady_clock::now();
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, m_layers.size()),
        [this](const tbb::blocked_range<size_t>& range) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                m_print->throw_if_canceled();
                m_layers[layer_idx]->make_perimeters();
            }
        }
    );
    m_print->throw_if_canceled();
    BOOST_LOG_TRIVIAL(debug) << "Generating perimeters in parallel - end";
    external_resolution_stats_log(this, std::chrono::duration<double>(std::chrono::steady_clock::now() - perimeter_stage_start).count());

    this->combine_perimeters();
    m_print->throw_if_canceled();
    this->set_done(posPerimeters);
}

void PrintObject::prepare_infill()
{
    if (! this->set_started(posPrepareInfill))
        return;

    m_print->set_status(30, _u8L("Preparing infill"));

    if (m_typed_slices) {
        // To improve robustness of detect_surfaces_type() when reslicing (working with typed slices), see GH issue #7442.
        // The preceding step (perimeter generator) only modifies extra_perimeters and the extra perimeters are only used by discover_vertical_shells()
        // with more than a single region. If this step does not use Surface::extra_perimeters or Surface::extra_perimeters is always zero, it is safe
        // to reset to the untyped slices before re-runnning detect_surfaces_type().
        for (Layer* layer : m_layers) {
            layer->restore_untyped_slices_no_extra_perimeters();
            m_print->throw_if_canceled();
        }
    }

    // This will assign a type (top/bottom/internal) to $layerm->slices.
    // Then the classifcation of $layerm->slices is transfered onto 
    // the $layerm->fill_surfaces by clipping $layerm->fill_surfaces
    // by the cummulative area of the previous $layerm->fill_surfaces.
    this->detect_surfaces_type();
    m_print->throw_if_canceled();
    
    // Decide what surfaces are to be filled.
    // Here the stTop / stBottomBridge / stBottom infill is turned to just stInternal if zero top / bottom infill layers are configured.
    // Also tiny stInternal surfaces are turned to stInternalSolid.
    BOOST_LOG_TRIVIAL(info) << "Preparing fill surfaces..." << log_memory_info();
    for (auto *layer : m_layers)
        for (auto *region : layer->m_regions) {
            region->prepare_fill_surfaces();
            m_print->throw_if_canceled();
        }


    // Add solid fills to ensure the shell vertical thickness.
    this->discover_vertical_shells();
    m_print->throw_if_canceled();

    // Debugging output.
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("3_discover_vertical_shells-final");
            layerm->export_region_fill_surfaces_to_svg_debug("3_discover_vertical_shells-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // this will detect bridges and reverse bridges
    // and rearrange top/bottom/internal surfaces
    // It produces enlarged overlapping bridging areas.
    //
    // 1) stBottomBridge / stBottom infill is grown by 3mm and clipped by the total infill area. Bridges are detected. The areas may overlap.
    // 2) stTop is grown by 3mm and clipped by the grown bottom areas. The areas may overlap.
    // 3) Clip the internal surfaces by the grown top/bottom surfaces.
    // 4) Merge surfaces with the same style. This will mostly get rid of the overlaps.
    //FIXME This does not likely merge surfaces, which are supported by a material with different colors, but same properties.
    this->process_external_surfaces();
    m_print->throw_if_canceled();

    // Debugging output.
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("3_process_external_surfaces-final");
            layerm->export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // Detect, which fill surfaces are near external layers.
    // They will be split in internal and internal-solid surfaces.
    // The purpose is to add a configurable number of solid layers to support the TOP surfaces
    // and to add a configurable number of solid layers above the BOTTOM / BOTTOMBRIDGE surfaces
    // to close these surfaces reliably.
    //FIXME Vojtech: Is this a good place to add supporting infills below sloping perimeters?
    this->discover_horizontal_shells();
    m_print->throw_if_canceled();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("7_discover_horizontal_shells-final");
            layerm->export_region_fill_surfaces_to_svg_debug("7_discover_horizontal_shells-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // Only active if config->infill_only_where_needed. This step trims the sparse infill,
    // so it acts as an internal support. It maintains all other infill types intact.
    // Here the internal surfaces and perimeters have to be supported by the sparse infill.
    //FIXME The surfaces are supported by a sparse infill, but the sparse infill is only as large as the area to support.
    // Likely the sparse infill will not be anchored correctly, so it will not work as intended.
    // Also one wishes the perimeters to be supported by a full infill.
    // this->clip_fill_surfaces();
    // m_print->throw_if_canceled();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("8_clip_surfaces-final");
            layerm->export_region_fill_surfaces_to_svg_debug("8_clip_surfaces-final");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
    
    // the following step needs to be done before combination because it may need
    // to remove only half of the combined infill
    this->bridge_over_infill();
    m_print->throw_if_canceled();

    // combine fill surfaces to honor the "infill every N layers" option
    this->combine_infill();
    m_print->throw_if_canceled();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (const Layer *layer : m_layers) {
            LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("9_prepare_infill-final");
            layerm->export_region_fill_surfaces_to_svg_debug("9_prepare_infill-final");
        } // for each layer
    } // for each region
    for (const Layer *layer : m_layers) {
        layer->export_region_slices_to_svg_debug("9_prepare_infill-final");
        layer->export_region_fill_surfaces_to_svg_debug("9_prepare_infill-final");
    } // for each layer
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */


    PrepareInfill::SurfaceRefs surfaces;
    for (const Layer *layer : m_layers) {
        surfaces.emplace_back();
        for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
            LayerRegion *layerm = layer->m_regions[region_id];
            if (!layerm->fill_surfaces().empty() && layerm->region().config().over_bridge_speed > 0) {
                surfaces.back().push_back(std::ref(layerm->m_fill_surfaces));
            }
        }
    }
    constexpr double infill_over_bridges_expand{1.0};
    PrepareInfill::separate_infill_above_bridges(surfaces, infill_over_bridges_expand);

    this->set_done(posPrepareInfill);
}

void PrintObject::clear_fills()
{
    for (Layer *layer : m_layers)
        layer->clear_fills();
}

void PrintObject::infill()
{
    // prerequisites
    this->prepare_infill();

    if (this->set_started(posInfill)) {
        // TRN Status for the Print calculation 
        m_print->set_status(45, _u8L("Making infill"));
        const auto& adaptive_fill_octree = this->m_adaptive_fill_octrees.first;
        const auto& support_fill_octree = this->m_adaptive_fill_octrees.second;

        BOOST_LOG_TRIVIAL(debug) << "Filling layers in parallel - start";
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, m_layers.size()),
            [this, &adaptive_fill_octree = adaptive_fill_octree, &support_fill_octree = support_fill_octree](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    m_layers[layer_idx]->make_fills(adaptive_fill_octree.get(), support_fill_octree.get(), this->m_lightning_generator.get());
                }
            }
        );
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Filling layers in parallel - end";
        /*  we could free memory now, but this would make this step not idempotent
        ### $_->fill_surfaces->clear for map @{$_->regions}, @{$object->layers};
        */
        this->set_done(posInfill);
    }
}

void PrintObject::ironing()
{
    if (this->set_started(posIroning)) {
        BOOST_LOG_TRIVIAL(debug) << "Ironing in parallel - start";
        tbb::parallel_for(
            // Ironing starting with layer 0 to support ironing all surfaces.
            tbb::blocked_range<size_t>(0, m_layers.size()),
            [this](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    m_layers[layer_idx]->make_ironing();
                }
            }
        );
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Ironing in parallel - end";
        this->set_done(posIroning);
    }
}

void PrintObject::generate_support_spots()
{
    if (this->set_started(posSupportSpotsSearch)) {
        BOOST_LOG_TRIVIAL(debug) << "Searching support spots - start";
        m_print->set_status(65, _u8L("Searching support spots"));
        if (!this->shared_regions()->generated_support_points.has_value()) {
            PrintTryCancel                cancel_func = m_print->make_try_cancel();
            SupportSpotsGenerator::Params params{this->print()->m_config.filament_type.values,
                                                 float(this->print()->m_config.perimeter_acceleration.getFloat()),
                                                 this->config().raft_layers.getInt(), this->config().brim_type.value,
                                                 float(this->config().brim_width.getFloat())};
            auto [supp_points, partial_objects] = SupportSpotsGenerator::full_search(this, cancel_func, params);
            Transform3d po_transform            = this->trafo_centered();
            if (this->layer_count() > 0) {
                po_transform = Geometry::translation_transform(Vec3d{0, 0, this->layers().front()->bottom_z()}) * po_transform;
            }
            this->m_shared_regions->generated_support_points = {po_transform, supp_points, partial_objects};
            m_print->throw_if_canceled();
        }
        BOOST_LOG_TRIVIAL(debug) << "Searching support spots - end";
        this->set_done(posSupportSpotsSearch);
    }
}

void PrintObject::generate_support_material()
{
    if (this->set_started(posSupportMaterial)) {
        this->clear_support_layers();
        if ((this->has_support() && m_layers.size() > 1) || (this->has_raft() && ! m_layers.empty())) {
            m_print->set_status(70, _u8L("Generating support material"));    
            this->_generate_support_material();
            m_print->throw_if_canceled();
        } else {
#if 0
            // Printing without supports. Empty layer means some objects or object parts are levitating,
            // therefore they cannot be printed without supports.
            for (const Layer *layer : m_layers)
                if (layer->empty())
                    throw Slic3r::SlicingError("Levitating objects cannot be printed without supports.");
#endif
        }
        this->set_done(posSupportMaterial);
    }
}

void PrintObject::estimate_curled_extrusions()
{
    if (this->set_started(posEstimateCurledExtrusions)) {
        if (this->print()->config().avoid_crossing_curled_overhangs ||
            std::any_of(this->print()->m_print_regions.begin(), this->print()->m_print_regions.end(),
                        [](const PrintRegion *region) { return region->config().enable_dynamic_overhang_speeds.getBool(); })) {
            BOOST_LOG_TRIVIAL(debug) << "Estimating areas with curled extrusions - start";
            m_print->set_status(88, _u8L("Estimating curled extrusions"));

            // Estimate curling of support material and add it to the malformaition lines of each layer
            float                         support_flow_width = support_material_flow(this, this->config().layer_height).width();
            SupportSpotsGenerator::Params params{this->print()->m_config.filament_type.values,
                                                 float(this->print()->m_config.perimeter_acceleration.getFloat()),
                                                 this->config().raft_layers.getInt(), this->config().brim_type.value,
                                                 float(this->config().brim_width.getFloat())};
            SupportSpotsGenerator::estimate_supports_malformations(this->support_layers(), support_flow_width, params);
            SupportSpotsGenerator::estimate_malformations(this->layers(), params);
            m_print->throw_if_canceled();
            BOOST_LOG_TRIVIAL(debug) << "Estimating areas with curled extrusions - end";
        }
        this->set_done(posEstimateCurledExtrusions);
    }
}

void PrintObject::calculate_overhanging_perimeters()
{
    if (this->set_started(posCalculateOverhangingPerimeters)) {
        BOOST_LOG_TRIVIAL(debug) << "Calculating overhanging perimeters - start";
        m_print->set_status(89, _u8L("Calculating overhanging perimeters"));
        std::vector<unsigned int>               extruders;
        std::unordered_set<const PrintRegion *> regions_with_dynamic_speeds;
        for (const PrintRegion *pr : this->print()->m_print_regions) {
            if (pr->config().enable_dynamic_overhang_speeds.getBool()) {
                regions_with_dynamic_speeds.insert(pr);
            }
            extruders.clear();
            pr->collect_object_printing_extruders(*this->print(), extruders);
            auto cfg = this->print()->config();
            if (std::any_of(extruders.begin(), extruders.end(),
                            [&cfg](unsigned int extruder_id) { return cfg.enable_dynamic_fan_speeds.get_at(extruder_id); })) {
                regions_with_dynamic_speeds.insert(pr);
            }
        }

        if (!regions_with_dynamic_speeds.empty()) {
            std::unordered_map<size_t, AABBTreeLines::LinesDistancer<CurledLine>> curled_lines;
            std::unordered_map<size_t, AABBTreeLines::LinesDistancer<Linef>>      unscaled_polygons_lines;
            for (const Layer *l : this->layers()) {
                curled_lines[l->id()]            = AABBTreeLines::LinesDistancer<CurledLine>{l->curled_lines};
                unscaled_polygons_lines[l->id()] = AABBTreeLines::LinesDistancer<Linef>{to_unscaled_linesf(l->lslices)};
            }
            curled_lines[size_t(-1)]            = {};
            unscaled_polygons_lines[size_t(-1)] = {};

            tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()), [this, &curled_lines, &unscaled_polygons_lines,
                                                                               &regions_with_dynamic_speeds](
                                                                                  const tbb::blocked_range<size_t> &range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++layer_idx) {
                    auto l = m_layers[layer_idx];
                    if (l->id() == 0) { // first layer, do not split
                        continue;
                    }
                    for (LayerRegion *layer_region : l->regions()) {
                        if (regions_with_dynamic_speeds.find(layer_region->m_region) == regions_with_dynamic_speeds.end()) {
                            continue;
                        }
                        size_t prev_layer_id = l->lower_layer ? l->lower_layer->id() : size_t(-1);
                        layer_region->m_perimeters =
                            ExtrusionProcessor::calculate_and_split_overhanging_extrusions(&layer_region->m_perimeters,
                                                                                           unscaled_polygons_lines[prev_layer_id],
                                                                                           curled_lines[l->id()]);
                    }
                }
            });

            m_print->throw_if_canceled();
            BOOST_LOG_TRIVIAL(debug) << "Calculating overhanging perimeters - end";
        }
        this->set_done(posCalculateOverhangingPerimeters);
    }
}

std::pair<FillAdaptive::OctreePtr, FillAdaptive::OctreePtr> PrintObject::prepare_adaptive_infill_data(
    const std::vector<std::pair<const Surface *, float>> &surfaces_w_bottom_z) const
{
    using namespace FillAdaptive;

    auto [adaptive_line_spacing, support_line_spacing] = adaptive_fill_line_spacing(*this);
    if ((adaptive_line_spacing == 0. && support_line_spacing == 0.) || this->layers().empty())
        return std::make_pair(OctreePtr(), OctreePtr());

    indexed_triangle_set mesh = this->model_object()->raw_indexed_triangle_set();
    // Rotate mesh and build octree on it with axis-aligned (standart base) cubes.
    auto to_octree = transform_to_octree().toRotationMatrix();
    its_transform(mesh, to_octree * this->trafo_centered(), true);

    // Triangulate internal bridging surfaces.
    std::vector<std::vector<Vec3d>> overhangs(std::max(surfaces_w_bottom_z.size(), size_t(1)));
    // ^ make sure vector is not empty, even with no briding surfaces we still want to build the adaptive trees later, some continue normally
    tbb::parallel_for(tbb::blocked_range<int>(0, surfaces_w_bottom_z.size()),
        [this, &to_octree, &overhangs, &surfaces_w_bottom_z](const tbb::blocked_range<int> &range) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (int surface_idx = range.begin(); surface_idx < range.end(); ++surface_idx) {
                std::vector<Vec3d> &out = overhangs[surface_idx];
                m_print->throw_if_canceled();
                append(out, triangulate_expolygon_3d(surfaces_w_bottom_z[surface_idx].first->expolygon,
                                                   surfaces_w_bottom_z[surface_idx].second));
                for (Vec3d &p : out)
                    p = (to_octree * p).eval();
            }
        });
    // and gather them.
    for (size_t i = 1; i < overhangs.size(); ++ i)
        append(overhangs.front(), std::move(overhangs[i]));

    return std::make_pair(
        adaptive_line_spacing ? build_octree(mesh, overhangs.front(), adaptive_line_spacing, false) : OctreePtr(),
        support_line_spacing  ? build_octree(mesh, overhangs.front(), support_line_spacing, true) : OctreePtr());
}

FillLightning::GeneratorPtr PrintObject::prepare_lightning_infill_data()
{
    bool     has_lightning_infill = false;
    coordf_t lightning_density    = 0.;
    size_t   lightning_cnt        = 0;
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id)
        if (const PrintRegionConfig &config = this->printing_region(region_id).config(); config.fill_density > 0 && config.fill_pattern == ipLightning) {
            has_lightning_infill = true;
            lightning_density   += config.fill_density;
            ++lightning_cnt;
        }

    if (has_lightning_infill)
        lightning_density /= coordf_t(lightning_cnt);

    return has_lightning_infill ? FillLightning::build_generator(std::as_const(*this), lightning_density, [this]() -> void { this->throw_if_canceled(); }) : FillLightning::GeneratorPtr();
}

void PrintObject::clear_layers()
{
    for (Layer *l : m_layers)
        delete l;
    m_layers.clear();
}

Layer* PrintObject::add_layer(int id, coordf_t height, coordf_t print_z, coordf_t slice_z)
{
    m_layers.emplace_back(new Layer(id, this, height, print_z, slice_z));
    return m_layers.back();
}

void PrintObject::clear_support_layers()
{
    for (Layer *l : m_support_layers)
        delete l;
    m_support_layers.clear();
}

SupportLayer* PrintObject::add_support_layer(int id, int interface_id, coordf_t height, coordf_t print_z)
{
    m_support_layers.emplace_back(new SupportLayer(id, interface_id, this, height, print_z, -1));
    return m_support_layers.back();
}

SupportLayerPtrs::iterator PrintObject::insert_support_layer(SupportLayerPtrs::iterator pos, size_t id, size_t interface_id, coordf_t height, coordf_t print_z, coordf_t slice_z)
{
    return m_support_layers.insert(pos, new SupportLayer(id, interface_id, this, height, print_z, slice_z));
}

// Called by Print::apply().
// This method only accepts PrintObjectConfig and PrintRegionConfig option keys.
bool PrintObject::invalidate_state_by_config_options(
    const ConfigOptionResolver &old_config, const ConfigOptionResolver &new_config, const std::vector<t_config_option_key> &opt_keys)
{
    if (opt_keys.empty())
        return false;

    std::vector<PrintObjectStep> steps;
    bool invalidated = false;
    for (const t_config_option_key &opt_key : opt_keys) {
        if (   opt_key == "brim_width"
            || opt_key == "brim_separation"
            || opt_key == "brim_type") {
            steps.emplace_back(posSupportSpotsSearch);
            // Brim is printed below supports, support invalidates brim and skirt.
            steps.emplace_back(posSupportMaterial);
        } else if (
               opt_key == "perimeters"
            || opt_key == "extra_perimeters"
            || opt_key == "extra_perimeters_on_overhangs"
            || opt_key == "first_layer_extrusion_width"
            || opt_key == "perimeter_extrusion_width"
            || opt_key == "infill_overlap"
            || opt_key == "external_perimeters_first"
            || opt_key == "first_internal_perimeter_last"
            || opt_key == "reverse_internal_perimeters"
            || opt_key == "reverse_internal_perimeters_at"
            || opt_key == "arc_fitting"
            || opt_key == "top_one_perimeter_type"
            || opt_key == "only_one_perimeter_first_layer"
            || opt_key == "first_internal_perimeter_every_layers"
            || opt_key == "second_internal_perimeter_every_layers"
            || opt_key == "automatic_internal_perimeters_combination"
            || opt_key == "automatic_internal_perimeters_combination_max_layer_height"
            || opt_key == "combine_perimeters_max_shift"
            || opt_key == "combine_perimeters_atomic_fragments"
            || opt_key == "combine_perimeters_method"
            || opt_key == "combine_perimeters_min_arc"
            || opt_key == "high_def_print"
            || opt_key == "arachne_3d_in_range"
            || opt_key == "arachne_3d_neighbour_tolerance"
            || opt_key == "arachne_3d_station_spacing"
            || opt_key == "perimeter_taper_mean_width") {
            steps.emplace_back(posPerimeters);
        } else if (
               opt_key == "gap_fill_enabled"
            || opt_key == "gap_fill_speed") {
            // Return true if gap-fill speed has changed from zero value to non-zero or from non-zero value to zero.
            auto is_gap_fill_changed_state_due_to_speed = [&opt_key, &old_config, &new_config]() -> bool {
                if (opt_key == "gap_fill_speed") {
                    const auto *old_gap_fill_speed = old_config.option<ConfigOptionFloat>(opt_key);
                    const auto *new_gap_fill_speed = new_config.option<ConfigOptionFloat>(opt_key);
                    assert(old_gap_fill_speed && new_gap_fill_speed);
                    return (old_gap_fill_speed->value > 0.f && new_gap_fill_speed->value == 0.f) ||
                           (old_gap_fill_speed->value == 0.f && new_gap_fill_speed->value > 0.f);
                }
                return false;
            };

            // Filtering of unprintable regions in multi-material segmentation depends on if gap-fill is enabled or not.
            // So step posSlice is invalidated when gap-fill was enabled/disabled by option "gap_fill_enabled" or by
            // changing "gap_fill_speed" to force recomputation of the multi-material segmentation.
            if (this->is_mm_painted() && (opt_key == "gap_fill_enabled" || (opt_key == "gap_fill_speed" && is_gap_fill_changed_state_due_to_speed())))
                steps.emplace_back(posSlice);
            steps.emplace_back(posPerimeters);
        } else if (
               opt_key == "layer_height"
            || opt_key == "mmu_segmented_region_max_width"
            || opt_key == "mmu_segmented_region_interlocking_depth"
            || opt_key == "raft_layers"
            || opt_key == "raft_contact_distance"
            || opt_key == "slice_closing_radius"
            || opt_key == "external_perimeter_sublayers"
            || opt_key == "slicing_mode"
            || opt_key == "interlocking_beam"
            || opt_key == "interlocking_orientation"
            || opt_key == "interlocking_beam_layer_count"
            || opt_key == "interlocking_depth"
            || opt_key == "interlocking_boundary_avoidance"
            || opt_key == "interlocking_beam_width") {
            steps.emplace_back(posSlice);
		} else if (
               opt_key == "elefant_foot_compensation"
            || opt_key == "support_material_contact_distance" 
            || opt_key == "xy_size_compensation") {
            steps.emplace_back(posSlice);
        } else if (opt_key == "support_material") {
            steps.emplace_back(posSupportMaterial);
            if (m_config.support_material_contact_distance == 0.) {
            	// Enabling / disabling supports while soluble support interface is enabled.
            	// This changes the bridging logic (bridging enabled without supports, disabled with supports).
            	// Reset everything.
            	// See GH #1482 for details.
	            steps.emplace_back(posSlice);
	        }
        } else if (
        	   opt_key == "support_material_auto"
            || opt_key == "support_material_angle"
            || opt_key == "support_material_buildplate_only"
            || opt_key == "support_material_enforce_layers"
            || opt_key == "support_material_extruder"
            || opt_key == "support_material_extrusion_width"
            || opt_key == "support_material_bottom_contact_distance"
            || opt_key == "support_material_interface_layers"
            || opt_key == "support_material_bottom_interface_layers"
            || opt_key == "support_material_interface_pattern"
            || opt_key == "support_material_interface_contact_loops"
            || opt_key == "support_material_interface_extruder"
            || opt_key == "support_material_interface_spacing"
            || opt_key == "support_material_pattern"
            || opt_key == "support_material_style"
            || opt_key == "support_material_xy_spacing"
            || opt_key == "support_material_spacing"
            || opt_key == "support_material_closing_radius"
            || opt_key == "support_material_synchronize_layers"
            || opt_key == "support_material_threshold"
            || opt_key == "support_material_with_sheath"
            || opt_key == "support_tree_angle"
            || opt_key == "support_tree_angle_slow"
            || opt_key == "support_tree_branch_diameter"
            || opt_key == "support_tree_branch_diameter_angle"
            || opt_key == "support_tree_branch_diameter_double_wall"
            || opt_key == "support_tree_top_rate"
            || opt_key == "support_tree_branch_distance"
            || opt_key == "support_tree_tip_diameter"
            || opt_key == "raft_expansion"
            || opt_key == "raft_first_layer_density"
            || opt_key == "raft_first_layer_expansion"
            || opt_key == "dont_support_bridges"
            || opt_key == "first_layer_extrusion_width") {
            steps.emplace_back(posSupportMaterial);
        } else if (opt_key == "bottom_solid_layers") {
            steps.emplace_back(posPrepareInfill);
            if (m_print->config().spiral_vase) {
                // Changing the number of bottom layers when a spiral vase is enabled requires re-slicing the object again.
                // Otherwise, holes in the bottom layers could be filled, as is reported in GH #5528.
                steps.emplace_back(posSlice);
            }
        } else if (
               opt_key == "interface_shells"
            || opt_key == "infill_only_where_needed"
            || opt_key == "infill_every_layers"
            || opt_key == "automatic_infill_combination"
            || opt_key == "automatic_infill_combination_max_layer_height"
            || opt_key == "solid_infill_every_layers"
            || opt_key == "ensure_vertical_shell_thickness"
            || opt_key == "bottom_solid_min_thickness"
            || opt_key == "top_solid_layers"
            || opt_key == "top_solid_min_thickness"
            || opt_key == "solid_infill_below_area"
            || opt_key == "infill_extruder"
            || opt_key == "solid_infill_extruder"
            || opt_key == "infill_extrusion_width"
            || opt_key == "bridge_angle") {
            steps.emplace_back(posPrepareInfill);
        } else if (
               opt_key == "top_fill_pattern"
            || opt_key == "bottom_fill_pattern"
            || opt_key == "external_fill_link_max_length"
            || opt_key == "fill_angle"
            || opt_key == "infill_anchor"
            || opt_key == "infill_anchor_max"
            || opt_key == "top_infill_extrusion_width"
            || opt_key == "first_layer_extrusion_width") {
            steps.emplace_back(posInfill);
        } else if (opt_key == "fill_pattern") {
            steps.emplace_back(posPrepareInfill);
        } else if (opt_key == "over_bridge_speed") {
            const auto *old_speed = old_config.option<ConfigOptionFloat>(opt_key);
            const auto *new_speed = new_config.option<ConfigOptionFloat>(opt_key);
            if (
                old_speed == nullptr
                || new_speed == nullptr
                || old_speed->value == 0
                || new_speed->value == 0
            ) {
                steps.emplace_back(posPrepareInfill);
            }
            invalidated |= m_print->invalidate_step(psGCodeExport);
        } else if (opt_key == "fill_density") {
            // One likely wants to reslice only when switching between zero infill to simulate boolean difference (subtracting volumes),
            // normal infill and 100% (solid) infill.
            const auto *old_density = old_config.option<ConfigOptionPercent>(opt_key);
            const auto *new_density = new_config.option<ConfigOptionPercent>(opt_key);
            assert(old_density && new_density);
            //FIXME Vojtech is not quite sure about the 100% here, maybe it is not needed.
            if (is_approx(old_density->value, 0.) || is_approx(old_density->value, 100.) ||
                is_approx(new_density->value, 0.) || is_approx(new_density->value, 100.))
                steps.emplace_back(posPerimeters);
            steps.emplace_back(posPrepareInfill);
        } else if (opt_key == "solid_infill_extrusion_width") {
            // This value is used for calculating perimeter - infill overlap, thus perimeters need to be recalculated.
            steps.emplace_back(posPerimeters);
            steps.emplace_back(posPrepareInfill);
        } else if (
               opt_key == "external_perimeter_extrusion_width"
            || opt_key == "perimeter_extruder"
            || opt_key == "fuzzy_skin"
            || opt_key == "fuzzy_skin_thickness"
            || opt_key == "fuzzy_skin_point_dist"
            || opt_key == "overhangs"
            || opt_key == "thin_walls"
            || opt_key == "thick_bridges") {
            // The per-layer external resolution factor depends on the minimum layer height of the perimeter extruder.
            if (opt_key == "perimeter_extruder" &&
                this->any_config([](const PrintObjectConfig &config) { return config.external_perimeter_sublayers.value > 1; }))
                steps.emplace_back(posSlice);
            steps.emplace_back(posPerimeters);
            steps.emplace_back(posSupportMaterial);
        } else if (opt_key == "print_path" || opt_key == "arachne_3d2_in_range" ||
                   opt_key == "arachne_3d2_face_start" || opt_key == "arachne_3d2_start_offset" ||
                   opt_key == "arachne_3d2_keep_thin_walls") {
            steps.emplace_back(posArachne3D2);
        } else if (opt_key == "two_pass_bridge_scope" || opt_key == "bridge_anchor_length") {
            steps.emplace_back(posPerimeters);
            steps.emplace_back(posInfill);
        } else if (opt_key == "bridge_flow_ratio") {
            if (m_config.support_material_contact_distance > 0.) {
            	// Only invalidate due to bridging if bridging is enabled.
            	// If later "support_material_contact_distance" is modified, the complete PrintObject is invalidated anyway.
            	steps.emplace_back(posPerimeters);
            	steps.emplace_back(posInfill);
	            steps.emplace_back(posSupportMaterial);
	        }
        } else if (
            opt_key == "perimeter_generator"
            || opt_key == "wall_transition_length"
            || opt_key == "wall_transition_filter_deviation"
            || opt_key == "wall_transition_angle"
            || opt_key == "wall_distribution_count"
            || opt_key == "min_feature_size"
            || opt_key == "min_bead_width") {
            steps.emplace_back(posSlice);
        } else if (
               opt_key == "seam_position"
            || opt_key == "staggered_inner_seams"
            || opt_key == "staggered_inner_seams_mode"
            || opt_key == "seam_rotation_define_by"
            || opt_key == "seam_rotation_count"
            || opt_key == "seam_rotation_step"
            || opt_key == "seam_rotation_start"
            || opt_key == "seam_rotation_order"
            || opt_key == "seam_rotation_drift"
            || opt_key == "seam_rotation_hole_offset"
            || opt_key == "seam_rotation_sublayers"
            || opt_key == "internal_seam_offset"
            || opt_key == "internal_seam_offset_holes"
            || opt_key == "hole_walls_order"
            || opt_key == "continuous_route"
            || opt_key == "arachne_3d_join_layers"
            || opt_key == "arachne_3d_climb_length"
            || opt_key == "continuous_route_protection"
            || opt_key == "continuous_route_link_length"
            || opt_key == "continuous_route_overlap"
            || opt_key == "continuous_route_ramp_length"
            || opt_key == "hole_walls_shortest_ramp"
            || opt_key == "hole_walls_ramp_lead"
            || opt_key == "hole_walls_refill_extra"
            || opt_key == "hole_walls_ramp_margin"
            || opt_key == "hole_walls_shortest_level"
            || opt_key == "hole_walls_ramp_piece"
            || opt_key == "hole_walls_thread_flow"
            || opt_key == "continuous_route_crossing_taper"
            || opt_key == "continuous_route_steepness"
            || opt_key == "continuous_route_small_loops"
            || opt_key == "continuous_route_max_seam_move"
            || opt_key == "continuous_route_max_step_move"
            || opt_key == "continuous_route_max_overhang"
            || opt_key == "continuous_route_join_at_infill"
            || opt_key == "continuous_route_seam_without_infill"
            || opt_key == "continuous_route_thin_wall_order"
            || opt_key == "continuous_route_min_joint_flow"
            || std::find(route_tuning_keys().begin(), route_tuning_keys().end(), opt_key) != route_tuning_keys().end()
            || opt_key == "scarf_seam_placement"
            || opt_key == "scarf_seam_only_on_smooth"
            || opt_key == "scarf_seam_start_height"
            || opt_key == "scarf_seam_entire_loop"
            || opt_key == "scarf_seam_length"
            || opt_key == "scarf_seam_max_segment_length"
            || opt_key == "scarf_seam_on_inner_perimeters"
            || opt_key == "seam_preferred_direction"
            || opt_key == "seam_preferred_direction_jitter"
            || opt_key == "support_material_speed"
            || opt_key == "support_material_interface_speed"
            || opt_key == "bridge_speed"
            || opt_key == "external_perimeter_speed"
            || opt_key == "first_internal_perimeter_speed"
            || opt_key == "second_internal_perimeter_speed"
            || opt_key == "first_internal_perimeter_acceleration"
            || opt_key == "second_internal_perimeter_acceleration"
            || opt_key == "combined_layers_cooling"
            || opt_key == "enable_temperature_offsets"
            || opt_key == "temperature_offset_layers"
            || opt_key == "temperature_change_threshold"
            || opt_key == "temperature_wait_for_region_change"
            || opt_key == "external_perimeter_temperature_offset"
            || opt_key == "first_internal_perimeter_temperature_offset"
            || opt_key == "second_internal_perimeter_temperature_offset"
            || opt_key == "perimeter_temperature_offset"
            || opt_key == "infill_temperature_offset"
            || opt_key == "solid_infill_temperature_offset"
            || opt_key == "top_solid_infill_temperature_offset"
            || opt_key == "support_material_temperature_offset"
            || opt_key == "support_material_interface_temperature_offset"
            || opt_key == "bridge_temperature_offset"
            || opt_key == "overhang_perimeter_temperature_offset"
            || opt_key == "gap_fill_temperature_offset"
            || opt_key == "ironing_temperature_offset"
            || opt_key == "small_perimeter_speed"
            || opt_key == "solid_infill_speed"
            || opt_key == "first_layer_infill_speed"
            || opt_key == "top_solid_infill_speed") {
            invalidated |= m_print->invalidate_step(psGCodeExport);
        } else if (
               opt_key == "wipe_into_infill"
            || opt_key == "wipe_into_objects"
            || opt_key == "infill_speed"
            || opt_key == "perimeter_speed") {
            invalidated |= m_print->invalidate_step(psWipeTower);
            invalidated |= m_print->invalidate_step(psGCodeExport);
        } else if (
               opt_key == "enable_dynamic_overhang_speeds"
            || opt_key == "overhang_speed_0"
            || opt_key == "overhang_speed_1"
            || opt_key == "overhang_speed_2"
            || opt_key == "overhang_speed_3") {
            steps.emplace_back(posPerimeters);
        } else {
            // for legacy, if we can't handle this option let's invalidate all steps
            this->invalidate_all_steps();
            invalidated = true;
        }
    }

    sort_remove_duplicates(steps);
    for (PrintObjectStep step : steps)
        invalidated |= this->invalidate_step(step);
    return invalidated;
}

bool PrintObject::invalidate_step(PrintObjectStep step)
{
	bool invalidated = Inherited::invalidate_step(step);
    
    // propagate to dependent steps
    if (step == posPerimeters) {
		invalidated |= this->invalidate_steps({ posPrepareInfill, posInfill, posIroning,  posSupportSpotsSearch, posEstimateCurledExtrusions, posCalculateOverhangingPerimeters });
        invalidated |= m_print->invalidate_steps({ psSkirtBrim });
    } else if (step == posPrepareInfill) {
        invalidated |= this->invalidate_steps({ posInfill, posIroning, posSupportSpotsSearch});
    } else if (step == posInfill) {
        invalidated |= this->invalidate_steps({ posIroning, posSupportSpotsSearch });
        invalidated |= m_print->invalidate_steps({ psSkirtBrim });
    } else if (step == posSlice) {
        invalidated |= this->invalidate_steps({posPerimeters, posPrepareInfill, posInfill, posIroning, posSupportSpotsSearch,
                                               posSupportMaterial, posEstimateCurledExtrusions, posCalculateOverhangingPerimeters});
        invalidated |= m_print->invalidate_steps({ psSkirtBrim });
        m_slicing_params.valid = false;
    } else if (step == posSupportMaterial) {
        invalidated |= m_print->invalidate_steps({ psSkirtBrim,  });
        invalidated |= this->invalidate_steps({ posEstimateCurledExtrusions });
        m_slicing_params.valid = false;
    }

    // The volume of Arachne3D² is a copy of what the other steps made.
    if (step != posArachne3D2)
        invalidated |= Inherited::invalidate_step(posArachne3D2);

    // invalidate alerts step always, since it depends on everything (except supports, but with supports enabled it is skipped anyway.)
    invalidated |= m_print->invalidate_step(psAlertWhenSupportsNeeded);
    // Wipe tower depends on the ordering of extruders, which in turn depends on everything.
    // It also decides about what the wipe_into_infill / wipe_into_object features will do,
    // and that too depends on many of the settings.
    invalidated |= m_print->invalidate_step(psWipeTower);
    // Invalidate G-code export in any case.
    invalidated |= m_print->invalidate_step(psGCodeExport);
    return invalidated;
}

bool PrintObject::invalidate_all_steps()
{
	// First call the "invalidate" functions, which may cancel background processing.
    bool result = Inherited::invalidate_all_steps() | m_print->invalidate_all_steps();
	// Then reset some of the depending values.
	m_slicing_params.valid = false;
	return result;
}

// Called on main thread with stopped or paused background processing to let PrintObject release data for its milestones that were invalidated or canceled.
void PrintObject::cleanup()
{
    if (this->query_reset_dirty_step_unguarded(posInfill))
        this->clear_fills();
    if (this->query_reset_dirty_step_unguarded(posSupportMaterial))
        this->clear_support_layers();
    if (this->query_reset_dirty_step_unguarded(posArachne3D2)) {
        m_arachne_3d2_volume.reset();
        m_arachne_3d2_lanes.reset();
    }
}

void PrintObject::generate_arachne_3d2()
{
    if (this->set_started(posArachne3D2)) {
        m_arachne_3d2_volume.reset();
        m_arachne_3d2_lanes.reset();
        if (Arachne3D2::selected(this->config())) {
            BOOST_LOG_TRIVIAL(debug) << "Arachne3D2: final volume - start";
            const auto throw_if_canceled = [this]() { m_print->throw_if_canceled(); };
            m_arachne_3d2_volume = Arachne3D2::make_volume(*this, throw_if_canceled);
            auto lanes{Arachne3D2::make_lanes(*this, *m_arachne_3d2_volume, throw_if_canceled)};
            Arachne3D2::check_lanes(*this, *m_arachne_3d2_volume, *lanes);
            m_arachne_3d2_lanes = std::move(lanes);
            BOOST_LOG_TRIVIAL(debug) << "Arachne3D2: final volume - end";
        }
        this->set_done(posArachne3D2);
    }
}

// This function analyzes slices of a region (SurfaceCollection slices).
// Each region slice (instance of Surface) is analyzed, whether it is supported or whether it is the top surface.
// Initially all slices are of type stInternal.
// Slices are compared against the top / bottom slices and regions and classified to the following groups:
// stTop          - Part of a region, which is not covered by any upper layer. This surface will be filled with a top solid infill.
// stBottomBridge - Part of a region, which is not fully supported, but it hangs in the air, or it hangs losely on a support or a raft.
// stBottom       - Part of a region, which is not supported by the same region, but it is supported either by another region, or by a soluble interface layer.
// stInternal     - Part of a region, which is supported by the same region type.
// If a part of a region is of stBottom and stTop, the stBottom wins.
void PrintObject::detect_surfaces_type()
{
    BOOST_LOG_TRIVIAL(info) << "Detecting solid surfaces..." << log_memory_info();

    // Interface shells: the intersecting parts are treated as self standing objects supporting each other.
    // Each of the objects will have a full number of top / bottom layers, even if these top / bottom layers
    // are completely hidden inside a collective body of intersecting parts.
    // This is useful if one of the parts is to be dissolved, or if it is transparent and the internal shells
    // should be visible.
    bool spiral_vase      = this->print()->config().spiral_vase.value;
    bool interface_shells = ! spiral_vase && m_config.interface_shells.value;
    size_t num_layers     = spiral_vase ? std::min(size_t(this->printing_region(0).config().bottom_solid_layers), m_layers.size()) : m_layers.size();

    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        BOOST_LOG_TRIVIAL(debug) << "Detecting solid surfaces for region " << region_id << " in parallel - start";
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
        for (Layer *layer : m_layers)
            layer->m_regions[region_id]->export_region_fill_surfaces_to_svg_debug("1_detect_surfaces_type-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

        // If interface shells are allowed, the region->surfaces cannot be overwritten as they may be used by other threads.
        // Cache the result of the following parallel_loop.
        std::vector<Surfaces> surfaces_new;
        if (interface_shells)
            surfaces_new.assign(num_layers, Surfaces());

        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, 
            	spiral_vase ?
            		// In spiral vase mode, reserve the last layer for the top surface if more than 1 layer is planned for the vase bottom.
            		((num_layers > 1) ? num_layers - 1 : num_layers) :
            		// In non-spiral vase mode, go over all layers.
            		m_layers.size()),
            [this, region_id, interface_shells, &surfaces_new](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                // If we have soluble support material, don't bridge. The overhang will be squished against a soluble layer separating
                // the support from the print.
                SurfaceType surface_type_bottom_other =
                    (this->has_support() && m_config.support_material_contact_distance.value == 0) ?
                    stBottom : stBottomBridge;
                for (size_t idx_layer = range.begin(); idx_layer < range.end(); ++ idx_layer) {
                    m_print->throw_if_canceled();
                    // BOOST_LOG_TRIVIAL(trace) << "Detecting solid surfaces for region " << region_id << " and layer " << layer->print_z;
                    Layer       *layer  = m_layers[idx_layer];
                    LayerRegion *layerm = layer->m_regions[region_id];
                    // comparison happens against the *full* slices (considering all regions)
                    // unless internal shells are requested
                    Layer       *upper_layer = (idx_layer + 1 < this->layer_count()) ? m_layers[idx_layer + 1] : nullptr;
                    Layer       *lower_layer = (idx_layer > 0) ? m_layers[idx_layer - 1] : nullptr;
                    // collapse very narrow parts (using the safety offset in the diff is not enough)
                    float        offset = layerm->flow(frExternalPerimeter).scaled_width() / 10.f;

                    // find top surfaces (difference between current surfaces
                    // of current layer and upper one)
                    Surfaces top;
                    if (upper_layer) {
                        ExPolygons upper_slices = interface_shells ? 
                            diff_ex(layerm->slices().surfaces, upper_layer->m_regions[region_id]->slices().surfaces, ApplySafetyOffset::Yes) :
                            diff_ex(layerm->slices().surfaces, upper_layer->lslices, ApplySafetyOffset::Yes);
                        surfaces_append(top, opening_ex(upper_slices, offset), stTop);
                    } else {
                        // if no upper layer, all surfaces of this one are solid
                        // we clone surfaces because we're going to clear the slices collection
                        top = layerm->slices().surfaces;
                        for (Surface &surface : top)
                            surface.surface_type = stTop;
                    }
                    
                    // Find bottom surfaces (difference between current surfaces of current layer and lower one).
                    Surfaces bottom;
                    if (lower_layer) {
#if 0
                        //FIXME Why is this branch failing t\multi.t ?
                        Polygons lower_slices = interface_shells ? 
                            to_polygons(lower_layer->get_region(region_id)->slices.surfaces) : 
                            to_polygons(lower_layer->slices);
                        surfaces_append(bottom,
                            opening_ex(diff(layerm->slices.surfaces, lower_slices, true), offset),
                            surface_type_bottom_other);
#else
                        // Any surface lying on the void is a true bottom bridge (an overhang)
                        surfaces_append(
                            bottom,
                            opening_ex(
                                diff_ex(layerm->slices().surfaces, lower_layer->lslices, ApplySafetyOffset::Yes),
                                offset),
                            surface_type_bottom_other);
                        // if user requested internal shells, we need to identify surfaces
                        // lying on other slices not belonging to this region
                        if (interface_shells) {
                            // non-bridging bottom surfaces: any part of this layer lying 
                            // on something else, excluding those lying on our own region
                            surfaces_append(
                                bottom,
                                opening_ex(
                                    diff_ex(
                                        intersection(layerm->slices().surfaces, lower_layer->lslices), // supported
                                        lower_layer->m_regions[region_id]->slices().surfaces,
                                        ApplySafetyOffset::Yes),
                                    offset),
                                stBottom);
                        }
#endif
                    } else {
                        // if no lower layer, all surfaces of this one are solid
                        // we clone surfaces because we're going to clear the slices collection
                        bottom = layerm->slices().surfaces;
                        for (Surface &surface : bottom)
                            surface.surface_type = stBottom;
                    }
                    
                    // now, if the object contained a thin membrane, we could have overlapping bottom
                    // and top surfaces; let's do an intersection to discover them and consider them
                    // as bottom surfaces (to allow for bridge detection)
                    if (! top.empty() && ! bottom.empty()) {
        //                Polygons overlapping = intersection(to_polygons(top), to_polygons(bottom));
        //                Slic3r::debugf "  layer %d contains %d membrane(s)\n", $layerm->layer->id, scalar(@$overlapping)
        //                    if $Slic3r::debug;
                        Polygons top_polygons = to_polygons(std::move(top));
                        top.clear();
                        surfaces_append(top, diff_ex(top_polygons, bottom), stTop);
                    }

        #ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
                        static int iRun = 0;
                        std::vector<std::pair<Slic3r::ExPolygons, SVG::ExPolygonAttributes>> expolygons_with_attributes;
                        expolygons_with_attributes.emplace_back(std::make_pair(union_ex(top),                             SVG::ExPolygonAttributes("green")));
                        expolygons_with_attributes.emplace_back(std::make_pair(union_ex(bottom),                          SVG::ExPolygonAttributes("brown")));
                        expolygons_with_attributes.emplace_back(std::make_pair(to_expolygons(layerm->slices().surfaces),  SVG::ExPolygonAttributes("black")));
                        SVG::export_expolygons(debug_out_path("1_detect_surfaces_type_%d_region%d-layer_%f.svg", iRun ++, region_id, layer->print_z).c_str(), expolygons_with_attributes);
                    }
        #endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                    
                    // save surfaces to layer
                    Surfaces &surfaces_out = interface_shells ? surfaces_new[idx_layer] : layerm->m_slices.surfaces;
                    Surfaces  surfaces_backup;
                    if (! interface_shells) {
                        surfaces_backup = std::move(surfaces_out);
                        surfaces_out.clear();
                    }
                    const Surfaces &surfaces_prev = interface_shells ? layerm->slices().surfaces : surfaces_backup;

                    // find internal surfaces (difference between top/bottom surfaces and others)
                    {
                        Polygons topbottom = to_polygons(top);
                        polygons_append(topbottom, to_polygons(bottom));
                        surfaces_append(surfaces_out, diff_ex(surfaces_prev, topbottom), stInternal);
                    }

                    surfaces_append(surfaces_out, std::move(top));
                    surfaces_append(surfaces_out, std::move(bottom));
                    
        //            Slic3r::debugf "  layer %d has %d bottom, %d top and %d internal surfaces\n",
        //                $layerm->layer->id, scalar(@bottom), scalar(@top), scalar(@internal) if $Slic3r::debug;

        #ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    layerm->export_region_slices_to_svg_debug("detect_surfaces_type-final");
        #endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                }
            }
        ); // for each layer of a region
        m_print->throw_if_canceled();

        if (interface_shells) {
            // Move surfaces_new to layerm->slices.surfaces
            for (size_t idx_layer = 0; idx_layer < num_layers; ++ idx_layer)
                m_layers[idx_layer]->m_regions[region_id]->m_slices.set(std::move(surfaces_new[idx_layer]));
        }

        if (spiral_vase) {
        	if (num_layers > 1)
	        	// Turn the last bottom layer infill to a top infill, so it will be extruded with a proper pattern.
	        	m_layers[num_layers - 1]->m_regions[region_id]->m_slices.set_type(stTop);
	        for (size_t i = num_layers; i < m_layers.size(); ++ i)
	        	m_layers[i]->m_regions[region_id]->m_slices.set_type(stInternal);
        }

        BOOST_LOG_TRIVIAL(debug) << "Detecting solid surfaces for region " << region_id << " - clipping in parallel - start";
        // Fill in layerm->fill_surfaces by trimming the layerm->slices by the cummulative layerm->fill_surfaces.
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, m_layers.size()),
            [this, region_id](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                for (size_t idx_layer = range.begin(); idx_layer < range.end(); ++ idx_layer) {
                    m_print->throw_if_canceled();
                    LayerRegion *layerm = m_layers[idx_layer]->m_regions[region_id];
                    layerm->slices_to_fill_surfaces_clipped();
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    layerm->export_region_fill_surfaces_to_svg_debug("1_detect_surfaces_type-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                } // for each layer of a region
            });
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Detecting solid surfaces for region " << region_id << " - clipping in parallel - end";
    } // for each this->print->region_count

    // Mark the object to have the region slices classified (typed, which also means they are split based on whether they are supported, bridging, top layers etc.)
    m_typed_slices = true;
}

void PrintObject::process_external_surfaces()
{
    BOOST_LOG_TRIVIAL(info) << "Processing external surfaces..." << log_memory_info();

    // Cached surfaces covered by some extrusion, defining regions, over which the from the surfaces one layer higher are allowed to expand.
    std::vector<Polygons> surfaces_covered;
    // Is there any printing region, that has zero infill? If so, then we don't want the expansion to be performed over the complete voids, but only
    // over voids, which are supported by the layer below.
    bool 				  has_voids = false;
	for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id)
		if (this->printing_region(region_id).config().fill_density == 0) {
			has_voids = true;
			break;
		}
	if (has_voids && m_layers.size() > 1) {
	    // All but stInternal fill surfaces will get expanded and possibly trimmed.
	    std::vector<unsigned char> layer_expansions_and_voids(m_layers.size(), false);
	    for (size_t layer_idx = 1; layer_idx < m_layers.size(); ++ layer_idx) {
	    	const Layer *layer = m_layers[layer_idx];
	    	bool expansions = false;
	    	bool voids      = false;
	    	for (const LayerRegion *layerm : layer->regions()) {
	    		for (const Surface &surface : layerm->fill_surfaces()) {
	    			if (surface.surface_type == stInternal)
	    				voids = true;
	    			else
	    				expansions = true;
	    			if (voids && expansions) {
	    				layer_expansions_and_voids[layer_idx] = true;
	    				goto end;
	    			}
	    		}
	    	}
		end:;
		}
	    BOOST_LOG_TRIVIAL(debug) << "Collecting surfaces covered with extrusions in parallel - start";
	    surfaces_covered.resize(m_layers.size() - 1, Polygons());
    	auto unsupported_width = - float(scale_(0.3 * EXTERNAL_INFILL_MARGIN));
	    tbb::parallel_for(
	        tbb::blocked_range<size_t>(0, m_layers.size() - 1),
	        [this, &surfaces_covered, &layer_expansions_and_voids, unsupported_width](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
	            for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx)
	            	if (layer_expansions_and_voids[layer_idx + 1]) {
                        // Layer above is partially filled with solid infill (top, bottom, bridging...),
                        // while some sparse inill regions are empty (0% infill).
		                m_print->throw_if_canceled();
		                Polygons voids;
		                for (const LayerRegion *layerm : m_layers[layer_idx]->regions()) {
		                	if (layerm->region().config().fill_density.value == 0.)
		                		for (const Surface &surface : layerm->fill_surfaces())
		                			// Shrink the holes, let the layer above expand slightly inside the unsupported areas.
		                			polygons_append(voids, offset(surface.expolygon, unsupported_width));
		                }
		                surfaces_covered[layer_idx] = diff(m_layers[layer_idx]->lslices, voids);
	            	}
	        }
	    );
	    m_print->throw_if_canceled();
	    BOOST_LOG_TRIVIAL(debug) << "Collecting surfaces covered with extrusions in parallel - end";
	}

	for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        BOOST_LOG_TRIVIAL(debug) << "Processing external surfaces for region " << region_id << " in parallel - start";
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, m_layers.size()),
            [this, &surfaces_covered, region_id](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                    m_print->throw_if_canceled();
                    // BOOST_LOG_TRIVIAL(trace) << "Processing external surface, layer" << m_layers[layer_idx]->print_z;
                    m_layers[layer_idx]->get_region(int(region_id))->process_external_surfaces(
                        // lower layer
                    	(layer_idx == 0) ? nullptr : m_layers[layer_idx - 1],
                        // lower layer polygons with density > 0%
                    	(layer_idx == 0 || surfaces_covered.empty() || surfaces_covered[layer_idx - 1].empty()) ? nullptr : &surfaces_covered[layer_idx - 1]);
                }
            }
        );
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Processing external surfaces for region " << region_id << " in parallel - end";
    }

    if (this->has_raft() && ! m_layers.empty()) {
        // Adjust bridge direction of 1st object layer over raft to be perpendicular to the raft contact layer direction.
        Layer &layer = *m_layers.front();
        assert(layer.id() > 0);
        for (LayerRegion *layerm : layer.regions())
            for (Surface &fill : layerm->m_fill_surfaces)
                fill.bridge_angle = -1;
    }
} // void PrintObject::process_external_surfaces()

void PrintObject::discover_vertical_shells()
{
    BOOST_LOG_TRIVIAL(info) << "Discovering vertical shells..." << log_memory_info();

    struct DiscoverVerticalShellsCacheEntry
    {
        // Collected polygons, offsetted
        Polygons    top_surfaces;
        Polygons    bottom_surfaces;
        Polygons    holes;
    };
    bool     spiral_vase      = this->print()->config().spiral_vase.value;
    size_t   num_layers       = spiral_vase ? std::min(size_t(this->printing_region(0).config().bottom_solid_layers), m_layers.size()) : m_layers.size();
    std::vector<DiscoverVerticalShellsCacheEntry> cache_top_botom_regions(num_layers, DiscoverVerticalShellsCacheEntry());
    bool top_bottom_surfaces_all_regions = this->num_printing_regions() > 1 && ! m_config.interface_shells.value;
//    static constexpr const float top_bottom_expansion_coeff = 1.05f;
    // Just a tiny fraction of an infill extrusion width to merge neighbor regions reliably.
    static constexpr const float top_bottom_expansion_coeff = 0.05f;
    if (top_bottom_surfaces_all_regions) {
        // This is a multi-material print and interface_shells are disabled, meaning that the vertical shell thickness
        // is calculated over all materials.
        // Is the "ensure vertical wall thickness" applicable to any region?
        bool has_extra_layers = false;
        for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
            const PrintRegionConfig &config = this->printing_region(region_id).config();
            if (config.ensure_vertical_shell_thickness.value == EnsureVerticalShellThickness::Enabled || config.ensure_vertical_shell_thickness.value == EnsureVerticalShellThickness::Partial) {
                has_extra_layers = true;
                break;
            }
        }

        if (!has_extra_layers) {
            // The "ensure vertical wall thickness" feature is not applicable to any of the regions. Quit.
            return;
        }

        BOOST_LOG_TRIVIAL(debug) << "Discovering vertical shells in parallel - start : cache top / bottom";
        //FIXME Improve the heuristics for a grain size.
        size_t grain_size = std::max(num_layers / 16, size_t(1));
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, num_layers, grain_size),
            [this, &cache_top_botom_regions](const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                const std::initializer_list<SurfaceType> surfaces_bottom { stBottom, stBottomBridge };
                const size_t num_regions = this->num_printing_regions();
                for (size_t idx_layer = range.begin(); idx_layer < range.end(); ++ idx_layer) {
                    m_print->throw_if_canceled();
                    const Layer                      &layer = *m_layers[idx_layer];
                    DiscoverVerticalShellsCacheEntry &cache = cache_top_botom_regions[idx_layer];
                    // Simulate single set of perimeters over all merged regions.
                    float                             perimeter_offset = 0.f;
                    float                             perimeter_min_spacing = FLT_MAX;
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    static size_t debug_idx = 0;
                    ++ debug_idx;
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                    for (size_t region_id = 0; region_id < num_regions; ++ region_id) {
                        LayerRegion &layerm               = *layer.m_regions[region_id];
                        float        top_bottom_expansion = float(layerm.flow(frSolidInfill).scaled_spacing()) * top_bottom_expansion_coeff;
                        // Top surfaces.
                        append(cache.top_surfaces, offset(layerm.slices().filter_by_type(stTop), top_bottom_expansion));
//                        append(cache.top_surfaces, offset(layerm.fill_surfaces().filter_by_type(stTop), top_bottom_expansion));
                        // Bottom surfaces.
                        append(cache.bottom_surfaces, offset(layerm.slices().filter_by_types(surfaces_bottom), top_bottom_expansion));
//                        append(cache.bottom_surfaces, offset(layerm.fill_surfaces().filter_by_types(surfaces_bottom), top_bottom_expansion));
                        // Calculate the maximum perimeter offset as if the slice was extruded with a single extruder only.
                        // First find the maxium number of perimeters per region slice.
                        unsigned int perimeters = 0;
                        for (const Surface &s : layerm.slices())
                            perimeters = std::max<unsigned int>(perimeters, s.extra_perimeters);
                        perimeters += layerm.region().config().perimeters.value;
                        // Then calculate the infill offset.
                        if (perimeters > 0) {
                            Flow extflow = layerm.flow(frExternalPerimeter);
                            Flow firstintflow = layerm.flow(frFirstInternalPerimeter);
                            Flow secondintflow = layerm.flow(frSecondInternalPerimeter);
                            Flow flow    = layerm.flow(frPerimeter);
                            float extra_spacing = 0.f;
                            if (perimeters >= 2) extra_spacing += firstintflow.scaled_spacing();
                            if (perimeters >= 3) extra_spacing += secondintflow.scaled_spacing();
                            if (perimeters > 3)  extra_spacing += (float(perimeters) - 3.f) * flow.scaled_spacing();
                            perimeter_offset = std::max(perimeter_offset,
                                0.5f * float(extflow.scaled_width() + extflow.scaled_spacing()) + extra_spacing);
                            float min_internal_spacing = float(flow.scaled_spacing());
                            if (perimeters >= 2) min_internal_spacing = std::min(min_internal_spacing, float(firstintflow.scaled_spacing()));
                            if (perimeters >= 3) min_internal_spacing = std::min(min_internal_spacing, float(secondintflow.scaled_spacing()));
                            perimeter_min_spacing = std::min(perimeter_min_spacing, std::min(float(extflow.scaled_spacing()), min_internal_spacing));
                        }
                        polygons_append(cache.holes, to_polygons(layerm.fill_expolygons()));
                    }
                    // Save some computing time by reducing the number of polygons.
                    cache.top_surfaces    = union_(cache.top_surfaces);
                    cache.bottom_surfaces = union_(cache.bottom_surfaces);
                    // For a multi-material print, simulate perimeter / infill split as if only a single extruder has been used for the whole print.
                    if (perimeter_offset > 0.) {
                        // The layer.lslices are forced to merge by expanding them first.
                        polygons_append(cache.holes, offset2(layer.lslices, 0.3f * perimeter_min_spacing, - perimeter_offset - 0.3f * perimeter_min_spacing));
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                        {
                            Slic3r::SVG svg(debug_out_path("discover_vertical_shells-extra-holes-%d.svg", debug_idx), get_extents(layer.lslices));
                            svg.draw(layer.lslices, "blue");
                            svg.draw(union_ex(cache.holes), "red");
                            svg.draw_outline(union_ex(cache.holes), "black", "blue", scale_(0.05));
                            svg.Close(); 
                        }
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                    }
                    cache.holes = union_(cache.holes);
                }
            });
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Discovering vertical shells in parallel - end : cache top / bottom";
    }

    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        const PrintRegion &region = this->printing_region(region_id);
        if (region.config().ensure_vertical_shell_thickness.value != EnsureVerticalShellThickness::Enabled && region.config().ensure_vertical_shell_thickness.value != EnsureVerticalShellThickness::Partial) {
            // This region will be handled by discover_horizontal_shells().
            continue;
        }

        //FIXME Improve the heuristics for a grain size.
        size_t grain_size = std::max(num_layers / 16, size_t(1));

        if (! top_bottom_surfaces_all_regions) {
            // This is either a single material print, or a multi-material print and interface_shells are enabled, meaning that the vertical shell thickness
            // is calculated over a single material.
            BOOST_LOG_TRIVIAL(debug) << "Discovering vertical shells for region " << region_id << " in parallel - start : cache top / bottom";
            tbb::parallel_for(
                tbb::blocked_range<size_t>(0, num_layers, grain_size),
                [this, region_id, &cache_top_botom_regions](const tbb::blocked_range<size_t>& range) {
                    PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                    const std::initializer_list<SurfaceType> surfaces_bottom { stBottom, stBottomBridge };
                    for (size_t idx_layer = range.begin(); idx_layer < range.end(); ++ idx_layer) {
                        m_print->throw_if_canceled();
                        Layer       &layer                = *m_layers[idx_layer];
                        LayerRegion &layerm               = *layer.m_regions[region_id];
                        float        top_bottom_expansion = float(layerm.flow(frSolidInfill).scaled_spacing()) * top_bottom_expansion_coeff;
                        // Top surfaces.
                        auto &cache = cache_top_botom_regions[idx_layer];
                        cache.top_surfaces = offset(layerm.slices().filter_by_type(stTop), top_bottom_expansion);
//                        append(cache.top_surfaces, offset(layerm.fill_surfaces().filter_by_type(stTop), top_bottom_expansion));
                        // Bottom surfaces.
                        cache.bottom_surfaces = offset(layerm.slices().filter_by_types(surfaces_bottom), top_bottom_expansion);
//                        append(cache.bottom_surfaces, offset(layerm.fill_surfaces().filter_by_types(surfaces_bottom), top_bottom_expansion));
                        // Holes over all regions. Only collect them once, they are valid for all region_id iterations.
                        if (cache.holes.empty()) {
                            for (size_t region_id = 0; region_id < layer.regions().size(); ++ region_id)
                                polygons_append(cache.holes, to_polygons(layer.regions()[region_id]->fill_expolygons()));
                        }
                    }
                });
            m_print->throw_if_canceled();
            BOOST_LOG_TRIVIAL(debug) << "Discovering vertical shells for region " << region_id << " in parallel - end : cache top / bottom";
        }

        BOOST_LOG_TRIVIAL(debug) << "Discovering vertical shells for region " << region_id << " in parallel - start : ensure vertical wall thickness";
        grain_size = 1;
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, num_layers, grain_size),
            [this, region_id, &cache_top_botom_regions]
            (const tbb::blocked_range<size_t>& range) {
                PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                // printf("discover_vertical_shells from %d to %d\n", range.begin(), range.end());
                for (size_t idx_layer = range.begin(); idx_layer < range.end(); ++ idx_layer) {
                    m_print->throw_if_canceled();
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
        			static size_t debug_idx = 0;
        			++ debug_idx;
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

                    Layer       	        *layer          = m_layers[idx_layer];
                    LayerRegion 	        *layerm         = layer->m_regions[region_id];
                    const PrintRegionConfig &region_config  = layerm->region().config();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    layerm->export_region_slices_to_svg_debug("3_discover_vertical_shells-initial");
                    layerm->export_region_fill_surfaces_to_svg_debug("3_discover_vertical_shells-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

                    Flow         solid_infill_flow   = layerm->flow(frSolidInfill);
                    coord_t      infill_line_spacing = solid_infill_flow.scaled_spacing(); 
                    // Find a union of perimeters below / above this surface to guarantee a minimum shell thickness.
                    Polygons shell;
                    Polygons holes;
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    ExPolygons shell_ex;
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                    float min_perimeter_infill_spacing = float(infill_line_spacing) * 1.05f;
#if 0
// #ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
        				Slic3r::SVG svg_cummulative(debug_out_path("discover_vertical_shells-perimeters-before-union-run%d.svg", debug_idx), this->bounding_box());
                        for (int n = (int)idx_layer - n_extra_bottom_layers; n <= (int)idx_layer + n_extra_top_layers; ++ n) {
                            if (n < 0 || n >= (int)m_layers.size())
                                continue;
                            ExPolygons &expolys = m_layers[n]->perimeter_expolygons;
                            for (size_t i = 0; i < expolys.size(); ++ i) {
        						Slic3r::SVG svg(debug_out_path("discover_vertical_shells-perimeters-before-union-run%d-layer%d-expoly%d.svg", debug_idx, n, i), get_extents(expolys[i]));
                                svg.draw(expolys[i]);
                                svg.draw_outline(expolys[i].contour, "black", scale_(0.05));
                                svg.draw_outline(expolys[i].holes, "blue", scale_(0.05));
                                svg.Close();

                                svg_cummulative.draw(expolys[i]);
                                svg_cummulative.draw_outline(expolys[i].contour, "black", scale_(0.05));
                                svg_cummulative.draw_outline(expolys[i].holes, "blue", scale_(0.05));
                            }
                        }
                    }
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
			        polygons_append(holes, cache_top_botom_regions[idx_layer].holes);
                    auto combine_holes = [&holes](const Polygons &holes2) {
                        if (holes.empty() || holes2.empty())
                            holes.clear();
                        else
                            holes = intersection(holes, holes2);
                    };
                    auto combine_shells = [&shell](const Polygons &shells2) {
                        if (shell.empty())
                            shell = std::move(shells2);
                        else if (! shells2.empty()) {
                            polygons_append(shell, shells2);
                            // Running the union_ using the Clipper library piece by piece is cheaper 
                            // than running the union_ all at once.
                            shell = union_(shell);
                        }
                    };
                    static constexpr const bool one_more_layer_below_top_bottom_surfaces = false;
			        if (int n_top_layers = region_config.top_solid_layers.value; n_top_layers > 0) {
                        // Gather top regions projected to this layer.
                        coordf_t print_z = layer->print_z;
                        int i = int(idx_layer) + 1;
                        int itop = int(idx_layer) + n_top_layers;
                        bool at_least_one_top_projected = false;
	                    for (; i < int(cache_top_botom_regions.size()) &&
	                         (i < itop || m_layers[i]->print_z - print_z < region_config.top_solid_min_thickness - EPSILON);
	                        ++ i) {
                            at_least_one_top_projected = true;
	                        const DiscoverVerticalShellsCacheEntry &cache = cache_top_botom_regions[i];
                            if (region_config.ensure_vertical_shell_thickness.value != EnsureVerticalShellThickness::Partial) {
                                combine_holes(cache.holes);
                            }

                            combine_shells(cache.top_surfaces);
	                    }
                        if (!at_least_one_top_projected && i < int(cache_top_botom_regions.size())) {
                            // Lets consider this a special case - with only 1 top solid and minimal shell thickness settings, the
                            // boundaries of solid layers are not anchored over/under perimeters, so lets fix it by adding at least one
                            // perimeter width of area
                            Polygons anchor_area = intersection(expand(cache_top_botom_regions[idx_layer].top_surfaces,
                                                                       layerm->flow(frExternalPerimeter).scaled_spacing()),
                                                                to_polygons(m_layers[i]->lslices));
                            combine_shells(anchor_area);
                        }

                        if (one_more_layer_below_top_bottom_surfaces)
                            if (i < int(cache_top_botom_regions.size()) &&
                                (i <= itop || m_layers[i]->bottom_z() - print_z < region_config.top_solid_min_thickness - EPSILON))
                                combine_holes(cache_top_botom_regions[i].holes);
	                }
	                if (int n_bottom_layers = region_config.bottom_solid_layers.value; n_bottom_layers > 0) {
                        // Gather bottom regions projected to this layer.
                        coordf_t bottom_z = layer->bottom_z();
                        int i = int(idx_layer) - 1;
                        int ibottom = int(idx_layer) - n_bottom_layers;
                        bool at_least_one_bottom_projected = false;
	                    for (; i >= 0 &&
	                         (i > ibottom || bottom_z - m_layers[i]->bottom_z() < region_config.bottom_solid_min_thickness - EPSILON);
	                        -- i) {
                                at_least_one_bottom_projected = true;
	                        const DiscoverVerticalShellsCacheEntry &cache = cache_top_botom_regions[i];
                            if (region_config.ensure_vertical_shell_thickness.value != EnsureVerticalShellThickness::Partial) {
                                combine_holes(cache.holes);
                            }

                            combine_shells(cache.bottom_surfaces);
	                    }

                        if (!at_least_one_bottom_projected && i >= 0) {
                            Polygons anchor_area = intersection(expand(cache_top_botom_regions[idx_layer].bottom_surfaces,
                                                                       layerm->flow(frExternalPerimeter).scaled_spacing()),
                                                                to_polygons(m_layers[i]->lslices));
                            combine_shells(anchor_area);
                        }

                        if (one_more_layer_below_top_bottom_surfaces)
                            if (i >= 0 &&
                                (i > ibottom || bottom_z - m_layers[i]->print_z < region_config.bottom_solid_min_thickness - EPSILON))
                                combine_holes(cache_top_botom_regions[i].holes);
	                }
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
        				Slic3r::SVG svg(debug_out_path("discover_vertical_shells-perimeters-before-union-%d.svg", debug_idx), get_extents(shell));
                        svg.draw(shell);
                        svg.draw_outline(shell, "black", scale_(0.05));
                        svg.Close(); 
                    }
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
#if 0
//                    shell = union_(shell, true);
                    shell = union_(shell, false); 
#endif
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    shell_ex = union_safety_offset_ex(shell);
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

                    //if (shell.empty())
                    //    continue;

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
                        Slic3r::SVG svg(debug_out_path("discover_vertical_shells-perimeters-after-union-%d.svg", debug_idx), get_extents(shell));
                        svg.draw(shell_ex);
                        svg.draw_outline(shell_ex, "black", "blue", scale_(0.05));
                        svg.Close();  
                    }
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
                        Slic3r::SVG svg(debug_out_path("discover_vertical_shells-internal-wshell-%d.svg", debug_idx), get_extents(shell));
                        svg.draw(layerm->fill_surfaces().filter_by_type(stInternal), "yellow", 0.5);
                        svg.draw_outline(layerm->fill_surfaces().filter_by_type(stInternal), "black", "blue", scale_(0.05));
                        svg.draw(shell_ex, "blue", 0.5);
                        svg.draw_outline(shell_ex, "black", "blue", scale_(0.05));
                        svg.Close();
                    } 
                    {
                        Slic3r::SVG svg(debug_out_path("discover_vertical_shells-internalvoid-wshell-%d.svg", debug_idx), get_extents(shell));
                        svg.draw(layerm->fill_surfaces().filter_by_type(stInternalVoid), "yellow", 0.5);
                        svg.draw_outline(layerm->fill_surfaces().filter_by_type(stInternalVoid), "black", "blue", scale_(0.05));
                        svg.draw(shell_ex, "blue", 0.5);
                        svg.draw_outline(shell_ex, "black", "blue", scale_(0.05));
                        svg.Close();
                    } 
                    {
                        Slic3r::SVG svg(debug_out_path("discover_vertical_shells-internalsolid-wshell-%d.svg", debug_idx), get_extents(shell));
                        svg.draw(layerm->fill_surfaces().filter_by_type(stInternalSolid), "yellow", 0.5);
                        svg.draw_outline(layerm->fill_surfaces().filter_by_type(stInternalSolid), "black", "blue", scale_(0.05));
                        svg.draw(shell_ex, "blue", 0.5);
                        svg.draw_outline(shell_ex, "black", "blue", scale_(0.05));
                        svg.Close();
                    } 
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

                    // Trim the shells region by the internal & internal void surfaces.
                    const Polygons    polygonsInternal = to_polygons(layerm->fill_surfaces().filter_by_types({ stInternal, stInternalVoid, stInternalSolid }));
                    shell = intersection(shell, polygonsInternal, ApplySafetyOffset::Yes);
                    polygons_append(shell, diff(polygonsInternal, holes));
                    if (shell.empty())
                        continue;

                    // Append the internal solids, so they will be merged with the new ones.
                    polygons_append(shell, to_polygons(layerm->fill_surfaces().filter_by_type(stInternalSolid)));

                    // These regions will be filled by a rectilinear full infill. Currently this type of infill
                    // only fills regions, which fit at least a single line. To avoid gaps in the sparse infill,
                    // make sure that this region does not contain parts narrower than the infill spacing width.
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    Polygons shell_before = shell;
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
                    ExPolygons regularized_shell;
                    {
                        // Open to remove (filter out) regions narrower than a bit less than an infill extrusion line width.
                        // Such narrow regions are difficult to fill in with a gap fill algorithm (or Arachne), however they are most likely
                        // not needed for print stability / quality.
                        const float narrow_ensure_vertical_wall_thickness_region_radius = 0.5f * 0.65f * min_perimeter_infill_spacing;
                        // Then close gaps narrower than 1.2 * line width, such gaps are difficult to fill in with sparse infill,
                        // thus they will be merged into the solid infill.
                        const float narrow_sparse_infill_region_radius                  = 0.5f * 1.2f * min_perimeter_infill_spacing;
                        // Finally expand the infill a bit to remove tiny gaps between solid infill and the other regions.
                        const float tiny_overlap_radius                                 = 0.2f        * min_perimeter_infill_spacing;
                        regularized_shell = shrink_ex(offset2_ex(union_ex(shell),
                            // Open to remove (filter out) regions narrower than an infill extrusion line width.
                            -narrow_ensure_vertical_wall_thickness_region_radius,
                            // Then close gaps narrower than 1.2 * line width, such gaps are difficult to fill in with sparse infill.
                            narrow_ensure_vertical_wall_thickness_region_radius + narrow_sparse_infill_region_radius, ClipperLib::jtSquare),
                            // Finally expand the infill a bit to remove tiny gaps between solid infill and the other regions.
                            narrow_sparse_infill_region_radius - tiny_overlap_radius, ClipperLib::jtSquare);

                        Polygons object_volume;
                        Polygons internal_volume;
                        {
                            Polygons shrinked_bottom_slice = idx_layer > 0 ? to_polygons(m_layers[idx_layer - 1]->lslices) : Polygons{};
                            Polygons shrinked_upper_slice  = (idx_layer + 1) < m_layers.size() ?
                                                                 to_polygons(m_layers[idx_layer + 1]->lslices) :
                                                                 Polygons{};
                            object_volume = intersection(shrinked_bottom_slice, shrinked_upper_slice);
                            internal_volume = closing(polygonsInternal, float(SCALED_EPSILON));
                        }

                        // The regularization operation may cause scattered tiny drops on the smooth parts of the model, filter them out
                        // If the region checks both following conditions, it is removed:
                        //   1. the area is very small,
                        //      OR the area is quite small and it is fully wrapped in model (not visible)
                        //      the in-model condition is there due to small sloping surfaces, e.g. top of the hull of the benchy
                        //   2. the area does not fully cover an internal polygon
                        //         This is there mainly for a very thin parts, where the solid layers would be missing if the part area is quite small
                        regularized_shell.erase(std::remove_if(regularized_shell.begin(), regularized_shell.end(),
                                                               [&internal_volume, &min_perimeter_infill_spacing,
                                                                &object_volume](const ExPolygon &p) {
                                                                   return (p.area() < min_perimeter_infill_spacing * scaled(1.5) ||
                                                                           (p.area() < min_perimeter_infill_spacing * scaled(8.0) &&
                                                                            diff(to_polygons(p), object_volume).empty())) &&
                                                                          diff(internal_volume,
                                                                               expand(to_polygons(p), min_perimeter_infill_spacing))
                                                                                  .size() >= internal_volume.size();
                                                               }),
                                                regularized_shell.end());
                    }
                    if (regularized_shell.empty())
                        continue;

                    ExPolygons new_internal_solid = intersection_ex(polygonsInternal, regularized_shell);
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
                        Slic3r::SVG svg(debug_out_path("discover_vertical_shells-regularized-%d.svg", debug_idx), get_extents(shell_before));
                        // Source shell.
                        svg.draw(union_safety_offset_ex(shell_before));
                        // Shell trimmed to the internal surfaces.
                        svg.draw_outline(union_safety_offset_ex(shell), "black", "blue", scale_(0.05));
                        // Regularized infill region.
                        svg.draw_outline(new_internal_solid, "red", "magenta", scale_(0.05));
                        svg.Close();  
                    }
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

                    // Trim the internal & internalvoid by the shell.
                    Slic3r::ExPolygons new_internal = diff_ex(layerm->fill_surfaces().filter_by_type(stInternal), regularized_shell);
                    Slic3r::ExPolygons new_internal_void = diff_ex(layerm->fill_surfaces().filter_by_type(stInternalVoid), regularized_shell);

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
                    {
                        SVG::export_expolygons(debug_out_path("discover_vertical_shells-new_internal-%d.svg", debug_idx), get_extents(shell), new_internal, "black", "blue", scale_(0.05));
        				SVG::export_expolygons(debug_out_path("discover_vertical_shells-new_internal_void-%d.svg", debug_idx), get_extents(shell), new_internal_void, "black", "blue", scale_(0.05));
        				SVG::export_expolygons(debug_out_path("discover_vertical_shells-new_internal_solid-%d.svg", debug_idx), get_extents(shell), new_internal_solid, "black", "blue", scale_(0.05));
                    }
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

                    // Assign resulting internal surfaces to layer.
                    layerm->m_fill_surfaces.keep_types({ stTop, stBottom, stBottomBridge });
                    layerm->m_fill_surfaces.append(new_internal,       stInternal);
                    layerm->m_fill_surfaces.append(new_internal_void,  stInternalVoid);
                    layerm->m_fill_surfaces.append(new_internal_solid, stInternalSolid);
                } // for each layer
            });
        m_print->throw_if_canceled();
        BOOST_LOG_TRIVIAL(debug) << "Discovering vertical shells for region " << region_id << " in parallel - end";

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
		for (size_t idx_layer = 0; idx_layer < m_layers.size(); ++idx_layer) {
			LayerRegion *layerm = m_layers[idx_layer]->get_region(region_id);
			layerm->export_region_slices_to_svg_debug("3_discover_vertical_shells-final");
			layerm->export_region_fill_surfaces_to_svg_debug("3_discover_vertical_shells-final");
		}
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
    } // for each region
} // void PrintObject::discover_vertical_shells()

// #define DEBUG_BRIDGE_OVER_INFILL
#ifdef DEBUG_BRIDGE_OVER_INFILL
template<typename T> void debug_draw(std::string name, const T& a, const T& b, const T& c, const T& d)
{
    std::vector<std::string> colors = {"red", "green", "blue", "orange"};
    BoundingBox              bbox   = get_extents(a);
    bbox.merge(get_extents(b));
    bbox.merge(get_extents(c));
    bbox.merge(get_extents(d));
    bbox.offset(scale_(1.));
    ::Slic3r::SVG svg(debug_out_path(name.c_str()).c_str(), bbox);   
    svg.draw(a, colors[0], scale_(0.3));
    svg.draw(b, colors[1], scale_(0.23));
    svg.draw(c, colors[2], scale_(0.16));
    svg.draw(d, colors[3], scale_(0.10));
    svg.Close();
}
#endif

// This method applies bridge flow to the first internal solid layer above sparse infill.
void PrintObject::bridge_over_infill()
{
    BOOST_LOG_TRIVIAL(info) << "Bridge over infill - Start" << log_memory_info();

    struct CandidateSurface
    {
        CandidateSurface(const Surface     *original_surface,
                         int                layer_index,
                         Polygons           new_polys,
                         const LayerRegion *region,
                         double             bridge_angle)
            : original_surface(original_surface)
            , layer_index(layer_index)
            , new_polys(new_polys)
            , region(region)
            , bridge_angle(bridge_angle)
        {}
        const Surface     *original_surface;
        int                layer_index;
        Polygons           new_polys;
        const LayerRegion *region;
        double             bridge_angle;
    };

    std::map<size_t, std::vector<CandidateSurface>> surfaces_by_layer;

    // SECTION to gather and filter surfaces for expanding, and then cluster them by layer
    {
        tbb::concurrent_vector<CandidateSurface> candidate_surfaces;
        tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = static_cast<const PrintObject *>(this),
                                                                                 &candidate_surfaces](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
                const Layer *layer = po->get_layer(lidx);
                if (layer->lower_layer == nullptr) {
                    continue;
                }
                double spacing = layer->regions().front()->flow(frSolidInfill).scaled_spacing();
                // unsupported area will serve as a filter for polygons worth bridging.
                Polygons   unsupported_area;
                Polygons   lower_layer_solids;
                for (const LayerRegion *region : layer->lower_layer->regions()) {
                    Polygons fill_polys = to_polygons(region->fill_expolygons());
                    // initially consider the whole layer unsupported, but also gather solid layers to later cut off supported parts
                    unsupported_area.insert(unsupported_area.end(), fill_polys.begin(), fill_polys.end());
                    for (const Surface &surface : region->fill_surfaces()) {
                        if (surface.surface_type != stInternal || region->region().config().fill_density.value == 100) {
                            Polygons p = to_polygons(surface.expolygon);
                            lower_layer_solids.insert(lower_layer_solids.end(), p.begin(), p.end());
                        }
                    }
                }
                unsupported_area = closing(unsupported_area, float(SCALED_EPSILON));
                // By expanding the lower layer solids, we avoid making bridges from the tiny internal overhangs that are (very likely) supported by previous layer solids
                // NOTE that we cannot filter out polygons worth bridging by their area, because sometimes there is a very small internal island that will grow into large hole
                lower_layer_solids = shrink(lower_layer_solids, 1 * spacing); // first remove thin regions that will not support anything
                lower_layer_solids = expand(lower_layer_solids, (1 + 3) * spacing); // then expand back (opening), and further for parts supported by internal solids
                // By shrinking the unsupported area, we avoid making bridges from narrow ensuring region along perimeters.
                unsupported_area   = shrink(unsupported_area, 3 * spacing);
                unsupported_area   = diff(unsupported_area, lower_layer_solids);

                for (const LayerRegion *region : layer->regions()) {
                    SurfacesPtr region_internal_solids = region->fill_surfaces().filter_by_type(stInternalSolid);
                    for (const Surface *s : region_internal_solids) {
                        Polygons unsupported         = intersection(to_polygons(s->expolygon), unsupported_area);
                        // The following flag marks those surfaces, which overlap with unuspported area, but at least part of them is supported. 
                        // These regions can be filtered by area, because they for sure are touching solids on lower layers, and it does not make sense to bridge their tiny overhangs 
                        bool     partially_supported = area(unsupported) < area(to_polygons(s->expolygon)) - EPSILON;
                        if (!unsupported.empty() && (!partially_supported || area(unsupported) > 3 * 3 * spacing * spacing)) {
                            Polygons worth_bridging = intersection(to_polygons(s->expolygon), expand(unsupported, 4 * spacing));
                            // after we extracted the part worth briding, we go over the leftovers and merge the tiny ones back, to not brake the surface too much
                            for (const Polygon& p : diff(to_polygons(s->expolygon), expand(worth_bridging, spacing))) {
                                double area = p.area();
                                if (area < spacing * scale_(12.0) && area > spacing * spacing) {
                                    worth_bridging.push_back(p);
                                }
                            }
                            worth_bridging = intersection(closing(worth_bridging, float(SCALED_EPSILON)), s->expolygon);
                            candidate_surfaces.push_back(CandidateSurface(s, lidx, worth_bridging, region, 0));

#ifdef DEBUG_BRIDGE_OVER_INFILL
                            debug_draw(std::to_string(lidx) + "_candidate_surface_" + std::to_string(area(s->expolygon)),
                                       to_lines(region->layer()->lslices), to_lines(s->expolygon), to_lines(worth_bridging),
                                       to_lines(unsupported_area));
#endif
#ifdef DEBUG_BRIDGE_OVER_INFILL
                            debug_draw(std::to_string(lidx) + "_candidate_processing_" + std::to_string(area(unsupported)),
                                       to_lines(unsupported), to_lines(intersection(to_polygons(s->expolygon), expand(unsupported, 5 * spacing))), 
                                       to_lines(diff(to_polygons(s->expolygon), expand(worth_bridging, spacing))),
                                       to_lines(unsupported_area));
#endif
                        }
                    }
                }
            }
        });

        for (const CandidateSurface &c : candidate_surfaces) {
            surfaces_by_layer[c.layer_index].push_back(c);
        }
    }

    // LIGHTNING INFILL SECTION - If lightning infill is used somewhere, we check the areas that are going to be bridges, and those that rely on the 
    // lightning infill under them get expanded. This somewhat helps to ensure that most of the extrusions are anchored to the lightning infill at the ends.
    // It requires modifying this instance of print object in a specific way, so that we do not invalidate the pointers in our surfaces_by_layer structure.
    bool has_lightning_infill = false;
    for (size_t i = 0; i < this->num_printing_regions(); i++) {
        if (this->printing_region(i).config().fill_pattern == ipLightning) {
            has_lightning_infill = true;
            break;
        }
    }
    if (has_lightning_infill) {
        // Prepare backup data for the Layer Region infills. Before modfiyng the layer region, we backup its fill surfaces by moving! them into this map.
        // then a copy is created, modifiyed and passed to lightning infill generator. After generator is created, we restore the original state of the fills
        // again by moving the data from this map back to the layer regions. This ensures that pointers to surfaces stay valid.
        std::map<size_t, std::map<const LayerRegion *, SurfaceCollection>> backup_surfaces;
        for (size_t lidx = 0; lidx < this->layer_count(); lidx++) {
            backup_surfaces[lidx] = {};
        }

        tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = this, &backup_surfaces,
                                                                                 &surfaces_by_layer](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
                if (surfaces_by_layer.find(lidx) == surfaces_by_layer.end())
                    continue;

                Layer       *layer       = po->get_layer(lidx);
                const Layer *lower_layer = layer->lower_layer;
                if (lower_layer == nullptr)
                    continue;

                Polygons lightning_fill;
                for (const LayerRegion *region : lower_layer->regions()) {
                    if (region->region().config().fill_pattern == ipLightning) {
                        Polygons lf = to_polygons(region->fill_surfaces().filter_by_type(stInternal));
                        lightning_fill.insert(lightning_fill.end(), lf.begin(), lf.end());
                    }
                }

                if (lightning_fill.empty())
                    continue;

                for (LayerRegion *region : layer->regions()) {
                    backup_surfaces[lidx][region] = std::move(
                        region->m_fill_surfaces); // Make backup copy by move!! so that pointers in candidate surfaces stay valid
                    // Copy the surfaces back, this will make copy, but we will later discard it anyway
                    region->m_fill_surfaces = backup_surfaces[lidx][region];
                }

                for (LayerRegion *region : layer->regions()) {
                    ExPolygons sparse_infill = to_expolygons(region->fill_surfaces().filter_by_type(stInternal));
                    ExPolygons solid_infill  = to_expolygons(region->fill_surfaces().filter_by_type(stInternalSolid));

                    if (sparse_infill.empty()) {
                        break;
                    }
                    for (const auto &surface : surfaces_by_layer[lidx]) {
                        if (surface.region != region)
                            continue;
                        ExPolygons expansion = intersection_ex(sparse_infill, expand(surface.new_polys, scaled<float>(3.0)));
                        solid_infill.insert(solid_infill.end(), expansion.begin(), expansion.end());
                    }

                    solid_infill  = union_safety_offset_ex(solid_infill);
                    sparse_infill = diff_ex(sparse_infill, solid_infill);

                    region->m_fill_surfaces.remove_types({stInternalSolid, stInternal});
                    for (const ExPolygon &ep : solid_infill) {
                        region->m_fill_surfaces.surfaces.emplace_back(stInternalSolid, ep);
                    }
                    for (const ExPolygon &ep : sparse_infill) {
                        region->m_fill_surfaces.surfaces.emplace_back(stInternal, ep);
                    }
                }
            }
        });

        // Use the modified surfaces to generate expanded lightning anchors
        this->m_lightning_generator = this->prepare_lightning_infill_data();

        // And now restore carefully the original surfaces, again using move to avoid reallocation and preserving the validity of the
        // pointers in surface candidates
        for (size_t lidx = 0; lidx < this->layer_count(); lidx++) {
            Layer *layer = this->get_layer(lidx);
            for (LayerRegion *region : layer->regions()) {
                if (backup_surfaces[lidx].find(region) != backup_surfaces[lidx].end()) {
                    region->m_fill_surfaces = std::move(backup_surfaces[lidx][region]);
                }
            }
        }
    }

    std::map<size_t, Polylines> infill_lines;
    // SECTION to generate infill polylines
    {
        std::vector<std::pair<const Surface *, float>> surfaces_w_bottom_z;
        for (const auto &pair : surfaces_by_layer) {
            for (const CandidateSurface &c : pair.second) {
                surfaces_w_bottom_z.emplace_back(c.original_surface, c.region->m_layer->bottom_z());
            }
        }

        this->m_adaptive_fill_octrees = this->prepare_adaptive_infill_data(surfaces_w_bottom_z);

        std::vector<size_t> layers_to_generate_infill;
        for (const auto &pair : surfaces_by_layer) {
            assert(pair.first > 0);
            infill_lines[pair.first - 1] = {};
            layers_to_generate_infill.push_back(pair.first - 1);
        }

        tbb::parallel_for(tbb::blocked_range<size_t>(0, layers_to_generate_infill.size()), [po = static_cast<const PrintObject *>(this),
                                                                                            &layers_to_generate_infill,
                                                                                            &infill_lines](tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t job_idx = r.begin(); job_idx < r.end(); job_idx++) {
                size_t lidx = layers_to_generate_infill[job_idx];
                infill_lines.at(
                    lidx) = po->get_layer(lidx)->generate_sparse_infill_polylines_for_anchoring(po->m_adaptive_fill_octrees.first.get(),
                                                                                                po->m_adaptive_fill_octrees.second.get(),
                                                                                                po->m_lightning_generator.get());
            }
        });
#ifdef DEBUG_BRIDGE_OVER_INFILL
        for (const auto &il : infill_lines) {
            debug_draw(std::to_string(il.first) + "_infill_lines", to_lines(get_layer(il.first)->lslices), to_lines(il.second), {}, {});
        }
#endif
    }

    // cluster layers by depth needed for thick bridges. Each cluster is to be processed by single thread sequentially, so that bridges cannot appear one on another
    std::vector<std::vector<size_t>> clustered_layers_for_threads;
    float target_flow_height_factor = 0.9f;
    {
        std::vector<size_t> layers_with_candidates;
        std::map<size_t, Polygons> layer_area_covered_by_candidates;
        for (const auto& pair : surfaces_by_layer) {
            layers_with_candidates.push_back(pair.first);
            layer_area_covered_by_candidates[pair.first] = {};
        }

        // prepare inflated filter for each candidate on each layer. layers will be put into single thread cluster if they are close to each other (z-axis-wise)
        // and if the inflated AABB polygons overlap somewhere
        tbb::parallel_for(tbb::blocked_range<size_t>(0, layers_with_candidates.size()), [&layers_with_candidates, &surfaces_by_layer,
                                                                                         &layer_area_covered_by_candidates](
                                                                                            tbb::blocked_range<size_t> r) {
            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
            for (size_t job_idx = r.begin(); job_idx < r.end(); job_idx++) {
                size_t lidx = layers_with_candidates[job_idx];
                for (const auto &candidate : surfaces_by_layer.at(lidx)) {
                    Polygon candiate_inflated_aabb = get_extents(candidate.new_polys).inflated(scale_(7)).polygon();
                    layer_area_covered_by_candidates.at(lidx) = union_(layer_area_covered_by_candidates.at(lidx),
                                                                       Polygons{candiate_inflated_aabb});
                }
            }
        });

        // note: surfaces_by_layer is ordered map
        for (auto pair : surfaces_by_layer) {
            if (clustered_layers_for_threads.empty() ||
                this->get_layer(clustered_layers_for_threads.back().back())->print_z <
                    this->get_layer(pair.first)->print_z -
                        this->get_layer(pair.first)->regions()[0]->bridging_flow(frSolidInfill, true).height() * target_flow_height_factor -
                        EPSILON ||
                intersection(layer_area_covered_by_candidates[clustered_layers_for_threads.back().back()],
                             layer_area_covered_by_candidates[pair.first])
                    .empty()) {
                clustered_layers_for_threads.push_back({pair.first});
            } else {
                clustered_layers_for_threads.back().push_back(pair.first);
            }
        }

#ifdef DEBUG_BRIDGE_OVER_INFILL
        std::cout << "BRIDGE OVER INFILL CLUSTERED LAYERS FOR SINGLE THREAD" << std::endl;
        for (auto cluster : clustered_layers_for_threads) {
            std::cout << "CLUSTER: ";
            for (auto l : cluster) {
                std::cout << l << "  ";
            }
            std::cout << std::endl;
        }
#endif
    }

    // LAMBDA to gather areas with sparse infill deep enough that we can fit thick bridges there.
    auto gather_areas_w_depth = [target_flow_height_factor](const PrintObject *po, int lidx, float target_flow_height) {
        // Gather layers sparse infill areas, to depth defined by used bridge flow
        ExPolygons layers_sparse_infill{};
        ExPolygons not_sparse_infill{};
        double   bottom_z = po->get_layer(lidx)->print_z - target_flow_height * target_flow_height_factor - EPSILON;
        for (int i = int(lidx) - 1; i >= 0; --i) {
            // Stop iterating if layer is lower than bottom_z and at least one iteration was made
            const Layer *layer = po->get_layer(i);
            if (layer->print_z < bottom_z && i < int(lidx) - 1)
                break;

            for (const LayerRegion *region : layer->regions()) {
                bool has_low_density = region->region().config().fill_density.value < 100;
                for (const Surface &surface : region->fill_surfaces()) {
                    if ((surface.surface_type == stInternal && has_low_density) || surface.surface_type == stInternalVoid ) {
                        layers_sparse_infill.push_back(surface.expolygon);
                    } else {
                        not_sparse_infill.push_back(surface.expolygon);
                    }
                }
            }
        }
        layers_sparse_infill = union_ex(layers_sparse_infill);
        layers_sparse_infill = closing_ex(layers_sparse_infill, float(SCALED_EPSILON));
        not_sparse_infill    = union_ex(not_sparse_infill);
        not_sparse_infill    = closing_ex(not_sparse_infill, float(SCALED_EPSILON));
        return diff(layers_sparse_infill, not_sparse_infill);
    };

    // LAMBDA do determine optimal bridging angle
    auto determine_bridging_angle = [](const Polygons &bridged_area, const Lines &anchors, InfillPattern dominant_pattern) {
        AABBTreeLines::LinesDistancer<Line> lines_tree(anchors);

        std::map<double, int> counted_directions;
        for (const Polygon &p : bridged_area) {
            double acc_distance = 0;
            for (int point_idx = 0; point_idx < int(p.points.size()) - 1; ++point_idx) {
                Vec2d  start        = p.points[point_idx].cast<double>();
                Vec2d  next         = p.points[point_idx + 1].cast<double>();
                Vec2d  v            = next - start; // vector from next to current
                double dist_to_next = v.norm();
                acc_distance += dist_to_next;
                if (acc_distance > scaled(2.0)) {
                    acc_distance = 0.0;
                    v.normalize();
                    int   lines_count = int(std::ceil(dist_to_next / scaled(2.0)));
                    float step_size   = dist_to_next / lines_count;
                    for (int i = 0; i < lines_count; ++i) {
                        Point a                   = (start + v * (i * step_size)).cast<coord_t>();
                        auto [distance, index, p] = lines_tree.distance_from_lines_extra<false>(a);
                        double angle = lines_tree.get_line(index).orientation();
                        if (angle > PI) {
                            angle -= PI;
                        }
                        angle += PI * 0.5;
                        counted_directions[angle]++;
                    }
                }
            }
        }

        std::pair<double, int> best_dir{0, 0};
        // sliding window accumulation
        for (const auto &dir : counted_directions) {
            int    score_acc          = 0;
            double dir_acc            = 0;
            double window_start_angle = dir.first - PI * 0.1;
            double window_end_angle   = dir.first + PI * 0.1;
            for (auto dirs_window = counted_directions.lower_bound(window_start_angle);
                 dirs_window != counted_directions.upper_bound(window_end_angle); dirs_window++) {
                dir_acc += dirs_window->first * dirs_window->second;
                score_acc += dirs_window->second;
            }
            // current span of directions is 0.5 PI to 1.5 PI (due to the aproach.). Edge values should also account for the
            //  opposite direction.
            if (window_start_angle < 0.5 * PI) {
                for (auto dirs_window = counted_directions.lower_bound(1.5 * PI - (0.5 * PI - window_start_angle));
                     dirs_window != counted_directions.end(); dirs_window++) {
                    dir_acc += dirs_window->first * dirs_window->second;
                    score_acc += dirs_window->second;
                }
            }
            if (window_start_angle > 1.5 * PI) {
                for (auto dirs_window = counted_directions.begin();
                     dirs_window != counted_directions.upper_bound(window_start_angle - 1.5 * PI); dirs_window++) {
                    dir_acc += dirs_window->first * dirs_window->second;
                    score_acc += dirs_window->second;
                }
            }

            if (score_acc > best_dir.second) {
                best_dir = {dir_acc / score_acc, score_acc};
            }
        }
        double bridging_angle = best_dir.first;
        if (bridging_angle == 0) {
            bridging_angle = 0.001;
        }
        switch (dominant_pattern) {
        case ipHilbertCurve: bridging_angle += 0.25 * PI; break;
        case ipOctagramSpiral: bridging_angle += (1.0 / 16.0) * PI; break;
        default: break;
        }

        return bridging_angle;
    };

    // LAMBDA that will fill given polygons with lines, exapand the lines to the nearest anchor, and reconstruct polygons from the newly
    // generated lines
    auto construct_anchored_polygon = [](Polygons bridged_area, Lines anchors, const Flow &bridging_flow, double bridging_angle) {
        auto lines_rotate = [](Lines &lines, double cos_angle, double sin_angle) {
            for (Line &l : lines) {
                double ax = double(l.a.x());
                double ay = double(l.a.y());
                l.a.x()   = coord_t(round(cos_angle * ax - sin_angle * ay));
                l.a.y()   = coord_t(round(cos_angle * ay + sin_angle * ax));
                double bx = double(l.b.x());
                double by = double(l.b.y());
                l.b.x()   = coord_t(round(cos_angle * bx - sin_angle * by));
                l.b.y()   = coord_t(round(cos_angle * by + sin_angle * bx));
            }
        };

        auto segments_overlap = [](coord_t alow, coord_t ahigh, coord_t blow, coord_t bhigh) {
            return (alow >= blow && alow <= bhigh) || (ahigh >= blow && ahigh <= bhigh) || (blow >= alow && blow <= ahigh) ||
                   (bhigh >= alow && bhigh <= ahigh);
        };

        Polygons expanded_bridged_area{};
        double   aligning_angle = -bridging_angle + PI * 0.5;
        {
            polygons_rotate(bridged_area, aligning_angle);
            lines_rotate(anchors, cos(aligning_angle), sin(aligning_angle));
            BoundingBox bb_x = get_extents(bridged_area);
            BoundingBox bb_y = get_extents(anchors);

            const size_t n_vlines = (bb_x.max.x() - bb_x.min.x() + bridging_flow.scaled_spacing() - 1) / bridging_flow.scaled_spacing();
            std::vector<Line> vertical_lines(n_vlines);
            for (size_t i = 0; i < n_vlines; i++) {
                coord_t x           = bb_x.min.x() + i * bridging_flow.scaled_spacing();
                coord_t y_min       = bb_y.min.y() - bridging_flow.scaled_spacing();
                coord_t y_max       = bb_y.max.y() + bridging_flow.scaled_spacing();
                vertical_lines[i].a = Point{x, y_min};
                vertical_lines[i].b = Point{x, y_max};
            }

            auto anchors_and_walls_tree = AABBTreeLines::LinesDistancer<Line>{std::move(anchors)};
            auto bridged_area_tree      = AABBTreeLines::LinesDistancer<Line>{to_lines(bridged_area)};

            std::vector<std::vector<Line>> polygon_sections(n_vlines);
            for (size_t i = 0; i < n_vlines; i++) {
                auto area_intersections = bridged_area_tree.intersections_with_line<true>(vertical_lines[i]);
                for (int intersection_idx = 0; intersection_idx < int(area_intersections.size()) - 1; intersection_idx++) {
                    if (bridged_area_tree.outside(
                            (area_intersections[intersection_idx].first + area_intersections[intersection_idx + 1].first) / 2) < 0) {
                        polygon_sections[i].emplace_back(area_intersections[intersection_idx].first,
                                                         area_intersections[intersection_idx + 1].first);
                    }
                }
                auto anchors_intersections = anchors_and_walls_tree.intersections_with_line<true>(vertical_lines[i]);

                for (Line &section : polygon_sections[i]) {
                    auto maybe_below_anchor = std::upper_bound(anchors_intersections.rbegin(), anchors_intersections.rend(), section.a,
                                                               [](const Point &a, const std::pair<Point, size_t> &b) {
                                                                   return a.y() > b.first.y();
                                                               });
                    if (maybe_below_anchor != anchors_intersections.rend()) {
                        section.a = maybe_below_anchor->first;
                        section.a.y() -= bridging_flow.scaled_width() * (0.5 + 0.5);
                    }

                    auto maybe_upper_anchor = std::upper_bound(anchors_intersections.begin(), anchors_intersections.end(), section.b,
                                                               [](const Point &a, const std::pair<Point, size_t> &b) {
                                                                   return a.y() < b.first.y();
                                                               });
                    if (maybe_upper_anchor != anchors_intersections.end()) {
                        section.b = maybe_upper_anchor->first;
                        section.b.y() += bridging_flow.scaled_width() * (0.5 + 0.5);
                    }
                }

                for (int section_idx = 0; section_idx < int(polygon_sections[i].size()) - 1; section_idx++) {
                    Line &section_a = polygon_sections[i][section_idx];
                    Line &section_b = polygon_sections[i][section_idx + 1];
                    if (segments_overlap(section_a.a.y(), section_a.b.y(), section_b.a.y(), section_b.b.y())) {
                        section_b.a = section_a.a.y() < section_b.a.y() ? section_a.a : section_b.a;
                        section_b.b = section_a.b.y() < section_b.b.y() ? section_b.b : section_a.b;
                        section_a.a = section_a.b;
                    }
                }

                polygon_sections[i].erase(std::remove_if(polygon_sections[i].begin(), polygon_sections[i].end(),
                                                         [](const Line &s) { return s.a == s.b; }),
                                          polygon_sections[i].end());
                std::sort(polygon_sections[i].begin(), polygon_sections[i].end(),
                          [](const Line &a, const Line &b) { return a.a.y() < b.b.y(); });
            }

            // reconstruct polygon from polygon sections
            struct TracedPoly
            {
                Points lows;
                Points highs;
            };

            std::vector<TracedPoly> current_traced_polys;
            for (const auto &polygon_slice : polygon_sections) {
                std::unordered_set<const Line *> used_segments;
                for (TracedPoly &traced_poly : current_traced_polys) {
                    auto candidates_begin = std::upper_bound(polygon_slice.begin(), polygon_slice.end(), traced_poly.lows.back(),
                                                             [](const Point &low, const Line &seg) { return seg.b.y() > low.y(); });
                    auto candidates_end   = std::upper_bound(polygon_slice.begin(), polygon_slice.end(), traced_poly.highs.back(),
                                                             [](const Point &high, const Line &seg) { return seg.a.y() > high.y(); });

                    bool segment_added = false;
                    for (auto candidate = candidates_begin; candidate != candidates_end && !segment_added; candidate++) {
                        if (used_segments.find(&(*candidate)) != used_segments.end()) {
                            continue;
                        }

                        if ((traced_poly.lows.back() - candidate->a).cast<double>().squaredNorm() <
                            36.0 * double(bridging_flow.scaled_spacing()) * bridging_flow.scaled_spacing()) {
                            traced_poly.lows.push_back(candidate->a);
                        } else {
                            traced_poly.lows.push_back(traced_poly.lows.back() + Point{bridging_flow.scaled_spacing() / 2, 0});
                            traced_poly.lows.push_back(candidate->a - Point{bridging_flow.scaled_spacing() / 2, 0});
                            traced_poly.lows.push_back(candidate->a);
                        }

                        if ((traced_poly.highs.back() - candidate->b).cast<double>().squaredNorm() <
                            36.0 * double(bridging_flow.scaled_spacing()) * bridging_flow.scaled_spacing()) {
                            traced_poly.highs.push_back(candidate->b);
                        } else {
                            traced_poly.highs.push_back(traced_poly.highs.back() + Point{bridging_flow.scaled_spacing() / 2, 0});
                            traced_poly.highs.push_back(candidate->b - Point{bridging_flow.scaled_spacing() / 2, 0});
                            traced_poly.highs.push_back(candidate->b);
                        }
                        segment_added = true;
                        used_segments.insert(&(*candidate));
                    }

                    if (!segment_added) {
                        // Zero overlapping segments, we just close this polygon
                        traced_poly.lows.push_back(traced_poly.lows.back() + Point{bridging_flow.scaled_spacing() / 2, 0});
                        traced_poly.highs.push_back(traced_poly.highs.back() + Point{bridging_flow.scaled_spacing() / 2, 0});
                        Polygon &new_poly = expanded_bridged_area.emplace_back(std::move(traced_poly.lows));
                        new_poly.points.insert(new_poly.points.end(), traced_poly.highs.rbegin(), traced_poly.highs.rend());
                        traced_poly.lows.clear();
                        traced_poly.highs.clear();
                    }
                }

                current_traced_polys.erase(std::remove_if(current_traced_polys.begin(), current_traced_polys.end(),
                                                          [](const TracedPoly &tp) { return tp.lows.empty(); }),
                                           current_traced_polys.end());

                for (const auto &segment : polygon_slice) {
                    if (used_segments.find(&segment) == used_segments.end()) {
                        TracedPoly &new_tp = current_traced_polys.emplace_back();
                        new_tp.lows.push_back(segment.a - Point{bridging_flow.scaled_spacing() / 2, 0});
                        new_tp.lows.push_back(segment.a);
                        new_tp.highs.push_back(segment.b - Point{bridging_flow.scaled_spacing() / 2, 0});
                        new_tp.highs.push_back(segment.b);
                    }
                }
            }

            // add not closed polys
            for (TracedPoly &traced_poly : current_traced_polys) {
                Polygon &new_poly = expanded_bridged_area.emplace_back(std::move(traced_poly.lows));
                new_poly.points.insert(new_poly.points.end(), traced_poly.highs.rbegin(), traced_poly.highs.rend());
            }
            expanded_bridged_area = union_safety_offset(expanded_bridged_area);
        }

        polygons_rotate(expanded_bridged_area, -aligning_angle);
        return expanded_bridged_area;
    };

    tbb::parallel_for(tbb::blocked_range<size_t>(0, clustered_layers_for_threads.size()), [po = static_cast<const PrintObject *>(this),
                                                                                           target_flow_height_factor, &surfaces_by_layer,
                                                                                           &clustered_layers_for_threads,
                                                                                           gather_areas_w_depth, &infill_lines,
                                                                                           determine_bridging_angle,
                                                                                           construct_anchored_polygon](
                                                                                              tbb::blocked_range<size_t> r) {
        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
        for (size_t cluster_idx = r.begin(); cluster_idx < r.end(); cluster_idx++) {
            for (size_t job_idx = 0; job_idx < clustered_layers_for_threads[cluster_idx].size(); job_idx++) {
                size_t       lidx  = clustered_layers_for_threads[cluster_idx][job_idx];
                const Layer *layer = po->get_layer(lidx);
                // this thread has exclusive access to all surfaces in layers enumerated in
                // clustered_layers_for_threads[cluster_idx]

                // Presort the candidate polygons. This will help choose the same angle for neighbournig surfaces, that
                // would otherwise compete over anchoring sparse infill lines, leaving one area unachored
                std::sort(surfaces_by_layer[lidx].begin(), surfaces_by_layer[lidx].end(),
                          [](const CandidateSurface &left, const CandidateSurface &right) {
                              auto a = get_extents(left.new_polys);
                              auto b = get_extents(right.new_polys);

                              if (a.min.x() == b.min.x()) {
                                  return a.min.y() < b.min.y();
                              };
                              return a.min.x() < b.min.x();
                          });
                if (surfaces_by_layer[lidx].size() > 2) {
                    Vec2d origin = get_extents(surfaces_by_layer[lidx].front().new_polys).max.cast<double>();
                    std::stable_sort(surfaces_by_layer[lidx].begin() + 1, surfaces_by_layer[lidx].end(),
                                     [origin](const CandidateSurface &left, const CandidateSurface &right) {
                                         auto a = get_extents(left.new_polys);
                                         auto b = get_extents(right.new_polys);

                                         return (origin - a.min.cast<double>()).squaredNorm() <
                                                (origin - b.min.cast<double>()).squaredNorm();
                                     });
                }

                // Gather deep infill areas, where thick bridges fit
                coordf_t spacing            = surfaces_by_layer[lidx].front().region->bridging_flow(frSolidInfill, true).scaled_spacing();
                coordf_t target_flow_height = surfaces_by_layer[lidx].front().region->bridging_flow(frSolidInfill, true).height() *
                                              target_flow_height_factor;
                Polygons deep_infill_area = gather_areas_w_depth(po, lidx, target_flow_height);

                {
                    // Now also remove area that has been already filled on lower layers by bridging expansion - For this
                    // reason we did the clustering of layers per thread.
                    Polygons filled_polyons_on_lower_layers;
                    double   bottom_z = layer->print_z - target_flow_height - EPSILON;
                    if (job_idx > 0) {
                        for (int lower_job_idx = job_idx - 1; lower_job_idx >= 0; lower_job_idx--) {
                            size_t       lower_layer_idx = clustered_layers_for_threads[cluster_idx][lower_job_idx];
                            const Layer *lower_layer     = po->get_layer(lower_layer_idx);
                            if (lower_layer->print_z >= bottom_z) {
                                for (const auto &c : surfaces_by_layer[lower_layer_idx]) {
                                    filled_polyons_on_lower_layers.insert(filled_polyons_on_lower_layers.end(), c.new_polys.begin(),
                                                                          c.new_polys.end());
                                }
                            } else {
                                break;
                            }
                        }
                    }
                    deep_infill_area = diff(deep_infill_area, filled_polyons_on_lower_layers);
                }

                deep_infill_area = expand(deep_infill_area, spacing * 1.5);

                // Now gather expansion polygons - internal infill on current layer, from which we can cut off anchors
                Polygons lightning_area;
                Polygons expansion_area;
                Polygons total_fill_area;
                Polygons total_top_area;
                for (const LayerRegion *region : layer->regions()) {
                    Polygons top_polys = to_polygons(region->fill_surfaces().filter_by_types({stTop}));
                    total_top_area.insert(total_top_area.end(), top_polys.begin(), top_polys.end());
                    Polygons internal_polys = to_polygons(region->fill_surfaces().filter_by_types({stInternal, stInternalSolid}));
                    expansion_area.insert(expansion_area.end(), internal_polys.begin(), internal_polys.end());
                    Polygons fill_polys = to_polygons(region->fill_expolygons());
                    total_fill_area.insert(total_fill_area.end(), fill_polys.begin(), fill_polys.end());
                    if (region->region().config().fill_pattern == ipLightning) {
                        Polygons l = to_polygons(region->fill_surfaces().filter_by_type(stInternal));
                        lightning_area.insert(lightning_area.end(), l.begin(), l.end());
                    }
                }
                total_fill_area   = closing(total_fill_area, float(SCALED_EPSILON));
                expansion_area    = closing(expansion_area, float(SCALED_EPSILON));
                expansion_area    = intersection(expansion_area, deep_infill_area);
                Polylines anchors = intersection_pl(infill_lines[lidx - 1], shrink(expansion_area, spacing));
                Polygons internal_unsupported_area = shrink(deep_infill_area, spacing * 4.5);

#ifdef DEBUG_BRIDGE_OVER_INFILL
                debug_draw(std::to_string(lidx) + "_" + std::to_string(cluster_idx) + "_" + std::to_string(job_idx) + "_" + "_total_area",
                           to_lines(total_fill_area), to_lines(expansion_area), to_lines(deep_infill_area), to_lines(anchors));
#endif

                std::vector<CandidateSurface> expanded_surfaces;
                expanded_surfaces.reserve(surfaces_by_layer[lidx].size());
                for (const CandidateSurface &candidate : surfaces_by_layer[lidx]) {
                    const Flow &flow              = candidate.region->bridging_flow(frSolidInfill, true);
                    Polygons    area_to_be_bridge = expand(candidate.new_polys, flow.scaled_spacing());
                    area_to_be_bridge             = intersection(area_to_be_bridge, deep_infill_area);

                    area_to_be_bridge.erase(std::remove_if(area_to_be_bridge.begin(), area_to_be_bridge.end(),
                                                           [internal_unsupported_area](const Polygon &p) {
                                                               return intersection({p}, internal_unsupported_area).empty();
                                                           }),
                                            area_to_be_bridge.end());

                    Polygons limiting_area = union_(area_to_be_bridge, expansion_area);

                    if (area_to_be_bridge.empty())
                        continue;

                    Polylines boundary_plines = to_polylines(expand(total_fill_area, 1.3 * flow.scaled_spacing()));
                    {
                        Polylines limiting_plines = to_polylines(expand(limiting_area, 0.3*flow.spacing()));
                        boundary_plines.insert(boundary_plines.end(), limiting_plines.begin(), limiting_plines.end());
                    }

#ifdef DEBUG_BRIDGE_OVER_INFILL
                    int r = rand();
                    debug_draw(std::to_string(lidx) + "_" + std::to_string(cluster_idx) + "_" + std::to_string(job_idx) + "_" +
                                   "_anchors_" + std::to_string(r),
                               to_lines(area_to_be_bridge), to_lines(boundary_plines), to_lines(anchors), to_lines(expansion_area));
#endif

                    double bridging_angle = 0;
                    if (!anchors.empty()) {
                        bridging_angle = determine_bridging_angle(area_to_be_bridge, to_lines(anchors),
                                                                  candidate.region->region().config().fill_pattern.value);
                    } else {
                        // use expansion boundaries as anchors.
                        // Also, use Infill pattern that is neutral for angle determination, since there are no infill lines.
                        bridging_angle = determine_bridging_angle(area_to_be_bridge, to_lines(boundary_plines), InfillPattern::ipLine);
                    }

                    boundary_plines.insert(boundary_plines.end(), anchors.begin(), anchors.end());
                    if (!lightning_area.empty() && !intersection(area_to_be_bridge, lightning_area).empty()) {
                        boundary_plines = intersection_pl(boundary_plines, expand(area_to_be_bridge, scale_(10)));
                    }
                    Polygons bridging_area = construct_anchored_polygon(area_to_be_bridge, to_lines(boundary_plines), flow, bridging_angle);

                    // Check collision with other expanded surfaces
                    {
                        bool     reconstruct       = false;
                        Polygons tmp_expanded_area = expand(bridging_area, 3.0 * flow.scaled_spacing());
                        for (const CandidateSurface &s : expanded_surfaces) {
                            if (!intersection(s.new_polys, tmp_expanded_area).empty()) {
                                bridging_angle = s.bridge_angle;
                                reconstruct    = true;
                                break;
                            }
                        }
                        if (reconstruct) {
                            bridging_area = construct_anchored_polygon(area_to_be_bridge, to_lines(boundary_plines), flow, bridging_angle);
                        }
                    }

                    bridging_area          = opening(bridging_area, flow.scaled_spacing());
                    bridging_area          = closing(bridging_area, flow.scaled_spacing());
                    bridging_area          = intersection(bridging_area, limiting_area);
                    bridging_area          = intersection(bridging_area, total_fill_area);
                    bridging_area          = diff(bridging_area, total_top_area);
                    expansion_area         = diff(expansion_area, bridging_area);

#ifdef DEBUG_BRIDGE_OVER_INFILL
                    debug_draw(std::to_string(lidx) + "_" + std::to_string(cluster_idx) + "_" + std::to_string(job_idx) + "_" + "_expanded_bridging" +  std::to_string(r),
                               to_lines(layer->lslices), to_lines(boundary_plines), to_lines(candidate.new_polys), to_lines(bridging_area));
#endif

                    expanded_surfaces.push_back(CandidateSurface(candidate.original_surface, candidate.layer_index, bridging_area,
                                                                 candidate.region, bridging_angle));
                }
                surfaces_by_layer[lidx].swap(expanded_surfaces);
                expanded_surfaces.clear();
            }
        }
    });

    BOOST_LOG_TRIVIAL(info) << "Bridge over infill - Directions and expanded surfaces computed" << log_memory_info();

    tbb::parallel_for(tbb::blocked_range<size_t>(0, this->layers().size()), [po = this, &surfaces_by_layer](tbb::blocked_range<size_t> r) {
        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
        for (size_t lidx = r.begin(); lidx < r.end(); lidx++) {
            if (surfaces_by_layer.find(lidx) == surfaces_by_layer.end() && surfaces_by_layer.find(lidx + 1) == surfaces_by_layer.end())
                continue;
            Layer *layer = po->get_layer(lidx);

            Polygons cut_from_infill{};
            if (surfaces_by_layer.find(lidx) != surfaces_by_layer.end()) {
                for (const auto &surface : surfaces_by_layer.at(lidx)) {
                    cut_from_infill.insert(cut_from_infill.end(), surface.new_polys.begin(), surface.new_polys.end());
                }
            }

            Polygons additional_ensuring_areas{};
            if (surfaces_by_layer.find(lidx + 1) != surfaces_by_layer.end()) {
                for (const auto &surface : surfaces_by_layer.at(lidx + 1)) {
                    auto additional_area = diff(surface.new_polys,
                                                shrink(surface.new_polys, surface.region->flow(frSolidInfill).scaled_spacing()));
                    additional_ensuring_areas.insert(additional_ensuring_areas.end(), additional_area.begin(), additional_area.end());
                }
            }

            for (LayerRegion *region : layer->regions()) {
                Surfaces new_surfaces;

                Polygons near_perimeters = to_polygons(union_safety_offset_ex(to_polygons(region->fill_surfaces().surfaces)));
                near_perimeters          = diff(near_perimeters, shrink(near_perimeters, region->flow(frSolidInfill).scaled_spacing()));
                ExPolygons additional_ensuring = intersection_ex(additional_ensuring_areas, near_perimeters);

                SurfacesPtr internal_infills = region->m_fill_surfaces.filter_by_type(stInternal);
                ExPolygons new_internal_infills = diff_ex(internal_infills, cut_from_infill);
                new_internal_infills            = diff_ex(new_internal_infills, additional_ensuring);
                for (const ExPolygon &ep : new_internal_infills) {
                    new_surfaces.emplace_back(stInternal, ep);
                }

                SurfacesPtr internal_solids = region->m_fill_surfaces.filter_by_type(stInternalSolid);
                if (surfaces_by_layer.find(lidx) != surfaces_by_layer.end()) {
                    for (const CandidateSurface &cs : surfaces_by_layer.at(lidx)) {
                        for (const Surface *surface : internal_solids) {
                            if (cs.original_surface == surface) {
                                Surface tmp{*surface, {}};
                                tmp.surface_type = stInternalBridge;
                                tmp.bridge_angle = cs.bridge_angle;
                                for (const ExPolygon &ep : union_ex(cs.new_polys)) {
                                    new_surfaces.emplace_back(tmp, ep);
                                }
                                break;
                            }
                        }
                    }
                }
                ExPolygons new_internal_solids = to_expolygons(internal_solids);
                new_internal_solids.insert(new_internal_solids.end(), additional_ensuring.begin(), additional_ensuring.end());
                new_internal_solids = diff_ex(new_internal_solids, cut_from_infill);
                new_internal_solids = union_safety_offset_ex(new_internal_solids);
                for (const ExPolygon &ep : new_internal_solids) {
                    new_surfaces.emplace_back(stInternalSolid, ep);
                }

#ifdef DEBUG_BRIDGE_OVER_INFILL
                debug_draw("Aensuring_" + std::to_string(reinterpret_cast<uint64_t>(&region)), to_polylines(additional_ensuring),
                           to_polylines(near_perimeters), to_polylines(to_polygons(internal_infills)),
                           to_polylines(to_polygons(internal_solids)));
                debug_draw("Aensuring_" + std::to_string(reinterpret_cast<uint64_t>(&region)) + "_new", to_polylines(additional_ensuring),
                           to_polylines(near_perimeters), to_polylines(to_polygons(new_internal_infills)),
                           to_polylines(to_polygons(new_internal_solids)));
#endif

                region->m_fill_surfaces.remove_types({stInternalSolid, stInternal});
                region->m_fill_surfaces.append(new_surfaces);
            }
        }
    });

    BOOST_LOG_TRIVIAL(info) << "Bridge over infill - End" << log_memory_info();

} // void PrintObject::bridge_over_infill()

static void clamp_exturder_to_default(
    ConfigOptionInt& opt,
    const size_t num_physical_extruders,
    const VirtualExtruders& virtual_extruders = {}
)
{
    if (opt.value <= static_cast<int>(num_physical_extruders)) {
        return;
    }

    if (FullSpectrum::is_virtual_extruder(static_cast<unsigned int>(opt.value), virtual_extruders)) {
        return;
    }

    // Assign the default extruder.
    opt.value = 1;
}

PrintObjectConfig PrintObject::object_config_from_model_object(const PrintObjectConfig &default_object_config, const ModelObject &object, size_t num_extruders)
{
    PrintObjectConfig config = default_object_config;
    {
        DynamicPrintConfig src_normalized(object.config.get());
        src_normalized.normalize_fdm();
        config.apply(src_normalized, true);
    }
    // Clamp invalid extruders to the default extruder (with index 1).
    clamp_exturder_to_default(config.support_material_extruder,           num_extruders);
    clamp_exturder_to_default(config.support_material_interface_extruder, num_extruders);
    return config;
}

const std::string                                                    key_extruder { "extruder" };
static constexpr const std::initializer_list<const std::string_view> keys_extruders { "infill_extruder"sv, "solid_infill_extruder"sv, "perimeter_extruder"sv };

static void apply_to_print_region_config(PrintRegionConfig &out, const DynamicPrintConfig &in)
{
    // 1) Copy the "extruder key to infill_extruder and perimeter_extruder.
    auto *opt_extruder = in.opt<ConfigOptionInt>(key_extruder);
    if (opt_extruder)
        if (int extruder = opt_extruder->value; extruder != 0) {
            // Not a default extruder.
            out.infill_extruder      .value = extruder;
            out.solid_infill_extruder.value = extruder;
            out.perimeter_extruder   .value = extruder;
        }
    // 2) Copy the rest of the values.
    for (auto it = in.cbegin(); it != in.cend(); ++ it)
        if (it->first != key_extruder)
            if (ConfigOption* my_opt = out.option(it->first, false); my_opt != nullptr) {
                if (one_of(it->first, keys_extruders)) {
                    // Ignore "default" extruders.
                    int extruder = static_cast<const ConfigOptionInt*>(it->second.get())->value;
                    if (extruder > 0)
                        my_opt->setInt(extruder);
                } else
                    my_opt->set(it->second.get());
            }
}

PrintRegionConfig region_config_from_model_volume(const PrintRegionConfig       &default_or_parent_region_config,
                                                  const DynamicPrintConfig      *layer_range_config,
                                                  const ModelVolume             &volume,
                                                  const size_t                   num_physical_extruders,
                                                  const VirtualExtruders        &virtual_extruders = {},
                                                  std::optional<unsigned int>   *out_source_virtual_extruder_id = nullptr)
{
    PrintRegionConfig config = default_or_parent_region_config;
    if (volume.is_model_part()) {
        // default_or_parent_region_config contains the Print's PrintRegionConfig.
        // Override with ModelObject's PrintRegionConfig values.
        apply_to_print_region_config(config, volume.get_object()->config.get());
    } else {
        // default_or_parent_region_config contains parent PrintRegion config, which already contains ModelVolume's config.
    }
    if (layer_range_config != nullptr) {
        // Not applicable to modifiers.
        assert(volume.is_model_part());
    	apply_to_print_region_config(config, *layer_range_config);
    }
    apply_to_print_region_config(config, volume.config.get());
    if (! volume.material_id().empty())
        apply_to_print_region_config(config, volume.material()->config.get());
    const std::optional<unsigned int> source_virtual = FullSpectrum::source_virtual_extruder_in_region_config(config, virtual_extruders);
    if (out_source_virtual_extruder_id != nullptr) {
        *out_source_virtual_extruder_id = source_virtual;
    }

    // Clamp invalid extruders to the default extruder (with index 1).
    clamp_exturder_to_default(config.infill_extruder,       num_physical_extruders, virtual_extruders);
    clamp_exturder_to_default(config.perimeter_extruder,    num_physical_extruders, virtual_extruders);
    clamp_exturder_to_default(config.solid_infill_extruder, num_physical_extruders, virtual_extruders);
    if (config.fill_density.value < 0.00011f)
        // Switch of infill for very low infill rates, also avoid division by zero in infill generator for these very low rates.
        // See GH issue #5910.
        config.fill_density.value = 0;
    else 
        config.fill_density.value = std::min(config.fill_density.value, 100.);
    if (config.fuzzy_skin.value != FuzzySkinType::None && (config.fuzzy_skin_point_dist.value < 0.01 || config.fuzzy_skin_thickness.value < 0.001))
        config.fuzzy_skin.value = FuzzySkinType::None;
    return config;
}

void PrintObject::update_slicing_parameters() {
    if (!m_slicing_params.valid) {
        m_slicing_params = SlicingParameters::create_from_config(this->print()->config(), m_config, this->model_object()->max_z(),
                                                                 this->object_extruders(), this->print()->shrinkage_compensation());
    }
}

SlicingParameters PrintObject::slicing_parameters(const DynamicPrintConfig &full_config, const ModelObject &model_object, float object_max_z, const Vec3d &object_shrinkage_compensation) {
	PrintConfig         print_config;
	PrintObjectConfig   object_config;
	PrintRegionConfig   default_region_config;
	print_config.apply(full_config, true);
	object_config.apply(full_config, true);
	default_region_config.apply(full_config, true);
	size_t              num_extruders = print_config.nozzle_diameter.size();
	object_config = object_config_from_model_object(object_config, model_object, num_extruders);

	std::vector<unsigned int> object_extruders;
	for (const ModelVolume* model_volume : model_object.volumes)
		if (model_volume->is_model_part()) {
			PrintRegion::collect_object_printing_extruders(
				print_config,
				region_config_from_model_volume(default_region_config, nullptr, *model_volume, num_extruders),
                object_config.brim_type != btNoBrim && object_config.brim_width > 0.,
				object_extruders);
			for (const std::pair<const t_layer_height_range, ModelConfig> &range_and_config : model_object.layer_config_ranges)
				if (range_and_config.second.has("perimeter_extruder") ||
					range_and_config.second.has("infill_extruder") ||
					range_and_config.second.has("solid_infill_extruder"))
					PrintRegion::collect_object_printing_extruders(
						print_config,
						region_config_from_model_volume(default_region_config, &range_and_config.second.get(), *model_volume, num_extruders),
                        object_config.brim_type != btNoBrim && object_config.brim_width > 0.,
						object_extruders);
		}
    sort_remove_duplicates(object_extruders);
    //FIXME add painting extruders

    if (object_max_z <= 0.f)
        object_max_z = (float)model_object.raw_bounding_box().size().z();

    return SlicingParameters::create_from_config(print_config, object_config, object_max_z, object_extruders, object_shrinkage_compensation);
}

// returns 0-based indices of extruders used to print the object (without brim, support and other helper extrusions)
std::vector<unsigned int> PrintObject::object_extruders() const
{
    std::vector<unsigned int> extruders;
    extruders.reserve(this->all_regions().size() * 3);
    for (const PrintRegion &region : this->all_regions())
        region.collect_object_printing_extruders(*this->print(), extruders);
    sort_remove_duplicates(extruders);
    return extruders;
}

bool PrintObject::update_layer_height_profile(const ModelObject &model_object, const SlicingParameters &slicing_parameters, std::vector<coordf_t> &layer_height_profile)
{
    bool updated = false;

    if (layer_height_profile.empty()) {
        // use the constructor because the assignement is crashing on ASAN OsX
        layer_height_profile = model_object.layer_height_profile.get();
        // The layer height returned is sampled with high density for the UI layer height painting
        // and smoothing tool to work.
        updated = true;
    }

    // Verify the layer_height_profile.
    if (!layer_height_profile.empty() &&
        // Must not be of even length.
        ((layer_height_profile.size() & 1) != 0 ||
            // Last entry must be at the top of the object.
            std::abs(layer_height_profile[layer_height_profile.size() - 2] - slicing_parameters.object_print_z_uncompensated_max + slicing_parameters.object_print_z_min) > 1e-3)) {
        layer_height_profile.clear();
    }

    if (layer_height_profile.empty()) {
        //layer_height_profile = layer_height_profile_adaptive(slicing_parameters, model_object.layer_config_ranges, model_object.volumes);
        layer_height_profile = layer_height_profile_from_ranges(slicing_parameters, model_object.layer_config_ranges);
        // The layer height profile is already compressed.
        updated = true;
    }
    return updated;
}

// Only active if config->infill_only_where_needed. This step trims the sparse infill,
// so it acts as an internal support. It maintains all other infill types intact.
// Here the internal surfaces and perimeters have to be supported by the sparse infill.
//FIXME The surfaces are supported by a sparse infill, but the sparse infill is only as large as the area to support.
// Likely the sparse infill will not be anchored correctly, so it will not work as intended.
// Also one wishes the perimeters to be supported by a full infill.
// Idempotence of this method is guaranteed by the fact that we don't remove things from
// fill_surfaces but we only turn them into VOID surfaces, thus preserving the boundaries.
// void PrintObject::clip_fill_surfaces()
// {
//     bool has_lightning_infill = false;
//     for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id)
//         if (const PrintRegionConfig &config = this->printing_region(region_id).config(); config.fill_density > 0 && config.fill_pattern == ipLightning)
//             has_lightning_infill = true;

//     // For Lightning infill, infill_only_where_needed is ignored because both
//     // do a similar thing, and their combination doesn't make much sense.
//     if (! m_config.infill_only_where_needed.value || has_lightning_infill)
//         return;
//     bool has_infill = false;
//     for (size_t i = 0; i < this->num_printing_regions(); ++ i)
//         if (this->printing_region(i).config().fill_density > 0) {
//             has_infill = true;
//             break;
//         }
//     if (! has_infill)
//         return;

//     // We only want infill under ceilings; this is almost like an
//     // internal support material.
//     // Proceed top-down, skipping the bottom layer.
//     Polygons upper_internal;
//     for (int layer_id = int(m_layers.size()) - 1; layer_id > 0; -- layer_id) {
//         Layer *layer       = m_layers[layer_id];
//         Layer *lower_layer = m_layers[layer_id - 1];
//         // Detect things that we need to support.
//         // Cummulative fill surfaces.
//         Polygons fill_surfaces;
//         // Solid surfaces to be supported.
//         Polygons overhangs;
//         for (const LayerRegion *layerm : layer->m_regions)
//             for (const Surface &surface : layerm->fill_surfaces()) {
//                 Polygons polygons = to_polygons(surface.expolygon);
//                 if (surface.is_solid())
//                     polygons_append(overhangs, polygons);
//                 polygons_append(fill_surfaces, std::move(polygons));
//             }
//         Polygons lower_layer_fill_surfaces;
//         Polygons lower_layer_internal_surfaces;
//         for (const LayerRegion *layerm : lower_layer->m_regions)
//             for (const Surface &surface : layerm->fill_surfaces()) {
//                 Polygons polygons = to_polygons(surface.expolygon);
//                 if (surface.surface_type == stInternal || surface.surface_type == stInternalVoid)
//                     polygons_append(lower_layer_internal_surfaces, polygons);
//                 polygons_append(lower_layer_fill_surfaces, std::move(polygons));
//             }
//         // We also need to support perimeters when there's at least one full unsupported loop
//         {
//             // Get perimeters area as the difference between slices and fill_surfaces
//             // Only consider the area that is not supported by lower perimeters
//             Polygons perimeters = intersection(diff(layer->lslices, fill_surfaces), lower_layer_fill_surfaces);
//             // Only consider perimeter areas that are at least one extrusion width thick.
//             //FIXME Offset2 eats out from both sides, while the perimeters are create outside in.
//             //Should the pw not be half of the current value?
//             float pw = FLT_MAX;
//             for (const LayerRegion *layerm : layer->m_regions)
//                 pw = std::min(pw, (float)layerm->flow(frPerimeter).scaled_width());
//             // Append such thick perimeters to the areas that need support
//             polygons_append(overhangs, opening(perimeters, pw));
//         }
//         // Merge the new overhangs, find new internal infill.
//         polygons_append(upper_internal, std::move(overhangs));
//         static constexpr const auto closing_radius = scaled<float>(2.f);
//         upper_internal = intersection(
//             // Regularize the overhang regions, so that the infill areas will not become excessively jagged.
//             smooth_outward(
//                 closing(upper_internal, closing_radius, ClipperLib::jtSquare, 0.),
//                 scaled<coord_t>(0.1)), 
//             lower_layer_internal_surfaces);
//         // Apply new internal infill to regions.
//         for (LayerRegion *layerm : lower_layer->m_regions) {
//             if (layerm->region().config().fill_density.value == 0)
//                 continue;
//             Polygons internal;
//             for (Surface &surface : layerm->m_fill_surfaces.surfaces)
//                 if (surface.surface_type == stInternal || surface.surface_type == stInternalVoid)
//                     polygons_append(internal, std::move(surface.expolygon));
//             layerm->m_fill_surfaces.remove_types({ stInternal, stInternalVoid });
//             layerm->m_fill_surfaces.append(intersection_ex(internal, upper_internal, ApplySafetyOffset::Yes), stInternal);
//             layerm->m_fill_surfaces.append(diff_ex        (internal, upper_internal, ApplySafetyOffset::Yes), stInternalVoid);
//             // If there are voids it means that our internal infill is not adjacent to
//             // perimeters. In this case it would be nice to add a loop around infill to
//             // make it more robust and nicer. TODO.
// #ifdef SLIC3R_DEBUG_SLICE_PROCESSING
//             layerm->export_region_fill_surfaces_to_svg_debug("6_clip_fill_surfaces");
// #endif
//         }
//         m_print->throw_if_canceled();
//     }
// } // void PrintObject::clip_fill_surfaces()

void PrintObject::discover_horizontal_shells()
{
    BOOST_LOG_TRIVIAL(trace) << "discover_horizontal_shells()";

    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        for (size_t i = 0; i < m_layers.size(); ++i) {
            m_print->throw_if_canceled();
            Layer                   *layer         = m_layers[i];
            LayerRegion             *layerm        = layer->regions()[region_id];
            const PrintRegionConfig &region_config = layerm->region().config();
            if (region_config.solid_infill_every_layers.value > 0 && region_config.fill_density.value > 0 &&
                (i % region_config.solid_infill_every_layers) == 0) {
                // Insert a solid internal layer. Mark stInternal surfaces as stInternalSolid or stInternalBridge.
                SurfaceType type = (region_config.fill_density == 100 || region_config.solid_infill_every_layers == 1) ? stInternalSolid :
                                                                                                                         stInternalBridge;
                for (Surface &surface : layerm->m_fill_surfaces.surfaces)
                    if (surface.surface_type == stInternal)
                        surface.surface_type = type;
            }

            // If ensure_vertical_shell_thickness, then the rest has already been performed by discover_vertical_shells().
            if (region_config.ensure_vertical_shell_thickness.value != EnsureVerticalShellThickness::Disabled)
                continue;

            assert(region_config.ensure_vertical_shell_thickness.value == EnsureVerticalShellThickness::Disabled);

            coordf_t print_z  = layer->print_z;
            coordf_t bottom_z = layer->bottom_z();
            for (size_t idx_surface_type = 0; idx_surface_type < 3; ++ idx_surface_type) {
                m_print->throw_if_canceled();
                SurfaceType type = (idx_surface_type == 0) ? stTop : (idx_surface_type == 1) ? stBottom : stBottomBridge;
                int num_solid_layers = (type == stTop) ? region_config.top_solid_layers.value : region_config.bottom_solid_layers.value;
                if (num_solid_layers == 0)
                    continue;
                // Find slices of current type for current layer.
                // Use slices instead of fill_surfaces, because they also include the perimeter area,
                // which needs to be propagated in shells; we need to grow slices like we did for
                // fill_surfaces though. Using both ungrown slices and grown fill_surfaces will
                // not work in some situations, as there won't be any grown region in the perimeter
                // area (this was seen in a model where the top layer had one extra perimeter, thus
                // its fill_surfaces were thinner than the lower layer's infill), however it's the best
                // solution so far. Growing the external slices by EXTERNAL_INFILL_MARGIN will put
                // too much solid infill inside nearly-vertical slopes.

                // Surfaces including the area of perimeters. Everything, that is visible from the top / bottom
                // (not covered by a layer above / below).
                // This does not contain the areas covered by perimeters!
                Polygons solid;
                for (const Surface &surface : layerm->slices())
                    if (surface.surface_type == type)
                        polygons_append(solid, to_polygons(surface.expolygon));
                // Infill areas (slices without the perimeters).
                for (const Surface &surface : layerm->fill_surfaces())
                    if (surface.surface_type == type)
                        polygons_append(solid, to_polygons(surface.expolygon));
                if (solid.empty())
                    continue;

                // Scatter top / bottom regions to other layers. Scattering process is inherently serial, it is difficult to parallelize without locking.
                for (int n = (type == stTop) ? int(i) - 1 : int(i) + 1;
                     (type == stTop) ?
                         (n >= 0                   && (int(i) - n < num_solid_layers ||
                                     print_z - m_layers[n]->print_z < region_config.top_solid_min_thickness.value - EPSILON)) :
                         (n < int(m_layers.size()) && (n - int(i) < num_solid_layers ||
                                                       m_layers[n]->bottom_z() - bottom_z < region_config.bottom_solid_min_thickness.value - EPSILON));
                     (type == stTop) ? -- n : ++ n)
                {
                    // Reference to the lower layer of a TOP surface, or an upper layer of a BOTTOM surface.
                    LayerRegion *neighbor_layerm = m_layers[n]->regions()[region_id];

                    // find intersection between neighbor and current layer's surfaces
                    // intersections have contours and holes
                    // we update $solid so that we limit the next neighbor layer to the areas that were
                    // found on this one - in other words, solid shells on one layer (for a given external surface)
                    // are always a subset of the shells found on the previous shell layer
                    // this approach allows for DWIM in hollow sloping vases, where we want bottom
                    // shells to be generated in the base but not in the walls (where there are many
                    // narrow bottom surfaces): reassigning $solid will consider the 'shadow' of the
                    // upper perimeter as an obstacle and shell will not be propagated to more upper layers
                    //FIXME How does it work for stInternalBRIDGE? This is set for sparse infill. Likely this does not work.
                    Polygons new_internal_solid;
                    {
                        Polygons internal;
                        for (const Surface &surface : neighbor_layerm->fill_surfaces())
                            if (surface.surface_type == stInternal || surface.surface_type == stInternalSolid)
                                polygons_append(internal, to_polygons(surface.expolygon));
                        new_internal_solid = intersection(solid, internal, ApplySafetyOffset::Yes);
                    }
                    if (new_internal_solid.empty()) {
                        // No internal solid needed on this layer. In order to decide whether to continue
                        // searching on the next neighbor (thus enforcing the configured number of solid
                        // layers, use different strategies according to configured infill density:
                        if (region_config.fill_density.value == 0 || region_config.ensure_vertical_shell_thickness.value == EnsureVerticalShellThickness::Disabled) {
                            // If user expects the object to be void (for example a hollow sloping vase),
                            // don't continue the search. In this case, we only generate the external solid
                            // shell if the object would otherwise show a hole (gap between perimeters of
                            // the two layers), and internal solid shells are a subset of the shells found
                            // on each previous layer.
                            goto EXTERNAL;
                        } else {
                            // If we have internal infill, we can generate internal solid shells freely.
                            continue;
                        }
                    }

                    const float factor = (region_config.fill_density.value == 0) ? 1.f : 0.5f;
                    if (factor > 0.0f) {
                        // if we're printing a hollow object we discard any solid shell thinner
                        // than a perimeter width, since it's probably just crossing a sloping wall
                        // and it's not wanted in a hollow print even if it would make sense when
                        // obeying the solid shell count option strictly (DWIM!)

                        // Also use the same strategy if the user has selected to reduce
                        // the amount of solid infill on walls. However reduce the margin to 20% overhang
                        // as we want to generate infill on sloped vertical surfaces but still keep a small amount of
                        // filtering. This is an arbitrary value to make this option safe
                        // by ensuring that top surfaces, especially slanted ones dont go **completely** unsupported
                        // especially when using single perimeter top layers.
                        float    margin     = float(neighbor_layerm->flow(frExternalPerimeter).scaled_width()) * factor;
                        Polygons too_narrow = diff(new_internal_solid,
                                                   opening(new_internal_solid, margin, margin + ClipperSafetyOffset, jtMiter, 5));
                        // Trim the regularized region by the original region.
                        if (!too_narrow.empty())
                            new_internal_solid = solid = diff(new_internal_solid, too_narrow);
                    }

                    // make sure the new internal solid is wide enough, as it might get collapsed
                    // when spacing is added in Fill.pm
                    {
                        //FIXME Vojtech: Disable this and you will be sorry.
                        // https://github.com/prusa3d/PrusaSlicer/issues/26 bottom
                        float margin = layerm->flow(frSolidInfill).scaled_width(); // require at least this size
                        // we use a higher miterLimit here to handle areas with acute angles
                        // in those cases, the default miterLimit would cut the corner and we'd
                        // get a triangle in $too_narrow; if we grow it below then the shell
                        // would have a different shape from the external surface and we'd still
                        // have the same angle, so the next shell would be grown even more and so on.
                        Polygons too_narrow = diff(
                            new_internal_solid,
                            opening(new_internal_solid, margin, margin + ClipperSafetyOffset, ClipperLib::jtMiter, 5));
                        if (! too_narrow.empty()) {
                            // grow the collapsing parts and add the extra area to  the neighbor layer
                            // as well as to our original surfaces so that we support this
                            // additional area in the next shell too
                            // make sure our grown surfaces don't exceed the fill area
                            Polygons internal;
                            for (const Surface &surface : neighbor_layerm->fill_surfaces())
                                if (surface.is_internal() && !surface.is_bridge())
                                    polygons_append(internal, to_polygons(surface.expolygon));
                            polygons_append(new_internal_solid,
                                intersection(
                                    expand(too_narrow, +margin),
                                    // Discard bridges as they are grown for anchoring and we can't
                                    // remove such anchors. (This may happen when a bridge is being
                                    // anchored onto a wall where little space remains after the bridge
                                    // is grown, and that little space is an internal solid shell so
                                    // it triggers this too_narrow logic.)
                                    internal));
                            // see https://github.com/prusa3d/PrusaSlicer/pull/3426
                            // solid = new_internal_solid;
                        }
                    }

                    // internal-solid are the union of the existing internal-solid surfaces
                    // and new ones
                    SurfaceCollection backup = std::move(neighbor_layerm->m_fill_surfaces);
                    polygons_append(new_internal_solid, to_polygons(backup.filter_by_type(stInternalSolid)));
                    ExPolygons internal_solid = union_ex(new_internal_solid);
                    // assign new internal-solid surfaces to layer
                    neighbor_layerm->m_fill_surfaces.set(internal_solid, stInternalSolid);
                    // subtract intersections from layer surfaces to get resulting internal surfaces
                    Polygons polygons_internal = to_polygons(std::move(internal_solid));
                    ExPolygons internal = diff_ex(backup.filter_by_type(stInternal), polygons_internal, ApplySafetyOffset::Yes);
                    // assign resulting internal surfaces to layer
                    neighbor_layerm->m_fill_surfaces.append(internal, stInternal);
                    polygons_append(polygons_internal, to_polygons(std::move(internal)));
                    // assign top and bottom surfaces to layer
                    backup.keep_types({ stTop, stBottom, stBottomBridge });
                    std::vector<SurfacesPtr> top_bottom_groups;
                    backup.group(&top_bottom_groups);
                    for (SurfacesPtr &group : top_bottom_groups)
                        neighbor_layerm->m_fill_surfaces.append(
                            diff_ex(group, polygons_internal),
                            // Use an existing surface as a template, it carries the bridge angle etc.
                            *group.front());
                }
            EXTERNAL:;
            } // foreach type (stTop, stBottom, stBottomBridge)
        } // for each layer
    } // for each region

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        for (const Layer *layer : m_layers) {
            const LayerRegion *layerm = layer->m_regions[region_id];
            layerm->export_region_slices_to_svg_debug("5_discover_horizontal_shells");
            layerm->export_region_fill_surfaces_to_svg_debug("5_discover_horizontal_shells");
        } // for each layer
    } // for each region
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
} // void PrintObject::discover_horizontal_shells()

// combine fill surfaces across layers to honor the "infill every N layers" option
// Idempotence of this method is guaranteed by the fact that we don't remove things from
// fill_surfaces but we only turn them into VOID surfaces, thus preserving the boundaries.
void PrintObject::combine_infill()
{
    // Reset flags from any previous run.
    for (auto *layer : m_layers)
        for (auto *region : layer->m_regions) {
            region->m_infill_moved_to_upper_layer = false;
            // Role bit 2 (infill) of the role-resolved combine masks; the perimeter bits are owned by combine_perimeters().
            region->m_combine_sub_mask &= uint8_t(~LayerRegion::CombineRoleInfill);
            region->m_combine_top_mask &= uint8_t(~LayerRegion::CombineRoleInfill);
        }

    // Work on each region separately.
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        const PrintRegion &region                        = this->printing_region(region_id);
        const size_t       combine_infill_every_n_layers = region.config().infill_every_layers.value;
        const bool         automatic_infill_combination  = region.config().automatic_infill_combination;
        const bool         enable_combine_infill         = automatic_infill_combination || combine_infill_every_n_layers >= 2;

        if (!enable_combine_infill || region.config().fill_density == 0.) {
            continue;
        }
        // The settings stay as they are.
        if (Arachne3D::infill_on_every_layer(*this, region.config())) {
            continue;
        }

        // Limit the number of combined layers to the maximum height allowed by this regions' nozzle.
        //FIXME limit the layer height to max_layer_height
        const double nozzle_diameter = std::min(this->print()->config().nozzle_diameter.get_at(region.config().infill_extruder.value - 1),
                                                this->print()->config().nozzle_diameter.get_at(region.config().solid_infill_extruder.value - 1));

        const double automatic_infill_combination_max_layer_height = region.config().automatic_infill_combination_max_layer_height.get_abs_value(nozzle_diameter);
        const double max_combine_layer_height                      = automatic_infill_combination ? std::min(automatic_infill_combination_max_layer_height, nozzle_diameter) : nozzle_diameter;

        // define the combinations
        std::vector<size_t> combine(m_layers.size(), 0);
        {
            double current_height = 0.;
            size_t num_layers = 0;
            for (size_t layer_idx = 0; layer_idx < m_layers.size(); ++ layer_idx) {
                m_print->throw_if_canceled();
                const Layer &layer = *m_layers[layer_idx];
                if (layer.id() == 0)
                    // Skip first print layer (which may not be first layer in array because of raft).
                    continue;

                // Check whether the combination of this layer with the lower layers' buffer
                // would exceed max layer height or max combined layer count.
                if (current_height + layer.height >= max_combine_layer_height + EPSILON || (!automatic_infill_combination && num_layers >= combine_infill_every_n_layers)) {
                    // Append combination to lower layer.
                    combine[layer_idx - 1] = num_layers;
                    current_height = 0.;
                    num_layers = 0;
                }

                current_height += layer.height;
                ++ num_layers;
            }
            
            // Append lower layers (if any) to uppermost layer.
            combine[m_layers.size() - 1] = num_layers;
        }
        
        // loop through layers to which we have assigned layers to combine
        for (size_t layer_idx = 0; layer_idx < m_layers.size(); ++ layer_idx) {
            m_print->throw_if_canceled();
            size_t num_layers = combine[layer_idx];
			if (num_layers <= 1)
                continue;
            // Get all the LayerRegion objects to be combined.
            std::vector<LayerRegion*> layerms;
            layerms.reserve(num_layers);
			for (size_t i = layer_idx + 1 - num_layers; i <= layer_idx; ++ i)
                layerms.emplace_back(m_layers[i]->regions()[region_id]);
            // We need to perform a multi-layer intersection, so let's split it in pairs.
            // Initialize the intersection with the candidates of the lowest layer.
            ExPolygons intersection = to_expolygons(layerms.front()->fill_surfaces().filter_by_type(stInternal));
            // Start looping from the second layer and intersect the current intersection with it.
            for (size_t i = 1; i < layerms.size(); ++ i)
                intersection = intersection_ex(layerms[i]->fill_surfaces().filter_by_type(stInternal), intersection);
            double area_threshold = layerms.front()->infill_area_threshold();
            if (! intersection.empty() && area_threshold > 0.)
                intersection.erase(std::remove_if(intersection.begin(), intersection.end(), 
                    [area_threshold](const ExPolygon &expoly) { return expoly.area() <= area_threshold; }), 
                    intersection.end());
            if (intersection.empty())
                continue;
//            Slic3r::debugf "  combining %d %s regions from layers %d-%d\n",
//                scalar(@$intersection),
//                ($type == stInternal ? 'internal' : 'internal-solid'),
//                $layer_idx-($every-1), $layer_idx;
            // intersection now contains the regions that can be combined across the full amount of layers,
            // so let's remove those areas from all layers.
            Polygons intersection_with_clearance;
            intersection_with_clearance.reserve(intersection.size());
            float clearance_offset = 
                0.5f * layerms.back()->flow(frPerimeter).scaled_width() +
             // Because fill areas for rectilinear and honeycomb are grown 
             // later to overlap perimeters, we need to counteract that too.
                ((region.config().fill_pattern == ipRectilinear   ||
                  region.config().fill_pattern == ipMonotonic     ||
                  region.config().fill_pattern == ipGrid          ||
                  region.config().fill_pattern == ipLine          ||
                  region.config().fill_pattern == ipHoneycomb) ? 1.5f : 0.5f) * 
                    layerms.back()->flow(frSolidInfill).scaled_width();
            for (ExPolygon &expoly : intersection)
                polygons_append(intersection_with_clearance, offset(expoly, clearance_offset));
            for (LayerRegion *layerm : layerms) {
                Polygons internal = to_polygons(std::move(layerm->fill_surfaces().filter_by_type(stInternal)));
                layerm->m_fill_surfaces.remove_type(stInternal);
                layerm->m_fill_surfaces.append(diff_ex(internal, intersection_with_clearance), stInternal);
                if (layerm == layerms.back()) {
                    // Apply surfaces back with adjusted depth to the uppermost layer.
                    Surface templ(stInternal, ExPolygon());
                    templ.thickness = 0.;
                    for (LayerRegion *layerm2 : layerms)
                        templ.thickness += layerm2->layer()->height;
                    templ.thickness_layers = (unsigned short)layerms.size();
                    layerm->m_fill_surfaces.append(intersection, templ);
                } else {
                    // Save void surfaces and mark this thin layer for CoolingBuffer deferral.
                    layerm->m_fill_surfaces.append(
                        intersection_ex(internal, intersection_with_clearance),
                        stInternalVoid);
                    layerm->m_infill_moved_to_upper_layer = true;
                    layerm->m_combine_sub_mask |= LayerRegion::CombineRoleInfill;
                }
            }
            // The group top receives the merged infill (the intersection is non-empty here, so at least one sub-layer was marked).
            layerms.back()->m_combine_top_mask |= LayerRegion::CombineRoleInfill;

            // Solid infill bands between the innermost perimeter and the sparse infill
            // (stInternalSolid: solid_infill_below_area narrow regions, vertical-shell
            // columns) coarsen with their two neighbours instead of on their own grouping:
            // they combine with this group only when both the internal perimeters
            // (perimeters_moved_to_upper_layer, set by combine_perimeters in
            // make_perimeters) and the sparse infill (the intersection above; an empty
            // sparse intersection already continued past this group) moved to this group
            // top. This keeps the group interior's column heights consistent — thick
            // walls, thick solid bands, thick sparse infill — and leaves no thin solid
            // strips orphaned beside voided walls on the sub-layers. When either
            // neighbour keeps the fine resolution, the bands keep it too.
            bool walls_moved_to_group_top = true;
            for (size_t i = 0; i + 1 < layerms.size(); ++ i)
                if (! layerms[i]->perimeters_moved_to_upper_layer()) {
                    walls_moved_to_group_top = false;
                    break;
                }
            if (walls_moved_to_group_top) {
                ExPolygons solid_intersection = to_expolygons(layerms.front()->fill_surfaces().filter_by_type(stInternalSolid));
                for (size_t i = 1; i < layerms.size(); ++ i)
                    solid_intersection = intersection_ex(layerms[i]->fill_surfaces().filter_by_type(stInternalSolid), solid_intersection);
                if (area_threshold > 0.)
                    solid_intersection.erase(std::remove_if(solid_intersection.begin(), solid_intersection.end(),
                        [area_threshold](const ExPolygon &expoly) { return expoly.area() <= area_threshold; }),
                        solid_intersection.end());
                if (! solid_intersection.empty()) {
                    Polygons solid_clearance;
                    solid_clearance.reserve(solid_intersection.size());
                    for (ExPolygon &expoly : solid_intersection)
                        polygons_append(solid_clearance, offset(expoly, clearance_offset));
                    for (LayerRegion *layerm : layerms) {
                        Polygons solid = to_polygons(std::move(layerm->fill_surfaces().filter_by_type(stInternalSolid)));
                        layerm->m_fill_surfaces.remove_type(stInternalSolid);
                        layerm->m_fill_surfaces.append(diff_ex(solid, solid_clearance), stInternalSolid);
                        if (layerm == layerms.back()) {
                            Surface templ(stInternalSolid, ExPolygon());
                            templ.thickness = 0.;
                            for (LayerRegion *layerm2 : layerms)
                                templ.thickness += layerm2->layer()->height;
                            templ.thickness_layers = (unsigned short)layerms.size();
                            layerm->m_fill_surfaces.append(solid_intersection, templ);
                        } else {
                            layerm->m_fill_surfaces.append(
                                intersection_ex(solid, solid_clearance),
                                stInternalVoid);
                            layerm->m_infill_moved_to_upper_layer = true;
                            layerm->m_combine_sub_mask |= LayerRegion::CombineRoleInfill;
                        }
                    }
                    layerms.back()->m_combine_top_mask |= LayerRegion::CombineRoleInfill;
                }
            }
        }
    }
} // void PrintObject::combine_infill()

namespace {

// One loop (closed ExtrusionLoop or open ExtrusionMultiPath) of a role on one layer.
struct RoleLoop {
    const ExtrusionEntity *entity           { nullptr };
    size_t                 island_idx       { 0 };      // position in LayerRegion::m_perimeters.entities
    int                    perimeter_index  { -1 };     // from the first path, -1 if absent
    bool                   is_open          { false };
    bool                   clockwise        { false };  // closed loops only
    bool                   mixed            { false };  // has matching and non-matching paths (incl. bridges)
    BoundingBox            bbox;
    double                 min_spacing_path { 0. };     // scaled; min of width - height * (1 - pi/4)
    double                 length           { 0. };     // scaled
    size_t                 line_begin       { 0 };      // its segments among those of its index
    size_t                 line_end         { 0 };
};

// Per-island loop counts, so that two layers can be compared for equal topology.
struct RoleIslandTopology {
    std::map<std::pair<int, int>, int> loops_per_depth; // (island_idx, perimeter_index) -> loop count
    std::map<int, int>                 holes_per_island; // island_idx -> clockwise closed loop count
    bool operator==(const RoleIslandTopology &o) const
        { return loops_per_depth == o.loops_per_depth && holes_per_island == o.holes_per_island; }
    bool operator!=(const RoleIslandTopology &o) const { return ! (*this == o); }
};

// Read-only (after construction) index of the loops of one role on one layer region.
class RoleLoopIndex
{
public:
    using Distancer = AABBTreeLines::LinesDistancer<Line>;

    template<typename RoleFn>
    RoleLoopIndex(const LayerRegion &layerm, RoleFn &&role_matches)
    {
        std::vector<Line> lines;
        std::map<int, std::vector<Line>>    depth_lines;
        std::map<int, std::vector<uint32_t>> depth_owner;
        const auto &islands = layerm.perimeters().entities;
        for (size_t island_idx = 0; island_idx < islands.size(); ++ island_idx) {
            const auto *island = dynamic_cast<const ExtrusionEntityCollection*>(islands[island_idx]);
            if (island == nullptr)
                continue;
            for (const ExtrusionEntity *child : island->entities) {
                const std::vector<ExtrusionPath> *paths = nullptr;
                bool is_open = false, clockwise = false;
                if (auto *loop = dynamic_cast<const ExtrusionLoop*>(child)) {
                    paths = &loop->paths;
                    clockwise = loop->is_clockwise();
                } else if (auto *mpath = dynamic_cast<const ExtrusionMultiPath*>(child)) {
                    paths = &mpath->paths;
                    is_open = true;
                } else
                    continue; // bare ExtrusionPath: overhang extras, two-pass copies
                size_t n_match = 0, n_other = 0;
                for (const ExtrusionPath &p : *paths)
                    (role_matches(p.role()) ? n_match : n_other) ++;
                if (n_match == 0)
                    continue;
                RoleLoop rl;
                rl.entity     = child;
                rl.island_idx = island_idx;
                rl.is_open    = is_open;
                rl.clockwise  = clockwise;
                rl.mixed      = n_other > 0;
                rl.min_spacing_path = DBL_MAX;
                Points pts;
                for (const ExtrusionPath &p : *paths) {
                    if (p.polyline.points.empty())
                        continue;
                    if (rl.perimeter_index < 0 && p.attributes().perimeter_index.has_value())
                        rl.perimeter_index = int(*p.attributes().perimeter_index);
                    if (role_matches(p.role()))
                        rl.min_spacing_path = std::min(rl.min_spacing_path,
                            scale_(double(p.width()) - double(p.height()) * (1. - 0.25 * M_PI)));
                    for (const Point &pt : p.polyline.points)
                        if (pts.empty() || pts.back() != pt)
                            pts.emplace_back(pt);
                }
                if (pts.size() < 2)
                    continue;
                if (rl.min_spacing_path == DBL_MAX)
                    rl.min_spacing_path = 0.;
                if (! is_open && pts.back() == pts.front())
                    pts.pop_back();
                if (pts.size() < 2)
                    continue;
                rl.bbox = BoundingBox(pts);
                rl.line_begin = lines.size();
                const uint32_t loop_idx = uint32_t(m_loops.size());
                for (size_t i = 0; i + 1 < pts.size(); ++ i) {
                    lines.emplace_back(pts[i], pts[i + 1]);
                    m_line_owner.emplace_back(loop_idx);
                    depth_lines[rl.perimeter_index].emplace_back(lines.back());
                    depth_owner[rl.perimeter_index].emplace_back(loop_idx);
                    rl.length += lines.back().length();
                }
                if (! is_open && pts.size() > 2) {
                    lines.emplace_back(pts.back(), pts.front());
                    m_line_owner.emplace_back(loop_idx);
                    depth_lines[rl.perimeter_index].emplace_back(lines.back());
                    depth_owner[rl.perimeter_index].emplace_back(loop_idx);
                    rl.length += lines.back().length();
                }
                rl.line_end = lines.size();
                m_loops.emplace_back(std::move(rl));
            }
        }
        if (! lines.empty())
            m_distancer = Distancer(std::move(lines));
        for (auto &kv : depth_lines) {
            DepthIndex &di = m_by_depth[kv.first];
            di.owner       = std::move(depth_owner[kv.first]);
            di.distancer   = Distancer(std::move(kv.second));
        }
    }

    bool           empty()      const { return m_loops.empty(); }
    size_t         loop_count() const { return m_loops.size(); }
    const RoleLoop& loop(size_t i) const { return m_loops[i]; }

    // Nearest role-loop segment to pt. line_dir is the unit direction of that segment.
    bool nearest(const Point &pt, double &dist, size_t &loop_idx, Vec2d &line_dir, Vec2d &nearest_pt) const
    {
        if (m_loops.empty())
            return false;
        auto [d, line_id, np] = m_distancer.distance_from_lines_extra<false>(pt);
        if (line_id >= m_line_owner.size())
            return false;
        const Line &l = m_distancer.get_line(line_id);
        const Vec2d dir = (l.b - l.a).cast<double>();
        const double len = dir.norm();
        dist       = d;
        loop_idx   = m_line_owner[line_id];
        line_dir   = len > 0. ? Vec2d(dir / len) : Vec2d(1., 0.);
        nearest_pt = np;
        return true;
    }

    // Same, restricted to the loops of one perimeter_index (-1 = absent). False if there are none.
    bool nearest(const Point &pt, int perimeter_index, double &dist, size_t &loop_idx, Vec2d &line_dir, Vec2d &nearest_pt) const
    {
        auto it = m_by_depth.find(perimeter_index);
        if (it == m_by_depth.end())
            return false;
        const DepthIndex &di = it->second;
        auto [d, line_id, np] = di.distancer.distance_from_lines_extra<false>(pt);
        if (line_id >= di.owner.size())
            return false;
        const Line &l = di.distancer.get_line(line_id);
        const Vec2d dir = (l.b - l.a).cast<double>();
        const double len = dir.norm();
        dist       = d;
        loop_idx   = di.owner[line_id];
        line_dir   = len > 0. ? Vec2d(dir / len) : Vec2d(1., 0.);
        nearest_pt = np;
        return true;
    }

    // The nearest segment of one loop which is within max_dist of pt and whose direction is within ~60 degrees of t.
    bool nearest_along(const Point &pt, size_t loop_idx, double max_dist, const Vec2d &t, Vec2d &line_dir,
                       Vec2d &nearest_pt) const
    {
        const RoleLoop &loop  = m_loops[loop_idx];
        const Vec2d     p     = pt.cast<double>();
        bool            found = false;
        for (size_t i = loop.line_begin; i < loop.line_end; ++ i) {
            const Line  &l   = m_distancer.get_line(i);
            const Vec2d  a   = l.a.cast<double>();
            const Vec2d  ab  = l.b.cast<double>() - a;
            const double len = ab.norm();
            if (len <= 0. || std::abs(t.dot(ab)) < 0.5 * len)
                continue;
            const Vec2d  np = a + ab * std::clamp((p - a).dot(ab) / (len * len), 0., 1.);
            const double d  = (p - np).norm();
            if (d <= max_dist) {
                max_dist   = d;
                line_dir   = ab / len;
                nearest_pt = np;
                found      = true;
            }
        }
        return found;
    }

    RoleIslandTopology topology() const
    {
        RoleIslandTopology t;
        for (const RoleLoop &l : m_loops) {
            ++ t.loops_per_depth[{ int(l.island_idx), l.perimeter_index }];
            if (! l.is_open && l.clockwise)
                ++ t.holes_per_island[int(l.island_idx)];
        }
        return t;
    }

private:
    std::vector<RoleLoop>  m_loops;
    std::vector<uint32_t>  m_line_owner;
    Distancer              m_distancer;
    struct DepthIndex {
        Distancer             distancer;
        std::vector<uint32_t> owner;
    };
    std::map<int, DepthIndex> m_by_depth;
};

// Lazily filled per-layer cache of RoleLoopIndex; valid only inside one role spec
// (the apply phase mutates loops, windows never reuse an applied layer).
class RoleIndexCache
{
public:
    explicit RoleIndexCache(size_t n_layers) : m_cache(n_layers) {}

    template<typename RoleFn>
    const RoleLoopIndex& get(size_t layer_idx, const LayerRegion &layerm, RoleFn &&role_matches)
    {
        auto &slot = m_cache[layer_idx];
        if (! slot) {
            slot = std::make_unique<RoleLoopIndex>(layerm, role_matches);
            ++ m_builds;
            m_total_loops += slot->loop_count();
        }
        return *slot;
    }
    size_t builds() const { return m_builds; }
    size_t total_loops() const { return m_total_loops; }

private:
    std::vector<std::unique_ptr<RoleLoopIndex>> m_cache;
    size_t                                      m_builds { 0 };
    size_t                                      m_total_loops { 0 };
};

// Ordered points of a role loop, derived exactly like RoleLoopIndex does.
static Points role_loop_points(const RoleLoop &loop)
{
    const std::vector<ExtrusionPath> *paths = nullptr;
    if (auto *l = dynamic_cast<const ExtrusionLoop*>(loop.entity))
        paths = &l->paths;
    else if (auto *m = dynamic_cast<const ExtrusionMultiPath*>(loop.entity))
        paths = &m->paths;
    Points pts;
    if (paths == nullptr)
        return pts;
    for (const ExtrusionPath &p : *paths)
        for (const Point &pt : p.polyline.points)
            if (pts.empty() || pts.back() != pt)
                pts.emplace_back(pt);
    if (! loop.is_open && pts.size() > 1 && pts.back() == pts.front())
        pts.pop_back();
    return pts;
}

// legacy_mask_v3: one eligible (non-mixed) loop of a role on one layer, with the data of the per-loop masks.
struct V3Loop {
    ExtrusionEntity *entity          { nullptr };
    size_t           island_idx      { 0 };       // position in LayerRegion::m_perimeters.entities
    int              perimeter_index { -1 };
    bool             is_open         { false };
    bool             clockwise       { false };
    BoundingBox      bbox;
    Polylines        polylines;                   // role-matching path polylines
    double           width           { 0. };      // scaled nominal width: median path width
    // Masks (union of the offsets of `polylines` by a radius), one per radius requested so far.
    std::vector<std::pair<float, Polygons>> masks;
};
struct V3Layer {
    bool                built { false };
    std::vector<V3Loop> loops;
};

// Counters for the one-line debug summary of the per-loop matching (no influence on decisions).
struct CombineStats {
    size_t sub_loops = 0, matched_loops = 0, windows = 0, windows_combined = 0, loops_combined = 0;
    // arc_coverage
    size_t arc_runs = 0, arc_boundaries = 0;
    double arc_len = 0., arc_void_len = 0.; // scaled
    size_t arc_short_partial_voids = 0, arc_short_whole_voids = 0; // diagnostics (partial voids shorter than min_arc must stay 0)
    double arc_shortest_partial_void = DBL_MAX; // scaled
    // combine_perimeters_atomic_fragments
    size_t atomic_groups = 0, atomic_groups_dropped = 0, atomic_fragments_dropped = 0;
};

// combine_perimeters_atomic_fragments: the open fragments (ExtrusionMultiPath) of one wall line (same island and
// same perimeter depth) are combined all together or not at all. `combinable` (ascending top loop indices) is
// filtered in place. info(t) -> { island_idx, perimeter_index, is_open, mixed } of top loop t.
// Closed loops, mixed loops (bridges / other roles) and singleton groups are untouched.
template<typename InfoFn>
static void apply_atomic_fragment_filter(std::vector<size_t> &combinable, size_t n_loops, InfoFn &&info, CombineStats &stats)
{
    struct Group { size_t members = 0, combinable = 0; };
    std::map<std::pair<size_t, int>, Group> groups;
    for (size_t t = 0; t < n_loops; ++ t) {
        const auto [island, depth, is_open, mixed] = info(t);
        if (is_open && ! mixed)
            ++ groups[{ island, depth }].members;
    }
    for (size_t t : combinable) {
        const auto [island, depth, is_open, mixed] = info(t);
        if (is_open && ! mixed)
            ++ groups[{ island, depth }].combinable;
    }
    bool any_drop = false;
    for (const auto &kv : groups) {
        const Group &g = kv.second;
        if (g.members < 2)
            continue;
        ++ stats.atomic_groups;
        if (g.combinable > 0 && g.combinable < g.members) {
            ++ stats.atomic_groups_dropped;
            stats.atomic_fragments_dropped += g.combinable;
            any_drop = true;
        }
    }
    if (! any_drop)
        return;
    combinable.erase(std::remove_if(combinable.begin(), combinable.end(), [&](size_t t) {
        const auto [island, depth, is_open, mixed] = info(t);
        if (! is_open || mixed)
            return false;
        const Group &g = groups[{ island, depth }];
        return g.members >= 2 && g.combinable < g.members;
    }), combinable.end());
}

// The walls of an inner role which the combine report counts: the loops and open lines of a layer region with a
// path of that role, bridging parts included. fn(wall, paths).
template<typename HasRole, typename Fn>
static void for_each_role_wall(const LayerRegion &layerm, HasRole &&has_role, Fn &&fn)
{
    for (const ExtrusionEntity *ee : layerm.perimeters().entities) {
        const auto *island = dynamic_cast<const ExtrusionEntityCollection*>(ee);
        if (island == nullptr)
            continue;
        for (const ExtrusionEntity *child : island->entities) {
            const ExtrusionPaths *paths = nullptr;
            if (const auto *loop = dynamic_cast<const ExtrusionLoop*>(child))
                paths = &loop->paths;
            else if (const auto *mpath = dynamic_cast<const ExtrusionMultiPath*>(child))
                paths = &mpath->paths;
            if (paths != nullptr && std::any_of(paths->begin(), paths->end(),
                    [&has_role](const ExtrusionPath &p) { return has_role(p.role()); }))
                fn(child, *paths);
        }
    }
}

// A line of this width and height which the combine test refuses for a bead H tall (mm): into the report's numbers
// of the too narrow lines, with the width which the test asks of it.
static void note_narrow_line(CombineReport::Role &report, const double H, const double width, const double height)
{
    const double need = H * M_PI / (0.95 * 4.) + height * (1. - 0.25 * M_PI);
    if (report.narrowest == 0.) {
        report.narrowest  = width;
        report.height_min = report.height_max = H;
        report.need_min   = report.need_max   = need;
    } else {
        report.narrowest  = std::min(report.narrowest, width);
        report.height_min = std::min(report.height_min, H);
        report.height_max = std::max(report.height_max, H);
        report.need_min   = std::min(report.need_min, need);
        report.need_max   = std::max(report.need_max, need);
    }
}

struct RoleLoopProbe {
    int    target      { -1 };  // loop of the other index that received >= 98% of the usable samples
    double max_lateral { 0. };  // worst normal-projected distance over the usable samples (scaled)
    double p90_lateral { 0. };  // 90th percentile of the same distances (the max when fewer than 10 usable samples)
    // For the combine report only.
    bool   split        { false }; // usable samples enough, but no loop received 98% of them
    double max_distance { 0. };    // farthest sample from its nearest segment, usable or not (scaled)
};

// Sample a loop at vertices, segment midpoints and every <= 1 mm, and cast every sample onto the
// nearest segment of the other layer. Samples whose nearest segment is not within ~60 degrees of
// parallel (corner spikes) are skipped: they count neither for nor against.
static RoleLoopProbe probe_role_loop(const RoleLoop &loop, const RoleLoopIndex &other)
{
    RoleLoopProbe result;
    const Points  pts = role_loop_points(loop);
    if (pts.size() < 2)
        return result;
    struct Sample { Point p; Vec2d t; double dist; size_t target; double lateral; };
    std::vector<Sample>      used; // the samples which count
    std::map<size_t, size_t> counts;
    size_t total = 0;
    auto lateral_of = [](const Point &p, const Vec2d &line_dir, const Vec2d &np) {
        return std::abs((p.cast<double>() - np).dot(Vec2d(- line_dir.y(), line_dir.x())));
    };
    auto sample = [&](const Point &p, const Vec2d &t) {
        ++ total;
        double d; size_t lid; Vec2d line_dir, np;
        if (! other.nearest(p, loop.perimeter_index, d, lid, line_dir, np))
            return;
        result.max_distance = std::max(result.max_distance, d);
        if (std::abs(t.dot(line_dir)) < 0.5)
            return;
        used.push_back({ p, t, d, lid, lateral_of(p, line_dir, np) });
        ++ counts[lid];
    };
    const size_t n_pts = pts.size();
    const size_t n_seg = (loop.is_open || n_pts < 3) ? n_pts - 1 : n_pts;
    const double step  = scale_(1.);
    for (size_t i = 0; i < n_seg; ++ i) {
        const Point &a = pts[i];
        const Point &b = pts[(i + 1) % n_pts];
        const Vec2d  ab = (b - a).cast<double>();
        const double len = ab.norm();
        if (len <= 0.)
            continue;
        const Vec2d t = ab / len;
        sample(a, t);
        if (loop.is_open && i + 1 == n_seg)
            sample(b, t);
        size_t parts = std::max<size_t>(2, size_t(std::ceil(len / step)));
        if (parts & 1)
            ++ parts; // keeps the midpoint
        for (size_t k = 1; k < parts; ++ k) {
            const Vec2d q = a.cast<double>() + ab * (double(k) / double(parts));
            sample(Point(coord_t(std::llround(q.x())), coord_t(std::llround(q.y()))), t);
        }
    }
    const size_t usable = used.size();
    if (total == 0 || usable < 2 || usable * 2 < total)
        return result; // too few usable samples
    size_t best = 0, best_count = 0;
    for (const auto &kv : counts)
        if (kv.second > best_count) {
            best       = kv.first;
            best_count = kv.second;
        }
    // Where walls meet, a sample is as near to a second wall as to the dominant one (the end of a line which stops on
    // the loop of a corner), and the search keeps either: it counts for the dominant one. Only asked where the probe
    // would refuse, so that a match found without it is not touched.
    if (best_count * 100 < usable * 98) {
        size_t nearer_others = 0; // samples which are strictly nearer to another wall
        for (Sample &s : used) {
            if (s.target == best)
                continue;
            Vec2d line_dir, np;
            if (other.nearest_along(s.p, best, s.dist + SCALED_EPSILON, s.t, line_dir, np)) {
                s.target  = best;
                s.lateral = lateral_of(s.p, line_dir, np);
                ++ best_count;
            } else if ((usable - ++ nearer_others) * 100 < usable * 98)
                break; // refused whatever the other samples are
        }
    }
    if (best_count * 100 < usable * 98) {
        result.split = true;
        return result; // no dominant target
    }
    result.target = int(best);
    std::vector<double> laterals;
    laterals.reserve(usable);
    for (const Sample &s : used)
        laterals.emplace_back(s.lateral);
    result.max_lateral = *std::max_element(laterals.begin(), laterals.end());
    if (laterals.size() < 10)
        result.p90_lateral = result.max_lateral;
    else {
        const size_t k = (laterals.size() * 9) / 10;
        std::nth_element(laterals.begin(), laterals.begin() + k, laterals.end());
        result.p90_lateral = laterals[k];
    }
    return result;
}

// The tests of one pair: the loop `s` of `own`, the loop of `other` which it is cast on, and that one cast back.
// Returns the index of that loop, or -1. `refusal` is written where -1 is returned, and only then.
static int match_role_pair(const RoleLoopIndex &own, size_t s, const RoleLoopIndex &other,
                           double shift_scaled, double nominal_spacing, bool tolerant,
                           CombineReport::Reason *refusal = nullptr)
{
    using Reason = CombineReport::Reason;
    const RoleLoop &S = own.loop(s);
    auto spacing = [&](const RoleLoop &l) { return l.min_spacing_path > 0. ? l.min_spacing_path : nominal_spacing; };
    auto half_spacing = [&](const RoleLoop &a, const RoleLoop &b) { return 0.5 * std::min(spacing(a), spacing(b)); };
    // Lateral acceptance. Strict: worst usable sample <= e_max (capped at half a spacing).
    // Tolerant: 90th percentile <= shift AND worst usable sample <= e_hard (half a spacing).
    auto lateral_ok = [&](const RoleLoopProbe &pr, const RoleLoop &a, const RoleLoop &b) {
        const double half = half_spacing(a, b);
        if (! tolerant) // capped by the shift
            return pr.max_lateral <= std::max(std::min(shift_scaled, half), 5.); // 5 nm: numeric floor
        // e_hard is half a spacing, NOT capped by the shift
        return pr.p90_lateral <= std::max(shift_scaled, 5.) && pr.max_lateral <= std::max(half, 5.);
    };
    auto refuse = [&](Reason reason) {
        if (refusal != nullptr)
            *refusal = reason;
        return -1;
    };
    // A probe which refuses: where a part of the wall probed is more than a line away from every wall of the other
    // layer, the wall is not there; else `near`.
    auto refuse_probe = [&](const RoleLoopProbe &pr, const RoleLoop &probed, Reason near) {
        return refuse(pr.max_distance > spacing(probed) ? Reason::NoWall : near);
    };
    if (S.mixed)
        return refuse(Reason::MixedKinds);
    const RoleLoopProbe fwd = probe_role_loop(S, other);
    if (fwd.target < 0)
        return refuse_probe(fwd, S, fwd.split ? Reason::Unassigned : Reason::NoWall);
    const RoleLoop &T = other.loop(size_t(fwd.target));
    if (T.mixed)
        return refuse(Reason::MixedKinds);
    if (T.perimeter_index != S.perimeter_index || T.is_open != S.is_open ||
        (! S.is_open && T.clockwise != S.clockwise))
        return refuse_probe(fwd, S, Reason::Unassigned);
    if (! lateral_ok(fwd, S, T))
        return refuse_probe(fwd, S, Reason::Moved);
    const RoleLoopProbe rev = probe_role_loop(T, own);
    if (rev.target != int(s))
        return refuse_probe(rev, T, rev.split || rev.target >= 0 ? Reason::Unassigned : Reason::NoWall);
    if (! lateral_ok(rev, S, T))
        return refuse_probe(rev, T, Reason::Moved);
    return fwd.target;
}

// Match the loops of a sub-layer to the loops of the top layer. Returns, for every top loop,
// the matched sub loop index or -1.
static std::vector<int> match_role_loops(const RoleLoopIndex &sub, const RoleLoopIndex &top,
                                         double shift_scaled, double nominal_spacing, bool tolerant, CombineStats &stats)
{
    const size_t ns = sub.loop_count(), nt = top.loop_count();
    std::vector<int> sub_to_top(ns, -1);
    // Proposal (sub -> top) and identity check (top -> sub).
    for (size_t s = 0; s < ns; ++ s) {
        ++ stats.sub_loops;
        sub_to_top[s] = match_role_pair(sub, s, top, shift_scaled, nominal_spacing, tolerant);
    }
    // One-to-one: a top loop proposed by several sub loops stays unmatched.
    {
        std::vector<int> proposers(nt, 0);
        for (size_t s = 0; s < ns; ++ s)
            if (sub_to_top[s] >= 0)
                ++ proposers[size_t(sub_to_top[s])];
        for (size_t s = 0; s < ns; ++ s)
            if (sub_to_top[s] >= 0 && proposers[size_t(sub_to_top[s])] > 1)
                sub_to_top[s] = -1;
    }
    // Island gate: matched pairs must map sub islands to top islands one-to-one.
    {
        std::map<size_t, std::set<size_t>> sub_to_top_isl, top_to_sub_isl;
        for (size_t s = 0; s < ns; ++ s)
            if (sub_to_top[s] >= 0) {
                const size_t si = sub.loop(s).island_idx, ti = top.loop(size_t(sub_to_top[s])).island_idx;
                sub_to_top_isl[si].insert(ti);
                top_to_sub_isl[ti].insert(si);
            }
        for (size_t s = 0; s < ns; ++ s)
            if (sub_to_top[s] >= 0) {
                const size_t si = sub.loop(s).island_idx, ti = top.loop(size_t(sub_to_top[s])).island_idx;
                if (sub_to_top_isl[si].size() > 1 || top_to_sub_isl[ti].size() > 1)
                    sub_to_top[s] = -1;
            }
    }
    // Topology gate: per (island pair, depth, kind) the loop counts of the two layers must be equal,
    // counting all loops of that kind (matched or not).
    {
        using Kind = std::tuple<size_t, int, bool, bool>; // island, perimeter_index, open, clockwise
        auto kind_of = [](const RoleLoop &l) { return Kind(l.island_idx, l.perimeter_index, l.is_open, ! l.is_open && l.clockwise); };
        auto count_kinds = [&](const RoleLoopIndex &idx) {
            std::map<Kind, int> c;
            for (size_t i = 0; i < idx.loop_count(); ++ i)
                ++ c[kind_of(idx.loop(i))];
            return c;
        };
        const std::map<Kind, int> sub_counts = count_kinds(sub), top_counts = count_kinds(top);
        std::map<std::pair<Kind, size_t>, std::vector<size_t>> groups; // (sub kind, top island) -> sub loops
        for (size_t s = 0; s < ns; ++ s)
            if (sub_to_top[s] >= 0)
                groups[{ kind_of(sub.loop(s)), top.loop(size_t(sub_to_top[s])).island_idx }].push_back(s);
        for (const auto &g : groups) {
            Kind tk = g.first.first;
            std::get<0>(tk) = g.first.second;
            auto it = top_counts.find(tk);
            if (it == top_counts.end() || it->second != sub_counts.at(g.first.first))
                for (size_t s : g.second)
                    sub_to_top[s] = -1;
        }
    }
    for (int v : sub_to_top)
        stats.matched_loops += v >= 0;
    std::vector<int> top_to_sub(nt, -1);
    for (size_t s = 0; s < ns; ++ s)
        if (sub_to_top[s] >= 0)
            top_to_sub[size_t(sub_to_top[s])] = int(s);
    return top_to_sub;
}

// ======================= arc_coverage (partial loops) =======================
// Entities (loops / multipaths whose paths ALL match the role) are chained into one ordered
// point list. "along" is the arc length in scaled units from the first point of the chain.

struct ArcPathSpan { double a0 { 0. }, a1 { 0. }, s_p { 0. }; }; // chain interval of one path; s_p in mm

struct ArcSample {
    Point  p;
    Vec2d  t0;      // tangent of the segment starting here
    Vec2d  t1;      // tangent of the segment ending here (equal to t0 away from vertices)
    double along;
};

struct ArcEntity {
    ExtrusionEntity         *entity          { nullptr };
    size_t                   island_idx      { 0 };
    int                      perimeter_index { -1 };
    bool                     is_open         { false };
    double                   spacing         { 0. };   // scaled, min over paths, 0 if unknown
    double                   total           { 0. };   // scaled chain length (closed: incl. closing segment)
    std::vector<ArcPathSpan> spans;
    std::vector<ArcSample>   samples;
};

struct ArcCover {
    bool     found  { false };
    bool     usable { false };
    double   lat    { 0. };
    uint32_t ent    { 0 };
    double   along  { 0. };
};

struct ArcHit {
    double   dist;
    uint32_t ent;
    double   along;
    Vec2d    dir;
    Vec2d    np;
};

class ArcLayerIndex
{
public:
    using Distancer = AABBTreeLines::LinesDistancer<Line>;

    template<typename RoleFn>
    ArcLayerIndex(const LayerRegion &layerm, RoleFn &&role_matches, double sample_step)
    {
        std::map<int, std::vector<Line>>                              depth_lines;
        std::map<int, std::vector<std::pair<uint32_t, double>>>       depth_info;
        const auto &islands = layerm.perimeters().entities;
        for (size_t island_idx = 0; island_idx < islands.size(); ++ island_idx) {
            const auto *island = dynamic_cast<const ExtrusionEntityCollection*>(islands[island_idx]);
            if (island == nullptr)
                continue;
            for (const ExtrusionEntity *child : island->entities) {
                const std::vector<ExtrusionPath> *paths = nullptr;
                bool is_open = false;
                if (auto *loop = dynamic_cast<const ExtrusionLoop*>(child))
                    paths = &loop->paths;
                else if (auto *mpath = dynamic_cast<const ExtrusionMultiPath*>(child)) {
                    paths = &mpath->paths;
                    is_open = true;
                } else
                    continue;
                bool eligible = ! paths->empty();
                for (const ExtrusionPath &p : *paths)
                    if (! role_matches(p.role())) {
                        eligible = false;
                        break;
                    }
                if (! eligible)
                    continue; // mixed or bridge: never touched
                ArcEntity e;
                e.entity     = const_cast<ExtrusionEntity*>(child);
                e.island_idx = island_idx;
                e.is_open    = is_open;
                double min_sp = DBL_MAX;
                Points pts;
                double pos = 0.;
                for (const ExtrusionPath &p : *paths) {
                    if (p.polyline.points.empty())
                        continue;
                    if (e.perimeter_index < 0 && p.attributes().perimeter_index.has_value())
                        e.perimeter_index = int(*p.attributes().perimeter_index);
                    const double s_p = double(p.width()) - double(p.height()) * (1. - 0.25 * M_PI);
                    min_sp = std::min(min_sp, scale_(s_p));
                    ArcPathSpan span;
                    span.s_p = s_p;
                    bool first = true;
                    for (const Point &q : p.polyline.points) {
                        if (pts.empty())
                            pts.emplace_back(q);
                        else if (q != pts.back()) {
                            pos += (q - pts.back()).cast<double>().norm();
                            pts.emplace_back(q);
                        }
                        if (first) {
                            span.a0 = pos;
                            first   = false;
                        }
                    }
                    span.a1 = pos;
                    e.spans.emplace_back(span);
                }
                e.spacing = min_sp == DBL_MAX ? 0. : min_sp;
                if (! is_open && pts.size() > 1 && pts.back() == pts.front())
                    pts.pop_back();
                if (pts.size() < 2 || (! is_open && pts.size() < 3))
                    continue;
                const size_t n = pts.size();
                std::vector<double> ap(n, 0.);
                for (size_t i = 1; i < n; ++ i)
                    ap[i] = ap[i - 1] + (pts[i] - pts[i - 1]).cast<double>().norm();
                e.total = ap.back() + (is_open ? 0. : (pts.front() - pts.back()).cast<double>().norm());
                if (e.total <= 0.)
                    continue;
                const uint32_t ent_idx = uint32_t(m_entities.size());
                const size_t   nseg    = is_open ? n - 1 : n;
                auto tangent = [&](size_t j) {
                    const Vec2d d = (pts[(j + 1) % n] - pts[j]).cast<double>();
                    const double l = d.norm();
                    return l > 0. ? Vec2d(d / l) : Vec2d(1., 0.);
                };
                for (size_t j = 0; j < nseg; ++ j) {
                    const Point &a = pts[j];
                    const Point &b = pts[(j + 1) % n];
                    const Vec2d  ab = (b - a).cast<double>();
                    const double len = ab.norm();
                    if (len <= 0.)
                        continue;
                    depth_lines[e.perimeter_index].emplace_back(a, b);
                    depth_info[e.perimeter_index].emplace_back(ent_idx, ap[j]);
                    const Vec2d t = ab / len;
                    const Vec2d t_in = j > 0 ? tangent(j - 1) : (is_open ? t : tangent(n - 1));
                    const size_t parts = std::max<size_t>(1, size_t(std::ceil(len / sample_step)));
                    for (size_t k = 0; k < parts; ++ k) {
                        const double f = double(k) / double(parts);
                        const Vec2d  q = a.cast<double>() + ab * f;
                        e.samples.push_back({ k == 0 ? a : Point(coord_t(std::llround(q.x())), coord_t(std::llround(q.y()))),
                                              t, k == 0 ? t_in : t, ap[j] + len * f });
                    }
                    if (is_open && j + 1 == nseg)
                        e.samples.push_back({ b, t, t, ap[j] + len });
                }
                if (e.samples.size() < 2)
                    continue;
                m_entities.emplace_back(std::move(e));
            }
        }
        for (auto &kv : depth_lines) {
            Group &g = m_groups[kv.first];
            g.info      = std::move(depth_info[kv.first]);
            g.distancer = Distancer(std::move(kv.second));
        }
    }

    bool empty() const { return m_entities.empty(); }
    const std::vector<ArcEntity>& entities() const { return m_entities; }

    // Nearest line of the entities with the given perimeter_index (-1 = absent).
    bool nearest(const Point &pt, int perimeter_index, ArcHit &h) const
    {
        auto it = m_groups.find(perimeter_index);
        if (it == m_groups.end())
            return false;
        const Group &g = it->second;
        auto [d, line_id, np] = g.distancer.distance_from_lines_extra<false>(pt);
        if (line_id >= g.info.size())
            return false;
        const Line &l = g.distancer.get_line(line_id);
        const Vec2d dir = (l.b - l.a).cast<double>();
        const double len = dir.norm();
        h.dist  = d;
        h.ent   = g.info[line_id].first;
        h.along = g.info[line_id].second + (np - l.a.cast<double>()).norm();
        h.dir   = len > 0. ? Vec2d(dir / len) : Vec2d(1., 0.);
        h.np    = np;
        return true;
    }

private:
    std::vector<ArcEntity> m_entities;
    struct Group {
        Distancer                                  distancer;
        std::vector<std::pair<uint32_t, double>>   info;
    };
    std::map<int, Group> m_groups;
};

class ArcIndexCache
{
public:
    explicit ArcIndexCache(size_t n_layers) : m_cache(n_layers) {}
    template<typename RoleFn>
    const ArcLayerIndex& get(size_t layer_idx, const LayerRegion &layerm, RoleFn &&role_matches, double step)
    {
        auto &slot = m_cache[layer_idx];
        if (! slot)
            slot = std::make_unique<ArcLayerIndex>(layerm, role_matches, step);
        return *slot;
    }
private:
    std::vector<std::unique_ptr<ArcLayerIndex>> m_cache;
};

// Cast every sample of A onto the nearest line of B (same perimeter_index); a sample whose nearest line
// is not within ~60 degrees of parallel is "unusable".
static void arc_cover(const ArcEntity &A, const ArcLayerIndex &B, std::vector<ArcCover> &out)
{
    out.assign(A.samples.size(), ArcCover());
    for (size_t i = 0; i < A.samples.size(); ++ i) {
        const ArcSample &s = A.samples[i];
        ArcHit h;
        if (! B.nearest(s.p, A.perimeter_index, h))
            continue;
        ArcCover &c = out[i];
        c.found  = true;
        c.ent    = h.ent;
        c.along  = h.along;
        c.usable = std::max(std::abs(s.t0.dot(h.dir)), std::abs(s.t1.dot(h.dir))) >= 0.5;
        const Vec2d n(- h.dir.y(), h.dir.x());
        c.lat    = std::abs((s.p.cast<double>() - h.np).dot(n));
    }
}

// A run of consecutive samples (cyclic for closed entities) as an along interval.
struct ArcRun {
    size_t first { 0 }, count { 0 };  // sample indices
    bool   whole { false };
    double a0    { 0. };              // along of the first sample (0 if whole)
    double len   { 0. };              // scaled
};

static inline double arc_along_ext(const ArcEntity &e, size_t i)
{
    const size_t n = e.samples.size();
    return i < n ? e.samples[i].along : e.total + e.samples[i - n].along;
}

// Maximal runs of true flags (cyclic merge for closed entities), no filtering.
static std::vector<ArcRun> arc_flag_runs(const ArcEntity &e, const std::vector<char> &f)
{
    const size_t N = f.size();
    const bool closed = ! e.is_open;
    std::vector<ArcRun> out;
    size_t n_true = 0;
    for (char c : f)
        n_true += c != 0;
    if (n_true == 0)
        return out;
    if (n_true == N) {
        ArcRun r;
        r.first = 0; r.count = N; r.whole = true; r.a0 = 0.; r.len = e.total;
        out.push_back(r);
        return out;
    }
    for (size_t s = 0; s < N; ++ s) {
        const bool prev = s > 0 ? f[s - 1] != 0 : (closed && f[N - 1] != 0);
        if (! f[s] || prev)
            continue;
        size_t c = 0;
        while (c < N && (closed ? f[(s + c) % N] != 0 : (s + c < N && f[s + c] != 0)))
            ++ c;
        ArcRun r;
        r.first = s; r.count = c; r.whole = false;
        r.a0  = e.samples[s].along;
        r.len = arc_along_ext(e, s + c) - arc_along_ext(e, s);
        out.push_back(r);
    }
    return out;
}

// Candidate flags -> accepted runs: absorb short fully-"hard" gaps, drop runs shorter than L_min.
static std::vector<ArcRun> arc_build_runs(const ArcEntity &e, const std::vector<char> &flags, const std::vector<char> &hard,
                                          double g_min, double L_min)
{
    const size_t N = flags.size();
    const bool closed = ! e.is_open;
    std::vector<ArcRun> rr = arc_flag_runs(e, flags);
    if (rr.empty() || rr.front().whole)
        return rr;
    std::vector<char> f2 = flags;
    for (size_t r = 0; r < rr.size(); ++ r) {
        size_t next = r + 1;
        if (next >= rr.size()) {
            if (! closed)
                continue;
            next = 0;
        }
        const size_t end = rr[r].first + rr[r].count;
        size_t ns = rr[next].first;
        if (ns < end)
            ns += N;
        if (ns <= end)
            continue;
        const double gap = arc_along_ext(e, ns) - arc_along_ext(e, end);
        if (gap >= g_min)
            continue;
        bool all_hard = true;
        for (size_t i = end; i < ns && all_hard; ++ i)
            all_hard = hard[i % N] != 0;
        if (all_hard)
            for (size_t i = end; i < ns; ++ i)
                f2[i % N] = 1;
    }
    rr = arc_flag_runs(e, f2);
    std::vector<ArcRun> out;
    for (const ArcRun &r : rr)
        if (r.whole || r.len >= L_min)
            out.push_back(r);
    return out;
}

static bool arc_in_run(const ArcEntity &e, const ArcRun &r, double x)
{
    if (r.whole)
        return true;
    double d = x - r.a0;
    if (! e.is_open) {
        d = std::fmod(d, e.total);
        if (d < 0.)
            d += e.total;
        if (d > e.total - 1. && r.len < e.total)   // numerically at the start
            d = 0.;
    }
    return d >= -1. && d <= r.len + 1.;
}

static bool arc_in_runs(const ArcEntity &e, const std::vector<ArcRun> &runs, double x)
{
    for (const ArcRun &r : runs)
        if (arc_in_run(e, r, x))
            return true;
    return false;
}

// Forbid the samples within +-step (along) of x, plus the sample at or before x. True if a flag was newly set.
static bool arc_forbid(const ArcEntity &e, std::vector<char> &forbid, double x, double step)
{
    const size_t N = e.samples.size();
    bool changed = false;
    auto set_range = [&](double lo, double hi) {
        auto it = std::lower_bound(e.samples.begin(), e.samples.end(), lo,
            [](const ArcSample &s, double v) { return s.along < v; });
        for (; it != e.samples.end() && it->along <= hi; ++ it) {
            char &c = forbid[size_t(it - e.samples.begin())];
            if (! c) {
                c = 1;
                changed = true;
            }
        }
    };
    if (e.is_open) {
        x = std::clamp(x, 0., e.total);
    } else {
        x = std::fmod(x, e.total);
        if (x < 0.)
            x += e.total;
    }
    set_range(x - step, x + step);
    if (! e.is_open) {
        if (x - step < 0.)
            set_range(x - step + e.total, e.total);
        if (x + step > e.total)
            set_range(0., x + step - e.total);
    }
    // sample at or before x
    auto it = std::upper_bound(e.samples.begin(), e.samples.end(), x,
        [](double v, const ArcSample &s) { return v < s.along; });
    size_t idx = it == e.samples.begin() ? (e.is_open ? 0 : N - 1) : size_t(it - e.samples.begin()) - 1;
    if (! forbid[idx]) {
        forbid[idx] = 1;
        changed = true;
    }
    return changed;
}

struct ArcPiece {
    ExtrusionPath path;
    double        a0, a1;
};

// Split the paths of an entity at the given sorted along positions (chain coordinates, see ArcLayerIndex).
static std::vector<ArcPiece> arc_split_paths(const std::vector<ExtrusionPath> &paths, const std::vector<double> &cuts)
{
    constexpr double eps = 10.;
    std::vector<ArcPiece> out;
    size_t ci = 0;
    double pos = 0.;
    bool   have_last = false;
    Point  last;
    for (const ExtrusionPath &path : paths) {
        const Points &pts = path.polyline.points;
        if (pts.empty())
            continue;
        if (have_last && pts.front() != last)
            pos += (pts.front() - last).cast<double>().norm();
        have_last = true;
        last = pts.back();
        while (ci < cuts.size() && cuts[ci] <= pos + eps)
            ++ ci;
        Points cur { pts.front() };
        double cur_a0 = pos;
        auto emit = [&](double a1) {
            if (cur.size() >= 2)
                out.push_back({ ExtrusionPath(Polyline(cur), path.attributes()), cur_a0, a1 });
        };
        for (size_t j = 1; j < pts.size(); ++ j) {
            const Point &p0 = pts[j - 1], &p1 = pts[j];
            const double L = (p1 - p0).cast<double>().norm();
            if (L <= 0.)
                continue;
            const double s0 = pos, s1 = pos + L;
            while (ci < cuts.size() && cuts[ci] < s1 - eps) {
                const double c = std::max(cuts[ci], s0);
                ++ ci;
                if (c <= cur_a0 + eps)
                    continue;
                const double f = (c - s0) / L;
                const Vec2d q = p0.cast<double>() + (p1 - p0).cast<double>() * f;
                const Point cp(coord_t(std::llround(q.x())), coord_t(std::llround(q.y())));
                if (cp != cur.back())
                    cur.push_back(cp);
                emit(c);
                cur = Points { cp };
                cur_a0 = c;
            }
            cur.push_back(p1);
            pos = s1;
        }
        emit(pos);
        while (ci < cuts.size() && cuts[ci] <= pos + eps)
            ++ ci;
    }
    return out;
}

static std::vector<double> arc_cut_positions(const ArcEntity &e, const std::vector<ArcRun> &runs)
{
    std::vector<double> cuts;
    for (const ArcRun &r : runs) {
        if (r.whole)
            continue;
        double a1 = r.a0 + r.len;
        for (double c : { r.a0, a1 }) {
            if (! e.is_open && c >= e.total)
                c -= e.total;
            if (c > 10. && c < e.total - 10.)
                cuts.push_back(c);
        }
    }
    std::sort(cuts.begin(), cuts.end());
    return cuts;
}


} // namespace

// Combine perimeters of specific roles across layers, analogous to combine_infill().
// For each role with every_layers >= 2:
//   - Groups layers by height (same algorithm as combine_infill stage 1).
//   - Checks geometry compatibility via fill_expolygons intersection.
//   - combine=true: scales flow on group-top using LayerRegion::flow() at
//     summed actual height; voids matching paths on non-top layers.
//   - combine=false (groove): only voids non-top paths.
// Known limitation: loop-to-loop spacing on the group-top layer reflects the
// original thin-layer offsets from PerimeterGenerator (a geometric approximation).
void PrintObject::combine_perimeters()
{
    // What the run before did not combine holds no longer.
    m_combine_report = {};

    if (this->print()->config().spiral_vase)
        return;

    // Nothing to combine when there is fewer than 2 layers.
    if (m_layers.size() < 2)
        return;

    // Reset the flag on every LayerRegion before re-running — Layer objects survive
    // posPerimeters invalidation, so a stale flag from the previous run must be cleared.
    for (Layer *layer : m_layers)
        for (LayerRegion *layerm : layer->m_regions) {
            layerm->m_perimeters_moved_to_upper_layer = false;
            layerm->m_perimeter_entity_count_pre_combine = -1;
            // Perimeter role bits of the role-resolved combine masks (the infill bit is owned by combine_infill()).
            layerm->m_combine_sub_mask &= uint8_t(~(LayerRegion::CombineRoleFirstInternal | LayerRegion::CombineRoleSecondInternal));
            layerm->m_combine_top_mask &= uint8_t(~(LayerRegion::CombineRoleFirstInternal | LayerRegion::CombineRoleSecondInternal));
        }

    struct RoleSpec {
        ExtrusionRole role;
        int           every_layers;
    };

    // Per role, over all regions: the layers on which a wall is left uncombined.
    std::array<std::set<size_t>, 2> uncombined_layers;

    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
        m_print->throw_if_canceled();
        const PrintRegion       &region = this->printing_region(region_id);
        const PrintRegionConfig &cfg    = region.config();

        if (cfg.perimeters == 0)
            continue;

        const double nozzle_d    = this->print()->config().nozzle_diameter.get_at(
            cfg.perimeter_extruder.value - 1);
        const double max_combine_h = nozzle_d;

        // A wall of which Arachne 3D made a part is printed on its own layer: it is neither the top of a group nor
        // below one. The first layer never is.
        const auto takes_no_part = [this, region_id](const size_t idx) {
            return m_layers[idx]->id() == 0 || m_layers[idx]->m_regions[region_id]->arachne_3d_walls();
        };

        const std::array<RoleSpec, 2> specs = {{
            { ExtrusionRole::FirstInternalPerimeter,  cfg.first_internal_perimeter_every_layers.value  },
            { ExtrusionRole::SecondInternalPerimeter, cfg.second_internal_perimeter_every_layers.value },
            // ExternalPerimeter is intentionally excluded: voiding the outer wall on sub-layers
            // has no lateral confinement and risks structural wall gaps.
        }};

        for (const RoleSpec &spec : specs) {
            if (spec.every_layers < 2)
                continue;

            // Map ExtrusionRole -> FlowRole for LayerRegion::flow().
            const FlowRole flow_role =
                (spec.role == ExtrusionRole::FirstInternalPerimeter) ? frFirstInternalPerimeter :
                                                                       frSecondInternalPerimeter;

            // Bitmask-safe role predicate (catches OverhangPerimeter variants too). Bridges excluded.
            auto role_matches = [&](ExtrusionRole r) -> bool {
                if (spec.role == ExtrusionRole::FirstInternalPerimeter)  return r.is_first_internal_perimeter() && !r.is_bridge();
                return r.is_second_internal_perimeter() && !r.is_bridge();
            };

            // Role-resolved combine masks (LayerRegion::m_combine_sub_mask / m_combine_top_mask).
            const uint8_t role_bit = (spec.role == ExtrusionRole::FirstInternalPerimeter) ?
                LayerRegion::CombineRoleFirstInternal : LayerRegion::CombineRoleSecondInternal;
            auto mark_combine_sub = [&](LayerRegion *rm) {
                rm->m_perimeters_moved_to_upper_layer = true;
                rm->m_combine_sub_mask |= role_bit;
            };
            auto mark_combine_top = [&](size_t top_idx) {
                m_layers[top_idx]->m_regions[region_id]->m_combine_top_mask |= role_bit;
            };

            // Per-spec role loop index cache (not used for decisions yet).
            RoleIndexCache role_index_cache(m_layers.size());
            CombineStats   stats;

            // The combine report: what of this role is left uncombined, and why. Nothing is decided by it.
            using Reason = CombineReport::Reason;
            const size_t         role_idx = spec.role == ExtrusionRole::FirstInternalPerimeter ? 0 : 1;
            CombineReport::Role &report   = m_combine_report.roles[role_idx];
            auto has_role = [role_idx](ExtrusionRole r) {
                return role_idx == 0 ? r.is_first_internal_perimeter() : r.is_second_internal_perimeter();
            };
            // Reasons are recorded by the loop methods only. A wall is known by its address: those methods empty
            // and delete entities, but make no new ones.
            const bool record_reasons = m_combine_reasons_recorded &&
                (cfg.combine_perimeters_method == cpmLoopStrict || cfg.combine_perimeters_method == cpmLoopTolerant);
            std::unordered_map<const ExtrusionEntity*, Reason> reasons;
            // Every wall of the role on a layer gets `reason`; one with paths of more than one kind is told as that.
            auto note_layer = [&](size_t idx, Reason reason) {
                for_each_role_wall(*m_layers[idx]->m_regions[region_id], has_role,
                    [&](const ExtrusionEntity *wall, const ExtrusionPaths &paths) {
                        const bool mixed = std::any_of(paths.begin(), paths.end(),
                            [&](const ExtrusionPath &p) { return ! role_matches(p.role()); });
                        reasons[wall] = mixed ? Reason::MixedKinds : reason;
                    });
            };
            // What a window is evaluated for, beside its plan: nothing, the reasons of all its layers, or only
            // those of its top layer, which the automatic mode leaves alone.
            enum class Record { Off, Window, TopOnly };
            // The length of the walls of the role on the layers covered, before any of them is combined. The report
            // leaves out the layers which take no part: the first, and those of Arachne 3D, whose own message tells it.
            for (size_t idx = 0; idx < m_layers.size(); ++ idx)
                if (! takes_no_part(idx))
                    for_each_role_wall(*m_layers[idx]->m_regions[region_id], has_role,
                        [&](const ExtrusionEntity *, const ExtrusionPaths &paths) {
                            for (const ExtrusionPath &p : paths)
                                if (has_role(p.role()))
                                    report.length += unscale<double>(p.length());
                        });

            // Stage 1: height-based grouping (mirrors combine_infill stage 1).
            std::vector<size_t> combine(m_layers.size(), 0);
            {
                double current_h = 0.;
                size_t n         = 0;
                for (size_t idx = 0; idx < m_layers.size(); ++idx) {
                    m_print->throw_if_canceled();
                    const Layer &layer = *m_layers[idx];
                    if (layer.id() == 0)
                        continue; // may not be first in array (raft)
                    if (takes_no_part(idx)) {
                        // The group below ends here.
                        if (n > 0)
                            combine[idx - 1] = n;
                        current_h = 0.;
                        n         = 0;
                        continue;
                    }
                    if (current_h + layer.height >= max_combine_h + EPSILON ||
                        n >= size_t(spec.every_layers)) {
                        combine[idx - 1] = n;
                        current_h = 0.;
                        n         = 0;
                    }
                    current_h += layer.height;
                    ++n;
                }
                combine[m_layers.size() - 1] = n;
            }

            // Apply an action to every path of a loop or multipath entity.
            auto for_each_loop_path = [](ExtrusionEntity *ee, auto &&action) {
                if (auto *loop = dynamic_cast<ExtrusionLoop *>(ee)) {
                    for (ExtrusionPath &path : loop->paths)
                        action(path);
                } else if (auto *mpath = dynamic_cast<ExtrusionMultiPath *>(ee)) {
                    for (ExtrusionPath &path : mpath->paths)
                        action(path);
                }
            };

            // ---- legacy_mask method: the previous union-mask algorithm (kept for comparison) ----
            // Walk island EECs in a layer region's m_perimeters and apply action.
            // Defined here (before Stage 2) so coverage-check lambdas can reference it.
            auto walk = [&](LayerRegion *rm, auto &&action) {
                for (ExtrusionEntity *ee : rm->m_perimeters.entities) {
                    auto *island = dynamic_cast<ExtrusionEntityCollection *>(ee);
                    if (!island)
                        continue;
                    for (ExtrusionEntity *child : island->entities) {
                        if (auto *loop = dynamic_cast<ExtrusionLoop *>(child)) {
                            for (ExtrusionPath &path : loop->paths)
                                action(path);
                        } else if (auto *mpath = dynamic_cast<ExtrusionMultiPath *>(child)) {
                            for (ExtrusionPath &path : mpath->paths)
                                action(path);
                        } else if (auto *path = dynamic_cast<ExtrusionPath *>(child)) {
                            action(*path);
                        }
                    }
                }
            };

            // ---- legacy_mask per-layer cache (pure speed-up; results identical to recomputing) ----
            // The polylines / mask of a layer depend only on that layer's role-matching paths and the
            // mask radius. Entries stay valid while the layer is unmutated; a window that is applied
            // erases the entries of the layers it mutated. Masks are keyed by radius (one slot per layer).
            struct LegacyLayerCache {
                bool      have_polylines { false };
                bool      have_mask      { false };
                float     mask_radius    { 0.f };
                Polylines polylines;
                Polygons  mask;
            };
            std::vector<LegacyLayerCache> legacy_cache;
            // Both legacy variants share the acceptance test; legacy_mask_v2 differs only in the apply flow.
            const bool is_legacy_method = cfg.combine_perimeters_method == cpmLegacyMask ||
                                          cfg.combine_perimeters_method == cpmLegacyMaskV2 ||
                                          cfg.combine_perimeters_method == cpmLegacyMaskV3;
            const bool legacy_v2        = cfg.combine_perimeters_method == cpmLegacyMaskV2;
            const bool legacy_v3        = cfg.combine_perimeters_method == cpmLegacyMaskV3;
            if (is_legacy_method)
                legacy_cache.resize(m_layers.size());
            // Per-layer cache of the mixed-loop veto (independent of the mask radius): -1 unknown, 0 / 1.
            std::vector<signed char> legacy_mixed_cache(m_layers.size(), -1);

            // Collect polylines from role-matching, non-empty paths in a region.
            auto legacy_collect_polylines = [&](LayerRegion *rm) -> Polylines {
                Polylines result;
                walk(rm, [&](ExtrusionPath &path) {
                    if (role_matches(path.role()) && !path.polyline.empty())
                        result.push_back(path.polyline);
                });
                return result;
            };

            // Build a displacement mask from role-matching paths: each centerline
            // expanded by exactly the accepted displacement (mask_half_width), not by
            // the bead footprint — the coverage test below is centerline-vs-mask, so
            // the mask radius is the accepted displacement, kept independent of
            // per-path widths. End caps must be ROUND: the collected polylines are loop
            // segments split at the seam, and the default butt cap cuts the mask flush
            // at the polyline end — the sub-layer's seam-corner segments then stick out
            // of the top mask as false fragments the width of the wall shift, rejecting
            // perfectly parallel walls. etOpenRound extends the cap by the radius past
            // the end, covering the seam region.
            auto legacy_build_mask = [&](LayerRegion *rm, float half_width) -> Polygons {
                Polygons mask;
                walk(rm, [&](ExtrusionPath &path) {
                    if (role_matches(path.role()) && !path.polyline.empty())
                        polygons_append(mask, offset(path.polyline, half_width, DefaultLineJoinType, DefaultLineMiterLimit, ClipperLib::etOpenRound));
                });
                return union_(mask);
            };


            // Mask radius of a window whose top layer is `top_idx` (see the comment in the window routine).
            auto legacy_mask_radius = [&](size_t top_idx) -> float {
                const float width_scaled = m_layers[top_idx]->m_regions[region_id]->flow(flow_role).scaled_width();
                const double shift_scaled = cfg.combine_perimeters_max_shift.percent ?
                    0.01 * cfg.combine_perimeters_max_shift.value * width_scaled :
                    double(scale_(cfg.combine_perimeters_max_shift.value));
                return float(std::max(shift_scaled, 5.));
            };
            auto legacy_polylines_of = [&](size_t idx) -> const Polylines& {
                LegacyLayerCache &c = legacy_cache[idx];
                if (! c.have_polylines) {
                    c.polylines      = legacy_collect_polylines(m_layers[idx]->m_regions[region_id]);
                    c.have_polylines = true;
                }
                return c.polylines;
            };
            auto legacy_mask_of = [&](size_t idx, float radius) -> const Polygons& {
                LegacyLayerCache &c = legacy_cache[idx];
                if (! c.have_mask || c.mask_radius != radius) {
                    c.mask        = legacy_build_mask(m_layers[idx]->m_regions[region_id], radius);
                    c.mask_radius = radius;
                    c.have_mask   = true;
                }
                return c.mask;
            };

            auto try_combine_window_legacy = [&](size_t group_start, size_t top_idx) -> bool {
                // Two-way coverage check: only combine when every sub-layer path is
                // geometrically covered by a top-layer path and vice versa.
                // Masks are built from actual path geometry — NOT fill_expolygons,
                // which is the infill region inside the innermost perimeter and has
                // no spatial overlap with perimeter centrelines.

                // Skip windows where any loop mixes bridge and non-bridge segments of
                // this role: voiding only the non-bridge segments would leave a gapped loop.
                {
                    bool has_mixed_loop = false;
                    for (size_t i = group_start; i <= top_idx && !has_mixed_loop; ++i) {
                        if (legacy_mixed_cache[i] >= 0) {
                            has_mixed_loop = legacy_mixed_cache[i] == 1;
                            continue;
                        }
                        bool layer_mixed = false;
                        LayerRegion *rm = m_layers[i]->m_regions[region_id];
                        for (ExtrusionEntity *ee : rm->m_perimeters.entities) {
                            auto *island = dynamic_cast<ExtrusionEntityCollection *>(ee);
                            if (!island) continue;
                            for (ExtrusionEntity *child : island->entities) {
                                auto *loop = dynamic_cast<ExtrusionLoop *>(child);
                                if (!loop) continue;
                                bool has_match = false, has_bridge_variant = false;
                                for (const ExtrusionPath &p : loop->paths) {
                                    if (role_matches(p.role()))
                                        has_match = true;
                                    else if (spec.role == ExtrusionRole::FirstInternalPerimeter
                                             ? p.role().is_first_internal_perimeter()
                                             : p.role().is_second_internal_perimeter())
                                        has_bridge_variant = true;
                                }
                                if (has_match && has_bridge_variant) { layer_mixed = true; break; }
                            }
                            if (layer_mixed) break;
                        }
                        legacy_mixed_cache[i] = layer_mixed ? 1 : 0;
                        has_mixed_loop = layer_mixed;
                    }
                    if (has_mixed_loop) return false;
                }

                // Only proceed when the top layer has perimeters for this region.
                LayerRegion *top_rm = m_layers[top_idx]->m_regions[region_id];
                if (top_rm->m_perimeters.entities.empty()) return false;

                // the legacy overlap setting (now combine_perimeters_max_shift) is the minimum footprint OVERLAP
                // required between the sub-layer and top-layer perimeters, as a percentage
                // of the nominal perimeter extrusion width: 100% means the perimeters
                // must be numerically coincident within the geometry tolerance (only
                // perfectly vertical walls combine), 0% means no overlap is required but
                // the beads must still touch (loosest). A required overlap of X accepts a
                // horizontal centerline displacement of (1 − X/100) × width. The test is
                // centerline-vs-mask (diff_pl of the centerlines against the masks), so
                // the mask radius IS the accepted displacement: each centerline is
                // expanded by exactly that, independent of per-path widths (Arachne
                // variable-width paths would otherwise drift the semantics by
                // (w_path − w_nominal)/2). The radius is floored at a few nanometres
                // (SCALING_FACTOR is 1e-6, so 5 units = 5 nm) so 100% still admits
                // exactly coincident walls — a zero Clipper offset would vanish.
                // Residual diff fragments (numeric noise) must stay within a small
                // fraction of the width: longest ≤ 0.25 × width, total ≤ 0.5 × width.
                const float width_scaled = m_layers[top_idx]->m_regions[region_id]
                    ->flow(flow_role).scaled_width();
                // The mask radius is the max shift (old overlap X% == shift (100-X)%), floored at 5 nm.
                const float mask_half_width = legacy_mask_radius(top_idx);
                const float tol_half = 0.25f * width_scaled;
                auto passes_tolerance = [&](Polylines &&diff) -> bool {
                    double total = 0., longest = 0.;
                    for (const Polyline &pl : diff) {
                        double l = pl.length();
                        total  += l;
                        if (l > longest) longest = l;
                    }
                    return longest <= tol_half && total <= 2. * tol_half;
                };

                const Polylines &top_polylines = legacy_polylines_of(top_idx);
                if (top_polylines.empty()) return false;
                const Polygons  &top_mask      = legacy_mask_of(top_idx, mask_half_width);

                bool window_ok = true;
                for (size_t i = group_start; i < top_idx && window_ok; ++i) {
                    const Polylines &sub_polylines = legacy_polylines_of(i);
                    if (sub_polylines.empty()) { window_ok = false; break; }
                    // Sub→top: every sub-layer path must lie under a top-layer replacement.
                    if (!passes_tolerance(diff_pl(sub_polylines, top_mask))) { window_ok = false; break; }
                    // Top→sub: top-layer paths must not overhang sub-layer geometry.
                    if (!passes_tolerance(diff_pl(top_polylines, legacy_mask_of(i, mask_half_width)))) { window_ok = false; break; }
                }
                if (!window_ok) return false;

                // Sum actual layer heights for correct combined flow (not n * top_height).
                double H = 0.;
                for (size_t i = group_start; i <= top_idx; ++i)
                    H += m_layers[i]->height;

                if (legacy_v2) {
                    // Acceptance is region-wide in this method, so a single role-matching top path that
                    // violates the caps rejects the whole window (no combine): H must not exceed the
                    // nozzle diameter and every path needs H <= 0.95 * 4 * s_p / pi (merged width >= H).
                    if (H > nozzle_d + EPSILON)
                        return false;
                    bool caps_ok = true;
                    walk(m_layers[top_idx]->m_regions[region_id], [&](ExtrusionPath &path) {
                        if (!caps_ok || !role_matches(path.role()))
                            return;
                        const double s_p = double(path.attributes().width) - double(path.attributes().height) * (1. - 0.25 * M_PI);
                        if (! (H <= 0.95 * 4. * s_p / M_PI))
                            caps_ok = false;
                    });
                    if (!caps_ok)
                        return false;
                    // Per-path flow: keep the spacing s_p, height H, width s_p + H*(1 - pi/4), mm3_per_mm = H * s_p
                    // (conserves the volume, preserves Arachne per-path widths).
                    walk(m_layers[top_idx]->m_regions[region_id], [&](ExtrusionPath &path) {
                        if (!role_matches(path.role()))
                            return;
                        ExtrusionAttributes a = path.attributes();
                        const double s_p = double(a.width) - double(a.height) * (1. - 0.25 * M_PI);
                        a.height     = float(H);
                        a.width      = float(s_p + H * (1. - 0.25 * M_PI));
                        a.mm3_per_mm = H * s_p;
                        path.set_attributes(a);
                    });
                } else {
                    Flow   cflow = m_layers[top_idx]->m_regions[region_id]->flow(flow_role, H);
                    float  ch    = float(H);
                    float  cw    = cflow.width();
                    double cmm3  = cflow.mm3_per_mm();

                    // Scale matching paths on the group-top layer.
                    walk(m_layers[top_idx]->m_regions[region_id], [&](ExtrusionPath &path) {
                        if (!role_matches(path.role()))
                            return;
                        ExtrusionAttributes a = path.attributes();
                        a.height     = ch;
                        a.width      = cw;
                        a.mm3_per_mm = cmm3;
                        path.set_attributes(a);
                    });
                }

                // Void matching paths on non-top layers. Clear the polyline so the
                // path carries no geometry; the role is intentionally preserved so
                // role-gated consumers (e.g. split_with_seam in GCode.cpp) see a
                // valid perimeter role and do not perform an out-of-bounds access.
                // Mark the layer region so GCodeGenerator::process_layer() can defer
                // the CoolingBuffer flush and evaluate the group under N×T.
                for (size_t i = group_start; i < top_idx; ++i) {
                    LayerRegion *sub_rm = m_layers[i]->m_regions[region_id];
                    // Stash this layer's pre-combine perimeter entity count (counted exactly
                    // like SeamPlacer::get_perimeter_count) so seam placement keeps seeing
                    // the layer's real perimeter structure while it belongs to a combine group.
                    if (sub_rm->m_perimeter_entity_count_pre_combine < 0) {
                        int entity_count = 0;
                        for (const ExtrusionEntity *ee : sub_rm->m_perimeters.entities) {
                            if (ee->is_collection()) {
                                entity_count += static_cast<const ExtrusionEntityCollection *>(ee)->entities.size();
                            } else {
                                if (const auto *ep = dynamic_cast<const ExtrusionPath *>(ee);
                                        ep && ep->attributes().pass_index.has_value()
                                        && *ep->attributes().pass_index == 0)
                                    continue;
                                ++ entity_count;
                            }
                        }
                        sub_rm->m_perimeter_entity_count_pre_combine = entity_count;
                    }
                    walk(sub_rm, [&](ExtrusionPath &path) {
                        if (!role_matches(path.role()))
                            return;
                        path.polyline = Polyline{};
                    });
                    mark_combine_sub(sub_rm);
                }
                mark_combine_top(top_idx);

                // Remove empty paths from loops/multipaths, then remove now-empty
                // containers and bare empty paths from each island's entity list.
                // Children of island EECs are owned by the EEC; use delete before erase.
                // Never erase from m_perimeters.entities — that would shift LayerIsland indices.
                for (size_t i = group_start; i < top_idx; ++i) {
                    LayerRegion *rm = m_layers[i]->m_regions[region_id];
                    for (ExtrusionEntity *ee : rm->m_perimeters.entities) {
                        auto *island = dynamic_cast<ExtrusionEntityCollection *>(ee);
                        if (!island) continue;
                        // Step 1: remove empty paths from inside loops and multipaths.
                        for (ExtrusionEntity *child : island->entities) {
                            if (auto *loop = dynamic_cast<ExtrusionLoop *>(child)) {
                                loop->paths.erase(
                                    std::remove_if(loop->paths.begin(), loop->paths.end(),
                                        [](const ExtrusionPath &p) { return p.polyline.empty(); }),
                                    loop->paths.end());
                            } else if (auto *mpath = dynamic_cast<ExtrusionMultiPath *>(child)) {
                                mpath->paths.erase(
                                    std::remove_if(mpath->paths.begin(), mpath->paths.end(),
                                        [](const ExtrusionPath &p) { return p.polyline.empty(); }),
                                    mpath->paths.end());
                            }
                        }
                        // Step 2: remove now-empty containers and bare empty paths.
                        auto &v = island->entities;
                        for (auto it = v.begin(); it != v.end(); ) {
                            bool empty = false;
                            if (auto *loop  = dynamic_cast<ExtrusionLoop *>(*it))
                                empty = loop->paths.empty();
                            else if (auto *mpath = dynamic_cast<ExtrusionMultiPath *>(*it))
                                empty = mpath->paths.empty();
                            else if (auto *path = dynamic_cast<ExtrusionPath *>(*it))
                                empty = path->polyline.empty();
                            if (empty) { delete *it; it = v.erase(it); }
                            else ++it;
                        }
                    }
                }
                // The window's layers were mutated: drop their cached polylines / masks.
                for (size_t i = group_start; i <= top_idx; ++i) {
                    legacy_cache[i] = LegacyLayerCache{};
                    legacy_mixed_cache[i] = -1;
                }
                return true;
            };

            // Stash a layer's pre-combine perimeter entity count (counted exactly like
            // SeamPlacer::get_perimeter_count) so seam placement keeps seeing the layer's real
            // perimeter structure while it belongs to a combine group. Only the first voiding
            // on a layer region stashes (the other role spec must not overwrite it with a
            // post-combine count).
            auto stash_pre_combine_count = [](LayerRegion *sub_rm) {
                if (sub_rm->m_perimeter_entity_count_pre_combine >= 0)
                    return;
                int entity_count = 0;
                for (const ExtrusionEntity *ee : sub_rm->m_perimeters.entities) {
                    if (ee->is_collection()) {
                        entity_count += static_cast<const ExtrusionEntityCollection *>(ee)->entities.size();
                    } else {
                        if (const auto *ep = dynamic_cast<const ExtrusionPath *>(ee);
                                ep && ep->attributes().pass_index.has_value()
                                && *ep->attributes().pass_index == 0)
                            continue;
                        ++ entity_count;
                    }
                }
                sub_rm->m_perimeter_entity_count_pre_combine = entity_count;
            };

            // Remove empty paths from loops/multipaths, then remove now-empty containers and bare
            // empty paths from each island's entity list of the layers [group_start, top_idx).
            // Children of island EECs are owned by the EEC; use delete before erase.
            // Never erase from m_perimeters.entities - that would shift LayerIsland indices.
            auto purge_empty_perimeters = [&](size_t group_start, size_t top_idx) {
                for (size_t i = group_start; i < top_idx; ++i) {
                    LayerRegion *rm = m_layers[i]->m_regions[region_id];
                    for (ExtrusionEntity *ee : rm->m_perimeters.entities) {
                        auto *island = dynamic_cast<ExtrusionEntityCollection *>(ee);
                        if (!island) continue;
                        for (ExtrusionEntity *child : island->entities) {
                            if (auto *loop = dynamic_cast<ExtrusionLoop *>(child)) {
                                loop->paths.erase(
                                    std::remove_if(loop->paths.begin(), loop->paths.end(),
                                        [](const ExtrusionPath &p) { return p.polyline.empty(); }),
                                    loop->paths.end());
                            } else if (auto *mpath = dynamic_cast<ExtrusionMultiPath *>(child)) {
                                mpath->paths.erase(
                                    std::remove_if(mpath->paths.begin(), mpath->paths.end(),
                                        [](const ExtrusionPath &p) { return p.polyline.empty(); }),
                                    mpath->paths.end());
                            }
                        }
                        auto &v = island->entities;
                        for (auto it = v.begin(); it != v.end(); ) {
                            bool empty = false;
                            if (auto *loop  = dynamic_cast<ExtrusionLoop *>(*it))
                                empty = loop->paths.empty();
                            else if (auto *mpath = dynamic_cast<ExtrusionMultiPath *>(*it))
                                empty = mpath->paths.empty();
                            else if (auto *path = dynamic_cast<ExtrusionPath *>(*it))
                                empty = path->polyline.empty();
                            if (empty) { delete *it; it = v.erase(it); }
                            else ++it;
                        }
                    }
                }
            };

            // Height cap of one merged bead: the nozzle diameter in fixed mode; the automatic DP driver
            // lowers it to automatic_internal_perimeters_combination_max_layer_height.
            double window_h_cap = nozzle_d;

            // Result of evaluating one window (no mutation). `score` is the voided sub-layer loop length
            // (scaled); the arc method subtracts 0.5 mm per run boundary.
            struct ArcPlanData {
                const ArcLayerIndex                            *top { nullptr };
                std::vector<const ArcLayerIndex*>               subs;
                std::vector<std::vector<ArcRun>>                runs;  // per top entity
                std::vector<std::vector<std::vector<ArcRun>>>   vruns; // [sub][sub entity]
            };
            struct WindowPlan {
                bool    valid       { false };
                double  score       { 0. };
                size_t  group_start { 0 };
                size_t  top_idx     { 0 };
                double  H           { 0. };
                // loop methods
                const RoleLoopIndex                 *top_index { nullptr };
                std::vector<const RoleLoopIndex*>    sub_indices;
                std::vector<std::vector<int>>        top_to_sub;
                std::vector<size_t>                  combinable;
                // arc method
                std::shared_ptr<ArcPlanData>         arc;
            };

            // ---- arc_coverage method: partial loops (opt-in, breaks the whole-loop rule) ----
            ArcIndexCache arc_cache(m_layers.size());
            // Per-(sub layer, top layer) data reused across the window sizes that share the same top layer.
            struct ArcPair {
                std::vector<std::vector<char>>               acc, hard;  // per top entity, per sample
                std::vector<std::vector<ArcCover>>           scov;       // per sub entity
            };
            std::map<size_t, ArcPair> arc_pairs;
            size_t                    arc_pair_top = size_t(-1);
            // Same for the loop methods: sub layer -> (top loop -> matched sub loop or -1).
            std::map<size_t, std::vector<int>> loop_pairs;
            size_t                             loop_pair_top = size_t(-1);
            // evaluate(group_start, top_idx) decides a window WITHOUT mutating anything and returns a
            // plan; apply(plan) performs the mutation. The cached per-layer indexes are built on
            // unmutated layers, so plans of DISJOINT windows stay valid whatever order they are applied in.
            auto evaluate_arc = [&](size_t group_start, size_t top_idx) -> WindowPlan {
                m_print->throw_if_canceled();
                ++ stats.windows;

                LayerRegion *top_rm = m_layers[top_idx]->m_regions[region_id];
                if (top_rm->m_perimeters.entities.empty())
                    return WindowPlan();

                double H = 0.;
                for (size_t i = group_start; i <= top_idx; ++i)
                    H += m_layers[i]->height;
                if (H > window_h_cap + EPSILON)
                    return WindowPlan();

                const Flow   top_flow     = top_rm->flow(flow_role);
                const double nominal_sp   = double(top_flow.scaled_spacing());
                const double shift_scaled = cfg.combine_perimeters_max_shift.percent ?
                    0.01 * cfg.combine_perimeters_max_shift.value * top_flow.scaled_width() :
                    double(scale_(cfg.combine_perimeters_max_shift.value));
                const double step  = double(scale_(0.5));
                const double g_min = double(scale_(1.0));
                const double L_min = double(scale_(cfg.combine_perimeters_min_arc.value));
                auto spacing_of = [&](const ArcEntity &e) { return e.spacing > 0. ? e.spacing : nominal_sp; };
                auto e_hard_of  = [&](const ArcEntity &a, const ArcEntity &b) { return 0.5 * std::min(spacing_of(a), spacing_of(b)); };
                auto e_max_of   = [&](const ArcEntity &a, const ArcEntity &b) { return std::min(shift_scaled, e_hard_of(a, b)); };

                const ArcLayerIndex &top = arc_cache.get(top_idx, *top_rm, role_matches, step);
                if (top.empty())
                    return WindowPlan();
                const size_t n_sub = top_idx - group_start;
                std::vector<const ArcLayerIndex*> subs(n_sub, nullptr);
                for (size_t k = 0; k < n_sub; ++ k) {
                    LayerRegion *sub_rm = m_layers[group_start + k]->m_regions[region_id];
                    subs[k] = &arc_cache.get(group_start + k, *sub_rm, role_matches, step);
                    if (subs[k]->empty())
                        return WindowPlan(); // every sub-layer must have role paths
                }
                const std::vector<ArcEntity> &tents = top.entities();
                const size_t NT = tents.size();

                // Top candidate masks: usable and within e_max of a sub line on EVERY sub-layer.
                // The per-(sub-layer, top) part is cached across the window sizes sharing the same top.
                if (arc_pair_top != top_idx) {
                    arc_pairs.clear();
                    arc_pair_top = top_idx;
                }
                std::vector<const ArcPair*> pairs(n_sub, nullptr);
                for (size_t k = 0; k < n_sub; ++ k) {
                    auto it = arc_pairs.find(group_start + k);
                    if (it == arc_pairs.end()) {
                        ArcPair pr;
                        std::vector<ArcCover> cov;
                        pr.acc.resize(NT);
                        pr.hard.resize(NT);
                        for (size_t e = 0; e < NT; ++ e) {
                            const size_t N = tents[e].samples.size();
                            pr.acc[e].assign(N, 1);
                            pr.hard[e].assign(N, 1);
                            arc_cover(tents[e], *subs[k], cov);
                            for (size_t i = 0; i < N; ++ i) {
                                const ArcCover &c = cov[i];
                                if (! c.found || ! c.usable) {
                                    pr.acc[e][i] = 0;
                                    pr.hard[e][i] = 0;
                                    continue;
                                }
                                const ArcEntity &se = subs[k]->entities()[c.ent];
                                if (c.lat > e_max_of(tents[e], se))
                                    pr.acc[e][i] = 0;
                                if (c.lat > e_hard_of(tents[e], se))
                                    pr.hard[e][i] = 0;
                            }
                        }
                        // Sub -> top coverage (independent of the accepted runs).
                        pr.scov.resize(subs[k]->entities().size());
                        for (size_t sidx = 0; sidx < pr.scov.size(); ++ sidx)
                            arc_cover(subs[k]->entities()[sidx], top, pr.scov[sidx]);
                        it = arc_pairs.emplace(group_start + k, std::move(pr)).first;
                    }
                    pairs[k] = &it->second;
                }
                std::vector<std::vector<char>> acc(NT), hard(NT), forbid(NT);
                for (size_t e = 0; e < NT; ++ e) {
                    const size_t N = tents[e].samples.size();
                    acc[e].assign(N, 1);
                    hard[e].assign(N, 1);
                    forbid[e].assign(N, 0);
                    for (size_t k = 0; k < n_sub; ++ k)
                        for (size_t i = 0; i < N; ++ i) {
                            acc[e][i]  &= pairs[k]->acc[e][i];
                            hard[e][i] &= pairs[k]->hard[e][i];
                        }
                }
                // scov[k][s] is the sub -> top coverage of sub entity s.
                std::vector<const std::vector<std::vector<ArcCover>>*> scov(n_sub);
                for (size_t k = 0; k < n_sub; ++ k)
                    scov[k] = &pairs[k]->scov;

                // Fixed point: accepted top runs <-> void-eligible sub samples.
                std::vector<std::vector<ArcRun>>                 runs(NT);
                std::vector<std::vector<std::vector<char>>>      vgood(n_sub);
                bool stable = false;
                for (int iter = 0; iter < 60 && ! stable; ++ iter) {
                    bool changed = false;
                    bool any_run = false;
                    for (size_t e = 0; e < NT; ++ e) {
                        const size_t N = tents[e].samples.size();
                        std::vector<char> f(N), h(N);
                        for (size_t i = 0; i < N; ++ i) {
                            f[i] = acc[e][i] && ! forbid[e][i];
                            h[i] = hard[e][i] && ! forbid[e][i];
                        }
                        runs[e] = arc_build_runs(tents[e], f, h, g_min, L_min);
                        // Height cap per run: H <= 0.95 * 4 * s_p / pi on every spanned path.
                        for (const ArcRun &r : runs[e]) {
                            double min_sp = DBL_MAX;
                            std::vector<std::pair<double, double>> ivs;
                            if (r.whole)
                                ivs.emplace_back(0., tents[e].total);
                            else {
                                ivs.emplace_back(r.a0, std::min(r.a0 + r.len, tents[e].total));
                                if (! tents[e].is_open && r.a0 + r.len > tents[e].total)
                                    ivs.emplace_back(0., r.a0 + r.len - tents[e].total);
                            }
                            for (const auto &iv : ivs)
                                for (const ArcPathSpan &sp : tents[e].spans)
                                    if (sp.a1 > iv.first + 1. && sp.a0 < iv.second - 1.)
                                        min_sp = std::min(min_sp, sp.s_p);
                            if (min_sp != DBL_MAX && ! (H <= 0.95 * 4. * min_sp / M_PI)) {
                                for (size_t i = 0; i < r.count; ++ i)
                                    forbid[e][(r.first + i) % N] = 1;
                                changed = true;
                            } else
                                any_run = true;
                        }
                    }
                    if (changed)
                        continue;
                    if (! any_run)
                        return WindowPlan();
                    // Sub void masks.
                    for (size_t k = 0; k < n_sub; ++ k) {
                        const auto &sents = subs[k]->entities();
                        vgood[k].resize(sents.size());
                        for (size_t s = 0; s < sents.size(); ++ s) {
                            const std::vector<ArcCover> &cov = (*scov[k])[s];
                            const size_t N = sents[s].samples.size();
                            std::vector<char> &good = vgood[k][s];
                            std::vector<char> mapped(N, 0);
                            good.assign(N, 0);
                            for (size_t i = 0; i < N; ++ i) {
                                const ArcCover &c = cov[i];
                                if (! c.found || ! arc_in_runs(tents[c.ent], runs[c.ent], c.along))
                                    continue;
                                mapped[i] = 1;
                                good[i] = c.usable && c.lat <= e_max_of(sents[s], tents[c.ent]);
                            }
                            // Void runs shorter than the minimum arc are not allowed.
                            for (const ArcRun &r : arc_flag_runs(sents[s], good))
                                if (! r.whole && r.len < L_min)
                                    for (size_t i = 0; i < r.count; ++ i)
                                        good[(r.first + i) % N] = 0;
                            for (size_t i = 0; i < N; ++ i)
                                if (mapped[i] && ! good[i])
                                    changed |= arc_forbid(tents[cov[i].ent], forbid[cov[i].ent], cov[i].along, step);
                        }
                    }
                    stable = ! changed;
                }
                if (! stable)
                    return WindowPlan();

                // Void runs per sub entity; every sub-layer must lose something.
                std::vector<std::vector<std::vector<ArcRun>>> vruns(n_sub);
                for (size_t k = 0; k < n_sub; ++ k) {
                    const auto &sents = subs[k]->entities();
                    vruns[k].resize(sents.size());
                    size_t n_void = 0;
                    for (size_t s = 0; s < sents.size(); ++ s) {
                        vruns[k][s] = arc_flag_runs(sents[s], vgood[k][s]);
                        n_void += vruns[k][s].size();
                    }
                    if (n_void == 0)
                        return WindowPlan();
                }

                // Score: voided sub-layer length minus 0.5 mm per boundary of an accepted top run.
                WindowPlan plan;
                plan.valid       = true;
                plan.group_start = group_start;
                plan.top_idx     = top_idx;
                plan.H           = H;
                double void_len = 0., n_boundaries = 0.;
                for (size_t k = 0; k < n_sub; ++ k)
                    for (const auto &vr : vruns[k])
                        for (const ArcRun &r : vr)
                            void_len += r.len;
                for (size_t e = 0; e < NT; ++ e)
                    for (const ArcRun &r : runs[e])
                        if (! r.whole)
                            n_boundaries += tents[e].is_open ? double(r.first > 0) + double(r.first + r.count < tents[e].samples.size()) : 2.;
                plan.score = void_len - n_boundaries * double(scale_(0.5));
                plan.arc = std::make_shared<ArcPlanData>();
                plan.arc->top   = &top;
                plan.arc->subs  = std::move(subs);
                plan.arc->runs  = std::move(runs);
                plan.arc->vruns = std::move(vruns);
                return plan;
            };

            auto apply_arc = [&](const WindowPlan &plan) {
                const size_t group_start = plan.group_start, top_idx = plan.top_idx;
                const double H     = plan.H;
                const double L_min = double(scale_(cfg.combine_perimeters_min_arc.value));
                const ArcPlanData &ap = *plan.arc;
                const std::vector<ArcEntity> &tents = ap.top->entities();
                const size_t NT    = tents.size();
                const size_t n_sub = top_idx - group_start;
                const auto &subs  = ap.subs;
                const auto &runs  = ap.runs;
                const auto &vruns = ap.vruns;

                // ---- Apply: top ----
                ++ stats.windows_combined;
                for (size_t e = 0; e < NT; ++ e) {
                    if (runs[e].empty())
                        continue;
                    const ArcEntity &te = tents[e];
                    std::vector<ExtrusionPath> *paths = nullptr;
                    if (auto *loop = dynamic_cast<ExtrusionLoop*>(te.entity))
                        paths = &loop->paths;
                    else if (auto *mp = dynamic_cast<ExtrusionMultiPath*>(te.entity))
                        paths = &mp->paths;
                    if (paths == nullptr)
                        continue;
                    auto thicken = [&](ExtrusionPath &path) {
                        ExtrusionAttributes a = path.attributes();
                        const double s_p = double(a.width) - double(a.height) * (1. - 0.25 * M_PI);
                        a.height     = float(H);
                        a.width      = float(s_p + H * (1. - 0.25 * M_PI));
                        a.mm3_per_mm = H * s_p;
                        path.set_attributes(a);
                    };
                    const std::vector<double> cuts = arc_cut_positions(te, runs[e]);
                    if (cuts.empty()) {
                        for (ExtrusionPath &path : *paths)
                            thicken(path);
                    } else {
                        std::vector<ArcPiece> pieces = arc_split_paths(*paths, cuts);
                        std::vector<ExtrusionPath> np;
                        np.reserve(pieces.size());
                        for (ArcPiece &pc : pieces) {
                            if (arc_in_runs(te, runs[e], 0.5 * (pc.a0 + pc.a1)))
                                thicken(pc.path);
                            np.emplace_back(std::move(pc.path));
                        }
                        *paths = std::move(np);
                    }
                    for (const ArcRun &r : runs[e]) {
                        ++ stats.arc_runs;
                        stats.arc_len += r.len;
                        if (! r.whole)
                            stats.arc_boundaries += te.is_open ? size_t(r.first > 0) + size_t(r.first + r.count < te.samples.size()) : 2;
                    }
                }

                // ---- Apply: sub-layers ----
                for (size_t k = 0; k < n_sub; ++ k) {
                    LayerRegion *sub_rm = m_layers[group_start + k]->m_regions[region_id];
                    stash_pre_combine_count(sub_rm);
                    mark_combine_sub(sub_rm);
                    const auto &sents = subs[k]->entities();
                    for (size_t s = 0; s < sents.size(); ++ s) {
                        const std::vector<ArcRun> &vr = vruns[k][s];
                        if (vr.empty())
                            continue;
                        const ArcEntity &se = sents[s];
                        for (const ArcRun &r : vr) {
                            stats.arc_void_len += r.len;
                            if (r.whole)
                                stats.arc_short_whole_voids += r.len < L_min;
                            else {
                                stats.arc_short_partial_voids += r.len < L_min - 1.;
                                stats.arc_shortest_partial_void = std::min(stats.arc_shortest_partial_void, r.len);
                            }
                        }
                        std::vector<ExtrusionPath> *paths = nullptr;
                        bool is_open = se.is_open;
                        if (auto *loop = dynamic_cast<ExtrusionLoop*>(se.entity))
                            paths = &loop->paths;
                        else if (auto *mp = dynamic_cast<ExtrusionMultiPath*>(se.entity))
                            paths = &mp->paths;
                        if (paths == nullptr)
                            continue;
                        if (vr.front().whole) {
                            for (ExtrusionPath &path : *paths)
                                path.polyline = Polyline{};
                            continue;
                        }
                        std::vector<ArcPiece> pieces = arc_split_paths(*paths, arc_cut_positions(se, vr));
                        std::vector<char> keep(pieces.size());
                        for (size_t i = 0; i < pieces.size(); ++ i)
                            keep[i] = ! arc_in_runs(se, vr, 0.5 * (pieces[i].a0 + pieces[i].a1));
                        std::vector<std::vector<ExtrusionPath>> chains;
                        bool in_chain = false;
                        for (size_t i = 0; i < pieces.size(); ++ i) {
                            if (! keep[i]) {
                                in_chain = false;
                                continue;
                            }
                            if (! in_chain)
                                chains.emplace_back();
                            chains.back().emplace_back(std::move(pieces[i].path));
                            in_chain = true;
                        }
                        if (! is_open && chains.size() > 1 && ! pieces.empty() && keep.front() && keep.back()) {
                            // The remaining arc wraps across the closure of the loop.
                            for (ExtrusionPath &p : chains.front())
                                chains.back().emplace_back(std::move(p));
                            chains.erase(chains.begin());
                        }
                        auto *island = static_cast<ExtrusionEntityCollection*>(sub_rm->m_perimeters.entities[se.island_idx]);
                        auto pos = std::find(island->entities.begin(), island->entities.end(), se.entity);
                        if (pos == island->entities.end())
                            continue;
                        const size_t at = size_t(pos - island->entities.begin());
                        std::vector<ExtrusionEntity*> repl;
                        for (auto &ch : chains)
                            repl.push_back(new ExtrusionMultiPath(ExtrusionPaths(std::move(ch))));
                        island->entities.erase(island->entities.begin() + at);
                        island->entities.insert(island->entities.begin() + at, repl.begin(), repl.end());
                        delete se.entity;
                    }
                }
                mark_combine_top(top_idx);
                purge_empty_perimeters(group_start, top_idx);
            };

            // Stage 2: per-loop matching and apply. The body is a lambda so the automatic
            // mode can trial smaller windows: each every-N-layers value is the maximum
            // group size, and the geometry decides the actual size.
            auto evaluate_loop = [&](size_t group_start, size_t top_idx, Record record = Record::Off) -> WindowPlan {
                m_print->throw_if_canceled();
                ++ stats.windows;

                // Until something else is found below, a wall of the window has no match on the other layers.
                const size_t first_noted = record == Record::TopOnly ? top_idx : group_start;
                if (record != Record::Off)
                    for (size_t i = first_noted; i <= top_idx; ++ i)
                        note_layer(i, Reason::NoWall);

                // Only proceed when the top layer has perimeters for this region.
                LayerRegion *top_rm = m_layers[top_idx]->m_regions[region_id];
                if (top_rm->m_perimeters.entities.empty()) return WindowPlan();

                const Flow top_flow = top_rm->flow(flow_role);
                const double width_scaled = top_flow.scaled_width();
                // Max shift: percent of the nominal perimeter width, or an absolute length.
                const double shift_scaled = cfg.combine_perimeters_max_shift.percent ?
                    0.01 * cfg.combine_perimeters_max_shift.value * width_scaled :
                    double(scale_(cfg.combine_perimeters_max_shift.value));

                const RoleLoopIndex &top_index = role_index_cache.get(top_idx, *top_rm, role_matches);
                if (top_index.empty()) return WindowPlan();

                // For every sub-layer: top loop -> matched sub loop (or -1).
                const size_t n_sub = top_idx - group_start;
                std::vector<const RoleLoopIndex*> sub_indices(n_sub, nullptr);
                std::vector<std::vector<int>>     top_to_sub(n_sub);
                for (size_t k = 0; k < n_sub; ++ k) {
                    LayerRegion *sub_rm = m_layers[group_start + k]->m_regions[region_id];
                    sub_indices[k] = &role_index_cache.get(group_start + k, *sub_rm, role_matches);
                    if (sub_indices[k]->empty()) return WindowPlan(); // every sub-layer must have role paths
                    if (loop_pair_top != top_idx) {
                        loop_pairs.clear();
                        loop_pair_top = top_idx;
                    }
                    auto it = loop_pairs.find(group_start + k);
                    if (it == loop_pairs.end())
                        it = loop_pairs.emplace(group_start + k, match_role_loops(*sub_indices[k], top_index, shift_scaled, double(top_flow.scaled_spacing()),
                                                    cfg.combine_perimeters_method != cpmLoopStrict, stats)).first;
                    top_to_sub[k] = it->second;
                }

                // Sum actual layer heights for the combined bead.
                double H = 0.;
                for (size_t i = group_start; i <= top_idx; ++i)
                    H += m_layers[i]->height;

                // Global height cap: the nozzle diameter (as in Stage 1 and combine_infill). The
                // extruder max_layer_height limits layers, not a merged bead, so it is not used here;
                // the automatic mode limit is automatic_internal_perimeters_combination_max_layer_height.
                if (H > window_h_cap + EPSILON) {
                    if (record != Record::Off)
                        for (size_t i = first_noted; i <= top_idx; ++ i)
                            note_layer(i, Reason::NoGroup);
                    return WindowPlan();
                }

                // Why the loop `s` of `own`, which was given no partner in `other`, has none. Where it passes the tests
                // of its pair, a test over all walls refused it: the two layers have not the same number of walls.
                auto refusal_of = [&](const RoleLoopIndex &own, size_t s, const RoleLoopIndex &other) {
                    Reason reason = Reason::CountChanges;
                    match_role_pair(own, s, other, shift_scaled, double(top_flow.scaled_spacing()),
                                    cfg.combine_perimeters_method != cpmLoopStrict, &reason);
                    return reason;
                };
                if (record == Record::Window)
                    for (size_t k = 0; k < n_sub; ++ k) {
                        std::vector<bool> matched(sub_indices[k]->loop_count(), false);
                        for (const int s : top_to_sub[k])
                            if (s >= 0)
                                matched[size_t(s)] = true;
                        for (size_t s = 0; s < matched.size(); ++ s)
                            if (! matched[s])
                                reasons[sub_indices[k]->loop(s).entity] = refusal_of(*sub_indices[k], s, top_index);
                    }

                // A top loop and the loops matched to it share one fate (TopOnly: the top loop alone).
                auto note_matched = [&](size_t t, Reason reason) {
                    reasons[top_index.loop(t).entity] = reason;
                    if (record == Record::Window)
                        for (size_t k = 0; k < n_sub; ++ k)
                            if (top_to_sub[k][t] >= 0)
                                reasons[sub_indices[k]->loop(size_t(top_to_sub[k][t])).entity] = reason;
                };

                // A top loop is combinable iff it is matched on every sub-layer and every
                // role-matching path satisfies H <= 0.95 * 4 * s_p / pi, i.e. the merged
                // bead width s_p + H*(1 - pi/4) stays >= H.
                std::vector<size_t> combinable;
                for (size_t t = 0; t < top_index.loop_count(); ++ t) {
                    bool all = true;
                    for (size_t k = 0; k < n_sub && all; ++ k)
                        all = top_to_sub[k][t] >= 0;
                    if (all) {
                        for_each_loop_path(const_cast<ExtrusionEntity*>(top_index.loop(t).entity), [&](ExtrusionPath &path) {
                            if (! all || ! role_matches(path.role()))
                                return;
                            const double s_p = double(path.attributes().width) - double(path.attributes().height) * (1. - 0.25 * M_PI);
                            if (! (H <= 0.95 * 4. * s_p / M_PI))
                                all = false;
                        });
                        // Matched everywhere, yet a path does not fit: too narrow for H.
                        if (! all && record != Record::Off) {
                            note_matched(t, Reason::TooNarrow);
                            for_each_loop_path(const_cast<ExtrusionEntity*>(top_index.loop(t).entity), [&](ExtrusionPath &path) {
                                const double width = path.attributes().width, height = path.attributes().height;
                                if (role_matches(path.role()) && ! (H <= 0.95 * 4. * (width - height * (1. - 0.25 * M_PI)) / M_PI))
                                    note_narrow_line(report, H, width, height);
                            });
                        }
                    } else if (record != Record::Off) {
                        size_t k = 0;
                        while (top_to_sub[k][t] >= 0)
                            ++ k;
                        note_matched(t, refusal_of(top_index, t, *sub_indices[k]));
                    }
                    if (all)
                        combinable.push_back(t);
                }
                if (cfg.combine_perimeters_atomic_fragments &&
                    (cfg.combine_perimeters_method == cpmLoopStrict || cfg.combine_perimeters_method == cpmLoopTolerant)) {
                    const std::vector<size_t> unfiltered = record != Record::Off ? combinable : std::vector<size_t>{};
                    // Filter after matching (the pair caches hold the unfiltered matches).
                    apply_atomic_fragment_filter(combinable, top_index.loop_count(), [&](size_t t) {
                        const RoleLoop &l = top_index.loop(t);
                        return std::make_tuple(l.island_idx, l.perimeter_index, l.is_open, l.mixed);
                    }, stats);
                    for (size_t t : unfiltered)
                        if (! std::binary_search(combinable.begin(), combinable.end(), t))
                            note_matched(t, Reason::Fragments);
                }
                // These could be combined with the layer below, but the groups chosen leave their layer alone.
                if (record == Record::TopOnly)
                    for (size_t t : combinable)
                        note_matched(t, Reason::NoGroup);
                if (combinable.empty()) return WindowPlan();

                WindowPlan plan;
                plan.valid       = true;
                plan.group_start = group_start;
                plan.top_idx     = top_idx;
                plan.H           = H;
                // Score: total voided sub-layer loop length.
                for (size_t k = 0; k < n_sub; ++ k)
                    for (size_t t : combinable)
                        plan.score += sub_indices[k]->loop(size_t(top_to_sub[k][t])).length;
                plan.top_index   = &top_index;
                plan.sub_indices = std::move(sub_indices);
                plan.top_to_sub  = std::move(top_to_sub);
                plan.combinable  = std::move(combinable);
                return plan;
            };

            auto apply_loop = [&](const WindowPlan &plan) {
                const size_t group_start = plan.group_start, top_idx = plan.top_idx;
                const size_t n_sub = top_idx - group_start;
                const double H = plan.H;
                const RoleLoopIndex &top_index = *plan.top_index;
                const auto &sub_indices = plan.sub_indices;
                const auto &top_to_sub  = plan.top_to_sub;
                const auto &combinable  = plan.combinable;
                ++ stats.windows_combined;
                stats.loops_combined += combinable.size();

                // Per-path flow: keep the path's spacing s_p = w_p - h*(1 - pi/4), set the
                // height to H, width to s_p + H*(1 - pi/4) and mm3_per_mm = H * s_p. This
                // conserves the thin volume and preserves Arachne per-path widths. With
                // variable layer heights the voided beads had their own heights; we assume
                // the same spacing s_p across the window (volume = H * s_p).
                for (size_t t : combinable)
                    for_each_loop_path(const_cast<ExtrusionEntity*>(top_index.loop(t).entity), [&](ExtrusionPath &path) {
                        if (!role_matches(path.role()))
                            return;
                        ExtrusionAttributes a = path.attributes();
                        const double s_p = double(a.width) - double(a.height) * (1. - 0.25 * M_PI);
                        a.height     = float(H);
                        a.width      = float(s_p + H * (1. - 0.25 * M_PI));
                        a.mm3_per_mm = H * s_p;
                        path.set_attributes(a);
                    });

                // Void matching paths of the matched sub loops. Clear the polyline so the
                // path carries no geometry; the role is intentionally preserved so
                // role-gated consumers (e.g. split_with_seam in GCode.cpp) see a
                // valid perimeter role and do not perform an out-of-bounds access.
                // Mark the layer region so GCodeGenerator::process_layer() can defer
                // the CoolingBuffer flush and evaluate the group under N×T.
                for (size_t k = 0; k < n_sub; ++k) {
                    LayerRegion *sub_rm = m_layers[group_start + k]->m_regions[region_id];
                    stash_pre_combine_count(sub_rm);
                    for (size_t t : combinable)
                        for_each_loop_path(const_cast<ExtrusionEntity*>(sub_indices[k]->loop(size_t(top_to_sub[k][t])).entity),
                            [&](ExtrusionPath &path) {
                                if (role_matches(path.role()))
                                    path.polyline = Polyline{};
                            });
                    mark_combine_sub(sub_rm); // >= 1 loop voided (combinable is non-empty)
                }
                mark_combine_top(top_idx);

                purge_empty_perimeters(group_start, top_idx);
            };

            // ---- legacy_mask_v3: union masks per loop (mask-based, loop-granular) ----
            // Per-layer cache of the eligible loops with their polylines and masks. Valid while the layer is
            // unmutated; the layers of an applied window are reset. Masks are built serially on demand
            // (the parallel prefill only fills each loop's own-radius mask into its own slot).
            std::vector<V3Layer> v3_cache;
            if (legacy_v3)
                v3_cache.resize(m_layers.size());
            // (sub layer, top layer) -> per top loop the matched sub loop index or -1.
            std::map<std::pair<size_t, size_t>, std::vector<int>> v3_pairs;
            // Debug counters (no influence on decisions).
            size_t v3_n_layer_pairs = 0, v3_n_pair_tests = 0, v3_n_bbox_pass = 0, v3_n_matches = 0, v3_n_demand_masks = 0;
            double v3_match_ms = 0., v3_ph2_ms = 0., v3_ph3_ms = 0., v3_prefill_ms = 0., v3_layer_ms = 0.;

            // Radius of a mask: the max shift resolved against a nominal width (percent) or absolute, floored at 5 nm.
            auto v3_radius = [&](double width_scaled) -> float {
                const double shift_scaled = cfg.combine_perimeters_max_shift.percent ?
                    0.01 * cfg.combine_perimeters_max_shift.value * width_scaled :
                    double(scale_(cfg.combine_perimeters_max_shift.value));
                return float(std::max(shift_scaled, 5.));
            };
            auto v3_build_layer = [&](LayerRegion *rm) -> V3Layer {
                V3Layer out;
                out.built = true;
                for (size_t island_idx = 0; island_idx < rm->m_perimeters.entities.size(); ++ island_idx) {
                    auto *island = dynamic_cast<ExtrusionEntityCollection*>(rm->m_perimeters.entities[island_idx]);
                    if (island == nullptr)
                        continue;
                    for (ExtrusionEntity *child : island->entities) {
                        const std::vector<ExtrusionPath> *paths = nullptr;
                        bool is_open = false, clockwise = false;
                        if (auto *loop = dynamic_cast<ExtrusionLoop*>(child)) {
                            paths = &loop->paths;
                            clockwise = loop->is_clockwise();
                        } else if (auto *mpath = dynamic_cast<ExtrusionMultiPath*>(child)) {
                            paths = &mpath->paths;
                            is_open = true;
                        } else
                            continue;
                        size_t n_match = 0, n_other = 0;
                        for (const ExtrusionPath &p : *paths)
                            (role_matches(p.role()) ? n_match : n_other) ++;
                        if (n_match == 0 || n_other > 0)
                            continue; // not of this role, or mixed (bridge): skipped individually
                        V3Loop l;
                        l.entity    = child;
                        l.island_idx = island_idx;
                        l.is_open   = is_open;
                        l.clockwise = clockwise;
                        std::vector<double> widths;
                        Points pts;
                        for (const ExtrusionPath &p : *paths) {
                            if (p.polyline.points.size() < 2)
                                continue;
                            if (l.perimeter_index < 0 && p.attributes().perimeter_index.has_value())
                                l.perimeter_index = int(*p.attributes().perimeter_index);
                            l.polylines.push_back(p.polyline);
                            widths.push_back(double(scale_(double(p.width()))));
                            pts.insert(pts.end(), p.polyline.points.begin(), p.polyline.points.end());
                        }
                        if (l.polylines.empty())
                            continue;
                        std::sort(widths.begin(), widths.end());
                        l.width = widths[widths.size() / 2];
                        l.bbox  = BoundingBox(pts);
                        out.loops.emplace_back(std::move(l));
                    }
                }
                return out;
            };
            auto v3_build_mask = [](const V3Loop &l, float radius) -> Polygons {
                // Consecutive path polylines that share an endpoint are chained into one open polyline, so
                // Clipper offsets (and self-unions) one long line instead of unioning many short overlapping ones.
                Polylines chains;
                for (const Polyline &pl : l.polylines) {
                    if (! chains.empty() && chains.back().points.back() == pl.points.front())
                        chains.back().points.insert(chains.back().points.end(), pl.points.begin() + 1, pl.points.end());
                    else
                        chains.push_back(pl);
                }
                Polygons mask;
                for (const Polyline &pl : chains)
                    polygons_append(mask, offset(pl, radius, DefaultLineJoinType, DefaultLineMiterLimit, ClipperLib::etOpenRound));
                return chains.size() > 1 ? union_(mask) : mask;
            };
            auto v3_layer = [&](size_t idx) -> V3Layer& {
                V3Layer &L = v3_cache[idx];
                if (! L.built)
                    L = v3_build_layer(m_layers[idx]->m_regions[region_id]);
                return L;
            };
            // Pairing sub layer -> top layer: top loop index -> matched sub loop index (or -1).
            auto v3_match = [&](size_t sub_idx, size_t top_idx) -> const std::vector<int>& {
                auto it = v3_pairs.find({ sub_idx, top_idx });
                if (it != v3_pairs.end())
                    return it->second;
                const auto t_match0 = std::chrono::steady_clock::now();
                ++ v3_n_layer_pairs;
                V3Layer &S = v3_layer(sub_idx);
                V3Layer &T = v3_layer(top_idx);
                struct Cand { double score; size_t s, t; };
                std::vector<Cand> cands;
                auto passes = [](const Polylines &diff, double width) {
                    const double tol_half = 0.25 * width;
                    double total = 0., longest = 0.;
                    for (const Polyline &pl : diff) {
                        const double l = pl.length();
                        total += l;
                        longest = std::max(longest, l);
                    }
                    return longest <= tol_half && total <= 2. * tol_half;
                };
                auto total_len = [](const Polylines &diff) { double t = 0.; for (const Polyline &pl : diff) t += pl.length(); return t; };
                // Phase 1 (serial): candidate pairs behind the cheap tests.
                struct Pair { size_t s, t; double w; float r; double score; bool ok; };
                std::vector<Pair> pairs;
                for (size_t si = 0; si < S.loops.size(); ++ si) {
                    const V3Loop &s = S.loops[si];
                    for (size_t ti = 0; ti < T.loops.size(); ++ ti) {
                        const V3Loop &t = T.loops[ti];
                        if (t.perimeter_index != s.perimeter_index || t.is_open != s.is_open ||
                            (! s.is_open && t.clockwise != s.clockwise))
                            continue;
                        ++ v3_n_pair_tests;
                        const double w = std::min(s.width, t.width);
                        const float  r = v3_radius(w);
                        BoundingBox  b = s.bbox;
                        b.offset(double(r));
                        if (! b.overlap(t.bbox))
                            continue;
                        ++ v3_n_bbox_pass;
                        pairs.push_back({ si, ti, w, r, 0., false });
                    }
                }
                // Phase 2: masks still missing at the pair radii, built in parallel (disjoint slots).
                const auto t_ph2 = std::chrono::steady_clock::now();
                {
                    struct Need { bool top; size_t loop; float r; };
                    std::vector<Need> need;
                    auto has_mask = [](const V3Loop &l, float r) { for (const auto &m : l.masks) if (m.first == r) return true; return false; };
                    for (const Pair &p : pairs) {
                        if (! has_mask(T.loops[p.t], p.r)) need.push_back({ true, p.t, p.r });
                        if (! has_mask(S.loops[p.s], p.r)) need.push_back({ false, p.s, p.r });
                    }
                    std::sort(need.begin(), need.end(), [](const Need &a, const Need &b) {
                        return std::tie(a.top, a.loop, a.r) < std::tie(b.top, b.loop, b.r); });
                    need.erase(std::unique(need.begin(), need.end(), [](const Need &a, const Need &b) {
                        return a.top == b.top && a.loop == b.loop && a.r == b.r; }), need.end());
                    std::vector<Polygons> built(need.size());
                    tbb::parallel_for(tbb::blocked_range<size_t>(0, need.size()),
                        [&](const tbb::blocked_range<size_t> &range) {
                            PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                            for (size_t i = range.begin(); i < range.end(); ++ i) {
                                m_print->throw_if_canceled();
                                built[i] = v3_build_mask(need[i].top ? T.loops[need[i].loop] : S.loops[need[i].loop], need[i].r);
                            }
                        });
                    for (size_t i = 0; i < need.size(); ++ i)
                        (need[i].top ? T.loops[need[i].loop] : S.loops[need[i].loop]).masks.emplace_back(need[i].r, std::move(built[i]));
                    v3_n_demand_masks += need.size();
                }
                const auto t_ph3 = std::chrono::steady_clock::now();
                v3_ph2_ms += std::chrono::duration<double, std::milli>(t_ph3 - t_ph2).count();
                // Phase 3: the mutual coverage tests in parallel (read-only).
                auto find_mask = [](const V3Loop &l, float r) -> const Polygons& {
                    for (const auto &m : l.masks)
                        if (m.first == r)
                            return m.second;
                    static const Polygons empty;
                    return empty; // not reached: phase 2 built it
                };
                tbb::parallel_for(tbb::blocked_range<size_t>(0, pairs.size()),
                    [&](const tbb::blocked_range<size_t> &range) {
                        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                        for (size_t i = range.begin(); i < range.end(); ++ i) {
                            m_print->throw_if_canceled();
                            Pair &p = pairs[i];
                            const V3Loop &s = S.loops[p.s], &t = T.loops[p.t];
                            const Polylines d1 = diff_pl(s.polylines, find_mask(t, p.r));
                            if (! passes(d1, p.w))
                                continue;
                            const Polylines d2 = diff_pl(t.polylines, find_mask(s, p.r));
                            if (! passes(d2, p.w))
                                continue;
                            p.ok    = true;
                            p.score = total_len(d1) + total_len(d2);
                        }
                    });
                v3_ph3_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_ph3).count();
                for (const Pair &p : pairs)
                    if (p.ok) {
                        ++ v3_n_matches;
                        cands.push_back({ p.score, p.s, p.t });
                    }
                std::sort(cands.begin(), cands.end(), [](const Cand &a, const Cand &b) {
                    return a.score != b.score ? a.score < b.score : (a.s != b.s ? a.s < b.s : a.t < b.t); });
                std::vector<int>  top_to_sub(T.loops.size(), -1);
                std::vector<char> sub_used(S.loops.size(), 0);
                for (const Cand &c : cands)
                    if (top_to_sub[c.t] < 0 && ! sub_used[c.s]) {
                        top_to_sub[c.t] = int(c.s);
                        sub_used[c.s]   = 1;
                    }
                v3_match_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_match0).count();
                return v3_pairs.emplace(std::make_pair(sub_idx, top_idx), std::move(top_to_sub)).first->second;
            };
            auto try_combine_window_v3 = [&](size_t group_start, size_t top_idx) -> bool {
                LayerRegion *top_rm = m_layers[top_idx]->m_regions[region_id];
                if (top_rm->m_perimeters.entities.empty())
                    return false;
                double H = 0.;
                for (size_t i = group_start; i <= top_idx; ++ i)
                    H += m_layers[i]->height;
                if (H > nozzle_d + EPSILON)
                    return false;
                V3Layer &T = v3_layer(top_idx);
                if (T.loops.empty())
                    return false;
                const size_t n_sub = top_idx - group_start;
                std::vector<const std::vector<int>*> top_to_sub(n_sub, nullptr);
                for (size_t k = 0; k < n_sub; ++ k) {
                    if (v3_layer(group_start + k).loops.empty())
                        return false;
                    top_to_sub[k] = &v3_match(group_start + k, top_idx);
                }
                // Combinable top loop: matched on every sub-layer and H <= 0.95 * 4 * s_p / pi on every path.
                std::vector<size_t> combinable;
                for (size_t t = 0; t < T.loops.size(); ++ t) {
                    bool all = true;
                    for (size_t k = 0; k < n_sub && all; ++ k)
                        all = (*top_to_sub[k])[t] >= 0;
                    if (all)
                        for_each_loop_path(T.loops[t].entity, [&](ExtrusionPath &path) {
                            if (! all || ! role_matches(path.role()))
                                return;
                            const double s_p = double(path.attributes().width) - double(path.attributes().height) * (1. - 0.25 * M_PI);
                            if (! (H <= 0.95 * 4. * s_p / M_PI))
                                all = false;
                        });
                    if (all)
                        combinable.push_back(t);
                }
                if (cfg.combine_perimeters_atomic_fragments)
                    apply_atomic_fragment_filter(combinable, T.loops.size(), [&](size_t t) {
                        const V3Loop &l = T.loops[t];
                        return std::make_tuple(l.island_idx, l.perimeter_index, l.is_open, false); // mixed loops are not in V3Layer
                    }, stats);
                if (combinable.empty())
                    return false;
                // Per-path flow on the combinable top loops (as legacy_mask_v2 / the loop methods).
                for (size_t t : combinable)
                    for_each_loop_path(T.loops[t].entity, [&](ExtrusionPath &path) {
                        if (! role_matches(path.role()))
                            return;
                        ExtrusionAttributes a = path.attributes();
                        const double s_p = double(a.width) - double(a.height) * (1. - 0.25 * M_PI);
                        a.height     = float(H);
                        a.width      = float(s_p + H * (1. - 0.25 * M_PI));
                        a.mm3_per_mm = H * s_p;
                        path.set_attributes(a);
                    });
                // Void the matched sub loops (whole loops).
                for (size_t k = 0; k < n_sub; ++ k) {
                    LayerRegion *sub_rm = m_layers[group_start + k]->m_regions[region_id];
                    stash_pre_combine_count(sub_rm);
                    V3Layer &S = v3_layer(group_start + k);
                    for (size_t t : combinable)
                        for_each_loop_path(S.loops[size_t((*top_to_sub[k])[t])].entity, [&](ExtrusionPath &path) {
                            if (role_matches(path.role()))
                                path.polyline = Polyline{};
                        });
                    mark_combine_sub(sub_rm);
                }
                mark_combine_top(top_idx);
                purge_empty_perimeters(group_start, top_idx);
                // Drop everything cached about the mutated layers.
                for (size_t i = group_start; i <= top_idx; ++ i)
                    v3_cache[i] = V3Layer{};
                for (auto it = v3_pairs.begin(); it != v3_pairs.end(); ) {
                    if ((it->first.first >= group_start && it->first.first <= top_idx) ||
                        (it->first.second >= group_start && it->first.second <= top_idx))
                        it = v3_pairs.erase(it);
                    else
                        ++ it;
                }
                return true;
            };

            auto evaluate_window = [&](size_t group_start, size_t top_idx, Record record = Record::Off) -> WindowPlan {
                return cfg.combine_perimeters_method == cpmArcCoverage ? evaluate_arc(group_start, top_idx) :
                                                                         evaluate_loop(group_start, top_idx, record);
            };
            auto apply_window = [&](const WindowPlan &plan) {
                if (cfg.combine_perimeters_method == cpmArcCoverage)
                    apply_arc(plan);
                else
                    apply_loop(plan);
            };
            // evaluate + apply if valid (fixed driver; legacy_mask keeps its own all-in-one routine).
            auto try_combine_window = [&](size_t group_start, size_t top_idx) -> bool {
                m_print->throw_if_canceled();
                if (legacy_v3)
                    return try_combine_window_v3(group_start, top_idx);
                if (is_legacy_method)
                    return try_combine_window_legacy(group_start, top_idx);
                // Each window of a fixed group is evaluated once, just before it is applied: record there.
                const WindowPlan plan = evaluate_window(group_start, top_idx, record_reasons ? Record::Window : Record::Off);
                if (! plan.valid)
                    return false;
                apply_window(plan);
                return true;
            };

            if (legacy_v3) {
                // Parallel prefill of the per-layer loop data and of each loop's own-radius mask (read-only on
                // the layers; each iteration writes its own slot). Pair radii that differ are built on demand.
                tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()),
                    [&](const tbb::blocked_range<size_t> &range) {
                        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                        for (size_t idx = range.begin(); idx < range.end(); ++ idx) {
                            m_print->throw_if_canceled();
                            if (m_layers[idx]->id() == 0 || m_layers[idx]->m_regions[region_id]->m_perimeters.entities.empty())
                                continue;
                            V3Layer L = v3_build_layer(m_layers[idx]->m_regions[region_id]);
                            for (V3Loop &l : L.loops) {
                                const float r = v3_radius(l.width);
                                l.masks.emplace_back(r, v3_build_mask(l, r));
                            }
                            v3_cache[idx] = std::move(L);
                        }
                    });
                m_print->throw_if_canceled();
            } else if (is_legacy_method) {
                // Parallel prefill of the per-layer polylines and masks (read-only on the layers; each
                // iteration writes its own slot). Each layer uses the radius it would have as a window top;
                // windows needing another radius (non-uniform layer heights / flows) rebuild on demand.
                tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()),
                    [&](const tbb::blocked_range<size_t> &range) {
                        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
                        for (size_t idx = range.begin(); idx < range.end(); ++ idx) {
                            m_print->throw_if_canceled();
                            if (m_layers[idx]->id() == 0 || m_layers[idx]->m_regions[region_id]->m_perimeters.entities.empty())
                                continue;
                            LegacyLayerCache &c = legacy_cache[idx];
                            c.polylines      = legacy_collect_polylines(m_layers[idx]->m_regions[region_id]);
                            c.have_polylines = true;
                            if (! c.polylines.empty()) {
                                c.mask_radius = legacy_mask_radius(idx);
                                c.mask        = legacy_build_mask(m_layers[idx]->m_regions[region_id], c.mask_radius);
                                c.have_mask   = true;
                            }
                        }
                    });
                m_print->throw_if_canceled();
            }

            if (! cfg.automatic_internal_perimeters_combination) {
                // Fixed groups: every N layers (height-capped). A group that fails the
                // coverage check is not combined at all.
                for (size_t top_idx = 0; top_idx < m_layers.size(); ++top_idx) {
                    m_print->throw_if_canceled();
                    const size_t n = combine[top_idx];
                    // A group of one: the next layer made it too tall, or it was left over.
                    if (n == 1 && record_reasons)
                        note_layer(top_idx, Reason::NoGroup);
                    if (n <= 1)
                        continue;
                    try_combine_window(top_idx + 1 - n, top_idx);
                }
            } else if (! is_legacy_method) {
                // Automatic combination, loop and arc methods: dynamic programming over layers.
                // dp[i] = best total score covering layers [0, i); transition: a window of s layers
                // [j, j+s-1] ending at i = j+s, size 1 scoring 0. Layer id 0 is never grouped.
                // Window size is bounded by every_layers and by H_max = min(nozzle_d, the automatic
                // max layer height setting); every window is evaluated once, without mutation.
                const double H_max = std::min(nozzle_d,
                    cfg.automatic_internal_perimeters_combination_max_layer_height.get_abs_value(nozzle_d));
                window_h_cap = H_max;
                const size_t n_layers = m_layers.size();
                std::vector<double> dp(n_layers + 1, 0.);
                std::vector<size_t> take(n_layers + 1, 1); // size of the last group of the optimum ending at i
                std::map<std::pair<size_t, size_t>, double> memo; // (start, size) -> score; invalid windows are absent
                size_t evaluated = 0, valid_windows = 0;
                for (size_t i = 1; i <= n_layers; ++ i) {
                    m_print->throw_if_canceled();
                    // Candidate sizes: 1 (layer i-1 alone, score 0), then 2..s_hi.
                    double best = dp[i - 1];
                    size_t best_s = 1;
                    // Sizes beyond the height cap / every_layers / layer 0 are not candidates.
                    size_t s_hi = 1;
                    {
                        double height_sum = m_layers[i - 1]->height;
                        if (!takes_no_part(i - 1))
                            for (size_t s = 2; s <= size_t(spec.every_layers) && s <= i; ++ s) {
                                const Layer &layer = *m_layers[i - s];
                                if (takes_no_part(i - s))
                                    break;
                                height_sum += layer.height;
                                if (height_sum > H_max + EPSILON)
                                    break;
                                s_hi = s;
                            }
                    }
                    for (size_t s = 2; s <= s_hi; ++ s) {
                        const size_t j = i - s;
                        ++ evaluated;
                        const WindowPlan plan = evaluate_window(j, i - 1);
                        if (! plan.valid) {
                            // Loop methods: a valid window of size s+1 implies a valid one of size s
                            // (more matching constraints, larger H), so larger sizes are skipped.
                            if (cfg.combine_perimeters_method != cpmArcCoverage)
                                break;
                            continue;
                        }
                        ++ valid_windows;
                        memo[{ j, s }] = plan.score;
                        const double cand = dp[j] + plan.score;
                        // Deterministic tie-break: larger windows (hence lower start index) win ties.
                        if (cand >= best) {
                            best   = cand;
                            best_s = s;
                        }
                    }
                    dp[i]   = best;
                    take[i] = best_s;
                }
                // Backtrack.
                std::vector<std::pair<size_t, size_t>> chosen; // (start, size >= 2)
                std::map<size_t, size_t> histogram;
                for (size_t i = n_layers; i > 0; ) {
                    const size_t s = take[i];
                    ++ histogram[s];
                    if (s >= 2)
                        chosen.emplace_back(i - s, s);
                    i -= s;
                }
                std::reverse(chosen.begin(), chosen.end());
                // Why walls stay uncombined. Before the first apply: the indexes of the layers are still those of
                // the unchanged walls, and a layer left alone is tried with the layer below, which may be the top
                // of a chosen group.
                if (record_reasons) {
                    const CombineStats saved = stats;
                    std::vector<char> grouped(n_layers, 0);
                    for (const auto &[start, s] : chosen) {
                        std::fill_n(grouped.begin() + start, s, char(1));
                        evaluate_loop(start, start + s - 1, Record::Window);
                    }
                    for (size_t i = 0; i < n_layers; ++ i) {
                        if (grouped[i] || takes_no_part(i))
                            continue;
                        if (i == 0 || takes_no_part(i - 1) || m_layers[i - 1]->height + m_layers[i]->height > H_max + EPSILON)
                            note_layer(i, Reason::NoGroup);
                        else
                            evaluate_loop(i - 1, i, Record::TopOnly);
                    }
                    stats = saved; // nothing is decided by these, they are not counted
                }
                // Chosen windows are disjoint (each layer belongs to exactly one group), so applying
                // one never invalidates another one's inputs. A plan is re-evaluated just before its
                // apply (cheap, and keeps memory at O(1) plans instead of O(L * N_max)); the cached
                // layer indexes of its own layers are still unmutated at that point.
                double total_score = 0.;
                size_t last_end = 0;
                for (const auto &[start, s] : chosen) {
                    m_print->throw_if_canceled();
                    if (start < last_end) // cheap disjointness check (cannot happen by construction)
                        throw Slic3r::SlicingError("combine_perimeters: overlapping DP windows");
                    last_end = start + s;
                    const CombineStats saved = stats;
                    arc_pair_top  = size_t(-1); // never reuse DP-time pair data once layers get mutated
                    loop_pair_top = size_t(-1);
                    const WindowPlan plan = evaluate_window(start, start + s - 1);
                    stats = saved; // the DP evaluation already counted this window
                    if (! plan.valid || plan.score != memo[std::make_pair(start, s)])
                        throw Slic3r::SlicingError("combine_perimeters: DP window re-evaluation mismatch");
                    total_score += plan.score;
                    apply_window(plan);
                }
                std::string hist;
                for (const auto &[sz, cnt] : histogram)
                    hist += (hist.empty() ? "" : ",") + std::to_string(sz) + ":" + std::to_string(cnt);
                BOOST_LOG_TRIVIAL(debug) << "combine_perimeters: dp role=" << (spec.role == ExtrusionRole::FirstInternalPerimeter ? "first" : "second")
                    << " windows_evaluated=" << evaluated << " windows_valid=" << valid_windows << " groups_chosen=" << chosen.size()
                    << " dp_score_mm=" << unscale<double>(dp[n_layers]) << " applied_score_mm=" << unscale<double>(total_score)
                    << " H_max=" << H_max << " size_histogram={" << hist << "}";
            } else {
                // Automatic combination (legacy_mask): each every-N-layers value is the MAXIMUM group
                // size; the overlap check decides the actual size. Sliding greedy scan:
                // from each layer take the largest group (within the maximum and the
                // nozzle height cap) whose coverage check passes; if none does, the
                // layer stays uncombined and the scan advances by one. Vertical walls
                // combine at the maximum, sloped walls in smaller groups, steep zones
                // not at all.
                size_t start = 0;
                while (start < m_layers.size()) {
                    m_print->throw_if_canceled();
                    if (takes_no_part(start)) {
                        ++ start;
                        continue;
                    }
                    size_t s_max = 0;
                    double height_sum = 0.;
                    for (size_t s = 1; start + s - 1 < m_layers.size() && s <= size_t(spec.every_layers); ++ s) {
                        const Layer &layer = *m_layers[start + s - 1];
                        if (takes_no_part(start + s - 1))
                            break;
                        height_sum += layer.height;
                        if (s > 1 && height_sum >= max_combine_h + EPSILON)
                            break;
                        s_max = s;
                    }
                    bool combined = false;
                    for (size_t s = s_max; s >= 2 && ! combined; -- s)
                        if (try_combine_window(start, start + s - 1)) {
                            combined = true;
                            start += s;
                        }
                    if (! combined)
                        ++ start;
                }
            }
            if (! is_legacy_method)
                BOOST_LOG_TRIVIAL(debug) << "combine_perimeters: role=" << (spec.role == ExtrusionRole::FirstInternalPerimeter ? "first" : "second")
                    << " sub_loops=" << stats.sub_loops << " matched_loops=" << stats.matched_loops
                    << " windows_tried=" << stats.windows << " windows_combined=" << stats.windows_combined
                    << " loops_combined=" << stats.loops_combined
                    << " atomic_fragments=" << (cfg.combine_perimeters_atomic_fragments ? 1 : 0)
                    << " fragment_groups_seen=" << stats.atomic_groups << " groups_made_non_combinable=" << stats.atomic_groups_dropped
                    << " fragments_dropped=" << stats.atomic_fragments_dropped;
            if (cfg.combine_perimeters_method == cpmArcCoverage)
                BOOST_LOG_TRIVIAL(debug) << "combine_perimeters: arc role=" << (spec.role == ExtrusionRole::FirstInternalPerimeter ? "first" : "second")
                    << " runs_accepted=" << stats.arc_runs << " boundaries=" << stats.arc_boundaries
                    << " boundaries_per_window=" << (stats.windows_combined ? double(stats.arc_boundaries) / double(stats.windows_combined) : 0.)
                    << " accepted_mm=" << unscale<double>(stats.arc_len) << " voided_mm=" << unscale<double>(stats.arc_void_len)
                    << " voided_mm_per_window=" << (stats.windows_combined ? unscale<double>(stats.arc_void_len) / double(stats.windows_combined) : 0.)
                    << " short_partial_voids=" << stats.arc_short_partial_voids << " short_whole_voids=" << stats.arc_short_whole_voids
                    << " shortest_partial_void_mm=" << (stats.arc_shortest_partial_void == DBL_MAX ? 0. : unscale<double>(stats.arc_shortest_partial_void));
            if (legacy_v3)
                BOOST_LOG_TRIVIAL(debug) << "combine_perimeters: v3 role=" << (spec.role == ExtrusionRole::FirstInternalPerimeter ? "first" : "second")
                    << " layer_pairs=" << v3_n_layer_pairs << " pair_tests=" << v3_n_pair_tests << " bbox_pass=" << v3_n_bbox_pass
                    << " matches=" << v3_n_matches << " pair_masks=" << v3_n_demand_masks
                    << " match_ms=" << v3_match_ms << " phase2_ms=" << v3_ph2_ms << " phase3_ms=" << v3_ph3_ms
                    << " atomic_fragments=" << (cfg.combine_perimeters_atomic_fragments ? 1 : 0)
                    << " fragment_groups_seen=" << stats.atomic_groups << " groups_made_non_combinable=" << stats.atomic_groups_dropped
                    << " fragments_dropped=" << stats.atomic_fragments_dropped;
            BOOST_LOG_TRIVIAL(trace) << "combine_perimeters: built " << role_index_cache.builds() << " role loop indexes";

            // The walls of this role which are left at the height of their own layer. A bridging path is never
            // combined.
            report.sub_loops        += stats.sub_loops;
            report.matched_loops    += stats.matched_loops;
            report.windows          += stats.windows;
            report.windows_combined += stats.windows_combined;
            report.loops_combined   += stats.loops_combined;
            for (size_t idx = 0; idx < m_layers.size(); ++ idx) {
                if (takes_no_part(idx))
                    continue;
                const Layer &layer = *m_layers[idx];
                for_each_role_wall(*layer.m_regions[region_id], has_role, [&](const ExtrusionEntity *wall, const ExtrusionPaths &paths) {
                    double left = 0.;
                    for (const ExtrusionPath &p : paths)
                        if (has_role(p.role()) && (p.role().is_bridge() || p.height() <= layer.height + EPSILON))
                            left += unscale<double>(p.length());
                    if (left <= 0.)
                        return;
                    if (report.walls ++ == 0 || layer.print_z < report.first_z)
                        report.first_z = layer.print_z;
                    report.uncombined_length += left;
                    uncombined_layers[role_idx].insert(idx);
                    const auto found = reasons.find(wall);
                    ++ report.reasons[size_t(found == reasons.end() ? Reason::NotRecorded : found->second)];
                });
            }
            report.layers = uncombined_layers[role_idx].size();
        }
    }
}

void PrintObject::_generate_support_material()
{
    if (this->has_support() && (m_config.support_material_style == smsTree || m_config.support_material_style == smsOrganic)) {
        fff_tree_support_generate(*this, std::function<void()>([this](){ this->throw_if_canceled(); }));
    } else {
        // If support style is set to Organic however only raft will be built but no support,
        // build snug raft instead.
        PrintObjectSupportMaterial support_material(this, m_slicing_params);
        support_material.generate(*this);
    }
}

static void project_triangles_to_slabs(SpanOfConstPtrs<Layer> layers, const indexed_triangle_set &custom_facets, const Transform3f &tr, bool seam, std::vector<Polygons> &out)
{
    if (custom_facets.indices.empty())
        return;

    const float tr_det_sign = (tr.matrix().determinant() > 0. ? 1.f : -1.f);

    // The projection will be at most a pentagon. Let's minimize heap
    // reallocations by saving in in the following struct.
    // Points are used so that scaling can be done in parallel
    // and they can be moved from to create an ExPolygon later.
    struct LightPolygon {
        LightPolygon() { pts.reserve(5); }
        LightPolygon(const std::array<Vec2f, 3>& tri) {
            pts.reserve(3);
            pts.emplace_back(scaled<coord_t>(tri.front()));
            pts.emplace_back(scaled<coord_t>(tri[1]));
            pts.emplace_back(scaled<coord_t>(tri.back()));
        }

        Points pts;

        void add(const Vec2f& pt) {
            pts.emplace_back(scaled<coord_t>(pt));
            assert(pts.size() <= 5);
        }
    };

    // Structure to collect projected polygons. One element for each triangle.
    // Saves vector of polygons and layer_id of the first one.
    struct TriangleProjections {
        size_t first_layer_id;
        std::vector<LightPolygon> polygons;
    };

    // Vector to collect resulting projections from each triangle.
    std::vector<TriangleProjections> projections_of_triangles(custom_facets.indices.size());

    // Iterate over all triangles.
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, custom_facets.indices.size()),
        [&custom_facets, &tr, tr_det_sign, seam, layers, &projections_of_triangles](const tbb::blocked_range<size_t>& range) {
        for (size_t idx = range.begin(); idx < range.end(); ++ idx) {

        PRINT_OBJECT_TIME_LIMIT_MILLIS(PRINT_OBJECT_TIME_LIMIT_DEFAULT);
        std::array<Vec3f, 3> facet;

        // Transform the triangle into worlds coords.
        for (int i=0; i<3; ++i)
            facet[i] = tr * custom_facets.vertices[custom_facets.indices[idx](i)];

        // Ignore triangles with upward-pointing normal. Don't forget about mirroring.
        float z_comp = (facet[1]-facet[0]).cross(facet[2]-facet[0]).z();
        if (! seam && tr_det_sign * z_comp > 0.)
            continue;

        // The algorithm does not process vertical triangles, but it should for seam.
        // In that case, tilt the triangle a bit so the projection does not degenerate.
        if (seam && z_comp == 0.f)
            facet[0].x() += float(EPSILON);

        // Sort the three vertices according to z-coordinate.
        std::sort(facet.begin(), facet.end(),
                  [](const Vec3f& pt1, const Vec3f&pt2) {
                      return pt1.z() < pt2.z();
                  });

        std::array<Vec2f, 3> trianglef;
        for (int i=0; i<3; ++i)
            trianglef[i] = to_2d(facet[i]);

        // Find lowest slice not below the triangle.
        auto it = std::lower_bound(layers.begin(), layers.end(), facet[0].z()+EPSILON,
                      [](const Layer* l1, float z) {
                           return l1->slice_z < z;
                      });

        // Count how many projections will be generated for this triangle
        // and allocate respective amount in projections_of_triangles.
        size_t first_layer_id = projections_of_triangles[idx].first_layer_id = it - layers.begin();
        size_t last_layer_id  = first_layer_id;
        // The cast in the condition below is important. The comparison must
        // be an exact opposite of the one lower in the code where
        // the polygons are appended. And that one is on floats.
        while (last_layer_id + 1 < layers.size()
            && float(layers[last_layer_id]->slice_z) <= facet[2].z())
            ++last_layer_id;

        if (first_layer_id == last_layer_id) {
            // The triangle fits just a single slab, just project it. This also avoids division by zero for horizontal triangles.
            float dz = facet[2].z() - facet[0].z();
            assert(dz >= 0);
            // The face is nearly horizontal and it crosses the slicing plane at first_layer_id - 1.
            // Rather add this face to both the planes.
            bool add_below = dz < float(2. * EPSILON) && first_layer_id > 0 && layers[first_layer_id - 1]->slice_z > facet[0].z() - EPSILON;
            projections_of_triangles[idx].polygons.reserve(add_below ? 2 : 1);
            projections_of_triangles[idx].polygons.emplace_back(trianglef);
            if (add_below) {
                -- projections_of_triangles[idx].first_layer_id;
                projections_of_triangles[idx].polygons.emplace_back(trianglef);
            }
            continue;
        }

        projections_of_triangles[idx].polygons.resize(last_layer_id - first_layer_id + 1);

        // Calculate how to move points on triangle sides per unit z increment.
        Vec2f ta(trianglef[1] - trianglef[0]);
        Vec2f tb(trianglef[2] - trianglef[0]);
        ta *= 1.f/(facet[1].z() - facet[0].z());
        tb *= 1.f/(facet[2].z() - facet[0].z());

        // Projection on current slice will be built directly in place.
        LightPolygon* proj = &projections_of_triangles[idx].polygons[0];
        proj->add(trianglef[0]);

        bool passed_first = false;
        bool stop = false;

        // Project a sub-polygon on all slices intersecting the triangle.
        while (it != layers.end()) {
            const float z = float((*it)->slice_z);

            // Projections of triangle sides intersections with slices.
            // a moves along one side, b tracks the other.
            Vec2f a;
            Vec2f b;

            // If the middle vertex was already passed, append the vertex
            // and use ta for tracking the remaining side.
            if (z > facet[1].z() && ! passed_first) {
                proj->add(trianglef[1]);
                ta = trianglef[2]-trianglef[1];
                ta *= 1.f/(facet[2].z() - facet[1].z());
                passed_first = true;
            }

            // This slice is above the triangle already.
            if (z > facet[2].z() || it+1 == layers.end()) {
                proj->add(trianglef[2]);
                stop = true;
            }
            else {
                // Move a, b along the side it currently tracks to get
                // projected intersection with current slice.
                a = passed_first ? (trianglef[1]+ta*(z-facet[1].z()))
                                 : (trianglef[0]+ta*(z-facet[0].z()));
                b = trianglef[0]+tb*(z-facet[0].z());
                proj->add(a);
                proj->add(b);
            }

           if (stop)
                break;

            // Advance to the next layer.
            ++it;
            ++proj;
            assert(proj <= &projections_of_triangles[idx].polygons.back() );

            // a, b are first two points of the polygon for the next layer.
            proj->add(b);
            proj->add(a);
        }
    }
    }); // end of parallel_for

    // Make sure that the output vector can be used.
    out.resize(layers.size());

    // Now append the collected polygons to respective layers.
    for (auto& trg : projections_of_triangles) {
        int layer_id = int(trg.first_layer_id);
        for (LightPolygon &poly : trg.polygons) {
            if (layer_id >= int(out.size()))
                break; // part of triangle could be projected above top layer
            assert(! poly.pts.empty());
            // The resulting triangles are fed to the Clipper library, which seem to handle flipped triangles well.
//                if (cross2(Vec2d((poly.pts[1] - poly.pts[0]).cast<double>()), Vec2d((poly.pts[2] - poly.pts[1]).cast<double>())) < 0)
//                    std::swap(poly.pts.front(), poly.pts.back());
                
            out[layer_id].emplace_back(std::move(poly.pts));
            ++layer_id;
        }
    }
}

void PrintObject::project_and_append_custom_facets(
        bool seam, TriangleStateType type, std::vector<Polygons>& out) const
{
    for (const ModelVolume* mv : this->model_object()->volumes)
        if (mv->is_model_part()) {
            const indexed_triangle_set custom_facets = seam
                    ? mv->seam_facets.get_facets_strict(*mv, type)
                    : mv->supported_facets.get_facets_strict(*mv, type);
            if (! custom_facets.indices.empty()) {
                if (seam)
                    project_triangles_to_slabs(this->layers(), custom_facets,
                        (this->trafo_centered() * mv->get_matrix()).cast<float>(),
                        seam, out);
                else {
                    std::vector<Polygons> projected;
                    // Support blockers or enforcers. Project downward facing painted areas upwards to their respective slicing plane.
                    slice_mesh_slabs(custom_facets, zs_from_layers(this->layers()), this->trafo_centered() * mv->get_matrix(), nullptr, &projected, [](){});
                    // Merge these projections with the output, layer by layer.
                    assert(! projected.empty());
                    assert(out.empty() || out.size() == projected.size());
                    if (out.empty())
                        out = std::move(projected);
                    else
                        for (size_t i = 0; i < out.size(); ++ i)
                            append(out[i], std::move(projected[i]));
                }
            }
        }
}

const Layer* PrintObject::get_layer_at_printz(coordf_t print_z) const {
    auto it = Slic3r::lower_bound_by_predicate(m_layers.begin(), m_layers.end(), [print_z](const Layer *layer) { return layer->print_z < print_z; });
    return (it == m_layers.end() || (*it)->print_z != print_z) ? nullptr : *it;
}



Layer* PrintObject::get_layer_at_printz(coordf_t print_z) { return const_cast<Layer*>(std::as_const(*this).get_layer_at_printz(print_z)); }



// Get a layer approximately at print_z.
const Layer* PrintObject::get_layer_at_printz(coordf_t print_z, coordf_t epsilon) const {
    coordf_t limit = print_z - epsilon;
    auto it = Slic3r::lower_bound_by_predicate(m_layers.begin(), m_layers.end(), [limit](const Layer *layer) { return layer->print_z < limit; });
    return (it == m_layers.end() || (*it)->print_z > print_z + epsilon) ? nullptr : *it;
}



Layer* PrintObject::get_layer_at_printz(coordf_t print_z, coordf_t epsilon) { return const_cast<Layer*>(std::as_const(*this).get_layer_at_printz(print_z, epsilon)); }

const Layer *PrintObject::get_first_layer_bellow_printz(coordf_t print_z, coordf_t epsilon) const
{
    coordf_t limit = print_z + epsilon;
    auto it = Slic3r::lower_bound_by_predicate(m_layers.begin(), m_layers.end(), [limit](const Layer *layer) { return layer->print_z < limit; });
    return (it == m_layers.begin()) ? nullptr : *(--it);
}

} // namespace Slic3r

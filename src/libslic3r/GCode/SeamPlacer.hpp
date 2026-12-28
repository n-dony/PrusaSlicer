///|/ Copyright (c) Prusa Research 2020 - 2022 Pavel Mikuš @Godrak, Lukáš Matěna @lukasmatena,
/// Vojtěch Bubník @bubnikv
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef libslic3r_SeamPlacer_hpp_
#define libslic3r_SeamPlacer_hpp_

#include <map>
#include <optional>
#include <vector>
#include <memory>
#include <atomic>

#include "libslic3r/GCode/SeamAligned.hpp"
#include "libslic3r/GCode/SeamOffsetPlan.hpp"
#include "libslic3r/GCode/SeamScarf.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/GCode/SeamPerimeters.hpp"
#include "libslic3r/GCode/SeamChoice.hpp"
#include "libslic3r/GCode/ModelVisibility.hpp"

namespace Slic3r::Seams {

using ObjectSeams =
    std::unordered_map<const PrintObject *, std::vector<std::vector<SeamPerimeterChoice>>>;
using ObjectLayerPerimeters = std::unordered_map<const PrintObject *, Perimeters::LayerPerimeters>;

struct Params
{
    double max_nearest_detour;
    double rear_tolerance;
    double rear_y_offset;
    Aligned::Params aligned;
    double max_distance{};
    unsigned random_seed{};
    double convex_visibility_modifier{};
    double concave_visibility_modifier{};
    Perimeters::PerimeterParams perimeter;
    Slic3r::ModelInfo::Visibility::Params visibility;
};

std::ostream& operator<<(std::ostream& os, const Params& params);

// Walks `arc` (unscaled mm, may be negative or exceed the loop length; wraps) along the closed chain
// `lines` (consecutive, in order) from `start_point` lying on lines[start_line]. Returns the line index
// and point reached. Used by the half-loop inner seam stagger.
std::pair<std::size_t, Vec2d> point_at_arc_length(
    const Linesf &lines, std::size_t start_line, const Vec2d &start_point, double arc
);

class Placer
{
public:
    static Params get_params(const DynamicPrintConfig &config);

    void init(
        SpanOfConstPtrs<PrintObject> objects,
        const Params &params,
        const std::function<void(void)> &throw_if_canceled
    );

    boost::variant<Point, Scarf::Scarf> place_seam(
        const Layer *layer, const PrintRegion *region, const ExtrusionLoop &loop, const bool flipped, const Point &last_pos,
        // Rotating loop mode: virtual pass index of an external sub-pass.
        std::optional<std::size_t> sub_pass = std::nullopt
    ) const;

    // Continuous routes: the seam of an external loop of a route, which is planned before the export. That of
    // place_seam(), but with Nearest without the internal seam offset, where the export takes the point nearest
    // to the nozzle, the one held from layer to layer (STEP-38).
    boost::variant<Point, Scarf::Scarf> route_seam(
        const Layer *layer, const PrintRegion *region, const ExtrusionLoop &loop, bool flipped
    ) const;

    // Continuous routes (D28). Where the user has painted the seam of this external loop, or nothing where
    // it is not painted; painted as the internal seam offset judges it. The parameters are those of
    // place_seam(). With Nearest without the internal seam offset it is known for objects with a route on.
    std::optional<Point> painted_seam(
        const Layer *layer, const PrintRegion *region, const ExtrusionLoop &loop, bool flipped
    ) const;

    // Continuous routes: whether a point of this external loop, mm, is painted as no place for a seam, judged at
    // the nearest point of the method's perimeter. Empty where nothing of the loop is painted so.
    std::function<bool(const Vec2d &)> blocked_places(const Layer *layer, const ExtrusionLoop &loop) const;

    // Whether the user has painted a seam on the perimeter which this loop belongs to, also where Nearest chooses
    // the seam during the export.
    bool seam_painted(const Layer *layer, const ExtrusionLoop &loop) const;

    // What the internal seam offset could not avoid, for every object planned by init(), in its order.
    // The starts of the `joined` loops are left out. The objects must be as init() saw them.
    std::vector<std::pair<const PrintObject *, Offset::Report>> offset_reports(const Offset::Joined &joined) const;

private:
    // The perimeter whose painting holds for a loop: that of its stored choice, or, where Nearest chooses during the
    // export, the one of its layer. Null: none is known.
    const Perimeters::Perimeter *painting_of(const Layer &layer, const ExtrusionLoop &loop) const;
    // The seam of a loop from the choices of seams_per_object.
    boost::variant<Point, Scarf::Scarf> stored_seam(
        const Layer *layer, const PrintRegion *region, const ExtrusionLoop &loop, bool flipped,
        std::optional<std::size_t> sub_pass
    ) const;
    // Rotating loop mode: the choices of an external sub-pass, parallel to seams_per_object[object][layer].
    // Null: the sub-pass uses the choices of the layer.
    const std::vector<SeamChoice> *sub_pass_choices(
        const PrintObject *print_object, std::size_t layer_index, std::optional<std::size_t> sub_pass
    ) const;
    // Internal seam offset: the seams of every planned loop of the object, and what makes its report.
    Offset::SeamTable plan_seams(
        const PrintObject &print_object,
        const std::function<void(void)> &throw_if_canceled,
        Offset::ReportWithout &report_without
    ) const;

    Params params;
    ObjectSeams seams_per_object;
    // Rotating loop mode with external resolution: [layer][pass][perimeter] seam choices, parallel to
    // seams_per_object[layer] (the perimeter geometry is identical for all passes).
    std::map<const PrintObject *, std::vector<std::vector<std::vector<SeamChoice>>>> rotating_pass_seams;
    ObjectLayerPerimeters perimeters_per_layer;
    // Final seams of the layers with the internal seam offset on.
    Offset::SeamTable planned_seams;
    std::vector<std::pair<const PrintObject *, Offset::ReportWithout>> reports;
};

} // namespace Slic3r::Seams

#endif // libslic3r_SeamPlacer_hpp_

#ifndef libslic3r_RouteChoice_hpp_
#define libslic3r_RouteChoice_hpp_

#include <optional>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {
class ExtrusionEntity;
class ExtrusionEntityCollection;
class Layer;
class LayerRegion;
class PrintObject;
class PrintRegion;
} // namespace Slic3r

// Continuous routes: which settings a wall and a small loop take. The route settings are read here and nowhere
// else. They are those of a region, so that a height range, a part and a modifier can set them. No geometry of
// routes here.
namespace Slic3r::GCode::Routes {

// The route settings of one wall.
struct WallChoice
{
    ContinuousRoute route{ContinuousRoute::Off};
    RouteProtection protection{RouteProtection::NoOpening};
    double link{DefaultLinkLength}, overlap_percent{DefaultOverlapPercent}, ramp{DefaultRampLength},
        taper_percent{DefaultCrossingTaperPercent}, steepness{DefaultSigmoidSteepness};
    MoveLimits limits{};
    double max_overhang_percent{DefaultMaxOverhangPercent};
    // Both Half heights: the join of one wall of an island goes where its infill starts (RouteJoin).
    bool join_at_infill{false};
    // With it: what places the seam of a wall on a layer without infill.
    RouteSeamWithoutInfill seam_without_infill{RouteSeamWithoutInfill::SeamSettings};
    // Half height, a thin wall of three lines: the order of its path, and the least flow of the crossing order's joint.
    RouteThinWallOrder thin_wall_order{RouteThinWallOrder::HoleLast};
    double min_joint_flow_percent{DefaultJointFlowPercent};
    // The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md). Possible: Half height, the crossing
    // order and 'Join layers' of Arachne 3D. Chosen as well ('Seam on layers without infill', 'Where the layer below
    // ends'): each layer then starts where the one below ended. Whether the object has Arachne 3D is asked by chains().
    bool inside_possible{false}, inside_climb{false};
    // When the walls of its holes are printed (GCode/HoleWalls); no route setting, read here with them.
    HoleWallsOrder hole_walls{HoleWallsOrder::BeforeInfill};
    Tuning tuning{};
    // One of the fine tuning values is outside its limits.
    bool tuning_outside_limits{false};

    bool operator==(const WallChoice &other) const
    {
        return route == other.route && protection == other.protection && link == other.link &&
            overlap_percent == other.overlap_percent && ramp == other.ramp && taper_percent == other.taper_percent &&
            steepness == other.steepness && limits == other.limits &&
            max_overhang_percent == other.max_overhang_percent && join_at_infill == other.join_at_infill &&
            seam_without_infill == other.seam_without_infill && thin_wall_order == other.thin_wall_order &&
            min_joint_flow_percent == other.min_joint_flow_percent && inside_possible == other.inside_possible &&
            inside_climb == other.inside_climb &&
            hole_walls == other.hole_walls && tuning == other.tuning && tuning_outside_limits == other.tuning_outside_limits;
    }
    bool operator!=(const WallChoice &other) const { return !(*this == other); }
};

WallChoice choice_from(const PrintRegionConfig &config);

// Whether walls of this object with these settings are printed in chains of layer changes inside the thin wall, and
// whether they would be with that entry of 'Seam on layers without infill' chosen. And whether a region of the object
// has such settings.
bool chains(const PrintObject &object, const WallChoice &choice);
bool could_chain(const PrintObject &object, const WallChoice &choice);
bool any_chain(const PrintObject &object);

// Whether any region of the object has a route on, and one of them a Half height.
bool any_route(const PrintObject &object);
bool any_half_height(const PrintObject &object);

// Whether a region of the object asks for the join at the infill start.
bool any_join(const PrintObject &object);

// Whether walls with these settings hold the seam of the layer below on layers without infill: a Half height, the
// join at the infill start, and 'Same as the layer below'. And whether a region of the object has such settings.
bool holds_seam(const WallChoice &choice);
bool any_held_seam(const PrintObject &object);

// Perimeters of several regions can be made together and are then stored in one of them, the holder. This is
// the region whose slices hold the greatest length of `lines`; under RegionLengthTie of difference the later
// region, which is the modifier. `holder` if the layer has one region with slices, if all have equal values,
// or without lines.
const PrintRegion &deciding_region(
    const Layer &layer, const LayerRegion &holder, const std::vector<const ExtrusionEntity *> &lines
);

// The settings of the walls of one island of perimeters: those of the region which decides for its external
// lines, closed or open.
WallChoice choice_of(const Layer &layer, const LayerRegion &holder, const ExtrusionEntityCollection &island);

// STEP-50: the settings, other than `chosen`, of a region in whose slices a part of the external lines of the
// island lies too; nothing if there is none. Two settings which are both off do not differ.
std::optional<WallChoice> smaller_part_choice(
    const Layer &layer, const ExtrusionEntityCollection &island, const WallChoice &chosen
);

// STEP-51: how this small loop is printed: by the region which decides for this one line.
RouteSmallLoops small_loops_of(const Layer &layer, const LayerRegion &holder, const ExtrusionEntity &line);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteChoice_hpp_

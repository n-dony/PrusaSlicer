///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D2_Lanes_hpp_
#define slic3r_Arachne3D2_Lanes_hpp_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

#include "Volume.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionRole.hpp"

namespace Slic3r {
class PrintObject;
} // namespace Slic3r

// The lines Arachne3D² can print, each made from a part of the volume (plan 2026-12-30-arachne3d2-relay-plan.md,
// STEP-01 Part B). Everything here is a copy, and nothing changes while the export runs: a path may point to a lane.
// All places are in the coordinates of the object's layers.
namespace Slic3r::Arachne3D2 {

// The two makers of a lane.
enum class Maker : uint8_t {
    Laid, // anew from the area of its part: a band of inner walls, a solid area
    Kept, // a copy of lines of the volume: the volume leaves them one place, or a rule keeps them
};

// Why all lines of a part are kept.
enum class KeptPart : uint8_t {
    ByKind,  // faces, sparse infill, bridges, tops, supports
    OverAir, // a wall part with a stretch of inner wall over air
};

struct Lane
{
    static constexpr int Outline = -1;

    // An ExtrusionLoop where it is closed, else an ExtrusionPath or an ExtrusionMultiPath.
    std::unique_ptr<ExtrusionEntity> entity;
    Maker                            maker{Maker::Kept};
    ExtrusionRole                    role{ExtrusionRole::None}; // of most of its length
    std::optional<uint16_t>          perimeter_index;
    double                           width{0.};  // mm, the mean over its length
    double                           height{0.}; // mm
    double                           plastic{0.}; // mm3
    int                              part{-1};    // index into Volume::Layer::parts; -1: ironing
    int                              island{-1};  // -1: support
    // Walls only. The ring of its island which the lane is, or lies behind: Outline, else the number of the hole.
    int                              face{Outline};
    int                              depth{-1}; // 0: the face; 1: the first lane behind it, ...; -1: no wall
    // Indices into Volume::Layer::lines. Kept: the lines it copies, in order. Laid: the one it lies on the longest.
    std::vector<size_t>              lines;
};

// The lanes of one part, counted.
struct PartLanes
{
    std::optional<KeptPart> kept;       // none: laid; lines too thin to lay are kept lanes of a laid part
    double                  plastic{0.}; // mm3, of its lanes
    double                  normal{0.};  // mm3, of the slicer's lines of the part
};

// Whether the plastic of a part's lanes is what the part may have: within 0.5 % of its need, or no further from it
// than the slicer's own lines of the part.
bool plastic_fits(const Part &part, const PartLanes &lanes);

struct LayerLanes
{
    std::vector<Lane>      lanes;
    std::vector<PartLanes> parts; // as Volume::Layer::parts
};

struct Lanes
{
    std::vector<LayerLanes> layers; // as Volume::layers
};

// Reads the object and its volume and changes neither.
std::shared_ptr<const Lanes> make_lanes(
    const PrintObject &object, const Volume &volume, const std::function<void()> &throw_if_canceled);

} // namespace Slic3r::Arachne3D2

#endif // slic3r_Arachne3D2_Lanes_hpp_

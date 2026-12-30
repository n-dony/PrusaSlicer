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

// The lines Arachne3D² can print (plan 2026-12-30-arachne3d2-relay-plan.md, STEP-01 Part B). A lane is a copy of one
// loop, multi-path or path of the slicer, with its class, its loop role and every attribute of its paths, which is ours
// to start anywhere, halve and order. No line is laid anew: laid in the band of its part, a wall came out wider at its
// corners and a solid area short of plastic. Everything here is a copy, and nothing changes while the export runs: a
// path may point to a lane. All places are in the coordinates of the object's layers.
namespace Slic3r::Arachne3D2 {

// The two makers of a lane.
enum class Maker : uint8_t {
    Laid, // anew, by the slicer's own generator on the slicer's own input: no lane yet (steps 02 and 09 of the plan)
    Kept, // a copy of lines of the volume
};

// Why all lines of a part are kept.
enum class KeptPart : uint8_t {
    ByKind,        // faces, sparse infill, bridges, tops, supports
    OverAir,       // a wall part of a row with a stretch of inner wall over air: printed as the slicer made it (R11)
    SlicersLaying, // a wall or solid part: the slicer's laying, ours to order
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
    // R11: a lane of the walls behind its ring is an inner wall with a stretch over air, so none of them is halved.
    bool                             over_air{false};
    // Indices into Volume::Layer::lines: the lines it copies, in order.
    std::vector<size_t>              lines;
};

// The lanes of one part, counted.
struct PartLanes
{
    std::optional<KeptPart> kept;       // none: laid anew
    double                  plastic{0.}; // mm3, of its lanes
    double                  normal{0.};  // mm3, of the slicer's lines of the part
};

// Whether the plastic of a part's lanes is what the part may have (R8). A part whose lanes are lines of the slicer has
// their plastic, exactly. A part laid anew is within 0.5 % of its need, or no further from it than the slicer's own
// lines of the part.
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

// Throws a SlicingError where the lanes of a layer above the first do not hold the lines of the layer, each once, with
// the plastic of each part (R8). The text names the object, the height of the layer and the kind of the part.
void check_lanes(const PrintObject &object, const Volume &volume, const Lanes &lanes);

// Tests: changes the lanes as they were made, before anything reads them.
inline std::function<void(Lanes &)> lanes_for_test;

} // namespace Slic3r::Arachne3D2

#endif // slic3r_Arachne3D2_Lanes_hpp_

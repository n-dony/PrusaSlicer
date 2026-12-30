///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D2_Volume_hpp_
#define slic3r_Arachne3D2_Volume_hpp_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionRole.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r {
class ExtrusionEntityCollection;
class Layer;
class PrintObject;
} // namespace Slic3r

// The final volume of an object: the ground which the normal slicer covers with plastic, layer by layer, cut into
// parts by what each part must respect, with the lines which cover it (spec 2026-12-29-arachne3d2-design.md,
// section 2). Everything here is a copy: nothing points into the layers, so a step which runs again cannot leave
// this hanging (C18). All places are in the coordinates of the object's layers.
namespace Slic3r::Arachne3D2 {

// What a part is. The order is that in which the parts keep the ground which lines of two kinds cover.
enum class PartKind : uint8_t {
    Face,             // external perimeters: kept as generated
    Wall,             // the band of the inner walls behind a face, with gap fill and thin walls
    Bridge,
    Top,
    Solid,
    Sparse,           // one strip per sparse infill line
    Support,
    SupportInterface,
};

// One line of the normal print: one ExtrusionPath.
struct Line
{
    Polyline                polyline;
    float                   width{0.f};  // mm
    float                   height{0.f}; // mm; combined infill and inner walls keep their real height
    double                  mm3_per_mm{0.};
    ExtrusionRole           role{ExtrusionRole::None};
    std::optional<uint16_t> perimeter_index;
    std::optional<uint16_t> pass_index;
    std::optional<OverhangAttributes> overhang_attributes; // how far the line leaves the layer below, where told
    bool                    maybe_self_crossing{false}; // the writer caps the speed of such a line
    // Which of the slicer's loops, multi-paths and paths of the layer the line is a path of: the lines of one of them
    // follow each other and carry one number.
    int                     entity{-1};
    bool                    multi_path{false}; // that entity is an ExtrusionMultiPath
    ExtrusionLoopRole       loop_role{elrDefault}; // of that loop
    int                     region{-1}; // region of the layer; -1: support
    int                     island{-1}; // index into Layer::islands; -1: support
    int                     part{-1};   // index into Layer::parts; -1: ironing, which fills no ground
    bool                    face{false};
    bool                    hole{false};      // a wall of a hole, not of the outline
    bool                    over_air{false};  // leaves the slices of the layer below (a bridge over infill does not)
    bool                    top{false};       // leaves the slices of the layer above, or is a top infill
    bool                    bridge{false};
    bool                    ironing{false};
    bool                    closed{false};          // a piece of a loop
    bool                    fixed_order{false};     // its turn among its neighbours is prescribed
    bool                    fixed_direction{false}; // it may not be printed backwards
    bool                    acts{true};             // 'arachne_3d2_in_range' of its region; supports: yes

    double length() const; // mm
    double plastic() const { return this->mm3_per_mm * this->length(); } // mm3
    double spacing() const; // mm: how wide the ground is which the line covers
};

struct Part
{
    PartKind            kind{PartKind::Wall};
    int                 island{-1};
    bool                acts{true};
    double              height{0.}; // mm
    ExPolygons          area;       // no other part of the layer covers any of it
    double              need{0.};   // mm3: area times height, what must be laid there
    std::vector<size_t> lines;      // indices into Layer::lines
};

// An island of the layer above or below which lies on this one, or under it.
struct Link
{
    int    layer{-1}; // index into Volume::layers
    int    island{-1};
    double area{0.}; // mm2
};

struct Island
{
    ExPolygon         outline;
    std::vector<Link> below, above;
};

struct Layer
{
    double print_z{0.};
    double height{0.};
    int    object_layer{-1}; // index into PrintObject::layers(); -1: a layer of supports only

    std::vector<Island> islands;
    std::vector<Line>   lines;
    std::vector<Part>   parts;
    int                 entities{0}; // how many of the slicer's entities the lines are paths of

    // What the normal infill was given to fill, of all regions.
    Surfaces   fill_surfaces;
    ExPolygons fill_area;
};

struct Volume
{
    std::vector<Layer> layers; // from the bed upwards
};

// One of the slicer's loops, multi-paths or paths of an object layer which give a line, with where it was found.
struct EntityAt
{
    const ExtrusionEntity           *entity{nullptr};
    // The entry of the region's walls or fills which holds it; nullptr: a lower external pass.
    const ExtrusionEntityCollection *collection{nullptr};
    int                              region{-1};
    int                              island{-1}; // the slice which lists the collection; -1: none does
    bool                             fill{false}; // of the region's fills, not of its walls
    bool                             fixed_order{false};
};

// The entities of an object layer in the order in which the volume numbers them: Line::entity is the place in this list.
std::vector<EntityAt> entities_of(const Slic3r::Layer &source);

// Reads the object's layers and support layers and changes none of them.
std::shared_ptr<const Volume> make_volume(const PrintObject &object, const std::function<void()> &throw_if_canceled);

} // namespace Slic3r::Arachne3D2

#endif // slic3r_Arachne3D2_Volume_hpp_

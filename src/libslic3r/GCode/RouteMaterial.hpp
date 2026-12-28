#ifndef libslic3r_RouteMaterial_hpp_
#define libslic3r_RouteMaterial_hpp_

#include <cstddef>
#include <optional>
#include <vector>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteClearance.hpp"

namespace Slic3r {
class Layer;
class Print;
class PrintObject;
} // namespace Slic3r

// Continuous routes: the finished material of a print, for the check of RouteClearance (D24).
namespace Slic3r::GCode::Routes {

// Whether the G-code of this print has a wipe tower.
bool prints_wipe_tower(const Print &print);

// A route, and what of the print is not finished material for it.
struct OwnRoute
{
    const PrintObject *object;
    const Layer *layer;
    std::vector<const ExtrusionEntity *> loops;  // the members of the route
    std::vector<const ExtrusionEntity *> infill; // fills of its island: they are printed later (D23)
};

// Every extrusion of a print that G-code export can tell before it starts: perimeters, fills and gap
// fill, lower external passes, support, of all objects and their instances, skirt, brim and wipe tower.
// What custom G-code extrudes is not known to it. It takes each of them at the full height of its layer.
class FinishedMaterial
{
public:
    // Of a processed print. It holds pointers into it.
    explicit FinishedMaterial(const Print &print);

    // What may stand higher than a nozzle at `nozzle_z` near `box` (mm, print coordinates, reached by
    // the clearance of a nozzle with this flat) while `own` is printed at instance `instance` of its
    // object. The order inside a layer does not count. With sequential printing the other instances are
    // taken as complete. Nothing: it cannot be told.
    std::optional<std::vector<FinishedLine>> lines_near(
        const OwnRoute &own, std::size_t instance, const BoundingBoxf &box, double nozzle_z, double flat,
        double margin = ClearanceMargin
    ) const;

    // What stands too close to the lowered segments of `own`, in the coordinates of its object, at any
    // instance (too_close()). Material::Unknown, without a gap, when it cannot be told.
    TooClose too_close(const std::vector<LoweredSegment> &lowered, const OwnRoute &own, double flat,
        double margin = ClearanceMargin) const;

    // Whether something printed at this height has two-pass bridge paths, whose nozzle goes down before
    // it travels to them.
    bool two_pass_bridge_at(double print_z) const;

private:
    // mm. Not the BoundingBox of the slicer: that one takes a straight horizontal or vertical line for
    // no box at all, and such a bead would be overlooked.
    using Box = Eigen::AlignedBox2d;

    // One polyline of a print.
    struct Stroke
    {
        const Polyline *line;
        Box box;
        double width;
        const ExtrusionEntity *owner; // the loop or the fill it belongs to
        Material material;            // of its object: gap fill, wall, infill, support, skirt or brim
    };
    // A layer of an object or of its support.
    struct Sheet
    {
        const Layer *layer;
        double top;
        Box box{};
        double widest{0.};
        std::vector<Stroke> strokes;
    };

    void add(const ExtrusionEntity &entity, const ExtrusionEntity *owner, Material material, Sheet &sheet,
        bool &two_pass);

    const Print &m_print;
    // Of each object of the print, by height.
    std::vector<std::vector<Sheet>> m_sheets;
    Sheet m_skirt, m_brim;                        // in print coordinates
    std::vector<std::vector<FinishedLine>> m_tower; // the wipe tower by layer, in print coordinates
    std::vector<double> m_two_pass_heights;         // sorted
    bool m_unknown{false};                          // something of the print could not be read
};

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteMaterial_hpp_

#ifndef libslic3r_RouteOrder_hpp_
#define libslic3r_RouteOrder_hpp_

#include <cstddef>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"

namespace Slic3r {
class PrintRegion;
} // namespace Slic3r

// Continuous routes, both Half heights (STEP-39): the order in which the lines of an island are printed, so
// that nothing of a wall stands at the full height of the layer before a lowered move of that wall, and no path
// runs low beside a finished one.
namespace Slic3r::GCode::Routes {

// What of a line is printed: all of it, or one of two halves of half the layer's height.
enum class Part { Whole, Lower, Upper };

struct PrintedLine
{
    const ExtrusionEntity *entity;
    Part part;
    // The region whose settings the line is printed with: an order can hold the lines of several. nullptr: that of
    // the island which is being printed.
    const PrintRegion *region{nullptr};
};

// The paths of a line of an island, closed or open; none of what is no line.
std::vector<const ExtrusionPath *> paths_of(const ExtrusionEntity &entity);

// Whether this line is an outer perimeter.
bool is_outer_line(const ExtrusionEntity &line);

// The paths of walls which come close to each other: which of them are printed, in which order, and which give up.
struct PathChoice
{
    std::vector<std::size_t> order;    // of the kept ones
    std::vector<std::size_t> given_up; // ascending
};

// `lengths`: of each path, mm. `beside[a][b]`: printed after path a, path b runs beside it with the nozzle lowered.
// Keeps an order in which no path does that, giving up as little length as possible. Lengths which differ by
// less than 1 % count as equal: then as few paths as possible, those of the highest `rank` (the index where no
// ranks are given). Where nothing stands in the way the paths keep their order.
PathChoice choose_paths(const std::vector<double> &lengths, const std::vector<std::vector<bool>> &beside,
    const std::vector<std::size_t> &rank = {});

// The order of the lines of an island (STEP-41), or of several islands which are printed as one: the lower halves
// of `halved`, the highest perimeter index first; the paths (`carriers`, in the order given); the lines in no path which are printed once (`once`, STEP-47) and the other
// external perimeters, whole and in the island's order, so that the internals of a wall come before its
// external as in the normal print; the upper halves, the lowest perimeter index first; everything else, whole,
// with the lines of the walls printed as they are (`kept`, externals included), then `last`, and at the very end,
// as infill, the loops with no room inside them (`fillers`, STEP-47). Equal lines keep the island's order. The members of the paths that carry none (`routed`) are not listed. Empty:
// there is neither a path nor a half, so nothing is lowered and the island keeps its order.
std::vector<PrintedLine> order_of_lines(
    const ExtrusionEntitiesPtr &lines,
    const std::vector<const ExtrusionEntity *> &carriers,
    const std::vector<const ExtrusionEntity *> &routed,
    const std::vector<const ExtrusionEntity *> &halved,
    const std::vector<const ExtrusionEntity *> &once,
    const std::vector<const ExtrusionEntity *> &kept,
    const std::vector<const ExtrusionEntity *> &last,
    const std::vector<const ExtrusionEntity *> &fillers = {}
);

// Turns the path of a whole line into that of one half of it: half the plastic and half the height, the
// width of a bead of these, and the nozzle half a height lower for the lower half.
void to_half(GCode::SmoothPath &path, Part part);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteOrder_hpp_

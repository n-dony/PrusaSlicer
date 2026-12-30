///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_Arachne3D_LaneTable_hpp_
#define slic3r_Arachne3D_LaneTable_hpp_

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Point.hpp"

namespace Slic3r {
class ExtrusionEntity;
}

namespace Slic3r::Arachne3D {

struct Walls;

// The station of another lane beside a station. A large print has millions of stations: their numbers are small.
struct Beside
{
    static constexpr std::uint32_t none = std::uint32_t(-1);

    std::uint32_t lane{none};
    std::uint32_t station{none};
    coord_t       distance{0}; // between the two centre lines

    explicit operator bool() const { return lane != none; }
};

struct Station
{
    Point   position;
    coord_t width{0};
    float   along{0.f}; // from the start of the lane, scaled
    // Seen in the direction of the lane.
    Beside left;
    Beside right;

    // How far the centre line lies past the layer below, as a share of the width; negative: inside it.
    float past_below{-1.f};

    bool face{false};          // of an outer line: E or H
    bool dead_end{false};      // the end of an open lane
    bool single_middle{false}; // of a lane which is the only one in the middle of its wall
    bool beside_infill{false};
    bool beside_top{false};

    // Further past the layer below than continuous_route_max_overhang (percent of the width) allows. Kept as a
    // measure, since a change of that setting does not make the walls again. The rule of the route's D13.
    bool over_air(const double max_overhang_percent) const { return past_below > max_overhang_percent / 100. - .5; }
};

// One line of the walls, as it is printed.
struct Lane
{
    std::size_t          perimeter_index{0};
    int                  run{0}; // 1: the inner run of one wall on top surfaces
    bool                 closed{false};
    bool                 odd{false};
    Points               points;
    std::vector<coord_t> widths;
    std::vector<Station> stations;

    double length() const; // scaled
};

// What the next stages read of the walls of a layer region: it has its own geometry and numbers and points to no
// extrusion entity, since the overhang step builds those anew.
class LaneTable
{
public:
    struct Settings
    {
        double            spacing{0.4}; // mm: no two stations of a lane are further apart
        const ExPolygons *lower_slices{nullptr};
    };

    // Append the lanes of one surface. The surfaces of a layer region lie over the same layer below: its search tree
    // is built for the first of them and kept for the others, so settings.lower_slices must not change before
    // release_below() or clear().
    void add(const Walls &walls, const Settings &settings);
    // No further surface follows: the tree of the layer below is dropped.
    void release_below() { m_below.reset(); }
    void clear() { m_lanes.clear(); release_below(); }

    const std::vector<Lane> &lanes() const { return m_lanes; }
    bool                     empty() const { return m_lanes.empty(); }

    // The lane of a printed perimeter, found by its geometry; nothing if it is none of them.
    std::optional<std::size_t> find(const ExtrusionEntity &entity) const;

private:
    struct Below;

    std::vector<Lane>            m_lanes;
    std::shared_ptr<const Below> m_below;
};

} // namespace Slic3r::Arachne3D

#endif // slic3r_Arachne3D_LaneTable_hpp_

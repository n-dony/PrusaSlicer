#ifndef libslic3r_RouteGeometry_hpp_
#define libslic3r_RouteGeometry_hpp_

#include <cstddef>
#include <optional>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/Point.hpp"

// Continuous routes: points, flow and height. No Print, Layer or config here.
namespace Slic3r::GCode::Routes {

struct LoopLine // closed, print direction, one attribute per segment
{
    std::vector<Vec2d> points;
    std::vector<ExtrusionAttributes> attributes;
    std::vector<double> arc;
};

struct Sample
{
    Vec2d point;
    double t;
    double section; // mm2, of the segment ending here
    double z;       // 0..1 of the layer, of the segment ending here
    std::size_t loop;
};

struct Built
{
    std::vector<Sample> samples;
    double tightest_bend;    // mm
    double steepest_section; // mm2 per mm over FlowChangeWindow
};

// Stub: always 0.
double sigmoid(double u, double steepness);

// Stub: builds nothing.
std::optional<Built> build(const std::vector<LoopLine> &loops, const Plan &plan, const Shape &shape, double reference_t0);

// Stub: empty path.
SmoothPath to_smooth_path(const std::vector<Sample> &samples, const std::vector<LoopLine> &loops, double layer_height);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteGeometry_hpp_

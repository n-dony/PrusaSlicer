#ifndef libslic3r_RouteDefaults_hpp_
#define libslic3r_RouteDefaults_hpp_

// All numbers of the continuous routes. The D numbers are those of the "Defaults" table of
// docs/superpowers/plans/2026-12-24-continuous-routes-plan.md. A print result changes one line here.
// Saved presets keep the value they were saved with.
namespace Slic3r::GCode::Routes {

// D2, mm: the link length of the prototype rings (--link-length).
constexpr double DefaultLinkLength = 5.;
// D2, percent of the link: the overlap of the prototype rings (--overlap 75).
constexpr double DefaultOverlapPercent = 75.;
// D3, mm: the owner feels that 5 mm is long (2026-12-24); print P1 decides.
constexpr double DefaultRampLength = 3.;
// D4, percent: full flow at internal crossings. Awaiting owner; print P3 compares.
constexpr double DefaultCrossingTaperPercent = 0.;
// D5: k of the sigmoid, the default of the prototype's --steepness.
constexpr double SigmoidSteepness = 12.;
// D13, mm: longest stretch of the external centre line outside the layer below (judgement, not measured).
constexpr double MaxOverhangLength = 1.;
// D24, mm: diameter of the flat of the nozzle, assumed until the owner measures his.
constexpr double NozzleFlatDiameter = 1.;
// D24, mm: margin of the distance to finished material (judgement, not measured).
constexpr double ClearanceMargin = 0.1;
// D25, fraction of a full bead: every move inside a route stays an extrusion.
constexpr double MinFlowFraction = 0.01;
// D27, mm3/s2: steepest flow change of print/2-compare-4-loops/4loops_2_A_ov75.gcode at 40 mm/s,
// measured by route_profile.py (0.045441 mm3/mm per mm).
constexpr double MaxFlowChange = 72.71;
// D27, mm: the window of that measurement, as route_profile.py defines it.
constexpr double FlowChangeWindow = 0.5;
// STEP-04, mm: sampling step of the test whether two loops are neighbours.
constexpr double NeighbourSampleStep = 1.;
// STEP-04, times the mean width: smallest distance between neighbour loops (limit set by the plan).
constexpr double NeighbourMinDistance = 0.5;
// STEP-04, times the mean width: largest distance between neighbour loops, as measured for the seam offset.
constexpr double NeighbourMaxDistance = 1.35;
// STEP-04, times the mean width: largest distance at corners (limit set by the plan).
constexpr double NeighbourMaxCornerDistance = 1.5;

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteDefaults_hpp_

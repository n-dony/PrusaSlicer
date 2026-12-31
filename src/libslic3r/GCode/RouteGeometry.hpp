#ifndef libslic3r_RouteGeometry_hpp_
#define libslic3r_RouteGeometry_hpp_

#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/SmoothPath.hpp"
#include "libslic3r/Point.hpp"

// Continuous routes: points, flow and height. No Print, Layer or config here.
namespace Slic3r::GCode::Routes {

struct LoopLine // closed, print direction, one attribute per segment
{
    std::vector<Vec2d> points; // mm; the last point repeats the first
    std::vector<ExtrusionAttributes> attributes; // [i] belongs to the segment points[i] -> points[i + 1]
    std::vector<double> arc; // mm along the loop at each point; back() is the length of the loop
};

// A loop from its closed polyline and the attributes of its segments. Segments of no length are
// dropped.
LoopLine make_loop_line(const std::vector<Vec2d> &points, const std::vector<ExtrusionAttributes> &attributes);

struct Sample
{
    Vec2d point;
    double t;
    double section; // mm2, of the segment ending here
    double z;       // 0..1 of the layer, of the segment ending here
    std::size_t loop;
    std::size_t segment; // of that loop: the segment ending here takes its attributes
    // Height of the element of the segment ending here, as a share of the layer height: 0.5 for a half
    // bead of Half height.
    double height{1.};
    // Tightest bend (mm) of the link or end bead the segment ending here belongs to; infinity: it is on
    // neither.
    double bend{std::numeric_limits<double>::infinity()};
    // Set on the link onto the hole's external of Half height alone: the width (mm) to be written. The height of
    // the segment then follows from it and its section.
    std::optional<double> across;
    // The segment ending here belongs to a pick-up (RoutePickup): a step of it or the small loop it takes along.
    bool pickup{false};
    // How far the segment ending here hangs over, where it stands for pieces of its loop which differ: the most of
    // them. Not set: that of its segment of the loop.
    std::optional<OverhangAttributes> overhang{};
    // The two loops of the link or pick-up step the segment ending here belongs to; not set: it is on its loop.
    std::optional<std::pair<std::size_t, std::size_t>> between{};
    // The segment ending here is on the climb from the layer below (Request::climb).
    bool climb{false};
};

// What limits the speed of one element of the path of a route besides the speed of its line (STEP-35).
struct Limit
{
    // mm, of its link or end bead; infinity: it is on neither.
    double bend{std::numeric_limits<double>::infinity()};
    bool climbs{false}; // on the ramp: Z rises
    bool pickup{false}; // of a small loop which is taken along (RoutePickup), or a step to or from it
    // The loop the element has its attributes from, as Sample::loop. An element never has two: not compared.
    std::size_t loop{0};
    // As Sample::between: the element is no faster than either line.
    std::optional<std::pair<std::size_t, std::size_t>> between{};
    // As Sample::climb: its rise is not the ramp's and has its own speed (Built::steepest_climb).
    bool climb{false};
    bool operator==(const Limit &other) const
    {
        return bend == other.bend && climbs == other.climbs && pickup == other.pickup && between == other.between &&
            climb == other.climb;
    }
};

struct Built
{
    std::vector<Sample> samples;
    double tightest_bend; // mm
    // The steepest climb of the path, in layer heights per mm of path; 0: it stays at one height.
    double steepest_rise{0.};
    // The same of its climb from the layer below (Request::climb), which is not counted in steepest_rise.
    double steepest_climb{0.};
    // Where the nozzle goes on to from the last sample, without plastic, at the layer's height (RouteDefaults,
    // FaceEndRetreat). Empty: the path does not end on a face.
    std::vector<Vec2d> retreat{};
    // Of the crossing order, where the path can be cut (join_inside()), as indices of samples; not set: nowhere.
    // start_to: the end of the start bead. head_to: the first sample at or behind P', half the end's length behind the
    // middle of the start: where the end of a layer below this one ends. end_from: B, where the end of the middle line
    // begins to narrow.
    std::optional<std::size_t> start_to{}, head_to{}, end_from{};
};

// Logistic curve of steepness k, scaled to go from 0 at u <= 0 to 1 at u >= 1.
double sigmoid(double u, double steepness);

// Flow of the two passes of an external joint with an overlap, as fractions of a full bead: the one that
// enters the external and, one lap later, the one that leaves it (ringlib.joint_flows of the prototype).
// x is mm of the external from the centre of the entry link, `half` half the link and `shift` the overlap,
// which is above 0. Both are 1 below -half and above shift + half.
std::pair<double, double> joint_flows(double x, double half, double shift, double steepness);

// Flow of a pass at u, 0 to 1 along its link, where two passes cross: dips by the taper, so that with a
// full taper the two add up to one bead in the middle.
double crossing_flow(double u, const Shape &shape);

// STEP-43. The loops of a wall, innermost first, of which the last `all_round` follow each other all the way round
// and the others only where the path steps. Turns each of the others so that at the place of the seam,
// `reference_t0` on the external as in build(), it runs the way of the loop outside it.
void run_as_outer(std::vector<LoopLine> &loops, std::size_t all_round, double reference_t0);

struct LinkLengths
{
    // By which a distance on a link converts to the wall coordinate (on_external()): the length of a loop which
    // follows all the way round, and of another that of the external times the way it has beside the external,
    // over the way there, from a link before the seam to a link behind the ramp.
    std::vector<double> lengths;
    // How many loops, counted from the external, can be joined: that share of the way is within 0.5 to 1.5.
    std::size_t fitting;
};
LinkLengths link_lengths(
    const std::vector<LoopLine> &loops, std::size_t all_round, double reference_t0, double link, double ramp
);

// The points of a route. `loops` are those of the wall, innermost first; the last one is the reference
// external, and `reference_t0` is the arc length on it where the wall coordinate is 0. Nothing is
// returned if a link cannot be followed (neither of its loops has the other beside it all along; the two
// links of a joint have to follow the same one), if two links overlap on one pass, or if the plan has
// levels other than those of Half height (below). Nothing either if a loop is too short for the links on
// it, their halves lying over each other; `refusal`, if given, is then set to NoRoom.
// A joint with an overlap fades its two passes by joint_flows(); a crossing, and a joint without an
// overlap, dips by crossing_flow().
// End ramps: a plan with them starts and ends with a narrowed bead, one link long, whose middle is at
// plan.start and plan.end, so the path reaches half a link beyond both. Each ramp fills what a Plain link
// of the plan at the same place leaves of it (off the first loop at the start, onto the last loop at the
// end): the two beads lie side by side and their flows add up. Without such a link nothing is returned.
// Half height (a plan of half_height() or half_height_half_loops()): the path on the lower and upper level has
// half beads, at half the
// layer height and at the full one; its end ramps share their places with the links onto and off the
// external. The link onto the external ends at its place in the plan; on a wall without a corner there it
// may miss that place by spacing x CornerAngle / 2, as on a hole no link ends everywhere. There the
// external climbs from half to full height on a straight ramp of shape.ramp mm, its flow rising with it,
// laps at full height and fades over its own ramp. The ramp and the fade are cut at the same places, in
// segments of at most RampStep, so that the two add up to one bead (without the flow rule at joints, below).
// A thin wall in Half height also goes onto the hole's external, loop 0, from the upper level, at the
// height of the layer and without a ramp. A link of it is as high as the wall it is on: up to its middle as
// the loop it leaves, after it as the loop it goes to, so half a bead on the internal and a full one on the
// external. In half_height_half_loops() two links, onto it and off it, cross, and each has the bead of the
// wall it is on (STEP-36). In half_height() there is one link, onto it: its plastic goes from the half bead to
// the full one along the S-curve, its written width from that of the one wall to that of the other, with the
// height which gives both (STEP-38), and the path ends on the external with its narrowed bead there, on the side
// of the hole's face (STEP-37). Half height reads neither shape.overlap nor, at this joint, shape.taper.
// The flow at joints (RouteDefaults), from links of JointRuleMinLink on: the path of a Plain link, of Half height's links
// onto and off its externals (not of two which cross) and of the end bead at the end goes across later than its plastic,
// which lies as said here. Those moves, the start bead, the ramp, its fade and where its lap passes over the low link
// have JointReserve more plastic. The fade over the ramp ends JointFadeLag spacings late, and what it has not laid where
// the link off the external starts is laid by the first of that link (not of a late one). So ramp and fade add up to more
// than one bead. With a short ramp the external has more plastic on the flat just behind it, and with a short or steep
// link what the upper half passes over the start bead has more too. Where the path ends on the line onto which it steps
// off the external, that step, the end bead and the external beside the step have numbers of their own. tightest_bend is
// that of the path as it goes.
// `lengths`: those of link_lengths(), the ones the plan was made from; empty: those of the loops.
// STEP-46, Half height: a step with a slide is that far from the step beside it which is nearer the external. A
// loop between two steps with different slides is passed twice over the difference; the two passes share the
// plastic of one bead along the S-curve. A late step off (the slide of the step off the external) goes on over the
// finished external with MinFlowFraction. `failed_link`: set to the link that could not be followed.
std::optional<Built> build(
    const std::vector<LoopLine> &loops, const Plan &plan, const Shape &shape, double reference_t0,
    Refusal *refusal = nullptr, const std::vector<double> &lengths = {}, std::size_t *failed_link = nullptr
);

// The crossing order of a thin wall (CrossingSpan): why the shape of the wall does not take it, as far as it shows:
// NoPlace, NoPath, Corner, HangsOut (`hangs`: the hole's line or the internal hangs out by more than half), and with
// `built`, the path of build(), TooLow. Nothing: it takes it. `reference_t0` as for build().
std::optional<CrossingUnfit> crossing_unfit(const std::vector<LoopLine> &loops, const CrossingSpan &span,
    const Shape &shape, double reference_t0, bool hangs, const Built *built = nullptr);

// STEP-46: whether the steps of a Half height wall, or of any wall, can be made at a place, with the trace() and
// the anchoring of build(), which stays the judge. `loops` are those of build(), the last one the external. Of
// those in front of the last `all_round` the direction is that of the loop outside them at the place of a step
// (turn()). Arcs are those of the loops as they are turned at the moment.
class StepFinder
{
public:
    StepFinder(std::vector<LoopLine> loops, std::size_t all_round, const Shape &shape);
    ~StepFinder();

    const std::vector<LoopLine> &loops() const;
    double length(std::size_t loop) const;
    // The arc of loop `to` beside arc `s` of loop `from`, nearest point by nearest point inwards, as build() goes.
    double place(std::size_t to, std::size_t from, double s) const;
    // The place on a loop of an arc of the external.
    double place(std::size_t to, double s) const { return this->place(to, this->loops().size() - 1, s); }
    // Turns loop i, if it is in front of all_round, to run as loop i + 1 does at its arc `centre`.
    void turn(std::size_t i, double centre);
    // The step between loops i and i + 1 with its centre at arc `centre` of loop i + 1: the two are beside each
    // other there and a link can be followed.
    bool fits(std::size_t i, double centre) const;
    // The way on loop i from the place beside a link before `centre` to that a link behind it, over the way on
    // loop i + 1 there.
    double share(std::size_t i, double centre) const;
    // Half height: the length in the wall coordinate of the links onto and off the external at this seam.
    double external_span(double seam) const;
    // Half height: the step onto the external which ends at arc `seam` of it, and the one off it which starts
    // `late` mm behind the ramp. `off` says nothing without `onto`.
    struct External
    {
        bool onto, off;
    };
    External external_fits(double seam, double late) const;

private:
    struct Data;
    std::unique_ptr<Data> m_data;
};

// ---- The layer change inside a thin wall (plan 2026-12-30-inside-climb-plan.md), on the crossing order ----

// What a layer whose path can be cut hands up to the layer above. B: where the end of its middle line M begins to
// narrow; P: where it has narrowed to nothing, the end of the path.
struct InsideEnd
{
    Vec2d b, p;
    double b_arc, p_arc;      // their places on `middle`
    std::vector<Sample> tail; // from the sample at B to the last one
    LoopLine middle;          // M
    double layer_height;
    bool clockwise; // the direction in which the path runs along M
};
// Of the path `built` of `loops`, as build() took them. Nothing: it has no such end.
std::optional<InsideEnd> inside_end(const Built &built, const std::vector<LoopLine> &loops, double layer_height);

// The seam of the layer above, one point of its outer line (`loops`: of the thin wall, innermost first): the middle of
// its start lies on the middle of the end below (JoinedPath::Inside::StartPlace). The plan's wall coordinate 0 is there,
// where the link onto the outer line ends. Nothing: the outer line is shorter than the link.
std::optional<Vec2d> inside_seam(const InsideEnd &below, const std::vector<LoopLine> &loops, const Shape &shape);

// The path of a layer change made in one climbing move, as three pieces of the samples of `built`: a head, up to
// head_to; a body; an end, from end_from on. With `below` set the head is the climbing one, B to P': it starts at the
// last point of the layer below cut at its B, comes over from that layer's M to its own up to the start S, lays that
// layer's end together with its own start, climbs half a layer from S to T (JoinedPath::inside_at()) and is marked
// Sample::climb where it rises. With `cut` the end is left to the layer above. steepest_rise and steepest_climb are
// those of the path put together. Nothing: `built` has no such pieces, the start does not lie on the end below, or the
// two run in different directions.
std::optional<Built> join_inside(
    const Built &built, const std::vector<LoopLine> &loops, const Shape &shape, const InsideEnd *below, bool cut
);

// One element per stretch of one loop, width, height and overhang, with the attributes of that loop. The first point
// of an element repeats the last point of the previous one.
// With `limits`, an element also ends where what limits its speed changes, and (*limits)[i] is that of
// element i. `thread_flow`: the least flow of a segment, as a share of that of its element (Tuning::thread_flow).
SmoothPath to_smooth_path(
    const std::vector<Sample> &samples, const std::vector<LoopLine> &loops, double layer_height,
    std::vector<Limit> *limits = nullptr, double thread_flow = MinFlowFraction
);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteGeometry_hpp_

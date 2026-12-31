#ifndef libslic3r_RouteDefaults_hpp_
#define libslic3r_RouteDefaults_hpp_

// All numbers of the continuous routes. The D numbers are those of the "Defaults" table of
// docs/superpowers/plans/2026-12-24-continuous-routes-plan.md. A print result changes one line here. A constant
// which is the default of a setting changes that default only: a saved preset or project keeps its own value.

#include <limits>

#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

// D2, mm: the link length of the prototype rings (--link-length).
constexpr double DefaultLinkLength = 5.;
// D2, percent of the link: the overlap of the prototype rings (--overlap 75).
constexpr double DefaultOverlapPercent = 75.;
// D3, mm: the owner feels that 5 mm is long (2026-12-24); print P1 decides.
constexpr double DefaultRampLength = 3.;
// STEP-38, mm: the shortest ramp of a Half height that is accepted.
constexpr double MinRampLength = 1.;
// The flow at joints (audits 2026-12-27-044 and -047). Where the plastic lands a little ahead of the nozzle, or a bead is
// a little narrow, a hairline gap stays beside a link and behind a ramp, and the surplus bulges out of the far face,
// though the total is right. Chosen with bead models on straight walls, not printed yet. It acts on what lies beside a
// laid bead: the parallel links, the links onto and off the external of a Half height, the end beads, the ramp and its
// fade. Not on links which cross.
// Such a link moves sideways later than its plastic changes over, at its middle by this many line spacings of path: the
// link onto the external, the step off it and the end bead ...
constexpr double JointPlaceLag{0.5};
// ... the parallel links between internals, and the one link onto the external of a hole, of which more would open a
// gap on wide lines ...
constexpr double JointParallelLag{0.4};
constexpr double JointHoleLag{0.25};
// ... but at most by this share of the link, so that its place still moves forwards.
constexpr double JointMaxPlaceLag{0.2};
// The fade over the ramp of a Half height ends this many spacings of the external past the end of the ramp.
constexpr double JointFadeLag{0.8};
// Extra plastic, as a share: on these links, the end beads, the ramp, its fade and where the ramp's lap passes over the
// low link ...
constexpr double JointReserve{0.02};
// ... on the flat of the external just behind a ramp shorter than JointShortRamp mm, over MinRampBlock ...
constexpr double JointBehindRampReserve{0.02};
constexpr double JointShortRamp{3.};
// ... and on the upper half which passes over the start bead, with a short or steep link: one whose length times
// DefaultSigmoidSteepness / steepness is below JointShortTransition mm. Elsewhere the lines are full without the two,
// and walls with many small routes would pass a normal print by more than 0.5 % of a layer.
// A short start has no start bead: the lower link which leaves its first loop, and the upper half over it, take this.
constexpr double JointOverStartReserve{0.02};
constexpr double JointShortTransition{4.5};
// Where the path ends on the line onto which it steps off the external (a wall of two lines, Half height + half loops),
// nothing comes back beside that step but the end bead, and the line stays thinner there: the step off lags by less and
// the end bead by more. With a short or steep link the external beside all of the step has more plastic too, and in a
// wall of two lines the step off itself has.
constexpr double JointLastStepLag{0.4};
constexpr double JointLastStepBeadLag{1.};
constexpr double JointLastStepReserve{0.05};
constexpr double JointLastStepBehindReserve{0.03};
// mm: a route with shorter links is built without any of this. On them it would push a face further out, or leave a
// line less full, than without it. The shares and lags at 0 (JointMaxPlaceLag aside) build any route without it.
constexpr double JointRuleMinLink{3.};
// The join at the infill start: a start of the infill is beside a wall if it is at most this many spacings of the
// wall's innermost line from it. A judgement: further off the nozzle travels there.
constexpr double JoinReach{1.5};
// mm: how finely the stretch of the outer line which the joints of a seam take is looked at for paint.
constexpr double BlockedStep{0.4};
// STEP-06: the lower link which leaves the first loop of a short start has no narrowed bead beside it: its path goes
// across this share of JointPlaceLag late. Found with the bead model of the short start: with 0 or with all of it a
// line is below 99 % there.
constexpr double LoneLinkLag{0.5};
// STEP-07, mm: a path takes the short form where that starts at least this much nearer to the nozzle.
constexpr double ShortGain{0.1};
// 'Join layers' of Arachne 3D: a climb from the infill which turns by more than this many degrees within this length of
// path lies across a corner, which the bead model does not judge. The report counts them; nothing else acts on it.
constexpr double ClimbCorner{40.};
constexpr double ClimbCornerWithin{0.5};
// Where the seam goes where the nozzle arrives ('Continuous route: seam on layers without infill'): it is moved for
// the travel only, not for less than this, mm.
constexpr double JoinGain{1.};
// 'Same as the layer below' (SeamBelow), mm: a wall is that of the layer below only where its line passes this near
// to the seam below, else it is a new wall (default of a fine tuning setting); and the places along a line are
// searched in steps of this length.
constexpr double HoldReach{5.};
constexpr double HoldStep{1.};
// A held seam further than this from where the layer below has it is told as not the same, mm.
constexpr double HoldWarnDistance{1.};
// Held places of a layer which differ by no more than this are the same: the layer is not planned again for it, mm.
constexpr double HoldSame{0.05};
// The end of a path on a face (audit 2026-12-27-049). Half height ends on the hole's external of a thin wall: its end
// bead narrowed there to a thread of 1 % on the face itself, with the retraction on it. Where an end bead lies on a face,
// it lays no less than this share of the line, up to where the narrowing bead would have FaceEndStop of it left (stopping
// at the share laid took up to 2.8 % of the hole's line, audit 2026-12-27-051), the nozzle goes at most this far (mm)
// outside the middle of the line, and then, without a stop and without plastic, this far (mm) on along the wall and
// gently onto the middle of the line inside, where it retracts.
constexpr double FaceEndFlow{0.05};
constexpr double FaceEndStop{0.01};
constexpr double FaceEndOutside{0.1};
constexpr double FaceEndRetreat{2.5};
// D4, percent: full flow at internal crossings. Awaiting owner; print P3 compares.
constexpr double DefaultCrossingTaperPercent = 0.;
// D5: k of the sigmoid, the default of the prototype's --steepness.
constexpr double DefaultSigmoidSteepness = 12.;
// D5, limits of the setting. Below 6 the sigmoid nears a straight diagonal, whose two ends are kinks
// that the bend limit does not see (1.4 degrees at 6 on a 5 mm link, 2.6 at 4). Above 20 the change of
// perimeter is a jog: the tightest radius is about 1.5 mm on a 5 mm link, and it takes few points.
constexpr double MinSigmoidSteepness = 6.;
constexpr double MaxSigmoidSteepness = 20.;
// D13, mm: longest stretch of the external centre line outside the layer below (judgement, not measured).
constexpr double MaxOverhangLength = 1.;
// The crossing order of a thin wall in Half height (plan 2026-12-27-thin-wall-crossing-order), percent of a full line
// of the hole: the least plastic of a piece at its joint, and the limits of the setting. A proposal, not printed yet.
constexpr double DefaultJointFlowPercent = 15.;
constexpr double LeastJointFlowPercent = 10.;
constexpr double MostJointFlowPercent = 25.;
// The joint of the crossing order (DESIGN-02 and -03 of that plan). mm unless said otherwise. Read off bead models.
// The step from the outer line onto the internal's strip and the step off the hole's line take one link length and this.
constexpr double CrossingStepExtra = 0.33;
constexpr double CrossingBackExtra = 1.23;
// The way down beside the hole's line, for this layer height and flat; in proportion longer for more of either.
constexpr double CrossingDescent = 10.7;
constexpr double CrossingDescentHeight = 0.15;
constexpr double CrossingDescentFlat = 1.;
// The fade of the outer line's second passage starts this late, in spacings of that line.
constexpr double CrossingFadeLag = 0.83;
// The thread of the internal's first piece is this much above the least flow, in full lines of the hole, and grows
// over CrossingThreadGrow mm.
constexpr double CrossingThreadMargin = 0.005;
constexpr double CrossingThreadGrow = 1.5;
// Steepness of the two steps of the first piece: onto the internal's strip, and down to the hole's line.
constexpr double CrossingStepSteepness = 8.;
constexpr double CrossingDescentSteepness = 6.;
// On the step off the hole's line the nozzle's place runs this behind the share of the plastic (JointParallelLag).
constexpr double CrossingBackLag = 0.56;
// Share of extra plastic on the stretches of the joint.
constexpr double CrossingReserve = 0.035;
// mm: the pieces of the first piece of the crossing order where its bead crosses onto the hole's strip, that is where
// its share there changes by more than CrossingShareSlope per mm; the later laps over them are cut at the same places.
constexpr double CrossingFineStep = 0.1;
constexpr double CrossingShareSlope = 0.5;
// mm: how much nearer than the clearance a lowered move of the crossing order may come to the outer line (rounding).
constexpr double CrossingClearanceTolerance = 0.005;
// mm: how far such a move is taken away from the outer line to keep that clearance, the most: as much as the plan lets a
// face bump. The lines of a slice are polylines, Arachne's simplified by up to 0.025 mm each, so two of them lie some
// hundredths of a mm nearer than the perimeters do; 0.021 mm were needed on a test tube, 0.005 mm on a pot.
constexpr double CrossingNudge = 0.04;
// The step in which the start of the step off the hole's line is searched.
constexpr double CrossingSearchStep = 0.05;
// The shortest of the three lines is at least this long, more than a link and the joint.
constexpr double CrossingHoleMargin = 2.;
// STEP-13, percent: how much of the width of an outer line may lie past the layer below, in both Half heights. The
// default, and the value of the other modes, which is the least: the centre line on the edge of the layer below.
constexpr double DefaultMaxOverhangPercent = 75.;
constexpr double MinMaxOverhangPercent = 50.;
// Share of its own speed: an outer line which dynamic overhang speeds slow by less than this is not said to hang
// over. Arachne puts the perimeters of a vertical hole a hair outside the supported distance, about 2 % slower.
constexpr double OverhangSlowdownTolerance = 0.05;
// D24, mm: diameter of the flat of the nozzle, assumed until the owner measures his.
constexpr double NozzleFlatDiameter = 1.;
// D24, mm: margin of the distance to finished material (judgement, not measured).
constexpr double ClearanceMargin = 0.1;
// D25, fraction of a full bead: every move inside a route stays an extrusion.
constexpr double MinFlowFraction = 0.01;
// STEP-52, the pick-up of a small loop (RoutePickup). mm: the loop is walked in steps of this length to find
// where it runs beside a line.
constexpr double PickupWalkStep = 0.05;
// Times the mean spacing of the two: the nearest and farthest they are apart there.
constexpr double PickupMinDistance = 0.8;
constexpr double PickupMaxDistance = 1.25;
// Radians: they run parallel to within this.
constexpr double PickupAngle = PI / 9.;
// mm: the stretch beside the line reaches this far past each end of the pick-up, and a pass is clean this far.
constexpr double PickupMargin = 0.1;
// mm: the step with which the pick-up slides along a stretch.
constexpr double PickupSlide = 0.1;
// mm of the line between two pick-ups.
constexpr double PickupGap = 0.5;
// Share of its own section by which that of a clean pass may differ.
constexpr double PickupSectionTolerance = 0.001;
// In spacings along the lines: how far the bead of a crossed step reaches from its position. The step slants at
// about 45 degrees, so this is 1 / sqrt(2), with a little to spare.
constexpr double PickupReach = 0.75;
// Half height, mm on the external: space between two neighbouring crossings, so that they never touch
// (CROSSING_GAP of the prototype).
constexpr double CrossingGap = 0.1;
// Half height, mm: longest segment on the ramp and on its fade. A move has one flow, so a long one lays the
// wrong amount at its ends: in the bead model of audit 020 the upper half beside the ramp is filled to 88 % with
// segments of 1 mm, to 99 % with these.
constexpr double RampStep = 0.2;
// Half height, mm: the first flat segment after the ramp is at least this long, above the 1 mm "short
// segment" limit of the firmware (MIN_BLOCK).
constexpr double MinRampBlock = 1.05;
// Half height, mm: on the ramp, on its fade and in the segment after the ramp a vertex of the loop is left
// out if the line moves by less than this (proposal of the review, not measured). Corners are kept.
constexpr double RampVertexTolerance = 0.02;
// STEP-05, mm: step of the points in links and joints.
constexpr double LinkStep = 0.2;
// mm: no segment in or next to a link is shorter, unless it ends on two corners. G-code positions are
// rounded to 0.001 mm, which bends a segment of a few micrometres by several degrees. And MK4 firmware
// 6.5.1 and later limits the speed at a bend by the length of the next piece when that is under 1 mm
// (a model of its planner, not a measurement), so short pieces would make the head brake.
constexpr double MinLinkStep = 0.15;
// D18, times the mean spacing: the two loops of a link stay this far apart.
constexpr double MinLinkSpacing = 0.5;
constexpr double MaxLinkSpacing = 1.5;
// D18, "the partner point moves continuously": between two points of a link it advances along its loop by
// at most this many times the step, plus this many spacings, and goes back by no more than the latter.
constexpr double MaxPartnerRate = 1.5;
constexpr double MaxPartnerJump = 0.25;
// Radians: a loop that turns by more than this has a corner there.
constexpr double CornerAngle = PI / 6.;
// D27, mm: a turn of a loop by more than CornerAngle within this length is a corner of the model and no
// bend of the route, also when it is rounded in several vertices, as Arachne does. A smooth curve has to
// be tighter than 1 mm to count as one.
constexpr double CornerLength = 0.5;
// D27, mm: the other loops of a wall round a corner of the external with a larger radius, in steps as
// small as those of a smooth curve. A vertex of theirs is part of the corner if the place beside it on
// the external is this close to a corner there.
constexpr double CornerReach = 0.25;
// mm: the curvature of a loop is its turn over this distance on each side.
constexpr double CurvatureWindow = 0.5;
// STEP-04, mm: sampling step of the test whether two loops are neighbours.
constexpr double NeighbourSampleStep = 1.;
// STEP-04, times the mean width: smallest distance between neighbour loops (limit set by the plan).
constexpr double NeighbourMinDistance = 0.5;
// STEP-04, times the mean width: largest distance between neighbour loops, as measured for the seam offset.
constexpr double NeighbourMaxDistance = 1.35;
// STEP-04, times the mean width: largest distance at corners (limit set by the plan).
constexpr double NeighbourMaxCornerDistance = 1.5;

// Half height, STEP-42, mm: how far past the ends of a link two lines have to be beside each other, and the step
// of the points which are looked at there.
constexpr double StepZoneMargin = 1.;
constexpr double StepZoneSample = 0.5;

// STEP-46, mm: a step which does not fit is searched for in steps of this length, and the edge of the place then
// to StepRefine.
constexpr double StepSearch = 0.5;
constexpr double StepRefine = 0.05;
// STEP-46, open question 3a of the plan: where only the step off the external fails, the path stays on the finished
// external, with next to no plastic, for up to this many link lengths (5 mm at the default link) and steps off
// there, before the seam is moved. 0: the seam moves at once.
constexpr double LateStepLinks = 1.;
// mm: the farthest a step of a path may move from its normal place. seam: that onto an outer perimeter, which is
// visible; hidden: one between two inner perimeters.
struct MoveLimits
{
    double seam{std::numeric_limits<double>::infinity()}, hidden{std::numeric_limits<double>::infinity()};
    bool operator==(const MoveLimits &other) const { return seam == other.seam && hidden == other.hidden; }
};

// STEP-49, mm: regions of a layer hold equal lengths of a line within this; the later one, a modifier, wins
// then. A region which holds less than this of the outer lines of a wall does not cover a part of it.
constexpr double RegionLengthTie = 0.1;

// Half height, STEP-47: how a line that is in no path is printed, a short wall and a left-over line alike.
// IfNeeded: a line with a line of a path beside it, which is laid against it, in two halves of half the layer's
// height, one before and one after the paths of its island; any other once, at the full height, after all lowered
// moves of its island. AllInHalves and AllOnce: every such line the one way or the other, for measurements.
enum class UnjoinedLines { IfNeeded, AllInHalves, AllOnce };
constexpr UnjoinedLines UnjoinedLinesPrinted{UnjoinedLines::IfNeeded};

// The climb inside a thin wall (plan 2026-12-30-inside-climb-plan.md, RESULTS-01), mm: the climbing bead lies
// InsideAside beside M's middle, towards the hole, goes there over InsideAsideLength behind B and back over as many
// before P. Where M lies InsideWallMove or further beside M of the layer below, the two are not joined: from 0.05 on a
// move reads as failing in the bead model.
constexpr double InsideAside{0.06}, InsideAsideLength{1.}, InsideWallMove{0.05};

// The fine tuning settings are percent where the numbers above are shares: a share is its percent / 100.
constexpr double DefaultJointExtraFlowPercent = 2.;           // JointReserve, JointBehindRampReserve, JointOverStartReserve
constexpr double DefaultLastStepExtraFlowPercent = 5.;        // JointLastStepReserve
constexpr double DefaultLastStepBehindExtraFlowPercent = 3.;  // JointLastStepBehindReserve
constexpr double DefaultFaceEndFlowPercent = 5.;              // FaceEndFlow
constexpr double DefaultThreadFlowPercent = 1.;               // MinFlowFraction, FaceEndStop
constexpr double DefaultCrossingExtraFlowPercent = 3.5;       // CrossingReserve

// The values of 'Continuous route: fine tuning', as the geometry takes them; percentages as shares.
struct Tuning
{
    double joint_lag{JointPlaceLag}, joint_lag_inner{JointParallelLag}, joint_lag_hole{JointHoleLag},
        fade_lag{JointFadeLag}, joint_extra{JointReserve}, last_step_lag{JointLastStepLag},
        last_step_bead_lag{JointLastStepBeadLag}, last_step_extra{JointLastStepReserve},
        last_step_behind_extra{JointLastStepBehindReserve};
    double face_end_flow{FaceEndFlow}, face_end_outside{FaceEndOutside}, face_end_retreat{FaceEndRetreat},
        thread_flow{MinFlowFraction}, ramp_step{RampStep}, link_step{LinkStep}, flat_after_ramp{MinRampBlock};
    double late_step{LateStepLinks}, max_overhang_length{MaxOverhangLength}, join_reach{JoinReach},
        join_min_gain{JoinGain}, seam_below_reach{HoldReach};
    double crossing_extra{CrossingReserve}, crossing_fade_lag{CrossingFadeLag}, crossing_back_lag{CrossingBackLag},
        crossing_descent{CrossingDescent};
    double inside_aside{InsideAside}, inside_aside_length{InsideAsideLength}, inside_wall_move{InsideWallMove};

    bool operator==(const Tuning &o) const
    {
        return joint_lag == o.joint_lag && joint_lag_inner == o.joint_lag_inner &&
            joint_lag_hole == o.joint_lag_hole && fade_lag == o.fade_lag && joint_extra == o.joint_extra &&
            last_step_lag == o.last_step_lag && last_step_bead_lag == o.last_step_bead_lag &&
            last_step_extra == o.last_step_extra && last_step_behind_extra == o.last_step_behind_extra &&
            face_end_flow == o.face_end_flow && face_end_outside == o.face_end_outside &&
            face_end_retreat == o.face_end_retreat && thread_flow == o.thread_flow && ramp_step == o.ramp_step &&
            link_step == o.link_step && flat_after_ramp == o.flat_after_ramp && late_step == o.late_step &&
            max_overhang_length == o.max_overhang_length && join_reach == o.join_reach &&
            join_min_gain == o.join_min_gain && seam_below_reach == o.seam_below_reach &&
            crossing_extra == o.crossing_extra &&
            crossing_fade_lag == o.crossing_fade_lag && crossing_back_lag == o.crossing_back_lag &&
            crossing_descent == o.crossing_descent && inside_aside == o.inside_aside &&
            inside_aside_length == o.inside_aside_length && inside_wall_move == o.inside_wall_move;
    }
    bool operator!=(const Tuning &o) const { return !(*this == o); }
};

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteDefaults_hpp_

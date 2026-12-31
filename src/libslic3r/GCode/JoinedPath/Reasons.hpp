#ifndef slic3r_GCode_JoinedPath_Reasons_hpp_
#define slic3r_GCode_JoinedPath_Reasons_hpp_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

// Why the bead ends: one list for both features (Arachne 3D and Arachne3D2), for the export and for the count of stops
// of the tests (tests/fff_print/path_account.hpp). The word is written in files, the text in reports.

#define JOINED_PATH_REASONS(X)                                                        \
    /* walls */                                                                       \
    X(OneLineBesideTop, "walls: one line beside a top surface")                       \
    X(LaidOnce, "walls: line laid once")                                              \
    X(OverAir, "walls: over air")                                                     \
    X(WallMoved, "walls: wall moved")                                                 \
    X(NoInner, "walls: no unbroken I2 from P to Q")                                   \
    X(PQClose, "walls: P and Q closer than one join")                                 \
    X(StartsAtHole, "walls: layer starts at a hole")                                  \
    X(HalfTooThin, "walls: half a layer is thinner than the lowest layer")            \
    /* holes */                                                                       \
    X(HoleNotReached, "holes: not reached")                                           \
    X(HoleGrazed, "holes: passed too near")                                           \
    X(HoleSmall, "holes: too small")                                                  \
    X(HoleNoRamp, "holes: no room for the ramp")                                      \
    X(HoleSolid, "holes: solid layer")                                                \
    /* infill */                                                                      \
    X(SparsePiece, "infill: sparse piece")                                            \
    X(SolidPiece, "infill: bottom or inner solid piece")                              \
    X(TopLine, "infill: line of a top layer")                                         \
    X(Monotonic, "infill: start fixed by a monotonic pattern")                        \
    X(InfillAway, "infill: ends away from the wall above")                            \
    /* layer */                                                                       \
    X(Island, "layer: island")                                                        \
    X(Support, "layer: support")                                                      \
    X(Skirt, "layer: skirt")                                                          \
    X(Brim, "layer: brim")                                                            \
    X(Ironing, "layer: ironing")                                                      \
    X(GapFill, "layer: gap fill")                                                     \
    X(RangeBorder, "layer: range border")                                             \
    X(HeightChange, "layer: layer height changes")                                    \
    X(UnequalFloors, "layer: two unequal floors")                                     \
    X(FirstOrLast, "layer: first or last layer")                                      \
    X(CustomGcode, "layer: colour change, pause or custom G-code")                    \
    /* join */                                                                        \
    X(RuledOut, "join: ruled out")                                                    \
    X(Breaks, "join: breaks a limit")                                                 \
    X(Open, "join: open")                                                             \
    /* a lowered move */                                                              \
    X(LowNear, "walls: a lowered start beside something finished")                    \
    /* Arachne3D2 */                                                                  \
    X(LinkTooLong, "link: longer than the longest")                                   \
    X(LinkDoesNotFit, "link: does not fit")                                           \
    X(OddEnds, "graph: odd number of line ends")                                      \
    X(OrderRule, "order: a rule keeps it")                                            \
    X(NoResultForJoin, "join: no result for it")                                      \
    X(ShortLoop, "join: loop too short for its stretch")                              \
    X(PaintedSeam, "join: the seam paint")                                            \
    X(SeamLimit, "join: the seam move limit")                                         \
    X(ThinFlow, "join: below the minimum joint flow")                                 \
    X(OtherStart, "join: the next layer starts elsewhere")                            \
    X(OtherPart, "layer: another part which does not touch")                          \
    X(PlateTurn, "plate: turn to another object")                                     \
    X(OtherFirst, "order: something else comes first")                                \
    X(RowVisitedAgain, "walls: a row visited again")                                  \
    X(CrossingNotUsed, "infill: a crossing not used")                                 \
    X(Branch, "walls: a branch which no path takes")                                  \
    X(HoleRefused, "holes: refused")                                                  \
    X(OneWayLines, "order: lines printed in one direction")                           \
    X(Bridge, "order: a bridge in its direction")                                     \
    /* the export */                                                                  \
    X(AsToday, "order: as the normal print has it")                                   \
    X(NotOneLine, "walls: not one closed line and nothing else")                      \
    X(ClimbTooShort, "join: the climb length is too short")                           \
    X(NoLowStart, "walls: no lower pass to climb onto")                               \
    X(NoInfillBelow, "infill: none below to climb from")                              \
    X(TemperatureWait, "layer: a temperature which is waited for")                    \
    /* Arachne3D2: thin walls left to the normal print, and what is tied to one */     \
    X(ThinWallLeft, "thin wall left to Half height")                                  \
    X(BesideThinWall, "beside a thin wall left to Half height")                       \
    X(Other, "other")

namespace Slic3r::GCode::JoinedPath {

enum class Reason {
#define JOINED_PATH_ENUM(word, text) word,
    JOINED_PATH_REASONS(JOINED_PATH_ENUM)
#undef JOINED_PATH_ENUM
};

struct ReasonName
{
    Reason reason;
    const char *word;
    const char *text;
};

inline const std::vector<ReasonName> &reasons()
{
    static const std::vector<ReasonName> all{
#define JOINED_PATH_NAME(word, text) {Reason::word, #word, text},
        JOINED_PATH_REASONS(JOINED_PATH_NAME)
#undef JOINED_PATH_NAME
    };
    return all;
}

inline const char *name_of(const Reason reason) { return reasons()[std::size_t(reason)].text; }
inline const char *word_of(const Reason reason) { return reasons()[std::size_t(reason)].word; }

inline std::optional<Reason> reason_of(const std::string &word)
{
    for (const ReasonName &one : reasons())
        if (word == one.word)
            return one.reason;
    return std::nullopt;
}

} // namespace Slic3r::GCode::JoinedPath

#endif // slic3r_GCode_JoinedPath_Reasons_hpp_

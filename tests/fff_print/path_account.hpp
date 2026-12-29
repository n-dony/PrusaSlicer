// The one count of stops, retractions and travel (plan Arachne3D2, SH-01): for the order of Arachne 3D, the walk of
// Arachne3D2 on paper, and today's G-code.
//
// Stop: the bead ends and the next one begins elsewhere, or at the same place after a break.
// Retraction: filament is taken back. For a planned order: a stop at least retract_before_travel away, or any layer
//     change without a join where retract_layer_change is on (the filament's value first).
// Travel: mm without extrusion, wipes apart, arcs followed.
// The first layer is left out: what is counted begins with the way into the second layer.
#ifndef slic3r_test_path_account_hpp_
#define slic3r_test_path_account_hpp_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <istream>
#include <map>
#include <ostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "libslic3r/Point.hpp"

namespace RouteTest::Account {

// ---- Why the bead ends: one list for both features. The word is written in files, the text in reports.

#define PATH_ACCOUNT_REASONS(X)                                                       \
    /* walls */                                                                       \
    X(OneLineBesideTop, "walls: one line beside a top surface")                       \
    X(LaidOnce, "walls: line laid once")                                              \
    X(OverAir, "walls: over air")                                                     \
    X(WallMoved, "walls: wall moved")                                                 \
    X(NoInner, "walls: no unbroken I2 from P to Q")                                   \
    X(PQClose, "walls: P and Q closer than one join")                                 \
    X(StartsAtHole, "walls: layer starts at a hole")                                  \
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
    X(OtherPart, "layer: another part which does not touch")                          \
    X(PlateTurn, "plate: turn to another object")                                     \
    X(OtherFirst, "order: something else comes first")                                \
    X(RowVisitedAgain, "walls: a row visited again")                                  \
    X(CrossingNotUsed, "infill: a crossing not used")                                 \
    X(Branch, "walls: a branch which no path takes")                                  \
    X(HoleRefused, "holes: refused")                                                  \
    X(OneWayLines, "order: lines printed in one direction")                           \
    X(Bridge, "order: a bridge in its direction")                                     \
    X(Other, "other")

enum class Reason {
#define PATH_ACCOUNT_ENUM(word, text) word,
    PATH_ACCOUNT_REASONS(PATH_ACCOUNT_ENUM)
#undef PATH_ACCOUNT_ENUM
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
#define PATH_ACCOUNT_NAME(word, text) {Reason::word, #word, text},
        PATH_ACCOUNT_REASONS(PATH_ACCOUNT_NAME)
#undef PATH_ACCOUNT_NAME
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

// ---- A planned order, from where its beads begin and end alone.

// One line of a planned order, in the order of printing. Layers are counted from 1, the first layer. It goes on from
// the one before by a join, else the bead ends between the two, for the reason given.
struct Bead
{
    int layer{2};
    double height{0.};                      // mm, print height
    int part{0}, copy{0};
    Slic3r::Vec2d from{0., 0.}, to{0., 0.}; // mm
    std::string join{};                     // the case which leads into it, empty where the bead ends before it
    std::optional<Reason> why{};            // why it ends
    std::string detail{};                   // in a report, in brackets after the reason
};

struct Rules
{
    double retract_from{1.5}; // mm, retract_before_travel
    bool layer_change{true};  // retract_layer_change
};

inline bool retracts(const double way, const bool layer_change, const Rules &rules)
{
    return way >= rules.retract_from || (layer_change && rules.layer_change);
}

// The rule above is simpler than the slicer's needs_retraction: it holds only where these settings are off. The first
// which is on, else nothing. A filament's own value of wipe comes first.
inline std::optional<std::string> rule_refused(const std::map<std::string, std::string> &settings)
{
    for (const char *key : {"only_retract_when_crossing_perimeters", "avoid_crossing_perimeters", "wipe"}) {
        auto found{settings.find(key)};
        const auto own{settings.find(std::string{"filament_"} + key)};
        if (own != settings.end() && own->second.find("nil") == std::string::npos)
            found = own;
        if (found != settings.end() && found->second.find_first_not_of("0,; ") != std::string::npos)
            return std::string{key};
    }
    return std::nullopt;
}

// The settings written at the end of a G-code file.
inline std::map<std::string, std::string> settings_in(std::istream &in)
{
    std::map<std::string, std::string> result;
    std::string line;
    bool inside{false};
    while (std::getline(in, line)) {
        if (line.rfind("; prusaslicer_config = begin", 0) == 0)
            inside = true;
        else if (line.rfind("; prusaslicer_config = end", 0) == 0)
            break;
        else if (inside && line.rfind("; ", 0) == 0) {
            const std::size_t at{line.find(" = ")};
            if (at != std::string::npos)
                result[line.substr(2, at - 2)] = line.substr(at + 3);
        }
    }
    return result;
}

struct Stop
{
    std::size_t bead{0}; // the one it leads to
    double way{0.};      // mm from the end of the bead before it
    bool retraction{false};
};

// The stops of a list: every line which no join leads into. A stop belongs to the layer of the line it leads to.
inline std::vector<Stop> stops_of(const std::vector<Bead> &beads, const Rules &rules)
{
    std::vector<Stop> result;
    for (std::size_t i = 1; i < beads.size(); ++i) {
        if (beads[i].layer < 2 || !beads[i].join.empty())
            continue;
        const double way{(beads[i].from - beads[i - 1].to).norm()};
        result.push_back({i, way, retracts(way, beads[i].layer != beads[i - 1].layer, rules)});
    }
    return result;
}

struct Count
{
    std::size_t stops{0}, retractions{0};
    double travel{0.}; // mm
};

inline Count count_of(const std::vector<Bead> &beads, const Rules &rules)
{
    Count result;
    for (const Stop &stop : stops_of(beads, rules)) {
        ++result.stops;
        result.retractions += stop.retraction;
        result.travel += stop.way;
    }
    return result;
}

// A list in a plain file, one line of print per line: "layer height part copy x0 y0 x1 y1 how [detail]", `how` being
// "join:<case>", the word of a reason, or "-". Lines which start with '#' are comments.
inline void write_beads(std::ostream &out, const std::vector<Bead> &beads)
{
    out << "# layer height part copy x0 y0 x1 y1 join:case|reason [detail]\n" << std::setprecision(10);
    for (const Bead &bead : beads) {
        out << bead.layer << ' ' << bead.height << ' ' << bead.part << ' ' << bead.copy << ' ' << bead.from.x() << ' '
            << bead.from.y() << ' ' << bead.to.x() << ' ' << bead.to.y() << ' ';
        if (!bead.join.empty()) {
            std::string id{bead.join};
            std::replace(id.begin(), id.end(), ' ', '_');
            out << "join:" << id;
        } else
            out << (bead.why ? word_of(*bead.why) : "-");
        if (!bead.detail.empty())
            out << ' ' << bead.detail;
        out << '\n';
    }
}

inline std::vector<Bead> read_beads(std::istream &in)
{
    std::vector<Bead> result;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line.front() == '#')
            continue;
        std::istringstream words{line};
        Bead bead;
        std::string how;
        if (!(words >> bead.layer >> bead.height >> bead.part >> bead.copy >> bead.from.x() >> bead.from.y() >>
                bead.to.x() >> bead.to.y() >> how))
            throw std::runtime_error("not a line of a path: " + line);
        if (how.rfind("join:", 0) == 0) {
            bead.join = how.substr(5);
            std::replace(bead.join.begin(), bead.join.end(), '_', ' ');
        } else if (how != "-") {
            bead.why = reason_of(how);
            if (!bead.why)
                throw std::runtime_error("unknown reason: " + line);
        }
        std::getline(words >> std::ws, bead.detail);
        result.push_back(std::move(bead));
    }
    return result;
}

// ---- A G-code file, from its second layer on.

struct Today
{
    std::size_t stops{0};
    std::size_t retractions{0};  // as the file has them
    std::size_t by_rule{0};      // of the stops, those a planned order with the same ends would be counted with
    double travel{0.};           // mm
};

inline Today today_of(std::istream &in, const Rules &rules = {})
{
    Today result;
    bool relative_e{false};
    double x{0.}, y{0.}, e{0.};
    int layers{0};
    bool retracted{false};
    bool broken{false};               // since the last extrusion
    double end_x{0.}, end_y{0.};      // of the last extrusion
    int end_layer{0};                 // and its layer
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(";LAYER_CHANGE", 0) == 0)
            ++layers;
        if (line.rfind("M83", 0) == 0)
            relative_e = true;
        if (line.rfind("M82", 0) == 0)
            relative_e = false;
        if (line.rfind("G92", 0) == 0) {
            const std::size_t at{line.find(" E")};
            if (at != std::string::npos)
                e = std::stod(line.substr(at + 2));
            continue;
        }
        if (line.rfind("G10", 0) == 0 && (line.size() == 3 || line[3] == ' ')) { // retraction by the firmware
            if (layers >= 2 && !retracted)
                ++result.retractions, retracted = true;
            broken = true;
            continue;
        }
        const bool arc{line.rfind("G2 ", 0) == 0 || line.rfind("G3 ", 0) == 0};
        if (!arc && line.rfind("G0 ", 0) != 0 && line.rfind("G1 ", 0) != 0)
            continue;
        const std::string code{line.substr(0, line.find(';'))};
        double new_x{x}, new_y{y}, extruded{0.};
        double to_centre_x{0.}, to_centre_y{0.}; // of an arc, from its start
        bool moves{false}, lifts{false}, has_e{false};
        std::istringstream words{code.substr(3)};
        std::string word;
        while (words >> word) {
            if (word.size() < 2)
                continue;
            const double value{std::atof(word.c_str() + 1)};
            if (word[0] == 'X')
                new_x = value, moves = true;
            else if (word[0] == 'Y')
                new_y = value, moves = true;
            else if (word[0] == 'Z')
                lifts = true;
            else if (arc && word[0] == 'I')
                to_centre_x = value, moves = true;
            else if (arc && word[0] == 'J')
                to_centre_y = value, moves = true;
            else if (word[0] == 'E') {
                has_e = true;
                extruded = relative_e ? value : value - e;
                e = relative_e ? e + value : value;
            }
        }
        if (has_e && extruded < 0.) {
            broken = true;
            if (layers >= 2 && !retracted)
                ++result.retractions, retracted = true;
        }
        if (!has_e && lifts)
            broken = true;
        // Travel proper: a wipe moves too, and takes filament back as it goes.
        if (moves && !has_e) {
            double length{std::hypot(new_x - x, new_y - y)};
            if (arc) {
                const double centre_x{x + to_centre_x}, centre_y{y + to_centre_y};
                const double from{std::atan2(y - centre_y, x - centre_x)};
                const double to{std::atan2(new_y - centre_y, new_x - centre_x)};
                double turn{line[1] == '2' ? from - to : to - from};
                while (turn <= 0.)
                    turn += 2. * M_PI;
                length = turn * std::hypot(to_centre_x, to_centre_y);
            }
            if (length > 1e-6)
                broken = true;
            if (layers >= 2)
                result.travel += length;
        }
        if (has_e && extruded > 0.) {
            if (layers >= 2)
                retracted = false;
            if (moves) {
                if (broken && layers >= 2 && end_layer > 0) {
                    ++result.stops;
                    result.by_rule += retracts(std::hypot(x - end_x, y - end_y), layers != end_layer, rules);
                }
                broken = false;
                end_x = new_x, end_y = new_y, end_layer = layers;
            }
        }
        x = new_x, y = new_y;
    }
    return result;
}

inline Today today_of(const std::string &file, const Rules &rules = {})
{
    std::ifstream in{file};
    if (!in)
        throw std::runtime_error("cannot read " + file);
    return today_of(in, rules);
}

} // namespace RouteTest::Account

#endif // slic3r_test_path_account_hpp_

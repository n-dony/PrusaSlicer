#include "Joins.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <memory>
#include <tuple>
#include <variant>

#include "libslic3r/Arachne3D/Selection.hpp"
#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/JoinedPath/JoinShape.hpp"
#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/GCode/TemperatureSettings.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::GCode::PrintOrder3D {

using JoinedPath::Reason;

namespace {

// The one closed line which is all a layer holds, with its region.
struct Line1
{
    const ExtrusionLoop *line{nullptr};
    const LayerRegion *region{nullptr};
    Reason why{Reason::NotOneLine}; // where there is none
};

// The lines of the walls of a layer, its collections opened.
void collect(const ExtrusionEntityCollection &of, std::vector<const ExtrusionEntity *> &into)
{
    for (const ExtrusionEntity *entity : of.entities) {
        if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
            collect(*collection, into);
        } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(entity)}; !path || !path->polyline.empty()) {
            into.push_back(entity);
        }
    }
}

Line1 one_line(const Layer &layer)
{
    Line1 result;
    std::vector<const ExtrusionEntity *> lines;
    bool fills{false};
    for (const LayerRegion *region : layer.regions()) {
        const std::size_t before{lines.size()};
        collect(region->perimeters(), lines);
        if (lines.size() > before && result.region == nullptr) {
            result.region = region;
        }
        fills = fills || !region->fills().empty() || !region->thin_fills().empty() ||
            !region->external_sub_passes().empty();
    }
    std::size_t parts{0};
    for (const LayerSlice &slice : layer.lslices_ex) {
        parts += slice.islands.size();
    }
    if (parts > 1) {
        result.why = Reason::OtherPart;
        return result;
    }
    if (fills || parts != 1 || lines.size() != 1) {
        return result;
    }
    const auto *loop{dynamic_cast<const ExtrusionLoop *>(lines.front())};
    if (loop == nullptr) {
        return result;
    }
    for (const ExtrusionPath &path : loop->paths) {
        // Bridge flow is round and as high as the nozzle is wide: such a stretch hangs in the air.
        if (path.role().is_bridge() || std::abs(path.height() - layer.height) > EPSILON) {
            result.why = Reason::OverAir;
            return result;
        }
        if (!path.role().is_perimeter() || path.attributes().pass_index.has_value()) {
            return result;
        }
    }
    result.line = loop;
    return result;
}

// Whether one of `planners` orders a line of the walls of this layer.
bool orders_a_line(const JoinedPath::Planners &planners, const Layer &layer)
{
    if (planners.list.empty()) {
        return false;
    }
    std::vector<const ExtrusionEntity *> lines;
    for (const LayerRegion *region : layer.regions()) {
        collect(region->perimeters(), lines);
    }
    return std::any_of(lines.begin(), lines.end(),
        [&planners](const ExtrusionEntity *line) { return planners.orders(line); });
}

// The entities of a collection, the collections in it and their lines.
void add_all(const ExtrusionEntityCollection &of, std::unordered_set<const ExtrusionEntity *> &into)
{
    for (const ExtrusionEntity *entity : of.entities) {
        into.insert(entity);
        if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
            add_all(*collection, into);
        }
    }
}

// Whether a layer has foundation passes of a two pass bridge, which are printed before everything else of it.
bool has_foundation_pass(const Layer &layer)
{
    const auto foundation = [](const ExtrusionEntityCollection &of) {
        const ExtrusionEntityCollection flat{of.flatten()};
        return std::any_of(flat.entities.begin(), flat.entities.end(), [](const ExtrusionEntity *entity) {
            const auto *path{dynamic_cast<const ExtrusionPath *>(entity)};
            return path != nullptr && path->attributes().pass_index == std::optional<uint16_t>{0};
        });
    };
    return std::any_of(layer.regions().begin(), layer.regions().end(), [&foundation](const LayerRegion *region) {
        return foundation(region->perimeters()) || foundation(region->fills());
    });
}

// Whether a region of this layer asks for a lower pass, onto which a path can climb.
bool has_lower_pass(const Layer &layer)
{
    return std::any_of(layer.regions().begin(), layer.regions().end(), [](const LayerRegion *region) {
        return (!region->slices().empty() || !region->perimeters().empty()) &&
            prints_half_heights(region->region().config().continuous_route.value);
    });
}

// Whether the option is on for a wall of this layer.
bool asks(const Layer &layer)
{
    const PrintObject &object{*layer.object()};
    return std::any_of(layer.regions().begin(), layer.regions().end(), [&object](const LayerRegion *region) {
        return !region->perimeters().empty() && Arachne3D::acts(object, region->region().config()) &&
            region->region().config().arachne_3d_join_layers.value;
    });
}

// The farthest any point of one closed line lies from the other line, scaled.
double farthest(const Points &from, const Points &to)
{
    double result{0.};
    const std::size_t count{to.size() - 1};
    // Each search starts at the segment which ended the last one: the two lines mostly run side by side.
    std::size_t at{0};
    for (const Point &point : from) {
        double nearest{std::numeric_limits<double>::max()};
        const std::size_t first{at};
        for (std::size_t i = 0; i < count && nearest > result; ++i) {
            const std::size_t segment{(first + i) % count};
            const double distance{line_alg::distance_to_squared(Line{to[segment], to[segment + 1]}, point)};
            if (distance < nearest) {
                nearest = distance;
                at = segment;
            }
        }
        result = std::max(result, nearest);
    }
    return std::sqrt(result);
}

// A stop which is known without a path; of OtherFirst also what comes first.
struct Known
{
    Reason why;
    ComesFirst first{ComesFirst::LineApart};
};

// Skirt, brim, support, a wipe tower, another object or another copy: what is printed after the lines of `lower` and
// before those of `upper`, of `object`, if anything.
std::optional<Known> comes_first(const Print &print, const PrintObject &object, const std::size_t upper_index,
    const Layer &lower, const Layer &upper)
{
    if (print.has_wipe_tower() || print.extruders().size() > 1) {
        return Known{Reason::OtherFirst, ComesFirst::Extruders};
    }
    for (const SupportLayer *support : object.support_layers()) {
        if (support->print_z > lower.print_z + EPSILON && support->print_z < upper.print_z + EPSILON &&
            !support->support_fills.empty()) {
            return Known{Reason::Support};
        }
    }
    // The skirt is printed on the first layers, before the objects.
    if (print.has_skirt() && (print.has_infinite_skirt() || upper_index < std::size_t(print.config().skirt_height.value))) {
        return Known{Reason::Skirt};
    }
    // Objects printed one after the other have their layer to themselves.
    if (print.config().complete_objects) {
        return std::nullopt;
    }
    if (object.instances().size() > 1) {
        return Known{Reason::OtherFirst, ComesFirst::Copies};
    }
    const auto at_these_heights = [&](const Layer &other) {
        return other.print_z > lower.print_z - EPSILON && other.print_z < upper.print_z + EPSILON;
    };
    for (const PrintObject *other : print.objects()) {
        if (other == &object) {
            continue;
        }
        for (const Layer *layer : other->layers()) {
            if (at_these_heights(*layer)) {
                return Known{Reason::OtherFirst, ComesFirst::OtherObject};
            }
        }
        for (const SupportLayer *layer : other->support_layers()) {
            if (at_these_heights(*layer)) {
                return Known{Reason::OtherFirst, ComesFirst::OtherObject};
            }
        }
    }
    return std::nullopt;
}

// Why there is nothing to climb from in the layer `lower`: no infill, which is printed after its walls, or ironing,
// which comes after it.
std::optional<Reason> nothing_to_climb_from(const Print &print, const Layer &lower)
{
    bool infill{false}, ironed{false};
    for (const LayerRegion *region : lower.regions()) {
        const ExtrusionEntityCollection fills{region->fills().flatten()};
        infill = infill || !fills.entities.empty();
        ironed = ironed || std::any_of(fills.entities.begin(), fills.entities.end(),
            [](const ExtrusionEntity *fill) { return fill->role() == ExtrusionRole::Ironing; });
    }
    if (!infill) {
        return Reason::NoInfillBelow;
    }
    if (ironed) {
        return Reason::Ironing;
    }
    // The walls come first on the layer below, and the climb follows its infill.
    return print.config().infill_first ? std::optional<Reason>{Reason::OtherFirst} : std::nullopt;
}

// Whether the printer would wait for a temperature where a climb starts. The nozzle stands at the offset of the infill
// printed last, and the wall which climbs asks for its own. Which of the infills is last and which of the inner walls
// climbs is known at the export only: any of the two which differ.
bool waits_at_climb(const Layer &lower, const Layer &upper, const std::size_t index, const bool topmost)
{
    const GCode::TemperatureSettings below{GCode::TemperatureSettings::from_config(lower.object_config())};
    const GCode::TemperatureSettings here{GCode::TemperatureSettings::from_config(upper.object_config())};
    if (!here.enabled || !here.wait) {
        return false;
    }
    // By their place in TemperatureSettings::offset_keys.
    const auto offset_of = [&below](const ExtrusionRole role) {
        const std::size_t key{role == ExtrusionRole::InternalInfill ? std::size_t{4} :
            role == ExtrusionRole::TopSolidInfill                   ? std::size_t{6} :
            role == ExtrusionRole::BridgeInfill                     ? std::size_t{9} :
            role == ExtrusionRole::GapFill                          ? std::size_t{11} :
                                                                      std::size_t{5}};
        return below.offsets[key];
    };
    std::set<int> stands;
    // The first layer of an object takes no offsets.
    if (index == 1) {
        stands.insert(0);
    } else {
        for (const LayerRegion *region : lower.regions()) {
            const ExtrusionEntityCollection fills{region->fills().flatten()};
            for (const ExtrusionEntity *fill : fills.entities) {
                stands.insert(offset_of(fill->role()));
            }
        }
    }
    const bool skipped{topmost && here.layers == TemperatureOffsetLayers::SkipTopmost};
    // The first and the second internal wall and the further ones.
    for (const std::size_t key : {1, 2, 3}) {
        const int asked{skipped ? 0 : here.offsets[key]};
        if (std::any_of(stands.begin(), stands.end(), [asked](const int offset) { return offset != asked; })) {
            return true;
        }
    }
    return false;
}

// The first region of the layer with walls whose settings could have the layer change inside a thin wall, or, with
// `chosen`, have the method chosen. Nullptr: none.
const LayerRegion *chain_region(const Layer &layer, const bool chosen)
{
    const PrintObject &object{*layer.object()};
    for (const LayerRegion *region : layer.regions()) {
        if (region->perimeters().empty()) {
            continue;
        }
        const Routes::WallChoice choice{Routes::choice_from(region->region().config())};
        if (chosen ? Routes::chains(object, choice) : Routes::could_chain(object, choice)) {
            return region;
        }
    }
    return nullptr;
}

// Whether the method of the layer change inside a thin wall is chosen for a wall of this layer, and whether it could
// be.
bool inside_chosen(const Layer &layer) { return chain_region(layer, true) != nullptr; }
bool inside_possible(const Layer &layer) { return chain_region(layer, false) != nullptr; }

bool has_fills(const Layer &layer)
{
    return std::any_of(layer.regions().begin(), layer.regions().end(),
        [](const LayerRegion *region) { return !region->fills().flatten().entities.empty(); });
}

std::size_t parts_of(const Layer &layer)
{
    std::size_t parts{0};
    for (const LayerSlice &slice : layer.lslices_ex) {
        parts += slice.islands.size();
    }
    return parts;
}

// The hidden middle line of a thin wall of a layer: the longest closed line of its walls which is no outer perimeter.
// Nullptr: it has none.
const ExtrusionLoop *middle_line(const Layer &layer)
{
    std::vector<const ExtrusionEntity *> lines;
    for (const LayerRegion *region : layer.regions()) {
        collect(region->perimeters(), lines);
    }
    const ExtrusionLoop *result{nullptr};
    for (const ExtrusionEntity *line : lines) {
        const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
        if (loop != nullptr && !loop->role().is_external_perimeter() &&
            (result == nullptr || loop->length() > result->length())) {
            result = loop;
        }
    }
    return result;
}

// Whether a stretch of the walls of a layer hangs in the air: bridge flow is round and as high as the nozzle is wide.
bool wall_in_air(const Layer &layer)
{
    std::vector<const ExtrusionEntity *> lines;
    for (const LayerRegion *region : layer.regions()) {
        collect(region->perimeters(), lines);
    }
    return std::any_of(lines.begin(), lines.end(), [&layer](const ExtrusionEntity *line) {
        const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
        return loop != nullptr && std::any_of(loop->paths.begin(), loop->paths.end(), [&layer](const ExtrusionPath &path) {
            return path.role().is_bridge() || std::abs(path.height() - layer.height) > EPSILON;
        });
    });
}

// The temperature offset of the line M of a layer: none on the first layer, on the topmost one with 'skip topmost' and
// with offsets off.
int middle_offset(const ExtrusionLoop &middle, const GCode::TemperatureSettings &settings, const std::size_t index,
    const bool topmost)
{
    if (index == 0 || !settings.enabled || (topmost && settings.layers == TemperatureOffsetLayers::SkipTopmost)) {
        return 0;
    }
    // By their place in TemperatureSettings::offset_keys.
    const ExtrusionRole role{middle.paths.front().role()};
    return settings.offsets[role.is_bridge() ? 10 : role == ExtrusionRole::FirstInternalPerimeter ? 1 :
                            role == ExtrusionRole::SecondInternalPerimeter ? 2 : 3];
}

// What stops the change into `upper` inside its thin wall which is known without a path, G-code between the layers and
// temperatures aside.
std::optional<Known> inside_stop(const Print &print, const PrintObject &object, const std::size_t index,
    const Layer &under, const Layer &upper)
{
    if (index == 1) {
        return Known{Reason::FirstOrLast};
    }
    if (parts_of(under) > 1 || parts_of(upper) > 1) {
        return Known{Reason::OtherPart};
    }
    if (const std::optional<Known> why{comes_first(print, object, index, under, upper)}) {
        return why;
    }
    if (wall_in_air(upper)) {
        return Known{Reason::OverAir};
    }
    // Nothing but the walls on either layer: the bead is not to be left, and it goes on over the layer change.
    for (const Layer *layer : {&under, &upper}) {
        for (const LayerRegion *region : layer->regions()) {
            if (!region->external_sub_passes().empty()) {
                return Known{Reason::OtherFirst, ComesFirst::SubLayers};
            }
            for (const ExtrusionEntity *fill : region->fills().flatten().entities) {
                if (fill->role() == ExtrusionRole::Ironing) {
                    return Known{Reason::Ironing};
                }
                if (fill->role() == ExtrusionRole::GapFill) {
                    return Known{Reason::OtherFirst, ComesFirst::GapFill};
                }
            }
        }
    }
    if (has_foundation_pass(under)) {
        return Known{Reason::OtherFirst, ComesFirst::BridgePass};
    }
    if (print.config().infill_first && has_fills(upper)) {
        return Known{Reason::OtherFirst, ComesFirst::InfillFirst};
    }
    const ExtrusionLoop *below{middle_line(under)}, *above{middle_line(upper)};
    if (below == nullptr || above == nullptr) {
        return std::nullopt; // no thin wall of three lines: the planner says so
    }
    const Points before{below->as_polyline().points}, after{above->as_polyline().points};
    const LayerRegion *region{chain_region(upper, false)};
    const double limit{scaled<double>(region == nullptr ? Routes::InsideWallMove :
        Routes::choice_from(region->region().config()).tuning.inside_wall_move)};
    if (below->is_clockwise() != above->is_clockwise() || farthest(after, before) >= limit ||
        farthest(before, after) >= limit) {
        return Known{Reason::WallMoved};
    }
    return std::nullopt;
}

// Keeps the settings which the stops of the changes inside a thin wall name, of the walls of `layer`.
void note_settings(Count &count, const Layer &layer)
{
    const LayerRegion *region{chain_region(layer, false)};
    if (region == nullptr) {
        return;
    }
    const Routes::WallChoice choice{Routes::choice_from(region->region().config())};
    count.seam_limit = choice.limits.seam;
    count.wall_move = choice.tuning.inside_wall_move;
    count.joint_flow = choice.min_joint_flow_percent;
}

// Whether the bead model has judged the climb of a wall of one line at this length, layer height and line width.
bool judged_one_line(const double length, const Layer &upper, const ExtrusionLoop &below, const ExtrusionLoop &above)
{
    namespace Range = JoinedPath::LineRange;
    // Widths and heights come from scaled and single precision numbers.
    constexpr double Width{0.005}, Height{1e-4};
    if (length < Range::Shortest - EPSILON || length > Range::Longest + EPSILON ||
        upper.height < Range::LowestLayer - Height || upper.height > Range::HighestLayer + Height) {
        return false;
    }
    for (const ExtrusionLoop *line : {&below, &above}) {
        for (const ExtrusionPath &path : line->paths) {
            if (path.width() < Range::Narrowest - Width || path.width() > Range::Widest + Width) {
                return false;
            }
        }
    }
    return true;
}

// A colour change, a pause or custom G-code at the start of `upper`.
bool has_custom_gcode(const Print &print, const Layer &lower, const Layer &upper)
{
    // Objects printed one after the other take none.
    if (print.config().complete_objects) {
        return false;
    }
    const std::vector<CustomGCode::Item> &items{print.model().custom_gcode_per_print_z().gcodes};
    return std::any_of(items.begin(), items.end(), [&](const CustomGCode::Item &item) {
        return item.print_z > lower.print_z + EPSILON && item.print_z < upper.print_z + EPSILON;
    });
}

// A command of custom G-code which a bead cannot go on over.
struct Stopper
{
    Reason why;
    std::string command; // as told
};

// Custom G-code as lines each of which starts with its command, as far as the template shows it: the braces of a
// condition begin a line, a value in braces stays in the middle of its line, and what is quoted within braces is a
// line of its own, since a condition or a choice may write it.
std::string lines_of(const std::string &gcode)
{
    const auto of_a_word = [](const char c) { return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_'; };
    std::string result, quoted;
    for (std::size_t at = 0; at < gcode.size(); ++at) {
        if (gcode[at] != '{') {
            result += gcode[at];
            continue;
        }
        const std::size_t first{std::min(gcode.find_first_not_of(" \t\n", at + 1), gcode.size())};
        std::size_t end{first};
        while (end < gcode.size() && of_a_word(gcode[end])) {
            ++end;
        }
        const std::string word{gcode.substr(first, end - first)};
        result += word == "if" || word == "elsif" || word == "else" || word == "endif" ? "\n" : "{}";
        bool in_quotes{false};
        for (++at; at < gcode.size() && (in_quotes || gcode[at] != '}'); ++at) {
            if (gcode[at] == '"') {
                in_quotes = !in_quotes;
                quoted += '\n';
            } else if (in_quotes && gcode[at] == '\\' && at + 1 < gcode.size()) {
                ++at;
                quoted += gcode[at] == 'n' ? '\n' : gcode[at];
            } else if (in_quotes) {
                quoted += gcode[at];
            }
        }
    }
    return result + quoted;
}

// The first command of custom G-code which moves the head (a move, an arc, homing, parking, a tool change) or makes
// the printer wait or pause, in any of its lines. The text is read as it is written: what a condition guards counts.
std::optional<Stopper> stopper_in(const std::string &custom_gcode)
{
    const std::string gcode{lines_of(custom_gcode)};
    const auto one_of = [](const std::initializer_list<int> numbers, const int number) {
        return std::find(numbers.begin(), numbers.end(), number) != numbers.end();
    };
    const auto is_digit = [](const char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };
    const auto upper = [](const char c) { return char(std::toupper(static_cast<unsigned char>(c))); };

    std::size_t from{0};
    while (from < gcode.size()) {
        const std::size_t to{std::min(gcode.find('\n', from), gcode.size())};
        const std::size_t at{gcode.find_first_not_of(" \t", from)};
        from = to + 1;
        if (at >= to) {
            continue;
        }
        // The first word of the line, for the macros of Klipper.
        std::string word;
        for (std::size_t i = at; i < to && (std::isalpha(static_cast<unsigned char>(gcode[i])) || gcode[i] == '_'); ++i) {
            word += upper(gcode[i]);
        }
        if (word == "PAUSE") {
            return Stopper{Reason::CustomGcode, word};
        }
        if (word == "TEMPERATURE_WAIT") {
            return Stopper{Reason::TemperatureWait, word};
        }
        const char letter{upper(gcode[at])};
        std::size_t end{at + 1};
        while (end < to && is_digit(gcode[end])) {
            ++end;
        }
        const std::size_t digits{end - at - 1};
        const int number{digits > 0 && digits < 5 ? std::stoi(gcode.substr(at + 1, digits)) : -1};
        const std::string command{letter + std::to_string(number)};
        if ((letter == 'G' && one_of({0, 1, 2, 3, 4, 27, 28}, number)) ||
            (letter == 'M' && one_of({0, 1, 25, 125, 226, 400, 600, 601, 602, 701, 702}, number)) ||
            (letter == 'T' && number >= 0)) {
            return Stopper{Reason::CustomGcode, command};
        }
        if (letter == 'M' && one_of({109, 116, 190, 191}, number)) {
            return Stopper{Reason::TemperatureWait, command};
        }
        // A tool change whose number is a placeholder, or one of a multi material unit: Tx, Tc, T?.
        if (letter == 'T' && at + 1 < to) {
            const char next{gcode[at + 1]};
            const bool alone{at + 2 >= to || gcode[at + 2] == ' ' || gcode[at + 2] == ';'};
            if (next == '[' || next == '{' || next == '?' || ((next == 'x' || next == 'c') && alone)) {
                return Stopper{Reason::CustomGcode, "T"};
            }
        }
    }
    return std::nullopt;
}

std::string number_of(const double value)
{
    char text[32];
    std::snprintf(text, sizeof(text), "%g", value);
    return text;
}

// A stop in the words of the report.
std::string in_words(const Reason why)
{
    switch (why) {
    case Reason::FirstOrLast: return "the first layers stay as they are";
    case Reason::OrderRule: return "the print path Arachne3D\xC2\xB2 orders that layer or the one below";
    case Reason::RangeBorder: return "a height range or modifier changes the settings there";
    case Reason::NotOneLine: return "a wall of one line needs one like it on both layers";
    case Reason::NoLowStart: return "no wall with a lower pass to climb onto";
    case Reason::NoInfillBelow: return "no infill below to climb from";
    case Reason::InfillAway: return "the infill ends too far from where the wall starts";
    case Reason::ShortLoop: return "the wall is too short for the climb";
    case Reason::NoResultForJoin: return "outside what the bead model has judged";
    case Reason::ClimbTooShort: return "the climb length is too short";
    case Reason::WallMoved: return "the wall has moved sideways";
    case Reason::OverAir: return "the wall is over air";
    case Reason::OtherFirst: return "something else comes first";
    case Reason::OtherPart: return "the layer has several separate parts";
    case Reason::Ironing: return "ironing is printed in between";
    case Reason::Support: return "support is printed in between";
    case Reason::Skirt: return "the skirt is printed in between";
    case Reason::CustomGcode: return "a colour change, pause or custom G-code comes first";
    case Reason::TemperatureWait: return "a temperature which is waited for";
    case Reason::PaintedSeam: return "the seam paint does not allow it";
    case Reason::SeamLimit: return "the seam would move further than its limit";
    case Reason::ThinFlow: return "the joint would have less than its minimum flow";
    case Reason::OtherStart: return "the next layer starts elsewhere";
    case Reason::Other: return "planned and not made";
    default: return JoinedPath::name_of(why);
    }
}

// Why a wall has no crossing, inside which its layer changes are made.
std::string why_no_crossing(const std::optional<Routes::CrossingUnfit> &unfit)
{
    using Unfit = Routes::CrossingUnfit;
    if (!unfit) {
        return "the path of the layer below has no end to go on from";
    }
    // No default: the compiler names a reason that has no text.
    switch (*unfit) {
    case Unfit::NotOneInternal:
        return "the wall is not of three lines, one inner perimeter between the two outer ones, as with two middle "
               "lines or none";
    case Unfit::ShortLink: return "'Continuous route: link length' is below what the crossing order takes, 3 mm";
    case Unfit::ShortHole: return "the hole is too short for the crossing";
    case Unfit::NoPlace: return "there is no room beside the outer line for the lowered nozzle to go down";
    case Unfit::Corner: return "a corner of the model lies on the joint";
    case Unfit::HangsOut: return "the wall hangs out by more than half of a line";
    case Unfit::Blocked: return "places painted as no place for a seam lie on the joint";
    case Unfit::TooLow: return "the lowered nozzle would come too near to the outer line";
    case Unfit::NoPath: return "the lines do not lie side by side all along the joint, or a link does not fit";
    }
    return {};
}

// What comes between the two layers.
std::string what_comes_first(const ComesFirst first)
{
    const std::string one_after_another{
        " Printed one after another ('Complete individual objects') they can be joined."};
    // No default: the compiler names a case that has no text.
    switch (first) {
    case ComesFirst::Copies: return "more than one copy is printed layer by layer." + one_after_another;
    case ComesFirst::OtherObject: return "another object is printed at the same height." + one_after_another;
    case ComesFirst::Extruders:
        return "the print has several extruders or a wipe tower, and what they print comes between the two layers.";
    case ComesFirst::GapFill: return "gap fill is printed between the two layers.";
    case ComesFirst::SubLayers: return "the outer perimeter is printed in sub-layers.";
    case ComesFirst::BridgePass:
        return "the first pass of a two pass bridge is printed before everything else of the layer.";
    case ComesFirst::InfillFirst: return "infill is printed before the perimeters ('Infill before perimeters').";
    case ComesFirst::LineApart:
        return "a line of the walls is not in the path of the thin wall and is printed by itself.";
    }
    return {};
}

// A limit which stays, of the changes inside a thin wall, in plain words, behind the layers it holds on. Empty: the
// words of the list of stops say all.
std::string plain_words(const InsideStop &stop, const Count &count)
{
    switch (stop.why) {
    case Reason::OtherPart:
        return "there is more than one part. There the print goes from part to part, so the layers are not joined and "
               "the seams stay where the seam settings put them. This build joins only layers with one part.";
    case Reason::OtherFirst: return what_comes_first(stop.first);
    case Reason::PaintedSeam: return "the painted seam is kept there.";
    case Reason::SeamLimit:
        return "'Continuous route: seam move limit' (" + number_of(count.seam_limit) +
               " mm) keeps the seam from moving on.";
    case Reason::ThinFlow:
        return "the climb would need less than 'Continuous route: minimum joint flow' (" +
               number_of(count.joint_flow) + " %).";
    case Reason::NoLowStart: return "there is no crossing: " + why_no_crossing(stop.unfit) + ".";
    case Reason::WallMoved:
        return "the inner perimeter lies " + number_of(count.wall_move) +
               " mm or more beside that of the layer below ('Continuous route: climb inside the wall, largest wall "
               "move'), or the two run different ways.";
    case Reason::NoResultForJoin: {
        namespace Range = JoinedPath::InsideRange;
        return "the wall is outside what the bead model has judged for a climb inside it: layers of " +
               number_of(Range::LowestLayer) + " to " + number_of(Range::HighestLayer) + " mm, an inner perimeter of " +
               number_of(Range::NarrowestMiddle) + " to " + number_of(Range::WidestMiddle) +
               " mm, outer perimeters of " + number_of(Range::NarrowestFace) + " to " +
               number_of(Range::WidestFace) + " mm, a link length of " + number_of(Range::ShortestLink) + " to " +
               number_of(Range::LongestLink) + " mm and a curve steepness of " + number_of(Range::Flattest) + " to " +
               number_of(Range::Steepest) + ".";
    }
    default: return {};
    }
}

// The most heights which a sentence names one by one.
constexpr std::size_t NamedHeights{12};

// "On 3 layers, at heights 1, 2 and 3 mm, ": of many the first height, unless all are asked for.
std::string on_layers(std::vector<double> heights, const bool all)
{
    std::sort(heights.begin(), heights.end());
    std::string result{"On " + std::to_string(heights.size()) + (heights.size() == 1 ? " layer, " : " layers, ")};
    if (heights.size() == 1) {
        result += "at height ";
    } else if (!all && heights.size() > NamedHeights) {
        result += "from height ";
        heights.resize(1);
    } else {
        result += "at heights ";
    }
    for (std::size_t i = 0; i < heights.size(); ++i) {
        result += i == 0 ? "" : i + 1 == heights.size() ? " and " : ", ";
        result += number_of(heights[i]);
    }
    return result + " mm, ";
}

} // namespace

void Joins::init(const Print &print, const JoinedPath::Planners &before)
{
    m_walls.clear();
    m_lines.clear();
    m_ordered.clear();
    m_counts.clear();
    m_climbs.clear();
    m_inside_stops.clear();
    m_inside.clear();
    m_moves.clear();
    m_unmade.clear();
    m_bead = {};
    m_resolution = scaled<double>(std::max(print.config().gcode_resolution.value, 0.001));
    m_vase = false;
    // With a spiral vase the walls are the vase's (plan of Arachne 3D, D7). Told, since the option is on.
    if (print.config().spiral_vase) {
        for (const PrintObject *object : print.objects()) {
            m_vase = m_vase || (object->layer_count() > 0 && std::any_of(object->layers().begin(), object->layers().end(),
                [](const Layer *layer) { return asks(*layer); }));
        }
        return;
    }
    const std::vector<double> &jerks{print.config().machine_max_jerk_z.values};
    const double jerk{jerks.empty() ? 0. : jerks.front()};
    m_z_jerk = jerk;
    // The layer's G-code is written inside the bead: the bead cannot go on over a command there which moves the head
    // or makes the printer wait.
    std::optional<Stopper> in_layer_gcode{stopper_in(print.config().before_layer_gcode.value)};
    if (!in_layer_gcode) {
        in_layer_gcode = stopper_in(print.config().layer_gcode.value);
    }

    for (const PrintObject *object : print.objects()) {
        if (!Arachne3D::selected(object->config())) {
            continue;
        }
        const auto layers{object->layers()};
        Line1 below;
        // Why the change into the lower of the two layers at hand was a stop: kept for its wall, which is made only
        // when the change out of it is joined.
        Reason into_lower{Reason::FirstOrLast};
        bool below_taken{false}; // a planner before this one orders the walls of the lower layer
        for (std::size_t index = 0; index < layers.size(); ++index) {
            const Layer &upper{*layers[index]};
            const Line1 above{one_line(upper)};
            const Line1 lower{below};
            below = above;
            const Reason into_under{into_lower};
            into_lower = Reason::FirstOrLast;
            const bool taken{orders_a_line(before, upper)};
            const bool under_taken{below_taken};
            below_taken = taken;
            if (taken && asks(upper)) {
                ++m_counts[object].taken;
            }
            if (index == 0) {
                continue;
            }
            const Layer &under{*layers[index - 1]};
            if (!asks(upper) && !asks(under)) {
                continue;
            }
            Count &count{m_counts[object]};
            const auto stop = [&](const Reason why) {
                ++count.stops[why];
                into_lower = why;
            };
            const bool on{asks(upper) && asks(under)};
            const GCode::TemperatureSettings was{GCode::TemperatureSettings::from_config(under.object_config())};
            const GCode::TemperatureSettings is{GCode::TemperatureSettings::from_config(upper.object_config())};
            // The G-code between the two layers.
            const auto commands = [&]() -> std::optional<Reason> {
                if (in_layer_gcode) {
                    count.command = in_layer_gcode->command;
                    return in_layer_gcode->why;
                }
                if (has_custom_gcode(print, under, upper)) {
                    return Reason::CustomGcode;
                }
                return std::nullopt;
            };
            // What stops any join between the two layers, from the G-code between them.
            const auto in_between = [&]() -> std::optional<Reason> {
                if (const std::optional<Reason> why{commands()}) {
                    return why;
                }
                // A temperature command is not waited for inside a bead.
                const bool top_differs{is.enabled && is.layers == TemperatureOffsetLayers::SkipTopmost &&
                    index + 1 == layers.size() &&
                    upper.object_config().external_perimeter_temperature_offset.value != 0};
                // A nozzle which goes back from an offset is waited for as the settings which sent it there ask.
                if ((was != is || top_differs) && (is.wait || (was.enabled && was.wait))) {
                    return Reason::TemperatureWait;
                }
                return std::nullopt;
            };
            // The first layer is printed as it is. A wall of one line is joined from the third one up.
            if (above.line != nullptr && index == 1) {
                stop(Reason::FirstOrLast);
                continue;
            }
            // Where another planner orders a wall, that order holds.
            if (taken || under_taken) {
                stop(Reason::OrderRule);
                if (above.line == nullptr && !has_fills(under) && (inside_chosen(upper) || inside_chosen(under))) {
                    m_inside_stops.emplace(&upper, Reason::OrderRule);
                    count.inside_stops.push_back({Reason::OrderRule, upper.print_z});
                }
                continue;
            }
            if (above.line == nullptr) {
                // From the infill onto the wall: the routes' planner says the rest (take()).
                std::optional<Reason> why;
                if (!on) {
                    why = Reason::RangeBorder;
                } else if (above.why == Reason::OverAir) {
                    why = Reason::OverAir;
                } else if (!has_lower_pass(upper)) {
                    why = above.why == Reason::OtherPart ? Reason::OtherPart : Reason::NoLowStart;
                } else if (has_foundation_pass(upper)) {
                    why = Reason::OtherFirst;
                } else if (!has_fills(under) && ((inside_chosen(upper) || inside_chosen(under)) ||
                               (inside_possible(upper) && inside_possible(under)))) {
                    // Inside the thin wall, from where the layer below ends. With the method chosen the routes'
                    // planner says the rest; without it, what would stop it is told, and else that it was not chosen.
                    const bool chosen{inside_chosen(upper) || inside_chosen(under)};
                    std::optional<Known> known{!chosen || (inside_chosen(upper) && inside_chosen(under)) ?
                        inside_stop(print, *object, index, under, upper) :
                        std::optional<Known>{Known{Reason::RangeBorder}}};
                    if (!known) {
                        if (const std::optional<Reason> command{commands()}) {
                            known = Known{*command};
                        }
                    }
                    const ExtrusionLoop *below_middle{middle_line(under)}, *above_middle{middle_line(upper)};
                    // The offset M ends with below against the one M starts with above.
                    if (!known && below_middle != nullptr && above_middle != nullptr &&
                        print.config().autoemit_temperature_commands && (is.wait || (was.enabled && was.wait)) &&
                        middle_offset(*below_middle, was, index - 1, false) !=
                            middle_offset(*above_middle, is, index, index + 1 == layers.size())) {
                        known = Known{Reason::TemperatureWait};
                    }
                    if (!known && !chosen) {
                        // Without a middle line there is nothing to go on along.
                        known = Known{below_middle != nullptr && above_middle != nullptr ? Reason::OtherStart :
                                                                                          Reason::NoLowStart};
                    }
                    if (!known) {
                        m_climbs.emplace(&upper, object);
                        continue;
                    }
                    stop(known->why);
                    if (chosen) {
                        m_inside_stops.emplace(&upper, known->why);
                    }
                    InsideStop inside{known->why, upper.print_z, known->first};
                    if (known->why == Reason::NoLowStart) {
                        inside.unfit = Routes::CrossingUnfit::NotOneInternal;
                    }
                    count.inside_stops.push_back(inside);
                    note_settings(count, upper);
                    continue;
                } else if (why = nothing_to_climb_from(print, under); !why) {
                    if (const std::optional<Known> first{comes_first(print, *object, index, under, upper)}) {
                        why = first->why;
                    }
                }
                if (!why) {
                    why = in_between();
                }
                if (!why && print.config().autoemit_temperature_commands &&
                    waits_at_climb(under, upper, index, index + 1 == layers.size())) {
                    why = Reason::TemperatureWait;
                }
                if (why) {
                    stop(*why);
                } else {
                    m_climbs.emplace(&upper, object);
                }
                continue;
            }
            if (lower.line == nullptr) {
                stop(lower.why);
                continue;
            }
            if (!on) {
                stop(Reason::RangeBorder);
                continue;
            }
            const PrintRegionConfig &config{above.region->region().config()};
            // A climb fills what the climb below left over its own length: the two have to be the same.
            const double length{config.arachne_3d_climb_length.value};
            if (lower.region->region().config().arachne_3d_climb_length.value != length) {
                count.length_differs = true;
                stop(Reason::RangeBorder);
                continue;
            }
            if (!judged_one_line(length, upper, *lower.line, *above.line)) {
                stop(Reason::NoResultForJoin);
                continue;
            }
            const Points before{lower.line->as_polyline().points}, after{above.line->as_polyline().points};
            const double width{above.line->paths.front().width()};
            const double limit{scaled<double>(config.continuous_route_max_overhang.value / 100. * width)};
            if (lower.line->is_clockwise() != above.line->is_clockwise() || farthest(after, before) > limit ||
                farthest(before, after) > limit) {
                stop(Reason::WallMoved);
                continue;
            }
            // A lap holds the climb and, at the top, the fading end apart from it.
            if (std::min(lower.line->length(), above.line->length()) < scaled<double>(2. * length)) {
                stop(Reason::ShortLoop);
                continue;
            }
            if (comes_first(print, *object, index, under, upper)) {
                stop(Reason::OtherFirst);
                continue;
            }
            if (const std::optional<Reason> why{in_between()}) {
                stop(*why);
                continue;
            }

            ++count.joined;
            count.route_set = count.route_set || config.continuous_route.value != ContinuousRoute::Off;
            const double most{jerk > 0. ? jerk * length / upper.height : std::numeric_limits<double>::infinity()};
            const auto wall = [&](const Layer &layer, const Line1 &of) -> Wall & {
                Wall &result{m_walls[&layer]};
                result.line = of.line;
                m_lines[of.line] = &layer;
                const PrintRegionConfig &region{of.region->region().config()};
                result.length = result.length > 0. ? result.length : region.arachne_3d_climb_length.value;
                result.piece = region.continuous_route_ramp_step.value;
                return result;
            };
            Wall &lowest{wall(under, lower)};
            lowest.out = true;
            if (!lowest.in) {
                lowest.why_not_in = into_under;
            }
            Wall &joined{wall(upper, above)};
            joined.in = true;
            joined.length = length;
            joined.most_speed = most;
            // Where temperatures are waited for, no command at all inside the bead; else one is harmless there.
            joined.keeps_temperature = is.wait;
        }
    }
    // A wall which only starts a chain climbs at the speed of its own layer height.
    for (auto &[layer, wall] : m_walls) {
        // No route acts on a layer with a joined wall.
        for (const LayerRegion *region : layer->regions()) {
            add_all(region->perimeters(), m_ordered);
            add_all(region->fills(), m_ordered);
        }
        if (!wall.in) {
            wall.most_speed = jerk > 0. ? jerk * wall.length / layer->height : std::numeric_limits<double>::infinity();
            wall.keeps_temperature = false;
        }
    }
}

std::optional<JoinedPath::Reason> Joins::climb_stop(const PrintObject &object, const std::size_t index) const
{
    if (index >= object.layers().size()) {
        return Reason::Other;
    }
    const Layer *layer{object.layers()[index]};
    if (m_climbs.count(layer) > 0) {
        return std::nullopt;
    }
    const auto found{m_inside_stops.find(layer)};
    return found == m_inside_stops.end() ? Reason::Other : found->second;
}

void Joins::take(const Routes::Planner &routes)
{
    for (const auto &[layer, object] : m_climbs) {
        Count &count{m_counts[object]};
        const Routes::ClimbOutcome *outcome{routes.climb_of(*layer)};
        if (outcome != nullptr && !outcome->stop) {
            ++count.joined;
            if (outcome->inside) {
                ++count.inside;
                m_inside.insert(layer);
                m_moves[layer] = {outcome->moved, outcome->lap};
            } else {
                ++count.climbed;
                count.corners += outcome->corner ? 1 : 0;
            }
            continue;
        }
        // No route was planned at all.
        const Reason why{outcome != nullptr ? *outcome->stop : Reason::NoLowStart};
        ++count.stops[why];
        if (outcome != nullptr && outcome->inside) {
            count.inside_stops.push_back({why, layer->print_z, ComesFirst::LineApart, outcome->unfit});
            note_settings(count, *layer);
        }
        if (outcome != nullptr && outcome->joins_shorter > 0.) {
            auto &[number, rise]{count.shorter[outcome->joins_shorter]};
            ++number;
            rise = std::max(rise, outcome->shorter_rise);
        }
        if (why == Reason::ClimbTooShort) {
            count.short_length = outcome->length;
            count.joins_from = std::max(count.joins_from, outcome->joins_from);
            count.fills_from = std::max(count.fills_from, outcome->fills_from);
        }
    }
}

void Joins::climbs_at(const Layer &layer, const double speed, const double line_speed)
{
    if (speed > line_speed - EPSILON) {
        return;
    }
    Count &count{m_counts[layer.object()]};
    const bool inside{m_inside.count(&layer) > 0};
    double &slowest{inside ? count.inside_speed : count.climb_speed};
    if (slowest == 0. || speed < slowest) {
        slowest = speed;
        (inside ? count.inside_line_speed : count.line_speed) = line_speed;
    }
}

bool Joins::joined(const ExtrusionEntity *line) const { return m_lines.count(line) > 0; }

const Point *Joins::start_of(const ExtrusionEntity *line) const
{
    const auto found{m_lines.find(line)};
    if (found == m_lines.end()) {
        return nullptr;
    }
    const Layer &layer{*found->second};
    const Wall &wall{m_walls.at(&layer)};
    return wall.in && m_bead.layer != nullptr && m_bead.layer == layer.lower_layer ? &m_bead.end : nullptr;
}

std::optional<JoinedPath::LayerPath> Joins::plan(const Layer &layer, const std::size_t instance,
    const std::vector<ExtrusionOrder::SliceExtrusions> &normal)
{
    const auto found{m_walls.find(&layer)};
    if (found == m_walls.end()) {
        return std::nullopt;
    }
    const Wall &wall{found->second};
    JoinedPath::LayerPath path{JoinedPath::repeat_normal(normal)};
    if (path.pieces.size() != 1 || path.pieces.front().line != wall.line || path.pieces.front().path.empty()) {
        if (wall.in) {
            m_unmade.insert(&layer);
        }
        m_bead = {};
        return std::nullopt;
    }
    JoinedPath::Piece &piece{path.pieces.front()};
    const SmoothPath lap{piece.path};
    // The climb starts where the lap below ended and comes over to this lap's line.
    const bool goes_on{wall.in && m_bead.layer != nullptr && m_bead.layer == layer.lower_layer &&
        m_bead.instance == instance};
    if (wall.in && !goes_on) {
        m_unmade.insert(&layer);
    }
    if (!goes_on && !wall.out) {
        m_bead = {};
        return std::nullopt;
    }

    const JoinedPath::Climb climb{wall.length, wall.piece, m_resolution};
    JoinedPath::Shaped shaped{goes_on ? JoinedPath::climb_over(lap, m_bead.lap, climb) :
                                        JoinedPath::first_start(lap, climb)};
    auto joined{std::make_shared<ExtrusionOrder::JoinedWall>()};
    joined->goes_on = goes_on;
    joined->starts_low = !goes_on;
    joined->wipe = lap;

    SmoothPath whole;
    const auto add = [&](SmoothPath &&part, const double most_speed) {
        for (SmoothPathElement &element : part) {
            // Where the layer below is thicker, the climb starts with more plastic than a line of this layer holds:
            // the volumetric limits and the automatic speed go by the largest section on the element.
            float flow{1.f};
            for (const Geometry::ArcWelder::Segment &segment : element.path) {
                flow = std::max(flow, segment.e_fraction);
            }
            joined->ramp.push_back({element.path_attributes.mm3_per_mm * flow, most_speed, wall.keeps_temperature});
            whole.push_back(std::move(element));
        }
    };
    add(std::move(shaped.stretch), wall.most_speed);
    if (!wall.out) {
        joined->wipe = shaped.rest;
    }
    add(std::move(shaped.rest), std::numeric_limits<double>::infinity());
    if (!wall.out) {
        add(JoinedPath::last_end(lap, climb), std::numeric_limits<double>::infinity());
    }

    piece.way = goes_on ? JoinedPath::Way::join("W4") : JoinedPath::Way::stop(wall.why_not_in);
    piece.path = std::move(whole);
    piece.wipe_offset = 0;
    piece.joined = std::move(joined);
    m_bead = {&layer, instance, lap, lap.back().path.back().point};
    return path;
}

std::vector<std::string> Joins::warnings() const
{
    std::vector<std::string> result;
    if (m_vase) {
        result.emplace_back("Arachne 3D, 'Join layers' does not act with a spiral vase, which is one bead itself.");
    }
    for (const auto &[object, count] : m_counts) {
        // The joins were counted as planned: what the export did not write so is taken off.
        std::size_t unmade{0}, unclimbed{0}, uninside{0};
        for (const Layer *layer : m_unmade) {
            if (layer->object() == object) {
                ++unmade;
                uninside += m_inside.count(layer);
                unclimbed += m_climbs.count(layer) - m_inside.count(layer);
            }
        }
        const std::size_t joined{count.joined - unmade}, climbed{count.climbed - unclimbed},
            inside{count.inside - uninside};
        const std::size_t along{joined - climbed - inside}; // along walls of one line
        std::map<Reason, std::size_t> stops{count.stops};
        if (unmade > 0) {
            stops[Reason::Other] += unmade;
        }
        std::size_t changes{joined};
        for (const auto &[why, number] : stops) {
            changes += number;
        }
        std::string text{"Arachne 3D, 'Join layers': " + std::to_string(joined) + " of " + std::to_string(changes) +
            " layer changes of " + object->model_object()->name + " are joined"};
        if (inside == 0) {
            if (climbed > 0) {
                text += ", " + std::to_string(climbed) + " of them from the infill onto the wall";
            }
            text += ".";
        } else {
            text += ": ";
            if (climbed > 0) {
                text += std::to_string(climbed) + " from the infill onto the wall, ";
            }
            text += std::to_string(inside) + " inside the wall";
            if (along > 0) {
                text += ", " + std::to_string(along) + " along a wall of one line";
            }
            // The chains: the layers joined one after the other, and how far the seam goes on from one to the next.
            const auto joins_inside = [this](const Layer *layer) {
                return m_inside.count(layer) > 0 && m_unmade.count(layer) == 0;
            };
            std::size_t chains{0};
            double from{std::numeric_limits<double>::max()};
            std::vector<double> moved;
            double fewest{std::numeric_limits<double>::max()}, most{0.}; // layers to one turn
            for (const Layer *layer : m_inside) {
                if (layer->object() != object || !joins_inside(layer)) {
                    continue;
                }
                if (!joins_inside(layer->lower_layer)) {
                    ++chains;
                    from = std::min(from, layer->lower_layer->print_z);
                }
                const auto &[on, lap]{m_moves.at(layer)};
                if (on > 0.) {
                    moved.push_back(on);
                    fewest = std::min(fewest, std::round(lap / on));
                    most = std::max(most, std::round(lap / on));
                }
            }
            text += ", in " + std::to_string(chains) + (chains == 1 ? " chain" : " chains, the first") +
                " from height " + number_of(from) + " mm.";
            if (!moved.empty()) {
                std::sort(moved.begin(), moved.end());
                text += " The seam winds round the part, about " + number_of(std::round(moved[moved.size() / 2])) +
                    " mm per layer, one turn in " + number_of(fewest) +
                    (most > fewest ? " to " + number_of(most) : std::string{}) + " layers.";
            }
        }
        if (!stops.empty()) {
            text += " Stops:";
            for (const auto &[why, number] : stops) {
                text += " " + std::to_string(number) + " x " + in_words(why) + ";";
            }
            text.back() = '.';
        }
        // The limits which stay, of the changes inside a thin wall, each with its layers.
        std::map<std::tuple<Reason, ComesFirst, int>, std::pair<InsideStop, std::vector<double>>> limits;
        std::size_t could{0}, outside_model{0};
        for (const InsideStop &stop : count.inside_stops) {
            if (stop.why == Reason::OtherStart) {
                ++could;
                continue;
            }
            outside_model += stop.why == Reason::NoResultForJoin ? 1 : 0;
            const std::tuple key{stop.why, stop.why == Reason::OtherFirst ? stop.first : ComesFirst::LineApart,
                stop.unfit ? int(*stop.unfit) : -1};
            limits.try_emplace(key, stop, std::vector<double>{}).first->second.second.push_back(stop.z);
        }
        for (const auto &[key, found] : limits) {
            const auto &[stop, heights]{found};
            if (const std::string words{plain_words(stop, count)}; !words.empty()) {
                text += " " + on_layers(heights, stop.why == Reason::ThinFlow) + words;
            }
        }
        for (const auto &[length, found] : count.shorter) {
            const auto &[number, rise]{found};
            text += " " + std::to_string(number) + " of these changes would be joined at a climb length of " +
                    number_of(length) + " mm";
            if (m_z_jerk > 0. && rise > 0.) {
                text += "; the Z jerk limit then allows " + number_of(std::round(m_z_jerk / rise)) +
                        " mm/s on the climb";
            }
            text += ".";
        }
        if (stops.count(Reason::NoInfillBelow) > 0) {
            text += " Without infill below, only a thin wall of three lines in the thin wall order 'Hole part way "
                    "(crossing)' is joined, inside the wall, with 'Seam on layers without infill' at 'Where the layer "
                    "below ends, and go on without a stop'.";
        }
        if (unmade > 0) {
            text += " Planned and not made means that at the export the nozzle or the walls were not where the plan "
                    "had them.";
        }
        if (!count.command.empty()) {
            text += " The before or after layer change G-code of the printer settings has " + count.command +
                ", at which the printer waits, pauses or moves the head. The text is read as written: a condition "
                "around the command does not lift the stop.";
        }
        if (count.length_differs) {
            text += " Where 'Arachne 3D: climb length' changes, as a height range can make it, that layer change of a "
                    "wall of one line is not joined.";
        }
        if (count.taken > 0) {
            text += " 'Join layers' does not act where the print path Arachne3D\xC2\xB2 orders the walls (" +
                std::to_string(count.taken) + " layers).";
        }
        if (const auto found{count.stops.find(Reason::ClimbTooShort)}; found != count.stops.end()) {
            text += " At a climb length of " + number_of(count.short_length) +
                " mm the bead model rules this join out: " + std::to_string(found->second) +
                " more could be joined from " + number_of(count.joins_from) + " mm on, " +
                number_of(count.fills_from) + " mm fills fully.";
        }
        const auto outside{count.stops.find(Reason::NoResultForJoin)};
        if (outside != count.stops.end() && outside->second > outside_model) {
            namespace Climbed = JoinedPath::ClimbRange;
            namespace OneLine = JoinedPath::LineRange;
            text += " The bead model has judged a climb from the infill at climb lengths of " +
                number_of(Climbed::Shortest) + " to " + number_of(Climbed::Longest) + " mm, layers of " +
                number_of(Climbed::LowestLayer) + " to " + number_of(Climbed::HighestLayer) + " mm, lines " +
                number_of(Climbed::Narrowest) + " to " + number_of(Climbed::Widest) +
                " mm wide and a curve steepness of " + number_of(Climbed::Flattest) + " to " +
                number_of(Climbed::Steepest) + "; a wall of one line at climb lengths of " +
                number_of(OneLine::Shortest) + " to " + number_of(OneLine::Longest) + " mm, layers of " +
                number_of(OneLine::LowestLayer) + " to " + number_of(OneLine::HighestLayer) + " mm and lines " +
                number_of(OneLine::Narrowest) + " to " + number_of(OneLine::Widest) +
                " mm wide. Outside, nothing is joined.";
        }
        if (count.climb_speed > 0.) {
            text += std::string{inside > 0 ? " The climb from the infill" : " The climb"} + " is written at " +
                    number_of(std::round(count.climb_speed)) +
                    " mm/s where its line runs at " + number_of(std::round(count.line_speed)) +
                    " mm/s: the Z jerk limit allows no more over this climb length.";
        }
        if (count.inside_speed > 0.) {
            text += " The climb inside the wall is written at " + number_of(std::round(count.inside_speed)) +
                    " mm/s where its line runs at " + number_of(std::round(count.inside_line_speed)) +
                    " mm/s: the Z jerk limit allows no more.";
        }
        if (count.corners > 0) {
            text += " " + std::to_string(count.corners) + " climbs cross a corner of more than 40 degrees, which the "
                    "bead model does not judge.";
        }
        if (joined == 0 && count.taken == 0) {
            text += " What this build can join: the first wall of a layer with 'Continuous route: Half height' and "
                    "three or more perimeters, printed right after the infill of the layer below; a layer which is "
                    "one closed line and nothing else above one like it; and, where its entry of 'Seam on layers "
                    "without infill' is selected, a thin wall of three lines above one like it, inside the wall.";
        }
        if (along > 0) {
            text += " On the joined walls of one line the seam settings only choose where the bead starts: it goes on "
                    "where it ended.";
            if (count.route_set) {
                text += " 'Continuous route' does not act on the joined walls of one line.";
            }
        }
        // Last: the sentences above speak of "these changes" of the stops.
        if (could > 0) {
            text += " Up to " + std::to_string(could) + " more could go on inside the wall: select \"Where the layer "
                    "below ends, and go on without a stop\" in 'Continuous route: seam on layers without infill'.";
        }
        result.emplace_back(std::move(text));
    }
    return result;
}

std::vector<std::string> Joins::errors() const
{
    std::vector<std::string> result;
    for (const auto &[object, count] : m_counts) {
        std::size_t number{0};
        double first{std::numeric_limits<double>::max()};
        for (const Layer *layer : m_unmade) {
            if (layer->object() == object && m_inside.count(layer) > 0) {
                ++number;
                first = std::min(first, layer->print_z);
            }
        }
        if (number > 0) {
            result.emplace_back("Arachne 3D, 'Join layers': a fault of the program. " + std::to_string(number) +
                " planned joins inside a thin wall of " + object->model_object()->name +
                " could not be written, the first at height " + number_of(first) +
                " mm. There the end of the layer below is printed by itself, and the layer starts after it as "
                "without a join: no line is lost, but its start has too much plastic. Please report it.");
        }
    }
    return result;
}

} // namespace Slic3r::GCode::PrintOrder3D

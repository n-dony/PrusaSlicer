#include "Joins.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <memory>
#include <variant>

#include "libslic3r/Arachne3D/Selection.hpp"
#include "libslic3r/CustomGCode.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/JoinedPath/JoinShape.hpp"
#include "libslic3r/GCode/JoinedPath/PathExport.hpp"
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

// Skirt, brim, support, a wipe tower, another object or another copy: something printed after the wall of `lower` and
// before the wall of `upper`, of `object`.
bool something_comes_first(const Print &print, const PrintObject &object, const std::size_t upper_index,
    const Layer &lower, const Layer &upper)
{
    if (print.has_wipe_tower() || print.extruders().size() > 1) {
        return true;
    }
    for (const SupportLayer *support : object.support_layers()) {
        if (support->print_z > lower.print_z + EPSILON && support->print_z < upper.print_z + EPSILON &&
            !support->support_fills.empty()) {
            return true;
        }
    }
    // The skirt is printed on the first layers, before the objects.
    if (print.has_skirt() && (print.has_infinite_skirt() || upper_index < std::size_t(print.config().skirt_height.value))) {
        return true;
    }
    // Objects printed one after the other have their layer to themselves.
    if (print.config().complete_objects) {
        return false;
    }
    if (object.instances().size() > 1) {
        return true;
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
                return true;
            }
        }
        for (const SupportLayer *layer : other->support_layers()) {
            if (at_these_heights(*layer)) {
                return true;
            }
        }
    }
    return false;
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

} // namespace

void Joins::init(const Print &print, const JoinedPath::Planners &before)
{
    m_walls.clear();
    m_lines.clear();
    m_ordered.clear();
    m_counts.clear();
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
            // The first layer is printed as it is.
            if (index == 1) {
                stop(Reason::FirstOrLast);
                continue;
            }
            // Where another planner orders a wall, that order holds.
            if (taken || under_taken) {
                stop(Reason::OrderRule);
                continue;
            }
            if (lower.line == nullptr || above.line == nullptr) {
                stop(above.line == nullptr ? above.why : lower.why);
                continue;
            }
            const PrintRegionConfig &config{above.region->region().config()};
            const bool on{asks(upper) && asks(under)};
            if (!on) {
                stop(Reason::RangeBorder);
                continue;
            }
            // A climb fills what the climb below left over its own length: the two have to be the same.
            const double length{config.continuous_route_link_length.value};
            if (lower.region->region().config().continuous_route_link_length.value != length) {
                count.length_differs = true;
                stop(Reason::RangeBorder);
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
            if (something_comes_first(print, *object, index, under, upper)) {
                stop(Reason::OtherFirst);
                continue;
            }
            if (in_layer_gcode) {
                count.command = in_layer_gcode->command;
                stop(in_layer_gcode->why);
                continue;
            }
            if (has_custom_gcode(print, under, upper)) {
                stop(Reason::CustomGcode);
                continue;
            }
            // A temperature command is not waited for inside a bead.
            const GCode::TemperatureSettings was{GCode::TemperatureSettings::from_config(under.object_config())};
            const GCode::TemperatureSettings is{GCode::TemperatureSettings::from_config(upper.object_config())};
            const bool top_differs{is.enabled && is.layers == TemperatureOffsetLayers::SkipTopmost &&
                index + 1 == layers.size() && upper.object_config().external_perimeter_temperature_offset.value != 0};
            const bool temperature_changes{was != is || top_differs};
            // A nozzle which goes back from an offset is waited for as the settings which sent it there ask.
            if (temperature_changes && (is.wait || (was.enabled && was.wait))) {
                stop(Reason::TemperatureWait);
                continue;
            }

            ++count.joined;
            count.shortest_join = count.shortest_join > 0. ? std::min(count.shortest_join, length) : length;
            count.route_set = count.route_set || config.continuous_route.value != ContinuousRoute::Off;
            const double most{jerk > 0. ? jerk * length / upper.height : std::numeric_limits<double>::infinity()};
            const auto wall = [&](const Layer &layer, const Line1 &of) -> Wall & {
                Wall &result{m_walls[&layer]};
                result.line = of.line;
                m_lines[of.line] = &layer;
                const PrintRegionConfig &region{of.region->region().config()};
                result.length = result.length > 0. ? result.length : region.continuous_route_link_length.value;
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
        const auto unmade{std::size_t(std::count_if(m_unmade.begin(), m_unmade.end(),
            [object = object](const Layer *layer) { return layer->object() == object; }))};
        const std::size_t joined{count.joined - unmade};
        std::map<Reason, std::size_t> stops{count.stops};
        if (unmade > 0) {
            stops[Reason::Other] += unmade;
        }
        std::size_t changes{joined};
        for (const auto &[why, number] : stops) {
            changes += number;
        }
        std::string text{"Arachne 3D, 'Join layers': " + std::to_string(joined) + " of " +
            std::to_string(changes) + " layer changes of " + object->model_object()->name + " are joined."};
        if (!stops.empty()) {
            text += " Stops:";
            for (const auto &[why, number] : stops) {
                text += " " + std::to_string(number) + " x " + JoinedPath::name_of(why) + ";";
            }
            text.back() = '.';
        }
        if (unmade > 0) {
            text += " " + std::to_string(unmade) + " x other were planned and not made: the export had other walls "
                    "there than the plan.";
        }
        if (!count.command.empty()) {
            text += " The before or after layer change G-code of the printer settings has " + count.command +
                ", at which the printer waits, pauses or moves the head. The text is read as written: a condition "
                "around the command does not lift the stop.";
        }
        if (count.length_differs) {
            text += " Where 'Continuous route: link length' changes, as a height range can make it, that layer change "
                    "is not joined.";
        }
        if (count.taken > 0) {
            text += " 'Join layers' does not act where the print path Arachne3D\xC2\xB2 orders the walls (" +
                std::to_string(count.taken) + " layers).";
        }
        if (joined == 0 && count.taken == 0) {
            text += " This build joins only a wall of one closed line with nothing else on its layer.";
        } else if (joined > 0) {
            text += " On the joined walls the seam settings only choose where the bead starts: it goes on where it "
                    "ended.";
            if (count.route_set) {
                text += " 'Continuous route' does not act on the joined walls.";
            }
            // The join was judged in the bead model from 3 to 10 mm.
            if (count.shortest_join < 3.) {
                text += " The join length ('Continuous route: link length') of " + number_of(count.shortest_join) +
                    " mm is shorter than any the bead model judged (3 to 10 mm).";
            }
        }
        result.emplace_back(std::move(text));
    }
    return result;
}

} // namespace Slic3r::GCode::PrintOrder3D

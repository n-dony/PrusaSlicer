///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Lanes.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>

#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r::Arachne3D2 {

namespace {

bool is_wall(const PartKind kind) { return kind == PartKind::Face || kind == PartKind::Wall; }

// The lines of one of the slicer's entities: the loop, multi-path or path which a lane is a copy of.
struct Chain
{
    std::vector<size_t> lines;
    bool                closed{false};
};

std::vector<Chain> chains_of(const Layer &layer)
{
    std::vector<Chain> out;
    for (size_t index{0}; index < layer.lines.size(); ++index)
        // A lane lies in one part: all wall paths of a loop do (make_parts()).
        if (!out.empty() && layer.lines[index - 1].entity == layer.lines[index].entity &&
            layer.lines[index - 1].part == layer.lines[index].part)
            out.back().lines.push_back(index);
        else
            out.push_back({{index}, false});
    for (Chain &chain : out) {
        const Line &first{layer.lines[chain.lines.front()]};
        chain.closed = first.closed &&
            first.polyline.first_point() == layer.lines[chain.lines.back()].polyline.last_point();
    }
    return out;
}

std::vector<const ExtrusionPath *> paths_of(const ExtrusionEntity &entity)
{
    std::vector<const ExtrusionPath *> out;
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)})
        for (const ExtrusionPath &path : loop->paths)
            out.push_back(&path);
    else if (const auto *multi_path{dynamic_cast<const ExtrusionMultiPath *>(&entity)})
        for (const ExtrusionPath &path : multi_path->paths)
            out.push_back(&path);
    else
        out.push_back(&dynamic_cast<const ExtrusionPath &>(entity));
    return out;
}

double plastic_of(const ExtrusionEntity &entity)
{
    double plastic{0.};
    for (const ExtrusionPath *path : paths_of(entity))
        plastic += path->mm3_per_mm() * unscale<double>(path->polyline.length());
    return plastic;
}

// A copy of the slicer's entity: of its class and with its loop role; a path which may not be reversed stays so.
std::unique_ptr<ExtrusionEntity> entity_of(ExtrusionPaths &&paths, const Line &first, const bool closed)
{
    if (closed)
        return std::make_unique<ExtrusionLoop>(std::move(paths), first.loop_role);
    if (paths.size() > 1 || first.multi_path)
        return std::make_unique<ExtrusionMultiPath>(paths);
    if (first.fixed_direction)
        return std::make_unique<ExtrusionPathOriented>(paths.front().polyline, paths.front().attributes());
    return std::make_unique<ExtrusionPath>(std::move(paths.front()));
}

// Width, height and plastic of a lane, from its paths.
void measure(Lane &lane)
{
    double length{0.}, width{0.}, height{0.};
    for (const ExtrusionPath *path : paths_of(*lane.entity)) {
        const double of_path{unscale<double>(path->polyline.length())};
        length += of_path;
        width += of_path * path->width();
        height += of_path * path->height();
    }
    lane.plastic = plastic_of(*lane.entity);
    if (length > 0.) {
        lane.width  = width / length;
        lane.height = height / length;
    }
}

// The line a lane is called after: the role and index it has for the longest, and of those lines the longest.
size_t called_after(const Layer &layer, const std::vector<size_t> &lines)
{
    const auto of_its_name = [&](const size_t line) {
        double all{0.};
        for (const size_t other : lines)
            if (layer.lines[other].role == layer.lines[line].role &&
                layer.lines[other].perimeter_index == layer.lines[line].perimeter_index)
                all += layer.lines[other].length();
        return all;
    };
    return *std::max_element(lines.begin(), lines.end(), [&](const size_t a, const size_t b) {
        const double name_a{of_its_name(a)}, name_b{of_its_name(b)};
        return name_a != name_b ? name_a < name_b : layer.lines[a].length() < layer.lines[b].length();
    });
}

// A path with all of the attributes of its line.
ExtrusionPath path_of(const Line &line)
{
    ExtrusionAttributes attributes{line.role, ExtrusionFlow{line.mm3_per_mm, line.width, line.height}};
    attributes.perimeter_index     = line.perimeter_index;
    attributes.pass_index          = line.pass_index;
    attributes.overhang_attributes = line.overhang_attributes;
    attributes.maybe_self_crossing = line.maybe_self_crossing;
    return {line.polyline, attributes};
}

Lane kept_lane(const Layer &layer, const Chain &chain)
{
    ExtrusionPaths paths;
    for (const size_t index : chain.lines)
        paths.push_back(path_of(layer.lines[index]));
    const Line &named{layer.lines[called_after(layer, chain.lines)]};
    Lane        lane;
    lane.maker           = Maker::Kept;
    lane.role            = named.role;
    lane.perimeter_index = named.perimeter_index;
    lane.part            = named.part;
    lane.island          = named.island;
    lane.lines           = chain.lines;
    lane.entity          = entity_of(std::move(paths), layer.lines[chain.lines.front()], chain.closed);
    measure(lane);
    return lane;
}

// A piece of a lane, asked about.
struct Sample
{
    Point  point;
    double length{0.}; // mm, how much of the lane it stands for
};

std::vector<Sample> samples_of(const ExtrusionEntity &entity, const coord_t step)
{
    std::vector<Sample> out;
    for (const ExtrusionPath *path : paths_of(entity))
        for (const Slic3r::Line &segment : path->polyline.lines()) {
            const Vec2d  from{segment.a.cast<double>()};
            const Vec2d  way{segment.b.cast<double>() - from};
            const double length{way.norm()};
            if (length <= 0.)
                continue;
            const int count{1 + int(length / double(step))};
            for (int i{0}; i < count; ++i)
                out.push_back({(from + way * ((i + 0.5) / count)).cast<coord_t>(), unscale<double>(length) / count});
        }
    return out;
}

// Segments, each with a number, asked for the nearest.
class Numbered
{
public:
    void add(const Points &points, const bool closed, const int number)
    {
        for (size_t i{1}; i < points.size(); ++i)
            this->add(points[i - 1], points[i], number);
        if (closed && points.size() > 2)
            this->add(points.back(), points.front(), number);
    }
    void build() { m_tree = AABBTreeLines::LinesDistancer<Slic3r::Line>{m_segments}; }
    bool empty() const { return m_segments.empty(); }

    struct Found
    {
        int    number{0};
        double distance{0.}; // mm
    };
    Found nearest(const Point &point) const
    {
        const auto [distance, segment, at]{m_tree.distance_from_lines_extra<false>(point)};
        return {m_numbers[segment], unscale<double>(distance)};
    }

private:
    void add(const Point &from, const Point &to, const int number)
    {
        if (from == to)
            return;
        m_segments.emplace_back(from, to);
        m_numbers.push_back(number);
    }

    std::vector<Slic3r::Line>                   m_segments;
    std::vector<int>                            m_numbers;
    AABBTreeLines::LinesDistancer<Slic3r::Line> m_tree;
};

// Says of each wall lane which ring of its island it lies behind, and how deep.
void place_behind_faces(const Layer &layer, std::vector<Lane> &lanes)
{
    std::vector<Numbered> rings(layer.islands.size());
    for (size_t island{0}; island < layer.islands.size(); ++island) {
        const ExPolygon &outline{layer.islands[island].outline};
        rings[island].add(outline.contour.points, true, Lane::Outline);
        for (size_t hole{0}; hole < outline.holes.size(); ++hole)
            rings[island].add(outline.holes[hole].points, true, int(hole));
        rings[island].build();
    }

    struct Behind
    {
        double distance{0.}; // mm, from its ring
        Lane  *lane{nullptr};
    };
    std::map<std::pair<int /* island */, int /* ring */>, std::vector<Behind>> behind;
    for (Lane &lane : lanes) {
        if (lane.part < 0 || !is_wall(layer.parts[lane.part].kind) || lane.island < 0 || rings[lane.island].empty())
            continue;
        const std::vector<Sample> samples{samples_of(*lane.entity, scale_(std::max(lane.width, 0.1)))};
        std::map<int, std::pair<double /* length */, double /* distance times length */>> by_ring;
        for (const Sample &sample : samples) {
            const Numbered::Found found{rings[lane.island].nearest(sample.point)};
            by_ring[found.number].first += sample.length;
            by_ring[found.number].second += sample.length * found.distance;
        }
        if (by_ring.empty())
            continue;
        const auto most{std::max_element(by_ring.begin(), by_ring.end(),
            [](const auto &a, const auto &b) { return a.second.first < b.second.first; })};
        lane.face = most->first;
        if (layer.parts[lane.part].kind == PartKind::Face)
            lane.depth = 0;
        else
            behind[{lane.island, lane.face}].push_back({most->second.second / most->second.first, &lane});
    }
    // Lanes within half a line of each other are equally deep.
    for (auto &[ring, those] : behind) {
        std::stable_sort(those.begin(), those.end(),
            [](const Behind &a, const Behind &b) { return a.distance < b.distance; });
        int    depth{0};
        double start{0.};
        for (const Behind &one : those) {
            if (depth == 0 || one.distance - start > 0.5 * one.lane->width) {
                ++depth;
                start = one.distance;
            }
            one.lane->depth = depth;
        }
    }
}

// R11: an inner line with a stretch over air, for which the slicer has its own role, flow, speed and fan: a bridge, or
// with the overhang speeds on a line which does not lie fully on the layer below.
bool stretch_over_air(const Slic3r::Layer &source, const Line &line)
{
    constexpr float on_the_layer_below{0.001f}; // mm: the noise of a line along the border
    if (!line.role.is_perimeter())
        return false;
    if (line.bridge)
        return true;
    return line.overhang_attributes &&
        source.regions()[line.region]->region().config().enable_dynamic_overhang_speeds.value &&
        std::max(line.overhang_attributes->start_distance_from_prev_layer,
            line.overhang_attributes->end_distance_from_prev_layer) > on_the_layer_below;
}

// The walls behind one ring of an island are printed together: with such a stretch in an inner line of them, all of
// them are printed as the slicer made them, and their wall parts say so.
void keep_rows_over_air(const Slic3r::Layer &source, const Layer &layer, LayerLanes &lanes)
{
    std::set<std::pair<int /* island */, int /* face */>> rows;
    for (const Lane &lane : lanes.lanes)
        if (lane.depth >= 0 && layer.parts[lane.part].kind == PartKind::Wall &&
            std::any_of(lane.lines.begin(), lane.lines.end(),
                [&](const size_t line) { return stretch_over_air(source, layer.lines[line]); }))
            rows.insert({lane.island, lane.face});
    for (Lane &lane : lanes.lanes)
        if (lane.depth >= 0 && rows.count({lane.island, lane.face}) > 0) {
            lane.over_air = true;
            if (layer.parts[lane.part].kind == PartKind::Wall)
                lanes.parts[lane.part].kept = KeptPart::OverAir;
        }
}

LayerLanes lanes_of_layer(const PrintObject &object, const Layer &layer)
{
    LayerLanes out;
    for (const Chain &chain : chains_of(layer))
        out.lanes.push_back(kept_lane(layer, chain));

    out.parts.resize(layer.parts.size());
    for (size_t index{0}; index < layer.parts.size(); ++index) {
        const Part &part{layer.parts[index]};
        PartLanes  &counted{out.parts[index]};
        // Walls and solid areas are the slicer's laying, ours to order; the rest is kept by rule.
        counted.kept = part.kind == PartKind::Wall || part.kind == PartKind::Solid ? KeptPart::SlicersLaying :
                                                                                     KeptPart::ByKind;
        for (const size_t line : part.lines)
            counted.normal += layer.lines[line].plastic();
    }
    for (const Lane &lane : out.lanes)
        if (lane.part >= 0)
            out.parts[lane.part].plastic += lane.plastic;

    place_behind_faces(layer, out.lanes);
    if (layer.object_layer >= 0)
        keep_rows_over_air(*object.layers()[layer.object_layer], layer, out);
    return out;
}

const char *name_of(const PartKind kind)
{
    switch (kind) {
    case PartKind::Face: return "face";
    case PartKind::Wall: return "wall";
    case PartKind::Bridge: return "bridge";
    case PartKind::Top: return "top";
    case PartKind::Solid: return "solid infill";
    case PartKind::Sparse: return "sparse infill";
    case PartKind::Support: return "support";
    case PartKind::SupportInterface: return "support interface";
    }
    return "";
}

} // namespace

bool plastic_fits(const Part &part, const PartLanes &lanes)
{
    if (lanes.kept)
        return std::abs(lanes.plastic - lanes.normal) <= 1e-6;
    const double noise{1e-9 + 1e-9 * part.need};
    const double off{std::abs(lanes.plastic - part.need)};
    return off <= 0.005 * part.need + noise || off <= std::abs(lanes.normal - part.need) + noise;
}

void check_lanes(const PrintObject &object, const Volume &volume, const Lanes &lanes)
{
    for (size_t index{1}; index < volume.layers.size(); ++index) {
        const Layer &layer{volume.layers[index]};
        const auto   stop = [&object, &layer](const std::string &what) {
            std::ostringstream text;
            text << "Arachne3D\xC2\xB2: the lanes of " << object.model_object()->name << " on the layer at "
                 << std::fixed << std::setprecision(2) << layer.print_z << " mm do not hold the lines of the slicer: "
                 << what << '.';
            throw Slic3r::SlicingError(text.str());
        };
        if (index >= lanes.layers.size() || lanes.layers[index].parts.size() != layer.parts.size())
            stop("the layer or one of its parts has no lanes");
        const LayerLanes &of_layer{lanes.layers[index]};

        std::vector<int>    held(layer.lines.size(), 0);
        std::vector<double> plastic(layer.parts.size(), 0.);
        for (const Lane &lane : of_layer.lanes) {
            for (const size_t line : lane.lines)
                ++held.at(line);
            if (lane.part >= 0)
                plastic.at(lane.part) += plastic_of(*lane.entity);
        }
        for (size_t line{0}; line < layer.lines.size(); ++line)
            if (held[line] != 1) {
                const int part{layer.lines[line].part};
                stop(std::string{"a line of the "} + (part < 0 ? "ironing" : name_of(layer.parts[part].kind)) +
                    " part is in " + std::to_string(held[line]) + " lanes");
            }
        for (size_t p{0}; p < layer.parts.size(); ++p) {
            double lines{0.};
            for (const size_t line : layer.parts[p].lines)
                lines += layer.lines[line].plastic();
            if (!plastic_fits(layer.parts[p], {of_layer.parts[p].kept, plastic[p], lines}))
                stop(std::string{"the "} + name_of(layer.parts[p].kind) + " part has " + std::to_string(plastic[p]) +
                    " mm3 in its lanes and " + std::to_string(lines) + " mm3 in its lines");
        }
    }
}

std::shared_ptr<const Lanes> make_lanes(
    const PrintObject &object, const Volume &volume, const std::function<void()> &throw_if_canceled)
{
    auto lanes{std::make_shared<Lanes>()};
    lanes->layers.resize(volume.layers.size());
    tbb::parallel_for(tbb::blocked_range<size_t>(0, volume.layers.size()),
        [&](const tbb::blocked_range<size_t> &range) {
            for (size_t index{range.begin()}; index < range.end(); ++index) {
                throw_if_canceled();
                lanes->layers[index] = lanes_of_layer(object, volume.layers[index]);
            }
        });
    if (lanes_for_test)
        lanes_for_test(*lanes);
    return lanes;
}

} // namespace Slic3r::Arachne3D2

///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Lanes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <utility>

#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Arachne/WallToolPaths.hpp"
#include "libslic3r/Arachne/utils/ExtrusionLine.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Fill/FillBase.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r::Arachne3D2 {

namespace {

bool is_wall(const PartKind kind) { return kind == PartKind::Face || kind == PartKind::Wall; }

// Lines which follow each other end to start: one line of the slicer, a loop or a chain of paths.
struct Chain
{
    std::vector<size_t> lines;
    bool                closed{false};
};

bool same_line(const Line &before, const Line &after)
{
    // Only walls are made of several paths.
    const auto sort = [](const Line &line) {
        return line.role.is_perimeter() ? 1 : line.role == ExtrusionRole::GapFill ? 2 : 0;
    };
    return sort(before) != 0 && sort(before) == sort(after) && before.part == after.part &&
        before.region == after.region && before.island == after.island && before.pass_index == after.pass_index &&
        before.polyline.last_point() == after.polyline.first_point();
}

std::vector<Chain> chains_of(const Layer &layer)
{
    std::vector<Chain> out;
    for (size_t index{0}; index < layer.lines.size(); ++index)
        if (!out.empty() && same_line(layer.lines[index - 1], layer.lines[index]))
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

double min_bead_width(const PrintObject &object)
{
    const ConfigOptionFloatOrPercent  &width{object.config().min_bead_width};
    const std::vector<double>         &nozzles{object.print()->config().nozzle_diameter.values};
    return width.percent ? 0.01 * width.value * *std::min_element(nozzles.begin(), nozzles.end()) : width.value;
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

std::unique_ptr<ExtrusionEntity> entity_of(ExtrusionPaths &&paths, const bool closed, const bool oriented)
{
    if (closed)
        return std::make_unique<ExtrusionLoop>(std::move(paths));
    if (paths.size() > 1)
        return std::make_unique<ExtrusionMultiPath>(paths);
    if (oriented)
        return std::make_unique<ExtrusionPathOriented>(paths.front().polyline, paths.front().attributes());
    return std::make_unique<ExtrusionPath>(std::move(paths.front()));
}

// Width, height and plastic of a lane, from its paths.
void measure(Lane &lane)
{
    double length{0.}, width{0.}, height{0.};
    lane.plastic = 0.;
    for (const ExtrusionPath *path : paths_of(*lane.entity)) {
        const double of_path{unscale<double>(path->polyline.length())};
        length += of_path;
        width += of_path * path->width();
        height += of_path * path->height();
        lane.plastic += of_path * path->mm3_per_mm();
    }
    if (length > 0.) {
        lane.width  = width / length;
        lane.height = height / length;
    }
}

// A piece of a lane, asked about.
struct Sample
{
    Point  point;
    Vec2d  way; // unit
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
                out.push_back({(from + way * ((i + 0.5) / count)).cast<coord_t>(), way / length,
                    unscale<double>(length) / count});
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
        Vec2d  way{Vec2d::Zero()};
    };
    Found nearest(const Point &point) const
    {
        const auto [distance, segment, at]{m_tree.distance_from_lines_extra<false>(point)};
        return {m_numbers[segment], unscale<double>(distance),
            (m_segments[segment].b - m_segments[segment].a).cast<double>().normalized()};
    }

private:
    void add(const Point &from, const Point &to, const int number)
    {
        if (from == to)
            return;
        m_segments.emplace_back(from, to);
        m_numbers.push_back(number);
    }

    std::vector<Slic3r::Line>                    m_segments;
    std::vector<int>                             m_numbers;
    AABBTreeLines::LinesDistancer<Slic3r::Line>  m_tree;
};

// What a lane is called: the role and index of the lines it lies on for the longest, and of those the line it lies on
// the longest. `weight`: mm per line of the layer.
size_t called_after(const Layer &layer, const std::vector<std::pair<size_t, double>> &weight)
{
    const auto of_its_name = [&](const size_t line) {
        double all{0.};
        for (const auto &[other, length] : weight)
            if (layer.lines[other].role == layer.lines[line].role &&
                layer.lines[other].perimeter_index == layer.lines[line].perimeter_index)
                all += length;
        return all;
    };
    return std::max_element(weight.begin(), weight.end(), [&](const auto &a, const auto &b) {
        const double name_a{of_its_name(a.first)}, name_b{of_its_name(b.first)};
        return name_a != name_b ? name_a < name_b : a.second < b.second;
    })->first;
}

void add_weight(std::vector<std::pair<size_t, double>> &weight, const size_t line, const double length)
{
    const auto found{std::find_if(weight.begin(), weight.end(), [line](const auto &w) { return w.first == line; })};
    if (found == weight.end())
        weight.emplace_back(line, length);
    else
        found->second += length;
}

ExtrusionPath path_of(const Line &line)
{
    ExtrusionAttributes attributes{line.role, ExtrusionFlow{line.mm3_per_mm, line.width, line.height}};
    attributes.perimeter_index     = line.perimeter_index;
    attributes.pass_index          = line.pass_index;
    attributes.overhang_attributes = line.overhang_attributes;
    return {line.polyline, attributes};
}

Lane kept_lane(const Layer &layer, const Chain &chain)
{
    ExtrusionPaths                         paths;
    std::vector<std::pair<size_t, double>> weight;
    for (const size_t index : chain.lines) {
        paths.push_back(path_of(layer.lines[index]));
        add_weight(weight, index, layer.lines[index].length());
    }
    const Line &named{layer.lines[called_after(layer, weight)]};
    Lane        lane;
    lane.maker           = Maker::Kept;
    lane.role            = named.role;
    lane.perimeter_index = named.perimeter_index;
    lane.part            = named.part;
    lane.island          = named.island;
    lane.lines           = chain.lines;
    lane.entity          = entity_of(std::move(paths), chain.closed, layer.lines[chain.lines.front()].fixed_direction);
    measure(lane);
    return lane;
}

// R11: whether the walls of a part have a stretch of inner wall over air, for which the slicer has its own role,
// flow, speed and fan.
bool stretch_over_air(const Slic3r::Layer &source, const Layer &layer, const Part &part)
{
    constexpr float on_the_layer_below{0.001f}; // mm: the noise of a line along the border
    return std::any_of(part.lines.begin(), part.lines.end(), [&](const size_t index) {
        const Line &line{layer.lines[index]};
        if (!line.role.is_perimeter())
            return false;
        if (line.bridge)
            return true;
        return line.overhang_attributes &&
            source.regions()[line.region]->region().config().enable_dynamic_overhang_speeds.value &&
            std::max(line.overhang_attributes->start_distance_from_prev_layer,
                line.overhang_attributes->end_distance_from_prev_layer) > on_the_layer_below;
    });
}

// The ground of lines with the corners in full, as the slicer's loops lie in each other: where one path of a line of
// the slicer ends and the next starts, and where a loop closes, the corner is that of a corner within a path.
Polygons ground_of(const Layer &layer, const std::vector<const Chain *> &chains)
{
    const auto widened = [](const Polyline &polyline, const double spacing) {
        return offset(polyline, float(scale_(0.5 * spacing)), ClipperLib::jtMiter, DefaultMiterLimit);
    };
    Polygons out;
    for (const Chain *chain : chains) {
        const size_t count{chain->lines.size()};
        for (size_t i{0}; i < count; ++i) {
            const Line &line{layer.lines[chain->lines[i]]};
            polygons_append(out, widened(line.polyline, line.spacing()));
            if (i + 1 == count && !chain->closed)
                continue;
            const Line &next{layer.lines[chain->lines[(i + 1) % count]]};
            polygons_append(out,
                widened(Polyline{Points{line.polyline.points[line.polyline.size() - 2], line.polyline.last_point(),
                            next.polyline.points[1]}},
                    std::min(line.spacing(), next.spacing())));
        }
    }
    return out;
}

// Where the walls of a part are laid: the ground of its lines, less what a part before it holds.
ExPolygons band_of(const Layer &layer, const size_t part, const std::vector<const Chain *> &chains,
    const double resolution)
{
    ExPolygons taken;
    for (size_t before{0}; before < part; ++before)
        if (layer.parts[before].island == layer.parts[part].island)
            append(taken, layer.parts[before].area);
    ExPolygons band{union_ex(ground_of(layer, chains))};
    if (!taken.empty())
        band = diff_ex(band, taken);
    // Small gaps between the grounds of neighbouring lines are closed, by no more than the resolution of the G-code.
    return closing_ex(to_polygons(band), float(scale_(0.5 * resolution)));
}

struct LaidLine
{
    ExtrusionPaths paths;
    bool           closed{false};
};

// Arachne on a band, with as many lines as it takes to leave nothing of it open, from `perimeters` on.
std::vector<LaidLine> lay_walls(
    const PrintObject &object, const ExPolygons &band, const Flow &flow, const int perimeters)
{
    std::vector<LaidLine> out;
    if (band.empty())
        return out;
    const Polygons    outline{to_polygons(band)};
    const coord_t     spacing{flow.scaled_spacing()};
    const BoundingBox bbox{get_extents(outline)};
    const size_t      most{1 + size_t(std::max(bbox.size().x(), bbox.size().y()) / spacing)};
    Arachne::Perimeters toolpaths;
    for (size_t count{size_t(std::max(1, perimeters))};; count = std::min(2 * count, most)) {
        Arachne::WallToolPaths walls{outline, spacing, spacing, count, 0, flow.height(), object.config(),
            object.print()->config()};
        toolpaths = walls.getToolPaths();
        if (count >= most || area(walls.getInnerContour()) <= 0.01 * sqr(double(spacing)))
            break;
    }
    for (const Arachne::Perimeter &inset : toolpaths)
        for (const Arachne::ExtrusionLine &line : inset) {
            if (line.junctions.size() < 2)
                continue;
            LaidLine laid;
            extrusion_paths_append(laid.paths, line, ExtrusionRole::Perimeter, flow, 1);
            if (laid.paths.empty())
                continue;
            laid.closed = line.is_closed && laid.paths.front().first_point() == laid.paths.back().last_point();
            out.push_back(std::move(laid));
        }
    return out;
}

// Gives a laid lane the name of the lines it lies on and, if asked, their sense.
void name_after(const Layer &layer, const Numbered &lines, Lane &lane, const coord_t step, const bool their_sense)
{
    std::vector<std::pair<size_t, double>> weight;
    double                                 along{0.};
    for (const Sample &sample : samples_of(*lane.entity, step)) {
        const Numbered::Found found{lines.nearest(sample.point)};
        add_weight(weight, size_t(found.number), sample.length);
        along += sample.way.dot(found.way) * sample.length;
    }
    if (weight.empty())
        return;
    const size_t named{called_after(layer, weight)};
    lane.lines           = {named};
    lane.role            = layer.lines[named].role;
    lane.perimeter_index = layer.lines[named].perimeter_index;

    const auto rename = [&lane](ExtrusionPath &path) {
        ExtrusionAttributes attributes{path.attributes()};
        attributes.role            = lane.role;
        attributes.perimeter_index = lane.perimeter_index;
        path.set_attributes(attributes);
    };
    const bool reverse{their_sense && along < 0.};
    if (auto *loop{dynamic_cast<ExtrusionLoop *>(lane.entity.get())}) {
        std::for_each(loop->paths.begin(), loop->paths.end(), rename);
        if (reverse)
            loop->reverse_loop();
    } else if (auto *multi_path{dynamic_cast<ExtrusionMultiPath *>(lane.entity.get())}) {
        std::for_each(multi_path->paths.begin(), multi_path->paths.end(), rename);
        if (reverse)
            multi_path->reverse();
    } else {
        rename(dynamic_cast<ExtrusionPath &>(*lane.entity));
        if (reverse)
            lane.entity->reverse();
    }
}

// The direction the lines of a part run, radians in [0, pi): that of most of their length, long pieces counting
// more, so that the turns along the border do not count.
double direction_of(const Layer &layer, const std::vector<size_t> &lines)
{
    std::array<double, 180> weight{};
    std::vector<std::pair<double, double>> pieces; // degrees, weight
    for (const size_t index : lines)
        for (const Slic3r::Line &segment : layer.lines[index].polyline.lines()) {
            const Vec2d  way{(segment.b - segment.a).cast<double>()};
            const double degrees{std::fmod(Geometry::rad2deg(std::atan2(way.y(), way.x())) + 360., 180.)};
            const double of_piece{way.squaredNorm()};
            weight[size_t(degrees) % 180] += of_piece;
            pieces.emplace_back(degrees, of_piece);
        }
    const double most{double(std::max_element(weight.begin(), weight.end()) - weight.begin()) + 0.5};
    double       sum{0.}, of_all{0.};
    for (const auto &[degrees, of_piece] : pieces) {
        const double off{std::remainder(degrees - most, 180.)};
        if (std::abs(off) <= 1.5) {
            sum += off * of_piece;
            of_all += of_piece;
        }
    }
    return Geometry::deg2rad(std::fmod(most + (of_all > 0. ? sum / of_all : 0.) + 180., 180.));
}

// The straight lines of the slicer on the area of a solid part, their spacing fitted to it by the filler.
std::vector<Lane> lay_solid(const PrintObject &object, const Slic3r::Layer &source, const Layer &layer,
    const size_t part_index)
{
    const Part &part{layer.parts[part_index]};
    Numbered    lines;
    size_t      longest{part.lines.front()};
    for (const size_t index : part.lines) {
        lines.add(layer.lines[index].polyline.points, false, int(index));
        if (layer.lines[index].length() > layer.lines[longest].length())
            longest = index;
    }
    lines.build();
    const Flow flow{source.regions()[layer.lines[longest].region]->flow(frSolidInfill, part.height)};

    std::unique_ptr<Fill> filler{Fill::new_from_type(ipRectilinear)};
    filler->set_bounding_box(object.bounding_box());
    filler->z       = layer.print_z;
    filler->angle   = float(direction_of(layer, part.lines));
    filler->overlap = 0.;
    FillParams params;
    params.density                    = 1.f;
    params.dont_adjust                = false;
    params.anchor_length              = 1000.f;
    params.anchor_length_max          = 1000.f;
    params.resolution                 = object.print()->config().gcode_resolution.value;
    params.prefer_clockwise_movements = object.print()->config().prefer_clockwise_movements;

    std::vector<Lane> out;
    for (const ExPolygon &expolygon : part.area) {
        filler->spacing = flow.spacing();
        const Surface surface{stInternalSolid, expolygon};
        Polylines     filled;
        try {
            filled = filler->fill_surface(&surface, params);
        } catch (const InfillFailedException &) {
        }
        const Flow fitted{flow.with_spacing(float(filler->spacing))};
        for (Polyline &polyline : filled) {
            if (polyline.size() < 2)
                continue;
            ExtrusionPaths paths;
            paths.emplace_back(std::move(polyline),
                ExtrusionAttributes{ExtrusionRole::SolidInfill,
                    ExtrusionFlow{fitted.mm3_per_mm(), fitted.width(), fitted.height()}});
            Lane lane;
            lane.maker  = Maker::Laid;
            lane.part   = int(part_index);
            lane.island = part.island;
            lane.entity = entity_of(std::move(paths), false, params.prefer_clockwise_movements);
            name_after(layer, lines, lane, flow.scaled_spacing(), false);
            measure(lane);
            out.push_back(std::move(lane));
        }
    }
    return out;
}

// The lanes of a wall part which is laid: those too thin to be laid as they are, the rest anew.
std::vector<Lane> lay_wall_part(const PrintObject &object, const Slic3r::Layer &source, const Layer &layer,
    const size_t part_index, const std::vector<const Chain *> &chains)
{
    const Part  &part{layer.parts[part_index]};
    const double thinnest{min_bead_width(object) - EPSILON};

    std::vector<Lane>          out;
    std::vector<const Chain *> laid;
    Numbered                   lines;
    size_t                     longest{part.lines.front()};
    for (const Chain *chain : chains) {
        const bool thin{std::all_of(chain->lines.begin(), chain->lines.end(),
            [&](const size_t index) { return layer.lines[index].width < thinnest; })};
        if (thin) {
            out.push_back(kept_lane(layer, *chain));
            continue;
        }
        laid.push_back(chain);
        for (const size_t index : chain->lines) {
            lines.add(layer.lines[index].polyline.points, false, int(index));
            if (layer.lines[index].length() > layer.lines[longest].length())
                longest = index;
        }
    }
    if (laid.empty())
        return out;
    lines.build();

    // Their spacing is that of an inner wall of this height, whatever the walls of this part were called.
    const LayerRegion &region{*source.regions()[layer.lines[longest].region]};
    const Flow         flow{region.flow(frPerimeter, part.height)};
    const ExPolygons   band{band_of(layer, part_index, laid, object.print()->config().gcode_resolution.value)};
    for (LaidLine &line : lay_walls(object, band, flow, region.region().config().perimeters.value)) {
        Lane lane;
        lane.maker  = Maker::Laid;
        lane.part   = int(part_index);
        lane.island = part.island;
        lane.entity = entity_of(std::move(line.paths), line.closed, false);
        name_after(layer, lines, lane, flow.scaled_spacing(), true);
        measure(lane);
        out.push_back(std::move(lane));
    }
    return out;
}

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

LayerLanes lanes_of_layer(const PrintObject &object, const Layer &layer)
{
    const Slic3r::Layer *source{layer.object_layer < 0 ? nullptr : object.layers()[layer.object_layer]};

    const std::vector<Chain>                chains{chains_of(layer)};
    std::vector<std::vector<const Chain *>> of_part(layer.parts.size());
    std::vector<const Chain *>              of_none;
    for (const Chain &chain : chains) {
        const int part{layer.lines[chain.lines.front()].part};
        (part < 0 ? of_none : of_part[part]).push_back(&chain);
    }

    LayerLanes out;
    out.parts.resize(layer.parts.size());
    const auto keep = [&](const std::vector<const Chain *> &those) {
        for (const Chain *chain : those)
            out.lanes.push_back(kept_lane(layer, *chain));
    };
    for (size_t index{0}; index < layer.parts.size(); ++index) {
        const Part &part{layer.parts[index]};
        PartLanes  &counted{out.parts[index]};
        const size_t before{out.lanes.size()};
        if (part.kind == PartKind::Wall && stretch_over_air(*source, layer, part)) {
            counted.kept = KeptPart::OverAir;
            keep(of_part[index]);
        } else if (part.kind == PartKind::Wall) {
            for (Lane &lane : lay_wall_part(object, *source, layer, index, of_part[index]))
                out.lanes.push_back(std::move(lane));
        } else if (part.kind == PartKind::Solid) {
            for (Lane &lane : lay_solid(object, *source, layer, index))
                out.lanes.push_back(std::move(lane));
        } else {
            counted.kept = KeptPart::ByKind;
            keep(of_part[index]);
        }
        for (size_t lane{before}; lane < out.lanes.size(); ++lane)
            counted.plastic += out.lanes[lane].plastic;
        for (const size_t line : part.lines)
            counted.normal += layer.lines[line].plastic();
    }
    keep(of_none);
    place_behind_faces(layer, out.lanes);
    return out;
}

} // namespace

bool plastic_fits(const Part &part, const PartLanes &lanes)
{
    const double noise{1e-9 + 1e-9 * part.need};
    const double off{std::abs(lanes.plastic - part.need)};
    return off <= 0.005 * part.need + noise || off <= std::abs(lanes.normal - part.need) + noise;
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
    return lanes;
}

} // namespace Slic3r::Arachne3D2

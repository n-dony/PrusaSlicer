// Arachne3D², stage 1: the print path can be selected, has its step, and the final volume of an object (docs: plan
// 2026-12-29-arachne3d2-plan.md, STEP-06 and STEP-07). Nothing is printed from it yet.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <boost/filesystem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "arachne3d_fixtures.hpp"
#include "libslic3r/Arachne3D2/Lanes.hpp"
#include "libslic3r/Arachne3D2/Selection.hpp"
#include "libslic3r/Arachne3D2/Volume.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/Geometry.hpp"
#include "route_fixtures.hpp"

using namespace Slic3r;
using namespace Arachne3DTest;
using Arachne3D2::Lane;
using Arachne3D2::Lanes;
using Arachne3D2::Maker;
using Arachne3D2::PartKind;
using Arachne3D2::Volume;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

const Items path_3d2{{"print_path", "arachne3d2"}};
const Items path_normal{{"print_path", "normal"}};

const Items plain{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "3"}, {"skirts", "0"},
    {"fill_density", "15%"}};

TriangleMesh box(const double height = 2.) { return make_cube(20., 20., height); }

// A plate with two round holes.
TriangleMesh holed_plate() { return RouteTest::Parts::plate(30., 20., {{{8., 10.}, 4.}, {{22., 10.}, 3.}}, 2.); }

// A stem of 10 x 10 mm with a cap of 20 x 20 mm on it.
TriangleMesh mushroom()
{
    TriangleMesh stem{make_cube(10., 10., 2.)};
    stem.translate(5.f, 5.f, 0.f);
    TriangleMesh cap{make_cube(20., 20., 1.)};
    cap.translate(0.f, 0.f, 2.f);
    stem.merge(cap);
    return stem;
}

// A slab over two walls.
TriangleMesh bridge()
{
    TriangleMesh left{make_cube(5., 20., 3.)};
    TriangleMesh right{make_cube(5., 20., 3.)};
    right.translate(15.f, 0.f, 0.f);
    TriangleMesh slab{make_cube(20., 20., 1.)};
    slab.translate(0.f, 0.f, 3.f);
    left.merge(right);
    left.merge(slab);
    return left;
}

void set_range(ModelObject &object, const double from, const double to, const Items &items)
{
    ModelConfig &range{object.layer_config_ranges[{from, to}]};
    range.set_deserialize_strict("layer_height", "0.2");
    for (const auto &[key, value] : items)
        range.set_deserialize_strict(key, value);
}

const Volume &volume_of(const PrintObject &object)
{
    REQUIRE(object.arachne_3d2_volume() != nullptr);
    return *object.arachne_3d2_volume();
}

std::vector<std::string> warnings_of(Print &print)
{
    std::vector<std::string> out;
    for (const auto &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        out.push_back(warning.message);
    return out;
}

std::size_t count_with(const std::vector<std::string> &texts, const std::string &part)
{
    return std::count_if(texts.begin(), texts.end(),
        [&part](const std::string &text) { return text.find(part) != std::string::npos; });
}

// Every extrusion path of the normal print of one object, by its print height, as the G-code generator finds it.
std::map<long long, std::vector<const ExtrusionPath *>> normal_paths(const PrintObject &object)
{
    std::map<long long, std::vector<const ExtrusionPath *>> out;
    const auto key = [](const double z) { return std::llround(z * 1000.); };
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions()) {
            auto &paths{out[key(layer->print_z)]};
            collect_paths(region->perimeters(), paths);
            collect_paths(region->fills(), paths);
            for (const ExtrusionEntityCollection &sub_pass : region->external_sub_passes())
                collect_paths(sub_pass, paths);
        }
    for (const SupportLayer *layer : object.support_layers())
        collect_paths(layer->support_fills, out[key(layer->print_z)]);
    for (auto &[z, paths] : out)
        paths.erase(std::remove_if(paths.begin(), paths.end(),
                        [](const ExtrusionPath *path) { return path->polyline.size() < 2; }),
            paths.end());
    return out;
}

double plastic_of(const ExtrusionPath &path) { return path.mm3_per_mm() * unscale<double>(path.polyline.length()); }

double mm2(const ExPolygons &area_) { return area(area_) * sqr(SCALING_FACTOR); }

// The ground the normal lines cover, by the slicer's own measure of a line's spacing; ironing fills nothing.
ExPolygons covered_by(const std::vector<const ExtrusionPath *> &paths)
{
    Polygons covered;
    for (const ExtrusionPath *path : paths) {
        if (path->role() == ExtrusionRole::Ironing)
            continue;
        const bool   round{path->role().is_bridge() && std::abs(path->width() - path->height()) < 1e-4f};
        const double spacing{round ? double(Flow::bridging_flow(path->width(), 0.f).spacing()) :
                                     path->mm3_per_mm() / double(path->height())};
        polygons_append(covered, offset(path->polyline, float(scale_(0.5 * spacing))));
    }
    return union_ex(covered);
}

// How much of a line lies inside an area.
double share_inside(const Polyline &line, const ExPolygons &area_)
{
    double inside{0.};
    for (const Polyline &piece : intersection_pl(Polylines{line}, offset_ex(area_, float(scale_(0.002)))))
        inside += piece.length();
    return inside / line.length();
}

// What STEP-07 asks of every volume: nothing of the normal print is lost or added, and every line has its part.
void check_accounts(const PrintObject &object)
{
    const Volume &volume{volume_of(object)};
    const auto    normal{normal_paths(object)};
    REQUIRE_FALSE(volume.layers.empty());

    std::size_t lines_seen{0};
    for (const Arachne3D2::Layer &layer : volume.layers) {
        CAPTURE(layer.print_z);
        const auto found{normal.find(std::llround(layer.print_z * 1000.))};
        REQUIRE(found != normal.end());
        const std::vector<const ExtrusionPath *> &paths{found->second};

        // The plastic of the layer is that of the normal lines, exactly.
        REQUIRE(layer.lines.size() == paths.size());
        lines_seen += layer.lines.size();
        double of_normal{0.}, of_volume{0.};
        for (const ExtrusionPath *path : paths)
            of_normal += plastic_of(*path);
        for (const Arachne3D2::Line &line : layer.lines)
            of_volume += line.plastic();
        if (of_normal > 0.)
            CHECK_THAT(of_volume, WithinRel(of_normal, 1e-12));

        // The parts are the ground the lines cover, and no ground is in two of them.
        const double covered{mm2(covered_by(paths))};
        double       of_parts{0.};
        for (const Arachne3D2::Part &part : layer.parts)
            of_parts += mm2(part.area);
        if (covered > 0.) {
            CAPTURE(covered, of_parts);
            CHECK(std::abs(of_parts - covered) <= 0.005 * covered);
        }
        for (std::size_t first{0}; first < layer.parts.size(); ++first)
            for (std::size_t second{first + 1}; second < layer.parts.size(); ++second)
                CHECK(mm2(intersection_ex(layer.parts[first].area, layer.parts[second].area)) < 0.001);

        // Every line but ironing lies in exactly one part.
        std::vector<int> listed(layer.lines.size(), 0);
        for (std::size_t index{0}; index < layer.parts.size(); ++index) {
            const Arachne3D2::Part &part{layer.parts[index]};
            CHECK_THAT(part.need, WithinAbs(mm2(part.area) * part.height, 1e-9));
            for (const std::size_t line : part.lines) {
                ++listed[line];
                CHECK(layer.lines[line].part == int(index));
            }
        }
        for (std::size_t index{0}; index < layer.lines.size(); ++index) {
            const Arachne3D2::Line &line{layer.lines[index]};
            CHECK(listed[index] == (line.ironing ? 0 : 1));
            CHECK((line.part < 0) == line.ironing);
            // A line of a layer of the object is in one of its islands.
            if (line.region >= 0)
                CHECK(line.island >= 0);
        }
    }
    std::size_t paths_in_all{0};
    for (const auto &[z, paths] : normal)
        paths_in_all += paths.size();
    CHECK(lines_seen == paths_in_all);
}

std::vector<const Arachne3D2::Line *> lines_where(const Volume &volume,
    const std::function<bool(const Arachne3D2::Layer &, const Arachne3D2::Line &)> &holds)
{
    std::vector<const Arachne3D2::Line *> out;
    for (const Arachne3D2::Layer &layer : volume.layers)
        for (const Arachne3D2::Line &line : layer.lines)
            if (holds(layer, line))
                out.push_back(&line);
    return out;
}

bool has_part(const Volume &volume, const PartKind kind)
{
    return std::any_of(volume.layers.begin(), volume.layers.end(), [kind](const Arachne3D2::Layer &layer) {
        return std::any_of(layer.parts.begin(), layer.parts.end(),
            [kind](const Arachne3D2::Part &part) { return part.kind == kind; });
    });
}

// A volume written out, so that two can be compared.
std::string text_of(const Volume &volume)
{
    std::ostringstream out;
    out << std::fixed << std::setprecision(6);
    for (const Arachne3D2::Layer &layer : volume.layers) {
        out << "layer " << layer.print_z << ' ' << layer.height << ' ' << layer.islands.size() << '\n';
        for (const Arachne3D2::Line &line : layer.lines) {
            out << "line " << line.width << ' ' << line.height << ' ' << line.mm3_per_mm << ' ' << line.part << ' '
                << line.island << ' ' << line.face << line.hole << line.over_air << line.top << line.acts;
            write_points(out, line.polyline.points);
            out << '\n';
        }
        for (const Arachne3D2::Part &part : layer.parts)
            out << "part " << int(part.kind) << ' ' << part.island << ' ' << part.height << ' ' << part.need << '\n';
    }
    return out.str();
}

// STEP-01 Part B: the lanes.

const Items arachne_3d2{{"print_path", "arachne3d2"}, {"perimeter_generator", "arachne"}};
const Items classic_3d2{{"print_path", "arachne3d2"}, {"perimeter_generator", "classic"}};

std::shared_ptr<const Lanes> lanes_of(const PrintObject &object)
{
    return Arachne3D2::make_lanes(object, volume_of(object), []() {});
}

std::vector<const ExtrusionPath *> paths_of(const Lane &lane)
{
    std::vector<const ExtrusionPath *> out;
    collect_paths(*lane.entity, out);
    return out;
}

// The slicer's loops, multi-paths and paths of one layer: what a lane is a copy of.
void collect_entities(const ExtrusionEntity &entity, std::vector<const ExtrusionEntity *> &out)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *child : collection->entities)
            collect_entities(*child, out);
    } else {
        out.push_back(&entity);
    }
}

std::vector<const ExtrusionPath *> paths_of_entity(const ExtrusionEntity &entity)
{
    std::vector<const ExtrusionPath *> all, out;
    collect_paths(entity, all);
    for (const ExtrusionPath *path : all)
        if (path->polyline.size() >= 2)
            out.push_back(path);
    return out;
}

// An entity written out: its class, its loop role, and every path with geometry with all its attributes and points.
std::string signature(const ExtrusionEntity &entity)
{
    std::ostringstream out;
    out << std::setprecision(17);
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)})
        out << "loop " << int(loop->loop_role()) << '\n';
    else if (dynamic_cast<const ExtrusionMultiPath *>(&entity) != nullptr)
        out << "multipath\n";
    else
        out << "path\n";
    for (const ExtrusionPath *path : paths_of_entity(entity)) {
        write_path(out, *path);
        out << "crossing " << path->attributes().maybe_self_crossing << '\n';
    }
    return out.str();
}

// The lines of one layer of the normal print, each written out: the faces, the walls behind them with gap fill, the
// solid infill, and all of them.
struct NormalLines
{
    std::vector<std::string> face, behind, solid, all;
};

NormalLines normal_lines(const Layer &layer)
{
    NormalLines out;
    const auto take = [&out](const ExtrusionEntity &top) {
        std::vector<const ExtrusionEntity *> entities;
        collect_entities(top, entities);
        for (const ExtrusionEntity *entity : entities) {
            const std::vector<const ExtrusionPath *> paths{paths_of_entity(*entity)};
            if (paths.empty())
                continue;
            const std::string   text{signature(*entity)};
            const ExtrusionRole role{paths.front()->role()};
            out.all.push_back(text);
            if (role.is_perimeter())
                (paths.front()->attributes().perimeter_index == std::optional<uint16_t>{0} ? out.face : out.behind)
                    .push_back(text);
            else if (role == ExtrusionRole::GapFill)
                out.behind.push_back(text);
            else if (role == ExtrusionRole::SolidInfill)
                out.solid.push_back(text);
        }
    };
    for (const LayerRegion *region : layer.regions()) {
        take(region->perimeters());
        take(region->fills());
        for (const ExtrusionEntityCollection &sub_pass : region->external_sub_passes())
            take(sub_pass);
    }
    for (std::vector<std::string> *texts : {&out.face, &out.behind, &out.solid, &out.all})
        std::sort(texts->begin(), texts->end());
    return out;
}

std::vector<std::string> signatures(const Arachne3D2::LayerLanes &lanes,
    const std::function<bool(const Lane &)> &holds = [](const Lane &) { return true; })
{
    std::vector<std::string> out;
    for (const Lane &lane : lanes.lanes)
        if (holds(lane))
            out.push_back(signature(*lane.entity));
    std::sort(out.begin(), out.end());
    return out;
}

// The wall paths of one layer of the normal print: the face and what lies behind it.
struct NormalWalls { std::vector<const ExtrusionPath *> face, inner; };

NormalWalls normal_walls(const Layer &layer)
{
    NormalWalls out;
    for (const LayerRegion *region : layer.regions()) {
        std::vector<const ExtrusionPath *> paths;
        collect_paths(region->perimeters(), paths);
        for (const ExtrusionPath *path : paths)
            (path->attributes().perimeter_index == std::optional<uint16_t>{0} ? out.face : out.inner).push_back(path);
    }
    return out;
}

// The distance to the nearest of `paths`, mm, and that path.
std::pair<double, const ExtrusionPath *> nearest(const std::vector<const ExtrusionPath *> &paths, const Point &point)
{
    std::pair<double, const ExtrusionPath *> best{std::numeric_limits<double>::max(), nullptr};
    for (const ExtrusionPath *path : paths)
        for (const Line &segment : path->polyline.lines()) {
            const double distance{unscale<double>(segment.distance_to(point))};
            if (distance < best.first)
                best = {distance, path};
        }
    return best;
}

// The wall lanes of every layer above the first of one print, beside the walls of the normal print there.
struct Walls
{
    std::unique_ptr<Sliced>      sliced;
    std::shared_ptr<const Lanes> lanes;

    const Volume &volume() const { return volume_of(sliced->object()); }
    const Layer &source(const std::size_t index) const
    {
        return *sliced->object().layers()[this->volume().layers[index].object_layer];
    }
    NormalWalls normal(const std::size_t index) const { return normal_walls(this->source(index)); }
};

Walls walls_with_lanes(const Items &items, TriangleMesh mesh)
{
    Walls out{processed(items, std::move(mesh)), {}};
    out.lanes = lanes_of(out.sliced->object());
    REQUIRE(out.lanes->layers.size() == out.volume().layers.size());
    REQUIRE(out.volume().layers.size() > 5);
    return out;
}

// The face is that of the normal print point for point, and a lane behind it has the name of the line under it.
void check_faces_and_names(const Items &items, TriangleMesh mesh)
{
    const Walls walls{walls_with_lanes(items, std::move(mesh))};
    for (std::size_t index{1}; index < walls.volume().layers.size(); ++index) {
        CAPTURE(index);
        const NormalWalls normal{walls.normal(index)};
        std::vector<std::pair<coord_t, coord_t>> face_of_normal, face_of_lanes;
        const auto add = [](std::vector<std::pair<coord_t, coord_t>> &out, const ExtrusionPath &path) {
            for (const Point &point : path.polyline.points)
                out.emplace_back(point.x(), point.y());
        };
        for (const ExtrusionPath *path : normal.face)
            add(face_of_normal, *path);
        std::size_t behind{0};
        for (const Lane &lane : walls.lanes->layers[index].lanes) {
            if (lane.depth == 0) {
                CHECK(lane.maker == Maker::Kept);
                for (const ExtrusionPath *path : paths_of(lane))
                    add(face_of_lanes, *path);
            } else if (lane.depth > 0) {
                CHECK(lane.maker == Maker::Kept);
                ++behind;
                const auto [distance, under]{nearest(normal.inner, paths_of(lane).front()->polyline.points.front())};
                CHECK(lane.role == under->role());
                CHECK(lane.perimeter_index == under->attributes().perimeter_index);
                CHECK(lane.depth == int(*under->attributes().perimeter_index));
            }
        }
        std::sort(face_of_normal.begin(), face_of_normal.end());
        std::sort(face_of_lanes.begin(), face_of_lanes.end());
        CHECK_FALSE(face_of_normal.empty());
        CHECK((face_of_lanes == face_of_normal));
        CHECK(behind > 0);
    }
}

// Every wall lane behind a face is an inner line of the normal print, point for point and width for width, every inner
// line of the normal print is exactly one lane, and the face is the normal face.
void check_plain_wall(const Items &items, TriangleMesh mesh)
{
    const Walls walls{walls_with_lanes(items, std::move(mesh))};
    for (std::size_t index{1}; index < walls.volume().layers.size(); ++index) {
        CAPTURE(index);
        const NormalLines             normal{normal_lines(walls.source(index))};
        const Arachne3D2::LayerLanes &of_layer{walls.lanes->layers[index]};
        const auto face{signatures(of_layer, [](const Lane &lane) { return lane.depth == 0; })};
        const auto behind{signatures(of_layer, [](const Lane &lane) { return lane.depth > 0; })};
        CAPTURE(face.size(), normal.face.size(), behind.size(), normal.behind.size());
        CHECK_FALSE(normal.behind.empty());
        CHECK((face == normal.face));
        CHECK((behind == normal.behind));
    }
}

// Every line of the normal print, of every layer, is exactly one lane, and nothing of it is lost.
void check_nothing_lost(const Items &items, TriangleMesh mesh)
{
    const Walls walls{walls_with_lanes(items, std::move(mesh))};
    for (std::size_t index{0}; index < walls.volume().layers.size(); ++index) {
        CAPTURE(index);
        const NormalLines             normal{normal_lines(walls.source(index))};
        const Arachne3D2::LayerLanes &of_layer{walls.lanes->layers[index]};
        const auto                    lanes{signatures(of_layer)};
        CAPTURE(lanes.size(), normal.all.size());
        CHECK_FALSE(normal.all.empty());
        CHECK((lanes == normal.all));
        for (const Lane &lane : of_layer.lanes)
            CHECK(lane.maker == Maker::Kept);
    }
}

// The plastic of the lanes of each part, by hand.
std::vector<double> plastic_of_parts(const Arachne3D2::LayerLanes &lanes, const std::size_t parts)
{
    std::vector<double> out(parts, 0.);
    for (const Lane &lane : lanes.lanes) {
        double of_lane{0.};
        for (const ExtrusionPath *path : paths_of(lane))
            of_lane += plastic_of(*path);
        CHECK_THAT(of_lane, WithinAbs(lane.plastic, 1e-9));
        if (lane.part >= 0)
            out[lane.part] += of_lane;
    }
    return out;
}

// Every part of every layer above the first is counted; a kept part holds the lines of the volume, each once, and so
// does the rest of what is kept.
void check_kept_and_counts(const Items &items, TriangleMesh mesh)
{
    const auto    sliced{processed(items, std::move(mesh))};
    const Volume &volume{volume_of(sliced->object())};
    const auto    lanes{lanes_of(sliced->object())};
    REQUIRE(lanes->layers.size() == volume.layers.size());

    std::size_t kept_parts{0};
    for (std::size_t index{1}; index < volume.layers.size(); ++index) {
        CAPTURE(index, volume.layers[index].print_z);
        const Arachne3D2::Layer      &layer{volume.layers[index]};
        const Arachne3D2::LayerLanes &of_layer{lanes->layers[index]};
        REQUIRE(of_layer.parts.size() == layer.parts.size());
        const std::vector<double> plastic{plastic_of_parts(of_layer, layer.parts.size())};

        std::vector<int> copied(layer.lines.size(), 0);
        for (const Lane &lane : of_layer.lanes)
            if (lane.maker == Maker::Kept)
                for (const std::size_t line : lane.lines)
                    ++copied[line];

        for (std::size_t p{0}; p < layer.parts.size(); ++p) {
            const Arachne3D2::Part      &part{layer.parts[p]};
            const Arachne3D2::PartLanes &counted{of_layer.parts[p]};
            double                       normal{0.};
            for (const std::size_t line : part.lines)
                normal += layer.lines[line].plastic();
            CAPTURE(int(part.kind), part.need, normal, plastic[p]);
            CHECK_THAT(counted.plastic, WithinAbs(plastic[p], 1e-9));
            CHECK_THAT(counted.normal, WithinAbs(normal, 1e-9));
            REQUIRE(counted.kept);
            const bool ours_to_order{part.kind == PartKind::Wall || part.kind == PartKind::Solid};
            CHECK((*counted.kept == (ours_to_order ? Arachne3D2::KeptPart::SlicersLaying : Arachne3D2::KeptPart::ByKind) ||
                   *counted.kept == Arachne3D2::KeptPart::OverAir));
            ++kept_parts;
            CHECK(Arachne3D2::plastic_fits(part, counted));
            for (const std::size_t line : part.lines)
                CHECK(copied[line] == 1);
        }
        // Ironing is kept, and so is every line which is in no part.
        for (std::size_t line{0}; line < layer.lines.size(); ++line)
            if (layer.lines[line].part < 0)
                CHECK(copied[line] == 1);
    }
    CHECK(kept_parts > 0);
}

// Step 01 lays nothing anew: the lanes of every part of every layer above the first have the plastic of its lines.
void check_plastic(const Items &items, TriangleMesh mesh)
{
    const auto    sliced{processed(items, std::move(mesh))};
    const Volume &volume{volume_of(sliced->object())};
    const auto    lanes{lanes_of(sliced->object())};
    REQUIRE(lanes->layers.size() == volume.layers.size());
    std::size_t parts{0};
    for (std::size_t index{1}; index < volume.layers.size(); ++index) {
        const Arachne3D2::Layer   &layer{volume.layers[index]};
        const std::vector<double> plastic{plastic_of_parts(lanes->layers[index], layer.parts.size())};
        for (std::size_t p{0}; p < layer.parts.size(); ++p, ++parts) {
            double lines{0.};
            for (const std::size_t line : layer.parts[p].lines)
                lines += layer.lines[line].plastic();
            CAPTURE(index, int(layer.parts[p].kind), lines, plastic[p]);
            CHECK_THAT(plastic[p], WithinAbs(lines, 1e-6));
            CHECK(Arachne3D2::plastic_fits(layer.parts[p], lanes->layers[index].parts.at(p)));
        }
    }
    CHECK(parts > 0);
    CHECK_NOTHROW(Arachne3D2::check_lanes(sliced->object(), volume, *lanes));
}

// Three islands which stand apart.
TriangleMesh three_islands()
{
    TriangleMesh out{make_cube(10., 10., 2.)};
    for (const float x : {18.f, 36.f}) {
        TriangleMesh other{make_cube(10., 10., 2.)};
        other.translate(x, 0.f, 0.f);
        out.merge(other);
    }
    return out;
}

// A wall which comes to a point: its lines end one after the other.
TriangleMesh wedge() { return RouteTest::Parts::prism({{0., 0.}, {30., 0.}, {30., 4.}}, 2.); }

// A stem with a cap which stands out on one side only: stretches of the inner walls of the cap's first layer are
// over air, the rest of them lies on the stem.
TriangleMesh ledge()
{
    TriangleMesh stem{make_cube(10., 10., 2.)};
    TriangleMesh cap{make_cube(16., 10., 1.)};
    cap.translate(0.f, 0.f, 2.f);
    stem.merge(cap);
    return stem;
}

} // namespace

// STEP-06

TEST_CASE("Arachne3D2: the step makes a volume where the path is selected, and only there", "[Arachne3D2]")
{
    const auto selected{processed(with(plain, path_3d2), box())};
    const auto normal{processed(with(plain, path_normal), box())};
    const auto unsaid{processed(plain, box())};
    CHECK(selected->object().is_step_done(posArachne3D2));
    CHECK(selected->object().arachne_3d2_volume() != nullptr);
    CHECK(normal->object().arachne_3d2_volume() == nullptr);
    CHECK(unsaid->object().arachne_3d2_volume() == nullptr);
    CHECK_FALSE(Arachne3D2::selected(unsaid->object().config()));
}

// Updated for STEP-01 Part B: the path orders the walls and infill, so its G-code is no longer the normal one.
TEST_CASE("Arachne3D2: selected, the print has its order and the export says what it did", "[Arachne3D2]")
{
    for (const char *generator : {"classic", "arachne", "arachne_3d"}) {
        CAPTURE(generator);
        const Items items{with(plain, {{"perimeter_generator", generator}})};
        const auto  normal{placed(with(items, path_normal), holed_plate())};
        const auto  selected{placed(with(items, path_3d2), holed_plate())};
        const std::string of_normal{Test::gcode(normal->print)};
        const std::string of_selected{Test::gcode(selected->print)};
        CHECK(body_of_gcode(of_selected) != body_of_gcode(of_normal));
        CHECK(count_with(warnings_of(selected->print), "not active yet") == 0);
        CHECK(count_with(warnings_of(selected->print), "are ordered") == 1);
        CHECK(count_with(warnings_of(normal->print), "Arachne3D") == 0);
    }
}

TEST_CASE("Arachne3D2: selected per object, switched off per height range", "[Arachne3D2]")
{
    SECTION("per object") {
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_of(plain);
        Test::init_print(std::vector<TriangleMesh>{box(), box()}, sliced->print, sliced->model, sliced->config);
        sliced->model.objects.back()->config.set_deserialize_strict("print_path", "arachne3d2");
        sliced->print.apply(sliced->model, sliced->config);
        sliced->print.set_status_silent();
        sliced->print.process();
        CHECK(sliced->object(0).arachne_3d2_volume() == nullptr);
        CHECK(sliced->object(1).arachne_3d2_volume() != nullptr);
    }
    SECTION("per height range") {
        const auto sliced{processed(with(plain, path_3d2), box(), [](ModelObject &object) {
            set_range(object, 0.6, 1.2, {{"arachne_3d2_in_range", "0"}});
        })};
        const PrintObject &object{sliced->object()};
        for (const Layer *layer : object.layers())
            for (const LayerRegion *region : layer->regions())
                if (!region->slices().empty()) {
                    CAPTURE(layer->slice_z);
                    const bool inside{layer->slice_z > 0.6 && layer->slice_z < 1.2};
                    CHECK(Arachne3D2::acts(object, region->region().config()) != inside);
                }
        // The volume holds the whole object and says where the path acts.
        REQUIRE(volume_of(object).layers.size() == object.layers().size());
        for (const Arachne3D2::Layer &layer : volume_of(object).layers) {
            CAPTURE(layer.print_z);
            const bool inside{layer.print_z > 0.7 && layer.print_z < 1.3};
            REQUIRE(!layer.lines.empty());
            for (const Arachne3D2::Line &line : layer.lines)
                CHECK(line.acts != inside);
            for (const Arachne3D2::Part &part : layer.parts)
                CHECK(part.acts != inside);
        }
    }
    SECTION("the range option alone selects nothing") {
        const auto sliced{processed(with(plain, {{"arachne_3d2_in_range", "1"}}), box())};
        CHECK(sliced->object().arachne_3d2_volume() == nullptr);
    }
}

TEST_CASE("Arachne3D2: a change of walls, infill or supports runs the step again, a move does not", "[Arachne3D2]")
{
    const Items items{with(plain, path_3d2)};
    const auto  sliced{processed(items, mushroom())};
    REQUIRE(sliced->object().is_step_done(posArachne3D2));

    SECTION("changes which redo it") {
        const std::vector<Items> changes{
            {{"perimeters", "2"}},
            {{"fill_density", "30%"}},
            {{"fill_pattern", "grid"}},
            {{"top_solid_layers", "5"}},
            {{"ironing", "1"}},
            {{"support_material", "1"}},
            {{"infill_every_layers", "2"}},
            {{"enable_dynamic_overhang_speeds", "1"}},
            {{"arachne_3d2_in_range", "0"}},
            {{"arachne_3d2_keep_thin_walls", "1"}},
            {{"layer_height", "0.15"}},
        };
        for (const Items &change : changes) {
            CAPTURE(change.front().first);
            const auto other{processed(items, mushroom())};
            other->print.apply(other->model, config_of(with(items, change)));
            // Either the step is to be done again, or the object was made anew.
            CHECK_FALSE(other->print.objects().front()->is_step_done(posArachne3D2));
            other->print.process();
            const auto fresh{processed(with(items, change), mushroom())};
            REQUIRE_FALSE(volume_of(fresh->object()).layers.empty());
            CHECK(text_of(volume_of(other->object())) == text_of(volume_of(fresh->object())));
        }
    }
    SECTION("supports alone") {
        const auto other{processed(with(items, {{"support_material", "1"}}), mushroom())};
        other->print.apply(other->model, config_of(with(items, {{"support_material", "1"},
            {"support_material_spacing", "4"}})));
        CHECK_FALSE(other->object().is_step_done(posArachne3D2));
    }
    SECTION("moving or copying") {
        sliced->model.objects.front()->instances.front()->set_offset(X, 130.);
        sliced->print.apply(sliced->model, sliced->config);
        CHECK(sliced->object().is_step_done(posArachne3D2));
        ModelInstance *copy{sliced->model.objects.front()->add_instance()};
        copy->set_offset(Vec3d{60., 60., 0.});
        sliced->print.apply(sliced->model, sliced->config);
        CHECK(sliced->object().is_step_done(posArachne3D2));
    }
    SECTION("switching the path off drops the volume") {
        sliced->print.apply(sliced->model, config_of(with(plain, path_normal)));
        sliced->print.process();
        CHECK(sliced->object().arachne_3d2_volume() == nullptr);
    }
}

TEST_CASE("Arachne3D2: the choice and the range option survive saving a project", "[Arachne3D2]")
{
    DynamicPrintConfig config{config_of(path_3d2)};
    Model              model;
    ModelObject       *object{model.add_object()};
    object->name = "part.stl";
    object->add_volume(box());
    object->add_instance();
    object->config.set_deserialize_strict("print_path", "arachne3d2");
    set_range(*object, 0.4, 0.8, {{"arachne_3d2_in_range", "0"}});

    const boost::filesystem::path file{
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("a3d2-%%%%-%%%%.3mf")};
    REQUIRE(store_3mf(file.string().c_str(), &model, &config, false));
    DynamicPrintConfig        loaded_config;
    Model                     loaded;
    ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
    boost::optional<Semver>   version;
    const bool                ok{load_3mf(file.string().c_str(), loaded_config, context, &loaded, false, version)};
    boost::filesystem::remove(file);
    REQUIRE(ok);

    CHECK(loaded_config.opt_serialize("print_path") == "arachne3d2");
    REQUIRE(loaded.objects.size() == 1);
    const ModelObject &back{*loaded.objects.front()};
    CHECK(back.config.opt_serialize("print_path") == "arachne3d2");
    REQUIRE(back.layer_config_ranges.size() == 1);
    CHECK(back.layer_config_ranges.begin()->second.opt_serialize("arachne_3d2_in_range") == "0");
}

TEST_CASE("Arachne3D2: with a spiral vase it is refused, and the text names both", "[Arachne3D2]")
{
    const Items vase{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"skirts", "0"}, {"spiral_vase", "1"},
        {"perimeters", "1"}, {"top_solid_layers", "0"}, {"fill_density", "0"}};
    const auto selected{placed(with(vase, path_3d2), make_cylinder(10., 2.))};
    const std::string error{selected->print.validate()};
    CHECK(error.find("Arachne3D") != std::string::npos);
    CHECK(error.find("Spiral vase") != std::string::npos);
    const auto normal{placed(with(vase, path_normal), make_cylinder(10., 2.))};
    CHECK(normal->print.validate().empty());
}

// Updated for STEP-01 Part B: there is something to print, so the menus offer the options.
TEST_CASE("Arachne3D2: the options are Expert settings of 'Layers and perimeters'", "[Arachne3D2]")
{
    for (const char *key : {"print_path", "arachne_3d2_in_range", "arachne_3d2_face_start", "arachne_3d2_start_offset",
             "arachne_3d2_keep_thin_walls"}) {
        CAPTURE(key);
        CHECK(print_config_def.get(key)->category == "Layers and Perimeters");
        CHECK(print_config_def.get(key)->mode == comExpert);
    }
    CHECK(print_config_def.get("arachne_3d2_start_offset")->default_value->getFloat() == 1.);
    CHECK_FALSE(print_config_def.get("arachne_3d2_keep_thin_walls")->default_value->getBool());
}

// STEP-07

TEST_CASE("Arachne3D2: the volume holds the plastic and the ground of the normal lines", "[Arachne3D2]")
{
    for (const char *generator : {"classic", "arachne", "arachne_3d"}) {
        const Items items{with(with(plain, path_3d2), {{"perimeter_generator", generator}})};
        CAPTURE(generator);
        SECTION(std::string{"box, "} + generator) {
            const auto sliced{processed(items, box())};
            check_accounts(sliced->object());
        }
        SECTION(std::string{"plate with holes, "} + generator) {
            const auto sliced{processed(items, holed_plate())};
            check_accounts(sliced->object());
        }
        SECTION(std::string{"overhang, "} + generator) {
            const auto sliced{processed(items, mushroom())};
            check_accounts(sliced->object());
        }
        SECTION(std::string{"a thin ring, "} + generator) {
            const auto sliced{processed(items, RouteTest::Parts::tube(10., 8.7, 1.2))};
            check_accounts(sliced->object());
        }
    }
}

TEST_CASE("Arachne3D2: the marks of a box and of a plate with holes", "[Arachne3D2]")
{
    const auto sliced{processed(with(plain, path_3d2), holed_plate())};
    const Volume &volume{volume_of(sliced->object())};
    REQUIRE(volume.layers.size() == sliced->object().layers().size());
    CHECK(has_part(volume, PartKind::Face));
    CHECK(has_part(volume, PartKind::Wall));
    CHECK(has_part(volume, PartKind::Sparse));
    CHECK(has_part(volume, PartKind::Solid));
    CHECK(has_part(volume, PartKind::Top));
    CHECK_FALSE(has_part(volume, PartKind::Support));
    for (const Arachne3D2::Layer &layer : volume.layers) {
        CAPTURE(layer.print_z);
        REQUIRE(layer.islands.size() == 1);
        std::size_t faces_of_holes{0}, faces_of_outline{0};
        for (const Arachne3D2::Line &line : layer.lines) {
            CAPTURE(gcode_extrusion_role_to_string(extrusion_role_to_gcode_extrusion_role(line.role)));
            CHECK(line.face == (line.role.is_perimeter() && line.perimeter_index == std::optional<uint16_t>{0}));
            CHECK_FALSE(line.over_air);
            if (line.face)
                ++(line.hole ? faces_of_holes : faces_of_outline);
        }
        // Two holes and one outline, each a loop of one path or more.
        CHECK(faces_of_holes >= 2);
        CHECK(faces_of_outline >= 1);
        // Each face lies within half a line of the border of the island, on a hole exactly where it says so.
        for (const Arachne3D2::Line &line : layer.lines)
            if (line.face) {
                const Point point{line.polyline.points[line.polyline.size() / 2]};
                double      to_hole{std::numeric_limits<double>::max()};
                for (const Polygon &hole : layer.islands.front().outline.holes)
                    to_hole = std::min(to_hole, (hole.point_projection(point) - point).cast<double>().norm());
                CHECK(line.hole == (unscale<double>(to_hole) < 0.5));
            }
    }
    // The faces of the last layer are top, those below are not.
    const Arachne3D2::Layer &last{volume.layers.back()};
    for (const Arachne3D2::Line &line : last.lines)
        CHECK(line.top);
    for (const Arachne3D2::Line &line : volume.layers[3].lines)
        CHECK_FALSE(line.top);
    // Islands lie on one another.
    for (std::size_t index{1}; index < volume.layers.size(); ++index) {
        const Arachne3D2::Island &island{volume.layers[index].islands.front()};
        REQUIRE(island.below.size() == 1);
        CHECK(island.below.front().layer == int(index - 1));
        CHECK(island.below.front().island == 0);
        CHECK_THAT(island.below.front().area, WithinAbs(mm2({island.outline}), 1.));
    }
}

TEST_CASE("Arachne3D2: over air, bridges and tops", "[Arachne3D2]")
{
    SECTION("overhang") {
        const auto sliced{processed(with(plain, path_3d2), mushroom())};
        check_accounts(sliced->object());
        const Volume &volume{volume_of(sliced->object())};
        const auto over_air_walls{lines_where(volume, [](const auto &, const auto &line) {
            return line.over_air && line.role.is_perimeter(); })};
        REQUIRE_FALSE(over_air_walls.empty());
        // Only the first layer of the cap hangs.
        for (const Arachne3D2::Layer &layer : volume.layers)
            for (const Arachne3D2::Line &line : layer.lines)
                if (line.over_air) {
                    CHECK_THAT(layer.print_z, WithinAbs(2.2, 0.01));
                }
        // The stem's last layer is top only where the cap does not cover it: nowhere.
        for (const Arachne3D2::Line &line : volume.layers[9].lines)
            CHECK_FALSE(line.top);
    }
    SECTION("bridge") {
        const auto sliced{processed(with(plain, path_3d2), bridge())};
        check_accounts(sliced->object());
        const Volume &volume{volume_of(sliced->object())};
        const auto bridges{lines_where(volume, [](const auto &, const auto &line) {
            return line.bridge && line.role == ExtrusionRole::BridgeInfill; })};
        REQUIRE_FALSE(bridges.empty());
        for (const Arachne3D2::Line *line : bridges)
            CHECK(line->over_air);
        CHECK(has_part(volume, PartKind::Bridge));
    }
    SECTION("a slope has tops on the way up") {
        const auto sliced{processed(with(plain, path_3d2), RouteTest::Parts::widening(10., 5., 3.))};
        check_accounts(sliced->object());
        const Volume &volume{volume_of(sliced->object())};
        for (std::size_t index{2}; index + 1 < volume.layers.size(); ++index) {
            CAPTURE(index);
            CHECK(std::any_of(volume.layers[index].lines.begin(), volume.layers[index].lines.end(),
                [](const Arachne3D2::Line &line) { return line.face && line.top; }));
        }
    }
}

TEST_CASE("Arachne3D2: one perimeter on top surfaces, ironing, supports and gap fill", "[Arachne3D2]")
{
    SECTION("one perimeter on top surfaces") {
        const auto sliced{processed(with(with(plain, path_3d2),
            {{"perimeter_generator", "arachne"}, {"top_one_perimeter_type", "topmost"}}), box())};
        check_accounts(sliced->object());
        const Arachne3D2::Layer &last{volume_of(sliced->object()).layers.back()};
        CHECK(std::none_of(last.parts.begin(), last.parts.end(),
            [](const Arachne3D2::Part &part) { return part.kind == PartKind::Wall; }));
        CHECK(std::any_of(last.parts.begin(), last.parts.end(),
            [](const Arachne3D2::Part &part) { return part.kind == PartKind::Top; }));
    }
    SECTION("ironing fills nothing") {
        const auto sliced{processed(with(with(plain, path_3d2), {{"ironing", "1"}}), box())};
        check_accounts(sliced->object());
        const Volume &volume{volume_of(sliced->object())};
        const auto ironing{lines_where(volume, [](const auto &, const auto &line) { return line.ironing; })};
        REQUIRE_FALSE(ironing.empty());
        for (const Arachne3D2::Line *line : ironing)
            CHECK(line->part == -1);
    }
    SECTION("supports") {
        const auto sliced{processed(with(with(plain, path_3d2), {{"support_material", "1"}}), mushroom())};
        check_accounts(sliced->object());
        const Volume &volume{volume_of(sliced->object())};
        CHECK(has_part(volume, PartKind::Support));
        CHECK(has_part(volume, PartKind::SupportInterface));
        const auto supports{lines_where(volume, [](const auto &, const auto &line) { return line.role.is_support(); })};
        REQUIRE_FALSE(supports.empty());
        for (const Arachne3D2::Line *line : supports) {
            CHECK(line->island == -1);
            CHECK(line->region == -1);
        }
        CHECK(std::is_sorted(volume.layers.begin(), volume.layers.end(),
            [](const Arachne3D2::Layer &lower, const Arachne3D2::Layer &upper) { return lower.print_z < upper.print_z; }));
    }
    SECTION("gap fill is wall") {
        const auto sliced{processed(with(with(plain, path_3d2), {{"perimeter_generator", "classic"}}),
            RouteTest::Parts::tube(10., 8.7, 1.2))};
        check_accounts(sliced->object());
        const Volume &volume{volume_of(sliced->object())};
        std::size_t gap_fills{0};
        for (const Arachne3D2::Layer &layer : volume.layers)
            for (const Arachne3D2::Line &line : layer.lines)
                if (line.role == ExtrusionRole::GapFill) {
                    ++gap_fills;
                    CHECK(layer.parts[line.part].kind == PartKind::Wall);
                }
        CHECK(gap_fills > 0);
    }
}

TEST_CASE("Arachne3D2: combined infill and combined inner walls keep their real height", "[Arachne3D2]")
{
    SECTION("infill") {
        const auto sliced{processed(with(with(plain, path_3d2), {{"infill_every_layers", "2"}}), box(3.))};
        check_accounts(sliced->object());
        std::set<long long> heights;
        for (const Arachne3D2::Layer &layer : volume_of(sliced->object()).layers)
            for (const Arachne3D2::Part &part : layer.parts)
                if (part.kind == PartKind::Sparse)
                    heights.insert(std::llround(part.height * 1000.));
        CHECK(heights.count(400) == 1);
    }
    SECTION("inner walls, the pot's tall inner bead") {
        const auto sliced{processed(with(with(plain, path_3d2),
            {{"first_internal_perimeter_every_layers", "2"}, {"perimeter_generator", "arachne"}}), box(3.))};
        check_accounts(sliced->object());
        std::size_t tall{0}, low{0};
        for (const Arachne3D2::Layer &layer : volume_of(sliced->object()).layers)
            for (const Arachne3D2::Line &line : layer.lines)
                if (line.role.is_first_internal_perimeter())
                    ++(line.height > 0.3f ? tall : low);
        CHECK(tall > 0);
    }
}

TEST_CASE("Arachne3D2: a part keeps its need when its lines are taken away", "[Arachne3D2]")
{
    const auto sliced{processed(with(plain, path_3d2), box())};
    REQUIRE_FALSE(volume_of(sliced->object()).layers.empty());
    for (const Arachne3D2::Layer &layer : volume_of(sliced->object()).layers) {
        REQUIRE_FALSE(layer.parts.empty());
        for (Arachne3D2::Part part : layer.parts) {
            const double need{part.need};
            CHECK(need > 0.);
            part.lines.clear();
            CHECK(part.need == need);
            CHECK(mm2(part.area) > 0.);
        }
    }
}

TEST_CASE("Arachne3D2: every inner and solid line lies in its part", "[Arachne3D2]")
{
    for (const char *generator : {"classic", "arachne", "arachne_3d"}) {
        CAPTURE(generator);
        const auto sliced{processed(with(with(plain, path_3d2), {{"perimeter_generator", generator}}), holed_plate())};
        double      least_of_a_layer{1.};
        std::size_t layers_measured{0};
        for (const Arachne3D2::Layer &layer : volume_of(sliced->object()).layers) {
            CAPTURE(layer.print_z);
            double inside_own{0.}, in_all{0.};
            for (const Arachne3D2::Line &line : layer.lines) {
                if (line.part < 0)
                    continue;
                const Arachne3D2::Part &part{layer.parts[line.part]};
                // A line's ground is in its part, or was taken by a part before it: where the normal infill runs
                // into the walls (infill_overlap), the walls keep the ground. A short stub of solid infill can lie
                // there with all of its length; it is listed with the solid part all the same.
                ExPolygons own_and_before{part.area};
                for (int before{0}; before < line.part; ++before)
                    append(own_and_before, layer.parts[before].area);
                CAPTURE(int(part.kind), line.length());
                CHECK(share_inside(line.polyline, union_ex(own_and_before)) > 0.999);
                if (part.kind == PartKind::Face) {
                    CHECK(share_inside(line.polyline, part.area) > 0.999);
                } else if (part.kind == PartKind::Wall || part.kind == PartKind::Solid || part.kind == PartKind::Top) {
                    inside_own += share_inside(line.polyline, part.area) * line.length();
                    in_all += line.length();
                }
            }
            if (in_all > 0.) {
                ++layers_measured;
                least_of_a_layer = std::min(least_of_a_layer, inside_own / in_all);
            }
        }
        CHECK(layers_measured == sliced->object().layers().size());
        CAPTURE(least_of_a_layer);
        CHECK(least_of_a_layer > 0.9);
    }
}

TEST_CASE("Arachne3D2: after a change nothing old is left in the volume", "[Arachne3D2]")
{
    const Items items{with(plain, path_3d2)};
    const auto  sliced{processed(items, holed_plate())};
    const std::string before{text_of(volume_of(sliced->object()))};
    sliced->print.apply(sliced->model, config_of(with(items, {{"perimeters", "2"}, {"fill_density", "40%"}})));
    sliced->print.process();
    const auto fresh{processed(with(items, {{"perimeters", "2"}, {"fill_density", "40%"}}), holed_plate())};
    CHECK(text_of(volume_of(sliced->object())) != before);
    CHECK(text_of(volume_of(sliced->object())) == text_of(volume_of(fresh->object())));
}

// STEP-01 Part B

TEST_CASE("Arachne3D2: the volume keeps the overhang marks of the lines", "[Arachne3D2]")
{
    const auto sliced{processed(with(with(plain, arachne_3d2), {{"enable_dynamic_overhang_speeds", "1"}}), mushroom())};
    const auto normal{normal_paths(sliced->object())};
    std::size_t marked{0};
    for (const Arachne3D2::Layer &layer : volume_of(sliced->object()).layers) {
        CAPTURE(layer.print_z);
        const std::vector<const ExtrusionPath *> &paths{normal.at(std::llround(layer.print_z * 1000.))};
        REQUIRE(layer.lines.size() == paths.size());
        for (std::size_t i{0}; i < paths.size(); ++i) {
            CHECK((layer.lines[i].overhang_attributes == paths[i]->attributes().overhang_attributes));
            marked += layer.lines[i].overhang_attributes.has_value();
        }
    }
    CHECK(marked > 0);
}

TEST_CASE("Arachne3D2 lanes: the face of a wall is the normal face, point for point", "[Arachne3D2]")
{
    const Items items{with(plain, arachne_3d2)};
    SECTION("box") { check_faces_and_names(items, box()); }
    SECTION("plate with two round holes") { check_faces_and_names(items, holed_plate()); }
    SECTION("cylinder") { check_faces_and_names(items, make_cylinder(10., 2.)); }
}

TEST_CASE("Arachne3D2 lanes: a plain wall is the slicer's wall, line for line", "[Arachne3D2]")
{
    for (const char *generator : {"arachne", "classic"}) {
        const Items items{with(with(plain, arachne_3d2), {{"perimeter_generator", generator}})};
        DYNAMIC_SECTION("box, " << generator) { check_plain_wall(items, box()); }
        DYNAMIC_SECTION("plate with two round holes, " << generator) { check_plain_wall(items, holed_plate()); }
        DYNAMIC_SECTION("cylinder, " << generator) { check_plain_wall(items, make_cylinder(10., 2.)); }
        DYNAMIC_SECTION("their width and layer height, " << generator) {
            check_plain_wall(with(items, {{"layer_height", "0.15"}, {"first_layer_height", "0.2"},
                                 {"extrusion_width", "0.45"}, {"perimeter_extrusion_width", "0.45"},
                                 {"external_perimeter_extrusion_width", "0.45"}, {"gcode_resolution", "0.008"}}),
                box());
        }
    }
}

TEST_CASE("Arachne3D2 lanes: a lane lies behind the face of the outline or of one hole", "[Arachne3D2]")
{
    const auto    sliced{processed(with(plain, arachne_3d2), holed_plate())};
    const Volume &volume{volume_of(sliced->object())};
    const auto    lanes{lanes_of(sliced->object())};
    for (std::size_t index{1}; index < volume.layers.size(); ++index) {
        CAPTURE(index);
        std::map<std::pair<int, int>, std::size_t> found; // face, depth
        for (const Lane &lane : lanes->layers[index].lanes)
            if (lane.depth >= 0) {
                CHECK(lane.island == 0);
                ++found[{lane.face, lane.depth}];
                // The ring it is said to lie behind is the nearest.
                const ExPolygon &outline{volume.layers[index].islands.front().outline};
                const Point      point{paths_of(lane).front()->polyline.points.front()};
                double           least{(outline.contour.point_projection(point) - point).cast<double>().norm()};
                int              ring{Lane::Outline};
                for (std::size_t hole{0}; hole < outline.holes.size(); ++hole) {
                    const double distance{(outline.holes[hole].point_projection(point) - point).cast<double>().norm()};
                    if (distance < least) {
                        least = distance;
                        ring  = int(hole);
                    }
                }
                CHECK(lane.face == ring);
            }
        // Outline and two holes, each a face and two lanes behind it.
        CHECK(found.size() == 9);
        for (const auto &[where, count] : found)
            CHECK(count == 1);
    }
}

TEST_CASE("Arachne3D2 lanes: a kept part is a copy of its lines, and every part is counted", "[Arachne3D2]")
{
    const Items items{with(plain, arachne_3d2)};
    SECTION("box") { check_kept_and_counts(items, box(3.)); }
    SECTION("plate with holes") { check_kept_and_counts(items, holed_plate()); }
    SECTION("overhang") { check_kept_and_counts(items, mushroom()); }
    SECTION("bridge") { check_kept_and_counts(items, bridge()); }
    SECTION("supports") { check_kept_and_counts(with(items, {{"support_material", "1"}}), mushroom()); }
    SECTION("ironing") { check_kept_and_counts(with(items, {{"ironing", "1"}}), box()); }
    SECTION("Classic walls") {
        check_kept_and_counts(with(plain, classic_3d2), RouteTest::Parts::tube(10., 8.6, 2.));
    }
}

TEST_CASE("Arachne3D2 lanes: every part has the plastic of its lines", "[Arachne3D2]")
{
    for (const char *generator : {"classic", "arachne"}) {
        const Items items{with(with(plain, arachne_3d2), {{"perimeter_generator", generator}})};
        DYNAMIC_SECTION("box, " << generator) { check_plastic(items, box(3.)); }
        DYNAMIC_SECTION("plate with holes, " << generator) { check_plastic(items, holed_plate()); }
        DYNAMIC_SECTION("wedge, " << generator) { check_plastic(items, wedge()); }
        DYNAMIC_SECTION("overhang, " << generator) { check_plastic(items, mushroom()); }
        DYNAMIC_SECTION("bridge, " << generator) { check_plastic(items, bridge()); }
        DYNAMIC_SECTION("three islands, " << generator) { check_plastic(items, three_islands()); }
        DYNAMIC_SECTION("thin ring, " << generator) { check_plastic(items, RouteTest::Parts::tube(10., 8.6, 2.)); }
        DYNAMIC_SECTION("combined infill, " << generator) {
            check_plastic(with(items, {{"infill_every_layers", "2"}}), box(3.));
        }
        DYNAMIC_SECTION("the pot's tall inner bead, " << generator) {
            check_plastic(with(items, {{"first_internal_perimeter_every_layers", "2"}}), box(3.));
        }
    }
}

// Takes the lanes of a print as the object step made them and changes them.
struct LaneHook
{
    explicit LaneHook(std::function<void(Arachne3D2::Lanes &)> change) { Arachne3D2::lanes_for_test = std::move(change); }
    ~LaneHook() { Arachne3D2::lanes_for_test = nullptr; }
};

// What the object step says when it stops, empty where it does not.
std::string error_of_step(const Items &items, TriangleMesh mesh)
{
    try {
        processed(items, std::move(mesh));
    } catch (const SlicingError &error) {
        return error.what();
    }
    return {};
}

TEST_CASE("Arachne3D2 lanes: a lane which is missing or double stops the object step, which says where", "[Arachne3D2]")
{
    const Items items{with(plain, arachne_3d2)};
    const auto  is_face = [](const Lane &lane) { return lane.perimeter_index == std::optional<uint16_t>{0}; };
    CHECK(error_of_step(items, box()).empty());
    SECTION("one lane removed") {
        const LaneHook hook{[&](Arachne3D2::Lanes &lanes) {
            auto &of_layer{lanes.layers.at(3).lanes};
            of_layer.erase(std::find_if(of_layer.begin(), of_layer.end(), is_face));
        }};
        const std::string error{error_of_step(items, box())};
        CAPTURE(error);
        CHECK(error.find("part.stl") != std::string::npos);
        CHECK(error.find("0.8") != std::string::npos);
        CHECK(error.find("face") != std::string::npos);
    }
    SECTION("one lane twice") {
        const LaneHook hook{[&](Arachne3D2::Lanes &lanes) {
            auto     &of_layer{lanes.layers.at(3).lanes};
            const Lane &face{*std::find_if(of_layer.begin(), of_layer.end(), is_face)};
            Lane copy;
            copy.entity.reset(face.entity->clone());
            copy.part  = face.part;
            copy.lines = face.lines;
            of_layer.push_back(std::move(copy));
        }};
        const std::string error{error_of_step(items, box())};
        CAPTURE(error);
        CHECK(error.find("part.stl") != std::string::npos);
        CHECK(error.find("0.8") != std::string::npos);
        CHECK(error.find("face") != std::string::npos);
    }
}

TEST_CASE("Arachne3D2 lanes: Classic walls with gap fill, and a wedge: every line is one lane, nothing is laid",
    "[Arachne3D2]")
{
    for (const char *generator : {"classic", "arachne"})
        for (const bool ring : {true, false}) {
            DYNAMIC_SECTION(generator << (ring ? ", a thin ring" : ", a wedge")) {
                const Items items{with(with(plain, arachne_3d2), {{"perimeter_generator", generator}})};
                const auto  mesh = [ring]() { return ring ? RouteTest::Parts::tube(10., 8.6, 2.) : wedge(); };
                check_nothing_lost(items, mesh());
                if (ring && std::string{generator} == "classic") {
                    const Walls walls{walls_with_lanes(items, mesh())};
                    std::size_t gap_fills{0};
                    for (const Arachne3D2::LayerLanes &of_layer : walls.lanes->layers)
                        for (const Lane &lane : of_layer.lanes)
                            gap_fills += lane.role == ExtrusionRole::GapFill;
                    CHECK(gap_fills > 0);
                }
            }
        }
}

TEST_CASE("Arachne3D2 lanes: nothing of a line is lost in its lane", "[Arachne3D2]")
{
    const Items grid{{"fill_pattern", "grid"}};
    for (const char *generator : {"classic", "arachne"}) {
        const Items items{with(with(with(plain, arachne_3d2), grid), {{"perimeter_generator", generator}})};
        DYNAMIC_SECTION("box with grid infill, " << generator) { check_nothing_lost(items, box()); }
        DYNAMIC_SECTION("plate with holes, " << generator) { check_nothing_lost(items, holed_plate()); }
        DYNAMIC_SECTION("ledge, " << generator) { check_nothing_lost(items, ledge()); }
    }
    // What is compared is there to be compared: lines the writer caps at crossings, and loops with a role.
    const Walls walls{walls_with_lanes(with(with(with(plain, classic_3d2), grid), {}), holed_plate())};
    std::size_t crossing{0}, with_role{0};
    for (const Arachne3D2::LayerLanes &of_layer : walls.lanes->layers)
        for (const Lane &lane : of_layer.lanes) {
            for (const ExtrusionPath *path : paths_of(lane))
                crossing += path->attributes().maybe_self_crossing;
            if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(lane.entity.get())})
                with_role += loop->loop_role() != elrDefault;
        }
    CHECK(crossing > 0);
    CHECK(with_role > 0);
}

TEST_CASE("Arachne3D2 lanes: solid areas are the normal solid lines", "[Arachne3D2]")
{
    const Walls walls{walls_with_lanes(with(plain, arachne_3d2), box(3.))};
    const Volume &volume{walls.volume()};
    // The direction of the longest segment, in degrees from 0 to 180.
    const auto direction = [](const std::vector<const ExtrusionPath *> &paths) {
        Line   longest;
        double length{0.};
        for (const ExtrusionPath *path : paths)
            for (const Line &segment : path->polyline.lines())
                if (segment.length() > length) {
                    length  = segment.length();
                    longest = segment;
                }
        const double degrees{Geometry::rad2deg(std::atan2(double(longest.b.y() - longest.a.y()),
            double(longest.b.x() - longest.a.x())))};
        return std::fmod(degrees + 360., 180.);
    };
    std::map<std::size_t, long long> directions; // by layer
    std::size_t                      solid_layers{0};
    for (std::size_t index{1}; index < volume.layers.size(); ++index) {
        CAPTURE(index);
        const Arachne3D2::LayerLanes &of_layer{walls.lanes->layers[index]};
        const auto solid = [&volume, index](const Lane &lane) {
            return lane.part >= 0 && volume.layers[index].parts[lane.part].kind == PartKind::Solid;
        };
        const NormalLines normal{normal_lines(walls.source(index))};
        const auto        lanes{signatures(of_layer, solid)};
        CAPTURE(lanes.size(), normal.solid.size());
        CHECK((lanes == normal.solid));
        if (normal.solid.empty())
            continue;
        ++solid_layers;
        std::vector<const ExtrusionPath *> paths;
        for (const Lane &lane : of_layer.lanes)
            if (solid(lane)) {
                CHECK(lane.maker == Maker::Kept);
                CHECK(lane.depth == -1);
                const std::vector<const ExtrusionPath *> of_lane{paths_of(lane)};
                paths.insert(paths.end(), of_lane.begin(), of_lane.end());
            }
        directions.emplace(index, std::llround(direction(paths)));
    }
    CHECK(solid_layers >= 3);
    // They alternate from layer to layer.
    std::size_t neighbours{0};
    for (const auto &[index, angle] : directions) {
        const auto below{directions.find(index - 1)};
        if (below == directions.end())
            continue;
        ++neighbours;
        CAPTURE(index, angle, below->second);
        CHECK(angle != below->second);
    }
    CHECK(neighbours >= 1);
}

// The layers on which the walls of a row are kept by R11. Such a row is whole, holds whole lines of the slicer, and the
// wall parts of its lanes say so.
std::set<std::size_t> kept_layers(const Items &items, TriangleMesh mesh, const bool bridging)
{
    const Walls          walls{walls_with_lanes(items, std::move(mesh))};
    const Volume        &volume{walls.volume()};
    std::set<std::size_t> out;
    for (std::size_t index{1}; index < volume.layers.size(); ++index) {
        CAPTURE(index);
        const Arachne3D2::Layer      &layer{volume.layers[index]};
        const Arachne3D2::LayerLanes &of_layer{walls.lanes->layers[index]};
        REQUIRE(of_layer.parts.size() == layer.parts.size());
        std::set<std::pair<int, int>> rows; // island, face
        for (const Lane &lane : of_layer.lanes)
            if (lane.over_air)
                rows.insert({lane.island, lane.face});
        const NormalLines    normal{normal_lines(walls.source(index))};
        std::set<std::size_t> parts_over_air;
        bool                  bridge{false};
        for (const Lane &lane : of_layer.lanes) {
            if (lane.depth < 0) {
                CHECK_FALSE(lane.over_air);
                continue;
            }
            CHECK(lane.over_air == (rows.count({lane.island, lane.face}) > 0));
            if (!lane.over_air)
                continue;
            CHECK(lane.maker == Maker::Kept);
            CHECK(std::binary_search(normal.all.begin(), normal.all.end(), signature(*lane.entity)));
            if (layer.parts[lane.part].kind == PartKind::Wall) {
                parts_over_air.insert(lane.part);
                for (const ExtrusionPath *path : paths_of(lane))
                    bridge = bridge || path->role().is_bridge();
            }
        }
        for (std::size_t p{0}; p < layer.parts.size(); ++p)
            if (layer.parts[p].kind == PartKind::Wall) {
                REQUIRE(of_layer.parts[p].kept);
                CHECK(*of_layer.parts[p].kept == (parts_over_air.count(p) ? Arachne3D2::KeptPart::OverAir :
                                                                          Arachne3D2::KeptPart::SlicersLaying));
            }
        if (!rows.empty()) {
            CHECK(bridge == bridging);
            out.insert(index);
        }
    }
    return out;
}

// Without thick bridges a stretch over air has the layer's height, as in their projects; with them, the default, it is
// a round thread as high as the nozzle.
TEST_CASE("Arachne3D2 lanes: a wall with a stretch over air keeps the slicer's lines", "[Arachne3D2]")
{
    for (const char *thick : {"0", "1"}) {
        const Items items{with(with(plain, arachne_3d2), {{"thick_bridges", thick}})};
        const Items timed{with(items, {{"enable_dynamic_overhang_speeds", "1"}})};
        DYNAMIC_SECTION("a bridging stretch, thick bridges " << thick) {
            CHECK(kept_layers(items, ledge(), true) == std::set<std::size_t>{10});
        }
        // Radius 0.6 mm more on every layer: the inner lines leave the layer below partly, not enough to bridge.
        DYNAMIC_SECTION("a slight overhang, with the overhang speeds, thick bridges " << thick) {
            CHECK_FALSE(kept_layers(timed, RouteTest::Parts::widening(5., 11., 2.), false).empty());
        }
        DYNAMIC_SECTION("the same slope without the overhang speeds, thick bridges " << thick) {
            CHECK(kept_layers(items, RouteTest::Parts::widening(5., 11., 2.), false).empty());
        }
        DYNAMIC_SECTION("inner lines fully on the layer below, with the overhang speeds, thick bridges " << thick) {
            CHECK(kept_layers(timed, RouteTest::Parts::widening(5., 7., 2.), false).empty());
        }
    }
}

TEST_CASE("Arachne3D2 lanes: with thick bridges the whole band of such a wall is kept", "[Arachne3D2]")
{
    const auto sliced{processed(with(plain, arachne_3d2), ledge())};
    const auto lanes{lanes_of(sliced->object())};
    std::size_t walls{0};
    for (const Lane &lane : lanes->layers.at(10).lanes)
        if (lane.depth > 0) {
            ++walls;
            CHECK(lane.maker == Maker::Kept);
            CHECK(lane.over_air);
        }
    CHECK(walls > 0);
}

TEST_CASE("Arachne3D2 lanes: every loop of the slicer lies in one part", "[Arachne3D2]")
{
    for (const char *thick : {"0", "1"})
        for (const char *generator : {"classic", "arachne"}) {
            CAPTURE(thick, generator);
            const auto sliced{processed(with(with(plain, arachne_3d2),
                {{"thick_bridges", thick}, {"perimeter_generator", generator}}), ledge())};
            std::size_t of_two_heights{0};
            for (const Arachne3D2::Layer &layer : volume_of(sliced->object()).layers) {
                CAPTURE(layer.print_z);
                std::map<int, std::set<int>>   parts;
                std::map<int, std::set<float>> heights;
                int                            entities{0};
                for (std::size_t index{0}; index < layer.lines.size(); ++index) {
                    const Arachne3D2::Line &line{layer.lines[index]};
                    // Numbered in the order of the lines, the paths of one entity next to each other.
                    REQUIRE((line.entity == entities || line.entity == entities - 1));
                    entities = std::max(entities, line.entity + 1);
                    if (line.role.is_perimeter()) {
                        parts[line.entity].insert(line.part);
                        heights[line.entity].insert(line.height);
                    }
                }
                CHECK(layer.entities == entities);
                for (const auto &[entity, of_entity] : parts)
                    CHECK(of_entity.size() == 1);
                for (const auto &[entity, of_entity] : heights)
                    of_two_heights += of_entity.size() > 1;
            }
            // With thick bridges a loop over the ledge has paths of two heights.
            CHECK((of_two_heights > 0) == (std::string{thick} == "1"));
        }
}

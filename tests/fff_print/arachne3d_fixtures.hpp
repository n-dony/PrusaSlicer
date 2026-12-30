#ifndef arachne3d_fixtures_hpp_
#define arachne3d_fixtures_hpp_

// Arachne 3D, stage 1: what the tests of the generator share. A processed print, and what it made written as text,
// so that two prints can be compared line by line.

#include <cstddef>
#include <functional>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "test_data.hpp"

namespace Arachne3DTest {

using namespace Slic3r;

using Items = std::vector<std::pair<std::string, std::string>>;

inline DynamicPrintConfig config_of(const Items &items)
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
    // full_print_config() holds lists of enums as ConfigOptionEnums<T>, which reads any name as the first value. The
    // slicer itself has ConfigOptionEnumsGeneric there.
    for (const std::string &key : config.keys())
        if (config.option(key)->type() == coEnums)
            config.set_key_value(key, print_config_def.get(key)->create_default_option());
    for (const auto &[key, value] : items)
        config.set_deserialize_strict(key, value);
    return config;
}

// `items` and then `more`, which overrides them.
inline Items with(Items items, const Items &more)
{
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

struct Sliced
{
    Print              print;
    Model              model;
    DynamicPrintConfig config;

    const PrintObject &object(const std::size_t i = 0) const { return *print.objects()[i]; }
};

// What is done to the model's first object before it is placed: further volumes, height ranges, settings.
using Change = std::function<void(ModelObject &)>;

inline std::unique_ptr<Sliced> placed(const Items &items, TriangleMesh mesh, const Change &change = {})
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_of(items);
    ModelObject *object{sliced->model.add_object()};
    object->name = "part.stl";
    object->add_volume(std::move(mesh));
    object->add_instance();
    if (change)
        change(*object);
    Test::init_print(std::vector<TriangleMesh>{}, sliced->print, sliced->model, sliced->config);
    return sliced;
}

inline std::unique_ptr<Sliced> processed(const Items &items, TriangleMesh mesh, const Change &change = {})
{
    auto sliced{placed(items, std::move(mesh), change)};
    sliced->print.set_status_silent();
    sliced->print.process();
    return sliced;
}

// processed(), with the tables which say what lies beside the walls: a slice keeps none unless asked to.
inline std::unique_ptr<Sliced> processed_with_tables(const Items &items, TriangleMesh mesh, const Change &change = {})
{
    auto sliced{placed(items, std::move(mesh), change)};
    sliced->print.set_status_silent();
    sliced->print.ask_for_lane_tables();
    sliced->print.process();
    return sliced;
}

inline void write_points(std::ostream &out, const Points &points)
{
    for (const Point &point : points)
        out << ' ' << point.x() << ',' << point.y();
}

inline void write_path(std::ostream &out, const ExtrusionPath &path)
{
    const ExtrusionAttributes &attributes{path.attributes()};
    const ExtrusionRole        role{attributes.role};
    int                        bits{0};
    for (int i = 0; i < int(ExtrusionRoleModifier::Count); ++i)
        if (role.has(ExtrusionRoleModifier(i)))
            bits |= 1 << i;
    out << "path role " << bits << (path.can_reverse() ? "" : " oriented") << " width " << attributes.width
        << " height " << attributes.height << " mm3 " << attributes.mm3_per_mm << " index "
        << (attributes.perimeter_index ? int(*attributes.perimeter_index) : -1) << " pass "
        << (attributes.pass_index ? int(*attributes.pass_index) : -1);
    if (attributes.overhang_attributes)
        out << " overhang " << attributes.overhang_attributes->start_distance_from_prev_layer << ' '
            << attributes.overhang_attributes->end_distance_from_prev_layer;
    out << " :";
    write_points(out, path.polyline.points);
    out << '\n';
}

inline void write_entity(std::ostream &out, const ExtrusionEntity &entity)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        out << "collection" << (collection->no_sort ? " no_sort" : "") << " {\n";
        for (const ExtrusionEntity *child : collection->entities)
            write_entity(out, *child);
        out << "}\n";
    } else if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        out << "loop " << int(loop->loop_role()) << " {\n";
        for (const ExtrusionPath &path : loop->paths)
            write_path(out, path);
        out << "}\n";
    } else if (const auto *multi{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        out << "multipath {\n";
        for (const ExtrusionPath &path : multi->paths)
            write_path(out, path);
        out << "}\n";
    } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}) {
        write_path(out, *path);
    } else {
        out << "unknown entity\n";
    }
}

inline void write_area(std::ostream &out, const ExPolygons &area)
{
    for (const ExPolygon &expolygon : area) {
        out << "contour";
        write_points(out, expolygon.contour.points);
        out << '\n';
        for (const Polygon &hole : expolygon.holes) {
            out << "hole";
            write_points(out, hole.points);
            out << '\n';
        }
    }
}

// The walls of one layer: what the perimeter generator made.
inline std::string walls_of(const Layer &layer)
{
    std::ostringstream out;
    out << std::setprecision(17);
    for (const LayerRegion *region : layer.regions()) {
        out << "region\n";
        write_entity(out, region->perimeters());
        out << "gap fill\n";
        write_entity(out, region->thin_fills());
        out << "infill area\n";
        write_area(out, region->fill_expolygons());
    }
    return out.str();
}

// The walls of all layers of the first object, one entry per layer.
inline std::vector<std::string> walls_of(const Print &print)
{
    std::vector<std::string> layers;
    for (const Layer *layer : print.objects().front()->layers())
        layers.push_back(walls_of(*layer));
    return layers;
}

// The infill of all layers of the first object, one entry per layer.
inline std::vector<std::string> fills_of(const Print &print)
{
    std::vector<std::string> layers;
    for (const Layer *layer : print.objects().front()->layers()) {
        std::ostringstream out;
        out << std::setprecision(17);
        for (const LayerRegion *region : layer->regions()) {
            out << "region\n";
            write_entity(out, region->fills());
        }
        layers.push_back(out.str());
    }
    return layers;
}

// G-code without its first line and the block of settings: body() of golden.sh.
inline std::string body_of_gcode(const std::string &gcode)
{
    const std::size_t begin{gcode.find('\n') + 1};
    return gcode.substr(begin, gcode.find("; prusaslicer_config = begin") - begin);
}

// Every path of the walls of a layer, in order.
inline void collect_paths(const ExtrusionEntity &entity, std::vector<const ExtrusionPath *> &out)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *child : collection->entities)
            collect_paths(*child, out);
    } else if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        for (const ExtrusionPath &path : loop->paths)
            out.push_back(&path);
    } else if (const auto *multi{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        for (const ExtrusionPath &path : multi->paths)
            out.push_back(&path);
    } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}) {
        out.push_back(path);
    }
}

inline std::vector<const ExtrusionPath *> wall_paths(const Layer &layer)
{
    std::vector<const ExtrusionPath *> paths;
    for (const LayerRegion *region : layer.regions())
        collect_paths(region->perimeters(), paths);
    return paths;
}

// Length of all walls of a layer, mm.
inline double wall_length(const Layer &layer)
{
    double length{0.};
    for (const ExtrusionPath *path : wall_paths(layer))
        length += unscale<double>(path->length());
    return length;
}

} // namespace Arachne3DTest

#endif // arachne3d_fixtures_hpp_

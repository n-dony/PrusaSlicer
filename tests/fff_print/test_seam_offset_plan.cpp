// Internal seam offset: beads of a processed print and the seam table of a whole object.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <initializer_list>
#include <memory>
#include <set>
#include <vector>

#include "libslic3r/GCode/SeamOffsetPlan.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"

using namespace Slic3r;
using namespace Slic3r::Seams::Offset;
using Catch::Approx;

namespace {

constexpr double ring_radius{15.};
constexpr double ring_wall{1.3};

struct Sliced
{
    Model model;
    Print print;

    const PrintObject &object() const { return *print.objects().front(); }
};

DynamicPrintConfig plan_config(std::initializer_list<ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
    config.set_deserialize_strict({
        {"perimeter_generator", "arachne"},
        {"perimeters", "3"},
        {"fill_density", "0"},
        {"skirts", "0"},
        {"layer_height", "0.2"},
        {"first_layer_height", "0.2"},
        {"min_layer_height", "0.07"},
        {"nozzle_diameter", "0.4"},
        {"perimeter_extrusion_width", "0.45"},
        {"external_perimeter_extrusion_width", "0.45"},
    });
    config.set_deserialize_strict(items);
    return config;
}

// Processes one object made of `add_volumes`.
template<class AddVolumes> std::unique_ptr<Sliced> process(const DynamicPrintConfig &config, AddVolumes add_volumes)
{
    auto sliced{std::make_unique<Sliced>()};
    ModelObject *object{sliced->model.add_object()};
    object->name = "object.stl";
    add_volumes(*object);
    object->add_instance()->set_offset(Vec3d(100, 100, 0));
    object->ensure_on_bed();
    sliced->print.auto_assign_extruders(object);
    sliced->print.apply(sliced->model, config);
    REQUIRE(sliced->print.validate().empty());
    sliced->print.set_status_silent();
    sliced->print.process();
    return sliced;
}

// A tube with a thin wall: a cylinder with a negative volume inside.
std::unique_ptr<Sliced> ring(std::initializer_list<ConfigBase::SetDeserializeItem> items, const double height = 2.)
{
    return process(plan_config(items), [height](ModelObject &object) {
        object.add_volume(make_cylinder(ring_radius, height));
        TriangleMesh hole{make_cylinder(ring_radius - ring_wall, height + 2.)};
        hole.translate(0.f, 0.f, -1.f);
        object.add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
    });
}

void collect_loops(const ExtrusionEntity &entity, std::vector<const ExtrusionLoop *> &loops)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *child : collection->entities)
            collect_loops(*child, loops);
    } else if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        if (loop->paths.front().polyline.first_point() == loop->paths.back().polyline.last_point())
            loops.push_back(loop);
    }
}

// The closed perimeter loops of the main pass of a layer.
std::vector<const ExtrusionLoop *> main_loops(const Layer &layer)
{
    std::vector<const ExtrusionLoop *> loops;
    for (const LayerRegion *layerm : layer.regions())
        collect_loops(layerm->perimeters(), loops);
    return loops;
}

std::vector<const ExtrusionLoop *> sub_loops(const Layer &layer, const std::size_t pass)
{
    std::vector<const ExtrusionLoop *> loops;
    for (const LayerRegion *layerm : layer.regions())
        if (pass < layerm->external_sub_passes().size())
            collect_loops(layerm->external_sub_passes()[pass], loops);
    return loops;
}

bool is_external(const ExtrusionLoop &loop)
{
    return std::any_of(loop.paths.begin(), loop.paths.end(), [](const ExtrusionPath &path) {
        return path.role().is_external_perimeter();
    });
}

// The contour external has a positive area, the hole external a negative one.
const ExtrusionLoop *external_of(const std::vector<const ExtrusionLoop *> &loops, const bool contour_side)
{
    for (const ExtrusionLoop *loop : loops)
        if (is_external(*loop) && loop->is_counter_clockwise() == contour_side)
            return loop;
    return nullptr;
}

Vec2d extreme_x(const ExtrusionLoop &loop, const bool largest)
{
    Points points;
    for (const ExtrusionPath &path : loop.paths)
        append(points, path.polyline.points);
    const auto less = [](const Point &a, const Point &b) { return a.x() < b.x(); };
    const Point point{largest ? *std::max_element(points.begin(), points.end(), less) :
                                *std::min_element(points.begin(), points.end(), less)};
    return unscaled(point);
}

struct FakeSeams
{
    std::atomic<int> method_calls{0};
    std::atomic<int> finalize_calls{0};

    // The method puts the contour's seam at the largest X and a hole's seam on the other side, so a
    // hole which is not reached through the wall is half a turn away from the contour's place.
    Callbacks callbacks()
    {
        Callbacks callbacks;
        callbacks.method_seam = [this](std::size_t, const Bead &bead, const PrintRegion &, std::optional<std::size_t>)
            -> std::optional<MethodSeam> {
            ++method_calls;
            const Vec2d place{extreme_x(*bead.loop, bead.contour_side)};
            return MethodSeam{Point::new_scale(place.x(), place.y()), place, false, nullptr};
        };
        callbacks.finalize = [this](std::size_t, const Bead &, const PrintRegion &, const LoopPoint &at)
            -> boost::variant<Point, Seams::Scarf::Scarf> {
            ++finalize_calls;
            return Point::new_scale(at.point.x(), at.point.y());
        };
        return callbacks;
    }
};

Settings offset_of_2mm() { return Settings{true, 2., false, isohAlternate}; }

SeamTable plan(const Sliced &sliced, FakeSeams &seams)
{
    return plan_object(sliced.object(), offset_of_2mm(), seams.callbacks(), []() {});
}

Vec2d seam_at(const SeamTable &table, const ExtrusionLoop *loop)
{
    REQUIRE(loop != nullptr);
    REQUIRE(table.count(loop) == 1);
    const Point *point{boost::get<Point>(&table.at(loop))};
    REQUIRE(point != nullptr);
    return unscaled(*point);
}

// The hole's external starts straight across the wall from the contour's seam.
void check_hole_at_contour(const SeamTable &table, const std::vector<const ExtrusionLoop *> &loops)
{
    const ExtrusionLoop *contour{external_of(loops, true)};
    const ExtrusionLoop *hole{external_of(loops, false)};
    REQUIRE(contour != nullptr);
    REQUIRE(hole != nullptr);
    const Vec2d contour_seam{seam_at(table, contour)};
    CHECK((contour_seam - extreme_x(*contour, true)).norm() < 1e-4);
    const Vec2d hole_seam{seam_at(table, hole)};
    INFO("contour (" << contour_seam.x() << ", " << contour_seam.y() << "), hole (" << hole_seam.x() << ", "
                     << hole_seam.y() << ")");
    CHECK((hole_seam - contour_seam).norm() < ring_wall);
}

std::size_t internal_count(const Layer &layer)
{
    const std::vector<const ExtrusionLoop *> loops{main_loops(layer)};
    return std::count_if(loops.begin(), loops.end(), [](const ExtrusionLoop *loop) { return !is_external(*loop); });
}

} // namespace

TEST_CASE("Seam offset: beads of a thin ring", "[SeamOffset][Plan]")
{
    const auto sliced{ring({})};
    const PrintObject &object{sliced->object()};
    REQUIRE(object.layer_count() == 10);

    for (std::size_t i{0}; i < object.layer_count(); ++i) {
        INFO("layer " << i);
        const Layer &layer{*object.layers()[i]};
        const std::vector<Bead> beads{collect_beads(object, i, false)};
        const std::vector<const ExtrusionLoop *> loops{main_loops(layer)};
        REQUIRE(loops.size() >= 3);
        REQUIRE(beads.size() == loops.size());
        std::size_t externals{0};
        for (const Bead &bead : beads) {
            REQUIRE(bead.loop != nullptr);
            CHECK(std::count(loops.begin(), loops.end(), bead.loop) == 1);
            CHECK(bead.on_this_layer);
            CHECK(bead.external == is_external(*bead.loop));
            CHECK(bead.contour_side == bead.loop->is_counter_clockwise());
            CHECK(bead.flipped == bead.loop->is_clockwise());
            CHECK(bead.slice_index == 0);
            CHECK(bead.length == Approx(unscaled(bead.loop->length())));
            REQUIRE(bead.spans.size() == bead.loop->paths.size());
            REQUIRE(bead.span_of_line.size() == bead.lines.get_lines().size());
            for (const Bead::Span &span : bead.spans) {
                CHECK(span.width == Approx(0.45).margin(0.15));
                CHECK(span.z_low == Approx(layer.print_z - layer.height).margin(1e-6));
                CHECK(span.z_high == Approx(layer.print_z));
                CHECK_FALSE(span.bridge);
            }
            if (bead.external)
                ++externals;
            else
                CHECK(bead.perimeter_index == 1);
        }
        CHECK(externals == 2);
    }
}

TEST_CASE("Seam offset: an open loop is counted but not placed", "[SeamOffset][Plan]")
{
    const auto sliced{ring({}, 0.4)};
    const PrintObject &object{sliced->object()};
    const Layer &layer{*object.layers().front()};
    const std::vector<const ExtrusionLoop *> loops{main_loops(layer)};
    const auto internal{std::find_if(loops.begin(), loops.end(), [](const ExtrusionLoop *loop) { return !is_external(*loop); })};
    REQUIRE(internal != loops.end());
    // What combining leaves of a loop when it removes a part of its paths.
    ExtrusionLoop &loop{const_cast<ExtrusionLoop &>(**internal)};
    REQUIRE(loop.paths.back().polyline.points.size() >= 2);
    loop.paths.back().polyline.points.pop_back();

    const std::vector<Bead> beads{collect_beads(object, 0, false)};
    CHECK(beads.size() == loops.size());
    CHECK(std::count_if(beads.begin(), beads.end(), [](const Bead &bead) { return bead.loop == nullptr; }) == 1);

    FakeSeams seams;
    const SeamTable table{plan(*sliced, seams)};
    CHECK(table.count(&loop) == 0);
    CHECK(table.size() == 2 * loops.size() - 1);
}

TEST_CASE("Seam offset: every closed loop of a ring is planned once", "[SeamOffset][Plan]")
{
    const auto sliced{ring({})};
    const PrintObject &object{sliced->object()};
    FakeSeams seams;
    const SeamTable table{plan(*sliced, seams)};

    std::size_t count{0}, externals{0};
    for (const Layer *layer : object.layers()) {
        INFO("layer at " << layer->print_z);
        const std::vector<const ExtrusionLoop *> loops{main_loops(*layer)};
        count += loops.size();
        for (const ExtrusionLoop *loop : loops) {
            CHECK(table.count(loop) == 1);
            externals += is_external(*loop) ? 1 : 0;
        }
        check_hole_at_contour(table, loops);
        // Alternate: the neighbour of the contour's external starts 2 mm further along the print direction.
        const Vec2d contour_seam{seam_at(table, external_of(loops, true))};
        for (const ExtrusionLoop *loop : loops)
            if (!is_external(*loop)) {
                const Vec2d start{seam_at(table, loop)};
                CHECK((start - contour_seam).norm() == Approx(2.).margin(0.2));
                CHECK(start.y() > contour_seam.y());
            }
    }
    CHECK(table.size() == count);
    CHECK(std::size_t(seams.method_calls.load()) == externals);
    // All but the contour's external of every layer.
    CHECK(std::size_t(seams.finalize_calls.load()) == count - object.layer_count());
}

TEST_CASE("Seam offset: combined beads of upper layers carry the walk", "[SeamOffset][Plan]")
{
    for (const int every : {2, 3}) {
        INFO("every " << every);
        const std::string layers{std::to_string(every)};
        const auto sliced{ring({
            {"layer_height", "0.1"},
            {"first_internal_perimeter_every_layers", layers},
            {"second_internal_perimeter_every_layers", layers},
        })};
        const PrintObject &object{sliced->object()};
        FakeSeams seams;
        const SeamTable table{plan(*sliced, seams)};

        std::size_t without_internal{0}, count{0};
        for (std::size_t i{0}; i < object.layer_count(); ++i) {
            INFO("layer " << i);
            const Layer &layer{*object.layers()[i]};
            const std::vector<const ExtrusionLoop *> loops{main_loops(layer)};
            count += loops.size();
            check_hole_at_contour(table, loops);

            if (internal_count(layer) > 0)
                continue;
            ++without_internal;
            const std::vector<Bead> beads{collect_beads(object, i, false)};
            REQUIRE(beads.size() == loops.size() + 1);
            const Bead &upper{beads.back()};
            CHECK_FALSE(upper.on_this_layer);
            CHECK_FALSE(upper.external);
            CHECK(upper.slice_index == 0);
            CHECK(upper.spans.front().z_low < layer.print_z - EPSILON);
            CHECK(upper.spans.front().z_high > layer.print_z + EPSILON);
        }
        // The layers below a group top have no internal perimeter of their own.
        CHECK(without_internal >= (object.layer_count() - 1) * (every - 1) / every);
        CHECK(table.size() == count);
    }
}

TEST_CASE("Seam offset: a bridging layer adds no combined bead below", "[SeamOffset][Plan]")
{
    // A disc overhanging a narrower one: the perimeters of its first layer bridge.
    const auto sliced{process(plan_config({{"thick_bridges", "1"}}), [](ModelObject &object) {
        object.add_volume(make_cylinder(8., 2.));
        TriangleMesh top{make_cylinder(12., 1.)};
        top.translate(0.f, 0.f, 2.f);
        object.add_volume(std::move(top));
    })};
    const PrintObject &object{sliced->object()};

    bool tall_bridge{false};
    for (const Layer *layer : object.layers())
        for (const ExtrusionLoop *loop : main_loops(*layer))
            for (const ExtrusionPath &path : loop->paths)
                tall_bridge |= path.role().is_bridge() && path.height() > layer->height + EPSILON;
    REQUIRE(tall_bridge);

    bool bridge_seen{false};
    for (std::size_t i{0}; i < object.layer_count(); ++i) {
        INFO("layer " << i);
        const Layer &layer{*object.layers()[i]};
        for (const Bead &bead : collect_beads(object, i, false)) {
            CHECK(bead.on_this_layer);
            for (const Bead::Span &span : bead.spans) {
                bridge_seen |= span.bridge;
                CHECK(span.z_low >= layer.print_z - layer.height - EPSILON);
            }
        }
    }
    CHECK(bridge_seen);
}

TEST_CASE("Seam offset: external sub-layers are planned", "[SeamOffset][Plan]")
{
    const auto sliced{ring({{"external_perimeter_sublayers", "2"}})};
    const PrintObject &object{sliced->object()};
    FakeSeams seams;
    const SeamTable table{plan(*sliced, seams)};

    std::size_t count{0}, passes{0};
    for (const Layer *layer : object.layers()) {
        INFO("layer at " << layer->print_z);
        const std::vector<const ExtrusionLoop *> loops{main_loops(*layer)};
        count += loops.size();
        for (const ExtrusionLoop *loop : loops)
            CHECK(table.count(loop) == 1);
        check_hole_at_contour(table, loops);

        const std::vector<const ExtrusionLoop *> lower{sub_loops(*layer, 0)};
        if (lower.empty())
            continue;
        ++passes;
        REQUIRE(lower.size() == 2);
        count += lower.size();
        check_hole_at_contour(table, lower);
    }
    REQUIRE(passes >= 8);
    // Nothing but the externals is written from a sub-layer.
    CHECK(table.size() == count);
}

TEST_CASE("Seam offset: two runs give the same table", "[SeamOffset][Plan]")
{
    const auto sliced{ring({
        {"layer_height", "0.1"},
        {"first_internal_perimeter_every_layers", "3"},
    })};
    FakeSeams seams;
    const SeamTable first{plan(*sliced, seams)};
    const SeamTable second{plan(*sliced, seams)};
    REQUIRE(!first.empty());
    REQUIRE(first.size() == second.size());
    for (const auto &[loop, seam] : first) {
        REQUIRE(second.count(loop) == 1);
        CHECK(seam_at(first, loop) == seam_at(second, loop));
    }
}

TEST_CASE("Seam offset: planning can be canceled", "[SeamOffset][Plan]")
{
    const auto sliced{ring({}, 0.4)};
    FakeSeams seams;
    struct Canceled
    {};
    CHECK_THROWS_AS(
        plan_object(sliced->object(), offset_of_2mm(), seams.callbacks(), []() { throw Canceled{}; }), Canceled
    );
}

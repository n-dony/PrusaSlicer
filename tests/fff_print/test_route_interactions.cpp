// Continuous routes: routes with the other features.

#include <catch2/catch_test_macros.hpp>

#include <string>
#include <vector>

#include <boost/variant.hpp>

#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/GCode/SeamOffset.hpp"
#include "libslic3r/GCode/SeamPlacer.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "route_joint.hpp"
#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;
using namespace SeamOffsetTest;

namespace {

// Rear seams, 50 % offset, no solid layers: every layer of a part is the same three perimeters.
DynamicPrintConfig route_config(std::initializer_list<ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config{gcode_config({
        {"seam_position", "rear"},
        {"top_solid_layers", "0"},
        {"bottom_solid_layers", "0"},
        {"top_one_perimeter_type", "none"},
        {"internal_seam_offset", "50%"},
        {"continuous_route", "half_loops"},
    })};
    config.set_deserialize_strict(items);
    return config;
}

// A tube of outer radius 15 mm whose hole is off centre by 1 mm towards +Y: the wall is 2.6 mm thick
// at the rear, where the two sides touch, and 4.6 mm at the front.
AddVolumes eccentric_ring()
{
    return [](ModelObject &object) {
        object.add_volume(make_cylinder(15., 1.));
        TriangleMesh hole{make_cylinder(11.4, 3.)};
        hole.translate(0.f, 1.f, -1.f);
        object.add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME);
    };
}

struct External
{
    const Layer *layer;
    const PrintRegion *region;
    const ExtrusionLoop *loop;
};

// The external loop of the hole, or of the contour, of one layer.
External external_of(const Print &print, const std::size_t layer_index, const bool hole)
{
    const Layer *layer{print.objects().front()->layers()[layer_index]};
    for (const LayerRegion *region : layer->regions())
        for (const ExtrusionEntity *island : region->perimeters().entities)
            for (const ExtrusionEntity *entity : dynamic_cast<const ExtrusionEntityCollection &>(*island).entities)
                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(entity)};
                    loop != nullptr && loop->paths.front().role().is_external_perimeter() &&
                    loop->is_clockwise() == hole)
                    return {layer, &region->region(), loop};
    FAIL("no such external");
    return {};
}

Seams::Placer placer_of(const Print &print)
{
    Seams::Placer placer;
    placer.init(print.objects(), Seams::Placer::get_params(print.full_print_config()), []() {});
    return placer;
}

Vec2d seam_of(const Seams::Placer &placer, const External &external)
{
    const bool flipped{Seams::Offset::prints_reversed(*external.loop, false)};
    const boost::variant<Point, Seams::Scarf::Scarf> seam{
        placer.place_seam(external.layer, external.region, *external.loop, flipped, Point::Zero())};
    const Point *point{boost::get<Point>(&seam)};
    REQUIRE(point != nullptr);
    return unscaled(*point);
}

// Slices and returns the seam offset warnings of the G-code export.
std::vector<std::string> offset_warnings(Print &print)
{
    Test::gcode(print);
    std::vector<std::string> result;
    for (const PrintStateBase::Warning &warning : print.step_state_with_warnings(psGCodeExport).warnings)
        if (warning.current && warning.message.find("The internal seam offset was kept as set.") != std::string::npos)
            result.push_back(warning.message);
    return result;
}

std::vector<std::string> offset_warnings(const DynamicPrintConfig &config, const AddVolumes &add_volumes)
{
    return offset_warnings(apply_print(config, {Object{add_volumes}})->print);
}

bool has(const std::string &message, const std::string &part) { return message.find(part) != std::string::npos; }

} // namespace

TEST_CASE("Routes with the seam offset: a route joins its external at the planned seam", "[Routes][SeamOffset]")
{
    // The wall is thin at the seam of the contour: the seam plan walks through to the hole and puts its
    // external at the offset. As a route the two sides are separate walls.
    const auto planned{apply_print(route_config({}), {Object{eccentric_ring()}})};
    planned->print.process();
    const auto plain{apply_print(route_config({{"internal_seam_offset", "0"}}), {Object{eccentric_ring()}})};
    plain->print.process();

    const Seams::Placer placer{placer_of(planned->print)};
    const Seams::Placer plain_placer{placer_of(plain->print)};
    Planner planner;
    planner.init(planned->print, placer, planned->print.config(), []() {});

    for (std::size_t layer = 1; layer < planned->print.objects().front()->layers().size(); ++layer) {
        for (const bool hole : {false, true}) {
            INFO("layer " << layer << ", hole " << hole);
            const External external{external_of(planned->print, layer, hole)};
            const Route *route{planner.find(external.loop)};
            REQUIRE(route != nullptr);
            REQUIRE(route->members.size() == 3);
            const Vec2d seam{seam_of(placer, external)};
            const Vec2d method_seam{seam_of(plain_placer, external_of(plain->print, layer, hole))};
            const Vec2d joint{RouteTest::joint_of(*route).centre};
            INFO("joint " << joint.transpose() << ", seam " << seam.transpose() << ", method "
                          << method_seam.transpose());
            CHECK((joint - seam).norm() < 0.2);
            // The contour keeps the seam of the method, the hole's external is moved half way round.
            if (hole)
                CHECK((seam - method_seam).norm() > 20.);
            else
                CHECK((seam - method_seam).norm() < 0.05);
        }
    }
}

TEST_CASE("Routes with the seam offset: the warning does not count the loops a route joins", "[Routes][SeamOffset]")
{
    // 5 layers, all of them too close without a route. The first layer keeps its normal loops.
    const auto off{offset_warnings(route_config({{"perimeters", "2"}, {"internal_seam_offset", "0.2"}, {"continuous_route", "off"}}),
        cylinder())};
    REQUIRE(off.size() == 1);
    CHECK(has(off.front(), "Seams still touch on 5 layer(s), first at height 0.2 mm."));

    const auto routed{offset_warnings(route_config({{"perimeters", "2"}, {"internal_seam_offset", "0.2"}}), cylinder())};
    REQUIRE(routed.size() == 1);
    INFO(routed.front());
    CHECK(has(routed.front(), "Seams still touch on 1 layer(s), first at height 0.2 mm."));
}

TEST_CASE("Routes with the seam offset: the holes menu line does not count joined loops", "[Routes][SeamOffset]")
{
    const auto off{offset_warnings(
        route_config({{"internal_seam_offset_holes", "same"}, {"continuous_route", "off"}}), eccentric_ring())};
    REQUIRE(off.size() == 1);
    CHECK(has(off.front(), "starts neighbouring perimeters at the same place on 5 layer(s)"));

    const auto routed{offset_warnings(route_config({{"internal_seam_offset_holes", "same"}}), eccentric_ring())};
    REQUIRE(routed.size() == 1);
    INFO(routed.front());
    CHECK(has(routed.front(), "starts neighbouring perimeters at the same place on 1 layer(s)"));
    CHECK(has(routed.front(), "Seams still touch on 1 layer(s)"));
}

TEST_CASE("Routes with the seam offset: the loops of walls without a route are still counted", "[Routes][SeamOffset]")
{
    // A thin wall with two internals and "same": both joints at one place, so Strict prints it normally.
    const auto thin{offset_warnings(
        route_config({{"internal_seam_offset_holes", "same"}, {"continuous_route_protection", "strict"}}), ring(1.7))};
    REQUIRE(thin.size() == 1);
    INFO(thin.front());
    CHECK(has(thin.front(), "Seams still touch on 5 layer(s)"));

    // Of two cylinders, one without a route.
    Object normal{cylinder(), {140., 100.}};
    normal.overrides = {{"continuous_route", "off"}};
    const DynamicPrintConfig config{route_config({{"perimeters", "2"}, {"internal_seam_offset", "0.2"}})};
    const auto sliced{apply_print(config, {Object{cylinder(), {60., 100.}}, normal})};
    sliced->model.objects[0]->name = "routed.stl";
    sliced->model.objects[1]->name = "normal.stl";
    sliced->print.apply(sliced->model, config);
    const auto mixed{offset_warnings(sliced->print)};
    REQUIRE(mixed.size() == 2);
    for (const std::string &message : mixed) {
        INFO(message);
        CHECK((has(message, "routed.stl") || has(message, "normal.stl")));
        CHECK(has(message, has(message, "routed.stl") ? "Seams still touch on 1 layer(s)" :
                                                        "Seams still touch on 5 layer(s)"));
    }
}

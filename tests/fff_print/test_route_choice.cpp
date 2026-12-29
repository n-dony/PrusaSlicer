// Continuous routes: which settings a wall takes, and the route settings per height range, part and modifier
// (STEP-48 to 50).

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <boost/filesystem.hpp>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteWalls.hpp"
#include "libslic3r/GCode/RouteWarnings.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Tesselate.hpp"
#include "route_fixtures.hpp"

using namespace RouteTest;
using Catch::Approx;

namespace {

// What choice_from() reads.
using ChoiceConfig = PrintRegionConfig;

const std::vector<std::string> generators{"classic", "arachne"};

const Items combined{{"first_internal_perimeter_every_layers", "2"}, {"second_internal_perimeter_every_layers", "2"}};

// A print with the menu at `route`, written with relative E, so that the moves of two prints can be compared.
Items base(const std::string &generator, const std::string &route, const Items &more = {})
{
    Items items{{"perimeter_generator", generator}, {"continuous_route", route}, {"use_relative_e_distances", "1"},
        {"layer_gcode", "G92 E0"}};
    items.insert(items.end(), more.begin(), more.end());
    return items;
}

using Change = std::function<void(ModelObject &)>;

// `mesh` sliced with `items`, its object changed by `change` before.
std::unique_ptr<Sliced> sliced_with(const Items &items, TriangleMesh mesh, const Change &change = {})
{
    auto sliced{std::make_unique<Sliced>()};
    sliced->config = config_with(items);
    Test::init_print({std::move(mesh)}, sliced->print, sliced->model, sliced->config);
    if (change) {
        change(*sliced->model.objects.front());
        sliced->print.apply(sliced->model, sliced->config);
    }
    sliced->gcode = Test::gcode(sliced->print);
    return sliced;
}

TriangleMesh cylinder(const double height = 4.) { return make_cylinder(10., height); }

void set_all(ModelConfig &config, const Items &items)
{
    for (const auto &[key, value] : items)
        config.set_deserialize_strict(key, value);
}

void add_range(ModelObject &object, const double from, const double to, const Items &items)
{
    ModelConfig &range{object.layer_config_ranges[{from, to}]};
    // Every range needs it, as the GUI gives it.
    range.set_deserialize_strict("layer_height", "0.2");
    set_all(range, items);
}

// A modifier over everything beyond x = `from`, measured from the middle of the object.
void add_modifier(ModelObject &object, const double from, const Items &items)
{
    const BoundingBoxf3 box{object.raw_mesh_bounding_box()};
    const double start{box.center().x() + from};
    TriangleMesh mesh{make_cube(box.max.x() - start + 1., box.size().y() + 2., box.size().z() + 2.)};
    mesh.translate(float(start), float(box.min.y() - 1.), float(box.min.z() - 1.));
    ModelVolume *volume{object.add_volume(std::move(mesh), ModelVolumeType::PARAMETER_MODIFIER)};
    set_all(volume->config, items);
}

const PrintObject &object_of(const Sliced &sliced) { return *sliced.print.objects().front(); }

bool is_in(const Layer &layer, const double from, const double to)
{
    return layer.slice_z >= from && layer.slice_z < to;
}

// The wall extrusions of each layer: where each ends, at which height and with how much filament.
std::map<int, std::vector<std::string>> walls_by_layer(const std::string &gcode)
{
    std::map<int, std::vector<std::string>> result;
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line))
            result[line.layer].push_back(std::to_string(line.x) + " " + std::to_string(line.y) + " " +
                std::to_string(line.z) + " " + std::to_string(line.e) + " " + line.type);
    return result;
}

// Filament of the walls of each layer, mm.
std::map<int, double> filament_by_layer(const std::string &gcode)
{
    std::map<int, double> result;
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line))
            result[line.layer] += line.e;
    return result;
}

// Every layer of `gcode` has the wall plastic of that of `reference`: no line is missing or printed twice. A
// route itself has about 2% less at its links; a line of these walls is a quarter of a layer or more.
void check_same_plastic(const std::string &gcode, const std::string &reference)
{
    const std::map<int, double> of{filament_by_layer(gcode)}, expected{filament_by_layer(reference)};
    REQUIRE(of.size() == expected.size());
    for (const auto &[layer, filament] : expected) {
        INFO("layer " << layer);
        REQUIRE(of.count(layer) == 1);
        CHECK(of.at(layer) == Approx(filament).epsilon(0.05));
    }
}

// No wall move of the layers [first, last] is below the height of its layer.
bool none_low(const std::string &gcode, const PrintObject &object, const std::function<bool(std::size_t)> &asked)
{
    for (const GcodeLine &line : parse(gcode))
        if (is_wall(line) && line.layer >= 0 && asked(std::size_t(line.layer)) &&
            line.z < object.layers()[std::size_t(line.layer)]->print_z - 0.001)
            return false;
    return true;
}

// The routes of the islands of a layer.
std::vector<const Route *> routes_on(const Print &print, const Planner &planner, const std::size_t layer_index)
{
    std::vector<const Route *> result;
    for (const LayerRegion *region : print.objects().front()->layers()[layer_index]->regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                for (const ExtrusionEntity *line : island->entities)
                    if (const Route *route{planner.find(line)};
                        route != nullptr && std::find(result.begin(), result.end(), route) == result.end())
                        result.push_back(route);
    return result;
}

// The report of the object, whose walls with a route all take the same one; an empty one without any.
Report report_of(const Planner &planner, const PrintObject &object)
{
    return planner.reports().count(&object) == 0 ? Report{} : only_report(planner, &object);
}

// ---- The perimeters as they were generated ----

struct Lines
{
    std::vector<std::pair<Points, double>> paths; // and their widths
    double length{0.};
};

void collect(const ExtrusionEntity &entity, Lines &lines)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *member : collection->entities)
            collect(*member, lines);
        return;
    }
    for (const ExtrusionPath *path : paths_of(entity)) {
        lines.paths.emplace_back(path->polyline.points, path->width());
        lines.length += unscaled(path->length());
    }
}

Lines lines_of(const Layer &layer)
{
    Lines result;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            collect(*entity, result);
    return result;
}

// Every point of `a` lies on a line of `b` of the same width, within 0.03 mm: slices of several regions are put
// together and simplified again, which moves a line by up to 0.02 mm. A perimeter added through the part would
// be far from every line.
bool covered(const Lines &a, const Lines &b)
{
    Linesf segments;
    std::vector<double> widths;
    for (const auto &[points, width] : b.paths)
        for (std::size_t i = 1; i < points.size(); ++i) {
            segments.emplace_back(unscaled(points[i - 1]), unscaled(points[i]));
            widths.push_back(width);
        }
    const AABBTreeLines::LinesDistancer<Linef> distancer{std::move(segments)};
    for (const auto &[points, width] : a.paths)
        for (std::size_t i = 1; i < points.size(); ++i) {
            // The middle of each segment: a vertex may join two widths.
            const Vec2d middle{(unscaled(points[i - 1]) + unscaled(points[i])) / 2.};
            const auto [distance, index, nearest]{distancer.distance_from_lines_extra<false>(middle)};
            if (distance > 0.03 || std::abs(widths[index] - width) > 0.001) {
                return false;
            }
        }
    return true;
}

void check_same_perimeters(const Sliced &sliced, const Sliced &reference)
{
    const PrintObject &object{object_of(sliced)};
    REQUIRE(object.layers().size() == object_of(reference).layers().size());
    for (std::size_t i = 0; i < object.layers().size(); ++i) {
        INFO("layer " << i);
        const Lines of{lines_of(*object.layers()[i])}, expected{lines_of(*object_of(reference).layers()[i])};
        CHECK(of.length == Approx(expected.length).margin(0.05));
        CHECK(covered(of, expected));
        CHECK(covered(expected, of));
    }
}

} // namespace

// ---- STEP-48 ----

namespace {

// What choice_from() reads of a config with these values.
WallChoice choice_with(const Items &items)
{
    DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
    for (const auto &[key, value] : items)
        config.set_deserialize_strict(key, value);
    ChoiceConfig of;
    of.apply(config, true);
    return choice_from(of);
}

} // namespace

TEST_CASE("Routes choice: choice_from() reads each value", "[Routes][Choice]")
{
    const WallChoice defaults{choice_with({})};
    CHECK(defaults == WallChoice{});

    const WallChoice all{choice_with({{"continuous_route", "one_crossing"}, {"continuous_route_protection", "strict"},
        {"continuous_route_link_length", "7.5"}, {"continuous_route_overlap", "60%"},
        {"continuous_route_ramp_length", "4"}, {"continuous_route_crossing_taper", "40%"},
        {"continuous_route_steepness", "8"}, {"continuous_route_max_seam_move", "12.5"},
        {"continuous_route_max_step_move", "30"}, {"continuous_route_max_overhang", "90%"},
        {"continuous_route_join_at_infill", "1"}, {"continuous_route_thin_wall_order", "crossing"},
        {"continuous_route_min_joint_flow", "20%"}, {"hole_walls_order", "at_sparse_infill"}})};
    CHECK(all.route == ContinuousRoute::OneCrossing);
    CHECK(all.hole_walls == HoleWallsOrder::AtSparseInfill);
    CHECK(defaults.hole_walls == HoleWallsOrder::BeforeInfill);
    CHECK(all.join_at_infill);
    CHECK_FALSE(defaults.join_at_infill);
    CHECK(all.protection == RouteProtection::Strict);
    CHECK(all.link == Approx(7.5));
    CHECK(all.overlap_percent == Approx(60.));
    CHECK(all.ramp == Approx(4.));
    CHECK(all.taper_percent == Approx(40.));
    CHECK(all.steepness == Approx(8.));
    CHECK(all.limits.seam == Approx(12.5));
    CHECK(all.limits.hidden == Approx(30.));
    CHECK(all.max_overhang_percent == Approx(90.));
    CHECK(defaults.max_overhang_percent == Approx(75.));
    CHECK(all.thin_wall_order == RouteThinWallOrder::Crossing);
    CHECK(defaults.thin_wall_order == RouteThinWallOrder::HoleLast);
    CHECK(all.min_joint_flow_percent == Approx(20.));
    CHECK(defaults.min_joint_flow_percent == Approx(15.));
    // 0: no limit.
    CHECK(defaults.limits.seam == std::numeric_limits<double>::infinity());
    CHECK(defaults.limits.hidden == std::numeric_limits<double>::infinity());

    // Each of them alone makes a difference.
    for (const auto &[key, value] : Items{{"continuous_route", "half_height"}, {"continuous_route_protection", "strict"},
             {"continuous_route_link_length", "7.5"}, {"continuous_route_overlap", "60%"},
             {"continuous_route_ramp_length", "4"}, {"continuous_route_crossing_taper", "40%"},
             {"continuous_route_steepness", "8"}, {"continuous_route_max_seam_move", "12.5"},
             {"continuous_route_max_step_move", "30"}, {"continuous_route_max_overhang", "90%"},
             {"continuous_route_join_at_infill", "1"}, {"continuous_route_thin_wall_order", "crossing"},
             {"continuous_route_min_joint_flow", "20%"}, {"hole_walls_order", "at_sparse_infill"}}) {
        INFO(key);
        CHECK_FALSE(choice_with({{key, value}}) == defaults);
    }
}

TEST_CASE("Routes choice: choice_from() reads each fine tuning value", "[Routes][Choice][Tuning]")
{
    const Items changed{
        {"continuous_route_joint_lag", "0.7"},
        {"continuous_route_joint_lag_inner", "0.6"},
        {"continuous_route_joint_lag_hole", "0.35"},
        {"continuous_route_fade_lag", "1.2"},
        {"continuous_route_joint_extra_flow", "4%"},
        {"continuous_route_last_step_lag", "0.6"},
        {"continuous_route_last_step_bead_lag", "1.5"},
        {"continuous_route_last_step_extra_flow", "8%"},
        {"continuous_route_last_step_behind_extra_flow", "6%"},
        {"continuous_route_face_end_flow", "10%"},
        {"continuous_route_face_end_outside", "0.2"},
        {"continuous_route_face_end_retreat", "3"},
        {"continuous_route_thread_flow", "2%"},
        {"continuous_route_ramp_step", "0.3"},
        {"continuous_route_link_step", "0.25"},
        {"continuous_route_flat_after_ramp", "1.5"},
        {"continuous_route_late_step", "2"},
        {"continuous_route_max_overhang_length", "2.5"},
        {"continuous_route_join_reach", "2"},
        {"continuous_route_join_min_gain", "3"},
        {"continuous_route_seam_below_reach", "8"},
        {"continuous_route_crossing_extra_flow", "5%"},
        {"continuous_route_crossing_fade_lag", "1"},
        {"continuous_route_crossing_back_lag", "0.7"},
        {"continuous_route_crossing_descent", "15"},
    };
    const WallChoice all{choice_with(changed)};
    CHECK(all.tuning.joint_lag == Approx(0.7));
    CHECK(all.tuning.joint_lag_inner == Approx(0.6));
    CHECK(all.tuning.joint_lag_hole == Approx(0.35));
    CHECK(all.tuning.fade_lag == Approx(1.2));
    CHECK(all.tuning.joint_extra == Approx(4 / 100.));
    CHECK(all.tuning.last_step_lag == Approx(0.6));
    CHECK(all.tuning.last_step_bead_lag == Approx(1.5));
    CHECK(all.tuning.last_step_extra == Approx(8 / 100.));
    CHECK(all.tuning.last_step_behind_extra == Approx(6 / 100.));
    CHECK(all.tuning.face_end_flow == Approx(10 / 100.));
    CHECK(all.tuning.face_end_outside == Approx(0.2));
    CHECK(all.tuning.face_end_retreat == Approx(3));
    CHECK(all.tuning.thread_flow == Approx(2 / 100.));
    CHECK(all.tuning.ramp_step == Approx(0.3));
    CHECK(all.tuning.link_step == Approx(0.25));
    CHECK(all.tuning.flat_after_ramp == Approx(1.5));
    CHECK(all.tuning.late_step == Approx(2));
    CHECK(all.tuning.max_overhang_length == Approx(2.5));
    CHECK(all.tuning.join_reach == Approx(2));
    CHECK(all.tuning.join_min_gain == Approx(3));
    CHECK(all.tuning.seam_below_reach == Approx(8));
    CHECK(all.tuning.crossing_extra == Approx(5 / 100.));
    CHECK(all.tuning.crossing_fade_lag == Approx(1));
    CHECK(all.tuning.crossing_back_lag == Approx(0.7));
    CHECK(all.tuning.crossing_descent == Approx(15));
    CHECK_FALSE(all.tuning_outside_limits);
    const WallChoice defaults{choice_with({})};
    CHECK(defaults.tuning == Tuning{});
    CHECK_FALSE(defaults.tuning_outside_limits);
    // Each of them alone makes a difference.
    for (const auto &[key, value] : changed) {
        INFO(key);
        CHECK_FALSE(choice_with({{key, value}}) == defaults);
    }
}

// ---- STEP-49: height ranges ----

TEST_CASE("Routes choice: a height range turns a route on in its layers only", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        const auto ranged{sliced_with(base(generator, "off"), cylinder(), [](ModelObject &object) {
            add_range(object, 1., 3., {{"continuous_route", "half_height"}});
        })};
        const auto off{sliced_with(base(generator, "off"), cylinder())};
        const Planned planned{ranged->print};
        const PrintObject &object{object_of(*ranged)};
        const auto with_range{walls_by_layer(ranged->gcode)}, without{walls_by_layer(off->gcode)};

        std::size_t inside{0};
        for (std::size_t i = 1; i < object.layers().size(); ++i) {
            INFO(generator << ", layer " << i);
            const bool in{is_in(*object.layers()[i], 1., 3.)};
            inside += in;
            CHECK(routes_on(ranged->print, planned.planner, i).size() == (in ? 1 : 0));
            REQUIRE(with_range.count(int(i)) == 1);
            REQUIRE(without.count(int(i)) == 1);
            CHECK((with_range.at(int(i)) == without.at(int(i))) == !in);
        }
        CHECK(inside == 10);
        CHECK(report_of(planned.planner, object).routed_layers == inside);
        CHECK(report_of(planned.planner, object).normal.empty());
    }
}

TEST_CASE("Routes choice: a height range turns a route off in its layers only", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto ranged{sliced_with(base(generator, "half_height"), cylinder(), [](ModelObject &object) {
            add_range(object, 1., 3., {{"continuous_route", "off"}});
        })};
        const Planned planned{ranged->print};
        const PrintObject &object{object_of(*ranged)};
        const auto in_range = [&object](const std::size_t i) { return is_in(*object.layers()[i], 1., 3.); };
        CHECK(none_low(ranged->gcode, object, in_range));

        std::size_t inside{0}, first_above{0};
        for (std::size_t i = 1; i < object.layers().size(); ++i) {
            INFO("layer " << i);
            inside += in_range(i);
            if (!in_range(i) && in_range(i - 1))
                first_above = i;
            CHECK(routes_on(ranged->print, planned.planner, i).size() == (in_range(i) ? 0 : 1));
        }
        REQUIRE(first_above > 0);
        CHECK(routes_on(ranged->print, planned.planner, first_above).size() == 1);
        CHECK(report_of(planned.planner, object).normal.empty());
        CHECK(report_of(planned.planner, object).routed_layers == object.layers().size() - 1 - inside);
        for (const std::string &warning : route_warnings(ranged->print, planned.planner)) {
            INFO(warning);
            CHECK(warning.find("printed normally") == std::string::npos);
        }
    }
}

TEST_CASE("Routes choice: two height ranges have each their own route and numbers", "[Routes][Choice]")
{
    const Items lower{{"continuous_route", "half_height"}, {"continuous_route_link_length", "3"},
        {"continuous_route_ramp_length", "2"}};
    const Items upper{{"continuous_route", "half_loops"}, {"continuous_route_link_length", "4"},
        {"continuous_route_steepness", "8"}};
    for (const std::string &generator : generators) {
        const auto ranged{sliced_with(base(generator, "off"), cylinder(), [&](ModelObject &object) {
            add_range(object, 1., 2., lower);
            add_range(object, 2., 3., upper);
        })};
        // The same settings for the whole print.
        const auto as_lower{sliced_with(base(generator, "off", lower), cylinder())};
        const auto as_upper{sliced_with(base(generator, "off", upper), cylinder())};
        const auto off{sliced_with(base(generator, "off"), cylinder())};
        const PrintObject &object{object_of(*ranged)};
        const auto of_ranged{walls_by_layer(ranged->gcode)};
        for (std::size_t i = 1; i < object.layers().size(); ++i) {
            INFO(generator << ", layer " << i);
            const Sliced &expected{is_in(*object.layers()[i], 1., 2.) ? *as_lower :
                    is_in(*object.layers()[i], 2., 3.)               ? *as_upper :
                                                                       *off};
            CHECK(of_ranged.at(int(i)) == walls_by_layer(expected.gcode).at(int(i)));
        }
    }
}

// ---- STEP-49: modifiers ----

TEST_CASE("Routes choice: a modifier over the larger part of a wall decides for it", "[Routes][Choice]")
{
    // The outer line beyond x = c is acos(c / 10) / pi of the whole.
    const std::vector<std::pair<double, bool>> cases{
        {-11., true}, {10. * std::cos(0.3 * PI), false}, {10. * std::cos(0.7 * PI), true}};
    for (const std::string &generator : generators) {
        const auto plain{sliced_with(base(generator, "off"), cylinder(2.))};
        for (const auto &[from, wins] : cases) {
            INFO(generator << ", modifier from x = " << from);
            const auto modified{sliced_with(base(generator, "off"), cylinder(2.), [from = from](ModelObject &object) {
                add_modifier(object, from, {{"continuous_route", "half_height"}});
            })};
            check_same_perimeters(*modified, *plain);
            const Planned planned{modified->print};
            for (std::size_t i = 1; i < object_of(*modified).layers().size(); ++i) {
                INFO("layer " << i);
                CHECK(routes_on(modified->print, planned.planner, i).size() == (wins ? 1 : 0));
            }
        }
    }
}

TEST_CASE("Routes choice: a modifier over one of two islands changes that one only", "[Routes][Choice]")
{
    TriangleMesh mesh{make_cylinder(6., 2.)};
    TriangleMesh second{make_cylinder(6., 2.)};
    second.translate(20.f, 0.f, 0.f);
    mesh.merge(second);
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto modified{sliced_with(base(generator, "off"), mesh, [](ModelObject &object) {
            add_modifier(object, 0., {{"continuous_route", "half_loops"}});
        })};
        const Planned planned{modified->print};
        for (std::size_t i = 1; i < object_of(*modified).layers().size(); ++i) {
            INFO("layer " << i);
            const std::vector<const Route *> routes{routes_on(modified->print, planned.planner, i)};
            REQUIRE(routes.size() == 1);
            // The one on the right, the object being centred.
            CHECK(unscaled(routes.front()->members.back()->first_point()).x() > 0.);
        }
    }
}

TEST_CASE("Routes choice: a height range and a modifier choose the thin wall order", "[Routes][Choice][CrossingOrder]")
{
    const Items crossing{{"continuous_route_thin_wall_order", "crossing"}, {"continuous_route_min_joint_flow", "20%"}};
    // The settings the walls of a layer take.
    const auto choices_on = [](const PrintObject &object, const std::size_t layer_index) {
        std::vector<WallChoice> result;
        const Layer &layer{*object.layers()[layer_index]};
        for (const LayerRegion *region : layer.regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                    result.push_back(choice_of(layer, *region, *island));
        return result;
    };
    const auto is_crossing = [](const WallChoice &choice) {
        return choice.thin_wall_order == RouteThinWallOrder::Crossing && choice.min_joint_flow_percent == 20.;
    };
    const auto is_hole_last = [](const WallChoice &choice) {
        return choice.thin_wall_order == RouteThinWallOrder::HoleLast && choice.min_joint_flow_percent == 15.;
    };
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto ranged{sliced_with(base(generator, "half_height"), cylinder(), [&](ModelObject &object) {
            add_range(object, 1., 3., crossing);
        })};
        const PrintObject &object{object_of(*ranged)};
        std::size_t inside{0}, outside{0};
        for (std::size_t i = 0; i < object.layers().size(); ++i) {
            INFO("layer " << i);
            const std::vector<WallChoice> choices{choices_on(object, i)};
            REQUIRE(choices.size() == 1);
            if (is_in(*object.layers()[i], 1., 3.)) {
                ++inside;
                CHECK(is_crossing(choices.front()));
            } else {
                ++outside;
                CHECK(is_hole_last(choices.front()));
            }
        }
        CHECK(inside > 0);
        CHECK(outside > 0);

        // A modifier over the larger part of the wall decides for it, one over the smaller part does not.
        for (const auto &[from, wins] :
                 {std::pair{-11., true}, std::pair{10. * std::cos(0.3 * PI), false}, std::pair{10. * std::cos(0.7 * PI), true}}) {
            INFO("modifier from x = " << from);
            const auto modified{sliced_with(base(generator, "half_height"), cylinder(2.), [&, from = from](ModelObject &of) {
                add_modifier(of, from, crossing);
            })};
            for (std::size_t i = 1; i < object_of(*modified).layers().size(); ++i) {
                INFO("layer " << i);
                const std::vector<WallChoice> choices{choices_on(object_of(*modified), i)};
                REQUIRE(choices.size() == 1);
                CHECK((wins ? is_crossing(choices.front()) : is_hole_last(choices.front())));
            }
        }
    }
}

TEST_CASE("Routes choice: a height range and a modifier choose the hole walls", "[Routes][Choice][HoleWalls]")
{
    const Items waiting{{"hole_walls_order", "at_sparse_infill"}};
    const auto orders_on = [](const PrintObject &object, const std::size_t layer_index) {
        std::vector<HoleWallsOrder> result;
        const Layer &layer{*object.layers()[layer_index]};
        for (const LayerRegion *region : layer.regions())
            for (const ExtrusionEntity *entity : region->perimeters().entities)
                if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                    result.push_back(choice_of(layer, *region, *island).hole_walls);
        return result;
    };
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto ranged{sliced_with(base(generator, "off"), cylinder(), [&](ModelObject &object) {
            add_range(object, 1., 3., waiting);
        })};
        const PrintObject &object{object_of(*ranged)};
        std::size_t inside{0}, outside{0};
        for (std::size_t i = 0; i < object.layers().size(); ++i) {
            INFO("layer " << i);
            const std::vector<HoleWallsOrder> orders{orders_on(object, i)};
            REQUIRE(orders.size() == 1);
            const bool in{is_in(*object.layers()[i], 1., 3.)};
            (in ? inside : outside) += 1;
            CHECK(orders.front() == (in ? HoleWallsOrder::AtSparseInfill : HoleWallsOrder::BeforeInfill));
        }
        CHECK(inside > 0);
        CHECK(outside > 0);

        // A modifier over the larger part of the wall decides for it.
        for (const auto &[from, wins] : {std::pair{-11., true}, std::pair{10. * std::cos(0.3 * PI), false}}) {
            INFO("modifier from x = " << from);
            const auto modified{sliced_with(base(generator, "half_height"), cylinder(2.), [&, from = from](ModelObject &of) {
                add_modifier(of, from, waiting);
            })};
            for (std::size_t i = 1; i < object_of(*modified).layers().size(); ++i) {
                INFO("layer " << i);
                const std::vector<HoleWallsOrder> orders{orders_on(object_of(*modified), i)};
                REQUIRE(orders.size() == 1);
                CHECK(orders.front() == (wins ? HoleWallsOrder::AtSparseInfill : HoleWallsOrder::BeforeInfill));
            }
            // Its smaller part is not another continuous route: nothing is said of one.
            const Planned planned{modified->print};
            for (const auto &[object_key, reports] : planned.planner.reports())
                for (const auto &[route, report] : reports)
                    CHECK(report.covered_layers == 0);
        }
    }
}

TEST_CASE("Routes choice: an object, a part and a height range choose the seam on layers without infill",
    "[Routes][Choice][SeamBelow]")
{
    const Items below{{"continuous_route_seam_without_infill", "layer_below"}};
    // The choice the walls of each layer take.
    const auto choices_of = [](const Sliced &sliced) {
        std::vector<RouteSeamWithoutInfill> result;
        for (const Layer *layer : object_of(sliced).layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    if (const auto *island{dynamic_cast<const ExtrusionEntityCollection *>(entity)})
                        result.push_back(choice_of(*layer, *region, *island).seam_without_infill);
        return result;
    };
    for (const auto &[name, change] : std::vector<std::pair<std::string, Change>>{
             {"object", [&](ModelObject &object) { set_all(object.config, below); }},
             {"part", [&](ModelObject &object) { set_all(object.volumes.front()->config, below); }}}) {
        INFO(name);
        const auto sliced{sliced_with(base("classic", "half_height"), cylinder(2.), change)};
        const std::vector<RouteSeamWithoutInfill> choices{choices_of(*sliced)};
        REQUIRE(!choices.empty());
        CHECK(std::all_of(choices.begin(), choices.end(),
            [](const RouteSeamWithoutInfill of) { return of == RouteSeamWithoutInfill::LayerBelow; }));
    }

    const auto ranged{sliced_with(base("classic", "half_height"), cylinder(), [&](ModelObject &object) {
        add_range(object, 1., 3., below);
    })};
    const std::vector<RouteSeamWithoutInfill> choices{choices_of(*ranged)};
    const PrintObject &object{object_of(*ranged)};
    REQUIRE(choices.size() == object.layers().size());
    std::size_t inside{0};
    for (std::size_t i = 0; i < choices.size(); ++i) {
        INFO("layer " << i);
        const bool in{is_in(*object.layers()[i], 1., 3.)};
        inside += in;
        CHECK(choices[i] == (in ? RouteSeamWithoutInfill::LayerBelow : RouteSeamWithoutInfill::SeamSettings));
    }
    CHECK(inside == 10);
}

// ---- STEP-49: every line is printed once ----

TEST_CASE("Routes choice: a thin wall in a range with a route is printed once", "[Routes][Choice]")
{
    // A tube without the lids, which the slicing does not need: its two sides are closed contours.
    TriangleMesh tube{make_cylinder(10., 4.)};
    indexed_triangle_set inner{its_make_cylinder(8.3, 4.)};
    its_flip_triangles(inner);
    its_merge(tube.its, inner);
    for (const std::string &generator : generators) {
        INFO(generator);
        const Items items{base(generator, "off", {{"internal_seam_offset", "50%"}})};
        const auto ranged{sliced_with(items, tube, [](ModelObject &object) {
            add_range(object, 1., 3., {{"continuous_route", "half_loops"}});
        })};
        const auto off{sliced_with(items, tube)};
        check_same_plastic(ranged->gcode, off->gcode);
        const Planned planned{ranged->print};
        const PrintObject &object{object_of(*ranged)};
        for (std::size_t i = 1; i < object.layers().size(); ++i) {
            INFO("layer " << i);
            const std::vector<const Route *> routes{routes_on(ranged->print, planned.planner, i)};
            REQUIRE(routes.size() == (is_in(*object.layers()[i], 1., 3.) ? 1 : 0));
            if (!routes.empty())
                CHECK(std::count_if(routes.front()->members.begin(), routes.front()->members.end(),
                          [](const ExtrusionLoop *loop) { return loop->paths.front().role().is_external(); }) == 2);
        }
    }
}

TEST_CASE("Routes choice: Nearest without an offset holds the seam of a route of a range", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const Items items{base(generator, "off", {{"seam_position", "nearest"}, {"internal_seam_offset", "0"}})};
        const auto ranged{sliced_with(items, cylinder(), [](ModelObject &object) {
            add_range(object, 1., 3., {{"continuous_route", "half_height"}});
        })};
        const auto off{sliced_with(items, cylinder())};
        check_same_plastic(ranged->gcode, off->gcode);
        const Planned planned{ranged->print};
        CHECK(report_of(planned.planner, object_of(*ranged)).routed_layers == 10);
        std::optional<Vec2d> before;
        for (std::size_t i = 1; i < object_of(*ranged).layers().size(); ++i) {
            INFO("layer " << i);
            const std::vector<const Route *> routes{routes_on(ranged->print, planned.planner, i)};
            if (routes.size() != 1)
                continue;
            const Vec2d start{unscaled(routes.front()->path.front().path.front().point)};
            if (before)
                CHECK((start - *before).norm() < 1.);
            before = start;
        }
    }
}

TEST_CASE("Routes choice: combining in one range and a route in the other print every line once", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto with_ranges = [&generator](const Items &upper) {
            return sliced_with(base(generator, "off"), cylinder(), [&upper](ModelObject &object) {
                add_range(object, 1., 2., combined);
                add_range(object, 2., 3., upper);
            });
        };
        const auto ranged{with_ranges({{"continuous_route", "half_loops"}})};
        check_same_plastic(ranged->gcode, with_ranges({})->gcode);
        const Planned planned{ranged->print};
        CHECK(report_of(planned.planner, object_of(*ranged)).routed_layers == 5);
        CHECK(report_of(planned.planner, object_of(*ranged)).normal.empty());
    }
}

TEST_CASE("Routes choice: a range which combines is refused where a route is on everywhere", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto range = [](ModelObject &object) { add_range(object, 1., 2., combined); };
        const auto ranged{sliced_with(base(generator, "half_loops"), cylinder(), range)};
        const auto off{sliced_with(base(generator, "off"), cylinder(), range)};
        check_same_plastic(ranged->gcode, off->gcode);
        const Planned planned{ranged->print};
        const Report report{report_of(planned.planner, object_of(*ranged))};
        REQUIRE(report.normal.count(Reason::Combined) == 1);
        CHECK(report.normal.at(Reason::Combined).first == 5);
        CHECK(report.routed_layers == object_of(*ranged).layers().size() - 1 - 5);
    }
}

TEST_CASE("Routes choice: the values of a range are checked before slicing", "[Routes][Choice]")
{
    const auto error = [](const Items &items, const Items &of_range) {
        DynamicPrintConfig config{config_with(items)};
        Print print;
        Model model;
        Test::init_print({cylinder()}, print, model, config);
        add_range(*model.objects.front(), 1., 3., of_range);
        print.apply(model, config);
        return print.validate();
    };
    const Items flat{{"continuous_route", "off"}, {"nozzle_flat_diameter", "0.4"}};
    CHECK(error(flat, {}).empty());
    CHECK(Test::contains(error(flat, {{"continuous_route", "half_height"}}), "'Nozzle flat diameter'"));
    CHECK(error(flat, {{"continuous_route", "half_loops"}}).empty());
    CHECK(Test::contains(error(flat, {{"continuous_route", "half_loops"}, {"continuous_route_link_length", "0.5"}}),
        "'Continuous route: link length'"));
    // Without a route nothing is asked.
    CHECK(error(flat, {{"continuous_route_link_length", "0.5"}}).empty());
    const Items offset{{"continuous_route", "off"}, {"internal_seam_offset", "-5"}};
    CHECK(error(offset, {}).empty());
    CHECK(Test::contains(error(offset, {{"continuous_route", "half_loops"}}), "'Internal seam offset'"));
    // The flat of the extruder which prints the perimeters of the range.
    const Items two{{"continuous_route", "off"}, {"nozzle_diameter", "0.4,0.6"}, {"filament_diameter", "1.75,1.75"},
        {"temperature", "200,200"}, {"first_layer_temperature", "200,200"}, {"nozzle_flat_diameter", "1,0.6"}};
    CHECK(error(two, {{"continuous_route", "half_height"}}).empty());
    CHECK(error(two, {{"perimeter_extruder", "2"}}).empty());
    CHECK(Test::contains(error(two, {{"continuous_route", "half_height"}, {"perimeter_extruder", "2"}}),
        "'Nozzle flat diameter'"));
}

// ---- STEP-49: invalidation and projects ----

TEST_CASE("Routes choice: a changed value of a range costs a new export only", "[Routes][Choice]")
{
    const Items items{base("classic", "off")};
    const auto sliced{sliced_with(items, cylinder(), [](ModelObject &object) {
        add_range(object, 1., 3., {{"continuous_route", "half_loops"}, {"continuous_route_link_length", "5"}});
    })};
    REQUIRE(sliced->print.is_step_done(posPerimeters));
    REQUIRE(sliced->print.is_step_done(psGCodeExport));
    ModelObject &object{*sliced->model.objects.front()};
    object.layer_config_ranges[{1., 3.}].set_deserialize_strict("continuous_route_link_length", "4");
    sliced->print.apply(sliced->model, sliced->config);
    CHECK(sliced->print.is_step_done(posPerimeters));
    CHECK_FALSE(sliced->print.is_step_done(psGCodeExport));
}

TEST_CASE("Routes choice: a route added to a range is printed after apply()", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        INFO(generator);
        const auto sliced{sliced_with(base(generator, "off"), cylinder(), [](ModelObject &object) {
            add_range(object, 1., 3., {});
        })};
        ModelObject &object{*sliced->model.objects.front()};
        object.layer_config_ranges[{1., 3.}].set_deserialize_strict("continuous_route", "half_height");
        sliced->print.apply(sliced->model, sliced->config);
        const std::string changed{Test::gcode(sliced->print)};
        const auto fresh{sliced_with(base(generator, "off"), cylinder(), [](ModelObject &of_model) {
            add_range(of_model, 1., 3., {{"continuous_route", "half_height"}});
        })};
        CHECK(walls_by_layer(changed) == walls_by_layer(fresh->gcode));
        const Planned planned{sliced->print};
        CHECK(report_of(planned.planner, object_of(*sliced)).routed_layers == 10);
    }
}

TEST_CASE("Routes choice: range, object, part and modifier values are kept in a project", "[Routes][Choice]")
{
    DynamicPrintConfig config{config_with({})};
    Model model;
    Print print;
    Test::init_print({make_cube(10., 10., 4.)}, print, model, config);
    ModelObject &object{*model.objects.front()};
    set_all(object.config, {{"continuous_route", "half_height"}, {"continuous_route_link_length", "7"},
        {"continuous_route_small_loops", "u_turn"}, {"continuous_route_max_seam_move", "11"},
        {"continuous_route_max_step_move", "21"}, {"continuous_route_max_overhang", "61%"},
        {"continuous_route_join_at_infill", "1"}, {"hole_walls_order", "at_sparse_infill"}});
    add_range(object, 1., 2., {{"hole_walls_order", "before_infill"}, {"continuous_route", "half_loops"}, {"continuous_route_steepness", "8"},
        {"continuous_route_small_loops", "halves"}, {"continuous_route_max_seam_move", "12"},
            {"continuous_route_max_step_move", "22"}, {"continuous_route_max_overhang", "62%"},
            {"continuous_route_join_at_infill", "0"}});
    TriangleMesh part{make_cube(5., 5., 4.)};
    part.translate(12.f, 0.f, 0.f);
    set_all(object.add_volume(std::move(part), ModelVolumeType::MODEL_PART)->config,
        {{"continuous_route", "one_crossing"}, {"continuous_route_overlap", "60%"},
            {"continuous_route_small_loops", "crossing"}, {"continuous_route_max_seam_move", "13"},
            {"continuous_route_max_step_move", "23"}, {"continuous_route_max_overhang", "63%"},
            {"continuous_route_join_at_infill", "1"}, {"hole_walls_order", "at_sparse_infill"}});
    add_modifier(object, 0., {{"continuous_route", "off"}, {"continuous_route_protection", "strict"},
        {"continuous_route_ramp_length", "4"}, {"continuous_route_crossing_taper", "40%"},
        {"continuous_route_small_loops", "crossing_half"}, {"continuous_route_max_seam_move", "14"},
        {"continuous_route_max_step_move", "24"}, {"continuous_route_max_overhang", "64%"},
        {"continuous_route_join_at_infill", "0"}, {"hole_walls_order", "before_infill"}});

    const boost::filesystem::path file{
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("routes-%%%%-%%%%.3mf")};
    REQUIRE(store_3mf(file.string().c_str(), &model, &config, false));
    DynamicPrintConfig loaded_config;
    Model loaded;
    ConfigSubstitutionContext context{ForwardCompatibilitySubstitutionRule::Disable};
    boost::optional<Semver> version;
    const bool ok{load_3mf(file.string().c_str(), loaded_config, context, &loaded, false, version)};
    boost::filesystem::remove(file);
    REQUIRE(ok);

    REQUIRE(loaded.objects.size() == 1);
    const ModelObject &back{*loaded.objects.front()};
    const auto check = [](const ModelConfig &of, const Items &items) {
        for (const auto &[key, value] : items) {
            INFO(key);
            REQUIRE(of.has(key));
            CHECK(of.opt_serialize(key) == value);
        }
    };
    check(back.config, {{"continuous_route", "half_height"}, {"continuous_route_link_length", "7"},
        {"continuous_route_small_loops", "u_turn"}, {"continuous_route_max_seam_move", "11"},
        {"continuous_route_max_step_move", "21"}, {"continuous_route_max_overhang", "61%"},
        {"continuous_route_join_at_infill", "1"}, {"hole_walls_order", "at_sparse_infill"}});
    REQUIRE(back.layer_config_ranges.size() == 1);
    check(back.layer_config_ranges.begin()->second,
        {{"hole_walls_order", "before_infill"}, {"continuous_route", "half_loops"}, {"continuous_route_steepness", "8"},
            {"continuous_route_small_loops", "halves"}, {"continuous_route_max_seam_move", "12"},
            {"continuous_route_max_step_move", "22"}, {"continuous_route_max_overhang", "62%"},
            {"continuous_route_join_at_infill", "0"}});
    REQUIRE(back.volumes.size() == 3);
    check(back.volumes[1]->config, {{"continuous_route", "one_crossing"}, {"continuous_route_overlap", "60%"},
        {"continuous_route_small_loops", "crossing"}, {"continuous_route_max_seam_move", "13"},
            {"continuous_route_max_step_move", "23"}, {"continuous_route_max_overhang", "63%"},
            {"continuous_route_join_at_infill", "1"}, {"hole_walls_order", "at_sparse_infill"}});
    check(back.volumes[2]->config, {{"continuous_route", "off"}, {"continuous_route_protection", "strict"},
        {"continuous_route_ramp_length", "4"}, {"continuous_route_crossing_taper", "40%"},
        {"continuous_route_small_loops", "crossing_half"}, {"continuous_route_max_seam_move", "14"},
        {"continuous_route_max_step_move", "24"}, {"continuous_route_max_overhang", "64%"},
        {"continuous_route_join_at_infill", "0"}, {"hole_walls_order", "before_infill"}});
}

// ---- STEP-50: a warning for each route ----

TEST_CASE("Routes choice: each route of an object has its own warning", "[Routes][Choice]")
{
    const auto with_route = [](const std::string &route) {
        Items items{{"continuous_route", route}};
        items.insert(items.end(), combined.begin(), combined.end());
        return items;
    };
    const auto sliced{sliced_with(base("classic", "off"), cylinder(), [&](ModelObject &object) {
        add_range(object, 1., 2., with_route("half_loops"));
        add_range(object, 2., 3., with_route("half_height"));
    })};
    const Planned planned{sliced->print};
    const std::vector<std::string> warnings{route_warnings(sliced->print, planned.planner)};
    REQUIRE(warnings.size() == 2);
    CHECK(Test::contains(warnings[0], "(Half loops)\n"));
    CHECK(Test::contains(warnings[0], "on 5 layer(s), first at height 1.2 mm"));
    CHECK(Test::contains(warnings[1], "(Half height)\n"));
    CHECK(Test::contains(warnings[1], "on 5 layer(s), first at height 2.2 mm"));
}

TEST_CASE("Routes choice: the route is named in a warning only where an object has several", "[Routes][Choice]")
{
    Report report;
    report.normal[Reason::Combined] = {5, 1.2};
    const std::vector<std::pair<ContinuousRoute, std::string>> routes{{ContinuousRoute::HalfLoops, "Half loops"},
        {ContinuousRoute::OneCrossing, "One crossing"}, {ContinuousRoute::HalfHeight, "Half height"},
        {ContinuousRoute::HalfHeightHalfLoops, "Half height + half loops"}};
    for (const auto &[route, name] : routes) {
        INFO(name);
        WarningSettings settings{route};
        const std::string alone{warning_text("A", report, settings)};
        CHECK(alone.rfind("Object name: A\n", 0) == 0);
        settings.name_route = true;
        CHECK(warning_text("A", report, settings) == "Object name: A (" + name + ")" + alone.substr(alone.find('\n')));
    }
}

TEST_CASE("Routes choice: a route which covers the smaller part of a wall is named", "[Routes][Choice]")
{
    const std::string covered{"covers only the smaller part of a wall"};
    const double from{10. * std::cos(0.3 * PI)};
    for (const std::string &generator : generators) {
        for (const auto &[whole, part] : Items{{"off", "half_height"}, {"half_height", "off"}}) {
            INFO(generator << ", " << whole << ", the modifier " << part);
            const auto sliced{sliced_with(base(generator, whole), cylinder(2.), [&, part = part](ModelObject &object) {
                add_modifier(object, from, {{"continuous_route", part}});
            })};
            const Planned planned{sliced->print};
            const std::vector<std::string> warnings{route_warnings(sliced->print, planned.planner)};
            REQUIRE(warnings.size() == 1);
            INFO(warnings.front());
            CHECK(Test::contains(warnings.front(), "On 9 layer(s), first at height 0.4 mm, a modifier or a part "
                                                   "with another continuous route " + covered));
            CHECK(Test::contains(warnings.front(), "A route is printed on 9 layer(s).") == (whole == "half_height"));
        }
        // Over all of a wall, and over another wall: nothing to say.
        const auto over_all{sliced_with(base(generator, "off"), cylinder(2.), [](ModelObject &object) {
            add_modifier(object, -11., {{"continuous_route", "half_height"}});
        })};
        TriangleMesh two{make_cylinder(6., 2.)};
        TriangleMesh second{make_cylinder(6., 2.)};
        second.translate(20.f, 0.f, 0.f);
        two.merge(second);
        const auto over_one{sliced_with(base(generator, "off"), two, [](ModelObject &object) {
            add_modifier(object, 0., {{"continuous_route", "half_loops"}});
        })};
        for (const Sliced *sliced : {over_all.get(), over_one.get()}) {
            const Planned planned{sliced->print};
            for (const std::string &warning : route_warnings(sliced->print, planned.planner)) {
                INFO(warning);
                CHECK_FALSE(Test::contains(warning, covered));
            }
        }
    }
}

// ---- STEP-51: small loops ----

namespace {

// The wall of the test shape with fins on its long side at x = `fins`, their heads up to y = `top`.
TriangleMesh fin_shape(std::vector<double> fins, const double top)
{
    const double w{7.225}, h{8.225};
    ExPolygon shape;
    const auto add = [&shape](const double x, const double y) {
        shape.contour.points.emplace_back(Point::new_scale(x, y));
    };
    add(-w, -h);
    add(w, -h);
    add(w, 0.225);
    std::sort(fins.rbegin(), fins.rend());
    for (const double x : fins) {
        add(x + 1., 0.225);
        add(x + 1., 1.125);
        add(x + 2., 1.125);
        add(x + 2., top);
        add(x - 2., top);
        add(x - 2., 1.125);
        add(x - 1., 1.125);
        add(x - 1., 0.225);
    }
    add(-w, 0.225);
    indexed_triangle_set its;
    for (const double z : {0., 2.}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(shape, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(shape.contour, 0., 2.));
    its_merge_vertices(its);
    return TriangleMesh{its};
}

// The heads at which each generator gives a closed small loop.
double top_of(const std::string &generator) { return generator == "classic" ? 3.5 : 3.145; }

// Where the heads begin, measured from the middle of the object.
double head_of(const double top) { return 1.125 - (top - 8.225) / 2.; }

// One unbroken extrusion of perimeters.
struct WallRun
{
    double low, high;  // mm, z of the nozzle against that of the layer
    double height;     // of the line
    double length{0.};
    bool in_head{true};
    bool right{false}; // of the middle of the object
    bool external{false};
};

std::map<int, std::vector<WallRun>> wall_runs(const Sliced &sliced, const double top)
{
    const Point shift{object_of(sliced).instances().front().shift};
    std::map<int, std::vector<WallRun>> result;
    double layer_z{0.}, height{0.};
    bool open{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(sliced.gcode)) {
        if (line.text.rfind(";Z:", 0) == 0)
            layer_z = std::stod(line.text.substr(3));
        else if (line.text.rfind(";HEIGHT:", 0) == 0)
            height = std::stod(line.text.substr(8));
        if (is_wall(line)) {
            std::vector<WallRun> &runs{result[line.layer]};
            if (!open)
                runs.push_back({line.z - layer_z, line.z - layer_z, height});
            open = true;
            WallRun &run{runs.back()};
            run.low = std::min(run.low, line.z - layer_z);
            run.high = std::max(run.high, line.z - layer_z);
            run.length += std::hypot(line.x - before.x, line.y - before.y);
            for (const GcodeLine *end : std::initializer_list<const GcodeLine *>{&before, &line})
                run.in_head = run.in_head && end->y - unscaled(shift.y()) > head_of(top);
            run.right = line.x > unscaled(shift.x());
            run.external = run.external || line.type == "External perimeter";
        } else if (line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction ||
                   line.kind == MoveKind::Extrusion) {
            open = false;
        }
        before = line;
    }
    return result;
}

// The places in `runs` of the small loops of the heads on one side; `side`: nothing for both. The short open
// line which Arachne puts beside such a loop is not one.
std::vector<std::size_t> small_loops_in(const std::vector<WallRun> &runs, const std::optional<bool> right = {})
{
    std::vector<std::size_t> result;
    for (std::size_t i = 0; i < runs.size(); ++i)
        if (runs[i].in_head && !runs[i].external && runs[i].length > 2. && (!right || runs[i].right == *right))
            result.push_back(i);
    return result;
}

std::pair<std::size_t, std::size_t> external_runs(const std::vector<WallRun> &runs)
{
    std::pair<std::size_t, std::size_t> result{runs.size(), 0};
    for (std::size_t i = 0; i < runs.size(); ++i)
        if (runs[i].external) {
            result.first = std::min(result.first, i);
            result.second = std::max(result.second, i);
        }
    return result;
}

void check_once(const std::vector<WallRun> &runs, const std::vector<std::size_t> &loops, const double layer_height)
{
    REQUIRE(loops.size() == 1);
    const WallRun &loop{runs[loops.front()]};
    CHECK(loop.low > -0.001);
    CHECK(loop.height == Approx(layer_height));
    CHECK(loops.front() > external_runs(runs).second);
}

void check_in_halves(const std::vector<WallRun> &runs, const std::vector<std::size_t> &loops, const double layer_height)
{
    REQUIRE(loops.size() == 2);
    const WallRun &lower{runs[loops.front()]}, &upper{runs[loops.back()]};
    CHECK(lower.high < -0.001);
    CHECK(upper.low > -0.001);
    CHECK(lower.height == Approx(layer_height / 2.));
    CHECK(upper.height == Approx(layer_height / 2.));
    CHECK(loops.front() < external_runs(runs).first);
    CHECK(loops.back() > external_runs(runs).second);
}

} // namespace

TEST_CASE("Routes choice: the head of a fin holds a small loop", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        const auto sliced{sliced_with(base(generator, "off"), fin_shape({0.}, top))};
        const PrintObject &object{object_of(*sliced)};
        for (std::size_t i = 1; i < object.layers().size(); ++i) {
            INFO(generator << ", layer " << i);
            std::size_t loops{0};
            for (const LayerRegion *region : object.layers()[i]->regions())
                for (const ExtrusionEntity *entity : region->perimeters().entities)
                    for (const ExtrusionEntity *line : *static_cast<const ExtrusionEntityCollection *>(entity)) {
                        const std::vector<const ExtrusionPath *> paths{paths_of(*line)};
                        const bool in_head{std::all_of(paths.begin(), paths.end(), [top](const ExtrusionPath *path) {
                            return std::all_of(path->polyline.points.begin(), path->polyline.points.end(),
                                [top](const Point &point) { return unscaled(point.y()) > head_of(top); });
                        })};
                        loops += in_head && is_filler(*line);
                    }
            CHECK(loops == 1);
        }
    }
}

TEST_CASE("Routes choice: a small loop is printed once or in halves as set", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        for (const std::string how : {"after", "halves"}) {
            const auto sliced{sliced_with(base(generator, "half_height", {{"continuous_route_small_loops", how}}),
                fin_shape({0.}, top))};
            const auto layers{object_of(*sliced).layers()};
            const std::map<int, std::vector<WallRun>> runs{wall_runs(*sliced, top)};
            for (std::size_t i = 1; i < layers.size(); ++i) {
                INFO(generator << ", " << how << ", layer " << i);
                const std::vector<WallRun> &of_layer{runs.at(int(i))};
                if (how == "after")
                    check_once(of_layer, small_loops_in(of_layer), layers[i]->height);
                else
                    check_in_halves(of_layer, small_loops_in(of_layer), layers[i]->height);
            }
        }
    }
}

TEST_CASE("Routes choice: a modifier over one of two fins changes its small loop only", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        const auto sliced{sliced_with(base(generator, "half_height"), fin_shape({-3.5, 3.5}, top),
            [](ModelObject &object) {
                add_modifier(object, 1.3, {{"continuous_route_small_loops", "halves"}});
            })};
        const auto layers{object_of(*sliced).layers()};
        const std::map<int, std::vector<WallRun>> runs{wall_runs(*sliced, top)};
        for (std::size_t i = 1; i < layers.size(); ++i) {
            INFO(generator << ", layer " << i);
            const std::vector<WallRun> &of_layer{runs.at(int(i))};
            check_once(of_layer, small_loops_in(of_layer, false), layers[i]->height);
            check_in_halves(of_layer, small_loops_in(of_layer, true), layers[i]->height);
        }
    }
}

// ---- STEP-54, STEP-55: small loops which a path takes along ----

namespace {

const std::vector<std::string> joining{"u_turn", "crossing", "crossing_half"};

// The closed loops with no room inside them on a layer.
std::vector<const ExtrusionLoop *> fillers_of(const Layer &layer)
{
    std::vector<const ExtrusionLoop *> result;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters().entities)
            for (const ExtrusionEntity *line : *static_cast<const ExtrusionEntityCollection *>(entity))
                if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(line)};
                    loop != nullptr && !loop->role().is_external() && is_filler(*line))
                    result.push_back(loop);
    return result;
}

// One wall move of the G-code.
struct WallMove
{
    Vec2d from, to;   // in the object
    double low, high; // z of its ends against that of the layer
    double e, f;
    std::size_t run;  // counted over the unbroken extrusions of the print
    bool external;
};

std::map<int, std::vector<WallMove>> moves_of(const Sliced &sliced)
{
    const Vec2d shift{unscaled(object_of(sliced).instances().front().shift)};
    std::map<int, std::vector<WallMove>> result;
    double layer_z{0.};
    std::size_t run{0};
    bool open{false};
    GcodeLine before;
    for (const GcodeLine &line : parse(sliced.gcode)) {
        if (line.text.rfind(";Z:", 0) == 0)
            layer_z = std::stod(line.text.substr(3));
        if (is_wall(line)) {
            run += !open;
            open = true;
            result[line.layer].push_back({Vec2d{before.x, before.y} - shift, Vec2d{line.x, line.y} - shift,
                std::min(before.z, line.z) - layer_z, std::max(before.z, line.z) - layer_z, line.e, line.f, run,
                line.type == "External perimeter"});
        } else if (line.kind == MoveKind::Travel || line.kind == MoveKind::Retraction ||
                   line.kind == MoveKind::Extrusion) {
            open = false;
        }
        before = line;
    }
    return result;
}

// How a small loop is printed on its layer.
struct LoopPrint
{
    double lower{0.}, upper{0.};   // mm of it below the layer and at its height
    double fastest{0.};            // mm/s
    std::set<std::size_t> runs;
    bool in_path{true};            // every piece in an unbroken extrusion with an external line
    bool around_external{true};    // below the layer before every external move, at its height after them
};

LoopPrint printed_as(const std::vector<WallMove> &moves, const ExtrusionLoop &loop)
{
    std::size_t first{moves.size()}, last{0};
    std::set<std::size_t> paths;
    for (std::size_t i = 0; i < moves.size(); ++i)
        if (moves[i].external) {
            first = std::min(first, i);
            last = i;
            paths.insert(moves[i].run);
        }
    const AABBTreeLines::LinesDistancer<Linef> line{to_unscaled_linesf({ExPolygon{loop.polygon()}})};
    LoopPrint result;
    for (std::size_t i = 0; i < moves.size(); ++i) {
        const WallMove &move{moves[i]};
        const auto off = [&line](const Vec2d &point) { return line.distance_from_lines<false>(point) > 0.01; };
        if (move.external || off(move.from) || off(move.to) || off(Vec2d{(move.from + move.to) / 2.}))
            continue;
        const bool lower{move.high < -0.001};
        (lower ? result.lower : result.upper) += (move.to - move.from).norm();
        result.fastest = std::max(result.fastest, move.f / 60.);
        result.runs.insert(move.run);
        result.in_path = result.in_path && paths.count(move.run) != 0;
        result.around_external = result.around_external && (lower ? i < first : i > last);
    }
    return result;
}

std::string warnings_of(const Sliced &sliced)
{
    const Planned planned{sliced.print};
    std::string result;
    for (const std::string &warning : route_warnings(sliced.print, planned.planner))
        result += warning + "\n";
    return result;
}

// A joined loop is there but for the piece of about one line spacing between the two steps.
void check_length(const double length, const ExtrusionLoop &loop)
{
    CHECK(length < unscaled(loop.length()) - 0.25);
    CHECK(length > unscaled(loop.length()) - 0.7);
}

// Nothing stands at the height of the layer before the last move below it, but for the path which that move is of.
void check_nothing_high_before_low(const std::vector<WallMove> &moves)
{
    std::size_t last_low{0};
    for (std::size_t i = 0; i < moves.size(); ++i)
        if (moves[i].low < -0.001)
            last_low = i;
    std::size_t wrong{0};
    for (std::size_t i = 0; i < last_low; ++i)
        wrong += moves[i].low > -0.001 && moves[i].run != moves[last_low].run;
    CHECK(wrong == 0);
}

} // namespace

TEST_CASE("Routes choice: a small loop is taken along by the path beside it", "[Routes][Choice][Join]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        for (const std::string route : {"half_height", "half_height_half_loops", "half_loops", "one_crossing"}) {
            const bool halves{route.rfind("half_height", 0) == 0};
            const auto after{sliced_with(base(generator, route), fin_shape({0.}, top))};
            const std::map<int, double> expected{filament_by_layer(after->gcode)};
            for (const std::string &how : joining) {
                const auto sliced{sliced_with(base(generator, route, {{"continuous_route_small_loops", how}}),
                    fin_shape({0.}, top))};
                const Planned planned{sliced->print};
                const auto layers{object_of(*sliced).layers()};
                const auto moves{moves_of(*sliced)};
                const auto filament{filament_by_layer(sliced->gcode)};
                const std::string said{warnings_of(*sliced)};
                INFO(generator << ", " << route << ", " << how << "\n" << said);
                const Report &report{only_report(planned.planner, &object_of(*sliced))};
                // With the half loops lowered, the steps of the path take all of this short head: the loop is
                // printed once after it, and that is said.
                if (generator == "classic" && route == "half_height_half_loops") {
                    CHECK(report.joined_loops == 0);
                    CHECK(report.unjoined.at(LoopIssue::StepInTheWay).loops == layers.size() - 1);
                    CHECK(Test::contains(said, "could not be joined and are printed once, after the wall: a change"));
                    CHECK(body_of(sliced->gcode) == body_of(after->gcode)); // the first line has the time
                    continue;
                }
                CHECK(report.joined_loops == layers.size() - 1);
                CHECK(report.unjoined.empty());
                CHECK_FALSE(Test::contains(said, "could not be joined"));
                for (std::size_t i = 1; i < layers.size(); ++i) {
                    INFO("layer " << i);
                    const std::vector<const ExtrusionLoop *> loops{fillers_of(*layers[i])};
                    REQUIRE(loops.size() == 1);
                    const Route *path{planned.planner.find(loops.front())};
                    CHECK(path != nullptr);
                    if (path == nullptr)
                        continue;
                    CHECK(path->joined == loops);
                    CHECK(std::count(path->members.begin(), path->members.end(), loops.front()) == 0);
                    const LoopPrint printed{printed_as(moves.at(int(i)), *loops.front())};
                    CHECK(printed.in_path);
                    CHECK(printed.runs.size() == 1);
                    check_length(printed.upper, *loops.front());
                    if (halves)
                        check_length(printed.lower, *loops.front());
                    else
                        CHECK(printed.lower == 0.);
                    if (route == "half_height")
                        CHECK(printed.around_external);
                    check_nothing_high_before_low(moves.at(int(i)));
                    // A pick-up lacks up to 0.45 of a line spacing for each time it is passed.
                    CHECK(filament.at(int(i)) <= expected.at(int(i)) * 1.0005);
                    CHECK(filament.at(int(i)) >= expected.at(int(i)) * 0.995);
                }
            }
        }
    }
}

TEST_CASE("Routes choice: height ranges print a small loop each in their own way", "[Routes][Choice][Join]")
{
    struct Way
    {
        Items items;
        bool joined, lower;
    };
    const auto small = [](const std::string &how) {
        return Items{{"continuous_route", "half_height"}, {"continuous_route_small_loops", how}};
    };
    // One layer of 0.2 mm each, from the second layer on.
    const std::vector<Way> ways{{{{"continuous_route", "off"}}, false, false}, {small("u_turn"), true, true},
        {small("crossing"), true, true}, {small("crossing_half"), true, true}, {small("halves"), false, true},
        {small("after"), false, false}};
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        const auto off{sliced_with(base(generator, "off"), fin_shape({0.}, top))};
        const auto sliced{sliced_with(base(generator, "off"), fin_shape({0.}, top), [&](ModelObject &object) {
            for (std::size_t i = 0; i < ways.size(); ++i)
                add_range(object, 0.2 * (i + 1), 0.2 * (i + 2), ways[i].items);
        })};
        const Planned planned{sliced->print};
        const auto layers{object_of(*sliced).layers()};
        REQUIRE(layers.size() == 10);
        const auto moves{moves_of(*sliced)}, normal{moves_of(*off)};
        for (std::size_t i = 1; i <= ways.size(); ++i) {
            const Way &way{ways[i - 1]};
            INFO(generator << ", layer " << i << ", " << way.items.back().second);
            const std::vector<const ExtrusionLoop *> loops{fillers_of(*layers[i])};
            REQUIRE(loops.size() == 1);
            const LoopPrint printed{printed_as(moves.at(int(i)), *loops.front())};
            CHECK((planned.planner.find(loops.front()) != nullptr) == way.joined);
            CHECK(printed.in_path == way.joined);
            CHECK((printed.lower > 0.) == way.lower);
            CHECK(printed.upper > 0.);
            if (i == 1)
                CHECK(moves.at(1).size() == normal.at(1).size());
            else
                CHECK(printed.around_external);
        }
    }
}

TEST_CASE("Routes choice: a slow small perimeter speed does not slow the path which takes a small loop along",
          "[Routes][Choice][Join]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        for (const std::string &how : joining) {
            const auto sliced{sliced_with(base(generator, "half_height",
                {{"continuous_route_small_loops", how}, {"small_perimeter_speed", "5"}}), fin_shape({0.}, top))};
            const Planned planned{sliced->print};
            const auto moves{moves_of(*sliced)};
            for (std::size_t i = 1; i < object_of(*sliced).layers().size(); ++i) {
                INFO(generator << ", " << how << ", layer " << i);
                const Route *route{route_of(sliced->print, planned.planner, i)};
                REQUIRE(route != nullptr);
                REQUIRE(route->joined.size() == 1);
                std::set<double> bends;
                for (const Limit &limit : route->limits)
                    if (limit.pickup && std::isfinite(limit.bend))
                        bends.insert(limit.bend);
                CHECK(bends.size() == 1);
                double fastest{0.};
                for (const WallMove &move : moves.at(int(i)))
                    fastest = std::max(fastest, move.f / 60.);
                // The path has the speeds of its own lines, the small loop its own.
                CHECK(fastest >= 30.);
                CHECK(printed_as(moves.at(int(i)), *route->joined.front()).fastest == Approx(5.));
            }
        }
    }
}

// Review 030, finding 3: the section of a step is that of both lines, its attributes those of the small loop.
TEST_CASE("Routes choice: the steps to a small loop respect the volumetric limits", "[Routes][Choice][Join]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        for (const std::string key : {"max_volumetric_speed", "filament_max_volumetric_speed"})
            for (const std::string &how : joining) {
                INFO(generator << ", " << key << ", " << how);
                // The bends slow nothing at this acceleration.
                const auto sliced{sliced_with(base(generator, "half_loops", {{"continuous_route_small_loops", how},
                    {"external_perimeter_acceleration", "1000000"}, {"machine_limits_usage", "ignore"},
                    {key, "1.5"}}), fin_shape({0.}, top))};
                const Planned planned{sliced->print};
                CHECK(only_report(planned.planner, &object_of(*sliced)).joined_loops > 0);
                double most{0.};
                for (std::size_t i = 1; i < object_of(*sliced).layers().size(); ++i) {
                    const Route *route{route_of(sliced->print, planned.planner, i)};
                    REQUIRE(route != nullptr);
                    most = std::max(most, route->max_mm3_per_mm);
                }
                const double diameter{sliced->config.option<ConfigOptionFloats>("filament_diameter")->get_at(0)};
                double rate{0.};
                for (const auto &[layer, moves] : moves_of(*sliced))
                    if (layer > 0)
                        for (const WallMove &move : moves)
                            // The E of a short move is rounded.
                            if (const double length{(move.to - move.from).norm()}; length > 0.1)
                                rate = std::max(rate, (move.e - 0.00001) * PI * diameter * diameter / 4. / length *
                                    move.f / 60.);
                CHECK(rate <= 1.5 * 1.005);
                CHECK(rate > 1.4);
                CHECK(most > 0.);
            }
    }
}

TEST_CASE("Routes choice: a small loop between two paths is joined to neither", "[Routes][Choice][Join]")
{
    // A ring with its hole a little out of the middle: three lines from each side, and between them a small loop
    // where it is thick.
    ExPolygon ring;
    ring.holes.emplace_back();
    for (int i = 0; i < 180; ++i) {
        const double angle{2. * PI * i / 180};
        ring.contour.points.emplace_back(Point::new_scale(10. * std::cos(angle), 10. * std::sin(angle)));
        ring.holes.front().points.emplace_back(
            Point::new_scale(0.28 + 7.03 * std::cos(-angle), 7.03 * std::sin(-angle)));
    }
    indexed_triangle_set its;
    for (const double z : {0., 1.}) {
        const std::vector<Vec3d> vertices{triangulate_expolygon_3d(ring, z, z > 0. ? NORMALS_UP : NORMALS_DOWN)};
        for (std::size_t i = 0; i + 2 < vertices.size(); i += 3) {
            const int first{int(its.vertices.size())};
            for (std::size_t k = 0; k < 3; ++k)
                its.vertices.emplace_back(vertices[i + k].cast<float>());
            its.indices.emplace_back(first, first + 1, first + 2);
        }
    }
    its_merge(its, wall_strip(ring.contour, 0., 1.));
    its_merge(its, wall_strip(ring.holes.front(), 0., 1.));
    its_merge_vertices(its);
    for (const std::string &how : joining) {
        INFO(how);
        const auto sliced{sliced_with(base("classic", "half_loops",
            {{"continuous_route_small_loops", how}, {"perimeters", "4"}, {"gap_fill_enabled", "0"}}),
            TriangleMesh{its})};
        const Planned planned{sliced->print};
        const auto layers{object_of(*sliced).layers()};
        const auto moves{moves_of(*sliced)};
        std::size_t seen{0};
        for (std::size_t i = 1; i < layers.size(); ++i) {
            INFO("layer " << i);
            CHECK(routes_on(sliced->print, planned.planner, i).size() == 2);
            for (const ExtrusionLoop *loop : fillers_of(*layers[i])) {
                ++seen;
                CHECK(planned.planner.find(loop) == nullptr);
                const LoopPrint printed{printed_as(moves.at(int(i)), *loop)};
                CHECK(printed.upper == Approx(unscaled(loop->length())).margin(0.5));
                CHECK_FALSE(printed.in_path);
            }
        }
        CHECK(seen >= layers.size() - 1);
        const Report &report{only_report(planned.planner, &object_of(*sliced))};
        REQUIRE(report.unjoined.count(LoopIssue::NotBeside) == 1);
        CHECK(report.unjoined.at(LoopIssue::NotBeside).loops == seen);
        CHECK(report.unjoined.at(LoopIssue::NotBeside).layers == layers.size() - 1);
        CHECK(Test::contains(warnings_of(*sliced), "could not be joined and are printed as usual: no "
                                                   "inner line of a path is beside them, or two paths are."));
    }
}

TEST_CASE("Routes choice: every reason for which a small loop is not joined is named", "[Routes][Choice][Join]")
{
    const std::vector<std::pair<LoopIssue, std::string>> issues{
        {LoopIssue::NotBeside, "no inner line of a path is beside them, or two paths are"},
        {LoopIssue::NoStraightPiece, "they have no straight piece of about 0.6 mm beside the line of the path"},
        {LoopIssue::StepInTheWay, "a change of perimeter of the path or another small loop is in the way"},
        {LoopIssue::Overhang,
            "they are on a bridge, or outside the layer below"}};
    const std::string room{"Another seam position or a shorter 'Continuous route: link length' can make room."};
    for (const auto &[issue, text] : issues) {
        INFO(text);
        Report report;
        report.routed_layers = 9;
        CHECK(warning_text("A", report, {ContinuousRoute::HalfHeight}).empty());
        report.unjoined[issue] = {3, 1.4, 5};
        const std::string lowered{warning_text("A", report, {ContinuousRoute::HalfHeight})};
        INFO(lowered);
        CHECK(Test::contains(lowered, "On 3 layer(s), first at height 1.4 mm, 5 small loop(s) could not be joined and "
                                      "are printed once, after the wall: " + text + "."));
        CHECK(Test::contains(lowered, room) == (issue == LoopIssue::StepInTheWay));
        CHECK(Test::contains(warning_text("A", report, {ContinuousRoute::OneCrossing}),
            "5 small loop(s) could not be joined and are printed as usual: " + text + "."));
    }
}

TEST_CASE("Routes choice: without a Half height a small loop in halves is printed as usual", "[Routes][Choice]")
{
    for (const std::string &generator : generators) {
        const double top{top_of(generator)};
        const auto with_value = [&](const std::string &how) {
            return sliced_with(base(generator, "half_loops", {{"continuous_route_small_loops", how}}),
                fin_shape({0.}, top));
        };
        const auto halves{with_value("halves")};
        CHECK(walls_by_layer(halves->gcode) == walls_by_layer(with_value("after")->gcode));
        CHECK_FALSE(Test::contains(warnings_of(*halves), "small loop(s)"));
    }
}

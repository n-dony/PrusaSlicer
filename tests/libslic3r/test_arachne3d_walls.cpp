// Arachne 3D, stage 1: its own perimeter step (STEP-12) against PerimeterGenerator::process_arachne. See
// test_arachne3d.cpp: if a rebase of upstream breaks a comparison, carry the change over into Arachne3D/, do not
// change the expected value.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "arachne3d_outlines.hpp"
#include "libslic3r/Arachne3D/Generator.hpp"
#include "libslic3r/Arachne3D/LaneTable.hpp"
#include "libslic3r/Arachne3D/Walls.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Surface.hpp"

using namespace Slic3r;
using namespace Arachne3DTest;

namespace {

struct Setup
{
    PrintRegionConfig region{PrintRegionConfig::defaults()};
    PrintObjectConfig object{PrintObjectConfig::defaults()};
    PrintConfig       print{PrintConfig::defaults()};
    PerimeterRegions  regions;
    double            layer_height{0.2};
    int               layer_id{3};

    Setup() { region.perimeters.value = 4; }

    PerimeterGenerator::Parameters params() const
    {
        const float height{float(layer_height)};
        const Flow  external(0.45f, height, 0.4f), inner(0.45f, height, 0.4f), solid(0.45f, height, 0.4f);
        return PerimeterGenerator::Parameters(layer_height, layer_id, inner, external, inner, inner,
            Flow::bridging_flow(0.4f, 0.4f), solid, region, object, print, regions, false);
    }
};

using Generate = std::function<void(const PerimeterGenerator::Parameters &, const Surface &, const ExPolygons *,
    const ExPolygons *, Polygons &, ExtrusionEntityCollection &, ExtrusionEntityCollection &, ExPolygons &)>;

struct Made
{
    ExtrusionEntityCollection loops, gap_fill;
    ExPolygons                fill;
};

Made run(const Generate &generate, const Setup &setup, const ExPolygons &surfaces, const ExPolygons *lower,
    const ExPolygons *upper)
{
    Made                                 made;
    const PerimeterGenerator::Parameters params{setup.params()};
    Polygons                             cache;
    for (const ExPolygon &expolygon : surfaces)
        generate(params, Surface{stInternal, expolygon}, lower, upper, cache, made.loops, made.gap_fill, made.fill);
    return made;
}

void describe(const ExtrusionEntity &entity, std::vector<std::string> &out)
{
    const auto path_text = [&out](const ExtrusionPath &path) {
        std::ostringstream text;
        text << std::setprecision(17) << "path " << gcode_extrusion_role_to_string(extrusion_role_to_gcode_extrusion_role(path.role())) << ' '
             << (path.attributes().perimeter_index ? int(*path.attributes().perimeter_index) : -1) << ' '
             << (path.attributes().pass_index ? int(*path.attributes().pass_index) : -1) << ' ' << path.width() << ' '
             << path.height() << ' ' << path.mm3_per_mm() << ':';
        for (const Point &point : path.polyline.points)
            text << ' ' << point.x() << ',' << point.y();
        out.push_back(text.str());
    };
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
        out.emplace_back("collection");
        for (const ExtrusionEntity *of : collection->entities)
            describe(*of, out);
        out.emplace_back("end of collection");
    } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        out.emplace_back("loop");
        for (const ExtrusionPath &path : loop->paths)
            path_text(path);
    } else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        out.emplace_back("multipath");
        for (const ExtrusionPath &path : multi->paths)
            path_text(path);
    } else
        path_text(dynamic_cast<const ExtrusionPath &>(entity));
}

std::vector<std::string> described(const Made &made)
{
    std::vector<std::string> out;
    describe(made.loops, out);
    describe(made.gap_fill, out);
    return out;
}

ExPolygons moved(ExPolygons of, const double x, const double y)
{
    for (ExPolygon &expolygon : of)
        expolygon.translate(scaled<coord_t>(x), scaled<coord_t>(y));
    return of;
}

using Variant = std::pair<const char *, std::function<void(Setup &)>>;

std::vector<Variant> variants()
{
    return {
        {"top surfaces", [](Setup &s) { s.region.top_one_perimeter_type.value = TopOnePerimeterType::TopSurfaces; }},
        {"topmost only", [](Setup &s) { s.region.top_one_perimeter_type.value = TopOnePerimeterType::TopmostOnly; }},
        {"first internal last", [](Setup &s) { s.region.first_internal_perimeter_last.value = true; }},
        {"reversed inner", [](Setup &s) {
             s.region.reverse_internal_perimeters.value    = true;
             s.region.reverse_internal_perimeters_at.value = 1;
         }},
        {"external first", [](Setup &s) { s.region.external_perimeters_first.value = true; }},
        {"extra on overhangs", [](Setup &s) {
             s.region.overhangs.value                     = true;
             s.region.extra_perimeters_on_overhangs.value = true;
         }},
        {"two-pass bridges", [](Setup &s) {
             s.region.overhangs.value             = true;
             s.object.two_pass_bridge_scope.value = TwoPassBridgeScope::BridgeInfillAndPerims;
         }},
        {"no overhangs", [](Setup &s) { s.region.overhangs.value = false; }},
        {"other bridge thickness", [](Setup &s) { s.object.thick_bridges.value = !s.object.thick_bridges.value; }},
        {"overhang speeds", [](Setup &s) {
             s.region.overhangs.value                      = true;
             s.region.enable_dynamic_overhang_speeds.value = true;
         }},
        {"fill overlap", [](Setup &s) { s.region.infill_overlap = ConfigOptionFloatOrPercent(10., true); }},
    };
}

// process_arachne_3d with the parameters of process_arachne.
const Generate arachne_3d{[](auto &&...arguments) {
    Arachne3D::process_arachne_3d(std::forward<decltype(arguments)>(arguments)...);
}};

} // namespace

TEST_CASE("Arachne 3D perimeters: those of Arachne", "[Arachne3D]")
{
    std::vector<Variant> list{{"plain", [](Setup &) {}}};
    const std::vector<Variant> singles{variants()};
    list.insert(list.end(), singles.begin(), singles.end());

    std::size_t compared{0}, bridges{0}, tops{0};
    for (const Outline &outline : arachne_test_outlines()) {
        const ExPolygons surfaces{union_ex(outline.polygons)};
        const ExPolygons lower{moved(surfaces, 0.5, 0.2)}, upper{moved(surfaces, 2.5, 1.)};
        // Each alone and each pair.
        for (std::size_t first = 0; first < list.size(); ++first)
            for (std::size_t second = first; second < list.size(); ++second) {
                if (first == 0 && second > 0)
                    continue;
                CAPTURE(outline.name, list[first].first, list[second].first);
                Setup setup;
                list[first].second(setup);
                list[second].second(setup);
                const Made arachne{run(PerimeterGenerator::process_arachne, setup, surfaces, &lower, &upper)};
                const Made made{run(arachne_3d, setup, surfaces, &lower, &upper)};
                const std::vector<std::string> expected{described(arachne)};
                CHECK(described(made) == expected);
                CHECK(made.fill == arachne.fill);
                ++compared;
                for (const std::string &line : expected)
                    bridges += line.find("Overhang perimeter") != std::string::npos;
                tops += setup.region.top_one_perimeter_type.value == TopOnePerimeterType::TopSurfaces;
            }
    }
    CHECK(compared > 800);
    CHECK(tops > 100);
    CHECK(bridges > 100);
}

TEST_CASE("Arachne 3D perimeters: the first layer is Arachne's", "[Arachne3D]")
{
    Setup setup;
    setup.layer_id = 0;
    setup.region.only_one_perimeter_first_layer.value = true;
    const ExPolygons surfaces{union_ex(arachne_test_outlines().front().polygons)};
    const Made arachne{run(PerimeterGenerator::process_arachne, setup, surfaces, nullptr, nullptr)};
    const Made made{run(arachne_3d, setup, surfaces, nullptr, nullptr)};
    CHECK(described(made) == described(arachne));
    CHECK(made.fill == arachne.fill);
}

TEST_CASE("Arachne 3D perimeters: fuzzy skin is put on the same lines", "[Arachne3D]")
{
    Setup setup;
    const ExPolygons surfaces{union_ex(arachne_test_outlines().front().polygons)};
    const auto points = [](const Made &made) {
        std::vector<std::size_t> counts;
        for (const std::string &line : described(made))
            counts.push_back(std::count(line.begin(), line.end(), ','));
        return counts;
    };
    const std::vector<std::size_t> plain{points(run(arachne_3d, setup, surfaces, nullptr, nullptr))};
    setup.region.fuzzy_skin.value = FuzzySkinType::External;
    const std::vector<std::size_t> arachne{points(run(PerimeterGenerator::process_arachne, setup, surfaces, nullptr, nullptr))};
    const std::vector<std::size_t> made{points(run(arachne_3d, setup, surfaces, nullptr, nullptr))};
    REQUIRE(made.size() == arachne.size());
    REQUIRE(made.size() == plain.size());
    std::size_t fuzzy{0};
    for (std::size_t i = 0; i < made.size(); ++i) {
        CHECK((made[i] > 2 * plain[i]) == (arachne[i] > 2 * plain[i]));
        fuzzy += made[i] > 2 * plain[i];
    }
    CHECK(fuzzy > 0);
}

TEST_CASE("Arachne 3D walls: with one wall on top surfaces, the two runs are neighbours where no top lies between",
          "[Arachne3D]")
{
    // A square of which the layer above covers the left half: the right half is a top surface.
    const Polygon square{Point::new_scale(0., 0.), Point::new_scale(20., 0.), Point::new_scale(20., 20.),
        Point::new_scale(0., 20.)};
    const ExPolygons surfaces{ExPolygon{square}};
    const ExPolygons upper{ExPolygon{Polygon{Point::new_scale(0., 0.), Point::new_scale(10., 0.),
        Point::new_scale(10., 20.), Point::new_scale(0., 20.)}}};
    Setup setup;
    setup.region.top_one_perimeter_type.value = TopOnePerimeterType::TopSurfaces;
    const PerimeterGenerator::Parameters params{setup.params()};
    const Arachne3D::Walls walls{Arachne3D::walls_of_surface(params, Surface{stInternal, surfaces.front()}, nullptr,
        &upper, 0.05)};
    REQUIRE_FALSE(walls.top.empty());

    Setup off;
    const PerimeterGenerator::Parameters off_params{off.params()};
    const Arachne3D::Walls whole{Arachne3D::walls_of_surface(off_params, Surface{stInternal, surfaces.front()},
        nullptr, &upper, 0.05)};

    // Along E at the bottom and at the top of the square, between two places in x: at how many places a line of
    // `run` lies beside it and at how many none does, and how far apart the two are.
    const auto beside = [](const Arachne3D::Walls &of, const double from_x, const double to_x, const int run,
                            std::vector<double> &distances) {
        std::size_t without{0}, with{0};
        for (std::size_t i = 0; i < of.pieces.size(); ++i) {
            const Arachne3D::Piece &piece{of.pieces[i]};
            if (of.run_of_piece[i] != 0 || piece.inset != 0 || piece.is_contour() || piece.from == piece.to)
                continue;
            const Vec2d from{unscaled<double>(piece.from)}, to{unscaled<double>(piece.to)};
            // Of the two sides which run along x.
            if (std::abs(to.y() - from.y()) > 0.1 * std::abs(to.x() - from.x()) || (from.y() > 1. && from.y() < 19.))
                continue;
            for (double along = 0.005; along < 1.; along += 0.01) {
                const Vec2d place{from + (to - from) * along};
                if (place.x() < from_x || place.x() > to_x)
                    continue;
                bool found{false};
                for (const Arachne3D::Neighbour &neighbour : piece.inward) {
                    const Arachne3D::Piece &other{of.pieces[neighbour.piece]};
                    if (other.is_contour() || of.run_of_piece[neighbour.piece] != run ||
                        along < neighbour.begin - 0.01 || along > neighbour.end + 0.01)
                        continue;
                    found = true;
                    const Vec2d  other_from{unscaled<double>(other.from)};
                    const Vec2d  way{unscaled<double>(other.to) - other_from};
                    const double at{(place - other_from).dot(way) / way.squaredNorm()};
                    if (at > 0. && at < 1.)
                        distances.push_back((other_from + way * at - place).norm());
                }
                found ? ++with : ++without;
            }
        }
        return std::pair{with, without};
    };

    std::vector<double> two_runs, one_run, none;
    const auto [covered, uncovered]{beside(walls, 1., 8., 1, two_runs)};
    CHECK(covered > 0);
    CHECK(uncovered == 0);
    const auto [under_top, bare]{beside(walls, 12., 19., 1, none)};
    CHECK(under_top == 0);
    CHECK(bare > 0);
    beside(whole, 1., 8., 0, one_run);
    REQUIRE_FALSE(two_runs.empty());
    REQUIRE_FALSE(one_run.empty());
    for (const double distance : two_runs)
        CHECK(std::abs(distance - one_run.front()) < 0.02);
}

TEST_CASE("Arachne 3D perimeters: a large outline takes a few times what Arachne takes", "[Arachne3D]")
{
    // A plate with 10 x 10 holes: some ten thousand pieces of wall. A search which looks at every piece for every
    // piece shows here and in no small outline.
    ExPolygon plate{Polygon::new_scale({{0., 0.}, {62., 0.}, {62., 62.}, {0., 62.}})};
    for (int x = 0; x < 10; ++x)
        for (int y = 0; y < 10; ++y) {
            Points hole;
            for (int i = 32; i > 0; --i) // clockwise
                hole.emplace_back(scaled<coord_t>(4. + 6. * x + std::cos(2. * PI * i / 32.)),
                    scaled<coord_t>(4. + 6. * y + std::sin(2. * PI * i / 32.)));
            plate.holes.emplace_back(std::move(hole));
        }
    const Setup setup;
    const auto  timed = [&setup, &plate](const Generate &generate) {
        const auto begun{std::chrono::steady_clock::now()};
        Made       made{run(generate, setup, {plate}, nullptr, nullptr)};
        return std::pair{std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count(),
            described(made)};
    };
    const auto [arachne_seconds, arachne]{timed(PerimeterGenerator::process_arachne)};
    const auto [seconds, made]{timed(arachne_3d)};
    CAPTURE(arachne_seconds, seconds);
    CHECK(made == arachne);
    CHECK(seconds < 4. * arachne_seconds + 0.5);
}

TEST_CASE("Arachne 3D walls: with many islands the table takes a few times what Arachne takes", "[Arachne3D]")
{
    // A plate of 30 x 30 pillars: each is a surface of its own, and the layer below has the outlines of all of them.
    // A table which takes in the whole layer below once for each surface grows with the square of their number.
    ExPolygons pillars;
    for (int x = 0; x < 30; ++x)
        for (int y = 0; y < 30; ++y) {
            Points contour;
            for (int i = 0; i < 64; ++i) // counter-clockwise
                contour.emplace_back(scaled<coord_t>(3. * x + std::cos(2. * PI * i / 64.)),
                    scaled<coord_t>(3. * y + std::sin(2. * PI * i / 64.)));
            pillars.emplace_back(Polygon{std::move(contour)});
        }
    Setup setup;
    setup.region.perimeters.value = 2;
    Arachne3D::LaneTable table;
    const Generate       with_table{[&table](auto &&...arguments) {
        Arachne3D::process_arachne_3d(std::forward<decltype(arguments)>(arguments)..., &table);
    }};
    const auto timed = [&setup, &pillars](const Generate &generate) {
        const auto begun{std::chrono::steady_clock::now()};
        Made       made{run(generate, setup, pillars, &pillars, nullptr)};
        return std::pair{std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count(),
            described(made)};
    };
    const auto [arachne_seconds, arachne]{timed(PerimeterGenerator::process_arachne)};
    const auto [seconds, made]{timed(with_table)};
    CAPTURE(arachne_seconds, seconds);
    CHECK(made == arachne);
    CHECK(seconds < 4. * arachne_seconds + 0.5);

    // Every station over the same outlines lies inside the layer below.
    const auto inside = [](const Arachne3D::LaneTable &of, const std::size_t from) {
        std::size_t stations{0}, within{0};
        for (std::size_t lane = from; lane < of.lanes().size(); ++lane)
            for (const Arachne3D::Station &station : of.lanes()[lane].stations) {
                ++stations;
                within += station.past_below < 0.f;
            }
        return std::pair{stations, within};
    };
    const auto [stations, within]{inside(table, 0)};
    CHECK(stations > 900);
    CHECK(within == stations);

    // What is shared between surfaces is not carried over to other outlines, nor kept beyond clear().
    ExPolygons one{pillars.front()}, under{pillars.front()};
    ExPolygons elsewhere{moved({pillars.front()}, 200., 0.)};
    table.clear();
    run(with_table, setup, one, &under, nullptr);
    const std::size_t over_the_first{table.lanes().size()};
    REQUIRE(over_the_first > 0);
    CHECK(inside(table, 0).first == inside(table, 0).second);
    run(with_table, setup, one, &elsewhere, nullptr);
    REQUIRE(table.lanes().size() > over_the_first);
    CHECK(inside(table, over_the_first).second == 0);
    table.clear();
    under = elsewhere;
    run(with_table, setup, one, &under, nullptr);
    REQUIRE_FALSE(table.empty());
    CHECK(inside(table, 0).second == 0);
}

TEST_CASE("Arachne 3D walls: the table finds what is beside by where it is, not by how long the lines are", "[Arachne3D]")
{
    // Two straight lines of 100 mm side by side. Before it was simplified, the first half of the lower one was jagged
    // by 30 um, as such a line can be: it was 8 mm longer than the printed one.
    const coord_t width{scaled<coord_t>(0.45)};
    const auto    at = [](const double x, const double y) { return Point{scaled<coord_t>(x), scaled<coord_t>(y)}; };

    Arachne3D::Walls walls;
    walls.run_of_inset = {0, 0};
    std::vector<std::size_t> pieces_of[2];
    for (std::size_t inset = 0; inset < 2; ++inset) {
        const double y{0.45 * double(inset)};
        Points       points;
        if (inset == 0) {
            points.push_back(at(0., 0.));
            for (int i = 1; i < 500; ++i)
                points.push_back(at(0.1 * i, i % 2 ? 0.03 : -0.03));
            for (int i = 10; i <= 20; ++i)
                points.push_back(at(5. * i, 0.));
        } else
            for (int i = 0; i <= 20; ++i)
                points.push_back(at(5. * i, y));

        Arachne::ExtrusionLine printed(inset, false);
        printed.junctions = {{at(0., y), width, coord_t(inset)}, {at(100., y), width, coord_t(inset)}};
        Arachne3D::Line raw;
        raw.inset_idx = inset;
        for (std::size_t i = 0; i < points.size(); ++i) {
            const std::size_t before{i == 0 ? Arachne3D::Junction::no_piece : walls.pieces.size() - 1};
            std::size_t       after{Arachne3D::Junction::no_piece};
            if (i + 1 < points.size()) {
                after = walls.pieces.size();
                walls.pieces.push_back({points[i], points[i + 1], width, width, inset});
                pieces_of[inset].push_back(after);
            }
            raw.junctions.emplace_back(Arachne::ExtrusionJunction{points[i], width, coord_t(inset)}, before, after);
        }
        walls.toolpaths.push_back({printed});
        walls.raw.push_back({raw});
    }
    for (const std::size_t lower : pieces_of[0])
        for (const std::size_t upper : pieces_of[1])
            if (std::min(walls.pieces[lower].to.x(), walls.pieces[upper].to.x()) >
                std::max(walls.pieces[lower].from.x(), walls.pieces[upper].from.x()))
                Arachne3D::link(walls.pieces, lower, &Arachne3D::Piece::inward, upper, &Arachne3D::Piece::outward);
    walls.run_of_piece.assign(walls.pieces.size(), 0);

    Arachne3D::LaneTable table;
    table.add(walls, {0.4, nullptr});
    REQUIRE(table.lanes().size() == 2);
    for (std::size_t lane = 0; lane < 2; ++lane) {
        double      farthest{0.};
        std::size_t alone{0};
        for (const Arachne3D::Station &station : table.lanes()[lane].stations) {
            // The upper line is on the left of the lower one.
            const Arachne3D::Beside &beside{lane == 0 ? station.left : station.right};
            if (!beside) {
                ++alone;
                continue;
            }
            const Arachne3D::Station &other{table.lanes()[1 - lane].stations.at(beside.station)};
            farthest = std::max(farthest, std::abs(unscale<double>(other.position.x() - station.position.x())));
        }
        CAPTURE(lane);
        CHECK(alone == 0);
        // Stations are 0.4 mm apart at most.
        CHECK(farthest <= 0.21);
    }
}

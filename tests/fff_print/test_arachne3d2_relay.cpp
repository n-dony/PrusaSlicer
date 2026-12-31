// Arachne3D², STEP-01 Part B: the order of the walls and infill of an object with the print path selected (plan
// 2026-12-30-arachne3d2-relay-plan.md). What is printed is read from the G-code.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include "arachne3d_fixtures.hpp"
#include "bead_model_3d.hpp"
#include "libslic3r/Arachne3D2/Relay.hpp"
#include "libslic3r/GCode/JoinedPath/Reasons.hpp"
#include "libslic3r/Geometry.hpp"
#include "path_account.hpp"
#include "route_fixtures.hpp"

using namespace Slic3r;
using namespace Arachne3DTest;
using RouteTest::GcodeLine;
using RouteTest::MoveKind;
using Slic3r::GCode::JoinedPath::name_of;
using Slic3r::GCode::JoinedPath::Reason;

namespace {

const Items base{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "3"}, {"skirts", "0"},
    {"fill_density", "15%"}, {"fill_pattern", "grid"}, {"perimeter_generator", "arachne"},
    {"top_one_perimeter_type", "none"}};
const Items relay{{"print_path", "arachne3d2"}};
const Items half_height{{"continuous_route", "half_height"}};

struct Made
{
    std::string              gcode;
    std::vector<std::string> warnings;
    std::size_t              layers{0};
};

Made exported(Sliced &sliced)
{
    Made made;
    made.gcode = Test::gcode(sliced.print);
    made.layers = sliced.object().layers().size();
    for (const auto &warning : sliced.print.step_state_with_warnings(psGCodeExport).warnings)
        made.warnings.push_back(warning.message);
    return made;
}

Made print_of(const Items &items, const TriangleMesh &mesh, const Change &change = {})
{
    auto sliced{processed(items, mesh, change)};
    return exported(*sliced);
}

// The warnings of the print path.
std::string told(const Made &made)
{
    std::string out;
    for (const std::string &warning : made.warnings)
        if (warning.rfind("Arachne3D", 0) == 0)
            out += warning + '\n';
    return out;
}

bool tells(const Made &made, const std::string &part) { return told(made).find(part) != std::string::npos; }

// How many of the warnings hold `part`.
std::size_t count_with(const std::vector<std::string> &warnings, const std::string &part)
{
    return std::count_if(warnings.begin(), warnings.end(),
        [&part](const std::string &warning) { return warning.find(part) != std::string::npos; });
}

// One stretch of extrusion without a travel.
struct Stroke
{
    int                layer{0};
    std::string        type;
    double             z{0.}, e{0.}, length{0.}, f{0.};
    std::vector<Vec2d> points;
    bool               retracted_before{false};

    bool wall() const { return type.find("erimeter") != std::string::npos; }
    bool infill() const { return type.find("nfill") != std::string::npos; }
    // The larger side of the box around it.
    double size() const
    {
        Vec2d low{points.front()}, high{points.front()};
        for (const Vec2d &point : points) {
            low  = low.cwiseMin(point);
            high = high.cwiseMax(point);
        }
        return (high - low).maxCoeff();
    }
    Vec2d middle() const
    {
        Vec2d low{points.front()}, high{points.front()};
        for (const Vec2d &point : points) {
            low  = low.cwiseMin(point);
            high = high.cwiseMax(point);
        }
        return 0.5 * (low + high);
    }
};

std::vector<Stroke> strokes_of(const std::string &gcode)
{
    std::vector<Stroke> out;
    Vec2d               at{0., 0.};
    bool                open{false}, retracted{false};
    for (const GcodeLine &line : RouteTest::parse(gcode)) {
        const Vec2d to{line.x, line.y};
        if (line.kind == MoveKind::Extrusion) {
            if (!open || out.back().type != line.type || std::abs(out.back().z - line.z) > 1e-6 ||
                out.back().layer != line.layer) {
                out.push_back({line.layer, line.type, line.z, 0., 0., line.f, {at}, retracted});
                open      = true;
                retracted = false;
            }
            out.back().points.push_back(to);
            out.back().e += line.e;
            out.back().length += (to - at).norm();
        } else if (line.kind == MoveKind::Travel) {
            open      = open && (to - at).norm() < 1e-6;
            retracted = retracted || line.e < 0.;
        } else if (line.kind == MoveKind::Retraction) {
            open      = false;
            retracted = retracted || line.e <= 0.;
        }
        at = to;
    }
    return out;
}

std::map<int, std::vector<Stroke>> by_layer(const std::string &gcode)
{
    std::map<int, std::vector<Stroke>> out;
    for (Stroke &stroke : strokes_of(gcode))
        out[stroke.layer].push_back(std::move(stroke));
    return out;
}

// The height of a layer: that of its highest stroke.
double top_of(const std::vector<Stroke> &strokes)
{
    double z{0.};
    for (const Stroke &stroke : strokes)
        z = std::max(z, stroke.z);
    return z;
}

// How far from the nearest corner of its square a loop starts.
double from_corner(const Stroke &stroke)
{
    const Vec2d start{stroke.points.front()};
    Vec2d       low{start}, high{start};
    for (const Vec2d &point : stroke.points) {
        low  = low.cwiseMin(point);
        high = high.cwiseMax(point);
    }
    return Vec2d{std::min(start.x() - low.x(), high.x() - start.x()), std::min(start.y() - low.y(), high.y() - start.y())}
        .norm();
}

std::size_t lowered_walls(const std::vector<Stroke> &strokes)
{
    const double z{top_of(strokes)};
    return std::count_if(strokes.begin(), strokes.end(),
        [z](const Stroke &stroke) { return stroke.wall() && stroke.z < z - 0.01; });
}

double distance_to(const Vec2d &point, const std::vector<Vec2d> &line)
{
    double best{std::numeric_limits<double>::max()};
    for (std::size_t i{1}; i < line.size(); ++i) {
        const Vec2d  way{line[i] - line[i - 1]};
        const double length{way.squaredNorm()};
        const double share{length > 0. ? std::clamp((point - line[i - 1]).dot(way) / length, 0., 1.) : 0.};
        best = std::min(best, (line[i - 1] + share * way - point).norm());
    }
    return best;
}

// No lowered move runs closer than `clearance` to a line of its layer which was printed before it higher than the
// nozzle is now: one at the full height, or a lower half which was lowered less.
void check_lowered_clear(const std::string &gcode, const double clearance)
{
    for (const auto &[layer, strokes] : by_layer(gcode)) {
        const double                z{top_of(strokes)};
        std::vector<const Stroke *> printed;
        for (const Stroke &stroke : strokes) {
            if (stroke.z <= z - 0.01) {
                double nearest{std::numeric_limits<double>::max()};
                for (std::size_t i{1}; i < stroke.points.size(); ++i)
                    for (const double share : {0., 0.5, 1.}) {
                        const Vec2d point{stroke.points[i - 1] + share * (stroke.points[i] - stroke.points[i - 1])};
                        for (const Stroke *other : printed)
                            if (other->z > stroke.z + 0.001)
                                nearest = std::min(nearest, distance_to(point, other->points));
                    }
                CAPTURE(layer, stroke.z, nearest);
                CHECK(nearest >= clearance - 0.02);
            }
            printed.push_back(&stroke);
        }
    }
}

double wrapped(double angle)
{
    while (angle > PI)
        angle -= 2. * PI;
    while (angle < -PI)
        angle += 2. * PI;
    return angle;
}

TriangleMesh cube(const double side, const double height)
{
    return make_cube(side, side, height);
}

// Two cubes of 10 x 10 x 2 mm, `gap` mm apart, in one object.
TriangleMesh two_cubes(const float gap)
{
    TriangleMesh out{cube(10., 2.)};
    TriangleMesh other{cube(10., 2.)};
    other.translate(10.f + gap, 0.f, 0.f);
    out.merge(other);
    return out;
}

// A modifier over the right one of two_cubes(), with the path switched off.
Change right_off(const float gap)
{
    return [gap](ModelObject &object) {
        TriangleMesh over{make_cube(11., 12., 4.)};
        over.translate(10.f + gap - 0.1f, -1.f, -1.f);
        ModelVolume *modifier{object.add_volume(std::move(over))};
        modifier->set_type(ModelVolumeType::PARAMETER_MODIFIER);
        modifier->config.set_deserialize_strict("arachne_3d2_in_range", "0");
    };
}

TriangleMesh ledge()
{
    TriangleMesh stem{cube(10., 2.)};
    TriangleMesh cap{make_cube(16., 10., 1.)};
    cap.translate(0.f, 0.f, 2.f);
    stem.merge(cap);
    return stem;
}

TriangleMesh mushroom()
{
    TriangleMesh stem{cube(10., 2.)};
    stem.translate(5.f, 5.f, 0.f);
    TriangleMesh cap{make_cube(20., 20., 1.)};
    cap.translate(0.f, 0.f, 2.f);
    stem.merge(cap);
    return stem;
}

// The strokes of a layer as a sorted list of what each one is, whatever their order and their starts.
std::vector<std::string> wall_prints(const std::vector<Stroke> &strokes)
{
    std::vector<std::string> out;
    for (const Stroke &stroke : strokes)
        if (stroke.wall()) {
            char text[120];
            std::snprintf(text, sizeof(text), "%s %.3f %.1f %.2f %.0f", stroke.type.c_str(), stroke.z, stroke.length,
                stroke.e, stroke.f);
            out.emplace_back(text);
        }
    std::sort(out.begin(), out.end());
    return out;
}

// The strokes of the right or the left part of the plate, written out.
std::vector<std::string> part_of(const std::string &gcode, const double middle, const bool right)
{
    std::vector<std::string> out;
    for (const Stroke &stroke : strokes_of(gcode)) {
        if ((stroke.middle().x() > middle) != right)
            continue;
        std::ostringstream text;
        text << stroke.layer << ' ' << stroke.type << ' ' << stroke.z << ' ' << stroke.f;
        for (const Vec2d &point : stroke.points)
            text << ' ' << point.x() << ',' << point.y();
        out.push_back(text.str());
    }
    return out;
}

double middle_x(const std::string &gcode)
{
    double low{std::numeric_limits<double>::max()}, high{std::numeric_limits<double>::lowest()};
    for (const Stroke &stroke : strokes_of(gcode))
        for (const Vec2d &point : stroke.points) {
            low  = std::min(low, point.x());
            high = std::max(high, point.x());
        }
    return 0.5 * (low + high);
}

} // namespace

TEST_CASE("Arachne3D2 relay: a box with infill is printed in, out, in, then the infill", "[Arachne3D2][Relay]")
{
    const TriangleMesh box{make_cube(20., 20., 2.)};
    const Made         normal{print_of(base, box)}, made{print_of(with(base, relay), box)};
    const auto         of_normal{by_layer(normal.gcode)}, of_relay{by_layer(made.gcode)};
    REQUIRE(of_relay.size() == made.layers);

    // Filament per mm of the inner and outer lines of the normal print.
    double inner{0.}, outer{0.};
    for (const Stroke &stroke : of_normal.at(3))
        if (stroke.type == "External perimeter")
            outer = stroke.e / stroke.length;
        else if (stroke.wall())
            inner = stroke.e / stroke.length;
    REQUIRE(inner > 0.);
    REQUIRE(outer > 0.);

    for (int layer{1}; layer < int(made.layers); ++layer) {
        CAPTURE(layer);
        const std::vector<Stroke> &strokes{of_relay.at(layer)};
        const double               z{top_of(strokes)};
        std::vector<Stroke>        walls;
        std::size_t                last_wall{0}, first_infill{strokes.size()};
        for (std::size_t i{0}; i < strokes.size(); ++i)
            if (strokes[i].wall()) {
                walls.push_back(strokes[i]);
                last_wall = i;
            } else if (strokes[i].infill())
                first_infill = std::min(first_infill, i);
        CHECK(first_infill > last_wall);
        CHECK(first_infill < strokes.size());
        REQUIRE(walls.size() == 5);
        // In: the deepest first. Out: the face. In: from the face inward.
        CHECK(walls[0].size() < walls[1].size());
        CHECK(walls[1].size() < walls[2].size());
        CHECK(walls[3].size() < walls[2].size());
        CHECK(walls[4].size() < walls[3].size());
        CHECK(std::abs(walls[0].size() - walls[4].size()) < 0.05);
        CHECK(std::abs(walls[1].size() - walls[3].size()) < 0.05);
        CHECK(walls[2].type == "External perimeter");
        for (const int low : {0, 1})
            CHECK(std::abs(walls[low].z - (z - 0.1)) < 1e-6);
        for (const int high : {2, 3, 4})
            CHECK(std::abs(walls[high].z - z) < 1e-6);
        for (const int half : {0, 1, 3, 4})
            CHECK(std::abs(walls[half].e / walls[half].length - 0.5 * inner) < 0.01 * inner);
        CHECK(std::abs(walls[2].e / walls[2].length - outer) < 0.01 * outer);
    }
    // The first layer is printed as the normal print has it.
    CHECK(wall_prints(of_relay.at(0)) == wall_prints(of_normal.at(0)));
    CHECK(lowered_walls(of_relay.at(0)) == 0);
    CHECK(tells(made, "are ordered"));
    CHECK(tells(made, "every line lies where the normal print has it; order, starts and heights are new"));
    CHECK(tells(made, "The passes of a wall are not joined yet"));
    CHECK_FALSE(tells(made, "Not read where this path orders"));
    CHECK(told(normal).empty());
    check_lowered_clear(made.gcode, 0.825);

    // The sparse lines run at the speed of the normal print.
    const auto speeds = [](const std::map<int, std::vector<Stroke>> &layers) {
        std::set<double> out;
        for (const auto &[layer, strokes] : layers)
            for (const Stroke &stroke : strokes)
                if (stroke.type == "Internal infill")
                    out.insert(stroke.f);
        return out;
    };
    REQUIRE_FALSE(speeds(of_normal).empty());
    CHECK(speeds(of_relay) == speeds(of_normal));
}

namespace {

// One lap of a wall row, read on a straight side of a box: where it lies, what it puts down, and where along the wall
// it starts and ends, counted from the start of the face.
struct Lap
{
    double n, mm3, height, start, gap;
    bool   low;
};

// The laps of the walls of one layer's path, on the side of the box with the smallest y.
std::vector<Lap> laps_of(const std::vector<GCode::JoinedPath::Piece> &walls)
{
    std::vector<std::vector<Vec2d>> lines;
    for (const GCode::JoinedPath::Piece &piece : walls) {
        lines.emplace_back();
        for (const GCode::SmoothPathElement &element : piece.path)
            for (const Geometry::ArcWelder::Segment &segment : element.path)
                if (lines.back().empty() || (lines.back().back() - unscaled(segment.point)).norm() > 1e-6)
                    lines.back().push_back(unscaled(segment.point));
    }
    const auto        external{std::find_if(walls.begin(), walls.end(), [](const GCode::JoinedPath::Piece &piece) {
        return piece.path.front().path_attributes.role.is_external_perimeter();
    })};
    const std::size_t face{std::size_t(external - walls.begin())};
    const Vec2d       from{lines.at(face).front()};
    double            face_y{std::numeric_limits<double>::max()};
    for (const Vec2d &point : lines[face])
        face_y = std::min(face_y, point.y());

    std::vector<Lap> out;
    for (std::size_t i{0}; i < walls.size(); ++i) {
        std::vector<Vec2d> loop{lines[i]};
        const double       gap{(loop.back() - loop.front()).norm()};
        loop.push_back(loop.front());
        double length{0.}, at{0.}, nearest{std::numeric_limits<double>::max()}, y{std::numeric_limits<double>::max()};
        for (std::size_t k{1}; k < loop.size(); ++k) {
            const Vec2d  way{loop[k] - loop[k - 1]};
            const double squared{way.squaredNorm()};
            const double share{squared > 0. ? std::clamp((from - loop[k - 1]).dot(way) / squared, 0., 1.) : 0.};
            if (const double distance{(loop[k - 1] + share * way - from).norm()}; distance < nearest) {
                nearest = distance;
                at      = length + share * way.norm();
            }
            length += way.norm();
            y = std::min(y, loop[k].y());
        }
        double start{std::fmod(length - at, length)};
        if (start > 0.5 * length)
            start -= length;
        const ExtrusionAttributes &attributes{walls[i].path.front().path_attributes};
        out.push_back({y - face_y, attributes.mm3_per_mm, attributes.height, start, gap,
            walls[i].part == GCode::Routes::Part::Lower});
    }
    return out;
}

// A straight stretch of the wall: each lap comes past the place where it started, and later closes there.
RouteTest::Bead3d::Model model_of_laps(const std::vector<Lap> &laps, const double layer, const double face_at,
    const double length, const double face_width)
{
    namespace Bead = RouteTest::Bead3d;
    // Slic3r has a Model too, so the bead model's names are written out.
    // The wall goes on past both ends of the stretch which is read, farther than the flat reaches.
    constexpr double beyond{1.};
    Bead::Model model{Bead::Printer{}, Bead::Frame{}, Bead::Region{-beyond, length + beyond, -0.8, 2.}, 0.,
        -face_width / 2.};
    for (const Lap &lap : laps) {
        const double z{lap.low ? 0.5 * layer : layer};
        const double start{face_at + lap.start};
        for (const auto &[from, to] :
            {std::make_pair(start, length + beyond), std::make_pair(-beyond, start - lap.gap)})
            model.lay({{{from, lap.n, z, lap.mm3}, {to, lap.n, z, lap.mm3}}, lap.height}, Bead::Readings[0]);
    }
    return model;
}

} // namespace

TEST_CASE("Arachne3D2 relay: a wall of three lines printed as five laps is full", "[Arachne3D2][Relay][Bead3D]")
{
    constexpr double layer{0.2}, face_at{5.}, length{10.};
    std::vector<GCode::JoinedPath::Piece> walls;
    {
        struct Hook
        {
            ~Hook() { Arachne3D2::path_for_test = nullptr; }
        } hook;
        int planned{0};
        Arachne3D2::path_for_test = [&](GCode::JoinedPath::LayerPath &path) {
            if (++planned == 3)
                for (const GCode::JoinedPath::Piece &piece : path.pieces)
                    if (piece.kind == GCode::JoinedPath::Kind::Wall)
                        walls.push_back(piece);
        };
        print_of(with(base, relay), make_cube(20., 20., 2.));
    }
    REQUIRE(walls.size() == 5);
    const std::vector<Lap> laps{laps_of(walls)};
    REQUIRE(std::count_if(laps.begin(), laps.end(), [](const Lap &lap) { return lap.low; }) == 2);
    for (std::size_t i{0}; i < laps.size(); ++i) {
        CAPTURE(i, laps[i].n, laps[i].mm3, laps[i].height, laps[i].start, laps[i].gap);
        CHECK(std::abs(laps[i].start - (double(i) - 2.)) < 0.01);
        CHECK(laps[i].gap < 0.1);
    }

    // Today: the three lines at the full height, the inner ones first, all of them starting where the face does.
    const auto full = [&](const Lap &lap) {
        const double share{layer / lap.height};
        return Lap{lap.n, lap.mm3 * share, layer, 0., lap.gap, false};
    };
    const std::vector<Lap> today{full(laps[0]), full(laps[1]), full(laps[2])};
    const double           face_width{laps[2].mm3 / laps[2].height};

    const auto made{model_of_laps(laps, layer, face_at, length, face_width)};
    const auto control{model_of_laps(today, layer, face_at, length, face_width)};
    const auto lane_of = [&](const std::size_t line) {
        return RouteTest::Bead3d::Lane{today[line].n, today[line].mm3 / layer};
    };
    // A lap's end costs about a tenth of its millimetre in this model, as today's seam does. The bar for every end is
    // the worst end of today's inner lines.
    double of_today{1.};
    for (const std::size_t line : {0u, 1u})
        for (const int half : {0, 1})
            of_today = std::min(of_today,
                control.fill(lane_of(line), half * layer / 2., (half + 1) * layer / 2., 2., 8., 1.));
    constexpr double model_error{0.002}; // the bead model's stated error of calculation: its cells halved
    for (const std::size_t line : {2u, 1u, 0u})
        for (const int half : {0, 1}) {
            const double low{half * layer / 2.}, high{(half + 1) * layer / 2.};
            // The laps end from 2 mm before the face's end to 2 mm after it. Outside the ends is every millimetre no
            // nearer to one of them than the flat is wide: today's own seam reads below 0.99 as far as 0.8 mm past
            // itself.
            const double before{made.fill(lane_of(line), low, high, 0.6, 1.9, 1.)};
            const double after{made.fill(lane_of(line), low, high, 8., 9.4, 1.)};
            const double ends{made.fill(lane_of(line), low, high, 2., 8., 1.)};
            CAPTURE(line, half, before, after, ends, of_today);
            CHECK(before >= 0.99);
            CHECK(after >= 0.99);
            CHECK(ends >= of_today - model_error);
        }
}

TEST_CASE("Arachne3D2 relay: each lap starts the offset further along", "[Arachne3D2][Relay]")
{
    const Made made{print_of(with(base, relay), make_cylinder(10., 2.))};
    const auto layers{by_layer(made.gcode)};
    for (const int layer : {2, 5, 8}) {
        CAPTURE(layer);
        std::vector<Stroke> walls;
        for (const Stroke &stroke : layers.at(layer))
            if (stroke.wall())
                walls.push_back(stroke);
        REQUIRE(walls.size() == 5);
        const Vec2d         centre{walls[2].middle()};
        std::vector<double> steps;
        for (std::size_t i{1}; i < walls.size(); ++i) {
            const Vec2d  from{walls[i - 1].points.front() - centre}, to{walls[i].points.front() - centre};
            const double angle{wrapped(std::atan2(to.y(), to.x()) - std::atan2(from.y(), from.x()))};
            steps.push_back(angle * 0.5 * (from.norm() + to.norm()));
        }
        for (const double step : steps) {
            CAPTURE(steps);
            CHECK(std::abs(std::abs(step) - 1.) < 0.15);
            CHECK(step * steps.front() > 0.);
        }
    }
    CHECK_FALSE(tells(made, "from one lap of a wall to the next"));

    // Far apart: the move between two laps retracts, and one warning says so.
    const Made far_apart{print_of(with(with(base, relay), {{"arachne_3d2_start_offset", "5"}}),
        make_cylinder(10., 2.))};
    CHECK(count_with(far_apart.warnings, "from one lap of a wall to the next") == 1);

    // A loop too short for them spreads its starts.
    const Made small{print_of(with(base, relay), make_cylinder(1.5, 2.))};
    const auto of_small{by_layer(small.gcode)};
    std::vector<Stroke> walls;
    for (const Stroke &stroke : of_small.at(3))
        if (stroke.wall())
            walls.push_back(stroke);
    REQUIRE(walls.size() == 5);
    CHECK((walls[0].points.front() - walls[4].points.front()).norm() > 0.2);
}

TEST_CASE("Arachne3D2 relay: half a layer thinner than the lowest layer is not printed", "[Arachne3D2][Relay]")
{
    const Items thin{with(with(base, relay), {{"layer_height", "0.12"}})};
    const Made  made{print_of(thin, make_cube(20., 20., 2.))};
    for (const auto &[layer, strokes] : by_layer(made.gcode))
        CHECK(lowered_walls(strokes) == 0);
    CHECK(tells(made, name_of(Reason::HalfTooThin)));
    CHECK(tells(made, "are ordered"));
}

TEST_CASE("Arachne3D2 relay: a wall line of two layers has its lower half first", "[Arachne3D2][Relay]")
{
    // The first inner line is combined over two layers, so its half is as high as the whole second inner line.
    const Items combined{with(with(base, relay), {{"layer_height", "0.15"},
        {"first_internal_perimeter_every_layers", "2"}, {"automatic_internal_perimeters_combination", "1"}})};
    const Made  made{print_of(combined, make_cube(20., 20., 2.))};
    std::size_t both{0};
    for (const auto &[layer, strokes] : by_layer(made.gcode)) {
        std::vector<Stroke> walls;
        std::set<long>      low;
        for (const Stroke &stroke : strokes)
            if (stroke.wall()) {
                walls.push_back(stroke);
                if (stroke.z < top_of(strokes) - 0.01)
                    low.insert(std::lround(stroke.z * 1000.));
            }
        if (low.empty())
            continue;
        both += low.size() == 2;
        // The laps of the one row start one offset apart in the order they print, whatever order the heights ask
        // for: the low laps before the face, which starts at its corner, the high laps after it.
        REQUIRE(walls.size() % 2 == 1);
        for (std::size_t i{0}; i < walls.size(); ++i) {
            const double start{from_corner(walls[i])}, expected{std::abs(double(i) - double(walls.size() / 2))};
            CAPTURE(layer, i, start, expected);
            CHECK(std::abs(start - expected) < 0.1);
        }
    }
    REQUIRE(both > 0);
    // At a seam on a sharp corner, from the deepest low lap to the face is two lines across and 1 mm along, 2.05 mm:
    // over the 2 mm of 'Minimum travel after retraction', and the warning says so.
    CHECK(count_with(made.warnings, "from one lap of a wall to the next") == 1);
    check_lowered_clear(made.gcode, 0.825);
}

TEST_CASE("Arachne3D2 relay: a lowered start beside another object", "[Arachne3D2][Relay]")
{
    for (const bool wide : {true, false}) {
        CAPTURE(wide);
        auto sliced{std::make_unique<Sliced>()};
        sliced->config = config_of(with(with(base, relay), {{"nozzle_flat_diameter", wide ? "2" : "1"}}));
        Test::init_print(std::vector<TriangleMesh>{cube(10., 2.), cube(10., 2.)}, sliced->print, sliced->model,
            sliced->config);
        // The second 0.3 mm right of the first.
        ModelInstance &first{*sliced->model.objects[0]->instances[0]};
        sliced->model.objects[1]->instances[0]->set_offset(first.get_offset() + Vec3d{10.3, 0., 0.});
        sliced->print.apply(sliced->model, sliced->config);
        const Made  made{exported(*sliced)};
        std::size_t lowered{0};
        for (const auto &[layer, strokes] : by_layer(made.gcode))
            lowered += lowered_walls(strokes);
        CHECK((lowered == 0) == wide);
        CHECK(tells(made, name_of(Reason::LowNear)) == wide);
    }
}

TEST_CASE("Arachne3D2 relay: a flat below the nozzle is refused also with the route off", "[Arachne3D2][Relay]")
{
    const Items items{with(base, {{"nozzle_flat_diameter", "0.3"}})};
    const auto  selected{placed(with(items, relay), make_cube(20., 20., 2.))};
    CHECK(selected->print.validate().find("flat") != std::string::npos);
    const auto normal{placed(items, make_cube(20., 20., 2.))};
    CHECK(normal->print.validate().empty());
}

TEST_CASE("Arachne3D2 relay: a wall over air beyond the limit is printed at full height", "[Arachne3D2][Relay]")
{
    const Made made{print_of(with(with(base, relay), {{"overhangs", "0"}}), mushroom())};
    const auto layers{by_layer(made.gcode)};
    // Layer 10 is the first of the cap: its wall hangs over the stem.
    CHECK(lowered_walls(layers.at(10)) == 0);
    CHECK(lowered_walls(layers.at(12)) > 0);
    CHECK(tells(made, name_of(Reason::OverAir)));
}

TEST_CASE("Arachne3D2 relay: a wall with inner lines over air is printed as the normal print has it",
    "[Arachne3D2][Relay]")
{
    for (const char *thick : {"0", "1"})
        for (const char *dynamic : {"0", "1"}) {
            CAPTURE(thick, dynamic);
            const Items items{with(base, {{"thick_bridges", thick}, {"enable_dynamic_overhang_speeds", dynamic}})};
            const Made  normal{print_of(items, ledge())}, made{print_of(with(items, relay), ledge())};
            const auto  of_normal{by_layer(normal.gcode)}, of_relay{by_layer(made.gcode)};
            // Layer 10 is the first of the cap: stretches of its inner lines are over air.
            REQUIRE_FALSE(wall_prints(of_normal.at(10)).empty());
            CHECK(wall_prints(of_relay.at(10)) == wall_prints(of_normal.at(10)));
            CHECK(lowered_walls(of_relay.at(10)) == 0);
            CHECK(lowered_walls(of_relay.at(3)) > 0);
            CHECK(tells(made, name_of(Reason::OverAir)));
        }
}

TEST_CASE("Arachne3D2 relay: an island with the range off keeps its route", "[Arachne3D2][Relay]")
{
    const Items        items{with(base, half_height)};
    const TriangleMesh mesh{two_cubes(5.f)};
    const Made today{print_of(items, mesh, right_off(5.f))}, made{print_of(with(items, relay), mesh, right_off(5.f))};
    const double middle{middle_x(today.gcode)};
    REQUIRE_FALSE(part_of(today.gcode, middle, true).empty());
    CHECK(part_of(made.gcode, middle, true) == part_of(today.gcode, middle, true));
    CHECK(part_of(made.gcode, middle, false) != part_of(today.gcode, middle, false));
    CHECK(tells(made, name_of(Reason::RangeBorder)));
    CHECK(tells(made, "are ordered"));
}

TEST_CASE("Arachne3D2 relay: islands which share an order of Half height are ordered together or not at all",
    "[Arachne3D2][Relay]")
{
    const Items        items{with(base, half_height)};
    const TriangleMesh mesh{two_cubes(0.3f)};
    const Made today{print_of(items, mesh, right_off(0.3f))}, made{print_of(with(items, relay), mesh, right_off(0.3f))};
    CHECK(RouteTest::body_of(made.gcode) == RouteTest::body_of(today.gcode));
    CHECK(tells(made, name_of(Reason::RangeBorder)));
    CHECK_FALSE(tells(made, "are ordered"));
    // Both ordered: nothing lowered runs beside what already stands.
    const Made both{print_of(with(items, relay), mesh)};
    CHECK(tells(both, "are ordered"));
    check_lowered_clear(both.gcode, 0.825);
}

TEST_CASE("Arachne3D2 relay: settings of the order which are not read are named", "[Arachne3D2][Relay]")
{
    const TriangleMesh box{make_cube(20., 20., 2.)};
    const Made made{print_of(with(with(base, relay), {{"first_internal_perimeter_last", "1"},
        {"continuous_route", "half_height"}}), box)};
    CHECK(tells(made, "Not read where this path orders"));
    CHECK(tells(made, print_config_def.get("first_internal_perimeter_last")->label));
    CHECK(tells(made, print_config_def.get("continuous_route")->label));
    const Made plain_order{print_of(with(base, relay), box)};
    CHECK_FALSE(tells(plain_order, "Not read where this path orders"));
}

// The warnings about settings which the path does not read are left to what is printed as the normal print has it.
TEST_CASE("Arachne3D2 relay: the ramp to the walls of holes is told only of walls which the path does not order",
    "[Arachne3D2][Relay][Warnings]")
{
    const Items items{with(with(base, half_height),
        {{"hole_walls_order", "at_sparse_infill"}, {"continuous_route_ramp_length", "1.2"}})};
    const auto told_on = [](const Made &made, const std::size_t layers) {
        return count_with(made.warnings, "'Continuous route: ramp length' is below 'Hole walls: shortest ramp' on " +
            std::to_string(layers) + " layer(s), first at height 0.20 mm") == 1;
    };
    const TriangleMesh mesh{RouteTest::Parts::holed()};
    const Made         normal{print_of(items, mesh)};
    REQUIRE(normal.layers == 10);
    CHECK(told_on(normal, 10));
    // Ordered: only the first layer is printed as the normal print has it, and the report names both settings.
    const Made made{print_of(with(items, relay), mesh)};
    CHECK(told_on(made, 1));
    CHECK(tells(made, "'" + print_config_def.get("hole_walls_order")->label + "' (9 layers)"));
    CHECK(tells(made, "'" + print_config_def.get("continuous_route")->label + "' (9 layers)"));
    // Nothing ordered: as the normal print.
    CHECK(told_on(print_of(with(with(items, relay), {{"arachne_3d2_in_range", "0"}}), mesh), 10));

    // One part ordered and one not: the warning is true of the walls which are not.
    CHECK(told_on(print_of(with(items, relay), two_cubes(5.f), right_off(5.f)), 10));
    // It reads the ramp of those walls: here it is long enough, and only the first layer of the other part is left.
    // With one wall less the modifier keeps walls of its own.
    const auto right_with_ramp = [](const char *length) {
        return Change{[length](ModelObject &object) {
            right_off(5.f)(object);
            object.volumes.back()->config.set_deserialize_strict("perimeters", "2");
            object.volumes.back()->config.set_deserialize_strict("continuous_route_ramp_length", length);
        }};
    };
    CHECK(told_on(print_of(with(items, relay), two_cubes(5.f), right_with_ramp("3")), 1));
    CHECK(told_on(
        print_of(with(with(items, relay), {{"continuous_route_ramp_length", "3"}}), two_cubes(5.f),
            right_with_ramp("1.2")),
        10));
}

TEST_CASE("Arachne3D2 relay: what the layer change inside a thin wall misses is told only of walls which the path "
          "does not order",
    "[Arachne3D2][Relay][Warnings]")
{
    const Items        items{with(base, {{"continuous_route_seam_without_infill", "layer_end"}})};
    const std::string  missing{"but it needs what is not set here"};
    const std::string  unread{"'" + print_config_def.get("continuous_route_seam_without_infill")->label + "' (9 layers)"};
    const TriangleMesh box{make_cube(20., 20., 2.)};
    CHECK(count_with(print_of(items, box).warnings, missing) == 1);
    const Made made{print_of(with(items, relay), box)};
    CHECK(count_with(made.warnings, missing) == 0);
    CHECK(tells(made, unread));
    // Nothing ordered.
    CHECK(count_with(print_of(with(with(items, relay), {{"arachne_3d2_in_range", "0"}}), box).warnings, missing) == 1);
    // One part ordered and one not.
    CHECK(count_with(print_of(with(items, relay), two_cubes(5.f), right_off(5.f)).warnings, missing) == 1);
}

TEST_CASE("Arachne3D2 relay: Arachne 3D joins no layer whose walls the path orders", "[Arachne3D2][Relay]")
{
    const Items one_line{with(base, {{"perimeter_generator", "arachne_3d"}, {"arachne_3d_join_layers", "1"},
        {"perimeters", "1"}, {"fill_density", "0"}, {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}})};
    const Made made{print_of(with(one_line, relay), make_cylinder(10., 2.))};
    CHECK(tells(made, "are ordered"));
    CHECK(count_with(made.warnings, "does not act where the print path Arachne3D") == 1);
}

TEST_CASE("Arachne3D2 relay: a plate with four holes: each wall row once, nothing lowered beside what stands",
    "[Arachne3D2][Relay]")
{
    const std::vector<Vec2d> centres{{10., 10.}, {30., 10.}, {10., 30.}, {30., 30.}};
    const Made               made{print_of(with(base, relay),
        RouteTest::Parts::plate(40., 40., {{{10., 10.}, 3.}, {{30., 10.}, 3.}, {{10., 30.}, 3.}, {{30., 30.}, 3.}},
            2.))};
    for (const auto &[layer, strokes] : by_layer(made.gcode)) {
        if (layer == 0)
            continue;
        CAPTURE(layer);
        // The plate's middle, from its outline.
        std::vector<Stroke> walls;
        for (const Stroke &stroke : strokes)
            if (stroke.wall())
                walls.push_back(stroke);
        REQUIRE(walls.size() == 25);
        const Vec2d middle{std::max_element(walls.begin(), walls.end(),
            [](const Stroke &a, const Stroke &b) { return a.size() < b.size(); })->middle()};
        const auto row_of = [&](const Stroke &stroke) {
            if (stroke.size() > 20.)
                return 0;
            for (std::size_t hole{0}; hole < centres.size(); ++hole)
                if ((stroke.middle() - middle - centres[hole] + Vec2d{20., 20.}).norm() < 1.)
                    return int(hole) + 1;
            return -1;
        };
        std::vector<int> rows;
        for (std::size_t i{0}; i < walls.size(); ++i) {
            const int row{row_of(walls[i])};
            REQUIRE(row >= 0);
            if (rows.empty() || rows.back() != row)
                rows.push_back(row);
            else
                CHECK_FALSE(walls[i].retracted_before);
        }
        CHECK(rows.size() == 5);
        CHECK(std::set<int>(rows.begin(), rows.end()).size() == 5);
        CHECK(rows.front() == 0);
    }
    check_lowered_clear(made.gcode, 0.825);
}

TEST_CASE("Arachne3D2 relay: copies, a moved object, supports, ironing, two passes, arcs, two extruders",
    "[Arachne3D2][Relay]")
{
    const Items items{with(base, relay)};
    SECTION("supports, ironing, two-pass bridge, arcs, one-line top") {
        for (const Items &more : {Items{{"support_material", "1"}}, Items{{"ironing", "1"}},
                 Items{{"two_pass_bridge_scope", "bridge_infill_and_perims"}},
                 Items{{"arc_fitting", "emit_center"}}, Items{{"top_one_perimeter_type", "topmost"}},
                 Items{{"infill_every_layers", "2"}}, Items{{"infill_first", "1"}},
                 Items{{"perimeter_generator", "classic"}}, Items{{"external_perimeter_sublayers", "2"}},
                 Items{{"hole_walls_order", "at_infill"}}}) {
            CAPTURE(more.front().first, more.front().second);
            Made made;
            CHECK_NOTHROW(made = print_of(with(items, more), mushroom()));
            CHECK_FALSE(told(made).empty());
        }
    }
    SECTION("two extruders") {
        const Made made{print_of(with(items, {{"nozzle_diameter", "0.4,0.4"}, {"infill_extruder", "2"}}),
            make_cube(20., 20., 2.))};
        CHECK(tells(made, name_of(Reason::OtherFirst)));
    }
    SECTION("copies and a moved object") {
        auto sliced{processed(items, make_cube(20., 20., 2.))};
        ModelInstance *copy{sliced->model.objects.front()->add_instance()};
        copy->set_offset(sliced->model.objects.front()->instances.front()->get_offset() + Vec3d{30., 0., 0.});
        sliced->print.apply(sliced->model, sliced->config);
        const Made  two{exported(*sliced)};
        const auto  layers{by_layer(two.gcode)};
        std::size_t walls{0};
        for (const Stroke &stroke : layers.at(3))
            walls += stroke.wall();
        CHECK(walls == 10);

        auto moved{processed(items, make_cube(20., 20., 2.))};
        exported(*moved);
        moved->model.objects.front()->instances.front()->set_offset(X, 130.);
        moved->print.apply(moved->model, moved->config);
        const Made after{exported(*moved)};
        auto       fresh{placed(items, make_cube(20., 20., 2.))};
        fresh->model.objects.front()->instances.front()->set_offset(X, 130.);
        fresh->print.apply(fresh->model, fresh->config);
        CHECK(RouteTest::body_of(after.gcode) == RouteTest::body_of(exported(*fresh).gcode));
    }
}

TEST_CASE("Arachne3D2 relay: the report counts the stops of the G-code, each with a reason", "[Arachne3D2][Relay]")
{
    const Made made{print_of(with(base, relay), RouteTest::Parts::plate(30., 20., {{{8., 10.}, 4.}}, 2.))};
    std::istringstream in{made.gcode};
    const auto         counted{RouteTest::Account::today_of(in)};
    const std::string  text{told(made)};
    const std::size_t  at{text.find("Stops: ")};
    REQUIRE(at != std::string::npos);
    CHECK(std::stoul(text.substr(at + 7)) == counted.stops);
    CHECK_FALSE(tells(made, std::string{" x "} + name_of(Reason::Other)));
    CHECK_FALSE(tells(made, std::string{" x "} + name_of(Reason::AsToday)));
}

TEST_CASE("Arachne3D2 relay: an arc of a wall is judged along the arc, not along its chord", "[Arachne3D2][Relay]")
{
    const Items arcs{with(with(base, relay), {{"arc_fitting", "emit_center"}})};
    {
        // A thin ring round a box: it has no infill and stays at full height, far from the box. Its arcs are long.
        TriangleMesh ringed{RouteTest::Parts::tube(15., 13., 2.)};
        TriangleMesh inside{cube(10., 2.)};
        inside.translate(-5.f, -5.f, 0.f);
        ringed.merge(inside);
        const Made made{print_of(arcs, ringed)};
        CHECK(lowered_walls(by_layer(made.gcode).at(3)) > 0);
        CHECK_FALSE(tells(made, name_of(Reason::LowNear)));
    }
    // A box 0.3 mm inside the ring: a flat of 2 mm beside the box's low laps
    // would hit the ring's wall, which is printed first. The seam at the rear, away from the box.
    TriangleMesh close{RouteTest::Parts::tube(15., 13., 2.)};
    TriangleMesh box{make_cube(10., 4., 2.)};
    box.translate(-12.7f, -2.f, 0.f);
    close.merge(box);
    const Made made{print_of(with(arcs, {{"nozzle_flat_diameter", "2"}, {"seam_position", "rear"}}), close)};
    CHECK(lowered_walls(by_layer(made.gcode).at(3)) == 0);
    CHECK(tells(made, name_of(Reason::LowNear)));
    // With the flat of 1 mm the same box is far enough.
    const Made narrow{print_of(with(arcs, {{"seam_position", "rear"}}), close)};
    CHECK(lowered_walls(by_layer(narrow.gcode).at(3)) > 0);
}

TEST_CASE("Arachne3D2 relay: settings of the inner seams are named where a wall is printed in laps",
    "[Arachne3D2][Relay]")
{
    const TriangleMesh box{make_cube(20., 20., 2.)}, thin{RouteTest::Parts::tube(15., 13., 2.)};
    const auto         label = [](const char *key) { return "'" + print_config_def.get(key)->label + "'"; };
    const std::vector<std::pair<const char *, Items>> cases{
        {"staggered_inner_seams", {{"staggered_inner_seams", "1"}}},
        {"internal_seam_offset", {{"internal_seam_offset", "5"}}},
        {"scarf_seam_on_inner_perimeters",
            {{"scarf_seam_placement", "everywhere"}, {"scarf_seam_on_inner_perimeters", "1"}}}};
    for (const auto &[key, items] : cases) {
        CAPTURE(key);
        CHECK(tells(print_of(with(with(base, relay), items), box), label(key)));
        // Not where no wall is printed in laps.
        CHECK_FALSE(tells(print_of(with(with(base, relay), items), thin), label(key)));
    }
    // An offset replaces the staggering; without a scarf the inner walls have none.
    const Made both{print_of(
        with(with(base, relay), {{"staggered_inner_seams", "1"}, {"internal_seam_offset", "5"}}), box)};
    CHECK_FALSE(tells(both, label("staggered_inner_seams")));
    const Made no_scarf{print_of(with(with(base, relay), {{"scarf_seam_on_inner_perimeters", "1"}}), box)};
    CHECK_FALSE(tells(no_scarf, label("scarf_seam_on_inner_perimeters")));
}

TEST_CASE("Arachne3D2 relay: a loop which the seam gap clips away is left out, as the normal print does",
    "[Arachne3D2][Relay]")
{
    const Items gap{with(base, {{"seam_gap_distance", "5"}, {"filament_seam_gap_distance", "5"}})};
    // The outer line of a pin hole, in a wall printed in laps; and the inner lines of a thin pin beside a box.
    TriangleMesh pinned{make_cylinder(1.2, 2.)};
    pinned.translate(-4.f, 5.f, 0.f);
    pinned.merge(cube(10., 2.));
    for (const TriangleMesh &mesh : {RouteTest::Parts::plate(20., 20., {{{10., 10.}, 0.3}}, 2.), pinned}) {
        CHECK_NOTHROW(print_of(gap, mesh));
        Made made;
        CHECK_NOTHROW(made = print_of(with(gap, relay), mesh));
        CHECK(tells(made, "are ordered"));
    }
}

TEST_CASE("Arachne3D2 relay: the outer lines of rows beside each other are printed from the last row back",
    "[Arachne3D2][Relay]")
{
    // A hole 2.7 mm from the plate's edge: its wall and the outline's are one group.
    const Made made{print_of(with(base, relay), RouteTest::Parts::plate(30., 30., {{{24.3, 15.}, 3.}}, 2.))};
    const auto layers{by_layer(made.gcode)};
    for (const int layer : {2, 5, 8}) {
        CAPTURE(layer);
        std::string order;
        for (const Stroke &stroke : layers.at(layer))
            if (stroke.wall()) {
                order += stroke.size() > 20. ? 'O' : 'H';
                order += stroke.z < top_of(layers.at(layer)) - 0.01 ? 'l' :
                    stroke.type == "External perimeter" ? 'F' : 'h';
                order += ' ';
            }
        CHECK(order == "Ol Ol Hl Hl HF OF Oh Oh Hh Hh ");
    }
    check_lowered_clear(made.gcode, 0.825);
}

TEST_CASE("Arachne3D2 relay: where the path is switched off, Arachne 3D climbs as without it",
    "[Arachne3D2][Relay][Climb]")
{
    // The relay reads the plan of the routes, and the routes ask 'Join layers' where to climb.
    const Items climbing{{"perimeters", "3"}, {"perimeter_generator", "arachne_3d"},
        {"continuous_route", "half_height"}, {"layer_height", "0.15"}, {"first_layer_height", "0.2"},
        {"fill_density", "20%"}, {"bottom_solid_layers", "2"}, {"use_relative_e_distances", "1"},
        {"layer_gcode", "G92 E0"}, {"arc_fitting", "emit_center"}, {"retract_length", "0.8"},
        {"retract_before_travel", "1.5"}, {"retract_layer_change", "0"}, {"gcode_resolution", "0.008"},
        {"seam_position", "aligned"}, {"external_perimeter_speed", "30"}, {"machine_max_jerk_z", "2"}};
    const Made without{print_of(climbing, make_cylinder(10., 2.))};
    const Made switched_off{print_of(
        with(climbing, {{"print_path", "arachne3d2"}, {"arachne_3d2_in_range", "0"}}), make_cylinder(10., 2.))};
    REQUIRE(count_with(without.warnings, "of them from the infill onto the wall") == 1);
    CHECK(RouteTest::body_of(switched_off.gcode) == RouteTest::body_of(without.gcode));
}

TEST_CASE("Arachne3D2 relay: a line missing from a layer's path stops the export", "[Arachne3D2][Relay]")
{
    struct Hook
    {
        ~Hook() { Arachne3D2::path_for_test = nullptr; }
    } hook;
    int layers{0};
    Arachne3D2::path_for_test = [&layers](GCode::JoinedPath::LayerPath &path) {
        if (++layers == 4)
            path.pieces.erase(path.pieces.begin());
    };
    auto        sliced{processed(with(base, relay), make_cube(20., 20., 2.))};
    std::string error;
    try {
        Test::gcode(sliced->print);
    } catch (const std::exception &stopped) {
        error = stopped.what();
    }
    CHECK(error.find("Arachne3D") != std::string::npos);
    CHECK(error.find("part.stl") != std::string::npos);
    CHECK(error.find("1.00 mm") != std::string::npos);
    CHECK(error.find("wall") != std::string::npos);
}

// Thin walls left to Half height (plan 2026-12-31-arachne3d2-thin-walls-plan.md, STEP-01).

namespace {

const Items keep_thin{{"arachne_3d2_keep_thin_walls", "1"}};
const std::string left_thin{"(thin wall left to Half height)"};

// A tube of walls and nothing else: 15 layers.
TriangleMesh thin_ring() { return RouteTest::Parts::tube(15., 13.55, 3.); }

// The tube as three lines, with what the one-move layer change inside a thin wall needs, and what a layer change of a
// normal print does.
const Items chained{{"layer_height", "0.2"}, {"first_layer_height", "0.2"}, {"perimeters", "3"}, {"skirts", "0"},
    {"top_solid_layers", "0"}, {"bottom_solid_layers", "0"}, {"fill_density", "0"}, {"top_one_perimeter_type", "none"},
    {"seam_position", "aligned"}, {"perimeter_generator", "arachne_3d"}, {"continuous_route", "half_height"},
    {"continuous_route_thin_wall_order", "crossing"}, {"external_perimeter_extrusion_width", "0.48"},
    {"use_relative_e_distances", "1"}, {"layer_gcode", "G92 E0"}, {"retract_length", "0.8"},
    {"retract_before_travel", "1.5"}, {"retract_layer_change", "1"}, {"wipe", "1"}, {"retract_lift", "0.2"},
    {"machine_max_jerk_z", "2"}, {"gcode_resolution", "0.008"},
    {"continuous_route_seam_without_infill", "layer_end"}};

// The report of 'Join layers'.
std::string joins_told(const Made &made)
{
    for (const std::string &warning : made.warnings)
        if (warning.find("'Join layers'") != std::string::npos)
            return warning;
    return {};
}

} // namespace

TEST_CASE("Arachne3D2 relay: a thin wall is ordered, and with thin walls left to Half height it is not",
    "[Arachne3D2][Relay][ThinWalls]")
{
    const char *generator{GENERATE("classic", "arachne", "arachne_3d")};
    CAPTURE(generator);
    const Items items{with(with(base, half_height), {{"perimeter_generator", generator}})};
    const Made  today{print_of(items, thin_ring())}, ordered{print_of(with(items, relay), thin_ring())};
    const Made  left{print_of(with(with(items, relay), keep_thin), thin_ring())};
    REQUIRE(today.layers == 15);
    // Off: ordered, as before.
    CHECK(tells(ordered, "of 14 layers of part.stl are ordered (14 islands)"));
    CHECK_FALSE(tells(ordered, left_thin));
    // With Classic the routes do not act on this tube: ordered or not, it is the same print.
    if (std::string{generator} != "classic")
        CHECK(RouteTest::body_of(ordered.gcode) != RouteTest::body_of(today.gcode));
    // On: printed as the normal print has it, and counted.
    CHECK(tells(left, "nothing of part.stl is ordered"));
    CHECK(tells(left, "14 islands on 14 layers from 0.40 mm " + left_thin));
    CHECK(RouteTest::body_of(left.gcode) == RouteTest::body_of(today.gcode));
}

// Gap fill is no infill.
TEST_CASE("Arachne3D2 relay: a thin wall with gap fill is a thin wall", "[Arachne3D2][Relay][ThinWalls]")
{
    const Items        items{with(base, {{"perimeter_generator", "classic"}, {"gap_fill_enabled", "1"}})};
    const TriangleMesh ring{RouteTest::Parts::tube(15., 13.3, 3.)};
    const Made         today{print_of(items, ring)}, left{print_of(with(with(items, relay), keep_thin), ring)};
    REQUIRE(today.gcode.find(";TYPE:Gap fill") != std::string::npos);
    REQUIRE(today.gcode.find(";TYPE:Internal infill") == std::string::npos);
    CHECK(tells(left, "14 islands on 14 layers from 0.40 mm " + left_thin));
    CHECK(RouteTest::body_of(left.gcode) == RouteTest::body_of(today.gcode));
}

TEST_CASE("Arachne3D2 relay: with thin walls left to Half height, a part with infill is still ordered",
    "[Arachne3D2][Relay][ThinWalls]")
{
    // The tube, and beside it a box with infill.
    TriangleMesh mesh{thin_ring()};
    TriangleMesh box{cube(10., 3.)};
    box.translate(40.f, -5.f, 0.f); // the tube ends at 15: the middle between the two is clear of both
    mesh.merge(box);
    const Items items{with(base, half_height)};
    const Made  today{print_of(items, mesh)}, made{print_of(with(with(items, relay), keep_thin), mesh)};
    const double middle{middle_x(today.gcode)};
    CHECK(tells(made, "of 14 layers of part.stl are ordered (14 islands)"));
    CHECK(tells(made, "14 islands on 14 layers from 0.40 mm " + left_thin));
    // The box is printed in laps, the tube as the normal print has it.
    const auto lowered_of = [middle](const std::string &gcode, const bool right) {
        std::map<int, std::vector<Stroke>> out{by_layer(gcode)};
        std::size_t                        number{0};
        for (const auto &[layer, strokes] : out) {
            std::vector<Stroke> side;
            for (const Stroke &stroke : strokes)
                if ((stroke.middle().x() > middle) == right)
                    side.push_back(stroke);
            if (layer > 0 && !side.empty())
                number += lowered_walls(side);
        }
        return number;
    };
    CHECK(lowered_of(made.gcode, true) == 14 * 2);
    CHECK(lowered_of(made.gcode, false) == lowered_of(today.gcode, false));
    const std::map<int, std::vector<Stroke>> of_today{by_layer(today.gcode)};
    for (const auto &[layer, strokes] : by_layer(made.gcode)) {
        CAPTURE(layer);
        std::vector<Stroke> left, left_today;
        for (const Stroke &stroke : strokes)
            if (stroke.middle().x() < middle)
                left.push_back(stroke);
        for (const Stroke &stroke : of_today.at(layer))
            if (stroke.middle().x() < middle)
                left_today.push_back(stroke);
        CHECK(wall_prints(left) == wall_prints(left_today));
    }
    check_lowered_clear(made.gcode, 0.825);
}

// The rule which ties islands of one order of Half height together stays.
TEST_CASE("Arachne3D2 relay: a part with infill which shares an order with a thin wall is left with it, and told so",
    "[Arachne3D2][Relay][ThinWalls]")
{
    TriangleMesh mesh{thin_ring()};
    mesh.merge(make_cylinder(13.25, 3.));
    const Items items{with(base, half_height)};
    const Made  today{print_of(items, mesh)};
    const Made  ordered{print_of(with(items, relay), mesh)};
    const Made  left{print_of(with(with(items, relay), keep_thin), mesh)};
    CHECK(tells(ordered, "are ordered (28 islands)"));
    CHECK(tells(left, "14 islands on 14 layers from 0.40 mm " + left_thin));
    CHECK(tells(left, "nothing of part.stl is ordered"));
    // Not told as a thin wall: it has infill.
    CHECK(tells(left, "14 islands on 14 layers from 0.40 mm (beside a thin wall left to Half height)"));
    CHECK(RouteTest::body_of(left.gcode) == RouteTest::body_of(today.gcode));
}

TEST_CASE("Arachne3D2 relay: a thin wall left to Half height is climbed by 'Join layers' as in the normal print",
    "[Arachne3D2][Relay][ThinWalls][Climb]")
{
    const Made today{print_of(chained, thin_ring())};
    const Made ordered{print_of(with(chained, relay), thin_ring())};
    const Made left{print_of(with(with(chained, relay), keep_thin), thin_ring())};
    INFO(joins_told(today));
    INFO(joins_told(left));
    REQUIRE(joins_told(today).find("13 of 14 layer changes") != std::string::npos);
    // Off: the print path orders the walls, so nothing is joined, and that is told.
    CHECK(joins_told(ordered).find("0 of 14 layer changes") != std::string::npos);
    CHECK(joins_told(ordered).find("does not act where the print path Arachne3D") != std::string::npos);
    CHECK(joins_told(left) == joins_told(today));
    CHECK(RouteTest::body_of(left.gcode) == RouteTest::body_of(today.gcode));
}

// A disk with a thin tube on it.
TEST_CASE("Arachne3D2 relay: the layer change above a layer which the path orders is not joined, and told so",
    "[Arachne3D2][Relay][ThinWalls][Climb]")
{
    TriangleMesh mesh{thin_ring()};
    mesh.merge(make_cylinder(15., 0.8));
    const Items items{with(chained, {{"bottom_solid_layers", "4"}})};
    const Made  today{print_of(items, mesh)}, left{print_of(with(with(items, relay), keep_thin), mesh)};
    INFO(joins_told(today));
    INFO(joins_told(left));
    CHECK(tells(left, "are ordered (3 islands)"));
    CHECK(tells(left, "11 islands on 11 layers from 1.00 mm " + left_thin));
    REQUIRE(joins_told(today).find("13 of 14 layer changes") != std::string::npos);
    // The changes into the three ordered layers and into the first thin one above them: not joined, and told so. The
    // ten changes between the thin layers are joined.
    CHECK(joins_told(left).find("10 of 14 layer changes") != std::string::npos);
    CHECK(joins_told(left).find("4 x the print path Arachne3D\xC2\xB2 orders that layer or the one below") !=
        std::string::npos);
}

// STEP-02: infill which is printed with a later layer is infill.
TEST_CASE("Arachne3D2 relay: a wall whose infill comes with a later layer is no thin wall",
    "[Arachne3D2][Relay][ThinWalls]")
{
    const std::pair<std::string, std::string> combined = GENERATE(
        std::pair<std::string, std::string>{"infill_every_layers", "3"},
        std::pair<std::string, std::string>{"automatic_infill_combination", "1"});
    CAPTURE(combined.first);
    const Items        items{with(with(base, half_height), {combined})};
    const TriangleMesh box{make_cube(20., 20., 3.)};
    const Made         today{print_of(items, box)}, ordered{print_of(with(items, relay), box)};
    const Made         kept{print_of(with(with(items, relay), keep_thin), box)};
    // There are layers without infill of their own.
    const auto of_today{by_layer(today.gcode)};
    REQUIRE(std::any_of(of_today.begin(), of_today.end(), [](const auto &layer) {
        return std::none_of(layer.second.begin(), layer.second.end(), [](const Stroke &s) { return s.infill(); });
    }));
    CHECK(tells(kept, "of 14 layers of part.stl are ordered (14 islands)"));
    CHECK_FALSE(tells(kept, left_thin));
    CHECK(tells(kept, "infill is printed with a later layer"));
    CHECK(RouteTest::body_of(kept.gcode) == RouteTest::body_of(ordered.gcode));
    CHECK_FALSE(tells(ordered, "infill is printed with a later layer"));

    // A thin wall beside it is still left.
    TriangleMesh both{thin_ring()};
    TriangleMesh beside{cube(10., 3.)};
    beside.translate(40.f, -5.f, 0.f);
    both.merge(beside);
    const Made mixed{print_of(with(with(items, relay), keep_thin), both)};
    CHECK(tells(mixed, "of 14 layers of part.stl are ordered (14 islands)"));
    CHECK(tells(mixed, "14 islands on 14 layers from 0.40 mm " + left_thin));

    // Around it: one order of Half height, so it is left too, and not told as a thin wall.
    TriangleMesh around{thin_ring()};
    around.merge(make_cylinder(13.25, 3.));
    const Made tied{print_of(with(with(items, relay), keep_thin), around)};
    CHECK(tells(tied, "14 islands on 14 layers from 0.40 mm " + left_thin));
    CHECK(tells(tied, "14 islands on 14 layers from 0.40 mm (beside a thin wall left to Half height)"));
}

// With 0 % infill there is none to come, whatever the combination says.
TEST_CASE("Arachne3D2 relay: without sparse infill a combination keeps no wall from being a thin wall",
    "[Arachne3D2][Relay][ThinWalls]")
{
    const Items items{with(base, {{"fill_density", "0"}, {"infill_every_layers", "3"}})};
    const Made  made{print_of(with(with(items, relay), keep_thin), make_cube(20., 20., 3.))};
    INFO(told(made));
    // Six layers above the first are solid, at the bottom and the top; the eight between hold walls alone.
    CHECK(tells(made, "of 6 layers of part.stl are ordered (6 islands)"));
    CHECK(tells(made, "8 islands on 8 layers from 0.80 mm " + left_thin));
}

// Combination marks the room inside the walls as to be filled later; where no line is ever laid there, it is a thin wall
// all the same.
TEST_CASE("Arachne3D2 relay: room inside a wall which no infill line reaches keeps it a thin wall",
    "[Arachne3D2][Relay][ThinWalls]")
{
    // Two posts of two perimeters with about 4 x 4 mm inside, and lines of the infill 90 mm apart, one of which crosses
    // the middle of the object, between the two.
    const Items items{with(base, {{"perimeters", "2"}, {"fill_density", "1%"}, {"solid_infill_below_area", "0"},
        {"infill_every_layers", "3"}})};
    TriangleMesh posts{make_cube(5.6, 5.6, 3.)};
    TriangleMesh other{make_cube(5.6, 5.6, 3.)};
    other.translate(40.f, 0.f, 0.f);
    posts.merge(other);
    const Made today{print_of(items, posts)};
    const Made kept{print_of(with(with(items, relay), keep_thin), posts)};
    INFO(told(kept));
    REQUIRE(today.gcode.find(";TYPE:Internal infill") == std::string::npos);
    REQUIRE(today.gcode.find(";TYPE:Solid infill") != std::string::npos);
    CHECK(tells(kept, left_thin));
    CHECK_FALSE(tells(kept, "infill is printed with a later layer"));
}

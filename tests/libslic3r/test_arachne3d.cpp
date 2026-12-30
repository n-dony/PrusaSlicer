// Arachne 3D, stage 1: its own skeleton (STEP-10) and wall lines (STEP-11) against Arachne's, on the outlines of
// test_arachne.cpp and on shapes of our own. These are the only thing which notices when upstream changes Arachne:
// if a rebase breaks one, carry the change over into Arachne3D/, do not change the expected value.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "arachne3d_outlines.hpp"
#include "libslic3r/Arachne/BeadingStrategy/BeadingStrategyFactory.hpp"
#include "libslic3r/Arachne/SkeletalTrapezoidation.hpp"
#include "libslic3r/Arachne3D/Skeleton.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Line.hpp"

using namespace Slic3r;
using namespace Arachne3DTest;

namespace {

Polygon polygon_of(const std::vector<Vec2d> &points)
{
    Polygon polygon;
    for (const Vec2d &point : points)
        polygon.points.emplace_back(Point::new_scale(point.x(), point.y()));
    return polygon;
}

Polygon circle(const double radius, const int sides, const bool hole)
{
    std::vector<Vec2d> points;
    for (int i = 0; i < sides; ++i) {
        const double angle{(hole ? -2. : 2.) * M_PI * i / sides};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return polygon_of(points);
}

Polygon star(const int tips, const double outer, const double inner)
{
    std::vector<Vec2d> points;
    for (int i = 0; i < 2 * tips; ++i) {
        const double angle{M_PI * i / tips};
        const double radius{i % 2 == 0 ? outer : inner};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return polygon_of(points);
}

// A wedge along x, its width growing from `from` to `to` over `length`.
Polygon wedge(const double length, const double from, const double to)
{
    return polygon_of({{0., -from / 2.}, {length, -to / 2.}, {length, to / 2.}, {0., from / 2.}});
}

// The outlines of test_arachne.cpp and our own: ring, wedge, box with a hole and star.
std::vector<Outline> outlines()
{
    std::vector<Outline> result{arachne_test_outlines()};
    const coord_t        spacing{scaled<coord_t>(0.407)};
    result.push_back({"ring", {circle(10., 180, false), circle(8.6, 180, true)}, spacing, spacing, 6, 0.2});
    result.push_back({"wide ring", {circle(8., 120, false), circle(4., 120, true)}, spacing, spacing, 4, 0.2});
    result.push_back({"wedge", {wedge(30., 0.3, 3.)}, spacing, spacing, 6, 0.2});
    result.push_back({"box with a hole",
        {polygon_of({{0., 0.}, {12., 0.}, {12., 8.}, {0., 8.}}), polygon_of({{2., 2.}, {2., 5.}, {6., 5.}, {6., 2.}})},
        spacing, spacing, 3, 0.2});
    result.push_back({"star", {star(5, 9., 3.)}, spacing, spacing, 4, 0.2});
    return result;
}

// The settings of the strategy as WallToolPaths::generate() makes it from the default print object settings and a
// 0.4 mm nozzle.
struct Setup
{
    Polygons                    outline;
    Arachne::BeadingStrategyPtr strategy;
    coord_t                     transition_length{scaled<coord_t>(0.4)};
    coord_t                     filter_deviation{scaled<coord_t>(0.1)};

    Setup(const Outline &of, const std::size_t insets)
    {
        const coord_t epsilon{scaled<coord_t>(0.025) / 2 - 1};
        outline = union_(offset(offset(offset(of.polygons, -epsilon), epsilon * 2), -epsilon));
        strategy = Arachne::BeadingStrategyFactory::makeStrategy(of.ext_spacing, of.spacing, transition_length,
            float(10. * M_PI / 180.), true, scaled<coord_t>(0.34), scaled<coord_t>(0.1), 0.6, 0.6, coord_t(2 * insets), 0,
            1);
    }

    template<class Trapezoidation> std::unique_ptr<Trapezoidation> make() const
    {
        return std::make_unique<Trapezoidation>(outline, *strategy, strategy->getTransitioningAngle(),
            scaled<coord_t>(0.8), scaled<coord_t>(100.f), filter_deviation, transition_length);
    }
};

std::vector<Arachne::VariableWidthLines> arachne_lines(const Setup &setup)
{
    std::vector<Arachne::VariableWidthLines> lines;
    setup.make<Arachne::SkeletalTrapezoidation>()->generateToolpaths(lines);
    return lines;
}

Arachne3D::SkeletonLines lines_with_pieces(const Setup &setup)
{
    // 0.02 mm: how near to half of both widths two lines are which the geometry alone says lie side by side.
    return setup.make<Arachne3D::Skeleton>()->generate_lines(scaled<coord_t>(0.02));
}

// The numbers of walls which each outline is tried with: one to six, and its own.
std::set<std::size_t> insets_of(const Outline &outline) { return {1, 2, 3, 4, 5, 6, outline.insets}; }

double width_at(const Arachne3D::Piece &piece, const double along)
{
    return unscale<double>(piece.from_width) * (1. - along) + unscale<double>(piece.to_width) * along;
}

Vec2d point_at(const Arachne3D::Piece &piece, const double along)
{
    return unscaled<double>(piece.from) * (1. - along) + unscaled<double>(piece.to) * along;
}

// The nearest place of the piece: where along it, and the distance.
std::pair<double, double> nearest(const Arachne3D::Piece &piece, const Vec2d &point)
{
    const Vec2d  from{unscaled<double>(piece.from)};
    const Vec2d  along{unscaled<double>(piece.to) - from};
    const double length2{along.squaredNorm()};
    const double at{length2 > 0. ? std::clamp((point - from).dot(along) / length2, 0., 1.) : 0.};
    return {at, (from + along * at - point).norm()};
}

double length_of(const Arachne3D::Piece &piece) { return unscale<double>((piece.to - piece.from).cast<double>().norm()); }

// Whether `other` is listed where the piece is at `along`.
bool beside_at(const Arachne3D::Piece &piece, const std::size_t other, const double along)
{
    const auto is = [other, along](const Arachne3D::Neighbour &neighbour) {
        return neighbour.piece == other && along >= neighbour.begin - 0.01 && along <= neighbour.end + 0.01;
    };
    return std::any_of(piece.outward.begin(), piece.outward.end(), is) ||
        std::any_of(piece.inward.begin(), piece.inward.end(), is);
}

bool has_neighbour(const Arachne3D::Piece &piece, const std::size_t other)
{
    const auto is = [other](const Arachne3D::Neighbour &neighbour) { return neighbour.piece == other; };
    return std::any_of(piece.outward.begin(), piece.outward.end(), is) ||
        std::any_of(piece.inward.begin(), piece.inward.end(), is);
}

} // namespace

TEST_CASE("Arachne 3D skeleton: the lines are Arachne's", "[Arachne3D]")
{
    for (const Outline &outline : outlines())
        for (const std::size_t insets : insets_of(outline)) {
            CAPTURE(outline.name, insets);
            const Setup setup{outline, insets};
            const std::vector<Arachne::VariableWidthLines> expected{arachne_lines(setup)};
            const Arachne3D::SkeletonLines                 made{lines_with_pieces(setup)};
            REQUIRE(made.toolpaths.size() == expected.size());
            REQUIRE(made.pieces_of.size() == expected.size());
            for (std::size_t inset = 0; inset < expected.size(); ++inset) {
                CAPTURE(inset);
                REQUIRE(made.toolpaths[inset].size() == expected[inset].size());
                REQUIRE(made.pieces_of[inset].size() == expected[inset].size());
                for (std::size_t i = 0; i < expected[inset].size(); ++i) {
                    const Arachne::ExtrusionLine &is{made.toolpaths[inset][i]};
                    const Arachne::ExtrusionLine &was{expected[inset][i]};
                    CHECK(is.inset_idx == was.inset_idx);
                    CHECK(is.is_odd == was.is_odd);
                    CHECK(is.is_closed == was.is_closed);
                    CHECK(is.junctions == was.junctions);
                }
            }
        }
}

TEST_CASE("Arachne 3D skeleton: every stretch of a line is a piece", "[Arachne3D]")
{
    for (const Outline &outline : outlines()) {
        CAPTURE(outline.name);
        const Arachne3D::SkeletonLines made{lines_with_pieces(Setup{outline, outline.insets})};
        REQUIRE_FALSE(made.pieces.empty());
        std::vector<int>               used(made.pieces.size(), 0);
        for (std::size_t inset = 0; inset < made.toolpaths.size(); ++inset)
            for (std::size_t i = 0; i < made.toolpaths[inset].size(); ++i) {
                const auto &junctions{made.toolpaths[inset][i].junctions};
                const auto &pieces{made.pieces_of[inset][i]};
                REQUIRE(pieces.size() + 1 == junctions.size());
                for (std::size_t k = 0; k < pieces.size(); ++k) {
                    const Arachne3D::Piece &piece{made.pieces.at(pieces[k])};
                    ++used[pieces[k]];
                    CHECK(piece.inset == inset);
                    // A stretch ends within 10 microns of its piece's ends, either way round.
                    const auto apart = [](const Point &a, const Point &b) { return (a - b).cast<double>().norm(); };
                    const double straight{std::max(apart(junctions[k].p, piece.from), apart(junctions[k + 1].p, piece.to))};
                    const double turned{std::max(apart(junctions[k].p, piece.to), apart(junctions[k + 1].p, piece.from))};
                    CHECK(std::min(straight, turned) <= scaled<double>(0.0101));
                }
            }
        // Each piece is one stretch of one line.
        CHECK(std::all_of(used.begin(), used.end(), [](const int times) { return times == 1; }));
    }
}

TEST_CASE("Arachne 3D skeleton: neighbours are mutual", "[Arachne3D]")
{
    for (const Outline &outline : outlines())
        for (const std::size_t insets : insets_of(outline)) {
            CAPTURE(outline.name, insets);
            const Arachne3D::SkeletonLines made{lines_with_pieces(Setup{outline, insets})};
            REQUIRE_FALSE(made.pieces.empty());
            std::size_t                    alone{0}, links{0};
            for (std::size_t i = 0; i < made.pieces.size(); ++i)
                for (const auto *side : {&made.pieces[i].outward, &made.pieces[i].inward})
                    for (const Arachne3D::Neighbour &neighbour : *side) {
                        ++links;
                        REQUIRE(neighbour.piece < made.pieces.size());
                        CHECK(neighbour.piece != i);
                        CHECK(neighbour.begin >= 0.);
                        CHECK(neighbour.end <= 1.);
                        CHECK(neighbour.begin <= neighbour.end);
                        if (!has_neighbour(made.pieces[neighbour.piece], i))
                            ++alone;
                    }
            CHECK(alone == 0);
            // The pieces of the small rings have none.
            for (const Arachne3D::Piece &piece : made.pieces)
                if (piece.no_quad)
                    CHECK(piece.outward.size() + piece.inward.size() == 0);
            // A shape with two lines or more beside each other has links.
            if (insets >= 2 && made.toolpaths.size() >= 2)
                CHECK(links > 0);
        }
}

TEST_CASE("Arachne 3D skeleton: neighbours lie beside each other, by the geometry", "[Arachne3D]")
{
    std::size_t              listed{0}, crossed{0}, measured{0}, converging{0}, changing{0}, wanted{0}, missed{0};
    std::vector<std::string> wrong, unlisted;
    for (const Outline &outline : outlines()) {
        CAPTURE(outline.name);
        const Arachne3D::SkeletonLines made{lines_with_pieces(Setup{outline, outline.insets})};
        const auto printed = [](const Arachne3D::Piece &piece) {
            return !piece.is_contour() && !piece.no_quad && !piece.transition && length_of(piece) >= 0.05;
        };
        const auto direction = [](const Arachne3D::Piece &piece) {
            return Vec2d{(point_at(piece, 1.) - point_at(piece, 0.)).normalized()};
        };
        const auto text = [&outline, &made](const std::size_t i, const std::size_t j, const double distance) {
            const Arachne3D::Piece &a{made.pieces[i]}, &b{made.pieces[j]};
            const Vec2d             at{point_at(a, 0.5)};
            return outline.name + ": " + std::to_string(i) + " (inset " + std::to_string(a.inset) + (a.odd ? ", middle" : "") +
                ", " + std::to_string(length_of(a)) + " mm) and " + std::to_string(j) + " (inset " + std::to_string(b.inset) +
                (b.odd ? ", middle" : "") + ", " + std::to_string(length_of(b)) + " mm) at " + std::to_string(at.x()) + ' ' +
                std::to_string(at.y()) + ", " + std::to_string(distance) + " mm apart";
        };
        for (std::size_t i = 0; i < made.pieces.size(); ++i) {
            const Arachne3D::Piece &piece{made.pieces[i]};
            if (!printed(piece))
                continue;
            for (const auto *side : {&piece.outward, &piece.inward})
                for (const Arachne3D::Neighbour &neighbour : *side) {
                    const Arachne3D::Piece &other{made.pieces[neighbour.piece]};
                    if (!printed(other) || neighbour.end - neighbour.begin < 0.5)
                        continue;
                    const double along{0.5 * (neighbour.begin + neighbour.end)};
                    const Vec2d  here{point_at(piece, along)};
                    const auto [at, distance]{nearest(other, here)};
                    ++listed;
                    // No other line runs between the two.
                    const Vec2d there{point_at(other, at)};
                    for (std::size_t j = 0; j < made.pieces.size(); ++j) {
                        const Arachne3D::Piece &third{made.pieces[j]};
                        if (j == i || j == neighbour.piece || third.is_contour() || third.no_quad)
                            continue;
                        const Vec2d a{point_at(third, 0.)}, b{point_at(third, 1.)};
                        const auto  turn = [](const Vec2d &o, const Vec2d &p, const Vec2d &q) {
                            return (p.x() - o.x()) * (q.y() - o.y()) - (p.y() - o.y()) * (q.x() - o.x());
                        };
                        if (turn(here, there, a) * turn(here, there, b) < 0. && turn(a, b, here) * turn(a, b, there) < 0. &&
                            nearest(third, here).second > 0.02 && nearest(third, there).second > 0.02) {
                            ++crossed;
                            wrong.push_back("a line between " + text(i, neighbour.piece, distance));
                            break;
                        }
                    }
                    // Lines which run side by side at steady widths are half of both widths apart. Not so where they
                    // converge (corners, ends and forks of the skeleton) and where a width changes along a piece.
                    const bool parallel{std::abs(direction(piece).dot(direction(other))) > std::cos(5. * M_PI / 180.)};
                    const bool steady{std::abs(piece.from_width - piece.to_width) <= scaled<coord_t>(0.01) &&
                        std::abs(other.from_width - other.to_width) <= scaled<coord_t>(0.01)};
                    if (!parallel) {
                        ++converging;
                        continue;
                    }
                    if (!steady) {
                        ++changing;
                        continue;
                    }
                    if (at <= 0.01 || at >= 0.99)
                        continue;
                    ++measured;
                    const double half{0.5 * (width_at(piece, along) + width_at(other, at))};
                    // Straight across, or end to end: round a reflex corner the two are chords of two arcs about it,
                    // which are nearer to each other in the middle than the arcs are.
                    const auto ends = [&piece, &other](const bool turned) {
                        return std::max(std::abs((point_at(piece, 0.) - point_at(other, turned ? 1. : 0.)).norm() -
                                            0.5 * (width_at(piece, 0.) + width_at(other, turned ? 1. : 0.))),
                            std::abs((point_at(piece, 1.) - point_at(other, turned ? 0. : 1.)).norm() -
                                0.5 * (width_at(piece, 1.) + width_at(other, turned ? 0. : 1.))));
                    };
                    if (std::abs(distance - half) > 0.02 && std::min(ends(false), ends(true)) > 0.02)
                        wrong.push_back("wrong distance: " + text(i, neighbour.piece, distance) + ", widths ask " +
                            std::to_string(half));
                }
            // What the geometry finds half of both widths away, straight across, is listed.
            const Vec2d middle{point_at(piece, 0.5)};
            for (std::size_t j = 0; j < made.pieces.size(); ++j) {
                const Arachne3D::Piece &other{made.pieces[j]};
                if (j == i || !printed(other))
                    continue;
                const auto [at, distance]{nearest(other, middle)};
                const Vec2d other_direction{direction(other)};
                if (at <= 0.1 || at >= 0.9 ||
                    std::abs(distance - 0.5 * (width_at(piece, 0.5) + width_at(other, at))) > 0.02 ||
                    std::abs(direction(piece).x() * other_direction.y() - direction(piece).y() * other_direction.x()) > 0.1)
                    continue;
                ++wanted;
                if (!has_neighbour(piece, j)) {
                    ++missed;
                    unlisted.push_back(text(i, j, distance));
                }
            }
        }
    }
    const auto lines = [](const std::vector<std::string> &of) {
        std::string all;
        for (const std::string &line : of)
            all += line + "\n";
        return all;
    };
    CAPTURE(listed, measured, converging, changing, wanted, missed);
    {
        INFO(lines(wrong));
        CHECK(crossed == 0);
        CHECK(wrong.empty());
    }
    {
        INFO(lines(unlisted));
        CHECK(missed == 0);
    }
    CHECK(measured > 1000);
    CHECK(wanted > 1000);
}

TEST_CASE("Arachne 3D skeleton: the neighbours of a wall which grows from one line to five", "[Arachne3D]")
{
    const coord_t spacing{scaled<coord_t>(0.407)};
    const Outline outline{"wedge", {wedge(60., 0.4, 2.1)}, spacing, spacing, 6, 0.2};
    const Arachne3D::SkeletonLines made{lines_with_pieces(Setup{outline, outline.insets})};

    std::set<std::size_t> counts;
    std::size_t           stations{0};
    for (double x = 1.; x < 59.; x += 0.37) {
        // The pieces which cross the station, from one side of the wedge to the other.
        std::vector<std::pair<double, std::size_t>> across;
        std::map<std::size_t, double>               place;
        bool transition{false};
        for (std::size_t i = 0; i < made.pieces.size(); ++i) {
            const Arachne3D::Piece &piece{made.pieces[i]};
            const double a{unscale<double>(piece.from.x())}, b{unscale<double>(piece.to.x())};
            if (piece.is_contour() || (a - x) * (b - x) > 0. || a == b)
                continue;
            const double along{(x - a) / (b - a)};
            across.emplace_back(point_at(piece, along).y(), i);
            place[i] = along;
            transition = transition || piece.transition;
        }
        if (transition || across.empty())
            continue;
        std::sort(across.begin(), across.end());
        ++stations;
        counts.insert(across.size());
        CAPTURE(x, across.size());
        // Each lies beside the next one here, and beside no other.
        for (std::size_t i = 0; i < across.size(); ++i)
            for (std::size_t j = i + 1; j < across.size(); ++j)
                CHECK(beside_at(made.pieces[across[i].second], across[j].second, place[across[i].second]) ==
                    (j == i + 1));
    }
    CHECK(stations > 80);
    for (const std::size_t count : {1, 2, 3, 4, 5})
        CHECK(counts.count(count) == 1);
}

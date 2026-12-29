// Arachne 3D, stage 1: the finished wall lines (STEP-11) against Arachne::WallToolPaths. See test_arachne3d.cpp: if a
// rebase of upstream breaks the comparison, carry the change over into Arachne3D/, do not change the expected value.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "arachne3d_outlines.hpp"
#include "libslic3r/Arachne/WallToolPaths.hpp"
#include "libslic3r/Arachne3D/WallLines.hpp"
#include "libslic3r/PrintConfig.hpp"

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

// The outlines of test_arachne.cpp and our own: ring, wedge, box with a hole, star, a comb of thin teeth.
std::vector<Outline> outlines()
{
    std::vector<Outline> result{arachne_test_outlines()};
    const coord_t        spacing{scaled<coord_t>(0.407)};
    const coord_t        outer{scaled<coord_t>(0.419)};
    result.push_back({"ring", {circle(10., 180, false), circle(8.6, 180, true)}, outer, spacing, 6, 0.15});
    result.push_back({"wide ring", {circle(8., 120, false), circle(4., 120, true)}, outer, spacing, 4, 0.15});
    result.push_back({"wedge", {polygon_of({{0., -0.15}, {30., -1.5}, {30., 1.5}, {0., 0.15}})}, outer, spacing, 6, 0.15});
    result.push_back({"box with a hole",
        {polygon_of({{0., 0.}, {12., 0.}, {12., 8.}, {0., 8.}}), polygon_of({{2., 2.}, {2., 5.}, {6., 5.}, {6., 2.}})},
        outer, spacing, 3, 0.15});
    result.push_back({"star", {star(5, 9., 3.)}, outer, spacing, 4, 0.15});
    result.push_back({"comb", {polygon_of({{0., 0.}, {10., 0.}, {10., 3.}, {8.8, 3.}, {8.8, 6.}, {8.3, 6.}, {8.3, 3.},
        {6.1, 3.}, {6.1, 6.}, {5.2, 6.}, {5.2, 3.}, {3.05, 3.}, {3., 6.}, {2.95, 3.}, {0., 3.}})},
        outer, spacing, 3, 0.15});
    return result;
}

std::set<std::size_t> insets_of(const Outline &outline) { return {0, 1, 2, 3, 4, 5, 6, outline.insets}; }

// The default print object settings and the same with other values of those Arachne reads.
std::vector<PrintObjectConfig> object_configs()
{
    PrintObjectConfig other{PrintObjectConfig::defaults()};
    other.wall_distribution_count.value  = 3;
    other.min_bead_width                 = ConfigOptionFloatOrPercent(0.12, false);
    other.min_feature_size               = ConfigOptionFloatOrPercent(0.1, false);
    other.wall_transition_angle.value    = 25.;
    other.wall_transition_length         = ConfigOptionFloatOrPercent(0.9, false);
    other.wall_transition_filter_deviation = ConfigOptionFloatOrPercent(0.02, false);
    return {PrintObjectConfig::defaults(), other};
}

Arachne3D::WallLines made_lines(const Outline &outline, const std::size_t insets, const PrintObjectConfig &config)
{
    return Arachne3D::wall_lines(outline.polygons, outline.ext_spacing, outline.spacing, insets, 0, outline.layer_height,
        config, PrintConfig::defaults(), scaled<coord_t>(0.02));
}

bool mutual(const std::vector<Arachne3D::Piece> &pieces)
{
    for (std::size_t i = 0; i < pieces.size(); ++i)
        for (const auto *side : {&pieces[i].outward, &pieces[i].inward})
            for (const Arachne3D::Neighbour &neighbour : *side) {
                const Arachne3D::Piece &other{pieces.at(neighbour.piece)};
                const auto is = [i](const Arachne3D::Neighbour &back) { return back.piece == i; };
                if (std::none_of(other.outward.begin(), other.outward.end(), is) &&
                    std::none_of(other.inward.begin(), other.inward.end(), is))
                    return false;
            }
    return true;
}

double apart(const Point &a, const Point &b) { return (a - b).cast<double>().norm(); }

double distance_to_line(const Arachne3D::Line &line, const Point &point)
{
    double nearest{std::numeric_limits<double>::max()};
    for (std::size_t i = 0; i + 1 < line.size(); ++i) {
        const Vec2d from{line[i].p.cast<double>()};
        const Vec2d along{line[i + 1].p.cast<double>() - from};
        const double length2{along.squaredNorm()};
        const double at{length2 > 0. ? std::clamp((point.cast<double>() - from).dot(along) / length2, 0., 1.) : 0.};
        nearest = std::min(nearest, (from + along * at - point.cast<double>()).norm());
    }
    return nearest;
}

} // namespace

TEST_CASE("Arachne 3D wall lines: the lines are those of WallToolPaths", "[Arachne3D]")
{
    for (const Outline &outline : outlines())
        for (const std::size_t insets : insets_of(outline))
            for (const PrintObjectConfig &config : object_configs()) {
                CAPTURE(outline.name, insets, config.wall_distribution_count.value);
                Arachne::WallToolPaths arachne(outline.polygons, outline.ext_spacing, outline.spacing, insets, 0,
                    outline.layer_height, config, PrintConfig::defaults());
                const std::vector<Arachne::VariableWidthLines> expected{arachne.getToolPaths()};
                const Polygons expected_contour{arachne.getInnerContour()};
                const Arachne3D::WallLines made{made_lines(outline, insets, config)};

                REQUIRE(made.toolpaths.size() == expected.size());
                for (std::size_t inset = 0; inset < expected.size(); ++inset) {
                    CAPTURE(inset);
                    REQUIRE(made.toolpaths[inset].size() == expected[inset].size());
                    for (std::size_t i = 0; i < expected[inset].size(); ++i) {
                        const Arachne::ExtrusionLine &is{made.toolpaths[inset][i]};
                        const Arachne::ExtrusionLine &was{expected[inset][i]};
                        CHECK(is.inset_idx == was.inset_idx);
                        CHECK(is.is_odd == was.is_odd);
                        CHECK(is.is_closed == was.is_closed);
                        CHECK(is.junctions == was.junctions);
                    }
                }
                CHECK(made.inner_contour == expected_contour);
            }
}

TEST_CASE("Arachne 3D wall lines: each stretch keeps its piece through stitching", "[Arachne3D]")
{
    std::size_t closed{0}, turned{0}, checked{0};
    for (const Outline &outline : outlines()) {
        CAPTURE(outline.name);
        const Arachne3D::WallLines made{made_lines(outline, outline.insets, PrintObjectConfig::defaults())};
        REQUIRE(made.raw.size() == made.toolpaths.size());
        std::vector<int> used(made.pieces.size(), 0);
        for (std::size_t inset = 0; inset < made.raw.size(); ++inset) {
            REQUIRE(made.raw[inset].size() == made.toolpaths[inset].size());
            for (const Arachne3D::Line &line : made.raw[inset]) {
                closed += line.is_closed;
                REQUIRE(line.size() >= 2);
                CHECK(line.front().before == Arachne3D::Junction::no_piece);
                CHECK(line.back().after == Arachne3D::Junction::no_piece);
                for (std::size_t k = 0; k + 1 < line.size(); ++k) {
                    CHECK(line[k].after == line[k + 1].before);
                    const std::size_t number{line[k].after};
                    if (number == Arachne3D::Junction::no_piece) {
                        // Added by the stitching: no longer than a line is wide.
                        CHECK(apart(line[k].p, line[k + 1].p) <= double(outline.spacing));
                        continue;
                    }
                    const Arachne3D::Piece &piece{made.pieces.at(number)};
                    ++used[number];
                    ++checked;
                    const double straight{std::max(apart(line[k].p, piece.from), apart(line[k + 1].p, piece.to))};
                    const double other_way{std::max(apart(line[k].p, piece.to), apart(line[k + 1].p, piece.from))};
                    CHECK(std::min(straight, other_way) <= scaled<double>(0.0201));
                    turned += other_way < straight;
                }
            }
        }
        CHECK(std::all_of(used.begin(), used.end(), [](const int times) { return times <= 1; }));
    }
    CHECK(checked > 2000);
    CHECK(closed > 40);
    // Lines were turned round on the way, so the test means something.
    CHECK(turned > 0);
}

TEST_CASE("Arachne 3D wall lines: neighbours are mutual, on the right side, and none is left of a removed line",
          "[Arachne3D]")
{
    for (const Outline &outline : outlines())
        for (const std::size_t insets : insets_of(outline)) {
            CAPTURE(outline.name, insets);
            const Arachne3D::WallLines made{made_lines(outline, insets, PrintObjectConfig::defaults())};
            // Without walls there is nothing to say.
            REQUIRE(made.pieces.empty() == (insets == 0));
            CHECK(mutual(made.pieces));
            std::vector<char> in_a_line(made.pieces.size(), 0);
            for (const auto &inset : made.raw)
                for (const Arachne3D::Line &line : inset)
                    for (const Arachne3D::Junction &junction : line.junctions)
                        if (junction.after != Arachne3D::Junction::no_piece)
                            in_a_line[junction.after] = 1;
            std::size_t dangling{0}, wrong_side{0};
            for (std::size_t i = 0; i < made.pieces.size(); ++i) {
                const Arachne3D::Piece &piece{made.pieces[i]};
                for (const Arachne3D::Neighbour &neighbour : piece.outward) {
                    const Arachne3D::Piece &other{made.pieces[neighbour.piece]};
                    dangling += !other.is_contour() && !in_a_line[neighbour.piece];
                    // Towards the outline lies the wall before this one.
                    wrong_side += in_a_line[i] && !other.is_contour() && !piece.transition && other.inset + 1 != piece.inset;
                }
                for (const Arachne3D::Neighbour &neighbour : piece.inward) {
                    const Arachne3D::Piece &other{made.pieces[neighbour.piece]};
                    dangling += !other.is_contour() && !in_a_line[neighbour.piece];
                    // Away from it the next one, or across the skeleton the same or the middle line.
                    wrong_side += in_a_line[i] && !other.is_contour() && !piece.transition && !other.transition &&
                        other.inset + 1 < piece.inset;
                }
            }
            CHECK(dangling == 0);
            CHECK(wrong_side == 0);
        }
}

TEST_CASE("Arachne 3D wall lines: the simplified line stays at the unsimplified one", "[Arachne3D]")
{
    double farthest{0.};
    for (const Outline &outline : outlines()) {
        CAPTURE(outline.name);
        const Arachne3D::WallLines made{made_lines(outline, outline.insets, PrintObjectConfig::defaults())};
        REQUIRE_FALSE(made.raw.empty());
        for (std::size_t inset = 0; inset < made.raw.size(); ++inset)
            for (std::size_t i = 0; i < made.raw[inset].size(); ++i) {
                const Arachne3D::Line &line{made.raw[inset][i]};
                const Arachne::ExtrusionLine &simplified{made.toolpaths[inset][i]};
                CHECK(simplified.size() <= line.size());
                for (const Arachne::ExtrusionJunction &junction : simplified)
                    farthest = std::max(farthest, unscale<double>(distance_to_line(line, junction.p)));
            }
    }
    INFO("farthest " << farthest << " mm");
    // meshfix_maximum_deviation of Arachne, and what an intersection which replaces a point may add to it.
    CHECK(farthest <= 2. * unscale<double>(Arachne::meshfix_maximum_deviation));
}

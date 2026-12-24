#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <libslic3r/GCode/SeamNearestHold.hpp>

using namespace Slic3r;
using namespace Slic3r::Seams;

namespace {

constexpr double max_distance{5.0};
constexpr double max_detour{1.0};

struct Outline
{
    std::vector<Vec2d> positions;
    std::vector<Perimeters::AngleType> angle_types;
    std::vector<Perimeters::PointType> point_types;
    std::vector<Perimeters::PointClassification> classifications;
    bool is_hole{false};

    void add(const Vec2d &position, const Perimeters::AngleType angle_type)
    {
        positions.push_back(position);
        angle_types.push_back(angle_type);
        point_types.push_back(Perimeters::PointType::common);
        classifications.push_back(Perimeters::PointClassification::common);
    }

    std::size_t index_of(const Vec2d &position) const
    {
        const auto found{std::find_if(positions.begin(), positions.end(), [&](const Vec2d &point) {
            return (point - position).norm() < 1e-6;
        })};
        REQUIRE(found != positions.end());
        return std::distance(positions.begin(), found);
    }
};

// Square with 1 mm spaced points. Contours are counter-clockwise, holes clockwise.
// The point list starts at the corner `start_corner`.
Outline square(const Vec2d &min, const double size, const bool is_hole = false, const int start_corner = 2)
{
    std::vector<Vec2d> corners{
        min, min + Vec2d{size, 0}, min + Vec2d{size, size}, min + Vec2d{0, size}};
    if (is_hole)
        std::swap(corners[1], corners[3]);

    Outline result;
    result.is_hole = is_hole;
    const int steps{static_cast<int>(std::lround(size))};
    for (int side{0}; side < 4; ++side) {
        const Vec2d &a{corners[(start_corner + side) % 4]};
        const Vec2d &b{corners[(start_corner + side + 1) % 4]};
        result.add(a, is_hole ? Perimeters::AngleType::convex : Perimeters::AngleType::concave);
        for (int step{1}; step < steps; ++step)
            result.add(a + (b - a) * (static_cast<double>(step) / steps), Perimeters::AngleType::smooth);
    }
    return result;
}

using Layers = std::vector<std::vector<Perimeters::BoundedPerimeter>>;

void add_layer(Layers &layers, std::vector<Outline> outlines)
{
    const std::size_t layer_index{layers.size()};
    std::vector<Perimeters::BoundedPerimeter> layer;
    for (Outline &outline : outlines) {
        const BoundingBox bounding_box{Seams::Geometry::scaled(outline.positions)};
        layer.push_back(Perimeters::BoundedPerimeter{
            Perimeters::Perimeter{
                0.2 * (layer_index + 1), layer_index, outline.is_hole, std::move(outline.positions),
                std::vector<double>(outline.angle_types.size()), std::move(outline.point_types),
                std::move(outline.classifications), std::move(outline.angle_types)},
            bounding_box});
    }
    layers.push_back(std::move(layer));
}

std::vector<std::vector<SeamPerimeterChoice>> get_seams(Layers &&layers)
{
    return NearestHold::get_object_seams(std::move(layers), max_distance, max_detour);
}

bool is_at(const SeamPerimeterChoice &seam, const Vec2d &position)
{
    INFO("seam " << seam.choice.position.x() << " " << seam.choice.position.y());
    CHECK((seam.choice.position - position).norm() < 1e-6);
    return (seam.choice.position - position).norm() < 1e-6;
}

} // namespace

TEST_CASE("Nearest hold: stacked squares keep one point", "[SeamOffset][Nearest]")
{
    Layers layers;
    for (int i{0}; i < 50; ++i)
        add_layer(layers, {square({20, 20}, 10, false, i % 4)});

    const auto seams{get_seams(std::move(layers))};

    REQUIRE(seams.size() == 50);
    for (std::size_t i{0}; i < seams.size(); ++i) {
        INFO("layer " << i);
        REQUIRE(seams[i].size() == 1);
        REQUIRE(seams[i][0].perimeter.positions.size() == 40);
        REQUIRE(is_at(seams[i][0], {20, 20}));
    }
}

TEST_CASE("Nearest hold: the point below beats the own corner", "[SeamOffset][Nearest]")
{
    Layers layers;
    add_layer(layers, {square({20, 20}, 10)});
    add_layer(layers, {square({17, 20}, 13)});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[1][0], {20, 20});
}

TEST_CASE("Nearest hold: a shifted shape moves the seam no more than the shift", "[SeamOffset][Nearest]")
{
    for (const Vec2d &shift : {Vec2d{0.2, 0}, Vec2d{-0.2, 0}, Vec2d{0, 0.2}}) {
        Layers layers;
        for (int i{0}; i < 50; ++i)
            add_layer(layers, {square(shift * i, 10)});

        const auto seams{get_seams(std::move(layers))};

        REQUIRE(seams.size() == 50);
        is_at(seams[0][0], {0, 0});
        for (std::size_t i{1}; i < seams.size(); ++i) {
            INFO("shift " << shift.x() << " " << shift.y() << ", layer " << i);
            const Vec2d &position{seams[i][0].choice.position};
            REQUIRE((position - seams[i - 1][0].choice.position).norm() <= 0.2 + 1e-6);
            const auto projected{
                Perimeters::project_point_to_perimeter(position, seams[i][0].perimeter)};
            REQUIRE((projected.position - position).norm() < 1e-6);
        }
    }
}

TEST_CASE("Nearest hold: contour and hole do not swap", "[SeamOffset][Nearest]")
{
    Layers layers;
    // The hole seed is its own front-left corner, far from the contour seam.
    add_layer(layers, {square({0, 0}, 10), square({3, 3}, 4, true)});
    // Each outline is now closer to the seam of the other kind.
    add_layer(layers, {square({2.8, 2.8}, 5), square({1, 1}, 8, true)});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[0][0], {0, 0});
    is_at(seams[0][1], {3, 3});
    // The contour follows (0, 0), the hole follows (3, 3).
    is_at(seams[1][0], {2.8, 2.8});
    CHECK(std::abs((seams[1][1].choice.position - Vec2d{3, 3}).norm() - 2.0) < 1e-6);
}

TEST_CASE("Nearest hold: a perimeter appearing higher up gets a seed", "[SeamOffset][Nearest]")
{
    Layers layers;
    for (int i{0}; i < 3; ++i)
        add_layer(layers, {square({0, 0}, 10)});
    for (int i{0}; i < 3; ++i)
        add_layer(layers, {square({0, 0}, 10), square({30, 30}, 10)});
    // Nothing below at all.
    add_layer(layers, {});
    add_layer(layers, {square({1, 1}, 8)});

    const auto seams{get_seams(std::move(layers))};

    REQUIRE(seams.size() == 8);
    is_at(seams[3][1], {30, 30});
    is_at(seams[5][1], {30, 30});
    is_at(seams[5][0], {0, 0});
    CHECK(seams[6].empty());
    is_at(seams[7][0], {1, 1});
}

TEST_CASE("Nearest hold: the seed of a smooth outline faces the front-left", "[SeamOffset][Nearest]")
{
    Outline circle;
    const Vec2d center{20, 20};
    const double radius{5};
    for (int i{0}; i < 72; ++i) {
        const double angle{2.0 * M_PI * i / 72};
        circle.add(center + radius * Vec2d{std::cos(angle), std::sin(angle)}, Perimeters::AngleType::smooth);
    }
    Layers layers;
    add_layer(layers, {circle});

    const auto seams{get_seams(std::move(layers))};

    const Vec2d expected{center - radius / std::sqrt(2.0) * Vec2d{1, 1}};
    CHECK((seams[0][0].choice.position - expected).norm() < 0.1);
}

TEST_CASE("Nearest hold: an enforcer wins", "[SeamOffset][Nearest]")
{
    Outline painted{square({0, 0}, 10)};
    painted.point_types[painted.index_of({10, 10})] = Perimeters::PointType::enforcer;

    Layers layers;
    add_layer(layers, {square({0, 0}, 10)});
    add_layer(layers, {painted});
    add_layer(layers, {square({0, 0}, 10)});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[0][0], {0, 0});
    is_at(seams[1][0], {10, 10});
    is_at(seams[2][0], {10, 10});

    Layers seed_layers;
    add_layer(seed_layers, {painted});
    const auto seed{get_seams(std::move(seed_layers))};
    is_at(seed[0][0], {10, 10});
}

TEST_CASE("Nearest hold: a blocker is left", "[SeamOffset][Nearest]")
{
    Outline painted{square({0, 0}, 10)};
    for (const Vec2d &point : {Vec2d{0, 1}, Vec2d{0, 0}, Vec2d{1, 0}, Vec2d{2, 0}})
        painted.point_types[painted.index_of(point)] = Perimeters::PointType::blocker;

    Layers layers;
    add_layer(layers, {square({0, 0}, 10)});
    add_layer(layers, {painted});

    const auto seams{get_seams(std::move(layers))};

    const SeamPerimeterChoice &seam{seams[1][0]};
    CHECK(seam.perimeter.point_types[seam.choice.previous_index] != Perimeters::PointType::blocker);
    CHECK(seam.perimeter.point_types[seam.choice.next_index] != Perimeters::PointType::blocker);
    is_at(seam, {0, 2});
}

TEST_CASE("Nearest hold: an overhang does not move the seam", "[SeamOffset][Nearest]")
{
    Outline overhanging{square({20, 20}, 10)};
    overhanging.classifications[overhanging.index_of({20, 20})] = Perimeters::PointClassification::overhang;

    Layers layers;
    add_layer(layers, {square({20, 20}, 10)});
    add_layer(layers, {overhanging});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[1][0], {20, 20});
}

TEST_CASE("Nearest hold: degenerate perimeters", "[SeamOffset][Nearest]")
{
    Layers layers;
    layers.emplace_back();
    layers.back().push_back(Perimeters::BoundedPerimeter{
        Perimeters::Perimeter::create_degenerate({}, 0.2, 0), BoundingBox{}});
    add_layer(layers, {square({-2, -2}, 10)});
    layers.emplace_back();
    layers.back().push_back(Perimeters::BoundedPerimeter{
        Perimeters::Perimeter::create_degenerate({{7, 7}, {8, 7}}, 0.6, 2), BoundingBox{}});

    const auto seams{get_seams(std::move(layers))};

    REQUIRE(seams.size() == 3);
    REQUIRE(seams[0].size() == 1);
    // The empty perimeter has no seam to follow.
    is_at(seams[1][0], {-2, -2});
    is_at(seams[2][0], {7, 7});
}

// Bottom chamfer or fillet (growth) and the opposite slope: the seam belongs to the corner, not to the XY point.
TEST_CASE("Nearest hold: a seam on a corner stays on it when the outline grows or shrinks", "[SeamOffset][Nearest]")
{
    for (const bool is_hole : {false, true}) {
        for (const double step : {0.2, -0.2}) {
            Layers layers;
            std::vector<Vec2d> corners;
            for (int i{0}; i < 12; ++i) {
                const double grown{step * std::min(i, 5)};
                corners.emplace_back(-grown, -grown);
                add_layer(layers, {square(corners.back(), 10 + 2 * grown, is_hole)});
            }

            const auto seams{get_seams(std::move(layers))};

            REQUIRE(seams.size() == corners.size());
            for (std::size_t i{0}; i < seams.size(); ++i) {
                INFO("hole " << is_hole << ", step " << step << ", layer " << i);
                REQUIRE(is_at(seams[i][0], corners[i]));
            }
        }
    }
}

TEST_CASE("Nearest hold: a seam off the corners is not snapped to one", "[SeamOffset][Nearest]")
{
    Outline painted{square({0, 0}, 10)};
    painted.point_types[painted.index_of({1, 0})] = Perimeters::PointType::enforcer;

    Layers layers;
    add_layer(layers, {painted});
    // The corner is now 0.5 mm from the seam, on the same edge.
    add_layer(layers, {square({0.5, 0}, 10)});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[0][0], {1, 0});
    is_at(seams[1][0], {1, 0});
}

TEST_CASE("Nearest hold: a smooth curve is not a sharp corner", "[SeamOffset][Nearest]")
{
    // A small circle: every vertex is classified as non-smooth over the arm length, but none is a corner.
    const auto circle{[](const double radius) {
        Outline result;
        for (int i{0}; i < 72; ++i) {
            const double angle{2.0 * M_PI * i / 72};
            result.add(radius * Vec2d{std::cos(angle), std::sin(angle)}, Perimeters::AngleType::concave);
        }
        return result;
    }};
    Layers layers;
    add_layer(layers, {circle(2.0)});
    // Halfway between two vertices of the next outline there is no corner to go to.
    Outline turned;
    for (int i{0}; i < 72; ++i) {
        const double angle{2.0 * M_PI * (i + 0.5) / 72};
        turned.add(2.5 * Vec2d{std::cos(angle), std::sin(angle)}, Perimeters::AngleType::concave);
    }
    add_layer(layers, {turned});

    const auto seams{get_seams(std::move(layers))};

    const Vec2d below{seams[0][0].choice.position};
    const Vec2d projected{Perimeters::project_point_to_perimeter(below, seams[1][0].perimeter).position};
    is_at(seams[1][0], projected);
}

// Overhang and painting limits add points on the edges; near a corner they are classified like the corner.
TEST_CASE("Nearest hold: a point on an edge next to the corner is not taken for it", "[SeamOffset][Nearest]")
{
    Outline grown;
    grown.add({-0.2, -0.2}, Perimeters::AngleType::concave);
    grown.add({0.0, -0.2}, Perimeters::AngleType::concave);
    grown.add({10.2, -0.2}, Perimeters::AngleType::concave);
    grown.add({10.2, 10.2}, Perimeters::AngleType::concave);
    grown.add({-0.2, 10.2}, Perimeters::AngleType::concave);

    Layers layers;
    add_layer(layers, {square({0, 0}, 10)});
    add_layer(layers, {grown});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[1][0], {-0.2, -0.2});
}

TEST_CASE("Nearest hold: a blocked corner is not snapped to", "[SeamOffset][Nearest]")
{
    Outline grown{square({-0.2, -0.2}, 10.4)};
    grown.point_types[grown.index_of({-0.2, -0.2})] = Perimeters::PointType::blocker;

    Layers layers;
    add_layer(layers, {square({0, 0}, 10)});
    add_layer(layers, {grown});

    const auto seams{get_seams(std::move(layers))};

    const SeamPerimeterChoice &seam{seams[1][0]};
    CHECK(seam.perimeter.point_types[seam.choice.previous_index] != Perimeters::PointType::blocker);
    CHECK(seam.perimeter.point_types[seam.choice.next_index] != Perimeters::PointType::blocker);
}

// Two holes 4 mm wide with a 1 mm web: walls which touch must not start at the same place.
TEST_CASE("Nearest hold: a new outline does not follow the seam of its neighbour", "[SeamOffset][Nearest]")
{
    Layers layers;
    for (int i{0}; i < 3; ++i)
        add_layer(layers, {square({5, 0}, 4, true)});
    for (int i{0}; i < 3; ++i)
        add_layer(layers, {square({0, 0}, 4, true), square({5, 0}, 4, true)});

    const auto seams{get_seams(std::move(layers))};

    for (std::size_t i{3}; i < seams.size(); ++i) {
        INFO("layer " << i);
        is_at(seams[i][0], {0, 0});
        is_at(seams[i][1], {5, 0});
    }
}

TEST_CASE("Nearest hold: one seam below is followed by one outline", "[SeamOffset][Nearest]")
{
    Layers layers;
    add_layer(layers, {square({0, 0}, 9)});
    // The outline splits in two; only the part closest to the old seam keeps it, the other is seeded at
    // its own front-left corner, not at the point closest to the old seam.
    add_layer(layers, {square({4.8, -2}, 4), square({0, 0}, 4)});
    // Each part then holds its own seam, and the joined outline takes the closest one.
    add_layer(layers, {square({4.8, -2}, 4), square({0, 0}, 4)});
    add_layer(layers, {square({-0.2, -2.5}, 11)});

    const auto seams{get_seams(std::move(layers))};

    is_at(seams[1][0], {4.8, -2});
    is_at(seams[1][1], {0, 0});
    is_at(seams[2][0], {4.8, -2});
    is_at(seams[2][1], {0, 0});
    is_at(seams[3][0], {-0.2, 0});
}

TEST_CASE("Nearest hold: a plate with many holes", "[SeamOffset][Nearest]")
{
    constexpr int side{20};
    Layers layers;
    for (int layer{0}; layer < 3; ++layer) {
        std::vector<Outline> outlines{square({0, 0}, 5 * side)};
        for (int x{0}; x < side; ++x)
            for (int y{0}; y < side; ++y)
                outlines.push_back(square(Vec2d{5 * x + 1, 5 * y + 1}, 3, true));
        add_layer(layers, std::move(outlines));
    }
    // Every seam below is outside the box of its outline here, and farther from the other boxes.
    std::vector<Outline> shifted{square({0, 0}, 5 * side)};
    for (int x{0}; x < side; ++x)
        for (int y{0}; y < side; ++y)
            shifted.push_back(square(Vec2d{5 * x + 1.8, 5 * y + 1}, 3, true));
    add_layer(layers, std::move(shifted));

    const auto seams{get_seams(std::move(layers))};

    REQUIRE(seams.back().size() == side * side + 1);
    is_at(seams.back()[0], {0, 0});
    for (int x{0}; x < side; ++x) {
        for (int y{0}; y < side; ++y) {
            INFO("hole " << x << " " << y);
            REQUIRE(is_at(seams.back()[1 + x * side + y], {5 * x + 1.8, 5 * y + 1}));
        }
    }
}

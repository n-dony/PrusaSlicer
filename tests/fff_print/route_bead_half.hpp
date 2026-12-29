#ifndef route_bead_half_hpp_
#define route_bead_half_hpp_

// Continuous routes: where the plastic of a path lands on a straight wall which runs along x, for the tests. The two
// models of audit 2026-12-27-044 (bead.cpp and bead2.cpp there). A real nozzle probably lies between them.
//
// - Plan: the wall seen from above. The plastic of each short piece of a move fills the free room nearest to the
//   nozzle first, also ahead of it, up to the nozzle's height, no deeper than a layer and within the flat.
// - Older: every cross-section of the wall is filled by itself, nearest to the nozzle first, so nothing lands ahead.
//
// Plastic once laid does not move, and it does not spread, sag or shrink.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "libslic3r/GCode/RouteDefaults.hpp"

namespace RouteTestHalf {

// mm; z over the bottom of the layer. `section`: mm2, the plastic per mm of the move.
struct BeadMove
{
    double x0, y0, z0, x1, y1, z1, section;
};

// The strip of the wall a line owns: `width` is its spacing.
struct BeadLine
{
    double centre, width; // mm across the wall, mm
};

struct BeadWall
{
    std::vector<BeadLine> lines; // by rising y
    double layer;                // mm
    double from, to;             // mm of wall which are read
    double fill_window{0.};      // mm of wall of a fill value; 0: the usual 0.3
};

struct BeadReading
{
    // Of each line: the lowest share of its strip which is filled over any 0.3 mm of wall, in the lower and in the
    // upper half of the layer.
    struct Line
    {
        double lower, upper;
    };
    std::vector<Line> fill;
    // mm, of the two faces of the wall, means over 0.05 mm of wall: how far the plastic reaches past the face at its
    // worst, and how far it stays short of it at its worst. Negative: it never does.
    struct Face
    {
        double bump, dent;
    };
    Face low{}, high{}; // at the low and at the high y
};

namespace bead_detail {

constexpr double Cell{0.00125};      // mm
constexpr double Flat{Slic3r::GCode::Routes::NozzleFlatDiameter / 2.}; // mm, radius of the flat of the nozzle
constexpr double Margin{3.5};        // mm of the grid around what is read: a move fills less well where it enters it
constexpr double Aside{0.9};         // mm of the grid past the faces
constexpr double Window{0.3};        // mm of wall of a fill value
constexpr double FaceWindow{0.05};   // mm of wall of a face value
constexpr double SectionStep{0.01};  // mm between two cross-sections of the older model

// Heights over the bottom of the layer on a grid of nx columns (along the wall) and ny rows (across).
struct Grid
{
    double x0, y0, dx, dy;
    std::size_t nx, ny;
    std::vector<float> height;

    Grid(const BeadWall &wall, const double along) : dx{along}, dy{Cell}
    {
        const double low{wall.lines.front().centre - wall.lines.front().width / 2.};
        const double high{wall.lines.back().centre + wall.lines.back().width / 2.};
        x0 = wall.from - Margin;
        // No border between the low face and a line cuts a cell: else the border alone costs up to 1 %.
        y0 = low - std::ceil(Aside / Cell) * Cell;
        nx = std::size_t((wall.to + Margin - x0) / dx);
        ny = std::size_t((high + Aside - y0) / dy);
        height.assign(nx * ny, 0.f);
    }

    float &at(const std::size_t i, const std::size_t j) { return height[j * nx + i]; }
    float at(const std::size_t i, const std::size_t j) const { return height[j * nx + i]; }

    // Raises the cell by what it takes of `room` (a height), for a nozzle at z. Returns that.
    static double take(float &cell, const double z, const double layer, const double room)
    {
        const double base{std::max<double>(cell, z - layer)};
        if (z - base <= 1e-9)
            return 0.;
        const double taken{std::min(z - base, room)};
        cell = float(base + taken);
        return taken;
    }

    bool near(const BeadMove &move) const
    {
        const double x1{x0 + double(nx) * dx}, y1{y0 + double(ny) * dy};
        return std::max(move.x0, move.x1) > x0 && std::min(move.x0, move.x1) < x1 &&
            std::max(move.y0, move.y1) > y0 - Flat && std::min(move.y0, move.y1) < y1 + Flat;
    }
};

inline Grid plan_grid(const std::vector<BeadMove> &moves, const BeadWall &wall)
{
    Grid grid{wall, Cell};
    const int reach{int(Flat / Cell) + 1};
    struct Offset
    {
        int i, j;
        float distance;
    };
    std::vector<Offset> offsets;
    for (int j = -reach; j < reach; ++j)
        for (int i = -reach; i < reach; ++i) {
            const float distance{float(std::hypot((i + 0.5) * Cell, (j + 0.5) * Cell))};
            if (distance <= Flat)
                offsets.push_back({i, j, distance});
        }
    std::stable_sort(offsets.begin(), offsets.end(),
        [](const Offset &a, const Offset &b) { return a.distance < b.distance; });

    for (const BeadMove &move : moves) {
        const double length{std::hypot(move.x1 - move.x0, move.y1 - move.y0)};
        if (length <= 0. || !grid.near(move))
            continue;
        const int pieces{std::max(1, int(std::ceil(length / Cell)))};
        for (int piece = 0; piece < pieces; ++piece) {
            const double u{(piece + 0.5) / pieces};
            // The nozzle is on the nearest corner of a cell.
            const long x{std::lround((move.x0 + u * (move.x1 - move.x0) - grid.x0) / Cell)};
            const long y{std::lround((move.y0 + u * (move.y1 - move.y0) - grid.y0) / Cell)};
            if (x < reach || y < reach || x >= long(grid.nx) - reach || y >= long(grid.ny) - reach)
                continue;
            const double z{move.z0 + u * (move.z1 - move.z0)};
            double room{move.section * length / pieces / (Cell * Cell)}; // heights of cells
            for (const Offset &offset : offsets) {
                if (room <= 0.)
                    break;
                room -= Grid::take(grid.at(std::size_t(x + offset.i), std::size_t(y + offset.j)), z, wall.layer, room);
            }
        }
    }
    return grid;
}

inline Grid older_grid(const std::vector<BeadMove> &moves, const BeadWall &wall)
{
    Grid grid{wall, SectionStep};
    grid.x0 += 0.00371; // no cross-section falls on the end of a move
    for (const BeadMove &move : moves) {
        const double along{move.x1 - move.x0};
        if (std::abs(along) < 1e-9 || !grid.near(move))
            continue;
        const double section{move.section * std::hypot(along, move.y1 - move.y0) / std::abs(along)};
        const double first{std::min(move.x0, move.x1)}, last{std::max(move.x0, move.x1)};
        for (std::size_t i = std::size_t(std::max(0., std::ceil((first - grid.x0) / grid.dx - 0.5)));
             i < grid.nx && grid.x0 + (double(i) + 0.5) * grid.dx < last; ++i) {
            const double u{(grid.x0 + (double(i) + 0.5) * grid.dx - move.x0) / along};
            const double nozzle{move.y0 + u * (move.y1 - move.y0)};
            const double z{move.z0 + u * (move.z1 - move.z0)};
            double area{section};
            long below{long(std::floor((nozzle - grid.y0) / grid.dy))}, above{below + 1};
            for (long q = 0; q <= 2 * long(Flat / grid.dy) && area > 0.; ++q) {
                const double under{std::abs(grid.y0 + (double(below) + 0.5) * grid.dy - nozzle)};
                const double over{std::abs(grid.y0 + (double(above) + 0.5) * grid.dy - nozzle)};
                const long j{under <= over ? below-- : above++};
                if (j < 0 || j >= long(grid.ny) || std::abs(grid.y0 + (double(j) + 0.5) * grid.dy - nozzle) > Flat)
                    continue;
                area -= Grid::take(grid.at(i, std::size_t(j)), z, wall.layer, area / grid.dy) * grid.dy;
            }
        }
    }
    return grid;
}

// Means of every `count` neighbours.
inline std::vector<double> means(const std::vector<double> &values, const std::size_t count)
{
    std::vector<double> result;
    double sum{0.};
    for (std::size_t i = 0; i < values.size(); ++i) {
        sum += values[i];
        if (i >= count)
            sum -= values[i - count];
        if (i + 1 >= count)
            result.push_back(sum / double(count));
    }
    return result;
}

inline BeadReading read(const Grid &grid, const BeadWall &wall)
{
    BeadReading reading;
    std::vector<std::size_t> columns;
    for (std::size_t i = 0; i < grid.nx; ++i)
        if (const double x{grid.x0 + (double(i) + 0.5) * grid.dx}; x > wall.from && x < wall.to)
            columns.push_back(i);
    const auto window = [&grid](const double length) { return std::size_t(std::lround(length / grid.dx)); };
    const double half{wall.layer / 2.};

    for (const BeadLine &line : wall.lines) {
        const double low{line.centre - line.width / 2.}, high{line.centre + line.width / 2.};
        double lowest[2]{};
        for (int level = 0; level < 2; ++level) {
            std::vector<double> volume(columns.size(), 0.);
            for (std::size_t j = 0; j < grid.ny; ++j) {
                const double y{grid.y0 + double(j) * grid.dy}; // of the low edge of the row
                // The share of the row which lies in the strip.
                const double share{std::clamp((std::min(y + grid.dy, high) - std::max(y, low)) / grid.dy, 0., 1.)};
                if (share <= 0.)
                    continue;
                for (std::size_t c = 0; c < columns.size(); ++c)
                    volume[c] += std::clamp(grid.at(columns[c], j) - level * half, 0., half) * share * grid.dy;
            }
            const std::vector<double> fill{means(volume, window(wall.fill_window > 0. ? wall.fill_window : Window))};
            lowest[level] = *std::min_element(fill.begin(), fill.end()) / (line.width * half);
        }
        reading.fill.push_back({lowest[0], lowest[1]});
    }

    const double low_face{wall.lines.front().centre - wall.lines.front().width / 2.};
    const double high_face{wall.lines.back().centre + wall.lines.back().width / 2.};
    reading.low = reading.high = {-1e9, -1e9};
    for (const double level : {0.25 * wall.layer, 0.75 * wall.layer}) {
        std::vector<double> low, high; // how far past the face, per column
        for (const std::size_t i : columns) {
            std::size_t first{0}, last{grid.ny - 1};
            while (first + 1 < grid.ny && grid.at(i, first) < level)
                ++first;
            while (last > 0 && grid.at(i, last) < level)
                --last;
            low.push_back(low_face - (grid.y0 + double(first) * grid.dy));
            high.push_back(grid.y0 + double(last + 1) * grid.dy - high_face);
        }
        const auto add = [&window](BeadReading::Face &face, const std::vector<double> &past) {
            const std::vector<double> mean{means(past, window(FaceWindow))};
            face.bump = std::max(face.bump, *std::max_element(mean.begin(), mean.end()));
            face.dent = std::max(face.dent, -*std::min_element(mean.begin(), mean.end()));
        };
        add(reading.low, low);
        add(reading.high, high);
    }
    return reading;
}

} // namespace bead_detail

inline BeadReading plan_model(const std::vector<BeadMove> &moves, const BeadWall &wall)
{
    return bead_detail::read(bead_detail::plan_grid(moves, wall), wall);
}

inline BeadReading older_model(const std::vector<BeadMove> &moves, const BeadWall &wall)
{
    return bead_detail::read(bead_detail::older_grid(moves, wall), wall);
}

// The lowest share of the line's strip between two heights, mm over the bottom of the layer, which is filled over any
// window of the wall. `grid`: bead_detail::plan_grid() or bead_detail::older_grid() of the moves.
inline double band_fill(const bead_detail::Grid &grid, const BeadWall &wall, const BeadLine &line, const double from_z,
    const double to_z)
{
    std::vector<std::size_t> columns;
    for (std::size_t i = 0; i < grid.nx; ++i)
        if (const double x{grid.x0 + (double(i) + 0.5) * grid.dx}; x > wall.from && x < wall.to)
            columns.push_back(i);
    const double low{line.centre - line.width / 2.}, high{line.centre + line.width / 2.};
    std::vector<double> volume(columns.size(), 0.);
    for (std::size_t j = 0; j < grid.ny; ++j) {
        const double y{grid.y0 + double(j) * grid.dy};
        const double share{std::clamp((std::min(y + grid.dy, high) - std::max(y, low)) / grid.dy, 0., 1.)};
        if (share <= 0.)
            continue;
        for (std::size_t c = 0; c < columns.size(); ++c)
            volume[c] += std::clamp(grid.at(columns[c], j) - from_z, 0., to_z - from_z) * share * grid.dy;
    }
    const std::size_t count{std::size_t(
        std::lround((wall.fill_window > 0. ? wall.fill_window : bead_detail::Window) / grid.dx))};
    const std::vector<double> fill{bead_detail::means(volume, count)};
    return *std::min_element(fill.begin(), fill.end()) / (line.width * (to_z - from_z));
}

} // namespace RouteTestHalf

#endif // route_bead_half_hpp_

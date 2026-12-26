#include "RouteOrder.hpp"

#include <algorithm>
#include <bitset>
#include <limits>
#include <numeric>
#include <optional>

#include "libslic3r/libslic3r.h"

namespace Slic3r::GCode::Routes {

namespace {

bool holds(const std::vector<const ExtrusionEntity *> &lines, const ExtrusionEntity *line)
{
    return std::find(lines.begin(), lines.end(), line) != lines.end();
}

// The perimeter index of a line; -1: it has none.
int index_of(const ExtrusionEntity &line)
{
    const std::vector<const ExtrusionPath *> paths{paths_of(line)};
    return paths.empty() || !paths.front()->attributes().perimeter_index ?
        -1 :
        int(*paths.front()->attributes().perimeter_index);
}

// Above this many paths which are close to each other, not every choice is tried.
constexpr std::size_t MaxSearched{12};
// Lengths which differ by less than this part of them count as equal.
constexpr double SameLength{0.01};

// The paths of `kept` in an order in which none runs beside an earlier one, equal ones in the order given;
// nothing if there is no such order.
std::optional<std::vector<std::size_t>> clean_order(
    std::vector<std::size_t> kept, const std::vector<std::vector<bool>> &beside
)
{
    std::vector<std::size_t> order;
    while (!kept.empty()) {
        // One beside which none of the others runs when it is printed first.
        const auto next{std::find_if(kept.begin(), kept.end(), [&](const std::size_t first) {
            return std::none_of(kept.begin(), kept.end(),
                [&](const std::size_t other) { return other != first && beside[first][other]; });
        })};
        if (next == kept.end())
            return std::nullopt;
        order.push_back(*next);
        kept.erase(next);
    }
    return order;
}

// The paths which have something to do with `first`, ascending; `seen` marks them.
std::vector<std::size_t> close_to(
    const std::size_t first, const std::vector<std::vector<bool>> &beside, std::vector<bool> &seen
)
{
    std::vector<std::size_t> result{first};
    seen[first] = true;
    for (std::size_t next = 0; next < result.size(); ++next)
        for (std::size_t other = 0; other < seen.size(); ++other)
            if (!seen[other] && (beside[result[next]][other] || beside[other][result[next]])) {
                seen[other] = true;
                result.push_back(other);
            }
    std::sort(result.begin(), result.end());
    return result;
}

// Of these paths, the lowest rank first, those to give up.
std::vector<std::size_t> to_give_up(
    const std::vector<std::size_t> &paths, const std::vector<double> &lengths,
    const std::vector<std::vector<bool>> &beside
)
{
    std::vector<std::size_t> kept{paths};
    if (clean_order(kept, beside))
        return {};
    const auto as_little = [](const double length, const double least) {
        return length <= least * (1. + SameLength) + EPSILON;
    };
    if (paths.size() <= MaxSearched) {
        std::vector<std::pair<double, std::size_t>> clean; // the length given up, the paths given up
        double least{std::numeric_limits<double>::infinity()};
        for (std::size_t mask = 1; mask < (std::size_t{1} << paths.size()); ++mask) {
            double lost{0.};
            kept.clear();
            for (std::size_t i = 0; i < paths.size(); ++i) {
                if ((mask >> i & 1) != 0)
                    lost += lengths[paths[i]];
                else
                    kept.push_back(paths[i]);
            }
            if (as_little(lost, least) && clean_order(kept, beside)) {
                clean.emplace_back(lost, mask);
                least = std::min(lost, least);
            }
        }
        // Of those which give up as little: the fewest paths, then the highest ranks, which is the higher mask.
        std::size_t best{0}, fewest{paths.size() + 1};
        for (const auto &[lost, mask] : clean)
            if (const std::size_t count{std::bitset<MaxSearched>(mask).count()};
                as_little(lost, least) && count <= fewest) {
                best = mask;
                fewest = count;
            }
        std::vector<std::size_t> given_up;
        for (std::size_t i = 0; i < paths.size(); ++i)
            if ((best >> i & 1) != 0)
                given_up.push_back(paths[i]);
        return given_up;
    }
    // Many of them: the one with the least length for each path it is close to goes first.
    std::vector<std::size_t> given_up;
    while (!clean_order(kept, beside)) {
        std::vector<double> worth(kept.size(), std::numeric_limits<double>::infinity());
        for (std::size_t i = 0; i < kept.size(); ++i) {
            const std::size_t close(std::count_if(kept.begin(), kept.end(), [&](const std::size_t other) {
                return other != kept[i] && (beside[kept[i]][other] || beside[other][kept[i]]);
            }));
            if (close > 0)
                worth[i] = lengths[kept[i]] / close;
        }
        const double least{*std::min_element(worth.begin(), worth.end())};
        std::size_t worst{0};
        for (std::size_t i = 0; i < kept.size(); ++i)
            if (as_little(worth[i], least))
                worst = i;
        given_up.push_back(kept[worst]);
        kept.erase(kept.begin() + worst);
    }
    return given_up;
}

} // namespace

bool is_outer_line(const ExtrusionEntity &line)
{
    const std::vector<const ExtrusionPath *> paths{paths_of(line)};
    if (paths.empty())
        return false;
    const int index{index_of(line)};
    return index == 0 || (index < 0 && paths.front()->role().is_external());
}

PathChoice choose_paths(const std::vector<double> &lengths, const std::vector<std::vector<bool>> &beside,
    const std::vector<std::size_t> &rank)
{
    PathChoice result;
    std::vector<bool> seen(lengths.size(), false);
    for (std::size_t i = 0; i < lengths.size(); ++i)
        if (!seen[i]) {
            std::vector<std::size_t> close{close_to(i, beside, seen)};
            if (!rank.empty())
                std::stable_sort(close.begin(), close.end(),
                    [&rank](const std::size_t a, const std::size_t b) { return rank[a] < rank[b]; });
            for (const std::size_t path : to_give_up(close, lengths, beside))
                result.given_up.push_back(path);
        }
    std::sort(result.given_up.begin(), result.given_up.end());
    std::vector<std::size_t> kept(lengths.size());
    std::iota(kept.begin(), kept.end(), std::size_t{0});
    kept.erase(std::remove_if(kept.begin(), kept.end(), [&result](const std::size_t path) {
        return std::binary_search(result.given_up.begin(), result.given_up.end(), path);
    }), kept.end());
    result.order = clean_order(std::move(kept), beside).value_or(std::vector<std::size_t>{});
    return result;
}

std::vector<const ExtrusionPath *> paths_of(const ExtrusionEntity &entity)
{
    std::vector<const ExtrusionPath *> result;
    const auto add = [&result](const ExtrusionPaths &paths) {
        for (const ExtrusionPath &path : paths)
            result.push_back(&path);
    };
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)})
        add(loop->paths);
    else if (const auto *multi{dynamic_cast<const ExtrusionMultiPath *>(&entity)})
        add(multi->paths);
    else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}; path != nullptr && !path->polyline.empty())
        result.push_back(path);
    return result;
}

std::vector<PrintedLine> order_of_lines(
    const ExtrusionEntitiesPtr &lines,
    const std::vector<const ExtrusionEntity *> &carriers,
    const std::vector<const ExtrusionEntity *> &routed,
    const std::vector<const ExtrusionEntity *> &halved,
    const std::vector<const ExtrusionEntity *> &once,
    const std::vector<const ExtrusionEntity *> &kept,
    const std::vector<const ExtrusionEntity *> &last,
    const std::vector<const ExtrusionEntity *> &fillers
)
{
    if (carriers.empty() && halved.empty())
        return {};

    std::vector<const ExtrusionEntity *> halves, externals, rest, at_end, filled;
    for (const ExtrusionEntity *line : lines) {
        if (holds(carriers, line) || holds(routed, line))
            continue; // the paths, and what is printed with them
        else if (holds(fillers, line))
            filled.push_back(line);
        else if (holds(halved, line))
            halves.push_back(line);
        else if (holds(last, line))
            at_end.push_back(line);
        else if (holds(once, line) || (!holds(kept, line) && is_outer_line(*line)))
            externals.push_back(line);
        else
            rest.push_back(line);
    }

    std::vector<PrintedLine> result;
    const auto add = [&result](const std::vector<const ExtrusionEntity *> &lines, const Part part) {
        for (const ExtrusionEntity *line : lines)
            result.push_back({line, part});
    };
    std::stable_sort(halves.begin(), halves.end(),
        [](const ExtrusionEntity *a, const ExtrusionEntity *b) { return index_of(*a) > index_of(*b); });
    add(halves, Part::Lower);
    add(carriers, Part::Whole);
    add(externals, Part::Whole);
    // Among equal ones the order of the island again, not that of the lower halves turned round.
    std::vector<const ExtrusionEntity *> upper;
    for (const ExtrusionEntity *line : lines)
        if (holds(halved, line))
            upper.push_back(line);
    std::stable_sort(upper.begin(), upper.end(),
        [](const ExtrusionEntity *a, const ExtrusionEntity *b) { return index_of(*a) < index_of(*b); });
    add(upper, Part::Upper);
    add(rest, Part::Whole);
    add(at_end, Part::Whole);
    add(filled, Part::Whole);
    return result;
}

void to_half(GCode::SmoothPath &path, const Part part)
{
    for (GCode::SmoothPathElement &element : path) {
        ExtrusionAttributes &attributes{element.path_attributes};
        attributes.mm3_per_mm *= 0.5;
        attributes.height *= 0.5f;
        // The width of a bead of that section and height.
        attributes.width = float(attributes.mm3_per_mm / attributes.height + attributes.height * (1. - 0.25 * PI));
        // The nozzle is at z + (height_fraction - 1) * height of the element: at the layer's z or half a
        // layer below.
        for (Geometry::ArcWelder::Segment &segment : element.path)
            segment.height_fraction = part == Part::Lower ? 0.f : 1.f;
    }
}

} // namespace Slic3r::GCode::Routes

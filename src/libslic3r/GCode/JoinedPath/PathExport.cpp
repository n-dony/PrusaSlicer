#include "PathExport.hpp"

#include <utility>

namespace Slic3r::GCode::JoinedPath {

namespace {

using ExtrusionOrder::InfillRange;
using ExtrusionOrder::IslandExtrusions;
using ExtrusionOrder::Perimeter;
using ExtrusionOrder::SliceExtrusions;
using ExtrusionOrder::WallVisit;

// Numbers the islands, ranges and visits of a layer while its pieces are listed.
struct Repeat
{
    LayerPath result;
    std::size_t island{0}, range{0};

    Piece wall(const Perimeter &perimeter, const PrintRegion *told) const
    {
        Piece piece;
        piece.kind = Kind::Wall;
        piece.path = perimeter.smooth_path;
        piece.region = perimeter.region != nullptr ? perimeter.region : told;
        piece.island = island;
        piece.line = perimeter.extrusion_entity;
        piece.reversed = perimeter.reversed;
        piece.wipe_offset = perimeter.wipe_offset;
        piece.part = perimeter.part;
        piece.joined = perimeter.joined;
        return piece;
    }

    void walls(const IslandExtrusions &of)
    {
        for (const Perimeter &perimeter : of.perimeters) {
            Piece piece{wall(perimeter, of.region)};
            piece.island_region = of.region;
            result.pieces.push_back(std::move(piece));
        }
    }

    void item(const InfillRange &of, const std::size_t index, const Kind kind, const PrintRegion *island_region)
    {
        Piece piece;
        piece.kind = kind;
        piece.path = of.items[index];
        piece.region = of.region;
        piece.island = island;
        piece.island_region = island_region;
        piece.range = range;
        if (const auto ramp{of.ramps.find(index)}; ramp != of.ramps.end()) {
            piece.ramp = ramp->second;
        }
        result.pieces.push_back(std::move(piece));
    }

    void infill(const IslandExtrusions &of)
    {
        for (const InfillRange &infill_range : of.infill_ranges) {
            ++range;
            std::size_t number{0};
            auto visit{infill_range.visits.begin()};
            for (std::size_t i = 0; i <= infill_range.items.size(); ++i) {
                for (; visit != infill_range.visits.end() && visit->before == i; ++visit) {
                    ++number;
                    for (const Perimeter &perimeter : visit->perimeters) {
                        Piece piece{wall(perimeter, visit->region)};
                        piece.island_region = of.region;
                        piece.range = range;
                        piece.visit = Visit{number, visit->region, infill_range.region, visit->arrives_low,
                            visit->leaves_with_thread};
                        result.pieces.push_back(std::move(piece));
                    }
                }
                if (i < infill_range.items.size()) {
                    item(infill_range, i, Kind::Infill, of.region);
                }
            }
        }
    }
};

Perimeter perimeter_of(const Piece &piece)
{
    return Perimeter{piece.path, piece.reversed, piece.line, piece.wipe_offset, piece.part, piece.region, piece.joined};
}

// Writes pieces back into the slices, islands, ranges and visits of the export.
struct Build
{
    std::vector<SliceExtrusions> result;
    // Of the island and the range which pieces are added to.
    std::optional<std::size_t> island, range, visit;

    void slice()
    {
        result.emplace_back();
        island.reset();
        range.reset();
    }

    IslandExtrusions &island_of(const Piece &piece)
    {
        const bool infill{piece.kind == Kind::Infill || piece.visit.has_value()};
        // A slice with ironing is closed: ironing comes after all islands of its slice.
        if (result.empty() || !result.back().ironing_extrusions.empty()) {
            slice();
        }
        std::vector<IslandExtrusions> &islands{result.back().common_extrusions};
        bool same{island == piece.island && !islands.empty()};
        // An island holds its walls and its infill in one block each.
        if (same && infill && islands.back().infill_first && !islands.back().perimeters.empty()) {
            same = false;
        }
        if (same && !infill && !islands.back().infill_first && !islands.back().infill_ranges.empty()) {
            same = false;
        }
        if (!same) {
            islands.push_back(IslandExtrusions{piece.island_region});
            islands.back().infill_first = infill;
            island = piece.island;
            range.reset();
        }
        return islands.back();
    }

    InfillRange &range_of(std::vector<InfillRange> &ranges, const Piece &piece, const PrintRegion *region)
    {
        if (range != piece.range || ranges.empty()) {
            ranges.push_back(InfillRange{{}, region});
            range = piece.range;
            visit.reset();
        }
        return ranges.back();
    }

    static void add_item(InfillRange &to, const Piece &piece)
    {
        if (!piece.ramp.empty()) {
            to.ramps.emplace(to.items.size(), piece.ramp);
        }
        to.items.push_back(piece.path);
    }

    void add(const Piece &piece)
    {
        if (piece.kind == Kind::Ironing) {
            if (result.empty()) {
                slice();
            }
            std::vector<InfillRange> &ranges{result.back().ironing_extrusions};
            if (ranges.empty()) {
                range.reset();
            }
            add_item(range_of(ranges, piece, piece.region), piece);
            return;
        }
        IslandExtrusions &to{island_of(piece)};
        if (piece.kind == Kind::Infill) {
            add_item(range_of(to.infill_ranges, piece, piece.region), piece);
            visit.reset();
        } else if (piece.visit) {
            InfillRange &around{range_of(to.infill_ranges, piece, piece.visit->range_region)};
            if (visit != piece.visit->number || around.visits.empty()) {
                around.visits.push_back(WallVisit{around.items.size(), piece.visit->walls_region, {},
                    piece.visit->arrives_low, piece.visit->leaves_with_thread});
                visit = piece.visit->number;
            }
            around.visits.back().perimeters.push_back(perimeter_of(piece));
        } else {
            to.perimeters.push_back(perimeter_of(piece));
        }
    }
};

std::optional<Point> end_of(const LayerPath &path)
{
    for (auto piece{path.pieces.rbegin()}; piece != path.pieces.rend(); ++piece) {
        for (auto element{piece->path.rbegin()}; element != piece->path.rend(); ++element) {
            if (!element->path.empty()) {
                return element->path.back().point;
            }
        }
    }
    return std::nullopt;
}

} // namespace

LayerPath repeat_normal(const std::vector<SliceExtrusions> &normal)
{
    Repeat repeat;
    for (const SliceExtrusions &slice : normal) {
        for (const IslandExtrusions &island : slice.common_extrusions) {
            ++repeat.island;
            if (island.infill_first) {
                repeat.infill(island);
                repeat.walls(island);
            } else {
                repeat.walls(island);
                repeat.infill(island);
            }
        }
        for (const InfillRange &ironing : slice.ironing_extrusions) {
            ++repeat.range;
            for (std::size_t i = 0; i < ironing.items.size(); ++i) {
                repeat.item(ironing, i, Kind::Ironing, nullptr);
            }
        }
    }
    return std::move(repeat.result);
}

std::vector<SliceExtrusions> to_slices(const LayerPath &path)
{
    Build build;
    for (const Piece &piece : path.pieces) {
        build.add(piece);
    }
    return std::move(build.result);
}

void take_plan(const Layer &layer, const std::size_t instance, const Point &offset,
    std::vector<SliceExtrusions> &normal, std::optional<Point> &position, const Planners &planners)
{
    std::optional<LayerPath> plan;
    if (plan_for_test) {
        plan = plan_for_test(layer, instance, normal);
    } else {
        for (auto planner{planners.list.begin()}; !plan && planner != planners.list.end(); ++planner) {
            plan = (*planner)->plan(layer, instance, normal);
        }
    }
    if (!plan) {
        return;
    }
    normal = to_slices(*plan);
    if (const std::optional<Point> end{end_of(*plan)}) {
        position = *end + offset;
    }
}

} // namespace Slic3r::GCode::JoinedPath

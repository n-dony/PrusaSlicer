#include "RouteMaterial.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

#include <tbb/parallel_for.h>

#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/WipeTower.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"

namespace Slic3r::GCode::Routes {

namespace {

bool contains(const std::vector<const ExtrusionEntity *> &entities, const ExtrusionEntity *entity)
{
    return std::find(entities.begin(), entities.end(), entity) != entities.end();
}

// Whether a bead of this clearance, somewhere inside `bead` moved by `offset`, can be too close to
// something inside `route`.
bool reaches(const Eigen::AlignedBox2d &bead, const Vec2d &offset, const BoundingBoxf &route, const double clearance)
{
    return !bead.isEmpty() && bead.min().x() + offset.x() <= route.max.x() + clearance &&
        bead.max().x() + offset.x() >= route.min.x() - clearance &&
        bead.min().y() + offset.y() <= route.max.y() + clearance &&
        bead.max().y() + offset.y() >= route.min.y() - clearance;
}

// The height up to which the skirt stands; 0: there is none. Never below what is printed: the layers are
// counted per object, which gives the highest answer.
double skirt_top(const Print &print)
{
    if (print.skirt().empty())
        return 0.;
    if (print.has_infinite_skirt())
        return std::numeric_limits<double>::max();
    double top{0.};
    for (const PrintObject *object : print.objects()) {
        std::set<double> heights;
        for (const Layer *layer : object->layers())
            heights.insert(layer->print_z);
        for (const SupportLayer *layer : object->support_layers())
            heights.insert(layer->print_z);
        const std::size_t count{std::min(std::size_t(std::max(print.config().skirt_height.value, 0)), heights.size())};
        if (count > 0)
            top = std::max(top, *std::next(heights.begin(), count - 1));
    }
    return top;
}

// The height of the first layer of the print, where the brim is.
double first_top(const Print &print)
{
    double top{0.};
    for (const PrintObject *object : print.objects()) {
        double lowest{std::numeric_limits<double>::max()};
        if (!object->layers().empty())
            lowest = object->layers().front()->print_z;
        if (!object->support_layers().empty())
            lowest = std::min(lowest, double(object->support_layers().front()->print_z));
        if (lowest < std::numeric_limits<double>::max())
            top = std::max(top, lowest);
    }
    return top;
}

} // namespace

bool prints_wipe_tower(const Print &print)
{
    // As the export decides it: without a tool change there is none, although it is switched on.
    return print.has_wipe_tower() && print.wipe_tower_data().tool_ordering.has_wipe_tower();
}

// `owner`: what the strokes of `entity` belong to; nullptr: the first entity inside that is no collection.
// `material`: what they are, but for gap fill.
void FinishedMaterial::add(const ExtrusionEntity &entity, const ExtrusionEntity *owner, const Material material,
    Sheet &sheet, bool &two_pass)
{
    if (const auto *collection{dynamic_cast<const ExtrusionEntityCollection *>(&entity)}) {
        for (const ExtrusionEntity *child : collection->entities)
            if (child != nullptr)
                this->add(*child, owner, material, sheet, two_pass);
        return;
    }
    if (owner == nullptr)
        owner = &entity;
    const auto add_path = [&](const ExtrusionPath &path) {
        two_pass = two_pass || path.attributes().pass_index.has_value();
        if (path.polyline.size() < 2)
            return;
        Box box;
        for (const Point &point : path.polyline.points)
            box.extend(unscaled(point));
        sheet.strokes.push_back({&path.polyline, box, path.width(), owner,
            path.role() == ExtrusionRole::GapFill ? Material::GapFill : material});
        sheet.box.extend(box);
        sheet.widest = std::max(sheet.widest, double(path.width()));
    };
    if (const auto *loop{dynamic_cast<const ExtrusionLoop *>(&entity)}) {
        for (const ExtrusionPath &path : loop->paths)
            add_path(path);
    } else if (const auto *multi_path{dynamic_cast<const ExtrusionMultiPath *>(&entity)}) {
        for (const ExtrusionPath &path : multi_path->paths)
            add_path(path);
    } else if (const auto *path{dynamic_cast<const ExtrusionPath *>(&entity)}) {
        add_path(*path);
    } else {
        m_unknown = true;
    }
}

FinishedMaterial::FinishedMaterial(const Print &print) : m_print{print}
{
    std::set<double> two_pass_heights;
    for (const PrintObject *object : print.objects()) {
        std::vector<Sheet> sheets;
        for (const Layer *layer : object->layers()) {
            Sheet sheet{layer, layer->print_z};
            bool two_pass{false};
            for (const LayerRegion *region : layer->regions()) {
                this->add(region->perimeters(), nullptr, Material::Wall, sheet, two_pass);
                // A fill is one entry of the collection, which the islands of the layer refer to.
                for (const ExtrusionEntity *fill : region->fills().entities)
                    this->add(*fill, fill, Material::Infill, sheet, two_pass);
                for (const ExtrusionEntityCollection &pass : region->external_sub_passes())
                    this->add(pass, nullptr, Material::Wall, sheet, two_pass);
            }
            if (two_pass)
                two_pass_heights.insert(layer->print_z);
            sheets.push_back(std::move(sheet));
        }
        for (const SupportLayer *layer : object->support_layers()) {
            Sheet sheet{layer, layer->print_z};
            bool two_pass{false};
            this->add(layer->support_fills, nullptr, Material::Support, sheet, two_pass);
            sheets.push_back(std::move(sheet));
        }
        std::sort(sheets.begin(), sheets.end(), [](const Sheet &a, const Sheet &b) { return a.top < b.top; });
        m_sheets.push_back(std::move(sheets));
    }
    m_two_pass_heights.assign(two_pass_heights.begin(), two_pass_heights.end());

    bool two_pass{false};
    m_skirt = {nullptr, skirt_top(print)};
    this->add(print.skirt(), nullptr, Material::Skirt, m_skirt, two_pass);
    m_brim = {nullptr, first_top(print)};
    this->add(print.brim(), nullptr, Material::Brim, m_brim, two_pass);

    if (!prints_wipe_tower(print))
        return;
    // As WipeTowerIntegration places it.
    const ModelWipeTower &tower{print.model().wipe_tower()};
    const Transform2d place{Eigen::Translation2d(tower.position) *
        Eigen::Rotation2Dd(Geometry::deg2rad(tower.rotation))};
    for (const std::vector<WipeTower::ToolChangeResult> &changes : print.wipe_tower_data().tool_changes) {
        std::vector<FinishedLine> lines;
        for (const WipeTower::ToolChangeResult &change : changes)
            for (std::size_t i = 1; i < change.extrusions.size(); ++i)
                // Without a width it is a travel.
                if (change.extrusions[i].width > 0.f)
                    lines.push_back({place * change.extrusions[i - 1].pos.cast<double>(),
                        place * change.extrusions[i].pos.cast<double>(), change.extrusions[i].width, change.print_z,
                        Material::WipeTower});
        if (!lines.empty())
            m_tower.push_back(std::move(lines));
    }
    // A wipe tower of which nothing is known.
    m_unknown = m_unknown || m_tower.empty();
}

std::optional<std::vector<FinishedLine>> FinishedMaterial::lines_near(
    const OwnRoute &own, const std::size_t instance, const BoundingBoxf &box, const double nozzle_z, const double flat,
    const double margin
) const
{
    if (m_unknown || instance >= own.object->instances().size())
        return std::nullopt;

    const double print_z{own.layer->print_z};
    const bool sequential{m_print.config().complete_objects.value};
    std::vector<FinishedLine> lines;

    const auto take = [&](const Stroke &stroke, const Vec2d &offset, const double top, const Material material) {
        if (!reaches(stroke.box, offset, box, clearance(flat, stroke.width, margin)))
            return;
        const Points &points{stroke.line->points};
        for (std::size_t i = 1; i < points.size(); ++i)
            lines.push_back(
                {unscaled(points[i - 1]) + offset, unscaled(points[i]) + offset, stroke.width, top, material});
    };

    for (std::size_t index = 0; index < m_sheets.size(); ++index) {
        const PrintObject *object{m_print.objects()[index]};
        const std::vector<Sheet> &sheets{m_sheets[index]};
        const auto first{std::upper_bound(sheets.begin(), sheets.end(), nozzle_z + EPSILON,
            [](const double z, const Sheet &sheet) { return z < sheet.top; })};
        for (std::size_t j = 0; j < object->instances().size(); ++j) {
            const Vec2d offset{unscaled(object->instances()[j].shift)};
            const bool same{object == own.object && j == instance};
            for (auto sheet{first}; sheet != sheets.end(); ++sheet) {
                // What lies higher is printed later, unless objects are printed one after the other.
                if (sheet->top > print_z + EPSILON && (!sequential || same))
                    break;
                if (!reaches(sheet->box, offset, box, clearance(flat, sheet->widest, margin)))
                    continue;
                for (const Stroke &stroke : sheet->strokes) {
                    if (same && sheet->layer == own.layer &&
                        (contains(own.loops, stroke.owner) ||
                         (stroke.material != Material::GapFill && contains(own.infill, stroke.owner))))
                        continue;
                    // Support is support whoever it is of; the rest of another object or copy is that.
                    take(stroke, offset, sheet->top,
                        same || stroke.material == Material::Support ? stroke.material : Material::OtherObject);
                }
            }
        }
    }

    // The skirt has the height of the layer it is printed with.
    const double skirt{sequential ? m_skirt.top : std::min(m_skirt.top, print_z)};
    if (skirt > nozzle_z + EPSILON)
        for (const Stroke &stroke : m_skirt.strokes)
            take(stroke, Vec2d::Zero(), skirt, stroke.material);
    if (m_brim.top > nozzle_z + EPSILON)
        for (const Stroke &stroke : m_brim.strokes)
            take(stroke, Vec2d::Zero(), m_brim.top, stroke.material);

    for (const std::vector<FinishedLine> &layer : m_tower) {
        const double top{layer.front().top_z};
        if (top <= nozzle_z + EPSILON || (top > print_z + EPSILON && !sequential))
            continue;
        for (const FinishedLine &line : layer) {
            const double reach{clearance(flat, line.width, margin)};
            if (std::min(line.from.x(), line.to.x()) <= box.max.x() + reach &&
                std::max(line.from.x(), line.to.x()) >= box.min.x() - reach &&
                std::min(line.from.y(), line.to.y()) <= box.max.y() + reach &&
                std::max(line.from.y(), line.to.y()) >= box.min.y() - reach)
                lines.push_back(line);
        }
    }
    return lines;
}

TooClose FinishedMaterial::too_close(
    const std::vector<LoweredSegment> &lowered, const OwnRoute &own, const double flat, const double margin
) const
{
    if (lowered.empty())
        return {};

    BoundingBoxf local;
    double nozzle_z{lowered.front().nozzle_z};
    for (const LoweredSegment &segment : lowered) {
        local.merge(segment.from);
        local.merge(segment.to);
        nozzle_z = std::min(nozzle_z, segment.nozzle_z);
    }

    TooClose result;
    std::vector<LoweredSegment> placed{lowered};
    for (std::size_t instance = 0; instance < own.object->instances().size(); ++instance) {
        const Vec2d offset{unscaled(own.object->instances()[instance].shift)};
        BoundingBoxf box{local};
        box.min += offset;
        box.max += offset;
        for (std::size_t i = 0; i < lowered.size(); ++i) {
            placed[i].from = lowered[i].from + offset;
            placed[i].to = lowered[i].to + offset;
        }
        const std::optional<std::vector<FinishedLine>> near{
            this->lines_near(own, instance, box, nozzle_z, flat, margin)};
        result.add(near ? Routes::too_close(placed, *near, flat, margin) : TooClose{materials_of(Material::Unknown)});
    }
    return result;
}

bool FinishedMaterial::two_pass_bridge_at(const double print_z) const
{
    const auto found{std::lower_bound(m_two_pass_heights.begin(), m_two_pass_heights.end(), print_z - EPSILON)};
    return found != m_two_pass_heights.end() && *found <= print_z + EPSILON;
}

} // namespace Slic3r::GCode::Routes

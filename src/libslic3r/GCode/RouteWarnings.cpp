#include "RouteWarnings.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

#include "libslic3r/Arachne3D/Selection.hpp"
#include "libslic3r/GCode/RouteChoice.hpp"
#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/I18N.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/format.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// The other order of Half height, as the advice of a route of whole walls. Half height reads no offset; the other
// order refuses an offset of 0 where it puts something at it.
std::string half_loops_advice(const std::string &what_it_does)
{
    return what_it_does + " " + _u8L("Half height needs no 'Internal seam offset'. Set it above 0 only if you "
                                     "switch to 'Half height + half loops'.");
}

// As in the menu.
std::string route_name(const ContinuousRoute route)
{
    switch (route) {
    case ContinuousRoute::Off: return _u8L("Off");
    case ContinuousRoute::HalfLoops: return _u8L("Half loops");
    case ContinuousRoute::OneCrossing: return _u8L("One crossing");
    case ContinuousRoute::HalfHeight: return _u8L("Half height");
    case ContinuousRoute::HalfHeightHalfLoops: return _u8L("Half height + half loops");
    }
    return {};
}

// As reason_text() of Reason::Overhang in Half loops and One crossing, once 'longest overhang' is another.
std::string own_overhang_text()
{
    return _u8L("The wall is on a bridge, or its outer perimeter is outside the layer below for more than "
                "'Continuous route: longest overhang' allows, on %1% layer(s), first at height %2% mm.");
}

// Why walls are printed normally, with the number of layers (%1%) and the first height (%2%).
std::string reason_text(const Reason reason, const ContinuousRoute route)
{
    // No default: the compiler names a reason that has no text.
    switch (reason) {
    case Reason::NoOffset:
        return _u8L("The internal seam offset is 0 on %1% layer(s), first at height %2% mm.");
    case Reason::BadValue:
        return _u8L("A continuous route setting is outside its limits on %1% layer(s), first at height %2% mm.");
    case Reason::TwoExternalsOnly:
        return _u8L("The wall is two external perimeters with no internal perimeter between them on %1% layer(s), "
                    "first at height %2% mm.");
    case Reason::NotNested:
        return _u8L("The perimeters do not follow each other all the way round on %1% layer(s), "
                    "first at height %2% mm.");
    case Reason::Overhang:
        return prints_half_heights(route) ?
            _u8L("The wall is on a bridge, or its outer perimeter hangs out further than 'Continuous route: largest "
                 "overhang' allows, or an inner one does not rest on the layer below, on %1% layer(s), first at "
                 "height %2% mm.") :
            _u8L("The wall is on a bridge, or its outer perimeter is outside the layer below for more than 1 mm, "
                 "on %1% layer(s), first at height %2% mm.");
    case Reason::NoRoom:
        return _u8L("There is no room for the links and joints on %1% layer(s), first at height %2% mm.");
    case Reason::Corner:
        return _u8L("A link does not fit at a corner or a tight place on %1% layer(s), first at height %2% mm.");
    case Reason::Combined:
        return _u8L("Perimeters are combined over layers on %1% layer(s), first at height %2% mm.");
    case Reason::SubLayers:
        return _u8L("The external perimeter is printed in sub-layers on %1% layer(s), first at height %2% mm.");
    case Reason::FuzzySkin:
        return _u8L("Fuzzy skin is on the wall on %1% layer(s), first at height %2% mm.");
    case Reason::InfillFirst:
        return _u8L("Infill can be printed before the perimeters, beside the lowered nozzle, on %1% layer(s), "
                    "first at height %2% mm.");
    case Reason::HalfTooThin:
        return _u8L("Half the layer height is below the minimum layer height on %1% layer(s), "
                    "first at height %2% mm.");
    case Reason::TwoPassBridge:
        return _u8L("A two-pass bridge, for which the nozzle goes down before it travels, is printed at the same "
                    "height on %1% layer(s), first at height %2% mm.");
    case Reason::OuterOnly:
        return _u8L("Only the outer perimeters are in the route on %1% layer(s), first at height %2% mm.");
    }
    return {};
}

// mm with one decimal.
std::string millimetres(const double value) { return Slic3r::format("%.1f", value); }

// What stands too close for the lowered nozzle.
std::string materials_text(const Materials materials)
{
    const std::pair<Material, std::string> names[]{
        {Material::GapFill, _u8L("gap fill")},
        {Material::Wall, _u8L("another perimeter of the same part")},
        {Material::Infill, _u8L("infill of the same part")},
        {Material::Support, _u8L("support")},
        {Material::Skirt, _u8L("the skirt")},
        {Material::Brim, _u8L("the brim")},
        {Material::WipeTower, _u8L("the wipe tower")},
        {Material::OtherObject, _u8L("another object or copy")},
        {Material::Unknown, _u8L("something that cannot be checked")},
    };
    std::string result;
    for (const auto &[material, name] : names)
        if ((materials & materials_of(material)) != 0)
            result += (result.empty() ? "" : ", ") + name;
    return result;
}

// Why a small loop is not joined to a path.
std::string loop_issue_text(const LoopIssue issue)
{
    switch (issue) {
    case LoopIssue::NotBeside: return _u8L("no inner line of a path is beside them, or two paths are");
    case LoopIssue::NoStraightPiece:
        return _u8L("they have no straight piece of about 0.6 mm beside the line of the path");
    case LoopIssue::StepInTheWay: return _u8L("a change of perimeter of the path or another small loop is in the way");
    case LoopIssue::Overhang:
        return _u8L("they are on a bridge, or outside the layer below");
    }
    return {};
}

// Where Strict is met, by the route which did not meet it.
std::string strict_advice(const Report &report, const WarningSettings &settings)
{
    if (settings.route == ContinuousRoute::HalfHeight)
        return half_loops_advice(_u8L("Half height changes perimeter at the outer seam and cannot meet Strict; "
                                      "'Half height + half loops' meets it from 3 perimeters on."));
    std::string text;
    if (settings.route == ContinuousRoute::HalfLoops)
        text = _u8L("With Half loops, Strict needs an odd number of perimeters, 3 or more.") + " " +
            _u8L("One crossing meets Strict from 3 perimeters on.");
    else if (settings.route == ContinuousRoute::OneCrossing)
        text = _u8L("One crossing meets Strict from 3 perimeters on.");
    else
        text = _u8L("'Half height + half loops' meets Strict from 3 perimeters on.");
    if (report.strict_holes.value_or(settings.holes) == isohSame)
        text += " " + _u8L("On a thin wall, 'Same as outer' for 'Internal seam offset: holes' can put two joints "
                           "at one place.");
    return text;
}

// STEP-45, STEP-46: a wall without a path for this reason is not printed as usual. Its perimeters are printed as
// separate lines. In Half height + half loops only one whose link fits nowhere.
bool keeps_the_order(const Reason reason, const ContinuousRoute route)
{
    if (route == ContinuousRoute::HalfHeightHalfLoops)
        return reason == Reason::Corner;
    return route == ContinuousRoute::HalfHeight &&
        (reason == Reason::NoRoom || reason == Reason::Corner || reason == Reason::NotNested);
}

// Such walls, with the number of layers (%1%) and the first height (%2%), and why.
std::string without_path_text(const Reason reason, const UnjoinedLines unjoined)
{
    const std::string what{
        unjoined == UnjoinedLines::AllInHalves ?
            _u8L("A wall has no unbroken path on %1% layer(s), first at height %2% mm: its outer perimeter is "
                 "printed on its own, the inner ones in two halves before and after it.") :
        unjoined == UnjoinedLines::AllOnce ?
            _u8L("A wall has no unbroken path on %1% layer(s), first at height %2% mm: its outer perimeter is "
                 "printed on its own, the inner ones once after it.") :
            _u8L("A wall has no unbroken path on %1% layer(s), first at height %2% mm: its perimeters are printed "
                 "on their own, once, after all lowered moves of their part. An inner one with a path beside it is "
                 "printed in two halves, before and after the path.")};
    if (reason == Reason::NoRoom)
        return what + " " + _u8L("There is no room for the links and joints.");
    if (reason == Reason::Corner)
        return what + " " + _u8L("A link does not fit at a corner or a tight place.");
    return what + " " + _u8L("The perimeters are not side by side at the seam.");
}

// What to change; empty where no setting is to be named.
std::string advice_text(const Reason reason, const Report &report, const WarningSettings &settings)
{
    switch (reason) {
    case Reason::NoOffset:
        return _u8L("Set 'Internal seam offset' above 0.");
    case Reason::BadValue:
        return Slic3r::format(_u8L("Link length: at least 1 mm. Overlap and crossing taper: 0 to 100%%. "
                                   "Ramp length: at least 1 mm. Curve steepness: %1% to %2%. "
                                   "Fine tuning values: within the range of their fields."),
            MinSigmoidSteepness, MaxSigmoidSteepness);
    case Reason::TwoExternalsOnly:
        return _u8L("A route needs an internal perimeter between them.");
    case Reason::NoRoom: {
        // Half height reads neither the offset nor the holes setting.
        if (settings.route == ContinuousRoute::HalfHeight)
            return report.no_room_ramp ?
                _u8L("A shorter 'Continuous route: link length' or 'Continuous route: ramp length' may help.") :
                _u8L("A shorter 'Continuous route: link length' may help.");
        std::string text{report.no_room_ramp ?
            _u8L("A shorter 'Continuous route: link length' or 'Continuous route: ramp length', or another "
                 "'Internal seam offset', may help.") :
            _u8L("A shorter 'Continuous route: link length' or another 'Internal seam offset' may help.")};
        // Only a thin wall is what this setting can make impossible.
        if (!report.no_room_thin)
            return text;
        if (report.no_room_holes.value_or(settings.holes) == isohSame)
            text += " " + _u8L("On a thin wall, 'Same as outer' needs room for both joints: use Alternate or "
                               "Opposite for 'Internal seam offset: holes'.");
        // With two internals or more a link between them is at the offset, and so can be the hole's joint.
        else if (settings.route != ContinuousRoute::HalfLoops)
            text += " " + _u8L("On a thin wall with two internal perimeters or more, the hole's joint may have to be "
                               "away from the offset: try 'Same as outer' for 'Internal seam offset: holes'.");
        return text;
    }
    case Reason::Corner:
        return _u8L("A shorter 'Continuous route: link length' or another seam position may help.");
    case Reason::Combined:
        return _u8L("Set 'Combine first internal perimeter every' and 'Combine 2nd and deeper perimeters every' "
                    "to 1 and turn off 'Automatic internal perimeters combination'.");
    case Reason::SubLayers:
        return _u8L("Set 'External perimeter sub-layers' to 1.");
    case Reason::InfillFirst:
        return _u8L("Turn off 'Infill before perimeters' and wiping into the infill or the object, and use one "
                    "extruder for infill and perimeters.");
    case Reason::HalfTooThin:
        return _u8L("Use a thicker layer.");
    case Reason::TwoPassBridge:
        return _u8L("Turn off 'Two-pass bridges' to route these layers.");
    case Reason::OuterOnly:
        return _u8L("Those further in do not follow them all the way round and are printed as usual.");
    case Reason::NotNested:
        return settings.route == ContinuousRoute::HalfHeight ? _u8L("Another seam position may help.") :
                                                               std::string{};
    case Reason::Overhang:
    case Reason::FuzzySkin: return {};
    }
    return {};
}

// Why it is not known where the nozzle comes from, in words which follow 'because'.
// Why a seam on a layer without infill is not that of the layer below; `mm`: of the limit, the way it would need.
std::string hold_failure_text(const HoldFailure cause, const double mm)
{
    switch (cause) {
    case HoldFailure::Painted: return _u8L("it was painted elsewhere.");
    case HoldFailure::Blocked: return _u8L("the whole perimeter is painted as no place for a seam.");
    case HoldFailure::BlockedThere: return _u8L("that place is painted as no place for a seam.");
    case HoldFailure::Limit:
        return Slic3r::format(_u8L("it would be %1% mm from where the seam settings put it, more than 'Continuous "
                                   "route: seam move limit' allows."),
            millimetres(std::ceil(mm * 10. - 1e-6) / 10.));
    case HoldFailure::Unfit: return _u8L("no unbroken path fits there.");
    case HoldFailure::Unknown: return _u8L("the place on the layer below is not known.");
    }
    return {};
}

std::string arrival_unknown_text(const ArrivalUnknown cause)
{
    switch (cause) {
    case ArrivalUnknown::Objects: return _u8L("several objects or copies are printed at once");
    case ArrivalUnknown::Extruders: return _u8L("the print has several extruders or a wipe tower");
    case ArrivalUnknown::Support: return _u8L("support is printed first");
    case ArrivalUnknown::Skirt: return _u8L("a skirt or draft shield is printed first");
    case ArrivalUnknown::Ironing: return _u8L("ironing is printed first");
    case ArrivalUnknown::CustomGcode: return _u8L("a color change, a pause or other custom G-code comes first");
    case ArrivalUnknown::Areas:
        return _u8L("the walls there are in several areas, as with a modifier or where walls come very close");
    case ArrivalUnknown::Before:
        return _u8L("what is printed just before ends at no known place, as above the first layer of a part");
    }
    return {};
}

// Why thin walls which ask for the crossing order are printed with the hole last: %1% layers, %2% the first height.
std::string hole_last_text(const CrossingUnfit cause)
{
    switch (cause) {
    case CrossingUnfit::NotOneInternal:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: the crossing "
                    "order is of three lines, one internal perimeter between the two external ones.");
    case CrossingUnfit::ShortLink:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: 'Continuous "
                    "route: link length' is below what the crossing order takes, 3 mm.");
    case CrossingUnfit::ShortHole:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: the hole is too "
                    "short for the crossing, whose lines need about %3% mm. A shorter 'Continuous route: ramp length' or "
                    "'link length' needs less.");
    case CrossingUnfit::NoPlace:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: there is no "
                    "room beside the outer line for the lowered nozzle to go down. Wider lines, thinner layers or a "
                    "smaller 'Nozzle flat diameter', where the true one is smaller, make room.");
    case CrossingUnfit::Corner:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: a corner of "
                    "the model lies on the joint, behind the outer seam. Another seam position may help.");
    case CrossingUnfit::HangsOut:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: the wall hangs "
                    "out by more than half of a line.");
    case CrossingUnfit::Blocked:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: places painted "
                    "as no place for a seam lie on the joint, behind the outer seam. Fewer of them or another seam "
                    "position may help.");
    case CrossingUnfit::TooLow:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: the lowered "
                    "nozzle would come too near to the outer line behind the seam. Another seam position may help.");
    case CrossingUnfit::NoPath:
        return _u8L("On %1% layer(s), first at height %2% mm, thin walls are printed with the hole last: the lines do "
                    "not lie side by side all along the joint, or a link does not fit. Another seam position may help.");
    }
    return {};
}

// Whether 'Seam on layers without infill' of this region is read. Where the print path Arachne3D2 orders the object,
// it is read only for walls left to the normal print, from the third layer on: below it no layer change is inside a
// thin wall.
bool reads_seam_without_infill(const PrintObject &object, const PrintRegion &region, const Arachne3D2::Ordered &ordered)
{
    if (!Arachne3D2::selected(object.config()))
        return true;
    for (std::size_t i = 2; i < object.layer_count(); ++i)
        for (const LayerRegion *layerm : object.get_layer(int(i))->regions())
            if (&layerm->region() == &region && Arachne3D2::leaves_walls(*layerm, ordered))
                return true;
    return false;
}

// 'Seam on layers without infill' at 'Where the layer below ends' where something which it needs is not set: each such
// thing named once, so that the selected entry never does nothing without saying so. Empty: nothing is missing.
std::string missing_for_layer_end(const PrintObject &object, const Arachne3D2::Ordered &ordered)
{
    const bool arachne_3d{Arachne3D::selected(object.config())};
    std::array<bool, 5> missing{};
    for (const PrintRegion &region : object.all_regions()) {
        const PrintRegionConfig &config{region.config()};
        if (config.continuous_route_seam_without_infill.value != RouteSeamWithoutInfill::LayerEnd ||
            !reads_seam_without_infill(object, region, ordered))
            continue;
        missing[0] = missing[0] || !arachne_3d;
        missing[1] = missing[1] || (arachne_3d && !config.arachne_3d_in_range.value);
        missing[2] = missing[2] || !config.arachne_3d_join_layers.value;
        missing[3] = missing[3] || config.continuous_route.value != ContinuousRoute::HalfHeight;
        missing[4] = missing[4] || config.continuous_route_thin_wall_order.value != RouteThinWallOrder::Crossing;
    }
    const std::array<std::string, 5> names{
        _u8L("the perimeter generator 'Arachne 3D'"),
        _u8L("'Arachne 3D acts here'"),
        _u8L("'Arachne 3D: join layers'"),
        _u8L("'Continuous route' at 'Half height'"),
        _u8L("'Continuous route: thin wall order' at 'Hole part way (crossing)'"),
    };
    std::string list;
    for (std::size_t i = 0; i < names.size(); ++i)
        if (missing[i])
            list += (list.empty() ? "" : ", ") + names[i];
    if (list.empty())
        return {};
    return Slic3r::format(_u8L("Object name: %1%"), object.model_object()->name) + "\n" +
        Slic3r::format(_u8L("Continuous route: 'Seam on layers without infill' is 'Where the layer below ends, and go "
                            "on without a stop', but it needs what is not set here: %1%. There nothing goes on inside "
                            "a wall, and the seams stay where the seam settings put them."),
            list);
}

} // namespace

std::string warning_text(const std::string &object_name, const Report &report, const WarningSettings &settings)
{
    std::string name{Slic3r::format(_u8L("Object name: %1%"), object_name)};
    if (settings.name_route)
        name += " (" + route_name(settings.route) + ")";
    // The planner leaves the whole print alone then and reports nothing.
    if (settings.spiral_vase)
        return name + "\n" + _u8L("Continuous route: 'Spiral vase' is on. All walls are printed normally.");

    // The facts, for the user to judge (STEP-38). It is the only protection of the print: it comes first.
    std::string close;
    if (report.too_close_layers > 0) {
        close = "\n" + Slic3r::format(_u8L("The route is kept although finished material is too close for the "
                                           "lowered nozzle on %1% layer(s), first at height %2% mm: %3%."),
                           report.too_close_layers, report.too_close_z, materials_text(report.too_close.materials));
        if (const double gap{report.too_close.gap}; std::isfinite(gap))
            close += " " + (gap < -0.005 ?
                Slic3r::format(_u8L("The nozzle flat overlaps it by %1% mm at the closest place."),
                    Slic3r::format("%.2f", -gap)) :
                Slic3r::format(_u8L("The smallest gap between the nozzle flat and it is %1% mm."),
                    Slic3r::format("%.2f", std::max(gap, 0.))));
        close += " " + (report.too_close_above_half ?
            Slic3r::format(_u8L("It stands up to %1% mm higher than the nozzle."),
                Slic3r::format("%.2f", report.too_close.above)) :
            _u8L("The nozzle may brush it by at most half a layer."));
        close += " " + _u8L("The gap is reckoned from 'Nozzle flat diameter'.");
    }

    std::string lines;
    for (const auto &[reason, counted] : report.normal) {
        const bool own_overhang{
            reason == Reason::Overhang && settings.own_overhang_length && !prints_half_heights(settings.route)};
        lines += "\n" + Slic3r::format(keeps_the_order(reason, settings.route) ?
                                            without_path_text(reason, settings.unjoined) :
                                            own_overhang ? own_overhang_text() : reason_text(reason, settings.route),
                            counted.first, counted.second);
        if (reason == Reason::NoRoom && report.no_room && report.no_room->needed > 0.)
            // What is needed is rounded up.
            lines += " " + Slic3r::format(_u8L("The outer perimeter there is %1% mm long and needs about %2% mm."),
                               millimetres(report.no_room->length),
                               millimetres(std::ceil(report.no_room->needed * 10. - 1e-6) / 10.));
        if (const std::string advice{advice_text(reason, report, settings)}; !advice.empty())
            lines += " " + advice;
    }
    if (report.separate_layers > 0)
        lines += "\n" + Slic3r::format(
            settings.unjoined == UnjoinedLines::AllInHalves ?
                _u8L("Some inner perimeters are not joined on %1% layer(s), first at height %2% mm. They are printed "
                     "as separate lines in two halves, before and after the path.") :
            settings.unjoined == UnjoinedLines::AllOnce ?
                _u8L("Some inner perimeters are not joined on %1% layer(s), first at height %2% mm. They are printed "
                     "as separate lines, once, after the path.") :
                _u8L("Some inner perimeters are not joined on %1% layer(s), first at height %2% mm. Those beside a "
                     "path are printed in two halves, before and after it; the others once, after all lowered moves "
                     "of their part. Small loops with no room inside them are printed as 'Continuous route: small "
                     "loops' says."),
            report.separate_layers, report.separate_z);
    if (report.touching_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("Two walls come so close on %1% layer(s), first at height %2% mm, that "
                                            "the second path would run with the lowered nozzle beside the first "
                                            "wall, already finished. One of the two has no path there: its "
                                            "perimeters are printed on their own, once, after the other path; an "
                                            "inner one with a path beside it in two halves, before and after it."),
                            report.touching_layers, report.touching_z);
    if (report.other_side_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("A thin wall is not one path on %1% layer(s), first at height %2% mm. "
                                            "Its second outer perimeter is printed on its own, after all lowered "
                                            "moves of its part."),
                            report.other_side_layers, report.other_side_z);
    // STEP-46: every move is reported.
    const auto moved = [&lines](const Report::MovedSteps &steps, const std::string &text) {
        if (steps.layers > 0)
            lines += "\n" + Slic3r::format(text, steps.layers, steps.z, Slic3r::format("%.1f", steps.mm));
    };
    moved(report.moved_inner,
        _u8L("On %1% layer(s), first at height %2% mm, a change between inner perimeters did not fit at its place "
             "and was moved, by up to %3% mm."));
    moved(report.moved_seam,
        _u8L("On %1% layer(s), first at height %2% mm, the seam of the outer perimeter was moved, by up to %3% mm, "
             "because the path cannot change perimeter there. A painted seam is never moved."));
    moved(report.moved_hole,
        _u8L("On %1% layer(s), first at height %2% mm, the change onto the second outer perimeter of a thin wall "
             "did not fit at its place and was moved, by up to %3% mm."));
    // Rounded up, so that what it says is enough as the limit.
    const auto beyond = [&lines](const Report::MovedSteps &steps, const std::string &text) {
        if (steps.layers > 0)
            lines += "\n" + Slic3r::format(text, steps.layers, steps.z,
                                millimetres(std::ceil(steps.mm * 10. - 1e-6) / 10.));
    };
    beyond(report.beyond_seam,
        _u8L("On %1% layer(s), first at height %2% mm, the seam would have to move by up to %3% mm, more than "
             "'Continuous route: seam move limit' allows. These walls have no unbroken path."));
    beyond(report.beyond_hidden,
        _u8L("On %1% layer(s), first at height %2% mm, a change between inner perimeters would have to move by up to "
             "%3% mm, more than 'Continuous route: hidden step limit' allows.") + " " +
            (prints_half_heights(settings.route) ? _u8L("These lines are printed on their own.") :
                                                   _u8L("These walls are printed as usual.")));
    beyond(report.beyond_at_paint,
        _u8L("On %1% layer(s), first at height %2% mm, the change off the outer perimeter behind the painted seam "
             "would have to move by up to %3% mm, more than 'Continuous route: hidden step limit' allows. These walls "
             "have no unbroken path."));
    if (report.painted_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s), first at height %2% mm, the path cannot change "
                                            "perimeter at the painted seam, which stays where it was painted."),
                            report.painted_layers, report.painted_z);
    // The join at the infill start (RouteJoin): where the walls join it, that is what was asked for. Where their
    // seam goes where the nozzle arrives on layers without infill, the seam settings are not followed there.
    beyond(report.join_arrived,
        _u8L("On %1% layer(s) without infill, first at height %2% mm, the seam settings are not followed: "
             "'Continuous route: seam on layers without infill' is 'Where the nozzle arrives', and the seam is up to "
             "%3% mm from where they put it."));
    // 'Same as the layer below': where the held seam is not where the seam settings put it, they are not followed.
    if (report.held.mm > HoldSame)
        beyond(report.held,
            _u8L("On %1% layer(s) without infill, first at height %2% mm, the seam settings are not followed: "
                 "'Continuous route: seam on layers without infill' is 'Same as the layer below', and the seam is up "
                 "to %3% mm from where they put it."));
    for (const auto &[cause, of] : report.hold_failed) {
        const std::string text{Slic3r::format(
            _u8L("On %1% layer(s) without infill, first at height %2% mm, a seam is not the same as on the layer "
                 "below, because %3%"),
            of.layers, of.z, hold_failure_text(cause, of.mm))};
        if (of.layers > 0)
            lines += "\n" + text;
    }
    // The same choice where it does nothing.
    for (const auto &[cause, of] : report.join_unknown)
        lines += "\n" + Slic3r::format(
            _u8L("On %1% layer(s) without infill, first at height %2% mm, the seam stays where the seam settings put "
                 "it, although 'Continuous route: seam on layers without infill' is 'Where the nozzle arrives': it is "
                 "not known where the nozzle comes from, because %3%."),
            of.layers, of.z, arrival_unknown_text(cause));
    const auto where = [&report](const std::string &join, const std::string &arrival) {
        return report.join_arrival ? arrival : join;
    };
    beyond(report.join_beyond, where(
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join where the infill starts: the seam "
             "would have to move by up to %3% mm, more than 'Continuous route: seam move limit' allows. It stays "
             "where the seam setting puts it."),
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join where the infill starts, or where the "
             "nozzle arrives on a layer without infill: the seam would have to move by up to %3% mm, more than "
             "'Continuous route: seam move limit' allows. It stays where the seam setting puts it.")));
    const auto counted = [&lines](const Report::LayersOf &of, const std::string &text) {
        if (of.layers > 0)
            lines += "\n" + Slic3r::format(text, of.layers, of.z);
    };
    counted(report.join_unfit, where(
        _u8L("On %1% layer(s), first at height %2% mm, the path does not fit where the walls are to join the infill. "
             "The seam stays where the seam setting puts it."),
        _u8L("On %1% layer(s), first at height %2% mm, the path does not fit where the walls are to join the infill, "
             "or to start where the nozzle arrives. The seam stays where the seam setting puts it.")));
    counted(report.join_painted, where(
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join where the infill starts: the seam "
             "stays where it was painted."),
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join where the infill starts, or where the "
             "nozzle arrives on a layer without infill: the seam stays where it was painted.")));
    counted(report.join_blocked, where(
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join where the infill starts: every "
             "place which would is painted as no place for a seam. The seam stays where the seam setting puts "
             "it."),
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join where the infill starts, or where the "
             "nozzle arrives on a layer without infill: every place which would is painted as no place for a seam. "
             "The seam stays where the seam setting puts it.")));
    counted(report.join_far,
        _u8L("On %1% layer(s), first at height %2% mm, no infill starts beside a wall: the nozzle travels to it."));
    counted(report.join_apart,
        _u8L("On %1% layer(s), first at height %2% mm, the walls do not join the infill: other lines are printed "
             "after their paths. The seam stays where the seam setting puts it."));
    if (report.covered_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s), first at height %2% mm, a modifier or a part with another "
                                            "continuous route covers only the smaller part of a wall. The setting of "
                                            "the larger part is used."),
                            report.covered_layers, report.covered_z);
    // STEP-55.
    for (const auto &[issue, unjoined] : report.unjoined) {
        lines += "\n" + Slic3r::format(prints_half_heights(settings.route) ?
                _u8L("On %1% layer(s), first at height %2% mm, %3% small loop(s) could not be joined and are printed "
                     "once, after the wall: %4%.") :
                _u8L("On %1% layer(s), first at height %2% mm, %3% small loop(s) could not be joined and are printed "
                     "as usual: %4%."),
            unjoined.layers, unjoined.z, unjoined.loops, loop_issue_text(issue));
        if (issue == LoopIssue::StepInTheWay)
            lines += " " + _u8L("Another seam position or a shorter 'Continuous route: link length' can make room.");
    }
    if (report.other_extruder_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s), first at height %2% mm, an area which another extruder "
                                            "prints comes too close to the lowered nozzle. The walls beside it are "
                                            "printed normally there."),
                            report.other_extruder_layers, report.other_extruder_z);
    // Both Half heights lay the lower halves of the inner perimeters first.
    if (report.overhang_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s), first at height %2% mm, the wall hangs over and this route "
                                            "prints a part of its outer perimeter before the inner one beside it, "
                                            "which would hold it. The route is kept. Half height prints half of the "
                                            "inner perimeters first."),
                            report.overhang_layers, report.overhang_z);
    if (report.lined_up_layers > 0) {
        lines += "\n" + Slic3r::format(_u8L("The route is kept although all its joints line up on %1% layer(s)."),
                            report.lined_up_layers) +
            " " + (settings.route == ContinuousRoute::HalfHeight ?
                // Whole walls always do this, so this is no finding about the model.
                half_loops_advice(_u8L("This is expected: Half height changes perimeter at the outer seam, on thin "
                                       "walls too. 'Half height + half loops' separates the joints from 3 "
                                       "perimeters on.")) :
                _u8L("Another 'Internal seam offset' may separate them, except on a wall of two perimeters."));
        if (report.crossing_layers > 0)
            lines += " " + _u8L("A thin wall in the crossing order also changes perimeter behind the outer seam.");
    }
    if (report.strict_unmet_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("The route is kept although 'Strict' joint protection is not met on "
                                            "%1% layer(s)."),
                            report.strict_unmet_layers) +
            " " + strict_advice(report, settings);
    if (report.hole_join_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s) the hole's join is at the outer seam, beside the other "
                                            "joins, not where 'Internal seam offset: holes', the Rotating seam's "
                                            "'Seam on holes' or a seam painted on the hole asks for it."),
                            report.hole_join_layers);
    // The crossing order of thin walls (Half height).
    if (report.crossing_hole_join.layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s) the hole's join of the crossing order lies up to %2% mm "
                                            "behind the outer seam, not where 'Internal seam offset: holes', the "
                                            "Rotating seam's 'Seam on holes' or a seam painted on the hole asks for it."),
                            report.crossing_hole_join.layers, std::ceil(report.crossing_hole_join.mm));
    for (const auto &[cause, of] : report.hole_last)
        lines += "\n" + (cause == CrossingUnfit::ShortHole ?
            Slic3r::format(hole_last_text(cause), of.layers, of.z, std::ceil(report.crossing_needs)) :
            Slic3r::format(hole_last_text(cause), of.layers, of.z));
    if (report.order_changes > 0)
        lines += "\n" + Slic3r::format(_u8L("From one layer to the next the thin walls change %1% time(s) between the "
                                            "crossing order and the hole last, which may show."),
                            report.order_changes);
    if (report.crossing_layers > 0 && report.joint_flow > DefaultJointFlowPercent)
        lines += "\n" + Slic3r::format(_u8L("'Continuous route: minimum joint flow' is %1% %%: above %2% %% the "
                                            "perimeters at the joint of the crossing order may be filled less than "
                                            "99 %%."),
                            report.joint_flow, DefaultJointFlowPercent);
    if (report.slowed_layers > 0) {
        lines += "\n" + Slic3r::format(_u8L("The route is slowed at its links or on its ramp on %1% layer(s)."),
                            report.slowed_layers) +
            " " + _u8L("A longer 'Continuous route: link length' or a lower 'Continuous route: curve steepness' "
                       "allows more speed at the links.");
        if (prints_half_heights(settings.route))
            lines += " " + _u8L("A longer 'Continuous route: ramp length' allows more speed on the ramp.");
    }
    // It slows the internal and the external stretches of a route separately (D22).
    if (settings.pressure_equalizer && report.routed_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("Pressure equalizer is on: the speed is no longer steady inside the "
                                            "route on %1% layer(s)."),
                            report.routed_layers);
    if (report.temperature_wait_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("'Wait for temperature on region change' is on: a route waits before it starts, "
                                            "but not where it changes perimeter, as the head would stand on the wall "
                                            "(%1% layer(s))."),
                            report.temperature_wait_layers);
    // How much is routed is no reason to warn by itself.
    if (close.empty() && lines.empty())
        return {};

    const bool some_normal{report.other_extruder_layers > 0 || std::any_of(report.normal.begin(), report.normal.end(),
        [&settings](const auto &counted) { return !keeps_the_order(counted.first, settings.route); })};
    const std::string header{!some_normal              ? _u8L("Continuous route: please note.") :
                             report.routed_layers == 0 ? _u8L("Continuous route: all walls are printed normally.") :
                                                         _u8L("Continuous route: some walls are printed normally.")};
    if (report.routed_layers > 0)
        lines = "\n" + Slic3r::format(_u8L("A route is printed on %1% layer(s)."), report.routed_layers) + lines;
    return name + "\n" + header + close + lines;
}

std::vector<std::string> route_warnings(const Print &print, const Planner &planner, const Arachne3D2::Ordered &ordered)
{
    const PrintConfig &config{print.config()};
    const bool pressure_equalizer{config.max_volumetric_extrusion_rate_slope_positive.value > 0 ||
        config.max_volumetric_extrusion_rate_slope_negative.value > 0};

    std::vector<std::string> result;
    for (const PrintObject *object : print.objects()) {
        // Before the objects without a route are left out: a route which is off is one of the things missing.
        if (std::string text{missing_for_layer_end(*object, ordered)}; !text.empty())
            result.push_back(std::move(text));
        if (!any_route(*object))
            continue;
        const auto add = [&](const ContinuousRoute route, const Report &report, const bool name_route) {
            const auto &regions{object->all_regions()};
            const bool own_overhang{std::any_of(regions.begin(), regions.end(), [route](const auto &region) {
                const WallChoice choice{choice_from(region.get().config())};
                return choice.route == route && choice.tuning.max_overhang_length != MaxOverhangLength;
            })};
            std::string text{warning_text(object->model_object()->name, report,
                {route, object->config().internal_seam_offset_holes.value, pressure_equalizer,
                    config.spiral_vase.value, Planner::unjoined_lines, name_route, own_overhang})};
            if (!text.empty())
                result.push_back(std::move(text));
        };
        const auto reports{planner.reports().find(object)};
        // Nothing is planned with 'Spiral vase', and it is said once.
        if (config.spiral_vase.value)
            add(ContinuousRoute::HalfLoops, Report{}, false);
        else if (reports != planner.reports().end())
            for (const auto &[route, report] : reports->second)
                add(route, report, reports->second.size() > 1);
    }
    return result;
}

} // namespace Slic3r::GCode::Routes

#include "RouteWarnings.hpp"

#include <utility>

#include "libslic3r/GCode/RouteDefaults.hpp"
#include "libslic3r/GCode/RoutePlanner.hpp"
#include "libslic3r/I18N.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/format.hpp"

namespace Slic3r::GCode::Routes {

namespace {

// The other order of Half height, as the advice of a route of whole walls. It refuses an offset of 0.
std::string half_loops_advice(const std::string &what_it_does)
{
    return what_it_does + " " + _u8L("It needs 'Internal seam offset' above 0.");
}

// Why walls are printed normally, with the number of layers (%1%) and the first height (%2%).
std::string reason_text(const Reason reason)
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
        return _u8L("The wall is on an overhang or a bridge, or dynamic overhang speed or fan would act on it, "
                    "on %1% layer(s), first at height %2% mm.");
    case Reason::NoRoom:
        return _u8L("There is no room for the links and joints on %1% layer(s), first at height %2% mm.");
    case Reason::Corner:
        return _u8L("A link does not fit at a corner or a tight place on %1% layer(s), first at height %2% mm.");
    case Reason::StrictNotMet:
        return _u8L("'Strict' joint protection cannot be met on %1% layer(s), first at height %2% mm.");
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
    case Reason::NearbyMaterial:
        return _u8L("Finished material is too close for the lowered nozzle on %1% layer(s), "
                    "first at height %2% mm.");
    case Reason::TwoPassBridge:
        return _u8L("A two-pass bridge, for which the nozzle goes down before it travels, is printed at the same "
                    "height on %1% layer(s), first at height %2% mm.");
    case Reason::OuterOnly:
        return _u8L("Only the outer perimeters are in the route on %1% layer(s), first at height %2% mm.");
    }
    return {};
}

// What to change; empty where no setting is to be named.
std::string advice_text(const Reason reason, const WarningSettings &settings)
{
    switch (reason) {
    case Reason::NoOffset:
        return _u8L("Set 'Internal seam offset' above 0.");
    case Reason::BadValue:
        return Slic3r::format(_u8L("Link length: at least 1 mm. Overlap and crossing taper: 0 to 100%%. "
                                   "Ramp length: above 0. Curve steepness: %1% to %2%."),
            MinSigmoidSteepness, MaxSigmoidSteepness);
    case Reason::TwoExternalsOnly:
        return _u8L("A route needs an internal perimeter between them.");
    case Reason::NoRoom: {
        // Half height reads neither the offset nor the holes setting.
        if (settings.route == ContinuousRoute::HalfHeight)
            return _u8L("A shorter 'Continuous route: link length' may help.");
        std::string text{_u8L("A shorter 'Continuous route: link length' or another 'Internal seam offset' may help.")};
        // Which wall had no room is not known: a thin wall is what this setting can make impossible.
        if (settings.holes == isohSame)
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
    case Reason::StrictNotMet: {
        // Never of Half height, which keeps the route.
        std::string text;
        if (settings.route == ContinuousRoute::HalfLoops) {
            text = _u8L("With Half loops, Strict needs an odd number of perimeters, 3 or more.") + " ";
            text += _u8L("One crossing meets Strict from 3 perimeters on.") + " ";
        }
        return text + _u8L("'No lined-up opening' for 'Continuous route: joint protection' keeps the route.");
    }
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
    case Reason::NearbyMaterial:
        return _u8L("Move support, skirt, brim, the wipe tower and other objects further from the wall. Gap fill "
                    "and other walls of the same part beside the wall count too.");
    case Reason::TwoPassBridge:
        return _u8L("Turn off 'Two-pass bridges' to route these layers.");
    case Reason::OuterOnly:
        return _u8L("Those further in do not follow them all the way round and are printed as usual.");
    case Reason::NotNested:
    case Reason::Overhang:
    case Reason::FuzzySkin: return {};
    }
    return {};
}

} // namespace

std::string warning_text(const std::string &object_name, const Report &report, const WarningSettings &settings)
{
    const std::string name{Slic3r::format(_u8L("Object name: %1%"), object_name)};
    // The planner leaves the whole print alone then and reports nothing.
    if (settings.spiral_vase)
        return name + "\n" + _u8L("Continuous route: 'Spiral vase' is on. All walls are printed normally.");

    std::string lines;
    for (const auto &[reason, counted] : report.normal) {
        lines += "\n" + Slic3r::format(reason_text(reason), counted.first, counted.second);
        if (const std::string advice{advice_text(reason, settings)}; !advice.empty())
            lines += " " + advice;
    }
    if (report.lined_up_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("The route is kept although all its joints line up on %1% layer(s)."),
                            report.lined_up_layers) +
            " " + (settings.route == ContinuousRoute::HalfHeight ?
                // Whole walls always do this, so this is no finding about the model.
                half_loops_advice(_u8L("This is expected: Half height changes perimeter at the outer seam, on thin "
                                       "walls too. 'Half height + half loops' separates the joints from 3 "
                                       "perimeters on.")) :
                _u8L("Another 'Internal seam offset' may separate them, except on a wall of two perimeters."));
    if (report.strict_unmet_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("The route is kept although 'Strict' joint protection is not met on "
                                            "%1% layer(s)."),
                            report.strict_unmet_layers) +
            " " + half_loops_advice(_u8L("Half height changes perimeter at the outer seam and cannot meet Strict; "
                                         "'Half height + half loops' meets it from 3 perimeters on."));
    if (report.hole_join_layers > 0)
        lines += "\n" + Slic3r::format(_u8L("On %1% layer(s) the hole's join is at the outer seam, beside the other "
                                            "joins, not where 'Internal seam offset: holes' or a seam painted on the "
                                            "hole asks for it."),
                            report.hole_join_layers);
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
    // How much is routed is no reason to warn by itself.
    if (lines.empty())
        return {};

    const std::string header{report.normal.empty()     ? _u8L("Continuous route: please note.") :
                             report.routed_layers == 0 ? _u8L("Continuous route: all walls are printed normally.") :
                                                         _u8L("Continuous route: some walls are printed normally.")};
    if (report.routed_layers > 0)
        lines = "\n" + Slic3r::format(_u8L("A route is printed on %1% layer(s)."), report.routed_layers) + lines;
    return name + "\n" + header + lines;
}

std::vector<std::string> route_warnings(const Print &print, const Planner &planner)
{
    const PrintConfig &config{print.config()};
    const bool pressure_equalizer{config.max_volumetric_extrusion_rate_slope_positive.value > 0 ||
        config.max_volumetric_extrusion_rate_slope_negative.value > 0};

    std::vector<std::string> result;
    for (const PrintObject *object : print.objects()) {
        const PrintObjectConfig &object_config{object->config()};
        const ContinuousRoute route{object_config.continuous_route.value};
        if (route == ContinuousRoute::Off)
            continue;
        const auto report{planner.reports().find(object)};
        std::string text{warning_text(
            object->model_object()->name,
            report == planner.reports().end() ? Report{} : report->second,
            {route, object_config.internal_seam_offset_holes.value, pressure_equalizer, config.spiral_vase.value}
        )};
        if (!text.empty())
            result.push_back(std::move(text));
    }
    return result;
}

} // namespace Slic3r::GCode::Routes

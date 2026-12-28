#include "RouteSteps.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "libslic3r/GCode/RouteDefaults.hpp"

namespace Slic3r::GCode::Routes {

namespace {

constexpr double Unlimited{std::numeric_limits<double>::infinity()};

// The way nearest to 0, forwards (direction 1), backwards (-1) or both (0), up to `most` mm, for which `ok`
// holds. Found in steps of StepSearch, its near edge then to StepRefine.
std::optional<double> nearest_way(const std::function<bool(double)> &ok, const int direction, const double most)
{
    if (ok(0.))
        return 0.;
    const auto refined = [&ok](const double sign, double good) {
        double bad{good - StepSearch};
        while (good - bad > StepRefine) {
            const double middle{(good + bad) / 2.};
            (ok(sign * middle) ? good : bad) = middle;
        }
        return good;
    };
    for (double way = StepSearch; way < most; way += StepSearch) {
        std::optional<double> found;
        for (const int sign : {1, -1}) {
            if ((direction != 0 && sign != direction) || !ok(sign * way))
                continue;
            const double at{sign * refined(sign, way)};
            if (!found || std::abs(at) < std::abs(*found))
                found = at;
        }
        if (found)
            return found;
    }
    return std::nullopt;
}

// The ways a step may go, mm: from `from`, 0 or below, to `to`.
struct Room
{
    double from, to;
    bool holds(const double way) const { return way >= from - 1e-9 && way <= to + 1e-9; }
};

// Of a step which may go `limit` mm in all and has gone `gone` already.
Room room_within(const double limit, const double gone) { return {-limit - gone, limit - gone}; }

// As nearest_way(), which has found `way`, but within `room`; nothing if there is no place. The search stops up to
// StepRefine past the first place which fits: just past the end of the room, the end itself is tried. `moved_before`:
// the room is not the same both ways, and what is further away on the other side can still be in it.
std::optional<double> within(const Room &room, const double way, const std::function<bool(double)> &ok,
    const int direction, const double most, const bool moved_before = false)
{
    if (room.holds(way))
        return way;
    const auto fits = [&](const double at) {
        return std::isfinite(at) && std::abs(at) < most && (direction == 0 || at * direction >= 0.) && ok(at);
    };
    if (moved_before)
        if (const std::optional<double> other{nearest_way(
                [&](const double at) { return room.holds(at) && ok(at); }, direction, most)})
            return other;
    std::vector<double> ends{room.from, room.to};
    if (std::abs(room.to) < std::abs(room.from))
        std::swap(ends[0], ends[1]);
    for (const double end : ends)
        if ((moved_before || std::abs(way) - std::abs(end) <= StepRefine) && fits(end))
            return end;
    return std::nullopt;
}

bool is_bad(const std::vector<BadPlace> &bad, const std::size_t step, const bool upper, const double at,
    const double late = 0.)
{
    return std::any_of(bad.begin(), bad.end(), [&](const BadPlace &place) {
        return place.step == step && place.upper == upper && std::abs(place.at - at) < StepSearch / 2. &&
            std::abs(place.late - late) < StepSearch / 2.;
    });
}

} // namespace

void HalfHeightSteps::put_on(Plan &plan, const bool thin) const
{
    const std::size_t external{this->lines.size() - 1};
    for (Link &link : plan.links) {
        if (thin && link.kind == LinkKind::Joint && link.to == 0) {
            link.slide = this->hole;
            continue;
        }
        const std::size_t step{external - 1 - std::min(link.from, link.to)};
        link.slide = link.level_after == Level::Upper ? this->upper[step] : this->lower[step];
    }
}

std::optional<HalfHeightSteps> half_height_steps(
    const std::vector<LoopLine> &lines,
    const std::size_t all_round,
    const Shape &shape,
    const double seam,
    const bool seam_painted,
    const bool thin,
    const std::optional<double> hole_painted,
    const std::vector<BadPlace> &bad,
    bool &painted,
    const MoveLimits &limits,
    Beyond *beyond,
    const double seam_gone
)
{
    Beyond none;
    Beyond &past{beyond != nullptr ? *beyond : none};
    past = {};
    const std::size_t count{lines.size()};
    if (count < 2 || (thin && count < 3))
        return std::nullopt;
    const std::size_t top{count - 1}, beside{count - 2};
    StepFinder finder{lines, all_round, shape};
    const double external{finder.length(top)};

    // The step onto the external and off it: at the seam; else later off it, the seam unmoved (rule 2); else at
    // the nearest place where both fit.
    const auto at_external = [&](const double move, const double late) {
        finder.turn(beside, seam + move);
        return finder.external_fits(seam + move, late);
    };
    const auto both = [&](const double move, const double late) {
        const StepFinder::External fits{at_external(move, late)};
        return fits.onto && fits.off && !is_bad(bad, 0, false, move, late);
    };
    double move{0.}, late{0.};
    if (!both(0., 0.)) {
        const auto later = [&](const double way) { return both(0., way); };
        const double latest{shape.tuning.late_step * shape.link};
        std::optional<double> waits;
        if (at_external(0., 0.).onto)
            waits = nearest_way(later, 1, latest + StepSearch);
        double refused{0.}; // the late step, for its limit
        if (waits && *waits <= latest) {
            const double way{*waits};
            waits = within(room_within(limits.hidden, 0.), way, later, 1, latest);
            if (!waits)
                refused = way;
        } else {
            waits.reset();
        }
        if (waits) {
            late = *waits;
        } else if (seam_painted) {
            // Without the limit the seam could stay where it is painted.
            past.at_paint = refused;
            painted = painted || refused == 0.;
            return std::nullopt;
        } else {
            const auto moved = [&](const double way) { return both(way, 0.); };
            const std::optional<double> found{nearest_way(moved, 0, external / 2.)};
            if (!found) {
                past.hidden = refused;
                return std::nullopt;
            }
            const std::optional<double> allowed{within(
                room_within(limits.seam, seam_gone), *found, moved, 0, external / 2., seam_gone != 0.)};
            if (!allowed) {
                past.seam = std::abs(seam_gone + *found);
                return std::nullopt;
            }
            move = *allowed;
        }
    }
    const double at_seam{seam + move};
    finder.turn(beside, at_seam);

    HalfHeightSteps steps{at_seam, {}, {}, {0.}, {late}, 0., {}};
    steps.moved.seam = std::abs(move);
    steps.moved.inner = late;

    // From there inwards, line by line: backwards for the step of the lower half, forwards for that of the upper
    // one, less than a lap of the line outside. The centres are arcs of the outer loop of each step.
    const double onto{finder.external_span(at_seam)};
    double lower{at_seam - onto / 2.}, upper{at_seam + shape.ramp + onto / 2. + late};
    double lower_way{0.}, upper_way{late};
    std::vector<double> lower_centre(count, lower); // [i]: of the step between loops i and i + 1
    std::size_t kept{0};                            // the innermost loop which is joined
    for (std::size_t i = beside; i-- > (thin ? 1u : 0u);) {
        const std::size_t step{beside - i};
        const double base_lower{finder.place(i + 1, i + 2, lower)}, base_upper{finder.place(i + 1, i + 2, upper)};
        const double lap{finder.length(i + 1)};
        double needed{0.}; // the whole way of a step which is past its limit
        const auto allow = [&](std::optional<double> &way, const std::function<bool(double)> &ok, const int direction,
                               const double gone) {
            if (const std::optional<double> allowed{
                    within(room_within(limits.hidden, gone), *way, ok, direction, lap)})
                way = allowed;
            else
                needed = std::max(needed, std::abs(gone + *way));
        };
        const auto fits_lower = [&](const double way) {
            finder.turn(i, base_lower + way);
            return finder.fits(i, base_lower + way) && !is_bad(bad, step, false, way);
        };
        const auto fits_upper = [&](const double way) {
            return finder.fits(i, base_upper + way) && !is_bad(bad, step, true, way);
        };
        std::optional<double> back{nearest_way(fits_lower, -1, lap)};
        std::optional<double> on;
        if (back) {
            allow(back, fits_lower, -1, lower_way);
            finder.turn(i, base_lower + *back);
            on = nearest_way(fits_upper, 1, lap);
        }
        if (on)
            allow(on, fits_upper, 1, upper_way);
        if (!on || needed > 0.) {
            past.hidden = on ? needed : 0.;
            if (thin)
                return std::nullopt;
            kept = i + 1;
            break;
        }
        lower = base_lower + *back;
        upper = base_upper + *on;
        lower_centre[i] = lower;
        steps.lower.push_back(*back);
        steps.upper.push_back(*on);
        lower_way += *back;
        upper_way += *on;
        steps.moved.inner = std::max({steps.moved.inner, -lower_way, upper_way});
    }
    if (thin) {
        const std::size_t step{beside};
        const double base{finder.place(1, 2, upper)}, lap{finder.length(1)};
        const auto fits = [&](const double way) {
            return finder.fits(0, base + way) && !is_bad(bad, step, true, way);
        };
        std::optional<double> on{nearest_way(fits, 1, lap)};
        if (!on)
            return std::nullopt;
        // What was moved before it carries it along, the seam of the external included. A seam moved backwards is
        // not taken off: its way is one on the external, which may hold what the lines inside do not follow.
        const double carried{std::max(move, 0.) + upper_way};
        const std::optional<double> allowed{within(room_within(limits.seam, carried), *on, fits, 1, lap)};
        bool at_paint{false};
        if ((*on != 0. || !allowed) && hole_painted) {
            const double way{std::fmod(finder.place(1, seam + *hole_painted) - base + 2. * lap, lap)};
            at_paint = fits(way);
            if (at_paint)
                on = way;
        }
        if (!at_paint) {
            if (!allowed) {
                past = {carried + *on, 0.};
                return std::nullopt;
            }
            on = allowed;
        }
        steps.hole = *on;
        steps.moved.hole = *on;
    }

    steps.lines.assign(finder.loops().begin() + kept, finder.loops().end());
    const std::size_t joined{steps.lines.size()};
    const LinkLengths at{link_lengths(steps.lines, std::min(all_round, joined), at_seam, shape.link, shape.ramp)};
    steps.lengths = at.lengths;
    // A loop which is not beside the external at the seam: its length is reckoned at its step.
    for (std::size_t i = joined - 1; i-- > 0;)
        if (i + all_round < joined && i + at.fitting < joined)
            steps.lengths[i] = steps.lengths[i + 1] * finder.share(i + kept, lower_centre[i + kept]);
    return steps;
}

std::optional<Built> move_steps(
    const std::vector<LoopLine> &lines,
    const std::function<PlanResult(const Request &)> &plan_of,
    const bool parallel_together,
    Request &request,
    double &seam,
    const bool seam_painted,
    Plan &plan,
    Moved &moved,
    bool &painted,
    Refusal &refusal,
    const MoveLimits &limits,
    Beyond *beyond,
    const double seam_gone
)
{
    Beyond none;
    Beyond &past{beyond != nullptr ? *beyond : none};
    past = {};
    const std::size_t count{lines.size()}, top{count - 1};
    const bool thin{request.thin.has_value()};
    StepFinder finder{lines, count, request.shape};
    const double external{finder.length(top)};
    constexpr std::size_t None{std::numeric_limits<std::size_t>::max()};
    // How far each step has gone in all, mm of the external: one may be moved in more than one round.
    double seam_way{seam_gone}, hole_way{0.}, offset_way{0.};
    std::vector<double> inner_way(count, 0.);

    // Plans and builds; `failed`: the link which could not be followed, or None.
    const auto built_of = [&](const Request &of, const double at, Plan &its, std::size_t &failed, Refusal &why) {
        failed = None;
        const PlanResult planned{plan_of(of)};
        why = planned.refusal;
        std::optional<Built> built;
        if (planned.plan) {
            its = *planned.plan;
            why = Refusal::None;
            built = build(lines, its, of.shape, at, &why, of.lengths, &failed);
        }
        return built;
    };

    for (std::size_t round = 0; round <= 2 * count; ++round) {
        std::size_t failed;
        if (std::optional<Built> built{built_of(request, seam, plan, failed, refusal)}) {
            moved.seam = std::abs(seam_way - seam_gone);
            moved.hole = std::abs(hole_way);
            moved.inner = std::abs(offset_way);
            for (const double way : inner_way)
                moved.inner = std::max(moved.inner, std::abs(way));
            return built;
        }
        if (refusal == Refusal::NoRoom || failed == None)
            return std::nullopt;

        const Link link{plan.links[failed]};
        const std::size_t inner{std::min(link.from, link.to)};
        const bool joint{link.kind == LinkKind::Joint};
        const bool hole{thin && joint && inner == 0};
        const bool onto_external{joint && !hole};
        // Half height + half loops: each crossing is reckoned from the one outside it, so what the outermost is
        // moved by, the others further in follow. Half loops reckons each from the offset.
        const bool chained{plan.first_level == Level::Lower};
        if (hole && request.thin->painted)
            return std::nullopt;
        if (onto_external && seam_painted) {
            painted = true;
            return std::nullopt;
        }

        // The request and the seam with this step moved by `way` mm of the external.
        const auto with = [&](const double way, Request &of, double &at) {
            of = request;
            at = seam;
            of.moves.resize(count, 0.);
            if (link.kind == LinkKind::Plain && parallel_together) {
                of.offset += way;
            } else if (!onto_external) {
                of.moves[inner] += way;
            } else {
                // The joint moves, the other steps stay where they are.
                at += way;
                if (parallel_together)
                    of.offset -= way;
                // The crossings are those between the internals; the outermost is the one beside the external's loop.
                for (std::size_t i = thin ? 1 : 0; i + 2 < count; ++i)
                    if (!parallel_together && (!chained || i + 3 == count))
                        of.moves[i] -= way;
                if (thin)
                    of.moves[0] = hole_joint_place(request) + request.move(0) - way - hole_joint_place(of);
            }
        };
        const auto goes = [&](const double way) {
            Request of;
            double at;
            with(way, of, at);
            const PlanResult planned{plan_of(of)};
            if (!planned.plan)
                return false;
            const Link &moved_link{planned.plan->links[failed]};
            if (!finder.fits(inner, finder.place(inner + 1, at + moved_link.at)))
                return false;
            Plan its;
            std::size_t next;
            Refusal why;
            const bool built{built_of(of, at, its, next, why).has_value()};
            return built || (next != None && next > failed);
        };
        double &total{hole ? hole_way : onto_external ? seam_way :
                link.kind == LinkKind::Plain && parallel_together ? offset_way : inner_way[inner]};
        std::optional<double> way{nearest_way(goes, 0, external / 2.)};
        if (!way || *way == 0.)
            return std::nullopt;
        // How far the step has gone in all; a crossing which others follow, and each of these, with its way from
        // the outermost one inwards.
        std::vector<double> gone{total};
        if (chained && !joint) {
            gone.clear();
            double sum{0.};
            for (std::size_t i = count - 2; i-- > (thin ? 1u : 0u);) {
                sum += inner_way[i];
                if (i <= inner)
                    gone.push_back(sum);
            }
        }
        const double limit{joint ? limits.seam : limits.hidden};
        Room room{-Unlimited, Unlimited};
        for (const double of_step : gone) {
            const Room its{room_within(limit, of_step)};
            room = {std::max(room.from, its.from), std::min(room.to, its.to)};
        }
        const bool moved_before{std::any_of(gone.begin(), gone.end(), [](const double of_step) { return of_step != 0.; })};
        const std::optional<double> allowed{within(room, *way, goes, 0, external / 2., moved_before)};
        if (!allowed) {
            double &needed{joint ? past.seam : past.hidden};
            for (const double of_step : gone)
                needed = std::max(needed, std::abs(of_step + *way));
            return std::nullopt;
        }
        way = allowed;
        Request of;
        double at;
        with(*way, of, at);
        request = of;
        seam = at;
        total += *way;
    }
    return std::nullopt;
}

} // namespace Slic3r::GCode::Routes

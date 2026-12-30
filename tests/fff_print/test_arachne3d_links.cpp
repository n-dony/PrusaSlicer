// Step SH-02: the links of arachne3d_link_cases.hpp in the bead model, with the limits and result words of
// arachne3d_joins.hpp. The values of a case are recorded below; A3D_OUT writes the table links.tsv.
//
//   fff_print_tests "[Arachne3D][Links]"        what the passes bring, and the cases the report stands on
//   fff_print_tests "[Arachne3D][LinksTable]"   every case (set A3D_OUT; A3D_ONLY "L6,L7" keeps these ids,
//                                               A3D_SLICE "k/n" every n-th case)

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include <oneapi/tbb/parallel_for.h>
#include <oneapi/tbb/task_arena.h>

#include "arachne3d_link_cases.hpp"

using namespace RouteTest::A3d;
using namespace RouteTest::A3d::Links;
using Catch::Approx;

namespace {

struct Walls2
{
    const char *name;
    std::vector<double> widths;
    bool inner_face;
};
const Walls2 TwoLines{"2x.42", {W, W}, false};
const Walls2 PotWall{"pot", {W, 0.64, W}, true};

std::string format(const char *pattern, const double a, const double b = 0.)
{
    char text[96];
    std::snprintf(text, sizeof(text), pattern, a, b);
    return text;
}

std::string walk_name(const std::size_t a, const std::size_t b)
{
    return std::to_string(a) + std::to_string(b);
}

// The lengths of the plan, 5 and 10 mm, and the forms read at each: a, b and c at 5, the two with the lags at 10.
struct Stretch
{
    Form form;
    double R;
};
const std::vector<Stretch> Stretches{{Straight, 5.}, {Lagged, 5.}, {Today, 5.}, {Lagged, 10.}, {Today, 10.}};

// Controls, what the limits say of walls with no link in them.
std::vector<Case> control_cases()
{
    std::vector<Case> result;
    for (const Walls2 &wall : {TwoLines, PotWall}) {
        result.push_back(
            control_case(std::string{wall.name} + ", unbroken", wall.widths, 5., Straight, false, wall.inner_face));
        for (const auto &[form, R] : Stretches)
            result.push_back(control_case(std::string{wall.name} + ", scarf seams" + format(", R %g", R) + form.letter(),
                wall.widths, R, form, true, wall.inner_face));
    }
    return result;
}

// L1 a and b: there and back, blunt, the lane left halfway or `late` mm before its end.
std::vector<Case> blunt_cases()
{
    std::vector<Case> result;
    for (const Walls2 &wall : {TwoLines, PotWall})
        for (const std::vector<std::size_t> walk : {std::vector<std::size_t>{1, 0}, std::vector<std::size_t>{0, 1}})
            for (const bool wet : {false, true}) {
                const auto add = [&](const Blunt &form, const double late) {
                    const std::string name{std::string{wall.name} + " " + walk_name(walk[0], walk[1]) +
                        format(", gap %g", form.gap) + (form.reserve > 0. ? ", reserve" : "") +
                        (form.face_back ? ", second lap reversed" : "") + (late > 0. ? format(", late %g", late) : "")};
                    result.push_back(blunt_case(wet ? "L1b" : "L1a", name, wall.widths, walk, form, true,
                        wall.inner_face, late));
                };
                for (const double late : {0., 5., 10.})
                    for (const double gap : {0., SeamGap, -SeamGap})
                        for (const bool reversed : {false, true})
                            if (late == 0. || !reversed)
                                add(Blunt{wet, gap, 0., reversed}, late);
                add(Blunt{wet, 0., Routes::JointReserve, false}, 0.);
            }
    return result;
}

// L1 c (own stretches; the piece between them laid after, before, or not needed) and d (crossing, halfway and late),
// both directions: the inner lane left and the face lapped (10), or the other way round (01).
std::vector<Case> stretched_cases()
{
    std::vector<Case> result;
    for (const Walls2 &wall : {TwoLines, PotWall})
        for (const auto &[form, R] : Stretches) {
            const std::string tail{format(", R %g", R) + form.letter()};
            for (const auto &[a, b] : {std::pair<std::size_t, std::size_t>{1, 0}, {0, 1}}) {
                const std::string name{std::string{wall.name} + " " + walk_name(a, b)};
                result.push_back(apart_case(name + ", piece after" + tail, wall.widths, R, form, wall.inner_face, a, b));
                result.push_back(
                    apart_case(name + ", piece before" + tail, wall.widths, R, form, wall.inner_face, a, b, true));
                result.push_back(leaf_case(name + ", late leaf" + tail, wall.widths, R, form, wall.inner_face, a, b));
                result.push_back(crossing_case(name + tail, wall.widths, R, form, wall.inner_face, a, b));
                result.push_back(
                    crossing_case(name + ", late" + tail, wall.widths, R, form, wall.inner_face, a, b, true));
            }
        }
    return result;
}

std::vector<Case> one_way_cases()
{
    std::vector<Case> result;
    for (const Walls2 &wall : {TwoLines, PotWall})
        for (const std::vector<std::size_t> walk : {std::vector<std::size_t>{1, 0}, std::vector<std::size_t>{0, 1}})
            for (const bool wet : {false, true})
                for (const double gap : {0., SeamGap, -SeamGap})
                    result.push_back(blunt_case("L2", std::string{wall.name} + " " + walk_name(walk[0], walk[1]) +
                            (wet ? ", flow on" : ", no plastic") + format(", gap %g", gap),
                        wall.widths, walk, Blunt{wet, gap}, false, wall.inner_face));
    return result;
}

// L11, the hop: from the end of a face over a finished lane to a start inside, without plastic.
std::vector<Case> hop_cases()
{
    std::vector<Case> result;
    for (const Walls2 &wall : {Walls2{"3x.42", {W, W, W}, false}, PotWall})
        for (const std::vector<std::size_t> walk : {std::vector<std::size_t>{0, 2}, std::vector<std::size_t>{2, 0}})
            for (const double gap : {0., SeamGap, -SeamGap})
                for (const bool reversed : {false, true})
                    result.push_back(blunt_case("L11", std::string{wall.name} + " " + walk_name(walk[0], walk[1]) +
                            format(", gap %g", gap) + (reversed ? ", second lap reversed" : ""),
                        wall.widths, walk, Blunt{false, gap, 0., reversed}, false, wall.inner_face));
    return result;
}

// L12, up and inward.
std::vector<Case> inward_cases()
{
    std::vector<Case> result;
    for (const auto &[wall, inner] : {std::pair{"2x.42", W}, std::pair{"pot", 0.64}})
        for (const auto &[how, name] : {std::pair{Inward::Across, "across"}, std::pair{Inward::Closed, "closed first"},
                 std::pair{Inward::Then, "inward then up"}})
            for (const auto &[form, R] : {Stretch{Straight, 5.}, Stretch{Lagged, 5.}, Stretch{Today, 5.},
                     Stretch{Lagged, 10.}})
                result.push_back(up_inward_case(std::string{wall} + ", " + name + format(", R %g", R) + form.letter(),
                    inner, R, form, how));
    return result;
}

// L10: the combined inner lane, 0.30 between faces of 0.15: on two lines and on the pot's wall.
std::vector<Case> tall_cases()
{
    std::vector<Case> result;
    for (const Walls2 &wall : {Walls2{"2x.42, tall 0.42", {W, W}, false}, Walls2{"pot, tall 0.64", {W, 0.64, W}, true}}) {
        for (const std::vector<std::size_t> walk : {std::vector<std::size_t>{1, 0}, std::vector<std::size_t>{0, 1}}) {
            const std::string name{std::string{wall.name} + " " + walk_name(walk[0], walk[1])};
            for (const bool wet : {false, true})
                for (const double gap : {0., SeamGap}) {
                    const std::string blunt{(wet ? ", flow on" : ", no plastic") + format(", gap %g", gap)};
                    result.push_back(blunt_case("L10", name + ", there and back" + blunt, wall.widths, walk,
                        Blunt{wet, gap}, true, wall.inner_face, 0., 1));
                    result.push_back(blunt_case("L10", name + ", one way" + blunt, wall.widths, walk,
                        Blunt{wet, gap}, false, wall.inner_face, 0., 1));
                }
        }
        for (const auto &[form, R] :
            {Stretch{Lagged, 5.}, Stretch{Today, 5.}, Stretch{Lagged, 10.}}) {
                const std::string tail{format(", R %g", R) + form.letter()};
                for (const auto &[a, b] : {std::pair<std::size_t, std::size_t>{1, 0}, {0, 1}}) {
                    const std::string name{std::string{wall.name} + " " + walk_name(a, b)};
                    for (Case made : {leaf_case(name + ", late leaf" + tail, wall.widths, R, form, wall.inner_face, a, b,
                                          1),
                             apart_case(name + ", piece after" + tail, wall.widths, R, form, wall.inner_face, a, b,
                                 false, 1)}) {
                        made.id = "L10";
                        result.push_back(std::move(made));
                    }
                }
                Case crossing{crossing_case(std::string{wall.name} + " 10, crossing" + tail, wall.widths, R, form,
                    wall.inner_face, 1, 0, false, 1)};
                crossing.id = "L10";
                result.push_back(std::move(crossing));
            }
    }
    // A climb on a face beside the combined lane.
    for (const double width : {W, 0.64})
        for (const Below below : {Below::Whole, Below::Wedge})
            for (const auto &[beside, name] :
                {std::pair{Beside::Before, "lane before"}, std::pair{Beside::After, "lane after"}})
                for (const Form form : {Straight, Today})
                    result.push_back(climb_case(format("climb on a face, tall %g, ", width) +
                            (below == Below::Whole ? "lane below whole, " : "on a climb, ") + name +
                            std::string{", R 5"} + form.letter(),
                        5., form, false, below, beside, width));
    return result;
}

std::vector<Case> wedge_cases()
{
    std::vector<Case> result;
    for (const std::size_t line : {std::size_t{1}, std::size_t{0}})
        for (const auto &[how, name] : {std::pair{Wedge::StopBefore, "stops before the wedge"},
                 std::pair{Wedge::RunOver, "runs over the wedge"}, std::pair{Wedge::Close, "closes over the wedge"}})
            for (const bool wet : {false, true})
                for (const double R : {5., 10.})
                    result.push_back(wedge_case(std::string{"2x.42 leaving "} + std::to_string(line) + ", lap " +
                            name + (wet ? ", flow on" : ", no plastic") + format(", R %g", R),
                        line, how, wet, R));
    return result;
}

std::vector<Case> spiral_cases()
{
    std::vector<Case> result;
    for (const int lanes : {3, 4, 5})
        for (const double L : {5., 10.}) {
            const std::string name{format("%g lanes, stretch %g", lanes, L)};
            for (const double m : {0.1, 1., 2.})
                result.push_back(spiral_case(name + format(", change %g, face not there", m), lanes, L, m,
                    FaceThere::None));
            result.push_back(spiral_case(name + ", change 1, face before", lanes, L, 1., FaceThere::Before));
            result.push_back(spiral_case(name + ", change 1, face after", lanes, L, 1., FaceThere::After));
        }
    return result;
}

std::string lines_name(const Lines &lines)
{
    return format("%g deg", lines.angle) + (lines.height > H * 1.5 ? ", infill 0.30" : "") +
        (lines.wall == WallThere::Before      ? ", wall before" :
                lines.wall == WallThere::After ? ", wall after" :
                                                 ", no wall") +
        (lines.overlap > 0. ? ", overlap 15%" : ", no overlap");
}

std::vector<Case> turn_cases()
{
    std::vector<Case> result;
    for (const double angle : {90., 45., 10.})
        for (const double overlap : {0., InfillOverlap})
            for (const WallThere wall : {WallThere::Before, WallThere::After}) {
                const Lines lines{angle, overlap, H, wall};
                result.push_back(turn_case(lines_name(lines), lines));
            }
    for (const double overlap : {0., InfillOverlap}) {
        const Lines lines{90., overlap, H, WallThere::Before};
        result.push_back(turn_case(lines_name(lines) + ", rounded turns", lines, true));
    }
    const Lines alone{90., 0., H, WallThere::None};
    result.push_back(turn_case(lines_name(alone), alone));
    return result;
}

std::vector<Case> link_cases()
{
    std::vector<Case> result;
    for (const double angle : {90., 45., 10.})
        for (const double height : {H, 2. * H})
            for (const double overlap : {0., InfillOverlap}) {
                for (const WallThere wall : {WallThere::Before, WallThere::After}) {
                    const Lines lines{angle, overlap, height, wall};
                    result.push_back(link_case("L6", lines_name(lines), lines));
                }
                const Lines border{angle, overlap, height, WallThere::None};
                result.push_back(link_case("L7", lines_name(border), border));
                result.push_back(link_case("L7", lines_name(border) + ", lines of the other infill", border, 2.5,
                    Branch::None, true));
            }
    // Where three ways meet: link, line and the way onto the wall's lane.
    for (const double angle : {90., 45., 10.})
        for (const double overlap : {0., InfillOverlap})
            for (const auto &[branch, name] :
                {std::pair{Branch::Dry, "three ways, no plastic"}, std::pair{Branch::Wet, "three ways, flow on"}}) {
                const Lines lines{angle, overlap, H, WallThere::Before};
                result.push_back(link_case("L6", lines_name(lines) + ", " + name, lines, 2.5, branch));
            }
    return result;
}

Case joined(const std::string &name, const Join &join, const Built &built)
{
    Case result;
    result.id = "L8", result.name = name, result.join = join, result.built = built;
    return result;
}

std::vector<Case> corner_cases()
{
    std::vector<Case> result;
    for (const std::size_t lanes : {1, 2, 3}) {
        result.push_back(bent(unbroken_case(lanes), 2.5, format("no join, %g lanes", double(lanes))));
    }
    const Wall one{"1x.42", {W}, false}, two{"2x.42", {W, W}, false};
    for (const Form form : {Straight, Today}) {
        Join join{"W4", Kind::OneLine, one, {0}};
        join.form = form;
        result.push_back(bent(joined("", join, build(join)), 2.5, std::string{"W4 climb, R 5"} + form.letter()));
    }
    for (const Form form : {Lagged, Today}) {
        Join join{"W3", Kind::Steps, two, {1, 0}};
        join.layout = Layout::StepsApart, join.form = form;
        result.push_back(bent(joined("", join, build(join)), 2.5, std::string{"W3 step, R 5"} + form.letter()));
    }
    for (const Form form : {Lagged, Today}) {
        Join join{"F1", Kind::Steps, two, {1, 0}};
        join.layout = Layout::StepsApart, join.form = form, join.link = 3.75, join.part = 0.5, join.tail = 0.25;
        result.push_back(bent(joined("", join, build_infill(join, Infill::OnLowOffHigh)), 1.875,
            std::string{"F1, R 3.75"} + form.letter()));
    }
    for (const Form form : {Straight, Today})
        result.push_back(bent(apart_case("", TwoLines.widths, 5., form), 2.5,
            std::string{"L1c, R 5"} + form.letter()));
    for (const bool wet : {false, true})
        for (const double gap : {0., SeamGap}) {
            const Case straight_one{blunt_case("L1", "", TwoLines.widths, {1, 0}, Blunt{wet, gap}, true)};
            result.push_back(bent(straight_one, 0.75,
                std::string{wet ? "L1b" : "L1a"} + format(", gap %g, corner 0.25 behind", gap)));
        }
    return result;
}

std::vector<Case> end_cases()
{
    std::vector<Case> result;
    for (const double angle : {90., 45., 10.})
        for (const bool thinned : {false, true}) {
            const auto add = [&](const double R, const Form form) {
                result.push_back(up_onto_case(format("%g deg, R %g", angle, R) + form.letter() +
                        (thinned ? ", thinned" : ", line left whole"),
                    R, angle, thinned, form));
            };
            for (const Form form : {Straight, Lagged, Today})
                add(5., form);
            add(10., Lagged);
        }
    return result;
}

std::vector<Case> climb_cases()
{
    std::vector<Case> result;
    for (const bool inside : {true, false})
        for (const Below below : {Below::Whole, Below::Wedge})
            for (const auto &[beside, name] : {std::pair{Beside::None, "alone"},
                     std::pair{Beside::Before, "lanes beside before"}, std::pair{Beside::After, "lanes beside after"}}) {
                const auto add = [&](const double R, const Form form) {
                    result.push_back(climb_case(std::string{inside ? "inside" : "on a face"} +
                            (below == Below::Whole ? ", lane below whole, " : ", on a climb, ") + name +
                            format(", R %g", R) + form.letter(),
                        R, form, inside, below, beside));
                };
                for (const Form form : {Straight, Lagged, Today})
                    add(5., form);
                add(10., Straight);
            }
    return result;
}

// L13, the turn at a crossing of two lines of infill, beside today's two lines running through.
std::vector<Case> crossing_turn_cases()
{
    std::vector<Case> result;
    for (const double height : {H, 2. * H})
        for (const auto &[angle, turn] : {std::pair{90., 0.}, std::pair{90., 90.}, std::pair{60., 0.},
                 std::pair{60., 60.}, std::pair{60., 120.}})
            result.push_back(crossing_turn_case(format("lines at %g deg, turn %g", angle, turn) +
                    (height > H ? ", infill 0.30" : ""),
                angle, turn, height));
    return result;
}

// L14, the branch: the middle of three lanes is left for the innermost one, which stands for the branch, and taken up
// again where it was left, or one spacing further on. The face is laid before and no step touches it.
std::vector<Case> branch_cases()
{
    std::vector<Case> result;
    for (const std::vector<std::size_t> &walk : {std::vector<std::size_t>{1, 2}, std::vector<std::size_t>{2, 1}})
        for (const bool wet : {false, true})
            for (const double resume : {0., W})
                for (const double gap : {0., SeamGap, -SeamGap})
                    result.push_back(blunt_case("L14", std::string{"3x.42 "} + walk_name(walk[0], walk[1]) +
                            (wet ? ", flow on" : ", no plastic") + format(", taken up %g on, gap %g", resume, gap),
                        {W, W, W}, walk, Blunt{wet, gap}, true, false, 0., NoTall, resume));
    return result;
}

// L15, the step between two infill lines which touch: L2's forms with no face there.
std::vector<Case> touching_cases()
{
    std::vector<Case> result;
    for (const bool wet : {false, true})
        for (const double gap : {0., SeamGap, -SeamGap})
            for (const bool reversed : {false, true}) {
                Case made{blunt_case("L15", std::string{wet ? "flow on" : "no plastic"} + format(", gap %g", gap) +
                        (reversed ? ", second line reversed" : ""),
                    {W, W}, {0, 1}, Blunt{wet, gap, 0., reversed}, false)};
                made.built.faces.clear();
                result.push_back(std::move(made));
            }
    return result;
}

// E14: the joins worth keeping at the plan's other widths (0.34, 0.56, 0.68 beside 0.42).
std::vector<Case> width_cases()
{
    std::vector<Case> result;
    const auto add = [&](Case made, const std::string &name) {
        made.id = "E14";
        made.name = name;
        result.push_back(std::move(made));
    };
    for (const double width : {0.34, 0.56, 0.68}) {
        const std::string tail{format(", width %g", width)};
        for (const auto &[a, b] : {std::pair<std::size_t, std::size_t>{1, 0}, {0, 1}}) {
            for (const auto &[form, R] : {Stretch{Lagged, 10.}, Stretch{Today, 10.}})
                add(leaf_case("", {width, width}, R, form, false, a, b),
                    "L1c late leaf " + walk_name(a, b) + format(", R %g", R) + form.letter() + tail);
            add(leaf_case("", {width, width}, 10., Lagged, false, a, b, 1),
                "L10 late leaf " + walk_name(a, b) + ", R 10b" + tail);
        }
        for (const Beside beside : {Beside::None, Beside::After})
            for (const auto &[form, R] : {Stretch{Lagged, 5.}, Stretch{Today, 5.}, Stretch{Straight, 10.}})
                add(widened(climb_case("", R, form, false, Below::Whole, beside), width / W, ""),
                    std::string{"C on a face, "} + (beside == Beside::None ? "alone" : "lanes beside after") +
                        format(", R %g", R) + form.letter() + tail);
        for (const auto &[form, R] : {Stretch{Lagged, 5.}, Stretch{Today, 5.}, Stretch{Lagged, 10.}})
            add(widened(up_onto_case("", R, 90., false, form), width / W, ""),
                format("L9 90 deg, R %g", R) + form.letter() + tail);
    }
    return result;
}

// In the order of the plan: L1 first.
std::vector<Case> all_cases()
{
    std::vector<Case> result;
    for (const auto &group : {control_cases, blunt_cases, stretched_cases, hop_cases, inward_cases, tall_cases,
             one_way_cases,
             wedge_cases, spiral_cases, turn_cases, link_cases, corner_cases, end_cases, climb_cases,
             crossing_turn_cases, branch_cases, touching_cases, width_cases})
        for (Case &made : group())
            result.push_back(std::move(made));
    return result;
}

void side_by_side(const std::size_t count, const std::function<void(std::size_t)> &run)
{
    // Two models at a time, the owner's machine rule.
    tbb::task_arena arena{2};
    arena.execute([&] { tbb::parallel_for(std::size_t(0), count, std::size_t(1), run); });
}

// The lowest fill over any 1 mm, the window of the design, beside the judge's 0.3 mm.
double lowest_over_1mm(const Case &made)
{
    const Built &built{made.built};
    const double h{built.layer};
    double result{1e9};
    {
        const Model model{model_of(built, Readings[0], Printer{}.column)};
        for (const Built::Read &read : built.reads) {
            const Lane lane{made.join.wall.n(read.line), made.join.wall.widths[read.line]};
            for (const int half : {0, 1}) {
                if ((read.halves & (1 << half)) == 0)
                    continue;
                const double from_z{h * read.layer + half * h / 2.};
                result = std::min(result,
                    model.fill(lane, from_z, from_z + h / 2., read.from - built.origin, read.to - built.origin, 1.));
            }
        }
    }
    for (const Built::Across &line : built.across) {
        const double angle{std::atan2(line.b.y - line.a.y, line.b.x - line.a.x)};
        const Frame turned{angle, 0.};
        const Place from{turned.to_wall(line.a)}, to{turned.to_wall(line.b)};
        if (to.x - from.x < 1.)
            continue;
        Model model{Printer{}, turned, {from.x - 1., to.x + 1., from.y - 1., from.y + 1.}, 0., from.y - line.width / 2.};
        if (built.before)
            model.prefill([&](const double s, const double n) {
                const Place at{built.frame.to_wall(turned.to_plan(s, n))};
                return built.before(at.x + built.origin, at.y);
            });
        for (const Pass &pass : built.passes)
            model.lay(pass, Readings[0]);
        const Lane lane{from.y, line.width};
        for (const double z : {line.from_z, line.from_z + h / 2.})
            result = std::min(result, model.fill(lane, z, z + h / 2., from.x, to.x, 1.));
    }
    return result;
}

// The worst share by which the passes of a case bring more or less than its lines need; a line across the wall has no
// such account.
double worst_sum(const Case &made)
{
    double worst{0.};
    for (const Built::Read &read : made.built.reads)
        worst = std::max(worst, std::abs(sum_of(made.join, made.built, read) - 1.));
    return worst;
}

// judge() of arachne3d_joins.hpp takes two of its readings over the lines along the wall only: the finer one when the
// coarse and the fine reading differ by more than the error limit, and the older one which can save a case from "ruled
// out". With lines across the wall the first leaves a case "not judged", and the second saves it by the wall's reading,
// or by none at all. Both are taken over the lines across the wall here, and the result follows by judge()'s own rule
// with its own limits. A line across which is at the bar in plan needs no saving and is not read the older way.
void across_readings(const Case &made, Verdict &verdict)
{
    const Built &built{made.built};
    const double h{built.layer};
    if (verdict.result == Result::NotJudged) {
        if (verdict.plan.line != 99)
            return;
        double finer{1e9};
        for (const Built::Across &line : built.across)
            finer = std::min(finer, across_fill(built, line, Readings[0], 0.00125));
        const double e{std::max(ErrorFloor, std::abs(verdict.plan.value - finer))};
        if (e > ErrorLimit)
            return;
        verdict.e = e;
    }
    const bool below{verdict.plan.value < Bar - verdict.e};
    double older{1e9};
    bool marked{false};
    if (below && !built.reads.empty()) {
        const Model model{model_of(built, Readings[2], Printer{}.column)};
        older = lowest_of(made.join, built, model).value;
        marked = model.older_marked();
    }
    double strict{1e9};
    for (const Built::Across &line : built.across) {
        const double angle{std::atan2(line.b.y - line.a.y, line.b.x - line.a.x)};
        const Frame turned{angle, 0.};
        const Place from{turned.to_wall(line.a)}, to{turned.to_wall(line.b)};
        const auto read = [&](const Reading &reading, bool *turns) {
            Model model{Printer{}, turned, {from.x - 1., to.x + 1., from.y - 1., from.y + 1.}, 0.,
                from.y - line.width / 2.};
            if (built.before)
                model.prefill([&](const double s, const double n) {
                    const Place at{built.frame.to_wall(turned.to_plan(s, n))};
                    return built.before(at.x + built.origin, at.y);
                });
            for (const Pass &pass : built.passes)
                model.lay(pass, reading);
            if (turns != nullptr)
                *turns = model.older_marked();
            const Lane lane{from.y, line.width};
            return std::min(model.fill(lane, line.from_z, line.from_z + h / 2., from.x, to.x),
                model.fill(lane, line.from_z + h / 2., line.from_z + h, from.x, to.x));
        };
        strict = std::min(strict, read(Readings[1], nullptr));
        if (!below || across_fill(built, line, Readings[0], Printer{}.column) >= Bar - verdict.e)
            continue;
        bool turns{false};
        older = std::min(older, read(Readings[2], &turns));
        marked = marked || turns;
    }
    verdict.strict = verdict.strict > 1e8 ? strict : std::min(verdict.strict, strict);
    bool saved{false};
    if (below) {
        verdict.older = older;
        saved = !marked && older >= OlderSaves;
    }
    verdict.result = below && !saved ? Result::RuledOut :
        !verdict.broken.empty()      ? Result::Breaks :
        below                        ? Result::Open :
        verdict.plan.value < Bar + verdict.e ? Result::AtBar :
                                               Result::Meets;
}

struct Judged
{
    Verdict verdict;
    double over_1mm{0.};
};

std::vector<Judged> judged(const std::vector<Case> &cases, const std::string &pictures = {})
{
    std::vector<Judged> result(cases.size());
    side_by_side(cases.size(), [&](const std::size_t i) {
        result[i] = {judge(cases[i].join, cases[i].built), lowest_over_1mm(cases[i])};
        if (!cases[i].built.across.empty())
            across_readings(cases[i], result[i].verdict);
        if (!pictures.empty()) {
            std::string name{cases[i].key()};
            for (char &c : name)
                if (c == ' ' || c == ',' || c == '/' || c == '%')
                    c = '_';
            draw(cases[i].join, cases[i].built, pictures + "/" + name + ".svg");
        }
        std::fprintf(stderr, "%s\t%s\n", cases[i].key().c_str(), result[i].verdict.row().c_str());
    });
    return result;
}

struct Recorded
{
    const char *key;
    Result result;
    double p;
};

void check_recorded(const std::vector<Case> &cases, const std::vector<Judged> &found,
    const std::vector<Recorded> &recorded)
{
    std::map<std::string, Recorded> known;
    for (const Recorded &record : recorded)
        known.emplace(record.key, record);
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const Verdict &verdict{found[i].verdict};
        INFO(cases[i].key() << ": " << Verdict::head() << " = " << verdict.row());
        const auto record{known.find(cases[i].key())};
        CHECK(record != known.end());
        if (record == known.end())
            continue;
        CHECK(std::string{name_of(verdict.result)} == name_of(record->second.result));
        CHECK(verdict.plan.value == Approx(record->second.p).margin(0.0015));
        if (record->second.result == Result::Meets) {
            CHECK(verdict.plan.value >= Bar + verdict.e);
            CHECK(verdict.dent <= FaceLimit);
            CHECK(verdict.bump <= FaceLimit);
            CHECK(verdict.sink <= SinkLimit);
            CHECK(verdict.layer_off <= LayerLimit);
            CHECK(verdict.line_off <= LineLimit);
            CHECK(verdict.excess <= ExcessLimit + 1e-6);
            CHECK(verdict.overflow <= OverflowLimit);
            CHECK(verdict.face_overflow <= 1e-6);
        }
    }
}

// Result and lowest fill of the cases the report stands on (audit 2026-12-29-065); A3D_OUT writes all of them.
const std::vector<Recorded> RecordedCore{
    {"L0 2x.42, unbroken", Result::Meets, 1.0000},
    {"L0 pot, unbroken", Result::Meets, 1.0000},
    {"L0 2x.42, scarf seams, R 5b", Result::Open, 0.9691},
    {"L0 2x.42, scarf seams, R 10b", Result::AtBar, 0.9894},
    {"L0 pot, scarf seams, R 10b", Result::Open, 0.9770},
    {"L1a 2x.42 10, gap 0", Result::Breaks, 0.8551},
    {"L1a 2x.42 10, gap 0.06", Result::RuledOut, 0.7963},
    {"L1a 2x.42 10, gap 0, late 5", Result::Breaks, 0.8544},
    {"L1a 2x.42 01, gap 0", Result::Open, 0.8550},
    {"L1b 2x.42 10, gap 0", Result::Breaks, 1.0000},
    {"L1c 2x.42 10, late leaf, R 5b", Result::Open, 0.9725},
    {"L1c 2x.42 10, late leaf, R 10b", Result::AtBar, 0.9918},
    {"L1c 2x.42 01, late leaf, R 10b", Result::AtBar, 0.9918},
    {"L1c pot 10, late leaf, R 10b", Result::Open, 0.9791},
    {"L1c pot 01, late leaf, R 10b", Result::Meets, 0.9949},
    {"L1c 2x.42 10, piece after, R 10b", Result::RuledOut, 0.7560},
    {"L1c 2x.42 10, piece before, R 10b", Result::RuledOut, 0.8488},
    {"L1d 2x.42 10, R 10b", Result::RuledOut, 0.7597},
    {"L1d 2x.42 10, late, R 10b", Result::RuledOut, 0.7599},
    {"L2 2x.42 10, no plastic, gap 0.06", Result::RuledOut, 0.7856},
    {"L2 2x.42 10, no plastic, gap 0", Result::Breaks, 0.8422},
    {"L3 2x.42 leaving 0, lap closes over the wedge, no plastic, R 5", Result::Open, 0.8579},
    {"L4 3 lanes, stretch 10, change 2, face not there", Result::RuledOut, 0.8949},
    {"L5 90 deg, wall before, no overlap", Result::RuledOut, 0.9705},
    {"L5 45 deg, wall before, no overlap", Result::Meets, 0.9992},
    {"L6 90 deg, wall before, no overlap", Result::RuledOut, 0.9265},
    {"L6 45 deg, wall before, no overlap", Result::Meets, 0.9990},
    {"L6 45 deg, wall before, overlap 15%", Result::RuledOut, 0.8067},
    {"L7 90 deg, no wall, no overlap", Result::RuledOut, 0.9212},
    {"L7 45 deg, no wall, no overlap", Result::Meets, 0.9990},
    {"L7 90 deg, no wall, overlap 15%", Result::RuledOut, 0.8512},
    {"L8 no join, 1 lanes", Result::RuledOut, 0.9212},
    {"L8 W4 climb, R 5a", Result::RuledOut, 0.9212},
    {"L9 90 deg, R 5c, line left whole", Result::Meets, 1.0000},
    {"L9 45 deg, R 5a, thinned", Result::RuledOut, 0.9684},
    {"L10 2x.42, tall 0.42 10, late leaf, R 10b", Result::AtBar, 0.9916},
    {"L10 pot, tall 0.64 01, late leaf, R 10b", Result::Meets, 0.9950},
    {"L10 climb on a face, tall 0.64, lane below whole, lane after, R 5c", Result::Meets, 1.0000},
    {"L11 3x.42 02, gap 0", Result::Breaks, 0.8529},
    {"L11 3x.42 02, gap 0.06", Result::RuledOut, 0.8001},
    {"L12 2x.42, inward then up, R 5a", Result::Open, 0.9762},
    {"L12 2x.42, inward then up, R 10b", Result::Breaks, 0.9947},
    {"L12 pot, across, R 5c", Result::RuledOut, 0.9307},
    {"L13 lines at 90 deg, turn 90", Result::Meets, 1.0000},
    {"L13 lines at 60 deg, turn 120", Result::Meets, 0.9970},
    {"L14 3x.42 12, no plastic, taken up 0 on, gap 0", Result::Open, 0.8599},
    {"L14 3x.42 12, no plastic, taken up 0.42 on, gap 0", Result::RuledOut, 0.1425},
    {"L15 no plastic, gap 0", Result::Open, 0.8423},
    {"C on a face, lane below whole, alone, R 5b", Result::Meets, 0.9952},
    {"C on a face, on a climb, alone, R 5b", Result::Meets, 1.0000},
    {"C on a face, lane below whole, lanes beside before, R 5b", Result::Breaks, 0.9952},
    {"E14 L1c late leaf 10, R 10b, width 0.34", Result::Meets, 0.9969},
    {"E14 L1c late leaf 10, R 10b, width 0.56", Result::Open, 0.9833},
    {"E14 L9 90 deg, R 5b, width 0.68", Result::RuledOut, 0.9825},
};

} // namespace

// Cheap: no model. Every case's passes bring what the lines read of it need.
TEST_CASE("Arachne 3D links: what the passes bring", "[Arachne3D][Links]")
{
    const std::vector<Case> cases{all_cases()};
    std::set<std::string> keys;
    for (const Case &made : cases) {
        INFO(made.key());
        CHECK(keys.insert(made.key()).second);
        CHECK(worst_sum(made) <= 0.002);
    }
}

TEST_CASE("Arachne 3D links: the cases the report stands on", "[Arachne3D][Links]")
{
    std::set<std::string> wanted;
    for (const Recorded &record : RecordedCore)
        wanted.insert(record.key);
    std::vector<Case> cases;
    for (Case &made : all_cases())
        if (wanted.count(made.key()) != 0)
            cases.push_back(std::move(made));
    CHECK(cases.size() == RecordedCore.size());
    check_recorded(cases, judged(cases), RecordedCore);
}

// Every length of a case doubled, the nozzle's flat and the model's own cells with it: the same fill shows that the
// model, and with it the table, has no length of its own (E14). The limits in mm (face, sink) do not double with it.
TEST_CASE("Arachne 3D links: every length doubled", "[Arachne3D][Links]")
{
    const Case made{leaf_case("2x.42 10, late leaf, R 10b", TwoLines.widths, 10., Lagged, false, 1, 0)};
    Case twice{made};
    for (double &width : twice.join.wall.widths)
        width *= 2.;
    Built &built{twice.built};
    built.layer *= 2., built.origin *= 2., built.align *= 2.;
    built.region = {2. * built.region.s_from, 2. * built.region.s_to, 2. * built.region.n_from,
        2. * built.region.n_to};
    for (Pass &pass : built.passes) {
        pass.layer *= 2.;
        for (Node &node : pass.nodes)
            node = {2. * node.x, 2. * node.y, 2. * node.z, 4. * node.section};
    }
    for (auto &read : built.reads)
        read.from *= 2., read.to *= 2.;
    REQUIRE_FALSE(built.before);
    Printer printer;
    printer.flat_diameter *= 2., printer.column *= 2., printer.piece *= 2.;
    Model model{printer, built.frame,
        {built.region.s_from - built.origin, built.region.s_to - built.origin, built.region.n_from,
            built.region.n_to},
        0., built.align};
    for (const Pass &pass : built.passes)
        model.lay(pass, Readings[0]);
    const double fill{lowest_of(twice.join, built, model).value};
    const double once{
        lowest_of(made.join, made.built, model_of(made.built, Readings[0], Printer{}.column)).value};
    INFO("once " << once << ", doubled " << fill);
    CHECK(fill == Approx(once).margin(0.002));
}

TEST_CASE("Arachne 3D links: every case", "[.][Arachne3D][LinksTable]")
{
    const char *out{std::getenv("A3D_OUT")};
    REQUIRE(out != nullptr);
    // A3D_ONLY: ids, separated by commas, each the whole id. A3D_SLICE "k/n": every n-th of them, so that a long list
    // leaves the machine to others between its parts.
    const char *only{std::getenv("A3D_ONLY")};
    int part{0}, parts{1};
    if (const char *slice{std::getenv("A3D_SLICE")})
        REQUIRE(std::sscanf(slice, "%d/%d", &part, &parts) == 2);
    std::vector<Case> cases;
    int count{0};
    for (Case &made : all_cases())
        if ((only == nullptr || ("," + std::string{only} + ",").find("," + made.id + ",") != std::string::npos) &&
            count++ % parts == part)
            cases.push_back(std::move(made));
    const std::vector<Judged> found{judged(cases, std::getenv("A3D_PICTURES") ? std::string{out} + "/pictures" : "")};
    const std::string name{std::string{out} + "/links" + (only ? std::string{"-"} + only : std::string{}) +
        (parts > 1 ? "-" + std::to_string(part) : std::string{}) + ".tsv"};
    std::FILE *table{std::fopen(name.c_str(), "w")};
    REQUIRE(table != nullptr);
    std::fprintf(table, "id\tcase\tsums off\t1 mm\t%s\n", Verdict::head());
    for (std::size_t i = 0; i < cases.size(); ++i)
        std::fprintf(table, "%s\t%s\t%.4f\t%.4f\t%s\n", cases[i].id.c_str(), cases[i].name.c_str(), worst_sum(cases[i]),
            found[i].over_1mm, found[i].verdict.row().c_str());
    std::fclose(table);
}

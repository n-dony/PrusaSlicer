// Continuous routes: match with the Python prototypes.
//
// The references are one upper layer of the prototype G-code, in tests/data/continuous_routes. They are
// made again with routes-baseline/reference/make_references.py and compared here the way
// docs/superpowers/tools/route_profile.py compares two files.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "libslic3r/Flow.hpp"
#include "libslic3r/GCode/RouteGeometry.hpp"
#include "libslic3r/GCode/RouteHalfHeight.hpp"
#include "libslic3r/GCode/RouteOneCrossing.hpp"
#include "libslic3r/GCode/RouteTopology.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using namespace Slic3r::GCode::Routes;

namespace {

// The wall of one layer as points. `flow` and `length` belong to the segment that ends at the point.
struct Profile
{
    std::vector<double> t, radius, height, flow, length;

    void add(const double at, const double r, const double h, const double f, const double l)
    {
        // Rounding may step back by a few micrometres.
        t.push_back(t.empty() ? at : std::max(at, t.back()));
        radius.push_back(r);
        height.push_back(h);
        flow.push_back(f);
        length.push_back(l);
    }
};

// The value of one "key" in the JSON of the "# params" line.
double number(const std::string &params, const std::string &key)
{
    const std::size_t at{params.find("\"" + key + "\": ")};
    REQUIRE(at != std::string::npos);
    return std::stod(params.substr(at + key.size() + 4));
}

std::vector<double> numbers(const std::string &params, const std::string &key)
{
    std::size_t at{params.find("\"" + key + "\": [")};
    REQUIRE(at != std::string::npos);
    at += key.size() + 5;
    std::istringstream list{params.substr(at, params.find(']', at) - at)};
    std::vector<double> result;
    for (std::string item; std::getline(list, item, ',');)
        result.push_back(std::stod(item));
    return result;
}

struct Reference
{
    std::string params;
    Profile profile;
};

Reference read_reference(const std::string &name)
{
    std::ifstream file{std::string(TEST_DATA_DIR) + "/continuous_routes/" + name + ".csv"};
    REQUIRE(file.good());
    Reference result;
    for (std::string line; std::getline(file, line);) {
        if (line.rfind("# params = ", 0) == 0)
            result.params = line;
        else if (!line.empty() && line.front() != '#' && line.front() != 't') {
            std::istringstream row{line};
            std::vector<double> values;
            for (std::string item; std::getline(row, item, ',');)
                values.push_back(std::stod(item));
            REQUIRE(values.size() == 5);
            result.profile.add(values[0], values[1], values[2], values[3], values[4]);
        }
    }
    REQUIRE(result.profile.t.size() > 100);
    return result;
}

LoopLine circle(const double radius, const ExtrusionAttributes &attributes)
{
    constexpr int count{1440};
    std::vector<Vec2d> points;
    for (int i = 0; i <= count; ++i) {
        const double angle{2. * PI * (i % count) / count};
        points.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    return make_loop_line(points, std::vector<ExtrusionAttributes>(count, attributes));
}

// The same ring as the prototype's, with the plan of the reference's route and the points of build().
Profile built_profile(const std::string &params)
{
    const double width{number(params, "width")};
    const double layer_height{number(params, "layer_height")};
    const double radius{number(params, "radius")};
    const double seam{number(params, "seam_angle") * PI / 180.};
    const double bead_area{number(params, "bead_area")};
    const float spacing{Flow::rounded_rectangle_extrusion_spacing(float(width), float(layer_height))};
    const ExtrusionAttributes attributes{
        ExtrusionRole::Perimeter, ExtrusionFlow{layer_height * spacing, float(width), float(layer_height)}};

    std::vector<LoopLine> loops;
    std::vector<double> lengths;
    for (const double r : numbers(params, "radii")) {
        loops.push_back(circle(r, attributes));
        lengths.push_back(loops.back().arc.back());
    }
    REQUIRE(loops.size() == std::size_t(number(params, "loops")));
    const double link{number(params, "link_length")};
    // Route B has a ramp of its own length in the place of the overlap.
    const bool halves{params.find("\"continuous_route\": \"half_height\"") != std::string::npos};
    // Variant b1 lays the internals whole, b3 in two parts.
    const bool whole{params.find("\"variant\": \"b1\"") != std::string::npos};
    // The prototypes have no flow rule at joints.
    const Shape shape{link, halves ? 0. : link * number(params, "overlap") / 100.,
        halves ? number(params, "ramp_length") : 3., number(params, "taper_fraction"), number(params, "steepness"),
        false};

    const bool crosses_once{params.find("\"continuous_route\": \"one_crossing\"") != std::string::npos};
    const auto plan_of{halves       ? (whole ? half_height : half_height_half_loops) :
                       crosses_once ? one_crossing :
                                      half_loops};
    const PlanResult planned{plan_of({lengths, number(params, "offset_fraction") * lengths.back(), shape})};
    REQUIRE(planned.plan.has_value());
    const std::optional<Built> built{build(loops, *planned.plan, shape, lengths.back() * seam / (2. * PI))};
    REQUIRE(built.has_value());

    Profile profile;
    double angle{0.}, previous{0.};
    for (std::size_t i = 0; i < built->samples.size(); ++i) {
        const Sample &sample{built->samples[i]};
        const double now{std::atan2(sample.point.y(), sample.point.x())};
        angle = i == 0 ? std::remainder(now - seam, 2. * PI) : angle + std::remainder(now - previous, 2. * PI);
        previous = now;
        profile.add(angle * radius, sample.point.norm(), sample.z * layer_height, sample.section / bead_area,
            i == 0 ? 0. : (sample.point - built->samples[i - 1].point).norm());
    }
    profile.flow.front() = profile.flow[1];
    return profile;
}

double interpolate(const double x, const std::vector<double> &xs, const std::vector<double> &ys)
{
    const std::size_t i{std::size_t(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin())};
    if (i == 0)
        return ys.front();
    if (i >= xs.size())
        return ys.back();
    return ys[i - 1] + (ys[i] - ys[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
}

std::vector<double> cumulative(const std::vector<double> &values)
{
    std::vector<double> result;
    double total{0.};
    for (const double value : values)
        result.push_back(total += value);
    return result;
}

struct Difference
{
    double radius{0.}, height{0.}, flow{0.}; // the largest
    double volume{0.};                       // of the reference volume
    double start{0.}, end{0.};               // mm
};

// At the same place t, with the flow as the volume over `window` mm: 0.5 mm, as route_profile.py --compare.
Difference compare(const Profile &built, const Profile &reference, const double external_radius, const double bead_area,
    const double window)
{
    constexpr double grid{0.05};
    // The same place may be a whole number of turns apart.
    const double turn{2. * PI * external_radius};
    const double shift{std::round((built.t.front() - reference.t.front()) / turn) * turn};
    std::vector<double> t{reference.t};
    for (double &value : t)
        value += shift;

    const auto volumes = [bead_area](const Profile &profile) {
        std::vector<double> result;
        for (std::size_t i = 0; i < profile.flow.size(); ++i)
            result.push_back(profile.flow[i] * profile.length[i] * bead_area);
        return cumulative(result);
    };
    const std::vector<double> volume_a{volumes(built)}, volume_b{volumes(reference)};
    const std::vector<double> length_a{cumulative(built.length)}, length_b{cumulative(reference.length)};
    const auto flow = [bead_area, window](const double at, const std::vector<double> &ts, const std::vector<double> &volume,
                          const std::vector<double> &length) {
        const double low{std::max(ts.front(), at - window / 2.)}, high{std::min(ts.back(), at + window / 2.)};
        const double path{interpolate(high, ts, length) - interpolate(low, ts, length)};
        return path > 0. ? (interpolate(high, ts, volume) - interpolate(low, ts, volume)) / (path * bead_area) : 0.;
    };

    Difference result;
    const double low{std::max(built.t.front(), t.front())}, high{std::min(built.t.back(), t.back())};
    REQUIRE(high > low);
    for (int i = 0; low + i * grid <= high; ++i) {
        const double at{low + i * grid};
        result.radius = std::max(result.radius,
            std::abs(interpolate(at, built.t, built.radius) - interpolate(at, t, reference.radius)));
        result.height = std::max(result.height,
            std::abs(interpolate(at, built.t, built.height) - interpolate(at, t, reference.height)));
        result.flow = std::max(
            result.flow, std::abs(flow(at, built.t, volume_a, length_a) - flow(at, t, volume_b, length_b)));
    }
    result.volume = volume_a.back() / volume_b.back() - 1.;
    result.start = built.t.front() - t.front();
    result.end = built.t.back() - t.back();
    return result;
}

} // namespace

namespace {

// The tolerances of STEP-12.
void check_references(const std::vector<std::string> &names, const double window = 0.5)
{
    for (const std::string &name : names) {
        const Reference reference{read_reference(name)};
        const Difference largest{compare(built_profile(reference.params), reference.profile,
            number(reference.params, "radius"), number(reference.params, "bead_area"), window)};
        INFO(name << ": radius " << largest.radius << " mm, height " << largest.height << " mm, flow "
                  << largest.flow << " of a bead, volume " << 100. * largest.volume << " %, ends "
                  << largest.start << " and " << largest.end << " mm");
        CHECK(largest.radius <= 0.03);
        CHECK(largest.height <= 0.002);
        CHECK(largest.flow <= 0.03);
        CHECK(std::abs(largest.volume) <= 0.005);
        CHECK(std::abs(largest.start) <= 0.5);
        CHECK(std::abs(largest.end) <= 0.5);
    }
}

} // namespace

TEST_CASE("Half loops match the prototype of route A", "[Routes][Prototype]")
{
    // The last one is the reference of the taper on a joint without overlap.
    check_references({"half_loops_n2", "half_loops_n3", "half_loops_n4", "half_loops_n4_taper_full",
        "half_loops_n4_ov0", "half_loops_n4_ov0_taper_full"});
}

// The flow of the segment of `profile` which holds the middle of each segment of the reference, taken
// between the middles of its own segments. On the ramp and its fade both are cut at the same places, so a
// shift of a few micrometres does not fail this.
double middle_flow_difference(const Profile &built, const Profile &reference, const double external_radius)
{
    const double turn{2. * PI * external_radius};
    const double shift{std::round((built.t.front() - reference.t.front()) / turn) * turn};
    std::vector<double> at, flow;
    for (std::size_t i = 1; i < built.t.size(); ++i) {
        at.push_back((built.t[i - 1] + built.t[i]) / 2.);
        flow.push_back(built.flow[i]);
    }
    double largest{0.};
    // The first and last segments of a path carry next to nothing and are cut elsewhere.
    for (std::size_t i = 2; i + 1 < reference.t.size(); ++i) {
        const double middle{(reference.t[i - 1] + reference.t[i]) / 2. + shift};
        largest = std::max(largest, std::abs(interpolate(middle, at, flow) - reference.flow[i]));
    }
    return largest;
}

TEST_CASE("Half height matches the prototype of route B", "[Routes][Prototype]")
{
    const std::vector<std::string> names{
        "half_height_n3_ramp3", "half_height_n3_ramp5", "half_height_n4_ramp3", "half_height_n4_ramp5",
        "half_height_whole_n3_ramp3", "half_height_whole_n4_ramp3"};
    // The prototype writes the ramp and its fade in moves of 1 mm, build() in shorter ones (STEP-38): the flow
    // is compared over one of its moves, in which the two lay the same plastic.
    check_references(names, 1.);
    for (const std::string &name : names) {
        const Reference reference{read_reference(name)};
        const double largest{middle_flow_difference(
            built_profile(reference.params), reference.profile, number(reference.params, "radius"))};
        INFO(name << ": flow at segment middles " << largest << " of a bead");
        CHECK(largest <= 0.03);
    }
}

TEST_CASE("One crossing matches the prototype of route C", "[Routes][Prototype]")
{
    check_references({"one_crossing_n3", "one_crossing_n4"});
}

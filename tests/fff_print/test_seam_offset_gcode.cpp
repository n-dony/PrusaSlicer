// Internal seam offset: where the loops start in the G-code.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <string>
#include <vector>

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"

#include "seam_offset_fixtures.hpp"

using namespace Slic3r;
using namespace SeamOffsetTest;

namespace {

constexpr double tolerance{0.1};

// The loops of a layer, longest first: of concentric circles, from the outermost in.
std::vector<ReadLoop> by_length(std::vector<ReadLoop> loops)
{
    std::stable_sort(loops.begin(), loops.end(), [](const ReadLoop &a, const ReadLoop &b) {
        return closed_length(a.body()) > closed_length(b.body());
    });
    return loops;
}

std::vector<Vec2d> external_starts(const std::vector<ReadLoop> &loops)
{
    std::vector<Vec2d> starts;
    for (const ReadLoop &loop : loops)
        if (loop.external())
            starts.push_back(loop.points.front());
    return starts;
}

void check_same_points(const std::vector<ReadLoop> &first, const std::vector<ReadLoop> &second)
{
    REQUIRE(first.size() == second.size());
    for (std::size_t i{0}; i < first.size(); ++i) {
        INFO("loop " << i << " of layer " << first[i].layer);
        REQUIRE(first[i].points.size() == second[i].points.size());
        for (std::size_t j{0}; j < first[i].points.size(); ++j)
            REQUIRE((first[i].points[j] - second[i].points[j]).norm() < 1e-6);
    }
}

ExtrusionLoop *internal_loop(const ExtrusionEntityCollection &collection)
{
    for (ExtrusionEntity *entity : collection.entities) {
        if (const auto *child{dynamic_cast<const ExtrusionEntityCollection *>(entity)}) {
            if (ExtrusionLoop *loop{internal_loop(*child)})
                return loop;
        } else if (auto *loop{dynamic_cast<ExtrusionLoop *>(entity)}) {
            if (!loop->paths.front().role().is_external_perimeter())
                return loop;
        }
    }
    return nullptr;
}

} // namespace

TEST_CASE("Seam offset: internal starts on a cylinder", "[SeamOffset][Gcode]")
{
    for (const bool clockwise : {false, true}) {
        for (const std::string offset : {"50%", "25%", "10"}) {
            const std::vector<ReadLoop> loops{read_loops(slice(
                gcode_config({
                    {"perimeters", "4"},
                    {"prefer_clockwise_movements", clockwise ? "1" : "0"},
                    {"internal_seam_offset", offset},
                }),
                cylinder()
            ))};
            for (int layer{0}; layer < 5; ++layer) {
                const std::vector<ReadLoop> level{by_length(loops_of_layer(loops, layer))};
                REQUIRE(level.size() == 4);
                REQUIRE(level.front().external());
                CHECK((signed_area(level.front().points) < 0.) == clockwise);
                const Vec2d reference{level.front().points.front()};
                for (std::size_t k{1}; k < level.size(); ++k) {
                    const std::vector<Vec2d> &points{level[k].points};
                    const double length{closed_length(points)};
                    const double value{offset == "10" ? 10. : (offset == "50%" ? 0.5 : 0.25) * length};
                    const double expected{k % 2 == 1 ? value : 0.};
                    const double ahead{offset_ahead(points, reference)};
                    INFO("offset " << offset << (clockwise ? " clockwise" : "") << ", layer " << layer
                                   << ", perimeter " << k << ": " << ahead << " of " << length
                                   << ", expected " << expected);
                    CHECK(arc_error(ahead, expected, length) < tolerance);
                }
            }
        }
    }
}

TEST_CASE("Seam offset: thin rings start as in the pictures", "[SeamOffset][Gcode]")
{
    for (const std::size_t internals : {1u, 0u}) {
        const std::vector<ReadLoop> loops{read_loops(
            slice(gcode_config({{"internal_seam_offset", "50%"}}), ring(internals == 1 ? 1.3 : 0.9))
        )};
        for (int layer{0}; layer < 5; ++layer) {
            INFO(internals << " internals, layer " << layer);
            // Contour external, internals, hole external.
            const std::vector<ReadLoop> level{by_length(loops_of_layer(loops, layer))};
            REQUIRE(level.size() == internals + 2);
            REQUIRE(level.front().external());
            REQUIRE(level.back().external());
            const Vec2d reference{level.front().points.front()};
            for (std::size_t k{1}; k < level.size(); ++k) {
                const std::vector<Vec2d> &points{level[k].points};
                const double length{closed_length(points)};
                const double expected{k % 2 == 1 ? length / 2. : 0.};
                const double ahead{offset_ahead(points, reference)};
                INFO("perimeter " << k << ": " << ahead << " of " << length << ", expected " << expected);
                CHECK(arc_error(ahead, expected, length) < tolerance);
            }
        }
    }
}

TEST_CASE("Seam offset: external seams stay where the method puts them", "[SeamOffset][Gcode]")
{
    for (const std::string position : {"aligned", "rear", "random", "rotating"}) {
        std::vector<std::vector<Vec2d>> starts;
        for (const std::string offset : {"0", "50%"}) {
            starts.push_back(external_starts(read_loops(slice(
                gcode_config({
                    {"seam_position", position},
                    {"seam_rotation_sublayers", "loop"},
                    {"external_perimeter_sublayers", "2"},
                    {"internal_seam_offset", offset},
                }),
                cylinder()
            ))));
        }
        INFO(position);
        REQUIRE(starts[0].size() >= 8);
        REQUIRE(starts[0].size() == starts[1].size());
        for (std::size_t i{0}; i < starts[0].size(); ++i) {
            INFO("external " << i);
            CHECK((starts[0][i] - starts[1][i]).norm() < 1e-3);
        }
    }
}

TEST_CASE("Seam offset: nearest keeps one external place and no contact", "[SeamOffset][Gcode]")
{
    const std::vector<ReadLoop> loops{read_loops(
        slice(gcode_config({{"seam_position", "nearest"}, {"internal_seam_offset", "50%"}}), l_shape())
    )};
    const std::vector<Vec2d> externals{external_starts(loops)};
    REQUIRE(externals.size() == 10);
    for (const Vec2d &start : externals)
        CHECK((start - externals.front()).norm() < tolerance);

    for (int layer{0}; layer < 10; ++layer) {
        const std::vector<ReadLoop> level{loops_of_layer(loops, layer)};
        REQUIRE(level.size() == 3);
        for (std::size_t i{0}; i < level.size(); ++i)
            for (std::size_t j{i + 1}; j < level.size(); ++j) {
                INFO("layer " << layer << ", loops " << i << " and " << j);
                CHECK((level[i].points.front() - level[j].points.front()).norm()
                      >= 1.5 * (level[i].width + level[j].width) / 2.);
            }
    }
}

TEST_CASE("Seam offset: an offset of one object leaves the other alone", "[SeamOffset][Gcode]")
{
    const DynamicPrintConfig config{gcode_config({})};
    const auto sliced = [&config](const std::string &offset) {
        Object first{cylinder(), {60., 100.}};
        if (!offset.empty())
            first.overrides = {{"internal_seam_offset", offset}};
        return slice(config, std::vector<Object>{first, Object{cylinder(), {140., 100.}}});
    };
    const auto loops_of = [](const std::string &gcode, const bool first) {
        std::vector<ReadLoop> result;
        for (const ReadLoop &loop : read_loops(gcode))
            if ((loop.points.front().x() < 100.) == first)
                result.push_back(loop);
        return result;
    };

    const std::string plain{sliced("")};
    const std::string one{sliced("50%")};
    REQUIRE(loops_of(plain, false).size() == 15);
    check_same_points(loops_of(plain, false), loops_of(one, false));
    CHECK(body(plain) != body(one));
    // A percentage of 100 or more is off; only a per-object value can be one.
    CHECK(body(plain) == body(sliced("150%")));
}

TEST_CASE("Seam offset: offset 0 prints as before", "[SeamOffset][Gcode]")
{
    for (const std::string position : {"aligned", "nearest", "rotating"}) {
        const auto sliced = [&position](const std::string &holes) {
            DynamicPrintConfig config{gcode_config({{"seam_position", position}})};
            if (!holes.empty())
                config.set_deserialize_strict({{"internal_seam_offset", "0"}, {"internal_seam_offset_holes", holes}});
            return body(slice(config, ring(1.3)));
        };
        const std::string plain{sliced("")};
        for (const std::string holes : {"alternate", "same", "opposite"}) {
            INFO(position << ", " << holes);
            CHECK(plain == sliced(holes));
        }
    }
}

TEST_CASE("Seam offset: the stagger options are ignored with the offset on", "[SeamOffset][Gcode]")
{
    for (const std::string position : {"aligned", "nearest"}) {
        for (const std::string mode : {"depth", "half_loop"}) {
            const auto sliced = [&](const char *stagger) {
                return body(slice(
                    gcode_config({
                        {"seam_position", position},
                        {"staggered_inner_seams", stagger},
                        {"staggered_inner_seams_mode", mode},
                        {"internal_seam_offset", "25%"},
                    }),
                    cylinder()
                ));
            };
            INFO(position << ", " << mode);
            CHECK(sliced("0") == sliced("1"));
        }
    }
}

TEST_CASE("Seam offset: a loop which is no longer closed takes the old path", "[SeamOffset][Gcode]")
{
    for (const std::string position : {"aligned", "nearest"}) {
        const auto sliced = [&position](const char *stagger) {
            const auto print{apply_print(
                gcode_config({
                    {"seam_position", position},
                    {"staggered_inner_seams", stagger},
                    {"staggered_inner_seams_mode", "half_loop"},
                    {"internal_seam_offset", "50%"},
                }),
                {Object{cylinder()}}
            )};
            print->print.process();
            // What combining leaves of a loop when it removes a part of its paths.
            const Layer &layer{*print->print.objects().front()->layers()[2]};
            ExtrusionLoop *loop{internal_loop(layer.regions().front()->perimeters())};
            REQUIRE(loop != nullptr);
            loop->paths.back().polyline.points.pop_back();
            return body(Test::gcode(print->print));
        };
        INFO(position);
        std::string plain;
        REQUIRE_NOTHROW(plain = sliced("0"));
        CHECK(plain == sliced("1"));
    }
}

namespace {

constexpr double scarf_length{10.};
// The method's scarf measures its length on the slice outline, 0.225 mm beside an external loop.
constexpr double method_tolerance{0.2};

// The config of the scarf cases: `items` on top of contour scarfs of 10 mm, offset 50 %.
DynamicPrintConfig scarf_config(std::initializer_list<ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config{gcode_config({
        {"perimeters", "4"},
        {"internal_seam_offset", "50%"},
        {"scarf_seam_placement", "contours"},
        {"scarf_seam_only_on_smooth", "0"},
        {"scarf_seam_length", "10"},
        // A ramp over the whole layer height: its end can be told apart in the G-code.
        {"scarf_seam_start_height", "0"},
    })};
    config.set_deserialize_strict(items);
    return config;
}

// The arc from the start of the loop to the point where it reaches the full height.
double ramp_length(const ReadLoop &loop)
{
    double length{0.};
    for (std::size_t i{1}; i <= loop.full_height(); ++i)
        length += (loop.points[i] - loop.points[i - 1]).norm();
    return length;
}

} // namespace

TEST_CASE("Seam offset: scarf seams reach the full height at the offset", "[SeamOffset][Gcode]")
{
    // The places of the external seams: the starts without any scarf.
    const std::vector<ReadLoop> plain{read_loops(slice(
        gcode_config({{"perimeters", "4"}, {"internal_seam_offset", "50%"}}), cylinder()
    ))};

    for (const bool inner : {false, true}) {
        for (const bool clockwise : {false, true}) {
            for (const std::string offset : {"50%", "10"}) {
                const std::vector<ReadLoop> loops{read_loops(slice(
                    scarf_config({
                        {"internal_seam_offset", offset},
                        {"scarf_seam_on_inner_perimeters", inner ? "1" : "0"},
                        {"prefer_clockwise_movements", clockwise ? "1" : "0"},
                    }),
                    cylinder()
                ))};
                // The first layer has no scarf.
                for (int layer{1}; layer < 5; ++layer) {
                    const std::vector<ReadLoop> level{by_length(loops_of_layer(loops, layer))};
                    REQUIRE(level.size() == 4);
                    REQUIRE(level.front().external());
                    const Vec2d reference{level.front().body().front()};
                    INFO("offset " << offset << (inner ? ", inner scarf" : "") << (clockwise ? ", clockwise" : "")
                                   << ", layer " << layer);
                    // The method's seam is where the external scarf reaches the full height.
                    CHECK(std::abs(ramp_length(level.front()) - scarf_length) < method_tolerance);
                    if (!clockwise)
                        CHECK((reference - external_starts(loops_of_layer(plain, layer)).front()).norm() < tolerance);
                    for (std::size_t k{1}; k < level.size(); ++k) {
                        const std::vector<Vec2d> points{level[k].body()};
                        const double length{closed_length(points)};
                        const double value{offset == "10" ? 10. : length / 2.};
                        const double expected{k % 2 == 1 ? value : 0.};
                        const double ahead{offset_ahead(points, reference)};
                        INFO("perimeter " << k << ": " << ahead << " of " << length << ", expected " << expected);
                        CHECK(arc_error(ahead, expected, length) < tolerance);
                        CHECK(std::abs(ramp_length(level[k]) - (inner ? scarf_length : 0.)) < tolerance);
                    }
                }
            }
        }
    }
}

TEST_CASE("Seam offset: scarf seams of a thin ring", "[SeamOffset][Gcode]")
{
    for (const std::size_t internals : {1u, 0u}) {
        const std::vector<ReadLoop> loops{read_loops(slice(
            scarf_config({
                {"perimeters", "3"},
                {"scarf_seam_placement", "everywhere"},
                {"scarf_seam_on_inner_perimeters", "1"},
            }),
            ring(internals == 1 ? 1.3 : 0.9)
        ))};
        for (int layer{1}; layer < 5; ++layer) {
            INFO(internals << " internals, layer " << layer);
            const std::vector<ReadLoop> level{by_length(loops_of_layer(loops, layer))};
            REQUIRE(level.size() == internals + 2);
            const Vec2d reference{level.front().body().front()};
            for (std::size_t k{0}; k < level.size(); ++k) {
                const std::vector<Vec2d> points{level[k].body()};
                const double length{closed_length(points)};
                const double expected{k % 2 == 1 ? length / 2. : 0.};
                const double ahead{offset_ahead(points, reference)};
                INFO("perimeter " << k << ": " << ahead << " of " << length << ", expected " << expected);
                CHECK(arc_error(ahead, expected, length) < tolerance);
                CHECK(std::abs(ramp_length(level[k]) - scarf_length) < (k == 0 ? method_tolerance : tolerance));
            }
        }
    }
}

TEST_CASE("Seam offset: entire loop scarfs and scarfs longer than the loop", "[SeamOffset][Gcode]")
{
    const std::vector<ReadLoop> plain{read_loops(slice(
        gcode_config({{"perimeters", "4"}, {"internal_seam_offset", "50%"}}), cylinder()
    ))};
    for (const bool entire : {true, false}) {
        const std::vector<ReadLoop> loops{read_loops(slice(
            scarf_config({
                {"scarf_seam_on_inner_perimeters", "1"},
                {"scarf_seam_entire_loop", entire ? "1" : "0"},
                {"scarf_seam_length", entire ? "10" : "500"},
            }),
            cylinder()
        ))};
        for (int layer{1}; layer < 5; ++layer) {
            const std::vector<ReadLoop> level{by_length(loops_of_layer(loops, layer))};
            REQUIRE(level.size() == 4);
            const Vec2d reference{external_starts(loops_of_layer(plain, layer)).front()};
            // The same loops without a scarf, for their lengths.
            const std::vector<ReadLoop> flat{by_length(loops_of_layer(plain, layer))};
            for (std::size_t k{1}; k < level.size(); ++k) {
                // An entire loop scarf starts to rise at the start of the loop, a plain seam is flat.
                const std::vector<Vec2d> &points{level[k].points};
                const double length{closed_length(flat[k].points)};
                const double expected{k % 2 == 1 ? length / 2. : 0.};
                const double ahead{offset_ahead(points, reference)};
                INFO((entire ? "entire loop" : "too long") << ", layer " << layer << ", perimeter " << k << ": "
                                                          << ahead << " of " << length);
                CHECK(arc_error(ahead, expected, length) < tolerance);
                if (entire) {
                    // The end of a ramp this long is only known to the resolution of Z in the G-code.
                    CHECK(std::abs(ramp_length(level[k]) - length) < 0.5);
                } else {
                    CHECK(level[k].full_height() == 0);
                }
            }
        }
    }
}

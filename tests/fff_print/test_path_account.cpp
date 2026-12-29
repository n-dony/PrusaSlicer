// The one count of stops, retractions and travel (plan Arachne3D2, SH-01).
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "path_account.hpp"

using namespace RouteTest::Account;
using Catch::Approx;

namespace {

Bead bead(const double x0, const double x1, const int layer)
{
    return {layer, 0.2 * layer, 0, 0, {x0, 0.}, {x1, 0.}, {}, Reason::Island};
}

} // namespace

TEST_CASE("Path account: gaps of 1.4 and 1.6 mm are two stops and one retraction", "[Arachne3D][Account]")
{
    const std::vector<Bead> one_layer{bead(0., 10., 2), bead(11.4, 20., 2), bead(21.6, 30., 2)};
    const Count within{count_of(one_layer, {1.5, true})};
    CHECK(within.stops == 2);
    CHECK(within.retractions == 1);
    CHECK(within.travel == Approx(3.));

    // The same gaps at two layer changes.
    const std::vector<Bead> over_layers{bead(0., 10., 2), bead(11.4, 20., 3), bead(21.6, 30., 4)};
    CHECK(count_of(over_layers, {1.5, true}).stops == 2);
    CHECK(count_of(over_layers, {1.5, true}).retractions == 2);
    CHECK(count_of(over_layers, {1.5, false}).retractions == 1);

    // The first layer is left out; the way from it into the second is counted.
    const std::vector<Bead> from_first{bead(0., 10., 1), bead(20., 30., 1), bead(30., 40., 2)};
    const Count after{count_of(from_first, {1.5, true})};
    CHECK(after.stops == 1);
    CHECK(after.retractions == 1);
    CHECK(after.travel == Approx(0.).margin(1e-9));
}

TEST_CASE("Path account: today's G-code with a wipe and arcs and a break in one place", "[Arachne3D][Account]")
{
    std::istringstream file{"M83\n"
                            ";LAYER_CHANGE\n"
                            "G1 X0 Y0 F600\n"
                            "G1 X5 Y0 E.5\n"
                            ";LAYER_CHANGE\n"
                            "G1 E-.8\n"
                            "G1 Z.4\n"
                            "G1 X0 Y10\n"
                            "G1 E.8\n"
                            "G1 X10 Y10 E1\n"        // stop 1: a layer change, retracted
                            "G3 X20 Y10 I5 J0 E1\n"  // one bead with the line before
                            "G1 X19 Y10 E-.6\n"      // a wipe
                            "G1 X18 Y10 E-.2\n"
                            "G1 X18 Y15\n"
                            "G1 E.8\n"
                            "G1 X28 Y15 E1\n"        // stop 2: retracted once
                            "G1 X29.4 Y15\n"
                            "G1 X30 Y15 E.1\n"       // stop 3: too short to be retracted
                            "G2 X40 Y15 I5 J0\n"
                            "G1 X50 Y15 E1\n"        // stop 4: not retracted, though a planned order would be
                            "G1 Z.6\n"
                            "G1 X60 Y15 E1\n"};      // stop 5: at the same place after a break
    const Today today{today_of(file, {1.5, true})};
    CHECK(today.stops == 5);
    CHECK(today.retractions == 2);
    CHECK(today.by_rule == 3);
    CHECK(today.travel == Approx(std::hypot(5., 10.) + 5. + 1.4 + 5. * M_PI).margin(1e-3));
}

TEST_CASE("Path account: a list of a path written to a file and read back", "[Arachne3D][Account]")
{
    std::vector<Bead> beads{bead(0., 1., 1), bead(11., 20., 2), bead(20., 25., 2), bead(26., 30., 3)};
    beads[0].why.reset();
    beads[1].why = Reason::OtherPart;
    beads[1].detail = "near the face";
    beads[2].why.reset();
    beads[2].join = "W3 half";
    beads[3].part = 4;
    beads[3].copy = 1;

    std::stringstream file;
    write_beads(file, beads);
    const std::vector<Bead> read{read_beads(file)};
    REQUIRE(read.size() == beads.size());
    CHECK_FALSE(read[0].why);
    CHECK(read[1].layer == 2);
    CHECK(read[1].from.x() == Approx(11.));
    REQUIRE(read[1].why);
    CHECK(*read[1].why == Reason::OtherPart);
    CHECK(read[1].detail == "near the face");
    CHECK(read[2].join == "W3 half");
    CHECK(read[3].part == 4);
    CHECK(read[3].copy == 1);
    CHECK(read[3].height == Approx(0.6));
    // The same count from the file as from the list.
    const Count of_list{count_of(beads, {})}, of_file{count_of(read, {})};
    CHECK(of_file.stops == of_list.stops);
    CHECK(of_file.stops == 2);
    CHECK(of_file.retractions == of_list.retractions);
    CHECK(of_file.travel == Approx(of_list.travel));

    std::istringstream unknown{"2 0.4 0 0 0 0 1 0 Whim\n"};
    CHECK_THROWS(read_beads(unknown));
}

TEST_CASE("Path account: the rule of a planned retraction refuses what it does not cover", "[Arachne3D][Account]")
{
    std::map<std::string, std::string> settings{{"only_retract_when_crossing_perimeters", "0"},
        {"avoid_crossing_perimeters", "0"}, {"wipe", "0"}, {"filament_wipe", "nil"}};
    CHECK_FALSE(rule_refused(settings));
    settings["wipe"] = "1";
    CHECK(rule_refused(settings) == std::optional<std::string>{"wipe"});
    settings["filament_wipe"] = "0"; // the filament's value comes first
    CHECK_FALSE(rule_refused(settings));
    settings["filament_wipe"] = "1";
    CHECK(rule_refused(settings) == std::optional<std::string>{"wipe"});
    settings["filament_wipe"] = "nil";
    settings["wipe"] = "0";
    settings["avoid_crossing_perimeters"] = "1";
    CHECK(rule_refused(settings) == std::optional<std::string>{"avoid_crossing_perimeters"});

    std::istringstream file{"; wipe = 9\n; prusaslicer_config = begin\n; wipe = 1\n; prusaslicer_config = end\n"};
    CHECK(settings_in(file).at("wipe") == "1");
}

TEST_CASE("Path account: every reason has its own word and text", "[Arachne3D][Account]")
{
    std::set<std::string> words, texts;
    for (const ReasonName &one : reasons()) {
        words.insert(one.word);
        texts.insert(one.text);
        CHECK(reason_of(one.word) == one.reason);
        CHECK(name_of(one.reason) == std::string{one.text});
        CHECK((one.reason == Reason::Other) == (std::string{one.text} == "other"));
    }
    CHECK(words.size() == reasons().size());
    CHECK(texts.size() == reasons().size());
    for (const char *added : {"LinkTooLong", "LinkDoesNotFit", "OddEnds", "OrderRule", "NoResultForJoin", "ShortLoop",
             "OtherPart", "PlateTurn", "OtherFirst", "RowVisitedAgain", "CrossingNotUsed", "Branch", "HoleRefused",
             "OneWayLines", "Bridge"}) {
        INFO(added);
        CHECK(reason_of(added));
    }
}

// A3D_COUNT names G-code files and lists of a path (ending in .beads), separated by ':'. A3D_RETRACT_FROM and
// A3D_LAYER_CHANGE set the rule of a planned order, else 1.5 mm and on. A3D_SETTINGS names the G-code the lists were
// made from: a project which the rule does not cover is refused.
TEST_CASE("Path account: count files", "[.][Arachne3D][Account]")
{
    const char *files{std::getenv("A3D_COUNT")};
    if (files == nullptr)
        SKIP("A3D_COUNT is not set");
    Rules rules;
    if (const char *from{std::getenv("A3D_RETRACT_FROM")})
        rules.retract_from = std::atof(from);
    if (const char *change{std::getenv("A3D_LAYER_CHANGE")})
        rules.layer_change = std::atoi(change) != 0;

    if (const char *project{std::getenv("A3D_SETTINGS")}) {
        std::ifstream in{project};
        REQUIRE(in);
        const std::map<std::string, std::string> settings{settings_in(in)};
        REQUIRE_FALSE(settings.empty());
        const std::optional<std::string> refused{rule_refused(settings)};
        INFO("refused for " << refused.value_or(""));
        REQUIRE_FALSE(refused);
    }

    std::istringstream list{files};
    std::string file;
    std::ostringstream text;
    while (std::getline(list, file, ':')) {
        const std::string name{file.substr(file.find_last_of('/') + 1)};
        if (file.size() > 6 && file.substr(file.size() - 6) == ".beads") {
            std::ifstream in{file};
            REQUIRE(in);
            const std::vector<Bead> beads{read_beads(in)};
            const Count all{count_of(beads, rules)};
            text << name << ": stops " << all.stops << ", retractions " << all.retractions << ", travel "
                 << all.travel / 1000. << " m\n";
            std::map<std::string, Count> by_reason;
            for (const Stop &stop : stops_of(beads, rules)) {
                const Bead &to{beads[stop.bead]};
                Count &one{by_reason[to.why ? name_of(*to.why) : "no reason given"]};
                ++one.stops;
                one.retractions += stop.retraction;
            }
            for (const auto &[reason, one] : by_reason)
                text << "  " << reason << ": stops " << one.stops << ", retractions " << one.retractions << "\n";
        } else {
            const Today today{today_of(file, rules)};
            text << name << ": stops " << today.stops << ", retractions " << today.retractions << " (" << today.by_rule
                 << " by the rule of a planned order), travel " << today.travel / 1000. << " m\n";
        }
    }
    WARN(text.str());
}

// The pot as the build of 1790ed56c2 slices it, and the older print beside its project (A3D_ROOT: the folder of both).
TEST_CASE("Path account: the two prints of the pot", "[.][Arachne3D][Account]")
{
    const char *root{std::getenv("A3D_ROOT")};
    if (root == nullptr)
        SKIP("A3D_ROOT is not set");
    const Today current{today_of(std::string{root} + "/arachne3d-baseline/check-1790ed56c2/pot.gcode")};
    CHECK(current.retractions == 1327);
    const Today older{today_of(std::string{root} +
        "/test-models/SurPot_pot_gris_mk4-v2_0.4n_0.15mm_PETG_MK4IS_2h32m_M74off.gcode")};
    CHECK(older.retractions == 2072);
}

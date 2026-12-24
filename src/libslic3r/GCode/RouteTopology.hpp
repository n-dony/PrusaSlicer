#ifndef libslic3r_RouteTopology_hpp_
#define libslic3r_RouteTopology_hpp_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

// Continuous routes: which loop, where and in which order. No Print, Layer or config here.
namespace Slic3r::GCode::Routes {

enum class Level { Full, Lower, Upper };
enum class LinkKind { Crossing, Joint, Plain }; // Joint = onto or off an external

struct Link
{
    double at;
    std::size_t from, to;
    LinkKind kind;
    Level level_after{Level::Full};
};

struct Plan
{
    double start, end;      // wall coordinate; end >= start
    std::size_t first_loop; // 0-based, 0 = innermost (thin wall: the hole's external)
    Level first_level{Level::Full};
    std::vector<Link> links; // strictly increasing `at`
    bool end_ramps{false};   // narrowed beads at both ends (One crossing, Half height)
};

struct Shape
{
    double link, overlap, ramp, taper, steepness; // mm, mm, mm, 0..1, -
};

struct Request
{
    std::size_t loops;
    double length;
    double offset; // mm on the external
    Shape shape;
};

enum class Refusal { None, TooFewLoops, NoRoom };

struct PlanResult
{
    std::optional<Plan> plan;
    Refusal refusal{Refusal::None};
};

// Temporary, removed by STEP-10. Stub: no plan.
PlanResult plain_laps(const Request &request);

// Stub: every plan is invalid.
bool is_valid(const Plan &plan, std::size_t loops, double length, std::string *why = nullptr);

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteTopology_hpp_

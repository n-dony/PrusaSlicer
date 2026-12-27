#ifndef libslic3r_RouteCooling_hpp_
#define libslic3r_RouteCooling_hpp_

#include <charconv>
#include <cmath>
#include <string>
#include <string_view>

// Continuous routes: how the cooling slowdown keeps the speeds of the roles of a route apart. The export writes a tag
// behind the F of an element, PressureEqualizer hands it on, CoolingBuffer reads and removes it.
namespace Slic3r::GCode::Routes {

// The speed of the line of an element, without the limits of links, ramp and overhang, as a share of that of the
// fastest line of the route. The slowdown takes all of them as if they had that one's speed, so that it lowers them by
// the same factor, each no lower than the lowest speed allowed for the material: with the slowest line there the others
// go on, down to that speed as well, and the layer takes as long as without a route.
constexpr float NoCoolingShare{1.f};

constexpr std::string_view CoolingShareTag{";_ROUTE_SPEED"};

// Empty: nothing to say.
inline std::string cooling_share_tag(const float share)
{
    return share == NoCoolingShare ? std::string{} :
        std::string{CoolingShareTag} + std::to_string(std::lround(1e6 * share));
}

inline float cooling_share_from(const std::string_view line)
{
    const std::size_t at{line.find(CoolingShareTag)};
    if (at == std::string_view::npos)
        return NoCoolingShare;
    long share{0};
    const auto found{std::from_chars(line.data() + at + CoolingShareTag.size(), line.data() + line.size(), share)};
    return found.ec == std::errc() && share > 0 ? float(1e-6 * share) : NoCoolingShare;
}

} // namespace Slic3r::GCode::Routes

#endif // libslic3r_RouteCooling_hpp_

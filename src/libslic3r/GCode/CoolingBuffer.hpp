///|/ Copyright (c) Prusa Research 2017 - 2022 Vojtěch Bubník @bubnikv
///|/ Copyright (c) Slic3r 2016 Alessandro Ranellucci @alranel
///|/
///|/ ported from lib/Slic3r/GCode/CoolingBuffer.pm:
///|/ Copyright (c) Prusa Research 2016 - 2017 Vojtěch Bubník @bubnikv
///|/ Copyright (c) Slic3r 2013 - 2016 Alessandro Ranellucci @alranel
///|/ Copyright (c) 2016 Chow Loong Jin @hyperair
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_CoolingBuffer_hpp_
#define slic3r_CoolingBuffer_hpp_

#include <stddef.h>
#include <map>
#include <string>
#include <array>
#include <vector>
#include <cstddef>

#include "libslic3r/libslic3r.h"
#include "libslic3r/Point.hpp"

namespace Slic3r {

class GCodeGenerator;
class Layer;
struct PerExtruderAdjustments;
class PrintConfig;
class PrintObject;
enum class CoolingCombineLogicType;

// The cooling of combined layers which an object layer asks for, if that layer is combined or printed in external
// perimeter sub-layers. "As in the filament settings" is the filament's value here. A layer which asks for
// "Each layer on its own" makes no request: it is cooled on its own, as without one.
struct CombinedCoolingRequest
{
    const PrintObject      *object;
    double                  print_z;
    CoolingCombineLogicType logic;
    // Whether the print, the object or a height range chose it, rather than leaving it to the filament.
    bool                    chosen;
    // The layer's combined extrusions are all printed higher up, and it takes none from below.
    bool                    sub_layer;
    // Its combined group is not formed: a layer at one of the group's heights asks for "Each layer on its own".
    bool                    cooled_apart;
};

// A standalone G-code filter, to control cooling of the print.
// The G-code is processed per layer. Once a layer is collected, fan start / stop commands are edited
// and the print is modified to stretch over a minimum layer time.
//
// The simple it sounds, the actual implementation is significantly more complex.
// Namely, for a multi-extruder print, each material may require a different cooling logic.
// For example, some materials may not like to print too slowly, while with some materials 
// we may slow down significantly.
//
class CoolingBuffer {
public:
    CoolingBuffer(GCodeGenerator &gcodegen);
    void        reset(const Vec3d &position);
    void        set_current_extruder(unsigned int extruder_id) { m_current_extruder = extruder_id; }
    // requests: those of the object layers of this chunk. The buffered layers are cooled with "Top layer sets speed"
    // if any of their requests asks for it, else with "Whole group time" if any asks for that, else as the first
    // printing filament says.
    std::string process_layer(std::string &&gcode, size_t layer_id, bool flush, bool is_combine_sub_layer = false, size_t fan_group = 0,
                              const std::vector<CombinedCoolingRequest> &requests = {});
    std::string process_layer(const std::string &gcode, size_t layer_id, bool flush, bool is_combine_sub_layer = false, size_t fan_group = 0)
        { return this->process_layer(std::string(gcode), layer_id, flush, is_combine_sub_layer, fan_group); }
    // The chosen requests of "Whole group time" which lost against "Top layer sets speed" where that was applied.
    const std::vector<CombinedCoolingRequest>& overruled_requests() const { return m_overruled_requests; }
    // The chosen requests of layers which were cooled before their combined group was complete: they could not act.
    const std::vector<CombinedCoolingRequest>& cut_requests() const { return m_cut_requests; }
    // The chosen requests of layers whose group was not formed because of "Each layer on its own".
    const std::vector<CombinedCoolingRequest>& apart_requests() const { return m_apart_requests; }

private:
	CoolingBuffer& operator=(const CoolingBuffer&) = delete;
    std::vector<PerExtruderAdjustments> parse_layer_gcode(const std::string &gcode, std::array<float, 5> &current_pos) const;
    float       calculate_layer_slowdown(std::vector<PerExtruderAdjustments> &per_extruder_adjustments);
    // Apply slow down over G-code lines stored in per_extruder_adjustments, enable fan if needed.
    // Returns the adjusted G-code.
    std::string apply_layer_cooldown(const std::string &gcode, size_t layer_id, std::vector<PerExtruderAdjustments> &per_extruder_adjustments);

    // G-code snippet cached for the support layers preceding an object layer.
    std::string                 m_gcode;
    // Byte offset in m_gcode where the top layer starts (everything before is sub-layers).
    // Set by process_layer when flush=false (sub-layer); reset to 0 after each flush.
    // Used by the TopLayerCeiling combine-group cooling mode.
    size_t                      m_sub_layers_end { 0 };
    // Byte offsets in m_gcode where each buffered physical layer's chunk starts, and
    // the matching layer ids (one entry per process_layer call since the last flush).
    // Used to emit a per-layer fan level: the fan follows each layer's own print time,
    // never the combine group's total.
    std::vector<size_t>         m_layer_starts;
    std::vector<size_t>         m_layer_ids;
    // Fan group of each buffered chunk (parallel to m_layer_starts): chunks sharing a non-zero id (the levels
    // of one print_z, external perimeter resolution) get one fan value from the sum of their times. 0 = none.
    std::vector<size_t>         m_layer_fan_groups;
    // The requests of the buffered chunks.
    std::vector<CombinedCoolingRequest> m_requests;
    std::vector<CombinedCoolingRequest> m_overruled_requests;
    std::vector<CombinedCoolingRequest> m_cut_requests;
    std::vector<CombinedCoolingRequest> m_apart_requests;
    // Internal data.
    std::vector<char>           m_axis;
    enum AxisIdx : int {
        X = 0, Y, Z, E, F, I, J, K, R, Count
    };
    std::array<float, 5>        m_current_pos;
    // Current known fan speed or -1 if not known yet.
    int                         m_fan_speed;
    // Cached from GCodeWriter.
    // Printing extruder IDs, zero based.
    std::vector<unsigned int>   m_extruder_ids;
    // Highest of m_extruder_ids plus 1.
    unsigned int                m_num_extruders { 0 };
    const std::string           m_toolchange_prefix;
    // Referencs GCodeGenerator::m_config, which is FullPrintConfig. While the PrintObjectConfig slice of FullPrintConfig is being modified,
    // the PrintConfig slice of FullPrintConfig is constant, thus no thread synchronization is required.
    const PrintConfig          &m_config;
    unsigned int                m_current_extruder;
};

}

#endif


![PrusaSlicer logo](/resources/icons/PrusaSlicer.png?raw=true)

# PrusaSlicer

**A fork of PrusaSlicer for people who want to print fast on thick layers without giving up surface quality or strength.**

The fork has three goals:

1. **Speed without the usual penalty.** Print thick layers where nobody looks (interior walls, infill) and keep fine detail where people do (the visible wall, bridges, overhangs).
2. **Control.** Decide where seams go and how perimeters are ordered, joined, laid down, cooled and heated.
3. **Multi-pass as a feature, not a hack.** Two-pass bridges, high-definition outer walls, combined internal perimeters and continuous routes are options with a GUI, not manual G-code tricks.

## What the fork adds

| Feature | In short | State |
|---|---|---|
| [First and second internal perimeter roles](#wall-roles-order-and-temperature) | Own speed, acceleration, temperature and preview colour for the inner walls | |
| [Perimeter order](#wall-roles-order-and-temperature) | Reverse the inner walls from a chosen depth, or print the first internal perimeter last | |
| [Temperature offsets per role](#wall-roles-order-and-temperature) | 13 offsets, one per kind of extrusion | |
| [Combine perimeters across layers](#combine-perimeters-across-layers) | Inner walls every N layers, as thicker beads | |
| [Cooling of combined layers](#cooling-of-combined-layers) | Minimum layer time for the combined group | |
| [Outer-wall sub-layers](#outer-wall-sub-layers) | Thick layers, visible wall in thinner passes | |
| [Two-pass bridges](#two-pass-bridges) | A bridge in two half-height passes | experimental |
| [Quality preset](#quality-preset) | One button, one bundle of settings | |
| [Seams](#seams) | Rotating seam, internal seam offset, opposite-side inner seams | |
| [Continuous route](#continuous-route) | All perimeters of a wall as one unbroken extrusion per layer | experimental |
| [Hole walls at the infill](#hole-walls-printed-when-the-infill-arrives) | Print the walls of a hole when the infill line gets there | experimental |
| [Arachne 3D](#arachne-3d) | A third perimeter generator; can join a one-line wall over layer changes | experimental |
| [Settings per height range](#settings-per-object-and-height-range) | Seams, temperature offsets, bridges, cooling and more | |
| [Preview](#preview) | Logarithmic speed views, colours for the new roles | |

**Where to find things:** unless noted, the options are on the print settings page **Layers and perimeters**. The mode in brackets is the lowest mode which shows the option (Simple / Advanced / Expert). Names in `code style` are the keys in profiles; on the command line they are written with dashes (`--continuous-route half_height`).

The pictures below are drawings made from G-code which this fork wrote for simple test shapes, not screenshots and not photos of prints. Unless a caption says otherwise: 0.4 mm nozzle, 0.2 mm layers, 3 perimeters, 15 % infill, no top or bottom solid layers, everything else at its default.

### Wall roles, order and temperature

The wall just behind the visible one is the **first internal perimeter**; the second one and all deeper ones are **second internal perimeters**. Both are extrusion roles of their own, with their own colour in the preview.

| What | Where | Option names |
|---|---|---|
| Speed (Advanced) | Page **Speed**, "Speed for print moves" | `first_internal_perimeter_speed`, `second_internal_perimeter_speed`. A percentage refers to the perimeter speed; 0 means auto |
| Acceleration (Expert) | Page **Speed**, "Acceleration control" | `first_internal_perimeter_acceleration`, `second_internal_perimeter_acceleration`. 0 takes the perimeter value |
| Print the first internal perimeter last (Expert) | Group **Advanced** | `first_internal_perimeter_last`. In the default inside-out order it then prints right after the external perimeter |
| Reverse the inner walls (Expert) | Group **Advanced** | `reverse_internal_perimeters`, from the depth `reverse_internal_perimeters_at` on (1 = first internal) |

**Temperature offsets** (page **Temperature offsets**, Expert). Each role can be printed hotter or cooler, by -50 to +50 °C:

* Switch and behaviour: `enable_temperature_offsets`; `temperature_offset_layers` ("All layers (except first)" or "Skip topmost layer"); `temperature_change_threshold` (no command for a smaller difference); `temperature_wait_for_region_change` (wait at each change, off by default).
* Offsets: `external_perimeter_temperature_offset`, `first_internal_perimeter_temperature_offset`, `second_internal_perimeter_temperature_offset`, `perimeter_temperature_offset` (other perimeters), `overhang_perimeter_temperature_offset`, `infill_temperature_offset`, `solid_infill_temperature_offset`, `top_solid_infill_temperature_offset`, `bridge_temperature_offset`, `gap_fill_temperature_offset`, `support_material_temperature_offset`, `support_material_interface_temperature_offset`, `ironing_temperature_offset`.

The first layer never gets an offset. Without a wait the next extrusion starts while the nozzle is still on its way to the new temperature. No offset is sent with "Emit temperature commands automatically" off.

### Combine perimeters across layers

Internal perimeters are printed only every N layers, as one thicker bead. Internal solid infill follows where both the walls and the sparse infill of a group are combined. **The external perimeter is never combined.**

![Cross-section of a wall without and with combined internal perimeters](doc/fork-images/combine-cross-section.svg)

*A box wall cut across. Left: 0.15 mm layers (first layer 0.2 mm), nothing combined. Right: the same with "Combine first internal perimeter every" 2, "Combine 2nd and deeper perimeters every" 2 and "Combine infill every" 2.*

Group **Combine perimeters**:

| Option | Label in the GUI | What it sets |
|---|---|---|
| `first_internal_perimeter_every_layers` (Advanced) | Combine first internal perimeter every | N for the first internal perimeter; 1 = every layer |
| `second_internal_perimeter_every_layers` (Advanced) | Combine 2nd and deeper perimeters every | N for all deeper perimeters |
| `automatic_internal_perimeters_combination` (Advanced) | Automatic internal perimeters combination | Chooses the groups layer by layer; the two N above become the largest group size |
| `automatic_internal_perimeters_combination_max_layer_height` (Advanced) | Max combined layer height | Height limit of the automatic mode |
| `combine_perimeters_max_shift` (Advanced) | Combine perimeters: max shift | How far a loop may move sideways between the layers of a group |
| `combine_perimeters_method` (Expert) | Combine perimeters method | "Whole loops (tolerant)" (default), "Whole loops (strict)", "Partial arcs", and "Legacy A/B/C" kept for comparison |
| `combine_perimeters_min_arc` (Expert) | Combine perimeters: min arc length | "Partial arcs" only |
| `combine_perimeters_atomic_fragments` (Expert) | Keep wall fragments together (all or nothing) | Whole-loop methods: the pieces of one Arachne wall line are combined together or not at all |

What it does not do:

* Nothing is combined unless one of the two N is 2 or more, **also in automatic mode**.
* A group is never higher than the nozzle diameter. The first layer is never combined.
* A loop which moves more than the max shift is printed on its own layers.
* It does not act in spiral vase mode or where Arachne 3D acts, and a wall with combined perimeters gets no continuous route.

### Cooling of combined layers

Where layers are combined, the minimum layer time can be applied to the group instead of to each thin layer. The fan still follows each layer.

| Choice | Meaning |
|---|---|
| Whole group time (default) | The layers of a group are cooled together; their total time must reach the minimum |
| Top layer sets speed | Speeds are slowed as the top layer of the group needs; the layers below get the same limits |
| Each layer on its own | No grouping, as in stock PrusaSlicer |

Filament settings, page **Cooling**: `cooling_combine_logic` (Expert, "Cooling of combined layers"). For the print, an object or a height range it can be overridden with `combined_layers_cooling` (Expert, "Override cooling of combined layers").

Note that the default also applies to layers combined by the stock "Combine infill" settings. Choose "Each layer on its own" for upstream behaviour.

### Outer-wall sub-layers

The interior is printed with thick layers; only the visible wall is split into thinner passes, each sliced at its own height. Set `external_perimeter_sublayers` ("External perimeter sub-layers", 1 to 8, 1 = off) in group **Quality (slower slicing)** (Expert).

![Cross-section of a wall with one and with three outer-wall passes per layer](doc/fork-images/sublayers-cross-section.svg)

*A box wall cut across, 0.3 mm layers. Left: 1 sub-layer. Right: 3 sub-layers. The numbers are the print order within one 0.3 mm layer.*

What it does not do:

* It needs the **Arachne** perimeter generator (not Classic, not Arachne 3D), one extruder, and no spiral vase.
* The first layer is never split. Fewer passes are made where a pass would be thinner than the minimum layer height, and some walls cannot be split (painting, interlocking, virtual extruders, several regions in one wall). A warning says so.

### Two-pass bridges

*Experimental.* A bridge is laid in two passes of half the height: a foundation, then the finish. All foundation passes of a layer are printed first. Group **Quality (slower slicing)**:

* `two_pass_bridge_scope` (Advanced, "Two-pass bridges"): Off / Bridge infill / Bridge infill + perimeters / Crosshatch infill / Crosshatch infill + perimeters. With crosshatch the second infill pass runs across the first.
* `bridge_anchor_length` (Advanced, "Two-pass bridge anchor length"): lets the two perimeter passes reach this far into the neighbouring perimeter. It does not change bridge infill.

![Top view of the two passes of a crosshatch bridge](doc/fork-images/two-pass-bridge.svg)

*The first bridge layer over an 18 mm gap, seen from above, with "Crosshatch infill + perimeters" and 3 top and bottom solid layers.*

What it does not do: there is no pause between the two passes. Where half the layer height is below the minimum layer height, or a bridge cannot be split, it is printed in one pass and a warning says on how many layers.

### Quality preset

The button "Apply high definition preset" (group **Quality preset**, Expert, `high_def_print`) sets, once: at least 3 perimeters, first internal perimeter last, first and deeper internal perimeters and infill combined every 2 layers, and scarf seam on contours. It does not restore the previous values.

### Seams

Group **Seam** (all Advanced, `seam_position` itself is Simple).

![Seam places seen from above for aligned, rotating and opposite-side inner seams](doc/fork-images/seam-patterns.svg)

*Every place where a perimeter of a 20 mm cylinder starts, all layers seen from above. Middle: "Rotating" with 4 positions, order "Spread"; the numbers are the layers which first use each place. Right: "Staggered inner seams" with mode "Opposite side (half loop)".*

**Rotating seam** (`seam_position` = "Rotating"). The external seam moves to another position from layer to layer, so the seams form a pattern.

| Option | Label in the GUI |
|---|---|
| `seam_rotation_define_by` | Seam rotation defined by: "Number of positions" or "Angle step" |
| `seam_rotation_count` | Number of seam positions |
| `seam_rotation_step` | Angle between seam positions |
| `seam_rotation_start` | Seam rotation start angle (counter-clockwise from +X) |
| `seam_rotation_order` | Seam rotation order: "Spread" (consecutive layers far apart) or "Sequential" |
| `seam_rotation_drift` | Seam rotation drift, degrees per layer |
| `seam_rotation_hole_offset` | Seam on holes: "Opposite side" or "Same side" |
| `seam_rotation_sublayers` | Advance seam per: "Combine group" or "Loop" |

Several positions also mean several lines of seam starts on the surface.

**Internal seam offset** (`internal_seam_offset`, mm or % of the loop, 0 = off). The perimeters of a wall alternate between the external seam and a place this far along the loop: 0, offset, 0, offset. `internal_seam_offset_holes` ("Alternate", "Same as outer", "Opposite") places the seam on holes. With the offset on, the "Nearest" seam position keeps the external seam where the layer below had it, and "Staggered inner seams" is replaced. The slicer never changes your offset: where seams still touch, it warns. Open perimeters and gap fill are not moved, and spiral vase ignores the offset.

**Opposite-side inner seams** (`staggered_inner_seams` on and `staggered_inner_seams_mode` = "Opposite side (half loop)"). Every other perimeter starts half a loop away from the external seam. "Depth" is the upstream zigzag.

### Continuous route

*Experimental.* All perimeters of a wall are printed as one unbroken extrusion per layer, always going the same way round: no travel from one perimeter to the next. `continuous_route` (group **Continuous route**, Advanced):

| Value | How the path gets from one perimeter to the next |
|---|---|
| Off (default) | Normal perimeters |
| Half loops | Full layer height; the path crosses its own earlier pass |
| One crossing | The external perimeter is joined to the others at one place only |
| Half height | Inner perimeters in the lower half of the layer, from the inside out; a ramp up; the external perimeter in one full-height pass; the inner perimeters again in the upper half, from the outside in |
| Half height + half loops | As Half height, but each inner perimeter is printed in two parts in each half |

![Cross-section of a wall printed normally and with a Half height route](doc/fork-images/route-cross-section.svg)

*A box wall cut across, two layers, away from the seam. The numbers are the print order within one layer.*

**Read this before using it**

* Half loops, One crossing and Half height + half loops need `internal_seam_offset` above 0 on walls of more than two perimeters; without it such a wall is printed normally.
* Both Half heights lower the nozzle below the layer height. Measure the flat at the tip of your nozzle and enter it in the printer settings, page **Extruder**, group "Size": `nozzle_flat_diameter` (Advanced, "Nozzle flat diameter"; the default of 1 mm is an assumption) and `nozzle_flat_margin` (Expert, "Nozzle flat margin"). The slicer warns where something stands close to the lowered nozzle; custom G-code is not checked. On a head with several fixed nozzles, nothing checks that the idle one clears the print.
* Both Half heights print the inner perimeters twice (two halves), which takes longer.
* Printed normally, among others: the first layer, walls with a single perimeter, bridges, walls hanging too far out, and walls without room for the links or with a corner they cannot follow. Combined perimeters, outer-wall sub-layers, spiral vase and fuzzy skin do not work with a route. Gap fill and open perimeters stay outside the path.
* A warning gives the reason when a wall is printed normally (the first layer and single perimeters are not reported). Check the preview.

Each perimeter keeps its own speed, acceleration and temperature offset; links and the ramp can be slowed. Scarf seams are not used on a route, and a route is written without arcs.

#### Thin walls

A thin wall is one where the perimeters of the outer contour and of a hole meet. In Half height a thin wall of three lines has two orders (`continuous_route_thin_wall_order`):

![One layer of a thin ring in the two thin wall orders, unrolled](doc/fork-images/thin-wall-orders.svg)

*One layer of a ring with a 10 mm hole radius and a 1.3 mm wall, unrolled: the angle runs to the right, the three lines of the wall are drawn apart. "Hole last" (top) and "Hole part way (crossing)" (bottom).*

"Hole part way (crossing)" needs a long stretch without a sharp corner (about 27 mm at layers up to 0.15 mm, about 37 mm at 0.3 mm) and a hole of about 5 mm radius or more. Where a wall does not allow it, the hole line is printed last and a warning says why.

#### Route options

| Option | Label after "Continuous route:" | Notes |
|---|---|---|
| `continuous_route_small_loops` | small loops | "After the wall" (default), "U-turn", "Crossing", "Crossing 50%", "Two halves" (Half heights only) |
| `continuous_route_thin_wall_order` | thin wall order | Half height only |
| `continuous_route_protection` | joint protection | "No lined-up opening" or "Strict". A wall of two perimeters and Half height meet neither rule |
| `continuous_route_link_length` | link length | Length over which the path changes perimeter |
| `continuous_route_overlap` | overlap | Not used by the Half heights |
| `continuous_route_ramp_length` | ramp length | Half heights only |
| `continuous_route_crossing_taper` | crossing taper | Less flow where two passes cross |
| `continuous_route_steepness` | curve steepness | Shape of the links |
| `continuous_route_max_seam_move` | seam move limit | How far the visible seam may move for a path; 0 = no limit |
| `continuous_route_max_step_move` | hidden step limit | The same for the changes between inner perimeters |
| `continuous_route_max_overhang` (Expert) | largest overhang | Half heights and Arachne 3D "Join layers" |
| `continuous_route_min_joint_flow` | minimum joint flow | Crossing order only |
| `continuous_route_join_at_infill` | join where the infill starts | Half heights only. The path ends where the infill of the layer starts; on layers with infill the seam follows it |
| `continuous_route_seam_without_infill` | seam on layers without infill | Acts only with "join where the infill starts": "As the seam settings say", "Where the nozzle arrives", "Same as the layer below" |

All are Advanced unless marked.

<details>
<summary>Fine tuning (25 Expert settings, group "Continuous route: fine tuning")</summary>

Numbers for the joints, the ramp and the ends of a path. Leave them alone unless a print shows the matching fault; each has a tooltip.

| About | Options |
|---|---|
| Where the flow changes at joints and ramp | `continuous_route_joint_lag`, `continuous_route_joint_lag_inner`, `continuous_route_joint_lag_hole`, `continuous_route_fade_lag`, `continuous_route_joint_extra_flow` |
| The last step, where the path ends | `continuous_route_last_step_lag`, `continuous_route_last_step_bead_lag`, `continuous_route_last_step_extra_flow`, `continuous_route_last_step_behind_extra_flow` |
| A path ending on the face of a hole | `continuous_route_face_end_flow`, `continuous_route_face_end_outside`, `continuous_route_face_end_retreat` |
| Moves and their lengths | `continuous_route_thread_flow`, `continuous_route_ramp_step`, `continuous_route_link_step`, `continuous_route_flat_after_ramp` |
| Limits before a wall gives up or moves its seam | `continuous_route_late_step`, `continuous_route_max_overhang_length` |
| Joining the infill, and held seams | `continuous_route_join_reach`, `continuous_route_join_min_gain`, `continuous_route_seam_below_reach` |
| The crossing order of thin walls | `continuous_route_crossing_extra_flow`, `continuous_route_crossing_fade_lag`, `continuous_route_crossing_back_lag`, `continuous_route_crossing_descent` |

</details>

### Hole walls printed when the infill arrives

*Experimental.* `hole_walls_order` (group **Advanced**, "Hole walls"): "Before the infill" (default), "When sparse infill arrives" or "When any infill arrives". When an infill line reaches a hole, all walls of that hole are printed from there and the line goes on from the same spot. It works with or without a continuous route.

![One layer of a plate with three holes in both orders](doc/fork-images/hole-walls.svg)

*One layer of a plate with three holes, 2 perimeters, 20 % rectilinear infill. The bar under each view is the layer in print order.*

In Half height, where the walls have lower halves, the infill line ramps down to the hole and the spot is refilled afterwards. Its numbers are Expert settings in group **Continuous route**: `hole_walls_shortest_ramp`, `hole_walls_ramp_lead`, `hole_walls_refill_extra`, `hole_walls_ramp_margin`, `hole_walls_shortest_level`, `hole_walls_ramp_piece`, `hole_walls_thread_flow`, and the ramp length of the route (`hole_walls_thread_flow` acts without a route too).

What it does not do: seam settings and scarf seam are not followed on such a hole, its seam is where the infill arrives. A hole with painted seam, a hole no infill reaches, a hole close to an outer wall and layers without infill keep the normal order. "When any infill arrives" leaves top surfaces and bridges alone, and in Half height there is hardly ever room for it beside a solid line. It has no effect with "Infill before perimeters" or spiral vase.

### Arachne 3D

*Experimental.* A third choice for `perimeter_generator`: **Arachne 3D** makes the same walls as Arachne, and prints every layer (no inner wall and no infill is combined where it acts; a warning names the settings not applied).

Its options are in group **Advanced** (Expert):

* `arachne_3d_join_layers` ("Arachne 3D: join layers", on by default): layer changes without retraction, lift or pause. Two cases are covered:
  * With "Continuous route: Half height", on layers with infill below: the first wall starts where the infill of the layer below ends and climbs by half a layer while its bead grows from nothing.
  * A part of a layer which is **one closed line and nothing else**, above one like it: the bead goes on over the layer change. It starts from nothing at the bottom of a chain and fades out at its end.
* `arachne_3d_climb_length` ("Arachne 3D: climb length", 10 mm by default, 0.5 to 30): how long the climb is. A longer climb is flatter and faster; a shorter one finds room on more layers but prints slowly.
* `arachne_3d_in_range` ("Arachne 3D acts here"): switch it off for an object, a height range, a part or a modifier, which then get plain Arachne.
* `arachne_3d_neighbour_tolerance` and `arachne_3d_station_spacing`: notes about neighbouring wall lines. They are collected but **not used for printing yet**.

![Nozzle height over the path of a one-line wall with and without joined layers](doc/fork-images/arachne3d-join.svg)

*Nozzle height along the path for a round one-line wall (a tube with a 0.45 mm wall, 1 perimeter, no infill, no top or bottom layers).*

What "Join layers" does not do:

* Thin walls of two or more lines without infill, such as a pot's, are not covered yet. Other layers are printed as usual, and so is the first layer.
* No join while other objects or copies are printed layer by layer beside it, with several extruders or a wipe tower, support or skirt at that height, spiral vase, a colour change, pause or custom G-code there which moves the head or waits, a temperature which is waited for, a wall which moves sideways further than "Continuous route: largest overhang", or a loop shorter than twice the link length.
* The export says how many layer changes were joined and why the others were not.

Outer-wall sub-layers do not work with Arachne 3D yet.

**Arachne3D²** is groundwork only: a future print path over the finished walls and infill of all layers. The keys `print_path` and `arachne_3d2_in_range` exist, but it cannot be selected in the GUI, and a print with it set in a profile is made in the normal order with a warning.

### Settings per object and height range

Besides the settings which upstream allows per object, part, modifier or height range, a height range can override: two-pass bridges, outer-wall sub-layers, cooling of combined layers, the temperature offsets, and the numbers of this fork's seam options (inner seam mode, internal seam offset, seam rotation; not the seam position itself). The wall settings (continuous route, hole walls, combining, order, Arachne 3D) can be set there like any perimeter setting. The right-click menu of a height range has a "Continuous route" entry. In several cases where a value set there cannot act, the export says so.

### Preview

* Two more view types: "Speed (log) (mm/s)" and "Actual speed (log) (mm/s)", so that slow speeds stay apart when the fastest is many times higher.
* "First internal perimeter" and "Second internal perimeter" appear as feature types with their own colours.

### Where the fork acts in the slicing pipeline

```mermaid
flowchart TD
    A["Model and settings<br/>(print, object, part, modifier, height range)"] --> B["Slicing into layers<br/><i>outer-wall sub-layers</i>"]
    B --> C["Perimeter generator: Classic, Arachne, <i>Arachne 3D</i><br/><i>wall roles, order, two-pass bridge perimeters</i>"]
    C --> D["<i>Combine perimeters across layers</i>"]
    D --> E["Infill<br/><i>combining follows the walls, two-pass bridge infill</i>"]
    E --> F["G-code export<br/><i>rotating and offset seams, continuous route, hole walls,<br/>join layers, per-role speed and temperature, bridge passes first</i>"]
    F --> G["Cooling<br/><i>combined groups</i>"]
    G --> H["Preview<br/><i>new roles, logarithmic speed views</i>"]
```

*Text in italics is what the fork adds or changes.*

## Quick start recipes

Starting points only. Tune for your printer, material and nozzle.

1. **Thick print with a finer outer wall.** Use Arachne, set `layer_height` to 0.3 and `external_perimeter_sublayers` to 3. The interior prints at 0.3 mm, the visible wall in three 0.1 mm passes.
2. **Two-pass bridges.** Set `two_pass_bridge_scope` to "Bridge infill + perimeters". Experimental: check the first bridge in the preview.
3. **Thicker inner walls.** Set "Combine first internal perimeter every" and "Combine 2nd and deeper perimeters every" to 2 or more. Optionally turn on automatic combination, which then treats these numbers as the largest group. The external wall stays uncombined.
4. **Try a continuous route.** Measure your nozzle flat and enter it, set `continuous_route` to "Half height", slice a small part, read the warnings and check the preview before printing.

## Try it

The fork lives at <https://github.com/n-dony/PrusaSlicer>.

| Branch | Contents |
|---|---|
| `master` | PrusaSlicer 2.9.8 + all fork features |
| `port/v3-fork-features-onto-alpha14` | PrusaSlicer 3.0.0-alpha14 + the first-generation fork features (see that branch's README) |

**Build.** Follow the upstream guides for your platform, which list the dependencies: [Linux](doc/How%20to%20build%20-%20Linux%20et%20al.md), [macOS](doc/How%20to%20build%20-%20Mac%20OS.md), [Windows](doc/How%20to%20build%20-%20Windows.md). The Linux guide's recipe, after building `deps/`, is:

```
mkdir build && cd build
cmake .. -DSLIC3R_STATIC=1 -DSLIC3R_GTK=3 -DSLIC3R_PCH=OFF \
         -DCMAKE_PREFIX_PATH=$(pwd)/../deps/build/destdir/usr/local
make -j4
```

**Gentoo.** Live ebuilds are available in the overlay: `media-gfx/prusaslicer-2.9999` (2.9.8 branch) and `media-gfx/prusaslicer-3.9999` (v3 branch).

## Status and honesty

* This is an **experimental community fork**. It is not made, supported or endorsed by Prusa Research. Please do not report fork problems to the upstream tracker.
* **New features are opt-in**, and presets from upstream load unchanged. Known differences with upstream settings: layers combined by "Combine infill" are cooled as a group (see [above](#cooling-of-combined-layers)), and the inner perimeters are labelled as first and second internal perimeter in the preview and in the G-code comments. Any other difference from upstream with such settings is a bug: please report it.
* G-code written by the fork is standard G-code for your printer's firmware. Only the PrusaSlicer preview needs the fork to show the extra roles.
* **Preset compatibility.** Upstream PrusaSlicer does not know the fork's options, nor the values "Rotating" (seam position) and "Arachne 3D" (perimeter generator), so a preset or 3MF made with them will not slice the same there. Older fork presets and 3MFs which use the former key names `external_perimeter_resolution` and `swap_first_int_w_ext_perimeter` load correctly in the fork.
* Features marked *experimental* are exactly that. Test on a cheap print before trusting them on a long one.
* Licensed under the **GNU AGPLv3**, like upstream.

## How to help

Try the options on your own models and compare with upstream prints of the same model. Open an issue at [n-dony/PrusaSlicer](https://github.com/n-dony/PrusaSlicer/issues) with the project **3MF** and a short **G-code snippet** around the problem (a few layers are enough), plus a photo if it is about surface quality. "It worked well on printer X with settings Y" reports are just as useful.

---

## About PrusaSlicer (upstream)

You may want to check the [PrusaSlicer project page](https://www.prusa3d.com/prusaslicer/).
Prebuilt Windows, OSX and Linux binaries are available through the [git releases page](https://github.com/prusa3d/PrusaSlicer/releases) or from the [Prusa3D downloads page](https://www.prusa3d.com/drivers/). There are also [3rd party Linux builds available](https://github.com/prusa3d/PrusaSlicer/wiki/PrusaSlicer-on-Linux---binary-distributions).

PrusaSlicer takes 3D models (STL, OBJ, AMF) and converts them into G-code
instructions for FFF printers or PNG layers for mSLA 3D printers. It's
compatible with any modern printer based on the RepRap toolchain, including all
those based on the Marlin, Prusa, Sprinter and Repetier firmware. It also works
with Mach3, LinuxCNC and Machinekit controllers.

PrusaSlicer is based on [Slic3r](https://github.com/Slic3r/Slic3r) by Alessandro Ranellucci and the RepRap community.

See the [project homepage](https://www.prusa3d.com/slic3r-prusa-edition/) and
the [documentation directory](doc/) for more information.

### What language is it written in?

All user facing code is written in C++.
The slicing core is the `libslic3r` library, which can be built and used in a standalone way.
The command line interface is a thin wrapper over `libslic3r`.

### What are PrusaSlicer's main features?

Key features are:

* **multi-platform** (Linux/Mac/Win) and packaged as standalone-app with no dependencies required
* complete **command-line interface** to use it with no GUI
* multi-material **(multiple extruders)** object printing
* multiple G-code flavors supported (RepRap, Makerbot, Mach3, Machinekit etc.)
* ability to plate **multiple objects having distinct print settings**
* **multithread** processing
* **STL auto-repair** (tolerance for broken models)
* wide automated unit testing

Other major features are:

* combine infill every 'n' perimeters layer to speed up printing
* **3D preview** (including multi-material files)
* **multiple layer heights** in a single print
* **spiral vase** mode for bumpless vases
* fine-grained configuration of speed, acceleration, extrusion width
* several infill patterns including honeycomb, spirals, Hilbert curves
* support material, raft, brim, skirt
* **standby temperature** and automatic wiping for multi-extruder printing
* [customizable **G-code macros**](https://github.com/prusa3d/PrusaSlicer/wiki/PrusaSlicer-Macro-Language) and output filename with variable placeholders
* support for **post-processing scripts**
* **cooling logic** controlling fan speed and dynamic print speed

### Development

If you want to compile the source yourself, follow the instructions on one of
these documentation pages:
* [Linux](doc/How%20to%20build%20-%20Linux%20et%20al.md)
* [macOS](doc/How%20to%20build%20-%20Mac%20OS.md)
* [Windows](doc/How%20to%20build%20-%20Windows.md)

### Can I help?

Sure! You can do the following to find things that are available to help with:
* Add an [issue](https://github.com/prusa3d/PrusaSlicer/issues) to the github tracker if it isn't already present.
* Look at [issues labeled "volunteer needed"](https://github.com/prusa3d/PrusaSlicer/issues?utf8=%E2%9C%93&q=is%3Aopen+is%3Aissue+label%3A%22volunteer+needed%22)

### What's PrusaSlicer license?

PrusaSlicer is licensed under the _GNU Affero General Public License, version 3_.
The PrusaSlicer is originally based on Slic3r by Alessandro Ranellucci.

### How can I use PrusaSlicer from the command line?

Please refer to the [Command Line Interface](https://github.com/prusa3d/PrusaSlicer/wiki/Command-Line-Interface) wiki page.

# Milestone 3 (in progress): plate history and landscape evolution

Status: **implemented; not finished.** Earth-like planets now come from a plate history followed by river and marine landscape evolution. At map scale they look like plausible Earth-like planets:
- mountain belts sit on active margins;
- continents carry dendritic drainage;
- shelves, island arcs and ocean floor all come from physics.

Several measured statistics are still outside Earth's range (see [Measurements](#measurements-against-earth) and [Open problems](#open-problems)). Moon and Mars outputs are unchanged.

## Pipeline

| # | Stage | Change |
|---|---|---|
| 3 | `tectonics` | `history = "plates"` is now the default for mobile-lid bodies; `snapshot` remains as an option. It has a new output, `recent_crust_thickening`. |
| 6 | `surface_history` | New output `column` (layers above the Moho), renamed `column_resurfaced` in the default pipeline, along with `surface_material_resurfaced` and `surface_minerals_resurfaced`. |
| 7 | `space_weathering` | Reads `surface_minerals_resurfaced` (by rename). |
| 8 | `landscape` | **New**, `core.landscape`. It reads `elevation_resurfaced` (by rename) and writes `elevation_eroded`, `eroded_thickness`, `sediment_thickness`, `drainage_area` and `landscape_info`. It also reads the resurfaced column, surface material and surface minerals and writes the final `column`, `surface_material` and `surface_minerals` (see [Layered columns](#layered-columns-column)). When liquid water is not stable at the surface, or the body has no water, it passes everything through unchanged. |
| 9 | `ocean` | Reads `elevation_eroded` (by rename). |

The stage list is the same for every body. Moon and Mars output is bit-identical to before, because their landscape stage is inactive (no stable liquid water). Their `recent_crust_thickening` is zero.

## Plate history (`plate_history.rs`)

The history runs on an internal grid with a fixed physical spacing (about 112 km), so every output resolution shows the same history. It is semi-Lagrangian advection of plates with:
- buoyancy-based overlap resolution: continents stay on top, and the older ocean subducts;
- rifts, subduction initiation and sutures as events;
- arc magmatism and subduction recycling (Scholl & von Huene 2009);
- hotspot plumes fixed in the mantle frame.

See the module documentation for the details. Changes made in this milestone:

- **Lower-crustal flow only in thickened crust.** Continental thickness used to diffuse everywhere at the orogen rate. Over 500 Myr that flattened rifted margins into broad aprons of 25–30 km crust, which showed up as submerged plateaus covering about 6% of the planet. Flow is now nonlinear: the diffusivity scales with ((h − h_normal)/(h_max − h_normal))³ and is zero at or below normal thickness. This follows channel flow in hot, thick crust (Bird 1991); cratons and rifted margins stay rigid. Submerged continental crust more than 10 cells from land fell from 6.3% to 0.5% of the surface.
- **Denudation to base level.** Land above sea level loses rock at x_ref·(x/x_ref)^p/τ, where x is the height above sea level, τ = 40 Myr, x_ref = 1 km and p = 2. The exponent is fitted to the range of measured rates: a few m/Myr on low cratons (Portenga & Bierman 2011) up to about 1 km/Myr in the highest ranges (Montgomery & Brandon 2002). It gives about 2 m/Myr at 300 m and 600 m/Myr at 5 km. Each step is solved exactly. The eroded volume fills the plate's submerged margins up to the shelf depth, nearest the source first, and trapped basins before open ocean.
- **Handoff.** Denudation stops `denudation_handoff_s` (default 30 Myr) before the end, and the landscape stage resolves that last stretch. Thickness added by tectonics over the stretch is carried with the crust and output as `recent_crust_thickening`. The landscape stage raises the surface by that amount at a steady rate while it erodes, so erosion is not counted twice. This is operator splitting: plate motion over the stretch is not followed during landscape evolution.
- **New subduction zones go around continents.** Subduction starting inside an ocean used to split the plate along a warped line that cut straight through any continent in its path. In 82 of 87 initiations on seed 2 both new plates carried continent, and the two halves then sat on a new convergent boundary. Each connected continental block now goes wholly to the side holding most of its area, so the new boundary runs around continents. On seeds 1–2, collisional transfer fell from 1.02–1.08×10¹⁹ to 5.4–5.6×10¹⁸ m³, and sutures from 100–118 to 59–63.
- **Arc crust stays a share of its column.** Lower-crustal flow, stretching and the resampling volume correction changed a cell's thickness without changing its arc crust, so arc crust could exceed the column. Rebuilding the arc band at output then produced negative crust, clamped to the minimum thickness without warning. This was found with an experimental plate-motion model (since removed), where it crashed `core.isostasy`; default runs on seeds 1–6 at level 7 never reached it. Arc crust now scales with thickness in those steps, and tectonics fails if the history ever leaves more arc crust than crust. That check has not been seen to fire on a real failure.
- **Continental subduction as an option.** `collision_retained_fraction` is the share of underthrust continental crust added to the overriding plate; the rest sinks into the mantle and is reported as `collision_recycled_m3`. The default 1.0 keeps all of it. Mass balance of the India–Asia collision suggests about 0.5 (Ingalls et al. 2016; Replumaz et al. 2010), but at 0.5 continental volume falls by about 22% over the history, because collisions are still more frequent than Earth's (see open problem 1).
- **Cratons and rifts along weak lithosphere.** Every rift used to split its plate along a random, gently warped great circle, cutting straight across continents; rifts were the main thing wearing continental interiors away (with rifts off, the crust's share farther than 600 km from the sea rose from 0.18–0.31 to 0.35–0.38 on 3 seeds). Now:
  - Each cell's lithosphere thickness comes from its tectono-thermal age (the time since the crust formed or was last thickened, stretched or intruded by an arc). Continents use Artemieva's TC1 relation, z ≈ 93.6 km + 0.04 km/Myr · t (`lithosphere_base_thickness_m`, `lithosphere_thickening_rate_m_s`; taken from her EGU 2014 abstract, not the full 2006 paper). Stretched crust regrows by conduction (2.32√(κt)) up to that, and oceans cool up to the plate-model thickness. The history carries a new `rift_age_s` (time since last stretched).
  - A rift follows the weakest path across its plate: least integrated strength, with cost per unit length ∝ L² (frictional strength grows about linearly with depth; Byerlee 1978). The path stays within ±`terrane_size_m` of a random gently curved line, and the cheapest valid path of 12 such lines wins. An unconstrained version (cheapest path between any two edge points) failed on over half the rifts once one plate covered most of the planet, because the cheapest paths hug its long edge and cut off slivers.
  - Initial continents are mosaics of terranes (`terrane_size_m`, default 1500 km, warped Voronoi cells) joined by suture belts `collision_width_m` wide, whose orogen age is drawn per suture as a uniform fraction of its crust age. This is a labelled stand-in for assembly before the history starts. Terrane interiors keep the existing crust ages (1.5–3.1 Gyr at the start for Earth).
  - Result (measured with the start-up stall, see "Plate speeds bounded"; the comparison is like for like, but the absolute figures are not current), full pipeline, level 7, seeds 1–5, against the same code with random-line rifts and no sutures: crust farther than 600 km from the sea 0.29–0.43 (mean 0.34) against 0.16–0.24 (0.21), and farther than 1000 km 0.10–0.22 against 0.04–0.07. Rifts per run are unchanged (10–29 against 17–24) with no failures. Rift paths cross lithosphere averaging 74–90 km against 130 km for their continents (asserted < 0.8× in `earth_like`). Stretched area falls from 0.23–0.27 to 0.18–0.22 planet areas, and collisional transfer from 6.2–7.6 to 4.9–5.7×10¹⁸ m³. Final land interiors barely improve (see open problem 4).
  - No rift split its plate through ocean alone (`rift_oceanic_paths` = 0 on seeds 1–3); each rift path crosses about 3000–4000 km of continent.
  - Budget fields: `rift_attempts`, `rift_failures`, `rift_oceanic_paths`, `rift_path_continental_cells`, `rift_path_lithosphere_sum_m`, `rift_path_reworked_cells`, `rift_continent_area_sr`, `rift_continent_lithosphere_sr_m`, `rift_continent_reworked_sr`.
- **Plate speeds bounded.** A plate's driven angular velocity was its boundary torque over its area. Torque grows with perimeter, so small plates moved without bound, and speeds were rescaled every step to a fixed mean, which amplified everything when large plates stalled or plates merged. The fastest plate exceeded 20 cm/yr in about 75% of steps (median 36–50 cm/yr, peaks of 6–14 m/yr). Two fixes:
  - Resistance now adds a boundary term (`plate_edge_drag_length_m`, default 1500 km, chosen), so speed depends on how much of the boundary pulls, not on plate size (Forsyth & Uyeda 1975).
  - The scale factors follow the plate configuration over `plate_motion_time_s` instead of jumping with it.
  
  **This change stalled the plates at the start (fixed).** The starting motion is in arbitrary units, and the first rescale (about e⁻³⁵) became the smoothed state. The scale then crept back over about 130 Myr, so plates barely moved: mean speed 0.0 cm/yr at 10 Myr and 0.4 cm/yr at 100 Myr. No crust was created or consumed, and ocean floor aged from 92 to about 220 Myr. The starting rescale is now applied without being kept as the smoothed state. **Every history measurement between this change and the fix carries the stall**, including the craton A/B, the fastest-plate figure first reported here (13–17 cm/yr), and the first A/Bs in open problem 4; those are marked below.

  With the fix (level 7, seeds 1–5, defaults), mean plate speed is 4.8–4.9 cm/yr from the start. The fastest point of any plate is typically 18–20 cm/yr (90th percentile 25–32, peaks 30–66), well above Earth's fastest plates today. Ocean floor is made at about 6 km²/yr (medians 5.9–6.3 after 100 Myr), about twice Earth's 2.7–3.4 km²/yr, and its mean age after 100 Myr is 27–60 Myr step to step (per-seed medians 42–48; open problem 5). NNR-MORVEL56 gives a 19.5 cm/yr maximum today (map caption), but that is at a small plate; Earth's large plates move up to roughly 10 cm/yr (judged by eye from the same map's arrows).
- **Resampling holes.** A cell surrounded by one plate that no plate claims is a semi-Lagrangian artefact. It used to be filled as stretched continent (thinning its neighbours by about 15%) or as new ridge crust of age zero. It now takes its plate's crust (about 1800 cells per run), with its continental volume taken from same-plate crust within two cells. Taking it from all continents through the global correction instead thinned every continent by about 5% and lowered flat platforms by 250–300 m. The budget reports `resampling_hole_cells` and `resampling_rescale_product` (the total thinning or thickening the correction applied: 0.98–1.01).
- **Optional varied starting continental thickness.** `continental_thickness_variation` (default 0) sets a relative standard deviation for a smooth random field about `terrane_size_m` across, clipped at ±3σ, with its area-weighted mean kept exactly at `continental_crust_thickness_m`. It is a labelled stand-in for what continents inherit from before the history. It was briefly the default (0.15) on evidence measured with the start-up stall; with the stall fixed it cuts land interiors on 4 of 5 seeds, so it is off (see open problem 4). If it is used, the output stage's own 8% thickness noise overlaps it.
- **Optional sediment layer on oceanic crust.** With `ocean_sediment_layer` (default off), sediment filled onto oceanic crust stays a separate layer (`sediment_density_kg_m3`, default 2400, chosen). It moves with its plate, is subducted with it, joins the crust if the cell later becomes continental, and reaches the output as part of the oceanic column at a mass-weighted density. With the stall fixed, 90–94% of the layer is subducted (2.7–4.9 km³/yr; about 1.0–1.5 km³/yr estimated for Earth by von Huene & Scholl 1991) and continental volume falls 15–32% over 500 Myr, so it is off. The budget accounts for it in full: deposited, laid across plate boundaries, subducted, absorbed, eroded, resampled and final. The terms close to about 10⁻¹⁵ of the deposited volume, and a test checks this. See open problem 4 for why it is off.
- **Sea-level trace.** With a sea, the history records one sample per step in `tectonics_info.history.sea_track`: sea level (dry frame), land, continental, submerged-continental and submerged-initial-crust shares, the share between sea level and 1 km of water, the share within 10 m of sea level, the sediment pool, the mean age of ocean floor, ridge and trench length and rates (measured against the boundary direction smoothed over two cells, so the grid's staircase boundaries do not lengthen them; approximate), ocean floor created and consumed, the number of plates, the share of ridge length opening slower than 2 cm/yr, the share of area on plates with no subducting edge, mean and fastest plate speed and the motion scale factors, height percentiles of undeformed starting crust, and the step's sea-level change split by cause (arcs, advection, denudation, fill, flow, eruption, events). `budget.sea_level_change` holds the totals. It costs eight sea-level searches per step (its run-time cost has not been timed). See open problem 4 for what it showed.
- **Optional slab-driven mantle flow (slab suction).** With `slab_suction_fraction` > 0 (default 0, off), that share of each slab's force drives a smooth flow along the base of the lithosphere instead of pulling its own plate. The flow converges on trenches, and the bases of all nearby plates are coupled to it as to basal drag, more strongly under continents. Its reach is `mantle_flow_length`, as a fraction of the planet radius. The default 0.45 is Earth's mantle depth over its radius, an Earth-derived value: it should come from the body's own core size, which `core.tectonics` does not receive yet (core mass fraction is computed, but turning it into a radius needs a core density the engine does not have). The flow is a screened Poisson solve: trenches are sinks, and the return upwelling is spread out, so mass is conserved. It is solved on a coarser grid (an eighth of the reach), which adds about 20% to the history's run time. Pooled over 5 seeds, the coarse grid matches the full-resolution solve in overall production, plate count and fastest plate; individual plate-count bins differ by up to about 3 units, which is within seed scatter. Its total pull equals the suction share of the slab force (a chosen closure). It is a stand-in for what a mantle convection model would give, so neighbouring plates over the same flow move together. Level 7, seeds 1–5, against suction off (same code); medians over all steps after 100 Myr of all five seeds. The suction shares tried (0.5, 0.9) are chosen, not sourced:

  | | off | 0.5 | 0.9 | 0.9, reach 1.0 |
  |---|---|---|---|---|
  | ocean floor made (km²/yr, median) | 6.1 | 5.8 | 5.5 | 5.3 |
  | made per unit mean speed, overall | 19.8 | 18.7 | 17.6 | 16.8 |
  | same, 7–8 plates / 11–13 plates | 19.7 / 20.5 | 17.3 / 22.0 | 16.1 / 18.6 | 15.5 / 17.9 |
  | plates (median after 100 Myr) | 8 | 9 | 10 | 10 |
  | fastest plate (cm/yr, median) | 20 | 16 | 13 | 12 |
  | mean ocean-floor age (Myr) | 45 | 44 | 47 | 48 |

  Full pipeline at 0.9: land 0.30–0.38 (mean 0.345; off: 0.32–0.36, mean 0.342; seed 1 moves into the `earth_hypsometry_reference` window and seed 2 out of Earth's range, a reshuffle rather than a fix); land farther than 600 km from the sea 0.26 on average (off: 0.24); the 0 to −1 km band 0.07–0.14 (off: 0.08–0.13); bimodal on every seed. Suction makes plate motion more coherent and slows the fastest plates, but it also lets more plates survive, and it closes only part of the gap in open problem 5. It is off by default: the share of slab force that acts through the mantle is not established here, and the measured effect is moderate. The 0.5 column was run with the flow solved at full resolution; the others on the coarse grid.
- **Collision diagnostics.** The history budget now reports `collision_convergence_m3` (convergence × contact length × thinner crust × time across converging continent–continent boundaries) and `collision_contact_m_s` (converging contact length × time).

## Landscape evolution (`landscape/`)

It runs for 30 Myr in 0.1 Myr steps on the output grid, in the dry frame used by `core.isostasy`.

**Each step:**
1. Tectonic uplift.
2. Sea level from the water inventory, the same calculation as `core.ocean`.
3. Priority-flood routing across depressions (Barnes et al. 2014).
4. Erosion and deposition by stream power: ∂z/∂t = −K·A^m·S + G·Qs/A (Yuan et al. 2019). It uses m = 0.5 and n = 1, an implicit solve in receiver order (Braun & Willett 2013) and fixed-point iterations for deposition. A final flux pass conserves sediment exactly.
5. Lakes trap sediment until they are full.
6. Hillslope creep by the nonlinear law of Roering et al. (1999), q = D·S/(1 − (S/Sc)²), between land cells and from land into the sea, then landslides: any land slope steeper than Sc sheds material to its lower neighbour until it stands at Sc.
7. Sediment reaching the sea runs down the steepest sea floor, filling each cell to the wave base (130 m) before moving on, so deltas and fans build along their paths.
8. Depth-dependent marine diffusion of sediment (Rivenæs 1992).
9. Every 10 steps, flexural rebound with the same Gaussian approximation of flexure as `core.isostasy`.

**Drainage area.** The erosion term uses the drainage area at the cell centre, capped by Hack's law (Hack 1957) for the upstream flow length. Where flow on the grid has not yet converged, a cell-wide strip down a slope holds several sub-grid channels. Without the cap, erosion grows as the square root of the grid spacing: it was about 1.3× per coarser level. With the cap, levels 7 and 8 agree within about 10%, and land fraction holds at 0.28–0.30 across levels 6–8.

**Conservation.** Eroded rock equals deposited sediment, checked by the pipeline's `ScalarBalance` law. Sediment volumes are solid-equivalent: porosity is not modelled.

**Chosen values, not derived:**
- `erodibility` K = 2×10⁻⁷ /yr: global rock erosion of about 5 km³/yr at level 8, Earth's order (Milliman & Farnsworth 2011);
- `deposition_coefficient` G = 1;
- marine diffusivities: 1000 m²/yr at sea level, falling with an e-folding depth of 200 m, plus 10 m²/yr in deep water;
- `wave_base_m` = 130 m;
- hillslope D = 30 cm²/yr and Sc = 1.27: Roering et al. (1999)'s calibration in the Oregon Coast Range (30 ± 15 cm²/yr and 1.27 ± 0.1, as quoted by [Roering & Gerber 2005](https://www.uvm.edu/%7Epbierman/classes/gradsem/2005/papers/roering2005.pdf)). This is one vegetated, temperate site: D depends on climate and life, and Sc on the material, neither of which is modelled yet.

**Hillslopes barely act on the default grids.** Creep acts over √(D·t), about 300 m in 30 Myr, against cells 28–56 km across, and grid slopes stay far below Sc, so landslides never trigger. Level 7, seeds 1–5, creep on against off: land fraction changes by at most 0.0003, and the area above 3 km by under 0.1%. At level 6 creep moves about 5 parts per million of the volume rivers erode. Both matter at fine resolution (regional refinement, milestone 6), and unit tests check them there: linear diffusion of a spherical harmonic, the nonlinear speed-up, and landslides leaving no slope above Sc with volume and budget conserved.

Glacio-eustatic sea-level cycles are available (`eustatic_amplitude_m`) but off by default, since glaciation is a body input.

## Layered columns (`column`)

Status: **working and checked; not yet used by any process.** Erodibility does not depend on what is exposed yet (that is the next step).

`column` is a new kind of field (`FieldKind::Layered`). Each cell holds a stack of layers, bottom first. Each layer has:
- a thickness;
- a formation span (youngest and oldest time, in seconds before present; NaN where not recorded);
- an origin;
- volume fractions over the column's members.

Members are roles with materials, such as `crust:granodiorite` or `mantle:peridotite`. Minerals are derived from the material database, weighted by bulk density.

It is stored in Zarr as a group: CSR offsets per cell plus per-layer arrays. From Python it is read with `world.layers(name)`. Rendering exports show the dominant member of the top layer.

- **`core.surface_history`** writes the column it builds as it resurfaces: crust layers, lava, ejecta and so on. Their formation times are not recorded there yet (origin `unrecorded`).
- **`core.landscape`** follows composition through every process that moves material:
  - erosion takes the youngest deposits first, then the column from its top down, then the mantle member (or the bottom layer) below it;
  - rivers carry the mixture of what they eroded upstream, so deltas and lake fills record their catchments;
  - landslides, creep and marine diffusion move the top of the donor cell.

  New layers are labelled `fluvial`, `lacustrine`, `marine` or `hillslope`. Deposits of one origin within `layer_interval_s` (1 Myr, chosen) pool into one layer, so the order within an interval is not recorded.
- **Surface outputs after landscape:**
  - `surface_minerals` is the top `surface_layer_m` (1 m, as in surface_history), sediment included;
  - `surface_material` keeps its meaning of bedrock under loose cover: where rock was eroded, it is the main member of the highest remaining inherited layer.

  Cells the landscape never touched keep their inputs exactly.
- **Creep is now a gross exchange.** Each cell loses its top to lower neighbours and gains its higher neighbours' material, instead of applying only the net change. This is required for composition, and it changes the rock/sediment split slightly. The effect on one level-6 Earth-like world (seed 2):
  - aggregate figures change by about 10⁻⁵;
  - local elevation differs by 6 m RMS, mostly drainage reorganising after small changes;
  - with creep off, output matches the earlier code to about 10⁻¹⁰ m.

  `hillslope_creep_m3` now counts gross volume moved.
- **Checks:**
  - unit tests for the stack, pooling and storage;
  - a landslide test that conserves each member's volume;
  - two new `planet validate` invariants, `landscape_member_budget` and `landscape_column_thickness`: deposited volume per member equals eroded volume, and column = resurfaced column − eroded + sediment. On the level-6 world: 5×10⁻⁹ (from storing fractions as f32) and 4×10⁻¹¹ m.
  - Moon and Mars outputs are bit-identical to before apart from the new and renamed fields. The golden file gained four keys and changed no values.
- **Known gaps:**
  - The landscape stage takes about twice as long (10 s → 21 s on level 6).
  - The final `crust_thickness` does not include erosion and deposition, while `column` does.
  - Some sea cells hold sediment piles up to about 16 km, from the "connected sea is full" rule (existing behaviour, now visible in the column).
  - Columns average 12 layers per cell on level 6, up to about 80.

## Validation (`planet validate`)

`planet validate WORLD [--reference earth] [--json OUT]` measures a saved world and exits with status 2 if an invariant fails. It is library code (`planet_core::validate`), not a pipeline stage: it reads a finished world, so world checksums and golden files are unaffected. From Python: `world.validation_report("earth")` and `planetsim.terrain_metrics(world_or_grid, elevation, land)`.

- **Terrain metrics** are the ones in [Measurements against Earth](#measurements-against-earth), plus land slope percentiles (|Δz| / centre distance over directed land neighbour pairs), the area shares of depth bands, and the shares of land farther than 300, 600 and 1000 km from the sea (graph distance in cells × mean cell spacing, not geodesic) with the largest landmass after eroding the mask by 2 and 4 cells. The interior numbers are also given for the mask `elevation > −1000 m`, which can be applied the same way to a model and to Earth. Percentiles are over cells or neighbour pairs, not area-weighted.
- **World-only checks**, reported when the fields exist: mean age and 20 Myr histogram of oceanic crust; river concavity θ and steepness from a log–log fit of steepest-descent slope on `elevation_eroded` against `drainage_area`, for cells draining more than 100 of their own areas (omitted below 30 cells; the fit's r² is reported and has been low, 0.11 on one level-7 world); the landscape sediment budget.
- **Invariants** (pass or fail): no NaN or infinity in any scalar, vector, number, map or table field; every stage's conservation laws passed (this includes the crust budget's element balance; elements the crust needs more of than the silicate reservoir holds are listed, not failed); `drainage_area` ≥ 0; with the landscape inactive, `eroded_thickness` and `sediment_thickness` are zero; with it active, the volumes of `eroded_thickness` and `sediment_thickness` agree to 10⁻⁶, and so do rock eroded and land + lake + sea deposits in `landscape_info`. The last check found a bug: re-eroded sediment was not taken off the deposits it had been counted in, so the counters held gross deposition and missed 2.8% on a level-7 world. They are net now, and every change of height in the landscape stage goes through one routine that keeps the fields, load and counters in step.
- **Earth reference.** `crates/planet-core/data/reference/earth_etopo2022_level{5,6,7,8}.json` hold Earth's metrics on each grid, computed by the same Rust code from ETOPO 2022 v1 60 arc-second bedrock (NOAA NCEI, public domain) sampled at every 6th point (6 arc-minute point samples, not block averages) and averaged onto the grid cells with cos(latitude) weights. Land is bedrock > 0 m. `tools/reference/build_earth_reference.py` rebuilds them from the downloaded file after checking its sha256; the data file itself is not in the repository. Land fractions: 0.2732 (level 5), 0.2765 (6), 0.2770 (7), 0.2767 (8). There is no reference for other levels (the command says so), and none for other bodies.

## Measurements against Earth

Earth-like preset, level 8, seeds 1–5, compared with ETOPO 2022 bedrock resampled to the same grid. The numbers came from throwaway scripts; `planet validate` now computes the same definitions. **These numbers predate the craton, plate-speed and resampling-hole changes and have not been re-measured.** They also predate assembling the tectonic state on the history grid (2026-12-13); for that change's effect at level 7, see [record_convergence.md](record_convergence.md). At level 7 after them, land fraction is 0.23–0.35.

| | Model (5 seeds) | Earth |
|---|---|---|
| Land fraction | 0.30–0.33 | 0.277 |
| Land elevation p10 / p50 / p90 (m) | 67–151 / 372–590 / 1558–2391 | 64 / 380 / 1430 |
| Area above 3 km (share of planet) | 1.3–2.4% | 0.78% |
| Ocean elevation p10 / p50 / p90 (m) | −5.5 to −5.7 k / −4.3 to −4.4 k / −220 to −420 | −5359 / −4060 / −465 |
| Depth 0 to −200 m | 4.3–6.6% | 5.5% |
| Depth −200 to −1000 m | 4.7–5.7% | 4.0% |
| Depth −1000 to −3000 m | 3.9–5.0% | 9.4% |
| Land cell-to-cell relief p50 (m) | 72–104 | 42 |
| Coastline dimension | 1.18–1.24 | 1.40 |
| Largest landmass share of land | 0.17–0.34 | 0.56 |
| Korčák exponent (island sizes) | 0.31–0.41 | 0.50 |

Global erosion at level 8 is 3.0–3.9 km³/yr. Before subduction zones were routed around continents, land p50 was 485–832 m, p90 1965–3861 m, the area above 3 km 1.4–4.1% and land fraction 0.27–0.30: with less crust stacked in orogens, the same continental volume covers more area.

## Open problems

1. **Too much land and too much high ground.** Land median is now close to Earth's (1.0–1.6×), but p90 is 1.1–1.7× and the area above 3 km 1.7–3.1× Earth's. Land fraction is 0.30–0.33 against 0.277. Collisional transfer is still 5.4–7.9×10¹⁸ m³ in 500 Myr, against a rough Earth estimate of 2–3×10¹⁸ (today's continental convergence, about 5 km³/yr, held for 500 Myr). The measured causes:
   - Converging continent–continent contact averages 10–16 thousand km at 6–7 cm/yr, against about 5 thousand km at 2–3 cm/yr on Earth today. `normalize_motion` keeps the mean plate speed fixed, so the −2 collision resistance torque barely slows colliding plates.
   - About 70% of sutures join plates that split from a common ancestor within the last 100 Myr, and 10–17 per seed follow a subduction initiation within 25 Myr. Even with the routing change, 95 of 139 initiations (seeds 1–3) had continent within 200 km of the new boundary on both sides; at 6–7 cm/yr those collide within a few Myr. Routing around continents keeps blocks whole but does not keep the new trench away from them.
   - 25–41% of the area above 3 km is continental arc on 63–70 km crust, not collision.

   Tried and rejected, measured on 3–5 seeds: a coupled force balance with speed-dependent collision resistance, where plates weld when a collision stalls (transfer −25%, but area above 3 km rose to 1.7–3.1%, with more plates and longer contacts); requiring at least 500 or 1500 km of ocean between a new trench and continent on one side, else starting subduction at a passive margin instead (that fallback rarely succeeds, so few new plates formed, plates merged into 2–3, and transfer rose); continental subduction alone (it shrinks continents; see `collision_retained_fraction`). Each change to the speed of convergence lengthened the time collisions lasted by about the same factor. The measured lead is still initiation geometry: new trenches placed with continent close on both sides. A version that keeps them away without starving plate creation is the next thing to try. How collisions end (by slab break-off on Earth, not after a fixed shortening) is a second, unmeasured candidate.
   - Land fraction was above Earth's on every seed before the craton change and now spans 0.23–0.35 (see open problem 4).
   - With plate speeds bounded but with the start-up stall (level 7, seeds 1–5; not re-measured since), converging continent–continent contact averages 24–30 thousand km at 2.2–3.0 cm/yr: slower than before, but about twice as long. Transfer is 4.9–5.7×10¹⁸ m³ with cratons and 6.2–7.6×10¹⁸ with random-line rifts. The figures in the first bullet are from before these changes.
2. **Land too rough, from two separate causes.** Neighbour relief on land is 1.3–2.4× Earth's (ETOPO on the same grid). Splitting the relief of interior land (at least 6 cells from the sea) into bands by repeated neighbour averaging shows two parts. Level 8, RMS per band in metres, scale doubling per band from about 28 km:

   | | 28–56 km | 56–110 | 110–220 | 220–450 | 450–900 |
   |---|---|---|---|---|---|
   | Earth | 54 | 61 | 85 | 128 | 236 |
   | Model, seeds 1 / 2 (ratio) | 1.41 / 1.64 | 1.16 / 1.36 | 1.01 / 1.27 | 1.21 / 1.74 | 1.45 / 2.09 |
   | Before the landscape stage, seeds 1 / 2 | 0.30 / 0.39 | 0.44 / 0.55 | 0.72 / 0.91 | 1.12 / 1.47 | 1.41 / 1.80 |
   | Level 9, averaged to level 8, seed 1 | 1.17 | 1.03 | 0.94 | 1.13 | 1.43 |

   - **Large scales come from the plate history.** The excess above about 220 km is there before the landscape stage runs and does not change with the landscape grid: mountain belts are too high or too broad (area above 3 km is about twice Earth's).
   - **The grid scale depends on resolution.** The landscape stage cuts valleys one cell wide whatever the cell size, so a cell's height behaves like the channel floor, not the mean of the ground it covers. Run at level 9 and averaged to level 8, the finest band falls from 1.41× to 1.17× Earth's. The rest may be partly in the reference: ETOPO here is 6 arc-minute point samples averaged onto cells, which keeps some sub-cell relief.
   - **Not the cause:** the Hack's-law cap on drainage area (turning it off changed neighbour relief by under 5% while erosion rose 1.6×), and hillslope creep, which acts over a few hundred metres.
   - **Possible fix, not tried:** let a cell's height stand for its mean, above its channel by a sub-grid hillslope relief set by the erosion rate, Sc and the hillslope length.
   - Separately, radial, comb-like valleys remain on smooth domes, because the starting roughness is 1 m white noise and the history's surface is smooth below its 112 km spacing.
3. **Continental slopes too gentle.** The 200–1000 m depth band is 1.2–1.4× Earth's and the 1000–3000 m band is about half of it. Sediment builds out to the wave base along each path, and nothing carries it past the slope to deep-sea fans (turbidity currents).
4. **Continental interiors are too small, and land fraction is high.** Share of an area farther than 600 / 1000 km from the sea, same level-7 grid, full pipeline, seeds 1–5:

   | | > 600 km | > 1000 km |
   |---|---|---|
   | Earth, land (ETOPO > 0 m) | 0.36 | 0.17 |
   | Earth, continental crust proxy (ETOPO > −1000 m) | 0.49 | 0.28 |
   | Model, initial noise continents | 0.47–0.49 | 0.25–0.28 |
   | With the start-up stall: continental crust after the history, random-line rifts | 0.16–0.24 | 0.04–0.07 |
   | With the start-up stall: continental crust after the history, cratons | 0.29–0.43 | 0.10–0.22 |
   | With the start-up stall: final land, random-line rifts | 0.06–0.18 | 0.00–0.05 |
   | With the start-up stall: final land, cratons | 0.01–0.24 (mean 0.13) | 0.00–0.07 |
   | **Current default: continental crust after the history** | 0.37–0.41 (mean 0.39) | |
   | **Current default: final land** | 0.10–0.33 (mean 0.24) | 0.00–0.14 |

   Current default, full pipeline: land 0.32–0.36 (mean 0.34; Earth 0.277), above Earth on every seed. The 0 to −1 km band is 0.08–0.13 (Earth 0.10), and every seed's hypsometry is bimodal. `earth_hypsometry_reference` fails on seed 1 (land 0.357 against its 0.25–0.33 window); `earth_like` passes. Continental volume grows 8–9% over the history. Seed 2 still floods and exposes much of its interior at once, 4 times: up to 0.125 of the planet lies within 10 m of sea level.

   **What happened in this work.** With the start-up stall (see "Plate speeds bounded"), plates stood still for about 130 Myr and then sped up. That made sea level rise in a burst at 130–200 Myr onto the flat undeformed continents, and land flipped between about 0.1 and 0.4. Seeds 1–2 ended drowned (land 0.21 in the history, 0.24 in the full pipeline), and both earth-like tests failed. Two changes were tried as 5-seed A/Bs under the stall: varied starting thickness, and the sediment layer (tables below). Varied thickness became the default. With the stall fixed, the A/B was redone for varied thickness (full pipeline, seeds 1–5, only the parameter differs):

   | | land | land > 600 km from sea | 0 to −1 km band | starting crust under water at the end |
   |---|---|---|---|---|
   | Uniform (default) | 0.32–0.36 (mean 0.34) | 0.10–0.33 (mean 0.24) | 0.08–0.13 | 0.01–0.04 |
   | Varied, 0.15 | 0.27–0.35 (mean 0.31) | 0.06–0.23 (mean 0.14) | 0.10–0.16 | 0.05–0.09 |

   Varied thickness lowers land interiors on 4 of 5 seeds and widens the shallow band on all 5; it lowers land fraction only by drowning thin crust. So it is off again. The sediment layer subducts even more with the stall fixed, so it stays off.

   **A/Bs measured with the start-up stall** (kept for the record; level 7, seeds 1–5, arms differing only in the two parameters). History only:

   | | land flips > 0.05 per step | max share within 10 m of sea | sea-level rise | continental volume over 500 Myr | land (history grid) |
   |---|---|---|---|---|---|
   | Neither | 2–9 | 0.19–0.29 | 800–980 m | +11% | 0.21–0.39 |
   | Varied thickness | 0 | 0.02–0.03 | 760–930 m | +11–12% | 0.25–0.39 |
   | Sediment layer | 0 | 0.01–0.02 | 370–620 m | −13 to −17% | 0.31–0.36 |
   | Both | 0 | 0.02–0.04 | 310–640 m | −13 to −21% | 0.27–0.34 |

   Full pipeline:

   | | land | 0 to −1 km band | bimodal | land > 600 km from sea |
   |---|---|---|---|---|
   | Neither | 0.23–0.35 (mean 0.29) | 0.09–0.22 | 4 of 5 | 0.01–0.24 (mean 0.13) |
   | Varied thickness | 0.25–0.35 (mean 0.30) | 0.09–0.20 | 5 of 5 | 0.09–0.27 (mean 0.17) |
   | Sediment layer | 0.29–0.30 (mean 0.29) | 0.09–0.10 | 5 of 5 | 0.15–0.23 (mean 0.18) |
   | Both | 0.25–0.30 (mean 0.28) | 0.08–0.14 | 5 of 5 | 0.08–0.25 (mean 0.17) |
   | Earth | 0.277 | 0.10 | yes | 0.36 |

   - **Varied starting thickness** (under the stall) removed the flips without touching the budgets: starting continental volume is identical, and the undeformed starting crust keeps a 10th–90th percentile height spread of 550–680 m at 500 Myr (without it, one level until the sea first reaches it, and split into a flooded and an exposed level after). Denudation still pulls exposed land towards one height: its rate grows with the square of height, so high ground wears down fastest.
   - **The sediment layer** (`ocean_sediment_layer`, off by default) gave the most Earth-like hypsometry, but 81–96% of the layer is subducted (2.9–3.5 km³/yr, against about 1.0–1.5 km³/yr estimated for Earth by von Huene & Scholl 1991), and continental volume falls 13–17% over 500 Myr. Earth's is roughly steady, and the default grows 11%. Only 16–24% of the layer is laid on another plate's crust, as into trenches. The rest is subducted because ocean floor here is young and recycled fast: in these runs the layer lasts 29–97 Myr (final volume over the subduction rate), and mean ocean age after 250 Myr is 31–80 Myr. Arcs add 5–6 km³/yr and denudation removes about 5 km³/yr in the model; how those compare with Earth has not been checked. So the layer stays off until the ocean-floor age and crust budgets are right.

   **Measured cause of the drowning under the stall (uniform starting crust).** The history now records sea level every step (`sea_track` in `tectonics_info.history`) and splits each step's change by the part of the step that caused it (`budget.sea_level_change`; the parts add up to the total, checked in `earth_like`). Level 7, history only, seeds 1–5:
   - **One flat plateau.** Every cell of the starting continents is given exactly `continental_crust_thickness_m` (`PlateHistory::new`), and denudation lowers each cell by an amount that depends only on its height above sea level. Cells that start level stay level. Over crust that has not been thickened, stretched or intruded since the start (`undeformed_initial_height_m` in the trace), the 10th, 25th, 50th and 75th height percentiles are identical to the metre at every step on every seed: 1575–1585 m above the sea at 2 Myr, 830–853 m at 100 Myr, 0–90 m at 192 Myr. Sea level reaches the plateau at 194–208 Myr on all five seeds, and in one 2 Myr step land falls from about 0.37 to 0.08–0.10. At the moment the sea crosses it, 0.26–0.29 of the planet lies within 10 m of sea level; Earth has 0.009 (ETOPO bedrock, same grid).
   - **Held near sea level.** Afterwards the plateau stays within about ±200 m of the sea. Flooded crust stops eroding, and exposed crust erodes back towards sea level. Land flips between about 0.1 and 0.4 several times (on seed 2 at 338–348 Myr, every step). Which side the plateau ends on decides the final land. On seeds 1–2 it ends 101 and 61 m below sea level in the dry frame (about 145 and 87 m of water), with 0.19 of the planet as submerged starting crust and land 0.21. On seeds 3–5 it ends 56–198 m above sea level and land is 0.34–0.39. In the full pipeline the same two seeds drown (land 0.24 on both), so this history mechanism is what carries through to the final planet.
   - **Sea level rises 800–980 m** (dry frame) over the history, in three phases on all five seeds:
     - 0–130 Myr: fill +370 to +415 m, plate motion −145 to −156 m. Almost no old ocean floor is consumed: its mean age climbs from about 92 to 220 Myr.
     - 130–200 Myr: a burst of new subduction zones consumes the old floor (mean age 220–237 → 78–126 Myr at 200 Myr, 31–47 Myr at 250 Myr). Younger floor stands higher, and plate motion adds +400 to +490 m; fill adds +120 to +190 m. This rise brings the sea to the plateau.
     - 200–500 Myr: plate motion −640 to −940 m, fill +410 to +530 m, arcs +90 to +160 m, flow +100 to +130 m. Mean ocean age stays 31–58 Myr.
     
     The first two phases are the start-up stall, not physics. With the stall fixed (current default, history only), sea level rises 780–920 m: fill +960 to +1170 m, arcs about +230 m, flow +110 to +130 m, plate motion −420 to −730 m. The uniform plateau stays 70–340 m above sea level at 500 Myr on most seeds, but one in five (seed 2) still floods and exposes at once.
   - Over the whole history, sediment fill adds 960–1100 m: eroded continent, 2.4–2.5×10¹⁸ m³, is moved permanently onto submerged margins, and every filled cell becomes continental crust, which the history does not subduct (`collision_recycled_m3` is 0 on all runs measured). Arc magmatism adds 140–250 m and crustal flow 150–170 m. Plate motion takes away 320–600 m: ocean floor ages and deepens, and crust is subducted. Denudation itself, eruptions and events change it by nothing: land above the sea holds no water, eruptions only record volcanoes, and events relabel plates.

   Physics this points to:
   - Real continents start with varied crust thickness: about 6–8.5 km standard deviation about a 39–41 km mean (Christensen & Mooney 1995; Mooney's later compilation). The stand-in tried here (`continental_thickness_variation`) drowns the thin parts instead, because denudation planes everything else to near sea level; a better stand-in would need denudation that leaves interiors high.
   - Denudation is the same everywhere. In reality it depends on rock type, climate, and how far a place is from the sea along its rivers: interiors far from the coast keep their height for a long time. Today the history planes a continent's centre as fast as its coast.
   - Ocean floor is made about twice as fast as on Earth, so it stays young and anything laid on it is subducted (open problem 5).
   - Sediment has no way back by default (the optional layer above gives it one). On Earth much of it goes down the slope onto oceanic crust, in fans and trenches, and is subducted or scraped onto margins. Continental freeboard has stayed roughly steady through the Phanerozoic (recalled, not checked).
   - **Continental area grows** from 0.40 to 0.47–0.49 of the surface over the history (sediment fill, stretching, arcs). Earth's has been roughly steady since about 3 Ga (Cawood et al.).
   - Earth's continental crust is thicker than the 35 km default: 41.1 km weighted mean (Christensen & Mooney 1995, USGS abstract). Changing the default should be its own measured change, not a fix for land fraction.

   Still from the history: stretched crust is 0.21–0.25 of final continental area, and relative motion across continent–continent boundaries is roughly 20× a rough Earth estimate. Plate boundaries left by the initial random layout cross continents, and the initial plate layout does not use lithospheric strength. Coasts are also too smooth (dimension 1.18–1.24 against 1.4).

   There are two lithosphere models: `core.tectonic_regime` gives one global conductive thickness (k·ΔT/q, used for elastic support), while the plate history derives a per-cell thickness from tectono-thermal age with Earth-calibrated TC1 defaults. Rift paths depend on how continental thickness (TC1) compares with conductive regrowth after stretching and with oceanic cooling, so the TC1 values do shape where continents break on other bodies. Joining the two (per-cell elastic thickness, TC1 scaled to the body's thermal state) is open.
5. **Ocean floor is made about twice as fast as on Earth.** Earth is the reference here, not a target: the aim is to find what the plate model lacks. Level 7, seeds 1–5, defaults, medians after 100 Myr: 5.9–6.3 km²/yr against 2.7–3.4 for Earth today (Cogné & Humler 2006; Rowley 2002, who finds it steady over 180 Myr). Mean ocean-floor age, per seed, has medians of 42–48 Myr (27–60 Myr step to step). A triangular age distribution with Earth's ~180 Myr maximum would give about 60 Myr; that is derived, not measured.
   - **Crust is not churned numerically.** Ocean floor created equals ocean floor subducted every step, and it matched (6.1–6.5 km²/yr) the opening that plate motion makes across boundaries. That opening was measured against the boundary direction smoothed over two cells. The measure is approximate: total opening and closing, which are equal for rigid plates, differed by about 25% in it. It was a temporary diagnostic and has been removed. Measured with raw grid faces instead, the staircase boundaries turn sliding into opening and closing, and opening appears as 10 km²/yr.
   - **Split into ridge length and spreading rate** (approximate; their product, the production, is the robust number):
     - ridge length about 75–83 thousand km, against 61–71 thousand km of ridge axis for Earth (Gale et al. 2013; an EGU 2025 compilation). The model counts any diverging oceanic boundary, including oblique, transform-like stretches, so its length is probably overstated and its rate understated compared with Earth's ridge axis;
     - full spreading rate about 7.0–7.4 cm/yr, against 3.8–5.6 for Earth (derived: production over ridge length).
     
     Part of the rate is the speed input (5 cm/yr mean; Earth references: 3.7 cm/yr for NNR-MORVEL56 today, from a map caption whose averaging is not stated, and a median RMS speed of about 4 cm/yr over 200 Myr, Zahirovic et al. 2015). The rest is a higher spreading rate per unit of plate speed. The speed is an input and is not changed here; changing it barely moves production (below).
   - **Ruled out as causes** (history only, medians after 100 Myr; 3 seeds unless stated):
     - the random part of plate motion (without it, production per unit speed rises slightly);
     - boundary resistance (`plate_edge_drag_length_m` = 0 leaves it unchanged);
     - continental drag (`continental_speed_factor` = 1, 5 seeds: unchanged);
     - small fast plates (plates under 3% of the surface make 6–17% of the ocean floor).
   - **The speed input is not the lever.** With 4 cm/yr (5 seeds, full pipeline; a diagnostic, not adopted), production falls only from 5.9–6.3 to 5.1–6.1 km²/yr. Slower plates are consumed more slowly, so more survive (10–12 against 7–9 after 100 Myr), boundaries lengthen, and most of the slower spreading is offset. Land (0.32–0.36), interiors and ocean age barely change.
   - **Plate count is not the cause.** Plates are born by rifting (a fixed rate per unit of continental area) and by subduction initiation (a plate splits wherever ocean floor older than `max_oceanic_age_s` lies far from a slab, 40–56 times per run), and die by suturing (58–74) or by shrinking away (5–17). The model keeps 7–9 plates after 100 Myr, probably fewer than Earth's sizeable plates (recalled, not checked). Plates that move together never merge, but that does not matter: under 1% of boundary length has a relative speed below 1 cm/yr.
   - **What does: almost every plate is pulled by a slab.** In most steps every plate has a subducting edge (median area on plates with none: 0). The median ridge opens at 6.5 cm/yr, and only 6.5% of ridge length (averaged per pair of plates; 17% counted per boundary face, which includes slow oblique stretches) opens slower than 2 cm/yr. On Earth about 36% of the ridge system does (Dick, Lin & Schouten 2003). Earth's slow ridges lie between plates without attached slabs.
     - The rule behind it: any oceanic boundary that turns convergent, however briefly or slowly (the random part of motion is enough), pulls its plate with the full slab force at once, whatever the age of the crust. Physically, slab pull grows with the length of slab that has sunk and with the thickness (age) of the subducting plate. A new or flickering convergence has no slab yet.
     - The likely fix, not yet tried: slab pull that grows with the slab sunk at each trench (up to a maximum length) and with the subducting plate's thickness. The trace now records the slow-ridge share and the area on slab-free plates to judge it.
   - **Open:** the reach of slab-driven flow (`mantle_flow_length`) defaults to Earth's mantle depth; it should be derived from each body's core size.
   - **What sets it.** Production per unit mean speed, in units of mean speed × planet radius, rises with the number of plates: from about 16 at 4–6 plates to 26 at 14 or more, across the steps of 10 runs. The 4 cm/yr arm confirms it is plate count, not the motion impulses that new rifts add: it has more plates and fewer rifts (19–27 against 21–30), and its ratio is 20.6–24.8 against 19.3–20.2. Earth's ratio is about 11–14 (production over a 3.7 cm/yr mean). Its plate count is not established here; it is recalled, not checked, as about 14 sizeable plates. If so, for its plate count the model's plates move against each other about twice as much as Earth's. Each model plate is driven only by forces on its own boundaries, against a still mantle. Tested: slab-driven mantle flow (see "Optional slab-driven mantle flow"). It makes motion more coherent (10–20% less ocean floor per unit speed at equal plate count, with a chosen suction share of 0.9) and slows the fastest plates from 20 to 13 cm/yr. But more plates survive, so production falls only about 10%, to 5.5 km²/yr; it is not the whole answer. The plate count itself comes from rifts at a fixed interval in time against plates consumed at a rate set by speed.

6. **Inland basins below sea level** are flooded by `core.ocean` and look speckled at their edges.
7. **Resolution.** Level 6 (110 km) is coarser than shelves and slopes, and erodes about 1.4× more than level 8. The Earth-like tests run at level 7 for this reason.
8. **Not modelled:**
   - climate: runoff is uniform;
   - glaciers;
   - erodibility that depends on lithology;
   - sediment composition (provenance);
   - external sea-level forcing (glacial cycles, changes in ocean-basin volume from the mantle); the history's own sea level does change (see open problem 4);
   - sediment porosity and compaction;
   - plate motion during the landscape stage.
9. **Performance.** Earth-like at level 8 takes about 110 s, of which the landscape stage is about 60 s. Its flow routing and flux passes are serial.
10. **The maximum crust thickness is not enforced in the plate history; seed 24 runs away.** Found 2026-12-13 while screening seeds 1–32 of the Earth-like preset at level 7. Not fixed.

    **Symptom (seed 24, level 7).** Every invariant passes, but the planet is not usable:

    | | Seed 24 | Median of 32 seeds | Earth |
    |---|---|---|---|
    | Area above 3 km (share of planet) | 17.4% | 1.25% | 0.76% |
    | Land elevation p50 | 5454 m | not computed | 381 m |
    | Land fraction | 0.241 | 0.343 | 0.277 |

    Ocean floor averages 14 Myr old. To reproduce (the history does not depend on the output level):

    ```bash
    target/release/planet generate --preset earth-like --level 5 --seed 24 --out worlds/seed24
    ```

    **Cause.**
    - `PlateHistory::flow_and_spread` spreads continental crust above `max_crust_thickness_m` (70 km) to thinner continental neighbours on the same plate, one cell ring per pass, for at most 64 passes. It then returns without checking or reporting what is left.
    - The output stage of `core.tectonics` clamps thickness to 70 km, so `crust_thickness` looks legal. Nothing there records the volume removed.
    - `recent_crust_thickening` is the internal thickness change since the denudation handoff, and it is **not** clamped. `core.landscape` applies it as uplift. In seed 24 (level 5) it reaches +243 km and −62 km, with 1.0% of the planet above +70 km. The surface rises from a maximum of 7.7 km before the landscape stage to 21.5 km after it.

    **Internal maximum continental thickness** (km), from temporary logging in a throwaway copy of the engine, sampled after the spreading passes:

    | Time (Myr) | 38 | 118 | 238 | 278 | 398 | 438 | 478 | 498 |
    |---|---|---|---|---|---|---|---|---|
    | Seed 24 | 70 | 115 | 53 | 111 | 210 | 148 | 267 | 485 |
    | Seed 31 (looks normal) | 102 | 91 | 144 | 73 | 70 | 70 | 71 | 70 |

    At the end of seed 24, 5606 internal cells are over the limit. Of those, 133 have no thinner continental neighbour on their plate. The other 5473 have one, so the passes ran out before the excess could spread.

    **This is not only seed 24.** Seed 31 exceeds the limit at many steps (151 km at most) and ends with up to 46 km of `recent_crust_thickening`, 0.07% of the planet above 35 km. At level 8, the five best-scoring seeds of the 32 (31, 15, 13, 30, 11) end with 44–57 km of `recent_crust_thickening` at most, with under 0.04% of the planet above 35 km. Their internal thickness was not logged. How much this contributes to the high-ground excess in open problem 1 is unmeasured.

    **Not established.**
    - Why seed 24 keeps converging. Its plate count falls to 1–2 in the second half of the history. `normalize_motion` holding the mean speed fixed (open problem 1) is a likely contributor, not a measured one.
    - How much crust volume the output clamp discards.
    - Whether uncommitted work plays a part. `plate_history.rs` and `tectonics.rs` were unchanged from commit 9ee0a48, so it is very likely not, but a build of that commit was not run.

    **Possible fixes, none tried.**
    - Make the limit hold: redistribute the excess over the connected continental region until none is left, and fail the stage if some cannot be placed (as is done for arc crust exceeding its column).
    - Record the volume removed by the output clamp in the budget.
    - Add a `planet validate` invariant: |`recent_crust_thickening`| no larger than `max_crust_thickness_m`.

    Clamping `recent_crust_thickening` alone would hide the symptom without fixing the history. A change to spreading changes every history, so judge it with a 5-seed A/B.

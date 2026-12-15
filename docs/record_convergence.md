# Do today's records converge across grid levels?

Status: measurement and first fix, 2026-12-13. Drives schema §2 and invariant 8 ([planet_record_schema.md](planet_record_schema.md)).

## Why this matters

The world function reads the record as cell means and reconstructs a smooth field that reproduces them. That works only if the record holds cell means of a field resolved at the grid scale. Otherwise any C1 reconstruction rings. On today's Earth-like records, with an unlimited conservative correction, it rang by 360–1,420 m at the 99th percentile and up to 2.2 km. Clamping the correction stopped the ringing but broke conservation. That clamp was a patch and has been removed.

## Method

The same configuration (`earth_like`, default seed) was generated at output levels 4, 5 and 6: 2,562, 10,242 and 40,962 cells; spacing about 446, 223 and 111 km. Geodesic grids nest: the first N vertices of level L+1 are the vertices of level L. Two comparisons follow from that:

- **Cell means:** restrict the finer record conservatively to the coarser grid and compare. This is valid only if both records hold cell means.
- **Same points:** compare the coarser record with the finer record at the shared vertices. This is valid for point samples.

The harness is `record_resolves_its_grid` in `crates/planet-world/tests/adapter.rs` (ignored; set `PLANET_WORLDS`, optionally `PLANET_FIELD`).

## Results

**Cell means disagree by about the finest octave's own amplitude.** `elevation_eroded`:

| Comparison | rms difference | field rms |
|---|---|---|
| L5 vs L6 on level 5 | 965 m | 1,985 m |
| L5 vs L6 on level 4 | 382 m | 2,005 m |
| L5 vs L6 on level 3 | 192 m | 1,860 m |

The same holds before landscape evolution: `elevation_dry` and `elevation_resurfaced` give 1,068 m on level 5. Coastline cells are only modestly worse than interior cells (1,128 m against 903 m). Setting the coastline fBm amplitude to 0 changes nothing (0.6 and 0 give identical records).

**At the same points the history agrees exactly.** L5 vs L6 at the 10,242 shared vertices:

| Field | rms difference | field rms |
|---|---|---|
| `crust_age` | 0 | |
| `crust_type` | 0 of 10,242 cells differ | |
| `crust_density` | 0 | |
| `crust_thickness` | 2,425 m | 26,208 m |
| `elevation_dry` | 372 m | 2,143 m |

## What this means

1. **The output fields are point samples, not cell means.** `PlateHistory::project` evaluates the history's interpolation stencil at each output cell's centre. Restricting point samples of a field with steps (continent against ocean, age jumps across ridges) measures the field's variation within cells, not disagreement between runs. So the earlier reading, "a level-6 record resolves only about 450 km and its fine content is noise", was wrong. The plate history is the same planet at every level.
2. **Some assembly after projection depends on the output grid.** At the same points, crust thickness still differs by 2.4 km rms. That residual is concentrated by tectonic setting (rms of the L5−L6 difference at the shared vertices):

   | Setting | Cells | rms difference |
   |---|---|---|
   | continental arc | 177 | 10.0 km |
   | island arc | 100 | 6.1 km |
   | orogen | 813 | 4.8 km |
   | rift | 138 | 4.2 km |
   | passive margin | 800 | 2.7 km |
   | ocean basin | 4,800 | 1.3 km |
   | craton | 2,937 | 0.9 km |

   Steps in `tectonics.rs` that run on the output grid are the candidates. None has been confirmed as the cause yet:
   - plate-boundary edges;
   - distance fields to arc, trench, rift and coast;
   - arc crust rebuilt per unit length;
   - `arc_volcanoes`;
   - hotspot tracks;
   - the coastline enclosure fill.

   Elevation inherits the residual: 372 m in `elevation_dry`.
3. **A low-pass in the adapter is not a fix.** Blurring point samples cannot remove aliasing that has already happened. It was tried (heat kernel, σ = one spacing) and the cross-level disagreement did not shrink. It has been removed.

## What a correct record needs from the core

- **Cell means:** each projected or assembled field is the area mean over the output cell. For a history coarser than the output this is interpolation. For a history finer than the output it is a quadrature over the cell.
- **Physical lengths, not grid steps:** every operation on the output grid works in metres, so its result converges as the grid is refined.
- **Sharp margins as level sets.** Even exact cell means of a sharp continental margin cannot be reconstructed smoothly without ringing. `project` already computes the smooth signed distance to the margin, `sd0`. Storing it, with smooth fields on each side, would let the world function rebuild the margin as a level set at any zoom, in the same place at every scale. This is a candidate design, not yet tested.
- **The check:** invariant 8. Records at adjacent levels, both holding cell means, agree at the declared resolution.

Until this is done, the world function is correct on resolved synthetic records but will ring on real ones.

## First fix: assemble on the history's grid, transfer cell means (2026-12-13)

With a plate history, the tectonics stage now does all of its assembly on the history's internal grid: projection, plate boundaries, distances to trenches, arcs and coasts, the crust profiles across them, crustal flow, hotspots and arc volcanoes. That grid's spacing is a physical length (`history_spacing_m`, 120 km, giving level 6 for an Earth-sized body), the same at every output level. The output grid then receives area means of that one result.

How the means are taken: `CellMeans` in `planet-core/src/grid/transfer.rs` integrates the history field's piecewise-linear reconstruction over each output cell's Voronoi polygon by quadrature, with sub-triangles at most half the history spacing across.
- **Continuous fields** are means.
- **Density** is the mass-weighted mean, so thickness and mass per area are both conserved; Airy isostasy is linear in the two.
- **Categories** take the value covering most of the cell.

The non-history `layout` path and the single-lid regimes still assemble on the output grid. They are unchanged.

**Result: same configuration at output levels 4, 5 and 6, compared as cell means.** The comparison is not by parent map, whose staircase cells leave a residual even for perfect records: each finer record's piecewise-linear reconstruction is integrated over the coarser cells.

| Field | L5 vs L6 on level 5, before | after | field rms |
|---|---|---|---|
| `elevation_dry` (before landscape) | 1,068 m | 110 m | 2,029 m |
| `elevation_eroded` (after landscape) | 965 m | 155 m | 1,942 m |
| `crust_thickness` | 11,963 m | 521 m | 25,781 m |

**The remaining `crust_thickness` difference is the comparison's own floor, and this is measured.** The finest record's grid (level 6) is the history grid. That record is S·v, where v is the history-grid result and S takes cell means on the same grid. Solving S·v = record (BiCGSTAB, relative residual 4e-10) recovers v. Each coarser record can then be predicted as C_L·v. Test: `tectonic_records_are_means_of_one_field`.

| Field | record − C·v, level 5 | level 4 | record − C·(finest record), level 5 | level 4 |
|---|---|---|---|---|
| `crust_thickness` | 0.000 m | 0.000 m | 523 m | 241 m |
| `elevation_dry` | 55 m | 127 m | 110 m | 142 m |
| `elevation_eroded` | 161 m | 190 m | 156 m | 181 m |

- **`crust_thickness`:** the tectonic output at every level is exactly the cell means of one field. All of the 523 m is the comparison's floor: re-reconstructing a record before restricting it smooths by about a spacing.
- **`elevation_dry`:** 55–127 m (2.7–6.5% of the field rms) is real disagreement added by stages after tectonics and before landscape (isostasy, lithology, surface history). Which ones has not been measured.
- **`elevation_eroded`:** landscape evolution on the output grid adds more, to 161–190 m (8–10%).

**Cost:** tectonics takes 16.3–16.6 s at every output level; the history dominates. The full run takes 17.3 s at level 4 and 21.0 s at level 6, against 17.2 s and 22.6 s before.

**Land fraction, level 7, seeds 1–5, new against old assembly:**

| Seed | New | Old |
|---|---|---|
| 1 | 0.3557 | 0.3568 |
| 2 | 0.2929 | 0.3148 |
| 3 | 0.3308 | 0.3415 |
| 4 | 0.3429 | 0.3481 |
| 5 | 0.3445 | 0.3496 |

The new assembly is lower on every seed, by 0.001–0.022. Earth's value is 0.277.

`earth_hypsometry_reference` (seed 1, window 0.25–0.33) fails with 0.356, and failed with the old assembly too (0.357). It is a pre-existing failure from the milestone-3 work and is left failing.

Land fraction also still rises with output level (levels 4 / 5 / 6: 0.289 / 0.324 / 0.346, before and after this change). The elevation fields themselves barely show that rise. Measured against one fixed level (level 6's dry sea level, 1,598 m):
- `elevation_eroded` covers 0.340 / 0.346 / 0.346 of the area;
- `elevation_dry` covers 0.345 / 0.359 / 0.364.

The ocean stage's own sea level, though, falls with level: 1,669 / 1,627 / 1,598 m. So most of the rise enters in the ocean stage: sea level, water loading, and land counted cell by cell. Why has not been measured.

**`planet validate` against ETOPO at level 7, seeds 1–5, new against old.** These are regressions at output levels finer than the history grid:

| Metric | Earth | New | Old |
|---|---|---|---|
| landmasses | 140 | 60 / 177 / 92 / 67 / 55 | 53 / 119 / 64 / 60 / 60 |
| land farther than 600 km from the sea | 0.36 | 0.26 / 0.08 / 0.19 / 0.23 / 0.29 | 0.29 / 0.12 / 0.23 / 0.27 / 0.33 |
| land p50 (m) | 381 | 353 / 405 / 267 / 306 / 267 | 390 / 386 / 312 / 346 / 329 |

- **Interiors** were already too small (milestone 3, open problem 4). They are smaller on every seed now, partly because land fraction is lower.
- **More separate landmasses** on 4 of 5 seeds.
- **Nearly unchanged:** area above 3 km, slopes and coast dimension.

A likely contributor, not measured: margin cells take the majority crust type but the mean thickness, so a margin cell can be "continental, 20 km" and sit low.

**What the history grid now sets for outputs finer than it.** These no longer adapt to the output spacing. They lose detail at output levels 7–8 against the old assembly:
- `arc_volcanoes`: widened to σ ≥ 0.7 × the history spacing, about 78 km, with height scaled down to keep volume;
- the coastline fBm in `PlateHistory::project`: now 2 octaves;
- crustal flow (`crustal_flow_length_m` 50 km): below the spacing it smooths on;
- trench, arc, transform and slope profiles (20–60 km): point-sampled at 120 km.

Restoring adaptation to the output spacing would bring back the dependence on resolution. These are the inputs to the explicit-feature step below.

**Not covered by a golden or determinism test.** The small-test preset has no plate history, so its golden checksums are unchanged. The earth-like history path has unit tests for `CellMeans` (constants, convergence, integral, categories, thread counts), but no checksum lock.

## What still makes the world function ring

The conservative reconstruction of the new records still overshoots its neighbours: p99 905 / 595 / 440 m at levels 4 / 5 / 6, against 1,366 / 1,029 / 630 m before. The record now holds true cell means, but of a field with steps narrower than the history spacing:
- the continental slope: `continental_slope_width_m` 60 km;
- arcs: 50 km;
- trenches: 50 km;
- transforms: 20 km.

These steps are point-sampled on the 120 km history grid and then averaged. Exact cell means of a step still carry energy at the grid's own scale, and any smooth reconstruction of them rings.

The candidate next step is to represent narrow structure explicitly instead of as raster content:
- the core writes signed distances to the feature lines (continental margin, trench, arc axis) as smooth fields, with each feature's profile parameters;
- the world function adds each profile analytically at any footprint, and reconstructs only the smooth remainder conservatively.

This is not built yet.

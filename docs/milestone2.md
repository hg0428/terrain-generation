# Milestone 2: planet formation, tectonics v1, surface history

Status: **implemented, not committed.** This refines §6.2, §7.1 and §13 of [approach.md](approach.md). Each section below describes what the code does now, followed by its known limits. [Calibration](#calibration-against-real-bodies) compares the presets with Earth, Mars and the Moon, and [Open problems](#open-problems) lists what is not right yet.

## Goal

Replace the milestone 1 placeholders (noise terrain, rock types assigned by elevation) with a process chain driven by physics. The chain runs from a planet's bulk composition through its interior, tectonic style, crust and isostatic topography to impacts, and must work for any rocky or icy body. Every assumption is either a documented, overridable parameter or a cited relation.

## Default pipeline

Every body runs the same stages. Each process adapts its behaviour to the regime chosen in stage 2.

| # | Stage | Process | Main outputs |
|---|---|---|---|
| 1 | `differentiation` | `core.differentiation` | Planet-wide element masses: bulk, core, silicate (`Map`, kg); core mass fraction; radiogenic heat production. |
| 2 | `regime` | `core.tectonic_regime` | Regime (`mobile_lid`, `stagnant_lid`, `inactive`, `ice_shell`); surface heat flux; lithosphere thickness; surface and mantle temperature; whether liquid water is stable. |
| 3 | `tectonics` | `core.tectonics` | Per cell: plate id and velocity, boundary type, crust type, crust thickness, the part of it that is a young load, crust density and age, surface age, tectonic setting, dynamic topography. Planet-wide: plate and hotspot tables, substrate density. |
| 4 | `isostasy` | `core.isostasy` | `elevation_dry`: solid-surface elevation from crust buoyancy, plate cooling and flexure. |
| 5 | `lithology` | `core.crust_lithology` | `bedrock_material` and `bedrock_minerals` (renamed from its `surface_*` outputs); whole-crust composition per crust type. |
| 6 | `surface_history` | `core.surface_history` | Impacts (simple craters to multi-ring basins) and flood volcanism in time order: `elevation_resurfaced`; `lava_thickness`; `lava_load_subsidence`; `basin_relaxation_uplift` (zero unless relaxation is on); `crust_thickness_resurfaced`; final `surface_material` and `surface_minerals`; `surface_age_resurfaced`; `surface_exposure_ages` (area fraction per age bin); `unresolved_ejecta_thickness`; crater and eruption catalogues. |
| 7 | `space_weathering` | `core.space_weathering` | `optical_maturity` (OMAT) and reflectance at 415, 750 and 950 nm. Lunar-calibrated; marked not valid on bodies with an atmosphere. |
| 8 | `landscape` | `core.landscape` | Milestone 3: river erosion and deposition, marine sediment and rebound where liquid water is stable; otherwise a pass-through. See [milestone3.md](milestone3.md). |
| 9 | `ocean` | `core.ocean` | Sea level from the water inventory, with water loading; final `elevation` above the datum; `water_depth`. Reads `elevation_eroded` (by rename). |
| 10 | `budget` | `core.crust_budget` | Crust and mantle element masses. Conservation: silicate = crust + mantle for every element. |

A stage's parameters can be changed without listing the whole pipeline:

```toml
[stage_params.tectonics]
continental_fraction = 0.3
```

Overrides merge key by key, recursively through nested tables (e.g. `[stage_params.surface_history.volcanism]` changes only the keys given), into the default (or listed) stages, and an unknown stage id is an error. `planet config <preset>` writes the full pipeline with every parameter at its effective value: see [configs/earth_like.toml](../configs/earth_like.toml).

## New infrastructure

- **Planet-wide values:** a new field kind, `Global`, wired by name like any field: hashed, cached, validated, stored and exposed to Python. Its values can be:
  - `Number`;
  - `Text`;
  - `Map` (name → number, e.g. element masses);
  - `Table` (named columns with units, e.g. the crater catalogue);
  - `Record` (small JSON, for diagnostics).
- **Conservation laws:**
  - `MapSum`: a map equals the key-wise sum of other maps.
  - `ScalarBalance`: ∫input = Σ coefficient × ∫term. The surface-history stage uses it to prove that craters move material, only lava adds it, its load lowers the ground by the recorded subsidence, and relaxation changes it only by the recorded uplift.
- **Renaming:** every new process takes a `rename` table for its field names, so the same process can be wired in different ways.
- **Config sections**, each with neutral defaults (rocky, dry, airless, 4.5 Gyr):
  - `[composition]`: a reference bulk composition or explicit element fractions, the iron metal fraction, and per-element metal/silicate ratio overrides;
  - `body.age_s` and `body.bond_albedo`;
  - `[hydrosphere] water_gel_m`;
  - `[atmosphere] surface_pressure_pa` and `greenhouse_k`. The greenhouse term is a stand-in until the climate model in milestone 4.
- **Reference compositions:** [data/compositions](../crates/planet-core/data/compositions), generated by `derive.py` from transcribed tables:
  - Earth: McDonough 2003;
  - Mars: Yoshizaki & McDonough 2020;
  - Moon: Warren 2005 bulk silicate Moon plus a small Fe core.
- **Grid operations** ([grid/ops.rs](../crates/planet-core/src/grid/ops.rs)):
  - exact great-circle distance transform to source points, with barriers;
  - connected regions;
  - cells within a radius, and a reusable `Footprint` that floods any connected region given by a predicate (used for crater footprints), and `flood_from` from several seeds (used for ray sectors);
  - surface gradient of a scalar field (least-squares plane per cell).
- **Thin-plate flexure** ([processes/flexure.rs](../crates/planet-core/src/processes/flexure.rs)) for loads applied during a run, with the Kelvin function kei in `math`. Reusable for volcanoes, ice sheets and sediment later.
- **Shaded relief for inspection:** `planet export … --relief elevation [--sun-azimuth --sun-altitude --exaggeration]` and `export_image(..., relief="elevation")` multiply any render by a hillshade (Lambertian, sun fixed in each cell's local frame; flat ground = 1; no cast shadows). Elevation-as-brightness is not a substitute for comparing with photographs.
- **Diffusion:**
  - `diffuse` and `smooth` are reusable functions;
  - `smooth_multires` smooths long wavelengths on a coarser level and interpolates back.
- **Grid construction:** about 11× faster at level 10 (18.9 s → 1.7 s; level 9: 3.8 s → 0.23 s), and parallel. Every grid array is bit-identical to milestone 1.
- **Materials:**
  - 10 minerals, from the Handbook of Mineralogy;
  - rocks with modes from cited samples: gabbro (ODP 735B), granodiorite, lunar ferroan anorthosite (60025);
  - **lunar feldspathic highlands** (average upper crust): bulk composition from Korotev et al. 2003, Table 5 (FeO 4.4, Al₂O₃ 28.2 wt%); the mineral split is a normative calculation made for this database, not from a paper;
  - **lunar upper and lower crust** (`lunar_upper_crust`, `lunar_lower_crust`), the two layers of the primary anorthositic crust. Wieczorek & Zuber (2001) give plagioclase An96, mafics in equal parts olivine (Mg# 0.63) and orthopyroxene (Mg# 0.66), and 88 ± 4 vol% plagioclase above, 78 ± 6 below; the lower crust is "primarily noritic". Wieczorek et al. (2006, RiMG 60, Table 3.12) give 87.4 / 79.0 vol% plagioclase and Al₂O₃ 28.5–32.2 / 24.4–29.2 wt%. The entries compute to Al₂O₃ 30.5 / 26.3 and FeO 4.2 / 7.4 wt%, grain density 2829 / 2915 kg/m³, porosity 0.12. The equal olivine/pyroxene split of the lower crust is W&Z's assumption, not a measurement. The feldspathic-highlands entry above is the regolith average, which already mixes both layers and some mare; it is kept for reference but no longer used as the crust;
  - **high- and low-Ti mare basalt** as normative mineralogies of samples 70017 and 15555, from the mean bulk analyses in the Lunar Sample Compendium. They reproduce the measured FeO (18.6, 22.9 wt%) and TiO₂ (13.0, 2.2 wt%). The earlier mode-based entries gave 26.6 wt% FeO and 16.7 wt% TiO₂ for the high-Ti basalt, far from measured, and were replaced.
  - Diorite, gneiss, schist and granulite are **not** defined, because no verified modal data was found.

## Physics, by stage

### 1. Differentiation

- **Input:** bulk element mass fractions of the whole planet, from a reference composition or given explicitly.
- **Iron:** a fraction `iron_metal_fraction` goes to the core.
- **Other elements:** each partitions with a constant metal/silicate concentration ratio D. The core mass depends on every element's share, so the system is solved by bisection on the core mass.
  - The default D values are Earth's core/mantle ratios (McDonough 2003).
  - A reference composition can carry its own ratios. Mars uses Yoshizaki & McDonough's.
  - The Moon's are empty, meaning an Fe-only core.
  - Config entries override single elements.
- **Heat production:** from U, Th and K with per-nuclide constants from Ruedas 2017. Isotope ratios start at the Solar System's initial values (back-calculated from present-day ratios over 4.567 Gyr) and decay over the body's age, so a 4.567 Gyr body reproduces present-day heat production.
- **Checked against the sources:**
  - core mass fractions: Earth 0.323, Mars 0.18 and Moon 0.012, each within 0.003 (Moon within 0.0005);
  - Earth's silicate composition within 5% of McDonough's Table 2. That source does not close its own mass balance more tightly than a few percent.
- **Limitation:** real D values depend on pressure, temperature and oxygen fugacity. Applied to other bodies, Earth-derived values are a first-order model.

### 2. Regime

The heuristic is documented and can always be overridden with `regime = "..."`.

- **Surface heat flux:** q = (radiogenic heat / Urey ratio) / area.
- **Thermal lithosphere thickness:** L = k·ΔT / q.
- **Surface temperature:** T = [F(1 − A)/4σ]^¼ + greenhouse.
- **Liquid water:** needs pressure above the triple point and a temperature between melting and boiling.

| Condition, in order | Regime |
|---|---|
| Water layer and surface below freezing | `ice_shell` |
| L/R > 0.07 | `inactive` |
| Liquid water stable | `mobile_lid` |
| Otherwise | `stagnant_lid` |

- **The 0.07 threshold is a choice**, between Mars (L/R ≈ 0.03) and the Moon (≈ 0.28).
- **Ice shell is tested before inactive**, so a small icy moon is not classed as a dead rock.
- **Results:**
  - the three presets get their known regimes;
  - Venus-like, Mercury-like, Europa-like, dry-Earth and young-body cases behave as expected (tests).
- **Unknowns, stated:** mobile vs stagnant lid on real planets is not settled science. Tying plate tectonics to liquid water is a heuristic, not a law.

### 3. Tectonics, a kinematic snapshot

Shapes are defined in 3D with domain-warped noise. A finer grid gives the same planet in more detail.

**Mobile lid**

- **Plates:** weighted, warped spherical Voronoi regions, with fragments merged so every plate is connected. Each plate has an Euler pole; continental plates are slowed, and speeds are scaled to the target mean.
- **Continents:** fBm regions thresholded to the target area fraction, independent of plate boundaries.
- **Boundaries:** classified from relative velocity as ridge, rift, subduction, collision or transform.
  - Ocean–ocean subduction polarity is decided per plate pair: the older plate subducts. Per-edge decisions gave beaded, flip-flopping arcs.
- **Distances:** exact great-circle distance transforms, which respect plate boundaries.
- **Ocean crust age** = distance to the ridge on the same plate / half spreading rate, capped at 180 Myr.
- **Collision thickening** = `collision_thickening_fraction` (0.35) × the convergent shortening, decaying away from the suture.
  - **The 0.35 is chosen, not derived.** With full shortening, ~15% of the surface was orogen and 5% stood at 5–6 km.
- **Other features:**
  - trench and outer rise (dynamic topography);
  - volcanic arcs with along-strike peaks;
  - rift thinning; transform troughs;
  - passive-margin tapering;
  - hotspot tracks with volcano loads and swells.
- **Load/base split.** Crust thickness is split into:
  - a **base**, compensated locally (Airy). The base is smoothed by crustal flow over 50 km, so cell-scale steps cannot make spikes.
  - a **young load** (arcs, volcanoes), which isostasy supports flexurally.

**Other regimes**

- **Stagnant lid:** a single lid; a degree-1 dichotomy (tanh profile); volcanic provinces with shield volcanoes as loads. The thin-crust hemisphere has a younger surface.
- **Inactive:** primary crust (basaltic, or anorthositic in the Moon preset) with a dichotomy. For stagnant and inactive bodies alike, its amplitude is drawn from the seed (0.15–0.45 of the mean thickness) unless `dichotomy` is set, and its boundary width from 0.12 (sharp, like Mars) to 0.6 (broad, like the Moon) unless `dichotomy_width` is set; the Mars and Moon presets set 0.12 and 0.6. The regime no longer picks the width; the info record gives the thick-side pole (`dichotomy_thick_side_lat_deg`, `_lon_deg`) and `dichotomy_offset`.
- **Enriched terrane (option, any regime):** `enriched_terrane_fraction` (default 0, none) makes a spherical cap with a warped edge, output as the `enriched_terrane` field (0–1). It stands for a region rich in heat-producing elements, like the Moon's Procellarum KREEP Terrane, which covers 16.56% of the surface with crustal Th of 4.2–8.2 ppm against 0.24 ppm in the highland crust (Taylor & Wieczorek 2014; Laneuville et al. 2018; both as cited by Hu et al. 2026, arXiv:2603.01678). It is centred on the thin-crust pole unless `enriched_terrane_center_deg` is given; on the Moon the PKT lies on the thin-crust side, but why is debated. Today it only biases where flood lava erupts (§6). It does not yet carry Th, U or K into the composition fields, and it does not heat anything.
- **Ice shell:** water-ice crust over an ocean substrate.

### 4. Isostasy

- **Root** = [ρc·(h − h_load) + smooth(ρc·h_load, √2·α)] / ρ_substrate.
- **Elevation** = h − root − thermal subsidence + dynamic topography, shifted to an area mean of zero.
- **Thermal subsidence:** a plate model (Turcotte & Schubert eq. 4.132) on crust age. It reproduces GDH1 water-loaded depths within 6% + 60 m from 1 to 160 Myr (test).
  - GDH1 parameters come from Stein & Stein 1992, via DeLaughter et al. 2005.
  - **Unverified:** the diffusivity is derived as k/(ρ·Cp), with Cp = 1171 J/kg/K from memory. The research did not find GDH1's own value. The test passing suggests it is close.
- **Flexure:** the flexural parameter α follows from an elastic thickness Te. Te is taken as the depth of an isotherm (default 600 °C) in the conductive lithosphere, capped at 150 km.
- **Error checks:** crust as dense as its substrate, or loads outside 0..h, are reported as errors.

### 5. Lithology

- **Surface bedrock:** looked up by `setting` or `setting:crust_type`; the more specific key wins.

  | Rock | Settings |
  |---|---|
  | Basalt | Oceanic and volcanic settings |
  | Andesite | Arcs |
  | Granite | Orogens. A stand-in: no metamorphic rocks are defined. |
  | Granodiorite | Cratons and passive margins |
  | Lunar upper crust | Anorthositic highlands (the primary crust; the regolith average would count both layers and mare twice once craters mix them) |
  | Water ice | Ice plains |

- **Layered crust columns** (`layers.<crust type>`: a list of `{ material, thickness_fraction }`, top first, fractions summing to 1). The surface-history stage starts each cell's stratigraphic column from these (§6). The output `crust_columns` gives each type's layers with thickness and mass fractions, its mass mix, elements and bulk density.

  | Crust type | Layers, top first (thickness fraction) | Source |
  |---|---|---|
  | oceanic | basalt 0.298, gabbro 0.702 | layer 2 2.11 km, layer 3 4.97 km (White et al. 1992) |
  | continental | granodiorite 0.300, andesite 0.275, gabbro 0.425 | upper/middle/lower 12/11/17 km (Rudnick & Gao 2003, as quoted by Hacker et al. 2015; a secondary source). Andesite and gabbro are stand-ins for the middle and mafic lower crust. Before, the three were equal mass thirds. |
  | anorthositic | lunar upper crust 0.5, lunar lower crust 0.5 | each layer ~25 km (Wieczorek et al. 2006); upper 30.6 / lower 29.2 km in Wieczorek & Phillips (1998) |
  | volcanic | basalt 1.0 | — |
  | ice | water ice 1.0 | — |

  Two layers of equal thickness is an end-member reading of the lunar sources: Cahill et al. (2009) find no steady trend with depth in central peaks, and the real lower crust's thickness varies.
- **Sedimentary cover is not generated:** deposition is milestone 3.
- **Density check:** each column's compiled bulk density is reported next to the density tectonics used (e.g. continental 2787 vs 2830, oceanic 2959 vs 2900 kg/m³, before the layer change; the layered anorthositic column is 2527 vs 2550). The two are not yet forced to agree.

### 6. Surface history

Impacts and lava eruptions are applied together, oldest first, so younger events overprint older ones. Code: [processes/surface_history/](../crates/planet-core/src/processes/surface_history).

**Population** ([population.rs](../crates/planet-core/src/processes/surface_history/population.rs))

- Neukum (2001) lunar production function and chronology, × `craters.flux_scale`.
- Drawn per quarter-octave size bin, each bin with its own random stream. Every crater is identical whatever the grid level or minimum size (tests).
- The function is fitted from 10 m to 300 km. Larger basins continue at its 300 km slope, which is an extrapolation.
- Uniform positions; ages from the chronology. A crater is kept only where the tectonic surface is older than it.

**Shape** ([crater.rs](../crates/planet-core/src/processes/surface_history/crater.rs))

- Five classes, by rim diameter D (lunar km; other bodies scale every transition by 1/g, an assumption):
  - simple bowl (D < 10.6 km) and complex crater with a flat floor and central peak (to 140 km), with Pike (1977) depths, 0.196·D^1.010 and 1.044·D^0.301 km;
  - protobasin (140–200 km): a ring grows as the central peak fades (protobasins 137–170 km, Baker et al. 2011);
  - peak-ring basin (200–500 km): flat floor and one ring at 0.5 D;
  - multi-ring basin (≥ 500 km): rings at 0.5 D/√2, 0.5 D and 0.5 D·√2 (0.354, 0.5, 0.707 of the rim), each an inward-facing step of the floor with a mountain ring on it.
- Sources for the basins: the ~200 km and ~500 km transitions (Neumann et al. 2015, from GRAIL); peak-ring basins 207–582 km (Baker et al. 2011); inner/main ring ratios of 0.45–0.55 for 13 basins of 326–1321 km (Neumann et al. 2015, Table 1); √2 ring spacing (Spudis 1994; Orientale's rings at 341, 481, 639 and 937 km). The classes overlap on the Moon (Hertzsprung, 571 km, has several rings; Freundlich-Sharonov, 582 km, one); here the split is sharp.
- Basin depth (from 200 km) follows Williams & Zuber (1998)'s Clementine fit to the best-preserved of 29 basins, log₁₀ d = 0.4092·(log₁₀ D)^0.5654 (km): 4.8 km at 300 km, 5.7 at 900, 6.6 at 2500. Between 140 and 200 km the Pike and basin depths blend log-linearly. The fit conflicts with Orientale's ~8 km measured rim to floor (Spudis et al. 1994) and South Pole–Aitken's >13 km. The fit is used because it is the broader sample; the conflict is unresolved.
- Assumptions: the complex floor (0.4 R) and central peak (0.1 of the depth), the basin floor (0.7 R), ring height (0.15 of the depth) and width (σ = 0.03 R), and equal steps between multi-ring rings. The catalogue's `morphology` column gives each crater's class.
- **Volume is conserved per crater.** The rim height is solved on the grid so that rim and blanket hold exactly the cavity volume (optional bulking). Checked to 1e-9 by a unit test and by the stage's `ScalarBalance` law. Rims come out ~0.84–0.99× Pike's rim fit (median, levels 7–9).

**Excavation and the crust**

- The transient crater follows McKinnon & Schenk (1985): D = 1.17·D_tc^1.13 / D_sc^0.13 (km), with D_sc the simple-to-complex transition (Pike's ~10.6 km on the Moon; McKinnon & Schenk use 11 km). Simple craters: D_tc = D / 1.2 (they end 15–20% wider; McKinnon, Schenk & Moore 2003). Applying this to multi-ring basins is an extrapolation.
- The excavation cavity is a paraboloid 0.1·D_tc deep. It removes lava, then crust, then mantle. The cavity's collapse lifts what is left beneath it, and the Moho with it, up to the final floor. All excavated material lands outside the rim as ejecta, with the (r/R)⁻³ profile, thickening the column there.
- Output: `crust_thickness_resurfaced`. Under the largest basins the crust falls to ~0 km (GRAIL: <1 km under Crisium and Moscoviense). The mean rises from 36.9 to 38.4 km because excavated mantle now sits above the Moho.
- The topographic blanket keeps the volume closure above, so in big basins the ejecta column is thicker than the surface rise: the column outside sinks (Moho deepens), and the basin interior is a superisostatic mantle plug. This is the mascon state.
- **Check against GRAIL.** The measure is Kamata et al. (2015)'s crustal thickness ratio: the thinnest ring of the azimuthally averaged crust inside the rim, divided by the crust at 2–3 radii. Mare is included, as in GRAIL crust models (`relax::kamata_ratio`).
  - Observed for basins younger than pre-Nectarian 4, 530–1114 km (Kamata et al. 2015, Table 1): 0.07–0.44. Examples: Crisium (1092 km) 0.07, Orientale (928 km) 0.20, Imbrium (1114 km) 0.36. South Pole–Aitken: 0.41–0.43.
  - Model, basins of 500–1200 km at levels 7 / 8 / 9: 0.14–0.40 / 0.10–0.40 / 0.05–0.40, with medians 0.18–0.20. Within or just below the observed range.
  - Model, basins over 1200 km: 0.04–0.16. One observation, South Pole–Aitken, lies outside this (see the inflow below and Open problems).
  - Why the model matches at 500–1200 km: its excavation (0.1 D_tc deep) leaves part of the crust under the centre. In hydrocodes the same excavation depth strips the crust, and the cap of crust seen by GRAIL forms as crust flows back during collapse (Miljković et al. 2016; Johnson et al. 2016). The two routes give similar caps for these sizes, but the model's route fails for giant basins, where excavation outruns the crust.
- **Not relaxed, deliberately.** Viscous relaxation of basins needs a Moho hotter than 1300–1400 K at the impact, i.e. an elastic lithosphere thinner than ~30 km, which lasts less than ~50 Myr after the magma ocean solidified (Kamata et al. 2015). Their GRAIL table shows relaxed crust (ratios 0.75–1.0) only among the oldest pre-Nectarian basins, older than this model's crater record (≤ 4.2 Gyr). No published law gives how much relaxes against Te.
- **Relaxation option** (`relaxation.mode = "on"`, off by default; [relax.rs](../crates/planet-core/src/processes/surface_history/relax.rs)). When a basin of ≥ 200 km forms, lower crust flows in from the surroundings:
  - inside the rim, the crustal contrast and the superisostatic anomaly both shrink by a fraction f, tapered to zero at the rim;
  - the crust comes from the annulus out to 3 radii, thinned evenly, which sinks by Airy isostasy;
  - crust volume is conserved exactly, and the surface change is the new output `basin_relaxation_uplift`, which is part of the elevation conservation law.
- f is 0 at Te ≥ 30 km (Kamata et al. 2015) and rises linearly to 0.7 at Te ≤ 12 km, with Te at the basin's age (see *Elastic thickness over time*).
  - The 0.7 comes from Kamata's relaxed ratios: ~0.2 rising to ≥ 0.75.
  - 12 km is Crosby & McKenzie (2005)'s pre-Nectarian Te.
  - The linear ramp is an assumption.
- Further assumptions:
  - f ignores basin size, though long wavelengths relax more slowly and South Pole–Aitken kept its uplift (Kamata's Fig. 8);
  - relaxation is applied at once, while the real process takes 10⁶–10⁸ yr;
  - the anomaly is measured from the surface, ignoring the weight of any lava already in the basin.
- **On with the defaults, nothing relaxes**, because the default table gives Te ≥ 30 km over the whole crater record. The info record says so (`relaxation_note`). To use it, add an early thin-lithosphere row. The same table also switches on the crust inflow below (on by default); add `[stage_params.surface_history.crust_inflow]` with `mode = "off"` to see relaxation alone. For example, in a config:
  ```toml
  [stage_params.surface_history.relaxation]
  mode = "on"
  [stage_params.surface_history.lithosphere]
  # 12 km at 4.2 Gyr, 30 km from 4.1 Gyr, then the defaults (ages in seconds)
  elastic_thickness_table = [[1.32542e17, 12000.0], [1.29386e17, 30000.0], [1.23075e17, 30000.0], [1.16763e17, 50000.0], [3.78691e16, 100000.0]]
  ```
- Result at level 7 with that table (Kamata ratio, mare included):
  - all 21 basins of ≥ 300 km older than 4.1 Gyr relax, with f from 0.10 (a 2384 km basin at 4.11 Gyr) to 0.68;
  - with relaxation alone (inflow off), the ≥ 450 km ones go from 0.06–0.52 to 0.16–0.96. Only one reaches the 0.75–1.0 of the old lunar basins, so relaxation alone, with the assumed 0.7 maximum, falls short of them;
  - with the crust inflow below also acting (the config above as written), they reach 0.21–1.00, those of 700–1400 km 0.47–0.87. No ratio exceeds 1;
  - younger basins are unchanged; mare area moves from 13.9% to 14.1% (relaxation alone) or 15.0% (both).
  - The early Te itself is an assumption: the sources give only that it was under 30 km for less than ~50 Myr after the magma ocean solidified.
- **Crust inflow during collapse** (`crust_inflow`, on by default; [relax.rs](../crates/planet-core/src/processes/surface_history/relax.rs)).
  - Hydrocodes excavate basins to ~0.1 of the transient diameter (0.12 ± 0.01 at SPA scale, Potter 2012 thesis; Miljković et al. 2015), which strips the crust from the centre of large basins. Crust then flows back over the melt pool while the crater collapses (Freed et al. 2014; Johnson et al. 2016), more in hotter targets (Miljković et al. 2016).
  - For South Pole–Aitken, Trowbridge et al. (2018, LPSC abstract) rebuild a ~25 km cap from 40 km of crust with a hot geotherm and a melt viscosity of 10⁹ Pa·s. With a ten times higher melt viscosity, Potter (2012) leaves the centre stripped.
  - Modelled for basins of ≥ 200 km: inside the transient crater the crust is raised to at least a cap of c·h₀, where h₀ is the crust of the collapse zone (transient crater to rim) before the impact. The volume comes evenly from that zone (at most half its crust), and the surface stays put while the Moho moves.
  - c = 0.625 (Trowbridge's 25/40) at Te ≤ 12 km, falling linearly to 0 at Te ≥ 30 km. Te at the basin's age, as for relaxation. The thresholds, the ramp and the cap's tapered edge are assumptions.
  - **With the default table it adds nothing**: every basin in the record forms at Te ≥ 30 km (cold target). The info record says so (`crust_inflow_note`).
  - **Why it depends on temperature:** a constant cap of 0.625 for every basin (checked at level 7) puts every ≥ 450 km basin at 0.42–0.86, far above the 0.07–0.44 GRAIL gives for the younger basins (Orientale 0.20). The anchor belongs to a hot early target, so it cannot apply to all basins.
  - With the early thin-lithosphere table above, 18 basins get a cap. The ≥ 450 km basins older than 4.1 Gyr go from 0.06–0.52 to 0.11–0.71 (the low end is the 2384 km basin, formed at Te ≈ 28 km). Mare area rises from 13.9% to 15.4% and the mean mare thickness falls from 1.89 to 1.72 km: thicker caps weaken the mantle plugs, so the magma level stands less high over those basins and lava spreads more.

**Ejecta, mixing and rays**

- The surface composition field describes a layer `surface_layer_m` (1 m) thick. The crater interior takes the excavated mix (mantle material where the cavity reaches below the crust).
- Outside the rim, the primary deposit mixes with local ground by Oberbeck (1975)'s local mixing ratio μ = 0.0183·r^0.87, r in km (μ ≈ 1 at 100 km). Above μ = 5 it follows Petro & Pieters (2006): 0.5μ + 2.5. The source for the constants is a secondary one (MoonPIES code and its paper citing Oberbeck via Zhang et al. 2021). The surface layer takes min(1, t(1+μ)/layer) of a deposit that is only 1/(1+μ) foreign.
- Beyond `ejecta.continuous_radii` (2 R) the deposit is multiplied by a lognormal concentration C (`crater::RayField`), ramped in over the next 2 R. C's mean over azimuth is 1, so the continuous law's mass is kept; each crater's table is renormalised to exactly 1 at every range. It has two scales:
  - **Prominent rays, fixed in azimuth.** Sabuwala et al. (2018) traced each ray in granular experiments back to one valley at the impactor's edge: the topography of the impact site seeds the rays (N ∝ impactor diameter / undulation wavelength). The engine does not resolve the ground at impactor scale, so `ray_count` (default 10) is **observed, not derived**: lunar craters 10 m–84 km across have 6–20 rays, mean 10.7 (Elliott et al. 2018). Contrast `ray_contrast` σ = 1 is an **assumption**.
  - **Clumps:** the curtain breaks into clusters spaced θc = 0.058 rad (Kadono et al. 2019; independent of impact speed and grain size). In ln(range) they extend 2θc: θc is of the order of the fluctuation-to-radial velocity ratio and range ∝ v². Contrast `ray_clump_contrast` σ = 0.5 is an **assumption**.
  - Both are Gaussian fields with Gaussian spectra (random Fourier modes). With azimuthal spectral width k, the expected number of up-crossings of the median round the crater is k (Rice), so k = `ray_count` for the rays. Kadono's spectrum exp(−c²f²) in cycles f gives k = √2·π/θc for the clumps.
  - A cell sees the field averaged over its window: each mode is damped by a Gaussian with the variance of the cell's half-width box, and the lognormal is taken over the smoothed field with its reduced variance, so the cell mean stays 1.
- Rays end where they stop renewing the surface, not at a set length (below). Distal ejecta is followed only where even the local peak of C renews or replaces at least `ray_min_renewal` (5%) of a cell, a cost cutoff, up to `ray_extent` (100 R).
- Distal ejecta beyond the blanket changes composition and exposure only, not elevation.
- Cells whose tectonic surface is younger than an impact keep their composition and exposure. Their topography is not yet masked.

**Exposure ages**

- `surface_exposure_ages` is a distribution per cell: the area fraction whose surface layer was last renewed in each age bin (four bins per decade from 1 Myr, plus [0, 1 Myr) and an open last bin). Labels are `lo..hi` in seconds. A distribution rather than one age, because rays and small craters renew part of a cell.
- Renewal: crater interiors and new lava renew all of a cell. Everything churned is fresh, local soil included (Hawke et al. 2004; Elliott et al. 2018). In the continuous blanket, a churned thickness t(1+μ) at least `reset_thickness_m` (0.1 m, the weathered skin) renews the ground, a thinner one the fraction t(1+μ)/0.1 m.
- Beyond it, distal ejecta renews through secondary craters (blended in over the clumping ramp). A secondary of diameter d and depth k·d spreads its cavity as a (r/R)⁻³ blanket that covers the skin out to (k·d/3·skin)^(1/3) radii, so the depth churned per area renewed is h = ½(k·d)^(1/3)(3·skin)^(2/3), and the renewed fraction is t(1+μ)·C/h. d is the largest secondary at that range, from Singer et al. (2020, Table 3): d = 0.022·D^1.96·r^(−0.14 ln D) km (lunar, ±50%); k = `secondary_depth_ratio` 0.11 (Pike & Wilhelms 1978). Secondaries shallower than the skin renew nothing. The cube root makes the result insensitive to d.
- Secondaries land at random, so their renewed patches overlap: the renewed fraction is 1 − exp(−t(1+μ)·C/h), Poisson cover as in Elliott et al. (2018, eq. 7). The continuous sheet keeps min(1, t(1+μ)/skin).
- So rays end where secondaries stop renewing; nothing was tuned. **Measured per ray in a level-8 run**, as Elliott et al. do (a ray is a peak of the per-azimuth reach where the renewed fraction stays ≥ 0.5; young craters alone in their exposure bin):

  | Crater | Rays | Median ray | Max / median | Elliott fit 6.59·R^1.27 |
  |---|---|---|---|---|
  | D 31 km, 18 Myr | 10 | 208 km | 1.9 | 212 km |
  | D 40 km, 89 Myr | 12 | 323 km | 2.5 | 293 km |
  | D 47 km, 74 Myr | 13 | 398 km | 2.3 | 361 km |
  | D 65 km, 247 Myr | 10 | 789 km | 1.7 | 549 km |

  Median lengths are 0.98–1.44× the fit. In Elliott's own table, individual craters scatter 0.8–2.3× about it, with 6–20 rays and max/median 1.3–2.75. The checks are not fits.
- **Renewal per churned volume is not determined by the secondary size distribution.** Integrating Elliott's criterion (cavity area excavated below the skin h) over secondaries with cumulative slope s = b/(1−β) > 3 (fragment slopes b = −3 to −5.5, Bart & Melosh 2010) gives A/V ∝ R_h^(2−s)·R_min^(s−3). R_h ≈ 0.4 m is the smallest crater that renews and R_min the smallest secondary. This ranges from ~3 m⁻¹ (R_min = R_h) to ~0.3 m⁻¹ (R_min = R_h/10) against ~1 m⁻¹ for the rule used here. The answer hinges on extrapolating the fragment distribution 2–3 decades below the 3 m boulders counted, so it supports neither a cut nor a rise, and the rule is kept.

**Flood volcanism** ([lava.rs](../crates/planet-core/src/processes/surface_history/lava.rs); `volcanism.mode`, default `off`). It no longer switches on by tectonic regime (the old `auto` mode, on for inactive bodies, stood in for "is this the Moon"). With `mode = "on"` the eruption history (volume, start and end ages, rate table, lavas) must be given: it follows from the body's thermal history, which is not modelled yet. The Moon preset gives the Moon's (below); the small test planet borrows it so tests exercise lava.

- Volume: `volume_gel_m` = 263.6 m as a global layer, i.e. 10⁷ km³ on the Moon (Head & Wilson 1992). RiMG 60 (Wieczorek et al. 2006) calls this an upper limit, and older estimates run from 1.5×10⁶ km³ (western maria only; De Hon 1979) to 1.8×10⁷ km³. The GRAIL buried-crater analysis of Evans et al. (2016) gives at least 1.1×10⁷ km³ for the nearside alone, up to 3×10⁷ km³ (which they think too high). The review by Head et al. (2023) gives ~1–3×10⁷ km³. So 10⁷ km³ is now nearer the low end than an upper limit.
- Timing: 40 episodes from 3.9 to 1.2 Gyr (Hiesinger et al. 2011), with a rate table that is flat to 3.2 Gyr and falls to 5% by 1.2 Gyr. **The shape is assumed, and it is wrong:** it puts 15% of the volume before 3.6 Ga and 50% after 3.0 Ga, while most mare basalts are 3.6–3.8 Gyr old. See Open problems (no thermal evolution) for why this should be computed rather than refitted.
- **Where magma reaches the surface:** a magma column from a source at `source_depth_*` below the datum carries the lithostatic pressure there: ρ_magma·(level − z_src) = ρ_crust·h + ρ_mantle·(z_Moho − z_src) (Solomon 1975). Over isostatically compensated crust that level is uniform. Over basins whose crust was thinned more than their surface was lowered, it is higher by ~3 km. So eruptions favour basins, which is the observed link between maria and mascons.
- The source depth is the most sensitive parameter. Published bounds are ~60 km (neutral buoyancy at the Moho, Head & Wilson 1992) to ~118 km (hydrostatic limit, Wieczorek et al. 2001). The default, 100 km, lies inside them. At level 7, mare area is 15–21% over 60–118 km at 10⁷ km³ and 7–9% at 2×10⁶ km³: volume matters most, then depth. The default reproduces the observed 17% (16–18% at levels 7–9) without being tuned to it, but the two published volumes bracket the observation, so this is a consistency check, not a validation.
- Magma densities: 3000 (low-Ti) and 3100 kg/m³ (high-Ti) with 70/30 volume shares. These sit within the 2.75–3.20 g/cm³ range of liquidus densities (Wieczorek et al. 2000, LPSC); the individual values are assumed.
- **Magma density from composition** (`magma_density_model = "melt"`, an option; default `fixed`, the values above). Each lava material's minerals give its element budget, recast as nine major oxides with all iron as FeO ([material/melt.rs](../crates/planet-core/src/material/melt.rs)). The melt's density at temperature and pressure comes from Ghiorso & Kress (2004, Part II) and Ghiorso (2004, Part IV), both in Am. J. Sci. 304: partial molar volumes at 1 bar, compressibility from sound speed, and a rational equation of state stated to hold to 40 GPa within about 2%.
  - The magma level is the height of a compressible column, h = ∫dP/(ρ(P)·g), above a source whose pressure comes from the crust on top of a mantle compressed with a Murnaghan equation (San Carlos olivine, K = 126.3 GPa, K′ = 4.28; Abramson et al. 1997).
  - The mantle density (3330 kg/m³) is taken as the in-situ value at the Moho. Lunar seismic models allow 3150–3360 kg/m³ there (Garcia et al. 2019). Thermal expansion along the mantle geotherm below the Moho is not modelled; at about 1.7 °C/km it would partly cancel the compression.
  - Lava on the surface loads the ground with its material's bulk density.
  - Assumptions: the melt temperature (1300 °C, constant up the column) and the liquid heat capacity (the model's "typical" 100 J/(mol·K); the oxide values of Lange & Navrotsky 1992 were not obtained). Density changes by about 1% per 100 K and 0.3% at 2 GPa for ±20% heat capacity.
  - Validation (unit test): Apollo 15 green and Apollo 14 black glass at their measured neutral-buoyancy points (3.12 g/cm³ at 3.0 GPa, 1650 °C; 3.30 g/cm³ at 1.5 GPa, 1440 °C; read from Ghiorso's Fig. 3 to ±0.02) agree within 40 kg/m³; all three sink/float brackets hold; bulk moduli are 19–20 GPa; and green glass at its liquidus is within 1.5% of the Wieczorek et al. (2001) liquidus-density fit. A second implementation in Python agrees with ours, but it uses the same coefficient transcription, so it checks the coding, not the data.
  - Mare basalts 15555 and 70017 at 1300 °C come out at 2910 and 2956 kg/m³ at 1 bar, rising to about 2990 and 3040 kg/m³ at the source. Both lie in the 2775–3025 kg/m³ range of mare liquidus densities (Wilson & Head 2017). They are lighter than the assumed 3000 and 3100 kg/m³.
- **Fill and spill** (`emplacement = "lakes"`, the default): each episode opens vents drawn ∝ (magma level − ground) × area × the enriched-terrane factor below. Lava runs to the local low point, fills it as a level lake, and spills into lower depressions (up to 16 times). A lake never rises above the vent's magma level. A vent that reaches its level passes the remaining volume to further vents (up to 24 per episode); all lava was placed in every preset run.
- **Flow units** (`emplacement = "flows"`, an option): each episode is split into units of `flow_unit_volume_m3` (600 km³), each from its own vent. Lunar flows were volume-limited, not cooling-limited (Wilson & Head 2017), with batches of tens to hundreds of km³ and flow fronts 10–63 m high. So a unit spreads from its vent as a sheet up to `flow_thickness_m` (35 m) thick, always onto the lowest ground it can reach (ties go to the nearer cell), never above its upstream surface and never above the magma level. It runs downhill and over small bumps but does not climb. When it is enclosed with volume left, the rest ponds as a lake ([`lava::flow`](../crates/planet-core/src/processes/surface_history/lava.rs)). Unit tests check V/D coverage on flat ground, elongation downslope, no climbing, ponding in a bowl and the cap. The stage is ~4× slower with flows (30 s against 7 s for the Moon at level 7). Level 9, with ~17,000 units, is not yet measured.
- **Enriched-terrane productivity** (`enriched_productivity`, default 1, no effect): a vent's weight is multiplied by 1 + (k − 1)·terrane. Heat-producing elements in the PKT are one proposed cause of nearside mare volcanism (Wieczorek & Phillips 2000; Laneuville et al. 2013). No published law gives k, so it is an input, and no preset sets it. Measurements are in Open problems.
- **Dike vents** (`vent_model = "dikes"`, an option; default `cells`): lunar eruptions were fed by dikes 60–100 km across, each carrying 10²–10³ km³ (Wilson & Head 2017; Head et al. 2023). Each episode is split into batches of `flow_unit_volume_m3`, one per dike.
  - **Where a dike rises:** its source is drawn ∝ the head averaged over the dike's extent (`dike_length_m`, 80 km: magma level and ground both averaged as top-hat discs on a coarser grid, [dike.rs](../crates/planet-core/src/processes/surface_history/dike.rs)) × area × the terrane factor.
  - **Where it erupts:** within half a dike length of the source, at a cell drawn ∝ local head × area. A dike with no positive head in reach stalls, and its batch goes to another dike.
  - **Fill order:** source weights are recomputed every 16 batches, so sources respond to the lava already placed. This is a prototype: on the Moon at level 8 the stage takes ~60 s.
  - `source_overpressure_pa` (default 0) adds P/(ρ_magma·g) to the magma level, for either vent model. Wilson & Head (2017) find lunar melts needed at least 20–30 MPa. It has not been measured here.
- **Lava loads the lithosphere** (`lithosphere.lava_flexure = "on"`, the default). After each episode its lava, as a load ρ_magma·g·t, bends an elastic plate over the mantle (thin-plate point-load solution, w = −P·α²/(2πD)·kei(r/α); Hetényi 1946, Watts 2001). The ground and Moho sink by w; `lava_load_subsidence` records it. Broad loads end up mostly compensated, narrow ones are held up, and a bulge of up to ~0.1 km rises around the maria. The subsidence makes room, so later lava lands in the same basins: in later episodes 70–100% of the volume lands on earlier lava. On the Moon the earliest basalts are thought to have subsided soon after they erupted (Solomon & Head 1980). The magma level then uses the real column: lava on top and the ground lowered by w (`magma_level_under_load = "column"`). Where the plate holds part of the lava up, that raises the level under earlier maria. That suits a source within the lithosphere; a source in the fluid mantle below the plate would not see it. The alternative, `"compensated"`, ignores the rise. At level 7 the two give 13.9% vs 14.2% mare area and the same rise of the onto-lava share (0.4–0.5 in the first ten episodes to 0.8 in the last ten). So the concentration comes from the room subsidence makes, not from this choice.
- **Elastic thickness over time** (`lithosphere.elastic_thickness_table`). Default (no table): `core.isostasy`'s present-day elastic thickness Te₀ (from the lithosphere thickness and the 600 °C isotherm, now an output field, `elastic_thickness`), scaled back as a conductively cooling half-space, Te(t) = Te₀·√((T − t)/T) with T the body's age (Turcotte & Schubert, *Geodynamics*, §4.16). This is an approximation: radiogenic heat and convection make real lids thicken more slowly at first. Te₀ is 20 km for the Earth preset and 52 km for Mars. The Moon preset gives a table: 30 km at 3.9 Ga, 50 km at 3.7 Ga, 100 km at 1.2 Ga, linear in between. It is built from published ranges, not a single fit: 20–60 km for Nectarian and pre-Nectarian loads (Sugano & Heki 2004); ≲25 to >75 km by basin at 3.6–3.8 Ga, and ~100 km for the youngest maria (Solomon & Head 1980); 20–50 km to hold up the mascons (Arkani-Hamed 1998). The ages joining these are assumptions. E = 70 GPa and ν = 0.25 are the isostasy stage's values. Besides lava flexure, Te gates crust inflow and relaxation on every body.
- Flexure approximations: the plate is flat (r is the great-circle distance), which is poor when α approaches the Moon's radius (α ≈ 70–190 km here); the kernel is cut at 8α and rescaled so each load is exactly compensated in total; loads are summed on a coarse grid of spacing ≤ α/2. Impacts that later remove lava do not unload the plate.
- Lava is part of `crust_thickness_resurfaced` but is not yet taken from the mantle in the element budget.
- Wieczorek et al. (2000, 2001) find that the thickness of the upper, anorthositic crust controls eruption: maria where it is under ~5 km, except Procellarum (attributed to superliquidus magma and KREEP heating). This model has one crust layer. The enriched terrane can bias vents but does not heat anything.

**Retention** (`craters.retention_age_s`, default none)

- The Earth-like preset keeps only craters younger than 100 Myr. **This stands in for erosion until milestone 3; it is not a fitted value.** It used to switch on by regime (mobile lid with liquid water); a crater's real lifetime goes roughly as its depth over the erosion rate, which milestone 3 will provide.

**Sub-grid craters**

- Those smaller than 3 cells contribute `unresolved_ejecta_thickness`, an upper bound on regolith and megaregolith because reworking is ignored.

**Stratigraphic column** ([column.rs](../crates/planet-core/src/processes/surface_history/column.rs), [provenance.rs](../crates/planet-core/src/processes/surface_history/provenance.rs); `column_layers`, default 16; `ejecta_provenance`, default `z_model`)

- **Why.** Measured at level 7, the highland surface was 26% anorthite and ~40–45% forsterite. Real highlands are ~79% plagioclase. Al₂O₃ was 9.6–14 wt% against 28.2 in the Feldspathic Highlands Terrane; unmixing gave ~58% peridotite. FeO (6–7 wt%) hid it, because peridotite and anorthosite give similar FeO. The level-6 surface was 38% plagioclase; seeds 11 and 29 gave 55% and 50%. There were two causes:
  - each crater took its crust share from the 1 m surface layer, as if that layer filled the cavity. Anorthosite was never resupplied from depth while mantle kept being added, a ratchet that small craters compounded at finer levels;
  - ejecta had the cavity's mean composition at every range.
- **Store.** Each cell holds up to K layers (`column_layers`) above the Moho. Each layer is a thickness (f64) and fractions (f32) of a few end-members: the crust-type layer materials, the mantle, and each lava. Above K, the adjacent pair whose merge loses least (Ward's criterion) is merged; volume per end-member is kept exactly. `crust_thickness` and the lava column are kept in step with it. The top `surface_layer_m` is the surface layer: one well-mixed layer, never merged across its base, whose composition is the `surface_minerals` output. Results converge at K = 16 (mare FeO and the exotic profile move 0.8 wt% between 8 and 16 layers and < 0.1 between 16 and 64).
- **Craters dig the column.** The excavation cavity, a paraboloid of depth 0.1 × the transient diameter (Potter et al. 2012; Miljković et al. 2015), is binned by depth: 16 bins, with mantle below the column.
- **Ejecta is sorted by depth of origin** (Maxwell Z-model, Z = 3, flow centre at the surface). Material launched near the centre comes from shallow depth and lands far; material near the transient rim comes from deep and lands near the rim. The launch-position/depth table is integrated once and quantile-mapped to the paraboloid's depth distribution, so every depth is ejected exactly once. A blanket cell gets the mixture for F, the share of the crater's ejecta landing farther out, measured from the deposit actually laid down. Rays get the F = 0 mixture, the shallowest. `cavity_mean` restores the old behaviour. Miljković et al. (2015) find mantle reaches the surface only in basin centres and just outside the zone of crustal thinning, which this reproduces in kind.
- **Local ground.** A deposit of thickness t also digs local ground to μ_eff·t, with μ_eff = min(Oberbeck's μ, the depth of the largest secondary craters there / t) (Singer et al. 2020 fit, `secondary_depth_ratio`), and both go on the column as one layer. The Singer fit is extrapolated inside q < 2.
- **Flow at depth** (crust inflow, relaxation) moves crust at the column base. Inflow takes the region's outflowing base material; inflow with no source in the region uses the crust type's lowest layer.
- **Budget.** The stage reports `column_budget` (per end-member: initial, added, removed, final, unaccounted) and `ejecta_budget` (excavated vs laid down). On the Moon at level 6 the unaccounted volume is ≤ 3·10⁻⁸ of the column (f32 rounding), and the ejecta laid down matches what the cavities held to 0.0005 in share for every end-member. The airless-moon preset test asserts both.
- **Results, airless-moon, all highland cells** (median plagioclase and Al₂O₃ / FeO wt%):

  | | level 6 | level 7 |
  |---|---|---|
  | seed 3 (default) | 0.70, 25.0 / 5.4 | 0.70, 25.1 / 5.3 |
  | seed 29 | 0.81, 29.3 / 4.8 | 0.82, 29.4 / 4.7 |
  | seed 11 | 0.81, 29.0 / 5.1 | — |

  The levels now agree to 0.01. Far from basins (> 2 radii from every basin ≥ 300 km) seeds 11 and 29 give 0.84 and Al₂O₃ 30.1–30.3 / FeO 4.4, near the FHT (28.2 / ~4.5). Seed 3 is lower because it draws two basins over 2000 km; the real Moon has one. Its basin rims (1–2 radii) carry 0.64 plagioclase and 0.22 olivine. K = 4, 8 and 16 agree to 0.01; with `cavity_mean` seed 3 drops to 0.62 at level 6.
- **Limitations:**
  - the mantle end-member is Earth peridotite;
  - column density is not used by isostasy, so mantle-bearing deposits count as positional crust;
  - a crater interior's surface takes the cavity mean (no melt-sheet layer);
  - the stored column's top metre is not updated from the surface layer (see the open problem on the surface layer).

**Sub-grid lateral mixing** ([lateral.rs](../crates/planet-core/src/processes/surface_history/lateral.rs); `lateral_mixing`, default on)

- The same craters (10 m up to the grid's smallest, one shared set of diameter bins) also move surface material sideways. Each lands primary ejecta (R/r)⁻³ out to `ray_extent` radii and replaces min(1, t(1 + μ)/L)/(1 + μ) of the layer L = `surface_layer_m`, the rule resolved craters use. Its interior is replaced by the cavity's mean. Sources are the surface layer where the crater formed (lateral only, as for resolved craters).
- Integrated over the production function per unit N(≥1 km), this gives replacements of the layer by jump length. The expected composition then follows a linear jump process whose solution is a compound-Poisson random walk: a mixture of Gaussian smoothings over the walk's total squared length (each ring of radius Δ replaced by a Gaussian of equal second moment). Mixtures are computed by scaling and squaring on log-spaced bins that keep the mean; smoothings run on a cascade of geodesic levels (full-weighting restriction, linear interpolation, h²/4 of smoothing length² charged for each).
- Mixing is applied in epochs (three per decade of N1, plus one ending at every eruption). Each cell receives only the flux since its surface formed, so lava mixes only after it erupts.
- **From depth** (`from_depth`, default on). The same craters dig into the column ([DepthSupply](../crates/planet-core/src/processes/surface_history/lateral.rs)):
  - they overturn it. The volume each digs out of a depth interval (paraboloid cavities, binned to 4 intervals per decade from 1 m to the deepest excavation) is replaced in every interval by the mixture of everything dug, with mantle below the column. The column's thickness is kept; the part of the mixture that fills below the column is lost to the mantle (≈ 0.7% of the volume moved at level 7). On the Moon at level 7, 1.2·10¹⁶ m³ is moved in all;
  - they replace the surface layer with material from each depth, at the rate their interiors and blankets reach it (Z-model provenance), from the column as it stands after the overturn. About 2,000 replacements per unit N1 at level 7, mostly from the top 10 m.
  - An earlier version drew only from below the "mixed zone" (the cumulative unresolved ejecta, hundreds of metres), assuming everything above it already had the surface layer's composition. That assumption is false here, because the stored column never receives what lands on the surface layer, and it is removed.
- Per unit N1 on the Moon at level 7: about 5,500 replacements of a 1 m layer, about 650 of them by jumps longer than a cell. Small craters make most replacements, but the distal ejecta of craters near the grid limit reach hundreds of km.
- **Checks, level 7, airless-moon preset, with the layered column** (seed 3):

  | | no sub-grid mixing | sideways only (`from_depth` off) | default (sideways and from depth) |
  |---|---|---|---|
  | mare FeO wt% (10th/50th/90th percentile) | 13.6 / 17.6 / 20.2 | 10.4 / 14.8 / 17.5 | 16.7 / 19.7 / 20.9 |
  | highland FeO wt% (median) | 5.4 | 6.0 | 5.3 |
  | cells outside the Lucey calibration | 3,207 | 394 | 10,764 |
  | highland share of mare cells, 0–15 / 15–31 / 46–76 km from a contact | 0.29 / 0.29 / 0.25 | 0.55 / 0.51 / 0.40 | 0.19 / 0.17 / 0.13 |
  | mare share of highland cells, same distances | 0.07 / 0.07 / 0.06 | 0.21 / 0.20 / 0.14 | 0.08 / 0.06 / 0.04 |

  Shares are from unmixing surface minerals into the five end-members. Huang et al. (2017) compile highland material in mare soils of 50–80% at a contact, falling to 20–40% at the edge of a mixing zone a few km wide, and Clementine data showing under 10% at 20 km; Apollo 11, 12 and Luna 16 soils farther out hold over 20%, partly from crater rays. Sideways-only mixing therefore puts far too much exotic material 15–76 km out. The default's exotic fractions are closer, but its mare soils are too pure (FeO median 19.7 against 15–18 in Apollo soils) for a reason given in Open problems.

  **The paragraphs below were measured before the layered column and have not been re-measured.** At level 8 (~7.6 km cells) the same seed gives mare FeO 10.4 / 15.9 / 18.0 and highland 7.0, and the profile is roughly consistent in kilometres: at matched distances the level-8 mare runs 0.3–0.7 wt% higher (e.g. 14.9 against 14.2 at ~15 km in).

  Apollo mare soils hold 15–18 wt% FeO, against 18–24% in the basalts. Median FeO by distance from a mare contact (cells of ~15 km): highland 8.2 (6 cells out), 9.7 (1 out); mare 14.2 (1 in), 15.4 (3 in), 16.9 (10 in); without mixing it is flat on each side (6.9; 17.4–18.0). So there is a broad gradient on each side and a step at the contact. Li & Mustard (2000) fit mare–highland profiles with two diffusion coefficients, a steep zone of 4–5 km and a moderate, wider one. The steep zone is below the cell size, so this does not test it. At 10 cells into the mare the non-mare fraction is ~10% by FeO, against ~20% in Apollo 11/12 and Luna 16 soils 20–110 km from a contact; Huang et al. (2017) attribute part of that to ray heterogeneity at sample scale.
- **Mare units shrink in contrast with size.** At level 7, units of 5–50 cells drop from a median of 17.6 to 13.3 wt% FeO and units of ≥ 1000 cells from 17.5 to 16.5: small units are surrounded by highland ground. This is a measured effect of the model, not checked against small lunar mare ponds.
- **Highlands** (before the layered column). Far from any mare FeO rose only from 6.3 to 6.6 wt%, above the ~4.5 wt% mode of the northern farside Feldspathic Highlands Terrane (Gillis et al. 2004). The excess was the highland composition error described under Stratigraphic column; with the column, far highland FeO is 4.4–5.3 wt%.
- **The layer thickness governs it.** With `surface_layer_m` 5 m instead of 1 m (level 6), mare FeO is 18.1 rather than 15.1 wt% (median) and highland FeO 6.0 rather than 7.6. In the linear regime the replacement rate goes as 1/L. The value comes from the resolved-crater rule; it was not set for this, and no source fixes it. Huang et al. (2017, eq. 15) give a sourced, age-dependent gardening depth from the same production function; using it would have to apply to resolved craters too.
- **What it does not do:** it does not change the shape of mare outlines (see Open problems). Sideways transport moves only the surface layer; the column below is overturned in place and never receives it. The Gaussian-for-ring swap puts some long-jump material nearer its source than a ring would. Highland variety is reduced by it, as expected physically, but there was little to begin with.

### 7. Space weathering and reflectance

Code: [processes/optics.rs](../crates/planet-core/src/processes/optics.rs).

- **Maturity:** OMAT relaxes from fresh 0.31 to mature 0.12 as exp(−t/τ) with τ = 670 Myr, averaged over each cell's exposure-age distribution. No functional form is established in the literature, so the exponential is an assumption. Its constants pass through Grier et al. (2001)'s ejecta OMAT of Tycho (0.278 at 109 Myr) and Copernicus (0.178 at 782 Myr), given an assumed mature background of 0.12; the background is not verified (≤0.15 is reported). Young crater rims measure ~0.29 (Stickle et al. 2025), and full maturity takes ~0.8–1.1 Gyr (Denevi et al.). Both are consistent.
- **Reflectance:** the Lucey et al. (2000) Clementine relations are inverted. FeO = 17.427·θ − 7.565 with θ the angle of (R750, R950/R750) about (0.08, 1.19); OMAT is the distance from the same point; TiO₂ = 3.708·θ_Ti^5.979 about (0, 0.42). Given FeO and TiO₂ (from the surface minerals) and OMAT, the stage returns R415, R750 and R950. The constants were checked against the GRASS `i.feotio2` implementation citing the papers, not against the papers themselves.
- The FeO relation turns vertical at FeO ≈ 19.8 wt%. Soils richer in iron are clamped there and counted in `optics_info.cells_outside_calibration` (6–8% of Moon cells, all of them mare: the low-Ti basalt has 22.9 wt% FeO; see Open problems).
- Ice in the surface mix is blended in by mass with an assumed reflectance of 0.8.
- **Where it applies:** in `auto` mode it acts when surface pressure ≤ 1 Pa. Otherwise the surface keeps its fresh state and `optics_info.valid` is false with the reason: on such bodies chemical and aeolian weathering, which are not modelled, set the reflectance. The fields still exist; do not use them there.

### 8. Ocean

- Sea level is found by bisection so that the water volume equals `water_gel_m` × area, with water loading ρs/(ρs − ρw).
- An ocean forms only if liquid water is stable, the regime is not `ice_shell`, and there is water.
- **Datum:** sea level, or the mean solid surface when there is no ocean.
- Inland basins are not distinguished from the ocean until Priority-Flood in milestone 3.

### 9. Budget

- Crust element masses = Σ thickness × density × area × the column's element fractions.
- Ice crust counts as hydrosphere, not silicate.
- Mantle = silicate − crust. Negative entries are reported as deficits.
- A `MapSum` law checks every element. All three presets close with no deficits.
- **Earth-like result:** the crust is 0.7% of the silicate Earth. Earth's is also about 0.7%: roughly 2.1·10²² kg of continental plus 0.7·10²² kg of oceanic crust over a 4.0·10²⁴ kg bulk silicate Earth (approximate figures). It holds 29% of the silicate K but ~0% of the U and Th, because the starter rock modes contain no U- or Th-bearing accessory minerals. **The crust's heat-producing-element budget is therefore wrong**; adding zircon, monazite and apatite with real trace contents is future work.

## Calibration against real bodies

Values are for the presets at level 6–7. Tests ([tests/presets.rs](../crates/planet-core/tests/presets.rs)) check them with deliberately wide ranges. The reference values are well-known figures, noted for orientation.

| | Model | Reference |
|---|---|---|
| **Earth-like** | | |
| Regime | mobile lid | — |
| Core mass fraction | 0.324 | 0.323 |
| Heat flux | ~0.095 W/m² | ~0.09 |
| Land fraction | ~0.36 | 0.29 |
| Mean ocean depth | ~4.1 km | 3.7 km |
| Hypsometry | bimodal; land mode **+1 to +2 km**, sea mode −5 to −4 km | land mode 0–1 km |
| Elevation range | ~−9 to +10 km | −11 to +8.8 km |
| **Mars-like** | | |
| Regime | stagnant lid | — |
| Core mass fraction | 0.180 | ~0.18 |
| Relief | ~18 km | ~29 km |
| Other features | dichotomy, shields with flexural moats, cratered highlands, smooth young lowlands | — |
| **Moon-like** | | |
| Regime | inactive (L/R 0.28) | — |
| Core mass fraction | 0.012 | — |
| Elevation range | ~−9.4 to +8.6 km | ~−9 to +11 km |
| Maria share of the surface | 13.9% / 13.1% / 13.1% (levels 7 / 8 / 9), in thinned basins | 17% (Taylor & McLennan 2008) |
| Mare basalt volume | 1.0·10⁷ km³ input; all placed at levels 7–8, 99% at 9 | 2·10⁶–10⁷ km³ (RiMG 60; Head & Wilson 1992) |
| Mare thickness, mean over maria | 1.9–2.0 km | ≥1.5 km nearside (Evans et al. 2016, GRAIL buried craters); 0.74 km nearside (Gong et al. 2016, as cited; GRAIL); ~0.4 km western maria (De Hon 1979). The estimates disagree. |
| Mare thickness, centres of 500–1200 km basins (mean within 0.3 R) | 0–5.7 km | 3–6 km in mascon basins from gravity (Arkani-Hamed 1998); Imbrium 5.2 km (Williams & Zuber 1998) |
| Mare thickness, thickest cell | 10–14 km (inside a 2384 km basin) | — (no like-for-like measurement) |
| Crust ratio (Kamata's definition, mare included), basins of 500–1200 km | 0.05–0.40, medians 0.18–0.20 (levels 7–9) | 0.07–0.44 for basins younger than pre-Nectarian 4 (Kamata et al. 2015, Table 1) |
| Same, basins over 1200 km | 0.04–0.16 | South Pole–Aitken 0.41–0.43 |
| R750, maria / highlands (area means) | 0.092 / 0.211 (level 7, seed 3, with the layered column; before it 0.085–0.090 / 0.173–0.174) | ~0.11 / 0.13–0.21 (Apollo 17 stations, Clementine; normalisation uncertain by ~17%) |
| Highland soil FeO (5–95%) | 4.6–6.4 wt% (seed 3), 4.2–6.1 (seed 29), level 7 | 4.4 (Korotev et al. 2003) |
| Highland plagioclase / Al₂O₃ (median) | 0.70 / 25.1 wt% (seed 3), 0.82 / 29.4 (seed 29), level 7 | ~79 vol% (RiMG 60, upper crust 87, lower 79); FHT Al₂O₃ 28.2 wt% |
| Mare soil FeO (10th / 50th / 90th percentile) | 16.7 / 19.7 / 20.9 wt%, level 7 | 15–18 wt% (Apollo soils): **too high, see Open problems** |

Notes on the table:

- **Mars relief is short** because there is no Tharsis-scale volcano.
- **The Mars hemisphere contrast is plausible:** the lowlands are 3.5 Gyr old and the chronology is steep. Real northern plains show buried craters this model does not keep.
- **Lunar values** in the table were checked against the sources named, by a research pass recorded in this milestone's notes. Each was labelled as read in the source, read in a secondary source, or not verified, and only the first two are used here.

## Open problems

**One engine, bodies differ only in inputs.** No process branches on a body or preset name, and the regime-label gates are gone: volcanism, crater retention and the dichotomy width are now explicit parameters, with the Moon's and Earth's values in their presets (the Moon preset's output is bit-identical to before). Elastic thickness now follows the body (above). Defaults still calibrated on one body and inherited by others (audit, 2026-12-12):

- **Small-crater gardening ignores the atmosphere.** Sub-grid mixing and overturn integrate the lunar production function down to 10 m craters on every body, Earth included. An atmosphere decelerates impactors whose mass is below the air column they sweep (diameter ≲ 3P/(2gρ): ~5 m on Earth, ~8 cm on Mars, ~0.5 km on Venus), and fragmentation raises the threshold further; a sourced fragmentation model is needed before this is a default.
- **Crater production and size scaling.** Neukum's production function is defined in crater diameter and scaled only by `flux_scale`; gravity, impact speed and target density change the crater a given impactor makes (π-scaling, Holsapple 1993), and gravitational focusing changes the flux. Crater shape scales as 1/g only, with no target-material term (Earth's transition is ~2 km in sediment and ~4 km in crystalline rock, against 1.75 km from 1/g).
- **Absolute ages.** Chronology and the Moon's histories are in years before present; a younger body inherits the solar system's late bombardment tail.
- **Volcanism mechanics** (source depth 100 km, dike length 80 km, 600 km³ flow units) are lunar-derived defaults; source depth should follow neutral buoyancy, lava chemistry the mantle composition.
- **Ejecta fits at absolute range** (Oberbeck's μ, Singer's largest secondaries) ignore that ejecta lands faster at the same range under higher gravity.
- **Optics:** Lucey's calibration and the 670 Myr maturation time are lunar; maturation should scale at least with stellar flux.
- **Tectonics and isostasy constants are Earth's** (GDH1 plate base temperature 1723 K, which ignores the regime's mantle temperature; 7 km oceanic crust; 70 km maximum crust; trench and outer rise sizes), and stagnant-lid provinces and shields are Mars-sized with hard-coded ages; the regime's Urey ratio is fitted to Earth. None scale with gravity or heat flow yet.

**Earth hypsometry.** Superseded by milestone 3: with the plate history (denudation and shelf fill) and landscape evolution, land covers 27–30% with the land mode at 0–1 km, and `earth_hypsometry_reference` now runs (level 7). Land still stands too high on average; see [milestone3.md](milestone3.md#open-problems).

**Transforms below the grid.** Transform faults are narrower than a cell at level 7, so the `transform_fault` setting barely appears.

**Craters are applied to the dry surface.** Impacts on Earth-like bodies happen before the ocean is placed, so marine craters are not distinguished. That is acceptable while retention is 100 Myr; it needs revisiting with erosion.

**Missing impact physics:**

- no gravity or impact-speed scaling of crater diameter between bodies;
- basin rings are concentric and evenly spaced: no polygonal or partial rings, no terraced walls, and the ring heights and widths are assumptions;
- basins over 1200 km keep little crust at the centre (Kamata ratio 0.04–0.16 against 0.41–0.43 for South Pole–Aitken). The literature attributes SPA's cap to inflow during collapse in a hot target (Trowbridge et al. 2018) or to a differentiated melt sheet (Vaughan & Head 2014; Hurwitz & Kring 2014). The first is now modelled but needs a thin early lithosphere that the default history does not have (it is not established). The second is not modelled. Excavation depth is not the cause: hydrocodes agree with the model's 0.1 D_tc;
- relaxation is an option, off by default (see §6 for why and its assumptions);
- no oblique impacts (asymmetric ejecta, elliptical craters), no polygonal rims, no secondary crater chains;
- the 3-cell minimum crater draws craters as smooth bowls a few cells wide.

**Gaps the Moon exposes in the general physics.** The Moon serves as a test body here, not a target to fit. Each item below is missing physics that affects any body. The numbers are for the default Moon seed at level 7 with 10⁷ km³ of lava, and the terrane at the PKT's 16.56%. Hemispheres are split by the model's dichotomy axis. The observed values are a 30% nearside against 2% farside mare cover (Wilhelms 1987); South Pole–Aitken made ~10× less magma per area than the nearside; and most mare basalts are 3.6–3.8 Gyr.

| Run | Mare area | Thin / thick side cover | Lava in terrane (volume) | Thick-side 2071 km basin, lava/area vs thin side | Share of volume after 3.0 Ga, terrane vents / others |
|---|---|---|---|---|---|
| lakes, k = 1 | 13.9% | 20% / 8% | 44% | 1.56× | 0.51 / 0.50 |
| lakes, k = 3 | 11.4% | 17% / 6% | 74% | 0.76× | 0.47 / 0.59 |
| lakes, k = 10 | 10.4% | 18% / 3% | 86% | 0.19× | 0.47 / 0.67 |
| lakes, k = 30 | 9.5% | 17% / 2% | 94% | 0.12× | 0.50 / 0.64 |
| flows, k = 10 | 30.9% | 50% / 12% | 84% | 0.26× | 0.50 / 0.52 |
| flows, k = 30 | 24.9% | 42% / 8% | 92% | 0.09× | 0.50 / 0.54 |

Without the terrane, flows give 40% mare area (61% / 20%).

1. **No thermal evolution.** The eruption-rate table and the elastic-thickness table are prescribed lunar shapes, used on every body; the Te table also gates crust inflow and relaxation everywhere. The consequences:
   - the age distribution comes straight from the table and is wrong (above);
   - heat-producing elements cannot change timing, so with a productive terrane the age split has the wrong sign: vents outside the terrane are younger (0.59–0.67 of their volume after 3.0 Ga, against 0.47), while on the Moon the PKT stayed active longest;
   - on the far side the thick-side giant basin floods unless k is ≥ 10, a contrast no source gives.

   The engine already tracks K, Th and U, so radiogenic heating with decay, lid growth, and melt supply over time and place are within reach. A computed history would also replace the lunar Te table on other bodies. The Moon's age distribution should then be a check, not a refitted table. Validation targets:
   - **Dated units by age** (n = 319, Head et al. 2023, from Hiesinger et al. 2011 ages): ~3% at 4.0–3.9 Ga, ~67% at 3.8–3.4 Ga, ~15% at 3.3–3.0 Ga, ~11% at 2.9–2.1 Ga, ~4% at 2.0–1.0 Ga. These are unit counts, not volumes, and no area- or volume-weighted distribution was found.
   - **Peak and mean flux:** ~10⁻² km³/yr at the Imbrian peak, against a mean of 3–6×10⁻³ km³/yr (Head et al. 2023).
   - **Where late eruptions happen:** Procellarum ages run 1.2–3.93 Ga, with 36 of 60 dated units Eratosthenian, and younger basalts "occur preferentially in the Oceanus Procellarum region" (Hiesinger et al. 2011). But Serenitatis (2.44 Ga), Frigoris (2.61) and Crisium (2.71) also go below 3.0 Ga, and dated farside units reach ~1.5 Ga (Head et al. 2023). By our own tally of Hiesinger's tables, ~85% of units younger than 3.0 Ga lie in the PKT basins (Procellarum, Imbrium, Insularum); the share depends on where the boundary is drawn.
2. **Where eruptions happen is a statistical rule.** Vents are drawn ∝ head × area, and the head is a small difference of large terms. For the Moon's pre-lava column, a magma density of 3000 kg/m³ gives a positive head on 100% of the thin side and 53% of the thick side. At 3100 kg/m³ that drops to 1% and 0%. The two densities and their 70/30 shares are assumed, so they control mare area more than anything else. A magma density derived from composition now exists as an option; with it the head is positive almost everywhere on these surfaces (see "With magma density computed from composition" below). What is missing is a dike-ascent or eruption criterion for a finite batch (overpressure, crack propagation, the crust's density structure with depth).
3. **The two emplacement modes bracket reality from both sides.** Lakes cover too little of the plains: the thin side gets 17–20% against the nearside's 30%. Flows cover too much: even with 2.5–7% of the volume, the thick side gets 8–12% in sheets 0.2–0.3 km thick, against 2% in ponds. What is missing is what makes flows stack: vents that recur along the same dikes and regions, effusion rate, and cooling limits for slow eruptions.
4. **Long-wavelength support assumes uniform crust density and full Airy compensation.** Two observations then conflict. Setting the dichotomy to the GRAIL reading of ~30 km near / ~50 km far crust (Wilson & Head 2017, from Wieczorek et al. 2013 Fig. 3; amplitude 0.38 gives 29.5 / 45.5 km) makes the centre-of-figure offset 3.9 km, against the measured 1.9 km. The seed's 0.21 gives 2.2 km, but only a 9 km contrast. Lateral crust density differences or non-Airy support at degree 1 would reconcile them; this is unresolved until a source says which. The Moon preset keeps the seed draw.
5. **The default lava picture is a batch-size artifact.** `vents_per_episode = 3` gives each vent ~8×10⁴ km³, about 100× the sourced 10²–10³ km³ of a dike. Those huge lakes fill the deepest lows first, which is why maria look concentrated. With dike-sized batches, every vent and emplacement combination spreads or lace-fills (table below).
6. **Smaller items:** the terrane carries no Th field yet, and the basin-versus-plains thickness comparison above was not like for like (whole basin interiors against basin-centre estimates).

**What controls the look of flood lava (measured).** These are three seeds (3, 11, 27) of the default airless body at level 7, with 10⁷ km³ of lava. "Patches" are connected lava regions. The "small" column is the share of lava area in patches under 20,000 km²; lace means many of those.

| Vents / emplacement | Batch | Lava cover | Mean thickness | Patches | Largest 5 hold | Small patches |
|---|---|---|---|---|---|---|
| cells / lakes (default) | ~8×10⁴ km³ | 14–19% | 1.4–1.9 km | 116–204 | 27–41% | 7–11% |
| cells / lakes, 400 vents per episode | ~600 km³ | 27–32% | 0.8–1.0 km | 1489–1670 | 21–24% | 40–43% |
| dikes / lakes | 600 km³ | 27–31% | 0.8–1.0 km | 1455–1736 | 16–26% | 40–42% |
| dikes / flows | 600 km³ | 36–46% | 0.6–0.7 km | 329–661 | 57–92% | 6–14% |

- Refreshing the dike sources (fill order) and `magma_level_under_load = "compensated"` each change cover by under 1%.
- Flows do stack: 87–89% of the flow volume lands on earlier lava (`onto_lava` in the eruption table; 80–84% with dike-sized lakes, 29% for the default). Cover is broad anyway because vents are spread over the whole region where the head is positive.
- At level 8 the dikes/flows run turns lacy again: the grid now resolves many small craters, and each one is a closed low where flows pond.
- The lighter magma makes the lace. At the surface, small patches are 0–13% high-Ti (3100 kg/m³) lava, against 7–19% in large patches; high-Ti is 26% of the volume. The denser magma erupts almost only over the mantle plugs of large basins (the head map above).

Lava cover follows the region where the magma level stands above the ground. With dike-sized batches, lava spreads over all of that region rather than filling its deepest part. On the Moon's pre-lava surface, that region is the whole thin-crust side for 3000 kg/m³ magma, and almost nothing for 3100 kg/m³. The Moon's maria lie in the lowest ground (most below −0.5 km), which suggests its effective level was only just above the basin floors. Here the level comes from assumed densities and a fixed source depth, and the erupted volume is forced to be placed. Nothing ties the level to the topography or limits the volume.

The missing physics: magma density computed from the lava's composition at source pressure and temperature (instead of two assumed values); source depth and melt supply from thermal evolution; and erupted volume as an output limited by where dikes can erupt, not a forced input. These matter for any volcanic body. Tuning the densities until the picture looks right would hide the gap rather than fix it.

**With magma density computed from composition, the hydrostatic level no longer selects where lava erupts.** The same three seeds at level 7, with `magma_density_model = "melt"`:

| Vents / emplacement | Positive head, low-Ti | Positive head, high-Ti | Lava cover | Mean thickness | Patches | Largest 5 hold | Small patches |
|---|---|---|---|---|---|---|---|
| cells / lakes | 97–100% | 76–88% | 19–20% | 1.3–1.4 km | 232–278 | 20–28% | 12–15% |
| dikes / flows | 97–100% | 76–88% | 55–58% | 0.45–0.48 km | 387–607 | 85–91% | 6–8% |

- "Positive head" is the share of the pre-lava surface where the computed level stands above the ground. For comparison, fixed densities give 75–82% (3000 kg/m³) and 0–46% (3100 kg/m³) on the same surfaces.
- The arithmetic is simple. Magma at about 2950 kg/m³ gains roughly 6.5 km of head over 50 km of 3330 kg/m³ mantle below the Moho, and loses about 5 km over 40 km of 2550 kg/m³ crust. With a 100 km source, eruption is possible wherever the crust is thinner than about 50 km. These runs have 21–54 km of uniform-density crust and no active dichotomy, so that is nearly everywhere.
- So lava placement is set by the vent distribution and the volume. With dike-sized flows the lava spreads over more than half the body. That is not implausible for a body whose mantle melts everywhere (smooth plains cover about a quarter of Mercury and most of Venus), but it shows that nothing here concentrates volcanism.
- The connected-column head is the wrong discriminator. The sources already say so: Wieczorek et al. (2001) conclude that buoyancy, not hydrostatic head, controls where mare basalt erupts; Wilson & Head (2017) have detached batches that stall near the base of the crust unless overpressured. What is missing is a penetration criterion for a finite batch: whether a dike of given volume and overpressure, in a crust of given density structure, reaches the surface. Raising the melt temperature, removing overpressure or changing densities to restore the discrimination would be tuning, not physics.
- The defaults stay `fixed` / `cells` / `lakes` until the penetration criterion exists.

**Mare thickness is not clearly wrong; mare area is too small (lakes).** Compared like for like, basin-centre fill (0–5.7 km) is within the 3–6 km estimated for mascon basins. The mean over maria (~2 km) is 2–3× one GRAIL-era estimate (0.74 km, Gong et al. 2016, as cited) but consistent with another's lower bound of 1.5 km (Evans et al. 2016). An earlier version of this document called maria "too concentrated" from the first estimate alone. What is clearly off is area: maria cover 13% rather than 16–17% at 10⁷ km³, which Evans et al. put near the low end of the volume. Lava-load subsidence sharpened this, through the room it makes (without flexure: 17.5% and 1.5 km; the magma-level option above barely matters), so the model fills basins more and spreads lava less than the Moon. The thin, broad flows of Procellarum (~0.4 km) are missing, which points to the missing KREEP terrane and to lava modelled as level lakes rather than flows with finite run-out. The largest cell values (10–14 km) sit in the giant basin whose crust was removed (above). The upper tail also changes with resolution (95th percentile 5.6–5.7 km at levels 7–8, 7.4 km at 9).

**Earlier claim corrected.** The previous version of this document called basins "too deep" from extrapolating Pike's fit and the maximum mare fill (7.7–8.6 km) "too thick". The first is not clear: Orientale is ~8 km deep, as Pike's extrapolation gives. The second compared a single cell with basin-scale estimates. Both were replaced by the like-for-like comparisons above.

**Mare soils: addressed by sub-grid lateral mixing (above).** Before it, mare cells kept the basalt's FeO (18–23 wt%) and many exceeded the Lucey calibration. Now the median is 15.6 wt%, within Apollo mare soils' 15–18. The result depends on `surface_layer_m` (above).

**What still looks wrong next to a full-Moon photograph** (compare the modelled reflectance without relief, not elevation shading):

- **Highlands are bright.** At level 8 the renewed area is 4.6% within 100 Myr, 16% within 316 Myr and 66% within 1 Gyr (exposure-bin edges at 1 Myr·10^(k/4)). Highland reflectance rose from 0.17 to a median of 0.20 (95th percentile 0.24). The renewal is spread over many craters: 46 of ≥ 30 km are younger than 1 Gyr. Ray contrast barely changes it (median 0.198 → 0.194 for σ 0.5 → 2). This is a measured open gap with no established cause. Candidates are the churned volume at range (ejecta volume and Oberbeck's μ), renewal per volume (above), and the maturation curve (τ = 670 Myr from two craters).
- **Mare contacts are sharper in albedo than in the photograph (the column is now the single store).** The column is now the only record of composition: the surface layer is its top `surface_layer_m`, and rays, sideways sub-grid transport (with a volume-weighted landing kernel), crater floors and blankets all deposit into it. Measured at level 7 (seed 3, 16 layers):
  - mare soils are *not* too pure. The earlier comparison with Apollo soils was not like for like. The default low-Ti basalt is 22.9 wt% FeO, and the median mare soil (18.3 wt%) implies ~26% non-mare material. Highland material in mare cells is 0.20 at 15–31 km from a contact, *more* than Huang et al. (2017) report from Clementine (< 10% at 20 km).
  - the 25–75% albedo width across a contact is 0.7 px (true lava mask) against 4.5 px in the photograph. The photograph's own blur does not explain it: its limb is as sharp as the render's (10–90% width 1.05 vs 1.09 px at 232 px).
  - **Candidate: cells partly flooded at the shoreline.** Each cell is all lava or none. Shoreline slopes are ~1.7% and sub-cell relief is ≥ 334 m (the engine's own level-8 terrain inside level-7 cells). With Rosenburg et al. (2011, LOLA: Hurst exponent 0.95 in the highlands up to ~1 km) extrapolated to 15 km, sub-cell relief is 0.3–1 km, so the expected 25–75% width is ~1.7–5 px. At level 8 the measured width rises only to 1.0–1.1 px. Not built yet (work paused for Earth-like terrain).
  - The Lucey relation clamps FeO at 19.8 wt%. About 5,900 mare cells at level 7 render at that value, which hides variation inside the darkest maria but not the contact shape.
  - Distal ejecta (beyond the continuous blanket) adds ~10% of the dug volume that no cavity supplies, because the (r/R)⁻³ profile is normalised inside the blanket. It is reported separately (`distal_m3` in `ejecta_budget`) and not yet conserved.
- **Mare outlines: measured against the real Moon.** First measured before the layered column, when outline roughness, fragmentation and edge width were not worse than real; the edge is now sharper (above). Measured on a level-7 run against a full-Moon photograph (G. H. Revera, 2010, CC BY-SA 3.0) at the same scale (232 px across, ~15 km/px, the central 0.85 of the disc, brightness flattened by a fitted quadratic, specks under 4 px removed from both). The photograph's processing (gamma, stretch) and exact phase angle are unknown, and the model is rendered at full phase with no shading, so ratios between the two are indicative.
  - The outlines are lake shorelines: 97.7% of boundary edges have higher ground outside, so they follow topographic contours at the lake level. Leaky crater rims are ruled out: boundary cells lie near pre-mare crater rims no more often than random cells (44% vs 42% for craters 3–6 cells across, 30% vs 30% for 6–12).
  - Roughness: boundary length raw / after 2-px smoothing is 1.43 for the model against 1.72–1.90 for the photograph (mare thresholds 0.60–0.70), so by this measure the model is smoother. Isolated maria of 100–3000 px have perimeter / equal-area disc 1.0–2.1 (median 1.57, n = 7) against 1.6–2.0 for the photograph, where only 1–2 maria are isolated at this size. The model's mare fraction in the compared region is 0.20 against 0.43–0.53 for the photograph (the near side is mare-rich; this seed's maria are elsewhere too). A synthetic disc gives 0.98 with this measure.
  - Satellite patches: 12 within two radii of the model's largest mare (6% of its area) against 21–24 around the real near-side complex (3–7%).
  - Edge width: albedo against signed distance from the contact, normalised between the mare and highland medians, had a 10–90% width of 9.8 px in the model against 9.3 px in the photograph (25–75%: 4.2 vs 4.5 px). With the layered column (default) it is 8.3 / 0.9 px with the same threshold mask, and 5.4 / 0.8 px with the true lava mask (which agrees with the threshold mask on 97% of the disc).
  - The scratch renderer adds stair-steps at ~3 px per cell but does not cause the shapes (they persist at 1 px per cell and with interpolation).
  - **Measured differences.**
    - Highland/mare contrast is 1.26 in the model against 2.10 in the photograph (1.58 with the layered column).
    - Pixel-scale texture (high-pass standard deviation / mean) is 0.024 in model maria and 0.012 in model highlands, against 0.093 and 0.083 in the photograph. Tonal spread (5th–95th percentile / mean) is 0.22 and 0.13 against 0.41 and 0.49.
    - By scale (difference of Gaussians σ–2σ inside the highlands), the model is low at every scale: 0.006/0.007/0.008/0.010/0.014 against 0.033/0.032/0.028/0.034/0.030 for σ = 1/2/4/8/16 px. Removing the brightest 2% of real pixels (fresh craters, ray cores) lowers the real values by only ~10%. With the layered column: 0.008/0.007/0.007/0.009/0.014. Correcting the highland composition did not add texture.
    - In the model, highland reflectance variance comes mostly from exposure age (OMAT), then FeO, and neighbouring cells differ by only ~1.4%.
    - Whether the missing texture and contrast are why the outlines *look* cut out is not tested.
- A ~2000 km far-side basin is flooded as a perfectly round dark disc. In this seed it formed 3.71 Gyr ago; a basin that large and that young is expected ~0.1 times per Moon from the production function and chronology, so it is an unusual draw. That it floods at all comes from its stripped crust (above) and the missing KREEP terrane; South Pole–Aitken is mostly unflooded. Crust inflow and relaxation do not change it: at 3.71 Gyr the lithosphere was ~49 km thick in any defensible history, and cold-target hydrocodes leave such centres stripped.
- Highland reflectance is nearly uniform (5–95%: 0.166–0.19; with the layered column 0.187–0.247 at level 7). Basin ejecta now varies with depth of origin, but highland texture at 15–250 km is still 2–5× below the photograph (above).

**Terrain diversity: what real airless bodies show that this model cannot.** Compared side by side with full-disc images of the Moon, Mercury and Dione (Saturn's moon), the model's surfaces are much simpler. Each item is general physics that is missing, not a lunar detail:

- **Rays:** rays are now ~10 prominent streaks fixed in azimuth with clumps on top, ending where secondaries stop renewing; their measured lengths and counts fall within the lunar scatter (above). Still missing: secondary craters as topography (chains, clusters, herringbone), oblique-impact asymmetry (forbidden zones, butterfly patterns), and impact-site topography setting each crater's ray count. Ray albedo is lunar-calibrated.
- **Albedo variety:** the highlands are now two crust layers plus mantle, sorted by depth of origin in ejecta, but texture is still 2–5× low at every scale measured. Real surfaces vary at every scale: basin ejecta from different depths and compositions, Mercury's low-reflectance material, bright crater floors and halos, dark-halo craters, and exogenic leading/trailing hemisphere patterns on icy moons (Dione).
- **Contacts:** compositional gradients across contacts are now within reach of Huang et al. (2017) at the cell scale (with somewhat more exotic material), but albedo edges are sharper than in the photograph (the open problem on mare contacts).
- **Tectonic landforms on one-plate bodies:** there are none. No lobate scarps from global contraction (Mercury), no wrinkle ridges on loaded plains (maria, Mercury's smooth plains), and no graben, troughs or chasmata from extension (Dione's wispy terrain, lunar rilles).
- **Crater degradation states:** craters do not range from crisp and fresh to subdued and buried. No secondary-crater chains or clusters, and no basin sculpture (radial grooves).
- **Plains variety:** no intercrater plains, and flood plains have one flat tone, with no flow-unit boundaries or tonal differences between units.
- **Sub-grid texture:** at 8–17 km cells, relief below the grid is absent. Real images show texture down to the pixel.

**Optics assumptions:** the exponential maturation, the mature background OMAT of 0.12, the ray count and contrasts, and the renewal-by-secondaries rule (largest secondary as representative) are assumptions or observed inputs with the anchors given above. Reflectance is lunar-calibrated only.

**Lava is not in the element budget.** It adds to `crust_thickness_resurfaced` but is not taken from the mantle, and the budget stage still uses the tectonic crust.

**Retention is decided at the crater centre.** A crater straddling a surface-age boundary can be kept at one grid level and dropped at another.

**Surface-history performance.** Craters run in time order on one thread. Inside each crater, distal ejecta (the ray table and the per-cell updates) runs in parallel and gives the same result for any thread count. Distal ejecta now dominates the cost. A crater's secondaries renew at least 5% of a cell over hundreds of kilometres, so every crater of tens of km touches a large part of the globe. Whole `planet generate --preset airless-moon` runs on a 12-thread laptop:

| Level | Cells | Craters | Distal cells visited | Run time |
|---|---|---|---|---|
| 6 | 41k | 839 | 25M | ~20 s (4.6 s without distal ejecta) |
| 7 | 163k | 5,033 | 238M | ~82 s |
| 8 | 655k | 17,741 | 1.26G | ~330–390 s |

Sub-grid lateral mixing (58 epochs at level 6–7) adds ~4 s at level 6 and ~4.5 s at level 7 (75 s against 70.5 s without); at level 8 the whole run took 358 s, within the run-to-run spread above.

Raising `ray_min_renewal` from 0.05 to 0.1 saves 22% at level 7 and shifts reflectance by −0.0015 on average, −0.01 at the 1st percentile. A statistical treatment of the far fringe, where each crater renews only a few per cent of each cell, is the way to cut the cost further.

**Memory.** A level-9 Earth run peaks at ~2.5 GB RSS and a level-9 Moon at ~3.5 GB (the flexure caches one interpolation stencil per cell, ~0.1 GB): there are many more fields than in milestone 1, and composition fields are dense slot arrays.

**Plate cooling on non-mobile bodies.** The info record reports `plate_cooling: true` even where it only gives a uniform offset.

**The renderer colours below-datum areas as water** even on bodies without an ocean.

## Validation (tests)

- **Unit tests (109):**
  - Differentiation reproduces its sources.
  - Heat constants match Ruedas.
  - The plate model reproduces GDH1.
  - Flexural scale.
  - Regime presets and non-preset bodies.
  - Sea-level bisection.
  - Distance transforms against brute force.
  - Surface history:
    - production function anchors and continuity;
    - chronology inversion;
    - Pike depth ratio; transient diameter smaller and increasing;
    - basin depth fit (5.66 km at 900 km), continuous at the class transitions; classes in order; Orientale-sized rings at 0.354, 0.5, 0.707; every profile meets the rim and has its floor deepest;
    - elastic thickness table interpolation;
    - relaxation: the fraction ramps between the Te thresholds; a radial basin keeps its crust volume to 1e-12, its central contrast shrinks by the fraction, the annulus sinks by Airy, the mascon is reduced but not removed, and nothing changes at fraction 0;
    - Kamata's ratio takes the thinnest ring over the crust at 2–3 radii;
    - crust inflow: the cap ramps with Te; an SPA-sized basin stripped to the mantle on 40 km crust gets the 25 km cap from its collapse zone, crust volume conserved to 1e-12, nothing outside the rim changes, and a cold target gets nothing;
    - crater counts against N(≥D) within 4σ;
    - per-crater volume closure;
    - the ray field carries the continuous deposit on azimuthal average (over seeds, and exactly per tabulated row), keeps prominent rays at one azimuth from 3 to 30 radii, has ~10 rays on average for `ray_count` 10, and is averaged away by cells much wider than both scales; renewal depth by secondaries;
    - magma level uniform under Airy isostasy and higher over a mantle plug;
    - lava volume conserved, lakes level, cap respected;
    - disc smoothing for dikes keeps constants, nearly keeps a degree-1 field, and averages a 20 km hole mostly away while roughly keeping its integral;
    - the oxides recovered from the mare basalt materials match the bulk analyses they were normed from;
    - the melt equation of state meets the lunar glass sink/float points and brackets (above);
    - the compressible column height matches P/(ρg) for constant density and the exact logarithm for linear compressibility, its inverse round-trips, and with constant density the level equals the closed-form hydrostatic level;
    - flow units: on flat ground a unit covers V/D around its vent; on a slope it runs downhill (reach along the slope > 2× across), never climbs or rises above its vent's surface, ponds deeper than one sheet in a bowl with volume conserved, and respects the magma-level cap;
    - weighted vent draws; exposure bin labels round-trip.
    - stratigraphic column: volume per end-member kept through merges, digging depths and the substrate, merging the most alike neighbours, ranges and bottom removal, thinning, splitting and overturn, independent parallel cells;
    - ejecta provenance: integrated over F every depth is ejected once (to 0.004 per bin), and deep material lands near the rim;
    - depth supply: the sub-grid cavities dig (π/2)·r²·d per crater below the surface layer, less with depth, and bring up mostly shallow material;
    - lateral mixing: the small-crater kernel lands each crater's ejecta volume in its blanket (to 1e-3) and has a long-jump tail; the compound-Poisson mixture keeps mass and the mean total squared jump length, and reduces to the first-order expansion for small rates; the smoothing cascade keeps constants and positivity, keeps a point's mass within 2% and gives the heat kernel's mean chord² on the sphere within 8% on the fine grid and one and two levels coarser; the whole mixture matches a Monte Carlo of the jump walk across a hemisphere step within 0.03.
  - Space weathering: the Lucey inversion round-trips; maria darker than highlands; high-Ti bluer; beyond-calibration FeO is clamped and flagged.
  - Surface gradient of a linear field; hillshade (flat = 1, sun-facing > 1, self-shadowed = 0).
  - Nested `stage_params` merge keeps sibling keys.
  - Kelvin function kei against direct integration of K₀(x·e^{iπ/4}), including the asymptotic branch and ∫x·kei = −1.
  - Plate flexure: a 300 km lava disc is compensated to 2%, its centre deflection matches the analytic disc solution to 5%, and a bulge forms; no plate gives Airy.
- **Preset tests:** the Earth, Mars and Moon ranges above, including bimodality, no budget deficits, maria on thin crust, lava placed ≤ requested, exposure never older than the surface, R750 of maria (0.07–0.14) below 0.8× highlands (0.13–0.25), basins ≥ 500 km multi-ringed, Kamata crust ratio (mare included) < 0.45 for every 500–1200 km basin (GRAIL 0.07–0.44 for basins younger than pre-Nectarian 4), lava subsidence positive and below the lava volume, cratering bias toward older terrain, the column budget closing per end-member to 10⁻⁶ of the column, and ejecta laid down per end-member matching what the cavities held to 0.005 in share. A second Moon run with relaxation on and an early 12 km lithosphere checks that only basins older than 4.1 Gyr relax or get a crustal cap, that their crust ratio rises, that the default run gets no cap, and that the crater record is unchanged. A third set checks the options: by default there is no enriched terrane; set to 16.56% its measured area is within 0.02; with productivity 10 the lava share inside it rises by more than 0.2; and flows place the same volume as lakes over more ground. With dike vents the whole volume is placed in batches no larger than a dike's.
- **Resolution:** at levels 5 vs 6,
  - the crater catalogue is a subset;
  - Earth's land fraction agrees within 0.05;
  - the plate count is equal;
  - regime and core mass fraction are equal.
- **All bodies:**
  - element conservation to ~1e-12;
  - bit-identical output across thread counts;
  - golden checksums;
  - a config written by `planet config` regenerates the preset bit-for-bit (checked by hand).
- **Not tested yet:**
  - that flooded basins are flat (later craters overprint them, so a test needs the catalogue);
  - mare area against volume and source depth (swept by hand, see §6);
  - ridge-crest depth as a separate check;
  - ocean crust age ≤ cap.

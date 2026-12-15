# Planetary simulation engine guide

The goal is a general-purpose engine that simulates whole planets: their shape, terrain, rocks, minerals and elements, and later tectonics, erosion, climate, the subsurface and weather. Many different consumers will build on it, including games, RL environments, robotics simulators, education tools and command-line use. The design is in [docs/approach.md](approach.md).

**Status: milestone 2 (planet formation, tectonics, surface history) and a first part of milestone 3 (plate history, landscape evolution) are implemented; milestone 3 is not finished (see docs/milestone3.md, open problems); milestone 1 (foundation) is done.** A planet goes from bulk composition through core formation, a tectonic regime, a plate history (or a one-plate crust), isostatic topography, lithology and a surface history (impacts and flood lava, in time order) to river and marine landscape evolution, space weathering, an ocean and an element budget. Earth-like planets have cratons and continents that break along old sutures, mountain belts, drainage networks and shelves, but too much land, land interiors about two thirds of Earth's, land too high and too rough, and there is no climate yet. See [What is and isn't ready](#what-is-and-isnt-ready), [docs/milestone2.md](milestone2.md) and [docs/milestone3.md](milestone3.md).

This guide preserves the development notes and historical measurements. The [repository README](../README.md) gives the snapshot status and the verified quickstart.

## README captures

Generate the Earth-like showcase world, then export its orthographic globe and shaded relief map. Run from the simulator repository root.

```sh
cargo build --locked -p planet-cli
target/debug/planet generate --preset earth-like --seed 31 --level 7 \
  --out target/showcase/earthlike --overwrite
target/debug/planet export target/showcase/earthlike --field elevation --projection globe \
  --lat 25 --lon -40 --colormap terrain --width 1024 --out target/showcase/earthlike-globe.png
target/debug/planet export target/showcase/earthlike --field elevation --relief elevation \
  --colormap terrain --width 1400 --out target/showcase/earthlike-elevation.png
```

The Moon image renders the saved level-8, seed-3 world from the [layered crater and surface-composition experiments](milestone2.md#6-surface-history). It combines the simulated 750 nm reflectance field with shaded elevation at 1.8× vertical exaggeration.

To render a comparable view with the current snapshot, generate the same preset, seed, and grid level. The pictured world came from an earlier experiment, so regenerating it with the final source can change the surface.

```sh
target/debug/planet generate --preset airless-moon --seed 3 --level 8 \
  --out target/showcase/moon --overwrite
target/debug/planet export target/showcase/moon --field reflectance_750nm --projection globe \
  --lat -8 --lon -14 --colormap gray --range 0.005,0.295 --relief elevation \
  --sun-azimuth 310 --sun-altitude 37 --exaggeration 1.8 \
  --width 1400 --out target/showcase/airless-moon.png
```

## Quick start

Use a recent Rust toolchain. The snapshot quickstart ran on Rust 1.98. Python bindings also need [uv](https://docs.astral.sh/uv/) or any Python ≥ 3.10 with `maturin`.

```bash
cargo build --release
```

```bash
target/release/planet presets
```

```bash
target/release/planet generate --preset earth-like --out worlds/earth --overwrite
```

```bash
target/release/planet info worlds/earth
```

```bash
target/release/planet export worlds/earth --field elevation --colormap terrain --out out/elevation.png
```

```bash
target/release/planet export worlds/earth --field elevation --projection globe --lat 25 --lon -40 --colormap terrain --out out/globe.png
```

```bash
target/release/planet export worlds/earth --field surface_minerals --element Fe --out out/iron.png
```

```bash
target/release/planet generate --preset airless-moon --out worlds/moon --overwrite
```

Planet-wide values (core mass fraction, element budgets, the plate table, the crater catalogue, diagnostics) are fields too: `planet info` lists them, and Python returns them as numbers, dicts and tables.

Other commands:

- `planet config <preset> --out my_planet.toml` writes an editable config that includes the full pipeline. For an example, see [configs/earth_like.toml](../configs/earth_like.toml).
- `planet generate --config my_planet.toml --out ... [--level N] [--seed S] [--reuse]` generates from a config. `--reuse` loads unchanged stages from the existing world instead of recomputing them.
- `planet export ... --gray16` writes a 16-bit grayscale heightmap, with the value range in a `.json` sidecar.
- `planet grid-stats --level N`, `planet processes`, `planet materials list|show <id>|validate <dir>`.
- `planet validate WORLD [--reference earth] [--json OUT]` measures a saved world (hypsometry, relief and slope, coastline, landmasses, distance from the sea, ocean crust age, river concavity, sediment budget), compares it with Earth on the same grid (ETOPO 2022; levels 5–8), and exits non-zero if an invariant fails. See [docs/milestone3.md](milestone3.md#validation-planet-validate).
- `planet verify-determinism --preset earth-like --threads 1,4,12` checks that output is identical for different thread counts.

### Python

```bash
uv venv .venv
```

```bash
uv pip install --python .venv/bin/python maturin numpy zarr pytest
```

```bash
cd crates/planet-py && ../../.venv/bin/maturin develop --release --uv
```

```python
import planetsim as ps

cfg = ps.PlanetConfig.preset("mars-like")
cfg.seed = 7
world = ps.World.generate(cfg)                   # releases the GIL; deterministic
elev = world.field("elevation")                  # numpy float64 [cells]
lat, lon = world.lat_lon()                       # cell centres in degrees
iron = world.element_fraction("surface_minerals", "Fe")
ids, fractions, legend = world.composition("surface_minerals")
offsets, neighbors = world.neighbors()           # CSR adjacency
h = world.sample("elevation", [10.0], [20.0])    # interpolated at lat/lon
world.save("worlds/mars", overwrite=True)
world.export_image("elevation", "out/mars.png", colormap="terrain")
```

The tested setup is Python 3.15 with NumPy 2.5 and zarr 3.4. The build targets one specific Python version, not abi3.

## Coordinate and unit conventions

- **Frame:** planet-centred Cartesian on the unit sphere. +z is the north rotation axis, +x points through (lat 0°, lon 0°), and +y through (lat 0°, lon 90° E). Longitude runs from −180° to 180°.
- **Units:** coherent SI everywhere (m, kg, s, K). Grid areas are stored in steradians and lengths in radians on the unit sphere; multiply by R² or R to get physical values. Mass fractions are kg/kg.
- **Map images:** lon −180°…180° runs left to right and lat 90°…−90° top to bottom, sampled at pixel centres.

## World files

A world is a plain **Zarr v3** directory: chunks of 65,536 cells, compressed with `bytes` + `zstd`. Any Zarr v3 reader can open it without this library, and the test suite checks this with zarr-python. The world contains:

- the grid geometry and connectivity;
- every field;
- a manifest (`zarr.json` → `attributes.planet_engine`) holding:
  - the full planet config;
  - the stage records, each with process versions, parameter and input hashes, timings and conservation checks;
  - per-field checksums;
- the exact material database used (`materials/*.toml`).

Worlds are therefore self-contained and reproducible. Saving is atomic, and `--overwrite` refuses to replace any directory that is not a world. The full layout is documented in [store.rs](../crates/planet-core/src/store.rs).

## Layout

| Path | What |
|---|---|
| [crates/planet-core](../crates/planet-core) | The engine library. |
| `…/src/grid` | `SphereGrid` trait, geodesic icosahedral grid (Voronoi cells, CSR adjacency, point location, interpolation), transfer between grid levels. |
| `…/src/field.rs`, `units.rs` | Typed fields (scalar, tangent vector, categorical, sparse composition) and SI dimension checking. |
| `…/src/material` | Elements → minerals (parsed chemical formulas) → materials; the database is validated and content-hashed, and can be extended with TOML overlays. |
| `…/src/process.rs`, `pipeline.rs` | `Process` trait and registry; pipeline with dependency ordering, content-hash caching, output validation and conservation checks. |
| `…/src/processes` | Built-in processes. Default pipeline: differentiation, tectonic regime, tectonics, isostasy, crust lithology, surface history, space weathering, ocean, crust budget. Also conservative diffusion, and the milestone 1 placeholders (noise terrain, lithology by elevation), which are still registered but not used by default. |
| `…/src/composition.rs`, `physics.rs` | Reference bulk compositions and metal/silicate partitioning; physical constants and radiogenic heat. |
| `…/src/grid/ops.rs` | Distance transforms, connected regions, cells within a radius. |
| `…/src/store.rs`, `world.rs` | Zarr v3 storage; the `World` API. |
| `…/src/export.rs` | Map and globe rendering for inspection. |
| `…/data` | Built-in material database, reference compositions (with the script that derives them from the cited tables) and planet presets (TOML). |
| [crates/planet-cli](../crates/planet-cli) | The `planet` command. |
| [crates/planet-py](../crates/planet-py) | Python bindings (`planetsim`). |

## Tests

```bash
cargo test --workspace
```

```bash
.venv/bin/python -m pytest crates/planet-py/tests
```

The Rust tests cover:

- grid topology and geometry: Euler characteristic, 12 pentagons, Delaunay property, areas summing to 4π, nested levels, point location checked against brute force;
- material chemistry: formula masses and element fractions;
- config validation;
- pipeline ordering, caching, NaN detection and conservation;
- save/open round trips;
- bit-identical output across thread counts;
- pinned golden checksums in [tests/golden](../crates/planet-core/tests/golden);
- physics against sources: compositions, heat production, the GDH1 ocean-depth curve, regime choices, the Neukum crater production function, crater volume conservation, lava volume and hydrostatic level, the Lucey reflectance inversion;
- the presets against Earth, Mars and the Moon, and stability across grid levels ([tests/presets.rs](../crates/planet-core/tests/presets.rs)).

If output changes on purpose, regenerate the golden file with:

```bash
UPDATE_GOLDEN=1 cargo test -p planet-core --test world golden
```

## What is and isn't ready

**Ready (milestone 2), with the limits in [docs/milestone2.md](milestone2.md):**

- **Composition and interior:**
  - bulk composition from Earth, Mars or Moon reference data, or explicit;
  - core formation with per-element partitioning and an exact element budget;
  - radiogenic heat.
- **Tectonic regime** (mobile lid, stagnant lid, inactive, ice shell) from heat flow and water; it can be overridden.
- **Tectonics:**
  - a plate history (default for mobile lids): plates move for 500 Myr on a fixed-spacing internal grid, with rifts, subduction initiation, sutures, arcs, hotspot tracks, lower-crustal flow in thickened crust, and denudation to base level that builds shelves ([docs/milestone3.md](milestone3.md));
  - or a snapshot: plates, boundaries, continents, ocean crust ages, arcs, trenches, collisions, rifts, hotspots;
  - one-plate bodies with dichotomies and volcanic provinces.
- **Landscape evolution** (milestone 3, where liquid water is stable): stream-power erosion and deposition with depression routing, deltas and marine sediment transport, flexural rebound and tectonic uplift over the last 30 Myr; sediment volume is conserved exactly.
- **Topography:** isostasy with plate cooling (checked against GDH1) and flexure; sea level from a water inventory.
- **Lithology:** surface bedrock and whole-crust compositions; a crust/mantle element budget.
- **Surface history (impacts and lava, in time order):**
  - craters follow the Neukum production function and each surface's age;
  - each crater conserves volume; excavation thins the crust under basins;
  - protobasins, peak-ring and multi-ring basins, with sourced ring spacing and basin depths;
  - ejecta mixes with local ground (Oberbeck) and beyond 2 radii lands in ~10 prominent rays fixed in azimuth plus finer clumps (Kadono); rays end where their secondary craters stop renewing the surface;
  - flood lava erupts where a hydrostatic magma column reaches the surface (favouring thinned basins), then fills and spills; its weight bends the lithosphere (thin-plate flexure with a time-varying elastic thickness);
  - per-cell exposure-age distributions; crater and eruption catalogues.
- **Space weathering:** optical maturity and 415/750/950 nm reflectance from FeO, TiO₂ and exposure (Lucey 2000; lunar-calibrated, airless bodies only).
- **Shaded relief** for any exported image (`--relief elevation`).
- **Infrastructure:**
  - planet-wide value fields;
  - per-stage parameter overrides (`[stage_params.<stage>]`);
  - a 10–17× faster grid build.

**Ready (milestone 1):**

- **Geodesic grid** at levels 0–12. Level 8 is ~655k cells (~28 km spacing on Earth); level 9 is ~2.6M cells (~14 km).
- **Typed fields** with units, plus sparse mineral composition per cell.
- **Material database:**
  - 43 elements, 46 minerals and 18 rock/regolith/ice materials;
  - element fractions derived from chemical formulas;
  - user overlays without recompiling.
- **Pipeline:**
  - config-defined stages; deterministic seeds;
  - caching that reruns only changed stages and what depends on them;
  - automatic checks for NaN/invalid output and conservation of declared quantities.
- **Storage, CLI and Python:** Zarr v3 world storage; a CLI with map/globe/16-bit export; Python bindings returning NumPy arrays.
- **Determinism:** independent of thread count, enforced by tests.

**Not ready:**

- **No climate or weather; erosion is rivers, hillslopes and the sea.** Runoff is uniform; hillslope creep and landslides use one site's calibration and barely act on grids of tens of kilometres; there are no glaciers, coastal or wind processes, or lithology-dependent erodibility. Crater retention on Earth-like bodies is a 100 Myr stand-in for erosion. Climate, the subsurface, caves and weather are milestones 4–9.
- **Known calibration errors:**
  - Earth-like land fraction is too high: 0.32–0.36 over seeds 1–5 against 0.277, so the preset test `earth_hypsometry_reference` fails on seed 1 (0.357 against its 0.25–0.33 window). Continental crust has broad interiors (cratons; rifts follow weak belts), but land interiors are about two thirds of Earth's (share of land over 600 km from the sea 0.10–0.33, mean 0.24, against 0.36). The plate history makes ocean floor about twice as fast as Earth, and its fastest plates move 18–20 cm/yr typically. Land also has too much high ground (1.7–3.1× Earth's area above 3 km at the last level-8 measurement), is about 2× rougher than Earth cell to cell, and has too-gentle slopes and too-smooth coasts (see [docs/milestone3.md](milestone3.md#open-problems));
  - the plate history does not enforce its 70 km maximum crust thickness: Earth-like seed 24 yields an unusable world (17% of the planet above 3 km) that passes every invariant, and milder thickening excesses appear in other seeds (see [open problem 10](milestone3.md#open-problems));
  - Mars lacks a Tharsis-scale rise;
  - maria cover 13% of the surface rather than 16–17%; their ~2 km mean thickness sits between published GRAIL-era estimates (0.74 km; ≥1.5 km), and basin-centre fill matches;
  - basins over 1200 km keep little crust at the centre (South Pole–Aitken keeps ~40%); crust inflow during collapse is modelled but, like relaxation, needs a hot early lithosphere that the default history lacks;
  - highland composition is now close to real (each cell keeps a layered crust column, and crater ejecta is sorted by depth of origin): plagioclase 0.68–0.82 and Al₂O₃ 24–29 wt% across seeds. The column is the single record of composition, and everything that lands on a cell goes into it. Mare soils now hold ~26% non-mare material (somewhat more than remote sensing suggests near contacts), but mare contacts are sharper in albedo than in a full-Moon photo at the same scale (0.7 vs 4.5 px); cells partly flooded at the shoreline are the leading candidate, not yet built. Albedo texture is 2–5× too low at every scale from 15 to 250 km. Work on airless bodies is paused while Earth-like terrain is improved;
  - the crust holds no U or Th, because no accessory minerals are modelled.
- **Missing parts:**
  - no metamorphic rocks: gneiss and schist have no verified modal data yet;
  - no gravity scaling of crater sizes between bodies;
  - basin relaxation is an option, off by default: the sources place it before the modelled crater record, and its amount is an assumption; no oblique impacts or secondary chains;
  - the ray count is an observed lunar input (the engine does not resolve the impact site that seeds rays), ray contrasts and the maturation curve are labelled assumptions, and secondary craters are not yet topography; measured ray counts and lengths fall within the lunar scatter, but the highlands are brighter (fresher) than expected, cause not yet established;
  - next to real airless bodies (Moon, Mercury, Dione) the surfaces lack variety: no tectonic landforms on one-plate bodies (lobate scarps, wrinkle ridges, graben), no range of crater degradation, no secondary chains, highland albedo texture 2–5× too low, single-tone lava plains (see "Terrain diversity" in [docs/milestone2.md](milestone2.md#open-problems));
  - flood lava's look depends mostly on an assumed magma density and an unsourced batch size: with dike-sized batches it lace-fills small craters or spreads over the whole thin-crust side. An enriched (KREEP-like) terrane, finite-volume flows, dike vents and magma density computed from the lava's composition (validated against lunar glass sink/float experiments) exist as options. With the computed density the hydrostatic head is positive almost everywhere, so it no longer selects eruption sites: a dike penetration criterion and thermal evolution are missing. Eruption timing and elastic thickness are prescribed lunar tables (the rate table puts half the lava after 3.0 Ga, which is wrong), so the Moon's near/far mare contrast and age pattern are not reproduced. See the gap list in [docs/milestone2.md](milestone2.md#open-problems).
- **Performance:**
  - the surface-history stage is mostly serial (Moon: ~20 s at level 8, ~68 s at level 9);
  - Earth-like takes ~110 s at level 8, ~60 s of it in the mostly serial landscape stage;
  - a level-9 run peaks at ~2.5–3.5 GB RSS.
- **Regional and local detail.** The core simulation runs on a global grid. The experimental `planet-world` crate reconstructs elevation and land/water coverage at a query point and footprint. The [convergence notes](record_convergence.md) describe artifacts on current records.
- **Not built:** the C ABI crate, the viewer app, a cube-sphere grid, and GPU execution.
- **Cross-platform bit-exactness is designed for but unverified.** All transcendental math goes through `libm` and the reductions are fixed-order, but output has only been compared on one machine (macOS arm64). CI on Linux and x86-64 should check it against the golden file.
- **Some values need review before scientific use:**
  - material property values (densities, hardness, modal mineralogy) are representative textbook-level values; the rocks added in milestone 2 cite their sources;
  - the ocean-cooling diffusivity uses a heat capacity I have not verified against the GDH1 paper.
- **No license** has been chosen yet; see [docs/approach.md](approach.md) §17.

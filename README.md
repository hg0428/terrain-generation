# Planetary simulation engine

The goal is a general-purpose engine that simulates whole planets: their shape, terrain, rocks, minerals and elements, and later tectonics, erosion, climate, the subsurface and weather. Many different consumers will build on it, including games, RL environments, robotics simulators, education tools and command-line use. The design is in [docs/approach.md](docs/approach.md).

**Status: milestone 1 (foundation) is done.** The infrastructure works: grid, fields, materials, pipeline, storage, CLI and Python bindings. The terrain it produces is a **placeholder**: fractal noise plus rock types assigned from elevation. No physical process (tectonics, erosion, climate) exists yet; those start in milestone 2. See [What is and isn't ready](#what-is-and-isnt-ready).

## Quick start

You need Rust 1.85 or newer. Python bindings also need [uv](https://docs.astral.sh/uv/) or any Python ≥ 3.10 with `maturin`.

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

Other commands:

- `planet config <preset> --out my_planet.toml` writes an editable config that includes the full pipeline. For an example, see [configs/earth_like.toml](configs/earth_like.toml).
- `planet generate --config my_planet.toml --out ... [--level N] [--seed S] [--reuse]` generates from a config. `--reuse` loads unchanged stages from the existing world instead of recomputing them.
- `planet export ... --gray16` writes a 16-bit grayscale heightmap, with the value range in a `.json` sidecar.
- `planet grid-stats --level N`, `planet processes`, `planet materials list|show <id>|validate <dir>`.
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

Worlds are therefore self-contained and reproducible. Saving is atomic, and `--overwrite` refuses to replace any directory that is not a world. The full layout is documented in [store.rs](crates/planet-core/src/store.rs).

## Layout

| Path | What |
|---|---|
| [crates/planet-core](crates/planet-core) | The engine library. |
| `…/src/grid` | `SphereGrid` trait, geodesic icosahedral grid (Voronoi cells, CSR adjacency, point location, interpolation), transfer between grid levels. |
| `…/src/field.rs`, `units.rs` | Typed fields (scalar, tangent vector, categorical, sparse composition) and SI dimension checking. |
| `…/src/material` | Elements → minerals (parsed chemical formulas) → materials; the database is validated and content-hashed, and can be extended with TOML overlays. |
| `…/src/process.rs`, `pipeline.rs` | `Process` trait and registry; pipeline with dependency ordering, content-hash caching, output validation and conservation checks. |
| `…/src/processes` | Built-in processes: conservative diffusion (real), plus noise terrain and lithology (both placeholders). |
| `…/src/store.rs`, `world.rs` | Zarr v3 storage; the `World` API. |
| `…/src/export.rs` | Map and globe rendering for inspection. |
| `…/data` | Built-in material database and planet presets (TOML). |
| [crates/planet-cli](crates/planet-cli) | The `planet` command. |
| [crates/planet-py](crates/planet-py) | Python bindings (`planetsim`). |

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
- pinned golden checksums in [tests/golden](crates/planet-core/tests/golden).

If output changes on purpose, regenerate the golden file with:

```bash
UPDATE_GOLDEN=1 cargo test -p planet-core --test world golden
```

## What is and isn't ready

**Ready (milestone 1):**

- **Geodesic grid** at levels 0–12. Level 8 is ~655k cells (~28 km spacing on Earth); level 9 is ~2.6M cells (~14 km).
- **Typed fields** with units, plus sparse mineral composition per cell.
- **Material database:**
  - 43 elements, 36 minerals and 12 rock/regolith/ice materials;
  - element fractions derived from chemical formulas;
  - user overlays without recompiling.
- **Pipeline:**
  - config-defined stages; deterministic seeds;
  - caching that reruns only changed stages and what depends on them;
  - automatic checks for NaN/invalid output and conservation of declared quantities.
- **Storage, CLI and Python:** Zarr v3 world storage; a CLI with map/globe/16-bit export; Python bindings returning NumPy arrays.
- **Determinism:** independent of thread count, enforced by tests.

**Not ready:**

- **No physical terrain yet.** `core.test_noise` and `core.test_lithology` are placeholders kept so the pipeline has something to run. Tectonics, erosion, climate, the subsurface, caves and weather are milestones 2–9.
- **Regional and local detail.** There is no regional refinement and no `WorldQuery` region API yet: the only resolution is the global grid.
- **Not built:** the C ABI crate, the viewer app, a cube-sphere grid, and GPU execution.
- **Grid build performance and memory.** The grid is built single-threaded: level 9 takes ~4.5 s and the whole level-9 run peaks at ~1.65 GB RSS. Level 10 or higher needs optimization before it is practical.
- **Cross-platform bit-exactness is designed for but unverified.** All transcendental math goes through `libm` and the reductions are fixed-order, but output has only been compared on one machine (macOS arm64). CI on Linux and x86-64 should check it against the golden file.
- **Material property values** (densities, hardness, modal mineralogy of rocks) are representative textbook-level values. Review them before any scientific use.
- **No license** has been chosen yet; see [docs/approach.md](docs/approach.md) §17.

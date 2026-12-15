# Terrain Generation

An experimental Rust engine that generates whole rocky planets from a seed. It produces elevation, rock and mineral composition, and records of processes such as tectonics, erosion, impacts, and volcanism. The `planet` CLI generates and inspects worlds, exports maps and globes, and runs validation. The `planetsim` Python bindings expose world fields as NumPy arrays.

**Unfinished and discontinued.** This repository preserves the last research snapshot.

| Earth-like elevation | Airless Moon reflectance |
| --- | --- |
| ![Globe showing continental shelves and mountain belts](docs/images/earthlike-globe.png) | ![Shaded globe showing overlapping craters and dark volcanic plains on a simulated moon](docs/images/airless-moon.png) |
| Earth-like preset, seed 31, grid level 7. [Full relief map](docs/images/earthlike-elevation.png) | Airless Moon, seed 3, grid level 8. Simulated 750 nm reflectance and shaded crater relief. |

[Reproduce the images](docs/engine-guide.md#readme-captures)

## Quickstart

From the repository root, with a recent Rust toolchain:

```sh
cargo build --locked -p planet-cli
target/debug/planet generate --preset small-test --level 5 --seed 1 \
  --out target/demo/world --overwrite
target/debug/planet info target/demo/world
target/debug/planet export target/demo/world --field elevation --colormap terrain \
  --width 1024 --out target/demo/elevation.png
```

The world is a Zarr v3 directory. Try `planet presets` for Earth-like, Mars-like, and airless Moon presets. The [engine guide](docs/engine-guide.md) includes the Python setup, world format, and additional commands.

## What the prototype covers

- **Planet generation.** A geodesic sphere grid holds typed fields while a seeded pipeline models core and crust formation, tectonic history, isostasy, landscape evolution, impacts, and surface composition. Stage records capture inputs, timings, and conservation checks.
- **World queries.** The experimental [`planet-world`](crates/planet-world) crate queries elevation and land/water coverage at a point and footprint. Current simulation records can show ringing when reconstructed across scales. [World design](docs/world_at_every_scale.md) · [Convergence measurements](docs/record_convergence.md)
- **Limits.** Earth-like runs can produce too much land and excessive relief. Climate, weather, and volumetric geology remained unfinished. The milestone notes give the measurements, model assumptions, and open problems. [Planet formation and surface history](docs/milestone2.md) · [Plate history and landscape evolution](docs/milestone3.md)

## Verification

The quickstart generated, reopened, and exported the small test world on macOS arm64 with Rust 1.98. The showcase Earth-like world passed the invariants checked by `planet validate --reference earth`. The Rust suite reported 185 passing, two failing, and eight ignored tests. `earth_hypsometry_reference` fails on excess land coverage for the default Earth-like seed. `coarse_equals_mean_of_fine` fails a consistency check between query footprints. All 14 Python tests passed on CPython 3.15.

## Companion renderer

The [Terrain Renderer](https://github.com/hg0428/terrain-renderer) is a separate Rust workspace. Export elevation with `planet export WORLD --field elevation --gray16 --out elevation.png`. The renderer's terrain cooker reads that 16-bit PNG and the adjacent JSON sidecar to build streamed terrain tiles. [Terrain cooker](https://github.com/hg0428/terrain-renderer/tree/main/crates/terrain)

## Development credits

The planetary simulation work was done by **Claude Opus 5.5**.

## License

Original project material is available under your choice of the [MIT License](LICENSE-MIT) or the [Apache License, Version 2.0](LICENSE-APACHE).

# One world at every scale: design

Status: **draft 1, 2026-12-13. Nothing in this document is built.** It is for review. §11.2 (geometry ownership) is decided; the other decisions in §11 are open, and §11.1 blocks the rest.

**What this replaces in [approach.md](approach.md):**
- **§2, the global/regional/local level table.** There are no discrete levels in what consumers see; one continuous scale replaces them (§5).
- **§3.1, `sample_fields(region, level, …)`.** It becomes a query with a footprint in metres (§5.1).
- **§13, milestone 6 ("regional refinement: processes re-run on regions").** Detail is a function of the planet record and fixed lattices (§5); processes are not re-run per region.
- **§15, "biology out of scope".** Habitat fields and vegetation aggregates are now engine outputs, because they set colour at every scale (§6.5). Species, individual plants and animals stay with the nature simulator.

Everything else in approach.md still stands (composition, materials, determinism, version pinning, validation), and §14's "cross-scale consistency is the central risk" becomes this document's subject.

## 1. Why

By the end of milestone 3 the engine was a fixed-resolution global simulator. Every process runs on one global grid, so:
- the cost grows with the whole planet (tectonics alone takes 65–105 s at level 6);
- nothing exists below the grid (cells are 28–110 km across);
- no region can be generated without the rest;
- realism is capped by the grid (the milestone-3 roughness diagnosis traced grid-scale relief to one-cell-wide valleys).

None of the goals below can be reached inside that frame, however much physics is added to it.

## 2. Requirements

The primary consumer is a realistic No Man's Sky–like game. RL and exploration games need much the same.

1. **One core simulation, run once.** It starts from random but plausible, internally consistent inputs, simulates the planet's interior and history, and writes the **planet record**. The budget is a load time: about 10 s, somewhat more if needed.
2. **One continuous scale,** from the whole planet to about a centimetre. Consumers never see discrete levels.
3. **Every quantity at every scale:**
   - elevation and 3D shape;
   - rock type and minerals;
   - soil;
   - water (rivers, lakes, sea, ice);
   - climate;
   - habitat and vegetation aggregates;
   - weather inputs.

   Vegetation colour from orbit, the clouds over a region, and the stone under a footstep all come from the same world.
4. **Perfect positional consistency.** A creek does not move as you zoom, a shore does not shift as you approach, and nothing changes when the game asks for finer detail (§3).
5. **Any region on demand,** without generating the rest of the planet.
6. **Fast enough to stream.** Queries are cheap per sample and run in parallel. Anything expensive is cached as a pure function.
7. **Universal.** Bodies differ only by their inputs. Real data supplies how detail behaves under given physical conditions, never where things are on Earth (§7).
8. **Deterministic and versioned.** Same seed, config and generator version give the same world on any machine. Saved worlds pin the generator version (approach.md §1.2 item 10).

## 3. Consistency

This section comes first because everything else has to fit it.

### 3.1 Zoom is a lens, not a regeneration

The world is one function, defined once at unlimited resolution by the seed, the planet record and the generator version. A query with a footprint returns that function blurred over the footprint. A finer footprint shows more of the same function; nothing is generated that could contradict what a coarser query implied.

### 3.2 Rules

1. **One canonical definition.** Each quantity has exactly one definition: the generator's. Every consumer sees that same world: the renderer, collisions, game logic and the nature simulator. Pages, tiles, meshes and caches hold samples of it; they never define anything (see §8.3 on renderer refiners).
2. **Every random choice is keyed to a stable identity.** The key is the seed plus a fixed identity:
   - a lattice point at a fixed spacing;
   - a river segment's ID;
   - a rock body's ID.

   Never the query's footprint, its order, tile boundaries, wall-clock or query time, or thread count. Quantities that change over time (weather, seasons, runtime events) are keyed on **simulation time**, an explicit input (§6.6).
3. **Coarse decisions are final.** Finer detail only subdivides what exists: meanders wind around a river's larger path, tributaries join their parent channel, and ridges sit on their mountain. A finer scale never re-decides anything.
4. **Never classify a blurred field.** Edges are defined only from true (unblurred) values:
   - the coast is where true elevation meets sea level;
   - a rock contact is where the true depth crosses a layer boundary.

   A coarse query returns **coverage** (the fraction of its footprint on each side), not a label taken from a blurred value. Coarse views are soft at edges, and the true edge never moves.
5. **Discrete decisions with large consequences use integers only.** Whether a boulder exists, which tributary branches where, and which bed a layer boundary belongs to are computed from integer keys and integer hashes. Then two machines, or the CPU and the GPU, cannot disagree near a threshold.
   - **Edges that are thresholds on continuous values** (the coast at sea level, a rock contact at a layer depth) are not integer decisions.
   - On the canonical CPU path they are still bit-exact, because the arithmetic is deterministic.
   - Where a GPU port evaluates them, they agree only within the port's tolerance, unless elevation and depth are accumulated in fixed-point integers (§11.1).
6. **Exact positions.** Positions are body-fixed fixed-point integers, compatible with the renderer's `GpuPos`. Its unit is 2⁻¹⁹ m (about 1.9 µm), so a band whose lattice spacing is a power of two of a metre has lattice keys that are exact integer shifts on any hardware.
   - **Lattice indices fit in 32 bits.** At the finest band (2⁻⁷ m, about 8 mm) the per-axis index on an Earth-size body is about ±2²⁹, so it fits a 32-bit word for the renderer's pcg4d hash. Bodies larger than about 16,000 km in radius would need two words per axis at that band.
   - **Hashing.** How (x, y, z, band) and the seed fold into the hash is part of the frozen, versioned format (§11.5).
   - A 32-bit float at Earth's radius resolves only about 0.5 m, so it is never used for positions.
7. **Caches never change answers.** Anything cached (a local drainage solve, a page) is a pure function of its inputs. Dropping it and recomputing gives identical bits.
8. **Bounded support.** Every neighbourhood computation depends only on the record plus a fixed, finite set of lattice cells around it, never recursively on other cached results. Otherwise one local drainage solve could pull in its neighbours', and theirs, until generating a region meant generating the planet (requirement 5).

### 3.3 What is exact and what is approximate

| Guarantee | Exact? |
|---|---|
| Where every feature is (creeks, shores, rock contacts, boulders, biome edges), on the canonical CPU path | **Exact**, bit for bit, at any footprint, order, tiling and thread count. Across machines this needs deterministic maths libraries; so far it is verified only on macOS arm64 |
| The same, where a GPU port evaluates it | Integer decisions (rule 5) **exact**. Edges that are thresholds on continuous values agree **within the port's declared tolerance**, unless elevation and depth are accumulated in fixed point (§11.1) |
| Finer detail never contradicts coarser decisions | **Exact** (rule 3) |
| A coarse value equals the mean of the finer values under it, for quantities that are sums of band-limited bands (elevation, most continuous fields) | **Approximate, within a tight tolerance** set by how well each band is band-limited (§5.2) |
| The same, for nonlinear quantities: land coverage, vegetation colour, carved valleys, cloud cover | **Approximate:** a statistical estimate from the blurred value and the variance of the detail below the footprint. It affects only how a coarse view looks, never where anything is |

A coarse average over unlimited detail can't be computed exactly at all: it would mean evaluating the planet at its finest scale. What can be chosen is how much error is tolerated and how much each coarse query spends to stay within it (§11.3).

### 3.4 How consistency is tested

The consistency suite is built before any realism work, and every new quantity must pass it before it merges. It asserts:
- **Same points, any way of asking:** across many footprints, query orders, tilings, batch sizes and thread counts, feature positions, discrete decisions and integer keys are **bit-identical**.
- **No relocation:** river centrelines, coastline crossings and rock contacts found at a fine footprint lie inside the soft edges reported at every coarser footprint.
- **Coarse equals mean of fine:** a coarse value against the mean of many fine samples under its kernel. Linear quantities must match within a tight tolerance, nonlinear ones within a stated, measured tolerance.
- **Across machines:** bit-identical output on the platforms we support.
- **CPU against GPU:** if GPU evaluation is allowed (§11.1), a conformance test compares the two.
- **Version pinning:** a world saved with one generator version reopens unchanged.

## 4. The planet record: the core simulation's output

The core simulation runs once, on a coarse global grid, and writes the record. The record holds what fine detail can't work out locally: information that is non-local (drainage, plate history) or historical (what was deposited where, and when).

### 4.1 Contents

The contract is [planet_record_schema.md](planet_record_schema.md): fields, units, the one elevation datum, absence rules, invariants, and how today's pipeline maps onto it. In outline:

| Group | Schema section | Used for |
|---|---|---|
| Manifest: body, orbit, star, atmosphere, fluid, sea level, provenance | [§3](planet_record_schema.md#3-manifest-planet-wide) | everything |
| Surface: elevation, ice, surface age, crust type, tectonic setting, plate motion, uplift and erosion rates, heat flow | [§4](planet_record_schema.md#4-surface-per-cell) | the base that detail is built on |
| Geological column: layers with material, age, origin environment, grain size, peak burial; exhumation is the column's eroded top plus peak burial | [§5.1](planet_record_schema.md#51-column-layered-per-cell) | which rock is where at any depth |
| Structure: bedding, folds, stress, faults | [§5.2](planet_record_schema.md#52-structure-per-cell) | strata orientation, joints, mountain character |
| Discrete features: craters, volcanoes, faults, intrusions | [§5.3](planet_record_schema.md#53-discrete-features-tables) | features smaller than a record cell, drawn where the simulation put them |
| Hydrology: flow routing, water bodies, trunk river graph, lakes | [§6](planet_record_schema.md#6-hydrology) | the river network that finer detail refines (§6.2) |
| Climate: 12 seasonal bins | [§7](planet_record_schema.md#7-climate-per-cell-absent-without-an-atmosphere-except-surface_temperature_k) | soil, habitat, vegetation, weathering style, weather |

The coastline is not stored: it is where true elevation meets sea level (rule 4).

The record is read through smooth interpolation, not nearest-cell lookup (§5.3), so its grid never shows.

### 4.2 Time budget

Measured on an M3 Max with the current pipeline at level 6 (40,962 cells, about 110 km spacing on an Earth-size body). The ranges come from runs with and without other load on the machine.

| Stage | Today | Target share of about 10 s |
|---|---|---|
| Tectonics (plate history) | 65–105 s | ≤ 4 s |
| Surface history (impacts, lava) | 5–18 s | ≤ 1 s |
| Landscape (rivers, sea, hillslopes) | 10–27 s | ≤ 2 s |
| Climate | does not exist | ≤ 1 s |
| Network extraction, depositional environments, record writing | does not exist | ≤ 1 s |
| **Total** | **81–160 s** | **about 10 s** |

This needs about 8–16× overall (tectonics alone about 16–26×), plus new work. Candidate levers, none measured yet:
- run the history on a coarser grid than the record;
- take fewer, longer time steps where the physics allows;
- parallelise what is serial today;
- drop processes whose effect the record doesn't need at this scale.

The record's resolution is itself open (§11.8). These are targets, not promises.

## 5. The world function: one query, continuous in scale

### 5.1 Interface (sketch)

```rust
/// A body-fixed point in fixed-point integers (same format as the renderer's GpuPos).
/// Surface queries use only its direction from the body centre; 3D queries use the point.
pub struct BodyPoint { /* i64 x, y, z in 2^-19 m units, or the GpuPos word pair */ }

pub trait World {
    /// Quantities on the surface in the direction of `at`, blurred over a footprint
    /// (metres, any positive real). The renderer's cook passes a direction and reads height.
    fn sample(&self, at: BodyPoint, footprint_m: f64, q: &Quantities) -> Sample;
    /// Time-varying quantities (weather, season) at a simulation time (§6.6).
    fn sample_at_time(&self, at: BodyPoint, footprint_m: f64, t: SimTime, q: &Quantities) -> Sample;
    /// Many points at once (the normal path; parallel, order-independent).
    fn sample_batch(&self, at: &[BodyPoint], footprint_m: &[f64], q: &Quantities, out: &mut [Sample]);
    /// Material at a 3D point, for volumes, caves and digging (§6.7).
    fn material_at(&self, at: BodyPoint, footprint_m: f64) -> Material;
    /// Vector geometry: rivers, lakes and coast in a region, down to a size threshold.
    fn hydrography(&self, region: &Region, min_width_m: f64) -> Hydrography;
}
```

A `Sample` returns, for each quantity:
- the blurred value;
- for continuous quantities, the **statistics of the detail below the footprint**: variance, and for elevation the slope mean and covariance. These are LEAN-style moments (Olano & Baker 2010; Dupuy et al. 2013), which renderers need for shading and which the coverage estimates use;
- for categories (rock types, land or water, biome classes), **coverage fractions**, never a single label.

### 5.2 Base plus bands

Every continuous quantity is the record's smooth base plus a stack of **detail bands**:
- **Band wavelengths** run from the record's scale down to about 1 cm: about 30 octaves for an Earth-size body.
- **Each band lives on its own fixed 3D lattice** in the body frame, with spacing a power of two of the fixed-point unit (rule 6). Sampling in 3D avoids cube faces, poles and seams entirely (approach.md §4).
- **A band's character depends on local conditions** (§7): rock type, climate, tectonic setting, age, erosion regime. Granite weathers into domes and tors, sandstone into mesas and cliffs, limestone into karst; wet and arid climates differ, as do young and old mountains.
- **Footprint is continuous.** A query multiplies each band by the transfer function of the footprint kernel at that band's wavelength: bands much larger than the footprint pass whole, bands near it fade smoothly, and bands much smaller only add their statistics (§5.1). There is no switch anywhere, so nothing pops.

Band-limited noise filters accurately this way (Cook & DeRose 2005, wavelet noise). Bands combined nonlinearly (warping, ridges, absolute values) filter only approximately. That is the approximation in §3.3.

### 5.3 Reading the record

The record's cells are interpolated smoothly (at least C1). The interpolation is **conservative**: the area mean over a record cell equals the cell's stored value. The base therefore agrees with the record. The bands are zero-mean over large areas, so they leave a record cell's mean approximately unchanged. Exactly unchanged is not possible, because 3D-lattice bands don't align with geodesic cells.

This requires a record of **cell means of a field resolved at the grid scale** (schema §2). Today's records do not meet that. They are point samples, and part of their assembly runs in grid steps, so the conservative reconstruction rings by up to about 2.7 km on them ([record_convergence.md](record_convergence.md)). The fix belongs in the core simulation, not in the reader.

### 5.4 Cost

A fine sample evaluates about 30 bands for each quantity requested, plus distance queries to the local river network. That is cheap per sample but large in total, and §8 decides who evaluates it. Expensive steps that need a neighbourhood (a local drainage solve, a cave network) are computed once per fixed lattice cell and cached as pure functions (rule 7).

## 6. Quantities

### 6.1 Terrain

Terrain is built around hydrology, not the other way round:
- elevation = the record's base, plus valleys carved from the river network (§6.2), plus bands shaped by rock, climate and tectonic setting;
- bands fade toward channels and lakes, so detail never fills a river or tilts a lake.

Ridges, peaks and their spacing should match real orometric statistics (Argudo et al. 2019 build terrain from peak-and-saddle graphs with a consistent river network).

### 6.2 Rivers, lakes and coast

This is the hardest part, and it is prototyped first (§10).
- **The record fixes the trunk network:** major rivers with discharge and longitudinal profiles, lakes as level surfaces, and drainage basins. It does not store a coastline.
- **Finer channels come from hierarchical refinement keyed to the parent segment's ID** (rule 2). Each tributary is a tree that joins its parent at a junction. Its bed elevation falls monotonically downstream along a profile set by discharge and rock. Meanders wind around the parent path (rule 3).
- **The network is vector geometry,** so a creek exists exactly at every footprint. A coarse query sees it as coverage and as the darkening of its valley.
- **Lakes are flat level surfaces,** and their shores are where the true terrain meets that level.
- **The coast is the true zero crossing of elevation against sea level** (rule 4). Shore profiles (beach, cliff, delta, marsh) follow wave energy, rock and sediment supply.
- **Avoiding false pits.** Detail must not create closed depressions above some size, or water would pool where rivers should run. Construction around the network gives this for features at the network's scale. A hard guarantee at every scale is an open research problem (§12).

  The suite will measure pit counts and sizes per scale against real elevation data. Small pits below a scale threshold are physically normal (puddles, sinkholes).

Prior work to build on:
- Génevaux et al. 2013 generate terrain procedurally from hydrology (that the river network comes first is recalled, not checked);
- Derzapf et al. 2011 make planets with river networks in seconds and refine them adaptively on the GPU;
- Dendry (Gaillard et al. 2019) is a dendritic pattern function that can be evaluated locally, with drainage as one use (reported at about 10 s for a 512² grid on a quad-core CPU, so speed is a risk);
- Schott et al. 2023 author terrain through uplift with fast stream-power approximations.

None of them is known to meet our consistency rules as published.

### 6.3 Geology and rock

- **The exposed rock at any point** is the record's column sampled at that point's true depth below the original surface. That depth includes local erosion from the bands and the valleys. So a cliff shows bands consistent with the region's history, and a valley floor exposes deeper rock than the ridge above it.
- **Rock type follows the depositional environment** stored in the column, the depositional environment follows the history, and the history follows the planet's inputs:
  - warm, shallow sea with little sand or mud coming in → limestone;
  - rivers, deserts and beaches → sandstone;
  - deep, quiet water → shale;
  - exhumed deep crust → granite.

  The landscape stage already records river, lake and marine origins (milestone-3 layered columns). The rules from environment to rock are new.
- **Structure:** bedding orientation, folds and joint sets come from the record's deformation style and orientation, refined by bands keyed to fixed lattices.
- **What the renderer gets:** the inputs its rock plan expects (rock class, minerals, porosity, hardness, dip and strike, exposure age, weathering regime). They come from the same function, at the same point.

### 6.4 Soil

Soil depth, texture and colour come from the classic factors: climate, organisms, relief, parent material and time (Jenny 1941). Relief and parent material come from §6.1 and §6.3 at the query point, climate and age from the record, and organisms from the vegetation aggregate.

### 6.5 Habitat and vegetation

- **Habitat fields:** temperature, water balance, growing season, light, soil, slope and exposure, at any point and footprint. Life zones from temperature, precipitation and evapotranspiration (Holdridge 1947) are the starting classification. On other worlds they apply only where the fluid and temperature range make sense, and are flagged as extrapolation elsewhere.
- **The vegetation aggregate:** cover fraction, canopy height, spectral colour and season. It is the expectation of what individual plants would produce there, so the colour from orbit is the mean of the ground view (the renderer's "far equals the average of near" rule; Bruneton & Neyret 2012 render near trees and distant forest with a seamless transition).
- **The nature simulator** places species, plants and animals. Who owns the density functions that both the aggregate and the placement use is open (§11.4).

### 6.6 Climate and weather

The record holds climate: seasonal statistics of temperature, precipitation, wind, humidity and cloud. The world function serves them at any footprint, with orographic and coastal refinement.

Weather, the state that changes over time, is a separate runtime system driven by that climate (approach.md §9). Its model is not designed here, but the clouds must be consistent from planetary scale down to a single inch, so it obeys the same contract:
- **Inputs.** Weather is sampled as (point, footprint, simulation time). Simulation time is an explicit input, never a clock (renderer decision 0007 uses the same rule).
- **Consistency at a fixed instant.** At one simulation time, coarse equals mean of fine, and the positions of clouds, storms and rain cells are keyed to identity plus simulation time (rule 2). The cloud deck seen from orbit is the same cloud the player walks under.
- **Runtime events** (approach.md §1.2 item 14) enter as an ordered log, so a given simulation time always gives the same weather.

### 6.7 True 3D

- **Above some scale** (open, §11.7) the surface is a heightfield. Below it, a volumetric density field per lattice cell adds overhangs, arches, caves and undercut cliffs.
- **The geology drives the 3D shape:**
  - hard beds form ledges over weak ones;
  - soluble rock with water flux forms karst;
  - basalt forms lava tubes.
- `material_at` serves the same rock column the surface uses, so a cave wall and the cliff above it agree. Paris et al. 2019 amplify heightfields with implicit 3D features in this spirit, and Peytavie et al. 2009 represent several materials with overhangs and caves.

## 7. Real data

Real data supplies how detail behaves, never where things are.

- **What we measure:** how each band's statistics depend on physical conditions (rock class, climate, uplift rate, relief, scale):
  - elevation spectra and roughness;
  - valley cross-sections;
  - drainage density;
  - river-network ratios;
  - coastline roughness;
  - soil properties;
  - vegetation cover.

  These relations drive §5.2's bands, conditioned on physics, so a Mars-like or alien world gets its own behaviour rather than Earth's geography.
- **Outside Earth's range** (low gravity, methane rivers, airless surfaces), scaling laws and other bodies' elevation data are used and marked as extrapolation in provenance.
- **Planned datasets.** Each needs download permission and a licence check before use; none is downloaded yet except ETOPO 2022, which milestone 3 already uses.

| Dataset | Gives |
|---|---|
| Copernicus DEM GLO-30 (30 m) | Terrain statistics at 30 m and above |
| Airborne lidar (sub-metre) | Statistics below 30 m (source not chosen) |
| GLiM (Hartmann & Moosdorf 2012) | Rock types at the surface |
| SoilGrids 2.0 (Poggio et al. 2021) | Soil properties against climate and rock |
| WorldClim 2 (Fick & Hijmans 2017) | Climate, for checking the climate model and fitting habitat relations |
| HydroSHEDS (Lehner et al. 2008) | River-network statistics |
| Mars and Moon elevation models | Non-Earth checks |

  GLO-30 is a surface model that includes buildings and trees, and some countries' tiles are restricted. Its current licence needs reading before use.
- **Validation per scale.** `planet validate` grows from global statistics to statistics at each scale, comparing like with like at the same footprint.

## 8. Engine, renderer and game

### 8.1 Who evaluates the world

The renderer's current plan regenerates detail on the GPU: providers and refiners keyed by (seed, tile, level) (renderer decision 0007, `lod-and-detail.md`). Game logic runs on the CPU. For a rock drawn by the GPU and the same rock used for collisions to agree, one of these has to hold:
- **(a) The engine's CPU implementation is the only evaluator.** The renderer and game consume its samples.
- **(b) The world function is written so the CPU and GPU agree.** Integer keys and hashes make every discrete decision identical (rule 5). Continuous values agree within a stated tolerance, because the order of 32-bit float operations (fused multiply-add) differs between backends.

This is decision §11.1.

### 8.2 Hash

The engine uses a 64-bit `mix64` today. The renderer froze pcg4d (32-bit words, because WGSL has no 64-bit integers) as a stored, versioned format. If anything is evaluated on the GPU, the world function's detail must use pcg4d, or a hash ported to match bit for bit. The core simulation runs only on the CPU and can keep `mix64` (§11.5).

### 8.3 Pages are caches; geometry comes from the engine

- The renderer streams fixed-size pages on a cube sphere and refines them on the GPU. Under rule 1, a page is a cache of samples of the world function at its texel positions and footprint. Refinement evaluates the world function at finer footprints; it never builds on a parent page's quantised values. Otherwise fine detail would depend on how the world happened to be sampled, which breaks "zoom is a lens".
- **Decided (2026-12-13): the engine owns geometry and materials at every scale.**
  - Any geometry that game logic can collide with comes from the world function, so the engine's queries and the drawn surface never disagree.
  - The renderer adds only shading detail below the pixel footprint (micro-normals, glints, grain), derived from the engine's descriptors.
  - **Why the renderer plan said otherwise.** Its owner-approved plan [rock-across-scales](https://github.com/hg0428/terrain-renderer/blob/main/docs/design/rock-across-scales.md) has the renderer's structural refiner write ledges, fractures and talus into height pages, with planet-core supplying only lithology and orientation. That plan worked around the old engine, which had no detail below its grid, so the renderer could be compared against photographs in the meantime.
  - Under this design, that structural geometry moves into the world function (§6.3, §6.7). The renderer's refiners evaluate the world function rather than inventing geometry. The renderer documents are updated by the renderer's own work, not by this document.

## 9. What carries over

| Today | Role in this design |
|---|---|
| Material database, composition model, element and mineral tracking | Unchanged; the source of rock type, soil and optics |
| Field system, Zarr store, determinism tests, golden checksums | The record's storage and tests |
| `planet validate` and Earth references | Extended to statistics at each scale (§7) |
| Plate history, isostasy, crust lithology | The core simulation's tectonics. It needs about 16–26× (65–105 s down to ≤ 4 s) |
| Landscape stage (rivers, sea, hillslopes, sediment budget) | The core simulation's coarse landscape and trunk network; its erosion code may also serve local cached drainage solves (§5.4) |
| Layered columns (milestone 3) | The record's geological column, plus depositional environment |
| Surface history (impacts, lava) | Unchanged, and made faster |

What stops: trying to make the global grid itself match Earth statistics at grid scale. Realism lives in the world function.

## 10. First milestone: a vertical slice

The slice proves that the full chain works and stays consistent. Realism comes after.

1. **Record:** an adapter fills the [record schema](planet_record_schema.md) from a fresh `planet generate` run at level 6 (schema §12):
   - it converts what exists;
   - it exposes the landscape stage's flow routing and extracts the trunk-river graph;
   - it fills climate and structure with labelled stand-ins.

   The world function reads only the schema, so swapping in the reworked core simulation later does not touch it.
2. **World function:** elevation, land and water coverage, surface rock from the column, and a crude habitat colour. All are continuous in footprint, from 10,000 km to 1 cm.
3. **Rivers:** the trunk network plus at least three levels of keyed refinement, with carved valleys.
4. **Consistency suite:** all of §3.4, green.
5. **Viewing:** a continuous zoom sequence from orbit to a 1 cm footprint at one location, exported as frames by the CLI. Then a terrain source for the renderer's cook interface, which already expects "the same physical sample for every occurrence of that direction across faces, tiles and levels".

**Exit criteria:**
- nothing moves across the zoom sequence;
- the consistency suite is green;
- coarse colours match fine means within the stated tolerance;
- sample throughput is measured and reported (no target yet).

## 11. Open decisions

Recommended defaults are in bold. §11.2 is decided; §11.1 blocks the rest.

1. **Who evaluates the world, and how exact shores must be across CPU and GPU** (§8.1).
   - **Default:** the engine's Rust implementation is canonical, and anything game logic can touch (geometry, materials, water) is served by the engine.
   - **GPU ports:** allowed only for quantities that pass the CPU-against-GPU conformance test, meaning integer-identical decisions and continuous values within a declared tolerance.
   - **Choice the user has to make: whether that tolerance is acceptable for edges.** A coast or rock contact drawn by a GPU port could sit, say, under 1 mm from where the CPU puts it. The alternative accumulates elevation and depth in fixed-point integers, so even shores are bit-exact on both, at a speed cost to measure.
   - **CPU only** (option (a)) is simplest but may be too slow for metre-scale streaming. The slice measures throughput before this is decided.
2. **Geometry ownership** (§8.3). **Decided 2026-12-13 by the owner:** geometry and materials at every scale come from the engine. The renderer adds only shading detail below the pixel footprint.
3. **How exact coarse values must be** (§3.3). **Positions are exact; coarse values of nonlinear quantities are statistical estimates within a measured tolerance.** The alternative spends more samples per coarse query for a smaller error. Exact equality with unlimited detail isn't computable at any cost.
4. **Vegetation ownership** (§6.5). **The density functions (where each plant type can grow, and how densely) live in one shared place that both the engine and the nature simulator call.** The engine computes aggregates from them, and the nature simulator places instances with integer-hash thinning from the same functions, so far and near agree by construction.
5. **Hash** (§8.2). **pcg4d for everything the world function evaluates; `mix64` stays for the core simulation.**
6. **Lattice for detail bands.** **3D lattices in the body frame for continuous fields; graph IDs for networks.** The alternative, surface lattices on the renderer's cube sphere, would align with pages but carry face seams into the definition of the world.
7. **Smallest scale and where 3D starts.** **About 1 cm as the finest band; volumetric detail below about 50 m and only where geology calls for it** (cliffs, karst, lava tubes). Both are placeholders to measure in the slice.
8. **Record resolution.** **Level 6 (about 110 km on an Earth-size body) for the slice; decide between levels 6 and 7 from the time budget and from whether trunk rivers and mountain belts resolve.**
9. **Generator version policy.** As approach.md §17 item 5: **pin per world, keep old versions runnable for a declared window.**

## 12. Risks

- **Rivers and terrain together:** hierarchical channels that never move, terrain carved around them, and no false pits at the scales that matter. This is the central technical risk; §10 prototypes it first.
- **Query cost:** about 30 bands per quantity per sample, plus network distance queries, at streaming rates.
- **Nonlinear coarse values:** the statistical estimates may show visible error on some quantities (cloud cover, vegetation colour at biome edges).
- **CPU and GPU agreement** if GPU evaluation is allowed.
- **Core simulation speed:** about 8–16× faster overall (tectonics 16–26×), plus a new climate model, within about 10 s.
- **Earth bias** from real data. Mitigated by conditioning on physics and by non-Earth datasets, but not removed.
- **Scope:** habitat, vegetation aggregates and climate inputs are new engine responsibilities.
- **Data licences:** each dataset is checked before use.

## 13. References

Checked by a separate pass on 2026-12-13 against publisher records; descriptions in the text marked "recalled, not checked" were not confirmed from the source.

- Argudo, Galin, Peytavie, Paris, Gain, Guérin. *Orometry-based Terrain Analysis and Synthesis.* ACM TOG 38(6), 199, 2019. [doi:10.1145/3355089.3356535](https://doi.org/10.1145/3355089.3356535)
- Bruneton, Neyret. *Real-time Realistic Rendering and Lighting of Forests.* Computer Graphics Forum 31(2), 373–382, 2012. [doi:10.1111/j.1467-8659.2012.03016.x](https://doi.org/10.1111/j.1467-8659.2012.03016.x)
- Cook, DeRose. *Wavelet Noise.* ACM TOG 24(3), 803–811, 2005. [doi:10.1145/1073204.1073264](https://doi.org/10.1145/1073204.1073264)
- Derzapf, Ganster, Guthe, Klein. *River Networks for Instant Procedural Planets.* Computer Graphics Forum 30(7), 2031–2040, 2011. [doi:10.1111/j.1467-8659.2011.02052.x](https://doi.org/10.1111/j.1467-8659.2011.02052.x)
- Dupuy, Heitz, Iehl, Poulin, Neyret, Ostromoukhov. *Linear Efficient Antialiased Displacement and Reflectance Mapping.* ACM TOG 32(6), 211, 2013. [doi:10.1145/2508363.2508422](https://doi.org/10.1145/2508363.2508422)
- Fick, Hijmans. *WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas.* International Journal of Climatology 37(12), 4302–4315, 2017. [doi:10.1002/joc.5086](https://doi.org/10.1002/joc.5086)
- Gaillard, Beneš, Guérin, Galin, Rohmer, Cani. *Dendry: A Procedural Model for Dendritic Patterns.* I3D 2019, 16:1–16:9. [doi:10.1145/3306131.3317020](https://doi.org/10.1145/3306131.3317020)
- Galin, Guérin, Peytavie, Cordonnier, Cani, Beneš, Gain. *A Review of Digital Terrain Modeling.* Computer Graphics Forum 38(2), 553–577, 2019. [doi:10.1111/cgf.13657](https://doi.org/10.1111/cgf.13657)
- Génevaux, Galin, Guérin, Peytavie, Beneš. *Terrain Generation Using Procedural Models Based on Hydrology.* ACM TOG 32(4), 143, 2013. [doi:10.1145/2461912.2461996](https://doi.org/10.1145/2461912.2461996)
- Hartmann, Moosdorf. *The new global lithological map database GLiM: A representation of rock properties at the Earth surface.* Geochemistry, Geophysics, Geosystems 13, Q12004, 2012. [doi:10.1029/2012GC004370](https://doi.org/10.1029/2012GC004370)
- Holdridge. *Determination of World Plant Formations From Simple Climatic Data.* Science 105(2727), 367–368, 1947. [doi:10.1126/science.105.2727.367](https://doi.org/10.1126/science.105.2727.367)
- Jenny. *Factors of Soil Formation: A System of Quantitative Pedology.* McGraw-Hill, 1941. [Cornell catalogue record](https://digital.library.cornell.edu/catalog/chla2900470)
- Lehner, Verdin, Jarvis. *New global hydrography derived from spaceborne elevation data.* Eos 89(10), 93–94, 2008. [doi:10.1029/2008EO100001](https://doi.org/10.1029/2008EO100001)
- Olano, Baker. *LEAN Mapping.* I3D 2010, 181–188. [doi:10.1145/1730804.1730834](https://doi.org/10.1145/1730804.1730834)
- Paris, Galin, Peytavie, Guérin, Gain. *Terrain Amplification with Implicit 3D Features.* ACM TOG 38(5), 147, 2019. [doi:10.1145/3342765](https://doi.org/10.1145/3342765)
- Peytavie, Galin, Grosjean, Mérillou. *Arches: a Framework for Modeling Complex Terrains.* Computer Graphics Forum 28(2), 457–467, 2009. [doi:10.1111/j.1467-8659.2009.01385.x](https://doi.org/10.1111/j.1467-8659.2009.01385.x)
- Poggio et al. *SoilGrids 2.0: producing soil information for the globe with quantified spatial uncertainty.* SOIL 7, 217–240, 2021. [doi:10.5194/soil-7-217-2021](https://doi.org/10.5194/soil-7-217-2021)
- Schott, Paris, Fournier, Guérin, Galin. *Large-scale Terrain Authoring through Interactive Erosion Simulation.* ACM TOG 42(5), 162, 2023. [doi:10.1145/3592787](https://doi.org/10.1145/3592787)
- Copernicus DEM GLO-30: [ESA announcement of free access (2020)](https://sentinels.copernicus.eu/-/copernicus-dem-30-metre-dataset-now-freely-available). The licence text has not been read yet.

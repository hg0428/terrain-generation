# Planetary Simulation Engine — Approach

Status: **revision 3. Milestone 1 (foundation) implemented: see §13.1 and the README.**

What changed in revision 3:

- **Composition tracking.** The engine now tracks elements, minerals and materials (§6). That data drives erosion, weathering, ore formation, subsurface queries and physical properties.
- **Use-case requirements.** Requirements are derived from the known use cases (§1).
- **Rust core confirmed.**
- **Neural networks are optional everywhere.** No part of the engine depends on them.

## 1. Purpose and use cases

The engine simulates **planets**: their formation, structure, composition, surface, climate and weather. It exposes the results through a general query interface. It does **not** implement any consumer's application (gameplay, agents, rendering, economy, biology). Those are built on top by its users.

### 1.1 Known use cases and what each demands

| Use case | What it needs from the engine |
|---|---|
| **Realistic civilization game with mining** | <ul><li>A believable 3D subsurface at any depth: strata, intrusions, faults, veins, groundwater.</li><li>Ore deposits that exist where real geological processes would put them, with grades, tonnages and host rocks.</li><li>Element and mineral concentrations, plus material physical properties (hardness, strength, density) for extraction difficulty.</li><li>Mass-conserving extraction through an edit layer.</li></ul> |
| **Minecraft-like exploration and building game** | <ul><li>Fully 3D, editable world at ~1 m (block) resolution: caves, overhangs, ores, water.</li><li>Fast, deterministic chunk generation in any order.</li><li>A material→block mapping the *consumer* defines.</li><li>Persistent player edits layered over the generated base.</li></ul> |
| **No Man's Sky–like planet exploration** | <ul><li>Many diverse planets.</li><li>Fast "preview" generation (seconds per planet).</li><li>Seamless streaming from orbit to surface.</li><li>Strong variety across planet regimes (desert, ice, ocean, volcanic, airless).</li></ul> |
| **RL environment for exoplanet exploration agents** | <ul><li>Headless, fast and bit-reproducible: the same seed must give the same world.</li><li>Many parallel worlds and resets.</li><li>Python access.</li><li>Ground-truth fields for rewards and evaluation.</li><li>Physically meaningful properties (slope, traction, bearing strength, rock type, temperature).</li><li>Controllable distributions of worlds (difficulty, domain randomization, curricula).</li><li>Exports to robotics physics simulators (heightfields and meshes with material properties).</li></ul> |
| **Robot world-model survival training** (collaborator's project) | <ul><li>Everything the RL use case needs.</li><li>Plus dynamic weather and hazards (storms, temperature extremes, floods, unstable slopes).</li><li>Plus findable resources (water, minerals, shelter-forming terrain such as caves and overhangs).</li><li>Plus time evolution while the agent acts.</li></ul> |
| **Education** | <ul><li>Every process can be inspected and explained.</li><li>Geological history recorded as time-lapse snapshots.</li><li>Parameters can be changed to see what happens ("what if Earth had no moon / twice the rainfall?").</li></ul> |
| **CLI world simulation and research** | <ul><li>A scriptable command-line tool.</li><li>Batch generation, exports, validation reports.</li><li>Reproducible configs.</li></ul> |

### 1.2 Requirements derived from the use cases

1. **A query-based world service.** Consumers ask questions ("material at this 3D point", "fields over this region at this resolution", "voxel chunk", "ore deposits near here", "weather here at time t"). They don't receive a fixed output format.
2. **True 3D subsurface with composition** at any depth, not just a surface heightmap (§6, §8).
3. **Fidelity profiles.** The same modules run at different resolutions and solver versions:
   - `preview`: seconds per planet (No Man's Sky–like, RL mass resets);
   - `standard`: minutes;
   - `research`: hours, maximum quality.

   Each profile declares its realism trade-offs explicitly.
4. **Edit layer.** Sparse, persistent, mass-conserving modifications (digging, building, mining) over the generated base. Consumers can query "original" or "current" state.
5. **Strict determinism** (RL reproducibility, multiplayer games). See §12.
6. **Physical properties** for every material, for physics engines and agents (§6.4).
7. **Time.**
   - Geological history is recorded, for education and for subsurface realism.
   - A runtime clock drives weather, seasons and day/night.
   - Optional slow surface processes during runtime (e.g. river levels).
8. **Bindings:** Rust (native), C ABI (engines), Python (RL, research, ML), CLI.
9. **Batch and parallel use.** Many independent worlds in one process, thread-safe, with memory limits.

### 1.3 Design rules

1. **Quality must be measurable.** We validate against real geological, geomorphological and climatological statistics, not by eye alone (§11).
2. **Every process is a replaceable module** behind a stable interface.
3. **Resolution is a parameter, never a constant.**
4. **Physics and geology define the truth.** Optional learned components add detail or speed, and never contradict the simulation (§10).
5. **Determinism:** the same seed, config and engine version give the same planet.
6. **Universal:** nothing is tied to Earth, a platform, an engine, or one use case (§1.4).
7. **Mass and composition are conserved.** Erosion, transport, weathering and edits move material; they don't create or delete it, except through declared sources and sinks such as volcanism or atmospheric escape.

### 1.4 Universality requirements

1. **Any planet.**
   - No Earth constants in code. All physical parameters use SI units.
   - Which processes run depends on the planet's regime (plate tectonics vs. stagnant lid, ocean / desert / ice world, airless body, non-water surface fluids such as methane on a Titan-like world). A regime selector chooses them, and users can override it.
   - **Bulk composition is a parameter.** It comes from the host star's elemental abundances, so a carbon-rich or iron-rich exoplanet produces different minerals (§6.2).
2. **Any size and shape:**
   - Asteroid to super-Earth.
   - Oblate spheroids through a shape mapping in the grid layer.
   - Irregular bodies would need a fully volumetric representation. §8 is the foundation for that, but it is **not planned**.
3. **Any platform:**
   - Cross-platform (Linux, Windows, macOS).
   - Vendor-neutral GPU compute (WebGPU/wgpu) with a CPU fallback for every GPU path.
   - Portable model runtime (e.g. ONNX) if learned modules are used.
4. **Any consumer:** an engine-agnostic library, a stable C ABI, and open output formats:
   - chunked arrays for fields (Zarr-like);
   - GeoTIFF / PNG / EXR for maps;
   - glTF for meshes;
   - a documented voxel chunk format.
5. **Any use mode:** offline "bake the world", on-demand streaming, headless batch. Every learned module is optional, with a physics/procedural reference path.

## 2. Core idea: multi-scale, process-based generation

No method can simulate geology and climate at meter resolution over a whole planet. The planet is a **hierarchy of scales**, each conditioned on the one above and constrained not to contradict it.

| Level | Typical cell size (Earth-size planet) | How it's produced | Examples of what it decides |
|---|---|---|---|
| **Global** | 10–50 km (configurable) | Process simulation over geological time on a sphere grid | differentiation, plates, crust and lithology, mountain belts, basins, major rivers, climate, ore provinces |
| **Regional** | ~100 m – 2 km | The same process modules re-run on regions at higher resolution, optionally with learned amplification | valleys, tributaries, glacial landforms, coastlines, stratigraphy detail, deposit locations |
| **Local** | ≤ 1 m | Deterministic detail synthesis plus volumetric geology, on demand | voxels, rock outcrops, caves, overhangs, veins, individual ore bodies |

The levels are linked by **downward conditioning** and **consistency constraints**. A river, fault, stratum or ore body that exists at one level must exist consistently at every finer level. Weather is a runtime layer on top of the baked climate (§9).

## 3. Architecture

### 3.1 Core abstractions

These are the contract every module codes against. Getting them right is the most important early work.

- **`SphereGrid`**: cells, neighbors, positions (f64 unit vectors), areas, edge lengths. Includes a **resolution hierarchy** (restriction and prolongation between levels) and a shape mapping (sphere, spheroid). Implementations:
  - geodesic icosahedral/Goldberg (default);
  - Fibonacci/Delaunay;
  - cube-sphere for chunked local work.

  Solvers never know which grid they run on.
- **`Field`**: typed data on a grid. Fields can be scalar, vector (in a defined tangent basis), categorical, or **composition** (sparse mixtures; §6). Each field carries physical units and provenance.
- **`Column` / `Volume`**: subsurface representations (§8.1). These are layered stratigraphic columns plus implicit 3D geological objects, so any 3D point can be queried.
- **`MaterialDatabase`**: the data-driven catalogue of elements, minerals and materials, with their properties and transformation rules (§6). It is shipped as versioned data files, not code, so users can extend it.
- **`Process` (module)**:
  - declares its input fields, output fields, parameters, and the regimes it applies to;
  - implements `run(inputs, params, grid, clock) -> outputs`;
  - declares how it moves mass and composition, so conservation can be checked automatically.
- **`Backend`**: interchangeable implementations of one `Process`:
  - a CPU reference (ground truth, tested);
  - a GPU version;
  - an optional learned surrogate, validated against the reference.
- **`Pipeline`**: a dependency graph assembled from declared inputs and outputs, with content-hash caching of each stage (seed + params + inputs + engine version). Profiles (`preview` / `standard` / `research`) are pipeline configurations.
- **`History`**: snapshots of selected fields at chosen geological times, for education, time-lapse, and to reconstruct stratigraphy.
- **`WorldQuery` API**: the single consumer-facing interface. Region-based at its core, because detail generators work on windows; point queries are built on top.
  - `sample_fields(region, level, fields)`
  - `material_at(point)` / `column_at(lat, lon)`
  - `voxel_chunk(chunk_id, resolution, material_mapping)`
  - `find_deposits(region, commodity)`
  - `weather(region, time)`
- **`EditLayer`**: sparse, persistent, mass-conserving deltas (removed and added material, with composition) over the generated base. It is serializable and mergeable, and queries can see "base" or "edited".
- **`PlanetStore`**: chunked, hierarchical on-disk storage shared by every tool.

### 3.2 Components (Rust workspace)

- **`planet-core`:**
  - grids, fields, the material database, the pipeline, process modules, samplers, query, edit layer, store;
  - f64 geometry and integer-hashed seeds;
  - no rendering, no engine dependency.
- **`planet-ffi`:** a stable, versioned C ABI.
- **`planet-py`:** Python bindings (PyO3). Includes batched, multi-world access suited to RL environment builders (they build the environment; we provide fast world access).
- **`planet-cli`:** generate, inspect, export, validate, time-lapse.
- **`planet-analysis`:** validation metrics and reports (Rust core with Python notebooks on top).
- **`planet-viewer`:** a thin inspection tool (globe/map views of any field, 3D terrain and cross-section views of the subsurface). Not a product.
- **`planet-ml`** (optional, Python/PyTorch): training of learned modules, only if and when one is justified (§10).

## 4. Sphere representation and precision

- **Global and regional simulation:** a geodesic icosahedral grid with closed neighbor lists (no seams, no poles, near-uniform area). Hierarchical subdivision provides the resolution levels.
- **Local / chunked:** cube-sphere faces with quadtrees and area-equalizing projection. Local generators run in per-chunk tangent frames with overlap blending across chunk and face boundaries.
- **Voxels:** voxel chunks are defined in a planet-anchored 3D frame. Each consumer chooses how to map "up" for block games, typically local radial up per chunk region.
- **Seamless wrap rule:** procedural functions are sampled in 3D, never in 2D UV space.
- **Precision:** f64 for all geometry. Consumers get chunk-local coordinates, because at Earth radius f32 resolves only ~0.5 m.

## 5. Planet parameters

- **Body:** radius, mass/gravity, rotation period, oblateness, axial tilt, orbit (period, eccentricity).
- **Star:** luminosity and spectrum (stellar flux), and **elemental abundances**, which set the planet's bulk composition.
- **Planet formation:**
  - bulk composition (or derive it from the star);
  - core / mantle / crust differentiation parameters;
  - volatile inventory (water, CO₂, N₂, CH₄, ices);
  - internal heat (which decides the tectonic regime);
  - age.
- **Surface and atmosphere:** atmospheric mass and composition, greenhouse factor; surface fluid type and inventory (sea level is derived, not set).
- **External:** impact flux history, tidal heating.
- **Seed and fidelity profile.**

There are presets for Earth-like, Mars-like, Titan-like, airless-moon, tidally-locked and carbon-rich worlds. All presets run in the test suite, so Earth assumptions get caught.

## 6. Composition: elements, minerals, materials

This is the backbone that ties geology, erosion, mining, physics properties and appearance together.

### 6.1 Three levels of description

| Level | What it is | Examples | Where it's tracked |
|---|---|---|---|
| **Elements** | Chemical budget | O, Si, Al, Fe, Mg, Ca, Na, K, plus trace and economic elements (Cu, Au, Ag, Pb, Zn, Ni, U, REE, Li…) | Bulk reservoirs (core, mantle, crust, ocean, atmosphere); trace-element concentration fields where ores matter |
| **Minerals** | Chemical phases with stoichiometry and properties | quartz, feldspars, olivine, pyroxene, micas, clays, calcite, halite, hematite, chalcopyrite, native gold, water ice, CO₂ ice | **Primary tracked quantity:** sparse mineral fractions per cell / layer / voxel |
| **Materials (rocks, sediments, soils, ices)** | Mineral assemblages plus texture (grain size, porosity, cementation, layering, fracturing) | granite, basalt, sandstone, shale, limestone, schist, regolith, alluvium, laterite, permafrost | Labels *derived* from mineral mixture + texture + formation process; used for physical properties and consumer mapping |

**Why minerals are the primary quantity:**

- Elements alone can't say how rock behaves. Quartz and feldspar have similar elements but weather very differently.
- Material labels alone can't track how rocks transform.
- Mineral fractions give both. Elements are derived exactly through stoichiometry, and material labels are derived by classification.

### 6.2 From bulk composition to crust

1. **Bulk composition** comes from stellar abundances (or is set directly).
2. **Differentiation** partitions elements between core (siderophile elements such as Fe, Ni, much Au and PGEs), mantle, and crust (lithophile elements). This is why surface ores are rare and process-concentrated.
3. **Crust formation by regime:**
   - oceanic crust (basaltic) at ridges;
   - continental crust (felsic) through arc magmatism and recycling;
   - stagnant-lid volcanic crust;
   - ice shells on icy bodies.
4. **Mineral assemblages** for igneous and metamorphic rocks come from composition and pressure/temperature conditions.
   - v1 uses curated rules: simplified normative mineralogy and metamorphic facies tables.
   - Full thermodynamic phase-equilibrium modelling is a possible later backend, not a v1 commitment.

### 6.3 Composition-aware erosion and surface processes

This is how tracking materials improves erosion, as you suggested:

- **Erodibility from composition and texture.** These parameters are computed from the material, not set by hand per biome:
  - the stream-power coefficient *K*;
  - critical shear stress;
  - hillslope diffusivity;
  - angle of repose;
  - cohesion.

  Hard quartzite ridges stand above soft shale valleys by themselves, and mesas, cuestas and hogbacks emerge.
- **Chemical weathering:**
  - Minerals transform at rates that depend on climate (temperature, water flux) and mineral stability (e.g. olivine and plagioclase weather faster than quartz). Feldspar → clays, olivine → iron oxides and clays, carbonate dissolution (karst).
  - Weathering produces soil and regolith with a *traceable* composition.
- **Physical weathering:** freeze–thaw (needs a fluid that freezes at surface conditions), thermal cycling (airless bodies), and salt weathering. These produce grain size.
- **Sediment carries composition.**
  - Eroded material keeps its mineral mixture.
  - Transport **sorts** it by grain size and density: heavy minerals concentrate as placers, sand and mud separate.
  - Deposits record their **provenance**: a delta's sand is traceable to the mountains it came from.
- **Deposition builds stratigraphy.** Each depositional event adds a layer (composition, grain size, age) to the subsurface columns. Burial then compacts and lithifies it into sedimentary rock over time.
- **Conservation:** per-mineral (and therefore per-element) mass budgets are checked for every process step.

### 6.4 Physical properties

Every material has a property record derived from its minerals and texture. This serves physics engines, robots, mining difficulty and rendering:

- density, porosity, permeability
- compressive and tensile strength, hardness, cohesion, friction angle
- bearing capacity and traction proxies for granular surfaces (regolith, sand, snow)
- thermal conductivity and heat capacity, melting/sublimation points (for ices)
- spectral reflectance / albedo, for appearance and simulated sensors (e.g. cameras, spectrometers on exploration agents)
- grade and commodity value fields for ore-bearing materials

The engine provides properties, not gameplay. Mapping properties to game rules or block types is the consumer's job.

### 6.5 Ore deposits and resources

Each deposit type is a `Process` module that runs where its geological conditions arise. It produces deposits with geometry, grade, tonnage, host rock and mineralogy. Examples:

| Deposit type | Forms where | Typical commodities |
|---|---|---|
| Porphyry and epithermal | Above subduction-zone arc magmas | Cu, Mo, Au, Ag |
| Volcanogenic massive sulfide | Seafloor spreading centers, back-arcs | Cu, Zn, Pb, Ag, Au |
| Magmatic segregation | Layered mafic/ultramafic intrusions | Cr, Ni, PGEs |
| Hydrothermal veins / orogenic gold | Fault zones in deformed belts | Au, Ag, Sn, W |
| Sedimentary / chemical | Basins with appropriate water chemistry | Fe (banded iron), Mn, phosphate |
| Evaporites | Arid, closed or restricted basins | halite, gypsum, potash, Li brines |
| Placers | Rivers and beaches downstream of sources | Au, Sn, Ti, diamonds |
| Residual weathering | Intense tropical weathering | bauxite (Al), lateritic Ni |
| Ice and volatile deposits | Cold traps, permafrost, polar caps | water ice, CO₂ ice |

- **Groundwater and aquifers** come from permeability, climate and topography. They matter for mining, survival scenarios and karst.
- **Biology is out of scope.** Some deposits on Earth depend on life: coal, oil and gas, much limestone, and banded iron formations (oxygen history). These modules take an explicit **"biosphere input" parameter** (none / simple / Earth-like) instead of pretending to simulate life. A lifeless exoplanet then correctly lacks coal.

## 7. Process modules (global and regional)

Each is a `Process` with a reference implementation and declared regime applicability. Where two versions are listed, v1 is built first and the interface is kept ready for v2.

### 7.1 Interior and tectonics

- **Regime selection** from internal heat, size, and volatiles: mobile-lid (plate tectonics), stagnant-lid, episodic, or ice-shell tectonics.
- **Plate tectonics:**
  - **v1: kinematic snapshot.**
    - Spherical Voronoi plates with Euler poles.
    - Boundaries classified as subduction, collision, rift/ridge or transform.
    - Outputs: uplift, crust type, thickness, age.
  - **v2 (target): time-stepped plate evolution** in the spirit of Cortial et al. 2019: subduction, collision, rifting and accretion over geological time. This also produces the **deformation history** the subsurface needs (folds, faults, metamorphism, §8.1).
- **Magmatism:** arcs, ridges, hotspots and plumes, flood basalts, intrusions. Each produces composition according to setting (§6.2).
- **Isostasy and flexure:** elevation responds to crust thickness, loads and erosional unloading.
- **Impact cratering:** the dominant process on airless and old surfaces. It produces craters, ejecta blankets and regolith, and resets surface age.

### 7.2 Landscape evolution

The terrain-realism engine runs as uplift + erosion + deposition co-evolution over geological time (as shown at terrain scale by Cordonnier et al. 2016), with composition-aware parameters (§6.3).

- Depression handling: Priority-Flood (Barnes et al. 2014).
- Fluvial incision: stream power law with the implicit O(n) solver of Braun & Willett 2013 (FastScape approach).
- Sediment transport and deposition: e.g. Yuan et al. 2019, extended to carry composition and sort by grain size.
- Hillslopes: nonlinear diffusion, landslides above critical slope.
- Glacial erosion and deposition: U-valleys, cirques, fjords, moraines.
- Coastal processes: wave erosion, cliffs, beaches, spits.
- Aeolian processes: wind erosion, dunes, loess. These are essential for desert and Mars-like worlds.
- Chemical and physical weathering (§6.3), soil formation.
- **Outputs:** elevation, river graph (discharge, width, gradient), lakes, sediment and soil thickness and composition, surface age, erosion rates, new stratigraphic layers.

### 7.3 Climate (baked, long-term)

- **v1: energy balance plus moisture transport.**
  - Insolation from orbit, tilt and season.
  - Temperature from radiation balance, lapse rate and surface heat capacity.
  - Parameterized circulation (scaled by rotation rate and planet size, not hardcoded for Earth).
  - Moisture or other condensable-fluid transport, orographic precipitation, rain shadows, simple ocean heat transport.
- **v2 (target): idealized dynamical core** on the sphere with simple moist physics, so circulation emerges from parameters (slow rotators, tidally locked worlds, thick or thin atmospheres).
- **Coupling:** climate drives weathering and erosion rates. Terrain and surface albedo feed back into climate. The two iterate across geological stages.
- **Outputs:** seasonal temperature, precipitation, wind, snow and ice cover, permafrost, plus a climate/biome classification. The biome classification is purely physical; "what grows there" is out of scope beyond a simple optional vegetation-cover proxy.

## 8. Subsurface and volumetric structure

### 8.1 3D geology

Mining and voxel games need the inside of the planet, not just its skin. The approach follows standard implicit geological modeling:

- **Stratigraphic columns:** each regional/local column holds an ordered list of layers (material, composition, thickness, age, grain size) built by deposition, erosion (truncation), compaction and lithification over the simulated history.
- **Implicit 3D structures** layered on top, each a deterministic function:
  - faults with offsets;
  - folds (deformation fields from tectonic history);
  - intrusions (plutons, dikes, sills);
  - veins and ore bodies (§6.5);
  - karst and lava-tube networks;
  - aquifers and the water table;
  - permafrost and ice lenses.
- **Deep structure:**
  - crust/mantle boundary and geotherm (temperature rises with depth);
  - for consumers that dig very deep, a simplified radial model of mantle and core.
- **`material_at(point)`** evaluates columns + structures + edit layer, giving the material, its mineral composition, physical properties, temperature and water saturation at any 3D point.

### 8.2 Caves, overhangs and cliffs

- **Representation:** heightfield where the surface is single-valued. Where 3D is needed (or always, for voxel consumers), a density/SDF field derived from §8.1 plus volumetric features.
- **Meshing (for mesh consumers):** Transvoxel (Lengyel) for LOD seams, or Dual Contouring for sharp rock. Voxel consumers get the voxel data directly.
- **Geology-driven caves:**
  - karst in soluble rock with water flux;
  - lava tubes in basaltic flows;
  - sea caves and arches at wave-attacked cliffs;
  - talus caves;
  - ice caves.

  All are deterministic spline/graph networks per region, so they stay consistent across chunks.
- **Overhangs:** resistant cap-rock over weak rock, undercut river banks and sea cliffs, glacially plucked faces. These come out of the composition model naturally.

## 9. Weather and runtime time evolution

- Climate (§7.3) is the long-term statistical state. Weather is the time-evolving state around it, on a runtime clock (day/night, seasons).
- **v1:** a coarse atmospheric model on the sphere grid (wind, temperature, humidity, pressure, clouds, precipitation, fronts), nudged toward climatology for stability. It is deterministic given seed + time, which RL reproducibility needs.
- **v2:** the climate v2 dynamical core run forward, optionally accelerated by a learned emulator trained on our own simulator (§10.3).
- **Hazards and surface state as queryable fields:**
  - storms, extreme temperatures;
  - flood stage on rivers;
  - snow cover;
  - slope-stability risk (from slope, material and saturation);
  - dust storms on arid worlds.

## 10. Neural networks: optional, only where they clearly help

Nothing in the engine requires ML. Every module has a physics/procedural reference implementation. A learned backend is added only if it **measurably** beats the reference on the §11 metrics, or makes something feasible that otherwise isn't.

### 10.1 Rules for any learned component

1. Physics and geology decide what happened. Learned models add detail or speed only.
2. Learned models are conditioned on process fields (uplift, composition, climate, drainage) and planet parameters, so their output is explained by the simulation.
3. Hard constraints are enforced after each learned step: drainage consistency, conservation, sea level, coarse elevation.
4. Each learned model declares a **validity domain** (the planet parameters it was trained on). Outside that domain the engine falls back to the reference backend automatically and reports it.
5. Learned models must be deterministic for a given hardware and model version, and their outputs are cached (§12).

### 10.2 Most promising candidate: terrain detail amplification

- A conditional hierarchical diffusion model could turn regional fields into high-resolution elevation.
- **Closest existing work:** *Terrain Diffusion / InfiniteDiffusion* (Goslin, SIGGRAPH 2026, arXiv 2512.08309). It is seamless, seed-consistent and random-access, and runs at interactive speed. It is trained on Earth elevation, bathymetry and climate data.
- **Its limitations for us:**
  - it is flat rather than spherical;
  - it works on windows, not points;
  - it is Earth-only, so it would pull other planets toward Earth;
  - it has no river-consistency guarantee.
- **Plan:** build the procedural/physical detail synthesis first. Revisit diffusion only if the §11 metrics show a clear gap, and then condition it on our fields and enforce constraints. Additional training data from Mars and lunar elevation models could reduce Earth bias. Dataset licenses must be checked first.

### 10.3 Other candidates (later, evidence-driven)

- **Climate and weather emulators.** Sphere-native architectures are proven on Earth: GraphCast (arXiv 2212.12794) and SFNO (arXiv 2306.03838). But a 2026 study (MarsCast, arXiv 2608.05054) found an Earth-trained model failed on Mars without retraining on Mars data. So any emulator here must be trained on **our own simulator** across many planet types. The likely benefit is speed for runtime weather, not added realism.
- **Erosion surrogates** for regional refinement: research-grade, again trained on our own solver output.
- **Parameter calibration** to match real-world statistics: gradient-free search first, no ML required.

### 10.4 Not planned for ML

Tectonics, composition, ore formation, stratigraphy and caves stay process-based. They are where geological understanding and explainability matter most, and where training data is scarce or Earth-biased.

## 11. Validation: measuring realism

Validation runs automatically for every generated planet; Earth-like presets are compared against real-Earth references.

- **Topography:**
  - hypsometry (bimodal on plate-tectonic worlds);
  - slope and curvature distributions by climate and lithology;
  - power spectrum and self-affinity.
- **Drainage:** Hack's law, Horton/Strahler ratios, drainage density, river profile concavity.
- **Climate:** latitudinal temperature profile, precipitation patterns, climate-zone area fractions.
- **Composition and geology:**
  - crustal elemental abundances vs. bulk composition;
  - lithology area fractions;
  - sediment volume budgets;
  - ore deposit types only in geologically valid settings, with grade–tonnage distributions in plausible ranges.
- **Invariants:** mass and element conservation, drainage reaches sinks, no NaN/unbounded values, edit-layer conservation.
- **Determinism:** identical outputs across runs, chunk orders, thread counts and query patterns.
- **Non-Earth sanity checks:** Mars-like presets have no fluvial activity without liquid water, airless presets are dominated by craters and regolith, tidally locked climates are asymmetric.

## 12. Scalability, efficiency and determinism

- Solvers are written against `SphereGrid`, so resolution scales by grid level.
- Local stencil processes parallelize on CPU threads and later the GPU. The global ones (flow accumulation, Priority-Flood) have known parallel algorithms (Braun & Willett 2013; Barnes, arXiv 1606.06204).
- Regional and local data are generated on demand per query and cached in `PlanetStore`. The full planet never exists at full resolution.
- Fidelity profiles trade quality for speed explicitly. `preview` is the No Man's Sky / RL-reset path.
- Composition fields are **sparse** (a few dominant minerals per cell plus trace-element fields only where relevant) to keep memory manageable.
- **Determinism:**
  - integer-hashed seeds, fixed-order reductions in parallel code, f64 reference paths;
  - GPU and learned backends are validated against the CPU reference.
  - Where bit-exactness across hardware can't be guaranteed (GPU float differences), the engine says so. Consumers that need bit-exactness (RL, multiplayer) can force the CPU reference path or use cached results.

## 13. Milestones

Each ends in something visible and measurable:

1. **Foundation.**
   - Rust workspace, core abstractions (`SphereGrid`, `Field`, `Process`, `Pipeline`, `PlanetStore`).
   - Geodesic grid.
   - `MaterialDatabase` schema with a starter set of minerals and materials.
   - CLI, map export, Python bindings.
   - Determinism and conservation test harness.
2. **Planet formation and tectonics v1.**
   - Bulk composition → differentiation → crust types.
   - Regime selector; plates, boundaries, uplift; lithology and mineral composition fields.
   - Earth-like, Mars-like and airless presets in tests.
3. **Landscape evolution, composition-aware.**
   - Priority-Flood, fluvial erosion, hillslopes, sediment transport carrying composition, deposition into stratigraphic columns.
   - First validation report.
4. **Climate v1 and weathering.** Energy balance, moisture transport, chemical/physical weathering, soils, glacial and aeolian processes, climate↔erosion coupling.
5. **Subsurface and query API.**
   - Stratigraphic columns + implicit structures, `material_at`, voxel chunk export, `EditLayer`.
   - Physical property records.
   - First consumer test: a minimal voxel export and a robotics-sim heightfield export.
6. **Regional refinement.** Processes re-run on regions at higher resolution, consistent with the global level.
7. **Ore deposits and groundwater.** Deposit modules, aquifers, `find_deposits`.
8. **Volumetric features.** Geology-driven caves, overhangs, meshing.
9. **Weather and runtime clock.** Weather v1, hazards, time-lapse `History` for education.
10. **Upgrades, evidence-driven.** Tectonics v2, climate v2, impact cratering at scale, optional learned backends where §11 shows a real gap.

### 13.1 Milestone 1 status (implemented)

Done:

- Workspace: `planet-core`, `planet-cli` (binary `planet`), `planet-py` (module `planetsim`).
- Geodesic icosahedral grid behind the `SphereGrid` trait.
- Typed fields with SI dimensions and sparse mineral composition.
- TOML material database with overlays and a content hash.
- Planet configs and presets.
- Pipeline with content-hash caching, output validation and conservation checks.
- Zarr v3 `PlanetStore` (readable by zarr-python; checked in tests).
- Map, globe and 16-bit exports.
- Determinism tests across thread counts, plus golden checksums.

Deviations and gaps against the plan above:

- **Placeholder processes.** Terrain is a placeholder noise process (`core.test_noise`) and lithology is assigned from elevation (`core.test_lithology`). The only physical process is conservative diffusion. Both placeholders are to be replaced in milestone 2.
- **Not started:**
  - the C ABI crate;
  - `WorldQuery` and region queries (milestone 5);
  - the viewer app (images are exported instead);
  - a cube-sphere grid.
- **Grid build** is single-threaded and memory-heavy at level ≥ 9 (level 9: ~4.5 s; the full run peaks at ~1.65 GB). It needs work before level 10 or higher.
- **Cross-platform bit-identical output** is designed for (libm, fixed-order sums) but has only been verified on macOS arm64.

## 14. Known hard problems and risks

- **Cross-scale consistency** of rivers, strata, faults and ore bodies from 50 km down to 1 m. This is the central technical risk.
- **Composition model scope.** Mineral tracking can explode in complexity. A curated mineral set with rule-based assemblages is the plan, but the right granularity (how many minerals, what texture parameters) will take iteration. Full thermodynamic modeling is deliberately deferred.
- **Ore realism vs. abundance.** Realistic deposits are rare and small. That is correct, but some consumers (games) may want them more common. This is handled by consumer-side parameters (an "abundance multiplier"), clearly labeled as departing from realism.
- **Stratigraphy over geological time** at regional resolution is memory- and compute-heavy. It needs compact column encoding.
- **Time-stepped tectonics** (v2) and a **dynamical climate core** (v2) are each large efforts.
- **Determinism across hardware** with GPU backends.
- **Preview-profile speed:** seconds per planet with *meaningful* realism needs careful profiling of which processes can be cheapened.
- **Scope creep from consumers.** Biology, economy, agents and physics simulation are out of scope (§15), even when a use case wants them.

## 15. Out of scope

- Rendering beyond the inspection viewer.
- Gameplay, economy, agents, RL environment logic, robot physics (consumers build these on top).
- Biology and ecosystems, beyond an explicit "biosphere input" parameter and an optional simple vegetation-cover proxy.
- Irregular (non-spheroidal) bodies, for now.
- Full thermodynamic phase-equilibrium mineralogy, for now.

## 16. References (verified)

- Cordonnier, Braun, Cani, Benes, Galin, Peytavie, Guérin. *Large Scale Terrain Generation from Tectonic Uplift and Fluvial Erosion.* Computer Graphics Forum 35(2), 2016. doi:10.1111/cgf.12820
- Cortial, Peytavie, Galin, Guérin. *Procedural Tectonic Planets.* Computer Graphics Forum 38(2), 2019. doi:10.1111/cgf.13614
- Braun & Willett. *A very efficient O(n), implicit and parallel method to solve the stream power equation governing fluvial incision and landscape evolution.* Geomorphology 180–181, 2013.
- Yuan et al. *A New Efficient Method to Solve the Stream Power Law Model Taking Into Account Sediment Deposition.* JGR Earth Surface 124, 2019.
- Barnes, Lehman, Mulla. *Priority-Flood: An Optimal Depression-Filling and Watershed-Labeling Algorithm for Digital Elevation Models.* Computers & Geosciences 62, 2014. arXiv:1511.04463
- Barnes. *Parallel Priority-Flood Depression Filling for Trillion Cell Digital Elevation Models on Desktops or Clusters.* arXiv:1606.06204
- Goslin. *InfiniteDiffusion: Bridging Learned Fidelity and Procedural Utility for Open-World Terrain Generation.* SIGGRAPH 2026. arXiv:2512.08309
- Lam et al. *GraphCast: Learning skillful medium-range global weather forecasting.* arXiv:2212.12794
- Bonev et al. *Spherical Fourier Neural Operators: Learning Stable Dynamics on the Sphere.* arXiv:2306.03838
- Carroll et al. *MarsCast: Transfer Learning of AI Weather Foundation Models to Planetary Atmospheres.* arXiv:2608.05054
- Lengyel. Transvoxel algorithm (PhD thesis, UC Davis, 2010). Not re-verified.

Composition, mineralogy and ore-deposit modeling references are still to be gathered and verified before milestone 2.

## 17. Decisions

**Made:**

- **Rust core** with a C ABI, Python bindings, and a CLI.
- **Neural networks are optional**, added only with measured benefit.
- **The engine simulates the planet only.** Consumers build applications on top.

**Open (recommended defaults in bold):**

1. **Material database format.** *(Milestone 1 implements the recommended default: TOML files with schema version 1. It can still be changed.)* **Versioned data files (e.g. TOML/RON) loaded at runtime, with a schema the engine validates.** Users can add minerals, materials and deposit types without recompiling.
2. **Development planet scale.** **Configurable radius; develop at ~1,000 km with coarse grids**, test at Earth size periodically.
3. **First consumer integration to validate the query API.** **A voxel chunk export plus a Python heightfield/material export for robotics simulators.** Together these cover the block-game and RL use cases, the two that stress the API most differently.
4. **Collaboration and licensing.** Several people and projects will build on this. A license and a public-API stability policy should be chosen before external users depend on it.

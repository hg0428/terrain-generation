# Planetary Simulation Engine — Approach

Status: **revision 4. Milestone 1 (foundation) implemented: see §13.1 and the README.**

**Under revision (2026-12-13):** [world_at_every_scale.md](world_at_every_scale.md) (draft) replaces:
- §2's discrete global/regional/local levels with one continuous scale;
- the `level` argument in §3.1 with a footprint;
- milestone 6 in §13;
- part of §15 (habitat and vegetation aggregates become engine outputs).

Where the two disagree, the draft states the intended direction.

What changed in revision 4:

- **Anticipated use cases** (§1.1): synthetic remote sensing, landing-site and traverse planning, worldbuilding tools, strategy/4X games, multiplayer servers, star systems and moons, coupled ecosystem simulations, exoplanet observation. No one has committed to these yet; they are listed for the requirements they add.
- **New requirements** (§1.2 items 10–19): world stability across engine versions, steerable generation, geometric queries, observables, runtime events, external processes, system context, shared edit layers, aggregation onto tilings, provenance on every output.
- These are threaded through the architecture (§3.1), parameters (§5), properties (§6.4), runtime (§9), validation (§11), milestones (§13.3), risks (§14), scope (§15) and open decisions (§17, items 5–8). Nothing in the code changed.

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

#### Anticipated use cases

No one has committed to building these yet. They are listed because each adds a requirement that the known use cases don't, and several of those requirements shape the core design, so they are cheaper to plan for now than to retrofit.

| Use case | What it needs from the engine beyond the known use cases |
|---|---|
| **Synthetic remote sensing** (planetary science, ML datasets, orbital scouting for the exoplanet RL agents) | <ul><li>Observable fields derived from composition, structure and climate: multispectral reflectance, thermal inertia and emission, radar roughness, gravity anomalies from the density structure, and magnetic anomalies where magnetization is modelled.</li><li>Ground truth paired with every observable, so datasets come labelled.</li></ul> |
| **Landing-site and traverse planning** (rover training, mission-planning education) | <ul><li>Geometric queries: line of sight, horizon profiles, ray intersection with the terrain.</li><li>Solar illumination over time, including permanently shadowed regions near the poles.</li><li>The inputs a traverse-cost map needs (slope, roughness, bearing strength, traction). The consumer defines the cost function.</li></ul> |
| **Worldbuilding and design tools** (authors, tabletop, game designers) | <ul><li>Generation steered by constraints or sketches ("a mountain range here", "an inland sea there", "this region arid").</li><li>The simulation fills in everything else so it stays geologically consistent with the constraints, and reports where a constraint conflicts with the physics instead of silently breaking it.</li></ul> |
| **Strategy and 4X games** (hex or tile maps) | <ul><li>Aggregation of cells onto a gameplay tiling: dominant material, resources, climate class, mean elevation.</li><li>The geodesic grid is already hexagonal plus 12 pentagons, so a grid level can serve directly as the tiling.</li></ul> |
| **Multiplayer and persistent-world servers** | <ul><li>Edit-layer deltas that can be serialized and synced to clients.</li><li>Concurrent edits from several clients, with a defined conflict policy.</li><li>Server-authoritative queries. Networking itself is the consumer's job.</li></ul> |
| **Star systems, moons and space sims** | <ul><li>Context from other bodies: a moon's orbit around its host planet, tidal heating and tidal locking, eclipses, light reflected from the host.</li><li>Several bodies generated with shared, consistent system parameters.</li></ul> |
| **Coupled ecosystem and agent simulations** (a consumer's own vegetation, ecology or civilization model) | <ul><li>External processes, written outside Rust (Python, C ABI), that read and write fields inside the pipeline, with the same declarations, caching and conservation checks as built-in processes.</li><li>For example, a vegetation model that changes erosion rates and albedo.</li></ul> |
| **Exoplanet observation and habitability what-ifs** (education, astrobiology) | <ul><li>Whole-planet outputs: disk-averaged albedo and thermal emission, light curves over rotation and season, observable surface and climate fractions.</li><li>These are reductions over fields the engine already has.</li></ul> |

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

These come mainly from the anticipated use cases. Items 10 and 19 also matter to every known one.

10. **World stability across engine versions.** A saved world must stay the same after the engine is upgraded, because games and RL benchmarks depend on it. This matters most once regional and local detail is generated on demand: a newer engine filling in a new region next to regions made by an older one would leave seams. Each world pins the engine and process versions it was made with, and the engine either keeps those versions runnable or refuses to extend the world and says why. Moving a world to a new version is an explicit, reported migration, never a side effect.
11. **Steerable generation.** Consumers can give constraints (sketches, masks or target fields such as "uplift here", "ocean here", "arid here") that processes take as inputs. Constraints steer the simulation; they don't paint over it. The engine reports how well each constraint was met and where it conflicts with the physics.
12. **Geometric queries.** Ray intersection with terrain, line of sight, horizon profiles, and solar illumination over a time span. These are needed for traverse planning, sensors and shadowed cold traps.
13. **Observables.** Derived fields showing what an instrument would measure (spectral reflectance, thermal emission, radar roughness, gravity and magnetic anomalies), plus whole-planet reductions (disk-averaged albedo, light curves). The engine provides the physical quantities. Instrument models, noise and imagery are the consumer's job (§15).
14. **Runtime events.** Impacts, eruptions, floods and changes in climate forcing can be injected on the runtime clock. A world's runtime state is deterministic given seed, config and the ordered event list, so replays and RL episodes reproduce exactly.
15. **External processes.** Processes written outside Rust (Python, any C-ABI language) register through the same `Process` contract: declared inputs and outputs, parameters, conservation laws. They get the same caching and validation. The engine records a stage's determinism as unknown unless its process declares it, and reports that.
16. **System context.** A planet or moon can be placed in a star system: its orbit around a host body, tidal heating, tidal locking, eclipses, and light from other bodies. Several bodies can share one system description.
17. **Shared edit layers.** Edit deltas can be serialized and merged in order, with a defined conflict policy for concurrent edits from several clients. Transport and networking are the consumer's job.
18. **Aggregation onto tilings.** Fields can be reduced onto a consumer-defined tiling (a coarser grid level, hexes or regions) with declared rules (mean, dominant category, sum of a resource).
19. **Provenance and validity on every output.** Each field states how it was produced (physical process, procedural placeholder, learned model, user constraint, external process) and whether its inputs were inside the process's validity domain. Research and education users need this to know what to trust. The stage records already hold part of it.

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
  - declares how it moves mass and composition, so conservation can be checked automatically;
  - declares its provenance class (physical, procedural, learned, external) and whether it is deterministic;
  - can take optional **constraint** inputs (§1.2 item 11) and report how well it met them.

  Processes can be native Rust or **external** (Python, or any language through the C ABI). External processes register through the same contract and get the same caching and checks.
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
  - `raycast(origin, direction)` / `line_of_sight(a, b)` / `horizon(point)`
  - `illumination(region, time_span)`: direct sunlight fraction and insolation, including permanent shadow
  - `observables(region, quantities)` and whole-planet reductions such as `disk_average(quantity, viewing_geometry, time)`
  - `aggregate(tiling, fields, rules)`: reduce fields onto a consumer's tiling

  Every result carries provenance and validity (§1.2 item 19).
- **`EditLayer`**: sparse, persistent, mass-conserving deltas (removed and added material, with composition) over the generated base. It is serializable and mergeable, and queries can see "base" or "edited". Deltas are ordered, so several clients' edits merge deterministically under a declared conflict policy.
- **`EventLog`**: the ordered list of runtime events (impacts, eruptions, floods, forcing changes) applied on the runtime clock. Seed + config + event log fully determine runtime state.
- **`SystemContext`**: the star system a body sits in (host star, host planet for a moon, sibling bodies). It supplies insolation, tides, eclipses and reflected light to processes. A lone planet around a star is the simplest case.
- **`PlanetStore`**: chunked, hierarchical on-disk storage shared by every tool. Each world records the engine and process versions it was generated with. Regions generated later use those same versions or are refused with a reason (§1.2 item 10).

### 3.2 Components (Rust workspace)

- **`planet-core`:**
  - grids, fields, the material database, the pipeline, process modules, samplers, query, edit layer, store;
  - f64 geometry and integer-hashed seeds;
  - no rendering, no engine dependency.
- **`planet-ffi`:** a stable, versioned C ABI. It is also the route for registering external processes from other languages.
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
- **System context** (optional): host star, host planet and orbit for a moon, sibling bodies. Tidal heating, tidal locking and eclipses are derived from it when given.
- **Constraints** (optional): sketches, masks or target fields that steer generation (§1.2 item 11).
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

**Observables** (§1.2 item 13) are built from these properties together with structure and climate:
- multispectral reflectance from mineral mixture, grain size and surface state (frost, dust, wetness);
- thermal emission and thermal inertia from thermal properties and the runtime temperature;
- radar roughness from local relief statistics;
- gravity anomalies from the 3D density structure (§8.1);
- magnetic anomalies only where magnetization is modelled, otherwise reported as unavailable.

They are physical quantities at the surface or top of the atmosphere. Instrument response, noise and image formation belong to the consumer.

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
- **Runtime events** (§1.2 item 14): impacts, eruptions, floods and forcing changes (e.g. a step change in greenhouse gases or stellar flux) are entries in the `EventLog`. Each event type is a process that edits fields and, where it moves material, the edit layer, with conservation checks. Runtime state is deterministic given seed + config + event log, so an RL episode or a classroom scenario replays exactly.
- **Illumination over time** (§1.2 item 12) comes from the runtime clock, the orbit and `SystemContext`, plus terrain shadowing, which gives day/night, seasons, eclipses and permanently shadowed regions.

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
- **Stability across versions:** reference worlds saved by each release are reopened and extended by the next one. Their existing data must be unchanged, and newly generated regions must join without seams or be refused (§1.2 item 10).
- **Constraints:** every steered run reports how closely each constraint was met and which physical checks it strained; the rest of this section must still pass.
- **Event replay:** the same event log gives identical runtime state, whatever the query pattern.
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

- **Placeholder processes.** Terrain is a placeholder noise process (`core.test_noise`) and lithology is assigned from elevation (`core.test_lithology`). The only physical process is conservative diffusion. Both placeholders were replaced in milestone 2 (§13.2).
- **Not started:**
  - the C ABI crate;
  - `WorldQuery` and region queries (milestone 5);
  - the viewer app (images are exported instead);
  - a cube-sphere grid.
- **Grid build** was single-threaded and memory-heavy at level ≥ 9 (level 9: ~4.5 s; the full run peaked at ~1.65 GB). The build was made parallel and ~11–17× faster in milestone 2, with bit-identical output. Memory remains a concern.
- **Cross-platform bit-identical output** is designed for (libm, fixed-order sums) but has only been verified on macOS arm64.

### 13.2 Milestone 2 status (implemented, not committed)

[milestone2.md](milestone2.md) is the full record: what each stage does, how it compares with Earth, Mars and the Moon, and what is wrong.

**Done:**

- differentiation; tectonic regime; kinematic tectonics; isostasy with plate cooling and flexure;
- crust lithology; surface history (impacts with crustal thinning, ejecta mixing and rays; hydrostatically limited flood lava); space weathering and reflectance; ocean; crust budget;
- planet-wide value fields; the `MapSum` and `ScalarBalance` conservation laws;
- reference compositions, and `[stage_params]` overrides.

**Deviations from the plan above:**

- **Steerable-generation constraint inputs for tectonics** (requirement 11) are not designed yet. Neither is the provenance/validity extension (requirement 19).
- **Version pinning** (requirement 10) is unchanged from milestone 1.
- **System context** (host body, requirement 16) is not in the config schema.
- **Impact cratering moved from item 10 into milestone 2**, at the user's request. It is a first version: serial, with lunar crater sizes for every body.

### 13.3 Where the anticipated requirements land

The requirements added in revision 4 (§1.2 items 10–19) fit into the milestones above as follows. The items whose milestone is marked "design now" have no feature work yet. They are interfaces that are cheap to get right early and expensive to retrofit.

| Requirement | Milestone | Why there |
|---|---|---|
| 10. Version stability | Version pinning in the world manifest: 2, **design now**. Refusing or migrating on extension: 6. | Worlds already record versions. The policy has to exist before on-demand regions (milestone 6) can mix versions. |
| 11. Steerable generation | Constraint inputs on tectonics: 2, **design now**. On landscape and climate: 3–4. | Tectonics is the first process a sketch would steer. Its interface should accept constraints from the start. |
| 12. Geometric queries | 5, with `WorldQuery`. Illumination over time: 9. | Needs the query API; time-varying illumination needs the runtime clock. |
| 13. Observables | 5 for surface observables; gravity anomalies after the subsurface density model (5). Disk averages: 9. | Built from property records and the 3D structure. |
| 14. Runtime events | 9, with the runtime clock. | |
| 15. External processes | Python registration: 2–3. C ABI registration: with `planet-ffi`. | The `Process` contract is still young and easy to open up now. |
| 16. System context | 2 for the config schema (host body, orbit around it). Tides, eclipses, reflected light: 4 and 9. | Moon presets need it as soon as formation and climate depend on orbit. |
| 17. Shared edit layers | 5, as part of the `EditLayer` design. | Ordering and the conflict policy are part of the delta format. |
| 18. Aggregation onto tilings | 5, with `WorldQuery`. | Grid levels already give a hexagonal tiling. |
| 19. Provenance and validity | 2, **design now**, extending the existing stage records. | Every later process should declare it from the start. |

## 14. Known hard problems and risks

- **Cross-scale consistency** of rivers, strata, faults and ore bodies from 50 km down to 1 m. This is the central technical risk.
- **Composition model scope.** Mineral tracking can explode in complexity. A curated mineral set with rule-based assemblages is the plan, but the right granularity (how many minerals, what texture parameters) will take iteration. Full thermodynamic modeling is deliberately deferred.
- **Ore realism vs. abundance.** Realistic deposits are rare and small. That is correct, but some consumers (games) may want them more common. This is handled by consumer-side parameters (an "abundance multiplier"), clearly labeled as departing from realism.
- **Stratigraphy over geological time** at regional resolution is memory- and compute-heavy. It needs compact column encoding.
- **Time-stepped tectonics** (v2) and a **dynamical climate core** (v2) are each large efforts.
- **Determinism across hardware** with GPU backends.
- **Preview-profile speed:** seconds per planet with *meaningful* realism needs careful profiling of which processes can be cheapened.
- **Steering vs. physical consistency.** A user can sketch something the physics would never produce, such as a mountain range with no tectonic cause. Constraints have to bend the simulation without breaking conservation or drainage. Reporting conflicts is the fallback, but some sketches will simply not be achievable consistently.
- **Version stability vs. improvement.** Keeping old process versions runnable for every saved world gets more expensive with each release. A support window will be needed, and its length is a policy choice.
- **External processes and determinism.** The engine can't guarantee that consumer-written processes are deterministic or conserve mass. It can check conservation and mark the provenance, but determinism of external code is only as good as that code.
- **Scope creep from consumers.** Biology, economy, agents and physics simulation are out of scope (§15), even when a use case wants them. The anticipated use cases (§1.1) widen the pull further, toward sensor simulation, networking and design tools.

## 15. Out of scope

- Rendering beyond the inspection viewer.
- Gameplay, economy, agents, RL environment logic, robot physics (consumers build these on top).
- Biology and ecosystems, beyond an explicit "biosphere input" parameter and an optional simple vegetation-cover proxy.
- Instrument models: sensor response, noise and image formation. The engine provides observable physical quantities (§6.4).
- Networking and transport for multiplayer. The engine provides serializable, mergeable edit deltas (§3.1).
- Design-tool user interfaces for sketching constraints. The engine accepts constraints as data (§5).
- Ecology, vegetation dynamics and civilizations as built-in processes. Consumers can couple their own through external processes (§1.2 item 15).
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
4. **Collaboration and licensing.** The final snapshot is available under [MIT](../LICENSE-MIT) or [Apache 2.0](../LICENSE-APACHE). The public API remained experimental when development ended.
5. **World version-stability policy** (§1.2 item 10). **Pin versions per world. Keep old process versions runnable for a declared support window, and offer explicit, reported migration after that.** Alternatives: keep every version forever (more costly with each release), or never extend old worlds (simple, but breaks streaming consumers).
6. **How strongly constraints bind** (§1.2 item 11). **Soft by default: processes weight constraints and report the residual. Hard constraints are opt-in, per constraint, and the run fails if one can't be met consistently.**
7. **Edit-layer conflict policy** (§1.2 item 17). **Deltas are applied in a single agreed order. A delta that removes material no longer present (two players mining the same ore) is rejected and reported, so merges always conserve mass.** Richer policies (locks, per-region ownership) are left to consumers on top.
8. **External-process interface** (§1.2 item 15). **Python first (callbacks on NumPy views of fields), then the C ABI.** The open question is whether external processes may run inside cached, deterministic pipelines by default or only when they declare themselves deterministic.

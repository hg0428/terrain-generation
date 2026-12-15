# Planet record schema

Status: **draft 1, 2026-12-13. Nothing here is built.**
- This is the contract between the core simulation, which writes the record once, and the world function, which reads it ([world_at_every_scale.md](world_at_every_scale.md) §4–§5).
- The world function reads only what this document lists.
- The core simulation must fill every field that applies to the body, or declare it absent.

The schema version starts at 1. Any change that alters how a stored field is read bumps it.

## 1. Conventions

| Topic | Rule |
|---|---|
| Units | SI everywhere. Angles in radians. Azimuths clockwise from north, in the geological convention. |
| Time | **Age** is seconds before present, ≥ 0. **Present** is the end of the core simulation, which is also t = 0 on the game's runtime clock. |
| Frame | Body-fixed. z is the rotation axis (north by the right-hand rule), and x passes through longitude 0. It is the same frame as the renderer's body-fixed `Pose`. Positions in the record are unit vectors in this frame; latitude and longitude, where shown to people, are geocentric. |
| Elevation datum | Every height is metres above the **reference radius** `reference_radius_m`, measured radially, positive up. **Surface elevation** is the solid surface in the final state: after water loading and every process, and under water and ice it is the bed. **Sea level** is one global number in the same frame. There is no other datum. |
| Cell values | Area means over the record cell. The world function reads them only through the interpolation contract (§2), never as nearest-cell values. |
| Vectors | East and north components in the local tangent basis. |
| Categories | Labels from the vocabularies in this document, never free text. A new label is a schema change. |
| Materials and minerals | Ids from the material database. The record stores the database's content hash, and a mismatch on load is an error. |
| Absent | A field that does not apply to the body (rivers on an airless moon, climate without an atmosphere) is **omitted**, and listed in the manifest's `absent` list with a reason. It is never zero-filled. Zero means a real zero. |
| Unknown | Where the simulation cannot say, the value is omitted or NaN as declared per field, never guessed. A labelled stand-in (§9) is allowed, but only with its provenance class set to `stand_in`. |
| Stored or derived | **Stored** fields are versioned with the record. **Derived** quantities (§8) are computed by the world function and versioned with the generator. Nothing is both. |
| Precision | f64 for elevations, ages and positions. f32 is allowed for fractions, climate and rates. |

## 2. Grid, resolution and interpolation

- The record carries its own grid definition: kind (`geodesic_icosahedral`), level, cell count and grid checksum. The world function supports any level, so the record's level can change without touching the world function (design §11.8).
- **Resolved fields.** Each per-cell field is the cell mean of a field that is band-limited at the record's declared **`effective_resolution_m`** (manifest, §3): it carries no structure finer than that. What lies below is not in the record as values. Where a field has sub-resolution structure that matters (relief, for example), it is carried as statistics in a field of its own.
  - **Why.** Content at the grid's own scale cannot be read smoothly: any C1 reconstruction that reproduces the cell means of such content rings. Measured at up to 2 km on today's records (2026-12-13).
  - **Today's records meet this only in part** (§12). With a plate history, the tectonic state is assembled on the history's grid, and the output receives true cell means of it, so records at different levels now agree as means. But the assembled field still has steps narrower than the history spacing (continental slope, arcs, trenches), and landscape evolution runs on the output grid. See [record_convergence.md](record_convergence.md).
  - **How the resolution is established.** By generation at adjacent grid levels (invariant 8), not by inspecting one record.
- **Interpolation contract:**
  - the reconstruction is continuous with continuous first derivatives (C1) on the sphere;
  - for resolved fields, its area mean over each cell matches the stored value within a reported residual (conservative);
  - it is deterministic.

  The method is chosen when the world function is built. It is part of the generator version, not the record.

## 3. Manifest (planet-wide)

| Field | Meaning |
|---|---|
| `schema_version`, `generator_version`, `seed`, `config_hash`, `material_db_hash` | Identity. Same values give the same record, bit for bit. |
| `grid` | §2. |
| `effective_resolution_m` | Finest scale at which the per-cell fields are resolved (§2). |
| `reference_radius_m` | Elevation datum. |
| `mass_kg`, `surface_gravity_m_s2` | Gravity at the reference radius. |
| `rotation_period_s`, `obliquity_rad` | Spin. |
| `orbit` | Semi-major axis, eccentricity, period, and longitude of perihelion measured from the northern vernal equinox. |
| `star` | Luminosity (W) and effective temperature (K). |
| `age_s` | Body age. |
| `atmosphere` | Surface pressure, mean molar mass, mole fractions. Absent on airless bodies. |
| `surface_fluid` | Species, liquid density, freezing point, inventory. Absent without one. |
| `sea_level_m` | In the elevation datum. Absent without a global sea. |
| `biosphere` | `none`, `simple` or `earth_like`: an input parameter (approach.md §6.5). |
| `absent` | Fields omitted for this body, with a reason for each. |
| `provenance` | Per field: class (`simulated`, `assigned`, `adapter`, `stand_in`), producing stage and version, validity, notes (§9). |

## 4. Surface (per cell)

| Field | Kind, units | Meaning |
|---|---|---|
| `surface_elevation_m` | scalar f64, m | Solid surface above the reference radius (§1). |
| `ice_thickness_m` | scalar f32, m | Glaciers and ice sheets on the surface. Sea ice is climate (§6). Absent where no ice can form. |
| `surface_age_s` | scalar f64, s | Time since the surface was last renewed. |
| `crust_type` | categorical | `oceanic`, `continental`, `volcanic`, `anorthositic`, `ice`. |
| `tectonic_setting` | categorical | The vocabulary of `core.tectonics`: `ocean_basin`, `mid_ocean_ridge`, `trench`, `island_arc`, `continental_arc`, `orogen`, `rift`, … |
| `plate_velocity_m_s` | vector f32 | Present plate motion. Absent on stagnant-lid bodies. |
| `uplift_rate_m_s` | scalar f32 | Present rock uplift rate. |
| `erosion_rate_m_s` | scalar f32 | Present mean denudation rate. |
| `heat_flow_w_m2` | scalar f32 | Surface heat flow. |

## 5. Geology

### 5.1 Column (layered, per cell)

The column is **authoritative for everything above the Moho**. Crust thickness, loose cover, and the rock at any depth are all derived from it.

Each layer, bottom first, has:

| Attribute | Kind | Meaning |
|---|---|---|
| `thickness_m` | f64 > 0 | |
| `formed_youngest_s`, `formed_oldest_s` | f64 | Formation span. NaN only for layers whose formation the simulation did not record (`unrecorded` origin). Deposited layers must have them. |
| `origin` | vocabulary below | The environment or process that formed the layer. |
| `fractions` | f32 over members | Volume fractions over the column's members (`role:material`), summing to 1. The material ids already encode the rock the simulation chose (sandstone, not sand plus a flag). |
| `grain_size_m` | f32 | Median grain size. NaN for crystalline rock. |
| `peak_burial_m` | f32 | Deepest burial reached. Drives lithification and metamorphic grade on the simulation side; the world function reads it for weathering and fracture character. |
| `deposition_water_depth_m` | f32 | Water depth when deposited: 0 at the shoreline, NaN for subaerial or crystalline layers. |
| `deposition_temperature_k` | f32 | Surface temperature when deposited. NaN for crystalline layers. |

**Origin vocabulary:**
- **Crystalline:** `plutonic`, `volcanic`, `oceanic_crust`, `metamorphic`, `mantle`.
- **Deposited:** `fluvial`, `alluvial_fan`, `deltaic`, `lacustrine`, `shoreline`, `shallow_marine_clastic`, `carbonate_platform`, `reef`, `deep_marine`, `evaporite`, `aeolian`, `glacial`, `hillslope`, `volcaniclastic`.
- **Impact:** `impact_ejecta`, `impact_melt`, `regolith`.
- **`unrecorded`:** allowed only with provenance `stand_in` or `assigned`.

**The simulation chooses the rock.** The rules from environment and conditions to material (warm, shallow sea with little sand or mud coming in → limestone; a dune field → sandstone) run in the core simulation, and their result is stored. If the world function chose rock from the environment instead, a generator update would silently change the geology of saved worlds.

### 5.2 Structure (per cell)

| Field | Kind, units | Meaning |
|---|---|---|
| `bedding_dip_rad`, `bedding_dip_azimuth_rad` | scalar f32 | Mean bedding orientation of the upper column. |
| `fold_axis_azimuth_rad`, `fold_wavelength_m`, `fold_amplitude_m` | scalar f32 | Fold style. Amplitude 0 means unfolded. |
| `max_horizontal_stress_azimuth_rad` | scalar f32 | Orients joint sets, which the world function derives. |
| `fault_spacing_m` | scalar f32 | Typical spacing of faults below record scale. Absent where undeformed. |

### 5.3 Discrete features (tables)

Features smaller than a record cell that the simulation decides are stored as rows with exact positions, so the world function draws them where the simulation put them. Rows have stable ids. `position` is a body-frame unit vector (f64) in every table, the same representation as river paths.

| Table | Columns | Applies to |
|---|---|---|
| `craters` | id, position, diameter, age, depth, rim height, morphology, … (today's table) | Bodies with an impact record |
| `volcanoes` | id, position, kind (`shield`, `strato`, `cinder`, `caldera`), height, base radius, age of last activity, material | Volcanically active or recently active bodies |
| `faults` | id, polyline, kind (`normal`, `reverse`, `strike_slip`), slip, age | Deformed regions |
| `intrusions` | id, position, shape and size, material, age | Plutons, needed for granite exposures and 3D. Can come later |

## 6. Hydrology

### 6.1 Routing (per cell)

| Field | Kind | Meaning |
|---|---|---|
| `flow_receiver` | u32 index, or a sentinel for `sea`, `lake` or `sink` | The simulation's own routing, exported as computed. It is never re-derived from interpolated elevation, which would disagree with the simulation. |
| `water_body` | u32 | 0 = dry, 1 = world ocean, k ≥ 2 = lake k. The simulation's decision about which depressions hold sea, lake or nothing. |
| `drainage_area_m2` | scalar f64 | Area upstream, including the cell. |
| `discharge_m3_s` | scalar f32 | Mean annual discharge, from climate runoff. |
| `drainage_basin` | u32 | Id of the basin's terminal outlet. |

### 6.2 River graph (table)

The trunk network: every channel above a record-scale threshold on drainage area. Finer channels belong to the world function.

| Column | Meaning |
|---|---|
| `segment_id` | Stable. Assigned in a fixed order: by outlet cell index, then upstream depth-first in cell-index order. Same seed and inputs give the same ids, and rule 2 of the design keys tributaries on them. |
| `downstream_id` | Next segment, or none at a terminus. |
| `terminus` | `sea`, `lake:<id>` or `sink`. Set only at termini. |
| `path` | Points in the body frame, f64 unit vectors, including both ends. The world function's smooth curve through them is part of the generator version. |
| `bed_elevation_m` | One value per path point. Never increases downstream, junctions included. |
| `discharge_m3_s`, `drainage_area_m2`, `strahler_order`, `width_m` | At the downstream end. |

### 6.3 Lakes (table)

Columns: `lake_id`, `level_m` (in the elevation datum), `outlet_segment_id` or none, `closed` (no outlet). The shore is derived: it is where the true terrain meets `level_m`.

## 7. Climate (per cell; absent without an atmosphere, except `surface_temperature_k`)

- **Seasons are 12 bins of solar longitude Ls,** 30° each, with Ls = 0 at the northern vernal equinox.
  - With obliquity below 10⁻³ rad, the bins are measured from perihelion instead.
  - Values are bin means at 2 m above the cell's mean surface.
- **Elevation refinement.** The world function adjusts temperature for elevation with the cell's lapse rate.

| Field | Kind, units | Meaning |
|---|---|---|
| `air_temperature_k` | 12 × f32 | Bin mean. |
| `lapse_rate_k_m` | f32 | For elevation refinement. |
| `diurnal_range_k` | 12 × f32 | |
| `surface_temperature_k` | 12 × f32 | Skin temperature. Kept on airless bodies, as the only climate field. |
| `precipitation_kg_m2_s` | 12 × f32 | All phases. |
| `potential_evaporation_kg_m2_s` | 12 × f32 | |
| `relative_humidity` | 12 × f32 | |
| `cloud_fraction_low`, `cloud_fraction_high` | 12 × f32 each | |
| `wind_m_s` | 12 × vector f32 | At 10 m. |
| `weather_variability` | 12 × f32 | Standard deviation of daily surface pressure (Pa). The input for storm frequency in the runtime weather system. |
| `snow_water_equivalent_m` | 12 × f32 | At the end of each bin. |
| `sea_surface_temperature_k`, `sea_ice_fraction` | 12 × f32 | On ocean cells only, NaN elsewhere. |
| `permafrost` | bool | Ground frozen year-round below the active layer. |

## 8. Derived by the world function (never stored)

These are listed so nobody adds them to the record:
- water depth; coastline; lake shores;
- crust thickness and loose-cover thickness (from the column);
- exposed rock at any point;
- soil; habitat; vegetation aggregate; snow line;
- channels below the trunk threshold, channel width at fine scale;
- joint sets;
- every detail band.

## 9. Provenance

- Every field has a provenance entry in the manifest (§3).
- **Fields whose provenance varies by cell** carry a categorical `<field>_provenance` per cell. Example: `crust_age` is simulated for crust formed within the plate history's 500 Myr and assigned for older crust.
- **Classes:**
  - **`simulated`:** produced by a physical process inside its validity range.
  - **`assigned`:** set from an input or table, not simulated.
  - **`adapter`:** converted from another field by a stated rule.
  - **`stand_in`:** a labelled placeholder that a later stage will replace.

## 10. Size and load time

Estimated before compression, for a column of about 12 layers per cell:

| Group | Bytes per cell |
|---|---|
| Surface, routing, structure | about 200 |
| Climate (12 bins) | about 600 |
| Column | about 800 |
| **Total** | **about 1.6 KB** |

That is about 65 MB at level 6 and about 260 MB at level 7, with tables negligible. **Target:** load and index in ≤ 1 s from local disk, as part of the load-time budget. Zarr chunks with compression are expected to cut the size several times; this is to be measured.

## 11. Invariants (checked by `planet validate`)

1. **Fields are finite** where declared. Fractions lie in [0, 1]. Temperatures are > 0 K. Precipitation, discharge and areas are ≥ 0.
2. **The column's total thickness is > 0.** Formation ages lie within [0, `age_s`]. Within deposited layers, ages do not increase upward. Thrust stacking, which breaks this, is not modelled yet (§13).
3. **Routing:** `flow_receiver` is acyclic, and every path ends at the sea, a lake or a declared sink. Drainage area is the sum of upstream areas. Discharge increases downstream, except in closed basins and where water is lost to evaporation.
4. **River graph:** the segments form a forest whose termini match `terminus`. Bed elevation never increases downstream. At each path point, the bed lies at or below the stored surface of the cell containing it.
   - This check uses stored cell values only, so it does not depend on the generator.
   - That the bed lies below the *interpolated* surface is checked in the world function's own test suite, because interpolation belongs to the generator version.
5. **Lakes:** a lake's level is ≥ the bed at its outlet. Closed lakes have no outlet. Cells of lake k have mean surface ≤ its level.
6. **Absent fields** appear in `absent` with a reason, and no absent field is present zero-filled.
7. **Determinism:** the same identity (§3) gives a bit-identical record, segment ids included. This is checked by golden checksums.
8. **Resolution:** the same planet generated at adjacent grid levels converges. The finer record, restricted conservatively (area-weighted) to the coarser grid, agrees with the coarser record within a stated fraction of the field's RMS at the declared `effective_resolution_m`. This is valid only because both records hold true cell means. Point samples restricted this way measure their own within-cell variation, not disagreement. It is a check on the core simulation, run across generations rather than on one record.

## 12. Today's pipeline against the schema

What the slice's adapter does. The adapter runs `planet generate` from config and seed, then converts the result. It never reads saved scratch worlds.

| Schema field | Today | Adapter | Slice status |
|---|---|---|---|
| `surface_elevation_m`, `sea_level_m` | `elevation`, whose datum depends on the body: sea level with an ocean, otherwise the mean final surface. `ocean_info.sea_level_dry_m` is present only with an ocean | Take the reference radius as the dry frame's zero (the mean surface before surface history).<br>**With an ocean:** `surface_elevation_m = elevation + sea_level_dry_m` and `sea_level_m = sea_level_dry_m`. Checked: equals `elevation_eroded` exactly on land cells of a level-6 Earth-like world. Ocean floors sit about 1,050 m lower, from water loading.<br>**Without an ocean:** `surface_elevation_m = elevation_eroded`, and `sea_level_m` is absent. `elevation` would be wrong here, because it is re-centred on the final mean: on a level-6 airless moon the two differ by a constant 24.1 m (volume added by impacts and lava); on Mars-like, by 0 | adapter |
| `surface_age_s`, `crust_type`, `tectonic_setting`, `plate_velocity_m_s` | Same names | None | simulated |
| `crust_age` provenance | One value per cell up to 3.1 Gyr, beyond the 500 Myr history | Mark crust older than the history span `assigned` | adapter |
| `uplift_rate_m_s` | `recent_crust_thickening` over the plate history's hand-off window (`denudation_handoff_s`) | Isostatic surface uplift divided by the window length | adapter |
| `erosion_rate_m_s` | `eroded_thickness` over the 30 Myr landscape run | Mean rate | adapter |
| `heat_flow_w_m2` | Planet-wide `surface_heat_flux` only | Planet mean in every cell | stand_in |
| Column | `column` (inherited layers `unrecorded`; deposits `fluvial`, `lacustrine`, `marine`, `hillslope`) | `marine` → `shallow_marine_clastic` or `deep_marine` by deposition depth. No grain size, burial or deposition conditions yet (NaN) | adapter, partly stand_in |
| Structure | Missing | Flat bedding everywhere; in orogens a seeded dip, with its azimuth across the plate convergence direction | stand_in |
| `craters`, `volcanoes` | `craters`; `eruptions` and `hotspots` partly (lat/lon) | Map what exists. Convert lat/lon to body-frame unit vectors | adapter; `faults`, `intrusions` absent |
| Per-layer `grain_size_m`, `peak_burial_m`, deposition conditions | `LayeredField` has thickness, formation span, origin and fractions only | Extend `LayeredField` and its Zarr layout with optional per-layer attribute arrays | needs code |
| `flow_receiver`, `water_body` | Computed inside `core.landscape` (receivers, lakes, fill), not output. `ocean_info` says inland basins are not distinguished from the ocean | Expose them as landscape outputs, a small code change. Separate lakes from the ocean by connectivity | needs code |
| River graph, lakes table | Missing | Extract from the exposed routing | needs code |
| `discharge_m3_s` | Missing (no climate) | Drainage area × a uniform runoff | stand_in |
| Climate | Planet-wide `surface_temperature` only | Crude energy balance from latitude, season and elevation. Precipitation scales with saturation vapour pressure. Replaced by climate v1 | stand_in |
| `ice_thickness_m` | Missing | Absent | absent |
| Intermediates and duplicates (`elevation_dry`, `elevation_eroded`, `*_resurfaced`, `bedrock_material`, `*_info` records, `crust_thickness`) | Present | Not in the record. Crust thickness is derived from the column | — |

## 13. Open questions

1. **Record grid level** (design §11.8).
2. **Climate encoding:** 12 bins (chosen here for simplicity) or a few seasonal harmonics (smaller, smoother).
3. **Depressions smaller than a record cell:**
   - near a coast, the world function must decide whether a fine-scale depression below sea level is sea, lake or dry;
   - `water_body` decides only at record scale;
   - the local rule is a world-function design item.
4. **Deposition conditions per layer:** whether `deposition_water_depth_m` and `deposition_temperature_k` earn their bytes, or the origin vocabulary is enough.
5. **Path point spacing in the river graph:** cell centres only, or extra points where the simulation knows more.
6. **When `faults` and `intrusions` become required:** probably with 3D.
7. **Oblate bodies:** a scalar `reference_radius_m` can't describe the spheroids that approach.md §1.4 allows. That would need a reference ellipsoid and a stated direction for "up".
8. **Thrust stacking:** older rock thrust over younger. It needs a per-layer attribute once tectonics models it (invariant 2).

//! Plate history for mobile-lid bodies (tectonics v2, increment 1).
//!
//! Plates move through time on an internal geodesic grid whose spacing is a
//! physical length (`history_spacing_m`), so the history does not depend on
//! the output resolution. Each step:
//!
//! 1. **Plate motion.** Every plate rotates about its own Euler pole. Its
//!    angular velocity is the sum of a driven part, set each step by the
//!    forces on its present boundaries (plates have no inertia), and a
//!    persistent random part (an Ornstein–Uhlenbeck process with time
//!    constant `plate_motion_time_s`) standing in for everything the force
//!    model leaves out. Driving: plates attached to subducting slabs move
//!    toward their trenches and continent-laden plates are slowed (Forsyth &
//!    Uyeda 1975, used qualitatively); ridges push plates apart more weakly;
//!    continent–continent convergence resists. Rifts and new subduction zones
//!    start with an impulse in the random part, which then decays. A
//!    plate's driven motion is its boundary torque over its resistance:
//!    basal drag (larger under continents) plus resistance along its
//!    boundary (`edge_drag_length_m`), so plate speed depends on how much
//!    of the boundary pulls, not on plate size (Forsyth & Uyeda 1975).
//!    Optionally (`slab_suction_fraction`), part of the slab force drives
//!    a smooth mantle flow toward the trenches instead, which drags the
//!    bases of all nearby plates (slab suction; see
//!    `add_mantle_flow_torque`).
//!    Net rotation is removed and speeds are scaled toward an area-weighted
//!    mean of `mean_plate_speed_m_s`. The scale follows the plate
//!    configuration over `motion_time_s` instead of jumping with it, so a
//!    sudden change (plates merging, a large plate stalling in a
//!    collision) does not instantly speed up the rest.
//! 2. **Advection.** Semi-Lagrangian: each cell looks back along every
//!    plate's rotation; a plate claims the cell if the point it came from was
//!    on that plate. Overlaps are resolved by buoyancy: continental crust
//!    stays on top; between oceanic crusts the older (colder, denser) one
//!    subducts; where continents meet, the thinner one is underthrust:
//!    `collision_retained_fraction` of its crust is added to the other
//!    (collisional thickening) and the rest sinks into the mantle
//!    (continental subduction). Unclaimed cells (divergence) get new oceanic
//!    crust.
//! 3. **Relaxation.** Thickened continental crust spreads laterally through
//!    continental crust (across plate boundaries too) by lower-crustal flow,
//!    a nonlinear diffusion that conserves volume: the diffusivity is
//!    `collision_width_m`² / `orogen_spreading_time_s` at the maximum
//!    thickness, scales with the cube of the excess over the normal
//!    continental thickness (channel flow; Bird 1991) and is zero for crust
//!    of normal thickness or thinner, so cratons and rifted margins do not
//!    flow. Crust thicker
//!    than `max_crust_thickness_m` spreads to its neighbours (gravitational
//!    collapse).
//!
//!    **Denudation to base level** (only with a sea). Each step the history
//!    estimates every cell's surface by local (Airy) isostasy with plate
//!    cooling (as `core.isostasy` does, without elastic support or dynamic
//!    topography) and finds sea level from the water inventory (as
//!    `core.ocean` does). Ground at height x above sea level loses rock at
//!    `(x / x_ref)^p · x_ref / denudation_time_s`, x_ref =
//!    `denudation_reference_height_m`, p = `denudation_exponent`. Denudation
//!    grows with relief and mean elevation (Ahnert 1970; Pinet & Souriau
//!    1988), faster than linearly: from a few m/Myr on low cratons
//!    (Portenga & Bierman 2011) to about 1 km/Myr in the highest ranges
//!    (Montgomery & Brandon 2002), about p = 2. This runs until
//!    `denudation_handoff_s` before the
//!    end, a stretch left to `core.landscape` (which resolves erosion over
//!    it, so it is not counted twice); isostatic rebound returns most of it, so
//!    the surface itself falls 1 / (1 − ρc/ρm) times slower (solved exactly
//!    over each step). The
//!    eroded volume goes to the plate's sediment pool and fills the plate's
//!    submerged ground next to its land up to `shelf_depth_m` below sea
//!    level, nearest to the eroding ground first: shelves and filled basins.
//!    A filled cell becomes continental (buoyant) crust; a partly filled one
//!    keeps its type. Volume is conserved; the pool left over is reported.
//!    This is the history-scale part of landscape evolution: it sets how
//!    high continents stand. Valleys, rivers and coastlines come from
//!    `core.landscape` on the output grid.
//! 4. **Events.** Continental rifting splits a plate along its weakest path
//!    through its continent and opens it: the path between two points of
//!    its edge with the least integrated lithospheric strength (∝ lithosphere
//!    thickness², Byerlee 1978), within `rift_corridor_half_width_m` of a
//!    gently curved line, the cheapest of several. Lithosphere thickness
//!    comes from tectono-thermal age (Artemieva's TC1 relation for
//!    continents, conductive cooling for oceans and stretched crust), so
//!    continents break along sutures, young belts and stretched crust,
//!    around cratons (`lithosphere_m`). Each plate rifts at random
//!    with rate `(A / A_mean) / rift_interval_s`, where `A` is its
//!    continental area and `A_mean` the mean continental area per plate at
//!    `plate_count` plates: rifting is equally likely per unit area of
//!    continent, so large continents break up sooner; subduction initiates where
//!    oceanic crust grows older than `max_oceanic_age_s`, at random either
//!    inside the ocean or at a passive margin; plates whose
//!    continents have converged by more than `collision_lock_shortening_m`
//!    suture into one; plates that shrink away are removed.
//!
//! 5. **Arcs.** Each step, magmatism adds crust (`arc_magmatic_rate_m2_s`
//!    per unit trench length) to the overriding plate one cell behind every
//!    subducting edge. Arc crust moves with its plate, so arcs grow with the
//!    duration of subduction. Oceanic crust thickened by arcs to
//!    `arc_continental_thickness_m` becomes continental (buoyant): mature
//!    arcs then accrete in collisions instead of subducting. Subduction also
//!    removes crust from the overriding margin (subduction erosion and
//!    sediment subduction, `recycling_rate_m2_s` per unit trench length;
//!    by default 0.93 of the arc addition, after Scholl & von Huene 2009). Oceanic crust is
//!    never eroded below its original thickness. Arc magmatism is the
//!    history's one source of continental crust and recycling its one sink.
//!
//! 6. **Hotspots.** Plumes fixed in the mantle frame erupt volcanoes at
//!    random (Poisson, mean interval `hotspot_volcano_interval_s`) with a
//!    pulsing flux (lognormal, correlated over ~10 Myr) and random sizes.
//!    Each volcano is a particle carried by its plate, so a track records
//!    the plate's real motion, bends included; it is lost if its crust
//!    subducts. Plumes under continental crust build no cones.
//!
//! What this is not: a dynamic model of mantle convection. Plate driving
//! forces are a labelled stand-in.
//!
//! The state is public and [`PlateHistory::step`] advances it by one time
//! step, so a landscape-evolution stage can interleave its own updates with
//! the tectonic history (docs/approach.md).

use crate::grid::ops::connected_regions;
use crate::grid::{GeodesicGrid, SphereGrid};
use crate::math::{NeumaierSum, Vec3, det};
use crate::noise::{Fbm3, FbmParams};
use crate::rng::{SplitMix64, derive_seed};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};

/// Parameters of the history (all from `core.tectonics` params).
#[derive(Debug, Clone, Copy)]
pub struct HistoryParams {
    pub duration_s: f64,
    pub step_s: f64,
    pub spacing_m: f64,
    pub mean_plate_speed_m_s: f64,
    /// Speed of a fully continental plate relative to an oceanic one.
    pub continental_speed_factor: f64,
    pub motion_time_s: f64,
    /// Boundary resistance per unit length over basal drag per unit area (m).
    pub edge_drag_length_m: f64,
    /// Share of slab force passed to plates through slab-driven mantle flow,
    /// and the flow's screening length over the planet radius.
    pub slab_suction_fraction: f64,
    pub mantle_flow_length: f64,
    /// Continental lithosphere thickness at tectono-thermal age zero (m) and
    /// its growth with tectono-thermal age (m/s).
    pub lithosphere_base_m: f64,
    pub lithosphere_rate_m_s: f64,
    /// Oceanic lithosphere thickness at great age (plate model, m).
    pub oceanic_lithosphere_max_m: f64,
    pub thermal_diffusivity_m2_s: f64,
    /// How far a rift may stray from a smooth curve to follow weak
    /// lithosphere (m): about the size of the blocks it must get around.
    pub rift_corridor_half_width_m: f64,
    pub motion_noise: f64,
    pub rift_interval_s: f64,
    pub rift_min_continent_fraction: f64,
    /// Mean continental area per plate (sr) at the nominal plate count.
    pub rift_reference_area_sr: f64,
    pub rift_opening_speed_m_s: f64,
    pub max_oceanic_age_s: f64,
    pub subduction_initiation_speed_m_s: f64,
    pub collision_lock_shortening_m: f64,
    pub oceanic_thickness_m: f64,
    pub continental_thickness_m: f64,
    pub max_thickness_m: f64,
    /// Share of underthrust continental crust added to the overriding plate
    /// in a collision; the rest is recycled into the mantle.
    pub collision_retained_fraction: f64,
    /// Time constant of denudation: rock removed per unit time is the height
    /// above sea level over this (s).
    pub denudation_time_s: f64,
    /// Height above sea level at which `denudation_time_s` applies (m).
    pub denudation_reference_height_m: f64,
    /// Exponent of denudation rate on height above sea level (1 = linear).
    pub denudation_exponent: f64,
    /// Denudation stops this long before the end of the history (s): that
    /// last stretch is left to `core.landscape`, which resolves it.
    pub denudation_handoff_s: f64,
    /// Depth below sea level to which sediment fills (m).
    pub shelf_depth_m: f64,
    /// Sediment filled onto oceanic crust stays a layer on it (`sediment_m`),
    /// carried and subducted with it, instead of making the cell continental.
    pub ocean_sediment_layer: bool,
    /// Isostasy and water for base level; `None` without a sea.
    pub base_level: Option<BaseLevel>,
    /// Diffusivity of continental crustal thickness at the maximum
    /// thickness (m²/s); it scales with the cube of the excess over
    /// `continental_thickness_m` (lower-crustal channel flow).
    pub spreading_diffusivity_m2_s: f64,
    /// Arc magmatic addition per unit trench length (m²/s).
    pub arc_rate_m2_s: f64,
    /// Oceanic crust thickened by arcs to this becomes continental (m).
    pub arc_continental_thickness_m: f64,
    /// Crust removed from the overriding margin per unit trench length (m²/s).
    pub recycling_rate_m2_s: f64,
    pub max_plates: usize,
    pub hotspots: HotspotParams,
}

/// What the history needs to estimate surfaces and sea level.
#[derive(Debug, Clone, Copy)]
pub struct BaseLevel {
    pub mantle_density_kg_m3: f64,
    pub continental_density_kg_m3: f64,
    pub oceanic_density_kg_m3: f64,
    /// Bulk density of the sediment layer on oceanic crust.
    pub sediment_density_kg_m3: f64,
    pub water_density_kg_m3: f64,
    /// Water inventory as a global layer (m).
    pub water_gel_m: f64,
    /// Plate-model cooling (see `isostasy::plate_subsidence`).
    pub thermal_expansion_per_k: f64,
    pub plate_delta_t_k: f64,
    pub plate_thickness_m: f64,
    pub thermal_diffusivity_m2_s: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct HotspotParams {
    pub count: usize,
    /// Mean time between eruptions of one plume at mean flux (s).
    pub interval_s: f64,
    /// Mean plume lifetime (s); each plume started that long ago on average.
    pub lifetime_s: f64,
}

/// A hotspot volcano carried by its plate.
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct Volcano {
    pub position: Vec3,
    pub plate: u32,
    /// Size relative to a typical volcano.
    pub size: f64,
    /// Time since eruption (s).
    pub age_s: f64,
    /// Plume that made it.
    pub plume: u32,
}

/// A mantle plume (fixed in the mantle frame).
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct Plume {
    pub position: Vec3,
    /// Time before the end of the history at which it started (s).
    pub started_s: f64,
    /// ln of the present flux factor.
    log_flux: f64,
}

/// Initial state on the internal grid.
pub struct InitialState {
    pub plate: Vec<u32>,
    pub continental: Vec<bool>,
    /// Angular velocity vector of each plate (rad/s).
    pub omega: Vec<Vec3>,
    /// Crust age at the start of the history (s).
    pub age_s: Vec<f64>,
    /// Time since collisional thickening at the start (s); infinite if never.
    pub orogen_age_s: Vec<f64>,
    /// Crust thickness at the start (m).
    pub thickness_m: Vec<f64>,
}

/// How a cell's crust became continental.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Origin {
    Oceanic,
    /// Continental at the start of the history.
    Initial,
    /// A gap among continental crust, filled by stretching its neighbours.
    Stretched,
    /// Submerged margin filled with sediment to the shelf depth.
    MarginFill,
    /// Oceanic crust thickened by arc magmatism.
    Arc,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EventKind {
    Rift,
    SubductionInitiation,
    Suture,
    PlateRemoved,
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct Event {
    pub time_s: f64,
    pub kind: EventKind,
    /// The plate that split, sutured into another, or was removed.
    pub plate: u32,
    /// The new plate (rift, initiation) or the plate it joined (suture, removal).
    pub other: u32,
    /// Area of the smaller of the two plates involved, as a share of the surface.
    pub smaller_area_fraction: f64,
}

/// Sea level and the state of the surface at the end of one step (with a
/// sea). Elevations are in the dry frame of [`PlateHistory::surface`].
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct SeaSample {
    pub time_s: f64,
    pub sea_level_dry_m: f64,
    /// Shares of the planet's area.
    pub land_fraction: f64,
    pub continental_fraction: f64,
    /// Continental crust below sea level.
    pub submerged_continental_fraction: f64,
    /// Crust that was continental at the start of the history, below sea level.
    pub submerged_initial_fraction: f64,
    /// Ground between sea level and 1 km of water.
    pub shallow_sea_fraction: f64,
    /// Ground within 10 m (dry frame) of sea level, above or below: how
    /// much area a small change of sea level floods or exposes.
    pub shoreline_band_fraction: f64,
    /// Volume eroded but not yet deposited (m³), off the surface meanwhile.
    pub margin_pool_m3: f64,
    /// Area-weighted mean age of oceanic crust (s): younger floor stands
    /// higher and raises sea level.
    pub mean_ocean_age_s: f64,
    /// Height above sea level (dry frame, m) of crust that was continental
    /// at the start and has not been thickened, stretched or intruded by an
    /// arc since: area-weighted 10th, 25th, 50th, 75th and 90th percentiles
    /// (NaN if there is none).
    pub undeformed_initial_height_m: [f64; 5],
    /// Sea-level change over this step by cause.
    pub change: SeaLevelChange,
    /// Plate boundaries at the last motion update: diverging boundary with
    /// oceanic crust on both sides (ridge) and boundary where oceanic crust
    /// subducts (trench), in m, with their mean opening and closing rates
    /// (m/s). Measured against the boundary direction smoothed over two
    /// rings of cells, so that the grid's staircase boundaries neither
    /// lengthen boundaries nor turn motion along them into opening and
    /// closing; approximate (total opening and closing over all boundaries,
    /// equal for rigid plates, agree to about 25% in this measure).
    pub ridge_length_m: f64,
    pub ridge_rate_m_s: f64,
    pub trench_length_m: f64,
    pub trench_rate_m_s: f64,
    /// Oceanic crust created at gaps and consumed by subduction over this
    /// step, as shares of the planet's area.
    pub created_oceanic_fraction: f64,
    pub subducted_oceanic_fraction: f64,
    /// Plates alive at the end of the step.
    pub plates: u32,
    /// Share of ridge length (as measured above) opening slower than
    /// 2 cm/yr (the conventional bound of slow and ultraslow spreading),
    /// and share of the planet's area on plates with no subducting edge.
    pub slow_ridge_fraction: f64,
    pub slab_free_plate_fraction: f64,
    /// Area-weighted mean plate speed (m/s), and ln of the smoothed scale
    /// factors applied to the driven and to the total motion.
    pub mean_speed_m_s: f64,
    /// Fastest surface speed of any plate (m/s).
    pub max_speed_m_s: f64,
    pub drive_scale_ln: f64,
    pub speed_scale_ln: f64,
}

/// Boundary and crust-turnover measures of the last step.
#[derive(Debug, Clone, Copy, Default)]
struct Turnover {
    ridge_m: f64,
    ridge_flux: f64,
    slow_ridge_m: f64,
    trench_m: f64,
    trench_flux: f64,
    created_m2: f64,
    subducted_m2: f64,
}

/// Change of sea level (dry frame, m) over the history, split by the part of
/// each step that caused it. Each part is the sea level after it minus the
/// sea level before it, summed over steps; the parts add up to the total.
#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct SeaLevelChange {
    /// Arc magmatism, added when plate motion is updated.
    pub arcs_m: f64,
    /// Plate motion: new ridge crust, subduction, collisions, resampling,
    /// and the cooling of ocean floor as it ages.
    pub advection_m: f64,
    /// Denudation of land (its sediment waits in margin pools).
    pub denudation_m: f64,
    /// Sediment fill of submerged ground from the pools.
    pub fill_m: f64,
    /// Lower-crustal flow and continental spreading.
    pub flow_m: f64,
    /// Hotspot eruptions.
    pub eruption_m: f64,
    /// Rifts, sutures and subduction initiation.
    pub events_m: f64,
}

/// Volumes in m³ (crust only), accumulated over the history.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct Budget {
    pub initial_continental_m3: f64,
    pub final_continental_m3: f64,
    /// Oceanic crust created at divergent boundaries.
    pub created_oceanic_m3: f64,
    /// Oceanic crust consumed at subduction zones.
    pub subducted_oceanic_m3: f64,
    /// Continental crust moved from an underthrust plate onto the overriding
    /// one in collisions (an internal transfer: conserved).
    pub collision_transfer_m3: f64,
    /// Underthrust continental crust recycled into the mantle in collisions.
    pub collision_recycled_m3: f64,
    /// What the plates' convergence across continent–continent boundaries
    /// implies (convergence × contact length × thinner crust × time), for
    /// comparison with `collision_transfer_m3`.
    pub collision_convergence_m3: f64,
    /// Convergent continent–continent boundary length integrated over time
    /// (m·s): `collision_convergence_m3` over this and the crust thickness
    /// is the mean convergence speed across collisions.
    pub collision_contact_m_s: f64,
    /// New area implied by divergence across continent–continent plate
    /// boundaries (divergence speed × length × time, m²), for comparison
    /// with `stretched_area_m2`.
    pub continental_divergence_m2: f64,
    /// Tangential (strike-slip) motion across continent–continent plate
    /// boundaries integrated over length and time (m²).
    pub continental_shear_m2: f64,
    /// Area of gaps filled by stretching continental crust (m²), and its
    /// parts inside one plate, between plates diverging across the gap, and
    /// between plates not diverging there (shear or convergence).
    pub stretched_area_m2: f64,
    pub stretched_within_plate_m2: f64,
    pub stretched_diverging_m2: f64,
    pub stretched_other_m2: f64,
    /// Rock removed by denudation above sea level.
    pub denuded_m3: f64,
    /// Sediment deposited below sea level.
    pub deposited_m3: f64,
    /// Oceanic crust of cells filled to shelf level (now continental).
    pub filled_oceanic_m3: f64,
    /// Volume still waiting in margin pools at the end.
    pub margin_pool_m3: f64,
    /// Net continental volume gained (+) or lost (−) by nearest-cell
    /// resampling during advection, before correction: a numerical error.
    /// Each step corrects it by scaling continental thickness uniformly.
    pub resampling_continental_m3: f64,
    /// Sum of |resampling| over steps.
    pub resampling_continental_abs_m3: f64,
    /// Largest per-step |scale − 1| applied by the correction.
    pub resampling_max_rescale: f64,
    /// Product of the per-step scale factors: how much the correction has
    /// thinned (< 1) or thickened (> 1) all continental crust in total.
    pub resampling_rescale_product: f64,
    /// Gap cells filled by stretching neighbouring continental crust.
    pub stretched_cells: u64,
    /// Holes inside one plate left by resampling, filled with that plate's
    /// crust.
    pub resampling_hole_cells: u64,
    /// Rifts drawn by the rate, and those that found no break meeting the
    /// size limits (the plate then stays whole).
    /// Sea-level change by cause (with a sea).
    pub sea_level_change: SeaLevelChange,
    /// Sediment layer on oceanic crust (`ocean_sediment_layer`): volume
    /// deposited, subducted with its crust, joined to crust that became
    /// continental, eroded again, changed by resampling, and left at the
    /// end. deposited − subducted − absorbed − eroded + resampling = final.
    pub ocean_sediment_deposited_m3: f64,
    /// Part of `ocean_sediment_deposited_m3` laid on another plate's crust
    /// than the land it came from (across a plate boundary, as into a trench).
    pub ocean_sediment_cross_plate_m3: f64,
    pub ocean_sediment_subducted_m3: f64,
    pub ocean_sediment_absorbed_m3: f64,
    pub ocean_sediment_eroded_m3: f64,
    pub ocean_sediment_resampling_m3: f64,
    pub final_ocean_sediment_m3: f64,
    pub rift_attempts: u64,
    pub rift_failures: u64,
    /// Rifts whose path crossed no continental crust (the plate split
    /// through ocean between continents).
    pub rift_oceanic_paths: u64,
    /// Continental cells on rift paths, the sum of their lithosphere
    /// thickness (m) and how many were reworked (an orogen, suture or earlier
    /// stretching in their past).
    pub rift_path_continental_cells: u64,
    pub rift_path_lithosphere_sum_m: f64,
    pub rift_path_reworked_cells: u64,
    /// The same over the rifted plates' continental area, at each rift:
    /// area (sr), area × lithosphere thickness (sr·m), reworked area (sr).
    pub rift_continent_area_sr: f64,
    pub rift_continent_lithosphere_sr_m: f64,
    pub rift_continent_reworked_sr: f64,
    /// Crust added by arc magmatism (a source).
    pub arc_added_m3: f64,
    /// Oceanic arc crust that became continental (its whole thickness).
    pub arc_to_continental_m3: f64,
    /// Crust removed from overriding margins by subduction erosion and
    /// sediment subduction (a sink), and the part of it that was continental.
    pub recycled_m3: f64,
    pub recycled_continental_m3: f64,
}

/// The tectonic state on the internal grid.
pub struct PlateHistory {
    pub grid: GeodesicGrid,
    pub radius_m: f64,
    pub p: HistoryParams,
    rng: SplitMix64,
    /// Separate stream for plume eruptions, so hotspot settings do not
    /// change the tectonic history.
    plume_rng: SplitMix64,
    rift_warp: [Fbm3; 3],
    /// Time since the history started (s).
    pub time_s: f64,
    /// Angular velocity of each plate id (rad/s); dead plates keep an entry.
    pub omega: Vec<Vec3>,
    /// The random (persistent) part of each plate's angular velocity.
    random_omega: Vec<Vec3>,
    pub alive: Vec<bool>,
    pub plate: Vec<u32>,
    pub continental: Vec<bool>,
    pub thickness_m: Vec<f64>,
    /// Time since the crust formed (s).
    pub age_s: Vec<f64>,
    /// Time since the crust was last thickened by collision (s); infinite if never.
    pub orogen_age_s: Vec<f64>,
    /// Time since the lithosphere was last thinned by stretching (s);
    /// infinite if never.
    pub rift_age_s: Vec<f64>,
    /// Crust added by arc magmatism (m), part of `thickness_m`.
    pub arc_m: Vec<f64>,
    /// Time since arc magmatism last added crust (s); infinite if never.
    pub arc_age_s: Vec<f64>,
    /// Continental block the crust started in (`u32::MAX` for crust made during the history).
    pub terrane: Vec<u32>,
    /// How each cell's crust became continental (`Origin`), carried with it.
    pub origin: Vec<Origin>,
    /// Crust thickness when the denudation handoff began (m), carried with
    /// the crust; thickness minus this is what tectonics added since.
    pub window_start_m: Vec<f64>,
    window_started: bool,
    initial_continental: Vec<bool>,
    /// Continental area consumed (m²) per colliding plate pair since they met.
    collision_area: BTreeMap<(u32, u32), f64>,
    /// Cells at the edge of a subducting slab, from the last motion update.
    slab_cell: Vec<bool>,
    /// Time of the last subduction initiation on each plate.
    last_initiation_s: Vec<f64>,
    /// Eroded continental volume per plate waiting to be deposited (m³).
    margin_pool: Vec<f64>,
    steps_done: u64,
    /// ln of the scale factors applied to the driven motion and to the
    /// total motion, smoothed over time (`None` before the first step).
    drive_scale_ln: Option<f64>,
    speed_scale_ln: Option<f64>,
    pub budget: Budget,
    pub events: Vec<Event>,
    pub plumes: Vec<Plume>,
    pub volcanoes: Vec<Volcano>,
    /// Sea level of the last step (dry frame of `surface`), if any.
    pub sea_level_m: Option<f64>,
    /// Sediment layer on oceanic crust (m), with `ocean_sediment_layer`;
    /// always 0 on continental crust (sediment there is part of the crust).
    pub sediment_m: Vec<f64>,
    /// One sample per step (with a sea).
    pub sea_track: Vec<SeaSample>,
    turnover: Turnover,
    /// Grid for the slab-driven mantle flow, when it is on.
    mantle: Option<MantleGrid>,
    /// Cells within two rings of each cell, itself excluded (offsets,
    /// indices), for boundary directions.
    two_ring: (Vec<u32>, Vec<u32>),
}

/// Ridge push relative to slab pull per unit boundary length. Slab pull is
/// commonly estimated to dominate (Forsyth & Uyeda 1975; Conrad &
/// Lithgow-Bertelloni 2002); this value is chosen, not derived.
const RIDGE_PUSH: f64 = 0.3;
/// Full spreading rate below which a ridge counts as slow (2 cm/yr; Dick et
/// al. 2003), for the trace only.
const SLOW_SPREADING_M_S: f64 = 0.02 / (365.25 * 86400.0);

/// One claim on a cell: (plate, source cell).
type Claim = (u32, u32);

struct Resolved {
    plate: u32,
    gap: bool,
    continental: bool,
    thickness: f64,
    age: f64,
    orogen_age: f64,
    rift_age: f64,
    terrane: u32,
    origin: Origin,
    arc: f64,
    arc_age: f64,
    window_start: f64,
    sediment: f64,
    subducted_m: f64,
    subducted_sediment_m: f64,
    /// Oceanic cells consumed here.
    subducted_cells: u32,
    transfer_m: f64,
    /// Underthrust continental crust recycled into the mantle (m).
    lost_m: f64,
    /// Colliding pairs at this cell (winner plate, loser plate).
    collisions: Vec<(u32, u32)>,
}

impl PlateHistory {
    /// Internal grid for a body of radius `radius_m`.
    pub fn internal_grid(radius_m: f64, spacing_m: f64) -> GeodesicGrid {
        let level = crate::grid::geodesic::level_for_spacing(radius_m, spacing_m);
        GeodesicGrid::new(level).expect("level_for_spacing returns a valid level")
    }

    pub fn new(
        grid: GeodesicGrid,
        radius_m: f64,
        p: HistoryParams,
        seed: u64,
        init: InitialState,
    ) -> Self {
        let n = grid.cell_count();
        assert_eq!(init.plate.len(), n);
        let mk = |i: u32| {
            Fbm3::new(
                derive_seed(seed, &format!("rift-warp-{i}")),
                FbmParams {
                    octaves: 2,
                    frequency: 1.2,
                    lacunarity: 2.0,
                    gain: 0.5,
                },
            )
        };
        assert_eq!(init.thickness_m.len(), n, "initial thickness per cell");
        let thickness_m = init.thickness_m;
        // Continental blocks: connected continental regions at the start.
        let (region, _) =
            connected_regions(&grid, |a, b| init.continental[a] && init.continental[b]);
        let origin: Vec<Origin> = init
            .continental
            .iter()
            .map(|&c| if c { Origin::Initial } else { Origin::Oceanic })
            .collect();
        let terrane = (0..n)
            .map(|c| {
                if init.continental[c] {
                    region[c]
                } else {
                    u32::MAX
                }
            })
            .collect();
        let plates = init.omega.len();
        let mut h = Self {
            radius_m,
            p,
            rng: SplitMix64::new(derive_seed(seed, "plate-history")),
            plume_rng: SplitMix64::new(derive_seed(seed, "plume-eruptions")),
            rift_warp: [mk(0), mk(1), mk(2)],
            time_s: 0.0,
            random_omega: init.omega.clone(),
            omega: init.omega,
            alive: vec![true; plates],
            plate: init.plate,
            initial_continental: init.continental.clone(),
            continental: init.continental,
            thickness_m,
            age_s: init.age_s,
            orogen_age_s: init.orogen_age_s,
            rift_age_s: vec![f64::INFINITY; n],
            arc_m: vec![0.0; n],
            arc_age_s: vec![f64::INFINITY; n],
            terrane,
            origin,
            window_start_m: Vec::new(),
            window_started: false,
            collision_area: BTreeMap::new(),
            last_initiation_s: vec![f64::NEG_INFINITY; plates],
            slab_cell: vec![false; n],
            margin_pool: vec![0.0; plates],
            steps_done: 0,
            drive_scale_ln: None,
            speed_scale_ln: None,
            budget: Budget::default(),
            events: Vec::new(),
            plumes: Vec::new(),
            volcanoes: Vec::new(),
            sea_level_m: None,
            sediment_m: vec![0.0; n],
            sea_track: Vec::new(),
            turnover: Turnover::default(),
            mantle: (p.slab_suction_fraction > 0.0)
                .then(|| MantleGrid::new(&grid, p.mantle_flow_length)),
            two_ring: two_ring(&grid),
            grid,
        };
        // Plumes are fixed in the mantle frame (the frame with no net
        // rotation of the plates). Each started an exponentially distributed
        // time before the present.
        let mut prng = SplitMix64::new(derive_seed(seed, "plumes"));
        h.plumes = (0..p.hotspots.count)
            .map(|_| {
                let position = prng.unit_vector();
                let u = 1.0 - prng.next_f64();
                let started_s = (-det::ln(u) * p.hotspots.lifetime_s).min(p.duration_s);
                Plume {
                    position,
                    started_s,
                    log_flux: 0.0,
                }
            })
            .collect();
        h.budget.initial_continental_m3 = h.continental_volume();
        h.budget.resampling_rescale_product = 1.0;
        // The starting motion is in arbitrary units: scale it to the mean
        // speed now, but do not keep that factor as the smoothed state. The
        // scales smooth changes of the plate configuration between steps;
        // seeded with this unit conversion, they kept the plates nearly
        // still for the first ~130 Myr while the state crept back to 1.
        h.normalize_motion(0.0);
        h.speed_scale_ln = None;
        h.random_omega = h.omega.clone();
        h
    }

    fn area_m2(&self, c: usize) -> f64 {
        self.grid.areas()[c] * self.radius_m * self.radius_m
    }

    pub fn continental_volume(&self) -> f64 {
        let mut s = NeumaierSum::new();
        for c in 0..self.plate.len() {
            if self.continental[c] {
                s.add(self.thickness_m[c] * self.area_m2(c));
            }
        }
        s.value()
    }

    /// Run the whole history.
    pub fn run(&mut self) {
        let steps = (self.p.duration_s / self.p.step_s).round().max(1.0) as usize;
        let dt = self.p.duration_s / steps as f64;
        for _ in 0..steps {
            self.step(dt);
        }
        self.budget.final_continental_m3 = self.continental_volume();
        self.budget.margin_pool_m3 = self.margin_pool.iter().sum();
        self.budget.final_ocean_sediment_m3 = self.ocean_sediment_volume();
    }

    /// Volume of the sediment layer on oceanic crust (m³).
    fn ocean_sediment_volume(&self) -> f64 {
        crate::math::stable_sum((0..self.plate.len()).map(|c| self.sediment_m[c] * self.area_m2(c)))
    }

    /// A cell that became continental takes its sediment layer into its crust.
    fn absorb_sediment(&mut self, c: usize) {
        let s = std::mem::take(&mut self.sediment_m[c]);
        if s > 0.0 {
            self.thickness_m[c] += s;
            self.budget.ocean_sediment_absorbed_m3 += s * self.area_m2(c);
        }
    }

    /// Advance the history by `dt` seconds.
    pub fn step(&mut self, dt: f64) {
        if !self.window_started
            && self.time_s >= self.p.duration_s - self.p.denudation_handoff_s - 1e-6 * dt
        {
            self.window_start_m = self.thickness_m.clone();
            self.window_started = true;
        }
        let start = self.sea_now();
        self.update_motion(dt);
        self.move_volcanoes(dt);
        let s0 = self.sea_now();
        self.advect(dt);
        let s1 = self.sea_now();
        let (s2, s3) = self.relax(dt);
        let s4 = self.sea_now();
        self.erupt(dt);
        let s5 = self.sea_now();
        self.time_s += dt;
        self.steps_done += 1;
        self.events_step(dt);
        let s6 = self.sea_now();
        if let (Some(start), Some(s0), Some(s1), Some(s2), Some(s3), Some(s4), Some(s5), Some(s6)) =
            (start, s0, s1, s2, s3, s4, s5, s6)
        {
            let step = SeaLevelChange {
                arcs_m: s0 - start,
                advection_m: s1 - s0,
                denudation_m: s2 - s1,
                fill_m: s3 - s2,
                flow_m: s4 - s3,
                eruption_m: s5 - s4,
                events_m: s6 - s5,
            };
            let ch = &mut self.budget.sea_level_change;
            ch.arcs_m += step.arcs_m;
            ch.advection_m += step.advection_m;
            ch.denudation_m += step.denudation_m;
            ch.fill_m += step.fill_m;
            ch.flow_m += step.flow_m;
            ch.eruption_m += step.eruption_m;
            ch.events_m += step.events_m;
            self.record_sea(s6, step);
        }
    }

    /// Sea level of the present surface (dry frame), with a sea.
    fn sea_now(&self) -> Option<f64> {
        let bl = self.p.base_level?;
        let areas = self.grid.areas();
        let total = crate::math::stable_sum(areas.iter().copied());
        let load = bl.mantle_density_kg_m3 / (bl.mantle_density_kg_m3 - bl.water_density_kg_m3);
        crate::processes::ocean::sea_level(&self.surface(&bl), areas, bl.water_gel_m * total, load)
    }

    fn record_sea(&mut self, sea: f64, change: SeaLevelChange) {
        let Some(bl) = self.p.base_level else { return };
        let e = self.surface(&bl);
        let areas = self.grid.areas();
        let load = bl.mantle_density_kg_m3 / (bl.mantle_density_kg_m3 - bl.water_density_kg_m3);
        let shallow = sea - 1000.0 / load;
        let mut sums = [NeumaierSum::new(); 9];
        for c in 0..e.len() {
            let a = areas[c];
            sums[0].add(a);
            if (e[c] - sea).abs() < 10.0 {
                sums[6].add(a);
            }
            let wet = e[c] <= sea;
            if !wet {
                sums[1].add(a);
            } else if e[c] > shallow {
                sums[5].add(a);
            }
            if !self.continental[c] {
                sums[7].add(a);
                sums[8].add(a * self.age_s[c].max(0.0));
            }
            if self.continental[c] {
                sums[2].add(a);
                if wet {
                    sums[3].add(a);
                    if self.origin[c] == Origin::Initial {
                        sums[4].add(a);
                    }
                }
            }
        }
        let total = sums[0].value();
        let f = |i: usize| sums[i].value() / total;
        self.sea_track.push(SeaSample {
            time_s: self.time_s,
            sea_level_dry_m: sea,
            land_fraction: f(1),
            continental_fraction: f(2),
            submerged_continental_fraction: f(3),
            submerged_initial_fraction: f(4),
            shallow_sea_fraction: f(5),
            shoreline_band_fraction: f(6),
            margin_pool_m3: crate::math::stable_sum(self.margin_pool.iter().copied()),
            mean_ocean_age_s: sums[8].value() / sums[7].value(),
            mean_speed_m_s: {
                let pos = self.grid.positions();
                crate::math::stable_sum(
                    (0..e.len()).map(|c| self.velocity(self.plate[c], pos[c]).length() * areas[c]),
                ) / sums[0].value()
            },
            max_speed_m_s: {
                let pos = self.grid.positions();
                (0..e.len())
                    .map(|c| self.velocity(self.plate[c], pos[c]).length())
                    .fold(0.0, f64::max)
            },
            drive_scale_ln: self.drive_scale_ln.unwrap_or(f64::NAN),
            speed_scale_ln: self.speed_scale_ln.unwrap_or(f64::NAN),
            ridge_length_m: self.turnover.ridge_m,
            ridge_rate_m_s: self.turnover.ridge_flux / self.turnover.ridge_m.max(1e-300),
            trench_length_m: self.turnover.trench_m,
            trench_rate_m_s: self.turnover.trench_flux / self.turnover.trench_m.max(1e-300),
            created_oceanic_fraction: self.turnover.created_m2
                / (sums[0].value() * self.radius_m * self.radius_m),
            subducted_oceanic_fraction: self.turnover.subducted_m2
                / (sums[0].value() * self.radius_m * self.radius_m),
            plates: self.live_plates() as u32,
            slow_ridge_fraction: self.turnover.slow_ridge_m / self.turnover.ridge_m.max(1e-300),
            slab_free_plate_fraction: {
                let (pa, _) = self.plate_areas();
                let mut has_slab = vec![false; pa.len()];
                for (&sl, &q) in self.slab_cell.iter().zip(&self.plate) {
                    has_slab[q as usize] |= sl;
                }
                crate::math::stable_sum(
                    (0..pa.len())
                        .filter(|&i| self.alive[i] && !has_slab[i])
                        .map(|i| pa[i]),
                ) / crate::math::stable_sum(pa.iter().copied())
            },
            undeformed_initial_height_m: {
                let mut cells: Vec<(f64, f64)> = (0..e.len())
                    .filter(|&c| self.origin[c] == Origin::Initial && !self.reworked(c))
                    .map(|c| (e[c] - sea, areas[c]))
                    .collect();
                cells.sort_by(|a, b| a.0.total_cmp(&b.0));
                let total = crate::math::stable_sum(cells.iter().map(|x| x.1));
                [0.1, 0.25, 0.5, 0.75, 0.9].map(|q| {
                    let mut acc = 0.0;
                    for &(h, a) in &cells {
                        acc += a;
                        if acc >= q * total {
                            return h;
                        }
                    }
                    f64::NAN
                })
            },
            change,
        });
    }

    /// Unit tangent at cell `a` pointing from plate `pa` toward plate `pb`,
    /// from the centroids of their cells within two rings of `a`.
    fn boundary_normal(&self, a: usize, pa: u32, pb: u32) -> Option<Vec3> {
        let pos = self.grid.positions();
        let (off, idx) = &self.two_ring;
        let (mut sa, mut sb) = (pos[a], Vec3::ZERO);
        for &c in &idx[off[a] as usize..off[a + 1] as usize] {
            let q = self.plate[c as usize];
            if q == pa {
                sa += pos[c as usize];
            } else if q == pb {
                sb += pos[c as usize];
            }
        }
        // Centroid directions; their lengths do not matter after
        // normalizing each.
        // None when the two centroids line up with the cell (a one-cell
        // sliver of `pa` between cells of `pb`).
        // Cell spacing is about 1e-2 rad and more on any history grid.
        let d = (sb.try_normalize()? - sa.try_normalize()?).tangent_at(pos[a]);
        (d.length() > 1e-6).then(|| d.normalize())
    }

    fn velocity(&self, plate: u32, x: Vec3) -> Vec3 {
        self.omega[plate as usize].cross(x) * self.radius_m
    }

    /// Plates alive, with their area (sr) and continental area (sr).
    fn plate_areas(&self) -> (Vec<f64>, Vec<f64>) {
        let mut a = vec![NeumaierSum::new(); self.omega.len()];
        let mut ca = vec![NeumaierSum::new(); self.omega.len()];
        for c in 0..self.plate.len() {
            let pl = self.plate[c] as usize;
            a[pl].add(self.grid.areas()[c]);
            if self.continental[c] {
                ca[pl].add(self.grid.areas()[c]);
            }
        }
        (
            a.iter().map(|s| s.value()).collect(),
            ca.iter().map(|s| s.value()).collect(),
        )
    }

    /// Remove net rotation and scale to the mean plate speed.
    fn normalize_motion(&mut self, dt: f64) {
        let pos = self.grid.positions();
        let areas = self.grid.areas();
        // Net rotation of the lithosphere: (3 / 8π) Σ a (ω − x (x·ω)).
        let mut net = Vec3::ZERO;
        for c in 0..self.plate.len() {
            let w = self.omega[self.plate[c] as usize];
            net += (w - pos[c] * pos[c].dot(w)) * areas[c];
        }
        let net = net * (3.0 / (8.0 * crate::math::PI));
        for (w, alive) in self.omega.iter_mut().zip(&self.alive) {
            if *alive {
                *w -= net;
            }
        }
        let mut s = NeumaierSum::new();
        let mut wsum = NeumaierSum::new();
        for c in 0..self.plate.len() {
            s.add(self.velocity(self.plate[c], pos[c]).length() * areas[c]);
            wsum.add(areas[c]);
        }
        let mean = s.value() / wsum.value();
        if mean > 0.0 {
            let k = Self::smoothed_scale(
                &mut self.speed_scale_ln,
                self.p.mean_plate_speed_m_s / mean,
                dt / self.p.motion_time_s,
            );
            for w in self.omega.iter_mut() {
                *w = *w * k;
            }
        }
    }

    /// The scale factor `target` smoothed in log space with weight `a` per
    /// step: the scale follows the plate configuration over the motion
    /// time instead of jumping with it.
    fn smoothed_scale(state: &mut Option<f64>, target: f64, a: f64) -> f64 {
        let t = det::ln(target);
        let v = match *state {
            None => t,
            Some(prev) => prev + (t - prev) * a.min(1.0),
        };
        *state = Some(v);
        det::exp(v)
    }

    /// Slab pull and collision resistance, then the stochastic relaxation.
    fn update_motion(&mut self, dt: f64) {
        let g = &self.grid;
        let pos = g.positions();
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let faces = g.face_lengths();
        let np = self.omega.len();
        let mut torque = vec![Vec3::ZERO; np];
        let mut perimeter = vec![0.0f64; np];
        let mut slab = vec![false; self.plate.len()];
        let mut turnover = Turnover::default();
        // (overriding cell, subducting cell, trench length m)
        let mut arcs: Vec<(usize, usize, f64)> = Vec::new();
        for a in 0..self.plate.len() {
            let pa = self.plate[a];
            for k in off[a] as usize..off[a + 1] as usize {
                let b = nb[k] as usize;
                let pb = self.plate[b];
                if pa == pb {
                    continue;
                }
                perimeter[pa as usize] += faces[k];
                let mid = (pos[a] + pos[b]).normalize();
                let toward_b = (pos[b] - pos[a]).tangent_at(pos[a]).normalize();
                let rel = self.velocity(pa, mid) - self.velocity(pb, mid);
                let (ca, cb) = (self.continental[a], self.continental[b]);
                if ca && cb {
                    // Each boundary edge is seen from both sides: half each.
                    let u = rel.dot(toward_b);
                    let t = (rel - toward_b * u).length();
                    let len = 0.5 * faces[k] * self.radius_m * dt;
                    if u < 0.0 {
                        self.budget.continental_divergence_m2 += -u * len;
                    }
                    self.budget.continental_shear_m2 += t * len;
                }
                // Diagnostics only: the boundary direction smoothed over two
                // rings of cells (so that motion along a staircase boundary
                // does not count as opening and closing), and the face's
                // length projected onto it.
                let n = self.boundary_normal(a, pa, pb).unwrap_or(toward_b);
                let proj = toward_b.dot(n).abs() * faces[k] * self.radius_m;
                if rel.dot(n) < 0.0 && !ca && !cb {
                    // Seen from both sides: half each.
                    turnover.ridge_m += 0.5 * proj;
                    turnover.ridge_flux += -rel.dot(n) * 0.5 * proj;
                    if -rel.dot(n) < SLOW_SPREADING_M_S {
                        turnover.slow_ridge_m += 0.5 * proj;
                    }
                }
                if rel.dot(toward_b) <= 0.0 {
                    // Diverging: ridge push moves the plate away from the
                    // boundary (a fraction of slab pull; chosen, not derived).
                    // It is the gravitational slide of young oceanic
                    // lithosphere off a ridge, so only where both sides are
                    // oceanic: a continent pulling apart has no ridge.
                    if !ca && !cb {
                        torque[pa as usize] += pos[a].cross(toward_b) * (-RIDGE_PUSH * faces[k]);
                    }
                    continue;
                }
                if ca && cb {
                    self.budget.collision_contact_m_s += 0.5 * faces[k] * self.radius_m * dt;
                    // Each boundary edge is seen from both sides: half each.
                    self.budget.collision_convergence_m3 += 0.5
                        * rel.dot(toward_b)
                        * faces[k]
                        * self.radius_m
                        * self.thickness_m[a].min(self.thickness_m[b])
                        * dt;
                }
                let force = if ca && cb {
                    // Buoyant continental lithosphere resists convergence
                    // (twice a slab's pull; chosen, not derived).
                    -2.0
                } else if !ca && (cb || self.age_s[a] > self.age_s[b]) {
                    // a subducts: its slab pulls it toward the trench (the
                    // share not passed on through mantle flow, see below).
                    1.0
                } else {
                    0.0
                };
                let applied = if force > 0.0 {
                    force * (1.0 - self.p.slab_suction_fraction)
                } else {
                    force
                };
                if applied != 0.0 {
                    torque[pa as usize] += pos[a].cross(toward_b) * (applied * faces[k]);
                }
                if force > 0.0 {
                    turnover.trench_m += proj;
                    turnover.trench_flux += rel.dot(n).max(0.0) * proj;
                    slab[a] = true;
                    arcs.push((b, a, faces[k] * self.radius_m));
                }
            }
        }
        self.slab_cell = slab;
        self.turnover = turnover;
        let (area, cont) = self.plate_areas();
        let drag = 1.0 / self.p.continental_speed_factor.max(1e-3) - 1.0;
        self.add_mantle_flow_torque(&arcs, drag, &mut torque);
        let g = &self.grid;
        let pos = g.positions();
        let mut drive: Vec<Vec3> = (0..np)
            .map(|i| {
                if !self.alive[i] || area[i] <= 0.0 {
                    return Vec3::ZERO;
                }
                // Basal drag (more under continents) plus boundary
                // resistance, in sr: perimeter (rad) times the drag length.
                let edge = self.p.edge_drag_length_m / self.radius_m * perimeter[i];
                torque[i] / (area[i] * (1.0 + drag * cont[i] / area[i]) + edge)
            })
            .collect();
        // Scale the driven motion to the mean speed (its shape matters, not its units).
        let mut s = NeumaierSum::new();
        let mut wsum = NeumaierSum::new();
        for c in 0..self.plate.len() {
            let w = drive[self.plate[c] as usize];
            s.add((w.cross(pos[c]) * self.radius_m).length() * g.areas()[c]);
            wsum.add(g.areas()[c]);
        }
        let mean = s.value() / wsum.value();
        let typical = self.p.mean_plate_speed_m_s / self.radius_m;
        if mean > 0.0 {
            let k = Self::smoothed_scale(
                &mut self.drive_scale_ln,
                self.p.mean_plate_speed_m_s / mean,
                dt / self.p.motion_time_s,
            );
            drive.iter_mut().for_each(|w| *w = *w * k);
        }
        let a = (dt / self.p.motion_time_s).min(1.0);
        let sigma = self.p.motion_noise * typical * (2.0 * a).sqrt();
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for i in 0..np {
            if !self.alive[i] {
                continue;
            }
            let noise = Vec3::new(
                self.rng.gaussian(),
                self.rng.gaussian(),
                self.rng.gaussian(),
            ) * (sigma / 3f64.sqrt());
            self.random_omega[i] = self.random_omega[i] * (1.0 - a) + noise;
            self.omega[i] = drive[i] + self.random_omega[i];
        }
        self.normalize_motion(dt);
        self.add_arcs(&arcs, dt);
    }

    /// Slab suction: the slabs at trenches (`arcs`: overriding cell,
    /// subducting cell, trench length m) are sinks of a smooth flow along
    /// the base of the lithosphere, `u = ∇φ` with `(−∇² + κ²) φ = q`, q the
    /// slab length per unit area split between the cells either side of the
    /// trench. The divergence `κ²φ − q` is the sink plus a spread-out
    /// return upwelling, so mass is conserved. Each plate's base is coupled
    /// to the flow as to basal drag (1 + `drag` under continental crust),
    /// and the traction is scaled so that its total magnitude is the
    /// suction share of the slab force (force 1 per unit trench length, in
    /// the units of the boundary torques). Adds each plate's traction
    /// torque to `torque`.
    fn add_mantle_flow_torque(
        &mut self,
        arcs: &[(usize, usize, f64)],
        drag: f64,
        torque: &mut [Vec3],
    ) {
        let s = self.p.slab_suction_fraction;
        if s <= 0.0 || arcs.is_empty() {
            return;
        }
        let g = &self.grid;
        let n = self.plate.len();
        let areas = g.areas();
        let mut q = vec![0.0; n];
        let mut slab = 0.0;
        for &(over, sub, len_m) in arcs {
            let len = len_m / self.radius_m;
            q[over] += 0.5 * len / areas[over];
            q[sub] += 0.5 * len / areas[sub];
            slab += len;
        }
        let Some(m) = self.mantle.as_mut() else {
            return;
        };
        let qc = crate::grid::transfer::restrict_conservative(g, &m.grid, &m.parents, &q);
        let kappa = 1.0 / self.p.mantle_flow_length;
        crate::grid::ops::screened_poisson(&m.grid, &qc, kappa, &mut m.phi, 1e-6, 2000);
        let phi: Vec<f64> = m.stencils.iter().map(|st| st.apply(&m.phi)).collect();
        let u = crate::grid::ops::surface_gradient(g, &phi, 1.0);
        let pos = g.positions();
        let coupling = |c: usize| 1.0 + if self.continental[c] { drag } else { 0.0 };
        let total = crate::math::stable_sum((0..n).map(|c| coupling(c) * u[c].length() * areas[c]));
        if total <= 0.0 {
            return;
        }
        let k = s * slab / total;
        let mut t = vec![Vec3::ZERO; torque.len()];
        for c in 0..n {
            t[self.plate[c] as usize] += pos[c].cross(u[c]) * (k * coupling(c) * areas[c]);
        }
        for (a, b) in torque.iter_mut().zip(t) {
            *a += b;
        }
    }

    /// Carries every volcano with its plate; drops those whose crust was
    /// consumed (the cell under them now belongs to another plate).
    fn move_volcanoes(&mut self, dt: f64) {
        let g = &self.grid;
        let omega = &self.omega;
        let plate = &self.plate;
        self.volcanoes.retain_mut(|v| {
            let here = plate[g.locate(v.position) as usize];
            v.plate = here;
            let w = omega[here as usize];
            let speed = w.length();
            if speed > 0.0 {
                v.position = v.position.rotate_about(w / speed, speed * dt);
            }
            v.age_s += dt;
            true
        });
    }

    /// Plumes erupt at the end of each step; volcanoes on crust that was
    /// subducted this step are removed first.
    fn erupt(&mut self, dt: f64) {
        let g = &self.grid;
        let plate = &self.plate;
        self.volcanoes
            .retain(|v| plate[g.locate(v.position) as usize] == v.plate);
        let remaining = self.p.duration_s - self.time_s - dt;
        // Flux pulses: ln F is an Ornstein–Uhlenbeck process (σ = 0.6,
        // correlation time 10 Myr; chosen, not derived).
        let tau = 10.0 * 3.15576e13;
        let a = (dt / tau).min(1.0);
        for i in 0..self.plumes.len() {
            let pl = self.plumes[i];
            let noise = self.plume_rng.gaussian();
            self.plumes[i].log_flux = pl.log_flux * (1.0 - a) + 0.6 * (2.0 * a).sqrt() * noise;
            if remaining > pl.started_s {
                continue; // not yet active
            }
            let c = g.locate(pl.position) as usize;
            if self.continental[c] {
                continue;
            }
            let flux = det::exp(self.plumes[i].log_flux);
            let mean = dt / self.p.hotspots.interval_s * flux;
            // Poisson count.
            let rng = &mut self.plume_rng;
            let (mut k, mut prod, limit) = (0usize, rng.next_f64(), det::exp(-mean));
            while prod > limit && k < 50 {
                k += 1;
                prod *= rng.next_f64();
            }
            for _ in 0..k {
                // Vents scatter about the plume (about 20 km; chosen).
                let jitter = rng.unit_vector().tangent_at(pl.position) * (20.0e3 / self.radius_m);
                let position = (pl.position + jitter).normalize();
                // Edifice sizes vary (lognormal, σ = 0.4; chosen).
                let size = det::exp(0.4 * rng.gaussian());
                self.volcanoes.push(Volcano {
                    position,
                    plate: self.plate[c],
                    size,
                    age_s: rng.next_f64() * dt,
                    plume: i as u32,
                });
            }
        }
    }

    /// Arc magmatism: crust added one cell behind each subducting edge on
    /// the overriding plate (the neighbour of the overriding boundary cell
    /// farthest from the trench; the boundary cell itself if it has none).
    fn add_arcs(&mut self, arcs: &[(usize, usize, f64)], dt: f64) {
        if self.p.arc_rate_m2_s <= 0.0 {
            return;
        }
        let g = &self.grid;
        let pos = g.positions();
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let mut added = NeumaierSum::new();
        let mut to_cont = NeumaierSum::new();
        let mut adds: Vec<(usize, f64)> = Vec::with_capacity(arcs.len());
        for &(b, a, len) in arcs {
            let target = nb[off[b] as usize..off[b + 1] as usize]
                .iter()
                .map(|&m| m as usize)
                .filter(|&m| self.plate[m] == self.plate[b])
                .max_by(|&x, &y| {
                    pos[x]
                        .angle_to(pos[a])
                        .total_cmp(&pos[y].angle_to(pos[a]))
                        .then(y.cmp(&x))
                })
                .unwrap_or(b);
            adds.push((target, self.p.arc_rate_m2_s * dt * len));
        }
        for (c, v) in adds {
            let dh = v / self.area_m2(c);
            self.thickness_m[c] += dh;
            self.arc_m[c] += dh;
            self.arc_age_s[c] = 0.0;
            added.add(v);
            if !self.continental[c] && self.thickness_m[c] >= self.p.arc_continental_thickness_m {
                self.absorb_sediment(c);
                self.continental[c] = true;
                self.age_s[c] = 0.0;
                self.terrane[c] = u32::MAX;
                self.origin[c] = Origin::Arc;
                to_cont.add(self.thickness_m[c] * self.area_m2(c));
            }
        }
        self.budget.arc_added_m3 += added.value();
        self.budget.arc_to_continental_m3 += to_cont.value();
        // Recycling at the overriding boundary cell.
        let mut recycled = NeumaierSum::new();
        let mut recycled_cont = NeumaierSum::new();
        for &(b, _, len) in arcs {
            let a = self.area_m2(b);
            let want = self.p.recycling_rate_m2_s * dt * len / a;
            let floor = if self.continental[b] {
                self.p.oceanic_thickness_m
            } else {
                self.p.oceanic_thickness_m.min(self.thickness_m[b])
            };
            let dh = want.min((self.thickness_m[b] - floor).max(0.0));
            if dh <= 0.0 {
                continue;
            }
            self.thickness_m[b] -= dh;
            self.arc_m[b] = (self.arc_m[b] - dh).max(0.0);
            recycled.add(dh * a);
            if self.continental[b] {
                recycled_cont.add(dh * a);
            }
        }
        self.budget.recycled_m3 += recycled.value();
        self.budget.recycled_continental_m3 += recycled_cont.value();
    }

    fn advect(&mut self, dt: f64) {
        let n = self.plate.len();
        let g = &self.grid;
        let pos = g.positions();
        // Back-rotation of every live plate.
        let back: Vec<Option<(u32, Vec3, f64)>> = self
            .omega
            .iter()
            .enumerate()
            .map(|(i, w)| {
                if !self.alive[i] {
                    return None;
                }
                let speed = w.length();
                if speed > 0.0 {
                    Some((i as u32, *w / speed, -speed * dt))
                } else {
                    Some((i as u32, Vec3::new(0.0, 0.0, 1.0), 0.0))
                }
            })
            .collect();
        let claims: Vec<Vec<Claim>> = (0..n)
            .into_par_iter()
            .map(|c| {
                let mut out = Vec::new();
                for (pl, axis, angle) in back.iter().flatten() {
                    let x = pos[c].rotate_about(*axis, *angle);
                    let src = g.locate_from(x, c as u32);
                    if self.plate[src as usize] == *pl {
                        out.push((*pl, src));
                    }
                }
                out
            })
            .collect();
        let resolved: Vec<Resolved> = claims.par_iter().map(|cl| self.resolve(cl, dt)).collect();

        // Gaps: assign to the neighbouring plate in synchronized waves.
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let mut plate: Vec<u32> = resolved.iter().map(|r| r.plate).collect();
        let mut assigned: Vec<bool> = resolved.iter().map(|r| !r.gap).collect();
        loop {
            let mut wave: Vec<(usize, u32)> = Vec::new();
            for c in 0..n {
                if assigned[c] {
                    continue;
                }
                let mut count: BTreeMap<u32, usize> = BTreeMap::new();
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    if assigned[m as usize] {
                        *count.entry(plate[m as usize]).or_default() += 1;
                    }
                }
                if let Some((&pl, _)) = count.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
                {
                    wave.push((c, pl));
                }
            }
            if wave.is_empty() {
                break;
            }
            for (c, pl) in wave {
                plate[c] = pl;
                assigned[c] = true;
            }
        }

        let before = self.continental_volume();
        let sediment_before = self.ocean_sediment_volume();
        let mut sediment_subducted = NeumaierSum::new();
        let mut subducted = NeumaierSum::new();
        let mut transfer = NeumaierSum::new();
        let mut created = NeumaierSum::new();
        let mut lost = NeumaierSum::new();
        let hole: Vec<bool> = (0..n)
            .map(|c| {
                resolved[c].gap
                    && nb[off[c] as usize..off[c + 1] as usize]
                        .iter()
                        .all(|&m| !resolved[m as usize].gap && plate[m as usize] == plate[c])
            })
            .collect();
        for c in 0..n {
            let r = &resolved[c];
            let a = self.area_m2(c);
            self.plate[c] = plate[c];
            let ring = &nb[off[c] as usize..off[c + 1] as usize];
            if hole[c] {
                // A hole inside one plate: rigid rotation leaves none, so it
                // is a resampling artefact (a rotated point landing on the
                // wrong side of a jagged boundary). The plate's own crust
                // fills it, as its neighbours have it. Its crust is that of
                // its neighbours spread over one more cell, so continental
                // volume is taken from them below (not created).
                let cont = ring
                    .iter()
                    .filter(|&&m| resolved[m as usize].continental)
                    .count();
                let is_cont = 2 * cont > ring.len();
                let same: Vec<&Resolved> = ring
                    .iter()
                    .map(|&m| &resolved[m as usize])
                    .filter(|q| q.continental == is_cont)
                    .collect();
                let k = same.len() as f64;
                let first = same[0];
                let thickness = same.iter().map(|q| q.thickness).sum::<f64>() / k;
                self.continental[c] = is_cont;
                self.thickness_m[c] = thickness;
                self.age_s[c] = same.iter().map(|q| q.age).sum::<f64>() / k;
                self.orogen_age_s[c] = first.orogen_age;
                self.rift_age_s[c] = first.rift_age;
                self.terrane[c] = first.terrane;
                self.origin[c] = first.origin;
                self.arc_m[c] = (same.iter().map(|q| q.arc).sum::<f64>() / k).clamp(0.0, thickness);
                self.arc_age_s[c] = first.arc_age;
                self.sediment_m[c] = if is_cont {
                    0.0
                } else {
                    same.iter().map(|q| q.sediment).sum::<f64>() / k
                };
                if self.window_started {
                    self.window_start_m[c] = same.iter().map(|q| q.window_start).sum::<f64>() / k;
                }
                self.budget.resampling_hole_cells += 1;
            } else if r.gap {
                self.continental[c] = false;
                self.thickness_m[c] = self.p.oceanic_thickness_m;
                self.age_s[c] = 0.5 * dt;
                self.orogen_age_s[c] = f64::INFINITY;
                self.rift_age_s[c] = f64::INFINITY;
                self.terrane[c] = u32::MAX;
                self.origin[c] = Origin::Oceanic;
                self.arc_m[c] = 0.0;
                self.arc_age_s[c] = f64::INFINITY;
                self.sediment_m[c] = 0.0;
                if self.window_started {
                    self.window_start_m[c] = self.p.oceanic_thickness_m;
                }
                created.add(self.p.oceanic_thickness_m * a);
                self.turnover.created_m2 += a;
            } else {
                self.continental[c] = r.continental;
                self.thickness_m[c] = r.thickness;
                self.age_s[c] = r.age;
                self.orogen_age_s[c] = r.orogen_age;
                self.rift_age_s[c] = r.rift_age;
                self.terrane[c] = r.terrane;
                self.origin[c] = r.origin;
                self.arc_m[c] = r.arc;
                self.arc_age_s[c] = r.arc_age;
                self.sediment_m[c] = r.sediment;
                if self.window_started {
                    self.window_start_m[c] = r.window_start;
                }
                subducted.add(r.subducted_m * a);
                sediment_subducted.add(r.subducted_sediment_m * a);
                self.turnover.subducted_m2 += r.subducted_cells as f64 * a;
                transfer.add(r.transfer_m * a);
                lost.add(r.lost_m * a);
                for &(w, l) in &r.collisions {
                    *self.collision_area.entry((w.min(l), w.max(l))).or_default() += a;
                }
            }
        }
        // A gap mostly surrounded by continental crust is stretched
        // continent, not new ocean: the crust of its continental neighbours
        // is shared over one more cell (conserving volume), thinning it as a
        // rift does before the continent breaks.
        // Continental holes: the volume they were given comes from the
        // plate's continental crust within two cells, scaled down together,
        // so a hole neither creates crust nor charges every continent for it.
        for c in 0..n {
            if !hole[c] || !self.continental[c] {
                continue;
            }
            let pc = self.plate[c];
            let mut near: Vec<usize> = Vec::new();
            for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                near.push(m as usize);
                for &k in &nb[off[m as usize] as usize..off[m as usize + 1] as usize] {
                    near.push(k as usize);
                }
            }
            near.sort_unstable();
            near.dedup();
            near.retain(|&m| m != c && self.continental[m] && self.plate[m] == pc);
            let v: f64 = near
                .iter()
                .map(|&m| self.thickness_m[m] * self.area_m2(m))
                .sum();
            let add = self.thickness_m[c] * self.area_m2(c);
            if v <= 0.0 {
                continue;
            }
            let k = v / (v + add);
            for &m in near.iter().chain(std::iter::once(&c)) {
                self.thickness_m[m] *= k;
                self.arc_m[m] *= k;
                if self.window_started {
                    self.window_start_m[m] *= k;
                }
            }
        }
        let mut stretched = 0usize;
        for c in 0..n {
            if !resolved[c].gap || hole[c] {
                continue;
            }
            let ns: Vec<usize> = nb[off[c] as usize..off[c + 1] as usize]
                .iter()
                .map(|&m| m as usize)
                .filter(|&m| self.continental[m])
                .collect();
            if ns.len() * 3 < (off[c + 1] - off[c]) as usize * 2 {
                continue; // fewer than two thirds continental: an ocean opens
            }
            let a_c = self.area_m2(c);
            let (mut v, mut a) = (0.0, a_c);
            for &m in &ns {
                v += self.thickness_m[m] * self.area_m2(m);
                a += self.area_m2(m);
            }
            let h = v / a;
            // Beyond about half the normal thickness the continent breaks
            // and an ocean opens instead (rifted margins thin by β ≈ 2–4
            // before breakup; the threshold is chosen within that range).
            if h < 0.5 * self.p.continental_thickness_m {
                continue;
            }
            for &m in &ns {
                let h0 = self.thickness_m[m];
                if h0 > 0.0 {
                    self.arc_m[m] = (self.arc_m[m] * (h / h0)).clamp(0.0, h);
                }
                self.thickness_m[m] = h;
                self.rift_age_s[m] = 0.0;
            }
            self.rift_age_s[c] = 0.0;
            created.add(-self.p.oceanic_thickness_m * a_c);
            self.turnover.created_m2 -= a_c;
            self.continental[c] = true;
            self.thickness_m[c] = h;
            self.age_s[c] = self.age_s[ns[0]];
            self.terrane[c] = self.terrane[ns[0]];
            self.origin[c] = Origin::Stretched;
            self.budget.stretched_area_m2 += a_c;
            // Where it happened: inside one plate (a resampling hole), or
            // between two plates diverging or not diverging across the gap.
            let pc = self.plate[c];
            let other: Vec<usize> = ns
                .iter()
                .copied()
                .filter(|&m| self.plate[m] != pc)
                .collect();
            if other.is_empty() {
                self.budget.stretched_within_plate_m2 += a_c;
            } else {
                let po = self.plate[other[0]];
                let mut x1 = Vec3::ZERO;
                let mut x2 = Vec3::ZERO;
                for &m in &ns {
                    if self.plate[m] == pc {
                        x1 += pos[m];
                    } else if self.plate[m] == po {
                        x2 += pos[m];
                    }
                }
                let x = pos[c];
                let nrm = if x1.length() > 0.0 {
                    (x2.normalize() - x1.normalize()).tangent_at(x)
                } else {
                    (x2.normalize() - x).tangent_at(x)
                };
                let u = if nrm.length() > 1e-12 {
                    (self.velocity(pc, x) - self.velocity(po, x)).dot(nrm.normalize())
                } else {
                    0.0
                };
                if u < 0.0 {
                    self.budget.stretched_diverging_m2 += a_c;
                } else {
                    self.budget.stretched_other_m2 += a_c;
                }
            }
            self.arc_m[c] = 0.0;
            self.arc_age_s[c] = f64::INFINITY;
            if self.window_started {
                self.window_start_m[c] = h;
            }
            stretched += 1;
        }
        self.budget.stretched_cells += stretched as u64;
        // Collisional transfers move volume between cells, and continental
        // subduction removes some; any other change in continental volume
        // comes from resampling.
        let expected = before - lost.value();
        let after = self.continental_volume();
        let resampling = after - expected;
        // Correct it: scale continental thickness uniformly so volume is
        // conserved exactly; the size of the correction is reported.
        if after > 0.0 {
            let k = expected / after;
            for c in 0..n {
                if self.continental[c] {
                    self.thickness_m[c] *= k;
                    self.arc_m[c] *= k;
                }
            }
            self.budget.resampling_max_rescale =
                self.budget.resampling_max_rescale.max((k - 1.0).abs());
            self.budget.resampling_rescale_product *= k;
        }
        self.budget.subducted_oceanic_m3 += subducted.value();
        self.budget.ocean_sediment_subducted_m3 += sediment_subducted.value();
        // Sediment volume not explained by subduction moved with resampling.
        self.budget.ocean_sediment_resampling_m3 +=
            self.ocean_sediment_volume() - sediment_before + sediment_subducted.value();
        self.budget.collision_transfer_m3 += transfer.value();
        self.budget.collision_recycled_m3 += lost.value();
        self.budget.created_oceanic_m3 += created.value();
        self.budget.resampling_continental_m3 += resampling;
        self.budget.resampling_continental_abs_m3 += resampling.abs();
    }

    fn resolve(&self, claims: &[Claim], dt: f64) -> Resolved {
        if claims.is_empty() {
            return Resolved {
                plate: u32::MAX,
                gap: true,
                continental: false,
                thickness: 0.0,
                age: 0.0,
                orogen_age: f64::INFINITY,
                rift_age: f64::INFINITY,
                terrane: u32::MAX,
                origin: Origin::Oceanic,
                arc: 0.0,
                arc_age: f64::INFINITY,
                window_start: 0.0,
                sediment: 0.0,
                subducted_m: 0.0,
                subducted_sediment_m: 0.0,
                subducted_cells: 0,
                transfer_m: 0.0,
                lost_m: 0.0,
                collisions: Vec::new(),
            };
        }
        // Buoyancy order: continental above oceanic; thicker continental on
        // top; younger oceanic on top; ties to the lower plate id.
        let better = |a: &Claim, b: &Claim| -> bool {
            let (sa, sb) = (a.1 as usize, b.1 as usize);
            let (ca, cb) = (self.continental[sa], self.continental[sb]);
            if ca != cb {
                return ca;
            }
            let (ka, kb) = if ca {
                (self.thickness_m[sa], self.thickness_m[sb])
            } else {
                (-self.age_s[sa], -self.age_s[sb])
            };
            if ka != kb {
                return ka > kb;
            }
            a.0 < b.0
        };
        let mut win = claims[0];
        for c in &claims[1..] {
            if better(c, &win) {
                win = *c;
            }
        }
        let s = win.1 as usize;
        let mut r = Resolved {
            plate: win.0,
            gap: false,
            continental: self.continental[s],
            thickness: self.thickness_m[s],
            age: self.age_s[s] + dt,
            orogen_age: self.orogen_age_s[s] + dt,
            rift_age: self.rift_age_s[s] + dt,
            terrane: self.terrane[s],
            origin: self.origin[s],
            arc: self.arc_m[s],
            arc_age: self.arc_age_s[s] + dt,
            window_start: self.window_start_m.get(s).copied().unwrap_or(0.0),
            sediment: self.sediment_m[s],
            subducted_m: 0.0,
            subducted_sediment_m: 0.0,
            subducted_cells: 0,
            transfer_m: 0.0,
            lost_m: 0.0,
            collisions: Vec::new(),
        };
        for c in claims {
            if c.0 == win.0 {
                continue;
            }
            let l = c.1 as usize;
            if self.continental[l] {
                // Only a continental winner can beat continental crust. Part
                // of the underthrust crust is added to it; the rest sinks
                // into the mantle (continental subduction).
                let f = self.p.collision_retained_fraction;
                r.thickness += f * self.thickness_m[l];
                r.transfer_m += f * self.thickness_m[l];
                r.lost_m += (1.0 - f) * self.thickness_m[l];
                r.arc += f * self.arc_m[l];
                r.orogen_age = 0.0;
                r.collisions.push((win.0, c.0));
            } else {
                r.subducted_m += self.thickness_m[l];
                r.subducted_sediment_m += self.sediment_m[l];
                r.subducted_cells += 1;
            }
        }
        r
    }

    /// Returns the sea level after denudation and after fill (with a sea).
    fn relax(&mut self, dt: f64) -> (Option<f64>, Option<f64>) {
        let mut seas = (None, None);
        if let Some(bl) = self.p.base_level {
            seas.0 = self.denude(&bl, dt);
            seas.1 = self.sea_now();
        }
        // Flow and spreading mix the column: arc crust keeps its share.
        let before = self.thickness_m.clone();
        self.flow_and_spread(dt);
        self.keep_arc_share(&before);
        seas
    }

    /// Scales each cell's arc crust with its thickness since `before`, so it
    /// stays the same share of a column that was mixed or redistributed.
    fn keep_arc_share(&mut self, before: &[f64]) {
        for (c, &h0) in before.iter().enumerate() {
            let h = self.thickness_m[c];
            if h0 > 0.0 && h != h0 {
                self.arc_m[c] = (self.arc_m[c] * (h / h0)).clamp(0.0, h);
            }
        }
    }

    fn flow_and_spread(&mut self, dt: f64) {
        let n = self.plate.len();
        let h_max = self.p.max_thickness_m;
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let areas = g.areas();
        // Lower-crustal flow: finite-volume nonlinear diffusion of
        // thickness between continental cells. Only thickened crust flows:
        // its Moho is hot enough for a weak lower-crustal channel, whose
        // thickness is the crust above the normal continental thickness,
        // and channel flux grows as its thickness cubed (Bird 1991). So the
        // diffusivity is the full value at the gravitational maximum,
        // scaled by ((h − h_normal)/(h_max − h_normal))³, and zero for crust
        // of normal thickness or thinner (cratons and rifted margins are
        // rigid). Face diffusivity is the mean of the two cells'.
        let faces = g.face_lengths();
        let dists = g.center_distances();
        let kappa = self.p.spreading_diffusivity_m2_s / (self.radius_m * self.radius_m); // sr/s
        if kappa > 0.0 {
            // Stable explicit substeps: κ dt Σ(face/dist) / area ≤ 0.5.
            let mut worst = 0.0f64;
            for c in 0..n {
                let mut sum = 0.0;
                for k in off[c] as usize..off[c + 1] as usize {
                    sum += faces[k] / dists[k];
                }
                worst = worst.max(sum / areas[c]);
            }
            let subs = ((kappa * dt * worst / 0.5).ceil() as usize).max(1);
            let h = dt / subs as f64;
            let h_normal = self.p.continental_thickness_m;
            let span = (h_max - h_normal).max(1.0);
            for _ in 0..subs {
                let weak: Vec<f64> = (0..n)
                    .map(|c| {
                        if self.continental[c] {
                            ((self.thickness_m[c] - h_normal) / span)
                                .clamp(0.0, 1.0)
                                .powi(3)
                        } else {
                            0.0
                        }
                    })
                    .collect();
                if weak.iter().all(|&x| x == 0.0) {
                    break;
                }
                let delta: Vec<f64> = (0..n)
                    .into_par_iter()
                    .map(|c| {
                        if !self.continental[c] {
                            return 0.0;
                        }
                        let mut flux = 0.0;
                        for k in off[c] as usize..off[c + 1] as usize {
                            let m = nb[k] as usize;
                            // Lower-crustal flow ignores plate boundaries
                            // inside continents.
                            if self.continental[m] {
                                flux += 0.5 * (weak[c] + weak[m]) * faces[k] / dists[k]
                                    * (self.thickness_m[m] - self.thickness_m[c]);
                            }
                        }
                        kappa * h * flux / areas[c]
                    })
                    .collect();
                #[allow(clippy::needless_range_loop)] // several parallel arrays
                for c in 0..n {
                    self.thickness_m[c] += delta[c];
                }
            }
        }
        // Gravitational spreading of crust above the maximum, to continental
        // neighbours on the same plate, by volume.
        for _ in 0..64 {
            let mut delta = vec![0.0f64; n]; // volume change (sr·m)
            let mut any = false;
            for c in 0..n {
                let excess = self.thickness_m[c] - h_max;
                if !self.continental[c] || excess <= 0.0 {
                    continue;
                }
                let targets: Vec<usize> = nb[off[c] as usize..off[c + 1] as usize]
                    .iter()
                    .map(|&m| m as usize)
                    .filter(|&m| {
                        self.continental[m]
                            && self.plate[m] == self.plate[c]
                            && self.thickness_m[m] < self.thickness_m[c]
                    })
                    .collect();
                if targets.is_empty() {
                    continue;
                }
                any = true;
                let v = excess * areas[c];
                delta[c] -= v;
                for &m in &targets {
                    delta[m] += v / targets.len() as f64;
                }
            }
            if !any {
                break;
            }
            for c in 0..n {
                if delta[c] != 0.0 {
                    self.thickness_m[c] += delta[c] / areas[c];
                    if delta[c] > 0.0 && self.orogen_age_s[c] > 0.0 {
                        self.orogen_age_s[c] = 0.0;
                    }
                }
            }
        }
    }

    /// Isostatic factor 1 − ρ/ρm of a cell's crust.
    fn buoyancy(&self, bl: &BaseLevel, c: usize) -> f64 {
        let rho = if self.continental[c] {
            bl.continental_density_kg_m3
        } else {
            bl.oceanic_density_kg_m3
        };
        1.0 - rho / bl.mantle_density_kg_m3
    }

    /// Dry surface of every cell (m, in an arbitrary common frame): Airy
    /// isostasy and plate cooling, as in `core.isostasy` without elastic
    /// support or dynamic topography. Continents are old: at the asymptote.
    pub fn surface(&self, bl: &BaseLevel) -> Vec<f64> {
        let asymptote =
            0.5 * bl.thermal_expansion_per_k * bl.plate_delta_t_k * bl.plate_thickness_m;
        (0..self.plate.len())
            .into_par_iter()
            .map(|c| {
                let cooling = if self.continental[c] {
                    asymptote
                } else {
                    crate::processes::isostasy::plate_subsidence(
                        bl.thermal_expansion_per_k,
                        bl.plate_delta_t_k,
                        bl.plate_thickness_m,
                        bl.thermal_diffusivity_m2_s,
                        self.age_s[c].max(0.0),
                    )
                };
                self.thickness_m[c] * self.buoyancy(bl, c)
                    + self.sediment_m[c]
                        * (1.0 - bl.sediment_density_kg_m3 / bl.mantle_density_kg_m3)
                    - cooling
            })
            .collect()
    }

    /// Denudation above sea level and sediment fill below it (see the
    /// module documentation). Returns the sea level after denudation and
    /// before fill.
    fn denude(&mut self, bl: &BaseLevel, dt: f64) -> Option<f64> {
        let n = self.plate.len();
        let e = self.surface(bl);
        let areas = self.grid.areas();
        let total = crate::math::stable_sum(areas.iter().copied());
        let load = bl.mantle_density_kg_m3 / (bl.mantle_density_kg_m3 - bl.water_density_kg_m3);
        let Some(sea) = crate::processes::ocean::sea_level(&e, areas, bl.water_gel_m * total, load)
        else {
            self.sea_level_m = None;
            return None;
        };
        self.sea_level_m = Some(sea);
        // Erosion: e − sea decays as exp(−f t / τ) for rock removal
        // (e − sea) / τ.
        let mut denuded = NeumaierSum::new();
        let mut eroding = vec![false; n];
        let active = self.time_s < self.p.duration_s - self.p.denudation_handoff_s;
        for c in 0..n {
            if e[c] <= sea {
                continue;
            }
            eroding[c] = true;
            if !active {
                // Handed off: land is still the source the remaining pool
                // fills out from, but is not worn down.
                continue;
            }
            let f = self.buoyancy(bl, c);
            // dx/dt = −f·x_ref·(x/x_ref)^p/τ for height x, solved exactly.
            let x0 = e[c] - sea;
            let (xr, pw, tau) = (
                self.p.denudation_reference_height_m,
                self.p.denudation_exponent,
                self.p.denudation_time_s,
            );
            let x1 = if (pw - 1.0).abs() < 1e-12 {
                x0 * det::exp(-f * dt / tau)
            } else {
                let u = (x0 / xr).powf(1.0 - pw) + (pw - 1.0) * f * dt / tau;
                xr * u.powf(1.0 / (1.0 - pw))
            };
            // A sediment layer is worn away first (its own buoyancy).
            let mut dx = x0 - x1;
            let mut sed = 0.0;
            if self.sediment_m[c] > 0.0 {
                let fs = 1.0 - bl.sediment_density_kg_m3 / bl.mantle_density_kg_m3;
                sed = (dx / fs).min(self.sediment_m[c]);
                self.sediment_m[c] -= sed;
                dx -= sed * fs;
                self.budget.ocean_sediment_eroded_m3 += sed * self.area_m2(c);
            }
            let dh = dx / f;
            let dh = dh.min(self.thickness_m[c]);
            self.thickness_m[c] -= dh;
            self.arc_m[c] = (self.arc_m[c] - dh).max(0.0);
            let v = (dh + sed) * self.area_m2(c);
            denuded.add(v);
            self.margin_pool[self.plate[c] as usize] += v;
        }
        self.budget.denuded_m3 += denuded.value();
        // Fill: up to `shelf_depth_m` of water (dry frame: / load).
        let shelf = sea - self.p.shelf_depth_m / load;
        let mut e = e;
        for c in 0..n {
            if eroding[c] {
                e[c] = self.surface_of(bl, c);
            }
        }
        let after = crate::processes::ocean::sea_level(&e, areas, bl.water_gel_m * total, load);
        self.fill(bl, &e, shelf, &eroding);
        after
    }

    /// Dry surface of one cell (see [`Self::surface`]).
    fn surface_of(&self, bl: &BaseLevel, c: usize) -> f64 {
        let cooling = if self.continental[c] {
            0.5 * bl.thermal_expansion_per_k * bl.plate_delta_t_k * bl.plate_thickness_m
        } else {
            crate::processes::isostasy::plate_subsidence(
                bl.thermal_expansion_per_k,
                bl.plate_delta_t_k,
                bl.plate_thickness_m,
                bl.thermal_diffusivity_m2_s,
                self.age_s[c].max(0.0),
            )
        };
        self.thickness_m[c] * self.buoyancy(bl, c)
            + self.sediment_m[c] * (1.0 - bl.sediment_density_kg_m3 / bl.mantle_density_kg_m3)
            - cooling
    }

    /// Fills submerged ground next to land or shelf up to `shelf` from the
    /// pool of the plate whose land it touches (its own plate's if it can):
    /// cells of basins cut off from the open ocean first (they trap all the
    /// sediment that reaches them), then by steps across the plate from
    /// eroding ground, ties in a seeded order. Sediment crosses plate
    /// boundaries. A cell filled to `shelf` becomes continental crust; the
    /// last, partly filled cell of a pool keeps its type.
    fn fill(&mut self, bl: &BaseLevel, e: &[f64], shelf: f64, eroding: &[bool]) {
        let n = self.plate.len();
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let high = |c: usize| e[c] >= shelf;
        // Steps from eroding ground across the plate's land and shelf.
        let mut dist = vec![u32::MAX; n];
        let mut frontier: Vec<usize> = (0..n).filter(|&c| eroding[c]).collect();
        for &c in &frontier {
            dist[c] = 0;
        }
        let mut d = 0;
        while !frontier.is_empty() {
            d += 1;
            let mut next = Vec::new();
            for &c in &frontier {
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let m = m as usize;
                    if dist[m] == u32::MAX && self.plate[m] == self.plate[c] {
                        dist[m] = d;
                        if high(m) {
                            next.push(m);
                        }
                    }
                }
            }
            next.sort_unstable();
            next.dedup();
            frontier = next;
        }
        // Submerged regions; the one with the most area is the open ocean.
        let areas = g.areas();
        let mut region = vec![u32::MAX; n];
        let mut region_area: Vec<f64> = Vec::new();
        for start in 0..n {
            if high(start) || region[start] != u32::MAX {
                continue;
            }
            let id = region_area.len() as u32;
            region[start] = id;
            let mut stack = vec![start];
            let mut a = 0.0;
            while let Some(c) = stack.pop() {
                a += areas[c];
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let m = m as usize;
                    if !high(m) && region[m] == u32::MAX {
                        region[m] = id;
                        stack.push(m);
                    }
                }
            }
            region_area.push(a);
        }
        let open = (0..region_area.len())
            .max_by(|&a, &b| region_area[a].total_cmp(&region_area[b]).then(b.cmp(&a)))
            .map(|i| i as u32);
        let mut cand: BTreeMap<u32, Vec<(u32, u64, usize)>> = BTreeMap::new();
        for c in 0..n {
            if high(c) {
                continue;
            }
            let ns = &nb[off[c] as usize..off[c + 1] as usize];
            let own = self.plate[c];
            let owner = if ns
                .iter()
                .any(|&m| high(m as usize) && self.plate[m as usize] == own)
            {
                Some(own)
            } else {
                ns.iter()
                    .filter(|&&m| high(m as usize))
                    .map(|&m| self.plate[m as usize])
                    .min()
            };
            let Some(pl) = owner else { continue };
            if self.margin_pool[pl as usize] <= 0.0 {
                continue;
            }
            let trapped = Some(region[c]) != open;
            let tie = crate::rng::mix64((c as u64) ^ (self.steps_done << 40));
            let d = if trapped {
                0
            } else {
                ns.iter()
                    .filter(|&&m| self.plate[m as usize] == pl)
                    .map(|&m| dist[m as usize])
                    .min()
                    .unwrap_or(u32::MAX)
                    .saturating_add(1)
            };
            cand.entry(pl).or_default().push((d, tie, c));
        }
        let asymptote =
            0.5 * bl.thermal_expansion_per_k * bl.plate_delta_t_k * bl.plate_thickness_m;
        let fc = 1.0 - bl.continental_density_kg_m3 / bl.mantle_density_kg_m3;
        let fs = 1.0 - bl.sediment_density_kg_m3 / bl.mantle_density_kg_m3;
        let mut deposited = NeumaierSum::new();
        let mut on_ocean = NeumaierSum::new();
        let mut cross_plate = NeumaierSum::new();
        let mut filled_oceanic = NeumaierSum::new();
        for (pl, mut list) in cand {
            list.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            for (_, _, c) in list {
                let pool = self.margin_pool[pl as usize];
                if pool <= 0.0 {
                    break;
                }
                let a = self.area_m2(c);
                if self.p.ocean_sediment_layer && !self.continental[c] {
                    // Sediment on oceanic crust, up to `shelf`.
                    let need = (shelf - e[c]) / fs * a;
                    if need <= 0.0 {
                        continue;
                    }
                    let v = need.min(pool);
                    self.margin_pool[pl as usize] -= v;
                    self.sediment_m[c] += v / a;
                    deposited.add(v);
                    on_ocean.add(v);
                    if self.plate[c] != pl {
                        cross_plate.add(v);
                    }
                    if v < need {
                        break;
                    }
                    continue;
                }
                // Thickness of continental crust standing at `shelf`.
                let full = (shelf + asymptote) / fc;
                let need = (full - self.thickness_m[c]) * a;
                if need <= 0.0 {
                    continue;
                }
                if pool >= need {
                    self.margin_pool[pl as usize] -= need;
                    deposited.add(need);
                    if !self.continental[c] {
                        filled_oceanic.add(self.thickness_m[c] * a);
                        self.absorb_sediment(c);
                        self.continental[c] = true;
                        self.age_s[c] = 0.0;
                        self.terrane[c] = u32::MAX;
                        self.origin[c] = Origin::MarginFill;
                    }
                    self.thickness_m[c] = full;
                } else {
                    self.margin_pool[pl as usize] = 0.0;
                    deposited.add(pool);
                    self.thickness_m[c] += pool / a;
                    break;
                }
            }
        }
        self.budget.deposited_m3 += deposited.value();
        self.budget.ocean_sediment_deposited_m3 += on_ocean.value();
        self.budget.ocean_sediment_cross_plate_m3 += cross_plate.value();
        self.budget.filled_oceanic_m3 += filled_oceanic.value();
    }

    /// Moves plate `from`'s margin pool to plate `to`.
    fn move_pool(&mut self, from: u32, to: u32) {
        let v = std::mem::take(&mut self.margin_pool[from as usize]);
        self.margin_pool[to as usize] += v;
    }

    fn events_step(&mut self, dt: f64) {
        self.remove_small_plates();
        self.suture();
        self.initiate_subduction();
        let (_, cont) = self.plate_areas();
        let min_cont = self.p.rift_min_continent_fraction * 4.0 * crate::math::PI;
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for i in 0..cont.len() {
            if !self.alive[i] || cont[i] < min_cont || self.live_plates() >= self.p.max_plates {
                continue;
            }
            let x = cont[i] / self.p.rift_reference_area_sr;
            let chance = dt / self.p.rift_interval_s * x;
            if self.rng.next_f64() < chance {
                self.rift(i as u32);
            }
        }
    }

    fn live_plates(&self) -> usize {
        self.alive.iter().filter(|a| **a).count()
    }

    /// Plates with fewer than 4 cells join the neighbour they share most edges with.
    fn remove_small_plates(&mut self) {
        let n = self.plate.len();
        let mut count = vec![0usize; self.omega.len()];
        for c in 0..n {
            count[self.plate[c] as usize] += 1;
        }
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for i in 0..self.omega.len() {
            if self.alive[i] && count[i] == 0 {
                self.alive[i] = false;
                self.events.push(Event {
                    time_s: self.time_s,
                    kind: EventKind::PlateRemoved,
                    plate: i as u32,
                    other: u32::MAX,
                    smaller_area_fraction: 0.0,
                });
            }
        }
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        for i in 0..self.omega.len() {
            if !self.alive[i] || count[i] >= 4 || self.live_plates() <= 2 {
                continue;
            }
            let mut shared: BTreeMap<u32, usize> = BTreeMap::new();
            for c in 0..n {
                if self.plate[c] as usize != i {
                    continue;
                }
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let pm = self.plate[m as usize];
                    if pm as usize != i {
                        *shared.entry(pm).or_default() += 1;
                    }
                }
            }
            if let Some((&to, _)) = shared.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
                for c in 0..n {
                    if self.plate[c] as usize == i {
                        self.plate[c] = to;
                    }
                }
                count[to as usize] += count[i];
                count[i] = 0;
                self.alive[i] = false;
                let v = std::mem::take(&mut self.margin_pool[i]);
                self.margin_pool[to as usize] += v;
                self.events.push(Event {
                    time_s: self.time_s,
                    kind: EventKind::PlateRemoved,
                    plate: i as u32,
                    other: to,
                    smaller_area_fraction: 0.0,
                });
            }
        }
    }

    /// Continental collisions that have consumed enough lock the two plates
    /// together.
    fn suture(&mut self) {
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let faces = g.face_lengths();
        let n = self.plate.len();
        // Current continental contact length of each pair (m).
        let mut contact: BTreeMap<(u32, u32), f64> = BTreeMap::new();
        for a in 0..n {
            if !self.continental[a] {
                continue;
            }
            for k in off[a] as usize..off[a + 1] as usize {
                let b = nb[k] as usize;
                if b <= a || !self.continental[b] || self.plate[a] == self.plate[b] {
                    continue;
                }
                let (pa, pb) = (self.plate[a], self.plate[b]);
                *contact.entry((pa.min(pb), pa.max(pb))).or_default() += faces[k] * self.radius_m;
            }
        }
        // A collision ends when contact is lost; only a contact at least
        // four cells long can lock two plates.
        self.collision_area.retain(|k, _| contact.contains_key(k));
        let min_contact = 4.0 * self.p.spacing_m;
        let ready: Vec<(u32, u32)> = self
            .collision_area
            .iter()
            .filter(|(k, area)| {
                let len = contact.get(*k).copied().unwrap_or(0.0);
                self.alive[k.0 as usize]
                    && self.alive[k.1 as usize]
                    && len >= min_contact
                    && **area / len > self.p.collision_lock_shortening_m
            })
            .map(|(k, _)| *k)
            .collect();
        let (area, _) = self.plate_areas();
        for (a, b) in ready {
            if !self.alive[a as usize] || !self.alive[b as usize] || self.live_plates() <= 2 {
                continue;
            }
            let (keep, gone) = if area[a as usize] >= area[b as usize] {
                (a, b)
            } else {
                (b, a)
            };
            let (wa, wb) = (area[keep as usize], area[gone as usize]);
            self.omega[keep as usize] =
                (self.omega[keep as usize] * wa + self.omega[gone as usize] * wb) / (wa + wb);
            self.random_omega[keep as usize] = (self.random_omega[keep as usize] * wa
                + self.random_omega[gone as usize] * wb)
                / (wa + wb);
            for c in 0..n {
                if self.plate[c] == gone {
                    self.plate[c] = keep;
                }
            }
            self.alive[gone as usize] = false;
            self.move_pool(gone, keep);
            self.events.push(Event {
                time_s: self.time_s,
                kind: EventKind::Suture,
                plate: gone,
                other: keep,
                smaller_area_fraction: wb / (4.0 * crate::math::PI),
            });
        }
        let alive = self.alive.clone();
        self.collision_area
            .retain(|k, _| alive[k.0 as usize] && alive[k.1 as usize]);
    }

    /// Split plate `parent` into the cells in `side` (a new plate) and the
    /// rest, with relative angular velocity `rel` of the new plate.
    fn split(&mut self, parent: u32, side: &[bool], rel: Vec3, kind: EventKind) {
        let id = self.omega.len() as u32;
        for (c, s) in side.iter().enumerate() {
            if *s && self.plate[c] == parent {
                self.plate[c] = id;
            }
        }
        let w = self.omega[parent as usize];
        self.omega.push(w + rel * 0.5);
        self.omega[parent as usize] = w - rel * 0.5;
        let r = self.random_omega[parent as usize];
        self.random_omega.push(r + rel * 0.5);
        self.random_omega[parent as usize] = r - rel * 0.5;
        self.alive.push(true);
        self.margin_pool.push(0.0);
        self.last_initiation_s.push(f64::NEG_INFINITY);
        self.fix_fragments(&[parent, id]);
        let (area, _) = self.plate_areas();
        self.events.push(Event {
            time_s: self.time_s,
            kind,
            plate: parent,
            other: id,
            smaller_area_fraction: area[parent as usize].min(area[id as usize])
                / (4.0 * crate::math::PI),
        });
    }

    /// Fragments of the given plates join the neighbouring plate they share
    /// most edges with (plates stay connected).
    fn fix_fragments(&mut self, plates: &[u32]) {
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let (region, sizes) = connected_regions(g, |a, b| self.plate[a] == self.plate[b]);
        let mut best: BTreeMap<u32, (usize, u32)> = BTreeMap::new();
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for c in 0..self.plate.len() {
            let pl = self.plate[c];
            if !plates.contains(&pl) {
                continue;
            }
            let r = region[c];
            let e = best.entry(pl).or_insert((0, u32::MAX));
            if sizes[r as usize] > e.0 || (sizes[r as usize] == e.0 && r < e.1) {
                *e = (sizes[r as usize], r);
            }
        }
        let fragments: BTreeSet<u32> = (0..self.plate.len())
            .filter(|&c| {
                let pl = self.plate[c];
                plates.contains(&pl) && best[&pl].1 != region[c]
            })
            .map(|c| region[c])
            .collect();
        for r in fragments {
            let mut shared: BTreeMap<u32, usize> = BTreeMap::new();
            let cells: Vec<usize> = (0..self.plate.len()).filter(|&c| region[c] == r).collect();
            for &c in &cells {
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    if region[m as usize] != r {
                        *shared.entry(self.plate[m as usize]).or_default() += 1;
                    }
                }
            }
            if let Some((&to, _)) = shared.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
                for &c in &cells {
                    self.plate[c] = to;
                }
            }
        }
    }

    /// Lithosphere thickness of a cell (m). Continental: Artemieva's TC1
    /// relation on tectono-thermal age (the time since the crust formed or
    /// was last thickened, stretched or intruded by an arc), and no more
    /// than conduction has regrown since the last stretching. Oceanic:
    /// conductive cooling with age up to the plate-model thickness.
    pub fn lithosphere_m(&self, c: usize) -> f64 {
        let p = &self.p;
        let cooled = |t: f64| 2.32 * (p.thermal_diffusivity_m2_s * t.max(0.0)).sqrt();
        if self.continental[c] {
            let tau = self.age_s[c]
                .min(self.orogen_age_s[c])
                .min(self.arc_age_s[c])
                .min(self.rift_age_s[c])
                .max(0.0);
            (p.lithosphere_base_m + p.lithosphere_rate_m_s * tau).min(cooled(self.rift_age_s[c]))
        } else {
            cooled(self.age_s[c]).min(p.oceanic_lithosphere_max_m)
        }
    }

    /// Whether continental crust has been reworked: thickened in an orogen
    /// (or a suture of the initial continents), stretched, or intruded by
    /// an arc.
    fn reworked(&self, c: usize) -> bool {
        self.orogen_age_s[c].is_finite()
            || self.rift_age_s[c].is_finite()
            || self.arc_age_s[c].is_finite()
    }

    /// Splits plate `parent` along its weakest path through its continent.
    ///
    /// A plate breaks where the force needed is least: along the path
    /// across it with the least integrated lithospheric strength.
    /// Frictional strength grows about linearly with depth (Byerlee 1978),
    /// so the strength of a column, and the cost per unit length of a path,
    /// goes as the square of lithosphere thickness. Thin lithosphere
    /// (sutures, young orogens and arcs, stretched crust, young ocean) is
    /// cheap and cratons are dear, so continents break along old sutures
    /// and belts, around cratons and across narrow necks. This is observed:
    /// nearly every conjugate margin of the Atlantic and Indian Oceans
    /// opened along a former suture (Buiter & Torsvik 2014).
    ///
    /// Search: a few random gently curved lines through the continent (as
    /// a rift's large-scale trend); along each, the weakest path between
    /// the two places where a corridor around the line meets the plate's
    /// edge, so the path can stray `rift_corridor_half_width_m` from the
    /// line. The cheapest path that leaves both sides 20–80% of the plate
    /// and of its continent wins.
    fn rift(&mut self, parent: u32) {
        const CANDIDATES: usize = 12;
        self.budget.rift_attempts += 1;
        let n = self.plate.len();
        let (area, cont) = self.plate_areas();
        let (pa, pc) = (area[parent as usize], cont[parent as usize]);
        let pos = self.grid.positions();
        let areas = self.grid.areas();
        let mine: Vec<bool> = (0..n).map(|c| self.plate[c] == parent).collect();
        let cont_cells: Vec<usize> = (0..n).filter(|&c| mine[c] && self.continental[c]).collect();
        if cont_cells.is_empty() {
            self.budget.rift_failures += 1;
            return;
        }
        let strength: Vec<f64> = (0..n)
            .map(|c| {
                if mine[c] {
                    let l = self.lithosphere_m(c);
                    l * l
                } else {
                    0.0
                }
            })
            .collect();
        let half = self.p.rift_corridor_half_width_m / self.radius_m;
        let mut best: Option<(f64, Vec<bool>, Vec<usize>)> = None;
        for _ in 0..CANDIDATES {
            let xc = pos[cont_cells[self.rng.below(cont_cells.len() as u64) as usize]];
            let t = self.rng.unit_vector().tangent_at(xc);
            if t.length() < 1e-6 {
                continue;
            }
            let normal = xc.cross(t.normalize()).normalize();
            // Signed distance from the line (sine of the angle).
            let d: Vec<f64> = (0..n)
                .map(|c| {
                    if !mine[c] {
                        return 0.0;
                    }
                    let x = pos[c];
                    let w = Vec3::new(
                        self.rift_warp[0].sample(x),
                        self.rift_warp[1].sample(x),
                        self.rift_warp[2].sample(x),
                    );
                    // Gently curved on the scale of thousands of km.
                    (x + w * 0.06).dot(normal)
                })
                .collect();
            if let Some((cost, side, path)) = self.weakest_cut(&mine, &d, half, &strength, pa, pc) {
                if best.as_ref().is_none_or(|b| cost < b.0) {
                    best = Some((cost, side, path));
                }
            }
        }
        let Some((_, side, path)) = best else {
            self.budget.rift_failures += 1;
            return;
        };
        // Diagnostics: is the break weaker and more reworked than its continent?
        if !path.iter().any(|&c| self.continental[c]) {
            self.budget.rift_oceanic_paths += 1;
        }
        for &c in &path {
            if self.continental[c] {
                self.budget.rift_path_continental_cells += 1;
                self.budget.rift_path_lithosphere_sum_m += self.lithosphere_m(c);
                if self.reworked(c) {
                    self.budget.rift_path_reworked_cells += 1;
                }
            }
        }
        for &c in &cont_cells {
            self.budget.rift_continent_area_sr += areas[c];
            self.budget.rift_continent_lithosphere_sr_m += areas[c] * self.lithosphere_m(c);
            if self.reworked(c) {
                self.budget.rift_continent_reworked_sr += areas[c];
            }
        }
        // Open it: at the middle of the path the new plate moves away from
        // the rest, perpendicular to the break.
        let xm = pos[path[path.len() / 2]];
        let (mut xs, mut xp) = (Vec3::ZERO, Vec3::ZERO);
        for c in 0..n {
            if mine[c] && pos[c].angle_to(xm) < 0.25 {
                if side[c] {
                    xs += pos[c] * areas[c];
                } else {
                    xp += pos[c] * areas[c];
                }
            }
        }
        let dir = (xs - xp).tangent_at(xm);
        if dir.length() < 1e-12 {
            self.budget.rift_failures += 1;
            return;
        }
        let rel = xm.cross(dir.normalize()) * (self.p.rift_opening_speed_m_s / self.radius_m);
        self.split(parent, &side, rel, EventKind::Rift);
    }

    /// The weakest valid cut of a plate within the corridor `|d| ≤ half`
    /// around a line (`d`: signed distance of each plate cell from it):
    /// for each pair of places where the corridor meets the plate's edge,
    /// the path of least summed strength between them (Dijkstra; edge cost
    /// strength × length). Returns (cost, new plate cells, path) for the
    /// cheapest path that splits the plate within the size limits.
    fn weakest_cut(
        &self,
        mine: &[bool],
        d: &[f64],
        half: f64,
        strength: &[f64],
        pa: f64,
        pc: f64,
    ) -> Option<(f64, Vec<bool>, Vec<usize>)> {
        let n = self.plate.len();
        let g = &self.grid;
        let (off, nb) = (g.neighbor_offsets(), g.neighbor_indices());
        let pos = g.positions();
        let areas = g.areas();
        // The line's own split must be a real one, or no path near it is.
        let (mut a1, mut c1) = (0.0, 0.0);
        for c in 0..n {
            if mine[c] && d[c] > 0.0 {
                a1 += areas[c];
                if self.continental[c] {
                    c1 += areas[c];
                }
            }
        }
        if a1 < 0.2 * pa || a1 > 0.8 * pa || c1 < 0.2 * pc || c1 > 0.8 * pc {
            return None;
        }
        let corridor: Vec<bool> = (0..n).map(|c| mine[c] && d[c].abs() <= half).collect();
        let ring = |c: usize| {
            nb[off[c] as usize..off[c + 1] as usize]
                .iter()
                .map(|&m| m as usize)
        };
        // Ends: corridor cells on the plate's edge, grouped into connected runs.
        let end: Vec<bool> = (0..n)
            .map(|c| corridor[c] && ring(c).any(|m| !mine[m]))
            .collect();
        let mut group = vec![u32::MAX; n];
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for c in 0..n {
            if !end[c] || group[c] != u32::MAX {
                continue;
            }
            let id = groups.len() as u32;
            let mut members = vec![c];
            group[c] = id;
            let mut i = 0;
            while i < members.len() {
                let x = members[i];
                i += 1;
                for m in ring(x) {
                    if end[m] && group[m] == u32::MAX {
                        group[m] = id;
                        members.push(m);
                    }
                }
            }
            groups.push(members);
        }
        if groups.len() < 2 {
            return None;
        }
        let mut best: Option<(f64, Vec<bool>, Vec<usize>)> = None;
        let mut dist = vec![f64::INFINITY; n];
        let mut prev = vec![u32::MAX; n];
        for (i, sources) in groups.iter().enumerate().take(groups.len() - 1) {
            dist.iter_mut().for_each(|x| *x = f64::INFINITY);
            prev.iter_mut().for_each(|x| *x = u32::MAX);
            let mut heap = std::collections::BinaryHeap::new();
            for &c in sources {
                dist[c] = 0.0;
                heap.push(std::cmp::Reverse((0u64, c as u32)));
            }
            while let Some(std::cmp::Reverse((bits, c))) = heap.pop() {
                let c = c as usize;
                if f64::from_bits(bits) > dist[c] {
                    continue;
                }
                for m in ring(c) {
                    if !corridor[m] {
                        continue;
                    }
                    let nd = dist[c] + 0.5 * (strength[c] + strength[m]) * pos[c].angle_to(pos[m]);
                    if nd < dist[m] {
                        dist[m] = nd;
                        prev[m] = c as u32;
                        heap.push(std::cmp::Reverse((nd.to_bits(), m as u32)));
                    }
                }
            }
            for targets in &groups[i + 1..] {
                let Some(&t) = targets
                    .iter()
                    .filter(|&&c| dist[c].is_finite())
                    .min_by(|&&a, &&b| dist[a].total_cmp(&dist[b]).then(a.cmp(&b)))
                else {
                    continue;
                };
                if best.as_ref().is_some_and(|b| dist[t] >= b.0) {
                    continue;
                }
                let mut path = vec![t];
                let mut c = t;
                while prev[c] != u32::MAX {
                    c = prev[c] as usize;
                    path.push(c);
                }
                if let Some(side) = self.rift_side(self.plate[t], &path, pa, pc) {
                    best = Some((dist[t], side, path));
                }
            }
        }
        best
    }

    /// The new plate's cells if `path` splits plate `parent` (area `pa`,
    /// continental area `pc`) into two parts that each keep 20–80% of the
    /// plate and of its continent: the largest part left when the path is
    /// removed. The path stays with the parent.
    fn rift_side(&self, parent: u32, path: &[usize], pa: f64, pc: f64) -> Option<Vec<bool>> {
        let n = self.plate.len();
        let g = &self.grid;
        let (off, nb) = (g.neighbor_offsets(), g.neighbor_indices());
        let areas = g.areas();
        let mut label = vec![u32::MAX; n];
        for &c in path {
            label[c] = u32::MAX - 1;
        }
        let mut parts: Vec<(f64, f64)> = Vec::new();
        let mut stack = Vec::new();
        for start in 0..n {
            if self.plate[start] != parent || label[start] != u32::MAX {
                continue;
            }
            let id = parts.len() as u32;
            let (mut a, mut ca) = (0.0, 0.0);
            label[start] = id;
            stack.push(start);
            while let Some(c) = stack.pop() {
                a += areas[c];
                if self.continental[c] {
                    ca += areas[c];
                }
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let m = m as usize;
                    if self.plate[m] == parent && label[m] == u32::MAX {
                        label[m] = id;
                        stack.push(m);
                    }
                }
            }
            parts.push((a, ca));
        }
        if parts.len() < 2 {
            return None;
        }
        let k =
            (0..parts.len()).max_by(|&i, &j| parts[i].0.total_cmp(&parts[j].0).then(j.cmp(&i)))?;
        let (a1, c1) = parts[k];
        if a1 < 0.2 * pa || a1 > 0.8 * pa || c1 < 0.2 * pc || c1 > 0.8 * pc {
            return None;
        }
        Some(label.iter().map(|&l| l == k as u32).collect())
    }

    /// Oceanic crust older than `max_oceanic_age_s` starts to subduct: the
    /// plate with most such crust splits and its old part converges.
    /// Oceanic crust older than `max_oceanic_age_s` and more than
    /// `FAR_FROM_SLAB_M` (across its plate) from that plate's subducting edge
    /// is not being consumed: subduction starts there.
    fn initiate_subduction(&mut self) {
        const FAR_FROM_SLAB_M: f64 = 1500.0e3;
        let n = self.plate.len();
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let far = (FAR_FROM_SLAB_M / self.p.spacing_m).ceil() as u32;
        let mut dist = vec![u32::MAX; n];
        let mut frontier: Vec<usize> = (0..n).filter(|&c| self.slab_cell[c]).collect();
        for &c in &frontier {
            dist[c] = 0;
        }
        let mut d = 0;
        while !frontier.is_empty() && d < far {
            d += 1;
            let mut next = Vec::new();
            for &c in &frontier {
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let m = m as usize;
                    if dist[m] == u32::MAX && self.plate[m] == self.plate[c] {
                        dist[m] = d;
                        next.push(m);
                    }
                }
            }
            frontier = next;
        }
        let mut old = vec![0.0f64; self.omega.len()];
        let mut oldest: Vec<Option<usize>> = vec![None; self.omega.len()];
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for c in 0..n {
            if !self.continental[c]
                && self.age_s[c] > self.p.max_oceanic_age_s
                && dist[c] == u32::MAX
            {
                let pl = self.plate[c] as usize;
                old[pl] += self.grid.areas()[c];
                if oldest[pl].is_none_or(|o| self.age_s[c] > self.age_s[o]) {
                    oldest[pl] = Some(c);
                }
            }
        }
        let spacing_sr = (self.p.spacing_m / self.radius_m).powi(2);
        for parent in 0..old.len() {
            if self.alive[parent]
                && old[parent] >= 20.0 * spacing_sr
                && self.time_s - self.last_initiation_s[parent] >= 5.0 * self.p.step_s
                && self.live_plates() < self.p.max_plates
            {
                let at = oldest[parent].expect("old crust found");
                if self.rng.next_f64() < 0.5 {
                    self.initiate_on(parent as u32, at);
                } else {
                    self.initiate_at_margin(parent as u32, at);
                }
                self.last_initiation_s[parent] = self.time_s;
            }
        }
    }

    /// Subduction starts at a passive margin: the oceanic part of the plate
    /// connected to its oldest crust breaks from the continent and converges
    /// on it.
    fn initiate_at_margin(&mut self, parent: u32, oldest: usize) {
        let n = self.plate.len();
        let areas = self.grid.areas();
        let pos = self.grid.positions();
        let cont: Vec<usize> = (0..n)
            .filter(|&c| self.plate[c] == parent && self.continental[c])
            .collect();
        if cont.is_empty() {
            self.initiate_on(parent, oldest);
            return;
        }
        let xo = pos[oldest];
        let (region, _) = connected_regions(&self.grid, |a, b| {
            self.plate[a] == parent
                && self.plate[b] == parent
                && !self.continental[a]
                && !self.continental[b]
        });
        let r = region[oldest];
        let side: Vec<bool> = (0..n)
            .map(|c| self.plate[c] == parent && !self.continental[c] && region[c] == r)
            .collect();
        let mut centroid = Vec3::ZERO;
        for &c in &cont {
            centroid += pos[c] * areas[c];
        }
        let toward = centroid.normalize().tangent_at(xo);
        let (mut a_side, mut a_all) = (0.0, 0.0);
        for c in 0..n {
            if self.plate[c] == parent {
                a_all += areas[c];
                if side[c] {
                    a_side += areas[c];
                }
            }
        }
        if toward.length() < 1e-9 || a_side < 0.1 * a_all || a_side > 0.9 * a_all {
            return;
        }
        let rel =
            xo.cross(toward.normalize()) * (self.p.subduction_initiation_speed_m_s / self.radius_m);
        self.split(parent, &side, rel, EventKind::SubductionInitiation);
    }

    /// Subduction starts inside the ocean, across its oldest crust far from a
    /// slab (as for the Izu–Bonin–Mariana system). The plate breaks along
    /// a noise-warped line through that cell, perpendicular to the
    /// direction from its young crust; the old side sinks under the young.
    fn initiate_on(&mut self, parent: u32, oldest: usize) {
        let n = self.plate.len();
        let areas = self.grid.areas();
        let pos = self.grid.positions();
        let xo = pos[oldest];
        let young_limit = 0.25 * self.p.max_oceanic_age_s;
        let mut young = Vec3::ZERO;
        let mut all = Vec3::ZERO;
        for c in 0..n {
            if self.plate[c] == parent {
                all += pos[c] * areas[c];
                if !self.continental[c] && self.age_s[c] < young_limit {
                    young += pos[c] * areas[c];
                }
            }
        }
        let from = if young.length() > 0.0 { young } else { all };
        // Toward older crust, at the oldest cell.
        let g = (xo - from.normalize()).tangent_at(xo);
        let g = if g.length() > 1e-9 {
            g.normalize()
        } else {
            let t = self.rng.unit_vector().tangent_at(xo);
            if t.length() < 1e-9 {
                return;
            }
            t.normalize()
        };
        let side: Vec<bool> = (0..n)
            .map(|c| {
                if self.plate[c] != parent {
                    return false;
                }
                let x = pos[c];
                let d = Vec3::new(
                    self.rift_warp[0].sample(x),
                    self.rift_warp[1].sample(x),
                    self.rift_warp[2].sample(x),
                );
                ((x + d * 0.04) - xo).dot(g) > 0.0
            })
            .collect();
        // Subduction starts in oceanic lithosphere: the new boundary runs
        // through ocean and around continents, never across one.
        let side = self.keep_continents_whole(parent, side);
        let (mut a_side, mut a_all) = (0.0, 0.0);
        for c in 0..n {
            if self.plate[c] == parent {
                a_all += areas[c];
                if side[c] {
                    a_side += areas[c];
                }
            }
        }
        if a_side < 0.1 * a_all || a_side > 0.9 * a_all {
            return;
        }
        // The old side moves toward the young side.
        let rel = xo.cross(-g) * (self.p.subduction_initiation_speed_m_s / self.radius_m);
        self.split(parent, &side, rel, EventKind::SubductionInitiation);
    }

    /// Each connected continental block of `parent` goes wholly to the side
    /// of `side` that holds most of its area.
    fn keep_continents_whole(&self, parent: u32, mut side: Vec<bool>) -> Vec<bool> {
        let areas = self.grid.areas();
        let (region, sizes) = connected_regions(&self.grid, |a, b| {
            self.plate[a] == parent
                && self.plate[b] == parent
                && self.continental[a]
                && self.continental[b]
        });
        let mut on = vec![0.0f64; sizes.len()];
        let mut all = vec![0.0f64; sizes.len()];
        for c in 0..self.plate.len() {
            if self.plate[c] == parent && self.continental[c] {
                let r = region[c] as usize;
                all[r] += areas[c];
                if side[c] {
                    on[r] += areas[c];
                }
            }
        }
        for c in 0..self.plate.len() {
            if self.plate[c] == parent && self.continental[c] {
                let r = region[c] as usize;
                side[c] = on[r] * 2.0 > all[r];
            }
        }
        side
    }

    /// Continental area below the history's sea level (sr), by origin
    /// (initial, stretched, margin fill, arc) and the part of it not
    /// connected through submerged ground to the largest body of water.
    pub fn submerged_continental(&self) -> Option<([f64; 4], f64)> {
        let bl = self.p.base_level?;
        let sea = self.sea_level_m?;
        let e = self.surface(&bl);
        let areas = self.grid.areas();
        let wet: Vec<bool> = e.iter().map(|&z| z < sea).collect();
        let (region, _) = connected_regions(&self.grid, |a, b| wet[a] && wet[b]);
        let mut ra: BTreeMap<u32, f64> = BTreeMap::new();
        for c in 0..wet.len() {
            if wet[c] {
                *ra.entry(region[c]).or_default() += areas[c];
            }
        }
        let main = ra
            .iter()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .map(|(k, _)| *k)?;
        let mut s = [0.0f64; 4];
        let mut enclosed = 0.0;
        for c in 0..wet.len() {
            if wet[c] && self.continental[c] {
                let k = match self.origin[c] {
                    Origin::Initial | Origin::Oceanic => 0,
                    Origin::Stretched => 1,
                    Origin::MarginFill => 2,
                    Origin::Arc => 3,
                };
                s[k] += areas[c];
                if region[c] != main {
                    enclosed += areas[c];
                }
            }
        }
        Some((s, enclosed))
    }

    /// Share of today's continental area by how it became continental:
    /// initial, stretched, margin fill, arc.
    pub fn continental_origin_shares(&self) -> [f64; 4] {
        let areas = self.grid.areas();
        let mut s = [0.0f64; 4];
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for c in 0..self.plate.len() {
            if self.continental[c] {
                let k = match self.origin[c] {
                    Origin::Initial | Origin::Oceanic => 0,
                    Origin::Stretched => 1,
                    Origin::MarginFill => 2,
                    Origin::Arc => 3,
                };
                s[k] += areas[c];
            }
        }
        let t: f64 = s.iter().sum::<f64>().max(1e-300);
        s.map(|x| x / t)
    }

    /// Area fraction of today's continental crust that sits where continental
    /// crust was at the start, and the fraction expected by chance.
    pub fn initial_overlap(&self) -> (f64, f64) {
        let areas = self.grid.areas();
        let (mut both, mut now, mut then) = (0.0, 0.0, 0.0);
        #[allow(clippy::needless_range_loop)] // several parallel arrays
        for c in 0..self.plate.len() {
            if self.continental[c] {
                now += areas[c];
                if self.initial_continental[c] {
                    both += areas[c];
                }
            }
            if self.initial_continental[c] {
                then += areas[c];
            }
        }
        (both / now.max(1e-300), then / (4.0 * crate::math::PI))
    }

    /// Project the final state onto an output grid. The continent–ocean
    /// boundary is the zero of the signed distance to it, displaced by fBm
    /// of amplitude `detail` internal spacings and Hurst exponent `hurst`;
    /// `seed` seeds the noise.
    pub fn project(&self, out: &dyn SphereGrid, detail: f64, hurst: f64, seed: u64) -> Projection {
        let g = &self.grid;
        let n_in = g.cell_count();
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let theta = self.p.spacing_m / self.radius_m; // internal spacing (rad)
        let ipos = g.positions();
        let window_change: Vec<f64> = if self.window_started {
            self.thickness_m
                .iter()
                .zip(&self.window_start_m)
                .map(|(h, h0)| h - h0)
                .collect()
        } else {
            vec![0.0; n_in]
        };
        // Signed distance to the continent–ocean boundary (rad, positive in
        // continental crust). The boundary is taken through the midpoints
        // of edges between continental and oceanic cells; each cell keeps
        // the nearest such point found by passing candidates between
        // neighbours. Beyond `reach` the distance is only a lower bound.
        let reach = 8;
        let mut near: Vec<Option<Vec3>> = vec![None; n_in];
        for c in 0..n_in {
            for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                let m = m as usize;
                if self.continental[m] != self.continental[c] {
                    let mid = (ipos[c] + ipos[m]).normalize();
                    let better =
                        near[c].is_none_or(|q| ipos[c].angle_to(mid) < ipos[c].angle_to(q));
                    if better {
                        near[c] = Some(mid);
                    }
                }
            }
        }
        for _ in 0..reach {
            let prev = near.clone();
            near = (0..n_in)
                .map(|c| {
                    let mut best = prev[c];
                    for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                        if let Some(q) = prev[m as usize] {
                            if best.is_none_or(|b| ipos[c].angle_to(q) < ipos[c].angle_to(b)) {
                                best = Some(q);
                            }
                        }
                    }
                    best
                })
                .collect();
        }
        let far = (reach as f64 + 1.0) * theta;
        let signed: Vec<f64> = (0..n_in)
            .map(|c| {
                let d = near[c].map_or(far, |q| ipos[c].angle_to(q));
                if self.continental[c] { d } else { -d }
            })
            .collect();
        // Smoothed indicator of each plate (two passes), kept sparse.
        let mut plate_w: Vec<Vec<(u32, f64)>> =
            self.plate.iter().map(|&p| vec![(p, 1.0)]).collect();
        for _ in 0..2 {
            plate_w = (0..n_in)
                .map(|c| {
                    let ns = &nb[off[c] as usize..off[c + 1] as usize];
                    let mut acc: BTreeMap<u32, f64> = BTreeMap::new();
                    for &(p, w) in &plate_w[c] {
                        *acc.entry(p).or_default() += 0.5 * w;
                    }
                    for &k in ns {
                        for &(p, w) in &plate_w[k as usize] {
                            *acc.entry(p).or_default() += 0.5 * w / ns.len() as f64;
                        }
                    }
                    acc.into_iter().collect()
                })
                .collect();
        }
        // Coastline detail: fractal displacement of the boundary, from twice
        // the internal spacing (the smallest shape the history resolves)
        // down to the output spacing. A level set of fBm with Hurst
        // exponent H has fractal dimension 2 − H.
        let out_spacing = (4.0 * crate::math::PI / out.cell_count() as f64).sqrt();
        let octaves = ((2.0 * theta / out_spacing).log2().ceil() as i64 + 1).clamp(1, 12) as u32;
        let coast = Fbm3::new(
            derive_seed(seed, "history-coast"),
            FbmParams {
                octaves,
                frequency: 0.5 / theta,
                lacunarity: 2.0,
                gain: 2f64.powf(-hurst),
            },
        );
        let warp: Vec<Fbm3> = (0..3)
            .map(|i| {
                Fbm3::new(
                    derive_seed(seed, &format!("history-plate-warp-{i}")),
                    FbmParams {
                        octaves: 2,
                        frequency: 0.1 / theta,
                        lacunarity: 2.0,
                        gain: 0.5,
                    },
                )
            })
            .collect();
        let pos = out.positions();
        let restricted = |st: &crate::grid::InterpStencil, want: bool, v: &[f64]| -> Option<f64> {
            let (mut s, mut w) = (0.0, 0.0);
            for k in 0..3 {
                let c = st.cells[k] as usize;
                if self.continental[c] == want {
                    s += st.weights[k] * v[c];
                    w += st.weights[k];
                }
            }
            if w > 1e-9 {
                return Some(s / w);
            }
            // Next ring: mean over neighbours of the stencil cells.
            let (mut s, mut k) = (0.0, 0usize);
            for &c in &st.cells {
                for &m in &nb[off[c as usize] as usize..off[c as usize + 1] as usize] {
                    if self.continental[m as usize] == want {
                        s += v[m as usize];
                        k += 1;
                    }
                }
            }
            (k > 0).then(|| s / k as f64)
        };
        let cells: Vec<(f64, ProjectedCell)> = pos
            .par_iter()
            .map(|&x| {
                let st = g.interpolation_stencil(x);
                // The displacement is a distance, so it moves the coast by up
                // to about `detail` internal spacings and cannot scatter
                // islands over open ocean or holes through continents.
                let sd0 = st.apply(&signed);
                let sd = sd0 + detail * theta * coast.sample(x);
                let continental = sd > 0.0;
                let d = Vec3::new(warp[0].sample(x), warp[1].sample(x), warp[2].sample(x));
                let xw = (x + d * (0.3 * theta)).try_normalize().unwrap_or(x);
                let sw = g.interpolation_stencil(xw);
                let mut acc: BTreeMap<u32, f64> = BTreeMap::new();
                for k in 0..3 {
                    for &(p, w) in &plate_w[sw.cells[k] as usize] {
                        *acc.entry(p).or_default() += sw.weights[k] * w;
                    }
                }
                let plate = acc
                    .iter()
                    .max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0)))
                    .map(|(p, _)| *p)
                    .unwrap_or(self.plate[sw.cells[0] as usize]);
                let thickness = restricted(&st, true, &self.thickness_m)
                    .unwrap_or(self.p.continental_thickness_m);
                let cont_age = restricted(&st, true, &self.age_s);
                let ocean_age = restricted(&st, false, &self.age_s);
                let orogen = restricted(&st, true, &self.orogen_age_s);
                let oceanic_thickness = restricted(&st, false, &self.thickness_m);
                let ocean_sediment = restricted(&st, false, &self.sediment_m).unwrap_or(0.0);
                // Arc crust of the same crust type as this cell, since it is
                // part of that type's thickness.
                let arc = restricted(&st, continental, &self.arc_m).unwrap_or(0.0);
                let window = restricted(&st, continental, &window_change).unwrap_or(0.0);
                // Age of the most productive arc cell of the stencil.
                let k = (0..3)
                    .max_by(|&i, &j| {
                        self.arc_m[st.cells[i] as usize]
                            .total_cmp(&self.arc_m[st.cells[j] as usize])
                            .then(j.cmp(&i))
                    })
                    .unwrap_or(0);
                let arc_age = self.arc_age_s[st.cells[k] as usize];
                (
                    sd0,
                    ProjectedCell {
                        plate,
                        continental,
                        thickness,
                        continental_age: cont_age,
                        oceanic_age: ocean_age,
                        orogen_age: orogen.unwrap_or(f64::INFINITY),
                        oceanic_thickness,
                        ocean_sediment_m: ocean_sediment,
                        arc_m: arc,
                        arc_age_s: arc_age,
                        window_change_m: window,
                    },
                )
            })
            .collect();
        let (sd0, mut cells): (Vec<f64>, Vec<ProjectedCell>) = cells.into_iter().unzip();
        // Noise may cut bays but may not enclose oceanic crust where the
        // history has none: an oceanic component lying wholly inside the
        // history's continents becomes continental.
        let (ooff, onb) = (out.neighbor_offsets(), out.neighbor_indices());
        let mut seen = vec![false; cells.len()];
        for start in 0..cells.len() {
            if seen[start] || cells[start].continental {
                continue;
            }
            seen[start] = true;
            let mut comp = vec![start];
            let mut inside = sd0[start] > 0.0;
            let mut i = 0;
            while i < comp.len() {
                let c = comp[i];
                i += 1;
                for &m in &onb[ooff[c] as usize..ooff[c + 1] as usize] {
                    let m = m as usize;
                    if !seen[m] && !cells[m].continental {
                        seen[m] = true;
                        inside &= sd0[m] > 0.0;
                        comp.push(m);
                    }
                }
            }
            if inside {
                for c in comp {
                    cells[c].continental = true;
                    // Its arc crust was taken from oceanic cells.
                    cells[c].arc_m = 0.0;
                }
            }
        }
        Projection { cells }
    }
}

/// The history projected onto one output cell.
#[derive(Debug, Clone, Copy)]
pub struct ProjectedCell {
    pub plate: u32,
    pub continental: bool,
    /// Continental crust thickness from the history (m), from the nearest
    /// continental cells (meaningful where `continental`).
    pub thickness: f64,
    /// Age of nearby continental / oceanic crust (s), if there is any nearby.
    pub continental_age: Option<f64>,
    pub oceanic_age: Option<f64>,
    /// Time since collisional thickening (s); infinite if never.
    pub orogen_age: f64,
    /// Oceanic crust thickness from the nearest oceanic cells (m).
    pub oceanic_thickness: Option<f64>,
    /// Sediment layer on oceanic crust from the nearest oceanic cells (m);
    /// not part of `oceanic_thickness`.
    pub ocean_sediment_m: f64,
    /// Crust added by arc magmatism (m), interpolated from cells of the same
    /// crust type; part of `thickness` or `oceanic_thickness`.
    pub arc_m: f64,
    /// Time since arc magmatism last added crust nearby (s).
    pub arc_age_s: f64,
    /// Crust thickness added by tectonics (collision, crustal flow, arcs;
    /// negative where stretched) since the denudation handoff began (m),
    /// from cells of the same crust type; 0 if it has not begun.
    pub window_change_m: f64,
}

pub struct Projection {
    pub cells: Vec<ProjectedCell>,
}

/// Cells within two rings of each cell, itself excluded, as (offsets,
/// indices).
fn two_ring(grid: &GeodesicGrid) -> (Vec<u32>, Vec<u32>) {
    let (off, nb) = (grid.neighbor_offsets(), grid.neighbor_indices());
    let n = off.len() - 1;
    let mut offsets = Vec::with_capacity(n + 1);
    let mut idx = Vec::with_capacity(n * 18);
    offsets.push(0u32);
    let mut ring: Vec<u32> = Vec::with_capacity(24);
    for a in 0..n {
        ring.clear();
        for &b in &nb[off[a] as usize..off[a + 1] as usize] {
            for &c in std::iter::once(&b)
                .chain(&nb[off[b as usize] as usize..off[b as usize + 1] as usize])
            {
                if c as usize != a && !ring.contains(&c) {
                    ring.push(c);
                }
            }
        }
        idx.extend_from_slice(&ring);
        offsets.push(idx.len() as u32);
    }
    (offsets, idx)
}

/// Coarser grid on which the slab-driven mantle flow is solved: the flow is
/// smooth over its screening length, so a spacing of an eighth of it (never
/// finer than the history grid) resolves it at a fraction of the cost.
#[derive(Debug, Clone)]
struct MantleGrid {
    grid: GeodesicGrid,
    /// Nearest coarse cell of every history cell.
    parents: Vec<crate::grid::CellId>,
    /// Interpolation from the coarse grid to every history cell.
    stencils: Vec<crate::grid::InterpStencil>,
    /// Flow potential of the last step (warm start).
    phi: Vec<f64>,
}

impl MantleGrid {
    fn new(fine: &GeodesicGrid, flow_length: f64) -> Self {
        let fine_spacing = (4.0 * crate::math::PI / fine.cell_count() as f64).sqrt();
        let level =
            crate::grid::geodesic::level_for_spacing(1.0, (flow_length / 8.0).max(fine_spacing))
                .min(fine.level());
        let grid = GeodesicGrid::new(level).expect("level_for_spacing returns a valid level");
        let parents = crate::grid::transfer::parent_map(fine, &grid);
        let stencils = fine
            .positions()
            .iter()
            .map(|&p| grid.interpolation_stencil(p))
            .collect();
        let phi = vec![0.0; grid.cell_count()];
        Self {
            grid,
            parents,
            stencils,
            phi,
        }
    }
}

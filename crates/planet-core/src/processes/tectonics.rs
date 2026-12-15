//! `core.tectonics`: a kinematic snapshot of the lithosphere (tectonics v1).
//!
//! The regime chosen by `core.tectonic_regime` selects the model:
//!
//! **Mobile lid** (plate tectonics):
//! 1. Plates are weighted spherical Voronoi regions of random sites, with the
//!    sphere domain-warped by noise so boundaries are irregular. Fragments are
//!    merged into neighbours so every plate is connected.
//! 2. Continents are regions of a smooth noise field, thresholded so they
//!    cover `continental_fraction` of the surface. They are independent of
//!    plate boundaries, as on Earth (most continental margins are not plate
//!    boundaries).
//! 3. Every plate rotates about a random Euler pole. Plates carrying more
//!    continent move more slowly (Forsyth & Uyeda 1975). Speeds are scaled so
//!    the area-weighted mean is `mean_plate_speed_m_s`.
//! 4. Each boundary edge is classified from the relative velocity of the two
//!    plates: divergent (ocean ridge, or continental rift), convergent
//!    (subduction or collision) or transform. Subduction polarity: oceanic
//!    under continental, older oceanic under younger.
//! 5. Oceanic crust age = distance to the nearest ridge **on the same plate** /
//!    half spreading rate, capped at `max_oceanic_age_s`.
//! 6. Boundary features accumulate over `deformation_duration_s`, an explicit
//!    parameter because a snapshot has no history: collisional thickening
//!    (crust volume conserved, spread over `collision_width_m`), arc magmatism
//!    and shortening on overriding plates, rift thinning, trenches and outer
//!    rises, transform troughs, and hotspot tracks that follow plate motion.
//!
//! **Stagnant lid**: one lid. Crust thickness varies at long wavelength, with an
//! optional degree-1 hemispheric dichotomy, and volcanic provinces (broad
//! crustal thickening, a plume swell and shield volcanoes) with young surfaces.
//!
//! **Inactive**: a primary crust (anorthositic or basaltic) with long-wavelength
//! and degree-1 variation and an old surface.
//!
//! **Ice shell**: a water-ice crust floating on liquid water.
//!
//! All shapes are defined by noise and random points in 3D space, not by grid
//! cells, so a finer grid shows the same planet in more detail.
//!
//! Outputs: crust thickness, density, type and age; surface age (for impacts);
//! the tectonic setting of each cell (for lithology); non-isostatic dynamic
//! topography (trenches, swells); plates, velocities and boundary types; and
//! tables of plates and hotspots.

use super::plate_history::{
    BaseLevel, HistoryParams, HotspotParams, InitialState, PlateHistory, Plume, ProjectedCell,
    Volcano,
};
use crate::config::YEAR_S;
use crate::field::{CategoricalField, FieldData, FieldKind, FieldSpec, GlobalValue, Table};
use crate::grid::SphereGrid;
use crate::grid::ops::{Source, cells_within, connected_regions, nearest_source};
use crate::math::{NeumaierSum, Vec3, det};
use crate::noise::{Fbm3, FbmParams};
use crate::process::{FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::rng::{SplitMix64, derive_seed};
use crate::units::Unit;

/// Surface conditions from the regime stage.
#[derive(Debug, Clone, Copy)]
struct Surface {
    temperature_k: f64,
    liquid_water: bool,
}

/// What a plate history hands to the present-day model.
struct HistoryOutput {
    cells: Vec<ProjectedCell>,
    omega: Vec<Vec3>,
    volcanoes: Vec<Volcano>,
    plumes: Vec<Plume>,
}
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.tectonics";
pub const DESCRIPTION: &str =
    "Plates, boundaries, crust thickness/type/age and tectonic settings for any regime (snapshot)";

/// Crust types (labels of the `crust_type` field).
/// `volcanic`: basaltic crust of a stagnant lid or a basaltic primary crust;
/// `anorthositic`: a plagioclase flotation crust (lunar highlands).
pub const CRUST_TYPES: [&str; 5] = ["oceanic", "continental", "volcanic", "anorthositic", "ice"];
pub const CRUST_OCEANIC: u32 = 0;
pub const CRUST_CONTINENTAL: u32 = 1;
pub const CRUST_VOLCANIC: u32 = 2;
pub const CRUST_ANORTHOSITIC: u32 = 3;
pub const CRUST_ICE: u32 = 4;

/// Boundary types (labels of the `boundary_type` field).
pub const BOUNDARY_TYPES: [&str; 6] = [
    "none",
    "ridge",
    "rift",
    "subduction",
    "collision",
    "transform",
];

/// Tectonic settings (labels of the `tectonic_setting` field).
pub const SETTINGS: [&str; 16] = [
    "ocean_basin",
    "mid_ocean_ridge",
    "trench",
    "island_arc",
    "continental_arc",
    "orogen",
    "rift",
    "transform_fault",
    "passive_margin",
    "craton",
    "hotspot_volcano",
    "volcanic_plains",
    "volcanic_province",
    "shield_volcano",
    "highlands",
    "ice_plains",
];

fn setting(name: &str) -> u32 {
    SETTINGS
        .iter()
        .position(|s| *s == name)
        .expect("known setting") as u32
}

const INPUTS: [&str; 3] = ["tectonic_regime", "surface_temperature", "liquid_water"];
const OUTPUTS: [&str; 17] = [
    "plate_id",
    "plate_velocity",
    "boundary_type",
    "crust_type",
    "crust_thickness",
    "crust_load_thickness",
    "crust_density",
    "crust_age",
    "surface_age",
    "tectonic_setting",
    "dynamic_topography",
    "substrate_density",
    "enriched_terrane",
    "recent_crust_thickening",
    "plates",
    "hotspots",
    "tectonics_info",
];

const MYR: f64 = 1.0e6 * YEAR_S;
const KM: f64 = 1000.0;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    // --- shared ---
    /// Density of the material the crust floats on (kg/m³). Rocky bodies:
    /// mantle (3330 as in Stein & Stein 1992). Ice shells float on water (1000).
    #[serde(default = "d_mantle_density")]
    pub mantle_density_kg_m3: f64,
    /// Domain-warp strength of plate boundaries and dichotomies (unit-sphere units).
    #[serde(default = "d_warp")]
    pub boundary_roughness: f64,

    // --- mobile lid ---
    #[serde(default = "d_plates")]
    pub plate_count: u32,
    /// Standard deviation of ln(site weight); larger → more varied plate sizes.
    #[serde(default = "d_spread")]
    pub plate_size_spread: f64,
    /// Fraction of the surface underlain by continental crust (Earth ≈ 0.4
    /// including continental shelves).
    #[serde(default = "d_cont_frac")]
    pub continental_fraction: f64,
    /// Base frequency of the continent noise (cycles per planet radius).
    #[serde(default = "d_cont_freq")]
    pub continent_frequency: f64,
    /// Area-weighted mean plate speed (m/s), approached over
    /// `plate_motion_time_s` as the plate configuration changes. Default 5 cm/yr.
    #[serde(default = "d_speed")]
    pub mean_plate_speed_m_s: f64,
    /// Speed of a fully continental plate relative to an oceanic one.
    #[serde(default = "d_cont_speed")]
    pub continental_speed_factor: f64,
    /// How long boundary deformation has accumulated (s). A snapshot has no
    /// history, so this sets the size of orogens, arcs and rifts.
    #[serde(default = "d_duration")]
    pub deformation_duration_s: f64,
    /// Relative velocities within this angle of the boundary are transforms
    /// (|normal component| < transform_ratio · |relative velocity|).
    #[serde(default = "d_transform_ratio")]
    pub transform_ratio: f64,
    #[serde(default = "d_oc_h")]
    pub oceanic_crust_thickness_m: f64,
    #[serde(default = "d_oc_rho")]
    pub oceanic_crust_density_kg_m3: f64,
    #[serde(default = "d_co_h")]
    pub continental_crust_thickness_m: f64,
    #[serde(default = "d_co_rho")]
    pub continental_crust_density_kg_m3: f64,
    /// Width over which continental crust thins to oceanic at passive margins.
    #[serde(default = "d_margin")]
    pub continental_margin_width_m: f64,
    #[serde(default = "d_min_h")]
    pub min_crust_thickness_m: f64,
    /// Length (m) over which lower-crustal flow smooths crust thickness (the
    /// Moho), applied conservatively to the locally compensated crust. Real
    /// Moho relief is smooth over tens of km; this also removes grid-scale
    /// steps where shapes meet. 0 disables.
    #[serde(default = "d_flow")]
    pub crustal_flow_length_m: f64,
    /// Upper limit (gravitational collapse; Tibet ≈ 70 km).
    #[serde(default = "d_max_h")]
    pub max_crust_thickness_m: f64,
    /// Oldest oceanic crust before it subducts (Earth ≈ 180–200 Myr).
    #[serde(default = "d_max_age")]
    pub max_oceanic_age_s: f64,
    /// e-folding width of collisional thickening on each side of the suture.
    #[serde(default = "d_col_w")]
    pub collision_width_m: f64,
    /// Share of collisional convergence that thickens the crust. The rest is
    /// taken up by continental underthrusting/subduction, erosion and lateral
    /// escape. Default 0.35, chosen (not derived) so that the area of
    /// thickened crust stays a few percent of the surface at the default
    /// deformation duration; India–Asia crustal budgets also leave a large
    /// fraction of the convergence unaccounted for in today's crust.
    #[serde(default = "d_col_frac")]
    pub collision_thickening_fraction: f64,
    /// With a history: share of the continental crust underthrust in a
    /// collision that is added to the overriding plate; the rest sinks into
    /// the mantle. (Erosion and lateral flow are modelled separately in the
    /// history, unlike `collision_thickening_fraction`'s.) Default 0.5: mass
    /// balance of the India–Asia collision leaves about half of the
    /// converged continental crust unaccounted for at the surface after
    /// thickening, lateral escape and erosion (Ingalls et al. 2016; 40–50%
    /// in Replumaz et al. 2010). One collision's value, used for all.
    #[serde(default = "d_col_retained")]
    pub collision_retained_fraction: f64,
    /// Arc distance from the trench on the overriding plate.
    #[serde(default = "d_arc_d")]
    pub arc_distance_m: f64,
    /// Standard deviation of the arc's magmatic thickening across the arc.
    #[serde(default = "d_arc_w")]
    pub arc_width_m: f64,
    /// Magmatic addition per arc length (m²/s). Default 40 km³ per km of arc per
    /// Myr, within estimates of arc crustal growth (e.g. Reymer & Schubert 1984).
    #[serde(default = "d_arc_rate")]
    pub arc_magmatic_rate_m2_s: f64,
    /// Share of convergence taken up by shortening of a continental overriding plate.
    #[serde(default = "d_arc_short")]
    pub arc_shortening_fraction: f64,
    /// Along-arc variation of magmatic addition (± fraction, noise modulated;
    /// the mean addition is unchanged).
    #[serde(default = "d_arc_peaks")]
    pub arc_peak_amplitude: f64,
    /// Trench depth below the surrounding floor, before water loading (m).
    #[serde(default = "d_trench_d")]
    pub trench_depth_m: f64,
    #[serde(default = "d_trench_w")]
    pub trench_width_m: f64,
    #[serde(default = "d_outer_rise")]
    pub outer_rise_m: f64,
    #[serde(default = "d_rift_w")]
    pub rift_width_m: f64,
    #[serde(default = "d_rift_thin")]
    pub max_rift_thinning: f64,
    #[serde(default = "d_trough")]
    pub transform_trough_m: f64,
    #[serde(default = "d_trough_w")]
    pub transform_width_m: f64,
    // --- plate history (mobile lid) ---
    /// `plates`: plates move through time (see `plate_history.rs`); plate
    /// layout, continents, ocean ages and collisional thickening come from
    /// that history. `snapshot`: one instant with random Euler poles; those
    /// come from noise, ridge distance and `deformation_duration_s` (faster,
    /// but without denudation, shelves or a plate history). Default
    /// `plates`.
    #[serde(default = "d_history")]
    pub history: String,
    /// Length of the plate history (s). Long enough for the starting layout
    /// to be overprinted (rifting, collisions, ocean recycling).
    #[serde(default = "d_hist_duration")]
    pub history_duration_s: f64,
    #[serde(default = "d_hist_step")]
    pub history_step_s: f64,
    /// Cell spacing of the internal grid the history runs on (m): a physical
    /// length, so every output resolution shows the same history.
    #[serde(default = "d_hist_spacing")]
    pub history_spacing_m: f64,
    /// Resistance to plate motion along plate boundaries (transform
    /// friction, coupling to neighbouring plates), as the ratio of
    /// resistance per unit boundary length to basal drag per unit area (m).
    /// The two are equal for a round plate of radius twice this. Without
    /// it, driving forces on the boundary grow with a plate's perimeter
    /// and resistance only with its area, so small plates move without
    /// bound. Forsyth & Uyeda (1975) found plate speeds unrelated to plate
    /// area, which needs boundary resistance comparable to basal drag for
    /// plates of typical size. Default 1500 km, chosen (not derived): equal
    /// resistance at a radius of 3000 km, about Earth's mean plate size.
    #[serde(default = "d_edge_drag")]
    pub plate_edge_drag_length_m: f64,
    /// With a history: share of the slab force that drives mantle flow
    /// (which drags the bases of all nearby plates toward the trench)
    /// instead of pulling the attached plate directly. Sinking slabs are
    /// sinks of a smooth flow along the base of the lithosphere (a screened
    /// Poisson solve, so the return upwelling is spread out and mass is
    /// conserved); each plate's base is coupled to it like basal drag
    /// (more strongly under continents, as in `continental_speed_factor`),
    /// and the flow's total pull equals this share of the slab force. A
    /// stand-in for slab suction: neighbouring plates over the same flow
    /// move together. 0 (default) turns it off.
    #[serde(default)]
    pub slab_suction_fraction: f64,
    /// Reach of that flow as a fraction of the planet radius (its screening
    /// length), about the depth of the mantle a sinking slab drives flow
    /// through. Default 0.45 is Earth's mantle depth over its radius, an
    /// Earth-derived value: it should come from the body's own core size,
    /// which this stage does not receive yet (milestone3.md, open problem
    /// 5). Used only when `slab_suction_fraction` > 0.
    #[serde(default = "d_mantle_flow_length")]
    pub mantle_flow_length: f64,
    /// Typical size of the terranes the initial continents are assembled
    /// from (m). Continents are mosaics of cratons and younger crustal
    /// provinces joined along suture belts (`collision_width_m` wide),
    /// whose lithosphere is thinner and weaker. A labelled stand-in for the
    /// assembly history before the plate history starts: terranes are
    /// warped Voronoi cells, and each suture's age is drawn at random below
    /// the age of the crust it joins. It also sets how far a rift may stray
    /// from a smooth curve to follow weak lithosphere (enough to get around
    /// one such block). Default 1500 km, chosen (not derived): Earth's
    /// cratons and provinces are about 500–3000 km across.
    #[serde(default = "d_terrane_size")]
    pub terrane_size_m: f64,
    /// Continental lithosphere thickness at a tectono-thermal age of zero
    /// (m), and its growth with tectono-thermal age (m/s): the statistical
    /// relation of Artemieva's global continental model TC1, z ≈ 93.6 km +
    /// 0.04 km/Myr · t (Artemieva 2006, as given in her EGU 2014 abstract).
    /// Tectono-thermal age is the time since the crust formed or was last
    /// thickened, stretched or intruded by an arc. Lithosphere thinned by
    /// stretching regrows by conduction (2.32√(κt)) up to this. Lithosphere
    /// thickness sets where continents break (`rift_interval_s`).
    #[serde(default = "d_litho_base")]
    pub lithosphere_base_thickness_m: f64,
    /// With a history: spread of the starting continental crust thickness,
    /// as a standard deviation relative to `continental_crust_thickness_m`
    /// (whose area-weighted mean is kept exactly). A smooth random field with
    /// features about `terrane_size_m` across, clipped at ±3 standard
    /// deviations: a stand-in for the thickness differences continents
    /// inherit from before the history. Measured continental crust has a
    /// standard deviation of 6.2 km about a 41 km mean (Mooney's
    /// compilation; 8.5 km about 39 km in Christensen & Mooney 1995), but
    /// that includes orogens and rifts, which the history makes itself.
    /// Default 0 (uniform): on an Earth-like planet over seeds 1–5, 0.15
    /// brings land fraction from 0.32–0.36 to 0.27–0.35 but halves the land
    /// far from the sea (it drowns the thin parts) and widens the shallow
    /// shelf band, so it is not used by default.
    #[serde(default = "d_thick_var")]
    pub continental_thickness_variation: f64,
    /// With a history and a sea: sediment filled onto oceanic crust stays a
    /// separate layer on that crust, carried with it and subducted with it,
    /// instead of turning the cell into continental crust. Default false:
    /// on an Earth-like planet 90–94% of the layer is subducted (2.7–4.9
    /// km³/yr against about 1–1.5 km³/yr estimated for Earth, von Huene &
    /// Scholl 1991), and continental volume falls 15–32% over 500 Myr.
    #[serde(default)]
    pub ocean_sediment_layer: bool,
    /// Bulk density of that sediment layer (kg/m³). Default 2400, chosen: a
    /// common modelling value for a compacted, water-saturated column
    /// (shallow marine sediment is 1700–1950).
    #[serde(default = "d_sediment_rho")]
    pub sediment_density_kg_m3: f64,
    #[serde(default = "d_litho_rate")]
    pub lithosphere_thickening_rate_m_s: f64,
    /// Time over which a plate's motion relaxes toward its driven motion (s).
    /// Default 40 Myr, chosen (not derived): Earth's plate motions reorganise
    /// on timescales of tens of Myr.
    #[serde(default = "d_motion_time")]
    pub plate_motion_time_s: f64,
    /// Random part of plate motion relative to the mean angular speed.
    #[serde(default = "d_motion_noise")]
    pub plate_motion_noise: f64,
    /// Mean time before a plate carrying the mean continental area per plate
    /// rifts (s); the rate is proportional to continental area. Default
    /// 300 Myr, chosen (not derived).
    #[serde(default = "d_rift_interval")]
    pub rift_interval_s: f64,
    /// Smallest continent (share of the surface) on a plate that can rift.
    #[serde(default = "d_rift_min")]
    pub rift_min_continent_fraction: f64,
    /// Initial opening speed of a new rift (m/s). Default 3 cm/yr.
    #[serde(default = "d_rift_speed")]
    pub rift_opening_speed_m_s: f64,
    /// Initial convergence speed when subduction starts in old oceanic crust
    /// (m/s). Default 3 cm/yr.
    #[serde(default = "d_init_speed")]
    pub subduction_initiation_speed_m_s: f64,
    /// Convergence of two continents (consumed area / contact length, m)
    /// after which their plates suture into one. Default 400 km, chosen (not
    /// derived): a few hundred km of post-contact shortening is common;
    /// India–Asia (well over 1000 km) is an extreme case.
    #[serde(default = "d_lock")]
    pub collision_lock_shortening_m: f64,
    /// With a history and a sea: ground at `denudation_reference_height_m`
    /// above sea level loses that height of rock in this time (s); the rate
    /// scales with height to the power `denudation_exponent`. Default
    /// 40 Myr, chosen (not derived): with the default exponent, today's
    /// sediment delivery to the oceans, about 7×10⁹ m³/yr of rock (Milliman
    /// & Farnsworth 2011), over Earth's land gives about 30 Myr, raised by
    /// glaciation and land use; long-term rates are lower.
    #[serde(default = "d_denudation")]
    pub denudation_time_s: f64,
    /// Reference height for `denudation_time_s` (m). Default 1 km.
    #[serde(default = "d_denudation_ref")]
    pub denudation_reference_height_m: f64,
    /// Exponent of denudation rate on height above sea level. Default 2,
    /// fitted to the range of measured rates: a few m/Myr on low-relief
    /// cratons (Portenga & Bierman 2011) to about 1 km/Myr in the highest
    /// ranges (Montgomery & Brandon 2002); with the default time and
    /// reference height it gives about 2 m/Myr at 300 m and 600 m/Myr at
    /// 5 km. 1 is linear.
    #[serde(default = "d_denudation_exp")]
    pub denudation_exponent: f64,
    /// With a history and a sea: denudation stops this long before the end
    /// of the history (s), leaving that stretch to `core.landscape`, which
    /// resolves river erosion over it; set it to that stage's `duration_s`
    /// (0 if the pipeline has no landscape stage), or erosion is counted
    /// twice. Default 30 Myr, the landscape stage's default duration. It is
    /// an approximation (operator splitting): tectonics over the stretch
    /// runs without erosion, and the landscape stage then erodes without
    /// tectonics.
    #[serde(default = "d_handoff")]
    pub denudation_handoff_s: f64,
    /// With a history and a sea: depth below sea level to which sediment
    /// fills the margins (m). Default 130 m, chosen: about the mean depth of
    /// the shelf break (Shepard 1963).
    #[serde(default = "d_shelf_depth")]
    pub shelf_depth_m: f64,
    /// With a history: width of the continental slope over which continental
    /// crust thins to oceanic at the continent–ocean boundary (m). The
    /// history builds shelves itself, so this replaces
    /// `continental_margin_width_m`. Default 60 km, chosen: a 4 km drop at
    /// slopes of about 4° (Kennett 1982).
    #[serde(default = "d_slope_width")]
    pub continental_slope_width_m: f64,
    /// Time for crust at `max_crust_thickness_m` to spread over
    /// `collision_width_m` (s): the diffusivity of lower-crustal flow in the
    /// history at the maximum thickness. It falls with the cube of the
    /// excess over `continental_crust_thickness_m` and is zero below it
    /// (channel flow in hot, thickened crust; Bird 1991). Default 20 Myr,
    /// chosen (not derived). 0 disables flow.
    #[serde(default = "d_spreading_time")]
    pub orogen_spreading_time_s: f64,
    /// With a history: oceanic crust thickened by arc magmatism to this
    /// becomes continental (m). Default 20 km, chosen (not derived): within
    /// the thickness of intra-oceanic arc crust (about 20 km for Izu–Bonin,
    /// Suyehiro et al. 1996, to 35 km for mature arcs).
    #[serde(default = "d_arc_cont")]
    pub arc_continental_thickness_m: f64,
    /// With a history: crust removed from the overriding margin of a
    /// subduction zone by subduction erosion and sediment subduction, as a
    /// fraction of `arc_magmatic_rate_m2_s`. Default 0.93: Scholl & von
    /// Huene (2009) estimate global recycling of about 2.5 km³/yr against
    /// arc additions of about 2.7 km³/yr at the same subduction zones.
    #[serde(default = "d_recycling")]
    pub subduction_recycling_fraction: f64,
    /// With a history: mean spacing of arc volcanoes (m). Default 60 km,
    /// chosen (not derived); arc volcano spacing is typically tens of km.
    #[serde(default = "d_volc_spacing")]
    pub arc_volcano_spacing_m: f64,
    /// With a history: relief of a typical active arc volcano above its base
    /// (m), before elastic support. Default 2.5 km, chosen (not derived).
    #[serde(default = "d_volc_height")]
    pub arc_volcano_height_m: f64,
    /// With a history: radius (Gaussian σ) of an arc volcano (m). Default 12 km.
    #[serde(default = "d_volc_radius")]
    pub arc_volcano_radius_m: f64,
    /// With a history: e-folding time over which an arc volcano is eroded
    /// after the arc stops (s). Default 10 Myr, chosen (not derived).
    #[serde(default = "d_volc_erosion")]
    pub arc_volcano_erosion_time_s: f64,
    /// With a history: coastline detail. Amplitude, in internal grid
    /// spacings, of the fBm (Hurst exponent `coast_hurst`) that displaces
    /// the signed distance to the history's continent–ocean boundary when
    /// it is projected onto the output grid, so the boundary has detail
    /// below the history's spacing. The shoreline itself also comes from
    /// landscape evolution.
    #[serde(default = "d_coast_detail")]
    pub coast_detail: f64,
    /// With a history: Hurst exponent H of the coastline displacement; the
    /// coastline's fractal dimension is 2 − H below the history's spacing.
    /// Default 0.6, chosen (not derived): measured coastline dimensions are
    /// about 1.25 (west coast of Britain) to 1.5 (Norway) (Mandelbrot 1967;
    /// Feder 1988), and topography spectra give H of about 0.5–0.8
    /// (Turcotte 1997).
    #[serde(default = "d_coast_hurst")]
    pub coast_hurst: f64,
    /// Upper limit on the number of plates (rifting and subduction initiation
    /// stop adding plates beyond it).
    #[serde(default = "d_max_plates")]
    pub max_plates: u32,

    #[serde(default = "d_hotspots")]
    pub hotspot_count: u32,
    #[serde(default = "d_hs_track")]
    pub hotspot_track_duration_s: f64,
    #[serde(default = "d_hs_step")]
    pub hotspot_volcano_interval_s: f64,
    /// Crust added by a fresh hotspot volcano at its summit (m).
    #[serde(default = "d_hs_h")]
    pub hotspot_volcano_crust_m: f64,
    #[serde(default = "d_hs_r")]
    pub hotspot_volcano_radius_m: f64,
    /// With a history: mean time since a present plume started (s); plume
    /// starts are exponentially distributed. Default 100 Myr, chosen (not
    /// derived): the oldest hotspot tracks on Earth are of order 100 Myr.
    #[serde(default = "d_hs_plume_age")]
    pub hotspot_plume_age_s: f64,
    #[serde(default = "d_hs_swell")]
    pub hotspot_swell_m: f64,
    #[serde(default = "d_hs_swell_r")]
    pub hotspot_swell_radius_m: f64,

    // --- stagnant lid / inactive ---
    #[serde(default = "d_lid_h")]
    pub lid_crust_thickness_m: f64,
    #[serde(default = "d_lid_rho")]
    pub lid_crust_density_kg_m3: f64,
    /// Degree-1 crustal thickness asymmetry (fraction of mean thickness).
    /// Default: drawn from the seed in 0.15–0.45 for stagnant-lid and inactive
    /// bodies (Mars and the Moon both have one); 0 means none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dichotomy: Option<f64>,
    /// Width of the dichotomy boundary (in units of the unit-sphere coordinate
    /// along the dichotomy axis; 2 spans pole to pole). Default: drawn from
    /// the seed in 0.12 (a sharp boundary, like Mars's) to 0.6 (a broad
    /// asymmetry, like the Moon's near and far sides); the presets set those.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dichotomy_width: Option<f64>,
    /// Area fraction of a terrane enriched in heat-producing (incompatible)
    /// elements, like the Moon's Procellarum KREEP Terrane: 16.56% of the
    /// surface (Taylor & Wieczorek 2014), with crustal Th of 4.2–8.2 ppm
    /// against 0.24 ppm in the highland crust (Laneuville et al. 2018; both
    /// as cited by Hu et al. 2026, arXiv:2603.01678). Default 0 (none). Output as the `enriched_terrane` field (1 inside, 0 outside);
    /// `core.surface_history` makes mare sources more productive beneath it.
    #[serde(default)]
    pub enriched_terrane_fraction: f64,
    /// Centre of the enriched terrane `[lat, lon]` in degrees. Default: the
    /// thin-crust pole of the dichotomy (the PKT lies on the Moon's thin-crust
    /// side; why is debated), or a random point without one. The terrane is
    /// a spherical cap with a noise-warped edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enriched_terrane_center_deg: Option<[f64; 2]>,
    /// Width of the terrane's edge, as a fraction of the cap's angular radius.
    #[serde(default = "d_terrane_edge")]
    pub enriched_terrane_edge: f64,
    /// Resurfacing age of the thin-crust hemisphere, as a fraction of the body age.
    #[serde(default = "d_lowland_age")]
    pub lowland_age_fraction: f64,
    #[serde(default = "d_provinces")]
    pub volcanic_province_count: u32,
    #[serde(default = "d_prov_r")]
    pub province_radius_m: f64,
    /// Crust thickening at a province centre, as a fraction of mean thickness.
    #[serde(default = "d_prov_thick")]
    pub province_thickening: f64,
    #[serde(default = "d_prov_swell")]
    pub province_swell_m: f64,
    #[serde(default = "d_shields")]
    pub shields_per_province: u32,
    #[serde(default = "d_shield_h")]
    pub shield_crust_m: f64,
    #[serde(default = "d_shield_r")]
    pub shield_radius_m: f64,
    /// `anorthositic` (a magma-ocean flotation crust, like the lunar highlands) or
    /// `basaltic`, for inactive bodies.
    #[serde(default = "d_primary")]
    pub primary_crust: String,
    #[serde(default = "d_primary_h")]
    pub primary_crust_thickness_m: f64,
    /// Default 2550 kg/m³: the lunar crust's bulk density from GRAIL (Wieczorek et al. 2013).
    #[serde(default = "d_primary_rho")]
    pub primary_crust_density_kg_m3: f64,

    // --- ice shell ---
    #[serde(default = "d_ice_h")]
    pub ice_shell_thickness_m: f64,
    #[serde(default = "d_ice_rho")]
    pub ice_density_kg_m3: f64,
    #[serde(default = "d_water_rho")]
    pub ocean_density_kg_m3: f64,
    /// Mean surface age of an ice shell as a fraction of the body age.
    #[serde(default = "d_ice_age")]
    pub ice_surface_age_fraction: f64,

    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_mantle_density() -> f64 {
    3330.0
}
fn d_warp() -> f64 {
    0.12
}
fn d_plates() -> u32 {
    14
}
fn d_spread() -> f64 {
    0.35
}
fn d_cont_frac() -> f64 {
    0.40
}
fn d_cont_freq() -> f64 {
    1.3
}
fn d_speed() -> f64 {
    0.05 / YEAR_S
}
fn d_cont_speed() -> f64 {
    0.4
}
fn d_duration() -> f64 {
    30.0 * MYR
}
fn d_transform_ratio() -> f64 {
    0.5
}
fn d_oc_h() -> f64 {
    7.0 * KM
}
fn d_oc_rho() -> f64 {
    2900.0
}
fn d_co_h() -> f64 {
    38.0 * KM
}
fn d_co_rho() -> f64 {
    2830.0
}
fn d_margin() -> f64 {
    150.0 * KM
}
fn d_flow() -> f64 {
    50.0 * KM
}
fn d_min_h() -> f64 {
    3.0 * KM
}
fn d_max_h() -> f64 {
    70.0 * KM
}
fn d_max_age() -> f64 {
    180.0 * MYR
}
fn d_col_w() -> f64 {
    250.0 * KM
}
fn d_col_frac() -> f64 {
    0.35
}
fn d_arc_d() -> f64 {
    180.0 * KM
}
fn d_arc_w() -> f64 {
    50.0 * KM
}
fn d_arc_rate() -> f64 {
    40.0e9 / 1000.0 / MYR
}
fn d_arc_short() -> f64 {
    0.25
}
fn d_arc_peaks() -> f64 {
    0.3
}
fn d_trench_d() -> f64 {
    2000.0
}
fn d_trench_w() -> f64 {
    50.0 * KM
}
fn d_outer_rise() -> f64 {
    250.0
}
fn d_rift_w() -> f64 {
    80.0 * KM
}
fn d_rift_thin() -> f64 {
    0.6
}
fn d_trough() -> f64 {
    400.0
}
fn d_trough_w() -> f64 {
    20.0 * KM
}
fn d_history() -> String {
    "plates".into()
}
fn d_hist_duration() -> f64 {
    500.0 * MYR
}
fn d_hist_step() -> f64 {
    2.0 * MYR
}
fn d_hist_spacing() -> f64 {
    120.0 * KM
}
fn d_edge_drag() -> f64 {
    1500.0e3
}
fn d_mantle_flow_length() -> f64 {
    0.45
}
fn d_terrane_size() -> f64 {
    1500.0e3
}
fn d_litho_base() -> f64 {
    93.6e3
}
fn d_thick_var() -> f64 {
    0.0
}
fn d_sediment_rho() -> f64 {
    2400.0
}
fn d_litho_rate() -> f64 {
    40.0 / MYR
}
fn d_motion_time() -> f64 {
    40.0 * MYR
}
fn d_motion_noise() -> f64 {
    0.5
}
fn d_rift_interval() -> f64 {
    300.0 * MYR
}
fn d_rift_min() -> f64 {
    0.03
}
fn d_rift_speed() -> f64 {
    0.03 / YEAR_S
}
fn d_init_speed() -> f64 {
    0.03 / YEAR_S
}
fn d_lock() -> f64 {
    400.0 * KM
}
fn d_denudation() -> f64 {
    40.0 * MYR
}
fn d_denudation_ref() -> f64 {
    1000.0
}
fn d_denudation_exp() -> f64 {
    2.0
}
fn d_col_retained() -> f64 {
    1.0
}
fn d_handoff() -> f64 {
    30.0 * MYR
}
fn d_shelf_depth() -> f64 {
    130.0
}
fn d_slope_width() -> f64 {
    60.0 * KM
}
fn d_spreading_time() -> f64 {
    20.0 * MYR
}
fn d_recycling() -> f64 {
    2.5 / 2.7
}
fn d_arc_cont() -> f64 {
    20.0 * KM
}
fn d_volc_spacing() -> f64 {
    60.0 * KM
}
fn d_volc_height() -> f64 {
    2500.0
}
fn d_volc_radius() -> f64 {
    12.0 * KM
}
fn d_volc_erosion() -> f64 {
    10.0 * MYR
}
fn d_coast_hurst() -> f64 {
    0.6
}
fn d_coast_detail() -> f64 {
    0.6
}
fn d_max_plates() -> u32 {
    30
}
fn d_hotspots() -> u32 {
    10
}
fn d_hs_track() -> f64 {
    60.0 * MYR
}
fn d_hs_step() -> f64 {
    2.5 * MYR
}
fn d_hs_h() -> f64 {
    9.0 * KM
}
fn d_hs_r() -> f64 {
    45.0 * KM
}
fn d_hs_plume_age() -> f64 {
    100.0 * MYR
}
fn d_hs_swell() -> f64 {
    700.0
}
fn d_hs_swell_r() -> f64 {
    600.0 * KM
}
fn d_lid_h() -> f64 {
    50.0 * KM
}
fn d_lid_rho() -> f64 {
    2900.0
}
fn d_terrane_edge() -> f64 {
    0.2
}
fn d_lowland_age() -> f64 {
    0.78
}
fn d_provinces() -> u32 {
    2
}
fn d_prov_r() -> f64 {
    1500.0 * KM
}
fn d_prov_thick() -> f64 {
    0.6
}
fn d_prov_swell() -> f64 {
    2000.0
}
fn d_shields() -> u32 {
    3
}
fn d_shield_h() -> f64 {
    15.0 * KM
}
fn d_shield_r() -> f64 {
    120.0 * KM
}
fn d_primary() -> String {
    "basaltic".into()
}
fn d_primary_h() -> f64 {
    40.0 * KM
}
fn d_primary_rho() -> f64 {
    2550.0
}
fn d_ice_h() -> f64 {
    20.0 * KM
}
fn d_ice_rho() -> f64 {
    920.0
}
fn d_water_rho() -> f64 {
    1000.0
}
fn d_ice_age() -> f64 {
    0.02
}

pub struct Tectonics {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let bad = |m: String| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    let positive = [
        ("mantle_density_kg_m3", p.mantle_density_kg_m3),
        ("mean_plate_speed_m_s", p.mean_plate_speed_m_s),
        ("deformation_duration_s", p.deformation_duration_s),
        ("oceanic_crust_thickness_m", p.oceanic_crust_thickness_m),
        (
            "continental_crust_thickness_m",
            p.continental_crust_thickness_m,
        ),
        ("continental_margin_width_m", p.continental_margin_width_m),
        ("min_crust_thickness_m", p.min_crust_thickness_m),
        ("max_crust_thickness_m", p.max_crust_thickness_m),
        ("max_oceanic_age_s", p.max_oceanic_age_s),
        ("collision_width_m", p.collision_width_m),
        ("arc_width_m", p.arc_width_m),
        ("trench_width_m", p.trench_width_m),
        ("rift_width_m", p.rift_width_m),
        ("transform_width_m", p.transform_width_m),
        ("hotspot_volcano_interval_s", p.hotspot_volcano_interval_s),
        ("hotspot_plume_age_s", p.hotspot_plume_age_s),
        ("hotspot_volcano_radius_m", p.hotspot_volcano_radius_m),
        ("hotspot_swell_radius_m", p.hotspot_swell_radius_m),
        ("lid_crust_thickness_m", p.lid_crust_thickness_m),
        ("province_radius_m", p.province_radius_m),
        ("shield_radius_m", p.shield_radius_m),
        ("primary_crust_thickness_m", p.primary_crust_thickness_m),
        ("ice_shell_thickness_m", p.ice_shell_thickness_m),
        ("history_duration_s", p.history_duration_s),
        ("history_step_s", p.history_step_s),
        ("history_spacing_m", p.history_spacing_m),
        ("plate_motion_time_s", p.plate_motion_time_s),
        ("terrane_size_m", p.terrane_size_m),
        ("sediment_density_kg_m3", p.sediment_density_kg_m3),
        (
            "lithosphere_base_thickness_m",
            p.lithosphere_base_thickness_m,
        ),
        ("rift_interval_s", p.rift_interval_s),
        ("rift_opening_speed_m_s", p.rift_opening_speed_m_s),
        (
            "subduction_initiation_speed_m_s",
            p.subduction_initiation_speed_m_s,
        ),
        ("collision_lock_shortening_m", p.collision_lock_shortening_m),
        ("denudation_time_s", p.denudation_time_s),
        (
            "denudation_reference_height_m",
            p.denudation_reference_height_m,
        ),
        ("denudation_exponent", p.denudation_exponent),
        ("continental_slope_width_m", p.continental_slope_width_m),
        ("arc_continental_thickness_m", p.arc_continental_thickness_m),
        ("arc_volcano_spacing_m", p.arc_volcano_spacing_m),
        ("arc_volcano_radius_m", p.arc_volcano_radius_m),
        ("arc_volcano_erosion_time_s", p.arc_volcano_erosion_time_s),
    ];
    for (name, v) in positive {
        if !(v.is_finite() && v > 0.0) {
            return bad(format!("{name} must be positive, got {v}"));
        }
    }
    if !(p.denudation_handoff_s.is_finite() && p.denudation_handoff_s >= 0.0) {
        return bad(format!(
            "denudation_handoff_s must be ≥ 0, got {}",
            p.denudation_handoff_s
        ));
    }
    for (name, v) in [
        ("continental_fraction", p.continental_fraction),
        ("continental_speed_factor", p.continental_speed_factor),
        ("transform_ratio", p.transform_ratio),
        ("arc_shortening_fraction", p.arc_shortening_fraction),
        (
            "collision_thickening_fraction",
            p.collision_thickening_fraction,
        ),
        ("collision_retained_fraction", p.collision_retained_fraction),
        ("max_rift_thinning", p.max_rift_thinning),
        ("lowland_age_fraction", p.lowland_age_fraction),
        ("ice_surface_age_fraction", p.ice_surface_age_fraction),
    ] {
        if !(0.0..=1.0).contains(&v) {
            return bad(format!("{name} must be within 0–1, got {v}"));
        }
    }
    if !(0.0..=0.3).contains(&p.continental_thickness_variation) {
        return bad(format!(
            "continental_thickness_variation must be within 0–0.3, got {}",
            p.continental_thickness_variation
        ));
    }
    if p.sediment_density_kg_m3 >= p.mantle_density_kg_m3 {
        return bad("sediment_density_kg_m3 must be below mantle_density_kg_m3".into());
    }
    if !(p.lithosphere_thickening_rate_m_s.is_finite() && p.lithosphere_thickening_rate_m_s >= 0.0)
    {
        return bad(format!(
            "lithosphere_thickening_rate_m_s must be ≥ 0, got {}",
            p.lithosphere_thickening_rate_m_s
        ));
    }
    if !(0.0..=1.0).contains(&p.slab_suction_fraction) {
        return bad(format!(
            "slab_suction_fraction must be in [0, 1], got {}",
            p.slab_suction_fraction
        ));
    }
    if !(p.mantle_flow_length.is_finite() && p.mantle_flow_length > 0.0) {
        return bad(format!(
            "mantle_flow_length must be > 0, got {}",
            p.mantle_flow_length
        ));
    }
    if !(p.plate_edge_drag_length_m.is_finite() && p.plate_edge_drag_length_m >= 0.0) {
        return bad(format!(
            "plate_edge_drag_length_m must be ≥ 0, got {}",
            p.plate_edge_drag_length_m
        ));
    }
    if !(p.crustal_flow_length_m.is_finite() && p.crustal_flow_length_m >= 0.0) {
        return bad(format!(
            "crustal_flow_length_m must be ≥ 0, got {}",
            p.crustal_flow_length_m
        ));
    }
    if !["plates", "snapshot"].contains(&p.history.as_str()) {
        return bad(format!(
            "history must be 'plates' or 'snapshot', got '{}'",
            p.history
        ));
    }
    if p.history_step_s > p.history_duration_s {
        return bad("history_step_s must not exceed history_duration_s".into());
    }
    if !(p.coast_hurst > 0.0 && p.coast_hurst < 1.0) {
        return bad(format!(
            "coast_hurst must be in (0, 1), got {}",
            p.coast_hurst
        ));
    }
    for (name, v) in [
        ("plate_motion_noise", p.plate_motion_noise),
        ("rift_min_continent_fraction", p.rift_min_continent_fraction),
        ("coast_detail", p.coast_detail),
        ("orogen_spreading_time_s", p.orogen_spreading_time_s),
        ("arc_volcano_height_m", p.arc_volcano_height_m),
        (
            "subduction_recycling_fraction",
            p.subduction_recycling_fraction,
        ),
    ] {
        if !(v.is_finite() && v >= 0.0) {
            return bad(format!("{name} must be ≥ 0, got {v}"));
        }
    }
    if p.max_plates < p.plate_count {
        return bad("max_plates must be at least plate_count".into());
    }
    if p.plate_count < 2 {
        return bad("plate_count must be at least 2".into());
    }
    if !(0.0..1.0).contains(&p.enriched_terrane_fraction) || p.enriched_terrane_edge <= 0.0 {
        return bad(
            "enriched_terrane_fraction must be within [0, 1) and enriched_terrane_edge positive"
                .into(),
        );
    }
    if let Some(d) = p.dichotomy {
        if !(0.0..1.0).contains(&d) {
            return bad("dichotomy must be within [0, 1)".into());
        }
    }
    if let Some(w) = p.dichotomy_width {
        if !(w.is_finite() && w > 0.0) {
            return bad(format!("dichotomy_width must be positive, got {w}"));
        }
    }
    if !["anorthositic", "basaltic"].contains(&p.primary_crust.as_str()) {
        return bad(format!(
            "primary_crust must be 'anorthositic' or 'basaltic', got '{}'",
            p.primary_crust
        ));
    }
    if p.min_crust_thickness_m >= p.max_crust_thickness_m {
        return bad("min_crust_thickness_m must be below max_crust_thickness_m".into());
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Tectonics { p, names }))
}

/// Everything the process produces.
struct Out {
    plate: Vec<u32>,
    plate_labels: Vec<String>,
    velocity: Vec<Vec3>,
    boundary: Vec<u32>,
    crust_type: Vec<u32>,
    thickness: Vec<f64>,
    /// Part of `thickness` added recently (orogens, arcs, volcanoes) and held
    /// up by the present elastic lithosphere; the rest was compensated locally
    /// when it formed.
    load: Vec<f64>,
    density: Vec<f64>,
    crust_age: Vec<f64>,
    surface_age: Vec<f64>,
    setting: Vec<u32>,
    dynamic: Vec<f64>,
    /// Crust thickness added by tectonics over the final
    /// `denudation_handoff_s` of a plate history (m).
    recent_thickening: Vec<f64>,
    substrate_density: f64,
    /// Thin-crust pole of the dichotomy, if there is one.
    thin_pole: Option<Vec3>,
    plates: Table,
    hotspots: Table,
    info: serde_json::Value,
}

impl Out {
    /// This result as area means over the cells of `target` (see
    /// [`CellMeans`](crate::grid::transfer::CellMeans)). Continuous fields are means;
    /// density is the mass-weighted mean, so that thickness and mass per area are both
    /// conserved (Airy isostasy is linear in the two); categories take the value covering
    /// the largest share of the cell.
    fn to_cell_means(self, source: &dyn SphereGrid, target: &dyn SphereGrid) -> Out {
        let t = crate::grid::transfer::CellMeans::new(source, target);
        let mass: Vec<f64> = self
            .thickness
            .iter()
            .zip(&self.density)
            .map(|(h, rho)| h * rho)
            .collect();
        let thickness = t.mean(&self.thickness);
        let density = t
            .mean(&mass)
            .iter()
            .zip(&thickness)
            .map(|(m, h)| m / h)
            .collect();
        let velocity = t
            .mean_vec3(&self.velocity)
            .iter()
            .zip(target.positions())
            .map(|(v, &x)| *v - x * v.dot(x))
            .collect();
        let mut info = self.info;
        if let Some(o) = info.as_object_mut() {
            o.insert(
                "assembly_grid".into(),
                serde_json::json!({
                    "level": source.descriptor().level,
                    "cells": source.cell_count(),
                    "quadrature_subdivision": t.subdivision,
                }),
            );
        }
        Out {
            plate: t.mode(&self.plate),
            plate_labels: self.plate_labels,
            velocity,
            boundary: t.mode(&self.boundary),
            crust_type: t.mode(&self.crust_type),
            thickness,
            load: t.mean(&self.load),
            density,
            crust_age: t.mean(&self.crust_age),
            surface_age: t.mean(&self.surface_age),
            setting: t.mode(&self.setting),
            dynamic: t.mean(&self.dynamic),
            recent_thickening: t.mean(&self.recent_thickening),
            substrate_density: self.substrate_density,
            thin_pole: self.thin_pole,
            plates: self.plates,
            hotspots: self.hotspots,
            info,
        }
    }
}

fn smoothstep(x: f64) -> f64 {
    let t = x.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

fn tanh(z: f64) -> f64 {
    let z = z.clamp(-20.0, 20.0);
    let e = det::exp(2.0 * z);
    (e - 1.0) / (e + 1.0)
}

fn gauss(d: f64, sigma: f64) -> f64 {
    det::exp(-0.5 * (d / sigma) * (d / sigma))
}

/// A noise-based warp of the unit sphere, so shapes built from distances get
/// irregular outlines.
struct Warp {
    n: [Fbm3; 3],
    amount: f64,
}

impl Warp {
    fn new(seed: u64, amount: f64, frequency: f64) -> Self {
        let mk = |i: u32| {
            Fbm3::new(
                derive_seed(seed, &format!("warp-{i}")),
                FbmParams {
                    octaves: 5,
                    frequency,
                    lacunarity: 2.0,
                    gain: 0.5,
                },
            )
        };
        Self {
            n: [mk(0), mk(1), mk(2)],
            amount,
        }
    }
    fn apply(&self, p: Vec3) -> Vec3 {
        let d = Vec3::new(
            self.n[0].sample(p),
            self.n[1].sample(p),
            self.n[2].sample(p),
        );
        (p + d * self.amount).try_normalize().unwrap_or(p)
    }
}

/// Value of `values` such that cells with value ≥ it cover `fraction` of the area.
fn area_threshold(values: &[f64], areas: &[f64], fraction: f64) -> f64 {
    let mut idx: Vec<usize> = (0..values.len()).collect();
    idx.sort_by(|&a, &b| values[b].total_cmp(&values[a]).then(a.cmp(&b)));
    let total: f64 = areas.iter().sum();
    let mut acc = 0.0;
    for &i in &idx {
        acc += areas[i];
        if acc >= fraction * total {
            return values[i];
        }
    }
    f64::NEG_INFINITY
}

/// Merge every disconnected fragment of a plate into the neighbouring plate it
/// shares most edges with, then renumber plates 0.. in order of first cell.
/// Merges plate fragments into neighbours and renumbers plates densely;
/// returns the map from old to new plate ids (plates that vanished are absent).
fn make_plates_connected(grid: &dyn SphereGrid, plate: &mut [u32]) -> BTreeMap<u32, u32> {
    let offsets = grid.neighbor_offsets();
    let nbrs = grid.neighbor_indices();
    for _ in 0..16 {
        let (region, sizes) = connected_regions(grid, |a, b| plate[a] == plate[b]);
        let mut best: BTreeMap<u32, (usize, u32)> = BTreeMap::new(); // plate → (size, region)
        let mut region_plate = vec![0u32; sizes.len()];
        for (c, &r) in region.iter().enumerate() {
            region_plate[r as usize] = plate[c];
        }
        for (r, &size) in sizes.iter().enumerate() {
            let e = best.entry(region_plate[r]).or_insert((0, u32::MAX));
            if size > e.0 {
                *e = (size, r as u32);
            }
        }
        let fragments: Vec<u32> = (0..sizes.len() as u32)
            .filter(|&r| best[&region_plate[r as usize]].1 != r)
            .collect();
        if fragments.is_empty() {
            break;
        }
        for r in fragments {
            let mut shared: BTreeMap<u32, usize> = BTreeMap::new();
            for c in 0..plate.len() {
                if region[c] != r {
                    continue;
                }
                for &m in &nbrs[offsets[c] as usize..offsets[c + 1] as usize] {
                    let m = m as usize;
                    if region[m] != r {
                        *shared.entry(plate[m]).or_default() += 1;
                    }
                }
            }
            // Most shared edges; ties to the lowest plate id (BTreeMap order).
            if let Some((&target, _)) = shared.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
            {
                for c in 0..plate.len() {
                    if region[c] == r {
                        plate[c] = target;
                    }
                }
            }
        }
    }
    let mut remap: BTreeMap<u32, u32> = BTreeMap::new();
    for p in plate.iter_mut() {
        let next = remap.len() as u32;
        *p = *remap.entry(*p).or_insert(next);
    }
    remap
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EdgeKind {
    Ridge,
    Rift,
    Subduction,
    Collision,
    Transform,
}

#[derive(Debug, Clone, Copy)]
struct Edge {
    a: usize,
    b: usize,
    mid: Vec3,
    /// Opening rate (m/s): positive = diverging, negative = converging.
    opening: f64,
    kind: EdgeKind,
    /// For subduction: (subducting cell, overriding cell).
    sub: Option<(usize, usize)>,
}

fn area_weighted_mean(values: impl Iterator<Item = f64>, areas: &[f64]) -> f64 {
    let mut s = NeumaierSum::new();
    let mut w = NeumaierSum::new();
    for (v, a) in values.zip(areas) {
        s.add(v * a);
        w.add(*a);
    }
    s.value() / w.value()
}

impl Tectonics {
    /// Steps 1–2 of the mobile lid on any grid: plates (weighted, warped
    /// spherical Voronoi, made connected) and continents (thresholded noise).
    fn layout(&self, g: &dyn SphereGrid, seed: u64) -> (Vec<u32>, Vec<bool>) {
        let p = &self.p;
        let pos = g.positions();
        // 1. Plates: weighted, warped spherical Voronoi.
        let mut rng = SplitMix64::new(derive_seed(seed, "plate-sites"));
        let k = p.plate_count as usize;
        let sites: Vec<Vec3> = (0..k).map(|_| rng.unit_vector()).collect();
        let weights: Vec<f64> = (0..k)
            .map(|_| det::exp(p.plate_size_spread * rng.gaussian()))
            .collect();
        let warp = Warp::new(derive_seed(seed, "plate-warp"), p.boundary_roughness, 1.5);
        let mut plate: Vec<u32> = pos
            .par_iter()
            .map(|&x| {
                let w = warp.apply(x);
                let mut best = (f64::INFINITY, 0u32);
                for (i, s) in sites.iter().enumerate() {
                    let d = w.angle_to(*s) / weights[i];
                    if d < best.0 {
                        best = (d, i as u32);
                    }
                }
                best.1
            })
            .collect();
        make_plates_connected(g, &mut plate);

        // 2. Continents.
        let cont_noise = Fbm3::new(
            derive_seed(seed, "continents"),
            FbmParams {
                octaves: 7,
                frequency: p.continent_frequency,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let cont_warp = Warp::new(derive_seed(seed, "continent-warp"), 0.25, 1.0);
        let cval: Vec<f64> = pos
            .par_iter()
            .map(|&x| cont_noise.sample(cont_warp.apply(x)))
            .collect();
        let threshold = area_threshold(&cval, g.areas(), p.continental_fraction);
        let continental: Vec<bool> = cval.iter().map(|&v| v >= threshold).collect();
        (plate, continental)
    }

    /// Suture belts of the initial continents (labelled stand-in; see
    /// `terrane_size_m`): continental crust within half of
    /// `collision_width_m` of a contact between two terranes gets an old
    /// orogen age, drawn per suture as a uniform fraction of its crust age.
    /// Returns each internal cell's orogen age (infinite outside belts).
    /// Starting crust thickness on the history grid: oceanic crust at
    /// `oceanic_crust_thickness_m`; continental crust around
    /// `continental_crust_thickness_m` with relative standard deviation
    /// `continental_thickness_variation` (see that parameter), its
    /// area-weighted mean kept exactly.
    fn initial_thickness(
        &self,
        g: &dyn SphereGrid,
        continental: &[bool],
        seed: u64,
        radius_m: f64,
    ) -> Vec<f64> {
        let p = &self.p;
        let h = p.continental_crust_thickness_m;
        let mut t: Vec<f64> = continental
            .iter()
            .map(|&c| if c { h } else { p.oceanic_crust_thickness_m })
            .collect();
        let sigma = p.continental_thickness_variation;
        if sigma <= 0.0 {
            return t;
        }
        // Base wavelength twice the terrane size.
        let noise = Fbm3::new(
            derive_seed(seed, "initial-crust-thickness"),
            FbmParams {
                octaves: 4,
                frequency: radius_m / (2.0 * p.terrane_size_m),
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let pos = g.positions();
        let areas = g.areas();
        let cont: Vec<usize> = (0..t.len()).filter(|&c| continental[c]).collect();
        let v: Vec<f64> = cont.iter().map(|&c| noise.sample(pos[c])).collect();
        let w = crate::math::stable_sum(cont.iter().map(|&c| areas[c]));
        if w <= 0.0 {
            return t;
        }
        let mean = crate::math::stable_sum(cont.iter().zip(&v).map(|(&c, x)| areas[c] * x)) / w;
        let var = crate::math::stable_sum(
            cont.iter()
                .zip(&v)
                .map(|(&c, x)| areas[c] * (x - mean) * (x - mean)),
        ) / w;
        let sd = var.sqrt();
        if sd <= 0.0 {
            return t;
        }
        for (&c, x) in cont.iter().zip(&v) {
            let z = ((x - mean) / sd).clamp(-3.0, 3.0);
            t[c] = h * (1.0 + sigma * z);
        }
        // Clipping moves the mean slightly: scale back to `h` exactly.
        let m = crate::math::stable_sum(cont.iter().map(|&c| areas[c] * t[c])) / w;
        for &c in &cont {
            t[c] *= h / m;
        }
        t
    }

    fn terrane_sutures(
        &self,
        g: &dyn SphereGrid,
        continental: &[bool],
        age: &[f64],
        seed: u64,
        radius_m: f64,
    ) -> Vec<f64> {
        let p = &self.p;
        let n = g.cell_count();
        let pos = g.positions();
        let count = ((4.0 * crate::math::PI * radius_m * radius_m)
            / (p.terrane_size_m * p.terrane_size_m))
            .round()
            .max(1.0) as usize;
        let mut rng = SplitMix64::new(derive_seed(seed, "terrane-sites"));
        let sites: Vec<Vec3> = (0..count).map(|_| rng.unit_vector()).collect();
        let warp = Warp::new(derive_seed(seed, "terrane-warp"), p.boundary_roughness, 1.5);
        let terrane: Vec<u32> = pos
            .par_iter()
            .map(|&x| {
                let w = warp.apply(x);
                let mut best = (f64::INFINITY, 0u32);
                for (i, s) in sites.iter().enumerate() {
                    let d = w.angle_to(*s);
                    if d < best.0 {
                        best = (d, i as u32);
                    }
                }
                best.1
            })
            .collect();
        let (off, nb) = (g.neighbor_offsets(), g.neighbor_indices());
        // Fraction of its crust age at which each suture formed.
        let fraction = |a: u32, b: u32| -> f64 {
            let (a, b) = (a.min(b), a.max(b));
            SplitMix64::new(derive_seed(seed, &format!("suture-{a}-{b}"))).next_f64()
        };
        let mut f = vec![f64::INFINITY; n];
        let mut front: Vec<usize> = Vec::new();
        for c in 0..n {
            if !continental[c] {
                continue;
            }
            for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                let m = m as usize;
                if continental[m] && terrane[m] != terrane[c] {
                    f[c] = f[c].min(fraction(terrane[c], terrane[m]));
                }
            }
            if f[c].is_finite() {
                front.push(c);
            }
        }
        let spacing = (4.0 * crate::math::PI / n as f64).sqrt() * radius_m;
        let hops = (0.5 * p.collision_width_m / spacing).round() as usize;
        for _ in 0..hops {
            let mut next = Vec::new();
            for &c in &front {
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let m = m as usize;
                    if continental[m] && f[m].is_infinite() {
                        next.push(m);
                    }
                }
            }
            next.sort_unstable();
            next.dedup();
            for &m in &next {
                f[m] = nb[off[m] as usize..off[m + 1] as usize]
                    .iter()
                    .map(|&k| f[k as usize])
                    .fold(f64::INFINITY, f64::min);
            }
            front = next;
        }
        (0..n)
            .map(|c| {
                if f[c].is_finite() {
                    f[c] * age[c]
                } else {
                    f64::INFINITY
                }
            })
            .collect()
    }

    /// Runs the plate history and projects it onto the output grid: plates,
    /// continents, per-cell history values and each plate's angular velocity.
    #[allow(clippy::type_complexity)]
    fn run_history(
        &self,
        ctx: &ProcessContext,
        surface: Option<Surface>,
        info: &mut serde_json::Value,
    ) -> Result<(Vec<u32>, Vec<bool>, HistoryOutput), ProcessError> {
        let p = &self.p;
        let r = ctx.radius_m();
        let seed = ctx.seed;
        let body_age = ctx.planet.body.age_s;
        let ig = PlateHistory::internal_grid(r, p.history_spacing_m);
        let (iplate, icont) = self.layout(&ig, seed);
        let np = iplate.iter().max().map_or(0, |m| *m as usize + 1);
        let ia = ig.areas();
        let (mut a, mut ca) = (vec![0.0f64; np], vec![0.0f64; np]);
        for c in 0..ig.cell_count() {
            a[iplate[c] as usize] += ia[c];
            if icont[c] {
                ca[iplate[c] as usize] += ia[c];
            }
        }
        // Initial motion: random poles, continent-laden plates slower (as in
        // the snapshot); the history rescales and evolves them.
        let mut rng = SplitMix64::new(derive_seed(seed, "history-poles"));
        let omega: Vec<Vec3> = (0..np)
            .map(|i| {
                let axis = rng.unit_vector();
                axis * (det::exp(0.35 * rng.gaussian())
                    * (1.0 - (1.0 - p.continental_speed_factor) * ca[i] / a[i].max(1e-300)))
            })
            .collect();
        // Initial crust ages: continental as in the snapshot less the length
        // of the history; oceanic from noise between 0 and the maximum age
        // (an initial condition the history overprints).
        let age_noise = Fbm3::new(
            derive_seed(seed, "continental-age"),
            FbmParams {
                octaves: 3,
                frequency: 1.5,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let ocean_noise = Fbm3::new(
            derive_seed(seed, "history-ocean-age"),
            FbmParams {
                octaves: 3,
                frequency: 2.0,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let age: Vec<f64> = ig
            .positions()
            .iter()
            .zip(&icont)
            .map(|(&x, &cont)| {
                if cont {
                    (body_age * (0.45 + 0.35 * (0.5 + 0.5 * age_noise.sample(x)).clamp(0.0, 1.0))
                        - p.history_duration_s)
                        .max(0.0)
                } else {
                    p.max_oceanic_age_s * (0.5 + 0.5 * ocean_noise.sample(x)).clamp(0.0, 1.0)
                }
            })
            .collect();
        let orogen_age = self.terrane_sutures(&ig, &icont, &age, seed, r);
        let thickness0 = self.initial_thickness(&ig, &icont, seed, r);
        let hp = HistoryParams {
            duration_s: p.history_duration_s,
            step_s: p.history_step_s,
            spacing_m: (4.0 * crate::math::PI / ig.cell_count() as f64).sqrt() * r,
            mean_plate_speed_m_s: p.mean_plate_speed_m_s,
            continental_speed_factor: p.continental_speed_factor,
            motion_time_s: p.plate_motion_time_s,
            edge_drag_length_m: p.plate_edge_drag_length_m,
            slab_suction_fraction: p.slab_suction_fraction,
            mantle_flow_length: p.mantle_flow_length,
            lithosphere_base_m: p.lithosphere_base_thickness_m,
            lithosphere_rate_m_s: p.lithosphere_thickening_rate_m_s,
            oceanic_lithosphere_max_m: crate::processes::isostasy::default_plate_model().2,
            thermal_diffusivity_m2_s: crate::processes::isostasy::default_plate_model().3,
            rift_corridor_half_width_m: p.terrane_size_m,
            motion_noise: p.plate_motion_noise,
            rift_interval_s: p.rift_interval_s,
            rift_min_continent_fraction: p.rift_min_continent_fraction,
            rift_reference_area_sr: p.continental_fraction * 4.0 * crate::math::PI
                / p.plate_count as f64,
            rift_opening_speed_m_s: p.rift_opening_speed_m_s,
            max_oceanic_age_s: p.max_oceanic_age_s,
            subduction_initiation_speed_m_s: p.subduction_initiation_speed_m_s,
            collision_lock_shortening_m: p.collision_lock_shortening_m,
            oceanic_thickness_m: p.oceanic_crust_thickness_m,
            continental_thickness_m: p.continental_crust_thickness_m,
            max_thickness_m: p.max_crust_thickness_m,
            collision_retained_fraction: p.collision_retained_fraction,
            denudation_time_s: p.denudation_time_s,
            denudation_handoff_s: p.denudation_handoff_s,
            denudation_reference_height_m: p.denudation_reference_height_m,
            denudation_exponent: p.denudation_exponent,
            shelf_depth_m: p.shelf_depth_m,
            ocean_sediment_layer: p.ocean_sediment_layer,
            base_level: surface.and_then(|s| {
                if !s.liquid_water || ctx.planet.hydrosphere.water_gel_m <= 0.0 {
                    return None;
                }
                let (alpha, t_base, plate, kappa) =
                    crate::processes::isostasy::default_plate_model();
                Some(BaseLevel {
                    mantle_density_kg_m3: p.mantle_density_kg_m3,
                    continental_density_kg_m3: p.continental_crust_density_kg_m3,
                    oceanic_density_kg_m3: p.oceanic_crust_density_kg_m3,
                    sediment_density_kg_m3: p.sediment_density_kg_m3,
                    water_density_kg_m3: p.ocean_density_kg_m3,
                    water_gel_m: ctx.planet.hydrosphere.water_gel_m,
                    thermal_expansion_per_k: alpha,
                    plate_delta_t_k: (t_base - s.temperature_k).max(0.0),
                    plate_thickness_m: plate,
                    thermal_diffusivity_m2_s: kappa,
                })
            }),
            spreading_diffusivity_m2_s: if p.orogen_spreading_time_s > 0.0 {
                p.collision_width_m * p.collision_width_m / p.orogen_spreading_time_s
            } else {
                0.0
            },
            arc_rate_m2_s: p.arc_magmatic_rate_m2_s,
            arc_continental_thickness_m: p.arc_continental_thickness_m,
            recycling_rate_m2_s: p.subduction_recycling_fraction * p.arc_magmatic_rate_m2_s,
            max_plates: p.max_plates as usize,
            hotspots: HotspotParams {
                count: p.hotspot_count as usize,
                interval_s: p.hotspot_volcano_interval_s,
                lifetime_s: p.hotspot_plume_age_s,
            },
        };
        let level = ig.level();
        let internal_cells = ig.cell_count();
        let mut h = PlateHistory::new(
            ig,
            r,
            hp,
            seed,
            InitialState {
                plate: iplate,
                continental: icont,
                omega,
                age_s: age,
                orogen_age_s: orogen_age,
                thickness_m: thickness0,
            },
        );
        h.run();
        // Arc crust is a share of the column; more than the column would
        // turn into negative crust when the arc is rebuilt below.
        if let Some(c) = (0..internal_cells).find(|&c| {
            let (arc, h) = (h.arc_m[c], h.thickness_m[c]);
            arc.is_nan() || arc > h * (1.0 + 1e-9) + 1e-6
        }) {
            return Err(ProcessError::Failed(format!(
                "{TYPE_NAME}: plate history left arc crust {} m in a {} m column (cell {c})",
                h.arc_m[c], h.thickness_m[c]
            )));
        }
        let proj = h.project(ctx.grid, p.coast_detail, p.coast_hurst, seed);
        let mut plate: Vec<u32> = proj.cells.iter().map(|c| c.plate).collect();
        let remap = make_plates_connected(ctx.grid, &mut plate);
        let mut omega_out = vec![Vec3::ZERO; remap.len()];
        for (&old, &new) in &remap {
            omega_out[new as usize] = h.omega[old as usize];
        }
        let continental: Vec<bool> = proj.cells.iter().map(|c| c.continental).collect();
        let mut events: BTreeMap<String, usize> = BTreeMap::new();
        for e in &h.events {
            *events
                .entry(
                    serde_json::to_value(e.kind)
                        .unwrap()
                        .as_str()
                        .unwrap()
                        .to_string(),
                )
                .or_default() += 1;
        }
        let (overlap, chance) = h.initial_overlap();
        let origins = h.continental_origin_shares();
        let sphere = 4.0 * crate::math::PI;
        let submerged = h.submerged_continental().map(|(s, enc)| {
            serde_json::json!({
                "initial": s[0] / sphere,
                "stretched": s[1] / sphere,
                "margin_fill": s[2] / sphere,
                "arc": s[3] / sphere,
                "enclosed": enc / sphere,
            })
        });
        // Arc crust of cells where arcs were active in the last 10 Myr.
        let mut active: Vec<f64> = (0..internal_cells)
            .filter(|&c| h.arc_age_s[c] < 10.0 * MYR)
            .map(|c| h.arc_m[c])
            .collect();
        active.sort_by(f64::total_cmp);
        let q = |f: f64| {
            active
                .get(((active.len() as f64 - 1.0) * f).round() as usize)
                .copied()
        };
        let arc_stats = serde_json::json!({
            "cells": active.len(),
            "p50": q(0.5),
            "p90": q(0.9),
            "max": q(1.0),
        });
        let max_ocean_age = (0..internal_cells)
            .filter(|&c| !h.continental[c])
            .map(|c| h.age_s[c])
            .fold(0.0, f64::max);
        *info = serde_json::json!({
            "internal_level": level,
            "internal_cells": internal_cells,
            "internal_spacing_m": hp.spacing_m,
            "duration_s": h.time_s,
            "plates_initial": np,
            "plates_final": h.alive.iter().filter(|a| **a).count(),
            "plates_output": remap.len(),
            "events": events,
            "event_log": h.events,
            "budget": h.budget,
            "sea_track": h.sea_track,
            "continental_overlap_with_start": overlap,
            "submerged_continental_share_of_planet": submerged,
            "continental_area_by_origin": {
                "initial": origins[0],
                "stretched": origins[1],
                "margin_fill": origins[2],
                "arc": origins[3],
            },
            "overlap_expected_by_chance": chance,
            "oldest_oceanic_crust_s": max_ocean_age,
            "active_arc_crust_m": arc_stats,
            "base_level": h.p.base_level.map(|bl| {
                let e = h.surface(&bl);
                let sea = h.sea_level_m.unwrap_or(f64::NAN);
                let areas = h.grid.areas();
                let total: f64 = areas.iter().sum();
                let land: f64 = (0..e.len()).filter(|&c| e[c] > sea).map(|c| areas[c]).sum();
                serde_json::json!({
                    "sea_level_dry_m": h.sea_level_m,
                    "internal_land_fraction": land / total,
                })
            }),
        });
        Ok((
            plate,
            continental,
            HistoryOutput {
                cells: proj.cells,
                omega: omega_out,
                volcanoes: h.volcanoes.clone(),
                plumes: h.plumes.clone(),
            },
        ))
    }

    /// Arc volcanoes for a history: separate edifices on jittered points
    /// about `arc_volcano_spacing_m` apart, wherever arc crust sits; each
    /// has a random size (lognormal, σ = 0.5) and is eroded with time since
    /// its arc was last active. A volcano narrower than the grid is widened
    /// with its volume kept. Returns crust added per output cell (m).
    fn arc_volcanoes(
        &self,
        ctx: &ProcessContext,
        hc: &[ProjectedCell],
        arc_crust: &[f64],
    ) -> Vec<f64> {
        let p = &self.p;
        let g = ctx.grid;
        let r = ctx.radius_m();
        let vg = PlateHistory::internal_grid(r, p.arc_volcano_spacing_m);
        let spacing = (4.0 * crate::math::PI / vg.cell_count() as f64).sqrt(); // rad
        let seed = derive_seed(ctx.seed, "arc-volcanoes");
        let centers: Vec<(Vec3, f64)> = vg
            .positions()
            .iter()
            .enumerate()
            .map(|(i, &x)| {
                let mut rng = SplitMix64::new(seed ^ crate::rng::mix64(i as u64));
                let t = rng.unit_vector().tangent_at(x);
                let x = (x + t * (0.4 * spacing)).normalize();
                (x, det::exp(0.5 * rng.gaussian()))
            })
            .collect();
        let out_spacing = (4.0 * crate::math::PI / g.cell_count() as f64).sqrt() * r;
        let sigma = p.arc_volcano_radius_m.max(0.7 * out_spacing);
        let height = p.arc_volcano_height_m * (p.arc_volcano_radius_m / sigma).powi(2);
        // Arc crust below this (m) carries no volcano.
        let min_arc = 1000.0;
        let off = vg.neighbor_offsets();
        let nb = vg.neighbor_indices();
        g.positions()
            .par_iter()
            .enumerate()
            .map(|(c, &x)| {
                let v0 = vg.locate(x) as usize;
                let mut cand: Vec<usize> = vec![v0];
                for &m in &nb[off[v0] as usize..off[v0 + 1] as usize] {
                    cand.push(m as usize);
                    for &k in &nb[off[m as usize] as usize..off[m as usize + 1] as usize] {
                        cand.push(k as usize);
                    }
                }
                cand.sort_unstable();
                cand.dedup();
                let mut best = 0.0f64;
                for v in cand {
                    let (xv, size) = centers[v];
                    let d = x.angle_to(xv) * r;
                    if d > 3.0 * sigma {
                        continue;
                    }
                    let k = g.locate_from(xv, c as u32) as usize;
                    let at = &hc[k];
                    if arc_crust[k] < min_arc {
                        continue;
                    }
                    let fresh = det::exp(-at.arc_age_s / p.arc_volcano_erosion_time_s);
                    best = best.max(height * size * fresh * gauss(d, sigma));
                }
                best
            })
            .collect()
    }

    fn mobile_lid(
        &self,
        ctx: &ProcessContext,
        surface: Option<Surface>,
    ) -> Result<Out, ProcessError> {
        let p = &self.p;
        let g = ctx.grid;
        let n = g.cell_count();
        let pos = g.positions();
        let areas = g.areas();
        let r = ctx.radius_m();
        let body_age = ctx.planet.body.age_s;
        let seed = ctx.seed;
        let offsets = g.neighbor_offsets();
        let nbrs = g.neighbor_indices();

        let history_mode = p.history == "plates";
        let mut history_info = serde_json::Value::Null;
        let (plate, continental, hist_out) = if history_mode {
            let (pl, co, out) = self.run_history(ctx, surface, &mut history_info)?;
            (pl, co, Some(out))
        } else {
            let (plate, continental) = self.layout(g, seed);
            (plate, continental, None)
        };
        let (hist_cells, hist_omega, hist_hotspots) = match hist_out {
            Some(o) => (Some(o.cells), Some(o.omega), Some((o.volcanoes, o.plumes))),
            None => (None, None, None),
        };
        let plate_count = plate.iter().max().map_or(0, |m| *m as usize + 1);

        // 3. Euler poles.
        let mut plate_area = vec![NeumaierSum::new(); plate_count];
        let mut plate_cont = vec![NeumaierSum::new(); plate_count];
        for c in 0..n {
            plate_area[plate[c] as usize].add(areas[c]);
            if continental[c] {
                plate_cont[plate[c] as usize].add(areas[c]);
            }
        }
        let plate_area: Vec<f64> = plate_area.iter().map(|s| s.value()).collect();
        let cont_frac: Vec<f64> = plate_cont
            .iter()
            .zip(&plate_area)
            .map(|(c, a)| c.value() / a)
            .collect();
        // With a history, the poles are the history's present poles; the
        // scaling below then only corrects for the change of grid.
        let (axes, mut omega): (Vec<Vec3>, Vec<f64>) = if let Some(w) = &hist_omega {
            (
                w.iter()
                    .map(|w| w.try_normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0)))
                    .collect(),
                w.iter().map(|w| w.length()).collect(),
            )
        } else {
            let mut rng = SplitMix64::new(derive_seed(seed, "euler-poles"));
            let axes: Vec<Vec3> = (0..plate_count).map(|_| rng.unit_vector()).collect();
            let omega: Vec<f64> = (0..plate_count)
                .map(|i| {
                    det::exp(0.35 * rng.gaussian())
                        * (1.0 - (1.0 - p.continental_speed_factor) * cont_frac[i])
                })
                .collect();
            (axes, omega)
        };
        let vel_at = |omega: &[f64], i: usize, x: Vec3| axes[i].cross(x) * (omega[i] * r);
        let raw_mean = area_weighted_mean(
            (0..n).map(|c| vel_at(&omega, plate[c] as usize, pos[c]).length()),
            areas,
        );
        let scale = if raw_mean > 0.0 {
            p.mean_plate_speed_m_s / raw_mean
        } else {
            0.0
        };
        omega.iter_mut().for_each(|w| *w *= scale);
        let velocity: Vec<Vec3> = (0..n)
            .map(|c| vel_at(&omega, plate[c] as usize, pos[c]))
            .collect();

        // 4. Boundary edges (each once, a < b).
        let mut edges: Vec<Edge> = Vec::new();
        for a in 0..n {
            for &b in &nbrs[offsets[a] as usize..offsets[a + 1] as usize] {
                let b = b as usize;
                if b <= a || plate[a] == plate[b] {
                    continue;
                }
                let mid = (pos[a] + pos[b]).normalize();
                let t = (pos[b] - pos[a]).tangent_at(mid).normalize();
                let rel =
                    vel_at(&omega, plate[b] as usize, mid) - vel_at(&omega, plate[a] as usize, mid);
                let opening = rel.dot(t);
                let speed = rel.length();
                let kind = if speed <= 0.0 || opening.abs() < p.transform_ratio * speed {
                    EdgeKind::Transform
                } else if opening > 0.0 {
                    if !continental[a] && !continental[b] {
                        EdgeKind::Ridge
                    } else {
                        EdgeKind::Rift
                    }
                } else {
                    EdgeKind::Subduction // refined after ages are known
                };
                edges.push(Edge {
                    a,
                    b,
                    mid,
                    opening,
                    kind,
                    sub: None,
                });
            }
        }
        let same_plate = |x: usize, y: usize| plate[x] == plate[y];
        fn sources_of(
            edges: &[Edge],
            kinds: &[EdgeKind],
            side: fn(&Edge) -> Vec<usize>,
        ) -> Vec<Source> {
            let mut s = Vec::new();
            for (i, e) in edges.iter().enumerate() {
                if kinds.contains(&e.kind) {
                    for c in side(e) {
                        s.push(Source {
                            cell: c as u32,
                            point: e.mid,
                            tag: i as u32,
                        });
                    }
                }
            }
            s
        }
        let both: fn(&Edge) -> Vec<usize> = |e| vec![e.a, e.b];

        // 5. Oceanic crust age: from the history, or from ridges on the same plate.
        let ocean_age: Vec<f64> = if let Some(hc) = &hist_cells {
            hc.iter()
                .map(|h| h.oceanic_age.unwrap_or(p.max_oceanic_age_s))
                .collect()
        } else {
            let ridge = nearest_source(
                g,
                r,
                &sources_of(&edges, &[EdgeKind::Ridge], both),
                same_plate,
            );
            (0..n)
                .map(|c| {
                    if ridge.tag[c] == u32::MAX {
                        return p.max_oceanic_age_s;
                    }
                    let half_rate = edges[ridge.tag[c] as usize].opening / 2.0;
                    if half_rate <= 0.0 {
                        p.max_oceanic_age_s
                    } else {
                        (ridge.distance_m[c] / half_rate).min(p.max_oceanic_age_s)
                    }
                })
                .collect()
        };

        // Ocean–ocean polarity is a property of the plate pair, not of each
        // edge: the plate whose crust along their shared convergent boundary is
        // older on average (colder, denser) subducts. Deciding per edge would
        // flip the trench from side to side along one boundary.
        let mut pair_age: BTreeMap<(u32, u32), (NeumaierSum, NeumaierSum)> = BTreeMap::new();
        for e in edges
            .iter()
            .filter(|e| e.kind == EdgeKind::Subduction && !continental[e.a] && !continental[e.b])
        {
            let (pa, pb) = (plate[e.a], plate[e.b]);
            let entry = pair_age
                .entry((pa.min(pb), pa.max(pb)))
                .or_insert((NeumaierSum::new(), NeumaierSum::new()));
            let (low_cell, high_cell) = if pa < pb { (e.a, e.b) } else { (e.b, e.a) };
            entry.0.add(ocean_age[low_cell]);
            entry.1.add(ocean_age[high_cell]);
        }
        // For each pair: the plate that subducts.
        let subducting_plate: BTreeMap<(u32, u32), u32> = pair_age
            .iter()
            .map(|(&(lo, hi), (a_lo, a_hi))| {
                ((lo, hi), if a_lo.value() >= a_hi.value() { lo } else { hi })
            })
            .collect();

        // Convergent edges: subduction polarity or collision.
        for e in edges.iter_mut() {
            if e.kind != EdgeKind::Subduction {
                continue;
            }
            let (ca, cb) = (continental[e.a], continental[e.b]);
            e.sub = match (ca, cb) {
                (true, true) => {
                    e.kind = EdgeKind::Collision;
                    None
                }
                (false, true) => Some((e.a, e.b)),
                (true, false) => Some((e.b, e.a)),
                (false, false) => {
                    let key = (plate[e.a].min(plate[e.b]), plate[e.a].max(plate[e.b]));
                    if subducting_plate[&key] == plate[e.a] {
                        Some((e.a, e.b))
                    } else {
                        Some((e.b, e.a))
                    }
                }
            };
        }

        // Distances to each feature on the same plate.
        let trench = nearest_source(
            g,
            r,
            &sources_of(&edges, &[EdgeKind::Subduction], |e| vec![e.sub.unwrap().0]),
            same_plate,
        );
        let arc = nearest_source(
            g,
            r,
            &sources_of(&edges, &[EdgeKind::Subduction], |e| vec![e.sub.unwrap().1]),
            same_plate,
        );
        let collision = nearest_source(
            g,
            r,
            &sources_of(&edges, &[EdgeKind::Collision], both),
            same_plate,
        );
        let rift = nearest_source(
            g,
            r,
            &sources_of(&edges, &[EdgeKind::Rift], both),
            same_plate,
        );
        let transform = nearest_source(
            g,
            r,
            &sources_of(&edges, &[EdgeKind::Transform], both),
            same_plate,
        );
        // Distance to the continent edge (not restricted to plates).
        let mut coast_src = Vec::new();
        for a in 0..n {
            for &b in &nbrs[offsets[a] as usize..offsets[a + 1] as usize] {
                let b = b as usize;
                if continental[a] != continental[b] {
                    coast_src.push(Source {
                        cell: a as u32,
                        point: (pos[a] + pos[b]).normalize(),
                        tag: 0,
                    });
                }
            }
        }
        let coast = nearest_source(g, r, &coast_src, |_, _| true);

        // 6. Crust per cell.
        let thick_noise = Fbm3::new(
            derive_seed(seed, "crust-thickness"),
            FbmParams {
                octaves: 4,
                frequency: 2.0,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let age_noise = Fbm3::new(
            derive_seed(seed, "continental-age"),
            FbmParams {
                octaves: 3,
                frequency: 1.5,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let peak_noise = Fbm3::new(
            derive_seed(seed, "arc-peaks"),
            FbmParams {
                octaves: 3,
                frequency: r / (150.0 * KM),
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let t_def = p.deformation_duration_s;
        // With a history: arc crust rebuilt across active arcs. The history
        // cannot resolve an arc's width and smears its crust over several of
        // its cells. Here the active arc crust within `reach` of a trench is
        // summed per overriding trench cell (each cell's nearest), divided by
        // that cell's width to give a volume per unit trench length
        // (averaged along the trench), and put back in a band of width `arc_width_m` at `arc_distance_m` behind
        // the trench. Volume is kept. Arcs inactive for two
        // `arc_volcano_erosion_time_s`, or farther from a trench, keep the
        // history's crust.
        let arc_crust: Option<Vec<f64>> = hist_cells.as_ref().map(|hc| {
            let reach = p.arc_distance_m + 4.0 * p.history_spacing_m;
            let sigma = p.arc_width_m;
            let active = |c: usize| {
                hc[c].arc_m > 0.0
                    && arc.tag[c] != u32::MAX
                    && arc.distance_m[c] < reach
                    && hc[c].arc_age_s < 2.0 * p.arc_volcano_erosion_time_s
            };
            let source = |c: usize| edges[arc.tag[c] as usize].sub.unwrap().1;
            let mut volume = vec![0.0f64; n];
            for c in 0..n {
                if active(c) {
                    volume[source(c)] += hc[c].arc_m * areas[c];
                }
            }
            // Along the trench: local volume over local trench length, over
            // trench cells within `history_spacing_m` (nearest-cell regions
            // are uneven where the trench bends).
            let mut is_source = vec![false; n];
            for e in &edges {
                if let Some((_, o)) = e.sub {
                    is_source[o] = true;
                }
            }
            let per_length: Vec<f64> = (0..n)
                .into_par_iter()
                .map(|s| {
                    if !is_source[s] {
                        return 0.0;
                    }
                    let (mut v, mut w) = (0.0, 0.0);
                    for k in cells_within(g, pos[s], p.history_spacing_m / r) {
                        let k = k as usize;
                        if is_source[k] {
                            v += volume[k];
                            w += areas[k].sqrt();
                        }
                    }
                    // `areas` are on the unit sphere: volume in m·sr, width
                    // in rad, so volume / width · r is in m².
                    if w > 0.0 { v / w * r } else { 0.0 }
                })
                .collect();
            (0..n)
                .map(|c| {
                    if arc.tag[c] == u32::MAX || arc.distance_m[c] >= reach {
                        return hc[c].arc_m;
                    }
                    let rebuilt = per_length[source(c)]
                        * gauss(arc.distance_m[c] - p.arc_distance_m, sigma)
                        / (sigma * (2.0 * crate::math::PI).sqrt());
                    if active(c) {
                        rebuilt
                    } else {
                        hc[c].arc_m + rebuilt
                    }
                })
                .collect()
        });
        let volcano_add: Vec<f64> = match (&hist_cells, &arc_crust) {
            (Some(hc), Some(ac)) => self.arc_volcanoes(ctx, hc, ac),
            _ => vec![0.0; n],
        };
        struct Cell {
            h: f64,
            load: f64,
            rho: f64,
            crust_age: f64,
            surface_age: f64,
            dynamic: f64,
            /// Crustal thickening by convergence (for the setting).
            orogen: f64,
            arc_add: f64,
            rift_thin: f64,
        }
        let cells: Vec<Cell> = (0..n)
            .into_par_iter()
            .map(|c| {
                let x = pos[c];
                let cont = continental[c];
                let hist = hist_cells.as_ref().map(|hc| hc[c]);
                let (mut h, rho, crust_age) = if cont {
                    let reference = hist.map_or(p.continental_crust_thickness_m, |h| {
                        h.thickness - h.arc_m + arc_crust.as_ref().map_or(0.0, |a| a[c])
                    });
                    let full = reference * (1.0 + 0.08 * thick_noise.sample(x));
                    // With a history the shelves are built by the history;
                    // only the continental slope is left to taper.
                    let width = if hist.is_some() {
                        p.continental_slope_width_m
                    } else {
                        p.continental_margin_width_m
                    };
                    let s = smoothstep(coast.distance_m[c] / width);
                    let h = p.oceanic_crust_thickness_m + (full - p.oceanic_crust_thickness_m) * s;
                    let age = hist.and_then(|h| h.continental_age).unwrap_or_else(|| {
                        body_age * (0.45 + 0.35 * (0.5 + 0.5 * age_noise.sample(x)).clamp(0.0, 1.0))
                    });
                    (h, p.continental_crust_density_kg_m3, age)
                } else {
                    let reference = hist
                        .and_then(|h| {
                            h.oceanic_thickness
                                .map(|t| t - h.arc_m + arc_crust.as_ref().map_or(0.0, |a| a[c]))
                        })
                        .unwrap_or(p.oceanic_crust_thickness_m);
                    let h = reference * (1.0 + 0.05 * thick_noise.sample(x));
                    // A sediment layer from the history joins the column,
                    // with the column's density the mass-weighted mean.
                    let sed = hist.map_or(0.0, |h| h.ocean_sediment_m);
                    let rho = (h * p.oceanic_crust_density_kg_m3 + sed * p.sediment_density_kg_m3)
                        / (h + sed);
                    (h + sed, rho, ocean_age[c])
                };
                let mut surface_age = crust_age;
                let mut dynamic = 0.0;
                let (mut collision_add, mut arc_add, mut rift_thin) = (0.0, 0.0, 0.0);
                let h0 = h;
                // With a history, collisional thickening is already in `h`.
                if hist.is_none() && collision.tag[c] != u32::MAX {
                    let e = &edges[collision.tag[c] as usize];
                    let w = p.collision_width_m;
                    collision_add =
                        p.collision_thickening_fraction * h0 * ((-e.opening) * t_def / 2.0) / w
                            * det::exp(-collision.distance_m[c] / w);
                    if collision_add > 0.05 * h0 {
                        surface_age = surface_age.min(t_def);
                    }
                }
                if arc.tag[c] != u32::MAX {
                    let e = &edges[arc.tag[c] as usize];
                    let d = arc.distance_m[c];
                    let rate = -e.opening;
                    if cont {
                        let w = p.collision_width_m;
                        collision_add += h0 * (p.arc_shortening_fraction * rate * t_def / 2.0) / w
                            * det::exp(-d / w);
                    }
                }
                // Without a history, arc magmatism accumulated over
                // `deformation_duration_s` is a load on the plate; with one,
                // arc crust is already in `h` and volcanoes are added below.
                if hist.is_none() && arc.tag[c] != u32::MAX {
                    let d = arc.distance_m[c];
                    let a = p.arc_magmatic_rate_m2_s * t_def;
                    let sigma = p.arc_width_m;
                    let peaks = (1.0 + p.arc_peak_amplitude * peak_noise.sample(x)).max(0.0);
                    arc_add = a / (sigma * (2.0 * crate::math::PI).sqrt())
                        * gauss(d - p.arc_distance_m, sigma)
                        * peaks;
                    if arc_add > 1000.0 {
                        surface_age = surface_age.min(t_def * 0.2);
                    }
                }
                let mut orogen = collision_add;
                if let Some(hc) = hist {
                    if cont {
                        let excess = (hc.thickness - p.continental_crust_thickness_m).max(0.0);
                        orogen += excess;
                        if excess > 0.05 * p.continental_crust_thickness_m {
                            surface_age = surface_age.min(hc.orogen_age.max(0.0));
                        }
                    }
                }
                if trench.tag[c] != u32::MAX {
                    let d = trench.distance_m[c];
                    let w = p.trench_width_m;
                    dynamic +=
                        -p.trench_depth_m * gauss(d, w) + p.outer_rise_m * gauss(d - 2.5 * w, w);
                }
                if rift.tag[c] != u32::MAX {
                    let e = &edges[rift.tag[c] as usize];
                    let beta = e.opening * t_def / p.rift_width_m;
                    rift_thin = (beta / (1.0 + beta)).min(p.max_rift_thinning)
                        * det::exp(-rift.distance_m[c] / p.rift_width_m);
                    if rift_thin > 0.1 {
                        surface_age = surface_age.min(t_def);
                    }
                }
                if transform.tag[c] != u32::MAX {
                    dynamic -=
                        p.transform_trough_m * gauss(transform.distance_m[c], p.transform_width_m);
                }
                let volcano = volcano_add[c];
                if volcano > 300.0 {
                    surface_age = surface_age.min(hist.map_or(0.0, |h| h.arc_age_s));
                }
                h = (h0 + collision_add + arc_add + volcano) * (1.0 - rift_thin);
                // Shortening thickens the crust downward as well as upward and is
                // compensated as it forms; arc magmatism and volcanoes partly
                // load the plate from above.
                let load = (arc_add + volcano) * (1.0 - rift_thin);
                // Arc crust of an active arc, for the setting.
                let arc_add = hist.map_or(arc_add, |h| {
                    if h.arc_age_s < 2.0 * p.arc_volcano_erosion_time_s {
                        arc_crust.as_ref().map_or(0.0, |a| a[c])
                    } else {
                        0.0
                    }
                });
                Cell {
                    h,
                    load,
                    rho,
                    crust_age,
                    surface_age,
                    dynamic,
                    orogen,
                    arc_add,
                    rift_thin,
                }
            })
            .collect();
        let mut load: Vec<f64> = cells.iter().map(|c| c.load).collect();
        // Lower-crustal flow relaxes the locally compensated part of the crust.
        let base: Vec<f64> = cells.iter().map(|c| c.h - c.load).collect();
        let base = if p.crustal_flow_length_m > 0.0 {
            crate::processes::diffusion::smooth(g, r, &base, p.crustal_flow_length_m)
                .map_err(|e| ProcessError::Failed(format!("{TYPE_NAME}: crustal flow: {e}")))?
        } else {
            base
        };
        let mut thickness: Vec<f64> = base.iter().zip(&load).map(|(b, l)| b + l).collect();
        let density: Vec<f64> = cells.iter().map(|c| c.rho).collect();
        let crust_age: Vec<f64> = cells.iter().map(|c| c.crust_age).collect();
        let mut surface_age: Vec<f64> = cells.iter().map(|c| c.surface_age).collect();
        let mut dynamic: Vec<f64> = cells.iter().map(|c| c.dynamic).collect();

        // Hotspots: tracks of volcanoes carried away by plate motion.
        let mut rng = SplitMix64::new(derive_seed(seed, "hotspots"));
        let mut hotspot_add = vec![0.0f64; n];
        let (mut hs_lat, mut hs_lon, mut hs_plate, mut hs_len) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        if let Some((volcanoes, plumes)) = &hist_hotspots {
            // Volcanoes carried by the plates through the history. Erosion
            // and subsidence are as for the snapshot tracks below.
            let sigma = p.hotspot_volcano_radius_m;
            let mut chain: BTreeMap<u32, Vec<(f64, Vec3)>> = BTreeMap::new();
            for v in volcanoes {
                let t = v.age_s;
                let height = p.hotspot_volcano_crust_m
                    * v.size
                    * (0.35 + 0.65 * det::exp(-t / (0.3 * p.hotspot_track_duration_s)));
                for c in cells_within(g, v.position, 3.0 * sigma / r) {
                    let c = c as usize;
                    let d = pos[c].angle_to(v.position) * r;
                    let add = height * gauss(d, sigma);
                    hotspot_add[c] = hotspot_add[c].max(add);
                    if add > 0.3 * height {
                        surface_age[c] = surface_age[c].min(t);
                    }
                }
                chain.entry(v.plume).or_default().push((t, v.position));
            }
            for (i, pl) in plumes.iter().enumerate() {
                let h = pl.position;
                let home = g.locate(h) as usize;
                for c in cells_within(g, h, 3.0 * p.hotspot_swell_radius_m / r) {
                    let d = pos[c as usize].angle_to(h) * r;
                    dynamic[c as usize] += p.hotspot_swell_m
                        * gauss(d, p.hotspot_swell_radius_m / std::f64::consts::SQRT_2);
                }
                let mut track = chain.remove(&(i as u32)).unwrap_or_default();
                track.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut track_len = 0.0;
                let mut prev = h;
                for (_, x) in track {
                    track_len += prev.angle_to(x) * r;
                    prev = x;
                }
                let ll = h.to_lat_lon();
                hs_lat.push(ll.lat.to_degrees());
                hs_lon.push(ll.lon.to_degrees());
                hs_plate.push(plate[home] as f64);
                hs_len.push(track_len);
            }
        }
        let snapshot_hotspots = if hist_hotspots.is_some() {
            0
        } else {
            p.hotspot_count
        };
        for _ in 0..snapshot_hotspots {
            let h = rng.unit_vector();
            let home = g.locate(h) as usize;
            let pl = plate[home] as usize;
            let steps =
                (p.hotspot_track_duration_s / p.hotspot_volcano_interval_s).floor() as usize;
            let mut track_len = 0.0;
            let mut prev = h;
            for i in 0..=steps {
                let t = i as f64 * p.hotspot_volcano_interval_s;
                let point = h.rotate_about(axes[pl], omega[pl] * t);
                if plate[g.locate(point) as usize] as usize != pl {
                    break; // the track left the plate
                }
                track_len += prev.angle_to(point) * r;
                prev = point;
                let height = p.hotspot_volcano_crust_m
                    * (0.35 + 0.65 * det::exp(-t / (0.3 * p.hotspot_track_duration_s)));
                let sigma = p.hotspot_volcano_radius_m;
                for c in cells_within(g, point, 3.0 * sigma / r) {
                    let c = c as usize;
                    let d = pos[c].angle_to(point) * r;
                    let add = height * gauss(d, sigma);
                    hotspot_add[c] = hotspot_add[c].max(add);
                    if add > 0.3 * height {
                        surface_age[c] = surface_age[c].min(t);
                    }
                }
            }
            for c in cells_within(g, h, 3.0 * p.hotspot_swell_radius_m / r) {
                let d = pos[c as usize].angle_to(h) * r;
                dynamic[c as usize] += p.hotspot_swell_m
                    * gauss(d, p.hotspot_swell_radius_m / std::f64::consts::SQRT_2);
            }
            let ll = h.to_lat_lon();
            hs_lat.push(ll.lat.to_degrees());
            hs_lon.push(ll.lon.to_degrees());
            hs_plate.push(pl as f64);
            hs_len.push(track_len);
        }
        for c in 0..n {
            let total = thickness[c] + hotspot_add[c];
            let clamped = total.clamp(p.min_crust_thickness_m, p.max_crust_thickness_m);
            // Capping removes load first (gravitational collapse of young
            // relief); raising to the minimum adds to the base.
            load[c] = (load[c] + hotspot_add[c] - (total - clamped).max(0.0)).max(0.0);
            thickness[c] = clamped;
        }

        // Settings and boundary types.
        let mut boundary = vec![0u32; n];
        let rank = |k: u32| [0, 3, 2, 5, 4, 1][k as usize]; // none < transform < rift < ridge < collision < subduction
        for e in &edges {
            let k = match e.kind {
                EdgeKind::Ridge => 1,
                EdgeKind::Rift => 2,
                EdgeKind::Subduction => 3,
                EdgeKind::Collision => 4,
                EdgeKind::Transform => 5,
            };
            for c in [e.a, e.b] {
                if rank(k) > rank(boundary[c]) {
                    boundary[c] = k;
                }
            }
        }
        let setting_of: Vec<u32> = (0..n)
            .map(|c| {
                let cell = &cells[c];
                let cont = continental[c];
                if !cont && trench.tag[c] != u32::MAX && trench.distance_m[c] < p.trench_width_m {
                    setting("trench")
                } else if hotspot_add[c] > 1000.0 {
                    setting("hotspot_volcano")
                } else if cell.arc_add > 1500.0 {
                    if cont {
                        setting("continental_arc")
                    } else {
                        setting("island_arc")
                    }
                } else if cell.orogen > 0.1 * p.continental_crust_thickness_m {
                    setting("orogen")
                } else if cell.rift_thin > 0.1 {
                    setting("rift")
                } else if !cont && crust_age[c] < 5.0 * MYR {
                    setting("mid_ocean_ridge")
                } else if transform.tag[c] != u32::MAX
                    && transform.distance_m[c] < p.transform_width_m
                {
                    setting("transform_fault")
                } else if cont && coast.distance_m[c] < p.continental_margin_width_m {
                    setting("passive_margin")
                } else if cont {
                    setting("craton")
                } else {
                    setting("ocean_basin")
                }
            })
            .collect();

        // Tables and diagnostics.
        let mut pole_lat = Vec::new();
        let mut pole_lon = Vec::new();
        let mut mean_speed = Vec::new();
        for i in 0..plate_count {
            let ll = axes[i].to_lat_lon();
            pole_lat.push(ll.lat.to_degrees());
            pole_lon.push(ll.lon.to_degrees());
            let mut s = NeumaierSum::new();
            for c in 0..n {
                if plate[c] as usize == i {
                    s.add(velocity[c].length() * areas[c]);
                }
            }
            mean_speed.push(s.value() / plate_area[i]);
        }
        let r2 = r * r;
        let plates = Table::new()
            .with(
                "id",
                Unit::dimensionless(),
                "plate index (plate_id category)",
                (0..plate_count).map(|i| i as f64).collect(),
            )
            .with("pole_lat", Unit::degree(), "Euler pole latitude", pole_lat)
            .with("pole_lon", Unit::degree(), "Euler pole longitude", pole_lon)
            .with(
                "angular_speed",
                Unit::new("rad/s", crate::units::Dimensions::lmt(0, 0, -1)),
                "rotation rate about the pole",
                omega.clone(),
            )
            .with(
                "area",
                Unit::square_meter(),
                "plate area",
                plate_area.iter().map(|a| a * r2).collect(),
            )
            .with(
                "continental_fraction",
                Unit::dimensionless(),
                "share of the plate that is continental crust",
                cont_frac.clone(),
            )
            .with(
                "mean_speed",
                Unit::velocity(),
                "area-weighted mean surface speed",
                mean_speed,
            );
        let hotspots = Table::new()
            .with("lat", Unit::degree(), "current hotspot latitude", hs_lat)
            .with("lon", Unit::degree(), "current hotspot longitude", hs_lon)
            .with(
                "plate",
                Unit::dimensionless(),
                "plate above the hotspot",
                hs_plate,
            )
            .with(
                "track_length",
                Unit::meter(),
                "length of the volcano chain",
                hs_len,
            );
        let mut edge_len: BTreeMap<&str, f64> = BTreeMap::new();
        for e in &edges {
            let name = BOUNDARY_TYPES[match e.kind {
                EdgeKind::Ridge => 1,
                EdgeKind::Rift => 2,
                EdgeKind::Subduction => 3,
                EdgeKind::Collision => 4,
                EdgeKind::Transform => 5,
            }];
            // Each grid edge is roughly one cell spacing long.
            let len = g.face_lengths()[offsets[e.a] as usize..offsets[e.a + 1] as usize]
                .iter()
                .zip(&nbrs[offsets[e.a] as usize..offsets[e.a + 1] as usize])
                .find(|(_, m)| **m as usize == e.b)
                .map(|(l, _)| *l)
                .unwrap_or(0.0);
            *edge_len.entry(name).or_default() += len * r;
        }
        let achieved_cont = area_weighted_mean(
            continental.iter().map(|&b| if b { 1.0 } else { 0.0 }),
            areas,
        );
        let info = serde_json::json!({
            "regime": "mobile_lid",
            "plates": plate_count,
            "continental_fraction": achieved_cont,
            "mean_plate_speed_m_s": area_weighted_mean(velocity.iter().map(|v| v.length()), areas),
            "boundary_length_m": edge_len,
            "history": history_info,
        });

        Ok(Out {
            plate,
            plate_labels: (0..plate_count).map(|i| format!("plate_{i:02}")).collect(),
            velocity,
            boundary,
            crust_type: continental
                .iter()
                .map(|&b| if b { CRUST_CONTINENTAL } else { CRUST_OCEANIC })
                .collect(),
            thickness,
            load,
            density,
            crust_age,
            surface_age,
            setting: setting_of,
            dynamic,
            recent_thickening: hist_cells
                .as_ref()
                .map(|hc| hc.iter().map(|c| c.window_change_m).collect())
                .unwrap_or_else(|| vec![0.0; n]),
            substrate_density: p.mantle_density_kg_m3,
            thin_pole: None,
            plates,
            hotspots,
            info,
        })
    }

    /// Degree-1 asymmetry: its amplitude, the axis toward the thick-crust
    /// side, the boundary offset along it, and the pattern in [-1, 1] (+1 on
    /// the thick-crust side).
    #[allow(clippy::type_complexity)]
    fn dichotomy(
        &self,
        ctx: &ProcessContext,
    ) -> (f64, Vec3, f64, Box<dyn Fn(Vec3) -> f64 + Sync + '_>) {
        let mut rng = SplitMix64::new(derive_seed(ctx.seed, "dichotomy"));
        let axis = rng.unit_vector();
        let offset = rng.range_f64(-0.3, 0.3);
        let drawn = rng.range_f64(0.15, 0.45);
        let drawn_width = rng.range_f64(0.12, 0.6);
        let amp = self.p.dichotomy.unwrap_or(drawn);
        let warp = Fbm3::new(
            derive_seed(ctx.seed, "dichotomy-warp"),
            FbmParams {
                octaves: 5,
                frequency: 1.5,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let rough = self.p.boundary_roughness;
        let width = self.p.dichotomy_width.unwrap_or(drawn_width);
        (
            amp,
            axis,
            offset,
            Box::new(move |x: Vec3| {
                tanh((x.dot(axis) - offset + 2.0 * rough * warp.sample(x)) / width)
            }),
        )
    }

    /// The enriched terrane: a spherical cap of `enriched_terrane_fraction`
    /// of the surface, with a smooth, noise-warped edge. Returns the field
    /// (0–1) and, if there is one, its centre and measured area fraction
    /// (area where the field is ≥ 0.5).
    #[allow(clippy::type_complexity)]
    fn enriched_terrane(
        &self,
        ctx: &ProcessContext,
        thin_pole: Option<Vec3>,
    ) -> (Vec<f64>, Option<(Vec3, f64)>) {
        let p = &self.p;
        let g = ctx.grid;
        let n = g.cell_count();
        if p.enriched_terrane_fraction <= 0.0 {
            return (vec![0.0; n], None);
        }
        let mut rng = SplitMix64::new(derive_seed(ctx.seed, "enriched-terrane"));
        let centre = match p.enriched_terrane_center_deg {
            Some([lat, lon]) => crate::math::LatLon::from_degrees(lat, lon).to_unit_vector(),
            None => thin_pole.unwrap_or_else(|| rng.unit_vector()),
        };
        // Cap of area fraction f: 1 − cos θ = 2f.
        let theta = det::acos(1.0 - 2.0 * p.enriched_terrane_fraction);
        let width = p.enriched_terrane_edge * theta;
        let warp = Fbm3::new(
            derive_seed(ctx.seed, "enriched-terrane-warp"),
            FbmParams {
                octaves: 5,
                frequency: 2.0,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let rough = p.boundary_roughness;
        let pos = g.positions();
        let field: Vec<f64> = pos
            .par_iter()
            .map(|&x| {
                let d = x.angle_to(centre) + rough * theta * warp.sample(x);
                1.0 - smoothstep((d - theta) / width + 0.5)
            })
            .collect();
        let areas = g.areas();
        let total: f64 = areas.iter().sum();
        let inside: f64 = (0..n).filter(|&c| field[c] >= 0.5).map(|c| areas[c]).sum();
        (field, Some((centre, inside / total)))
    }

    fn single_lid(&self, ctx: &ProcessContext, regime: &str) -> Result<Out, ProcessError> {
        let p = &self.p;
        let g = ctx.grid;
        let n = g.cell_count();
        let pos = g.positions();
        let r = ctx.radius_m();
        let body_age = ctx.planet.body.age_s;
        let thick_noise = Fbm3::new(
            derive_seed(ctx.seed, "crust-thickness"),
            FbmParams {
                octaves: 4,
                frequency: 2.0,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let mut out = Out {
            plate: vec![0; n],
            plate_labels: vec!["lid".into()],
            velocity: vec![Vec3::ZERO; n],
            boundary: vec![0; n],
            crust_type: vec![0; n],
            thickness: vec![0.0; n],
            load: vec![0.0; n],
            density: vec![0.0; n],
            crust_age: vec![0.0; n],
            surface_age: vec![0.0; n],
            setting: vec![0; n],
            dynamic: vec![0.0; n],
            recent_thickening: vec![0.0; n],
            substrate_density: p.mantle_density_kg_m3,
            thin_pole: None,
            plates: Table::new(),
            hotspots: Table::new(),
            info: serde_json::Value::Null,
        };
        match regime {
            "ice_shell" => {
                #[allow(clippy::needless_range_loop)] // several parallel arrays
                for c in 0..n {
                    out.crust_type[c] = CRUST_ICE;
                    out.thickness[c] =
                        p.ice_shell_thickness_m * (1.0 + 0.1 * thick_noise.sample(pos[c]));
                    out.density[c] = p.ice_density_kg_m3;
                    out.crust_age[c] = body_age * p.ice_surface_age_fraction;
                    out.surface_age[c] = body_age * p.ice_surface_age_fraction;
                    out.setting[c] = setting("ice_plains");
                }
                out.substrate_density = p.ocean_density_kg_m3;
                out.info = serde_json::json!({ "regime": regime });
            }
            "stagnant_lid" | "inactive" => {
                let stagnant = regime == "stagnant_lid";
                let (amp, axis, offset, pattern) = self.dichotomy(ctx);
                let (h0, rho, ctype) = if stagnant {
                    (
                        p.lid_crust_thickness_m,
                        p.lid_crust_density_kg_m3,
                        CRUST_VOLCANIC,
                    )
                } else if p.primary_crust == "anorthositic" {
                    (
                        p.primary_crust_thickness_m,
                        p.primary_crust_density_kg_m3,
                        CRUST_ANORTHOSITIC,
                    )
                } else {
                    (
                        p.primary_crust_thickness_m,
                        p.lid_crust_density_kg_m3,
                        CRUST_VOLCANIC,
                    )
                };
                let s: Vec<f64> = pos.par_iter().map(|&x| pattern(x)).collect();
                for c in 0..n {
                    out.crust_type[c] = ctype;
                    out.density[c] = rho;
                    out.thickness[c] =
                        h0 * (1.0 + amp * s[c]) * (1.0 + 0.12 * thick_noise.sample(pos[c]));
                    out.crust_age[c] = 0.97 * body_age;
                    let f = 0.5 * (1.0 + s[c]);
                    out.surface_age[c] = if stagnant {
                        body_age * (p.lowland_age_fraction + (0.97 - p.lowland_age_fraction) * f)
                    } else {
                        0.97 * body_age
                    };
                    out.setting[c] = if stagnant && s[c] < 0.0 {
                        setting("volcanic_plains")
                    } else {
                        setting("highlands")
                    };
                }
                let mut prov_lat = Vec::new();
                let mut prov_lon = Vec::new();
                if stagnant {
                    let mut rng = SplitMix64::new(derive_seed(ctx.seed, "volcanic-provinces"));
                    let ang_r = (p.province_radius_m / r).min(0.5);
                    let shield_sigma = (p.shield_radius_m / r).min(0.08);
                    let mut shield_add = vec![0.0f64; n];
                    for _ in 0..p.volcanic_province_count {
                        let centre = rng.unit_vector();
                        let ll = centre.to_lat_lon();
                        prov_lat.push(ll.lat.to_degrees());
                        prov_lon.push(ll.lon.to_degrees());
                        for c in cells_within(g, centre, 3.0 * ang_r) {
                            let c = c as usize;
                            let w =
                                gauss(pos[c].angle_to(centre), ang_r / std::f64::consts::SQRT_2);
                            out.thickness[c] += h0 * p.province_thickening * w;
                            out.load[c] += h0 * p.province_thickening * w;
                            out.dynamic[c] += p.province_swell_m * w;
                            out.surface_age[c] =
                                out.surface_age[c].min(body_age * (0.2 + 0.8 * (1.0 - w)));
                            if w > 0.3 {
                                out.setting[c] = setting("volcanic_province");
                            }
                        }
                        for _ in 0..p.shields_per_province {
                            // Shield volcanoes within the inner half of the province.
                            let dir = rng
                                .unit_vector()
                                .tangent_at(centre)
                                .try_normalize()
                                .unwrap_or(Vec3::X);
                            let off = rng.range_f64(0.0, 0.5) * ang_r;
                            let at = centre.rotate_about(
                                centre.cross(dir).try_normalize().unwrap_or(Vec3::Z),
                                off,
                            );
                            let height = p.shield_crust_m * rng.range_f64(0.5, 1.0);
                            let age = body_age * rng.range_f64(0.02, 0.2);
                            for c in cells_within(g, at, 3.0 * shield_sigma) {
                                let c = c as usize;
                                let add = height * gauss(pos[c].angle_to(at), shield_sigma);
                                if add > shield_add[c] {
                                    shield_add[c] = add;
                                }
                                if add > 0.3 * height {
                                    out.surface_age[c] = out.surface_age[c].min(age);
                                    out.setting[c] = setting("shield_volcano");
                                }
                            }
                        }
                    }
                    for (c, add) in shield_add.iter().enumerate() {
                        out.thickness[c] += add;
                        out.load[c] += add;
                    }
                }
                for c in 0..n {
                    out.thickness[c] = out.thickness[c].max(p.min_crust_thickness_m);
                }
                out.hotspots = Table::new()
                    .with(
                        "lat",
                        Unit::degree(),
                        "volcanic province centre latitude",
                        prov_lat,
                    )
                    .with(
                        "lon",
                        Unit::degree(),
                        "volcanic province centre longitude",
                        prov_lon,
                    );
                if amp > 0.0 {
                    out.thin_pole = Some(-axis);
                }
                let ll = axis.to_lat_lon();
                out.info = serde_json::json!({
                    "regime": regime,
                    "dichotomy_amplitude": amp,
                    "dichotomy_thick_side_lat_deg": ll.lat.to_degrees(),
                    "dichotomy_thick_side_lon_deg": ll.lon.to_degrees(),
                    "dichotomy_offset": offset,
                });
            }
            other => {
                return Err(ProcessError::Failed(format!(
                    "{TYPE_NAME}: unknown regime '{other}'"
                )));
            }
        }
        out.plates = Table::new()
            .with("id", Unit::dimensionless(), "plate index", vec![0.0])
            .with(
                "area",
                Unit::square_meter(),
                "plate area",
                vec![4.0 * crate::math::PI * r * r],
            );
        Ok(out)
    }
}

impl Process for Tectonics {
    fn type_name(&self) -> &'static str {
        TYPE_NAME
    }
    fn version(&self) -> u32 {
        1
    }
    fn params_json(&self) -> serde_json::Value {
        serde_json::to_value(&self.p).expect("json")
    }
    fn inputs(&self) -> Vec<FieldSpec> {
        vec![
            FieldSpec::new(
                self.names.get("tectonic_regime"),
                FieldKind::Global,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                self.names.get("surface_temperature"),
                FieldKind::Global,
                Unit::kelvin(),
                "",
            ),
            FieldSpec::new(
                self.names.get("liquid_water"),
                FieldKind::Global,
                Unit::dimensionless(),
                "",
            ),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::new(
                n("plate_id"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Plate (or 'lid') each cell belongs to",
            ),
            FieldSpec::new(
                n("plate_velocity"),
                FieldKind::Vector,
                Unit::velocity(),
                "Surface velocity of the plate",
            ),
            FieldSpec::new(
                n("boundary_type"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Plate boundary at the cell, if any",
            ),
            FieldSpec::new(
                n("crust_type"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Kind of crust",
            ),
            FieldSpec::scalar(n("crust_thickness"), Unit::meter(), "Crust thickness"),
            FieldSpec::scalar(
                n("crust_load_thickness"),
                Unit::meter(),
                "Part of the crust added recently (orogens, arcs, volcanoes), supported by the elastic lithosphere",
            ),
            FieldSpec::scalar(n("crust_density"), Unit::density(), "Mean crust density"),
            FieldSpec::scalar(
                n("crust_age"),
                Unit::second(),
                "Time since the crust formed",
            ),
            FieldSpec::scalar(
                n("surface_age"),
                Unit::second(),
                "Time since the surface was last renewed",
            ),
            FieldSpec::new(
                n("tectonic_setting"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Geological setting",
            ),
            FieldSpec::scalar(
                n("dynamic_topography"),
                Unit::meter(),
                "Relief not supported by crustal isostasy (trenches, swells)",
            ),
            FieldSpec::new(
                n("substrate_density"),
                FieldKind::Global,
                Unit::density(),
                "Density of the layer the crust floats on",
            ),
            FieldSpec::scalar(
                n("enriched_terrane"),
                Unit::dimensionless(),
                "Share of the cell in a terrane enriched in heat-producing elements (KREEP-like); 0 where there is none",
            ),
            FieldSpec::scalar(
                n("recent_crust_thickening"),
                Unit::meter(),
                "Crust thickness added by tectonics over the final stretch of a plate history left to landscape evolution (negative where stretched); 0 without one",
            ),
            FieldSpec::new(
                n("plates"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Plate table",
            ),
            FieldSpec::new(
                n("hotspots"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Hotspots / volcanic provinces",
            ),
            FieldSpec::new(
                n("tectonics_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Diagnostics",
            ),
        ]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let regime = inputs.text(self.names.get("tectonic_regime"))?;
        let surface = Surface {
            temperature_k: inputs.number(self.names.get("surface_temperature"))?,
            liquid_water: inputs.number(self.names.get("liquid_water"))? > 0.5,
        };
        let mut out = match regime {
            "mobile_lid" if self.p.history == "plates" => {
                // The plate history and everything assembled from it (plate boundaries,
                // distances to trenches, arcs and coasts, crust profiles across them) are
                // built on the history's own grid, whose spacing is a physical length.
                // The output grid then receives cell means of that one result, so the
                // tectonic state is the same at every output level (see
                // docs/record_convergence.md).
                let hgrid = PlateHistory::internal_grid(ctx.radius_m(), self.p.history_spacing_m);
                let hctx = ProcessContext {
                    grid: &hgrid,
                    planet: ctx.planet,
                    materials: ctx.materials,
                    seed: ctx.seed,
                    stage_id: ctx.stage_id,
                };
                let out = self.mobile_lid(&hctx, Some(surface))?;
                out.to_cell_means(&hgrid, ctx.grid)
            }
            "mobile_lid" => self.mobile_lid(ctx, Some(surface))?,
            other => self.single_lid(ctx, other)?,
        };
        let terrane = self.enriched_terrane(ctx, out.thin_pole);
        if let (Some((centre, measured)), Some(info)) = (terrane.1, out.info.as_object_mut()) {
            let ll = centre.to_lat_lon();
            info.insert(
                "enriched_terrane".into(),
                serde_json::json!({
                    "center_lat_deg": ll.lat.to_degrees(),
                    "center_lon_deg": ll.lon.to_degrees(),
                    "area_fraction": measured,
                }),
            );
        }
        let cat = |values: Vec<u32>, labels: &[&str]| {
            FieldData::Categorical(CategoricalField {
                values,
                labels: labels.iter().map(|s| s.to_string()).collect(),
            })
        };
        Ok(vec![
            FieldData::Categorical(CategoricalField {
                values: out.plate,
                labels: out.plate_labels,
            }),
            FieldData::Vector(out.velocity),
            cat(out.boundary, &BOUNDARY_TYPES),
            cat(out.crust_type, &CRUST_TYPES),
            FieldData::Scalar(out.thickness),
            FieldData::Scalar(out.load),
            FieldData::Scalar(out.density),
            FieldData::Scalar(out.crust_age),
            FieldData::Scalar(out.surface_age),
            cat(out.setting, &SETTINGS),
            FieldData::Scalar(out.dynamic),
            FieldData::Global(GlobalValue::Number(out.substrate_density)),
            FieldData::Scalar(terrane.0),
            FieldData::Scalar(out.recent_thickening),
            FieldData::Global(GlobalValue::Table(out.plates)),
            FieldData::Global(GlobalValue::Table(out.hotspots)),
            FieldData::Global(GlobalValue::Record(out.info)),
        ])
    }
}

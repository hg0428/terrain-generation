//! `core.surface_history`: impacts and late flood volcanism, applied in time
//! order so younger events overprint older ones.
//!
//! **Impact population.** Neukum (2001) lunar production function and
//! chronology (see [`population`]), × `craters.flux_scale`, drawn per
//! quarter-octave size bin so a crater is identical whatever the grid level
//! or smallest size. The function is fitted for 10 m–300 km; larger basins
//! continue at its 300 km slope (an extrapolation). Ages beyond
//! `craters.max_crater_age_s` (4.2 Gyr) are not generated. A crater is kept
//! only where the tectonic surface (`surface_age`) is older than it. Other
//! bodies use the lunar functions scaled by `flux_scale`; impactor-population
//! and crater-size scaling between bodies are not modelled yet.
//!
//! **Crater shape** (see [`crater`] and [`BasinParams`]). Simple bowls,
//! complex craters (flat floor, central peak), protobasins, peak-ring and
//! multi-ring basins, with lunar transitions scaled to other gravities by
//! 1/g. Depth (rim to floor) from Pike (1977) for craters and from Williams
//! & Zuber (1998)'s basin fit from the peak-ring onset. The rim height is
//! solved so that rim and blanket hold exactly the cavity volume
//! (× 1 + bulking), so craters create no material. Basin relaxation by
//! lower-crustal flow is an option, off by default (see [`relax`]): on the
//! Moon it needed a lithosphere thinner than any in the default record
//! (Kamata et al. 2015).
//!
//! **Ejecta and the surface layer.** The surface composition field describes
//! a layer `surface_layer_m` thick. Primary ejecta thins as (r/R)⁻³ (the same
//! law as the topographic blanket, which ends at `ejecta.extent` radii).
//! Beyond `ejecta.continuous_radii` it is discontinuous: it lands in clumps
//! that make rays (see [`crater::RayField`]). Landing ejecta
//! excavates and mixes local ground: by mass, μ parts local to 1 part primary
//! (Oberbeck 1975's local mixing ratio μ = a·Rᵇ, with R the range). The
//! disturbed thickness is t·(1 + μ); the layer takes min(1, that / layer) of
//! the deposit, which is itself only 1/(1 + μ) foreign. Far from a crater
//! ejecta therefore mostly churns local rock rather than replacing it.
//! Everything churned is fresh: secondaries expose immature local material
//! as well as primary ejecta (Hawke et al. 2004; Elliott et al. 2018).
//! Distal ejecta beyond `ejecta.extent` changes composition and exposure
//! only, not elevation (it is thin at grid scale). Clumps narrower than a
//! cell are averaged over it.
//! Cells whose tectonic surface is younger than an impact keep their
//! composition and exposure; their topography is not yet masked (a crater
//! overlapping younger crust still reshapes it).
//!
//! **Exposure ages.** `surface_exposure_ages` gives, per cell, the fraction
//! of its area whose surface layer was last made fresh in each age bin (four
//! bins per decade from 1 Myr, plus [0, 1 Myr) and an open last bin). The
//! surface is renewed by crater interiors (melt and breccia), by ejecta, and
//! by new lava. A deposit at least `ejecta.reset_thickness_m` thick renews
//! the ground it reaches, a thinner one the fraction thickness /
//! reset_thickness (taken to land as patches, the way secondary craters and
//! ejecta blobs do). Of the renewed ground, only the primary ejecta's share
//! 1/(1 + μ) counts as fresh: the rest is churned local soil, taken to keep
//! its maturity. So rays fade outward as local material dominates. Both are
//! assumptions; Hawke et al. (2004) argue that secondaries also expose
//! immature local material, which would make rays brighter than this. A distribution,
//! not one age, because rays and small craters renew part of a cell. The
//! space-weathering stage turns it into optical maturity.
//!
//! **Flood volcanism** (see [`lava`]; default on inactive bodies). A total
//! volume (`volcanism.volume_gel_m`, as a global layer) erupts in episodes
//! spread over `start_age_s`..`end_age_s` with a relative rate table. Each
//! episode opens `vents_per_episode` vents, drawn where magma can reach the
//! surface (∝ height of the magma level above ground × area); a vent whose
//! lake reaches the magma level passes its leftover to further vents. Magma
//! reaches the surface only where its hydrostatic level, set by the
//! lithostatic pressure at a source `source_depth_*` below the datum, stands
//! above the ground (see [`lava::magma_level`]). Over isostatically
//! compensated crust that level is uniform; over basins whose crust was
//! thinned by excavation (superisostatic mantle plugs) it is higher, so
//! eruptions favour basins. Each vent's lava runs downhill, fills the
//! depression as a level lake, and spills into lower ones; the lake never
//! rises above the hydrostatic level. After each episode the lava's weight
//! bends an elastic lithosphere of the episode's elastic thickness
//! (`lithosphere`; thin-plate flexure, [`crate::processes::flexure`]): the
//! ground and Moho sink by the deflection, reported as
//! `lava_load_subsidence`, and later magma levels see the real column.
//! Added lava is reported as
//! `lava_thickness` and is part of `crust_thickness_resurfaced`; it is not yet
//! taken from the mantle in the element budget.
//!
//! **Crater retention** (default on mobile-lid bodies with liquid water):
//! craters older than the retention age are not drawn. A stand-in for
//! erosion until milestone 3.

pub mod crater;
pub mod dike;
pub mod lateral;
pub mod lava;
pub mod population;
pub mod relax;

use crate::field::{
    CategoricalField, CompositionField, FieldData, FieldKind, FieldSpec, GlobalValue, Table,
};
use crate::grid::CellId;
use crate::math::{NeumaierSum, det};
use crate::process::{
    ConservationLaw, FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params,
};
use crate::rng::{SplitMix64, derive_seed};
use crate::units::Unit;
use crater::{
    BasinParams, EXCAVATION_DEPTH_RATIO, LUNAR_GRAVITY, MorphologyKind, PIKE_TRANSITION_KM,
    RayField, carve, crater_shape, pike_lunar, transient_diameter,
};
use population::{Crater, GYR, PopulationSpec, inverse_n1, n1};
use relax::{InflowParams, RelaxationParams};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const TYPE_NAME: &str = "core.surface_history";
pub const DESCRIPTION: &str = "Impact cratering and flood volcanism in time order: craters, ejecta and rays, lava, exposure ages";

const INPUTS: [&str; 10] = [
    "elevation_dry",
    "surface_age",
    "bedrock_material",
    "bedrock_minerals",
    "crust_thickness",
    "crust_density",
    "substrate_density",
    "tectonic_regime",
    "liquid_water",
    "enriched_terrane",
];
const OUTPUTS: [&str; 13] = [
    "elevation_resurfaced",
    "lava_thickness",
    "lava_load_subsidence",
    "basin_relaxation_uplift",
    "crust_thickness_resurfaced",
    "surface_material",
    "surface_minerals",
    "surface_age_resurfaced",
    "surface_exposure_ages",
    "unresolved_ejecta_thickness",
    "craters",
    "eruptions",
    "surface_history_info",
];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CraterParams {
    /// Impact flux relative to the Moon's.
    #[serde(default = "d_one")]
    pub flux_scale: f64,
    #[serde(default = "d_max_age")]
    pub max_crater_age_s: f64,
    /// Smallest crater drawn, in grid spacings.
    #[serde(default = "d_min_cells")]
    pub min_diameter_cells: f64,
    /// Smallest crater drawn (m), if larger than `min_diameter_cells` spacings.
    #[serde(default)]
    pub min_diameter_m: f64,
    /// Largest crater, as a fraction of the body's radius.
    #[serde(default = "d_max_frac")]
    pub max_diameter_radius_fraction: f64,
    #[serde(default = "d_bins")]
    pub bins_per_octave: u32,
    #[serde(default = "d_floor")]
    pub floor_fraction: f64,
    #[serde(default = "d_peak")]
    pub central_peak_fraction: f64,
    /// Oldest crater kept. Default: `auto_retention_age_s` on mobile-lid bodies
    /// with liquid water, none otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub retention_age_s: Option<f64>,
    /// 100 Myr: a stand-in until erosion is simulated (milestone 3), not a fit.
    #[serde(default = "d_auto_ret")]
    pub auto_retention_age_s: f64,
}

impl Default for CraterParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EjectaParams {
    /// Outer edge of the topographic blanket, in crater radii.
    #[serde(default = "d_extent")]
    pub extent: f64,
    /// Ejecta volume = (1 + bulking) × cavity volume. 0 conserves volume.
    #[serde(default)]
    pub bulking: f64,
    /// Ejecta is continuous out to this many radii; beyond, its clumping
    /// ([`crater::RayField`]) ramps in over the next `continuous_radii`
    /// (smoothstep; the ramp is an assumption). Minton et al. (2019, citing
    /// Melosh 1989) put the onset of a heterogeneous blanket at ~2.3 radii.
    #[serde(default = "d_continuous")]
    pub continuous_radii: f64,
    /// Upper limit on how far distal ejecta is followed, in crater radii.
    /// Rays end before this where their renewal falls below
    /// `ray_min_renewal`; this cap only bounds the cost.
    #[serde(default = "d_ray_extent")]
    pub ray_extent: f64,
    /// Expected number of prominent rays per crater (up-crossings of the
    /// median concentration around the crater; [`crater::RayScale`]). The
    /// rays are seeded by the topography of the impact site (Sabuwala et
    /// al. 2018: N ∝ impactor diameter / wavelength of the ground's
    /// undulation), which this engine does not resolve at impactor scale.
    /// Default 10: observed, not derived: lunar craters 10 m–84 km across
    /// have 6–20 rays, mean 10.7 (Elliott et al. 2018, Table 2), and Huang
    /// et al. (2017) use 6–14 from the same mapping.
    #[serde(default = "d_ray_count")]
    pub ray_count: f64,
    /// Lognormal contrast σ of the prominent rays (standard deviation of
    /// ln C). Default 1: an assumption, an order-one contrast; no source
    /// gives it. 0 removes them.
    #[serde(default = "d_ray_contrast")]
    pub ray_contrast: f64,
    /// Spacing of the clumps the ejecta curtain breaks into (rad). Default
    /// 0.058: the mean of 0.051 ± 0.009 and 0.065 ± 0.007 for two targets in
    /// Kadono et al. (2019, arXiv:1912.08994), independent of impact speed
    /// (2–6 km/s), grain size and shape.
    #[serde(default = "d_clump_angle")]
    pub ray_clump_angle_rad: f64,
    /// Extent of the clumps in ln(range), as a multiple of their spacing.
    /// Default 2: Kadono et al. find θc of the order of the ratio of
    /// fluctuation to radial velocity, and range ∝ v², so a clump spreads
    /// over ~2θc in ln(range).
    #[serde(default = "d_clump_range")]
    pub ray_clump_range_ratio: f64,
    /// Lognormal contrast σ of the clumps. Default 0.5: an assumption; no
    /// source gives it. 0 removes them.
    #[serde(default = "d_clump_contrast")]
    pub ray_clump_contrast: f64,
    /// Random Fourier modes per scale (rays, clumps) in each crater's field.
    #[serde(default = "d_ray_modes")]
    pub ray_modes: u32,
    /// Distal ejecta is followed out to where even the strongest clump
    /// renews or replaces less than this fraction of a cell. A cost cutoff:
    /// at the default 0.05, optical maturity changes by at most ~0.01
    /// (fresh 0.31, mature 0.12) where distal ejecta is dropped.
    #[serde(default = "d_ray_min_renewal")]
    pub ray_min_renewal: f64,
    /// Depth/diameter of secondary craters, for their renewal of the
    /// surface ([`crater::renewal_depth_m`]). Default 0.11: Pike & Wilhelms
    /// (1978) for simple secondaries 0.2–40 km across, as cited by Singer et
    /// al. (2020), who also cite 0.07–0.14 for Tycho secondaries.
    #[serde(default = "d_secondary_depth")]
    pub secondary_depth_ratio: f64,
    /// Largest secondary crater vs primary diameter D and range R (both
    /// km): d = C·D^m·R^(n·ln D) km, as [C, m, n]. Default Singer et al.
    /// (2020) Table 3: [0.022, 1.96, −0.14], a lunar fit good to about ±50 %.
    #[serde(default = "d_secondary_fit")]
    pub secondary_size_fit: [f64; 3],
    /// Local mixing ratio μ = coefficient · (range / range_unit_m)^exponent.
    #[serde(default = "d_mix_coef")]
    pub mixing_coefficient: f64,
    #[serde(default = "d_mix_exp")]
    pub mixing_exponent: f64,
    #[serde(default = "d_mix_unit")]
    pub mixing_range_unit_m: f64,
    /// Above this μ, use μ' = slope·μ + intercept (Petro & Pieters 2006).
    #[serde(default = "d_mix_cap")]
    pub mixing_cap: [f64; 3],
    /// A deposit (disturbed thickness) at least this thick renews all the
    /// surface it reaches; thinner deposits renew a proportional fraction.
    #[serde(default = "d_reset")]
    pub reset_thickness_m: f64,
}

impl Default for EjectaParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VolcanismParams {
    /// `auto` (on for inactive bodies), `on` or `off`.
    #[serde(default = "d_auto")]
    pub mode: String,
    /// Total erupted volume as a global equivalent layer (m).
    #[serde(default = "d_vol")]
    pub volume_gel_m: f64,
    #[serde(default = "d_v_start")]
    pub start_age_s: f64,
    #[serde(default = "d_v_end")]
    pub end_age_s: f64,
    /// Relative eruption rate against age: `[[age_s, rate], ...]`, linearly
    /// interpolated, zero outside start..end.
    #[serde(default = "d_rate")]
    pub rate_table: Vec<[f64; 2]>,
    #[serde(default = "d_episodes")]
    pub episodes: u32,
    /// Where eruptions happen. `cells` (default): each vent is drawn over
    /// all cells ∝ (magma level − ground) × area, so any low below the
    /// hydrostatic level can erupt, however small. `dikes`: the episode is
    /// split into batches of `flow_unit_volume_m3`, each rising in its own
    /// dike (see [`dike`]). A dike's source is drawn ∝ the head averaged
    /// over `dike_length_m` (magma level and ground both averaged) × area
    /// × the enriched-terrane factor; it erupts within half a dike length of
    /// the source, at a cell drawn ∝ local head × area. A dike with no
    /// positive head within reach stalls, and its batch goes to another.
    #[serde(default = "d_vent_model")]
    pub vent_model: String,
    /// Horizontal extent of a feeder dike (m). Lunar dikes carrying
    /// 10²–10³ km³ batches are 60–100 km across, horizontally and
    /// vertically (Wilson & Head 2017, as summarised by Head et al. 2023).
    /// Default 80 km. On other bodies it scales with the source depth and
    /// batch volume; that scaling is not modelled.
    #[serde(default = "d_dike_length")]
    pub dike_length_m: f64,
    /// How the magma's density is found. `fixed` (default): each lava's
    /// `magma_density_kg_m3`, the same at every depth. `melt`: computed
    /// from the lava material's oxide chemistry at `magma_temperature_k` and
    /// the pressure along the column ([`crate::material::melt`]), with the
    /// mantle around the source compressed too (Murnaghan equation of state,
    /// `mantle_bulk_modulus_pa`, `mantle_bulk_modulus_derivative`). Lava
    /// emplaced at the surface then loads the ground with its material's
    /// bulk density.
    #[serde(default = "d_density_model")]
    pub magma_density_model: String,
    /// Melt temperature for `melt` (K), taken as constant up the column.
    /// Default 1573 K (1300 °C) is an assumption: it lies between the 1-atm
    /// olivine-in temperature of mare basalt 15555 (1283 °C; Kesson 1975,
    /// Lunar Sample Compendium) and the 1430–1525 °C at which picritic glass
    /// melts are multiply saturated at their sources (Wagner & Grove 1997,
    /// GCA 61, Table 6). Density changes by about 1 % (≈ 30 kg/m³) per
    /// 100 K.
    #[serde(default = "d_magma_t")]
    pub magma_temperature_k: f64,
    /// Isothermal bulk modulus of the mantle at zero pressure (Pa), for
    /// `melt`. Default 126.3 GPa, San Carlos olivine (Fo90; Abramson et al.
    /// 1997, JGR 102, 12253).
    #[serde(default = "d_mantle_k")]
    pub mantle_bulk_modulus_pa: f64,
    /// Its pressure derivative K′. Default 4.28 (Abramson et al. 1997).
    #[serde(default = "d_mantle_kp")]
    pub mantle_bulk_modulus_derivative: f64,
    /// Pressure in the source region in excess of lithostatic (Pa), added
    /// to the magma level as P / (ρ_magma·g). Wilson & Head (2017) find
    /// that lunar melts needed at least 20–30 MPa to erupt through the
    /// crust. Default 0: the hydrostatic level alone. Each 10 MPa raises
    /// the level by ~2 km on the Moon.
    #[serde(default)]
    pub source_overpressure_pa: f64,
    /// How lava spreads: `lakes` (default) or `flows`. `flows` splits each episode into flow
    /// units of `flow_unit_volume_m3`, each from its own vent, spreading as
    /// sheets up to `flow_thickness_m` thick and ponding only where enclosed
    /// (see [`lava::flow`]); `lakes` splits it between `vents_per_episode`
    /// vents that each fill the topography as level lakes ([`lava::pour`]).
    #[serde(default = "d_emplacement")]
    pub emplacement: String,
    /// Volume of one flow unit. Lunar eruptions: "a few hundred km³" per
    /// dike, tens to > 750 km³ (Wilson & Head 2017); mapped flow units
    /// 30–7700 km³, mean 590–940 km³ (Hiesinger et al. 2002, as cited by
    /// Hiesinger & Head 2006). Default 600 km³.
    #[serde(default = "d_unit_volume")]
    pub flow_unit_volume_m3: f64,
    /// Thickness of a flow sheet. Imbrium flow fronts 10–63 m, mean ~35 m
    /// (Gifford & El-Baz 1978, as cited by Hiesinger & Head 2006); flow units
    /// 30–60 m. Default 35 m.
    #[serde(default = "d_flow_thickness")]
    pub flow_thickness_m: f64,
    /// How much more often a vent opens over the enriched (KREEP-like)
    /// terrane than elsewhere at the same magma head: a vent's weight is
    /// head × area × (1 + (k − 1)·terrane). On the Moon, heat-producing
    /// elements concentrated in the Procellarum KREEP Terrane are one
    /// proposed reason for nearside mare volcanism (Wieczorek & Phillips
    /// 2000; Laneuville et al. 2013); no published law gives the contrast,
    /// so it is an input. Default 1 (no effect).
    #[serde(default = "one")]
    pub enriched_productivity: f64,
    /// Vents an episode's volume is split between (`lakes` only).
    #[serde(default = "d_vents")]
    pub vents_per_episode: u32,
    /// Most vents an episode may open, counting those that take over volume
    /// a head-limited vent could not place.
    #[serde(default = "d_vent_attempts")]
    pub max_vent_attempts: u32,
    #[serde(default = "d_spills")]
    pub max_spills: u32,
    /// Depth of the magma source below the datum at the start and end of
    /// volcanism (m), linear in between. The most sensitive volcanism
    /// parameter: published bounds are ~60 km (neutral buoyancy at the
    /// Moho, Head & Wilson 1992) to ~118 km (hydrostatic limit, Wieczorek
    /// et al. 2001).
    #[serde(default = "d_src_start")]
    pub source_depth_start_m: f64,
    #[serde(default = "d_src_end")]
    pub source_depth_end_m: f64,
    /// Lava materials, each with its magma density (kg/m³) and share of the volume.
    #[serde(default = "d_lavas")]
    pub lavas: Vec<Lava>,
}

/// The elastic lithosphere that holds up loads emplaced during the run
/// (lava). Thin-plate flexure; see [`crate::processes::flexure`].
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LithosphereParams {
    /// `on` or `off`. Off: lava is taken as locally compensated (Airy) and
    /// the ground is not lowered.
    #[serde(default = "d_flex_mode")]
    pub lava_flexure: String,
    /// Elastic thickness against age, `[[age_s, Te_m], ...]`, linear in
    /// between, constant beyond the ends. The lunar default is built from
    /// published ranges, which vary by basin; the ages joining them are
    /// assumptions:
    /// - Nectarian and pre-Nectarian loads: 20–60 km (Sugano & Heki 2004);
    /// - mare loading at 3.6–3.8 Ga: ≲25 km (Grimaldi) to >75 km, Imbrium
    ///   50–75 km (Solomon & Head 1980);
    /// - mascon support: 20 (Orientale) to 50 km (Imbrium, Serenitatis)
    ///   (Arkani-Hamed 1998);
    /// - ~100 km for the youngest mare units (Solomon & Head 1980).
    ///
    /// Default: 30 km at 3.9 Ga, 50 km at 3.7 Ga, 100 km at 1.2 Ga.
    #[serde(default = "d_te_table")]
    pub elastic_thickness_table: Vec<[f64; 2]>,
    /// How the magma level sees lava in place when `lava_flexure` is on:
    /// - `column` (default): the real column. Where the plate holds part of
    ///   the lava up, the pressure at the source, and so the level, is
    ///   higher (by ρ_lava·t − ρ_mantle·w), which favours earlier maria.
    ///   Right for a source within the lithosphere.
    /// - `compensated`: the level the column would have if the lava were
    ///   locally compensated (no rise under supported lava). Closer to a
    ///   source in the fluid mantle below the plate.
    ///
    /// Which applies is not established; the result depends on it (see the
    /// milestone notes).
    #[serde(default = "d_level_mode")]
    pub magma_level_under_load: String,
    #[serde(default = "d_youngs")]
    pub youngs_modulus_pa: f64,
    #[serde(default = "d_poisson")]
    pub poisson_ratio: f64,
}

impl Default for LithosphereParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

impl LithosphereParams {
    /// Elastic thickness (m) at `age_s`.
    pub fn elastic_thickness(&self, age_s: f64) -> f64 {
        let t = &self.elastic_thickness_table;
        // Rows sorted by age, oldest first, at construction.
        if age_s >= t[0][0] {
            return t[0][1];
        }
        for w in t.windows(2) {
            let (a, b) = (w[0], w[1]);
            if age_s >= b[0] {
                let f = (a[0] - age_s) / (a[0] - b[0]);
                return a[1] + f * (b[1] - a[1]);
            }
        }
        t[t.len() - 1][1]
    }
}

fn d_flex_mode() -> String {
    "on".into()
}
fn d_level_mode() -> String {
    "column".into()
}
fn d_te_table() -> Vec<[f64; 2]> {
    vec![
        [3.9 * GYR, 30.0e3],
        [3.7 * GYR, 50.0e3],
        [1.2 * GYR, 100.0e3],
    ]
}
/// The isostasy stage's defaults.
fn d_youngs() -> f64 {
    7.0e10
}
fn d_poisson() -> f64 {
    0.25
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Lava {
    pub material: String,
    pub magma_density_kg_m3: f64,
    pub share: f64,
}

impl Default for VolcanismParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

/// Sideways transport of the surface layer by craters smaller than the grid
/// ([`lateral`]).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LateralMixingParams {
    /// Off: compositions move only with resolved craters.
    #[serde(default = "d_true")]
    pub enabled: bool,
    /// Mixing is applied in epochs: boundaries at this many per decade of
    /// the cumulative crater density N(≥1 km), plus one before every
    /// eruption so that lava receives only the mixing after it. Within an
    /// epoch the mixing is exact for the linear model; the count only sets
    /// how finely it interleaves with resolved craters.
    #[serde(default = "d_epochs_per_decade")]
    pub epochs_per_decade: f64,
}

impl Default for LateralMixingParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

fn d_true() -> bool {
    true
}
fn d_epochs_per_decade() -> f64 {
    3.0
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    #[serde(default)]
    pub craters: CraterParams,
    /// Peak-ring and multi-ring basins: transitions, rings, depth.
    #[serde(default)]
    pub basins: BasinParams,
    #[serde(default)]
    pub ejecta: EjectaParams,
    #[serde(default)]
    pub volcanism: VolcanismParams,
    #[serde(default)]
    pub lithosphere: LithosphereParams,
    /// Viscous relaxation of basins by lower-crustal flow (off by default).
    #[serde(default)]
    pub relaxation: RelaxationParams,
    /// Crust flowing back over basin centres during collapse, in hot targets.
    #[serde(default)]
    pub crust_inflow: InflowParams,
    /// Depth of the surface layer the composition field describes (m).
    #[serde(default = "d_layer")]
    pub surface_layer_m: f64,
    #[serde(default)]
    pub lateral_mixing: LateralMixingParams,
    /// Material excavated from below the crust.
    #[serde(default = "d_mantle")]
    pub mantle_material: String,
    #[serde(default = "d_slots")]
    pub slots: usize,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_one() -> f64 {
    1.0
}
fn d_max_age() -> f64 {
    4.2 * GYR
}
fn d_min_cells() -> f64 {
    3.0
}
fn d_max_frac() -> f64 {
    1.5
}
fn d_bins() -> u32 {
    4
}
fn d_floor() -> f64 {
    0.4
}
fn d_peak() -> f64 {
    0.1
}
fn d_auto_ret() -> f64 {
    0.1 * GYR
}
fn d_extent() -> f64 {
    4.0
}
fn d_continuous() -> f64 {
    2.0
}
fn d_ray_extent() -> f64 {
    100.0
}
fn d_clump_angle() -> f64 {
    0.058
}
fn d_clump_range() -> f64 {
    2.0
}
fn d_ray_contrast() -> f64 {
    1.0
}
fn d_ray_count() -> f64 {
    10.0
}
fn d_clump_contrast() -> f64 {
    0.5
}
fn d_ray_modes() -> u32 {
    48
}
fn d_ray_min_renewal() -> f64 {
    0.05
}
fn d_secondary_depth() -> f64 {
    0.11
}
fn d_secondary_fit() -> [f64; 3] {
    [0.022, 1.96, -0.14]
}
fn d_mix_coef() -> f64 {
    0.0183
}
fn d_mix_exp() -> f64 {
    0.87
}
fn d_mix_unit() -> f64 {
    1000.0
}
fn d_mix_cap() -> [f64; 3] {
    [5.0, 0.5, 2.5]
}
fn d_reset() -> f64 {
    0.1
}
fn d_auto() -> String {
    "auto".into()
}
/// 10⁷ km³ on the Moon (Head & Wilson 1992; an upper limit per Wieczorek
/// et al. 2006, estimates run 2·10⁶–1.8·10⁷ km³) as a global layer.
fn d_vol() -> f64 {
    263.6
}
fn d_v_start() -> f64 {
    3.9 * GYR
}
fn d_v_end() -> f64 {
    1.2 * GYR
}
fn d_rate() -> Vec<[f64; 2]> {
    vec![[3.9 * GYR, 1.0], [3.2 * GYR, 1.0], [1.2 * GYR, 0.05]]
}
fn d_episodes() -> u32 {
    40
}
fn one() -> f64 {
    1.0
}
/// Dike batches between refreshes of the source weights (prototype).
const DIKE_REFRESH: u32 = 16;

fn d_density_model() -> String {
    "fixed".into()
}
fn d_magma_t() -> f64 {
    1573.15
}
fn d_mantle_k() -> f64 {
    126.3e9
}
fn d_mantle_kp() -> f64 {
    4.28
}
fn d_vent_model() -> String {
    "cells".into()
}
fn d_dike_length() -> f64 {
    80.0e3
}
fn d_emplacement() -> String {
    "lakes".into()
}
fn d_unit_volume() -> f64 {
    600.0e9
}
fn d_flow_thickness() -> f64 {
    35.0
}
fn d_vents() -> u32 {
    3
}
fn d_vent_attempts() -> u32 {
    24
}
fn d_spills() -> u32 {
    16
}
fn d_src_start() -> f64 {
    100_000.0
}
fn d_src_end() -> f64 {
    100_000.0
}
fn d_lavas() -> Vec<Lava> {
    vec![
        Lava {
            material: "mare_basalt_low_ti".into(),
            magma_density_kg_m3: 3000.0,
            share: 0.7,
        },
        Lava {
            material: "mare_basalt_high_ti".into(),
            magma_density_kg_m3: 3100.0,
            share: 0.3,
        },
    ]
}
fn d_layer() -> f64 {
    1.0
}
fn d_mantle() -> String {
    "peridotite".into()
}
fn d_slots() -> usize {
    12
}

pub struct SurfaceHistory {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let mut p: Params = parse_params(TYPE_NAME, v)?;
    p.lithosphere
        .elastic_thickness_table
        .sort_by(|a, b| b[0].total_cmp(&a[0]));
    let bad = |m: String| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    let (c, e, v) = (&p.craters, &p.ejecta, &p.volcanism);
    for (name, x) in [
        ("craters.flux_scale", c.flux_scale),
        ("craters.max_crater_age_s", c.max_crater_age_s),
        ("craters.min_diameter_cells", c.min_diameter_cells),
        (
            "craters.max_diameter_radius_fraction",
            c.max_diameter_radius_fraction,
        ),
        ("craters.auto_retention_age_s", c.auto_retention_age_s),
        ("ejecta.extent − 1", e.extent - 1.0),
        ("ejecta.continuous_radii − 1", e.continuous_radii - 1.0),
        ("ejecta.ray_clump_angle_rad", e.ray_clump_angle_rad),
        ("ejecta.ray_count", e.ray_count),
        ("ejecta.ray_clump_range_ratio", e.ray_clump_range_ratio),
        ("ejecta.mixing_range_unit_m", e.mixing_range_unit_m),
        ("ejecta.secondary_depth_ratio", e.secondary_depth_ratio),
        ("ejecta.secondary_size_fit[0]", e.secondary_size_fit[0]),
        ("ejecta.reset_thickness_m", e.reset_thickness_m),
        ("surface_layer_m", p.surface_layer_m),
        (
            "lateral_mixing.epochs_per_decade",
            p.lateral_mixing.epochs_per_decade,
        ),
        (
            "volcanism.start_age_s − end_age_s",
            v.start_age_s - v.end_age_s,
        ),
        ("volcanism.source_depth_start_m", v.source_depth_start_m),
        ("volcanism.source_depth_end_m", v.source_depth_end_m),
    ] {
        if !(x.is_finite() && x > 0.0) {
            return bad(format!("{name} must be positive, got {x}"));
        }
    }
    for (name, x) in [
        ("craters.min_diameter_m", c.min_diameter_m),
        ("ejecta.bulking", e.bulking),
        ("ejecta.mixing_coefficient", e.mixing_coefficient),
        ("ejecta.mixing_exponent", e.mixing_exponent),
        ("ejecta.ray_contrast", e.ray_contrast),
        ("ejecta.ray_clump_contrast", e.ray_clump_contrast),
        ("volcanism.volume_gel_m", v.volume_gel_m),
        ("volcanism.end_age_s", v.end_age_s),
    ] {
        if !(x.is_finite() && x >= 0.0) {
            return bad(format!("{name} must be ≥ 0, got {x}"));
        }
    }
    for (name, x) in [
        ("craters.floor_fraction", c.floor_fraction),
        ("craters.central_peak_fraction", c.central_peak_fraction),
        ("ejecta.ray_min_renewal", e.ray_min_renewal),
    ] {
        if !(0.0..1.0).contains(&x) {
            return bad(format!("{name} must be within [0, 1), got {x}"));
        }
    }
    let l = &p.lithosphere;
    if !["on", "off"].contains(&l.lava_flexure.as_str()) {
        return bad(format!(
            "lithosphere.lava_flexure must be on or off, got '{}'",
            l.lava_flexure
        ));
    }
    if !["column", "compensated"].contains(&l.magma_level_under_load.as_str()) {
        return bad(format!(
            "lithosphere.magma_level_under_load must be column or compensated, got '{}'",
            l.magma_level_under_load
        ));
    }
    if l.elastic_thickness_table.is_empty()
        || l.elastic_thickness_table
            .iter()
            .any(|r| !(r[0].is_finite() && r[1].is_finite() && r[1] >= 0.0))
    {
        return bad("lithosphere.elastic_thickness_table needs [age_s, Te_m ≥ 0] pairs".into());
    }
    if l.youngs_modulus_pa.is_nan()
        || l.youngs_modulus_pa <= 0.0
        || !(0.0..0.5).contains(&l.poisson_ratio)
    {
        return bad(
            "lithosphere.youngs_modulus_pa must be positive and poisson_ratio within [0, 0.5)"
                .into(),
        );
    }
    if let Err(m) = p.basins.validate() {
        return bad(m);
    }
    if let Err(m) = p.relaxation.validate() {
        return bad(m);
    }
    if let Err(m) = p.crust_inflow.validate() {
        return bad(m);
    }
    if e.bulking > 1.0 {
        return bad("ejecta.bulking must be ≤ 1".into());
    }
    if e.ray_extent < e.continuous_radii {
        return bad("ejecta.ray_extent must be ≥ continuous_radii".into());
    }
    if !(1..=16).contains(&c.bins_per_octave) {
        return bad("craters.bins_per_octave must be 1–16".into());
    }
    if let Some(r) = c.retention_age_s {
        if !(r.is_finite() && r > 0.0) {
            return bad("craters.retention_age_s must be positive".into());
        }
    }
    if !["auto", "on", "off"].contains(&v.mode.as_str()) {
        return bad(format!(
            "volcanism.mode must be auto, on or off, got '{}'",
            v.mode
        ));
    }
    if !["flows", "lakes"].contains(&v.emplacement.as_str()) {
        return bad(format!(
            "volcanism.emplacement must be flows or lakes, got '{}'",
            v.emplacement
        ));
    }
    if !["fixed", "melt"].contains(&v.magma_density_model.as_str()) {
        return bad(format!(
            "volcanism.magma_density_model must be fixed or melt, got '{}'",
            v.magma_density_model
        ));
    }
    let positive = |x: f64| x.is_finite() && x > 0.0;
    if !positive(v.magma_temperature_k)
        || !positive(v.mantle_bulk_modulus_pa)
        || !(v.mantle_bulk_modulus_derivative.is_finite()
            && v.mantle_bulk_modulus_derivative >= 0.0)
    {
        return bad(
            "volcanism: magma_temperature_k and mantle_bulk_modulus_pa must be positive, K′ ≥ 0"
                .into(),
        );
    }
    if !["cells", "dikes"].contains(&v.vent_model.as_str()) {
        return bad(format!(
            "volcanism.vent_model must be cells or dikes, got '{}'",
            v.vent_model
        ));
    }
    if v.dike_length_m.is_nan()
        || v.dike_length_m <= 0.0
        || v.source_overpressure_pa.is_nan()
        || v.source_overpressure_pa < 0.0
    {
        return bad(
            "volcanism.dike_length_m must be positive and source_overpressure_pa ≥ 0".into(),
        );
    }
    if v.enriched_productivity.is_nan() || v.enriched_productivity < 0.0 {
        return bad("volcanism.enriched_productivity must be ≥ 0".into());
    }
    if v.flow_unit_volume_m3.is_nan()
        || v.flow_unit_volume_m3 <= 0.0
        || v.flow_thickness_m.is_nan()
        || v.flow_thickness_m <= 0.0
    {
        return bad("volcanism.flow_unit_volume_m3 and flow_thickness_m must be positive".into());
    }
    if v.episodes == 0 || v.vents_per_episode == 0 || v.max_vent_attempts < v.vents_per_episode {
        return bad("volcanism.episodes and vents_per_episode must be ≥ 1, and max_vent_attempts ≥ vents_per_episode".into());
    }
    if v.lavas.is_empty()
        || v.lavas
            .iter()
            .any(|l| !(l.share > 0.0 && l.magma_density_kg_m3 > 0.0))
    {
        return bad(
            "volcanism.lavas needs at least one lava, each with share > 0 and a magma density"
                .into(),
        );
    }
    if v.rate_table
        .iter()
        .any(|r| !(r[0].is_finite() && r[1].is_finite() && r[1] >= 0.0))
        || v.rate_table.is_empty()
    {
        return bad("volcanism.rate_table needs [age_s, rate ≥ 0] pairs".into());
    }
    if !(1..=64).contains(&p.slots) {
        return bad("slots must be 1–64".into());
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(SurfaceHistory { p, names }))
}

/// A sparse mixture of legend components.
/// A sparse mixture of legend components: (id, amount) sorted by id. A
/// small sorted vector, since cells hold a handful of components.
#[derive(Debug, Clone, Default, PartialEq)]
struct Mix(Vec<(u16, f64)>);

impl Mix {
    fn new() -> Self {
        Mix(Vec::new())
    }

    fn single(id: u16) -> Self {
        Mix(vec![(id, 1.0)])
    }

    fn from_parts(parts: impl IntoIterator<Item = (u16, f64)>) -> Self {
        let mut m = Mix::new();
        for (id, f) in parts {
            m.add_one(id, f);
        }
        m
    }

    fn add_one(&mut self, id: u16, f: f64) {
        match self.0.binary_search_by_key(&id, |e| e.0) {
            Ok(i) => self.0[i].1 += f,
            Err(i) => self.0.insert(i, (id, f)),
        }
    }

    fn iter(&self) -> impl Iterator<Item = (u16, f64)> + '_ {
        self.0.iter().copied()
    }

    fn total(&self) -> f64 {
        self.0.iter().map(|e| e.1).sum()
    }

    fn scale(&mut self, k: f64) {
        self.0.iter_mut().for_each(|e| e.1 *= k);
    }

    fn retain_above(&mut self, min: f64) {
        self.0.retain(|e| e.1 > min);
    }
}

/// `into += weight × from`, in place (components new to `into` are inserted;
/// lists are short, so this allocates only when `into` grows).
fn mix_add(into: &mut Mix, from: &Mix, weight: f64) {
    for &(id, f) in &from.0 {
        into.add_one(id, f * weight);
    }
}

/// Exposure-age bins per decade of age.
const EXPOSURE_BINS_PER_DECADE: u32 = 4;

/// Logarithmic age bins for the `surface_exposure_ages` field: [0, 1 Myr), then
/// `per_decade` bins per decade up to the body's age, the last one open.
pub struct ExposureBins {
    /// Upper edges (s); the last bin has no upper edge.
    edges: Vec<f64>,
}

impl ExposureBins {
    pub fn new(per_decade: u32, body_age_s: f64) -> Self {
        let myr = 1.0e6 * crate::config::YEAR_S;
        let mut edges = vec![myr];
        let mut k = 1;
        loop {
            let e = myr * det::pow(10.0, k as f64 / per_decade as f64);
            if e >= body_age_s {
                break;
            }
            edges.push(e);
            k += 1;
        }
        ExposureBins { edges }
    }

    pub fn index(&self, age_s: f64) -> u16 {
        self.edges
            .iter()
            .position(|&e| age_s < e)
            .unwrap_or(self.edges.len()) as u16
    }

    fn single(&self, age_s: f64) -> Mix {
        Mix::single(self.index(age_s))
    }

    pub fn legend(&self) -> Vec<String> {
        let mut out = Vec::with_capacity(self.edges.len() + 1);
        let mut lo = 0.0;
        for &e in &self.edges {
            out.push(format!("{lo:e}..{e:e}"));
            lo = e;
        }
        out.push(format!("{lo:e}..inf"));
        out
    }

    fn field(&self, cells: &[Mix]) -> Result<CompositionField, ProcessError> {
        let legend = self.legend();
        let mut f = CompositionField::new(cells.len(), legend.len(), legend);
        for (c, m) in cells.iter().enumerate() {
            let parts: Vec<(u16, f64)> = m.iter().filter(|(_, v)| *v > 0.0).collect();
            f.set_cell(c, &parts)
                .map_err(|e| ProcessError::Failed(format!("{TYPE_NAME}: exposure ages: {e}")))?;
        }
        Ok(f)
    }
}

/// Parse an exposure-age bin label `lo..hi` (seconds; `hi` may be `inf`).
pub fn parse_exposure_bin(label: &str) -> Option<(f64, f64)> {
    let (a, b) = label.split_once("..")?;
    let lo: f64 = a.parse().ok()?;
    let hi: f64 = if b == "inf" {
        f64::INFINITY
    } else {
        b.parse().ok()?
    };
    (lo >= 0.0 && hi > lo).then_some((lo, hi))
}

/// Renew a fraction `phi` of a cell's surface: its exposure distribution
/// moves that fraction into the new event's bin.
fn renew(m: &mut Mix, fresh: &Mix, phi: f64) {
    blend(m, fresh, phi.clamp(0.0, 1.0));
    m.retain_above(1e-12);
}

/// Replace a fraction `phi` of `m` with `with`, in place.
fn blend(m: &mut Mix, with: &Mix, phi: f64) {
    m.scale(1.0 - phi);
    mix_add(m, with, phi);
}

fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    Some(v[v.len() / 2])
}

/// Relative eruption rate at age `t` from a table sorted by any order.
fn rate_at(table: &[[f64; 2]], t: f64) -> f64 {
    let mut pts: Vec<[f64; 2]> = table.to_vec();
    pts.sort_by(|a, b| a[0].total_cmp(&b[0]));
    if t <= pts[0][0] {
        return pts[0][1];
    }
    for w in pts.windows(2) {
        if t <= w[1][0] {
            let f = (t - w[0][0]) / (w[1][0] - w[0][0]);
            return w[0][1] + f * (w[1][1] - w[0][1]);
        }
    }
    pts[pts.len() - 1][1]
}

enum Event {
    Impact(Crater),
    Eruption {
        index: u32,
        age_s: f64,
        volume_m3: f64,
    },
    /// Sub-grid lateral mixing over the epoch from `from_s` to `age_s`.
    Mixing {
        age_s: f64,
        from_s: f64,
    },
}

impl Event {
    fn age(&self) -> f64 {
        match self {
            Event::Impact(c) => c.age_s,
            Event::Eruption { age_s, .. } => *age_s,
            Event::Mixing { age_s, .. } => *age_s,
        }
    }
}

impl SurfaceHistory {
    fn smallest_diameter(&self, ctx: &ProcessContext) -> f64 {
        let n = ctx.grid.cell_count() as f64;
        let spacing = ctx.radius_m() * (4.0 * crate::math::PI / n).sqrt();
        (self.p.craters.min_diameter_cells * spacing).max(self.p.craters.min_diameter_m)
    }
}

impl Process for SurfaceHistory {
    fn type_name(&self) -> &'static str {
        TYPE_NAME
    }
    fn version(&self) -> u32 {
        1
    }
    fn params_json(&self) -> serde_json::Value {
        serde_json::to_value(&self.p).expect("json")
    }
    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        // Craters move material; only lava adds it, and its load lowers the ground.
        vec![ConservationLaw::ScalarBalance {
            input: self.names.get("elevation_dry").into(),
            terms: vec![
                (self.names.get("elevation_resurfaced").into(), 1.0),
                (self.names.get("lava_thickness").into(), -1.0),
                (self.names.get("lava_load_subsidence").into(), 1.0),
                (self.names.get("basin_relaxation_uplift").into(), -1.0),
            ],
            rel_tolerance: 1e-9,
        }]
    }
    fn inputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::scalar(n("elevation_dry"), Unit::meter(), ""),
            FieldSpec::scalar(n("surface_age"), Unit::second(), ""),
            FieldSpec::new(
                n("bedrock_material"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                n("bedrock_minerals"),
                FieldKind::Composition,
                Unit::mass_fraction(),
                "",
            ),
            FieldSpec::scalar(n("crust_thickness"), Unit::meter(), ""),
            FieldSpec::scalar(n("crust_density"), Unit::density(), ""),
            FieldSpec::new(
                n("substrate_density"),
                FieldKind::Global,
                Unit::density(),
                "",
            ),
            FieldSpec::new(
                n("tectonic_regime"),
                FieldKind::Global,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                n("liquid_water"),
                FieldKind::Global,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::scalar(n("enriched_terrane"), Unit::dimensionless(), ""),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::scalar(
                n("elevation_resurfaced"),
                Unit::meter(),
                "Dry solid-surface elevation after impacts and lava",
            ),
            FieldSpec::scalar(
                n("lava_thickness"),
                Unit::meter(),
                "Flood lava added at each cell (cumulative; later craters may have moved it)",
            ),
            FieldSpec::scalar(
                n("lava_load_subsidence"),
                Unit::meter(),
                "Downward flexure of the lithosphere under the lava load (negative on the flexural bulge)",
            ),
            FieldSpec::scalar(
                n("basin_relaxation_uplift"),
                Unit::meter(),
                "Surface rise from viscous relaxation of basins (negative where the surrounding crust thinned); zero unless relaxation is on",
            ),
            FieldSpec::scalar(
                n("crust_thickness_resurfaced"),
                Unit::meter(),
                "Column above the Moho after impacts and lava: crust thinned by excavation, thickened by ejecta and lava",
            ),
            FieldSpec::new(
                n("surface_material"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Bedrock under the regolith, after lava",
            ),
            FieldSpec::new(
                n("surface_minerals"),
                FieldKind::Composition,
                Unit::mass_fraction(),
                "Minerals of the surface layer, with ejecta mixing",
            ),
            FieldSpec::scalar(
                n("surface_age_resurfaced"),
                Unit::second(),
                "Time since lava or a crater floor last renewed the surface",
            ),
            FieldSpec::new(
                n("surface_exposure_ages"),
                FieldKind::Composition,
                Unit::dimensionless(),
                "Area fraction of each cell by time since its surface layer was last made fresh; legend entries are 'lo..hi' in seconds",
            ),
            FieldSpec::scalar(
                n("unresolved_ejecta_thickness"),
                Unit::meter(),
                "Cumulative ejecta of craters too small for the grid (upper bound on regolith/megaregolith; ignores reworking)",
            ),
            FieldSpec::new(
                n("craters"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Catalogue of applied craters",
            ),
            FieldSpec::new(
                n("eruptions"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Catalogue of lava eruptions",
            ),
            FieldSpec::new(
                n("surface_history_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Population, volcanism and mixing diagnostics",
            ),
        ]
    }

    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let p = &self.p;
        let (cp, ep, vp) = (&p.craters, &p.ejecta, &p.volcanism);
        let nm = |c: &str| self.names.get(c);
        let fail = |m: String| ProcessError::Failed(format!("{TYPE_NAME}: {m}"));
        let g = ctx.grid;
        let n = g.cell_count();
        let areas = g.areas();
        let pos = g.positions();
        let r = ctx.radius_m();
        let r2 = r * r;
        let areas_m2: Vec<f64> = areas.iter().map(|a| a * r2).collect();
        let mut elev = inputs.scalar(nm("elevation_dry"))?.to_vec();
        let surface_age = inputs.scalar(nm("surface_age"))?;
        let bedrock = inputs.categorical(nm("bedrock_material"))?;
        let minerals_in = inputs.composition(nm("bedrock_minerals"))?;
        let crust_h = inputs.scalar(nm("crust_thickness"))?;
        let crust_rho = inputs.scalar(nm("crust_density"))?;
        let mantle_rho = inputs.number(nm("substrate_density"))?;
        let regime = inputs.text(nm("tectonic_regime"))?;
        let liquid = inputs.number(nm("liquid_water"))? > 0.5;
        let terrane = inputs.scalar(nm("enriched_terrane"))?;

        let retention = cp
            .retention_age_s
            .or_else(|| (regime == "mobile_lid" && liquid).then_some(cp.auto_retention_age_s));
        let t_gen = ctx
            .planet
            .body
            .age_s
            .min(cp.max_crater_age_s)
            .min(retention.unwrap_or(f64::INFINITY));
        let d_min = self.smallest_diameter(ctx);
        let volcanism = match vp.mode.as_str() {
            "on" => true,
            "off" => false,
            _ => regime == "inactive",
        } && vp.volume_gel_m > 0.0;

        // Legend: bedrock minerals plus mantle and lava materials.
        let material_of = |id: &str| {
            ctx.materials
                .material(id)
                .ok_or_else(|| fail(format!("unknown material '{id}'")))
        };
        let mantle = material_of(&p.mantle_material)?;
        let lava_mats: Vec<_> = vp
            .lavas
            .iter()
            .map(|l| material_of(&l.material))
            .collect::<Result<_, _>>()?;
        // Compressible columns for `magma_density_model = "melt"`: the
        // mantle (Murnaghan) and each lava's melt, tabulated to beyond the
        // deepest source.
        let melt_columns = (volcanism && vp.magma_density_model == "melt").then(|| {
            let g0 = ctx.planet.surface_gravity_m_s2();
            let deepest = vp.source_depth_start_m.max(vp.source_depth_end_m);
            let p_max = 1.5 * g0 * 3500.0 * (deepest + 50.0e3);
            let (k0, kp) = (vp.mantle_bulk_modulus_pa, vp.mantle_bulk_modulus_derivative);
            let mantle_column = lava::RiseTable::new(
                |p| mantle_rho * crate::math::det::pow(1.0 + kp * p / k0, 1.0 / kp.max(1e-9)),
                g0,
                p_max,
                400,
            );
            let mut report = Vec::new();
            let magma: Vec<lava::RiseTable> = lava_mats
                .iter()
                .map(|m| {
                    let ox = crate::material::melt::oxides_from_elements(
                        ctx.materials,
                        &m.element_mass_fractions,
                        0.0,
                    );
                    let eos = crate::material::melt::MeltEos::new(ctx.materials, &ox);
                    let t = vp.magma_temperature_k;
                    // An upper bound: a column of mantle from the surface,
                    // with no lighter crust on top.
                    let p_src = mantle_column.pressure(deepest);
                    report.push(serde_json::json!({
                        "material": m.def.id,
                        "density_1bar_kg_m3": eos.density_kg_m3(t, 1.0e5),
                        "density_at_source_pressure_bound_kg_m3": eos.density_kg_m3(t, p_src),
                        "source_pressure_bound_pa": p_src,
                        "bulk_modulus_1bar_pa": eos.bulk_modulus_pa(t),
                    }));
                    lava::RiseTable::new(
                        |p| eos.density_kg_m3(vp.magma_temperature_k, p),
                        g0,
                        p_max,
                        400,
                    )
                })
                .collect();
            let loads: Vec<f64> = lava_mats.iter().map(|m| m.bulk_density_kg_m3).collect();
            (mantle_column, magma, loads, report)
        });
        let mut legend: Vec<String> = minerals_in.legend.clone();
        for m in std::iter::once(mantle).chain(lava_mats.iter().copied()) {
            for k in m.def.minerals.keys() {
                if !legend.contains(k) {
                    legend.push(k.clone());
                }
            }
        }
        let id_of = |k: &str| legend.iter().position(|l| l == k).expect("legend") as u16;
        let material_mix = |m: &crate::material::Material| -> Mix {
            Mix::from_parts(m.def.minerals.iter().map(|(k, f)| (id_of(k), *f)))
        };
        let mantle_mix = material_mix(mantle);
        let lava_mixes: Vec<Mix> = lava_mats.iter().map(|m| material_mix(m)).collect();
        let mut labels = bedrock.labels.clone();
        let lava_label: Vec<u32> = vp
            .lavas
            .iter()
            .map(|l| match labels.iter().position(|x| *x == l.material) {
                Some(i) => i as u32,
                None => {
                    labels.push(l.material.clone());
                    (labels.len() - 1) as u32
                }
            })
            .collect();

        // Surface state.
        let mut comp: Vec<Mix> = (0..n)
            .map(|c| Mix::from_parts(minerals_in.cell(c)))
            .collect();
        let mut material = bedrock.values.clone();
        let mut age = surface_age.to_vec();
        let bins = ExposureBins::new(EXPOSURE_BINS_PER_DECADE, ctx.planet.body.age_s);
        let mut exposure: Vec<Mix> = surface_age.iter().map(|&t| bins.single(t)).collect();
        let mut lava = vec![0.0; n];
        // The column above the Moho: original crust (thinned by excavation,
        // thickened by ejecta) and lava still in place.
        let mut crust = crust_h.to_vec();
        let mut lava_col = vec![0.0; n];
        let mut ejecta_lost = NeumaierSum::new();

        // Events: impacts (filtered by the tectonic surface age) and eruptions.
        let generated = population::draw(
            ctx.seed,
            &PopulationSpec {
                body_radius_m: r,
                flux_scale: cp.flux_scale,
                min_diameter_m: d_min,
                max_diameter_m: cp.max_diameter_radius_fraction * r,
                bins_per_octave: cp.bins_per_octave,
                duration_s: t_gen,
            },
        );
        let generated_count = generated.len();
        let mut events: Vec<Event> = generated
            .into_iter()
            .filter(|c| c.age_s < surface_age[g.locate(c.center) as usize])
            .map(Event::Impact)
            .collect();
        if volcanism {
            let total = vp.volume_gel_m * 4.0 * crate::math::PI * r2;
            let k = vp.episodes as usize;
            let dt = (vp.start_age_s - vp.end_age_s) / k as f64;
            let ages: Vec<f64> = (0..k)
                .map(|i| vp.start_age_s - (i as f64 + 0.5) * dt)
                .collect();
            let weights: Vec<f64> = ages.iter().map(|&t| rate_at(&vp.rate_table, t)).collect();
            let wsum: f64 = weights.iter().sum();
            if wsum <= 0.0 {
                return Err(fail("volcanism.rate_table is zero over start..end".into()));
            }
            for (i, (&a, &w)) in ages.iter().zip(&weights).enumerate() {
                if a < ctx.planet.body.age_s {
                    events.push(Event::Eruption {
                        index: i as u32,
                        age_s: a,
                        volume_m3: total * w / wsum,
                    });
                }
            }
        }
        // Sub-grid lateral mixing ([`lateral`]): the craters below `d_min`,
        // shared with `unresolved_ejecta_thickness`.
        let s = (LUNAR_GRAVITY / ctx.planet.surface_gravity_m_s2()).clamp(1e-3, 1e3);
        let small = lateral::small_crater_bins(d_min / 1000.0, s, ep.bulking, 400);
        let lm = &p.lateral_mixing;
        let mix_spacing = r * (4.0 * crate::math::PI / n as f64).sqrt();
        let lateral_mixing = if lm.enabled && cp.flux_scale > 0.0 && t_gen > 0.0 {
            let ln_unit = det::ln(ep.mixing_range_unit_m);
            let kernel = lateral::JumpKernel::new(
                &small,
                &lateral::KernelSpec {
                    extent: ep.extent,
                    distal_extent: ep.ray_extent,
                    layer_m: p.surface_layer_m,
                    range_steps: 64,
                    bins_per_decade: 8.0,
                },
                |range_m| {
                    // As `mix_ratio` for resolved craters.
                    let mu = ep.mixing_coefficient
                        * det::exp(ep.mixing_exponent * (det::ln(range_m.max(1e-12)) - ln_unit));
                    if mu > ep.mixing_cap[0] {
                        ep.mixing_cap[1] * mu + ep.mixing_cap[2]
                    } else {
                        mu
                    }
                },
            );
            (!kernel.jumps.is_empty()).then(|| {
                // Beyond a smoothing length of 2πR the field is uniform.
                let max_len = 2.0 * crate::math::PI * r;
                let table =
                    lateral::LogNodes::new((mix_spacing / 100.0).powi(2), max_len * max_len, 6.0);
                let smooth =
                    lateral::LogNodes::new((mix_spacing / 2.0).powi(2), max_len * max_len, 2.0);
                let cascade = lateral::Cascade::new(g, r, max_len);
                (kernel, table, smooth, cascade)
            })
        } else {
            None
        };
        if lateral_mixing.is_some() {
            // Epoch boundaries: per decade of N1 down to 1 Myr, the present,
            // and every eruption.
            let myr = 1.0e6 * crate::config::YEAR_S;
            let t_gyr = t_gen / GYR;
            let (n_hi, n_lo) = (n1(t_gyr), n1(myr.min(t_gen) / GYR));
            let mut bounds = vec![t_gen, 0.0];
            if myr < t_gen {
                bounds.push(myr);
            }
            let mut k = 1;
            loop {
                let target = n_hi * det::pow(10.0, -(k as f64) / lm.epochs_per_decade);
                if target <= n_lo {
                    break;
                }
                bounds.push(inverse_n1(target, t_gyr) * GYR);
                k += 1;
            }
            for e in &events {
                if let Event::Eruption { age_s, .. } = e
                    && *age_s < t_gen
                {
                    bounds.push(*age_s);
                }
            }
            bounds.sort_by(|a, b| b.total_cmp(a));
            bounds.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * t_gen);
            for w in bounds.windows(2) {
                events.push(Event::Mixing {
                    age_s: w[1],
                    from_s: w[0],
                });
            }
        }
        let mut mixing_epochs = 0usize;
        let comp_species = legend.len();

        events.sort_by(|a, b| {
            b.age().total_cmp(&a.age()).then_with(|| match (a, b) {
                (Event::Impact(x), Event::Impact(y)) => {
                    x.bin.cmp(&y.bin).then(x.index.cmp(&y.index))
                }
                (Event::Eruption { index: x, .. }, Event::Eruption { index: y, .. }) => x.cmp(y),
                (Event::Eruption { .. }, Event::Impact(_)) => std::cmp::Ordering::Less,
                (Event::Impact(_), Event::Eruption { .. }) => std::cmp::Ordering::Greater,
                // An epoch ending at an event's age is mixed before it.
                (Event::Mixing { .. }, Event::Mixing { .. }) => std::cmp::Ordering::Equal,
                (Event::Mixing { .. }, _) => std::cmp::Ordering::Less,
                (_, Event::Mixing { .. }) => std::cmp::Ordering::Greater,
            })
        });

        let mut catalogue: Vec<[f64; 12]> = Vec::new();
        let mut crater_centres: Vec<usize> = Vec::new();
        let mut eruption_rows: Vec<[f64; 10]> = Vec::new();
        let mut rim_ratio: Vec<f64> = Vec::new();
        let mut skipped_small = 0usize;
        let mut volume_change = NeumaierSum::new();
        let (mut lava_placed, mut lava_capped, mut lava_no_vent) =
            (NeumaierSum::new(), NeumaierSum::new(), NeumaierSum::new());
        let mut footprint = crate::grid::ops::Footprint::new(n);
        let mut ray_hits: Vec<(usize, f64)> = Vec::new();
        // Cost diagnostics for distal ejecta.
        let (mut ray_cells, mut ray_table, mut ray_hot) = (0u64, 0u64, 0u64);
        let mut ray_seeds: Vec<CellId> = Vec::new();
        let ray_scales = [
            crater::RayScale {
                azimuth_wavenumber: ep.ray_count,
                lnq_wavenumber: 0.0,
                contrast: ep.ray_contrast,
                modes: ep.ray_modes,
            },
            crater::RayScale::clumps(
                ep.ray_clump_angle_rad,
                ep.ray_clump_range_ratio,
                ep.ray_clump_contrast,
                ep.ray_modes,
            ),
        ];
        let spacing = r * (4.0 * crate::math::PI / n as f64).sqrt();
        let source_at = |t: f64| {
            let f = ((vp.start_age_s - t) / (vp.start_age_s - vp.end_age_s)).clamp(0.0, 1.0);
            vp.source_depth_start_m + f * (vp.source_depth_end_m - vp.source_depth_start_m)
        };
        let share_sum: f64 = vp.lavas.iter().map(|l| l.share).sum();
        // Lava-load flexure, on a coarse grid sized for the thinnest plate
        // of the eruption window.
        let lith = &p.lithosphere;
        let flexure_on = volcanism && lith.lava_flexure == "on";
        let level_from_column = lith.magma_level_under_load == "column";
        let gravity = ctx.planet.surface_gravity_m_s2();
        let rho_m_g = mantle_rho * gravity;
        let eruption_te: Vec<f64> = events
            .iter()
            .filter_map(|e| {
                if let Event::Eruption { age_s, .. } = e {
                    Some(lith.elastic_thickness(*age_s))
                } else {
                    None
                }
            })
            .collect();
        let te_range = eruption_te
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &t| {
                (a.min(t), b.max(t))
            });
        let flexure = flexure_on.then(|| {
            let d_min = crate::processes::flexure::rigidity(
                lith.youngs_modulus_pa,
                lith.poisson_ratio,
                te_range.0.max(0.0),
            );
            crate::processes::flexure::PlateFlexure::new(
                g,
                r,
                crate::processes::flexure::point_load_parameter(d_min, rho_m_g),
            )
        });
        let dikes = vp.vent_model == "dikes";
        let smoother =
            (volcanism && dikes).then(|| dike::Smoother::new(g, r, 0.5 * vp.dike_length_m));
        let dike_reach = 0.5 * vp.dike_length_m / r;
        let mut dikes_stalled = 0u64;
        let mut subsidence = vec![0.0; n];
        // Lava mass in place (kg/m²), for the column above each source.
        let mut lava_mass = vec![0.0; n];
        let mut episode_added = vec![0.0; n];
        let mut touched: Vec<usize> = Vec::new();
        // Basin relaxation.
        let rp = &p.relaxation;
        let mut relax_uplift = vec![0.0; n];
        let mut relax_region: Vec<relax::RegionCell> = Vec::new();
        let mut relaxed: Vec<(f64, f64, f64)> = Vec::new(); // (fraction, ratio before, after)
        let mut basin_te = (f64::INFINITY, f64::NEG_INFINITY);
        let ip = &p.crust_inflow;
        let mut inflow_cells: Vec<relax::CraterCell> = Vec::new();
        let (mut inflow_count, mut inflow_cap_max, mut inflow_volume) =
            (0usize, 0.0f64, NeumaierSum::new());

        for ev in &events {
            match ev {
                Event::Eruption {
                    index,
                    age_s,
                    volume_m3,
                } => {
                    let mut rng =
                        SplitMix64::new(derive_seed(ctx.seed, &format!("eruption-{index}")));
                    // Lava type by volume share.
                    let mut u = rng.next_f64() * share_sum;
                    let mut which = vp.lavas.len() - 1;
                    for (i, l) in vp.lavas.iter().enumerate() {
                        if u < l.share {
                            which = i;
                            break;
                        }
                        u -= l.share;
                    }
                    // Density of the magma (fixed mode) and of the lava it
                    // leaves on the surface.
                    let rho_mag = vp.lavas[which].magma_density_kg_m3;
                    let rho_load = melt_columns.as_ref().map_or(rho_mag, |m| m.2[which]);
                    let depth = source_at(*age_s);
                    // Melt mode: the pressure at the source from the crust
                    // (and any load) on top of a compressible mantle column,
                    // then the height of a compressible magma column.
                    let melt_level = |crust_top: f64, h: f64, rho_c: f64, load: f64| -> f64 {
                        let (mantle_col, magma_cols, _, _) =
                            melt_columns.as_ref().expect("melt mode");
                        let p_moho = gravity * (load + rho_c * h);
                        let below_moho = crust_top - h + depth;
                        let p_src = if below_moho >= 0.0 {
                            mantle_col.pressure(mantle_col.height(p_moho) + below_moho)
                        } else {
                            gravity * (load + rho_c * (crust_top + depth))
                        } + vp.source_overpressure_pa;
                        lava::level_from_pressure(p_src, depth, &magma_cols[which])
                    };
                    // Magma level per cell from the column above the source.
                    // With flexure the column is the real one (lava on top,
                    // the ground lowered by the plate); without, lava in place
                    // is taken as locally compensated.
                    let overpressure_head = if melt_columns.is_some() {
                        0.0 // added to the source pressure instead
                    } else {
                        vp.source_overpressure_pa / (rho_mag * gravity)
                    };
                    let raw_level =
                        |elev: &[f64], lava_col: &[f64], lava_mass: &[f64]| -> Vec<f64> {
                            (0..n)
                                .map(|c| {
                                    if melt_columns.is_some() {
                                        return if flexure_on && level_from_column {
                                            melt_level(
                                                elev[c] - lava_col[c],
                                                crust[c],
                                                crust_rho[c],
                                                lava_mass[c],
                                            )
                                        } else if flexure_on {
                                            melt_level(
                                                elev[c] - lava_col[c] + subsidence[c],
                                                crust[c],
                                                crust_rho[c],
                                                0.0,
                                            )
                                        } else {
                                            melt_level(
                                                elev[c] - lava_col[c],
                                                crust[c],
                                                crust_rho[c],
                                                0.0,
                                            )
                                        };
                                    }
                                    overpressure_head
                                        + if flexure_on && level_from_column {
                                            lava::magma_level_loaded(
                                                elev[c] - lava_col[c],
                                                crust[c],
                                                crust_rho[c],
                                                lava_mass[c],
                                                mantle_rho,
                                                rho_mag,
                                                depth,
                                            )
                                        } else if flexure_on {
                                            // As if compensated: the pre-lava column, before it sank.
                                            lava::magma_level(
                                                elev[c] - lava_col[c] + subsidence[c],
                                                crust[c],
                                                crust_rho[c],
                                                mantle_rho,
                                                rho_mag,
                                                depth,
                                            )
                                        } else {
                                            lava::magma_level(
                                                elev[c] - lava_col[c],
                                                crust[c],
                                                crust_rho[c],
                                                mantle_rho,
                                                rho_mag,
                                                depth,
                                            )
                                        }
                                })
                                .collect()
                        };
                    // With dikes, the level and the ground a dike responds
                    // to are averages over its extent.
                    let smoothed = |raw: Vec<f64>, elev: &[f64]| match &smoother {
                        Some(sm) => (sm.smooth(g, &raw), sm.smooth(g, elev)),
                        None => (raw, Vec::new()),
                    };
                    let (mut level, mut ground_long) =
                        smoothed(raw_level(&elev, &lava_col, &lava_mass), &elev);
                    // Vents are drawn with probability ∝ room above the
                    // surface × area. A vent whose lake reaches the magma
                    // level hands its leftover to further vents (the supply
                    // is the episode's, not the vent's), up to
                    // `max_vent_attempts` vents per episode.
                    let boost = |c: usize| 1.0 + (vp.enriched_productivity - 1.0) * terrane[c];
                    let weight = |level: &[f64], c: usize, ground: f64| {
                        (level[c] - ground).max(0.0) * areas[c] * boost(c)
                    };
                    let build = |level: &[f64], ground_long: &[f64], elev: &[f64]| {
                        Fenwick::new(
                            (0..n)
                                .map(|c| {
                                    weight(level, c, if dikes { ground_long[c] } else { elev[c] })
                                })
                                .collect(),
                        )
                    };
                    let mut tree = build(&level, &ground_long, &elev);
                    let flows = vp.emplacement == "flows";
                    // Flow units (or lake vents) and the most vents the
                    // episode may open, counting those that take over
                    // volume a head-limited vent could not place.
                    let (units, max_attempts) = if flows || dikes {
                        let k = (volume_m3 / vp.flow_unit_volume_m3).ceil().max(1.0) as u32;
                        (k, k + vp.max_vent_attempts)
                    } else {
                        (vp.vents_per_episode, vp.max_vent_attempts)
                    };
                    let per_vent = volume_m3 / units as f64;
                    let mut remaining = *volume_m3;
                    let mut attempt = 0u32;
                    while remaining > 1e-9 * volume_m3 && attempt < max_attempts {
                        // Sources respond to the current surface: lava fills
                        // the deepest ground first.
                        if dikes && attempt > 0 && attempt % DIKE_REFRESH == 0 {
                            (level, ground_long) =
                                smoothed(raw_level(&elev, &lava_col, &lava_mass), &elev);
                            tree = build(&level, &ground_long, &elev);
                        }
                        let total = tree.total();
                        if total <= 0.0 {
                            break;
                        }
                        let vent = if dikes {
                            // The dike erupts within its reach of the source,
                            // where the local head is.
                            let source = tree.find(rng.next_f64() * total);
                            let reach: Vec<CellId> =
                                footprint.cells_within(g, pos[source], dike_reach).to_vec();
                            let w: Vec<f64> = reach
                                .iter()
                                .map(|&c| {
                                    (level[c as usize] - elev[c as usize]).max(0.0)
                                        * areas[c as usize]
                                })
                                .collect();
                            let sum: f64 = w.iter().sum();
                            if sum <= 0.0 {
                                dikes_stalled += 1;
                                attempt += 1;
                                continue;
                            }
                            let mut u = rng.next_f64() * sum;
                            let mut pick = reach[reach.len() - 1] as usize;
                            for (i, &wi) in w.iter().enumerate() {
                                if u < wi {
                                    pick = reach[i] as usize;
                                    break;
                                }
                                u -= wi;
                            }
                            pick
                        } else {
                            tree.find(rng.next_f64() * total)
                        };
                        let cap = level[vent];
                        let out = if flows {
                            lava::flow(
                                g,
                                &areas_m2,
                                &elev,
                                vent,
                                per_vent.min(remaining),
                                vp.flow_thickness_m,
                                cap,
                                vp.max_spills,
                            )
                        } else {
                            lava::pour(
                                g,
                                &areas_m2,
                                &elev,
                                vent,
                                per_vent.min(remaining),
                                cap,
                                vp.max_spills,
                            )
                        };
                        let (mut area, mut onto_lava) = (0.0, 0.0);
                        for (&c, &new_level) in &out.levels {
                            let added = new_level - elev[c];
                            if added <= 0.0 {
                                continue;
                            }
                            if lava_col[c] > 0.0 {
                                onto_lava += added * areas_m2[c];
                            }
                            if episode_added[c] == 0.0 {
                                touched.push(c);
                            }
                            episode_added[c] += added;
                            lava_mass[c] += added * rho_load;
                            lava[c] += added;
                            lava_col[c] += added;
                            elev[c] = new_level;
                            comp[c] = lava_mixes[which].clone();
                            material[c] = lava_label[which];
                            age[c] = age[c].min(*age_s);
                            exposure[c] = bins.single(*age_s);
                            area += areas_m2[c];
                            if !dikes {
                                tree.set(c, weight(&level, c, elev[c]));
                            }
                        }
                        remaining -= out.placed_m3;
                        lava_placed.add(out.placed_m3);
                        let ll = pos[vent].to_lat_lon();
                        eruption_rows.push([
                            *age_s,
                            ll.lat.to_degrees(),
                            ll.lon.to_degrees(),
                            out.placed_m3,
                            area,
                            cap,
                            which as f64,
                            *index as f64,
                            attempt as f64,
                            onto_lava,
                        ]);
                        attempt += 1;
                    }
                    if remaining > 0.0 {
                        if attempt == 0 {
                            lava_no_vent.add(remaining);
                        } else {
                            lava_capped.add(remaining);
                        }
                    }
                    // The episode's lava loads the plate of its time; the
                    // ground (and the Moho with it) sinks by the deflection.
                    if let Some(flex) = &flexure {
                        if !touched.is_empty() {
                            let te = lith.elastic_thickness(*age_s);
                            let d = crate::processes::flexure::rigidity(
                                lith.youngs_modulus_pa,
                                lith.poisson_ratio,
                                te,
                            );
                            let mut load = vec![0.0; n];
                            for &c in &touched {
                                load[c] = episode_added[c] * rho_load * gravity;
                            }
                            let w = flex.deflection(g, &load, d, rho_m_g);
                            for c in 0..n {
                                elev[c] -= w[c];
                                subsidence[c] += w[c];
                            }
                        }
                    }
                    for &c in &touched {
                        episode_added[c] = 0.0;
                    }
                    touched.clear();
                }
                Event::Mixing { age_s, from_s } => {
                    let Some((kernel, table, smooth, cascade)) = &lateral_mixing else {
                        continue;
                    };
                    let n1_end = n1(*age_s / GYR);
                    let max_dn1 = cp.flux_scale * (n1(*from_s / GYR) - n1_end);
                    let Some(weights) = lateral::EpochWeights::new(kernel, table, smooth, max_dn1)
                    else {
                        continue;
                    };
                    // Each cell receives the flux since its surface formed.
                    let at: Vec<Option<(isize, f64)>> = age
                        .iter()
                        .map(|&a| {
                            weights.locate(cp.flux_scale * (n1(a.min(*from_s) / GYR) - n1_end))
                        })
                        .collect();
                    let k = comp_species;
                    let mut dense = vec![0.0; n * k];
                    for (c, m) in comp.iter().enumerate() {
                        for (id, f) in m.iter() {
                            dense[c * k + id as usize] = f;
                        }
                    }
                    use rayon::prelude::*;
                    let mut out = dense.clone();
                    out.par_chunks_mut(k).zip(&at).for_each(|(o, a)| {
                        let w0 = a.map_or(1.0, |a| weights.weight(a, None));
                        o.iter_mut().for_each(|v| *v *= w0);
                    });
                    let l2s: Vec<f64> = (0..smooth.n).map(|i| smooth.value(i)).collect();
                    cascade.accumulate(
                        k,
                        &dense,
                        &l2s,
                        |x, i| at[x].map_or(0.0, |a| weights.weight(a, Some(i))),
                        &mut out,
                    );
                    comp.par_iter_mut().enumerate().for_each(|(c, m)| {
                        if at[c].is_none() {
                            return;
                        }
                        let o = &out[c * k..(c + 1) * k];
                        let total: f64 = o.iter().map(|v| v.max(0.0)).sum();
                        if total > 0.0 {
                            *m = Mix::from_parts(
                                o.iter()
                                    .enumerate()
                                    .map(|(id, v)| (id as u16, v.max(0.0) / total))
                                    .filter(|x| x.1 > 1e-9),
                            );
                        }
                    });
                    mixing_epochs += 1;
                }
                Event::Impact(cr) => {
                    let radius = cr.diameter_m / 2.0;
                    let d_km = cr.diameter_m / 1000.0;
                    let pike_rim_km = pike_lunar(d_km / s).1;
                    let (depth, pike_rim) = (
                        p.basins.depth_km(d_km / s) * s * 1000.0,
                        pike_rim_km * s * 1000.0,
                    );
                    let morph = p.basins.morphology(
                        d_km / s,
                        cp.floor_fraction,
                        cp.central_peak_fraction,
                        ep.extent,
                    );
                    let shape = crater_shape(g, &mut footprint, r, cr.center, radius, &morph);
                    let mut excavated = Mix::new();
                    for sc in &shape {
                        if sc.w > 0.0 {
                            mix_add(&mut excavated, &comp[sc.cell], sc.w * areas[sc.cell]);
                        }
                    }
                    let Some(carved) = carve(&mut elev, areas, &shape, depth, ep.bulking) else {
                        skipped_small += 1;
                        continue; // no cell centre inside: smaller than the grid can show here
                    };
                    volume_change.add(carved.volume_change * r2);
                    let total = excavated.total();
                    excavated.scale(1.0 / total);
                    let centre_cell = g.locate(cr.center) as usize;
                    // Excavation cavity: a paraboloid EXCAVATION_DEPTH_RATIO ×
                    // D_tc deep across the transient crater. It removes lava,
                    // then crust, then mantle; the cavity's collapse lifts
                    // what is left beneath it (and the Moho) up to the final
                    // floor. All excavated material lands as ejecta outside
                    // the rim, thickening the column there.
                    let d_tc = transient_diameter(cr.diameter_m, PIKE_TRANSITION_KM * 1000.0 * s);
                    let (r_tc, d_e) = (0.5 * d_tc, EXCAVATION_DEPTH_RATIO * d_tc);
                    let (mut v_crust, mut v_mantle, mut h_out) =
                        (NeumaierSum::new(), NeumaierSum::new(), NeumaierSum::new());
                    for sc in &shape {
                        let c = sc.cell;
                        let rq = sc.q * radius / r_tc;
                        if rq < 1.0 {
                            let z = d_e * (1.0 - rq * rq);
                            let from_lava = z.min(lava_col[c]);
                            if from_lava > 0.0 {
                                lava_mass[c] *= 1.0 - from_lava / lava_col[c];
                            }
                            let from_crust = (z - from_lava).min(crust[c]);
                            lava_col[c] -= from_lava;
                            crust[c] -= from_crust;
                            v_crust.add((from_lava + from_crust) * areas_m2[c]);
                            v_mantle.add((z - from_lava - from_crust) * areas_m2[c]);
                        }
                        if sc.q > 1.0 {
                            h_out.add(sc.h * areas_m2[c]);
                        }
                    }
                    // Crust flows back over the centre during collapse, in hot targets.
                    let mut crater_cap = 0.0;
                    if ip.on() && d_km / s >= ip.min_diameter_km {
                        let te = lith.elastic_thickness(cr.age_s);
                        basin_te = (basin_te.0.min(te), basin_te.1.max(te));
                        let cap = ip.cap_fraction(te);
                        if cap > 0.0 {
                            inflow_cells.clear();
                            let (mut hs, mut ha) = (0.0, 0.0);
                            for sc in shape.iter().filter(|sc| sc.q < 1.0) {
                                let rt = sc.q * radius / r_tc;
                                inflow_cells.push(relax::CraterCell {
                                    cell: sc.cell,
                                    rt,
                                    q: sc.q,
                                });
                                if rt >= 1.0 {
                                    hs += crust[sc.cell] * areas_m2[sc.cell];
                                    ha += areas_m2[sc.cell];
                                }
                            }
                            if ha > 0.0 {
                                let moved = relax::collapse_inflow(
                                    &inflow_cells,
                                    &areas_m2,
                                    &mut crust,
                                    hs / ha,
                                    cap,
                                    ip.max_source_fraction,
                                );
                                if moved > 0.0 {
                                    crater_cap = cap;
                                    inflow_count += 1;
                                    inflow_cap_max = inflow_cap_max.max(cap);
                                    inflow_volume.add(moved);
                                }
                            }
                        }
                    }
                    let v_ejecta = v_crust.value() + v_mantle.value();
                    // Ejecta thickness per unit `h` (the (r/R)⁻³ profile).
                    let ejecta_scale = if h_out.value() > 0.0 {
                        v_ejecta / h_out.value()
                    } else {
                        0.0
                    };
                    if ejecta_scale > 0.0 {
                        for sc in shape.iter().filter(|sc| sc.q > 1.0) {
                            crust[sc.cell] += ejecta_scale * sc.h;
                        }
                    } else {
                        ejecta_lost.add(v_ejecta);
                    }
                    let mantle_frac = if v_ejecta > 0.0 {
                        v_mantle.value() / v_ejecta
                    } else {
                        0.0
                    };
                    if mantle_frac > 0.0 {
                        excavated.scale(1.0 - mantle_frac);
                        mix_add(&mut excavated, &mantle_mix, mantle_frac);
                    }
                    // Azimuthal half-width of a cell seen from the crater centre.
                    let cell_half_angle = |q: f64| {
                        0.5 * spacing
                            / (r * det::sin((q * radius / r).min(0.5 * crate::math::PI)).max(1e-9))
                    };
                    // Radial half-width of a cell in ln(range).
                    let cell_half_lnq = |q: f64| 0.5 * spacing / (q * radius).max(1e-9);
                    // μ = a·(range/unit)^b (local_mixing_ratio), as exp(b·ln)
                    // so that ln q is shared with the secondaries.
                    let ln_mix_unit = det::ln(radius / ep.mixing_range_unit_m);
                    let ln_km = det::ln(radius / 1e3);
                    let mix_ratio = |q: f64| {
                        let mu = ep.mixing_coefficient
                            * det::exp(ep.mixing_exponent * (det::ln(q.max(1e-12)) + ln_mix_unit));
                        if mu > ep.mixing_cap[0] {
                            ep.mixing_cap[1] * mu + ep.mixing_cap[2]
                        } else {
                            mu
                        }
                    };
                    let mut ray_rng = SplitMix64::new(cr.seed(ctx.seed));
                    let mut rays = RayField::new(&mut ray_rng, cr.center, &ray_scales);
                    let cont = ep.continuous_radii;
                    // Clumping ramps in beyond the continuous blanket.
                    let clump_weight = |q: f64| {
                        let x = ((q - cont) / cont).clamp(0.0, 1.0);
                        x * x * (3.0 - 2.0 * x)
                    };
                    // How far distal ejecta matters: out to where even a
                    // strong clump renews (or replaces) less than
                    // `ray_min_renewal` of a cell.
                    let q_cap = ep.ray_extent.min(crate::math::PI * r / radius).max(cont);
                    // Fraction of a cell renewed by a churned thickness
                    // `disturbed` at range q: as a sheet (thickness over the
                    // skin) in the continuous blanket, through secondaries
                    // beyond it, blended over the clumping ramp.
                    let d_km = cr.diameter_m / 1e3;
                    let secondaries = crater::SecondaryRenewal::new(
                        d_km,
                        ep.secondary_depth_ratio,
                        ep.secondary_size_fit,
                        ep.reset_thickness_m,
                    );
                    let renewal = |q: f64, disturbed: f64| {
                        let sheet = (disturbed / ep.reset_thickness_m).min(1.0);
                        let w = clump_weight(q);
                        if w == 0.0 {
                            return sheet;
                        }
                        let h = secondaries.depth_m(det::ln(q.max(1e-12)) + ln_km);
                        // Secondaries land at random, so their renewed
                        // patches overlap: Poisson cover 1 − exp(−area)
                        // (Elliott et al. 2018, eq. 7). A continuous sheet
                        // does not overlap itself.
                        (1.0 - w) * sheet + w * (1.0 - det::exp(-disturbed / h))
                    };
                    let matters = |q: f64, c_max: f64| {
                        let mu = mix_ratio(q);
                        let disturbed = ejecta_scale / (q * q * q) * c_max * (1.0 + mu);
                        renewal(q, disturbed) >= ep.ray_min_renewal
                            || (disturbed / p.surface_layer_m).min(1.0) / (1.0 + mu)
                                >= ep.ray_min_renewal
                    };
                    let reach_of = |c_max: f64| {
                        let mut q = cont;
                        while q < q_cap && matters(q, c_max) {
                            q *= 1.02;
                        }
                        q.min(q_cap)
                    };
                    // Tabulate this crater's clumps out to a bound, then
                    // follow distal ejecta only as far as the table's own
                    // maxima still matter.
                    let bound = reach_of(rays.typical_max());
                    let mut reach = cont;
                    if bound > cont {
                        rays.tabulate(cont, bound, |q| (cell_half_angle(q), cell_half_lnq(q)));
                        ray_table += rays.table_size() as u64;
                        for (q, c_max) in rays.row_maxima() {
                            if matters(q, c_max) {
                                reach = reach.max(q);
                            }
                        }
                    }
                    let concentration = |p: crate::math::Vec3, q: f64| {
                        if q <= cont {
                            1.0
                        } else {
                            let cc = rays.concentration(p, q, cell_half_angle(q), cell_half_lnq(q));
                            1.0 + clump_weight(q) * (cc - 1.0)
                        }
                    };
                    // Blanket (and interior) cells.
                    for sc in &shape {
                        let c = sc.cell;
                        if surface_age[c] <= cr.age_s {
                            continue; // this surface formed after the impact
                        }
                        if sc.q <= 0.9 {
                            age[c] = age[c].min(cr.age_s);
                            exposure[c] = bins.single(cr.age_s);
                        }
                        // Interior: excavated material. Outside: primary
                        // ejecta (continuous, then clumped) mixed with local
                        // ground; `disturbed` is the thickness churned.
                        let (phi, disturbed) = if sc.q <= 1.0 {
                            (sc.w, f64::INFINITY)
                        } else {
                            let t =
                                ejecta_scale / (sc.q * sc.q * sc.q) * concentration(pos[c], sc.q);
                            let mu = mix_ratio(sc.q);
                            let disturbed = t * (1.0 + mu);
                            (
                                ((disturbed / p.surface_layer_m).min(1.0) / (1.0 + mu)).max(sc.w),
                                disturbed,
                            )
                        };
                        if phi > 0.0 {
                            blend(&mut comp[c], &excavated, phi);
                        }
                        // Everything churned is fresh, local material too.
                        let fresh = if sc.q <= 1.0 {
                            1.0
                        } else {
                            renewal(sc.q, disturbed)
                        };
                        renew(
                            &mut exposure[c],
                            &bins.single(cr.age_s),
                            fresh.max(if sc.q <= 0.9 { 1.0 } else { 0.0 }),
                        );
                    }
                    // Distal ejecta beyond the blanket: composition and
                    // exposure only.
                    if reach > ep.extent {
                        let blanket_chord =
                            2.0 * det::sin(0.5 * (ep.extent * radius / r).min(crate::math::PI));
                        let reach_chord =
                            2.0 * det::sin(0.5 * (reach * radius / r).min(crate::math::PI));
                        let (b2, r2c) = (blanket_chord * blanket_chord, reach_chord * reach_chord);
                        // Visit only the azimuth sectors where the clumps
                        // can reach the concentration that matters at each
                        // range: the smallest c with matters(q, c), by
                        // bisection (matters grows with c).
                        let threshold = |q: f64| {
                            if !matters(q, 1e6) {
                                return f64::INFINITY;
                            }
                            let (mut lo, mut hi) = (0.0f64, 1e6f64);
                            for _ in 0..60 {
                                let mid = if lo > 0.0 {
                                    (lo * hi).sqrt()
                                } else {
                                    hi * 1e-9
                                };
                                if matters(q, mid) {
                                    hi = mid;
                                } else {
                                    lo = mid;
                                }
                                if hi - lo <= 1e-3 * hi {
                                    break;
                                }
                            }
                            lo
                        };
                        let sectors = rays.sectors(threshold);
                        ray_seeds.clear();
                        let mut hint = g.locate(cr.center);
                        for (q, az) in sectors.seeds() {
                            if q <= ep.extent || q > reach {
                                continue;
                            }
                            hint = g.locate_from(rays.point(q * radius / r, az), hint);
                            ray_seeds.push(hint);
                        }
                        ray_hot += sectors.hot_count() as u64;
                        ray_hits.clear();
                        footprint.flood_from(g, &ray_seeds, |c| {
                            let p = pos[c as usize];
                            let d2 = (p - cr.center).length_squared();
                            if d2 <= b2 || d2 > r2c {
                                return false;
                            }
                            let q = p.angle_to(cr.center) * r / radius;
                            if !sectors.keep(rays.azimuth(p), q) {
                                return false;
                            }
                            ray_hits.push((c as usize, q));
                            true
                        });
                        ray_hits.sort_unstable_by_key(|h| h.0);
                        ray_cells += ray_hits.len() as u64;
                        let fresh_mix = bins.single(cr.age_s);
                        let apply = |c: usize, q: f64, comp_c: &mut Mix, exposure_c: &mut Mix| {
                            if surface_age[c] <= cr.age_s {
                                return;
                            }
                            let conc = concentration(pos[c], q);
                            let mu = mix_ratio(q);
                            let disturbed = ejecta_scale / (q * q * q) * conc * (1.0 + mu);
                            let phi = (disturbed / p.surface_layer_m).min(1.0) / (1.0 + mu);
                            if phi > 0.0 {
                                blend(comp_c, &excavated, phi);
                            }
                            renew(exposure_c, &fresh_mix, renewal(q, disturbed));
                        };
                        // Each cell is updated from its own state only, so
                        // splitting the cells among threads changes nothing.
                        const CHUNK: usize = 2048;
                        if ray_hits.len() >= 8 * CHUNK {
                            use rayon::prelude::*;
                            let hits = &ray_hits;
                            comp.par_chunks_mut(CHUNK)
                                .zip(exposure.par_chunks_mut(CHUNK))
                                .enumerate()
                                .for_each(|(k, (cc, ee))| {
                                    let lo = k * CHUNK;
                                    let hi = lo + cc.len();
                                    let i0 = hits.partition_point(|h| h.0 < lo);
                                    for &(c, q) in hits[i0..].iter().take_while(|h| h.0 < hi) {
                                        apply(c, q, &mut cc[c - lo], &mut ee[c - lo]);
                                    }
                                });
                        } else {
                            for &(c, q) in &ray_hits {
                                apply(c, q, &mut comp[c], &mut exposure[c]);
                            }
                        }
                    }
                    rim_ratio.push(carved.rim / pike_rim);
                    // Relaxation by lower-crustal flow, with the elastic
                    // thickness at the basin's age.
                    let mut relaxed_fraction = 0.0;
                    if rp.on() && d_km / s >= rp.min_diameter_km {
                        let te = lith.elastic_thickness(cr.age_s);
                        basin_te = (basin_te.0.min(te), basin_te.1.max(te));
                        relaxed_fraction = rp.fraction(te);
                        if relaxed_fraction > 0.0 {
                            relax_region.clear();
                            for &c in
                                footprint.cells_within(g, cr.center, rp.reach_radii * radius / r)
                            {
                                let c = c as usize;
                                relax_region.push(relax::RegionCell {
                                    cell: c,
                                    q: pos[c].angle_to(cr.center) * r / radius,
                                });
                            }
                            let out = relax::relax_basin(
                                &relax_region,
                                &areas_m2,
                                &mut elev,
                                &mut crust,
                                crust_rho,
                                mantle_rho,
                                rp.reach_radii,
                                relaxed_fraction,
                                &mut relax_uplift,
                            );
                            relaxed.push((relaxed_fraction, out.ratio_before, out.ratio_after));
                        }
                    }
                    let ll = cr.center.to_lat_lon();
                    catalogue.push([
                        ll.lat.to_degrees(),
                        ll.lon.to_degrees(),
                        cr.diameter_m,
                        cr.age_s,
                        depth,
                        carved.rim,
                        pike_rim,
                        mantle_frac,
                        carved.base + carved.rim - depth,
                        morph.kind.index() as f64,
                        relaxed_fraction,
                        crater_cap,
                    ]);
                    crater_centres.push(centre_cell);
                }
            }
        }

        // Composition field, keeping the largest components.
        let mut field = CompositionField::new(n, p.slots, legend);
        let mut dropped_area = NeumaierSum::new();
        let mut worst_dropped: f64 = 0.0;
        for c in 0..n {
            let mut parts: Vec<(u16, f64)> = comp[c].iter().filter(|(_, v)| *v > 0.0).collect();
            parts.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
            let total: f64 = parts.iter().map(|x| x.1).sum();
            parts.iter_mut().for_each(|x| x.1 /= total);
            let dropped = field.set_cell(c, &parts).map_err(|e| fail(e.to_string()))?;
            worst_dropped = worst_dropped.max(dropped);
            dropped_area.add(dropped * areas[c]);
        }
        let total_area = crate::math::stable_sum(areas.iter().copied());

        // Ejecta of unresolved craters: N1(t)·∫ (π/8)·depth·D² dN over 10 m … d_min.
        let integral_km = {
            let mut acc = NeumaierSum::new();
            for b in &small {
                acc.add(b.per_n1_km2 * b.ejecta_km3);
            }
            acc.value() // km³ per km² per unit N1, i.e. km
        };
        let unresolved: Vec<f64> = age
            .iter()
            .map(|&t| cp.flux_scale * n1(t.min(t_gen) / GYR) * integral_km * 1000.0)
            .collect();

        let col = |i: usize| catalogue.iter().map(|row| row[i]).collect::<Vec<f64>>();
        let flooded: Vec<f64> = catalogue
            .iter()
            .zip(&crater_centres)
            .map(|(row, &c)| {
                if lava[c] > 0.0 && age[c] < row[3] {
                    1.0
                } else {
                    0.0
                }
            })
            .collect();
        let craters_table = Table::new()
            .with("lat", Unit::degree(), "centre latitude", col(0))
            .with("lon", Unit::degree(), "centre longitude", col(1))
            .with("diameter", Unit::meter(), "rim-crest diameter", col(2))
            .with("age", Unit::second(), "time since impact", col(3))
            .with("depth", Unit::meter(), "rim-to-floor depth when formed", col(4))
            .with("rim_height", Unit::meter(), "rim height above the pre-impact level when formed (from volume closure)", col(5))
            .with("pike_rim_height", Unit::meter(), "rim height the Pike (1977) fit gives, for comparison", col(6))
            .with("mantle_fraction", Unit::dimensionless(), "share of ejecta from below the crust", col(7))
            .with("floor_level", Unit::meter(), "floor elevation when formed", col(8))
            .with(
                "morphology",
                Unit::dimensionless(),
                "0 simple, 1 complex (central peak), 2 protobasin, 3 peak-ring basin, 4 multi-ring basin",
                col(9),
            )
            .with("relaxed_fraction", Unit::dimensionless(), "share of the basin's crustal contrast removed by relaxation (0 unless relaxation is on)", col(10))
            .with("crust_cap_fraction", Unit::dimensionless(), "crustal cap rebuilt by inflow during collapse, over pre-impact crust (0 if none)", col(11))
            .with("flooded", Unit::dimensionless(), "1 if later lava covers the crater centre", flooded);
        let ecol = |i: usize| eruption_rows.iter().map(|row| row[i]).collect::<Vec<f64>>();
        let eruptions_table = Table::new()
            .with("age", Unit::second(), "time since eruption", ecol(0))
            .with("vent_lat", Unit::degree(), "vent latitude", ecol(1))
            .with("vent_lon", Unit::degree(), "vent longitude", ecol(2))
            .with(
                "volume",
                Unit::new("m³", crate::units::Dimensions::lmt(3, 0, 0)),
                "lava volume placed",
                ecol(3),
            )
            .with(
                "area",
                Unit::square_meter(),
                "area this vent's lava covered, including earlier lava",
                ecol(4),
            )
            .with(
                "cap_level",
                Unit::meter(),
                "highest lava level the magma head allowed",
                ecol(5),
            )
            .with(
                "lava",
                Unit::dimensionless(),
                "index into volcanism.lavas",
                ecol(6),
            )
            .with(
                "episode",
                Unit::dimensionless(),
                "eruption episode",
                ecol(7),
            )
            .with(
                "vent",
                Unit::dimensionless(),
                "vent (flow unit) number within the episode",
                ecol(8),
            )
            .with(
                "onto_lava",
                Unit::new("m³", crate::units::Dimensions::lmt(3, 0, 0)),
                "part of the volume placed on earlier lava",
                ecol(9),
            );
        let mut by_size: BTreeMap<String, usize> = BTreeMap::new();
        for row in &catalogue {
            let d = row[2];
            let key = if d < 10e3 {
                "<10 km"
            } else if d < 100e3 {
                "10-100 km"
            } else if d < 300e3 {
                "100-300 km"
            } else {
                ">=300 km"
            };
            *by_size.entry(key.into()).or_default() += 1;
        }
        let lava_labels: BTreeSet<u32> = lava_label.iter().copied().collect();
        let lava_area = crate::math::stable_sum(
            (0..n)
                .filter(|&c| lava_labels.contains(&material[c]))
                .map(|c| areas[c]),
        ) / total_area;
        let used_labels: BTreeSet<u32> = material.iter().copied().collect();
        // Basin modification diagnostics (a separate record: the macro below
        // is near its recursion limit).
        let basin_info = serde_json::json!({
            "crust_inflow": ip.on(),
            "basins_with_crust_inflow": inflow_count,
            "crust_inflow_cap_fraction_max": inflow_cap_max,
            "crust_inflow_volume_m3": inflow_volume.value(),
            "crust_inflow_note": if ip.on() && inflow_count == 0 {
                serde_json::json!(format!("no basin formed with Te below {} m, so no crust flowed back (cold targets)", ip.te_cold_m))
            } else {
                serde_json::Value::Null
            },
            "relaxation": rp.on(),
            "elastic_thickness_at_basins_m": if basin_te.0.is_finite() { serde_json::json!([basin_te.0, basin_te.1]) } else { serde_json::Value::Null },
            "basins_relaxed": relaxed.len(),
            "relaxed_fraction_max": relaxed.iter().map(|x| x.0).fold(0.0, f64::max),
            "relaxed_kamata_ratio_before_after_mean": if relaxed.is_empty() {
                serde_json::Value::Null
            } else {
                let k = relaxed.len() as f64;
                serde_json::json!([relaxed.iter().map(|x| x.1).sum::<f64>() / k, relaxed.iter().map(|x| x.2).sum::<f64>() / k])
            },
            "relaxation_note": if rp.on() && relaxed.is_empty() {
                serde_json::json!(format!("relaxation is on but no basin formed with Te below {} m; extend lithosphere.elastic_thickness_table to earlier, thinner rows", rp.te_onset_m))
            } else {
                serde_json::Value::Null
            },
        });
        let mut info = serde_json::json!({
            "min_diameter_m": d_min,
            "max_diameter_m": cp.max_diameter_radius_fraction * r,
            "oldest_crater_age_s": t_gen,
            "retention_age_s": retention,
            "flux_scale": cp.flux_scale,
            "generated": generated_count,
            "applied": catalogue.len(),
            "applied_by_size": by_size,
            "skipped_below_grid": skipped_small,
            "gravity_scale_s": s,
            "crater_net_volume_change_m3": volume_change.value(),
            "rim_over_pike_median": median(&mut rim_ratio),
            "craters_by_morphology": MorphologyKind::NAMES
                .iter()
                .enumerate()
                .map(|(k, name)| (name.to_string(), serde_json::json!(catalogue.iter().filter(|row| row[9] as usize == k).count())))
                .collect::<serde_json::Map<_, _>>(),
            "volcanism": volcanism,
            "lava_volume_requested_m3": if volcanism { vp.volume_gel_m * 4.0 * crate::math::PI * r2 } else { 0.0 },
            "lava_volume_placed_m3": lava_placed.value(),
            "lava_volume_unplaced_m3": lava_capped.value(),
            "lava_volume_without_vent_m3": lava_no_vent.value(),
            "vent_model": if volcanism { serde_json::json!(vp.vent_model) } else { serde_json::Value::Null },
            "dikes_stalled": dikes_stalled,
            "distal_ejecta_cells": ray_cells,
            "distal_ejecta_table_entries": ray_table,
            "distal_ejecta_table_entries_visited": ray_hot,
            "magma_density_model": if volcanism { serde_json::json!(vp.magma_density_model) } else { serde_json::Value::Null },
            "melt_densities": melt_columns.as_ref().map(|m| serde_json::json!(m.3)),
            "lava_surface_fraction": lava_area,
            "lava_max_thickness_m": lava.iter().copied().fold(0.0, f64::max),
            "lava_flexure": flexure_on,
            "elastic_thickness_at_eruptions_m": if flexure_on { serde_json::json!([te_range.0, te_range.1]) } else { serde_json::Value::Null },
            "flexure_coarse_level": flexure.as_ref().and_then(|f| f.coarse_level()),
            "lava_subsidence_max_m": subsidence.iter().copied().fold(0.0, f64::max),
            "lava_bulge_max_m": -subsidence.iter().copied().fold(0.0, f64::min),
            "lava_in_place_max_thickness_m": lava_col.iter().copied().fold(0.0, f64::max),
            "ejecta_volume_unplaced_m3": ejecta_lost.value(),
            "crust_thickness_min_m": crust.iter().zip(&lava_col).map(|(c, l)| c + l).fold(f64::INFINITY, f64::min),
            "eruptions": eruption_rows.len(),
            "composition_slots": p.slots,
            "composition_dropped_max": worst_dropped,
            "composition_dropped_area_mean": dropped_area.value() / total_area,
            "materials_present": used_labels.len(),
        });
        if let (Some(dst), serde_json::Value::Object(src)) = (info.as_object_mut(), basin_info) {
            dst.extend(src);
        }
        if let Some(dst) = info.as_object_mut() {
            dst.extend(
                serde_json::json!({
                    "lateral_mixing": lateral_mixing.is_some(),
                    "lateral_mixing_epochs": mixing_epochs,
                    "lateral_replacements_per_n1":
                        lateral_mixing.as_ref().map(|m| m.0.total_rate()),
                    "lateral_replacements_beyond_cell_per_n1":
                        lateral_mixing.as_ref().map(|m| m.0.rate_beyond(mix_spacing)),
                })
                .as_object()
                .expect("object")
                .clone(),
            );
        }
        Ok(vec![
            FieldData::Scalar(elev),
            FieldData::Scalar(lava),
            FieldData::Scalar(subsidence),
            FieldData::Scalar(relax_uplift),
            FieldData::Scalar(crust.iter().zip(&lava_col).map(|(c, l)| c + l).collect()),
            FieldData::Categorical(CategoricalField {
                values: material,
                labels,
            }),
            FieldData::Composition(field),
            FieldData::Scalar(age),
            FieldData::Composition(bins.field(&exposure)?),
            FieldData::Scalar(unresolved),
            FieldData::Global(GlobalValue::Table(craters_table)),
            FieldData::Global(GlobalValue::Table(eruptions_table)),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

/// Fenwick (binary indexed) tree over non-negative weights: O(log n)
/// updates and weighted draws, deterministic for a given update order.
struct Fenwick {
    tree: Vec<f64>,
    values: Vec<f64>,
}

impl Fenwick {
    fn new(values: Vec<f64>) -> Self {
        let n = values.len();
        let mut tree = vec![0.0; n + 1];
        for (i, &v) in values.iter().enumerate() {
            tree[i + 1] += v;
            let j = (i + 1) + ((i + 1) & (i + 1).wrapping_neg());
            if j <= n {
                let t = tree[i + 1];
                tree[j] += t;
            }
        }
        Fenwick { tree, values }
    }

    fn set(&mut self, i: usize, v: f64) {
        let delta = v - self.values[i];
        self.values[i] = v;
        let mut k = i + 1;
        while k < self.tree.len() {
            self.tree[k] += delta;
            k += k & k.wrapping_neg();
        }
    }

    fn total(&self) -> f64 {
        let mut k = self.values.len();
        let mut s = 0.0;
        while k > 0 {
            s += self.tree[k];
            k -= k & k.wrapping_neg();
        }
        s
    }

    /// Index whose cumulative weight range contains `target` (skipping zero weights).
    fn find(&self, target: f64) -> usize {
        let n = self.values.len();
        let mut pos = 0;
        let mut rem = target;
        let mut step = n.next_power_of_two();
        while step > 0 {
            let next = pos + step;
            if next <= n && self.tree[next] <= rem {
                rem -= self.tree[next];
                pos = next;
            }
            step >>= 1;
        }
        // Rounding can land on a zero-weight cell: move to the nearest positive one.
        let mut i = pos.min(n - 1);
        if self.values[i] <= 0.0 {
            if let Some(j) = (i..n)
                .find(|&j| self.values[j] > 0.0)
                .or_else(|| (0..i).rev().find(|&j| self.values[j] > 0.0))
            {
                i = j;
            }
        }
        i
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn elastic_thickness_interpolates_and_holds_at_the_ends() {
        let mut l = LithosphereParams {
            elastic_thickness_table: vec![[1.0 * GYR, 100.0], [3.0 * GYR, 20.0], [2.0 * GYR, 60.0]],
            ..Default::default()
        };
        l.elastic_thickness_table
            .sort_by(|a, b| b[0].total_cmp(&a[0]));
        assert_eq!(l.elastic_thickness(4.0 * GYR), 20.0);
        assert_eq!(l.elastic_thickness(0.5 * GYR), 100.0);
        assert!((l.elastic_thickness(2.5 * GYR) - 40.0).abs() < 1e-9);
        assert!((l.elastic_thickness(1.5 * GYR) - 80.0).abs() < 1e-9);
    }

    #[test]
    fn fenwick_draws_by_weight() {
        let w = vec![0.0, 1.0, 0.0, 3.0, 0.0, 0.0, 2.0];
        let mut f = Fenwick::new(w.clone());
        assert!((f.total() - 6.0).abs() < 1e-12);
        assert_eq!(f.find(0.5), 1);
        assert_eq!(f.find(1.0), 3);
        assert_eq!(f.find(3.99), 3);
        assert_eq!(f.find(4.0), 6);
        assert_eq!(f.find(5.99), 6);
        f.set(3, 0.0);
        assert!((f.total() - 3.0).abs() < 1e-12);
        assert_eq!(f.find(1.5), 6);
        let bins = ExposureBins::new(4, 4.5e9 * crate::config::YEAR_S);
        for l in bins.legend() {
            assert!(parse_exposure_bin(&l).is_some(), "{l}");
        }
        assert_eq!(bins.index(0.0), 0);
        assert_eq!(bins.index(1e30) as usize, bins.legend().len() - 1);
    }
}

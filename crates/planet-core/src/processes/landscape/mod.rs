//! `core.landscape`: river erosion and deposition, marine sediment transport
//! and isostatic rebound, run for `duration_s` on the output grid.
//!
//! This is the landscape-scale part of surface evolution: valleys, drainage
//! networks, alluvial plains, deltas, shelves built out from river mouths and
//! the intricate coastlines that come from flooding eroded relief. How high
//! continents stand on average is set over the whole plate history (see
//! `plate_history`, denudation to base level); this stage carves the surface
//! that history leaves.
//!
//! It runs only where liquid water is stable at the surface and the body has
//! water (and not under an ice shell); otherwise it passes the surface through
//! unchanged. The same code runs for every body: nothing in it is specific to
//! Earth.
//!
//! **Frame.** Elevations are dry (no water loading), as in `core.isostasy`.
//! Sea level is found each step from the water inventory exactly as
//! `core.ocean` does, so all ground below it is sea (closed basins below sea
//! level are flooded, as in `core.ocean`). Water depth is (sea − z)·ρs/(ρs − ρw).
//! In this frame adding or removing material and letting the lithosphere
//! respond needs no water term: the water loading comes out exactly in
//! `core.ocean`.
//!
//! **Tectonics.** The plate history leaves its final stretch
//! (`recent_crust_thickening`, collisions, crustal flow and arcs over the
//! last `denudation_handoff_s`) to this stage, which should run over the
//! same time: it starts from the surface without that crust and raises it
//! at a steady rate (Airy, flexurally smoothed), so mountains erode while
//! they rise. Plate motion over the run is not followed (the uplift is
//! applied in the final positions).
//!
//! **Rivers.** Uniform runoff (no climate yet), so discharge is proportional
//! to drainage area A. Flow follows the steepest descent; closed depressions
//! above sea level are routed across their spill points by priority flood
//! (Barnes et al. 2014), and they trap sediment until full (lakes). Erosion
//! and deposition follow Yuan et al. (2019):
//! ∂z/∂t = −K·A^m·S + G·Qs/A, with Qs the sediment flux arriving from
//! upstream (the deposition term is Davy & Lague 2009's with uniform runoff).
//! The slope exponent is 1, so the erosion term is solved implicitly in
//! receiver order (Braun & Willett 2013) and is stable for any time step. A
//! is the drainage area at the cell centre, capped for erosion by Hack's law
//! for the upstream flow length, since a grid strip down an unchannelled
//! slope holds several sub-grid channels (without the cap erosion grows as
//! the square root of the grid spacing there). The
//! deposition term uses the flux of the previous iteration
//! (`deposition_iterations` per step). The final pass recomputes every flux
//! from the new heights, limiting deposition to what arrives, so sediment
//! volume is conserved exactly.
//!
//! **Hillslopes.** Soil creeps downslope by the nonlinear law of Roering
//! et al. (1999), q = D·S/(1 − (S/Sc)²) per unit width, between land cells
//! and from land into the sea (explicit, substepped for stability; the
//! nonlinear factor is capped at S = 0.95·Sc). Ground steeper than Sc fails:
//! landslides move material to the lower neighbour until the slope is Sc,
//! conserving volume. Moved material is sediment where it lands. At
//! physical diffusivities creep acts over √(D·t), a few hundred metres in
//! 30 Myr, so on grids of tens of kilometres it changes almost nothing, and
//! grid slopes there never approach Sc; both matter at fine resolution.
//! Hillslope relief below the grid spacing is not represented (see
//! docs/milestone3.md on grid-scale roughness).
//!
//! **Sea level** may oscillate (`eustatic_amplitude_m`, glacio-eustasy: water
//! held as ice over the sea), ending at a high stand; rivers then cut into
//! shelves at low stands and the last rise drowns their valleys.
//!
//! **Sea.** Sediment reaching a river mouth runs down the steepest sea floor,
//! filling each cell up to `wave_base_m` below sea level before moving on,
//! so deltas and fans build along their paths; it then
//! diffuses downslope through the sea with diffusivity
//! K_m = K0·exp(−d/d0) + K_deep (depth-dependent transport, Rivenæs 1992),
//! which builds a flat topset and a steeper slope. Only sediment moves in the
//! sea; bare rock is not eroded there.
//!
//! **Rebound.** Removing or adding material changes the load on the
//! lithosphere. Every `rebound_interval_steps` steps the accumulated load
//! change is smoothed with the same Gaussian approximation of flexure as
//! `core.isostasy` (σ = α from `elastic_thickness`) and the surface moves by
//! −smooth(Δσ)/ρs.
//!
//! **Volumes** are of solid material: sediment porosity and compaction are not
//! modelled, so sediment thickness is solid-equivalent. Deposited material
//! takes the mean density of the rock eroded so far.
//!
//! **Not yet modelled:** climate (runoff varies with latitude and relief),
//! sub-grid hillslope relief, glaciers, lithology-dependent
//! erodibility, sediment composition (provenance), sea-level change through
//! time, and coupling back into the plate history.

mod strata;

use crate::field::{
    CategoricalField, CompositionField, FieldData, FieldKind, FieldSpec, GlobalValue,
};
use crate::math::NeumaierSum;
use crate::process::{
    ConservationLaw, FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params,
};
use crate::processes::diffusion::smooth_multires;
use crate::processes::isostasy::{default_elastic_moduli, flexural_parameter};
use crate::processes::ocean::sea_level;
use crate::units::Unit;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, VecDeque};
use strata::{Origin, Strata};

pub const TYPE_NAME: &str = "core.landscape";
pub const DESCRIPTION: &str =
    "River erosion and deposition, marine sediment transport and isostatic rebound";

const YR: f64 = 3.15576e7;
const MYR: f64 = 1e6 * YR;

const INPUTS: [&str; 10] = [
    "elevation_dry",
    "recent_crust_thickening",
    "crust_density",
    "substrate_density",
    "elastic_thickness",
    "tectonic_regime",
    "liquid_water",
    "column_resurfaced",
    "surface_material_resurfaced",
    "surface_minerals_resurfaced",
];
const OUTPUTS: [&str; 8] = [
    "elevation_eroded",
    "eroded_thickness",
    "sediment_thickness",
    "drainage_area",
    "landscape_info",
    "column",
    "surface_material",
    "surface_minerals",
];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Time simulated (s). Default 30 Myr, chosen (not derived).
    #[serde(default = "d_duration")]
    pub duration_s: f64,
    /// Time step (s). Default 0.1 Myr.
    #[serde(default = "d_step")]
    pub time_step_s: f64,
    /// Erodibility K (m^(1−2m)/s). Default 2×10⁻⁷ /yr for m = 0.5, chosen
    /// within the range of published values (about 10⁻⁷–10⁻⁴ /yr for m = 0.5,
    /// Stock & Montgomery 1999). It absorbs runoff.
    #[serde(default = "d_k")]
    pub erodibility: f64,
    /// Drainage-area exponent m (slope exponent n = 1). Default 0.5.
    #[serde(default = "d_m")]
    pub area_exponent: f64,
    /// Hack's law, L = c·A^h for the length L of the longest stream draining
    /// area A: c (m^(1−2h)). Default 0.31, Hack's (1957) 1.4 mi·(mi²)^−0.6
    /// in SI. It caps the drainage area of channels where flow on the grid
    /// has not converged; 0 disables the cap (erosion then grows with grid
    /// spacing on unchannelled slopes).
    #[serde(default = "d_hack_c")]
    pub hack_coefficient_m: f64,
    /// Hack's exponent h. Default 0.6 (Hack 1957).
    #[serde(default = "d_hack_h")]
    pub hack_exponent: f64,
    /// Dimensionless deposition coefficient G (Yuan et al. 2019). Default 1,
    /// chosen: with the default K, a river draining 6×10⁶ km² and carrying
    /// 4×10⁸ m³/yr (the Amazon's order) grades to a slope of about 10⁻⁴,
    /// within a factor of a few of the lower Amazon's.
    #[serde(default = "d_g")]
    pub deposition_coefficient: f64,
    /// Fixed-point iterations of the deposition term per step. Default 2.
    #[serde(default = "d_iters")]
    pub deposition_iterations: u32,
    /// Depth below sea level to which sediment fills from river mouths
    /// before diffusing (m). Default 130 m, chosen to match the plate
    /// history's shelf depth (Earth's shelf break, set by glacial lowstands,
    /// which are not modelled).
    #[serde(default = "d_wave")]
    pub wave_base_m: f64,
    /// Amplitude of glacio-eustatic sea-level change (m of water held as ice
    /// over the sea at the lowest stand). Default 0 (no ice ages; climate is
    /// not modelled, so a body's glaciation is an input).
    #[serde(default)]
    pub eustatic_amplitude_m: f64,
    /// Period of the sea-level cycle (s). Default 1 Myr, chosen: Quaternary
    /// cycles are about 0.1 Myr, too short for the default time step; the
    /// period only sets how often rivers alternately cut down and fill. The
    /// run ends at a high stand, so valleys cut at low stands are drowned.
    #[serde(default = "d_eu_period")]
    pub eustatic_period_s: f64,
    /// Marine diffusivity at sea level K0 (m²/s). Default 1000 m²/yr, chosen
    /// (not derived).
    #[serde(default = "d_k0")]
    pub marine_diffusivity_m2_s: f64,
    /// Water depth over which marine diffusivity falls by e, d0 (m).
    /// Default 200 m, chosen.
    #[serde(default = "d_d0")]
    pub marine_diffusivity_depth_m: f64,
    /// Marine diffusivity at depth K_deep (m²/s). Default 10 m²/yr, chosen.
    #[serde(default = "d_kdeep")]
    pub deep_marine_diffusivity_m2_s: f64,
    /// Amplitude of the random initial roughness (m) that lets drainage
    /// networks form on smooth ground. Default 1 m.
    #[serde(default = "d_rough")]
    pub initial_roughness_m: f64,
    /// Hillslope transport coefficient D (m²/s) of the nonlinear creep law
    /// q = D·S/(1 − (S/Sc)²) (volume per unit width). Default 30 cm²/yr:
    /// Roering et al. (1999)'s calibration in the Oregon Coast Range (30 ±
    /// 15 cm²/yr, as quoted by Roering & Gerber 2005). One site's value: D
    /// reflects the disturbance that moves soil (burrowing, roots, frost,
    /// rain splash), so it depends on climate and life, which are not
    /// modelled. 0 turns creep off.
    #[serde(default = "d_hill_d")]
    pub hillslope_diffusivity_m2_s: f64,
    /// Critical hillslope gradient Sc. Steeper ground fails (landslides)
    /// until it stands at Sc. Default 1.27 ± 0.1 (Roering et al. 1999, the
    /// same calibration). It should come from the material's friction
    /// angle and cohesion; that is not modelled yet.
    #[serde(default = "d_sc")]
    pub critical_slope: f64,
    /// Time resolution of the deposited record (s): deposits of the same
    /// origin within one interval join one layer. Default 1 Myr, chosen.
    #[serde(default = "d_layer_interval")]
    pub layer_interval_s: f64,
    /// Thickness of the surface layer whose composition `surface_minerals`
    /// gives (m). Default 1 m, as `core.surface_history`'s.
    #[serde(default = "d_surface_layer")]
    pub surface_layer_m: f64,
    /// Steps between isostatic adjustments. Default 10.
    #[serde(default = "d_rebound")]
    pub rebound_interval_steps: u32,
    /// Water density (kg/m³); must match `core.ocean`'s.
    #[serde(default = "d_rho_w")]
    pub water_density_kg_m3: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_duration() -> f64 {
    30.0 * MYR
}
fn d_step() -> f64 {
    0.1 * MYR
}
fn d_k() -> f64 {
    2e-7 / YR
}
fn d_m() -> f64 {
    0.5
}
fn d_g() -> f64 {
    1.0
}
fn d_hack_c() -> f64 {
    0.31
}
fn d_hack_h() -> f64 {
    0.6
}
fn d_iters() -> u32 {
    2
}
fn d_wave() -> f64 {
    130.0
}
fn d_eu_period() -> f64 {
    1.0 * MYR
}
fn d_k0() -> f64 {
    1000.0 / YR
}
fn d_d0() -> f64 {
    200.0
}
fn d_kdeep() -> f64 {
    10.0 / YR
}
fn d_rough() -> f64 {
    1.0
}
fn d_hill_d() -> f64 {
    30e-4 / YR
}
fn d_sc() -> f64 {
    1.27
}
fn d_layer_interval() -> f64 {
    MYR
}
fn d_surface_layer() -> f64 {
    1.0
}
fn d_rebound() -> u32 {
    10
}
fn d_rho_w() -> f64 {
    1000.0
}

pub struct Landscape {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let bad = |m: String| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    for (name, v) in [
        ("duration_s", p.duration_s),
        ("erodibility", p.erodibility),
        ("deposition_coefficient", p.deposition_coefficient),
        ("wave_base_m", p.wave_base_m),
        ("marine_diffusivity_m2_s", p.marine_diffusivity_m2_s),
        (
            "deep_marine_diffusivity_m2_s",
            p.deep_marine_diffusivity_m2_s,
        ),
        ("initial_roughness_m", p.initial_roughness_m),
        ("eustatic_amplitude_m", p.eustatic_amplitude_m),
        ("hack_coefficient_m", p.hack_coefficient_m),
        ("hillslope_diffusivity_m2_s", p.hillslope_diffusivity_m2_s),
    ] {
        if !(v.is_finite() && v >= 0.0) {
            return bad(format!("{name} must be ≥ 0, got {v}"));
        }
    }
    for (name, v) in [
        ("time_step_s", p.time_step_s),
        ("area_exponent", p.area_exponent),
        ("marine_diffusivity_depth_m", p.marine_diffusivity_depth_m),
        ("eustatic_period_s", p.eustatic_period_s),
        ("hack_exponent", p.hack_exponent),
        ("water_density_kg_m3", p.water_density_kg_m3),
        ("critical_slope", p.critical_slope),
        ("layer_interval_s", p.layer_interval_s),
        ("surface_layer_m", p.surface_layer_m),
    ] {
        if !(v.is_finite() && v > 0.0) {
            return bad(format!("{name} must be positive, got {v}"));
        }
    }
    if p.rebound_interval_steps == 0 {
        return bad("rebound_interval_steps must be at least 1".into());
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Landscape { p, names }))
}

/// Min-heap entry for the priority flood: lowest key first, then lowest cell.
#[derive(Clone, Copy, PartialEq)]
struct Node {
    key: f64,
    cell: u32,
}
impl Eq for Node {}
impl Ord for Node {
    fn cmp(&self, o: &Self) -> Ordering {
        o.key.total_cmp(&self.key).then(o.cell.cmp(&self.cell))
    }
}
impl PartialOrd for Node {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Loaded water volume (m·sr) with sea level `s` (dry frame), and the area
/// below it (sr).
fn water(z: &[f64], areas: &[f64], s: f64, load: f64) -> (f64, f64) {
    let mut v = NeumaierSum::new();
    let mut a = NeumaierSum::new();
    for (e, ar) in z.iter().zip(areas) {
        if *e < s {
            v.add((s - e) * load * ar);
            a.add(*ar);
        }
    }
    (v.value(), a.value())
}

/// Sea level holding `target`, by Newton steps from `start` (the volume is
/// convex and piecewise linear in sea level, so they converge); falls back
/// to bisection.
fn sea_level_from(z: &[f64], areas: &[f64], target: f64, load: f64, start: f64) -> f64 {
    let mut s = start;
    for _ in 0..30 {
        let (v, a) = water(z, areas, s, load);
        if (v - target).abs() <= 1e-12 * target.max(1.0) {
            return s;
        }
        if a <= 0.0 {
            break;
        }
        let next = s + (target - v) / (load * a);
        if (next - s).abs() < 1e-9 {
            return next;
        }
        s = next;
    }
    sea_level(z, areas, target, load).unwrap_or(s)
}

impl Process for Landscape {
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
        let n = |c: &str| self.names.get(c).to_string();
        let global = |c: &str, u: Unit| FieldSpec::new(n(c), FieldKind::Global, u, "");
        vec![
            FieldSpec::scalar(n("elevation_dry"), Unit::meter(), ""),
            FieldSpec::scalar(n("recent_crust_thickening"), Unit::meter(), ""),
            FieldSpec::scalar(n("crust_density"), Unit::density(), ""),
            global("substrate_density", Unit::density()),
            global("elastic_thickness", Unit::meter()),
            global("tectonic_regime", Unit::dimensionless()),
            global("liquid_water", Unit::dimensionless()),
            FieldSpec::new(
                n("column_resurfaced"),
                FieldKind::Layered,
                Unit::meter(),
                "",
            ),
            FieldSpec::new(
                n("surface_material_resurfaced"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                n("surface_minerals_resurfaced"),
                FieldKind::Composition,
                Unit::mass_fraction(),
                "",
            ),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::scalar(
                n("elevation_eroded"),
                Unit::meter(),
                "Dry solid-surface elevation after river erosion, deposition and rebound",
            ),
            FieldSpec::scalar(
                n("eroded_thickness"),
                Unit::meter(),
                "Rock removed by erosion (solid thickness)",
            ),
            FieldSpec::scalar(
                n("sediment_thickness"),
                Unit::meter(),
                "Sediment deposited on land, in lakes and in the sea (solid-equivalent thickness)",
            ),
            FieldSpec::scalar(
                n("drainage_area"),
                Unit::square_meter(),
                "Area draining through each land cell at the end (0 at sea)",
            ),
            FieldSpec::new(
                n("landscape_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Sea level, sediment budget and diagnostics",
            ),
            FieldSpec::new(
                n("column"),
                FieldKind::Layered,
                Unit::meter(),
                "Layers above the Moho, bottom first: the column received, less what was eroded from its top, then the deposits of rivers, lakes, the sea and hillslopes, with their formation times",
            ),
            FieldSpec::new(
                n("surface_material"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Bedrock under any loose cover (sediment, regolith), after erosion",
            ),
            FieldSpec::new(
                n("surface_minerals"),
                FieldKind::Composition,
                Unit::mass_fraction(),
                "Minerals of the surface layer, sediment included",
            ),
        ]
    }
    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        vec![ConservationLaw::ScalarBalance {
            input: self.names.get("eroded_thickness").into(),
            terms: vec![(self.names.get("sediment_thickness").into(), 1.0)],
            rel_tolerance: 1e-9,
        }]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let nm = |c: &str| self.names.get(c);
        let z0 = inputs.scalar(nm("elevation_dry"))?;
        let thickening = inputs.scalar(nm("recent_crust_thickening"))?;
        let rho_c = inputs.scalar(nm("crust_density"))?;
        let rho_s = inputs.number(nm("substrate_density"))?;
        let te = inputs.number(nm("elastic_thickness"))?;
        let regime = inputs.text(nm("tectonic_regime"))?;
        let liquid = inputs.number(nm("liquid_water"))? > 0.5;
        let column_in = inputs.layered(nm("column_resurfaced"))?;
        let material_in = inputs.categorical(nm("surface_material_resurfaced"))?;
        let minerals_in = inputs.composition(nm("surface_minerals_resurfaced"))?;
        let p = &self.p;
        let n = z0.len();
        let water_m = ctx.planet.hydrosphere.water_gel_m;
        let steps = (p.duration_s / p.time_step_s).round() as usize;
        let reason = if !liquid {
            Some("no stable liquid water at the surface")
        } else if regime == "ice_shell" {
            Some("water lies beneath the ice shell")
        } else if water_m <= 0.0 {
            Some("no water")
        } else if steps == 0 || p.erodibility <= 0.0 {
            Some("switched off (no duration or no erodibility)")
        } else {
            None
        };
        if let Some(reason) = reason {
            let info = serde_json::json!({ "active": false, "reason": reason });
            return Ok(vec![
                FieldData::Scalar(z0.to_vec()),
                FieldData::Scalar(vec![0.0; n]),
                FieldData::Scalar(vec![0.0; n]),
                FieldData::Scalar(vec![0.0; n]),
                FieldData::Global(GlobalValue::Record(info)),
                FieldData::Layered(column_in.clone()),
                FieldData::Categorical(material_in.clone()),
                FieldData::Composition(minerals_in.clone()),
            ]);
        }
        if rho_s <= p.water_density_kg_m3 {
            return Err(ProcessError::Failed(format!(
                "{TYPE_NAME}: substrate density {rho_s} kg/m³ is not above water density"
            )));
        }
        let g = ctx.grid;
        let r = ctx.radius_m();
        let areas = g.areas();
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let faces = g.face_lengths();
        let dists = g.center_distances();
        let a_m2: Vec<f64> = areas.iter().map(|a| a * r * r).collect();
        let total = crate::math::stable_sum(areas.iter().copied());
        let load = rho_s / (rho_s - p.water_density_kg_m3);
        let target = water_m * total;
        let dt = p.time_step_s;
        let gravity = ctx.planet.surface_gravity_m_s2();
        let (young, poisson) = default_elastic_moduli();
        let alpha = flexural_parameter(young, poisson, te, rho_s, gravity);

        // Tectonic uplift over the run: the crust tectonics added over the
        // same stretch (Airy, flexurally smoothed like the rebound). The run
        // starts from the surface without it and adds it at a steady rate.
        let root: Vec<f64> = (0..n)
            .map(|c| -(rho_s - rho_c[c]) * thickening[c])
            .collect();
        let uplift = rebound(g, r, &root, alpha, rho_s)?;
        let uplift_rate: Vec<f64> = uplift.iter().map(|u| u / (steps as f64 * dt)).collect();
        // Initial roughness: white noise, deterministic per cell.
        let seed = crate::rng::derive_seed(ctx.seed, "landscape-roughness");
        let mut z: Vec<f64> = (0..n)
            .map(|c| {
                let u = (crate::rng::mix64(seed ^ crate::rng::mix64(c as u64)) >> 11) as f64
                    / (1u64 << 53) as f64;
                z0[c] - uplift[c] + p.initial_roughness_m * (u - 0.5)
            })
            .collect();
        let mut eroded = vec![0.0f64; n];
        let mut sediment = vec![0.0f64; n];
        let mut load_change = vec![0.0f64; n]; // kg/m², since the last rebound
        let mut qin = vec![0.0f64; n]; // m³/s arriving from upstream
        let mut drainage = vec![0.0f64; n];
        let (mut eroded_mass, mut eroded_volume) = (0.0f64, 0.0f64);
        let mut sea = sea_level(&z, areas, target, load)
            .ok_or_else(|| ProcessError::Failed(format!("{TYPE_NAME}: no sea level")))?;
        let sea_start = sea;
        let mut sea_min = sea;
        let mut stamp = vec![0u32; n];
        let mut stamp_now = 0u32;
        // Sea area at the start (sr): water held as ice is taken from it.
        let sea_area: f64 = z
            .iter()
            .zip(areas)
            .filter(|(e, _)| **e < sea)
            .map(|(_, a)| a)
            .sum();
        let mut budget = Budget::default();
        let mut hill_moved = NeumaierSum::default();
        // The column under each cell; ground below it is the substrate
        // member, if the column has one (a label starting `mantle:`).
        let substrate = column_in
            .members
            .iter()
            .position(|m| m.label.starts_with("mantle:"));
        let mut strata = Strata::new(column_in, substrate);
        let e = strata.members();
        let mut removed = vec![0.0f64; e];
        let mut tmp = vec![0.0f64; e];
        let mut qc = vec![0.0f64; n * e]; // member volume rates arriving (m³/s)
        let mut dep = vec![0.0f64; n * e]; // composition of each cell's deposit
        let mut top: Vec<f64> = Vec::new(); // composition of what cells lose
        let mut gain_comp: Vec<f64> = Vec::new(); // member amounts cells gain
        // Every change of height goes through a ledger (see `Ledger`).
        macro_rules! ledger {
            ($t:expr, $b:expr) => {
                Ledger {
                    z: &mut z,
                    sediment: &mut sediment,
                    eroded: &mut eroded,
                    load_change: &mut load_change,
                    eroded_mass: &mut eroded_mass,
                    eroded_volume: &mut eroded_volume,
                    budget: &mut budget,
                    strata: &mut strata,
                    time_bp: $t,
                    bin: $b,
                    removed: &mut removed,
                }
            };
        }
        let mut landslide_moved = NeumaierSum::default();

        // Marine diffusion substeps (explicit; κ dt Σ(face/dist)/area ≤ 0.4).
        let worst = (0..n)
            .map(|c| {
                let s: f64 = (off[c] as usize..off[c + 1] as usize)
                    .map(|k| faces[k] / dists[k])
                    .sum();
                s / areas[c]
            })
            .fold(0.0, f64::max);
        let k_max = (p.marine_diffusivity_m2_s + p.deep_marine_diffusivity_m2_s) / (r * r);
        let marine_subs = ((k_max * dt * worst / 0.4).ceil() as usize).max(1);
        // Hillslope creep substeps, for the largest coefficient used (the
        // nonlinear term is capped at S = HILL_CAP·Sc).
        let hill_max = p.hillslope_diffusivity_m2_s / (1.0 - HILL_CAP * HILL_CAP) / (r * r);
        let hill_subs = ((hill_max * dt * worst / 0.4).ceil() as usize).max(1);

        for step in 0..steps {
            // Time of this step's deposits (s before the end) and their bin.
            let time_bp = (steps - 1 - step) as f64 * dt;
            let bin = (step as f64 * dt / p.layer_interval_s).floor() as u32;
            for c in 0..n {
                z[c] += uplift_rate[c] * dt;
            }
            // Glacio-eustasy: water held as ice, `eustatic_amplitude_m` over
            // the sea at the lowest, highest (none held) at the end.
            let t_left = (steps - step - 1) as f64 * dt;
            let held = p.eustatic_amplitude_m
                * 0.5
                * (1.0 - (2.0 * std::f64::consts::PI * t_left / p.eustatic_period_s).cos());
            sea = sea_level_from(&z, areas, target - held * sea_area, load, sea);
            sea_min = sea_min.min(sea);
            let ocean: Vec<bool> = z.iter().map(|&e| e < sea).collect();

            // Priority flood from the coast: fill level and flood parent.
            let mut fill = z.clone();
            let mut parent = vec![u32::MAX; n];
            let mut done = ocean.clone();
            let mut heap = BinaryHeap::new();
            for c in 0..n {
                if ocean[c] {
                    continue;
                }
                let ns = &nb[off[c] as usize..off[c + 1] as usize];
                if let Some(&m) = ns
                    .iter()
                    .filter(|&&m| ocean[m as usize])
                    .min_by(|&&a, &&b| z[a as usize].total_cmp(&z[b as usize]).then(a.cmp(&b)))
                {
                    parent[c] = m;
                    done[c] = true;
                    heap.push(Node {
                        key: z[c],
                        cell: c as u32,
                    });
                }
            }
            while let Some(Node { cell, .. }) = heap.pop() {
                let c = cell as usize;
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let m = m as usize;
                    if done[m] {
                        continue;
                    }
                    done[m] = true;
                    fill[m] = fill[m].max(fill[c]);
                    parent[m] = cell;
                    heap.push(Node {
                        key: fill[m],
                        cell: m as u32,
                    });
                }
            }
            // Receivers: steepest descent on the filled surface; the flood
            // parent across flats. Strictly lower, or earlier in the flood,
            // so the graph has no cycles.
            let key = |c: usize| if ocean[c] { z[c] } else { fill[c] };
            let mut rcv = vec![u32::MAX; n];
            let mut rlen = vec![0.0f64; n];
            for c in 0..n {
                if ocean[c] {
                    continue;
                }
                let mut best: Option<(f64, usize)> = None;
                for k in off[c] as usize..off[c + 1] as usize {
                    let m = nb[k] as usize;
                    if key(m) < fill[c] {
                        let s = (fill[c] - key(m)) / dists[k];
                        if best.is_none_or(|(b, _)| s > b) {
                            best = Some((s, k));
                        }
                    }
                }
                let k = match best {
                    Some((_, k)) => k,
                    None => {
                        let pc = parent[c];
                        if pc == u32::MAX {
                            continue; // unreachable from the sea
                        }
                        (off[c] as usize..off[c + 1] as usize)
                            .find(|&k| nb[k] == pc)
                            .expect("parent is a neighbour")
                    }
                };
                rcv[c] = nb[k];
                rlen[c] = dists[k] * r;
            }
            let lake: Vec<bool> = (0..n).map(|c| !ocean[c] && fill[c] > z[c]).collect();
            // Stack: base-level first, then up the donor tree.
            let mut donors: Vec<Vec<u32>> = vec![Vec::new(); n];
            let mut stack: Vec<u32> = Vec::with_capacity(n);
            #[allow(clippy::needless_range_loop)] // several parallel arrays
            for c in 0..n {
                if rcv[c] == u32::MAX {
                    continue;
                }
                let rc = rcv[c] as usize;
                if ocean[rc] {
                    stack.push(c as u32);
                } else {
                    donors[rc].push(c as u32);
                }
            }
            let mut i = 0;
            while i < stack.len() {
                let c = stack[i] as usize;
                i += 1;
                stack.extend_from_slice(&donors[c]);
            }
            // Drainage area, and the longest flow path into each cell.
            let mut area = vec![0.0f64; n];
            let mut path_in = vec![0.0f64; n];
            for &c in stack.iter().rev() {
                let c = c as usize;
                area[c] += a_m2[c];
                let rc = rcv[c] as usize;
                if !ocean[rc] {
                    area[rc] += area[c];
                    path_in[rc] = path_in[rc].max(path_in[c] + rlen[c]);
                }
            }
            // Drainage area of the channel at each cell's centre: what drains
            // in plus half its own area (finite volume), but no more than
            // Hack's law allows for the flow path's length. Where flow on the
            // grid has not converged (a cell-wide strip down a slope), the
            // strip holds several sub-grid channels, each draining about the
            // Hack area; otherwise erosion would grow with the grid spacing.
            let channel_area: Vec<f64> = (0..n)
                .map(|c| {
                    let a = area[c] - 0.5 * a_m2[c];
                    if p.hack_coefficient_m > 0.0 {
                        let length = path_in[c] + 0.5 * rlen[c];
                        a.min((length / p.hack_coefficient_m).powf(1.0 / p.hack_exponent))
                    } else {
                        a
                    }
                })
                .collect();

            // Erosion and deposition (implicit in receiver order), with the
            // deposition term from the previous iteration's flux.
            let mut h = z.clone();
            // Mouths: (sea cell, volume, start of its member volumes in
            // `mouth_comp`).
            let mut mouth: Vec<(u32, f64, usize)> = Vec::new();
            let mut mouth_comp: Vec<f64> = Vec::new();
            for iteration in 0..=p.deposition_iterations {
                for &c in &stack {
                    let c = c as usize;
                    if lake[c] {
                        h[c] = z[c];
                        continue;
                    }
                    let rc = rcv[c] as usize;
                    let hr = h[rc];
                    // Deposition depends on Qs/A, which splitting the flow
                    // among channels leaves unchanged.
                    let a_mid = area[c] - 0.5 * a_m2[c];
                    let dep = p.deposition_coefficient * qin[c] / a_mid * dt;
                    let f = p.erodibility * dt * channel_area[c].powf(p.area_exponent) / rlen[c];
                    h[c] = if z[c] + dep > hr {
                        (z[c] + dep + f * hr) / (1.0 + f)
                    } else {
                        z[c] + dep
                    };
                }
                // Fluxes from the new heights, upstream first; deposition
                // limited to what arrives. The last iteration also carries
                // composition: what arrives, plus what is eroded here (the
                // top of the cell's column), and deposits take the mixture
                // that arrives.
                let mut q = vec![0.0f64; n];
                let last = iteration == p.deposition_iterations;
                if last {
                    qc.iter_mut().for_each(|x| *x = 0.0);
                }
                for &c in stack.iter().rev() {
                    let c = c as usize;
                    let arriving = q[c];
                    let (out, eroding) = if lake[c] {
                        let room = (fill[c] - z[c]) * a_m2[c];
                        let d = (arriving * dt).min(room);
                        h[c] = z[c] + d / a_m2[c];
                        // (Clamped: a full lake can round to a tiny
                        // negative outflow.)
                        ((arriving - d / dt).max(0.0), false)
                    } else {
                        let out = arriving + (z[c] - h[c]) * a_m2[c] / dt;
                        if out < 0.0 {
                            h[c] = z[c] + arriving * dt / a_m2[c];
                            (0.0, false)
                        } else {
                            (out, h[c] < z[c])
                        }
                    };
                    let rc = rcv[c] as usize;
                    if last {
                        let (ci, di) = (c * e, c * e);
                        if eroding {
                            tmp.iter_mut().for_each(|x| *x = 0.0);
                            strata.peek_top(c, z[c] - h[c], &mut tmp);
                            for m in 0..e {
                                qc[ci + m] += tmp[m] * a_m2[c] / dt;
                                dep[di + m] = 0.0;
                            }
                        } else {
                            // Any deposit is what arrives; the rest passes
                            // on in the same proportions.
                            let keep = if arriving > 0.0 { out / arriving } else { 0.0 };
                            for m in 0..e {
                                let x = qc[ci + m];
                                dep[di + m] = if arriving > 0.0 { x / arriving } else { 0.0 };
                                qc[ci + m] = x * keep;
                            }
                        }
                        if ocean[rc] {
                            if out > 0.0 {
                                mouth.push((rc as u32, out * dt, mouth_comp.len()));
                                mouth_comp.extend(qc[ci..ci + e].iter().map(|x| x * dt));
                            }
                        } else {
                            for m in 0..e {
                                let x = qc[ci + m];
                                qc[rc * e + m] += x;
                            }
                        }
                    }
                    if !ocean[rc] {
                        q[rc] += out;
                    }
                }
                qin = q;
            }
            // Commit land changes.
            {
                let mut led = ledger!(time_bp, bin);
                for &c in &stack {
                    let c = c as usize;
                    let kind = if lake[c] {
                        Deposit::Lacustrine
                    } else {
                        Deposit::Fluvial
                    };
                    led.change_to(c, h[c], kind, rho_c[c], a_m2[c], &dep[c * e..(c + 1) * e]);
                }
            }
            drainage = area;

            // Hillslopes: nonlinear creep between land cells and from land
            // into the sea, then failure of any slope steeper than Sc.
            if p.hillslope_diffusivity_m2_s > 0.0 {
                let hs = dt / hill_subs as f64;
                let d0 = p.hillslope_diffusivity_m2_s;
                for _ in 0..hill_subs {
                    let loss = creep_loss(g, r, &z, &ocean, d0, p.critical_slope, hs);
                    top_fractions(&strata, &loss, e, &mut top);
                    let gain = creep_gains(
                        g,
                        r,
                        &z,
                        &ocean,
                        d0,
                        p.critical_slope,
                        hs,
                        &top,
                        e,
                        &mut gain_comp,
                    );
                    let mut led = ledger!(time_bp, bin);
                    for c in 0..n {
                        if loss[c] > 0.0 {
                            hill_moved.add(loss[c] * a_m2[c]);
                            let zc = led.z[c];
                            led.change_to(
                                c,
                                zc - loss[c],
                                Deposit::Hillslope,
                                rho_c[c],
                                a_m2[c],
                                &[],
                            );
                        }
                    }
                    for c in 0..n {
                        if gain[c] > 0.0 {
                            let kind = deposit_kind(ocean[c], lake[c]);
                            let zc = led.z[c];
                            let comp = &gain_comp[c * e..(c + 1) * e];
                            led.change_to(c, zc + gain[c], kind, rho_c[c], a_m2[c], comp);
                        }
                    }
                }
            }
            landslide_moved.add(fail_steep_slopes(
                g,
                r,
                p.critical_slope,
                &ocean,
                &lake,
                rho_c,
                &a_m2,
                &mut ledger!(time_bp, bin),
            ));

            // Sediment into the sea: from each mouth it runs down the
            // steepest sea floor, filling each cell to the wave base before
            // moving on (deltas and fans build along their paths). Across
            // ground already at the wave base it crosses to the nearest cell
            // with room. If the connected sea is full, the rest stays where
            // it is.
            let floor = sea - p.wave_base_m / load;
            mouth.sort_by_key(|m| m.0);
            let mut queue: VecDeque<usize> = VecDeque::new();
            for (start, mut volume, ci) in mouth {
                let comp = &mouth_comp[ci..ci + e];
                let mut c = start as usize;
                for _ in 0..n {
                    let room = ((floor - z[c]) * a_m2[c]).max(0.0);
                    let take = room.min(volume);
                    if take > 0.0 {
                        let dh = take / a_m2[c];
                        let zc = z[c];
                        ledger!(time_bp, bin).change_to(
                            c,
                            zc + dh,
                            Deposit::Marine,
                            rho_c[c],
                            a_m2[c],
                            comp,
                        );
                        volume -= take;
                    }
                    if volume <= 0.0 {
                        break;
                    }
                    // Downslope, or else across full ground to room.
                    let mut next = nb[off[c] as usize..off[c + 1] as usize]
                        .iter()
                        .map(|&m| m as usize)
                        .filter(|&m| z[m] < sea && z[m] < z[c])
                        .min_by(|&a, &b| z[a].total_cmp(&z[b]).then(a.cmp(&b)));
                    if next.is_none() {
                        stamp_now += 1;
                        stamp[c] = stamp_now;
                        queue.clear();
                        queue.push_back(c);
                        while let Some(k) = queue.pop_front() {
                            if z[k] < floor {
                                next = Some(k);
                                break;
                            }
                            for &m in &nb[off[k] as usize..off[k + 1] as usize] {
                                let m = m as usize;
                                if stamp[m] != stamp_now && z[m] < sea {
                                    stamp[m] = stamp_now;
                                    queue.push_back(m);
                                }
                            }
                        }
                    }
                    match next {
                        Some(m) => c = m,
                        None => break,
                    }
                }
                if volume > 0.0 {
                    // The connected sea is full to the wave base.
                    let dh = volume / a_m2[c];
                    let zc = z[c];
                    ledger!(time_bp, bin).change_to(
                        c,
                        zc + dh,
                        Deposit::Marine,
                        rho_c[c],
                        a_m2[c],
                        comp,
                    );
                }
            }

            // Marine diffusion of sediment.
            let hs = dt / marine_subs as f64;
            for _ in 0..marine_subs {
                let sea_now = sea;
                let kappa = |e: f64| {
                    let d = ((sea_now - e) * load).max(0.0);
                    (p.marine_diffusivity_m2_s * (-d / p.marine_diffusivity_depth_m).exp()
                        + p.deep_marine_diffusivity_m2_s)
                        / (r * r)
                };
                let wet = |c: usize| z[c] < sea_now;
                // Volume (m·sr) each cell would send downslope.
                let outgoing: Vec<f64> = (0..n)
                    .into_par_iter()
                    .map(|c| {
                        if !wet(c) || sediment[c] <= 0.0 {
                            return 0.0;
                        }
                        let mut s = 0.0;
                        for k in off[c] as usize..off[c + 1] as usize {
                            let m = nb[k] as usize;
                            if wet(m) && z[m] < z[c] {
                                s += kappa(z[c]) * faces[k] / dists[k] * (z[c] - z[m]) * hs;
                            }
                        }
                        s
                    })
                    .collect();
                let limit: Vec<f64> = (0..n)
                    .map(|c| {
                        if outgoing[c] > 0.0 {
                            (sediment[c] * areas[c] / outgoing[c]).min(1.0)
                        } else {
                            0.0
                        }
                    })
                    .collect();
                // Each cell exports the top of its sediment; what it gains is
                // the mixture its uphill neighbours export.
                let loss: Vec<f64> = (0..n)
                    .map(|c| (limit[c] * outgoing[c] / areas[c]).min(sediment[c]))
                    .collect();
                top_fractions(&strata, &loss, e, &mut top);
                gain_comp.resize(n * e, 0.0);
                let gain: Vec<f64> = gain_comp
                    .par_chunks_mut(e)
                    .enumerate()
                    .map(|(c, comp)| {
                        let mut v = 0.0;
                        comp.iter_mut().for_each(|x| *x = 0.0);
                        if wet(c) {
                            for k in off[c] as usize..off[c + 1] as usize {
                                let m = nb[k] as usize;
                                if wet(m) && z[m] > z[c] && limit[m] > 0.0 {
                                    let x = limit[m] * kappa(z[m]) * faces[k] / dists[k]
                                        * (z[m] - z[c])
                                        * hs
                                        / areas[c];
                                    v += x;
                                    for (o, f) in comp.iter_mut().zip(&top[m * e..(m + 1) * e]) {
                                        *o += x * f;
                                    }
                                }
                            }
                        }
                        v
                    })
                    .collect();
                let mut led = ledger!(time_bp, bin);
                for c in 0..n {
                    if loss[c] > 0.0 {
                        let zc = led.z[c];
                        led.change_to(c, zc - loss[c], Deposit::Marine, rho_c[c], a_m2[c], &[]);
                    }
                }
                for c in 0..n {
                    if gain[c] > 0.0 {
                        let zc = led.z[c];
                        let comp = &gain_comp[c * e..(c + 1) * e];
                        led.change_to(c, zc + gain[c], Deposit::Marine, rho_c[c], a_m2[c], comp);
                    }
                }
            }

            // Isostatic adjustment.
            if (step + 1) % p.rebound_interval_steps as usize == 0 || step + 1 == steps {
                let w = rebound(g, r, &load_change, alpha, rho_s)?;
                for c in 0..n {
                    z[c] += w[c];
                }
                budget
                    .rebound_abs
                    .add(w.iter().zip(&a_m2).map(|(x, a)| x.abs() * a).sum::<f64>());
                load_change.iter_mut().for_each(|x| *x = 0.0);
            }
        }
        sea = sea_level_from(&z, areas, target, load, sea);
        let mut rate_max = 0.0f64;
        for e in &eroded {
            rate_max = rate_max.max(e / p.duration_s * MYR);
        }
        // Composition budget: what the deposits hold at the end, per member,
        // against what was eroded (rock below the column counted as the
        // substrate member).
        let deposited = strata.deposit_volumes(&a_m2);
        let eroded_members: Vec<f64> = strata.eroded.iter().map(|x| x.value()).collect();
        let member_mismatch = deposited
            .iter()
            .zip(&eroded_members)
            .map(|(d, e)| (d - e).abs())
            .fold(0.0, f64::max)
            / eroded_members.iter().sum::<f64>().max(1e-300);
        let below_column = strata.below_column.value();
        let unassigned = strata.unassigned.value();
        let cut: Vec<f64> = (0..n).map(|c| strata.cut(c)).collect();
        let changed: Vec<bool> = (0..n)
            .map(|c| cut[c] > 0.0 || strata.has_deposits(c))
            .collect();
        let column = strata.into_field();
        let (material_out, minerals_out) = surface_outputs(
            &column,
            &changed,
            &cut,
            material_in,
            minerals_in,
            ctx.materials,
            p.surface_layer_m,
            substrate,
        )?;
        let member_map = |v: &[f64]| -> serde_json::Map<String, serde_json::Value> {
            column
                .members
                .iter()
                .zip(v)
                .map(|(m, x)| (m.label.clone(), serde_json::json!(x)))
                .collect()
        };
        let first_deposit = column_in.origins.len() as u16;
        let deposit_layers: Vec<usize> = (0..n)
            .map(|c| {
                column
                    .layers(c)
                    .filter(|l| l.origin >= first_deposit)
                    .count()
            })
            .collect();
        let info = serde_json::json!({
            "active": true,
            "steps": steps,
            "duration_s": steps as f64 * dt,
            "sea_level_dry_start_m": sea_start,
            "sea_level_dry_end_m": sea,
            "sea_level_dry_lowest_m": sea_min,
            "flexural_parameter_m": alpha,
            "tectonic_uplift_m3": uplift.iter().zip(&a_m2).map(|(u, a)| u.max(0.0) * a).sum::<f64>(),
            "marine_substeps": marine_subs,
            "hillslope_substeps": hill_subs,
            "hillslope_creep_m3": hill_moved.value(),
            "landslide_m3": landslide_moved.value(),
            "rock_eroded_m3": budget.rock_eroded.value(),
            "net_land_deposit_m3": budget.land_net.value(),
            "net_lake_deposit_m3": budget.lake_net.value(),
            "sediment_to_sea_m3": budget.marine.value(),
            "max_mean_erosion_rate_m_per_myr": rate_max,
            "rebound_abs_m3": budget.rebound_abs.value(),
            "member_eroded_m3": member_map(&eroded_members),
            "member_deposited_m3": member_map(&deposited),
            "member_budget_relative_mismatch": member_mismatch,
            "eroded_below_column_m3": below_column,
            "eroded_unassigned_m3": unassigned,
            "deposited_without_composition_m3": budget.uncomposed.value(),
            "layer_interval_s": p.layer_interval_s,
            "deposit_layers_mean": deposit_layers.iter().sum::<usize>() as f64 / n as f64,
            "deposit_layers_max": deposit_layers.iter().copied().max().unwrap_or(0),
            "column_layers": column.layer_count(),
        });
        Ok(vec![
            FieldData::Scalar(z),
            FieldData::Scalar(eroded),
            FieldData::Scalar(sediment),
            FieldData::Scalar(drainage),
            FieldData::Global(GlobalValue::Record(info)),
            FieldData::Layered(column),
            FieldData::Categorical(material_out),
            FieldData::Composition(minerals_out),
        ])
    }
}

#[derive(Default)]
struct Budget {
    rock_eroded: NeumaierSum,
    land_net: NeumaierSum,
    lake_net: NeumaierSum,
    marine: NeumaierSum,
    rebound_abs: NeumaierSum,
    /// Material deposited with no composition carried (rounding slivers).
    uncomposed: NeumaierSum,
}

/// Surface material and minerals after the landscape stage. Cells nothing
/// touched keep their inputs exactly. Elsewhere `surface_minerals` is the
/// top `layer_m` of the final column (sediment included), and where rock
/// was eroded `surface_material` names the material with the largest share
/// of the top inherited layer (the bedrock under any deposits), or the
/// substrate where the column was eroded through.
#[allow(clippy::too_many_arguments)]
fn surface_outputs(
    column: &crate::field::LayeredField,
    changed: &[bool],
    cut: &[f64],
    material_in: &CategoricalField,
    minerals_in: &CompositionField,
    db: &crate::material::MaterialDatabase,
    layer_m: f64,
    substrate: Option<usize>,
) -> Result<(CategoricalField, CompositionField), ProcessError> {
    let n = changed.len();
    let fail = |m: String| ProcessError::Failed(format!("{TYPE_NAME}: {m}"));
    let mut legend = minerals_in.legend.clone();
    let mut union = std::collections::BTreeSet::new();
    for m in &column.members {
        let mat = db.material(&m.material).ok_or_else(|| {
            fail(format!(
                "column member material '{}' is unknown",
                m.material
            ))
        })?;
        for k in mat.def.minerals.keys() {
            union.insert(k.clone());
            if !legend.contains(k) {
                legend.push(k.clone());
            }
        }
    }
    let slots = minerals_in.slots.max(union.len());
    let id_of = |k: &str| legend.iter().position(|l| l == k).expect("in legend") as u16;
    let mut minerals = CompositionField::new(n, slots, legend.clone());
    let mut labels = material_in.labels.clone();
    let mut values = material_in.values.clone();
    let first_deposit = column.origins.len() - strata::ORIGIN_LABELS.len();
    let e = column.members.len();
    let label_of = |labels: &mut Vec<String>, id: &str| -> u32 {
        match labels.iter().position(|l| l == id) {
            Some(i) => i as u32,
            None => {
                labels.push(id.to_string());
                (labels.len() - 1) as u32
            }
        }
    };
    for c in 0..n {
        let parts: Vec<(u16, f64)> = if changed[c] {
            let mut v = vec![0.0; e];
            column.sample_top(c, layer_m, &mut v);
            match column.minerals_of(&v, db) {
                Some(mix) => mix.iter().map(|(k, f)| (id_of(k), *f)).collect(),
                None => minerals_in.cell(c).collect(),
            }
        } else {
            minerals_in.cell(c).collect()
        };
        minerals
            .set_cell(c, &parts)
            .map_err(|err| fail(format!("surface minerals at cell {c}: {err}")))?;
        if cut[c] > 0.0 {
            let top = column
                .layers(c)
                .rev()
                .find(|l| (l.origin as usize) < first_deposit);
            let member = match top {
                Some(l) => (0..e)
                    .max_by(|&a, &b| l.fractions[a].total_cmp(&l.fractions[b]).then(b.cmp(&a))),
                None => substrate,
            };
            if let Some(m) = member {
                values[c] = label_of(&mut labels, &column.members[m].material);
            }
        }
    }
    Ok((CategoricalField { values, labels }, minerals))
}

/// Creep's nonlinear term is evaluated at no more than this share of the
/// critical slope (the flux would diverge at Sc); steeper ground fails.
const HILL_CAP: f64 = 0.95;

/// What adds material to a cell: where it is counted in the budget and
/// what origin its deposit layer records.
#[derive(Clone, Copy)]
enum Deposit {
    Fluvial,
    Lacustrine,
    Marine,
    Hillslope,
}

impl Deposit {
    fn origin(self) -> Origin {
        match self {
            Deposit::Fluvial => Origin::Fluvial,
            Deposit::Lacustrine => Origin::Lacustrine,
            Deposit::Marine => Origin::Marine,
            Deposit::Hillslope => Origin::Hillslope,
        }
    }
}

/// Hillslope material arriving at a cell: marine in the sea, lacustrine in
/// a lake, a hillslope deposit on land.
fn deposit_kind(ocean: bool, lake: bool) -> Deposit {
    if ocean {
        Deposit::Marine
    } else if lake {
        Deposit::Lacustrine
    } else {
        Deposit::Hillslope
    }
}

/// The surface and what is kept in step with it: every change of height
/// goes through here so eroded rock, sediment, the column and its deposits,
/// the load change, the mean density of deposits and the volume budget stay
/// consistent.
struct Ledger<'a, 'b> {
    z: &'a mut [f64],
    sediment: &'a mut [f64],
    eroded: &'a mut [f64],
    load_change: &'a mut [f64],
    eroded_mass: &'a mut f64,
    eroded_volume: &'a mut f64,
    budget: &'a mut Budget,
    strata: &'a mut Strata<'b>,
    /// Formation time (s before present) and bin of deposits made now.
    time_bp: f64,
    bin: u32,
    /// Member thicknesses removed by the last lowering.
    removed: &'a mut Vec<f64>,
}

impl Ledger<'_, '_> {
    /// Density of deposits: the mean of the rock eroded so far (or the
    /// local crust's before any).
    fn deposit_density(&self, rho_local: f64) -> f64 {
        if *self.eroded_volume > 0.0 {
            *self.eroded_mass / *self.eroded_volume
        } else {
            rho_local
        }
    }

    /// Set cell `c` to height `new`. Lowering takes the youngest deposits
    /// first, then rock (`rho_c`, area `a` m²); what it took, per member, is
    /// left in `removed`. Raising adds a deposit of composition `comp`
    /// (member amounts, any positive scale), counted and labelled as `kind`.
    fn change_to(&mut self, c: usize, new: f64, kind: Deposit, rho_c: f64, a: f64, comp: &[f64]) {
        let dh = new - self.z[c];
        if dh < 0.0 {
            let from_sediment = self.sediment[c].min(-dh);
            let rock = -dh - from_sediment;
            self.sediment[c] -= from_sediment;
            self.eroded[c] += rock;
            let rho_dep = self.deposit_density(rho_c);
            self.load_change[c] -= rho_c * rock + rho_dep * from_sediment;
            *self.eroded_mass += rho_c * rock * a;
            *self.eroded_volume += rock * a;
            self.budget.rock_eroded.add(rock * a);
            // Re-eroded sediment leaves the deposits it was counted in:
            // marine transport moves marine deposits; anything else counts
            // against land (including shelves exposed at a low stand).
            match kind {
                Deposit::Marine => self.budget.marine.add(-from_sediment * a),
                _ => self.budget.land_net.add(-from_sediment * a),
            }
            self.removed.iter_mut().for_each(|x| *x = 0.0);
            self.strata.remove_top(c, -dh, a, self.removed);
        } else if dh > 0.0 {
            self.sediment[c] += dh;
            let rho_dep = self.deposit_density(rho_c);
            self.load_change[c] += rho_dep * dh;
            match kind {
                Deposit::Fluvial | Deposit::Hillslope => self.budget.land_net.add(dh * a),
                Deposit::Lacustrine => self.budget.lake_net.add(dh * a),
                Deposit::Marine => self.budget.marine.add(dh * a),
            }
            if comp.iter().sum::<f64>() > 0.0 {
                self.strata
                    .add_top(c, dh, comp, kind.origin(), self.bin, self.time_bp);
            } else {
                // No composition given for material that arrived: it can
                // only be a rounding sliver; take the cell's own top.
                let mut own = vec![0.0; self.strata.members()];
                self.strata.peek_top(c, dh, &mut own);
                self.strata
                    .add_top(c, dh, &own, kind.origin(), self.bin, self.time_bp);
                self.budget.uncomposed.add(dh * a);
            }
        } else {
            return;
        }
        self.z[c] = new;
    }
}

/// Composition (fractions over `e` members) of the top `loss[c]` metres of
/// every cell that loses material; zero elsewhere.
fn top_fractions(strata: &Strata, loss: &[f64], e: usize, out: &mut Vec<f64>) {
    out.resize(loss.len() * e, 0.0);
    out.par_chunks_mut(e).enumerate().for_each(|(c, o)| {
        o.iter_mut().for_each(|x| *x = 0.0);
        if loss[c] > 0.0 {
            strata.peek_top(c, loss[c], o);
            let t: f64 = o.iter().sum();
            if t > 0.0 {
                o.iter_mut().for_each(|x| *x /= t);
            }
        }
    });
}

/// Creep across one face from the higher cell to the lower, for a height
/// difference `dz` > 0, as volume per time in units of sphere radius² (sr·m
/// per s): D·S/(1 − (S/Sc)²) × face length, with S/Sc capped at `HILL_CAP`.
fn creep_face(dz: f64, dist: f64, face: f64, r: f64, d_sr: f64, sc: f64) -> f64 {
    let ratio = (dz / (dist * r) / sc).min(HILL_CAP);
    d_sr / (1.0 - ratio * ratio) * face / dist * dz
}

/// Thickness (m) each cell loses to lower neighbours by creep over `dt`.
/// Faces between two sea cells carry nothing (marine transport is separate).
fn creep_loss(
    g: &dyn crate::grid::SphereGrid,
    r: f64,
    z: &[f64],
    ocean: &[bool],
    d: f64,
    sc: f64,
    dt: f64,
) -> Vec<f64> {
    let (off, nb, faces, dists, areas) = (
        g.neighbor_offsets(),
        g.neighbor_indices(),
        g.face_lengths(),
        g.center_distances(),
        g.areas(),
    );
    let d_sr = d / (r * r);
    (0..z.len())
        .into_par_iter()
        .map(|c| {
            let mut v = 0.0;
            for k in off[c] as usize..off[c + 1] as usize {
                let m = nb[k] as usize;
                if (ocean[c] && ocean[m]) || z[m] >= z[c] {
                    continue;
                }
                v += creep_face(z[c] - z[m], dists[k], faces[k], r, d_sr, sc);
            }
            v * dt / areas[c]
        })
        .collect()
}

/// Thickness (m) each cell gains from higher neighbours by creep over `dt`;
/// `comp` receives the member thicknesses of that gain (`n × e`), each donor sending the
/// composition `top` gives for it. What a cell gains across a face is what
/// its neighbour loses across it, so creep conserves volume.
#[allow(clippy::too_many_arguments)]
fn creep_gains(
    g: &dyn crate::grid::SphereGrid,
    r: f64,
    z: &[f64],
    ocean: &[bool],
    d: f64,
    sc: f64,
    dt: f64,
    top: &[f64],
    e: usize,
    comp: &mut Vec<f64>,
) -> Vec<f64> {
    let (off, nb, faces, dists, areas) = (
        g.neighbor_offsets(),
        g.neighbor_indices(),
        g.face_lengths(),
        g.center_distances(),
        g.areas(),
    );
    let d_sr = d / (r * r);
    comp.resize(z.len() * e, 0.0);
    comp.par_chunks_mut(e)
        .enumerate()
        .map(|(c, o)| {
            o.iter_mut().for_each(|x| *x = 0.0);
            let mut v = 0.0;
            for k in off[c] as usize..off[c + 1] as usize {
                let m = nb[k] as usize;
                if (ocean[c] && ocean[m]) || z[m] <= z[c] {
                    continue;
                }
                let x = creep_face(z[m] - z[c], dists[k], faces[k], r, d_sr, sc) * dt / areas[c];
                v += x;
                for (oo, f) in o.iter_mut().zip(&top[m * e..(m + 1) * e]) {
                    *oo += x * f;
                }
            }
            v
        })
        .collect()
}

/// Net height change (m) of every cell from creep over `dt`.
#[cfg(test)]
fn creep_change(
    g: &dyn crate::grid::SphereGrid,
    r: f64,
    z: &[f64],
    ocean: &[bool],
    d: f64,
    sc: f64,
    dt: f64,
) -> Vec<f64> {
    let loss = creep_loss(g, r, z, ocean, d, sc, dt);
    let gain = creep_gains(
        g,
        r,
        z,
        ocean,
        d,
        sc,
        dt,
        &vec![0.0; z.len()],
        1,
        &mut Vec::new(),
    );
    gain.iter().zip(&loss).map(|(g, l)| g - l).collect()
}

/// Landslides: every land cell steeper than `sc` towards a neighbour sheds
/// material to it until the slope is `sc` (volume conserved), repeated in
/// cell order until no slope exceeds it. Returns the volume moved (m³).
#[allow(clippy::too_many_arguments)]
fn fail_steep_slopes(
    g: &dyn crate::grid::SphereGrid,
    r: f64,
    sc: f64,
    ocean: &[bool],
    lake: &[bool],
    rho_c: &[f64],
    a_m2: &[f64],
    led: &mut Ledger,
) -> f64 {
    let off = g.neighbor_offsets();
    let nb = g.neighbor_indices();
    let dists = g.center_distances();
    let n = ocean.len();
    let mut moved = NeumaierSum::default();
    // Bounded: each pass lowers the steepest slopes; stop after many passes
    // rather than loop on rounding.
    for _ in 0..1000 {
        let mut any = false;
        for c in 0..n {
            if ocean[c] {
                continue;
            }
            let mut worst: Option<(f64, usize, f64)> = None;
            for k in off[c] as usize..off[c + 1] as usize {
                let m = nb[k] as usize;
                let run = dists[k] * r;
                let excess = led.z[c] - led.z[m] - sc * run;
                if excess > 1e-9 * run && worst.is_none_or(|(e, _, _)| excess > e) {
                    worst = Some((excess, m, run));
                }
            }
            let Some((excess, m, _)) = worst else {
                continue;
            };
            any = true;
            let (ac, am) = (a_m2[c], a_m2[m]);
            let down = excess * am / (ac + am);
            let up = excess * ac / (ac + am);
            moved.add(down * ac);
            let (zc, zm) = (led.z[c], led.z[m]);
            led.change_to(c, zc - down, Deposit::Hillslope, rho_c[c], ac, &[]);
            let comp = led.removed.clone();
            led.change_to(
                m,
                zm + up,
                deposit_kind(ocean[m], lake[m]),
                rho_c[m],
                am,
                &comp,
            );
        }
        if !any {
            break;
        }
    }
    moved.value()
}

/// Surface change from a load change (kg/m²): flexure approximated, as in
/// `core.isostasy`, by Gaussian smoothing with σ = α.
fn rebound(
    g: &dyn crate::grid::SphereGrid,
    r: f64,
    load_change: &[f64],
    alpha: f64,
    rho_s: f64,
) -> Result<Vec<f64>, ProcessError> {
    let smoothed = if alpha > 0.0 && load_change.iter().any(|&x| x != 0.0) {
        smooth_multires(g, r, load_change, std::f64::consts::SQRT_2 * alpha)
            .map_err(|e| ProcessError::Failed(format!("{TYPE_NAME}: rebound: {e}")))?
            .0
    } else {
        load_change.to_vec()
    };
    Ok(smoothed.iter().map(|s| -s / rho_s).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::{GeodesicGrid, SphereGrid};

    fn ledger_parts(n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, f64, f64, Budget) {
        (
            vec![0.0; n],
            vec![0.0; n],
            vec![0.0; n],
            0.0,
            0.0,
            Budget::default(),
        )
    }

    /// In the linear regime creep is diffusion: a degree-2 spherical
    /// harmonic changes at −D·l(l+1)/r² times itself.
    #[test]
    fn gentle_creep_is_diffusion() {
        let g = GeodesicGrid::new(6).unwrap();
        let r = 50e3;
        let z: Vec<f64> = g
            .positions()
            .iter()
            .map(|p| 1.0 * (1.5 * p.z * p.z - 0.5))
            .collect();
        let land = vec![false; z.len()];
        let (d, dt) = (1e-6, 1e6);
        let ch = creep_change(&g, r, &z, &land, d, 1.27, dt);
        let k = d * 6.0 / (r * r) * dt;
        let (mut num, mut den) = (0.0f64, 0.0f64);
        for (c, a) in g.areas().iter().enumerate() {
            num += (ch[c] + k * z[c]).powi(2) * a;
            den += (k * z[c]).powi(2) * a;
        }
        assert!(
            (num / den).sqrt() < 0.02,
            "relative error {}",
            (num / den).sqrt()
        );
        // Volume is conserved.
        let vol: f64 = ch.iter().zip(g.areas()).map(|(x, a)| x * a).sum();
        assert!(vol.abs() < 1e-12 * k * g.areas().iter().sum::<f64>());
    }

    /// Near the critical slope creep is faster than linear.
    #[test]
    fn steep_creep_is_faster_than_linear() {
        let g = GeodesicGrid::new(5).unwrap();
        let r = 50e3;
        let gentle: Vec<f64> = g.positions().iter().map(|p| 10.0 * p.z).collect();
        // Slopes up to about 0.8 (10 m over r = 50 km is 2×10⁻⁴; × 4000).
        let steep: Vec<f64> = gentle.iter().map(|x| x * 4000.0).collect();
        let land = vec![false; gentle.len()];
        let a = creep_change(&g, r, &gentle, &land, 1e-6, 1.27, 1.0);
        let b = creep_change(&g, r, &steep, &land, 1e-6, 1.27, 1.0);
        let lin: f64 = a.iter().map(|x| x.abs()).sum::<f64>() * 4000.0;
        let non: f64 = b.iter().map(|x| x.abs()).sum::<f64>();
        // At S = 0.8 the factor 1/(1 − (S/Sc)²) is 1.66; slopes fall to 0
        // towards the poles, so the total gain is smaller. It can never
        // exceed the cap's factor.
        let cap = 1.0 / (1.0 - HILL_CAP * HILL_CAP);
        assert!(
            non > 1.3 * lin && non < cap * lin,
            "nonlinear {non} vs linear {lin}"
        );
    }

    /// Landslides leave no land slope above Sc and conserve volume, and the
    /// budget closes.
    #[test]
    fn landslides_relax_to_critical_slope() {
        let g = GeodesicGrid::new(5).unwrap();
        let r = 20e3; // cells about 0.6 km across
        let n = g.cell_count();
        let mut z: Vec<f64> = (0..n)
            .map(|c| {
                let u = (crate::rng::mix64(c as u64) >> 11) as f64 / (1u64 << 53) as f64;
                3000.0 * u
            })
            .collect();
        let ocean: Vec<bool> = g.positions().iter().map(|p| p.z < -0.5).collect();
        let lake = vec![false; n];
        let rho = vec![2700.0; n];
        let a_m2: Vec<f64> = g.areas().iter().map(|a| a * r * r).collect();
        let before: f64 = z.iter().zip(&a_m2).map(|(x, a)| x * a).sum();
        let (mut sed, mut ero, mut load, mut mass, mut vol, mut budget) = ledger_parts(n);
        // Two-layer column: 200 m of granite over basalt.
        let layer = |t: f64, f: Vec<f32>| crate::field::Layer {
            thickness: t,
            formed_s: None,
            origin: 0,
            fractions: f,
        };
        let column = crate::field::LayeredField::from_cells(
            ["granite", "basalt"]
                .iter()
                .map(|m| crate::field::LayerMember {
                    label: format!("crust:{m}"),
                    material: m.to_string(),
                })
                .collect(),
            vec!["unrecorded".into()],
            (0..n).map(|_| vec![layer(1e5, vec![0.0, 1.0]), layer(200.0, vec![1.0, 0.0])]),
        );
        let mut strata = Strata::new(&column, None);
        let mut removed = vec![0.0; 2];
        let moved = fail_steep_slopes(
            &g,
            r,
            1.27,
            &ocean,
            &lake,
            &rho,
            &a_m2,
            &mut Ledger {
                z: &mut z,
                sediment: &mut sed,
                eroded: &mut ero,
                load_change: &mut load,
                eroded_mass: &mut mass,
                eroded_volume: &mut vol,
                budget: &mut budget,
                strata: &mut strata,
                time_bp: 0.0,
                bin: 0,
                removed: &mut removed,
            },
        );
        assert!(moved > 0.0);
        // Every member's deposited volume equals what was eroded of it,
        // and both members moved (failures cut below 200 m).
        let deposited = strata.deposit_volumes(&a_m2);
        for (m, &deposited_m) in deposited.iter().enumerate() {
            let eroded = strata.eroded[m].value();
            assert!(eroded > 0.0, "member {m} never eroded");
            assert!(
                (deposited_m - eroded).abs() < 1e-9 * eroded,
                "member {m}: deposited {deposited_m} vs eroded {eroded}"
            );
        }
        strata.into_field().validate(n).unwrap();
        let after: f64 = z.iter().zip(&a_m2).map(|(x, a)| x * a).sum();
        assert!((after - before).abs() < 1e-9 * before.abs());
        let (off, nb, d) = (
            g.neighbor_offsets(),
            g.neighbor_indices(),
            g.center_distances(),
        );
        for c in 0..n {
            if ocean[c] {
                continue;
            }
            for k in off[c] as usize..off[c + 1] as usize {
                let s = (z[c] - z[nb[k] as usize]) / (d[k] * r);
                assert!(s <= 1.27 * (1.0 + 1e-6), "slope {s} at cell {c}");
            }
        }
        let deposits = budget.land_net.value() + budget.lake_net.value() + budget.marine.value();
        let e = budget.rock_eroded.value();
        assert!(
            (e - deposits).abs() < 1e-9 * e,
            "eroded {e} vs deposited {deposits}"
        );
    }
}

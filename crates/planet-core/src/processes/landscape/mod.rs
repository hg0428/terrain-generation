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
//! hillslope processes below the grid spacing, glaciers, lithology-dependent
//! erodibility, sediment composition (provenance), sea-level change through
//! time, and coupling back into the plate history.

use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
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

pub const TYPE_NAME: &str = "core.landscape";
pub const DESCRIPTION: &str =
    "River erosion and deposition, marine sediment transport and isostatic rebound";

const YR: f64 = 3.15576e7;
const MYR: f64 = 1e6 * YR;

const INPUTS: [&str; 7] = [
    "elevation_dry",
    "recent_crust_thickening",
    "crust_density",
    "substrate_density",
    "elastic_thickness",
    "tectonic_regime",
    "liquid_water",
];
const OUTPUTS: [&str; 5] = [
    "elevation_eroded",
    "eroded_thickness",
    "sediment_thickness",
    "drainage_area",
    "landscape_info",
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

        for step in 0..steps {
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
            let mut mouth: Vec<(u32, f64)> = Vec::new();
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
                // limited to what arrives.
                let mut q = vec![0.0f64; n];
                let last = iteration == p.deposition_iterations;
                for &c in stack.iter().rev() {
                    let c = c as usize;
                    let arriving = q[c];
                    let out = if lake[c] {
                        let room = (fill[c] - z[c]) * a_m2[c];
                        let d = (arriving * dt).min(room);
                        h[c] = z[c] + d / a_m2[c];
                        arriving - d / dt
                    } else {
                        let out = arriving + (z[c] - h[c]) * a_m2[c] / dt;
                        if out < 0.0 {
                            h[c] = z[c] + arriving * dt / a_m2[c];
                            0.0
                        } else {
                            out
                        }
                    };
                    let rc = rcv[c] as usize;
                    if ocean[rc] {
                        if last && out > 0.0 {
                            mouth.push((rc as u32, out * dt));
                        }
                    } else {
                        q[rc] += out;
                    }
                }
                qin = q;
            }
            // Commit land changes.
            for &c in &stack {
                let c = c as usize;
                let dh = h[c] - z[c];
                if dh < 0.0 {
                    let from_sediment = sediment[c].min(-dh);
                    let rock = -dh - from_sediment;
                    sediment[c] -= from_sediment;
                    eroded[c] += rock;
                    let rho_dep = if eroded_volume > 0.0 {
                        eroded_mass / eroded_volume
                    } else {
                        rho_c[c]
                    };
                    load_change[c] -= rho_c[c] * rock + rho_dep * from_sediment;
                    eroded_mass += rho_c[c] * rock * a_m2[c];
                    eroded_volume += rock * a_m2[c];
                    budget.rock_eroded.add(rock * a_m2[c]);
                } else if dh > 0.0 {
                    sediment[c] += dh;
                    let rho_dep = if eroded_volume > 0.0 {
                        eroded_mass / eroded_volume
                    } else {
                        rho_c[c]
                    };
                    load_change[c] += rho_dep * dh;
                    if lake[c] {
                        budget.lake_net.add(dh * a_m2[c]);
                    } else {
                        budget.land_net.add(dh * a_m2[c]);
                    }
                } else {
                    continue;
                }
                z[c] = h[c];
            }
            drainage = area;

            // Sediment into the sea: from each mouth it runs down the
            // steepest sea floor, filling each cell to the wave base before
            // moving on (deltas and fans build along their paths). Across
            // ground already at the wave base it crosses to the nearest cell
            // with room. If the connected sea is full, the rest stays where
            // it is.
            let rho_dep = if eroded_volume > 0.0 {
                eroded_mass / eroded_volume
            } else {
                rho_s
            };
            let floor = sea - p.wave_base_m / load;
            mouth.sort_by_key(|m| m.0);
            let mut queue: VecDeque<usize> = VecDeque::new();
            for (start, mut volume) in mouth {
                let mut c = start as usize;
                for _ in 0..n {
                    let room = ((floor - z[c]) * a_m2[c]).max(0.0);
                    let take = room.min(volume);
                    if take > 0.0 {
                        let dh = take / a_m2[c];
                        z[c] += dh;
                        sediment[c] += dh;
                        load_change[c] += rho_dep * dh;
                        volume -= take;
                        budget.marine.add(take);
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
                    z[c] += dh;
                    sediment[c] += dh;
                    load_change[c] += rho_dep * dh;
                    budget.marine.add(volume);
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
                let change: Vec<f64> = (0..n)
                    .into_par_iter()
                    .map(|c| {
                        if !wet(c) {
                            return 0.0;
                        }
                        let mut v = 0.0;
                        for k in off[c] as usize..off[c + 1] as usize {
                            let m = nb[k] as usize;
                            if !wet(m) {
                                continue;
                            }
                            if z[m] < z[c] {
                                v -= limit[c] * kappa(z[c]) * faces[k] / dists[k]
                                    * (z[c] - z[m])
                                    * hs;
                            } else if z[m] > z[c] {
                                v += limit[m] * kappa(z[m]) * faces[k] / dists[k]
                                    * (z[m] - z[c])
                                    * hs;
                            }
                        }
                        v / areas[c]
                    })
                    .collect();
                for c in 0..n {
                    if change[c] != 0.0 {
                        z[c] += change[c];
                        sediment[c] = (sediment[c] + change[c]).max(0.0);
                        load_change[c] += rho_dep * change[c];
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
            "rock_eroded_m3": budget.rock_eroded.value(),
            "net_land_deposit_m3": budget.land_net.value(),
            "net_lake_deposit_m3": budget.lake_net.value(),
            "sediment_to_sea_m3": budget.marine.value(),
            "max_mean_erosion_rate_m_per_myr": rate_max,
            "rebound_abs_m3": budget.rebound_abs.value(),
        });
        Ok(vec![
            FieldData::Scalar(z),
            FieldData::Scalar(eroded),
            FieldData::Scalar(sediment),
            FieldData::Scalar(drainage),
            FieldData::Global(GlobalValue::Record(info)),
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

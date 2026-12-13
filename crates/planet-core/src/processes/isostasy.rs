//! `core.isostasy`: elevation of the solid surface (dry, i.e. without water
//! loading) from crust buoyancy, lithosphere cooling and dynamic topography.
//!
//! **Crust.** Crust of thickness h and density ρc floats on a substrate of
//! density ρs (mantle, or liquid water under an ice shell). Equal column mass at
//! a compensation depth puts the base of the crust at depth b = ρc·h/ρs + const
//! (Airy isostasy) and the surface at e = h − b.
//!
//! **Elastic support.** Crust is compensated by the lithosphere that existed
//! when it was emplaced. Old crust (cratons, ocean crust, rifted margins)
//! formed over hot, weak lithosphere and is compensated locally. Young loads
//! (`crust_load_thickness`: orogens, arcs, volcanoes) are held up by today's
//! elastic lithosphere, which spreads their support over the flexural
//! parameter α = (4D / (ρs·g))^¼, D = E·Te³ / (12(1 − ν²)) (Turcotte &
//! Schubert, *Geodynamics*, ch. 3). The root is therefore
//! b = [ρc·(h − h_load) + smooth(ρc·h_load)] / ρs, smoothing with a Gaussian of
//! σ = α. Loads much wider than α end up compensated; narrow ones (volcanoes)
//! stand high in a moat, and orogens get flanking foreland depressions. This is
//! an approximation: it gets the compensation wavelength right but has no
//! flexural bulge.
//!
//! Te comes from the lithosphere thickness L and an isotherm: with a linear
//! geotherm between the surface temperature Ts and the mantle temperature Tm,
//! Te = L·(T_e − Ts)/(Tm − Ts), where T_e is the temperature below which the
//! lithosphere behaves elastically over geological time (default 600 °C; for
//! oceanic lithosphere Te follows roughly the 300–600 °C isotherms, Watts 2001,
//! *Isostasy and Flexure of the Lithosphere*). It can be set directly instead.
//!
//! **Cooling (mobile lid only).** Lithosphere thickens and contracts as it ages.
//! The plate model (Turcotte & Schubert eq. 4.132, here air-loaded) gives the
//! subsidence below a ridge crest:
//! s(t) = α_v·ΔT·a·[½ − (4/π²)·Σₘ exp(−(2m+1)²π²κt/a²)/(2m+1)²],
//! with ΔT = T_base − Ts. Defaults are the GDH1 parameters of Stein & Stein
//! (1992), fitted to Earth's ocean depths and heat flow; other planets need
//! their own. Continents are old and sit at the asymptote.
//!
//! **Dynamic topography** (trenches, plume swells) is added unchanged.
//!
//! Output `elevation_dry` has an area-weighted mean of zero; `core.ocean` adds
//! water loading and sets the datum.

use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
use crate::math::{NeumaierSum, det};
use crate::process::{FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::processes::diffusion::smooth_multires;
use crate::units::Unit;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.isostasy";
pub const DESCRIPTION: &str = "Dry solid-surface elevation from crust buoyancy with elastic support, plate cooling and dynamic topography";

const INPUTS: [&str; 10] = [
    "tectonic_regime",
    "crust_thickness",
    "crust_load_thickness",
    "crust_density",
    "crust_age",
    "dynamic_topography",
    "substrate_density",
    "lithosphere_thickness",
    "surface_temperature",
    "mantle_temperature",
];
const OUTPUTS: [&str; 3] = ["elevation_dry", "elastic_thickness", "isostasy_info"];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Fixed elastic thickness (m); default derived from the lithosphere.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elastic_thickness_m: Option<f64>,
    /// Isotherm at the base of the elastic layer (K). Default 873.15 K (600 °C).
    #[serde(default = "d_te_iso")]
    pub elastic_isotherm_k: f64,
    /// Upper limit on the derived Te (m). Bodies with very thick lithospheres
    /// (the Moon) would otherwise get kernels as wide as the body.
    #[serde(default = "d_te_max")]
    pub max_elastic_thickness_m: f64,
    #[serde(default = "d_young")]
    pub youngs_modulus_pa: f64,
    #[serde(default = "d_poisson")]
    pub poisson_ratio: f64,
    /// Plate-model parameters (defaults: GDH1, Stein & Stein 1992).
    #[serde(default = "d_alpha")]
    pub thermal_expansion_per_k: f64,
    #[serde(default = "d_tbase")]
    pub plate_base_temperature_k: f64,
    #[serde(default = "d_plate")]
    pub plate_thickness_m: f64,
    #[serde(default = "d_kappa")]
    pub thermal_diffusivity_m2_s: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_te_iso() -> f64 {
    873.15
}
fn d_te_max() -> f64 {
    150_000.0
}
fn d_young() -> f64 {
    7.0e10
}
fn d_poisson() -> f64 {
    0.25
}
fn d_alpha() -> f64 {
    3.1e-5
}
fn d_tbase() -> f64 {
    1450.0 + 273.15
}
fn d_plate() -> f64 {
    95_000.0
}
fn d_kappa() -> f64 {
    // GDH1: k = 3.138 W/m/K, ρ = 3330 kg/m³, Cp = 1171 J/kg/K.
    3.138 / (3330.0 * 1171.0)
}

pub struct Isostasy {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let bad = |m: String| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    for (name, v) in [
        ("elastic_isotherm_k", p.elastic_isotherm_k),
        ("max_elastic_thickness_m", p.max_elastic_thickness_m),
        ("youngs_modulus_pa", p.youngs_modulus_pa),
        ("thermal_expansion_per_k", p.thermal_expansion_per_k),
        ("plate_base_temperature_k", p.plate_base_temperature_k),
        ("plate_thickness_m", p.plate_thickness_m),
        ("thermal_diffusivity_m2_s", p.thermal_diffusivity_m2_s),
    ] {
        if !(v.is_finite() && v > 0.0) {
            return bad(format!("{name} must be positive, got {v}"));
        }
    }
    if let Some(te) = p.elastic_thickness_m {
        if !(te.is_finite() && te >= 0.0) {
            return bad(format!("elastic_thickness_m must be ≥ 0, got {te}"));
        }
    }
    if !(0.0..0.5).contains(&p.poisson_ratio) {
        return bad(format!(
            "poisson_ratio must be within [0, 0.5), got {}",
            p.poisson_ratio
        ));
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Isostasy { p, names }))
}

/// Default Young's modulus (Pa) and Poisson's ratio of the lithosphere.
pub fn default_elastic_moduli() -> (f64, f64) {
    (d_young(), d_poisson())
}

/// Default plate-model parameters (GDH1, Stein & Stein 1992): thermal
/// expansion (1/K), base temperature (K), plate thickness (m), thermal
/// diffusivity (m²/s). For estimates made before this stage runs (the plate
/// history's sea level); the stage's own parameters may differ.
pub fn default_plate_model() -> (f64, f64, f64, f64) {
    (d_alpha(), d_tbase(), d_plate(), d_kappa())
}

/// Air-loaded plate-model subsidence below the ridge crest (m) at age `t` (s).
pub fn plate_subsidence(alpha_v: f64, delta_t: f64, plate_m: f64, kappa: f64, t: f64) -> f64 {
    let pi = crate::math::PI;
    let t = t.max(0.0);
    let tau = pi * pi * kappa * t / (plate_m * plate_m);
    if tau < 0.25 {
        // Young lithosphere does not feel the plate base: the half-space
        // solution 2·α·ΔT·√(κt/π) (Turcotte & Schubert eq. 4.209, air-loaded)
        // differs from the plate series by < 1e-4 here, and the series
        // converges too slowly near t = 0.
        return 2.0 * alpha_v * delta_t * (kappa * t / pi).sqrt();
    }
    let mut sum = 0.0;
    for m in 0..200 {
        let k = (2 * m + 1) as f64;
        let term = det::exp(-k * k * tau) / (k * k);
        sum += term;
        if term < 1e-17 {
            break;
        }
    }
    alpha_v * delta_t * plate_m * (0.5 - 4.0 / (pi * pi) * sum)
}

/// Flexural parameter α (m) of a plate of elastic thickness `te` over a
/// substrate of density `rho_s` with nothing above it.
pub fn flexural_parameter(e: f64, nu: f64, te: f64, rho_s: f64, g: f64) -> f64 {
    let d = e * te * te * te / (12.0 * (1.0 - nu * nu));
    det::pow(4.0 * d / (rho_s * g), 0.25)
}

impl Process for Isostasy {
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
        vec![
            FieldSpec::new(
                n("tectonic_regime"),
                FieldKind::Global,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::scalar(n("crust_thickness"), Unit::meter(), ""),
            FieldSpec::scalar(n("crust_load_thickness"), Unit::meter(), ""),
            FieldSpec::scalar(n("crust_density"), Unit::density(), ""),
            FieldSpec::scalar(n("crust_age"), Unit::second(), ""),
            FieldSpec::scalar(n("dynamic_topography"), Unit::meter(), ""),
            FieldSpec::new(
                n("substrate_density"),
                FieldKind::Global,
                Unit::density(),
                "",
            ),
            FieldSpec::new(
                n("lithosphere_thickness"),
                FieldKind::Global,
                Unit::meter(),
                "",
            ),
            FieldSpec::new(
                n("surface_temperature"),
                FieldKind::Global,
                Unit::kelvin(),
                "",
            ),
            FieldSpec::new(
                n("mantle_temperature"),
                FieldKind::Global,
                Unit::kelvin(),
                "",
            ),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        vec![
            FieldSpec::scalar(
                self.names.get("elevation_dry"),
                Unit::meter(),
                "Solid-surface elevation without water loading (area mean 0)",
            ),
            FieldSpec::new(
                self.names.get("elastic_thickness"),
                FieldKind::Global,
                Unit::meter(),
                "Present-day elastic thickness of the lithosphere",
            ),
            FieldSpec::new(
                self.names.get("isostasy_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Elastic thickness, flexural parameter and diagnostics",
            ),
        ]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let p = &self.p;
        let nm = |c: &str| self.names.get(c);
        let regime = inputs.text(nm("tectonic_regime"))?;
        let h = inputs.scalar(nm("crust_thickness"))?;
        let h_load = inputs.scalar(nm("crust_load_thickness"))?;
        let rho_c = inputs.scalar(nm("crust_density"))?;
        let age = inputs.scalar(nm("crust_age"))?;
        let dynamic = inputs.scalar(nm("dynamic_topography"))?;
        let rho_s = inputs.number(nm("substrate_density"))?;
        let l = inputs.number(nm("lithosphere_thickness"))?;
        let t_s = inputs.number(nm("surface_temperature"))?;
        let t_m = inputs.number(nm("mantle_temperature"))?;
        let g = ctx.planet.surface_gravity_m_s2();
        let r = ctx.radius_m();
        let fail = |m: String| ProcessError::Failed(format!("{TYPE_NAME}: {m}"));
        if rho_s.is_nan() || rho_s <= 0.0 {
            return Err(fail(format!(
                "substrate density must be positive, got {rho_s}"
            )));
        }
        if let Some(c) = (0..h.len()).find(|&c| rho_c[c] >= rho_s) {
            return Err(fail(format!(
                "crust density {} kg/m³ at cell {c} is not below the substrate density {rho_s} kg/m³; the crust would sink",
                rho_c[c]
            )));
        }

        // Elastic thickness and flexural parameter.
        let (te, te_source) = match p.elastic_thickness_m {
            Some(te) => (te, "parameter"),
            None => {
                let frac = ((p.elastic_isotherm_k - t_s) / (t_m - t_s).max(1.0)).clamp(0.0, 1.0);
                ((l * frac).min(p.max_elastic_thickness_m), "isotherm")
            }
        };
        let alpha = flexural_parameter(p.youngs_modulus_pa, p.poisson_ratio, te, rho_s, g);

        if let Some(c) = (0..h.len()).find(|&c| !(0.0..=h[c]).contains(&h_load[c])) {
            return Err(fail(format!(
                "load thickness {} m at cell {c} is outside 0..crust thickness {} m",
                h_load[c], h[c]
            )));
        }
        // Root from smoothed load mass. A Gaussian of σ = α has diffusion length √2·α.
        let load_mass: Vec<f64> = h_load.iter().zip(rho_c).map(|(h, r)| h * r).collect();
        let (smoothed, coarse_level) = if alpha > 0.0 && load_mass.iter().any(|&m| m > 0.0) {
            smooth_multires(ctx.grid, r, &load_mass, std::f64::consts::SQRT_2 * alpha)
                .map_err(fail)?
        } else {
            (load_mass.clone(), None)
        };

        let cooling = regime != "ice_shell";
        let delta_t = (p.plate_base_temperature_k - t_s).max(0.0);
        let asymptote = 0.5 * p.thermal_expansion_per_k * delta_t * p.plate_thickness_m;
        let mut e: Vec<f64> = (0..h.len())
            .into_par_iter()
            .map(|c| {
                let root = (rho_c[c] * (h[c] - h_load[c]) + smoothed[c]) / rho_s;
                let thermal = if cooling {
                    plate_subsidence(
                        p.thermal_expansion_per_k,
                        delta_t,
                        p.plate_thickness_m,
                        p.thermal_diffusivity_m2_s,
                        age[c],
                    )
                } else {
                    0.0
                };
                h[c] - root - thermal + dynamic[c]
            })
            .collect();
        let areas = ctx.grid.areas();
        let mut s = NeumaierSum::new();
        for (v, a) in e.iter().zip(areas) {
            s.add(v * a);
        }
        let mean = s.value() / crate::math::stable_sum(areas.iter().copied());
        e.iter_mut().for_each(|v| *v -= mean);

        let info = serde_json::json!({
            "elastic_thickness_m": te,
            "elastic_thickness_source": te_source,
            "flexural_parameter_m": alpha,
            "smoothing_coarse_level": coarse_level,
            "surface_gravity_m_s2": g,
            "plate_cooling": cooling,
            "max_thermal_subsidence_m": if cooling { asymptote } else { 0.0 },
        });
        Ok(vec![
            FieldData::Scalar(e),
            FieldData::Global(GlobalValue::Number(te)),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MYR: f64 = 1.0e6 * crate::config::YEAR_S;

    /// GDH1 (Stein & Stein 1992) water-loaded depth (m) at age t (Myr).
    fn gdh1(t: f64) -> f64 {
        if t < 20.0 {
            2600.0 + 365.0 * t.sqrt()
        } else {
            5651.0 - 2473.0 * (-0.0278 * t).exp()
        }
    }

    #[test]
    fn plate_model_reproduces_gdh1() {
        // Water-loaded subsidence = air-loaded × ρm/(ρm − ρw); ρm = 3330, ρw = 1000.
        let load = 3330.0 / (3330.0 - 1000.0);
        let dt = d_tbase() - 273.15; // GDH1 surface at 0 °C
        for t in [1.0, 5.0, 10.0, 20.0, 40.0, 80.0, 120.0, 160.0] {
            let s = plate_subsidence(d_alpha(), dt, d_plate(), d_kappa(), t * MYR) * load;
            let expected = gdh1(t) - 2600.0;
            assert!(
                (s - expected).abs() < 0.06 * expected + 60.0,
                "t = {t} Myr: model {s:.0} m, GDH1 {expected:.0} m"
            );
        }
        assert_eq!(
            plate_subsidence(d_alpha(), dt, d_plate(), d_kappa(), 0.0),
            0.0
        );
        // Continuous where the half-space branch hands over to the series.
        let t_switch =
            0.25 * d_plate() * d_plate() / (crate::math::PI * crate::math::PI * d_kappa());
        let below = plate_subsidence(d_alpha(), dt, d_plate(), d_kappa(), t_switch * (1.0 - 1e-9));
        let above = plate_subsidence(d_alpha(), dt, d_plate(), d_kappa(), t_switch * (1.0 + 1e-9));
        assert!((below - above).abs() < 1e-3 * above, "{below} vs {above}");
    }

    #[test]
    fn flexural_parameter_matches_textbook_scale() {
        // Te = 25 km over mantle on Earth gives α ≈ 70 km (Turcotte & Schubert §3.17 orders of magnitude).
        let a = flexural_parameter(7.0e10, 0.25, 25_000.0, 3300.0, 9.81);
        assert!((55_000.0..85_000.0).contains(&a), "{a}");
    }
}

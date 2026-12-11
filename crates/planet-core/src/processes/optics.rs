//! `core.space_weathering`: optical maturity and visible/near-IR reflectance
//! of airless silicate surfaces.
//!
//! **Maturity.** On an airless body, solar wind and micrometeoroids darken
//! and redden exposed soil over time (nanophase iron coatings). The stage
//! turns `surface_exposure_ages` (area fractions per age bin) into the
//! optical maturity parameter OMAT of Lucey et al. (2000b): OMAT relaxes from
//! `omat_fresh` toward `omat_mature` as `exp(−t / maturation_time_s)`,
//! averaged over each cell's area. Each bin is evaluated at its geometric
//! mid-age (half its upper edge for the first bin, its lower edge for the
//! open last bin). No functional form is established in
//! the literature; the exponential is an assumption. Its constants pass
//! through Grier et al. (2001)'s ejecta OMAT of Tycho (0.278 at 109 Myr) and
//! Copernicus (0.178 at 782 Myr) given an assumed mature background of 0.12
//! (≤0.15 is reported; not verified), which yields fresh 0.31 and τ = 670 Myr.
//! Young crater rims measure ~0.29 (Stickle et al. 2025), consistent.
//!
//! **Reflectance.** Lucey et al. (2000a) estimate FeO and TiO₂ from Clementine
//! reflectances: FeO from the angle of (R750, R950/R750) about the origin
//! (0.08, 1.19), FeO = 17.427·θ − 7.565; TiO₂ from the angle of
//! (R750, R415/R750) about (0, 0.42), TiO₂ = 3.708·θ^5.979; OMAT is the
//! distance of (R750, R950/R750) from (0.08, 1.19) (Lucey et al. 2000b).
//! Constants as implemented in the GRASS `i.feotio2` module, citing the
//! papers (checked against a secondary source, not the papers themselves). Given FeO, TiO₂ (from the surface
//! minerals) and OMAT, the stage inverts those relations to get R415, R750
//! and R950. This is lunar-calibrated: it holds for lunar-like silicate soils.
//! Ice in the surface mix is blended in by mass with an assumed reflectance.
//!
//! **Where it applies.** Space weathering needs the surface exposed to space.
//! In `auto` mode it acts when the surface pressure is below
//! `max_surface_pressure_pa`; otherwise the surface keeps its fresh state,
//! and `optics_info.valid` is false with the reason, because then chemical
//! and aeolian weathering (not modelled) set the reflectance.

use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
use crate::material::MineralClass;
use crate::math::det;
use crate::process::{FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.space_weathering";
pub const DESCRIPTION: &str =
    "Optical maturity from exposure age; R415/R750/R950 from FeO, TiO2 and maturity (Lucey 2000)";

const INPUTS: [&str; 2] = ["surface_minerals", "surface_exposure_ages"];
const OUTPUTS: [&str; 5] = [
    "optical_maturity",
    "reflectance_415nm",
    "reflectance_750nm",
    "reflectance_950nm",
    "optics_info",
];

const FEO_PER_FE: f64 = 71.844 / 55.845;
const TIO2_PER_TI: f64 = 79.866 / 47.867;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// `auto` (weathering acts below `max_surface_pressure_pa`), `on` or `off`.
    #[serde(default = "d_auto")]
    pub mode: String,
    /// Surface pressure above which the atmosphere is taken to shield the
    /// surface from solar wind and micrometeoroids (Pa).
    #[serde(default = "d_pressure")]
    pub max_surface_pressure_pa: f64,
    /// FeO algorithm: origin (R750, R950/R750), and FeO wt% = slope·θ + offset.
    #[serde(default = "d_feo_origin")]
    pub feo_origin: [f64; 2],
    #[serde(default = "d_feo_slope")]
    pub feo_slope: f64,
    #[serde(default = "d_feo_offset")]
    pub feo_offset: f64,
    /// TiO₂ algorithm: origin (R750, R415/R750), and TiO₂ wt% = a·θ^b.
    #[serde(default = "d_tio2_origin")]
    pub tio2_origin: [f64; 2],
    #[serde(default = "d_tio2_a")]
    pub tio2_a: f64,
    #[serde(default = "d_tio2_b")]
    pub tio2_b: f64,
    /// OMAT origin (R750, R950/R750).
    #[serde(default = "d_omat_origin")]
    pub omat_origin: [f64; 2],
    #[serde(default = "d_omat_fresh")]
    pub omat_fresh: f64,
    #[serde(default = "d_omat_mature")]
    pub omat_mature: f64,
    /// e-folding time of maturation (s).
    #[serde(default = "d_tau")]
    pub maturation_time_s: f64,
    /// Reflectance of ice in the surface mix, all three bands (assumption).
    #[serde(default = "d_ice")]
    pub ice_reflectance: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_auto() -> String {
    "auto".into()
}
fn d_pressure() -> f64 {
    1.0
}
fn d_feo_origin() -> [f64; 2] {
    [0.08, 1.19]
}
fn d_feo_slope() -> f64 {
    17.427
}
fn d_feo_offset() -> f64 {
    -7.565
}
fn d_tio2_origin() -> [f64; 2] {
    [0.0, 0.42]
}
fn d_tio2_a() -> f64 {
    3.708
}
fn d_tio2_b() -> f64 {
    5.979
}
fn d_omat_origin() -> [f64; 2] {
    [0.08, 1.19]
}
fn d_omat_fresh() -> f64 {
    0.31
}
fn d_omat_mature() -> f64 {
    0.12
}
fn d_tau() -> f64 {
    0.67e9 * crate::config::YEAR_S
}
fn d_ice() -> f64 {
    0.8
}

pub struct SpaceWeathering {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let bad = |m: String| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    if !["auto", "on", "off"].contains(&p.mode.as_str()) {
        return bad(format!("mode must be auto, on or off, got '{}'", p.mode));
    }
    for (name, x) in [
        ("feo_slope", p.feo_slope),
        ("tio2_a", p.tio2_a),
        ("tio2_b", p.tio2_b),
        ("omat_fresh", p.omat_fresh),
        ("omat_mature", p.omat_mature),
        ("maturation_time_s", p.maturation_time_s),
        ("ice_reflectance", p.ice_reflectance),
    ] {
        if !(x.is_finite() && x > 0.0) {
            return bad(format!("{name} must be positive, got {x}"));
        }
    }
    if p.max_surface_pressure_pa.is_nan()
        || p.max_surface_pressure_pa < 0.0
        || p.ice_reflectance > 1.0
        || p.omat_mature > p.omat_fresh
    {
        return bad(
            "need max_surface_pressure_pa ≥ 0, ice_reflectance ≤ 1 and omat_mature ≤ omat_fresh"
                .into(),
        );
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(SpaceWeathering { p, names }))
}

/// Largest FeO angle used: just short of π/2, where the FeO line turns
/// vertical (FeO ≈ 19.8 wt% with the default constants).
const THETA_MAX: f64 = 0.5 * crate::math::PI - 1e-3;

/// Reflectances (R415, R750, R950) of a silicate soil, and whether it lies
/// within the calibration: the requested OMAT could be met on the soil's FeO
/// line (else the closest point is used) and FeO is below the value where
/// the FeO angle reaches π/2 (else it is clamped there).
pub fn lucey_reflectance(p: &Params, feo_wt: f64, tio2_wt: f64, omat: f64) -> ([f64; 3], bool) {
    let raw = (feo_wt - p.feo_offset) / p.feo_slope;
    let theta = raw.clamp(0.0, THETA_MAX);
    let (ux, uy) = (det::cos(theta), -det::sin(theta));
    let (dx, dy) = (
        p.feo_origin[0] - p.omat_origin[0],
        p.feo_origin[1] - p.omat_origin[1],
    );
    let du = dx * ux + dy * uy;
    let disc = du * du - (dx * dx + dy * dy) + omat * omat;
    let (t, met) = if disc >= 0.0 {
        (-du + disc.sqrt(), raw <= THETA_MAX)
    } else {
        (-du, false)
    };
    let t = t.max(0.0);
    let r750 = p.feo_origin[0] + t * ux;
    let r950 = (p.feo_origin[1] + t * uy) * r750;
    let theta_ti = det::pow((tio2_wt.max(0.0)) / p.tio2_a, 1.0 / p.tio2_b);
    let r415 = (p.tio2_origin[1] + det::tan(theta_ti) * (r750 - p.tio2_origin[0])) * r750;
    ([r415, r750, r950], met)
}

/// The forward Lucey relations, for tests: (FeO, TiO₂, OMAT) from reflectances.
pub fn lucey_forward(p: &Params, r: [f64; 3]) -> (f64, f64, f64) {
    let [r415, r750, r950] = r;
    let theta_fe = -det::atan((r950 / r750 - p.feo_origin[1]) / (r750 - p.feo_origin[0]));
    let theta_ti = det::atan((r415 / r750 - p.tio2_origin[1]) / (r750 - p.tio2_origin[0]));
    let omat =
        ((r750 - p.omat_origin[0]).powi(2) + (r950 / r750 - p.omat_origin[1]).powi(2)).sqrt();
    (
        p.feo_slope * theta_fe + p.feo_offset,
        p.tio2_a * det::pow(theta_ti, p.tio2_b),
        omat,
    )
}

impl Process for SpaceWeathering {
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
                n("surface_minerals"),
                FieldKind::Composition,
                Unit::mass_fraction(),
                "",
            ),
            FieldSpec::new(
                n("surface_exposure_ages"),
                FieldKind::Composition,
                Unit::dimensionless(),
                "",
            ),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::scalar(
                n("optical_maturity"),
                Unit::dimensionless(),
                "OMAT (Lucey et al. 2000b): high = fresh, low = mature",
            ),
            FieldSpec::scalar(
                n("reflectance_415nm"),
                Unit::dimensionless(),
                "Reflectance at 415 nm (lunar-calibrated; see optics_info)",
            ),
            FieldSpec::scalar(
                n("reflectance_750nm"),
                Unit::dimensionless(),
                "Reflectance at 750 nm (lunar-calibrated; see optics_info)",
            ),
            FieldSpec::scalar(
                n("reflectance_950nm"),
                Unit::dimensionless(),
                "Reflectance at 950 nm (lunar-calibrated; see optics_info)",
            ),
            FieldSpec::new(
                n("optics_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Validity, cells outside the calibration (FeO ≥ ~19.8 wt%), value ranges",
            ),
        ]
    }

    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let p = &self.p;
        let fail = |m: String| ProcessError::Failed(format!("{TYPE_NAME}: {m}"));
        let comp = inputs.composition(self.names.get("surface_minerals"))?;
        let exposure = inputs.composition(self.names.get("surface_exposure_ages"))?;
        let n = exposure.cell_count();
        // Representative age of each bin.
        let bin_age: Vec<f64> = exposure
            .legend
            .iter()
            .map(|l| {
                let (lo, hi) = super::surface_history::parse_exposure_bin(l)
                    .ok_or_else(|| fail(format!("exposure bin label '{l}' is not 'lo..hi'")))?;
                Ok(if lo == 0.0 {
                    0.5 * hi
                } else if hi.is_infinite() {
                    lo
                } else {
                    (lo * hi).sqrt()
                })
            })
            .collect::<Result<_, ProcessError>>()?;
        let pressure = ctx.planet.atmosphere.surface_pressure_pa;
        let active = match p.mode.as_str() {
            "on" => true,
            "off" => false,
            _ => pressure <= p.max_surface_pressure_pa,
        };
        let fe = ctx
            .materials
            .element_fraction_field(comp, "Fe")
            .map_err(|e| fail(e.to_string()))?;
        let ti = ctx
            .materials
            .element_fraction_field(comp, "Ti")
            .map_err(|e| fail(e.to_string()))?;
        let is_ice: Vec<bool> = comp
            .legend
            .iter()
            .map(|m| {
                ctx.materials
                    .mineral(m)
                    .map(|m| m.def.class == MineralClass::Ice)
                    .ok_or_else(|| fail(format!("unknown mineral '{m}'")))
            })
            .collect::<Result<_, _>>()?;
        let (mut omat_out, mut r415, mut r750, mut r950) =
            (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut missed = 0usize;
        for c in 0..n {
            let ice: f64 = comp
                .cell(c)
                .filter(|(id, _)| is_ice[*id as usize])
                .map(|(_, w)| w)
                .sum();
            let silicate = (1.0 - ice).max(0.0);
            let omat = if active {
                let fresh: f64 = exposure
                    .cell(c)
                    .map(|(b, f)| f * det::exp(-bin_age[b as usize] / p.maturation_time_s))
                    .sum();
                p.omat_mature + (p.omat_fresh - p.omat_mature) * fresh
            } else {
                p.omat_fresh
            };
            let (r, met) = if silicate > 1e-9 {
                lucey_reflectance(
                    p,
                    100.0 * FEO_PER_FE * fe[c] / silicate,
                    100.0 * TIO2_PER_TI * ti[c] / silicate,
                    omat,
                )
            } else {
                ([0.0; 3], true)
            };
            missed += usize::from(!met && silicate > 1e-9);
            omat_out[c] = omat;
            r415[c] = silicate * r[0] + ice * p.ice_reflectance;
            r750[c] = silicate * r[1] + ice * p.ice_reflectance;
            r950[c] = silicate * r[2] + ice * p.ice_reflectance;
        }
        let range = |v: &[f64]| {
            serde_json::json!([
                v.iter().copied().fold(f64::INFINITY, f64::min),
                v.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            ])
        };
        let reason = if !active && pressure > p.max_surface_pressure_pa {
            Some(format!(
                "surface pressure {pressure} Pa shields the surface: no space weathering; reflectance of such surfaces is set by chemical and aeolian weathering, which is not modelled"
            ))
        } else if !active {
            Some("space weathering switched off (mode = off)".to_string())
        } else {
            None
        };
        let info = serde_json::json!({
            "valid": reason.is_none(),
            "reason": reason,
            "weathering_active": active,
            "surface_pressure_pa": pressure,
            "calibration": "Lucey et al. 2000 (Clementine, lunar soils)",
            "cells_outside_calibration": missed,
            "range_omat": range(&omat_out),
            "range_r750": range(&r750),
        });
        Ok(vec![
            FieldData::Scalar(omat_out),
            FieldData::Scalar(r415),
            FieldData::Scalar(r750),
            FieldData::Scalar(r950),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params() -> Params {
        serde_json::from_value(serde_json::json!({})).unwrap()
    }

    #[test]
    fn inversion_round_trips() {
        let p = params();
        for (feo, tio2, omat) in [
            (5.0, 0.5, 0.15),
            (15.0, 3.0, 0.2),
            (19.0, 9.0, 0.3),
            (4.0, 0.2, 0.35),
        ] {
            let (r, met) = lucey_reflectance(&p, feo, tio2, omat);
            assert!(met);
            let (f, t, o) = lucey_forward(&p, r);
            assert!(
                (f - feo).abs() < 1e-9 && (t - tio2).abs() < 1e-6 && (o - omat).abs() < 1e-9,
                "{feo},{tio2},{omat} -> {f},{t},{o}"
            );
        }
        // Beyond the calibration: clamped and flagged, still finite.
        let (r, ok) = lucey_reflectance(&p, 22.0, 5.0, 0.2);
        assert!(!ok && r.iter().all(|x| x.is_finite() && *x > 0.0));
    }

    #[test]
    fn maria_are_darker_and_fresh_soil_brighter() {
        let p = params();
        let (highland, _) = lucey_reflectance(&p, 4.5, 0.3, 0.15);
        let (mare, _) = lucey_reflectance(&p, 18.0, 4.0, 0.15);
        let (fresh, _) = lucey_reflectance(&p, 4.5, 0.3, 0.3);
        assert!(
            mare[1] < highland[1],
            "mare {} vs highland {}",
            mare[1],
            highland[1]
        );
        assert!(fresh[1] > highland[1]);
        // High-Ti mare is bluer (higher 415/750).
        let (low_ti, _) = lucey_reflectance(&p, 18.0, 1.0, 0.15);
        assert!(mare[0] / mare[1] > low_ti[0] / low_ti[1]);
    }
}

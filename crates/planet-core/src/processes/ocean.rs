//! `core.ocean`: sea level from the water inventory, water loading, and the
//! final `elevation` above the datum.
//!
//! When liquid water is stable at the surface (and the body is not an ice
//! shell), the planet's water, `hydrosphere.water_gel_m` × surface area, fills
//! the lowest ground. Water presses the floor down: under local isostasy, a
//! dry depth d below sea level becomes a water depth d·ρs/(ρs − ρw). Sea level
//! is found by bisection so that the loaded ocean holds exactly the water.
//!
//! Limits (until milestone 3/4): all ground below sea level is flooded whether
//! or not it connects to the ocean (no inland basins or lakes); frozen water
//! (polar caps) and atmospheric water are not modelled, so a body without
//! liquid water gets no ocean and its water is listed as unplaced.
//!
//! The datum is sea level when there is an ocean, otherwise the mean solid
//! surface.

use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
use crate::math::NeumaierSum;
use crate::process::{FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.ocean";
pub const DESCRIPTION: &str =
    "Sea level from the water inventory with water loading; final elevation and water depth";

const INPUTS: [&str; 4] = [
    "elevation_dry",
    "substrate_density",
    "tectonic_regime",
    "liquid_water",
];
const OUTPUTS: [&str; 3] = ["elevation", "water_depth", "ocean_info"];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    #[serde(default = "d_rho_w")]
    pub water_density_kg_m3: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_rho_w() -> f64 {
    1000.0
}

pub struct Ocean {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    if !(p.water_density_kg_m3.is_finite() && p.water_density_kg_m3 > 0.0) {
        return Err(ProcessError::InvalidParams(format!(
            "{TYPE_NAME}: water_density_kg_m3 must be positive"
        )));
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Ocean { p, names }))
}

/// Volume (in units of m × unit-sphere area) of loaded water when sea level is
/// `s` in dry coordinates.
fn volume(dry: &[f64], areas: &[f64], s: f64, load: f64) -> f64 {
    let mut v = NeumaierSum::new();
    for (e, a) in dry.iter().zip(areas) {
        if *e < s {
            v.add((s - e) * load * a);
        }
    }
    v.value()
}

/// Sea level (dry coordinates) holding `target` volume. `None` if `target` ≤ 0.
pub fn sea_level(dry: &[f64], areas: &[f64], target: f64, load: f64) -> Option<f64> {
    if target <= 0.0 || dry.is_empty() {
        return None;
    }
    let lo0 = dry.iter().copied().fold(f64::INFINITY, f64::min);
    let hi0 = dry.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let total: f64 = crate::math::stable_sum(areas.iter().copied());
    // Above the highest point every cell is flooded: V grows by load·total per metre.
    let (mut lo, mut hi) = (lo0, hi0 + target / (load * total) + 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if volume(dry, areas, mid, load) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

impl Process for Ocean {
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
            FieldSpec::scalar(n("elevation_dry"), Unit::meter(), ""),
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
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::scalar(
                n("elevation"),
                Unit::meter(),
                "Solid-surface elevation above the datum (sea level, or the mean surface without an ocean)",
            ),
            FieldSpec::scalar(
                n("water_depth"),
                Unit::meter(),
                "Depth of ocean water above the solid surface",
            ),
            FieldSpec::new(
                n("ocean_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Sea level, ocean fraction and water budget",
            ),
        ]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let nm = |c: &str| self.names.get(c);
        let dry = inputs.scalar(nm("elevation_dry"))?;
        let rho_s = inputs.number(nm("substrate_density"))?;
        let regime = inputs.text(nm("tectonic_regime"))?;
        let liquid = inputs.number(nm("liquid_water"))? > 0.5;
        let rho_w = self.p.water_density_kg_m3;
        let areas = ctx.grid.areas();
        let total = crate::math::stable_sum(areas.iter().copied());
        let water_m = ctx.planet.hydrosphere.water_gel_m;
        let r = ctx.radius_m();
        let surface_area = total * r * r;

        let ocean_possible = liquid && regime != "ice_shell" && water_m > 0.0;
        if ocean_possible && rho_s <= rho_w {
            return Err(ProcessError::Failed(format!(
                "{TYPE_NAME}: substrate density {rho_s} kg/m³ is not above water density {rho_w} kg/m³"
            )));
        }
        let load = if ocean_possible {
            rho_s / (rho_s - rho_w)
        } else {
            1.0
        };
        let level = if ocean_possible {
            sea_level(dry, areas, water_m * total, load)
        } else {
            None
        };

        let (elevation, depth): (Vec<f64>, Vec<f64>) = match level {
            Some(s) => dry
                .iter()
                .map(|&e| {
                    if e < s {
                        (-(s - e) * load, (s - e) * load)
                    } else {
                        (e - s, 0.0)
                    }
                })
                .unzip(),
            None => {
                let mut m = NeumaierSum::new();
                for (e, a) in dry.iter().zip(areas) {
                    m.add(e * a);
                }
                let mean = m.value() / total;
                (dry.iter().map(|e| e - mean).collect(), vec![0.0; dry.len()])
            }
        };
        let mut ocean_area = NeumaierSum::new();
        let mut volume = NeumaierSum::new();
        for ((d, a), _) in depth.iter().zip(areas).zip(dry) {
            if *d > 0.0 {
                ocean_area.add(*a);
                volume.add(d * a);
            }
        }
        let ocean_fraction = ocean_area.value() / total;
        let placed_m = volume.value() / total;
        let reason = if ocean_possible {
            "liquid water fills the lowest ground"
        } else if water_m <= 0.0 {
            "no water"
        } else if regime == "ice_shell" {
            "water lies beneath the ice shell"
        } else {
            "no stable liquid water at the surface; water not placed (ice and vapour are not modelled yet)"
        };
        let info = serde_json::json!({
            "has_ocean": level.is_some(),
            "reason": reason,
            "datum": if level.is_some() { "sea level" } else { "mean solid surface" },
            "sea_level_dry_m": level,
            "water_loading_factor": load,
            "ocean_fraction": ocean_fraction,
            "land_fraction": 1.0 - ocean_fraction,
            "water_inventory_m": water_m,
            "water_placed_m": placed_m,
            "water_volume_m3": placed_m * surface_area,
            "mean_ocean_depth_m": if ocean_fraction > 0.0 { placed_m / ocean_fraction } else { 0.0 },
            "inland_basins": "not distinguished from the ocean (milestone 3)",
        });
        Ok(vec![
            FieldData::Scalar(elevation),
            FieldData::Scalar(depth),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sea_level_holds_the_water() {
        let dry: Vec<f64> = (0..1000).map(|i| -3000.0 + 6.0 * i as f64).collect();
        let areas = vec![1.0; 1000];
        let load = 3330.0 / 2330.0;
        let target = 900.0 * 1000.0;
        let s = sea_level(&dry, &areas, target, load).unwrap();
        assert!((volume(&dry, &areas, s, load) - target).abs() < 1e-6 * target);
        // Water world: more water than the relief can hold.
        let s2 = sea_level(&dry, &areas, 1e9, load).unwrap();
        assert!(s2 > 3000.0);
        assert!((volume(&dry, &areas, s2, load) - 1e9).abs() < 1e-6 * 1e9);
        assert!(sea_level(&dry, &areas, 0.0, load).is_none());
    }
}

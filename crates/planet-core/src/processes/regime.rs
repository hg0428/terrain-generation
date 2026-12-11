//! `core.tectonic_regime`: decide how a body's lithosphere behaves.
//!
//! Regimes:
//! - `mobile_lid`: plate tectonics (Earth).
//! - `stagnant_lid`: one rigid lid with volcanism (Mars, Venus today; Mercury
//!   also lands here with the default threshold).
//! - `inactive`: a thick, cold lithosphere with no significant internal
//!   resurfacing; the surface is shaped by impacts (the Moon).
//! - `ice_shell`: an ice crust over a water layer (icy moons).
//!
//! Which regime a planet adopts is an open research question. This process
//! uses a transparent heuristic and records every intermediate number, and
//! `regime = "..."` overrides it:
//!
//! 1. Surface heat flux `q = (H / Ur) / A`: radiogenic heat production of the
//!    silicate reservoir divided by the Urey ratio (radiogenic / total heat
//!    loss; the default 0.43 makes Earth's total about 46 TW), per surface area.
//! 2. Conductive lithosphere thickness `L = k (T_m − T_s) / q`.
//! 3. Surface temperature `T_s = T_eq + greenhouse`, with
//!    `T_eq = [F (1 − A) / 4σ]^¼`; liquid water is stable if the pressure is
//!    above water's triple point and `T_s` is between melting and boiling.
//! 4. Decision, in order: surface below freezing with at least
//!    `ice_shell_min_water_m` of water → `ice_shell` (a property of the
//!    hydrosphere, whatever the rock below does; icy moons are heated mostly
//!    by tides, which this process does not model); `L / R` above
//!    `inactive_lithosphere_ratio` → `inactive`; stable liquid water with at
//!    least `mobile_lid_min_water_m` of it → `mobile_lid` (water weakens
//!    faults enough for subduction); otherwise `stagnant_lid`.
//!
//! The default `inactive_lithosphere_ratio` (0.07) is a choice, not a derived
//! value: it lies between present-day Mars (L/R ≈ 0.03 with this model) and
//! the Moon (≈ 0.28). Mercury (≈ 0.05) comes out as a stagnant lid.

use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
use crate::physics;
use crate::process::{FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.tectonic_regime";
pub const DESCRIPTION: &str =
    "Choose mobile-lid, stagnant-lid, inactive or ice-shell tectonics from heat, size and water";

pub const REGIMES: [&str; 4] = ["mobile_lid", "stagnant_lid", "inactive", "ice_shell"];

const INPUTS: [&str; 1] = ["radiogenic_heat"];
const OUTPUTS: [&str; 7] = [
    "tectonic_regime",
    "surface_heat_flux",
    "lithosphere_thickness",
    "surface_temperature",
    "mantle_temperature",
    "liquid_water",
    "regime_info",
];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Force a regime instead of deciding.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regime: Option<String>,
    /// Radiogenic heat / total heat loss. Default 0.43: calibrated so that
    /// Earth's computed heat loss is ≈ 46 TW (Jaupart et al. 2007).
    #[serde(default = "d_urey")]
    pub urey_ratio: f64,
    /// Temperature at the base of the lithosphere (K).
    #[serde(default = "d_tm")]
    pub mantle_temperature_k: f64,
    /// Thermal conductivity of the lithosphere (W m⁻¹ K⁻¹).
    #[serde(default = "d_k")]
    pub conductivity_w_m_k: f64,
    /// L / R above which a body counts as inactive.
    #[serde(default = "d_inactive")]
    pub inactive_lithosphere_ratio: f64,
    /// Liquid water (global equivalent layer, m) needed for a mobile lid.
    #[serde(default = "d_mobile_water")]
    pub mobile_lid_min_water_m: f64,
    /// Water (global equivalent layer, m) needed for an ice shell when frozen.
    #[serde(default = "d_ice_water")]
    pub ice_shell_min_water_m: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_urey() -> f64 {
    0.43
}
fn d_tm() -> f64 {
    1600.0
}
fn d_k() -> f64 {
    3.3
}
fn d_inactive() -> f64 {
    0.07
}
fn d_mobile_water() -> f64 {
    100.0
}
fn d_ice_water() -> f64 {
    10_000.0
}

pub struct Regime {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let bad = |m: &str| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    if let Some(r) = &p.regime {
        if !REGIMES.contains(&r.as_str()) {
            return bad(&format!(
                "regime '{r}' is not one of {}",
                REGIMES.join(", ")
            ));
        }
    }
    if !(p.urey_ratio > 0.0 && p.urey_ratio <= 1.0) {
        return bad("urey_ratio must be within (0, 1]");
    }
    for (name, v) in [
        ("mantle_temperature_k", p.mantle_temperature_k),
        ("conductivity_w_m_k", p.conductivity_w_m_k),
        ("inactive_lithosphere_ratio", p.inactive_lithosphere_ratio),
    ] {
        if !(v.is_finite() && v > 0.0) {
            return bad(&format!("{name} must be positive"));
        }
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Regime { p, names }))
}

/// The regime decision and its diagnostics.
#[derive(Debug, Clone, Serialize)]
pub struct Decision {
    pub regime: String,
    pub reason: String,
    pub surface_heat_flux_w_m2: f64,
    pub lithosphere_thickness_m: f64,
    pub lithosphere_to_radius: f64,
    pub equilibrium_temperature_k: f64,
    pub surface_temperature_k: f64,
    pub mantle_temperature_k: f64,
    pub liquid_water: bool,
    pub water_gel_m: f64,
}

pub fn decide(
    p: &Params,
    planet: &crate::config::PlanetConfig,
    radiogenic_heat_w: f64,
) -> Decision {
    let r = planet.body.radius_m;
    let area = 4.0 * crate::math::PI * r * r;
    let q = radiogenic_heat_w / p.urey_ratio / area;
    let t_eq =
        physics::equilibrium_temperature_k(planet.star.stellar_flux_w_m2, planet.body.bond_albedo);
    let t_s = t_eq + planet.atmosphere.greenhouse_k;
    let dt = (p.mantle_temperature_k - t_s).max(1.0);
    // With no heat flow the lithosphere is as thick as the body.
    let l = if q > 0.0 {
        (p.conductivity_w_m_k * dt / q).min(r)
    } else {
        r
    };
    let liquid = physics::liquid_water_stable(t_s, planet.atmosphere.surface_pressure_pa);
    let water = planet.hydrosphere.water_gel_m;
    let (regime, reason) = if let Some(forced) = &p.regime {
        (forced.clone(), "set by the regime parameter".to_string())
    } else if t_s < physics::WATER_MELTING_K && water >= p.ice_shell_min_water_m {
        (
            "ice_shell".into(),
            format!("frozen surface ({t_s:.0} K) over {water:.0} m of water"),
        )
    } else if l / r > p.inactive_lithosphere_ratio {
        (
            "inactive".into(),
            format!(
                "lithosphere L/R = {:.3} exceeds {}",
                l / r,
                p.inactive_lithosphere_ratio
            ),
        )
    } else if liquid && water >= p.mobile_lid_min_water_m {
        (
            "mobile_lid".into(),
            format!("liquid surface water ({water:.0} m) weakens the lithosphere"),
        )
    } else {
        (
            "stagnant_lid".into(),
            if liquid {
                format!("too little water ({water:.0} m)")
            } else {
                format!("no stable liquid water at {t_s:.0} K")
            },
        )
    };
    Decision {
        regime,
        reason,
        surface_heat_flux_w_m2: q,
        lithosphere_thickness_m: l,
        lithosphere_to_radius: l / r,
        equilibrium_temperature_k: t_eq,
        surface_temperature_k: t_s,
        mantle_temperature_k: p.mantle_temperature_k,
        liquid_water: liquid,
        water_gel_m: water,
    }
}

impl Process for Regime {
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
        vec![FieldSpec::new(
            self.names.get("radiogenic_heat"),
            FieldKind::Global,
            Unit::watt(),
            "",
        )]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::new(
                n("tectonic_regime"),
                FieldKind::Global,
                Unit::dimensionless(),
                "mobile_lid | stagnant_lid | inactive | ice_shell",
            ),
            FieldSpec::new(
                n("surface_heat_flux"),
                FieldKind::Global,
                Unit::heat_flux(),
                "Mean surface heat flux",
            ),
            FieldSpec::new(
                n("lithosphere_thickness"),
                FieldKind::Global,
                Unit::meter(),
                "Mean conductive lithosphere thickness",
            ),
            FieldSpec::new(
                n("surface_temperature"),
                FieldKind::Global,
                Unit::kelvin(),
                "Mean surface temperature",
            ),
            FieldSpec::new(
                n("mantle_temperature"),
                FieldKind::Global,
                Unit::kelvin(),
                "Temperature at the base of the lithosphere",
            ),
            FieldSpec::new(
                n("liquid_water"),
                FieldKind::Global,
                Unit::dimensionless(),
                "1 if liquid surface water is stable, else 0",
            ),
            FieldSpec::new(
                n("regime_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Diagnostics of the decision",
            ),
        ]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let heat = inputs.number(self.names.get("radiogenic_heat"))?;
        let d = decide(&self.p, ctx.planet, heat);
        Ok(vec![
            FieldData::Global(GlobalValue::Text(d.regime.clone())),
            FieldData::Global(GlobalValue::Number(d.surface_heat_flux_w_m2)),
            FieldData::Global(GlobalValue::Number(d.lithosphere_thickness_m)),
            FieldData::Global(GlobalValue::Number(d.surface_temperature_k)),
            FieldData::Global(GlobalValue::Number(d.mantle_temperature_k)),
            FieldData::Global(GlobalValue::Number(if d.liquid_water { 1.0 } else { 0.0 })),
            FieldData::Global(GlobalValue::Record(serde_json::to_value(&d).expect("json"))),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{PlanetConfig, YEAR_S};
    use crate::material::MaterialDatabase;

    /// Regime of a config, with radiogenic heat from its own composition.
    fn regime_of(cfg: &PlanetConfig) -> Decision {
        let bulk =
            crate::composition::resolve(&cfg.composition, &MaterialDatabase::builtin()).unwrap();
        let masses = bulk
            .mass_fractions
            .iter()
            .map(|(k, x)| (k.clone(), x * cfg.body.mass_kg))
            .collect();
        let part = crate::processes::differentiation::partition(
            &masses,
            bulk.iron_metal_fraction,
            &bulk.metal_silicate_ratio,
        );
        let heat = physics::radiogenic_heat_w(&part.silicate, cfg.body.age_s);
        let p: Params = serde_json::from_value(serde_json::json!({})).unwrap();
        decide(&p, cfg, heat)
    }

    #[test]
    fn presets_get_their_known_regimes() {
        let earth = regime_of(&PlanetConfig::preset("earth-like").unwrap());
        assert_eq!(earth.regime, "mobile_lid", "{}", earth.reason);
        // Earth's surface heat flow is ≈ 0.09 W/m² (≈ 46 TW); the Urey ratio is calibrated to it.
        assert!(
            (0.075..0.11).contains(&earth.surface_heat_flux_w_m2),
            "{}",
            earth.surface_heat_flux_w_m2
        );
        assert!((280.0..295.0).contains(&earth.surface_temperature_k));

        let mars = regime_of(&PlanetConfig::preset("mars-like").unwrap());
        assert_eq!(mars.regime, "stagnant_lid", "{}", mars.reason);
        assert!(!mars.liquid_water);

        let moon = regime_of(&PlanetConfig::preset("airless-moon").unwrap());
        assert_eq!(moon.regime, "inactive", "{}", moon.reason);
    }

    #[test]
    fn non_preset_bodies() {
        let base = PlanetConfig::preset("earth-like").unwrap();

        // Venus-like: Earth composition, thick CO2 atmosphere, almost no water.
        let mut venus = base.clone();
        venus.body.radius_m = 6.0518e6;
        venus.body.mass_kg = 4.8675e24;
        venus.star.stellar_flux_w_m2 = 2601.0;
        venus.body.bond_albedo = 0.76;
        venus.atmosphere.surface_pressure_pa = 9.2e6;
        venus.atmosphere.greenhouse_k = 508.0;
        venus.hydrosphere.water_gel_m = 0.0;
        let v = regime_of(&venus);
        assert_eq!(v.regime, "stagnant_lid", "{}", v.reason);
        assert!(v.surface_temperature_k > 700.0);

        // Mercury-like: hot airless small planet. Stagnant lid with the default threshold.
        let mut mercury = base.clone();
        mercury.body.radius_m = 2.4397e6;
        mercury.body.mass_kg = 3.3011e23;
        mercury.star.stellar_flux_w_m2 = 9116.0;
        mercury.body.bond_albedo = 0.088;
        mercury.atmosphere.surface_pressure_pa = 0.0;
        mercury.atmosphere.greenhouse_k = 0.0;
        mercury.hydrosphere.water_gel_m = 0.0;
        let m = regime_of(&mercury);
        assert_eq!(m.regime, "stagnant_lid", "{}", m.reason);
        assert!(
            m.lithosphere_to_radius > 0.03 && m.lithosphere_to_radius < 0.07,
            "{}",
            m.lithosphere_to_radius
        );

        // Europa-like: small, cold, with a thick water layer → ice shell,
        // even though its rocky lithosphere alone would count as inactive.
        let mut europa = base.clone();
        europa.body.radius_m = 1.5608e6;
        europa.body.mass_kg = 4.80e22;
        europa.star.stellar_flux_w_m2 = 50.0;
        europa.body.bond_albedo = 0.68;
        europa.atmosphere.surface_pressure_pa = 0.0;
        europa.atmosphere.greenhouse_k = 0.0;
        europa.hydrosphere.water_gel_m = 100_000.0;
        let e = regime_of(&europa);
        assert_eq!(e.regime, "ice_shell", "{}", e.reason);
        assert!(e.lithosphere_to_radius > 0.07);

        // Earth without water: a stagnant lid.
        let mut dry = base.clone();
        dry.hydrosphere.water_gel_m = 0.0;
        assert_eq!(regime_of(&dry).regime, "stagnant_lid");

        // A young Earth produces more heat (more ⁴⁰K and ²³⁵U).
        let mut young = base.clone();
        young.body.age_s = 1.0e9 * YEAR_S;
        assert!(regime_of(&young).surface_heat_flux_w_m2 > earth_flux(&base));
    }

    fn earth_flux(c: &PlanetConfig) -> f64 {
        regime_of(c).surface_heat_flux_w_m2
    }
}

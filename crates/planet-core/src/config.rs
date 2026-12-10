//! Planet configuration.
//!
//! A [`PlanetConfig`] fully determines a generated planet (together with the
//! engine version): physical parameters, seed, grid resolution, material
//! overlays and the pipeline stages to run. Configs are TOML files; all
//! quantities are SI, with the unit in the key name where it helps
//! (`radius_m`, `rotation_period_s`, ...).
//!
//! Nothing here assumes Earth. The presets (Earth-like, Mars-like, airless
//! moon, small test planet) are just data.

use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Newtonian constant of gravitation (CODATA 2018), m³ kg⁻¹ s⁻².
pub const GRAVITATIONAL_CONSTANT: f64 = 6.674_30e-11;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlanetConfig {
    pub name: String,
    /// Master seed. Every process derives its own seed from this and its stage id.
    pub seed: u64,
    pub body: BodyParams,
    pub orbit: OrbitParams,
    pub star: StarParams,
    pub grid: GridParams,
    #[serde(default)]
    pub materials: MaterialParams,
    /// Pipeline stages. When empty, the engine's default pipeline is used.
    #[serde(default, rename = "stage", skip_serializing_if = "Vec::is_empty")]
    pub stages: Vec<StageConfig>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BodyParams {
    /// Mean radius.
    pub radius_m: f64,
    pub mass_kg: f64,
    /// Sidereal rotation period; negative for retrograde rotation.
    pub rotation_period_s: f64,
    /// Obliquity, 0–180°.
    pub axial_tilt_deg: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OrbitParams {
    pub orbital_period_s: f64,
    pub eccentricity: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StarParams {
    /// Mean stellar flux at the planet's orbit.
    pub stellar_flux_w_m2: f64,
}

/// Grid resolution: give exactly one of `level` or `target_spacing_m`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GridParams {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<u32>,
    /// Desired mean cell spacing; the smallest level achieving it is used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_spacing_m: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MaterialParams {
    /// Extra material database directories, applied over the built-in database in order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub overlay_dirs: Vec<PathBuf>,
}

/// One pipeline stage: an instance of a registered process type.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StageConfig {
    /// Unique stage id. Also the label its random seed is derived from.
    pub id: String,
    /// Registered process type, e.g. `core.test_noise`.
    pub process: String,
    /// Process parameters; each process validates its own.
    #[serde(default = "empty_table")]
    pub params: toml::Table,
}

fn empty_table() -> toml::Table {
    toml::Table::new()
}

#[derive(Debug, thiserror::Error)]
pub enum ConfigError {
    #[error("cannot parse planet config: {0}")]
    Parse(String),
    #[error("invalid planet config: {0}")]
    Invalid(String),
    #[error("unknown preset '{0}' (available: {1})")]
    UnknownPreset(String, String),
    #[error("i/o error reading {path}: {source}")]
    Io { path: String, source: std::io::Error },
}

const PRESETS: &[(&str, &str)] = &[
    ("earth-like", include_str!("../data/presets/earth_like.toml")),
    ("mars-like", include_str!("../data/presets/mars_like.toml")),
    ("airless-moon", include_str!("../data/presets/airless_moon.toml")),
    ("small-test", include_str!("../data/presets/small_test.toml")),
];

impl PlanetConfig {
    pub fn preset_names() -> Vec<&'static str> {
        PRESETS.iter().map(|p| p.0).collect()
    }

    pub fn preset(name: &str) -> Result<Self, ConfigError> {
        let text = PRESETS
            .iter()
            .find(|p| p.0 == name)
            .map(|p| p.1)
            .ok_or_else(|| ConfigError::UnknownPreset(name.to_string(), Self::preset_names().join(", ")))?;
        Self::from_toml(text)
    }

    pub fn from_toml(text: &str) -> Result<Self, ConfigError> {
        let cfg: Self = toml::from_str(text).map_err(|e| ConfigError::Parse(e.to_string()))?;
        cfg.validate()?;
        Ok(cfg)
    }

    pub fn load(path: &std::path::Path) -> Result<Self, ConfigError> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| ConfigError::Io { path: path.display().to_string(), source: e })?;
        let mut cfg = Self::from_toml(&text)?;
        // Relative overlay directories are relative to the config file.
        if let Some(base) = path.parent() {
            for d in &mut cfg.materials.overlay_dirs {
                if d.is_relative() {
                    *d = base.join(&*d);
                }
            }
        }
        Ok(cfg)
    }

    pub fn to_toml(&self) -> String {
        toml::to_string_pretty(self).expect("config is always serializable")
    }

    pub fn validate(&self) -> Result<(), ConfigError> {
        let bad = |m: String| Err(ConfigError::Invalid(m));
        let pos = |v: f64| v.is_finite() && v > 0.0;
        if !pos(self.body.radius_m) {
            return bad(format!("body.radius_m must be positive, got {}", self.body.radius_m));
        }
        if !pos(self.body.mass_kg) {
            return bad(format!("body.mass_kg must be positive, got {}", self.body.mass_kg));
        }
        if !(self.body.rotation_period_s.is_finite() && self.body.rotation_period_s != 0.0) {
            return bad("body.rotation_period_s must be finite and non-zero (negative = retrograde)".into());
        }
        if !(0.0..=180.0).contains(&self.body.axial_tilt_deg) {
            return bad(format!("body.axial_tilt_deg must be within 0–180, got {}", self.body.axial_tilt_deg));
        }
        if !pos(self.orbit.orbital_period_s) {
            return bad("orbit.orbital_period_s must be positive".into());
        }
        if !(0.0..1.0).contains(&self.orbit.eccentricity) {
            return bad(format!("orbit.eccentricity must be within [0, 1), got {}", self.orbit.eccentricity));
        }
        if !(self.star.stellar_flux_w_m2.is_finite() && self.star.stellar_flux_w_m2 >= 0.0) {
            return bad("star.stellar_flux_w_m2 must be non-negative".into());
        }
        match (self.grid.level, self.grid.target_spacing_m) {
            (Some(l), None) if l > crate::grid::geodesic::MAX_LEVEL => {
                return bad(format!("grid.level {l} exceeds maximum {}", crate::grid::geodesic::MAX_LEVEL));
            }
            (Some(_), None) => {}
            (None, Some(s)) if pos(s) => {}
            (None, Some(s)) => return bad(format!("grid.target_spacing_m must be positive, got {s}")),
            _ => return bad("give exactly one of grid.level or grid.target_spacing_m".into()),
        }
        let mut ids = std::collections::BTreeSet::new();
        for s in &self.stages {
            if s.id.is_empty() || !ids.insert(s.id.as_str()) {
                return bad(format!("stage id '{}' is empty or duplicated", s.id));
            }
        }
        Ok(())
    }

    /// Grid level implied by the grid parameters.
    pub fn grid_level(&self) -> u32 {
        match (self.grid.level, self.grid.target_spacing_m) {
            (Some(l), _) => l,
            (None, Some(s)) => crate::grid::geodesic::level_for_spacing(self.body.radius_m, s),
            (None, None) => unreachable!("validated config"),
        }
    }

    /// Surface gravity from mass and radius (m/s²).
    pub fn surface_gravity_m_s2(&self) -> f64 {
        GRAVITATIONAL_CONSTANT * self.body.mass_kg / (self.body.radius_m * self.body.radius_m)
    }

    /// Mean bulk density (kg/m³).
    pub fn bulk_density_kg_m3(&self) -> f64 {
        let r = self.body.radius_m;
        self.body.mass_kg / (4.0 / 3.0 * crate::math::PI * r * r * r)
    }

    /// Canonical JSON of the physical parameters only (no name, stages or
    /// overlay paths). Part of every stage hash: any physical change invalidates
    /// cached results, renaming a planet does not.
    pub fn physical_params_json(&self) -> serde_json::Value {
        serde_json::json!({
            "body": self.body,
            "orbit": self.orbit,
            "star": self.star,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn presets_parse_and_are_plausible() {
        for name in PlanetConfig::preset_names() {
            let c = PlanetConfig::preset(name).unwrap();
            let rho = c.bulk_density_kg_m3();
            assert!((1000.0..10_000.0).contains(&rho), "{name}: density {rho}");
        }
        let earth = PlanetConfig::preset("earth-like").unwrap();
        assert!((earth.surface_gravity_m_s2() - 9.82).abs() < 0.02);
        let mars = PlanetConfig::preset("mars-like").unwrap();
        assert!((mars.surface_gravity_m_s2() - 3.73).abs() < 0.02);
        assert_eq!(earth.grid_level(), 8);
    }

    #[test]
    fn roundtrip_toml() {
        let c = PlanetConfig::preset("mars-like").unwrap();
        let back = PlanetConfig::from_toml(&c.to_toml()).unwrap();
        assert_eq!(c, back);
    }

    #[test]
    fn rejects_invalid() {
        let mut c = PlanetConfig::preset("small-test").unwrap();
        c.orbit.eccentricity = 1.0;
        assert!(c.validate().is_err());
        let mut c = PlanetConfig::preset("small-test").unwrap();
        c.grid.target_spacing_m = Some(1000.0);
        assert!(c.validate().is_err(), "both level and spacing given");
        assert!(PlanetConfig::from_toml("name = 'x'\nseed = 1\nbogus = 3\n").is_err());
        assert!(matches!(PlanetConfig::preset("venus"), Err(ConfigError::UnknownPreset(..))));
    }
}

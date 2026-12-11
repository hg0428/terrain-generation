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
/// Julian year (s), used to convert ages and rates for display and defaults.
pub const YEAR_S: f64 = 365.25 * 86_400.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlanetConfig {
    pub name: String,
    /// Master seed. Every process derives its own seed from this and its stage id.
    pub seed: u64,
    pub body: BodyParams,
    pub orbit: OrbitParams,
    pub star: StarParams,
    /// Bulk chemistry. Defaults to the `earth` reference composition.
    #[serde(default)]
    pub composition: CompositionParams,
    /// Surface water inventory. Defaults to none.
    #[serde(default)]
    pub hydrosphere: HydrosphereParams,
    /// Atmosphere. Defaults to none (airless).
    #[serde(default)]
    pub atmosphere: AtmosphereParams,
    pub grid: GridParams,
    #[serde(default)]
    pub materials: MaterialParams,
    /// Pipeline stages. When empty, the engine's default pipeline is used.
    #[serde(default, rename = "stage", skip_serializing_if = "Vec::is_empty")]
    pub stages: Vec<StageConfig>,
    /// Parameter overrides by stage id, merged key by key into the params of
    /// the stages above (or of the default pipeline). Lets a config change a
    /// few parameters without writing out the whole pipeline.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub stage_params: std::collections::BTreeMap<String, toml::Table>,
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
    /// Time since formation. Sets radiogenic heating and the span of the
    /// impact record. Default 4.5 Gyr. Isotope ratios at formation are taken
    /// to be the Solar System's initial ratios (4.567 Gyr ago), i.e. the body
    /// is assumed to form when its system does; for a body that formed tens of
    /// Myr later this overstates ⁴⁰K and ²³⁵U slightly (≈2% for 27 Myr of ⁴⁰K).
    #[serde(default = "default_age")]
    pub age_s: f64,
    /// Bond albedo (fraction of incident stellar energy reflected). Default 0.3.
    #[serde(default = "default_albedo")]
    pub bond_albedo: f64,
}

fn default_age() -> f64 {
    4.5e9 * YEAR_S
}
fn default_albedo() -> f64 {
    0.3
}

/// Bulk composition of the whole planet (core + silicate).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompositionParams {
    /// Reference bulk composition (see `planet compositions`).
    #[serde(default = "default_reference")]
    pub reference: String,
    /// Element mass fractions overriding entries of the reference; the result
    /// is renormalized to sum to 1.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub bulk: std::collections::BTreeMap<String, f64>,
    /// Fraction of the planet's iron that is metallic and segregates into the
    /// core (the oxidation-state knob). Defaults to the reference's value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub iron_metal_fraction: Option<f64>,
    /// Metal/silicate concentration ratios overriding the reference's (or the
    /// default) partitioning, per element. Fe is set by `iron_metal_fraction`.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub metal_silicate_ratio: std::collections::BTreeMap<String, f64>,
}

fn default_reference() -> String {
    "earth".into()
}

impl Default for CompositionParams {
    fn default() -> Self {
        Self {
            reference: default_reference(),
            bulk: Default::default(),
            iron_metal_fraction: None,
            metal_silicate_ratio: Default::default(),
        }
    }
}

/// Surface water inventory.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HydrosphereParams {
    /// Surface water as a global equivalent layer: the depth it would have if
    /// spread evenly over the whole planet (m). Earth's oceans ≈ 2.6 km.
    #[serde(default)]
    pub water_gel_m: f64,
}

/// Atmosphere, as far as milestone 2 needs it.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AtmosphereParams {
    /// Mean surface pressure (Pa).
    #[serde(default)]
    pub surface_pressure_pa: f64,
    /// Warming of the mean surface above the radiative equilibrium temperature
    /// (K). A stand-in until the climate model (milestone 4) computes it.
    #[serde(default)]
    pub greenhouse_k: f64,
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

/// Merge `over` into `base`: tables merge key by key, recursively; any other
/// value replaces the one in `base`.
fn merge_table(base: &mut toml::Table, over: &toml::Table) {
    for (k, v) in over {
        match (base.get_mut(k), v) {
            (Some(toml::Value::Table(b)), toml::Value::Table(o)) => merge_table(b, o),
            _ => {
                base.insert(k.clone(), v.clone());
            }
        }
    }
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
    Io {
        path: String,
        source: std::io::Error,
    },
}

const PRESETS: &[(&str, &str)] = &[
    (
        "earth-like",
        include_str!("../data/presets/earth_like.toml"),
    ),
    ("mars-like", include_str!("../data/presets/mars_like.toml")),
    (
        "airless-moon",
        include_str!("../data/presets/airless_moon.toml"),
    ),
    (
        "small-test",
        include_str!("../data/presets/small_test.toml"),
    ),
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
            .ok_or_else(|| {
                ConfigError::UnknownPreset(name.to_string(), Self::preset_names().join(", "))
            })?;
        Self::from_toml(text)
    }

    pub fn from_toml(text: &str) -> Result<Self, ConfigError> {
        let cfg: Self = toml::from_str(text).map_err(|e| ConfigError::Parse(e.to_string()))?;
        cfg.validate()?;
        Ok(cfg)
    }

    pub fn load(path: &std::path::Path) -> Result<Self, ConfigError> {
        let text = std::fs::read_to_string(path).map_err(|e| ConfigError::Io {
            path: path.display().to_string(),
            source: e,
        })?;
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
            return bad(format!(
                "body.radius_m must be positive, got {}",
                self.body.radius_m
            ));
        }
        if !pos(self.body.mass_kg) {
            return bad(format!(
                "body.mass_kg must be positive, got {}",
                self.body.mass_kg
            ));
        }
        if !(self.body.rotation_period_s.is_finite() && self.body.rotation_period_s != 0.0) {
            return bad(
                "body.rotation_period_s must be finite and non-zero (negative = retrograde)".into(),
            );
        }
        if !(0.0..=180.0).contains(&self.body.axial_tilt_deg) {
            return bad(format!(
                "body.axial_tilt_deg must be within 0–180, got {}",
                self.body.axial_tilt_deg
            ));
        }
        if !pos(self.orbit.orbital_period_s) {
            return bad("orbit.orbital_period_s must be positive".into());
        }
        if !(0.0..1.0).contains(&self.orbit.eccentricity) {
            return bad(format!(
                "orbit.eccentricity must be within [0, 1), got {}",
                self.orbit.eccentricity
            ));
        }
        if !(self.star.stellar_flux_w_m2.is_finite() && self.star.stellar_flux_w_m2 >= 0.0) {
            return bad("star.stellar_flux_w_m2 must be non-negative".into());
        }
        if !pos(self.body.age_s) {
            return bad("body.age_s must be positive".into());
        }
        if !(0.0..=1.0).contains(&self.body.bond_albedo) {
            return bad(format!(
                "body.bond_albedo must be within 0–1, got {}",
                self.body.bond_albedo
            ));
        }
        if !crate::composition::reference_names().contains(&self.composition.reference.as_str()) {
            return bad(format!(
                "composition.reference '{}' is unknown (available: {})",
                self.composition.reference,
                crate::composition::reference_names().join(", ")
            ));
        }
        for (k, v) in &self.composition.bulk {
            if !(v.is_finite() && *v >= 0.0) {
                return bad(format!(
                    "composition.bulk.{k} must be a non-negative mass fraction"
                ));
            }
        }
        if let Some(f) = self.composition.iron_metal_fraction {
            if !(0.0..=1.0).contains(&f) {
                return bad(format!(
                    "composition.iron_metal_fraction must be within 0–1, got {f}"
                ));
            }
        }
        if !(self.hydrosphere.water_gel_m.is_finite() && self.hydrosphere.water_gel_m >= 0.0) {
            return bad("hydrosphere.water_gel_m must be non-negative".into());
        }
        if !(self.atmosphere.surface_pressure_pa.is_finite()
            && self.atmosphere.surface_pressure_pa >= 0.0)
        {
            return bad("atmosphere.surface_pressure_pa must be non-negative".into());
        }
        if !self.atmosphere.greenhouse_k.is_finite() {
            return bad("atmosphere.greenhouse_k must be finite".into());
        }
        match (self.grid.level, self.grid.target_spacing_m) {
            (Some(l), None) if l > crate::grid::geodesic::MAX_LEVEL => {
                return bad(format!(
                    "grid.level {l} exceeds maximum {}",
                    crate::grid::geodesic::MAX_LEVEL
                ));
            }
            (Some(_), None) => {}
            (None, Some(s)) if pos(s) => {}
            (None, Some(s)) => {
                return bad(format!("grid.target_spacing_m must be positive, got {s}"));
            }
            _ => return bad("give exactly one of grid.level or grid.target_spacing_m".into()),
        }
        let mut ids = std::collections::BTreeSet::new();
        for s in &self.stages {
            if s.id.is_empty() || !ids.insert(s.id.as_str()) {
                return bad(format!("stage id '{}' is empty or duplicated", s.id));
            }
        }
        self.resolved_stages()?;
        Ok(())
    }

    /// The stages to run: the listed ones (or the default pipeline when none
    /// are listed) with `stage_params` merged in. The merge is recursive:
    /// where both sides hold a table, keys merge one by one at every depth,
    /// so overriding `volcanism.source_depth_start_m` keeps the other
    /// `volcanism` keys. Any other value is replaced. Fails if
    /// `stage_params` names a stage that does not exist.
    pub fn resolved_stages(&self) -> Result<Vec<StageConfig>, ConfigError> {
        let mut stages = if self.stages.is_empty() {
            crate::processes::default_stages()
        } else {
            self.stages.clone()
        };
        for (id, overrides) in &self.stage_params {
            let Some(stage) = stages.iter_mut().find(|s| &s.id == id) else {
                let known: Vec<&str> = stages.iter().map(|s| s.id.as_str()).collect();
                return Err(ConfigError::Invalid(format!(
                    "stage_params.{id}: no such stage (stages: {})",
                    known.join(", ")
                )));
            };
            merge_table(&mut stage.params, overrides);
        }
        Ok(stages)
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
    /// overlay paths). Every physical section must be listed here, or the cache
    /// would reuse results computed for a different planet. Part of every stage hash: any physical change invalidates
    /// cached results, renaming a planet does not.
    pub fn physical_params_json(&self) -> serde_json::Value {
        serde_json::json!({
            "body": self.body,
            "orbit": self.orbit,
            "star": self.star,
            "composition": self.composition,
            "hydrosphere": self.hydrosphere,
            "atmosphere": self.atmosphere,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stage_params_merge_nested_tables() {
        let mut c = PlanetConfig::preset("airless-moon").unwrap();
        c.stages = crate::processes::default_stages();
        let sh = c
            .stages
            .iter_mut()
            .find(|s| s.id == "surface_history")
            .unwrap();
        sh.params = toml::from_str("[volcanism]\nvolume_gel_m = 50.0\nepisodes = 7\n").unwrap();
        c.stage_params.insert(
            "surface_history".into(),
            toml::from_str("[volcanism]\nsource_depth_start_m = 80000.0\n").unwrap(),
        );
        let resolved = c.resolved_stages().unwrap();
        let v = resolved
            .iter()
            .find(|s| s.id == "surface_history")
            .unwrap()
            .params["volcanism"]
            .as_table()
            .unwrap()
            .clone();
        assert_eq!(
            v["volume_gel_m"].as_float(),
            Some(50.0),
            "sibling key lost: {v:?}"
        );
        assert_eq!(v["episodes"].as_integer(), Some(7));
        assert_eq!(v["source_depth_start_m"].as_float(), Some(80000.0));
        // A non-table override still replaces.
        c.stage_params.insert(
            "surface_history".into(),
            toml::from_str("volcanism = 3\n").unwrap(),
        );
        let resolved = c.resolved_stages().unwrap();
        assert_eq!(
            resolved
                .iter()
                .find(|s| s.id == "surface_history")
                .unwrap()
                .params["volcanism"]
                .as_integer(),
            Some(3)
        );
    }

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
    fn every_physical_section_affects_the_hash() {
        let base = PlanetConfig::preset("small-test").unwrap();
        let h = |c: &PlanetConfig| c.physical_params_json().to_string();
        let mut variants = Vec::new();
        let mut c = base.clone();
        c.body.age_s *= 0.5;
        variants.push(c);
        let mut c = base.clone();
        c.body.bond_albedo = 0.5;
        variants.push(c);
        let mut c = base.clone();
        c.composition.iron_metal_fraction = Some(0.5);
        variants.push(c);
        let mut c = base.clone();
        c.hydrosphere.water_gel_m = 10.0;
        variants.push(c);
        let mut c = base.clone();
        c.atmosphere.greenhouse_k = 3.0;
        variants.push(c);
        for v in &variants {
            assert_ne!(h(v), h(&base));
        }
        // Every top-level config key except these is physical and must be hashed.
        // (`stage_params` changes stage params, which are hashed per stage.)
        let non_physical = ["name", "seed", "grid", "materials", "stage", "stage_params"];
        let toml: toml::Table = toml::from_str(&base.to_toml()).unwrap();
        let json = base.physical_params_json();
        for key in toml.keys() {
            assert!(
                non_physical.contains(&key.as_str()) || json.get(key).is_some(),
                "'{key}' is not in physical_params_json"
            );
        }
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
        assert!(matches!(
            PlanetConfig::preset("venus"),
            Err(ConfigError::UnknownPreset(..))
        ));
    }
}

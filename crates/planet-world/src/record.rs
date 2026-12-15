//! The planet record ([docs/planet_record_schema.md](../../../docs/planet_record_schema.md)):
//! what the core simulation writes once and the world function reads.
//!
//! This is the in-memory form. Only the fields the slice uses so far are present; every other
//! schema field is listed in [`Manifest::not_adapted`] with a reason, so nothing is silently
//! missing. Fields that do not apply to the body are listed in [`Manifest::absent`].

use planet_core::grid::{GeodesicGrid, SphereGrid};
use planet_core::math::Vec3;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Version of the record schema this crate reads.
pub const SCHEMA_VERSION: u32 = 1;

/// How a field was produced (schema §9).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProvenanceClass {
    /// A physical process inside its validity range.
    Simulated,
    /// Set from an input or a table, not simulated.
    Assigned,
    /// Converted from another field by a stated rule.
    Adapter,
    /// A labelled placeholder that a later stage replaces.
    StandIn,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Provenance {
    pub class: ProvenanceClass,
    /// Producing stage or rule.
    pub source: String,
    pub note: String,
}

/// Planet-wide values (schema §3), as far as the slice has them.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    pub schema_version: u32,
    /// Version of the engine that produced the record.
    pub generator_version: String,
    pub seed: u64,
    /// blake3 of the planet config (TOML), or a label for synthetic records.
    pub config_hash: String,
    pub material_db_hash: String,
    pub body_name: String,
    /// Elevation datum: every height is metres above this radius.
    pub reference_radius_m: f64,
    /// Finest scale at which the per-cell fields are resolved (schema §2).
    pub effective_resolution_m: f64,
    /// In the elevation datum. `None` without a global sea (then listed in `absent`).
    pub sea_level_m: Option<f64>,
    /// Fields that do not apply to this body, with the reason.
    pub absent: BTreeMap<String, String>,
    /// Schema fields that apply but are not in this record yet, with the reason.
    pub not_adapted: BTreeMap<String, String>,
    pub provenance: BTreeMap<String, Provenance>,
}

/// A categorical field: per-cell indices into `labels`.
#[derive(Debug, Clone, PartialEq)]
pub struct Categorical {
    pub values: Vec<u32>,
    pub labels: Vec<String>,
}

/// The record. Per-cell fields are area means over the cells of `grid`.
#[derive(Debug, Clone)]
pub struct Record {
    pub manifest: Manifest,
    pub grid: Arc<GeodesicGrid>,
    /// Solid surface above the reference radius, m (schema §4).
    pub surface_elevation_m: Vec<f64>,
    pub surface_age_s: Option<Vec<f64>>,
    pub crust_type: Option<Categorical>,
    pub tectonic_setting: Option<Categorical>,
}

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum RecordError {
    #[error("record schema version {found}, this crate reads {expected}")]
    SchemaVersion { found: u32, expected: u32 },
    #[error("field '{field}' has {found} values for {expected} cells")]
    Length {
        field: String,
        found: usize,
        expected: usize,
    },
    #[error("field '{field}' is not finite at cell {cell}")]
    NotFinite { field: String, cell: usize },
    #[error("categorical field '{field}' has index {index} at cell {cell} beyond its labels")]
    Label {
        field: String,
        cell: usize,
        index: u32,
    },
    #[error("{0}")]
    Manifest(String),
}

impl Record {
    pub fn cell_count(&self) -> usize {
        self.grid.cell_count()
    }

    /// Record invariants the slice's fields can break (schema §11, items 1 and 6).
    pub fn validate(&self) -> Result<(), RecordError> {
        let m = &self.manifest;
        if m.schema_version != SCHEMA_VERSION {
            return Err(RecordError::SchemaVersion {
                found: m.schema_version,
                expected: SCHEMA_VERSION,
            });
        }
        if !(m.effective_resolution_m.is_finite() && m.effective_resolution_m > 0.0) {
            return Err(RecordError::Manifest(
                "effective resolution must be finite and > 0".into(),
            ));
        }
        if !(m.reference_radius_m.is_finite() && m.reference_radius_m > 0.0) {
            return Err(RecordError::Manifest(
                "reference radius must be finite and > 0".into(),
            ));
        }
        match m.sea_level_m {
            Some(s) if !s.is_finite() => {
                return Err(RecordError::Manifest("sea level is not finite".into()));
            }
            None if !m.absent.contains_key("sea_level_m") => {
                return Err(RecordError::Manifest(
                    "sea level is missing but not listed as absent".into(),
                ));
            }
            Some(_) if m.absent.contains_key("sea_level_m") => {
                return Err(RecordError::Manifest(
                    "sea level is present and listed as absent".into(),
                ));
            }
            _ => {}
        }
        let n = self.cell_count();
        let finite = |field: &str, v: &[f64]| -> Result<(), RecordError> {
            if v.len() != n {
                return Err(RecordError::Length {
                    field: field.into(),
                    found: v.len(),
                    expected: n,
                });
            }
            match v.iter().position(|x| !x.is_finite()) {
                Some(cell) => Err(RecordError::NotFinite {
                    field: field.into(),
                    cell,
                }),
                None => Ok(()),
            }
        };
        finite("surface_elevation_m", &self.surface_elevation_m)?;
        if let Some(a) = &self.surface_age_s {
            finite("surface_age_s", a)?;
        }
        for (name, c) in [
            ("crust_type", &self.crust_type),
            ("tectonic_setting", &self.tectonic_setting),
        ] {
            if let Some(c) = c {
                if c.values.len() != n {
                    return Err(RecordError::Length {
                        field: name.into(),
                        found: c.values.len(),
                        expected: n,
                    });
                }
                if let Some(cell) = c.values.iter().position(|&i| i as usize >= c.labels.len()) {
                    return Err(RecordError::Label {
                        field: name.into(),
                        cell,
                        index: c.values[cell],
                    });
                }
            }
        }
        for field in ["surface_elevation_m"] {
            if !m.provenance.contains_key(field) {
                return Err(RecordError::Manifest(format!(
                    "field '{field}' has no provenance"
                )));
            }
        }
        Ok(())
    }

    /// A record built from a function of direction, for tests and experiments. Each cell gets
    /// the function's value at its centre (labelled `stand_in`, not a true area mean). The
    /// caller must supply a function resolved at `effective_resolution_m` (schema §2).
    pub fn synthetic(
        level: u32,
        radius_m: f64,
        effective_resolution_m: f64,
        seed: u64,
        sea_level_m: Option<f64>,
        elevation: impl Fn(Vec3) -> f64 + Sync,
    ) -> Self {
        use rayon::prelude::*;
        let grid = Arc::new(GeodesicGrid::new(level).expect("grid level"));
        let z: Vec<f64> = grid.positions().par_iter().map(|&p| elevation(p)).collect();
        let mut absent = BTreeMap::new();
        if sea_level_m.is_none() {
            absent.insert(
                "sea_level_m".into(),
                "synthetic record without a sea".into(),
            );
        }
        let mut provenance = BTreeMap::new();
        provenance.insert(
            "surface_elevation_m".into(),
            Provenance {
                class: ProvenanceClass::StandIn,
                source: "Record::synthetic".into(),
                note: "function value at the cell centre".into(),
            },
        );
        Self {
            manifest: Manifest {
                schema_version: SCHEMA_VERSION,
                generator_version: format!("planet-world {}", env!("CARGO_PKG_VERSION")),
                seed,
                config_hash: "synthetic".into(),
                material_db_hash: "none".into(),
                body_name: "synthetic".into(),
                reference_radius_m: radius_m,
                effective_resolution_m,
                sea_level_m,
                absent,
                not_adapted: BTreeMap::new(),
                provenance,
            },
            grid,
            surface_elevation_m: z,
            surface_age_s: None,
            crust_type: None,
            tectonic_setting: None,
        }
    }
}

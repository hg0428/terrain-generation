//! Fills the record schema from today's pipeline output (schema §12).
//!
//! The adapter converts what exists and lists everything else in `not_adapted` with the
//! reason. Callers generate the world from config and seed first; the adapter never relies on
//! saved scratch worlds.

use crate::record::{
    Categorical, Manifest, Provenance, ProvenanceClass, Record, RecordError, SCHEMA_VERSION,
};
use planet_core::field::{Field, FieldData};
use planet_core::grid::{GeodesicGrid, SphereGrid};
use planet_core::world::World;
use std::collections::BTreeMap;
use std::sync::Arc;

/// Largest accepted disagreement between the two routes to land elevation (m). Both come from
/// the same numbers, so they agree exactly in practice; this only absorbs rounding.
const DATUM_TOLERANCE_M: f64 = 1e-6;

#[derive(Debug, thiserror::Error)]
pub enum AdaptError {
    #[error("the world has no field '{0}'")]
    Missing(String),
    #[error("field '{0}' has an unexpected kind")]
    Kind(String),
    #[error("{0}")]
    Inconsistent(String),
    #[error(transparent)]
    Record(#[from] RecordError),
}

fn scalar<'a>(w: &'a World, name: &str) -> Result<&'a [f64], AdaptError> {
    w.field(name)
        .ok_or_else(|| AdaptError::Missing(name.into()))?
        .as_scalar()
        .ok_or_else(|| AdaptError::Kind(name.into()))
}

fn categorical(f: &Field) -> Option<Categorical> {
    match &f.data {
        FieldData::Categorical(c) => Some(Categorical {
            values: c.values.clone(),
            labels: c.labels.clone(),
        }),
        _ => None,
    }
}

fn prov(class: ProvenanceClass, source: &str, note: &str) -> Provenance {
    Provenance {
        class,
        source: source.into(),
        note: note.into(),
    }
}

/// Schema fields the adapter does not fill yet, with the reason (slice part 1).
fn not_adapted() -> BTreeMap<String, String> {
    let later = "adapter not written yet (slice part 2)";
    let mut m = BTreeMap::new();
    for (k, v) in [
        ("ice_thickness_m", "no ice model in the pipeline"),
        ("plate_velocity_m_s", later),
        ("uplift_rate_m_s", later),
        ("erosion_rate_m_s", later),
        (
            "heat_flow_w_m2",
            "only a planet-wide value exists (stand-in pending)",
        ),
        ("column", later),
        ("structure", "not simulated (stand-in pending)"),
        ("craters", later),
        ("volcanoes", later),
        ("faults", "not simulated"),
        ("intrusions", "not simulated"),
        (
            "flow_receiver",
            "computed inside core.landscape but not output yet",
        ),
        (
            "water_body",
            "inland basins are not distinguished from the ocean yet",
        ),
        ("drainage_area_m2", later),
        ("discharge_m3_s", "no climate (stand-in pending)"),
        ("drainage_basin", later),
        ("river_graph", "needs the routing export"),
        ("lakes", "needs the routing export"),
        ("climate", "no climate model (stand-in pending)"),
    ] {
        m.insert(k.to_string(), v.to_string());
    }
    m
}

/// Build a record from a generated world.
pub fn from_world(w: &World) -> Result<Record, AdaptError> {
    let grid =
        Arc::new(GeodesicGrid::new(w.grid.descriptor().level).map_err(|e| {
            AdaptError::Inconsistent(format!("cannot rebuild the world's grid: {e}"))
        })?);
    if grid.descriptor() != w.grid.descriptor() {
        return Err(AdaptError::Inconsistent(
            "rebuilt grid differs from the world's grid".into(),
        ));
    }
    let ocean = w
        .field("ocean_info")
        .and_then(|f| f.as_global())
        .and_then(|g| g.as_record())
        .ok_or_else(|| AdaptError::Missing("ocean_info".into()))?;
    let has_ocean = ocean
        .get("has_ocean")
        .and_then(|v| v.as_bool())
        .ok_or_else(|| AdaptError::Kind("ocean_info.has_ocean".into()))?;

    let mut absent = BTreeMap::new();
    let mut provenance = BTreeMap::new();
    let (z, sea) = if has_ocean {
        // `elevation` is measured from sea level; the dry frame's zero (the mean surface
        // before surface history) is taken as the reference radius.
        let sea = ocean
            .get("sea_level_dry_m")
            .and_then(|v| v.as_f64())
            .ok_or_else(|| AdaptError::Missing("ocean_info.sea_level_dry_m".into()))?;
        let e = scalar(w, "elevation")?;
        let z: Vec<f64> = e.iter().map(|&v| v + sea).collect();
        // Check: on land (no water load) this must equal the dry-frame eroded surface.
        if let (Ok(dry), Ok(depth)) = (scalar(w, "elevation_eroded"), scalar(w, "water_depth")) {
            for c in 0..z.len() {
                if depth[c] <= 0.0 && (z[c] - dry[c]).abs() > DATUM_TOLERANCE_M {
                    return Err(AdaptError::Inconsistent(format!(
                        "land cell {c}: elevation + sea level = {} m but elevation_eroded = {} m",
                        z[c], dry[c]
                    )));
                }
            }
        }
        provenance.insert(
            "surface_elevation_m".into(),
            prov(
                ProvenanceClass::Adapter,
                "elevation + ocean_info.sea_level_dry_m",
                "reference radius = zero of the dry frame; includes water loading",
            ),
        );
        provenance.insert(
            "sea_level_m".into(),
            prov(
                ProvenanceClass::Adapter,
                "ocean_info.sea_level_dry_m",
                "inland basins below sea level count as ocean (schema §12)",
            ),
        );
        (z, Some(sea))
    } else {
        // Without an ocean `elevation` is re-centred on the final mean surface; the dry
        // frame keeps the datum fixed (schema §12).
        let name = ["elevation_eroded", "elevation_resurfaced", "elevation_dry"]
            .into_iter()
            .find(|n| w.field(n).is_some())
            .ok_or_else(|| AdaptError::Missing("elevation_eroded".into()))?;
        let reason = ocean
            .get("reason")
            .and_then(|v| v.as_str())
            .unwrap_or("no surface liquid");
        absent.insert("sea_level_m".into(), format!("no global sea: {reason}"));
        provenance.insert(
            "surface_elevation_m".into(),
            prov(
                ProvenanceClass::Adapter,
                name,
                "reference radius = zero of the dry frame",
            ),
        );
        (scalar(w, name)?.to_vec(), None)
    };

    // Resolution claimed (schema §2): the coarser of the output spacing and the spacing of
    // the grid the tectonic state was assembled on (`tectonics_info.assembly_grid`, present
    // with a plate history), since below that the record holds nothing the simulation
    // resolved. This is an upper bound on what is resolved, not a measurement: the record
    // still holds steps narrower than either (docs/record_convergence.md).
    let output_spacing_m = {
        let cd = grid.center_distances();
        cd.iter().sum::<f64>() / cd.len() as f64 * w.radius_m()
    };
    let assembly_spacing_m = w
        .field("tectonics_info")
        .and_then(|f| f.as_global())
        .and_then(|g| g.as_record())
        .and_then(|r| r.get("assembly_grid"))
        .and_then(|a| a.get("cells"))
        .and_then(|c| c.as_f64())
        .map(|cells| (4.0 * std::f64::consts::PI / cells).sqrt() * w.radius_m());
    let effective_resolution_m =
        assembly_spacing_m.map_or(output_spacing_m, |a| a.max(output_spacing_m));

    let surface_age_s = scalar(w, "surface_age").ok().map(|v| v.to_vec());
    if surface_age_s.is_some() {
        provenance.insert(
            "surface_age_s".into(),
            prov(ProvenanceClass::Simulated, "surface_age", ""),
        );
    }
    let crust_type = w.field("crust_type").and_then(categorical);
    if crust_type.is_some() {
        provenance.insert(
            "crust_type".into(),
            prov(ProvenanceClass::Simulated, "crust_type", ""),
        );
    }
    let tectonic_setting = w.field("tectonic_setting").and_then(categorical);
    if tectonic_setting.is_some() {
        provenance.insert(
            "tectonic_setting".into(),
            prov(ProvenanceClass::Simulated, "tectonic_setting", ""),
        );
    }

    let record = Record {
        manifest: Manifest {
            schema_version: SCHEMA_VERSION,
            generator_version: format!("planet-core {}", env!("CARGO_PKG_VERSION")),
            seed: w.config.seed,
            config_hash: blake3::hash(w.config.to_toml().as_bytes())
                .to_hex()
                .to_string(),
            material_db_hash: w.materials.content_hash().to_string(),
            body_name: w.config.name.clone(),
            reference_radius_m: w.radius_m(),
            effective_resolution_m,
            sea_level_m: sea,
            absent,
            not_adapted: not_adapted(),
            provenance,
        },
        grid,
        surface_elevation_m: z,
        surface_age_s,
        crust_type,
        tectonic_setting,
    };
    record.validate()?;
    Ok(record)
}

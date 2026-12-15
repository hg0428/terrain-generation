//! `PlanetStore`: on-disk storage of a generated world in **Zarr v3** format.
//!
//! The layout is plain Zarr v3 (uncompressed `bytes` codec + `zstd`), so any
//! Zarr v3 reader (zarr-python, zarrs, ...) can open a world without this
//! library:
//!
//! ```text
//! <world>/zarr.json                     group; attributes.planet_engine = manifest
//! <world>/materials/{elements,minerals,materials}.toml   exact database used
//! <world>/grid/zarr.json                group
//! <world>/grid/positions                [N, 3] float64  unit vectors (+z north, +x lon 0)
//! <world>/grid/areas                    [N]    float64  steradians
//! <world>/grid/neighbor_offsets         [N+1]  uint32   CSR offsets
//! <world>/grid/neighbor_indices         [M]    uint32   CSR neighbours (CCW)
//! <world>/grid/face_lengths             [M]    float64  radians
//! <world>/grid/center_distances         [M]    float64  radians
//! <world>/fields/zarr.json              group
//! <world>/fields/<scalar>               [N]    float64
//! <world>/fields/<vector>               [N, 3] float64
//! <world>/fields/<categorical>          [N]    uint32   (attributes.labels)
//! <world>/fields/<composition>/         group  (attributes.legend, slots)
//!                         .../ids       [N, K] uint16   (65535 = empty slot)
//!                         .../fractions [N, K] float64
//! <world>/fields/<global>/              group  planet-wide value in attributes.value
//!                                              (number, text, map or record)
//! <world>/fields/<global table>/        group  attributes.columns = [{name, unit, description}]
//!                         .../<column>  [rows] float64
//! ```
//!
//! Saving is atomic: the world is written to a temporary sibling directory and
//! renamed into place, so a crash never leaves a half-written world.

use crate::field::{
    CategoricalField, Column, CompositionField, Field, FieldData, FieldKind, FieldSpec,
    GlobalValue, Table,
};
use crate::grid::SphereGrid;
use crate::math::Vec3;
use crate::pipeline::{ENGINE_FORMAT_VERSION, FieldRecord, StageCache, StageRecord};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Rows (cells) per chunk.
pub const CHUNK_ROWS: usize = 65_536;
/// zstd compression level.
pub const ZSTD_LEVEL: i32 = 3;

#[derive(Debug, thiserror::Error)]
pub enum StoreError {
    #[error("i/o error at {path}: {source}")]
    Io {
        path: String,
        source: std::io::Error,
    },
    #[error("{path} is not a planet world: {reason}")]
    NotAWorld { path: String, reason: String },
    #[error("{0} already exists (pass overwrite to replace it)")]
    Exists(String),
    #[error("unsupported Zarr content in {path}: {reason}")]
    Unsupported { path: String, reason: String },
    #[error("corrupt data in {path}: {reason}")]
    Corrupt { path: String, reason: String },
}

fn io(path: &Path) -> impl Fn(std::io::Error) -> StoreError + '_ {
    move |e| StoreError::Io {
        path: path.display().to_string(),
        source: e,
    }
}

/// Manifest stored in the root group's `attributes.planet_engine`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Manifest {
    pub format_version: u32,
    pub engine_version: String,
    pub planet: crate::config::PlanetConfig,
    pub grid: crate::grid::GridDescriptor,
    /// BLAKE3 of the grid positions' bytes, to detect geometry drift between engine versions.
    pub grid_positions_checksum: String,
    pub materials_hash: String,
    pub stages: Vec<StageRecord>,
    pub fields: BTreeMap<String, FieldEntry>,
}

/// Metadata of one stored field.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FieldEntry {
    pub kind: FieldKind,
    pub unit: Unit,
    pub description: String,
    pub producer: String,
    pub stage_hash: String,
    pub field_hash: String,
    pub data_checksum: String,
}

// ---------------------------------------------------------------------------
// Low-level Zarr v3 array I/O
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Dtype {
    F64,
    F32,
    U32,
    U16,
}

impl Dtype {
    fn name(self) -> &'static str {
        match self {
            Dtype::F64 => "float64",
            Dtype::F32 => "float32",
            Dtype::U32 => "uint32",
            Dtype::U16 => "uint16",
        }
    }
    fn size(self) -> usize {
        match self {
            Dtype::F64 => 8,
            Dtype::F32 | Dtype::U32 => 4,
            Dtype::U16 => 2,
        }
    }
    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "float64" => Dtype::F64,
            "float32" => Dtype::F32,
            "uint32" => Dtype::U32,
            "uint16" => Dtype::U16,
            _ => return None,
        })
    }
    fn fill_value(self) -> Value {
        match self {
            Dtype::F64 | Dtype::F32 => json!(0.0),
            _ => json!(0),
        }
    }
}

fn write_json(path: &Path, v: &Value) -> Result<(), StoreError> {
    let text = serde_json::to_string_pretty(v).expect("json");
    std::fs::write(path, text).map_err(io(path))
}

fn write_group(dir: &Path, attributes: Value) -> Result<(), StoreError> {
    std::fs::create_dir_all(dir).map_err(io(dir))?;
    write_json(
        &dir.join("zarr.json"),
        &json!({ "zarr_format": 3, "node_type": "group", "attributes": attributes }),
    )
}

/// Write a row-major array of `rows × cols` elements, given as little-endian bytes.
fn write_array(
    dir: &Path,
    dtype: Dtype,
    rows: usize,
    cols: Option<usize>,
    le_bytes: &[u8],
    attributes: Value,
) -> Result<(), StoreError> {
    let width = cols.unwrap_or(1);
    let row_bytes = width * dtype.size();
    assert_eq!(
        le_bytes.len(),
        rows * row_bytes,
        "array byte length mismatch"
    );
    std::fs::create_dir_all(dir).map_err(io(dir))?;
    let shape: Vec<usize> = match cols {
        Some(c) => vec![rows, c],
        None => vec![rows],
    };
    let chunk_shape: Vec<usize> = match cols {
        Some(c) => vec![CHUNK_ROWS, c],
        None => vec![CHUNK_ROWS],
    };
    let row_dim = attributes
        .get("_row_dimension")
        .and_then(|v| v.as_str())
        .unwrap_or("cell")
        .to_string();
    let mut attributes = attributes;
    if let Some(o) = attributes.as_object_mut() {
        o.remove("_row_dimension");
    }
    let dims: Vec<&str> = match cols {
        Some(_) => vec![&row_dim, "component"],
        None => vec![&row_dim],
    };
    write_json(
        &dir.join("zarr.json"),
        &json!({
            "zarr_format": 3,
            "node_type": "array",
            "shape": shape,
            "data_type": dtype.name(),
            "chunk_grid": { "name": "regular", "configuration": { "chunk_shape": chunk_shape } },
            "chunk_key_encoding": { "name": "default", "configuration": { "separator": "/" } },
            "fill_value": dtype.fill_value(),
            "codecs": [
                { "name": "bytes", "configuration": { "endian": "little" } },
                { "name": "zstd", "configuration": { "level": ZSTD_LEVEL, "checksum": false } }
            ],
            "attributes": attributes,
            "dimension_names": dims,
        }),
    )?;
    let chunk_dir = dir.join("c");
    std::fs::create_dir_all(&chunk_dir).map_err(io(&chunk_dir))?;
    let chunks = rows.div_ceil(CHUNK_ROWS).max(1);
    let mut buf = vec![0u8; CHUNK_ROWS * row_bytes];
    for ci in 0..chunks {
        let start = ci * CHUNK_ROWS;
        let end = ((ci + 1) * CHUNK_ROWS).min(rows);
        // Zarr chunks are always full-size; the edge chunk is padded with the fill value (zeros).
        buf.fill(0);
        let n = (end.saturating_sub(start)) * row_bytes;
        buf[..n].copy_from_slice(&le_bytes[start * row_bytes..start * row_bytes + n]);
        let compressed = zstd::bulk::compress(&buf, ZSTD_LEVEL).map_err(io(dir))?;
        let path = match cols {
            Some(_) => {
                let d = chunk_dir.join(ci.to_string());
                std::fs::create_dir_all(&d).map_err(io(&d))?;
                d.join("0")
            }
            None => chunk_dir.join(ci.to_string()),
        };
        std::fs::write(&path, compressed).map_err(io(&path))?;
    }
    Ok(())
}

/// Read an array written by [`write_array`] (or any Zarr v3 writer using the
/// same subset: regular chunks over rows, `bytes` little-endian, optional `zstd`).
/// Returns `(rows, cols, little-endian bytes, attributes)`.
fn read_array(
    dir: &Path,
    expect: Dtype,
) -> Result<(usize, Option<usize>, Vec<u8>, Value), StoreError> {
    let meta_path = dir.join("zarr.json");
    let text = std::fs::read_to_string(&meta_path).map_err(io(&meta_path))?;
    let meta: Value = serde_json::from_str(&text).map_err(|e| StoreError::Corrupt {
        path: meta_path.display().to_string(),
        reason: e.to_string(),
    })?;
    let unsupported = |r: &str| StoreError::Unsupported {
        path: dir.display().to_string(),
        reason: r.to_string(),
    };
    if meta["zarr_format"] != 3 || meta["node_type"] != "array" {
        return Err(unsupported("not a Zarr v3 array"));
    }
    let dtype = meta["data_type"]
        .as_str()
        .and_then(Dtype::parse)
        .ok_or_else(|| unsupported("data type"))?;
    if dtype != expect {
        return Err(unsupported(&format!(
            "expected {}, found {}",
            expect.name(),
            dtype.name()
        )));
    }
    let shape: Vec<usize> =
        serde_json::from_value(meta["shape"].clone()).map_err(|_| unsupported("shape"))?;
    let chunk: Vec<usize> =
        serde_json::from_value(meta["chunk_grid"]["configuration"]["chunk_shape"].clone())
            .map_err(|_| unsupported("chunk shape"))?;
    if meta["chunk_grid"]["name"] != "regular"
        || shape.is_empty()
        || shape.len() > 2
        || chunk.len() != shape.len()
    {
        return Err(unsupported("only regular 1D/2D chunk grids are supported"));
    }
    if shape.len() == 2 && chunk[1] != shape[1] {
        return Err(unsupported("2D arrays must be chunked along rows only"));
    }
    let sep = meta["chunk_key_encoding"]["configuration"]["separator"]
        .as_str()
        .unwrap_or("/");
    if meta["chunk_key_encoding"]["name"] != "default" || sep != "/" {
        return Err(unsupported(
            "only the default chunk key encoding with '/' is supported",
        ));
    }
    let codecs = meta["codecs"]
        .as_array()
        .ok_or_else(|| unsupported("codecs"))?;
    let mut zstd_on = false;
    for (i, c) in codecs.iter().enumerate() {
        match (i, c["name"].as_str()) {
            (0, Some("bytes")) if c["configuration"]["endian"] == "little" || dtype.size() == 1 => {
            }
            (1, Some("zstd")) => zstd_on = true,
            _ => return Err(unsupported(&format!("codec {c}"))),
        }
    }
    let rows = shape[0];
    let cols = (shape.len() == 2).then(|| shape[1]);
    let width = cols.unwrap_or(1);
    let row_bytes = width * dtype.size();
    let chunk_rows = chunk[0];
    let mut out = vec![0u8; rows * row_bytes];
    for ci in 0..rows.div_ceil(chunk_rows) {
        let path = match cols {
            Some(_) => dir.join("c").join(ci.to_string()).join("0"),
            None => dir.join("c").join(ci.to_string()),
        };
        if !path.exists() {
            continue; // missing chunk = fill value (zeros for the types we use)
        }
        let raw = std::fs::read(&path).map_err(io(&path))?;
        let expected = chunk_rows * row_bytes;
        let bytes = if zstd_on {
            zstd::bulk::decompress(&raw, expected).map_err(|e| StoreError::Corrupt {
                path: path.display().to_string(),
                reason: e.to_string(),
            })?
        } else {
            raw
        };
        if bytes.len() != expected {
            return Err(StoreError::Corrupt {
                path: path.display().to_string(),
                reason: "wrong chunk size".into(),
            });
        }
        let start = ci * chunk_rows;
        let end = (start + chunk_rows).min(rows);
        out[start * row_bytes..end * row_bytes]
            .copy_from_slice(&bytes[..(end - start) * row_bytes]);
    }
    Ok((rows, cols, out, meta["attributes"].clone()))
}

fn f64s_to_bytes(v: impl IntoIterator<Item = f64>) -> Vec<u8> {
    v.into_iter().flat_map(|x| x.to_le_bytes()).collect()
}
fn u32s_to_bytes(v: &[u32]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}
fn u16s_to_bytes(v: &[u16]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}
fn bytes_to_f64s(b: &[u8]) -> Vec<f64> {
    b.chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().expect("8")))
        .collect()
}
fn bytes_to_u32s(b: &[u8]) -> Vec<u32> {
    b.chunks_exact(4)
        .map(|c| u32::from_le_bytes(c.try_into().expect("4")))
        .collect()
}
fn bytes_to_u16s(b: &[u8]) -> Vec<u16> {
    b.chunks_exact(2)
        .map(|c| u16::from_le_bytes(c.try_into().expect("2")))
        .collect()
}

/// BLAKE3 of grid positions (as little-endian f64 triples).
pub fn positions_checksum(grid: &dyn SphereGrid) -> String {
    let mut h = blake3::Hasher::new();
    for p in grid.positions() {
        for c in p.to_array() {
            h.update(&c.to_le_bytes());
        }
    }
    h.finalize().to_hex().to_string()
}

// ---------------------------------------------------------------------------
// Field I/O
// ---------------------------------------------------------------------------

fn write_field(fields_dir: &Path, f: &Field) -> Result<(), StoreError> {
    let dir = fields_dir.join(&f.spec.name);
    let attrs =
        json!({ "kind": f.spec.kind, "unit": f.spec.unit, "description": f.spec.description });
    match &f.data {
        FieldData::Scalar(v) => write_array(
            &dir,
            Dtype::F64,
            v.len(),
            None,
            &f64s_to_bytes(v.iter().copied()),
            attrs,
        ),
        FieldData::Vector(v) => write_array(
            &dir,
            Dtype::F64,
            v.len(),
            Some(3),
            &f64s_to_bytes(v.iter().flat_map(|p| p.to_array())),
            attrs,
        ),
        FieldData::Categorical(c) => {
            let mut a = attrs;
            a["labels"] = json!(c.labels);
            write_array(
                &dir,
                Dtype::U32,
                c.values.len(),
                None,
                &u32s_to_bytes(&c.values),
                a,
            )
        }
        FieldData::Composition(c) => {
            let mut a = attrs;
            a["legend"] = json!(c.legend);
            a["slots"] = json!(c.slots);
            a["empty_slot_id"] = json!(crate::field::EMPTY_SLOT);
            write_group(&dir, a)?;
            let n = c.cell_count();
            write_array(
                &dir.join("ids"),
                Dtype::U16,
                n,
                Some(c.slots),
                &u16s_to_bytes(&c.ids),
                json!({}),
            )?;
            write_array(
                &dir.join("fractions"),
                Dtype::F64,
                n,
                Some(c.slots),
                &f64s_to_bytes(c.fractions.iter().copied()),
                json!({}),
            )
        }
        FieldData::Global(GlobalValue::Table(t)) => {
            let mut a = attrs;
            a["global_type"] = json!("table");
            a["rows"] = json!(t.rows());
            a["columns"] =
                json!(t
                .columns
                .iter()
                .map(|c| json!({ "name": c.name, "unit": c.unit, "description": c.description }))
                .collect::<Vec<_>>());
            write_group(&dir, a)?;
            for c in &t.columns {
                write_array(
                    &dir.join(&c.name),
                    Dtype::F64,
                    c.values.len(),
                    None,
                    &f64s_to_bytes(c.values.iter().copied()),
                    json!({ "unit": c.unit.symbol }),
                )?;
            }
            Ok(())
        }
        FieldData::Global(g) => {
            let mut a = attrs;
            a["global"] = serde_json::to_value(g).expect("json");
            write_group(&dir, a)
        }
        FieldData::Layered(l) => {
            let mut a = attrs;
            a["members"] = json!(l.members);
            a["origins"] = json!(l.origins);
            a["layout"] = json!(
                "layers of cell c are offsets[c]..offsets[c+1], bottom first; formation times are seconds before present, NaN where not recorded; fractions are volume fractions over members"
            );
            write_group(&dir, a)?;
            let layer = json!({ "_row_dimension": "layer" });
            let e = l.members.len();
            write_array(
                &dir.join("offsets"),
                Dtype::U32,
                l.offsets.len(),
                None,
                &u32s_to_bytes(&l.offsets),
                json!({ "_row_dimension": "cell_boundary" }),
            )?;
            let n = l.layer_count();
            for (name, v) in [
                ("thickness", &l.thickness),
                ("formed_youngest_s", &l.formed_youngest_s),
                ("formed_oldest_s", &l.formed_oldest_s),
            ] {
                write_array(
                    &dir.join(name),
                    Dtype::F64,
                    n,
                    None,
                    &f64s_to_bytes(v.iter().copied()),
                    layer.clone(),
                )?;
            }
            write_array(
                &dir.join("origin"),
                Dtype::U16,
                n,
                None,
                &u16s_to_bytes(&l.origin),
                layer.clone(),
            )?;
            write_array(
                &dir.join("fractions"),
                Dtype::F32,
                n,
                Some(e.max(1)),
                &if e == 0 {
                    Vec::new()
                } else {
                    l.fractions.iter().flat_map(|x| x.to_le_bytes()).collect()
                },
                layer,
            )
        }
    }
}

fn read_field(fields_dir: &Path, name: &str, entry: &FieldEntry) -> Result<Field, StoreError> {
    let dir = fields_dir.join(name);
    let corrupt = |r: &str| StoreError::Corrupt {
        path: dir.display().to_string(),
        reason: r.to_string(),
    };
    let data = match entry.kind {
        FieldKind::Scalar => {
            let (_, cols, b, _) = read_array(&dir, Dtype::F64)?;
            if cols.is_some() {
                return Err(corrupt("scalar field must be 1D"));
            }
            FieldData::Scalar(bytes_to_f64s(&b))
        }
        FieldKind::Vector => {
            let (_, cols, b, _) = read_array(&dir, Dtype::F64)?;
            if cols != Some(3) {
                return Err(corrupt("vector field must be [N, 3]"));
            }
            FieldData::Vector(
                bytes_to_f64s(&b)
                    .chunks_exact(3)
                    .map(|c| Vec3::new(c[0], c[1], c[2]))
                    .collect(),
            )
        }
        FieldKind::Categorical => {
            let (_, _, b, attrs) = read_array(&dir, Dtype::U32)?;
            let labels: Vec<String> =
                serde_json::from_value(attrs["labels"].clone()).map_err(|_| corrupt("labels"))?;
            FieldData::Categorical(CategoricalField {
                values: bytes_to_u32s(&b),
                labels,
            })
        }
        FieldKind::Composition => {
            let meta_path = dir.join("zarr.json");
            let text = std::fs::read_to_string(&meta_path).map_err(io(&meta_path))?;
            let meta: Value = serde_json::from_str(&text).map_err(|e| corrupt(&e.to_string()))?;
            let legend: Vec<String> = serde_json::from_value(meta["attributes"]["legend"].clone())
                .map_err(|_| corrupt("legend"))?;
            let slots = meta["attributes"]["slots"]
                .as_u64()
                .ok_or_else(|| corrupt("slots"))? as usize;
            let (_, c1, ids, _) = read_array(&dir.join("ids"), Dtype::U16)?;
            let (_, c2, fr, _) = read_array(&dir.join("fractions"), Dtype::F64)?;
            if c1 != Some(slots) || c2 != Some(slots) {
                return Err(corrupt("composition arrays do not match slot count"));
            }
            FieldData::Composition(CompositionField {
                slots,
                legend,
                ids: bytes_to_u16s(&ids),
                fractions: bytes_to_f64s(&fr),
            })
        }
        FieldKind::Layered => {
            let meta_path = dir.join("zarr.json");
            let text = std::fs::read_to_string(&meta_path).map_err(io(&meta_path))?;
            let meta: Value = serde_json::from_str(&text).map_err(|e| corrupt(&e.to_string()))?;
            let members: Vec<crate::field::LayerMember> =
                serde_json::from_value(meta["attributes"]["members"].clone())
                    .map_err(|_| corrupt("members"))?;
            let origins: Vec<String> =
                serde_json::from_value(meta["attributes"]["origins"].clone())
                    .map_err(|_| corrupt("origins"))?;
            let (_, _, off, _) = read_array(&dir.join("offsets"), Dtype::U32)?;
            let f64s = |name: &str| -> Result<Vec<f64>, StoreError> {
                Ok(bytes_to_f64s(&read_array(&dir.join(name), Dtype::F64)?.2))
            };
            let (_, _, origin, _) = read_array(&dir.join("origin"), Dtype::U16)?;
            let (_, cols, fr, _) = read_array(&dir.join("fractions"), Dtype::F32)?;
            if cols != Some(members.len().max(1)) {
                return Err(corrupt("layer fractions do not match the member count"));
            }
            let fractions = if members.is_empty() {
                Vec::new()
            } else {
                fr.chunks_exact(4)
                    .map(|c| f32::from_le_bytes(c.try_into().expect("4")))
                    .collect()
            };
            FieldData::Layered(crate::field::LayeredField {
                members,
                origins,
                offsets: bytes_to_u32s(&off),
                thickness: f64s("thickness")?,
                formed_youngest_s: f64s("formed_youngest_s")?,
                formed_oldest_s: f64s("formed_oldest_s")?,
                origin: bytes_to_u16s(&origin),
                fractions,
            })
        }
        FieldKind::Global => {
            let meta_path = dir.join("zarr.json");
            let text = std::fs::read_to_string(&meta_path).map_err(io(&meta_path))?;
            let meta: Value = serde_json::from_str(&text).map_err(|e| corrupt(&e.to_string()))?;
            let attrs = &meta["attributes"];
            if attrs["global_type"] == "table" {
                #[derive(Deserialize)]
                struct ColMeta {
                    name: String,
                    unit: Unit,
                    description: String,
                }
                let cols: Vec<ColMeta> = serde_json::from_value(attrs["columns"].clone())
                    .map_err(|_| corrupt("table columns"))?;
                let mut t = Table::new();
                for c in cols {
                    if !crate::pipeline::is_valid_name(&c.name) {
                        return Err(corrupt("invalid column name"));
                    }
                    let (_, cols, b, _) = read_array(&dir.join(&c.name), Dtype::F64)?;
                    if cols.is_some() {
                        return Err(corrupt("table columns must be 1D"));
                    }
                    t.columns.push(Column {
                        name: c.name,
                        unit: c.unit,
                        description: c.description,
                        values: bytes_to_f64s(&b),
                    });
                }
                FieldData::Global(GlobalValue::Table(t))
            } else {
                let g: GlobalValue = serde_json::from_value(attrs["global"].clone())
                    .map_err(|e| corrupt(&format!("global value: {e}")))?;
                FieldData::Global(g)
            }
        }
    };
    let field = Field::new(
        FieldSpec {
            name: name.to_string(),
            kind: entry.kind,
            unit: entry.unit.clone(),
            description: entry.description.clone(),
        },
        data,
    );
    if field.data_checksum() != entry.data_checksum {
        return Err(corrupt("data checksum does not match the manifest"));
    }
    Ok(field)
}

// ---------------------------------------------------------------------------
// World save / open
// ---------------------------------------------------------------------------

/// Contents of a stored world, as loaded by [`load`].
pub struct LoadedWorld {
    pub manifest: Manifest,
    pub materials_toml: (String, String, String),
    pub fields: BTreeMap<String, FieldRecord>,
}

/// Read and check a world's manifest without loading field data.
pub fn read_manifest(path: &Path) -> Result<Manifest, StoreError> {
    let meta_path = path.join("zarr.json");
    let not_world = |r: &str| StoreError::NotAWorld {
        path: path.display().to_string(),
        reason: r.to_string(),
    };
    let text = std::fs::read_to_string(&meta_path).map_err(|_| not_world("no zarr.json"))?;
    let meta: Value = serde_json::from_str(&text).map_err(|e| not_world(&e.to_string()))?;
    let m = meta["attributes"]["planet_engine"].clone();
    if m.is_null() {
        return Err(not_world("zarr.json has no planet_engine attributes"));
    }
    let manifest: Manifest =
        serde_json::from_value(m).map_err(|e| not_world(&format!("bad manifest: {e}")))?;
    if manifest.format_version != ENGINE_FORMAT_VERSION {
        return Err(StoreError::Unsupported {
            path: path.display().to_string(),
            reason: format!(
                "world format {} (this engine reads {})",
                manifest.format_version, ENGINE_FORMAT_VERSION
            ),
        });
    }
    Ok(manifest)
}

/// Save a world atomically. `stages` and `fields` come from a pipeline run.
#[allow(clippy::too_many_arguments)]
pub fn save(
    path: &Path,
    overwrite: bool,
    planet: &crate::config::PlanetConfig,
    grid: &dyn SphereGrid,
    materials: &crate::material::MaterialDatabase,
    stages: &[StageRecord],
    fields: &BTreeMap<String, FieldRecord>,
) -> Result<(), StoreError> {
    if path.exists() {
        if !overwrite {
            return Err(StoreError::Exists(path.display().to_string()));
        }
        // Refuse to replace anything that is not a world.
        read_manifest(path).map_err(|_| StoreError::NotAWorld {
            path: path.display().to_string(),
            reason: "refusing to overwrite a directory that is not a planet world".into(),
        })?;
    }
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    std::fs::create_dir_all(parent).map_err(io(parent))?;
    let stem = path
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "world".into());
    let unique = format!(
        "{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    );
    let tmp = parent.join(format!(".{stem}.tmp-{unique}"));

    let result = (|| -> Result<(), StoreError> {
        let stage_hash: BTreeMap<&str, &str> = stages
            .iter()
            .map(|s| (s.id.as_str(), s.stage_hash.as_str()))
            .collect();
        let manifest = Manifest {
            format_version: ENGINE_FORMAT_VERSION,
            engine_version: env!("CARGO_PKG_VERSION").to_string(),
            planet: planet.clone(),
            grid: grid.descriptor().clone(),
            grid_positions_checksum: positions_checksum(grid),
            materials_hash: materials.content_hash().to_string(),
            stages: stages.to_vec(),
            fields: fields
                .iter()
                .map(|(name, r)| {
                    (
                        name.clone(),
                        FieldEntry {
                            kind: r.field.spec.kind,
                            unit: r.field.spec.unit.clone(),
                            description: r.field.spec.description.clone(),
                            producer: r.producer.clone(),
                            stage_hash: stage_hash
                                .get(r.producer.as_str())
                                .map(|s| s.to_string())
                                .unwrap_or_default(),
                            field_hash: r.field_hash.clone(),
                            data_checksum: r.data_checksum.clone(),
                        },
                    )
                })
                .collect(),
        };
        write_group(
            &tmp,
            json!({
                "planet_engine": manifest,
                "coordinate_convention": "planet-centred Cartesian; +z = north rotation axis; +x through lat 0, lon 0; +y through lat 0, lon +90 E",
            }),
        )?;

        let mat_dir = tmp.join("materials");
        std::fs::create_dir_all(&mat_dir).map_err(io(&mat_dir))?;
        let (e, mi, ma) = materials.to_toml_sources();
        for (file, text) in [
            ("elements.toml", e),
            ("minerals.toml", mi),
            ("materials.toml", ma),
        ] {
            let p = mat_dir.join(file);
            std::fs::write(&p, text).map_err(io(&p))?;
        }

        let gdir = tmp.join("grid");
        write_group(
            &gdir,
            json!({ "descriptor": grid.descriptor(), "units": "unit sphere: areas in sr, lengths in rad" }),
        )?;
        let n = grid.cell_count();
        let m = grid.neighbor_indices().len();
        write_array(
            &gdir.join("positions"),
            Dtype::F64,
            n,
            Some(3),
            &f64s_to_bytes(grid.positions().iter().flat_map(|p| p.to_array())),
            json!({}),
        )?;
        write_array(
            &gdir.join("areas"),
            Dtype::F64,
            n,
            None,
            &f64s_to_bytes(grid.areas().iter().copied()),
            json!({ "unit": "sr" }),
        )?;
        write_array(
            &gdir.join("neighbor_offsets"),
            Dtype::U32,
            n + 1,
            None,
            &u32s_to_bytes(grid.neighbor_offsets()),
            json!({}),
        )?;
        write_array(
            &gdir.join("neighbor_indices"),
            Dtype::U32,
            m,
            None,
            &u32s_to_bytes(grid.neighbor_indices()),
            json!({}),
        )?;
        write_array(
            &gdir.join("face_lengths"),
            Dtype::F64,
            m,
            None,
            &f64s_to_bytes(grid.face_lengths().iter().copied()),
            json!({ "unit": "rad" }),
        )?;
        write_array(
            &gdir.join("center_distances"),
            Dtype::F64,
            m,
            None,
            &f64s_to_bytes(grid.center_distances().iter().copied()),
            json!({ "unit": "rad" }),
        )?;

        let fdir = tmp.join("fields");
        write_group(&fdir, json!({}))?;
        for r in fields.values() {
            write_field(&fdir, &r.field)?;
        }
        Ok(())
    })();

    if let Err(e) = result {
        let _ = std::fs::remove_dir_all(&tmp);
        return Err(e);
    }

    if path.exists() {
        let old = parent.join(format!(".{stem}.old-{unique}"));
        std::fs::rename(path, &old).map_err(io(path))?;
        if let Err(e) = std::fs::rename(&tmp, path) {
            // Put the old world back before reporting the failure.
            let _ = std::fs::rename(&old, path);
            return Err(StoreError::Io {
                path: path.display().to_string(),
                source: e,
            });
        }
        std::fs::remove_dir_all(&old).map_err(io(&old))?;
    } else {
        std::fs::rename(&tmp, path).map_err(io(path))?;
    }
    Ok(())
}

/// Load a stored world's manifest, material database text and all fields.
pub fn load(path: &Path) -> Result<LoadedWorld, StoreError> {
    let manifest = read_manifest(path)?;
    let mat_dir = path.join("materials");
    let read = |f: &str| -> Result<String, StoreError> {
        let p = mat_dir.join(f);
        std::fs::read_to_string(&p).map_err(io(&p))
    };
    let materials_toml = (
        read("elements.toml")?,
        read("minerals.toml")?,
        read("materials.toml")?,
    );
    let fdir = path.join("fields");
    let mut fields = BTreeMap::new();
    for (name, entry) in &manifest.fields {
        let field = read_field(&fdir, name, entry)?;
        fields.insert(
            name.clone(),
            FieldRecord {
                field: Arc::new(field),
                producer: entry.producer.clone(),
                field_hash: entry.field_hash.clone(),
                data_checksum: entry.data_checksum.clone(),
            },
        );
    }
    Ok(LoadedWorld {
        manifest,
        materials_toml,
        fields,
    })
}

/// A [`StageCache`] backed by a previously saved world: stages whose hash
/// matches a stored stage are loaded from disk instead of recomputed.
pub struct StoreCache {
    dir: PathBuf,
    manifest: Option<Manifest>,
}

impl StoreCache {
    /// Use `path` as a cache if it holds a readable world; otherwise an empty cache.
    pub fn open(path: &Path) -> Self {
        Self {
            dir: path.to_path_buf(),
            manifest: read_manifest(path).ok(),
        }
    }
    pub fn is_available(&self) -> bool {
        self.manifest.is_some()
    }
}

impl StageCache for StoreCache {
    fn get(&mut self, stage_hash: &str, outputs: &[FieldSpec]) -> Option<Vec<Field>> {
        let m = self.manifest.as_ref()?;
        let fdir = self.dir.join("fields");
        let mut out = Vec::with_capacity(outputs.len());
        for spec in outputs {
            let entry = m.fields.get(&spec.name)?;
            if entry.stage_hash != stage_hash || entry.kind != spec.kind || entry.unit != spec.unit
            {
                return None;
            }
            let mut f = read_field(&fdir, &spec.name, entry).ok()?;
            f.spec.description = spec.description.clone();
            out.push(f);
        }
        Some(out)
    }
    fn put(&mut self, _: &str, _: &[Arc<Field>]) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmpdir(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("planet-store-test-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    #[test]
    fn layered_field_roundtrip() {
        use crate::field::{Layer, LayerMember, LayeredField};
        let d = tmpdir("layered");
        let members = vec![
            LayerMember {
                label: "crust:granite".into(),
                material: "granite".into(),
            },
            LayerMember {
                label: "crust:basalt".into(),
                material: "basalt".into(),
            },
        ];
        let n = CHUNK_ROWS + 5;
        let l = LayeredField::from_cells(
            members,
            vec!["unrecorded".into(), "marine".into()],
            (0..n).map(|c| {
                let mut v = vec![Layer {
                    thickness: 1000.0 + c as f64,
                    formed_s: None,
                    origin: 0,
                    fractions: vec![0.75, 0.25],
                }];
                if c % 3 == 0 {
                    v.push(Layer {
                        thickness: 2.5,
                        formed_s: Some((1.0, 2.0 + c as f64)),
                        origin: 1,
                        fractions: vec![0.0, 1.0],
                    });
                }
                v
            }),
        );
        let spec = FieldSpec::new("column", FieldKind::Layered, Unit::meter(), "test");
        let f = Field::new(spec, FieldData::Layered(l));
        f.validate(n).unwrap();
        write_field(&d, &f).unwrap();
        let entry = FieldEntry {
            kind: FieldKind::Layered,
            unit: Unit::meter(),
            description: "test".into(),
            producer: "test".into(),
            stage_hash: String::new(),
            field_hash: String::new(),
            data_checksum: f.data_checksum(),
        };
        let back = read_field(&d, "column", &entry).unwrap();
        // NaN formation times compare unequal, so compare checksums.
        assert_eq!(back.data_checksum(), f.data_checksum());
        back.validate(n).unwrap();
    }

    #[test]
    fn array_roundtrip_with_partial_chunks() {
        let d = tmpdir("array");
        let n = CHUNK_ROWS + 123;
        let v: Vec<f64> = (0..n).map(|i| i as f64 * 0.5 - 7.0).collect();
        write_array(
            &d.join("a"),
            Dtype::F64,
            n,
            None,
            &f64s_to_bytes(v.iter().copied()),
            json!({}),
        )
        .unwrap();
        let (rows, cols, b, _) = read_array(&d.join("a"), Dtype::F64).unwrap();
        assert_eq!((rows, cols), (n, None));
        assert_eq!(bytes_to_f64s(&b), v);

        let ids: Vec<u16> = (0..(n * 4))
            .map(|i| (i % 70_000).min(65_535) as u16)
            .collect();
        write_array(
            &d.join("b"),
            Dtype::U16,
            n,
            Some(4),
            &u16s_to_bytes(&ids),
            json!({}),
        )
        .unwrap();
        let (_, cols, b, _) = read_array(&d.join("b"), Dtype::U16).unwrap();
        assert_eq!(cols, Some(4));
        assert_eq!(bytes_to_u16s(&b), ids);
        assert!(
            read_array(&d.join("b"), Dtype::F64).is_err(),
            "dtype is checked"
        );
        std::fs::remove_dir_all(&d).unwrap();
    }
}

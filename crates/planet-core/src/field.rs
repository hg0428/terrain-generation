//! Typed data defined on the cells of a [`SphereGrid`](crate::grid::SphereGrid).

pub use crate::layered::{Layer, LayerMember, LayerRef, LayeredField};
use crate::math::Vec3;
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Sentinel for an unused composition slot.
pub const EMPTY_SLOT: u16 = u16::MAX;

/// What kind of values a field holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FieldKind {
    /// One `f64` per cell.
    Scalar,
    /// One 3D Cartesian vector per cell, tangent to the sphere. Cartesian storage
    /// has no pole singularity, unlike east/north components.
    Vector,
    /// One category index per cell, with a label table.
    Categorical,
    /// A sparse mixture per cell: up to K (component, mass fraction) pairs.
    Composition,
    /// A planet-wide value (not per cell): a number, text, map, table or
    /// record. See [`GlobalValue`].
    Global,
    /// A stack of layers per cell (thickness, formation time, origin and
    /// composition of each). See [`LayeredField`].
    Layered,
}

/// Name, kind, unit and meaning of a field. Processes declare their inputs and
/// outputs with these; the pipeline checks that connected specs agree.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FieldSpec {
    pub name: String,
    pub kind: FieldKind,
    pub unit: Unit,
    pub description: String,
}

impl FieldSpec {
    pub fn new(
        name: impl Into<String>,
        kind: FieldKind,
        unit: Unit,
        description: impl Into<String>,
    ) -> Self {
        Self {
            name: name.into(),
            kind,
            unit,
            description: description.into(),
        }
    }
    pub fn scalar(name: impl Into<String>, unit: Unit, description: impl Into<String>) -> Self {
        Self::new(name, FieldKind::Scalar, unit, description)
    }
}

/// Values of a field.
#[derive(Debug, Clone, PartialEq)]
pub enum FieldData {
    Scalar(Vec<f64>),
    Vector(Vec<Vec3>),
    Categorical(CategoricalField),
    Composition(CompositionField),
    Global(GlobalValue),
    Layered(LayeredField),
}

/// A planet-wide value. Pipeline stages exchange these by name exactly like
/// per-cell fields (hashed, cached, validated, stored).
///
/// Units: `Number` and `Map` values are in the field spec's unit; every
/// `Table` column carries its own unit; `Text` and `Record` are unitless.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", content = "value", rename_all = "snake_case")]
pub enum GlobalValue {
    Number(f64),
    Text(String),
    /// Named numbers, e.g. element masses of a reservoir. Sorted by key.
    Map(BTreeMap<String, f64>),
    /// Columns of equal length, e.g. a crater catalogue.
    Table(Table),
    /// A small structured record (diagnostics, parameters actually used).
    /// Must not hold large data; use a `Table` for that.
    Record(serde_json::Value),
}

/// A column-oriented table of numbers.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Table {
    pub columns: Vec<Column>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Column {
    pub name: String,
    pub unit: Unit,
    pub description: String,
    pub values: Vec<f64>,
}

impl Table {
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a column (builder style).
    pub fn with(mut self, name: &str, unit: Unit, description: &str, values: Vec<f64>) -> Self {
        self.columns.push(Column {
            name: name.into(),
            unit,
            description: description.into(),
            values,
        });
        self
    }

    pub fn rows(&self) -> usize {
        self.columns.first().map_or(0, |c| c.values.len())
    }

    pub fn column(&self, name: &str) -> Option<&[f64]> {
        self.columns
            .iter()
            .find(|c| c.name == name)
            .map(|c| c.values.as_slice())
    }

    fn validate(&self) -> Result<(), String> {
        let rows = self.rows();
        let mut names = std::collections::BTreeSet::new();
        for c in &self.columns {
            if !crate::pipeline::is_valid_name(&c.name) || !names.insert(c.name.as_str()) {
                return Err(format!("column name '{}' is invalid or duplicated", c.name));
            }
            if c.values.len() != rows {
                return Err(format!(
                    "column '{}' has {} rows, expected {rows}",
                    c.name,
                    c.values.len()
                ));
            }
            if let Some(i) = c.values.iter().position(|x| !x.is_finite()) {
                return Err(format!("column '{}' row {i} is not finite", c.name));
            }
        }
        Ok(())
    }
}

impl GlobalValue {
    /// Check that all numbers are finite and tables are well formed.
    pub fn validate(&self) -> Result<(), String> {
        match self {
            GlobalValue::Number(x) if !x.is_finite() => Err(format!("non-finite number {x}")),
            GlobalValue::Map(m) => match m.iter().find(|(_, v)| !v.is_finite()) {
                Some((k, v)) => Err(format!("map entry '{k}' = {v} is not finite")),
                None => Ok(()),
            },
            GlobalValue::Table(t) => t.validate(),
            _ => Ok(()),
        }
    }

    pub fn as_number(&self) -> Option<f64> {
        match self {
            GlobalValue::Number(x) => Some(*x),
            _ => None,
        }
    }
    pub fn as_text(&self) -> Option<&str> {
        match self {
            GlobalValue::Text(s) => Some(s),
            _ => None,
        }
    }
    pub fn as_map(&self) -> Option<&BTreeMap<String, f64>> {
        match self {
            GlobalValue::Map(m) => Some(m),
            _ => None,
        }
    }
    pub fn as_table(&self) -> Option<&Table> {
        match self {
            GlobalValue::Table(t) => Some(t),
            _ => None,
        }
    }
    pub fn as_record(&self) -> Option<&serde_json::Value> {
        match self {
            GlobalValue::Record(r) => Some(r),
            _ => None,
        }
    }

    /// A one-line human-readable summary.
    pub fn summary(&self, unit: &Unit) -> String {
        let u = if unit.symbol == "1" {
            String::new()
        } else {
            format!(" {}", unit.symbol)
        };
        match self {
            GlobalValue::Number(x) => format!("{x:.6e}{u}"),
            GlobalValue::Text(t) => t.clone(),
            GlobalValue::Map(m) => {
                let mut top: Vec<_> = m.iter().collect();
                top.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then(a.0.cmp(b.0)));
                let head: Vec<String> = top
                    .iter()
                    .take(4)
                    .map(|(k, v)| format!("{k} {v:.3e}"))
                    .collect();
                format!(
                    "{} entries{u}: {}{}",
                    m.len(),
                    head.join(", "),
                    if m.len() > 4 { ", …" } else { "" }
                )
            }
            GlobalValue::Table(t) => format!(
                "table, {} rows × {} columns ({})",
                t.rows(),
                t.columns.len(),
                t.columns
                    .iter()
                    .map(|c| c.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
            GlobalValue::Record(r) => match r.as_object() {
                Some(o) => format!(
                    "record: {}",
                    o.keys().cloned().collect::<Vec<_>>().join(", ")
                ),
                None => format!("record: {r}"),
            },
        }
    }

    /// Hash the value canonically.
    fn hash_into(&self, h: &mut blake3::Hasher) {
        let s = |h: &mut blake3::Hasher, t: &str| {
            h.update(&(t.len() as u64).to_le_bytes());
            h.update(t.as_bytes());
        };
        match self {
            GlobalValue::Number(x) => {
                h.update(b"number");
                h.update(&x.to_le_bytes());
            }
            GlobalValue::Text(t) => {
                h.update(b"text");
                s(h, t);
            }
            GlobalValue::Map(m) => {
                h.update(b"map");
                for (k, v) in m {
                    s(h, k);
                    h.update(&v.to_le_bytes());
                }
            }
            GlobalValue::Table(t) => {
                h.update(b"table");
                for c in &t.columns {
                    s(h, &c.name);
                    s(h, &c.unit.symbol);
                    s(h, &c.description);
                    h.update(&(c.values.len() as u64).to_le_bytes());
                    for v in &c.values {
                        h.update(&v.to_le_bytes());
                    }
                }
            }
            GlobalValue::Record(r) => {
                h.update(b"record");
                // serde_json maps are BTreeMaps (sorted keys), so this is canonical.
                s(h, &serde_json::to_string(r).expect("json"));
            }
        }
    }
}

/// Category index per cell plus the label of each category.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CategoricalField {
    pub values: Vec<u32>,
    pub labels: Vec<String>,
}

/// A sparse mixture per cell.
///
/// Each cell has `slots` (component id, mass fraction) pairs, sorted by
/// descending fraction, unused slots marked with [`EMPTY_SLOT`] and fraction 0.
/// Component ids index into `legend`, so a field is self-describing and does
/// not depend on the order of any database. Non-empty cells sum to 1.
#[derive(Debug, Clone, PartialEq)]
pub struct CompositionField {
    pub slots: usize,
    /// Component names (e.g. mineral ids from the material database).
    pub legend: Vec<String>,
    /// `cells × slots` component ids.
    pub ids: Vec<u16>,
    /// `cells × slots` mass fractions.
    pub fractions: Vec<f64>,
}

impl CompositionField {
    /// An all-empty composition field.
    pub fn new(cells: usize, slots: usize, legend: Vec<String>) -> Self {
        assert!(slots >= 1, "composition needs at least one slot");
        assert!(legend.len() < EMPTY_SLOT as usize, "legend too large");
        Self {
            slots,
            legend,
            ids: vec![EMPTY_SLOT; cells * slots],
            fractions: vec![0.0; cells * slots],
        }
    }

    pub fn cell_count(&self) -> usize {
        self.ids.len() / self.slots
    }

    /// Non-empty (component, fraction) pairs of a cell, largest first.
    pub fn cell(&self, cell: usize) -> impl Iterator<Item = (u16, f64)> + '_ {
        let r = cell * self.slots..(cell + 1) * self.slots;
        self.ids[r.clone()]
            .iter()
            .zip(&self.fractions[r])
            .filter(|(id, _)| **id != EMPTY_SLOT)
            .map(|(&id, &f)| (id, f))
    }

    /// The dominant component of a cell, if any.
    pub fn dominant(&self, cell: usize) -> Option<u16> {
        let id = self.ids[cell * self.slots];
        (id != EMPTY_SLOT).then_some(id)
    }

    /// Set a cell's mixture. Entries for the same component are merged, the
    /// result is sorted (descending fraction, then ascending id), truncated to the
    /// slot count and renormalized to sum to 1.
    ///
    /// Returns the mass fraction dropped by truncation (0 when everything fit),
    /// so callers that must conserve mass can account for it explicitly.
    pub fn set_cell(&mut self, cell: usize, parts: &[(u16, f64)]) -> Result<f64, FieldError> {
        let mut merged: Vec<(u16, f64)> = Vec::with_capacity(parts.len());
        for &(id, f) in parts {
            if id as usize >= self.legend.len() {
                return Err(FieldError::Invalid {
                    cell,
                    reason: format!("component id {id} outside legend"),
                });
            }
            if !(f.is_finite() && f >= 0.0) {
                return Err(FieldError::Invalid {
                    cell,
                    reason: format!("fraction {f} is not a finite non-negative number"),
                });
            }
            if f == 0.0 {
                continue;
            }
            match merged.iter_mut().find(|(i, _)| *i == id) {
                Some(e) => e.1 += f,
                None => merged.push((id, f)),
            }
        }
        merged.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap().then(a.0.cmp(&b.0)));
        let total: f64 = merged.iter().map(|p| p.1).sum();
        let kept: f64 = merged.iter().take(self.slots).map(|p| p.1).sum();
        let base = cell * self.slots;
        for s in 0..self.slots {
            match merged.get(s) {
                Some(&(id, f)) => {
                    self.ids[base + s] = id;
                    self.fractions[base + s] = f / kept;
                }
                None => {
                    self.ids[base + s] = EMPTY_SLOT;
                    self.fractions[base + s] = 0.0;
                }
            }
        }
        Ok(if total > 0.0 {
            (total - kept) / total
        } else {
            0.0
        })
    }

    fn validate(&self, cells: usize) -> Result<(), FieldError> {
        if self.ids.len() != cells * self.slots || self.fractions.len() != cells * self.slots {
            return Err(FieldError::WrongLength {
                expected: cells * self.slots,
                actual: self.ids.len(),
            });
        }
        for c in 0..cells {
            let mut sum = 0.0;
            let mut prev = f64::INFINITY;
            let mut seen_empty = false;
            for s in 0..self.slots {
                let (id, f) = (
                    self.ids[c * self.slots + s],
                    self.fractions[c * self.slots + s],
                );
                if id == EMPTY_SLOT {
                    if f != 0.0 {
                        return Err(FieldError::Invalid {
                            cell: c,
                            reason: "empty slot with non-zero fraction".into(),
                        });
                    }
                    seen_empty = true;
                    continue;
                }
                if seen_empty {
                    return Err(FieldError::Invalid {
                        cell: c,
                        reason: "component after an empty slot".into(),
                    });
                }
                if id as usize >= self.legend.len() {
                    return Err(FieldError::Invalid {
                        cell: c,
                        reason: format!("component id {id} outside legend"),
                    });
                }
                if !(f.is_finite() && f > 0.0 && f <= prev) {
                    return Err(FieldError::Invalid {
                        cell: c,
                        reason: format!("fraction {f} invalid or not sorted"),
                    });
                }
                prev = f;
                sum += f;
            }
            // A cell whose first slot is empty is an empty mixture; any other must sum to 1.
            let cell_is_empty = self.ids[c * self.slots] == EMPTY_SLOT;
            if !cell_is_empty && (sum - 1.0).abs() > 1e-9 {
                return Err(FieldError::Invalid {
                    cell: c,
                    reason: format!("fractions sum to {sum}, not 1"),
                });
            }
        }
        Ok(())
    }
}

/// A field: its spec plus its values.
#[derive(Debug, Clone, PartialEq)]
pub struct Field {
    pub spec: FieldSpec,
    pub data: FieldData,
}

impl Field {
    pub fn new(spec: FieldSpec, data: FieldData) -> Self {
        Self { spec, data }
    }

    pub fn kind_of(data: &FieldData) -> FieldKind {
        match data {
            FieldData::Scalar(_) => FieldKind::Scalar,
            FieldData::Vector(_) => FieldKind::Vector,
            FieldData::Categorical(_) => FieldKind::Categorical,
            FieldData::Composition(_) => FieldKind::Composition,
            FieldData::Global(_) => FieldKind::Global,
            FieldData::Layered(_) => FieldKind::Layered,
        }
    }

    /// Number of cells (0 for a global value).
    pub fn len(&self) -> usize {
        match &self.data {
            FieldData::Scalar(v) => v.len(),
            FieldData::Vector(v) => v.len(),
            FieldData::Categorical(c) => c.values.len(),
            FieldData::Composition(c) => c.cell_count(),
            FieldData::Global(_) => 0,
            FieldData::Layered(l) => l.cell_count(),
        }
    }

    pub fn is_global(&self) -> bool {
        matches!(self.data, FieldData::Global(_))
    }

    pub fn as_global(&self) -> Option<&GlobalValue> {
        match &self.data {
            FieldData::Global(g) => Some(g),
            _ => None,
        }
    }

    pub fn as_vector(&self) -> Option<&[Vec3]> {
        match &self.data {
            FieldData::Vector(v) => Some(v),
            _ => None,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn as_scalar(&self) -> Option<&[f64]> {
        match &self.data {
            FieldData::Scalar(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_composition(&self) -> Option<&CompositionField> {
        match &self.data {
            FieldData::Composition(c) => Some(c),
            _ => None,
        }
    }

    pub fn as_layered(&self) -> Option<&LayeredField> {
        match &self.data {
            FieldData::Layered(l) => Some(l),
            _ => None,
        }
    }

    pub fn as_categorical(&self) -> Option<&CategoricalField> {
        match &self.data {
            FieldData::Categorical(c) => Some(c),
            _ => None,
        }
    }

    /// Check length, kind and value validity. Errors name the first bad cell.
    pub fn validate(&self, cells: usize) -> Result<(), FieldError> {
        if Self::kind_of(&self.data) != self.spec.kind {
            return Err(FieldError::KindMismatch {
                expected: self.spec.kind,
                actual: Self::kind_of(&self.data),
            });
        }
        if let FieldData::Global(g) = &self.data {
            return g
                .validate()
                .map_err(|reason| FieldError::InvalidGlobal { reason });
        }
        if self.len() != cells {
            return Err(FieldError::WrongLength {
                expected: cells,
                actual: self.len(),
            });
        }
        match &self.data {
            FieldData::Scalar(v) => {
                if let Some(i) = v.iter().position(|x| !x.is_finite()) {
                    return Err(FieldError::Invalid {
                        cell: i,
                        reason: format!("non-finite value {}", v[i]),
                    });
                }
            }
            FieldData::Vector(v) => {
                if let Some(i) = v.iter().position(|x| !x.is_finite()) {
                    return Err(FieldError::Invalid {
                        cell: i,
                        reason: "non-finite vector".into(),
                    });
                }
            }
            FieldData::Categorical(c) => {
                if let Some(i) = c.values.iter().position(|&x| x as usize >= c.labels.len()) {
                    return Err(FieldError::Invalid {
                        cell: i,
                        reason: format!("category {} has no label", c.values[i]),
                    });
                }
            }
            FieldData::Composition(c) => c.validate(cells)?,
            FieldData::Layered(l) => l
                .validate(cells)
                .map_err(|reason| FieldError::InvalidLayers { reason })?,
            FieldData::Global(_) => unreachable!("handled above"),
        }
        Ok(())
    }

    /// BLAKE3 checksum of the values (and labels/legend). Equal checksums mean
    /// bit-identical data; used to verify determinism.
    pub fn data_checksum(&self) -> String {
        let mut h = blake3::Hasher::new();
        h.update(b"planet-engine/field-data/v1");
        match &self.data {
            FieldData::Scalar(v) => {
                h.update(b"scalar");
                for x in v {
                    h.update(&x.to_le_bytes());
                }
            }
            FieldData::Vector(v) => {
                h.update(b"vector");
                for p in v {
                    for c in p.to_array() {
                        h.update(&c.to_le_bytes());
                    }
                }
            }
            FieldData::Categorical(c) => {
                h.update(b"categorical");
                for l in &c.labels {
                    h.update(&(l.len() as u64).to_le_bytes());
                    h.update(l.as_bytes());
                }
                for x in &c.values {
                    h.update(&x.to_le_bytes());
                }
            }
            FieldData::Composition(c) => {
                h.update(b"composition");
                h.update(&(c.slots as u64).to_le_bytes());
                for l in &c.legend {
                    h.update(&(l.len() as u64).to_le_bytes());
                    h.update(l.as_bytes());
                }
                for x in &c.ids {
                    h.update(&x.to_le_bytes());
                }
                for x in &c.fractions {
                    h.update(&x.to_le_bytes());
                }
            }
            FieldData::Global(g) => {
                h.update(b"global");
                g.hash_into(&mut h);
            }
            FieldData::Layered(l) => {
                h.update(b"layered");
                l.hash_into(&mut h);
            }
        }
        h.finalize().to_hex().to_string()
    }
}

/// Field validation errors.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FieldError {
    #[error("expected {expected} values, found {actual}")]
    WrongLength { expected: usize, actual: usize },
    #[error("expected a {expected:?} field, found {actual:?}")]
    KindMismatch {
        expected: FieldKind,
        actual: FieldKind,
    },
    #[error("invalid value at cell {cell}: {reason}")]
    Invalid { cell: usize, reason: String },
    #[error("invalid planet-wide value: {reason}")]
    InvalidGlobal { reason: String },
    #[error("invalid layers: {reason}")]
    InvalidLayers { reason: String },
}

#[cfg(test)]
mod tests {
    use super::*;

    fn legend() -> Vec<String> {
        ["quartz", "orthoclase", "albite", "muscovite"]
            .iter()
            .map(|s| s.to_string())
            .collect()
    }

    #[test]
    fn composition_set_sorts_normalizes_and_reports_truncation() {
        let mut c = CompositionField::new(2, 2, legend());
        let dropped = c.set_cell(0, &[(0, 0.3), (1, 0.5), (2, 0.2)]).unwrap();
        assert!((dropped - 0.2).abs() < 1e-15);
        let parts: Vec<_> = c.cell(0).collect();
        assert_eq!(parts[0].0, 1);
        assert_eq!(parts[1].0, 0);
        assert!((parts[0].1 - 0.625).abs() < 1e-15);
        assert!((parts.iter().map(|p| p.1).sum::<f64>() - 1.0).abs() < 1e-15);
        assert_eq!(c.dominant(0), Some(1));
        assert_eq!(c.dominant(1), None);
        let f = Field::new(
            FieldSpec::new("x", FieldKind::Composition, Unit::mass_fraction(), ""),
            FieldData::Composition(c),
        );
        f.validate(2).unwrap();
    }

    #[test]
    fn composition_merges_duplicates_and_rejects_bad_ids() {
        let mut c = CompositionField::new(1, 4, legend());
        c.set_cell(0, &[(0, 0.25), (0, 0.25), (3, 0.5)]).unwrap();
        let parts: Vec<_> = c.cell(0).collect();
        assert_eq!(parts.len(), 2);
        assert!(c.set_cell(0, &[(9, 1.0)]).is_err());
        assert!(c.set_cell(0, &[(0, f64::NAN)]).is_err());
    }

    #[test]
    fn validation_catches_problems() {
        let f = Field::new(
            FieldSpec::scalar("e", Unit::meter(), ""),
            FieldData::Scalar(vec![1.0, f64::NAN]),
        );
        assert_eq!(
            f.validate(2),
            Err(FieldError::Invalid {
                cell: 1,
                reason: "non-finite value NaN".into()
            })
        );
        assert!(matches!(f.validate(3), Err(FieldError::WrongLength { .. })));
        let g = Field::new(
            FieldSpec::scalar("e", Unit::meter(), ""),
            FieldData::Vector(vec![Vec3::X]),
        );
        assert!(matches!(
            g.validate(1),
            Err(FieldError::KindMismatch { .. })
        ));
    }

    #[test]
    fn global_values_validate_and_hash() {
        let spec = FieldSpec::new("g", FieldKind::Global, Unit::kilogram(), "");
        let mut m = BTreeMap::new();
        m.insert("Fe".to_string(), 1.0);
        let a = Field::new(spec.clone(), FieldData::Global(GlobalValue::Map(m.clone())));
        a.validate(10).unwrap();
        m.insert("Ni".to_string(), f64::NAN);
        let bad = Field::new(spec.clone(), FieldData::Global(GlobalValue::Map(m)));
        assert!(matches!(
            bad.validate(10),
            Err(FieldError::InvalidGlobal { .. })
        ));

        let t = Table::new()
            .with("d", Unit::meter(), "", vec![1.0, 2.0])
            .with("age", Unit::second(), "", vec![3.0]);
        let bad = Field::new(spec.clone(), FieldData::Global(GlobalValue::Table(t)));
        assert!(bad.validate(10).is_err(), "ragged table");
        let t = Table::new().with("d", Unit::meter(), "", vec![1.0, 2.0]);
        let ok = Field::new(
            spec.clone(),
            FieldData::Global(GlobalValue::Table(t.clone())),
        );
        ok.validate(10).unwrap();
        let mut t2 = t;
        t2.columns[0].values[1] = 2.5;
        let other = Field::new(spec, FieldData::Global(GlobalValue::Table(t2)));
        assert_ne!(ok.data_checksum(), other.data_checksum());
    }

    #[test]
    fn checksum_detects_single_bit_changes() {
        let a = Field::new(
            FieldSpec::scalar("e", Unit::meter(), ""),
            FieldData::Scalar(vec![1.0, 2.0]),
        );
        let mut b = a.clone();
        if let FieldData::Scalar(v) = &mut b.data {
            v[1] = f64::from_bits(2.0f64.to_bits() + 1);
        }
        assert_ne!(a.data_checksum(), b.data_checksum());
        assert_eq!(a.data_checksum(), a.clone().data_checksum());
    }
}

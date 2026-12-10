//! Typed data defined on the cells of a [`SphereGrid`](crate::grid::SphereGrid).

use crate::math::Vec3;
use crate::units::Unit;
use serde::{Deserialize, Serialize};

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
    pub fn new(name: impl Into<String>, kind: FieldKind, unit: Unit, description: impl Into<String>) -> Self {
        Self { name: name.into(), kind, unit, description: description.into() }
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
        Self { slots, legend, ids: vec![EMPTY_SLOT; cells * slots], fractions: vec![0.0; cells * slots] }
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
                return Err(FieldError::Invalid { cell, reason: format!("component id {id} outside legend") });
            }
            if !(f.is_finite() && f >= 0.0) {
                return Err(FieldError::Invalid { cell, reason: format!("fraction {f} is not a finite non-negative number") });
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
        Ok(if total > 0.0 { (total - kept) / total } else { 0.0 })
    }

    fn validate(&self, cells: usize) -> Result<(), FieldError> {
        if self.ids.len() != cells * self.slots || self.fractions.len() != cells * self.slots {
            return Err(FieldError::WrongLength { expected: cells * self.slots, actual: self.ids.len() });
        }
        for c in 0..cells {
            let mut sum = 0.0;
            let mut prev = f64::INFINITY;
            let mut seen_empty = false;
            for s in 0..self.slots {
                let (id, f) = (self.ids[c * self.slots + s], self.fractions[c * self.slots + s]);
                if id == EMPTY_SLOT {
                    if f != 0.0 {
                        return Err(FieldError::Invalid { cell: c, reason: "empty slot with non-zero fraction".into() });
                    }
                    seen_empty = true;
                    continue;
                }
                if seen_empty {
                    return Err(FieldError::Invalid { cell: c, reason: "component after an empty slot".into() });
                }
                if id as usize >= self.legend.len() {
                    return Err(FieldError::Invalid { cell: c, reason: format!("component id {id} outside legend") });
                }
                if !(f.is_finite() && f > 0.0 && f <= prev) {
                    return Err(FieldError::Invalid { cell: c, reason: format!("fraction {f} invalid or not sorted") });
                }
                prev = f;
                sum += f;
            }
            // A cell whose first slot is empty is an empty mixture; any other must sum to 1.
            let cell_is_empty = self.ids[c * self.slots] == EMPTY_SLOT;
            if !cell_is_empty && (sum - 1.0).abs() > 1e-9 {
                return Err(FieldError::Invalid { cell: c, reason: format!("fractions sum to {sum}, not 1") });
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
        }
    }

    pub fn len(&self) -> usize {
        match &self.data {
            FieldData::Scalar(v) => v.len(),
            FieldData::Vector(v) => v.len(),
            FieldData::Categorical(c) => c.values.len(),
            FieldData::Composition(c) => c.cell_count(),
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

    pub fn as_categorical(&self) -> Option<&CategoricalField> {
        match &self.data {
            FieldData::Categorical(c) => Some(c),
            _ => None,
        }
    }

    /// Check length, kind and value validity. Errors name the first bad cell.
    pub fn validate(&self, cells: usize) -> Result<(), FieldError> {
        if Self::kind_of(&self.data) != self.spec.kind {
            return Err(FieldError::KindMismatch { expected: self.spec.kind, actual: Self::kind_of(&self.data) });
        }
        if self.len() != cells {
            return Err(FieldError::WrongLength { expected: cells, actual: self.len() });
        }
        match &self.data {
            FieldData::Scalar(v) => {
                if let Some(i) = v.iter().position(|x| !x.is_finite()) {
                    return Err(FieldError::Invalid { cell: i, reason: format!("non-finite value {}", v[i]) });
                }
            }
            FieldData::Vector(v) => {
                if let Some(i) = v.iter().position(|x| !x.is_finite()) {
                    return Err(FieldError::Invalid { cell: i, reason: "non-finite vector".into() });
                }
            }
            FieldData::Categorical(c) => {
                if let Some(i) = c.values.iter().position(|&x| x as usize >= c.labels.len()) {
                    return Err(FieldError::Invalid { cell: i, reason: format!("category {} has no label", c.values[i]) });
                }
            }
            FieldData::Composition(c) => c.validate(cells)?,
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
    KindMismatch { expected: FieldKind, actual: FieldKind },
    #[error("invalid value at cell {cell}: {reason}")]
    Invalid { cell: usize, reason: String },
}

#[cfg(test)]
mod tests {
    use super::*;

    fn legend() -> Vec<String> {
        ["quartz", "orthoclase", "albite", "muscovite"].iter().map(|s| s.to_string()).collect()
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
        let f = Field::new(FieldSpec::new("x", FieldKind::Composition, Unit::mass_fraction(), ""), FieldData::Composition(c));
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
        let f = Field::new(FieldSpec::scalar("e", Unit::meter(), ""), FieldData::Scalar(vec![1.0, f64::NAN]));
        assert_eq!(f.validate(2), Err(FieldError::Invalid { cell: 1, reason: "non-finite value NaN".into() }));
        assert!(matches!(f.validate(3), Err(FieldError::WrongLength { .. })));
        let g = Field::new(FieldSpec::scalar("e", Unit::meter(), ""), FieldData::Vector(vec![Vec3::X]));
        assert!(matches!(g.validate(1), Err(FieldError::KindMismatch { .. })));
    }

    #[test]
    fn checksum_detects_single_bit_changes() {
        let a = Field::new(FieldSpec::scalar("e", Unit::meter(), ""), FieldData::Scalar(vec![1.0, 2.0]));
        let mut b = a.clone();
        if let FieldData::Scalar(v) = &mut b.data {
            v[1] = f64::from_bits(2.0f64.to_bits() + 1);
        }
        assert_ne!(a.data_checksum(), b.data_checksum());
        assert_eq!(a.data_checksum(), a.clone().data_checksum());
    }
}

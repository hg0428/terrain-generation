//! Per-cell stacks of layers: the vertical structure of a planet's crust,
//! from the base of the column to the surface.
//!
//! Every cell holds a stack of layers, bottom first. Each layer has
//!
//! - a thickness (m, solid-equivalent: porosity is not followed);
//! - the time span over which it formed, in seconds before present
//!   (youngest and oldest), or nothing where no process recorded it;
//! - the process that formed it, an index into `origins` (for example
//!   `fluvial`, `marine`, or `unrecorded` for layers made before formation
//!   ages were kept);
//! - its composition as volume fractions of a few *members*.
//!
//! A member is a material of the material database under a label that may
//! say its role (`crust:granodiorite`, `lava0:mare_basalt_low_ti`). Following
//! members rather than minerals keeps a layer to a handful of numbers, and
//! every mixture the engine makes is a mixture of the materials it started
//! from; minerals follow from the materials' own mineral mixtures, weighted
//! by bulk density (see [`LayeredField::minerals_of`]).
//!
//! Storage is flat (compressed-row style): `offsets[c]..offsets[c + 1]` are
//! the layers of cell `c`, and every per-layer array is indexed by layer.
//! `fractions` holds `layers × members` values.

use serde::{Deserialize, Serialize};

/// A component layers are mixed from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LayerMember {
    /// Unique within the field, e.g. `crust:granodiorite`.
    pub label: String,
    /// Material id in the material database.
    pub material: String,
}

/// Per-cell stacks of layers. See the module documentation.
///
/// Equality compares the numbers bit for bit, so two fields with the same
/// unrecorded (NaN) formation times are equal.
#[derive(Debug, Clone)]
pub struct LayeredField {
    pub members: Vec<LayerMember>,
    /// Labels of the processes that form layers.
    pub origins: Vec<String>,
    /// `cells + 1` layer offsets, non-decreasing, starting at 0.
    pub offsets: Vec<u32>,
    /// Thickness of each layer (m), positive.
    pub thickness: Vec<f64>,
    /// Youngest formation time of each layer (s before present); NaN where
    /// not recorded (then `formed_oldest_s` is NaN too).
    pub formed_youngest_s: Vec<f64>,
    /// Oldest formation time of each layer (s before present); NaN where
    /// not recorded.
    pub formed_oldest_s: Vec<f64>,
    /// Origin of each layer, an index into `origins`.
    pub origin: Vec<u16>,
    /// `layers × members` volume fractions, each layer summing to 1.
    pub fractions: Vec<f32>,
}

impl PartialEq for LayeredField {
    fn eq(&self, other: &Self) -> bool {
        fn bits(a: &[f64], b: &[f64]) -> bool {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
        }
        self.members == other.members
            && self.origins == other.origins
            && self.offsets == other.offsets
            && bits(&self.thickness, &other.thickness)
            && bits(&self.formed_youngest_s, &other.formed_youngest_s)
            && bits(&self.formed_oldest_s, &other.formed_oldest_s)
            && self.origin == other.origin
            && self.fractions.len() == other.fractions.len()
            && self
                .fractions
                .iter()
                .zip(&other.fractions)
                .all(|(x, y)| x.to_bits() == y.to_bits())
    }
}

/// One layer, for building a field.
#[derive(Debug, Clone, PartialEq)]
pub struct Layer {
    pub thickness: f64,
    /// (youngest, oldest) formation time, s before present.
    pub formed_s: Option<(f64, f64)>,
    pub origin: u16,
    /// Volume fractions over the field's members.
    pub fractions: Vec<f32>,
}

/// One layer of a cell, borrowed.
#[derive(Debug, Clone, Copy)]
pub struct LayerRef<'a> {
    pub thickness: f64,
    pub formed_s: Option<(f64, f64)>,
    pub origin: u16,
    pub fractions: &'a [f32],
}

/// Tolerance on a layer's fractions summing to 1 (they are stored as f32).
const SUM_TOLERANCE: f64 = 1e-5;

impl LayeredField {
    /// A field with no layers in any of `cells` cells.
    pub fn empty(cells: usize, members: Vec<LayerMember>, origins: Vec<String>) -> Self {
        LayeredField {
            members,
            origins,
            offsets: vec![0; cells + 1],
            thickness: Vec::new(),
            formed_youngest_s: Vec::new(),
            formed_oldest_s: Vec::new(),
            origin: Vec::new(),
            fractions: Vec::new(),
        }
    }

    /// Build from each cell's layers, bottom first. Zero-thickness layers are
    /// dropped.
    pub fn from_cells<I, L>(members: Vec<LayerMember>, origins: Vec<String>, cells: I) -> Self
    where
        I: IntoIterator<Item = L>,
        L: IntoIterator<Item = Layer>,
    {
        let mut f = LayeredField::empty(0, members, origins);
        for cell in cells {
            for l in cell {
                f.push_layer(&l);
            }
            f.offsets.push(f.thickness.len() as u32);
        }
        f
    }

    fn push_layer(&mut self, l: &Layer) {
        if l.thickness <= 0.0 {
            return;
        }
        assert_eq!(
            l.fractions.len(),
            self.members.len(),
            "fractions per member"
        );
        self.thickness.push(l.thickness);
        let (y, o) = l.formed_s.unwrap_or((f64::NAN, f64::NAN));
        self.formed_youngest_s.push(y);
        self.formed_oldest_s.push(o);
        self.origin.push(l.origin);
        self.fractions.extend_from_slice(&l.fractions);
    }

    pub fn cell_count(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    pub fn layer_count(&self) -> usize {
        self.thickness.len()
    }

    /// Layers of a cell, bottom first.
    pub fn layers(&self, cell: usize) -> impl DoubleEndedIterator<Item = LayerRef<'_>> + '_ {
        let e = self.members.len();
        (self.offsets[cell] as usize..self.offsets[cell + 1] as usize).map(move |i| LayerRef {
            thickness: self.thickness[i],
            formed_s: if self.formed_youngest_s[i].is_nan() {
                None
            } else {
                Some((self.formed_youngest_s[i], self.formed_oldest_s[i]))
            },
            origin: self.origin[i],
            fractions: &self.fractions[i * e..(i + 1) * e],
        })
    }

    /// Total thickness of a cell's column (m).
    pub fn total_thickness(&self, cell: usize) -> f64 {
        crate::math::stable_sum(self.layers(cell).map(|l| l.thickness))
    }

    /// Thickness of each member within the top `depth` metres of a cell,
    /// added to `out` (one entry per member). Returns the thickness sampled,
    /// less than `depth` where the column is thinner.
    pub fn sample_top(&self, cell: usize, depth: f64, out: &mut [f64]) -> f64 {
        let mut left = depth.max(0.0);
        let mut got = 0.0;
        for l in self.layers(cell).rev() {
            if left <= 0.0 {
                break;
            }
            let t = l.thickness.min(left);
            for (o, &f) in out.iter_mut().zip(l.fractions) {
                *o += t * f as f64;
            }
            left -= t;
            got += t;
        }
        got
    }

    /// Thickness of each member between depths `top` and `bottom` below
    /// the top of a cell's column (m), added to `out`. Returns the thickness
    /// sampled, less than `bottom − top` where the column ends above
    /// `bottom`.
    pub fn sample_between(&self, cell: usize, top: f64, bottom: f64, out: &mut [f64]) -> f64 {
        let mut depth = 0.0; // depth of the current layer's top
        let mut got = 0.0;
        for l in self.layers(cell).rev() {
            let base = depth + l.thickness;
            let t = base.min(bottom) - depth.max(top);
            if t > 0.0 {
                for (o, &f) in out.iter_mut().zip(l.fractions) {
                    *o += t * f as f64;
                }
                got += t;
            }
            if base >= bottom {
                break;
            }
            depth = base;
        }
        got
    }

    /// Mineral mass fractions of a mixture given as member volumes (or
    /// volume fractions): each member's material contributes its own
    /// mineral mixture weighted by volume × bulk density. `None` if the
    /// mixture is empty or a member's material is not in the database.
    pub fn minerals_of(
        &self,
        member_volumes: &[f64],
        db: &crate::material::MaterialDatabase,
    ) -> Option<Vec<(String, f64)>> {
        let mut acc: std::collections::BTreeMap<&str, f64> = Default::default();
        let mut total = 0.0;
        for (m, &v) in self.members.iter().zip(member_volumes) {
            if v <= 0.0 {
                continue;
            }
            let mat = db.material(&m.material)?;
            let w = v * mat.bulk_density_kg_m3;
            for (k, f) in &mat.def.minerals {
                *acc.entry(k.as_str()).or_insert(0.0) += w * f;
            }
            total += w;
        }
        (total > 0.0).then(|| {
            acc.into_iter()
                .map(|(k, x)| (k.to_string(), x / total))
                .collect()
        })
    }

    /// Check structure and values against a cell count.
    pub fn validate(&self, cells: usize) -> Result<(), String> {
        if self.offsets.len() != cells + 1 {
            return Err(format!(
                "{} layer offsets, expected {}",
                self.offsets.len(),
                cells + 1
            ));
        }
        if self.offsets[0] != 0 || self.offsets.windows(2).any(|w| w[1] < w[0]) {
            return Err("layer offsets must start at 0 and not decrease".into());
        }
        let n = self.thickness.len();
        if *self.offsets.last().expect("offsets") as usize != n {
            return Err("last layer offset does not match the layer count".into());
        }
        let e = self.members.len();
        if self.formed_youngest_s.len() != n
            || self.formed_oldest_s.len() != n
            || self.origin.len() != n
            || self.fractions.len() != n * e
        {
            return Err("per-layer arrays have different lengths".into());
        }
        let mut labels = std::collections::BTreeSet::new();
        for m in &self.members {
            if m.label.is_empty() || m.material.is_empty() || !labels.insert(&m.label) {
                return Err(format!("member '{}' is empty or duplicated", m.label));
            }
        }
        for i in 0..n {
            let t = self.thickness[i];
            if !(t.is_finite() && t > 0.0) {
                return Err(format!("layer {i}: thickness {t} is not positive"));
            }
            let (y, o) = (self.formed_youngest_s[i], self.formed_oldest_s[i]);
            let recorded = y.is_finite() && o.is_finite() && y <= o;
            if !(recorded || (y.is_nan() && o.is_nan())) {
                return Err(format!("layer {i}: formation span ({y}, {o}) is invalid"));
            }
            if self.origin[i] as usize >= self.origins.len() {
                return Err(format!("layer {i}: origin {} has no label", self.origin[i]));
            }
            let f = &self.fractions[i * e..(i + 1) * e];
            if f.iter().any(|x| !(x.is_finite() && *x >= 0.0)) {
                return Err(format!("layer {i}: fractions must be finite and ≥ 0"));
            }
            let sum: f64 = f.iter().map(|&x| x as f64).sum();
            if (sum - 1.0).abs() > SUM_TOLERANCE {
                return Err(format!("layer {i}: fractions sum to {sum}, not 1"));
            }
        }
        Ok(())
    }

    /// Feed the field into a hasher canonically.
    pub(crate) fn hash_into(&self, h: &mut blake3::Hasher) {
        let s = |h: &mut blake3::Hasher, t: &str| {
            h.update(&(t.len() as u64).to_le_bytes());
            h.update(t.as_bytes());
        };
        h.update(&(self.members.len() as u64).to_le_bytes());
        for m in &self.members {
            s(h, &m.label);
            s(h, &m.material);
        }
        h.update(&(self.origins.len() as u64).to_le_bytes());
        for o in &self.origins {
            s(h, o);
        }
        for x in &self.offsets {
            h.update(&x.to_le_bytes());
        }
        for v in [
            &self.thickness,
            &self.formed_youngest_s,
            &self.formed_oldest_s,
        ] {
            for x in v {
                h.update(&x.to_le_bytes());
            }
        }
        for x in &self.origin {
            h.update(&x.to_le_bytes());
        }
        for x in &self.fractions {
            h.update(&x.to_le_bytes());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn members() -> Vec<LayerMember> {
        ["granite", "basalt"]
            .iter()
            .map(|m| LayerMember {
                label: format!("crust:{m}"),
                material: m.to_string(),
            })
            .collect()
    }

    fn sample() -> LayeredField {
        LayeredField::from_cells(
            members(),
            vec!["unrecorded".into(), "fluvial".into()],
            vec![
                vec![
                    Layer {
                        thickness: 1000.0,
                        formed_s: None,
                        origin: 0,
                        fractions: vec![1.0, 0.0],
                    },
                    Layer {
                        thickness: 10.0,
                        formed_s: Some((0.0, 1e13)),
                        origin: 1,
                        fractions: vec![0.25, 0.75],
                    },
                ],
                vec![],
                vec![Layer {
                    thickness: 0.0, // dropped
                    formed_s: None,
                    origin: 0,
                    fractions: vec![0.0, 1.0],
                }],
            ],
        )
    }

    #[test]
    fn builds_validates_and_samples() {
        let f = sample();
        assert_eq!(f.cell_count(), 3);
        assert_eq!(f.layer_count(), 2);
        f.validate(3).unwrap();
        assert_eq!(f.total_thickness(0), 1010.0);
        assert_eq!(f.total_thickness(1), 0.0);
        let top: Vec<_> = f.layers(0).rev().collect();
        assert_eq!(top[0].origin, 1);
        assert_eq!(top[0].formed_s, Some((0.0, 1e13)));
        assert_eq!(top[1].formed_s, None);
        let mut out = [0.0; 2];
        let got = f.sample_top(0, 20.0, &mut out);
        assert_eq!(got, 20.0);
        assert!((out[0] - 12.5).abs() < 1e-6 && (out[1] - 7.5).abs() < 1e-6);
        let mut out = [0.0; 2];
        assert_eq!(f.sample_top(0, 5000.0, &mut out), 1010.0);
        // 5 m of the deposit and 15 m of the granite below it.
        let mut out = [0.0; 2];
        assert_eq!(f.sample_between(0, 5.0, 25.0, &mut out), 20.0);
        assert!((out[0] - 16.25).abs() < 1e-6 && (out[1] - 3.75).abs() < 1e-6);
        let mut out = [0.0; 2];
        assert_eq!(f.sample_between(0, 1000.0, 2000.0, &mut out), 10.0);
    }

    #[test]
    fn rejects_bad_fields() {
        let mut f = sample();
        f.fractions[2] = 0.5; // second layer sums to 1.25
        assert!(f.validate(3).is_err());
        let mut f = sample();
        f.formed_oldest_s[0] = 1.0; // one of the pair recorded
        assert!(f.validate(3).is_err());
        let mut f = sample();
        f.origin[1] = 7;
        assert!(f.validate(3).is_err());
        assert!(sample().validate(4).is_err());
        let mut f = sample();
        f.members[1].label = "crust:granite".into();
        assert!(f.validate(3).is_err());
    }

    #[test]
    fn minerals_weight_by_bulk_density() {
        let db = crate::material::MaterialDatabase::builtin();
        let f = sample();
        let m = f.minerals_of(&[1.0, 0.0], &db).unwrap();
        let granite = db.material("granite").unwrap();
        for (k, x) in &m {
            assert!((granite.def.minerals[k] - x).abs() < 1e-12);
        }
        assert!(f.minerals_of(&[0.0, 0.0], &db).is_none());
        let sum: f64 = f
            .minerals_of(&[0.3, 0.7], &db)
            .unwrap()
            .iter()
            .map(|p| p.1)
            .sum();
        assert!((sum - 1.0).abs() < 1e-12);
    }
}

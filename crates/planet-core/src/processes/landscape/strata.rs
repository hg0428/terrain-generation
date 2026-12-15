//! The column under each cell while the landscape evolves: the column the
//! stage received, less what has been eroded from its top, under a stack of
//! new deposits.
//!
//! Composition is followed in the input column's members (materials by
//! role), as volume per unit area (m) of each member, so a sediment is the
//! mixture of the rocks it came from. Removal always takes the youngest
//! deposits first, then the inherited column from its top down, then the
//! substrate below the column.
//!
//! Deposits are pooled by time bin (`layer_interval_s`) and origin: a new
//! deposit joins the layer of its origin formed in the current bin, if the
//! layers above that one are all from the current bin too; otherwise it
//! starts a new layer on top. So the order of deposits within one bin is not
//! recorded, and a cell holds at most one layer per origin per bin. A layer
//! records the youngest and oldest times at which it received material.

use crate::field::{Layer, LayerMember, LayeredField};
use crate::math::NeumaierSum;

/// What formed a deposit. The order is the order of the labels in
/// [`ORIGIN_LABELS`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Origin {
    Fluvial,
    Lacustrine,
    Marine,
    Hillslope,
}

pub(super) const ORIGIN_LABELS: [&str; 4] = ["fluvial", "lacustrine", "marine", "hillslope"];

/// Deposits of one cell, bottom first. Compositions are fractions over
/// members (f64 while the stage runs, so repeated merging does not drift).
#[derive(Default, Clone)]
struct Deposits {
    thick: Vec<f64>,
    youngest: Vec<f64>,
    oldest: Vec<f64>,
    origin: Vec<Origin>,
    bin: Vec<u32>,
    comp: Vec<f64>,
}

pub(super) struct Strata<'a> {
    base: &'a LayeredField,
    e: usize,
    /// Thickness eroded from the top of each cell's inherited column (m).
    cut: Vec<f64>,
    deposits: Vec<Deposits>,
    /// Member that stands for ground below the inherited column.
    substrate: Option<usize>,
    /// Volume eroded from the inherited column and substrate, per member (m³).
    pub eroded: Vec<NeumaierSum>,
    /// Volume eroded below the inherited column (m³).
    pub below_column: NeumaierSum,
    /// Volume eroded where neither the column nor a substrate member could
    /// say what it was (m³); not counted in `eroded`.
    pub unassigned: NeumaierSum,
    scratch: Vec<f64>,
}

impl<'a> Strata<'a> {
    /// `substrate`: the member below the column (e.g. the mantle), if the
    /// column names one.
    pub fn new(base: &'a LayeredField, substrate: Option<usize>) -> Self {
        let n = base.cell_count();
        let e = base.members.len();
        Strata {
            base,
            e,
            cut: vec![0.0; n],
            deposits: vec![Deposits::default(); n],
            substrate,
            eroded: (0..e).map(|_| NeumaierSum::default()).collect(),
            below_column: NeumaierSum::default(),
            unassigned: NeumaierSum::default(),
            scratch: vec![0.0; e],
        }
    }

    pub fn members(&self) -> usize {
        self.e
    }

    pub fn cut(&self, c: usize) -> f64 {
        self.cut[c]
    }

    pub fn has_deposits(&self, c: usize) -> bool {
        !self.deposits[c].thick.is_empty()
    }

    /// Member thicknesses (m) of the top `t` metres of cell `c`, added to
    /// `out`, without changing anything.
    pub fn peek_top(&self, c: usize, t: f64, out: &mut [f64]) {
        let d = &self.deposits[c];
        let mut left = t;
        for i in (0..d.thick.len()).rev() {
            if left <= 0.0 {
                return;
            }
            let take = d.thick[i].min(left);
            for (o, f) in out.iter_mut().zip(&d.comp[i * self.e..(i + 1) * self.e]) {
                *o += take * f;
            }
            left -= take;
        }
        if left > 0.0 {
            self.sample_rock(c, left, out);
        }
    }

    /// The inherited column (then substrate) from the current cut down by
    /// `t`, added to `out`. Returns the thickness taken from below the
    /// column and the thickness nothing could be assigned to.
    fn sample_rock(&self, c: usize, t: f64, out: &mut [f64]) -> (f64, f64) {
        let top = self.cut[c];
        let got = self.base.sample_between(c, top, top + t, out);
        let rest = t - got;
        if rest <= 0.0 {
            return (0.0, 0.0);
        }
        match self.substrate {
            Some(m) => {
                out[m] += rest;
                (rest, 0.0)
            }
            None => {
                // The column's bottom layer stands for what lies below it.
                match self.base.layers(c).next() {
                    Some(bottom) => {
                        for (o, &f) in out.iter_mut().zip(bottom.fractions) {
                            *o += rest * f as f64;
                        }
                        (rest, 0.0)
                    }
                    None => (rest, rest),
                }
            }
        }
    }

    /// Remove the top `t` metres of cell `c` (area `a` m²): deposits first,
    /// then rock. The removed member thicknesses are added to `out`.
    pub fn remove_top(&mut self, c: usize, t: f64, a: f64, out: &mut [f64]) {
        let e = self.e;
        let d = &mut self.deposits[c];
        let mut left = t;
        while left > 0.0 {
            let Some(&top) = d.thick.last() else { break };
            let i = d.thick.len() - 1;
            let take = top.min(left);
            for (o, f) in out.iter_mut().zip(&d.comp[i * e..(i + 1) * e]) {
                *o += take * f;
            }
            left -= take;
            if take >= top {
                d.thick.pop();
                d.youngest.pop();
                d.oldest.pop();
                d.origin.pop();
                d.bin.pop();
                d.comp.truncate(i * e);
            } else {
                d.thick[i] = top - take;
            }
        }
        if left > 0.0 {
            let mut rock = std::mem::take(&mut self.scratch);
            rock.iter_mut().for_each(|x| *x = 0.0);
            let (below, none) = self.sample_rock(c, left, &mut rock);
            for (m, v) in rock.iter().enumerate() {
                out[m] += v;
                self.eroded[m].add(v * a);
            }
            self.scratch = rock;
            self.below_column.add(below * a);
            self.unassigned.add(none * a);
            self.cut[c] += left;
        }
    }

    /// Add a deposit `t` metres thick to cell `c`, of composition `comp`
    /// (member amounts in any positive units; normalised here), formed at
    /// `time_bp` seconds before present in time bin `bin`.
    pub fn add_top(
        &mut self,
        c: usize,
        t: f64,
        comp: &[f64],
        origin: Origin,
        bin: u32,
        time_bp: f64,
    ) {
        let sum: f64 = comp.iter().sum();
        if t <= 0.0 || sum <= 0.0 {
            return;
        }
        let e = self.e;
        let d = &mut self.deposits[c];
        let n = d.thick.len();
        let pool = (0..n)
            .rev()
            .take_while(|&i| d.bin[i] == bin)
            .find(|&i| d.origin[i] == origin);
        match pool {
            Some(i) => {
                let old = d.thick[i];
                let total = old + t;
                for (x, f) in d.comp[i * e..(i + 1) * e].iter_mut().zip(comp) {
                    *x = (*x * old + f / sum * t) / total;
                }
                d.thick[i] = total;
                d.youngest[i] = d.youngest[i].min(time_bp);
                d.oldest[i] = d.oldest[i].max(time_bp);
            }
            None => {
                d.thick.push(t);
                d.youngest.push(time_bp);
                d.oldest.push(time_bp);
                d.origin.push(origin);
                d.bin.push(bin);
                d.comp.extend(comp.iter().map(|f| f / sum));
            }
        }
    }

    /// Volume (m³) of each member in all deposits, given cell areas (m²).
    pub fn deposit_volumes(&self, a_m2: &[f64]) -> Vec<f64> {
        let e = self.e;
        let mut out: Vec<NeumaierSum> = (0..e).map(|_| NeumaierSum::default()).collect();
        for (c, d) in self.deposits.iter().enumerate() {
            for i in 0..d.thick.len() {
                for (m, f) in d.comp[i * e..(i + 1) * e].iter().enumerate() {
                    out[m].add(d.thick[i] * f * a_m2[c]);
                }
            }
        }
        out.iter().map(|x| x.value()).collect()
    }

    /// The final column: the inherited layers less the eroded top, then the
    /// deposits. Origins are the input's followed by [`ORIGIN_LABELS`].
    pub fn into_field(self) -> LayeredField {
        let base = self.base;
        let e = self.e;
        let mut origins = base.origins.clone();
        let first = origins.len() as u16;
        origins.extend(ORIGIN_LABELS.iter().map(|s| s.to_string()));
        let members: Vec<LayerMember> = base.members.clone();
        let cells = (0..base.cell_count()).map(|c| {
            let mut layers: Vec<Layer> = Vec::new();
            // Inherited layers, top first, trimmed by the cut.
            let mut left = self.cut[c];
            let mut kept: Vec<Layer> = Vec::new();
            for l in base.layers(c).rev() {
                let t = if left >= l.thickness {
                    left -= l.thickness;
                    continue;
                } else {
                    let t = l.thickness - left;
                    left = 0.0;
                    t
                };
                kept.push(Layer {
                    thickness: t,
                    formed_s: l.formed_s,
                    origin: l.origin,
                    fractions: l.fractions.to_vec(),
                });
            }
            kept.reverse();
            layers.extend(kept);
            let d = &self.deposits[c];
            for i in 0..d.thick.len() {
                let comp = &d.comp[i * e..(i + 1) * e];
                let sum: f64 = comp.iter().sum();
                layers.push(Layer {
                    thickness: d.thick[i],
                    formed_s: Some((d.youngest[i], d.oldest[i])),
                    origin: first + d.origin[i] as u16,
                    fractions: comp.iter().map(|&x| (x / sum) as f32).collect(),
                });
            }
            layers
        });
        LayeredField::from_cells(members, origins, cells)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base() -> LayeredField {
        let members = ["granite", "basalt", "peridotite"]
            .iter()
            .map(|m| LayerMember {
                label: format!("x:{m}"),
                material: m.to_string(),
            })
            .collect();
        LayeredField::from_cells(
            members,
            vec!["unrecorded".into()],
            vec![vec![
                Layer {
                    thickness: 100.0,
                    formed_s: None,
                    origin: 0,
                    fractions: vec![0.0, 1.0, 0.0],
                },
                Layer {
                    thickness: 10.0,
                    formed_s: None,
                    origin: 0,
                    fractions: vec![1.0, 0.0, 0.0],
                },
            ]],
        )
    }

    #[test]
    fn deposits_go_first_then_rock_then_substrate() {
        let b = base();
        let mut s = Strata::new(&b, Some(2));
        s.add_top(0, 4.0, &[0.0, 1.0, 0.0], Origin::Marine, 0, 5.0);
        s.add_top(0, 4.0, &[1.0, 0.0, 0.0], Origin::Marine, 0, 3.0); // merges
        s.add_top(0, 2.0, &[1.0, 0.0, 0.0], Origin::Fluvial, 0, 1.0); // new layer
        s.add_top(0, 1.0, &[0.0, 2.0, 0.0], Origin::Marine, 1, 0.5); // new bin
        s.add_top(0, 1.0, &[0.0, 0.0, 3.0], Origin::Fluvial, 1, 0.4); // new layer
        s.add_top(0, 1.0, &[0.0, 5.0, 0.0], Origin::Marine, 1, 0.3); // pools below
        let mut out = vec![0.0; 3];
        s.remove_top(0, 3.0, 1.0, &mut out);
        assert_eq!(out, vec![0.0, 2.0, 1.0]);
        let mut peek = vec![0.0; 3];
        s.peek_top(0, 6.0, &mut peek);
        assert_eq!(peek, vec![4.0, 2.0, 0.0]);
        let mut out = vec![0.0; 3];
        s.remove_top(0, 6.0, 1.0, &mut out);
        assert_eq!(out, peek);
        let f = s.into_field();
        f.validate(1).unwrap();
        let top = f.layers(0).next_back().unwrap();
        assert_eq!(top.thickness, 4.0);
        assert_eq!(top.formed_s, Some((3.0, 5.0)));
        assert_eq!(f.origins[top.origin as usize], "marine");

        // Erode through everything into the substrate.
        let mut s = Strata::new(&b, Some(2));
        let mut out = vec![0.0; 3];
        s.remove_top(0, 150.0, 2.0, &mut out);
        assert_eq!(out, vec![10.0, 100.0, 40.0]);
        assert_eq!(s.below_column.value(), 80.0);
        assert_eq!(s.eroded[2].value(), 80.0);
        assert_eq!(s.cut(0), 150.0);
        assert_eq!(s.into_field().layer_count(), 0);
    }

    #[test]
    fn partial_cut_trims_the_top_layer() {
        let b = base();
        let mut s = Strata::new(&b, None);
        let mut out = vec![0.0; 3];
        s.remove_top(0, 15.0, 1.0, &mut out);
        assert_eq!(out, vec![10.0, 5.0, 0.0]);
        let f = s.into_field();
        assert_eq!(f.layer_count(), 1);
        assert_eq!(f.total_thickness(0), 95.0);
    }
}

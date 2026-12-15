//! Vertical composition of every cell: a short stack of layers above the
//! Moho, each a thickness and a mixture of a few end-members (crust layers,
//! surface rocks, the mantle, each lava), top on the end of the stack.
//!
//! Composition is followed in end-member space, not mineral space: every
//! mixture the history makes is a linear combination of the materials it
//! started from, so a handful of fractions per layer say everything, and
//! converting to minerals is one matrix product at the end.
//!
//! A cell holds at most `k` layers. When a new layer would exceed that, the
//! adjacent pair whose merge loses the least information is merged (Ward's
//! criterion: the increase in thickness-weighted composition variance,
//! t_a·t_b/(t_a + t_b)·|c_a − c_b|²; ties go to the lower pair). Merging keeps
//! every end-member's volume and the total thickness exactly; only where
//! inside the merged pair each part sat is lost.
//!
//! Below the stack is the substrate (the mantle); digging past the stack's
//! base reports substrate thickness separately.
//!
//! The top `surface` metres (the surface layer, see [`Columns::set_surface`])
//! are kept apart: a layer boundary is kept at that depth and no merge
//! crosses it, so the surface layer's composition is exact however thin
//! the deposits on it.

use rayon::prelude::*;

/// Layer stacks for `n` cells, `k` layers each at most, `e` end-members.
pub struct Columns {
    k: usize,
    e: usize,
    len: Vec<u8>,
    /// Thickness (m), `n·k`, bottom first within a cell.
    thick: Vec<f64>,
    /// End-member fractions, `n·k·e`, summing to 1 in each layer.
    frac: Vec<f32>,
    /// Depth of the kept boundary under the surface layer (0: none).
    surface: f64,
}

/// One cell's stack, borrowed for changes.
pub struct Cell<'a> {
    k: usize,
    e: usize,
    surface: f64,
    len: &'a mut u8,
    thick: &'a mut [f64],
    frac: &'a mut [f32],
}

/// One cell's stack, borrowed for reading.
#[derive(Clone, Copy)]
pub struct CellRef<'a> {
    e: usize,
    len: u8,
    thick: &'a [f64],
    frac: &'a [f32],
}

impl Columns {
    pub fn new(n: usize, k: usize, e: usize) -> Self {
        assert!(
            (2..=u8::MAX as usize).contains(&k),
            "column layers must be 2..=255"
        );
        assert!(e > 0, "at least one end-member");
        Columns {
            k,
            e,
            len: vec![0; n],
            thick: vec![0.0; n * k],
            frac: vec![0.0; n * k * e],
            surface: 0.0,
        }
    }

    /// Keep a layer boundary at `depth` below the top that merges never
    /// cross (0 turns it off). Applies to changes from now on.
    pub fn set_surface(&mut self, depth: f64) {
        self.surface = depth.max(0.0);
    }

    pub fn surface(&self) -> f64 {
        self.surface
    }

    pub fn members(&self) -> usize {
        self.e
    }

    pub fn max_layers(&self) -> usize {
        self.k
    }

    pub fn get(&self, c: usize) -> CellRef<'_> {
        let (k, e) = (self.k, self.e);
        CellRef {
            e,
            len: self.len[c],
            thick: &self.thick[c * k..(c + 1) * k],
            frac: &self.frac[c * k * e..(c + 1) * k * e],
        }
    }

    pub fn cell(&mut self, c: usize) -> Cell<'_> {
        let (k, e) = (self.k, self.e);
        Cell {
            k,
            e,
            surface: self.surface,
            len: &mut self.len[c],
            thick: &mut self.thick[c * k..(c + 1) * k],
            frac: &mut self.frac[c * k * e..(c + 1) * k * e],
        }
    }

    /// Every cell, in order, for changing in parallel.
    pub fn par_cells(&mut self) -> impl IndexedParallelIterator<Item = Cell<'_>> {
        let (k, e, surface) = (self.k, self.e, self.surface);
        self.len
            .par_iter_mut()
            .zip(self.thick.par_chunks_mut(k))
            .zip(self.frac.par_chunks_mut(k * e))
            .map(move |((len, thick), frac)| Cell {
                k,
                e,
                surface,
                len,
                thick,
                frac,
            })
    }

    /// Runs of `chunk` cells, in order, for changing in parallel.
    pub fn par_chunks(&mut self, chunk: usize) -> impl IndexedParallelIterator<Item = Chunk<'_>> {
        let (k, e, surface) = (self.k, self.e, self.surface);
        let chunk = chunk.max(1);
        self.len
            .par_chunks_mut(chunk)
            .zip(self.thick.par_chunks_mut(chunk * k))
            .zip(self.frac.par_chunks_mut(chunk * k * e))
            .enumerate()
            .map(move |(i, ((len, thick), frac))| Chunk {
                lo: i * chunk,
                k,
                e,
                surface,
                len,
                thick,
                frac,
            })
    }

    pub fn cell_count(&self) -> usize {
        self.len.len()
    }
    pub fn layers(&self, c: usize) -> usize {
        self.len[c] as usize
    }
    pub fn layer_from_top(&self, c: usize, i: usize) -> (f64, &[f32]) {
        let r = self.get(c);
        let j = r.len as usize - 1 - i;
        (r.thick[j], &r.frac[j * r.e..(j + 1) * r.e])
    }
    pub fn total(&self, c: usize) -> f64 {
        self.get(c).total()
    }
    pub fn amount(&self, c: usize, m: usize) -> f64 {
        self.get(c).amount(m)
    }
    pub fn sample_top(&self, c: usize, depth: f64, out: &mut [f64]) -> f64 {
        self.get(c).sample_range(0.0, depth, out)
    }
    pub fn sample_range(&self, c: usize, z0: f64, z1: f64, out: &mut [f64]) -> f64 {
        self.get(c).sample_range(z0, z1, out)
    }
    pub fn set(&mut self, c: usize, layers: &[(f64, &[f64])]) {
        self.cell(c).set(layers)
    }
    pub fn push_top(&mut self, c: usize, t: f64, comp: &[f64]) {
        self.cell(c).push_top(t, comp)
    }
    pub fn push_bottom(&mut self, c: usize, t: f64, comp: &[f64]) {
        self.cell(c).push_bottom(t, comp)
    }
    pub fn remove_top(&mut self, c: usize, depth: f64, visit: impl FnMut(f64, f64, &[f32])) -> f64 {
        self.cell(c).remove_top(depth, visit)
    }
    pub fn remove_bottom(&mut self, c: usize, t: f64, removed: &mut [f64]) -> f64 {
        self.cell(c).remove_bottom(t, removed)
    }
    pub fn thin(&mut self, c: usize, factor: f64, removed: &mut [f64]) {
        self.cell(c).thin(factor, removed)
    }
    pub fn replace_top(&mut self, c: usize, depth: f64, comp: &[f64], removed: &mut [f64]) -> f64 {
        self.cell(c).replace_top(depth, comp, removed)
    }
}

/// A run of cells `lo..lo + len`, borrowed for changes.
pub struct Chunk<'a> {
    lo: usize,
    k: usize,
    e: usize,
    surface: f64,
    len: &'a mut [u8],
    thick: &'a mut [f64],
    frac: &'a mut [f32],
}

impl Chunk<'_> {
    /// The cells covered.
    pub fn range(&self) -> std::ops::Range<usize> {
        self.lo..self.lo + self.len.len()
    }

    /// Cell `c` (a global index inside [`Self::range`]).
    pub fn cell(&mut self, c: usize) -> Cell<'_> {
        let (k, e) = (self.k, self.e);
        let i = c - self.lo;
        Cell {
            k,
            e,
            surface: self.surface,
            len: &mut self.len[i],
            thick: &mut self.thick[i * k..(i + 1) * k],
            frac: &mut self.frac[i * k * e..(i + 1) * k * e],
        }
    }
}

impl CellRef<'_> {
    /// Total thickness of the stack.
    pub fn total(&self) -> f64 {
        self.thick[..self.len as usize].iter().sum()
    }

    /// Thickness of end-member `m` in the stack (volume per unit area).
    pub fn amount(&self, m: usize) -> f64 {
        (0..self.len as usize)
            .map(|j| self.thick[j] * self.frac[j * self.e + m] as f64)
            .sum()
    }

    /// Composition between depths `z0` and `z1` below the top, added into
    /// `out` weighted by thickness. Returns the thickness found.
    pub fn sample_range(&self, z0: f64, z1: f64, out: &mut [f64]) -> f64 {
        let e = self.e;
        let (mut top, mut found) = (0.0, 0.0);
        for j in (0..self.len as usize).rev() {
            if top >= z1 {
                break;
            }
            let bottom = top + self.thick[j];
            let take = bottom.min(z1) - top.max(z0);
            if take > 0.0 {
                for (o, f) in out.iter_mut().zip(&self.frac[j * e..(j + 1) * e]) {
                    *o += take * *f as f64;
                }
                found += take;
            }
            top = bottom;
        }
        found
    }
}

impl Cell<'_> {
    fn view(&self) -> CellRef<'_> {
        CellRef {
            e: self.e,
            len: *self.len,
            thick: self.thick,
            frac: self.frac,
        }
    }

    pub fn total(&self) -> f64 {
        self.view().total()
    }

    pub fn amount(&self, m: usize) -> f64 {
        self.view().amount(m)
    }

    pub fn sample_range(&self, z0: f64, z1: f64, out: &mut [f64]) -> f64 {
        self.view().sample_range(z0, z1, out)
    }

    /// Split the layer that straddles `depth` (below the top) in two, so
    /// that a later change above `depth` leaves the part below alone. May
    /// merge a pair to make room (see [`Columns`]); if that pair holds
    /// `depth`, the merged layer is split instead.
    pub fn split_at(&mut self, depth: f64) {
        let e = self.e;
        let locate = |thick: &[f64], len: usize| {
            let mut top = 0.0;
            for j in (0..len).rev() {
                let bottom = top + thick[j];
                if depth > top && depth < bottom {
                    return Some((j, depth - top));
                }
                top = bottom;
            }
            None
        };
        if locate(self.thick, *self.len as usize).is_none() {
            return;
        }
        self.make_room();
        let n = *self.len as usize;
        let Some((j, upper)) = locate(self.thick, n) else {
            return;
        };
        let t = self.thick[j];
        // Layer j becomes the lower part; a copy above it the upper part.
        self.thick.copy_within(j + 1..n, j + 2);
        self.frac.copy_within((j + 1) * e..n * e, (j + 2) * e);
        self.frac.copy_within(j * e..(j + 1) * e, (j + 1) * e);
        self.thick[j] = t - upper;
        self.thick[j + 1] = upper;
        *self.len += 1;
    }

    /// Overturn: in each depth interval `[edges[i], edges[i + 1]]` below
    /// the top, a share `g[i]` of the material is replaced by the same
    /// volume of composition `with` (fractions, normalised here). A layer
    /// is mixed by the share of it that the intervals it overlaps replace;
    /// thickness and every layer boundary stay where they are.
    pub fn exchange(&mut self, edges: &[f64], g: &[f64], with: &[f64]) {
        let e = self.e;
        debug_assert_eq!(edges.len(), g.len() + 1);
        let s: f64 = with.iter().map(|x| x.max(0.0)).sum();
        if s.is_nan() || s <= 0.0 {
            return;
        }
        let deepest = edges.last().copied().unwrap_or(0.0);
        let mut top = 0.0;
        for j in (0..*self.len as usize).rev() {
            if top >= deepest {
                break;
            }
            let t = self.thick[j];
            let bottom = top + t;
            let mut replaced = 0.0;
            for (i, &gi) in g.iter().enumerate() {
                let (a, b) = (edges[i].max(top), edges[i + 1].min(bottom));
                if b > a {
                    replaced += gi.clamp(0.0, 1.0) * (b - a);
                }
            }
            if replaced > 0.0 && t > 0.0 {
                let w = (replaced / t).min(1.0);
                let mut sum = 0.0f64;
                for (f, x) in self.frac[j * e..(j + 1) * e].iter_mut().zip(with) {
                    let v = *f as f64 + w * (x.max(0.0) / s - *f as f64);
                    *f = v as f32;
                    sum += v;
                }
                if sum > 0.0 {
                    for m in 0..e {
                        self.frac[j * e + m] = (self.frac[j * e + m] as f64 / sum) as f32;
                    }
                }
            }
            top = bottom;
        }
    }

    /// Replace the stack with `layers`, given top first.
    pub fn set(&mut self, layers: &[(f64, &[f64])]) {
        *self.len = 0;
        for (t, comp) in layers.iter().rev() {
            self.push_top(*t, comp);
        }
    }

    /// Composition of the top `depth` metres, added into `out` weighted by
    /// thickness. Returns the thickness found.
    pub fn sample_top(&self, depth: f64, out: &mut [f64]) -> f64 {
        self.view().sample_range(0.0, depth, out)
    }

    /// Replace the top `depth` metres (or the whole stack, if thinner) by
    /// one layer of composition `comp`; the volume taken out per end-member
    /// is added into `removed`. Returns the thickness replaced.
    pub fn replace_top(&mut self, depth: f64, comp: &[f64], removed: &mut [f64]) -> f64 {
        let got = self.dig(depth, |a, b, f| {
            for (r, &x) in removed.iter_mut().zip(f) {
                *r += (b - a) * x as f64;
            }
        });
        self.push_top(got, comp);
        got
    }

    /// Restore the surface layer: a boundary at its depth, and everything
    /// above it one well-mixed layer.
    fn keep_surface(&mut self) {
        if self.surface <= 0.0 {
            return;
        }
        self.split_at(self.surface);
        let n = *self.len as usize;
        let mut depth = 0.0;
        let mut first = n; // lowest layer index inside the surface layer
        while first > 0 && depth + self.thick[first - 1] <= self.surface * (1.0 + 1e-12) {
            depth += self.thick[first - 1];
            first -= 1;
        }
        if n - first < 2 {
            return;
        }
        let e = self.e;
        let total: f64 = self.thick[first..n].iter().sum();
        let mut sum = 0.0f64;
        for m in 0..e {
            let v: f64 = (first..n)
                .map(|j| self.thick[j] * self.frac[j * e + m] as f64)
                .sum::<f64>()
                / total.max(1e-300);
            self.frac[first * e + m] = v as f32;
            sum += v;
        }
        if sum > 0.0 {
            for m in 0..e {
                self.frac[first * e + m] = (self.frac[first * e + m] as f64 / sum) as f32;
            }
        }
        self.thick[first] = total;
        *self.len = (first + 1) as u8;
    }

    /// Put a layer of thickness `t` and composition `comp` on top.
    pub fn push_top(&mut self, t: f64, comp: &[f64]) {
        if t.is_nan() || t <= 0.0 {
            return;
        }
        self.make_room();
        let j = *self.len as usize;
        self.write(j, t, comp);
        *self.len += 1;
        self.merge_equal_top();
        self.keep_surface();
    }

    /// Put a layer under the stack (just above the substrate).
    pub fn push_bottom(&mut self, t: f64, comp: &[f64]) {
        if t.is_nan() || t <= 0.0 {
            return;
        }
        self.make_room();
        let (k, e) = (self.k, self.e);
        let n = *self.len as usize;
        debug_assert!(n < k);
        self.thick.copy_within(0..n, 1);
        self.frac.copy_within(0..n * e, e);
        self.write(0, t, comp);
        *self.len += 1;
        self.keep_surface();
    }

    /// Dig `depth` metres off the top. `visit(z_top, z_bottom, fractions)` is
    /// called for every piece removed, depths from the pre-dig surface.
    /// Returns the thickness removed from the stack (≤ `depth`); the rest of
    /// `depth`, if any, is substrate.
    pub fn remove_top(&mut self, depth: f64, visit: impl FnMut(f64, f64, &[f32])) -> f64 {
        let got = self.dig(depth, visit);
        self.keep_surface();
        got
    }

    fn dig(&mut self, depth: f64, mut visit: impl FnMut(f64, f64, &[f32])) -> f64 {
        let e = self.e;
        let mut z = 0.0;
        while z < depth && *self.len > 0 {
            let j = *self.len as usize - 1;
            let t = self.thick[j];
            let take = (depth - z).min(t);
            visit(z, z + take, &self.frac[j * e..(j + 1) * e]);
            z += take;
            if take >= t {
                *self.len -= 1;
            } else {
                self.thick[j] = t - take;
            }
        }
        z
    }

    /// Take `t` metres off the bottom of the stack, adding the volume per
    /// end-member (per unit area) into `removed`. Returns the thickness taken.
    pub fn remove_bottom(&mut self, t: f64, removed: &mut [f64]) -> f64 {
        let e = self.e;
        let mut got = 0.0;
        while got < t && *self.len > 0 {
            let th = self.thick[0];
            let take = (t - got).min(th);
            for (r, x) in removed.iter_mut().zip(&self.frac[..e]) {
                *r += take * *x as f64;
            }
            got += take;
            if take >= th {
                let n = *self.len as usize;
                self.thick.copy_within(1..n, 0);
                self.frac.copy_within(e..n * e, 0);
                *self.len -= 1;
            } else {
                self.thick[0] = th - take;
            }
        }
        got
    }

    /// Thin every layer by `factor` ∈ [0, 1] of its thickness; adds the
    /// removed volume per end-member (per unit area) into `removed`.
    pub fn thin(&mut self, factor: f64, removed: &mut [f64]) {
        let f = factor.clamp(0.0, 1.0);
        let e = self.e;
        for j in 0..*self.len as usize {
            let dt = self.thick[j] * f;
            for (r, x) in removed.iter_mut().zip(&self.frac[j * e..(j + 1) * e]) {
                *r += dt * *x as f64;
            }
            self.thick[j] -= dt;
        }
        if f >= 1.0 {
            *self.len = 0;
        }
    }

    fn write(&mut self, j: usize, t: f64, comp: &[f64]) {
        let e = self.e;
        debug_assert_eq!(comp.len(), e);
        let s: f64 = comp.iter().map(|x| x.max(0.0)).sum();
        self.thick[j] = t;
        for (f, x) in self.frac[j * e..(j + 1) * e].iter_mut().zip(comp) {
            *f = if s > 0.0 {
                (x.max(0.0) / s) as f32
            } else {
                0.0
            };
        }
    }

    /// The top two layers, if identical in composition, become one.
    fn merge_equal_top(&mut self) {
        let n = *self.len as usize;
        if n < 2 {
            return;
        }
        let e = self.e;
        let (lo, hi) = ((n - 2) * e, (n - 1) * e);
        if self.frac[lo..lo + e] == self.frac[hi..hi + e] {
            self.thick[n - 2] += self.thick[n - 1];
            *self.len -= 1;
        }
    }

    /// Ensure one free slot, merging the cheapest adjacent pair if full. A
    /// pair spanning the surface boundary is merged only if no other pair
    /// can be.
    fn make_room(&mut self) {
        let n = *self.len as usize;
        if n < self.k {
            return;
        }
        let e = self.e;
        // (crosses the surface boundary, cost, lower index): smallest wins,
        // ties to the lower pair.
        let mut best = (true, f64::INFINITY, 0);
        let mut top = 0.0; // depth of the upper layer's top
        for j in (0..n - 1).rev() {
            let (ta, tb) = (self.thick[j], self.thick[j + 1]);
            let crosses = self.surface > 0.0 && top < self.surface && top + tb + ta > self.surface;
            top += tb;
            let d2: f64 = (0..e)
                .map(|m| {
                    let d = self.frac[j * e + m] as f64 - self.frac[(j + 1) * e + m] as f64;
                    d * d
                })
                .sum();
            let cost = if ta + tb > 0.0 {
                ta * tb / (ta + tb) * d2
            } else {
                0.0
            };
            if (crosses, cost) <= (best.0, best.1) {
                best = (crosses, cost, j);
            }
        }
        let j = best.2;
        let (ta, tb) = (self.thick[j], self.thick[j + 1]);
        let t = ta + tb;
        let mut s = 0.0f64;
        for m in 0..e {
            let v = if t > 0.0 {
                (ta * self.frac[j * e + m] as f64 + tb * self.frac[(j + 1) * e + m] as f64) / t
            } else {
                self.frac[j * e + m] as f64
            };
            self.frac[j * e + m] = v as f32;
            s += v;
        }
        if s > 0.0 {
            for m in 0..e {
                self.frac[j * e + m] = (self.frac[j * e + m] as f64 / s) as f32;
            }
        }
        self.thick[j] = t;
        // Close the gap.
        self.thick.copy_within(j + 2..n, j + 1);
        self.frac.copy_within((j + 2) * e..n * e, (j + 1) * e);
        *self.len -= 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn totals(col: &Columns, c: usize) -> Vec<f64> {
        (0..col.members()).map(|m| col.amount(c, m)).collect()
    }

    #[test]
    fn layers_keep_volume_through_merges() {
        let mut col = Columns::new(1, 3, 3);
        col.set(0, &[(1000.0, &[1.0, 0.0, 0.0]), (2000.0, &[0.0, 1.0, 0.0])]);
        let mut want = vec![1000.0, 2000.0, 0.0];
        for i in 0..20 {
            let t = 10.0 + i as f64;
            let comp = [0.2, 0.3 * (i % 3) as f64, 0.5];
            let s: f64 = comp.iter().sum();
            col.push_top(0, t, &comp);
            for m in 0..3 {
                want[m] += t * comp[m] / s;
            }
            assert!(col.layers(0) <= 3);
        }
        let scale: f64 = want.iter().sum();
        for (a, b) in totals(&col, 0).iter().zip(&want) {
            // f32 fractions: ~1e-7 of the column per merge.
            assert!((a - b).abs() < 1e-5 * scale, "{a} vs {b}");
        }
        assert!((col.total(0) - scale).abs() < 1e-9);
    }

    #[test]
    fn digging_reports_depths_and_stops_at_the_substrate() {
        let mut col = Columns::new(1, 8, 2);
        col.set(0, &[(10.0, &[1.0, 0.0]), (30.0, &[0.0, 1.0])]);
        let mut pieces = Vec::new();
        let got = col.remove_top(0, 50.0, |a, b, f| pieces.push((a, b, f[0])));
        assert_eq!(got, 40.0);
        assert_eq!(pieces, vec![(0.0, 10.0, 1.0), (10.0, 40.0, 0.0)]);
        assert_eq!(col.layers(0), 0);
        col.set(0, &[(10.0, &[1.0, 0.0]), (30.0, &[0.0, 1.0])]);
        let got = col.remove_top(0, 15.0, |_, _, _| {});
        assert_eq!(got, 15.0);
        assert_eq!(col.layer_from_top(0, 0).0, 25.0);
        let mut s = [0.0, 0.0];
        assert_eq!(col.sample_top(0, 5.0, &mut s), 5.0);
        assert_eq!(s, [0.0, 5.0]);
    }

    #[test]
    fn merging_joins_the_most_alike_neighbours() {
        let mut col = Columns::new(1, 3, 2);
        // Bottom to top: A (1,0), B (0.9,0.1), C (0,1).
        col.set(
            0,
            &[(5.0, &[0.0, 1.0]), (5.0, &[0.9, 0.1]), (5.0, &[1.0, 0.0])],
        );
        col.push_top(0, 5.0, &[0.5, 0.5]);
        // A and B were the cheapest pair.
        assert_eq!(col.layers(0), 3);
        let (t, f) = col.layer_from_top(0, 2);
        assert_eq!(t, 10.0);
        assert!((f[0] - 0.95).abs() < 1e-6);
    }

    #[test]
    fn ranges_and_bottom_removal() {
        let mut col = Columns::new(1, 4, 2);
        col.set(0, &[(10.0, &[1.0, 0.0]), (30.0, &[0.0, 1.0])]);
        let mut s = [0.0, 0.0];
        assert_eq!(col.sample_range(0, 5.0, 25.0, &mut s), 20.0);
        assert_eq!(s, [5.0, 15.0]);
        let mut r = [0.0, 0.0];
        assert_eq!(col.remove_bottom(0, 35.0, &mut r), 35.0);
        assert_eq!(r, [5.0, 30.0]);
        assert_eq!((col.layers(0), col.total(0)), (1, 5.0));
    }

    #[test]
    fn thinning_and_bottom_layers() {
        let mut col = Columns::new(1, 4, 2);
        col.set(0, &[(10.0, &[1.0, 0.0]), (30.0, &[0.0, 1.0])]);
        let mut r = [0.0, 0.0];
        col.thin(0, 0.5, &mut r);
        assert_eq!(r, [5.0, 15.0]);
        assert_eq!(col.total(0), 20.0);
        col.push_bottom(0, 7.0, &[1.0, 1.0]);
        assert_eq!(col.layer_from_top(0, 2), (7.0, &[0.5f32, 0.5][..]));
        assert_eq!(col.total(0), 27.0);
    }

    #[test]
    fn splitting_and_overturn() {
        let mut col = Columns::new(1, 4, 2);
        col.set(0, &[(10.0, &[1.0, 0.0]), (30.0, &[0.0, 1.0])]);
        col.cell(0).split_at(25.0);
        assert_eq!(col.layers(0), 3);
        assert_eq!(col.layer_from_top(0, 1).0, 15.0);
        assert_eq!(col.layer_from_top(0, 2).0, 15.0);
        // Half of 0..10 m and all of 10..25 m replaced by member 0.
        let before = [col.amount(0, 0), col.amount(0, 1)];
        col.cell(0)
            .exchange(&[0.0, 10.0, 25.0], &[0.5, 1.0], &[2.0, 0.0]);
        assert_eq!(col.total(0), 40.0);
        assert_eq!(col.layer_from_top(0, 0).1, &[1.0f32, 0.0][..]);
        assert_eq!(col.layer_from_top(0, 1).1, &[1.0f32, 0.0][..]);
        assert_eq!(col.layer_from_top(0, 2).1, &[0.0f32, 1.0][..]);
        assert_eq!(col.amount(0, 0), before[0] + 15.0);
        // A split in a full stack merges another pair first.
        let mut col = Columns::new(1, 2, 2);
        col.set(0, &[(10.0, &[1.0, 0.0]), (30.0, &[0.0, 1.0])]);
        col.cell(0).split_at(5.0);
        assert_eq!(col.layers(0), 2);
        assert!((col.total(0) - 40.0).abs() < 1e-12);
    }

    #[test]
    fn the_surface_layer_stays_exact_under_thin_deposits() {
        let mut col = Columns::new(1, 4, 3);
        col.set_surface(1.0);
        col.set(0, &[(500.0, &[1.0, 0.0, 0.0]), (30e3, &[0.0, 1.0, 0.0])]);
        // Boundary kept at 1 m.
        assert_eq!(col.layer_from_top(0, 0).0, 1.0);
        let mut want_top = [1.0, 0.0, 0.0];
        for _ in 0..50 {
            col.push_top(0, 0.01, &[0.0, 0.0, 1.0]);
            // The top metre is one mixed layer: 1 cm of the deposit in, 1 cm
            // of the mixture buried.
            for (w, x) in want_top.iter_mut().zip([0.0, 0.0, 1.0]) {
                *w = 0.99 * *w + 0.01 * x;
            }
            let mut s = [0.0; 3];
            assert!((col.sample_top(0, 1.0, &mut s) - 1.0).abs() < 1e-9);
            for (a, b) in s.iter().zip(&want_top) {
                assert!((a - b).abs() < 1e-5, "{s:?} vs {want_top:?}");
            }
            assert!(col.layers(0) <= 4);
        }
        // Digging keeps it too.
        col.remove_top(0, 0.3, |_, _, _| {});
        assert!((col.layer_from_top(0, 0).0 - 1.0).abs() < 1e-12);
        let before: Vec<f64> = (0..3).map(|m| col.amount(0, m)).collect();
        let mut removed = [0.0; 3];
        col.replace_top(0, 1.0, &[0.0, 1.0, 0.0], &mut removed);
        for m in 0..3 {
            let after = col.amount(0, m) - if m == 1 { 1.0 } else { 0.0 };
            assert!((before[m] - removed[m] - after).abs() < 1e-6);
        }
    }

    #[test]
    fn chunks_reach_their_own_cells() {
        let mut col = Columns::new(5, 4, 2);
        col.par_chunks(2).for_each(|mut ch| {
            for c in ch.range() {
                ch.cell(c).push_top(c as f64 + 1.0, &[1.0, 0.0]);
            }
        });
        for c in 0..5 {
            assert_eq!(col.total(c), c as f64 + 1.0);
        }
    }

    #[test]
    fn parallel_cells_are_independent() {
        let mut col = Columns::new(3, 4, 2);
        for c in 0..3 {
            col.set(c, &[(c as f64 + 1.0, &[1.0, 0.0])]);
        }
        col.par_cells()
            .enumerate()
            .for_each(|(c, mut cell)| cell.push_top(10.0 * c as f64 + 1.0, &[0.0, 1.0]));
        for c in 0..3 {
            assert_eq!(col.total(c), c as f64 + 1.0 + 10.0 * c as f64 + 1.0);
            assert_eq!(col.amount(c, 1), 10.0 * c as f64 + 1.0);
        }
    }
}

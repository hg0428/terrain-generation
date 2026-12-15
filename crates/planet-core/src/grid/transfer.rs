//! Moving field values between grids of different resolution.
//!
//! These functions work on any pair of [`SphereGrid`]s; they do not rely on the
//! geodesic grid's index nesting.
//!
//! - [`parent_map`]: each fine cell's containing coarse cell (nearest centre).
//! - [`restrict_mean`]: coarse value = area-weighted mean of its fine children.
//!   Preserves local averages; the global integral is preserved only to the
//!   extent that children's areas add up to the parent's area.
//! - [`restrict_conservative`]: coarse value = (Σ child value·area) / parent area.
//!   Preserves the global integral **exactly** (up to rounding); local means can
//!   be biased where the two tessellations' areas differ.
//! - [`prolong_linear`]: fine value = piecewise-linear interpolation of the coarse field.
//! - [`CellMeans`]: target value = area mean over the target cell of the source field's
//!   piecewise-linear reconstruction, by quadrature ([`voronoi_quadrature`]); works in both
//!   directions, coarse to fine and fine to coarse.

use super::{CellId, SphereGrid};
use crate::math::NeumaierSum;
use rayon::prelude::*;

/// For every fine cell, the coarse cell whose centre is nearest.
pub fn parent_map(fine: &dyn SphereGrid, coarse: &dyn SphereGrid) -> Vec<CellId> {
    fine.positions()
        .par_iter()
        .map(|&p| coarse.locate(p))
        .collect()
}

fn accumulate(
    fine: &dyn SphereGrid,
    coarse_n: usize,
    parents: &[CellId],
    values: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(values.len(), fine.cell_count());
    assert_eq!(parents.len(), fine.cell_count());
    // Sequential, fixed-order compensated sums keep the result thread-count independent.
    let mut num = vec![NeumaierSum::new(); coarse_n];
    let mut den = vec![NeumaierSum::new(); coarse_n];
    for (i, &parent) in parents.iter().enumerate() {
        let a = fine.areas()[i];
        num[parent as usize].add(values[i] * a);
        den[parent as usize].add(a);
    }
    (
        num.iter().map(|s| s.value()).collect(),
        den.iter().map(|s| s.value()).collect(),
    )
}

/// Area-weighted mean of fine children for each coarse cell.
pub fn restrict_mean(
    fine: &dyn SphereGrid,
    coarse: &dyn SphereGrid,
    parents: &[CellId],
    values: &[f64],
) -> Vec<f64> {
    let (num, den) = accumulate(fine, coarse.cell_count(), parents, values);
    num.iter()
        .zip(&den)
        .enumerate()
        .map(|(c, (&n, &d))| {
            if d > 0.0 {
                n / d
            } else {
                // A coarse cell with no children (only possible when the fine grid is
                // coarser than the "coarse" one): fall back to interpolation.
                let s = fine.interpolation_stencil(coarse.positions()[c]);
                s.apply(values)
            }
        })
        .collect()
}

/// Integral-preserving restriction.
pub fn restrict_conservative(
    fine: &dyn SphereGrid,
    coarse: &dyn SphereGrid,
    parents: &[CellId],
    values: &[f64],
) -> Vec<f64> {
    let (num, _) = accumulate(fine, coarse.cell_count(), parents, values);
    num.iter()
        .zip(coarse.areas())
        .map(|(&n, &a)| n / a)
        .collect()
}

/// Piecewise-linear interpolation of a coarse field onto fine cell centres.
pub fn prolong_linear(coarse: &dyn SphereGrid, fine: &dyn SphereGrid, values: &[f64]) -> Vec<f64> {
    assert_eq!(values.len(), coarse.cell_count());
    fine.positions()
        .par_iter()
        .map(|&p| coarse.interpolation_stencil(p).apply(values))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::GeodesicGrid;
    use crate::math::stable_sum;

    fn integral(g: &dyn SphereGrid, v: &[f64]) -> f64 {
        stable_sum(v.iter().zip(g.areas()).map(|(x, a)| x * a))
    }

    #[test]
    fn conservative_restriction_preserves_integral() {
        let fine = GeodesicGrid::new(5).unwrap();
        let coarse = GeodesicGrid::new(3).unwrap();
        let v: Vec<f64> = fine
            .positions()
            .iter()
            .map(|p| 3.0 + p.x * p.y - 2.0 * p.z)
            .collect();
        let parents = parent_map(&fine, &coarse);
        let r = restrict_conservative(&fine, &coarse, &parents, &v);
        let (a, b) = (integral(&fine, &v), integral(&coarse, &r));
        assert!(((a - b) / a).abs() < 1e-13, "{a} vs {b}");
    }

    #[test]
    fn mean_restriction_preserves_constants() {
        let fine = GeodesicGrid::new(4).unwrap();
        let coarse = GeodesicGrid::new(2).unwrap();
        let v = vec![7.25; fine.cell_count()];
        let parents = parent_map(&fine, &coarse);
        for x in restrict_mean(&fine, &coarse, &parents, &v) {
            assert!((x - 7.25).abs() < 1e-12);
        }
    }

    #[test]
    fn prolongation_reproduces_linear_functions_on_nested_points() {
        // At nested points (shared centres) prolongation is exact.
        let coarse = GeodesicGrid::new(3).unwrap();
        let fine = GeodesicGrid::new(4).unwrap();
        let v: Vec<f64> = coarse.positions().iter().map(|p| p.x - p.z).collect();
        let f = prolong_linear(&coarse, &fine, &v);
        for i in 0..coarse.cell_count() {
            assert!((f[i] - v[i]).abs() < 1e-12);
        }
    }
}

/// Quadrature over one cell's Voronoi polygon: a fan of triangles from the centre to
/// consecutive Voronoi vertices (circumcentres of the Delaunay triangles around the cell),
/// each split into m² sub-triangles that are projected to the sphere, evaluated at their
/// centroids and weighted by their area. Calls `f(point, weight)` in a fixed order; the
/// weights sum to the cell's area up to the projection error, which falls as m grows.
pub fn voronoi_quadrature(
    grid: &dyn SphereGrid,
    cell: CellId,
    m: usize,
    mut f: impl FnMut(crate::math::Vec3, f64),
) {
    let pos = grid.positions();
    let c = pos[cell as usize];
    let nb = grid.neighbors(cell);
    let k = nb.len();
    let vert = |a: usize| {
        let (p, q) = (pos[nb[a] as usize], pos[nb[(a + 1) % k] as usize]);
        let v = (p - c).cross(q - c);
        let v = if v.dot(c) < 0.0 { -v } else { v };
        v.normalize()
    };
    let mf = m as f64;
    for a in 0..k {
        let (v0, v1) = (vert((a + k - 1) % k), vert(a));
        let at = |i: f64, j: f64| c * (1.0 - (i + j) / mf) + v0 * (i / mf) + v1 * (j / mf);
        for i in 0..m {
            for j in 0..m - i {
                let (fi, fj) = (i as f64, j as f64);
                let tris: [[(f64, f64); 3]; 2] = [
                    [(fi, fj), (fi + 1.0, fj), (fi, fj + 1.0)],
                    [(fi + 1.0, fj), (fi + 1.0, fj + 1.0), (fi, fj + 1.0)],
                ];
                let count = if i + j + 1 < m { 2 } else { 1 };
                for t in tris.iter().take(count) {
                    let p = [
                        at(t[0].0, t[0].1).normalize(),
                        at(t[1].0, t[1].1).normalize(),
                        at(t[2].0, t[2].1).normalize(),
                    ];
                    let area = 0.5 * (p[1] - p[0]).cross(p[2] - p[0]).length();
                    f((p[0] + p[1] + p[2]).normalize(), area);
                }
            }
        }
    }
}

/// Area means over the cells of a `target` grid of fields that live on a `source` grid.
///
/// - Continuous fields ([`mean`](Self::mean)): the mean over each target cell of the
///   source field's piecewise-linear reconstruction. Every target level then holds cell
///   means of one and the same function, so records at different levels agree when
///   compared as means.
/// - Categorical fields ([`mode`](Self::mode)): the value covering the largest share of
///   the target cell, where each point takes the value of the source cell containing it
///   (the source's Voronoi partition); ties go to the lowest value.
///
/// Quadrature: each target cell's Voronoi fan triangles are split so that sub-triangles
/// are at most half the source spacing across (`subdivision` =
/// ⌈2 · target spacing / source spacing⌉, at least 1).
#[derive(Debug, Clone)]
pub struct CellMeans {
    offsets: Vec<u32>,
    linear: Vec<(CellId, f64)>,
    nearest_offsets: Vec<u32>,
    nearest: Vec<(CellId, f64)>,
    target_n: usize,
    source_n: usize,
    pub subdivision: usize,
}

fn mean_spacing(g: &dyn SphereGrid) -> f64 {
    let d = g.center_distances();
    d.iter().sum::<f64>() / d.len() as f64
}

fn merge(list: &mut Vec<(CellId, f64)>) {
    list.sort_by_key(|e| e.0);
    let mut out: Vec<(CellId, f64)> = Vec::with_capacity(list.len());
    for &(c, w) in list.iter() {
        match out.last_mut() {
            Some(last) if last.0 == c => last.1 += w,
            _ => out.push((c, w)),
        }
    }
    let total: f64 = out.iter().map(|e| e.1).sum();
    for e in &mut out {
        e.1 /= total;
    }
    *list = out;
}

impl CellMeans {
    pub fn new(source: &dyn SphereGrid, target: &dyn SphereGrid) -> Self {
        let m = ((2.0 * mean_spacing(target) / mean_spacing(source)).ceil() as usize).max(1);
        let rows: Vec<(Vec<(CellId, f64)>, Vec<(CellId, f64)>)> = (0..target.cell_count())
            .into_par_iter()
            .map(|t| {
                let mut lin = Vec::new();
                let mut near = Vec::new();
                let mut hint = source.locate(target.positions()[t]);
                voronoi_quadrature(target, t as CellId, m, |x, w| {
                    let st = source.interpolation_stencil(x);
                    for k in 0..3 {
                        if st.weights[k] != 0.0 {
                            lin.push((st.cells[k], st.weights[k] * w));
                        }
                    }
                    hint = source.locate_from(x, hint);
                    near.push((hint, w));
                });
                merge(&mut lin);
                merge(&mut near);
                (lin, near)
            })
            .collect();
        let mut offsets = vec![0u32];
        let mut nearest_offsets = vec![0u32];
        let (mut linear, mut nearest) = (Vec::new(), Vec::new());
        for (l, n) in rows {
            linear.extend(l);
            nearest.extend(n);
            offsets.push(linear.len() as u32);
            nearest_offsets.push(nearest.len() as u32);
        }
        Self {
            offsets,
            linear,
            nearest_offsets,
            nearest,
            target_n: target.cell_count(),
            source_n: source.cell_count(),
            subdivision: m,
        }
    }

    fn row(&self, t: usize) -> &[(CellId, f64)] {
        &self.linear[self.offsets[t] as usize..self.offsets[t + 1] as usize]
    }

    fn nearest_row(&self, t: usize) -> &[(CellId, f64)] {
        &self.nearest[self.nearest_offsets[t] as usize..self.nearest_offsets[t + 1] as usize]
    }

    pub fn mean(&self, v: &[f64]) -> Vec<f64> {
        assert_eq!(v.len(), self.source_n);
        (0..self.target_n)
            .map(|t| self.row(t).iter().map(|&(c, w)| w * v[c as usize]).sum())
            .collect()
    }

    pub fn mean_vec3(&self, v: &[crate::math::Vec3]) -> Vec<crate::math::Vec3> {
        assert_eq!(v.len(), self.source_n);
        (0..self.target_n)
            .map(|t| {
                self.row(t)
                    .iter()
                    .fold(crate::math::Vec3::ZERO, |a, &(c, w)| a + v[c as usize] * w)
            })
            .collect()
    }

    /// Share of each target cell covered by source cells where `v` holds.
    pub fn fraction(&self, v: &[bool]) -> Vec<f64> {
        assert_eq!(v.len(), self.source_n);
        (0..self.target_n)
            .map(|t| {
                self.nearest_row(t)
                    .iter()
                    .filter(|e| v[e.0 as usize])
                    .map(|e| e.1)
                    .sum()
            })
            .collect()
    }

    pub fn mode(&self, v: &[u32]) -> Vec<u32> {
        assert_eq!(v.len(), self.source_n);
        (0..self.target_n)
            .map(|t| {
                let mut acc: Vec<(u32, f64)> = Vec::new();
                for &(c, w) in self.nearest_row(t) {
                    let val = v[c as usize];
                    match acc.iter_mut().find(|e| e.0 == val) {
                        Some(e) => e.1 += w,
                        None => acc.push((val, w)),
                    }
                }
                acc.iter()
                    .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
                    .map(|e| e.0)
                    .expect("every target cell has quadrature points")
            })
            .collect()
    }
}

#[cfg(test)]
mod cell_means_tests {
    use super::*;
    use crate::grid::GeodesicGrid;
    use crate::math::{Vec3, stable_sum};

    /// Exact mean of `f` over each cell of `g`, by fine quadrature of `f` itself.
    fn exact_means(g: &dyn SphereGrid, f: impl Fn(Vec3) -> f64) -> Vec<f64> {
        (0..g.cell_count())
            .map(|c| {
                let (mut s, mut w) = (0.0, 0.0);
                voronoi_quadrature(g, c as CellId, 16, |x, a| {
                    s += a * f(x);
                    w += a;
                });
                s / w
            })
            .collect()
    }

    fn smooth(x: Vec3) -> f64 {
        1000.0 * x.x + 300.0 * x.y * x.z
    }

    #[test]
    fn constants_are_exact_in_both_directions() {
        let (a, b) = (GeodesicGrid::new(3).unwrap(), GeodesicGrid::new(5).unwrap());
        for (s, t) in [(&a, &b), (&b, &a)] {
            let m = CellMeans::new(s, t).mean(&vec![7.25; s.cell_count()]);
            assert!(m.iter().all(|v| (v - 7.25).abs() < 1e-12));
        }
    }

    #[test]
    fn means_approach_the_exact_cell_means_as_the_source_refines() {
        // Source values are the exact cell means of a smooth function; the target means
        // of their piecewise-linear reconstruction differ from the target's exact means
        // by the reconstruction error, which falls with the source spacing.
        let target = GeodesicGrid::new(3).unwrap();
        let exact = exact_means(&target, smooth);
        let mut last = f64::INFINITY;
        for level in [4, 5, 6] {
            let s = GeodesicGrid::new(level).unwrap();
            let m = CellMeans::new(&s, &target).mean(&exact_means(&s, smooth));
            let err = m
                .iter()
                .zip(&exact)
                .fold(0.0f64, |a, (x, y)| a.max((x - y).abs()));
            assert!(err < 0.5 * last, "level {level}: {err} after {last}");
            last = err;
        }
        // Coarse to fine: within the coarse grid's own reconstruction error.
        let fine = GeodesicGrid::new(5).unwrap();
        let m = CellMeans::new(&target, &fine).mean(&exact);
        let ex = exact_means(&fine, smooth);
        let err = m
            .iter()
            .zip(&ex)
            .fold(0.0f64, |a, (x, y)| a.max((x - y).abs()));
        assert!(err < 0.02 * 1300.0, "coarse to fine {err}");
    }

    #[test]
    fn global_integral_is_kept_to_the_reconstruction_error() {
        let (s, t) = (GeodesicGrid::new(5).unwrap(), GeodesicGrid::new(3).unwrap());
        let v = exact_means(&s, smooth);
        let m = CellMeans::new(&s, &t).mean(&v);
        let i =
            |g: &dyn SphereGrid, v: &[f64]| stable_sum(v.iter().zip(g.areas()).map(|(x, a)| x * a));
        // The function's mean is 0; both integrals are its integral up to O(h²).
        assert!(i(&s, &v).abs() < 1e-6 * 1300.0 * 4.0 * crate::math::PI);
        assert!(i(&t, &m).abs() < 1e-3 * 1300.0 * 4.0 * crate::math::PI);
    }

    #[test]
    fn fraction_and_mode_follow_the_source_partition() {
        let (s, t) = (GeodesicGrid::new(6).unwrap(), GeodesicGrid::new(3).unwrap());
        let north: Vec<bool> = s.positions().iter().map(|p| p.z > 0.0).collect();
        let cat: Vec<u32> = north.iter().map(|&n| n as u32).collect();
        let cm = CellMeans::new(&s, &t);
        let f = cm.fraction(&north);
        let mode = cm.mode(&cat);
        let spacing = mean_spacing(&t);
        for c in 0..t.cell_count() {
            assert!((0.0..=1.0 + 1e-12).contains(&f[c]));
            let z = t.positions()[c].z;
            if z.asin().abs() > 2.0 * spacing {
                // Weights are normalised per cell, so 1 holds to rounding.
                assert!(
                    (f[c] - f[c].round()).abs() < 1e-12,
                    "cell {c} far from the boundary: {}",
                    f[c]
                );
            }
            if (f[c] - 0.5).abs() > 1e-9 {
                assert_eq!(mode[c], (f[c] > 0.5) as u32, "cell {c}");
            }
        }
        // The area of the northern hemisphere is kept to the boundary's discretisation.
        let a = stable_sum(f.iter().zip(t.areas()).map(|(x, a)| x * a));
        assert!((a / (2.0 * crate::math::PI) - 1.0).abs() < 0.01, "{a}");
    }

    #[test]
    fn identical_across_thread_counts() {
        let (s, t) = (GeodesicGrid::new(5).unwrap(), GeodesicGrid::new(4).unwrap());
        let v = exact_means(&s, smooth);
        let run = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| CellMeans::new(&s, &t).mean(&v))
        };
        let (a, b) = (run(1), run(4));
        assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()));
    }
}

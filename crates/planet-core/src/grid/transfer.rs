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

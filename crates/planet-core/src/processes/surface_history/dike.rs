//! Where magma batches reach the surface when they rise in dikes.
//!
//! A mare-type eruption is fed by a dike: a blade-shaped crack tens of km
//! across that carries one batch of magma (10²–10³ km³) from a source region
//! to the surface (Wilson & Head 2017, Icarus 283; Head et al. 2023, New Views
//! of the Moon 2). Its horizontal extent, 60–100 km on the Moon, is far larger
//! than a small crater, so whether a dike can erupt depends on the load
//! averaged over that extent, not on one cell's column. And once it can, it
//! breaches the surface where the ground along it is lowest.
//!
//! [`Smoother`] gives the top-hat average of a field over a disc of a given
//! radius, computed on a coarser geodesic grid when the radius is many cells
//! wide (as [`crate::processes::flexure::PlateFlexure`] does for loads).

use crate::grid::ops::Footprint;
use crate::grid::{CellId, GeodesicGrid, InterpStencil, SphereGrid, transfer};
use crate::math::stable_sum;
use rayon::prelude::*;

/// Disc averages of fields on one fine grid, reusable across fields.
pub struct Smoother {
    /// The grid the averages are taken on (None: the fine grid), each fine
    /// cell's parent on it and each fine cell's interpolation stencil.
    coarse: Option<(GeodesicGrid, Vec<CellId>, Vec<InterpStencil>)>,
    /// For every cell of the working grid, its neighbourhood within the
    /// radius and the area weights (normalised).
    discs: Vec<Vec<(CellId, f64)>>,
}

impl Smoother {
    /// Prepare disc averages of `radius_m` on `fine` (a sphere of radius
    /// `sphere_radius_m`). The working grid is the coarsest geodesic level
    /// whose mean spacing is ≤ radius / 2, or the fine grid if that is finer.
    pub fn new(fine: &dyn SphereGrid, sphere_radius_m: f64, radius_m: f64) -> Self {
        let spacing = |l: u32| {
            sphere_radius_m * (4.0 * crate::math::PI / (10.0 * 4f64.powi(l as i32) + 2.0)).sqrt()
        };
        let n = fine.cell_count();
        let fine_level = (0..=14u32).find(|&l| 10 * 4usize.pow(l) + 2 == n);
        let target = (0..=14u32)
            .find(|&l| spacing(l) <= radius_m / 2.0)
            .unwrap_or(14);
        let coarse = match fine_level {
            Some(f) if target < f => {
                let g = GeodesicGrid::new(target).expect("coarse grid level is valid");
                let parents = transfer::parent_map(fine, &g);
                let stencils = fine
                    .positions()
                    .par_iter()
                    .map(|&p| g.interpolation_stencil(p))
                    .collect();
                Some((g, parents, stencils))
            }
            _ => None,
        };
        let work: &dyn SphereGrid = match &coarse {
            Some((g, _, _)) => g,
            None => fine,
        };
        let angle = radius_m / sphere_radius_m;
        let areas = work.areas();
        let mut footprint = Footprint::new(work.cell_count());
        let discs = work
            .positions()
            .iter()
            .map(|&p| {
                let cells = footprint.cells_within(work, p, angle);
                let total = stable_sum(cells.iter().map(|&c| areas[c as usize]));
                cells
                    .iter()
                    .map(|&c| (c, areas[c as usize] / total))
                    .collect()
            })
            .collect();
        Smoother { coarse, discs }
    }

    /// The disc average of `values` at every fine cell.
    pub fn smooth(&self, fine: &dyn SphereGrid, values: &[f64]) -> Vec<f64> {
        assert_eq!(values.len(), fine.cell_count());
        let on_work = match &self.coarse {
            Some((g, parents, _)) => transfer::restrict_mean(fine, g, parents, values),
            None => values.to_vec(),
        };
        let averaged: Vec<f64> = self
            .discs
            .par_iter()
            .map(|d| stable_sum(d.iter().map(|&(c, w)| w * on_work[c as usize])))
            .collect();
        match &self.coarse {
            Some((_, _, stencils)) => stencils.par_iter().map(|s| s.apply(&averaged)).collect(),
            None => averaged,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::Vec3;

    #[test]
    fn smoothing_keeps_constants_and_linear_fields_and_removes_small_features() {
        let g = GeodesicGrid::new(7).unwrap();
        let r = 1.7e6;
        let s = Smoother::new(&g, r, 80.0e3);
        assert!(s.coarse.is_some());
        let n = g.cell_count();
        let flat = s.smooth(&g, &vec![3.0; n]);
        assert!(flat.iter().all(|v| (v - 3.0).abs() < 1e-9));
        // A long-wavelength field (degree 1) is nearly unchanged.
        let pos = g.positions();
        let tilt: Vec<f64> = pos.iter().map(|p| 1000.0 * p.x).collect();
        let st = s.smooth(&g, &tilt);
        let worst = (0..n).map(|c| (st[c] - tilt[c]).abs()).fold(0.0, f64::max);
        assert!(worst < 15.0, "{worst}");
        // A 20 km hole (much smaller than the 40 km disc) is mostly averaged away.
        let centre = Vec3::new(0.0, 1.0, 0.0);
        let hole: Vec<f64> = pos
            .iter()
            .map(|p| {
                if p.angle_to(centre) * r < 10.0e3 {
                    -2000.0
                } else {
                    0.0
                }
            })
            .collect();
        let sh = s.smooth(&g, &hole);
        let c = g.locate(centre) as usize;
        assert!(sh[c] > -2000.0 * 0.25, "{}", sh[c]);
        // And the total is roughly kept.
        let areas = g.areas();
        let before = stable_sum((0..n).map(|i| hole[i] * areas[i]));
        let after = stable_sum((0..n).map(|i| sh[i] * areas[i]));
        assert!(
            (after - before).abs() < 0.2 * before.abs(),
            "{before} {after}"
        );
    }
}

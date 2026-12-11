//! Thin elastic plate flexure on the sphere, for loads applied during a run
//! (lava, basin fill).
//!
//! A plate of flexural rigidity D = E·Te³ / (12(1 − ν²)) over an inviscid
//! substrate of density Δρ deflects under a point load P by
//! w(r) = −P·α² / (2π·D) · kei(r / α), with α = (D / (Δρ·g))^¼ (Hetényi 1946;
//! Brotchie & Silvester 1969; Watts 2001, *Isostasy and Flexure of the
//! Lithosphere*, §3). w is positive downward. Near the load it subsides; at
//! r ≈ 3.9α to 7α the plate bulges up slightly (kei > 0). Integrated over the
//! plane, the deflection holds P / (Δρ·g): a load fully compensated far away.
//!
//! **Approximations.**
//! - The plate is flat: r is the great-circle distance. This holds while
//!   α ≪ the body radius. On a small body with a thick plate (the Moon late in
//!   its history), membrane stresses of the curved shell, which stiffen it,
//!   are missing.
//! - The kernel is cut at r = 8α (|kei(8)| < 4·10⁻⁴ of kei(0)) and each point
//!   load's discrete deflection is rescaled to hold exactly P / (Δρ·g), so a
//!   load is compensated exactly whatever the resolution.
//! - Loads are summed on a coarse geodesic grid whose spacing is at most
//!   α / 2, then interpolated linearly back. Deflection varies on scale α,
//!   so this loses little; loads narrower than the coarse spacing are spread
//!   over it.

use crate::grid::ops::Footprint;
use crate::grid::{CellId, GeodesicGrid, InterpStencil, SphereGrid, transfer};
use crate::math::{NeumaierSum, kei};
use rayon::prelude::*;

/// Kernel cut-off in flexural parameters.
pub const KERNEL_REACH: f64 = 8.0;
/// Lookup-table samples per unit of r / α.
const TABLE_PER_UNIT: f64 = 512.0;

/// Flexural rigidity (N·m) of an elastic plate.
pub fn rigidity(youngs_modulus_pa: f64, poisson_ratio: f64, te_m: f64) -> f64 {
    youngs_modulus_pa * te_m * te_m * te_m / (12.0 * (1.0 - poisson_ratio * poisson_ratio))
}

/// Flexural parameter α = (D / (Δρ·g))^¼ (m) of the point-load solution.
/// (The line-load parameter of the isostasy stage is (4D / (Δρ·g))^¼.)
pub fn point_load_parameter(rigidity: f64, delta_rho_g: f64) -> f64 {
    crate::math::det::pow(rigidity / delta_rho_g, 0.25)
}

/// Thin-plate flexure for one fine grid, reusable across loads.
pub struct PlateFlexure {
    /// The coarse grid loads are summed on (None: the fine grid itself),
    /// each fine cell's parent, and each fine cell's interpolation stencil
    /// on the coarse grid (built once: they cost more than the flexure).
    coarse: Option<(GeodesicGrid, Vec<CellId>, Vec<InterpStencil>)>,
    radius_m: f64,
}

impl PlateFlexure {
    /// Prepare flexure on `fine` for flexural parameters of at least
    /// `min_alpha_m`. The coarse grid is the coarsest geodesic level whose
    /// mean spacing is ≤ min_alpha_m / 2, or the fine grid if that is finer.
    pub fn new(fine: &dyn SphereGrid, radius_m: f64, min_alpha_m: f64) -> Self {
        let spacing =
            |l: u32| radius_m * (4.0 * crate::math::PI / (10.0 * 4f64.powi(l as i32) + 2.0)).sqrt();
        let n = fine.cell_count();
        let fine_level = (0..=14u32).find(|&l| 10 * 4usize.pow(l) + 2 == n);
        let target = (0..=14u32)
            .find(|&l| spacing(l) <= min_alpha_m / 2.0)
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
        PlateFlexure { coarse, radius_m }
    }

    /// Level of the grid loads are summed on, if coarser than the fine grid.
    pub fn coarse_level(&self) -> Option<u32> {
        self.coarse.as_ref().map(|(g, _, _)| g.level())
    }

    /// Downward deflection (m) on `fine` under a surface load `load_pa`
    /// (N/m², positive down) for a plate of `rigidity` over a substrate with
    /// `delta_rho_g` = Δρ·g (N/m³). Loads may be negative (unloading).
    pub fn deflection(
        &self,
        fine: &dyn SphereGrid,
        load_pa: &[f64],
        rigidity: f64,
        delta_rho_g: f64,
    ) -> Vec<f64> {
        assert_eq!(load_pa.len(), fine.cell_count());
        assert!(
            rigidity >= 0.0 && delta_rho_g > 0.0,
            "rigidity must be ≥ 0 and Δρ·g > 0"
        );
        if rigidity == 0.0 {
            // No plate: local (Airy) compensation, on the fine grid.
            return load_pa.iter().map(|p| p / delta_rho_g).collect();
        }
        let r2 = self.radius_m * self.radius_m;
        // Point loads (N) per cell of the working grid.
        let (grid, forces): (&dyn SphereGrid, Vec<f64>) = match &self.coarse {
            Some((g, parents, _)) => {
                let mean = transfer::restrict_conservative(fine, g, parents, load_pa);
                (
                    g,
                    mean.iter()
                        .zip(g.areas())
                        .map(|(p, a)| p * a * r2)
                        .collect(),
                )
            }
            None => (
                fine,
                load_pa
                    .iter()
                    .zip(fine.areas())
                    .map(|(p, a)| p * a * r2)
                    .collect(),
            ),
        };
        let w: Vec<f64> = {
            let alpha = point_load_parameter(rigidity, delta_rho_g);
            let reach = (KERNEL_REACH * alpha / self.radius_m).min(crate::math::PI);
            // −kei against chord length on the unit sphere, so a pair costs a
            // subtraction, a dot product and a square root.
            let chord_max = 2.0 * crate::math::det::sin(0.5 * reach);
            let samples = (KERNEL_REACH * TABLE_PER_UNIT) as usize + 2;
            let step = chord_max / (samples - 2) as f64;
            let table: Vec<f64> = (0..samples)
                .map(|i| {
                    let chord = (i as f64 * step).min(2.0);
                    let arc = 2.0 * crate::math::det::asin(0.5 * chord) * self.radius_m;
                    -kei((arc / alpha).min(KERNEL_REACH))
                })
                .collect();
            let kernel_at = |chord: f64| {
                let u = chord / step;
                let i = u as usize;
                if i + 1 >= samples {
                    return 0.0;
                }
                let f = u - i as f64;
                table[i] * (1.0 - f) + table[i + 1] * f
            };
            let pos = grid.positions();
            let areas = grid.areas();
            let mut sums = vec![NeumaierSum::new(); grid.cell_count()];
            let mut fp = Footprint::new(grid.cell_count());
            let mut kernel: Vec<(usize, f64)> = Vec::new();
            for (c, &f) in forces.iter().enumerate() {
                if f == 0.0 {
                    continue;
                }
                kernel.clear();
                let mut held = NeumaierSum::new();
                for &t in fp.cells_within(grid, pos[c], reach) {
                    let t = t as usize;
                    let k = kernel_at((pos[t] - pos[c]).length());
                    kernel.push((t, k));
                    held.add(k * areas[t] * r2);
                }
                // Rescale so the deflection holds exactly f / (Δρ·g).
                let scale = f / delta_rho_g / held.value();
                for &(t, k) in &kernel {
                    sums[t].add(k * scale);
                }
            }
            sums.iter().map(|s| s.value()).collect()
        };
        match &self.coarse {
            Some((_, _, stencils)) => stencils.par_iter().map(|s| s.apply(&w)).collect(),
            None => w,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{Vec3, stable_sum};

    fn integral(g: &dyn SphereGrid, v: &[f64], r: f64) -> f64 {
        stable_sum(v.iter().zip(g.areas()).map(|(x, a)| x * a * r * r))
    }

    #[test]
    fn a_disc_load_is_compensated_and_deflects_like_the_analytic_plate() {
        let fine = GeodesicGrid::new(7).unwrap();
        let r = 1.7374e6;
        let (rho, g) = (3300.0, 1.62);
        let d = rigidity(1.0e11, 0.25, 60.0e3);
        let alpha = point_load_parameter(d, rho * g);
        let flex = PlateFlexure::new(&fine, r, alpha);
        assert!(
            flex.coarse_level().is_some(),
            "the test should exercise the coarse grid"
        );
        // A 1 km thick basalt disc 300 km across.
        let centre = Vec3::new(1.0, 0.0, 0.0);
        let load: Vec<f64> = fine
            .positions()
            .iter()
            .map(|p| {
                if p.angle_to(centre) * r < 150.0e3 {
                    3000.0 * g * 1000.0
                } else {
                    0.0
                }
            })
            .collect();
        let w = flex.deflection(&fine, &load, d, rho * g);
        // Compensation: ∫w = ∫load / (Δρ·g), to the interpolation error.
        let (wv, lv) = (
            integral(&fine, &w, r),
            integral(&fine, &load, r) / (rho * g),
        );
        assert!(
            ((wv - lv) / lv).abs() < 0.02,
            "held {wv:.4e} vs load {lv:.4e}"
        );
        // Centre deflection of a uniform disc of radius a (Brotchie &
        // Silvester 1969): w₀ = (q/Δρg)·[1 + (a/α)·ker′(a/α)]. With a/α
        // computed here, compare with a direct sum of point loads.
        let a = 150.0e3;
        let q = 3000.0 * g * 1000.0;
        let (mut direct, n) = (0.0, 2000);
        for i in 0..n {
            let s = (i as f64 + 0.5) * a / n as f64;
            direct += -q * alpha * alpha / (2.0 * crate::math::PI * d)
                * kei(s / alpha)
                * 2.0
                * crate::math::PI
                * s
                * (a / n as f64);
        }
        let c = fine.locate(centre) as usize;
        assert!(
            (w[c] - direct).abs() < 0.05 * direct,
            "centre {:.1} m vs {:.1} m",
            w[c],
            direct
        );
        // A plate holds part of it up: less than the Airy value, more than zero.
        let airy = q / (rho * g);
        assert!(w[c] < airy && w[c] > 0.2 * airy, "{} vs Airy {airy}", w[c]);
        // The flexural bulge: ~5α out the plate rises slightly.
        let bulge = fine.locate(Vec3::new(
            crate::math::det::cos((a + 5.0 * alpha) / r),
            crate::math::det::sin((a + 5.0 * alpha) / r),
            0.0,
        )) as usize;
        assert!(w[bulge] < 0.0, "no bulge: {}", w[bulge]);
    }

    #[test]
    fn no_plate_is_airy() {
        let fine = GeodesicGrid::new(4).unwrap();
        let flex = PlateFlexure::new(&fine, 1.0e6, 1.0e5);
        let load: Vec<f64> = (0..fine.cell_count())
            .map(|c| (c % 7) as f64 * 1.0e6)
            .collect();
        let w = flex.deflection(&fine, &load, 0.0, 3300.0 * 1.62);
        for (wi, l) in w.iter().zip(&load) {
            assert!((wi - l / (3300.0 * 1.62)).abs() < 1e-9 * (1.0 + l.abs()));
        }
    }
}

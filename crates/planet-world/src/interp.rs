//! Reading record cells as a smooth field (schema §2, design §5.3).
//!
//! **Interpolant.** A partition of unity over cell centres with a compactly supported Wendland
//! C2 kernel: `f(p) = Σ wⱼ(p) Lⱼ(p) / Σ wⱼ(p)`, with wⱼ a function of the chord distance from `p`
//! to centre j and a support radius of a chosen factor (default [`SUPPORT_FACTOR`]) × the mean
//! centre spacing. The result is
//! C2 on the sphere wherever the denominator is positive, which the support radius guarantees
//! (the nearest centre is always well inside it). Sums run in ascending cell order, so the
//! value does not depend on how the neighbourhood was found.
//!
//! Each cell carries a least-squares gradient, and the kernel blends the cells' linear pieces
//! cⱼ + gⱼ·(p − xⱼ), so linear fields are reproduced (slope error 0.8% at the default
//! support, against 20% for a plain weighted average).
//!
//! **Conservation.** The stored values solve `A c = v`, where `A c` are the cell means of the
//! field of `c`, by quadrature over each cell's exact Voronoi polygon
//! ([`voronoi_quadrature`]); see [`conservative_field`]. Data with energy at the grid's own scale cannot be reproduced by any
//! smooth field without ringing; the record contract (schema §2) excludes them, and the
//! residual is measured and reported, not assumed away.
//!
//! **Pyramid.** For footprints larger than the record's spacing the field is blurred: the
//! record is diffused (the heat equation, whose kernel is the footprint kernel; see
//! [`crate::world`]) on successively coarser grids, and each level is read with the same
//! interpolant.

use planet_core::grid::transfer::{parent_map, restrict_conservative};
use planet_core::grid::{GeodesicGrid, SphereGrid};
use planet_core::math::Vec3;
use rayon::prelude::*;
use std::sync::Arc;

/// Default kernel support radius in mean centre spacings.
pub const SUPPORT_FACTOR: f64 = 1.75;
/// Largest support factor the 3-ring gather covers (checked by a test against brute force).
pub const MAX_SUPPORT_FACTOR: f64 = 2.0;
/// Neighbourhood rings gathered around the nearest centre (covers the support with margin;
/// checked by a test against brute force).
const RINGS: usize = 3;
/// Most cells a gather can hold (3 rings of a hexagonal grid: 37).
const GATHER_CAP: usize = 48;
/// Per-axis variance of the interpolant's kernel in units of its support radius squared:
/// (h²/2)·∫w q³ dq / ∫w q dq = 5/72 for the Wendland C2 kernel.
pub const KERNEL_VARIANCE: f64 = 5.0 / 72.0;
/// Per-axis variance of a regular hexagonal cell in units of its centre spacing squared
/// (circumradius a = d/√3, variance 5a²/24).
pub const CELL_VARIANCE: f64 = 5.0 / 72.0;

#[inline]
fn wendland(q: f64) -> (f64, f64) {
    // w = (1−q)⁴(4q+1), dw/dq = −20q(1−q)³; returned as (w, dw/dq / q) to avoid dividing by r.
    if q >= 1.0 {
        return (0.0, 0.0);
    }
    let a = 1.0 - q;
    let a3 = a * a * a;
    (a3 * a * (4.0 * q + 1.0), -20.0 * a3)
}

/// The cells around a point with non-zero weight, in ascending cell order.
#[derive(Clone)]
pub struct Gather {
    n: usize,
    cells: [u32; GATHER_CAP],
    w: [f64; GATHER_CAP],
    /// ∇ₚw (3D, unit-sphere units).
    g: [Vec3; GATHER_CAP],
    /// p − xⱼ (3D chord).
    d: [Vec3; GATHER_CAP],
    wsum: f64,
    gsum: Vec3,
    p: Vec3,
}

impl Default for Gather {
    fn default() -> Self {
        Self {
            n: 0,
            cells: [0; GATHER_CAP],
            w: [0.0; GATHER_CAP],
            g: [Vec3::ZERO; GATHER_CAP],
            d: [Vec3::ZERO; GATHER_CAP],
            wsum: 0.0,
            gsum: Vec3::ZERO,
            p: Vec3::ZERO,
        }
    }
}

impl Gather {
    pub fn len(&self) -> usize {
        self.n
    }
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Value and tangential gradient (per radian on the unit sphere) of a cell field: the
    /// weighted blend of each cell's linear piece cⱼ + gⱼ·(p − xⱼ).
    #[inline]
    pub fn eval(&self, f: &CellField) -> (f64, Vec3) {
        let mut num = 0.0;
        let mut lin = [0.0; GATHER_CAP];
        let mut wg = Vec3::ZERO;
        for k in 0..self.n {
            let j = self.cells[k] as usize;
            let s = f.slope[j];
            let l = f.value[j] + s.dot(self.d[k]);
            lin[k] = l;
            num += self.w[k] * l;
            wg = wg + s * self.w[k];
        }
        let v = num / self.wsum;
        let mut g = wg;
        for k in 0..self.n {
            g = g + self.g[k] * (lin[k] - v);
        }
        let g = g * (1.0 / self.wsum);
        (v, g - self.p * g.dot(self.p))
    }

    /// Value only.
    #[inline]
    pub fn value(&self, f: &CellField) -> f64 {
        let mut num = 0.0;
        for k in 0..self.n {
            let j = self.cells[k] as usize;
            num += self.w[k] * (f.value[j] + f.slope[j].dot(self.d[k]));
        }
        num / self.wsum
    }
}

/// A field as the interpolant reads it: per-cell values and per-cell gradients (tangent at
/// the cell centre, per radian). With zero gradients the interpolant is a plain weighted
/// average; with exact gradients it reproduces linear fields.
#[derive(Debug, Clone, PartialEq)]
pub struct CellField {
    pub value: Vec<f64>,
    pub slope: Vec<Vec3>,
}

impl CellField {
    /// Values with zero gradients.
    pub fn flat(value: Vec<f64>) -> Self {
        let slope = vec![Vec3::ZERO; value.len()];
        Self { value, slope }
    }

    /// Values with least-squares gradients, so the interpolant reproduces linear fields.
    pub fn with_gradients(grid: &GeodesicGrid, value: Vec<f64>) -> Self {
        let slope = least_squares_gradients(grid, &value);
        Self { value, slope }
    }
}

/// Tangent gradient (per radian) at each cell centre by least squares over its neighbours.
pub fn least_squares_gradients(grid: &GeodesicGrid, v: &[f64]) -> Vec<Vec3> {
    let pos = grid.positions();
    (0..grid.cell_count())
        .into_par_iter()
        .map(|i| {
            let x = pos[i];
            let e1 = (if x.z.abs() < 0.9 { Vec3::Z } else { Vec3::X })
                .cross(x)
                .normalize();
            let e2 = x.cross(e1);
            let (mut a, mut b, mut c, mut r1, mut r2) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for &m in grid.neighbors(i as u32) {
                let t = pos[m as usize] - x;
                let (u, w) = (t.dot(e1), t.dot(e2));
                let dv = v[m as usize] - v[i];
                a += u * u;
                b += u * w;
                c += w * w;
                r1 += u * dv;
                r2 += w * dv;
            }
            let det = a * c - b * b;
            let g1 = (c * r1 - b * r2) / det;
            let g2 = (a * r2 - b * r1) / det;
            e1 * g1 + e2 * g2
        })
        .collect()
}

/// Neighbourhoods and kernel radius for one grid.
#[derive(Debug, Clone)]
pub struct Support {
    pub grid: Arc<GeodesicGrid>,
    offsets: Vec<u32>,
    cells: Vec<u32>,
    /// Support radius as a chord on the unit sphere.
    pub h: f64,
    /// Mean centre spacing (radians).
    pub spacing: f64,
    /// Support radius in mean centre spacings.
    pub factor: f64,
}

impl Support {
    pub fn new(grid: Arc<GeodesicGrid>, factor: f64) -> Self {
        assert!(
            factor > 0.75 && factor <= MAX_SUPPORT_FACTOR,
            "support factor {factor} outside (0.75, {MAX_SUPPORT_FACTOR}]"
        );
        let n = grid.cell_count();
        let cd = grid.center_distances();
        let spacing = cd.iter().sum::<f64>() / cd.len() as f64;
        let rings: Vec<Vec<u32>> = (0..n)
            .into_par_iter()
            .map(|c| {
                let mut set = vec![c as u32];
                let mut frontier = vec![c as u32];
                for _ in 0..RINGS {
                    let mut next = Vec::new();
                    for &f in &frontier {
                        for &m in grid.neighbors(f) {
                            if !set.contains(&m) && !next.contains(&m) {
                                next.push(m);
                            }
                        }
                    }
                    set.extend_from_slice(&next);
                    frontier = next;
                }
                set.sort_unstable();
                set
            })
            .collect();
        let mut offsets = Vec::with_capacity(n + 1);
        let mut cells = Vec::new();
        offsets.push(0);
        for r in rings {
            assert!(r.len() <= GATHER_CAP);
            cells.extend_from_slice(&r);
            offsets.push(cells.len() as u32);
        }
        // Chord of the support angle.
        let angle = factor * spacing;
        let h = 2.0 * libm::sin(angle / 2.0);
        Self {
            grid,
            offsets,
            cells,
            h,
            spacing,
            factor,
        }
    }

    /// Candidate cells around the centre nearest to `p` (ascending order).
    pub fn candidates(&self, nearest: u32) -> &[u32] {
        let (a, b) = (
            self.offsets[nearest as usize] as usize,
            self.offsets[nearest as usize + 1] as usize,
        );
        &self.cells[a..b]
    }

    /// Weights at unit direction `p`.
    pub fn gather(&self, p: Vec3, out: &mut Gather) {
        let near = self.grid.locate(p);
        let pos = self.grid.positions();
        let inv_h = 1.0 / self.h;
        let inv_h2 = inv_h * inv_h;
        out.n = 0;
        out.wsum = 0.0;
        out.gsum = Vec3::ZERO;
        out.p = p;
        for &c in self.candidates(near) {
            let d = p - pos[c as usize];
            let q = d.length() * inv_h;
            let (w, dq) = wendland(q);
            if w > 0.0 {
                let k = out.n;
                out.cells[k] = c;
                out.w[k] = w;
                // ∇w = (dw/dq)·(1/h)·d/r = (dw/dq / q)·d/h².
                out.g[k] = d * (dq * inv_h2);
                out.d[k] = d;
                out.wsum += w;
                out.gsum = out.gsum + out.g[k];
                out.n += 1;
            }
        }
        debug_assert!(out.wsum > 0.0);
    }
}

/// How closely the interpolant's cell means match the stored values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conservation {
    pub iterations: usize,
    /// Sub-triangles per fan triangle edge in the Voronoi quadrature.
    pub subdivision: usize,
    /// Largest |stored − cell mean| before correction.
    pub initial_max_abs: f64,
    /// Largest, 99th-percentile, median and RMS |stored − cell mean| after correction.
    pub max_abs: f64,
    pub p99_abs: f64,
    pub p50_abs: f64,
    pub rms: f64,
    /// The solver's target for the largest error, and whether the returned field meets it.
    pub target_abs: f64,
    pub converged: bool,
}

/// Quadrature over one cell's Voronoi polygon, shared with the core's grid transfers.
pub use planet_core::grid::transfer::voronoi_quadrature;

fn cell_means(support: &Support, m: usize, c: &CellField) -> Vec<f64> {
    let grid = &*support.grid;
    (0..grid.cell_count() as u32)
        .into_par_iter()
        .map_init(Gather::default, |g, cell| {
            let (mut num, mut den) = (0.0, 0.0);
            voronoi_quadrature(grid, cell, m, |p, w| {
                support.gather(p, g);
                num += w * g.value(c);
                den += w;
            });
            num / den
        })
        .collect()
}

/// A cell field whose interpolant's Voronoi-cell means equal `values`.
///
/// The field of values `c` (with their least-squares gradients) is a linear operator of `c`,
/// and so are its cell means: `A c`. The stored values are the solution of `A c = v`, found
/// by BiCGSTAB (van der Vorst 1992) without forming `A`. The solve stops when the largest
/// cell-mean error is at most `tolerance` × the data range, a numerical target, or after
/// `max_iterations` (0: no correction). The outcome is reported, including whether the
/// target was met. The system is well conditioned for data resolved at the grid scale
/// (schema §2); grid-scale content makes `A` nearly singular, and the solution then rings.
pub fn conservative_field(
    support: &Support,
    values: &[f64],
    subdivision: usize,
    tolerance: f64,
    max_iterations: usize,
) -> (CellField, Conservation) {
    let grid = &*support.grid;
    let n = grid.cell_count();
    let field_of = |c: &[f64]| CellField {
        value: c.to_vec(),
        slope: least_squares_gradients(grid, c),
    };
    let apply = |c: &[f64]| cell_means(support, subdivision, &field_of(c));
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let max_abs = |r: &[f64]| r.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    let (lo, hi) = values
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| {
            (l.min(v), h.max(v))
        });
    let target = tolerance * (hi - lo).max(f64::MIN_POSITIVE);

    let mut x = values.to_vec();
    let ax = apply(&x);
    let mut r: Vec<f64> = values.iter().zip(&ax).map(|(v, a)| v - a).collect();
    let initial = max_abs(&r);
    let mut iterations = 0;
    if max_iterations > 0 && initial > target {
        let r0 = r.clone();
        let (mut rho, mut alpha, mut omega) = (1.0, 1.0, 1.0);
        let mut v = vec![0.0; n];
        let mut p = vec![0.0; n];
        while iterations < max_iterations {
            iterations += 1;
            let rho_new = dot(&r0, &r);
            if rho_new == 0.0 {
                break;
            }
            let beta = (rho_new / rho) * (alpha / omega);
            for k in 0..n {
                p[k] = r[k] + beta * (p[k] - omega * v[k]);
            }
            v = apply(&p);
            alpha = rho_new / dot(&r0, &v);
            let s: Vec<f64> = (0..n).map(|k| r[k] - alpha * v[k]).collect();
            if max_abs(&s) <= target {
                for k in 0..n {
                    x[k] += alpha * p[k];
                }
                break;
            }
            let t = apply(&s);
            omega = dot(&t, &s) / dot(&t, &t);
            for k in 0..n {
                x[k] += alpha * p[k] + omega * s[k];
                r[k] = s[k] - omega * t[k];
            }
            rho = rho_new;
            if max_abs(&r) <= target {
                break;
            }
        }
    }
    // Report the residual of the returned field itself, not the solver's recurrence.
    let field = field_of(&x);
    let m = cell_means(support, subdivision, &field);
    let res: Vec<f64> = values.iter().zip(&m).map(|(v, m)| v - m).collect();
    let mut a: Vec<f64> = res.iter().map(|x| x.abs()).collect();
    a.sort_by(|x, y| x.total_cmp(y));
    let max = a[n - 1];
    let conservation = Conservation {
        iterations,
        subdivision,
        initial_max_abs: initial,
        max_abs: max,
        p99_abs: a[(n * 99) / 100],
        p50_abs: a[n / 2],
        rms: (res.iter().map(|x| x * x).sum::<f64>() / n as f64).sqrt(),
        target_abs: target,
        converged: max <= target,
    };
    (field, conservation)
}

/// One blurred copy of the record.
#[derive(Debug, Clone)]
pub struct PyramidLevel {
    /// Footprint (kernel σ, m) this level represents.
    pub sigma_m: f64,
    pub support: Support,
    pub mean: CellField,
    pub mean_sq: CellField,
}

/// Blurred copies of the record at footprints σ₀·2ʲ.
#[derive(Debug, Clone)]
pub struct Pyramid {
    pub levels: Vec<PyramidLevel>,
}

/// Coarsest grid level used by the pyramid; larger footprints keep diffusing on it.
const PYRAMID_MIN_LEVEL: u32 = 2;
/// Smallest pyramid footprint in record spacings. It must exceed the blur the record
/// already carries (cell box plus interpolant kernel: √(5/72·(1 + 1.75²)) ≈ 0.53 spacings).
pub const PYRAMID_SIGMA0_SPACINGS: f64 = 0.75;

/// Blur cell values with the footprint kernel (the heat kernel of standard deviation
/// `sigma_m` on a sphere of radius `radius_m`). Conserves the global area mean.
pub fn heat_blur(grid: &GeodesicGrid, values: &[f64], sigma_m: f64, radius_m: f64) -> Vec<f64> {
    let mut v = values.to_vec();
    diffuse(
        grid,
        &mut [&mut v],
        sigma_m * sigma_m / 2.0 / (radius_m * radius_m),
    );
    v
}

fn diffuse(grid: &GeodesicGrid, fields: &mut [&mut Vec<f64>], t: f64) {
    // Explicit finite-volume heat equation on the unit sphere: du/dt = Δu.
    if t <= 0.0 {
        return;
    }
    let n = grid.cell_count();
    let off = grid.neighbor_offsets();
    let nb = grid.neighbor_indices();
    let fl = grid.face_lengths();
    let cd = grid.center_distances();
    let a = grid.areas();
    let mut rate_max = 0.0f64;
    for i in 0..n {
        let s: f64 = (off[i]..off[i + 1])
            .map(|k| fl[k as usize] / cd[k as usize])
            .sum();
        rate_max = rate_max.max(s / a[i]);
    }
    let dt_max = 0.9 / rate_max;
    let steps = (t / dt_max).ceil().max(1.0) as usize;
    let dt = t / steps as f64;
    for f in fields.iter_mut() {
        let mut next = vec![0.0; n];
        for _ in 0..steps {
            next.par_iter_mut().enumerate().for_each(|(i, out)| {
                let u = f[i];
                let mut s = 0.0;
                for k in off[i]..off[i + 1] {
                    let k = k as usize;
                    s += fl[k] / cd[k] * (f[nb[k] as usize] - u);
                }
                *out = u + dt * s / a[i];
            });
            std::mem::swap(*f, &mut next);
        }
    }
}

impl Pyramid {
    /// Build from the record's cell values up to a footprint of `max_sigma_m`.
    pub fn build(record: &Support, values: &[f64], radius_m: f64, max_sigma_m: f64) -> Self {
        let d_rec = record.spacing * radius_m;
        let mut grid = record.grid.clone();
        let mut support = record.clone();
        let mut mean = values.to_vec();
        let mut mean_sq: Vec<f64> = values.iter().map(|v| v * v).collect();
        // Blur already in the cell values relative to the true field: the cell box.
        let mut chain_var = CELL_VARIANCE * d_rec * d_rec;
        let mut levels = Vec::new();
        let mut j = 0;
        loop {
            let sigma = PYRAMID_SIGMA0_SPACINGS * d_rec * (1u64 << j) as f64;
            let want = grid.level().saturating_sub(1).max(PYRAMID_MIN_LEVEL);
            if j > 0 && want < grid.level() {
                let coarse = Arc::new(GeodesicGrid::new(want).expect("pyramid grid"));
                let parents = parent_map(&*grid, &*coarse);
                mean = restrict_conservative(&*grid, &*coarse, &parents, &mean);
                mean_sq = restrict_conservative(&*grid, &*coarse, &parents, &mean_sq);
                let d = Support::new(coarse.clone(), record.factor).spacing * radius_m;
                chain_var += CELL_VARIANCE * d * d;
                grid = coarse;
                support = Support::new(grid.clone(), record.factor);
            }
            let kernel_var = KERNEL_VARIANCE * (support.h * radius_m).powi(2);
            let add = sigma * sigma - kernel_var - chain_var;
            if add > 0.0 {
                // Heat time t gives per-axis variance 2t; unit-sphere time = metres² / R².
                diffuse(
                    &grid,
                    &mut [&mut mean, &mut mean_sq],
                    add / 2.0 / (radius_m * radius_m),
                );
                chain_var += add;
            }
            levels.push(PyramidLevel {
                sigma_m: sigma,
                support: support.clone(),
                mean: CellField::with_gradients(&grid, mean.clone()),
                mean_sq: CellField::with_gradients(&grid, mean_sq.clone()),
            });
            if sigma >= max_sigma_m {
                break;
            }
            j += 1;
        }
        Self { levels }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gather_covers_every_centre_within_the_support() {
        for level in [2, 4] {
            let grid = Arc::new(GeodesicGrid::new(level).unwrap());
            let s = Support::new(grid.clone(), MAX_SUPPORT_FACTOR);
            let mut g = Gather::default();
            let mut state = 12345u64;
            for _ in 0..2000 {
                let mut r = || {
                    state = state
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    ((state >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
                };
                let p = Vec3::new(r(), r(), r()).normalize();
                s.gather(p, &mut g);
                let brute = grid
                    .positions()
                    .iter()
                    .filter(|&&x| (p - x).length() < s.h)
                    .count();
                assert_eq!(g.len(), brute, "level {level}");
            }
        }
    }

    #[test]
    fn interpolant_reproduces_constants_and_is_smooth() {
        let grid = Arc::new(GeodesicGrid::new(3).unwrap());
        let s = Support::new(grid.clone(), SUPPORT_FACTOR);
        let c = CellField::with_gradients(&grid, vec![7.5; grid.cell_count()]);
        let mut g = Gather::default();
        let p = Vec3::new(0.3, -0.2, 0.9).normalize();
        s.gather(p, &mut g);
        let (v, grad) = g.eval(&c);
        assert!((v - 7.5).abs() < 1e-12 && grad.length() < 1e-9);
        // Analytic gradient against a finite difference of a non-constant field.
        let c = CellField::with_gradients(
            &grid,
            grid.positions().iter().map(|q| q.x * 3.0 + q.z).collect(),
        );
        let (_, grad) = g.eval(&c);
        let t = Vec3::new(1.0, 0.0, 0.0);
        let t = (t - p * t.dot(p)).normalize();
        let eps = 1e-6;
        let mut g2 = Gather::default();
        s.gather((p + t * eps).normalize(), &mut g2);
        let mut g3 = Gather::default();
        s.gather((p - t * eps).normalize(), &mut g3);
        let fd = (g2.value(&c) - g3.value(&c)) / (2.0 * eps);
        assert!(
            (fd - grad.dot(t)).abs() < 1e-6,
            "fd {fd} vs {}",
            grad.dot(t)
        );
    }
}

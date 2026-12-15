//! The consistency suite (design §3.4) on a synthetic record.
//!
//! Exact properties are asserted bit for bit or by exact bounds. Approximate ones (coarse
//! value against the mean of finer values, coverage) are measured; their tolerances were set
//! from the first measurement with margin and are frozen here.

use planet_core::math::Vec3;
use planet_world::{BodyPoint, Record, Sample, World, WorldParams};
use std::sync::{Arc, OnceLock};

const RADIUS: f64 = 1_000_000.0;

fn bump(p: Vec3, c: Vec3, w: f64) -> f64 {
    (-(p - c).length_squared() / w).exp()
}

// The narrowest structure in the synthetic record is the bump with w = 0.08, a Gaussian of
// standard deviation √(w/2) = 0.2 rad, about three level-4 spacings (0.070 rad).
const RESOLVED_M: f64 = 0.2 * RADIUS;

fn world() -> &'static World {
    static W: OnceLock<World> = OnceLock::new();
    W.get_or_init(|| {
        let c1 = Vec3::new(1.0, 0.2, 0.3).normalize();
        let c2 = Vec3::new(-0.3, 1.0, -0.2).normalize();
        let rec = Record::synthetic(4, RADIUS, RESOLVED_M, 7, Some(0.0), move |p| {
            -2000.0 + 3200.0 * bump(p, c1, 0.3) + 2600.0 * bump(p, c2, 0.08) + 900.0 * p.x * p.y
        });
        let (w, report) = World::new(Arc::new(rec), WorldParams::default());
        println!("{report:?}");
        w
    })
}

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn dir(&mut self) -> Vec3 {
        loop {
            let v = Vec3::new(
                self.next() * 2.0 - 1.0,
                self.next() * 2.0 - 1.0,
                self.next() * 2.0 - 1.0,
            );
            let l = v.length();
            if l > 0.1 && l <= 1.0 {
                return v / l;
            }
        }
    }
}

fn at(dir: Vec3) -> BodyPoint {
    BodyPoint::on_sphere(dir, RADIUS).unwrap()
}

fn bits(s: &Sample) -> [u64; 7] {
    [
        s.elevation_m.to_bits(),
        s.elevation_variance_m2.to_bits(),
        s.slope_east.to_bits(),
        s.slope_north.to_bits(),
        s.slope_variance.to_bits(),
        s.edge_halfwidth_m.to_bits(),
        s.land_fraction.unwrap().to_bits(),
    ]
}

/// Tangent basis at a direction.
fn basis(d: Vec3) -> (Vec3, Vec3) {
    let e = Vec3::Z.cross(d).normalize();
    (e, d.cross(e))
}

/// The point at tangent-plane offset (u, v) metres from `d`.
fn offset(d: Vec3, u: f64, v: f64) -> BodyPoint {
    let (e, n) = basis(d);
    at(d + e * (u / RADIUS) + n * (v / RADIUS))
}

const FOOTPRINTS: [f64; 9] = [0.0, 0.005, 0.3, 20.0, 1e3, 2e4, 6e4, 2e5, 1e6];

#[test]
fn same_answer_any_way_of_asking() {
    let w = world();
    let mut r = Lcg(1);
    let mut pts = Vec::new();
    let mut fps = Vec::new();
    for _ in 0..300 {
        let d = r.dir();
        for &f in &FOOTPRINTS {
            pts.push(at(d));
            fps.push(f);
        }
    }
    let one: Vec<[u64; 7]> = pts
        .iter()
        .zip(&fps)
        .map(|(&p, &f)| bits(&w.sample(p, f).unwrap()))
        .collect();
    let batch = |threads: usize, reverse: bool, chunk: usize| -> Vec<[u64; 7]> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let mut idx: Vec<usize> = (0..pts.len()).collect();
            if reverse {
                idx.reverse();
            }
            let mut out = vec![[0u64; 7]; pts.len()];
            for c in idx.chunks(chunk) {
                let p: Vec<BodyPoint> = c.iter().map(|&i| pts[i]).collect();
                let f: Vec<f64> = c.iter().map(|&i| fps[i]).collect();
                for (k, s) in w.sample_batch(&p, &f).into_iter().enumerate() {
                    out[c[k]] = bits(&s.unwrap());
                }
            }
            out
        })
    };
    assert!(one == batch(1, false, 4096));
    assert!(one == batch(8, true, 4096));
    assert!(one == batch(3, true, 17));
}

#[test]
fn edge_bound_is_exact() {
    let w = world();
    let mut r = Lcg(2);
    let mut worst = 0.0f64;
    for _ in 0..2000 {
        let p = at(r.dir());
        let truth = w.sample(p, 0.0).unwrap();
        assert_eq!(truth.edge_halfwidth_m, 0.0);
        for &f in &FOOTPRINTS[1..] {
            let s = w.sample(p, f).unwrap();
            let dev = (s.elevation_m - truth.elevation_m).abs();
            assert!(
                dev <= s.edge_halfwidth_m * (1.0 + 1e-12) + 1e-9,
                "footprint {f}: deviation {dev} > bound {}",
                s.edge_halfwidth_m
            );
            worst = worst.max(dev / s.edge_halfwidth_m.max(1e-300));
        }
    }
    println!("largest deviation / bound: {worst:.3}");
}

/// Coast crossings between record-scale neighbours, found on the true (unblurred) surface by
/// bisection down to adjacent fixed-point positions.
fn coast_points(w: &World, count: usize) -> Vec<(BodyPoint, f64)> {
    let mut r = Lcg(3);
    let mut out = Vec::new();
    while out.len() < count {
        let a = r.dir();
        let b = (a + r.dir() * 0.05).normalize();
        let (za, zb) = (
            w.sample(at(a), 0.0).unwrap().elevation_m,
            w.sample(at(b), 0.0).unwrap().elevation_m,
        );
        if za.signum() == zb.signum() {
            continue;
        }
        let (mut lo, mut hi) = (a, b);
        let mut zlo = za;
        for _ in 0..80 {
            let mid = (lo + hi).normalize();
            let zm = w.sample(at(mid), 0.0).unwrap().elevation_m;
            if zm.signum() == zlo.signum() {
                lo = mid;
                zlo = zm;
            } else {
                hi = mid;
            }
            if at(lo) == at(hi) {
                break;
            }
        }
        let p = at(lo);
        out.push((p, w.sample(p, 0.0).unwrap().elevation_m));
    }
    out
}

#[test]
fn true_coast_lies_inside_every_coarser_soft_edge() {
    let w = world();
    let mut footprints = Vec::new();
    let mut f = 1e-3;
    while f < 2e6 {
        footprints.push(f);
        f *= 1.5;
    }
    for (p, residual) in coast_points(w, 200) {
        for &f in &footprints {
            let s = w.sample(p, f).unwrap();
            // Sea level is 0: the soft edge is |elevation| ≤ edge half-width.
            assert!(
                s.elevation_m.abs() <= s.edge_halfwidth_m + residual.abs() + 1e-9,
                "footprint {f}: coast at {p:?} outside the soft edge ({} m vs ±{} m)",
                s.elevation_m,
                s.edge_halfwidth_m
            );
            let lf = s.land_fraction.unwrap();
            assert!(
                lf > 0.0 && lf < 1.0 || f < 1e-2,
                "footprint {f}: coverage {lf}"
            );
        }
    }
}

/// Gaussian-weighted mean of finer samples on the tangent plane around `d`, so that the
/// composite kernel has standard deviation `f`.
fn mean_of_fine(w: &World, d: Vec3, f: f64, k: usize) -> (f64, f64) {
    let fine = f / 8.0;
    let sig = (f * f - fine * fine).sqrt();
    let step = sig / 4.0;
    let half = k as isize;
    let (mut num, mut den, mut land) = (0.0, 0.0, 0.0);
    for i in -half..=half {
        for j in -half..=half {
            let (u, v) = (i as f64 * step, j as f64 * step);
            let wt = (-(u * u + v * v) / (2.0 * sig * sig)).exp();
            let s = w.sample(offset(d, u, v), fine).unwrap();
            num += wt * s.elevation_m;
            land += wt * s.land_fraction.unwrap();
            den += wt;
        }
    }
    (num / den, land / den)
}

#[test]
fn coarse_equals_mean_of_fine() {
    let w = world();
    let mut r = Lcg(4);
    let dirs: Vec<Vec3> = (0..60).map(|_| r.dir()).collect();
    println!("footprint   rms(coarse - fine mean)   rms unresolved std   ratio");
    for &f in &[0.05, 2.0, 100.0, 3e3, 2e4, 8e4] {
        let (mut e2, mut u2) = (0.0, 0.0);
        for &d in &dirs {
            let s = w.sample(at(d), f).unwrap();
            let (m, _) = mean_of_fine(w, d, f, 16);
            e2 += (s.elevation_m - m).powi(2);
            u2 += s.elevation_variance_m2;
        }
        let (e, u) = (
            (e2 / dirs.len() as f64).sqrt(),
            (u2 / dirs.len() as f64).sqrt(),
        );
        println!("{f:>9}   {e:>12.4}   {u:>12.4}   {:.3}", e / u);
        assert!(e / u < MEAN_TOLERANCE, "footprint {f}: ratio {}", e / u);
    }
}

/// RMS mismatch between a coarse value and the mean of finer values, as a fraction of the
/// RMS unresolved standard deviation. First measured 0.15–0.28 (2026-12-13); the mismatch is
/// the part of each band that β cannot capture (gradient noise is not band-limited).
const MEAN_TOLERANCE: f64 = 0.35;

#[test]
fn coverage_matches_the_mean_of_finer_coverage() {
    let w = world();
    let coast = coast_points(w, 40);
    println!("footprint   mean |coarse - fine| land fraction");
    for &f in &[1.0, 100.0, 3e3, 2e4] {
        let mut err = 0.0;
        for (p, _) in &coast {
            let d = p.direction().unwrap();
            let s = w.sample(*p, f).unwrap();
            let (_, lf) = mean_of_fine(w, d, f, 16);
            err += (s.land_fraction.unwrap() - lf).abs();
        }
        let err = err / coast.len() as f64;
        println!("{f:>9}   {err:.4}");
        assert!(err < COVERAGE_TOLERANCE, "footprint {f}: {err}");
    }
}

/// Mean absolute land-fraction mismatch at coast points. First measured 0.055–0.080.
const COVERAGE_TOLERANCE: f64 = 0.11;

/// Largest change of elevation between neighbouring footprints in a geometric sweep.
fn largest_step(w: &World, p: BodyPoint, ratio: f64) -> f64 {
    let mut f = 1e-3;
    let mut prev = w.sample(p, f).unwrap().elevation_m;
    let mut worst = 0.0f64;
    while f < 3e6 {
        f *= ratio;
        let v = w.sample(p, f).unwrap().elevation_m;
        worst = worst.max((v - prev).abs());
        prev = v;
    }
    worst
}

// No pops: if elevation jumped anywhere in footprint, shrinking the footprint step would not
// shrink the largest step. For a continuous function it shrinks about in proportion.
#[test]
fn value_is_continuous_in_footprint() {
    let w = world();
    let mut r = Lcg(5);
    for _ in 0..6 {
        let p = at(r.dir());
        let coarse = largest_step(w, p, 1.02);
        let fine = largest_step(w, p, 1.0002);
        println!(
            "largest step {coarse:.4} m at 2%, {fine:.6} m at 0.02% (ratio {:.0})",
            coarse / fine
        );
        assert!(
            fine < coarse / 30.0,
            "a jump survives refinement: {fine} vs {coarse}"
        );
    }
}

/// Mean of the unblurred, detail-free surface over each record cell, by an independent
/// quadrature: each Voronoi polygon split into fan triangles, each sampled on a fine
/// barycentric grid of `m` points per edge.
fn independent_cell_means(w: &World, m: usize) -> Vec<f64> {
    use planet_core::grid::SphereGrid;
    use rayon::prelude::*;
    let grid = w.record.grid.clone();
    let pos = grid.positions();
    (0..grid.cell_count())
        .into_par_iter()
        .map(|cell| {
            let c = pos[cell];
            let nb = grid.neighbors(cell as u32);
            let k = nb.len();
            // Voronoi vertex between neighbours a and a+1: equidistant from all three centres.
            let vtx = |a: usize| {
                let (p, q) = (pos[nb[a] as usize], pos[nb[(a + 1) % k] as usize]);
                let v = (p - c).cross(q - c).normalize();
                if v.dot(c) < 0.0 { -v } else { v }
            };
            let (mut num, mut den) = (0.0, 0.0);
            for a in 0..k {
                let (v0, v1) = (vtx((a + k - 1) % k), vtx(a));
                // A planar point q on the triangle's plane (unit normal nrm, distance delta from
                // the centre of the body) projects to the sphere with area factor delta/|q|³.
                let cr = (v0 - c).cross(v1 - c);
                let nrm = cr.normalize();
                let delta = nrm.dot(c).abs();
                let tri_area = 0.5 * cr.length();
                let scale = tri_area * delta / (m * m) as f64;
                for i in 0..m {
                    for j in 0..m - i {
                        // Centroids of the upward and downward sub-triangles of a barycentric grid.
                        let (u, v) = (
                            (i as f64 + 1.0 / 3.0) / m as f64,
                            (j as f64 + 1.0 / 3.0) / m as f64,
                        );
                        let q = c * (1.0 - u - v) + v0 * u + v1 * v;
                        let l = q.length();
                        let wgt = scale / (l * l * l);
                        let z = w.sample(at(q / l), 0.0).unwrap().elevation_m;
                        num += wgt * z;
                        den += wgt;
                        if i + j + 1 < m {
                            let (u, v) = (
                                (i as f64 + 2.0 / 3.0) / m as f64,
                                (j as f64 + 2.0 / 3.0) / m as f64,
                            );
                            let q = c * (1.0 - u - v) + v0 * u + v1 * v;
                            let l = q.length();
                            let wgt = scale / (l * l * l);
                            num += wgt * w.sample(at(q / l), 0.0).unwrap().elevation_m;
                            den += wgt;
                        }
                    }
                }
            }
            num / den
        })
        .collect()
}

#[test]
fn record_cell_means_are_conserved() {
    let w = world();
    let params = WorldParams {
        relief_min_m: 0.0,
        relief_max_m: 0.0,
        ..WorldParams::default()
    };
    let (flat, report) = World::new(w.record.clone(), params);
    let means = independent_cell_means(&flat, 12);
    let z = &w.record.surface_elevation_m;
    let range =
        z.iter().cloned().fold(f64::MIN, f64::max) - z.iter().cloned().fold(f64::MAX, f64::min);
    let worst = means
        .iter()
        .zip(z)
        .map(|(m, z)| (m - z).abs())
        .fold(0.0, f64::max);
    println!(
        "{:?}; independent check: worst |cell mean - stored| = {worst:.3} m of range {range:.0} m",
        report.conservation
    );
    assert!(worst < CONSERVATION_TOLERANCE * range);
}
/// Largest cell-mean mismatch as a fraction of the elevation range. First measured 1.4e-4
/// (0.54 m of 3,800 m); the plain interpolant, uncorrected, is off by 2.5e-2.
const CONSERVATION_TOLERANCE: f64 = 3e-4;

// Measurement for choosing the conservation parameters. Run with --ignored --nocapture.
#[test]
#[ignore]
fn conservation_convergence() {
    let w = world();
    let z = &w.record.surface_elevation_m;
    for m in [2, 3, 4, 6, 8] {
        let params = WorldParams {
            relief_min_m: 0.0,
            relief_max_m: 0.0,
            quadrature_subdivision: m,
            ..WorldParams::default()
        };
        let (flat, report) = World::new(w.record.clone(), params);
        let means = independent_cell_means(&flat, 12);
        let d: Vec<f64> = means.iter().zip(z).map(|(m, z)| m - z).collect();
        let worst = d.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        let rms = (d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt();
        println!(
            "subdivision {m}: {} iterations, internal max {:.2e} (converged {}); independent max {worst:.3} rms {rms:.3}; build {:.2}s",
            report.conservation.iterations,
            report.conservation.max_abs,
            report.conservation.converged,
            report.seconds
        );
    }
}

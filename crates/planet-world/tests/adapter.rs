//! The adapter on real pipeline output (schema §12), at low grid levels to stay fast.

use planet_core::config::PlanetConfig;
use planet_core::world::{GenerateOptions, World as Generated};
use planet_world::adapter::from_world;
use planet_world::{BodyPoint, World, WorldParams};
use std::sync::Arc;

fn generate(preset: &str, level: u32) -> Generated {
    let mut cfg = PlanetConfig::preset(preset).unwrap();
    cfg.grid.level = Some(level);
    cfg.grid.target_spacing_m = None;
    Generated::generate(cfg, GenerateOptions::default()).unwrap()
}

fn check_world(g: &Generated) -> planet_world::Record {
    let rec = from_world(g).unwrap();
    rec.validate().unwrap();
    assert_eq!(rec.manifest.reference_radius_m, g.radius_m());
    assert!(rec.manifest.provenance.contains_key("surface_elevation_m"));
    assert!(rec.manifest.not_adapted.contains_key("climate"));
    // The world function over it answers everywhere, finitely.
    let (w, report) = World::new(Arc::new(rec.clone()), WorldParams::default());
    println!("{}: {:?}", rec.manifest.body_name, report.conservation);
    for &p in g.grid.positions().iter().step_by(97) {
        for f in [0.0, 1.0, 1e4, 1e6] {
            let s = w
                .sample(BodyPoint::on_sphere(p, g.radius_m()).unwrap(), f)
                .unwrap();
            assert!(s.elevation_m.is_finite() && s.elevation_variance_m2 >= 0.0);
            assert_eq!(
                s.land_fraction.is_some(),
                rec.manifest.sea_level_m.is_some()
            );
        }
    }
    rec
}

#[test]
#[ignore = "runs the full pipeline (about a minute in release); run with --release -- --ignored"]
fn ocean_world_uses_sea_level_datum() {
    let g = generate("earth-like", 4);
    let rec = check_world(&g);
    let sea = rec.manifest.sea_level_m.expect("earth-like has a sea");
    // Ocean cells lie below sea level, land cells at or above it.
    let depth = g.field("water_depth").unwrap().as_scalar().unwrap();
    for (c, &z) in rec.surface_elevation_m.iter().enumerate() {
        if depth[c] > 0.0 {
            assert!(
                z < sea + 1e-6,
                "ocean cell {c} at {z} above sea level {sea}"
            );
        }
    }
}

#[test]
#[ignore = "runs the full pipeline (about a minute in release); run with --release -- --ignored"]
fn airless_world_keeps_the_dry_frame() {
    let g = generate("airless-moon", 4);
    let rec = check_world(&g);
    assert!(rec.manifest.sea_level_m.is_none());
    assert!(rec.manifest.absent.contains_key("sea_level_m"));
    let dry = g.field("elevation_eroded").unwrap().as_scalar().unwrap();
    assert_eq!(rec.surface_elevation_m, dry);
}

// Measurement for choosing the interpolant's support and the conservation solver on real data.
// PLANET_WORLD=<saved world> cargo test --release --test adapter interpolant -- --ignored --nocapture
#[test]
#[ignore]
fn interpolant_on_real_data() {
    use planet_core::grid::SphereGrid;
    let Ok(path) = std::env::var("PLANET_WORLD") else {
        return;
    };
    let g = Generated::open(std::path::Path::new(&path)).unwrap();
    let rec = Arc::new(from_world(&g).unwrap());
    let grid = rec.grid.clone();
    let z = &rec.surface_elevation_m;
    let r = rec.manifest.reference_radius_m;
    for (factor, it) in [(1.75, 0), (1.75, 200)] {
        let params = WorldParams {
            support_factor: factor,
            conservation_max_iterations: it,
            relief_min_m: 0.0,
            relief_max_m: 0.0,
            ..WorldParams::default()
        };
        let (w, rep) = World::new(rec.clone(), params);
        // Overshoot: how far the unblurred base leaves the range of the nearest cell and its
        // neighbours, sampled at points between centres.
        let mut over = Vec::new();
        let mut over2 = Vec::new();
        for c in (0..grid.cell_count()).step_by(7) {
            let p = grid.positions()[c];
            for &nb in grid.neighbors(c as u32) {
                let q = (p * 2.0 + grid.positions()[nb as usize]).normalize();
                let v = w
                    .sample(BodyPoint::on_sphere(q, r).unwrap(), 0.0)
                    .unwrap()
                    .elevation_m;
                let near = grid.locate(q);
                let mut lo = z[near as usize];
                let mut hi = lo;
                for &m in grid.neighbors(near) {
                    lo = lo.min(z[m as usize]);
                    hi = hi.max(z[m as usize]);
                }
                // Existing extrema may sharpen; count overshoot only around other cells.
                if z[near as usize] >= hi || z[near as usize] <= lo {
                    continue;
                }
                over.push((v - hi).max(lo - v).max(0.0));
                for &m in grid.neighbors(near) {
                    for &k in grid.neighbors(m) {
                        lo = lo.min(z[k as usize]);
                        hi = hi.max(z[k as usize]);
                    }
                }
                over2.push((v - hi).max(lo - v).max(0.0));
            }
        }
        over.sort_by(|a, b| a.partial_cmp(b).unwrap());
        over2.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let p99 = over[over.len() * 99 / 100];
        let max = over[over.len() - 1];
        let max2 = over2[over2.len() - 1];
        println!(
            "support {factor} iterations {it}: residual max {:.1} p99 {:.1} p50 {:.2} rms {:.2} m (uncorrected {:.0}); overshoot vs 1-ring p99 {p99:.1} max {max:.1} m, vs 2-ring max {max2:.1} m; build {:.2}s",
            rep.conservation.max_abs,
            rep.conservation.p99_abs,
            rep.conservation.p50_abs,
            rep.conservation.rms,
            rep.conservation.initial_max_abs,
            rep.seconds
        );
    }
}

// Slope fidelity of the interpolant for each support: error of value and gradient on a linear
// field (slope 1e-2), relative to slope × spacing and to the slope. Run with --ignored.
#[test]
#[ignore]
fn support_linear_reproduction() {
    use planet_core::math::Vec3;
    let r = 1_000_000.0;
    for factor in [1.0, 1.25, 1.5, 1.75, 2.0] {
        let rec = planet_world::Record::synthetic(5, r, r, 1, None, |p| p.x * 1e4); // linear: resolved at any scale
        let params = WorldParams {
            support_factor: factor,
            conservation_max_iterations: 0,
            relief_min_m: 0.0,
            relief_max_m: 0.0,
            ..WorldParams::default()
        };
        let (w, rep) = World::new(Arc::new(rec), params);
        let (mut ev, mut eg, mut n) = (0.0f64, 0.0f64, 0);
        let mut st = 3u64;
        let mut rnd = || {
            st = st
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        for _ in 0..20000 {
            let d = Vec3::new(rnd(), rnd(), rnd());
            if d.length() < 0.1 || d.length() > 1.0 {
                continue;
            }
            let d = d.normalize();
            let s = w.sample(BodyPoint::on_sphere(d, r).unwrap(), 0.0).unwrap();
            // True field and tangential gradient (per metre) of 1e4·x on the sphere.
            let grad = (Vec3::X - d * d.x) * (1e4 / r);
            let east = Vec3::Z.cross(d).normalize();
            let north = d.cross(east);
            ev = ev.max((s.elevation_m - d.x * 1e4).abs());
            eg = eg.max(
                ((s.slope_east - grad.dot(east)).powi(2)
                    + (s.slope_north - grad.dot(north)).powi(2))
                .sqrt()
                    / (1e4 / r),
            );
            n += 1;
        }
        let spacing = rep.record_spacing_m;
        println!(
            "support {factor}: max value error {:.3} of slope×spacing, max gradient error {:.3} of the slope ({n} points)",
            ev / (1e4 / r * spacing),
            eg
        );
    }
}

// Does the record resolve its own grid? Compares the same world generated at several levels,
// restricted conservatively to common coarser grids, and the variance in each octave.
// PLANET_WORLDS=a.zarr,b.zarr,... (coarse to fine) cargo test --release --test adapter resolves -- --ignored --nocapture
#[test]
#[ignore]
fn record_resolves_its_grid() {
    use planet_core::grid::transfer::{CellMeans, parent_map};
    use planet_core::grid::{GeodesicGrid, SphereGrid};
    let Ok(list) = std::env::var("PLANET_WORLDS") else {
        return;
    };
    let recs: Vec<_> = list
        .split(',')
        .map(|p| {
            let g = Generated::open(std::path::Path::new(p)).unwrap();
            let mut r = from_world(&g).unwrap();
            // Optionally measure another stage's elevation field instead.
            if let Ok(f) = std::env::var("PLANET_FIELD") {
                r.surface_elevation_m = g.field(&f).unwrap().as_scalar().unwrap().to_vec();
            }
            r
        })
        .collect();
    let wmean = |g: &GeodesicGrid, v: &[f64]| {
        let a = g.areas();
        v.iter().zip(a).map(|(x, a)| x * a).sum::<f64>() / a.iter().sum::<f64>()
    };
    let wrms = |g: &GeodesicGrid, v: &[f64]| {
        let a = g.areas();
        (v.iter().zip(a).map(|(x, a)| x * x * a).sum::<f64>() / a.iter().sum::<f64>()).sqrt()
    };
    // Cell means at every coarser level, of the record's piecewise-linear reconstruction
    // (not chained, and not by parent map, whose staircase cells would leave a residual
    // even for perfect records); returns level -> values.
    let pyramid = |rec: &planet_world::Record| {
        let mut out = vec![(rec.grid.level(), rec.surface_elevation_m.clone())];
        for l in (1..rec.grid.level()).rev() {
            let c = GeodesicGrid::new(l).unwrap();
            let t = CellMeans::new(&*rec.grid, &c);
            out.push((l, t.mean(&rec.surface_elevation_m)));
        }
        out
    };
    let pyrs: Vec<_> = recs.iter().map(pyramid).collect();
    for (rec, pyr) in recs.iter().zip(&pyrs) {
        println!(
            "record level {} ({}):",
            rec.grid.level(),
            rec.manifest.body_name
        );
        for w in pyr.windows(2) {
            // Octave detail: the finer field minus the coarser one prolonged back (piecewise
            // constant over parents, so the difference is exactly the within-parent variation).
            let (lf, vf) = (&w[0].0, &w[0].1);
            let (lc, vc) = (&w[1].0, &w[1].1);
            let gf = GeodesicGrid::new(*lf).unwrap();
            let gc = GeodesicGrid::new(*lc).unwrap();
            let p = parent_map(&gf, &gc);
            let d: Vec<f64> = (0..vf.len()).map(|i| vf[i] - vc[p[i] as usize]).collect();
            let nb: Vec<f64> = (0..vf.len())
                .map(|i| {
                    let n = gf.neighbors(i as u32);
                    n.iter()
                        .map(|&m| (vf[i] - vf[m as usize]).powi(2))
                        .sum::<f64>()
                        / n.len() as f64
                })
                .collect();
            println!(
                "  octave {lf}->{lc}: within-parent rms {:.1} m; neighbour-difference rms {:.1} m; mean {:.2} m",
                wrms(&gf, &d),
                wmean(&gf, &nb).sqrt(),
                wmean(&gf, vf)
            );
        }
    }
    // Cross-resolution agreement on each common level.
    for i in 0..recs.len() {
        for j in i + 1..recs.len() {
            for (l, vi) in &pyrs[i] {
                if let Some((_, vj)) = pyrs[j].iter().find(|(lj, _)| lj == l) {
                    let g = GeodesicGrid::new(*l).unwrap();
                    let d: Vec<f64> = vi.iter().zip(vj).map(|(a, b)| a - b).collect();
                    println!(
                        "run L{} vs run L{} on level {l}: rms difference {:.1} m (rms field {:.1} m)",
                        recs[i].grid.level(),
                        recs[j].grid.level(),
                        wrms(&g, &d),
                        wrms(&g, vi)
                    );
                    // At the coarser run's own level: split by whether the cell is on the
                    // continent–ocean boundary (a neighbour of the other crust type).
                    if *l == recs[i].grid.level() {
                        if let Some(ct) = &recs[i].crust_type {
                            let a = g.areas();
                            let (mut s, mut w) = ([0.0; 2], [0.0; 2]);
                            for c in 0..d.len() {
                                let edge = g
                                    .neighbors(c as u32)
                                    .iter()
                                    .any(|&m| ct.values[m as usize] != ct.values[c]);
                                let k = edge as usize;
                                s[k] += a[c] * d[c] * d[c];
                                w[k] += a[c];
                            }
                            let tot = w[0] + w[1];
                            println!(
                                "    boundary cells: {:.0}% of area, rms difference {:.1} m; interior: rms {:.1} m",
                                100.0 * w[1] / tot,
                                (s[1] / w[1]).sqrt(),
                                (s[0] / w[0]).sqrt()
                            );
                        }
                    }
                }
            }
        }
    }
}

// Is the remaining cross-level difference of the tectonic fields the comparison's own floor?
// With a plate history the tectonics output at level L is C_L·v, the cell means of one
// history-grid field v. When the finest record's grid is the history grid, that record is
// S·v (S = C on the same grid); recovering v from it by solving S·v = record and predicting
// each coarser record as C_L·v tests that claim directly: the prediction error is then only
// the solver's. PLANET_CONVERGE=coarse.zarr,...,history_level.zarr, PLANET_FIELD=<scalar>.
#[test]
#[ignore]
fn tectonic_records_are_means_of_one_field() {
    use planet_core::grid::transfer::CellMeans;
    use planet_core::grid::GeodesicGrid;
    let Ok(list) = std::env::var("PLANET_CONVERGE") else {
        return;
    };
    let field = std::env::var("PLANET_FIELD").unwrap_or("crust_thickness".into());
    let worlds: Vec<_> = list
        .split(',')
        .map(|p| Generated::open(std::path::Path::new(p)).unwrap())
        .collect();
    let values = |g: &Generated| g.field(&field).unwrap().as_scalar().unwrap().to_vec();
    let fine = worlds.last().unwrap();
    let fg = GeodesicGrid::new(fine.grid.descriptor().level).unwrap();
    let s = CellMeans::new(&fg, &fg);
    let b = values(fine);
    // BiCGSTAB for S·v = b.
    let n = b.len();
    let dot = |a: &[f64], c: &[f64]| a.iter().zip(c).map(|(x, y)| x * y).sum::<f64>();
    let mut x = b.clone();
    let sx = s.mean(&x);
    let mut r: Vec<f64> = (0..n).map(|k| b[k] - sx[k]).collect();
    let r0 = r.clone();
    let (mut rho, mut alpha, mut omega) = (1.0, 1.0, 1.0);
    let (mut v, mut p) = (vec![0.0; n], vec![0.0; n]);
    for _ in 0..200 {
        let rho_new = dot(&r0, &r);
        let beta = (rho_new / rho) * (alpha / omega);
        for k in 0..n {
            p[k] = r[k] + beta * (p[k] - omega * v[k]);
        }
        v = s.mean(&p);
        alpha = rho_new / dot(&r0, &v);
        let ss: Vec<f64> = (0..n).map(|k| r[k] - alpha * v[k]).collect();
        let t = s.mean(&ss);
        omega = dot(&t, &ss) / dot(&t, &t);
        for k in 0..n {
            x[k] += alpha * p[k] + omega * ss[k];
            r[k] = ss[k] - omega * t[k];
        }
        rho = rho_new;
        if dot(&r, &r).sqrt() < 1e-9 * dot(&b, &b).sqrt() {
            break;
        }
    }
    let rms = |d: &[f64]| (d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt();
    println!(
        "solve residual rms {:.3e} (field rms {:.1})",
        rms(&r),
        rms(&b)
    );
    for w in &worlds[..worlds.len() - 1] {
        let g = GeodesicGrid::new(w.grid.descriptor().level).unwrap();
        let actual = values(w);
        let predicted = CellMeans::new(&fg, &g).mean(&x);
        let via_record = CellMeans::new(&fg, &g).mean(&b);
        let d: Vec<f64> = actual.iter().zip(&predicted).map(|(a, p)| a - p).collect();
        let e: Vec<f64> = actual.iter().zip(&via_record).map(|(a, p)| a - p).collect();
        println!(
            "level {}: record - C·v rms {:.3} m; record - C·(finest record) rms {:.1} m; field rms {:.1}",
            g.level(),
            rms(&d),
            rms(&e),
            rms(&actual)
        );
    }
}

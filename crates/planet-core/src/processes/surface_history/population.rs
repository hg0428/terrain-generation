//! The impact population: Neukum (2001) lunar production function and
//! chronology, drawn per size bin so that every crater is the same whatever
//! the grid level or smallest size.

use crate::config::YEAR_S;
use crate::math::{Vec3, det};
use crate::rng::{SplitMix64, derive_seed};

pub(crate) const GYR: f64 = 1.0e9 * YEAR_S;

/// Neukum (2001) production function coefficients a1..a11 (a0 is replaced by
/// the chronology's N(1)).
const NPF: [f64; 11] = [
    -3.557528, 0.781027, 1.021521, -0.156012, -0.444058, 0.019977, 0.086850, -0.005874, -0.006809,
    8.25e-4, 5.54e-5,
];
/// Upper end of the production function's fitted range (km).
pub(crate) const NPF_MAX_KM: f64 = 300.0;
pub(crate) const NPF_MIN_KM: f64 = 0.01;

/// Cumulative N(≥D)/N(1) of the production function, D in km.
pub fn npf_relative(d_km: f64) -> f64 {
    let poly = |d: f64| {
        let x = det::log10(d);
        let mut sum = 0.0;
        let mut xn = 1.0;
        for a in NPF {
            xn *= x;
            sum += a * xn;
        }
        det::pow(10.0, sum)
    };
    if d_km <= NPF_MAX_KM {
        poly(d_km)
    } else {
        // Power law with the function's local slope at 300 km.
        let s = (det::log10(poly(NPF_MAX_KM)) - det::log10(poly(NPF_MAX_KM * 0.99)))
            / det::log10(1.0 / 0.99);
        poly(NPF_MAX_KM) * det::pow(d_km / NPF_MAX_KM, s)
    }
}

/// Neukum (2001) chronology: N(≥1 km) per km² accumulated over `t_gyr`.
pub fn n1(t_gyr: f64) -> f64 {
    5.44e-14 * (det::exp(6.93 * t_gyr) - 1.0) + 8.38e-4 * t_gyr
}

/// Age (Gyr) at which the chronology reaches `target` (bisection on [0, t_max]).
pub(crate) fn inverse_n1(target: f64, t_max: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, t_max);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if n1(mid) < target { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// Poisson deviate: exact (Knuth) for small means, normal approximation above 30.
pub(crate) fn poisson(rng: &mut SplitMix64, lambda: f64) -> u64 {
    if lambda <= 0.0 {
        return 0;
    }
    if lambda < 30.0 {
        let limit = det::exp(-lambda);
        let mut k = 0;
        let mut prod = rng.next_f64();
        while prod > limit {
            k += 1;
            prod *= rng.next_f64();
        }
        k
    } else {
        (lambda + lambda.sqrt() * rng.gaussian()).round().max(0.0) as u64
    }
}

/// One impact.
#[derive(Debug, Clone)]
pub struct Crater {
    pub center: Vec3,
    pub diameter_m: f64,
    pub age_s: f64,
    /// Size bin and index within it: a stable identity, and the seed of the
    /// crater's own random choices (ray directions).
    pub bin: i32,
    pub index: u32,
}

impl Crater {
    pub fn seed(&self, stage_seed: u64) -> u64 {
        derive_seed(stage_seed, &format!("crater-{}-{}", self.bin, self.index))
    }
}

/// What to draw.
#[derive(Debug, Clone, Copy)]
pub struct PopulationSpec {
    pub body_radius_m: f64,
    /// Impact flux relative to the Moon's.
    pub flux_scale: f64,
    pub min_diameter_m: f64,
    pub max_diameter_m: f64,
    pub bins_per_octave: u32,
    /// Craters are drawn over the last `duration_s`.
    pub duration_s: f64,
}

/// Draw the population, before any surface-age filtering.
pub fn draw(seed: u64, spec: &PopulationSpec) -> Vec<Crater> {
    let r = spec.body_radius_m;
    let area_km2 = 4.0 * crate::math::PI * r * r / 1.0e6;
    let bpo = spec.bins_per_octave as f64;
    let edge = |k: i32| det::pow(2.0, k as f64 / bpo); // m
    let k_min = (bpo * det::log2(spec.min_diameter_m.max(NPF_MIN_KM * 1000.0))).floor() as i32;
    let k_max = (bpo * det::log2(spec.max_diameter_m)).ceil() as i32;
    let t_gyr = spec.duration_s / GYR;
    let n1_t = n1(t_gyr);
    let mut out = Vec::new();
    for k in k_min..k_max {
        let (lo, hi) = (edge(k), edge(k + 1).min(spec.max_diameter_m));
        if hi <= lo {
            continue;
        }
        let (n_lo, n_hi) = (npf_relative(lo / 1000.0), npf_relative(hi / 1000.0));
        let lambda = spec.flux_scale * n1_t * (n_lo - n_hi) * area_km2;
        let mut rng = SplitMix64::new(derive_seed(seed, &format!("crater-bin-{k}")));
        let count = poisson(&mut rng, lambda);
        // Local power-law slope within the bin for drawing diameters.
        let s = det::ln(n_hi / n_lo) / det::ln(hi / lo);
        for i in 0..count {
            let u = rng.next_f64();
            let d = if s.abs() < 1e-9 {
                lo * det::pow(hi / lo, u)
            } else {
                let (a, b) = (det::pow(lo, s), det::pow(hi, s));
                det::pow(a - u * (a - b), 1.0 / s)
            };
            let center = rng.unit_vector();
            let age_gyr = inverse_n1(rng.next_f64() * n1_t, t_gyr);
            if d >= spec.min_diameter_m {
                out.push(Crater {
                    center,
                    diameter_m: d,
                    age_s: age_gyr * GYR,
                    bin: k,
                    index: i as u32,
                });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn production_function_anchors() {
        // N(≥1 km)/N(1) = 1 by construction, and a0 = log10 N1(1 Gyr) = −3.0768.
        assert!((npf_relative(1.0) - 1.0).abs() < 1e-12);
        assert!((det::log10(n1(1.0)) + 3.0768).abs() < 2e-3);
        let mut prev = f64::INFINITY;
        for i in 0..60 {
            let d = 0.01 * 1.25f64.powi(i);
            let v = npf_relative(d);
            assert!(v < prev, "not decreasing at {d} km");
            prev = v;
        }
        let a = npf_relative(NPF_MAX_KM * (1.0 - 1e-9));
        let b = npf_relative(NPF_MAX_KM * (1.0 + 1e-9));
        assert!((a / b - 1.0).abs() < 1e-6);
    }

    #[test]
    fn chronology_inverts() {
        for t in [0.1, 1.0, 3.5, 4.1] {
            assert!((inverse_n1(n1(t), 4.2) - t).abs() < 1e-9);
        }
    }

    #[test]
    fn population_follows_the_production_function() {
        let r = 1.7374e6;
        let t = 3.9 * GYR;
        let spec = PopulationSpec {
            body_radius_m: r,
            flux_scale: 1.0,
            min_diameter_m: 20e3,
            max_diameter_m: 1.5 * r,
            bins_per_octave: 4,
            duration_s: t,
        };
        let craters = draw(7, &spec);
        let area_km2 = 4.0 * crate::math::PI * r * r / 1e6;
        // Cumulative counts against N(≥D, t) · area, within 4 Poisson σ.
        for d_km in [20.0, 40.0, 100.0, 300.0] {
            let expected = n1(3.9) * npf_relative(d_km) * area_km2;
            let got = craters
                .iter()
                .filter(|c| c.diameter_m >= d_km * 1000.0)
                .count() as f64;
            assert!(
                (got - expected).abs() < 4.0 * expected.sqrt() + 1.0,
                "D ≥ {d_km} km: {got} craters, expected {expected:.1}"
            );
        }
        assert!(craters.iter().all(|c| c.age_s > 0.0 && c.age_s <= t));
        let old = craters.iter().filter(|c| c.age_s > 3.5 * GYR).count();
        assert!(old as f64 > 0.8 * craters.len() as f64);
        // The same craters are drawn whatever the smallest size.
        let fewer = draw(
            7,
            &PopulationSpec {
                min_diameter_m: 60e3,
                ..spec
            },
        );
        let key = |c: &Crater| (c.diameter_m.to_bits(), c.age_s.to_bits());
        let all: std::collections::BTreeSet<_> = craters.iter().map(key).collect();
        assert!(fewer.iter().all(|c| all.contains(&key(c))));
    }
}

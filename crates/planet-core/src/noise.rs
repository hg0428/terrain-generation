//! Deterministic 3D gradient noise.
//!
//! Sampling noise in 3D at points on the sphere is what makes procedural detail
//! seamless: there is no 2D parameterization, hence no seams or pole pinching.
//!
//! [`GradientNoise3`] is Ken Perlin's "improved noise" (SIGGRAPH 2002): quintic
//! fade curve and the 12 cube-edge gradient directions, with the permutation
//! table shuffled from a seed by [`SplitMix64`]. All arithmetic is f64 basic
//! operations, so results are bit-identical on every IEEE 754 platform.
//!
//! These functions are *building blocks*. In milestone 1 they only feed the
//! placeholder test-field process; later milestones use them for conditioned
//! detail synthesis.

use crate::math::Vec3;
use crate::rng::SplitMix64;
use serde::{Deserialize, Serialize};

/// Seeded 3D gradient noise with output in approximately [-1, 1].
#[derive(Clone)]
pub struct GradientNoise3 {
    perm: [u8; 512],
}

impl std::fmt::Debug for GradientNoise3 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("GradientNoise3").finish_non_exhaustive()
    }
}

impl GradientNoise3 {
    pub fn new(seed: u64) -> Self {
        let mut p: [u8; 256] = std::array::from_fn(|i| i as u8);
        let mut rng = SplitMix64::new(seed);
        // Fisher–Yates shuffle.
        for i in (1..256usize).rev() {
            let j = rng.below(i as u64 + 1) as usize;
            p.swap(i, j);
        }
        let mut perm = [0u8; 512];
        for i in 0..512 {
            perm[i] = p[i & 255];
        }
        Self { perm }
    }

    /// Noise value at `p`. Continuous with continuous first and second derivatives.
    pub fn sample(&self, p: Vec3) -> f64 {
        let (xf, yf, zf) = (p.x.floor(), p.y.floor(), p.z.floor());
        // Wrap the integer lattice coordinates into the 256-periodic table.
        // `rem_euclid` on i64 keeps negative coordinates correct.
        let xi = (xf as i64).rem_euclid(256) as usize;
        let yi = (yf as i64).rem_euclid(256) as usize;
        let zi = (zf as i64).rem_euclid(256) as usize;
        let (x, y, z) = (p.x - xf, p.y - yf, p.z - zf);
        let (u, v, w) = (fade(x), fade(y), fade(z));

        let pm = &self.perm;
        let a = pm[xi] as usize + yi;
        let aa = pm[a] as usize + zi;
        let ab = pm[a + 1] as usize + zi;
        let b = pm[xi + 1] as usize + yi;
        let ba = pm[b] as usize + zi;
        let bb = pm[b + 1] as usize + zi;

        lerp(
            w,
            lerp(
                v,
                lerp(u, grad(pm[aa], x, y, z), grad(pm[ba], x - 1.0, y, z)),
                lerp(
                    u,
                    grad(pm[ab], x, y - 1.0, z),
                    grad(pm[bb], x - 1.0, y - 1.0, z),
                ),
            ),
            lerp(
                v,
                lerp(
                    u,
                    grad(pm[aa + 1], x, y, z - 1.0),
                    grad(pm[ba + 1], x - 1.0, y, z - 1.0),
                ),
                lerp(
                    u,
                    grad(pm[ab + 1], x, y - 1.0, z - 1.0),
                    grad(pm[bb + 1], x - 1.0, y - 1.0, z - 1.0),
                ),
            ),
        )
    }
}

#[inline]
fn fade(t: f64) -> f64 {
    t * t * t * (t * (t * 6.0 - 15.0) + 10.0)
}

#[inline]
fn lerp(t: f64, a: f64, b: f64) -> f64 {
    a + t * (b - a)
}

#[inline]
fn grad(hash: u8, x: f64, y: f64, z: f64) -> f64 {
    // Perlin's 12 edge gradients (with 4 repeated to fill 16 slots).
    match hash & 15 {
        0 => x + y,
        1 => -x + y,
        2 => x - y,
        3 => -x - y,
        4 => x + z,
        5 => -x + z,
        6 => x - z,
        7 => -x - z,
        8 => y + z,
        9 => -y + z,
        10 => y - z,
        11 => -y - z,
        12 => x + y,
        13 => -y + z,
        14 => -x + y,
        _ => -y - z,
    }
}

/// Parameters for fractal Brownian motion (sum of noise octaves).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FbmParams {
    /// Number of octaves (≥ 1).
    pub octaves: u32,
    /// Base frequency, in cycles per unit length of the sampling space.
    pub frequency: f64,
    /// Frequency multiplier per octave (typically ≈ 2).
    pub lacunarity: f64,
    /// Amplitude multiplier per octave (typically ≈ 0.5).
    pub gain: f64,
}

impl Default for FbmParams {
    fn default() -> Self {
        Self {
            octaves: 8,
            frequency: 1.0,
            lacunarity: 2.0,
            gain: 0.5,
        }
    }
}

/// Fractal Brownian motion: a fixed-order sum of octaves of [`GradientNoise3`],
/// each octave with its own permutation table so octaves are decorrelated.
#[derive(Debug, Clone)]
pub struct Fbm3 {
    octaves: Vec<GradientNoise3>,
    params: FbmParams,
    norm: f64,
}

impl Fbm3 {
    pub fn new(seed: u64, params: FbmParams) -> Self {
        assert!(params.octaves >= 1, "fBm needs at least one octave");
        let octaves = (0..params.octaves)
            .map(|i| GradientNoise3::new(crate::rng::derive_seed(seed, &format!("fbm-octave-{i}"))))
            .collect();
        // Normalize so the theoretical amplitude sum is 1.
        let mut amp = 1.0;
        let mut total = 0.0;
        for _ in 0..params.octaves {
            total += amp;
            amp *= params.gain;
        }
        Self {
            octaves,
            params,
            norm: 1.0 / total,
        }
    }

    /// Value in approximately [-1, 1].
    pub fn sample(&self, p: Vec3) -> f64 {
        let mut freq = self.params.frequency;
        let mut amp = 1.0;
        let mut sum = 0.0;
        for n in &self.octaves {
            sum += amp * n.sample(p * freq);
            freq *= self.params.lacunarity;
            amp *= self.params.gain;
        }
        sum * self.norm
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deterministic_and_seed_sensitive() {
        let a = GradientNoise3::new(1);
        let b = GradientNoise3::new(1);
        let c = GradientNoise3::new(2);
        let p = Vec3::new(0.3, -1.7, 2.25);
        assert_eq!(a.sample(p).to_bits(), b.sample(p).to_bits());
        assert_ne!(a.sample(p), c.sample(p));
    }

    #[test]
    fn zero_at_lattice_points_and_bounded() {
        let n = GradientNoise3::new(99);
        assert_eq!(n.sample(Vec3::new(3.0, -2.0, 7.0)), 0.0);
        let mut rng = SplitMix64::new(5);
        for _ in 0..100_000 {
            let p = Vec3::new(
                rng.range_f64(-300.0, 300.0),
                rng.range_f64(-300.0, 300.0),
                rng.range_f64(-300.0, 300.0),
            );
            let v = n.sample(p);
            assert!(v.is_finite() && v.abs() <= 1.1, "noise out of range: {v}");
        }
    }

    #[test]
    fn continuous() {
        let n = GradientNoise3::new(3);
        let p = Vec3::new(1.234, 5.678, -9.1011);
        let e = 1e-7;
        let d = (n.sample(p + Vec3::new(e, e, e)) - n.sample(p)).abs();
        assert!(d < 1e-5);
    }

    #[test]
    fn fbm_bounded() {
        let f = Fbm3::new(11, FbmParams::default());
        let mut rng = SplitMix64::new(6);
        for _ in 0..20_000 {
            let p = Vec3::new(rng.next_f64(), rng.next_f64(), rng.next_f64()) * 4.0;
            assert!(f.sample(p).abs() <= 1.1);
        }
    }
}

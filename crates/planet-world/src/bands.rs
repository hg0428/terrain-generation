//! Detail bands (design §5.2): one gradient-noise lattice per octave, keyed by exact integer
//! lattice coordinates.
//!
//! Each band is 3D gradient noise (Perlin 2002, "improved noise": quintic fade, 16 edge
//! gradients) on a cubic lattice in the body frame with spacing 2^exp m. Lattice keys come from
//! [`BodyPoint::lattice`], an exact shift, and gradients from [`lattice_hash`], so a band's
//! value at a point depends only on the point, the seed and the band: never on the query.
//!
//! Gradient noise is only approximately band-limited, and a 2D slice of a 3D field less so
//! (Cook & DeRose 2005). Footprint filtering therefore uses a nominal wavelength per band
//! ([`WAVELENGTH_PER_SPACING`]), calibrated by measurement; the coarse-equals-mean tests
//! report how well that holds.

use crate::hash::{band_seed, lattice_hash, pcg4d};
use crate::point::BodyPoint;

/// The 16 gradients of improved noise (12 cube edges, 4 repeated).
const GRADS: [[f64; 3]; 16] = [
    [1.0, 1.0, 0.0],
    [-1.0, 1.0, 0.0],
    [1.0, -1.0, 0.0],
    [-1.0, -1.0, 0.0],
    [1.0, 0.0, 1.0],
    [-1.0, 0.0, 1.0],
    [1.0, 0.0, -1.0],
    [-1.0, 0.0, -1.0],
    [0.0, 1.0, 1.0],
    [0.0, -1.0, 1.0],
    [0.0, 1.0, -1.0],
    [0.0, -1.0, -1.0],
    [1.0, 1.0, 0.0],
    [0.0, -1.0, 1.0],
    [-1.0, 1.0, 0.0],
    [0.0, -1.0, -1.0],
];

/// Provable bound on |noise|: corner weights are non-negative and sum to 1, and each corner
/// term g·d has two unit components of g against components of d in [−1, 1].
pub const NOISE_BOUND: f64 = 2.0;
/// Standard deviation of the noise over the lattice (measured; checked by a test).
pub const NOISE_STD: f64 = 0.2699;
/// Standard deviation of one component of the noise gradient, per lattice spacing
/// (measured; checked by a test).
pub const NOISE_GRAD_STD: f64 = 0.7049;
/// Footprints (Gaussian σ in lattice spacings) at which [`TRANSFER`] is tabulated.
pub const TRANSFER_X: [f64; 12] = [
    0.03125,
    0.0625,
    0.125,
    0.176_776_695_296_636_87,
    0.25,
    0.353_553_390_593_273_73,
    0.5,
    0.707_106_781_186_547_6,
    1.0,
    1.414_213_562_373_095_1,
    2.0,
    2.828_427_124_746_190_3,
];
/// Regression transfer of a band's value: cov(blurred, original) / var(original) under a
/// Gaussian footprint of σ = [`TRANSFER_X`] spacings, measured on planar slices of random
/// orientation (`calibrate_transfer`). Scaling a band by β minimises the pointwise error
/// against the true footprint mean. The error left per band has variance T² − β², with
/// T the RMS transfer: about 0.27σ at x = 0.5 and 0.18σ at x = 1, because gradient noise
/// is not band-limited on a 2D slice. Measured to about ±0.005.
pub const VALUE_BETA: [f64; 12] = [
    0.9931, 0.9800, 0.9027, 0.8221, 0.6866, 0.5121, 0.3183, 0.1792, 0.0875, 0.0435, 0.0217, 0.0124,
];
/// The same for one tangential component of the gradient.
pub const GRADIENT_BETA: [f64; 12] = [
    0.9912, 0.9565, 0.8417, 0.7184, 0.5302, 0.3263, 0.1456, 0.0507, 0.0137, 0.0033, 0.0008, 0.0002,
];
/// Beyond this footprint (in spacings) a band is not evaluated: β is tapered to 0 from
/// [`TAPER_FROM`] so the value stays continuous in footprint.
pub const CUTOFF_X: f64 = 2.828_427_124_746_190_3;
const TAPER_FROM: f64 = 2.0;

fn table(t: &[f64; 12], x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if x >= CUTOFF_X {
        return 0.0;
    }
    let x0 = TRANSFER_X[0];
    let base = if x < x0 {
        1.0 - (1.0 - t[0]) * (x / x0) * (x / x0)
    } else {
        // Points: 2^-5 and 2^-4, then half octaves from 2^-3 to 2^1.5.
        let l = libm::log2(x);
        let pos = if l < -3.0 {
            l + 5.0
        } else {
            2.0 + 2.0 * (l + 3.0)
        };
        let k = (pos.floor() as usize).min(t.len() - 2);
        let f = pos - k as f64;
        t[k] * (1.0 - f) + t[k + 1] * f
    };
    let taper = if x > TAPER_FROM {
        let s = ((CUTOFF_X - x) / (CUTOFF_X - TAPER_FROM)).clamp(0.0, 1.0);
        s * s * (3.0 - 2.0 * s)
    } else {
        1.0
    };
    base * taper
}

/// Value transfer β at a footprint of `x` spacings.
pub fn value_beta(x: f64) -> f64 {
    table(&VALUE_BETA, x)
}

/// Gradient transfer β at a footprint of `x` spacings.
pub fn gradient_beta(x: f64) -> f64 {
    table(&GRADIENT_BETA, x)
}

#[inline]
fn fade(t: f64) -> (f64, f64) {
    let t2 = t * t;
    (
        t2 * t * (t * (t * 6.0 - 15.0) + 10.0),
        30.0 * t2 * (t - 1.0) * (t - 1.0),
    )
}

/// Gradient noise of one band at lattice cell `i` and position `f` ∈ [0,1)³ inside it.
/// Returns the value and its gradient in lattice units, in the body frame.
#[inline]
pub fn gradient_noise(seed: u32, offset: [u32; 3], i: [i64; 3], f: [f64; 3]) -> (f64, [f64; 3]) {
    let (u, du) = fade(f[0]);
    let (v, dv) = fade(f[1]);
    let (w, dw) = fade(f[2]);
    let mut val = 0.0;
    let mut grad = [0.0; 3];
    for c in 0..8u32 {
        let (cx, cy, cz) = (c & 1, (c >> 1) & 1, (c >> 2) & 1);
        let ix = (i[0] as u32).wrapping_add(cx).wrapping_add(offset[0]);
        let iy = (i[1] as u32).wrapping_add(cy).wrapping_add(offset[1]);
        let iz = (i[2] as u32).wrapping_add(cz).wrapping_add(offset[2]);
        let g = GRADS[(lattice_hash(seed, ix, iy, iz) >> 28) as usize];
        let d = [f[0] - cx as f64, f[1] - cy as f64, f[2] - cz as f64];
        let dot = g[0] * d[0] + g[1] * d[1] + g[2] * d[2];
        let (wx, dwx) = if cx == 1 { (u, du) } else { (1.0 - u, -du) };
        let (wy, dwy) = if cy == 1 { (v, dv) } else { (1.0 - v, -dv) };
        let (wz, dwz) = if cz == 1 { (w, dw) } else { (1.0 - w, -dw) };
        let wt = wx * wy * wz;
        val += wt * dot;
        grad[0] += dwx * wy * wz * dot + wt * g[0];
        grad[1] += wx * dwy * wz * dot + wt * g[1];
        grad[2] += wx * wy * dwz * dot + wt * g[2];
    }
    (val, grad)
}

/// One octave.
#[derive(Debug, Clone, Copy)]
pub struct Band {
    /// Lattice spacing is 2^exp m.
    pub exp: i32,
    pub spacing_m: f64,
    seed: u32,
    offset: [u32; 3],
    /// Amplitude relative to the top band (standard deviation ratio).
    pub rel_amplitude: f64,
}

impl Band {
    /// Normalised noise (unit standard deviation) and its gradient per metre, body frame.
    #[inline]
    pub fn eval(&self, p: BodyPoint) -> (f64, [f64; 3]) {
        let (i, f) = p.lattice(self.exp);
        let (n, g) = gradient_noise(self.seed, self.offset, i, f);
        let s = 1.0 / (NOISE_STD * self.spacing_m);
        (n / NOISE_STD, [g[0] * s, g[1] * s, g[2] * s])
    }
}

/// The octaves of one quantity, coarsest first.
#[derive(Debug, Clone)]
pub struct BandSet {
    pub bands: Vec<Band>,
    pub hurst: f64,
}

impl BandSet {
    /// Octaves from spacing 2^`top_exp` m down to 2^`finest_exp` m. Amplitude falls by
    /// 2^−`hurst` per octave (a self-affine surface with Hurst exponent `hurst`).
    pub fn new(seed: u64, tag: u32, top_exp: i32, finest_exp: i32, hurst: f64) -> Self {
        let bands = (finest_exp..=top_exp)
            .rev()
            .map(|exp| {
                let s = band_seed(seed, tag, exp);
                let o = pcg4d([s, 0x6f66_6673, 0x6574_0000, exp as u32]);
                let spacing_m = libm::exp2(exp as f64);
                Band {
                    exp,
                    spacing_m,
                    seed: s,
                    offset: [o[0], o[1], o[2]],
                    rel_amplitude: libm::exp2(hurst * (exp - top_exp) as f64),
                }
            })
            .collect();
        Self { bands, hurst }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(state: &mut u64) -> f64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*state >> 11) as f64 / (1u64 << 53) as f64
    }

    // Measures the normalisation constants; a change to the noise that breaks them fails here.
    #[test]
    fn normalisation_constants_match_measurement() {
        let mut st = 7u64;
        let (mut s2, mut g2, mut max) = (0.0, 0.0, 0.0f64);
        let n = 400_000;
        for _ in 0..n {
            let i = [
                (lcg(&mut st) * 1e6) as i64 - 500_000,
                (lcg(&mut st) * 1e6) as i64,
                -((lcg(&mut st) * 1e6) as i64),
            ];
            let f = [lcg(&mut st), lcg(&mut st), lcg(&mut st)];
            let (v, g) = gradient_noise(0x1234_5678, [0; 3], i, f);
            s2 += v * v;
            g2 += (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) / 3.0;
            max = max.max(v.abs());
        }
        let std = (s2 / n as f64).sqrt();
        let gstd = (g2 / n as f64).sqrt();
        println!("noise std {std:.4}, gradient std {gstd:.4}, max {max:.4}");
        assert!((std / NOISE_STD - 1.0).abs() < 0.01, "std {std}");
        assert!(
            (gstd / NOISE_GRAD_STD - 1.0).abs() < 0.01,
            "grad std {gstd}"
        );
        assert!(max <= NOISE_BOUND);
    }

    // Calibration of TRANSFER: the measured attenuation of a band's standard deviation by a
    // Gaussian footprint of σ = x spacings on planar slices of random orientation, for the value
    // and for one tangential gradient component. Run with --ignored --nocapture.
    #[test]
    #[ignore]
    fn calibrate_transfer() {
        let m = 640usize;
        let mut st = 99u64;
        for &x in &TRANSFER_X {
            let step = (x / 3.0).min(0.05);
            let r = (4.0 * x / step).ceil() as isize;
            let ker: Vec<f64> = (-r..=r)
                .map(|k| (-(k as f64 * step).powi(2) / (2.0 * x * x)).exp())
                .collect();
            let ks: f64 = ker.iter().sum();
            let (mut tv, mut tg, mut bv, mut bg) = (0.0, 0.0, 0.0, 0.0);
            let planes = 6;
            for _ in 0..planes {
                // Random orthonormal basis (u, v) of the plane.
                let mut rv = || lcg(&mut st) * 2.0 - 1.0;
                let a = [rv(), rv(), rv()];
                let b = [rv(), rv(), rv()];
                let na = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                let u = [a[0] / na, a[1] / na, a[2] / na];
                let d = b[0] * u[0] + b[1] * u[1] + b[2] * u[2];
                let w = [b[0] - d * u[0], b[1] - d * u[1], b[2] - d * u[2]];
                let nw = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
                let v = [w[0] / nw, w[1] / nw, w[2] / nw];
                let o = [rv() * 1000.0, rv() * 1000.0, rv() * 1000.0];
                let mut val = vec![0.0; m * m];
                let mut gu = vec![0.0; m * m];
                for k in 0..m * m {
                    let (s1, s2) = ((k % m) as f64 * step, (k / m) as f64 * step);
                    let p = [
                        o[0] + s1 * u[0] + s2 * v[0],
                        o[1] + s1 * u[1] + s2 * v[1],
                        o[2] + s1 * u[2] + s2 * v[2],
                    ];
                    let i = [
                        p[0].floor() as i64,
                        p[1].floor() as i64,
                        p[2].floor() as i64,
                    ];
                    let f = [p[0] - i[0] as f64, p[1] - i[1] as f64, p[2] - i[2] as f64];
                    let (n, g) = gradient_noise(42, [0; 3], i, f);
                    val[k] = n;
                    gu[k] = g[0] * u[0] + g[1] * u[1] + g[2] * u[2];
                }
                let ratio = |field: &[f64]| {
                    let var0 = field.iter().map(|v| v * v).sum::<f64>() / field.len() as f64;
                    let mut tmp = vec![0.0; m * m];
                    let ru = r as usize;
                    for y in 0..m {
                        for xx in ru..m - ru {
                            let mut s = 0.0;
                            for (k, w) in ker.iter().enumerate() {
                                s += w * field[y * m + xx + k - ru];
                            }
                            tmp[y * m + xx] = s / ks;
                        }
                    }
                    let (mut s2, mut cov, mut cnt) = (0.0, 0.0, 0.0);
                    for y in ru..m - ru {
                        for xx in ru..m - ru {
                            let mut s = 0.0;
                            for (k, w) in ker.iter().enumerate() {
                                s += w * tmp[(y + k - ru) * m + xx];
                            }
                            s2 += (s / ks) * (s / ks);
                            cov += (s / ks) * field[y * m + xx];
                            cnt += 1.0;
                        }
                    }
                    (s2 / cnt / var0, cov / cnt / var0)
                };
                let (a, b) = ratio(&val);
                tv += a;
                bv += b;
                let (a, b) = ratio(&gu);
                tg += a;
                bg += b;
            }
            let k = planes as f64;
            println!(
                "x {x:.4}: value T {:.4} beta {:.4}, gradient T {:.4} beta {:.4}",
                (tv / k).sqrt(),
                bv / k,
                (tg / k).sqrt(),
                bg / k
            );
        }
    }

    #[test]
    fn analytic_gradient_matches_finite_differences() {
        let i = [3, -4, 5];
        let f = [0.3, 0.71, 0.05];
        let (_, g) = gradient_noise(99, [1, 2, 3], i, f);
        for a in 0..3 {
            let mut fp = f;
            let mut fm = f;
            fp[a] += 1e-6;
            fm[a] -= 1e-6;
            let d = (gradient_noise(99, [1, 2, 3], i, fp).0
                - gradient_noise(99, [1, 2, 3], i, fm).0)
                / 2e-6;
            assert!((d - g[a]).abs() < 1e-6, "axis {a}: {d} vs {}", g[a]);
        }
    }

    #[test]
    fn transfer_tables_interpolate_through_their_points() {
        for (k, &x) in TRANSFER_X.iter().enumerate().take(10) {
            assert!((value_beta(x) - VALUE_BETA[k]).abs() < 1e-9, "x {x}");
        }
        assert_eq!(value_beta(0.0), 1.0);
        assert_eq!(value_beta(CUTOFF_X), 0.0);
        let mut prev = 1.0;
        for i in 1..400 {
            let b = value_beta(i as f64 * 0.01);
            assert!(b <= prev + 1e-12);
            prev = b;
        }
    }

    #[test]
    fn noise_is_continuous_across_lattice_cells() {
        let a = gradient_noise(5, [0; 3], [0, 0, 0], [1.0 - 1e-12, 0.4, 0.6]).0;
        let b = gradient_noise(5, [0; 3], [1, 0, 0], [0.0, 0.4, 0.6]).0;
        assert!((a - b).abs() < 1e-9);
    }
}

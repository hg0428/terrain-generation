//! Deterministic f64 vector math.
//!
//! Determinism rule: the four basic operations and `sqrt` are exactly rounded by
//! IEEE 754 on every platform, so they are used directly. Every transcendental
//! function (sin, cos, atan2, acos, exp, ln, pow, ...) goes through the pure-Rust
//! [`libm`] crate instead of `f64::sin` & co., because the platform C math
//! library differs between macOS, Linux and Windows. The [`det`] module is the
//! only place transcendental functions should be called from.
//!
//! Coordinate convention (used across the whole engine):
//! - Planet-centred, right-handed Cartesian frame.
//! - `+z` points along the rotation axis to the geographic north pole.
//! - `+x` points through latitude 0, longitude 0.
//! - `+y` points through latitude 0, longitude +90° (east).
//! - Latitude in [-π/2, π/2], longitude in (-π, π], both in radians internally.

use serde::{Deserialize, Serialize};
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// Deterministic transcendental functions (pure-Rust `libm`).
pub mod det {
    #[inline]
    pub fn sin(x: f64) -> f64 {
        libm::sin(x)
    }
    #[inline]
    pub fn cos(x: f64) -> f64 {
        libm::cos(x)
    }
    #[inline]
    pub fn tan(x: f64) -> f64 {
        libm::tan(x)
    }
    #[inline]
    pub fn asin(x: f64) -> f64 {
        libm::asin(x.clamp(-1.0, 1.0))
    }
    #[inline]
    pub fn acos(x: f64) -> f64 {
        libm::acos(x.clamp(-1.0, 1.0))
    }
    #[inline]
    pub fn atan(x: f64) -> f64 {
        libm::atan(x)
    }
    #[inline]
    pub fn atan2(y: f64, x: f64) -> f64 {
        libm::atan2(y, x)
    }
    #[inline]
    pub fn exp(x: f64) -> f64 {
        libm::exp(x)
    }
    #[inline]
    pub fn ln(x: f64) -> f64 {
        libm::log(x)
    }
    #[inline]
    pub fn log10(x: f64) -> f64 {
        libm::log10(x)
    }
    pub fn log2(x: f64) -> f64 {
        libm::log2(x)
    }
    #[inline]
    pub fn cbrt(x: f64) -> f64 {
        libm::cbrt(x)
    }
    pub fn pow(x: f64, y: f64) -> f64 {
        libm::pow(x, y)
    }
    #[inline]
    pub fn floor(x: f64) -> f64 {
        libm::floor(x)
    }
}

pub const PI: f64 = std::f64::consts::PI;
pub const TAU: f64 = std::f64::consts::TAU;

/// A 3D vector of `f64`.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Vec3 = Vec3 {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };
    pub const X: Vec3 = Vec3 {
        x: 1.0,
        y: 0.0,
        z: 0.0,
    };
    pub const Y: Vec3 = Vec3 {
        x: 0.0,
        y: 1.0,
        z: 0.0,
    };
    pub const Z: Vec3 = Vec3 {
        x: 0.0,
        y: 0.0,
        z: 1.0,
    };

    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }
    #[inline]
    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    #[inline]
    pub fn cross(self, o: Vec3) -> Vec3 {
        Vec3::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    #[inline]
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }
    #[inline]
    pub fn length(self) -> f64 {
        self.length_squared().sqrt()
    }
    /// Unit vector in the same direction. Returns `None` for a zero (or non-finite) vector.
    #[inline]
    pub fn try_normalize(self) -> Option<Vec3> {
        let l = self.length();
        if l > 0.0 && l.is_finite() {
            Some(self / l)
        } else {
            None
        }
    }
    /// Unit vector in the same direction. Panics on a zero vector (a logic error).
    #[inline]
    pub fn normalize(self) -> Vec3 {
        self.try_normalize()
            .expect("cannot normalize a zero-length vector")
    }
    #[inline]
    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
    #[inline]
    pub fn from_array(a: [f64; 3]) -> Self {
        Self::new(a[0], a[1], a[2])
    }
    #[inline]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// Great-circle angle (radians) between two unit vectors, numerically stable for
    /// both tiny and near-antipodal angles: `atan2(|a×b|, a·b)`.
    #[inline]
    pub fn angle_to(self, o: Vec3) -> f64 {
        det::atan2(self.cross(o).length(), self.dot(o))
    }

    /// Latitude/longitude (radians) of a direction. The vector need not be unit length.
    /// Rotate by `angle` (radians, right-handed) about the unit vector `axis` (Rodrigues).
    pub fn rotate_about(self, axis: Vec3, angle: f64) -> Vec3 {
        let (s, c) = (det::sin(angle), det::cos(angle));
        self * c + axis.cross(self) * s + axis * (axis.dot(self) * (1.0 - c))
    }

    /// Component of `self` tangent to the unit sphere at the unit vector `p`.
    pub fn tangent_at(self, p: Vec3) -> Vec3 {
        self - p * self.dot(p)
    }

    pub fn to_lat_lon(self) -> LatLon {
        let horiz = (self.x * self.x + self.y * self.y).sqrt();
        LatLon {
            lat: det::atan2(self.z, horiz),
            lon: det::atan2(self.y, self.x),
        }
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    #[inline]
    fn add(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl AddAssign for Vec3 {
    #[inline]
    fn add_assign(&mut self, o: Vec3) {
        *self = *self + o;
    }
}
impl Sub for Vec3 {
    type Output = Vec3;
    #[inline]
    fn sub(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl SubAssign for Vec3 {
    #[inline]
    fn sub_assign(&mut self, o: Vec3) {
        *self = *self - o;
    }
}
impl Mul<f64> for Vec3 {
    type Output = Vec3;
    #[inline]
    fn mul(self, s: f64) -> Vec3 {
        Vec3::new(self.x * s, self.y * s, self.z * s)
    }
}
impl Mul<Vec3> for f64 {
    type Output = Vec3;
    #[inline]
    fn mul(self, v: Vec3) -> Vec3 {
        v * self
    }
}
impl Div<f64> for Vec3 {
    type Output = Vec3;
    #[inline]
    fn div(self, s: f64) -> Vec3 {
        Vec3::new(self.x / s, self.y / s, self.z / s)
    }
}
impl Neg for Vec3 {
    type Output = Vec3;
    #[inline]
    fn neg(self) -> Vec3 {
        Vec3::new(-self.x, -self.y, -self.z)
    }
}

/// Geographic coordinates in radians.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LatLon {
    pub lat: f64,
    pub lon: f64,
}

impl LatLon {
    pub fn from_degrees(lat_deg: f64, lon_deg: f64) -> Self {
        Self {
            lat: lat_deg.to_radians(),
            lon: lon_deg.to_radians(),
        }
    }
    pub fn to_degrees(self) -> (f64, f64) {
        (self.lat.to_degrees(), self.lon.to_degrees())
    }
    /// Unit vector for this location (see the module docs for the frame convention).
    pub fn to_unit_vector(self) -> Vec3 {
        let cl = det::cos(self.lat);
        Vec3::new(
            cl * det::cos(self.lon),
            cl * det::sin(self.lon),
            det::sin(self.lat),
        )
    }
}

/// Signed solid angle (steradians) of the spherical triangle with unit-vector corners
/// `a`, `b`, `c` (Van Oosterom & Strackee 1983). Positive when the corners are
/// counter-clockwise seen from outside the sphere.
pub fn spherical_triangle_solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let numerator = a.dot(b.cross(c));
    let denominator = 1.0 + a.dot(b) + b.dot(c) + c.dot(a);
    2.0 * det::atan2(numerator, denominator)
}

/// Compensated (Neumaier) summation with a fixed, sequential order.
///
/// Used for every reduction whose result is checked or hashed (conservation
/// integrals, statistics), so the result does not depend on thread count.
#[derive(Debug, Clone, Copy, Default)]
pub struct NeumaierSum {
    sum: f64,
    compensation: f64,
}

impl NeumaierSum {
    pub fn new() -> Self {
        Self::default()
    }
    #[inline]
    pub fn add(&mut self, x: f64) {
        let t = self.sum + x;
        if self.sum.abs() >= x.abs() {
            self.compensation += (self.sum - t) + x;
        } else {
            self.compensation += (x - t) + self.sum;
        }
        self.sum = t;
    }
    pub fn value(&self) -> f64 {
        self.sum + self.compensation
    }
}

/// Sum a sequence in order with Neumaier compensation.
pub fn stable_sum<I: IntoIterator<Item = f64>>(values: I) -> f64 {
    let mut s = NeumaierSum::new();
    for v in values {
        s.add(v);
    }
    s.value()
}

/// Kelvin function kei(x) for x ≥ 0, the shape of a thin elastic plate's
/// deflection under a point load (Hetényi 1946; Turcotte & Schubert,
/// *Geodynamics*). Power series (Abramowitz & Stegun 9.9.10–12) for x ≤ 8,
/// asymptotic expansion of K₀(x·e^{iπ/4}) beyond (A&S 9.7.2), whose
/// imaginary part is kei. kei(0) = −π/4.
pub fn kei(x: f64) -> f64 {
    assert!(x >= 0.0, "kei is defined here for x ≥ 0");
    if x == 0.0 {
        return -0.25 * PI;
    }
    if x <= 8.0 {
        let y = 0.25 * x * x;
        let euler_gamma = 0.577_215_664_901_532_9;
        let (mut ber, mut bei, mut tail) = (0.0, 0.0, 0.0);
        // Terms t_j = (−1)^⌊j/2⌋ y^j / (j!)², j = 0, 1, 2, …: even j go to
        // ber, odd j to bei and (with ψ(j + 1)) to the tail.
        let mut t = 1.0; // y^j / (j!)²
        let mut psi = -euler_gamma; // ψ(j + 1)
        for j in 0..60u32 {
            if j > 0 {
                t *= y / (j as f64 * j as f64);
                psi += 1.0 / j as f64;
            }
            let sign = if (j / 2) % 2 == 0 { 1.0 } else { -1.0 };
            if j % 2 == 0 {
                ber += sign * t;
            } else {
                bei += sign * t;
                tail += sign * psi * t;
            }
            if t < 1e-18 * (1.0 + ber.abs() + bei.abs()) && j > 4 {
                break;
            }
        }
        return -det::ln(0.5 * x) * bei - 0.25 * PI * ber + tail;
    }
    // K₀(z) ≈ √(π/2z)·e^{−z}·Σ a_k / z^k, a_k = (−1)^k ((2k−1)!!)² / (k!·8^k),
    // with z = x·e^{iπ/4}.
    let (c, s) = (det::cos(0.25 * PI), det::sin(0.25 * PI));
    let (zr, zi) = (x * c, x * s);
    // Σ a_k z^{−k}: z^{−1} = e^{−iπ/4}/x.
    let (mut sr, mut si) = (1.0, 0.0);
    let (mut tr, mut ti) = (1.0, 0.0);
    for k in 1..12u32 {
        let kf = k as f64;
        let f = -((2.0 * kf - 1.0) * (2.0 * kf - 1.0)) / (8.0 * kf * x);
        // t *= f · e^{−iπ/4}
        let (nr, ni) = (f * (tr * c + ti * s), f * (ti * c - tr * s));
        tr = nr;
        ti = ni;
        sr += tr;
        si += ti;
    }
    // √(π/2z) = √(π/2x)·e^{−iπ/8}; e^{−z} = e^{−zr}·e^{−i·zi}.
    let amp = (0.5 * PI / x).sqrt() * det::exp(-zr);
    let phase = -0.125 * PI - zi;
    let (pr, pi_) = (amp * det::cos(phase), amp * det::sin(phase));
    pr * si + pi_ * sr
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kei_matches_direct_integration() {
        // Im K₀(x·e^{iπ/4}) from ∫₀^∞ exp(−z·cosh t) dt, midpoint rule
        // with 4·10⁵ steps to t = 12 (computed for this test).
        let reference = [
            (0.1, -0.776850646536665),
            (0.5, -0.6715816950943585),
            (1.0, -0.49499463651873205),
            (2.0, -0.20240006776470612),
            (3.0, -0.051121884045985555),
            (4.0, 0.0021983992949726893),
            (5.0, 0.01118758650987013),
            (6.0, 0.007216491544425748),
            (8.0, 0.00036958395612595086),
        ];
        for (x, k) in reference {
            assert!((kei(x) - k).abs() < 1e-9, "kei({x}) = {} vs {k}", kei(x));
        }
        assert_eq!(kei(0.0), -0.25 * PI);
        // Continuous where the series hands over to the asymptotic form.
        assert!(
            (kei(8.0 - 1e-9) - kei(8.0 + 1e-9)).abs() < 1e-8,
            "{} vs {}",
            kei(8.0 - 1e-9),
            kei(8.0 + 1e-9)
        );
        // ∫₀^∞ x·kei(x) dx = −1 (a point load is fully compensated).
        let (mut s, h) = (0.0, 1e-3);
        for i in 0..30_000 {
            let x = (i as f64 + 0.5) * h;
            s += x * kei(x) * h;
        }
        assert!((s + 1.0).abs() < 1e-5, "∫x·kei = {s}");
    }

    #[test]
    fn lat_lon_roundtrip() {
        for &(lat, lon) in &[(0.0, 0.0), (45.0, 90.0), (-60.0, -120.0), (89.9, 179.0)] {
            let ll = LatLon::from_degrees(lat, lon);
            let back = ll.to_unit_vector().to_lat_lon();
            assert!((back.lat - ll.lat).abs() < 1e-12);
            assert!((back.lon - ll.lon).abs() < 1e-12);
        }
    }

    #[test]
    fn frame_convention() {
        let p = LatLon::from_degrees(0.0, 90.0).to_unit_vector();
        assert!((p - Vec3::Y).length() < 1e-15);
        let n = LatLon::from_degrees(90.0, 0.0).to_unit_vector();
        assert!((n - Vec3::Z).length() < 1e-15);
    }

    #[test]
    fn octant_solid_angle() {
        // One octant of the sphere is 4π/8 = π/2 steradians.
        let w = spherical_triangle_solid_angle(Vec3::X, Vec3::Y, Vec3::Z);
        assert!((w - PI / 2.0).abs() < 1e-14);
        // Reversed orientation gives the negative.
        let w2 = spherical_triangle_solid_angle(Vec3::X, Vec3::Z, Vec3::Y);
        assert!((w2 + PI / 2.0).abs() < 1e-14);
    }

    #[test]
    fn neumaier_beats_naive() {
        let vals = [1.0, 1e100, 1.0, -1e100];
        assert_eq!(stable_sum(vals), 2.0);
    }

    #[test]
    fn angle_small_and_large() {
        let a = Vec3::X;
        let b = Vec3::new(1.0, 1e-9, 0.0).normalize();
        assert!((a.angle_to(b) - 1e-9).abs() < 1e-20);
        assert!((a.angle_to(-a) - PI).abs() < 1e-15);
    }
}

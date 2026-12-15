//! Exact body-fixed positions (design rule 6).
//!
//! A [`BodyPoint`] is a 64-bit fixed-point position per axis in steps of 2⁻¹⁹ m, the same value
//! as the renderer's `GpuPos` (`hi·2³² + lo`). Because every band lattice has a spacing that is
//! a power of two of a metre, a lattice index is an arithmetic shift and the position inside a
//! lattice cell is an exact fraction: the same point always gives the same keys on any machine.

use planet_core::math::Vec3;

/// log2 of the step in metres.
pub const STEP_LOG2: i32 = -19;
/// Metres per step (2⁻¹⁹ m ≈ 1.9 µm).
pub const STEP_M: f64 = 1.0 / (1u64 << 19) as f64;
/// Largest accepted |coordinate| in steps (2⁶², as the renderer's `GpuPos`).
pub const LIMIT_STEPS: i64 = 1 << 62;

/// A body-fixed point. Surface queries use only its direction from the body centre.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BodyPoint {
    pub x: i64,
    pub y: i64,
    pub z: i64,
}

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum PointError {
    #[error("coordinate {0} is not finite")]
    NotFinite(f64),
    #[error("coordinate {0} m is beyond the fixed-point range")]
    OutOfRange(f64),
    #[error("the point is the body centre, which has no direction")]
    Centre,
}

fn steps(m: f64) -> Result<i64, PointError> {
    if !m.is_finite() {
        return Err(PointError::NotFinite(m));
    }
    // Scaling by a power of two is exact; `round` picks the nearest step.
    let s = (m / STEP_M).round();
    if s.abs() > LIMIT_STEPS as f64 {
        return Err(PointError::OutOfRange(m));
    }
    Ok(s as i64)
}

impl BodyPoint {
    /// The nearest representable point to a position in metres.
    pub fn from_metres(p: [f64; 3]) -> Result<Self, PointError> {
        Ok(Self {
            x: steps(p[0])?,
            y: steps(p[1])?,
            z: steps(p[2])?,
        })
    }

    /// From the renderer's `GpuPos` words: `hi·2³² + lo` per axis.
    pub fn from_gpu_words(hi: [i32; 3], lo: [u32; 3]) -> Self {
        let f = |h: i32, l: u32| ((h as i64) << 32) | l as i64;
        Self {
            x: f(hi[0], lo[0]),
            y: f(hi[1], lo[1]),
            z: f(hi[2], lo[2]),
        }
    }

    /// The renderer's `GpuPos` words.
    pub fn to_gpu_words(self) -> ([i32; 3], [u32; 3]) {
        let s = |v: i64| ((v >> 32) as i32, v as u32);
        let (a, b, c) = (s(self.x), s(self.y), s(self.z));
        ([a.0, b.0, c.0], [a.1, b.1, c.1])
    }

    /// The point at `radius_m` from the centre in direction `dir` (any non-zero length).
    pub fn on_sphere(dir: Vec3, radius_m: f64) -> Result<Self, PointError> {
        let d = dir.try_normalize().ok_or(PointError::Centre)?;
        Self::from_metres([d.x * radius_m, d.y * radius_m, d.z * radius_m])
    }

    /// Position in metres (exact while |coordinate| < 2⁵³ steps ≈ 17,000 km).
    pub fn to_metres(self) -> [f64; 3] {
        [
            self.x as f64 * STEP_M,
            self.y as f64 * STEP_M,
            self.z as f64 * STEP_M,
        ]
    }

    /// Unit direction from the body centre.
    pub fn direction(self) -> Result<Vec3, PointError> {
        Vec3::new(self.x as f64, self.y as f64, self.z as f64)
            .try_normalize()
            .ok_or(PointError::Centre)
    }

    /// Index of the lattice cell containing this point for a lattice of spacing 2^`exp` m,
    /// and the exact position inside it in [0, 1) per axis. An arithmetic shift floors
    /// correctly for negative coordinates.
    #[inline]
    pub fn lattice(self, exp: i32) -> ([i64; 3], [f64; 3]) {
        let shift = (exp - STEP_LOG2) as u32;
        let mask = (1i64 << shift) - 1;
        let inv = 1.0 / (1u64 << shift) as f64;
        let c = [self.x, self.y, self.z];
        let i = [c[0] >> shift, c[1] >> shift, c[2] >> shift];
        let f = [
            (c[0] & mask) as f64 * inv,
            (c[1] & mask) as f64 * inv,
            (c[2] & mask) as f64 * inv,
        ];
        (i, f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gpu_words_round_trip_and_match_the_renderer_layout() {
        let p = BodyPoint::from_metres([6_371_000.25, -1.0, -3_000_000.0]).unwrap();
        let (hi, lo) = p.to_gpu_words();
        assert_eq!(BodyPoint::from_gpu_words(hi, lo), p);
        // hi counts 8192 m units (renderer precision::UNIT), floor for negatives.
        assert_eq!(hi[0], (6_371_000.25f64 / 8192.0).floor() as i32);
        assert_eq!(hi[1], -1);
        assert_eq!(hi[2], (-3_000_000.0f64 / 8192.0).floor() as i32);
    }

    #[test]
    fn lattice_keys_floor_and_fractions_are_exact() {
        let p = BodyPoint {
            x: -1,
            y: 0,
            z: (3 << 19) + (1 << 18),
        };
        let (i, f) = p.lattice(0); // 1 m lattice
        assert_eq!(i, [-1, 0, 3]);
        assert_eq!(f, [1.0 - STEP_M, 0.0, 0.5]);
        let (i, _) = p.lattice(-7);
        assert_eq!(i[2], (3 << 7) + (1 << 6));
    }
}

//! Deterministic random numbers and seed derivation.
//!
//! The engine never uses the `rand` crate's generators for output-affecting
//! randomness: their streams are not guaranteed stable across crate versions.
//! Instead it uses two small, fully specified algorithms:
//!
//! - [`SplitMix64`] (Steele, Lea & Flood 2014; constants as in Vigna's reference
//!   implementation) as the generator.
//! - [`derive_seed`], a BLAKE3 hash of a parent seed and a label, to give every
//!   process (and every sub-purpose inside a process) an independent stream.
//!   Deriving by *name* rather than by drawing in order means adding a new module
//!   never changes the random numbers any other module sees.

/// SplitMix64 pseudo-random generator. Small, fast, passes BigCrush when used as
/// intended, and trivially reproducible in any language.
#[derive(Debug, Clone)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.state)
    }

    /// Uniform `f64` in `[0, 1)` with 53 bits of precision.
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Uniform `f64` in `[lo, hi)`.
    #[inline]
    pub fn range_f64(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }

    /// Uniform integer in `[0, n)` without modulo bias (Lemire's method with rejection).
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0, "below(0) is meaningless");
        loop {
            let x = self.next_u64();
            let m = (x as u128) * (n as u128);
            let low = m as u64;
            if low >= n.wrapping_neg() % n {
                return (m >> 64) as u64;
            }
        }
    }
}

/// The SplitMix64 output finalizer; also a good stateless 64-bit integer hash.
impl SplitMix64 {
    /// Standard normal deviate (Box–Muller; uses deterministic libm functions).
    pub fn gaussian(&mut self) -> f64 {
        let u1 = 1.0 - self.next_f64(); // (0, 1]
        let u2 = self.next_f64();
        crate::math::det::pow(-2.0 * crate::math::det::ln(u1), 0.5)
            * crate::math::det::cos(crate::math::TAU * u2)
    }

    /// Point uniformly distributed on the unit sphere.
    pub fn unit_vector(&mut self) -> crate::math::Vec3 {
        let z = self.range_f64(-1.0, 1.0);
        let phi = self.range_f64(0.0, crate::math::TAU);
        let r = (1.0 - z * z).max(0.0).sqrt();
        crate::math::Vec3::new(
            r * crate::math::det::cos(phi),
            r * crate::math::det::sin(phi),
            z,
        )
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Derive an independent 64-bit seed from a parent seed and a label.
///
/// Stable forever: changing this function changes every generated planet, so it
/// is covered by a pinned test.
pub fn derive_seed(parent: u64, label: &str) -> u64 {
    let mut h = blake3::Hasher::new();
    h.update(b"planet-engine/derive_seed/v1");
    h.update(&parent.to_le_bytes());
    h.update(&(label.len() as u64).to_le_bytes());
    h.update(label.as_bytes());
    let out = h.finalize();
    u64::from_le_bytes(out.as_bytes()[0..8].try_into().expect("8 bytes"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix_reference_values() {
        // Reference outputs of SplitMix64 seeded with 1234567, as produced by
        // Vigna's C reference implementation.
        let mut r = SplitMix64::new(1234567);
        assert_eq!(r.next_u64(), 6457827717110365317);
        assert_eq!(r.next_u64(), 3203168211198807973);
        assert_eq!(r.next_u64(), 9817491932198370423);
    }

    #[test]
    fn f64_range() {
        let mut r = SplitMix64::new(7);
        for _ in 0..10_000 {
            let x = r.next_f64();
            assert!((0.0..1.0).contains(&x));
        }
    }

    #[test]
    fn below_is_in_range() {
        let mut r = SplitMix64::new(9);
        for n in [1u64, 2, 3, 7, 1000, u64::MAX] {
            for _ in 0..1000 {
                assert!(r.below(n) < n);
            }
        }
    }

    const PINNED_DERIVE_SEED_42_TEST_NOISE: u64 = 329_773_083_105_464_075;

    #[test]
    fn derive_seed_is_pinned_and_label_sensitive() {
        let a = derive_seed(42, "core.test_noise");
        let b = derive_seed(42, "core.test_lithology");
        let c = derive_seed(43, "core.test_noise");
        assert_ne!(a, b);
        assert_ne!(a, c);
        // Same inputs, same output.
        assert_eq!(a, derive_seed(42, "core.test_noise"));
        // Pinned: changing derive_seed silently changes every generated world.
        assert_eq!(a, PINNED_DERIVE_SEED_42_TEST_NOISE);
    }
}

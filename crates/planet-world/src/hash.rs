//! Integer hashing for every random choice of the world function (design rules 2 and 5).
//!
//! `pcg4d` (Jarzynski & Olano 2020) is the hash the renderer froze in decision 0007
//! (`renderer/crates/determinism`). It is copied here, not linked, because the renderer is a
//! separate workspace; the golden vectors below are the renderer's, verbatim, so the two copies
//! cannot drift apart unnoticed.
//!
//! How the seed, a quantity tag, a band and lattice coordinates fold into pcg4d is this crate's
//! own format, [`HASH_FORMAT`]. Changing it changes every world, so it is frozen by golden
//! vectors computed independently (Python) and bumped, never edited.

/// Version of the fold of (seed, tag, band, lattice point) into pcg4d. Part of the generator
/// version.
pub const HASH_FORMAT: u32 = 1;

/// The pcg4d hash: four 32-bit words in, four out.
#[inline]
pub const fn pcg4d(v: [u32; 4]) -> [u32; 4] {
    let mut x = v[0].wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
    let mut y = v[1].wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
    let mut z = v[2].wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
    let mut w = v[3].wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
    x = x.wrapping_add(y.wrapping_mul(w));
    y = y.wrapping_add(z.wrapping_mul(x));
    z = z.wrapping_add(x.wrapping_mul(y));
    w = w.wrapping_add(y.wrapping_mul(z));
    x ^= x >> 16;
    y ^= y >> 16;
    z ^= z >> 16;
    w ^= w >> 16;
    x = x.wrapping_add(y.wrapping_mul(w));
    y = y.wrapping_add(z.wrapping_mul(x));
    z = z.wrapping_add(x.wrapping_mul(y));
    w = w.wrapping_add(y.wrapping_mul(z));
    [x, y, z, w]
}

/// FNV-1a (32-bit) of a name: the tag that separates quantities (`"terrain.elevation"`).
pub const fn tag(name: &str) -> u32 {
    let b = name.as_bytes();
    let mut h: u32 = 0x811c_9dc5;
    let mut i = 0;
    while i < b.len() {
        h ^= b[i] as u32;
        h = h.wrapping_mul(0x0100_0193);
        i += 1;
    }
    h
}

/// The 32-bit seed of one band of one quantity: two pcg4d rounds over the 64-bit world seed,
/// the quantity tag and the band's exponent (spacing 2^band m).
#[inline]
pub const fn band_seed(seed: u64, tag: u32, band: i32) -> u32 {
    let r = pcg4d([seed as u32, (seed >> 32) as u32, tag, band as u32]);
    let r = pcg4d([r[0], r[1], r[2] ^ HASH_FORMAT, r[3]]);
    r[0]
}

/// Hash of one lattice point of one band: one pcg4d round over the point's integer
/// coordinates (two's complement, wrapping) and the band seed.
#[inline]
pub const fn lattice_hash(band_seed: u32, ix: u32, iy: u32, iz: u32) -> u32 {
    pcg4d([ix, iy, iz, band_seed])[0]
}

#[cfg(test)]
mod tests {
    use super::*;

    // The renderer's golden vectors (renderer/crates/determinism/src/tests.rs), verbatim.
    #[test]
    fn pcg4d_matches_the_renderer() {
        let cases: [([u32; 4], [u32; 4]); 4] = [
            (
                [0, 0, 0, 0],
                [0x0f02f829, 0x2d568769, 0x32b0c43b, 0xd32548ea],
            ),
            (
                [1, 2, 3, 4],
                [0x3622cd16, 0xf11471d8, 0xe1109b3f, 0x02b94c2f],
            ),
            (
                [u32::MAX; 4],
                [0x974ed892, 0xc015dc67, 0x9f955760, 0xa1bba208],
            ),
            (
                [0xdeadbeef, 0x12345678, 0, 0x80000000],
                [0xd4a517d0, 0xff1e8f04, 0xced47dd1, 0x5c53fb63],
            ),
        ];
        for (input, expected) in cases {
            assert_eq!(pcg4d(input), expected, "pcg4d({input:x?})");
        }
    }

    #[test]
    fn tags_match_fnv1a() {
        assert_eq!(tag(""), 0x811c9dc5);
        assert_eq!(tag("a"), 0xe40c292c);
        assert_eq!(tag("terrain.height"), 0xd17f4b3b);
    }

    // Computed independently in Python from the definitions above. They freeze HASH_FORMAT 1.
    #[test]
    fn fold_matches_golden_vectors() {
        assert_eq!(band_seed(0, 0, 0), GOLDEN_BAND_SEED[0]);
        assert_eq!(
            band_seed(0x0123_4567_89ab_cdef, tag("terrain.elevation"), -7),
            GOLDEN_BAND_SEED[1]
        );
        assert_eq!(
            band_seed(u64::MAX, tag("terrain.elevation"), 16),
            GOLDEN_BAND_SEED[2]
        );
        assert_eq!(lattice_hash(0, 0, 0, 0), GOLDEN_LATTICE[0]);
        assert_eq!(
            lattice_hash(0x9e37_79b9, (-5i32) as u32, 7, (-1_000_000_000i32) as u32),
            GOLDEN_LATTICE[1]
        );
    }

    const GOLDEN_BAND_SEED: [u32; 3] = [0x1dbec95d, 0x4564536d, 0xe3bfd61e];
    const GOLDEN_LATTICE: [u32; 2] = [0x0f02f829, 0x4745cf0d];
}

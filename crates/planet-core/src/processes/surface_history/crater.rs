//! One crater: its shape, the volume-conserving carve, and where its ejecta
//! lands (continuous blanket, then rays).

use crate::grid::SphereGrid;
use crate::grid::ops::Footprint;
use crate::math::{NeumaierSum, Vec3, det};
use crate::rng::SplitMix64;
use serde::{Deserialize, Serialize};

/// Central peak base radius as a fraction of the crater radius (assumption).
pub(crate) const CENTRAL_PEAK_RADIUS: f64 = 0.15;
/// Excavation depth / diameter (≈0.1, Melosh 1989; a common approximation).
pub(crate) const EXCAVATION_DEPTH_RATIO: f64 = 0.1;
/// Lunar surface gravity from G·M/R² with M = 7.342e22 kg, R = 1737.4 km.
pub(crate) const LUNAR_GRAVITY: f64 =
    crate::config::GRAVITATIONAL_CONSTANT * 7.342e22 / (1.7374e6 * 1.7374e6);
/// Lunar simple-to-complex transition in Pike's depth fits (km), where they meet.
pub(crate) const PIKE_TRANSITION_KM: f64 = 10.58;

/// Pike (1977) lunar depth and rim height (km) for a rim diameter in km.
pub fn pike_lunar(d_km: f64) -> (f64, f64) {
    let depth = if d_km < PIKE_TRANSITION_KM {
        0.196 * det::pow(d_km, 1.010)
    } else {
        1.044 * det::pow(d_km, 0.301)
    };
    let rim = if d_km < 21.3 {
        0.036 * det::pow(d_km, 1.014)
    } else {
        0.236 * det::pow(d_km, 0.399)
    };
    (depth, rim)
}

/// Transient-crater diameter for a final rim diameter `d` (any length unit,
/// same as `d_sc`, the simple-to-complex transition). Complex craters invert
/// D = 1.17 · D_tc^1.13 / D_sc^0.13 (McKinnon & Schenk 1985; Holsapple 1993,
/// km), written in the unit-free form D_tc = D_sc · (D / (1.17 D_sc))^(1/1.13).
/// Simple craters end 15–20% wider than the transient crater (McKinnon,
/// Schenk & Moore 2003); D_tc = D / 1.2 is used. The two meet within 5% at D_sc.
pub fn transient_diameter(d: f64, d_sc: f64) -> f64 {
    if d < d_sc {
        d / 1.2
    } else {
        d_sc * det::pow(d / (1.17 * d_sc), 1.0 / 1.13)
    }
}

/// Basin morphology and depth (all diameters lunar-equivalent km: on other
/// bodies they scale with 1/g like the simple-to-complex transition, which is
/// an assumption).
///
/// Sources:
/// - Protobasins (rim, central peak and a ring) 137–170 km; peak-ring basins
///   207–582 km (Baker et al. 2011, Icarus 214).
/// - Complex crater to basin at ~200 km, peak-ring to multi-ring at ~500 km;
///   the two classes overlap (Hertzsprung, 571 km, has several rings;
///   Freundlich-Sharonov, 582 km, one) (Neumann et al. 2015, Sci. Adv. 1).
/// - Main rim ≈ 2 × inner ring: inner/main ratios 0.45–0.55 for 13 basins
///   from 326 to 1321 km, with no trend (Neumann et al. 2015, Table 1).
/// - Rings spaced by ~√2 (Spudis 1994, GSA Spec. Pap. 293); Orientale's
///   rings at 341, 481, 639 and 937 km step by 1.41, 1.33, 1.47.
/// - Basin depths: log₁₀ d = 0.4092·(log₁₀ D)^0.5654 (d, D in km), fitted
///   to the best-preserved of 29 basins in Clementine altimetry (Williams &
///   Zuber 1998, Icarus 131). It gives 5.7 km at 900 km, while Orientale was
///   measured at ~8 km rim to floor (Spudis et al. 1994, Science 266); the
///   conflict is unresolved, and the fit is used as the broader sample.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BasinParams {
    /// Smallest protobasin: a ring starts to appear with the central peak.
    #[serde(default = "d_proto")]
    pub protobasin_onset_km: f64,
    /// Smallest peak-ring basin; depth follows the basin fit from here.
    #[serde(default = "d_peak_ring")]
    pub peak_ring_onset_km: f64,
    /// Smallest multi-ring basin.
    #[serde(default = "d_multi")]
    pub multi_ring_onset_km: f64,
    /// Inner (peak) ring diameter / rim diameter.
    #[serde(default = "d_ring_ratio")]
    pub ring_ratio: f64,
    /// Diameter ratio of successive rings in multi-ring basins.
    #[serde(default = "d_ring_spacing")]
    pub ring_spacing: f64,
    /// Basin depth law log₁₀ d = a·(log₁₀ D)^b, km: [a, b].
    #[serde(default = "d_depth_law")]
    pub depth_law: [f64; 2],
    /// Peak-ring basins: flat floor out to this fraction of the radius
    /// (assumption).
    #[serde(default = "d_basin_floor")]
    pub floor_fraction: f64,
    /// Height of a ring above the floor, as a fraction of the depth
    /// (assumption).
    #[serde(default = "d_ring_height")]
    pub ring_height_fraction: f64,
    /// Half-width (Gaussian σ) of a ring, in crater radii (assumption).
    #[serde(default = "d_ring_width")]
    pub ring_width: f64,
}

fn d_proto() -> f64 {
    140.0
}
fn d_peak_ring() -> f64 {
    200.0
}
fn d_multi() -> f64 {
    500.0
}
fn d_ring_ratio() -> f64 {
    0.5
}
fn d_ring_spacing() -> f64 {
    std::f64::consts::SQRT_2
}
fn d_depth_law() -> [f64; 2] {
    [0.4092, 0.5654]
}
fn d_basin_floor() -> f64 {
    0.7
}
fn d_ring_height() -> f64 {
    0.15
}
fn d_ring_width() -> f64 {
    0.03
}

impl Default for BasinParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

impl BasinParams {
    /// Checks; returns a message naming the bad value.
    pub fn validate(&self) -> Result<(), String> {
        let ok = PIKE_TRANSITION_KM <= self.protobasin_onset_km
            && self.protobasin_onset_km <= self.peak_ring_onset_km
            && self.peak_ring_onset_km <= self.multi_ring_onset_km;
        if !ok {
            return Err(format!(
                "basins: need {PIKE_TRANSITION_KM} ≤ protobasin_onset_km ≤ peak_ring_onset_km ≤ multi_ring_onset_km"
            ));
        }
        if !(self.ring_ratio > 0.0 && self.ring_ratio < 1.0)
            || self.ring_spacing.is_nan()
            || self.ring_spacing <= 1.0
        {
            return Err("basins: ring_ratio must be in (0, 1) and ring_spacing > 1".into());
        }
        if !(0.0..1.0).contains(&self.floor_fraction)
            || !(0.0..1.0).contains(&self.ring_height_fraction)
            || !(self.ring_width > 0.0 && self.ring_width < 0.2)
        {
            return Err("basins: floor_fraction and ring_height_fraction must be in [0, 1), ring_width in (0, 0.2)".into());
        }
        if !(self.depth_law[0] > 0.0 && self.depth_law[1] > 0.0) {
            return Err("basins: depth_law coefficients must be positive".into());
        }
        Ok(())
    }

    /// Rim-to-floor depth (km) of a lunar crater of rim diameter `d_km`:
    /// Pike (1977) below the protobasin onset, the basin fit from the
    /// peak-ring onset, and a log-linear blend between them.
    pub fn depth_km(&self, d_km: f64) -> f64 {
        let pike = pike_lunar(d_km).0;
        if d_km < self.protobasin_onset_km {
            return pike;
        }
        let basin = det::pow(
            10.0,
            self.depth_law[0] * det::pow(det::log10(d_km), self.depth_law[1]),
        );
        if d_km >= self.peak_ring_onset_km {
            return basin;
        }
        let t = det::ln(d_km / self.protobasin_onset_km)
            / det::ln(self.peak_ring_onset_km / self.protobasin_onset_km);
        det::exp((1.0 - t) * det::ln(pike) + t * det::ln(basin))
    }

    /// Morphology of a lunar crater of rim diameter `d_km`.
    pub fn morphology(
        &self,
        d_km: f64,
        complex_floor: f64,
        central_peak: f64,
        extent: f64,
    ) -> Morphology {
        let mut m = Morphology {
            kind: MorphologyKind::Simple,
            floor_fraction: 0.0,
            central_peak: 0.0,
            rings: Vec::new(),
            ring_height: self.ring_height_fraction,
            ring_width: self.ring_width,
            terraced: false,
            extent,
        };
        if d_km < PIKE_TRANSITION_KM {
            return m;
        }
        if d_km < self.protobasin_onset_km {
            m.kind = MorphologyKind::Complex;
            m.floor_fraction = complex_floor;
            m.central_peak = central_peak;
        } else if d_km < self.peak_ring_onset_km {
            // The ring grows and the peak shrinks across the range.
            let t = det::ln(d_km / self.protobasin_onset_km)
                / det::ln(self.peak_ring_onset_km / self.protobasin_onset_km);
            m.kind = MorphologyKind::Protobasin;
            m.floor_fraction = complex_floor + t * (self.floor_fraction - complex_floor);
            m.central_peak = central_peak * (1.0 - t);
            m.rings = vec![self.ring_ratio];
            m.ring_height = self.ring_height_fraction * t;
        } else if d_km < self.multi_ring_onset_km {
            m.kind = MorphologyKind::PeakRing;
            m.floor_fraction = self.floor_fraction;
            m.rings = vec![self.ring_ratio];
        } else {
            // Rings at ring_ratio · spacing^k inside the rim, starting one
            // step inside the peak ring (Orientale: 0.36, 0.51, 0.68 of the rim).
            m.kind = MorphologyKind::MultiRing;
            let mut q = self.ring_ratio / self.ring_spacing;
            while q < 1.0 - 3.0 * self.ring_width {
                m.rings.push(q);
                q *= self.ring_spacing;
            }
            m.terraced = true;
        }
        m
    }
}

/// Crater class, in order of size.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MorphologyKind {
    Simple,
    Complex,
    Protobasin,
    PeakRing,
    MultiRing,
}

impl MorphologyKind {
    pub fn index(self) -> u32 {
        self as u32
    }
    pub const NAMES: [&'static str; 5] =
        ["simple", "complex", "protobasin", "peak_ring", "multi_ring"];
}

/// One cell of a crater footprint.
#[derive(Debug, Clone, Copy)]
pub struct ShapeCell {
    pub cell: usize,
    /// Distance from the centre in crater radii.
    pub q: f64,
    /// Blend weight: 1 where the crater replaces older relief, 0 where it adds to it.
    pub w: f64,
    /// Depth below the rim, as a fraction of the crater depth (interior only).
    pub g: f64,
    /// Rim and ejecta rise, as a fraction of the rim height (zero beyond `extent`).
    pub h: f64,
}

/// The interior shape of one crater.
#[derive(Debug, Clone)]
pub struct Morphology {
    pub kind: MorphologyKind,
    /// Flat floor out to this fraction of the radius (not simple or
    /// multi-ring craters).
    pub floor_fraction: f64,
    /// Central peak height, as a fraction of the depth.
    pub central_peak: f64,
    /// Ring positions, in crater radii.
    pub rings: Vec<f64>,
    /// Ring height above the surrounding floor, as a fraction of the depth.
    pub ring_height: f64,
    /// Ring half-width (Gaussian σ), in crater radii.
    pub ring_width: f64,
    /// Multi-ring: the floor steps up at each ring (inward-facing scarps),
    /// in equal steps, and the last step is the rim wall.
    pub terraced: bool,
    /// Outer edge of the topographic ejecta blanket, in crater radii.
    pub extent: f64,
}

impl Morphology {
    /// Depth below the rim as a fraction of the crater depth, at `q` radii
    /// from the centre (q ≤ 1). 1 is the floor, 0 the rim; peaks and rings
    /// make it smaller.
    pub fn interior(&self, q: f64) -> f64 {
        // A wall rising as a parabola from `from` to the rim, scaled to `top`.
        let wall = |from: f64, top: f64| {
            if q <= from {
                top
            } else {
                let u = (q - from) / (1.0 - from);
                top * (1.0 - u * u)
            }
        };
        let mut g = match self.kind {
            MorphologyKind::Simple => return 1.0 - q * q,
            _ if self.terraced && !self.rings.is_empty() => {
                // Equal steps up at each ring, then the rim wall as the last.
                let w = self.ring_width;
                let steps = self.rings.len() as f64 + 1.0;
                let start = self.rings[self.rings.len() - 1] + 2.0 * w;
                if q <= start {
                    let smooth = |x: f64| {
                        let t = x.clamp(0.0, 1.0);
                        t * t * (3.0 - 2.0 * t)
                    };
                    1.0 - self
                        .rings
                        .iter()
                        .map(|&r| smooth((q - (r - 2.0 * w)) / (4.0 * w)))
                        .sum::<f64>()
                        / steps
                } else {
                    wall(start, 1.0 / steps)
                }
            }
            _ => wall(self.floor_fraction, 1.0),
        };
        if self.central_peak > 0.0 && q < CENTRAL_PEAK_RADIUS {
            g -= self.central_peak * (1.0 - q / CENTRAL_PEAK_RADIUS);
        }
        for &r in &self.rings {
            let x = (q - r) / self.ring_width;
            g -= self.ring_height * det::exp(-0.5 * x * x);
        }
        g
    }
}

/// The topographic footprint of a crater, out to `extent` radii: its
/// interior profile (see [`Morphology::interior`]) inside, (r/R)⁻³ blanket
/// outside.
pub fn crater_shape(
    grid: &dyn SphereGrid,
    footprint: &mut Footprint,
    body_radius_m: f64,
    centre: Vec3,
    radius_m: f64,
    m: &Morphology,
) -> Vec<ShapeCell> {
    let pos = grid.positions();
    let e = det::pow(m.extent, -3.0);
    footprint
        .cells_within(
            grid,
            centre,
            (m.extent * radius_m / body_radius_m).min(crate::math::PI),
        )
        .iter()
        .map(|&c| {
            let cell = c as usize;
            let q = pos[cell].angle_to(centre) * body_radius_m / radius_m;
            let t = ((q - 0.85) / 0.3).clamp(0.0, 1.0);
            let w = 1.0 - t * t * (3.0 - 2.0 * t);
            let (g, h) = if q <= 1.0 {
                (m.interior(q), 1.0)
            } else {
                (0.0, ((det::pow(q, -3.0) - e) / (1.0 - e)).max(0.0))
            };
            ShapeCell { cell, q, w, g, h }
        })
        .collect()
}

/// Result of carving one crater.
#[derive(Debug, Clone, Copy)]
pub struct Carved {
    /// Pre-impact level (blend-weighted mean of the footprint).
    pub base: f64,
    /// Rim height above `base`, from the volume closure.
    pub rim: f64,
    /// Net change of Σ elevation × area (unit-sphere areas), ≈ bulking × cavity.
    pub volume_change: f64,
}

/// Carve a crater into `elev`. The rim height is solved so that the rim and
/// ejecta hold (1 + bulking) × the cavity volume, summed over the footprint's
/// cells, so the closure is exact at any resolution. Returns `None` (and
/// changes nothing) when no cell centre lies inside the crater.
pub fn carve(
    elev: &mut [f64],
    areas: &[f64],
    shape: &[ShapeCell],
    depth: f64,
    bulking: f64,
) -> Option<Carved> {
    let (mut base, mut w_sum, mut g_sum, mut h_sum) = (
        NeumaierSum::new(),
        NeumaierSum::new(),
        NeumaierSum::new(),
        NeumaierSum::new(),
    );
    for sc in shape {
        let a = areas[sc.cell];
        base.add(sc.w * elev[sc.cell] * a);
        w_sum.add(sc.w * a);
        g_sum.add(sc.g * a);
        h_sum.add(sc.h * a);
    }
    if w_sum.value() <= 0.0 || h_sum.value() <= 0.0 || !shape.iter().any(|sc| sc.q <= 1.0) {
        return None;
    }
    // Replacing the interior by the blend-weighted mean moves no volume.
    let base = base.value() / w_sum.value();
    let rim = (1.0 + bulking) * depth * g_sum.value() / h_sum.value();
    let mut dv = NeumaierSum::new();
    for sc in shape {
        let c = sc.cell;
        let new = sc.w * base + (1.0 - sc.w) * elev[c] + rim * sc.h - depth * sc.g;
        dv.add((new - elev[c]) * areas[c]);
        elev[c] = new;
    }
    Some(Carved {
        base,
        rim,
        volume_change: dv.value(),
    })
}

/// Rays: beyond the continuous blanket, ejecta lands unevenly. The ejecta
/// curtain breaks into clumps through inelastic collisions between grains in
/// the excavation flow (Kadono et al. 2019, arXiv:1912.08994): clumps
/// subtend a nearly constant angle θc ≈ 0.05–0.065 rad, independent of
/// impact speed and grain size, and θc is of the order of the ratio of the
/// grains' fluctuation velocity to their radial velocity. Since ballistic
/// range grows as v², a velocity spread of θc spreads a clump over about
/// 2·θc in ln(range): clumps land as streaks elongated radially, which is
/// what makes rays.
///
/// The deposit at azimuth φ and range q (crater radii) is multiplied by a
/// lognormal concentration C = exp(σ·G − σ²/2), where G is a unit-variance
/// Gaussian field in (φ, ln q) with Gaussian correlation lengths θc and
/// `range_ratio`·θc, built from random Fourier modes (integer azimuthal
/// wavenumbers, so the field is periodic). Its mean over azimuth is 1, so
/// the deposit keeps the continuous law's mass on average; a realisation's
/// mean can be renormalised per range ([`RayField::normalize`]). A cell
/// wider than the clumps sees the field averaged over its window: each mode
/// is damped by sinc(k·half_window), and the lognormal is taken over the
/// smoothed field with its reduced variance, so the cell mean stays 1.
///
/// The amplitude σ is an assumption: no source gives the contrast of the
/// clumps. Where the deposit thins below the weathered skin, renewal fades
/// out, so rays end where the ejecta law and the concentration say they do
/// rather than at a set length.
#[derive(Debug, Clone)]
pub struct RayField {
    /// (azimuthal wavenumber, ln-range wavenumber, phase).
    modes: Vec<(f64, f64, f64)>,
    sigma: f64,
    east: Vec3,
    north: Vec3,
    /// Renormalisation: ln q nodes and the factor at each.
    norm: Vec<(f64, f64)>,
}

fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-8 { 1.0 } else { det::sin(x) / x }
}

impl RayField {
    pub fn new(
        rng: &mut SplitMix64,
        centre: Vec3,
        clump_angle: f64,
        range_ratio: f64,
        sigma: f64,
        modes: u32,
    ) -> Self {
        let range_corr = range_ratio * clump_angle;
        let modes = (0..modes)
            .map(|_| {
                // Spectrum of a Gaussian correlation exp(−Δ²/2ℓ²): k ~ N(0, 1/ℓ).
                let k_az = det::floor(rng.gaussian() / clump_angle + 0.5);
                let k_s = rng.gaussian() / range_corr;
                let phase = rng.next_f64() * 2.0 * crate::math::PI;
                (k_az, k_s, phase)
            })
            .collect();
        let up = if centre.z.abs() < 0.9 {
            Vec3::new(0.0, 0.0, 1.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let east = up.cross(centre).normalize();
        let north = centre.cross(east);
        RayField {
            modes,
            sigma,
            east,
            north,
            norm: Vec::new(),
        }
    }

    /// Azimuth of `p` about the crater centre.
    pub fn azimuth(&self, p: Vec3) -> f64 {
        det::atan2(p.dot(self.north), p.dot(self.east))
    }

    /// Concentration before renormalisation, at azimuth `az` and range `q`,
    /// averaged over a window of half-widths `half_az` (rad) and `half_lnq`.
    fn raw(&self, az: f64, q: f64, half_az: f64, half_lnq: f64) -> f64 {
        if self.modes.is_empty() || self.sigma == 0.0 {
            return 1.0;
        }
        let s = det::ln(q.max(1e-12));
        let amp2 = 2.0 / self.modes.len() as f64;
        let (mut g, mut var) = (0.0, 0.0);
        for &(k_az, k_s, ph) in &self.modes {
            let damp = sinc(k_az * half_az) * sinc(k_s * half_lnq);
            g += damp * det::cos(k_az * az + k_s * s + ph);
            var += damp * damp;
        }
        let g = g * amp2.sqrt();
        let var = var * 0.5 * amp2;
        det::exp(self.sigma * g - 0.5 * self.sigma * self.sigma * var)
    }

    /// Concentration (mean 1 over azimuth) at `p`, `q` crater radii from the
    /// centre, for a cell of the given half-widths.
    pub fn concentration(&self, p: Vec3, q: f64, half_az: f64, half_lnq: f64) -> f64 {
        self.raw(self.azimuth(p), q, half_az, half_lnq) * self.norm_at(q)
    }

    fn norm_at(&self, q: f64) -> f64 {
        let n = self.norm.len();
        if n == 0 {
            return 1.0;
        }
        let s = det::ln(q.max(1e-12));
        if s <= self.norm[0].0 {
            return self.norm[0].1;
        }
        if s >= self.norm[n - 1].0 {
            return self.norm[n - 1].1;
        }
        let i = self.norm.partition_point(|x| x.0 <= s) - 1;
        let (a, b) = (self.norm[i], self.norm[i + 1]);
        a.1 + (s - a.0) / (b.0 - a.0) * (b.1 - a.1)
    }

    /// Make this realisation's azimuthal mean exactly 1 at `nodes` ranges
    /// between `q_lo` and `q_hi` (interpolated between them), for cells with
    /// the half-widths `windows(q)` returns.
    pub fn normalize(
        &mut self,
        q_lo: f64,
        q_hi: f64,
        nodes: usize,
        samples: usize,
        windows: impl Fn(f64) -> (f64, f64),
    ) {
        self.norm.clear();
        let (s_lo, s_hi) = (det::ln(q_lo), det::ln(q_hi.max(q_lo * 1.0001)));
        let nodes = nodes.max(2);
        for j in 0..nodes {
            let s = s_lo + (s_hi - s_lo) * j as f64 / (nodes - 1) as f64;
            let q = det::exp(s);
            let (ha, hl) = windows(q);
            let mut sum = NeumaierSum::new();
            for i in 0..samples {
                let az =
                    -crate::math::PI + 2.0 * crate::math::PI * (i as f64 + 0.5) / samples as f64;
                sum.add(self.raw(az, q, ha, hl));
            }
            let mean = sum.value() / samples as f64;
            self.norm
                .push((s, if mean > 0.0 { 1.0 / mean } else { 1.0 }));
        }
    }

    /// A practical upper bound on the concentration: three standard
    /// deviations of the unsmoothed field.
    pub fn typical_max(&self) -> f64 {
        let n = self.norm.iter().map(|x| x.1).fold(1.0, f64::max);
        det::exp(3.0 * self.sigma - 0.5 * self.sigma * self.sigma) * n
    }
}

/// Local mixing ratio of ballistic sedimentation (Oberbeck 1975): mass of
/// local material reworked per unit mass of primary ejecta, μ = a·rᵇ, with
/// the range r in the units the coefficients were fitted in (km for
/// a = 0.0183, b = 0.87).
pub fn local_mixing_ratio(range: f64, coefficient: f64, exponent: f64) -> f64 {
    coefficient * det::pow(range.max(0.0), exponent)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::GeodesicGrid;

    #[test]
    fn transient_is_smaller_and_monotonic() {
        let mut prev = 0.0;
        for i in 0..80 {
            let d = 1000.0 * 1.15f64.powi(i);
            let t = transient_diameter(d, 15e3);
            assert!(t < d && t > 0.3 * d, "{d}: {t}");
            assert!(
                t > prev || (15e3..15e3 * 1.15).contains(&d),
                "not increasing at {d}"
            );
            prev = t;
        }
    }

    #[test]
    fn pike_depth_ratio() {
        for d in [1.0, 3.0, 8.0] {
            let (depth, rim) = pike_lunar(d);
            assert!((depth / d - 0.196).abs() < 0.01, "{d}");
            assert!(rim < depth);
        }
        let (a, _) = pike_lunar(10.579);
        let (b, _) = pike_lunar(10.581);
        assert!((a - b).abs() < 0.01);
    }

    #[test]
    fn basin_depths_and_rings() {
        let b = BasinParams::default();
        // Williams & Zuber (1998) at 900 km: log₁₀ d = 0.4092·(log₁₀ 900)^0.5654.
        assert!(
            (b.depth_km(900.0) - 5.66).abs() < 0.05,
            "{}",
            b.depth_km(900.0)
        );
        // Continuous at both ends of the protobasin blend.
        for d in [b.protobasin_onset_km, b.peak_ring_onset_km] {
            let (lo, hi) = (b.depth_km(d * (1.0 - 1e-9)), b.depth_km(d * (1.0 + 1e-9)));
            assert!((lo - hi).abs() < 1e-6, "{d}: {lo} vs {hi}");
        }
        assert_eq!(b.depth_km(50.0), pike_lunar(50.0).0);
        // Classes in order of size.
        let kinds: Vec<MorphologyKind> = [5.0, 50.0, 160.0, 300.0, 937.0]
            .iter()
            .map(|&d| b.morphology(d, 0.4, 0.1, 4.0).kind)
            .collect();
        assert_eq!(
            kinds,
            [
                MorphologyKind::Simple,
                MorphologyKind::Complex,
                MorphologyKind::Protobasin,
                MorphologyKind::PeakRing,
                MorphologyKind::MultiRing
            ]
        );
        // Orientale-sized: rings at 0.354, 0.5, 0.707 of the rim (observed 0.36, 0.51, 0.68).
        let m = b.morphology(937.0, 0.4, 0.1, 4.0);
        let want = [
            0.5 / std::f64::consts::SQRT_2,
            0.5,
            0.5 * std::f64::consts::SQRT_2,
        ];
        assert_eq!(m.rings.len(), 3);
        for (r, w) in m.rings.iter().zip(want) {
            assert!((r - w).abs() < 1e-12);
        }
        // Every class meets the rim at 0, and the floor is the deepest point.
        for d in [5.0, 50.0, 160.0, 300.0, 937.0] {
            let m = b.morphology(d, 0.4, 0.1, 4.0);
            assert!(m.interior(1.0).abs() < 1e-12, "{d} km: {}", m.interior(1.0));
            let max = (0..=1000)
                .map(|i| m.interior(i as f64 / 1000.0))
                .fold(f64::MIN, f64::max);
            assert!(max <= 1.0 + 1e-12, "{d} km: {max}");
        }
        // Peak ring stands above the floor at the ring; multi-ring floor steps up outward.
        let pr = b.morphology(300.0, 0.4, 0.1, 4.0);
        assert!(pr.interior(0.5) < pr.interior(0.3) - 0.1);
        let between = |a: f64, c: f64| m.interior(0.5 * (a + c));
        assert!(
            m.interior(0.1) > between(want[0], want[1])
                && between(want[0], want[1]) > between(want[1], want[2])
        );
    }

    #[test]
    fn craters_conserve_volume() {
        let g = GeodesicGrid::new(6).unwrap();
        let r = 1.7374e6;
        let areas = g.areas().to_vec();
        let pos = g.positions().to_vec();
        let cavity = |shape: &[ShapeCell], depth: f64| {
            depth * shape.iter().map(|s| s.g * areas[s.cell]).sum::<f64>()
        };
        for rough in [0.0, 2000.0] {
            let mut elev: Vec<f64> = pos
                .iter()
                .map(|p| rough * det::sin(3.0 * p.x) * det::cos(2.0 * p.z))
                .collect();
            for (centre, d, complex) in [
                (Vec3::new(1.0, 0.2, 0.1).normalize(), 200e3, true),
                (Vec3::new(-0.3, 1.0, 0.4).normalize(), 900e3, true),
                (Vec3::new(0.0, 0.0, 1.0), 300e3, false),
            ] {
                let b = BasinParams::default();
                let m = b.morphology(if complex { d / 1000.0 } else { 5.0 }, 0.4, 0.1, 4.0);
                let shape = crater_shape(
                    &g,
                    &mut Footprint::new(g.cell_count()),
                    r,
                    centre,
                    d / 2.0,
                    &m,
                );
                let depth = 0.05 * d;
                let before: f64 = elev.iter().zip(&areas).map(|(e, a)| e * a).sum();
                let c = carve(&mut elev, &areas, &shape, depth, 0.0).expect("resolved");
                let after: f64 = elev.iter().zip(&areas).map(|(e, a)| e * a).sum();
                assert!(
                    c.volume_change.abs() < 1e-9 * cavity(&shape, depth),
                    "{}",
                    c.volume_change
                );
                assert!((after - before).abs() < 1e-9 * cavity(&shape, depth));
                assert!(c.rim > 0.0 && c.rim < depth);
                let mut e2 = elev.clone();
                let b = carve(&mut e2, &areas, &shape, depth, 0.2).unwrap();
                assert!((b.volume_change / cavity(&shape, depth) - 0.2).abs() < 1e-9);
            }
        }
        let mut elev = vec![0.0; g.cell_count()];
        let m = BasinParams::default().morphology(5.0, 0.4, 0.1, 4.0);
        let tiny = crater_shape(
            &g,
            &mut Footprint::new(g.cell_count()),
            r,
            Vec3::new(0.3, 0.3, 0.9).normalize(),
            10.0,
            &m,
        );
        assert!(carve(&mut elev, &areas, &tiny, 2.0, 0.0).is_none());
        assert!(elev.iter().all(|&e| e == 0.0));
    }

    #[test]
    fn ray_field_conserves_deposit_and_smooths_over_wide_cells() {
        let centre = Vec3::new(0.2, -0.5, 0.8).normalize();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let east = up.cross(centre).normalize();
        let north = centre.cross(east);
        let ring = |a: f64, ang: f64| {
            (centre * det::cos(ang) + (east * det::cos(a) + north * det::sin(a)) * det::sin(ang))
                .normalize()
        };
        let n = 4000;
        let stats = |f: &RayField, q: f64, ha: f64, hl: f64| {
            let (mut s, mut peak) = (0.0, 0.0f64);
            for i in 0..n {
                let a = -crate::math::PI + 2.0 * crate::math::PI * (i as f64 + 0.5) / n as f64;
                let c = f.concentration(ring(a, 0.05), q, ha, hl);
                s += c;
                peak = peak.max(c);
            }
            (s / n as f64, peak)
        };
        // Over many realisations the azimuthal mean is 1 at any range.
        let mut grand = 0.0;
        for seed in 0..40 {
            let f = RayField::new(&mut SplitMix64::new(seed), centre, 0.058, 2.0, 1.0, 48);
            grand += stats(&f, 7.0, 0.0, 0.0).0;
        }
        assert!((grand / 40.0 - 1.0).abs() < 0.05, "{}", grand / 40.0);
        // One realisation, renormalised, is exactly 1 at the nodes and
        // close between them; the peaks make rays.
        let mut f = RayField::new(&mut SplitMix64::new(9), centre, 0.058, 2.0, 1.0, 48);
        f.normalize(2.0, 40.0, 104, 2048, |_| (0.0, 0.0));
        for q in [2.0, 3.3, 7.0, 15.0, 40.0] {
            let (mean, peak) = stats(&f, q, 0.0, 0.0);
            assert!((mean - 1.0).abs() < 0.03, "q {q}: {mean}");
            assert!(peak > 3.0, "q {q}: {peak}");
        }
        // A window much wider than the clumps averages them away.
        let (mean, peak) = stats(&f, 7.0, 0.5, 0.5);
        assert!((mean - 1.0).abs() < 0.1 && peak < 1.5, "{mean} {peak}");
        // No contrast, no rays.
        let flat = RayField::new(&mut SplitMix64::new(1), centre, 0.058, 2.0, 0.0, 48);
        assert_eq!(flat.concentration(ring(0.3, 0.05), 5.0, 0.0, 0.0), 1.0);
    }
}

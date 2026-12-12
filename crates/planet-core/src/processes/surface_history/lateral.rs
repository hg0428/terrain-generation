//! Sideways transport of the surface layer by craters too small for the grid.
//!
//! Every crater throws its primary ejecta outward: thickness T·(R/r)⁻³ from
//! the rim, landing material from the crater on ground up to `ray_extent`
//! radii away. Resolved craters do this explicitly. Craters smaller than the
//! grid's smallest (`craters.min_diameter_*`) are far more numerous. Each
//! moves little, but together they carry material across mare–highland
//! contacts and spread exotic material into mare soils (Li & Mustard 2000,
//! 2005; Huang et al. 2017).
//!
//! **Model.** At a point the surface layer of thickness L
//! (`surface_layer_m`) is partly replaced each time ejecta lands on it. The
//! rule is the one resolved craters use: a deposit t that churns t·(1 + μ)
//! (Oberbeck's local mixing ratio μ) replaces min(1, t(1 + μ)/L)/(1 + μ) of
//! the layer with material from the crater. A crater's interior is replaced
//! by its cavity's mean. The source material is the surface layer where the
//! crater formed (lateral transport only, as for resolved craters: material
//! dug from beneath a thin surface unit is not followed).
//!
//! Integrating over the craters below the grid's limit (the Neukum 2001
//! production function, per unit N(≥1 km)) and over the ranges at which
//! they deposit gives a rate of replacements per unit N1, binned by the
//! jump length Δ (the range from the source crater). The expected layer
//! composition then obeys a linear jump process,
//! dc/dN1 = Σ_b rate_b·(ring_b c − c), whose solution is the expectation of
//! the initial field over a compound-Poisson random walk. Each ring of
//! radius Δ is replaced by a Gaussian of the same second moment
//! (smoothing length ℓ² = Δ², per-axis variance Δ²/2), so the walk's
//! displacement is Gaussian given its total squared length S = Σ Δ², and
//! the operator is a mixture of Gaussian smoothings over the distribution
//! of S ([`compound_poisson`]). The ring-to-Gaussian swap puts some
//! long-jump material nearer its source than a ring would.
//!
//! The smoothings run on a cascade of geodesic levels ([`Cascade`]): each
//! length on the coarsest level whose spacing is at most a quarter of it.

use super::crater::pike_lunar;
use super::population::{NPF_MIN_KM, npf_relative};
use crate::grid::{CellId, GeodesicGrid, InterpStencil, SphereGrid};
use crate::math::det;
use rayon::prelude::*;
use std::collections::BTreeMap;

/// One diameter bin of the craters too small for the grid.
#[derive(Debug, Clone, Copy)]
pub struct SmallCraters {
    /// Craters per km² in the bin, per unit N(≥1 km) per km².
    pub per_n1_km2: f64,
    /// Rim diameter (km): the bin's geometric centre.
    pub diameter_km: f64,
    /// Primary ejecta volume of one crater (km³): (1 + bulking)·(π/8)·depth·D²,
    /// with the depth from Pike's lunar fit at the gravity-scaled diameter.
    pub ejecta_km3: f64,
}

/// Log-spaced diameter bins from the production function's lower end (10 m)
/// to `d_max_km`. `gravity_scale` is g_Moon/g; `bulking` as in the ejecta
/// parameters. Shared by the unresolved-ejecta thickness and [`JumpKernel`].
pub fn small_crater_bins(
    d_max_km: f64,
    gravity_scale: f64,
    bulking: f64,
    steps: usize,
) -> Vec<SmallCraters> {
    let s = gravity_scale;
    let (lo, hi) = (det::ln(NPF_MIN_KM), det::ln(d_max_km.max(NPF_MIN_KM)));
    (0..steps)
        .map(|i| {
            let a = det::exp(lo + (hi - lo) * i as f64 / steps as f64);
            let b = det::exp(lo + (hi - lo) * (i + 1) as f64 / steps as f64);
            let d = (a * b).sqrt();
            let (depth_km, _) = pike_lunar(d / s);
            SmallCraters {
                per_n1_km2: npf_relative(a) - npf_relative(b),
                diameter_km: d,
                ejecta_km3: (1.0 + bulking) * crate::math::PI / 8.0 * depth_km * s * d * d,
            }
        })
        .collect()
}

/// Where small craters' ejecta lands and how much of the layer it replaces.
#[derive(Debug, Clone, Copy)]
pub struct KernelSpec {
    /// Outer edge of the continuous blanket (radii); the (R/r)⁻³ profile is
    /// normalised so the crater's ejecta volume lands inside it, as for
    /// resolved craters.
    pub extent: f64,
    /// How far distal ejecta is followed (radii).
    pub distal_extent: f64,
    /// Thickness of the surface layer (m).
    pub layer_m: f64,
    /// Radial steps per blanket section (inside and beyond `extent`).
    pub range_steps: usize,
    /// Jump-length bins per decade of Δ².
    pub bins_per_decade: f64,
}

/// Expected replacements of the surface layer per unit N1, by jump length.
#[derive(Debug, Clone)]
pub struct JumpKernel {
    /// (Δ² in m², replacements per unit N1), ascending in Δ². Δ² is the
    /// rate-weighted mean within its bin, so the kernel's second moment is
    /// kept.
    pub jumps: Vec<(f64, f64)>,
    /// Primary ejecta landing inside the blanket per unit N1 (m of
    /// thickness, averaged over the surface): a check on the normalisation.
    pub blanket_m: f64,
}

impl JumpKernel {
    /// `mu(range_m)`: Oberbeck's local mixing ratio at that range from the
    /// crater centre.
    pub fn new(bins: &[SmallCraters], spec: &KernelSpec, mu: impl Fn(f64) -> f64) -> Self {
        let pi = crate::math::PI;
        let mut acc: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
        let mut add = |d2: f64, rate: f64| {
            if rate > 0.0 && d2 > 0.0 {
                let key = det::floor(det::log10(d2) * spec.bins_per_decade) as i64;
                let e = acc.entry(key).or_insert((0.0, 0.0));
                e.0 += rate;
                e.1 += rate * d2;
            }
        };
        let mut blanket = 0.0;
        let norm = 1.0 - 1.0 / spec.extent;
        let ln_e = det::ln(spec.extent);
        let ln_x = det::ln(spec.distal_extent.max(spec.extent));
        for b in bins {
            let n = b.per_n1_km2 * 1e-6; // per m²
            let rr = b.diameter_km * 500.0;
            let v = b.ejecta_km3 * 1e9;
            if !(n > 0.0 && rr > 0.0 && v > 0.0) {
                continue;
            }
            // Interior: replaced by the cavity's mean (a disc average,
            // per-axis variance R²/4, so Δ² = R²/2).
            add(rr * rr / 2.0, n * pi * rr * rr);
            let ts = v / (2.0 * pi * rr * rr * norm);
            for (lo, hi, blanket_part) in [(0.0, ln_e, true), (ln_e, ln_x, false)] {
                if hi <= lo {
                    continue;
                }
                let k = spec.range_steps;
                for i in 0..k {
                    let q0 = det::exp(lo + (hi - lo) * i as f64 / k as f64);
                    let q1 = det::exp(lo + (hi - lo) * (i + 1) as f64 / k as f64);
                    let q = (q0 * q1).sqrt();
                    let r = q * rr;
                    let area = pi * rr * rr * (q1 * q1 - q0 * q0);
                    let t = ts / (q * q * q);
                    let m = mu(r);
                    let phi = (t * (1.0 + m) / spec.layer_m).min(1.0) / (1.0 + m);
                    add(r * r, n * area * phi);
                    if blanket_part {
                        blanket += n * area * t;
                    }
                }
            }
        }
        JumpKernel {
            jumps: acc.values().map(|&(w, wd)| (wd / w, w)).collect(),
            blanket_m: blanket,
        }
    }

    /// Total replacements per unit N1.
    pub fn total_rate(&self) -> f64 {
        self.jumps.iter().map(|j| j.1).sum()
    }

    /// Replacements per unit N1 by jumps longer than `length_m`.
    pub fn rate_beyond(&self, length_m: f64) -> f64 {
        self.jumps
            .iter()
            .filter(|j| j.0 > length_m * length_m)
            .map(|j| j.1)
            .sum()
    }
}

/// How fast craters too small for the grid bring material from each depth
/// up into the surface layer: replacements of the surface layer per unit
/// N1, split over depth intervals below the layer.
///
/// Each crater replaces the surface layer over its interior (with the
/// cavity's mixture: volume by normalised depth 2(1 − ζ)) and over its
/// blanket and distal ejecta (share φ as in [`JumpKernel`], with the
/// depth mixture [`Provenance`] gives for the share of ejecta landing
/// farther out). Depth ζ is scaled by the crater's excavation depth.
/// Material from above `layer_m` is the surface layer itself and is left
/// out.
#[derive(Debug, Clone)]
pub struct DepthSupply {
    /// Interval edges (m below the surface), increasing from `layer_m`.
    pub edges_m: Vec<f64>,
    /// Replacements per unit N1 of the surface layer by material from
    /// each interval.
    pub rate_per_n1: Vec<f64>,
    /// Volume dug out of each interval per unit area and unit N1 (m): the
    /// overturn of the column by the same craters.
    pub dug_per_n1_m: Vec<f64>,
}

impl DepthSupply {
    /// `excavation_m(d_m)`: excavation depth and radius at the surface of
    /// the excavation cavity (a paraboloid) of a crater of rim diameter
    /// `d_m`; `per_decade` intervals per decade of depth.
    pub fn new(
        bins: &[SmallCraters],
        spec: &KernelSpec,
        mu: impl Fn(f64) -> f64,
        prov: &super::provenance::Provenance,
        excavation_m: impl Fn(f64) -> (f64, f64),
        per_decade: f64,
    ) -> Self {
        let pi = crate::math::PI;
        let deepest = bins
            .iter()
            .map(|b| excavation_m(b.diameter_km * 1e3).0)
            .fold(spec.layer_m, f64::max);
        let decades = det::log10(deepest / spec.layer_m).max(0.0);
        let k = (decades * per_decade).ceil().max(1.0) as usize;
        let edges_m: Vec<f64> = (0..=k)
            .map(|i| spec.layer_m * det::pow(10.0, decades * i as f64 / k as f64))
            .collect();
        let mut rate = vec![0.0; k];
        let mut dug = vec![0.0; k];
        let nb = prov.depth_bins();
        let mut w = vec![0.0; nb];
        // Spread `weight` (per depth bin of a crater with excavation depth
        // `de`) over the absolute-depth intervals, uniformly within each bin.
        let spread = |de: f64, w: &[f64], scale: f64, rate: &mut [f64]| {
            for (j, &wj) in w.iter().enumerate() {
                if wj <= 0.0 {
                    continue;
                }
                let (z0, z1) = (de * j as f64 / nb as f64, de * (j + 1) as f64 / nb as f64);
                for (i, r) in rate.iter_mut().enumerate() {
                    let (a, b) = (edges_m[i].max(z0), edges_m[i + 1].min(z1));
                    if b > a {
                        *r += scale * wj * (b - a) / (z1 - z0);
                    }
                }
            }
        };
        let interior: Vec<f64> = (0..nb)
            .map(|j| {
                let (a, b) = (j as f64 / nb as f64, (j + 1) as f64 / nb as f64);
                (2.0 * b - b * b) - (2.0 * a - a * a)
            })
            .collect();
        let norm = 1.0 - 1.0 / spec.extent;
        let ln_e = det::ln(spec.extent);
        let ln_x = det::ln(spec.distal_extent.max(spec.extent));
        for b in bins {
            let n = b.per_n1_km2 * 1e-6;
            let rr = b.diameter_km * 500.0;
            let v = b.ejecta_km3 * 1e9;
            let (de, re) = excavation_m(b.diameter_km * 1e3);
            if !(n > 0.0 && rr > 0.0 && v > 0.0 && de > spec.layer_m) {
                continue;
            }
            spread(de, &interior, n * pi * rr * rr, &mut rate);
            // The cavity: (π/2)·re²·de, by depth as the paraboloid.
            spread(de, &interior, n * 0.5 * pi * re * re * de, &mut dug);
            let ts = v / (2.0 * pi * rr * rr * norm);
            for (lo, hi) in [(0.0, ln_e), (ln_e, ln_x)] {
                if hi <= lo {
                    continue;
                }
                let steps = spec.range_steps;
                for i in 0..steps {
                    let q0 = det::exp(lo + (hi - lo) * i as f64 / steps as f64);
                    let q1 = det::exp(lo + (hi - lo) * (i + 1) as f64 / steps as f64);
                    let q = (q0 * q1).sqrt();
                    let area = pi * rr * rr * (q1 * q1 - q0 * q0);
                    let t = ts / (q * q * q);
                    let m = mu(q * rr);
                    let phi = (t * (1.0 + m) / spec.layer_m).min(1.0) / (1.0 + m);
                    // Share of the ejecta landing beyond q (r⁻³ out to the
                    // blanket's edge; none beyond it).
                    let f = ((1.0 / q - 1.0 / spec.extent) / norm).max(0.0);
                    prov.weights(f, &mut w);
                    spread(de, &w, n * area * phi, &mut rate);
                }
            }
        }
        DepthSupply {
            edges_m,
            rate_per_n1: rate,
            dug_per_n1_m: dug,
        }
    }
}

/// Where the material that craters too small for the grid dig out of the
/// column (below the surface layer) lands: shares of that volume by jump
/// length². Each crater's dug volume, (π/2)·r_e²·d_e below the layer, is
/// laid out as its primary ejecta, thickness ∝ (R/r)⁻³ from the rim to
/// `extent` radii, the jump being the range from the crater's centre. Used
/// once per epoch on what was dug in it (not a random walk: each volume
/// moves once).
#[derive(Debug, Clone)]
pub struct VolumeKernel {
    /// (mean jump length², share of the dug volume), shares summing to 1.
    pub jumps: Vec<(f64, f64)>,
}

impl VolumeKernel {
    /// `excavation_m` as for [`DepthSupply::new`]. `None` if no crater
    /// digs below the surface layer.
    pub fn new(
        bins: &[SmallCraters],
        spec: &KernelSpec,
        excavation_m: impl Fn(f64) -> (f64, f64),
    ) -> Option<Self> {
        let pi = crate::math::PI;
        let mut acc: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
        let ln_e = det::ln(spec.extent.max(1.0));
        let k = spec.range_steps.max(1);
        // Shares of the blanket's volume per ring (the same for every crater
        // size): area·q⁻³, normalised.
        let rings: Vec<(f64, f64)> = (0..k)
            .map(|i| {
                let q0 = det::exp(ln_e * i as f64 / k as f64);
                let q1 = det::exp(ln_e * (i + 1) as f64 / k as f64);
                let q = (q0 * q1).sqrt();
                (q, (q1 * q1 - q0 * q0) / (q * q * q))
            })
            .collect();
        let ring_sum: f64 = rings.iter().map(|r| r.1).sum();
        let mut total = 0.0;
        for b in bins {
            let n = b.per_n1_km2 * 1e-6;
            let rr = b.diameter_km * 500.0;
            let (de, re) = excavation_m(b.diameter_km * 1e3);
            if !(n > 0.0 && rr > 0.0 && de > spec.layer_m) {
                continue;
            }
            let z = spec.layer_m / de;
            let dug = n * 0.5 * pi * re * re * de * (1.0 - (2.0 * z - z * z));
            for &(q, w) in &rings {
                let d2 = (q * rr) * (q * rr);
                let v = dug * w / ring_sum;
                let key = det::floor(det::log10(d2) * spec.bins_per_decade) as i64;
                let e = acc.entry(key).or_insert((0.0, 0.0));
                e.0 += v;
                e.1 += v * d2;
                total += v;
            }
        }
        (total > 0.0).then(|| VolumeKernel {
            jumps: acc.values().map(|&(v, vd)| (vd / v, v / total)).collect(),
        })
    }

    /// Weights on the smoothing lengths² of `smooth` (and on no smoothing),
    /// keeping the mean jump length².
    pub fn weights(&self, smooth: &LogNodes) -> Dist {
        let mut d = smooth.empty();
        for &(s, m) in &self.jumps {
            smooth.place(s, m, &mut d);
        }
        d
    }

    /// Mean jump length (m), as √(mean length²).
    pub fn rms_jump_m(&self) -> f64 {
        self.jumps.iter().map(|j| j.0 * j.1).sum::<f64>().sqrt()
    }
}

/// Log-spaced values g_j = s0·e^(j·step), j < n, plus an atom at zero.
#[derive(Debug, Clone)]
pub struct LogNodes {
    pub s0: f64,
    pub step: f64,
    pub n: usize,
}

/// A distribution over LogNodes: mass at zero and at each node.
#[derive(Debug, Clone, PartialEq)]
pub struct Dist {
    pub zero: f64,
    pub p: Vec<f64>,
}

impl LogNodes {
    /// Nodes from `s0` to at least `s_max`, `per_decade` per decade.
    pub fn new(s0: f64, s_max: f64, per_decade: f64) -> Self {
        let step = det::ln(10.0) / per_decade;
        let n = (det::ln(s_max / s0) / step).ceil().max(1.0) as usize + 1;
        LogNodes { s0, step, n }
    }

    pub fn value(&self, j: usize) -> f64 {
        self.s0 * det::exp(self.step * j as f64)
    }

    pub fn empty(&self) -> Dist {
        Dist {
            zero: 0.0,
            p: vec![0.0; self.n],
        }
    }

    /// Add mass `m` at value `s`, split between the two neighbouring nodes
    /// (or zero and the first node) so that the mean is kept. Values beyond
    /// the last node go to it.
    pub fn place(&self, s: f64, m: f64, d: &mut Dist) {
        if m == 0.0 {
            return;
        }
        if s <= 0.0 {
            d.zero += m;
            return;
        }
        let g0 = self.s0;
        if s < g0 {
            let f = s / g0;
            d.p[0] += m * f;
            d.zero += m * (1.0 - f);
            return;
        }
        let x = det::ln(s / g0) / self.step;
        if x >= (self.n - 1) as f64 {
            d.p[self.n - 1] += m;
            return;
        }
        let j = (det::floor(x) as usize).min(self.n - 2);
        let (a, b) = (self.value(j), self.value(j + 1));
        let f = ((s - a) / (b - a)).clamp(0.0, 1.0);
        d.p[j] += m * (1.0 - f);
        d.p[j + 1] += m * f;
    }

    /// Distribution of the sum of independent draws from `a` and `b`.
    pub fn convolve(&self, a: &Dist, b: &Dist) -> Dist {
        let mut out = self.empty();
        out.zero = a.zero * b.zero;
        for j in 0..self.n {
            out.p[j] += a.zero * b.p[j] + a.p[j] * b.zero;
        }
        let vals: Vec<f64> = (0..self.n).map(|j| self.value(j)).collect();
        for i in 0..self.n {
            if a.p[i] == 0.0 {
                continue;
            }
            for j in 0..self.n {
                let m = a.p[i] * b.p[j];
                if m > 0.0 {
                    self.place(vals[i] + vals[j], m, &mut out);
                }
            }
        }
        out
    }

    /// Re-bin a distribution on `from` onto these nodes, keeping the mean.
    pub fn project(&self, from: &LogNodes, d: &Dist) -> Dist {
        let mut out = self.empty();
        out.zero = d.zero;
        for (j, &m) in d.p.iter().enumerate() {
            self.place(from.value(j), m, &mut out);
        }
        out
    }
}

/// Distribution of S = Σ Δ² over a compound-Poisson walk whose jumps of
/// squared length `s` occur `m` times on average, for each `(s, m)`.
/// Computed by scaling and squaring: the first-order distribution for m/2ᵏ
/// (with Σ m/2ᵏ ≤ 10⁻⁶) convolved with itself k times. The mean is kept by
/// construction (except beyond the last node).
pub fn compound_poisson(nodes: &LogNodes, jumps: &[(f64, f64)]) -> Dist {
    let total: f64 = jumps.iter().map(|j| j.1).sum();
    let mut d = nodes.empty();
    if total <= 0.0 {
        d.zero = 1.0;
        return d;
    }
    let k = det::log2(total / 1e-6).ceil().max(0.0) as u32;
    let scale = det::pow(0.5, k as f64);
    d.zero = 1.0 - total * scale;
    for &(s, m) in jumps {
        nodes.place(s, m * scale, &mut d);
    }
    for _ in 0..k {
        d = nodes.convolve(&d, &d);
        // Squaring doubles rounding errors in the total; keep it at 1.
        let total = d.zero + d.p.iter().sum::<f64>();
        d.zero /= total;
        d.p.iter_mut().for_each(|p| *p /= total);
    }
    d
}

/// Explicit finite-volume diffusion data for one grid (unit diffusivity).
#[derive(Debug)]
struct DiffusionOps {
    offsets: Vec<u32>,
    nbrs: Vec<CellId>,
    conductance: Vec<f64>,
    area_m2: Vec<f64>,
    dt_max: f64,
}

impl DiffusionOps {
    fn new(grid: &dyn SphereGrid, radius_m: f64) -> Self {
        let r2 = radius_m * radius_m;
        let offsets = grid.neighbor_offsets().to_vec();
        let conductance: Vec<f64> = grid
            .face_lengths()
            .iter()
            .zip(grid.center_distances())
            .map(|(l, d)| l / d)
            .collect();
        let area_m2: Vec<f64> = grid.areas().iter().map(|a| a * r2).collect();
        let mut dt_max = f64::INFINITY;
        for c in 0..grid.cell_count() {
            let s: f64 = conductance[offsets[c] as usize..offsets[c + 1] as usize]
                .iter()
                .sum();
            dt_max = dt_max.min(area_m2[c] / s);
        }
        DiffusionOps {
            offsets,
            nbrs: grid.neighbor_indices().to_vec(),
            conductance,
            area_m2,
            dt_max,
        }
    }

    /// Smooth `k`-component interleaved `field` by smoothing length² `l2`
    /// (diffusion time l2/4 at unit diffusivity).
    fn diffuse(&self, k: usize, field: &mut Vec<f64>, scratch: &mut Vec<f64>, l2: f64) {
        if l2 <= 0.0 {
            return;
        }
        let duration = l2 / 4.0;
        let steps = (duration / self.dt_max).ceil().max(1.0) as usize;
        let dt = duration / steps as f64;
        scratch.resize(field.len(), 0.0);
        for _ in 0..steps {
            let f = &*field;
            scratch.par_chunks_mut(k).enumerate().for_each(|(c, out)| {
                let (a, b) = (self.offsets[c] as usize, self.offsets[c + 1] as usize);
                let g = dt / self.area_m2[c];
                for (comp, o) in out.iter_mut().enumerate() {
                    let here = f[c * k + comp];
                    let mut flux = 0.0;
                    for e in a..b {
                        flux += self.conductance[e] * (f[self.nbrs[e] as usize * k + comp] - here);
                    }
                    *o = here + g * flux;
                }
            });
            std::mem::swap(field, scratch);
        }
    }
}

/// One coarse geodesic level of a [`Cascade`].
#[derive(Debug)]
struct CoarseLevel {
    spacing_m: f64,
    /// Smoothing length² added by restricting to this level or
    /// interpolating back from it: h²/4 for linear (hat) weights on
    /// triangles of side h, the mean centre distance.
    hat_l2: f64,
    ops: DiffusionOps,
    /// CSR: for each cell, the cells of the next finer level that it
    /// interpolates to, with weights area × interpolation weight,
    /// normalised (full-weighting restriction, the adjoint of
    /// interpolation, so local amounts are kept).
    child_offsets: Vec<usize>,
    children: Vec<(CellId, f64)>,
    /// For each cell of the next finer level, its interpolation stencil here.
    stencils: Vec<InterpStencil>,
}

/// Gaussian smoothings of many-component fields on a fine geodesic grid,
/// each run on the coarsest level whose spacing is at most a quarter of the
/// smoothing length.
#[derive(Debug)]
pub struct Cascade {
    fine_spacing_m: f64,
    fine_ops: DiffusionOps,
    /// Finest coarse level first.
    levels: Vec<CoarseLevel>,
}

fn mean_spacing(radius_m: f64, cells: usize) -> f64 {
    radius_m * (4.0 * crate::math::PI / cells as f64).sqrt()
}

impl Cascade {
    /// Prepare for smoothing lengths up to `max_length_m` on `fine` (a
    /// sphere of radius `radius_m`). Non-geodesic grids get no coarse levels.
    pub fn new(fine: &dyn SphereGrid, radius_m: f64, max_length_m: f64) -> Self {
        let n = fine.cell_count();
        let fine_spacing_m = mean_spacing(radius_m, n);
        let fine_level = (0..=14u32).find(|&l| 10 * 4usize.pow(l) + 2 == n);
        let mut levels = Vec::new();
        if let Some(fl) = fine_level {
            let mut prev: Option<GeodesicGrid> = None;
            for l in (0..fl).rev() {
                let g = GeodesicGrid::new(l).expect("coarse level is valid");
                let spacing_m = mean_spacing(radius_m, g.cell_count());
                if spacing_m > max_length_m / 4.0 && !levels.is_empty() {
                    break;
                }
                let finer: &dyn SphereGrid = match &prev {
                    Some(p) => p,
                    None => fine,
                };
                let stencils: Vec<InterpStencil> = finer
                    .positions()
                    .par_iter()
                    .map(|&p| g.interpolation_stencil(p))
                    .collect();
                // Transpose the stencils (sequential, fixed order).
                let mut count = vec![0usize; g.cell_count() + 1];
                for st in &stencils {
                    for t in 0..3 {
                        if st.weights[t] > 0.0 {
                            count[st.cells[t] as usize + 1] += 1;
                        }
                    }
                }
                for i in 0..g.cell_count() {
                    count[i + 1] += count[i];
                }
                let mut fill = count.clone();
                let mut children = vec![(0 as CellId, 0.0); count[g.cell_count()]];
                for (x, st) in stencils.iter().enumerate() {
                    for t in 0..3 {
                        if st.weights[t] > 0.0 {
                            let c = st.cells[t] as usize;
                            children[fill[c]] = (x as CellId, finer.areas()[x] * st.weights[t]);
                            fill[c] += 1;
                        }
                    }
                }
                for c in 0..g.cell_count() {
                    let span = &mut children[count[c]..count[c + 1]];
                    let total: f64 = span.iter().map(|x| x.1).sum();
                    span.iter_mut().for_each(|x| x.1 /= total);
                }
                let h = radius_m * g.center_distances().iter().sum::<f64>()
                    / g.center_distances().len() as f64;
                levels.push(CoarseLevel {
                    spacing_m,
                    hat_l2: h * h / 4.0,
                    ops: DiffusionOps::new(&g, radius_m),
                    child_offsets: count,
                    children,
                    stencils,
                });
                prev = Some(g);
            }
        }
        Cascade {
            fine_spacing_m,
            fine_ops: DiffusionOps::new(fine, radius_m),
            levels,
        }
    }

    pub fn fine_spacing_m(&self) -> f64 {
        self.fine_spacing_m
    }

    /// Level index (0 = fine, i = levels[i − 1]) for smoothing length² `l2`.
    fn level_for(&self, l2: f64) -> usize {
        let mut best = 0;
        for (i, lv) in self.levels.iter().enumerate() {
            if lv.spacing_m <= l2.sqrt() / 4.0 {
                best = i + 1;
            }
        }
        best
    }

    /// Smoothing length² added by restricting to level `i`, or by
    /// interpolating back from it.
    fn hat_l2(&self, i: usize) -> f64 {
        self.levels[i - 1].hat_l2
    }

    /// `out[x] += w(x)·(G_ℓ c)(x)` for each smoothing length² in `l2s`
    /// (ascending), with `w(x, i)` the weight of length i at fine cell x.
    /// `c` and `out` are `k`-component, interleaved per cell.
    pub fn accumulate(
        &self,
        k: usize,
        c: &[f64],
        l2s: &[f64],
        w: impl Fn(usize, usize) -> f64 + Sync,
        out: &mut [f64],
    ) {
        let mut field = c.to_vec();
        let mut scratch = Vec::new();
        let mut level = 0usize;
        let mut done = 0.0; // smoothing length² applied to `field`
        for (i, &l2) in l2s.iter().enumerate() {
            let target_level = self.level_for(l2).max(level);
            while level < target_level {
                let lv = &self.levels[level];
                let mut coarse = vec![0.0; (lv.child_offsets.len() - 1) * k];
                coarse.par_chunks_mut(k).enumerate().for_each(|(p, o)| {
                    for &(ch, wt) in &lv.children[lv.child_offsets[p]..lv.child_offsets[p + 1]] {
                        for (comp, x) in o.iter_mut().enumerate() {
                            *x += wt * field[ch as usize * k + comp];
                        }
                    }
                });
                field = coarse;
                level += 1;
                done += self.hat_l2(level);
            }
            // Interpolating back to the fine grid adds a hat's worth per level.
            let back: f64 = (1..=level).map(|j| self.hat_l2(j)).sum();
            let want = l2 - back;
            if want > done {
                let ops = if level == 0 {
                    &self.fine_ops
                } else {
                    &self.levels[level - 1].ops
                };
                ops.diffuse(k, &mut field, &mut scratch, want - done);
                done = want;
            }
            // Prolong to the finest coarse level, then fuse the last step.
            let mut up = std::borrow::Cow::Borrowed(&field);
            for j in (1..level).rev() {
                let st = &self.levels[j].stencils;
                let mut finer = vec![0.0; st.len() * k];
                finer.par_chunks_mut(k).enumerate().for_each(|(x, o)| {
                    let s = &st[x];
                    for (comp, v) in o.iter_mut().enumerate() {
                        *v = (0..3)
                            .map(|t| s.weights[t] * up[s.cells[t] as usize * k + comp])
                            .sum();
                    }
                });
                up = std::borrow::Cow::Owned(finer);
            }
            let up = &*up;
            out.par_chunks_mut(k).enumerate().for_each(|(x, o)| {
                let wx = w(x, i);
                if wx == 0.0 {
                    return;
                }
                if level == 0 {
                    for (comp, v) in o.iter_mut().enumerate() {
                        *v += wx * up[x * k + comp];
                    }
                } else {
                    let s = &self.levels[0].stencils[x];
                    for (comp, v) in o.iter_mut().enumerate() {
                        let val: f64 = (0..3)
                            .map(|t| s.weights[t] * up[s.cells[t] as usize * k + comp])
                            .sum();
                        *v += wx * val;
                    }
                }
            });
        }
    }
}

/// Mixture weights for a range of received N1 within one epoch.
#[derive(Debug, Clone)]
pub struct EpochWeights {
    /// Received N1 values, ascending, the first > 0.
    dn1: Vec<f64>,
    /// Weights on the smoothing nodes for each value.
    dists: Vec<Dist>,
}

impl EpochWeights {
    /// Tabulate for received N1 from `max_dn1`·10⁻⁴ to `max_dn1`, four per
    /// decade. `table` nodes carry the compound-Poisson sums; `smooth` nodes
    /// are the lengths² that are actually smoothed.
    pub fn new(
        kernel: &JumpKernel,
        table: &LogNodes,
        smooth: &LogNodes,
        max_dn1: f64,
    ) -> Option<Self> {
        if max_dn1.is_nan() || max_dn1 <= 0.0 || kernel.jumps.is_empty() {
            return None;
        }
        let entries = 17;
        let dn1: Vec<f64> = (0..entries)
            .rev()
            .map(|i| max_dn1 * det::pow(10.0, -(i as f64) / 4.0))
            .collect();
        let dists = dn1
            .iter()
            .map(|&x| {
                let jumps: Vec<(f64, f64)> =
                    kernel.jumps.iter().map(|&(s, m)| (s, m * x)).collect();
                smooth.project(table, &compound_poisson(table, &jumps))
            })
            .collect();
        Some(EpochWeights { dn1, dists })
    }

    /// (lower entry, fraction toward the next) for received N1 `x`;
    /// `None` for x ≤ 0. Below the first entry the weights are linear
    /// between identity and that entry.
    pub fn locate(&self, x: f64) -> Option<(isize, f64)> {
        if x.is_nan() || x <= 0.0 {
            return None;
        }
        if x <= self.dn1[0] {
            return Some((-1, x / self.dn1[0]));
        }
        let last = self.dn1.len() - 1;
        if x >= self.dn1[last] {
            return Some((last as isize, 0.0));
        }
        let j = self.dn1.partition_point(|&v| v <= x) - 1;
        let f = det::ln(x / self.dn1[j]) / det::ln(self.dn1[j + 1] / self.dn1[j]);
        Some((j as isize, f))
    }

    /// Weight of smoothing node `i` (None: the identity) at a located point.
    pub fn weight(&self, at: (isize, f64), node: Option<usize>) -> f64 {
        let get = |j: isize| -> f64 {
            if j < 0 {
                return if node.is_none() { 1.0 } else { 0.0 };
            }
            let d = &self.dists[j as usize];
            match node {
                None => d.zero,
                Some(i) => d.p[i],
            }
        };
        let (j, f) = at;
        if f == 0.0 {
            get(j)
        } else {
            (1.0 - f) * get(j) + f * get(j + 1)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::Vec3;
    use crate::rng::SplitMix64;

    fn one_bin_supply() -> DepthSupply {
        let bins = [SmallCraters {
            per_n1_km2: 1.0,
            diameter_km: 1.0,
            ejecta_km3: 0.01,
        }];
        let spec = KernelSpec {
            extent: 3.0,
            distal_extent: 30.0,
            layer_m: 1.0,
            range_steps: 64,
            bins_per_decade: 8.0,
        };
        let prov = super::super::provenance::Provenance::new(16, 129);
        DepthSupply::new(&bins, &spec, |_| 0.5, &prov, |_| (100.0, 250.0), 4.0)
    }

    #[test]
    fn depth_supply_digs_the_cavity_below_the_surface_layer() {
        let ds = one_bin_supply();
        assert_eq!(ds.edges_m.first(), Some(&1.0));
        assert!((ds.edges_m.last().unwrap() - 100.0).abs() < 1e-9);
        // (π/2)·re²·de per crater, less the top metre. The cavity is
        // binned in 16 depth bins and spread evenly inside each, so the top
        // metre is 1/6.25 of the top bin's share, 2b − b² at b = 1/16.
        let b = 1.0 / 16.0;
        let want =
            1e-6 * 0.5 * crate::math::PI * 250.0 * 250.0 * 100.0 * (1.0 - (2.0 * b - b * b) / 6.25);
        let got: f64 = ds.dug_per_n1_m.iter().sum();
        assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
        // Per metre of depth, the paraboloid digs less the deeper it goes
        // (evenly within the top bin).
        let per_m: Vec<f64> = ds
            .dug_per_n1_m
            .iter()
            .zip(ds.edges_m.windows(2))
            .map(|(v, e)| v / (e[1] - e[0]))
            .collect();
        assert!(
            per_m.windows(2).all(|w| w[1] <= w[0] * (1.0 + 1e-12))
                && per_m[0] > 3.0 * per_m[per_m.len() - 1],
            "{per_m:?}"
        );
    }

    #[test]
    fn depth_supply_brings_up_mostly_shallow_material() {
        let ds = one_bin_supply();
        let per_m: Vec<f64> = ds
            .rate_per_n1
            .iter()
            .zip(ds.edges_m.windows(2))
            .map(|(v, e)| v / (e[1] - e[0]))
            .collect();
        assert!(per_m.iter().all(|&x| x > 0.0));
        assert!(per_m.windows(2).all(|w| w[1] < w[0]), "{per_m:?}");
        // The interior alone renews n·π·R² of the layer (all depths
        // below it); the blanket adds to that.
        let zeta = 1.0 / 100.0;
        let interior = 1e-6 * crate::math::PI * 500.0 * 500.0 * (1.0 - (2.0 * zeta - zeta * zeta));
        let total: f64 = ds.rate_per_n1.iter().sum();
        assert!(total > interior, "{total} vs {interior}");
    }

    #[test]
    fn volume_kernel_lands_dug_material_around_the_crater() {
        let bins = [SmallCraters {
            per_n1_km2: 1.0,
            diameter_km: 1.0,
            ejecta_km3: 0.01,
        }];
        let spec = KernelSpec {
            extent: 3.0,
            distal_extent: 30.0,
            layer_m: 1.0,
            range_steps: 64,
            bins_per_decade: 8.0,
        };
        let vk = VolumeKernel::new(&bins, &spec, |_| (100.0, 250.0)).unwrap();
        let share: f64 = vk.jumps.iter().map(|j| j.1).sum();
        assert!((share - 1.0).abs() < 1e-12);
        // Between the rim (500 m) and 3 radii: volume per ring ∝ q·q⁻³ dq,
        // so the mean q² is ∫dq / ∫q⁻² dq = 2 / (2/3) = 3.
        let rms = vk.rms_jump_m();
        let want = 500.0 * 3.0f64.sqrt();
        assert!((rms - want).abs() < 0.01 * want, "{rms} vs {want}");
        assert!(
            vk.jumps
                .iter()
                .all(|j| j.0 >= 500.0 * 500.0 * 0.99 && j.0 <= 1500.0 * 1500.0 * 1.01)
        );
        // Placed on smoothing nodes, the mean length² is kept.
        let nodes = LogNodes::new(1e4, 1e8, 4.0);
        let d = vk.weights(&nodes);
        let mean: f64 = (0..nodes.n).map(|i| d.p[i] * nodes.value(i)).sum();
        assert!((mean - rms * rms).abs() < 1e-9 * mean);
        // Nothing digs below the layer: no kernel.
        assert!(VolumeKernel::new(&bins, &spec, |_| (0.5, 2.0)).is_none());
    }

    #[test]
    fn compound_poisson_keeps_mass_and_mean() {
        let nodes = LogNodes::new(1.0, 1e8, 6.0);
        let jumps = [(3.0, 40.0), (250.0, 2.0), (1e4, 0.3), (2e6, 0.01)];
        let d = compound_poisson(&nodes, &jumps);
        let mass = d.zero + d.p.iter().sum::<f64>();
        assert!((mass - 1.0).abs() < 1e-12, "mass {mass}");
        let mean: f64 =
            d.p.iter()
                .enumerate()
                .map(|(j, p)| p * nodes.value(j))
                .sum();
        let want: f64 = jumps.iter().map(|j| j.0 * j.1).sum();
        assert!((mean / want - 1.0).abs() < 1e-9, "mean {mean} vs {want}");
        // No jumps with probability e^(−Σm) ≈ 0 here; with small rates it is
        // the first-order expansion.
        let small = [(10.0, 1e-4), (1e5, 2e-4)];
        let d = compound_poisson(&nodes, &small);
        assert!((d.zero - (-3e-4f64).exp()).abs() < 1e-9, "zero {}", d.zero);
        let mut first = nodes.empty();
        nodes.place(10.0, 1e-4, &mut first);
        nodes.place(1e5, 2e-4, &mut first);
        for j in 0..nodes.n {
            assert!((d.p[j] - first.p[j]).abs() < 1e-7, "node {j}");
        }
    }

    #[test]
    fn small_crater_kernel_lands_the_ejecta_volume_in_the_blanket() {
        let bins = small_crater_bins(20.0, 1.0, 0.0, 400);
        let spec = KernelSpec {
            extent: 4.0,
            distal_extent: 100.0,
            layer_m: 1.0,
            range_steps: 128,
            bins_per_decade: 8.0,
        };
        let k = JumpKernel::new(&bins, &spec, |r| 0.0183 * (r / 1000.0).powf(0.87));
        let volume: f64 = bins
            .iter()
            .map(|b| b.per_n1_km2 * b.ejecta_km3)
            .sum::<f64>()
            * 1000.0;
        assert!(
            (k.blanket_m / volume - 1.0).abs() < 1e-3,
            "{} vs {volume}",
            k.blanket_m
        );
        // Most replacements are by short jumps; some reach far.
        assert!(k.rate_beyond(1e4) < 0.2 * k.total_rate());
        assert!(k.rate_beyond(1e5) > 0.0);
    }

    fn grid_cascade(level: u32, radius: f64) -> (GeodesicGrid, Cascade) {
        let g = GeodesicGrid::new(level).unwrap();
        let c = Cascade::new(&g, radius, 4.0 * radius);
        (g, c)
    }

    #[test]
    fn cascade_keeps_constants_and_positivity_and_gives_the_requested_spread() {
        let radius = 1.0e6;
        let (g, cas) = grid_cascade(6, radius);
        let n = g.cell_count();
        let s = cas.fine_spacing_m();
        // Fine level, one and two levels coarser.
        let l2s = [(3.0 * s).powi(2), (9.0 * s).powi(2), (18.0 * s).powi(2)];
        let levels: Vec<usize> = l2s.iter().map(|&l| cas.level_for(l)).collect();
        assert_eq!(levels, vec![0, 1, 2]);
        // Constants.
        let c = vec![0.25; n * 2];
        for i in 0..l2s.len() {
            let mut out = vec![0.0; n * 2];
            cas.accumulate(2, &c, &l2s, |_, j| if j == i { 1.0 } else { 0.0 }, &mut out);
            assert!(out.iter().all(|v| (v - 0.25).abs() < 1e-12));
        }
        // A point (away from the twelve pentagons): non-negative, mass kept,
        // and the spread of the heat kernel on the sphere, whose mean chord²
        // is 2(1 − exp(−ℓ²/2R²))·R², plus the cell's own (≈ s²/6).
        let x0 = g.locate(Vec3::new(0.3, 0.5, 0.8));
        let p0 = g.positions()[x0 as usize];
        let mut c = vec![0.0; n];
        c[x0 as usize] = 1.0 / g.areas()[x0 as usize];
        for (i, &l2) in l2s.iter().enumerate() {
            let mut out = vec![0.0; n];
            cas.accumulate(1, &c, &l2s, |_, j| if j == i { 1.0 } else { 0.0 }, &mut out);
            assert!(out.iter().all(|&v| v >= -1e-12));
            let mass: f64 = out.iter().zip(g.areas()).map(|(v, a)| v * a).sum();
            assert!((mass - 1.0).abs() < 0.02, "ℓ²={l2}: mass {mass}");
            let chord2: f64 = out
                .iter()
                .zip(g.areas())
                .zip(g.positions())
                .map(|((v, a), p)| v * a * 2.0 * (1.0 - p.dot(p0)) * radius * radius)
                .sum::<f64>()
                / mass;
            let want =
                2.0 * (1.0 - (-l2 / (2.0 * radius * radius)).exp()) * radius * radius + s * s / 6.0;
            assert!(
                (chord2 / want - 1.0).abs() < 0.08,
                "ℓ²={l2}: {chord2} vs {want}"
            );
        }
    }

    /// The mixture of smoothings matches a direct Monte Carlo of the jump
    /// walk (Gaussian jumps, as the model assumes) across a hemisphere step.
    #[test]
    fn mixing_matches_a_monte_carlo_walk_across_a_step() {
        let radius = 1.0e6;
        let (g, cas) = grid_cascade(5, radius);
        let n = g.cell_count();
        let s = cas.fine_spacing_m();
        let kernel = JumpKernel {
            jumps: vec![
                ((0.3 * s).powi(2), 30.0),
                ((2.0 * s).powi(2), 1.5),
                ((5.0 * s).powi(2), 0.4),
                ((9.0 * s).powi(2), 0.2),
            ],
            blanket_m: 0.0,
        };
        let table = LogNodes::new((0.05 * s).powi(2), (4.0 * radius).powi(2), 6.0);
        let smooth = LogNodes::new((0.5 * s).powi(2), (4.0 * radius).powi(2), 2.0);
        let ew = EpochWeights::new(&kernel, &table, &smooth, 1.0).unwrap();
        let step = |p: Vec3| if p.z > 0.0 { 1.0 } else { 0.0 };
        let c: Vec<f64> = g.positions().iter().map(|&p| step(p)).collect();
        let at = ew.locate(1.0).unwrap();
        let l2s: Vec<f64> = (0..smooth.n).map(|i| smooth.value(i)).collect();
        let mut out: Vec<f64> = c.iter().map(|v| v * ew.weight(at, None)).collect();
        cas.accumulate(1, &c, &l2s, |_, i| ew.weight(at, Some(i)), &mut out);
        // Monte Carlo at cells near the step.
        let mut rng = SplitMix64::new(7);
        let poisson = |rng: &mut SplitMix64, m: f64| {
            let (mut k, mut p, l) = (0u32, rng.next_f64(), (-m).exp());
            while p > l {
                k += 1;
                p *= rng.next_f64();
            }
            k
        };
        let mut worst: f64 = 0.0;
        for target_z in [-0.12, -0.04, 0.0, 0.03, 0.1] {
            let x = (0..n)
                .min_by(|&a, &b| {
                    let da = (g.positions()[a].z - target_z).abs() + g.positions()[a].x.abs();
                    let db = (g.positions()[b].z - target_z).abs() + g.positions()[b].x.abs();
                    da.total_cmp(&db)
                })
                .unwrap();
            let p0 = g.positions()[x];
            let walkers = 20000;
            let mut hits = 0.0;
            for _ in 0..walkers {
                // Sample inside the start cell's area (as the grid average does)
                // by starting at the centre and adding the jumps.
                let mut p = p0;
                for &(d2, m) in &kernel.jumps {
                    for _ in 0..poisson(&mut rng, m) {
                        // Gaussian jump, per-axis σ² = Δ²/2, in the tangent plane.
                        let sig = (d2 / 2.0).sqrt() / radius;
                        let e1 = if p.z.abs() < 0.9 {
                            Vec3::new(0.0, 0.0, 1.0).cross(p).normalize()
                        } else {
                            Vec3::new(1.0, 0.0, 0.0).cross(p).normalize()
                        };
                        let e2 = p.cross(e1);
                        let (a, b) = (rng.gaussian() * sig, rng.gaussian() * sig);
                        let len = (a * a + b * b).sqrt();
                        if len > 0.0 {
                            let dir = (e1 * a + e2 * b) * (1.0 / len);
                            p = (p * det::cos(len) + dir * det::sin(len)).normalize();
                        }
                    }
                }
                // The walk samples the gridded initial field.
                hits += c[g.locate(p) as usize];
            }
            let mc = hits / walkers as f64;
            worst = worst.max((mc - out[x]).abs());
        }
        assert!(worst < 0.03, "worst difference {worst}");
    }
}

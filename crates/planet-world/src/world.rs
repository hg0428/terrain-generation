//! The world function for elevation and land/water coverage (slice part 1).
//!
//! **Footprint.** `footprint_m` is the standard deviation σ of a Gaussian kernel on the surface;
//! 0 asks for the unblurred value at the point. For σ comparable to the radius the kernel is
//! the sphere's heat kernel with time σ²/2, which is what the record pyramid computes.
//!
//! **Elevation** is the record's smooth base (the conservative interpolant, blended into the
//! blurred pyramid as the footprint grows past the record's spacing) plus detail bands
//! (`bands`), each scaled by its measured transfer β at this footprint. Bands far below the
//! footprint are not evaluated and contribute only statistics.
//!
//! **What is exact.** Every value is a pure function of (record, parameters, point, footprint):
//! independent of query order, batching and threads. `edge_halfwidth_m` bounds
//! |elevation_m − true elevation at the point| exactly, so the true coast (or any contour)
//! always lies where |elevation − level| ≤ edge_halfwidth_m at every footprint.
//!
//! **What is approximate.** The blurred value against the true footprint mean of the finer
//! values (bands are not band-limited; pyramid levels are discretised diffusion), and
//! `land_fraction`, a Gaussian estimate from the blurred value and the unresolved variance.
//! The consistency tests measure both.

use crate::bands::{
    BandSet, CUTOFF_X, NOISE_BOUND, NOISE_GRAD_STD, NOISE_STD, gradient_beta, value_beta,
};
use crate::hash::tag;
use crate::interp::{CellField, Conservation, Gather, Pyramid, Support, conservative_field};
use crate::point::{BodyPoint, PointError};
use crate::record::Record;
use planet_core::grid::ops::surface_gradient;
use planet_core::math::Vec3;
use rayon::prelude::*;
use std::sync::Arc;

/// Version of everything that turns a record into values: hash fold, interpolant, pyramid,
/// bands, transfer tables and stand-ins. Saved worlds pin it (design §11.9).
pub const GENERATOR_VERSION: &str = "planet-world/slice-1";

/// Parameters of the world function. Every default is chosen, not measured, unless noted.
#[derive(Debug, Clone, PartialEq)]
pub struct WorldParams {
    /// Hurst exponent of the detail spectrum: amplitude falls by 2^−H per octave. Chosen
    /// 0.75, inside the 0.7–0.9 often quoted for terrain (recalled, not checked).
    pub hurst: f64,
    /// Finest band spacing 2^exp m. −7 ≈ 8 mm.
    pub finest_band_exp: i32,
    /// Stand-in for local relief (schema §12): the top band's standard deviation is this
    /// factor × the record's slope × the top band's spacing, clamped to [min, max].
    pub relief_slope_factor: f64,
    pub relief_min_m: f64,
    pub relief_max_m: f64,
    /// Support radius of the record interpolant in record spacings.
    pub support_factor: f64,
    /// Iterations of the conservative correction, and the subdivision of its Voronoi
    /// quadrature (sub-triangles per fan-triangle edge).
    /// Target for the largest cell-mean error, as a fraction of the data range (a numerical
    /// target, not a physical one), and the solver's iteration limit (0: no correction).
    pub conservation_tolerance: f64,
    pub conservation_max_iterations: usize,
    pub quadrature_subdivision: usize,
}

impl Default for WorldParams {
    fn default() -> Self {
        Self {
            hurst: 0.75,
            finest_band_exp: -7,
            relief_slope_factor: 0.3,
            relief_min_m: 5.0,
            relief_max_m: 400.0,
            support_factor: crate::interp::SUPPORT_FACTOR,
            conservation_tolerance: 1e-6,
            conservation_max_iterations: 200,
            quadrature_subdivision: 4,
        }
    }
}

/// What building the world function measured.
#[derive(Debug, Clone)]
pub struct BuildReport {
    pub conservation: Conservation,
    pub pyramid_sigmas_m: Vec<f64>,
    pub band_exps: (i32, i32),
    pub record_spacing_m: f64,
    pub seconds: f64,
}

/// Quantities at one point and footprint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Elevation above the reference radius, blurred over the footprint (m).
    pub elevation_m: f64,
    /// Variance of the elevation below the footprint around `elevation_m` (m²).
    pub elevation_variance_m2: f64,
    /// Mean surface slope (dz/ds, m/m) towards east and north.
    pub slope_east: f64,
    pub slope_north: f64,
    /// Variance of the slope below the footprint, summed over both components.
    pub slope_variance: f64,
    /// Exact bound on |elevation_m − true elevation at this point| (m).
    pub edge_halfwidth_m: f64,
    /// Estimated fraction of the footprint above sea level. `None` without a sea.
    pub land_fraction: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum SampleError {
    #[error(transparent)]
    Point(#[from] PointError),
    #[error("footprint {0} m must be finite and ≥ 0")]
    Footprint(f64),
}

/// The world function over one record.
#[derive(Debug, Clone)]
pub struct World {
    pub record: Arc<Record>,
    pub params: WorldParams,
    support: Support,
    base: CellField,
    relief: CellField,
    pyramid: Pyramid,
    bands: BandSet,
    radius_m: f64,
    sea_level_m: Option<f64>,
}

#[inline]
fn smooth(s: f64) -> f64 {
    let s = s.clamp(0.0, 1.0);
    s * s * (3.0 - 2.0 * s)
}

/// Standard normal CDF.
#[inline]
fn phi(z: f64) -> f64 {
    0.5 * libm::erfc(-z * std::f64::consts::FRAC_1_SQRT_2)
}

struct Base {
    mean: f64,
    mean_sq: f64,
    /// Tangential gradient per radian.
    grad: Vec3,
}

impl World {
    pub fn new(record: Arc<Record>, params: WorldParams) -> (Self, BuildReport) {
        let t0 = std::time::Instant::now();
        let radius_m = record.manifest.reference_radius_m;
        let support = Support::new(record.grid.clone(), params.support_factor);
        let z = &record.surface_elevation_m;
        let (base, conservation) = conservative_field(
            &support,
            z,
            params.quadrature_subdivision,
            params.conservation_tolerance,
            params.conservation_max_iterations,
        );
        let spacing_m = support.spacing * radius_m;
        let top_exp = libm::floor(libm::log2(spacing_m)) as i32;
        let top_spacing = libm::exp2(top_exp as f64);
        let grad = surface_gradient(&*record.grid, z, radius_m);
        let relief = CellField::flat(
            grad.iter()
                .map(|g| {
                    (params.relief_slope_factor * g.length() * top_spacing)
                        .clamp(params.relief_min_m, params.relief_max_m)
                })
                .collect(),
        );
        let pyramid = Pyramid::build(&support, z, radius_m, std::f64::consts::PI * radius_m);
        let bands = BandSet::new(
            record.manifest.seed,
            tag("terrain.elevation"),
            top_exp,
            params.finest_band_exp.min(top_exp),
            params.hurst,
        );
        let report = BuildReport {
            conservation,
            pyramid_sigmas_m: pyramid.levels.iter().map(|l| l.sigma_m).collect(),
            band_exps: (top_exp, params.finest_band_exp.min(top_exp)),
            record_spacing_m: spacing_m,
            seconds: t0.elapsed().as_secs_f64(),
        };
        let sea_level_m = record.manifest.sea_level_m;
        (
            Self {
                record,
                params,
                support,
                base,
                relief,
                pyramid,
                bands,
                radius_m,
                sea_level_m,
            },
            report,
        )
    }

    pub fn radius_m(&self) -> f64 {
        self.radius_m
    }

    pub fn sea_level_m(&self) -> Option<f64> {
        self.sea_level_m
    }

    fn level(&self, j: usize, dir: Vec3) -> Base {
        let l = &self.pyramid.levels[j];
        let mut g = Gather::default();
        l.support.gather(dir, &mut g);
        let (mean, grad) = g.eval(&l.mean);
        Base {
            mean,
            mean_sq: g.value(&l.mean_sq),
            grad,
        }
    }

    fn blend(a: Base, b: Base, s: f64) -> Base {
        Base {
            mean: a.mean + (b.mean - a.mean) * s,
            mean_sq: a.mean_sq + (b.mean_sq - a.mean_sq) * s,
            grad: a.grad + (b.grad - a.grad) * s,
        }
    }

    fn base(&self, dir: Vec3, footprint: f64, truth: &Base) -> Base {
        let levels = &self.pyramid.levels;
        let s0 = levels[0].sigma_m;
        if footprint <= 0.5 * s0 {
            return Base {
                mean: truth.mean,
                mean_sq: truth.mean_sq,
                grad: truth.grad,
            };
        }
        let l = libm::log2(footprint / s0);
        if l < 0.0 {
            let t = Base {
                mean: truth.mean,
                mean_sq: truth.mean_sq,
                grad: truth.grad,
            };
            return Self::blend(t, self.level(0, dir), smooth(l + 1.0));
        }
        let j = libm::floor(l) as usize;
        if j + 1 >= levels.len() {
            return self.level(levels.len() - 1, dir);
        }
        Self::blend(
            self.level(j, dir),
            self.level(j + 1, dir),
            smooth(l - j as f64),
        )
    }

    /// Quantities at the surface in the direction of `at`, blurred over `footprint_m`.
    pub fn sample(&self, at: BodyPoint, footprint_m: f64) -> Result<Sample, SampleError> {
        if !(footprint_m.is_finite() && footprint_m >= 0.0) {
            return Err(SampleError::Footprint(footprint_m));
        }
        let dir = at.direction()?;
        let p = BodyPoint::on_sphere(dir, self.radius_m)?;
        let r = self.radius_m;

        let mut g = Gather::default();
        self.support.gather(dir, &mut g);
        let (bt, gbt) = g.eval(&self.base);
        let (relief, grelief) = g.eval(&self.relief);
        let truth = Base {
            mean: bt,
            mean_sq: bt * bt,
            grad: gbt,
        };
        let base = self.base(dir, footprint_m, &truth);
        let base_var = (base.mean_sq - base.mean * base.mean).max(0.0);
        let mut elevation = base.mean;
        let mut grad = base.grad * (1.0 / r);
        let grelief = grelief * (1.0 / r);
        let mut bound = (base.mean - truth.mean).abs();
        let mut var = base_var;
        let mut slope_var = 0.0;
        let g_ratio = NOISE_GRAD_STD / NOISE_STD;
        for band in &self.bands.bands {
            let sigma = relief.max(0.0) * band.rel_amplitude;
            let x = footprint_m / band.spacing_m;
            let sg = sigma * g_ratio / band.spacing_m;
            if x >= CUTOFF_X {
                var += sigma * sigma;
                slope_var += 2.0 * sg * sg;
                bound += sigma * NOISE_BOUND / NOISE_STD;
                continue;
            }
            let (b, bg) = (value_beta(x), gradient_beta(x));
            let (n, g3) = band.eval(p);
            let g3 = Vec3::new(g3[0], g3[1], g3[2]);
            let gt = g3 - dir * g3.dot(dir);
            elevation += b * sigma * n;
            grad = grad + grelief * (b * band.rel_amplitude * n) + gt * (bg * sigma);
            var += sigma * sigma * (1.0 - b * b);
            slope_var += 2.0 * sg * sg * (1.0 - bg * bg);
            bound += sigma * (1.0 - b) * NOISE_BOUND / NOISE_STD;
        }
        let east = Vec3::Z.cross(dir).try_normalize().unwrap_or(Vec3::Y);
        let north = dir.cross(east);
        let land_fraction = self.sea_level_m.map(|sea| {
            let x = elevation - sea;
            let s = var.sqrt();
            if s > 0.0 {
                phi(x / s)
            } else if x > 0.0 {
                1.0
            } else if x < 0.0 {
                0.0
            } else {
                0.5
            }
        });
        Ok(Sample {
            elevation_m: elevation,
            elevation_variance_m2: var,
            slope_east: grad.dot(east),
            slope_north: grad.dot(north),
            slope_variance: slope_var,
            edge_halfwidth_m: bound,
            land_fraction,
        })
    }

    /// Many samples at once, in parallel. Results are in input order and identical to calling
    /// [`sample`](Self::sample) on each.
    pub fn sample_batch(
        &self,
        at: &[BodyPoint],
        footprint_m: &[f64],
    ) -> Vec<Result<Sample, SampleError>> {
        assert_eq!(at.len(), footprint_m.len());
        at.par_iter()
            .zip(footprint_m.par_iter())
            .map(|(&p, &f)| self.sample(p, f))
            .collect()
    }
}

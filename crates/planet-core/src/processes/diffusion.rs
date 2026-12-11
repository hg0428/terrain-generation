//! `core.diffusion`: conservative diffusion of a scalar field on the sphere.
//!
//! Solves ∂φ/∂t = κ∇²φ with a finite-volume scheme on the grid's Voronoi
//! cells:
//!
//! ```text
//! A_i dφ_i/dt = κ Σ_j (ℓ_ij / d_ij) (φ_j − φ_i)
//! ```
//!
//! where `A_i` is the cell area, `ℓ_ij` the shared face length and `d_ij` the
//! centre distance. The ℓ/d ratio is dimensionless, so physical scaling enters
//! only through `A_i = a_i R²`. The flux between two cells is antisymmetric,
//! so ∫φ dA is conserved up to rounding. The process declares that as a
//! conservation law, which the pipeline checks.
//!
//! Time stepping: explicit Euler with `n` equal sub-steps,
//! `dt ≤ min_i A_i / (κ Σ_j ℓ_ij/d_ij)`. That bound is the Gershgorin limit
//! that also keeps the scheme monotone (no new extrema).
//!
//! The scheme is deterministic: each sub-step reads the previous state only, so
//! the parallel update gives the same bits for any thread count.

use crate::field::{FieldData, FieldSpec};
use crate::process::{
    ConservationLaw, Inputs, Process, ProcessContext, ProcessError, parse_params,
};
use crate::units::Unit;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

pub const TYPE_NAME: &str = "core.diffusion";
pub const DESCRIPTION: &str = "Conservative finite-volume diffusion of a scalar field";

/// Refuse runs that would need more sub-steps than this (likely a mistake).
pub const MAX_SUBSTEPS: u64 = 1_000_000;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    pub input: String,
    pub output: String,
    /// Unit symbol of the input (and output) field, e.g. `"m"` or `"K"`.
    pub unit: String,
    /// Diffusivity κ (m²/s).
    pub diffusivity_m2_s: f64,
    /// Simulated duration (s). Give this or `smoothing_length_m`, not both.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub duration_s: Option<f64>,
    /// Convenience: diffuse for t = L² / (4κ), the time over which a point
    /// impulse spreads to a Gaussian of standard deviation ≈ L/√2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smoothing_length_m: Option<f64>,
}

pub struct Diffusion {
    p: Params,
    unit: Unit,
    duration_s: f64,
}

/// Conservative explicit finite-volume diffusion of `values` on the sphere of
/// radius `radius_m`, with diffusivity `kappa` (m²/s) for `duration_s`.
/// Sub-steps under the Gershgorin stability bound. ∫ values dA is conserved to
/// rounding.
pub fn diffuse(
    grid: &dyn crate::grid::SphereGrid,
    radius_m: f64,
    values: &[f64],
    kappa: f64,
    duration_s: f64,
) -> Result<Vec<f64>, String> {
    let n = grid.cell_count();
    let r2 = radius_m * radius_m;
    let offsets = grid.neighbor_offsets();
    let nbrs = grid.neighbor_indices();
    // Dimensionless conductance ℓ/d per directed face.
    let conductance: Vec<f64> = grid
        .face_lengths()
        .iter()
        .zip(grid.center_distances())
        .map(|(l, d)| l / d)
        .collect();
    let phys_area: Vec<f64> = grid.areas().iter().map(|a| a * r2).collect();
    let mut phi = values.to_vec();
    if duration_s == 0.0 || kappa == 0.0 {
        return Ok(phi);
    }
    // Stable step from the Gershgorin bound.
    let mut dt_max = f64::INFINITY;
    for c in 0..n {
        let s: f64 = conductance[offsets[c] as usize..offsets[c + 1] as usize]
            .iter()
            .sum();
        dt_max = dt_max.min(phys_area[c] / (kappa * s));
    }
    let steps = (duration_s / dt_max).ceil().max(1.0);
    if steps > MAX_SUBSTEPS as f64 {
        return Err(format!(
            "needs {steps:.0} sub-steps (limit {MAX_SUBSTEPS}); reduce duration or use a coarser grid"
        ));
    }
    let steps = steps as u64;
    let dt = duration_s / steps as f64;
    let mut next = vec![0.0; n];
    for _ in 0..steps {
        next.par_iter_mut().enumerate().for_each(|(c, out)| {
            let mut flux = 0.0;
            for k in offsets[c] as usize..offsets[c + 1] as usize {
                flux += conductance[k] * (phi[nbrs[k] as usize] - phi[c]);
            }
            *out = phi[c] + dt * kappa * flux / phys_area[c];
        });
        std::mem::swap(&mut phi, &mut next);
    }
    Ok(phi)
}

/// Smooth with a Gaussian-like kernel of length `length_m` (the diffusion
/// length √(4κt) of [`diffuse`]); conserves ∫ values dA.
pub fn smooth(
    grid: &dyn crate::grid::SphereGrid,
    radius_m: f64,
    values: &[f64],
    length_m: f64,
) -> Result<Vec<f64>, String> {
    diffuse(grid, radius_m, values, 1.0, length_m * length_m / 4.0)
}

/// Like [`smooth`], but for lengths much larger than the cell spacing: the
/// field is restricted to a coarser geodesic grid whose spacing is at most
/// `length_m / 4`, smoothed there, and interpolated back. The result is a
/// smooth field (detail below the coarse spacing is lost, which a smoothing of
/// this length removes anyway); the integral is preserved only approximately.
/// Returns the smoothed values and the coarse level used, if any.
pub fn smooth_multires(
    grid: &dyn crate::grid::SphereGrid,
    radius_m: f64,
    values: &[f64],
    length_m: f64,
) -> Result<(Vec<f64>, Option<u32>), String> {
    use crate::grid::{GeodesicGrid, transfer};
    // Level of the input grid if it is a geodesic grid (10·4^L + 2 cells).
    let n = grid.cell_count();
    let fine_level = (0..=14u32).find(|&l| 10 * 4usize.pow(l) + 2 == n);
    // Coarsest level whose mean spacing is ≤ length/4.
    let spacing =
        |l: u32| radius_m * (4.0 * crate::math::PI / (10.0 * 4f64.powi(l as i32) + 2.0)).sqrt();
    let target = (0..=14u32)
        .find(|&l| spacing(l) <= length_m / 4.0)
        .unwrap_or(14);
    match fine_level {
        Some(fine) if target + 1 < fine => {
            let coarse = GeodesicGrid::new(target).map_err(|e| e.to_string())?;
            let parents = transfer::parent_map(grid, &coarse);
            let c = transfer::restrict_mean(grid, &coarse, &parents, values);
            // Cell averaging and linear interpolation each add a variance of
            // about s²/12 per axis (box kernel of width s), i.e. σ² ≈ s²/6 in
            // total; with σ² = ℓ²/2 that is ℓ² ≈ s²/3, removed from the
            // smoothing still to apply.
            let cell = spacing(target);
            let rest = (length_m * length_m - cell * cell / 3.0).max(0.0).sqrt();
            let s = smooth(&coarse, radius_m, &c, rest)?;
            Ok((transfer::prolong_linear(&coarse, grid, &s), Some(target)))
        }
        _ => Ok((smooth(grid, radius_m, values, length_m)?, None)),
    }
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let err = |m: &str| Err(ProcessError::InvalidParams(format!("{TYPE_NAME}: {m}")));
    let Some(unit) = Unit::parse(&p.unit) else {
        return err(&format!("unknown unit '{}'", p.unit));
    };
    if !(p.diffusivity_m2_s.is_finite() && p.diffusivity_m2_s > 0.0) {
        return err("diffusivity_m2_s must be positive");
    }
    if p.input == p.output {
        return err("input and output must be different fields");
    }
    let duration_s = match (p.duration_s, p.smoothing_length_m) {
        (Some(t), None) if t.is_finite() && t >= 0.0 => t,
        (None, Some(l)) if l.is_finite() && l >= 0.0 => l * l / (4.0 * p.diffusivity_m2_s),
        _ => return err("give exactly one of duration_s or smoothing_length_m (non-negative)"),
    };
    Ok(Box::new(Diffusion {
        p,
        unit,
        duration_s,
    }))
}

impl Process for Diffusion {
    fn type_name(&self) -> &'static str {
        TYPE_NAME
    }
    fn version(&self) -> u32 {
        1
    }
    fn params_json(&self) -> serde_json::Value {
        serde_json::to_value(&self.p).expect("serializable")
    }
    fn inputs(&self) -> Vec<FieldSpec> {
        vec![FieldSpec::scalar(
            &self.p.input,
            self.unit.clone(),
            "Field to diffuse",
        )]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        vec![FieldSpec::scalar(
            &self.p.output,
            self.unit.clone(),
            format!("'{}' after diffusion", self.p.input),
        )]
    }
    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        vec![ConservationLaw::ScalarIntegral {
            input: self.p.input.clone(),
            output: self.p.output.clone(),
            rel_tolerance: 1e-9,
        }]
    }

    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let phi = inputs.scalar(&self.p.input)?;
        let out = diffuse(
            ctx.grid,
            ctx.radius_m(),
            phi,
            self.p.diffusivity_m2_s,
            self.duration_s,
        )
        .map_err(|e| ProcessError::Failed(format!("{TYPE_NAME}: {e}")))?;
        Ok(vec![FieldData::Scalar(out)])
    }
}

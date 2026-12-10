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
use crate::process::{ConservationLaw, Inputs, Process, ProcessContext, ProcessError, parse_params};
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
    Ok(Box::new(Diffusion { p, unit, duration_s }))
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
        vec![FieldSpec::scalar(&self.p.input, self.unit.clone(), "Field to diffuse")]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        vec![FieldSpec::scalar(&self.p.output, self.unit.clone(), format!("'{}' after diffusion", self.p.input))]
    }
    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        vec![ConservationLaw::ScalarIntegral {
            input: self.p.input.clone(),
            output: self.p.output.clone(),
            rel_tolerance: 1e-9,
        }]
    }

    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let g = ctx.grid;
        let n = g.cell_count();
        let r2 = ctx.radius_m() * ctx.radius_m();
        let kappa = self.p.diffusivity_m2_s;
        let offsets = g.neighbor_offsets();
        let nbrs = g.neighbor_indices();
        // Dimensionless conductance ℓ/d per directed face.
        let conductance: Vec<f64> = g.face_lengths().iter().zip(g.center_distances()).map(|(l, d)| l / d).collect();
        let phys_area: Vec<f64> = g.areas().iter().map(|a| a * r2).collect();

        // Stable step from the Gershgorin bound.
        let mut dt_max = f64::INFINITY;
        for c in 0..n {
            let s: f64 = conductance[offsets[c] as usize..offsets[c + 1] as usize].iter().sum();
            dt_max = dt_max.min(phys_area[c] / (kappa * s));
        }
        let mut phi = inputs.scalar(&self.p.input)?.to_vec();
        if self.duration_s == 0.0 {
            return Ok(vec![FieldData::Scalar(phi)]);
        }
        let steps = (self.duration_s / dt_max).ceil().max(1.0);
        if steps > MAX_SUBSTEPS as f64 {
            return Err(ProcessError::Failed(format!(
                "{TYPE_NAME}: needs {steps:.0} sub-steps (limit {MAX_SUBSTEPS}); reduce duration or use a coarser grid"
            )));
        }
        let steps = steps as u64;
        let dt = self.duration_s / steps as f64;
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
        Ok(vec![FieldData::Scalar(phi)])
    }
}

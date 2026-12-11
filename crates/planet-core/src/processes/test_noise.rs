//! `core.test_noise`: **placeholder** elevation from 3D fractal noise.
//!
//! This exists to exercise the grid, pipeline, storage and export in
//! milestone 1. It is not a terrain model: real elevation comes from
//! tectonics and landscape evolution (milestones 2–3).

use crate::field::{FieldData, FieldSpec};
use crate::noise::{Fbm3, FbmParams};
use crate::process::{Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::units::Unit;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

pub const TYPE_NAME: &str = "core.test_noise";
pub const DESCRIPTION: &str = "Placeholder: fractal 3D noise elevation (milestone 1 only)";

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Output field name.
    pub output: String,
    /// Scale of the noise (m). Normalized fBm rarely exceeds ±0.5, so the
    /// typical range is about ±amplitude/2.
    #[serde(default = "default_amplitude")]
    pub amplitude_m: f64,
    /// Constant added to every value (m).
    #[serde(default)]
    pub offset_m: f64,
    #[serde(default = "default_octaves")]
    pub octaves: u32,
    /// Base frequency in cycles per planet radius.
    #[serde(default = "default_frequency")]
    pub frequency: f64,
    #[serde(default = "default_lacunarity")]
    pub lacunarity: f64,
    #[serde(default = "default_gain")]
    pub gain: f64,
}

fn default_amplitude() -> f64 {
    8000.0
}
fn default_octaves() -> u32 {
    8
}
fn default_frequency() -> f64 {
    1.5
}
fn default_lacunarity() -> f64 {
    2.0
}
fn default_gain() -> f64 {
    0.5
}

pub struct TestNoise {
    p: Params,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    for (name, x) in [
        ("amplitude_m", p.amplitude_m),
        ("offset_m", p.offset_m),
        ("frequency", p.frequency),
        ("lacunarity", p.lacunarity),
        ("gain", p.gain),
    ] {
        if !x.is_finite() {
            return Err(ProcessError::InvalidParams(format!(
                "{TYPE_NAME}: {name} must be finite"
            )));
        }
    }
    if !(1..=24).contains(&p.octaves) {
        return Err(ProcessError::InvalidParams(format!(
            "{TYPE_NAME}: octaves must be 1–24"
        )));
    }
    if p.frequency <= 0.0 || p.lacunarity <= 0.0 || p.gain <= 0.0 {
        return Err(ProcessError::InvalidParams(format!(
            "{TYPE_NAME}: frequency, lacunarity and gain must be positive"
        )));
    }
    Ok(Box::new(TestNoise { p }))
}

impl Process for TestNoise {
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
        Vec::new()
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        vec![FieldSpec::scalar(
            &self.p.output,
            Unit::meter(),
            "Placeholder elevation from fractal noise, relative to datum",
        )]
    }
    fn run(&self, ctx: &ProcessContext, _inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let fbm = Fbm3::new(
            ctx.seed,
            FbmParams {
                octaves: self.p.octaves,
                frequency: self.p.frequency,
                lacunarity: self.p.lacunarity,
                gain: self.p.gain,
            },
        );
        let values: Vec<f64> = ctx
            .grid
            .positions()
            .par_iter()
            .map(|&pos| self.p.offset_m + self.p.amplitude_m * fbm.sample(pos))
            .collect();
        Ok(vec![FieldData::Scalar(values)])
    }
}

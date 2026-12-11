//! `core.test_lithology`: **placeholder** surface rock types.
//!
//! Assigns a material from the database to each cell using elevation and a
//! noise field, then writes both the material label (categorical) and its
//! mineral mixture (composition). It exists to exercise composition fields,
//! the material database, storage and export in milestone 1. The rules are
//! arbitrary and not geology: process-based crust formation and lithology
//! replace this in milestone 2.

use crate::field::{CategoricalField, CompositionField, FieldData, FieldKind, FieldSpec};
use crate::noise::{Fbm3, FbmParams};
use crate::process::{Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const TYPE_NAME: &str = "core.test_lithology";
pub const DESCRIPTION: &str = "Placeholder: rock types from elevation + noise (milestone 1 only)";

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Input elevation field (m).
    pub elevation: String,
    #[serde(default = "default_material_output")]
    pub material_output: String,
    #[serde(default = "default_composition_output")]
    pub composition_output: String,
    /// Elevation below which cells get the `ocean_floor` material (m).
    #[serde(default)]
    pub sea_level_m: f64,
    /// Elevation above which cells get the `highland` material (m).
    #[serde(default = "default_highland")]
    pub highland_m: f64,
    #[serde(default = "default_ocean_floor")]
    pub ocean_floor: String,
    #[serde(default = "default_highland_material")]
    pub highland: String,
    /// Lowland materials, chosen by noise bands.
    #[serde(default = "default_lowland")]
    pub lowland: Vec<String>,
    /// Composition slots per cell.
    #[serde(default = "default_slots")]
    pub slots: usize,
}

fn default_material_output() -> String {
    "surface_material".into()
}
fn default_composition_output() -> String {
    "surface_minerals".into()
}
fn default_highland() -> f64 {
    1500.0
}
fn default_ocean_floor() -> String {
    "basalt".into()
}
fn default_highland_material() -> String {
    "granite".into()
}
fn default_lowland() -> Vec<String> {
    vec![
        "limestone".into(),
        "shale".into(),
        "sandstone".into(),
        "andesite".into(),
    ]
}
fn default_slots() -> usize {
    8
}

pub struct TestLithology {
    p: Params,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    if p.lowland.is_empty() {
        return Err(ProcessError::InvalidParams(format!(
            "{TYPE_NAME}: lowland needs at least one material"
        )));
    }
    if !(1..=32).contains(&p.slots) {
        return Err(ProcessError::InvalidParams(format!(
            "{TYPE_NAME}: slots must be 1–32"
        )));
    }
    if !(p.sea_level_m.is_finite() && p.highland_m.is_finite() && p.highland_m > p.sea_level_m) {
        return Err(ProcessError::InvalidParams(format!(
            "{TYPE_NAME}: need finite sea_level_m < highland_m"
        )));
    }
    Ok(Box::new(TestLithology { p }))
}

impl TestLithology {
    /// Material ids in label order: ocean floor, highland, then lowland bands (deduplicated).
    fn material_ids(&self) -> Vec<String> {
        let mut ids = vec![self.p.ocean_floor.clone(), self.p.highland.clone()];
        for m in &self.p.lowland {
            if !ids.contains(m) {
                ids.push(m.clone());
            }
        }
        ids
    }
}

impl Process for TestLithology {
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
            &self.p.elevation,
            Unit::meter(),
            "Surface elevation",
        )]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        vec![
            FieldSpec::new(
                &self.p.material_output,
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Placeholder surface material",
            ),
            FieldSpec::new(
                &self.p.composition_output,
                FieldKind::Composition,
                Unit::mass_fraction(),
                "Mineral mass fractions of the placeholder surface material",
            ),
        ]
    }

    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let elevation = inputs.scalar(&self.p.elevation)?;
        let ids = self.material_ids();
        let mats = ids
            .iter()
            .map(|id| {
                ctx.materials.material(id).ok_or_else(|| {
                    ProcessError::Failed(format!("{TYPE_NAME}: unknown material '{id}'"))
                })
            })
            .collect::<Result<Vec<_>, _>>()?;

        // Mineral legend: every mineral of the used materials, sorted for determinism.
        let legend: Vec<String> = mats
            .iter()
            .flat_map(|m| m.def.minerals.keys().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mixtures: Vec<Vec<(u16, f64)>> = mats
            .iter()
            .map(|m| {
                m.def
                    .minerals
                    .iter()
                    .map(|(mid, &w)| {
                        (
                            legend.iter().position(|l| l == mid).expect("in legend") as u16,
                            w,
                        )
                    })
                    .collect()
            })
            .collect();

        let bands = Fbm3::new(
            ctx.seed,
            FbmParams {
                octaves: 4,
                frequency: 3.0,
                ..FbmParams::default()
            },
        );
        let n = ctx.grid.cell_count();
        let lowland_start = 2usize;
        let lowland_count = ids.len() - lowland_start;
        let noise: Vec<f64> = ctx
            .grid
            .positions()
            .iter()
            .map(|&p| bands.sample(p))
            .collect();
        // Band thresholds at noise quantiles over lowland cells, so each lowland
        // material covers a similar share. Sorting with total_cmp is deterministic.
        let mut lowland_noise: Vec<f64> = (0..n)
            .filter(|&c| elevation[c] >= self.p.sea_level_m && elevation[c] <= self.p.highland_m)
            .map(|c| noise[c])
            .collect();
        lowland_noise.sort_by(f64::total_cmp);
        let thresholds: Vec<f64> = (1..lowland_count)
            .map(|i| {
                lowland_noise
                    .get(i * lowland_noise.len() / lowland_count)
                    .copied()
                    .unwrap_or(0.0)
            })
            .collect();
        let mut categories = vec![0u32; n];
        let mut comp = CompositionField::new(n, self.p.slots, legend);
        let mut worst_truncation: f64 = 0.0;
        for c in 0..n {
            let e = elevation[c];
            let k = if e < self.p.sea_level_m {
                0
            } else if e > self.p.highland_m {
                1
            } else {
                lowland_start + thresholds.iter().filter(|&&t| noise[c] >= t).count()
            };
            categories[c] = k as u32;
            let dropped = comp
                .set_cell(c, &mixtures[k])
                .map_err(|e| ProcessError::Failed(e.to_string()))?;
            worst_truncation = worst_truncation.max(dropped);
        }
        if worst_truncation > 0.0 {
            return Err(ProcessError::Failed(format!(
                "{TYPE_NAME}: {} slots are too few: up to {:.1}% of a material's mass would be dropped",
                self.p.slots,
                worst_truncation * 100.0
            )));
        }
        Ok(vec![
            FieldData::Categorical(CategoricalField {
                values: categories,
                labels: ids,
            }),
            FieldData::Composition(comp),
        ])
    }
}

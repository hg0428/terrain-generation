//! The pipeline: wires processes together, runs them, caches and verifies.
//!
//! Stages are connected by **field name**: a stage that declares input `x`
//! consumes the output `x` of whichever stage produces it. At build time the
//! pipeline checks for duplicate stages, duplicate producers, missing inputs,
//! kind/unit mismatches and cycles, then fixes a deterministic run order
//! (topological, ties broken by declaration order).
//!
//! Every stage gets a **stage hash** covering everything its result can
//! depend on: engine format version, grid, material database, the planet's
//! physical parameters, process type, version and parameters, derived seed,
//! and the hashes of its input fields. Equal stage hash ⇒ the cached result
//! can be reused. Separately, each output's **data checksum** hashes the
//! actual bits, which is what determinism tests compare.

use crate::config::{PlanetConfig, StageConfig};
use crate::field::{Field, FieldError, FieldSpec};
use crate::grid::SphereGrid;
use crate::material::MaterialDatabase;
use crate::math::NeumaierSum;
use crate::process::{
    ConservationLaw, Inputs, Process, ProcessContext, ProcessError, ProcessRegistry,
};
use crate::rng::derive_seed;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;
use std::time::Instant;

/// Version of the hashing scheme and on-disk layout. Bump to invalidate all caches.
pub const ENGINE_FORMAT_VERSION: u32 = 2;

/// A pipeline stage: an id plus a process instance.
pub struct Stage {
    pub id: String,
    pub process: Box<dyn Process>,
}

/// Everything a pipeline run needs besides the stages.
pub struct RunEnv<'a> {
    pub grid: &'a dyn SphereGrid,
    pub planet: &'a PlanetConfig,
    pub materials: &'a MaterialDatabase,
    /// Optional progress callback, called with one line per event.
    pub log: Option<&'a (dyn Fn(&str) + Sync)>,
}

/// A computed field with its provenance.
#[derive(Debug, Clone)]
pub struct FieldRecord {
    pub field: Arc<Field>,
    /// Stage id that produced the field.
    pub producer: String,
    /// Derivation hash (what the field was computed from).
    pub field_hash: String,
    /// Content checksum (the actual bits).
    pub data_checksum: String,
}

/// Outcome of a conservation check.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConservationReport {
    pub law: ConservationLaw,
    pub input_integral: f64,
    pub output_integral: f64,
    pub relative_error: f64,
    pub passed: bool,
}

/// What happened in one stage.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StageRecord {
    pub id: String,
    pub process_type: String,
    pub process_version: u32,
    pub params: serde_json::Value,
    pub seed: u64,
    pub stage_hash: String,
    pub cache_hit: bool,
    pub duration_s: f64,
    pub inputs: Vec<String>,
    pub outputs: Vec<String>,
    pub conservation: Vec<ConservationReport>,
}

/// Result of a pipeline run.
#[derive(Debug, Clone)]
pub struct PipelineOutput {
    pub fields: BTreeMap<String, FieldRecord>,
    pub stages: Vec<StageRecord>,
}

/// Storage for previously computed stage results, keyed by stage hash.
pub trait StageCache {
    /// Return the stage's outputs if cached (in declared output order).
    fn get(&mut self, stage_hash: &str, outputs: &[FieldSpec]) -> Option<Vec<Field>>;
    fn put(&mut self, stage_hash: &str, outputs: &[Arc<Field>]);
}

/// A cache that never hits.
pub struct NoCache;
impl StageCache for NoCache {
    fn get(&mut self, _: &str, _: &[FieldSpec]) -> Option<Vec<Field>> {
        None
    }
    fn put(&mut self, _: &str, _: &[Arc<Field>]) {}
}

/// An in-memory cache.
#[derive(Default)]
pub struct MemoryCache {
    entries: HashMap<String, Vec<Arc<Field>>>,
}
impl MemoryCache {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn len(&self) -> usize {
        self.entries.len()
    }
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}
impl StageCache for MemoryCache {
    fn get(&mut self, stage_hash: &str, _: &[FieldSpec]) -> Option<Vec<Field>> {
        self.entries
            .get(stage_hash)
            .map(|v| v.iter().map(|f| (**f).clone()).collect())
    }
    fn put(&mut self, stage_hash: &str, outputs: &[Arc<Field>]) {
        self.entries
            .insert(stage_hash.to_string(), outputs.to_vec());
    }
}

#[derive(Debug, thiserror::Error)]
pub enum PipelineError {
    #[error("{0}")]
    Config(String),
    #[error("stage id '{0}' is used more than once")]
    DuplicateStage(String),
    #[error(
        "stage '{stage}': '{name}' is not a valid name (use lowercase letters, digits and '_', starting with a letter)"
    )]
    InvalidName { stage: String, name: String },
    #[error("field '{field}' is produced by both stage '{first}' and stage '{second}'")]
    DuplicateOutput {
        field: String,
        first: String,
        second: String,
    },
    #[error("stage '{stage}' needs field '{field}', which no stage produces")]
    MissingInput { stage: String, field: String },
    #[error("stage '{stage}' expects field '{field}' as {expected}, but it is produced as {found}")]
    SpecMismatch {
        stage: String,
        field: String,
        expected: String,
        found: String,
    },
    #[error("the pipeline has a dependency cycle through stages: {0:?}")]
    Cycle(Vec<String>),
    #[error("cannot create stage '{stage}': {source}")]
    Create { stage: String, source: ProcessError },
    #[error("stage '{stage}' failed: {source}")]
    Process { stage: String, source: ProcessError },
    #[error("stage '{stage}' returned {actual} outputs, but declares {expected}")]
    OutputCount {
        stage: String,
        expected: usize,
        actual: usize,
    },
    #[error("stage '{stage}' produced an invalid field '{field}': {source}")]
    InvalidOutput {
        stage: String,
        field: String,
        source: FieldError,
    },
    #[error(
        "stage '{stage}' violated a conservation law: ∫in = {}, ∫out = {}, relative error {:.3e}",
        report.input_integral, report.output_integral, report.relative_error
    )]
    Conservation {
        stage: String,
        report: ConservationReport,
    },
}

impl Pipeline {
    /// Build the pipeline described by a planet config (or the default pipeline
    /// when the config lists no stages).
    pub fn from_config(
        cfg: &PlanetConfig,
        registry: &ProcessRegistry,
    ) -> Result<Self, PipelineError> {
        let specs: Vec<StageConfig> = cfg
            .resolved_stages()
            .map_err(|e| PipelineError::Config(e.to_string()))?;
        let mut stages = Vec::with_capacity(specs.len());
        for s in specs {
            let params = serde_json::to_value(&s.params).expect("TOML tables convert to JSON");
            let process =
                registry
                    .create(&s.process, params)
                    .map_err(|e| PipelineError::Create {
                        stage: s.id.clone(),
                        source: e,
                    })?;
            stages.push(Stage { id: s.id, process });
        }
        Self::new(stages)
    }

    /// Validate and order the stages.
    pub fn new(stages: Vec<Stage>) -> Result<Self, PipelineError> {
        let mut seen = BTreeMap::new();
        for (i, s) in stages.iter().enumerate() {
            if !is_valid_name(&s.id) {
                return Err(PipelineError::InvalidName {
                    stage: s.id.clone(),
                    name: s.id.clone(),
                });
            }
            if seen.insert(s.id.clone(), i).is_some() {
                return Err(PipelineError::DuplicateStage(s.id.clone()));
            }
            for spec in s.process.inputs().iter().chain(s.process.outputs().iter()) {
                if !is_valid_name(&spec.name) {
                    return Err(PipelineError::InvalidName {
                        stage: s.id.clone(),
                        name: spec.name.clone(),
                    });
                }
            }
        }
        // Producer of each field.
        let mut producers: BTreeMap<String, (usize, FieldSpec)> = BTreeMap::new();
        for (i, s) in stages.iter().enumerate() {
            for spec in s.process.outputs() {
                if let Some((j, _)) = producers.get(&spec.name) {
                    return Err(PipelineError::DuplicateOutput {
                        field: spec.name.clone(),
                        first: stages[*j].id.clone(),
                        second: s.id.clone(),
                    });
                }
                producers.insert(spec.name.clone(), (i, spec));
            }
        }
        // Dependencies, with spec agreement.
        let mut deps: Vec<Vec<usize>> = vec![Vec::new(); stages.len()];
        for (i, s) in stages.iter().enumerate() {
            for want in s.process.inputs() {
                let Some((j, have)) = producers.get(&want.name) else {
                    return Err(PipelineError::MissingInput {
                        stage: s.id.clone(),
                        field: want.name.clone(),
                    });
                };
                if want.kind != have.kind || want.unit != have.unit {
                    return Err(PipelineError::SpecMismatch {
                        stage: s.id.clone(),
                        field: want.name.clone(),
                        expected: format!("{:?} [{}]", want.kind, want.unit),
                        found: format!("{:?} [{}]", have.kind, have.unit),
                    });
                }
                if !deps[i].contains(j) {
                    deps[i].push(*j);
                }
            }
        }
        // Kahn's algorithm; always pick the lowest-index ready stage.
        let mut remaining: Vec<usize> = deps.iter().map(|d| d.len()).collect();
        let mut done = vec![false; stages.len()];
        let mut order = Vec::with_capacity(stages.len());
        while order.len() < stages.len() {
            let Some(next) = (0..stages.len()).find(|&i| !done[i] && remaining[i] == 0) else {
                let stuck = (0..stages.len())
                    .filter(|&i| !done[i])
                    .map(|i| stages[i].id.clone())
                    .collect();
                return Err(PipelineError::Cycle(stuck));
            };
            done[next] = true;
            order.push(next);
            for (i, d) in deps.iter().enumerate() {
                if d.contains(&next) {
                    remaining[i] -= 1;
                }
            }
        }
        Ok(Self { stages, order })
    }

    pub fn stages(&self) -> impl Iterator<Item = &Stage> {
        self.order.iter().map(|&i| &self.stages[i])
    }

    /// Run all stages in order.
    pub fn run(
        &self,
        env: &RunEnv,
        cache: &mut dyn StageCache,
    ) -> Result<PipelineOutput, PipelineError> {
        let mut fields: BTreeMap<String, FieldRecord> = BTreeMap::new();
        let mut records = Vec::with_capacity(self.order.len());
        let physical = serde_json::to_string(&env.planet.physical_params_json()).expect("json");
        let log = |s: &str| {
            if let Some(f) = env.log {
                f(s)
            }
        };

        for &si in &self.order {
            let stage = &self.stages[si];
            let p = &*stage.process;
            let in_specs = p.inputs();
            let out_specs = p.outputs();
            let seed = derive_seed(env.planet.seed, &stage.id);
            let params = p.params_json();

            let mut h = blake3::Hasher::new();
            h.update(b"planet-engine/stage/v1");
            h.update(&ENGINE_FORMAT_VERSION.to_le_bytes());
            hash_str(&mut h, &env.grid.descriptor().id);
            hash_str(&mut h, env.materials.content_hash());
            hash_str(&mut h, &physical);
            hash_str(&mut h, p.type_name());
            h.update(&p.version().to_le_bytes());
            hash_str(&mut h, &serde_json::to_string(&params).expect("json"));
            h.update(&seed.to_le_bytes());
            let mut input_names: Vec<&str> = in_specs.iter().map(|s| s.name.as_str()).collect();
            input_names.sort_unstable();
            for name in &input_names {
                hash_str(&mut h, name);
                hash_str(&mut h, &fields[*name].field_hash);
            }
            let stage_hash = h.finalize().to_hex().to_string();

            let started = Instant::now();
            let (outputs, cache_hit): (Vec<Field>, bool) = match cache.get(&stage_hash, &out_specs)
            {
                Some(cached) if cached.len() == out_specs.len() => (cached, true),
                _ => {
                    let input_map: BTreeMap<String, &Field> = in_specs
                        .iter()
                        .map(|s| (s.name.clone(), &*fields[&s.name].field))
                        .collect();
                    let ctx = ProcessContext {
                        grid: env.grid,
                        planet: env.planet,
                        materials: env.materials,
                        seed,
                        stage_id: &stage.id,
                    };
                    let data = p.run(&ctx, &Inputs::new(input_map)).map_err(|e| {
                        PipelineError::Process {
                            stage: stage.id.clone(),
                            source: e,
                        }
                    })?;
                    if data.len() != out_specs.len() {
                        return Err(PipelineError::OutputCount {
                            stage: stage.id.clone(),
                            expected: out_specs.len(),
                            actual: data.len(),
                        });
                    }
                    (
                        out_specs
                            .iter()
                            .cloned()
                            .zip(data)
                            .map(|(s, d)| Field::new(s, d))
                            .collect(),
                        false,
                    )
                }
            };
            let duration_s = started.elapsed().as_secs_f64();

            // Verify every output, cached or not.
            for (f, spec) in outputs.iter().zip(&out_specs) {
                if f.spec.kind != spec.kind || f.spec.unit != spec.unit || f.spec.name != spec.name
                {
                    return Err(PipelineError::InvalidOutput {
                        stage: stage.id.clone(),
                        field: spec.name.clone(),
                        source: FieldError::KindMismatch {
                            expected: spec.kind,
                            actual: f.spec.kind,
                        },
                    });
                }
                f.validate(env.grid.cell_count())
                    .map_err(|e| PipelineError::InvalidOutput {
                        stage: stage.id.clone(),
                        field: spec.name.clone(),
                        source: e,
                    })?;
            }
            let outputs: Vec<Arc<Field>> = outputs.into_iter().map(Arc::new).collect();
            if !cache_hit {
                cache.put(&stage_hash, &outputs);
            }

            // Conservation laws.
            let mut reports = Vec::new();
            for law in p.conservation_laws() {
                let report = check_law(&law, env, &fields, &outputs)?;
                if !report.passed {
                    return Err(PipelineError::Conservation {
                        stage: stage.id.clone(),
                        report,
                    });
                }
                reports.push(report);
            }

            for f in &outputs {
                let mut fh = blake3::Hasher::new();
                fh.update(b"planet-engine/field/v1");
                hash_str(&mut fh, &stage_hash);
                hash_str(&mut fh, &f.spec.name);
                fields.insert(
                    f.spec.name.clone(),
                    FieldRecord {
                        field: f.clone(),
                        producer: stage.id.clone(),
                        field_hash: fh.finalize().to_hex().to_string(),
                        data_checksum: f.data_checksum(),
                    },
                );
            }
            log(&format!(
                "stage {:<16} {:<22} {} {:>8.3} s",
                stage.id,
                p.type_name(),
                if cache_hit { "cached" } else { "ran   " },
                duration_s
            ));
            records.push(StageRecord {
                id: stage.id.clone(),
                process_type: p.type_name().to_string(),
                process_version: p.version(),
                params,
                seed,
                stage_hash,
                cache_hit,
                duration_s,
                inputs: in_specs.iter().map(|s| s.name.clone()).collect(),
                outputs: out_specs.iter().map(|s| s.name.clone()).collect(),
                conservation: reports,
            });
        }
        Ok(PipelineOutput {
            fields,
            stages: records,
        })
    }
}

/// A validated, ordered set of stages.
pub struct Pipeline {
    stages: Vec<Stage>,
    order: Vec<usize>,
}

/// Stage ids and field names: `[a-z][a-z0-9_]*`, at most 64 characters. They
/// become path components in the store, so this is deliberately strict.
pub fn is_valid_name(s: &str) -> bool {
    s.len() <= 64
        && s.chars().next().is_some_and(|c| c.is_ascii_lowercase())
        && s.chars()
            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
}

fn hash_str(h: &mut blake3::Hasher, s: &str) {
    h.update(&(s.len() as u64).to_le_bytes());
    h.update(s.as_bytes());
}

/// ∫ f dA over the sphere with physical areas, in fixed order.
pub fn scalar_integral(grid: &dyn SphereGrid, radius_m: f64, values: &[f64]) -> f64 {
    let r2 = radius_m * radius_m;
    let mut s = NeumaierSum::new();
    for (v, a) in values.iter().zip(grid.areas()) {
        s.add(v * a * r2);
    }
    s.value()
}

fn check_law(
    law: &ConservationLaw,
    env: &RunEnv,
    fields: &BTreeMap<String, FieldRecord>,
    outputs: &[Arc<Field>],
) -> Result<ConservationReport, PipelineError> {
    let bad = |m: String| PipelineError::Process {
        stage: "conservation".into(),
        source: ProcessError::Failed(m),
    };
    // A name refers to this stage's outputs first, then to earlier fields.
    let find = |name: &str| -> Option<Arc<Field>> {
        outputs
            .iter()
            .find(|f| f.spec.name == name)
            .cloned()
            .or_else(|| fields.get(name).map(|r| r.field.clone()))
    };
    match law {
        ConservationLaw::ScalarIntegral {
            input,
            output,
            rel_tolerance,
        } => {
            let (Some(fi), Some(fo)) = (find(input), find(output)) else {
                return Err(bad(format!(
                    "conservation law refers to unknown fields '{input}' / '{output}'"
                )));
            };
            let (Some(vi), Some(vo)) = (fi.as_scalar(), fo.as_scalar()) else {
                return Err(bad("ScalarIntegral needs scalar fields".into()));
            };
            let r = env.planet.body.radius_m;
            let a = scalar_integral(env.grid, r, vi);
            let b = scalar_integral(env.grid, r, vo);
            // Relative to the integral of |input| so a near-zero net integral of a
            // signed field does not blow the error up.
            let scale =
                scalar_integral(env.grid, r, &vi.iter().map(|x| x.abs()).collect::<Vec<_>>())
                    .max(f64::MIN_POSITIVE);
            let rel = (b - a).abs() / scale;
            Ok(ConservationReport {
                law: law.clone(),
                input_integral: a,
                output_integral: b,
                relative_error: rel,
                passed: rel <= *rel_tolerance,
            })
        }
        ConservationLaw::ScalarBalance {
            input,
            terms,
            rel_tolerance,
        } => {
            let scalar = |name: &str| -> Result<Arc<Field>, PipelineError> {
                let f = find(name).ok_or_else(|| {
                    bad(format!("conservation law refers to unknown field '{name}'"))
                })?;
                if f.as_scalar().is_none() {
                    return Err(bad(format!(
                        "ScalarBalance needs scalar fields, '{name}' is not one"
                    )));
                }
                Ok(f)
            };
            let r = env.planet.body.radius_m;
            let fi = scalar(input)?;
            let vi = fi.as_scalar().expect("checked");
            let a = scalar_integral(env.grid, r, vi);
            let mut b = NeumaierSum::new();
            for (name, coefficient) in terms {
                let f = scalar(name)?;
                b.add(coefficient * scalar_integral(env.grid, r, f.as_scalar().expect("checked")));
            }
            let b = b.value();
            let scale =
                scalar_integral(env.grid, r, &vi.iter().map(|x| x.abs()).collect::<Vec<_>>())
                    .max(f64::MIN_POSITIVE);
            let rel = (b - a).abs() / scale;
            Ok(ConservationReport {
                law: law.clone(),
                input_integral: a,
                output_integral: b,
                relative_error: rel,
                passed: rel <= *rel_tolerance,
            })
        }
        ConservationLaw::MapSum {
            input,
            outputs: parts,
            rel_tolerance,
        } => {
            let map_of = |name: &str| -> Result<BTreeMap<String, f64>, PipelineError> {
                let f = find(name).ok_or_else(|| {
                    bad(format!("conservation law refers to unknown value '{name}'"))
                })?;
                f.as_global()
                    .and_then(|g| g.as_map())
                    .cloned()
                    .ok_or_else(|| {
                        bad(format!(
                            "MapSum needs planet-wide maps, '{name}' is not one"
                        ))
                    })
            };
            let total_in = map_of(input)?;
            let part_maps = parts
                .iter()
                .map(|p| map_of(p))
                .collect::<Result<Vec<_>, _>>()?;
            let mut keys: std::collections::BTreeSet<&String> = total_in.keys().collect();
            for m in &part_maps {
                keys.extend(m.keys());
            }
            let sum_abs = |m: &BTreeMap<String, f64>| {
                let mut s = NeumaierSum::new();
                m.values().for_each(|v| s.add(v.abs()));
                s.value()
            };
            let scale = sum_abs(&total_in).max(f64::MIN_POSITIVE);
            let mut worst: f64 = 0.0;
            let mut out_total = NeumaierSum::new();
            for k in keys {
                let mut s = NeumaierSum::new();
                for m in &part_maps {
                    let v = m.get(k).copied().unwrap_or(0.0);
                    s.add(v);
                    out_total.add(v);
                }
                worst = worst.max((s.value() - total_in.get(k).copied().unwrap_or(0.0)).abs());
            }
            let mut in_total = NeumaierSum::new();
            total_in.values().for_each(|v| in_total.add(*v));
            let rel = worst / scale;
            Ok(ConservationReport {
                law: law.clone(),
                input_integral: in_total.value(),
                output_integral: out_total.value(),
                relative_error: rel,
                passed: rel <= *rel_tolerance,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{FieldData, FieldKind};
    use crate::grid::GeodesicGrid;
    use crate::units::Unit;

    /// A configurable test process.
    struct Fake {
        name: &'static str,
        ins: Vec<FieldSpec>,
        outs: Vec<FieldSpec>,
        value: f64,
        law: Option<ConservationLaw>,
        runs: std::sync::Arc<std::sync::atomic::AtomicUsize>,
    }
    impl Process for Fake {
        fn type_name(&self) -> &'static str {
            self.name
        }
        fn version(&self) -> u32 {
            1
        }
        fn params_json(&self) -> serde_json::Value {
            serde_json::json!({ "value": self.value })
        }
        fn inputs(&self) -> Vec<FieldSpec> {
            self.ins.clone()
        }
        fn outputs(&self) -> Vec<FieldSpec> {
            self.outs.clone()
        }
        fn conservation_laws(&self) -> Vec<ConservationLaw> {
            self.law.iter().cloned().collect()
        }
        fn run(
            &self,
            ctx: &ProcessContext,
            inputs: &Inputs,
        ) -> Result<Vec<FieldData>, ProcessError> {
            self.runs.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            let base = match self.ins.first() {
                Some(s) => inputs.scalar(&s.name)?.to_vec(),
                None => vec![0.0; ctx.grid.cell_count()],
            };
            Ok(self
                .outs
                .iter()
                .map(|_| FieldData::Scalar(base.iter().map(|x| x + self.value).collect()))
                .collect())
        }
    }

    fn spec(n: &str) -> FieldSpec {
        FieldSpec::scalar(n, Unit::meter(), "")
    }

    fn fake(
        name: &'static str,
        ins: &[&str],
        outs: &[&str],
        value: f64,
    ) -> (
        Box<dyn Process>,
        std::sync::Arc<std::sync::atomic::AtomicUsize>,
    ) {
        let runs = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        (
            Box::new(Fake {
                name,
                ins: ins.iter().map(|s| spec(s)).collect(),
                outs: outs.iter().map(|s| spec(s)).collect(),
                value,
                law: None,
                runs: runs.clone(),
            }),
            runs,
        )
    }

    fn stage(id: &str, p: Box<dyn Process>) -> Stage {
        Stage {
            id: id.into(),
            process: p,
        }
    }

    fn env_parts() -> (GeodesicGrid, PlanetConfig, MaterialDatabase) {
        (
            GeodesicGrid::new(2).unwrap(),
            PlanetConfig::preset("small-test").unwrap(),
            MaterialDatabase::builtin(),
        )
    }

    #[test]
    fn build_errors() {
        let (a, _) = fake("t.a", &[], &["x"], 1.0);
        let (b, _) = fake("t.b", &[], &["x"], 1.0);
        assert!(matches!(
            Pipeline::new(vec![stage("a", a), stage("b", b)]),
            Err(PipelineError::DuplicateOutput { .. })
        ));

        let (a, _) = fake("t.a", &["missing"], &["x"], 1.0);
        assert!(matches!(
            Pipeline::new(vec![stage("a", a)]),
            Err(PipelineError::MissingInput { .. })
        ));

        let (a, _) = fake("t.a", &["y"], &["x"], 1.0);
        let (b, _) = fake("t.b", &["x"], &["y"], 1.0);
        assert!(matches!(
            Pipeline::new(vec![stage("a", a), stage("b", b)]),
            Err(PipelineError::Cycle(_))
        ));

        let (a, _) = fake("t.a", &[], &["x"], 1.0);
        let (b, _) = fake("t.b", &[], &["y"], 1.0);
        assert!(matches!(
            Pipeline::new(vec![stage("s", a), stage("s", b)]),
            Err(PipelineError::DuplicateStage(_))
        ));

        // Unit mismatch.
        let (a, _) = fake("t.a", &[], &["x"], 1.0);
        let runs = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let b = Box::new(Fake {
            name: "t.b",
            ins: vec![FieldSpec::scalar("x", Unit::kelvin(), "")],
            outs: vec![spec("y")],
            value: 0.0,
            law: None,
            runs,
        });
        assert!(matches!(
            Pipeline::new(vec![stage("a", a), stage("b", b)]),
            Err(PipelineError::SpecMismatch { .. })
        ));
    }

    #[test]
    fn runs_in_dependency_order_regardless_of_declaration_order() {
        let (g, cfg, db) = env_parts();
        let (b, _) = fake("t.b", &["x"], &["y"], 2.0);
        let (a, _) = fake("t.a", &[], &["x"], 1.0);
        let p = Pipeline::new(vec![stage("b", b), stage("a", a)]).unwrap();
        let out = p
            .run(
                &RunEnv {
                    grid: &g,
                    planet: &cfg,
                    materials: &db,
                    log: None,
                },
                &mut NoCache,
            )
            .unwrap();
        assert_eq!(out.stages[0].id, "a");
        assert_eq!(out.fields["y"].field.as_scalar().unwrap()[0], 3.0);
    }

    #[test]
    fn caching_reruns_only_changed_stage_and_downstream() {
        let (g, cfg, db) = env_parts();
        let env = RunEnv {
            grid: &g,
            planet: &cfg,
            materials: &db,
            log: None,
        };
        let mut cache = MemoryCache::new();

        let build = |v_b: f64| {
            let (a, ra) = fake("t.a", &[], &["x"], 1.0);
            let (b, rb) = fake("t.b", &["x"], &["y"], v_b);
            let (c, rc) = fake("t.c", &["y"], &["z"], 1.0);
            (
                Pipeline::new(vec![stage("a", a), stage("b", b), stage("c", c)]).unwrap(),
                [ra, rb, rc],
            )
        };
        let count = |r: &std::sync::Arc<std::sync::atomic::AtomicUsize>| {
            r.load(std::sync::atomic::Ordering::SeqCst)
        };

        let (p, runs) = build(2.0);
        let first = p.run(&env, &mut cache).unwrap();
        assert_eq!(runs.iter().map(count).collect::<Vec<_>>(), vec![1, 1, 1]);

        let (p, runs) = build(2.0);
        let again = p.run(&env, &mut cache).unwrap();
        assert_eq!(runs.iter().map(count).collect::<Vec<_>>(), vec![0, 0, 0]);
        assert!(again.stages.iter().all(|s| s.cache_hit));
        assert_eq!(
            first.fields["z"].data_checksum,
            again.fields["z"].data_checksum
        );

        let (p, runs) = build(5.0); // change the middle stage only
        let changed = p.run(&env, &mut cache).unwrap();
        assert_eq!(runs.iter().map(count).collect::<Vec<_>>(), vec![0, 1, 1]);
        assert_ne!(first.fields["z"].field_hash, changed.fields["z"].field_hash);
        assert_eq!(first.fields["x"].field_hash, changed.fields["x"].field_hash);
    }

    #[test]
    fn conservation_violation_is_caught() {
        let (g, cfg, db) = env_parts();
        let (a, _) = fake("t.a", &[], &["x"], 1.0);
        let runs = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        // Adds 0.5 everywhere but claims to conserve the integral.
        let leaky = Box::new(Fake {
            name: "t.leaky",
            ins: vec![spec("x")],
            outs: vec![spec("y")],
            value: 0.5,
            law: Some(ConservationLaw::ScalarIntegral {
                input: "x".into(),
                output: "y".into(),
                rel_tolerance: 1e-9,
            }),
            runs,
        });
        let p = Pipeline::new(vec![stage("a", a), stage("leaky", leaky)]).unwrap();
        let err = p
            .run(
                &RunEnv {
                    grid: &g,
                    planet: &cfg,
                    materials: &db,
                    log: None,
                },
                &mut NoCache,
            )
            .unwrap_err();
        assert!(matches!(err, PipelineError::Conservation { .. }), "{err}");
    }

    #[test]
    fn invalid_output_is_caught() {
        struct Nan;
        impl Process for Nan {
            fn type_name(&self) -> &'static str {
                "t.nan"
            }
            fn version(&self) -> u32 {
                1
            }
            fn params_json(&self) -> serde_json::Value {
                serde_json::json!({})
            }
            fn inputs(&self) -> Vec<FieldSpec> {
                vec![]
            }
            fn outputs(&self) -> Vec<FieldSpec> {
                vec![FieldSpec::new("x", FieldKind::Scalar, Unit::meter(), "")]
            }
            fn run(
                &self,
                ctx: &ProcessContext,
                _: &Inputs,
            ) -> Result<Vec<FieldData>, ProcessError> {
                let mut v = vec![0.0; ctx.grid.cell_count()];
                v[7] = f64::NAN;
                Ok(vec![FieldData::Scalar(v)])
            }
        }
        let (g, cfg, db) = env_parts();
        let p = Pipeline::new(vec![stage("n", Box::new(Nan))]).unwrap();
        let err = p
            .run(
                &RunEnv {
                    grid: &g,
                    planet: &cfg,
                    materials: &db,
                    log: None,
                },
                &mut NoCache,
            )
            .unwrap_err();
        assert!(err.to_string().contains("cell 7"), "{err}");
    }

    #[test]
    fn default_pipeline_runs_and_conserves() {
        let cfg = PlanetConfig::preset("small-test").unwrap();
        let g = GeodesicGrid::new(4).unwrap();
        let db = MaterialDatabase::builtin();
        let p = Pipeline::from_config(&cfg, &ProcessRegistry::with_builtin()).unwrap();
        let out = p
            .run(
                &RunEnv {
                    grid: &g,
                    planet: &cfg,
                    materials: &db,
                    log: None,
                },
                &mut NoCache,
            )
            .unwrap();
        for name in [
            "core_elements",
            "tectonic_regime",
            "crust_thickness",
            "elevation_dry",
            "elevation",
            "water_depth",
        ] {
            assert!(out.fields.contains_key(name), "{name}");
        }
        let diff = out
            .stages
            .iter()
            .find(|s| s.id == "differentiation")
            .unwrap();
        assert!(diff.conservation[0].passed);
        assert!(diff.conservation[0].relative_error < 1e-12);
    }
}

//! Processes: the replaceable simulation modules of the engine.
//!
//! A process declares the fields it reads and writes (with kind and unit), its
//! parameters, its version and any conservation laws it promises to obey. The
//! [`Pipeline`](crate::pipeline::Pipeline) wires processes together by field
//! name, checks that connected specs agree, runs them in dependency order,
//! caches their results and verifies their outputs.
//!
//! Process types are created by name through a [`ProcessRegistry`], so
//! pipelines can be described in data (planet config files) and users can
//! register their own process types.

use crate::config::PlanetConfig;
use crate::field::{Field, FieldData, FieldSpec};
use crate::grid::SphereGrid;
use crate::material::MaterialDatabase;
use std::collections::BTreeMap;

/// What a process gets to work with.
pub struct ProcessContext<'a> {
    pub grid: &'a dyn SphereGrid,
    pub planet: &'a PlanetConfig,
    pub materials: &'a MaterialDatabase,
    /// Seed derived from the planet seed and this stage's id.
    pub seed: u64,
    /// The stage id (unique within the pipeline).
    pub stage_id: &'a str,
}

impl ProcessContext<'_> {
    pub fn radius_m(&self) -> f64 {
        self.planet.body.radius_m
    }
}

/// The input fields of a process, by name.
pub struct Inputs<'a> {
    pub(crate) fields: BTreeMap<String, &'a Field>,
}

impl<'a> Inputs<'a> {
    pub fn new(fields: BTreeMap<String, &'a Field>) -> Self {
        Self { fields }
    }

    pub fn get(&self, name: &str) -> Result<&'a Field, ProcessError> {
        self.fields.get(name).copied().ok_or_else(|| ProcessError::MissingInput(name.to_string()))
    }

    pub fn scalar(&self, name: &str) -> Result<&'a [f64], ProcessError> {
        self.get(name)?
            .as_scalar()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not a scalar field")))
    }
}

/// A promise a process makes about its outputs, checked after every run.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(tag = "law", rename_all = "snake_case")]
pub enum ConservationLaw {
    /// ∫ output dA = ∫ input dA over the sphere (physical areas), within a
    /// relative tolerance. For scalar fields.
    ScalarIntegral { input: String, output: String, rel_tolerance: f64 },
}

/// A simulation module.
pub trait Process: Send + Sync {
    /// Registered type name, e.g. `"core.diffusion"`.
    fn type_name(&self) -> &'static str;

    /// Implementation version. Bump whenever outputs change for the same inputs
    /// and parameters; this invalidates cached results.
    fn version(&self) -> u32;

    /// Parameters as canonical JSON (used for hashing and provenance).
    fn params_json(&self) -> serde_json::Value;

    fn inputs(&self) -> Vec<FieldSpec>;

    fn outputs(&self) -> Vec<FieldSpec>;

    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        Vec::new()
    }

    /// Compute the outputs, in the same order as [`outputs`](Self::outputs).
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError>;
}

#[derive(Debug, thiserror::Error)]
pub enum ProcessError {
    #[error("invalid parameters: {0}")]
    InvalidParams(String),
    #[error("missing input field '{0}'")]
    MissingInput(String),
    #[error("{0}")]
    Failed(String),
}

/// Constructor for a process type from its parameters.
pub type ProcessFactory = fn(serde_json::Value) -> Result<Box<dyn Process>, ProcessError>;

/// Maps process type names to constructors.
#[derive(Clone)]
pub struct ProcessRegistry {
    factories: BTreeMap<String, (ProcessFactory, &'static str)>,
}

impl std::fmt::Debug for ProcessRegistry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list().entries(self.factories.keys()).finish()
    }
}

impl ProcessRegistry {
    pub fn empty() -> Self {
        Self { factories: BTreeMap::new() }
    }

    /// Registry with all built-in process types.
    pub fn with_builtin() -> Self {
        let mut r = Self::empty();
        crate::processes::register_builtin(&mut r);
        r
    }

    /// Register a process type. Fails if the name is taken.
    pub fn register(&mut self, type_name: &str, description: &'static str, factory: ProcessFactory) -> Result<(), ProcessError> {
        if self.factories.contains_key(type_name) {
            return Err(ProcessError::InvalidParams(format!("process type '{type_name}' is already registered")));
        }
        self.factories.insert(type_name.to_string(), (factory, description));
        Ok(())
    }

    pub fn create(&self, type_name: &str, params: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
        let (f, _) = self.factories.get(type_name).ok_or_else(|| {
            ProcessError::InvalidParams(format!(
                "unknown process type '{type_name}' (registered: {})",
                self.factories.keys().cloned().collect::<Vec<_>>().join(", ")
            ))
        })?;
        f(params)
    }

    /// `(type name, one-line description)` for every registered type.
    pub fn list(&self) -> Vec<(&str, &'static str)> {
        self.factories.iter().map(|(k, (_, d))| (k.as_str(), *d)).collect()
    }
}

/// Parse a process's typed parameters from JSON, rejecting unknown keys
/// (the parameter struct should use `#[serde(deny_unknown_fields)]`) and
/// non-finite numbers.
pub fn parse_params<T: serde::de::DeserializeOwned>(type_name: &str, v: serde_json::Value) -> Result<T, ProcessError> {
    let v = if v.is_null() { serde_json::Value::Object(Default::default()) } else { v };
    serde_json::from_value(v).map_err(|e| ProcessError::InvalidParams(format!("{type_name}: {e}")))
}

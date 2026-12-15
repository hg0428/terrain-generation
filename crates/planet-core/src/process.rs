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
use crate::field::{CategoricalField, CompositionField, Field, FieldData, FieldSpec, GlobalValue};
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
        self.fields
            .get(name)
            .copied()
            .ok_or_else(|| ProcessError::MissingInput(name.to_string()))
    }

    pub fn scalar(&self, name: &str) -> Result<&'a [f64], ProcessError> {
        self.get(name)?
            .as_scalar()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not a scalar field")))
    }

    pub fn vector(&self, name: &str) -> Result<&'a [crate::math::Vec3], ProcessError> {
        self.get(name)?
            .as_vector()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not a vector field")))
    }

    pub fn categorical(&self, name: &str) -> Result<&'a CategoricalField, ProcessError> {
        self.get(name)?.as_categorical().ok_or_else(|| {
            ProcessError::Failed(format!("input '{name}' is not a categorical field"))
        })
    }

    pub fn composition(&self, name: &str) -> Result<&'a CompositionField, ProcessError> {
        self.get(name)?.as_composition().ok_or_else(|| {
            ProcessError::Failed(format!("input '{name}' is not a composition field"))
        })
    }

    pub fn layered(&self, name: &str) -> Result<&'a crate::field::LayeredField, ProcessError> {
        self.get(name)?
            .as_layered()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not a layered field")))
    }

    pub fn global(&self, name: &str) -> Result<&'a GlobalValue, ProcessError> {
        self.get(name)?.as_global().ok_or_else(|| {
            ProcessError::Failed(format!("input '{name}' is not a planet-wide value"))
        })
    }

    pub fn number(&self, name: &str) -> Result<f64, ProcessError> {
        self.global(name)?
            .as_number()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not a number")))
    }

    pub fn text(&self, name: &str) -> Result<&'a str, ProcessError> {
        self.global(name)?
            .as_text()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not text")))
    }

    pub fn map(&self, name: &str) -> Result<&'a BTreeMap<String, f64>, ProcessError> {
        self.global(name)?
            .as_map()
            .ok_or_else(|| ProcessError::Failed(format!("input '{name}' is not a map")))
    }
}

/// A promise a process makes about its outputs, checked after every run.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(tag = "law", rename_all = "snake_case")]
pub enum ConservationLaw {
    /// ∫ output dA = ∫ input dA over the sphere (physical areas), within a
    /// relative tolerance. For scalar fields.
    ScalarIntegral {
        input: String,
        output: String,
        rel_tolerance: f64,
    },
    /// ∫ input dA = Σ coefficient · ∫ term dA, for balances with more than one
    /// output, e.g. elevation before = elevation after − material added
    /// (terms `[("elevation_after", 1.0), ("fill", -1.0)]`). Error relative
    /// to ∫ |input| dA, as for `ScalarIntegral`.
    ScalarBalance {
        input: String,
        terms: Vec<(String, f64)>,
        rel_tolerance: f64,
    },
    /// A planet-wide map equals the key-wise sum of other maps, e.g.
    /// bulk element masses = core + mantle + crust. The error is the largest
    /// key-wise difference relative to the total of the input map. Names may
    /// refer to outputs of this stage or to earlier fields.
    MapSum {
        input: String,
        outputs: Vec<String>,
        rel_tolerance: f64,
    },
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
        Self {
            factories: BTreeMap::new(),
        }
    }

    /// Registry with all built-in process types.
    pub fn with_builtin() -> Self {
        let mut r = Self::empty();
        crate::processes::register_builtin(&mut r);
        r
    }

    /// Register a process type. Fails if the name is taken.
    pub fn register(
        &mut self,
        type_name: &str,
        description: &'static str,
        factory: ProcessFactory,
    ) -> Result<(), ProcessError> {
        if self.factories.contains_key(type_name) {
            return Err(ProcessError::InvalidParams(format!(
                "process type '{type_name}' is already registered"
            )));
        }
        self.factories
            .insert(type_name.to_string(), (factory, description));
        Ok(())
    }

    pub fn create(
        &self,
        type_name: &str,
        params: serde_json::Value,
    ) -> Result<Box<dyn Process>, ProcessError> {
        let (f, _) = self.factories.get(type_name).ok_or_else(|| {
            ProcessError::InvalidParams(format!(
                "unknown process type '{type_name}' (registered: {})",
                self.factories
                    .keys()
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        })?;
        f(params)
    }

    /// `(type name, one-line description)` for every registered type.
    pub fn list(&self) -> Vec<(&str, &'static str)> {
        self.factories
            .iter()
            .map(|(k, (_, d))| (k.as_str(), *d))
            .collect()
    }
}

/// Parse a process's typed parameters from JSON, rejecting unknown keys
/// (the parameter struct should use `#[serde(deny_unknown_fields)]`) and
/// non-finite numbers.
pub fn parse_params<T: serde::de::DeserializeOwned>(
    type_name: &str,
    v: serde_json::Value,
) -> Result<T, ProcessError> {
    let v = if v.is_null() {
        serde_json::Value::Object(Default::default())
    } else {
        v
    };
    serde_json::from_value(v).map_err(|e| ProcessError::InvalidParams(format!("{type_name}: {e}")))
}

/// Field names of a process: each has a canonical name, which a stage can
/// override with a `rename = { canonical = "actual" }` parameter. This lets the
/// same process type appear several times in a pipeline, or plug into a
/// differently named field, without every process growing name parameters.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct FieldNames {
    map: BTreeMap<String, String>,
}

impl FieldNames {
    /// Resolve `rename` against the canonical names. Unknown keys and invalid
    /// names are errors.
    pub fn new(
        type_name: &str,
        canonical: &[&str],
        rename: &BTreeMap<String, String>,
    ) -> Result<Self, ProcessError> {
        for (k, v) in rename {
            if !canonical.contains(&k.as_str()) {
                return Err(ProcessError::InvalidParams(format!(
                    "{type_name}: rename has unknown field '{k}' (fields: {})",
                    canonical.join(", ")
                )));
            }
            if !crate::pipeline::is_valid_name(v) {
                return Err(ProcessError::InvalidParams(format!(
                    "{type_name}: '{v}' is not a valid field name"
                )));
            }
        }
        let map = canonical
            .iter()
            .map(|c| {
                (
                    c.to_string(),
                    rename.get(*c).cloned().unwrap_or_else(|| c.to_string()),
                )
            })
            .collect();
        Ok(Self { map })
    }

    /// Actual name of a canonical field. Panics on a name the process did not declare (a bug).
    pub fn get(&self, canonical: &str) -> &str {
        self.map
            .get(canonical)
            .unwrap_or_else(|| panic!("undeclared field name '{canonical}'"))
    }
}

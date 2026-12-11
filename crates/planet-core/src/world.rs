//! [`World`]: a generated planet: config, grid, material database and fields.
//!
//! This is the main entry point for library users:
//!
//! ```no_run
//! use planet_core::{config::PlanetConfig, world::{World, GenerateOptions}};
//! let cfg = PlanetConfig::preset("small-test").unwrap();
//! let world = World::generate(cfg, GenerateOptions::default()).unwrap();
//! world.save("worlds/small".as_ref(), true).unwrap();
//! let elevation = world.field("elevation").unwrap().as_scalar().unwrap();
//! ```

use crate::config::{ConfigError, PlanetConfig};
use crate::field::Field;
use crate::grid::{GeodesicGrid, SphereGrid, geodesic::GridError};
use crate::material::{MaterialDatabase, MaterialError};
use crate::pipeline::{
    FieldRecord, NoCache, Pipeline, PipelineError, RunEnv, StageCache, StageRecord,
};
use crate::process::ProcessRegistry;
use crate::store::{self, StoreError};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Any error from the engine.
#[derive(Debug, thiserror::Error)]
pub enum EngineError {
    #[error(transparent)]
    Config(#[from] ConfigError),
    #[error(transparent)]
    Grid(#[from] GridError),
    #[error(transparent)]
    Material(#[from] MaterialError),
    #[error(transparent)]
    Pipeline(#[from] PipelineError),
    #[error(transparent)]
    Store(#[from] StoreError),
    #[error("{0}")]
    Other(String),
}

/// Options for [`World::generate`].
pub struct GenerateOptions<'a> {
    /// Process types available to the pipeline (defaults to the built-ins).
    pub registry: ProcessRegistry,
    /// Reuse unchanged stages from a previously saved world at this path.
    pub reuse_from: Option<PathBuf>,
    /// Progress output.
    pub log: Option<&'a (dyn Fn(&str) + Sync)>,
}

impl Default for GenerateOptions<'_> {
    fn default() -> Self {
        Self {
            registry: ProcessRegistry::with_builtin(),
            reuse_from: None,
            log: None,
        }
    }
}

/// A generated (or loaded) planet. Immutable and `Send + Sync`, so it can be
/// shared between threads (e.g. many RL environments reading one world).
#[derive(Debug, Clone)]
pub struct World {
    pub config: PlanetConfig,
    pub grid: Arc<dyn SphereGrid>,
    pub materials: Arc<MaterialDatabase>,
    pub fields: BTreeMap<String, FieldRecord>,
    pub stages: Vec<StageRecord>,
}

/// Build the grid a config asks for.
pub fn build_grid(cfg: &PlanetConfig) -> Result<Arc<dyn SphereGrid>, EngineError> {
    Ok(Arc::new(GeodesicGrid::new(cfg.grid_level())?))
}

impl World {
    /// Run the planet's pipeline.
    pub fn generate(config: PlanetConfig, opts: GenerateOptions) -> Result<Self, EngineError> {
        config.validate()?;
        let overlays: Vec<&Path> = config
            .materials
            .overlay_dirs
            .iter()
            .map(|p| p.as_path())
            .collect();
        let materials = Arc::new(MaterialDatabase::builtin_with_overlays(&overlays)?);
        let grid = build_grid(&config)?;
        let pipeline = Pipeline::from_config(&config, &opts.registry)?;
        let env = RunEnv {
            grid: &*grid,
            planet: &config,
            materials: &materials,
            log: opts.log,
        };
        let out = match &opts.reuse_from {
            Some(p) => {
                let mut cache = store::StoreCache::open(p);
                pipeline.run(&env, &mut cache)?
            }
            None => pipeline.run(&env, &mut NoCache)?,
        };
        Ok(Self {
            config,
            grid,
            materials,
            fields: out.fields,
            stages: out.stages,
        })
    }

    /// Run with a caller-provided cache (e.g. an in-memory cache across many runs).
    pub fn generate_with_cache(
        config: PlanetConfig,
        registry: &ProcessRegistry,
        cache: &mut dyn StageCache,
    ) -> Result<Self, EngineError> {
        config.validate()?;
        let overlays: Vec<&Path> = config
            .materials
            .overlay_dirs
            .iter()
            .map(|p| p.as_path())
            .collect();
        let materials = Arc::new(MaterialDatabase::builtin_with_overlays(&overlays)?);
        let grid = build_grid(&config)?;
        let pipeline = Pipeline::from_config(&config, registry)?;
        let out = pipeline.run(
            &RunEnv {
                grid: &*grid,
                planet: &config,
                materials: &materials,
                log: None,
            },
            cache,
        )?;
        Ok(Self {
            config,
            grid,
            materials,
            fields: out.fields,
            stages: out.stages,
        })
    }

    /// Save to a Zarr v3 world directory (atomically).
    pub fn save(&self, path: &Path, overwrite: bool) -> Result<(), EngineError> {
        store::save(
            path,
            overwrite,
            &self.config,
            &*self.grid,
            &self.materials,
            &self.stages,
            &self.fields,
        )?;
        Ok(())
    }

    /// Open a saved world. The grid is rebuilt from its descriptor and checked
    /// against the stored geometry; the material database is the exact one
    /// saved with the world (so overlay directories need not exist any more).
    pub fn open(path: &Path) -> Result<Self, EngineError> {
        let loaded = store::load(path)?;
        let m = loaded.manifest;
        let (e, mi, ma) = &loaded.materials_toml;
        let materials = Arc::new(MaterialDatabase::from_sources(&[("world", e, mi, ma)])?);
        if materials.content_hash() != m.materials_hash {
            return Err(EngineError::Other(format!(
                "{}: stored material database does not match its recorded hash",
                path.display()
            )));
        }
        if m.grid.kind != crate::grid::geodesic::KIND {
            return Err(EngineError::Other(format!(
                "unsupported grid kind '{}'",
                m.grid.kind
            )));
        }
        let grid: Arc<dyn SphereGrid> = Arc::new(GeodesicGrid::new(m.grid.level)?);
        if grid.descriptor() != &m.grid
            || store::positions_checksum(&*grid) != m.grid_positions_checksum
        {
            return Err(EngineError::Other(format!(
                "{}: the grid rebuilt by this engine differs from the stored grid (engine/version mismatch)",
                path.display()
            )));
        }
        Ok(Self {
            config: m.planet,
            grid,
            materials,
            fields: loaded.fields,
            stages: m.stages,
        })
    }

    pub fn field(&self, name: &str) -> Option<&Field> {
        self.fields.get(name).map(|r| &*r.field)
    }

    pub fn field_names(&self) -> Vec<&str> {
        self.fields.keys().map(|s| s.as_str()).collect()
    }

    pub fn radius_m(&self) -> f64 {
        self.config.body.radius_m
    }

    /// `(field name, data checksum)` for every field, in name order.
    pub fn checksums(&self) -> Vec<(String, String)> {
        self.fields
            .iter()
            .map(|(k, r)| (k.clone(), r.data_checksum.clone()))
            .collect()
    }
}

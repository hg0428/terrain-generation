//! Built-in process types.
//!
//! Planet formation and structure (milestone 2): `core.differentiation`,
//! `core.tectonic_regime`, `core.tectonics`, `core.isostasy`,
//! `core.crust_lithology`, `core.surface_history`, `core.landscape`,
//! `core.ocean`, `core.crust_budget`.
//!
//! Milestone 1 infrastructure processes and **placeholders** (kept for tests
//! and experiments; no longer in the default pipeline):
//!
//! - `core.test_noise` (placeholder): 3D fractal noise "elevation". Replaced by
//!   tectonics and landscape evolution in milestones 2–3.
//! - `core.test_lithology` (placeholder): assigns rock types from elevation and
//!   noise. Replaced by process-based crust and composition in milestone 2.
//! - `core.diffusion`: conservative finite-volume diffusion of a scalar field.
//!   A real building block (hillslope creep, heat conduction, smoothing) and the
//!   first process with a checked conservation law.

pub mod budget;
pub mod differentiation;
pub mod diffusion;
pub mod flexure;
pub mod isostasy;
pub mod landscape;
pub mod lithology;
pub mod ocean;
pub mod optics;
pub mod plate_history;
pub mod regime;
pub mod surface_history;
pub mod tectonics;
pub mod test_lithology;
pub mod test_noise;

use crate::config::StageConfig;
use crate::process::ProcessRegistry;

pub fn register_builtin(r: &mut ProcessRegistry) {
    r.register(
        test_noise::TYPE_NAME,
        test_noise::DESCRIPTION,
        test_noise::factory,
    )
    .expect("unique");
    r.register(
        diffusion::TYPE_NAME,
        diffusion::DESCRIPTION,
        diffusion::factory,
    )
    .expect("unique");
    r.register(
        test_lithology::TYPE_NAME,
        test_lithology::DESCRIPTION,
        test_lithology::factory,
    )
    .expect("unique");
    r.register(
        differentiation::TYPE_NAME,
        differentiation::DESCRIPTION,
        differentiation::factory,
    )
    .expect("unique");
    r.register(regime::TYPE_NAME, regime::DESCRIPTION, regime::factory)
        .expect("unique");
    r.register(
        tectonics::TYPE_NAME,
        tectonics::DESCRIPTION,
        tectonics::factory,
    )
    .expect("unique");
    r.register(
        isostasy::TYPE_NAME,
        isostasy::DESCRIPTION,
        isostasy::factory,
    )
    .expect("unique");
    r.register(ocean::TYPE_NAME, ocean::DESCRIPTION, ocean::factory)
        .expect("unique");
    r.register(
        landscape::TYPE_NAME,
        landscape::DESCRIPTION,
        landscape::factory,
    )
    .expect("unique");
    r.register(
        lithology::TYPE_NAME,
        lithology::DESCRIPTION,
        lithology::factory,
    )
    .expect("unique");
    r.register(optics::TYPE_NAME, optics::DESCRIPTION, optics::factory)
        .expect("unique");
    r.register(
        surface_history::TYPE_NAME,
        surface_history::DESCRIPTION,
        surface_history::factory,
    )
    .expect("unique");
    r.register(budget::TYPE_NAME, budget::DESCRIPTION, budget::factory)
        .expect("unique");
}

/// The pipeline used when a planet config lists no stages (milestone 2):
/// planet formation, tectonic regime, a kinematic tectonic snapshot,
/// isostasy and the ocean. Every stage takes its planet-specific behaviour
/// from the config's physical sections; `stage_params` tweaks parameters.
pub fn default_stages() -> Vec<StageConfig> {
    let stage = |id: &str, process: &str, params: &str| StageConfig {
        id: id.into(),
        process: process.into(),
        params: toml::from_str(params).expect("valid default params"),
    };
    vec![
        stage("differentiation", differentiation::TYPE_NAME, ""),
        stage("regime", regime::TYPE_NAME, ""),
        stage("tectonics", tectonics::TYPE_NAME, ""),
        stage("isostasy", isostasy::TYPE_NAME, ""),
        // Bedrock first; the surface history (impacts, lava) then produces the
        // surface material and minerals.
        stage(
            "lithology",
            lithology::TYPE_NAME,
            "rename = { surface_material = \"bedrock_material\", surface_minerals = \"bedrock_minerals\" }",
        ),
        // The surface history's surface and column are intermediate: the
        // landscape stage (or its pass-through) gives the final ones.
        stage(
            "surface_history",
            surface_history::TYPE_NAME,
            "rename = { surface_material = \"surface_material_resurfaced\", surface_minerals = \"surface_minerals_resurfaced\", column = \"column_resurfaced\" }",
        ),
        stage(
            "space_weathering",
            optics::TYPE_NAME,
            "rename = { surface_minerals = \"surface_minerals_resurfaced\" }",
        ),
        // Rivers and the sea reshape the surface where there is liquid water;
        // elsewhere this passes it through.
        stage(
            "landscape",
            landscape::TYPE_NAME,
            "rename = { elevation_dry = \"elevation_resurfaced\" }",
        ),
        stage(
            "ocean",
            ocean::TYPE_NAME,
            "rename = { elevation_dry = \"elevation_eroded\" }",
        ),
        stage("budget", budget::TYPE_NAME, ""),
    ]
}

//! Built-in process types.
//!
//! Milestone 1 ships infrastructure processes plus **placeholders**:
//!
//! - `core.test_noise` (placeholder): 3D fractal noise "elevation". Replaced by
//!   tectonics and landscape evolution in milestones 2–3.
//! - `core.test_lithology` (placeholder): assigns rock types from elevation and
//!   noise. Replaced by process-based crust and composition in milestone 2.
//! - `core.diffusion`: conservative finite-volume diffusion of a scalar field.
//!   A real building block (hillslope creep, heat conduction, smoothing) and the
//!   first process with a checked conservation law.

pub mod diffusion;
pub mod test_lithology;
pub mod test_noise;

use crate::config::StageConfig;
use crate::process::ProcessRegistry;

pub fn register_builtin(r: &mut ProcessRegistry) {
    r.register(test_noise::TYPE_NAME, test_noise::DESCRIPTION, test_noise::factory).expect("unique");
    r.register(diffusion::TYPE_NAME, diffusion::DESCRIPTION, diffusion::factory).expect("unique");
    r.register(test_lithology::TYPE_NAME, test_lithology::DESCRIPTION, test_lithology::factory).expect("unique");
}

/// The pipeline used when a planet config lists no stages: placeholder terrain,
/// smoothed by diffusion, with placeholder rock types.
pub fn default_stages() -> Vec<StageConfig> {
    let table = |s: &str| -> toml::Table { toml::from_str(s).expect("valid default params") };
    vec![
        StageConfig {
            id: "terrain_noise".into(),
            process: test_noise::TYPE_NAME.into(),
            params: table("output = \"elevation_raw\"\namplitude_m = 8000.0\noffset_m = -400.0\n"),
        },
        StageConfig {
            id: "smoothing".into(),
            process: diffusion::TYPE_NAME.into(),
            params: table(
                "input = \"elevation_raw\"\noutput = \"elevation\"\nunit = \"m\"\ndiffusivity_m2_s = 1.0\nsmoothing_length_m = 30000.0\n",
            ),
        },
        StageConfig {
            id: "lithology".into(),
            process: test_lithology::TYPE_NAME.into(),
            params: table("elevation = \"elevation\"\n"),
        },
    ]
}

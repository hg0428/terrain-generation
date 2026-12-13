//! End-to-end tests: generation, determinism, storage round trips, caching.

use planet_core::config::PlanetConfig;
use planet_core::pipeline::MemoryCache;
use planet_core::process::ProcessRegistry;
use planet_core::world::{GenerateOptions, World};
use std::path::{Path, PathBuf};

fn small(level: u32) -> PlanetConfig {
    let mut c = PlanetConfig::preset("small-test").unwrap();
    c.grid.level = Some(level);
    c
}

fn tmpdir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("planet-world-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn generate_in_pool(cfg: PlanetConfig, threads: usize) -> World {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    pool.install(|| World::generate(cfg, GenerateOptions::default()).unwrap())
}

#[test]
fn identical_across_thread_counts_and_runs() {
    let a = generate_in_pool(small(5), 1);
    let b = generate_in_pool(small(5), 8);
    let c = generate_in_pool(small(5), 3);
    assert_eq!(a.checksums(), b.checksums());
    assert_eq!(a.checksums(), c.checksums());
}

#[test]
fn seed_changes_output() {
    let a = World::generate(small(4), GenerateOptions::default()).unwrap();
    let mut cfg = small(4);
    cfg.seed = 2;
    let b = World::generate(cfg, GenerateOptions::default()).unwrap();
    assert_ne!(
        a.fields["elevation"].data_checksum,
        b.fields["elevation"].data_checksum
    );
}

/// Pinned checksums guard against unintended changes to generated output
/// (including cross-platform drift when run on other machines/CI).
/// Regenerate deliberately with: `UPDATE_GOLDEN=1 cargo test -p planet-core --test world golden`
#[test]
fn golden_checksums() {
    let world = World::generate(small(5), GenerateOptions::default()).unwrap();
    let mut actual = serde_json::Map::new();
    actual.insert("grid_id".into(), world.grid.descriptor().id.clone().into());
    actual.insert(
        "grid_positions".into(),
        planet_core::store::positions_checksum(&*world.grid).into(),
    );
    actual.insert("materials".into(), world.materials.content_hash().into());
    for (k, v) in world.checksums() {
        actual.insert(format!("field:{k}"), v.into());
    }
    let actual = serde_json::Value::Object(actual);
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/small_test_level5.json");
    if std::env::var("UPDATE_GOLDEN").is_ok() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, serde_json::to_string_pretty(&actual).unwrap() + "\n").unwrap();
        return;
    }
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|_| panic!("missing {}; run with UPDATE_GOLDEN=1", path.display()));
    let expected: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(
        actual, expected,
        "generated output changed; if intended, regenerate the golden file"
    );
}

#[test]
fn save_open_roundtrip() {
    let dir = tmpdir("roundtrip");
    let path = dir.join("w");
    let world = World::generate(small(4), GenerateOptions::default()).unwrap();
    world.save(&path, false).unwrap();
    let back = World::open(&path).unwrap();
    assert_eq!(world.checksums(), back.checksums());
    assert_eq!(world.config, back.config);
    assert_eq!(world.stages.len(), back.stages.len());
    for (name, rec) in &world.fields {
        assert_eq!(*rec.field, *back.fields[name].field, "{name}");
    }
    // Saving again without overwrite fails; with overwrite succeeds.
    assert!(world.save(&path, false).is_err());
    world.save(&path, true).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn refuses_to_overwrite_non_world_directory() {
    let dir = tmpdir("nonworld");
    let victim = dir.join("important");
    std::fs::create_dir_all(&victim).unwrap();
    std::fs::write(victim.join("notes.txt"), "keep me").unwrap();
    let world = World::generate(small(2), GenerateOptions::default()).unwrap();
    assert!(world.save(&victim, true).is_err());
    assert_eq!(
        std::fs::read_to_string(victim.join("notes.txt")).unwrap(),
        "keep me"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn reuse_from_saved_world_skips_unchanged_stages() {
    let dir = tmpdir("reuse");
    let path = dir.join("w");
    let first = World::generate(small(4), GenerateOptions::default()).unwrap();
    first.save(&path, false).unwrap();

    // Same config: everything comes from the store.
    let again = World::generate(
        small(4),
        GenerateOptions {
            reuse_from: Some(path.clone()),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(again.stages.iter().all(|s| s.cache_hit));
    assert_eq!(first.checksums(), again.checksums());

    // Change the surface-history stage's parameters: it and the stages that read its
    // outputs rerun; stages before it, and the budget (which does not read
    // them), are reused.
    let mut cfg = small(4);
    cfg.stages = planet_core::processes::default_stages();
    let ids: Vec<&str> = cfg.stages.iter().map(|s| s.id.as_str()).collect();
    assert_eq!(
        ids,
        [
            "differentiation",
            "regime",
            "tectonics",
            "isostasy",
            "lithology",
            "surface_history",
            "space_weathering",
            "landscape",
            "ocean",
            "budget"
        ]
    );
    let mut craters = toml::Table::new();
    craters.insert("flux_scale".into(), toml::Value::Float(0.5));
    cfg.stages[5]
        .params
        .insert("craters".into(), toml::Value::Table(craters));
    let changed = World::generate(
        cfg,
        GenerateOptions {
            reuse_from: Some(path.clone()),
            ..Default::default()
        },
    )
    .unwrap();
    let hits: Vec<bool> = changed.stages.iter().map(|s| s.cache_hit).collect();
    assert_eq!(
        hits,
        vec![
            true, true, true, true, true, false, false, false, false, true
        ]
    );
    assert_ne!(
        first.fields["elevation"].data_checksum,
        changed.fields["elevation"].data_checksum
    );
    assert_eq!(
        first.fields["crust_thickness"].data_checksum,
        changed.fields["crust_thickness"].data_checksum
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn memory_cache_across_generations() {
    let reg = ProcessRegistry::with_builtin();
    let mut cache = MemoryCache::new();
    let a = World::generate_with_cache(small(3), &reg, &mut cache).unwrap();
    let b = World::generate_with_cache(small(3), &reg, &mut cache).unwrap();
    assert!(b.stages.iter().all(|s| s.cache_hit));
    assert_eq!(a.checksums(), b.checksums());
}

#[test]
fn renaming_planet_does_not_invalidate_cache_but_physics_does() {
    let reg = ProcessRegistry::with_builtin();
    let mut cache = MemoryCache::new();
    World::generate_with_cache(small(3), &reg, &mut cache).unwrap();
    let mut renamed = small(3);
    renamed.name = "Renamed".into();
    let w = World::generate_with_cache(renamed, &reg, &mut cache).unwrap();
    assert!(w.stages.iter().all(|s| s.cache_hit));
    let mut bigger = small(3);
    bigger.body.radius_m *= 2.0;
    let w = World::generate_with_cache(bigger, &reg, &mut cache).unwrap();
    assert!(w.stages.iter().all(|s| !s.cache_hit));
}

#[test]
fn custom_stage_list_from_toml() {
    let text = r#"
        name = "Custom"
        seed = 7
        [body]
        radius_m = 5.0e5
        mass_kg = 1.0e21
        rotation_period_s = 50000.0
        axial_tilt_deg = 0.0
        [orbit]
        orbital_period_s = 1.0e7
        eccentricity = 0.0
        [star]
        stellar_flux_w_m2 = 500.0
        [grid]
        level = 3

        [[stage]]
        id = "base"
        process = "core.test_noise"
        params = { output = "h", amplitude_m = 100.0, octaves = 3 }

        [[stage]]
        id = "smooth"
        process = "core.diffusion"
        params = { input = "h", output = "h_smooth", unit = "m", diffusivity_m2_s = 2.0, duration_s = 1.0e9 }
    "#;
    let cfg = PlanetConfig::from_toml(text).unwrap();
    let w = World::generate(cfg, GenerateOptions::default()).unwrap();
    assert_eq!(w.field_names(), vec!["h", "h_smooth"]);
    // Diffusion never creates new extrema.
    let (h, s) = (
        w.field("h").unwrap().as_scalar().unwrap(),
        w.field("h_smooth").unwrap().as_scalar().unwrap(),
    );
    let max = |v: &[f64]| v.iter().cloned().fold(f64::MIN, f64::max);
    let min = |v: &[f64]| v.iter().cloned().fold(f64::MAX, f64::min);
    assert!(max(s) <= max(h) && min(s) >= min(h));

    // A typo in params is an error, not silently ignored.
    let bad = text.replace("octaves = 3", "octavez = 3");
    assert!(
        World::generate(
            PlanetConfig::from_toml(&bad).unwrap(),
            GenerateOptions::default()
        )
        .is_err()
    );
}

/// A world generated with a material overlay (new mineral, new material,
/// replaced builtin entries) stays readable after the overlay is deleted,
/// because the merged database is saved with the world.
#[test]
fn overlay_materials_roundtrip_without_overlay_dir() {
    let dir = tmpdir("overlay");
    let overlay = dir.join("overlay");
    std::fs::create_dir_all(&overlay).unwrap();
    std::fs::write(
        overlay.join("minerals.toml"),
        r#"
schema_version = 1

[[mineral]]
id = "spodumene"
name = "Spodumene"
formula = "LiAlSi2O6"
class = "silicate"
density_kg_m3 = 3150.0
mohs_hardness = [6.5, 7.0]

[[mineral]]
id = "quartz"
replace = true
name = "Quartz (overlay)"
formula = "SiO2"
class = "silicate"
density_kg_m3 = 2700.0
"#,
    )
    .unwrap();
    std::fs::write(
        overlay.join("materials.toml"),
        r#"
schema_version = 1

[[material]]
id = "pegmatite"
name = "Lithium pegmatite"
class = "igneous_plutonic"
porosity = 0.01
minerals = { quartz = 0.30, albite = 0.30, spodumene = 0.20, orthoclase = 0.20 }

[[material]]
id = "granite"
replace = true
name = "Granite (Li-bearing overlay)"
class = "igneous_plutonic"
porosity = 0.01
minerals = { quartz = 0.30, orthoclase = 0.30, albite = 0.25, spodumene = 0.15 }
"#,
    )
    .unwrap();

    // Granite bedrock on the highlands, so the overlay's Li-bearing granite shows.
    let mut cfg = small(4);
    cfg.materials.overlay_dirs = vec![overlay.clone()];
    cfg.stage_params.insert(
        "lithology".into(),
        toml::from_str(r#"surface = { highlands = "granite" }"#).unwrap(),
    );
    let world = World::generate(cfg, GenerateOptions::default()).unwrap();
    assert_eq!(
        world.materials.mineral("quartz").unwrap().def.density_kg_m3,
        2700.0
    );
    assert!(world.materials.material("pegmatite").is_some());
    let comp = world
        .field("bedrock_minerals")
        .unwrap()
        .as_composition()
        .unwrap();
    let li = world.materials.element_fraction_field(comp, "Li").unwrap();
    let cats = world
        .field("bedrock_material")
        .unwrap()
        .as_categorical()
        .unwrap();
    let granite = cats.labels.iter().position(|l| l == "granite").unwrap() as u32;
    assert!(
        cats.values.contains(&granite),
        "test needs some granite cells"
    );
    for (c, &k) in cats.values.iter().enumerate() {
        assert_eq!(
            li[c] > 0.0,
            k == granite,
            "cell {c}: Li only in (overlay) granite"
        );
    }

    let path = dir.join("w");
    world.save(&path, false).unwrap();
    std::fs::remove_dir_all(&overlay).unwrap();
    let back = World::open(&path).unwrap();
    assert_eq!(
        back.materials.content_hash(),
        world.materials.content_hash()
    );
    assert_eq!(
        back.materials.mineral("quartz").unwrap().def.density_kg_m3,
        2700.0
    );
    assert_eq!(
        back.materials.mineral("spodumene").unwrap().def.formula,
        "LiAlSi2O6"
    );
    assert_eq!(back.checksums(), world.checksums());
    let back_comp = back
        .field("bedrock_minerals")
        .unwrap()
        .as_composition()
        .unwrap();
    assert_eq!(
        back.materials
            .element_fraction_field(back_comp, "Li")
            .unwrap(),
        li
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

//! `validate_world` on generated worlds.

use planet_core::config::PlanetConfig;
use planet_core::validate::{Reference, validate_world};
use planet_core::world::{GenerateOptions, World};

fn small(level: u32) -> World {
    let mut c = PlanetConfig::preset("small-test").unwrap();
    c.grid.level = Some(level);
    World::generate(c, GenerateOptions::default()).unwrap()
}

#[test]
fn small_test_world_passes_its_invariants() {
    let w = small(5);
    let r = validate_world(&w, None).unwrap();
    for i in &r.invariants {
        assert!(i.passed, "{}: {}", i.name, i.detail);
    }
    assert!(r.passed());
    let names: Vec<&str> = r.invariants.iter().map(|i| i.name.as_str()).collect();
    assert!(names.contains(&"finite_values"), "{names:?}");
    assert_eq!(r.world.grid_level, 5);
    assert_eq!(r.terrain.cells, w.grid.cell_count());
    assert!(r.reference.is_none());
    // The report round-trips through JSON.
    let text = serde_json::to_string(&r).unwrap();
    let back: planet_core::validate::Report = serde_json::from_str(&text).unwrap();
    assert_eq!(back.world, r.world);
}

#[test]
fn reference_is_attached_when_given() {
    let w = small(5);
    let refr = Reference::lookup("earth", 5).unwrap();
    let r = validate_world(&w, Some(&refr)).unwrap();
    assert_eq!(r.reference.as_ref().unwrap().level, 5);
}

#[test]
fn inactive_landscape_has_no_fluvial_change() {
    let mut c = PlanetConfig::preset("mars-like").unwrap();
    c.grid.level = Some(4);
    c.grid.target_spacing_m = None;
    let w = World::generate(c, GenerateOptions::default()).unwrap();
    let r = validate_world(&w, None).unwrap();
    assert!(r.passed(), "{:?}", r.invariants);
    let b = r.landscape_budget.unwrap();
    assert!(!b.active && b.reason.is_some());
    let inv = r
        .invariants
        .iter()
        .find(|i| i.name == "no_fluvial_change_when_inactive")
        .expect("invariant present for an inactive landscape");
    assert!(inv.passed);
    assert!(r.drainage.is_none());
    assert!(r.ocean_crust_age.is_none() || r.ocean_crust_age.unwrap().mean_myr.is_finite());
}

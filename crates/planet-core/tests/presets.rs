//! Validation of the presets against what is known about the bodies they
//! resemble, and stability of the result across grid resolution.
//!
//! The ranges are deliberately wide: they check that the model lands in the
//! right physical regime, not that it reproduces one planet. Each reference
//! value is noted next to its range.

use planet_core::config::PlanetConfig;
use planet_core::field::Table;
use planet_core::processes::surface_history::relax::{RegionCell, kamata_ratio};
use planet_core::world::{GenerateOptions, World};
use std::collections::BTreeSet;

fn generate(preset: &str, level: u32) -> World {
    let mut c = PlanetConfig::preset(preset).unwrap();
    c.grid.level = Some(level);
    c.grid.target_spacing_m = None;
    World::generate(c, GenerateOptions::default()).unwrap()
}

fn record(w: &World, name: &str) -> serde_json::Value {
    w.field(name)
        .unwrap()
        .as_global()
        .unwrap()
        .as_record()
        .unwrap()
        .clone()
}

fn number(w: &World, name: &str) -> f64 {
    w.field(name)
        .unwrap()
        .as_global()
        .unwrap()
        .as_number()
        .unwrap()
}

fn text(w: &World, name: &str) -> String {
    w.field(name)
        .unwrap()
        .as_global()
        .unwrap()
        .as_text()
        .unwrap()
        .to_string()
}

fn scalar<'a>(w: &'a World, name: &str) -> &'a [f64] {
    w.field(name).unwrap().as_scalar().unwrap()
}

fn table<'a>(w: &'a World, name: &str) -> &'a Table {
    w.field(name)
        .unwrap()
        .as_global()
        .unwrap()
        .as_table()
        .unwrap()
}

/// Area fraction of cells satisfying `f`.
fn area_fraction(w: &World, f: impl Fn(usize) -> bool) -> f64 {
    let a = w.grid.areas();
    let total: f64 = a.iter().sum();
    (0..a.len()).filter(|&c| f(c)).map(|c| a[c]).sum::<f64>() / total
}

fn range(x: &[f64]) -> (f64, f64) {
    x.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
            (lo.min(v), hi.max(v))
        })
}

// Earth-like checks run at level 7 (about 55 km): level 6 cells (110 km) are
// wider than continental slopes, which then smear into the 0–1 km depth band.
#[test]
fn earth_like() {
    let w = generate("earth-like", 7);
    assert_eq!(text(&w, "tectonic_regime"), "mobile_lid");
    let cmf = number(&w, "core_mass_fraction");
    assert!(
        (0.31..0.335).contains(&cmf),
        "core mass fraction {cmf} (Earth 0.323)"
    );
    let ocean = record(&w, "ocean_info");
    assert_eq!(ocean["has_ocean"], true);
    let land = ocean["land_fraction"].as_f64().unwrap();
    // Earth 0.29; across seeds 1–5 the model gives about 0.32–0.36.
    assert!((0.2..0.45).contains(&land), "land fraction {land}");
    // Collisional thickening over the history, as a share of the final
    // continental volume: about 0.77 for this seed (1.18 before new
    // subduction zones were routed around continents). The bound is
    // chosen; Earth's is roughly 0.3 (milestone3.md, open problem 1).
    let budget = &record(&w, "tectonics_info")["history"]["budget"];
    let share = budget["collision_transfer_m3"].as_f64().unwrap()
        / budget["final_continental_m3"].as_f64().unwrap();
    assert!(
        share < 0.9,
        "collisional transfer {share} × continental volume"
    );
    // Continents break along weak lithosphere (sutures, young belts,
    // stretched crust), not across cratons: the mean lithosphere thickness
    // on rift paths is well below that of the rifted continents (about 0.57
    // for this seed, 0.57–0.69 over seeds 1–5; 1 would be a random path).
    // The bound is chosen.
    let litho = |k: &str| budget[k].as_f64().unwrap();
    let path = litho("rift_path_lithosphere_sum_m") / litho("rift_path_continental_cells");
    let cont = litho("rift_continent_lithosphere_sr_m") / litho("rift_continent_area_sr");
    assert!(
        path < 0.8 * cont,
        "rift paths {path} m against continents {cont} m"
    );
    // Sea-level trace: each step's change by cause accounts for the whole
    // change from the previous step.
    let track = record(&w, "tectonics_info")["history"]["sea_track"]
        .as_array()
        .unwrap()
        .clone();
    assert!(
        track.len() > 10,
        "sea-level trace has {} samples",
        track.len()
    );
    for k in 1..track.len() {
        let sea = |i: usize| track[i]["sea_level_dry_m"].as_f64().unwrap();
        let parts: f64 = track[k]["change"]
            .as_object()
            .unwrap()
            .values()
            .map(|v| v.as_f64().unwrap())
            .sum();
        assert!(
            (sea(k) - sea(k - 1) - parts).abs() < 1e-6,
            "step {k}: sea-level change {} m, causes {parts} m",
            sea(k) - sea(k - 1)
        );
    }
    let depth = ocean["mean_ocean_depth_m"].as_f64().unwrap();
    assert!(
        (3000.0..4800.0).contains(&depth),
        "mean ocean depth {depth} m (Earth 3700)"
    );
    let (lo, hi) = range(scalar(&w, "elevation"));
    assert!(
        (-12_000.0..-5_000.0).contains(&lo),
        "deepest point {lo} m (Earth −10 900)"
    );
    assert!(
        (4_000.0..12_000.0).contains(&hi),
        "highest point {hi} m (Earth 8 850)"
    );
    // Bimodal hypsometry: the largest 1 km band above sea level and the
    // largest below it each hold at least 5× the area of the emptiest band
    // between them.
    let e = scalar(&w, "elevation");
    let band = |k: i32| {
        area_fraction(&w, |c| {
            e[c] >= k as f64 * 1000.0 && e[c] < (k + 1) as f64 * 1000.0
        })
    };
    let bands: Vec<(i32, f64)> = (-11..11).map(|k| (k, band(k))).collect();
    let top = |above: bool| {
        *bands
            .iter()
            .filter(|(k, _)| (*k >= 0) == above)
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
    };
    let (land_mode, sea_mode) = (top(true), top(false));
    let trough = bands
        .iter()
        .filter(|(k, _)| *k > sea_mode.0 && *k < land_mode.0)
        .map(|b| b.1)
        .fold(1.0, f64::min);
    assert!(
        land_mode.1 > 5.0 * trough && sea_mode.1 > 5.0 * trough,
        "not bimodal: {bands:?}"
    );
    // Loose bounds; the reference values are checked in the ignored test below.
    assert!(
        (0..=2).contains(&land_mode.0),
        "land mode at {} km",
        land_mode.0
    );
    assert!(
        (-6..=-3).contains(&sea_mode.0),
        "sea mode at {} km",
        sea_mode.0
    );
    // The crust holds a small share of the silicate Earth but most of its K.
    let budget = record(&w, "budget_info");
    let crust = budget["rock_crust_fraction_of_silicate"].as_f64().unwrap();
    assert!(
        (0.003..0.012).contains(&crust),
        "crust share {crust} (Earth ≈0.006)"
    );
    assert!(
        budget["deficits"].as_object().unwrap().is_empty(),
        "deficits {}",
        budget["deficits"]
    );
}

#[test]
fn mars_like() {
    let w = generate("mars-like", 6);
    assert_eq!(text(&w, "tectonic_regime"), "stagnant_lid");
    let cmf = number(&w, "core_mass_fraction");
    assert!(
        (0.17..0.19).contains(&cmf),
        "core mass fraction {cmf} (Mars ≈0.18)"
    );
    let (lo, hi) = range(scalar(&w, "elevation"));
    assert!(hi - lo > 10_000.0, "relief {} m (Mars ≈29 km)", hi - lo);
    let craters = table(&w, "craters");
    assert!(craters.column("diameter").unwrap().len() > 100);
    // Younger lowland plains keep fewer craters than the old highlands.
    let age = scalar(&w, "surface_age");
    let median_age = {
        let mut v = age.to_vec();
        v.sort_by(|a, b| a.total_cmp(b));
        v[v.len() / 2]
    };
    let (lat, lon) = (
        craters.column("lat").unwrap(),
        craters.column("lon").unwrap(),
    );
    let mut old = 0;
    for i in 0..lat.len() {
        let p = planet_core::math::LatLon::from_degrees(lat[i], lon[i]).to_unit_vector();
        if age[w.grid.locate(p) as usize] >= median_age {
            old += 1;
        }
    }
    assert!(
        old as f64 > 0.7 * lat.len() as f64,
        "{old} of {} craters on the older half",
        lat.len()
    );
}

#[test]
fn airless_moon() {
    let w = generate("airless-moon", 6);
    assert_eq!(text(&w, "tectonic_regime"), "inactive");
    let (lo, hi) = range(scalar(&w, "elevation"));
    assert!(
        (10_000.0..30_000.0).contains(&(hi - lo)),
        "relief {} m (Moon ≈20 km)",
        hi - lo
    );
    // Maria: some of the surface, on the thin-crust side.
    let mat = w
        .field("surface_material")
        .unwrap()
        .as_categorical()
        .unwrap();
    let mare: BTreeSet<u32> = mat
        .labels
        .iter()
        .enumerate()
        .filter(|(_, l)| l.starts_with("mare_"))
        .map(|(i, _)| i as u32)
        .collect();
    let is_mare = |c: usize| mare.contains(&mat.values[c]);
    let frac = area_fraction(&w, is_mare);
    assert!(
        (0.03..0.3).contains(&frac),
        "mare fraction {frac} (Moon ≈0.16)"
    );
    let h = scalar(&w, "crust_thickness");
    let mean = |sel: &dyn Fn(usize) -> bool| {
        let a = w.grid.areas();
        let (s, t) = (0..a.len())
            .filter(|&c| sel(c))
            .fold((0.0, 0.0), |(s, t), c| (s + h[c] * a[c], t + a[c]));
        s / t
    };
    assert!(
        mean(&is_mare) < mean(&|c| !is_mare(c)),
        "maria should sit on thinner crust"
    );
    // Craters move material; only lava adds it, and no more than requested.
    let info = record(&w, "surface_history_info");
    assert!(info["crater_net_volume_change_m3"].as_f64().unwrap().abs() < 1e3);
    let placed = info["lava_volume_placed_m3"].as_f64().unwrap();
    let requested = info["lava_volume_requested_m3"].as_f64().unwrap();
    assert!(
        placed > 0.0 && placed <= requested * (1.0 + 1e-9),
        "lava {placed} of {requested} m³"
    );
    // The layered column keeps every end-member's volume: what each change
    // handed over or took (crater cavities, blankets, lava, flow at depth,
    // sub-grid overturn) accounts for what is stored, to f32 rounding.
    let budget = info["column_budget"].as_object().unwrap();
    let column: f64 = budget
        .values()
        .map(|v| v["final_m3"].as_f64().unwrap())
        .sum();
    for (member, v) in budget {
        let off = v["unaccounted_m3"].as_f64().unwrap();
        assert!(
            off.abs() < 1e-6 * column,
            "{member}: {off} m³ unaccounted of {column}"
        );
    }
    // Ejecta sorted by depth of origin still lays down, per end-member,
    // what the cavities held.
    let ejecta = info["ejecta_budget"].as_object().unwrap();
    let sum = |k: &str| -> f64 { ejecta.values().map(|v| v[k].as_f64().unwrap()).sum() };
    // Ejecta landing on ground that formed later is erased with it.
    let (dug, laid) = (sum("excavated_m3"), sum("deposited_m3") + sum("erased_m3"));
    assert!(
        dug > 0.0 && (laid - dug).abs() < 1e-6 * dug,
        "{laid} of {dug} m³"
    );
    for (member, v) in ejecta {
        let (x, y) = (
            v["excavated_m3"].as_f64().unwrap() / dug,
            (v["deposited_m3"].as_f64().unwrap() + v["erased_m3"].as_f64().unwrap()) / laid,
        );
        assert!(
            (x - y).abs() < 0.005,
            "{member}: {y} of the ejecta laid down, {x} dug"
        );
    }
    // No part of a cell was renewed before its surface formed.
    let age = scalar(&w, "surface_age_resurfaced");
    let exp = w
        .field("surface_exposure_ages")
        .unwrap()
        .as_composition()
        .unwrap();
    let lower: Vec<f64> = exp
        .legend
        .iter()
        .map(|l| l.split_once("..").unwrap().0.parse().unwrap())
        .collect();
    assert!((0..age.len()).all(|c| exp.cell(c).all(|(b, _)| lower[b as usize] <= age[c])));
    // Optics: maria darker than highlands; values within the Clementine range.
    let r750 = scalar(&w, "reflectance_750nm");
    let mean_r = |sel: &dyn Fn(usize) -> bool| {
        let a = w.grid.areas();
        let (s, t) = (0..a.len())
            .filter(|&c| sel(c))
            .fold((0.0, 0.0), |(s, t), c| (s + r750[c] * a[c], t + a[c]));
        s / t
    };
    let (rm, rh) = (mean_r(&is_mare), mean_r(&|c| !is_mare(c)));
    assert!(
        rm < 0.8 * rh && (0.07..0.14).contains(&rm) && (0.13..0.25).contains(&rh),
        "R750 mare {rm}, highland {rh}"
    );
    // Basins: Kamata et al. (2015)'s crustal thickness ratio, the minimum of
    // the azimuthally averaged crust inside the rim over the crust at 2–3
    // radii, with mare included as in GRAIL crust models. For basins younger
    // than pre-Nectarian 4 (530–1114 km) it is 0.07–0.44 (Table 1); older,
    // relaxed ones reach 0.75–1.0.
    let craters = table(&w, "craters");
    let (lat, lon, dia, kind) = (
        craters.column("lat").unwrap(),
        craters.column("lon").unwrap(),
        craters.column("diameter").unwrap(),
        craters.column("morphology").unwrap(),
    );
    let crust = scalar(&w, "crust_thickness_resurfaced");
    let pos = w.grid.positions();
    let r = w.config.body.radius_m;
    let mut ratios = Vec::new();
    for i in 0..dia.len() {
        if dia[i] >= 500e3 {
            assert_eq!(
                kind[i],
                4.0,
                "a {} km basin should have several rings",
                dia[i] / 1e3
            );
        }
        if !(500e3..1200e3).contains(&dia[i]) {
            continue;
        }
        let c = planet_core::math::LatLon::from_degrees(lat[i], lon[i]).to_unit_vector();
        let region: Vec<RegionCell> = pos
            .iter()
            .enumerate()
            .map(|(k, p)| RegionCell {
                cell: k,
                q: p.angle_to(c) * r / (dia[i] / 2.0),
            })
            .filter(|rc| rc.q < 3.0)
            .collect();
        ratios.push(kamata_ratio(&region, w.grid.areas(), crust));
    }
    assert!(!ratios.is_empty(), "no basin of 500–1200 km in this seed");
    for x in &ratios {
        assert!(
            (0.0..0.45).contains(x),
            "basin crust ratio {x} (lunar basins after pre-Nectarian 4: 0.07–0.44): {ratios:?}"
        );
    }
    // Lava loads the lithosphere: the ground sinks under it, and the whole
    // deflection holds at most the lava's weight over the mantle's.
    let sub = scalar(&w, "lava_load_subsidence");
    let lava = scalar(&w, "lava_thickness");
    let a = w.grid.areas();
    let (vs, vl): (f64, f64) = (0..a.len()).fold((0.0, 0.0), |(s, l), c| {
        (s + sub[c] * a[c], l + lava[c] * a[c])
    });
    assert!(
        vs > 0.0 && vs < vl,
        "subsidence volume {vs} vs lava volume {vl} (unit-sphere areas)"
    );
}

/// The relaxation option and crust inflow: with an early thin lithosphere (12 km at 4.2 Gyr,
/// 30 km from 4.1 Gyr) the oldest basins relax and later ones do not, the
/// relaxed basins' crust ratio rises, and the crater record is unchanged.
/// (Crust conservation per basin is a unit test in `relax`; the elevation
/// balance including the uplift is checked by the stage's conservation law.)
#[test]
fn moon_basin_relaxation_option() {
    const GYR: f64 = 365.25 * 86_400.0 * 1e9;
    let run = |on: bool| {
        let mut c = PlanetConfig::preset("airless-moon").unwrap();
        c.grid.level = Some(6);
        c.grid.target_spacing_m = None;
        if on {
            let te: Vec<toml::Value> = [
                [4.2, 12.0e3],
                [4.1, 30.0e3],
                [3.9, 30.0e3],
                [3.7, 50.0e3],
                [1.2, 100.0e3],
            ]
            .iter()
            .map(|[t, h]| {
                toml::Value::Array(vec![toml::Value::Float(t * GYR), toml::Value::Float(*h)])
            })
            .collect();
            // Added to the preset's own overrides (its eruption history among them).
            let sh = c.stage_params.entry("surface_history".into()).or_default();
            let mut lith = toml::Table::new();
            lith.insert("elastic_thickness_table".into(), toml::Value::Array(te));
            let mut relax = toml::Table::new();
            relax.insert("mode".into(), "on".into());
            sh.insert("lithosphere".into(), toml::Value::Table(lith));
            sh.insert("relaxation".into(), toml::Value::Table(relax));
        }
        World::generate(c, GenerateOptions::default()).unwrap()
    };
    let (off, on) = (run(false), run(true));
    let info = record(&on, "surface_history_info");
    assert!(info["basins_relaxed"].as_u64().unwrap() > 0, "{info}");
    let before_after = info["relaxed_kamata_ratio_before_after_mean"]
        .as_array()
        .unwrap();
    assert!(
        before_after[1].as_f64().unwrap() > before_after[0].as_f64().unwrap() + 0.1,
        "{before_after:?}"
    );
    let craters = table(&on, "craters");
    let (age, dia, frac) = (
        craters.column("age").unwrap(),
        craters.column("diameter").unwrap(),
        craters.column("relaxed_fraction").unwrap(),
    );
    for i in 0..age.len() {
        if age[i] <= 4.1 * GYR || dia[i] < 200e3 {
            assert_eq!(
                frac[i],
                0.0,
                "basin of {} km at {} Gyr relaxed",
                dia[i] / 1e3,
                age[i] / GYR
            );
        }
        assert!((0.0..=0.7).contains(&frac[i]));
    }
    // Crust inflow (on by default) uses the same table: only the early basins get a cap.
    assert!(
        info["basins_with_crust_inflow"].as_u64().unwrap() > 0,
        "{info}"
    );
    let cap = craters.column("crust_cap_fraction").unwrap();
    for i in 0..age.len() {
        if age[i] <= 4.1 * GYR || dia[i] < 200e3 {
            assert_eq!(
                cap[i],
                0.0,
                "basin of {} km at {} Gyr got a crustal cap",
                dia[i] / 1e3,
                age[i] / GYR
            );
        }
    }
    assert_eq!(
        record(&off, "surface_history_info")["basins_with_crust_inflow"].as_u64(),
        Some(0)
    );
    // The crater record is the same; only relaxed cells move.
    assert_eq!(table(&off, "craters").column("diameter").unwrap(), dia);
    let uplift = scalar(&on, "basin_relaxation_uplift");
    assert!(uplift.iter().any(|&u| u > 100.0) && uplift.iter().any(|&u| u < 0.0));
    assert!(
        scalar(&off, "basin_relaxation_uplift")
            .iter()
            .all(|&u| u == 0.0)
    );
}

/// The enriched terrane and the `flows` emplacement are options: with the
/// defaults there is no terrane and lava fills lakes. With a terrane whose
/// sources are more productive, more of the lava lies in it; flows conserve
/// volume and cover more ground than lakes for the same volume.
#[test]
fn moon_enriched_terrane_and_flow_options() {
    let run_with = |fraction: f64, k: f64, emplacement: &str, vents: &str| {
        let mut c = PlanetConfig::preset("airless-moon").unwrap();
        c.grid.level = Some(6);
        c.grid.target_spacing_m = None;
        // Added to the preset's own overrides (its eruption history among them).
        c.stage_params
            .entry("tectonics".into())
            .or_default()
            .insert("enriched_terrane_fraction".into(), fraction.into());
        let sh = c.stage_params.entry("surface_history".into()).or_default();
        let volc = sh
            .entry("volcanism")
            .or_insert_with(|| toml::Value::Table(toml::Table::new()))
            .as_table_mut()
            .expect("a table");
        volc.insert("enriched_productivity".into(), k.into());
        volc.insert("emplacement".into(), emplacement.into());
        volc.insert("vent_model".into(), vents.into());
        World::generate(c, GenerateOptions::default()).unwrap()
    };
    let run =
        |fraction: f64, k: f64, emplacement: &str| run_with(fraction, k, emplacement, "cells");
    let default = generate("airless-moon", 6);
    assert!(
        scalar(&default, "enriched_terrane")
            .iter()
            .all(|&v| v == 0.0)
    );
    let share_in_terrane = |w: &World| {
        let (lava, terrane, a) = (
            scalar(w, "lava_thickness"),
            scalar(w, "enriched_terrane"),
            w.grid.areas(),
        );
        let total: f64 = (0..a.len()).map(|c| lava[c] * a[c]).sum();
        (0..a.len())
            .filter(|&c| terrane[c] >= 0.5)
            .map(|c| lava[c] * a[c])
            .sum::<f64>()
            / total
    };
    let (plain, boosted) = (run(0.1656, 1.0, "lakes"), run(0.1656, 10.0, "lakes"));
    let measured = record(&plain, "tectonics_info")["enriched_terrane"]["area_fraction"]
        .as_f64()
        .unwrap();
    assert!((measured - 0.1656).abs() < 0.02, "{measured}");
    let (s1, s10) = (share_in_terrane(&plain), share_in_terrane(&boosted));
    assert!(s10 > s1 + 0.2, "lava share in the terrane {s1} → {s10}");
    // Flows: the same volume placed, over more ground.
    let flows = run(0.1656, 10.0, "flows");
    let placed = |w: &World| {
        record(w, "surface_history_info")["lava_volume_placed_m3"]
            .as_f64()
            .unwrap()
    };
    assert!((placed(&flows) - placed(&boosted)).abs() < 1e-6 * placed(&boosted));
    let lava_f = scalar(&flows, "lava_thickness");
    let lava_l = scalar(&boosted, "lava_thickness");
    assert!(
        area_fraction(&flows, |c| lava_f[c] > 0.0) > area_fraction(&boosted, |c| lava_l[c] > 0.0)
    );
    // Dike vents: the whole volume is placed, in batches no larger than a
    // dike's, and the default run reports the cells model.
    let dikes = run_with(0.0, 1.0, "flows", "dikes");
    let info = record(&dikes, "surface_history_info");
    assert_eq!(info["vent_model"], "dikes");
    assert!((placed(&dikes) - placed(&boosted)).abs() < 1e-6 * placed(&boosted));
    let eruptions = table(&dikes, "eruptions");
    let volumes = eruptions.column("volume").unwrap();
    assert!(volumes.iter().all(|&v| v <= 600.0e9 * (1.0 + 1e-9)));
    assert_eq!(
        record(&default, "surface_history_info")["vent_model"],
        "cells"
    );
}

#[test]
fn stable_across_resolution() {
    let (a, b) = (generate("airless-moon", 5), generate("airless-moon", 6));
    for name in ["core_mass_fraction", "tectonic_regime"] {
        assert_eq!(
            a.field(name).unwrap().as_global(),
            b.field(name).unwrap().as_global(),
            "{name}"
        );
    }
    // Every crater drawn at the coarse level is drawn identically at the fine one.
    let key = |w: &World| -> BTreeSet<(u64, u64)> {
        let t = table(w, "craters");
        let (d, age) = (t.column("diameter").unwrap(), t.column("age").unwrap());
        d.iter()
            .zip(age)
            .map(|(d, a)| (d.to_bits(), a.to_bits()))
            .collect()
    };
    let (ka, kb) = (key(&a), key(&b));
    assert!(
        !ka.is_empty() && ka.is_subset(&kb),
        "{} coarse craters, {} missing at the finer level",
        ka.len(),
        ka.difference(&kb).count()
    );

    let (e5, e6) = (generate("earth-like", 5), generate("earth-like", 6));
    let land = |w: &World| record(w, "ocean_info")["land_fraction"].as_f64().unwrap();
    assert!(
        (land(&e5) - land(&e6)).abs() < 0.05,
        "land fraction {} vs {}",
        land(&e5),
        land(&e6)
    );
    let plates = |w: &World| table(w, "plates").column("id").map(|c| c.len());
    assert_eq!(plates(&e5), plates(&e6), "plate count");
}

/// Earth's own hypsometry: land mode in the lowest kilometre and a land
/// fraction near Earth's, which plate-history denudation and landscape
/// evolution give (land median is still above Earth's: see docs/milestone3.md).
#[test]
fn earth_hypsometry_reference() {
    let w = generate("earth-like", 7);
    let e = scalar(&w, "elevation");
    let band = |k: i32| {
        area_fraction(&w, |c| {
            e[c] >= k as f64 * 1000.0 && e[c] < (k + 1) as f64 * 1000.0
        })
    };
    let land_mode = (0..11)
        .max_by(|&a, &b| band(a).total_cmp(&band(b)))
        .unwrap();
    assert_eq!(
        land_mode,
        0,
        "land mode at {land_mode}–{} km (Earth 0–1 km)",
        land_mode + 1
    );
    let land = record(&w, "ocean_info")["land_fraction"].as_f64().unwrap();
    assert!(
        (0.25..0.33).contains(&land),
        "land fraction {land} (Earth 0.29)"
    );
}

// Starting continental thickness spread and the oceanic sediment layer of the
// plate history (level 6: these are bookkeeping and mechanism checks).
#[test]
fn earth_like_history_thickness_and_ocean_sediment() {
    let run = |overrides: &[(&str, toml::Value)]| {
        let mut c = PlanetConfig::preset("earth-like").unwrap();
        c.grid.level = Some(6);
        c.grid.target_spacing_m = None;
        let t = c.stage_params.entry("tectonics".into()).or_default();
        for (k, v) in overrides {
            t.insert((*k).into(), v.clone());
        }
        let w = World::generate(c, GenerateOptions::default()).unwrap();
        record(&w, "tectonics_info")["history"].clone()
    };
    let spread = |h: &serde_json::Value, at: usize| {
        let q = &h["sea_track"][at]["undeformed_initial_height_m"];
        q[4].as_f64().unwrap() - q[0].as_f64().unwrap()
    };
    let budget = |h: &serde_json::Value, k: &str| h["budget"][k].as_f64().unwrap();

    let uniform = run(&[]);
    let varied = run(&[("continental_thickness_variation", 0.15.into())]);
    // The spread keeps the mean: same starting continental volume.
    let (v0, v1) = (
        budget(&varied, "initial_continental_m3"),
        budget(&uniform, "initial_continental_m3"),
    );
    assert!((v0 / v1 - 1.0).abs() < 1e-9, "starting volume {v0} vs {v1}");
    // At 100 Myr, before the sea reaches it, the bulk of uniform starting
    // crust is still one level (its 10th and 50th height percentiles agree;
    // crust flowing in from thickened belts raises a top tail). Varied
    // starting crust is not one level.
    let at = uniform["sea_track"].as_array().unwrap().len() / 5;
    let q = |h: &serde_json::Value, i: usize| {
        h["sea_track"][at]["undeformed_initial_height_m"][i]
            .as_f64()
            .unwrap()
    };
    assert!(
        (q(&uniform, 2) - q(&uniform, 0)).abs() < 1.0,
        "uniform crust p10 {} m, p50 {} m",
        q(&uniform, 0),
        q(&uniform, 2)
    );
    assert!(
        spread(&varied, at) > 50.0,
        "varied spread {}",
        spread(&varied, at)
    );
    assert_eq!(budget(&uniform, "ocean_sediment_deposited_m3"), 0.0);

    // Oceanic sediment layer: deposited, mostly subducted, and accounted for.
    let layer = run(&[("ocean_sediment_layer", true.into())]);
    let dep = budget(&layer, "ocean_sediment_deposited_m3");
    let sub = budget(&layer, "ocean_sediment_subducted_m3");
    assert!(dep > 0.0 && sub > 0.0, "deposited {dep}, subducted {sub}");
    let residual = dep
        - sub
        - budget(&layer, "ocean_sediment_absorbed_m3")
        - budget(&layer, "ocean_sediment_eroded_m3")
        + budget(&layer, "ocean_sediment_resampling_m3")
        - budget(&layer, "final_ocean_sediment_m3");
    assert!(
        residual.abs() < 1e-9 * dep,
        "sediment budget residual {residual} m³"
    );
}

// Slab-driven mantle flow (slab suction): spreading slab force over
// neighbouring plates slows the fastest plates (level 6). The mean-speed
// check is only a sanity check (speeds are scaled to it by construction);
// the fastest-plate check is the mechanism check.
#[test]
fn earth_like_history_slab_suction() {
    let run = |suction: f64| {
        let mut c = PlanetConfig::preset("earth-like").unwrap();
        c.grid.level = Some(6);
        c.grid.target_spacing_m = None;
        let t = c.stage_params.entry("tectonics".into()).or_default();
        t.insert("slab_suction_fraction".into(), suction.into());
        let w = World::generate(c, GenerateOptions::default()).unwrap();
        record(&w, "tectonics_info")["history"].clone()
    };
    let median = |h: &serde_json::Value, k: &str| {
        let t = h["sea_track"].as_array().unwrap();
        let mut v: Vec<f64> = t[t.len() / 5..]
            .iter()
            .map(|x| x[k].as_f64().unwrap())
            .collect();
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let (off, on) = (run(0.0), run(0.9));
    let target = 0.05 / (365.25 * 86400.0);
    for h in [&off, &on] {
        let mean = median(h, "mean_speed_m_s");
        assert!((mean / target - 1.0).abs() < 0.1, "mean speed {mean}");
    }
    let (f0, f1) = (median(&off, "max_speed_m_s"), median(&on, "max_speed_m_s"));
    assert!(f1 < 0.85 * f0, "fastest plate {f1} with suction vs {f0}");
}

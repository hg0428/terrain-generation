//! `planet`: command-line interface to the planetary simulation engine.

use anyhow::{Context, Result, anyhow, bail};
use clap::{Parser, Subcommand, ValueEnum};
use planet_core::config::PlanetConfig;
use planet_core::export::{self, Colormap, Projection, Range, RenderOptions, Sampling};
use planet_core::field::{Field, FieldData, FieldSpec};
use planet_core::grid::{GeodesicGrid, SphereGrid, geodesic};
use planet_core::material::MaterialDatabase;
use planet_core::pipeline::scalar_integral;
use planet_core::process::ProcessRegistry;
use planet_core::units::Unit;
use planet_core::validate::{self, Reference};
use planet_core::world::{GenerateOptions, World};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "planet",
    version,
    about = "Universal planetary simulation engine"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// List built-in planet presets.
    Presets,
    /// Print a planet config (a preset, with its pipeline written out) as TOML.
    Config {
        /// Preset name (see `planet presets`).
        preset: String,
        /// Write to a file instead of stdout.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Generate a planet and save it as a Zarr v3 world directory.
    Generate {
        /// Planet config file.
        #[arg(long, conflicts_with = "preset")]
        config: Option<PathBuf>,
        /// Built-in preset instead of a config file.
        #[arg(long)]
        preset: Option<String>,
        /// Output world directory.
        #[arg(long)]
        out: PathBuf,
        /// Override the grid level.
        #[arg(long)]
        level: Option<u32>,
        /// Override the seed.
        #[arg(long)]
        seed: Option<u64>,
        /// Replace an existing world at --out.
        #[arg(long)]
        overwrite: bool,
        /// Reuse unchanged stages from the existing world at --out (implies --overwrite).
        #[arg(long)]
        reuse: bool,
    },
    /// Summarize a saved world: planet, grid, stages, fields.
    Info { world: PathBuf },
    /// Render a field to PNG (plus a .json legend next to it).
    Export {
        world: PathBuf,
        /// Field to render.
        #[arg(long)]
        field: String,
        /// For a mineral composition field: render this element's mass fraction instead.
        #[arg(long)]
        element: Option<String>,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, value_enum, default_value_t = Proj::Map)]
        projection: Proj,
        /// Globe centre latitude (degrees).
        #[arg(long, default_value_t = 20.0, allow_negative_numbers = true)]
        lat: f64,
        /// Globe centre longitude (degrees).
        #[arg(long, default_value_t = 0.0, allow_negative_numbers = true)]
        lon: f64,
        /// Image width in pixels (map height is width/2; globe is square).
        #[arg(long, default_value_t = 2048)]
        width: usize,
        #[arg(long, default_value = "viridis")]
        colormap: String,
        #[arg(long, value_enum, default_value_t = Samp::Linear)]
        sampling: Samp,
        /// Fixed value range "min,max" instead of the field's own range.
        #[arg(long, allow_hyphen_values = true)]
        range: Option<String>,
        /// Write a 16-bit grayscale map (scalar fields, map projection only).
        #[arg(long)]
        gray16: bool,
        /// Disable globe shading.
        #[arg(long)]
        no_shade: bool,
        /// Multiply by shaded relief computed from this elevation field (e.g. `elevation`).
        #[arg(long)]
        relief: Option<String>,
        /// Sun azimuth for --relief, degrees clockwise from north.
        #[arg(long, default_value_t = 270.0)]
        sun_azimuth: f64,
        /// Sun altitude for --relief, degrees above the horizon.
        #[arg(long, default_value_t = 20.0)]
        sun_altitude: f64,
        /// Vertical exaggeration for --relief.
        #[arg(long, default_value_t = 1.0)]
        exaggeration: f64,
    },
    /// Measure a saved world: terrain metrics, world-only checks and invariants.
    /// Exits non-zero if an invariant fails.
    Validate {
        world: PathBuf,
        /// Compare with a stored reference on the world's grid level (`earth`).
        #[arg(long)]
        reference: Option<String>,
        /// Also write the full report as JSON.
        #[arg(long)]
        json: Option<PathBuf>,
    },
    /// Show geometry statistics of a grid level.
    GridStats {
        #[arg(long)]
        level: u32,
        /// Planet radius for reporting physical sizes (default: Earth's mean radius).
        #[arg(long, default_value_t = 6.371e6)]
        radius_m: f64,
    },
    /// Inspect the material database.
    Materials {
        #[command(subcommand)]
        action: MaterialsAction,
    },
    /// List registered process types.
    Processes,
    /// Generate a planet with different thread counts and check outputs are bit-identical.
    VerifyDeterminism {
        #[arg(long, conflicts_with = "preset")]
        config: Option<PathBuf>,
        #[arg(long)]
        preset: Option<String>,
        #[arg(long)]
        level: Option<u32>,
        /// Thread counts to compare.
        #[arg(long, value_delimiter = ',', default_values_t = vec![1usize, 2, 8])]
        threads: Vec<usize>,
    },
}

#[derive(Subcommand)]
enum MaterialsAction {
    /// List elements, minerals and materials.
    List {
        /// Overlay directories to load on top of the built-in database.
        #[arg(long)]
        overlay: Vec<PathBuf>,
    },
    /// Show one mineral or material with derived chemistry.
    Show {
        id: String,
        #[arg(long)]
        overlay: Vec<PathBuf>,
    },
    /// Validate overlay directories against the built-in database.
    Validate { dirs: Vec<PathBuf> },
}

#[derive(Clone, Copy, ValueEnum)]
enum Proj {
    Map,
    Globe,
}

#[derive(Clone, Copy, ValueEnum)]
enum Samp {
    Linear,
    Nearest,
}

fn main() {
    if let Err(e) = run(Cli::parse()) {
        eprintln!("error: {e:#}");
        std::process::exit(1);
    }
}

fn load_config(
    config: &Option<PathBuf>,
    preset: &Option<String>,
    level: Option<u32>,
    seed: Option<u64>,
) -> Result<PlanetConfig> {
    let mut cfg = match (config, preset) {
        (Some(p), None) => PlanetConfig::load(p)?,
        (None, Some(name)) => PlanetConfig::preset(name)?,
        _ => bail!("give --config <file> or --preset <name>"),
    };
    if let Some(l) = level {
        cfg.grid.level = Some(l);
        cfg.grid.target_spacing_m = None;
    }
    if let Some(s) = seed {
        cfg.seed = s;
    }
    cfg.validate()?;
    Ok(cfg)
}

fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Command::Presets => {
            for name in PlanetConfig::preset_names() {
                let c = PlanetConfig::preset(name)?;
                println!(
                    "{name:<14} {:<20} R = {:>8.1} km, g = {:>5.2} m/s², grid level {}",
                    c.name,
                    c.body.radius_m / 1000.0,
                    c.surface_gravity_m_s2(),
                    c.grid_level()
                );
            }
        }
        Command::Config { preset, out } => {
            let mut c = PlanetConfig::preset(&preset)?;
            // Write the pipeline out in full, with any stage_params merged in
            // and every parameter at its effective value (defaults included),
            // so the file shows everything that can be changed.
            c.stages = c.resolved_stages()?;
            c.stage_params.clear();
            let reg = ProcessRegistry::with_builtin();
            for stage in &mut c.stages {
                let json = serde_json::to_value(&stage.params)?;
                let full = reg
                    .create(&stage.process, json)
                    .with_context(|| format!("stage '{}'", stage.id))?
                    .params_json();
                stage.params = match toml::Value::try_from(full)? {
                    toml::Value::Table(t) => t,
                    other => bail!("stage '{}': parameters are not a table: {other}", stage.id),
                };
            }
            let text = c.to_toml();
            match out {
                Some(p) => export::write_text(&p, &text)
                    .with_context(|| format!("writing {}", p.display()))?,
                None => print!("{text}"),
            }
        }
        Command::Generate {
            config,
            preset,
            out,
            level,
            seed,
            overwrite,
            reuse,
        } => {
            let cfg = load_config(&config, &preset, level, seed)?;
            let level = cfg.grid_level();
            println!(
                "generating '{}': grid level {level} ({} cells, ~{:.1} km spacing)",
                cfg.name,
                geodesic::cell_count_for_level(level),
                (4.0 * std::f64::consts::PI / geodesic::cell_count_for_level(level) as f64).sqrt()
                    * cfg.body.radius_m
                    / 1000.0
            );
            let t = Instant::now();
            let log = |s: &str| println!("  {s}");
            let reuse_from = (reuse && out.exists()).then(|| out.clone());
            let world = World::generate(
                cfg,
                GenerateOptions {
                    reuse_from,
                    log: Some(&log),
                    ..Default::default()
                },
            )?;
            let gen_s = t.elapsed().as_secs_f64();
            let t = Instant::now();
            world.save(&out, overwrite || reuse)?;
            println!(
                "generated in {gen_s:.2} s, saved to {} in {:.2} s",
                out.display(),
                t.elapsed().as_secs_f64()
            );
        }
        Command::Info { world } => info(&world)?,
        Command::Export {
            world,
            field,
            element,
            out,
            projection,
            lat,
            lon,
            width,
            colormap,
            sampling,
            range,
            gray16,
            no_shade,
            relief,
            sun_azimuth,
            sun_altitude,
            exaggeration,
        } => {
            let w = World::open(&world)?;
            let src = w.field(&field).ok_or_else(|| {
                anyhow!("no field '{field}' (have: {})", w.field_names().join(", "))
            })?;
            let field: Field = match &element {
                Some(sym) => {
                    let comp = src
                        .as_composition()
                        .ok_or_else(|| anyhow!("--element needs a composition field"))?;
                    let values = w.materials.element_fraction_field(comp, sym)?;
                    Field::new(
                        FieldSpec::scalar(
                            format!("{}:{sym}", src.spec.name),
                            Unit::mass_fraction(),
                            format!("{sym} mass fraction"),
                        ),
                        FieldData::Scalar(values),
                    )
                }
                None => src.clone(),
            };
            let range = range.map(|r| parse_range(&r)).transpose()?;
            let sampling = match sampling {
                Samp::Linear => Sampling::Linear,
                Samp::Nearest => Sampling::Nearest,
            };
            let sidecar = out.with_extension("json");
            if gray16 && relief.is_some() {
                bail!(
                    "--relief cannot be combined with --gray16 (16-bit output is for values, not pictures)"
                );
            }
            if gray16 {
                let values = field
                    .as_scalar()
                    .ok_or_else(|| anyhow!("--gray16 needs a scalar field (or --element)"))?;
                if matches!(projection, Proj::Globe) {
                    bail!("--gray16 is only available for the map projection");
                }
                let r = export::write_png_gray16(
                    &out,
                    &*w.grid,
                    values,
                    width,
                    width / 2,
                    sampling,
                    range,
                )?;
                let meta = serde_json::json!({
                    "field": field.spec.name, "unit": field.spec.unit.symbol, "projection": "equirectangular",
                    "encoding": "16-bit gray: value = min + (pixel / 65535) * (max - min)",
                    "min": r.min, "max": r.max,
                });
                export::write_text(&sidecar, &serde_json::to_string_pretty(&meta)?)?;
            } else {
                let cmap = Colormap::parse(&colormap).ok_or_else(|| {
                    anyhow!("unknown colormap '{colormap}' (viridis, terrain, gray)")
                })?;
                let (proj, h) = match projection {
                    Proj::Map => (Projection::Equirectangular, width / 2),
                    Proj::Globe => (
                        Projection::Orthographic {
                            center_lat_deg: lat,
                            center_lon_deg: lon,
                        },
                        width,
                    ),
                };
                let opts = RenderOptions {
                    projection: proj,
                    width,
                    height: h,
                    sampling,
                    colormap: cmap,
                    range,
                    shade: !no_shade,
                };
                let (mut img, legend) =
                    export::render_field(&*w.grid, &field, &opts).map_err(|e| anyhow!(e))?;
                let mut meta = serde_json::to_value(&legend)?;
                if let Some(name) = &relief {
                    let elev = w
                        .field(name)
                        .and_then(|f| f.as_scalar())
                        .ok_or_else(|| anyhow!("--relief needs a scalar field, no '{name}'"))?;
                    let sun = export::Sun {
                        azimuth_deg: sun_azimuth,
                        altitude_deg: sun_altitude,
                        exaggeration,
                    };
                    let shade = export::hillshade(&*w.grid, elev, w.radius_m(), sun);
                    export::apply_relief(&*w.grid, &mut img, proj, &shade);
                    meta["relief"] = serde_json::json!({ "field": name, "sun": sun });
                }
                export::write_png_rgba(&out, &img)?;
                export::write_text(&sidecar, &serde_json::to_string_pretty(&meta)?)?;
            }
            println!("wrote {} and {}", out.display(), sidecar.display());
        }
        Command::Validate {
            world,
            reference,
            json,
        } => {
            if !validate_cmd(&world, reference.as_deref(), json.as_deref())? {
                std::process::exit(2);
            }
        }
        Command::GridStats { level, radius_m } => {
            let t = Instant::now();
            let g = GeodesicGrid::new(level)?;
            println!(
                "geodesic grid level {level} (built in {:.2} s)",
                t.elapsed().as_secs_f64()
            );
            println!("{}", g.stats().describe(radius_m));
        }
        Command::Materials { action } => materials(action)?,
        Command::Processes => {
            for (name, desc) in ProcessRegistry::with_builtin().list() {
                println!("{name:<22} {desc}");
            }
        }
        Command::VerifyDeterminism {
            config,
            preset,
            level,
            threads,
        } => {
            let cfg = load_config(&config, &preset, level, None)?;
            let mut reference: Option<(usize, Vec<(String, String)>)> = None;
            let mut ok = true;
            for &n in &threads {
                let pool = rayon::ThreadPoolBuilder::new().num_threads(n).build()?;
                let world =
                    pool.install(|| World::generate(cfg.clone(), GenerateOptions::default()))?;
                let sums = world.checksums();
                match &reference {
                    None => {
                        println!("{n:>3} threads: reference");
                        reference = Some((n, sums));
                    }
                    Some((rn, rs)) => {
                        let same = *rs == sums;
                        ok &= same;
                        println!(
                            "{n:>3} threads: {}",
                            if same {
                                format!("identical to {rn} threads")
                            } else {
                                "DIFFERENT".into()
                            }
                        );
                    }
                }
            }
            if let Some((_, sums)) = &reference {
                for (name, sum) in sums {
                    println!("  {name:<24} {}", &sum[..16]);
                }
            }
            if !ok {
                bail!("outputs differ between thread counts");
            }
        }
    }
    Ok(())
}

fn parse_range(s: &str) -> Result<Range> {
    let (a, b) = s
        .split_once(',')
        .ok_or_else(|| anyhow!("range must be 'min,max'"))?;
    let (min, max): (f64, f64) = (a.trim().parse()?, b.trim().parse()?);
    if !(min.is_finite() && max.is_finite() && min < max) {
        bail!("range needs finite min < max");
    }
    Ok(Range { min, max })
}

fn info(path: &Path) -> Result<()> {
    let w = World::open(path)?;
    let c = &w.config;
    println!("world: {}", path.display());
    println!("planet: {} (seed {})", c.name, c.seed);
    println!(
        "  radius {:.1} km, mass {:.4e} kg, g = {:.3} m/s², bulk density {:.0} kg/m³",
        c.body.radius_m / 1000.0,
        c.body.mass_kg,
        c.surface_gravity_m_s2(),
        c.bulk_density_kg_m3()
    );
    println!(
        "  day {:.1} h, tilt {:.2}°, year {:.1} d, e = {:.4}, flux {:.1} W/m²",
        c.body.rotation_period_s / 3600.0,
        c.body.axial_tilt_deg,
        c.orbit.orbital_period_s / 86400.0,
        c.orbit.eccentricity,
        c.star.stellar_flux_w_m2
    );
    let d = w.grid.descriptor();
    println!(
        "grid: {} level {} (algorithm v{})",
        d.kind, d.level, d.algorithm_version
    );
    for line in w.grid.stats().describe(c.body.radius_m).lines() {
        println!("  {line}");
    }
    println!(
        "materials: {} elements, {} minerals, {} materials",
        w.materials.elements().len(),
        w.materials.minerals().len(),
        w.materials.materials().len()
    );
    println!("stages:");
    for s in &w.stages {
        println!(
            "  {:<16} {:<22} v{} {} {:.3} s",
            s.id,
            s.process_type,
            s.process_version,
            if s.cache_hit { "cached" } else { "ran" },
            s.duration_s
        );
        for r in &s.conservation {
            println!(
                "      conservation: relative error {:.2e} ({})",
                r.relative_error,
                if r.passed { "ok" } else { "FAILED" }
            );
        }
    }
    println!("fields:");
    for (name, rec) in &w.fields {
        let f = &rec.field;
        let summary = match &f.data {
            FieldData::Scalar(v) => {
                let r = export::value_range(v);
                let mean = scalar_integral(&*w.grid, 1.0, v) / (4.0 * std::f64::consts::PI);
                format!("min {:.4} max {:.4} area-mean {:.4}", r.min, r.max, mean)
            }
            FieldData::Vector(v) => format!("{} vectors", v.len()),
            FieldData::Categorical(cat) => {
                let mut counts = vec![0usize; cat.labels.len()];
                for &x in &cat.values {
                    counts[x as usize] += 1;
                }
                cat.labels
                    .iter()
                    .zip(&counts)
                    .map(|(l, n)| {
                        format!("{l} {:.1}%", 100.0 * *n as f64 / cat.values.len() as f64)
                    })
                    .collect::<Vec<_>>()
                    .join(", ")
            }
            FieldData::Composition(comp) => {
                format!("{} slots, {} components", comp.slots, comp.legend.len())
            }
            FieldData::Global(g) => g.summary(&f.spec.unit),
            FieldData::Layered(l) => {
                let cells = l.cell_count().max(1);
                format!(
                    "{} layers ({:.1} per cell), {} members, origins: {}",
                    l.layer_count(),
                    l.layer_count() as f64 / cells as f64,
                    l.members.len(),
                    l.origins.join(", ")
                )
            }
        };
        println!(
            "  {name:<20} {:<12} [{}] {summary}",
            format!("{:?}", f.spec.kind).to_lowercase(),
            f.spec.unit
        );
    }
    Ok(())
}

fn materials(action: MaterialsAction) -> Result<()> {
    let open = |overlay: &[PathBuf]| -> Result<MaterialDatabase> {
        let dirs: Vec<&Path> = overlay.iter().map(|p| p.as_path()).collect();
        Ok(MaterialDatabase::builtin_with_overlays(&dirs)?)
    };
    match action {
        MaterialsAction::List { overlay } => {
            let db = open(&overlay)?;
            println!(
                "elements ({}): {}",
                db.elements().len(),
                db.elements()
                    .iter()
                    .map(|e| e.symbol.as_str())
                    .collect::<Vec<_>>()
                    .join(" ")
            );
            println!("minerals ({}):", db.minerals().len());
            for m in db.minerals() {
                println!(
                    "  {:<20} {:<22} {:>7.0} kg/m³  {:?}",
                    m.def.id, m.def.formula, m.def.density_kg_m3, m.def.class
                );
            }
            println!("materials ({}):", db.materials().len());
            for m in db.materials() {
                println!(
                    "  {:<20} {:<18?} bulk {:>6.0} kg/m³  porosity {:.2}",
                    m.def.id, m.def.class, m.bulk_density_kg_m3, m.def.porosity
                );
            }
            println!("content hash: {}", db.content_hash());
        }
        MaterialsAction::Show { id, overlay } => {
            let db = open(&overlay)?;
            if let Some(m) = db.mineral(&id) {
                println!(
                    "{} ({}) — mineral, {:?}",
                    m.def.name, m.def.formula, m.def.class
                );
                println!(
                    "  molar mass {:.3} g/mol, density {:.0} kg/m³",
                    m.molar_mass_kg_per_mol * 1000.0,
                    m.def.density_kg_m3
                );
                if let Some([lo, hi]) = m.def.mohs_hardness {
                    println!("  Mohs hardness {lo}–{hi}");
                }
                print_fractions("  element mass fractions:", &m.element_mass_fractions);
                if let Some(n) = &m.def.notes {
                    println!("  notes: {n}");
                }
            } else if let Some(m) = db.material(&id) {
                println!("{} — material, {:?}", m.def.name, m.def.class);
                println!(
                    "  grain density {:.0} kg/m³, porosity {:.2}, bulk density {:.0} kg/m³",
                    m.grain_density_kg_m3, m.def.porosity, m.bulk_density_kg_m3
                );
                print_fractions("  mineral mass fractions:", &m.def.minerals);
                print_fractions("  element mass fractions:", &m.element_mass_fractions);
                if let Some(n) = &m.def.notes {
                    println!("  notes: {n}");
                }
            } else {
                bail!("no mineral or material '{id}'");
            }
        }
        MaterialsAction::Validate { dirs } => {
            let db = open(&dirs)?;
            println!(
                "valid: {} elements, {} minerals, {} materials",
                db.elements().len(),
                db.minerals().len(),
                db.materials().len()
            );
        }
    }
    Ok(())
}

fn print_fractions(title: &str, map: &std::collections::BTreeMap<String, f64>) {
    println!("{title}");
    let mut v: Vec<_> = map.iter().collect();
    v.sort_by(|a, b| b.1.partial_cmp(a.1).unwrap().then(a.0.cmp(b.0)));
    for (k, f) in v {
        println!("    {k:<14} {:>7.3}%", f * 100.0);
    }
}

/// Print the validation report; false if an invariant failed.
fn validate_cmd(world: &Path, reference: Option<&str>, json: Option<&Path>) -> Result<bool> {
    let w = World::open(world)?;
    let level = w.grid.descriptor().level;
    let reference = reference.map(|r| Reference::lookup(r, level)).transpose()?;
    let report = validate::validate_world(&w, reference.as_ref())?;
    if let Some(p) = json {
        std::fs::write(p, serde_json::to_string_pretty(&report)?)
            .with_context(|| format!("writing {}", p.display()))?;
    }
    let wi = &report.world;
    println!(
        "{} (seed {}): grid level {}, {} cells, R = {:.1} km",
        wi.name,
        wi.seed,
        wi.grid_level,
        wi.cells,
        wi.radius_m / 1e3
    );
    println!("land: {}", report.land_definition);
    if let Some(r) = &report.reference {
        println!(
            "reference: {} on level {} ({})",
            r.name, r.level, r.source.dataset
        );
    }
    println!();
    let refvals: std::collections::BTreeMap<String, f64> = report
        .reference
        .as_ref()
        .map(|r| r.metrics.scalars().into_iter().collect())
        .unwrap_or_default();
    let has_ref = report.reference.is_some();
    if has_ref {
        println!(
            "{:<44} {:>12} {:>12} {:>8}",
            "metric", "world", "reference", "ratio"
        );
    } else {
        println!("{:<44} {:>12}", "metric", "world");
    }
    for (name, v) in report.terrain.scalars() {
        if !has_ref {
            println!("{name:<44} {:>12}", fmt_num(v));
            continue;
        }
        match refvals.get(&name) {
            Some(&r) => {
                let ratio = if r != 0.0 && v * r > 0.0 {
                    format!("{:.2}", v / r)
                } else {
                    String::new()
                };
                println!(
                    "{name:<44} {:>12} {:>12} {ratio:>8}",
                    fmt_num(v),
                    fmt_num(r)
                );
            }
            None => println!("{name:<44} {:>12} {:>12}", fmt_num(v), "-"),
        }
    }
    println!("\nhypsometry (share of area per 500 m bin, bins above 0.2%):");
    let rh = report
        .reference
        .as_ref()
        .map(|r| &r.metrics.hypsometry_500m);
    for (i, &x) in report.terrain.hypsometry_500m.iter().enumerate() {
        let rv = rh.map(|h| h[i]).unwrap_or(0.0);
        if x > 0.002 || rv > 0.002 {
            let lo = validate::HYPSOMETRY_START_M + validate::HYPSOMETRY_WIDTH_M * i as f64;
            match rh {
                Some(_) => println!("  {lo:>7.0} m  {:>7.4}  {rv:>7.4}", x),
                None => println!("  {lo:>7.0} m  {x:>7.4}"),
            }
        }
    }
    if let Some(a) = &report.ocean_crust_age {
        println!("\nocean crust age ({}):", a.selection);
        println!(
            "  mean {:.1} Myr; older than 200 Myr: {:.3}",
            a.mean_myr, a.fraction_older_than_200_myr
        );
        let h: Vec<String> = a.hist_20_myr.iter().map(|x| format!("{x:.3}")).collect();
        println!("  share per 20 Myr bin (0-200): {}", h.join(" "));
    }
    match &report.drainage {
        Some(d) => println!(
            "\nriver profiles: theta = {:.3}, ks = {:.3e} m^(2 theta), r2 = {:.2}, {} cells (drainage area {:.2e} to {:.2e} m2; {} without a downhill neighbour left out)",
            d.theta,
            d.steepness_ks,
            d.r2,
            d.cells_used,
            d.area_min_m2,
            d.area_max_m2,
            d.cells_without_descent
        ),
        None => {
            println!("\nriver profiles: not measured (no drainage network above the threshold)")
        }
    }
    if let Some(b) = &report.landscape_budget {
        if b.active {
            let f = |x: Option<f64>| x.map_or("-".into(), |v| format!("{v:.4e}"));
            println!(
                "landscape budget: eroded {} m3, land {} m3, lakes {} m3, sea {} m3, relative mismatch {}",
                f(b.rock_eroded_m3),
                f(b.net_land_deposit_m3),
                f(b.net_lake_deposit_m3),
                f(b.sediment_to_sea_m3),
                f(b.relative_mismatch)
            );
            println!(
                "  from fields: eroded {} m3, sediment {} m3, relative mismatch {}",
                f(b.field_eroded_m3),
                f(b.field_sediment_m3),
                f(b.field_relative_mismatch)
            );
        } else {
            println!(
                "landscape budget: inactive ({})",
                b.reason.as_deref().unwrap_or("no reason given")
            );
        }
    }
    if let Some(c) = &report.crust_budget {
        println!(
            "crust budget: rock crust {} of the silicate reservoir; elements in deficit: {}",
            c.rock_crust_fraction_of_silicate
                .map_or("-".into(), |v| format!("{v:.4}")),
            if c.deficit_elements.is_empty() {
                "none".into()
            } else {
                c.deficit_elements.join(", ")
            }
        );
    }
    println!("\ninvariants:");
    for i in &report.invariants {
        println!(
            "  {} {}: {}",
            if i.passed { "pass" } else { "FAIL" },
            i.name,
            i.detail
        );
    }
    let ok = report.passed();
    println!(
        "\n{}",
        if ok {
            "all invariants passed"
        } else {
            "INVARIANT FAILURE"
        }
    );
    Ok(ok)
}

fn fmt_num(v: f64) -> String {
    if v != 0.0 && v.abs() < 0.01 {
        format!("{v:.3e}")
    } else if v.abs() >= 1000.0 {
        format!("{v:.0}")
    } else {
        format!("{v:.4}")
    }
}

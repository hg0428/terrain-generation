//! The material database: elements → minerals → materials.
//!
//! Minerals are the primary tracked quantity in composition fields. Element
//! budgets are derived from minerals exactly through stoichiometry, and
//! materials (rocks, sediments, ices) are named mineral mixtures with texture.
//! See `docs/approach.md` §6.
//!
//! The database is **data, not code**: it is loaded from versioned TOML files.
//! A copy of the default files is embedded in the library so it works with no
//! files on disk; users can add overlay directories with more entries.

pub mod formula;
pub mod melt;

use crate::field::CompositionField;
use formula::{Stoichiometry, parse_formula};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

/// Version of the TOML schema this code reads.
pub const SCHEMA_VERSION: u32 = 1;

const BUILTIN_ELEMENTS: &str = include_str!("../../data/materials/elements.toml");
const BUILTIN_MINERALS: &str = include_str!("../../data/materials/minerals.toml");
const BUILTIN_MATERIALS: &str = include_str!("../../data/materials/materials.toml");

/// Molar mass constant used to convert relative atomic mass to kg/mol.
/// (The exact SI value is 0.99999999965e-3 kg/mol; the difference is far below
/// the uncertainty of the atomic weights themselves.)
pub const MOLAR_MASS_CONSTANT_KG_PER_MOL: f64 = 1.0e-3;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Element {
    pub symbol: String,
    pub name: String,
    pub atomic_number: u32,
    /// Relative atomic mass (dimensionless).
    pub standard_atomic_weight: f64,
    /// Overlay entries must set this to replace an existing entry with the same key.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub replace: bool,
}

impl Element {
    pub fn molar_mass_kg_per_mol(&self) -> f64 {
        self.standard_atomic_weight * MOLAR_MASS_CONSTANT_KG_PER_MOL
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MineralClass {
    NativeElement,
    Sulfide,
    Oxide,
    Hydroxide,
    Halide,
    Carbonate,
    Sulfate,
    Phosphate,
    Silicate,
    Ice,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MineralDef {
    pub id: String,
    pub name: String,
    pub formula: String,
    pub class: MineralClass,
    pub density_kg_m3: f64,
    #[serde(default)]
    pub mohs_hardness: Option<[f64; 2]>,
    #[serde(default)]
    pub notes: Option<String>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub replace: bool,
}

/// A mineral with derived chemistry.
#[derive(Debug, Clone, Serialize)]
pub struct Mineral {
    #[serde(flatten)]
    pub def: MineralDef,
    /// Atoms per formula unit.
    pub stoichiometry: Stoichiometry,
    /// Molar mass of one formula unit (kg/mol).
    pub molar_mass_kg_per_mol: f64,
    /// Element mass fractions (sum to 1), in symbol order.
    pub element_mass_fractions: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MaterialClass {
    IgneousPlutonic,
    IgneousVolcanic,
    Sedimentary,
    Metamorphic,
    Unconsolidated,
    Ice,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MaterialDef {
    pub id: String,
    pub name: String,
    pub class: MaterialClass,
    pub porosity: f64,
    /// Mineral id → mass fraction.
    pub minerals: BTreeMap<String, f64>,
    #[serde(default)]
    pub notes: Option<String>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub replace: bool,
}

/// A material with derived bulk properties.
#[derive(Debug, Clone, Serialize)]
pub struct Material {
    #[serde(flatten)]
    pub def: MaterialDef,
    /// Mineral-grain (zero-porosity) density from the mass-weighted harmonic mean.
    pub grain_density_kg_m3: f64,
    /// Bulk dry density: grain density × (1 − porosity).
    pub bulk_density_kg_m3: f64,
    /// Element mass fractions of the mineral mixture.
    pub element_mass_fractions: BTreeMap<String, f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ElementsFile {
    schema_version: u32,
    #[serde(default)]
    element: Vec<Element>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MineralsFile {
    schema_version: u32,
    #[serde(default)]
    mineral: Vec<MineralDef>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MaterialsFile {
    schema_version: u32,
    #[serde(default)]
    material: Vec<MaterialDef>,
}

#[derive(Debug, thiserror::Error)]
pub enum MaterialError {
    #[error("{source_name}: {message}")]
    Parse {
        source_name: String,
        message: String,
    },
    #[error("{source_name}: schema_version {found} is not supported (expected {SCHEMA_VERSION})")]
    Schema { source_name: String, found: u32 },
    #[error("{0}")]
    Invalid(String),
    #[error("i/o error reading {path}: {source}")]
    Io {
        path: String,
        source: std::io::Error,
    },
}

/// Raw definitions before validation and derivation.
#[derive(Debug, Clone, Default)]
struct Definitions {
    elements: Vec<Element>,
    minerals: Vec<MineralDef>,
    materials: Vec<MaterialDef>,
}

/// The validated material database.
#[derive(Debug, Clone)]
pub struct MaterialDatabase {
    elements: Vec<Element>,
    minerals: Vec<Mineral>,
    materials: Vec<Material>,
    element_index: HashMap<String, usize>,
    mineral_index: HashMap<String, usize>,
    material_index: HashMap<String, usize>,
    /// BLAKE3 over the canonical serialized content; changes when any entry changes.
    content_hash: String,
}

impl MaterialDatabase {
    /// The default database embedded in the library.
    pub fn builtin() -> Self {
        Self::from_sources(&[(
            "builtin",
            BUILTIN_ELEMENTS,
            BUILTIN_MINERALS,
            BUILTIN_MATERIALS,
        )])
        .expect("the embedded material database must be valid (covered by tests)")
    }

    /// The default database plus overlay directories (applied in order). Each
    /// directory may contain any of `elements.toml`, `minerals.toml`,
    /// `materials.toml`. New ids are added; an existing id may only be redefined
    /// by an entry with `replace = true`.
    pub fn builtin_with_overlays(dirs: &[&Path]) -> Result<Self, MaterialError> {
        let mut texts: Vec<(String, String, String, String)> = Vec::new();
        for dir in dirs {
            let read = |name: &str| -> Result<String, MaterialError> {
                let p = dir.join(name);
                if p.exists() {
                    std::fs::read_to_string(&p).map_err(|e| MaterialError::Io {
                        path: p.display().to_string(),
                        source: e,
                    })
                } else {
                    Ok(format!("schema_version = {SCHEMA_VERSION}\n"))
                }
            };
            texts.push((
                dir.display().to_string(),
                read("elements.toml")?,
                read("minerals.toml")?,
                read("materials.toml")?,
            ));
        }
        let mut sources: Vec<(&str, &str, &str, &str)> = vec![(
            "builtin",
            BUILTIN_ELEMENTS,
            BUILTIN_MINERALS,
            BUILTIN_MATERIALS,
        )];
        for t in &texts {
            sources.push((&t.0, &t.1, &t.2, &t.3));
        }
        Self::from_sources(&sources)
    }

    /// Build from in-memory TOML sources: `(name, elements, minerals, materials)`.
    /// The first source is the base; later ones are overlays.
    pub fn from_sources(sources: &[(&str, &str, &str, &str)]) -> Result<Self, MaterialError> {
        let mut defs = Definitions::default();
        for &(name, el, mi, ma) in sources {
            let ef: ElementsFile = parse_toml(&format!("{name}/elements.toml"), el)?;
            let mf: MineralsFile = parse_toml(&format!("{name}/minerals.toml"), mi)?;
            let af: MaterialsFile = parse_toml(&format!("{name}/materials.toml"), ma)?;
            for (file, v) in [
                ("elements", ef.schema_version),
                ("minerals", mf.schema_version),
                ("materials", af.schema_version),
            ] {
                if v != SCHEMA_VERSION {
                    return Err(MaterialError::Schema {
                        source_name: format!("{name}/{file}.toml"),
                        found: v,
                    });
                }
            }
            overlay(
                &mut defs.elements,
                ef.element,
                |e| e.symbol.clone(),
                |e| e.replace,
                name,
                "element",
            )?;
            overlay(
                &mut defs.minerals,
                mf.mineral,
                |m| m.id.clone(),
                |m| m.replace,
                name,
                "mineral",
            )?;
            overlay(
                &mut defs.materials,
                af.material,
                |m| m.id.clone(),
                |m| m.replace,
                name,
                "material",
            )?;
        }
        // `replace` only matters while merging; the merged database has no overlays.
        defs.elements.iter_mut().for_each(|e| e.replace = false);
        defs.minerals.iter_mut().for_each(|m| m.replace = false);
        defs.materials.iter_mut().for_each(|m| m.replace = false);
        Self::build(defs)
    }

    fn build(defs: Definitions) -> Result<Self, MaterialError> {
        let invalid = |m: String| Err(MaterialError::Invalid(m));

        // Elements.
        let mut element_index = HashMap::new();
        let mut numbers = HashMap::new();
        for (i, e) in defs.elements.iter().enumerate() {
            if !is_valid_symbol(&e.symbol) {
                return invalid(format!(
                    "element symbol '{}' is not a valid chemical symbol",
                    e.symbol
                ));
            }
            if !(e.standard_atomic_weight > 0.0 && e.standard_atomic_weight.is_finite()) {
                return invalid(format!("element {} has invalid atomic weight", e.symbol));
            }
            if let Some(other) = numbers.insert(e.atomic_number, e.symbol.clone()) {
                return invalid(format!(
                    "atomic number {} used by both {} and {}",
                    e.atomic_number, other, e.symbol
                ));
            }
            element_index.insert(e.symbol.clone(), i);
        }

        // Minerals.
        let mut mineral_index = HashMap::new();
        let mut minerals = Vec::with_capacity(defs.minerals.len());
        for (i, d) in defs.minerals.into_iter().enumerate() {
            if !is_valid_id(&d.id) {
                return invalid(format!("mineral id '{}' must be snake_case ASCII", d.id));
            }
            let stoich = parse_formula(&d.formula)
                .map_err(|e| MaterialError::Invalid(format!("mineral {}: {e}", d.id)))?;
            let mut molar = 0.0;
            for (sym, n) in &stoich {
                let Some(&ei) = element_index.get(sym) else {
                    return invalid(format!("mineral {} uses unknown element '{}'", d.id, sym));
                };
                molar += n * defs.elements[ei].molar_mass_kg_per_mol();
            }
            let fractions = stoich
                .iter()
                .map(|(sym, n)| {
                    (
                        sym.clone(),
                        n * defs.elements[element_index[sym]].molar_mass_kg_per_mol() / molar,
                    )
                })
                .collect();
            if !(d.density_kg_m3 > 0.0 && d.density_kg_m3.is_finite()) {
                return invalid(format!("mineral {} has invalid density", d.id));
            }
            if let Some([lo, hi]) = d.mohs_hardness {
                if !(1.0..=10.0).contains(&lo) || !(1.0..=10.0).contains(&hi) || lo > hi {
                    return invalid(format!(
                        "mineral {} has invalid Mohs range [{lo}, {hi}]",
                        d.id
                    ));
                }
            }
            mineral_index.insert(d.id.clone(), i);
            minerals.push(Mineral {
                def: d,
                stoichiometry: stoich,
                molar_mass_kg_per_mol: molar,
                element_mass_fractions: fractions,
            });
        }

        // Materials.
        let mut material_index = HashMap::new();
        let mut materials = Vec::with_capacity(defs.materials.len());
        for (i, d) in defs.materials.into_iter().enumerate() {
            if !is_valid_id(&d.id) {
                return invalid(format!("material id '{}' must be snake_case ASCII", d.id));
            }
            if !(0.0..1.0).contains(&d.porosity) {
                return invalid(format!(
                    "material {} porosity {} outside [0, 1)",
                    d.id, d.porosity
                ));
            }
            if d.minerals.is_empty() {
                return invalid(format!("material {} has no minerals", d.id));
            }
            let mut total = 0.0;
            let mut inv_density = 0.0;
            let mut elements: BTreeMap<String, f64> = BTreeMap::new();
            for (mid, &w) in &d.minerals {
                let Some(&mi) = mineral_index.get(mid) else {
                    return invalid(format!(
                        "material {} references unknown mineral '{}'",
                        d.id, mid
                    ));
                };
                if !(w > 0.0 && w <= 1.0) {
                    return invalid(format!(
                        "material {}: fraction of {} must be in (0, 1]",
                        d.id, mid
                    ));
                }
                total += w;
                let m = &minerals[mi];
                inv_density += w / m.def.density_kg_m3;
                for (sym, f) in &m.element_mass_fractions {
                    *elements.entry(sym.clone()).or_insert(0.0) += w * f;
                }
            }
            if (total - 1.0).abs() > 1e-6 {
                return invalid(format!(
                    "material {}: mineral fractions sum to {total}, not 1",
                    d.id
                ));
            }
            let grain = 1.0 / inv_density;
            let bulk = grain * (1.0 - d.porosity);
            material_index.insert(d.id.clone(), i);
            materials.push(Material {
                def: d,
                grain_density_kg_m3: grain,
                bulk_density_kg_m3: bulk,
                element_mass_fractions: elements,
            });
        }

        let mut h = blake3::Hasher::new();
        h.update(b"planet-engine/materials/v1");
        h.update(
            serde_json::to_string(&defs.elements)
                .expect("serializable")
                .as_bytes(),
        );
        h.update(
            serde_json::to_string(&minerals)
                .expect("serializable")
                .as_bytes(),
        );
        h.update(
            serde_json::to_string(&materials)
                .expect("serializable")
                .as_bytes(),
        );

        Ok(Self {
            elements: defs.elements,
            minerals,
            materials,
            element_index,
            mineral_index,
            material_index,
            content_hash: h.finalize().to_hex().to_string(),
        })
    }

    pub fn elements(&self) -> &[Element] {
        &self.elements
    }
    pub fn minerals(&self) -> &[Mineral] {
        &self.minerals
    }
    pub fn materials(&self) -> &[Material] {
        &self.materials
    }
    pub fn element(&self, symbol: &str) -> Option<&Element> {
        self.element_index.get(symbol).map(|&i| &self.elements[i])
    }
    pub fn mineral(&self, id: &str) -> Option<&Mineral> {
        self.mineral_index.get(id).map(|&i| &self.minerals[i])
    }
    pub fn material(&self, id: &str) -> Option<&Material> {
        self.material_index.get(id).map(|&i| &self.materials[i])
    }
    /// Hash of the full database content; part of every pipeline stage hash, so
    /// editing the database invalidates cached results.
    pub fn content_hash(&self) -> &str {
        &self.content_hash
    }

    /// Serialize the (merged) database back to the three TOML files, so a saved
    /// world carries the exact database it was generated with. Loading the result
    /// with [`from_sources`](Self::from_sources) reproduces the same content hash.
    pub fn to_toml_sources(&self) -> (String, String, String) {
        #[derive(Serialize)]
        struct E<'a> {
            schema_version: u32,
            element: &'a [Element],
        }
        #[derive(Serialize)]
        struct Mi<'a> {
            schema_version: u32,
            mineral: Vec<&'a MineralDef>,
        }
        #[derive(Serialize)]
        struct Ma<'a> {
            schema_version: u32,
            material: Vec<&'a MaterialDef>,
        }
        let e = toml::to_string(&E {
            schema_version: SCHEMA_VERSION,
            element: &self.elements,
        })
        .expect("serializable");
        let mi = toml::to_string(&Mi {
            schema_version: SCHEMA_VERSION,
            mineral: self.minerals.iter().map(|m| &m.def).collect(),
        })
        .expect("serializable");
        let ma = toml::to_string(&Ma {
            schema_version: SCHEMA_VERSION,
            material: self.materials.iter().map(|m| &m.def).collect(),
        })
        .expect("serializable");
        (e, mi, ma)
    }

    /// Element mass fractions of one cell of a mineral composition field.
    /// Components not found in the database are reported as an error.
    pub fn cell_element_fractions(
        &self,
        comp: &CompositionField,
        cell: usize,
    ) -> Result<BTreeMap<String, f64>, MaterialError> {
        let mut out = BTreeMap::new();
        for (id, w) in comp.cell(cell) {
            let name = &comp.legend[id as usize];
            let m = self.mineral(name).ok_or_else(|| {
                MaterialError::Invalid(format!(
                    "composition component '{name}' is not a known mineral"
                ))
            })?;
            for (sym, f) in &m.element_mass_fractions {
                *out.entry(sym.clone()).or_insert(0.0) += w * f;
            }
        }
        Ok(out)
    }

    /// Mass fraction of one element in every cell of a mineral composition field.
    pub fn element_fraction_field(
        &self,
        comp: &CompositionField,
        symbol: &str,
    ) -> Result<Vec<f64>, MaterialError> {
        if self.element(symbol).is_none() {
            return Err(MaterialError::Invalid(format!(
                "unknown element '{symbol}'"
            )));
        }
        // Per-legend-entry fraction of the element, computed once.
        let per_component: Vec<f64> = comp
            .legend
            .iter()
            .map(|name| {
                self.mineral(name)
                    .map(|m| m.element_mass_fractions.get(symbol).copied().unwrap_or(0.0))
                    .ok_or_else(|| {
                        MaterialError::Invalid(format!(
                            "composition component '{name}' is not a known mineral"
                        ))
                    })
            })
            .collect::<Result<_, _>>()?;
        Ok((0..comp.cell_count())
            .map(|c| {
                comp.cell(c)
                    .map(|(id, w)| w * per_component[id as usize])
                    .sum()
            })
            .collect())
    }
}

fn parse_toml<T: for<'de> Deserialize<'de>>(
    source_name: &str,
    text: &str,
) -> Result<T, MaterialError> {
    toml::from_str(text).map_err(|e| MaterialError::Parse {
        source_name: source_name.to_string(),
        message: e.to_string(),
    })
}

fn overlay<T>(
    base: &mut Vec<T>,
    new: Vec<T>,
    key: impl Fn(&T) -> String,
    replace: impl Fn(&T) -> bool,
    source: &str,
    what: &str,
) -> Result<(), MaterialError> {
    for item in new {
        let k = key(&item);
        match base.iter().position(|b| key(b) == k) {
            Some(i) if replace(&item) => base[i] = item,
            Some(_) => {
                return Err(MaterialError::Invalid(format!(
                    "{source}: {what} '{k}' is already defined; set `replace = true` to redefine it"
                )));
            }
            None if replace(&item) => {
                return Err(MaterialError::Invalid(format!(
                    "{source}: {what} '{k}' has `replace = true` but nothing to replace"
                )));
            }
            None => base.push(item),
        }
    }
    Ok(())
}

fn is_valid_symbol(s: &str) -> bool {
    let mut c = s.chars();
    matches!(c.next(), Some(f) if f.is_ascii_uppercase())
        && c.all(|x| x.is_ascii_lowercase())
        && s.len() <= 3
}

fn is_valid_id(s: &str) -> bool {
    !s.is_empty()
        && s.chars()
            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
        && s.chars().next().is_some_and(|c| c.is_ascii_lowercase())
}

#[cfg(test)]
mod tests {
    use super::*;

    const EMPTY: &str = "schema_version = 1\n";

    #[test]
    fn builtin_is_valid_and_complete() {
        let db = MaterialDatabase::builtin();
        assert!(db.elements().len() >= 40);
        assert!(db.minerals().len() >= 30);
        assert!(db.materials().len() >= 10);
        for m in db.minerals() {
            let s: f64 = m.element_mass_fractions.values().sum();
            assert!((s - 1.0).abs() < 1e-12, "{}", m.def.id);
        }
        for m in db.materials() {
            let s: f64 = m.element_mass_fractions.values().sum();
            assert!((s - 1.0).abs() < 1e-9, "{}", m.def.id);
            assert!(m.bulk_density_kg_m3 <= m.grain_density_kg_m3);
        }
    }

    #[test]
    fn known_formula_masses() {
        // Reference molar masses (g/mol) computed from the same atomic weights.
        let db = MaterialDatabase::builtin();
        let gmol = |id: &str| db.mineral(id).unwrap().molar_mass_kg_per_mol * 1000.0;
        assert!((gmol("quartz") - 60.083).abs() < 1e-3);
        assert!((gmol("calcite") - 100.086).abs() < 1e-3);
        assert!((gmol("forsterite") - 140.691).abs() < 1e-3);
        assert!((gmol("gypsum") - 172.168).abs() < 1e-2);
        let si = db.mineral("quartz").unwrap().element_mass_fractions["Si"];
        assert!((si - 0.46744).abs() < 1e-4);
    }

    #[test]
    fn granite_is_silica_rich_and_peridotite_magnesian() {
        // Sanity check against well-known bulk chemistry: granite ~70 wt% SiO2
        // (≈ 33 wt% Si); peridotite is Mg-rich (> 20 wt% Mg).
        let db = MaterialDatabase::builtin();
        let si = db.material("granite").unwrap().element_mass_fractions["Si"];
        assert!(si > 0.30 && si < 0.37, "granite Si {si}");
        let mg = db.material("peridotite").unwrap().element_mass_fractions["Mg"];
        assert!(mg > 0.20, "peridotite Mg {mg}");
    }

    #[test]
    fn overlay_adds_and_replaces_with_permission() {
        let extra_minerals = r#"
            schema_version = 1
            [[mineral]]
            id = "bornite"
            name = "Bornite"
            formula = "Cu5FeS4"
            class = "sulfide"
            density_kg_m3 = 5080
        "#;
        let db = MaterialDatabase::from_sources(&[
            (
                "builtin",
                BUILTIN_ELEMENTS,
                BUILTIN_MINERALS,
                BUILTIN_MATERIALS,
            ),
            ("user", EMPTY, extra_minerals, EMPTY),
        ])
        .unwrap();
        assert!(db.mineral("bornite").is_some());
        assert_ne!(
            db.content_hash(),
            MaterialDatabase::builtin().content_hash()
        );

        let redefine = r#"
            schema_version = 1
            [[mineral]]
            id = "quartz"
            name = "Quartz"
            formula = "SiO2"
            class = "silicate"
            density_kg_m3 = 2648
        "#;
        let err = MaterialDatabase::from_sources(&[
            (
                "builtin",
                BUILTIN_ELEMENTS,
                BUILTIN_MINERALS,
                BUILTIN_MATERIALS,
            ),
            ("user", EMPTY, redefine, EMPTY),
        ])
        .unwrap_err();
        assert!(err.to_string().contains("replace = true"));
        let ok = redefine.replace(
            "density_kg_m3 = 2648",
            "density_kg_m3 = 2648\nreplace = true",
        );
        let db = MaterialDatabase::from_sources(&[
            (
                "builtin",
                BUILTIN_ELEMENTS,
                BUILTIN_MINERALS,
                BUILTIN_MATERIALS,
            ),
            ("user", EMPTY, &ok, EMPTY),
        ])
        .unwrap();
        assert_eq!(db.mineral("quartz").unwrap().def.density_kg_m3, 2648.0);
    }

    #[test]
    fn validation_errors_are_specific() {
        let bad_material = r#"
            schema_version = 1
            [[material]]
            id = "mystery"
            name = "Mystery"
            class = "sedimentary"
            porosity = 0.1
            minerals = { quartz = 0.5, unobtainium = 0.5 }
        "#;
        let err = MaterialDatabase::from_sources(&[
            (
                "builtin",
                BUILTIN_ELEMENTS,
                BUILTIN_MINERALS,
                BUILTIN_MATERIALS,
            ),
            ("user", EMPTY, EMPTY, bad_material),
        ])
        .unwrap_err();
        assert!(err.to_string().contains("unobtainium"), "{err}");

        let bad_sum = bad_material.replace("unobtainium = 0.5", "calcite = 0.4");
        let err = MaterialDatabase::from_sources(&[
            (
                "builtin",
                BUILTIN_ELEMENTS,
                BUILTIN_MINERALS,
                BUILTIN_MATERIALS,
            ),
            ("user", EMPTY, EMPTY, &bad_sum),
        ])
        .unwrap_err();
        assert!(err.to_string().contains("sum to"), "{err}");

        let unknown_field = "schema_version = 1\n[[element]]\nsymbol = \"X\"\nname = \"x\"\natomic_number = 200\nstandard_atomic_weight = 1.0\ncolour = \"red\"\n";
        assert!(MaterialDatabase::from_sources(&[("u", unknown_field, EMPTY, EMPTY)]).is_err());

        let wrong_schema = "schema_version = 99\n";
        assert!(matches!(
            MaterialDatabase::from_sources(&[("u", wrong_schema, EMPTY, EMPTY)]),
            Err(MaterialError::Schema { .. })
        ));
    }

    #[test]
    fn toml_roundtrip_preserves_content_hash() {
        let db = MaterialDatabase::builtin();
        let (e, mi, ma) = db.to_toml_sources();
        let back = MaterialDatabase::from_sources(&[("roundtrip", &e, &mi, &ma)]).unwrap();
        assert_eq!(db.content_hash(), back.content_hash());
    }

    #[test]
    fn composition_element_fields() {
        let db = MaterialDatabase::builtin();
        let mut comp = CompositionField::new(2, 4, vec!["quartz".into(), "calcite".into()]);
        comp.set_cell(0, &[(0, 1.0)]).unwrap();
        comp.set_cell(1, &[(0, 0.5), (1, 0.5)]).unwrap();
        let si = db.element_fraction_field(&comp, "Si").unwrap();
        let q = db.mineral("quartz").unwrap().element_mass_fractions["Si"];
        assert!((si[0] - q).abs() < 1e-15);
        assert!((si[1] - 0.5 * q).abs() < 1e-15);
        let all = db.cell_element_fractions(&comp, 1).unwrap();
        assert!((all.values().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(db.element_fraction_field(&comp, "Xx").is_err());
    }
}

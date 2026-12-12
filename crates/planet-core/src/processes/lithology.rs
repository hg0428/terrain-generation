//! `core.crust_lithology`: bedrock at the surface and the bulk composition of
//! the crust, from the tectonic setting and crust type.
//!
//! - **Surface bedrock** comes from a table of material ids keyed by tectonic
//!   setting, or by `setting:crust_type` for a more specific rule (e.g.
//!   `highlands:anorthositic` → average feldspathic highlands). Every setting that occurs
//!   must be covered.
//! - **Crust columns**: each crust type is an ordered stack of layers, top
//!   first, each a material and a share of the crust's thickness (e.g. ocean
//!   crust ≈ 30% lavas and dikes over 70% gabbro). The budget stage counts
//!   the crust's elements from the mass-weighted whole; the surface history
//!   digs into the layers by depth.
//!
//! Sedimentary cover is not produced here: sediments come from erosion and
//! deposition (milestone 3). Metamorphic rocks (gneiss, schist, granulite) are
//! not in the material database yet, for lack of verified modal data: orogens
//! expose granite, and the continental column uses stand-ins (see defaults).
//!
//! The composition field has as many slots as the richest material needs, so
//! nothing is truncated.

use crate::field::{
    CategoricalField, CompositionField, FieldData, FieldKind, FieldSpec, GlobalValue,
};
use crate::math::NeumaierSum;
use crate::process::{FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const TYPE_NAME: &str = "core.crust_lithology";
pub const DESCRIPTION: &str =
    "Surface bedrock and crust column compositions from tectonic setting and crust type";

const INPUTS: [&str; 3] = ["tectonic_setting", "crust_type", "crust_density"];
const OUTPUTS: [&str; 4] = [
    "surface_material",
    "surface_minerals",
    "crust_columns",
    "lithology_info",
];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Surface material by `setting` or `setting:crust_type` (the latter wins).
    #[serde(default = "d_surface")]
    pub surface: BTreeMap<String, String>,
    /// Layers of the crust by crust type, top first.
    #[serde(default = "d_layers")]
    pub layers: BTreeMap<String, Vec<CrustLayer>>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_surface() -> BTreeMap<String, String> {
    [
        ("ocean_basin", "basalt"),
        ("mid_ocean_ridge", "basalt"),
        ("trench", "basalt"),
        ("island_arc", "andesite"),
        ("continental_arc", "andesite"),
        ("orogen", "granite"),
        ("rift", "basalt"),
        ("transform_fault", "basalt"),
        ("passive_margin", "granodiorite"),
        // Earth's upper continental crust is granodioritic on average.
        ("craton", "granodiorite"),
        ("hotspot_volcano", "basalt"),
        ("volcanic_plains", "basalt"),
        ("volcanic_province", "basalt"),
        ("shield_volcano", "basalt"),
        ("highlands", "basalt"),
        // The primary crust: the surface history (if it runs) makes the
        // mixed regolith from it.
        ("highlands:anorthositic", "lunar_upper_crust"),
        ("ice_plains", "water_ice"),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect()
}

/// One layer of a crust column.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CrustLayer {
    pub material: String,
    /// Share of the crust's thickness.
    pub thickness_fraction: f64,
}

fn d_layers() -> BTreeMap<String, Vec<CrustLayer>> {
    let m = |v: &[(&str, f64)]| {
        v.iter()
            .map(|(k, x)| CrustLayer {
                material: k.to_string(),
                thickness_fraction: *x,
            })
            .collect::<Vec<_>>()
    };
    [
        // Ocean crust: seismic layer 2 (lavas and sheeted dikes, 2.11 km)
        // over layer 3 (gabbro, 4.97 km) (White, McKenzie & O'Nions 1992).
        ("oceanic", m(&[("basalt", 0.298), ("gabbro", 0.702)])),
        // Upper, middle and lower crust 12, 11 and 17 km thick (Rudnick &
        // Gao 2003, as quoted by Hacker et al. 2015): granodiorite; andesite
        // standing in for intermediate middle crust; gabbro standing in for
        // mafic granulite.
        (
            "continental",
            m(&[
                ("granodiorite", 0.3),
                ("andesite", 0.275),
                ("gabbro", 0.425),
            ]),
        ),
        ("volcanic", m(&[("basalt", 1.0)])),
        // Upper anorthositic over lower noritic crust, ~25 km each on
        // average (Wieczorek et al. 2006, RiMG 60, sect. 2.9). A published
        // end-member: the crust may instead be zoned with depth.
        (
            "anorthositic",
            m(&[("lunar_upper_crust", 0.5), ("lunar_lower_crust", 0.5)]),
        ),
        ("ice", m(&[("water_ice", 1.0)])),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect()
}

pub struct Lithology {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    for (crust, layers) in &p.layers {
        let s: f64 = layers.iter().map(|l| l.thickness_fraction).sum();
        if layers.is_empty()
            || layers
                .iter()
                .any(|l| !(l.thickness_fraction.is_finite() && l.thickness_fraction > 0.0))
            || (s - 1.0).abs() > 1e-6
        {
            return Err(ProcessError::InvalidParams(format!(
                "{TYPE_NAME}: layers of '{crust}' need thickness fractions > 0 that sum to 1 (sum {s})"
            )));
        }
    }
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Lithology { p, names }))
}

impl Process for Lithology {
    fn type_name(&self) -> &'static str {
        TYPE_NAME
    }
    fn version(&self) -> u32 {
        1
    }
    fn params_json(&self) -> serde_json::Value {
        serde_json::to_value(&self.p).expect("json")
    }
    fn inputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::new(
                n("tectonic_setting"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                n("crust_type"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::scalar(n("crust_density"), Unit::density(), ""),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::new(
                n("surface_material"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "Bedrock material at the surface",
            ),
            FieldSpec::new(
                n("surface_minerals"),
                FieldKind::Composition,
                Unit::mass_fraction(),
                "Mineral mass fractions of the surface bedrock",
            ),
            FieldSpec::new(
                n("crust_columns"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Whole-crust composition per crust type",
            ),
            FieldSpec::new(
                n("lithology_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Surface material areas and column diagnostics",
            ),
        ]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let nm = |c: &str| self.names.get(c);
        let setting = inputs.categorical(nm("tectonic_setting"))?;
        let crust = inputs.categorical(nm("crust_type"))?;
        let crust_density = inputs.scalar(nm("crust_density"))?;
        let fail = |m: String| ProcessError::Failed(format!("{TYPE_NAME}: {m}"));
        let material = |id: &str| {
            ctx.materials
                .material(id)
                .ok_or_else(|| fail(format!("unknown material '{id}'")))
        };

        // Resolve the surface material of every (setting, crust type) pair that occurs.
        let n = setting.values.len();
        let mut pair_material: BTreeMap<(u32, u32), String> = BTreeMap::new();
        for c in 0..n {
            let key = (setting.values[c], crust.values[c]);
            if pair_material.contains_key(&key) {
                continue;
            }
            let s = &setting.labels[key.0 as usize];
            let t = &crust.labels[key.1 as usize];
            let id = self
                .p
                .surface
                .get(&format!("{s}:{t}"))
                .or_else(|| self.p.surface.get(s))
                .ok_or_else(|| {
                    fail(format!(
                        "no surface material for setting '{s}' (crust '{t}'); add surface.{s}"
                    ))
                })?;
            material(id)?;
            pair_material.insert(key, id.clone());
        }
        let used: Vec<String> = pair_material
            .values()
            .cloned()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mats: Vec<&crate::material::Material> = used
            .iter()
            .map(|id| material(id))
            .collect::<Result<_, _>>()?;
        let legend: Vec<String> = mats
            .iter()
            .flat_map(|m| m.def.minerals.keys().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let slots = mats
            .iter()
            .map(|m| m.def.minerals.len())
            .max()
            .unwrap_or(1)
            .max(1);
        let mixtures: Vec<Vec<(u16, f64)>> = mats
            .iter()
            .map(|m| {
                m.def
                    .minerals
                    .iter()
                    .map(|(k, &w)| {
                        (
                            legend.iter().position(|l| l == k).expect("legend") as u16,
                            w,
                        )
                    })
                    .collect()
            })
            .collect();
        let index: BTreeMap<(u32, u32), u32> = pair_material
            .iter()
            .map(|(k, id)| (*k, used.iter().position(|u| u == id).expect("used") as u32))
            .collect();

        let mut values = vec![0u32; n];
        let mut comp = CompositionField::new(n, slots, legend);
        let areas = ctx.grid.areas();
        let mut area_by = vec![NeumaierSum::new(); used.len()];
        for c in 0..n {
            let k = index[&(setting.values[c], crust.values[c])];
            values[c] = k;
            let dropped = comp
                .set_cell(c, &mixtures[k as usize])
                .map_err(|e| fail(e.to_string()))?;
            debug_assert_eq!(dropped, 0.0);
            area_by[k as usize].add(areas[c]);
        }
        let total: f64 = crate::math::stable_sum(areas.iter().copied());

        // Crust columns for every crust type that occurs.
        let present: BTreeSet<u32> = crust.values.iter().copied().collect();
        let mut columns = serde_json::Map::new();
        let mut mean_density: BTreeMap<u32, (NeumaierSum, NeumaierSum)> = BTreeMap::new();
        for c in 0..n {
            let e = mean_density
                .entry(crust.values[c])
                .or_insert((NeumaierSum::new(), NeumaierSum::new()));
            e.0.add(crust_density[c] * areas[c]);
            e.1.add(areas[c]);
        }
        for t in present {
            let label = &crust.labels[t as usize];
            let layers = self
                .p
                .layers
                .get(label)
                .ok_or_else(|| fail(format!("no crust layers for crust type '{label}'")))?;
            // Mass share of each layer: thickness × bulk density.
            let mut masses = Vec::with_capacity(layers.len());
            for l in layers {
                masses.push(l.thickness_fraction * material(&l.material)?.bulk_density_kg_m3);
            }
            let total_mass: f64 = masses.iter().sum();
            let mut elements: BTreeMap<String, f64> = BTreeMap::new();
            let mut mix: BTreeMap<String, f64> = BTreeMap::new();
            let mut layer_rows = Vec::with_capacity(layers.len());
            for (l, m) in layers.iter().zip(&masses) {
                let f = m / total_mass;
                *mix.entry(l.material.clone()).or_default() += f;
                for (el, x) in &material(&l.material)?.element_mass_fractions {
                    *elements.entry(el.clone()).or_default() += f * x;
                }
                layer_rows.push(serde_json::json!({
                    "material": l.material,
                    "thickness_fraction": l.thickness_fraction,
                    "mass_fraction": f,
                }));
            }
            let (s, a) = &mean_density[&t];
            columns.insert(
                label.clone(),
                serde_json::json!({
                    "layers": layer_rows,
                    "materials": mix,
                    "elements": elements,
                    // Thickness-weighted: Σ h_i ρ_i / Σ h_i with Σ h_i = 1.
                    "bulk_density_kg_m3": total_mass,
                    "tectonic_density_kg_m3": s.value() / a.value(),
                }),
            );
        }
        let info = serde_json::json!({
            "surface_area_fraction": used.iter().zip(&area_by).map(|(id, a)| (id.clone(), a.value() / total)).collect::<BTreeMap<_, _>>(),
            "composition_slots": slots,
            "note": "column bulk densities are compiled from the materials; isostasy uses the tectonic crust density",
        });
        Ok(vec![
            FieldData::Categorical(CategoricalField {
                values,
                labels: used,
            }),
            FieldData::Composition(comp),
            FieldData::Global(GlobalValue::Record(serde_json::Value::Object(columns))),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

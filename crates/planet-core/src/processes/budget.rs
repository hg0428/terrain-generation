//! `core.crust_budget`: how much of each element the crust holds, and what is
//! left for the mantle.
//!
//! Crust element masses = Σ over cells of thickness × density × area × the
//! element mass fractions of the cell's crust column (from
//! `core.crust_lithology`). The mantle is the silicate reservoir minus the
//! crust. Where the crust would need more of an element than the planet's
//! silicate holds, the mantle entry is negative and the element is listed as a
//! **deficit**: the crust model and the bulk composition disagree, which is
//! reported rather than hidden. A `MapSum` law checks silicate = crust + mantle
//! element by element.
//!
//! Ice crust is part of the hydrosphere, not of the silicate reservoir, so it
//! is not counted here (it is reported separately).

use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
use crate::math::NeumaierSum;
use crate::process::{
    ConservationLaw, FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params,
};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.crust_budget";
pub const DESCRIPTION: &str =
    "Element masses of the crust and the remaining mantle; reports deficits";

const INPUTS: [&str; 5] = [
    "crust_thickness",
    "crust_density",
    "crust_type",
    "crust_columns",
    "silicate_elements",
];
const OUTPUTS: [&str; 3] = ["crust_elements", "mantle_elements", "budget_info"];

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    /// Crust types that belong to the hydrosphere rather than the silicate reservoir.
    #[serde(default = "d_hydro")]
    pub hydrosphere_crust_types: Vec<String>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

fn d_hydro() -> Vec<String> {
    vec!["ice".into()]
}

pub struct Budget {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let mut all: Vec<&str> = INPUTS.to_vec();
    all.extend(OUTPUTS);
    let names = FieldNames::new(TYPE_NAME, &all, &p.rename)?;
    Ok(Box::new(Budget { p, names }))
}

impl Process for Budget {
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
            FieldSpec::scalar(n("crust_thickness"), Unit::meter(), ""),
            FieldSpec::scalar(n("crust_density"), Unit::density(), ""),
            FieldSpec::new(
                n("crust_type"),
                FieldKind::Categorical,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                n("crust_columns"),
                FieldKind::Global,
                Unit::dimensionless(),
                "",
            ),
            FieldSpec::new(
                n("silicate_elements"),
                FieldKind::Global,
                Unit::kilogram(),
                "",
            ),
        ]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::new(
                n("crust_elements"),
                FieldKind::Global,
                Unit::kilogram(),
                "Element masses in the rocky crust",
            ),
            FieldSpec::new(
                n("mantle_elements"),
                FieldKind::Global,
                Unit::kilogram(),
                "Silicate reservoir minus crust (negative = deficit)",
            ),
            FieldSpec::new(
                n("budget_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Crust mass, shares and deficits",
            ),
        ]
    }
    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        vec![ConservationLaw::MapSum {
            input: self.names.get("silicate_elements").into(),
            outputs: vec![
                self.names.get("crust_elements").into(),
                self.names.get("mantle_elements").into(),
            ],
            rel_tolerance: 1e-12,
        }]
    }
    fn run(&self, ctx: &ProcessContext, inputs: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let nm = |c: &str| self.names.get(c);
        let h = inputs.scalar(nm("crust_thickness"))?;
        let rho = inputs.scalar(nm("crust_density"))?;
        let crust = inputs.categorical(nm("crust_type"))?;
        let columns = match inputs.global(nm("crust_columns"))? {
            GlobalValue::Record(v) => v,
            _ => {
                return Err(ProcessError::Failed(format!(
                    "{TYPE_NAME}: crust_columns must be a record"
                )));
            }
        };
        let silicate = inputs.map(nm("silicate_elements"))?;
        let fail = |m: String| ProcessError::Failed(format!("{TYPE_NAME}: {m}"));
        let r2 = ctx.radius_m() * ctx.radius_m();
        let areas = ctx.grid.areas();

        // Crust mass per crust type.
        let mut mass_by_type = vec![NeumaierSum::new(); crust.labels.len()];
        for c in 0..h.len() {
            mass_by_type[crust.values[c] as usize].add(h[c] * rho[c] * areas[c] * r2);
        }
        let mut crust_el: BTreeMap<String, NeumaierSum> = BTreeMap::new();
        let mut rock_mass = NeumaierSum::new();
        let mut hydro_mass = NeumaierSum::new();
        let mut mass_report = BTreeMap::new();
        for (t, label) in crust.labels.iter().enumerate() {
            let m = mass_by_type[t].value();
            if m == 0.0 {
                continue;
            }
            mass_report.insert(label.clone(), m);
            if self.p.hydrosphere_crust_types.contains(label) {
                hydro_mass.add(m);
                continue;
            }
            rock_mass.add(m);
            let elements = columns
                .get(label)
                .and_then(|c| c.get("elements"))
                .and_then(|e| e.as_object())
                .ok_or_else(|| {
                    fail(format!(
                        "crust_columns has no elements for crust type '{label}'"
                    ))
                })?;
            for (el, x) in elements {
                let x = x
                    .as_f64()
                    .ok_or_else(|| fail(format!("non-numeric fraction for {el}")))?;
                crust_el.entry(el.clone()).or_default().add(m * x);
            }
        }
        let crust_el: BTreeMap<String, f64> =
            crust_el.into_iter().map(|(k, v)| (k, v.value())).collect();
        // Mantle = silicate − crust over the union of keys, so the law closes exactly.
        let mut mantle = BTreeMap::new();
        let mut keys: Vec<&String> = silicate.keys().chain(crust_el.keys()).collect();
        keys.sort();
        keys.dedup();
        let mut deficits = BTreeMap::new();
        let mut shares = BTreeMap::new();
        for k in keys {
            let s = silicate.get(k).copied().unwrap_or(0.0);
            let c = crust_el.get(k).copied().unwrap_or(0.0);
            let m = s - c;
            if m < 0.0 {
                deficits.insert(
                    k.clone(),
                    serde_json::json!({ "crust_kg": c, "silicate_kg": s, "missing_kg": -m }),
                );
            }
            if s > 0.0 {
                shares.insert(k.clone(), c / s);
            }
            mantle.insert(k.clone(), m);
        }
        let mut crust_full = crust_el.clone();
        for k in mantle.keys() {
            crust_full.entry(k.clone()).or_insert(0.0);
        }
        let silicate_total: f64 = silicate.values().sum();
        let info = serde_json::json!({
            "rock_crust_mass_kg": rock_mass.value(),
            "rock_crust_fraction_of_silicate": rock_mass.value() / silicate_total,
            "ice_crust_mass_kg": hydro_mass.value(),
            "crust_mass_by_type_kg": mass_report,
            "crust_share_of_silicate": shares,
            "deficits": deficits,
        });
        Ok(vec![
            FieldData::Global(GlobalValue::Map(crust_full)),
            FieldData::Global(GlobalValue::Map(mantle)),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

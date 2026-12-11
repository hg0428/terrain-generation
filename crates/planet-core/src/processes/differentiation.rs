//! `core.differentiation`: split the planet's bulk composition into a
//! metallic core and a silicate (mantle + crust) reservoir.
//!
//! Model (first order, documented in docs/milestone2.md):
//! - The bulk element budget comes from the planet's `[composition]` section:
//!   a reference composition, optionally overridden, renormalized to 1.
//! - A fraction `iron_metal_fraction` of the iron is metallic and goes to the core.
//! - Every other element `X` partitions with a constant metal/silicate
//!   concentration ratio `D_X` (see [`crate::composition`]). With core
//!   mass `Mc` and silicate mass `Ms`, the core holds
//!   `f_X = D_X·Mc / (D_X·Mc + Ms)` of the element. `Mc` itself depends on every
//!   `f_X`, so it is solved by bisection (a monotone fixed point).
//! - Radiogenic heat production of the silicate reservoir follows from its U,
//!   Th and K and the body's age ([`crate::physics::radiogenic_heat_w`]).
//!
//! Limitations: real partitioning depends on pressure, temperature and oxygen
//! fugacity, and light elements in cores are debated. Each reference
//! composition uses ratios from its own source where it has them, otherwise
//! Earth's; a planet with a different oxidation state or core size than its
//! reference should set `iron_metal_fraction` (and possibly ratios) itself.

use crate::composition;
use crate::field::{FieldData, FieldKind, FieldSpec, GlobalValue};
use crate::math::NeumaierSum;
use crate::process::{
    ConservationLaw, FieldNames, Inputs, Process, ProcessContext, ProcessError, parse_params,
};
use crate::units::Unit;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const TYPE_NAME: &str = "core.differentiation";
pub const DESCRIPTION: &str =
    "Bulk composition → metallic core + silicate reservoir; radiogenic heat";

const OUTPUTS: [&str; 6] = [
    "bulk_elements",
    "core_elements",
    "silicate_elements",
    "core_mass_fraction",
    "radiogenic_heat",
    "differentiation_info",
];

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub rename: BTreeMap<String, String>,
}

pub struct Differentiation {
    p: Params,
    names: FieldNames,
}

pub fn factory(v: serde_json::Value) -> Result<Box<dyn Process>, ProcessError> {
    let p: Params = parse_params(TYPE_NAME, v)?;
    let names = FieldNames::new(TYPE_NAME, &OUTPUTS, &p.rename)?;
    Ok(Box::new(Differentiation { p, names }))
}

/// Result of partitioning a bulk element budget.
#[derive(Debug, Clone)]
pub struct Partitioned {
    pub core: BTreeMap<String, f64>,
    pub silicate: BTreeMap<String, f64>,
    pub core_mass: f64,
}

/// Partition element masses (kg) between core and silicate.
pub fn partition(
    bulk: &BTreeMap<String, f64>,
    iron_metal_fraction: f64,
    d: &BTreeMap<String, f64>,
) -> Partitioned {
    let total: f64 = {
        let mut s = NeumaierSum::new();
        bulk.values().for_each(|v| s.add(*v));
        s.value()
    };
    let fe_core = bulk.get("Fe").copied().unwrap_or(0.0) * iron_metal_fraction;
    let core_share = |mc: f64, x: &str| -> f64 {
        if x == "Fe" {
            return iron_metal_fraction;
        }
        let dx = d.get(x).copied().unwrap_or(0.0);
        let ms = total - mc;
        if dx == 0.0 || mc <= 0.0 {
            0.0
        } else if ms <= 0.0 {
            1.0
        } else {
            dx * mc / (dx * mc + ms)
        }
    };
    let core_mass_given = |mc: f64| -> f64 {
        let mut s = NeumaierSum::new();
        for (x, m) in bulk {
            s.add(m * core_share(mc, x));
        }
        s.value()
    };
    // g(mc) = core_mass_given(mc) − mc is positive at fe_core and ≤ 0 at total
    // (every share ≤ 1), and core_mass_given is increasing: bisect.
    let (mut lo, mut hi) = (fe_core, total);
    if core_mass_given(lo) - lo <= 0.0 {
        hi = lo;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if core_mass_given(mid) - mid > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let mc = 0.5 * (lo + hi);
    let mut core = BTreeMap::new();
    let mut silicate = BTreeMap::new();
    for (x, &m) in bulk {
        let c = m * core_share(mc, x);
        core.insert(x.clone(), c);
        silicate.insert(x.clone(), m - c);
    }
    let core_mass = {
        let mut s = NeumaierSum::new();
        core.values().for_each(|v| s.add(*v));
        s.value()
    };
    Partitioned {
        core,
        silicate,
        core_mass,
    }
}

impl Process for Differentiation {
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
        vec![]
    }
    fn outputs(&self) -> Vec<FieldSpec> {
        let n = |c: &str| self.names.get(c).to_string();
        vec![
            FieldSpec::new(
                n("bulk_elements"),
                FieldKind::Global,
                Unit::kilogram(),
                "Element masses of the whole planet",
            ),
            FieldSpec::new(
                n("core_elements"),
                FieldKind::Global,
                Unit::kilogram(),
                "Element masses in the metallic core",
            ),
            FieldSpec::new(
                n("silicate_elements"),
                FieldKind::Global,
                Unit::kilogram(),
                "Element masses in the silicate reservoir (mantle + crust)",
            ),
            FieldSpec::new(
                n("core_mass_fraction"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Core mass / planet mass",
            ),
            FieldSpec::new(
                n("radiogenic_heat"),
                FieldKind::Global,
                Unit::watt(),
                "Present radiogenic heat production of the silicate reservoir",
            ),
            FieldSpec::new(
                n("differentiation_info"),
                FieldKind::Global,
                Unit::dimensionless(),
                "Inputs and sources used",
            ),
        ]
    }
    fn conservation_laws(&self) -> Vec<ConservationLaw> {
        vec![ConservationLaw::MapSum {
            input: self.names.get("bulk_elements").into(),
            outputs: vec![
                self.names.get("core_elements").into(),
                self.names.get("silicate_elements").into(),
            ],
            rel_tolerance: 1e-12,
        }]
    }
    fn run(&self, ctx: &ProcessContext, _: &Inputs) -> Result<Vec<FieldData>, ProcessError> {
        let bulk = composition::resolve(&ctx.planet.composition, ctx.materials)
            .map_err(|e| ProcessError::Failed(e.to_string()))?;
        let mass = ctx.planet.body.mass_kg;
        let bulk_masses: BTreeMap<String, f64> = bulk
            .mass_fractions
            .iter()
            .map(|(k, x)| (k.clone(), x * mass))
            .collect();
        let p = partition(
            &bulk_masses,
            bulk.iron_metal_fraction,
            &bulk.metal_silicate_ratio,
        );
        let heat = crate::physics::radiogenic_heat_w(&p.silicate, ctx.planet.body.age_s);
        let reported = composition::reference(&bulk.reference)
            .ok()
            .and_then(|r| r.reported_core_mass_fraction);
        let info = serde_json::json!({
            "reference": bulk.reference,
            "source": bulk.source,
            "overrides": ctx.planet.composition.bulk,
            "listed_fraction_sum": bulk.listed_sum,
            "iron_metal_fraction": bulk.iron_metal_fraction,
            "partitioning_source": bulk.partitioning_source,
            "reference_reported_core_mass_fraction": reported,
        });
        Ok(vec![
            FieldData::Global(GlobalValue::Map(bulk_masses)),
            FieldData::Global(GlobalValue::Map(p.core)),
            FieldData::Global(GlobalValue::Map(p.silicate)),
            FieldData::Global(GlobalValue::Number(p.core_mass / mass)),
            FieldData::Global(GlobalValue::Number(heat)),
            FieldData::Global(GlobalValue::Record(info)),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn map(v: &[(&str, f64)]) -> BTreeMap<String, f64> {
        v.iter().map(|(k, x)| (k.to_string(), *x)).collect()
    }

    #[test]
    fn partition_reproduces_its_own_ratios() {
        let bulk = map(&[
            ("Fe", 30.0),
            ("Ni", 2.0),
            ("Si", 16.0),
            ("O", 30.0),
            ("Mg", 15.0),
            ("Al", 2.0),
        ]);
        let d = map(&[("Ni", 25.0), ("Si", 0.3)]);
        let p = partition(&bulk, 0.85, &d);
        let ms: f64 = p.silicate.values().sum();
        // c_core/c_sil equals D for every partitioned element.
        for (x, dx) in &d {
            let ratio = (p.core[x] / p.core_mass) / (p.silicate[x] / ms);
            assert!((ratio / dx - 1.0).abs() < 1e-9, "{x}: {ratio}");
        }
        assert_eq!(p.core["O"], 0.0);
        assert!((p.core["Fe"] - 25.5).abs() < 1e-12);
        let total: f64 = bulk.values().sum();
        assert!((p.core_mass + ms - total).abs() < 1e-9);
    }

    #[test]
    fn no_metal_means_no_core() {
        let bulk = map(&[("Fe", 10.0), ("Ni", 1.0), ("O", 40.0)]);
        let p = partition(&bulk, 0.0, &map(&[("Ni", 25.0)]));
        assert_eq!(p.core_mass, 0.0);
    }

    fn reservoirs(reference: &str) -> (Partitioned, f64) {
        let db = crate::material::MaterialDatabase::builtin();
        let params = crate::config::CompositionParams {
            reference: reference.into(),
            ..Default::default()
        };
        let bulk = composition::resolve(&params, &db).unwrap();
        (
            partition(
                &bulk.mass_fractions,
                bulk.iron_metal_fraction,
                &bulk.metal_silicate_ratio,
            ),
            1.0,
        )
    }

    #[test]
    fn references_reproduce_their_sources() {
        // Core mass fractions emerge from iron_metal_fraction and the ratios;
        // they must match what each source reports.
        for (name, reported, tol) in [
            ("earth", 0.323, 0.003),
            ("mars", 0.18, 0.003),
            ("moon", 0.012, 0.0005),
        ] {
            let (p, total) = reservoirs(name);
            assert!(
                (p.core_mass / total - reported).abs() < tol,
                "{name}: {}",
                p.core_mass
            );
            // Nothing is created or lost.
            let bulk_sum: f64 = p.core.values().chain(p.silicate.values()).sum();
            assert!((bulk_sum - 1.0).abs() < 1e-12, "{name}");
        }
        // Earth's silicate reservoir is McDonough (2003) Table 2's silicate Earth
        // (a peridotite: ~44% O, 22.8% Mg, 21% Si, 6.26% Fe).
        let (p, _) = reservoirs("earth");
        let ms: f64 = p.silicate.values().sum();
        for (el, wt) in [
            ("O", 0.44),
            ("Mg", 0.228),
            ("Si", 0.21),
            ("Fe", 0.0626),
            ("Ca", 0.0253),
            ("Al", 0.0235),
            ("Ni", 0.00196),
        ] {
            // 5%: the source's own tables close only to a few percent (Fe:
            // 0.677·6.26% + 0.323·85.5% = 31.85% against a bulk of 32.0%), and
            // the engine conserves the bulk exactly.
            let x = p.silicate[el] / ms;
            assert!((x / wt - 1.0).abs() < 0.05, "{el}: {x} vs {wt}");
        }
        // Mars' core carries its sulfur; Mars' mantle is FeO-rich (11.4% Fe).
        let (m, _) = reservoirs("mars");
        let mc = m.core_mass;
        assert!((m.core["S"] / mc - 0.066).abs() < 0.005);
        assert!((m.silicate["Fe"] / m.silicate.values().sum::<f64>() - 0.114).abs() < 0.005);
        // Warren's lunar core is iron only.
        let (l, _) = reservoirs("moon");
        assert!((l.core["Fe"] - l.core_mass).abs() < 1e-15);
    }
}

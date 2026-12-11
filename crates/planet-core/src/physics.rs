//! Physical constants and small, well-established relations shared by processes.
//!
//! Every value cites its source. Material-specific properties (densities,
//! conductivities) are process parameters, not constants, so they can be
//! changed per planet.

use crate::config::YEAR_S;
use crate::math::det;

/// Stefan–Boltzmann constant (CODATA 2018, exact), W m⁻² K⁻⁴.
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Water: triple point (ITS-90 definition / IAPWS), K and Pa.
pub const WATER_TRIPLE_POINT_K: f64 = 273.16;
pub const WATER_TRIPLE_POINT_PA: f64 = 611.657;
/// Water: melting point at 1 atm (K). Its pressure dependence is negligible here.
pub const WATER_MELTING_K: f64 = 273.15;
/// Water: normal boiling point at 101 325 Pa (IAPWS-95), K.
pub const WATER_BOILING_1ATM_K: f64 = 373.124;
pub const ONE_ATMOSPHERE_PA: f64 = 101_325.0;
/// Specific latent heat of vaporization of water at the normal boiling point, J/kg.
pub const WATER_LATENT_HEAT_VAPORIZATION: f64 = 2.257e6;
/// Specific gas constant of water vapour, J kg⁻¹ K⁻¹ (R / 0.018015 kg/mol).
pub const WATER_VAPOR_GAS_CONSTANT: f64 = 461.52;

/// Radiative equilibrium temperature of a rapidly rotating body (K):
/// T = [F (1 − A) / (4σ)]^¼.
pub fn equilibrium_temperature_k(stellar_flux_w_m2: f64, bond_albedo: f64) -> f64 {
    det::pow(
        stellar_flux_w_m2 * (1.0 - bond_albedo) / (4.0 * STEFAN_BOLTZMANN),
        0.25,
    )
}

/// Boiling temperature of water at pressure `p` from the Clausius–Clapeyron
/// relation anchored at the normal boiling point (constant latent heat; good to
/// a few kelvin between the triple point and ~10 bar).
pub fn water_boiling_temperature_k(p_pa: f64) -> f64 {
    let inv = 1.0 / WATER_BOILING_1ATM_K
        - WATER_VAPOR_GAS_CONSTANT / WATER_LATENT_HEAT_VAPORIZATION
            * det::ln(p_pa / ONE_ATMOSPHERE_PA);
    1.0 / inv
}

/// Whether liquid water is stable at the surface: pressure above the triple
/// point and temperature between melting and boiling.
pub fn liquid_water_stable(surface_temperature_k: f64, surface_pressure_pa: f64) -> bool {
    surface_pressure_pa > WATER_TRIPLE_POINT_PA
        && surface_temperature_k > WATER_MELTING_K
        && surface_temperature_k < water_boiling_temperature_k(surface_pressure_pa)
}

/// A heat-producing radioactive isotope.
#[derive(Debug, Clone, Copy)]
pub struct HeatIsotope {
    pub element: &'static str,
    pub isotope: &'static str,
    /// Heat production per kg of the isotope (W/kg).
    pub heat_w_per_kg: f64,
    pub half_life_s: f64,
    /// Present-day (Solar System, 4.567 Gyr) mass fraction of the element
    /// that is this isotope.
    pub present_fraction: f64,
}

/// Age of the Solar System (CAI formation), used to back out initial isotope
/// ratios: 4.567 Gyr (Amelin et al. 2010; Connelly et al. 2012).
pub const SOLAR_SYSTEM_AGE_S: f64 = 4.567e9 * YEAR_S;

/// Heat-producing isotopes: Ruedas (2017), G-cubed 18, 3530–3541, Table 2
/// (arXiv:1710.06721). Heat per kg of nuclide (²³⁸U includes ²³⁴U), half-lives
/// (²³⁸U 4468, ²³⁵U 704, ²³²Th 14000, ⁴⁰K 1248 Myr). Ruedas gives the present
/// isotope abundances as atom fractions (²³⁵U/U = 0.0072045, ⁴⁰K/K = 1.1668e-4);
/// they are converted here to mass fractions with isotope masses 235.04,
/// 238.05, 39.964 and the standard atomic weight of K, 39.098. The resulting
/// per-element heat (U 9.8314e-5, Th 2.6368e-5, K 3.4302e-9 W/kg) is checked in
/// the tests against Ruedas' own per-element values.
pub const HEAT_ISOTOPES: [HeatIsotope; 4] = [
    HeatIsotope {
        element: "U",
        isotope: "U-238",
        heat_w_per_kg: 9.4946e-5,
        half_life_s: 4.468e9 * YEAR_S,
        present_fraction: 1.0 - U235_MASS_FRACTION,
    },
    HeatIsotope {
        element: "U",
        isotope: "U-235",
        heat_w_per_kg: 5.68402e-4,
        half_life_s: 7.04e8 * YEAR_S,
        present_fraction: U235_MASS_FRACTION,
    },
    HeatIsotope {
        element: "Th",
        isotope: "Th-232",
        heat_w_per_kg: 2.6368e-5,
        half_life_s: 1.4e10 * YEAR_S,
        present_fraction: 1.0,
    },
    HeatIsotope {
        element: "K",
        isotope: "K-40",
        heat_w_per_kg: 2.8761e-5,
        half_life_s: 1.248e9 * YEAR_S,
        present_fraction: K40_MASS_FRACTION,
    },
];

/// ²³⁵U mass fraction of natural uranium, from the atom fraction 0.0072045.
const U235_MASS_FRACTION: f64 =
    0.0072045 * 235.04 / (0.0072045 * 235.04 + (1.0 - 0.0072045) * 238.05);
/// ⁴⁰K mass fraction of natural potassium, from the atom fraction 1.1668e-4.
const K40_MASS_FRACTION: f64 = 1.1668e-4 * 39.964 / 39.098;

/// Heat production (W) of given element masses (kg) in a body of age
/// `age_s`, **assuming the body formed with the Solar System's initial
/// isotope ratios**.
///
/// The element masses are the body's present-day masses. The fraction of each
/// element that is a given radioactive isotope is evolved from the Solar
/// System's initial ratio (back-decayed from the present ratio over 4.567 Gyr)
/// forward by the body's age, relative to the element's stable or long-lived
/// remainder. For a body of age 4.567 Gyr this reproduces the present-day
/// values.
pub fn radiogenic_heat_w(
    element_masses_kg: &std::collections::BTreeMap<String, f64>,
    age_s: f64,
) -> f64 {
    let mut total = crate::math::NeumaierSum::new();
    for element in ["U", "Th", "K"] {
        let Some(&mass) = element_masses_kg.get(element) else {
            continue;
        };
        let isotopes: Vec<&HeatIsotope> = HEAT_ISOTOPES
            .iter()
            .filter(|i| i.element == element)
            .collect();
        // Present-day amounts (per kg of element), back-decayed to formation and
        // forward-decayed over the body's age. Non-radioactive remainder is constant.
        let radioactive_now: f64 = isotopes.iter().map(|i| i.present_fraction).sum();
        let stable = (1.0 - radioactive_now).max(0.0);
        let mut amounts: Vec<f64> = isotopes
            .iter()
            .map(|i| {
                let lambda = core::f64::consts::LN_2 / i.half_life_s;
                i.present_fraction
                    * det::exp(lambda * SOLAR_SYSTEM_AGE_S)
                    * det::exp(-lambda * age_s)
            })
            .collect();
        // Normalize so the element mass is today's mass.
        let sum: f64 = amounts.iter().sum::<f64>() + stable;
        amounts.iter_mut().for_each(|a| *a /= sum);
        for (i, a) in isotopes.iter().zip(&amounts) {
            total.add(mass * a * i.heat_w_per_kg);
        }
    }
    total.value()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn earth_equilibrium_temperature() {
        let t = equilibrium_temperature_k(1361.0, 0.306);
        assert!((t - 254.0).abs() < 1.5, "{t}");
    }

    #[test]
    fn boiling_point_follows_pressure() {
        assert!((water_boiling_temperature_k(ONE_ATMOSPHERE_PA) - 373.124).abs() < 1e-9);
        // About 0 °C at the triple-point pressure (constant-L approximation).
        assert!((water_boiling_temperature_k(WATER_TRIPLE_POINT_PA) - 273.16).abs() < 8.0);
        assert!(liquid_water_stable(288.0, ONE_ATMOSPHERE_PA));
        assert!(!liquid_water_stable(215.0, 610.0));
        assert!(!liquid_water_stable(288.0, 0.0));
        assert!(!liquid_water_stable(740.0, 9.2e6), "Venus surface");
    }

    #[test]
    fn present_day_heat_matches_element_constants() {
        // Ruedas (2017) Table 2 per-element values for natural U, Th, K.
        let mut m = std::collections::BTreeMap::new();
        for (e, expect) in [("U", 9.8314e-5), ("Th", 2.6368e-5), ("K", 3.4302e-9)] {
            m.clear();
            m.insert(e.to_string(), 1.0);
            let h = radiogenic_heat_w(&m, SOLAR_SYSTEM_AGE_S);
            assert!((h / expect - 1.0).abs() < 2e-4, "{e}: {h} vs {expect}");
        }
        // A younger body is hotter per kg (more U-235 and K-40 left).
        m.insert("U".into(), 1.0);
        assert!(radiogenic_heat_w(&m, 1.0e9 * YEAR_S) > radiogenic_heat_w(&m, SOLAR_SYSTEM_AGE_S));
    }
}
